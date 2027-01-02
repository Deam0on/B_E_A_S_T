"""
BEAST - Binding Evaluation and Analysis Software Tool

This module provides a command-line interface for analyzing NMR titration data
and fitting it to various thermodynamic binding models.

Author: Filip Hládek
License: MIT
"""

import argparse
import copy
import json
import logging
import os
import secrets
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Optional

import yaml

try:
    from . import __version__
    from .analysis import process_csv_files_in_folder
    from .provenance import build_metadata, create_run_dir, describe_files, write_config_used
    from .utils import delete_old_result_files
except ImportError:
    # Run as a script (python binding_analysis/binding_analysis_tool.py):
    # there is no parent package, so import through the repository root.
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from binding_analysis import __version__
    from binding_analysis.analysis import process_csv_files_in_folder
    from binding_analysis.provenance import (
        build_metadata,
        create_run_dir,
        describe_files,
        write_config_used,
    )
    from binding_analysis.utils import delete_old_result_files

DEFAULT_CONFIG = Path(__file__).resolve().parent / "config.yaml"


def resolve_config_path(filename: Optional[str] = None) -> Path:
    """
    Resolve the configuration file path.

    Args:
        filename: Path given with --config, or None for the packaged default

    Returns:
        The path as given (relative to the current directory) if it exists;
        otherwise the same name inside the package directory, for backward
        compatibility with ``--config config.yaml``. If neither exists, the
        path as given is returned so the error names what the user typed.
    """
    if filename is None:
        return DEFAULT_CONFIG
    given = Path(filename).expanduser()
    if given.exists():
        return given
    packaged = DEFAULT_CONFIG.parent / filename
    if packaged.exists():
        return packaged
    return given


def load_config(filename: Optional[str] = None) -> Dict[str, Any]:
    """
    Load configuration from a YAML file.

    Args:
        filename: Path to the configuration file; see resolve_config_path.
            None loads the default config shipped with the package.

    Returns:
        Configuration dictionary loaded from YAML file

    Raises:
        FileNotFoundError: If config file doesn't exist
        yaml.YAMLError: If config file is malformed
    """
    config_path = resolve_config_path(filename)

    # Errors propagate to main(), which reports them (logging is not set up yet).
    with open(config_path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def log_uncaught_exceptions(exc_type, exc_value, exc_traceback) -> None:
    """
    Log uncaught exceptions to the logging system.

    Args:
        exc_type: Exception type
        exc_value: Exception value
        exc_traceback: Exception traceback
    """
    if issubclass(exc_type, KeyboardInterrupt):
        sys.__excepthook__(exc_type, exc_value, exc_traceback)
        return
    logging.critical(
        "Uncaught exception", exc_info=(exc_type, exc_value, exc_traceback)
    )


sys.excepthook = log_uncaught_exceptions


def setup_logging(results_dir: Path) -> None:
    """
    Configure logging to write to both file and console.

    Args:
        results_dir: Output directory; created if missing. The log is
            written to ``log.txt`` inside it.
    """
    results_dir.mkdir(parents=True, exist_ok=True)
    log_path = results_dir / "log.txt"

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_path, mode="w", encoding="utf-8"),
            logging.StreamHandler(),
        ],
    )

    logging.info("Binding analysis started")
    logging.info(f"Timestamp: {datetime.now().isoformat()}")


def non_negative_int(value: str) -> int:
    """argparse type for a non-negative integer."""
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not an integer: {value!r}")
    if number < 0:
        raise argparse.ArgumentTypeError(f"must be >= 0: {number}")
    return number


def resolve_seed(cli_seed: Optional[int], config_seed: Any) -> int:
    """
    Decide the run seed: --seed, then the config value, else a fresh random one.

    Args:
        cli_seed: Value of --seed, or None
        config_seed: ``general.seed`` from the config (int or None)

    Returns:
        Non-negative integer seed

    Raises:
        ValueError: If the config value is not a non-negative integer
    """
    if cli_seed is not None:
        return cli_seed
    if config_seed is None:
        return secrets.randbits(32)
    if isinstance(config_seed, bool) or not isinstance(config_seed, int) or config_seed < 0:
        raise ValueError(f"general.seed must be a non-negative integer or null, got {config_seed!r}")
    return config_seed


def parse_args() -> argparse.Namespace:
    """
    Parse command line arguments.

    Returns:
        Parsed command line arguments
    """
    parser = argparse.ArgumentParser(
        description="BEAST - Binding Evaluation and Analysis Software Tool",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s                                    # Use default config
  %(prog)s --input_dir data --output_dir out  # Custom directories
  %(prog)s --skip_tests --no_normalized       # Disable tests and normalized plots
        """,
    )
    parser.add_argument(
        "--config",
        type=str,
        default=None,
        help="Path to config YAML file (default: config.yaml shipped with BEAST)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help=(
            "Write directly into the output directory, replacing results of an "
            "earlier run there, instead of creating a new run folder"
        ),
    )
    parser.add_argument(
        "--seed",
        type=non_negative_int,
        help="Random seed for reproducible runs (default: from config)",
    )
    parser.add_argument(
        "--skip_tests", action="store_true", help="Disable residual diagnostic tests"
    )
    parser.add_argument(
        "--no_normalized",
        action="store_true",
        help="Do not show/save normalized residual plots",
    )
    parser.add_argument(
        "--input_dir", type=str, help="Override input directory (default: from config)"
    )
    parser.add_argument(
        "--output_dir",
        type=str,
        help="Override output directory (default: from config)",
    )
    # Kept so existing scripts keep working; both behaviours are always on.
    parser.add_argument(
        "--global_norm",
        action="store_true",
        help="No effect (deprecated): residuals are always normalized by the global max Δδ",
    )
    parser.add_argument(
        "--custom_residual_check",
        action="store_true",
        help="No effect (deprecated): set diagnostics.pattern_detection.enabled in the config",
    )
    return parser.parse_args()


def write_metadata(run_dir: Path, record: Dict[str, Any]) -> None:
    """Write run_metadata.json into the run folder."""
    with open(run_dir / "run_metadata.json", "w", encoding="utf-8") as f:
        json.dump(record, f, indent=2, ensure_ascii=False, default=str)
        f.write("\n")


def main() -> None:
    """
    Main entry point for the binding analysis tool.

    Loads the configuration, creates the run folder, records provenance, and
    runs the analysis.
    """
    args = parse_args()
    started = datetime.now()

    # Logging goes into the run folder, whose name needs the seed and the
    # output directory from the config, so those come first. Errors before
    # logging is set up go to stderr.
    try:
        config = load_config(args.config)
    except (FileNotFoundError, yaml.YAMLError) as e:
        print(f"Failed to load configuration: {e}", file=sys.stderr)
        sys.exit(1)

    general = config.setdefault("general", {})
    input_path = Path(args.input_dir or general.get("input_dir", "data_input"))
    output_root = Path(args.output_dir or general.get("results_dir", "results"))

    try:
        seed = resolve_seed(args.seed, general.get("seed"))
    except ValueError as e:
        print(str(e), file=sys.stderr)
        sys.exit(1)

    if not input_path.is_dir():
        print(f"Input directory '{input_path}' does not exist", file=sys.stderr)
        sys.exit(1)

    if args.overwrite:
        run_dir = output_root
        run_dir.mkdir(parents=True, exist_ok=True)
    else:
        run_dir = create_run_dir(output_root, seed, now=started)

    setup_logging(run_dir)
    config_path = resolve_config_path(args.config)
    # As typed by the user, or a fixed label for the bundled file, so shared
    # metadata doesn't carry local installation paths.
    config_source = (
        f"bundled config.yaml (BEAST {__version__})" if args.config is None else args.config
    )
    logging.info(f"BEAST {__version__}")
    logging.info(f"Configuration: {config_path}")
    logging.info(f"Random seed: {seed} (rerun with --seed {seed} to reproduce)")
    logging.info(f"Results folder: {run_dir}")

    # Update config with final values
    general["input_dir"] = str(input_path)
    general["results_dir"] = str(run_dir)
    general["seed"] = seed

    if args.global_norm:
        logging.warning(
            "--global_norm has no effect and is deprecated: residuals are always "
            "normalized by the largest Δδ across all input files."
        )
    if args.custom_residual_check:
        logging.warning(
            "--custom_residual_check has no effect and is deprecated: the pattern "
            "test is controlled by diagnostics.pattern_detection.enabled in the config "
            "(on by default)."
        )

    # Store CLI flags in config
    config["cli_flags"] = {
        "skip_tests": args.skip_tests,
        "no_normalized": args.no_normalized,
        "overwrite": args.overwrite,
    }

    if args.overwrite:
        delete_old_result_files(str(run_dir))

    # Provenance: recorded before the analysis, updated when it ends
    input_files = sorted(
        p for p in input_path.iterdir() if p.is_file() and p.name.endswith(".csv")
    )
    # Record results_dir as the output directory, not this run's folder, so
    # config_used.yaml can be reused as is (a rerun gets a new run folder).
    recorded_config = copy.deepcopy(config)
    recorded_config["general"]["results_dir"] = str(output_root)
    record = build_metadata(
        version=__version__,
        config=recorded_config,
        seed=seed,
        argv=sys.argv,
        config_source=config_source,
        input_files=input_files,
        started=started,
        package_dir=Path(__file__).resolve().parent,
    )
    record["run_dir"] = str(run_dir)
    write_config_used(run_dir, recorded_config)
    write_metadata(run_dir, record)

    failed = False
    try:
        process_csv_files_in_folder(
            config, skip_tests=args.skip_tests, plot_normalized=not args.no_normalized
        )
        record["status"] = "completed"
        logging.info(f"Analysis completed successfully. Results saved to '{run_dir}'.")
    except Exception as e:
        failed = True
        record["status"] = "failed"
        record["error"] = f"{type(e).__name__}: {e}"
        logging.error(f"Analysis failed: {e}", exc_info=True)
    finally:
        record["finished"] = datetime.now().astimezone().isoformat(timespec="seconds")
        outputs = sorted(
            p for p in run_dir.iterdir()
            if p.is_file() and (p.name.endswith("_results.csv") or p.name.endswith("_plot.png"))
        )
        record["outputs"] = describe_files(outputs)
        write_metadata(run_dir, record)

    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
