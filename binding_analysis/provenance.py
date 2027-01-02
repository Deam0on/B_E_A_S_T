"""
Run folders and provenance records.

Every run writes into its own folder together with ``run_metadata.json``
(what was run, on what, with which inputs) and ``config_used.yaml`` (the
complete effective configuration), so a result can always be traced back and
reproduced with ``beast --config <run>/config_used.yaml``.

Author: Filip Hládek
License: MIT
"""

import copy
import hashlib
import platform
import subprocess
import sys
from datetime import datetime
from importlib import metadata
from pathlib import Path
from typing import Any, Dict, List, Optional

import yaml

PACKAGES = [
    "numpy",
    "scipy",
    "statsmodels",
    "pandas",
    "matplotlib",
    "PyYAML",
    "tabulate",
    "sympy",
]


def create_run_dir(output_root: Path, seed: int, now: Optional[datetime] = None) -> Path:
    """
    Create a new, uniquely named folder for one run inside ``output_root``.

    The name is ``<local time>_seed<seed>``, e.g. ``2027-01-02T10-45-12_seed0``;
    a suffix is added if the folder already exists. Existing folders are never
    reused, so earlier results are never overwritten.
    """
    now = now or datetime.now()
    base = f"{now.strftime('%Y-%m-%dT%H-%M-%S')}_seed{seed}"
    output_root.mkdir(parents=True, exist_ok=True)
    candidate = output_root / base
    n = 2
    while True:
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            candidate = output_root / f"{base}_{n}"
            n += 1


def sha256_file(path: Path) -> str:
    """SHA-256 of a file's contents."""
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 16), b""):
            digest.update(block)
    return digest.hexdigest()


def describe_files(paths: List[Path]) -> List[Dict[str, Any]]:
    """Name, size and SHA-256 for each file, in the given order."""
    return [
        {"file": p.name, "bytes": p.stat().st_size, "sha256": sha256_file(p)}
        for p in paths
    ]


def git_info(package_dir: Path) -> Optional[Dict[str, Any]]:
    """
    Commit and dirty state if BEAST runs from a git checkout, else None
    (e.g. when installed from a wheel).
    """
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=package_dir, capture_output=True, text=True, timeout=5, check=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            cwd=package_dir, capture_output=True, text=True, timeout=5, check=True,
        ).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    return {"commit": commit, "uncommitted_changes": bool(status)}


def cpu_model() -> Optional[str]:
    """CPU model name where the OS exposes it (Linux /proc/cpuinfo), else the platform string."""
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="replace").splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or None


def package_versions() -> Dict[str, Optional[str]]:
    """Installed versions of the scientific dependencies."""
    versions = {}
    for name in PACKAGES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    return versions


def effective_config(config: Dict[str, Any]) -> Dict[str, Any]:
    """The configuration as used, without the internal CLI-flag entry."""
    cfg = copy.deepcopy(config)
    cfg.pop("cli_flags", None)
    return cfg


def write_config_used(run_dir: Path, config: Dict[str, Any]) -> Path:
    """Write the effective configuration, reusable with --config."""
    path = run_dir / "config_used.yaml"
    header = (
        "# Configuration used for this run (all CLI overrides applied).\n"
        "# Reproduce with: beast --config <this file>\n"
    )
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        yaml.safe_dump(effective_config(config), f, sort_keys=False, allow_unicode=True)
    return path


def build_metadata(
    *,
    version: str,
    config: Dict[str, Any],
    seed: int,
    argv: List[str],
    config_source: str,
    input_files: List[Path],
    started: datetime,
    package_dir: Path,
) -> Dict[str, Any]:
    """Provenance record for a run, written before the analysis starts."""
    return {
        "beast_version": version,
        "git": git_info(package_dir),
        "status": "running",
        "started": started.astimezone().isoformat(timespec="seconds"),
        "finished": None,
        "command": argv,
        "config_source": config_source,
        "seed": seed,
        "cli_flags": config.get("cli_flags", {}),
        "config": effective_config(config),
        "inputs": describe_files(input_files),
        "outputs": [],
        "environment": {
            "python": sys.version.split()[0],
            "implementation": platform.python_implementation(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "cpu": cpu_model(),
            "packages": package_versions(),
        },
    }
