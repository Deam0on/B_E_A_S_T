# BEAST - Binding Evaluation and Analysis Software Tool

This Python-based analysis tool is designed for evaluating titration data from NMR experiments. It fits experimental chemical shift data to multiple thermodynamic binding models and estimates association constants. The tool supports batch analysis, model fitting, statistical diagnostics, and reproducible outputs.

![BEAST](example_data/BEAST_NEW.jpg)

---

## Features

- **Model Support**:
  - Includes `1:1 (HG)`, `1:2 (HG + HG₂)`, `2:1 (HG + H₂G)`, `Dimer (HG + H₂)`, and `Multi-equilibrium (H₂G + HG + H₂)` binding models
  - Model logic is modularized – number of models easily extendable via the `models.py` module

- **Flexible Fitting & Configuration**:
  - Curve fitting using `scipy.optimize.curve_fit` with enhanced initial parameter estimation
  - Smart initial guess refinement strategy to avoid poor local minima
  - All key settings (initial guesses, bounds, residual test thresholds) configurable via `config.yaml`

- **Detailed Fit Diagnostics** (grouped and structured):
  - **Criteria**:
    - Coefficient of determination (R²)
    - Root Mean Square Error (RMSE)
    - Weighted Root Mean Square Error (wRMSE)
    - Akaike Information Criterion (AIC)
    - Bayesian Information Criterion (BIC)
  - **Core Tests**:
    - Shapiro-Wilk (normality test)
    - Ljung-Box test (autocorrelation)
    - Ramsey RESET test (model misspecification)
    - Lag-1 Pearson & Spearman correlation of residuals (PC & SC)
    - Rolling window R² analysis (local structure detection)
  - **Optional Tests**:
    - Run ratio (sign clustering via runs test)
    - Zero-crossings count (ZC)
    - Cook's Distance (outlier/influence detection)
    - Breusch-Godfrey test (higher-order autocorrelation)

- **Visualization**:
  - Fitted curve vs experimental Δδ
  - Raw and normalized residuals
  - Multi-model comparison plots with color coding

- **Structured Output**:
  - Results saved in CSV format (per model, per point, and combined)
  - Diagnostic plots saved as PNG
  - Human-readable diagnostic tables in console and log

- **User Experience**:
  - Logging to terminal and `log.txt` in the run folder
  - Every run gets its own folder with a provenance record (`run_metadata.json`) and the exact configuration used (`config_used.yaml`); earlier results are never overwritten
  - Reproducible runs: a fixed, configurable random seed, logged with every run
  - Fully modular code structure for reuse and testing
  - CLI interface with customizable options for quick runs
  - Google Colab compatible for web/cloud use

---

## How to Use

### Option 1: Google Colab

Launch in [Google Colab](https://colab.research.google.com/github/Deam0on/B_E_A_S_T/blob/master/example_data/colab_template.ipynb)

A set of experimental data can be found under `example_data/`

The notebook installs the latest BEAST release (not the development branch) and, on Python 3.12/3.13, the exact dependency versions from `requirements-lock.txt`.

### Option 2: Run Locally

1. Clone the repository:

```bash
git clone https://github.com/Deam0on/B_E_A_S_T.git
cd B_E_A_S_T
```

2. Install BEAST and its dependencies (a virtual environment is recommended):

```bash
pip install .
```

3. Place `.csv` files into the `data_input/` directory (or specify a custom directory).

4. Run the tool:

```bash
beast [OPTIONS]
```

Without installing, you can also run it from the repository with
`pip install -r binding_analysis/requirements.txt` and
`python binding_analysis/binding_analysis_tool.py [OPTIONS]`.

For an exact, reproducible environment (Python 3.12 or 3.13), install the pinned
dependency versions first; this is the environment CI checks results in:

```bash
pip install -r requirements-lock.txt
pip install --no-deps .
```

To reproduce published results, check out the release that was used (e.g.
`git checkout v2.0.0`) before installing. Every run also records the versions it
used in `run_metadata.json`.

### Available Options:

| Argument            | Description |
|---------------------|-------------|
| `--config PATH`     | Path to custom `config.yaml` file, relative to the current directory (default: the `config.yaml` shipped with BEAST) |
| `--input_dir DIR`   | Override input folder path (default: `data_input`) |
| `--output_dir DIR`  | Override output folder path (default: `results`). Each run creates a new folder inside it |
| `--overwrite`       | Write directly into the output folder instead of a new run folder, replacing results of an earlier run there |
| `--seed N`          | Random seed (default: `seed` in `config.yaml`, which is `0`). The seed used is written to `log.txt`; the same input, config and seed give the same results |
| `--skip_tests`      | Disable advanced residual diagnostics |
| `--no_normalized`   | Suppress normalized residual plots from output |
| `--global_norm`, `--custom_residual_check` | No effect, deprecated. Kept so existing scripts still run; global normalization and the pattern test are always on (the pattern test can be switched off in `config.yaml`) |

### Example:

```bash
beast \
  --input_dir example_data \
  --output_dir results \
  --config binding_analysis/config.yaml
```

5. Review the output in the new run folder, e.g. `results/2027-01-02T10-45-12_seed0/`:
   - `*_results.csv`: per-point fits and residuals, plus fit parameters and statistics, for every model
   - `*_plot.png`: fit curves and residuals
   - `log.txt`: execution log
   - `run_metadata.json`: provenance (see below)
   - `config_used.yaml`: the complete configuration of the run

---

## Input File Format

Example data files are provided in the `example_data/` folder.

For detailed input format requirements, see [Input Format and File Structure](https://github.com/Deam0on/B_E_A_S_T/wiki/Input_and_File_Structure) wiki page.

---

## Binding Models

This tool supports multiple binding models for analyzing host-guest interactions:

- **1:1 (HG)** - Simple host-guest binding
- **1:2 (HG + HG₂)** - Sequential binding of two guests
- **2:1 (HG + H₂G)** - Sequential binding of two hosts
- **Dimer (HG + H₂)** - Host-guest binding with host dimerization
- **Multi-equilibrium (H₂G + HG + H₂)** - Complex system with multiple equilibria

For detailed mathematical derivations and model descriptions, see [Binding Models and Theory](https://github.com/Deam0on/B_E_A_S_T/wiki/Binding-Models-and-Theory) wiki page

---

## Fit Diagnostics

A comprehensive suite of statistical diagnostics is applied to evaluate model quality:

- **Criteria** - Standard fit quality metrics (R², RMSE, AIC, BIC)
- **Core Tests** - Essential statistical validation tests
- **Optional Tests** - Advanced pattern detection and outlier analysis

See the [Fit Diagnostics](https://github.com/Deam0on/B_E_A_S_T/wiki/Fit_Diagnostics) wiki page for test details, acceptable values, and interpretation.

---

## Output Summary

Each run creates a new folder `<date>T<time>_seed<seed>` in the output directory (or writes into the output directory itself with `--overwrite`):

- **CSV files**: One per input file, with fit parameters, residuals, metrics and diagnostic flags for all models
- **PNG plots**: Data visualization with fitted curves and residual analysis
- **log.txt**: Comprehensive execution log with model evaluation details
- **run_metadata.json**: BEAST version (and git commit when run from a checkout), command line, seed, the full effective configuration, SHA-256 hash of every input file and output file, Python and library versions, platform and CPU, start and end time, and whether the run completed
- **config_used.yaml**: The configuration with all command-line overrides applied. `beast --config <run folder>/config_used.yaml` reruns the analysis with the same settings (and the same seed) into a new run folder

---

## Configuration

The tool's behavior can be customized via `config.yaml`; the shipped file documents every setting and its default, and unknown keys are rejected. See the [Configuration Guide](https://github.com/Deam0on/B_E_A_S_T/wiki/Configuration_Guide) wiki page for details on:

- Model-specific parameters and bounds
- Diagnostic test thresholds
- Output preferences
- Advanced fitting options

---

## Additional Resources

- [Project Wiki](https://github.com/Deam0on/B_E_A_S_T/wiki) - Complete documentation
- [CLI Usage and Flags](https://github.com/Deam0on/B_E_A_S_T/wiki/CLI_Usage_and_Flags) - Detailed command-line reference
- [Google Colab Integration](https://github.com/Deam0on/B_E_A_S_T/wiki/Google_Colab_Integration) - Cloud-based usage guide

For questions, open an [issue](https://github.com/Deam0on/B_E_A_S_T/issues). To contribute, see [CONTRIBUTING.md](CONTRIBUTING.md); all changes go through pull requests.

---

## Citation

If you use BEAST in your research, please see [CITATION.cff](CITATION.cff) for more details.

---

## License

This project is released under the MIT License. See [LICENSE](LICENSE) for details.

---

## Support this project

You can support development via [Liberapay](https://liberapay.com/Deamoon)
