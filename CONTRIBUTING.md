# Contributing to BEAST

Thanks for your interest in improving BEAST. This project is developed with open
science in mind: results produced by BEAST end up in publications, so changes are
reviewed with reproducibility and scientific correctness as the first priority.

## How changes get into `master`

- `master` is protected. Nobody pushes to it directly, the maintainer included.
- Every change lands through a pull request that passes CI and is merged by the
  maintainer ([@Deam0on](https://github.com/Deam0on)).
- PRs are **squash-merged**, so the PR title becomes the commit message on `master`.

## Workflow

1. **Open or find an issue first** for anything beyond a typo, so the approach can be
   agreed on before you spend time on it.
2. **Fork** the repository and create a branch from `master`
   (e.g. `fix/123-log-location`, `feat/45-aicc`).
3. Make your change. Keep each PR to one topic.
4. Run the checks locally (see below).
5. **Open a pull request** against `master`, fill in the template, and link the issue
   (`Closes #123`).
6. Address review comments. The maintainer merges once CI is green and the change is
   accepted.

## PR titles: Conventional Commits

PR titles must follow [Conventional Commits](https://www.conventionalcommits.org/);
CI checks this. Versions and the changelog are generated from them:

| Prefix | Use for | Version bump |
|---|---|---|
| `fix:` | bug fixes | patch |
| `feat:` | new functionality | minor |
| `feat!:` / `fix!:` | breaking changes (CLI, config format, output format) | major |
| `docs:`, `test:`, `refactor:`, `perf:`, `ci:`, `build:`, `chore:` | everything else | none |

Example: `fix: write log file into --output_dir`

## Changes that affect numerical results

Any change that can alter fitted parameters, uncertainties, diagnostics or model
ranking for the same input must:

- say so in the PR description (the template asks),
- explain why the new result is more correct, with a reference where applicable,
- show before/after values on the example data (the diff of the regenerated
  reference output in `tests/reference/` does this),
- use a `feat:` or `fix:` title so it appears in the changelog.

Silent changes to results are the one thing this project cannot accept.

## Running checks locally

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r binding_analysis/requirements.txt ruff

# lint (the same rules CI uses)
ruff check --select E9,F63,F7,F82 binding_analysis

# smoke test on the example data, then compare with the reference output
MPLBACKEND=Agg python binding_analysis/binding_analysis_tool.py \
  --input_dir example_data --output_dir smoke_out --overwrite
python .github/scripts/compare_reference.py smoke_out
```

### Pinned environment

`requirements-lock.txt` pins exact versions of all dependencies for Python 3.12/3.13.
CI runs the reference-output check in that environment as well as with the latest
versions on Python 3.10–3.13. Dependabot opens one grouped pull request per month to
update the pins; if an update changes results, the reference check fails on that PR.
If you change `binding_analysis/requirements.txt`, update the lock file in the same PR.

### Reference output

`tests/reference/example_data/` holds the results for `example_data/` with the
default seed (0). CI fails if a change alters them beyond floating-point noise.
If your change is *meant* to alter results, regenerate the reference and commit
it with the change:

```bash
MPLBACKEND=Agg python binding_analysis/binding_analysis_tool.py \
  --input_dir example_data --output_dir smoke_out --seed 0 --overwrite
cp smoke_out/*_results.csv tests/reference/example_data/
```

The diff of the reference files then shows reviewers exactly what changed.

A proper test suite is being added (see the issue tracker); once it exists, new
code is expected to come with tests.

## Adding a binding model

Models live in `binding_analysis/models.py`. A new model needs:

- the model function, with the equilibria and mass-balance equations in its docstring,
- an entry in `model_definitions` (initial guess, bounds, parameter names, description),
- a derivation or literature reference in the PR description,
- (once the test suite exists) a parameter-recovery test on simulated data.

## Reporting bugs

Use the bug report form. Include the BEAST version, the input CSV (or a minimal one that
reproduces the problem), your config, and `log.txt`.

## Releases (maintainer)

Releases are automated with [release-please](https://github.com/googleapis/release-please):
after each merge it opens or updates a release PR that bumps the version in `setup.py`,
`binding_analysis/__init__.py` and `CITATION.cff` and updates `CHANGELOG.md`. Merging that
PR creates the tag and the GitHub Release.

Before merging a release PR, wait until the **Release** workflow for the latest merge
to `master` has finished, so the release PR includes it. A change merged just before the
release PR can otherwise ship in the release without appearing in its changelog.

## License

By contributing, you agree that your contributions are licensed under the project's
[MIT License](LICENSE).

## Code of conduct

This project follows the [Code of Conduct](CODE_OF_CONDUCT.md).
