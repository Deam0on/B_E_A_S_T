#!/usr/bin/env bash
# Check that a BEAST run produced one results CSV and one plot per input CSV,
# wrote its log and provenance files into the run folder, and that no model
# raised. OUTPUT_DIR is the --output_dir of the run: either the run folder
# itself (--overwrite) or a directory containing exactly one run folder.
# Prints the run folder on the last line.
# Usage: check_outputs.sh INPUT_DIR OUTPUT_DIR
set -euo pipefail
in_dir=$1
out_dir=$2

if [ -f "$out_dir/run_metadata.json" ]; then
  run_dir=$out_dir
else
  mapfile -t runs < <(find "$out_dir" -mindepth 1 -maxdepth 1 -type d)
  if [ "${#runs[@]}" -ne 1 ]; then
    echo "::error::Expected exactly one run folder in $out_dir, found ${#runs[@]}"; exit 1
  fi
  run_dir=${runs[0]}
fi

n_in=$(find "$in_dir" -maxdepth 1 -name '*.csv' | wc -l)
n_res=$(find "$run_dir" -maxdepth 1 -name '*_results.csv' | wc -l)
n_plot=$(find "$run_dir" -maxdepth 1 -name '*_plot.png' | wc -l)
echo "run folder: $run_dir"
echo "inputs=$n_in results=$n_res plots=$n_plot"

fail=0
if [ "$n_in" -eq 0 ]; then echo "::error::No input CSV files in $in_dir"; fail=1; fi
if [ "$n_res" -ne "$n_in" ]; then echo "::error::Expected $n_in results CSVs, found $n_res"; fail=1; fi
if [ "$n_plot" -ne "$n_in" ]; then echo "::error::Expected $n_in plots, found $n_plot"; fail=1; fi
if [ ! -s "$run_dir/log.txt" ]; then
  echo "::error::No log.txt in $run_dir"; fail=1
elif grep -q "Exception in model" "$run_dir/log.txt"; then
  echo "::error::At least one model raised an exception (see log.txt)"; fail=1
fi
if [ ! -s "$run_dir/config_used.yaml" ]; then echo "::error::No config_used.yaml in $run_dir"; fail=1; fi

# Provenance: completed status, input hashes match the files, outputs listed
python - "$in_dir" "$run_dir" <<'PY' || fail=1
import hashlib, json, sys
from pathlib import Path
in_dir, run_dir = Path(sys.argv[1]), Path(sys.argv[2])
m = json.loads((run_dir / "run_metadata.json").read_text())
errors = []
if m.get("status") != "completed":
    errors.append(f"status is {m.get('status')!r}")
for key in ("beast_version", "seed", "config", "environment", "started", "finished"):
    if m.get(key) in (None, "", {}):
        errors.append(f"missing {key}")
inputs = {i["file"]: i["sha256"] for i in m.get("inputs", [])}
expected = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(in_dir.glob("*.csv"))}
if inputs != expected:
    errors.append("input hashes do not match the input files")
outputs = {o["file"] for o in m.get("outputs", [])}
produced = {p.name for p in run_dir.iterdir() if p.name.endswith(("_results.csv", "_plot.png"))}
if outputs != produced:
    errors.append("outputs list does not match the files in the run folder")
for e in errors:
    print(f"::error::run_metadata.json: {e}")
sys.exit(1 if errors else 0)
PY

[ "$fail" -eq 0 ] && echo "$run_dir"
exit $fail
