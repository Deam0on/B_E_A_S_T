#!/usr/bin/env bash
# Check that a BEAST run produced one results CSV and one plot per input CSV,
# wrote its log into the output directory, and that no model raised.
# Usage: check_outputs.sh INPUT_DIR OUTPUT_DIR
set -euo pipefail
in_dir=$1
out_dir=$2

n_in=$(find "$in_dir" -maxdepth 1 -name '*.csv' | wc -l)
n_res=$(find "$out_dir" -maxdepth 1 -name '*_results.csv' | wc -l)
n_plot=$(find "$out_dir" -maxdepth 1 -name '*_plot.png' | wc -l)
echo "inputs=$n_in results=$n_res plots=$n_plot"

fail=0
if [ "$n_in" -eq 0 ]; then echo "::error::No input CSV files in $in_dir"; fail=1; fi
if [ "$n_res" -ne "$n_in" ]; then echo "::error::Expected $n_in results CSVs, found $n_res"; fail=1; fi
if [ "$n_plot" -ne "$n_in" ]; then echo "::error::Expected $n_in plots, found $n_plot"; fail=1; fi
if [ ! -s "$out_dir/log.txt" ]; then
  echo "::error::No log.txt in $out_dir"; fail=1
elif grep -q "Exception in model" "$out_dir/log.txt"; then
  echo "::error::At least one model raised an exception (see log.txt)"; fail=1
fi
exit $fail
