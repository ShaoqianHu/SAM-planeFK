#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"
TUNING_ROOT="${TUNING_ROOT:-tests/tuning/auto_${RUN_ID}}"
FIG3_ROOT="${FIG3_ROOT:-tests/figure3/auto_${RUN_ID}}"
FIG3_SPEC_ROOT="${FIG3_SPEC_ROOT:-${FIG3_ROOT}/sam_test}"
FIG3_WORK_ROOT="${FIG3_WORK_ROOT:-${FIG3_ROOT}/work}"
FIG3_FIGURE_ROOT="${FIG3_FIGURE_ROOT:-${FIG3_ROOT}/figures}"
FIG3_SPEC_DK="${FIG3_SPEC_DK:-0.01}"
FIG3_COARSE="${FIG3_COARSE:-0}"
MAX_CASES="${MAX_CASES:-}"

mkdir -p "$TUNING_ROOT" "$FIG3_SPEC_ROOT" "$FIG3_WORK_ROOT" "$FIG3_FIGURE_ROOT"

max_cases_args=()
if [[ -n "$MAX_CASES" ]]; then
  max_cases_args=(--max-cases "$MAX_CASES")
fi

figure3_args=(--skip-build)
if [[ "$FIG3_COARSE" == "1" ]]; then
  figure3_args+=(--coarse-grid)
fi
if [[ -n "$FIG3_SPEC_DK" ]]; then
  figure3_args+=(--spec-dk "$FIG3_SPEC_DK")
fi

best_case() {
  local summary_csv="$1"
  python3 - "$summary_csv" <<'PY'
import csv
import sys
from pathlib import Path

path = Path(sys.argv[1])
rows = list(csv.DictReader(path.open()))
rows.sort(key=lambda row: (float(row["avg_rel_l2"]), float(row["max_rel_l2"])))
print(rows[0]["case"])
PY
}

run_tune() {
  local source="$1"
  shift
  python3 tests/tune_kgrid.py \
    --source "$source" \
    --workdir "$TUNING_ROOT/$source" \
    "$@" \
    "${max_cases_args[@]}"
}

run_figure3() {
  local source="$1"
  local parameters_file="$2"
  python3 tests/figure3/generate_figure3.py \
    --sources "$source" \
    --parameters-file "$parameters_file" \
    --spec-root "$FIG3_SPEC_ROOT" \
    --work-root "$FIG3_WORK_ROOT" \
    --figure-root "$FIG3_FIGURE_ROOT" \
    "${figure3_args[@]}"
}

echo "[1/6] Building solver"
make -C src/combined/fortran

echo "[2/6] Running single-force tuning sweep"
run_tune sf \
  --depths 0.0 0.1 0.5 1.0 \
  --components 0 1 3 4 5 \
  --time-min 13.5 \
  --time-max 47.0 \
  --dk-scales 0.2 0.3 0.4 \
  --k0-surface-values 1.5 2.0 2.5 \
  --c0-surface-values 1.5 2.0 2.5 \
  --c1-values 2.0 3.0 4.0 6.0 \
  --sf-dk-refine-factors 0.25 0.5 0.75 1.0 \
  --sf-lowk-periods-values 2 4 6 8

echo "[3/6] Running explosion tuning sweep"
run_tune ex \
  --depths 0.0 0.5 1.0 2.0 \
  --components 0 1 2 \
  --time-min 13.5 \
  --time-max 47.0 \
  --dk-scales 0.2 0.3 0.4 \
  --k0-surface-values 1.5 2.0 2.5 \
  --c0-surface-values 1.5 2.0 2.5 \
  --c1-values 2.0 3.0 4.0 6.0

echo "[4/6] Running double-couple tuning sweep"
run_tune dc \
  --depths 0.0 0.5 1.0 2.0 \
  --components 0 1 2 3 4 5 6 7 8 \
  --time-min 13.5 \
  --time-max 47.0 \
  --dk-scales 0.19 0.20 0.22 0.25 \
  --k0-surface-values 2.0 \
  --c0-surface-values 2.0 \
  --c1-values 10 15 20 30

BEST_SF="$(best_case "$TUNING_ROOT/sf/summary.csv")"
BEST_EX="$(best_case "$TUNING_ROOT/ex/summary.csv")"
BEST_DC="$(best_case "$TUNING_ROOT/dc/summary.csv")"

SF_PARAM="$TUNING_ROOT/sf/$BEST_SF/parameters.par"
EX_PARAM="$TUNING_ROOT/ex/$BEST_EX/parameters.par"
DC_PARAM="$TUNING_ROOT/dc/$BEST_DC/parameters.par"

echo "[5/6] Best cases"
echo "  sf -> $BEST_SF ($SF_PARAM)"
echo "  ex -> $BEST_EX ($EX_PARAM)"
echo "  dc -> $BEST_DC ($DC_PARAM)"

echo "[6/6] Replotting Figure 3 with selected parameters"
run_figure3 sf "$SF_PARAM"
run_figure3 ex "$EX_PARAM"
run_figure3 dc "$DC_PARAM"

echo
echo "Done."
echo "Tuning outputs: $TUNING_ROOT"
echo "Figure 3 spectra: $FIG3_SPEC_ROOT"
echo "Figure 3 workdir: $FIG3_WORK_ROOT"
echo "Figure 3 figures: $FIG3_FIGURE_ROOT"
echo "Selected cases: sf=$BEST_SF ex=$BEST_EX dc=$BEST_DC"
