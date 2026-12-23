#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"
TUNING_ROOT="${TUNING_ROOT:-tests/tuning/auto_20260505_092926}"
DC_CASE="${DC_CASE:-case_0011}"
DC_PARAM="${DC_PARAM:-${TUNING_ROOT}/dc/${DC_CASE}/parameters.par}"
OUTPUT_ROOT="${OUTPUT_ROOT:-tests/figure3/dc_spec_dk_${RUN_ID}}"
DEPTH="${DEPTH:-0.0}"
COARSE_GRID="${COARSE_GRID:-1}"
SKIP_BUILD="${SKIP_BUILD:-1}"
FREQUENCY_STEP="${FREQUENCY_STEP:-1}"
KMAX="${KMAX:-200.0}"
SPEC_DK_VALUES="${SPEC_DK_VALUES:-0.008 0.01 0.012}"
INCLUDE_IMPLICIT="${INCLUDE_IMPLICIT:-1}"

if [[ ! -f "$DC_PARAM" ]]; then
  echo "Missing parameter file: $DC_PARAM" >&2
  exit 1
fi

common_args=(
  --sources dc
  --depths "$DEPTH"
  --parameters-file "$DC_PARAM"
  --frequency-step "$FREQUENCY_STEP"
  --kmax "$KMAX"
)

if [[ "$COARSE_GRID" == "1" ]]; then
  common_args+=(--coarse-grid)
fi

if [[ "$SKIP_BUILD" == "1" ]]; then
  common_args+=(--skip-build)
fi

run_case() {
  local label="$1"
  shift

  local case_root="$OUTPUT_ROOT/$label"
  local spec_root="$case_root/sam_test"
  local work_root="$case_root/work"
  local figure_root="$case_root/figures"

  mkdir -p "$spec_root" "$work_root" "$figure_root"

  echo "Running dc surface diagnostic: $label"
  python3 tests/figure3/generate_figure3.py \
    "${common_args[@]}" \
    --spec-root "$spec_root" \
    --work-root "$work_root" \
    --figure-root "$figure_root" \
    "$@"

  echo "  figure: $figure_root/figure3c1.pdf"
}

if [[ "$INCLUDE_IMPLICIT" == "1" ]]; then
  run_case implicit_dk
fi

read -r -a spec_dk_list <<< "$SPEC_DK_VALUES"
for dk in "${spec_dk_list[@]}"; do
  label="specdk_${dk//./p}"
  run_case "$label" --spec-dk "$dk"
done

echo
echo "Done. Compare the dc surface panel across:"
if [[ "$INCLUDE_IMPLICIT" == "1" ]]; then
  echo "  $OUTPUT_ROOT/implicit_dk/figures/figure3c1.pdf"
fi
for dk in "${spec_dk_list[@]}"; do
  echo "  $OUTPUT_ROOT/specdk_${dk//./p}/figures/figure3c1.pdf"
done
