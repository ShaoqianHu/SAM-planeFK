#!/usr/bin/bash

python3 tests/tune_kgrid.py \
    --source sf \
    --workdir tests/tuning/generated/sf \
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

python3 tests/tune_kgrid.py \
    --source ex \
    --workdir tests/tuning/generated/ex \
    --depths 0.0 0.5 1.0 2.0 \
    --components 0 1 2 \
    --time-min 13.5 \
    --time-max 47.0 \
    --dk-scales 0.2 0.3 0.4 \
    --k0-surface-values 1.5 2.0 2.5 \
    --c0-surface-values 1.5 2.0 2.5 \
    --c1-values 2.0 3.0 4.0 6.0

python3 tests/tune_kgrid.py \
    --source dc \
    --workdir tests/tuning/generated/dc \
    --depths 0.0 0.5 1.0 2.0 \
    --components 0 1 2 3 4 5 6 7 8 \
    --time-min 13.5 \
    --time-max 47.0 \
    --dk-scales 0.19 0.20 0.22 0.25 \
    --k0-surface-values 2.0 \
    --c0-surface-values 2.0 \
    --c1-values 10 15 20 30
