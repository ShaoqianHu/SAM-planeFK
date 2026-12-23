#!/usr/bin/bash

python tests/figure3/generate_figure3.py --mode tail_heatmap --sources sf --depths 0.0 0.01  --parameters-file tests/tuning/auto_20260505_092926/sf/case_0380/parameters.par --spec-root tests/figure3/final_20260505/specs  --work-root tests/figure3/final_20260505/work --figure-root tests/figure3/final_20260505/figures --figure-prefix tailj  --diagnostic kernel_j0 --distance-km 1.0 --kmax 60  --skip-fortran  --keep --skip-manuscript-copy


python tests/figure3/generate_figure3.py --mode tail_heatmap --sources ex --depths 0.0 0.01 --parameters-file  tests/tuning/auto_20260505_092926/ex/case_0035/parameters.par --spec-root tests/figure3/final_20260505/specs   --work-root tests/figure3/final_20260505/work   --figure-root tests/figure3/final_20260505/figures  --figure-prefix tailj  --diagnostic kernel_j0  --distance-km 1.0   --kmax 60   --skip-fortran   --keep   --skip-manuscript-copy

python tests/figure3/generate_figure3.py --mode tail_heatmap  --sources dc  --depths 0.0 0.01 --parameters-file  tests/tuning/auto_20260505_092926/dc/case_0011/parameters.par --spec-root tests/figure3/final_20260505/specs --work-root tests/figure3/final_20260505/work --figure-root tests/figure3/final_20260505/figures --figure-prefix tailj --diagnostic kernel_j0   --distance-km 1.0   --kmax 60  --skip-fortran   --keep   --skip-manuscript-copy

