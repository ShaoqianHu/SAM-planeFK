#!/usr/bin/bash

python tests/figure3/generate_figure3.py --mode tail_heatmap --sources sf ex dc  --depths 0.0 0.01  --spec-root tests/figure3/final_20260505/specs   --work-root tests/figure3/final_20260505/work    --figure-root tests/figure3/final_20260505/figures   --figure-prefix tail190   --diagnostic kernel_j0  --distance-km 1.0   --kmax 60  --skip-fortran    --keep    --skip-manuscript-copy   --compare-k0  --candidate-k0 5.0   --candidate-alpha 1.05    --candidate-beta 1.15                       
