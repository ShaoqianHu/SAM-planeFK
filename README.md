# SAM — Semi-Analytic Method for Green's Functions in a Layered Half-Space

Fortran implementation of the combined `planeFK` solver plus Python scripts for
reproducing the manuscript figures and tuning solver parameters.

**Paper:** Hu, Shaoqian, Zhu, Lupei, and Yao, Huajian (2026). *Computing Green's
functions for a layered halfspace with sources and receivers at close depths
using the semi-analytic method.* Submitted to *Seismological Research Letters*
(manuscript no. SRL-S-26-00729).

**License:** MIT License — see `LICENSE` (Copyright (c) 2026 Shaoqian Hu, Lupei Zhu, Huajian Yao).

**Origin:** This solver is derived from Lupei Zhu's classic FK program for
computing theoretical seismograms in a layered half-space. The original code
was a MATLAB implementation; it was converted to Fortran with AI assistance
and has since diverged substantially from Zhu's program. The authors' roadmap
is to make it compatible with Zhu's FK.

## Portability notes (packaging changes, 2026-12-23)

- The figure scripts originally read reference data through absolute paths on the
  authors' workstation. Those nine paths (in `tests/figure5`–`tests/figure8`) now resolve relative to the
  repository root, and the reference data they need lives under
  `data/reference/` (`grtm_sf`, `lamb_kausel`, `lamb_hu`, `layered_sf`,
  `layered_ex`, `layered_dc`, `wenjian_output`).
- The drivers invoke bare `python`/`python3`: use a Python with numpy, scipy and
  matplotlib installed (the authors use an Anaconda environment). The system
  Python on a fresh machine will not have them.
- Precomputed spectra and tuning-sweep outputs are **not** included (the
  `figure3/final_20260505/specs` archive alone is ~9 GB). The figure scripts
  regenerate spectra on first run; use `--skip-fortran` only after a full run.
  `DOIT.sh` (figure 3) regenerates spectra from scratch and is slow — the single-force
  part alone took ~13 min on the authors' workstation, the full script runs past
  15 min; use `DOIT_no_rerun.sh` to re-plot from existing specs.
  Of the archived tuning sweep, only the three parameter files the drivers
  reference are included (`tests/tuning/auto_20260505_092926/{sf/case_0380,
  ex/case_0035, dc/case_0011}/parameters.par`); the sweep itself is re-runnable
  with `DO_TUNE.sh`, so the other 3,764 archived case files were dropped.
- The Python package (`src/combined/python/`) is included only as the import chain
  the figure scripts need: `sac.py` (imported by figures 5–8 and `tune_kgrid.py`),
  plus `__init__.py`, `run.py` and `solver.py`, which Python loads when importing
  `python.sac`. No figure script calls the Python solver — the Fortran binary does
  the computing — but the files must be present or figures 5–8 fail at import time.
  `__main__.py` and `verify_previous.py` are unimported and left out, as are the two
  Fortran verification scripts (dev checks, not figure inputs).
- Reference data under `data/reference/` keeps only the files the figure scripts
  read (model `hk` files, Kausel/Feng/GRTM/WenJian traces). The MATLAB
  implementations and solver outputs that used to sit next to them were dropped.
- Solver build artifacts, run outputs (`planeFK_*`, `results/`, `work/`),
  generated figures, and `__pycache__` are excluded (see `.gitignore`).

---

# Usage Manual

This repository provides a Fortran implementation of the combined `planeFK` solver plus Python scripts for reproducing the manuscript figures and tuning solver parameters.

## 1. Main components

### Fortran solver
The central executable is:

- `src/combined/fortran/planefk_all`

Its source is:

- `src/combined/fortran/planefk_all.f90`

It computes Green’s functions for three source families:

- `sf` — single force
- `ex` — explosion
- `dc` — double couple

### Figure scripts
The figure reproduction scripts live under `tests/`:

- `figure4/generate_figure4.py`
- `figure5/generate_figure5.py`
- `figure6/generate_figure6.py`
- `figure7/generate_figure7.py`
- `figure8/generate_figure8.py`

### Tuning script
Parameter sweeps for `dk`, `kmax`, and related controls are driven by:

- `DO_TUNE.sh`
- `tests/tune_kgrid.py`

---

## 2. Building the solver

From `src/combined/fortran/`:

```bash
make
```

This produces the executable `planefk_all` in the same directory.

If you change the Fortran source, rebuild before running any figure scripts or tuning sweeps.

---

## 3. Running the solver directly

The executable accepts a small CLI.

### Basic form

```bash
./planefk_all \
  --source sf \
  --depths 0.0 0.5 1.0 \
  --parameters-file /path/to/parameters.par \
  --model-file /path/to/hk \
  --output-root /path/to/results
```

### Required options

- `--source {sf|ex|dc}`
  - selects the source family
- `--depths ...`
  - one or more source depths in km
- `--parameters-file PATH`
  - control file with the numerical settings
- `--model-file PATH`
  - layered Earth model file
- `--output-root DIR`
  - root directory where `planeFK_<depth>/` folders are written

### Optional options

- `--dump-spec`
  - dump a wavenumber-domain spectrum table for one selected frequency
- `--spec-frequency-index N`
  - frequency bin to dump when using `--dump-spec`
- `--spec-kmax K`
  - upper wavenumber bound for the spectrum dump
- `--spec-output PATH`
  - explicit output file for the spectrum table

### Output layout

For each depth, the solver writes into:

```text
<output-root>/planeFK_<depth>/
```

with files like:

- `rt.hk.100.0`
- `rt.hk.100.1`
- `rt.hk.100.2`
- ...
- `junk.p`
- `junk.s`

The exact number of `rt.hk.100.*` files depends on the source family:

- `sf` → 6 components
- `ex` → 3 components
- `dc` → 9 components

---

## 4. Parameter file format

The solver reads a simple line-oriented parameter file where each line begins with a numeric value and may be followed by a comment.

The first 16 values have legacy meaning:

1. `sigma`
2. `nfft`
3. `dt`
4. `taper`
5. `tb`
6. `smth`
7. `f1`
8. `f2`
9. `pmin`
10. `pmax`
11. `dk`
12. `kc`
13. `zsrc`
14. `src_region`
15. `md_type`
16. `stype`

Optional tuning values can follow:

17. `k0_surface`
18. `c0_surface`
19. `c1_sf`
20. `c1_ex`
21. `c1_dc`
22. `sf_dk_refine_factor`
23. `sf_lowk_periods`

### Meaning of the main controls

- `sigma`
  - damping/sigma used in the frequency-domain transform
- `nfft`
  - FFT length
- `dt`
  - time sampling interval
- `taper`
  - cosine taper fraction in the frequency domain
- `tb`
  - time shift applied to the output traces
- `smth`
  - smoothing / oversampling factor for output
- `f1`, `f2`
  - frequency window controls
- `pmin`, `pmax`
  - slowness window controls
- `dk`
  - base wavenumber step scale
- `kc`
  - legacy wavenumber cutoff parameter
- `zsrc`
  - source depth in km
- `src_region`
  - source-region flag used by the legacy workflow
- `md_type`
  - model format selector
- `stype`
  - source type flag used by the legacy workflow

### Tuning values

The extra values are used to tune the manuscript-style `kmax` rules:

- `k0_surface`
- `c0_surface`
- `c1_sf`
- `c1_ex`
- `c1_dc`
- `sf_dk_refine_factor`
- `sf_lowk_periods`

These are the knobs explored by `DO_TUNE.sh`.

---

## 5. Model file format

The model file is a layered Earth description. The solver reads one layer per line.

The interpretation depends on `md_type`:

### `md_type = 1`
Each line provides explicit values for:

- thickness
- `vs`
- `vp`
- `rho`
- `qs`
- `qp`

### `md_type = 2`
The solver reconstructs `vp`, `rho`, and `qp` from the supplied values in the legacy-style format.

The layer file used by the figure scripts lives under the corresponding source directories, for example:

- `tests/figure4` uses `data/models/...`
- `tests/figure5` uses `lamb/...`
- `tests/figure6` and `figure7` use layered reference models
- `tests/figure8` uses layered double-couple reference models

---

## 6. Figure reproduction workflow

Each `generate_figure*.py` script follows the same general pattern:

1. build `planefk_all` unless `--skip-build` is set
2. run the solver for the requested depths
3. read the generated SAC-like outputs
4. read the reference traces or spectral tables
5. apply the plotting conventions for that figure
6. write one PDF per component or panel group

### Common options

Most figure scripts accept:

- `--depths ...`
- `--components ...`
- `--workdir ...` or `--work-root ...`
- `--figure-root ...`
- `--skip-build`
- `--skip-fortran`
- `--keep`

### `--skip-fortran`
Use this when the solver outputs already exist and you only want to replot.

### `--keep`
Keep the generated working directory after the script finishes.
This is helpful for repeated replotting or visual tuning.

---

## 7. Figure 4

### Purpose
Figure 4 compares exact and asymptotic kernels in the wavenumber domain for:

- single force
- explosion
- double couple

### Script

```bash
python3 tests/figure4/generate_figure4.py
```

### What it does

- invokes `planefk_all` with `--dump-spec`
- reads the dumped spectral rows
- plots exact vs asymptotic kernel curves against `k`
- uses the manuscript figure layout and labels

### Useful options

- `--sources sf ex dc`
- `--depths ...`
- `--frequency-index N`
- `--kmax K`
- `--radius R`

### Typical use for tuning

If you are adjusting `dk` / `kmax` behavior, rerun Figure 4 after changing the Fortran code or the tuning parameters.

---

## 8. Figure 5

### Purpose
Figure 5 compares SAM against analytical Lamb-problem references for a single-force source in a homogeneous half-space.

### Script

```bash
python3 tests/figure5/generate_figure5.py
```

### Notes

- bandpass: 0.001–0.5 Hz
- source depths: 0.0–5.0 km
- reference sources:
  - `Kausel2013` for the surface case
  - `HuJiang2024` for shallow sources
- output PDFs are written under `manuscript/figure_generated/`

### Useful options

- `--depths ...`
- `--components 33 13 31 11 22`
- `--skip-fortran`
- `--keep`

---

## 9. Figure 6

### Purpose
Figure 6 compares SAM and PTAM for a layered single-force source.

### Script

```bash
python3 tests/figure6/generate_figure6.py
```

### Components

- `0` → `u_z^0`
- `1` → `u_r^0`
- `3` → `u_z^1`
- `4` → `u_r^1`
- `5` → `u_\theta^1`

### Notes

- PTAM reference traces are loaded from the layered single-force output tree
- both SAM and PTAM traces are bandpass filtered before plotting
- both traces are detrended after filtering
- the figure uses a shared depth-dependent display gain so the wiggles are visually comparable across depths

---

## 10. Figure 7

### Purpose
Figure 7 compares SAM and PTAM for a layered explosion source.

### Script

```bash
python3 tests/figure7/generate_figure7.py
```

### Components

- `0` → `u_z^0`
- `1` → `u_r^0`

### Notes

- PTAM reference files use the WenJian explosion output tree
- component 0 PTAM is sign-flipped to match the manuscript convention
- both SAM and PTAM traces are filtered and detrended after filtering
- the figure uses the same depth-dependent display gain approach as Figure 6

---

## 11. Figure 8

### Purpose
Figure 8 compares SAM and PTAM for a layered double-couple source.

### Script

```bash
python3 tests/figure8/generate_figure8.py
```

### Components

- `0` → `u_z^0`
- `1` → `u_r^0`
- `3` → `u_z^1`
- `4` → `u_r^1`
- `5` → `u_\theta^1`
- `6` → `u_z^2`
- `7` → `u_r^2`
- `8` → `u_\theta^2`

### Notes

- PTAM references are loaded from the WenJian layered double-couple tree
- the script applies the same filtering and detrending workflow used in Figures 6 and 7
- for some panels at `depth=0.0`, PTAM may be omitted because the low-frequency implementation is unstable near `\omega \approx 0`
- the figure uses depth-dependent display gain so the wiggles are readable across depths

---

## 12. Replotting without regenerating solver output

If you only want to change the plotting style, gain, labels, or layout:

1. run the figure script once normally
2. rerun it with `--skip-fortran`
3. keep the work directory if you need repeated replotting:

```bash
python3 tests/figure7/generate_figure7.py --keep
python3 tests/figure7/generate_figure7.py --skip-fortran --keep
```

This avoids rerunning the Fortran solver.

---

## 13. Tuning `dk` and `kmax`

The repository includes `DO_TUNE.sh` as a sweep driver for solver tuning.

### What it sweeps

For each source family it explores combinations of:

- `dk-scales`
- `k0-surface-values`
- `c0-surface-values`
- `c1-values`
- SF-only refinement factors and low-`k` period controls

### How to run

From the repository root:

```bash
bash DO_TUNE.sh
```

### What it is for

Use this when you want to determine appropriate values for:

- base `dk`
- surface-source `kmax`
- depth-aware `kmax`
- SF low-`k` refinement

This is the workflow you would use after modifying the Fortran solver’s sampling or cutoff rules.

---

## 14. Tips for working with the solver

### If outputs look flat
- check the figure script’s display gain
- verify the selected depths and component mapping
- make sure you are plotting the correct source family

### If `--skip-fortran` fails
- the solver output directories may have been cleaned up
- rerun once without `--skip-fortran`
- then replot with `--skip-fortran --keep`

### If the waveforms look flipped
- check whether the plot is inverting the axis or negating the amplitude
- some figures intentionally use amplitude sign flips to match manuscript conventions

### If a depth is missing
- confirm the figure script’s depth list
- some figures intentionally omit certain depths depending on the reference data source

---

## 15. Where to look in the code

### Fortran solver internals
- `src/combined/fortran/planefk_all.f90`

### Figure reproduction
- `tests/figure4/generate_figure4.py`
- `tests/figure5/generate_figure5.py`
- `tests/figure6/generate_figure6.py`
- `tests/figure7/generate_figure7.py`
- `tests/figure8/generate_figure8.py`

### Tuning sweep
- `DO_TUNE.sh`
- `tests/tune_kgrid.py`

---

## 16. Typical end-to-end workflow

A common workflow is:

1. edit the Fortran solver
2. rebuild `planefk_all`
3. run `DO_TUNE.sh` to evaluate `dk` / `kmax`
4. run the relevant figure script
5. replot with `--skip-fortran` until the layout is right
6. update `pp.tex` if manuscript figure paths changed

---

## 17. Short reference commands

### Build

```bash
cd src/combined/fortran
make
```

### Run Figure 4

```bash
python3 tests/figure4/generate_figure4.py
```

### Run Figure 6

```bash
python3 tests/figure6/generate_figure6.py
```

### Run Figure 7

```bash
python3 tests/figure7/generate_figure7.py
```

### Run Figure 8

```bash
python3 tests/figure8/generate_figure8.py
```

### Tune `dk` and `kmax`

```bash
bash DO_TUNE.sh
```

---
