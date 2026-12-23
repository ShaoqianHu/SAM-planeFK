# `all_fortran`

Fortran port of the standalone `all/` planeFK solver.

## Build

```bash
make -C src/combined/fortran
```

## Run

```bash
./src/combined/fortran/planefk_all --source sf --depths 0 5
./src/combined/fortran/planefk_all --source ex --depths 0 5
./src/combined/fortran/planefk_all --source dc --depths 0 5
```

By default the executable uses:

- `src/combined/fortran/results/SOURCE/planeFK_SOURCE0/parameters.par`
- `src/combined/fortran/results/SOURCE/planeFK_SOURCE0/hk`
- output root `src/combined/fortran/results/SOURCE`

relative to the repository root.

## Verification

The two verification scripts (`verify_against_python.py`,
`verify_against_reference.py`) are not included in this package; they remain
in the authors' working tree. The figure scripts in `tests/` are the
reproduction workflow and call the Fortran binary directly.
