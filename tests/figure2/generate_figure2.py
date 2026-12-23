from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import special


WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
FORTRAN_ROOT = WORKSPACE_ROOT / "src" / "combined" / "fortran"
SOURCE_CONFIG = {
    "sf": {
        "tag": "a",
        "title": "single force source",
        "asymptotic_col": 6,
        "ylim_raw": (-0.1, 0.1),
        "ylim_bessel": (-0.01, 0.01),
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "sf" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "sf" / "hk",
    },
    "ex": {
        "tag": "b",
        "title": "explosion source",
        "asymptotic_col": 3,
        "ylim_raw": (-4.0, 4.0),
        "ylim_bessel": (-0.2, 0.2),
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "ex" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "ex" / "hk",
    },
    "dc": {
        "tag": "c",
        "title": "double couple source",
        "asymptotic_col": 9,
        "ylim_raw": (-8.0, 8.0),
        "ylim_bessel": (-0.4, 0.4),
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "dc" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "dc" / "hk",
    },
}
SOURCE_ORDER = tuple(SOURCE_CONFIG)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reproduce manuscript Figure 2 from the combined Fortran solver."
    )
    parser.add_argument("--sources", nargs="+", choices=SOURCE_ORDER, default=list(SOURCE_ORDER))
    parser.add_argument("--depth", type=float, default=0.01)
    parser.add_argument("--frequency-index", type=int, default=501)
    parser.add_argument("--kmax", type=float, default=200.0)
    parser.add_argument(
        "--work-root",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure2",
        help="Working directory for generated spec tables and PDFs.",
    )
    parser.add_argument(
        "--figure-root",
        type=Path,
        default=WORKSPACE_ROOT / "manuscript" / "figure_generated",
        help="Destination for the final Figure 2 PDFs.",
    )
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--skip-fortran", action="store_true")
    return parser.parse_args()


def generate_spec(source_type: str, depth: float, frequency_index: int, kmax: float, work_root: Path, *, skip_build: bool) -> Path:
    config = SOURCE_CONFIG[source_type]
    if not skip_build:
        subprocess.run(["make", "-C", str(FORTRAN_ROOT)], check=True)

    source_root = work_root / source_type / f"planeFK_{depth:0.3f}"
    spec_path = source_root / "spec" / f"{frequency_index:04d}.txt"
    source_root.mkdir(parents=True, exist_ok=True)

    subprocess.run(
        [
            str(FORTRAN_ROOT / "planefk_all"),
            "--source",
            source_type,
            "--depths",
            f"{depth:.3f}",
            "--parameters-file",
            str(config["parameters"]),
            "--model-file",
            str(config["model"]),
            "--output-root",
            str(work_root / source_type),
            "--dump-spec",
            "--spec-frequency-index",
            str(frequency_index),
            "--spec-kmax",
            str(kmax),
            "--spec-output",
            str(spec_path),
        ],
        check=True,
        cwd=FORTRAN_ROOT,
    )
    return spec_path


def plot_source(source_type: str, spec_path: Path, figure_root: Path, *, kmax: float) -> tuple[Path, Path]:
    config = SOURCE_CONFIG[source_type]
    data = np.loadtxt(spec_path)
    if data.ndim == 1:
        data = data[np.newaxis, :]

    mask = data[:, 0] <= kmax + 1e-9
    data = data[mask]
    k = data[:, 0]
    exact = data[:, 1]
    asymptotic = data[:, config["asymptotic_col"]]
    bessel = special.jv(0, k)

    figure_root.mkdir(parents=True, exist_ok=True)
    raw_path = figure_root / f"figure2{config['tag']}1.pdf"
    bessel_path = figure_root / f"figure2{config['tag']}2.pdf"

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.plot(k, exact, "b", label="exact")
    ax.plot(k, asymptotic, "r", label="asymptotic")
    ax.set_xlim(0, kmax)
    ax.set_ylim(*config["ylim_raw"])
    ax.set_xlabel("k")
    ax.set_ylabel(r"$U_{11}$")
    ax.set_title(config["title"])
    ax.legend()
    fig.tight_layout()
    fig.savefig(raw_path)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.plot(k, exact * bessel, "b", label="exact")
    ax.plot(k, asymptotic * bessel, "r", label="asymptotic")
    ax.set_xlim(0, kmax)
    ax.set_ylim(*config["ylim_bessel"])
    ax.set_xlabel("k")
    ax.set_ylabel(r"$U_{11}J_0(kr)$")
    ax.set_title(config["title"])
    ax.legend()
    fig.tight_layout()
    fig.savefig(bessel_path)
    plt.close(fig)

    return raw_path, bessel_path


def main() -> int:
    args = parse_args()
    sources: list[str] = []
    for source_type in args.sources:
        if source_type not in sources:
            sources.append(source_type)

    built = args.skip_build
    for source_type in sources:
        if args.skip_fortran:
            spec_path = args.work_root / source_type / f"planeFK_{args.depth:0.3f}" / "spec" / f"{args.frequency_index:04d}.txt"
        else:
            spec_path = generate_spec(
                source_type,
                args.depth,
                args.frequency_index,
                args.kmax,
                args.work_root,
                skip_build=built,
            )
            built = True
        raw_path, bessel_path = plot_source(source_type, spec_path, args.figure_root, kmax=args.kmax)
        print(f"{source_type}: spec -> {spec_path}")
        print(f"{source_type}: figure -> {raw_path}")
        print(f"{source_type}: figure -> {bessel_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
