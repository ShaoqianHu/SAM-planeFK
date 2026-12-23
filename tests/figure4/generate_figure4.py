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
        "scale": 40.0,
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "sf" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "sf" / "hk",
    },
    "ex": {
        "tag": "b",
        "title": "explosion source",
        "asymptotic_col": 3,
        "scale": 10.0,
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "ex" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "ex" / "hk",
    },
    "dc": {
        "tag": "c",
        "title": "double couple source",
        "asymptotic_col": 9,
        "scale": 2,
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "dc" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "dc" / "hk",
    },
}
SOURCE_ORDER = tuple(SOURCE_CONFIG)
DEFAULT_DEPTHS = [round(0.1 + 0.4 * i, 3) for i in range(13)]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reproduce manuscript Figure 4 from the combined Fortran solver."
    )
    parser.add_argument("--sources", nargs="+", choices=SOURCE_ORDER, default=list(SOURCE_ORDER))
    parser.add_argument("--depths", nargs="+", type=float, default=DEFAULT_DEPTHS)
    parser.add_argument("--frequency-index", type=int, default=501)
    parser.add_argument("--kmax", type=float, default=40.0)
    parser.add_argument("--radius", type=float, default=1.0)
    parser.add_argument(
        "--work-root",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure4",
        help="Working directory for generated spec tables and PDFs.",
    )
    parser.add_argument(
        "--figure-root",
        type=Path,
        default=WORKSPACE_ROOT / "manuscript" / "figure_generated",
        help="Destination for the final Figure 4 PDFs.",
    )
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--skip-fortran", action="store_true")
    return parser.parse_args()


def unique_depths(depths: list[float]) -> list[float]:
    ordered: list[float] = []
    for depth in depths:
        rounded = round(depth, 3)
        if rounded not in ordered:
            ordered.append(rounded)
    return ordered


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


def plot_source(source_type: str, spec_paths: list[tuple[float, Path]], figure_root: Path, *, kmax: float, radius: float) -> Path:
    config = SOURCE_CONFIG[source_type]
    figure_root.mkdir(parents=True, exist_ok=True)
    figure_path = figure_root / f"figure4{config['tag']}.pdf"
    depths = [depth for depth, _ in spec_paths]
    min_depth = min(depths)
    max_depth = max(depths)

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    for depth, spec_path in spec_paths:
        data = np.loadtxt(spec_path)
        if data.ndim == 1:
            data = data[np.newaxis, :]

        mask = data[:, 0] <= kmax + 1e-9
        data = data[mask]
        k = data[:, 0]
        exact = data[:, 1]
        asymptotic = data[:, config["asymptotic_col"]]
        bessel = special.jv(0, k * radius)

        ax.plot(k, -exact * bessel * config["scale"] + depth, "b")
        ax.plot(k, -asymptotic * bessel * config["scale"] + depth, "r")

    ax.set_xlim(0, kmax)
    ax.set_ylim(max_depth + 0.4, min_depth - 0.4)
    ax.set_yticks(np.arange(0.0, 5.0 + 0.001, 0.5))
    ax.set_xlabel("k")
    ax.set_ylabel("source depth (km)")
    ax.set_title(config["title"])
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)

    return figure_path


def main() -> int:
    args = parse_args()
    sources: list[str] = []
    for source_type in args.sources:
        if source_type not in sources:
            sources.append(source_type)
    depths = unique_depths(args.depths)

    built = args.skip_build
    for source_type in sources:
        spec_paths: list[tuple[float, Path]] = []
        for depth in depths:
            if args.skip_fortran:
                spec_path = args.work_root / source_type / f"planeFK_{depth:0.3f}" / "spec" / f"{args.frequency_index:04d}.txt"
            else:
                spec_path = generate_spec(
                    source_type,
                    depth,
                    args.frequency_index,
                    args.kmax,
                    args.work_root,
                    skip_build=built,
                )
                built = True
            spec_paths.append((depth, spec_path))
            print(f"{source_type}: depth {depth:.3f} spec -> {spec_path}")
        figure_path = plot_source(source_type, spec_paths, args.figure_root, kmax=args.kmax, radius=args.radius)
        print(f"{source_type}: figure -> {figure_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
