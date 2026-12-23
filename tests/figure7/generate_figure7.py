from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal


WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
COMBINED_ROOT = WORKSPACE_ROOT / "src" / "combined"
FORTRAN_ROOT = COMBINED_ROOT / "fortran"
if str(COMBINED_ROOT) not in sys.path:
    sys.path.insert(0, str(COMBINED_ROOT))

from python.sac import read_sac_like


DEFAULT_DEPTHS = [0.5 * i for i in range(11)]
COMPONENT_CONFIG = {
    "0": {"sam_component": 0, "ptam_suffix": ".10", "ptam_sign": -1.0, "title": r"$u_z^0$"},
    "1": {"sam_component": 1, "ptam_suffix": ".11", "ptam_sign": 1.0, "title": r"$u_r^0$"},
}
COMPONENT_ORDER = tuple(COMPONENT_CONFIG)
PLOT_TIME_MIN = 13.5
PLOT_TIME_MAX = 47.0
DEPTH_SPACING = 0.2
REFERENCE_SCALE = 200.0
SAM_SCALE = 200.0
TARGET_PEAK_AMPLITUDE = 0.07
REFERENCE_COLOR = "red"
SAM_COLOR = "black"
REFERENCE_LINEWIDTH = 2.0
SAM_LINEWIDTH = 0.2


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reproduce manuscript Figure 7 from the combined Fortran solver."
    )
    parser.add_argument("--depths", nargs="+", type=float, default=DEFAULT_DEPTHS)
    parser.add_argument("--components", nargs="+", choices=COMPONENT_ORDER, default=list(COMPONENT_ORDER))
    parser.add_argument(
        "--workdir",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure7" / "generated",
        help="Working directory for generated SAM outputs.",
    )
    parser.add_argument(
        "--figure-root",
        type=Path,
        default=WORKSPACE_ROOT / "manuscript" / "figure_generated",
        help="Destination for the final Figure 7 PDFs.",
    )
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--skip-fortran", action="store_true")
    parser.add_argument("--keep", action="store_true")
    return parser.parse_args()


def unique_depths(depths: list[float]) -> list[float]:
    ordered: list[float] = []
    for depth in depths:
        rounded = round(depth, 3)
        if rounded not in ordered:
            ordered.append(rounded)
    return ordered


def write_figure7_parameters(path: Path, depth: float) -> None:
    values = [
        "2           % sigma",
        "2048          % nfft",
        "0.02             % dt",
        "0.3           % taper",
        "150           % tb",
        "1.0           % smth",
        "0.0           % f1",
        "0.0           % f2",
        "0.0          % pmin",
        "1.0           % pmax",
        "0.3             % dk",
        "15           % kc",
        f"{depth}",
        "0.0            % source region",
        "1       % model type: 1.: full 2. use ratio",
        "0",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(values) + "\n")


def run_fortran(depths: list[float], workdir: Path, *, skip_build: bool) -> Path:
    if not skip_build:
        subprocess.run(["make", "-C", str(FORTRAN_ROOT)], check=True)

    exe = FORTRAN_ROOT / "planefk_all"
    model_file = WORKSPACE_ROOT / "tests" / "figure7" / "hk"
    if not model_file.exists():
        shutil.copyfile(
            WORKSPACE_ROOT / "data" / "reference" / "layered_ex" / "planeFK_ex0" / "hk",
            model_file,
        )

    output_root = workdir / "fortran" / "ex"
    for depth in depths:
        parameter_file = workdir / "params" / f"{depth:.3f}" / "parameters.par"
        write_figure7_parameters(parameter_file, depth)
        subprocess.run(
            [
                str(exe),
                "--source",
                "ex",
                "--depths",
                f"{depth:.3f}",
                "--parameters-file",
                str(parameter_file),
                "--model-file",
                str(model_file),
                "--output-root",
                str(output_root),
            ],
            check=True,
            cwd=FORTRAN_ROOT,
        )
        print(f"ex {depth:.3f}km -> {output_root / f'planeFK_{depth:.3f}'}")
    return output_root


def trace_time(trace) -> np.ndarray:
    if trace.indep is not None:
        return np.asarray(trace.indep)
    return trace.begin + trace.delta * np.arange(trace.npts, dtype=float)


def bandpass(trace, freqmin: float = 0.001, freqmax: float = 1.0):
    nyquist = 0.5 / trace.delta
    sos = signal.butter(4, [freqmin / nyquist, freqmax / nyquist], btype="bandpass", output="sos")
    filtered = signal.sosfiltfilt(sos, trace.data)
    return trace_time(trace), filtered


def load_sam_trace(output_root: Path, depth: float, component: str) -> tuple[np.ndarray, np.ndarray]:
    component_index = COMPONENT_CONFIG[component]["sam_component"]
    path = output_root / f"planeFK_{depth:.3f}" / f"rt.hk.100.{component_index}"
    trace = read_sac_like(path)
    time, data = bandpass(trace)
    return np.asarray(time), signal.detrend(np.asarray(data))


def load_reference_trace(depth: float, component: str) -> tuple[np.ndarray, np.ndarray]:
    config = COMPONENT_CONFIG[component]
    path = Path(
        WORKSPACE_ROOT / "data" / "reference" / "wenjian_output" / f"depth_{depth:.1f}0" / f"{depth:.2f}{config['ptam_suffix']}"
    )
    trace = read_sac_like(path)
    time, data = bandpass(trace)
    return np.asarray(time), signal.detrend(np.asarray(data)) * config["ptam_sign"]


def pair_gain(sam_data: np.ndarray, ref_data: np.ndarray) -> float:
    peak = max(
        float(np.max(np.abs(sam_data))) * SAM_SCALE,
        float(np.max(np.abs(ref_data))) * REFERENCE_SCALE,
    )
    if peak == 0.0:
        return 1.0
    return TARGET_PEAK_AMPLITUDE / peak


def depth_offset(depth: float, max_depth: float) -> float:
    return (max_depth - depth + 0.5) * DEPTH_SPACING


def plot_component(component: str, depths: list[float], output_root: Path, figure_root: Path) -> Path:
    config = COMPONENT_CONFIG[component]
    figure_root.mkdir(parents=True, exist_ok=True)
    figure_path = figure_root / f"figure7{component}.pdf"
    max_depth = max(depths)

    fig, ax = plt.subplots(figsize=(4.0, 8.0))
    for depth in depths:
        sam_time, sam_data = load_sam_trace(output_root, depth, component)
        ref_time, ref_data = load_reference_trace(depth, component)
        offset = depth_offset(depth, max_depth)

        sam_mask = (sam_time >= PLOT_TIME_MIN) & (sam_time <= PLOT_TIME_MAX)
        ref_mask = (ref_time >= PLOT_TIME_MIN) & (ref_time <= PLOT_TIME_MAX)
        gain = pair_gain(sam_data[sam_mask], ref_data[ref_mask])

        ax.plot(
            ref_time[ref_mask],
            ref_data[ref_mask] * REFERENCE_SCALE * gain + offset,
            color=REFERENCE_COLOR,
            linewidth=REFERENCE_LINEWIDTH,
        )
        ax.plot(
            sam_time[sam_mask],
            sam_data[sam_mask] * SAM_SCALE * gain + offset,
            color=SAM_COLOR,
            linewidth=SAM_LINEWIDTH,
        )
        ax.text(46.0, offset + 0.02, f"{depth:.1f}", fontsize=10, va="center", ha="right")

    ax.set_xlim(PLOT_TIME_MIN, PLOT_TIME_MAX)
    ax.set_ylim(0.0, 1.23)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("source depth (km)")
    ax.set_yticks(np.arange(0.0, 1.21, 0.2))
    ax.set_yticklabels([])
    ax.tick_params(left=True)
    ax.set_title(config["title"])
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)
    return figure_path


def main() -> int:
    args = parse_args()
    depths = unique_depths(args.depths)
    components: list[str] = []
    for component in args.components:
        if component not in components:
            components.append(component)

    output_root = args.workdir / "fortran" / "ex"
    if not args.skip_fortran:
        if args.workdir.exists():
            shutil.rmtree(args.workdir)
        args.workdir.mkdir(parents=True, exist_ok=True)
        output_root = run_fortran(depths, args.workdir, skip_build=args.skip_build)

    for component in components:
        figure_path = plot_component(component, depths, output_root, args.figure_root)
        print(f"{component}: figure -> {figure_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
