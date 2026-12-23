from __future__ import annotations

import argparse
import math
import shutil
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.special import j0


WORKSPACE_ROOT = Path(__file__).absolute().parents[2]
FORTRAN_ROOT = WORKSPACE_ROOT / "src" / "combined" / "fortran"
DEFAULT_PARAMETERS = {
    "sf": WORKSPACE_ROOT / "data" / "parameters" / "sf" / "parameters.par",
    "ex": WORKSPACE_ROOT / "data" / "parameters" / "ex" / "parameters.par",
    "dc": WORKSPACE_ROOT / "data" / "parameters" / "dc" / "parameters.par",
}
DEFAULT_MODELS = {
    "sf": WORKSPACE_ROOT / "data" / "models" / "sf" / "hk",
    "ex": WORKSPACE_ROOT / "data" / "models" / "ex" / "hk",
    "dc": WORKSPACE_ROOT / "data" / "models" / "dc" / "hk",
}
SOURCE_ORDER = ("sf", "ex", "dc")
SOURCE_TAG = {"sf": "a", "ex": "b", "dc": "c"}
MANUSCRIPT_FIGURE_ROOT = WORKSPACE_ROOT / "manuscript" / "figure_generated"
ERROR_CMAP = LinearSegmentedColormap.from_list(
    "figure3_lightblue",
    ["#ffffff", "#eef7ff", "#d6ecff", "#b6ddff", "#8fc8ff"],
)
ACCEPTANCE_LOG10 = -8.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Regenerate the Figure 3 kmax comparison data and panels."
    )
    parser.add_argument("--sources", nargs="+", choices=SOURCE_ORDER, default=list(SOURCE_ORDER))
    parser.add_argument("--depths", nargs="+", type=float, default=[0.0, 0.01])
    parser.add_argument(
        "--work-root",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure3",
        help="Working directory for regenerated spec tables.",
    )
    parser.add_argument(
        "--spec-root",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure3" / "sam_test",
        help="Directory for cached spectrum files.",
    )
    parser.add_argument(
        "--figure-root",
        type=Path,
        default=WORKSPACE_ROOT / "tests" / "figure3",
        help="Destination for the Figure 3 PDFs.",
    )
    parser.add_argument("--parameters-file", type=Path, default=None)
    parser.add_argument("--model-file", type=Path, default=None)
    parser.add_argument("--frequency-step", type=int, default=1)
    parser.add_argument("--kmax", type=float, default=200.0)
    parser.add_argument("--spec-dk", type=float, default=None)
    parser.add_argument("--coarse-grid", action="store_true", help="Use fewer frequencies and a smaller k-grid for validation runs.")
    parser.add_argument(
        "--mode",
        choices=("heatmap", "cutoff_summary", "tail_heatmap"),
        default="heatmap",
        help="Generate the original heatmap panels, a cutoff-summary figure, or a tail-residual heat map.",
    )
    parser.add_argument(
        "--tail-tolerance",
        type=float,
        default=1.0e-8,
        help="Tail-remainder tolerance used for the cutoff-summary figure.",
    )
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--skip-fortran", action="store_true")
    parser.add_argument("--keep", action="store_true")
    parser.add_argument(
        "--diagnostic",
        choices=("kernel", "kernel_j0"),
        default="kernel",
        help="Plot either the kernel mismatch alone or the mismatch weighted by J0(kr).",
    )
    parser.add_argument(
        "--distance-km",
        type=float,
        default=1.0,
        help="Epicentral distance used when --diagnostic=kernel_j0.",
    )
    parser.add_argument(
        "--figure-prefix",
        default="figure3",
        help="Output filename prefix for the Figure 3 panels.",
    )
    parser.add_argument(
        "--skip-manuscript-copy",
        action="store_true",
        help="Do not mirror generated PDFs into manuscript/figure_generated.",
    )
    parser.add_argument(
        "--compare-k0",
        action="store_true",
        help="Overlay comparison candidate rules on tail-heatmap panels.",
    )
    parser.add_argument(
        "--candidate-k0",
        type=float,
        default=None,
        help="Override the comparison candidate surface k0 value.",
    )
    parser.add_argument(
        "--candidate-alpha",
        type=float,
        default=None,
        help="Override the comparison candidate alpha coefficient in alpha*2πf/Vs.",
    )
    parser.add_argument(
        "--candidate-beta",
        type=float,
        default=None,
        help="Override the comparison candidate beta coefficient in beta*2πf/Vs.",
    )
    return parser.parse_args()


def leading_float(line: str) -> float | None:
    head = line.split("%", 1)[0].strip()
    if not head:
        return None
    token = head.split()[0]
    try:
        return float(token)
    except ValueError:
        return None


def load_parameter_values(path: Path) -> list[float]:
    values: list[float] = []
    for line in path.read_text().splitlines():
        value = leading_float(line)
        if value is not None:
            values.append(value)
    if len(values) < 16:
        raise ValueError(f"expected at least 16 parameter values in {path}")
    if len(values) < 23:
        values.extend([0.0] * (23 - len(values)))
    return values[:23]


def resolve_path(path: Path) -> Path:
    return path if path.is_absolute() else (WORKSPACE_ROOT / path).resolve()


def load_top_vs(path: Path) -> float:
    for line in path.read_text().splitlines():
        text = line.strip()
        if not text or text.startswith("#"):
            continue
        parts = text.split()
        if len(parts) < 2:
            continue
        return float(parts[1])
    raise ValueError(f"could not read top-layer V_s from {path}")


def frequency_indices(params: list[float], step: int, *, coarse_grid: bool) -> list[int]:
    nfft = int(round(params[1]))
    if nfft <= 0:
        raise ValueError("nfft must be positive")
    step = max(step, 1)
    if coarse_grid:
        step = max(step, 8)
    return list(range(1, nfft // 2 + 1, step))


def grtm_like_rule(
    freqs_hz: np.ndarray,
    depth: float,
    source_vs: float,
    params: list[float],
    *,
    scale: float,
) -> np.ndarray:
    omega = 2.0 * math.pi * freqs_hz
    pmin = np.abs(omega / max(source_vs, 1.0e-12))
    depth_eff = max(depth, 1.0e-12)
    freq_index = np.rint(freqs_hz * params[1] * params[2] + 1.0).astype(int)
    kcap = np.where(
        freq_index < 10,
        np.minimum(pmin + 2.0, 20.0 * pmin),
        np.minimum(pmin + 2.0, 2.0 * pmin),
    )
    base = np.maximum(
        pmin + 0.5,
        np.minimum(np.sqrt((3.0 / depth_eff) ** 2 + pmin ** 2), kcap),
    )
    return scale * base


def kmax_curve(
    freqs_hz: np.ndarray,
    depth: float,
    params: list[float],
    source_type: str,
    source_vs: float,
    *,
    k0_override: float | None = None,
    c0_override: float | None = None,
    pmax_scale: float = 1.0,
    alpha_override: float | None = None,
    beta_override: float | None = None,
    c1_override: float | None = None,
) -> np.ndarray:
    if (
        k0_override is None
        and c0_override is None
        and pmax_scale == 1.0
        and alpha_override is None
        and beta_override is None
        and c1_override is None
    ):
        omega = 2.0 * math.pi * freqs_hz
        pmin = np.abs(omega / max(source_vs, 1.0e-12))
        depth_eff = max(depth, 1.0e-12)
        kcap = pmin + 10.0
        base = np.maximum(
            pmin + 1.0,
            np.minimum(np.sqrt((6.0 / depth_eff) ** 2 + pmin ** 2), kcap),
        )
        return 1.1 * base

    base_pmax = params[9] / max(source_vs, 1.0e-12)
    slope_unit = (2.0 * math.pi) / max(source_vs, 1.0e-12)
    pmax = base_pmax * pmax_scale
    default_k0 = 5.0
    default_alpha = 1.05
    default_beta = 1.15
    k0_surface = k0_override if k0_override is not None else default_k0
    c0_surface = c0_override if c0_override is not None else 2.0
    c1_lookup = {"sf": params[18] if params[18] != 0.0 else 3.0, "ex": params[19] if params[19] != 0.0 else 3.0, "dc": params[20] if params[20] != 0.0 else 20.0}
    linear_term = default_alpha * freqs_hz * slope_unit
    if alpha_override is not None:
        linear_term = alpha_override * freqs_hz * slope_unit
    elif pmax_scale != 1.0:
        linear_term = freqs_hz * pmax
    c0_term = default_beta * freqs_hz * slope_unit
    if beta_override is not None:
        c0_term = beta_override * freqs_hz * slope_unit
    elif c0_override is not None or pmax_scale != 1.0:
        c0_term = c0_surface * freqs_hz * pmax
    surface = np.maximum(k0_surface + linear_term, c0_term)
    if depth <= 1.0e-12:
        return surface
    c1 = c1_override if c1_override is not None else c1_lookup[source_type]
    return np.minimum(surface, np.sqrt((c1 / depth) ** 2 + linear_term ** 2))


def load_spec_array(path: Path) -> np.ndarray:
    if not path.exists() or path.stat().st_size == 0:
        raise ValueError(f"empty spectrum file {path}")
    try:
        data = np.loadtxt(path)
    except Exception as exc:
        raise ValueError(f"invalid spectrum file {path}") from exc
    if data.size == 0:
        raise ValueError(f"empty spectrum file {path}")
    if data.ndim == 1:
        data = data[np.newaxis, :]
    if data.shape[1] < 2:
        raise ValueError(f"incomplete spectrum file {path}")
    return data


def generate_spec_file(
    source_type: str,
    depth: float,
    frequency_index: int,
    kmax: float,
    work_root: Path,
    spec_root: Path,
    parameters_file: Path,
    model_file: Path,
    *,
    spec_dk: float | None,
    skip_build: bool,
    built: bool,
) -> bool:
    if not built and not skip_build:
        subprocess.run(["make", "-C", str(FORTRAN_ROOT)], check=True)
        built = True

    spec_dir = spec_root / source_type / f"planeFK_{depth:0.3f}" / "spec"
    spec_dir.mkdir(parents=True, exist_ok=True)
    spec_path = spec_dir / f"{frequency_index:04d}.txt"
    if spec_path.exists():
        try:
            load_spec_array(spec_path)
            return built
        except ValueError:
            spec_path.unlink()

    command = [
        str(FORTRAN_ROOT / "planefk_all"),
        "--source",
        source_type,
        "--depths",
        f"{depth:.3f}",
        "--parameters-file",
        str(parameters_file),
        "--model-file",
        str(model_file),
        "--output-root",
        str(work_root / source_type),
        "--dump-spec",
        "--spec-frequency-index",
        str(frequency_index),
        "--spec-kmax",
        str(kmax),
        "--spec-output",
        str(spec_path),
    ]
    if spec_dk is not None:
        command.extend(["--spec-dk", str(spec_dk)])

    subprocess.run(
        command,
        check=True,
        cwd=FORTRAN_ROOT,
    )
    return built


def weighted_kernel_difference(
    data: np.ndarray,
    exact_col: int,
    asym_col: int,
    diagnostic: str,
    distance_km: float,
) -> np.ndarray:
    diff = np.abs(data[:, exact_col] - data[:, asym_col])
    if diagnostic == "kernel_j0":
        diff = diff * np.abs(j0(data[:, 0] * distance_km))
    return diff


def minimum_acceptable_cutoff(
    spec_paths: list[Path],
    freq_indices: list[int],
    params: list[float],
    exact_col: int,
    asym_col: int,
    diagnostic: str,
    distance_km: float,
    tail_tolerance: float,
) -> tuple[np.ndarray, np.ndarray]:
    freqs_hz: list[float] = []
    cutoffs: list[float] = []
    for spec_path, idx in zip(spec_paths, freq_indices):
        data = load_spec_array(spec_path)
        k = data[:, 0]
        diff = weighted_kernel_difference(data, exact_col, asym_col, diagnostic, distance_km)
        if k.size < 2:
            continue
        dk = float(np.median(np.diff(k)))
        tail = np.cumsum(diff[::-1]) * dk
        tail = tail[::-1]
        acceptable = np.where(tail <= tail_tolerance)[0]
        cutoff = k[acceptable[0]] if acceptable.size else k[-1]
        freqs_hz.append((idx - 1) / (params[1] * params[2]))
        cutoffs.append(cutoff)
    return np.array(freqs_hz, dtype=float), np.array(cutoffs, dtype=float)


def plot_cutoff_summary(
    source_type: str,
    depth: float,
    spec_paths: list[Path],
    freq_indices: list[int],
    params: list[float],
    source_vs: float,
    figure_root: Path,
    *,
    diagnostic: str,
    distance_km: float,
    figure_prefix: str,
    tail_tolerance: float,
) -> Path:
    exact_col = {"sf": 1, "ex": 1, "dc": 1}[source_type]
    asym_col = {"sf": 6, "ex": 3, "dc": 9}[source_type]
    freqs_hz, cutoff_curve = minimum_acceptable_cutoff(
        spec_paths,
        freq_indices,
        params,
        exact_col,
        asym_col,
        diagnostic,
        distance_km,
        tail_tolerance,
    )
    rule_curve = kmax_curve(freqs_hz, depth, params, source_type, source_vs)

    figure_root.mkdir(parents=True, exist_ok=True)
    panel_index = 1 if depth <= 1.0e-12 else 2
    figure_path = figure_root / f"{figure_prefix}{SOURCE_TAG[source_type]}{panel_index}.pdf"

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.plot(freqs_hz, cutoff_curve, color="black", lw=2.0, label="minimum acceptable cutoff")
    ax.plot(freqs_hz, rule_curve, color="red", lw=2.0, label="selected rule")
    ax.set_xlabel(r"$\omega$ (Hz)")
    ax.set_ylabel("k")
    title_depth = "0" if depth <= 1.0e-12 else f"{depth:.2f}"
    ax.set_title(f"{source_type_mapping(source_type)} source (h={title_depth} km)")
    ax.legend(frameon=False, loc="best")
    ax.set_ylim(bottom=0.0)
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)
    return figure_path


def tail_residual_image(
    spec_paths: list[Path],
    freq_indices: list[int],
    params: list[float],
    exact_col: int,
    asym_col: int,
    diagnostic: str,
    distance_km: float,
    kmax: float,
    grid_n: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    freqs_hz = np.array([(idx - 1) / (params[1] * params[2]) for idx in freq_indices], dtype=float)
    k_grid = np.linspace(0.0, kmax, grid_n)
    image = np.full((grid_n, len(spec_paths)), np.nan, dtype=float)
    for col, spec_path in enumerate(spec_paths):
        if not spec_path.exists():
            continue
        try:
            data = load_spec_array(spec_path)
        except ValueError:
            continue
        k = data[:, 0]
        diff = weighted_kernel_difference(data, exact_col, asym_col, diagnostic, distance_km)
        if k.size < 2:
            continue
        dk = float(np.median(np.diff(k)))
        tail = np.cumsum(diff[::-1]) * dk
        tail = tail[::-1]
        valid = (k_grid >= k[0]) & (k_grid <= k[-1])
        if np.any(valid):
            image[valid, col] = np.interp(k_grid[valid], k, np.log10(np.maximum(tail, 1.0e-16)))
    return freqs_hz, k_grid, image


def candidate_rule_styles(
    candidate_k0: float | None,
    candidate_alpha: float | None,
    candidate_beta: float | None,
) -> list[tuple[float, float | None, float | None, str, str]]:
    if candidate_k0 is not None or candidate_alpha is not None or candidate_beta is not None:
        k0 = 3.0 if candidate_k0 is None else candidate_k0
        alpha = 1.9 if candidate_alpha is None else candidate_alpha
        beta = alpha if candidate_beta is None else candidate_beta
        return [
            (2.0, None, None, "red", "selected rule"),
            (k0, alpha, beta, "#1e88e5", f"candidate (k0={k0:.1f}, α={alpha:.2f}, β={beta:.2f})"),
        ]
    return [
        (2.0, None, None, "red", "selected rule"),
        (2.5, 1.00, 2.00, "#d81b60", "candidate A"),
        (3.0, 1.10, 2.20, "#1e88e5", "candidate B"),
        (3.0, 1.15, 2.30, "#43a047", "candidate C"),
    ]


def tail_legend_enabled(figure_prefix: str, source_type: str, panel_index: int) -> bool:
    return figure_prefix == "tailj" and source_type == "sf" and panel_index == 1


def plot_tail_heatmap(
    source_type: str,
    depth: float,
    spec_paths: list[Path],
    freq_indices: list[int],
    params: list[float],
    source_vs: float,
    figure_root: Path,
    *,
    diagnostic: str,
    distance_km: float,
    figure_prefix: str,
    kmax: float,
    coarse_grid: bool,
    compare_k0: bool,
    candidate_k0: float | None,
    candidate_alpha: float | None,
    candidate_beta: float | None,
) -> Path:
    exact_col = {"sf": 1, "ex": 1, "dc": 1}[source_type]
    asym_col = {"sf": 6, "ex": 3, "dc": 9}[source_type]
    grid_n = 101 if coarse_grid else 401
    freqs_hz, k_grid, image = tail_residual_image(
        spec_paths,
        freq_indices,
        params,
        exact_col,
        asym_col,
        diagnostic,
        distance_km,
        kmax,
        grid_n,
    )
    kmax_line = kmax_curve(freqs_hz, depth, params, source_type, source_vs)
    reference_curves = reference_kmax_curves(freqs_hz, depth, source_vs, params)

    figure_root.mkdir(parents=True, exist_ok=True)
    panel_index = 1 if depth <= 1.0e-12 else 2
    figure_path = figure_root / f"{figure_prefix}{SOURCE_TAG[source_type]}{panel_index}.pdf"

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    finite = image[np.isfinite(image)]
    vmin = np.percentile(finite, 2.0) if finite.size else -8.0
    vmax = np.percentile(finite, 98.0) if finite.size else 0.0
    im = ax.imshow(
        image,
        aspect="auto",
        origin="upper",
        extent=[freqs_hz[0], freqs_hz[-1], kmax, 0.0],
        cmap=ERROR_CMAP,
        vmin=vmin,
        vmax=vmax,
    )
    if compare_k0:
        for candidate_k0_value, alpha, beta, color, label in candidate_rule_styles(
            candidate_k0,
            candidate_alpha,
            candidate_beta,
        ):
            candidate_line = kmax_curve(
                freqs_hz,
                depth,
                params,
                source_type,
                source_vs,
                k0_override=candidate_k0_value,
                alpha_override=alpha,
                beta_override=beta,
            )
            ax.plot(freqs_hz, np.minimum(candidate_line, kmax), color=color, lw=2.0, label=label)
    else:
        ax.plot(
            freqs_hz,
            np.minimum(kmax_line, kmax),
            color="red",
            lw=0.0,
            marker="o",
            markersize=3.0,
            markerfacecolor="white",
            markeredgecolor="red",
            markeredgewidth=0.8,
            markevery=max(1, len(freqs_hz) // 24),
            label="selected rule",
            zorder=6,
        )
    ax.plot(freqs_hz, np.minimum(reference_curves["PyGRT"], kmax), color="black", lw=1.2, ls="--", label="PyGRT")
    ax.plot(freqs_hz, np.minimum(reference_curves["GRTM"], kmax), color="#6b3fa0", lw=1.8, ls="-.", label="GRTM")
    ax.plot(freqs_hz, np.minimum(reference_curves["FGRTM"], kmax), color="#009688", lw=1.2, ls=":", label="FGRTM")
    ax.plot(freqs_hz, np.minimum(reference_curves["CPS"], kmax), color="#ff9800", lw=1.2, ls="--", label="CPS")
    ax.set_xlim(freqs_hz[0], freqs_hz[-1])
    ax.set_ylim(kmax, 0.0)
    ax.set_xlabel(r"$\omega$ (Hz)")
    ax.set_ylabel("k")
    title_depth = "0" if depth <= 1.0e-12 else f"{depth:.2f}"
    ax.set_title(f"{source_type_mapping(source_type)} source (h={title_depth} km)")
    if tail_legend_enabled(figure_prefix, source_type, panel_index):
        ax.legend(frameon=False, fontsize=8, loc="upper right")
    colorbar = fig.colorbar(im, ax=ax)
    colorbar.set_label(r"$\log_{10}$ tail residual")
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)
    return figure_path


def reference_kmax_curves(
    freqs_hz: np.ndarray,
    depth: float,
    source_vs: float,
    params: list[float],
) -> dict[str, np.ndarray]:
    omega = 2.0 * math.pi * freqs_hz
    vmin = max(source_vs, 1.0e-12)
    depth_eff_pygrt = max(depth, 1.0)
    pygrt = np.sqrt(((5.0 * math.pi) / depth_eff_pygrt) ** 2 + ((1.15 * omega) / vmin) ** 2)

    pmin = np.abs(omega / vmin)
    dzmax = max(depth, 0.01)
    grtm = np.where(
        dzmax < 0.2,
        np.minimum(pmin + 2.0, 2.0 * pmin),
        np.sqrt((3.0 / dzmax) ** 2 + pmin ** 2),
    )
    grtm = np.maximum(grtm, pmin + 0.5)
    fgrtm = grtm.copy()
    grtm = 1.1 * grtm

    avg_thickness = 22.04
    deff = max(depth, avg_thickness)
    cps = (5.0 / deff) + 4.0 * omega / vmin

    return {
        "PyGRT": pygrt,
        "GRTM": grtm,
        "FGRTM": fgrtm,
        "CPS": cps,
    }

def plot_panel(
    source_type: str,
    depth: float,
    spec_paths: list[Path],
    freq_indices: list[int],
    params: list[float],
    source_vs: float,
    figure_root: Path,
    *,
    kmax: float,
    coarse_grid: bool,
    diagnostic: str,
    distance_km: float,
    figure_prefix: str,
    mirror_to_manuscript: bool,
) -> Path:
    exact_col = {"sf": 1, "ex": 1, "dc": 1}[source_type]
    asym_col = {"sf": 6, "ex": 3, "dc": 9}[source_type]
    freqs_hz = np.array([(idx - 1) / (params[1] * params[2]) for idx in freq_indices], dtype=float)
    grid_n = 101 if coarse_grid else 401
    image = np.full((grid_n, len(spec_paths)), np.nan, dtype=float)
    k_grid = np.linspace(0.0, kmax, grid_n)

    for col, spec_path in enumerate(spec_paths):
        if not spec_path.exists():
            continue
        try:
            data = load_spec_array(spec_path)
        except ValueError:
            continue
        k = data[:, 0]
        diff = np.abs(data[:, exact_col] - data[:, asym_col])
        if diagnostic == "kernel_j0":
            diff = diff * np.abs(j0(k * distance_km))
        err = np.log10(np.maximum(diff, 1.0e-16))
        valid = (k_grid >= k[0]) & (k_grid <= k[-1])
        if np.any(valid):
            image[valid, col] = np.interp(k_grid[valid], k, err)

    kmax_line = kmax_curve(freqs_hz, depth, params, source_type, source_vs)

    figure_root.mkdir(parents=True, exist_ok=True)
    panel_index = 1 if depth <= 1.0e-12 else 2
    figure_path = figure_root / f"{figure_prefix}{SOURCE_TAG[source_type]}{panel_index}.pdf"

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    finite = image[np.isfinite(image)]
    vmin = np.percentile(finite, 2.0) if finite.size else ACCEPTANCE_LOG10
    vmax = np.percentile(finite, 98.0) if finite.size else 0.0
    vmax = max(vmax, ACCEPTANCE_LOG10 + 1.0e-6)
    im = ax.imshow(
        image,
        aspect="auto",
        origin="upper",
        extent=[freqs_hz[0], freqs_hz[-1], kmax, 0.0],
        cmap=ERROR_CMAP,
        vmin=vmin,
        vmax=vmax,
    )
    if finite.size and np.nanmin(image) <= ACCEPTANCE_LOG10 <= np.nanmax(image):
        ax.contour(
            freqs_hz,
            k_grid,
            image,
            levels=[ACCEPTANCE_LOG10],
            colors="navy",
            linewidths=1.2,
            linestyles="--",
        )
    ax.plot(freqs_hz, np.minimum(kmax_line, kmax), color="red", lw=2.0)
    ax.set_xlim(freqs_hz[0], freqs_hz[-1])
    ax.set_ylim(kmax, 0.0)
    ax.set_xlabel(r"$\omega$ (Hz)")
    ax.set_ylabel("k")
    title_depth = "0" if depth <= 1.0e-12 else f"{depth:.2f}"
    ax.set_title(f"{source_type_mapping(source_type)} source (h={title_depth} km)")
    colorbar = fig.colorbar(im, ax=ax)
    label = r"$\log_{10}|F(\omega, k) - F_0(\omega, k)|$"
    if diagnostic == "kernel_j0":
        label = r"$\log_{10}\left(|F(\omega, k) - F_0(\omega, k)|\,|J_0(kr)|\right)$"
    colorbar.set_label(label)
    fig.tight_layout()
    fig.savefig(figure_path)
    plt.close(fig)
    if mirror_to_manuscript and figure_prefix == "figure3":
        mirror_figure(figure_path)
    return figure_path


def mirror_figure(figure_path: Path) -> None:
    MANUSCRIPT_FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    shutil.copy2(figure_path, MANUSCRIPT_FIGURE_ROOT / figure_path.name)


def source_type_mapping(source_type: str) -> str:
    return {"sf": "single force", "ex": "explosion", "dc": "double couple"}[source_type]


def main() -> int:
    args = parse_args()
    sources: list[str] = []
    for source_type in args.sources:
        if source_type not in sources:
            sources.append(source_type)

    built = args.skip_build
    work_root = resolve_path(args.work_root)
    spec_root = resolve_path(args.spec_root)
    figure_root = resolve_path(args.figure_root)
    parameters_override = resolve_path(args.parameters_file) if args.parameters_file is not None else None
    model_override = resolve_path(args.model_file) if args.model_file is not None else None

    for source_type in sources:
        parameters_file = parameters_override or DEFAULT_PARAMETERS[source_type]
        model_file = model_override or DEFAULT_MODELS[source_type]
        params = load_parameter_values(parameters_file)
        freq_indices = frequency_indices(params, args.frequency_step, coarse_grid=args.coarse_grid)
        source_vs = load_top_vs(model_file)

        if not args.keep and not args.skip_fortran:
            panel_root = work_root / source_type
            if panel_root.exists():
                shutil.rmtree(panel_root)

        for depth in args.depths:
            for idx in freq_indices:
                if args.skip_fortran:
                    continue
                built = generate_spec_file(
                    source_type,
                    depth,
                    idx,
                    args.kmax,
                    work_root,
                    spec_root,
                    parameters_file,
                    model_file,
                    spec_dk=args.spec_dk,
                    skip_build=args.skip_build,
                    built=built,
                )

            spec_paths = [
                spec_root / source_type / f"planeFK_{depth:0.3f}" / "spec" / f"{idx:04d}.txt"
                for idx in freq_indices
            ]
            if args.mode == "cutoff_summary":
                figure_path = plot_cutoff_summary(
                    source_type,
                    depth,
                    spec_paths,
                    freq_indices,
                    params,
                    source_vs,
                    figure_root,
                    diagnostic=args.diagnostic,
                    distance_km=args.distance_km,
                    figure_prefix=args.figure_prefix,
                    tail_tolerance=args.tail_tolerance,
                )
            elif args.mode == "tail_heatmap":
                figure_path = plot_tail_heatmap(
                    source_type,
                    depth,
                    spec_paths,
                    freq_indices,
                    params,
                    source_vs,
                    figure_root,
                    diagnostic=args.diagnostic,
                    distance_km=args.distance_km,
                    figure_prefix=args.figure_prefix,
                    kmax=args.kmax,
                    coarse_grid=args.coarse_grid,
                    compare_k0=args.compare_k0,
                    candidate_k0=args.candidate_k0,
                    candidate_alpha=args.candidate_alpha,
                    candidate_beta=args.candidate_beta,
                )
            else:
                figure_path = plot_panel(
                    source_type,
                    depth,
                    spec_paths,
                    freq_indices,
                    params,
                    source_vs,
                    figure_root,
                    kmax=args.kmax,
                    coarse_grid=args.coarse_grid,
                    diagnostic=args.diagnostic,
                    distance_km=args.distance_km,
                    figure_prefix=args.figure_prefix,
                    mirror_to_manuscript=not args.skip_manuscript_copy,
                )
            print(f"{source_type}: depth {depth:.3f} figure -> {figure_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
