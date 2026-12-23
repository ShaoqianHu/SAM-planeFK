from __future__ import annotations

import argparse
import csv
import itertools
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np


WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
COMBINED_ROOT = WORKSPACE_ROOT / "src" / "combined"
FORTRAN_ROOT = COMBINED_ROOT / "fortran"
if str(COMBINED_ROOT) not in sys.path:
    sys.path.insert(0, str(COMBINED_ROOT))

from python.sac import read_sac_like


PARAMETER_LABELS = [
    "sigma",
    "nfft",
    "dt",
    "taper",
    "tb",
    "smth",
    "f1",
    "f2",
    "pmin",
    "pmax",
    "dk",
    "kc",
    "zsrc",
    "src_region",
    "md_type",
    "stype",
    "k0_surface",
    "c0_surface",
    "c1_sf",
    "c1_ex",
    "c1_dc",
    "sf_dk_refine_factor",
    "sf_lowk_periods",
]

SOURCE_CONFIG = {
    "sf": {
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "sf" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "sf" / "hk",
        "components": [0, 1, 2, 3, 4, 5],
        "default_c1": 3.0,
        "default_refine_factors": [0.25, 0.5, 1.0],
        "default_lowk_periods": [2.0, 4.0, 6.0, 8.0],
        "reference_c1": 6.0,
        "reference_refine_factor": 0.25,
        "reference_lowk_periods": 8.0,
    },
    "ex": {
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "ex" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "ex" / "hk",
        "components": [0, 1, 2],
        "default_c1": 3.0,
        "default_refine_factors": [1.0],
        "default_lowk_periods": [4.0],
        "reference_c1": 6.0,
        "reference_refine_factor": 1.0,
        "reference_lowk_periods": 4.0,
    },
    "dc": {
        "parameters": WORKSPACE_ROOT / "data" / "parameters" / "dc" / "parameters.par",
        "model": WORKSPACE_ROOT / "data" / "models" / "dc" / "hk",
        "components": [0, 1, 2, 3, 4, 5, 6, 7, 8],
        "default_c1": 20.0,
        "default_refine_factors": [1.0],
        "default_lowk_periods": [4.0],
        "reference_dk_scale": 0.22,
        "reference_k0_surface": 2.0,
        "reference_c0_surface": 2.0,
        "default_dk_scales": [0.19, 0.20, 0.22, 0.25],
        "default_k0_surface_values": [2.0],
        "default_c0_surface_values": [2.0],
        "reference_c1": 30.0,
        "reference_refine_factor": 1.0,
        "reference_lowk_periods": 4.0,
    },
}
SOURCE_ORDER = tuple(SOURCE_CONFIG)
DEFAULT_DEPTHS = [0.0, 0.1, 0.5, 1.0]


@dataclass(frozen=True)
class TuningCase:
    name: str
    dk_scale: float
    k0_surface: float
    c0_surface: float
    c1_value: float
    sf_dk_refine_factor: float
    sf_lowk_periods: float


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Sweep dk/kmax tuning parameters for the combined Fortran solver, "
            "compare candidate waveforms against a denser internal reference, "
            "and write ranked CSV summaries."
        )
    )
    parser.add_argument("--source", choices=SOURCE_ORDER, default="sf")
    parser.add_argument("--depths", nargs="+", type=float, default=DEFAULT_DEPTHS)
    parser.add_argument("--components", nargs="+", type=int)
    parser.add_argument(
        "--workdir",
        type=Path,
        default=None,
        help="Working directory for parameter files, outputs, and CSV summaries. Defaults to tests/tuning/generated/<source>.",
    )
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--keep", action="store_true", help="Keep an existing workdir instead of deleting it first.")
    parser.add_argument("--time-min", type=float, default=None)
    parser.add_argument("--time-max", type=float, default=None)
    parser.add_argument("--reference-dk-scale", type=float, default=None)
    parser.add_argument("--reference-k0-surface", type=float, default=None)
    parser.add_argument("--reference-c0-surface", type=float, default=None)
    parser.add_argument("--reference-c1", type=float, default=None)
    parser.add_argument("--reference-sf-dk-refine-factor", type=float, default=None)
    parser.add_argument("--reference-sf-lowk-periods", type=float, default=None)
    parser.add_argument("--dk-scales", nargs="+", type=float, default=None)
    parser.add_argument("--k0-surface-values", nargs="+", type=float, default=None)
    parser.add_argument("--c0-surface-values", nargs="+", type=float, default=None)
    parser.add_argument("--c1-values", nargs="+", type=float, default=None)
    parser.add_argument("--sf-dk-refine-factors", nargs="+", type=float, default=None)
    parser.add_argument("--sf-lowk-periods-values", nargs="+", type=float, default=None)
    parser.add_argument(
        "--max-cases",
        type=int,
        default=None,
        help="Limit the number of candidate combinations after Cartesian expansion.",
    )
    return parser.parse_args()


def unique_depths(depths: list[float]) -> list[float]:
    ordered: list[float] = []
    for depth in depths:
        rounded = round(depth, 3)
        if rounded not in ordered:
            ordered.append(rounded)
    return ordered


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
    defaults = [
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    ]
    return values[:16] + defaults


def write_parameter_file(path: Path, values: list[float]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"{value:.10g}    % {label}" for value, label in zip(values, PARAMETER_LABELS)]
    path.write_text("\n".join(lines) + "\n")


def build_parameter_values(base_values: list[float], source: str, case: TuningCase) -> list[float]:
    values = list(base_values)
    if len(values) < len(PARAMETER_LABELS):
        values.extend([0.0] * (len(PARAMETER_LABELS) - len(values)))

    values[10] = case.dk_scale
    values[16] = case.k0_surface
    values[17] = case.c0_surface
    values[18] = values[18] if values[18] != 0.0 else SOURCE_CONFIG["sf"]["default_c1"]
    values[19] = values[19] if values[19] != 0.0 else SOURCE_CONFIG["ex"]["default_c1"]
    values[20] = values[20] if values[20] != 0.0 else SOURCE_CONFIG["dc"]["default_c1"]
    values[21] = case.sf_dk_refine_factor
    values[22] = case.sf_lowk_periods

    if source == "sf":
        values[18] = case.c1_value
    elif source == "ex":
        values[19] = case.c1_value
    else:
        values[20] = case.c1_value
    return values


def trace_time(path: Path) -> tuple[np.ndarray, np.ndarray]:
    trace = read_sac_like(path)
    if trace.indep is not None:
        time = np.asarray(trace.indep, dtype=float)
    else:
        time = trace.begin + trace.delta * np.arange(trace.npts, dtype=float)
    return time, np.asarray(trace.data, dtype=float)


def align_trace_pair(
    ref_time: np.ndarray,
    ref_data: np.ndarray,
    cand_time: np.ndarray,
    cand_data: np.ndarray,
    *,
    time_min: float | None,
    time_max: float | None,
) -> tuple[np.ndarray, np.ndarray]:
    start = max(ref_time[0], cand_time[0])
    end = min(ref_time[-1], cand_time[-1])
    if time_min is not None:
        start = max(start, time_min)
    if time_max is not None:
        end = min(end, time_max)
    mask = (ref_time >= start) & (ref_time <= end)
    time = ref_time[mask]
    if time.size == 0:
        raise ValueError("no overlapping time samples in selected window")
    cand_interp = np.interp(time, cand_time, cand_data)
    return ref_data[mask], cand_interp


def waveform_metrics(
    ref_data: np.ndarray,
    cand_data: np.ndarray,
) -> tuple[float, float, float]:
    diff = cand_data - ref_data
    ref_norm = float(np.linalg.norm(ref_data))
    rel_l2 = float(np.linalg.norm(diff) / max(ref_norm, 1.0e-12))
    rel_linf = float(np.max(np.abs(diff)) / max(float(np.max(np.abs(ref_data))), 1.0e-12))
    corr_num = float(np.dot(ref_data, cand_data))
    corr_den = max(float(np.linalg.norm(ref_data) * np.linalg.norm(cand_data)), 1.0e-12)
    corr = corr_num / corr_den
    return rel_l2, rel_linf, corr


def run_solver_case(
    source: str,
    depths: list[float],
    parameter_file: Path,
    model_file: Path,
    output_root: Path,
    *,
    skip_build: bool,
    built: bool,
) -> bool:
    if not built and not skip_build:
        subprocess.run(["make", "-C", str(FORTRAN_ROOT)], check=True)
        built = True

    subprocess.run(
        [
            str(FORTRAN_ROOT / "planefk_all"),
            "--source",
            source,
            "--depths",
            *[f"{depth:.3f}" for depth in depths],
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
    return built


def validate_case_outputs(
    depths: list[float],
    components: list[int],
    output_root: Path,
) -> None:
    missing: list[str] = []
    for depth in depths:
        depth_tag = f"planeFK_{depth:.3f}"
        depth_root = output_root / depth_tag
        if not depth_root.is_dir():
            missing.append(depth_tag)
            continue
        for component in components:
            trace_path = depth_root / f"rt.hk.100.{component}"
            if not trace_path.is_file():
                missing.append(f"{depth_tag}/rt.hk.100.{component}")
    if missing:
        preview = ", ".join(missing[:8])
        if len(missing) > 8:
            preview = preview + ", ..."
        raise FileNotFoundError(f"solver output incomplete under {output_root}: {preview}")


def compare_case(
    source: str,
    depths: list[float],
    components: list[int],
    reference_root: Path,
    candidate_root: Path,
    *,
    time_min: float | None,
    time_max: float | None,
) -> tuple[list[dict[str, float | int | str]], dict[str, float]]:
    rows: list[dict[str, float | int | str]] = []
    rel_l2_values: list[float] = []
    rel_linf_values: list[float] = []
    corr_values: list[float] = []

    for depth in depths:
        depth_tag = f"planeFK_{depth:.3f}"
        for component in components:
            ref_path = reference_root / depth_tag / f"rt.hk.100.{component}"
            cand_path = candidate_root / depth_tag / f"rt.hk.100.{component}"
            ref_time, ref_data = trace_time(ref_path)
            cand_time, cand_data = trace_time(cand_path)
            ref_clip, cand_clip = align_trace_pair(
                ref_time,
                ref_data,
                cand_time,
                cand_data,
                time_min=time_min,
                time_max=time_max,
            )
            rel_l2, rel_linf, corr = waveform_metrics(ref_clip, cand_clip)
            rel_l2_values.append(rel_l2)
            rel_linf_values.append(rel_linf)
            corr_values.append(corr)
            rows.append(
                {
                    "source": source,
                    "depth_km": depth,
                    "component": component,
                    "rel_l2": rel_l2,
                    "rel_linf": rel_linf,
                    "corr": corr,
                }
            )

    summary = {
        "avg_rel_l2": float(np.mean(rel_l2_values)),
        "max_rel_l2": float(np.max(rel_l2_values)),
        "avg_rel_linf": float(np.mean(rel_linf_values)),
        "max_rel_linf": float(np.max(rel_linf_values)),
        "avg_corr": float(np.mean(corr_values)),
        "min_corr": float(np.min(corr_values)),
    }
    return rows, summary


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def source_specific_defaults(
    args: argparse.Namespace,
) -> tuple[list[float], list[float], float, float, float, float, float, list[float], list[float], list[float]]:
    config = SOURCE_CONFIG[args.source]
    c1_values = args.c1_values if args.c1_values is not None else [config["default_c1"]]
    refine_factors = (
        args.sf_dk_refine_factors
        if args.sf_dk_refine_factors is not None
        else config["default_refine_factors"]
    )
    lowk_periods = (
        args.sf_lowk_periods_values
        if args.sf_lowk_periods_values is not None
        else config["default_lowk_periods"]
    )
    reference_dk_scale = (
        args.reference_dk_scale
        if args.reference_dk_scale is not None
        else config.get("reference_dk_scale", 0.15)
    )
    reference_k0_surface = (
        args.reference_k0_surface
        if args.reference_k0_surface is not None
        else config.get("reference_k0_surface", 3.0)
    )
    reference_c0_surface = (
        args.reference_c0_surface
        if args.reference_c0_surface is not None
        else config.get("reference_c0_surface", 3.0)
    )
    dk_scales = args.dk_scales if args.dk_scales is not None else config.get("default_dk_scales", [0.3])
    k0_surface_values = (
        args.k0_surface_values
        if args.k0_surface_values is not None
        else config.get("default_k0_surface_values", [2.0])
    )
    c0_surface_values = (
        args.c0_surface_values
        if args.c0_surface_values is not None
        else config.get("default_c0_surface_values", [2.0])
    )
    reference_c1 = args.reference_c1 if args.reference_c1 is not None else config["reference_c1"]
    reference_refine = (
        args.reference_sf_dk_refine_factor
        if args.reference_sf_dk_refine_factor is not None
        else config["reference_refine_factor"]
    )
    reference_lowk = (
        args.reference_sf_lowk_periods
        if args.reference_sf_lowk_periods is not None
        else config["reference_lowk_periods"]
    )
    return (
        c1_values,
        refine_factors,
        reference_dk_scale,
        reference_k0_surface,
        reference_c0_surface,
        reference_c1,
        reference_refine,
        dk_scales,
        k0_surface_values,
        c0_surface_values,
        lowk_periods,
        reference_lowk,
    )



def build_candidate_cases(args: argparse.Namespace) -> list[TuningCase]:
    (
        c1_values,
        refine_factors,
        _,
        _,
        _,
        _,
        _,
        dk_scales,
        k0_surface_values,
        c0_surface_values,
        lowk_periods,
        _,
    ) = source_specific_defaults(args)

    cases: list[TuningCase] = []
    index = 0

    if args.source == "sf":
        grid = itertools.product(
            dk_scales,
            k0_surface_values,
            c0_surface_values,
            c1_values,
            refine_factors,
            lowk_periods,
        )
        for dk_scale, k0_surface, c0_surface, c1_value, refine_factor, lowk in grid:
            cases.append(
                TuningCase(
                    name=f"case_{index:04d}",
                    dk_scale=dk_scale,
                    k0_surface=k0_surface,
                    c0_surface=c0_surface,
                    c1_value=c1_value,
                    sf_dk_refine_factor=refine_factor,
                    sf_lowk_periods=lowk,
                )
            )
            index += 1
    else:
        grid = itertools.product(
            dk_scales,
            k0_surface_values,
            c0_surface_values,
            c1_values,
        )
        for dk_scale, k0_surface, c0_surface, c1_value in grid:
            cases.append(
                TuningCase(
                    name=f"case_{index:04d}",
                    dk_scale=dk_scale,
                    k0_surface=k0_surface,
                    c0_surface=c0_surface,
                    c1_value=c1_value,
                    sf_dk_refine_factor=1.0,
                    sf_lowk_periods=lowk_periods[0],
                )
            )
            index += 1

    if args.max_cases is not None:
        return cases[: args.max_cases]
    return cases



def main() -> int:
    args = parse_args()
    config = SOURCE_CONFIG[args.source]
    depths = unique_depths(args.depths)
    components = args.components if args.components is not None else list(config["components"])

    (
        _,
        _,
        reference_dk_scale,
        reference_k0_surface,
        reference_c0_surface,
        reference_c1,
        reference_refine,
        _,
        _,
        _,
        _,
        reference_lowk,
    ) = source_specific_defaults(args)

    if args.workdir is None:
        workdir = WORKSPACE_ROOT / "tests" / "tuning" / "generated" / args.source
    elif args.workdir.is_absolute():
        workdir = args.workdir
    else:
        workdir = (WORKSPACE_ROOT / args.workdir).resolve()

    if workdir.exists() and not args.keep:
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    base_values = load_parameter_values(config["parameters"])

    reference_case = TuningCase(
        name="reference",
        dk_scale=reference_dk_scale,
        k0_surface=reference_k0_surface,
        c0_surface=reference_c0_surface,
        c1_value=reference_c1,
        sf_dk_refine_factor=reference_refine,
        sf_lowk_periods=reference_lowk,
    )
    candidate_cases = build_candidate_cases(args)

    built = False
    reference_param_file = workdir / "reference" / "parameters.par"
    reference_output_root = workdir / "reference" / "outputs" / args.source
    write_parameter_file(
        reference_param_file,
        build_parameter_values(base_values, args.source, reference_case),
    )
    built = run_solver_case(
        args.source,
        depths,
        reference_param_file,
        config["model"],
        reference_output_root,
        skip_build=args.skip_build,
        built=built,
    )
    validate_case_outputs(depths, components, reference_output_root)

    summary_rows: list[dict[str, object]] = []
    detail_rows: list[dict[str, object]] = []
    for case in candidate_cases:
        case_root = workdir / case.name
        parameter_file = case_root / "parameters.par"
        output_root = case_root / "outputs" / args.source
        write_parameter_file(
            parameter_file,
            build_parameter_values(base_values, args.source, case),
        )
        built = run_solver_case(
            args.source,
            depths,
            parameter_file,
            config["model"],
            output_root,
            skip_build=args.skip_build,
            built=built,
        )
        validate_case_outputs(depths, components, output_root)
        case_details, case_summary = compare_case(
            args.source,
            depths,
            components,
            reference_output_root,
            output_root,
            time_min=args.time_min,
            time_max=args.time_max,
        )
        for row in case_details:
            row["case"] = case.name
            row["dk_scale"] = case.dk_scale
            row["k0_surface"] = case.k0_surface
            row["c0_surface"] = case.c0_surface
            row["c1_value"] = case.c1_value
            row["sf_dk_refine_factor"] = case.sf_dk_refine_factor
            row["sf_lowk_periods"] = case.sf_lowk_periods
            detail_rows.append(row)
        summary_rows.append(
            {
                "case": case.name,
                "dk_scale": case.dk_scale,
                "k0_surface": case.k0_surface,
                "c0_surface": case.c0_surface,
                "c1_value": case.c1_value,
                "sf_dk_refine_factor": case.sf_dk_refine_factor,
                "sf_lowk_periods": case.sf_lowk_periods,
                **case_summary,
            }
        )
        print(
            f"{case.name}: avg_rel_l2={case_summary['avg_rel_l2']:.4e} "
            f"max_rel_l2={case_summary['max_rel_l2']:.4e} "
            f"min_corr={case_summary['min_corr']:.6f}"
        )

    summary_rows.sort(key=lambda row: (float(row["avg_rel_l2"]), float(row["max_rel_l2"])))
    write_csv(
        workdir / "summary.csv",
        summary_rows,
        [
            "case",
            "dk_scale",
            "k0_surface",
            "c0_surface",
            "c1_value",
            "sf_dk_refine_factor",
            "sf_lowk_periods",
            "avg_rel_l2",
            "max_rel_l2",
            "avg_rel_linf",
            "max_rel_linf",
            "avg_corr",
            "min_corr",
        ],
    )
    write_csv(
        workdir / "details.csv",
        detail_rows,
        [
            "case",
            "source",
            "depth_km",
            "component",
            "dk_scale",
            "k0_surface",
            "c0_surface",
            "c1_value",
            "sf_dk_refine_factor",
            "sf_lowk_periods",
            "rel_l2",
            "rel_linf",
            "corr",
        ],
    )

    if summary_rows:
        best = summary_rows[0]
        print(
            "best:",
            best["case"],
            f"dk={float(best['dk_scale']):.6g}",
            f"k0={float(best['k0_surface']):.6g}",
            f"c0={float(best['c0_surface']):.6g}",
            f"c1={float(best['c1_value']):.6g}",
            f"sf_refine={float(best['sf_dk_refine_factor']):.6g}",
            f"sf_periods={float(best['sf_lowk_periods']):.6g}",
            f"avg_rel_l2={float(best['avg_rel_l2']):.4e}",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
