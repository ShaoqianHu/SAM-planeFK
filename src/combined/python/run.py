from __future__ import annotations

import argparse
from pathlib import Path

from .solver import solve_depth


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_DEPTHS = [0.0] + [0.5 * index for index in range(1, 11)]
SOURCE_TYPES = ("sf", "ex", "dc")


def default_parameters_file(source_type: str) -> Path:
    return REPO_ROOT / source_type / f"planeFK_{source_type}0" / "parameters.par"


def default_model_file(source_type: str) -> Path:
    return REPO_ROOT / source_type / f"planeFK_{source_type}0" / "hk"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Standalone Python solver for planeFK sf, ex, and dc sources."
    )
    parser.add_argument(
        "--sources",
        nargs="+",
        choices=SOURCE_TYPES,
        default=list(SOURCE_TYPES),
        help="Source families to run. Defaults to sf ex dc.",
    )
    parser.add_argument(
        "--depths",
        nargs="+",
        type=float,
        default=DEFAULT_DEPTHS,
        help="Depth sweep in km. Defaults to 0.0, 0.5, ..., 5.0.",
    )
    parser.add_argument(
        "--parameters-file",
        type=Path,
        default=None,
        help="Single base parameter file to use for all sources. By default each source uses its own *0/parameters.par.",
    )
    parser.add_argument(
        "--model-file",
        type=Path,
        default=None,
        help="Single velocity model file to use for all sources. By default each source uses its own *0/hk.",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=SCRIPT_DIR / "python_results",
        help="Output directory. Source subdirectories are created below this root.",
    )
    parser.add_argument(
        "--reference-root",
        type=Path,
        default=REPO_ROOT,
        help="Repository root containing sf/, ex/, and dc/ reference outputs.",
    )
    parser.add_argument(
        "--flat-output",
        action="store_true",
        help="Write directly to --output-root instead of --output-root/SOURCE. Valid only with one source.",
    )
    parser.add_argument(
        "--skip-verify",
        action="store_true",
        help="Do not compare Python outputs against reference outputs.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    sources: list[str] = []
    for source_type in args.sources:
        if source_type not in sources:
            sources.append(source_type)
    if args.flat_output and len(sources) != 1:
        raise SystemExit("--flat-output can only be used with exactly one --sources value")

    depths: list[float] = []
    for depth in args.depths:
        if depth not in depths:
            depths.append(depth)

    for source_type in sources:
        output_root = args.output_root if args.flat_output else args.output_root / source_type
        parameters_file = args.parameters_file or default_parameters_file(source_type)
        model_file = args.model_file or default_model_file(source_type)
        for depth in depths:
            result = solve_depth(
                depth,
                source_type=source_type,
                parameters_file=parameters_file,
                model_file=model_file,
                output_root=output_root,
                reference_root=None if args.skip_verify else args.reference_root,
            )
            status = "verified" if result.verified else "generated"
            print(f"{source_type} {depth:0.3f} km -> {result.output_dir} ({status})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
