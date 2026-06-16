#!/usr/bin/env python3
"""
CLI tooling for non-trivial and trivial zeros of the Riemann zeta function.

This uses mpmath for Hardy Z, Gram points, and zero counts. The scan mode mirrors
the standard workflow on the critical line: sample Hardy's Z-function on a real grid,
subdivide intervals that contain zeros, and refine isolated sign changes.

It does not implement a standalone Odlyzko-Schonhage evaluator or a rigorous Turing
proof. Verification here is against mpmath's zero-count reference machinery.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from modules.riemann_zeta import (
    arg_zeta_correction_from_count,
    find_zeros_in_interval,
    interval_zero_count,
    nth_zeros,
    riemann_von_mangoldt_smooth,
    trivial_zero_check_rows,
    trivial_zeros,
)


def repo_root() -> Path:
    return REPO_ROOT


def mp_to_str(value: object, digits: int = 30) -> str:
    try:
        import mpmath as mp

        return mp.nstr(value, digits)
    except Exception:
        return str(value)


def default_output_path(mode: str, stem: str) -> Path:
    return repo_root() / "outputs" / "riemann_zeta" / f"{mode}_{stem}.json"


def write_json(path: Path, payload: dict, indent: int | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=indent), encoding="utf-8")


def build_scan_payload(args: argparse.Namespace) -> dict:
    zeros = find_zeros_in_interval(
        args.tmin,
        args.tmax,
        grid=args.grid,
        step=args.step,
        dps=args.dps,
        target_tol=args.tol,
        zero_tol=args.zero_tol,
        max_depth=args.max_depth,
    )
    reference_count = interval_zero_count(args.tmin, args.tmax)
    smooth_count = riemann_von_mangoldt_smooth(args.tmax)
    s_estimate = arg_zeta_correction_from_count(args.tmax)

    return {
        "parameters": {
            "mode": "scan",
            "t_min": str(args.tmin),
            "t_max": str(args.tmax),
            "grid": args.grid,
            "step": str(args.step),
            "dps": args.dps,
            "target_tol": str(args.tol),
            "zero_tol": str(args.zero_tol),
            "max_depth": args.max_depth,
        },
        "algorithm": {
            "critical_line_search": True,
            "hardy_z_sign_changes": True,
            "refinement": "bisection_then_secant_polish",
            "initial_grid": args.grid,
            "verification_source": "mpmath.nzeros",
            "rigorous_turing_method_implemented": False,
        },
        "count_summary": {
            "interval_reference_count": reference_count,
            "smooth_count_up_to_t_max": mp_to_str(smooth_count, 25),
            "s_estimate_from_count_up_to_t_max": mp_to_str(s_estimate, 25),
            "scan_matches_reference_count": len(zeros) == reference_count,
        },
        "zeros": [
            {
                "index": zero.index,
                "t": mp_to_str(zero.t, 35),
                "z_value": mp_to_str(zero.z_value, 15),
                "residual": mp_to_str(zero.residual, 15),
                "bracket_left": mp_to_str(zero.bracket_left, 20),
                "bracket_right": mp_to_str(zero.bracket_right, 20),
                "bisection_steps": zero.bisection_steps,
            }
            for zero in zeros
        ],
    }


def build_nth_payload(args: argparse.Namespace) -> dict:
    values = nth_zeros(args.start, args.count, dps=args.dps)
    zeros = []
    for offset, value in enumerate(values):
        index = args.start + offset
        zeros.append(
            {
                "index": index,
                "rho": mp_to_str(value, 35),
                "real_part": mp_to_str(value.real, 20),
                "imag_part": mp_to_str(value.imag, 35),
            }
        )

    return {
        "parameters": {
            "mode": "nth",
            "start": args.start,
            "count": args.count,
            "dps": args.dps,
        },
        "algorithm": {
            "source": "mpmath.zetazero",
            "critical_line_expected": True,
        },
        "zeros": zeros,
    }


def build_trivial_payload(args: argparse.Namespace) -> dict:
    sample_points = [-3, -2, -1, 2]
    return {
        "parameters": {
            "mode": "trivial",
            "count": args.count,
            "sample_points": sample_points,
            "dps": args.dps,
        },
        "trivial_zeros": trivial_zeros(args.count),
        "checks": trivial_zero_check_rows(sample_points, dps=args.dps),
    }


def build_parser() -> argparse.ArgumentParser:
    common_output = argparse.ArgumentParser(add_help=False)
    common_output.add_argument(
        "--out",
        type=str,
        default="",
        help="Optional JSON output path. Defaults to outputs/riemann_zeta in the repo.",
    )
    common_output.add_argument(
        "--stdout",
        action="store_true",
        help="Print the full JSON payload to stdout after writing the file.",
    )
    common_output.add_argument(
        "--indent",
        type=int,
        default=2,
        help="Indentation for JSON output; use 0 for compact output.",
    )

    parser = argparse.ArgumentParser(
        description="Compute and inspect trivial and non-trivial zeros of zeta(s).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    scan_parser = subparsers.add_parser(
        "scan",
        help="Scan a height interval on the critical line using Hardy's Z-function.",
        parents=[common_output],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    scan_parser.add_argument("--tmin", default="0")
    scan_parser.add_argument("--tmax", required=True)
    scan_parser.add_argument("--grid", choices=["auto", "gram", "uniform"], default="auto")
    scan_parser.add_argument("--step", default="0.5")
    scan_parser.add_argument("--dps", type=int, default=50)
    scan_parser.add_argument("--tol", default="1e-20")
    scan_parser.add_argument("--zero-tol", default="1e-12")
    scan_parser.add_argument("--max-depth", type=int, default=8)

    nth_parser = subparsers.add_parser(
        "nth",
        help="Return the nth non-trivial zero(s) via mpmath.zetazero.",
        parents=[common_output],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    nth_parser.add_argument("--start", type=int, default=1)
    nth_parser.add_argument("--count", type=int, default=10)
    nth_parser.add_argument("--dps", type=int, default=50)

    trivial_parser = subparsers.add_parser(
        "trivial",
        help="List the trivial zeros and show the standard integer checks.",
        parents=[common_output],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    trivial_parser.add_argument("--count", type=int, default=10)
    trivial_parser.add_argument("--dps", type=int, default=50)
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    indent = None if args.indent <= 0 else args.indent

    if args.command == "scan":
        payload = build_scan_payload(args)
        stem = f"scan_{args.tmin}_{args.tmax}".replace(".", "p")
    elif args.command == "nth":
        payload = build_nth_payload(args)
        stem = f"nth_{args.start}_{args.count}"
    else:
        payload = build_trivial_payload(args)
        stem = f"trivial_{args.count}"

    out_path = Path(args.out) if args.out else default_output_path(args.command, stem)
    write_json(out_path, payload, indent=indent)

    if args.stdout:
        print(json.dumps(payload, indent=indent))
        return

    manifest = {
        "ok": True,
        "command": args.command,
        "output_path": str(out_path),
    }
    if args.command == "scan":
        manifest["zero_count"] = len(payload["zeros"])
        manifest["t_max"] = payload["parameters"]["t_max"]
        manifest["scan_matches_reference_count"] = payload["count_summary"][
            "scan_matches_reference_count"
        ]
    elif args.command == "nth":
        manifest["count"] = len(payload["zeros"])
        manifest["start"] = args.start
    else:
        manifest["count"] = len(payload["trivial_zeros"])

    print(json.dumps(manifest, indent=indent))


if __name__ == "__main__":
    main()
