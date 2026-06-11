"""
05) Ramanujan tau function tau(n).

Uses recurrence from q*d/dq log(Delta) = E2:
(n-1) tau(n) = -24 * sum_{m=1..n-1} sigma_1(m) * tau(n-m), n>1
with tau(1)=1.

Usage:
  python -m modules.modular_forms.05_ramanujan_tau --n 20
  python -m modules.modular_forms.05_ramanujan_tau --n 20 --stdout
  python -m modules.modular_forms.05_ramanujan_tau --n 100000 --value-only
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def sigma1_values_up_to(n: int) -> list[int]:
    sigma = [0] * (n + 1)
    for divisor in range(1, n + 1):
        for multiple in range(divisor, n + 1, divisor):
            sigma[multiple] += divisor
    return sigma


def tau_values_up_to(n: int) -> list[int]:
    if n < 1:
        return [0]
    sigma = sigma1_values_up_to(n)
    tau = [0] * (n + 1)
    tau[1] = 1
    for k in range(2, n + 1):
        acc = 0
        for m in range(1, k):
            acc += sigma[m] * tau[k - m]
        tau[k] = (-24 * acc) // (k - 1)
    return tau


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_output_path(n: int, value_only: bool) -> Path:
    stem = f"tau_value_{n}.json" if value_only else f"tau_up_to_{n}.json"
    return repo_root() / "outputs" / "ramanujan_tau" / stem


def build_payload(n: int, values: list[int], value_only: bool) -> dict:
    result: dict[str, object] = {
        "n": n,
        "count": max(n, 0),
        "tau_n": values[n] if n >= 1 else 0,
    }
    if not value_only:
        result["values"] = values[1:]

    return {
        "parameters": {
            "n": n,
            "value_only": value_only,
        },
        "algorithm": {
            "name": "ramanujan_tau_recurrence",
            "exact": True,
            "sigma1_method": "divisor_sieve",
            "device": "cpu",
            "gpu_supported": False,
            "gpu_note": (
                "No stdlib GPU backend is implemented here. "
                "This exact bigint recurrence remains CPU-bound and O(n^2)."
            ),
        },
        "result": result,
    }


def write_json(path: Path, payload: dict, indent: int | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=indent), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute Ramanujan tau values and export the results as JSON.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument(
        "--value-only",
        action="store_true",
        help="Export only tau(n) instead of the full table tau(1)..tau(n)",
    )
    parser.add_argument(
        "--out",
        type=str,
        default="",
        help="Optional JSON output path; defaults to outputs/ramanujan_tau inside the repo",
    )
    parser.add_argument(
        "--stdout",
        action="store_true",
        help="Print the full JSON payload to stdout after writing the output file",
    )
    parser.add_argument(
        "--indent",
        type=int,
        default=2,
        help="Indentation for JSON output; use 0 for compact output",
    )
    args = parser.parse_args()

    vals = tau_values_up_to(args.n)
    payload = build_payload(args.n, vals, value_only=args.value_only)

    indent = None if args.indent <= 0 else args.indent
    out_path = Path(args.out) if args.out else default_output_path(args.n, args.value_only)
    write_json(out_path, payload, indent=indent)

    if args.stdout:
        print(json.dumps(payload, indent=indent))
        return

    manifest = {
        "ok": True,
        "output_path": str(out_path),
        "n": payload["result"]["n"],
        "count": payload["result"]["count"],
        "tau_n": payload["result"]["tau_n"],
        "value_only": args.value_only,
    }
    print(json.dumps(manifest, indent=indent))


if __name__ == "__main__":
    main()
