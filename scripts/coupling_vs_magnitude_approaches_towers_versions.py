#!/usr/bin/env python3
"""
Tower comparison utilities for the repo's experimental tower work.

This script implements a pragmatic subset of the ideas referenced in:
- docs/reference/transcendental_curve.pdf
- docs/focus/roi_towers_small.pdf
- docs/RPPTD.md

Implemented variants:
1. Strict RTTPD / RPPTD-style tower levels with no repeated bases on adjacent
   levels.
2. A richer decorated/canonicalized version that can compress 2*3 into a base-6
   token while preserving the exact prime support in decorations.
3. Sign-flipped tetration diagnostics x = a^(-x), including the Lambert-W
   surrogate fixed point when the principal branch is defined.
4. Borwein-style magnitude leveling as a numerical regularizer.

For the "transcendental curve" reference, the script exposes a direct Problem 1.1
style near-curve solver and Chebyshev first-kind nodes. This is not the full
LLL/Chebyshev pipeline from the paper; it is a repo-local implementation that
keeps the same problem surface while staying stdlib-only.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Sequence


def prime_factorization(n: int) -> list[tuple[int, int]]:
    """Return the prime factorization of |n| as (prime, exponent) pairs."""

    x = abs(int(n))
    if x < 2:
        return []

    factors: list[tuple[int, int]] = []
    exponent = 0
    while x % 2 == 0:
        x //= 2
        exponent += 1
    if exponent:
        factors.append((2, exponent))

    divisor = 3
    while divisor * divisor <= x:
        exponent = 0
        while x % divisor == 0:
            x //= divisor
            exponent += 1
        if exponent:
            factors.append((divisor, exponent))
        divisor += 2

    if x > 1:
        factors.append((x, 1))

    return factors


def build_tower_levels(
    n: int,
    level: int = 0,
    levels: list[list[dict[str, int]]] | None = None,
    parent_base: int | None = None,
) -> list[list[dict[str, int]]]:
    """
    Recursively build tower levels from prime factorizations of exponents.

    Each level stores tokens of the form:
      {"base": p, "exponent": e, "source": source_n, "parent_base": parent_base_or_0}
    """

    if levels is None:
        levels = []
    if n < 2:
        return levels

    while len(levels) <= level:
        levels.append([])

    for base, exponent in prime_factorization(n):
        levels[level].append(
            {
                "base": base,
                "exponent": exponent,
                "source": n,
                "parent_base": parent_base or 0,
            }
        )
        if exponent > 1:
            build_tower_levels(exponent, level + 1, levels, parent_base=base)
    return levels


def level_base_sets(levels: Sequence[Sequence[dict[str, int]]]) -> list[list[int]]:
    return [sorted({token["base"] for token in level}) for level in levels]


def strict_level_conflicts(levels: Sequence[Sequence[dict[str, int]]]) -> list[dict[str, object]]:
    conflicts: list[dict[str, object]] = []
    for depth in range(len(levels) - 1):
        left = {token["base"] for token in levels[depth]}
        right = {token["base"] for token in levels[depth + 1]}
        repeated = sorted(left & right)
        if repeated:
            conflicts.append(
                {
                    "between_levels": [depth, depth + 1],
                    "repeated_bases": repeated,
                }
            )
    return conflicts


def analyze_strict_rttpd(n: int) -> dict[str, object]:
    levels = build_tower_levels(n)
    conflicts = strict_level_conflicts(levels)
    return {
        "model": "strict_rttpd",
        "input_n": n,
        "levels": levels,
        "level_base_sets": level_base_sets(levels),
        "strict_valid": not conflicts,
        "conflicts": conflicts,
    }


def digit_prime_power_token(digit: int, allow_base6: bool = False) -> dict[str, object]:
    if digit == 0:
        return {"digit": 0, "kind": "zero", "base": 0, "exponent": 1}
    if digit == 1:
        return {"digit": 1, "kind": "unit", "base": 1, "exponent": 1}
    if digit in (2, 3, 5, 7):
        return {"digit": digit, "kind": "prime_power", "base": digit, "exponent": 1}
    if digit == 4:
        return {"digit": 4, "kind": "prime_power", "base": 2, "exponent": 2}
    if digit == 8:
        return {"digit": 8, "kind": "prime_power", "base": 2, "exponent": 3}
    if digit == 9:
        return {"digit": 9, "kind": "prime_power", "base": 3, "exponent": 2}
    if digit == 6 and allow_base6:
        return {
            "digit": 6,
            "kind": "decorated_composite",
            "base": 6,
            "exponent": 1,
            "canonical_label": "6{2*3}",
            "support": [{"base": 2, "exponent": 1}, {"base": 3, "exponent": 1}],
            "exact_until_decorated": True,
        }
    if digit == 6:
        return {
            "digit": 6,
            "kind": "undecided_composite",
            "base": 6,
            "exponent": 1,
            "support": [{"base": 2, "exponent": 1}, {"base": 3, "exponent": 1}],
            "exact_until_decorated": True,
        }
    raise ValueError(f"unsupported digit: {digit}")


def digit_tower_chain(digit: int, allow_base6: bool = False, max_depth: int = 8) -> list[dict[str, object]]:
    chain = [digit_prime_power_token(digit, allow_base6=allow_base6)]
    current = chain[0]
    for depth in range(1, max_depth):
        exponent = int(current["exponent"])
        if exponent <= 1:
            chain.append({"digit": 1, "kind": "unit", "base": 1, "exponent": 1, "level": depth})
            break
        current = digit_prime_power_token(exponent, allow_base6=allow_base6)
        current = dict(current)
        current["level"] = depth
        chain.append(current)
    return chain


def analyze_digitwise_rttpd(n: int, allow_base6: bool) -> dict[str, object]:
    digit_text = str(abs(int(n)))
    chains = []
    invalid_digits: list[dict[str, object]] = []
    repunit_triggers: list[dict[str, object]] = []

    for index, char in enumerate(digit_text):
        digit = int(char)
        chain = digit_tower_chain(digit, allow_base6=allow_base6)
        bases = [int(token["base"]) for token in chain if int(token["base"]) not in (0, 1)]
        repeated = sorted({base for base in bases if bases.count(base) > 1})
        if repeated:
            invalid_digits.append(
                {
                    "digit_index": index,
                    "digit": digit,
                    "repeated_bases": repeated,
                    "chain": chain,
                }
            )
        trigger_bases = [int(token["base"]) for token in chain if int(token["base"]) in (6, 8)]
        if repeated or trigger_bases:
            repunit_triggers.append(
                {
                    "digit_index": index,
                    "digit": digit,
                    "trigger_bases": trigger_bases or repeated,
                    "trigger_chain": chain,
                }
            )
        chains.append(
            {
                "digit_index": index,
                "digit": digit,
                "chain": chain,
            }
        )

    return {
        "model": "digitwise_decomposition",
        "input_n": n,
        "digits": [int(ch) for ch in digit_text],
        "allow_base6": allow_base6,
        "chains": chains,
        "strict_valid": not invalid_digits and not any(item["digit"] == 6 for item in chains if not allow_base6),
        "invalid_digits": invalid_digits,
        "repunit_tail": {
            "active": bool(repunit_triggers),
            "triggers": repunit_triggers,
            "symbolic_levels": ["1", "11", "111..."] if repunit_triggers else [],
        },
    }


def canonicalize_level_with_base6(level: Sequence[dict[str, int]]) -> list[dict[str, object]]:
    """
    Canonicalize one level by optionally pairing 2 and 3 into a decorated base-6 token.

    The token is not exact on its own; exactness lives in the "support" decoration.
    """

    tokens = [dict(token) for token in level]
    used = [False] * len(tokens)
    out: list[dict[str, object]] = []

    twos = [idx for idx, token in enumerate(tokens) if token["base"] == 2]
    threes = [idx for idx, token in enumerate(tokens) if token["base"] == 3]

    while twos and threes:
        i = twos.pop(0)
        j = threes.pop(0)
        if used[i] or used[j]:
            continue
        used[i] = True
        used[j] = True
        out.append(
            {
                "kind": "decorated_composite",
                "base": 6,
                "canonical_label": "6{2*3}",
                "support": [tokens[i], tokens[j]],
                "exact_until_decorated": True,
            }
        )

    for idx, token in enumerate(tokens):
        if used[idx]:
            continue
        out.append(
            {
                "kind": "prime_power",
                "base": token["base"],
                "exponent": token["exponent"],
                "source": token["source"],
                "parent_base": token["parent_base"],
                "exact_until_decorated": False,
            }
        )

    out.sort(key=lambda entry: (int(entry["base"]), str(entry.get("canonical_label", ""))))
    return out


def canonicalize_rttpd(n: int) -> dict[str, object]:
    strict = analyze_strict_rttpd(n)
    levels = strict["levels"]
    canonical_levels = [canonicalize_level_with_base6(level) for level in levels]
    triggers: list[dict[str, object]] = []

    for depth, level in enumerate(canonical_levels):
        bases = [int(token["base"]) for token in level]
        if 6 in bases or 8 in bases:
            triggers.append(
                {
                    "level": depth,
                    "trigger_bases": [base for base in bases if base in (6, 8)],
                    "reason": "base_6_or_8_trigger",
                }
            )

    if strict["conflicts"]:
        first_conflict_level = int(strict["conflicts"][0]["between_levels"][1])
        repunit_tail = {
            "active": True,
            "start_level": first_conflict_level,
            "reason": "adjacent_base_repetition",
            "symbolic_levels": ["111", "1111", "11111..."],
        }
    elif triggers:
        repunit_tail = {
            "active": True,
            "start_level": int(triggers[0]["level"]),
            "reason": "decorated_base_trigger",
            "symbolic_levels": ["111", "1111", "11111..."],
        }
    else:
        repunit_tail = {
            "active": False,
            "start_level": None,
            "reason": None,
            "symbolic_levels": [],
        }

    return {
        "model": "decorated_rttpd",
        "input_n": n,
        "strict_parent": strict,
        "canonical_levels": canonical_levels,
        "base6_enabled": True,
        "triggers": triggers,
        "repunit_tail": repunit_tail,
    }


def safe_power(base: float, exponent: float) -> float:
    if base <= 0.0:
        raise ValueError("base must be > 0")
    log_mag = exponent * math.log(base)
    if log_mag > 700.0:
        return float("inf")
    if log_mag < -745.0:
        return 0.0
    return math.exp(log_mag)


def lambert_w_principal(z: float, max_iter: int = 100, tol: float = 1e-14) -> float:
    """Principal-branch Lambert W via Halley's method."""

    lower = -1.0 / math.e
    if z < lower:
        raise ValueError("principal Lambert W is not real below -1/e")
    if z == 0.0:
        return 0.0

    if z < -0.2:
        w = -1.0 + math.sqrt(max(0.0, 2.0 * (1.0 + math.e * z)))
    elif z < 1.5:
        w = z
    else:
        w = math.log(z)
        if z > 3.0:
            w -= math.log(w)

    for _ in range(max_iter):
        ew = math.exp(w)
        f = w * ew - z
        derivative = ew * (w + 1.0)
        if abs(w + 1.0) <= 1e-10 or derivative == 0.0:
            next_w = w - f / (derivative if derivative != 0.0 else 1e-12)
        else:
            denom = derivative - (w + 2.0) * f / (2.0 * (w + 1.0))
            if denom == 0.0:
                next_w = w - f / derivative
            else:
                next_w = w - f / denom
        if abs(next_w - w) <= tol * (1.0 + abs(next_w)):
            return next_w
        w = next_w

    return w


def sign_flipped_fixed_point(base: float) -> dict[str, object]:
    """
    Solve x = base^(-x).

    When log(base) is in the principal Lambert-W domain, use:
        x = W(log(base)) / log(base).
    Otherwise fall back to direct fixed-point iteration.
    """

    if base <= 0.0 or base == 1.0:
        raise ValueError("base must be positive and != 1")

    log_base = math.log(base)
    fixed_point: float
    method: str

    try:
        fixed_point = lambert_w_principal(log_base) / log_base
        method = "lambert_w_principal"
    except ValueError:
        value = 1.0
        for _ in range(256):
            next_value = safe_power(base, -value)
            if abs(next_value - value) <= 1e-14 * (1.0 + abs(next_value)):
                value = next_value
                break
            value = next_value
        fixed_point = value
        method = "fixed_point_iteration"

    return {
        "base": base,
        "fixed_point": fixed_point,
        "method": method,
    }


def iterate_sign_flipped_tetration(base: float, iterations: int, initial: float = 1.0) -> list[float]:
    history = [float(initial)]
    value = float(initial)
    for _ in range(iterations):
        value = safe_power(base, -value)
        history.append(value)
    return history


def finite_or_label(value: float) -> float | str:
    if math.isfinite(value):
        return value
    if math.isnan(value):
        return "nan"
    return "inf" if value > 0 else "-inf"


@dataclass
class CoupledTower:
    base: float
    height: int = 1
    value: float | None = None
    history: list[float] | None = None

    def __post_init__(self) -> None:
        if self.base <= 0.0:
            raise ValueError("base must be > 0")
        if self.value is None:
            self.value = float(self.base)
        if self.history is None:
            self.history = [float(self.value)]

    def _apply_parity_rule(self) -> None:
        if self.height % 2 == 0:
            self.value = safe_power(self.base, -self.value)
        else:
            self.value = safe_power(self.base, self.value)

    def _apply_magnitude_rule(self, threshold: float) -> None:
        if abs(self.value) > threshold:
            scale = abs(math.log(self.base)) or 1.0
            self.value = math.copysign(math.log1p(abs(self.value)) / scale, self.value)
        else:
            self.value = safe_power(self.base, self.value)

    def _apply_signflip_rule(self) -> None:
        self.value = safe_power(self.base, -self.value)

    def _apply_borwein_rule(self, threshold: float) -> None:
        raw = safe_power(self.base, self.value)
        if math.isfinite(raw) and raw <= threshold:
            self.value = raw
            return

        if math.isfinite(raw):
            self.value = math.log1p(raw) / (math.log(self.base) or 1.0)
            return

        self.value = math.log1p(abs(self.value)) / (abs(math.log(self.base)) or 1.0)

    def evaluate(
        self,
        iterations: int,
        strategy: str = "parity",
        threshold: float | None = None,
    ) -> tuple[float | str, list[float | str]]:
        for _ in range(iterations):
            self.height += 1
            if strategy == "parity":
                self._apply_parity_rule()
            elif strategy == "magnitude":
                if threshold is None:
                    raise ValueError("magnitude strategy requires a threshold")
                self._apply_magnitude_rule(threshold)
            elif strategy == "signflip":
                self._apply_signflip_rule()
            elif strategy == "borwein":
                if threshold is None:
                    raise ValueError("borwein strategy requires a threshold")
                self._apply_borwein_rule(threshold)
            else:
                raise ValueError(f"unknown strategy: {strategy}")

            self.history.append(self.value)

        return finite_or_label(self.value), [finite_or_label(v) for v in self.history]


def borwein_level_summary(
    levels: Sequence[Sequence[dict[str, int]]],
    threshold: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for depth, level in enumerate(levels):
        log_magnitude = sum(token["exponent"] * math.log(token["base"]) for token in level)
        approx_magnitude = math.exp(log_magnitude) if log_magnitude < 700.0 else float("inf")
        leveled = approx_magnitude
        capped = False
        if not math.isfinite(approx_magnitude) or approx_magnitude > threshold:
            capped = True
            leveled = math.log1p(abs(log_magnitude))
        rows.append(
            {
                "level": depth,
                "token_count": len(level),
                "log_magnitude": log_magnitude,
                "approx_magnitude": finite_or_label(approx_magnitude),
                "borwein_level": leveled,
                "capped": capped,
            }
        )
    return rows


def coupling_comparison(base: float, iterations: int, threshold: float) -> dict[str, object]:
    strategies = ("parity", "magnitude", "signflip", "borwein")
    results: dict[str, object] = {}
    for strategy in strategies:
        tower = CoupledTower(base=base)
        value, history = tower.evaluate(iterations, strategy=strategy, threshold=threshold)
        results[strategy] = {
            "final_value": value,
            "history": history,
        }
    return results


def chebyshev_nodes_first_kind(a: float, b: float, count: int) -> list[float]:
    if count < 1:
        raise ValueError("count must be >= 1")
    if a >= b:
        raise ValueError("require a < b")
    mid = 0.5 * (a + b)
    radius = 0.5 * (b - a)
    return [
        mid + radius * math.cos((k + 0.5) * math.pi / count)
        for k in range(count)
    ]


def select_curve_function(name: str, base: float) -> Callable[[float], float]:
    if name == "exp":
        return math.exp
    if name == "sqrt":
        return math.sqrt
    if name == "log1p":
        return math.log1p
    if name == "sin":
        return math.sin
    if name == "signflip":
        return lambda x: safe_power(base, -x)
    raise ValueError(f"unknown curve function: {name}")


def solve_near_curve_direct(
    curve: Callable[[float], float],
    a: float,
    b: float,
    u: int,
    v: int,
    w: int,
) -> list[dict[str, object]]:
    """
    Direct solver for Problem 1.1-style near hits:
        |f(X/u) - Y/v| < 1/w
    """

    if not (u > 0 and v > 0 and w > 0):
        raise ValueError("u, v, w must be positive")
    x_min = math.ceil(a * u)
    x_max = math.floor(b * u)
    hits: list[dict[str, object]] = []

    for X in range(x_min, x_max + 1):
        x = X / u
        fx = curve(x)
        scaled = v * fx
        candidates = {
            math.floor(scaled) - 1,
            math.floor(scaled),
            math.ceil(scaled),
            math.ceil(scaled) + 1,
            round(scaled),
        }
        best: dict[str, object] | None = None
        for Y in sorted(candidates):
            gap = abs(fx - (Y / v))
            if gap < 1.0 / w:
                record = {
                    "X": X,
                    "Y": int(Y),
                    "x": x,
                    "f_x": fx,
                    "y_over_v": Y / v,
                    "gap": gap,
                }
                if best is None or gap < float(best["gap"]):
                    best = record
        if best is not None:
            hits.append(best)

    return hits


def chebyshev_probe(
    curve: Callable[[float], float],
    a: float,
    b: float,
    order: int,
) -> list[dict[str, float]]:
    nodes = chebyshev_nodes_first_kind(a, b, order)
    return [{"x": x, "f_x": curve(x)} for x in nodes]


def transcendental_curve_analysis(
    curve_name: str,
    base: float,
    a: float,
    b: float,
    u: int,
    v: int,
    w: int,
    cheb_order: int,
) -> dict[str, object]:
    curve = select_curve_function(curve_name, base=base)
    return {
        "curve_name": curve_name,
        "interval": [a, b],
        "u": u,
        "v": v,
        "w": w,
        "chebyshev_nodes": chebyshev_probe(curve, a, b, cheb_order),
        "near_hits": solve_near_curve_direct(curve, a, b, u, v, w),
        "implementation_note": (
            "This is a direct Problem 1.1-style scan with Chebyshev probes. "
            "It is inspired by the paper's problem statement and node geometry, "
            "not a full LLL/Chebyshev reduction implementation."
        ),
    }


def unique_preserving_order(values: Iterable[float]) -> list[float]:
    out: list[float] = []
    for value in values:
        if any(abs(value - seen) <= 1e-15 for seen in out):
            continue
        out.append(value)
    return out


def run_all(args: argparse.Namespace) -> dict[str, object]:
    strict = analyze_strict_rttpd(args.number)
    decorated = canonicalize_rttpd(args.number)
    digitwise_strict = analyze_digitwise_rttpd(args.number, allow_base6=False)
    digitwise_decorated = analyze_digitwise_rttpd(args.number, allow_base6=True)
    tower_levels = strict["levels"]

    lambert_bases = unique_preserving_order([1.34, 0.79, args.base])
    signflip_models = []
    for base in lambert_bases:
        fixed = sign_flipped_fixed_point(base)
        fixed["history"] = iterate_sign_flipped_tetration(base, args.iterations)
        signflip_models.append(fixed)

    return {
        "input": {
            "number": args.number,
            "base": args.base,
            "iterations": args.iterations,
            "threshold": args.threshold,
        },
        "tower_versions": {
            "digitwise_strict_rttpd": digitwise_strict,
            "digitwise_decorated_rttpd": digitwise_decorated,
            "prime_tree_reference_strict_rttpd": strict,
            "prime_tree_reference_decorated_rttpd": decorated,
            "borwein_levels": borwein_level_summary(tower_levels, threshold=args.threshold),
        },
        "dynamics": coupling_comparison(args.base, args.iterations, args.threshold),
        "sign_flipped_tetration": signflip_models,
        "transcendental_curve": transcendental_curve_analysis(
            curve_name=args.curve_fn,
            base=args.base,
            a=args.curve_a,
            b=args.curve_b,
            u=args.u,
            v=args.v,
            w=args.w,
            cheb_order=args.cheb_order,
        ),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compare tower encodings, sign-flipped tetration, Borwein leveling, and near-curve scans.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--number", type=int, default=9_870_654_321)
    parser.add_argument("--base", type=float, default=6.0)
    parser.add_argument("--iterations", type=int, default=8)
    parser.add_argument("--threshold", type=float, default=12.0)
    parser.add_argument(
        "--curve-fn",
        choices=["exp", "sqrt", "log1p", "sin", "signflip"],
        default="signflip",
        help="Curve used by the transcendental-curve probe.",
    )
    parser.add_argument("--curve-a", type=float, default=0.0)
    parser.add_argument("--curve-b", type=float, default=4.0)
    parser.add_argument("--u", type=int, default=100)
    parser.add_argument("--v", type=int, default=100)
    parser.add_argument("--w", type=int, default=1_000)
    parser.add_argument("--cheb-order", type=int, default=8)
    parser.add_argument("--out", type=str, default="", help="Optional JSON output path.")
    parser.add_argument("--indent", type=int, default=2)
    return parser


def write_payload(path: Path, payload: dict[str, object], indent: int | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=indent), encoding="utf-8")


def main(argv: Sequence[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    payload = run_all(args)
    indent = None if args.indent <= 0 else args.indent

    if args.out:
        write_payload(Path(args.out), payload, indent=indent)
        print(
            json.dumps(
                {
                    "ok": True,
                    "output_path": str(Path(args.out)),
                    "number": args.number,
                    "base": args.base,
                },
                indent=indent,
            )
        )
        return

    print(json.dumps(payload, indent=indent))


if __name__ == "__main__":
    main()
