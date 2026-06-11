#!/usr/bin/env python3
"""
prime_shadow_observer.py

Discrete implementation of the q + i p "prime-shadow" formulation.

This is not a closed-form prime generator. It is a finite arithmetic encoder
and observer:

  - p is supplied by an exact sieve over Z.
  - q is a configurable background channel.
  - z_n = q_n + i p_n is analyzed as an anisotropic complex signal.
  - Wieferich/MRDP-style claims are avoided; all tests are finite diagnostics.
  - No Riemann zeta function or analytic continuation is used.

The implementation exposes the four useful views from the thread:

  1. q + i p direct arithmetic encoding.
  2. Reciprocal-real sparsity profile p -> 1 / p.
  3. Observer-prime residue geometry p -> p in Z_ell.
  4. Fermat quotient obstruction texture for Wieferich selection.

Optional:

  5. Gaussian integer lift p = a^2 + b^2 for primes p == 1 mod 4.
  6. Ramanujan tau trace from Delta(q) = q prod(1 - q^n)^24.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Sequence


@dataclass(frozen=True)
class ShadowPoint:
    """One encoded point z_n = q_n + i p_n."""

    index: int
    q_background: int
    p_prime: int
    abs_z: float
    phase: float
    prime_gap: int | None
    gaussian_a: int | None
    gaussian_b: int | None
    tau_p: int | None
    tau_p_normalized: float | None


@dataclass(frozen=True)
class BoxProfileRow:
    epsilon: float
    occupied_boxes: int
    dimension_estimate: float


@dataclass(frozen=True)
class AdicProfileRow:
    observer_prime: int
    depth: int
    modulus: int
    occupied_residue_classes: int
    dimension_estimate: float


@dataclass(frozen=True)
class FermatTextureRow:
    base: int
    prime: int
    valuation: int
    fermat_quotient_mod_p: int | None
    theta: float | None
    second_obstruction_mod_p: int | None


@dataclass(frozen=True)
class ShadowSummary:
    count: int
    first_prime: int | None
    last_prime: int | None
    q_mean: float
    p_mean: float
    q_std: float
    p_std: float
    q_p_correlation: float | None
    prime_gap_mean: float | None
    prime_gap_std: float | None
    anisotropy_gamma: float
    imaginary_energy_share: float
    phase_entropy: float


def sieve_primes(limit: int) -> list[int]:
    """Return all primes <= limit using a bytearray sieve."""

    if limit < 2:
        return []
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    root = math.isqrt(limit)
    for p in range(2, root + 1):
        if sieve[p]:
            start = p * p
            sieve[start : limit + 1 : p] = b"\x00" * (((limit - start) // p) + 1)
    return [i for i in range(limit + 1) if sieve[i]]


def mean(values: Sequence[float]) -> float:
    return float(sum(values) / len(values)) if values else 0.0


def std(values: Sequence[float]) -> float:
    if len(values) < 2:
        return 0.0
    return float(statistics.pstdev(values))


def pearson(xs: Sequence[float], ys: Sequence[float]) -> float | None:
    if len(xs) != len(ys) or len(xs) < 2:
        return None
    mx = mean(xs)
    my = mean(ys)
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx == 0.0 or vy == 0.0:
        return None
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return float(cov / math.sqrt(vx * vy))


def composite_background(index: int, prime: int, mode: str, seed: int, fermat_base: int) -> int:
    """
    Deterministic q-channel.

    composite:
        Always composite and slowly varying.
    lcg:
        Composite pseudo-random background with little direct p-correlation.
    fermat:
        Arithmetic obstruction background q_p(b), useful for texture analysis.
    """

    n = index + 1
    if mode == "composite":
        return 4 * n + 4
    if mode == "lcg":
        state = (6364136223846793005 * (n + seed) + 1442695040888963407) & ((1 << 64) - 1)
        a = 2 + (state % 100_000)
        b = 2 + ((state >> 17) % 100_000)
        return int(a * b)
    if mode == "fermat":
        q = fermat_quotient_mod_p(fermat_base, prime)
        return int(q) if q is not None else 0
    raise ValueError(f"unknown background mode: {mode}")


def fermat_quotient_mod_p(base: int, p: int) -> int | None:
    """q_p(base) = (base^(p-1)-1) / p mod p, if gcd(base, p) = 1."""

    if math.gcd(base, p) != 1:
        return None
    residue = pow(base, p - 1, p * p)
    return ((residue - 1) // p) % p


def second_fermat_obstruction_mod_p(base: int, p: int) -> int | None:
    """
    Return (base^(p-1)-1) / p^2 mod p when the classical obstruction vanishes.

    This is only meaningful for v_p(base^(p-1)-1) >= 2.
    """

    if math.gcd(base, p) != 1:
        return None
    if fermat_quotient_mod_p(base, p) != 0:
        return None
    modulus = p * p * p
    residue = pow(base, p - 1, modulus)
    return ((residue - 1) // (p * p)) % p


def valuation_base_power_minus_one(base: int, p: int, cap: int = 4) -> int:
    """Return min(cap, v_p(base^(p-1)-1)), with 0 if p divides base."""

    if math.gcd(base, p) != 1:
        return 0
    modulus = p**cap
    residue = pow(base, p - 1, modulus)
    value = 0
    threshold = p
    while value < cap and (residue - 1) % threshold == 0:
        value += 1
        threshold *= p
    return value


def fermat_texture(base: int, primes: Sequence[int], cap: int = 4) -> list[FermatTextureRow]:
    rows: list[FermatTextureRow] = []
    for p in primes:
        if math.gcd(base, p) != 1:
            rows.append(FermatTextureRow(base, p, 0, None, None, None))
            continue
        q = fermat_quotient_mod_p(base, p)
        rows.append(
            FermatTextureRow(
                base=base,
                prime=p,
                valuation=valuation_base_power_minus_one(base, p, cap=cap),
                fermat_quotient_mod_p=q,
                theta=(q / p if q is not None else None),
                second_obstruction_mod_p=second_fermat_obstruction_mod_p(base, p),
            )
        )
    return rows


def reciprocal_box_profile(primes: Sequence[int], epsilons: Sequence[float]) -> list[BoxProfileRow]:
    """Box-counting profile for p -> 1/p in [0, 1]."""

    if not primes:
        return []
    points = [1.0 / p for p in primes]
    rows: list[BoxProfileRow] = []
    for eps in epsilons:
        if eps <= 0 or eps >= 1:
            continue
        boxes = {int(x / eps) for x in points}
        dimension = math.log(max(len(boxes), 1)) / math.log(1.0 / eps)
        rows.append(BoxProfileRow(eps, len(boxes), float(dimension)))
    return rows


def observer_adic_profile(primes: Sequence[int], observers: Sequence[int], max_depth: int) -> list[AdicProfileRow]:
    """Residue occupancy profile for p -> p in Z_ell."""

    rows: list[AdicProfileRow] = []
    for ell in observers:
        if ell < 2:
            continue
        modulus = 1
        for depth in range(1, max_depth + 1):
            modulus *= ell
            residues = {p % modulus for p in primes if p != ell}
            occupied = len(residues)
            dimension = math.log(max(occupied, 1)) / (depth * math.log(ell))
            rows.append(AdicProfileRow(ell, depth, modulus, occupied, float(dimension)))
    return rows


def two_square_repr_prime(p: int) -> tuple[int, int] | None:
    """
    Find a, b with p = a^2 + b^2 for p = 2 or p == 1 mod 4.

    For this diagnostic a direct search is adequate; it is exact for the
    moderate sieve limits this script is intended to inspect.
    """

    if p == 2:
        return (1, 1)
    if p % 4 != 1:
        return None
    root = math.isqrt(p)
    for a in range(1, root + 1):
        b2 = p - a * a
        b = math.isqrt(b2)
        if b * b == b2:
            return (a, b)
    return None


def ramanujan_tau_upto(limit: int) -> list[int]:
    """
    Exact coefficients tau(n) for n <= limit from:

        Delta(x) = x * prod_{m>=1} (1 - x^m)^24.

    Complexity is fine for limit <= a few thousand. This intentionally uses the
    product definition, not zeta or analytic continuation.
    """

    if limit < 1:
        return [0]

    coeff = [0] * limit
    coeff[0] = 1
    binom = [math.comb(24, j) * ((-1) ** j) for j in range(25)]

    for m in range(1, limit):
        nxt = coeff[:]
        max_j = min(24, (limit - 1) // m)
        for power in range(1, max_j + 1):
            delta = m * power
            factor = binom[power]
            for n in range(delta, limit):
                nxt[n] += factor * coeff[n - delta]
        coeff = nxt

    tau = [0] * (limit + 1)
    for n in range(1, limit + 1):
        tau[n] = coeff[n - 1]
    return tau


def phase_entropy(phases: Sequence[float], bins: int = 24) -> float:
    if not phases:
        return 0.0
    counts = [0] * bins
    twopi = 2.0 * math.pi
    for phase in phases:
        x = (phase + math.pi) % twopi
        idx = min(bins - 1, int((x / twopi) * bins))
        counts[idx] += 1
    total = len(phases)
    entropy = 0.0
    for count in counts:
        if count:
            p = count / total
            entropy -= p * math.log(p)
    return float(entropy / math.log(bins))


def build_shadow_points(
    primes: Sequence[int],
    background_mode: str,
    background_seed: int,
    fermat_base: int,
    tau: Sequence[int] | None,
) -> list[ShadowPoint]:
    points: list[ShadowPoint] = []
    previous: int | None = None
    for index, p in enumerate(primes):
        q = composite_background(index, p, background_mode, background_seed, fermat_base)
        gaussian = two_square_repr_prime(p)
        tau_p = tau[p] if tau is not None and p < len(tau) else None
        tau_norm = None
        if tau_p is not None:
            tau_norm = float(tau_p / (2.0 * (p ** 5.5)))
        points.append(
            ShadowPoint(
                index=index,
                q_background=q,
                p_prime=p,
                abs_z=math.hypot(q, p),
                phase=math.atan2(p, q),
                prime_gap=(p - previous if previous is not None else None),
                gaussian_a=(gaussian[0] if gaussian else None),
                gaussian_b=(gaussian[1] if gaussian else None),
                tau_p=tau_p,
                tau_p_normalized=tau_norm,
            )
        )
        previous = p
    return points


def summarize_shadow(points: Sequence[ShadowPoint], gamma: float) -> ShadowSummary:
    qs = [float(point.q_background) for point in points]
    ps = [float(point.p_prime) for point in points]
    gaps = [float(point.prime_gap) for point in points if point.prime_gap is not None]

    q_center = mean(qs)
    p_center = mean(ps)
    q_scale = std(qs) or 1.0
    p_scale = std(ps) or 1.0

    real_energy = 0.0
    imag_energy = 0.0
    anisotropic_phases: list[float] = []
    for q, p in zip(qs, ps):
        real = (q - q_center) / q_scale
        imag = gamma * ((p - p_center) / p_scale)
        real_energy += real * real
        imag_energy += imag * imag
        anisotropic_phases.append(math.atan2(imag, real))

    total_energy = real_energy + imag_energy
    return ShadowSummary(
        count=len(points),
        first_prime=(points[0].p_prime if points else None),
        last_prime=(points[-1].p_prime if points else None),
        q_mean=mean(qs),
        p_mean=mean(ps),
        q_std=std(qs),
        p_std=std(ps),
        q_p_correlation=pearson(qs, ps),
        prime_gap_mean=(mean(gaps) if gaps else None),
        prime_gap_std=(std(gaps) if gaps else None),
        anisotropy_gamma=gamma,
        imaginary_energy_share=(imag_energy / total_energy if total_energy else 0.0),
        phase_entropy=phase_entropy(anisotropic_phases),
    )


def powers_of_two_epsilons(min_power: int, max_power: int) -> list[float]:
    return [2.0 ** (-power) for power in range(min_power, max_power + 1)]


def select_wieferich_primes(base: int, primes: Sequence[int], depth: int, cap: int = 4) -> list[int]:
    return [p for p in primes if valuation_base_power_minus_one(base, p, cap=cap) >= depth]


def write_csv(path: Path, rows: Iterable[object]) -> None:
    rows = list(rows)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        for row in rows:
            writer.writerow(asdict(row))


def run(args: argparse.Namespace) -> dict:
    primes = sieve_primes(args.limit)
    if args.sample:
        primes = primes[: args.sample]

    tau = ramanujan_tau_upto(args.tau_limit) if args.tau_limit > 0 else None
    points = build_shadow_points(
        primes=primes,
        background_mode=args.background,
        background_seed=args.seed,
        fermat_base=args.fermat_base,
        tau=tau,
    )
    summary = summarize_shadow(points, gamma=args.gamma)

    reciprocal_profile = reciprocal_box_profile(primes, powers_of_two_epsilons(args.eps_min_power, args.eps_max_power))
    adic_profile = observer_adic_profile(primes, args.observers, args.adic_depth)

    fermat_rows: list[FermatTextureRow] = []
    wieferich: dict[str, list[int]] = {}
    for base in args.bases:
        texture = fermat_texture(base, primes, cap=args.valuation_cap)
        fermat_rows.extend(texture)
        wieferich[str(base)] = [row.prime for row in texture if row.valuation >= args.wieferich_depth]

    gaussian_count = sum(1 for point in points if point.gaussian_a is not None)
    tau_count = sum(1 for point in points if point.tau_p is not None)

    payload = {
        "parameters": {
            "limit": args.limit,
            "sample": args.sample,
            "background": args.background,
            "fermat_base": args.fermat_base,
            "gamma": args.gamma,
            "bases": args.bases,
            "wieferich_depth": args.wieferich_depth,
            "observers": args.observers,
            "adic_depth": args.adic_depth,
            "tau_limit": args.tau_limit,
        },
        "summary": asdict(summary),
        "gaussian_lift_count": gaussian_count,
        "tau_trace_count": tau_count,
        "wieferich_primes_by_base": wieferich,
        "reciprocal_box_profile": [asdict(row) for row in reciprocal_profile],
        "observer_adic_profile": [asdict(row) for row in adic_profile],
        "first_shadow_points": [asdict(row) for row in points[: args.preview]],
        "fermat_texture_preview": [asdict(row) for row in fermat_rows[: args.preview]],
    }

    if args.out_dir:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "summary.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
        write_csv(out_dir / "shadow_points.csv", points)
        write_csv(out_dir / "reciprocal_box_profile.csv", reciprocal_profile)
        write_csv(out_dir / "observer_adic_profile.csv", adic_profile)
        write_csv(out_dir / "fermat_texture.csv", fermat_rows)

    return payload


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Discrete q + i p prime-shadow observer and arithmetic diagnostics.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--limit", type=int, default=200_000, help="sieve primes up to this integer")
    parser.add_argument("--sample", type=int, default=0, help="use only the first N primes; 0 means all up to limit")
    parser.add_argument("--background", choices=["composite", "lcg", "fermat"], default="lcg")
    parser.add_argument("--seed", type=int, default=20260602, help="deterministic seed for lcg background")
    parser.add_argument("--fermat-base", type=int, default=2, help="base used by the fermat background")
    parser.add_argument("--gamma", type=float, default=4.0, help="anisotropic weight on the prime/imaginary axis")
    parser.add_argument("--bases", type=int, nargs="+", default=[2, 3, 5], help="bases for Fermat/Wieferich texture")
    parser.add_argument("--valuation-cap", type=int, default=4, help="cap for v_p(base^(p-1)-1)")
    parser.add_argument("--wieferich-depth", type=int, default=2, help="selector depth; 2 is classical Wieferich")
    parser.add_argument("--observers", type=int, nargs="+", default=[2, 3, 5, 7, 11])
    parser.add_argument("--adic-depth", type=int, default=6)
    parser.add_argument("--eps-min-power", type=int, default=4, help="start epsilon at 2^-k")
    parser.add_argument("--eps-max-power", type=int, default=18, help="end epsilon at 2^-k")
    parser.add_argument("--tau-limit", type=int, default=1_000, help="compute tau(n) up to this limit; 0 disables")
    parser.add_argument("--preview", type=int, default=12, help="number of rows included in JSON preview")
    parser.add_argument(
        "--out-dir",
        type=str,
        default="",
        help="optional output directory for JSON/CSV files, e.g. outputs/prime_shadow",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    payload = run(args)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
