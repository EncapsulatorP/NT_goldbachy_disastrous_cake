"""
06) Experimental toy Ricci-flow-style evolution with Ramanujan tau forcing and
an inverse-tetration-like term (iterated-log proxy), extended with:

- Shapiro-like recursive branching polynomials.
- p-adic preimage tower branching (finite-ring approximation of iterated
    monodromy-like preimages for x -> x^p).

This is a numerical toy model, not a rigorous geometric Ricci flow solver.

Usage examples:
    python modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py --mode ricci --n 15
    python modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py --mode shapiro --depth 8
    python modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py --mode tower --p 3 --k 5 --depth 4
    python modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py --mode hybrid --n 15 --p 3 --k 5 --depth 4
"""

from __future__ import annotations

import argparse
import math
import cmath


def sigma1(n: int) -> int:
    s = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            s += d
            if d * d != n:
                s += n // d
        d += 1
    return s


def tau_n(n: int) -> int:
    if n == 1:
        return 1
    tau = [0] * (n + 1)
    tau[1] = 1
    for k in range(2, n + 1):
        acc = 0
        for m in range(1, k):
            acc += sigma1(m) * tau[k - m]
        tau[k] = (-24 * acc) // (k - 1)
    return tau[n]


def inverse_tetration_proxy(x: float, depth: int = 3) -> float:
    # A smooth proxy for super-logarithm by repeated logs.
    v = max(x, 1.000001)
    for _ in range(depth):
        v = math.log(v)
        v = max(v, 1e-9)
    return v


def _poly_add(a: dict[int, complex], b: dict[int, complex]) -> dict[int, complex]:
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0j) + c
    return out


def _poly_shift_scale(poly: dict[int, complex], shift: int, scale: complex) -> dict[int, complex]:
    return {e + shift: scale * c for e, c in poly.items()}


def shapiro_like_polynomials(depth: int, base: int = 2, root_order: int = 2) -> tuple[dict[int, complex], dict[int, complex]]:
    # Rudin-Shapiro-like recursion with phase twists by roots of unity:
    # P_{n+1}=P_n + w_n z^{base^n}Q_n, Q_{n+1}=P_n - w_n z^{base^n}Q_n
    P: dict[int, complex] = {0: 1.0 + 0j}
    Q: dict[int, complex] = {0: 1.0 + 0j}
    for n in range(depth):
        phase = cmath.exp(2j * math.pi * ((n % max(1, root_order)) / max(1, root_order)))
        shift = base ** n
        shifted = _poly_shift_scale(Q, shift, phase)
        P_new = _poly_add(P, shifted)
        Q_new = _poly_add(P, _poly_shift_scale(Q, shift, -phase))
        P, Q = P_new, Q_new
    return P, Q


def shapiro_branch_stats(depth: int, base: int = 2, root_order: int = 2) -> dict[str, float]:
    P, _ = shapiro_like_polynomials(depth=depth, base=base, root_order=root_order)
    coeffs = [abs(c) for c in P.values()]
    if not coeffs:
        return {"support_size": 0.0, "l1": 0.0, "l2": 0.0, "linf": 0.0}
    l1 = sum(coeffs)
    l2 = math.sqrt(sum(v * v for v in coeffs))
    linf = max(coeffs)
    return {
        "support_size": float(len(P)),
        "l1": l1,
        "l2": l2,
        "linf": linf,
    }


def p_adic_preimages_mod(y_values: set[int], p: int, modulus: int) -> set[int]:
    # Finite-ring approximation for preimages under f(x)=x^p (mod p^k).
    pre: set[int] = set()
    for x in range(modulus):
        if pow(x, p, modulus) in y_values:
            pre.add(x)
    return pre


def p_adic_preimage_tower(p: int, k: int, depth: int, seed: int = 0) -> list[set[int]]:
    if p < 2:
        raise ValueError("p must be >= 2")
    if k < 1:
        raise ValueError("k must be >= 1")
    modulus = p ** k
    levels: list[set[int]] = [{seed % modulus}]
    current = levels[0]
    for _ in range(depth):
        nxt = p_adic_preimages_mod(current, p=p, modulus=modulus)
        levels.append(nxt)
        current = nxt
    return levels


def tower_branching_score(levels: list[set[int]]) -> float:
    if len(levels) < 2:
        return 0.0
    growth_logs: list[float] = []
    for i in range(1, len(levels)):
        prev = max(1, len(levels[i - 1]))
        curr = len(levels[i])
        growth_logs.append(math.log(1.0 + curr / prev))
    return sum(growth_logs) / len(growth_logs)


def evolve_scalar_curvature(
    n: int,
    steps: int,
    dt: float,
    branch_signal: float = 0.0,
) -> list[float]:
    # dR/dt = -R^2 + alpha*tau(n)*inv_tetration(1+|R|)
    # This mimics nonlinear damping plus arithmetic forcing.
    tval = tau_n(n)
    alpha = 1e-6
    beta = 1e-3
    R = 1.0
    series = [R]
    for _ in range(steps):
        forcing = alpha * tval * inverse_tetration_proxy(1.0 + abs(R), depth=3)
        forcing += beta * branch_signal * inverse_tetration_proxy(1.0 + abs(R), depth=2)
        dR = -R * R + forcing
        R = R + dt * dR
        series.append(R)
    return series


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["ricci", "shapiro", "tower", "hybrid"], default="ricci")
    parser.add_argument("--n", type=int, default=15)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--base", type=int, default=2)
    parser.add_argument("--root-order", type=int, default=2)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--k", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    if args.mode == "shapiro":
        P, Q = shapiro_like_polynomials(args.depth, base=args.base, root_order=args.root_order)
        stats = shapiro_branch_stats(args.depth, base=args.base, root_order=args.root_order)
        print("Shapiro-like branching polynomial stats:")
        print(f"  depth={args.depth}, base={args.base}, root_order={args.root_order}")
        print(f"  support(P)={len(P)}, support(Q)={len(Q)}")
        print(f"  l1(P)={stats['l1']:.6f}, l2(P)={stats['l2']:.6f}, linf(P)={stats['linf']:.6f}")
        top = sorted(P.items(), key=lambda kv: abs(kv[1]), reverse=True)[:10]
        print("  Top |coeff| terms in P:")
        for e, c in top:
            print(f"    z^{e}: {c}")
        return

    if args.mode == "tower":
        levels = p_adic_preimage_tower(p=args.p, k=args.k, depth=args.depth, seed=args.seed)
        score = tower_branching_score(levels)
        print("p-adic preimage tower (finite approximation) for x -> x^p mod p^k")
        print(f"  p={args.p}, k={args.k}, modulus={args.p ** args.k}, depth={args.depth}, seed={args.seed}")
        for i, lvl in enumerate(levels):
            print(f"  level {i}: {len(lvl)} node(s)")
        print(f"  branching_score={score:.8f}")
        return

    branch_signal = 0.0
    if args.mode == "hybrid":
        sh = shapiro_branch_stats(args.depth, base=args.base, root_order=args.root_order)
        levels = p_adic_preimage_tower(p=args.p, k=args.k, depth=args.depth, seed=args.seed)
        tower_score = tower_branching_score(levels)
        branch_signal = tower_score + math.log(1.0 + sh["l2"])
        print(f"Hybrid branch signal = {branch_signal:.8f} (tower + shapiro)")

    path = evolve_scalar_curvature(args.n, args.steps, args.dt, branch_signal=branch_signal)
    print(f"mode={args.mode}")
    print(f"tau({args.n}) = {tau_n(args.n)}")
    print(f"R(0) = {path[0]}")
    print(f"R(T) = {path[-1]}")
    print("Sample trajectory:")
    jump = max(1, args.steps // 10)
    for i in range(0, len(path), jump):
        print(f"  step {i:4d}: R = {path[i]: .8f}")


if __name__ == "__main__":
    main()
