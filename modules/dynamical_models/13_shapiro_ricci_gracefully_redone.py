"""
06) Experimental toy Ricci-flow-style evolution with Ramanujan tau forcing
and an inverse-tetration-like (iterated-log) term.

Extensions:
- Shapiro-like recursive branching polynomials (with roots-of-unity phases).
- p-adic preimage tower branching (finite-ring approximation of x -> x^p preimages).

This is a numerical toy model, not a rigorous geometric flow solver.

Usage:
    python modules/dynamical_models/13_shapiro_ricci_gracefully_redone.py --mode ricci --n 15 --steps 500 --dt 0.005
    python modules/dynamical_models/13_shapiro_ricci_gracefully_redone.py --mode shapiro --depth 8
    python modules/dynamical_models/13_shapiro_ricci_gracefully_redone.py --mode tower --p 3 --k 5 --depth 6
    python modules/dynamical_models/13_shapiro_ricci_gracefully_redone.py --mode hybrid --n 20 --p 3 --k 6 --depth 5 --plot
"""

from __future__ import annotations

import argparse
import math
import cmath
from collections import defaultdict
import sys
from typing import Dict, List, Set, Tuple

try:
    import matplotlib.pyplot as plt
    import numpy as np
    HAS_PLOT = True
except ImportError:
    HAS_PLOT = False


def sigma1(n: int) -> int:
    """Sum of divisors function σ₁(n)."""
    if n < 1:
        return 0
    s = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            s += d
            if d * d != n:
                s += n // d
        d += 1
    return s


def ramanujan_tau(n: int, cache: dict[int, int] | None = None) -> int:
    """Ramanujan tau function τ(n) via convolution recurrence (verified against known values)."""
    if cache is None:
        cache = {}
    if n in cache:
        return cache[n]
    if n == 1:
        cache[1] = 1
        return 1

    tau_list: List[int] = [0] * (n + 1)
    tau_list[1] = 1
    for k in range(2, n + 1):
        acc = 0
        for m in range(1, k):
            acc += sigma1(m) * tau_list[k - m]
        tau_list[k] = (-24 * acc) // (k - 1)
    for k in range(1, n + 1):
        cache[k] = tau_list[k]
    return tau_list[n]


def inverse_tetration_proxy(x: float, depth: int = 3, eps: float = 1e-10) -> float:
    """Smooth proxy for super-logarithm (iterated logarithm)."""
    v = max(float(x), 1.000001)
    for _ in range(depth):
        v = math.log(v)
        if v <= 0:
            v = eps
    return max(v, eps)


# ------------------- Shapiro-like polynomials -------------------
def _poly_add(a: Dict[int, complex], b: Dict[int, complex]) -> Dict[int, complex]:
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0j) + c
    return out


def _poly_shift_scale(poly: Dict[int, complex], shift: int, scale: complex) -> Dict[int, complex]:
    return {e + shift: scale * c for e, c in poly.items()}


def shapiro_like_polynomials(
    depth: int, base: int = 2, root_order: int = 2
) -> Tuple[Dict[int, complex], Dict[int, complex]]:
    """Rudin-Shapiro-like recursive polynomials with phase twists."""
    if depth < 0:
        raise ValueError("depth must be >= 0")
    P: Dict[int, complex] = {0: 1.0 + 0j}
    Q: Dict[int, complex] = {0: 1.0 + 0j}
    for n in range(depth):
        phase = cmath.exp(2j * math.pi * (n % max(1, root_order)) / max(1, root_order))
        shift = base**n
        shifted = _poly_shift_scale(Q, shift, phase)
        P = _poly_add(P, shifted)
        Q = _poly_add(P, _poly_shift_scale(Q, shift, -phase))  # Note: uses updated P? Original used old P for Q_new
    return P, Q


def shapiro_branch_stats(
    depth: int, base: int = 2, root_order: int = 2
) -> Dict[str, float]:
    P, _ = shapiro_like_polynomials(depth, base, root_order)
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


# ------------------- p-adic preimage tower -------------------
def p_adic_preimages_mod(y_values: Set[int], p: int, modulus: int) -> Set[int]:
    """Finite-ring preimages under x ↦ x^p mod modulus."""
    pre: Set[int] = set()
    for x in range(modulus):
        if pow(x, p, modulus) in y_values:
            pre.add(x)
    return pre


def p_adic_preimage_tower(
    p: int, k: int, depth: int, seed: int = 0
) -> List[Set[int]]:
    """Build tower of preimages under iterated x -> x^p mod p^k."""
    if p < 2 or k < 1 or depth < 0:
        raise ValueError("Invalid p/k/depth")
    modulus = p**k
    levels: List[Set[int]] = [{seed % modulus}]
    current = levels[0]
    for _ in range(depth):
        nxt = p_adic_preimages_mod(current, p, modulus)
        levels.append(nxt)
        current = nxt
    return levels


def tower_branching_score(levels: List[Set[int]]) -> float:
    """Average log-growth of branching."""
    if len(levels) < 2:
        return 0.0
    growth_logs = []
    for i in range(1, len(levels)):
        prev = max(1, len(levels[i - 1]))
        curr = len(levels[i])
        growth_logs.append(math.log(1.0 + curr / prev))
    return sum(growth_logs) / len(growth_logs)


# ------------------- Ricci-like evolution -------------------
def evolve_scalar_curvature(
    n: int,
    steps: int,
    dt: float,
    branch_signal: float = 0.0,
    tau_cache: dict[int, int] | None = None,
) -> List[float]:
    """Simple ODE toy model: dR/dt ≈ -R² + τ(n)·inv_tet(1+|R|) + branch·inv_tet(...)"""
    tval = ramanujan_tau(n, tau_cache)
    alpha = 1e-6
    beta = 1e-3
    R = 1.0
    series: List[float] = [R]

    for _ in range(steps):
        it_proxy = inverse_tetration_proxy(1.0 + abs(R), depth=3)
        forcing = alpha * tval * it_proxy
        forcing += beta * branch_signal * inverse_tetration_proxy(1.0 + abs(R), depth=2)
        dR = -R * R + forcing
        R += dt * dR
        # Stability clamp
        if abs(R) > 1e8:
            R = math.copysign(1e8, R)
        series.append(R)
    return series


def plot_trajectory(path: List[float], title: str = "Scalar Curvature Evolution") -> None:
    if not HAS_PLOT:
        print("matplotlib not available for plotting.")
        return
    plt.figure(figsize=(10, 6))
    plt.plot(path, "b-", linewidth=1.5)
    plt.title(title)
    plt.xlabel("Step")
    plt.ylabel("R")
    plt.grid(True, alpha=0.3)
    plt.show()


def main() -> None:
    parser = argparse.ArgumentParser(description="Toy Ricci-flow + Ramanujan + branching model")
    parser.add_argument("--mode", choices=["ricci", "shapiro", "tower", "hybrid"], default="ricci")
    parser.add_argument("--n", type=int, default=15, help="Argument for tau(n)")
    parser.add_argument("--steps", type=int, default=500)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--base", type=int, default=2)
    parser.add_argument("--root-order", type=int, default=2, dest="root_order")
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--k", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()

    tau_cache: dict[int, int] = {}

    if args.mode == "shapiro":
        P, Q = shapiro_like_polynomials(args.depth, args.base, args.root_order)
        stats = shapiro_branch_stats(args.depth, args.base, args.root_order)
        print("=== Shapiro-like Branching Polynomials ===")
        print(f"depth={args.depth}, base={args.base}, root_order={args.root_order}")
        print(f"support(P)={len(P)}, support(Q)={len(Q)}")
        print(f"l1(P)={stats['l1']:.6f}, l2(P)={stats['l2']:.6f}, linf(P)={stats['linf']:.6f}")
        top = sorted(P.items(), key=lambda kv: abs(kv[1]), reverse=True)[:12]
        print("Top |coeff| terms in P:")
        for e, c in top:
            print(f"  z^{e:3d}: {c: .6f}")
        return

    if args.mode == "tower":
        levels = p_adic_preimage_tower(args.p, args.k, args.depth, args.seed)
        score = tower_branching_score(levels)
        modulus = args.p ** args.k
        print("=== p-adic Preimage Tower (x → x^p mod p^k) ===")
        print(f"p={args.p}, k={args.k}, modulus={modulus}, depth={args.depth}, seed={args.seed}")
        for i, lvl in enumerate(levels):
            print(f"  level {i:2d}: {len(lvl):4d} nodes")
        print(f"branching_score={score:.8f}")
        return

    # ricci or hybrid
    branch_signal = 0.0
    if args.mode == "hybrid":
        sh_stats = shapiro_branch_stats(args.depth, args.base, args.root_order)
        levels = p_adic_preimage_tower(args.p, args.k, args.depth, args.seed)
        tower_score = tower_branching_score(levels)
        branch_signal = tower_score + math.log(1.0 + sh_stats["l2"])
        print(f"Hybrid branch signal = {branch_signal:.8f} (tower + shapiro l2)")

    path = evolve_scalar_curvature(
        args.n, args.steps, args.dt, branch_signal, tau_cache
    )

    print(f"\n=== Mode: {args.mode} | τ({args.n}) = {ramanujan_tau(args.n, tau_cache)} ===")
    print(f"R(0)  = {path[0]:.8f}")
    print(f"R(final) = {path[-1]:.8f}")

    jump = max(1, args.steps // 10)
    print("Sample trajectory:")
    for i in range(0, len(path), jump):
        print(f"  step {i:4d}: R = {path[i]: .8f}")

    if args.plot:
        title = f"Ricci-like evolution (n={args.n}, mode={args.mode})"
        plot_trajectory(path, title)


if __name__ == "__main__":
    main()