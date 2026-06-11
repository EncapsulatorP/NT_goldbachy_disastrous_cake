"""
11) Shapiro branching and Lubin-Tate branching tower (standalone).

This script keeps two constructions separate but comparable:

1) Shapiro-like combinatorial recursion (Rudin-Shapiro style)
   P_{n+1}(z) = P_n(z) + w_n z^{base^n} Q_n(z)
   Q_{n+1}(z) = P_n(z) - w_n z^{base^n} Q_n(z)

2) Lubin-Tate style p-adic branching via the endomorphism
   [p](x) = x^p + p x
   approximated on Z/(p^k)Z. The branching operator is preimage iteration.

Notes:
- Over Q_p, strict additive polynomials are only linear, so we use formal-group
  endomorphism dynamics as the branching mechanism.
- This is a computational finite approximation, not a full local-field solver for
  algebraic extension towers K_n = Q_p(Lambda_n).

Usage examples:
  python modules/dynamical_models/11_shapiro_branching.py --mode shapiro --depth 8 --base 2 --root-order 4
  python modules/dynamical_models/11_shapiro_branching.py --mode lt-tower --p 3 --k 5 --depth 4 --seed 0
  python modules/dynamical_models/11_shapiro_branching.py --mode compare --depth 8 --p 3 --k 5
"""

from __future__ import annotations

import argparse
import cmath
import math


Poly = dict[int, complex]


def poly_add(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for exp, coeff in b.items():
        out[exp] = out.get(exp, 0j) + coeff
    return out


def poly_shift_scale(poly: Poly, shift: int, scale: complex) -> Poly:
    return {exp + shift: scale * coeff for exp, coeff in poly.items()}


def shapiro_polynomials(depth: int, base: int = 2, root_order: int = 2) -> tuple[Poly, Poly]:
    if depth < 0:
        raise ValueError("depth must be >= 0")
    if base < 2:
        raise ValueError("base must be >= 2")
    if root_order < 1:
        raise ValueError("root_order must be >= 1")

    p_poly: Poly = {0: 1.0 + 0j}
    q_poly: Poly = {0: 1.0 + 0j}

    for n in range(depth):
        omega = cmath.exp(2j * math.pi * ((n % root_order) / root_order))
        shift = base**n
        shifted_q = poly_shift_scale(q_poly, shift, omega)
        p_next = poly_add(p_poly, shifted_q)
        q_next = poly_add(p_poly, poly_shift_scale(q_poly, shift, -omega))
        p_poly, q_poly = p_next, q_next

    return p_poly, q_poly


def shapiro_stats(depth: int, base: int = 2, root_order: int = 2) -> dict[str, float]:
    p_poly, _ = shapiro_polynomials(depth=depth, base=base, root_order=root_order)
    coeff_abs = [abs(c) for c in p_poly.values()]
    if not coeff_abs:
        return {"support": 0.0, "l1": 0.0, "l2": 0.0, "linf": 0.0}

    return {
        "support": float(len(p_poly)),
        "l1": float(sum(coeff_abs)),
        "l2": float(math.sqrt(sum(v * v for v in coeff_abs))),
        "linf": float(max(coeff_abs)),
    }


def lt_p_map(x: int, p: int, modulus: int) -> int:
    # Lubin-Tate style endomorphism [p](x)=x^p + p*x over a finite residue ring.
    return (pow(x, p, modulus) + p * x) % modulus


def preimages_of_set(targets: set[int], p: int, modulus: int) -> set[int]:
    pre: set[int] = set()
    for x in range(modulus):
        if lt_p_map(x, p, modulus) in targets:
            pre.add(x)
    return pre


def lt_preimage_tower(p: int, k: int, depth: int, seed: int = 0) -> list[set[int]]:
    if p < 2:
        raise ValueError("p must be >= 2")
    if k < 1:
        raise ValueError("k must be >= 1")
    if depth < 0:
        raise ValueError("depth must be >= 0")

    modulus = p**k
    levels: list[set[int]] = [{seed % modulus}]
    current = levels[0]
    for _ in range(depth):
        current = preimages_of_set(current, p=p, modulus=modulus)
        levels.append(current)
    return levels


def tower_stats(levels: list[set[int]]) -> dict[str, float]:
    if not levels:
        return {"avg_growth_log": 0.0, "max_width": 0.0, "depth": 0.0}

    growth_logs: list[float] = []
    for i in range(1, len(levels)):
        prev = max(1, len(levels[i - 1]))
        curr = len(levels[i])
        growth_logs.append(math.log(1.0 + curr / prev))

    return {
        "avg_growth_log": float(sum(growth_logs) / len(growth_logs)) if growth_logs else 0.0,
        "max_width": float(max(len(level) for level in levels)),
        "depth": float(len(levels) - 1),
    }


def print_shapiro(depth: int, base: int, root_order: int, top_terms: int) -> None:
    p_poly, q_poly = shapiro_polynomials(depth=depth, base=base, root_order=root_order)
    stats = shapiro_stats(depth=depth, base=base, root_order=root_order)

    print("Shapiro-like branching (combinatorial recursion)")
    print(f"  depth={depth}, base={base}, root_order={root_order}")
    print(f"  support(P)={len(p_poly)}, support(Q)={len(q_poly)}")
    print(f"  l1(P)={stats['l1']:.6f}, l2(P)={stats['l2']:.6f}, linf(P)={stats['linf']:.6f}")

    top = sorted(p_poly.items(), key=lambda item: abs(item[1]), reverse=True)[:top_terms]
    print("  top |coeff| terms in P:")
    for exp, coeff in top:
        print(f"    z^{exp}: {coeff}")


def print_tower(p: int, k: int, depth: int, seed: int) -> None:
    levels = lt_preimage_tower(p=p, k=k, depth=depth, seed=seed)
    stats = tower_stats(levels)

    print("Lubin-Tate-style branching tower via [p](x)=x^p + p*x")
    print(f"  p={p}, k={k}, modulus={p**k}, depth={depth}, seed={seed}")
    for i, level in enumerate(levels):
        print(f"  level {i}: {len(level)} node(s)")
    print(f"  avg_growth_log={stats['avg_growth_log']:.8f}, max_width={int(stats['max_width'])}")


def print_compare(depth: int, base: int, root_order: int, p: int, k: int, seed: int) -> None:
    s_stats = shapiro_stats(depth=depth, base=base, root_order=root_order)
    levels = lt_preimage_tower(p=p, k=k, depth=depth, seed=seed)
    t_stats = tower_stats(levels)

    print("Comparison: Shapiro recursion vs Lubin-Tate preimage tower")
    print(f"  Shapiro support={int(s_stats['support'])}, l2={s_stats['l2']:.6f}")
    print(
        f"  LT max_width={int(t_stats['max_width'])}, avg_growth_log={t_stats['avg_growth_log']:.6f}"
    )

    bridge = math.log(1.0 + s_stats["l2"]) + t_stats["avg_growth_log"]
    print(f"  bridge_signal = log(1+l2_shapiro) + avg_growth_log_lt = {bridge:.8f}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["shapiro", "lt-tower", "compare"], default="compare")
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--base", type=int, default=2)
    parser.add_argument("--root-order", type=int, default=2)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--k", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--top-terms", type=int, default=10)
    args = parser.parse_args()

    if args.mode == "shapiro":
        print_shapiro(args.depth, args.base, args.root_order, args.top_terms)
        return

    if args.mode == "lt-tower":
        print_tower(args.p, args.k, args.depth, args.seed)
        return

    print_compare(args.depth, args.base, args.root_order, args.p, args.k, args.seed)


if __name__ == "__main__":
    main()
