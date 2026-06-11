"""
10) Coprime pairs in [1..n] x [1..n].

Counts ordered pairs (a,b) with gcd(a,b)=1.
Also optionally prints first few pairs.

Usage:
  python modules/counting/10_coprime_pairs.py --n 20 --sample 20
"""

from __future__ import annotations

import argparse
import math


def phi_values(n: int) -> list[int]:
    phi = list(range(n + 1))
    for p in range(2, n + 1):
        if phi[p] == p:
            for m in range(p, n + 1, p):
                phi[m] -= phi[m] // p
    return phi


def count_coprime_pairs(n: int) -> int:
    # Number of ordered coprime pairs in [1..n]^2 is 1 + 2*sum_{k=2..n} phi(k).
    if n < 1:
        return 0
    phi = phi_values(n)
    return 1 + 2 * sum(phi[2:])


def sample_pairs(n: int, limit: int) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for a in range(1, n + 1):
        for b in range(1, n + 1):
            if math.gcd(a, b) == 1:
                out.append((a, b))
                if len(out) >= limit:
                    return out
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--sample", type=int, default=0)
    args = parser.parse_args()

    total = count_coprime_pairs(args.n)
    print(f"Ordered coprime pairs in [1..{args.n}]^2: {total}")
    if args.sample > 0:
        print("Sample pairs:")
        for a, b in sample_pairs(args.n, args.sample):
            print(f"({a}, {b})")


if __name__ == "__main__":
    main()
