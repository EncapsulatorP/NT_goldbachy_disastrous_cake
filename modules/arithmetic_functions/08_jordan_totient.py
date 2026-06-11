"""
08) Jordan totient function J_k(n):

J_k(n) = n^k * prod_{p|n}(1 - p^{-k})

Usage:
  python modules/arithmetic_functions/08_jordan_totient.py --n 60 --k 2
"""

from __future__ import annotations

import argparse


def prime_factors_distinct(n: int) -> list[int]:
    x = n
    factors: list[int] = []
    d = 2
    while d * d <= x:
        if x % d == 0:
            factors.append(d)
            while x % d == 0:
                x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        factors.append(x)
    return factors


def jordan_totient(n: int, k: int) -> int:
    if n <= 0 or k <= 0:
        raise ValueError("n and k must be positive")
    num = n ** k
    den = 1
    for p in prime_factors_distinct(n):
        num *= p ** k - 1
        den *= p ** k
    return num // den


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--k", type=int, required=True)
    args = parser.parse_args()

    print(f"J_{args.k}({args.n}) = {jordan_totient(args.n, args.k)}")


if __name__ == "__main__":
    main()
