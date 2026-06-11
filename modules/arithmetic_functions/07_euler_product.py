"""
07) Euler product for zeta(s):

zeta(s) = prod_{p prime} 1/(1 - p^{-s}) for Re(s) > 1.

Usage:
  python modules/arithmetic_functions/07_euler_product.py --sre 2.0 --sim 0.0 --pmax 1000
"""

from __future__ import annotations

import argparse
import cmath


def sieve(n: int) -> list[int]:
    if n < 2:
        return []
    is_prime = [True] * (n + 1)
    is_prime[0] = False
    is_prime[1] = False
    p = 2
    while p * p <= n:
        if is_prime[p]:
            m = p * p
            while m <= n:
                is_prime[m] = False
                m += p
        p += 1
    return [i for i, v in enumerate(is_prime) if v]


def euler_product_zeta(s: complex, pmax: int) -> complex:
    prod = 1.0 + 0j
    for p in sieve(pmax):
        prod *= 1.0 / (1.0 - p ** (-s))
    return prod


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sre", type=float, required=True)
    parser.add_argument("--sim", type=float, default=0.0)
    parser.add_argument("--pmax", type=int, default=1000)
    args = parser.parse_args()

    s = complex(args.sre, args.sim)
    if s.real <= 1:
        raise ValueError("Need Re(s) > 1 for Euler product convergence")
    val = euler_product_zeta(s, args.pmax)
    print(f"Euler-product approximation of zeta({s}) with p<= {args.pmax}: {val}")


if __name__ == "__main__":
    main()
