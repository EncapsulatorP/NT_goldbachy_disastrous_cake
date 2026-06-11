"""
09) Prime power decomposition and p-adic valuation v_p(n).

Usage:
  python modules/arithmetic_functions/09_prime_power_padic.py --n 7560 --p 3
"""

from __future__ import annotations

import argparse


def prime_power_decomposition(n: int) -> dict[int, int]:
    if n == 0:
        raise ValueError("0 has no finite prime power decomposition")
    x = abs(n)
    fac: dict[int, int] = {}
    d = 2
    while d * d <= x:
        while x % d == 0:
            fac[d] = fac.get(d, 0) + 1
            x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        fac[x] = fac.get(x, 0) + 1
    return fac


def v_p(n: int, p: int) -> int:
    if p <= 1:
        raise ValueError("p must be prime >= 2")
    if n == 0:
        raise ValueError("v_p(0) is infinite")
    x = abs(n)
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--p", type=int, required=True)
    args = parser.parse_args()

    fac = prime_power_decomposition(args.n)
    parts = [f"{q}^{e}" for q, e in sorted(fac.items())]
    print(f"Prime power decomposition of {args.n}: " + " * ".join(parts))
    print(f"v_{args.p}({args.n}) = {v_p(args.n, args.p)}")


if __name__ == "__main__":
    main()
