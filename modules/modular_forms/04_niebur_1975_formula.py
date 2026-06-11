"""
04) Douglas Niebur (1975)-style coefficient formula for j-function coefficients.

Approximate c(n) in j(tau) = q^-1 + 744 + sum_{n>=1} c(n) q^n using a
truncated Kloosterman-Bessel series:

c(n) ~= (2*pi/sqrt(n)) * sum_{k=1..K} (A_k(n)/k) * I1(4*pi*sqrt(n)/k)

where A_k(n) is implemented via a Kloosterman-type exponential sum.

Usage:
  python modules/modular_forms/04_niebur_1975_formula.py --n 1 --kmax 30
"""

from __future__ import annotations

import argparse
import cmath
import math


def egcd(a: int, b: int) -> tuple[int, int, int]:
    if b == 0:
        return a, 1, 0
    g, x1, y1 = egcd(b, a % b)
    return g, y1, x1 - (a // b) * y1


def inv_mod(a: int, m: int) -> int:
    g, x, _ = egcd(a, m)
    if g != 1:
        raise ValueError("No modular inverse")
    return x % m


def bessel_i1(x: float, terms: int = 50) -> float:
    # I1(x) = sum_{m>=0} (x/2)^(2m+1) / (m!(m+1)!)
    total = 0.0
    half = x / 2.0
    for m in range(terms):
        num = half ** (2 * m + 1)
        den = math.factorial(m) * math.factorial(m + 1)
        total += num / den
    return total


def A_k(n: int, k: int) -> complex:
    s = 0.0 + 0j
    for h in range(1, k + 1):
        if math.gcd(h, k) != 1:
            continue
        h_inv = inv_mod(h, k)
        # Kloosterman-like phase for j-coefficients with m=-1.
        phase = 2j * math.pi * ((-n * h + h_inv) / k)
        s += cmath.exp(phase)
    return s


def niebur_j_coefficient(n: int, kmax: int = 30) -> float:
    if n <= 0:
        raise ValueError("n must be >= 1")
    root = math.sqrt(n)
    acc = 0.0 + 0j
    for k in range(1, kmax + 1):
        acc += (A_k(n, k) / k) * bessel_i1(4.0 * math.pi * root / k)
    val = (2.0 * math.pi / root) * acc
    return val.real


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--kmax", type=int, default=30)
    args = parser.parse_args()

    c_n = niebur_j_coefficient(args.n, args.kmax)
    print(f"Approx c({args.n}) from truncated Niebur series ~= {c_n}")


if __name__ == "__main__":
    main()
