"""
03) Modular discriminant Delta(tau).

Delta(tau) = q * prod_{n>=1}(1-q^n)^24 = eta(tau)^24

Usage:
  python modules/modular_forms/03_modular_discriminant.py --re 0.0 --im 1.0 --terms 120
"""

from __future__ import annotations

import argparse
import cmath
import math


def modular_discriminant(tau: complex, terms: int = 120) -> complex:
    q = cmath.exp(2j * math.pi * tau)
    prod = 1.0 + 0j
    qn = q
    for _ in range(1, terms + 1):
        prod *= (1.0 - qn) ** 24
        qn *= q
    return q * prod


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--re", type=float, required=True)
    parser.add_argument("--im", type=float, required=True)
    parser.add_argument("--terms", type=int, default=120)
    args = parser.parse_args()

    tau = complex(args.re, args.im)
    if tau.imag <= 0:
        raise ValueError("Im(tau) must be > 0")
    val = modular_discriminant(tau, args.terms)
    print(f"Delta({tau}) ~= {val}")


if __name__ == "__main__":
    main()
