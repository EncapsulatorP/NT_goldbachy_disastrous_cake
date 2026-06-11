"""
02) Dedekind eta function eta(tau).

eta(tau) = q^(1/24) * prod_{n>=1} (1 - q^n), q = exp(2*pi*i*tau), Im(tau)>0

Usage:
  python modules/modular_forms/02_dedekind_eta.py --re 0.0 --im 1.0 --terms 100
"""

from __future__ import annotations

import argparse
import cmath
import math


def dedekind_eta(tau: complex, terms: int = 100) -> complex:
    q = cmath.exp(2j * math.pi * tau)
    prod = 1.0 + 0j
    qn = q
    for _ in range(1, terms + 1):
        prod *= (1.0 - qn)
        qn *= q
    return q ** (1.0 / 24.0) * prod


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--re", type=float, required=True)
    parser.add_argument("--im", type=float, required=True)
    parser.add_argument("--terms", type=int, default=100)
    args = parser.parse_args()

    tau = complex(args.re, args.im)
    if tau.imag <= 0:
        raise ValueError("Im(tau) must be > 0")
    val = dedekind_eta(tau, args.terms)
    print(f"eta({tau}) ~= {val}")


if __name__ == "__main__":
    main()
