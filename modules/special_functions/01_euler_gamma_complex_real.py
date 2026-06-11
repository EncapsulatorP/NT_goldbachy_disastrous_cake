"""
01) Euler gamma function on R and C.

Usage:
  python modules/special_functions/01_euler_gamma_complex_real.py --real 5.5
  python modules/special_functions/01_euler_gamma_complex_real.py --complex 0.5 1.25
"""

from __future__ import annotations

import argparse
import math


def gamma_real(x: float) -> float:
    return math.gamma(x)


def gamma_complex(z: complex, terms: int = 60) -> complex:
    # Weierstrass product for 1/Gamma(z):
    # 1/Gamma(z) = z e^{gamma z} prod_{n>=1} (1 + z/n) e^{-z/n}
    # so Gamma(z) is its reciprocal.
    euler_gamma = 0.5772156649015329
    prod = z * math.e ** (euler_gamma * z.real) * complex(
        math.cos(euler_gamma * z.imag), math.sin(euler_gamma * z.imag)
    )
    for n in range(1, terms + 1):
        prod *= (1.0 + z / n) * complex(
            math.cos(-z.imag / n), math.sin(-z.imag / n)
        ) * math.e ** (-z.real / n)
    return 1.0 / prod


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--real", type=float, help="Real input x for Gamma(x)")
    parser.add_argument(
        "--complex",
        nargs=2,
        type=float,
        metavar=("RE", "IM"),
        help="Complex input z = RE + i*IM for Gamma(z)",
    )
    parser.add_argument("--terms", type=int, default=60)
    args = parser.parse_args()

    if args.real is not None:
        print(f"Gamma({args.real}) = {gamma_real(args.real)}")
    if args.complex is not None:
        z = complex(args.complex[0], args.complex[1])
        val = gamma_complex(z, args.terms)
        print(f"Gamma({z}) ~= {val}")


if __name__ == "__main__":
    main()
