"""
05) Ramanujan tau function tau(n).

Uses recurrence from q*d/dq log(Delta) = E2:
(n-1) tau(n) = -24 * sum_{m=1..n-1} sigma_1(m) * tau(n-m), n>1
with tau(1)=1.

Usage:
  python modules/modular_forms/05_ramanujan_tau.py --n 20
"""

from __future__ import annotations

import argparse


def sigma1(n: int) -> int:
    s = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            s += d
            if d * d != n:
                s += n // d
        d += 1
    return s


def tau_values_up_to(n: int) -> list[int]:
    if n < 1:
        return [0]
    tau = [0] * (n + 1)
    tau[1] = 1
    for k in range(2, n + 1):
        acc = 0
        for m in range(1, k):
            acc += sigma1(m) * tau[k - m]
        tau[k] = (-24 * acc) // (k - 1)
    return tau


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, required=True)
    args = parser.parse_args()

    vals = tau_values_up_to(args.n)
    for i in range(1, args.n + 1):
        print(f"tau({i}) = {vals[i]}")


if __name__ == "__main__":
    main()
