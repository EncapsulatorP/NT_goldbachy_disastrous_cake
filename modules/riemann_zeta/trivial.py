"""Trivial-zero helpers for the Riemann zeta function."""

from __future__ import annotations

import mpmath as mp


def trivial_zero(n: int) -> int:
    if n < 1:
        raise ValueError("Need n >= 1")
    return -2 * n


def trivial_zeros(count: int) -> list[int]:
    if count < 0:
        raise ValueError("Need count >= 0")
    return [trivial_zero(n) for n in range(1, count + 1)]


def classify_integer_argument(s: int) -> str:
    if s < 0 and s % 2 == 0:
        return "trivial_zero"
    if s > 0 and s % 2 == 0:
        return "positive_even_cancelled_by_gamma_pole"
    return "nonzero_integer"


def trivial_zero_check_rows(
    points: list[int] | None = None, dps: int = 50
) -> list[dict[str, str | int]]:
    sample_points = points if points is not None else [-3, -2, -1, 2]
    with mp.workdps(dps):
        rows: list[dict[str, str | int]] = []
        for s in sample_points:
            rows.append(
                {
                    "s": s,
                    "classification": classify_integer_argument(s),
                    "sin_pi_s_over_2": mp.nstr(mp.sin(mp.pi * mp.mpf(s) / 2), 20),
                    "zeta_s": mp.nstr(mp.zeta(s), 20),
                }
            )
        return rows
