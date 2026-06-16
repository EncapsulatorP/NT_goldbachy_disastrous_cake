"""Hardy Z-function helpers and zero-counting summaries."""

from __future__ import annotations

import mpmath as mp


def as_mpf(value: float | int | str | mp.mpf) -> mp.mpf:
    return mp.mpf(value)


def hardy_theta(t: float | int | str | mp.mpf) -> mp.mpf:
    return mp.siegeltheta(as_mpf(t))


def zeta_on_critical_line(t: float | int | str | mp.mpf) -> mp.mpc:
    return mp.zeta(mp.mpf("0.5") + 1j * as_mpf(t))


def hardy_z(t: float | int | str | mp.mpf) -> mp.mpf:
    return mp.siegelz(as_mpf(t))


def gram_point(n: int) -> mp.mpf:
    if n < 0:
        raise ValueError("Gram point index must be non-negative")
    return mp.grampoint(n)


def gram_points_up_to(t_max: float | int | str | mp.mpf) -> list[mp.mpf]:
    upper = as_mpf(t_max)
    if upper < 0:
        return []

    points: list[mp.mpf] = []
    n = 0
    while True:
        point = mp.grampoint(n)
        if point > upper:
            break
        points.append(point)
        n += 1
    return points


def nontrivial_zero_count(t: float | int | str | mp.mpf) -> int:
    upper = as_mpf(t)
    if upper <= 0:
        return 0
    return int(mp.nzeros(upper))


def interval_zero_count(
    t_min: float | int | str | mp.mpf, t_max: float | int | str | mp.mpf
) -> int:
    lower = as_mpf(t_min)
    upper = as_mpf(t_max)
    if upper < lower:
        raise ValueError("Need t_max >= t_min")
    if upper <= 0:
        return 0
    return nontrivial_zero_count(upper) - nontrivial_zero_count(max(lower, mp.mpf("0")))


def riemann_von_mangoldt_smooth(t: float | int | str | mp.mpf) -> mp.mpf:
    upper = as_mpf(t)
    if upper <= 0:
        return mp.zero
    return hardy_theta(upper) / mp.pi + 1


def arg_zeta_correction_from_count(t: float | int | str | mp.mpf) -> mp.mpf:
    upper = as_mpf(t)
    if upper <= 0:
        return mp.zero
    return mp.mpf(nontrivial_zero_count(upper)) - riemann_von_mangoldt_smooth(upper)
