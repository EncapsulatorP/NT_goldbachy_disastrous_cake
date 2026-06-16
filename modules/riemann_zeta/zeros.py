"""Bracket-and-refine searches for non-trivial zeta zeros on the critical line."""

from __future__ import annotations

from dataclasses import dataclass

import mpmath as mp

from .hardy import gram_points_up_to, hardy_z, interval_zero_count


@dataclass(frozen=True)
class ZeroBracket:
    left: mp.mpf
    right: mp.mpf
    depth: int
    expected_count: int


@dataclass(frozen=True)
class NonTrivialZero:
    index: int
    t: mp.mpf
    z_value: mp.mpf
    residual: mp.mpf
    bracket_left: mp.mpf
    bracket_right: mp.mpf
    bisection_steps: int


def _as_mpf(value: float | int | str | mp.mpf) -> mp.mpf:
    return mp.mpf(value)


def _sign(value: mp.mpf, zero_tol: mp.mpf) -> int:
    if abs(value) <= zero_tol:
        return 0
    return 1 if value > 0 else -1


def _initial_grid(
    t_min: mp.mpf, t_max: mp.mpf, grid: str, step: mp.mpf
) -> list[mp.mpf]:
    if grid == "uniform":
        points = [t_min]
        current = t_min
        while current < t_max:
            current = min(current + step, t_max)
            if current > points[-1]:
                points.append(current)
        return points

    gram_points = [point for point in gram_points_up_to(t_max) if t_min < point < t_max]
    points = [t_min, *gram_points, t_max]
    deduped: list[mp.mpf] = []
    for point in points:
        if not deduped or point != deduped[-1]:
            deduped.append(point)
    return deduped


def _collect_brackets(
    left: mp.mpf,
    right: mp.mpf,
    f_left: mp.mpf,
    f_right: mp.mpf,
    expected_count: int,
    depth: int,
    max_depth: int,
    zero_tol: mp.mpf,
) -> list[ZeroBracket]:
    if expected_count <= 0:
        return []

    left_sign = _sign(f_left, zero_tol)
    right_sign = _sign(f_right, zero_tol)
    if expected_count == 1 and (left_sign == 0 or right_sign == 0 or left_sign * right_sign < 0):
        return [ZeroBracket(left=left, right=right, depth=depth, expected_count=expected_count)]

    if depth >= max_depth:
        raise RuntimeError(
            f"Unable to isolate all zeros in [{left}, {right}] within max_depth={max_depth}"
        )

    parts = max(8, 4 * expected_count)
    delta = (right - left) / parts
    points = [left + k * delta for k in range(parts + 1)]
    values = [f_left]
    for point in points[1:-1]:
        values.append(hardy_z(point))
    values.append(f_right)

    brackets: list[ZeroBracket] = []
    for idx in range(parts):
        sub_left = points[idx]
        sub_right = points[idx + 1]
        sub_count = interval_zero_count(sub_left, sub_right)
        if sub_count <= 0:
            continue
        brackets.extend(
            _collect_brackets(
                left=sub_left,
                right=sub_right,
                f_left=values[idx],
                f_right=values[idx + 1],
                expected_count=sub_count,
                depth=depth + 1,
                max_depth=max_depth,
                zero_tol=zero_tol,
            )
        )
    return brackets


def _refine_bracket(
    bracket: ZeroBracket,
    target_tol: mp.mpf,
    zero_tol: mp.mpf,
    max_bisection_steps: int,
) -> NonTrivialZero:
    left = bracket.left
    right = bracket.right
    f_left = hardy_z(left)
    f_right = hardy_z(right)

    if abs(f_left) <= zero_tol:
        return NonTrivialZero(
            index=0,
            t=left,
            z_value=f_left,
            residual=abs(f_left),
            bracket_left=left,
            bracket_right=right,
            bisection_steps=0,
        )
    if abs(f_right) <= zero_tol:
        return NonTrivialZero(
            index=0,
            t=right,
            z_value=f_right,
            residual=abs(f_right),
            bracket_left=left,
            bracket_right=right,
            bisection_steps=0,
        )

    steps = 0
    while right - left > target_tol and steps < max_bisection_steps:
        midpoint = (left + right) / 2
        f_mid = hardy_z(midpoint)
        if abs(f_mid) <= zero_tol:
            left = midpoint
            right = midpoint
            f_left = f_mid
            f_right = f_mid
            break
        if _sign(f_left, zero_tol) * _sign(f_mid, zero_tol) <= 0:
            right = midpoint
            f_right = f_mid
        else:
            left = midpoint
            f_left = f_mid
        steps += 1

    root = (left + right) / 2
    try:
        candidate = mp.findroot(lambda t: hardy_z(t), (left, right), solver="secant")
        if left <= candidate <= right:
            root = candidate
    except (ValueError, ZeroDivisionError):
        pass

    z_value = hardy_z(root)
    return NonTrivialZero(
        index=0,
        t=root,
        z_value=z_value,
        residual=abs(z_value),
        bracket_left=bracket.left,
        bracket_right=bracket.right,
        bisection_steps=steps,
    )


def _dedupe_zeros(zeros: list[NonTrivialZero], target_tol: mp.mpf) -> list[NonTrivialZero]:
    deduped: list[NonTrivialZero] = []
    for zero in sorted(zeros, key=lambda row: row.t):
        if deduped and abs(zero.t - deduped[-1].t) <= target_tol:
            if zero.residual < deduped[-1].residual:
                deduped[-1] = zero
            continue
        deduped.append(zero)
    return deduped


def find_zeros_in_interval(
    t_min: float | int | str | mp.mpf,
    t_max: float | int | str | mp.mpf,
    *,
    grid: str = "auto",
    step: float | int | str | mp.mpf = "0.5",
    dps: int = 50,
    target_tol: float | int | str | mp.mpf = "1e-20",
    zero_tol: float | int | str | mp.mpf = "1e-12",
    max_depth: int = 8,
    max_bisection_steps: int = 256,
) -> list[NonTrivialZero]:
    lower = _as_mpf(t_min)
    upper = _as_mpf(t_max)
    if lower < 0 or upper < 0:
        raise ValueError("Need 0 <= t_min <= t_max")
    if upper < lower:
        raise ValueError("Need 0 <= t_min <= t_max")

    grid_name = grid
    if grid_name not in {"auto", "gram", "uniform"}:
        raise ValueError("grid must be one of: auto, gram, uniform")

    with mp.workdps(dps):
        target = _as_mpf(target_tol)
        zero_threshold = _as_mpf(zero_tol)
        step_size = _as_mpf(step)

        if grid_name == "auto":
            grid_name = "gram" if upper >= mp.grampoint(0) else "uniform"

        points = _initial_grid(lower, upper, grid_name, step_size)
        values = [hardy_z(point) for point in points]
        brackets: list[ZeroBracket] = []
        for idx in range(len(points) - 1):
            expected = interval_zero_count(points[idx], points[idx + 1])
            if expected <= 0:
                continue
            brackets.extend(
                _collect_brackets(
                    left=points[idx],
                    right=points[idx + 1],
                    f_left=values[idx],
                    f_right=values[idx + 1],
                    expected_count=expected,
                    depth=0,
                    max_depth=max_depth,
                    zero_tol=zero_threshold,
                )
            )

        zeros = [_refine_bracket(bracket, target, zero_threshold, max_bisection_steps) for bracket in brackets]
        zeros = _dedupe_zeros(zeros, target)
        expected_total = interval_zero_count(lower, upper)
        if len(zeros) != expected_total:
            raise RuntimeError(
                f"Isolated {len(zeros)} zero(s) in [{lower}, {upper}] but reference count is {expected_total}"
            )

        start_index = interval_zero_count(0, lower)
        indexed: list[NonTrivialZero] = []
        for offset, zero in enumerate(sorted(zeros, key=lambda row: row.t), start=1):
            indexed.append(
                NonTrivialZero(
                    index=start_index + offset,
                    t=zero.t,
                    z_value=zero.z_value,
                    residual=zero.residual,
                    bracket_left=zero.bracket_left,
                    bracket_right=zero.bracket_right,
                    bisection_steps=zero.bisection_steps,
                )
            )
        return indexed


def nth_zero(n: int, dps: int = 50) -> mp.mpc:
    if n < 1:
        raise ValueError("Need n >= 1")
    with mp.workdps(dps):
        return mp.zetazero(n)


def nth_zeros(start: int, count: int, dps: int = 50) -> list[mp.mpc]:
    if start < 1:
        raise ValueError("Need start >= 1")
    if count < 0:
        raise ValueError("Need count >= 0")
    with mp.workdps(dps):
        return [mp.zetazero(index) for index in range(start, start + count)]
