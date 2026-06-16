"""
goldie_to_fix.py — Generate outputs/plots/goldie_to_fix.png

Two-panel Goldie scatter:

  LEFT  (broken, for reference): log Phi(x) vs log(3x^2/pi^2)
        Demonstrates the 'Benford first-wins' artifact: log-log of any
        power-law quantity gives r=1.00000 trivially because both sides
        scale as 2*log(x) + const.  Legend: totient Phi(x) r=1.00000.

  RIGHT (corrected): R(N)/N = G(N)*(ln N)^2/N  vs  S(N) in linear space.
        After stripping the N/(ln N)^2 trend the residual IS the singular
        series S(N), Mobius-built via exact SPF factorization.

Usage:
  python scripts/goldie_to_fix.py
  python scripts/goldie_to_fix.py --nmax 40000 --c2-pmax 100000
  python scripts/goldie_to_fix.py --out outputs/plots/goldie_to_fix.png
"""

from __future__ import annotations

import argparse
import math
import os
import sys

try:
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib is required: pip install matplotlib", file=sys.stderr)
    sys.exit(1)


# ---------------------------------------------------------------------------
# Sieves
# ---------------------------------------------------------------------------

def _build_sieve(nmax: int) -> list[int]:
    is_p = bytearray([1]) * (nmax + 1)
    is_p[0] = is_p[1] = 0
    d = 2
    while d * d <= nmax:
        if is_p[d]:
            for m in range(d * d, nmax + 1, d):
                is_p[m] = 0
        d += 1
    return [i for i, v in enumerate(is_p) if v]


def _spf_sieve(nmax: int) -> list[int]:
    spf = list(range(nmax + 1))
    d = 2
    while d * d <= nmax:
        if spf[d] == d:
            for m in range(d * d, nmax + 1, d):
                if spf[m] == m:
                    spf[m] = d
        d += 1
    return spf


def _odd_prime_factors(n: int, spf: list[int]) -> list[int]:
    seen: list[int] = []
    while n > 1:
        p = spf[n]
        if p > 2 and (not seen or seen[-1] != p):
            seen.append(p)
        while n % p == 0:
            n //= p
    return seen


# ---------------------------------------------------------------------------
# Twin prime constant  C2 = prod_{odd p} (1 - 1/(p-1)^2)
# ---------------------------------------------------------------------------

def twin_prime_constant(pmax: int) -> float:
    c2 = 1.0
    for p in _build_sieve(pmax):
        if p > 2:
            c2 *= 1.0 - 1.0 / (p - 1) ** 2
    return c2


# ---------------------------------------------------------------------------
# Cumulative Euler totient  Phi(x) = sum_{n<=x} phi(n)  ~  3x^2/pi^2
# ---------------------------------------------------------------------------

def cumulative_phi(nmax: int) -> list[int]:
    phi = list(range(nmax + 1))
    for p in range(2, nmax + 1):
        if phi[p] == p:
            for m in range(p, nmax + 1, p):
                phi[m] -= phi[m] // p
    cum = [0] * (nmax + 1)
    for n in range(1, nmax + 1):
        cum[n] = cum[n - 1] + phi[n]
    return cum


# ---------------------------------------------------------------------------
# Singular series  S(N) = 2*C2 * prod_{odd p|N} (p-1)/(p-2)
# ---------------------------------------------------------------------------

def singular_series_all(nmax: int, c2: float, spf: list[int]) -> list[float]:
    S = [0.0] * (nmax + 1)
    base = 2.0 * c2
    for n in range(4, nmax + 1, 2):
        s = base
        for p in _odd_prime_factors(n, spf):
            s *= (p - 1.0) / (p - 2.0)
        S[n] = s
    return S


# ---------------------------------------------------------------------------
# Goldbach counts  G(N) = #{unordered {p,q}: p+q=N, p<=q, both prime}
# ---------------------------------------------------------------------------

def goldbach_counts(nmax: int) -> list[int]:
    primes = _build_sieve(nmax)
    G = [0] * (nmax + 1)
    for i, p in enumerate(primes):
        for q in primes[i:]:
            s = p + q
            if s > nmax:
                break
            if s % 2 == 0:
                G[s] += 1
    return G


# ---------------------------------------------------------------------------
# Pearson correlation
# ---------------------------------------------------------------------------

def pearson_r(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    denom = math.sqrt(
        sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)
    )
    return num / denom if denom else float("nan")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nmax", type=int, default=40_000,
                        help="Upper bound for even N  (default 40 000)")
    parser.add_argument("--c2-pmax", type=int, default=100_000,
                        help="Prime cutoff for C2 Euler product  (default 100 000)")
    parser.add_argument("--out", default="outputs/plots/goldie_to_fix.png",
                        help="Output path  (default outputs/plots/goldie_to_fix.png)")
    args = parser.parse_args()

    nmax = args.nmax

    print(f"C2: twin prime constant, primes up to {args.c2_pmax:,} ...")
    c2 = twin_prime_constant(args.c2_pmax)
    print(f"    C2={c2:.10f}  2*C2={2*c2:.10f}")

    print(f"SPF sieve up to {nmax:,} ...")
    spf = _spf_sieve(nmax)

    print(f"S(N): singular series for all even N <= {nmax:,} ...")
    S = singular_series_all(nmax, c2, spf)

    print(f"G(N): Goldbach pair counts for all even N <= {nmax:,} ...")
    G = goldbach_counts(nmax)

    print(f"Phi: cumulative Euler totient up to {nmax:,} ...")
    phi_cum = cumulative_phi(nmax)

    # --- Data for the two panels ---
    even_ns = list(range(4, nmax + 1, 2))
    S_even = [S[n] for n in even_ns]
    ln_n = [math.log(n) for n in even_ns]
    R_over_N = [G[n] * ln_n[i] ** 2 / n for i, n in enumerate(even_ns)]

    pi2 = math.pi ** 2
    step = max(1, nmax // 2000)
    phi_xs = [x for x in range(100, nmax + 1, step) if phi_cum[x] > 0]
    log_phi_obs  = [math.log(phi_cum[x]) for x in phi_xs]
    log_phi_pred = [math.log(3.0 * x * x / pi2) for x in phi_xs]

    r_benford = pearson_r(log_phi_pred, log_phi_obs)
    r_linear  = pearson_r(S_even, R_over_N)

    print(f"Benford r (left panel)   = {r_benford:.5f}  [trivially 1]")
    print(f"Corrected r (right panel) = {r_linear:.5f}  [meaningful]")

    # --- Plot ---
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # LEFT: cumulative totient Benford collapse
    ax = axes[0]
    ax.scatter(log_phi_pred, log_phi_obs, s=1, alpha=0.4, color="steelblue",
               label=rf"totient $\Phi(x)$  r={r_benford:.5f}", rasterized=True)
    lo = min(min(log_phi_pred), min(log_phi_obs))
    hi = max(max(log_phi_pred), max(log_phi_obs))
    ax.plot([lo, hi], [lo, hi], "k--", linewidth=1.0, label="y = x")
    ax.set_xlabel("log predicted main term")
    ax.set_ylabel("log observed")
    ax.set_title("Too-perfect collapse: positive-mean trend wins  (Benford 'first-wins')")
    ax.legend(fontsize=8)

    # RIGHT: detrended residual R(N)/N vs S(N)
    ax = axes[1]
    ax.scatter(S_even, R_over_N, s=1, alpha=0.2, color="crimson",
               label=r"$R(N)/N$  (plain-$N$ detrend)", rasterized=True)
    lo2 = min(min(S_even), min(R_over_N))
    hi2 = max(max(S_even), max(R_over_N))
    ax.plot([lo2, hi2], [lo2, hi2], "k--", linewidth=1.0,
            label=r"$=$ singular series $\mathfrak{S}(N)$")
    ax.set_xlabel(r"singular series $\mathfrak{S}(N)$  (Möbius-built)")
    ax.set_ylabel(r"$R(N)/N$  (residual after trend)")
    ax.set_title(
        r"Detrend exposes it: the residual IS $\mathfrak{S}$, the $\mu$/$\phi$ correction"
    )
    ax.legend(fontsize=8)

    plt.tight_layout()

    out_path = args.out
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"Saved -> {out_path}")
    plt.close()


if __name__ == "__main__":
    main()
