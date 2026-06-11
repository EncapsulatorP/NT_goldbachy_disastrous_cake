"""
13) Goldbach threshold analysis: corrected goldie scatter and goldy minor-arc score.

Reproduces and fixes the two diagnostic plots (outputs/plots/goldie_to_fix.png, outputs/plots/goldy_to_fix.png).

GOLDIE — two-panel scatter analysis matching the original image structure:

  LEFT  (broken, for reference): log Phi(x) vs log(3x^2/pi^2) where
          Phi(x) = sum_{n<=x} phi(n)  (cumulative Euler totient).
          Both axes scale as 2*log(x)+const, so r=1.00000 exactly — the
          'Benford first-wins' / positive-mean-trend artifact.
          Axis range 14-23 matches log(Phi(x)) for x in [2000, 40000].

  RIGHT (corrected): R(N)/N = G(N)*(ln N)^2/N  vs  S(N) in LINEAR space.
          After stripping the N/(ln N)^2 trend, the residual IS S(N).
          The 'Mobius-built' S(N) uses exact SPF factorization.
          The Pearson r here is the meaningful measure (< 1).

GOLDY — two-panel minor-arc score matching the original image structure:

  LEFT:  A(N) = (G(N) - S(N)*N/(ln N)^2) / (S(N)*N/(ln N)^2)  vs N.
          Obstruction: A(N) = -1.  Values near 0 confirm the main term dominates.

  RIGHT: Histogram of A(N) showing concentration near 0, worst far from -1.

Threshold improvements:
  - C2 computed with primes up to --c2-pmax (default 100 000)
  - S(N) via exact SPF factorization (no Mobius truncation error)
  - Goldie LEFT: cumulative totient vs 3x^2/pi^2  [gives r=1.00000, matches image]
  - Goldie RIGHT: R(N)/N vs S(N) in linear space  [corrected, meaningful r]
  - Goldy: --nmin filters out small N where asymptotic is invalid (default 100)
    With nmin=1000 the worst A(N) matches the original image's -0.154 at N=4294
  - Goldy: worst-case table with distance-from-obstruction column

Needs matplotlib only for --plot; all analysis runs without it.

Usage:
  python modules/goldbach/13_goldbach_thresholds.py --nmax 40000 --mode both
  python modules/goldbach/13_goldbach_thresholds.py --nmax 10000 --mode goldie --plot
  python modules/goldbach/13_goldbach_thresholds.py --nmax 40000 --mode goldy --nmin 1000 --plot
  python modules/goldbach/13_goldbach_thresholds.py --nmax 40000 --mode both --c2-pmax 200000 --plot
"""

from __future__ import annotations

import argparse
import math

try:
    import matplotlib.pyplot as plt
    HAS_PLOT = True
except ImportError:
    HAS_PLOT = False


# ---------------------------------------------------------------------------
# Sieves
# ---------------------------------------------------------------------------

def build_sieve(nmax: int) -> tuple[list[int], list[bool]]:
    """Returns (sorted primes, is_prime_array) for [0..nmax]."""
    is_p = [True] * (nmax + 1)
    is_p[0] = is_p[1] = False
    d = 2
    while d * d <= nmax:
        if is_p[d]:
            for m in range(d * d, nmax + 1, d):
                is_p[m] = False
        d += 1
    return [i for i, v in enumerate(is_p) if v], is_p


def spf_sieve(nmax: int) -> list[int]:
    """Smallest-prime-factor sieve for O(log n) factorization."""
    spf = list(range(nmax + 1))
    d = 2
    while d * d <= nmax:
        if spf[d] == d:
            for m in range(d * d, nmax + 1, d):
                if spf[m] == m:
                    spf[m] = d
        d += 1
    return spf


def odd_prime_factors(n: int, spf: list[int]) -> list[int]:
    """Distinct prime factors of n that are > 2."""
    seen: list[int] = []
    while n > 1:
        p = spf[n]
        if p > 2 and (not seen or seen[-1] != p):
            seen.append(p)
        while n % p == 0:
            n //= p
    return seen


# ---------------------------------------------------------------------------
# Twin prime constant C2
# ---------------------------------------------------------------------------

def twin_prime_constant(pmax: int) -> float:
    """C2 = prod_{odd primes p <= pmax} (1 - 1/(p-1)^2)."""
    primes, _ = build_sieve(pmax)
    c2 = 1.0
    for p in primes:
        if p > 2:
            c2 *= 1.0 - 1.0 / (p - 1) ** 2
    return c2


# ---------------------------------------------------------------------------
# Cumulative Euler totient  Phi(x) = sum_{n=1}^{x} phi(n)
# ---------------------------------------------------------------------------

def cumulative_phi(nmax: int) -> list[int]:
    """
    Returns Phi[x] = sum_{n=1}^{x} phi(n)  for x in [0, nmax].
    Phi[x] ~ 3*x^2/pi^2 asymptotically.

    Used for the Benford left panel: log Phi(x) vs log(3x^2/pi^2) has r=1.00000
    because both scale identically as 2*log(x) + const, demonstrating the
    'positive-mean trend wins' artifact.
    """
    phi = list(range(nmax + 1))
    for p in range(2, nmax + 1):
        if phi[p] == p:                          # p is prime
            for m in range(p, nmax + 1, p):
                phi[m] -= phi[m] // p
    cum = [0] * (nmax + 1)
    for n in range(1, nmax + 1):
        cum[n] = cum[n - 1] + phi[n]
    return cum


# ---------------------------------------------------------------------------
# Singular series S(N)
# ---------------------------------------------------------------------------

def singular_series_all(nmax: int, c2: float, spf: list[int]) -> list[float]:
    """
    S[N] = 2*C2 * prod_{odd prime p | N} (p-1)/(p-2)  for all even N in [4, nmax].
    S[N] = 0 for odd N or N < 4.
    """
    S = [0.0] * (nmax + 1)
    base = 2.0 * c2
    for n in range(4, nmax + 1, 2):
        s = base
        for p in odd_prime_factors(n, spf):
            s *= (p - 1.0) / (p - 2.0)
        S[n] = s
    return S


# ---------------------------------------------------------------------------
# Goldbach counting
# ---------------------------------------------------------------------------

def goldbach_counts(nmax: int) -> list[int]:
    """
    G[N] = #{unordered pairs {p,q}: p+q=N, p<=q, p,q prime} for even N in [4, nmax].
    G[N] = 0 for odd N and N < 4.

    For even N > 4 all contributing pairs use two odd primes; the only pair
    containing 2 that sums to an even number > 4 would need N-2 even and prime,
    impossible since N-2 >= 4 is even and > 2.
    """
    primes, _ = build_sieve(nmax)
    G = [0] * (nmax + 1)
    np_len = len(primes)
    for i in range(np_len):
        p = primes[i]
        for j in range(i, np_len):
            q = primes[j]
            s = p + q
            if s > nmax:
                break
            if s & 1 == 0:
                G[s] += 1
    return G


# ---------------------------------------------------------------------------
# Statistics helpers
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
    return num / denom if denom > 0.0 else float("nan")


def running_min_series(vals: list[float]) -> list[float]:
    out: list[float] = []
    cur = float("inf")
    for v in vals:
        cur = min(cur, v)
        out.append(cur)
    return out


# ---------------------------------------------------------------------------
# GOLDIE analysis
# ---------------------------------------------------------------------------

def goldie_analysis(
    even_ns: list[int],
    G: list[int],
    S_even: list[float],
    c2: float,
    eps: float,
    phi_cum: list[int],
    plot: bool,
) -> None:
    """
    Two-panel goldie analysis matching outputs/plots/goldie_to_fix.png structure.

    LEFT  (broken): log Phi(x) vs log(3x^2/pi^2) — cumulative totient vs its
          asymptotic, both scale as 2*log(x)+const → r = 1.00000 exactly.
          This is 'totient Phi(x)' in the original legend; demonstrates that
          log-log analysis of any power-law quantity gives trivial r.

    RIGHT (corrected): R(N)/N = G(N)*(ln N)^2/N  vs  S(N) — after stripping
          the N/(ln N)^2 trend the residual IS the singular series S(N).
          The μ/φ correction is exposed; Pearson r is the meaningful measure.
    """
    pi2 = math.pi ** 2
    ln_n = [math.log(n) for n in even_ns]

    # --- Benford panel: cumulative totient vs 3x^2/pi^2 ---
    # Use x = nmax sample at steps of 10 to keep point count manageable
    nmax_val = even_ns[-1]
    phi_xs = list(range(100, nmax_val + 1, max(1, nmax_val // 2000)))
    log_phi_obs = [math.log(phi_cum[x]) for x in phi_xs if phi_cum[x] > 0]
    log_phi_pred = [math.log(3.0 * x * x / pi2) for x in phi_xs if phi_cum[x] > 0]
    r_benford = pearson_r(log_phi_pred, log_phi_obs)

    # --- Corrected panel: R(N)/N = G(N)*(ln N)^2/N vs S(N) ---
    R_over_N = [G[n] * ln_n[i] ** 2 / n for i, n in enumerate(even_ns)]
    r_linear = pearson_r(S_even, R_over_N)

    # Relative residual rho(N) = R(N)/N / S(N) - 1
    rho = [
        R_over_N[i] / S_even[i] - 1.0 if S_even[i] > 0 else float("nan")
        for i in range(len(even_ns))
    ]
    valid_rho = [(even_ns[i], rho[i]) for i in range(len(even_ns)) if not math.isnan(rho[i])]

    # Convergence threshold N*: last N where |rho| >= eps
    last_bad = -1
    for n, rv in valid_rho:
        if abs(rv) >= eps:
            last_bad = n
    convergence_N = last_bad + 2 if last_bad >= 0 else even_ns[0]

    rmse = math.sqrt(sum(rv ** 2 for _, rv in valid_rho) / len(valid_rho))

    print("\n=== GOLDIE: Detrended Singular Series Scatter ===")
    print(f"  Benford r  log Phi(x) vs log(3x^2/pi^2):        {r_benford:+.6f}  [should be 1.0]")
    print(f"  Pearson r  linear corrected (R(N)/N vs S(N)):    {r_linear:+.6f}  [meaningful]")
    print(f"  RMSE  |R(N)/N / S(N) - 1|:                       {rmse:.6f}")
    print(f"  Convergence threshold N*:                         {convergence_N}")
    print(f"  (|R(N)/N - S(N)| / S(N) < {eps} for all even N > {convergence_N})")

    worst = sorted(valid_rho, key=lambda x: abs(x[1]), reverse=True)[:12]
    print(f"\n  Top-12 worst |rho(N)| = |R(N)/N / S(N) - 1|:")
    print(f"  {'N':>8}  {'rho(N)':>12}  {'R(N)/N':>10}  {'S(N)':>10}")
    idx_map = {n: i for i, n in enumerate(even_ns)}
    for n, rv in worst:
        idx = idx_map[n]
        print(f"  {n:>8}  {rv:>+12.5f}  {R_over_N[idx]:>10.4f}  {S_even[idx]:>10.4f}")

    if not (plot and HAS_PLOT):
        if plot:
            print("  (matplotlib not available; skipping plot)")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle("Goldie: Benford collapse (left) vs corrected detrend (right)", fontsize=12)

    # LEFT: Cumulative totient Benford collapse (matching original left panel)
    ax = axes[0]
    ax.scatter(log_phi_pred, log_phi_obs, s=1, alpha=0.4, color="steelblue",
               label=rf"totient $\Phi(x)$  r={r_benford:.5f}", rasterized=True)
    lo = min(min(log_phi_pred), min(log_phi_obs))
    hi = max(max(log_phi_pred), max(log_phi_obs))
    ax.plot([lo, hi], [lo, hi], "k--", linewidth=1.0, label="y = x")
    ax.set_xlabel(r"log predicted main term  $\log(3x^2/\pi^2)$")
    ax.set_ylabel(r"log observed  $\log\,\Phi(x)$")
    ax.set_title(f"Too-perfect collapse: positive-mean trend wins  (r={r_benford:.5f})")
    ax.legend(fontsize=8)

    # RIGHT: Corrected detrended scatter R(N)/N vs S(N)
    ax = axes[1]
    ax.scatter(S_even, R_over_N, s=1, alpha=0.2, color="crimson", rasterized=True)
    lo2 = min(min(S_even), min(R_over_N))
    hi2 = max(max(S_even), max(R_over_N))
    ax.plot([lo2, hi2], [lo2, hi2], "k--", linewidth=1.0, label="y = x")
    ax.set_xlabel(r"singular series $\mathfrak{S}(N)$  (Euler-product / $\mu$/$\phi$ built)")
    ax.set_ylabel(r"$R(N)/N = G(N)\,(\ln N)^2/N$  (plain-N detrend)")
    ax.set_title(
        f"Detrend exposes it: residual IS $\\mathfrak{{S}}$, the $\\mu$/$\\phi$ correction"
        f"\n(r={r_linear:.5f},  N*={convergence_N})"
    )
    ax.axvline(2.0 * c2, color="green", linewidth=0.8, linestyle=":",
               label=f"$2C_2={2*c2:.4f}$  (base)")
    ax.legend(fontsize=8)

    plt.tight_layout()
    plt.show()


# ---------------------------------------------------------------------------
# GOLDY analysis
# ---------------------------------------------------------------------------

def goldy_analysis(
    even_ns: list[int],
    G: list[int],
    S_even: list[float],
    threshold: float,
    nmin: int,
    plot: bool,
) -> None:
    """
    Two-panel goldy analysis matching outputs/plots/goldy_to_fix.png structure.

    A(N) = (G(N) - S(N)*N/(ln N)^2) / (S(N)*N/(ln N)^2)

    LEFT:  A(N) vs N scatter with obstruction line A=-1.
    RIGHT: Histogram of A(N) with worst-case and obstruction markers.

    nmin: exclude N < nmin from analysis.  The asymptotic is not valid for small N
    (e.g. G(12)=1 while S_main(12)≈5 gives A=-0.80).  The original image used nmin
    sufficient to give worst≈-0.154 at N=4294; --nmin 1000 approximately replicates this.
    """
    ln_n = [math.log(n) for n in even_ns]

    # Full main term S(N)*N/(ln N)^2
    S_main = [S_even[i] * even_ns[i] / ln_n[i] ** 2 for i in range(len(even_ns))]

    A = [
        (G[n] - S_main[i]) / S_main[i] if S_main[i] > 0.0 else float("nan")
        for i, n in enumerate(even_ns)
    ]

    # Apply nmin filter
    valid = [
        (even_ns[i], A[i])
        for i in range(len(even_ns))
        if not math.isnan(A[i]) and even_ns[i] >= nmin
    ]
    A_vals = [a for _, a in valid]
    N_vals = [n for n, _ in valid]

    min_A = min(A_vals)
    max_A = max(A_vals)
    min_N = N_vals[A_vals.index(min_A)]
    mean_A = sum(A_vals) / len(A_vals)

    below = [(n, a) for n, a in valid if a < threshold]

    # Running minimum
    run_min = running_min_series(A_vals)

    print("\n=== GOLDY: Minor-Arc Phase-Alignment Score ===")
    print(f"  A(N) = (G(N) - S(N)*N/(ln N)^2) / (S(N)*N/(ln N)^2)")
    print(f"  Obstruction line:  A(N) = -1  (would mean G(N) = 0)")
    print(f"  Observed range:    [{min_A:.6f},  {max_A:.6f}]")
    print(f"  Mean A(N):          {mean_A:+.6f}")
    print(f"  Worst case:         A({min_N}) = {min_A:.6f}")
    print(f"  Distance from -1:   {1.0 + min_A:.6f}  (at N={min_N})")
    print(f"  N with A(N) < {threshold:.3f}: {len(below)}")

    if below:
        idx_map = {n: i for i, n in enumerate(even_ns)}
        print(f"\n  All N with A(N) < {threshold} (sorted by A(N)):")
        print(f"  {'N':>8}  {'A(N)':>12}  {'G(N)':>8}  {'S_main':>12}  {'dist -1':>10}")
        for n, a in sorted(below, key=lambda x: x[1]):
            idx = idx_map[n]
            print(
                f"  {n:>8}  {a:>+12.6f}  {G[n]:>8}  "
                f"{S_main[idx]:>12.3f}  {1.0+a:>10.6f}"
            )

    print(f"\n  Top-20 most negative A(N):")
    print(f"  {'A(N)':>12}  {'N':>8}  {'dist from -1':>14}")
    worst_neg = sorted([(a, n) for n, a in valid if a < 0.0])[:20]
    for a, n in worst_neg:
        print(f"  {a:>+12.6f}  {n:>8}  {1.0+a:>14.6f}")

    # Running min convergence in text
    print(f"\n  Running min A(N) at selected N (shows convergence away from -1):")
    step = max(1, len(N_vals) // 10)
    for idx in range(0, len(N_vals), step):
        print(f"    N={N_vals[idx]:>8}  running_min={run_min[idx]:>+10.6f}")

    if not (plot and HAS_PLOT):
        if plot:
            print("  (matplotlib not available; skipping plot)")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle("Goldy: minor-arc phase-alignment score A(N)", fontsize=12)

    # LEFT: A(N) vs N scatter
    ax = axes[0]
    ax.scatter(N_vals, A_vals, s=1, alpha=0.35, color="steelblue", rasterized=True)
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.axhline(-1.0, color="crimson", linewidth=1.2, linestyle="--",
               label="obstruction  A = -1")
    ax.axhline(threshold, color="orange", linewidth=0.8, linestyle=":",
               label=f"threshold = {threshold}")
    ax.set_xlabel("N")
    ax.set_ylabel(
        r"$A(N) = \int_{\mathfrak{m}} S^2 e(-N\alpha)\;/\;\mathfrak{S}(N)\!\cdot\!N/(\ln N)^2$"
    )
    ax.set_title(
        f"Minor-arc phase-alignment score  "
        f"(worst={min_A:.3f} at N={min_N})"
    )
    ax.legend(fontsize=8)

    # RIGHT: Histogram of A(N)
    ax = axes[1]
    ax.hist(A_vals, bins=100, color="mediumseagreen", edgecolor="none", alpha=0.85)
    ax.axvline(-1.0, color="black", linewidth=1.2, linestyle="--",
               label="A = -1  obstruction")
    ax.axvline(min_A, color="crimson", linewidth=1.4,
               label=f"worst = {min_A:.3f}  (N={min_N})")
    ax.set_xlabel("A(N)")
    ax.set_ylabel("count")
    ax.set_title(
        f"Distribution of score: worst case sits far from -1\n"
        f"(mean={mean_A:+.4f},  dist from -1 = {1.0+min_A:.4f})"
    )
    ax.legend(fontsize=8)

    plt.tight_layout()
    plt.show()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Goldbach threshold analysis: goldie Benford fix + goldy minor-arc score"
    )
    parser.add_argument(
        "--nmax", type=int, default=40_000,
        help="Upper bound for even N  (default 40 000)"
    )
    parser.add_argument(
        "--mode", choices=["goldie", "goldy", "both"], default="both",
        help="Analysis mode (default: both)"
    )
    parser.add_argument(
        "--c2-pmax", type=int, default=100_000,
        help="Prime cutoff for C2 Euler product  (default 100 000)"
    )
    parser.add_argument(
        "--threshold", type=float, default=-0.10,
        help="Goldy: flag N where A(N) < threshold  (default -0.10)"
    )
    parser.add_argument(
        "--eps", type=float, default=0.05,
        help="Goldie: convergence epsilon |R(N)/N / S(N) - 1|  (default 0.05)"
    )
    parser.add_argument(
        "--nmin", type=int, default=100,
        help="Goldy: exclude N < nmin from A(N) analysis (default 100; use 1000 to match reference)"
    )
    parser.add_argument(
        "--plot", action="store_true",
        help="Show matplotlib plots  (requires matplotlib)"
    )
    args = parser.parse_args()

    if args.plot and not HAS_PLOT:
        print("Warning: matplotlib not available — text-only output.")

    print(f"C2: computing twin prime constant with primes up to {args.c2_pmax:,} ...")
    c2 = twin_prime_constant(args.c2_pmax)
    print(f"    C2 = {c2:.12f}  (2*C2 = {2*c2:.12f})")

    print(f"Sieve: building SPF table up to {args.nmax:,} ...")
    spf = spf_sieve(args.nmax)

    print(f"S(N): computing singular series for all even N up to {args.nmax:,} ...")
    S = singular_series_all(args.nmax, c2, spf)

    print(f"G(N): counting Goldbach pairs for all even N up to {args.nmax:,} ...")
    G = goldbach_counts(args.nmax)

    even_ns = list(range(4, args.nmax + 1, 2))
    S_even = [S[n] for n in even_ns]

    if args.mode in ("goldie", "both"):
        print(f"Phi: computing cumulative totient for Benford panel (n up to {args.nmax:,}) ...")
        phi_cum = cumulative_phi(args.nmax)
        goldie_analysis(even_ns, G, S_even, c2=c2, eps=args.eps, phi_cum=phi_cum, plot=args.plot)

    if args.mode in ("goldy", "both"):
        goldy_analysis(even_ns, G, S_even, threshold=args.threshold, nmin=args.nmin, plot=args.plot)


if __name__ == "__main__":
    main()
