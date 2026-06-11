"""
little_brun.py — Goldbach partitions via Fourier orthogonality on the unit circle.

The prime exponential sum

    S(α) = Σ_{p≤N} e^{2πipα}

encodes every prime ≤ N as a pure frequency on [0,1).  Squaring gives all pairwise sums:

    S(α)² = Σ_{p,q≤N} e^{2πi(p+q)α}

The Fourier orthogonality relation

    ∫₀¹ e^{2πi(n−m)x} dx = δ_{n,m}  =  { 1  if n=m,  0  if n≠m }

selects exactly the p+q=N pairs when we integrate against e^{−2πiNα}:

    G(N) = ∫₀¹ S(α)² e^{−2πiNα} dα  =  Σ_{p+q=N} 1   [ordered prime pairs]

Every off-target pair (p+q ≠ N) contributes e^{2πi(p+q−N)α}, which integrates to zero
by orthogonality — perfect Fourier cancellation.  Only Goldbach partitions survive.

Three implementations:
  quadrature  M-point Riemann sum on the unit circle  (pure Python, exact for M > N)
  fft         FFT convolution for all N at once, O(N log N)  [numpy required]
  cancel      Mode-by-mode decomposition showing which pairs cancel and which survive

Usage:
  python scripts/little_brun.py                          # all demos, N=100, nmax=500
  python scripts/little_brun.py --N 50 --cancel --plot
  python scripts/little_brun.py --nmax 2000 --fft
  python scripts/little_brun.py --ortho
  python scripts/little_brun.py --N 200 --quadrature --M 500
"""

from __future__ import annotations

import argparse
import cmath
import math
import sys

# Ensure Unicode math symbols display correctly on Windows consoles.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

try:
    import numpy as np
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False

try:
    import matplotlib.pyplot as plt
    HAS_PLOT = True
except ImportError:
    HAS_PLOT = False

TAU = 2 * math.pi


# ---------------------------------------------------------------------------
# Primes
# ---------------------------------------------------------------------------

def sieve(n: int) -> list[int]:
    """Primes ≤ n via Sieve of Eratosthenes."""
    if n < 2:
        return []
    a = bytearray([1]) * (n + 1)
    a[0] = a[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if a[i]:
            a[i * i :: i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i, v in enumerate(a) if v]


def goldbach_brute_ord(N: int, pset: set[int]) -> int:
    """Ordered pairs (p, q) with p + q = N, both prime."""
    return sum(1 for p in pset if p < N and (N - p) in pset)


def goldbach_all_brute_ord(nmax: int, primes: list[int]) -> list[int]:
    """g_ord[N] for N=0..nmax via double loop over primes."""
    g = [0] * (nmax + 1)
    for p in primes:
        if p > nmax:
            break
        for q in primes:
            s = p + q
            if s > nmax:
                break
            g[s] += 1
    return g


# ---------------------------------------------------------------------------
# Orthogonality table
# ---------------------------------------------------------------------------

def _ortho(diff: int, M: int) -> complex:
    """
    (1/M) Σ_{k=0}^{M-1} e^{2πi·diff·k/M}  —  numerical approximation of
    ∫₀¹ e^{2πi·diff·x} dx.  Exact for integer diff when diff % M == 0 (=1)
    or diff % M ≠ 0 (=0 up to floating-point noise).
    """
    total = sum(cmath.exp(1j * TAU * diff * k / M) for k in range(M))
    return total / M


def demo_ortho(M: int = 300) -> None:
    """Print a table verifying ∫₀¹ e^{2πi(n−m)x} dx = δ_{n,m}."""
    print(f"\n=== Fourier Orthogonality:  ∫₀¹ e^{{2πi(n−m)x}} dx  (M={M} quadrature points) ===")
    print()
    print(f"  {'n':>5}  {'m':>5}  {'n−m':>6}  {'Re(∫)':>14}  {'Im(∫)':>14}  result")
    print("  " + "─" * 67)
    pairs = [
        (3, 3), (5, 3), (7, 11), (2, 2),
        (11, 2), (13, 7), (17, 17), (19, 5),
        (41, 41), (100, 1),
    ]
    for n, m in pairs:
        v = _ortho(n - m, M)
        tag = "δ = 1" if n == m else "δ = 0  ← cancels"
        print(f"  {n:>5}  {m:>5}  {n-m:>6}  {v.real:>14.8f}  {v.imag:>14.8f}  {tag}")


# ---------------------------------------------------------------------------
# Prime exponential sum  S(α) = Σ e^{2πipα}
# ---------------------------------------------------------------------------

def S_alpha(alpha: float, primes: list[int]) -> complex:
    return sum(cmath.exp(1j * TAU * p * alpha) for p in primes)


# ---------------------------------------------------------------------------
# Quadrature:  G(N) = (1/M) Σ S(k/M)² e^{-2πiNk/M}
# ---------------------------------------------------------------------------

def goldbach_quadrature(N: int, primes: list[int], M: int) -> complex:
    """
    Direct M-point Riemann sum of the circle integral.
    Exact (integer result up to rounding) when M ≥ 2*max_prime ≥ N+1.
    Runtime: O(M · |primes|).
    """
    total = 0j
    for k in range(M):
        alpha = k / M
        Sk = S_alpha(alpha, primes)
        total += Sk * Sk * cmath.exp(-1j * TAU * N * k / M)
    return total / M


def demo_quadrature(N: int, primes: list[int], M: int) -> None:
    pset = set(primes)
    G_brute = goldbach_brute_ord(N, pset)
    result = goldbach_quadrature(N, primes, M)
    G_est = round(result.real)

    print(f"\n=== Quadrature:  G_ord({N}) via M={M}-point circle integral ===")
    print()
    print(f"  G_ord(N) = (1/M) Σ_{{k=0}}^{{M-1}} S(k/M)² · e^{{-2πiN·k/M}}")
    print()
    print(f"  Circle integral:  Re = {result.real:>10.5f}   Im = {result.imag:>10.2e}")
    print(f"  Rounded to int:   {G_est}")
    print(f"  Brute force:      {G_brute}")
    print(f"  Exact match:      {'YES' if G_est == G_brute else 'NO — increase M'}")

    pairs = [(p, N - p) for p in primes if p <= N // 2 and (N - p) in pset]
    print(f"\n  Goldbach representations of {N}  (unordered {{p, q}}, p ≤ q):")
    if pairs:
        for p, q in pairs:
            print(f"    {p} + {q} = {N}")
    else:
        print(f"    (none — {N} has no Goldbach partition)")
    print(f"\n  Ordered count G_ord({N}) = {G_brute}  "
          f"= {len(pairs)} unordered pair(s) × 2"
          + (f" − 1  (p=q={N//2} counted once)" if N // 2 in pset else ""))


# ---------------------------------------------------------------------------
# FFT sweep:  all G_ord(N) at once via IFFT(FFT(f)²)
# ---------------------------------------------------------------------------

def goldbach_fft_ord(nmax: int, primes: list[int]) -> list[int]:
    """
    G_ord[N] for N = 0..nmax via FFT convolution of the prime indicator vector.

    Let f[p] = 1 for prime p ≤ nmax, else 0.
    The linear convolution (f ★ f)[N] = Σ_{p+q=N} 1 = G_ord(N).

    Pad to length 2*(nmax+1) to avoid circular aliasing (sums can reach 2*nmax).
    """
    M = 2 * (nmax + 1)
    f = np.zeros(M, dtype=np.float64)
    for p in primes:
        if p <= nmax:
            f[p] = 1.0
    F = np.fft.rfft(f)
    g = np.fft.irfft(F * F, n=M)
    return [int(round(g[N])) for N in range(nmax + 1)]


def demo_fft(nmax: int, primes: list[int]) -> None:
    if not HAS_NUMPY:
        print("\n[fft] numpy not available — install numpy to use the FFT path")
        return

    print(f"\n=== FFT Sweep:  G_ord(N) for all even N ≤ {nmax} ===")
    print()
    print("  f[p] = 1 for prime p,  g = IFFT(FFT(f)²)  →  g[N] = G_ord(N)")
    print()

    g_fft = goldbach_fft_ord(nmax, primes)
    g_brute = goldbach_all_brute_ord(nmax, primes)

    # Show first block of even N
    show_up_to = min(nmax, 60)
    print(f"  {'N':>6}  {'G_ord(FFT)':>12}  {'G_ord(brute)':>14}  {'ok':>4}")
    print("  " + "─" * 42)
    for N in range(4, show_up_to + 1, 2):
        gf = g_fft[N]
        gb = g_brute[N]
        mark = "✓" if gf == gb else "✗"
        print(f"  {N:>6}  {gf:>12}  {gb:>14}  {mark}")

    # Full verification
    mismatches = [(N, g_fft[N], g_brute[N])
                  for N in range(4, nmax + 1, 2)
                  if g_fft[N] != g_brute[N]]
    total = (nmax - 4) // 2 + 1
    print(f"\n  Full verification ({total} even N in [4, {nmax}]):")
    print(f"  Mismatches: {len(mismatches)}  ({'PASS ✓' if not mismatches else 'FAIL ✗'})")
    if mismatches:
        for N, gf, gb in mismatches[:10]:
            print(f"    N={N}: FFT={gf}, brute={gb}")


# ---------------------------------------------------------------------------
# Cancellation demonstration
# ---------------------------------------------------------------------------

def demo_cancel(N: int, primes: list[int], M: int = 500, plot: bool = False) -> None:
    """
    Show that Re[S(α)²e^{−2πiNα}] oscillates wildly but averages exactly to G_ord(N).

    The integrand decomposes as  Σ_s c_s · e^{2πisα}  where
      c_s = #{ordered prime pairs (p,q) : p+q = N+s}.
    Orthogonality kills every s ≠ 0; only c_0 = G_ord(N) survives the integral.
    """
    pset = set(primes)
    G_true = goldbach_brute_ord(N, pset)

    alphas = [k / M for k in range(M)]
    re_vals: list[float] = []
    im_vals: list[float] = []
    partial: list[float] = []
    acc = 0.0

    for alpha in alphas:
        Sk = S_alpha(alpha, primes)
        z = Sk * Sk * cmath.exp(-1j * TAU * N * alpha)
        re_vals.append(z.real)
        im_vals.append(z.imag)
        acc += z.real / M
        partial.append(acc)

    est = sum(re_vals) / M
    est_im = sum(im_vals) / M

    print(f"\n=== Cancellation Demo:  N = {N},  M = {M} circle points ===")
    print()
    print(f"  G_ord({N}) exact      = {G_true}")
    print(f"  Circle integral Re   = {est:.6f}   (error {abs(est - G_true):.2e})")
    print(f"  Circle integral Im   = {est_im:.2e}   (→ 0 by conjugate symmetry)")
    print()
    print(f"  Re[S(α)²e^{{-2πiNα}}] oscillates over [{min(re_vals):.2f},  {max(re_vals):.2f}]")
    print(f"  yet its average converges to exactly G_ord({N}) = {G_true}.")

    # Fourier mode decomposition: c_s = G_ord(N+s)
    print()
    print(f"  Fourier mode decomposition of integrand:")
    print(f"  S(α)²e^{{-2πiNα}} = Σ_s  c_s · e^{{2πisα}}")
    print(f"  c_s = #{{'(p,q) prime ordered : p+q = N+s'}}   (= G_ord(N+s))")
    print()
    print(f"  Orthogonality: ∫₀¹ e^{{2πisα}} dα = 1 if s=0, else 0")
    print(f"  ⟹ only the s=0 mode survives; all others cancel.")
    print()
    print(f"  {'s':>5}  {'N+s':>7}  {'c_s = G_ord(N+s)':>20}  {'∫e^{{2πisα}}dα':>18}  fate")
    print("  " + "─" * 70)

    for s in range(-8, 9):
        target = N + s
        if target < 2:
            continue
        # Only even targets can have ordered prime pairs (except involving 2)
        p_target = sieve(target)
        pset_t = set(p_target)
        cs = goldbach_brute_ord(target, pset_t)
        integral = "1" if s == 0 else "0"
        fate = "SURVIVES  →  G_ord(N)" if s == 0 else "cancels"
        print(f"  {s:>5}  {target:>7}  {cs:>20}  {integral:>18}  {fate}")

    if plot:
        if not HAS_PLOT:
            print("\n  (--plot requires matplotlib)")
            return

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
        fig.suptitle(
            rf"Fourier Orthogonality — Goldbach circle integral, $N={N}$"
            "\n"
            rf"$G_{{\mathrm{{ord}}}}({N}) = {G_true}$  "
            rf"(ordered prime pairs summing to ${N}$)",
            fontsize=12,
        )

        ax1.plot(alphas, re_vals, lw=0.7, color="steelblue",
                 label=r"$\mathrm{Re}\!\left[S(\alpha)^2 e^{-2\pi i N\alpha}\right]$")
        ax1.axhline(G_true, lw=2.0, ls="--", color="crimson",
                    label=rf"$G_{{\mathrm{{ord}}}}({N}) = {G_true}$")
        ax1.fill_between(alphas, G_true, re_vals, alpha=0.12, color="steelblue")
        ax1.set_xlabel(r"$\alpha \in [0,\,1)$")
        ax1.set_ylabel("Integrand (real part)")
        ax1.set_title(
            f"Integrand oscillates over [{min(re_vals):.1f}, {max(re_vals):.1f}]\n"
            r"Off-target modes $e^{2\pi i(p+q-N)\alpha}$ cancel by orthogonality"
        )
        ax1.legend(fontsize=9)

        ax2.plot(alphas, partial, lw=1.4, color="mediumseagreen",
                 label="Running average of Re[integrand]")
        ax2.axhline(G_true, lw=2.0, ls="--", color="crimson",
                    label=rf"$G_{{\mathrm{{ord}}}}({N}) = {G_true}$ (exact)")
        ax2.set_xlabel(r"$\alpha$ (fraction of circle sampled)")
        ax2.set_ylabel("Cumulative average")
        ax2.set_title(
            f"Running average converges to $G_{{{N}}}$\n"
            "as off-target oscillations accumulate to zero"
        )
        ax2.legend(fontsize=9)

        plt.tight_layout()
        plt.show()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Goldbach partitions via Fourier orthogonality on the unit circle",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python scripts/little_brun.py                        # all demos, N=100\n"
            "  python scripts/little_brun.py --N 50 --cancel --plot\n"
            "  python scripts/little_brun.py --nmax 2000 --fft\n"
            "  python scripts/little_brun.py --ortho\n"
        ),
    )
    parser.add_argument(
        "--N", type=int, default=100,
        help="Target even N for quadrature/cancellation (default 100)",
    )
    parser.add_argument(
        "--nmax", type=int, default=500,
        help="Upper bound for FFT sweep (default 500)",
    )
    parser.add_argument(
        "--M", type=int, default=0,
        help="Quadrature points for --quadrature/--cancel (default: max(N+1, 400))",
    )
    parser.add_argument(
        "--ortho", action="store_true",
        help="Show Fourier orthogonality table",
    )
    parser.add_argument(
        "--quadrature", action="store_true",
        help="Direct M-point circle integral for --N",
    )
    parser.add_argument(
        "--fft", action="store_true",
        help="FFT sweep for all even N ≤ nmax (requires numpy)",
    )
    parser.add_argument(
        "--cancel", action="store_true",
        help="Cancellation demo for --N",
    )
    parser.add_argument(
        "--plot", action="store_true",
        help="Show matplotlib plots (used by --cancel)",
    )
    args = parser.parse_args()

    run_all = not any([args.ortho, args.quadrature, args.fft, args.cancel])

    N = args.N
    if N % 2 != 0 or N < 4:
        parser.error("--N must be an even integer ≥ 4")

    nmax = args.nmax
    M = args.M if args.M > 0 else max(N + 1, 400)

    primes_N = sieve(N)
    primes_nmax = sieve(nmax)

    print(f"Primes up to N={N}: {len(primes_N)};  primes up to nmax={nmax}: {len(primes_nmax)}")
    print(f"Quadrature points M = {M}")

    if run_all or args.ortho:
        demo_ortho()

    if run_all or args.quadrature:
        demo_quadrature(N, primes_N, M)

    if run_all or args.cancel:
        demo_cancel(N, primes_N, M=M, plot=args.plot)

    if run_all or args.fft:
        demo_fft(nmax, primes_nmax)


if __name__ == "__main__":
    main()
