# NT Scripts Base

A collection of organized Python modules and exploratory scripts for analytic and algebraic number theory.
The reusable theory modules now live under `modules/`, standalone tools under `scripts/`, documentation under `docs/`, and generated artifacts under `outputs/`.

---

## Conventions

- Python 3.10+, no external dependencies unless noted.
- `mpmath` is required for the Riemann zeta zero tooling under `modules/riemann_zeta/` and `scripts/riemann_zeta_zeros.py`.
- All complex-valued functions accept `--re` / `--im` for `Re(τ)`, `Im(τ)`.
- Euler products and q-series use explicit truncation (`--terms`, `--pmax`, `--kmax`).
- Scripts that involve modular forms assume `Im(τ) > 0`.

## Repo Layout

- `modules/` — topic-grouped number-theory modules
- `scripts/` — standalone exploratory CLI tools
- `integrations/` — integration entrypoints and adapters
- `outputs/` — generated plots and other output artifacts
- `docs/` — non-root documentation and notes

---

## Module Reference

### 01 — Euler Gamma Function on R and C
**File:** `modules/special_functions/01_euler_gamma_complex_real.py`

Computes `Γ(x)` for real `x` via `math.gamma`, and `Γ(z)` for complex `z` via the
Weierstrass product `1/Γ(z) = z e^{γz} ∏(1 + z/n)e^{-z/n}`.

```bash
python modules/special_functions/01_euler_gamma_complex_real.py --real 5.5
python modules/special_functions/01_euler_gamma_complex_real.py --complex 0.5 1.25 --terms 80
```

---

### 02 — Dedekind Eta Function
**File:** `modules/modular_forms/02_dedekind_eta.py`

`η(τ) = q^{1/24} ∏_{n≥1}(1 − q^n)`,  `q = e^{2πiτ}`,  `Im(τ) > 0`.

```bash
python modules/modular_forms/02_dedekind_eta.py --re 0.0 --im 1.0 --terms 100
```

---

### 03 — Modular Discriminant
**File:** `modules/modular_forms/03_modular_discriminant.py`

`Δ(τ) = q ∏_{n≥1}(1 − q^n)^{24} = η(τ)^{24}`,  weight-12 cusp form.

```bash
python modules/modular_forms/03_modular_discriminant.py --re 0.0 --im 1.0 --terms 120
```

---

### 04 — Niebur (1975) Formula for j-Function Coefficients
**File:** `modules/modular_forms/04_niebur_1975_formula.py`

Truncated Kloosterman–Bessel series for the Fourier coefficients `c(n)` of
`j(τ) = q^{-1} + 744 + Σ c(n)q^n`:

```
c(n) ≈ (2π/√n) Σ_{k=1}^{K} (A_k(n)/k) I₁(4π√n/k)
```

Uses extended Euclidean algorithm for modular inverses and a Bessel `I₁` series.

```bash
python modules/modular_forms/04_niebur_1975_formula.py --n 1 --kmax 30
```

---

### 05 — Ramanujan Tau Function
**File:** `modules/modular_forms/05_ramanujan_tau.py`

`τ(n)` from the convolution recurrence derived from `q d/dq log Δ = E₂`:

```
(n−1) τ(n) = −24 Σ_{m=1}^{n-1} σ₁(m) τ(n−m),   τ(1) = 1
```

Exports JSON under `outputs/ramanujan_tau/`. By default the payload includes the full table
`τ(1) … τ(n)`; use `--value-only` to export just `τ(n)`.

```bash
python -m modules.modular_forms.05_ramanujan_tau --n 20 --stdout
python -m modules.modular_forms.05_ramanujan_tau --n 100000 --value-only
```

---

### 06 — Ricci-Flow / Ramanujan / Inverse-Tetration Toy Model
**File:** `modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py`  
**Refactored:** `modules/dynamical_models/13_shapiro_ricci_gracefully_redone.py`

Numerical toy ODE `dR/dt ≈ −R² + α τ(n) slog(|R|) + β branch · slog(...)` with
optional Shapiro-like branching polynomial and p-adic preimage-tower forcing terms.
Optional matplotlib plot.

```bash
python modules/dynamical_models/06_ricci_flow_ramanujan_inverse_tetration.py --mode hybrid --n 20 --p 3 --k 6 --depth 5 --plot
```

---

### 07 — Euler Product for ζ(s)
**File:** `modules/arithmetic_functions/07_euler_product.py`

`ζ(s) ≈ ∏_{p ≤ P} (1 − p^{−s})^{−1}`,  requires `Re(s) > 1`.
Uses a sieve of Eratosthenes up to `--pmax`.

```bash
python modules/arithmetic_functions/07_euler_product.py --sre 2.0 --sim 0.0 --pmax 1000
```

---

### Riemann Zeta Zeros
**Files:** `modules/riemann_zeta/`, `scripts/riemann_zeta_zeros.py`

Reusable helpers for Hardy's `Z(t)`, Siegel's `θ(t)`, Gram points, interval scans on
the critical line, `n`th-zero queries, and a small trivial-zero checker. The scan path
uses Hardy-`Z` sign changes with recursive subdivision and verifies counts against
`mpmath.nzeros`.

```bash
python scripts/riemann_zeta_zeros.py nth --start 1 --count 3 --stdout
python scripts/riemann_zeta_zeros.py scan --tmax 30 --stdout
python scripts/riemann_zeta_zeros.py trivial --count 6 --stdout
```

---

### 08 — Jordan Totient Function
**File:** `modules/arithmetic_functions/08_jordan_totient.py`

`J_k(n) = n^k ∏_{p|n}(1 − p^{−k})`.  Reduces to Euler's φ at `k = 1`.

```bash
python modules/arithmetic_functions/08_jordan_totient.py --n 60 --k 2
```

---

### 09 — Prime Power Decomposition and p-adic Valuation
**File:** `modules/arithmetic_functions/09_prime_power_padic.py`

Trial-division factorization `n = ∏ p^e` and `v_p(n)` (p-adic valuation).

```bash
python modules/arithmetic_functions/09_prime_power_padic.py --n 7560 --p 3
```

---

### 10 — Coprime Pairs
**File:** `modules/counting/10_coprime_pairs.py`

Counts ordered pairs `(a,b) ∈ [1,n]²` with `gcd(a,b) = 1` via
`1 + 2 Σ_{k=2}^{n} φ(k)`.  Optional sample listing.

```bash
python modules/counting/10_coprime_pairs.py --n 20 --sample 20
```

---

### 11 — Shapiro Branching and Lubin-Tate Preimage Tower
**File:** `modules/dynamical_models/11_shapiro_branching.py`

Two branching constructions compared side-by-side:

1. **Shapiro recursion** — Rudin-Shapiro-style polynomial pair with roots-of-unity phases:
   `P_{n+1} = P_n + ω_n z^{b^n} Q_n`,  `Q_{n+1} = P_n − ω_n z^{b^n} Q_n`
2. **Lubin-Tate tower** — finite-ring preimage tower under `[p](x) = x^p + px mod p^k`,
   approximating the p-adic formal group endomorphism.

Reports L1/L2/L∞ norms and branching growth rates; compare mode prints a bridge signal.

```bash
python modules/dynamical_models/11_shapiro_branching.py --mode shapiro --depth 8 --base 2 --root-order 4
python modules/dynamical_models/11_shapiro_branching.py --mode lt-tower --p 3 --k 5 --depth 4
python modules/dynamical_models/11_shapiro_branching.py --mode compare --depth 8 --p 3 --k 5
```

---

### 12 — Lychrel Numbers from Primitive Root Anticomplements
**File:** `modules/diophantine/12_lychrel_diophantine.py`

Given a prime `p` and primitive root `g mod p`, constructs the **primitive antiprimitive
triple** `(g, p−g, g⁻¹ mod p)` — root, additive anticomplement, multiplicative inverse.
The triple is encoded as base-`p` multi-digit integers (concatenation of digits) and used
as seeds for the Lychrel iteration in base `p` (the Diophantine expansion base):

```
n  →  n + reverse_base_p(n)
```

Steps are annotated with p-adic valuation `v_p`, primality, and discrete log mod `p`.

```bash
python modules/diophantine/12_lychrel_diophantine.py --p 7 --g 3 --verbose
python modules/diophantine/12_lychrel_diophantine.py --p 97 --find-root --steps 2000
python modules/diophantine/12_lychrel_diophantine.py --p 31 --find-root --extra 196 --verbose
```

---

## Topic Index

| Module | Theme |
|--------|-------|
| 01 | Special functions — Γ |
| 02–03 | Modular forms — η, Δ |
| 04–05 | Modular forms — j-function, τ(n) |
| 06, 11, `shapiro_ricci_gracefully_redone` | Branching / dynamical models |
| 07–09 | Arithmetic functions — ζ, J_k, v_p |
| 10 | Counting / sieve |
| 12 | Diophantine / Lychrel in base p |

## Standalone Scripts

- `scripts/little_brun.py` — Fourier-orthogonality Goldbach demonstrations; related plot artifacts live under `outputs/plots/`
- `scripts/p_iq.py` — q+i·p prime-shadow observer with optional JSON/CSV export
- `scripts/riemann_zeta_zeros.py` — Hardy-`Z` interval scans, `n`th-zero queries, and trivial-zero checks

See `docs/scopes.md` for the research scope connecting these modules to the
Goldbach–twin prime asymptotic symmetry and τ-weighted splitting maps.
