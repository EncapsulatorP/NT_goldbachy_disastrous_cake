# NT Scripts Base

A collection of standalone Python scripts for analytic and algebraic number theory.
Each module is self-contained, pure-stdlib, and CLI-driven with `argparse`.

---

## Conventions

- Python 3.10+, no external dependencies unless noted.
- All complex-valued functions accept `--re` / `--im` for `Re(τ)`, `Im(τ)`.
- Euler products and q-series use explicit truncation (`--terms`, `--pmax`, `--kmax`).
- Scripts that involve modular forms assume `Im(τ) > 0`.

---

## Module Reference

### 01 — Euler Gamma Function on R and C
**File:** `01_euler_gamma_complex_real.py`

Computes `Γ(x)` for real `x` via `math.gamma`, and `Γ(z)` for complex `z` via the
Weierstrass product `1/Γ(z) = z e^{γz} ∏(1 + z/n)e^{-z/n}`.

```
python 01_euler_gamma_complex_real.py --real 5.5
python 01_euler_gamma_complex_real.py --complex 0.5 1.25 --terms 80
```

---

### 02 — Dedekind Eta Function
**File:** `02_dedekind_eta.py`

`η(τ) = q^{1/24} ∏_{n≥1}(1 − q^n)`,  `q = e^{2πiτ}`,  `Im(τ) > 0`.

```
python 02_dedekind_eta.py --re 0.0 --im 1.0 --terms 100
```

---

### 03 — Modular Discriminant
**File:** `03_modular_discriminant.py`

`Δ(τ) = q ∏_{n≥1}(1 − q^n)^{24} = η(τ)^{24}`,  weight-12 cusp form.

```
python 03_modular_discriminant.py --re 0.0 --im 1.0 --terms 120
```

---

### 04 — Niebur (1975) Formula for j-Function Coefficients
**File:** `04_niebur_1975_formula.py`

Truncated Kloosterman–Bessel series for the Fourier coefficients `c(n)` of
`j(τ) = q^{-1} + 744 + Σ c(n)q^n`:

```
c(n) ≈ (2π/√n) Σ_{k=1}^{K} (A_k(n)/k) I₁(4π√n/k)
```

Uses extended Euclidean algorithm for modular inverses and a Bessel `I₁` series.

```
python 04_niebur_1975_formula.py --n 1 --kmax 30
```

---

### 05 — Ramanujan Tau Function
**File:** `05_ramanujan_tau.py`

`τ(n)` from the convolution recurrence derived from `q d/dq log Δ = E₂`:

```
(n−1) τ(n) = −24 Σ_{m=1}^{n-1} σ₁(m) τ(n−m),   τ(1) = 1
```

Prints the full table `τ(1) … τ(n)`.

```
python 05_ramanujan_tau.py --n 20
```

---

### 06 — Ricci-Flow / Ramanujan / Inverse-Tetration Toy Model
**File:** `06_ricci_flow_ramanujan_inverse_tetration.py`  
**Refactored:** `shapiro_ricci_gracefully_redone.py`

Numerical toy ODE `dR/dt ≈ −R² + α τ(n) slog(|R|) + β branch · slog(...)` with
optional Shapiro-like branching polynomial and p-adic preimage-tower forcing terms.
Optional matplotlib plot.

```
python 06_ricci_flow_ramanujan_inverse_tetration.py --mode hybrid --n 20 --p 3 --k 6 --depth 5 --plot
```

---

### 07 — Euler Product for ζ(s)
**File:** `07_euler_product.py`

`ζ(s) ≈ ∏_{p ≤ P} (1 − p^{−s})^{−1}`,  requires `Re(s) > 1`.
Uses a sieve of Eratosthenes up to `--pmax`.

```
python 07_euler_product.py --sre 2.0 --sim 0.0 --pmax 1000
```

---

### 08 — Jordan Totient Function
**File:** `08_jordan_totient.py`

`J_k(n) = n^k ∏_{p|n}(1 − p^{−k})`.  Reduces to Euler's φ at `k = 1`.

```
python 08_jordan_totient.py --n 60 --k 2
```

---

### 09 — Prime Power Decomposition and p-adic Valuation
**File:** `09_prime_power_padic.py`

Trial-division factorization `n = ∏ p^e` and `v_p(n)` (p-adic valuation).

```
python 09_prime_power_padic.py --n 7560 --p 3
```

---

### 10 — Coprime Pairs
**File:** `10_coprime_pairs.py`

Counts ordered pairs `(a,b) ∈ [1,n]²` with `gcd(a,b) = 1` via
`1 + 2 Σ_{k=2}^{n} φ(k)`.  Optional sample listing.

```
python 10_coprime_pairs.py --n 20 --sample 20
```

---

### 11 — Shapiro Branching and Lubin-Tate Preimage Tower
**File:** `11_shapiro_branching.py`

Two branching constructions compared side-by-side:

1. **Shapiro recursion** — Rudin-Shapiro-style polynomial pair with roots-of-unity phases:
   `P_{n+1} = P_n + ω_n z^{b^n} Q_n`,  `Q_{n+1} = P_n − ω_n z^{b^n} Q_n`
2. **Lubin-Tate tower** — finite-ring preimage tower under `[p](x) = x^p + px mod p^k`,
   approximating the p-adic formal group endomorphism.

Reports L1/L2/L∞ norms and branching growth rates; compare mode prints a bridge signal.

```
python 11_shapiro_branching.py --mode shapiro --depth 8 --base 2 --root-order 4
python 11_shapiro_branching.py --mode lt-tower --p 3 --k 5 --depth 4
python 11_shapiro_branching.py --mode compare --depth 8 --p 3 --k 5
```

---

### 12 — Lychrel Numbers from Primitive Root Anticomplements
**File:** `12_lychrel_diophantine.py`

Given a prime `p` and primitive root `g mod p`, constructs the **primitive antiprimitive
triple** `(g, p−g, g⁻¹ mod p)` — root, additive anticomplement, multiplicative inverse.
The triple is encoded as base-`p` multi-digit integers (concatenation of digits) and used
as seeds for the Lychrel iteration in base `p` (the Diophantine expansion base):

```
n  →  n + reverse_base_p(n)
```

Steps are annotated with p-adic valuation `v_p`, primality, and discrete log mod `p`.

```
python 12_lychrel_diophantine.py --p 7 --g 3 --verbose
python 12_lychrel_diophantine.py --p 97 --find-root --steps 2000
python 12_lychrel_diophantine.py --p 31 --find-root --extra 196 --verbose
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

See `scopes.md` for the research scope connecting these modules to the
Goldbach–twin prime asymptotic symmetry and τ-weighted splitting maps.
