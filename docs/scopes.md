# Scope: Goldbach–Twin Prime Asymptotic Symmetry and τ-Weighted Splitting Maps

---

## 1. The Asymptotic Scope

The Goldbach counting function $G(N)$ (number of representations of an even $N$ as $p_1 + p_2$)
and the twin prime counting function $\pi_2(x)$ are both instances of the
Hardy-Littlewood prime $k$-tuples conjecture.  Their predicted macroscopic scalings share
the same foundational constant.

**Hardy–Littlewood asymptotic for Goldbach:**

$$G(N) \;\sim\; 2 C_2 \frac{N}{(\ln N)^2} \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2}$$

**Hardy–Littlewood asymptotic for twin primes:**

$$\pi_2(x) \;\sim\; 2 C_2 \frac{x}{(\ln x)^2}$$

The **twin prime constant** $C_2$ is the same object in both:

$$C_2 = \prod_{p > 2} \left(1 - \frac{1}{(p-1)^2}\right) \approx 0.6601618\ldots$$

The **Goldbach singular series** absorbs the local deviation:

$$\mathfrak{S}(N) = 2 C_2 \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2}$$

so that $G(N) \sim \mathfrak{S}(N) \cdot N / (\ln N)^2$.  After stripping off the local
$N$-dependent factors the "base rate" is simply the twin prime rate scaled by $2$.

---

## 2. Structural Symmetry (Sum vs. Difference)

Both problems are affine 2-tuple prime searches:

| Problem | Relation | Constraint |
|---------|----------|------------|
| Goldbach (sum) | $p_2 = N - p_1$ | $p_1, p_2$ prime, $N$ fixed even |
| Twin primes (difference) | $p_2 = p_1 + 2$ | $p_1, p_2$ prime, unbounded |

In the circle method / sieve framework the probabilistic cost of avoiding composite residues
at each prime $q$ is:

$$\rho_{\text{Goldbach}}(q) = \rho_{\text{twin}}(q) = 1 - \frac{1}{(q-1)^2}, \quad q \nmid N$$

The only divergence is the **interference factor** at primes $q \mid N$, which contributes
the $\frac{q-1}{q-2}$ multiplier in $\mathfrak{S}(N)$.  Remove those factors and
$G(N)$ reduces exactly to the twin prime baseline.

---

## 3. Why an Exact Function Fails

The macroscopic scaling coincides but the microscopic placement cannot be reconstructed
from twin primes alone for two boundary reasons:

1. **Goldbach is finite:** the search lives in $[3, N/2]$.
2. **Twin primes are infinite:** no upper bound on pair sizes.

The probability densities agree; the indicator functions do not.  Any exact formula
would require solving the full distribution of primes in short intervals — which is
neither known nor expected to be expressible in closed form.

---

## 4. Scope I — Functions and Expansions

### 4.1 Circle Method Decomposition

The Hardy–Littlewood circle method writes:

$$G(N) = \int_0^1 S(\alpha)^2 e^{-2\pi i N \alpha} \, d\alpha, \qquad
S(\alpha) = \sum_{p \leq N} e^{2\pi i p \alpha}$$

The integral is split into:

$$G(N) = \underbrace{\int_{\mathfrak{M}} S(\alpha)^2 e^{-2\pi i N\alpha}\,d\alpha}_{\text{major arcs}} \;+\; \underbrace{\int_{\mathfrak{m}} S(\alpha)^2 e^{-2\pi i N\alpha}\,d\alpha}_{\text{minor arcs}}$$

**Major arcs** $\mathfrak{M}$ — centered on rationals $a/q$ with small $q$ — produce
$\mathfrak{S}(N) \cdot N / (\ln N)^2$.  The singular series emerges as the product over
primes of local densities:

$$\mathfrak{S}(N) = \prod_{p} \beta_p(N), \qquad
\beta_p(N) = \begin{cases}
\dfrac{p(p-1)}{(p-2)^2} \cdot \dfrac{p-1}{p-2} & p \mid N \\[6pt]
\dfrac{p(p-1)}{(p-2)^2} & p \nmid N, \; p > 2
\end{cases}$$

**Minor arcs** $\mathfrak{m}$ — everything else — contribute an error term $E(N)$
that is $O(N (\ln N)^{-A})$ conditionally on GRH.

### 4.2 Dirichlet Series Expansion

The generating Dirichlet series associated with $G(N)$ has formal Euler product:

$$\mathcal{G}(s) = \sum_{N \text{ even}} G(N) N^{-s}
\;\asymp\; \left(\sum_{p} p^{-s}\right)^2
\;\sim\; \left(-\frac{d}{ds} \ln \zeta(s) - 1\right)^2$$

The twin prime Dirichlet series satisfies the analogous factorization with the
shift operator $p \mapsto p+2$; the ratio of the two is controlled by $C_2$.

### 4.3 Scope of Asymptotic Validity

The asymptotic $G(N) \sim \mathfrak{S}(N) \cdot N / (\ln N)^2$ is:

- **Unconditionally** a lower bound for $N$ large enough (Vinogradov, Chen).
- **Conditionally** (GRH) an asymptotic equivalence with error $O(N^{1/2} \ln^C N)$.
- **Non-uniform** in $N$: when $N$ has many small prime factors, $\mathfrak{S}(N)$
  can be much larger than $2C_2$, amplifying $G(N)$ well above the twin prime baseline.

The precise scope boundary is therefore the size of the singular series relative to the
main term, i.e., the condition $\mathfrak{S}(N) \gg 1$.

---

## 5. Scope II — Splitting Maps for Goldbach-Twins via τ Functions

### 5.1 The τ-Weighted Goldbach Sum

Let $\tau(n)$ be the Ramanujan tau function (Fourier coefficients of $\Delta$,
computed in `modules/modular_forms/05_ramanujan_tau.py`).  Define the **τ-weighted Goldbach count**:

$$G_\tau(N) = \sum_{\substack{p + q = N \\ p,\, q \text{ prime}}} \tau(p)\, \tau(q)$$

This is the **splitting map**: it decomposes the Goldbach partition set $\{(p,q) : p+q=N\}$
into a scalar via the weight-12 cusp form eigenvalues.

**Interpretation.** The L-function of $\Delta$ factors as:

$$L(s, \Delta) = \prod_p \bigl(1 - \tau(p)p^{-s} + p^{11-2s}\bigr)^{-1}$$

The Ramanujan conjecture (proved by Deligne) gives $|\tau(p)| \leq 2p^{11/2}$, making
$\tau(p)/p^{11/2}$ a normalized eigenvalue in $[-2, 2]$ at each prime — exactly the
analogue of GRH for this L-function.

### 5.2 Expected Asymptotic for $G_\tau$

By the same circle method applied to the $\tau$-twisted exponential sum

$$S_\tau(\alpha) = \sum_{p \leq N} \tau(p)\, e^{2\pi i p \alpha}$$

the major arc analysis yields:

$$G_\tau(N) \;\sim\; \mathfrak{S}_\tau(N) \cdot \frac{N^{12}}{(\ln N)^2}$$

where $\mathfrak{S}_\tau$ is the **τ-twisted singular series** — the same local-factor
product structure as $\mathfrak{S}(N)$ but with each factor weighted by the Hecke eigenvalue:

$$\mathfrak{S}_\tau(N) = 2C_2^{(\tau)} \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2}$$

$$C_2^{(\tau)} = \prod_{p > 2} \left(1 - \frac{\tau(p)^2 - 2p^{11}}{(p^{11}-1)^2}\right)$$

The factor $N^{12}$ (not $N$) arises because $\tau(p) \sim p^{11/2}$ on average, so pairs
$(p,q)$ carry weight $\sim p^{11/2} \cdot q^{11/2} \sim (N/2)^{11} \sim N^{11}$ each,
and there are $\sim N/(\ln N)^2$ such pairs.

### 5.3 The Splitting Map Diagram

```
Goldbach partitions of N
   { (p, q) : p + q = N }
          |
          |  split by τ
          v
G_τ(N) = Σ τ(p)·τ(q)        ← τ-splitting map, weight-12
          |
          |  normalize by N^11
          v
g_τ(N) = G_τ(N) / N^11      ← dimensionless, comparable to C₂
          |
          |  N → ∞
          v
g_τ(N) → 2 C₂^(τ) · S(N)/ln(N)²   ← twisted twin prime density
```

The identity `g_τ(N) → 2C₂^(τ) × (singular factor)` is the τ-generalization of the
Goldbach–twin prime asymptotic symmetry: stripping off the $\tau$-normalization leaves
the same structural relationship as in the unweighted case.

### 5.4 Minor Arc Bound via Deligne

The error in $G_\tau(N)$ is controlled by:

$$E_\tau(N) = \int_{\mathfrak{m}} S_\tau(\alpha)^2 e^{-2\pi i N \alpha}\,d\alpha$$

The Weil-Riemann hypothesis for the associated L-function (Deligne's theorem, the same
bound $|\tau(p)| \leq 2p^{11/2}$) replaces the conditional GRH bound in the unweighted
case.  This is the one place where the $\tau$-weighted problem is **strictly better**
conditioned than the original Goldbach — the analogue of GRH is unconditional here.

### 5.5 Twin Prime Analogue: $\tau$-Weighted Twin Pairs

Define:

$$\Pi_\tau(x) = \sum_{\substack{p \leq x \\ p+2 \text{ prime}}} \tau(p)\, \tau(p+2)$$

Conditionally, $\Pi_\tau(x) \sim 2 C_2^{(\tau)} x^{12} / (\ln x)^2$, and the same
structural symmetry holds:

$$\frac{G_\tau(N)}{\Pi_\tau(N/2)} \;\longrightarrow\; \mathfrak{S}_\tau(N) \quad (N \to \infty, N \text{ even})$$

exactly mirroring the unweighted ratio $G(N)/\pi_2(N/2) \to \mathfrak{S}(N)$.

---

## 6. Connection to Existing Scripts

| Script | Role in this scope |
|--------|--------------------|
| `modules/modular_forms/05_ramanujan_tau.py` | Computes $\tau(n)$ needed for $G_\tau$ and $\Pi_\tau$ |
| `modules/modular_forms/03_modular_discriminant.py` | $\Delta(\tau) = \sum \tau(n) q^n$ — the generating form |
| `modules/arithmetic_functions/07_euler_product.py` | Euler product for $\zeta(s)$; replace with $L(s,\Delta)$ for the τ-version |
| `modules/modular_forms/04_niebur_1975_formula.py` | Kloosterman–Bessel method generalizes to $L(s,\Delta)$ coefficients |
| `modules/arithmetic_functions/09_prime_power_padic.py` | $v_p$ needed for the local factors in $\mathfrak{S}(N)$ and $\mathfrak{S}_\tau(N)$ |
| `modules/counting/10_coprime_pairs.py` | Euler φ sieve underlies the local density $\beta_p(N)$ computation |
| `modules/diophantine/12_lychrel_diophantine.py` | Primitive root anticomplement structure is the finite-field shadow of the local factor $\frac{p-1}{p-2}$ in $\mathfrak{S}(N)$ |

---

## 7. Open Computational Directions

1. **Implement $G_\tau(N)$ directly** — tabulate for even $N \leq 10^4$, plot
   $G_\tau(N)/N^{11}$ and verify convergence to $2C_2^{(\tau)} \mathfrak{S}_\tau(N)/(\ln N)^2$.

2. **Compute $C_2^{(\tau)}$ numerically** — truncated Euler product over primes $p \leq P$
   using `tau_values_up_to(P)` from `modules/modular_forms/05_ramanujan_tau.py`.

3. **Plot the splitting ratio** $G_\tau(N) / G(N)$ against $N^{11}$ to isolate the
   τ-eigenvalue contribution and compare to the Deligne bound.

4. **Extend to $\tau^k$-weights** — $\sum_{p+q=N} \tau(p)^k \tau(q)^k$ is the
   Goldbach analogue of the $k$-th moment of the Satake parameters; connects to
   symmetric power L-functions $\text{Sym}^k L(s, \Delta)$.

5. **Lychrel–Goldbach bridge** — since the local factor $\frac{p-1}{p-2}$ in $\mathfrak{S}(N)$
   equals the ratio of primitive root density corrections in `modules/diophantine/12_lychrel_diophantine.py`,
   one can study whether Lychrel trajectory lengths in base $p$ correlate with the
   magnitude of the local Goldbach amplification at that prime.
