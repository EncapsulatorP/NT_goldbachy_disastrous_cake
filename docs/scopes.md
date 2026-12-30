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

Write $M(N)=\mathfrak{S}(N)N/(\log N)^2$ for the predicted number of **ordered**
pairs of primes with sum $N$.

**Almost all even targets.** For every fixed $\varepsilon>0$, the number of even
$4\le N\le X$ with $\lvert G(N)/M(N)-1\rvert>\varepsilon$ is $o(X)$ as
$X\to\infty$. This unconditional result allows an exceptional set.

**Individual targets.** The prediction $G(N)\sim M(N)$ as $N$ runs through
*all* even integers remains conjectural. Vinogradov represents sufficiently
large odd integers by three primes. Chen represents sufficiently large even
integers as $p+m$, where $p$ is prime and $m$ is prime or a product of two
primes. Neither theorem gives $G(N)>0$ for every large even $N$.

Each odd prime divisor $p$ of $N$ contributes a multiplier $(p-1)/(p-2)>1$.
Hence $\mathfrak{S}(N)\ge 2C_2$ for **every** even $N$. Positivity of the
singular series cannot exclude exceptions. Estimates for primes in arithmetic
progressions under GRH do not by themselves justify a pointwise square-root
error for this binary sum.

See [Pintz, *Landau’s problems on primes*](https://doi.org/10.5802/jtnb.676),
§2 after (2.6) for the almost-all asymptotic, §9 for Chen and §12 for Vinogradov.

---

## 5. Scope II — Splitting Maps for Goldbach-Twins via τ Functions

### 5.1 The τ-Weighted Goldbach Sum

Let $\tau(n)$ denote the $n$th Fourier coefficient of the weight-12 cusp
form $\Delta$. The splitting map assigns each ordered pair of primes $(p,q)$ the weight
$\tau(p)\tau(q)$ and sums the weights at a given target.

$$G_\tau(N)=\sum_{p+q=N}\tau(p)\tau(q)$$

Throughout this section $p,q$ are prime. The sum is signed. For example, the
three pairs at $N=10$ give $2\tau(3)\tau(7)+\tau(5)^2=14\,889\,924$.
At $N=12$ the two pairs give $2\tau(5)\tau(7)=-161\,747\,040$.

### 5.2 What Deligne’s bound gives

For $\Re(s)>13/2$ the Euler product in the classical normalization is

$$L(s,\Delta)=\prod_p(1-\tau(p)p^{-s}+p^{11-2s})^{-1}.$$

Deligne’s theorem gives $\lvert\lambda(p)\rvert\le 2$ for
$\lambda(p)=\tau(p)/p^{11/2}$. It controls the local factors. It gives
neither the location of the global nontrivial zeros nor cancellation
between different prime pairs.

Since $pq\le N^2/4$ when $p+q=N$, the triangle inequality gives

$$\lvert G_\tau(N)\rvert\le 4\sum_{p+q=N}(pq)^{11/2}
\le \frac{N^{11}}{512}G(N).$$

Thus $G_\tau(N)/N^{11}$ still depends on the number of pairs. For $G(N)>0$
the signed average $G_\tau(N)/(N^{11}G(N))$ lies in $[-1/512,1/512]$.

### 5.3 An exact sum–difference identity

Fix a common cutoff $X\ge 2$. Write $e(t)=\exp(2\pi i t)$ and
$S_{\tau,X}(\alpha)=\sum_{p\le X}\tau(p)e(p\alpha)$. Group the same
ordered pairs by sum and by difference.

$$A_X(n)=\sum_{\substack{p,q\le X\\p+q=n}}\tau(p)\tau(q),
\qquad B_X(h)=\sum_{\substack{p,q\le X\\q-p=h}}\tau(p)\tau(q).$$

These are the Fourier coefficients of $S_{\tau,X}^2$ and
$\lvert S_{\tau,X}\rvert^2$, respectively. In particular, $A_X(N)=G_\tau(N)$
for $N\le X$. Parseval gives the exact identity

$$\sum_{n\in\mathbb Z}\lvert A_X(n)\rvert^2
=\int_0^1\lvert S_{\tau,X}(\alpha)\rvert^4\,d\alpha
=\sum_{h\in\mathbb Z}\lvert B_X(h)\rvert^2.$$

Both sums are finite. The left includes sums above $X$ and the right includes
zero and both signs of each gap. Equality of the totals does not pair a
particular $N$ with gap $2$.

### 5.4 Cancellation on average

[Fouvry and Ganguly, Theorem 1.1, (4) and (6)](https://arxiv.org/pdf/1301.5507)
applies to $\Delta$ (see §§2.2–2.4 for the normalization and Deligne’s bound).
For every fixed $a>0$ it gives, uniformly in $\alpha$,

$$\left|\sum_{p\le X}\lambda(p)e(p\alpha)\right|
\ll_a \frac{X}{(\log X)^a}.$$

Partial summation with $t^{11/2}$ gives
$\lVert S_{\tau,X}\rVert_\infty\ll_a X^{13/2}/(\log X)^a$.
By Parseval and Deligne,
$\int_0^1\lvert S_{\tau,X}(\alpha)\rvert^2\,d\alpha=\sum_{p\le X}\tau(p)^2\le 4X^{12}$.
Combining these estimates yields

$$\sum_{\substack{4\le N\le X\\2\mid N}}\lvert G_\tau(N)\rvert^2
\le \lVert S_{\tau,X}\rVert_\infty^2\int_0^1\lvert S_{\tau,X}(\alpha)\rvert^2\,d\alpha
\ll_a \frac{X^{25}}{(\log X)^{2a}}.$$

If $\lvert G_\tau(N)\rvert$ were at least a fixed positive multiple of
$N^{12}/(\log N)^2$ for every sufficiently large even $N$, the terms in
$[X/2,X]$ alone would contribute $\gg X^{25}/(\log X)^4$. Taking $a>2$
rules this out. The estimate still allows individual large values.

### 5.5 Twin pairs at a fixed gap

Count each twin pair by its smaller prime $p\le x$. For $x\ge 2$,

$$\Pi_\tau(x)=\sum_{\substack{p\le x\\p+2\ \mathrm{prime}}}\tau(p)\tau(p+2)
=B_{x+2}(2),\qquad
\lvert\Pi_\tau(x)\rvert\le 4[x(x+2)]^{11/2}\pi_2(x).$$

The bound follows term by term from Deligne. A fixed-gap asymptotic or a
ratio law for the signed sums would require additional information on
pair correlations. A weighted ratio also requires a nonzero denominator.

For comparison, **assuming both unweighted predictions in §1** gives
$G(N)/\pi_2(N/2)\sim\mathfrak{S}(N)/C_2$ since $\log(N/2)\sim\log N$.
The right-hand side varies with $N$.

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
