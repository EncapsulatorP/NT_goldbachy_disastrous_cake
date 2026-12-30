# Scope: Goldbach–Twin Prime Asymptotic Symmetry and τ-Weighted Splitting Maps

---

## 1. The Asymptotic Scope

For even $N\ge 4$, let $G(N)$ count **ordered** prime pairs with $p+q=N$,
counting $p=q$ once. Let $\pi_2(x)$ count primes $p\le x$ with $p+2$ prime.
The Hardy–Littlewood predictions for these counts share a constant.

**Hardy–Littlewood asymptotic for Goldbach:**

$$G(N) \;\sim\; 2 C_2 \frac{N}{(\ln N)^2} \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2}$$

**Hardy–Littlewood asymptotic for twin primes:**

$$\pi_2(x) \;\sim\; 2 C_2 \frac{x}{(\ln x)^2}$$

The **twin prime constant** $C_2$ is the same object in both:

$$C_2 = \prod_{p > 2} \left(1 - \frac{1}{(p-1)^2}\right) \approx 0.6601618\ldots$$

The **Goldbach singular series** absorbs the local deviation:

$$\mathfrak{S}(N) = 2 C_2 \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2}$$

Removing the odd-divisor multipliers from the predicted Goldbach main term
leaves $2C_2 N/(\ln N)^2$, the twin-prime prediction at $x=N$.

---

## 2. Structural Symmetry (Sum vs. Difference)

Both problems are affine 2-tuple prime searches:

| Problem | Relation | Constraint |
|---------|----------|------------|
| Goldbach (sum) | $p_2 = N - p_1$ | $p_1, p_2$ prime, $N$ fixed even |
| Twin primes (difference) | $p_2 = p_1 + 2$ | $p_1, p_2$ prime, $p_1\le x$ |

For primes $q\nmid N$ both problems have the same normalized local factor.

$$\rho_{\text{Goldbach}}(q) = \rho_{\text{twin}}(q) = 1 - \frac{1}{(q-1)^2}, \quad q \nmid N$$

At $q=2$ both factors equal $2$. At each odd $q\mid N$ the Goldbach
factor is larger by a multiplier $(q-1)/(q-2)$.

---

## 3. The Shared Constant and Exact Counts

The common factor describes the predicted main terms. The actual counts can
differ even when the twin count stays fixed. For instance, $\pi_2(5)=\pi_2(6)=2$,
while $G(10)=3$ and $G(12)=2$. Section 5 uses the same pairs with signed weights.

---

## 4. Scope I — Functions and Expansions

### 4.1 Circle Method Decomposition

The Hardy–Littlewood circle method writes:

$$G(N) = \int_0^1 S(\alpha)^2 e^{-2\pi i N \alpha} \, d\alpha, \qquad
S(\alpha) = \sum_{p \leq N} e^{2\pi i p \alpha}$$

The integral is split into:

$$G(N) = \underbrace{\int_{\mathfrak{M}} S(\alpha)^2 e^{-2\pi i N\alpha}\,d\alpha}_{\text{major arcs}} \;+\; \underbrace{\int_{\mathfrak{m}} S(\alpha)^2 e^{-2\pi i N\alpha}\,d\alpha}_{\text{minor arcs}}$$

The **major arcs** $\mathfrak{M}$ near rationals with small denominators
lead to the predicted main term in §4.3. Modulo $p$, the first summand
must avoid $0$ and $N$ for both summands to be units. These residues
coincide exactly when $p\mid N$. Dividing the allowed fraction by
$(1-1/p)^2$ gives

$$\mathfrak{S}(N) = \prod_{p} \beta_p(N), \qquad
\beta_p(N) = \begin{cases}
\dfrac{p}{p-1} & p \mid N \\[6pt]
\dfrac{p(p-2)}{(p-1)^2} & p \nmid N
\end{cases}$$

In particular $\beta_2(N)=2$. The **minor arcs** $\mathfrak{m}$ form the
complement. The exact split gives no pointwise error estimate on its own.

### 4.2 Dirichlet Series Expansion

For $\Re(s)>2$, absolute convergence allows us to group ordered prime pairs by sum.

$$\mathcal{G}(s)=\sum_{\substack{N\ge 4\\2\mid N}}G(N)N^{-s}
=\sum_{\substack{p,q\ \mathrm{prime}\\2\mid(p+q)}}(p+q)^{-s}.$$

Squaring $\sum_p p^{-s}$ groups pairs by their product $pq$. The additive
convolution here comes from squaring the Fourier sum in §4.1. Neither
operation gives an Euler product for the fixed gap $q-p=2$.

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
| `scripts/little_brun.py` | Ordered counts and the Fourier identity in §4.1 |
| `modules/modular_forms/05_ramanujan_tau.py` | Computes $\tau(n)$ needed for $G_\tau$ and $\Pi_\tau$ |
| `modules/modular_forms/03_modular_discriminant.py` | $\Delta(\tau) = \sum \tau(n) q^n$ — the generating form |
| `modules/arithmetic_functions/07_euler_product.py` | Computes a truncated product for $\zeta(s)$. The local factors for $L(s,\Delta)$ are given in §5.2 |
| `modules/modular_forms/04_niebur_1975_formula.py` | Computes a truncated series for coefficients of $j$. Use the $\Delta$ recurrence for the weights in §5 |
| `modules/arithmetic_functions/09_prime_power_padic.py` | The test $v_p(N)>0$ selects the divisor case of $\beta_p(N)$ |
| `modules/counting/10_coprime_pairs.py` | Counts coprime pairs. The residue count in §4.1 gives $\beta_p(N)$ directly |
| `modules/diophantine/12_lychrel_diophantine.py` | Generates trajectories for the exploratory comparison in §7 |

---

## 7. Open Computational Directions

1. **Check the signed sums** for even $4\le N\le 10^4$ using
   `tau_values_up_to` and the prime sieve. Include the diagonal once and
   reproduce the two examples in §5.1.

2. **Check the identity in §5.3** at several cutoffs. Accumulate $A_X$ and
   $B_X$ in exact integers, compare their sums of squares and check
   $B_X(2)=\Pi_\tau(X-2)$ for $X\ge4$.

3. **Plot the signed average** $G_\tau(N)/(N^{11}G(N))$ where $G(N)>0$.
   Check the bounds in §5.2 and report any targets with no pairs separately.

4. **Extend to $\tau^k$-weights** for positive integers $k$. Compare odd and
   even powers on the same pairs. For a first comparison with symmetric
   powers, the normalized symmetric-square trace at $p$ is $\lambda(p)^2-1$.

5. **Lychrel–Goldbach bridge** — test whether trajectory lengths in base $p$
   correlate with the local multiplier $(p-1)/(p-2)$ for odd primes $p$.
   Treat this as an exploratory question and account for the dependence on $p$.
