# Dictionary — Quartic Shadow Calculus
**Scope-locked terminology for the superellipse-observer / Collatz zero-divisor note.**
Rule zero: every term below carries a status tag. A term may not appear in a sentence whose claim strength exceeds its tag. No exceptions, including in abstracts, titles, and AI-generated prose.

Status tags:
- **[EXACT]** — proved in the note or standard literature; may appear in theorem statements.
- **[DEF]** — a well-posed definition; may be used freely, but properties of the object are not thereby asserted.
- **[NUM]** — finite-resolution computed value; must be reported with method, grid/depth, and (once available) seed/variance. Never the subject of "shows", "proves", "implies".
- **[COND]** — bookkeeping valid only under a stated hypothesis; the hypothesis must appear in the same sentence or be cited by label.
- **[CONJ]** — conjecture or question; verbs limited to "we ask", "we conjecture", "one may speculate".
- **[DEPR]** — mnemonic only; banned from definitions, theorem statements, tables, captions, and abstracts. Allowed once per section in a remark, with its formal replacement in parentheses.

---

## 1. Core geometric objects

| Term | Definition | Status |
|---|---|---|
| Ω_{n,R} | {x+iy : \|x\|ⁿ + \|y\|ⁿ < Rⁿ} | [DEF] |
| πₙ | 2∫₀¹(1−tⁿ)^{−1/n} dt = 2π / (n sin(π/n)) | [EXACT] |
| Dₙ | π/πₙ = n sin(π/n)/2. Strictly increasing on [2,∞); D₂=1, D₄=√2, D∞=π/2 | [EXACT] |
| Aₙ (area) | 4Γ(1+1/n)²/Γ(1+2/n), area of the Lⁿ unit ball. **Distinct from Dₙ; never call Dₙ an area ratio.** | [EXACT] |
| φₙ | Conformal map D → Ω_{n,1}, φₙ(0)=0, φₙ′(0)>0 | [DEF] |
| n_C (coordinate of a constant) | Unique n with 2^{Dₙ} = C, for C ∈ (2, 2^{π/2}). **Exists for every such C by bijectivity; therefore carries no information about C. Any sentence assigning significance to a particular n_C value is banned.** | [EXACT but vacuous] |

## 2. Value-distribution objects

| Term | Definition | Status |
|---|---|---|
| mₙ(R,f) | ∫_{∂Ω_{n,R}} log⁺\|f\| dω_{n,R}(·;0) = (1/2π)∫ log⁺\|f(Rφₙ(e^{iθ}))\| dθ | [DEF]; pullback identity [EXACT] |
| Nₙ(R,a;f) | Σ_{f(z_k)=a} G_{n,R}(z_k,0), Green-function-weighted counting | [DEF] |
| Tₙ(R,f) | mₙ(R,f) + Nₙ(R,∞;f) | [DEF] |
| ρₙ(R;f) | mₙ(R,f)/m₂(R,f). **Always written with the R argument unless a limit has been proved to exist for that specific f.** | [DEF]; values [NUM] |

## 3. The word "deficiency" — disambiguation and usage rules

Three distinct objects currently share this word. Each gets its own symbol and its own permitted sentence forms.

### 3.1 δ(a,f) — classical Nevanlinna deficiency. [EXACT context]
Defined via circular exhaustion. The relation Σ_a δ(a,f) ≤ 2 is a theorem (Second Main Theorem). Sentences may use "theorem", "holds", "is known".

### 3.2 δₙ(a,f) — superellipse deficiency. [DEF only]
δₙ(a,f) = 1 − limsup_{R→∞} Nₙ(R,a;f)/Tₙ(R,f). This is a **definition, not a theory**:
- The First Main Theorem analogue (Jensen via Green function) transfers by conformal invariance. [EXACT]
- **No Second Main Theorem for δₙ is proved or cited.** The sentence "Σ_a δₙ(a,f) ≤ 2" may appear only prefixed by "if" or "assuming". Unconditional use is a scope violation.
- Permitted: "δₙ is defined by (9)"; "whether Σδₙ ≤ 2 holds is open (tier 2)".
- Banned: "the superellipse deficiency relation", "the deficiency bound becomes", any phrase implying an established δₙ-theory.

### 3.3 Δₙ(a,f) = Dₙ·δₙ(a,f) — rescaled bookkeeping quantity. [COND]
A constant multiple of 3.2. Carries no content beyond its hypothesis. Every occurrence must read: "**if** Σδₙ ≤ 2, then ΣΔₙ ≤ 2Dₙ". The ladder 2 → 2√2 → π is a restatement of D₂, D₄, D∞ and must be labelled as such.
- Banned: "shadow-renormalized defect budget" outside remarks; "budget" as a noun implying a proved resource bound.

### 3.4 "Collatz deficiency dissolution". [CONJ → demote to QUESTION]
Quantifies over an analytic interpolation F_C with δ₂(−1,F_C)=1 **which has not been constructed**; the sinc interpolation (25) was a negative control. Mandatory phrasing: "Question: if an interpolation F_C with δ₂(−1,F_C)=1 existed, would δₙ(−1,F_C) decrease in n?" The unconditional noun phrase "Collatz deficiency dissolution" is banned everywhere except §3 remarks, and always with the caveat "no such F_C is constructed".

## 4. Collatz objects

| Term | Definition | Status |
|---|---|---|
| T_D | Inverse tree of the Collatz map rooted at 1, depth D: children m → 2m always; m → (m−1)/3 iff m ≡ 4 (mod 6), child > 1, deduplicated. | [DEF] |
| **\|T_D\| values** | **ERRATUM FLAG: the literal definition gives \|T₁₅\| = 103. The reported 19,794 is incompatible (branching ≤ 2, odd branch density ≈ 1/3 ⇒ growth ≈ 4/3). Either the depth or the tree convention in the computation differs from Definition 4.2. Resolve before any table citing \|T_D\| is reused.** | [NUM, inconsistent] |
| G_D(z) | ∏_{m∈T_D} (z+m)/m, evaluated in log form (22) | [DEF] |
| F_{C,N} | Sinc interpolation of total stopping times, eq. (25). **Status: negative control. May not be cited as evidence of Collatz structure.** | [DEF]/[NUM] |
| Δρ₄(D,R) | ρ₄(R;G_D) − ρ₄(R;G_D^{ctrl}) | [DEF]; values [NUM] |
| "Phase 2B signal" | The observation Δρ₄ ∈ [+0.004, +0.018] at D=15(?), R ∈ {10,…,25}. **Tier 1: not-found/contingent.** Single seed, no variance, tree-definition discrepancy above, radial-density confound unexcluded. Permitted verbs: "observed", "reported". Banned verbs: "detects", "confirms", "shows that Collatz…". | [NUM] |

## 5. Benchmark errata (binding on all future drafts)

| Quantity | Doc value | Corrected | Note |
|---|---|---|---|
| A₂(e^{z⁴}) | 2/(3π) ≈ 0.2122 | **1/π ≈ 0.3183** | Circular mean of max(0,cos kθ) is 1/π for all k; frequency-independent. Hand-checkable. |
| A₄(e^{z²}) | 0.2533 | **≈ 0.3866** | Independent validated Dirichlet rerun (solver checked against three exact cases). |
| A₄(e^{z⁴}) | 0.0982 | **≈ 0.417** | Same rerun. |
| ρ₄(e^{z²}) | 0.796 | **≈ 1.21** | Direction flips: ρ₄ > 1, consistent with Ω₄,R ⊃ D_R and with the doc's own Collatz tables. |
| ρ₄(e^{z⁴}) | 0.463 | **≈ 1.31** | Observation 4.1 (anisotropic suppression) is withdrawn pending re-derivation. |

Consistency rule: any future ρ₄ < 1 result for a growing entire function must be explicitly justified against the domain-inclusion heuristic before publication.

## 6. Deprecated mnemonics → formal replacements

| Banned/deprecated phrase | Replacement | Tag |
|---|---|---|
| shadow / shadow calculus | harmonic-measure observation under superellipse exhaustion | [DEPR] |
| quartic lift factor | the identity D₄ = √2 | [DEPR] |
| constant corridor | the interval (2, 2^{π/2}) = image of 2^{Dₙ} | [DEPR] |
| Euler half-shadow anchor | Θ_e := 2^{e/2} (write with explicit braces; "2^e/2" is ambiguous) | [DEPR] |
| anchor / marker (for constants) | "the value 2^{Dₙ} at n = …" | [DEPR] |
| Khinchin coordinate classification | delete, or state as: "n_{K₀} ≈ 4.15 by bijectivity; no arithmetic content" | [DEPR, vacuous] |
| zeta-prime exponential scale / superellipse lift of Z(p) | "substitution π = Dₙπₙ; a rewriting" | [DEPR, vacuous] |
| shadow-renormalized defect | Δₙ(a,f) = Dₙδₙ(a,f), conditional bookkeeping | [DEPR] |
| Collatz shadow dissolution | the question in §3.4 above, with non-existence caveat | [DEPR] |
| budget ladder 2 → 2√2 → π | restatement of 2D₂, 2D₄, 2D∞ | [DEPR] |

## 7. Negative-answer tiers (binding convention)

1. **Tier 1 — not-found / contingent:** absent or unconfirmed in the computations run so far. (Current home of: Phase 2B signal validation; sinc-interpolation Collatz structure.)
2. **Tier 2 — open / not-known:** no proof either way. (Current home of: Σδₙ ≤ 2 for superellipse exhaustions; existence of F_C with δ₂(−1,F_C)=1.)
3. **Tier 3 — impossible / provably cannot exist:** ruled out by proof. (Currently empty for this note.)

Never collapse tiers to a flat "no". Never promote Tier 1 observations to claims by adjective ("robust", "stable") without multi-seed statistics.
