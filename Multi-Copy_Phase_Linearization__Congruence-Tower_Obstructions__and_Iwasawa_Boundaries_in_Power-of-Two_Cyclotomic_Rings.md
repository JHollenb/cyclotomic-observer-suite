---
title: "Multi-Copy Phase Linearization, Congruence-Tower Obstructions, and Iwasawa Boundaries in Power-of-Two Cyclotomic Rings"
author: "Jacob Hollenbeck"
type: research-paper
status: complete
date: 2026-11-30
tags: [cyclotomic-rings, quantum-information, iwasawa-theory, post-quantum-cryptography, observer-geometry, congruence-towers, lattice-cryptography]
---

# Multi-Copy Phase Linearization, Congruence-Tower Obstructions, and Iwasawa Boundaries in Power-of-Two Cyclotomic Rings

**Jacob Hollenbeck**  
*November 30, 2026*

## Abstract

Power-of-two cyclotomic rings $R_k = \mathbb{Z}[\zeta_{2^k}]$ and their finite quotients $R_q = \mathbb{Z}_q[X]/(X^n+1)$ ($n = 2^k$) underpin standardized post-quantum lattice cryptography, including ML-KEM, ML-DSA, and Falcon. We analyze these rings through an observer-geometry framework: identifying which algebraic symmetries collapse single-copy quantum or modular readouts, and characterizing the exact companion measurements and arithmetic obstructions that govern recovery.

First, we prove that for quadratic-phase clock ensembles over $R_q$, single-copy optimal discrimination collapses exponentially as $2^{-m}$ across $m$ Chinese Remainder Theorem (CRT) slots, whereas the native fourth root of unity $\zeta_4 = X^{n/2}$ constructs an invertible two-copy linearization $(u,v) \mapsto (u+\zeta_4 v, u-\zeta_4 v)$ that lifts optimal recovery above $0.992$ on Falcon-512 and above $0.99999$ on ML-KEM and ML-DSA. Lifting this construction to rank-$r$ modular Gram phase states $|\Psi_Q\rangle$ turns a flat single-copy QFT readout into an exact linear graph state $|a\rangle|Qa\rangle$ (verified to residual $4.30 \times 10^{-16}$ on a $43{,}046{,}721$-coordinate state), with exact conjugate-pair extension to Hermitian $Q = Q^\dagger$. Two negative controls establish the exact phase-vs-amplitude boundary: a real-amplitude Regev Gaussian state retains $2.958$ bits of conditional entropy, and an odd-modulus ($q=5$) tagged real-Gaussian toy modeling the real amplitudes and orthogonal tags of Anthropic Paper 1 Definition 3.4 retains $4.383$ bits (versus $1.82 \times 10^{-30}$ bits for the phase control). Second, we establish a rank-parity split in the dyadic congruence tower $\mathrm{SL}_r(\mathbb{Z}/2^e\mathbb{Z})$: rank $2$ exhibits center expansion to $C_2 \times C_2$ ($e \ge 3$) and a hidden central half-turn $(1+2^{e-1})I$, whereas rank $3$ has trivial central/projective scalar fiber at every depth (while admitting noncentral orthogonal Gram-preserving multipliers); over the ramified ring $R_k$, uniform additive lifting begins at $m_0(k) = 2^{k-1}+1$. We further verify the adjoint $2$-group $\Gamma$ of Paper 1 §2, recovering all $4$ involutions of Example 2.7 and all $8$ in a rank-$3$ control with zero residual. Third, we prove that single-offset displaced relative-norm reads down $K_k/K_{k-1}$ vanish on the $\tau_k$-odd fiber, while a two-offset quadrature pair $(h, Xh)$ recovers signed scalars and invertible Gram matrices exactly; we extend this directly to the maximal real subfield tower $\mathcal{O}_N = \mathbb{Z}[\zeta_{4N} + \zeta_{4N}^{-1}]$ ($N=2,4,8$) used in Paper 1 Part 3, verifying the orthogonal normalized trace basis, prime $\mathfrak{p} = (2-\theta_1)$ above $2$, and zero-residual quadrature recovery via $(h, \theta_1 h)$ across all $68$ cases despite the absence of $\zeta_4$. Fourth, we compute exact Stickelberger class-relation lattice indices $[\mathbb{Z}[G]^- : \mathcal{S}^-] = h^-(m)$ ($1,1,1,17$ at $m=8,16,32,64$ vs.\ $1,1,3,37$ at $m=7,11,23,37$), certify non-Galois NTRU Prime trinomials $X^p - X - 1$ ($\operatorname{Gal} \cong S_p$), and verify the non-semistable canonical-embedding counterexample $\mathbb{Z}[\sqrt{-5}]$. Fifth, we show that SWAP-test overlaps and Maslov-phase-free tick-register QPE peak differences recover prime ideal factors from split ideal quotients with flat single-copy marginals. Finally, we audit our nine-experiment suite directly against Anthropic's November 2026 four-paper lattice cryptography release.

---

## 1. Introduction

An observation is a map from a structured state space to a record. When an algebraic symmetry collapses distinct states into the same observation fiber, recovery depends on whether one refines the precision of the original map or introduces a companion read that breaks the fiber symmetry. Power-of-two cyclotomic rings $R_k = \mathbb{Z}[\zeta_{2^k}]$ sit at a unique intersection of such symmetries: they form a pure tower of quadratic extensions with trivial $2$-primary Iwasawa invariants ($\lambda_2 = \mu_2 = 0$), contain a native fourth root of unity $\zeta_4 = X^{n/2}$ at every level $k \ge 2$, and admit totally ramified dyadic congruence towers controlled by $\varpi_k = 1 - \zeta_{2^k}$.

This paper develops exact readout theorems and algebraic obstruction laws across nine self-contained computational experiments over power-of-two cyclotomic rings and their maximal real subfields, benchmarked on the parameter rings of ML-KEM, ML-DSA, and Falcon-512 and contrasted against four control families: the unramified odd-prime control $p = 109$ (with conductor $108$), irregular prime conductors $p \in \{37, 59, 67\}$ ($\lambda_p^- \ge 1$), non-Galois NTRU Prime rings $\mathbb{Z}[X]/(X^p - X - 1)$, and the non-semistable quadratic ring $\mathbb{Z}[\sqrt{-5}]$.

**Scope and non-claims.** We maintain a strict boundary between proved readout primitives and end-to-end cryptanalysis. This paper does *not* claim a practical break of ML-KEM, ML-DSA, Falcon, or RSA. Rather, it supplies exact quantum readout laws and an algebraic obstruction calculus that diagnose where cyclotomic quantum lattice algorithms gain leverage and where they hit structural walls.

---

## 2. Two-Copy Quadratic-Phase Linearization and Rank-$r$ Gram Graph States

### 2.1 Scalar Quadratic-Phase Clocks over $R_q$

Let $n = 2^k \ge 4$ and let $q$ be an odd prime. Consider $R_q = \mathbb{Z}_q[X]/(X^n+1) \cong \prod_{s=1}^m \mathbb{F}_Q$ where $Q = q^{n/m}$, with native fourth root of unity $\zeta_4 := X^{n/2} \in R_q$ ($\zeta_4^2 = -1$). For a fixed unit $\alpha \in R_q^\times$ and uniform tick $j \in R_q$, define on $\mathcal{H} = \ell^2(R_q)$:

$$
|\psi_j\rangle = \frac{1}{\sqrt{|R_q|}} \sum_{u \in R_q} \chi\bigl(j \cdot \alpha u^2\bigr)\, |u\rangle,
\qquad
\chi(x) := \exp\!\left(\frac{2\pi i}{q}\operatorname{Tr}_{R_q/\mathbb{Z}_q}(x)\right).
$$

For $c$ independent copies prepared at the same tick $j$, let $w_\ell^{(c)}$ be the fraction of $c$-tuples with $\sum_{t=1}^c \alpha u_t^2 = \ell$. By geometrically uniform Pretty Good Measurement (PGM) optimality [1], $P_c(R_q) = |R_q|^{-1}\bigl(\sum_{\ell} \sqrt{w_\ell^{(c)}}\bigr)^2$.

#### Theorem 2.1 (Two-Copy Quadratic-Phase Linearization)

For $R_q = \mathbb{Z}_q[X]/(X^n+1) \cong \prod_{s=1}^m \mathbb{F}_Q$ with odd prime $q$ and $n = 2^k \ge 4$, $P_c(R_q) = P_c(\mathbb{F}_Q)^m$, where:

1. **Single-copy exponential collapse:**
   $$
   P_1(\mathbb{F}_Q) = \frac{\bigl(1 + (Q-1)/\sqrt{2}\bigr)^2}{Q^2},
   \qquad
   P_1(R_q) = \bigl(1 + O(Q^{-1})\bigr)^m \, 2^{-m}.
   $$
2. **Constructive two-copy linearization and even-copy law:** The bijection $(u,v) \mapsto (a,b) = (u + \zeta_4 v,\, u - \zeta_4 v)$ has determinant $-2\zeta_4 \in R_q^\times$ and satisfies $u^2 + v^2 = ab$. For every even $c = 2r \ge 2$,
   $$
   P_{2r}(\mathbb{F}_Q) = \frac{\left(\sqrt{1 + (Q-1)Q^{-r}} + (Q-1)\sqrt{1 - Q^{-r}}\right)^2}{Q^2},
   $$
   with $P_2(\mathbb{F}_Q) = 1 - (3 - 2\sqrt{2})Q^{-1} + O(Q^{-2})$.

**Proof.** For odd $q$, the trace pairing splits orthogonally across the $m$ CRT slots $\mathbb{F}_Q$. On one slot, $u \mapsto u^2$ hits $0$ once and each of the $(Q-1)/2$ nonzero squares twice, yielding $P_1(\mathbb{F}_Q)$. For $c=2$, $(u,v) \mapsto (a,b)$ is invertible and sends $u^2+v^2$ to $ab$, which hits $0$ on $2Q-1$ pairs and every nonzero element on $Q-1$ pairs. Writing $w^{(2)} = \mu + Q^{-1}(\delta_0 - \mu)$ for uniform $\mu$ on $\mathbb{F}_Q$, idempotence of $\delta_0 - \mu$ under convolution gives $w^{(2r)} = \mu + Q^{-r}(\delta_0 - \mu)$ and $P_{2r}(\mathbb{F}_Q)$. $\square$

| Ring / Parameter Set | $(n, q)$ | CRT Slots $m$ | $P_1(R_q)$ | $P_2(R_q)$ | $P_4(R_q)$ |
| --- | --- | ---: | ---: | ---: | ---: |
| $\mathbb{F}_{109}$ (control) | $(1, 109)$ | $1$ | $0.5038073449$ | $0.9984301922$ | --- |
| Small split ring | $(4, 5)$ | $2$ | $0.2669848846$ | $0.9864852828$ | --- |
| Fully split ring | $(4, 17)$ | $4$ | $0.0757738887$ | $0.9609389242$ | $0.9998132519$ |
| ML-KEM | $(256, 3329)$ | $128$ | $2.9388 \times 10^{-39}$ | $0.9999980183$ | $1 - 2.35 \times 10^{-20}$ |
| ML-DSA | $(256, 8380417)$ | $256$ | $8.6364 \times 10^{-78}$ | $0.9999947589$ | $1 - 1.09 \times 10^{-19}$ |
| Falcon-512 | $(512, 12289)$ | $512$ | $7.7203 \times 10^{-155}$ | $0.9928773198$ | $1 - 6.90 \times 10^{-11}$ |

**Controls:** Over $\mathbb{F}_7$ ($-1$ nonsquare), $u^2+v^2$ remains surjective ($P_2 = 0.941519$) without linear factorization; over dyadic rings ($\mathbb{Z}_8[X]/(X^4+1)$), $-2\zeta_4$ is a zero-divisor with a $16$-element kernel, stalling two-copy recovery on $\mathbb{Z}_4[X]/(X^2+1)$ and $\mathbb{Z}_8[X]/(X^2+1)$ at $1/8$ and $0.107364$ under the native trace.

### 2.2 Lifting to Rank-$r$ Lattice Gram Phase States and Class-State Controls

To connect Theorem 2.1 directly to rank-$r$ module lattices and integral Gram matrices $Q = B^T B \in \operatorname{Sym}_r(R_q)$, consider the quadratic-form phase state on $\ell^2(R_q^r)$:

$$
|\Psi_Q\rangle = |R_q|^{-r/2} \sum_{u \in R_q^r} \chi(u^T Q u)\, |u\rangle.
$$

#### Theorem 2.2 (Two-Copy Linearization of Rank-$r$ Gram Phase States)

1. **Single-copy QFT flatness:** If $Q \in \mathrm{GL}_r(R_q)$ is symmetric, applying $\mathcal{F}_{R_q^r}^\dagger$ to a single copy $|\Psi_Q\rangle$ produces a flat uniform measurement distribution ($|R_q|^{-r}$ on every output $y$), leaking zero entries of $Q$.
2. **Symmetric two-copy graph collapse:** Applying $T_{\zeta_4}: |u\rangle|v\rangle \mapsto |u+\zeta_4 v\rangle|u-\zeta_4 v\rangle$ followed by $I \otimes \mathcal{F}_{R_q^r}^\dagger$ to $|\Psi_Q\rangle^{\otimes 2}$ cancels the cross term $\zeta_4(v^T Q u - u^T Q v) = 0$ and yields the exact linear graph state
   $$
   \bigl(I \otimes \mathcal{F}_{R_q^r}^\dagger\bigr)\, T_{\zeta_4}\, |\Psi_Q\rangle^{\otimes 2} = |R_q|^{-r/2} \sum_{a \in R_q^r} |a\rangle\, |Qa\rangle.
   $$
   Measuring $r$ linearly independent samples $(a_i, Qa_i)$ reconstructs $Q$ (or exposes $\ker Q$ directly when $Q$ is singular) with probability $1$.
3. **Hermitian conjugate-pair collapse:** For Hermitian $Q = Q^\dagger$ under $\sigma(X) = X^{-1}$, $\operatorname{Tr}(v^\dagger Q u - u^\dagger Q v) = 0$. Applying $T_1: (u,v) \mapsto (u+v, u-v)$ followed by $I \otimes \mathcal{F}_{\mathrm{Herm}}^\dagger$ to the conjugate pair $|\Psi_Q\rangle \otimes |\Psi_Q^*\rangle$ yields $|R_q|^{-r/2}\sum_a |a\rangle|Qa\rangle$.

**Verification and negative controls (`exp6`).** Both symmetric and Hermitian constructions recovered every tested modular Gram matrix and singular kernel exactly across all $7$ fixtures in $\mathbb{Z}_3[X]/(X^2+1)$, $\mathbb{Z}_5[i]$, and $\mathbb{Z}_3[X]/(X^4+1)$, with a maximum full-state graph residual of $4.30 \times 10^{-16}$ on a $43{,}046{,}721$-coordinate state. Three negative controls bound the mechanism sharply:
* Applying $T_{\zeta_4}$ to two *identical* copies of a non-symmetric Hermitian $Q$ fails to collapse to the target graph (distances $1.33333$ and $1.38564$).
* Applying $T_{\zeta_4}$ and $I \otimes \mathcal{F}^\dagger$ to a real-amplitude Regev-style Gaussian state on $\mathbb{Z}_5[i]$ retains **$2.958112$ bits** of conditional entropy (weighted mean max probability $0.368760$).
* An odd-modulus ($q=5$) real-Gaussian tagged toy models the real-amplitude and orthogonal-tag structure of Paper 1 Definition 3.4 [8]. The two copies retain separate squared-norm tags and a fixed auxiliary $T$. In this toy, the conditional entropy is **$4.383282$ bits**—with an exact support witness of $4$ nonzero amplitudes in a $25$-entry pre-Fourier row ruling out a single Fourier character—whereas the matched quadratic-phase control has **$1.82 \times 10^{-30}$ bits** of entropy (graph mass residual $4.44 \times 10^{-16}$). Paper 1 uses a $2^\kappa$-precision class state. The toy uses the odd-modulus transform from this experiment.

---

## 3. Non-Abelian Congruence Towers and Adjoint $2$-Groups

Moving from ideal lattices (rank $1$) to module lattices of small rank $r \ge 2$ over $R_k = \mathbb{Z}[\zeta_{2^k}]$ replaces abelian unit groups with the non-abelian congruence tower $\Gamma_r(I) = \ker\bigl(\mathrm{SL}_r(R) \to \mathrm{SL}_r(R/I)\bigr)$.

### Theorem 3.1 (Rank-Parity Split, Ramified Threshold, and Adjoint Involutions)

Let $Z_r(p^e) = Z\bigl(\mathrm{SL}_r(\mathbb{Z}/p^e\mathbb{Z})\bigr) = \{uI_r : u^r \equiv 1 \pmod{p^e}\}$.

1. **Dyadic center parity vs. noncentral Gram multipliers:** For $p=2$, the center sizes $|Z_r(2^e)|$ for $e = 1,\dots,6$ are $1,2,4,4,4,4$ in rank $2$ ($Z_2(2^e) \cong C_2 \times C_2$ for $e \ge 3$, generated by $-I$ and the hidden central half-turn $z_e = (1+2^{e-1})I$), $1,1,1,1,1,1$ in rank $3$ (trivial central/projective scalar fiber at every depth), and $1,2,4,8,8,8$ in rank $4$ ($C_2 \times C_4$ for $e \ge 4$). By contrast, at $p=109$, $|Z_r(109^e)| = \gcd(r, 108)$ is constant ($2,3,4$). Crucially, while restricting to $\mathrm{SL}_3(\mathbb{Z}/2^e\mathbb{Z})$ eliminates all nontrivial *central* scalar lift ambiguities, explicit noncentral orthogonal multipliers in $\mathrm{SO}_3(\mathbb{Z}/2^e\mathbb{Z})$ still preserve $M^T M \pmod{2^e}$.
2. **Hidden half-turn, torsion jump, and Paper 1 adjoint $2$-group:** For every $A \in \mathfrak{sl}_2(\mathbb{F}_2)$ and determinant-one lift $I+2A \in \mathrm{SL}_2(\mathbb{Z}/8\mathbb{Z})$,
   $$
   (I + 2A)^2 \equiv I + 4\bigl(A + \det(A)I\bigr) \pmod 8,
   \qquad
   (I + 4A)^2 \equiv I + 8A \pmod{16}.
   $$
   For $C = \left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$ at $e \ge 3$, the projective order is $t_e = 3 \cdot 2^{e-3}$, the matrix order is $2t_e = 3 \cdot 2^{e-2}$, and $C^{t_e} \equiv (1+2^{e-1})I \pmod{2^e}$. In the adjoint $2$-group $\Gamma = (\mathbb{Z}/2^{\kappa-1})^{r\times r}$ with $x * y = x + y + 2xGy$ of Paper 1 §2 [8], the same $\Gamma(2) \to \Gamma(4)$ squaring identity together with Minkowski's lemma forces every isometry $h = I + 2XG \in O(J)$ to satisfy $h^2 = I$.
3. **Ramified cyclotomic threshold:** In $R_k = \mathbb{Z}[\zeta_{2^k}]$ with $\varpi_k = 1 - \zeta_{2^k}$ and $d_k = v_{\varpi_k}(2) = 2^{k-1}$, squaring $(I + \varpi_k^m A)^2 = I + 2\varpi_k^m A + \varpi_k^{2m} A^2$ collides for $1 \le m \le d_k$. For every $m \ge m_0(k) := d_k + 1$, squaring induces a linear isomorphism between *single adjacent graded layers*
   $$
   \Gamma_r(\varpi_k^m)/\Gamma_r(\varpi_k^{m+1}) \xrightarrow{\;\sim\;} \Gamma_r(\varpi_k^{m+d_k})/\Gamma_r(\varpi_k^{m+d_k+1})
   $$
   via multiplication by $2/\varpi_k^{d_k}$, while the full $d_k$-layer quotient $\Gamma_r(\varpi_k^m)/\Gamma_r(\varpi_k^{m+d_k})$ has order $2^{d_k(r^2-1)}$.

**Verification (`exp2`, `exp7`).** Exhaustive verification over all $8$ binary trace-zero matrices, $64$ mod-$8$ determinant-one lifts, $C$ ($e=3,\dots,7$), $C \oplus [1]$, the irreducible companion of $X^3-X^2-1$, and $R_k$ ($k=2,3,4$, thresholds $m_0 = 3,5,9$) passes with zero residual. For Paper 1's adjoint $2$-group ($\kappa = 3$), we recover all $4$ modulo-$4$ classes of Example 2.7 ($|\Gamma| = 256$, $8$ integral isometries, $3$ of order $2$) and all $8$ classes in a rank-$3$ unimodular control ($|\Gamma| = 262{,}144$, $48$ integral isometries, $7$ of order $2$), with every hidden isometry squaring to $I$ at zero exact residual.

---

## 4. Dyadic Norm Descent, Conjugate Shells, and the Maximal Real Tower $\mathcal{O}_N$

### 4.1 Quadrature Norm Descent in $K_k/K_{k-1}$ and Conjugate-Embedding Shells (`exp3`)

In $K_k = \mathbb{Q}(\zeta_{2^k})$, let $\tau_k(\zeta_{2^k}) = -\zeta_{2^k}$, $N(x) := x\tau_k(x) \in R_{k-1}$, and $B_h(x) := N(x+h) - N(x) - N(h) = \operatorname{Tr}_{K_k/K_{k-1}}(x\tau_k(h))$.

#### Theorem 4.1 (Two-Offset Quadrature Recovery and Conjugate Shell Rank)

1. **Single-trace blindness and quadrature repair:** A single displaced read $B_h(x)$ vanishes identically whenever $x\tau_k(h)$ is $\tau_k$-odd (observed in $36$ of $192$ tested rows). Writing $x\tau_k(h) = a + Xb$ over $R_{k-1}$, the two-offset quadrature pair $(h, Xh)$ yields $B_h(x) = 2a$ and $B_{Xh}(x) = -2X^2 b$, recovering $x$ (and invertible rank-$r$ Gram matrices $G = B^\dagger B$) with zero residual and minimum downstairs valuation $\lfloor (e+s+d_k)/2 \rfloor$.
2. **Conjugate-embedding rank acceleration:** On a split norm-$q^2$ shell in $R_k$, stacking Fourier sampling matrices along $t$ conjugate embeddings modulo $q^e$ strictly outperforms increasing $q$-adic precision on a single embedding. On the $80$-mode norm-$17^2$ shell of $\mathbb{Z}[\zeta_8]$, two embeddings at depth $e=2$ achieve full rank $80$ (nullity $0$), whereas one embedding at depth $e=3$ leaves $8$ blind modes (rank $72$).

| Depth $e$ ($\mathbb{Z}[\zeta_8]$, $q=17$) | $t=1$ Rank (Nullity) | $t=2$ Rank (Nullity) | $t=3$ Rank (Nullity) | $t=4$ Rank (Nullity) |
| ---: | ---: | ---: | ---: | ---: |
| $1$ | $17\ (63)$ | $33\ (47)$ | $49\ (31)$ | $57\ (23)$ |
| $2$ | $57\ (23)$ | $80\ (0)$ | $80\ (0)$ | $80\ (0)$ |
| $3$ | $72\ (8)$ | $80\ (0)$ | $80\ (0)$ | $80\ (0)$ |

### 4.2 Maximal Real Subfield Tower $\mathcal{O}_N = \mathbb{Z}[z + z^{-1}]$ (`exp9`)

Paper 1 Part 3 [8] descends the totally real quadratic tower $\mathcal{O}_N = \mathbb{Z}[\zeta_{4N} + \zeta_{4N}^{-1}]$ ($N = \lceil n/2 \rceil$), which contains no $\zeta_4$. Let $\theta_0 = 1$, $\theta_j = z^j + z^{-j}$ ($1 \le j < N$), $\operatorname{tr}(xy) = \frac{1}{N}\operatorname{Tr}_{E_N/\mathbb{Q}}(xy)$, and $\tau(\theta_1) = -\theta_1$ fixing $\mathcal{O}_{N/2} = \mathbb{Z}[\theta_2]$ ($\theta_1^2 = 2 + \theta_2$).

#### Theorem 4.2 (Maximal-Real Quadrature Descent)

For $N \in \{2, 4, 8\}$:
1. The basis $(\theta_0, \dots, \theta_{N-1})$ is orthogonal under $\operatorname{tr}$ with diagonal $(1, 2, \dots, 2)$, dual $\mathcal{O}_N^\# = \mathbb{Z}\theta_0 \oplus \bigoplus_{j \ge 1} \frac{1}{2}\mathbb{Z}\theta_j$ satisfying $4(\mathcal{O}_N^\#)^2 \subseteq \mathcal{O}_N$, minimal Chebyshev polynomial $C_N(\theta_1) = 0$, and prime $\mathfrak{p} = (2-\theta_1)\mathcal{O}_N$ of norm $2$ (ideal Smith diagonal $(1,\dots,1,2)$).
2. For any nonzero offset $h \in \mathcal{O}_N$, the single displaced relative-norm read $B_h(x) = N_{\mathrm{rel}}(x+h) - N_{\mathrm{rel}}(x) - N_{\mathrm{rel}}(h)$ has field kernel $h E_{N/2}\theta_1$ and integral kernel $\mathcal{O}_N \cap h E_{N/2}\theta_1$. Indeed, $B_h(x)=N_{\mathrm{rel}}(h)\operatorname{Tr}_{E_N/E_{N/2}}(x/h)$. For a unit offset the integral kernel is $h\mathcal{O}_{N/2}\theta_1$. For any nonzero $\tau$-fixed offset it is the unscaled odd lattice $\mathcal{O}_{N/2}\theta_1$. The two-offset real quadrature pair $(h, \theta_1 h)$ recovers arbitrary $x \in \mathcal{O}_N$ with zero residual across all $68$ tested cases ($12, 20, 36$ for $N = 2, 4, 8$).

| $N$ | Chebyshev Polynomial $C_N(T)$ | Trace Diagonal | $\operatorname{Nm}(2-\theta_1)$ | Smith Diagonal | Quadrature Cases | Residuals |
| ---: | --- | --- | ---: | --- | ---: | ---: |
| $2$ | $T^2 - 2$ | $1, 2$ | $2$ | $1, 2$ | $12$ | $0$ |
| $4$ | $T^4 - 4T^2 + 2$ | $1, 2, 2, 2$ | $2$ | $1, 1, 1, 2$ | $20$ | $0$ |
| $8$ | $T^8 - 8T^6 + 20T^4 - 16T^2 + 2$ | $1, 2, 2, 2, 2, 2, 2, 2$ | $2$ | $1, 1, 1, 1, 1, 1, 1, 2$ | $36$ | $0$ |

---

## 5. Iwasawa-Invariant, Stickelberger-Index, and Non-Galois Boundaries

To quantify the global algebraic contrast between power-of-two cyclotomics and alternative PQC rings, we compute exact relative class numbers $h^-(M)$ via generalized Bernoulli sums (cross-checked in PARI/GP), exact Stickelberger class-relation lattice indices $[\mathbb{Z}[G]^- : \mathcal{S}^-]$ via Smith Normal Form (relevant to CDW's class-relation lattice [6], while noting CDPR [5] and PHS [7] carry separate resource costs), Frobenius Galois certificates for NTRU Prime trinomials $f_p(X) = X^p - X - 1$ [4], and the non-semistable canonical-embedding control $\mathbb{Z}[\sqrt{-5}]$ [8, §10.3].

### Theorem 5.1 (Iwasawa, Stickelberger-Index, Non-Galois, and Semistability Separation)

1. **Power-of-two vs. irregular-prime Stickelberger indices (`exp4`, `exp7`):** For prime-power conductors $m = p^k$, $[\mathbb{Z}[G]^- : \mathcal{S}^-] = h^-(m)$:
   * Power-of-two tower ($m = 8, 16, 32, 64$): $[\mathbb{Z}[G]^- : \mathcal{S}^-] = 1, 1, 1, 17$ ($v_2 = 0$, consistent with Weber's all-level theorem $\lambda_2 = \mu_2 = 0$ [3]).
   * Regular odd-prime controls ($m = 7, 11, 23$): $[\mathbb{Z}[G]^- : \mathcal{S}^-] = 1, 1, 3$ ($v_p = 0$).
   * Irregular prime ($m = 37$): $[\mathbb{Z}[G]^- : \mathcal{S}^-] = 37$ (cokernel $C_{37}$, $v_{37} = 1$, $\lambda_{37}^- \ge 1$), matching $v_p(h^-(p)) = 1$ at $p = 37, 59, 67$ with Stickelberger eigenvalue valuation $1$ at irregular indices $2j = 32, 44, 58$.
   * Composite control ($m = 108$): $h^-(108) = 19$ ($Q_{108} = 2$), with a unique odd mod-$19$ Stickelberger character of kernel $\{1, 53\}$.
2. **Non-Galois NTRU Prime obstruction (`exp4`):** For $f_p(X) = X^p - X - 1$ ($p \in \{7, 11, 13, 17\}$), $\operatorname{disc}(f_p) = (-1)^{p(p-1)/2}\bigl(p^p - (p-1)^{p-1}\bigr)$, $\operatorname{Gal}(f_p/\mathbb{Q}) \cong S_p$, the root field has no quadratic subfield, and its only roots of unity are $\pm 1$.
3. **Non-semistable canonical embedding (`exp4`):** Under the canonical embedding, $\mathbb{Z}[\sqrt{-5}]$ has orthogonal basis $(1, \sqrt{-5})$ with squared norms $(2, 10)$ and normalized determinant $\operatorname{nd}(\mathbb{Z}[\sqrt{-5}]) = 20^{1/4} > \sqrt{2} = \operatorname{nd}(\mathbb{Z})$; multiplication by $\sqrt{-5}$ maps $1$ outside the unique shortest line $\mathbb{Z}$, breaking ring-invariance of the canonical filtration (in contrast to power-of-two $R_k$, where $\zeta$ acts as an isometry).

| Conductor $M$ | $h^-(M)$ | $[\mathbb{Z}[G]^- : \mathcal{S}^-]$ (`exp7`) | Base $p$ | $v_p(h^-)$ | Global Obstruction |
| ---: | ---: | ---: | ---: | ---: | --- |
| $4, 8, 16, 32, 64$ | $1, 1, 1, 1, 17$ | $1, 1, 1, 17$ ($M \ge 8$) | $2$ | $0$ | $\lambda_2 = \mu_2 = 0$ (Weber) |
| $7, 11, 23$ | $1, 1, 3$ | $1, 1, 3$ | $7, 11, 23$ | $0$ | Regular odd primes |
| $37$ | $37$ | $37$ (cokernel $C_{37}$) | $37$ | $1$ | $\lambda_{37}^- \ge 1$, index $32$ |
| $59, 67$ | $41{,}241,\; 853{,}513$ | --- | $59, 67$ | $1$ | $\lambda_p^- \ge 1$, indices $44, 58$ |
| $108$ | $19$ | --- | $19$ | $1$ | Unique mod-$19$ char. $\ker = \{1, 53\}$ |

---

## 6. Relative-Return Overlaps and Quantum Lag Acquisition

Let $\mathfrak{I} = \mathfrak{q}_1 \mathfrak{q}_2 \subset R_k$ be a squarefree split ideal of odd norm $N = q_1 q_2$ ($R_k/\mathfrak{I} \cong \mathbb{Z}/N\mathbb{Z}$), and let $U = \mathcal{F}^\dagger \widehat{L}^{-1}\mathcal{F}\widehat{L}$ lift $C = \left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$ on $\ell^2(\mathbb{Z}/N\mathbb{Z})$ with $|\psi_t\rangle = U^t |0\rangle$.

### Theorem 6.1 (Relative-Return Overlap and QPE Lag Acquisition)

1. **Flat marginals vs. SWAP-test overlap (`exp5`):** The single-copy position distribution of $|\psi_t\rangle$ is uniform on multiples of $g_t = \gcd(N, F_{2t})$, while $|\langle \psi_s | \psi_t \rangle|^2 = \gcd(N, F_{2(t-s)})/N$. Whenever $g_s = g_t = 1$ and $g_{t-s} \in \{q_1, q_2\}$, single-copy marginals are flat ($1/N$), while a SWAP test exposes $g_{t-s}/N$.
2. **Maslov-phase-free QPE lag acquisition (`exp8`):** Preparing $|\Phi_M\rangle = M^{-1/2}\sum_{t=0}^{M-1} |t\rangle \otimes U^t|0\rangle$ and applying $\mathcal{F}_M$ to the tick register yields $\Pr(k) = M^{-2}\|\sum_t e^{-2\pi ikt/M} U^t|0\rangle\|^2$. Taking differences $(k_1 - k_2)/M$ between high-probability peaks cancels any global Maslov phase $\phi_0$ in $U^{T_{\mathrm{mat}}} = e^{i\phi_0}I$, allowing continued-fraction extraction of divisors of $T_{\mathrm{mat}}$ and factor recovery via $\gcd(N, F_{2d})$ from $N$ alone.
3. **Deferred-measurement invariance vs. classical probability FFT:** Tracing out an unread computational-basis measurement on the position register leaves $\rho_{\mathrm{tick}}$ and $\Pr(k)$ invariant (verified to $5.21 \times 10^{-17}$), whereas taking the classical FFT of the position probabilities $|\langle x|U^t|0\rangle|^2$ peaks at DC and measures a separate, coherence-erased statistic.

| Ideal Quotient ($N$) | Exact $T_{\mathrm{mat}}$ | SWAP Overlap (`exp5`) | QPE Recovered Factors (`exp8`) | 2-Draw Factor Mass | Random-Lag Hit Rate |
| --- | ---: | ---: | --- | ---: | ---: |
| $\mathbb{Z}/403\mathbb{Z}$ ($13 \cdot 31$) | $210$ | $1/31$ ($5.55 \times 10^{-17}$) | $13, 31$ | $11.47\%$ | $4/21$ |
| $\mathbb{Z}[i]$ norm $493$ ($17 \cdot 29$) | $126$ | $1/17$ ($1.60 \times 10^{-16}$) | $17, 29$ | $14.47\%$ | $2/9$ |
| $\mathbb{Z}[\zeta_8]$ norm $697$ ($17 \cdot 41$) | $180$ | $1/41$ ($1.21 \times 10^{-16}$) | $17, 41$ | $8.60\%$ | $17/90$ |

*(Scope note: These finite simulations verify $N$-only witness acquisition on the three fixtures; an asymptotic quantum speedup claim would require a controlled-$U^{2^j}$ circuit compilation and end-to-end gate-cost accounting.)*

---

## 7. Audit Against Anthropic's November 2026 Lattice Cryptography Papers

On November 30, 2026, Anthropic released four Lean 4–formalized papers on lattice cryptography (`anthropics/formal-math`, PR #66) [8–11]: Paper 1 [8] (*Galactic quasi-polynomial quantum algorithms for integral and module lattices*, 283 pp.) and Papers 2–4 [9–11] (*Search SVP to SIS/LWE*, *Converse of the dual attack*, and *Classical PKE from GapSVP*). Auditing their full proofs against our nine-experiment suite isolates four exact points of contact:

1. **Dyadic congruence lifting and adjoint $2$-groups (Paper 1 §§2, 40 vs. Theorem 3.1 / `exp2`):** Paper 1 Part 1 builds its hidden-subgroup $2$-group $\Gamma = (\mathbb{Z}/2^{\kappa-1})^{r\times r}$ with $x*y = x+y+2xGy$ (`Definition 2.4`, `Lemma 2.5`) using $(1+2X)^2 - 1 = 4(X+X^2)$ and Minkowski's $\Gamma(4)$ torsion-freeness (`Proposition 2.1`, `Proposition 2.3(b)`). Our `exp2` directly reproduces this exact squaring collision and verifies all $4$ involutions of Example 2.7 and all $8$ in a rank-$3$ control. Paper 1 Part 5 (`§40`, `Theorem 31.5`) lifts this to flags modulo $(1-\zeta)\Lambda = \varpi_k\Lambda$, paralleling our ramified threshold $m_0(k) = 2^{k-1}+1$.
2. **Maximal-real $\mathcal{O}_N$ tower recursion vs. Stickelberger lattices (Paper 1 §§9.6, 10.3, 15, 23 vs. Theorems 4.2 and 5.1 / `exp4`, `exp7`, `exp9`):** Paper 1 Parts 2–3 do *not* use Stickelberger ideals (`exp7`); they descend the maximal real subfield tower $\mathcal{O}_N = \mathbb{Z}[z+z^{-1}]$ (`Definition 15.1`, `Lemmas 15.2–15.3`, `§23`). Our `exp9` verifies the exact trace basis, prime $\mathfrak{p}=(2-\theta_1)$ above $2$, and zero-residual quadrature descent $(h, \theta_1 h)$ across $N=2,4,8$. Meanwhile, Paper 1 §9.6 excludes NTRU Prime and §10.3 exhibits $\mathbb{Z}[\sqrt{-5}]$ as a non-semistable counterexample—both directly certified in `exp4`.
3. **Why two-copy $\zeta_4$-linearization does *not* directly collapse Paper 1's $2^{840}$-copy bottleneck (Paper 1 §§3–4, 8 vs. Theorem 2.2 / `exp6`):** Paper 1's galactic cost ($N \approx 2^{841}$ copies at $m=1024$) comes from subgroup state conversion (`Construction 4.3`, `Theorem 4.11`) on real-Gaussian class states $\Theta$ (`Definition 3.4`). Our odd-modulus ($q=5$) real-Gaussian tagged toy retains $4.383282$ bits of conditional entropy (versus $1.82 \times 10^{-30}$ bits for the phase control). This establishes the boundary for the tested transform on the toy. Applying Theorem 2.2 to the paper’s $2^\kappa$-precision class states would require a separate reduction. Whether a phase-encoded Gram-oracle variant of `Definition 3.4` can bypass the $(r^2+1)^{\kappa-2}$ copy blowup remains an open question.

---

## 8. Reproducibility and Verification Ledger

All results are generated by `cyclotomic-observer-suite/` (`uv`, `numpy`, `scipy`, `sympy`) via `exp1_two_copy_phase.py` through `exp9_maximal_real_tower.py`. Running `uv run python run_all.py` exits with status `0` across all **9 experiments** and all specification assertions, with two consecutive reruns producing byte-identical receipts and `SUMMARY.md`. The archived `original-specification/SUMMARY.md` preserves the initial exploratory run and the three refinements it uncovered.

## References

1. Y. C. Eldar and G. D. Forney. *On quantum detection and the square-root measurement*. IEEE Trans. Inf. Theory 47(3), 858--872 (2001).
2. L. C. Washington. *Introduction to Cyclotomic Fields*, 2nd ed. Springer (1997).
3. H. Weber. *Lehrbuch der Algebra*, Vol. 2, Vieweg (1899).
4. H. Osada. *The Galois groups of the polynomials $X^n + aX^l + b$*. J. Number Theory 25(2), 230--238 (1987).
5. R. Cramer, L. Ducas, C. Peikert, and O. Regev. *Recovering short generators of principal ideals in cyclotomic rings*. EUROCRYPT 2016 (CDPR).
6. R. Cramer, L. Ducas, and B. Wesolowski. *Short Stickelberger class relations and application to Ideal-SVP*. EUROCRYPT 2017 (CDW).
7. A. Pellet-Mary, G. Hanrot, and D. Stehlé. *Approx-SVP in ideal lattices with pre-processing*. EUROCRYPT 2019 (PHS).
8. Anthropic. *Galactic quasi-polynomial quantum algorithms for integral and module lattices*. Preprint, Nov. 2026 (`github.com/anthropics/formal-math`, PR #66).
9. Anthropic. *Approximate search SVP reduces to SIS and SIVP and, quantumly, to LWE and GapSVP*. Preprint, Nov. 2026 (`github.com/anthropics/formal-math`, PR #66).
10. Anthropic. *A converse of the dual attack, and a quantum equivalence of SIVP and LWE at small noise rates*. Preprint, Nov. 2026 (`github.com/anthropics/formal-math`, PR #66).
11. Anthropic. *Public-key encryption from GapSVP within $\tilde{O}(n)$, classically: an adaptive reduction to decision LWE in dimension $kn$ with exponential modulus*. Preprint, Nov. 2026 (`github.com/anthropics/formal-math`, PR #66).