---
title: "Multi-Copy Phase Linearization, Congruence-Tower Obstructions, and Iwasawa Boundaries in Power-of-Two Cyclotomic Rings"
author: "Jacob Hollenbeck"
type: research-paper
status: complete
date: 2026-11-30
tags: [cyclotomic-rings, quantum-information, iwasawa-theory, post-quantum-cryptography, observer-geometry, congruence-towers]
---

# Multi-Copy Phase Linearization, Congruence-Tower Obstructions, and Iwasawa Boundaries in Power-of-Two Cyclotomic Rings

**Jacob Hollenbeck**  
*November 30, 2026*

## Abstract

Power-of-two cyclotomic rings $R_k = \mathbb{Z}[\zeta_{2^k}]$ and their finite quotients $R_q = \mathbb{Z}_q[X]/(X^n+1)$ ($n = 2^k$) underpin standardized post-quantum lattice cryptography, including ML-KEM, ML-DSA, and Falcon. We analyze these rings through an observer-geometry framework: identifying which algebraic symmetries collapse single-copy quantum or modular readouts, and characterizing the exact companion measurements and arithmetic obstructions that govern recovery.

First, we prove that for quadratic-phase clock ensembles over $R_q$, single-copy optimal discrimination collapses exponentially as $2^{-m}$ across $m$ Chinese Remainder Theorem (CRT) slots, whereas the native fourth root of unity $\zeta_4 = X^{n/2}$ constructs an invertible two-copy linearization $(u,v) \mapsto (u+\zeta_4 v, u-\zeta_4 v)$ that lifts optimal recovery above $0.992$ on Falcon-512 and above $0.99999$ on ML-KEM and ML-DSA. Second, we establish a rank-parity split in the dyadic congruence tower $\mathrm{SL}_r(\mathbb{Z}/2^e\mathbb{Z})$: rank $2$ exhibits center expansion to $C_2 \times C_2$ ($e \ge 3$) and a hidden central half-turn $(1+2^{e-1})I$, whereas rank $3$ has trivial center at every depth; over the ramified ring $R_k$, uniform additive lifting begins at threshold $m_0(k) = 2^{k-1}+1$ with squaring inducing an isomorphism between single adjacent graded layers. Third, we prove that single-offset displaced relative-norm reads down $K_k/K_{k-1}$ vanish identically on the $\tau_k$-odd fiber, while a two-offset quadrature pair $(h, Xh)$ recovers signed scalars and invertible rank-$r$ Gram matrices exactly; on split norm-$q^2$ shells, adding one Galois-conjugate embedding beats increasing $q$-adic precision. Fourth, we contrast the trivial $2$-primary Iwasawa invariants ($\lambda_2 = \mu_2 = 0$) of power-of-two towers against irregular prime conductors ($37, 59, 67$), conductor $108$, and non-Galois NTRU Prime trinomials $X^p - X - 1$ ($\operatorname{Gal} \cong S_p$). Finally, we show that relative-return SWAP-test overlaps on split cyclotomic ideal quotients expose prime ideal factors from states whose single-copy position marginals are completely uniform. All five theorems are backed by an executable verification suite passing all 154 mechanics checks and all 5 specification assertions with exit status zero.

---

## 1. Introduction

An observation is a map from a structured state space to a record. When an algebraic symmetry collapses distinct states into the same observation fiber, recovery depends on whether one refines the precision of the original map or introduces a companion read that breaks the fiber symmetry. Power-of-two cyclotomic rings $R_k = \mathbb{Z}[\zeta_{2^k}]$ sit at a unique intersection of such symmetries: they form a pure tower of quadratic extensions with trivial $2$-primary Iwasawa invariants ($\lambda_2 = \mu_2 = 0$), contain a native fourth root of unity $\zeta_4 = X^{n/2}$ at every level $k \ge 2$, and admit totally ramified dyadic congruence towers controlled by $\varpi_k = 1 - \zeta_{2^k}$.

This paper develops five exact results characterizing what single-copy quantum measurements, non-abelian congruence lifts, dyadic norm descents, and ideal-quotient overlaps can and cannot see over power-of-two cyclotomic rings. We benchmark our formulas on the exact parameter rings of NIST's ML-KEM, ML-DSA, and Falcon-512 standards, and contrast them against three explicit control families: the unramified odd-prime control $p = 109$ (with conductor $108$), irregular prime conductors $p \in \{37, 59, 67\}$ ($\lambda_p^- \ge 1$), and non-Galois NTRU Prime rings $\mathbb{Z}[X]/(X^p - X - 1)$.

**Scope and non-claims.** We maintain a strict boundary between proved readout primitives and end-to-end cryptanalysis. This paper does *not* claim a generic break of Module-SVP, Module-LWE, or RSA. Rather, it supplies exact quantum readout laws (multi-copy phase linearization and relative-return overlaps) and an algebraic obstruction calculus (rank-parity centers, ramified lifting thresholds, quadrature norm descent, and Iwasawa/Galois boundaries) that characterize the exact structural leverage and limits of power-of-two cyclotomic arithmetic.

---

## 2. Two-Copy Quadratic-Phase Linearization over $R_q$

Let $n = 2^k \ge 4$ and let $q$ be an odd prime. Consider the power-of-two cyclotomic quotient $R_q = \mathbb{Z}_q[X]/(X^n+1)$. Under the Chinese Remainder Theorem, $X^n+1 \equiv \prod_{s=1}^m f_s(X) \pmod q$ factors into $m$ distinct irreducible polynomials of common degree $d = n/m$, giving a ring isomorphism $R_q \cong \prod_{s=1}^m \mathbb{F}_Q$ where $Q = q^d$. Because $n \ge 4$ is a power of two, the element $\zeta_4 := X^{n/2} \in R_q$ satisfies $\zeta_4^2 = -1$ natively in $R_q$ for every odd prime $q$.

Fix a unit $\alpha \in R_q^\times$. For an unknown tick $j \in R_q$ drawn uniformly at random, define the quadratic-phase clock state on $\mathcal{H} = \ell^2(R_q)$ by

$$
|\psi_j\rangle = \frac{1}{\sqrt{|R_q|}} \sum_{u \in R_q} \chi\bigl(j \cdot \alpha u^2\bigr)\, |u\rangle,
\qquad
\chi(x) := \exp\!\left(\frac{2\pi i}{q}\operatorname{Tr}_{R_q/\mathbb{Z}_q}(x)\right).
$$

For $c$ independent copies prepared at the same unknown tick $j$, let $w_\ell^{(c)}$ denote the fraction of $c$-tuples $(u_1,\dots,u_c) \in R_q^c$ satisfying $\sum_{t=1}^c \alpha u_t^2 = \ell$. Because the ensemble $\{|\psi_j\rangle^{\otimes c}\}_{j \in R_q}$ is geometrically uniform under the additive abelian group of $R_q$ (via the nondegenerate trace pairing), the square-root measurement (Pretty Good Measurement, PGM) is optimal and achieves success probability

$$
P_c(R_q) = \frac{1}{|R_q|} \left( \sum_{\ell \in R_q} \sqrt{w_\ell^{(c)}} \right)^2.
$$

### Theorem 2.1 (Two-Copy Quadratic-Phase Linearization)

For $R_q = \mathbb{Z}_q[X]/(X^n+1) \cong \prod_{s=1}^m \mathbb{F}_Q$ with odd prime $q$ and $n = 2^k \ge 4$, the optimal coherent discrimination probability factors across CRT slots as $P_c(R_q) = P_c(\mathbb{F}_Q)^m$, where:

1. **Single-copy exponential collapse:**
   $$
   P_1(\mathbb{F}_Q) = \frac{\bigl(1 + (Q-1)/\sqrt{2}\bigr)^2}{Q^2},
   \qquad
   P_1(R_q) = \bigl(1 + O(Q^{-1})\bigr)^m \, 2^{-m}.
   $$
2. **Constructive two-copy linearization and even-copy law:** The linear map $(u,v) \mapsto (a,b) = (u + \zeta_4 v,\, u - \zeta_4 v)$ has determinant $-2\zeta_4 \in R_q^\times$ and satisfies $u^2 + v^2 = ab$. Consequently, for every even copy count $c = 2r \ge 2$,
   $$
   P_{2r}(\mathbb{F}_Q) = \frac{\left(\sqrt{1 + (Q-1)Q^{-r}} + (Q-1)\sqrt{1 - Q^{-r}}\right)^2}{Q^2}.
   $$
   In particular, $P_2(\mathbb{F}_Q) = 1 - (3 - 2\sqrt{2})Q^{-1} + O(Q^{-2})$.

**Proof.** Because $q$ is odd, the trace pairing on $R_q$ is nondegenerate and splits orthogonally across the $m$ CRT slots $\mathbb{F}_Q$, so the $c$-copy histogram $w_\ell^{(c)}$ is the product of the slot histograms, yielding $P_c(R_q) = P_c(\mathbb{F}_Q)^m$. On a single slot $\mathbb{F}_Q$, squaring maps $0$ to $0$ (multiplicity $1$) and is $2$-to-$1$ onto the $(Q-1)/2$ nonzero squares, leaving $(Q-1)/2$ absent phase labels. Substituting $w_0^{(1)} = 1/Q$ and $w_\ell^{(1)} = 2/Q$ for nonzero squares gives $P_1(\mathbb{F}_Q)$.

For $c=2$, because $-2\zeta_4$ is a unit in $R_q$, the linear change of variables $(u,v) \mapsto (a,b) = (u+\zeta_4 v, u-\zeta_4 v)$ is a bijection on each slot $\mathbb{F}_Q^2$ sending $u^2+v^2$ to $ab$. There are $2Q-1$ pairs with $ab=0$ and $Q-1$ pairs for each nonzero $\ell \in \mathbb{F}_Q^\times$. Writing the two-copy distribution as $w^{(2)} = \mu + Q^{-1}(\delta_0 - \mu)$, where $\mu$ is uniform on $\mathbb{F}_Q$, we have $\mu * (\delta_0 - \mu) = 0$ and $(\delta_0 - \mu)^{*2} = \delta_0 - \mu$. Taking the $r$-fold convolution yields $w^{(2r)} = \mu + Q^{-r}(\delta_0 - \mu)$, whose square-root sum gives $P_{2r}(\mathbb{F}_Q)$. $\square$

### Computational Verification and Controls

Direct PGM Gram-matrix replays on $\mathbb{F}_{109}$ (computational basis, dimensions $109$ and $11{,}881$) and on $\mathbb{Z}_5[X]/(X^4+1)$ (orthonormal phase-fiber basis, checking all $390{,}625$ product-ring pairs) match Theorem 2.1 to within $2.67 \times 10^{-15}$.

| Ring / Parameter Set | $(n, q)$ | CRT Slots $m$ | $P_1(R_q)$ | $P_2(R_q)$ | $P_4(R_q)$ |
| --- | --- | ---: | ---: | ---: | ---: |
| $\mathbb{F}_{109}$ (control) | $(1, 109)$ | $1$ | $0.5038073449$ | $0.9984301922$ | --- |
| Small split ring | $(4, 5)$ | $2$ | $0.2669848846$ | $0.9864852828$ | --- |
| Fully split ring | $(4, 17)$ | $4$ | $0.0757738887$ | $0.9609389242$ | $0.9998132519$ |
| ML-KEM | $(256, 3329)$ | $128$ | $2.9388 \times 10^{-39}$ | $0.9999980183$ | $1 - 2.35 \times 10^{-20}$ |
| ML-DSA | $(256, 8380417)$ | $256$ | $8.6364 \times 10^{-78}$ | $0.9999947589$ | $1 - 1.09 \times 10^{-19}$ |
| Falcon-512 | $(512, 12289)$ | $512$ | $7.7203 \times 10^{-155}$ | $0.9928773198$ | $1 - 6.90 \times 10^{-11}$ |

Two negative controls sharpen the scope of Theorem 2.1:
* **Inert finite-field control ($\mathbb{F}_7$):** Although $-1$ is a nonsquare in $\mathbb{F}_7$ and $u^2+v^2$ has no linear factorization, direct enumeration gives counts $[1, 8, 8, 8, 8, 8, 8]$ and $P_2(\mathbb{F}_7) = (1+12\sqrt{2})^2/343 \approx 0.941519$. Thus $\zeta_4$ is not required for surjectivity over finite fields, but makes the linearization constructive across the entire cyclotomic ring.
* **Dyadic zero-divisor control ($\mathbb{Z}_{2^e}[X]/(X^n+1)$):** Over characteristic-$2$ and dyadic rings, $\det = -2\zeta_4$ is a zero-divisor. On $\mathbb{Z}_8[X]/(X^4+1)$ the linear map has a $16$-element kernel. On $\mathbb{Z}_4[X]/(X^2+1)$ and $\mathbb{Z}_8[X]/(X^2+1)$, two-copy recovery stalls at $1/8$ and $0.107364$ under the native trace (and $0.429458$, $0.422459$ under a faithful coefficient character).

---

## 3. Non-Abelian Congruence Towers: $\mathrm{SL}_2$ vs. $\mathrm{SL}_r$ at $p=2$

Moving from ideal lattices (rank $1$) to module lattices of small rank $r \ge 2$ over $R_k = \mathbb{Z}[\zeta_{2^k}]$ replaces abelian unit groups with the non-abelian congruence tower $\Gamma_r(I) = \ker\bigl(\mathrm{SL}_r(R) \to \mathrm{SL}_r(R/I)\bigr)$. We isolate two structural phenomena at $p=2$ that separate rank $2$ from rank $3$ and separate ramified dyadic towers from unramified odd primes.

### Theorem 3.1 (Rank-Parity Split and Ramified Lifting Threshold)

Let $Z_r(p^e) = Z\bigl(\mathrm{SL}_r(\mathbb{Z}/p^e\mathbb{Z})\bigr) = \{uI_r : u^r \equiv 1 \pmod{p^e}\}$.

1. **Dyadic center parity:** For $p=2$, the center sizes $|Z_r(2^e)|$ for $e = 1,2,3,4,5,6$ are $1,2,4,4,4,4$ in rank $2$ ($Z_2(2^e) \cong C_2 \times C_2$ for $e \ge 3$, generated by $-I$ and the hidden central half-turn $z_e = (1+2^{e-1})I$), $1,1,1,1,1,1$ in rank $3$ (trivial at every depth), and $1,2,4,8,8,8$ in rank $4$ ($C_2 \times C_4$ for $e \ge 4$). By contrast, at $p=109$, $|Z_r(109^e)| = \gcd(r, 108)$ is constant ($2,3,4$) at every depth.
2. **Hidden half-turn and torsion jump:** For every trace-zero binary matrix $A \in \mathfrak{sl}_2(\mathbb{F}_2)$ and determinant-one lift $I+2A \in \mathrm{SL}_2(\mathbb{Z}/8\mathbb{Z})$,
   $$
   (I + 2A)^2 \equiv I + 4\bigl(A + \det(A)I\bigr) \pmod 8,
   \qquad
   (I + 4A)^2 \equiv I + 8A \pmod{16}.
   $$
   For the golden matrix $C = \left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$ at $e \ge 3$, the projective order is $t_e = 3 \cdot 2^{e-3}$, the matrix order is $2t_e = 3 \cdot 2^{e-2}$, and $C^{t_e} \equiv (1+2^{e-1})I \pmod{2^e}$. In $\mathrm{SL}_3(\mathbb{Z}/2^e\mathbb{Z})$, no nontrivial central half-turn exists.
3. **Ramified cyclotomic threshold:** In $R_k = \mathbb{Z}[\zeta_{2^k}]$ with uniformizer $\varpi_k = 1 - \zeta_{2^k}$ and ramification degree $d_k = v_{\varpi_k}(2) = 2^{k-1}$, squaring $(I + \varpi_k^m A)^2 = I + 2\varpi_k^m A + \varpi_k^{2m} A^2$ exhibits quadratic collision for $1 \le m \le d_k$. For every $m \ge m_0(k) := d_k + 1$, squaring induces a linear isomorphism between *single adjacent graded layers*
   $$
   \Gamma_r(\varpi_k^m)/\Gamma_r(\varpi_k^{m+1}) \xrightarrow{\;\sim\;} \Gamma_r(\varpi_k^{m+d_k})/\Gamma_r(\varpi_k^{m+d_k+1})
   $$
   via multiplication by the unit $2/\varpi_k^{d_k}$, while the full $d_k$-layer quotient $\Gamma_r(\varpi_k^m)/\Gamma_r(\varpi_k^{m+d_k})$ has order $2^{d_k(r^2-1)}$.

**Proof.** For (1), $(\mathbb{Z}/2^e\mathbb{Z})^\times \cong C_2 \times C_{2^{e-2}}$ for $e \ge 3$ is a $2$-group; hence $u^3 \equiv 1 \pmod{2^e}$ has only the trivial solution $u=1$, whereas $u^2 \equiv 1 \pmod{2^e}$ has the four solutions $\pm 1, \pm(1+2^{e-1})$. For (2), $\det(I+2A) = 1$ forces $\operatorname{tr}(A) \equiv 0 \pmod 2$, so Cayley--Hamilton gives $A^2 \equiv \det(A)I \pmod 2$, yielding the mod-$8$ collision; at $\Gamma_2(4)$ the quadratic term $16A^2$ vanishes modulo $16$. Direct induction from $C^3 = \left(\begin{smallmatrix}13&8\\8&5\end{smallmatrix}\right) \equiv 5I \pmod 8$ gives the projective order and central scalar $1+2^{e-1}$. For (3), comparing the valuations of $2\varpi_k^m A$ (valuation $m+d_k$) and $\varpi_k^{2m} A^2$ (valuation $2m$) yields $2m > m + d_k \iff m \ge d_k + 1$. Since $\det(I + \varpi_k^m A) = 1$ linearizes to $\operatorname{tr}(A) \equiv 0 \pmod{\varpi_k}$, each adjacent layer is isomorphic to $\mathfrak{sl}_r(\mathbb{F}_2)$ of size $2^{r^2-1}$, and $d_k$ stacked layers have total order $2^{d_k(r^2-1)}$. $\square$

Exhaustive verification over all $8$ trace-zero binary matrices and their $64$ determinant-one lifts modulo $8$, together with direct matrix-order checks for $C$ ($e=3,\dots,7$), $C \oplus [1]$, and the irreducible companion of $X^3-X^2-1$ ($e=1,\dots,6$), confirms zero mismatches. On $R_k$ ($k \in \{2,3,4\}$, $r \in \{2,3\}$), the measured uniform-lifting thresholds are $m_0 = 3, 5, 9$ as predicted.

---

## 4. Dyadic Norm Descent and Conjugate-Embedding Shells

In the power-of-two tower $K_k = \mathbb{Q}(\zeta_{2^k})$, let $\tau_k \in \operatorname{Gal}(K_k/K_{k-1})$ be the unique order-$2$ automorphism $\tau_k(\zeta_{2^k}) = -\zeta_{2^k}$. The relative norm $N(x) := x\tau_k(x) \in R_{k-1}$ folds orientation ($N(-x) = N(x)$) and halves precision ($v_{\varpi_{k-1}}(N(x)) = e$ for $v_{\varpi_k}(x) = e$). To undo this fold, define the baseline-subtracted displaced read for a known offset $h \in R_k$:

$$
B_h(x) := N(x+h) - N(x) - N(h) = \operatorname{Tr}_{K_k/K_{k-1}}\bigl(x\tau_k(h)\bigr).
$$

### Theorem 4.1 (Two-Offset Quadrature Recovery and Conjugate Shell Rank)

Let $x = \varpi_k^e u$ and $h = \varpi_k^s b$ with $u,b \in R_k^\times$.

1. **Single-trace blindness and quadrature repair:** A single displaced read $B_h(x)$ vanishes identically whenever $x\tau_k(h)$ is $\tau_k$-odd (for example, $x = Xh$). Writing $x\tau_k(h) = a + Xb$ with $a,b \in R_{k-1}$, the two-offset quadrature pair $(h, Xh)$ yields
   $$
   B_h(x) = 2a, \qquad B_{Xh}(x) = -2X^2 b,
   $$
   which uniquely recovers $x$ at adequate lower-ring precision with minimum downstairs valuation $\lfloor (e+s+d_k)/2 \rfloor$.
2. **Conjugate-embedding rank acceleration:** On a split norm-$q^2$ shell in $R_k$, stacking discrete Fourier sampling matrices along $t$ Galois-conjugate embeddings $\rho_1,\dots,\rho_t$ modulo $q^e$ strictly outperforms increasing $q$-adic precision on a single embedding.

**Proof.** Since $\tau_k(X) = -X$, we have $\operatorname{Tr}(a + Xb) = 2a$ and $\operatorname{Tr}\bigl(x\tau_k(Xh)\bigr) = \operatorname{Tr}\bigl(-X(a+Xb)\bigr) = -2X^2 b$. Because $2$ and $X^2$ are nonzero in $R_{k-1}$, both coordinates $(a,b)$ are recovered uniquely, and division by $\tau_k(h)$ recovers $x$. For (2), inverting the invertible DFT on each embedding reduces the column kernel to the integer bin-incidence matrix $\mathbf{1}[v_j(\rho_i) \equiv b \pmod{q^e}]$; stacking conjugate embeddings breaks the shared DC collision class across distinct prime ideals above $q$. $\square$

Across $192$ scalar test rows ($k \in \{2,3,4,5\}$, $e \in \{1,2,3\}$, $s \in \{1,2\}$, $8$ unit pairs per panel), the single offset $B_h(x)$ vanished in $36$ rows, while the quadrature pair $(h, Xh)$ recovered $x$ with zero residual in all $192$ rows. Extending the entrywise $(1, X)$ offset schedule to rank-$r$ Gram matrices $G = B^\dagger B$ ($r \in \{1,2,3,4\}$) recovered $G \bmod \varpi_k^{3d_k+4}$ on all invertible fixtures (and separated conjugate twins where the baseline plus first offset collided), while explicit singular fixtures demonstrated that distinct unitary classes can share a Gram matrix modulo $\varpi_k^m$.

On split norm-$q^2$ shells, the Gaussian shells ($k=2$, $q=109$ and $q=17$, $12$ modes) reproduced exact ranks $5, 9, 12$ on one line and $9, 12, 12$ on two lines at depths $e = 1,2,3$. On $\mathbb{Z}[\zeta_8]$ at $q=17$ ($80$ chosen representatives from $10$ ideal products and $8$ torsion rotations), two conjugate embeddings at depth $e=2$ achieve full rank $80$ (nullity $0$), whereas a single embedding at depth $e=3$ leaves $8$ blind modes (rank $72$):

| Depth $e$ | $t=1$ Rank (Nullity) | $t=2$ Rank (Nullity) | $t=3$ Rank (Nullity) | $t=4$ Rank (Nullity) |
| ---: | ---: | ---: | ---: | ---: |
| $1$ | $17\ (63)$ | $33\ (47)$ | $49\ (31)$ | $57\ (23)$ |
| $2$ | $57\ (23)$ | $80\ (0)$ | $80\ (0)$ | $80\ (0)$ |
| $3$ | $72\ (8)$ | $80\ (0)$ | $80\ (0)$ | $80\ (0)$ |

---

## 5. Iwasawa-Invariant and Non-Galois Immunity Boundaries

The local mechanisms in Sections 2--4 exploit two global features of power-of-two cyclotomic rings: trivial $2$-primary class-group obstructions in the $\mathbb{Z}_2$-Iwasawa tower, and a Galois tower of quadratic extensions containing $\zeta_4$. To quantify what changes when a cryptographic ring leaves this regime, we evaluate exact relative class numbers

$$
h^-(M) = Q_M w_M \prod_{\chi \text{ odd}} \left(-\frac{1}{2} B_{1,\chi^*}\right),
\qquad
B_{1,\chi^*} = \frac{1}{f_\chi} \sum_{a=1}^{f_\chi} a \chi^*(a),
$$

in exact rational cyclotomic quotients (cross-checked independently in PARI/GP), alongside Frobenius cycle-type certificates for non-Galois NTRU Prime trinomials $f_p(X) = X^p - X - 1$.

### Theorem 5.1 (Iwasawa and Non-Galois Separation)

1. **Trivial dyadic tower vs. irregular and composite conductors:** For $M \in \{4, 8, 16, 32, 64\}$, $h^-(M) \in \{1, 1, 1, 1, 17\}$ satisfies $v_2(h^-(M)) = 0$ (consistent with Weber's all-level theorem $\lambda_2 = \mu_2 = 0$). By contrast, for irregular primes $p \in \{37, 59, 67\}$, $v_p(h^-(p)) = 1$ ($\lambda_p^- \ge 1$) with Stickelberger eigenvalue valuation $1$ on the $\omega^{1-2j}$ eigenspaces at irregular indices $2j \in \{32, 44, 58\}$. At conductor $M = 108$, $h^-(108) = 19$ ($Q_{108} = 2$), and the unique odd mod-$19$ Stickelberger character has kernel $\{1, 53\}$.
2. **Non-Galois NTRU Prime obstruction:** For $f_p(X) = X^p - X - 1$ with $p \in \{7, 11, 13, 17\}$, the exact discriminant is
   $$
   \operatorname{disc}(f_p) = (-1)^{p(p-1)/2}\bigl(p^p - (p-1)^{p-1}\bigr),
   $$
   $f_p$ is irreducible over $\mathbb{Q}$, $\operatorname{Gal}(f_p/\mathbb{Q}) \cong S_p$, the root field $\mathbb{Q}[X]/(f_p)$ has no quadratic subfield, and its only roots of unity are $\pm 1$.

**Proof.** The relative class numbers and Stickelberger actions follow from exact arithmetic over $\mathbb{Q}(\zeta_{\mathrm{ord}})$. For $f_p(X) = X^p - X - 1$, irreducibility and prime degree $p$ imply that $\operatorname{Gal}(f_p/\mathbb{Q})$ acts primitively on the $p$ roots. Sampling Frobenius factorizations modulo the first $50$ unramified primes yields an explicit element whose power is a transposition (at first witness primes $3, 2, 19, 53$ for $p = 7, 11, 13, 17$), which by Jordan's theorem proves $\operatorname{Gal}(f_p/\mathbb{Q}) \cong S_p$. Because $p$ is odd, $\mathbb{Q}[X]/(f_p)$ contains no quadratic subfield and no non-real root of unity. $\square$

| Conductor $M$ | $h^-(M)$ | Base $p$ | $v_p(h^-)$ | Iwasawa / Stickelberger Structure |
| ---: | ---: | ---: | ---: | --- |
| $4, 8, 16, 32, 64$ | $1, 1, 1, 1, 17$ | $2$ | $0$ | $\lambda_2 = \mu_2 = 0$ (Weber's theorem) |
| $37$ | $37$ | $37$ | $1$ | $\lambda_{37}^- \ge 1$; irregular index $32$; $v_{37}(\theta) = 1$ |
| $59$ | $41{,}241$ | $59$ | $1$ | $\lambda_{59}^- \ge 1$; irregular index $44$; $v_{59}(\theta) = 1$ |
| $67$ | $853{,}513$ | $67$ | $1$ | $\lambda_{67}^- \ge 1$; irregular index $58$; $v_{67}(\theta) = 1$ |
| $108$ | $19$ | $19$ | $1$ | $v_{109}(h^-) = 0$; unique odd mod-$19$ char. $\ker = \{1, 53\}$ |

---

## 6. Relative-Return Coherent Overlaps on Ideal Quotients

Even when single-copy measurements are completely flat, relative phase between two quantum evolutions can expose an ideal divisor. Let $\mathfrak{I} = \mathfrak{q}_1 \mathfrak{q}_2 \subset R_k$ be a squarefree split ideal of odd norm $N = q_1 q_2$ so that $R_k/\mathfrak{I} \cong \mathbb{Z}/N\mathbb{Z}$. On $\mathcal{H} = \ell^2(\mathbb{Z}/N\mathbb{Z})$, define the finite metaplectic unitary $U = \mathcal{F}^\dagger \widehat{L}^{-1} \mathcal{F} \widehat{L}$ lifting $C = \left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$, where $\widehat{L}|x\rangle = \omega^{x^2/2}|x\rangle$, $\omega = e^{2\pi i/N}$, and $1/2 = (N+1)/2 \bmod N$. Put $|\psi_t\rangle = U^t |0\rangle$.

### Theorem 6.1 (Relative-Return Coherent Overlap)

For any odd modulus $N$ and ticks $s, t \in \mathbb{Z}$, the single-copy position distribution of $|\psi_t\rangle$ is uniform on the $N/g_t$ multiples of $g_t = \gcd(N, F_{2t})$, while the two-state coherent overlap satisfies

$$
|\langle \psi_s | \psi_t \rangle|^2 = |\langle 0 | U^{t-s} | 0 \rangle|^2 = \frac{\gcd(N, F_{2(t-s)})}{N}.
$$

In particular, whenever $g_s = g_t = 1$ and $g_{t-s} \in \{q_1, q_2\}$, both individual position marginals are uniform ($1/N$ on every site), whereas a SWAP test measures $|\langle \psi_s | \psi_t \rangle|^2 = g_{t-s}/N$ with acceptance probability $(1 + g_{t-s}/N)/2$. Position dephasing collapses the Hilbert--Schmidt overlap to $1/N$ and trace distance to $0$.

**Proof.** By Weyl covariance, $U^t D(0,m) U^{-t} = D(b_t m, d_t m)$ where $b_t = (C^t)_{12} = F_{2t}$ and $d_t = (C^t)_{22}$. Expanding $|0\rangle\langle 0| = N^{-1}\sum_m D(0,m)$, a diagonal entry $\langle z| D(b_t m, d_t m) |z\rangle$ is nonzero only when $b_t m \equiv 0 \pmod N$, i.e., $m$ is a multiple of $N/g_t$. Since $\det C^t = 1$, $d_t$ is invertible modulo $g_t$, so summing the character gives $g_t/N$ when $g_t \mid z$ and $0$ otherwise. Unitarity gives $|\langle \psi_s | \psi_t \rangle|^2 = |\langle 0 | U^{t-s} | 0 \rangle|^2 = g_{t-s}/N$. $\square$

| Ideal Quotient ($N$) | Ticks $(s,t)$ | $\gcd(N, F_{2(t-s)})$ | Exact Overlap | Residual |
| --- | --- | ---: | ---: | ---: |
| $\mathbb{Z}/403\mathbb{Z}$ ($13 \cdot 31$) | $(1, 8)$ | $13$ | $1/31$ | $5.55 \times 10^{-17}$ |
| $\mathbb{Z}[i]/((17,X-4)(29,X-12))$ ($493$) | $(1, 8)$ | $29$ | $1/17$ | $1.60 \times 10^{-16}$ |
| $\mathbb{Z}[\zeta_8]/((17,X-2)(41,X-3))$ ($697$) | $(2, 11)$ | $17$ | $1/41$ | $1.21 \times 10^{-16}$ |

All six endpoint marginals agree with the uniform distribution to within $1.74 \times 10^{-17}$ per site. At $N=403$, position dephasing gives Hilbert--Schmidt overlap $1/403$ and trace distance $7.95 \times 10^{-16}$ (exact $0$).

---

## 7. Implications for Cyclotomic Quantum Lattice Algorithms

The results in Sections 2--6 provide a modular diagnostic lens for evaluating quantum algorithms on integral lattices and small-rank module lattices over power-of-two cyclotomic rings (including forthcoming quasi-polynomial reductions currently under discussion in the post-quantum cryptography community):

1. **Quantum readout bottlenecks (Theorems 2.1 and 6.1):** Where single-copy quantum Fourier sampling on quadratic-phase or coset states suffers exponential $2^{-m}$ collapse or flat uniform marginals, two-copy coherent linearization via $\zeta_4 = X^{n/2}$ and relative-return SWAP-test overlaps provide exact, constructive readout upgrades.
2. **Small-rank ceilings (Theorem 3.1):** The sharp center-parity split between $\mathrm{SL}_2(\mathbb{Z}/2^e\mathbb{Z})$ (which expands to $C_2 \times C_2$ with a hidden central half-turn) and $\mathrm{SL}_3(\mathbb{Z}/2^e\mathbb{Z})$ (trivial center at all depths), together with the ramified lifting threshold $m_0(k) = 2^{k-1}+1$, identifies exact non-abelian congruence invariants that distinguish rank-$2$ module lattices from higher-rank modules.
3. **Ring-selection immunity (Theorem 5.1):** Any reduction relying on the pure quadratic $\mathbb{Z}_2$-tower or trivial $2$-primary Iwasawa invariants ($\lambda_2 = \mu_2 = 0$) faces provable algebraic obstructions when moving to irregular-prime cyclotomic conductors ($\lambda_p^- \ge 1$) or non-Galois NTRU Prime rings ($\operatorname{Gal} \cong S_p$, no quadratic subfield, roots of unity $\{\pm 1\}$).

---

## 8. Reproducibility and Verification Ledger

All numerical, symbolic, and state-vector results are produced by a self-contained Python suite (`cyclotomic-observer-suite/`, managed via `uv` with `numpy`, `scipy`, and `sympy`) containing five independent experiment modules (`exp1_two_copy_phase.py` through `exp5_relative_overlap.py`) and a master runner `run_all.py`.

Running `uv run python run_all.py` exits with status `0`: all **154 mechanics checks** and all **5 specification assertions** pass with zero discrepancies. The archived `original-specification/SUMMARY.md` preserves the initial exploratory run and the three sharper mathematical refinements it uncovered (single-layer $\Gamma_m/\Gamma_{m+1}$ squaring isomorphism, two-offset $(h, Xh)$ quadrature recovery, and the exact odd-degree trinomial discriminant). An independent clean-room replay reproduced all five JSON receipts byte for byte, and an independent PARI/GP computation verified all nine relative class numbers and Hasse unit indices in Section 5.

## References

1. Y. C. Eldar and G. D. Forney. *On quantum detection and the square-root measurement*. IEEE Transactions on Information Theory 47(3), 858--872 (2001).
2. L. C. Washington. *Introduction to Cyclotomic Fields*, 2nd ed. Graduate Texts in Mathematics 83, Springer (1997).
3. H. Weber. *Lehrbuch der Algebra*, Vol. 2, Vieweg (1899).
4. H. Osada. *The Galois groups of the polynomials $X^n + aX^l + b$*. Journal of Number Theory 25(2), 230--238 (1987).
5. J. H. Hannay and M. V. Berry. *Quantization of linear maps on a torus---Fresnel diffraction by a periodic grating*. Physica D 1(3), 267--290 (1980).