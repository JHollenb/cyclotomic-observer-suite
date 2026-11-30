---
title: "Seeing What Single Measurements Miss in Post-Quantum Rings"
subtitle: "Two-copy quantum phase linearization, rank-2 vs. rank-3 congruence towers, and why power-of-two cyclotomics are uniquely transparent"
author: "Jacob Hollenbeck"
type: blog
category: research
date: 2026-11-30
status: complete
tags: [post-quantum-cryptography, quantum-algorithms, cyclotomic-rings, iwasawa-theory, ML-KEM, ML-DSA, Falcon, NTRU-Prime, observer-geometry]
related:
  - "[[cyclotomic_observer_geometry]]"
  - "[[gaussian-and-golden-observer-geometry109]]"
  - "[[icosahedral-and-poincare]]"
---

# Seeing What Single Measurements Miss in Post-Quantum Rings

Modern post-quantum cryptography—the math designed to keep the internet secure once large quantum computers exist—relies heavily on one specific family of number systems: **power-of-two cyclotomic rings**, written $R_k = \mathbb{Z}[\zeta_{2^k}]$ and their modular versions $R_q = \mathbb{Z}_q[X]/(X^n+1)$. NIST's flagship standards **ML-KEM** (key encapsulation), **ML-DSA** (signatures), and **Falcon** all live inside these rings.

Why did cryptographers choose them? Because they are fast, clean, and packed with symmetry. You can multiply polynomials in $O(n \log n)$ time using the Number Theoretic Transform (NTT), and the ring splits neatly into independent slots.

But in mathematics and quantum mechanics, **symmetry is a double-edged sword**. The exact same symmetry that makes a ring fast to compute on can either hide information from a naive measurement—or give a clever quantum observer a shortcut to recover it.

In our new paper and 154-check verification suite, we asked a concrete question about these rings: **what does a single measurement miss, what companion measurement brings it back, and where do the ring's own algebraic obstructions stop recovery cold?**

---

## 1. The Two-Copy Quantum Trick: From $10^{-155}$ to $99.3\%$

Suppose a quantum computer encodes an unknown secret $j \in R_q$ into a **quadratic phase** across a uniform superposition:

$$
|\psi_j\rangle = \frac{1}{\sqrt{|R_q|}} \sum_{u \in R_q} \exp\!\left(\frac{2\pi i}{q}\operatorname{Tr}(j u^2)\right) |u\rangle.
$$

If you only get **one copy** of $|\psi_j\rangle$, you are in trouble. Squaring $u$ erases signs ($u^2 = (-u)^2$), so half of all possible phase labels never appear in each of the ring's $m$ Chinese Remainder Theorem (CRT) slots. Even the mathematically optimal quantum measurement (the Pretty Good Measurement) only succeeds with probability roughly $1/2$ per slot—meaning across $m$ slots, single-copy success collapses exponentially as $2^{-m}$.

* On **ML-KEM** ($m = 128$ slots), single-copy success is **$2.94 \times 10^{-39}$**.
* On **ML-DSA** ($m = 256$ slots), it is **$8.64 \times 10^{-78}$**.
* On **Falcon-512** ($m = 512$ slots), it is **$7.72 \times 10^{-155}$**.

Now suppose you get **two copies**, $|\psi_j\rangle \otimes |\psi_j\rangle$. The joint phase is $j(u^2 + v^2)$. Here is where power-of-two cyclotomics do something special: because $n = 2^k \ge 4$, the element $\zeta_4 = X^{n/2}$ satisfies $\zeta_4^2 = -1$ *natively inside the ring*, for every odd prime $q$. That lets us apply an invertible linear change of variables:

$$
(u, v) \longmapsto (a, b) = (u + \zeta_4 v,\; u - \zeta_4 v), \qquad u^2 + v^2 = ab.
$$

Because the determinant $-2\zeta_4$ is a unit for odd $q$, this map is a bijection. It turns a folded quadratic sum into a flat bilinear product $ab$, which hits every nonzero label equally ($Q-1$ times) and $0$ exactly $2Q-1$ times. Plugging those counts into the optimal measurement formula gives an exact closed form for any even number of copies $c = 2r$:

$$
P_{2r}(\mathbb{F}_Q) = \frac{\left(\sqrt{1 + (Q-1)Q^{-r}} + (Q-1)\sqrt{1 - Q^{-r}}\right)^2}{Q^2}, \qquad P_{2r}(R_q) = P_{2r}(\mathbb{F}_Q)^m.
$$

With just **two copies**, the exponential collapse vanishes completely:
* **ML-KEM:** $2.94 \times 10^{-39} \longrightarrow \mathbf{0.999998}$
* **ML-DSA:** $8.64 \times 10^{-78} \longrightarrow \mathbf{0.999995}$
* **Falcon-512:** $7.72 \times 10^{-155} \longrightarrow \mathbf{0.992877}$ (and $1 - 6.9 \times 10^{-11}$ with four copies).

Our controls also show the exact boundary of this trick: over dyadic (power-of-two modulus) rings like $\mathbb{Z}_8[X]/(X^4+1)$, $-2\zeta_4$ is no longer invertible, the linear map develops a $16$-element kernel, and two-copy recovery stalls.

---

## 2. Why Rank 2 and Rank 3 Behave Differently ($\mathrm{SL}_2$ vs. $\mathrm{SL}_3$)

Standardized lattice schemes don't just use single ring elements (rank $1$); they use **module lattices** of rank $r = 2, 3, 4,\dots$, where basis transformations live in $\mathrm{SL}_r$. When you inspect the $2$-adic congruence tower $\mathrm{SL}_r(\mathbb{Z}/2^e\mathbb{Z})$, a sharp **rank-parity split** appears:

* **In rank $2$:** The center $Z(\mathrm{SL}_2(\mathbb{Z}/2^e\mathbb{Z})) = \{uI_2 : u^2 \equiv 1 \pmod{2^e}\}$ expands to **$C_2 \times C_2$** for all $e \ge 3$. Beyond $-I$, it contains a **hidden central half-turn** $z_e = (1+2^{e-1})I$ that looks like the identity projectively but flips the top bit of every odd coordinate. For example, the golden matrix $C = \left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$ hits this exact half-turn at tick $t_e = 3 \cdot 2^{e-3}$ across every tested depth.
* **In rank $3$:** Because $(\mathbb{Z}/2^e\mathbb{Z})^\times$ is a $2$-group, $u^3 \equiv 1 \pmod{2^e}$ has only one solution: $u = 1$. The center is **trivial at every depth**, and no central half-turn exists.

Moving up into the ramified cyclotomic ring $R_k = \mathbb{Z}[\zeta_{2^k}]$ with uniformizer $\varpi_k = 1 - \zeta_{2^k}$ (where $(2) = (\varpi_k)^{d_k}$ and $d_k = 2^{k-1}$), squaring a congruence matrix $(I + \varpi_k^m A)^2 = I + 2\varpi_k^m A + \varpi_k^{2m} A^2$ collides the linear and quadratic terms whenever $2m \le m + d_k$. Clean, uniform additive lifting only begins at the exact threshold

$$
m_0(k) = d_k + 1 = 2^{k-1} + 1 \qquad (3, 5, 9 \text{ for } k = 2, 3, 4),
$$

above which squaring maps each single adjacent graded layer $\Gamma_m/\Gamma_{m+1}$ isomorphically to $\Gamma_{m+d_k}/\Gamma_{m+d_k+1}$.

---

## 3. Norm Descent Needs Two Offsets, and Conjugate Embeddings Beat Precision

Power-of-two cyclotomics form a pure chain of quadratic extensions $K_k / K_{k-1}$. Stepping down the tower uses the relative norm $N(x) = x\tau_k(x)$, where $\tau_k(\zeta_{2^k}) = -\zeta_{2^k}$. Because $N(-x) = N(x)$, the norm erases orientation.

In our initial hypothesis, we expected a single displaced read $B_h(x) = N(x+h) - N(x) - N(h) = \operatorname{Tr}_{K_k/K_{k-1}}(x\tau_k(h))$ to recover the missing sign. **The experiment proved us wrong—and uncovered a cleaner law.** Across $192$ scalar test rows, $B_h(x)$ vanished identically in $36$ rows whenever $x\tau_k(h)$ was $\tau_k$-odd.

The exact repair is a **two-offset quadrature pair** $(h, Xh)$. Writing $x\tau_k(h) = a + Xb$ over $R_{k-1}$:

$$
B_h(x) = 2a, \qquad B_{Xh}(x) = -2X^2 b.
$$

Together, they recover $x$ (and invertible rank $1$–$4$ Gram matrices $G = B^\dagger B$) with zero residual across all $192$ rows.

A parallel lesson appeared on split Fourier shells: on the $80$-mode norm-$17^2$ shell of $\mathbb{Z}[\zeta_8]$, increasing $17$-adic precision to depth $e = 3$ on a single embedding still leaves $8$ modes blind (rank $72$). Adding just **one Galois-conjugate embedding** at depth $e = 2$ resolves all $80$ modes (rank $80$, nullity $0$). In observer geometry, a new algebraic perspective beats brute-force precision.

---

## 4. The Global Immunity Boundary: Iwasawa Invariants & NTRU Prime

Why are power-of-two cyclotomics so unusually cooperative? Globally, Weber's theorem guarantees that their $2$-primary class-group invariants vanish at every level ($\lambda_2 = \mu_2 = 0$): our exact rational cyclotomic computations confirm $h^-(2^k) = 1, 1, 1, 1, 17$ for $2^k \le 64$ (all odd, $v_2 = 0$).

To see what breaks that transparency, we ran two exact controls (cross-checked in PARI/GP):
1. **Irregular primes ($p = 37, 59, 67$) and conductor $108$:** Here $p \mid h^-(p)$ ($\lambda_p^- \ge 1$), and the Stickelberger element carries a nontrivial $p$-adic obstruction on the irregular eigenspaces ($2j = 32, 44, 58$). At conductor $108$, $h^-(108) = 19$ with a unique odd mod-$19$ Stickelberger character of kernel $\{1, 53\}$.
2. **NTRU Prime ($X^p - X - 1$ for $p = 7, 11, 13, 17$):** We proved via irreducibility and Frobenius cycle-type transpositions that $\operatorname{Gal}(f_p/\mathbb{Q}) \cong S_p$ (the full symmetric group), with exact discriminant $(-1)^{p(p-1)/2}(p^p - (p-1)^{p-1})$. Its root field has **no quadratic subfield** and **no roots of unity other than $\pm 1$**—simultaneously stripping away the dyadic norm tower and the native $\zeta_4$ phase splitter.

---

## 5. Relative-Return SWAP Overlaps on Ideal Quotients

Finally, we tested what happens when two quantum evolutions $|\psi_s\rangle = U^s|0\rangle$ and $|\psi_t\rangle = U^t|0\rangle$ on a split cyclotomic ideal quotient $R_k/\mathfrak{I} \cong \mathbb{Z}/N\mathbb{Z}$ each look completely flat (uniform $1/N$ position probabilities). By Weyl covariance, their coherent SWAP-test overlap is

$$
|\langle \psi_s | \psi_t \rangle|^2 = \frac{\gcd(N, F_{2(t-s)})}{N}.
$$

Full complex state-vector simulations at $N = 403$, $\mathbb{Z}[i]$ norm $493 = 17 \cdot 29$, and $\mathbb{Z}[\zeta_8]$ norm $697 = 17 \cdot 41$ all confirmed flat single-copy marginals (error $< 1.8 \times 10^{-17}$) alongside exact coherent overlaps of $1/31$, $1/17$, and $1/41$ (error $< 1.6 \times 10^{-16}$)—which vanish immediately under position dephasing.

---

## How It Was Built & Verified

Every theorem in the paper is backed by a self-contained Python suite (`cyclotomic-observer-suite/`, managed with `uv`, `numpy`, `scipy`, and `sympy`). Running `uv run python run_all.py` executes **154 mechanics checks** and **5 specification assertions** with exit code `0`. A clean-room replay reproduced all five JSON receipts byte for byte, and PARI/GP independently verified all nine relative class numbers.

Crucially, we preserved `original-specification/SUMMARY.md`—the first run that caught three subtle bugs in our initial prompt (the single-layer vs. $d$-layer quotient size, the $36/192$ single-trace vanishing rows, and a sign typo in the trinomial discriminant). Treating failed assertions as mathematical discoveries rather than hiding them is what made the final theorems airtight.

---

## What This Means for Technology and Science

* **For Post-Quantum Cryptography (Technology):** As the cryptography community scrutinizes whether power-of-two cyclotomic structure introduces new quantum algorithmic leverage—especially for small-rank module lattices—this work provides both sides of the ledger. On the **quantum-readout side**, it shows that single-copy exponential blindness ($2^{-m}$) is not a permanent wall when $\zeta_4$ is natively present: two-copy coherent measurements and SWAP-test overlaps can recover phase structure that single-copy sampling erases. On the **defensive side**, it gives a concrete, verifiable algebraic contrast showing why non-Galois rings like **NTRU Prime** ($\operatorname{Gal} \cong S_p$) and irregular-prime towers ($\lambda_p^- \ge 1$) lack the exact symmetries that power-of-two descents exploit.
* **For Quantum Information & Number Theory (Science):** It bridges abstract Iwasawa theory and non-abelian congruence towers ($\mathrm{SL}_r$) with concrete quantum-state discrimination (PGM and SWAP-test overlaps), showing that classical number-theoretic invariants—like $2$-adic center parity and wild ramification thresholds—directly govern what quantum observers can distinguish.
* **For Research Methodology:** It demonstrates a reproducible, falsifiable workflow for AI-assisted mathematical discovery: pairing symbolic proofs with deterministic JSON receipts, explicit negative controls, and archived discrepancy logs so every claim is auditable down to the last bit.