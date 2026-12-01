---
title: "Seeing What Single Measurements Miss in Post-Quantum Rings"
subtitle: "Two-copy Gram linearization, maximal-real towers, QPE lag acquisition, and a direct audit against Anthropic's four lattice papers"
author: "Jacob Hollenbeck"
type: blog
category: research
date: 2026-11-30
status: complete
tags: [post-quantum-cryptography, quantum-algorithms, cyclotomic-rings, iwasawa-theory, ML-KEM, ML-DSA, Falcon, NTRU-Prime, observer-geometry, anthropic]
related:
  - "[[cyclotomic_observer_geometry]]"
  - "[[gaussian-and-golden-observer-geometry109]]"
  - "[[icosahedral-and-poincare]]"
---

# Seeing What Single Measurements Miss in Post-Quantum Rings

A single measurement can hide a pattern that a second, carefully chosen measurement reveals. We ran nine experiments to see when that works in the mathematical rings used by post-quantum cryptography. The experiments use prepared states and small arithmetic examples to show exactly what each measurement can recover. Deployed encryption is outside their scope.

Modern post-quantum cryptography—the math designed to keep the internet secure once large quantum computers exist—relies heavily on **power-of-two cyclotomic rings**, written $R_k = \mathbb{Z}[\zeta_{2^k}]$ and $R_q = \mathbb{Z}_q[X]/(X^n+1)$. NIST's standards **ML-KEM**, **ML-DSA**, and **Falcon** all live here because these rings are fast, clean, and packed with symmetry.

Today (November 30, 2026), Anthropic put those exact rings in the global spotlight by releasing **four Lean 4–formalized papers on lattice cryptography** (`anthropics/formal-math`, PR #66)—headlined by a 283-page "galactic" quasi-polynomial quantum algorithm for integral lattices and small-rank module lattices over power-of-two cyclotomic rings.

We built and ran a **nine-experiment verification suite** (`cyclotomic-observer-suite/`) asking a foundational question: **what does a single measurement miss in power-of-two cyclotomic rings, what companion measurement brings it back, and where do the ring's own algebraic obstructions stop recovery cold?** After reading Anthropic's four PDFs, we added a ninth experiment and three targeted extensions to test our constructions directly against their proofs.

---

## 1. Two-Copy Linearization: From $10^{-155}$ to Exact Gram-Matrix Recovery (`exp1`, `exp6`)

Suppose a quantum computer encodes an unknown secret $j \in R_q$ into a **quadratic phase**:

$$
|\psi_j\rangle = \frac{1}{\sqrt{|R_q|}} \sum_{u \in R_q} \exp\!\left(\frac{2\pi i}{q}\operatorname{Tr}(j u^2)\right) |u\rangle.
$$

With **one copy**, squaring erases signs and drops half of all phase labels in each of the ring's $m$ CRT slots, collapsing optimal recovery exponentially as $2^{-m}$: **$2.94 \times 10^{-39}$ (ML-KEM)**, **$8.64 \times 10^{-78}$ (ML-DSA)**, and **$7.72 \times 10^{-155}$ (Falcon-512)**. With **two copies**, the ring's native $\zeta_4 = X^{n/2}$ ($\zeta_4^2 = -1$) linearizes $u^2 + v^2 = (u + \zeta_4 v)(u - \zeta_4 v)$, jumping recovery to **$0.999998$ (ML-KEM)**, **$0.999995$ (ML-DSA)**, and **$0.992877$ (Falcon-512)**.

Lifting this to **rank-$r$ lattice Gram matrices** $Q = B^T B \in \operatorname{Sym}_r(R_q)$ turns a flat single-copy QFT into an exact **linear graph state** $|R_q|^{-r/2}\sum_a |a\rangle |Qa\rangle$, verified across all 7 symmetric and Hermitian fixtures down to a **$4.30 \times 10^{-16}$ residual on a 43,046,721-coordinate state**.

**The class-state boundary.** Paper 1's class state (Definition 3.4) uses real positive Gaussian amplitudes and orthogonal tags. A real-amplitude Regev-style Gaussian control retains **$2.958$ bits** of conditional entropy under the two-copy transform. An odd-modulus ($q=5$) real-Gaussian tagged toy models the amplitude and tag structure and retains **$4.383$ bits**, compared with **$1.82 \times 10^{-30}$ bits** for the quadratic-phase control. Paper 1's class state uses $2^\kappa$ precision, and its copy cost is a separate question.

---

## 2. Dyadic Congruence Towers & Paper 1's Adjoint $2$-Group (`exp2`, `exp7`)

In $\mathrm{SL}_r(\mathbb{Z}/2^e\mathbb{Z})$, a sharp **rank-parity split** separates rank $2$ from rank $3$:
* **Rank $2$:** The center expands to **$C_2 \times C_2$** for $e \ge 3$, containing the hidden central half-turn $z_e = (1+2^{e-1})I$.
* **Rank $3$:** The central/projective scalar fiber is **trivial at every depth** (though noncentral orthogonal multipliers in $\mathrm{SO}_3$ still preserve $M^T M$).
* **Paper 1 §2 Adjoint $2$-Group:** Paper 1 Part 1 builds its hidden-subgroup $2$-group $\Gamma = (\mathbb{Z}/2^{\kappa-1})^{r\times r}$ with $x*y = x+y+2xGy$, using the exact same $\Gamma(2) \to \Gamma(4)$ squaring collision $(1+2X)^2 - 1 = 4(X+X^2)$ and Minkowski's lemma to force involutions $h^2 = I$. Our `exp2` extension reproduces all **$4$ modulo-$4$ classes** of Paper 1 Example 2.7 ($|\Gamma|=256$) and all **$8$ classes** in a rank-$3$ control ($|\Gamma|=262{,}144$) with zero residual.

---

## 3. Quadrature Norm Descent & the Maximal Real Tower $\mathcal{O}_N$ (`exp3`, `exp9`)

Stepping down $K_k/K_{k-1}$ via the relative norm $N(x) = x\tau_k(x)$ erases orientation. A single displaced read vanishes on the $\tau_k$-odd fiber ($36/192$ rows), while the quadrature pair $(h, Xh)$ recovers $x$ and invertible Gram matrices with zero residual.

Reading Paper 1 Part 3 revealed that its module-lattice recursion doesn't work directly in $R_k$—it passes to the **maximal real subfield tower** $\mathcal{O}_N = \mathbb{Z}[\zeta_{4N} + \zeta_{4N}^{-1}]$ (`Definition 15.1`), which has **no $\zeta_4$**. In **`exp9`**, we verified Paper 1's exact orthogonal normalized trace basis (diagonal $1, 2, \dots, 2$), Chebyshev minimal polynomials, and prime $\mathfrak{p} = (2-\theta_1)$ of norm $2$ for $N = 2, 4, 8$—and proved that even without $\zeta_4$, the real quadrature pair **$(h, \theta_1 h)$** recovers arbitrary $x \in \mathcal{O}_N$ with **zero residual across all 68 test cases**.

---

## 4. Stickelberger Indices, Non-Galois NTRU Prime, and $\mathbb{Z}[\sqrt{-5}]$ (`exp4`, `exp7`)

* **Stickelberger class-relation indices (`exp7`):** $[\mathbb{Z}[G]^- : \mathcal{S}^-] = 1, 1, 1, 17$ at $m = 8, 16, 32, 64$ ($v_2 = 0$, Weber's $\lambda_2 = \mu_2 = 0$) vs. $1, 1, 3, 37$ at $m = 7, 11, 23, 37$ ($\lambda_{37}^- \ge 1$). (Note: Paper 1 Parts 2–3 use the $\mathcal{O}_N$ tower rather than Stickelberger ideals; these indices benchmark the CDW ideal-lattice pipeline.)
* **NTRU Prime (`exp4`):** Certified Galois group **$S_p$** for $X^p - X - 1$ ($p = 7, 11, 13, 17$), no quadratic subfield, and roots of unity $\{\pm 1\}$ only—explaining why Paper 1 §9.6 explicitly excludes NTRU Prime.
* **Non-semistable control (`exp4`):** Verified Paper 1 §10.3's counterexample $\mathbb{Z}[\sqrt{-5}]$: basis squared norms $(2, 10)$, $\operatorname{nd} = 20^{1/4} > \sqrt{2}$, and multiplication by $\sqrt{-5}$ pushes $1$ off the unique shortest line.

---

## 5. Relative-Return SWAP Overlaps & QPE Lag Acquisition (`exp5`, `exp8`)

On split cyclotomic ideal quotients $R_k/\mathfrak{I} \cong \mathbb{Z}/N\mathbb{Z}$, two metaplectic evolutions can have flat ($1/N$) single-copy marginals while a SWAP test exposes $\gcd(N, F_{2(t-s)})/N$. Taking **differences between pairs of tick-register QPE peaks** cancels any global Maslov phase and recovers proper factors from $N$ alone on all three fixtures ($403 \to 13, 31$; $493 \to 17, 29$; $697 \to 17, 41$), with unread position dephasing invariant to $5.21 \times 10^{-17}$.

---

## Reproducibility

Running `uv run python run_all.py` in `cyclotomic-observer-suite/` passes all **9 experiments** and every specification assertion with exit status `0` and byte-identical reruns.