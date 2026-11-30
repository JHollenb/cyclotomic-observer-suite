# Finite observer geometry in dyadic cyclotomic rings

*Manuscript draft*

## Abstract

We study five observables motivated by the base-109 and golden-map experiments. For a finite quadratic-phase ensemble, a native fourth root of unity turns a pair of squares into a product. The resulting formula predicts two-copy success probabilities of $0.999998018333$, $0.999994758908$, and $0.992877319793$ at the ML-KEM, ML-DSA, and Falcon-512 ring parameters. In the dyadic congruence tower, the golden matrix has a scalar half-turn in rank two. Over $\mathbb Z[\zeta_{2^k}]$, squaring identifies adjacent graded pieces separated by the ramification degree once the depth exceeds that degree. For relative norms, one displaced trace can erase orientation, while two offsets recover both relative coordinates. Conjugate Fourier lines recover the 12-mode Gaussian benchmark and resolve a chosen 80-mode octic shell at depth two. Exact character products give the relative class numbers of dyadic, irregular-prime, and conductor-108 controls. Finally, pairs of golden states with flat position marginals have nonuniform relative overlaps on three composite quotients. The experiments are calibrated to their observables and distinguish finite computation from the algebraic statements used to interpret it.

## 1. Setup and evidence

A read is a function of an arithmetic state, or a measurement of a quantum state. Its equivalence classes describe what the read erases. These experiments compare five concrete reads on fixed, reproducible inputs. The common motivation is the 109 observer geometry and the golden transfer matrix $C=\begin{pmatrix}2&1\\1&1\end{pmatrix}$. The inputs include complete small-ring enumerations, explicit matrices and torsion-unit orbits, exact character sums, and double-precision state vectors. Each experiment emits a receipt with inputs, predictions, measurements, and residuals. [Earlier 109 geometry](../research/papers/mathematics-of-hidden-information/gaussian-and-golden-observer-geometry109.md) · [Receipt index](receipts/SUMMARY.md)

## 2. Two-copy quadratic-phase discrimination

Let $q$ be an odd prime and $R=\mathbb F_q[X]/(X^n+1)$ for a power of two $n\ge4$. The clock ensemble has equal priors and state
$$
|\psi_j\rangle=|R|^{-1/2}\sum_{u\in R}\chi(ju^2)|u\rangle,\qquad
\chi(x)=e^{2\pi i\operatorname{Tr}_{R/\mathbb F_q}(x)/q}.
$$
For $c$ copies, let $w_\ell$ be the exact fraction of tuples whose square sum is $\ell$. Collect tuples with the same label into normalized, orthogonal fiber vectors. The $j$-th state in this basis has coordinates $\chi(j\ell)\sqrt{w_\ell}$, so character orthogonality gives state Gram eigenvalues $|R|w_\ell$. The equal-prior square-root measurement yields
$$
P_c=\frac{1}{|R|}\left(\sum_\ell\sqrt{w_\ell}\right)^2.
$$
For this abelian orbit the bound is also optimal. Averaging any measurement over the group gives a covariant measurement with the same success. Its representative positive operator has diagonal $1/|R|$ on the occupied characters. Positivity bounds the off-diagonal entries by $1/|R|$, and the rank-one representative of the square-root measurement attains that bound with the phases aligned.

Set $z=X^{n/2}$, so $z^2=-1$. The map $(u,v)\mapsto(u+zv,u-zv)$ is invertible, with determinant $-2z$. In each CRT field slot of size $Q$, the product distribution has mass $(2Q-1)/Q^2$ at zero and $(Q-1)/Q^2$ at any other value. Its $r$-fold convolution has nontrivial Fourier coefficient $Q^{-r}$, and the single-square distribution has one preimage at zero and two at each nonzero square. Thus
$$
P_1(\mathbb F_Q)=Q^{-2}\left(1+\frac{Q-1}{\sqrt2}\right)^2,\qquad
P_{2r}(\mathbb F_Q)=Q^{-2}\left(\sqrt{1+(Q-1)Q^{-r}}+(Q-1)\sqrt{1-Q^{-r}}\right)^2.
$$
For $m$ independent slots, $P_c(R)=P_c(\mathbb F_Q)^m$. The even-copy expression uses a square root of $-1$ in the slot.

| Input | CRT slots $m$ | Slot size $Q$ | $P_1$ | $P_2$ | Evidence |
| --- | ---: | ---: | ---: | ---: | --- |
| $\mathbb F_{109}$ | 1 | 109 | 0.503807344898 | 0.998430192166 | Full computational-basis Gram calculation |
| $n=4,q=5$ | 2 | 25 | 0.266984884575 | 0.986485282795 | Exact counts and isometric fiber Gram calculation |
| $n=4,q=17$ | 4 | 17 | 0.075773888742 | 0.960938924176 | One-slot enumeration and CRT product |
| ML-KEM $(256,3329)$ | 128 | 11,082,241 | $2.93876\times10^{-39}$ | 0.999998018333 | Exact slot formulas |
| ML-DSA $(256,8380417)$ | 256 | 8,380,417 | $8.63639\times10^{-78}$ | 0.999994758908 | Exact slot formulas |
| Falcon-512 $(512,12289)$ | 512 | 12,289 | $7.72025\times10^{-155}$ | 0.992877319793 | Exact slot formulas |

The two $q=5$ slots verify all $625^2$ input pairs through the CRT product, and the two-copy matrix residual is $2.66\times10^{-15}$. At 109, the two-copy full states have dimension $11{,}881$ per tick and the residual is $9.99\times10^{-16}$. The large-ring rows are ensemble calculations from public parameter values. Their probabilities are conditional on preparing the stipulated coherent tick states.

The controls distinguish the algebraic identity from the receiver’s observed coverage. Over $\mathbb F_7$, $u^2+v^2$ is a norm from a quadratic extension and is surjective, with counts $1$ at zero and $8$ elsewhere. In $\mathbb Z_8[X]/(X^4+1)$, the proposed linear map has a 16-element kernel. In the degree-two rings modulo 4 and 8, the native trace collapses labels in its radical, and the exact receiver probabilities differ from those obtained with a faithful coefficient character. [Phase receiver receipt](receipts/exp1_two_copy_phase.json)

## 3. Central returns and ramified congruence layers

The center of $\mathrm{SL}_r(\mathbb Z/p^e\mathbb Z)$ consists of scalars $uI_r$ with $u^r=1$. Commuting with all elementary transvections forces a matrix to be scalar. We enumerated the dyadic scalar roots for ranks $2,3,4$ and levels $1$ through $6$, obtaining center sizes $1,2,4,4,4,4$, $1,1,1,1,1,1$, and $1,2,4,8,8,8$, respectively. At 109, the cyclic unit group gives sizes $2,3,4$ at each tested depth.

At $p=2$, $C^3=I+4A$ with $A\equiv I\pmod2$. Squaring at level $m\ge2$ raises the leading level by one, so at depth $e\ge3$,
$$
C^{3\cdot 2^{e-3}}\equiv(1+2^{e-1})I\pmod{2^e}.
$$
For minimality, $C$ has order three modulo 2, and $C^3=8C-3I$. In $aI+bC$ with $a$ odd and $8\mid b$, squaring changes $b$ to $b(2a+3b)$, increasing its valuation by one. Odd powers preserve the valuation of $b$. Hence the first scalar return is at $3\cdot2^{e-3}$, and the first identity return is twice as late. These orders were checked through $e=7$. The dyadic rank-three controls $C\oplus[1]$ and the companion of $x^3-x^2-1$ have trivial scalar center at every tested level. The first lifting step differs from the stable regime: modulo 8, Cayley–Hamilton gives $(I+2A)^2\equiv I+4(A+\det(A)I)$ for trace-zero $A\bmod2$. The receipt checks eight binary matrices and 64 determinant-one lifts.

**Ramified squaring.** In the completion at $\pi=1-\zeta_{2^k}$, write $d=2^{k-1}$, $2=u\pi^d$ with $u$ a unit, and $\Gamma_m=\ker(\mathrm{SL}_r\to\mathrm{SL}_r\bmod\pi^m)$. Reducing the initial coefficient of $I+\pi^m A$ identifies $\Gamma_m/\Gamma_{m+1}$ with $\mathfrak{sl}_r(\mathbb F_2)$. The determinant differential is the trace. A trace-zero residue has a determinant-one lift since an arbitrary lift can be corrected at level $m+1$ with a diagonal unit. Now
$$
(I+\pi^m A)^2=I+u\pi^{m+d}A+\pi^{2m}A^2 .
$$
For $m\ge d+1$, squaring induces $\Gamma_m/\Gamma_{m+1}\to\Gamma_{m+d}/\Gamma_{m+d+1}$ by the invertible scalar $\bar u$. At $m=d$ both contributions enter the same layer. The product of opposite elementary transvections supplies a quadratic contribution at level $2m$ and was checked at 56 combinations of $k=2,3,4$, $r=2,3$, and $1\le m\le2d$. The thresholds are $3,5,9$. The longer quotient $\Gamma_m/\Gamma_{m+d}$ has $d$ filtration steps and order $2^{d(r^2-1)}$. [Congruence tower receipt](receipts/exp2_slr_congruence_tower.json)

## 4. Relative norm quadrature and Fourier shell ranks

Write $X=\zeta_{2^k}$ and $\tau(X)=-X$ for the automorphism over $K_{k-1}$. The norm $N(x)=x\tau(x)$ preserves the ambiguity $x\leftrightarrow -x$. The baseline-subtracted offset measurement is
$$
D_h(x)=N(x+h)-N(x)-N(h)=\operatorname{Tr}_{K_k/K_{k-1}}(x\tau(h)).
$$
If $x\tau(h)=a+Xb$, then
$$
(D_h(x),D_{Xh}(x))=(2a,-2X^2b).
$$
For nonzero known $h$, inverting these two coordinates and dividing by $\tau(h)$ recovers $x$ over the fraction field. A single read vanishes for $x=Xh$, since $X N(h)$ has zero trace. This gives a counterexample at every $k$, independently of the data.

The relative uniformizer has norm $\pi_{k-1}$, so a specimen of valuation $e$ has norm valuation $e$ downstairs. The relative different has upper valuation $d$, from the derivative $2X$ of the relative minimal polynomial. The trace ideal of upper depth $a$ has lower valuation $\lfloor(a+d)/2\rfloor$, by the trace duality of the different. At $a=e+s$, this gives the lower bound for the displaced read. The 192 scalar rows cover $k=2,3,4,5$, $e=1,2,3$, $s=1,2$, and eight torsion-unit pairs per panel. The first read vanishes in 36 rows, and the two-read reconstruction residual is zero in every row.

The matrix fixtures read relative norms entrywise on $G=B^\dagger B$ at the fixed offsets $1,X$. Two offsets reconstruct $G\bmod\pi^{3d+4}$ at the recorded lower-ring coefficient precisions. At $k=4,5$, the coefficient moduli round up the lower uniformizer precision to 20 and 40 digits. For invertible square $B$, equality of Gram matrices yields left unitary equivalence by $U=B'B^{-1}$. Conjugate twins give a collision for the baseline and first offset in 15 of the 16 fixtures. The Gaussian rank-one unit case permits recovery from the baseline. Singular fixtures with different unitary classes can have equal Grams modulo the target.

For the Fourier calculation, choose a generator for each split prime ideal and form the products of two generators, including repetitions. Rotate the products by torsion units. At each embedding root $\rho$ modulo $q^e$, the Fourier column of mode $v$ depends on the label $v(\rho)$. An invertible Fourier row transformation turns the measurement into integer incidence rows indexed by those labels, so stacking embedding rows gives exact rational ranks.

| Shell | Modes | Depth 1 ranks as embeddings are added | Depth 2 | Depth 3 |
| --- | ---: | --- | --- | --- |
| Gaussian, $q=109$ | 12 | $5,9$ | $9,12$ | $12,12$ |
| Gaussian, $q=17$ | 12 | $5,9$ | $9,12$ | $12,12$ |
| $\mathbb Z[\zeta_8]$, $q=17$ | 80 | $17,33,49,57$ | $57,80,80,80$ | $72,80,80,80$ |

The octic ranks describe the chosen finite family. The unrestricted norm shell contains infinitely many unit rotations. [Norm and shell receipt](receipts/exp3_dyadic_descent.json)

## 5. Class-number and non-Galois controls

For each conductor $M$, the calculation enumerates odd characters and computes the primitive generalized Bernoulli values $B_{1,\chi^\ast}=f_\chi^{-1}\sum_{a=1}^{f_\chi}a\chi^\ast(a)$. It evaluates $h^-(M)=Q_Mw_M\prod_{\chi\ {\rm odd}}(-B_{1,\chi^\ast}/2)$ exactly in a rational cyclotomic polynomial quotient. Here $Q_M$ is the Hasse unit index and $w_M$ is the order of the roots of unity.

| Conductors | $h^-$ | Primary behavior |
| --- | --- | --- |
| $4,8,16,32,64$ | $1,1,1,1,17$ | Each is odd. The all-level dyadic invariants $\lambda_2=\mu_2=0$ follow from Weber’s oddness theorem. |
| $37,59,67$ | $37,41241,853513$ | Each has $v_p(h^-)=1$ and one irregular index, respectively $32,44,58$. The minus invariant has $\lambda_p^-\ge1$. |
| $108$ | $19$ | There is one odd character with zero Stickelberger action modulo 19. Its kernel is $\{1,53\}$. |

For each irregular index $2j$, the Stickelberger eigenvalue $p^{-1}\sum_{a=1}^{p-1}a\,\omega(a)^{2j-1}$ has valuation one. Here $\omega$ is the Teichmüller character and the positive exponent comes from $\sigma_a^{-1}$ acting on the $\omega^{1-2j}$-eigenspace. The finite calculations use the supplied conductors. The dyadic all-level conclusion uses Weber’s theorem. [Weber’s proof](https://web.math.princeton.edu/~kk2703/kallal_weber.pdf)

For $f_p(X)=X^p-X-1$ at $p=7,11,13,17$, the exact discriminant is
$$
\operatorname{disc}(f_p)=(-1)^{p(p-1)/2}\left(p^p-(p-1)^{p-1}\right).
$$
Indeed $f_p'=pX^{p-1}-1$, and at a derivative root $\alpha$, $f_p(\alpha)=-1-(p-1)\alpha/p$. Taking the product over these roots in the resultant gives the stated difference. The first 50 unramified primes for each polynomial give factor degrees and hence Frobenius cycle types. At primes $3,2,19,53$, respectively, a suitable power of a Frobenius element is a transposition. The exact irreducibility checks give transitive actions of prime degree, hence primitive actions. In a primitive group containing a transposition, the graph formed by its conjugate transpositions is connected, and the edge transpositions generate $S_p$. The root field has odd prime degree and only the roots of unity $\pm1$. Its splitting field has a quadratic discriminant subfield. [Class-number and Galois receipt](receipts/exp4_iwasawa_obstruction.json)

## 6. Golden relative returns

On $\ell^2(\mathbb Z/N\mathbb Z)$ for odd $N$, use the unitary $U=\mathcal F^\dagger L^{-1}\mathcal F L$, where $L$ multiplies by $e^{2\pi i(2^{-1}x^2\bmod N)/N}$ and $\mathcal F$ is the orthonormal forward transform. For $|\psi_t\rangle=U^t|0\rangle$, the Weyl stabilizer obtained from the momentum-axis subgroup is parametrized by $(b_t z,d_t z)$, where $b_t=(C^t)_{12}=F_{2t}$ and $d_t=(C^t)_{22}$. If $g_t=\gcd(N,b_t)$, the diagonal members force support on multiples of $g_t$ because $\gcd(d_t,g_t)=1$. The translation members act transitively on that support, so every occupied site has probability $g_t/N$. Unitarity gives
$$
|\langle\psi_s|\psi_t\rangle|^2=
|\langle0|U^{t-s}|0\rangle|^2=
\frac{\gcd(N,F_{2(t-s)})}{N}.
$$

| Quotient size | Ticks | Relative gcd | Squared overlap | Absolute residual |
| ---: | --- | ---: | ---: | ---: |
| $403=13\cdot31$ | $1,8$ | 13 | $1/31$ | $5.55\times10^{-17}$ |
| $493=17\cdot29$, Gaussian split ideal | $1,8$ | 29 | $1/17$ | $1.60\times10^{-16}$ |
| $697=17\cdot41$, octic split ideal | $2,11$ | 17 | $1/41$ | $1.21\times10^{-16}$ |

The computation uses full complex vectors and evaluates the quantity measured by a SWAP test as an inner product. The two split quotients were constructed from supplied primes and chosen roots; their tick pairs were selected by an exact modular Fibonacci scan. Each endpoint position marginal agrees with uniform to $1.74\times10^{-17}$ per site. After position dephasing at $403$, the Hilbert–Schmidt overlap is $1/403$ and the trace distance is zero within numerical precision. The relative observable reveals the gcd at the supplied lag; tick acquisition has its own cost. [Relative overlap receipt](receipts/exp5_relative_overlap.json)

## 7. Comparison with Cyclotomic Quantum Lattice Algorithms

*Reserved for the Anthropic paper. Fill the paper-side entries from the PDF, with the version date and theorem or section numbers.*

| Comparison dimension | This manuscript | Anthropic paper result and source |
| --- | --- | --- |
| Ring, rank, and parameters | Power-of-two cyclotomic rings and finite quotients; ranges and controls in Sections 2–6 | Pending |
| Input and access model | Specified coherent clock states, exact arithmetic fixtures, and constructed quotient states | Pending |
| Output and success criterion | Discrimination, reconstruction, exact invariant, or overlap for the stated observable | Pending |
| Algorithmic resources | Count or CRT evaluation and classical replay; state preparation and end-to-end problem reduction are separate costs | Pending |
| Use of cyclotomic splitting or the dyadic tower | Product law, adjacent congruence layers, and relative trace coordinates proved above | Pending |
| Relation to the paper’s theorem | Test whether any construction is a shared subroutine under the same assumptions, and identify the additional steps needed for a reduction | Pending |

## 8. Reproducibility and limitations

Run `uv run python run_all.py` in the project directory. The corrected specification checks require the adjacent-layer squaring law on the ramified fixtures, zero two-offset scalar reconstruction residuals, and the exact minus-sign discriminant for the four trinomials. The six original artifacts preserve the initial failed predictions. The revised run uses the same measurements. On the original revision, an independent Astra replay reproduced all five JSON receipts and the summary byte for byte. PARI/GP independently reproduced the nine relative class numbers and unit indices. [Runner](run_all.py) · [Revised summary](receipts/SUMMARY.md) · [Original summary](receipts/original-specification/SUMMARY.md)

The finite outputs identify which signatures are visible under their particular read and which assumptions make recovery possible. The ingredients are a split product for the phase receiver, residue-graded squaring for the congruence tower, two independent trace coordinates for norm descent, character products for the global arithmetic control, and coherent access to a pair of golden states for relative returns. These assumptions keep the claims directly testable against the receipts.
