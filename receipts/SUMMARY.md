# Cyclotomic Observer-Geometry and Iwasawa-Obstruction Suite

| Receipt | Mechanics | Failed specification checks |
| --- | --- | --- |
| [exp1_two_copy_phase](exp1_two_copy_phase.json) | PASS | 0 |
| [exp2_slr_congruence_tower](exp2_slr_congruence_tower.json) | PASS | 0 |
| [exp3_dyadic_descent](exp3_dyadic_descent.json) | PASS | 0 |
| [exp4_iwasawa_obstruction](exp4_iwasawa_obstruction.json) | PASS | 0 |
| [exp5_relative_overlap](exp5_relative_overlap.json) | PASS | 0 |

The [original specification results](original-specification/SUMMARY.md) preserve the first run and its three discrepancies.

## Specification checks

| Assertion | Status |
| --- | --- |
| For m >= d+1, squaring identifies Gamma_m/Gamma_(m+1) with Gamma_(m+d)/Gamma_(m+d+1) | PASS |
| Two displaced reads at (h, Xh) recover the signed scalar x exactly | PASS |
| disc(X^p-X-1) equals (-1)^(p(p-1)/2) times (p^p-(p-1)^(p-1)) | PASS |
| all requested Frobenius witnesses found for every degree | PASS |
| full conductor-108 Stickelberger element has a unique zero character | PASS |

All recorded checks passed.

## 1. Two-copy quadratic phase

| Ring | Copies | Success (50 significant digits) | PGM residual |
| --- | --- | --- | --- |
| F₁₀₉ | 1 | `0.50380734489826565653316912568088943628360614111108` | 1.11e-16 |
| F₁₀₉ | 2 | `0.99843019216640909746499563369724001571908740106045` | 9.99e-16 |
| Z₅[X]/(X⁴+1) | 1 | `0.26698488457533331076346118651452654526955132993339` | 5.55e-17 |
| Z₅[X]/(X⁴+1) | 2 | `0.98648528279548765795309567641814078767644419748847` | 2.66e-15 |
| Z₁₇[X]/(X⁴+1) | 1 | `0.075773888741689167058298715774206068846871374800772` | CRT product |
| Z₁₇[X]/(X⁴+1) | 2 | `0.96093892417628876013144877930369074239346781059063` | CRT product |
| Z₁₇[X]/(X⁴+1) | 4 | `0.99981325186042785747684270166364737947739920054205` | CRT product |

The two CRT slots verify all 390,625 pairs in the product ring. The map has 390,625 distinct outputs.

| Ring | CRT slots | Slot size | P₁ | P₂ | P₄ |
| --- | --- | --- | --- | --- | --- |
| ML-KEM | 128 | 11082241 | `2.9387639960196258948761385901873286732107572764606e-39` | `0.99999801833348850203638007610240955794545828602527` | `0.99999999999999999997648921399299721060441879139038` |
| ML-DSA | 256 | 8380417 | `8.6363871073238344487888017129402533404665651121303e-78` | `0.99999475890759635716012785115473149977936603019111` | `0.99999999999999999989126158238840980957852589756910` |
| Falcon-512 | 512 | 12289 | `7.7202548391451906682421535193039656394893625123435e-155` | `0.99287731979262032799934116106134065468542472267970` | `0.99999999993103840005584382311505592472175552770916` |

The dyadic map has kernel size **16**. The determinant reduces to zero modulo 2.

| q in Zq[X]/(X²+1) | Copies | Native trace success (exact) | Faithful character success (exact) |
| --- | --- | --- | --- |
| 4 | 1 | 1/8 | 1/4 |
| 4 | 2 | 1/8 | (8 + 24*sqrt(2))**2/4096 |
| 8 | 1 | 1/16 | 1/8 |
| 8 | 2 | (32 + 96*sqrt(2))**2/262144 | (16 + 224*sqrt(2))**2/262144 |

The F₇ two-copy counts are `[1, 8, 8, 8, 8, 8, 8]` and P₂ is `(1 + 12*sqrt(2))**2/343`. The quadratic sum is onto over F₇ and its homogeneous form has no linear factor there.

## 2. Special linear congruence towers

| p | r | Center sizes at e=1…6 | Scalar generating sets at e=1…6 |
| --- | --- | --- | --- |
| 2 | 2 | 1, 2, 4, 4, 4, 4 | ∅ / 3 / 7, 5 / 15, 9 / 31, 17 / 63, 33 |
| 2 | 3 | 1, 1, 1, 1, 1, 1 | ∅ / ∅ / ∅ / ∅ / ∅ / ∅ |
| 2 | 4 | 1, 2, 4, 8, 8, 8 | ∅ / 3 / 7, 3 / 15, 3 / 31, 7 / 63, 15 |
| 109 | 2 | 2, 2, 2, 2, 2, 2 | 108 / 11880 / 1295028 / 141158160 / 15386239548 / 1677100110840 |
| 109 | 3 | 3, 3, 3, 3, 3, 3 | 63 / 499 / 202476 / 83084332 / 4317829162 / 604381171573 |
| 109 | 4 | 4, 4, 4, 4, 4, 4 | 33 / 6137 / 1122951 / 100840184 / 12805074674 / 1505270310927 |

| Matrix and prime | e | Projective orders | Matrix orders | Projective return scalars |
| --- | --- | --- | --- | --- |
| golden_2 | 3, 4, 5, 6, 7 | 3, 6, 12, 24, 48 | 6, 12, 24, 48, 96 | 5, 9, 17, 33, 65 |
| embedded_golden_2 | 1, 2, 3, 4, 5, 6 | 3, 3, 6, 12, 24, 48 | 3, 3, 6, 12, 24, 48 | 1, 1, 1, 1, 1, 1 |
| companion_2 | 1, 2, 3, 4, 5, 6 | 7, 14, 28, 56, 112, 224 | 7, 14, 28, 56, 112, 224 | 1, 1, 1, 1, 1, 1 |
| golden_109 | 1, 2, 3 | 27, 2943, 320787 | 54, 5886, 641574 | 108, 11880, 1295028 |
| embedded_golden_109 | 1, 2, 3 | 54, 5886, 641574 | 54, 5886, 641574 | 1, 1, 1 |
| companion_109 | 1, 2, 3 | 3997, 435673, 47488357 | 11991, 1307019, 142465071 | 63, 499, 202476 |

| k | r | Ramification degree d | Squaring threshold | One layer size | d-layer quotient size |
| --- | --- | --- | --- | --- | --- |
| 2 | 2 | 2 | 3 | 8 | 64 |
| 2 | 3 | 2 | 3 | 256 | 65536 |
| 3 | 2 | 4 | 5 | 8 | 4096 |
| 3 | 3 | 4 | 5 | 256 | 4294967296 |
| 4 | 2 | 8 | 9 | 8 | 16777216 |
| 4 | 3 | 8 | 9 | 256 | 18446744073709551616 |

All 8 trace-zero binary matrices obey both dyadic squaring formulas. The mod-8 check covers 64 determinant-one lifts.

From m=d+1 onward, squaring induces a linear isomorphism between **adjacent** graded layers at m and m+d. The quotient from level m to level m+d has d layers. Its order is 2^(d(r²−1)).

## 3. Dyadic norm descent and shell ranks

| k | q | e | Modes | Ranks as embeddings are added | Nullities as embeddings are added |
| --- | --- | --- | --- | --- | --- |
| 2 | 109 | 1 | 12 | 5, 9 | 7, 3 |
| 2 | 109 | 2 | 12 | 9, 12 | 3, 0 |
| 2 | 109 | 3 | 12 | 12, 12 | 0, 0 |
| 2 | 17 | 1 | 12 | 5, 9 | 7, 3 |
| 2 | 17 | 2 | 12 | 9, 12 | 3, 0 |
| 2 | 17 | 3 | 12 | 12, 12 | 0, 0 |
| 3 | 17 | 1 | 80 | 17, 33, 49, 57 | 63, 47, 31, 23 |
| 3 | 17 | 2 | 80 | 57, 80, 80, 80 | 23, 0, 0, 0 |
| 3 | 17 | 3 | 80 | 72, 80, 80, 80 | 8, 0, 0, 0 |

| k | e | s | Trace ideal valuation downstairs | Observed finite valuations | Zero reads |
| --- | --- | --- | --- | --- | --- |
| 2 | 1 | 1 | 2 | 2 | 4 |
| 2 | 1 | 2 | 2 | 2 | 0 |
| 2 | 2 | 1 | 2 | 2 | 0 |
| 2 | 2 | 2 | 3 | 3 | 4 |
| 2 | 3 | 1 | 3 | 3 | 4 |
| 2 | 3 | 2 | 3 | 3 | 0 |
| 3 | 1 | 1 | 3 | 3 | 4 |
| 3 | 1 | 2 | 3 | 3 | 0 |
| 3 | 2 | 1 | 3 | 3 | 0 |
| 3 | 2 | 2 | 4 | 4 | 4 |
| 3 | 3 | 1 | 4 | 4, 5 | 0 |
| 3 | 3 | 2 | 4 | 4 | 0 |
| 4 | 1 | 1 | 5 | 5 | 4 |
| 4 | 1 | 2 | 5 | 5 | 0 |
| 4 | 2 | 1 | 5 | 5 | 0 |
| 4 | 2 | 2 | 6 | 6 | 4 |
| 4 | 3 | 1 | 6 | 6, 9 | 0 |
| 4 | 3 | 2 | 6 | 6 | 0 |
| 5 | 1 | 1 | 9 | 9 | 4 |
| 5 | 1 | 2 | 9 | 9 | 0 |
| 5 | 2 | 1 | 9 | 9 | 0 |
| 5 | 2 | 2 | 10 | 10 | 4 |
| 5 | 3 | 1 | 10 | 10, 17 | 0 |
| 5 | 3 | 2 | 10 | 10 | 0 |

The relative norm has valuation e downstairs. The displaced read has minimum valuation ⌊(e+s+d)/2⌋ downstairs across the tested units. The two offsets h and Xh recover the original signed input exactly.

For invertible square B, the entrywise Gram-read experiment uses offsets 1 and X. Two suffice at the declared finite precision, and the baseline plus the first offset fails on the reported conjugate twins. At k=2, r=1, the baseline alone recovers the invertible Gaussian Gram at the declared precision. The singular examples exhibit distinct unitary classes with the same Gram modulo the target ideal.

The ζ₈ experiment uses 80 chosen representatives (ten ideal products, each with eight torsion rotations). The field also has infinite-order units, so an unrestricted shell of elements of norm 17² is infinite.

## 4. Iwasawa and non-Galois controls

| Conductor | h⁻ | p | vₚ(h⁻) | Iwasawa or base-prime result |
| --- | --- | --- | --- | --- |
| 4 | 1 | 2 | 0 | λ₂=μ₂=0 by Weber |
| 8 | 1 | 2 | 0 | λ₂=μ₂=0 by Weber |
| 16 | 1 | 2 | 0 | λ₂=μ₂=0 by Weber |
| 32 | 1 | 2 | 0 | λ₂=μ₂=0 by Weber |
| 64 | 17 | 2 | 0 | λ₂=μ₂=0 by Weber |
| 37 | 37 | 37 | 1 | λ⁻≥1 |
| 59 | 41241 | 59 | 1 | λ⁻≥1 |
| 67 | 853513 | 67 | 1 | λ⁻≥1 |
| 108 | 19 | 19 | 1 | v₁₀₉(h⁻)=0 |

The dyadic all-level statement uses Weber's theorem. The five measured levels give exact finite checks. [Weber’s proof and all-level statement](https://web.math.princeton.edu/~kk2703/kallal_weber.pdf)

| p | Irregular index | ω exponent | Stickelberger eigenvalue mod p⁴ | vₚ |
| --- | --- | --- | --- | --- |
| 37 | 32 | -31 | 1169977 | 1 |
| 59 | 44 | -43 | 2935663 | 1 |
| 67 | 58 | -57 | 10879125 | 1 |

At conductor 108 the unique odd character with zero Stickelberger action modulo 19 has kernel {1, 53}. The receipt includes its values on all 36 units.

| Degree | Exact discriminant | First transposition witness prime | First p-cycle prime | First (p−1)-cycle prime | Primes where X²+1 divides the reduction |
| --- | --- | --- | --- | --- | --- |
| 7 | -776887 | 3 | 2 | 5 | ∅ |
| 11 | -275311670611 | 2 | 7 | 17 | ∅ |
| 13 | 293959006143997 | 19 | 3 | 11 | ∅ |
| 17 | 808793517812627212561 | 53 | 3 | 61 | ∅ |

The transposition is extracted by powering the sampled Frobenius when needed. Irreducibility and prime degree make the action primitive, so a transposition suffices to prove Sₚ. The root fields have no quadratic subfield and their only roots of unity are ±1. Each splitting field contains its quadratic discriminant subfield. [Osada’s Galois group result](https://tohoku.repo.nii.ac.jp/records/107899)

The exact odd-degree discriminant is (−1)^(p(p−1)/2) · (p^p − (p−1)^(p−1)).

## 5. Relative-return overlap

| N | Ticks | Relative gcd | Exact overlap | Computed overlap | Overlap residual | Maximum endpoint marginal residual |
| --- | --- | --- | --- | --- | --- | --- |
| 403 | (1, 8) | 13 | 1/31 | 0.032258064516129087 | 5.55e-17 | 1.39e-17 |
| 493 | (1, 8) | 29 | 1/17 | 0.058823529411764545 | 1.6e-16 | 1.73e-17 |
| 697 | (2, 11) | 17 | 1/41 | 0.024390243902439147 | 1.21e-16 | 1.58e-17 |

At N=403 the dephased Hilbert–Schmidt overlap is `0.0024813895781637674` (exactly 1/403). The trace distance is `7.95e-16` (exactly 0).
