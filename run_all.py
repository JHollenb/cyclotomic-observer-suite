"""Run every experiment, write its JSON, and render the Markdown summary."""

import argparse
import traceback

import exp1_two_copy_phase as exp1
import exp2_slr_congruence_tower as exp2
import exp3_dyadic_descent as exp3
import exp4_iwasawa_obstruction as exp4
import exp5_relative_overlap as exp5
import exp6_bridge1_gram_linearization as exp6
import exp7_bridge2_cdw_obstructions as exp7
import exp8_bridge3_qpe_lag_acquisition as exp8
import exp9_maximal_real_tower as exp9
from common import RECEIPTS, result, write_receipt

EXPERIMENTS = (exp1, exp2, exp3, exp4, exp5, exp6, exp7, exp8, exp9)
PAPER1 = ("https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/"
          "lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf")


def table(headers, rows):
    lines = ["| " + " | ".join(headers) + " |",
             "| " + " | ".join("---" for _ in headers) + " |"]
    lines.extend("| " + " | ".join(map(str, row)) + " |" for row in rows)
    return "\n".join(lines)


def seq(values):
    return ", ".join(map(str, values))


def decimal(row, key):
    return f"`{row[key]['decimal_50']}`"


def phase_summary(receipt):
    m = receipt["measured"]
    rows = []
    for label, specimen in (("A","F₁₀₉"),("B","Z₅[X]/(X⁴+1)"),("C","Z₁₇[X]/(X⁴+1)")):
        for copies,row in m[label].items():
            residual = receipt["residuals"][f"{label}/{copies}"]
            rows.append((specimen, copies, decimal(row, "direct_product_success" if label=="C" else "success"),
                         f"{residual['pgm']:.3g}" if "pgm" in residual else "CRT product"))
    large = [(name, m[name]["crt_factors"], m[name]["slot_size"],
              *(decimal(m[name],f"P{c}") for c in (1,2,4)))
             for name in ("ML-KEM","ML-DSA","Falcon-512")]
    controls = [(q,c, m[f"Z{q}"][str(c)]["native_trace_success"]["expression"],
                 m[f"Z{q}"][str(c)]["faithful_coefficient_character_success"]["expression"])
                for q in (4,8) for c in (1,2)]
    return [
        "## 1. Two-copy quadratic phase",
        table(["Ring", "Copies", "Success (50 significant digits)", "PGM residual"],rows),
        f"The two CRT slots verify all {m['B_CRT']['ring_pairs']:,} pairs in the product ring. "
        f"The map has {m['B_CRT']['ring_image_size']:,} distinct outputs.",
        table(["Ring", "CRT slots", "Slot size", "P₁", "P₂", "P₄"],large),
        f"The dyadic map has kernel size **{m['dyadic_map']['kernel_size']}**. The determinant reduces to zero modulo 2.",
        table(["q in Zq[X]/(X²+1)", "Copies", "Native trace success (exact)", "Faithful character success (exact)"],controls),
        f"The F₇ two-copy counts are `{m['F7']['phase_counts']}` and P₂ is "
        f"`{m['F7']['success']['expression']}`. The quadratic sum is onto over F₇ and its homogeneous form has no linear factor there.",
    ]


def tower_summary(receipt):
    m = receipt["measured"]
    centers = [(p,r,seq(row["size"] for row in m["centers"][f"{p}/{r}"]),
                " / ".join(seq(row["generators"]) or "∅" for row in m["centers"][f"{p}/{r}"]))
               for p in (2,109) for r in (2,3,4)]
    orders = [(label,seq(row["e"] for row in rows),seq(row["projective_order"] for row in rows),
               seq(row["matrix_order"] for row in rows),seq(row["central_scalar"] for row in rows))
              for label,rows in m["orders"].items()]
    layers = [(k,r,row["d"],row["threshold"],row["one_layer_size"],row["d_layer_quotient_size"])
              for label,row in m["ramified"].items() for k,r in [label.split("/")]]
    adjoint = m["paper1_adjoint_group"]
    adjoint_rows = [(rank,row["ambient_size"],row["integral_isometry_count"],row["hidden_size"],row["order_two_count"],
                     max(row["residuals"].values())) for rank,row in adjoint.items()]
    return [
        "## 2. Special linear congruence towers",
        table(["p", "r", "Center sizes at e=1…6", "Scalar generating sets at e=1…6"],centers),
        table(["Matrix and prime", "e", "Projective orders", "Matrix orders", "Projective return scalars"],orders),
        table(["k", "r", "Ramification degree d", "Squaring threshold", "One layer size", "d-layer quotient size"],layers),
        f"All {len(m['dyadic_lifts'])} trace-zero binary matrices obey both dyadic squaring formulas. "
        f"The mod-8 check covers {sum(row['SL2_lifts_mod_8'] for row in m['dyadic_lifts'])} determinant-one lifts.",
        "From m=d+1 onward, squaring induces a linear isomorphism between **adjacent** graded layers at m and m+d. "
        "The quotient from level m to level m+d has d layers. Its order is 2^(d(r²−1)).",
        "### Adjoint 2-group",
        table(["Fixture","Ambient Γ size","Integral isometries","Hidden subgroup size",
               "Order-two elements","Maximum exact residual"],adjoint_rows),
        f"The rank-two residual compares the four x-classes modulo 4 with Example 2.7, including the identity. "
        f"All integral h in the hidden subgroup square to I. The full ambient Γ is nonabelian in both fixtures. "
        f"[Paper 1, Definitions and results in §2]({PAPER1})",
    ]


def descent_summary(receipt):
    m = receipt["measured"]
    shell_rows = []
    trace_rows = []
    for name,data in m["shells"].items():
        for e,level in data["levels"].items():
            rows = level["ranks"]
            shell_rows.append((*name.split("/"),e,len(data["modes"]),
                               seq(row["rank"] for row in rows),seq(row["nullity"] for row in rows)))
    for k,rows in m["scalar"].items():
        for e,s in ((1,1),(1,2),(2,1),(2,2),(3,1),(3,2)):
            arm = [row for row in rows if row["e"]==e and row["s"]==s]
            values = sorted({row["first_read_valuation"] for row in arm if row["first_read_valuation"] is not None})
            trace_rows.append((k,e,s,arm[0]["trace_ideal_lower_bound"],seq(values),sum(not row["first_read_sign_sensitive"] for row in arm)))
    return [
        "## 3. Dyadic norm descent and shell ranks",
        table(["k", "q", "e", "Modes", "Ranks as embeddings are added", "Nullities as embeddings are added"],shell_rows),
        table(["k", "e", "s", "Trace ideal valuation downstairs", "Observed finite valuations", "Zero reads"],trace_rows),
        "The relative norm has valuation e downstairs. The displaced read has minimum valuation "
        "⌊(e+s+d)/2⌋ downstairs across the tested units. The two offsets h and Xh recover the original signed input exactly.",
        "For invertible square B, the entrywise Gram-read experiment uses offsets 1 and X. "
        "Two suffice at the declared finite precision, and the baseline plus the first offset fails on the reported conjugate twins. "
        "At k=2, r=1, the baseline alone recovers the invertible Gaussian Gram at the declared precision. "
        "The singular examples exhibit distinct unitary classes with the same Gram modulo the target ideal.",
        "The ζ₈ experiment uses 80 chosen representatives (ten ideal products, each with eight torsion rotations). "
        "The field also has infinite-order units, so an unrestricted shell of elements of norm 17² is infinite.",
    ]


def iwasawa_summary(receipt):
    m = receipt["measured"]
    h_rows = []
    for conductor in (4,8,16,32,64,37,59,67,108):
        row = m["class_numbers"][conductor]
        conclusion = "λ₂=μ₂=0 by Weber" if conductor in (4,8,16,32,64) else (
            "λ⁻≥1" if conductor in (37,59,67) else f"v₁₀₉(h⁻)={row['v_109']}")
        h_rows.append((conductor,row["h_minus"],row["prime"],row["v_p"],conclusion))
    irregular_rows = [(p,k,row["eigenspace_exponent"],row["action_mod_p4"],row["valuation"])
                      for p,data in m["irregular"].items()
                      for k,row in data["stickelberger_actions"].items()]
    ntru_rows = [(p,row["discriminant"],
        *(next(iter(row["witness_primes"][w]),"∅") for w in ("transposition","p_cycle","p_minus_1_cycle")),
        seq(row["x2_plus_1_divides_reduction_at"]) or "∅")
        for p,row in m["ntru"].items()]
    stability = m["paper1_non_semistable_control"]
    return [
        "## 4. Iwasawa and non-Galois controls",
        table(["Conductor", "h⁻", "p", "vₚ(h⁻)", "Iwasawa or base-prime result"],h_rows),
        "The dyadic all-level statement uses Weber's theorem. The five measured levels give exact finite checks. "
        "[Weber’s proof and all-level statement](https://web.math.princeton.edu/~kk2703/kallal_weber.pdf)",
        table(["p","Irregular index","ω exponent","Stickelberger eigenvalue mod p⁴","vₚ"],irregular_rows),
        "At conductor 108 the unique odd character with zero Stickelberger action modulo 19 has kernel {1, 53}. "
        "The receipt includes its values on all 36 units.",
        table(["Degree", "Exact discriminant", "First transposition witness prime",
               "First p-cycle prime", "First (p−1)-cycle prime", "Primes where X²+1 divides the reduction"],ntru_rows),
        "The transposition is extracted by powering the sampled Frobenius when needed. Irreducibility and prime degree "
        "make the action primitive, so a transposition suffices to prove Sₚ. The root fields have no quadratic subfield "
        "and their only roots of unity are ±1. Each splitting field contains its quadratic discriminant subfield. "
        "[Osada’s Galois group result](https://tohoku.repo.nii.ac.jp/records/107899)",
        "The exact odd-degree discriminant is (−1)^(p(p−1)/2) · (p^p − (p−1)^(p−1)).",
        "### Non-semistable canonical embedding",
        f"The two basis norm squares are {seq(stability['basis_norm_squared'])}. The whole lattice has normalized "
        f"determinant {stability['whole_normalized_determinant']} and the unique shortest line has normalized "
        f"determinant {stability['line_normalized_determinant']}. Multiplication by √−5 sends 1 outside that line. "
        f"The cyclotomic controls have irreducible isometric generator actions. "
        f"[Paper 1, §10.3]({PAPER1})",
    ]


def overlap_summary(receipt):
    rows = []
    for n,row in receipt["measured"].items():
        s,t = row["ticks"]
        errors = receipt["residuals"][n]
        rows.append((n,f"({s}, {t})",row["divisors"][t-s],row["overlap_exact_prediction"],
                     f"{row['overlap']:.17g}",f"{errors['overlap_error']:.3g}",
                     f"{max(errors['position_max_errors']):.3g}"))
    ctrl = receipt["measured"]["403"]
    return [
        "## 5. Relative-return overlap",
        table(["N", "Ticks","Relative gcd","Exact overlap","Computed overlap","Overlap residual",
               "Maximum endpoint marginal residual"], rows),
        f"At N=403 the dephased Hilbert–Schmidt overlap is `{ctrl['dephased_hilbert_schmidt_overlap']:.17g}` "
        f"(exactly 1/403). The trace distance is `{ctrl['dephased_trace_distance']:.3g}` (exactly 0).",
    ]


def gram_bridge_summary(receipt):
    measured, residuals = receipt["measured"], receipt["residuals"]
    rows = [(name, f"{row['full_dimension']:,}", row["additive_image_size"],
             row["recovery"]["kernel_size"], f"{residuals[name]['single_copy_probability']:.3g}",
             f"{residuals[name]['two_copy_vector']:.3g}", residuals[name]["exact_gram"])
            for name,row in measured.items() if "recovery" in row]
    negative = measured["real_control"]
    toy = measured["paper1_class_state_toy"]
    hermitian_controls = [(name, f"{row['identical_copy_control']['vector_residual']:.6g}")
                          for name,row in measured.items() if "identical_copy_control" in row]
    return [
        "## 6. Gram phase-state linearization",
        table(["Case (type/q/n/r)", "Two-copy dimension", "Image size", "Kernel size",
               "Single-copy probability residual", "Graph vector residual", "Exact matrix residual"],rows),
        "The two-copy simulation covers every coordinate in each case. It processes batches of fixed-output first-register rows.",
        table(["Hermitian control", "Identical-copy distance from target graph"],hermitian_controls),
        f"The real-amplitude control retains {negative['conditional_entropy_bits']:.6f} bits of conditional entropy, "
        f"with a weighted mean largest conditional probability of {negative['weighted_max_conditional_probability']:.6f}.",
        "The measured graph recovers modular phase-form coefficients. An application to lattice isomorphism requires an input reduction and its own resource analysis.",
        "### Class-state-style control",
        f"The Gaussian toy retains {toy['class_entropy_bits']:.6f} bits of conditional entropy. The phase control "
        f"has {toy['phase_entropy_bits']:.3g} bits and a graph mass residual of {toy['phase_graph_mass_residual']:.3g}. "
        f"The exact tagged witness has {toy['exact_witness']['pre_fft_row_nonzeros']} nonzero amplitudes in a "
        f"{toy['exact_witness']['row_width']}-entry pre-Fourier row, ruling out a single Fourier character. "
        f"The odd-modulus toy retains a squared-norm tag and fixed auxiliary T. "
        f"[Paper 1, Definition 3.4]({PAPER1})",
    ]


def stickelberger_bridge_summary(receipt):
    measured = receipt["measured"]
    rows = [(m, len(r["minus_basis_representatives"]),r["index"],r["index_valuation"],
             seq(d for d in r["smith_diagonal"] if d>1) or "trivial",
             r["shortest_reduced_basis_vector_squared"],f"{r['hermite_ratio']:.6f}")
            for m,r in measured["minus_lattices"].items()]
    fibers = [(r,seq(measured["projective_fibers"][f"{r}/{e}"]["distinct_lifts"] for e in (2,3,4,5)),
               seq(len(measured["projective_fibers"][f"{r}/{e}"]["gram_preserving_center_scalars"]) for e in (2,3,4,5)))
              for r in (2,3,4)]
    return [
        "## 7. Stickelberger indices and scalar lift fibers",
        table(["Conductor","Minus rank","Index","Tower-prime valuation","Nontrivial Smith factors",
               "Shortest LLL basis vector squared","Hermite ratio"],rows),
        table(["Rank","Projective fiber sizes, e=2…5","Gram-preserving central scalars, e=2…5"],fibers),
        "Every rank-two projective point was checked against the explicit scalar lifts. The rank-three center is trivial, "
        "and an explicit noncentral orthogonal multiplier still gives a Gram collision.",
        "The coefficient-lattice index benchmarks the class-relation algebra used in CDW. CDW uses short relations "
        "to obtain a close principal multiple. CDPR uses the log-unit lattice for generator shortening. "
        "PHS studies approximate Ideal-SVP with field-dependent preprocessing. The measured determinant and basis norms "
        "give no estimate of the log-unit covering radius, approximation factor, or pipeline cost. "
        "[CDW](https://ir.cwi.nl/pub/25520/885.pdf) · "
        "[CDPR](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf) · [PHS](https://eprint.iacr.org/2019/215)",
    ]


def lag_bridge_summary(receipt):
    measured = receipt["measured"]
    rows = [(N,r["matrix_order"],seq(sorted({w["gcd"] for h in r["factor_hits"] for w in h["witnesses"]})),
             f"{r['peak_mass']:.6f}",f"{r['factor_revealing_pair_mass']:.6f}",
             f"{r['order_consistent_pair_mass']:.6f}",f"{r['nearest_only_pair_mass']:.6f}",
             f"{r['conditional_factor_pair_mass']:.6f}",r["classical_random_lag_probability"])
            for N,r in measured.items()]
    controls = [(N,f"{receipt['residuals'][N]['unread_dephasing']:.3g}",
                 f"{r['probability_amplitude_spectrum_raw_mass']:.6f}",f"{r['probability_amplitude_dc']:.6f}")
                for N,r in measured.items()]
    return [
        "## 8. Metaplectic history peak differences",
        table(["N","Exact matrix order","Recovered factors","Top-20 mass","Factor pair mass",
               "Order-consistent pair mass","Nearest-only pair mass","Pair success given both in top 20","Random-lag hit rate"],rows),
        "The acquisition function uses only the spectrum and N. It tries the nearest bounded denominator and continued-fraction "
        "convergents, plus quotients by the fixed trial primes 2, 3, 5, 7, and 11 when they divide a denominator. "
        "The verified gcd certifies each factor. "
        "The pair mass is unconditional for two independent spectral draws. Testing several denominator candidates per pair "
        "and testing a single random classical lag have different costs.",
        table(["N","Unread position dephasing max error","Probability-amplitude surrogate raw mass",
               "Normalized surrogate DC probability"],controls),
        "A trace-preserving channel on the unread position register leaves the tick statistics invariant. The FFT of "
        "position probabilities produces the distinct surrogate reported here. Sequential propagation and the finite peak search "
        "establish witness recovery on these fixtures. They measure no quantum circuit complexity or asymptotic success rate.",
    ]


def real_tower_summary(receipt):
    rows = [
        (N, f"`{row['polynomial']}`",seq(row["trace_gram"][j][j] for j in range(N)),
         row["norm_2_minus_theta"],seq(row["ideal_smith_diagonal"]),
         len(receipt["residuals"][N]["quadrature"]),
         sum(error!="0" for error in receipt["residuals"][N]["quadrature"]))
        for N,row in receipt["measured"].items()
    ]
    return [
        "## 9. Maximal real subfield tower",
        table(["N","Chebyshev polynomial","Normalized trace diagonal","Uniformizer norm",
               "Ideal Smith diagonal","Quadrature cases","Nonzero recovery residuals"],rows),
        "The normalized trace basis and its dual agree exactly. The quotient by (2−θ₁) is F₂, and "
        "multiplying two trace-dual elements by 4 gives an integral element.",
        f"The two real-field offsets h and θ₁h recover x exactly. A fixed-field h has the τ-odd line as its "
        f"one-read kernel. For general h, the kernel is h times that line. These are displaced-norm checks on "
        f"the real fields used in Part 3. [Paper 1, Definition 15.1, Lemmas 15.2–15.3, and §23]({PAPER1})",
    ]


def write_summary(receipts):
    sections = [phase_summary,tower_summary,descent_summary,iwasawa_summary,overlap_summary,
                gram_bridge_summary,stickelberger_bridge_summary,lag_bridge_summary,real_tower_summary]
    blocks = ["# Cyclotomic Observer-Geometry and Iwasawa-Obstruction Suite"]
    statuses, failures, assertions = [], [], []
    for module,formatter in zip(EXPERIMENTS,sections):
        receipt = receipts[module.NAME]
        failed_mechanics = [key for key,value in receipt["mechanics_checks"].items() if not value]
        specification = receipt.get("specification_assertions",{})
        failed_spec = [key for key,value in specification.items() if not value]
        statuses.append((f"[{module.NAME}]({module.NAME}.json)",
                          "PASS" if receipt["mechanics_pass"] else "FAIL",len(failed_spec)))
        failures.extend(f"- **{module.NAME}** · {key}" for key in failed_mechanics+failed_spec)
        assertions.extend((name, "PASS" if passed else "FAIL") for name,passed in specification.items())
        if "exception" not in receipt:
            blocks.extend(formatter(receipt))
    blocks[1:1] = [
        "## Bridge results at a glance",
        *bridge_highlights(receipts),
        table(["Receipt", "Mechanics", "Failed specification checks"],statuses),
        "The [original specification results](original-specification/SUMMARY.md) preserve the first run and its three discrepancies.",
        "## Specification checks",
        table(["Assertion", "Status"],assertions),
        "\n".join(failures) if failures else "All recorded checks passed.",
    ]
    path = RECEIPTS / "SUMMARY.md"
    temporary = path.with_suffix(".md.tmp")
    temporary.write_text("\n\n".join(blocks)+"\n",encoding="utf-8")
    temporary.replace(path)


def bridge_highlights(receipts):
    gram, stickelberger, lag = (receipts[module.NAME] for module in (exp6,exp7,exp8))
    lines = []
    if "exception" not in gram:
        cases = [row for row in gram["measured"].values() if "recovery" in row]
        largest = max(row["full_dimension"] for row in cases)
        worst = max(row["graph"]["vector_residual"] for row in cases)
        recovered = sum(row["recovery"]["exact_matrix_residual"]==0
                        and row["recovery"]["exact_kernel_residual"]==0 for row in cases)
        lines.append(
            f"**Gram readout.** Exact modular matrix and kernel recovery in {recovered} of {len(cases)} fixtures. "
            f"The largest replay used {largest:,} coordinates. The maximum graph residual was {worst:.3g}. "
            "The input is a supplied quadratic-phase state."
        )
    if "exception" not in stickelberger:
        index = stickelberger["measured"]["minus_lattices"]
        lines.append(
            f"**Stickelberger obstruction.** The minus index is {index[64]['index']} at conductor 64 and "
            f"{index[37]['index']} at conductor 37. These are exact class-relation indices in the group-ring "
            "coefficient lattice. Rank three removes the central projective ambiguity and retains a noncentral Gram collision."
        )
    if "exception" not in lag:
        measured = lag["measured"]
        masses = seq(f"{row['factor_revealing_pair_mass']:.2%}" for row in measured.values())
        error = max(row["unread_dephasing"] for row in lag["residuals"].values())
        lines.append(
            f"**Lag acquisition.** Factor-revealing masses for two independent spectral draws were {masses} "
            f"at moduli {seq(measured)}, respectively. The finite replay measures spectral witness recovery. "
            f"Unread position dephasing changed the tick spectrum by at most {error:.3g}."
        )
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mechanics-only", action="store_true",
                        help="Report discrepancies in receipts while using only mechanics for the exit code.")
    args = parser.parse_args()
    receipts = {}
    failed_mechanics = failed_specification = False
    for module in EXPERIMENTS:
        try:
            receipt = module.run()
        except Exception as error:
            traceback.print_exc()
            receipt = result({}, {}, {}, {}, {"experiment completed":False},
                             exception={"type":type(error).__name__,"message":str(error)})
        write_receipt(module.NAME,receipt)
        receipts[module.NAME] = receipt
        spec_pass = all(receipt.get("specification_assertions",{}).values())
        failed_mechanics |= not receipt["mechanics_pass"]
        failed_specification |= not spec_pass
        mechanics_label = "PASS" if receipt["mechanics_pass"] else "FAIL"
        spec_label = "PASS" if spec_pass else "FAIL"
        print(f"{module.NAME}  mechanics {mechanics_label}  specification {spec_label}")
    write_summary(receipts)
    return int(failed_mechanics or (failed_specification and not args.mechanics_only))


if __name__=="__main__":
    raise SystemExit(main())
