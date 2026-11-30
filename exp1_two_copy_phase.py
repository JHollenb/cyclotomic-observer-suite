"""Enumerate the phase spectrum and replay the square-root receiver."""

from collections import Counter
from itertools import product
from math import gcd, prod

import numpy as np
import sympy as sp
from scipy.linalg import eigh

from common import finish, negacyclic, result

NAME = "exp1_two_copy_phase"
TOL = 1e-14
X = sp.Symbol("X")


def add(a, b, q, sign=1):
    return tuple((x + sign*y) % q for x, y in zip(a, b))


def convolve(a, b, q):
    counts = Counter()
    for x, ax in a.items():
        for y, by in b.items():
            counts[add(x, y, q)] += ax * by
    return counts


def probabilities(counts, size, copies):
    multiplicities = Counter(counts.values())
    amplitude_sum = sum(multiplicity * sp.sqrt(weight)
                        for weight, multiplicity in multiplicities.items())
    return amplitude_sum**2 / size**(copies + 1)


def slot_probability(Q, copies):
    Q = sp.Integer(Q)
    if copies == 1:
        return ((1 + (Q-1)/sp.sqrt(2))/Q)**2
    decay = Q**(-(copies//2))
    return ((sp.sqrt(1 + (Q-1)*decay) + (Q-1)*sp.sqrt(1-decay))/Q)**2


def exact_probability(value):
    return {"expression": str(value), "decimal_50": str(sp.N(value, 50))}


def pgm(ticks, counts, q, elements, samples=None):
    n = len(elements[0])
    size = len(elements)
    j = np.array(elements, dtype=np.int64)
    j[:, 1:] = -j[:, 1:][:, ::-1]
    phase_labels = sorted(counts) if samples is None else samples
    exponents = (n * (j @ np.array(phase_labels).T)) % q
    states = np.exp(2j * np.pi * exponents / q)
    if samples is None:
        states *= np.sqrt([counts[a] / size**ticks for a in phase_labels])
    else:
        states /= np.sqrt(len(samples))
    # Accumulate Gram tiles so the long computational-basis dot products
    # preserve the same error budget as the shorter phase-fiber dot products.
    gram = np.zeros((size,size), dtype=np.complex128)
    for start in range(0, states.shape[1], 256):
        tile = states[:, start:start+256]
        gram += tile.conj() @ tile.T
    eigenvalues, vectors = eigh(gram, driver="evd")
    spectral = np.sort([size * count / size**ticks for count in counts.values()])
    rank = len(spectral)
    positive = eigenvalues[-rank:]
    support = vectors[:, -rank:]
    pgm_overlap_matrix = (support * np.sqrt(positive)) @ support.conj().T
    diagonals = pgm_overlap_matrix.diagonal().real
    return {
        "state_basis": "computational" if samples is not None else "orthonormal phase fibers",
        "state_shape": list(states.shape),
        "gram_rank": rank,
        "pgm_matrix": "positive square root of the Gram matrix, i.e. the PGM amplitude matrix",
        "success": float(np.mean(diagonals**2)),
        "gram_diagonal_error": float(np.max(abs(gram.diagonal()-1))),
        "gram_spectrum_error": float(np.max(abs(eigenvalues-np.pad(spectral, (size-rank, 0))))),
    }


def cyclotomic_case(q, n, copies, matrix=False):
    elements = list(product(range(q), repeat=n))
    squares = [negacyclic(a, a, q) for a in elements]
    single = Counter(squares)
    counts = single
    data = {}
    for c in range(1, max(copies)+1):
        if c > 1:
            counts = convolve(counts, single, q)
        if c not in copies:
            continue
        row = {
            "success": exact_probability(probabilities(counts, len(elements), c)),
            "phase_counts": [counts.get(a, 0) for a in elements],
            "total_count": sum(counts.values()),
        }
        if matrix:
            samples = None
            if n == 1:
                samples = squares if c == 1 else [add(a, b, q) for a, b in product(squares, repeat=2)]
            row["pgm"] = pgm(c, counts, q, elements, samples)
        data[str(c)] = row
    return data, elements, single


def crt_linearization(q, n):
    factors = sp.Poly(X**n+1, X, modulus=q).factor_list()[1]
    rows = []
    for factor, multiplicity in factors:
        d = factor.degree()
        coefficients = tuple(int(factor.nth(i)) for i in range(d))
        elements = list(product(range(q), repeat=d))

        def multiply(a, b):
            coeffs = [0]*(2*d-1)
            for i, ai in enumerate(a):
                for j, bj in enumerate(b):
                    coeffs[i+j] += ai*bj
            for k in range(len(coeffs)-1, d-1, -1):
                for i, fi in enumerate(coefficients):
                    coeffs[k-d+i] -= fi*coeffs[k]
            return tuple(value % q for value in coeffs[:d])

        root = sp.rem(sp.Poly(X**(n//2), X, modulus=q), factor)
        zeta = tuple(int(root.nth(i)) % q for i in range(d))
        image = set()
        mismatch = 0
        for u, v in product(elements, repeat=2):
            zv = multiply(zeta, v)
            a, b = add(u, zv, q), add(u, zv, q, -1)
            image.add((a, b))
            mismatch += multiply(a, b) != add(multiply(u, u), multiply(v, v), q)
        rows.append(dict(factor=str(factor.as_expr()), multiplicity=multiplicity, zeta4=zeta,
                         pairs=len(elements)**2, image_size=len(image), product_mismatches=mismatch))
    return rows


def run():
    measured = {}
    residuals = {}
    checks = {}
    predictions = {
        "small": {"A": {"Q": 109, "m": 1}, "B": {"Q": 25, "m": 2}, "C": {"Q": 17, "m": 4}},
        "A_displayed": {"1": 0.5038073449, "2": 0.9984301922},
        "P1": "(1+(Q-1)/sqrt(2))^2/Q^2",
        "P_even": "(sqrt(1+(Q-1)*Q^(-c/2))+(Q-1)*sqrt(1-Q^(-c/2)))^2/Q^2",
        "P2_leading_loss": "3-2*sqrt(2)",
        "large_P2_floors": {"ML-KEM": "0.999998", "ML-DSA": "0.999994", "Falcon-512": "0.992"},
        "inert_P2_counts": {"zero": 1, "nonzero_each": 8},
    }
    inputs = {"alpha": 1, "small": {}, "large": {}, "pgm_tolerance": TOL,
              "element_order": "lexicographic tuples, constant coefficient first"}
    for label, q, n, degree, copies in (
        ("A", 109, 1, 1, (1, 2)), ("B", 5, 4, 2, (1, 2)), ("C", 17, 4, 1, (1, 2, 4)),
    ):
        inputs["small"][label] = dict(q=q, n=n, copies=copies)
        m, Q = n//degree, q**degree
        rows, _, _ = cyclotomic_case(q, n if label != "C" else 1, copies, label != "C")
        measured[label] = rows
        for c, row in rows.items():
            c_int = int(c)
            value = sp.sympify(row["success"]["expression"])
            if label == "C":
                row["direct_product_success"] = exact_probability(value**m)
            predicted = slot_probability(Q, c_int)**m
            row["product_prediction"] = exact_probability(predicted)
            exact_enumerated = value**m if label == "C" else value
            exact_delta = sp.simplify(exact_enumerated-predicted)
            row["exact_enumeration_residual"] = str(exact_delta)
            enumerated = float(exact_enumerated)
            errors = {"enumeration": abs(float(exact_delta))}
            checks[f"{label}/{c}/exact product"] = exact_delta == 0
            if "pgm" in row:
                errors["pgm"] = abs(row["pgm"]["success"]-float(predicted))
                checks[f"{label}/{c}/Gram"] = row["pgm"]["gram_diagonal_error"] < TOL and row["pgm"]["gram_spectrum_error"] < 1e-12
            if label == "A":
                checks[f"A/{c}/quoted digits"] = round(enumerated, 10) == predictions["A_displayed"][c]
            if label == "C":
                errors["single_slot"] = abs(float(value)-float(slot_probability(Q, c_int)))
            residuals[f"{label}/{c}"] = errors
            checks[f"{label}/{c}/probability"] = max(errors.values()) < TOL
            checks[f"{label}/{c}/count conservation"] = row["total_count"] == (q**(1 if label == "C" else n))**c_int
    measured["C_roots"] = [a for a in range(17) if (a**4+1)%17 == 0]
    checks["C completely split"] = len(measured["C_roots"]) == 4
    crt = crt_linearization(5, 4)
    measured["B_CRT"] = {"slots": crt, "ring_pairs": prod(row["pairs"] for row in crt),
                         "ring_image_size": prod(row["image_size"] for row in crt)}
    residuals["B_CRT"] = sum(row["product_mismatches"] for row in crt)
    checks["B CRT exhaustive product and injectivity"] = (
        measured["B_CRT"]["ring_image_size"] == 625**2
        and measured["B_CRT"]["ring_pairs"] == 625**2
        and residuals["B_CRT"] == 0
        and all(row["multiplicity"] == 1 for row in crt)
    )

    for label, n, q, expected_m in (
        ("ML-KEM", 256, 3329, 128), ("ML-DSA", 256, 8380417, 256), ("Falcon-512", 512, 12289, 512),
    ):
        inputs["large"][label] = dict(n=n, q=q, copies=[1, 2, 4], expected_crt_factors=expected_m)
        d = int(sp.n_order(q, 2*n))
        m, Q = n//d, q**d
        row = dict(factor_degree=d, crt_factors=m, slot_size=Q)
        residuals[label] = {}
        for c in (1, 2, 4):
            expression = slot_probability(Q, c)**m
            row[f"P{c}"] = exact_probability(expression)
            if c % 2 == 0:
                # The exact split-pair counts are (Q-1)*ones + Q*delta_0.
                # The delta coefficient of the convolution power is Q**r.
                r = c//2
                background = (Q**(2*r)-Q**r)//Q
                zero = background+Q**r
                count_formula = ((sp.sqrt(zero)+(Q-1)*sp.sqrt(background))**2 / sp.Integer(Q)**(c+1))**m
                error = abs(sp.N(count_formula, 75)-sp.N(expression, 75))
                residuals[label][f"P{c}_independent_count_formula"] = str(error)
                checks[f"{label}/P{c} formula"] = error < sp.Rational(1, 10**65)
        ratio = (1+(sp.sqrt(2)-1)/Q)**(2*m)
        row["P1_over_2^-m"] = str(sp.N(ratio, 50))
        row["leading_two_copy_loss"] = str(sp.N(m*(3-2*sp.sqrt(2))/Q, 50))
        measured[label] = row
        checks[f"{label}/CRT"] = bool(sp.isprime(q) and m == expected_m)
        checks[f"{label}/P2 floor"] = bool(sp.N(slot_probability(Q, 2)**m, 75) > sp.Rational(predictions["large_P2_floors"][label]))

    inputs["controls"] = {"dyadic_map": {"q": 8, "n": 4}, "dyadic_receivers": [[4, 2], [8, 2]], "inert_q": 7}
    elements = list(product(range(8), repeat=4))
    zeta = (0, 0, 1, 0)
    kernel = []
    for v in elements:
        zv = negacyclic(zeta, v, 8)
        u = tuple(-a % 8 for a in zv)
        if not any(add(u, zv, 8, -1)):
            kernel.append((u, v))
    measured["dyadic_map"] = {"kernel": kernel, "kernel_size": len(kernel), "determinant": [0, 0, 6, 0],
                              "determinant_mod_2": [0, 0, 0, 0], "determinant_unit": False}
    residuals["dyadic_kernel_size"] = len(kernel)-16
    checks["dyadic kernel"] = residuals["dyadic_kernel_size"] == 0
    for q in (4, 8):
        rows, elements, single = cyclotomic_case(q, 2, (1, 2))
        period = q//gcd(q, 2)
        for c in (1, 2):
            row = rows[str(c)]
            row["faithful_coefficient_character_success"] = row.pop("success")
            # Native algebra trace is twice the constant coefficient. Its radical
            # merges phase fibers whose differences lie in (q/2)R.
            native = Counter()
            counts = single if c == 1 else convolve(single, single, q)
            for a, count in counts.items():
                native[tuple(v % period for v in a)] += count
            row["native_trace_counts"] = [native.get(a, 0) for a in product(range(period), repeat=2)]
            row["native_trace_success"] = exact_probability(probabilities(native, q*q, c))
            # Build states from the full computational samples with the degenerate trace.
            squares = [negacyclic(a, a, q) for a in elements]
            samples = squares if c == 1 else [add(a, b, q) for a, b in product(squares, repeat=2)]
            row["native_trace_pgm"] = pgm(c, native, q, elements, samples)
            expected = float(sp.sympify(row["native_trace_success"]["expression"]))
            residuals[f"Z{q}/{c}/native_PGM"] = abs(row["native_trace_pgm"]["success"]-expected)
            checks[f"Z{q}/{c}/native_PGM"] = residuals[f"Z{q}/{c}/native_PGM"] < TOL
        measured[f"Z{q}"] = rows
    rows, _, _ = cyclotomic_case(7, 1, (2,))
    row = rows["2"]
    row.update(linear_factorization=False, surjective=all(row["phase_counts"]),
               square_roots_of_minus_one=[a for a in range(7) if a*a % 7 == 6])
    measured["F7"] = row
    residuals["F7_counts"] = [a-b for a,b in zip(row["phase_counts"], [1]+[8]*6)]
    checks["inert control"] = not any(residuals["F7_counts"]) and not row["square_roots_of_minus_one"]
    return result(inputs, predictions, measured, residuals, checks)


if __name__ == "__main__":
    raise SystemExit(finish(NAME, run))
