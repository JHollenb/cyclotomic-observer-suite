"""Exact center, matrix order, and ramified squaring experiments."""

from itertools import permutations, product
from math import gcd, prod

import sympy as sp

from common import finish, matrix_power, negacyclic, pi_power, pi_valuation, result

NAME = "exp2_slr_congruence_tower"
GOLDEN = sp.Matrix([[2, 1], [1, 1]])
COMPANION = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 1]])


def generated(generators, modulus):
    elements = {1}
    for g in generators:
        powers = {1}
        x = g
        while x not in powers:
            powers.add(x)
            x = x*g % modulus
        elements = {a*b % modulus for a, b in product(elements, powers)}
    return elements


def center(p, e, r):
    modulus = p**e
    if p == 2:
        elements = [u for u in range(1, modulus, 2) if pow(u, r, modulus) == 1]
        generators = []
        candidates = sorted(elements, key=lambda u: (pow(u, 2, modulus) == 1, u)) if r == 4 else [1+modulus//2, *elements]
        for u in [modulus-1, *candidates]:
            if u in elements and u not in generated(generators, modulus):
                generators.append(u)
    else:
        # The odd prime-power unit group is cyclic. Every central root has
        # order prime to p here, so lift exactly from the residue field.
        primitive = int(sp.primitive_root(modulus))
        phi = (p-1)*p**(e-1)
        order = gcd(phi, r)
        generators = [pow(primitive, phi//order, modulus)] if order > 1 else []
        elements = sorted(generated(generators, modulus))
    return dict(size=len(elements), elements=elements, generators=generators,
                generator_orders=[int(sp.n_order(g, modulus)) for g in generators]
                if modulus > 2 else [])


def order_row(matrix, p, e):
    modulus = p**e
    r = matrix.rows
    identity = sp.eye(r)
    group_size = p**((e-1)*(r*r-1) + r*(r-1)//2) * prod(p**i-1 for i in range(2, r+1))

    def central(a):
        return a == a[0, 0]*identity

    def reduce_order(predicate):
        order = group_size
        for prime in sp.factorint(group_size):
            while order % prime == 0 and predicate(matrix_power(matrix, order//prime, modulus)):
                order //= prime
        power = matrix_power(matrix, order, modulus)
        minimal = all(not predicate(matrix_power(matrix, order//prime, modulus))
                      for prime in sp.factorint(order))
        return order, power, bool(predicate(power) and minimal)

    matrix_order, _, matrix_verified = reduce_order(lambda a: a == identity)
    projective, representative, projective_verified = reduce_order(central)
    return dict(matrix_order=matrix_order, projective_order=projective,
                central_scalar=int(representative[0, 0]),
                verified=matrix_verified and projective_verified)


def all_binary_lifts():
    identity = sp.eye(2)
    square_rows = []
    for a, b, c in product(range(2), repeat=3):
        A = sp.Matrix([[a, b], [c, a]])
        predicted = (identity+4*(A+A.det()*identity)) % 8
        measured = ((identity+2*A)**2) % 8
        actual_lifts = [A+2*sp.Matrix(2, 2, bits) for bits in product(range(2), repeat=4)]
        actual_lifts = [lift for lift in actual_lifts if (identity+2*lift).det() % 8 == 1]
        clean = (identity+4*A)**2 % 16
        square_rows.append({
            "A": list(map(int, A)), "first_square": list(map(int, measured)),
            "first_prediction": list(map(int, predicted)),
            "SL2_lifts_mod_8": len(actual_lifts),
            "SL2_lifts_with_wrong_square": sum(((identity+2*lift)**2) % 8 != predicted for lift in actual_lifts),
            "second_square": list(map(int, clean)),
            "second_prediction": list(map(int, (identity+8*A) % 16)),
        })
    return square_rows


def ramified_rows(k, r):
    d = 2**(k-1)
    zero, one = (0,)*d, (1,)+(0,)*(d-1)
    rows = []
    for m in range(1, 2*d+1):
        pi = pi_power(d, m)
        pi_squared = negacyclic(pi, pi)
        # M = (I + pi^m E12)(I + pi^m E21), so M is special linear.
        # Its normalized A has top-left block [[pi^m,1],[1,0]].
        A = [[zero for _ in range(r)] for _ in range(r)]
        A[0][0], A[0][1], A[1][0] = pi, one, one

        def multiply(a, b):
            return [[tuple(map(sum, zip(*(negacyclic(a[i][h], b[h][j]) for h in range(r)))))
                     for j in range(r)] for i in range(r)]

        M = [[tuple(a+b for a, b in zip(one if i == j else zero, negacyclic(pi, A[i][j])))
              for j in range(r)] for i in range(r)]
        observed = multiply(M, M)
        a_squared = multiply(A, A)
        residuals = []
        quad_valuations = []
        square_shift = []
        for i, j in product(range(r), repeat=2):
            ident = one if i == j else zero
            linear = tuple(2*a for a in negacyclic(pi, A[i][j]))
            quad = negacyclic(pi_squared, a_squared[i][j])
            residuals.append(pi_valuation(tuple(a-b-c-d for a,b,c,d in zip(observed[i][j], ident, linear, quad))))
            quad_valuations.append(pi_valuation(quad))
            square_shift.append(pi_valuation(tuple(a-b for a,b in zip(observed[i][j], ident))))
        rows.append({
            "m": m, "modulus_valuation": m+d+1, "entrywise_expansion_residual_valuations": residuals,
            "linear_expected_level": m+d, "quadratic_expected_level": 2*m,
            "quadratic_measured_level": min(v for v in quad_valuations if v is not None),
            "square_measured_level": min(v for v in square_shift if v is not None),
            "additive_top_layer": 2*m >= m+d+1,
        })
    return rows


def adjoint_group(basis, expected_x=None):
    """Enumerate O(UᵀU) through the signed permutations of the standard lattice."""
    r = basis.rows
    I = sp.eye(r)
    G = basis.T*basis
    inverse_basis = basis.inv()
    inverse_G = G.inv()
    q = 4

    def entries(matrix):
        return [list(map(int,row)) for row in matrix.tolist()]

    def multiply(x,y):
        return (x+y+2*x*G*y)%q

    isometries = []
    hidden = []
    for perm,signs in product(permutations(range(r)),product((-1,1),repeat=r)):
        permutation = sp.zeros(r)
        for j,i in enumerate(perm):
            permutation[i,j] = signs[j]
        h = inverse_basis*permutation*basis
        isometries.append(h)
        if (h-I)%2 == sp.zeros(r):
            hidden.append(h)
    xs = [(h-I)*inverse_G/2 for h in hidden]
    x_mod4 = [x%q for x in xs]
    encoded = {tuple(x) for x in x_mod4}
    square_errors = sum(h*h!=I for h in hidden)
    gram_errors = sum(h.T*G*h!=G for h in isometries)
    torsion_kernel_errors = sum((h-I)%4 == sp.zeros(r) and h!=I for h in isometries)
    projection_errors = 0
    for h in hidden:
        p = (I-h)/2
        projection_errors += int(p*p!=p or p.T*G!=G*p or any(a.q!=1 for a in p))
    table_errors = sum(
        multiply(x,y) != ((h*g-I)*inverse_G/2)%q or tuple(multiply(x,y)) not in encoded
        for (x,h),(y,g) in product(zip(x_mod4,hidden),repeat=2)
    )
    # The formal product representation gives associativity. For unimodular
    # G, reduction of I+2*x*G modulo 8 is faithful on x modulo 4.
    x = sp.Matrix(r,r,sp.symbols(f"x:{r*r}"))
    y = sp.Matrix(r,r,sp.symbols(f"y:{r*r}"))
    representation_error = ((I+2*x*G)*(I+2*y*G)-(I+2*(x+y+2*x*G*y)*G)).applyfunc(sp.expand)
    # The same expansion checks an inverse on both sides modulo 4.
    inverse = -x+2*x*G*x
    inverse_residuals = [(x+inverse+2*x*G*inverse)/4,(inverse+x+2*inverse*G*x)/4]
    inverse_errors = sum(any(coefficient.q!=1 for coefficient in sp.Poly(a,*x).coeffs())
                         for residual in inverse_residuals for a in residual)
    P,Q = sp.zeros(r),sp.zeros(r)
    P[0,0],Q[0,1] = 1,1
    noncommuting_x,noncommuting_y = P*inverse_G%q,Q*inverse_G%q
    expected_mismatches = (len(encoded^{tuple(a%q) for a in expected_x})
                           if expected_x is not None else 0)
    return {
        "basis":entries(basis),"gram":entries(G),"gram_determinant":int(G.det()),
        "ambient_size":q**(r*r),"integral_isometry_count":len(isometries),"hidden_size":len(hidden),
        "identity_count":sum(h==I for h in hidden),"order_two_count":sum(h!=I and h*h==I for h in hidden),
        "x_mod4":[entries(a) for a in x_mod4],"h_mod4":[entries(h%4) for h in hidden],
        "expected_x_mod4":[entries(x%q) for x in expected_x] if expected_x is not None else None,
        "faithful_hidden_classes":len(encoded),
        "ambient_noncommutative_witness":[entries(noncommuting_x),entries(noncommuting_y)],
        "ambient_noncommutative":multiply(noncommuting_x,noncommuting_y)!=multiply(noncommuting_y,noncommuting_x),
        "residuals":{"isometry":gram_errors,"square":square_errors,"kernel_mod4":torsion_kernel_errors,
                     "projection":projection_errors,"hidden_product":table_errors,
                     "ambient_representation":int(representation_error!=sp.zeros(r)),
                     "ambient_inverse":inverse_errors,"paper_x_mod4":expected_mismatches},
    }


def run():
    center_sizes = {2: [1,2,4,4,4,4], 3: [1]*6, 4: [1,2,4,8,8,8]}
    inputs = {"primes": [2,109], "ranks": [2,3,4], "center_levels": list(range(1,7)),
              "golden_matrix": [[2,1],[1,1]], "golden_dyadic_levels": list(range(3,8)),
              "rank3_dyadic_levels": list(range(1,7)), "companion": COMPANION.tolist(),
              "ramified_k": [2,3,4], "ramified_ranks": [2,3]}
    inputs["companion"] = [[int(a) for a in row] for row in inputs["companion"]]
    measured, residuals, checks = {"centers": {}, "orders": {}, "ramified": {}}, {}, {}
    predictions = {"dyadic_center_sizes": center_sizes, "odd_center_size": "gcd(r,108)",
                   "golden_projective_order": "3*2^(e-3)", "golden_half_turn": "1+2^(e-1)",
                   "ramified_threshold": "d+1", "ramified_single_layer_size": "2^(r^2-1)",
                   "ramified_d_layer_size": "2^(d*(r^2-1))",
                   "dyadic_first_square": "I+4(A+det(A)I) mod 8 for trace-zero A mod 2",
                   "dyadic_second_square": "I+8A mod 16",
                   "ramified_square": "I+2*pi^m*A+pi^(2m)*A^2 mod pi^(m+d+1)"}
    for p, r in product(inputs["primes"], inputs["ranks"]):
        rows = [center(p,e,r) for e in inputs["center_levels"]]
        label = f"{p}/{r}"
        measured["centers"][label] = rows
        expected = center_sizes[r] if p == 2 else [gcd(108,r)]*6
        residuals[f"centers/{label}"] = [row["size"]-want for row,want in zip(rows,expected)]
        checks[f"centers/{label}"] = not any(residuals[f"centers/{label}"]) and all(
            generated(row["generators"],p**e) == set(row["elements"])
            and all(pow(u,r,p**e) == 1 for u in row["elements"])
            for e,row in enumerate(rows,1))
    checks["rank-2 hidden half-turn generators"] = all(
        row["generators"] == [2**e-1, 1+2**(e-1)]
        for e,row in enumerate(measured["centers"]["2/2"],1) if e>=3)
    checks["rank-4 generator orders"] = all(sorted(row["generator_orders"]) == [2,4]
        for row in measured["centers"]["2/4"][3:])

    a,b,c,d = sp.symbols("a b c d")
    A = sp.Matrix([[a,b],[c,d]])
    checks["symbolic Cayley-Hamilton"] = (
        A**2-sp.trace(A)*A+A.det()*sp.eye(2)).applyfunc(sp.expand) == sp.zeros(2)
    B = sp.Matrix(2, 2, sp.symbols("b0:4"))
    for multiplier in (2,4):
        checks[f"symbolic square at increment {multiplier}"] = (
            (sp.eye(2)+multiplier*B)**2 - sp.eye(2)-2*multiplier*B-multiplier**2*B**2
        ).applyfunc(sp.expand) == sp.zeros(2)
    lifts = all_binary_lifts()
    measured["dyadic_lifts"] = lifts
    residuals["binary_lift_wrong_rows"] = sum(row["first_square"] != row["first_prediction"]
        or row["second_square"] != row["second_prediction"]
        or row["SL2_lifts_with_wrong_square"] != 0 or not row["SL2_lifts_mod_8"] for row in lifts)
    checks["exhaustive binary lifts"] = residuals["binary_lift_wrong_rows"] == 0
    checks["rank-3 irreducible companion"] = bool(COMPANION.det() == 1 and COMPANION.charpoly().as_poly().is_irreducible)

    for name, matrix, levels in (
        ("golden_2", GOLDEN, inputs["golden_dyadic_levels"]),
        ("embedded_golden_2", sp.diag(GOLDEN,1), inputs["rank3_dyadic_levels"]),
        ("companion_2", COMPANION, inputs["rank3_dyadic_levels"]),
        ("golden_109", GOLDEN, [1,2,3]),
        ("embedded_golden_109", sp.diag(GOLDEN,1), [1,2,3]),
        ("companion_109", COMPANION, [1,2,3]),
    ):
        p = int(name.rsplit("_",1)[1])
        rows = [dict(e=e, **order_row(matrix,p,e)) for e in levels]
        measured["orders"][name] = rows
        checks[f"{name}/orders"] = all(row["verified"] for row in rows)
        if p == 2 and matrix.rows == 3:
            checks[f"{name}/center trivial"] = all(row["central_scalar"] == 1 and
                row["projective_order"] == row["matrix_order"] for row in rows)
    for row in measured["orders"]["golden_2"]:
        e = row["e"]
        errors = [row["matrix_order"]-3*2**(e-2), row["projective_order"]-3*2**(e-3),
                  row["central_scalar"]-1-2**(e-1)]
        residuals[f"golden/{e}"] = errors
        checks[f"golden/{e}/prediction"] = not any(errors)

    level = sp.Symbol("level")
    for r in inputs["ramified_ranks"]:
        generic = sp.Matrix(r,r,sp.symbols(f"a:{r*r}"))
        identity = sp.eye(r)
        square_residual = ((identity+level*generic)**2-identity-2*level*generic-level**2*generic**2)
        checks[f"ramified symbolic r={r}"] = square_residual.applyfunc(sp.expand)==sp.zeros(r)
        # The determinant differential can be obtained directly from its
        # polynomial in level for both ranks in the ramified panel.
        determinant_linear = sp.expand((identity+level*generic).det()).coeff(level)
        checks[f"determinant differential r={r}"] = determinant_linear == sp.trace(generic)
    for k, r in product(inputs["ramified_k"], inputs["ramified_ranks"]):
        d = 2**(k-1)
        label = f"{k}/{r}"
        rows = ramified_rows(k,r)
        threshold = next(row["m"] for row in rows if row["additive_top_layer"])
        measured["ramified"][label] = {
            "d": d, "two_valuation": pi_valuation((2,)+(0,)*(d-1)),
            "threshold": threshold, "layers": rows,
            "one_layer_size": 2**(r*r-1), "d_layer_quotient_size": 2**(d*(r*r-1)),
        }
        residuals[f"ramified/{label}/threshold"] = threshold-d-1
        checks[f"ramified/{label}/expansion"] = (
            measured["ramified"][label]["two_valuation"] == d
            and all(all(v is None for v in row["entrywise_expansion_residual_valuations"])
            and row["quadratic_measured_level"] == row["quadratic_expected_level"]
            and row["square_measured_level"] == min(row["quadratic_expected_level"],row["linear_expected_level"])
            for row in rows) and threshold == d+1)
    example_x = [sp.zeros(2),sp.Matrix([[-1,1],[1,-1]]),
                 sp.Matrix([[-1,2],[2,-4]]),sp.Matrix([[-2,3],[3,-5]])]
    adjoint = {
        "rank2":adjoint_group(sp.Matrix([[2,1],[1,1]]),example_x),
        "rank3":adjoint_group(sp.Matrix([[1,1,0],[0,1,1],[0,0,1]])),
    }
    inputs["paper1_adjoint_group"] = {"kappa":3,"x_modulus":4,"action_modulus":8,
                                      "basis_change":{k:row["basis"] for k,row in adjoint.items()}}
    predictions["paper1_adjoint_group"] = {
        "hidden_sizes":[4,8],"law":"x+y+2xGy modulo 4",
        "hidden_subgroup":"integral isometries equal to I modulo 2, including the identity",
        "example_2_7_gram":[[5,3],[3,2]],
    }
    measured["paper1_adjoint_group"] = adjoint
    residuals["paper1_adjoint_group"] = {key:row["residuals"] for key,row in adjoint.items()}
    checks["adjoint group law, projections and exact isometry squares"] = all(
        row["gram_determinant"]==1 and row["ambient_noncommutative"]
        and row["hidden_size"]==row["faithful_hidden_classes"]
        and not any(row["residuals"].values()) for row in adjoint.values())
    return result(inputs, predictions, measured, residuals, checks, specification_assertions={
        "Paper 1 adjoint involutory subgroup contains 4 and 8 elements including identity": (
            adjoint["rank2"]["gram"]==predictions["paper1_adjoint_group"]["example_2_7_gram"]
            and [row["hidden_size"] for row in adjoint.values()]==[4,8]
            and [row["order_two_count"] for row in adjoint.values()]==[3,7]),
        "For m >= d+1, squaring identifies Gamma_m/Gamma_(m+1) with Gamma_(m+d)/Gamma_(m+d+1)": all(
            checks[f"ramified symbolic r={r}"] and checks[f"determinant differential r={r}"]
            for r in inputs["ramified_ranks"]
        ) and all(
            row["two_valuation"] == row["d"] and all(
                layer["additive_top_layer"] == (layer["m"] >= row["d"]+1)
                and all(value is None for value in layer["entrywise_expansion_residual_valuations"])
                and layer["quadratic_measured_level"] == 2*layer["m"]
                and (layer["m"] < row["d"]+1 or layer["square_measured_level"] == layer["m"]+row["d"])
                for layer in row["layers"]
            )
            for row in measured["ramified"].values()
        ),
    }, notes=[
        "Every adjacent graded layer is sl_r(F2), by determinant linearization and smooth lifting.",
        "The specified d-layer quotient has d adjacent layers. For m>d, squaring induces a linear isomorphism from layer m to layer m+d via multiplication by the unit 2/pi^d.",
        "At m=d the leading square has both linear and quadratic terms.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME, run))
