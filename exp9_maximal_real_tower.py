"""Exact trace, uniformizer, and norm quadrature in maximal real subfields."""

from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from common import finish, result

NAME = "exp9_maximal_real_tower"
T = sp.Symbol("T")


def real_tower(N):
    def chebyshev(j):
        return sp.expand(2*sp.chebyshevt(j,T/2))

    polynomial = sp.Poly(chebyshev(N),T,domain=sp.QQ)

    def reduce(value):
        return sp.Poly(value,T,domain=sp.QQ).rem(polynomial).as_expr()

    def coefficients(value):
        reduced = sp.Poly(reduce(value),T,domain=sp.QQ)
        return sp.Matrix([reduced.nth(j) for j in range(N)])

    def multiplication(value):
        return sp.Matrix.hstack(*(coefficients(value*T**j) for j in range(N)))

    basis = [sp.Integer(1),*(chebyshev(j) for j in range(1,N))]
    basis_change = sp.Matrix.hstack(*(coefficients(b) for b in basis))
    dual = [b/(1 if i==0 else 2) for i,b in enumerate(basis)]
    trace_gram = sp.Matrix(N,N,lambda i,j:sp.trace(multiplication(basis[i]*basis[j]))/N)
    dual_gram = sp.Matrix(N,N,lambda i,j:sp.trace(multiplication(basis[i]*dual[j]))/N)
    ideal = multiplication(2-T)
    smith = smith_normal_form(sp.Matrix(ideal),domain=sp.ZZ)
    smith_diagonal = [abs(int(smith[j,j])) for j in range(N)]
    dual_product_denominators = [int(c.q) for a,b in product(dual,repeat=2) for c in coefficients(4*a*b)]

    Z = sp.Symbol("z")
    ambient = sp.Poly(Z**(2*N)+1,Z)
    ambient_theta = Z-Z**(2*N-1)
    ambient_residual = sp.rem(sp.Poly(polynomial.as_expr().subs(T,ambient_theta),Z),ambient).as_expr()

    def tau(value):
        return reduce(value.subs(T,-T))

    def norm(value):
        return reduce(value*tau(value))

    def displaced(x,h):
        return reduce(norm(x+h)-norm(x)-norm(h))

    odd_basis = basis[1::2]
    offsets = [sp.Integer(1),T**2,1+T,T]
    fixture_rows = []
    for h in offsets:
        inverse = sp.invert(sp.Poly(tau(h),T,domain=sp.QQ),polynomial).as_expr()
        inverse_T = sp.invert(sp.Poly(T,T,domain=sp.QQ),polynomial).as_expr()
        residuals = []
        norm_residuals = []
        for x in [*basis, sum(((-1)**j*(j+1))*b for j,b in enumerate(basis))]:
            first, second = displaced(x,h), displaced(x,T*h)
            reconstructed = reduce((first-second*inverse_T)*inverse/2)
            residuals.append(str(reduce(reconstructed-x)))
            norm_residuals.append(str(reduce(tau(norm(x))-norm(x))))
        fixture_rows.append({
            "offset":str(h),"tau_fixed":tau(h)==reduce(h),
            "odd_basis_reads":[str(displaced(x,h)) for x in odd_basis],
            "quadrature_recovery_residuals":residuals,
            "norm_fixed_subfield_residuals":norm_residuals,
        })
    lower_polynomial = sp.Poly(chebyshev(N//2),T,domain=sp.QQ)
    embedded_lower_generator = reduce(T**2-2)
    return {
        "polynomial":str(polynomial.as_expr()), "irreducible":polynomial.is_irreducible,
        "real_roots":int(polynomial.count_roots(-sp.oo,sp.oo)),
        "ambient_polynomial_residual":str(ambient_residual),
        "trace_basis":[str(b) for b in basis], "basis_determinant":int(basis_change.det()),
        "trace_gram":[list(map(int,row)) for row in trace_gram.tolist()],
        "trace_gram_residual":[[str(a) for a in row] for row in
                               (trace_gram-sp.diag(1,*([2]*(N-1)))).tolist()],
        "dual_basis":[str(b) for b in dual],
        "dual_pairing_residual":[[str(a) for a in row] for row in (dual_gram-sp.eye(N)).tolist()],
        "dual_scale_coordinates_integral":all(c.q==1 for a in dual for c in coefficients(2*a)),
        "dual_product_max_denominator":max(dual_product_denominators),
        "norm_2_minus_theta":int(ideal.det()), "chebyshev_at_2":int(polynomial.eval(2)),
        "ideal_smith_diagonal":smith_diagonal,
        "polynomial_mod_2":str(sp.Poly(polynomial.as_expr(),T,modulus=2).as_expr()),
        "lower_polynomial_residual":str(reduce(lower_polynomial.as_expr().subs(T,embedded_lower_generator))),
        "lower_generator_tau_residual":str(reduce(tau(embedded_lower_generator)-embedded_lower_generator)),
        "odd_basis":[str(b) for b in odd_basis],
        "odd_basis_tau_residuals":[str(reduce(tau(x)+x)) for x in odd_basis],
        "odd_offset_witness":str(displaced(T,T)),
        "quadrature":fixture_rows,
    }


def run():
    inputs = {"N":[2,4,8],"trace":"field trace divided by N",
              "offsets":["1","theta_1^2","1+theta_1","theta_1"]}
    predictions = {"normalized_trace_gram":"diag(1,2,...,2)","ideal_index":2,
                   "fixed_offset_kernel":"tau-odd subspace for each nonzero tau-fixed offset",
                   "quadrature":"x=(B_h-B_(theta_1 h)/theta_1)/(2*tau(h))"}
    measured,residuals,checks,spec = {},{},{},{}
    for N in inputs["N"]:
        row = real_tower(N)
        measured[N] = row
        residuals[N] = {
            "trace":row["trace_gram_residual"],"dual":row["dual_pairing_residual"],
            "ideal_norm":row["norm_2_minus_theta"]-2,
            "ambient_polynomial":row["ambient_polynomial_residual"],
            "lower_polynomial":row["lower_polynomial_residual"],
            "quadrature":[a for fixture in row["quadrature"] for a in fixture["quadrature_recovery_residuals"]],
        }
        checks[f"exact field and lower descent/{N}"] = (
            row["irreducible"] and row["real_roots"]==N and abs(row["basis_determinant"])==1
            and row["ambient_polynomial_residual"]==row["lower_polynomial_residual"]==row["lower_generator_tau_residual"]=="0"
            and all(a=="0" for a in row["odd_basis_tau_residuals"]))
        spec[f"normalized trace and dual lattice/{N}"] = (
            all(a=="0" for key in ("trace_gram_residual","dual_pairing_residual") for r in row[key] for a in r)
            and row["dual_scale_coordinates_integral"] and row["dual_product_max_denominator"]==1)
        spec[f"prime above two/{N}"] = (
            row["norm_2_minus_theta"]==row["chebyshev_at_2"]==2
            and row["ideal_smith_diagonal"]==[1]*(N-1)+[2] and sp.sympify(row["polynomial_mod_2"])==T**N)
        spec[f"fixed-offset kernel and two-offset recovery/{N}"] = (
            all(a=="0" for fixture in row["quadrature"] for key in
                ("quadrature_recovery_residuals","norm_fixed_subfield_residuals") for a in fixture[key])
            and all(a=="0" for fixture in row["quadrature"] if fixture["tau_fixed"] for a in fixture["odd_basis_reads"])
            and row["odd_offset_witness"]!="0")
    return result(inputs,predictions,measured,residuals,checks,specification_assertions=spec,notes=[
        "The trace is computed from multiplication matrices, and the Chebyshev polynomial is checked independently in Q[z]/(z^(2N)+1).",
        "The displaced norm read is linear in x. The basis checks establish arbitrary x for each tested offset.",
        "For general nonzero h the one-read kernel is h times the tau-odd line. The unscaled tau-odd line is the kernel for fixed-field offsets.",
        "A totally real field contains no square root of -1. The quadrature identity uses tau(theta_1)=-theta_1 and division in the real field.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME,run))
