"""Exact Stickelberger minus index and central fibers of projective actions."""

from itertools import product
from math import gcd, prod

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from common import finish, result
from exp2_slr_congruence_tower import center
from exp4_iwasawa_obstruction import class_number

NAME = "exp7_bridge2_cdw_obstructions"


def integer_stickelberger(m):
    units = [a for a in range(m) if gcd(a,m)==1]
    reps = [a for a in units if a < m-a]
    inverse = {a: pow(a,-1,m) for a in units}
    # m*theta*sigma_g, with coefficients indexed by sigma_t.
    theta = {g:[g*inverse[t]%m for t in units] for g in units}
    # Anti-invariance is equivalent to zero augmentation of the multiplier.
    # Integrality then means sum((g-1)*x_g) == 0 mod m.
    step = gcd(m, *(g-1 for g in units))
    pivot = 1+step
    basis = [{pivot:m//step}]
    basis.extend({g:1,pivot:-(g-1)//step} for g in units if g not in (1,pivot))
    divided = []
    residual = []
    for column in basis:
        numerator = [sum(a*(theta[g][i]-theta[1][i]) for g,a in column.items())
                     for i in range(len(units))]
        residual.extend(v%m for v in numerator)
        column_by_unit = dict(zip(units, (v//m for v in numerator)))
        residual.extend(column_by_unit[t]+column_by_unit[m-t] for t in reps)
        divided.append([column_by_unit[t] for t in reps])
    generators = sp.Matrix(divided).T
    hnf = hermite_normal_form(generators)
    smith = smith_normal_form(hnf,domain=sp.ZZ)
    invariants = [abs(int(smith[i,i])) for i in range(len(reps))]
    index = abs(int(hnf.det()))
    reduced, transformation = hnf.T.lll_transform()
    norms = [sum(int(a)**2 for a in row) for row in reduced.tolist()]
    return {
        "units":units,"minus_basis_representatives":reps,"theta_multiplier_pivot":pivot,
        "generator_columns":matrix_rows(generators),"hnf_rows":matrix_rows(hnf),
        "smith_diagonal":invariants,"index":index,
        "lll_basis_rows":matrix_rows(reduced),"lll_squared_norms":norms,
        "shortest_reduced_basis_vector_squared":min(norms),
        "hermite_ratio":min(norms)**0.5/index**(1/len(reps)),
        "generator_residual_max":max(map(abs,residual)),
        "lll_unimodular":abs(transformation.det())==1 and transformation*hnf.T==reduced,
    }


def matrix_rows(matrix):
    return [[int(a) for a in row] for row in matrix.tolist()]


def projective_points(modulus):
    # Each primitive pair has a unique representative with first odd entry 1.
    return [(1,b) for b in range(modulus)]+[(a,1) for a in range(0,modulus,2)]


def act_on_line(matrix, vector, modulus):
    image = [sum(int(matrix[i,j])*vector[j] for j in range(2))%modulus for i in range(2)]
    pivot = next(a for a in image if a%2)
    return tuple(a*pow(pivot,-1,modulus)%modulus for a in image)


def lift_fiber(e,r):
    modulus = 2**e
    base = sp.eye(r)
    base[0,1] = 1
    lower = sp.eye(r)
    lower[1,0] = 1
    base = base*lower
    base_gram = base.T*base%modulus
    scalars = center(2,e,r)["elements"]
    lifts = [(u*base)%modulus for u in scalars]
    points = projective_points(modulus) if r==2 else []
    mismatches = sum(act_on_line(base,p,modulus)!=act_on_line(lift,p,modulus)
                     for p,lift in product(points,lifts))
    scalar_gram = [u for u,a in zip(scalars,lifts) if a.T*a%modulus==base_gram]
    gl_scalars = [u for u in range(1,modulus,2) if pow(u,2,modulus)==1]
    noncentral = sp.diag(-1,-1,1) if r==3 else None
    gram_twin = (noncentral*base)%modulus if r==3 else None
    return dict(
        matrix=matrix_rows(base),projective_fiber_scalars=scalars,
        lifts=[matrix_rows(a) for a in lifts],determinant_residuals=[int((a.det()-1)%modulus) for a in lifts],
        distinct_lifts=len({tuple(a) for a in lifts}),projective_points_checked=len(points),
        projective_action_mismatches=mismatches,gram_preserving_center_scalars=scalar_gram,
        gl_gram_scalars_and_determinants=[[u,pow(u,r,modulus)] for u in gl_scalars],
        noncentral_gram_twin=matrix_rows(gram_twin) if r==3 else None,
        noncentral_gram_collision=bool(r==3 and gram_twin!=base and gram_twin.det()%modulus==1
                                       and gram_twin.T*gram_twin%modulus==base_gram),
    )


def run():
    expected = {8:1,16:1,32:1,64:17,7:1,11:1,23:3,37:37}
    center_sizes = {2:[2,4,4,4],3:[1,1,1,1],4:[2,4,8,8]}
    inputs = {"conductors":list(expected),"levels":[2,3,4,5],"ranks":[2,3,4],
              "coefficient_metric":"orthonormal coordinates indexed by sigma_a-sigma_-a"}
    predictions = {"minus_index":expected,"projective_center_sizes":center_sizes,
                   "projective_and_gram_scalar_intersection":"u^r=u^2=1"}
    measured = {"minus_lattices":{},"projective_fibers":{}}
    residuals,checks,spec = {},{},{}
    for m,h in expected.items():
        row = integer_stickelberger(m)
        independently_computed, _ = class_number(m)
        row["relative_class_number"] = independently_computed
        p = 2 if m%2==0 else m
        row["tower_prime"] = p
        row["index_valuation"] = next(e for e in range(row["index"].bit_length()+1) if row["index"]%p**(e+1))
        measured["minus_lattices"][m] = row
        residuals[f"index/{m}"] = row["index"]-h
        checks[f"integrality and normal forms/{m}"] = (row["generator_residual_max"]==0
            and prod(row["smith_diagonal"])==row["index"] and row["lll_unimodular"])
        spec[f"Iwasawa index/{m}"] = row["index"]==h==independently_computed
    for e,r in product(inputs["levels"],inputs["ranks"]):
        key = f"{r}/{e}"
        row = lift_fiber(e,r)
        measured["projective_fibers"][key] = row
        residuals[f"projective/{key}"] = row["projective_action_mismatches"]
        checks[f"explicit center lifts/{key}"] = (row["distinct_lifts"]==len(row["projective_fiber_scalars"])
            and not any(row["determinant_residuals"]) and not row["projective_action_mismatches"])
        spec[f"fiber and scalar Gram invariance/{key}"] = (
            row["distinct_lifts"]==center_sizes[r][e-2]
            and row["gram_preserving_center_scalars"]==
                [u for u,determinant in row["gl_gram_scalars_and_determinants"] if determinant==1]
            and (r!=2 or e<3 or 1+2**(e-1) in row["gram_preserving_center_scalars"])
            and (r!=3 or row["noncentral_gram_collision"]))
    return result(inputs,predictions,measured,residuals,checks,specification_assertions=spec,notes=[
        "The integral multiplier lattice is computed before taking its image under theta. The zero augmentation condition imposes exact anti-invariance without a projection that could change the integral index.",
        "The Hermite ratio is for the shortest vector observed in the LLL basis in minus coordinates. The log-unit lattice, its covering radius, and CDW/PHS runtime are distinct quantities.",
        "The rank-three comparison eliminates the scalar fiber of the projective action. An explicit noncentral orthogonal left multiplier still preserves the ordinary Gram.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME,run))
