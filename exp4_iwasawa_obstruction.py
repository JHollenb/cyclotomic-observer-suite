"""Compute class numbers as exact character products and audit Galois controls."""

from itertools import product
from math import gcd, lcm
from warnings import catch_warnings, simplefilter

import sympy as sp
from sympy.utilities.exceptions import SymPyDeprecationWarning

from common import finish, result

NAME = "exp4_iwasawa_obstruction"
X = sp.Symbol("X")


def unit_basis(m):
    if m==108:
        return (55,29),(2,18)
    if m%2==0:
        return (m-1,5%m),(2,m//4)
    return (int(sp.primitive_root(m)),),(m-1,)


def units_and_coordinates(m):
    generators, orders = unit_basis(m)
    coordinates = {}
    for exponents in product(*(range(order) for order in orders)):
        a = 1
        for g,e in zip(generators,exponents):
            a = a*pow(g,e,m)%m
        coordinates[a] = exponents
    return generators, orders, coordinates


def conductor(exponents, m):
    for f in map(int,sp.divisors(m)):
        reduced = {}
        for a,t in exponents.items():
            b = a%f
            if b in reduced and reduced[b]!=t:
                break
            reduced[b] = t
        else:
            return f,reduced
    raise ArithmeticError("Character conductor is undefined")


def polynomial_coefficients(poly):
    return {int(degree): str(coefficient) for (degree,),coefficient in poly.terms()}


def class_number(m):
    generators, orders, coords = units_and_coordinates(m)
    assert len(coords)==int(sp.totient(m))
    order = lcm(*orders)
    cyclotomic = sp.Poly(sp.cyclotomic_poly(order,X), X, domain=sp.QQ)
    h = sp.Poly(2 if m==108 else 1, X, domain=sp.QQ)*(m if m%2==0 else 2*m)
    rows = []
    for label in product(*(range(d) for d in orders)):
        exponents = {a: sum(i*j*(order//d) for i,j,d in zip(label,coordinates,orders))%order
                     for a,coordinates in coords.items()}
        if exponents[m-1]!=order//2:
            continue
        f, values = conductor(exponents,m)
        b = sp.Poly(sum(sp.Rational(a,f)*X**t for a,t in values.items()), X, domain=sp.QQ).rem(cyclotomic)
        h = (h*(-b/2)).rem(cyclotomic)
        rows.append({"character": label, "conductor": f, "B1_coefficients": polynomial_coefficients(b)})
    assert h.degree()==0 and h.nth(0).q==1
    return int(h.nth(0)), dict(generators=generators, generator_orders=orders,
        cyclotomic_root_order=order, cyclotomic_polynomial=str(cyclotomic.as_expr()), odd_characters=rows,
        unit_index_Q=2 if m==108 else 1, roots_of_unity=m if m%2==0 else 2*m)


def valuation(a,p):
    if a==0:
        return None
    v=0
    while a%p==0:
        a//=p
        v+=1
    return v


def irregular(p):
    mods = {}
    for k in range(2,p-2,2):
        b = sp.bernoulli(k)
        mods[k] = int(b.p)*pow(int(b.q),-1,p)%p
    g = int(sp.primitive_root(p))
    log = {pow(g,j,p):j for j in range(p-1)}
    modulus = p**5
    teich = pow(g,p**4,modulus)
    actions = {}
    for k,value in mods.items():
        if value:
            continue
        numerator = sp.Poly(sum(a*X**((log[a]*(k-1))%(p-1)) for a in range(1,p)),X)
        numerator = numerator.rem(sp.Poly(sp.cyclotomic_poly(p-1,X),X))
        num_mod = int(numerator.eval(teich))%modulus
        assert num_mod%p==0
        action_mod = num_mod//p
        actions[k] = dict(eigenspace_exponent=1-k, primitive_generator=g,
            exact_numerator_coefficients=polynomial_coefficients(numerator), exact_denominator=p,
            algebraic_root="Teichmuller lift of primitive_generator",
            teichmuller_generator_mod_p5=teich, action_mod_p4=action_mod,
            valuation=valuation(action_mod,p))
    return mods, actions


def conductor_108_characters():
    m,p = 108,19
    _,orders,coords = units_and_coordinates(m)
    g = int(sp.primitive_root(p))
    rows = []
    for label in product(*(range(d) for d in orders)):
        exponents = {a: sum(i*j*((p-1)//d) for i,j,d in zip(label,c,orders))%(p-1)
                     for a,c in coords.items()}
        if exponents[m-1]!=(p-1)//2:
            continue
        f,values = conductor(exponents,m)
        b1_inverse = sum(a*pow(g,-t,p) for a,t in values.items())*pow(f,-1,p)%p
        full = sum(a*pow(g,-t,p) for a,t in exponents.items())*pow(m,-1,p)%p
        rows.append(dict(label=label, conductor=f, primitive_inverse_character_B1_mod_19=b1_inverse,
                         full_Stickelberger_action_mod_19=full, kernel=sorted(a for a,t in exponents.items() if t==0),
                         values={a:pow(g,t,p) for a,t in exponents.items()}))
    return rows


def ntru(p):
    f = sp.Poly(X**p-X-1, X)
    disc = int(f.discriminant())
    sign = (-1)**(p*(p-1)//2)
    expected = sign*(p**p-(p-1)**(p-1))
    requested = sign*(p**p+(p-1)**(p-1))
    sample = []
    q = 1
    witnesses = {"transposition": [], "p_cycle": [], "p_minus_1_cycle": []}
    quadratic_reductions = []
    while len(sample)<50:
        q = int(sp.nextprime(q))
        if disc%q==0:
            continue
        reduction = sp.Poly(f, modulus=q)
        with catch_warnings():
            simplefilter("ignore",SymPyDeprecationWarning)
            factors = reduction.factor_list()[1]
        cycles = sorted([factor.degree() for factor,m in factors for _ in range(m)])
        sample.append(dict(prime=q, cycle_type=cycles, squarefree=all(m==1 for _,m in factors)))
        if cycles.count(2)==1 and all(d==2 or d%2==1 for d in cycles):
            witnesses["transposition"].append(q)
        if cycles==[p]:
            witnesses["p_cycle"].append(q)
        if cycles==[1,p-1]:
            witnesses["p_minus_1_cycle"].append(q)
        if reduction.rem(sp.Poly(X**2+1,X,modulus=q)).is_zero:
            quadratic_reductions.append(q)
    irreducible = bool(f.is_irreducible)
    # A transitive group of prime degree is primitive. Conjugates of a
    # transposition generate the symmetric group on each connected component
    # of their edge graph. Primitivity forces one component.
    symmetric = irreducible and bool(witnesses["transposition"])
    return dict(irreducible=irreducible, discriminant=disc, corrected_discriminant=expected,
        prompt_discriminant=requested, discriminant_residual=disc-expected,
        prompt_discriminant_residual=disc-requested, frobenius_sample=sample,
        witness_primes=witnesses, symmetric_group_proved=symmetric,
        x2_plus_1_remainder_over_Q=str(f.rem(sp.Poly(X**2+1,X)).as_expr()),
        x2_plus_1_divides_reduction_at=quadratic_reductions,
        roots_of_unity=[1,-1], generated_field_quadratic_subfield=False,
        galois_closure_quadratic_subfield="Q(sqrt(discriminant))")


def non_semistable_control():
    # In both complex embeddings the Hermitian product of the rational and
    # imaginary basis vectors has trace zero.
    root = sp.sqrt(-5)
    basis = (sp.Integer(1),root)
    gram = sp.Matrix(2,2,lambda i,j:(
        basis[i]*sp.conjugate(basis[j])+sp.conjugate(basis[i])*basis[j]).expand())
    minimum = int(gram[0,0])
    minimizing_vectors = []
    # A norm at most 2 forces both integer coordinates to be at most one
    # in magnitude, since the two positive diagonal entries are at least 2.
    for a,b in product(range(-1,2),repeat=2):
        if (a,b)!=(0,0) and (sp.Matrix([[a,b]])*gram*sp.Matrix([a,b]))[0]<=minimum:
            minimizing_vectors.append([a,b])
    root_action = sp.Matrix([[0,-5],[1,0]])
    cyclotomic = {}
    for n in (2,4,8):
        generator = sp.zeros(n)
        for j in range(n-1):
            generator[j+1,j] = 1
        generator[0,n-1] = -1
        traces = {exponent:sp.trace(generator**exponent) for exponent in range(1-n,n)}
        canonical_gram = sp.Matrix(n,n,lambda i,j:traces[j-i])
        cyclotomic[n] = {
            "charpoly":str(generator.charpoly(X).as_expr()),
            "irreducible":generator.charpoly(X).as_poly().is_irreducible,
            "canonical_gram":[list(map(int,row)) for row in canonical_gram.tolist()],
            "canonical_gram_residual":int(sum(a!=0 for a in canonical_gram-n*sp.eye(n))),
            "isometry_residual":int(sum(a!=0 for a in generator.T*canonical_gram*generator-canonical_gram)),
        }
    return {
        "gram":[list(map(int,row)) for row in gram.tolist()],
        "basis_norm_squared":[int(gram[j,j]) for j in range(2)],
        "whole_normalized_determinant_fourth_power":int(gram.det()),
        "line_normalized_determinant_fourth_power":minimum**2,
        "quotient_normalized_determinant_squared":int(gram[1,1]),
        "normalized_determinant_fourth_power_gap":int(gram.det())-minimum**2,
        "whole_normalized_determinant":str(sp.root(gram.det(),4)),
        "line_normalized_determinant":str(sp.sqrt(minimum)),
        "minimum_vectors":minimizing_vectors,
        "filtration_ranks":[0,1,2],
        "multiplication_image_of_one":[int(a) for a in root_action[:,0]],
        "cyclotomic_canonical_controls":cyclotomic,
    }


def run():
    expected = {4:1,8:1,16:1,32:1,64:17,108:19}
    irregular_indices = {37:32,59:44,67:58}
    inputs = {"dyadic_conductors":[4,8,16,32,64], "irregular_primes":list(irregular_indices),
              "cyclotomic_108": {"conductor":108,"residue_prime":19,"base_109":109},
              "ntru_degrees":[7,11,13,17], "unramified_primes_per_degree":50}
    predictions = {"class_numbers":expected,"irregular_indices":irregular_indices,
                   "conductor_108_primitive_kernel":[1,53], "ntru_galois_group":"S_p"}
    measured = {"class_numbers":{},"irregular":{},"ntru":{}}
    residuals,checks = {},{}
    for m in [*expected,*irregular_indices]:
        h, character_data = class_number(m)
        p = 19 if m==108 else (m if m in irregular_indices else 2)
        measured["class_numbers"][m] = dict(h_minus=h, prime=p, v_p=valuation(h,p), **character_data)
        if m in expected:
            residuals[f"class_number/{m}"]=h-expected[m]
            checks[f"class_number/{m}"] = h==expected[m]
        else:
            mods, actions = irregular(p)
            measured["irregular"][p] = dict(bernoulli_mod_p=mods, stickelberger_actions=actions,
                                           lambda_minus_lower_bound=len(actions))
            checks[f"irregular/{p}"] = list(actions)==[irregular_indices[p]] and h%p==0
            checks[f"Stickelberger/{p}"] = all(row["action_mod_p4"]%p==0 for row in actions.values())
    measured["class_numbers"][108]["v_109"] = valuation(measured["class_numbers"][108]["h_minus"],109)
    measured["dyadic_iwasawa"] = {"lambda_2": 0, "mu_2": 0, "basis": "Weber's all-level oddness theorem"}
    chars = conductor_108_characters()
    measured["conductor_108"] = chars
    vanishing = [r for r in chars if r["primitive_inverse_character_B1_mod_19"]==0]
    full_vanishing = [r for r in chars if r["full_Stickelberger_action_mod_19"]==0]
    measured["conductor_108_zero_characters"] = {"primitive_formula":vanishing,"full_element":full_vanishing}
    checks["unique primitive-normalized character at 108"] = len(vanishing)==1 and vanishing[0]["kernel"]==[1,53]
    for p in inputs["ntru_degrees"]:
        row=ntru(p)
        measured["ntru"][p]=row
        residuals[f"discriminant/{p}"]=row["discriminant_residual"]
        checks[f"ntru/{p}"] = row["irreducible"] and row["symmetric_group_proved"] and row["discriminant_residual"]==0
        checks[f"ntru/{p}/sample"] = len(row["frobenius_sample"])==50 and all(
            r["squarefree"] and sum(r["cycle_type"])==p for r in row["frobenius_sample"])
        checks[f"ntru/{p}/roots of unity"] = row["x2_plus_1_remainder_over_Q"]!="0" and p%2==1
    stability = non_semistable_control()
    inputs["paper1_non_semistable_control"] = {"ring":"Z[sqrt(-5)]","metric":"sum over both complex embeddings",
                                              "cyclotomic_degrees":[2,4,8]}
    predictions["paper1_non_semistable_control"] = {"basis_norm_squared":[2,10],"normalized_determinant_fourth_power":20,
                                                    "canonical_first_line":"Z*1"}
    measured["paper1_non_semistable_control"] = stability
    residuals["paper1_non_semistable_control"] = {
        "basis_gram":[[v-w for v,w in zip(row,expected_row)]
                      for row,expected_row in zip(stability["gram"],[[2,0],[0,10]])],
        "norm_fourth_power":stability["whole_normalized_determinant_fourth_power"]-20,
        "cyclotomic_isometries":{n:row["isometry_residual"]
                                for n,row in stability["cyclotomic_canonical_controls"].items()},
    }
    checks["canonical embedding and cyclotomic action"] = (
        stability["gram"]==[[2,0],[0,10]] and all(
            row["irreducible"] and row["canonical_gram_residual"]==row["isometry_residual"]==0
        for row in stability["cyclotomic_canonical_controls"].values()))
    return result(inputs,predictions,measured,residuals,checks,specification_assertions={
        "Paper 1 non-semistable control has a unique shortest line that is not ring invariant": (
            stability["normalized_determinant_fourth_power_gap"]==16
            and stability["minimum_vectors"]==[[-1,0],[1,0]]
            and stability["quotient_normalized_determinant_squared"]==10
            and stability["multiplication_image_of_one"]==[0,1]),
        "disc(X^p-X-1) equals (-1)^(p(p-1)/2) times (p^p-(p-1)^(p-1))": all(
            row["discriminant"] == row["corrected_discriminant"] for row in measured["ntru"].values()
        ),
        "all requested Frobenius witnesses found for every degree": all(
            all(r["witness_primes"].values()) for r in measured["ntru"].values()),
        "full conductor-108 Stickelberger element has a unique zero character": len(full_vanishing)==1,
    },notes=[
        "The class-number product is evaluated in an exact rational cyclotomic quotient, using each character's primitive conductor. The finite dyadic values are consistent with the all-level oddness theorem; finite values alone do not establish Iwasawa invariants.",
        "The p-adic Stickelberger action uses the inverse character omega^(2j-1) on sigma_a. The exact polynomial and Teichmuller-root specification define the full algebraic value.",
        "The generated non-Galois field has odd prime degree, so a non-real root of unity (even degree) cannot occur. The S_p splitting field does have a quadratic discriminant subfield.",
    ])


if __name__=="__main__":
    raise SystemExit(finish(NAME,run))
