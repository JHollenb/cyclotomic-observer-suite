"""Relative norm reads and exact conjugate Fourier-bin ranks."""

from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from common import finish, negacyclic, pi_power, pi_valuation, result, ring_power

NAME = "exp3_dyadic_descent"


def add(a, b, sign=1):
    return tuple(x+sign*y for x,y in zip(a,b))


def tau(a):
    return tuple(x if i%2 == 0 else -x for i,x in enumerate(a))


def conjugate(a):
    return (a[0],) + tuple(-x for x in a[:0:-1])


def rel_norm(a):
    return negacyclic(a, tau(a))[::2]


def displaced(a, h):
    return add(add(rel_norm(add(a,h)), rel_norm(a), -1), rel_norm(h), -1)


def lift_lower(a):
    return tuple(value for coefficient in a for value in (coefficient,0))


def lower_valuation(a):
    upper = pi_valuation(lift_lower(a))
    return upper//2 if upper is not None else None


def observations(a, offsets):
    return [displaced(a,h) for h in offsets]


def recover(reads, n):
    """Undo the two trace coordinates for offsets h and X*h, recovering x*tau(h)."""
    even, odd_read = reads
    # Tr(X*value) negated is the second read; undo multiplication by X^2 downstairs.
    odd = negacyclic(tuple(-v//2 for v in odd_read), (0,)*(n//2-1)+(-1,))
    return tuple(v for pair in zip((v//2 for v in even), odd) for v in pair)


def scalar_rows(k):
    n = 2**(k-1)
    zeta = (0,1)+(0,)*(n-2)
    rows = []
    for e,s,unit_power,offset_power in product((1,2,3),(1,2),range(4),range(2)):
        x = negacyclic(pi_power(n,e), ring_power(zeta,unit_power))
        h = negacyclic(pi_power(n,s), ring_power(zeta,offset_power))
        reads = observations(x, [h,negacyclic(zeta,h)])
        cross = negacyclic(x,tau(h))
        trace = add(cross,tau(cross))[::2]
        recovered = recover(reads, n)
        recovered_x = negacyclic(recovered, ring_power(zeta,(n+1)*(-offset_power)%(2*n)))
        for _ in range(s):
            numerator = negacyclic(recovered_x, tuple((-1)**i for i in range(n)))
            assert all(v%2==0 for v in numerator)
            recovered_x = tuple(v//2 for v in numerator)
        valuation = lower_valuation(reads[0])
        lower_bound = (e+s+n)//2
        rows.append(dict(e=e,s=s,unit_power=unit_power,offset_power=offset_power,
                         x=x,h=h,norm=rel_norm(x),opposite_norm=rel_norm(tuple(-v for v in x)),
                         norm_valuation=lower_valuation(rel_norm(x)), reads=reads,
                         first_read_valuation=valuation, trace_ideal_lower_bound=lower_bound,
                         excess_valuation=None if valuation is None else valuation-lower_bound,
                         first_read_sign_sensitive=any(reads[0]), trace_residual=add(reads[0],trace,-1),
                         two_read_cross_residual=add(recovered,cross,-1),
                         recovered_x_residual=add(recovered_x,x,-1)))
    return rows


def gram(matrix):
    r = len(matrix)
    return [[tuple(map(sum, zip(*(negacyclic(conjugate(matrix[h][i]), matrix[h][j])
                                  for h in range(r))))) for j in range(r)] for i in range(r)]


def gram_row(k,r):
    n = 2**(k-1)
    one, zero = (1,)+(0,)*(n-1), (0,)*n
    zeta = (0,1)+(0,)*(n-2)
    B = [[one if i == j else zero for j in range(r)] for i in range(r)]
    if r > 1:
        B[0][1] = zeta
    else:
        B[0][0] = add((2,)+(0,)*(n-1),zeta)
    G = gram(B)
    twin = gram([[tau(a) for a in row] for row in B])
    observations_by_entry = [[observations(a,[one,zeta]) for a in row] for row in G]
    reconstructed = [[recover(reads,n) for reads in row] for row in observations_by_entry]
    first_collision = all(rel_norm(a) == rel_norm(b) and displaced(a,one) == displaced(b,one)
                          for gr,tr in zip(G,twin) for a,b in zip(gr,tr))
    m = 3*n+4
    lower_precision = (m+1)//2+n//2
    coefficient_modulus = 2**((lower_precision+n//2-1)//(n//2))
    finite_reads = [[[tuple(coefficient % coefficient_modulus for coefficient in read)
                      for read in reads] for reads in row] for row in observations_by_entry]
    recovered_mod_m = [[recover(reads,n) for reads in row] for row in finite_reads]
    finite_residual_valuations = [[pi_valuation(add(a,b,-1)) for a,b in zip(gr,rr)]
                                  for gr,rr in zip(G,recovered_mod_m)]
    differs_mod_m = any(v is not None and v<m
                        for gr,tr in zip(G,twin) for a,b in zip(gr,tr)
                        for v in [pi_valuation(add(a,b,-1))])
    singular_b = pi_power(n,(m+1)//2)
    singular_gram = negacyclic(conjugate(singular_b),singular_b)
    required = 0 if (k,r) == (2,1) else 2
    baseline_candidates = None
    if required == 0:
        lower_modulus = 2**lower_precision
        baseline = rel_norm(G[0][0])[0] % lower_modulus
        baseline_candidates = sorted({g%2**((m+1)//2) for g in range(1,lower_modulus,4)
                                      if g*g%lower_modulus==baseline})
    return {
        "m": m, "B": B, "gram": G, "tau_twin_gram": twin, "projection_offsets": [one,zeta],
        "relative_norm_entries": [[rel_norm(a) for a in row] for row in G],
        "displaced_entries": observations_by_entry,
        "first_read_collision": first_collision, "twin_gram_distinct_mod_m": differs_mod_m,
        "minimum_perturbations_in_fixture_model": required,
        "gaussian_baseline_gram_residues": baseline_candidates,
        "zero_read_ambiguous_on_invertible_grams": differs_mod_m,
        "lower_read_precision": lower_precision,
        "lower_coefficient_modulus": coefficient_modulus,
        "finite_displaced_entries": finite_reads,
        "finite_reconstruction_residual_valuations": finite_residual_valuations,
        "one_read_count_is_for_offset_1_in_this_schedule": True,
        "row_permutation_preserves_gram": gram(B[::-1]) == G,
        "singular_model_counterexample": {"nonzero_B_entry": singular_b,
            "B_valuation": pi_valuation(singular_b), "gram_valuation": pi_valuation(singular_gram)},
        "reconstruction_residual": [[add(a,b,-1) for a,b in zip(gr,rr)] for gr,rr in zip(G,reconstructed)],
    }


def shell(k,q):
    n = 2**(k-1)
    X = sp.Symbol("X")
    roots = [a for a in range(q) if (pow(a,n,q)+1)%q == 0]

    def signed_norm(a):
        if len(a) == 2:
            return a[0]**2+a[1]**2
        return signed_norm(rel_norm(a))

    # All prime generators are conjugates of the first small norm-q element.
    if (k,q) == (2,109):
        seed = (3,10)
    else:
        seed = next(a for a in product(range(-4,5),repeat=n) if signed_norm(a)==q)
    generators = []
    for exponent in range(1,2*n,2):
        out = [0]*n
        for j,a in enumerate(seed):
            power = j*exponent
            out[power%n] += (-1)**(power//n)*a
        generators.append(tuple(out))
    zeta = (0,1)+(0,)*(n-2)
    modes = sorted({negacyclic(negacyclic(generators[i],generators[j]),ring_power(zeta,u))
                    for i,j in combinations_with_replacement(range(n),2)
                    for u in range(2*n)})
    lifted = roots
    rows = {}
    for e in (1,2,3):
        modulus = q**e
        if e>1:
            lifted = [next(a+b*(q**(e-1)) for b in range(q)
                           if (pow(a+b*q**(e-1),n,modulus)+1)%modulus==0) for a in lifted]
        bin_rows = []
        bins_by_embedding = []
        results = []
        for t,root in enumerate(lifted,1):
            labels = [sum(a*pow(root,i,modulus) for i,a in enumerate(mode))%modulus for mode in modes]
            bins_by_embedding.append(labels)
            bin_rows.extend([int(label==b) for label in labels] for b in sorted(set(labels)))
            rank = DomainMatrix.from_Matrix(sp.Matrix(bin_rows)).rank()
            results.append(dict(t=t, rank=rank, nullity=len(modes)-rank, bin_rows=len(bin_rows)))
        rows[e] = dict(lifted_roots=lifted, bins_by_embedding=bins_by_embedding, ranks=results)
    return dict(seed=seed, seeds_norms=[signed_norm(a) for a in generators],
                vanishing_roots=[[root for root in roots if sum(a*pow(root,i,q) for i,a in enumerate(g))%q==0]
                                 for g in generators],
                generators=generators, modes=modes, wrong_norm_modes=sum(signed_norm(a)!=q*q for a in modes),
                cyclotomic_polynomial=str(X**n+1), levels=rows)


def run():
    inputs = {"k": [2,3,4,5], "e": [1,2,3], "s": [1,2], "ranks": [1,2,3,4],
              "shells": [[2,109],[2,17],[3,17]], "shell_depths": [1,2,3],
              "shell_representatives": "products of chosen prime generators, rotated by torsion units"}
    predictions = {"norm_valuation": "e downstairs and 2e upstairs",
                   "trace_ideal_valuation": "floor((e+s+d)/2) downstairs, d=2^(k-1)",
                   "gaussian_one_line": [5,9,12], "gaussian_two_lines": [9,12,12]}
    measured, residuals, checks = {"scalar":{},"gram":{},"shells":{}}, {}, {}
    for k in inputs["k"]:
        scalar = scalar_rows(k)
        measured["scalar"][k] = scalar
        errors = sum(row["norm_valuation"]!=row["e"] or row["norm"]!=row["opposite_norm"]
            or any(row["trace_residual"]) or any(row["two_read_cross_residual"]) or any(row["recovered_x_residual"])
            or (row["excess_valuation"] is not None and row["excess_valuation"]<0) for row in scalar)
        residuals[f"scalar/{k}"] = errors
        checks[f"scalar/{k}/norm and traces"] = errors==0
        min_by_pair = {(e,s): min(row["first_read_valuation"] for row in scalar
                       if row["e"]==e and row["s"]==s and row["first_read_valuation"] is not None)
                       for e,s in product(inputs["e"],inputs["s"])}
        checks[f"scalar/{k}/trace ideal bound attained"] = all(
            v==(e+s+2**(k-1))//2 for (e,s),v in min_by_pair.items())
        for r in inputs["ranks"]:
            label = f"{k}/{r}"
            row = gram_row(k,r)
            measured["gram"][label] = row
            checks[f"gram/{label}"] = (
                all(not any(a) for gr in row["reconstruction_residual"] for a in gr)
                and row["first_read_collision"] and row["twin_gram_distinct_mod_m"] == (row["minimum_perturbations_in_fixture_model"]==2)
                and all(v is None or v>=row["m"] for gr in row["finite_reconstruction_residual_valuations"] for v in gr)
                and (row["gaussian_baseline_gram_residues"] is None or
                     row["gaussian_baseline_gram_residues"] == [row["gram"][0][0][0] % 2**((row["m"]+1)//2)])
                and row["row_permutation_preserves_gram"]
                and row["singular_model_counterexample"]["B_valuation"] < row["m"]
                <= row["singular_model_counterexample"]["gram_valuation"])
    for k,q in inputs["shells"]:
        label = f"{k}/{q}"
        row = shell(k,q)
        measured["shells"][label] = row
        n = 2**(k-1)
        checks[f"{label}/shell"] = (len(row["modes"])==2*n*n*(n+1)//2
            and row["seeds_norms"]==[q]*n and row["wrong_norm_modes"]==0
            and len({tuple(r) for r in row["vanishing_roots"] if len(r)==1})==n)
        if k==2:
            for t, name in ((1,"gaussian_one_line"),(2,"gaussian_two_lines")):
                errors = [row["levels"][e]["ranks"][t-1]["rank"]-want
                          for e,want in enumerate(predictions[name],1)]
                residuals[f"{label}/{t}"] = errors
                checks[f"{label}/Gaussian ranks/{t}"] = not any(errors)
    return result(inputs,predictions,measured,residuals,checks,specification_assertions={
        "Two displaced reads at (h, Xh) recover the signed scalar x exactly": all(
            not any(row["two_read_cross_residual"]) and not any(row["recovered_x_residual"])
            for rows in measured["scalar"].values() for row in rows
        ),
    },notes=[
        "A single relative trace has a kernel. Two offsets h and Xh recover x*tau(h) at adequate read precision, after which the known h can be divided out.",
        "The Gram count refers to the fixed offset schedule (1, X). At k=2 and r=1, an invertible Gaussian Gram is an integer congruent to 1 mod 4. Its square at the declared read precision already determines it mod pi^m.",
        "Gram projections use entrywise relative norms of G with displaced entry reads. On invertible square B, equal G implies left unitary equivalence. The vanishing singular fixture obstructs that implication for Gram data at fixed precision on arbitrary B.",
        "The zeta8 shell is finite modulo the choice of one generator per ideal and torsion rotations. Unrestricted elements of fixed field norm include infinitely many non-torsion unit rotations.",
        "Integer bin incidence matrices have the same column kernel as complete discrete Fourier samples for each embedding; rational rank is computed after the invertible Fourier row change.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME,run))
