"""Batched full-coordinate replay of symmetric and Hermitian phase graphs."""

from itertools import combinations

import numpy as np
from scipy.fft import fftn
from sympy import Matrix, gcd, Poly, Symbol
from sympy.matrices.exceptions import NonInvertibleMatrixError

from common import finish, negacyclic, result

NAME = "exp6_bridge1_gram_linearization"
TOL = 1e-14
BATCH = 32


def conjugate(a):
    return (a[0],)+tuple(-v for v in a[:0:-1])


def add(u,v,q,sign=1):
    return tuple((a+sign*b)%q for a,b in zip(u,v))


def q_matrix(rows,n,q):
    return [[tuple(v%q for v in (value if isinstance(value,tuple) else (value,))+(0,)*n)[:n]
             for value in row] for row in rows]


def ring_form(a,b,Q,n,q,hermitian):
    r = len(Q)
    out = (0,)*n
    for i in range(r):
        left = tuple(a[i*n:(i+1)*n])
        if hermitian:
            left = conjugate(left)
        for j in range(r):
            right = tuple(b[j*n:(j+1)*n])
            out = add(out,negacyclic(left,negacyclic(Q[i][j],right,q),q),q)
    return out


def exact_identity(Q,n,q,model):
    r = len(Q)
    d = n*r
    hermitian = model=="hermitian"
    zeta = (0,)*(n//2)+(1,)+(0,)*(n//2-1)
    basis = [tuple(int(i==j) for i in range(2*d)) for j in range(2*d)]
    cases = [*basis,*(add(a,b,q) for a,b in combinations(basis,2))]
    mismatches = 0

    def quadratic(a,b):
        return ring_form(a,b,Q,n,q,hermitian)

    for case in cases:
        u,v = case[:d],case[d:]
        w = v if hermitian else sum((negacyclic(zeta,v[i*n:(i+1)*n],q) for i in range(r)),())
        a,b = add(u,w,q),add(u,w,q,-1)
        target = add(quadratic(u,u),quadratic(v,v),q,-1 if hermitian else 1)
        difference = add(quadratic(a,b),target,q,-1)
        mismatches += int(bool(difference[0] if hermitian else any(difference)))
    cross = 0
    if hermitian:
        for i in range(d):
            for j in range(d):
                a,b = basis[i][:d],basis[j][:d]
                cross += int((quadratic(a,b)[0]-quadratic(b,a)[0])%q != 0)
    return {"quadratic_coefficient_checks":len(cases),"quadratic_mismatches":mismatches,
            "trace_cross_basis_checks":d*d if hermitian else 0,"trace_cross_mismatches":cross}


class PhaseSpace:
    def __init__(self,n,q,Q):
        self.n,self.q,self.r = n,q,len(Q)
        self.d = n*self.r
        self.shape = (q,)*self.d
        self.size = q**self.d
        self.strides = q**np.arange(self.d-1,-1,-1,dtype=np.int64)
        self.vectors = np.indices(self.shape,dtype=np.int64).reshape(self.d,-1).T
        self.Q = Q
        self.zeta = (0,)*(n//2)+(1,)+(0,)*(n//2-1)
        z_shifts = [negacyclic(self.zeta,tuple(int(i==j) for i in range(n)),q) for j in range(n)]
        self.zeta_matrix = np.array(z_shifts,dtype=np.int64)
        linear = np.empty((self.d,self.d),dtype=np.int64)
        for i in range(self.r):
            for j in range(self.r):
                for k in range(n):
                    e = tuple(int(l==k) for l in range(n))
                    linear[j*n+k,i*n:(i+1)*n] = negacyclic(Q[i][j],e,q)
        self.linear = linear
        self.images = self.indices(self.vectors@linear)
        self.phases = self.exponents(False)
        self.root = np.exp(2j*np.pi*np.arange(q)/q)

    def indices(self,vectors):
        return (vectors%self.q)@self.strides

    def dual(self,vectors,hermitian):
        if hermitian:
            return vectors*self.n%self.q
        blocks = vectors.reshape(-1,self.r,self.n).copy()
        blocks[:,:,1:] = -blocks[:,:,1:][:,:,::-1]
        return blocks.reshape(-1,self.d)*self.n%self.q

    def exponents(self,hermitian):
        return np.sum(self.dual(self.vectors,hermitian)*(self.vectors@self.linear),axis=1)%self.q

    def transformed(self,model,amplitudes=None,hermitian=False):
        q,n,N = self.q,self.n,self.size
        opposite = model=="conjugate"
        inverse_dual = np.argsort(self.indices(self.dual(self.vectors,hermitian)))
        phases = self.exponents(hermitian) if hermitian else self.phases
        two_inv = pow(2,-1,q)
        multipliers = self.zeta_matrix
        frequency_image = self.indices(self.dual(self.vectors[self.images],hermitian))
        outcomes = np.empty(N,dtype=np.int64)
        error_squared = graph_mass = entropy = max_probability = max_error = 0.0
        exact_phase_mismatches = 0
        image_duals = self.dual(self.vectors[self.images],hermitian)
        for start in range(0,N,BATCH):
            a = self.vectors[start:start+BATCH]
            rows = np.arange(len(a))
            b = self.vectors
            u = self.indices(two_inv*(a[:,None,:]+b[None,:,:]))
            v = two_inv*(a[:,None,:]-b[None,:,:])
            if not opposite:
                v = -(v.reshape(-1,n)@multipliers).reshape(v.shape)
            v = self.indices(v)
            if amplitudes is None:
                exact_phases = (phases[u]+(-1 if opposite else 1)*phases[v])%q
                target_phases = image_duals[start:start+len(a)]@b.T%q
                exact_phase_mismatches += int(np.count_nonzero(exact_phases!=target_phases))
                pair = self.root[exact_phases]/N
            else:
                pair = amplitudes[u]*amplitudes[v]
            out = fftn(pair.reshape((len(a),*self.shape)),axes=tuple(range(1,self.d+1)),
                       norm="ortho").reshape(len(a),N)
            probability = abs(out)**2
            expected = frequency_image[start:start+len(a)]
            graph_mass += float(probability[rows,expected].sum())
            outcomes[start:start+len(a)] = inverse_dual[np.argmax(probability,axis=1)]
            out[rows,expected] -= N**-0.5
            error_squared += float(np.sum(abs(out)**2))
            max_error = max(max_error,float(np.max(abs(out))))
            if amplitudes is not None:
                row_mass = probability.sum(axis=1)
                conditional = probability/row_mass[:,None]
                positive = conditional>0
                terms = np.zeros_like(conditional)
                terms[positive] = -conditional[positive]*np.log2(conditional[positive])
                entropy += float(row_mass@terms.sum(axis=1))
                max_probability += float(row_mass@conditional.max(axis=1))
        return outcomes,dict(vector_residual=error_squared**0.5,max_entry_residual=max_error,
            graph_probability=graph_mass,exact_trace_phase_mismatches=exact_phase_mismatches,conditional_entropy_bits=entropy,
            weighted_max_conditional_probability=max_probability)

    def recover(self,outcomes):
        q,n,r = self.q,self.n,self.r
        rng = np.random.default_rng(0)
        attempts = 0

        def expanded(indices):
            columns = []
            for idx in indices:
                vector = self.vectors[idx].tolist()
                for k in range(n):
                    monomial = tuple(int(i==k) for i in range(n))
                    columns.append(sum((negacyclic(monomial,vector[i*n:(i+1)*n],q)
                                        for i in range(r)),()))
            return Matrix(columns).T

        while attempts<512:
            attempts += 1
            chosen = rng.choice(self.size,r,replace=False).tolist()
            try:
                inverse = expanded(chosen).inv_mod(q)
            except NonInvertibleMatrixError:
                continue
            reconstructed = expanded(outcomes[chosen]) * inverse % q
            action = np.array(reconstructed.tolist(),dtype=np.int64).T
            kernel = np.flatnonzero(self.indices(self.vectors@action)==0)
            expected = np.flatnonzero(self.images==0)
            expected_matrix = Matrix(self.linear.T.tolist())
            return dict(input_indices=chosen,output_indices=outcomes[chosen].tolist(),attempts=attempts,
                exact_matrix_residual=int(sum(a!=b for a,b in zip(reconstructed,expected_matrix))),
                reconstructed_ring_matrix=[[action[j*n,i*n:(i+1)*n].tolist() for j in range(r)] for i in range(r)],
                kernel_size=len(kernel),kernel_labels=kernel.tolist(),
                exact_kernel_residual=len(set(kernel)^set(expected)))
        raise ArithmeticError("sampled graph inputs failed to contain a module basis")


def class_state_control(space):
    """Compare an odd-modulus Gaussian class-label toy with a phase graph."""
    q,N = space.q,space.size
    centered = (space.vectors+q//2)%q-q//2
    energies = np.sum(centered**2,axis=1)
    tags = sorted({int(e) for e in energies if 0<e<=5})
    u = space.indices(pow(2,-1,q)*(space.vectors[:,None,:]+space.vectors[None,:,:]))
    v = space.indices(-pow(2,-1,q)*((space.vectors[:,None,:]-space.vectors[None,:,:])@space.zeta_matrix))
    gaussian = np.exp(-energies/2)*(np.isin(energies,tags))
    gaussian /= np.linalg.norm(gaussian)
    sectors = [gaussian*(energies==tag) for tag in tags]

    def read(second_register_rows):
        return fftn(second_register_rows.reshape(N,q,q),axes=(1,2),norm="ortho").reshape(N,N)

    class_probabilities = sum(abs(read(left[u]*right[v]))**2 for left in sectors for right in sectors)
    phase = space.root[space.phases]/np.sqrt(N)
    phase_probabilities = abs(read(phase[u]*phase[v]))**2

    def conditional_entropy(probabilities):
        row_mass = probabilities.sum(axis=1,keepdims=True)
        conditional = np.divide(probabilities,row_mass,out=np.zeros_like(probabilities),where=row_mass>0)
        positive = conditional>0
        terms = np.zeros_like(conditional)
        terms[positive] = -probabilities[positive]*np.log2(conditional[positive])
        return float(terms.sum())

    frequencies = space.indices(space.dual(space.vectors[space.images],False))
    graph_mass = float(phase_probabilities[np.arange(N),frequencies].sum())
    # In the a=0, both-tags=1 sector, the pre-Fourier row has nonzero
    # entries only where both representatives have energy one.
    exact_support = int(np.count_nonzero((energies[u[0]]==1)&(energies[v[0]]==1)))
    return {
        "tags":tags,"gaussian_exponent":"-squared_norm/2","cutoff":5,"auxiliary_T":[1],
        "class_entropy_bits":conditional_entropy(class_probabilities),
        "phase_entropy_bits":conditional_entropy(phase_probabilities),
        "class_norm_residual":abs(float(class_probabilities.sum())-1),
        "phase_norm_residual":abs(float(phase_probabilities.sum())-1),
        "phase_graph_mass_residual":abs(graph_mass-1),
        "class_graph_mass":float(class_probabilities[np.arange(N),frequencies].sum()),
        "exact_witness":{"a":0,"tags":[1,1],"pre_fft_row_nonzeros":exact_support,"row_width":N},
    }


def run():
    X = Symbol("X")
    cases = [
        ("symmetric/5/2/2",2,5,[[1,(1,2)],[(1,2),(2,1)]],"symmetric",True),
        ("singular/5/2/2",2,5,[[1,(2,1)],[(2,1),(3,4)]],"symmetric",False),
        ("symmetric/3/4/1",4,3,[[(0,1)]],"symmetric",True),
        ("symmetric/3/4/2",4,3,[[1,(0,1)],[(0,1),(1,0,1)]],"symmetric",True),
        ("symmetric/3/2/2",2,3,[[1,(0,1)],[(0,1),0]],"symmetric",True),
        *((f"hermitian/{q}/2/2",2,q,[[2,(1,1)],[(1,-1),3]],"hermitian",True) for q in (3,5)),
    ]
    inputs = {"cases":{},"seed":0,"row_batch":BATCH,"tolerance":TOL,
              "real_control":{"q":5,"n":2,"rank":1,"alpha":0.4}}
    predictions = {"single_copy":"uniform on the additive image of Q",
                   "two_copy":"graph of Q, including when singular",
                   "hermitian":"conjugate-pair trace quadrature gives the graph"}
    measured,residuals,checks,spec = {},{},{},{}
    for name,n,q,rows,model,nonsingular in cases:
        Q = q_matrix(rows,n,q)
        space = PhaseSpace(n,q,Q)
        hermitian = model=="hermitian"
        inputs["cases"][name] = dict(q=q,n=n,rank=len(Q),matrix=Q,expected_invertible=nonsingular)
        size = space.size
        image = sorted(set(space.images.tolist()))
        image_set = set(image)
        transform = fftn(space.root[space.exponents(hermitian)].reshape(space.shape),norm="ortho").ravel()/np.sqrt(size)
        dual = space.indices(space.dual(space.vectors,hermitian))
        expected = np.array([int(i in image_set)/len(image) for i in range(size)])
        single = float(np.max(abs(abs(transform[dual])**2-expected)))
        exact = exact_identity(Q,n,q,model)
        outcomes,graph = space.transformed("conjugate" if hermitian else "zeta",hermitian=hermitian)
        recovery = space.recover(outcomes)
        determinant = Q[0][0] if len(Q)==1 else add(
            negacyclic(Q[0][0],Q[1][1],q),negacyclic(Q[0][1],Q[1][0],q),q,-1)
        det_gcd = gcd(Poly(sum(c*X**i for i,c in enumerate(determinant)),X,modulus=q),
                      Poly(X**n+1,X,modulus=q))
        invertible = det_gcd.degree()==0
        observed = dict(determinant=determinant,determinant_is_unit=invertible,additive_image_size=len(image),
                        determinant_gcd=str(det_gcd.as_expr()),full_dimension=size**2,exact=exact,
                        graph=graph,recovery=recovery,graph_label_mismatches=int(np.count_nonzero(outcomes!=space.images)))
        if hermitian:
            _,negative = space.transformed("zeta",hermitian=True)
            observed["identical_copy_control"] = negative
            spec[f"identical Hermitian copies fail to give the graph/{name}"] = (
                negative["vector_residual"]>TOL and negative["exact_trace_phase_mismatches"]>0)
        measured[name] = observed
        residuals[name] = {"single_copy_probability":single,"two_copy_vector":graph["vector_residual"],
                           "exact_gram":recovery["exact_matrix_residual"],"exact_kernel":recovery["exact_kernel_residual"]}
        checks[f"finite arithmetic and graph replay/{name}"] = (single<TOL and graph["vector_residual"]<TOL
            and not graph["exact_trace_phase_mismatches"]
            and not exact["quadratic_mismatches"] and not exact["trace_cross_mismatches"])
        spec[f"image and exact Gram and kernel recovery/{name}"] = (
            invertible==nonsingular and (len(image)==size)==nonsingular and not observed["graph_label_mismatches"]
            and not recovery["exact_matrix_residual"] and not recovery["exact_kernel_residual"])
    control = PhaseSpace(2,5,[[(1,0)]])
    coordinates = (control.vectors+2)%5-2
    amplitudes = np.exp(-0.4*np.sum(coordinates**2,axis=1))
    amplitudes /= np.linalg.norm(amplitudes)
    _,negative = control.transformed("zeta",amplitudes)
    measured["real_control"] = negative
    residuals["real_control"] = {"identity_graph_residual":negative["vector_residual"]}
    checks["real control records finite amplitudes"] = np.isfinite(negative["conditional_entropy_bits"])
    spec["real Gaussian-like amplitudes retain conditional spread"] = negative["conditional_entropy_bits"]>0
    toy = class_state_control(control)
    inputs["paper1_class_state_toy"] = {
        "q":5,"n":2,"rank":1,"representatives":"centered coefficient vectors",
        "positive_energy_max":toy["cutoff"],"T":toy["auxiliary_T"],
        "tag":"squared norm, retained orthogonally for each copy and ignored when reading (a,y)",
    }
    predictions["paper1_class_state_toy"] = {
        "phase_entropy_bits":0,"class_entropy":"strictly positive",
        "exact_witness":"a row with both zero and nonzero amplitudes cannot be a single Fourier character",
    }
    measured["paper1_class_state_toy"] = toy
    residuals["paper1_class_state_toy"] = {key:toy[key] for key in
                                          ("class_norm_residual","phase_norm_residual","phase_graph_mass_residual",
                                           "phase_entropy_bits")}
    checks["Paper 1 toy states normalize and phase graph closes"] = max(
        residuals["paper1_class_state_toy"].values())<TOL
    witness = toy["exact_witness"]
    spec["Paper 1 class-state toy has conditional spread while phase controls have zero entropy"] = (
        0<witness["pre_fft_row_nonzeros"]<witness["row_width"]
        and toy["class_entropy_bits"]>0 and abs(toy["phase_entropy_bits"])<TOL)
    return result(inputs,predictions,measured,residuals,checks,specification_assertions=spec,notes=[
        "Bounded coefficient arrays use exact integers before roots of unity are introduced. Testing basis vectors and their pair sums determines every coefficient of the quadratic identity.",
        "Each row of the two-copy state is simulated in full, using contiguous batches. Module bases are accepted only when their coefficient expansion is invertible.",
        "This experiment recovers the modular phase matrix under the supplied phase-state model. The real control uses a finite Gaussian-like envelope.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME,run))
