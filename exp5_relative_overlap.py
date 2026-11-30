"""State-vector replay of relative returns and their position-dephased control."""

from math import gcd

import numpy as np
from scipy.fft import fft, ifft
from sympy import Rational

from common import finish, matrix_power, result

NAME = "exp5_relative_overlap"
C = [[2,1],[1,1]]
TOL = 1e-14


def fibonacci(n):
    a,b = 0,1
    for _ in range(n):
        a,b = b,a+b
    return a


def find_ticks(N):
    # Saturate a full golden orbit modulo N before giving up. Choose the first
    # informative lag, then the first pair of flat endpoints within one orbit.
    a,b = 0,1
    divisors = []
    while True:
        divisors.append(gcd(N,a))
        a,b = (a+b)%N,(a+2*b)%N
        if (a,b)==(0,1):
            break
    period = len(divisors)
    for lag,d in enumerate(divisors):
        if not 1<d<N:
            continue
        for s in range(1,period):
            t = s+lag
            if divisors[s]==divisors[t%period]==1:
                return (s,t),period
    raise ArithmeticError(f"No flat pair with a proper relative divisor at modulus {N}")


def quotient(n, primes):
    roots = [min(a for a in range(p) if (pow(a,n,p)+1)%p==0) for p in primes]
    p,q = primes
    a,b = roots
    root = a+p*((b-a)*pow(p,-1,q)%q)
    return dict(n=n, polynomial=f"X^{n}+1", primes=primes, component_roots=roots, crt_root=root,
                ideal_generators=[[p,f"X-{a}"],[q,f"X-{b}"]])


def benchmark(N, ticks):
    s,t = ticks
    labels = np.arange(N, dtype=np.int64)
    chirp = np.exp(2j*np.pi*((labels**2*((N+1)//2))%N)/N)
    state = np.zeros(N,dtype=np.complex128)
    state[0] = 1
    states = {0: state}
    for step in range(1,t+1):
        state = ifft(chirp.conj()*fft(chirp*state,norm="ortho"),norm="ortho")
        states[step] = state

    gs = {tick:gcd(N,fibonacci(2*tick)) for tick in (s,t,t-s)}
    p_s,p_t = abs(states[s])**2,abs(states[t])**2
    overlap = float(abs(np.vdot(states[s],states[t]))**2)
    predicted = Rational(gs[t-s],N)
    return_origin = float(abs(states[t-s][0])**2)
    diagonals = (p_s,p_t)
    expected = [np.where(labels%gs[tick]==0,gs[tick]/N,0) for tick in (s,t)]
    measured = {
        "ticks":list(ticks), "states_dimension":N,
        "fib_2tick":{tick:fibonacci(2*tick) for tick in gs},
        "divisors":gs,
        "factor_quotient":N//gs[t-s],
        "overlap":overlap, "overlap_exact_prediction":str(predicted),
        "swap_acceptance":(1+overlap)/2,
        "swap_acceptance_exact_prediction":str((1+predicted)/2),
        "relative_return_origin":return_origin,
        "relative_marginal":(abs(states[t-s])**2).tolist(),
        "position_marginals":[p.tolist() for p in diagonals],
        "dephased_hilbert_schmidt_overlap":float(p_s @ p_t),
        "dephased_trace_distance":float(np.sum(abs(p_s-p_t))/2),
        "dephased_overlap_exact_prediction":str(Rational(1,N)),
        "dephased_trace_distance_exact_prediction":0,
    }
    residuals = {
        "position_max_errors":[float(np.max(abs(p-e))) for p,e in zip(diagonals,expected)],
        "relative_position_max_error":float(np.max(abs(
            abs(states[t-s])**2-np.where(labels%gs[t-s]==0,gs[t-s]/N,0)))),
        "overlap_error":abs(overlap-float(predicted)),
        "relative_return_error":abs(return_origin-overlap),
        "dephased_hs_error":abs(measured["dephased_hilbert_schmidt_overlap"]-1/N),
        "dephased_trace_distance_error":measured["dephased_trace_distance"],
        "max_norm_error":max(abs(float(np.vdot(v,v).real)-1) for v in states.values()),
        "b_fibonacci_errors":{tick:int(matrix_power(C,tick,N)[0,1])-fibonacci(2*tick)%N for tick in gs},
    }
    return measured,residuals


def run():
    inputs = {"golden_matrix":C,"fourier_convention":"forward exp(-2pi*i*x*y/N), orthonormal",
              "403":{"ticks":[1,8],"primes":[13,31]},"493":quotient(2,[17,29]),"697":quotient(4,[17,41]),
              "numerical_tolerance":TOL}
    predictions = {"marginal":"gcd(N,F_2t)/N on multiples of gcd(N,F_2t)",
                   "relative_overlap":"gcd(N,F_2(t-s))/N","403_overlap":"1/31",
                   "dephased_HS_overlap":"1/N","dephased_trace_distance":0}
    measured,residuals,checks = {},{},{}
    for N in (403,493,697):
        key = str(N)
        if N==403:
            ticks = inputs[key]["ticks"]
        else:
            ticks,period = find_ticks(N)
            inputs[key]["ticks"] = ticks
            inputs[key]["modular_fibonacci_pair_period"] = period
            ideal = inputs[key]
            errors = [(pow(a,ideal["n"],p)+1)%p for p,a in zip(ideal["primes"],ideal["component_roots"])]
            errors.append((pow(ideal["crt_root"],ideal["n"],N)+1)%N)
            checks[f"{N}/ideal quotient"] = not any(errors) and np.prod(ideal["primes"])==N
        row,errors = benchmark(N,ticks)
        measured[key],residuals[key] = row,errors
        s,t = ticks
        d = row["divisors"]
        checks[f"{N}/flat endpoints and proper relative divisor"] = d[s]==d[t]==1 and d[t-s] in inputs[key]["primes"]
        checks[f"{N}/predicted marginals and overlap"] = max(
            *errors["position_max_errors"], errors["relative_position_max_error"],
            errors["overlap_error"], errors["relative_return_error"], errors["max_norm_error"]) < TOL
        checks[f"{N}/Fibonacci identity"] = not any(errors["b_fibonacci_errors"].values())
        checks[f"{N}/dephasing"] = max(errors["dephased_hs_error"],errors["dephased_trace_distance_error"]) < TOL
    checks["403/fixed overlap"] = measured["403"]["overlap_exact_prediction"]=="1/31"
    return result(inputs,predictions,measured,residuals,checks,notes=[
        "A SWAP measurement on mixed states measures their Hilbert-Schmidt product. The dephased density matrices coincide, hence trace distance zero and state fidelity one.",
    ])


if __name__=="__main__":
    raise SystemExit(finish(NAME,run))
