"""Metaplectic history spectra, factor-witness acquisition, and readout controls."""

from fractions import Fraction
from itertools import combinations
from math import gcd

import numpy as np
from scipy.fft import fft, ifft

from common import finish, result

NAME = "exp8_bridge3_qpe_lag_acquisition"
TOL = 1e-12
SMALL_DIVISORS = (2,3,5,7,11)


def fibonacci_mod(index, modulus):
    a,b = 0,1
    for bit in bin(index)[2:]:
        c = a*(2*b-a)%modulus
        d = (a*a+b*b)%modulus
        a,b = (c,d) if bit=="0" else (d,(c+d)%modulus)
    return a


def exact_matrix_order(modulus):
    a,b,c,d = 1,0,0,1
    order = 0
    while True:
        a,b,c,d = ((2*a+b)%modulus,(a+b)%modulus,(2*c+d)%modulus,(c+d)%modulus)
        order += 1
        if (a,b,c,d)==(1,0,0,1):
            return order


def tick_history(N,M):
    x = np.arange(N,dtype=np.int64)
    L = np.exp(2j*np.pi*((x*x*((N+1)//2))%N)/N)
    history = np.zeros((M,N),dtype=np.complex128)
    history[0,0] = 1
    for t in range(1,M):
        history[t] = ifft(L.conj()*fft(L*history[t-1],norm="ortho"),norm="ortho")
    return history


def spectrum(history):
    return np.sum(abs(fft(history,axis=0))**2,axis=1)/history.shape[0]**2


def convergent_denominators(value):
    n,d = value.numerator,value.denominator
    previous, current = 1,0
    while d:
        q,n,d = n//d,d,n%d
        previous,current = current,q*current+previous
        yield current


def acquire(N,probabilities,K):
    """Select peaks and test rational denominator candidates from N alone."""
    M = len(probabilities)
    peaks = sorted(range(M),key=lambda k:(-probabilities[k],k))[:K]
    records = []
    for k,l in combinations(peaks,2):
        delta = (k-l)%M
        fraction = Fraction(delta,M)
        nearest = fraction.limit_denominator(N).denominator
        candidates = list(dict.fromkeys([nearest,*(
            d for d in convergent_denominators(fraction) if d<=N)]))
        successes = {}
        for d in candidates:
            for lag in (d,*(d//p for p in SMALL_DIVISORS if d%p==0)):
                g = gcd(N,fibonacci_mod(2*lag,N))
                if 1<g<N:
                    successes.setdefault((d,lag),g)
        if successes:
            records.append({"peaks":[k,l],"delta":delta,"nearest_denominator":nearest,
                "ordered_pair_probability":float(2*probabilities[k]*probabilities[l]),
                "witnesses":[{"denominator":d,"lag":lag,"gcd":g} for (d,lag),g in successes.items()]})
    return peaks,records


def run():
    M,K,bin_shift = 1024,20,13
    inputs = {"moduli":[403,493,697],"ticks":M,"peak_count":K,"global_phase_shift_bins":bin_shift,
              "numerical_tolerance":TOL,"prime_divisor_budget":SMALL_DIVISORS,
              "candidate_rule":"bounded nearest plus continued-fraction convergents and tested prime-divisor quotients"}
    predictions = {"proper_witness":"1 < gcd(N,F_(2*lag)) < N",
                   "physical_unread_position_dephasing":"tick marginal unchanged",
                   "phase_shift":"a bin-aligned scalar phase shifts the spectrum without changing peak differences"}
    measured,residuals,checks,spec = {},{},{},{}
    for N in inputs["moduli"]:
        history = tick_history(N,M)
        coherent = spectrum(history)
        peaks,hits = acquire(N,coherent,K)
        # Benchmark validation is downstream of acquisition.
        order = exact_matrix_order(N)
        period_phase = history[order,0]
        classical_hits = sum(1<gcd(N,fibonacci_mod(2*t,N))<N for t in range(order))
        physical = np.zeros(M)
        for column in history.T:
            weight = float(np.vdot(column,column).real/M)
            if weight:
                conditional_tick = column/np.sqrt(M*weight)
                physical += weight*abs(fft(conditional_tick,norm="ortho"))**2
        probability_amplitudes = spectrum(abs(history)**2)
        classical_normalized = probability_amplitudes/probability_amplitudes.sum()
        shifted = spectrum(history*np.exp(2j*np.pi*bin_shift*np.arange(M)/M)[:,None])
        order_consistent_mass = sum(h["ordered_pair_probability"] for h in hits if any(
            order%row["denominator"]==0 for row in h["witnesses"]))
        nearest_mass = sum(h["ordered_pair_probability"] for h in hits if any(
            h["nearest_denominator"]==row["denominator"] for row in h["witnesses"]))
        hit_mass = sum(h["ordered_pair_probability"] for h in hits)
        top_mass = float(sum(coherent[peaks]))
        measured[N] = dict(matrix_order=order,period_phase=[float(period_phase.real),float(period_phase.imag)],
            coherent_spectrum=coherent.tolist(),peaks=peaks,peak_mass=top_mass,
            factor_hits=hits,factor_revealing_pair_mass=hit_mass,
            conditional_factor_pair_mass=hit_mass/top_mass**2,
            order_consistent_pair_mass=order_consistent_mass,nearest_only_pair_mass=nearest_mass,
            classical_random_lag_probability=str(Fraction(classical_hits,order)),
            classical_random_lag_hits=classical_hits,
            unread_position_dephased_spectrum=physical.tolist(),
            probability_amplitude_spectrum_raw_mass=float(probability_amplitudes.sum()),
            probability_amplitude_spectrum=classical_normalized.tolist(),
            probability_amplitude_dc=float(classical_normalized[0]),
            coherent_dc=float(coherent[0]))
        residuals[N] = dict(
            norm=float(np.max(abs(np.sum(abs(history)**2,axis=1)-1))),
            spectrum_mass=abs(float(coherent.sum())-1),
            period_closure=float(np.linalg.norm(history[order]-period_phase*history[0])),
            phase_shift=float(np.max(abs(shifted-np.roll(coherent,bin_shift)))),
            unread_dephasing=float(np.max(abs(physical-coherent))),
        )
        checks[f"normalized replay and phase closure/{N}"] = max(residuals[N].values())<TOL and M>2*order
        spec[f"proper gcd from peak differences/{N}"] = bool(hits) and 0<hit_mass<=top_mass**2
        spec[f"unread position dephasing leaves tick spectrum invariant/{N}"] = residuals[N]["unread_dephasing"]<TOL
        spec[f"probability-amplitude surrogate peaks at DC/{N}"] = int(np.argmax(classical_normalized))==0
    return result(inputs,predictions,measured,residuals,checks,specification_assertions=spec,notes=[
        "The pair mass is the probability that two independent spectral draws land on distinct tested peaks with an accepted gcd. An accepted gcd certifies the factor even when a denominator is not an order divisor.",
        "An unread trace-preserving operation on the position register leaves the tick marginal invariant. The requested FFT of probabilities is a separate, generally unnormalized numerical surrogate.",
        "The finite replay uses sequential powers. It measures no controlled-power gate cost or asymptotic probability guarantee.",
    ])


if __name__ == "__main__":
    raise SystemExit(finish(NAME,run))
