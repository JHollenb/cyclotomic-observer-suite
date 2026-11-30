"""Exact arithmetic and receipt helpers shared by the experiment modules."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RECEIPTS = ROOT / "receipts"


def write_receipt(name, receipt):
    RECEIPTS.mkdir(exist_ok=True)
    path = RECEIPTS / f"{name}.json"
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def finish(name, run):
    receipt = run()
    write_receipt(name, receipt)
    return 0 if receipt["mechanics_pass"] else 1


def result(inputs, predictions, measured, residuals, checks, **extra):
    return dict(
        inputs=inputs, predictions=predictions, measured=measured, residuals=residuals,
        mechanics_checks={key: bool(value) for key, value in checks.items()}, mechanics_pass=all(checks.values()), **extra,
    )



def negacyclic(a, b, modulus=None):
    n = len(a)
    out = [0] * n
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            k = i + j
            out[k % n] += ai * bj if k < n else -ai * bj
    return tuple(out if modulus is None else [coefficient % modulus for coefficient in out])


def ring_power(a, exponent):
    out = (1,) + (0,) * (len(a) - 1)
    while exponent:
        if exponent % 2:
            out = negacyclic(out, a)
        a = negacyclic(a, a)
        exponent //= 2
    return out


def pi_power(n, e):
    return ring_power((1, -1) + (0,) * (n - 2), e)


def pi_valuation(a):
    """Divide by 1-X via its exact inverse (1+X+...+X^(n-1))/2."""
    if not any(a):
        return None
    n = len(a)
    shift = 0
    while True:
        numerator = negacyclic(a, (1,) * n)
        if any(value % 2 for value in numerator):
            return shift
        a = tuple(value // 2 for value in numerator)
        shift += 1


def matrix_power(matrix, exponent, modulus):
    from sympy import Matrix, eye

    power = Matrix(matrix) % modulus
    out = eye(power.rows)
    while exponent:
        if exponent % 2:
            out = (out * power) % modulus
        power = (power * power) % modulus
        exponent //= 2
    return out
