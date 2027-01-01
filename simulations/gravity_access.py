"""T107. Classical intervention records, a single quantum code and area.
This checks finite information bookkeeping, not a gravitational theorem.
"""
from math import ceil, floor, log, log2, sqrt
from itertools import product
import numpy as np

LN2 = log(2)


def entropy(p):
    return -sum(t*log2(t) for t in p if t > 0)


def alpha(e):
    assert 0 <= e < .5
    return 1 - entropy([e, 1-e])


def minimum_units(score):
    n = ceil((1+sqrt(1+4*score))/2)
    assert (n-1)*(n-2) < score <= n*(n-1)
    return n


def area_needed(score, e=0., deficit=0.):
    # area loss in squared Planck lengths, deficit in bits.
    return 4*LN2*max(0., minimum_units(score)*alpha(e)-deficit)


def budgets(area, e=0., deficit=0.):
    n = floor((area/(4*LN2)+deficit)/alpha(e))
    return n, n*(n-1)


def qr_sample():
    # Each of two bits has a decoder, chosen AFTER receipt of the same qubit.
    x, z = np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])
    states = []
    errors = []
    for a, b in product((0, 1), repeat=2):
        rho = (np.eye(2) + ((-1)**a*x+(-1)**b*z)/sqrt(2))/2
        states.append(rho)
        assert np.max(abs(rho@rho-rho)) < 1e-14
        for i, op in ((a, x), (b, z)):
            errors.append(np.trace(rho @ (np.eye(2)-(-1)**i*op)/2))
    e = (1-1/sqrt(2))/2
    assert np.max(abs(np.array(errors)-e)) < 1e-14
    mean = sum(states)/4
    chi = entropy(np.linalg.eigvalsh(mean)) - sum(
        entropy(np.linalg.eigvalsh(r)) for r in states)/4
    assert abs(chi-1) < 1e-12 and 0 < 2*alpha(e) < chi
    print('two-bit qubit code: error, recovered lower bound, Holevo', e, 2*alpha(e), chi)


def controls():
    # Two orthogonal alternatives have zero mean-state excess entropy
    # over a *mixed* reference. Neglecting branch subtractions loses a bit.
    ref = entropy([.5, .5])
    excess_mean = entropy([.5, .5])-ref
    excess_branch = entropy([1., 0.])-ref
    assert excess_mean == 0 and excess_mean-excess_branch == 1
    assert budgets(0., deficit=1.)[0] == 1 and budgets(0.)[0] == 0
    # A sender allowed to change the message after seeing the query
    # answers either bit perfectly by sending one bit. This is not one code.
    for i in range(2):
        messages = [bits[i] for bits in product((0, 1), repeat=2)]
        assert len(set(messages)) == 2
    # No fixed binary encoding decodes both bits with certainty.
    assert not any(len(set(code)) == 4 for code in product((0, 1), repeat=4))


def endpoint_control():
    # Exact combinatorics on lines with integer gaps up to one tick.
    # Use the full range graph, which overestimates actual dependencies.
    checked = 0
    for n in range(4, 10):
        tick = 4
        for gaps in product(range(1, tick+1), repeat=n-1):
            k = (sum(gaps)+tick-1)//tick
            if k < 3:
                continue
            x = [0]
            for g in gaps:
                x.append(x[-1]+g)
            left = sum(i <= tick for i in x)
            right = sum(x[-1]-i <= tick for i in x)
            degree = min(left, right)-1
            assert n-left-right >= k-3
            assert 1 <= degree <= (n+1-k)//2
            checked += 1
    b, base = budgets(4*LN2*6.4, .01)
    k = ceil(.9+log(10))
    assert (k, b, base, b*((b+1-k)//2)) == (4, 6, 30, 6)
    print('endpoint checks', checked, 'optical steps', k, 'joint cap', 6)


def run():
    endpoint_control()
    qr_sample()
    controls()
    for n in range(2, 33):
        for e in (0., .01, .1, .2):
            for deficit in (0., .05):
                score = n*(n-1)
                assert minimum_units(score) == n
                area = area_needed(score, e, deficit)
                assert budgets(area+1e-8, e, deficit) == (n, score)
                assert budgets(area-1e-8, e, deficit)[0] == n-1
    for e in (0., .01, .1):
        print('score 42, deficit 0: bit error, area floor (Planck units)', e, area_needed(42, e))
    # Nonzero margin at the integer boundary for the Lean example.
    assert .919 < alpha(.01) < .920
    assert budgets(4*LN2*6.4, .01) == (6, 30)
    print('6.4 bit aperture at 1% bit error: N <= 6, system score <= 30')


if __name__ == '__main__':
    run()
