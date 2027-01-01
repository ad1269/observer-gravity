"""T101. Exact two-unit IIT 4.0 system cuts and conserved-source meters."""
from fractions import Fraction
from itertools import product
from math import prod

from sympy import I, Matrix, Rational, diag, eye, kronecker_product as kron

states = tuple(product((0, 1), repeat=2))
# Single directed cuts A -> B, B -> A, then both directions.
cuts = (((0, 1),), ((1, 0),), ((0, 1), (1, 0)))


def cut_probability(f, x, y, cut):
    """Independent fair replacement of severed inputs at each receiving unit."""
    def probability(j):
        altered = list(x)
        if (1-j, j) not in cut:
            return Fraction(f[x][j] == y[j])
        matches = 0
        for value in (0, 1):
            altered[1-j] = value
            matches += f[tuple(altered)][j] == y[j]
        return Fraction(matches, 2)
    return prod(probability(j) for j in range(2))


def loss(p):
    # Exact log2(1/p) for the dyadic reciprocal probabilities used here.
    k = p.denominator.bit_length() - 1
    assert p == Fraction(1, 2**k)
    return k


def system_phi(f, x):
    # Full two-bit deterministic bijections only. Both selectivities are one.
    inv = {v: k for k, v in f.items()}
    assert inv.keys() == f.keys() == set(states)
    scores = []
    for cut in cuts:
        assert sum(cut_probability(f, x, y, cut) for y in states) == 1
        cause = loss(cut_probability(f, inv[x], x, cut))
        effect = loss(cut_probability(f, x, f[x], cut))
        scores.append(min(cause, effect))
    # IIT 4.0, Eq. 23 and its tie rule. Normalize by potential directed
    # interactions severed, then maximize absolute loss among minimizers.
    mip = min(range(len(cuts)),
              key=lambda i: (Fraction(scores[i], len(cuts[i])), -scores[i]))
    return scores, scores[mip]


def kernel(gate):
    # Each column is a basis state up to sign.
    assert gate.T * gate == eye(4)
    return {x: states[list(abs(v) for v in gate[:, j]).index(1)]
            for j, x in enumerate(states)}


def run():
    swap = eye(4)[:, [0, 2, 1, 3]]
    hold = eye(4)
    sign = diag(1, -1, 1, 1)
    number = diag(0, 1, 1, 2)
    flip = Matrix([[0, 1], [1, 0]])
    for gate, scores, phi in ((hold, [0]*3, 0), (sign, [0]*3, 0),
                              (swap, [1, 1, 2], 2), (swap**2, [0]*3, 0)):
        for x in states:
            assert system_phi(kernel(gate), x) == (scores, phi)
    assert kernel(swap)[(0, 0)] == kernel(sign)[(0, 0)]
    assert kernel(swap)[(0, 1)] != kernel(sign)[(0, 1)]
    print('IIT 4.0 pair phi_s, all four states: HOLD/sign 0, SWAP 2, SWAP^2 0')

    # Energies in pi*hbar/tau. Two meter sectors z=+1,-1. Number load
    # only in the bare comparison. Total block load with the extra flag.
    gap, gain = Rational(3, 8), Rational(2, 3)
    for flagged in (False, True):
        laws = []
        for f in ((hold, swap) if flagged else (sign, swap)):
            u = kron(f, flip) if flagged else f
            n = kron(number, eye(2)) if flagged else number
            ident = eye(u.rows)
            p = (ident-u)/2
            assert p == p.T == p*p and p*n == n*p
            h = gap*n + 3*p
            source = h if flagged else gap*n
            assert source*h == h*source
            # Common number subspaces resolve both spectral branches.
            weights = {}
            for k in (0, 1, 2):
                nk = diag(*(int(v == k) for v in n.diagonal()))
                for b, projector in enumerate((ident-p, p)):
                    q = nk*projector
                    assert q*q == q and h*q == (gap*k+3*b)*q
                    weights[k, b] = tuple(q.diagonal())
            laws.append(weights)
            for z in (1, -1):
                multiplier = 1 + gain*z
                odd = 3*multiplier if flagged else 3
                assert h+gain*z*source == multiplier*gap*n + odd*p
                # Strip the commuting number phase. The remaining exact
                # exponential of the projector at tau is an involution.
                assert odd in (1, 3, 5)
                assert ident-p + (-1)**int(odd)*p == u
                assert u*u == ident and u*n == n*u
            # Relative number phase between meter branches, in pi units.
            assert 2*gain*gap == Rational(1, 2)
            assert [((-I)**k).as_real_imag()[0] for k in (0, 1, 2)] == [1, 0, -1]
            if flagged:
                for j, k in enumerate(n.diagonal()):
                    for b in (0, 1):
                        assert weights[k, b][j] == Rational(1, 2)
        if flagged:
            assert laws[0] == laws[1]
        else:
            assert (laws[0][1, 1][1], laws[1][1, 1][1]) == (1, Rational(1, 2))
    print('Meter X by excitation number: 1, 0, -1. Flagged block energy laws agree.')
    print('Bare total-source control on 01: upper weights 1 vs 1/2.')


if __name__ == '__main__':
    run()
