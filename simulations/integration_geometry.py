"""T106. Directional cut, locality, simplex and optical-distance controls."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import log, log2, exp, isclose

from sympy import Matrix, eye, ones


def crossings(n, edges):
    for mask in range(1, (1 << n)-1):
        count = sum((mask >> i & 1) and not (mask >> j & 1) for i, j in edges)
        size = mask.bit_count()
        yield Q(count, size*(n-size))


def strongly_connected(n, edges):
    for root in range(n):
        seen = {root}
        for _ in range(n-1):
            seen |= {j for i, j in edges if i in seen}
        if len(seen) != n:
            return False
    return True


def graphs():
    total = 0
    for n in range(2, 5):
        pairs = tuple(permutations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [p for i, p in enumerate(pairs) if mask >> i & 1]
            beta_cap = min(crossings(n, edges))
            assert (beta_cap > 0) == strongly_connected(n, edges)
            assert (beta_cap == 1) == (len(edges) == len(pairs))
            total += 1
    assert total == 4164
    print('directed support graphs checked:', total)


def gates(x):
    a, b, c = x
    a ^= b & c
    b ^= a & c
    c ^= a & b
    return a, b, c


def dormant():
    # Every input can affect every other output somewhere. At 000, noising
    # A alone on the outward cut cannot perturb B or C. Effect loss zero.
    xs = list(product((0, 1), repeat=3))
    assert len(set(map(gates, xs))) == len(xs)
    for i, j in permutations(range(3), 2):
        assert any(gates(x)[j] != gates(x[:i]+(1-x[i],)+x[i+1:])[j] for x in xs)
    assert gates((0, 0, 0)) == (0, 0, 0)
    assert gates((1, 0, 0))[1:] == (0, 0)
    print('complete dependency graph with zero outward cut loss at 000')


def line():
    # Unit spacing, integer range q. Enumerate all possible median-crossing
    # unit pairs including geometric links with no physical interaction.
    for n in range(2, 65):
        a = n//2
        b = n-a
        for q in range(n):
            e = sum(j-i <= q for i in range(a) for j in range(a, n))
            assert e <= q*(q+1)//2
            if q <= a:
                assert e == q*(q+1)//2
            cap = Q(n*(n-1)*e, a*b)
            assert cap < 2*q*(q+1) if q else cap == 0
            if n == 8 and q in (1, 2):
                print('N=8, q', q, 'median bound in ibits:', cap)


def tails():
    # Two independent noisy SWAP outputs. Correctness r = (1+h)/2 and
    # worst probability change per flipped input h. Symmetry makes both
    # losses equal. All cuts tie in normalized loss, both ways wins.
    for i in range(1, 101):
        h = i/100
        r = (1+h)/2
        p, cut = r*r, r/2
        score = 2*p*log2(p/cut)
        assert 0 < score <= 4*(p-cut)+1e-14
        assert 4*(p-cut) <= 2*h+1e-14
    cap = Q(56)*Q(8, 1000)/(1-Q(1, 2**16))
    assert cap < Q(449, 1000)
    print('N=8 median, one-way influences at most 0.001, phi_s <=', float(cap))


def array():
    for d in (1, 2, 3):
        for side in (2, 4, 6):
            sites = list(product(range(side), repeat=d))
            left = [x for x in sites if x[0] < side//2]
            right = [x for x in sites if x[0] >= side//2]
            for q in (1, 2, 3):
                e = sum(sum((i-j)**2 for i, j in zip(x, y)) <= q*q
                        for x in left for y in right)
                assert e <= side**(d-1) * (2*q+1)**(d-1) * q*(q+1)//2
    print('interface counting on arrays, dimension 1 through 3')


def simplex():
    # Rank of twice the edge-vector Gram matrix at unit separation.
    for n in range(2, 13):
        g = eye(n-1)+ones(n-1)
        assert g.det() == n and g.rank() == n-1
    # Equal distances in the max norm need not form a Euclidean simplex.
    square = list(product((0, 1), repeat=2))
    assert all(max(abs(x-y) for x, y in zip(p, q)) == 1
               for p, q in permutations(square, 2))
    # Complete range in one dimension without a matching lower separation.
    assert all(abs(i-j) <= 3 for i, j in permutations(range(4), 2))
    print('simplex rank through N=12, max-norm square and compact line controls')


def optical():
    # r_s=1 and c=1. Use Schwarzschild coordinate time throughout.
    lo, hi, tick = 1.1, 2., 1.
    span = hi-lo + log((hi-1)/(lo-1))
    assert isclose(span, .9+log(10), rel_tol=1e-14)
    assert hi-lo < tick < span
    # Even with relays, four static sites cannot span this interval.
    assert 3*tick < span < 4*tick
    assert lo-1 < (hi-1)*exp(-(3*tick-(hi-lo)))
    print('radial span', hi-lo, 'optical span', span, 'minimum site count', 5)


if __name__ == '__main__':
    graphs()
    dormant()
    line()
    tails()
    array()
    simplex()
    optical()
