"""Exact R3b tests on conditioned histories. Run python check.py record_brackets.

In a consistent history block, a cut labels the full ket, including all
wave registers and logs. Q_j is the local graph Laplacian on legal flips.
C_j = [Q_j,Q_{j+1}] is real skew, so the Hermitian shift is i C_j.
We retain signed integer coefficients and omit i in the tests.
"""
from collections import Counter


def combine(*terms):
    """Signed integer linear combination. Counter addition would drop negatives."""
    out = Counter()
    for scale, vector in terms:
        for h, coefficient in vector.items():
            out[h] += scale*coefficient
    return {h: c for h, c in out.items() if c}


def test_ring(n, k, limit):
    # Port B is 0. Source k is at contact distance d=k, below the tie at n/2.
    assert 2 <= k < n/2 and k+2 <= limit
    old = [0]*n
    wave = [int(j == k) for j in range(n)]
    for _ in range(k):
        assert wave[0] == 0
        old, wave = wave, [wave[j-1]+wave[(j+1) % n]-old[j] for j in range(n)]
    assert wave[0] == 1  # X_B(k), stamped on the local advance k -> k+1

    def stamped(v):
        return {h: c for h, c in v.items() if h[0] > k}

    def ket(sign=0, *sites):
        h = [k]*n
        for j in sites:
            h[j % n] += sign
        assert all(0 <= x <= limit and abs(x-h[j-1]) <= 1 for j, x in enumerate(h))
        return {tuple(h): 1}

    def r(*sites):
        return combine((1, ket(-1, *sites)), (1, ket(1, *sites)))

    def Q(v, site=None):
        out = Counter()
        for h, amplitude in v.items():
            for j in range(n) if site is None else (site % n,):
                for step in (-1, 1):
                    level = h[j]+step
                    if (0 <= level <= limit and abs(level-h[j-1]) <= 1
                            and abs(level-h[(j+1) % n]) <= 1):
                        out[h] += amplitude
                        out[h[:j]+(level,)+h[j+1:]] -= amplitude
        return {h: c for h, c in out.items() if c}

    def C(v, edge=None):
        def local(j):
            return combine((1, Q(Q(v, j+1), j)), (-1, Q(Q(v, j), j+1)))
        return local(edge) if edge is not None else combine(*((1, local(j)) for j in range(n)))

    def mixed(v, edge=None, site=None):
        # No projection within either operator product.
        return combine((1, C(Q(v, site), edge)), (-1, Q(C(v, edge), site)))

    flat = ket()
    lag = ket(-1, 1)  # Legal. Port 1 alone lags, blocking a raise at port B.
    assert C(flat) == {}
    assert mixed(flat) == {}
    for j in range(n):
        assert C(flat, j) == combine((1, r(j+1)), (-1, r(j)))
        for s in (-1, 1):
            assert C(ket(s, j)) == combine(
                (1, ket(-s, j-1)), (-1, ket(-s, j+1)),
                (1, ket(s, j, j-1)), (-1, ket(s, j, j+1)),
                (1, ket(s, j, j-2)), (-1, ket(s, j, j+2)))
        assert mixed(flat, site=j) == combine(
            (1, r(j+1)), (-1, r(j-1)),
            (1, r(j, j+1)), (-1, r(j, j-1)),
            (1, r(j, j+2)), (-1, r(j, j-2)))
        assert mixed(flat, edge=j) == combine(
            (4, r(j+1)), (-4, r(j)), (1, r(j-1, j+1)), (-1, r(j, j+2)))

    visible = [stamped(v) for v in (Q(flat), C(flat), Q(lag), C(lag),
                                    mixed(flat, site=1), mixed(flat, edge=0), mixed(lag))]
    b = ket(1, 0)
    assert visible == [combine((-1, b)), {}, {}, b,
                       combine((-1, b), (-1, ket(1, 0, 1))),
                       combine((-4, b), (-1, ket(1, 0, 2))), ket(1, 0, 1)]
    norms = [sum(c*c for c in v.values()) for v in visible]
    assert norms == [1, 0, 0, 1, 2, 17, 1]
    if (n, k, limit) == (6, 2, 10):
        for label, vector in zip(("HF", "CF", "HU", "CU", "[C,Q1]F", "[C0,H]F", "[C,H]U"),
                                 visible):
            print("stamped", label, vector)
    return norms


def diamond():
    # Two clocks of height 0 or 1. Swap two extra bits when raising
    # clock 1 past raised clock 0. Kernel dimension counts allowed inputs.
    import sympy as sp
    ident = sp.eye(4)
    swap = ident[:, [0, 2, 1, 3]]
    for gate, expected in ((ident, 4), (swap, 3)):
        H = sp.zeros(16)
        # vertex order 00,10,01,11
        for x, y, U in ((0, 1, ident), (0, 2, ident), (1, 3, gate), (2, 3, ident)):
            d = sp.zeros(4, 16)
            d[:, 4*x:4*x+4] = U
            d[:, 4*y:4*y+4] = -ident
            H += d.T*d
        assert 16-H.rank() == expected
    print("Exact history kernel dimensions: flat 4, swap 3.")


if __name__ == "__main__":
    diamond()
    cases = [(n, k, 10) for n in range(5, 11) for k in range(2, (n-1)//2+1)]
    for case in cases:
        test_ring(*case)
    print(f"Exact signed cut identities and B-stamp projections passed on {len(cases)} rings.")
