"""T41. Exact four-qubit compatibility certificates and finite spectra.

Run python check.py modular_gluing. No optimization or random samples.
"""
import sympy as sp
import numpy as np

I = sp.eye(16)


def swap(a, b):
    out = sp.zeros(16)
    for j in range(16):
        bits = list(f"{j:04b}")
        bits[a], bits[b] = bits[b], bits[a]
        out[int("".join(bits), 2), j] = 1
    return out


def check(m):
    assert all(sp.cancel(x) == 0 for x in m)


def trace_end(m, first):
    if first:
        return m[:8, :8] + m[8:, 8:]
    return m[::2, ::2] + m[1::2, 1::2]


def main():
    O, B = (I + swap(0, 3))/2, (I + swap(1, 2))/2
    X = sum((swap(a, b) for a in (0, 3) for b in (1, 2)), sp.zeros(16))/2 - I
    M, N, TT = O*(I-B), (I-O)*(I-B), O*B
    T0, T1, T2 = TT*(X**2-I)/3, -TT*(X+2*I)*(X-I)/2, TT*(X+2*I)*(X+I)/6
    check(X + 2*T0 + T1 - T2)
    check(TT - T0 - T1 - T2)
    check(M+N-(I-B))
    blocks = [M, N, T0, T1, T2, (I-O)*B]
    for i, (m, rank) in enumerate(zip(blocks, (3, 1, 1, 3, 5, 3))):
        assert m == m.H and m.trace() == rank
        check(m*m-m)
        for n in blocks[:i]:
            check(m*n)

    P, Q, W = swap(0, 1), swap(1, 2), swap(2, 3)
    A = sp.I*(P*Q-Q*P)/sp.sqrt(3)
    C = sp.I*(Q*W-W*Q)/sp.sqrt(3)
    L = A+C
    H = N*(A-C)*T0 + T0*(A-C)*N
    check(L-M*L*T1-T1*L*M)
    check(L**2-sp.Rational(8, 3)*(M+T1))
    check(H**2-4*(N+T0))

    # y gives the expected negative cross spin. d need not yet obey d^2=y.
    s, d, p = sp.symbols("s d p", real=True)
    y = 4*s-1
    D = A[::2, ::2]
    target = ((1-2*s)*sp.eye(8)+y*D**2+d*D)/4
    # Reset the middle port B and compare two possible signs of D.
    zc = sp.diag(*([1, -1]*4))
    ac = target.extract([0, 1, 4, 5], [0, 1, 4, 5])+target.extract(
        [2, 3, 6, 7], [2, 3, 6, 7])
    for j in (0, 1):
        written = sp.zeros(8)
        ix = [2*j+i for i in (0, 1, 4, 5)]
        for a0, aa in enumerate(ix):
            for b0, bb in enumerate(ix):
                written[aa, bb] = ac[a0, b0]
        slope = (-sp.I*zc*(D*written-written*D)).trace()
        assert sp.simplify(slope+(-1)**j*2*y/(3*sp.sqrt(3))) == 0
        rot = sp.eye(8)-3*D**2/2-sp.I*sp.sqrt(3)*D/2
        assert sp.simplify((zc*rot*written*rot.H).trace()-(-1)**j) == 0
        assert sp.simplify((zc*rot.H*written*rot).trace()) == 0
    print("exact overlap reset slope and oriented transfer passed")
    u = (1-s+y-2*p)/3
    v = 1-s-p-u
    same = s*M/3 + p*T1/3 + d*L/8 + u*T0 + v*T2/5
    opposite = s*(N+T0)+d*H/4+(1-2*s)*T2/5
    for candidate, sign in [(same, 1), (opposite, -1)]:
        check(trace_end(candidate, False)-target)
        check(trace_end(candidate, True)-target.subs(d, sign*d))
        check(candidate-candidate.H)

    bound = 2*(1-s)-y
    lower = 3*y/(8*s)
    assert sp.cancel(8*s*(bound-lower)+3*(16*s**2-4*s-1)) == 0
    assert sp.cancel(8*s*(3*s/2-lower)-3*(2*s-1)**2) == 0
    c = sp.symbols("c")
    assert sp.cancel((16*s**2-4*s-1).subs(s, c/(2*(1+c))) -
                     (c**2-4*c-1)/(1+c)**2) == 0
    print("exact spin blocks, both marginal identities and feasibility polynomials passed")

    for c0 in (1, 2, 4, 2+np.sqrt(5), 4.4, 100):
        s0 = c0/(2*(1+c0))
        d0 = -np.sqrt(4*s0-1)
        pp = 3*d0**2/(8*s0)
        sub = {s: s0, d: d0, p: pp}
        e, f = [np.linalg.eigvalsh(np.asarray(m.subs(sub), complex))[0]
                for m in (same, opposite)]
        assert f >= -1e-12 and ((e >= -1e-12) == (c0 <= 2+np.sqrt(5)))
        print(f"cosh(h)={c0:.8g} same min={e:.6g} opposite min={f:.6g}")


if __name__ == "__main__":
    main()
