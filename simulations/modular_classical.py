"""T43. Three classical writes, plus a constructive records-only control.

Run python check.py modular_classical. Deterministic, no sampling.
Axes are FBC locally or ABCE in the candidate universe.
"""
from itertools import product
import numpy as np
import sympy as sp
from modular_global import T, unitary, extension

TOL = 3e-11
TAU = T/np.sqrt(2)
ZERO = ((1, 2), (0, 0, 0, 0))
FLAG = ((1, 2), (3, 3, 2, 3))  # 10 stays 10, all other inputs give 11
READ = ((1,), (0, 1))  # measure and reprepare B, discarding its outcome
RULES = [(axes, dest) for axes in [(1, 2), (1,), (2,)]
         for dest in product(range(2**len(axes)), repeat=2**len(axes))]


def close(x, y):
    np.testing.assert_allclose(x, y, atol=TOL, rtol=0)


def exact():
    # Local one-excitation spectrum. Weights w,1,1/w in the three modes.
    w, c = sp.symbols("w c", positive=True)
    x, a, b = sp.symbols("x a b", real=True)
    norm = w+1+1/w
    ratio2 = (w+1/w)/(2*norm)
    assert sp.cancel(ratio2-(c/(1+2*c)).subs(c, (w+1/w)/2)) == 0
    phase = (-1+sp.I*sp.sqrt(3))/2
    alpha = (1+w*phase+phase.conjugate()/w)/norm
    assert sp.simplify(alpha*alpha.conjugate()-(6*ratio2-2)) == 0
    # Projection onto a vertex has all matrix elements of magnitude 1/3.
    P = sp.ones(3)/3
    S = sp.diag(w, 1, 1/w)
    assert P*P == P
    assert sp.simplify((S*P).trace()-norm/3) == 0
    assert sp.simplify((P*S*P)-(norm/3)*P) == sp.zeros(3)
    # Positive annihilator in cosine moments k=0..4.
    f = (x-a)**2*(x-b)**2
    coeff = sp.symbols("v:5")
    series = sum(coeff[k]*sp.chebyshevt(k, x) for k in range(5))
    sol = sp.solve(sp.Poly(f-series, x).all_coeffs(), coeff, dict=True)[0]
    assert sp.expand(f-series.subs(sol)) == 0
    # Collective lowering on the two physical candidate outer bits.
    L = sp.Matrix([[0, 1], [0, 0]])
    M = sp.kronecker_product(L, sp.eye(2))+sp.kronecker_product(sp.eye(2), L)
    assert (M.H*M).eigenvals() == {2: 2, 0: 2}
    print("exact qutrit, coherence, cosine polynomial and norm checks passed")


def reduce_to(state, keep):
    n = len(state).bit_length()-1
    rest = [i for i in range(n) if i not in keep]
    order = list(keep)+rest
    d = 2**len(keep)
    y = state.reshape([2]*(2*n)).transpose(order+[i+n for i in order])
    return np.trace(y.reshape(d, len(state)//d, d, len(state)//d), axis1=1, axis2=3)


def write(state, rule, select=None):
    """Unnormalized branch if select is given (used only in history controls)."""
    axes, table = rule
    d = len(table)
    p = 2**axes[0]
    q = len(state)//(d*p)
    y = state.reshape(p, d, q, p, d, q)
    out = np.zeros_like(y)
    for i, j in enumerate(table):
        if select is None or select == i:
            out[:, j, :, :, j, :] += y[:, i, :, :, i, :]
    return out.reshape(state.shape)


def evolve(state, x, time):
    u = unitary(state, time)
    return u@x@u.conj().T


def effects(state, time):
    """Four Heisenberg projectors for BC."""
    u = unitary(state, time)
    d = len(state)//8
    return np.array([u.conj().T@np.kron(np.kron(np.eye(2), np.diag(w)), np.eye(d))@u
                     for w in np.eye(4)])


def probs(state, rule, time):
    return np.einsum('zij,ji->z', effects(state, time), write(state, rule)).real


def witness(state, rate=1.):
    """16 settings. Entries are single event probabilities (C, B or a pair)."""
    rows = [probs(state, ZERO, rate*(TAU+j*T))[3] for j in range(3)]
    rows += [probs(state, FLAG, rate*T)[[1, 3]].sum(),
             probs(state, FLAG, rate*2*T)[0],
             probs(state, FLAG, rate*3*T)[[2, 3]].sum()]
    rows += [probs(state, FLAG, rate*(TAU+j*T))[0] for j in range(3)]
    rows += [probs(state, FLAG, rate*(2*T+k*TAU))[0] for k in range(2, 5)]
    rows += [probs(state, READ, rate*(2*T+k*TAU))[0] for k in range(1, 5)]
    assert len(rows) == 16
    return np.array(rows)


def reconstruction(rho):
    y = witness(rho)
    p = y[4]
    q = reduce_to(rho, (1, 2))[0, 0].real-p
    close(y[:3], 0)
    close(y[[3, 5]], 1)
    close(y[6:9].sum(), p)
    t = np.tanh(.5)
    close([q, p], [(1-t*t)/8, (1+t*t/3)/8])
    H = np.diag([int(j == 2) for j in range(8)])
    for k, (f, d) in enumerate(zip(y[8:12], y[12:]), start=1):
        s = k*TAU
        u = unitary(rho, s)
        observed = (p+2*f-d+q)/2
        close(observed, np.trace(rho@H@u.conj().T@H@u).real)
        r = np.cosh(1)/(1+2*np.cosh(1))
        close(observed, p/3+2*p/3*((1-r)*np.cos(s)+r*np.cos(2*s)))
        close(f, p*((1+2*np.cos(s))/3)**2)
    print(f"16-setting reconstruction p={p:.9f}, q={q:.9f}, gap-2 share={r:.9f}")


def encode(rho, delta, flags=None):
    # In F,B,C,R order use an R distribution depending on total FBC weight.
    # The permutation below relabels (F,R) -> (A,E)=(F,F xor R).
    out = np.zeros((16, 16), complex)
    for n in range(4):
        idx = [i for i in range(8) if i.bit_count() == n]
        block = rho[np.ix_(idx, idx)]
        pn = block[0, 0].real
        close(block.diagonal(), pn)
        assert 0 < delta < pn
        flag = np.diag([1-delta/pn, delta/pn]) if flags is None else flags[n]
        pos = [[2*i+((i//4) ^ r) for i in idx] for r in (0, 1)]
        for r, s in np.ndindex(2, 2):
            out[np.ix_(pos[r], pos[s])] = flag[r, s]*block
    return out


def controls(rho, state, delta):
    assert len(RULES) == 264
    close(state.trace(), 1)
    floor = np.linalg.eigvalsh(state)[0]
    a = (1+np.e+np.exp(2))/3
    assert floor > 0
    if 2*delta <= rho[0, 0].real:
        close(floor, delta/a)
    close(reduce_to(state, (1, 2)), reduce_to(rho, (1, 2)))
    close(witness(state), witness(rho))
    for outer in (0, 3):
        local = reduce_to(state, (outer, 1, 2))
        close(local.diagonal(), rho.diagonal())
        assert np.linalg.norm(local-rho) > .01
        close(probs(local, ZERO, T), [1, 0, 0, 0])
    close(probs(state, ZERO, T), [.5, 0, .5, 0])
    inputs = [np.stack([write(st, r) for r in RULES]) for st in (rho, state)]
    err = 0
    for s in (0., .1, .6, TAU, T, 2*T, 3*T, 2*T+4*TAU):
        x, y = [np.einsum('zij,rji->rz', effects(st, s), batch)
                for st, batch in zip((rho, state), inputs)]
        close(x, y)
        err = max(err, np.max(abs(x-y)))
    # All histories of one retained joint measurement followed by a B read.
    # Compare subnormalized density matrices so zero branches also work.
    for first, second in product(range(4), range(2)):
        ends = []
        for st in (rho, state):
            x = evolve(st, write(st, FLAG, first), .47)
            x = evolve(st, write(x, READ, second), .38)
            ends.append(reduce_to(x, (1, 2)))
        close(*ends)
    # C=0 at the input puts A=0 and E=R after one rotation.
    x = evolve(state, write(state, ((2,), (0, 0))), T)
    outer = reduce_to(x, (0, 3)).diagonal().real
    close(outer, [1-8*delta, 8*delta, 0, 0])
    assert 8*delta >= 8*floor-TOL
    print(f"delta={delta:g} floor={floor:.8f} max 264-rule error={err:.2e} "
          f"outer error={outer[1]:.7f}")


def delayed(rho):
    # T44. Vary the flag coherence without changing any shared history.
    q, p = rho[0, 0].real, rho[2, 2].real
    a = (1+np.e+np.exp(2))/3
    for m in (1, 2, 3, 4):
        eta = q/(1+np.exp(3*m))
        spill = (a+.06)*eta
        assert p-a*eta >= q and 2*a*eta <= q

        def flag(w, low, angle):
            z = np.exp(1j*angle)*np.sqrt((spill-low)*(w-spill-low))
            return np.array([[w-spill, z], [z.conjugate(), spill]])/w

        x, y = flag(q, eta, 0), flag(p, a*eta, np.pi/6)
        state = encode(rho, spill, [x, y, y, x])
        close(np.linalg.eigvalsh(state)[0], eta)
        close(reduce_to(state, (1, 2)), reduce_to(rho, (1, 2)))
        for outer in (0, 3):
            close(reduce_to(state, (outer, 1, 2)).diagonal(), rho.diagonal())
        close(witness(state), witness(rho))
        # x^{iT} is a scalar by design. Only the 0 -> 1 crossing
        # (or 3 -> 2 for the complementary bit) changes the spill.
        u = unitary(y, T)
        err = 7*spill+q*(u@x@u.conj().T)[1, 1].real
        for bit in (0, 1):
            post = evolve(state, write(state, ((2,), (bit, bit))), T)
            close(1-reduce_to(post, (0, 3))[3*bit, 3*bit], err)
            # Reset C, wait T, replace BC, wait T and check B.
            for j in range(4):
                end = evolve(state, write(post, ((1, 2), (j,)*4)), T)
                close(reduce_to(end, (1,))[bit, bit], 1)
        assert 1+7*a < err/eta < 8*a
        print(f"m={m} floor={eta:.9g} error/floor={err/eta:.7f} "
              f"lower={1+7*a:.7f} diagonal={8*a:.7f}")


def main():
    exact()
    rho, joint, _ = extension()
    reconstruction(rho)
    for rate in (.6, 1., 1.4):
        err = abs(witness(rho)-witness(joint, rate)).max()
        assert err > .01  # numerical control only
        print(f"T41 extension rate={rate:g} max witness discrepancy={err:.7f}")
    delayed(rho)
    for delta in (.0001, .01, .05):
        controls(rho, encode(rho, delta), delta)


if __name__ == "__main__":
    main()
