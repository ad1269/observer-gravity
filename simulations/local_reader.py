"""T57. Bare six-state reader and a three-dimensional soft-band control."""
import numpy as np
from scipy.linalg import eigh, block_diag
from scipy.optimize import brentq
from scipy.special import gammaln, i0e
from scipy.integrate import quad

a, b = .75, .5
d = b*b/a
L = .55*np.eye(2) + .25*np.array([[1., -1.], [-1., 1.]])


def dress(k):
    k = np.asarray(k)
    alpha = b*np.linalg.solve(L+d*np.diag(k), k)
    return a*sum(k)-b*k@alpha, alpha


def experiment(p, gain, mode, phase):
    # Six reachable labels (clock,bit). Battery level 2-clock is implicit.
    if mode == 'neutral':
        q = np.array([.5, -.5])
        k = q/(1-d*np.linalg.solve(L,q))
        ks = [k, k[::-1]]
    elif mode == 'exchange':
        ks = [[1., 0.], [0., 1.]]
    else:
        target = dress([1., 1.])[0]
        s = brentq(lambda x: dress([x, 0.])[0]-target, 0., 5., xtol=1e-14)
        ks = [[s, 0.], [1., 1.]]
    E = dress(ks[0])[0]
    assert abs(E-dress(ks[1])[0]) < 1e-13
    ready = [0., 0.] if mode in ('cold','neutral') else ks[0]
    conf = [ready, ready] + ks + [ready, ready]
    alpha = np.array([dress(k)[1] for k in conf])
    w = np.exp(-np.sum((alpha[2:4]-alpha[0])**2, axis=1)/2)
    had = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    U = np.diag([1., np.exp(1j*phase)]) @ had
    V = np.zeros((6, 6), complex)
    V[2:4, :2] = gain * np.diag(1/w) @ U
    V[4:, 2:4] = gain * had @ np.diag(1/w)
    V += V.conj().T.copy()
    assert abs(np.linalg.norm(V, 2)-np.sqrt(2)*gain/min(w)) < 1e-13
    n = p+1
    c = np.diag(np.sqrt(np.arange(1, n)), 1)
    ops = [np.kron(c, np.eye(n)), np.kron(np.eye(n), c)]
    eye = np.eye(n*n)
    h0 = sum(L[i,j]*ops[i].T @ ops[j] for i in range(2) for j in range(2))
    contacts = [a*eye + d*o.T @ o - b*(o+o.T) for o in ops]

    def diagonal(k):
        # Cold launch lends energy E to the middle arms and recovers it.
        supplement = E if mode == 'cold' and not any(k) else 0.
        return h0+sum(x*op for x,op in zip(k,contacts))+(supplement-E)*eye

    H = block_diag(*(diagonal(k) for k in conf))+np.kron(V, eye)
    # Common rest, clock/battery and positive offset omitted as a phase.
    def cloud(v):
        m = np.arange(n)
        parts = [x**m*np.exp(-.5*gammaln(m+1)) for x in v]
        h = np.kron(*parts)
        return h/np.linalg.norm(h)

    start = np.kron(np.eye(6)[0], cloud(alpha[0]))
    ev, evec = eigh(H)
    coeff = evec.conj().T @ start
    T = np.pi/(np.sqrt(2)*gain)

    def evolve(t):
        return (evec @ (coeff*np.exp(-1j*t*ev))).reshape(6, -1)

    mid = evolve(T/2)
    ideal_arms = np.array([U[i,0]*cloud(v) for i,v in enumerate(alpha[2:4])])
    arms = abs(np.vdot(ideal_arms, mid[2:4]))**2
    final = evolve(T)
    probs = np.sum(abs(final[4:])**2, axis=1)
    assert abs(np.linalg.norm(final)-1.) < 1e-11
    return np.r_[E, min(w), arms, probs]


def soft():
    # Infinite volume, then small gap. Exact cubic-lattice integrals by scaling each p_j.
    # |sin(p_j/2)| is used to bound the discrete symbol on the small cube.
    # Report the actual low-cube amplitude and its analytic lower bound.
    x, w = np.polynomial.legendre.leggauss(32)
    weight = np.einsum('i,j,k->ijk', w, w, w)/(2*np.pi)**3
    for gap in [1e-2, 1e-4, 1e-6, 1e-8]:
        scale = np.sqrt(gap/3)
        z = 4*np.sin(x*scale/2)**2
        lam = gap+z[:,None,None]+z[None,:,None]+z[None,None,:]
        rho = scale**3*weight.sum()
        D = b*np.sqrt((scale**3*weight/lam**2).sum())
        bound = b*np.sqrt(rho)/(2*gap)
        assert bound <= D <= 2*bound
        print('gap, D, lower, scaled D', gap, D, bound, D*gap**.25)

    # For a unit effective dipole q, J=1, the screened inverse weighted
    # displacement at zero free gap is b² [G(0)-G(r)]/(3r).
    def heat(t):
        return i0e(2*t)**3
    for r in (1e-2,1e-4,1e-6,1e-8):
        def kernel(s):
            t = np.exp(s)
            return -t*heat(t)*np.expm1(-r*t)
        value = quad(kernel, -42, 84, epsabs=1e-15, epsrel=1e-11)[0]
        scaled = b*b*value/(3*np.sqrt(r))
        print('regularizer, scaled dipole inverse', r, scaled)
    np.testing.assert_allclose(scaled, b*b/(12*np.pi), rtol=1e-4)


if __name__ == '__main__':
    for mode in ('exchange','redistribute','cold','neutral'):
        for p, gain in ((3,.05),(5,.05),(7,.05),(7,.01),(7,.003)):
            row = experiment(p, gain, mode, 0.)
            print(mode, p, gain, 'E, min overlap, arm fidelity, P0, P1', row)
        for theta in (0., np.pi/2, np.pi):
            row = experiment(9,.003,mode,theta)
            print('phase',theta,row[-3:])
            expected = np.array([.5, np.cos(theta/2)**2, np.sin(theta/2)**2])
            np.testing.assert_allclose(row[-3:], expected, atol=.002, rtol=0)
    soft()
