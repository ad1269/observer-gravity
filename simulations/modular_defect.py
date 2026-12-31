"""T40. Finite modular pulses, conditional mutual information and rare probes.

Three qubits. Natural logs. Recompute generators once per reference state.
Run from the repository root with python check.py modular_defect.
"""
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import xlogy

I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
P1 = (I-Z)/2
k = np.kron
norm = np.linalg.norm
tol = 3e-9


def marginals(rho):
    r = rho.reshape([2]*6)
    ab = np.trace(r, axis1=2, axis2=5)
    return (ab.reshape(4, 4), np.trace(ab, axis1=0, axis2=2),
            np.trace(r, axis1=0, axis2=3).reshape(4, 4))


def spectrum(rho):
    d, v = np.linalg.eigh(rho)
    assert min(d) > 0 and abs(sum(d)-1) < tol
    return np.log(d), v


def function(spec, f):
    d, v = spec
    return (v*f(d)) @ v.conj().T


def entropy(a):
    x = np.linalg.eigvalsh(a)
    return -sum(xlogy(x, x))


def comm(a, b):
    return a@b-b@a


def weight(t):
    return np.pi/(2*np.sinh(np.pi*t)**2)


def check_state(rho, mellin=False):
    ab, b, bc = marginals(rho)
    S = entropy(ab)+entropy(bc)-entropy(b)-entropy(rho)
    assert S > -tol
    specs = list(map(spectrum, [ab, b, bc, rho]))
    def extend(A, B, C, R):
        return k(A, I), k(k(I, B), I), k(I, C), R
    A, B, C, _ = extend(*(function(s, lambda x: -x) for s in specs))
    root = function(specs[-1], lambda x: np.exp(x/2))
    F = comm(A-B, C-B)
    rms = norm(F@root)
    # Safe upper bounds on number of frequencies and bandwidth.
    N = 4*2*4
    omega = sum(norm(o, 2) for o in (A, B, C))
    u = max(1., omega)
    beta = 2*np.pi+u
    upper = 8*np.pi*N*beta/(np.e*u**2)*(omega+beta*np.sqrt(N/2))**4
    assert rms**2 <= upper*max(S, 0)+tol

    def paths(t):
        a, b0, c, full = extend(*(function(s, lambda x: np.exp(1j*t*x)) for s in specs))
        return a@b0.conj().T@c, c@b0.conj().T@a, full
    def weighted(t, i, j):
        seq = paths(t)
        return weight(t)*norm((seq[i]-seq[j])@root)**2
    def integral(i, j):
        return quad(lambda t: weighted(t, i, j)+weighted(-t, i, j),
                    0, 10, epsabs=2e-11, epsrel=2e-11, limit=180)[0]
    left, right, diff = integral(0, 2), integral(1, 2), integral(0, 1)
    assert max(left, right, diff/4) <= S+tol
    for t in [-.5, -.08, .06, .36, .9]:
        u, v, _ = paths(t)
        assert norm((u-v)@root)**2 <= N*diff/(.2*weight(abs(t)+.2))+tol
    h = .0002
    def defect(t):
        u, v, _ = paths(t)
        return u-v
    assert norm((defect(h)+defect(-h))/(2*h*h)+F) < 2e-5
    if mellin:
        # Independent real resolvent integral. Hilbert-Schmidt coordinates
        # use column stacking. V maps X to (X rho_ab^{-1/2} ⊗ I) rho^{1/2}.
        def flat(M):
            return M.reshape(-1, order='F')
        inv = function(specs[0], lambda x: np.exp(-x/2))
        V = np.column_stack([flat(k(x.reshape(4, 4, order='F')@inv, I)@root)
                             for x in np.eye(16)])
        delta = k(np.linalg.inv(rho).T, k(I, bc))
        delta0 = k(np.linalg.inv(ab).T, k(I, b))
        assert norm(V.conj().T@delta@V-delta0) < tol
        xi = flat(function(specs[0], lambda x: np.exp(x/2)))
        def densities(x):
            s = np.exp(x)
            # Direct solves rather than the imaginary powers used above.
            r = (np.linalg.solve(delta+s*np.eye(64), V@xi)
                 - V@np.linalg.solve(delta0+s*np.eye(16), xi))
            return s*s*norm(r)**2, s*np.vdot(r, delta@r).real
        q, z = [quad(lambda x: densities(x)[i], -50, 50,
                     epsabs=1e-11, epsrel=1e-11)[0] for i in range(2)]
        assert abs(q-right) < tol and abs(q+z-S) < tol
        print('Mellin, resolvent, total', right, q, q+z)
    return S, rms, diff, paths


def H(x):
    y = np.array([(1+x)/2, (1-x)/2])
    return -sum(xlogy(y, y))


def rare():
    a = .5
    t = np.pi/(4*np.arctanh(a))
    probed = k(np.array([0., 1.]), k(np.ones(2)/np.sqrt(2), np.array([1., 0.])))
    def receiver(U, probe=probed):
        amp = (U@probe).reshape(4, 2)
        return amp.T@amp.conj()
    for p in [1/8, 1/32, 1/128, 1/512, 1/2048]:
        b = .8
        sigma = (np.eye(4)+a*k(X, X))/4
        tau = k(I+b*Z, I)/4
        rho = (1-p)*k(I-P1, sigma)+p*k(P1, tau)
        S, rms, diff, paths = check_state(rho)
        u, v, _ = paths(t)
        contrast = norm(receiver(u)-receiver(v), 'nuc')/2
        easy = k(X, np.eye(4))@probed
        assert norm(receiver(u, easy)-receiver(u)) < tol
        signal = norm(receiver(v, easy)-receiver(v), 'nuc')/2
        assert abs(probed@rho@probed-p/4) < tol
        def closed(b, z):
            r = np.hypot((1-p)*a, p*b)
            beta = np.arctanh(p*b)
            gap = H(r)-H(p*b)+(1-p)*(np.log(2)-H(a))
            factor = 2*np.arctanh(r)*(1-p)*a/r
            val = factor*np.hypot(np.sqrt(1-p)*beta, np.sqrt(p)*(z-beta))
            return gap, val
        exact, predicted = closed(b, np.arctanh(b))
        assert abs(S-exact) < tol and abs(rms-predicted) < tol
        # In this second family never obtain z by logging a rounded zero.
        # Keep the exact parameter z=1/p, even when tanh(z) rounds to 1.
        gap, large = closed(np.tanh(1/p), 1/p)
        assert gap > 0 and large > .8/np.sqrt(p)
        print('p, I, weighted integral, RMS, order contrast, bit contrast, second RMS',
              p, S, diff, rms, contrast, signal, large)
    assert signal > .999 and contrast > .999 and abs(gap/p+.5*np.log(1-a**2)) < .001


def sharp_width():
    # Asymptotics at p=exp(-128) require more than double precision.
    def ent(x):
        return -sum(v*mp.log(v) for v in ((1+x)/2, (1-x)/2))
    with mp.workdps(100):
        for n in [4, 8, 16, 32, 64, 128]:
            p = mp.exp(-n)
            a = 1-p
            r = a*mp.sqrt((1-p)**2+p**2)
            z = mp.atanh(p*a)
            scale = 2*mp.atanh(r)*(1-p)*a/r
            rms = scale*mp.sqrt((1-p)*z*z+p*(mp.atanh(a)-z)**2)
            gap = ent(r)-ent(p*a)+(1-p)*(mp.log(2)-ent(a))
            ratio = rms/(mp.sqrt(n**3*gap))
            print('log(1/p), I/(p log(1/p)), RMS/(sqrt(I) log(1/p)^1.5)',
                  n, float(gap/(p*n)), float(ratio))
        assert abs(ratio-1/mp.sqrt(2)) < .01
        assert abs(gap/(p*n)-mp.mpf('.5')) < .005


if __name__ == '__main__':
    rng = np.random.default_rng(1977)
    for n in range(3):
        T = rng.normal(size=(8, 8))+1j*rng.normal(size=(8, 8))
        M = T@T.conj().T+3*np.eye(8)
        print('generic I, RMS, integral', check_state(M/np.trace(M), n == 0)[:3])
    # Exact Markov, noncommuting uncorrected generators.
    state = k((np.eye(4)+.4*k(X, X)+.3*k(I, Z))/4, I/2)
    assert max(abs(x) for x in check_state(state)[:3]) < tol
    A, _, C = marginals(state)
    assert norm(comm(k(function(spectrum(A), np.negative), I),
                     k(I, function(spectrum(C), np.negative)))) > .1
    for step in [.1, .01, .001]:
        state = (np.eye(8)+.5*k(k(X, X), I)+step*k(I, k(Z, Z)))/8
        S, rms, _, _ = check_state(state)
        assert abs(rms-2*np.arctanh(.5)*np.arctanh(step)) < tol
        print('fixed floor, RMS/sqrt(I)', step, rms/np.sqrt(S))
    rare()
    sharp_width()
