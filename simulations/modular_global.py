"""T42. Global versus local modular time. Run python check.py modular_global."""
import numpy as np
import sympy as sp
from mpmath import iv
from scipy.linalg import expm
from scipy.integrate import quad
from modular_gluing import swap, check


def sites(paulis, n, eye, kron):
    return [[kron(kron(eye(2**i), w), eye(2**(n-i-1))) for w in paulis]
            for i in range(n)]


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), sp.zeros(a[0].rows))


def certificates():
    """Exact spectral weights, SLD expansion and PSD Bernstein coefficients."""
    P, Q = (swap(*ij)[::2, ::2] for ij in [(0, 1), (1, 2)])
    D = sp.I*(P*Q-Q*P)/sp.sqrt(3)
    proj = [(D**2-D)/2, sp.eye(8)-D**2, (D**2+D)/2]  # -1,0,1
    t, u = sp.symbols('t u', real=True)
    a, b = 2*(2*t-u)/(3*sp.sqrt(3)), 2*(t+u)/(3*sp.sqrt(3))
    pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]),
             sp.diag(1, -1)]
    A, B, C = sites(pauli, 3, sp.eye, sp.kronecker_product)
    for x, y, w in zip(A, B, C):
        L = sp.zeros(8)
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            part = proj[i]*w*proj[j]
            assert sp.simplify((part*w).trace()) == sp.Rational(8, 9)
            L += 2*sp.I*(u if j-i == 2 else t)*(part-part.H)
        check((L-a*(x-y)-b*(x*dot(B, C)-y*dot(A, C))).expand())

    A, B, C, E = sites(pauli, 4, sp.eye, sp.kronecker_product)
    M = [x-z for x, z in zip(A, E)]
    V = [m*dot(B, C)-y*dot(M, C) for m, y in zip(M, B)]

    def H(r):
        ops = [r*m+v for m, v in zip(M, V)]
        return dot(ops, ops)-4*sp.eye(16)

    left, right = H(0), H(sp.Rational(1, 2))
    mid = 2*H(sp.Rational(1, 4))-(left+right)/2
    for mat in (left, mid, right):
        assert mat.H == mat
        coeffs = (-mat).charpoly().all_coeffs()  # det(x I + mat)
        assert all(c.is_Rational and c >= 0 for c in coeffs)
    print("exact transition traces, SLD and three PSD certificates passed")


def constants():
    """Enclose elementary scalar estimates for h=1 by interval arithmetic."""
    iv.dps = 30
    q, cut, end, delta = iv.mpf(19)/20, iv.mpf(1)/2000, 3, iv.mpf(1)/1000
    T = 2*iv.pi/3

    def f(k, rate):
        return 1-2/(iv.exp(k/rate)+1)

    def J(s):
        return -iv.log(1-2/(iv.exp(iv.pi*q*s)+1))

    def H(s):
        return -iv.log(1-iv.exp(-2*iv.pi*q*s))

    t, u = f(iv.mpf(1), 1), f(iv.mpf(2), 1)
    weight = 4*t/9
    gamma = (t+u)**2/81
    assert 3*weight < 1
    fast = weight*(t+u-f(1, q)-f(2, q))+gamma
    slow = 1+t*t/3-3*weight/2*(1/f(1, q)+1/f(2, q))
    ef = 2/iv.pi*(2*cut+delta*J(cut)+2*J(end))
    ed = 2*q*T*delta+4/iv.pi*(2*cut+delta*H(cut)+2*H(end))
    assert fast > iv.mpf("0.0099") and ef < iv.mpf("0.0056")
    assert slow > iv.mpf("0.0392") and ed < iv.mpf("0.0127")
    assert ed+4*iv.sqrt(iv.mpf(1)/25000) < slow
    print("slope-controlled bounds passed, F gap >=", gamma.a, "filter errors <=", ef.b, ed.b)

    # Dimension 16, no slope assumption. Each high line is bounded by
    # integrating the positive sine spectrum up to its own half period.
    W, cut, delta = 10**6, iv.mpf(1)/10**10, iv.mpf(1)/10**5
    high = 120*(iv.pi*delta/2+iv.pi**2/(4*W))
    ef = 2*high+2/iv.pi*((W+1)*cut+delta*J(cut)+2*J(end))
    ed = 4*high+2*q*T*delta+4/iv.pi*((W+1)*cut+delta*H(cut)+2*H(end))
    assert high < iv.mpf("0.00219")
    assert ef < iv.mpf("0.00491") and ed < iv.mpf("0.00917")
    assert ed+4*iv.sqrt(iv.mpf(1)/25000) < slow
    print("dimension-controlled bounds passed, filter errors <=", ef.b, ed.b)


def unitary(rho, time):
    p, v = np.linalg.eigh(rho)
    return (v*np.exp(1j*time*np.log(p)))@v.conj().T


def spectral(rho, w, rate):
    p, v = np.linalg.eigh(rho)
    a = v.conj().T@w@v
    diff = p[:, None]-p[None, :]
    mask = diff > 0
    omega = rate*np.log(p[:, None]/p[None, :])[mask]
    mass = (diff*abs(a)**2)[mask]
    L = v@(2j*diff*a/(p[:, None]+p[None, :]))@v.conj().T
    return omega, mass, L


def kick(rho, w, wt):
    vals = []
    for sign in (1, -1):
        k = (np.eye(len(w))-sign*1j*w)/np.sqrt(2)
        vals.append(np.trace(k@rho@k.conj().T@wt).real)
    return (vals[1]-vals[0])/2


def reset_error(rho, b, wt):
    # Pauli twirl B, then prepare a fresh eigenstate of b.
    axes = sites(PAULI, int(np.log2(len(b))), np.eye, np.kron)[1]
    mixed = (rho+sum(x@rho@x for x in axes))/4
    return sum((1-s*np.trace((mixed+s*b@mixed)@wt).real)/4 for s in (-1, 1))


PAULI = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
         np.diag([1, -1])]
I = np.eye(16)
T = 2*np.pi/3


def extension():
    # T41 mixture with exactly the h=1 marginals.
    P, Q, W, ae, ac, be = [np.asarray(swap(i, j), complex)
                            for i, j in [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)]]
    D = 1j*(P@Q-Q@P)/np.sqrt(3)
    L = D+1j*(Q@W-W@Q)/np.sqrt(3)
    rho = expm(-D[::2, ::2])
    rho /= rho.trace()
    eta = 0.05
    s = (np.cosh(1)/(2*(1+np.cosh(1)))-eta/4)/(1-eta)
    d = -np.tanh(.5)/(1-eta)
    p = 3*d*d/(8*s)
    u = (3*s-2*p)/3
    v = 1-s-p-u
    O, F, X = (I+ae)/2, (I+Q)/2, (P+ac+be+W)/2-I
    M, TT = O@(I-F), O@F
    t0 = TT@(X@X-I)/3
    t1 = -TT@(X+2*I)@(X-I)/2
    t2 = TT@(X+2*I)@(X+I)/6
    joint = eta*I/16+(1-eta)*(s*M/3+p*t1/3+d*L/8+u*t0+v*t2/5)
    return rho, joint, ae


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-10, rtol=0)


def filters(w, m):
    """Independent time integrals for the two fixed-rate filters."""
    q = .95

    def g(s):
        return m@np.sin(w*s)

    def integrate(fun, end=12):
        return quad(fun, 0, end, epsabs=1e-12, epsrel=1e-12)[0]

    F = 2*q*integrate(lambda s: g(s)/np.sinh(np.pi*q*s))
    d = 2*q*(integrate(g, T)+integrate(
        lambda s: (2*g(s)-g(s+T)-g(s-T))/np.expm1(2*np.pi*q*s)))
    f = np.tanh(w/(2*q))
    close(F, m@f)
    close(d, m@((1-np.cos(w*T))/f))


def experiments():
    rho, joint, ae = extension()
    A, B, C, E = sites(PAULI, 4, np.eye, np.kron)
    for perturb in (0, .002):
        state = joint+perturb*A[2]@B[2]@C[2]@E[2]
        assert np.linalg.eigvalsh(state)[0] > .001
        for z in (state, ae@state@ae):
            close(np.trace(z.reshape(8, 2, 8, 2), axis1=1, axis2=3), rho)
        for rate in (.6, .95, 1., 1.4):
            U = unitary(state, rate*T)
            gaps, errors = [], []
            for b, w in zip(B, C):
                wt = U.conj().T@w@U
                freq, mass, L = spectral(state, w, rate)
                filters(freq, mass)
                close(kick(state, w, wt), mass@np.sin(freq*T))
                f = np.tanh(freq/(2*rate))
                d = 1-np.trace(state@wt@w).real
                close(d, mass@((1-np.cos(freq*T))/f))
                error = reset_error(state, b, wt)
                errors.append(error)
                assert abs(d-1-np.tanh(.5)**2/3) <= 4*np.sqrt(error)+1e-10
                z = w[::2, ::2]
                x, m, local = spectral(rho, z, 1.)
                close([m[abs(x-i) < 1e-10].sum() for i in (1, 2)],
                      [4*np.tanh(.5)/9]*2)
                gap = mass@f-m@np.tanh(x/2)
                gaps.append(gap)
                embed = np.kron(local, np.eye(2))
                for lo in [embed, ae@embed@ae]:
                    close(np.trace(state@(L-lo)@(L-lo)), 4*gap)
                small = unitary(rho, T)
                close(small.conj().T@z@small, b[::2, ::2])
                close(reset_error(rho, b[::2, ::2], small.conj().T@z@small), 0)
            assert np.mean(gaps) >= ((np.tanh(.5)+np.tanh(1))/9)**2
            print(f"ZZZZ={perturb:g} rate={rate:g} F excess={np.mean(gaps):.7f} "
                  f"mean reset error={np.mean(errors):.7f}")
    # With only ABC prescribed, a product spectator succeeds as a control.
    tau = np.diag([.2, .8])
    for t in (.4, T, 2*T):
        close(unitary(np.kron(rho, tau), t), np.kron(unitary(rho, t), unitary(tau, t)))


if __name__ == "__main__":
    certificates()
    constants()
    experiments()
