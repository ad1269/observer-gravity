"""T39, T40b. Conditional readings vs frozen modular pulse operations."""
import numpy as np
import sympy as sp
from scipy.linalg import expm

i2, i8 = np.eye(2), np.eye(8)
P = i8.reshape([2]*6).swapaxes(0, 1).reshape(8, 8)
Q = i8.reshape([2]*6).swapaxes(1, 2).reshape(8, 8)
S = P@Q@P
R = P@Q
D = 1j*(R-R.T)/np.sqrt(3)
X = i2[::-1]
Z = np.diag([1., -1.])
plus = np.ones(2)/np.sqrt(2)
k = np.kron
pi = np.pi


def close(a, b, tol=1e-9):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def norm(a):
    return np.linalg.norm(a, 2)


def marginal(a, *keep):
    axes = list(keep)+[i for i in range(3) if i not in keep]
    m = 2**len(keep)
    return a.reshape([2]*6).transpose(axes+[3+i for i in axes]).reshape(
        m, 8//m, m, 8//m).trace(axis1=1, axis2=3)


def K(rho):
    d, V = np.linalg.eigh(rho)
    assert d.min() > 0
    return -(V*np.log(d))@V.conj().T


def entropy(rho):
    return np.trace(K(rho)@rho).real


def info(rho):
    return (entropy(marginal(rho, 0, 1))+entropy(marginal(rho, 1, 2))
            -entropy(marginal(rho, 1))-entropy(rho))


def generators(rho):
    A, B = k(K(marginal(rho, 0, 1)), i2), k(i2, K(marginal(rho, 1, 2)))
    return A, B, 1j*(A@B-B@A)


def trace_dist(a, b):
    return sum(abs(np.linalg.eigvalsh(a-b)))/2


def route(h):
    c, s = np.cosh(h), np.sinh(h)
    z = 4*(1+c)
    kappa = np.log(3*c/(2+c))/2
    dt = 2*pi/(3*h)
    tau = 2*pi/(3*np.sqrt(3)*kappa**2)
    tick = pi/(2*kappa)
    rho = expm(-h*D)/z
    A, B, J = generators(rho)
    close(J, np.sqrt(3)*kappa**2*D)
    close(K(rho)-np.log(z)*i8, h*J/(np.sqrt(3)*kappa**2))
    close(expm(-1j*tau*J), R)
    close(expm(-1j*dt*(K(rho)-np.log(z)*i8)), R)
    a, b = expm(-1j*tick*A), expm(-1j*tick*B)
    close(a@b@a.conj().T@b.conj().T, R.T)
    # Test routing of every single-site matrix unit on the full Hilbert space.
    for m in np.eye(4).reshape(4, 2, 2):
        close(R.T@k(m, np.eye(4))@R, k(np.eye(4), m))

    def fixed(x):
        return (i8+(c-1)*D@D+x*D)/z
    null = fixed(0)
    close(fixed(-s), rho)
    for x in (-s, -s/2, 0., s):
        state = fixed(x)
        for j in range(3):
            keep = (j, (j+1) % 3)
            close(marginal(state, *keep), marginal(rho, *keep))
        close(generators(state)[2], J)
        extra = (2/z)*((c+x)*np.log1p(x/c)+(c-x)*np.log1p(-x/c))
        close(info(state)-info(null), extra)
        coeff = (np.log(c+x)+np.log(c-x))/2
        close(K(state), np.log(z)*i8-coeff*D@D-np.arctanh(x/c)*D)
        # One shared data analysis. Flag AB unequal and compare to C.
        blocks = [state[np.ix_([4+j, 2+j], [4+j, 2+j])] for j in range(2)]
        rate = (1+2*c)/(3*(1+c))
        for m in blocks:
            close(np.trace(m), rate/2)
        m0, m1 = [2*m/rate for m in blocks]
        close(X@m0@X, m1)
        close(.5+.5*trace_dist(m0, m1), .5+np.sqrt(3)*abs(x)/(2*(1+2*c)))
        projected = marginal(rho, 0, 1)[np.ix_([2, 1], [2, 1])]/rate
        close((m0+m1)/2, projected)
        w = expm(-1j*tick*K(projected))
        close(w@m0@w.conj().T, m1)
    # Zero partial traces preserve all pairs and Tr D, raising CMI.
    delta = np.min(np.linalg.eigvalsh(rho))*.7*k(k(Z, Z), Z)
    other = rho+delta
    close(np.trace(delta@D), 0.)
    close(info(other)-info(rho), np.trace(other@(K(rho)-K(other))))
    assert info(other) > info(rho)

    # Number-one sector. Canonical purification in the port basis.
    ix = [4, 2, 1]
    r = rho[np.ix_(ix, ix)]
    rate = (1+2*c)/z
    close(r.trace(), rate)
    r /= rate
    root = expm(-K(r)/2)
    states = np.sqrt(3)*root  # j-th column conditional on reference j
    close(states@states.conj().T/3, r)
    close(expm(-1j*dt*(K(r)-np.log(1+2*c)*np.eye(3)))@states,
          np.roll(states, -1, axis=1))
    score = (1+2*np.cosh(h/2))**2/(3*(1+2*c))
    close(abs(states.diagonal())**2, np.full(3, score))
    close(score, np.tanh(pi/(2*dt))/(3*np.tanh(pi/(6*dt))))
    pair = .5+np.sqrt(3)*s/(2*(1+2*c))
    print("h,pair success,packet success,packet acceptance,swap step,cycle area",
          *[round(float(y), 8) for y in [h, pair, score, rate, tick, tau]])
    if h == 1.:
        # Verify a small-angle loop sequence. Matrices act rightmost first.
        errors = []
        for n in (64, 256, 1024, 4096):
            x, y = [expm(-1j*np.sqrt(tau/n)*H) for H in (A, B)]
            W = y@x@y.conj().T@x.conj().T
            errors.append(norm(np.linalg.matrix_power(W, n)-R))
        print("loop errors", errors)
        assert all(y < .6*x for x, y in zip(errors, errors[1:]))


def contrast(a, b, s, t, c):
    U = expm(-1j*t*b)@expm(-1j*s*a)
    def output(x):
        v = U@k(k(x, plus), c)
        return marginal(np.outer(v, v.conj()), 2)
    return trace_dist(output(i2[0]), output(i2[1]))


def expansions():
    # Taylor arithmetic of r log r around r=1, with normalized degeneracies.
    u = sp.symbols('u')
    def mean(xs):
        return sp.expand(sum(x+sum((-x)**j/(j*(j-1)) for j in range(2, 8))
                             for x in xs)/len(xs))
    v = u**2/2
    num = mean([u+v/2]*2+[-2*u+v/2, -3*v/2])-2*mean([u/2]*3+[-3*u/2])
    assert sp.series(num, u, 0, 5).removeO() == u**4/16
    num = (mean([u**2+i*sp.sqrt(5)*u for i in (-1, 1)]+[-u**2+u, -u**2-u])
           -2*mean([sp.sqrt(2)*u, -sp.sqrt(2)*u])+mean([u, -u]))
    assert sp.series(num, u, 0, 8).removeO() == u**6/10


def words(u):
    rho = (i8+u*(P+Q-i8)+u*u/2*(S-i8/2))/8
    a, b, _ = generators(rho)
    gap = np.arctanh(u/(1-u/2))
    for s, t in ((.4, .6), (-1., .7), (pi/(2*gap),)*2):
        alpha, beta = gap*s, gap*t
        pred = abs(np.sin(alpha)*np.sin(beta))*np.sqrt(1-np.sin(alpha)**2*np.cos(beta)**2)
        close(contrast(a, b, s, t, i2[0]), pred)
    # B is now noncentral.
    r = (i8+u*(k(k(i2, X), i2)+k(k(Z, Z), i2)+k(k(i2, Z), Z))
         +u*u*k(k(Z, i2), Z))/8
    a, b, _ = generators(r)
    duration = pi/(2*np.arctanh(np.sqrt(2)*u))
    close(contrast(a, b, duration, duration/2, plus), 1/np.sqrt(2))
    ab = lambda theta: expm(-1j*theta*a/np.arctanh(np.sqrt(2)*u))
    bc = lambda theta: expm(-1j*theta*b/np.arctanh(np.sqrt(2)*u))
    T = ab(pi/4)@bc(-pi/8)
    free = T@ab(pi/2)@bc(-pi/2)@T.conj().T
    # Common phase cancels between the two equal-spectrum middle gates.
    for i in range(2):
        for j in range(2):
            v = k(k(i2[i], plus), i2[j])
            close(free@v, (1j if i != j else 1)*v)
    print("u, CMI/u^4, CMI/u^6", u, info(rho)/u**4, info(r)/u**6)


if __name__ == "__main__":
    close(D@D, i8-(P+Q+S)/3)
    for h in (.1, .3, 1., 2., 4.):
        route(h)
    expansions()
    for u in (.2, .1, .05, .025):
        words(u)
