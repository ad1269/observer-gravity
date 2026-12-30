"""T27. Exact local Fourier transfer, packet and boundary checks. No random data."""
from itertools import product

import sympy as sp

I = sp.eye(3)
vec = sp.Matrix
k, l = vec([1, 0, 0]), vec([0, 1, 0])
h = vec([[0, 0, 0], [0, 1, 2], [0, 2, -1]])
p = vec([[2, 0, 1], [0, 0, 0], [1, 0, -2]])
assert h*k == p*l == sp.zeros(3, 1) and h.trace() == p.trace() == 0
assert k.cross(l).dot(k.cross(l)) != 0
m = 2


def pair(x, y):
    return (x.T*y).trace()


def sym(x, y):
    return x*y.T+y*x.T


# ADM existence witness: a=2, b=1/2, alpha=1, spatial generator J=2V.
# Nonzero-transfer coefficients only. Complex exponentials polarize real probes.
# Derivatives supply factors i. Test momenta are q,r, field momenta k,l.
def scalar_gradient(q, b):  # variation wrt phi, unit mode at b
    return m*m+b.dot(b+q)


def normal(q, r):
    # h_k and pi_l. Gradient of -sqrt(g) R smeared by q, TT at k.
    def d0(x):
        return x*x.T-I*x.dot(x)

    def d1(x):
        # N Einstein + g^ij Laplacian(N) - covariant Hessian(N).
        return ((k.dot(k)/2+x.dot(x))*h + I*x.dot(h*x) - sym(x, h*x)
                + (k.dot(x)*h-sym(k, h*x))/2)

    lower = 2*pair(d1(q)-d1(r), p)
    cubic = pair(d0(q)-d0(r), 2*(h*p+p*h)-I*pair(h, p))
    w = r-q
    rhs = -w.dot(k)*pair(h, p)-pair(sym(q+r, h*w), p)
    assert lower+cubic == rhs

    # phi_k and Pi_l
    matter = scalar_gradient(q, k)-scalar_gradient(r, k)
    assert matter == -w.dot(k)
    return lower, cubic, rhs, matter


def mixed(q, r, u):
    # {J[u exp(i q x)], G[exp(i r x)]}, divide out one i throughout.
    # pi_k pi_l, phi_k phi_l and Pi_k Pi_l. No spatial curvature term
    # survives at h=0. J has no cubic part in these coordinates.
    assert q+r+k+l == sp.zeros(3, 1)
    dJ1 = sym(q, u)

    def tensor(b, t):
        return -u.dot(q+b)*t + sym(t*q, u)

    potential = m*m-k.dot(l)
    grad3 = [2*(h*p+p*h)-I*pair(h, p),
             (I*potential+sym(k, l))/2, -I/2]
    lower = [2*(pair(tensor(k, h), p)+pair(tensor(l, p), h)),
             -u.dot(k)*scalar_gradient(r, l)-u.dot(l)*scalar_gradient(r, k),
             -u.dot(q+k)-u.dot(q+l)]
    rhs = [u.dot(r)*x for x in (2*pair(h, p), potential, 1)]
    cubic = [-pair(dJ1, g) for g in grad3]
    assert [x+y for x, y in zip(lower, cubic)] == rhs
    return lower, cubic, rhs


def transfer():
    x, y, z = sp.symbols("q1:4")
    q = vec([x, y, z])
    r = -q-k-l
    # Enforce polynomial identities in all transfer and shift components.
    # Simplify exact equalities inside the tests by interpolating on a grid
    # exceeding the degree in each variable (at most 2; linear in shift).
    failures = [0]*4
    for point in product((-1, 0, 2), repeat=3):
        sub = dict(zip((x, y, z), point))
        Q, R = q.subs(sub), r.subs(sub)
        failures[0] += int(normal(Q, R)[1] != 0)
        for u in I.columnspace():
            for j, correction in enumerate(mixed(Q, R, u)[1]):
                failures[j+1] += int(correction != 0)
    assert min(failures) > 0
    Q = vec([1, 2, -1])
    R = -Q-k-l
    print("NN (22,13+31,J,KG)", normal(Q, R))
    print("mixed (22,13,G) in pp,phi phi,Pi Pi", mixed(Q, R, vec([2, 1, 3])))
    print("failures omitting cubic terms (NN /27, mixed each /81)", failures)


def symbols():
    # Scalar trace test and independence of higher derivatives.
    A, B, s, mass2, t, z = sp.symbols("A B s M t z", real=True)
    P = sp.diag(*sp.symbols("p1:4"))
    grad = sp.diag(0, -z, -z)
    assert sp.expand(pair(A*P+B*I*P.trace(), grad)
                     - z*(A*P[0, 0]-(A+2*B)*P.trace())) == 0
    f = sp.Function("f")(z)
    w = mass2+s*z
    # Symmetrized first moment of L acts by i*k_j (2 L d/dz + L').
    v = sp.Function("v")(z)

    def moment(L, u):
        return 2*L*u.diff(z)+L.diff(z)*u

    kinetic, potential = f*t, f*w/t
    assert sp.simplify(t*moment(potential, v)-moment(kinetic, w*v/t)+s*f*v) == 0
    nn = moment(kinetic, potential*v)-kinetic*moment(potential, v)
    assert sp.simplify(nn-(s*f**2+2*w*f*f.diff(z))*v) == 0
    # Uniform shift at wavevector perpendicular to tested axis.
    j = sp.Symbol("kj", real=True)
    r = sp.Function("r")
    assert (j*r(z+j*j)).diff(j).subs(j, 0) == r(z)
    # Sharp mismatch in the five positive ratios (not a bound on
    # approximate generators before reduction). x = speed^(1/3).
    ell, rm, rt, u, x = sp.symbols("ell rm rt u x", positive=True)
    ratios = [s*ell/rt, rt/u, u/rm, rm, 1/(rm*ell)]
    assert sp.cancel(sp.prod(ratios)*rm) == s
    fitted = {s: x**6, ell: x**-2, rm: x, u: x**2, rt: x**3}
    assert all(sp.cancel(y.subs(fitted)) == x for y in ratios)
    for speed2 in (sp.Rational(1, 4), 1, 4):
        worst = max(float(speed2), 1/float(speed2))**(1/6)
        print("speed^2, sharp five-ratio factor", speed2, worst)


def flux():
    # Smooth radial solution for Gaussian normalized energy envelope,
    # plus independent Fourier check of vector tail. No periodic zero mode.
    r, alpha, energy, width = sp.symbols("r alpha E w", positive=True)
    f = alpha*energy*sp.erf(r/width)/(8*sp.pi*r)
    rho = energy*sp.exp(-(r/width)**2)/(sp.pi**sp.Rational(3, 2)*width**3)
    assert sp.simplify(-2*(r*r*f.diff(r)).diff(r)/r**2-alpha*rho) == 0
    assert sp.limit(-8*sp.pi*r*r*f.diff(r), r, sp.oo) == alpha*energy
    d, W = vec(sp.symbols("d:3")), vec(sp.symbols("W:3"))
    assert ((sym(d, W)-I*d.dot(W))*d-d.dot(d)*W).applyfunc(sp.expand).is_zero_matrix
    print("Gaussian flux", alpha*energy)


def alternate_background():
    # Minimal k-essence, X=(v^2-y^2)/2, one spatial gradient y.
    # Derivatives pulled back through the Legendre transform.
    v, y, eta = sp.symbols("v y eta", real=True)
    X = (v**2-y**2)/2
    P = X+eta*X**2
    pi = P.diff(v)
    H = pi*v-P
    Hpi = sp.cancel(H.diff(v)/pi.diff(v))
    Hy = H.diff(y)-Hpi*pi.diff(y)
    assert Hpi == v and sp.expand(Hpi*Hy-pi*y) == 0
    cs2 = (-P.diff(y, 2)/P.diff(v, 2)).subs({y: 0, v: 1, eta: 1})
    assert cs2 == sp.Rational(1, 2)
    print("rolling matter speed^2 with canonical bracket", cs2)


if __name__ == "__main__":
    symbols()
    transfer()
    flux()
    alternate_background()
