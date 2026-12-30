"""T26. Retarded T25 response and a separate cubic conservation test."""
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
import sympy as sp


def check_symbols():
    # Use commuting derivatives d_i (no factors of i).
    d = sp.Matrix(sp.symbols("d:3"))
    lap = d.dot(d)
    eye = sp.eye(3)
    a, b, n = sp.symbols("a b n", nonzero=True)
    w = a*b

    def symmetric(name):
        x, y, z, u, v, t = sp.symbols(name + ":6")
        return sp.Matrix([[x, u, v], [u, y, t], [v, t, z]])

    def grad(v):
        return (v*d.T + d*v.T)/2

    def reverse(m):
        return m - eye*sp.trace(m)/2

    def zero(m):
        assert all(sp.expand(x) == 0 for x in sp.Matrix(m))

    h, p, stress = map(symmetric, ("h", "p", "T"))
    beta = sp.Matrix(sp.symbols("B:3"))
    q = d.dot(h*d) - lap*sp.trace(h)
    s = p*d
    ric = 2*grad(h*d) - lap*h - d*d.T*sp.trace(h)
    k0 = ric - eye*q
    cstar = d*d.T - eye*lap
    dh = a*reverse(p) + grad(beta)
    dp = -b*k0 + cstar*n + stress
    dn = -w*sp.trace(p)/2
    dbeta = w*(2*h*d - d*sp.trace(h)) - a*d*n
    ddh = a*reverse(dp) + grad(dbeta)
    ddbeta = w*(2*dh*d - d*sp.trace(dh)) - a*d*dn
    ddn = -w*sp.trace(dp)/2
    assert sp.expand(d.dot(dh*d) - lap*sp.trace(dh) - a*d.dot(s)) == 0
    zero(dp*d - stress*d)
    zero(ddh - w*lap*h - a*reverse(stress) - w*q*eye/2)
    zero(ddbeta - w*lap*beta - 2*w*a*s)
    assert sp.expand(ddn - w*lap*n + w*(b*q + sp.trace(stress))/2) == 0

    # Tidal tensor multiplied by a/alpha. Let the shift derivative vary.
    free = sp.Matrix(sp.symbols("W:3"))
    tidal = grad(free) + a*n*d*d.T - (a*reverse(dp) + grad(free))
    zero(tidal - w*(ric - eye*q/2) + a*reverse(stress))

    # Quadrupole source, with z standing for a time derivative and psi suppressed.
    z = sp.Symbol("z")
    A = sp.diag(1, -1, 0)
    rho, j, sigma = d.dot(A*d), -z*A*d, z**2*A
    assert sp.expand(z*rho + d.dot(j)) == 0
    zero(z*j + sigma*d)
    print("Exact source, constraint, wave and tidal symbols passed")


def check_axis():
    # Differentiate the three metric contributions at an off-source detector.
    x, y, r, c, t = sp.symbols("x y r c t", positive=True)
    F = sp.Function("F")
    u = F(t-r/c)/r
    # Exact transverse jet through degree four at z=r.
    v = x*x+y*y
    jet = (u + v*u.diff(r)/(2*r)
           + v**2*(u.diff(r, 2)/r**2 - u.diff(r)/r**3)/8)
    density = jet.diff(x, 2) - jet.diff(y, 2)
    plus = 0
    for coord, sign in [(x, 1), (y, -1)]:
        g00 = c**4*density
        g0i = 2*c**2*sign*jet.diff(coord, t)
        gii = 2*sign*jet.diff(t, 2) + c**2*density
        eii = g0i.diff(coord, t) - (g00.diff(coord, 2)+gii.diff(t, 2))/2
        plus += sign*eii/2
    expected = -sum(w*sp.diff(F(t-r/c), t, m)
                    for m, w in enumerate(weights(r, c)))
    assert sp.simplify(plus.subs({x: 0, y: 0}) - expected) == 0
    print("Exact axial near and radiation terms passed")


def weights(r, c):
    return [3*c**4/r**5, 3*c**3/r**4, 3*c**2/r**3, 2*c/r**2, 1/r]


def check_pulse():
    # In matter units, b(z) is the zero-extended bump on |z|<1.
    z = sp.Symbol("z")
    bump = sp.exp(1-1/(1-z**2))
    jets = [sp.lambdify(z, sp.diff(bump, z, m), "numpy") for m in range(5)]
    radius = 0.5
    nodes, weights_gl = roots_legendre(384)

    def read(t, r, c):
        tau = t-r/c
        lo, hi = max(-radius, c*(tau-2)), min(radius, c*tau)
        if lo >= hi:
            return 0., 0.
        samples = (hi-lo)*nodes/2 + (hi+lo)/2
        values = []
        for m, w in enumerate(weights(r, c)):
            def integrand(s):
                return -w*jets[0](s/radius)*jets[m](tau-1-s/c)/(2*c*c)

            adaptive, _ = quad(integrand, lo, hi, epsabs=1e-11, epsrel=1e-12)
            fixed = (hi-lo)/2 * np.dot(weights_gl, integrand(samples))
            values.append([adaptive, fixed])
        return np.sum(values, axis=0)

    speeds = [0.5, 1., 2.]
    worst = 0.
    for r in [8., 12.]:
        print(f"r={r:g}, columns c={speeds}, E_plus per unit gain and amplitude")
        for expected_c in speeds:
            t = 1+r/expected_c
            row = []
            for c in speeds:
                val, ref = read(t, r, c)
                worst = max(worst, abs(val-ref))
                if c == expected_c:
                    assert abs(val) > 1e-3
                else:
                    assert val == ref == 0
                row.append(f"{val:.9g}")
            print(f"  t={t:g}", *row)
        # Off-center times activate odd derivatives and partial support.
        for c in speeds:
            for offset in [-0.87, -0.32, 0.4, 0.91]:
                val, ref = read(1+r/c+offset, r, c)
                worst = max(worst, abs(val-ref))
    print(f"Maximum absolute quadrature difference {worst:.3g}")
    assert worst < 1e-8


def check_mixed():
    # Real scalar shell tests. Sum (+) or difference (-), m=1.
    for c, u, pz, qz, sign, plus in [
        (sp.Integer(2), sp.sqrt(2), 1, 1, 1, 1),
        (sp.Rational(1, 2), sp.sqrt(5)/2, 2, 0, -1, sp.Rational(5, 8)),
    ]:
        p, q = sp.Matrix([u, 0, pz]), sp.Matrix([-sign*u, 0, qz])
        ep, eq = [sp.sqrt(1+r.dot(r)) for r in (p, q)]
        assert p + sign*q == sp.Matrix([0, 0, 2])
        assert ep + sign*eq == 2*c
        assert -sign*p[0]*q[0]/2 == plus

    # Cubic coefficient at (-2d e_z, p, q). Free KG momenta initially
    # independent. Pick these values *before* imposing KG shell conditions.
    a, m, c, d, alpha = sp.symbols("a m c d alpha", nonzero=True)
    u, beta = sp.symbols("u beta")
    I = sp.I
    X = sp.Matrix([1, 2*I*c*d/a])  # outgoing tensor (h, pi)
    Y = sp.Matrix([1, -I*c*d])     # both scalar legs (phi, P)
    A = sp.Matrix([[0, a], [-4*c**2*d**2/a, 0]])
    B = sp.Matrix([[0, 1], [-m**2-d**2-u**2, 0]])
    D = m**2 + u**2 + (1-c**2)*d**2
    ker = sp.symbols("K:8")

    def cubic(x, y, z):
        return sum(ker[4*i+2*j+k]*x[i]*y[j]*z[k]
                   for i in range(2) for j in range(2) for k in range(2))

    def vertex(x, y, z):
        return -2*alpha*u**2*x[0]*y[0]*z[0]/a

    def derivative(f, dx, dy):
        return f(dx, Y, Y) + f(X, dy, Y) + f(X, Y, dy)

    def remainder(expr):
        return sp.rem(sp.expand(expr), D, u, domain='EX').expand()

    # This cancellation is coefficientwise, even for u-dependent kernels.
    assert remainder(derivative(cubic, A*X, B*Y)) == 0
    V = -2*alpha*((c**2-1)*d**2-m**2)/a
    q = derivative(vertex, beta*A*X, alpha*B*Y)
    j = derivative(vertex, 2*I*d*c**2*beta*X, -I*d*alpha*Y)
    assert remainder(q - 2*I*c*d*(beta-alpha)*V) == 0
    assert remainder(j - 2*I*d*(c**2*beta-alpha)*V) == 0
    print("Exact massive scalar channels and cubic charge remainders passed")


if __name__ == "__main__":
    check_symbols()
    check_axis()
    check_pulse()
    check_mixed()
