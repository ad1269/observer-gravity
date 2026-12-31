"""Classical material rods, two scalar fields. Exact local SymPy checks.

No boundaries in integrated identities (compact smearings or periodic data).
The Taylor calculation tests coefficients, not convergence or quantization.
Run python check.py material_reference from the repository root.
"""
import sympy as s

C, p = s.symbols("C p", real=True)
P = s.symbols("P1:3")  # scalar momenta
R = s.symbols("R1:3")  # scalar gradients in x
phi = s.symbols("phi1:3")
k = s.Symbol("k")
w, r = s.symbols("w1:3"), s.symbols("r1:3")
c = s.symbols("c1:3", positive=True)
mu = s.Symbol("mu", positive=True)  # M + V(phi) at fixed phi
A = sum(a*b for a, b in zip(w, r))
B = sum(v**2*a*b for a, b, v in zip(w, r, c))
e = sum((a**2+v**2*b**2)/2 for a, b, v in zip(w, r, c))


def jet_brackets():
    # Euler derivatives on a spatial jet. delta_F G = {G,F} in canonical signs.
    f, g, df, dg = s.symbols("f g df dg")
    fields = (C, p, *P, *R)
    args = (*fields, *phi)
    jets = dict(zip(args, (*s.symbols("Cx px P1x P2x R1x R2x"), *R)))
    jets.update({f: df, g: dg})

    def dx(expr):
        return sum(expr.diff(a)*b for a, b in jets.items())

    def bracket(F, G):
        # C = 1 - u_x yields +dx(F_C), R_i = phi_i,x yields -dx(F_Ri).
        def euler(L):
            return (dx(L.diff(C)), *(L.diff(b)-dx(L.diff(t))
                                      for b, t in zip(phi, R)))
        return sum(F.diff(a)*y-G.diff(a)*x
                   for a, x, y in zip((p, *P), euler(F), euler(G)))

    L = s.Function("L")(*args)
    D = p*C-sum(a*b for a, b in zip(P, R))
    current = L.diff(C)*L.diff(p)-sum(L.diff(a)*L.diff(b) for a, b in zip(P, R))
    assert s.expand(bracket(f*L, g*L)-(f*dg-g*df)*current) == 0
    assert s.expand(bracket(f*D, g*D)-(f*dg-g*df)*D) == 0
    # Keep the exact endpoint term and the Euler homogeneity defect separate.
    spatial = sum(a*L.diff(a) for a in (C, *R))
    defect = L-sum(a*L.diff(a) for a in fields)
    assert s.expand(bracket(f*D, g*L)-f*dg*L
                    -dx(f*g*(spatial-L))-df*g*defect) == 0
    # For f(y), y=x-u, the additional Euler derivative is -f_y L.
    # In x units df=C f_y. This term survives even on D=0.
    extra = f*L.diff(p)*(-dg*L/C)-g*L.diff(p)*(-df*L/C)
    assert s.expand(bracket(f*L, g*L)+extra
                    -(f*dg-g*df)*(current-L*L.diff(p)/C)) == 0
    print("Euler brackets DD, DQ, QQ checked, including mixed endpoint term")


def rods():
    # Chain rule for L = C H(k,w,r,phi), k = p/C - sum(w_i r_i).
    # H and its partials are independent symbols at a point.
    raw = (C, p, *P, *R)
    D = p*C-sum(a*b for a, b in zip(P, R))
    coords = s.Matrix([C, D/C**2, *(a/C for a in (*P, *R))])
    H, Hk, *partials = s.symbols("H Hk Hw1 Hw2 Hr1 Hr2")
    Hw, Hr = partials[:2], partials[2:]
    grad = coords.jacobian(raw).T*s.Matrix([H, C*Hk, *(C*t for t in partials)])
    assert s.expand(grad.dot(s.Matrix(raw))-C*H) == 0
    change = {p: C*(k+A), **{a: C*b for a, b in zip((*P, *R), (*w, *r))}}
    LC, Lp, *rest = grad.subs(change)
    current = LC*Lp-sum(a*b for a, b in zip(rest[:2], rest[2:]))
    J = sum(a*b for a, b in zip(Hw, Hr))
    residual = current-(D/C**2).subs(change)
    assert s.expand(residual-((H-k*Hk)*Hk-J-k)) == 0
    assert s.expand(residual.subs(k, 0)-(H*Hk-J)) == 0

    # Inverse rod X(y), y=x-u, Phi_i(y)=phi_i(X(y)).
    # At fixed x: delta u = C delta X, delta phi = delta Phi - r delta u.
    dX, d1, d2 = s.symbols("dX d1 d2")
    one_form = p*C*dX+sum(a*(b-t*C*dX) for a, b, t in zip(P, (d1, d2), r))
    assert s.expand(one_form.subs(change)/C-C*k*dX-w[0]*d1-w[1]*d2) == 0
    # At fixed y the advective term Hk*r cancels that in L_P.
    assert all(s.expand(d+Hk*b-a) == 0 for d, b, a in zip(rest[:2], r, Hw))
    # With fixed x smearings the on-shell current vanishes. With rod smearings
    # the extra -L Lp/C leaves -H Hk = -J, the reduced scalar bracket.
    rod_current = (current-H*Lp).subs(k, 0)
    assert s.expand(rod_current+J) == 0
    # At k=0, H0=mu+e. The scalar principal symbol has speeds +/- c_i.
    lam = s.Symbol("lambda")
    swap = s.Matrix.vstack(s.Matrix.hstack(s.zeros(2), s.eye(2)),
                           s.Matrix.hstack(s.eye(2), s.zeros(2)))
    wave = swap*s.hessian(e, (*w, *r))
    assert s.expand(wave.charpoly(lam).as_expr()-s.prod(lam**2-v**2 for v in c)) == 0
    print("Rod transformation, k=0 current H*Hk, unit-lapse rod speeds +/- c1, +/- c2")


def vacuum():
    t = s.Symbol("t", real=True)
    K = mu*t*s.exp(-t**2/2)
    energy = mu*(1+t**2)*s.exp(-t**2/2)
    assert s.simplify(K.diff(t)-mu*(1-t**2)*s.exp(-t**2/2)) == 0
    assert s.simplify(energy.diff(t)-t*K.diff(t)) == 0
    assert s.simplify((energy-K*t)*t-K) == 0
    assert K.subs(t, 1) == mu*s.exp(-s.Rational(1, 2))
    print("Regular vacuum Hk=t, |t|<1, turning points |k|=mu/sqrt(e)")


def ck_series():
    # Solve (H-k Hk) Hk - H_w.H_r - k = 0 by homogeneous degree.
    # At degree n the only unknown is mu*d_k H[n+1]. H[2](0)=e.
    def product(a, b):
        return sum(a.diff(x)*b.diff(y) for x, y in zip(w, r))

    H = {0: mu, 1: s.S.Zero, 2: e+k**2/(2*mu)}
    for n in range(2, 6):
        lower = sum((H[i]-k*H[i].diff(k))*H[n+1-i].diff(k) for i in range(2, n))
        source = sum(product(H[i], H[n+2-i]) for i in range(2, n+1))
        H[n+1] = s.integrate(s.expand((source-lower)/mu), (k, 0, k))
    assert s.expand(H[3]-k*B/mu) == 0
    alpha = sum(v**2*(a**2+v**2*b**2) for a, b, v in zip(w, r, c))
    assert s.expand(H[4]-k**4/(8*mu**3)-k**2*(alpha-e)/(2*mu**2)) == 0
    h = sum(H.values())
    assert s.expand(h.subs(k, 0)-mu-e) == 0
    assert s.expand(h.subs(dict.fromkeys((*w, *r), 0))-mu-k**2/(2*mu)
                    -k**4/(8*mu**3)-5*k**6/(48*mu**5)) == 0

    # Independently substitute in the full PDE and retain the checked degrees.
    def low(expr, degree):
        poly = s.Poly(expr, k, *w, *r, domain="EX")
        return sum(t*s.prod(a**j for a, j in zip(poly.gens, powers))
                   for powers, t in poly.terms() if sum(powers) <= degree)

    def error(a):
        return (a-k*a.diff(k))*a.diff(k)-product(a, a)-k

    assert low(error(h), 5) == 0
    # No z*w_i*r_i drag: z=k+A, so the cubic in k has unit coefficients.
    no_drag = H[0]+H[2]+k*A/mu
    assert s.expand(low(error(no_drag), 2)-(A-B)) == 0
    assert s.expand(low(h.diff(k).subs(k, -A), 2)-(B-A)/mu) == 0
    # Oppositely directed currents cancel the total momentum but not the flux.
    witness = dict(zip((*w, *r, *c), (1, 1, 1, -1, 1, 2)))
    assert A.subs(witness) == 0 and B.subs(witness) == -3
    print("H through degree 6, PDE through degree 5. No-drag defect A-B,")
    print("opposed unit amplitudes at speeds 1,2 give quadratic defect +3")



def characteristics():
    # t'=1, E'=-t E, I'=E. j is the initial dot product of the two gradients.
    t, E, I, j, G = s.symbols("t E I j G")
    L = G-j*I
    K = t*L-j*E
    kappa = E*K
    h = E*(L+t*K)

    def ds(expr):
        return s.expand(expr.diff(t)-t*E*expr.diff(E)+E*expr.diff(I))

    assert ds(K) == L
    assert s.expand(ds(kappa)-h+2*t*kappa) == 0
    assert s.expand(ds(h)+t*h-2*kappa) == 0
    assert s.expand((h-kappa*t)*t-E**2*j-kappa) == 0
    assert s.simplify(kappa.subs({E: 1, I: 0, t: j/G})) == 0
    assert s.simplify(h.subs({E: 1, I: 0, t: j/G})) == G
    # Linearization at vanishing matter. t0, j and G have zero first variation.
    J = s.diag(*[s.Matrix([[1, -I*v**2], [-I, 1]]) for v in c])
    assert s.expand(J.det()-s.prod(1-v**2*I**2 for v in c)) == 0
    assert J[:2, :2].subs(I, 1/c[0])*s.Matrix([c[0], 1]) == s.zeros(2, 1)
    print("Explicit characteristic flow, matter Jacobian factors 1-c_i^2 I^2")

    from math import erf, exp, pi, sqrt
    from scipy.optimize import brentq
    def integral(x):
        return sqrt(pi/2)*erf(x/sqrt(2))
    turn = brentq(lambda x: 2*integral(x)-1, 0., 1.)
    assert abs(2*integral(turn)-1) < 1.e-11
    print("Threshold", 1/integral(1.), "c=2 turnover t, k/M",
          turn, turn*exp(-turn**2/2))


def copies():
    # Spatial quotient. Two-channel quadratic kinetic and gradient matrices.
    a, b, d, l, m, n = s.symbols("a b d l m n")
    A2, B2 = s.Matrix([[a, b], [b, d]]), s.Matrix([[l, m], [m, n]])
    W, R = s.Matrix(w), s.Matrix(r)
    e2 = (W.dot(A2*W)+R.dot(B2*R))/2
    def grad(expr, variables):
        return s.Matrix([expr.diff(x) for x in variables])
    def flux(expr):
        return grad(expr, w).dot(grad(expr, r))
    assert s.simplify(grad(flux(e2), w)-A2*B2*R) == s.zeros(2, 1)
    def stress(expr):
        return s.simplify(expr-W.dot(grad(expr, w))-R.dot(grad(expr, r)))
    assert s.expand(stress(mu+e2)-mu+e2) == 0
    # A nonlinear field with exactly the same loop as a free spectator.
    loaded = (mu+s.sqrt((1+w[0]**2)*(1+r[0]**2))-1+(w[1]**2+r[1]**2)/2)
    assert s.simplify(flux(loaded)-A) == 0
    data = {r[0]: 0, r[1]: 0, w[1]: 0}
    for x, y, speed2 in [(w[0], r[0], 1/(1+w[0]**2)), (w[1], r[1], 1)]:
        assert s.simplify(loaded.diff(x, y).subs(data)) == 0
        assert s.simplify((loaded.diff(x, 2)*loaded.diff(y, 2)).subs(data)-speed2) == 0
    print("Transverse copy response, mixed stress and loaded scalar speeds checked")


if __name__ == "__main__":
    jet_brackets()
    rods()
    vacuum()
    ck_series()
    characteristics()
    copies()
