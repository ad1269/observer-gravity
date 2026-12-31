"""T33. Finite slot clock, overlap currents and a translation-invariant test.

Exact matrix definitions, double precision comparisons. Open edges are
internal only. The three-site ring is a separate test with a mobile origin.
Run via python check.py mobile_clock. Units hbar = 1.
"""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm

X = np.array([[0., 1.], [1., 0.]])
Y = 1j * X @ np.diag([1., -1.])
Z = np.diag([1., -1.])
TOL = 4.e-11


def eye(n):
    return sp.eye(n, format="csr")


def tensor(*ops):
    out = sp.csr_matrix([[1.]])
    for op in ops:
        out = sp.kron(out, op, format="csr")
    return out


def bracket(A, B):
    return 1j * (A @ B - B @ A)


def check(A, B):
    diff = A - B
    if sp.issparse(diff):
        diff = diff.data
    err = np.max(np.abs(diff), initial=0.)
    assert err < TOL, err


def avg(f):
    return (f[1:] + f[:-1])/2


def dx(f, a):
    zero = np.pad(f, 1)
    return (zero[2:] - zero[:-2])/(2*a)


class Chain:
    """Spin, cell, then reference in Z basis. Rate splits fixed before tests."""
    def __init__(self, J, n, a, gap, mu, ring=False, power=1):
        self.J, self.n, self.a, self.gap, self.mu = J, n, a, gap, mu
        self.b = n/(2*a)
        self.E = J if ring else J-1
        self.i = np.arange(self.E)
        self.j = (self.i+1) % J
        R = 2**self.E
        self.R = R
        self.I = eye(2*J*R)
        self.one = np.ones(J)
        self.ops = [[tensor(eye(2**e), op, eye(2**(self.E-e-1)))
                     for e in self.i] for op in (X, Y, Z)]
        left = np.zeros((J, J))
        left[self.i, self.j] = 1
        self.S = (left-left.T)/(2j*a)
        counts = [n*eye(R) for _ in range(J)]
        for i, j, x in zip(self.i, self.j, self.ops[0]):
            counts[i] = counts[i] - x
            counts[j] = counts[j] + x
        check(sum(counts), J*n*eye(R))
        self.counts = counts
        bright = []
        for N in counts:
            vals, basis = np.linalg.eigh(N.toarray()/n)
            bright.append((basis * vals**(-power/2)) @ basis.T)
        C = sp.block_diag(bright, format="csr")
        self.Hm = tensor(Z, eye(J*R)) + tensor(X, C @ tensor(self.S, eye(R)) @ C)
        self.P = tensor(eye(2*J), eye(R)[:, :1])  # ready isometry
        self.H = self.Q(self.one)

    def link(self, channel, v):
        return tensor(eye(2*self.J), sum(w*op for w, op in zip(v, self.ops[channel])))

    def ref(self, f):
        weights = (f[self.i]+f[self.j])/2
        return (self.mu*tensor(eye(2*self.J), sum(t*N for t, N in zip(f, self.counts)))
                + self.gap/2*(sum(weights)*self.I-self.link(2, weights)))

    def Q(self, f):
        F = tensor(eye(2), np.diag(f), eye(self.R))
        return self.ref(f) + (F @ self.Hm + self.Hm @ F)/2

    def D(self, v):
        A = np.zeros((self.J, self.J))
        A[self.i, self.j] = v
        return tensor(eye(2), (A-A.T)/(2j*self.a), eye(self.R)) + self.b*self.link(1, v)

    def state(self, p):
        return self.P @ np.kron([1., 0.], np.exp(1j*p*self.a*np.arange(self.J))/np.sqrt(self.J))


def open_tests():
    J, n, a = 4, 4, .5
    f, g = np.array([0., 1., .5, 0.]), np.array([1., -.25, .75, -.5])
    W = (f[:-1]*g[1:]-g[:-1]*f[1:])/a
    for mu, gap, power in [(4., 2., 1), (4., 1., 1), (0., 2., 1),
                           (4., 0., 1), (4., 2., 0)]:
        h = Chain(J, n, a, gap, mu, power=power)
        speed2 = mu*gap*a/h.b
        loop = bracket(h.Q(f), h.Q(g))
        goal = h.D(W)
        check(bracket(h.ref(f), h.ref(g)), speed2*h.b*h.link(1, W))
        for e in h.i:
            x = h.link(0, np.eye(h.E)[e])
            check(bracket(h.H, x), gap*h.link(1, np.eye(h.E)[e]))
            check(bracket(goal, x) @ h.P, 2*h.b*W[e]*h.P)
            # Spin-up block removes just the spin-odd gap-hopping cross term.
            check((bracket(loop, x) @ h.P)[:J*h.R, :J], 2*h.b*speed2*W[e]*h.P[:J*h.R, :J])
        # Independent two-hop prediction, retaining finite counts and missing ends.
        F, G = avg(f), avg(g)
        A = np.zeros((J, J), complex)
        for j in range(J-2):
            N = [t.toarray()/n for t in h.counts[j:j+3]]
            def invroot(M):
                d, U = np.linalg.eigh(M)
                return (U / np.sqrt(d)) @ U.T
            contact = (invroot(N[0]) @ np.linalg.inv(N[1]) @ invroot(N[2]))[0, 0] if power else 1.
            A[j, j+2] = -1j*(F[j]*G[j+1]-G[j]*F[j+1])*contact/(4*a*a)
        check(h.P.T @ loop @ h.P, tensor(eye(2), A+A.conj().T))
        p, q = h.state(1.), h.state(-1.)
        mix = p+1j*q
        probes = np.stack((p, q, mix/np.linalg.norm(mix)), axis=1)
        patches = [tensor(eye(2), np.diag(d), eye(h.R)) for d in
                   ([1, 1, 0, 0], [0, 1, 1, 0])]
        def signals(L):
            return np.array([np.diag(probes.conj().T @ (bracket(L, P) @ probes)).real
                             for P in patches])
        observed, target = signals(loop), signals(goal)
        for op in [goal, loop]:
            assert abs(np.vdot(p, op @ p)) > .001
            check(np.vdot(p, op @ p), -np.vdot(q, op @ q))
        check(observed[:, 0], observed[:, 1])
        check(target[:, 0], target[:, 1])
        assert np.all(np.abs(observed-target) > .001)
        # Three independent operations modulo scalars, witnessed on real records.
        rows = []
        for record in [tensor(Y, eye(J*h.R)), *patches, h.link(0, W), h.link(1, W)]:
            rows.append([np.vdot(p, bracket(op, record) @ p).real
                         for op in (h.H, goal, loop)])
        if speed2 == power == 1:
            assert np.linalg.matrix_rank(rows, tol=1e-8) == 3
            print("loop and shift, columns +p,-p,coherent")
            print(observed, target, sep="\n")
            print("response singular values", np.linalg.svd(rows, compute_uv=False))
        print("open", mu, gap, power, "gain", speed2, "worst patch error",
              np.max(np.abs(observed-target)))


def mixed_tests():
    # Includes a profile reaching both ends, with explicit boundary current.
    for J, n, a in [(4, 4, .5), (7, 3, .75)]:
        for gap in [.125, 2., 16.]:
            h = Chain(J, n, a, gap, n/(2*a*a*gap))
            p = h.state(.7)
            for f in (np.linspace(-.5, 1., J), np.r_[0., np.linspace(.1, 1., J-2), 0.]):
                s, v = dx(f, a), avg(f)
                E = bracket(h.D(h.one[:-1]), h.Q(f)) - h.Q(s)
                r = h.b*gap*v-h.mu*np.diff(s)
                # Reference constant and the entire spin-up one-flip projection.
                residue = bracket(h.b*h.link(1, h.one[:-1]), h.ref(f))-h.ref(s)
                end = h.mu*n*(f[-1]-f[0])/(2*a)
                check(residue @ h.P, (end*h.I+h.link(0, r)) @ h.P)
                out = (E @ p).reshape(2, J, h.R)
                check(out[0, :, 1:], (h.link(0, r) @ p).reshape(2, J, h.R)[0, :, 1:])
                O = h.link(1, v)/np.linalg.norm(v, 1)
                check(bracket(h.D(h.one[:-1]), O), O*0)
                signal = np.vdot(p, bracket(E, O) @ p)
                check(signal, -2*(r@v)/np.linalg.norm(v, 1))
                if f[0] == f[-1] == 0:
                    dv = np.diff(np.pad(v, 1))/a
                    check(r@v, h.b*gap*(v@v)+h.mu*a*(dv@dv))
                    assert np.linalg.norm(r) >= 2*h.b*np.linalg.norm(dv)-TOL
                    assert -signal.real >= 4*h.b*np.linalg.norm(v)*np.linalg.norm(dv)/np.linalg.norm(v, 1)-TOL
                    print("mixed", J, gap, "flip norm", np.linalg.norm(r), "signal", signal.real)


def end_tests():
    h = Chain(3, 4, .5, 2., 4.)
    # Equal end values do not justify dropping the exterior averages.
    f = np.array([2., -1., 2.])
    check(2*h.b*avg(f)-h.mu*np.diff(dx(f,h.a)), 0.)
    E = bracket(h.D(h.one[:-1]), h.Q(f))-h.Q(dx(f, h.a))
    check((E @ h.state(.7)).reshape(2, h.J, h.R)[0, :, 1:], 0.)
    # Compact antisymmetric mode on three links saturates the bound.
    f = np.array([0., 1., -1., 0.])
    a, b = .5, 4.
    mu, gap = b/np.sqrt(2), np.sqrt(2)/a
    r = b*gap*avg(f)-mu*np.diff(dx(f, a))
    check(np.linalg.norm(r), 2*b*np.linalg.norm(np.diff(np.pad(avg(f), 1))/a))


def ring_tests():
    # A mobile marker with hopping tau. The quotient is constructed explicitly.
    # Compare a signed-gap control on 3 versus 4 sites.
    for J in (3, 4):
        step = sp.csr_matrix(np.roll(np.eye(J), 1, axis=0))
        bits = np.arange(2**J)
        rotate = bits//2 + (bits % 2)*(2**(J-1))
        U = tensor(eye(2), step, eye(2**J)[np.argsort(rotate)])
        powers = [U**i for i in range(J)]
        W = sp.vstack(powers, format="csr")/np.sqrt(J)
        common = tensor(step, U)
        check(common @ W, W)
        check(W.T @ W, eye(U.shape[0]))
        check(W @ W.T, sum(common**i for i in range(J))/J)

        def relative(O):
            out = sp.block_diag([V @ O @ V.T for V in powers], format="csr")
            check(common @ out, out @ common)
            check(out @ W, W @ O)
            return out

        for gap, tau in [(0., 0.), (0., 1/3), (1., 0.), (1., 1/3), (-1., 1/3)]:
            h = Chain(J, n=3, a=1., gap=gap, mu=1.5, ring=True)
            v = np.r_[1., -1., np.zeros(J-2)]
            origin = tau*(2*eye(J)-step-step.T)
            full = tensor(eye(J), h.H) + tensor(origin, h.I)
            H = h.H + tau*(2*h.I-U-U.T)
            check(full @ W, W @ H)
            D = h.D(v)
            count = tensor(eye(2*J), h.counts[1]/h.n)
            check(count, h.I+h.link(0, v)/h.n)
            B = bracket(D, H)
            slope = bracket(H, count)
            # Full measurement ignores global translations throughout.
            nested = bracket(bracket(relative(D), full), bracket(full, relative(count)))
            check(nested @ W, W @ bracket(B, slope))
            p = h.state(0.)
            mv = gap*v + tau*(2*v-np.roll(v, 1)-np.roll(v, -1))
            check(slope @ p, h.link(1, mv) @ p/h.n)
            flip = (B @ p + 1j*h.b*h.link(1, mv) @ p).reshape(2,J,h.R)
            check(flip[0, :, 1:], 0.)
            check(np.vdot(p, bracket(D, count) @ p), 4*h.b/h.n)
            check(np.vdot(p, bracket(B, count) @ p), 0.)
            source_only = bracket(h.D(v), h.H)
            check(np.vdot(p, bracket(source_only, slope) @ p), -4*h.b*gap*(gap+3*tau)/h.n)
            signal = np.vdot(W @ p, nested @ (W @ p))
            check(signal, -2*h.b*(mv@mv)/h.n)
            check(signal, -4*h.b*((gap+3*tau)**2+(tau**2 if J >= 4 else 0))/h.n)
            if J >= 4:
                # A localized record, two moving states and their coherent sum.
                psi = h.state(np.pi/2)+(.4+.3j)*h.state(np.pi)
                for z in (np.eye(J)[0], h.state(np.pi/2).reshape(2, J, h.R)[0, :, 0],
                          h.state(np.pi).reshape(2, J, h.R)[0, :, 0],
                          psi.reshape(2, J, h.R)[0, :, 0]):
                    z = z/np.linalg.norm(z)
                    q = h.P @ np.kron([1., 0.], z)
                    weights = np.abs(np.fft.fft(z, norm="ortho"))**2
                    t = np.cos(2*np.pi*np.arange(J)/J)
                    predicted = -4*h.b/h.n*weights @ ((gap+3*tau*t)**2+tau**2*(2-t**2))
                    actual = np.vdot(q, bracket(B, slope) @ q)
                    check(actual, predicted)
                    check(actual, -2*h.b*h.n*np.linalg.norm(slope @ q)**2)
                    assert actual.real <= -4*h.b*tau**2/h.n+TOL
            print("ring", J, "gap and recoil", gap, tau, "count slope", signal.real)
            # Check sign/order by actual pulse sequences with a free drift.
            if J == 4 and tau and gap == 1:
                q = h.state(np.pi/2)
                rows = np.array([[np.vdot(q, bracket(A, O) @ q) for A in (H, D, B)]
                                 for O in (tensor(Y, eye(J*h.R)), count, slope)])
                sv = np.linalg.svd(rows, compute_uv=False)
                assert sv[-1] > 1.99
                print("relative response singular values", sv)
                q = h.P @ np.kron([1., 0.], np.array([1., 1j, 0., 0.])/np.sqrt(2))
                same = tensor(eye(2), np.diag([1., 0., 0., 0.]), eye(h.R))
                rows = np.array([[np.vdot(q, bracket(A, O) @ q) for A in (H, D, B)]
                                 for O in (same, count, slope)])
                check(rows, np.diag([-tau, 4*h.b/h.n, -4*h.b*(gap**2+6*tau**2)/h.n]))
                print("coincidence, count, slope", rows.real.diagonal())
                H0 = (H - J*h.n*h.mu*h.I).toarray()
                def measure(eps):
                    A, F = [expm(-1j*eps*G) for G in (D.toarray(), H0)]
                    loop = F.conj().T @ A.conj().T @ F @ A
                    # loop = 1 - i eps^2 B + O(eps^3).
                    def rate(q):
                        def read(r):
                            return np.vdot(r, count @ r).real
                        return (read(F @ q)-read(F.conj().T @ q))/(2*eps)
                    return (rate(loop @ p)-rate(p))/eps**2
                errors = [abs(measure(eps)-signal.real) for eps in (.02, .01, .005)]
                print("pulse errors", errors)
                assert errors[-1] < errors[1] < errors[0] and errors[-1] < .1


if __name__ == "__main__":
    open_tests()
    mixed_tests()
    end_tests()
    ring_tests()
