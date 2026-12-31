"""T62. Coherent boundary of an oscillator graph with operator loads."""
import numpy as np
from scipy.sparse import diags, eye, kron, csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize_scalar

Z = np.diag([1., 0.])
X = np.ones((2,2))/2
L = np.array([[2., -1.],[-1., 2.]])
rim = L.sum(axis=1)


def two(u, p, loads, report=True):
    # Fock basis for displaced oscillators a_i=c_i-u, stiffness one.
    a = diags(np.sqrt(np.arange(1,p+1)),1,shape=(p+1,p+1))
    one = eye(p+1)
    modes = [kron(kron(A,B),eye(2),format="csr") for A,B in [(a,one),(one,a)]]
    I = eye(modes[0].shape[0])
    H = sum(L[i,j]*(x.T@y) for i,x in enumerate(modes) for j,y in enumerate(modes))
    total_source = csr_matrix(H.shape)
    for h,x in zip(loads,modes):
        B = kron(eye((p+1)**2),csr_matrix(h),format="csr")
        H += (x.T+u*I)@B@(x+u*I)
        total_source += B@(x+u*I)
    (E, E1), states = eigsh(H,k=2,which="SA",tol=1e-13,
                             v0=np.random.default_rng(62).standard_normal(H.shape[0]))
    v = states[:,0]
    assert np.linalg.norm(H@v-E*v) < 1e-10
    w = np.column_stack([x@v for x in modes])
    A = H-E*I
    z = A@w
    flux = -u*(v@w)@rim
    charge = u*(v@(total_source@v))
    defect = flux-E
    m0 = np.sum(w*w)-np.sum((v@w)**2)
    m1, m2, m3 = np.sum(w*z), np.sum(z*z), np.sum(z*(A@z))
    if report:
        print('u p E uFlux defect M1 M2²/M3',u,p,E,flux,defect,m1,
              m2*m2/m3 if m3 > 1e-16 else 0.)
    assert abs(m1-defect)<2e-9 and abs(charge-flux)<2e-9
    assert m1+1e-11 >= (E1-E)*m0 and m1*m3+1e-11 >= m2*m2
    return E, flux, defect


def classical():
    # A negative relative sign minimizes the X expectation at fixed Z.
    def energy(t):
        v = np.array([np.cos(t), -np.sin(t)])
        B = np.diag([v@h@v for h in [Z,X]])
        return rim@(1-np.linalg.solve(L+B,rim))
    y = np.linspace(0,np.pi/2,1025)
    k = np.argmin([energy(t) for t in y])
    return minimize_scalar(energy, bounds=(y[k-1],y[k+1]),method="bounded").fun


def bulk():
    k, G, eta, delta, high = 40., .253, .013, .03, 100.
    assert k*eta>2*G
    e, gap = 1-1/np.sqrt(2), np.sqrt(2)
    c = e/2
    t = lambda x: np.sqrt((x+eta*e)/((1-eta)*gap))
    beta = np.sqrt(G*e/k)
    m = np.sqrt(c*(1-c))*np.sqrt(1-t(0)**2)*np.sqrt(1-t(delta)**2)
    high_loss = (1-c)*np.sqrt((e+2*(1+beta)**2)/high)
    remain = m-(1-c)*t(0)-high_loss-beta
    floor = delta*remain**2/(high+12*k)**2
    print('window amplitude, conservative floor',remain,floor)
    assert remain>.12 and floor>1.e-9


def ports(p):
    """Four-site path. Use symmetric and antisymmetric endpoint coordinates."""
    from itertools import combinations
    from scipy.linalg import expm

    # Enumerate all occupations through total displaced number p.
    tuples = [tuple(np.diff((-1,)+x)-1) for x in combinations(range(p+4),4)]
    index = {t:k for k,t in enumerate(tuples)}
    n = len(tuples)
    def lower(i):
        rows, cols, vals = [], [], []
        for j,t in enumerate(tuples):
            if t[i]:
                rows.append(index[t[:i]+(t[i]-1,)+t[i+1:]])
                cols.append(j)
                vals.append(np.sqrt(t[i]))
        return kron(csr_matrix((vals,(rows,cols)),shape=(n,n)),eye(2),format='csr')
    avg, diff, l, r = [lower(i) for i in range(4)]
    sites = [(avg+diff)/np.sqrt(2), l, r, (avg-diff)/np.sqrt(2)]
    edges = [sites[0], sites[-1]]+[x-y for x,y in zip(sites,sites[1:])]
    H = sum(x.T@x for x in edges)
    for x,h in [(l,Z),(r,X)]:
        c = eye(2*n)+x
        H += c.T@kron(eye(n),csr_matrix(h))@c
    (E,), states = eigsh(H,k=1,which='SA',tol=1.e-13,
                          v0=np.random.default_rng(62).standard_normal(2*n))
    v = states[:,0]
    assert np.linalg.norm(H@v-E*v)<1.e-10
    flux = -np.sqrt(2)*v@(avg@v)
    scalar = E/(1-1.2*E)
    L4 = 2*np.eye(4)-np.eye(4,k=1)-np.eye(4,k=-1)
    B = np.diag([0.,scalar,0.,0.])
    a = np.linalg.solve(L4+B,-B@np.ones(4))
    assert abs(a@L4@a+scalar*(1+a[1])**2-E)<1.e-12
    assert abs(a[0]+a[-1]+E)<1.e-12
    # Exact reduced matrix in the average mode for the truncated vector.
    coeff = np.zeros((p+1,n,2))
    for i,t in enumerate(tuples):
        coeff[t[0],index[(0,)+t[1:]]] = v[2*i:2*i+2]
    rows = coeff.reshape(p+1,-1)
    rho = rows@rows.T
    alpha = np.sqrt(2)
    t = .4/alpha
    def sine(q):
        c = np.diag(np.sqrt(np.arange(1,q)),1)+alpha*np.eye(q)
        A = expm(1j*t*(c.T@c-2*np.eye(q)))
        return np.sum(rho*A[:p+1,:p+1].imag)
    prob = .5*(1+sine(64))
    assert abs(sine(40)-sine(64)) < 1.e-11
    prob0 = .5*(1+np.exp((alpha-E/alpha)**2*np.expm1(1j*t)-2j*t).imag)
    print('ports p E h flux bit scalar_bit gap',p,E,scalar,flux,prob,prob0,prob0-prob)
    assert .00187 < prob0-prob < .00188 and flux>E
    return E,flux,prob,prob0


if __name__ == '__main__':
    e = classical()
    print('coherent variational minimum',e)
    for u in [.5,1.,2.,4.]:
        v = two(u,18,[Z,X])
        E,F,D = two(u,24,[Z,X])
        np.testing.assert_allclose(v,[E,F,D],atol=5e-9,rtol=0)
        assert D>0 and E/u**2 <= e+1e-10
        eps = 1.e-4
        diff = (two(u+eps,24,[Z,X],False)[0]-two(u-eps,24,[Z,X],False)[0])/(2*eps)
        assert abs(F-u*diff/2)<1e-8
    assert abs(two(1.,20,[Z,.7*(np.eye(2)-Z)])[2])<1e-10
    bulk()
    np.testing.assert_allclose(ports(12),ports(16),atol=5e-8,rtol=0)
    ratios = [two(1.,12,[t*Z,t*X],False)[2]/t**3
              for t in [.1,.05,.025,.0125,.00625,.003125]]
    print('D/t^3 and cubic prediction',ratios,np.sqrt(2)/36)
    assert abs(2*ratios[-1]-ratios[-2]-np.sqrt(2)/36)<1.e-5
