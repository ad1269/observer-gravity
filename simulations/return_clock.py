"""T95. Terminal counts and a transported two-level timer, no timed inspection.
Closed comparison uses a different local Hamiltonian on doubled orbitals.
"""
import numpy as np
from math import comb, ceil, log
from relational_faces import EDGES, X


def route(target, weights=None):
    """Two copies of the T91 bond cycle, a single turn at the target."""
    assert 0 <= target < 4
    pairs = [(i+b, (i+1)%4+b) for b in (0, 4) for i in range(4)]
    assert all(set(EDGES[a][:2]) & set(EDGES[b][:2]) for a, b in pairs[:4])
    pairs.append((target, target+4))
    if weights is None:
        weights = np.ones(9)
    assert len(weights) == 9
    return [(a,b,j) for (a,b), j in zip(pairs, weights)]


def laps(edges, n=8):
    I = np.eye(n)
    return sum(j*np.outer(I[a]-I[b], I[a]-I[b]) for a,b,j in edges)


def _freeze_data(H, rho, Pi):
    E, V = np.linalg.eigh(H)
    if rho.ndim == 1:
        a = V.conj().T @ rho
        rho_E = np.outer(a, a.conj())
    else:
        rho_E = V.conj().T @ rho @ V
    C = rho_E * (V.conj().T @ Pi @ V).T
    return 1j*(E[:,None]-E[None,:]), C


def freeze_probability(H, rho, Pi, rate):
    """Poisson inspection, rate in the same units as H. hbar = 1."""
    gaps, C = _freeze_data(H, rho, Pi)
    return float(np.sum(C*(rate/(rate+gaps))).real)


def project(v):
    return np.outer(v, v.conj())


def timed_return(H, stop, rate=1., omega=.35):
    s, f = np.eye(len(H))[[0, stop]]
    gaps, C = _freeze_data(H, s, project(f))
    prob = np.sum(C*rate/(rate+gaps)).real
    mean = np.sum(C*rate/(rate+gaps)**2).real/prob
    z = np.sum(C*rate/(rate+gaps-1j*omega))
    p1 = .5*(prob-z.real)
    assert 0 <= p1 <= prob <= 1
    # Independent tensor model, with the timer inside the energy accounting.
    W = np.kron(H, np.eye(2)) + np.kron(np.eye(len(H)), .5*omega*X)
    ready = np.kron(s,[1.,0.])
    clock_1 = project(np.kron(f,[0.,1.]))
    assert abs(freeze_probability(W, ready, clock_1, rate) - p1) < 1.e-12
    assert abs(ready@W@ready - H[0,0]) < 1.e-12
    assert abs(np.linalg.norm(W@ready)**2 - np.linalg.norm(H@s)**2 - .25*omega**2) < 1.e-12
    return np.array([prob, mean, p1, p1/prob])


def stationary(H, stop, lam=1., eta=1.):
    """Return source, stop and other probabilities from the full dark state."""
    n = len(H)
    s = np.eye(n)[:,0]
    M = H - 1j*lam*np.eye(n)
    A = np.column_stack([eta*s, M])
    Q = np.block([[np.zeros((n+1,n+1)), A.conj().T],[A, np.zeros((n,n))]])
    E, V = np.linalg.eigh(Q)
    v = V[:,n]
    assert abs(E[n]) < 1.e-12 and min(-E[n-1],E[n+1]) >= lam-1.e-12
    p, q = abs(v[0])**2, abs(v[stop+1])**2
    g = np.linalg.solve(M, s)
    assert abs(p - 1/(1+eta**2*np.vdot(g,g).real)) < 1.e-12
    assert abs(q/p - eta**2*abs(g[stop])**2) < 1.e-12
    return np.array([p,q,1-p-q])


def q92(u, v):
    x,y = np.array([[1,-2**-.5,0],[0,-2**-.5,1]])
    return u*project(x)+v*project(y)


def rate_check():
    print('u v, P_stop mean_time p(stop,1) p(1|stop), dark P_source P_stop P_other')
    u = 1.
    for v in (.5,1.,1.5):
        H = q92(u,v)
        assert np.linalg.norm(H@np.sqrt([1.,2.,1.])) < 1.e-12
        assert abs(H[0,0]-1)<1.e-12
        counts = stationary(H,2)
        print(u,v,timed_return(H,2),counts)
        for lam in (.3, 1., 2.):
            p,q,_ = stationary(H,2,lam)
            # q/p=|G20|^2 with eta=1. Invert the polynomial in x=1/v.
            a = lam**4+2.25*u*u*lam**2
            b = .5*u*lam**2
            c = 2.25*lam**2+4*u*u - u*u*p/(4*lam**2*q)
            recovered = 2*a/(-b+np.sqrt(b*b-4*a*c))
            assert abs(recovered-v) < 1.e-10
    print('trace-matched 4-slot control')
    for rates in ([1,1,1],[1,.5,1.5],[1,1.5,.5]):
        H = laps([(i,i+1,j) for i,j in enumerate(rates)],4)
        assert H[0,0]==1 and H.trace()==6 and np.max(abs(H.sum(axis=1)))<1.e-12
        print(rates,timed_return(H,3), stationary(H,3))


# Fixed-point certificate. Complex vectors are represented as two arrays of
# Python integers. Floats only propose candidates for exact residual checks.
UNIT = 10**15
SCALE = UNIT**2
CENTER = [1687072462351315,433513266906800,1872883424414568]
BINV = np.array([[-1170,314,1375],[2063,-1094,-2045],[-2355,1090,2474]],dtype=object)


def matched_weights(target, x):
    a, d, e = x
    if target == 1:
        y = [a, UNIT//2, a, UNIT//2, 4*UNIT-2*a]
    else:
        y = [d, e, e, d, 5*UNIT-2*(d+e)]
    return [UNIT,y[0],y[1],UNIT,UNIT,y[2],y[3],UNIT,y[4]]


def commutator(target,x):
    H = np.zeros((8,8), dtype=object)
    for i,j,w in route(target,matched_weights(target,x)):
        H[i,i] += w
        H[j,j] += w
        H[i,j] -= w
        H[j,i] -= w
    assert np.trace(H)==18*UNIT
    I = np.identity(8,int).astype(object)
    return np.kron(H,I)-np.kron(I,H)


def approx_solve(K,b):
    # Solve (I+iK/UNIT)z=e_b to l2 error < 10^-22.
    M = np.eye(len(K))+1j*np.array(K,float)/UNIT
    r = np.zeros(len(K),dtype=object)
    t = r.copy()
    r[b] = UNIT*SCALE
    x, y = np.zeros_like(r), np.zeros_like(r)
    for _ in range(2):
        delta = np.linalg.solve(M,(np.array(r,float)+1j*np.array(t,float))/UNIT)
        a,b1 = [np.array([round(q) for q in z],dtype=object)
                for z in [delta.real,delta.imag]]
        x += a
        y += b1
        r -= UNIT*a-K@b1
        t -= UNIT*b1+K@a
    assert (sum(abs(r))+sum(abs(t)))*10**22 < UNIT*SCALE
    return x,y


def inf_norm(A):
    return max(sum(abs(row)) for row in A)


def clock_density(H, marks):
    """Unnormalized terminal density from a finite multi-gap clock at rate one."""
    n, m = len(H), len(marks)
    energies = .35*np.array(marks)
    assert len(set(x-y for x in marks for y in marks if x>y))==comb(m,2)
    gaps = energies[None,:]-energies[:,None]
    G = np.kron(H,np.eye(m))+np.kron(np.eye(n),np.diag(energies))
    psi = np.kron(np.eye(n)[0],np.ones(m)/np.sqrt(m))
    E,V = np.linalg.eigh(G)
    # Project the full inspected state onto the terminal slot.
    B = V[4*m:5*m,:]*(V.T@psi)
    D = B@(1/(1+1j*(E[:,None]-E[None,:])))@B.T
    dm, c = _freeze_data(H, np.eye(n)[0], project(np.eye(n)[4]))
    inferred = np.array([[np.sum(c/(1-1j*gap+dm)) for gap in row] for row in gaps])
    assert np.max(abs(m*D-inferred)) < 1.e-12
    assert abs(D.trace()-timed_return(H,4)[0])<1.e-12
    return D


def certificate():
    F = np.zeros((3,1),dtype=object)
    D = np.zeros((3,3),dtype=object)
    for k,sign in [(1,1),(2,-1)]:
        K = commutator(k,CENTER)
        slopes = []
        for i in range(3):
            v = CENTER.copy()
            v[i] += 1
            slopes.append(commutator(k,v)-K)
        for shift in (0, 35*UNIT//100):
            L = K-shift*np.identity(64,int).astype(object)
            a,b = approx_solve(L,0)
            c,d = approx_solve(L,36)  # 8*4+4
            j = int(shift!=0)
            F[j,0] += sign*a[36]
            if j:
                F[2,0] += sign*b[36]
            for i, V in enumerate(slopes):
                D[j,i] += sign*(c@(V@b)+d@(V@a))
                if j:
                    D[2,i] -= sign*(c@(V@a)-d@(V@b))
    rem = SCALE**2*np.identity(3,int).astype(object)-BINV@D
    print('preconditioned residual, derivative defect',
          float(inf_norm(BINV@F)/SCALE), float(inf_norm(rem)/SCALE**2))
    assert inf_norm(BINV) < 6000
    assert inf_norm(BINV@F)*10**11 < SCALE
    assert inf_norm(rem)*4 < SCALE**2
    # Derivative curvature bound at radius 1e-10, allowing residual slack.
    assert 9*512*6000*100 < 10**10
    models = []
    for k in (1,2):
        w = np.array(matched_weights(k,CENTER),float)/UNIT
        H = laps(route(k,w))
        models.append(H)
        print('matched', k,w)
        for rate in (1.,2.):
            print(rate,timed_return(H,4,rate))


    for marks in ([0,1],[0,1,4,9,15,22,32,34]):
        delta = clock_density(models[0],marks)-clock_density(models[1],marks)
        print('levels, max difference, half trace norm',len(marks),
              abs(delta).max(),np.linalg.norm(delta,ord='nuc')/2)
        if len(marks)==2:
            assert abs(delta).max() < 1.e-12
        else:
            assert abs(delta).max() > 1.e-5


def challenge(H, k):
    # Unknown tag is applied at the local turn. Both rails retain the
    # same generator of movement, including arbitrary backtracking.
    I = np.eye(2)
    turn = np.zeros_like(H)
    turn[k,k+4] = turn[k+4,k] = H[k,k+4]
    E = np.eye(16)
    for m in [0,1]:
        Hm = np.kron(H-turn,I)+np.kron(turn, X if m else I)
        p = freeze_probability(Hm,E[0],project(E[8+m]),1.)
        w = freeze_probability(Hm,E[0],project(E[9-m]),1.)
        assert abs(p-timed_return(H,4)[0]) < 1.e-12 and abs(w)<1.e-12


def geometry():
    print('target, P_stop mean_time p(stop,1) p(1|stop), dark P_source P_stop P_other')
    for k in range(4):
        H = laps(route(k))
        print(k,timed_return(H,4),stationary(H,4))
        challenge(H,k)
        # Verify the shortest coefficients and the reciprocal-power limit
        # for the stationary probe, using a linear solve rather than counts.
        r = 2*min(k,4-k)+1
        a = -4 if k==2 else -1
        assert np.linalg.matrix_power(H,r)[4,0]==a
        assert all(np.linalg.matrix_power(H,n)[4,0]==0 for n in range(r))
        lam = 1000.
        g = np.linalg.solve(H-1j*lam*np.eye(8),np.eye(8)[:,0])[4]
        assert abs(abs(g)*lam**(r+1)-abs(a))<.001
        weights = [1.]*8+[0.]
        assert abs(freeze_probability(laps(route(k,weights)),
                    np.eye(8)[0], project(np.eye(8)[4]),1.)) < 1.e-12
    # Loaded near turn, weaker exchange and a branching empty side pocket.
    H = laps(route(1))
    load = H.copy()
    load[1,1] += 2
    slow = laps(route(1,[1.]*8+[.25]))
    branch = laps(route(1)+[(1,8,1.)],n=9)
    for name,h in [('bias',load),('weak turn',slow),('branch',branch)]:
        assert np.linalg.matrix_power(h,3)[4,0] != 0
        print(name,timed_return(h,4))
    assert timed_return(slow,4)[1]>timed_return(laps(route(2)),4)[1]
    # True two-rail branched tree, split at one site with two leaves.
    tree = [(0,1,1.),(1,2,1.),(1,3,1.)]
    T = laps(tree+[(a+4,b+4,j) for a,b,j in tree]+[(2,6,1.)])
    assert np.linalg.matrix_power(T,5)[4,0]==-1
    print('tree',timed_return(T,4))
    # Negative sign on one physical exchange hides the opposite turn.
    frustrated = laps(route(2))
    frustrated[0,1] = frustrated[1,0] = 1
    assert all(np.linalg.matrix_power(frustrated,r)[4,0]==0 for r in range(8))
    # Unobserved internal basis permutation is a symmetry for two isoenergetic
    # channels with the same vertex and clock. Try a coherent input as well.
    J = np.kron(H,np.eye(2))
    s = np.kron(np.eye(8)[0], np.sqrt([.3,.7]))
    flag = np.kron(project(np.eye(8)[4]),np.eye(2))
    V = np.kron(np.eye(8),X)
    assert abs(freeze_probability(J,s,flag,1.)-
               freeze_probability(J,V@s,flag,1.)) < 1.e-12
    # Independent direct Poisson asymptotics for positive hops.
    import mpmath as mp
    with mp.workdps(90):
        for k,r,c in [(1,3,1),(2,5,4)]:
            E,V = mp.eigsy(mp.matrix(laps(route(k)).tolist()))
            amp = [V[4,j]*V[0,j] for j in range(8)]
            lam = mp.mpf(10**5)
            P = sum(amp[i]*amp[j]/(1+((E[i]-E[j])/lam)**2)
                    for i in range(8) for j in range(8))
            want = comb(2*r,r)*c**2
            assert abs(P*lam**(2*r)/want - 1) < mp.mpf('1e-7')
            print('leading', k, want, float(P*lam**(2*r)))
    delta = timed_return(laps(route(2)),4)[0]-timed_return(H,4)[0]
    print('two-known-settings sample bound',ceil(2*log(40)/delta**2))


if __name__=='__main__':
    np.set_printoptions(precision=9)
    rate_check()
    geometry()
    certificate()
