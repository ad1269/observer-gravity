"""Reproduce the checks for 'What does it cost to be the observer?'
Requires Python 3.10+, NumPy, SciPy and SymPy. Run with assertions enabled.
No network access. All numerical examples are illustrative and dimensionless.
"""
from math import pi, log, sqrt
from fractions import Fraction
from itertools import product
import numpy as np
import sympy as s
from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def geometry():
    # Geometrized units. x^2=1-2m/r. Pressure variable b=4*pi*r^2 p_r.
    r, x, m1, b, N = s.symbols("r x m1 b N",positive=True)
    x1=((1-x*x)/2-m1)/(r*x)
    N1=N*((1-x*x)/2+b)/(r*x*x)
    deriv=N1*r*(1-x)+N*(1-x-r*x1)
    residual=N/x**2*((1-x)**2/2+b*(1-x))
    assert s.simplify(deriv-N*m1/x-residual)==0
    # Smooth interior Schwarzschild stars of R=1. Use the analytic lapse
    # and pressure independently of the two radial equations.
    for compact in [.02,.25,.5,.75,.85]:
        z=sqrt(1-compact)
        f=lambda u:sqrt(1-compact*u*u)
        lapse=lambda u:(3*z-f(u))/2
        p_r=lambda u:(1.5*compact)*(f(u)-z)/(3*z-f(u))/(4*pi)
        energy=quad(lambda u:lapse(u)*1.5*compact*u*u/f(u),0,1,epsabs=1e-13)[0]
        deficit=quad(lambda u:lapse(u)/f(u)**2*((1-f(u))**2/2+
                     4*pi*u*u*p_r(u)*(1-f(u))),0,1,epsabs=1e-13)[0]
        assert 0 <= energy <= z*(1-z)+1e-13 <= .250000000001
        assert abs(energy+deficit-z*(1-z))<2e-13
        print(f"star 2M/R={compact:.2f}  integral={energy:.9f}  deficit={deficit:.9f}")
    # Thin shell family. E proper in units R c^4/G. Tension counterexample.
    for z in np.linspace(.2,1,801):
        e=1-z
        assert abs(e-e*e/2-(1-z*z)/2)<2e-16
        assert z*e<=.25 and e/(4*z)<=1+1e-15
    y,z=Fraction(9,10),Fraction(1,2)
    pressure=((1+z*z)/(2*z)-(2*y*y-1)/y)/(2*(y-z))
    E=z*(y-z)+z/y*(1-y*y)/2
    assert pressure==Fraction(101,144) and E==Fraction(91,360)>Fraction(1,4)
    print("Negative radial pressure control, E*/E_R =",E,"shell p/sigma =",pressure)


def oscillator_counts(limit=240):
    # Number of states at one EXACT harmonic sum, by integer partitions.
    pp=[1]+[0]*limit
    for k in range(1,limit+1):
        for j in range(k,limit+1):
            pp[j]+=pp[j-k]
    assert pp[:8]==[1,1,2,3,5,7,11,15]
    # Check also Euler's recurrence and the cumulative Gibbs bound.
    for n in range(1,limit+1):
        s1=sum((-1)**(k+1)*pp[n-m] for k in range(1,n+1)
               for m in (k*(3*k-1)//2,k*(3*k+1)//2) if m<=n)
        assert pp[n]==s1
        assert log(sum(pp[:n+1]))<=pi*sqrt(2*n/3)+1e-12
    return pp


def record_and_carrier():
    # Three serial links, a read sweep and common tunable speed. No pre-shared
    # entanglement. Shortest exact-energy alphabet in the specified box modes.
    pp=oscillator_counts()
    def level(K):return next(i for i,P in enumerate(pp) if P>=K)
    M=256
    a,b=level(M),level(M*M)
    assert (a,b,pp[a],pp[b])==(17,44,297,75175)
    # Time in L/c and energy in hbar*c/L. Fixed 12 unit cycle after overhead.
    E=lambda v:2*pi*(b*v+3*a/(12-4/v))
    v=(4+sqrt(12*a/b))/12
    fit=minimize_scalar(E,bounds=(1/3+1.e-6,1),method="bounded",options={"xatol":1.e-12})
    assert abs(fit.x-v)<2e-7 and abs(fit.fun-E(v))<1e-8
    print(f"exact levels link={a}, memory={b}, v/c={v:.10f}")
    print(f"energy at optimum {E(v):.9f}, at v=c {E(1):.9f}, ratio {E(v)/E(1):.9f}")
    # A mixed-speed design. One memory sweep at v_m=.5, all links at c.
    split=2*pi*(b*.5+3*a/(12-2-3))
    assert split<E(v)
    print(f"mixed-speed mode energy {split:.9f}")
    # Test the relaxed perfect-loop converse at and near the optima.
    for vm,vs in [(v,v),(.5,1.),(1.,1.)]:
        S=12-1/vm-3/vs
        need=2*pi*(b*vm+3*a/S)
        lower=3/pi*log(M)**2*(4*vm+3/S)
        assert need>=lower
    # Ideal cyclic clock. Uniform weights on evenly spaced levels.
    for nt in [2,5,13,32]:
        j=np.arange(nt)
        ticks=np.exp((-2j*pi/nt)*np.outer(j,j))/np.sqrt(nt)
        assert np.max(abs(ticks.conj().T@ticks-np.eye(nt)))<3e-14
        assert np.isclose((2*pi*j).mean(),pi*(nt-1))


def masked_loop():
    # Independent uniform fresh inputs. Each encoder sends one of d labels,
    # decoding its first d targets exactly and missing all remaining targets.
    for M in [3,5,7]:
        for D in [(1,1,1),(2,4,3),(3,7,6),(M,M,M)]:
            count=0
            for X,U,V in product(range(M),repeat=3):
                seen=X if X<D[0] else 0
                want=(X+U)%M
                sent=(seen+U)%M
                actual=sent if sent<D[1] else 0
                effect=(actual+V)%M
                decoded=effect if effect<D[2] else 0
                count+=int(seen==X and actual==want and decoded==effect)
            assert count==int(np.prod([min(d,M) for d in D]))
    print("Three-cut guessing product verified on classical examples.")


def born_infeld():
    # R=G=c=1, u=Q/(b R^2), B=G b^2 R^2 in geometrized convention.
    q,B,u=.01,1.e-4,1.
    mR=q-q*q/2
    derivative=B*(sqrt(1+u*u)-1)
    ratio=(q*q/2-derivative)/(2*q*(1-q))
    # Integrable even at infinity after the variable change x=R/r.
    outside=B*u*u*quad(lambda x:1/(1+sqrt(1+u*u*x**4)),0,1,epsabs=1.e-14)[0]
    direct=quad(lambda r:B*u*u/r**2/(1+sqrt(1+u*u/r**4)),1,np.inf,epsabs=1.e-14)[0]
    assert abs(outside-direct)<1e-15
    assert 2*(mR+outside)<.02 and abs(ratio)<1
    assert abs(sqrt(1-2*mR)-(1-q))<1e-14
    print(f"BI field E/E_R={outside:.12f}, 2M/R={2*(mR+outside):.12f}, p/sigma={ratio:.12f}")
    for angle in [0,30,60,90]:
        # Compare local ray speeds; angle of the ray, not its normal.
        theta=angle*pi/180
        v=1/sqrt(1+u*u*np.sin(theta)**2)
        assert np.isclose(np.cos(theta)**2*v*v+(1+u*u)*np.sin(theta)**2*v*v,1)
        print(f"angle {angle:2d}, v/c={v:.8f}, relative mixed return duration={(1+1/v)/2:.8f}")


def terminal_test():
    # A fixed decoder for K possible final records + one failure symbol.
    # Check KL data processing and the relative-entropy decomposition.
    rng=np.random.default_rng(1729)
    def kl(p,q):return np.sum(p*np.log(p/q),axis=-1)
    for K in [4,16,64]:
        r=rng.dirichlet(np.ones(K+1))
        P=.2*rng.dirichlet(np.ones(K+1),size=K)+.8*np.eye(K,K+1)
        ok=np.trace(P)/K
        ref=(1-r[-1])/K
        binary=kl(np.array([ok,1-ok]),np.array([ref,1-ref]))
        avg=kl(P,r).mean()
        mix=P.mean(axis=0)
        assert binary<=avg+1e-13
        assert np.isclose(avg,kl(P,mix).mean()+kl(mix,r))
    print("Terminal report test and relative entropy split verified.")


def handoff():
    # One excitation in one of four slots A0, A1, B0, B1 and a 4-level battery.
    # Reference index is first. A charge-preserving involution converts labels.
    levels = np.array([1, 2, 1, 3])
    charge = (levels[:, None]+np.arange(4)).ravel()
    unitary = np.eye(16)
    for i in range(2):
        start = 4*i+3
        end = 4*(i+2)+3-(levels[i+2]-levels[i])
        unitary[[start, end]] = unitary[[end, start]]
    assert np.allclose(unitary*charge, charge[:, None]*unitary)
    assert np.allclose(unitary@unitary, np.eye(16))
    psi = np.zeros((2,4,4))
    psi[0,0,3] = psi[1,1,3] = 1/sqrt(2)
    def apply(state):
        return (state.reshape(2,16)@unitary.T).reshape(state.shape)
    def bell_fidelity(state, offset):
        return np.linalg.norm((state[0,offset]+state[1,offset+1])/sqrt(2))**2
    sent = apply(psi)
    assert np.isclose(bell_fidelity(sent, 2), .5)
    assert np.isclose(bell_fidelity(apply(sent), 0), 1)
    print("Energy-conserving label transfer, F_half=0.5, F_echo=1")
    rng = np.random.default_rng(171)
    for n in range(1,65):
        path = np.diag(np.ones(n-1)/2, 1) + np.diag(np.ones(n-1)/2, -1)
        best = np.cos(pi/(n+1))
        assert np.isclose(np.linalg.eigvalsh(path)[-1], best)
        sine = np.sqrt(2/(n+1))*np.sin(pi*np.arange(1,n+1)/(n+1))
        assert np.isclose(sine@path@sine, best)
        if n==6:
            print(f"W=5 delta, maximum Bell overlap={(1+best)/2:.9f}")
        for x in [sine, *np.sqrt(rng.dirichlet(np.ones(n),size=4))]:
            mu = (x*x)@np.arange(n)
            error = (1-x[:-1]@x[1:])/2
            assert error+1e-14 >= 1/(4*(2*mu+1)*(2*mu+2))
            assert mu+1e-12 >= max(0, sqrt(1+1/error)-3)/4
    # Bound on |v_A-v_B| with hbar=1, two positive massless wave numbers.
    for gap in (.01,.2,.6):
        k0,k1 = .35,2.
        delta = gap*(k1-k0)
        for energy in (.1,2.,40.):
            t = energy/delta
            eps = 1/(4*(2*t+1)*(2*t+2))
            implied = 4*energy/((k1-k0)*(sqrt(1+1/eps)-3))
            assert np.isclose(implied,gap)
    # The sign of the double commutator in the work test.
    K, X = rng.normal(size=(6,6)), rng.normal(size=6)
    K = K.T@K+np.eye(6)
    f = rng.uniform(-1,1,6)
    M = np.diag(f)
    comm = M@K-K@M
    gamma = (comm@M-M@comm)/2
    def energy(t):
        x = X*np.exp(1j*t*f)
        return (np.vdot(x,K@x)/2).real
    h = .0003
    assert np.isclose((energy(h)+energy(-h)-2*energy(0))/h**2,X@gamma@X,
                      atol=3e-6,rtol=3e-6)


def dimensions():
    j,r,N,x,u,b = s.symbols("j r N x u b",positive=True)
    # Divide the radial derivative by C_d r^(j-1).
    rx1 = (j*(1-x**2)/2-u)/x
    rN1 = N*(j*(1-x**2)/2+b)/x**2
    gap = rN1*(1-x)+N*(j*(1-x)-rx1)-N*u/x
    assert s.simplify(gap-N*(j*(1-x)**2/2+b*(1-x))/x**2)==0
    # Equilibrium at r=1. Energy scale fixed to E0(1).
    B = s.symbols("B",positive=True)
    q = 2*B/(j+2*B)
    E = s.sqrt(1-B+B/r**2)
    V = E-q*E**2/(2*r**j)
    assert s.simplify(s.diff(V,r).subs(r,1)) == 0
    curvature = s.diff(V,r,2).subs(r,1)
    assert s.simplify(curvature-B*(j*(2-j)-5*j*B-2*B**2)/(j+2*B))==0
    Bcrit = (s.sqrt(33)-5)/4
    qc = q.subs({B:Bcrit,j:1})
    assert s.simplify(1/(qc-qc**2/2)-3*(17+s.sqrt(33))/16)==0
    print("Free shell in d=3, critical squared speed",float(Bcrit))
    for k in range(2,31):
        # Elastic barotropic shell, p=sigma0*w+beta*(sigma-sigma0)
        jj,qq,beta = k-1,.001,.5
        w = jj*qq/(2*k*(1-qq))
        elastic = k*k*(1-qq)*(1+w)*(beta-w)-qq*(k*w+jj/2)*(k*w+jj)
        assert elastic>0
    # Compare three and five dimensional direction records.
    X = np.array([[0,1],[1,0]])
    Y = np.array([[0,-1j],[1j,0]])
    Z = np.diag([1,-1])
    I = np.eye(2)
    G3 = [X,Y,Z]
    G5 = [np.kron(X,t) for t in G3]+[np.kron(t,I) for t in [Y,Z]]
    for G,dim in [(G3,2),(G5,4)]:
        direction = np.arange(1,len(G)+1,dtype=float)
        direction /= np.linalg.norm(direction)
        obs = sum(a*g for a,g in zip(direction,G))
        rho = (np.eye(dim)+obs)/dim
        anti = (np.eye(dim)-obs)/dim
        assert np.allclose(rho@anti,0)
        assert np.isclose(np.trace(rho),1) and np.linalg.eigvalsh(rho).min()>-1e-14
        false = (1-np.trace(rho@rho).real)/2
        assert np.isclose(false,0 if dim==2 else .25)
        print(f"d={len(G)} antipodes orthogonal, false disagreement={abs(false):.5f}")


def arithmetic():
    # Necessary cuts do not certify existence of a tensor restriction.
    checked = 0
    for a,b,c in product(range(1,15), repeat=3):
        M = min(a*b,a*c,b*c)
        assert (a*b*c)**2 >= M**3
        energy_time = 3/pi*sum(log(k)**2 for k in (a,b,c))
        assert energy_time+1e-12>=9*log(M)**2/(4*pi)
        checked += 1
    print("Triangle necessary prices checked on",checked,"integer triples.")
    mat = s.diag(1,6,6)
    assert mat.det()==36
    for p in (2,3):
        assert mat.applyfunc(lambda k:k%p).rank()==1
    # Proper energies on a finite window. Include the battery before binding.
    scale = 100.
    f = lambda e:e-e*e/(2*scale)
    E = lambda k:1+2*log(k)
    jumps = []
    for k in (1,3,10,31):
        n,power = 2, 2*log(2)
        jump = f(E(k*n))-f(E(k))
        assert np.isclose(jump,power*(1-E(k)/scale)-power**2/(2*scale))
        assert np.isclose(f(E(k*n)+5-power),f(E(k)+5))
        jumps.append(jump)
    assert np.all(np.diff(jumps)<0)
    print("Bare shell multiplication gaps",np.round(jumps,8),
          "and zero total change with internal battery.")


def aperture():
    # Angular QEC for the normalized cos(2phi),sin(2phi) code.
    N = 24
    width = 2*pi/N
    def gram(group):
        m = sum(np.exp(4j*j*width) for j in group)*np.sin(2*width)/(4*pi)
        return np.eye(2)*len(group)/N+np.array([[m.real,m.imag],[m.imag,-m.real]])
    groups = [np.array([0,3,12,15])+s0 for s0 in (0,1,2,6,7,8)]
    assert sorted(np.concatenate(groups)) == list(range(N))
    assert np.allclose(sum(gram(group) for group in groups),np.eye(2))
    for group in groups:
        # Independent quadrature for both polarization amplitudes.
        for i,j in product(range(2),repeat=2):
            def integrand(t):
                a=(np.cos(2*t),np.sin(2*t))
                return a[i]*a[j]/pi
            val=sum(quad(integrand,(k-.5)*width,(k+.5)*width)[0] for k in group)
            assert np.isclose(val,gram(group)[i,j])
        assert np.allclose(gram(group),np.eye(2)/6)
    assert np.isclose(np.linalg.eigvalsh(gram([0,1,12,13]))[0],
                      1/6-sqrt(3)/(4*pi))
    JZ = np.zeros((N,6))
    for a,group in enumerate(groups):JZ[group,a]=1/N
    independent = np.outer(JZ.sum(axis=1),JZ.sum(axis=0))
    hit = JZ>0
    assert np.isclose(np.sum(JZ[hit]*np.log(JZ[hit]/independent[hit])),log(6))
    assert np.isclose(independent[hit].sum(),1/6) and np.isclose(JZ[hit].sum(),1)
    assert np.isclose((1-.1)/.5-(1+.1),.7)
    # The static reference bound after optimizing boundary lapse.
    for h,D in product([.0,.1,.4],[.1,.3,.4]):
        for x in np.linspace(D,1-h,30):
            assert (1-h-x)*(x-D)<=(1-h-D)**2/4+1e-14
    print("Angular code, six groups of four apertures. Ideal adaptive 1, replay 1/6.")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Enable assertions.")
    geometry()
    masked_loop()
    record_and_carrier()
    born_infeld()
    terminal_test()
    handoff()
    dimensions()
    arithmetic()
    aperture()
