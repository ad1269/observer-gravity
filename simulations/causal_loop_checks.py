"""Numerical and algebraic checks for 'Can the reply ever come back?'
Python 3.10+, numpy, scipy, sympy. Run without -O. No files or network used.
All observables are calculated in idealized models. Tests are not proofs.
"""
import math
from itertools import product
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq


def radii(y0, x0_over_u=1.0):
    """Flat expanding auxiliary FLRW, a0=1. Return distances in H_inf^-1."""
    w = x0_over_u
    assert w > 0 and 1+8*y0/w > 0 and 1+12*y0 > 0
    def integrand(l, mode):
        # l = 1/a. r = sqrt(X/X0), positive monotone branch.
        r = brentq(lambda r: r*(1+4*y0*r*r)-(1+4*y0)*l**3, 0., 1., xtol=1e-14)
        z = r*r
        speed = math.sqrt((1+4*y0*z)/(1+12*y0*z)) if mode else 1.
        return speed / math.sqrt(1+w*(z+6*y0*z*z))
    def D(l, mode):
        return quad(integrand, 0, l, args=(mode,), epsabs=2e-13, epsrel=2e-13)[0]
    u, F = D(1,0), D(1,1)
    lstar = brentq(lambda l: D(l,0)+D(l,1)-F, 0., 1., xtol=2e-14)
    R = D(lstar,0)
    assert abs(F-D(lstar,1)-R) < 1e-12
    assert abs(R-u/2) < 1e-12 if y0 == 0 else y0*(u/2-R) > 0
    return u,F,u/2,R


def horizon_tests():
    print("y0      tensor one way    scalar one way    tensor loop     scalar loop")
    for y in [-.06,0,.01,.1,.2,.5]:
        vals = radii(y)
        print(f'{y:5.2f}   ', '  '.join(f'{v:.11f}' for v in vals))
    u,F,Rg,Rs = radii(.1)
    assert Rs < .45 < Rg < F < u
    # A sign-changing slowness difference. Equal radii at a single epoch u=1
    # need not fix speeds. b=1+0.6*(u-.75) and b=1 have the same integral
    # from .5 to 1. Test the inversion for all the sampled epochs.
    def primitive(u):
        return .55*u+.3*u*u
    def reply(u):
        return brentq(lambda r: primitive(r)+r-primitive(u),0.,u,xtol=1e-18)
    assert abs(reply(1)-.5)<1e-13 and abs(reply(.5)-.25)>.01
    for u in np.linspace(.02,1.,50):
        v, recovered = u, 0.
        for _ in range(45):
            v = reply(v)
            recovered += v
        assert abs(recovered-primitive(u))<5e-14
    print("Round-trip inverse with crossing speeds verified.")


def pump_and_shell():
    # In integer momentum units, make pairwise distinct degenerate blocks.
    N=5
    gap=4*(N+1)
    for ca,cb in [(1,2),(2,1)]:
        outs=set()
        for m in range(-N,N+1):
            if not m: continue
            p=4*m
            S=Fraction(ca*abs(p)+gap,cb)
            l,r=(p+S)/2,(p-S)/2
            assert l > 0 > r and l.denominator == r.denominator == 1
            assert p==l+r and ca*abs(p)+gap==cb*(abs(l)+abs(r))
            outs.add((l,r))
        assert len(outs)==2*N
    # Null quadratic tests on 9 rational directions in 3+1.
    dirs=[]
    I=sp.eye(3)
    for i in range(3):
        for sign in (1,-1): dirs.append(sign*I[:,i])
    for i,j in [(0,1),(0,2),(1,2)]: dirs.append((3*I[:,i]+4*I[:,j])/5)
    rows=[]
    for n in dirs:
        p=[sp.S.One,*list(n)]
        rows.append([p[i]*p[j]*(1 if i==j else 2)
                     for i in range(4) for j in range(i,4)])
    A=sp.Matrix(rows)
    assert A.rank()==9 and A.nullspace()==[sp.Matrix([-1,0,0,0,1,0,0,1,0,1])]
    t,h,a,b,c=sp.symbols("t h a b c")
    P=lambda x:a*x**2+b*x+c
    assert sp.expand(P(t-h)-2*P(t)+P(t+h)-2*a*h**2)==0
    print("Pump blocks conserve both charges. Quadratic test rank 9/10 verified.")


def radiation():
    # Frozen-background, reduced Planck mass convention. Couplings factored out.
    x,r=sp.symbols("x r", positive=True)
    assert sp.integrate((1-x*x)**2,(x,-1,1))==sp.Rational(16,15)
    I=sp.integrate((1-x*x)**2,(x,r,1))
    assert sp.simplify(I-(1-r)**3*(3*r*r+9*r+8)/15)==0
    for s in [.45,.798,.97]:
        # K=M=1. Integrate over scalar momentum; azimuth integrated analytically.
        a,b=(1/s-1)/2,(1/s+1)/2
        def perp2(p):
            z=(1+p*p-(1/s-p)**2)/2
            return p*p-z*z
        g=quad(lambda p:2*s**4*math.pi*perp2(p)**2,a,b,epsabs=1e-15)[0]/(64*math.pi**2*s**3)
        assert math.isclose(g,(1-s*s)**2/(960*math.pi*s**3),rel_tol=1e-11)
    for s in [1.02,1.1,1.5]:
        # Initial scalar P=M=1. Sum two final tensor polarizations.
        r=1/s
        g=s/(8*math.pi)*quad(lambda q:(1-(r+(1-r*r)*q/2)**2)**2,0,2/(1+r))[0]
        assert math.isclose(g,s*(1-r)**2*(3*r*r+9*r+8)/(60*math.pi*(1+r)),rel_tol=1e-11)
    ph=np.arange(1024)*2*math.pi/1024
    waves=np.array([np.cos(2*ph),np.sin(2*ph)])/math.sqrt(512)
    assert np.allclose(waves@waves.T,np.eye(2))
    # Equal-prior angle-only classifier. Integrate separately over each sector.
    p=.5*sum(quad(lambda t:max(math.cos(2*t)**2,math.sin(2*t)**2)/math.pi,
                 j*math.pi/8,(j+1)*math.pi/8)[0] for j in range(16))
    assert abs(p-.5-1/math.pi)<1e-12
    print(f"Both model widths verified. Angle-only polarization accuracy {p:.9f}.")


def aperture():
    # Conditional on a decay. Compare optimal heralded recovery of the
    # polarization with the same total collecting angle, in the ideal band.
    for centers,width,expected in [([0,180],30,1/6-math.sqrt(3)/(4*math.pi)),
                                   ([0,45,180,225],15,1/6)]:
        G=np.zeros((2,2))
        for center in centers:
            lo,hi=np.deg2rad([center-width/2,center+width/2])
            for i,j in product(range(2),repeat=2):
                u,v=(math.cos,math.sin)[i],(math.cos,math.sin)[j]
                G[i,j]+=quad(lambda t:u(2*t)*v(2*t)/math.pi,lo,hi)[0]
        eig=np.linalg.eigvalsh(G)
        assert abs(eig[0]-expected)<1.e-13 and abs(eig.sum()-1/3)<1.e-13
        print(f"Windows at {centers} deg, optimal exact success given decay {eig[0]:.7f}")


def agency():
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    eye=np.eye(2)
    bell=np.array([1,0,0,1])/np.sqrt(2)
    for t in np.linspace(0,np.pi/2,41):
        clocks=np.array([np.exp(-.5j*a*t*np.array([1,-1]))/np.sqrt(2) for a in [1,-1]])
        state=(np.kron([1,0,0,0],clocks[0])+np.kron([0,0,0,1],clocks[1]))/np.sqrt(2)
        W=state.reshape(4,2)
        Fe=(bell@W@W.conj().T@bell).real
        corr=np.vdot(state,np.kron(np.kron(Z,eye),Y)@state).real
        assert abs((2*Fe-1)**2+corr**2-1)<1e-12
        for p in [0,.15,.5,1.]:
            marg=np.zeros((2,2),complex)
            bias=0.
            for d,e in product([0,1],repeat=2):
                weight=.5*(p if e else 1-p)
                psi=clocks[d^e]
                marg+=weight*np.outer(psi,psi.conj())
                bias+=weight*(-1)**d*np.vdot(psi,Y@psi).real
            assert np.allclose(marg,(eye+math.cos(t)*X)/2)
            assert abs(bias-(1-2*p)*math.sin(t))<1e-12
    print("Clock marginal, intervention scores and Bell tradeoff verified.")


def relay():
    # Exhaust the constructive protocol on every tape for n<=3. The converse
    # is a counting argument in the note, not an exhaustive strategy search.
    for n in [1,2,3]:
        for delay in range(1,n+2):
            r=min(delay,n)
            total=0
            for S in product(range(2),repeat=n):
                for R in product(range(2),repeat=r):
                    for U in product(range(4),repeat=n-r):
                        total+=1
                        for tape in product(range(16),repeat=n):
                            pairs=[(x//4,x%4) for x in tape]
                            Z=[(U[i] if i<n-r else 0)^pairs[i][S[i]] for i in range(n)]
                            D=[R[i] if i<r else pairs[i-r][S[i-r]] for i in range(n)]
                            assert tuple(D[:r])==R and tuple(Z[i]^D[i+r] for i in range(n-r))==U
            assert total==2**(3*n-r)
    print("Delayed two-packet relay achieves its count on every tape for n <= 3.")


def gravity_identities():
    X,U,z,a=sp.symbols("X U z a",positive=True)
    L=z*X-U*z**2-(1-z)**2/(8*a)
    z0=sp.solve(sp.diff(L,z),z)[0]
    P=sp.factor(L.subs(z,z0))
    assert sp.simplify(P-(X+2*a*X**2-U)/(1+8*a*U))==0
    A=sp.diff(P,X)
    assert sp.simplify(A/(A+2*X*sp.diff(A,X))-(1+4*a*X)/(1+12*a*X))==0
    assert sp.simplify(2*X*A-P-(X+6*a*X**2+U)/(1+8*a*U))==0
    # Rank of gradient-to-stress map, at a sample jet. Does not prove rigidity.
    for n in (2,3,4):
        V=sp.eye(4)[:n,:]
        g=sp.diag(-1,1,1,1)
        def vec(M):return [M[i,j] for i in range(4) for j in range(i,4)]
        rows=[]
        for i,j in product(range(n),range(4)):
            E=sp.zeros(n,4)
            E[i,j]=1
            rows.append(vec(E.T*V+V.T*E))
        assert sp.Matrix(rows).rank()=={2:7,3:9,4:10}[n]
        assert sp.Matrix(rows+[vec(g)]).rank()=={2:8,3:10,4:10}[n]
    print("Palatini elimination and sample stress ranks verified.")


def resonant_source():
    # Spectator shear in a simultaneous principal frame.
    bx,by,cx,cy,q=sp.symbols("B_x B_y c_x c_y q", positive=True)
    L=sp.Matrix([[0,1],[-bx/by,0]])
    B=sp.diag(bx,by)
    A=sp.diag(cx,cy)
    assert L.T*B+B*L==sp.zeros(2)
    da=-(L*A+A*L.T)[0,1]
    dh=(L.T+L)[0,1]
    assert sp.cancel(da/dh-(bx*cx-by*cy)/(by-bx))==0
    # Algebraic witnesses for both signs, including an anisotropic full-rank
    # gradient matrix in the f(trace) subcase. Set K=1, P=2.
    a=sp.Integer(2)
    B0,Bx,By,Bz=map(sp.Integer,[1,2,3,4])
    for b in [sp.Rational(1,5),-sp.Rational(1,5)]:
        sx,sy,sz=[(a-b*Bi)/(a+b*B0) for Bi in (Bx,By,Bz)] # squared
        if b>0:
            t2=(1-sz)/(4*(sx+sy))
            E=F=z=w=sp.Rational(1,2)
            sign=-1
            assert E+F==z+w==1
        else:
            P=sp.Integer(2)
            t2=(sz-1)*(sz*P*(P-1)+(sz-1)/4)/(sx+sy)
            E=sz*P-(sz-1)/2
            F=E-1
            z,w,sign=P,P-1,1
            assert E-F==z-w==1
        t=sp.sqrt(t2)
        p=sp.Matrix([-E,t,t,z])
        r=sp.Matrix([-F,sign*t,sign*t,w])
        assert t2>0 and min(E,F)>0
        h=sp.diag(-1,1,1,1)
        V=sp.diag(*[sp.sqrt(Bi) for Bi in (B0,Bx,By,Bz)])
        u,v=V*h*p,V*h*r
        for k,pol in [(p,u),(r,v)]:
            assert sp.simplify(a*k.dot(h*k)-b*pol.dot(pol))==0
        # Direct mixed derivative of K'(Y) Sigma_xy, independent of the
        # formula for the vertex in the text.
        e,f=sp.symbols('e f')
        W=V+e*u*p.T+f*v*r.T
        S=W.T*W
        deltaY=-sp.trace(h*(S-V.T*V))/2
        xy=sp.diff((a+b*deltaY)*S[1,2],e,f).subs({e:0,f:0})
        expected=a*(p[1]*r[2]+p[2]*r[1])*u.dot(v)-b*(Bx+By)*(u.dot(u)*r[1]*r[2]+v.dot(v)*p[1]*p[2])
        assert sp.simplify(xy-expected)==0
        if b>0: assert sp.simplify(xy+2*a*t2*u.dot(u))==0
        else: assert xy>0
        print(f"Full-rank resonance b={b} squared speeds {sx,sy,sz} mixed source {xy}")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    gravity_identities()
    resonant_source()
    horizon_tests()
    pump_and_shell()
    radiation()
    aperture()
    agency()
    relay()
