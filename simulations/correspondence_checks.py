"""Chapter 18. Local data and gravitational response. Python 3.10+, NumPy and SymPy.
Run python correspondence_checks.py [--json results.json]. No network or inputs.
These checks do not build the Lean project or simulate quantum gravity.
"""
import argparse
from itertools import product, combinations, combinations_with_replacement
from math import comb, isqrt
import json
import numpy as np
import sympy as sp

def near(x,y,tol=2e-9):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)

def arithmetic(limit=1000):
    # Expand eta(4z)^2 eta(8z)^2 via integer coefficient updates.
    c=[0]*limit
    c[1]=1
    for step in (4,8):
        for stride in range(step,limit,step):
            for _ in range(2):
                for m in range(limit-1,stride-1,-1):
                    c[m]-=c[m-stride]
    rows=[]
    for p in range(3,limit,2):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        sq=[0]*p
        for y in range(p):sq[y*y%p]+=1
        points=1+sum(sq[(x**3-x)%p] for x in range(p))
        trace=p+1-points
        assert c[p]==trace
        rows.append([p,points,trace,c[p]])
    assert len(rows)==167
    return rows

def cuts():
    # 0,1,2,3 cyclic, side lengths AB=3, BC=4.
    corners=set(range(4))
    splits=[{i} for i in range(4)]+[{0,1},{0,2},{0,3}]
    def separates(s,block):return bool(s&block) and bool(s-block)
    def cost(s,lst):return sum(w for v,w in lst if separates(s,v))
    pairs=list(combinations(range(4),2))
    mat=sp.Matrix([[int(separates(set(p),v)) for v in splits] for p in pairs])
    assert mat.rank()==6
    assert mat.nullspace()[0]==sp.Matrix([-1]*4+[1]*3)
    for j in range(11):
        t=sp.Rational(j,10)
        d=list(zip(splits,[t]*4+[3-t,1-t,2-t]))
        assert [cost(set(p),d) for p in pairs]==[3,5,4,4,5,3]
        assert all(cost(corners-{i},d)==6 for i in corners)
        assert cost(corners,d)==6+t
        extension=[]
        for v,w in d:
            if len(v)==1:extension.append((v,w))
            else:extension += [(v,w/2),(v|{4},w/2)]
        assert all(cost({4,i},extension)==3-t/2 for i in corners)
        assert cost(corners,extension)==6+t
        # Larger submodular model includes a midpoint but leaves all t feasible.
        D=lambda i,k:0 if i==k else (sp.Rational(5,2) if 4 in (i,k) else cost({i,k},d))
        prices={}
        for m in range(1,32):
            s={i for i in range(5) if (m>>i)&1}
            old=s&corners
            if 4 not in s or len(old)>=3:val=cost(old,d)
            elif len(old)==2:val=(D(*old)+5)/2
            elif len(old)==1:val=sp.Rational(5,2)
            else:val=0
            prices[m]=val
        for i,k in product(prices,repeat=2):
            assert prices[i]<=prices[i|k]
            if i&k:assert prices[i]+prices[k]>=prices[i|k]+prices[i&k]
    # Each five-site cut satisfies 2*indicator(alternating) <= detour.
    for m in range(1,16):
        b=[(m>>i)&1 for i in range(5)]
        gap=sum(abs(b[i]-b[4])+abs(b[k]-b[4])-abs(b[i]-b[k]) for i,k in [(0,2),(1,3)])
        assert gap>=2*int(b[0]==b[2] and b[1]==b[3] and b[0]!=b[1])
    return dict(pair_rank=6,tile_limit=7,midpoint_cuts=15)

def quad():
    # Unit positive/negative sectional curvature, stable half-angle formulas.
    r=sp.Symbol('r',positive=True)
    s=2*sp.asin(sp.sin(r)/sp.sqrt(2))
    excess=8*r*r-4*s*s
    assert sp.expand(sp.series(excess,r,0,6).removeO())==4*r**4/3
    diff=(2*r-sp.sqrt(2)*s)/(1+sp.sqrt(2))
    assert sp.simplify(diff.series(r,0,5).removeO().coeff(r,3)-1/(6*(1+sp.sqrt(2))))==0
    vals=[]
    for radius in [.5,.2,.1,.04,.01]:
        for sign in [1,-1]:
            side=(2*np.arcsin(np.sin(radius)/np.sqrt(2)) if sign>0
                  else 2*np.arcsinh(np.sinh(radius)/np.sqrt(2)))
            fit=3*(8*radius**2-4*side**2)/(4*radius**4)
            assert np.sign(fit)==sign
            if radius==.01:near(fit,sign,2e-5)
            if sign>0:
                eps=(2*radius-np.sqrt(2)*side)/(1+np.sqrt(2))
                near((side+eps)*np.sqrt(2),2*radius-eps)
            vals.append([radius,sign,fit])
    # Chord metric on a sphere is Euclidean. Intrinsic length uses a dense chain.
    theta=.9
    lengths=[2*n*np.sin(theta/(2*n)) for n in [1,2,4,8,64,1000]]
    assert all(np.diff(lengths)>0) and 0<theta-lengths[-1]<1e-7
    return vals

def sample_surface(k,r,sphere=False):
    # Coordinates used only to produce the synthetic pair prices.
    directions=list(np.eye(3))+[(np.eye(3)[i]+np.eye(3)[j])/np.sqrt(2) for i,j in combinations(range(3),2)]
    u=np.array([np.zeros(3)]+[sign*v for v in directions for sign in (1,-1)])
    if sphere:
        x=np.column_stack((np.sin(r)*u,np.cos(r*np.linalg.norm(u,axis=1))))
    else:x=np.column_stack((r*u,.5*r*r*(u*u@np.asarray(k))))
    return np.linalg.norm(x[:,None]-x[None,:],axis=-1)

def from_prices(d,r):
    # ONLY the 78 pair distances and the local ruler scale enter this function.
    assert d.shape==(13,13)
    w=np.zeros((6,13))
    for i in range(6):
        w[i,0]=-2
        w[i,2*i+1:2*i+3]=1
    for a,(i,j) in enumerate(combinations(range(3),2),start=3):
        w[a]-=(w[i]+w[j])/2
    near(w.sum(axis=1),0)
    gram=-.5*(w@(d*d)@w.T)/r**4
    return np.array([gram[i,j]-gram[a,a] for a,(i,j) in enumerate(combinations(range(3),2),start=3)])

def recover():
    out=[]
    for k in [(0,0,0),(1,1,1),(1,2,-1),(1,0,0),(2,3,4)]:
        v=from_prices(sample_surface(k,.15),.15)
        near(v,[k[i]*k[j] for i,j in combinations(range(3),2)])
        out.append([k,v.tolist(),v.sum()])
    for r in [.4,.2,.1,.05]:
        val=from_prices(sample_surface(None,r,True),r)
        near(val,(2*np.sin(r/2)/r)**4)
    # A flat plane and a cylinder have identical intrinsic geometry and different chords.
    near(from_prices(sample_surface((2,0,0),.2),.2),[0,0,0])
    return out

def null_planes():
    # Even vs odd binomial measures, disjoint support but close characteristic functions.
    n=12
    j=np.arange(n+1)
    w=np.array([comb(n,int(i)) for i in j],float)/2**(n-1)
    u=w*(j%2==0)
    v=w-u
    near(u.sum(),1);near(v.sum(),1);near(abs(u-v).sum(),2)
    x=np.linspace(0,10,301)
    signal=np.exp(-1j*np.outer(x,j/n))@(u-v)
    near(np.abs(signal),2*abs(np.sin(x/(2*n)))**n)
    # Known longitudinal labels determine cross-plane transverse coefficient.
    C=np.array([[1.4,.25],[.25,.7]])
    a=.64
    t=.9
    chi=np.dot(np.exp(-1j*t*j/n),u)
    vecs=list(np.eye(2))+[np.ones(2)/np.sqrt(2)]
    phase=[-np.angle((np.exp(-1j*t*a*z@C@z)*chi)/chi)/t for z in vecs]
    recovered=np.array([[phase[0],phase[2]-.5*sum(phase[:2])],[phase[2]-.5*sum(phase[:2]),phase[1]]])
    near(recovered,a*C)
    return dict(total_variation=1,discrepancy=float(2*np.sin(1/24)**12),transverse=recovered.tolist())


def rank(eqs,coeff):
    a,_=sp.linear_eq_to_matrix(eqs,list(coeff))
    return sp.polys.matrices.DomainMatrix.from_Matrix(a).rank()

def ward():
    pairs=list(combinations_with_replacement(range(3),2))
    def idx(i,j):return pairs.index(tuple(sorted((i,j))))
    n=sp.symbols('n:3')
    def co(p):return sp.Poly(p,*n).coeffs()
    sym=sp.Matrix(6,3,lambda i,k:sum(n[a]*int(k==b)+n[b]*int(k==a) for a,b in [pairs[i]]))
    # Symplectic form on the six affine shift directions must vanish.
    z=sp.symbols('z:15')
    ij=list(combinations(range(6),2))
    W=sp.zeros(6)
    for (i,j),v in zip(ij,z):W[i,j],W[j,i]=v,-v
    rw=rank(sum((co(t) for t in sym.T*W*sym),[]),z)
    assert rw==15
    # Gauge invariant scalar symbols of degrees 0,1,2.
    ranks=[]
    for degree in [0,1,2]:
        mono=[sp.prod(xs) for xs in combinations_with_replacement(n,degree)]
        coeff=sp.symbols('a:'+str(6*len(mono)))
        row=sp.Matrix(1,6,lambda i,j:sum(c*coeff[6*l+j] for l,c in enumerate(mono)))
        ranks.append(rank(sum((co(t) for t in row*sym),[]),coeff))
    assert ranks==[6,18,30]
    # Two quarter turns suffice to fix the surviving symmetric B up to scale.
    a=sp.symbols('b:6')
    B=sp.Matrix(3,3,lambda i,j:a[idx(i,j)])
    rx=sp.Matrix([[1,0,0],[0,0,-1],[0,1,0]])
    rz=sp.Matrix([[0,-1,0],[1,0,0],[0,0,1]])
    equations=list(rx.T*B*rx-B)+list(rz.T*B*rz-B)
    assert rank(equations,a)==5
    # Stability matrix for the squared Frobenius defects on symmetric B.
    x=sp.Matrix(equations).jacobian(a)
    weight=sp.diag(*[1 if i==j else 2 for i,j in pairs])
    gap=(weight.inv()*x.T*x).eigenvals()
    assert gap.get(0)==1 and min(k for k in gap if k)>0
    # Leading weak-field normal bracket ML=-2 I in orthonormal axes.
    eye=sp.eye(6)
    trace=sp.Matrix([int(i==j) for i,j in pairs])
    K=eye-trace*trace.T
    L=-2*K.inv()
    assert L==-2*eye+trace*trace.T
    assert K*L==-2*eye
    # Independent test of uniqueness of the 2-derivative transverse Hessian.
    # Here components are in an unweighted six-entry coordinate basis for h.
    vars=sp.symbols('v:126')
    inds=list(combinations_with_replacement(range(6),2))
    def q(i,j):
        loc=inds.index(tuple(sorted((i,j))))
        return sum(vars[6*loc+t]*n[a]*n[b] for t,(a,b) in enumerate(pairs))
    op=sp.Matrix(6,6,q)
    rv=rank(sum((co(t) for t in op*sym),[]),vars)
    assert rv==125
    return dict(gauge=ranks,symplectic=rw,alignment=5,rotation_gap=str(gap),potential=rv)

def nonlocal_example():
    I=np.eye(3)
    B=np.diag([1,1,2])
    basis=[np.diag(e) for e in I]
    for i,j in combinations(range(3),2):
        e=np.zeros((3,3));e[i,j]=e[j,i]=1/np.sqrt(2);basis.append(e)
    def flat(h):return np.array([np.trace(m@h) for m in basis])
    def multiplier(n):
        x,y,z=n
        j=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        c0=flat(-j@I@j.T);c=flat(-j@B@j.T)
        S=np.eye(6)+np.outer(c0,c-c0)/2
        near(S.T@c0,c);near(np.linalg.det(S),(np.trace(B)-n@B@n)/2)
        for w in I:
            h=flat(np.outer(n,w)+np.outer(w,n))
            near(S@h,h)
        return S
    rng=np.random.default_rng(18)
    for _ in range(40):
        n=rng.normal(size=3)
        multiplier(n/np.linalg.norm(n))
    assert not np.allclose(multiplier(I[0]),multiplier(I[2]))
    return 'direction-dependent limit at zero momentum'

def scalar_from_distances(d,r):
    # Input sites 0, ±axes, ±normalized pair sums. No connection or embedding given.
    t=np.zeros((3,13));w=np.zeros((6,13))
    for i in range(6):
        w[i,0]=-2;w[i,2*i+1:2*i+3]=1
        if i<3:t[i,2*i+1:2*i+3]=[1,-1]
    pairs=[(0,0),(1,1),(2,2)]+list(combinations(range(3),2))
    for a,(i,j) in enumerate(pairs[3:],start=3):w[a]-=.5*(w[i]+w[j])
    coeff=np.vstack([t/(2*r),w/r**2])
    gram=-.5*coeff@(d*d)@coeff.T
    g=gram[:3,:3];inv=np.linalg.inv(g)
    normal=gram[3:,3:]-gram[3:,:3]@inv@gram[:3,3:]
    def ix(a,b):return pairs.index(tuple(sorted((a,b))))
    value=sum(inv[i,k]*inv[j,l]*(normal[ix(i,k),ix(j,l)]-normal[ix(i,l),ix(j,k)])
              for i,j,k,l in product(range(3),repeat=4))
    return float(value)

def ray_space():
    # 13 real unit vectors in C^4. Only pair transition probabilities go into the estimator.
    vs=list(np.eye(3))+[(np.eye(3)[i]+np.eye(3)[j])/np.sqrt(2) for i,j in combinations(range(3),2)]
    u=np.array([np.zeros(3)]+[sign*x for x in vs for sign in [1,-1]])
    rows=[]
    for r in [.2,.1,.05,.025,.0125]:
        x=r*u
        x=x@np.array([[1.1,.25,0],[0,1,.3],[.15,-.2,.9]])+x[:,[2,0,1]]**2*.2
        psi=np.column_stack((np.ones(13),x))
        psi/=np.linalg.norm(psi,axis=1)[:,None]
        p=(psi@psi.T)**2;np.fill_diagonal(p,1)
        d=np.sqrt(2*(1-p))
        scalar=scalar_from_distances(d,r)
        rows.append([r,scalar])
    assert abs(scalar-3)<.002
    # Relative errors go down at second order under refinement.
    assert abs(rows[-2][1]-3)>3.5*abs(scalar-3)
    return rows

def rays():
    # A four-cycle with a genuine fourth-order phase.
    r=.3
    def loop(gram,seq):
        return np.prod([gram[i,j] for i,j in zip(seq,seq[1:]+seq[:1])])
    out=[]
    for theta in [0,np.pi/2,np.pi]:
        g=np.eye(4,dtype=complex)
        for i in range(3):g[i,i+1]=g[i+1,i]=r
        g[3,0]=r*np.exp(1j*theta);g[0,3]=g[3,0].conjugate()
        v=np.linalg.cholesky(g).conj().T
        near(v.conj().T@v,g)
        assert all(abs(loop(g,list(q)))<1e-13 for q in combinations(range(4),3))
        near(loop(g,list(range(4))),r**4*np.exp(1j*theta))
        H=v@v.conj().T
        fourth=np.trace(np.linalg.matrix_power(H,4)).real
        near(fourth,4+48*r*r+24*r**4+8*r**4*np.cos(theta))
        ref=v@np.array([1,.7,.8,.9]);ref/=np.linalg.norm(ref)
        whole=np.column_stack([v,ref])
        z=whole.conj().T@whole
        loops=np.prod([loop(z,[4,i,(i+1)%4]) for i in range(4)])
        near(loops/np.prod(abs(z[4,:4])**2),loop(g,list(range(4))))
        out.append([float(theta),float(fourth)])
    # Two time slices + the initial spanning nonorthogonal frame.
    rng=np.random.default_rng(467)
    def random():return rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    V=random();V/=np.linalg.norm(V,axis=0)
    a=random();H=(a+a.conj().T)/3
    e,U=np.linalg.eigh(H)
    def evolve(t):return (U*np.exp(-1j*t*e))@U.conj().T
    times=[0.,1.,np.sqrt(2)]
    states=np.column_stack([evolve(t)@V for t in times])
    g=states.conj().T@states
    # Reconstruct all phases by using ray 0 as a generic reference.
    m=np.abs(g[0]);assert min(m)>.001
    z=np.array([[loop(g,[0,i,j])/(m[i]*m[j]) for j in range(12)] for i in range(12)])
    lam,R=np.linalg.eigh(z)
    rec=np.sqrt(lam[-4:,None])*R[:,-4:].conj().T
    near(rec.conj().T@rec,z)
    gauge=np.conj(g[0])/m
    W=rec[:,:4]@np.linalg.inv(V*gauge[:4])
    near(W.conj().T@W,np.eye(4))
    for a,t in enumerate(times[1:],start=1):
        batch=rec[:,4*a:4*a+4]
        # Choose representatives such that all overlaps with first ray match the initial frame.
        phase=z[0,:4]/z[4*a,4*a:4*a+4]
        E=(batch*phase)@np.linalg.inv(rec[:,:4])
        near(E.conj().T@E,np.eye(4))
        Q=E@(W@evolve(t)@W.conj().T).conj().T
        near(Q,np.eye(4)*np.trace(Q)/4)
    return out

def null_section():
    # R as a symmetric bilinear form on bivectors plus the first Bianchi identity.
    pairs=list(combinations(range(4),2))
    v=sp.symbols('z:21');indices=list(combinations_with_replacement(range(6),2))
    R=sp.Matrix(6,6,lambda i,j:v[indices.index(tuple(sorted((i,j))))])
    eqs=[R[0,5]-R[1,4]+R[2,3]]
    for a,b in product(range(-2,3),repeat=2):
        k=[1+a*a+b*b,2*a,2*b,1-a*a-b*b]
        for e in ([a,1,0,-a],[b,0,1,-b],[a+b,1,1,-a-b]):
            assert sum(k[i]*e[i] for i in range(1,4))==k[0]*e[0]
            w=sp.Matrix([k[i]*e[j]-k[j]*e[i] for i,j in pairs])
            eqs.append((w.T*R*w)[0])
    A,_=sp.linear_eq_to_matrix(eqs,v)
    assert A.rank()==20
    u=A.nullspace()[0]
    assert R.subs(dict(zip(v,u)))==sp.diag(-1,-1,-1,1,1,1)
    return dict(bivector_coefficients=21,rank=20,remaining=1)


def calibration():
    # Illustrative field-by-redshift design, not a refit of the survey.
    alpha=np.array([.13,-.2,.06])
    beta=np.array([.02,.16,.28])
    mixed=[(0,0),(0,1),(1,1),(1,2),(2,2),(2,0)]
    def design(edges):
        return sp.Matrix([[int(i==f) for f in range(3)]+[int(j==b) for b in range(3)]
                          for i,j in edges])
    A=design(mixed)
    assert A.rank()==5 and A*sp.Matrix([1]*3+[-1]*3)==sp.zeros(6,1)
    assert design([(0,0),(1,1),(2,2)]).rank()==3
    assert A.col_join(A).rank()==5
    x=np.r_[alpha,beta];m=np.array(A,float)
    y=m@x
    fitted=np.linalg.lstsq(m,y,rcond=None)[0]
    near(np.diff(fitted[3:]),np.diff(beta))
    # Constant shift goes unseen. Anchoring one bin resolves the ambiguity.
    assert A.col_join(sp.Matrix([[0,0,0,1,0,0]])).rank()==6
    stat=.35;cal=.30
    return dict(statistical_sigma=.48/stat,with_prior=.48/np.hypot(stat,cal),
        one_bin_per_field=3,overlap=5,both_peaks=5,anchored=6,contrasts=np.diff(beta).tolist())

def backreaction():
    # A 2x4x4 closed system. The control probability changes, H is fixed, J=1.
    swap=np.eye(16).reshape(4,4,4,4).transpose(1,0,2,3).reshape(16,16)
    H=np.kron(np.diag([0.,1.]),np.eye(16)-swap)
    near(H@H,2*H)
    mixed=np.eye(4)/4
    units=list(np.eye(3))+[(np.eye(3)[i]+np.eye(3)[j])/np.sqrt(2) for i,j in combinations(range(3),2)]
    u=np.array([np.zeros(3)]+[sign*v for v in units for sign in (1,-1)])
    r=.05
    kets=np.column_stack((np.ones(13),r*u))
    kets/=np.linalg.norm(kets,axis=1)[:,None]
    proj=[np.outer(k,k) for k in kets]
    def dist(mats):
        z=np.array(mats).reshape(13,-1)
        return np.linalg.norm(z[:,None]-z[None,:],axis=-1)
    base=dist(proj)
    reference=scalar_from_distances(base,r)
    rows=[]
    for p in [0.,.25,.5,.75,1.]:
        ctrl=np.sqrt([1-p,p])
        start=[np.kron(np.outer(ctrl,ctrl),np.kron(q,mixed)) for q in proj]
        for t in [0.,.2,np.pi/4,1.2]:
            U=np.eye(32)+.5*(np.exp(-2j*t)-1)*H
            near(U.conj().T@U,np.eye(32))
            reduced=[];joint=[]
            scale=1-p*np.sin(t)**2
            for q,m in zip(proj,start):
                z=U@m@U.conj().T
                near(np.trace(H@z),.75*p)
                # Trace control and ancilla.
                s=np.einsum('ciacja->ij',z.reshape(2,4,4,2,4,4))
                near(s,scale*q+(1-scale)*mixed)
                joint.append(z);reduced.append(s)
            near(dist(joint),dist(start))
            d=dist(reduced);near(d,scale*base)
            near(scalar_from_distances(d,r),reference/scale**2,1e-7)
            G=3*((p*np.sin(2*t)/scale)**2+.5/scale**2)
            if t==0:near(G,1.5)
            rows.append([p,t,scale,.75*p,G])
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json')
    args=parser.parse_args()
    tests=dict(primes=arithmetic(),cuts=cuts(),curves=quad(),embedding=recover(),
               closed=backreaction(),radio=calibration(),planes=null_planes(),rays=rays(),curvature=ray_space(),null=null_section(),ward=ward(),counterexample=nonlocal_example())
    for key,v in tests.items():print(key, len(v) if key in ('primes','closed') else v)
    if args.json:
        with open(args.json,'w',encoding='utf8') as f:json.dump(tests,f,allow_nan=False)
    print('All checks passed.')

if __name__=='__main__':main()
