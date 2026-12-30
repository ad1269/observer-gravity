"""Chapter 17. Overlapping quantum boundaries and the spin-two test.

Python >=3.10, numpy, scipy, sympy. Run python overlap_gravity.py
Optional --json path for numerical data. No prior notebook files needed.
All simulations are finite model checks. Continuum implications are conditional.
"""
from itertools import combinations, product, combinations_with_replacement
from functools import reduce
import argparse, json
from math import pi
import numpy as np
from scipy.linalg import expm
import sympy as sy

def close(x,y,tol=2e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)

def op(a):return float(np.linalg.norm(a,ord=2))
def com(a,b):return a@b-b@a
def kron(*a):return reduce(np.kron,a)
def dag(a):return a.conj().T
def avg(v,A):return float(np.vdot(v,A@v).real)
def outer(x):return np.outer(x,x.conj())

I=np.eye(2);X=np.array([[0.,1],[1,0]])
Y=np.array([[0.,-1j],[1j,0]]);Z=np.diag([1.,-1])
def partial(v,keep):
    order=list(keep)+[i for i in range(4) if i not in keep]
    a=v.reshape((2,)*4).transpose(order).reshape(2**len(keep),-1)
    return a@dag(a)
def trdist(a,b):return float(.5*np.linalg.norm(a-b,ord='nuc'))

def cell():
    """Gauge constraints, area terms, erasure recovery, chirality and records."""
    legs=range(4)
    def spin(i,s):return kron(*(s/2 if i==j else I for j in legs))
    S=[[spin(i,s) for s in (X,Y,Z)] for i in legs]
    G=[sum(l) for l in zip(*S)]
    for i in range(3):
        close(com(G[i],G[(i+1)%3]),1j*G[(i+2)%3])
    G2=sum(g@g for g in G)
    assert 16-np.linalg.matrix_rank(G2)==2
    pair=np.eye(4)
    s=(pair[1]-pair[2])/np.sqrt(2);t0=(pair[1]+pair[2])/np.sqrt(2)
    U=np.stack([kron(s,s),(kron(pair[0],pair[3])+kron(pair[3],pair[0])-kron(t0,t0))/np.sqrt(3)],axis=1)
    close(dag(U)@U,I);P=U@dag(U)
    for g in G:close(g@U,0)
    def triplet(i,j):
        return .75*np.eye(16)+sum(a@b for a,b in zip(S[i],S[j]))
    A,B=triplet(0,1),triplet(1,2)
    a=np.diag([0.,1]);b=I/2+Z/4+np.sqrt(3)*X/4
    close(A@U,U@a);close(B@U,U@b)
    for i,j in combinations(legs,2):
        p=triplet(i,j)
        close(p@p,p)
        close(p@U,triplet(*sorted(set(legs)-{i,j}))@U)
        for g in G:close(com(g,p),0)
    # Exact logical Pauli operators on every three-share complement, no leakage.
    def rep(ij,lost):
        return triplet(*(sorted(set(legs)-set(ij)) if lost in ij else ij))
    rails=[]
    for lost in legs:
        aa=rep([0,1],lost);bb=rep([1,2],lost)
        z=np.eye(16)-2*aa; x=(4*bb-2*np.eye(16)-z)/np.sqrt(3)
        y=4j*com(aa,bb)/np.sqrt(3)
        for full,target in zip((x,y,z),(X,Y,Z)):
            close(full@U,U@target)
            for pauli in S[lost]:close(com(full,pauli),0)
        rails.append((x,y,z))
    close(1j*com(a,b),np.sqrt(3)*Y/4)
    energy=A+2*B
    close(energy@U,U@(1.5*I+np.sqrt(3)*X/2))
    currents=2j*com(A,B)
    alt=[U@np.array([1.,sign*1j])/np.sqrt(2) for sign in (1,-1)]
    close(np.vdot(*alt),0)
    distances=[]
    for i,j in combinations(legs,2):
        r1,r2=[partial(v,(i,j)) for v in alt]
        close(r1,outer(s)/2+(np.eye(4)-outer(s))/6)
        distances.append(trdist(r1,r2))
    close(distances,0)
    close([avg(v,currents) for v in alt],[np.sqrt(3)/2,-np.sqrt(3)/2])
    # Test the span of all Hermitian one- and two-qubit Pauli products.
    # These are separate marginal measurements, not their joint products.
    def coordinates(m):return [np.trace(o@m).real/2 for o in (I,X,Y,Z)]
    measured=[]
    for ix in product(range(4),repeat=4):
        if sum(t!=0 for t in ix)>2:continue
        obs=kron(*[(I,X,Y,Z)[t] for t in ix])
        measured.append(coordinates(dag(U)@obs@U))
    assert np.linalg.matrix_rank(measured)==3
    assert np.linalg.matrix_rank(measured+[coordinates(dag(U)@currents@U)])==4
    close(np.array(measured)[:,2],0)
    # Nonnegative rival H_g=H+g*current commutes with the gauge symmetry.
    # On the code the optimal uniform error from the static data is |g| sqrt(3)/2.
    for strength in [0,.1,.35,.5,1]:
        rival=energy+strength*currents
        assert np.linalg.eigvalsh(rival).min()>-1e-10
        close(abs(avgr:=avg(alt[0],rival)-avg(alt[1],rival)),np.sqrt(3)*strength)
        close(avgr,2*op(dag(U)@(rival-energy)@U))
    ln3=np.log(3.)
    # Check eigenvalues and actual entropy for a family of code states.
    rng=np.random.default_rng(17)
    for _ in range(25):
        v=U@(rng.normal(size=2)+1j*rng.normal(size=2));v/=np.linalg.norm(v)
        for i,j in combinations(legs,2):
            p=avg(v,triplet(i,j)); eig=np.linalg.eigvalsh(partial(v,(i,j)))
            close(eig,np.sort([1-p,p/3,p/3,p/3]))
            close(-np.sum(eig*np.log(eig)),-p*np.log(p)-(1-p)*np.log(1-p)+p*ln3)
    # On the code, both complementary pairs can independently copy the final bit.
    def reader(projector,k):
        flip=kron(X,I) if k==0 else kron(I,X)
        return kron(np.eye(16)-projector,np.eye(4))+kron(projector,flip)
    rA=reader(A,0);rB=reader(triplet(2,3),1)
    close(com(rA,rB),0)
    tau=np.pi/(2*np.sqrt(3));series=[]
    for u in np.linspace(0,2,81):
        E=expm(-1j*energy*tau*u); row=[]
        for sign,v in zip((1,-1),alt):
            f=E@v; close(P@f,f)
            p=avg(f,A);q=avg(f,B);current=avg(f,currents)
            close(p,.5-.5*sign*np.sin(u*np.pi/2));close(p+2*q,1.5)
            if abs(u-1)<1e-10:
                recorded=rB@rA@kron(f,np.eye(4)[0])
                close(np.sum(abs(recorded.reshape(16,4))**2,axis=0),np.eye(4)[0 if sign>0 else 3])
            row.extend((p,q,current))
        series.append([u]+row)
    # Exact obstruction to imposing all local internal dipole constraints.
    D=[sum(i*S[i][k] for i in legs) for k in range(3)]
    D2=sum(o@o for o in D)
    close(dag(U)@D2@U,3*I+6*a-2*b)
    floor=min(np.linalg.eigvalsh(G2+D2));close(floor,5-np.sqrt(13))
    signed=1j*ln3**2*com(a,b)
    return dict(codeDimension=2,chargeComm=op(signed),energyCurrent=avg(alt[0],currents),
        tau=tau,hidden=max(distances),dipoleMin=floor,series=series),U,rails

def chain(V,rails):
    """13 logical sites. Factorization avoids forming a 2^52 matrix."""
    reps=[]
    for x,y,z in rails:
        hop=-.25*(kron(x,x)+kron(y,y))
        hoplogical=-.25*(kron(X,X)+kron(Y,Y))
        close(hop@kron(V,V),kron(V,V)@hoplogical)
        reps.append(hop)
    # A second difference of an encoded energy moment on one triple
    # minus the same matter bond represented on a different triple.
    c0,c1=[reps[i]-reps[3] for i in [0,1]]
    c01=com(c0,c1)
    close(op(c01),.5)
    for constraint in [c0,c1,c01]: close(constraint@kron(V,V),0)
    d=13; bonds=[]
    for n in range(1,d):
        h=np.zeros((d,d));h[n-1,n]=h[n,n-1]=-.5;bonds.append(h)
    def H(N):return sum(a*h for a,h in zip(N,bonds))
    js=[1j*com(a,b) for a,b in zip(bonds,bonds[1:])]
    def D(v):return sum(x*j for x,j in zip(v,js))
    pos=np.arange(1,d)
    def K(a,b):return H(np.where((pos>a)&(pos<b),pos-a,0))
    # Q_a sums to the right. The endpoint formula subtracts the tail at b.
    def Q(j):return H(np.maximum(pos-j,0))
    for j in range(1,d):close(Q(j-1)-2*Q(j)+Q(j+1),bonds[j-1])
    for a,b in combinations(range(d),2):close(Q(a)-Q(b)-(b-a)*(Q(b-1)-Q(b)),K(a,b))
    # Family of disjoint endpoint obstructions. The minimum distance is L.
    for scale in range(3,34):
        n=scale+1
        close(((n-0)*(n+1-scale)-(n+1-0)*(n-scale))/4,scale/4)
    W=1j*com(K(0,8),K(4,12));close(W[4,6],1j)
    rng=np.random.default_rng(170)
    for _ in range(100):
        n,m=rng.normal(size=(2,d-1))
        close(1j*com(H(n),H(m)),D(n[:-1]*m[1:]-m[:-1]*n[1:]))
    # The next bracket leaves the span of fields with ranges one and two.
    defect=(1j*com(D(np.ones(d-2)),H(pos))).real
    close(defect[4,7],.25)
    close(defect[4,5],.25)
    for term in bonds+js:close(term[4,7],0)
    # Independent periodic bulk symbol for the mixed bracket / H[1].
    u=np.linspace(.001,1.25,101)
    p=np.pi/2+u
    ratio=.5*(np.cos(p)+np.cos(3*p))/(-np.cos(p))
    close(ratio,np.cos(2*u))
    # The current commutator can even vanish for an equally reconstructible chain.
    diagonal=[np.diag(np.eye(13)[k]) for k in range(12)]
    close(sum((1j*com(a,b) for a,b in zip(diagonal,diagonal[1:]))),0)
    return dict(constraintComm=op(c01),comm=op(W),entry=float(W[4,6].imag),distance3=defect[4,7],
                curve=np.column_stack([u,ratio]))

def dipole_hops():
    # Chapter 16: exact dressing is a string, even with abelian constraints.
    L=10;N=2**(L-1);s=np.arange(L+1)
    occ=np.zeros((N,L+1),dtype=int)
    for j in range(1,L):occ[:,j]=(np.arange(N)>>(j-1))&1
    q=45-occ@np.maximum(s[None,:]-s[:,None],0).T
    close(2*q[:,1:-1]-q[:,:-2]-q[:,2:],occ[:,1:-1],0)
    count=0
    for i in range(1,L-1):
        src=np.flatnonzero((occ[:,i]==1)&(occ[:,i+1]==0))
        target=src+(1<<(i-1))
        assert (q[target]==(q[src]-(s<=i))%47).all()
        count+=len(src)
    return count


def jacobi():
    """First and second jets of the lapse at one point after the common-zero rule."""
    # 3 gradients followed by 6 independent Hessian entries in 3D.
    # A maps jets to shifts. Jacobi(1,f,g) says A(f).dg=A(g).df.
    jets=sy.eye(9)
    As=sy.Matrix(3,9,sy.symbols('a:27'))
    constraints=[]
    for i,j in combinations(range(9),2):
        u=jets[:,i];v=jets[:,j]
        constraints.append((As*u).dot(v[:3,:])- (As*v).dot(u[:3,:]))
    mat,_=sy.linear_eq_to_matrix(constraints,list(As))
    assert mat.rank()==21
    for v in mat.nullspace():
        arr=v.reshape(3,9)
        assert arr[:,:3].is_symmetric() and arr[:,3:]==sy.zeros(3,6)
    # Check full normal Jacobi's normal part on random lapses.
    rng=np.random.default_rng(234)
    for _ in range(100):
        g=rng.normal(size=(3,3));beta=g+g.T
        x=rng.normal(size=(3,4))
        def term(f,g,h):return h[1:]@beta@(f[0]*g[1:]-g[0]*f[1:])
        close(sum(term(*np.roll(x,s,axis=0)) for s in range(3)),0)
    return dict(unknown=27,rank=21,nullity=6)

def anisotropic():
    """No rotational invariance imposed. Solve for all 36 contact coefficients."""
    pairs=list(combinations_with_replacement(range(3),2))
    k=sy.symbols('k:3')
    m=sy.Matrix(6,6,sy.symbols('m:36'))
    def idx(i,j):return pairs.index(tuple(sorted((i,j))))
    equations=[]
    for t in range(3):
        poly=sum(k[i]*k[j]*k[l]*m[idx(i,j),idx(t,l)]
                 for i,j,l in product(range(3),repeat=3))
        equations.extend(sy.Poly(poly,*k).coeffs())
    mat,_=sy.linear_eq_to_matrix(equations,list(m))
    assert mat.shape==(30,36) and mat.rank()==30
    assert all(v.reshape(6,6).is_symmetric() for v in mat.nullspace())
    z=sy.symbols('z:6')
    B=sy.Matrix(3,3,lambda i,j:z[idx(i,j)])
    eps=sy.LeviCivita
    def component(i,j,m,n):
        return -sum((eps(i,m,x)*eps(j,n,y)+eps(i,n,x)*eps(j,m,y))*B[x,y]/2
                    for x,y in product(range(3),repeat=2))
    T=sy.Matrix(6,6,lambda a,b:component(*pairs[a],*pairs[b]))
    J=T.reshape(36,1).jacobian(z)
    assert J.rank()==6 and mat*J==sy.zeros(30,6)
    # Turn tensor components into a map, counting both off-diagonal entries.
    weight=sy.diag(*[1 if i==j else 2 for i,j in pairs])
    endo=T*weight
    assert sy.expand(endo.det()+2*B.det()**2)==0
    dilation=sy.Matrix([int(i==j) for i,j in pairs])
    assert endo*dilation==sy.Matrix([(B-sy.eye(3)*B.trace())[i,j] for i,j in pairs])
    # Normalization of the weak-field kinetic term for M=-(I - delta delta).
    ident=sy.eye(6)
    C=-(ident-dilation*dilation.T)
    L=2*ident-dilation*dilation.T
    assert C*L==-2*ident
    return dict(unknown=36,rank=30,free=6,det='-2 det(B)^2')

def six_directions():
    """Recover B from pure dilation probes in a clock-orthonormal frame."""
    pairs=[(0,1),(0,2),(1,2)]
    nodes=list(np.eye(3))+[(np.eye(3)[i]+np.eye(3)[j])/np.sqrt(2) for i,j in pairs]
    def predict(B):
        return np.array([v@B@v-np.trace(B) for v in nodes])
    def decode(y):
        B=np.diag(y[:3]-.5*sum(y[:3]))
        for (i,j),t in zip(pairs,y[3:]):B[i,j]=B[j,i]=t-.5*(y[i]+y[j])
        return B
    rng=np.random.default_rng(173)
    for _ in range(100):
        m=rng.normal(size=(3,3))
        close(decode(predict(m+m.T)),m+m.T)
    close(decode(np.ones(6)),np.eye(3)*(-.5))
    # Convexity makes the 64 corners sufficient. Max spectral norm is attained
    # with all axial errors +1 and the three diagonal-direction errors -1.
    best=max(op(decode(np.array(s,dtype=float))) for s in product((-1,1),repeat=6))
    close(best,4.5)
    # Certify the sharp constant independently with exact integer principal minors.
    for y in product((-1,1),repeat=6):
        scaled=sy.diag(*[2*y[i]-sum(y[:3]) for i in range(3)])
        for (i,j),t in zip(pairs,y[3:]):
            scaled[i,j]=scaled[j,i]=2*t-y[i]-y[j]
        for sign in [-1,1]:
            cert=9*sy.eye(3)+sign*scaled
            for r in [1,2,3]:
                for idx in combinations(range(3),r):
                    assert cert.extract(idx,idx).det()>=0
    assert (9*sy.eye(3)+sy.Matrix([[-1,-4,-4],[-4,-1,-4],[-4,-4,-1]])).det()==0
    return dict(samples=6,boxes=64,amplification=best)

def fluxes():
    """Test the rotationally invariant leading contact tensor in 3 spatial dimensions."""
    I3=np.eye(3)
    p0=I3/np.sqrt(3)
    basis=[p0,np.diag([1.,-1.,0])/np.sqrt(2),np.diag([1.,1.,-2.])/np.sqrt(6)]
    for i,j in combinations(range(3),2):
        b=np.zeros((3,3));b[i,j]=b[j,i]=1/np.sqrt(2)
        basis.append(b)
    b=np.array(basis);close(np.einsum('aij,bij->ab',b,b),np.eye(6))
    # a=1 and b_coefficient=-1 in I_sym + b_coefficient delta tensor delta
    M=np.eye(6)-np.outer(b.trace(axis1=1,axis2=2),b.trace(axis1=1,axis2=2))
    close(M,np.diag([-2,1,1,1,1,1]))
    rng=np.random.default_rng(18)
    for _ in range(100):
        n=rng.normal(size=3);n=n/np.linalg.norm(n)
        e=b@n
        scalar=e@n
        close(scalar@M@e,0)
        close(scalar@e,n)
        # h -> curvature and p -> momentum. Null gauge reduction at nonzero k.
        c=scalar@M
        d=e.T
        close(d@c,0)
        assert np.linalg.matrix_rank(np.vstack([d,c]))==4
        # 6 symmetric components minus 3 longitudinal directions and one scalar.
        _,_,v=np.linalg.svd(np.vstack([d,c]))
        for pol in v[4:]:
            tensor=np.einsum('a,aij->ij',pol,b)
            close(tensor@n,0);close(np.trace(tensor),0)
    for t in np.linspace(0,2*pi,27):
        rot=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
        close(rot@b[1]@rot.T,np.cos(2*t)*b[1]+np.sin(2*t)*b[3])
    # Collective fluctuations of m encoded cells in the spin-m/2 sector.
    # The quantization axis is Y. In this basis Z and X are 2J_x and 2J_y.
    errors=[]
    for m in [4,8,16,32,64,128,256]:
        r=np.arange(1,m+1)
        up=np.diag(np.sqrt(r*(m-r+1)),1)
        a=(up+up.T)/np.sqrt(2*m)
        b1=-1j*(up-up.T)/np.sqrt(2*m)
        exact=np.diag(1-2*np.arange(m+1)/m)
        close(com(a,b1),1j*exact)
        cutoff=2
        err=op((com(a,b1)/1j-np.eye(m+1))[:cutoff+1,:cutoff+1])
        close(err,2*cutoff/m)
        errors.append([m,err])
    return dict(eigenvalues=np.linalg.eigvalsh(M),polarizations=2,fluctuation=errors)

def adm():
    """Symbolic ADM cross-term and independent periodic off-shell checks."""
    dim,lam,alpha,beta=sy.symbols('d l a b')
    # (pi^ij-lambda q^ij pi)(Nabla_i Nabla_j N - q_ij Delta N)
    z=-1-lam+dim*lam
    solution=sy.solve(z,lam)[0]
    assert sy.simplify(solution-1/(dim-1))==0
    x=sy.symbols('x',real=True);N=sy.Integer(1);M=sy.cos(x)
    # Flat three-torus, yy momentum cos x (other entries zero); transverse volume 1.
    lhs=2*alpha*beta*sy.integrate(z.subs(dim,3)*sy.cos(x)*sy.diff(M,x,2),(x,0,2*sy.pi))
    assert sy.simplify(lhs-2*sy.pi*alpha*beta*(1-2*lam))==0
    # Compare functional-derivative bracket to vector generator + trace residual.
    t=np.arange(256)*2*pi/256; dvol=2*pi/len(t)
    n=1+.4*np.cos(t); m=np.cos(2*t)-.2*np.sin(t)
    dn=-.4*np.sin(t);dm=-2*np.sin(2*t)-.2*np.cos(t)
    ddn=-.4*np.cos(t);ddm=-4*np.cos(2*t)+.2*np.sin(t)
    px,py,pz=np.cos(2*t),np.sin(t),np.cos(t)
    dx=-2*np.sin(2*t); dtrace=dx+np.cos(t)-np.sin(t)
    W=n*dm-m*dn
    for l in [0,.3,.5,.9,1]:
        direct=2*dvol*np.sum((px+(2*l-1)*(px+py+pz))*(n*ddm-m*ddn))
        vector=-2*dvol*np.sum(W*dx)
        defect=2*(1-2*l)*dvol*np.sum(W*dtrace)
        close(direct,vector+defect)
    # Nonlinear scalar: closure neither fixes propagation nor forbids noncanonical matter.
    u,s=sy.symbols('u s',real=True,positive=True)
    fs=[(u**2+s)/2,sy.sqrt((1+u**2)*(1+s))-1]
    speeds=[]
    for f in fs:
        assert sy.simplify(2*sy.diff(f,u)*sy.diff(f,s)-u)==0
        c2=sy.simplify((2*sy.diff(f,s)*sy.diff(f,u,2)).subs(s,0))
        speeds.append(float(sy.sqrt(c2).subs(u,1)))
    close(speeds,[1.,1/np.sqrt(2)])
    # Ordinary diffeomorphism-covariant embedding of a massless scalar on a line.
    # Kinematic normal brackets give the induced inverse metric, no gravitational mode.
    # Spacelike curve X=(T(x),x) with T'=v, n=(1,v)/sqrt(1-v^2).
    r,u0,N0,dN,M0,dM=sy.symbols('r u0 N0 dN M0 dM',real=True)
    L=sy.sqrt(1-r*r)
    normal=sy.Matrix([1,r])/L
    tangent=sy.Matrix([r,1])
    eta=sy.diag(-1,1)
    # delta_M n^a = dM tangent^a/q, hence delta_M(delta_N X)-delta_N(delta_M X).
    def new_normal_rate(Nval,d):
        dXprime=d*normal+Nval*normal.diff(r)*u0
        return -sy.simplify((normal.T*eta*dXprime)[0])*tangent/(1-r*r)
    shift=N0*new_normal_rate(M0,dM)-M0*new_normal_rate(N0,dN)
    assert sy.simplify(shift-(N0*dM-M0*dN)*tangent/(1-r*r))==sy.zeros(2,1)
    return dict(trace=str(solution),witness=str(lhs),speed=speeds)

def boost_test():
    """A finite positive edge charge cannot dilate a nonzero Hermitian translation."""
    K=np.log(3)/(2*pi)*np.diag([0.,1.])
    T=(I+X)/2
    err=op(1j*com(K,T)-T)
    assert err>=op(T)-1e-12
    close(expm(-1j*4*pi**2/np.log(3)*K),I)
    rng=np.random.default_rng(177)
    for d in [2,4,8,16]:
        for _ in range(25):
            k,t=rng.normal(size=(2,d,d))+1j*rng.normal(size=(2,d,d))
            k,t=k+dag(k),t+dag(t)
            vals,vecs=np.linalg.eigh(t)
            idx=np.argmax(abs(vals))
            defect=1j*com(k,t)-t
            close(avg(vecs[:,idx],defect),-vals[idx])
            assert op(defect)>=op(t)-1e-10
    # A deliberately engineered dilation on log-momentum samples.
    # In the logical Fourier basis K is the signed sum of positive cell projectors.
    packets=[]
    for m in [4,5,6,7]:
        n=2**m
        x=np.linspace(-8,8,n,endpoint=False)
        bits=[(np.arange(n)>>j)&1 for j in range(m)]
        pos=sum(2**j*bits[j] for j in range(m-1))
        neg=2**(m-1)*bits[-1]
        k=(2*pi/16)*(pos-neg)
        close(k,2*pi*np.fft.fftfreq(n,d=16/n))
        fourier=np.fft.fft(np.eye(n),axis=0,norm='ortho')
        kx=dag(fourier)@(k[:,None]*fourier)
        tx=np.diag(np.exp(x))
        psi=np.exp(-x*x/2)
        psi=psi/np.linalg.norm(psi)
        defect=1j*com(kx,tx)-tx
        packet=float(np.linalg.norm(defect@psi)/np.linalg.norm(tx@psi))
        uniform=op(defect)/op(tx)
        assert uniform>=1
        if n==64:assert packet<1e-8
        packets.append([n,packet,uniform])
    return dict(edgeError=err,period=4*pi**2/np.log(3),packets=packets)

def boundary_test():
    # Scalar trace is the only rotation-invariant linear response.
    # Check the corresponding statement for a symmetric 3x3 tensor.
    z=sy.symbols('x:6')
    L=sy.Matrix([[z[0],z[3],z[4]],[z[3],z[1],z[5]],[z[4],z[5],z[2]]])
    eq=[]
    for i,j in combinations(range(3),2):
        R=sy.zeros(3);R[i,j]=1;R[j,i]=-1
        eq+=list(R*L-L*R)
    mat,_=sy.linear_eq_to_matrix(eq,z)
    assert mat.rank()==5
    # Ten unit timelike directions recover the ten independent tensor components.
    vv=[np.zeros(3)]+[sgn*.3*np.eye(3)[i] for i in range(3) for sgn in [-1,1]]
    vv += [.25*(np.eye(3)[i]+np.eye(3)[j]) for i,j in combinations(range(3),2)]
    uu=[np.r_[1,v]/np.sqrt(1-v@v) for v in vv]
    P=np.array([[u[i]*u[j]*(1+(i!=j)) for i in range(4) for j in range(i,4)] for u in uu])
    assert np.linalg.matrix_rank(P)==10
    return dict(isotropic=1,tensorRank=10)

def run():
    params,V,rails=cell()
    tests=dict(cell=params,chain=chain(V,rails),dress=dipole_hops(),jacobi=jacobi(),
               shape=anisotropic(),directions=six_directions(),contact=fluxes(),closure=adm(),boost=boost_test(),geometry=boundary_test())
    print('Four spins:',{k:v for k,v in params.items() if k!='series'})
    print('Encoded matter chain:',{k:v for k,v in tests['chain'].items() if k!='curve'})
    for k in ['dress','jacobi','shape','directions','contact','closure','boost','geometry']:print(k,tests[k])
    print('All numerical and symbolic checks passed.')
    return tests

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--json',metavar='PATH')
    args=p.parse_args()
    tests=run()
    if args.json:
        with open(args.json,'w',encoding='utf-8') as f:
            json.dump(tests,f,default=lambda a:a.tolist(),allow_nan=False)

