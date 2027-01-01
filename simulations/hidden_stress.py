"""T93. A quantum compliance test in the same four-counter ring.
Energy-difference response in all three one-excitation sectors, including
virtual excitations. No Born-Oppenheimer truncation. Fixed seed for eigsh.
"""
from scipy.optimize import brentq
import numpy as np
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import eigsh
from relational_faces import X,Z,TAU,EDGES,GAPS

OMEGA=2.4
RING=.45
N=4
B=np.array([e[2] for e in EDGES])
IDX=[0,0,0,1,2,3]
ALPHA=np.sqrt(1-B*B)
SENSOR=2
PAIRS=[(i,(i+1)%N) for i in range(N)]


def op(M,i,n):
    return kron(eye(2**i),kron(csr_matrix(M),eye(2**(n-i-1))),format='csr')


def field(n,k):
    xx=[op(X,i,n) for i in range(N)]
    zz=[op(Z,i,n) for i in range(N)]
    H=-.5*OMEGA*sum(xx)-k*sum(zz[i]@zz[j] for i,j in PAIRS)
    return H,zz


def susceptibility(k):
    H,zz=field(N,k)
    E,V=np.linalg.eigh(H.toarray())
    amplitudes=np.array([V[:,1:].T@(z@V[:,0]) for z in zz])
    chi=2*(amplitudes/(E[1:]-E[0]))@amplitudes.T
    assert E[1]-E[0]>GAPS[2]
    return E[0],chi


HEAD=np.diag([0.,1.])
DILATION=np.eye(2)
ROTATION=np.array([[1.,-.5],[.5,1.]])


class Ring:
    def __init__(self,k=RING,M=HEAD,gaps=GAPS):
        self.M=M
        self.gaps=gaps
        self.E0,self.chi=susceptibility(k)
        n=N+len(IDX)
        self.H,self.z=field(n,k)
        self.xs=[op(X,i+N,n) for i in range(len(IDX))]
        self.zs=[op(Z,i+N,n) for i in range(len(IDX))]
        self.V=csr_matrix(self.H.shape)
        for d,e,x,z in zip(gaps,IDX,self.xs,self.zs):
            self.H-=.5*d*(ALPHA[e]*x+B[e]*z)
            p,q=M@np.array([ALPHA[e],B[e]])
            self.V-=.5*d*(self.z[e]@(p*x+q*z))
        self.row=IDX.index(SENSOR)
        self.v0=np.random.default_rng(93093).normal(size=2**n)
        self.blank=None

    def solve(self,g):
        H=self.H+g*self.V
        E,V=eigsh(H,k=5,which='SA',v0=self.v0,tol=1.e-13)
        error=np.linalg.norm(H@V-V*E,axis=0).max()
        assert error<1.e-10 and np.diff(E).min()>.05
        if g==0:
            assert np.max(abs(E[1:4]-self.E0+.5*GAPS.sum()-GAPS[:3]))<1.e-10
            self.blank=V[:,1:4]
        # Verify the excited eigenstates stay near the initial branches.
        F=V[:,1:4]
        assert np.min(abs(np.diag(F.T@self.blank)))>.95
        def expect(A):
            return np.diag(F.T@(A@F))
        m=expect(self.zs[self.row])
        strain=expect(self.z[SENSOR])
        # Leg i changes by 2 marks out of 6, preserving its incoming sign.
        # j changes by 1. All frozen eigenvectors use the same local gauges.
        Xs=self.xs
        def move(h):
            out=F.astype(complex)
            for x,z,e in zip(Xs,self.zs,IDX):
                i,j,_=EDGES[e]
                if h[j]%2:
                    out=x@out
                angle=TAU*h[i]/12
                out=np.cos(angle)*out-1j*np.sin(angle)*(z@out)
            return out
        x=np.zeros(4,dtype=int)
        a,b=x.copy(),x.copy()
        i,j,_=EDGES[SENSOR]
        a[i],b[j]=2,1
        loop=np.ones(3,complex)
        distances=[]
        states=[move(h) for h in (x,a,a+b,b)]
        for u,v in zip(states,states[1:]+states[:1]):
            leg=np.diag(v.conj().T@u)
            distances.append(abs(leg))
            loop*=leg
        phase=np.angle(loop)
        assert np.min(abs(loop))>1.e-4
        assert np.max(abs(np.tan(phase/2)/np.sqrt(3)-m))<1.e-12
        # Successful arms end with the same recoil. Compute their full
        # stop frequencies, with an independent sigma_y calibration.
        success=distances[0]**2*distances[1]**2
        assert max(abs(success-abs(loop)))<1.e-11
        minus=success*np.sin(phase/2)**2
        if g==.12:
            print("stop-conditioned accepted, minus, rejected",success,minus,1-success)
            print("response per exact sector energy change",np.diff(m)/(g*g*np.diff(E[1:4])))
        return E[1:4],strain,m,phase,error

    def run(self):
        E,_,m,_,_=self.solve(0.)
        assert np.max(abs(m-B[SENSOR]))<1.e-11
        n=np.stack([ALPHA,B])
        gains=(n*(self.M@n)).sum(axis=0)
        rotation=(self.M@n)[1]-B*gains
        print("strain matrix, source gains, readout slopes",self.M,gains,rotation)
        eta=-self.chi[SENSOR,0]*gains[0]
        theory=eta*rotation[SENSOR]
        print('chi column, response of strain and remote polarization per load',self.chi[:,0],eta,theory)
        print('g, sector energies, m, phase, adjacent susceptibilities, max residual')
        responses=[]
        field_slopes=[]
        for g in (.12,.08,.04,.02,.01,.005):
            e,z,m,phi,res=self.solve(g)
            slope=np.diff(m)/(g*g*np.diff(E))
            responses.append(slope)
            print(g,e,m,phi,slope,res)
            if abs(theory)<1.e-12:
                assert max(abs(slope))<5.e-10
            if g==.08:
                em,zm,mm,pm,_=self.solve(-g)
                assert max(abs(zm+z))<1.e-11 and max(abs(mm-m))<1.e-11
                assert max(abs(em-e))<1.e-11 and max(abs(pm-phi))<1.e-11
            field_slopes.append(np.diff(z)/(g*np.diff(E)))
            if g==.005:
                field_est=(4*field_slopes[-1]-field_slopes[-2])/3
                print("strain estimate, error",field_est,max(abs(field_est-eta)))
                assert max(abs(field_est-eta))<1.e-6
        estimate=(4*responses[-1]-responses[-2])/3
        print('extrapolation and max deviation',estimate,max(abs(estimate-theory)))
        assert max(abs(estimate-theory))<1.e-7
        if abs(theory)>1.e-6:
            assert abs(np.diff(responses[0])[0])>1.e-7


def transport(obj,g):
    # Polar factor of I+g*z*M, for M=I+omega*J. Modify ONLY the field
    # hopping term. The probe and the conditional spin operators stay fixed.
    I=eye(obj.H.shape[0],format='csr')
    U=I
    H=obj.H+g*obj.V
    for e in range(N):
        for z in (-1,1):
            angle=np.arctan2(z*g*.5,1+g*z)
            # (a,b) -> (a cos-b sin, b cos+a sin), physical rotation -angle about Y
            W=I
            for t,k in enumerate(IDX):
                if k==e:
                    W=(np.cos(angle/2)*I+np.sin(angle/2)*(obj.zs[t]@obj.xs[t]))@W
            U=(I+.5*(I+z*obj.z[e])@(W-I))@U
    kinetic=-.5*OMEGA*sum(op(X,e,N+len(IDX)) for e in range(N))
    return H-kinetic+U@kinetic@U.T


def ground(g,source,M=ROTATION,k=RING,dressed=False):
    # Two selectable source materials, identical sensor and physical field.
    gaps=np.r_[source,GAPS[3:]]
    obj=Ring(k,M,gaps)
    H=transport(obj,g) if dressed else obj.H+g*obj.V
    ev,V=eigsh(H,k=2,which='SA',v0=obj.v0,tol=1.e-13)
    v=V[:,0]
    assert np.linalg.norm(H@v-ev[0]*v)<1e-10 and ev[1]-ev[0]>.1
    result=np.array([ev[0],v@(obj.z[SENSOR]@v),v@(obj.zs[obj.row]@v)])
    if dressed:
        # Independently reduce to just four strain qubits.
        fieldH,zz=field(N,k)
        energies=-.5*np.array([sum(gaps[np.array(IDX)==j]) for j in range(N)])
        c=np.hypot(1+g*np.array([-1.,1.]),.5*g)
        Hred=fieldH.toarray()+np.eye(2**N)*c.mean()*energies.sum()
        Hred+=.5*(c[1]-c[0])*sum(e*z.toarray() for e,z in zip(energies,zz))
        val,w=np.linalg.eigh(Hred)
        level=w[:,0]@(zz[SENSOR]@w[:,0])
        m=(B[SENSOR]*(1+g*np.array([-1.,1.]))+.5*g*ALPHA[SENSOR]*np.array([-1.,1.]))/c
        expected=[val[0],level,m.mean()+.5*(m[1]-m[0])*level]
        assert np.max(abs(result-expected))<1e-11
    return result


def matched(g,M=ROTATION,k=RING):
    A=ground(g,GAPS[:3],M,k)
    def difference(last):
        return ground(g,[.2,.9,last],M,k)-A
    last=brentq(lambda u:difference(u)[0],.95,1.1,xtol=2.e-13)
    diff=difference(last)
    print('matched g k last gap, state A, differences B-A',g,k,last,A,diff)
    assert abs(diff[0])<1.e-11
    if k and g and M is ROTATION:
        assert abs(diff[2])>1.e-10
    else:
        assert abs(diff[2])<1.e-11
    return diff[2]


if __name__=='__main__':
    np.set_printoptions(precision=11)
    Ring().run()
    Ring(0.).run()
    Ring(M=DILATION).run()
    Ring(M=ROTATION).run()

    for g in (0.,.04,.08,.12):
        matched(g)
    matched(.12,k=0.)
    matched(.12,M=DILATION)


    A=GAPS[:3]
    Bmat=np.array([.2,.9,1.])
    for dressed in (False,True):
        def trial(t):
            return ground(.12,(1-t)*A+t*Bmat,dressed=dressed)
        left,mid,right=map(trial,(0.,.5,1.))
        lift=mid[0]-.5*(left[0]+right[0])
        print('dressed, midpoint excess, left values, endpoint difference',
              dressed,lift,left,right-left)
        if dressed:
            assert max(abs(right-left))<1e-11
            assert abs(lift)<1e-11
            extra=ground(.12,A+[.26,0.,0.],dressed=True)-left
            print('co-transported sensor change with additional gap',extra)
            assert abs(extra[2])>1e-5
        else:
            assert lift>1e-6
