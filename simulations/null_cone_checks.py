"""Null cone research note. Run with Python 3.10+, NumPy, SciPy and SymPy.
All numerical data are synthetic. The code tests algebra and conditional
predictions, not the physical hypotheses themselves. Units set c = 1.
"""
import numpy as np
import sympy as sy
from scipy.integrate import solve_ivp
from scipy.stats import f
from scipy.linalg import expm

check = np.testing.assert_allclose

def covariance():
    # Local jet test. X_f phi=f phi', X_f A=f A', X_f k=f k'+f' k+f''.
    u = sy.Symbol("u")
    A, phi, k, h, w = [sy.Function(x)(u) for x in ("A","phi","k","h","w")]
    D = lambda x: sy.diff(x,u)
    a,b,c = sy.symbols("a b c")
    # One polarization Q=diag(exp(2h),exp(-2h)). tr[(Q^-1 Q')^2]=8h'^2.
    C = a*(D(D(A))-k*D(A)) - b*D(A)**2/A + 8*c*A*D(h)**2 + A*D(phi)**2
    def variation(expr):
        res=0
        for field in (A,phi,k,h):
            d = w*D(field)
            if field == k:
                d += D(w)*k+D(D(w))
            for j in range(3):
                res += sy.diff(expr,sy.diff(field,u,j))*sy.diff(d,u,j)
        return res
    assert sy.simplify(variation(C)-w*D(C)-2*D(w)*C)==0
    # Direct check of the anomalous part of the potential's transformation.
    dA,dh,dp=[sy.Function(x)(u) for x in ("dA","dh","dp")]
    P=-(a*k+b*D(A)/A)*dA+8*c*A*D(h)*dh+A*D(phi)*dp
    LP=variation(P)+sum(sy.diff(P,z)*w*D(z) for z in (dA,dh,dp))
    assert sy.simplify(LP-D(w*P)+a*D(D(w))*dA)==0
    # Nonminimal F(phi) challenge to uniqueness.
    F=sy.Function('F')(phi)
    alt=a*(D(D(A*F))-k*D(A*F))-b*F*D(A)**2/A-2*a*D(F)*D(A)+8*c*A*F*D(h)**2+A*D(phi)**2
    assert sy.simplify(alt-F*(C-A*D(phi)**2)-a*A*(D(D(F))-k*D(F))-A*D(phi)**2)==0
    # Tilt the affine normalization over a round flat cone.
    m,r0,x=sy.symbols("m r0 x",positive=True)
    v=r0+u*sy.exp(x)
    theta=m*sy.exp(x)/v
    omega=r0/v  # coefficient of the angular gradient of x
    assert sy.simplify(D(omega)+theta*omega-(m-1)/m*sy.diff(theta,x))==0
    print('Relabeling density, angular calibration, phase variation and nonminimal deformation verified.')

def optics():
    rng = np.random.default_rng(20261229)
    for m in (2,3,4,5):
        # J(0)=I, J'(0)=B, J''=0. Measure coefficients from synthetic beams.
        rows, targets = [], []
        for _ in range(60):
            B=rng.normal(size=(m,m))
            B=(B+B.T)/2
            theta=np.trace(B)
            shear=B-theta/m*np.eye(m)
            # A'' evaluated independently from det(I + u B).
            ev=np.linalg.eigvalsh(B)
            Add=2*sum(ev[j]*ev[k] for j in range(m) for k in range(j))
            rows.append([theta**2, -np.trace(shear@shear)])
            targets.append(Add)
        beta,gamma=np.linalg.lstsq(rows,targets,rcond=None)[0]
        check([beta,gamma],[(m-1)/m,1],atol=1e-11)
        print(f'Screen m={m}. b/a={beta:.8f}  4c/a={gamma:.8f}')
    dirs=[*np.eye(3),*(-np.eye(3))]+[(np.eye(3)[j]+np.eye(3)[k])/np.sqrt(2) for j in range(3) for k in range(j)]
    rows=[]
    for v in dirs:
        k=np.r_[1,v]
        rows.append([k[i]*k[j]*(1 if i==j else 2) for i in range(4) for j in range(i,4)])
    assert np.linalg.matrix_rank(rows)==9
    check(np.array(rows)@np.array([-1,0,0,0,1,0,0,1,0,1]),0,atol=1e-13)
    print('Nine directions reconstruct a symmetric tensor up to a metric multiple.')

def verify_records(J=2,eps=.05,ratio=4.,gamma=.001):
    # n independent Gaussian samples per observer. Equal priors. Per-probe
    # canonical scalar displacement costs gamma=4*pi*G*(Delta phi)^2.
    L=np.log(ratio)
    n=np.arange(1,1001)
    r=.5*np.log(f.isf(eps,n,n))
    xi=(r*r+J*n*gamma)/L
    i=xi.argmin()
    N=int(n[i])
    assert i<999 and J*1001*gamma/L>xi[i] # lower bound on all larger n
    exponent=xi[i]/L
    p=np.exp(-xi[i])
    affine_ratio=np.expm1((1+exponent)*L)/((1+exponent)*np.expm1(L))
    print(f'Best n={N} per verifier. r={r[i]:.6f}  Xi={xi[i]:.6f}')
    print(f'Final slope fraction={p:.6f}  affine interval ratio={affine_ratio:.6f}')
    # Integrate rho''=-(h_dot^2 + 4*pi*G * sum(phi_dot^2)) rho with
    # h, phi linear in log(v/v0), rho_S=1, initial rho'=1.
    def rhs(u,x):
        v,vp=x
        log_speed=vp/v
        return [vp,-v*((r[i]*log_speed/L)**2+J*N*gamma*(log_speed/L)**2)]
    def hit(u,x):return x[0]-1.
    hit.terminal=True
    sol=solve_ivp(rhs,[0,2*affine_ratio],[1/ratio,1.],events=hit,rtol=1e-11,atol=1e-13)
    check(sol.y_events[0][0][1],p,rtol=1e-9)
    check(sol.t_events[0][0]/(1-1/ratio),affine_ratio,rtol=1e-9)
    # The likelihood decision under the baseline is an F test.
    rng=np.random.default_rng(641)
    trials=300000
    x,y=rng.chisquare(N,size=(2,trials))
    err=np.mean(x>np.exp(2*r[i])*y)
    assert abs(err-eps)<6*np.sqrt(eps*(1-eps)/trials)
    print(f'Monte Carlo error, {trials} draws: {err:.5f}; exact {eps:.5f}')
    check(.5*np.log(f.isf(eps,1,1)),-np.log(np.tan(eps*np.pi/2)))

def matter():
    # Exchange dJ != 0 forces equality: two channels between 3 sectors.
    incidence=np.array([[1,-1,0],[0,1,-1]])
    assert np.linalg.matrix_rank(incidence)==2
    assert (incidence@np.ones(3)==0).all()
    # Normalized generators and two holonomies based at the same point.
    X=np.array([[0,1],[1,0]],complex)/2
    Z=np.diag([1.,-1.])/2
    check(np.trace(Z@Z),.5)
    def W(gen):
        U=expm(1j*np.pi*Z/2)
        V=expm(1j*np.pi*gen/2)
        return np.trace(U@V@U.conj().T@V.conj().T).real/2
    check([W(Z),W(X)],[1.,.5],atol=1e-12)
    print('Normalized trace of loop commutator: commuting 1, noncommuting example 0.5.')

if __name__=='__main__':
    covariance()
    optics()
    verify_records()
    matter()
    print('All checks passed.')
