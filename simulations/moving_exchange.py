"""T97. An internally reacting port in the T96 ring. Exact rational rank
tests plus full 384-state propagation, keeping the terminal counter and field.
"""
import numpy as np
import sympy as sp
from current_witness import loaded, ready, moments, pair, stationary, path_weight, F, gain, I, kron, probe
from return_clock import project, freeze_probability


def storage(e,j,k):
    return np.array([[e,j,0],[j,e,k],[0,k,2*e]],dtype=float)


def exact():
    # tenth/hundredth units. Entries of V are independent parameters.
    e,j,k=sp.symbols('e j k', nonzero=True)
    a,b,c,r,s=sp.symbols('a b c r s')
    h=sp.Matrix([[e,j,0],[j,e,k],[0,k,2*e]])
    V=sp.Matrix([[a,r,0],[r,b,s],[0,s,c]])
    comm=h*V-V*h
    eqs=[comm[i,l] for i,l in [(0,1),(1,2),(0,2)]]
    assert sp.solve(eqs+[c-a-b], [b,c,r,s], dict=True)==[{b:a,c:2*a,r:a*j/e,s:a*k/e}]
    print('independent commutator conditions',eqs)
    for extra in [[],[c-a-b]]:
        M=sp.linear_eq_to_matrix(eqs+extra,[a,b,c,r,s])[0]
        assert M.rank()==3+len(extra)
        print('source dimension',5-M.rank())
    # Dropping the reaction removes one unknown but only leaves one condition.
    M=sp.linear_eq_to_matrix([p.subs({k:0,s:0,c:a+b}) for p in eqs],[a,b,r])[0]
    assert M.rank()==1


def diagnostics(H,A,L,w):
    # Freeze at rate 1. Every vector below is an input at the launch slot.
    E,Q=np.linalg.eigh(H)
    amp=Q.T@w
    rho=project(amp)/(1+1j*(E[:,None]-E[None,:]))
    D=Q@rho@Q.T
    assert abs(np.trace(D)-1)<1.e-12
    assert abs(np.trace(D@H)-np.vdot(w,H@w))<1.e-11
    n=len(H)//(16*len(L))
    prob=np.diag(D).real.reshape(len(L),16,n).sum(axis=1)
    assert prob.min()>-1.e-12
    p=prob[4] if len(L)>1 else prob[0]
    # Detector is the opposite T93 spin, or equivalently a calibrated field Z.
    read=probe.mean()+.5*(probe[0]-probe[1])*np.trace(A@D).real
    return np.r_[p.sum(),p,p.sum() and p[1]/p.sum(),read]


def run():
    exact()
    h=storage(.70,.175,.14)
    V=gain*h
    bare=np.diag(np.diag(V))
    for law,source in [('complete',V),('count only',bare),('offset',V+.08*I(3))]:
        H,A,L=loaded(h,source,held=True)
        w,_=pair(1,3,0,2)
        a=moments(H,A,w)[7]
        sq=stationary(H,A,w)[0]
        print('held A/AB',law,'D7 and stationary square',a,sq)
        assert abs(a-8*F*path_weight(L)*(h@source-source@h)[0,2])<1.e-8
        # D7 can vanish for one pair even when later coefficients detect it.
        assert (sq>1.e-9)==(law=="count only")
        # Bare V loses the direct reaction energy. The adjacent 1,2 test sees it.
        w,_=pair(1,3,1,2)
        a=moments(H,A,w)[7]
        sq=stationary(H,A,w)[0]
        print('held B/AB',law,'D7 and stationary square',a,sq)
        assert abs(a-8*F*path_weight(L)*(h@source-source@h)[1,2])<1.e-8
        assert (sq>1.e-9)==(law=='count only')
    print('target hop_gain load, ready mean, terminal, A B AB, B given terminal, unconditional remote m')
    values=[]
    for target in (1,2):
        for hop,load in [(0.,0.),(gain,0.),(0.,1.)]:
            H,A,L=loaded(h,V,target=target,hop_gain=hop,load=load)
            w=ready(8,I(3)[0])
            y=diagnostics(H,A,L,w)
            values.append(y)
            print(target,hop,load,np.vdot(w,H@w),y)
            assert 0<y[2]<y[0]<.15 and y[3]>0
            # Equal *full* energy distributions and zero conjugate signal
            # survive arbitrary storage-independent couplings of rail work.
            u,v=pair(8,3)
            assert abs(freeze_probability(H,u,A,1.)-freeze_probability(H,v,A,1.))<1.e-11
    assert .0000618 < values[4][0]-values[3][0] < .0000620
    assert abs(values[4][-1]-values[3][-1])>.0001
    # Equal-energy Rabi bit, no field or reaction. Compare the independent T95 timer.
    from return_clock import timed_return
    m=.70*I(2)+.175*np.array([[0,1],[1,0]])
    H,A,L=loaded(m,0*m)
    y=diagnostics(H,A,L,ready(8,I(2)[0]))
    assert np.max(abs(y[[0,2,3]]-timed_return(L,4)[[0,2,3]]))<1.e-12
    print('return Rabi blank',y)

if __name__=='__main__':
    run()
