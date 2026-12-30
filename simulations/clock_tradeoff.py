"""T16. Fixed-rate, two-state clock on a branched transverse Ising tree.

Time-independent Hamiltonian. No rotating-wave approximation in simulation.
Use python check.py clock_tradeoff. Imports share the clock/source conventions.
"""
import numpy as np
from scipy.linalg import eigh

from autonomous_clock import E, I, X, Z, at, kron, near, norm, one, pi, zero


def test_star():
    n = 4
    d = 2**n
    H = sum(at(n, j, X) for j in range(n)) + sum(
        at(n, 0, Z)@at(n, j, Z) for j in range(1, n))
    S = at(n, 1, Z)
    energies, states = eigh(H)
    ground, top = states[:, [0]], states[:, [-1]]
    gaps = energies-energies[0]
    weights = (states.T@S@ground).ravel()**2
    near(gaps**2@weights, 4)
    near(gaps**4@weights, 32)
    # Choose the strongest line above 2, grouping degenerate final vectors.
    lines = [(weights[abs(gaps-w)<1e-9].sum(), w) for w in gaps if w > 2+1e-9]
    strength, b = max(lines)
    alpha = np.sqrt(strength)
    chi = states[:, abs(gaps-b)<1e-9]
    raised = chi@(chi.T@S@ground)/alpha
    near(norm(raised), 1)
    near(H@raised, (energies[0]+b)*raised)
    omega = 0.25
    C = omega*kron(X, np.eye(d*4))
    K = b*kron(np.eye(2*d), E, I)
    source = kron(I, H, I, I)
    M = kron(np.eye(2*d), I, E)
    V = kron(E, S, X, X)
    free = C+source+K
    f, basis = eigh(free)
    delta = f[:, None]-f
    control = basis.T@V@basis
    active = (abs(control)>1e-9) & (abs(delta)>1e-9)
    detuning = np.min(abs(delta[active]))
    assert detuning > 1e-4
    avg = basis@((abs(delta)<1e-9)*control)@basis.T
    start = kron(zero, ground, one, zero)
    signal = kron(zero, raised, zero, one)
    dark = kron(zero, top, one, zero)
    near(avg@start, alpha/2*signal)
    near(avg@signal, alpha/2*start)
    near(avg@dark, 0)
    near(V@start, 0)
    print(f"Star: b={b:.10f}, alpha={alpha:.10f}, min active detuning={detuning:.6g}")
    print("cycles   g          miss      falseHit    resetFail   delta/g    gain        dC         meanV")

    def mean(psi, O):
        return np.vdot(psi, O@psi).real

    for m in (8, 16, 32, 64, 128, 256, 512, 1024):
        g = omega/(alpha*m)
        T = m*pi/omega
        G = free + g*V
        vals, U = eigh(G)
        prepared = np.hstack([start, dark])
        out = U@(np.exp(-1j*T*vals)[:, None]*(U.T@prepared))
        bright, cold = out[:, [0]], out[:, [1]]
        near((M+K/b)@out, out)
        miss = norm(bright-M@bright)**2
        false = norm(M@cold)**2
        leak = norm(bright[d*4:])
        gain = mean(bright, source)-energies[0]
        dc = mean(bright, C)
        v = g*mean(bright, V)
        near(gain-b*(1-miss)+dc+v, 0)
        assert abs(v) <= g*leak**2+1e-10
        # Necessary second-moment inequality in the lower bound.
        residual = norm((source[:4*d, :4*d]+K[:4*d, :4*d] -
                         (energies[0]+b)*np.eye(4*d))@bright[:4*d])
        assert residual**2 <= 4*omega*residual*leak + 2*omega*g*leak+1e-10
        print(f"{m:5d} {g:.8f} {miss:11.4g} {false:11.4g} {leak**2:11.4g} "
              f"{leak/g:9.5f} {gain:11.8f} {dc:11.3g} {v:11.3g}")
    assert max(miss, false, leak**2) < 1e-4
    # The primitive bound can be very conservative. No fit to the data.
    assert norm(V@signal) < 1e-10
    print(f"Last run: runtime={T:.6f}, integrated coupling={T*g:.6f}")


if __name__ == "__main__":
    test_star()
