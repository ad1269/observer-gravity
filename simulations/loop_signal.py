"""T32. Local error bound for amplification and explicit finite loop powers."""
import numpy as np
from scipy.linalg import expm
from slot_reference import X, Z, operators
from reader_history import source


def witness(L, moving):
    # Uniform over the two-component spinor at fixed envelope. This includes
    # every ideal spinor reached in the telescoping argument in T32.
    a = K = 1/L
    n = L**4
    radius = 4/np.sqrt(K)
    r = int(np.ceil(radius/a))+6
    x = a*np.arange(-r, r+1)
    packet = np.cos(np.pi*np.clip(x/radius, -1, 1)/2)**4 * np.exp(1j*x)
    packet[abs(x) >= radius] = 0
    packet /= np.linalg.norm(packet)
    win = np.lib.stride_tricks.sliding_window_view(np.pad(packet, 2), 5)
    A, B = [operators(a, n, 1., l, 0, moving=moving)['DQ'] for l in [K, -K]]
    target = (0 if moving else 1j)*X
    gram = np.zeros((2, 2), complex)
    # Tile rows to keep memory independent of the total length.
    for start in range(0, len(x), 128):
        block = slice(start, start+128)
        phase = np.exp(1j*K*x[block])
        def act(kernel):
            y = win[block]@kernel.reshape(64, 2, 5, 2).transpose(2, 0, 1, 3).reshape(5, -1)
            return y.reshape(len(phase), 64, 2, 2)
        phase = phase[:, None, None, None]
        diff = ((phase*act(A)-phase.conj()*act(B))/(2j*K)
                - packet[block, None, None, None]*target)
        V = diff.reshape(-1, 2)
        gram += V.conj().T@V/64
    return np.sqrt(np.linalg.eigvalsh(gram)[-1])


def small_powers():
    # Ideal gated evolution on a finite source. This checks the sign and
    # repeated-loop limit, independently of a history-clock transfer.
    _, probes, pairs = source()
    reps = 2**16
    delta = reps**(-0.5)
    for tag, A, B in pairs[-2:]:
        a, b = expm(-1j*delta*A), expm(-1j*delta*B)
        W = b.conj().T@a.conj().T@b@a
        exact = expm(A@B-B@A)
        out = np.linalg.matrix_power(W, reps)
        assert np.linalg.norm(out.conj().T@out-np.eye(len(A))) < 1e-9
        err = np.linalg.norm(out-exact, 2)
        assert err < .03
        print(tag, 'small-chain unit-time error', err,
              'Y', np.diag(probes.conj().T@out@probes).imag)


if __name__ == '__main__':
    small_powers()
    for L in (8, 16, 32, 64):
        b, d = (witness(L, moving) for moving in (False, True))
        lower = 1/np.sqrt(2)-np.pi*(b+d)/2
        print(f"L={L} residuals {b:.8g}, {d:.8g}, effective pointer separation >= {lower:.7g}")
    assert lower > .2 and d < .03
