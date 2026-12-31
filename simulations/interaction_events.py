"""P09d.3. Reversible contacts and a two-marker echo, exact arithmetic.

A tick is a scheduled layer, not a dynamical clock. Marker memories are
indexed in their own moving frames. A wire transports one register by a
permutation. No amplitude threshold, noise or continuum extrapolation.
"""
from fractions import Fraction as Fr
from itertools import combinations, product

import numpy as np

L = 73  # half cells, larger than the relative light travel in eight ticks
ticks = range(4, 13)
N = len(ticks)
W = N + 2  # activity, logical qubit, one blank meeting bit per tick
R1, L1, R2, L2 = range(4)
A, B = range(2)


def marker(t):
    # B reverses only after all signal processing is over.
    return (0, min(t, 24-t))


def echo(second_speed):
    u, v = Fr(0), Fr(1, 2)
    def factors(r, left):
        return (r-u)/(r-v), (v-left)/(u-left)
    p, q = factors(1, -1)
    h, k = factors(second_speed, -second_speed)
    return p*k/(q*h)


def run(second_speed, data):
    # Relative clock epochs are fixed by the meeting at tick zero.
    # The receiver samples a fresh slot every tick. No arrival time is fed in.
    drift = (2, -2, 2*second_speed, -2*second_speed)
    line = np.zeros((L, 4, W), dtype=int)
    launch = np.zeros((2, W), dtype=int)
    launch[:, 0], launch[:, 1] = 1, data
    blanks = launch.copy()
    rx = np.zeros((2, N, W), dtype=int)
    relay = np.zeros((2, N), dtype=int)
    phase = 0  # exponent of i
    events = []

    def swap(a, b):
        a[:], b[:] = b.copy(), a.copy()

    def ports(t):
        # Disjoint, self-inverse SWAPs. These ports are present at every tick.
        a, b = marker(t)
        swap(line[a, L1], line[a, R2])
        swap(line[b, R1], line[b, L2])
        swap(line[a, L2], rx[A, t-4])
        swap(line[b, R2], rx[B, t-4])
        if t == 4:
            swap(line[a, R1], launch[A])
            swap(line[b, L1], launch[B])

    def contacts(t, sign):
        nonlocal phase
        a, b = marker(t)
        relay[A, t-4] ^= line[a, L1, 0]
        relay[B, t-4] ^= line[b, R1, 0]
        for j, k in combinations(range(4), 2):
            x, y = line[:, j], line[:, k]
            # Two Toffolis and one controlled phase per pair and site.
            hit = x[:, 0] & y[:, 0]
            x[:, 2+t-4] ^= hit
            y[:, 2+t-4] ^= hit
            phase += sign*int(x[:, 1] @ y[:, 1])
            if sign == 1:
                events.extend((t, int(site), j, k) for site in np.flatnonzero(hit))

    def move(sign):
        for rail, step in enumerate(drift):
            line[:, rail] = np.roll(line[:, rail], sign*step, axis=0)

    for t in ticks:
        contacts(t, 1)
        ports(t)
        if t != ticks[-1]:
            move(1)
    assert not line.any() and not launch.any()
    assert marker(24) == marker(0)
    assert np.array_equal(rx[:, :, 0].sum(axis=1), [1, 1])
    assert np.array_equal(relay.sum(axis=1), [1, 1])
    # At reunion a fixed XOR reader for every slot, independent of the order.
    logs = np.bitwise_xor.reduce(rx[:, :, 2:], axis=1)
    decoded = np.bitwise_xor.reduce(rx[:, :, 1], axis=1)
    assert np.array_equal(decoded, data) and not (logs[A] ^ logs[B]).any()
    assert 4+np.flatnonzero(logs[A])[0] == 5
    assert [t for t, *_ in events] == list(4+np.flatnonzero(logs[A]))
    assert len(events) == 2
    # Both observers can reconstruct the same collisions from the two path
    # tags and the shared schedule. Compare distinct passive charts.
    for rate, obs in ((3, A), (5, B)):
        for t, site, j, k in events:
            local_time = rate*t
            relative = (site-marker(t)[obs]) % L
            assert local_time//rate == t
            assert (relative+marker(t)[obs]) % L == site
            # Intersection of independently propagated incoming rays.
            def incoming(rail):
                owner = A if rail in (R1, R2) else B
                start = 4 if rail in (R1, L1) else 4+int(relay[owner].argmax())
                return (marker(start)[owner]+(t-start)*drift[rail]-marker(t)[obs]) % L
            assert incoming(j) == incoming(k) == relative

    turns = tuple(4+int(s.argmax()) for s in relay)  # A then B
    returns = tuple(4+int(s.argmax()) for s in rx[:, :, 0])
    measured = Fr(3*returns[A], 3*4)/Fr(5*returns[B], 5*4)
    assert turns == (6, 8)
    assert returns == ((10, 8) if second_speed == 2 else (12, 12))
    assert measured == echo(second_speed)
    result = (events, turns, returns, measured, (1j)**(phase % 4))

    # Reader outputs are comparisons on a copy of the terminal data. Undo
    # the full routing, including clearing both in-flight and relay records.
    for t in reversed(ticks):
        if t != ticks[-1]:
            move(-1)
        ports(t)
        contacts(t, -1)
    assert not phase and not relay.any() and not line.any() and not rx.any()
    assert np.array_equal(launch, blanks)
    return result


def main():
    for speed in (1, 2):
        out = [run(speed, bits) for bits in product(range(2), repeat=2)]
        assert all(row[:-1] == out[0][:-1] for row in out)
        amp = np.array([row[-1] for row in out]).reshape(2, 2)/2
        assert np.array_equal(amp, np.array([[1, 1], [1, -1]])/2)
        assert np.array_equal(amp @ amp.conj().T, np.eye(2)/2)
        print("second speed", speed, "events (tick, half-cell, rails),",
              "turns, returns, echo", *out[0][:-1])
    # One possible cost. Rail permutations swap signs locally, then swap
    # opposite signs across each offset. Carry B's package along its path.
    package = (N+1)*W + N
    swaps = (N-1)*4*L*W + (4*N+2)*W + 24*package
    print("SWAP", swaps, "CS", 6*L*N, "Toffoli", 12*L*N,
          "CNOT", 2*N + 2*N*(N+1))


if __name__ == "__main__":
    main()
