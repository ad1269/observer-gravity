"""T13. Continuous leakage of exact exchange loops. Run python check.py phase_action.

Sites A,D,B,C, battery, optional memory. Deterministic complex128 checks.
One loop is evaluated in full, including analytic pulse-interior extrema.
Its exact return in the proof makes all subsequent loops equivalent.
"""
from math import atan, cos, pi, sin, tan

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

import patch_energy as base

P = base.dense(base.P)
H = base.dense(base.H) / 8
PHI = pi / 4
TOL = 2e-10


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=TOL)


def angles(t):
    """Return chronological pulse angles and resulting Z angle."""
    g = -atan(tan(2*t) / cos(2*t)) / 2
    d = -atan(tan(t) * cos(t-g) / cos(t+g))
    phase = atan(tan(t) * sin(t-g) / cos(t+g))
    return (d, g, t, t), phase


def matrices(memory):
    """The two pulses change only ready level 2 and levels 1 and 3."""
    m = 2 if memory else 1
    eye = np.eye(80*m)
    ready = np.kron(np.eye(16), np.eye(5)[:, [2]])
    p = np.kron(ready @ ready.T, np.eye(m))
    embedding = np.kron(ready, np.eye(m)[:, [0]])
    total = np.kron(H, np.eye(5*m)) + np.kron(np.eye(16), np.kron(
        np.diag(np.arange(5)), np.eye(m)))
    up = base.X * (base.I - base.N)
    down = np.zeros((5, 5))
    down[1, 2] = down[2, 3] = 1
    u = np.kron(base.dense(base.op(A=up, B=base.Z)), down)
    v = np.kron(base.dense(base.op(A=up, C=base.Z)), down)
    x = np.kron(u + u.conj().T, np.eye(m))
    y = np.kron(1j * (v - v.conj().T), base.dense(base.Z) if memory else np.eye(1))
    copy = eye
    f = eye
    if memory:
        minus = base.dense((base.I - base.X) / 2)
        for bit in 'AD':
            ctrl = np.kron(base.dense(base.op(**{bit: base.N})), np.eye(5))
            generator = np.kron(ctrl, minus)
            check(generator @ total, total @ generator)
            check(generator @ p, p @ generator)
            copy = expm(-1j * pi * generator) @ copy
        check(copy @ copy, eye)
    else:
        zd = base.dense(base.op(D=base.Z))
        for level, sign in [(1, 1), (3, -1)]:
            f = f + np.kron(sign*zd - np.eye(16), np.diag(np.eye(5)[level]))
        check(f @ f, eye)
        check(f @ total, total @ f)
        check(f @ p, p)
    for gen in (x, y):
        check(gen @ total, total @ gen)
        check(np.linalg.norm(p @ gen @ (eye-p), 2), 1)
        check(np.linalg.norm(gen, 2), 1)
    return embedding, p, copy, x, y, f


def peak(p, states, gen, angle):
    """Each leakage column is u cos(t) + v sin(t). Distinct input
    columns have orthogonal battery-excursion states throughout the pulse."""
    check(gen @ gen @ states, states)
    u = states - p @ states
    v = -1j * np.sign(angle) * gen @ states
    v = v - p @ v
    grams = [u.conj().T @ u, v.conj().T @ v, u.conj().T @ v]
    for gram in grams:
        check(gram, np.diag(gram.diagonal()))
    a, b, c = [gram.diagonal().real for gram in grams]
    # Probability = (a+b)/2 + (a-b) cos(2t)/2 + c sin(2t).
    best = np.arctan2(2*c, a-b) % (2*pi) / 2
    candidates = [np.zeros_like(best), np.full_like(best, abs(angle)),
                  np.minimum(best, abs(angle))]
    return max(np.linalg.norm(u*np.cos(t) + v*np.sin(t), axis=0).max()
               for t in candidates)


def simulate(parts, memory, gates):
    embedding, p, copy, x, y, f = gates
    root = brentq(lambda t: angles(t)[1] - PHI/parts, 0, 0.4, xtol=1e-15)
    pulses, theta = angles(root)
    check(theta*parts, PHI)
    unit = np.eye(p.shape[0])
    loop = unit
    leakage = 0
    for g, a in zip((y, x, y, x), pulses, strict=True):
        # Bracket each physical Y pulse with F when there is no memory.
        # F commutes with p throughout its implementation, hence adds no peak.
        if g is y:
            loop = f @ loop
        leakage = max(leakage, peak(p, loop @ copy @ embedding, g, a))
        loop = expm(-1j * a * g) @ loop
        if g is y:
            loop = f @ loop
    check(loop @ copy @ embedding, copy @ embedding @ expm(-1j * theta * P))
    target = embedding @ expm(-1j * PHI * P)
    actual = copy @ np.linalg.matrix_power(loop, parts) @ copy @ embedding
    error = np.linalg.norm(actual - target, 2)
    assert error < TOL
    exchange = parts * sum(map(abs, pulses))
    action = exchange + 4*pi * (1 if memory else parts)
    assert exchange * leakage + error >= sin(PHI) - TOL
    assert exchange * leakage >= PHI * np.sqrt(1 - leakage**2) - TOL
    if memory:
        outside = (unit - embedding @ embedding.T) @ copy @ embedding
        check(np.linalg.norm(outside, 2), 1)
        narrow = 1.0
    else:
        narrow = leakage
        ratio = narrow / np.sqrt(1 - narrow**2)
        assert 16 * (2 + ratio) * ratio**2 * action >= pi - TOL
    print(f"{parts:5d} {int(memory):3d} {leakage:.7f} {narrow:.7f} "
          f"{exchange:9.4f} {action:12.4f} {error:.2e}")
    return leakage, exchange


if __name__ == "__main__":
    print("loops mem battery   blank     exchange  total        end_error")
    circuits = [matrices(flag) for flag in (False, True)]
    for n in (4, 16, 64, 256, 1024, 4096):
        plain, stored = [simulate(n, flag, ops) for flag, ops in enumerate(circuits)]
        check(plain, stored)
    # Negative control. Allow direct multi-port P. It conserves H with
    # identically zero battery leakage but violates the support condition.
    ready, p, *_ = circuits[0]
    full = np.kron(P, np.eye(5))
    check(P @ H, H @ P)
    check(full @ p, p @ full)
    check(expm(-1j * PHI * full) @ ready, ready @ expm(-1j * PHI * P))
    print("Full-support control passed at zero leakage.")
