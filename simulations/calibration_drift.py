"""T104. Paid diagnostics vs data after a hidden change of body or world."""
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd

from causal_pair import cut_probability, system_phi, states
from frontier_walk import finite_probability, history, prefix_steps
from self_model import Belief, Rig, TRAIN

RIGS = (Rig(1, 0, 1, 0), Rig(2, 0, 1, 0), Rig(1, 0, 3, 0))
PRIOR = (2, 1, 1)  # unchanged, body, world
# Public task t=2,d=1. One data action per possible fitted command.
COMMANDS = (1, 3, 0)
PILOT, SELF = 3, 4
NAMES = ('read-1', 'read-3', 'read-0', 'pilot', 'self')
PRE = len(TRAIN)+1  # successful undrifted T100 installation


def likelihood(a, bit, h, e):
    """P(bit | action a, hypothesis h) in tenths. e=1 means 10% errors."""
    if a < 3:  # unequal pair proves fit, equal pair need not mean failure
        return 5 if a == h else 10*int(not bit)
    return 10-e if bit == (h == a-3) else e


def update(w, a, bit, e):
    return tuple(v*likelihood(a, bit, h, e) for h, v in enumerate(w))


def reduce_weights(w):
    g = gcd(*w) or 1
    return tuple(x//g for x in w)


def advance(w, hazard):
    # Once either slope has changed, the new setting persists.
    a, b, c = w
    return (6*a, 8*b+a, 8*c+a) if hazard else w


def initial(hazard):
    return advance((1, 0, 0), True) if hazard else PRIOR


@cache
def best(n, k, w, e, allow_self=True, hazard=False):
    """Value scaled by sum(w)*(80 if hazard else 10)**n. Tests spend one spare charge."""
    scale = 80 if hazard else 10
    if not n or not any(w):
        return 0, 0
    g = gcd(*w)
    if g > 1:
        v, a = best(n, k, reduce_weights(w), e, allow_self, hazard)
        return g*v, a
    options = []
    for a in range(4+allow_self if k else 3):
        reward = w[a]*scale**n if a < 3 else 0
        for bit in (0, 1):
            nxt = advance(update(w, a, bit, e), hazard)
            reward += best(n-1, k-int(a >= 3), nxt, e, allow_self, hazard)[0]
        options.append(reward)
    return max(options), options.index(max(options))


def value(n, k, e, allow_self=True, hazard=False):
    w = initial(hazard)
    v, a = best(n, k, w, e, allow_self, hazard)
    return Q(v, sum(w)*(80 if hazard else 10)**n), NAMES[a]


def trace_policy(n, k, e, allow_self=True):
    """Compile reachable actions. Independently measure usage under each truth."""
    rom = {}

    @cache
    def evaluate(n, k, w, h):
        if not n:
            return (0, 0, 0)
        key = (n, k, w)
        a = best(n, k, w, e, allow_self)[1]
        rom[key] = a
        totals = [10**n * int(a == x) for x in (h, PILOT, SELF)]
        for b in (0, 1):
            weight = likelihood(a, b, h, e)
            if weight:
                nxt = reduce_weights(update(w, a, b, e))
                future = evaluate(n-1, k-int(a >= 3), nxt, h)
                totals = [x+weight*y for x, y in zip(totals, future)]
        return tuple(totals)

    rows = [evaluate(n, k, PRIOR, h) for h in range(3)]
    result = tuple(Q(sum(p*v for p, v in zip(PRIOR, col)), sum(PRIOR)*10**n)
                   for col in zip(*rows))
    assert value(n, k, e, allow_self)[0] == result[0]
    return result, rom


@dataclass(frozen=True)
class Cursor:
    n: int
    k: int
    w: tuple = PRIOR
    selector: int = 0
    memory: int = 0


def program(rig, e, rom):
    """Two latches. A return updates memory. The old memory selects next."""
    def step(s, site):
        fault, pairs = site
        a = rom[s.n, s.k, s.w]
        if a == PILOT:
            bit = int(rig.fits(1, 0, 1)) ^ fault
            rec, q, m = bit, s.selector, s.memory
        elif a == SELF:
            bit = int((rig.port(2)+1) % 5 == rig.port(0)) ^ fault
            rec, q, m = bit, s.selector, s.memory
        else:
            x, y = pairs[s.selector]
            z = y if rig.fits(2, 1, COMMANDS[a]) else x
            bit = int(z != x)
            rec, q, m = (x, z), s.memory, z
        nxt = reduce_weights(update(s.w, a, bit, e))
        return Cursor(s.n-1, s.k-int(a >= 3), nxt, q, m), (a, rec)
    return step


def route(rig, tape, rom, e):
    """One path including initial T100 training and the installation turn."""
    opportunities, spare = len(tape), 2
    setup = TRAIN + (('build', 2, 1),)
    deployed = program(rig, e, rom)

    def step(s, site):
        if isinstance(s, Belief):
            after, rec = RIGS[0].step(s, site)
            if after.mount is None:
                return after, rec
            assert after.mount == (2, 1, COMMANDS[0])
            return Cursor(opportunities, spare), rec
        return deployed(s, site)

    total = opportunities+PRE
    initial_charge = 4*total + spare
    for state in history(setup+tuple(tape), Belief(), step, to_wall=True):
        # Charge leaves the head at each turn. Diagnostics have one extra
        # charge at the right turn. Reversing the turn restores the charge.
        written = len(state.archive)
        spent = sum(w[2][0] >= PILOT for w in state.archive[PRE:])
        turn_extra = int(state.payload is not None and written >= PRE
                         and state.payload[2][0] >= PILOT)
        before = state.state
        head = (4*(total-written)+spare if written < PRE else 4*before.n + before.k)
        if state.payload is not None:
            head -= 2 + turn_extra
        sinks = 2*state.opened + spent + turn_extra + 2*written
        assert head >= 0 and head + sinks == initial_charge
    return state.archive[PRE:]


def test():
    # All intact tests in the two changed worlds and the new repair commands.
    assert all(RIGS[1].fits(t, 0, u) == RIGS[2].fits(t, 0, u)
               for t, u in product(range(5), repeat=2))
    for h, rig in enumerate(RIGS):
        assert [u for u in range(5) if rig.fits(2, 1, u)] == [COMMANDS[h]]
        assert rig.fits(1, 0, 1) == (h == 0)
        assert ((rig.port(2)+1) % 5 == rig.port(0)) == (h == 1)

    for e, expected in ((0, Q(21, 2)), (1, Q(48879, 5120))):
        result, rom = trace_policy(12, 2, e)
        assert result[0] == expected and value(12, 0, e)[0] == Q(603, 64)
        print('12 contacts, noise', e/10, 'reads, pilots, self, policy states',
              result, len(rom), 'without self', value(12, 2, e, False))
        first = [value(n, 2, e)[1] for n in range(1, 13)]
        count = 3 if e == 0 else 9
        assert first == ['read-1']*count + ['pilot']*(12-count)
        print('first actions n=1..12', first)
        # Independent physical tape. Flipping the first data reply changes
        # the probe two data turns later through the selector/memory latches.
        for rig in RIGS:
            route(rig, [(e, ((0, 0), (0, 1)))]*12, rom, e)
        if not e:
            def challenge(y):
                tape = [(0, ((0, 0), (1, 1)))]*12
                tape[1] = (0, ((0, y), (1, 1)))
                return route(RIGS[0], tape, rom, e)
            a, b = challenge(0), challenge(1)
            assert a[:1] == b[:1]
            assert a[3][2] == (0, (0, 0)) and b[3][2] == (0, (1, 1))
    # Conditioning on a fixed data symbol and active port, the two latches
    # implement SWAP if z(q)=q. A constant z removes the selector->memory edge.
    def latch_table(z):
        w = (1, 0, 0)
        step = program(RIGS[0], 0, {(1, 0, w): 0})
        gates = {}
        for q, m in states:
            out, _ = step(Cursor(1, 0, w, q, m), (0, ((0, z[0]), (0, z[1]))))
            gates[q, m] = (out.selector, out.memory)
        return gates
    gate = latch_table((0, 1))
    assert {system_phi(gate, x)[1] for x in states} == {2}
    flat = latch_table((0, 0))
    assert all(cut_probability(flat, x, flat[x], ((0, 1),)) == 1 for x in states)

    # Alternative hazard before each of six reads while the old rig persists.
    for e in (0, 1):
        vals = [value(6, k, e, f, True) for k, f in ((0, True), (2, False), (2, True))]
        assert vals[1] == vals[0]
        assert (vals[2][0] > vals[1][0]) == (e == 0)
        print('six contacts, hazard 1/4, noise', e/10, 'data only, +pilot, +self', vals)

    m = PRE+12
    prob = finite_probability(prefix_steps(m)+2*m+1, prefix_steps(m), 795)
    assert .31703 < prob < .31704
    print('finite line complete archive at time 795', prob)


if __name__ == '__main__':
    test()
