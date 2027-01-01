"""T100. A finite steering model. All arithmetic is exact in F_5."""
from collections import Counter
from dataclasses import dataclass, replace
from itertools import product

from frontier_walk import history, prefix_steps, prefix_probability

F = range(5)
UNITS = range(1, 5)
PILOTS = tuple(('world', t, u) for t in (0, 1) for u in F)
RULER = tuple(('body', u) for u in UNITS)
ACTIONS = PILOTS + RULER
TRAIN = (('ready',),)*len(ACTIONS)


@dataclass(frozen=True)
class Belief:
    phase: int = 0              # finite program counter, saturates after 14
    zero: int | None = None     # command fitting external context 0
    one: int | None = None      # command fitting external context 1
    shift: int | None = None    # command change canceling one physical notch
    mount: tuple | None = None  # (context, offset, actuator setting), persists
    choice: int = 0             # next binary probe question
    word: tuple = ()            # bounded five-contact buffer for T102

    def predict(self, t, d):
        return (self.zero + t*(self.one-self.zero) + d*self.shift) % 5


@dataclass(frozen=True)
class Rig:
    """Fixed physical registers. They are absent from Belief and the archive."""
    a: int
    b: int
    m: int
    c: int

    def port(self, u):
        return (self.a*u + self.b) % 5

    def fits(self, t, d, u):
        return (self.port(u) + d - self.m*t - self.c) % 5 == 0

    def sense(self, state, raw):
        x, y = raw
        return (x, y if state.mount is not None and self.fits(*state.mount) else x)

    def step(self, state, symbol):
        kind, *args = symbol
        if kind == 'ready':
            # Sites supply identical calibration opportunities, not commands.
            action = ACTIONS[state.phase]
            state = replace(state, phase=state.phase+1)
            return self.step(state, action)
        if kind == 'world':
            t, u = args
            hit = self.fits(t, 0, u)
            field = 'zero' if t == 0 else 'one'
            return (replace(state, **{field: u}) if hit else state), hit
        if kind == 'body':
            u, = args
            hit = (self.port(u)+1) % 5 == self.port(0)
            return (replace(state, shift=u) if hit else state), hit
        if kind == 'build':
            t, d = args
            # All predicted match bits are logged BEFORE any test of the mount.
            command = state.predict(t, d)
            return replace(state, mount=(t, d, command)), tuple(u == command for u in F)
        if kind == 'probe':
            # Two previously unseen pairs. The last second channel chooses one.
            result = self.sense(state, args[state.choice])
            return replace(state, choice=result[1]), result
        raise ValueError(kind)


def learn(rig):
    s = Belief()
    pilot_bits = []
    for symbol in TRAIN:
        s, hit = rig.step(s, symbol)
        pilot_bits.append(hit)
    return s, tuple(pilot_bits)


def tests():
    bits = tuple(product((0, 1), repeat=2))
    fibers = {}
    trials = correct = blind = damaged = 0
    for a, b, m, c in product(UNITS, F, UNITS, F):
        rig = Rig(a, b, m, c)
        s, obs = learn(rig)
        assert rig.port(s.shift) == (b-1) % 5
        # This signature includes EVERY possible passive (zero-offset) pilot.
        sig = tuple(rig.fits(t, 0, u) for t, u in product(F, F))
        fibers.setdefault(sig, Counter())[s.shift] += 1
        assert obs[:10] == sig[:10]
        for t, d in product(F, F):
            built, forecast = rig.step(s, ('build', t, d))
            assert sum(forecast) == 1
            assert forecast == tuple(rig.fits(t, d, u) for u in F)
            assert {rig.sense(built, z) for z in bits} == set(bits)
            assert len({rig.sense(s, z) for z in bits}) == 2
            if t < 2 or d < 2:
                continue
            trials += 1
            correct += rig.fits(*built.mount)
            # Same pilots, matched body-test schedule, replace self estimate.
            blind += rig.fits(t, d, replace(s, shift=1).predict(t, d))
            wrong = replace(s, shift=s.shift % 4 + 1)
            damaged += rig.fits(t, d, wrong.predict(t, d))
    assert (trials, correct, blind, damaged) == (3600, 3600, 900, 0)
    assert len(fibers) == 20
    assert all(group == Counter({u: 5 for u in UNITS}) for group in fibers.values())
    # How many different action policies must be told apart once the
    # model is learned and the training observations cannot be read again?
    policies = set()
    for x, y, s in product(F, F, UNITS):
        if x != y:
            belief = Belief(zero=x, one=y, shift=s)
            policies.add(tuple(belief.predict(t, d)
                               for t, d in product(range(2, 5), repeat=2)))
    assert len(policies) == 80
    print('400 rigs, 20 passive classes, 80 relative models, 10000 build forecasts')
    print('held-out success / 3600: learned', correct, 'fixed', blind, 'wrong', damaged)

    # Raw command lookup using the same sufficient statistics equals the model.
    # Thus success alone does not identify an internal representation.
    for k, l, s, t, d in product(F, F, UNITS, F, F):
        if k == l:
            continue
        table = tuple((k + v*(l-k) + d*s) % 5 for v in F)
        assert table[t] == Belief(zero=k, one=l, shift=s).predict(t, d)

    # Actual path and archived counterfactual record. Same x, different y.
    def replay(y, faulty):
        rig = Rig(2, 1, 3, 4)
        symbols = TRAIN + (('build', 3, 2), ('probe', (0, y), (1, 1)),
                           ('probe', (0, 0), (1, 1)))
        def step(s, site):
            if faulty and site[0] == 'build':
                s = replace(s, shift=s.shift % 4 + 1)
            return rig.step(s, site)
        path = list(history(symbols, Belief(), step))
        assert len(path)-1 == prefix_steps(17)
        return path[-1].archive
    good0, good1 = (replay(y, False) for y in (0, 1))
    assert good0[:15] == good1[:15]
    assert [r[2] for r in good0[-2:]] == [(0, 0), (0, 0)]
    assert [r[2] for r in good1[-2:]] == [(0, 1), (1, 1)]
    assert replay(0, True) == replay(1, True)
    # A non-affine wire permutation fixes both pilots but exchanges two tests.
    old, new = (0, 1, 2, 3, 4), (0, 1, 3, 2, 4)
    assert old[:2] == new[:2] and old[2] != new[2]
    print('17 writes, history index', prefix_steps(17),
          'P at twice that time', prefix_probability(17, 2*prefix_steps(17)))


if __name__ == '__main__':
    tests()
