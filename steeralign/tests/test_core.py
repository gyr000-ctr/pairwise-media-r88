import math

import pytest

import steeralign

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _s():
    return steerallign_new()


def steerallign_new():
    return steeralign.SteerAlign(2.0)

def steerallign_new_bad():
    return steeralign.SteerAlign(0.0)

CASES = [
    ("delta", lambda: abs(_s().delta(0.0, 1.0) - 1.0) < 1e-9),
    ("wrap", lambda: abs(_s().delta(3.0, -3.0)) < 0.3),
    ("step", lambda: isinstance(_s().step(0.0, 1.0, 0.1), float)),
    ("rate", lambda: abs(_s().step(0.0, 3.0, 0.1)) <= 0.2 + 1e-9),
    ("arrive", lambda: abs(_s().step(1.0, 1.0, 0.1) - 1.0) < 1e-9),
    ("bad_rate", lambda: _raises(lambda: steerallign_new_bad())),
    ("bad_dt", lambda: _raises(lambda: _s().step(0.0, 1.0, 0.0))),
    ("bad_angle", lambda: _raises(lambda: _s().delta(float('nan'), 0.0))),
    ("type", lambda: isinstance(_s().delta(0.0, 1.0), float)),
    ("det", lambda: _s().step(0.0, 1.0, 0.1) == _s().step(0.0, 1.0, 0.1)),
    ("nan", lambda: _raises(lambda: _s().step(float('nan'), 1.0, 0.1))),
    ("no_mut", lambda: _s().step(0.0, 1.0, 0.1) is not None),
    ("step_type", lambda: isinstance(_s().step(0.0, 1.0, 0.1), float)),
    ("max_rate", lambda: _s().max_rate() == 2.0),
    ("float", lambda: isinstance(_s().max_rate(), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
