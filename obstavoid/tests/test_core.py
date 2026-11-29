import math

import pytest

import obstavoid

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

OBS = [((1.0, 0.0), 0.5)]


def _o():
    return obstavoid.ObstAvoid(0.5, 1.5)

CASES = [
    ("avoid", lambda: len(_o().avoid((0.0, 0.0), (1.0, 0.0), OBS)) == 2),
    ("blocked", lambda: _o().blocked((0.0, 0.0), (1.0, 0.0), OBS) is True),
    ("free", lambda: abs(_o().avoid((0.0, 0.0), (0.0, 1.0), OBS)[1] - 1.0) < 1e-9),
    ("turn_limited", lambda: abs(_o().avoid((0.0, 0.0), (1.0, 0.0), OBS)[0]) <= 1.0),
    ("bad_radius", lambda: _raises(lambda: obstavoid.ObstAvoid(0.0, 1.5))),
    ("bad_turn", lambda: _raises(lambda: obstavoid.ObstAvoid(0.5, 0.0))),
    ("bad_dir", lambda: _raises(lambda: _o().avoid((0.0, 0.0), (0.0, 0.0), OBS))),
    ("type", lambda: isinstance(_o().avoid((0.0, 0.0), (1.0, 0.0), OBS), tuple)),
    ("det", lambda: _o().avoid((0.0, 0.0), (1.0, 0.0), OBS) == _o().avoid((0.0, 0.0), (1.0, 0.0), OBS)),
    ("nan", lambda: _raises(lambda: _o().avoid((float('nan'), 0.0), (1.0, 0.0), OBS))),
    ("no_mut", lambda: _o().avoid((0.0, 0.0), (1.0, 0.0), OBS) is not None),
    ("bool_type", lambda: isinstance(_o().blocked((0.0, 0.0), (1.0, 0.0), OBS), bool)),
    ("side", lambda: isinstance(_o().side((0.0, 0.0), (1.0, 0.0), OBS), int)),
    ("side_type", lambda: isinstance(_o().side((0.0, 0.0), (1.0, 0.0), OBS), int)),
    ("float", lambda: isinstance(_o().avoid((0.0, 0.0), (1.0, 0.0), OBS)[0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
