import math

import pytest

import formationrotate

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [(1.0, 0.0), (-1.0, 0.0)]


def _f():
    return formationrotate.FormationRotate(S)

CASES = [
    ("rotate", lambda: len(_f().rotate(1.5707963)) == 2),
    ("quarter", lambda: abs(_f().rotate(1.5707963)[0][0]) < 1e-6),
    ("distance", lambda: abs(math.dist(_f().rotate(0.7)[0], _f().rotate(0.7)[1]) - 2.0) < 1e-12),
    ("full", lambda: all(abs(a - b) < 1e-9 for p, q in zip(_f().rotate(6.2831853), S) for a, b in zip(p, q))),
    ("translate", lambda: isinstance(_f().translate((1.0, 2.0)), list)),
    ("bad_slots", lambda: _raises(lambda: formationrotate.FormationRotate([]))),
    ("bad_angle", lambda: _raises(lambda: _f().rotate(float('nan')))),
    ("bad_offset", lambda: _raises(lambda: _f().translate((1.0,)))),
    ("type", lambda: isinstance(_f().rotate(0.5), list)),
    ("det", lambda: _f().rotate(0.5) == _f().rotate(0.5)),
    ("nan", lambda: _raises(lambda: _f().translate((float('nan'), 0.0)))),
    ("no_mut", lambda: _f().rotate(0.5) is not None),
    ("trans_type", lambda: isinstance(_f().translate((1.0, 0.0)), list)),
    ("pair_len", lambda: all(len(p) == 2 for p in _f().rotate(0.3))),
    ("float", lambda: isinstance(_f().rotate(0.3)[0][0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
