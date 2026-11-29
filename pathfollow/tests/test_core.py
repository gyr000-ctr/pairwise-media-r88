import math

import pytest

import pathfollow

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

P = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]


def _p():
    return pathfollow.PathFollow(P, 0.2)

CASES = [
    ("at", lambda: len(_p().at(0.0)) == 2),
    ("start", lambda: abs(_p().at(0.0)[0]) < 1e-9),
    ("end", lambda: abs(_p().at(_p().total()) [0] - 2.0) < 1e-6),
    ("tangent", lambda: len(_p().tangent(0.5)) == 2),
    ("clamp", lambda: isinstance(_p().at(99.0), tuple)),
    ("bad_points", lambda: _raises(lambda: pathfollow.PathFollow([(0.0, 0.0)], 0.2))),
    ("bad_lookahead", lambda: _raises(lambda: pathfollow.PathFollow(P, 0.0))),
    ("bad_s", lambda: _raises(lambda: _p().at(-0.1))),
    ("type", lambda: isinstance(_p().at(0.5), tuple)),
    ("det", lambda: _p().at(0.5) == _p().at(0.5)),
    ("nan", lambda: _raises(lambda: _p().at(float('nan')))),
    ("no_mut", lambda: _p().at(0.3) is not None),
    ("total", lambda: _p().total() > 0.0),
    ("tangent_type", lambda: isinstance(_p().tangent(0.2), tuple)),
    ("float", lambda: isinstance(_p().at(0.2)[0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
