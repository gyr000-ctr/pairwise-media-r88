import math

import pytest

import patrolswitch

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _p():
    return patrolswitch.PatrolSwitch(4, "loop")

CASES = [
    ("loop", lambda: _p().next(3) == 0),
    ("pingpong", lambda: (lambda p: (p.switch('pingpong'), p.next(3))[1] == 2)(_p())),
    ("single", lambda: (lambda p: (p.switch('single'), p.next(3))[1] == 3)(_p())),
    ("done", lambda: (lambda p: (p.switch('single'), p.next(3), p.done())[2] is True)(_p())),
    ("forward", lambda: _p().next(1) == 2),
    ("bad_count", lambda: _raises(lambda: patrolswitch.PatrolSwitch(0, 'loop'))),
    ("bad_mode", lambda: _raises(lambda: patrolswitch.PatrolSwitch(4, 'bogus'))),
    ("bad_index", lambda: _raises(lambda: _p().next(-1))),
    ("type", lambda: isinstance(_p().next(0), int)),
    ("det", lambda: _p().next(0) == _p().next(0)),
    ("nan", lambda: _raises(lambda: _p().next(float('nan')))),
    ("no_mut", lambda: _p().next(0) is not None),
    ("mode", lambda: _p().mode() == 'loop'),
    ("bool_done", lambda: isinstance(_p().done(), bool)),
    ("int_next", lambda: isinstance(_p().next(2), int)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
