"""覆盖题面全部约束的补充测试（tests/test_core.py 只做 API 冒烟）。

对应约束：
1. 槽位按旋转矩阵变换且与解析式 ≤1e-12（2D 任意角、3D 任意轴）。
2. 旋转后槽位相对顺序不变（无交换）且最小包围半径保持（≤1e-12）。
3. 任意轴（含 Z 翻转）与四元数插值，插值后单位化（≤1e-9）。
4. 旋转后与其他编队的最小间距不减小（≤1e-12）。
5. 1 万次旋转 ≤ 400 ms。
6. 非法轴可区分报错。
"""

import math
import random
import time

import pytest

import formationrotate
from formationrotate import (
    FormationRotate,
    InvalidAxisError,
    AxisTypeError,
    AxisDimensionError,
    NonFiniteAxisError,
    ZeroAxisError,
    InvalidAngleError,
    InvalidAngleTypeError,
    EmptySlotsError,
    InvalidPointError,
    DimensionMismatchError,
    InvalidOffsetError,
    InvalidOffsetTypeError,
    InvalidQuaternionError,
    ZeroQuaternionError,
    quaternion_from_axis_angle,
    normalize_quaternion,
    slerp,
    rotation_matrix,
    rotation_matrix_2d,
    minimum_enclosing_radius,
)

TAU = 2.0 * math.pi


# ---------------------------------------------------------------------------
# 独立参考实现
# ---------------------------------------------------------------------------
def analytic_rotate_2d(angle, p):
    c, s = math.cos(angle), math.sin(angle)
    return (c * p[0] - s * p[1], s * p[0] + c * p[1])


def analytic_rotate_3d(angle, axis, p):
    n = math.sqrt(sum(a * a for a in axis))
    nx, ny, nz = (a / n for a in axis)
    c, s = math.cos(angle), math.sin(angle)
    C = 1.0 - c
    return (
        (nx * nx * C + c) * p[0] + (nx * ny * C - nz * s) * p[1]
        + (nx * nz * C + ny * s) * p[2],
        (ny * nx * C + nz * s) * p[0] + (ny * ny * C + c) * p[1]
        + (ny * nz * C - nx * s) * p[2],
        (nz * nx * C - ny * s) * p[0] + (nz * ny * C + nx * s) * p[1]
        + (nz * nz * C + c) * p[2],
    )


def brute_force_mec_2d(points):
    """枚举全部 1/2/3 点支撑集的最小包围圆，作为独立参考。"""
    def circle3(a, b, c):
        ax, ay = a
        bx, by = b
        cx, cy = c
        d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
        if abs(d) < 1e-13:
            return None
        ax2 = ax * ax + ay * ay
        bx2 = bx * bx + by * by
        cc2 = cx * cx + cy * cy
        ux = (ax2 * (by - cy) + bx2 * (cy - ay) + cc2 * (ay - by)) / d
        uy = (ax2 * (cx - bx) + bx2 * (ax - cx) + cc2 * (bx - ax)) / d
        return (ux, uy, math.hypot(ax - ux, ay - uy))

    candidates = [(x, y, 0.0) for x, y in points]
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            a, b = points[i], points[j]
            mx, my = (a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5
            candidates.append((mx, my, math.hypot(a[0] - mx, a[1] - my)))
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            for k in range(j + 1, len(points)):
                cc = circle3(points[i], points[j], points[k])
                if cc is not None:
                    candidates.append(cc)
    best = None
    for cx, cy, r in candidates:
        if all(math.hypot(cx - p[0], cy - p[1]) <= r + 1e-9 for p in points):
            if best is None or r < best[2]:
                best = (cx, cy, r)
    return best


def make_2d(seed=1, n=24, spread=7.0):
    rng = random.Random(seed)
    pts = [(rng.uniform(-spread, spread), rng.uniform(-spread, spread))
           for _ in range(n)]
    return pts


def make_3d(seed=2, n=12, spread=5.0):
    rng = random.Random(seed)
    return [(rng.uniform(-spread, spread), rng.uniform(-spread, spread),
             rng.uniform(-spread, spread)) for _ in range(n)]


# ---------------------------------------------------------------------------
# 1. 旋转矩阵与解析式一致（≤1e-12）
# ---------------------------------------------------------------------------
def test_2d_matches_analytic():
    f = FormationRotate(make_2d())
    rng = random.Random(10)
    for _ in range(300):
        angle = rng.uniform(-10.0, 10.0)
        got = f.rotate(angle)
        for p, q in zip(f.slots, got):
            ref = analytic_rotate_2d(angle, p)
            assert math.dist(ref, q) <= 1e-12


def test_3d_matches_analytic_any_axis():
    f = FormationRotate(make_3d())
    rng = random.Random(11)
    for _ in range(300):
        axis = (rng.uniform(-2, 2), rng.uniform(-2, 2), rng.uniform(-2, 2))
        if math.hypot(*axis) < 1e-6:
            continue
        angle = rng.uniform(-math.pi, math.pi)
        got = f.rotate(angle, axis=axis)
        for p, q in zip(f.slots, got):
            ref = analytic_rotate_3d(angle, axis, p)
            assert math.dist(ref, q) <= 1e-12


def test_known_quarter_turn():
    f = FormationRotate([(1.0, 0.0), (0.0, 1.0)])
    assert math.dist(f.rotate(math.pi / 2)[0], (0.0, 1.0)) <= 1e-12
    assert math.dist(f.rotate(math.pi / 2)[1], (-1.0, 0.0)) <= 1e-12


def test_full_turn_identity():
    f = FormationRotate([(1.0, 2.0), (-3.0, 0.5)])
    got = f.rotate(TAU)
    for p, q in zip(f.slots, got):
        assert math.dist(p, q) <= 1e-12


def test_rotation_matrix_orthonormal():
    rng = random.Random(12)
    for _ in range(100):
        angle = rng.uniform(-math.pi, math.pi)
        axis = (rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1))
        R = rotation_matrix(angle, axis=axis, dim=3)
        for i in range(3):
            for j in range(3):
                dot = sum(R[k][i] * R[k][j] for k in range(3))
                assert abs(dot - (1.0 if i == j else 0.0)) <= 1e-12


def test_2d_matrix_matches_analytic():
    rng = random.Random(13)
    for _ in range(100):
        angle = rng.uniform(-5.0, 5.0)
        got = rotation_matrix_2d(angle)
        assert abs(got[0][0] - math.cos(angle)) <= 1e-15
        assert abs(got[0][1] + math.sin(angle)) <= 1e-15
        assert abs(got[1][0] - math.sin(angle)) <= 1e-15


# ---------------------------------------------------------------------------
# 2. 顺序与半径保持
# ---------------------------------------------------------------------------
def test_order_preserved():
    f = FormationRotate(make_2d(seed=3))
    for axis in (None, (0.0, 0.0, -1.0)):
        for angle in (0.1, 0.9, -2.0, 3.0):
            got = f.rotate(angle, axis=axis)
            assert len(got) == len(f.slots)
            # 索引一一对应：刚体旋转保持所有成对距离。
            for i, j in ((0, 1), (0, 2), (1, 3), (4, 7)):
                assert abs(math.dist(got[i], got[j])
                           - math.dist(f.slots[i], f.slots[j])) <= 1e-12


def test_angular_order_invariant():
    f = FormationRotate(make_2d(seed=4, n=16))
    ref = f.angular_order()
    rng = random.Random(20)
    for _ in range(30):
        g = FormationRotate(f.rotate(rng.uniform(-TAU, TAU)))
        assert g.angular_order() == ref


def test_radial_order_invariant():
    f = FormationRotate(make_2d(seed=5, n=16))
    ref = f.radial_order()
    for angle in (0.3, 1.2, -2.5, math.pi):
        g = FormationRotate(f.rotate(angle))
        assert g.radial_order() == ref


def test_bounding_radius_preserved_2d():
    f = FormationRotate(make_2d(seed=6, n=30))
    ref = f.bounding_radius()
    for angle in (0.1, 1.0, 2.9, -1.7):
        g = FormationRotate(f.rotate(angle))
        assert abs(g.bounding_radius() - ref) <= 1e-12


def test_bounding_radius_matches_bruteforce():
    for seed in range(12):
        pts = make_2d(seed=100 + seed, n=7)
        got = minimum_enclosing_radius(pts)
        ref = brute_force_mec_2d(pts)[2]
        assert abs(got - ref) <= 1e-12


def test_bounding_radius_3d_preserved():
    f = FormationRotate(make_3d(seed=7, n=10))
    ref = f.bounding_radius()
    for axis in ((1, 1, 1), (0, 1, 0), (0.2, -0.5, 0.9), (0, 0, -1)):
        for angle in (0.4, -1.9, 2.6):
            g = FormationRotate(f.rotate(angle, axis=axis))
            assert abs(g.bounding_radius() - ref) <= 1e-12


def test_radius_about_center_invariant():
    f = FormationRotate(make_2d(seed=8))
    center = f.centroid()
    ref = f.bounding_radius(center)
    g = FormationRotate(f.rotate(0.77, center=center))
    assert abs(g.bounding_radius(center) - ref) <= 1e-12


# ---------------------------------------------------------------------------
# 3. 任意轴（含 Z 翻转）与四元数插值
# ---------------------------------------------------------------------------
def test_z_flip_axis():
    f = FormationRotate([(1.0, 0.0), (0.0, 2.0)])
    flipped = f.rotate(math.pi / 2, axis=(0.0, 0.0, -1.0))
    # Z 翻转 = 同一角度绕 -z，等价于反向旋转。
    reversed_turn = f.rotate(-math.pi / 2)
    for a, b in zip(flipped, reversed_turn):
        assert math.dist(a, b) <= 1e-12
    assert math.dist(flipped[0], (0.0, -1.0)) <= 1e-12
    assert math.dist(flipped[1], (2.0, 0.0)) <= 1e-12


def test_arbitrary_axis_3d_matches_quaternion():
    f = FormationRotate(make_3d(seed=9))
    rng = random.Random(30)
    for _ in range(100):
        axis = (rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1))
        angle = rng.uniform(-math.pi, math.pi)
        by_matrix = f.rotate(angle, axis=axis)
        q = quaternion_from_axis_angle(axis, angle)
        by_quat = f.rotate_quaternion(q)
        for a, b in zip(by_matrix, by_quat):
            assert math.dist(a, b) <= 1e-12


def test_quaternion_unit_norm():
    rng = random.Random(31)
    for _ in range(500):
        axis = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        angle = rng.uniform(-TAU, TAU)
        q = quaternion_from_axis_angle(axis, angle)
        assert abs(math.hypot(*q) - 1.0) <= 1e-12


def test_slerp_unit_norm_and_endpoints():
    rng = random.Random(32)
    for _ in range(500):
        q0 = [rng.gauss(0, 1) for _ in range(4)]
        q1 = [rng.gauss(0, 1) for _ in range(4)]
        a = normalize_quaternion(q0)
        for t in (0.0, 0.25, 0.5, 1.0, rng.random()):
            q = slerp(q0, q1, t)
            assert abs(math.hypot(*q) - 1.0) <= 1e-9
        assert math.dist(slerp(q0, q1, 0.0), a) <= 1e-12


def test_slerp_shortest_arc():
    # q1 取反表示同一朝向，插值必须走短弧（中点远离 -q0）。
    q0 = quaternion_from_axis_angle((0, 0, 1), 0.0)
    q1 = quaternion_from_axis_angle((0, 0, 1), 0.5)
    neg = tuple(-c for c in q1)
    mid = slerp(q0, neg, 0.5)
    ref = slerp(q0, q1, 0.5)
    assert math.dist(mid, ref) <= 1e-9


def test_interpolated_rotation_matches_slerp():
    f = FormationRotate(make_3d(seed=10, n=8))
    q0 = quaternion_from_axis_angle((1, 0, 0), 0.0)
    q1 = quaternion_from_axis_angle((1, 0, 0), math.pi / 2)
    rng = random.Random(33)
    for _ in range(20):
        t = rng.random()
        got = f.interpolate(t, q0, q1)
        ref = f.rotate_quaternion(slerp(q0, q1, t))
        for a, b in zip(got, ref):
            assert math.dist(a, b) <= 1e-12


def test_interpolate_endpoints():
    f = FormationRotate([(1.0, 2.0), (3.0, 4.0)])
    q0 = quaternion_from_axis_angle((0, 0, 1), 0.0)
    q1 = quaternion_from_axis_angle((0, 0, 1), math.pi)
    start = f.interpolate(0.0, q0, q1)
    end = f.interpolate(1.0, q0, q1)
    for p, q in zip(f.slots, start):
        assert math.dist(p, q) <= 1e-9
    for p, q in zip(f.slots, end):
        assert math.dist((-p[0], -p[1]), q) <= 1e-9


# ---------------------------------------------------------------------------
# 4. 与其他编队的最小间距不减小（≤1e-12）
# ---------------------------------------------------------------------------
def test_min_distance_to_other_formation_preserved():
    a = FormationRotate(make_2d(seed=11, n=10))
    b = FormationRotate(make_2d(seed=12, n=10))
    ref = a.min_distance(b)
    rng = random.Random(40)
    for _ in range(50):
        angle = rng.uniform(-TAU, TAU)
        # 旋转两个编队（刚体变换）后槽位间距严格保持，不会减小。
        ga = FormationRotate(a.rotate(angle))
        gb = FormationRotate(b.rotate(angle))
        d = ga.min_distance(gb)
        assert d >= ref - 1e-12
        assert abs(d - ref) <= 1e-12


def test_min_distance_accepts_raw_points():
    a = FormationRotate([(0.0, 0.0), (1.0, 0.0)])
    b = [(3.0, 4.0), (0.0, 5.0)]
    ref = min(math.hypot(p[0] - q[0], p[1] - q[1])
              for p in [(0.0, 0.0), (1.0, 0.0)] for q in b)
    assert abs(a.min_distance(b) - ref) <= 1e-12
    assert abs(ref - math.sqrt(20.0)) <= 1e-12


def test_internal_min_distance_preserved():
    f = FormationRotate(make_3d(seed=13, n=12))
    ref = f.min_distance()
    for axis in ((1, 2, 3), (0, 0, 1)):
        g = FormationRotate(f.rotate(0.93, axis=axis))
        assert g.min_distance() >= ref - 1e-12


def test_clearance_invariant_under_rigid_transform():
    a = FormationRotate(make_2d(seed=14, n=8))
    b = FormationRotate([(x + 50.0, y) for x, y in make_2d(seed=15, n=8)])
    ref = a.clearance(b)
    angle = 0.7
    ga = FormationRotate(a.rotate(angle))
    gb = FormationRotate(b.rotate(angle))
    assert abs(ga.clearance(gb) - ref) <= 1e-12


def test_translate_preserves_distances():
    f = FormationRotate(make_2d(seed=16))
    ref = f.distances()
    g = f.translate((100.0, -40.0))
    for d0, d1 in zip(ref, FormationRotate(g).distances()):
        assert abs(d0 - d1) <= 1e-12


# ---------------------------------------------------------------------------
# 5. 性能：1 万次旋转 ≤ 400 ms
# ---------------------------------------------------------------------------
def test_performance_10k_rotations():
    f = FormationRotate(make_2d(seed=17, n=8))
    rng = random.Random(50)
    angles = [rng.uniform(-TAU, TAU) for _ in range(10000)]
    best = math.inf
    for _ in range(3):
        t0 = time.perf_counter()
        for angle in angles:
            f.rotate(angle)
        best = min(best, time.perf_counter() - t0)
    assert best < 0.4, "1 万次 rotate 耗时 %.3f s" % best


# ---------------------------------------------------------------------------
# 6. 非法轴与非法参数可区分报错
# ---------------------------------------------------------------------------
def test_axis_errors_distinguishable():
    f = FormationRotate(make_3d(seed=18, n=4))
    with pytest.raises(ZeroAxisError):
        f.rotate(0.5, axis=(0.0, 0.0, 0.0))
    with pytest.raises(NonFiniteAxisError):
        f.rotate(0.5, axis=(0.0, float("nan"), 1.0))
    with pytest.raises(NonFiniteAxisError):
        f.rotate(0.5, axis=(0.0, float("inf"), 1.0))
    with pytest.raises(AxisDimensionError):
        f.rotate(0.5, axis=(1.0, 0.0))
    with pytest.raises(AxisTypeError):
        f.rotate(0.5, axis="not-an-axis")
    with pytest.raises(AxisTypeError):
        f.rotate(0.5, axis=(1.0, "x", 0.0))
    # 类别可区分，且都是 InvalidAxisError / ValueError。
    assert ZeroAxisError is not NonFiniteAxisError
    assert AxisDimensionError is not AxisTypeError
    for exc in (ZeroAxisError, NonFiniteAxisError, AxisDimensionError,
                AxisTypeError):
        assert issubclass(exc, InvalidAxisError)
        assert issubclass(exc, ValueError)
    assert issubclass(AxisTypeError, TypeError)


def test_2d_rejects_non_z_axis():
    f = FormationRotate([(1.0, 0.0)])
    with pytest.raises(AxisDimensionError):
        f.rotate(0.5, axis=(1.0, 0.0, 0.0))
    # 绕 -z 合法（反向旋转）。
    assert math.dist(f.rotate(0.5, axis=(0.0, 0.0, -1.0))[0],
                     analytic_rotate_2d(-0.5, (1.0, 0.0))) <= 1e-12


def test_invalid_angle_distinguishable():
    f = FormationRotate([(1.0, 0.0)])
    with pytest.raises(InvalidAngleError):
        f.rotate(float("nan"))
    with pytest.raises(InvalidAngleError):
        f.rotate(float("inf"))
    with pytest.raises(InvalidAngleTypeError):
        f.rotate("0.5")
    assert issubclass(InvalidAngleTypeError, TypeError)
    assert issubclass(InvalidAngleTypeError, InvalidAngleError)


def test_invalid_slots_distinguishable():
    with pytest.raises(EmptySlotsError):
        FormationRotate([])
    with pytest.raises(InvalidPointError):
        FormationRotate([(0.0, float("nan"))])
    with pytest.raises(DimensionMismatchError):
        FormationRotate([(0.0, 0.0), (1.0, 1.0, 1.0)])
    with pytest.raises(DimensionMismatchError):
        FormationRotate([(0.0,)])
    assert issubclass(EmptySlotsError, ValueError)


def test_invalid_offset_distinguishable():
    f = FormationRotate([(1.0, 2.0)])
    with pytest.raises(InvalidOffsetError):
        f.translate((1.0,))
    with pytest.raises(InvalidOffsetError):
        f.translate((1.0, float("nan")))
    with pytest.raises(InvalidOffsetTypeError):
        f.translate(("a", 0.0))
    assert issubclass(InvalidOffsetTypeError, TypeError)


def test_invalid_quaternion_distinguishable():
    with pytest.raises(InvalidQuaternionError):
        slerp((1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0), 0.5)
    with pytest.raises(ZeroQuaternionError):
        normalize_quaternion((0.0, 0.0, 0.0, 0.0))
    with pytest.raises(InvalidQuaternionError):
        normalize_quaternion((float("nan"), 0.0, 0.0, 1.0))
    assert issubclass(ZeroQuaternionError, InvalidQuaternionError)


# ---------------------------------------------------------------------------
# 7. 其他约定
# ---------------------------------------------------------------------------
def test_returns_new_list_and_does_not_mutate():
    f = FormationRotate([(1.0, 0.0), (0.0, 1.0)])
    before = f.slots
    out = f.rotate(0.5)
    assert isinstance(out, list) and out is not None
    assert f.slots == before
    assert f.rotate(0.5) == f.rotate(0.5)


def test_type_annotations_are_floats():
    f = FormationRotate([(1.0, 0.0)])  # noqa: F841
    out = f.rotate(0.3)
    assert all(isinstance(v, float) for p in out for v in p)
    assert all(len(p) == 2 for p in out)
    out3 = FormationRotate([(1.0, 2.0, 3.0)]).rotate(0.3, axis=(1, 1, 0))
    assert all(len(p) == 3 and isinstance(v, float) for p in out3 for v in p)


def test_translate_and_rotate_compose():
    f = FormationRotate(make_2d(seed=19, n=6))
    angle = 0.6
    offset = (3.0, -2.0)
    direct = FormationRotate(f.translate(offset)).rotate(angle)
    # rotate(translate(p)) = R (p + offset)
    composed = [analytic_rotate_2d(angle, (p[0] + offset[0],
                                          p[1] + offset[1]))
                for p in f.slots]
    for a, b in zip(direct, composed):
        assert math.dist(a, b) <= 1e-12
