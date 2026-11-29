"""题面全约束测试（补充 tests/test_core.py 的 API 冒烟测试）。"""

import math
import random
import time

import pytest

import pathfollow
from pathfollow import (
    PathFollow,
    InvalidPointError,
    InvalidLookaheadError,
    NonPositiveLookaheadError,
    InvalidArcError,
    ProfileError,
    BUILTIN_PROFILES,
)

SQRT2 = math.sqrt(2.0)


def make_polyline(seed=7, n=40):
    rng = random.Random(seed)
    pts = [(0.0, 0.0)]
    for _ in range(n - 1):
        pts.append((pts[-1][0] + rng.uniform(-2.0, 3.0),
                    pts[-1][1] + rng.uniform(-2.0, 3.0)))
    # 保证无重合相邻点
    cleaned = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - cleaned[-1][0], p[1] - cleaned[-1][1]) > 1e-9:
            cleaned.append(p)
    return cleaned


def analytic_at(points, cum, s):
    """独立解析式：直接按累积表做分段线性插值（参考实现）。"""
    total = cum[-1]
    if s >= total:
        return tuple(points[-1])
    if s <= 0.0:
        return tuple(points[0])
    for i in range(len(cum) - 1):
        if s < cum[i + 1]:
            t = (s - cum[i]) / (cum[i + 1] - cum[i])
            ax, ay = points[i]
            bx, by = points[i + 1]
            return (ax + (bx - ax) * t, ay + (by - ay) * t)
    return tuple(points[-1])


def analytic_tangent(points, cum, s):
    total = cum[-1]
    if s >= total:
        i = len(points) - 2
    else:
        i = 0
        for k in range(len(cum) - 1):
            if s < cum[k + 1]:
                i = k
                break
    dx = points[i + 1][0] - points[i][0]
    dy = points[i + 1][1] - points[i][1]
    L = math.hypot(dx, dy)
    return (dx / L, dy / L)


def cumulative(points):
    cum = [0.0]
    for a, b in zip(points, points[1:]):
        cum.append(cum[-1] + math.hypot(b[0] - a[0], b[1] - a[1]))
    return cum


# ---------------------------------------------------------------------------
# 1. 累积弧长表 + 二分查找，与线性扫描一致（≤1e-12）
# ---------------------------------------------------------------------------
def test_bisect_matches_linear_scan():
    pts = make_polyline()
    pf = PathFollow(pts, 0.5)
    rng = random.Random(11)
    samples = [rng.uniform(0.0, pf.total()) for _ in range(2000)]
    samples += list(pf._cum)  # 所有表节点
    samples += [c + 1e-13 for c in pf._cum[:-1]]
    for s in samples:
        i1, t1 = pf._locate_bisect(s)
        i2, t2 = pf._locate_scan(s)
        assert i1 == i2
        assert abs(t1 - t2) <= 1e-12
        p1, p2 = pf.at(s), analytic_at(pts, pf._cum, s)
        assert math.hypot(p1[0] - p2[0], p1[1] - p2[1]) <= 1e-12


def test_total_arc_length():
    pts = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    pf = PathFollow(pts, 0.25)
    assert abs(pf.total() - 3.0) <= 1e-12


# ---------------------------------------------------------------------------
# 2. 位置/切线与解析式一致（≤1e-9）
# ---------------------------------------------------------------------------
def test_position_matches_analytic():
    pts = make_polyline(seed=3, n=25)
    cum = cumulative(pts)
    pf = PathFollow(pts, 0.7)
    rng = random.Random(23)
    for _ in range(3000):
        s = rng.uniform(0.0, pf.total())
        got = pf.at(s)
        ref = analytic_at(pts, cum, s)
        assert math.hypot(got[0] - ref[0], got[1] - ref[1]) <= 1e-9


def test_tangent_matches_analytic_and_unit():
    pts = make_polyline(seed=5, n=30)
    cum = cumulative(pts)
    pf = PathFollow(pts, 0.7)
    rng = random.Random(29)
    for _ in range(3000):
        s = rng.uniform(0.0, pf.total())
        got = pf.tangent(s)
        ref = analytic_tangent(pts, cum, s)
        assert math.hypot(got[0] - ref[0], got[1] - ref[1]) <= 1e-9
        assert abs(math.hypot(*got) - 1.0) <= 1e-12


def test_known_geometry():
    # 45 度折线段上的精确位置与切线
    pts = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]
    pf = PathFollow(pts, SQRT2)
    x, y = pf.at(SQRT2 * 0.5)
    assert abs(x - 0.5) <= 1e-12 and abs(y - 0.5) <= 1e-12
    ux, uy = pf.tangent(0.1)
    assert abs(ux - 1 / SQRT2) <= 1e-12 and abs(uy - 1 / SQRT2) <= 1e-12
    ux2, uy2 = pf.tangent(SQRT2 + 0.1)
    assert abs(ux2 - 1 / SQRT2) <= 1e-12 and abs(uy2 + 1 / SQRT2) <= 1e-12


# ---------------------------------------------------------------------------
# 3. 前瞻段与已走过路径的相交检测
# ---------------------------------------------------------------------------
def test_lookahead_straight_path_never_intersects():
    pts = [(float(i), 0.0) for i in range(10)]
    pf = PathFollow(pts, 2.0)
    for k in range(19):
        s = min(k * 0.5, pf.total())
        assert pf.lookahead_valid(s) is True
        assert pf.lookahead_intersects(s) is False


def _cross_path():
    # 自相交折线：第 1 段 y=x 与第 3 段 x+y=4 交于 (2, 2)。
    return [(0.0, 0.0), (4.0, 4.0), (4.0, 0.0), (0.0, 4.0)]


def test_lookahead_detects_loop_intersection():
    pf = PathFollow(_cross_path(), 4.0)
    # s=10 位于第 3 段上，4.0 的前瞻弦跨过交点 (2, 2) -> 与第 1 段相交
    assert pf.lookahead_intersects(10.0) is True
    assert pf.lookahead_valid(10.0) is False
    # 同样位置缩短前瞻：弦够不到 (2, 2)，不相交
    assert PathFollow(_cross_path(), 0.5).lookahead_intersects(10.0) is False


def test_lookahead_segment_geometry():
    pts = [(0.0, 0.0), (10.0, 0.0)]
    pf = PathFollow(pts, 2.5)
    start, end = pf.lookahead_segment(3.0)
    assert start == (3.0, 0.0)
    assert end == (5.5, 0.0)
    assert abs(pf.lookahead_arc(3.0) - 5.5) <= 1e-12
    # 钳制：末端前瞻不超过 total
    assert pf.lookahead_arc(9.0) == pf.total()
    assert pf.lookahead_segment(9.0)[1] == (10.0, 0.0)


def test_safe_lookahead_avoids_intersection():
    pf = PathFollow(_cross_path(), 4.0)
    s = 10.0
    assert pf.lookahead_intersects(s) is True
    safe = pf.safe_lookahead_arc(s)
    assert s <= safe <= pf.lookahead_arc(s)
    # 安全弧长处确实不再相交
    start = pf.at(s)
    end = pf.at(safe)
    hit = False
    for c, d in pf._traversed_segments(s):
        for q in pathfollow.core._intersection_points(start, end, c, d):
            if math.hypot(q[0] - start[0], q[1] - start[1]) > 1e-9:
                hit = True
    assert hit is False
    # 理论安全界：弦端到达交点 (2,2) 时的弧长约 12.485
    assert abs(safe - (10.0 + 2.4853)) < 0.05


# ---------------------------------------------------------------------------
# 4. 速度剖面可配，积分 == 总弧长（≤1e-9）
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("name", BUILTIN_PROFILES)
def test_builtin_profile_integral(name):
    pts = make_polyline(seed=9, n=20)
    pf = PathFollow(pts, 0.5, profile=name, duration=2.0)
    integ = pf.profile_integral()
    assert abs(integ - pf.total()) <= 1e-9 * max(1.0, pf.total())
    # 独立粗网格复核
    n = 20000
    dt = pf.duration() / n
    riemann = sum(pf.velocity((k + 0.5) * dt) for k in range(n)) * dt
    assert abs(riemann - pf.total()) <= 1e-7 * pf.total()
    # 时间端点
    assert pf.arc_at_time(0.0) == 0.0
    assert abs(pf.arc_at_time(pf.duration()) - pf.total()) <= 1e-12


def test_custom_callable_profile():
    pts = [(0.0, 0.0), (3.0, 4.0)]  # 总长 5
    pf = PathFollow(pts, 1.0, profile=lambda t: math.sin(math.pi * t / 4.0) ** 2,
                    duration=4.0)
    assert abs(pf.profile_integral() - 5.0) <= 1e-9
    # 单调、钳制
    s1, s2 = pf.arc_at_time(1.0), pf.arc_at_time(2.0)
    assert 0.0 < s1 < s2 < 5.0
    assert pf.arc_at_time(-1.0) == 0.0
    assert pf.arc_at_time(99.0) == 5.0


def test_piecewise_linear_profile():
    pts = [(0.0, 0.0), (0.0, 5.0)]
    controls = [(0.0, 0.0), (1.0, 2.0), (3.0, 2.0), (4.0, 0.0)]
    pf = PathFollow(pts, 1.0, profile=controls)
    assert abs(pf.profile_integral() - 5.0) <= 1e-9
    assert pf.velocity(0.0) == 0.0
    assert pf.velocity(-1.0) == 0.0 and pf.velocity(99.0) == 0.0


def test_time_arc_roundtrip():
    pts = make_polyline(seed=13, n=15)
    pf = PathFollow(pts, 0.5, profile="smoothstep", duration=3.0)
    rng = random.Random(31)
    for _ in range(500):
        t = rng.uniform(0.0, 3.0)
        s = pf.arc_at_time(t)
        t2 = pf.time_at_arc(s)
        assert abs(t2 - t) <= 1e-9
        assert abs(pf.arc_at_time(t2) - s) <= 1e-12


def test_bad_profile_raises():
    pts = [(0.0, 0.0), (1.0, 0.0)]
    with pytest.raises(ProfileError):
        PathFollow(pts, 0.1, profile="nonsense")
    with pytest.raises(ProfileError):
        PathFollow(pts, 0.1, profile=lambda t: 1.0)  # 缺 duration
    with pytest.raises(ProfileError):
        PathFollow(pts, 0.1, profile=[(0.0, 1.0)])  # 控制点不足
    with pytest.raises(ProfileError):
        PathFollow(pts, 0.1, profile=[(0.0, 1.0), (1.0, -1.0)])  # 负速度
    with pytest.raises(ProfileError):
        PathFollow(pts, 0.1, profile=lambda t: -1.0, duration=1.0)


# ---------------------------------------------------------------------------
# 5. 端点钳制不越界
# ---------------------------------------------------------------------------
def test_endpoint_clamping():
    pts = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]
    pf = PathFollow(pts, 0.2)
    assert pf.at(0.0) == (0.0, 0.0)
    assert pf.at(99.0) == (2.0, 0.0)
    assert pf.at(pf.total()) == (2.0, 0.0)
    assert pf.tangent(99.0) == (1.0, 0.0)
    assert pf.tangent(0.0) == (1.0, 0.0)
    assert pf.lookahead_arc(99.0) == pf.total()
    assert pf.arc_at_time(1e9) == pf.total()
    assert pf.time_at_arc(1e9) == pf.duration()


# ---------------------------------------------------------------------------
# 6. 性能：1 万次采样 < 400 ms
# ---------------------------------------------------------------------------
def test_performance_10k_samples():
    pts = make_polyline(seed=17, n=500)
    pf = PathFollow(pts, 1.5)
    rng = random.Random(41)
    ss = [rng.uniform(0.0, pf.total()) for _ in range(10000)]
    best = math.inf
    for _ in range(3):
        t0 = time.perf_counter()
        for s in ss:
            pf.at(s)
            pf.tangent(s)
        best = min(best, time.perf_counter() - t0)
    assert best < 0.4, "1 万次 at+tangent 耗时 %.3f s" % best


# ---------------------------------------------------------------------------
# 7. 非法参数可区分报错
# ---------------------------------------------------------------------------
def test_invalid_points_distinguishable():
    with pytest.raises(InvalidPointError):
        PathFollow([(0.0, 0.0)], 0.2)
    with pytest.raises(InvalidPointError):
        PathFollow([(0.0, 0.0), (0.0, 0.0)], 0.2)  # 零长段
    with pytest.raises(InvalidPointError):
        PathFollow([(0.0, float("nan")), (1.0, 0.0)], 0.2)
    assert issubclass(InvalidPointError, ValueError)


def test_invalid_lookahead_distinguishable():
    pts = [(0.0, 0.0), (1.0, 0.0)]
    with pytest.raises(NonPositiveLookaheadError):
        PathFollow(pts, 0.0)
    with pytest.raises(NonPositiveLookaheadError):
        PathFollow(pts, -1.0)
    with pytest.raises(InvalidLookaheadError):
        PathFollow(pts, float("nan"))
    with pytest.raises(InvalidLookaheadError):
        PathFollow(pts, float("inf"))
    with pytest.raises(TypeError):
        PathFollow(pts, "1.0")
    # 类别可区分：非正 vs NaN 是不同异常
    assert NonPositiveLookaheadError is not InvalidLookaheadError
    assert issubclass(NonPositiveLookaheadError, InvalidLookaheadError)
    assert issubclass(InvalidLookaheadError, ValueError)


def test_invalid_arc_distinguishable():
    pf = PathFollow([(0.0, 0.0), (1.0, 0.0)], 0.2)
    with pytest.raises(InvalidArcError):
        pf.at(-0.1)
    with pytest.raises(InvalidArcError):
        pf.at(float("nan"))
    with pytest.raises(InvalidArcError):
        pf.tangent(float("nan"))
    assert issubclass(InvalidArcError, ValueError)


# ---------------------------------------------------------------------------
# 8. 其他确定性 / 类型约定
# ---------------------------------------------------------------------------
def test_determinism_and_types():
    pf = PathFollow([(0.0, 0.0), (1.0, 1.0)], 0.3)
    a1, a2 = pf.at(0.5), pf.at(0.5)
    assert a1 == a2
    assert isinstance(a1, tuple) and all(isinstance(v, float) for v in a1)
    t1 = pf.tangent(0.5)
    assert isinstance(t1, tuple) and len(t1) == 2
    assert isinstance(pf.total(), float) and pf.total() > 0.0


def test_state_helper():
    pts = [(0.0, 0.0), (1.0, 0.0)]
    pf = PathFollow(pts, 0.2, profile="constant", duration=1.0)
    pos, tan, vel = pf.state(0.5)
    assert pos == (0.5, 0.0)
    assert tan == (1.0, 0.0)
    assert abs(vel - 1.0) <= 1e-12  # 归一化后恒速 = 总弧长 / T
