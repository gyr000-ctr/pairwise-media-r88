"""pathfollow 核心实现。

仅使用 Python 标准库。

功能：
  * 折线点列 -> 累积弧长表，弧长参数化采用二分查找（与线性扫描同构）。
  * 位置 ``at(s)`` / 单位切线 ``tangent(s)`` 由弧长分段线性插值给出。
  * 前瞻：目标点、前瞻段、前瞻段与已走过路径的相交检测、安全前瞻。
  * 可配速度剖面（内置形状 / 可调用对象 / 分段线性控制点），归一化后
    其时间积分严格等于路径总弧长。
  * 端点钳制、非法参数的可区分报错。
"""

from bisect import bisect_right
import math

__all__ = [
    "PathFollow",
    "PathFollowError",
    "InvalidPointError",
    "InvalidLookaheadError",
    "NonPositiveLookaheadError",
    "InvalidArcError",
    "ProfileError",
    "BUILTIN_PROFILES",
]


# ---------------------------------------------------------------------------
# 异常体系：均继承 ValueError，既可以被宽泛捕获，也可以按类别区分。
# ---------------------------------------------------------------------------
class PathFollowError(ValueError):
    """pathfollow 所有取值错误的基类。"""


class InvalidPointError(PathFollowError):
    """路径点列非法（点数不足、坐标非有限值、出现零长段等）。"""


class InvalidLookaheadError(PathFollowError):
    """前瞻距离非法（NaN/无穷/类型错误）。"""


class NonPositiveLookaheadError(InvalidLookaheadError):
    """前瞻距离小于等于零。"""


class InvalidArcError(PathFollowError):
    """弧长参数 s 非法（负值、NaN 等）。"""


class ProfileError(PathFollowError):
    """速度剖面配置非法。"""


BUILTIN_PROFILES = ("constant", "smoothstep", "triangle", "trapezoid")

_EPS = 1e-12


def _is_real(x):
    return isinstance(x, (int, float)) and math.isfinite(x)


# ---------------------------------------------------------------------------
# 二维线段求交：返回交点列表（0/1/2 个点；2 个点表示共线重叠区间）。
# ---------------------------------------------------------------------------
def _intersection_points(a, b, c, d):
    ax, ay = a
    bx, by = b
    cx, cy = c
    dx, dy = d
    rx, ry = bx - ax, by - ay
    sx, sy = dx - cx, dy - cy
    r_len2 = rx * rx + ry * ry
    s_len2 = sx * sx + sy * sy
    if r_len2 == 0.0 or s_len2 == 0.0:
        # 退化线段：仅处理端点落在另一线段上的情形。
        pts = []
        if r_len2 == 0.0 and _point_on_segment(a, c, d):
            pts.append((ax, ay))
        if s_len2 == 0.0 and _point_on_segment(c, a, b):
            pts.append((cx, cy))
        return pts
    denom = rx * sy - ry * sx
    scale = math.sqrt(r_len2) * math.sqrt(s_len2)
    tol = _EPS * (1.0 + abs(ax) + abs(ay) + abs(bx) + abs(by)
                  + abs(cx) + abs(cy) + abs(dx) + abs(dy))
    qx, qy = cx - ax, cy - ay
    if abs(denom) > _EPS * scale:
        # 非平行：求参数 r、u。
        r = (qx * sy - qy * sx) / denom
        u = (qx * ry - qy * rx) / denom
        if r >= -1e-10 and r <= 1.0 + 1e-10 and u >= -1e-10 and u <= 1.0 + 1e-10:
            r = min(1.0, max(0.0, r))
            return [(ax + rx * r, ay + ry * r)]
        return []
    # 平行：不共线则无交点。
    if abs(qx * ry - qy * rx) > tol:
        return []
    # 共线：投影到 AB 方向求重叠区间。
    r1 = (qx * rx + qy * ry) / r_len2
    r2 = ((dx - ax) * rx + (dy - ay) * ry) / r_len2
    lo = max(0.0, min(r1, r2))
    hi = min(1.0, max(r1, r2))
    if hi < lo - 1e-10:
        return []
    lo = max(lo, 0.0)
    hi = min(hi, 1.0)
    if hi - lo <= 1e-12:
        return [(ax + rx * lo, ay + ry * lo)]
    return [(ax + rx * lo, ay + ry * lo), (ax + rx * hi, ay + ry * hi)]


def _point_on_segment(p, a, b):
    px, py = p
    ax, ay = a
    bx, by = b
    if abs((bx - ax) * (py - ay) - (by - ay) * (px - ax)) > _EPS * (
            1.0 + abs(ax) + abs(ay) + abs(bx) + abs(by)):
        return False
    return (min(ax, bx) - 1e-10 <= px <= max(ax, bx) + 1e-10
            and min(ay, by) - 1e-10 <= py <= max(ay, by) + 1e-10)


def _adaptive_simpson_leaves(f, a, b, tol=1e-11, depth=24):
    """自适应 Simpson 积分，返回叶子区间 [(t0, t1, integral), ...]。

    叶子之和即全区间积分，叶子边界同时充当时间-弧长累积表节点。
    """
    fa = f(a)
    fb = f(b)
    m = (a + b) * 0.5
    fm = f(m)
    whole = (b - a) * (fa + 4.0 * fm + fb) / 6.0
    tol *= max(1.0, abs(whole))
    leaves = []

    def rec(aa, bb, faa, fmm, fbb, sw, ttl, dep):
        mm = (aa + bb) * 0.5
        lm = (aa + mm) * 0.5
        rm = (mm + bb) * 0.5
        flm = f(lm)
        frm = f(rm)
        sl = (mm - aa) * (faa + 4.0 * flm + fmm) / 6.0
        sr = (bb - mm) * (fmm + 4.0 * frm + fbb) / 6.0
        delta = sl + sr - sw
        if dep <= 0 or abs(delta) <= 15.0 * ttl:
            leaves.append((aa, bb, sl + sr + delta / 15.0))
            return
        rec(aa, mm, faa, flm, fmm, sl, ttl * 0.5, dep - 1)
        rec(mm, bb, fmm, frm, fbb, sr, ttl * 0.5, dep - 1)

    rec(a, b, fa, fm, fb, whole, tol, depth)
    return leaves


class _PiecewiseLinearShape:
    """分段线性速度形状（控制点 native 时间区间 [0, tmax]）。"""

    def __init__(self, controls):
        ts = [float(t) for t, _ in controls]
        vs = [float(v) for _, v in controls]
        if len(ts) < 2:
            raise ProfileError("速度剖面至少需要 2 个控制点")
        if any(ts[i + 1] <= ts[i] for i in range(len(ts) - 1)):
            raise ProfileError("速度剖面控制点时间必须严格递增")
        if any(v < 0.0 for v in vs):
            raise ProfileError("速度剖面不能出现负速度")
        self.ts = ts
        self.vs = vs
        self.tmax = ts[-1]

    def at_native(self, x):
        ts, vs = self.ts, self.vs
        if x <= ts[0]:
            return vs[0]
        if x >= ts[-1]:
            return vs[-1]
        i = bisect_right(ts, x) - 1
        r = (x - ts[i]) / (ts[i + 1] - ts[i])
        return vs[i] + (vs[i + 1] - vs[i]) * r

    def __call__(self, t):  # 由 PathFollow 包一层 native 时间映射
        return self.at_native(t)


class PathFollow:
    """折线路径的弧长参数化跟随器。

    参数
    ----
    points: 至少 2 个 ``(x, y)`` 点组成的可迭代对象，相邻点不得重合。
    lookahead: 前瞻距离，必须为正的有限实数。
    profile: 可选速度剖面，取值为：
        * None —— 恒速剖面；
        * str —— ``constant`` / ``smoothstep`` / ``triangle`` / ``trapezoid``；
        * callable —— ``f(t) >= 0``，配合 ``duration`` 使用；
        * ``[(t, v), ...]`` —— 分段线性控制点。
    duration: 剖面总时间 T，缺省为 1.0（callable 剖面必须显式给出）。
    """

    # -- 构造 ---------------------------------------------------------------
    def __init__(self, points, lookahead, profile=None, duration=None):
        self._points = self._validate_points(points)
        self._lookahead = self._validate_lookahead(lookahead)

        cum = [0.0]
        seg = []  # (dx, dy, length, ux, uy)
        n = len(self._points)
        for k in range(n - 1):
            ax, ay = self._points[k]
            bx, by = self._points[k + 1]
            dx, dy = bx - ax, by - ay
            length = math.hypot(dx, dy)
            if length <= 0.0:
                raise InvalidPointError(
                    "第 %d 个线段长度为 0，相邻路径点不得重合" % k)
            cum.append(cum[-1] + length)
            seg.append((dx, dy, length, dx / length, dy / length))
        self._cum = cum
        self._seg = seg
        self._total = cum[-1]
        if not (self._total > 0.0):
            raise InvalidPointError("路径总弧长必须为正")

        self._profile_name = None
        self.set_profile(profile, duration)

    @staticmethod
    def _validate_points(points):
        try:
            raw = list(points)
        except TypeError as exc:
            raise TypeError("points 必须是 (x, y) 点的可迭代对象") from exc
        if len(raw) < 2:
            raise InvalidPointError("路径至少需要 2 个点")
        pts = []
        for k, p in enumerate(raw):
            try:
                x, y = p
            except (TypeError, ValueError) as exc:
                raise InvalidPointError(
                    "第 %d 个点必须是 (x, y) 二元组" % k) from exc
            if not _is_real(x) or not _is_real(y):
                raise InvalidPointError(
                    "第 %d 个点坐标必须是有限实数" % k)
            pts.append((float(x), float(y)))
        return pts

    @staticmethod
    def _validate_lookahead(lookahead):
        if not isinstance(lookahead, (int, float)) or isinstance(lookahead, bool):
            raise TypeError("lookahead 必须是实数类型，得到 %r" % type(lookahead).__name__)
        if math.isnan(lookahead):
            raise InvalidLookaheadError("lookahead 不能为 NaN")
        if math.isinf(lookahead):
            raise InvalidLookaheadError("lookahead 不能为无穷大")
        if lookahead <= 0.0:
            raise NonPositiveLookaheadError(
                "lookahead 必须为正数（> 0），得到 %r" % lookahead)
        return float(lookahead)

    def _validate_s(self, s):
        if not isinstance(s, (int, float)) or isinstance(s, bool):
            raise TypeError("弧长 s 必须是实数类型，得到 %r" % type(s).__name__)
        if math.isnan(s):
            raise InvalidArcError("弧长 s 不能为 NaN")
        if s < 0.0:
            raise InvalidArcError("弧长 s 不能为负，得到 %r" % s)
        return float(s)

    # -- 弧长定位：累积弧长表 + 二分查找 -----------------------------------
    def _locate_bisect(self, s):
        """返回 (段号 i, 段内插值参数 t)，s 已钳制时 t 取 1.0。"""
        cum = self._cum
        nseg = len(self._seg)
        if s >= self._total:
            return nseg - 1, 1.0
        i = bisect_right(cum, s) - 1
        if i < 0:
            i = 0
        elif i >= nseg:
            i = nseg - 1
        s0, s1 = cum[i], cum[i + 1]
        t = (s - s0) / (s1 - s0)
        return i, t

    def _locate_scan(self, s):
        """线性扫描参考实现，供一致性校验。"""
        cum = self._cum
        nseg = len(self._seg)
        if s >= self._total:
            return nseg - 1, 1.0
        for i in range(nseg):
            if s < cum[i + 1]:
                t = (s - cum[i]) / (cum[i + 1] - cum[i])
                return i, t
        return nseg - 1, 1.0

    # -- 位置 / 切线 --------------------------------------------------------
    def at(self, s):
        """弧长 s 处的位置，返回 ``(x, y)`` 浮点二元组；越界钳制到端点。"""
        s = self._validate_s(s)
        i, t = self._locate_bisect(s)
        ax, ay = self._points[i]
        bx, by = self._points[i + 1]
        return (ax + (bx - ax) * t, ay + (by - ay) * t)

    def tangent(self, s):
        """弧长 s 处的单位切线，返回 ``(ux, uy)``；越界钳制到端点切线。"""
        s = self._validate_s(s)
        i, _ = self._locate_bisect(s)
        return (self._seg[i][3], self._seg[i][4])

    def total(self):
        """路径总弧长。"""
        return self._total

    length = total  # 别名

    # -- 前瞻 ---------------------------------------------------------------
    def lookahead_arc(self, s):
        """前瞻目标弧长 min(s + lookahead, total)。"""
        s = self._validate_s(s)
        end = s + self._lookahead
        if end >= self._total:
            return self._total
        return end

    target_arc = lookahead_arc

    def lookahead_point(self, s):
        """前瞻目标点。"""
        return self.at(self.lookahead_arc(s))

    def lookahead_segment(self, s):
        """前瞻段 (当前点, 前瞻目标点)。"""
        s = self._validate_s(s)
        return self.at(s), self.at(self.lookahead_arc(s))

    def _traversed_segments(self, s):
        """已走过路径对应的线段（含当前段的已走部分）。"""
        i, t = self._locate_bisect(s)
        for j in range(i):
            yield self._points[j], self._points[j + 1]
        yield self._points[i], self.at(s)
        # t == 1.0 时当前段已走完，再补上完整的当前段，避免漏掉边界。
        if t >= 1.0 and i + 1 < len(self._seg):
            yield self._points[i + 1], self._points[i + 1]

    def lookahead_intersects(self, s):
        """前瞻段是否与已走过的路径相交（起点处的自然接触不算）。"""
        s = self._validate_s(s)
        start, end = self.lookahead_segment(s)
        tol = 1e-10 * (1.0 + math.hypot(start[0], start[1]))
        for c, d in self._traversed_segments(s):
            for q in _intersection_points(start, end, c, d):
                if math.hypot(q[0] - start[0], q[1] - start[1]) > tol:
                    return True
        return False

    def intersects_traversed(self, s):
        """``lookahead_intersects`` 的别名。"""
        return self.lookahead_intersects(s)

    def lookahead_valid(self, s):
        """前瞻段不与已走过路径相交时为 True。"""
        return not self.lookahead_intersects(s)

    def safe_lookahead_arc(self, s):
        """二分收缩出不相交的最大前瞻目标弧长。"""
        s = self._validate_s(s)
        if not self.lookahead_intersects(s):
            return self.lookahead_arc(s)
        lo, hi = s, self.lookahead_arc(s)
        start = self.at(s)
        tol = 1e-10 * (1.0 + math.hypot(start[0], start[1]))
        for _ in range(40):
            mid = (lo + hi) * 0.5
            if mid <= s:
                break
            end = self.at(mid)
            hit = False
            for c, d in self._traversed_segments(s):
                for q in _intersection_points(start, end, c, d):
                    if math.hypot(q[0] - start[0], q[1] - start[1]) > tol:
                        hit = True
                        break
                if hit:
                    break
            if hit:
                hi = mid
            else:
                lo = mid
        return lo

    # 便捷别名
    def lookahead(self, s):
        return self.lookahead_point(s)

    def target(self, s):
        return self.lookahead_point(s)

    target_point = lookahead_point

    # -- 速度剖面 -----------------------------------------------------------
    def set_profile(self, profile=None, duration=None):
        """配置速度剖面并归一化，使 ∫v dt 严格等于总弧长。"""
        if duration is not None:
            if not isinstance(duration, (int, float)) or isinstance(duration, bool):
                raise TypeError("duration 必须是实数")
            if not math.isfinite(duration) or duration <= 0.0:
                raise ProfileError("duration 必须为正的有限实数")
            duration = float(duration)

        if profile is None:
            name, shape, t_native, native_leaves = "constant", None, 1.0, None
        elif isinstance(profile, str):
            if profile not in BUILTIN_PROFILES:
                raise ProfileError(
                    "未知内置剖面 %r，可选 %s" % (profile, BUILTIN_PROFILES))
            name, shape, t_native, native_leaves = profile, None, 1.0, None
        elif callable(profile):
            if duration is None:
                raise ProfileError("callable 速度剖面必须提供 duration")
            name, shape, t_native, native_leaves = "custom", profile, duration, None
        elif isinstance(profile, (list, tuple)):
            shape = _PiecewiseLinearShape(profile)
            name, t_native, native_leaves = "piecewise", shape.tmax, None
        else:
            raise ProfileError("不支持的速度剖面类型 %r" % type(profile).__name__)

        T = duration if duration is not None else 1.0
        time_scale = T / t_native

        if isinstance(shape, _PiecewiseLinearShape):
            # 分段线性：解析积分，native 叶子映射到实际时间轴。
            raw_leaves = []
            ts, vs = shape.ts, shape.vs
            for k in range(len(ts) - 1):
                t0 = ts[k] * time_scale
                t1 = ts[k + 1] * time_scale
                raw_leaves.append((t0, t1, 0.5 * (vs[k] + vs[k + 1]) * (t1 - t0)))

            def raw_f(t, _s=shape, _scale=time_scale):
                return _s.at_native(t / _scale)
        else:
            raw_f = self._build_shape(name, T, shape)
            raw_leaves = _adaptive_simpson_leaves(raw_f, 0.0, T)

        total_raw = sum(item[2] for item in raw_leaves)
        if not math.isfinite(total_raw) or total_raw <= 0.0:
            raise ProfileError("速度剖面积分必须为正的有限值")
        scale = self._total / total_raw

        # 时间 -> 弧长累积表（叶子边界 + 归一化积分），末尾强制等于总弧长。
        t_nodes = [0.0]
        s_nodes = [0.0]
        acc = 0.0
        for t0, t1, integ in raw_leaves:
            acc += integ * scale
            t_nodes.append(t1)
            s_nodes.append(acc)
        s_nodes[-1] = self._total

        self._profile_name = name
        self._raw_velocity = raw_f
        self._velocity_scale = scale
        self._duration = T
        self._t_nodes = t_nodes
        self._s_nodes = s_nodes
        return self

    @staticmethod
    def _build_shape(name, T, shape):
        if name == "custom":
            def f(t, _shape=shape):
                v = _shape(t)
                if not _is_real(v) or v < 0.0:
                    raise ProfileError("速度剖面返回值必须为非负有限实数")
                return float(v)
            return f
        if name == "constant":
            def f(t):
                return 1.0
            return f
        if name == "smoothstep":
            def f(t, _T=T):
                tau = t / _T
                return 3.0 * tau * tau - 2.0 * tau * tau * tau
            return f
        if name == "triangle":
            def f(t, _T=T):
                tau = t / _T
                return 2.0 * tau if tau < 0.5 else 2.0 * (1.0 - tau)
            return f
        if name == "trapezoid":
            a, b = 0.1, 0.1

            def f(t, _T=T, _a=a, _b=b):
                tau = t / _T
                if tau < _a:
                    return tau / _a
                if tau > 1.0 - _b:
                    return max(0.0, (1.0 - tau) / _b)
                return 1.0
            return f
        raise ProfileError("未知内置剖面 %r" % name)

    def velocity(self, t):
        """时刻 t 的速度（区间外钳制为 0）。"""
        if not isinstance(t, (int, float)) or isinstance(t, bool):
            raise TypeError("时间 t 必须是实数类型")
        if math.isnan(t):
            raise ProfileError("时间 t 不能为 NaN")
        if t < 0.0 or t > self._duration:
            return 0.0
        return self._velocity_scale * self._raw_velocity(float(t))

    speed = velocity

    def duration(self):
        """速度剖面总时间 T。"""
        return self._duration

    total_time = duration

    def profile_integral(self):
        """对归一化后的速度剖面重新做一次独立高精度积分。"""
        leaves = _adaptive_simpson_leaves(self.velocity, 0.0, self._duration)
        return sum(item[2] for item in leaves)

    def arc_at_time(self, t):
        """时间 t 对应的弧长 s(t)，累积表 + 二分查找，端点钳制。"""
        if not isinstance(t, (int, float)) or isinstance(t, bool):
            raise TypeError("时间 t 必须是实数类型")
        if math.isnan(t):
            raise ProfileError("时间 t 不能为 NaN")
        if t <= 0.0:
            return 0.0
        if t >= self._duration:
            return self._total
        nodes = self._t_nodes
        i = bisect_right(nodes, t) - 1
        if i < 0:
            return 0.0
        if i >= len(nodes) - 1:
            return self._total
        t0, t1 = nodes[i], nodes[i + 1]
        r = (t - t0) / (t1 - t0)
        s0, s1 = self._s_nodes[i], self._s_nodes[i + 1]
        return s0 + (s1 - s0) * r

    s_at_time = arc_at_time

    def time_at_arc(self, s):
        """弧长 s 对应的时刻（arc_at_time 的逆），端点钳制。"""
        s = self._validate_s(s)
        if s <= 0.0:
            return 0.0
        if s >= self._total:
            return self._duration
        nodes = self._s_nodes
        i = bisect_right(nodes, s) - 1
        if i < 0:
            return 0.0
        if i >= len(nodes) - 1:
            return self._duration
        s0, s1 = nodes[i], nodes[i + 1]
        r = (s - s0) / (s1 - s0)
        t0, t1 = self._t_nodes[i], self._t_nodes[i + 1]
        return t0 + (t1 - t0) * r

    t_at_arc = time_at_arc

    def at_time(self, t):
        """时刻 t 路径上的位置。"""
        return self.at(self.arc_at_time(t))

    def state(self, t):
        """时刻 t 的 (位置, 单位切线, 速度)。"""
        s = self.arc_at_time(t)
        return self.at(s), self.tangent(s), self.velocity(t)

    sample = state
