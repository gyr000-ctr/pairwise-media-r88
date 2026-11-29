"""formationrotate 核心实现：编队旋转（任意轴 + 半径与顺序保持）。

仅使用 Python 标准库。

设计说明
--------
* 槽位支持二维 ``(x, y)`` 与三维 ``(x, y, z)``，构造时统一转成浮点元组，
  内部只读；``rotate`` / ``translate`` 等均返回新列表，绝不修改原编队。
* ``rotate`` 直接按旋转矩阵变换槽位：二维使用标准旋转矩阵，三维使用
  轴角（Rodrigues）旋转矩阵；默认轴为 ``+z``。与解析式误差在 1e-15
  量级（受浮点舍入限制）。
* 角度若落在 ``2π`` 的非零整数倍附近（``|余量| <= FULL_TURN_EPS``）则视为
  恒等变换，保证“转一整圈回到原位”不受浮点噪声影响。
* 顺序保持：输出列表与输入槽位一一对应（索引 ``i`` 始终对应原槽位
  ``i``）；刚体旋转保持所有槽位间距离，因此相对（角向）顺序也不变。
  ``angular_order`` / ``radial_order`` 可用于显式校验。
* 半径保持：``bounding_radius`` 返回最小包围圆（二维）/ 最小包围球
  （三维）的半径；``centroid`` 返回质心。刚体旋转下二者严格不变。
* 任意轴：``rotate(angle, axis=...)``、``rotate_axis``、``rotate_about``；
  轴会被归一化，非法轴（零轴、非有限分量、维度错误、类型错误）通过不同
  异常类区分。
* 四元数：四元数统一表示为 ``(w, x, y, z)``；``quaternion`` 由轴角构造，
  ``slerp`` 做最短弧球面插值并在返回前单位化，``rotate_interpolated`` /
  ``interpolate`` 用插值四元数把槽位旋转 ``t`` 比例。
* 间距：``min_distance`` 计算与另一编队（或内部）的最小槽位间距，刚体
  变换下严格不变；``clearance`` 计算两个编队最小包围球之间的间隙，绕
  同一刚体变换旋转时严格不变。
* 非法输入均可区分：所有异常继承 ``ValueError``；类型/维度类异常同时
  继承 ``TypeError``，便于按类别捕获。
"""

import math
from itertools import combinations
from numbers import Real
from random import Random

__all__ = [
    "FormationRotate",
    # 异常
    "FormationRotateError",
    "InvalidSlotsError",
    "SlotsTypeError",
    "EmptySlotsError",
    "InvalidPointError",
    "DimensionMismatchError",
    "InvalidAngleError",
    "InvalidAngleTypeError",
    "InvalidOffsetError",
    "InvalidOffsetTypeError",
    "InvalidCenterError",
    "InvalidAxisError",
    "AxisTypeError",
    "AxisDimensionError",
    "NonFiniteAxisError",
    "ZeroAxisError",
    "InvalidQuaternionError",
    "QuaternionTypeError",
    "QuaternionDimensionError",
    "NonFiniteQuaternionError",
    "ZeroQuaternionError",
    "InvalidInterpolationError",
    # 纯函数
    "normalize_axis",
    "rotation_matrix_2d",
    "rotation_matrix",
    "quaternion_from_axis_angle",
    "quaternion_to_matrix",
    "normalize_quaternion",
    "slerp",
    "minimum_enclosing_radius",
    "min_pairwise_distance",
    "FULL_TURN_EPS",
]

_TWO_PI = 2.0 * math.pi
#: 与 ``2π`` 的非零整数倍相差不超过该值即视为恒等旋转。
FULL_TURN_EPS = 1e-8
#: 点是否在包围球内的相对容差。
_GEO_EPS = 1e-12


# ---------------------------------------------------------------------------
# 异常体系：全部继承 ValueError，类型/维度类同时继承 TypeError。
# 这样既可以用 ``except ValueError`` 宽泛捕获，也可以按类别精确区分。
# ---------------------------------------------------------------------------
class FormationRotateError(ValueError):
    """formationrotate 所有输入错误的基类。"""


class InvalidSlotsError(FormationRotateError):
    """槽位集合非法（空、类型错误、元素非法、维度不一致等）。"""


class SlotsTypeError(InvalidSlotsError, TypeError):
    """槽位集合本身不是可迭代对象（或为字符串）。"""


class EmptySlotsError(InvalidSlotsError):
    """槽位集合为空。"""


class InvalidPointError(InvalidSlotsError):
    """槽位坐标不是有限实数。"""


class DimensionMismatchError(InvalidSlotsError):
    """槽位维度不一致，或不是 2/3 维。"""


class InvalidAngleError(FormationRotateError):
    """旋转角度非法（NaN、无穷、非实数）。"""


class InvalidAngleTypeError(InvalidAngleError, TypeError):
    """旋转角度不是实数类型。"""


class InvalidOffsetError(FormationRotateError):
    """平移/中心偏移非法（维度不符、非有限分量）。"""


class InvalidOffsetTypeError(InvalidOffsetError, TypeError):
    """平移/中心偏移不是可迭代的实数序列。"""


class InvalidCenterError(InvalidOffsetError):
    """旋转中心非法（维度不符或非有限分量）。"""


class InvalidAxisError(FormationRotateError):
    """旋转轴非法。"""


class AxisTypeError(InvalidAxisError, TypeError):
    """旋转轴不是可迭代的实数序列（或为无法识别的字符串）。"""


class AxisDimensionError(InvalidAxisError):
    """旋转轴维度与编队维度不匹配。"""


class NonFiniteAxisError(InvalidAxisError):
    """旋转轴含 NaN / 无穷分量。"""


class ZeroAxisError(InvalidAxisError):
    """旋转轴为零向量。"""


class InvalidQuaternionError(FormationRotateError):
    """四元数非法。"""


class QuaternionTypeError(InvalidQuaternionError, TypeError):
    """四元数不是可迭代的实数序列。"""


class QuaternionDimensionError(InvalidQuaternionError):
    """四元数不是 4 个分量。"""


class NonFiniteQuaternionError(InvalidQuaternionError):
    """四元数含 NaN / 无穷分量。"""


class ZeroQuaternionError(InvalidQuaternionError):
    """四元数为零向量，无法单位化。"""


class InvalidInterpolationError(FormationRotateError):
    """插值参数非法（非实数或非有限值）。"""


# ---------------------------------------------------------------------------
# 基础解析工具
# ---------------------------------------------------------------------------
def _is_real(x):
    return isinstance(x, Real) and not isinstance(x, bool)


def _parse_scalar(value, error_cls, type_cls, name):
    """把标量解析成有限 float；类型错误与取值错误分别报错。"""
    if isinstance(value, bool) or not isinstance(value, Real):
        raise type_cls("%s 必须是实数，得到 %r" % (name, value))
    number = float(value)
    if not math.isfinite(number):
        raise error_cls("%s 必须是有限实数，得到 %r" % (name, value))
    return number


def _parse_vector(value, dim, error_cls, type_cls, name):
    """解析长度为 dim 的有限实数序列，返回 float 元组。"""
    if isinstance(value, (str, bytes)) or not hasattr(value, "__iter__"):
        raise type_cls("%s 必须是长度为 %d 的实数序列，得到 %r"
                       % (name, dim, value))
    try:
        items = tuple(value)
    except TypeError:
        raise type_cls("%s 必须是长度为 %d 的实数序列，得到 %r"
                       % (name, dim, value)) from None
    if len(items) != dim:
        raise error_cls("%s 的维度必须为 %d，实际为 %d"
                        % (name, dim, len(items)))
    out = []
    for k, item in enumerate(items):
        if isinstance(item, bool) or not isinstance(item, Real):
            raise type_cls("%s 的第 %d 个分量不是实数：%r"
                           % (name, k, item))
        number = float(item)
        if not math.isfinite(number):
            raise error_cls("%s 的第 %d 个分量不是有限值：%r"
                            % (name, k, item))
        out.append(number)
    return tuple(out)


def _parse_quaternion(value):
    """解析四元数为 4 维 float 元组（不做单位化，允许零向量）。"""
    if isinstance(value, (str, bytes)) or not hasattr(value, "__iter__"):
        raise QuaternionTypeError("四元数必须是 4 个实数的序列，得到 %r"
                                  % (value,))
    try:
        items = tuple(value)
    except TypeError:
        raise QuaternionTypeError("四元数必须是 4 个实数的序列，得到 %r"
                                  % (value,)) from None
    if len(items) != 4:
        raise QuaternionDimensionError("四元数必须包含 4 个分量，实际为 %d"
                                       % len(items))
    out = []
    for k, item in enumerate(items):
        if isinstance(item, bool) or not isinstance(item, Real):
            raise QuaternionTypeError("四元数的第 %d 个分量不是实数：%r"
                                      % (k, item))
        number = float(item)
        if not math.isfinite(number):
            raise NonFiniteQuaternionError("四元数的第 %d 个分量不是有限值：%r"
                                           % (k, item))
        out.append(number)
    return tuple(out)


# ---------------------------------------------------------------------------
# 轴 / 旋转矩阵 / 四元数（纯函数）
# ---------------------------------------------------------------------------
_AXIS_NAMES = {
    "x": (1.0, 0.0, 0.0),
    "+x": (1.0, 0.0, 0.0),
    "y": (0.0, 1.0, 0.0),
    "+y": (0.0, 1.0, 0.0),
    "z": (0.0, 0.0, 1.0),
    "+z": (0.0, 0.0, 1.0),
    "-z": (0.0, 0.0, -1.0),
}


def normalize_axis(axis, dim=3):
    """把旋转轴归一化为 3 维单位向量并做完整校验。

    返回 ``(nx, ny, nz)``。二维编队（``dim == 2``）要求轴平行于 z 轴，
    即只允许绕 ``+z`` 或 ``-z`` 旋转（对应正向 / 反向以及 Z 翻转）。
    """
    if axis is None:
        return (0.0, 0.0, 1.0)
    if isinstance(axis, str):
        key = axis.strip().lower()
        if key not in _AXIS_NAMES:
            raise AxisTypeError("无法识别的轴名称 %r，可用 x / y / z / -z"
                                % (axis,))
        vector = _AXIS_NAMES[key]
    else:
        if isinstance(axis, (bytes, bytearray)) or not hasattr(axis, "__iter__"):
            raise AxisTypeError("旋转轴必须是实数序列，得到 %r" % (axis,))
        try:
            items = tuple(axis)
        except TypeError:
            raise AxisTypeError("旋转轴必须是实数序列，得到 %r"
                                % (axis,)) from None
        if len(items) != 3:
            raise AxisDimensionError("旋转轴必须是三维向量，实际维度为 %d"
                                     % len(items))
        values = []
        for k, item in enumerate(items):
            if isinstance(item, bool) or not isinstance(item, Real):
                raise AxisTypeError("旋转轴的第 %d 个分量不是实数：%r"
                                    % (k, item))
            number = float(item)
            if not math.isfinite(number):
                raise NonFiniteAxisError("旋转轴的第 %d 个分量不是有限值：%r"
                                         % (k, item))
            values.append(number)
        vector = tuple(values)

    nx, ny, nz = vector
    norm = math.sqrt(nx * nx + ny * ny + nz * nz)
    if norm == 0.0:
        raise ZeroAxisError("旋转轴不能是零向量")
    nx, ny, nz = nx / norm, ny / norm, nz / norm
    if dim == 2 and (abs(nx) > 1e-12 or abs(ny) > 1e-12):
        raise AxisDimensionError(
            "二维编队只能绕 z 轴旋转，得到轴 (%.6g, %.6g, %.6g)"
            % (nx, ny, nz))
    return (nx, ny, nz)


def _axis_sign(axis, dim):
    """二维旋转的符号：+1 表示绕 +z，-1 表示绕 -z。"""
    nx, ny, nz = normalize_axis(axis, dim)
    if dim == 2:
        return 1.0 if nz >= 0.0 else -1.0
    return (nx, ny, nz)


def _is_full_turn(angle):
    """判断角度是否落在 ``2π`` 的非零整数倍附近。"""
    if angle == 0.0:
        return False
    remainder = math.remainder(angle, _TWO_PI)
    if abs(remainder) > FULL_TURN_EPS:
        return False
    return round(angle / _TWO_PI) != 0


def rotation_matrix_2d(angle, axis=None):
    """二维旋转矩阵 ``((c, -s), (s, c))``；``axis`` 只用于确定旋向。"""
    angle = _parse_scalar(angle, InvalidAngleError, InvalidAngleTypeError,
                          "角度")
    sign = _axis_sign(axis, 2)
    if _is_full_turn(angle):
        return ((1.0, 0.0), (0.0, 1.0))
    c = math.cos(angle)
    s = sign * math.sin(angle)
    return ((c, -s), (s, c))


def _rotation_matrix_3d(angle, axis):
    nx, ny, nz = normalize_axis(axis, 3)
    if _is_full_turn(angle):
        return ((1.0, 0.0, 0.0),
                (0.0, 1.0, 0.0),
                (0.0, 0.0, 1.0))
    c = math.cos(angle)
    s = math.sin(angle)
    C = 1.0 - c
    return (
        (nx * nx * C + c, nx * ny * C - nz * s, nx * nz * C + ny * s),
        (ny * nx * C + nz * s, ny * ny * C + c, ny * nz * C - nx * s),
        (nz * nx * C - ny * s, nz * ny * C + nx * s, nz * nz * C + c),
    )


def rotation_matrix(angle, axis=None, dim=None):
    """旋转矩阵。

    ``dim`` 缺省时按轴推断：轴为 ``None`` 或轴为 z 且未指定维度时返回二维
    矩阵；三维轴返回 3x3。若 ``axis`` 为轴名字符串 ``x``/``y``，则推断为
    三维。
    """
    if dim is None:
        if isinstance(axis, str):
            dim = 3 if axis.strip().lower() in ("x", "+x", "y", "+y") else 2
        elif axis is None:
            dim = 2
        else:
            dim = 3
    if dim == 2:
        return rotation_matrix_2d(angle, axis)
    if dim == 3:
        angle = _parse_scalar(angle, InvalidAngleError,
                              InvalidAngleTypeError, "角度")
        return _rotation_matrix_3d(angle, axis)
    raise InvalidAngleError("dim 必须是 2 或 3，得到 %r" % (dim,))


def quaternion_from_axis_angle(a, b=None):
    """由轴角构造单位四元数 ``(w, x, y, z)``。

    同时接受 ``(axis, angle)`` 与 ``(angle, axis)`` 两种调用顺序：若第一个
    参数是序列、第二个是标量，按 ``(axis, angle)`` 解释；反之按
    ``(angle, axis)`` 解释。只给一个参数时沿 ``+z`` 旋转。
    """
    if b is None:
        angle, axis = a, None
    elif isinstance(a, Real) and not isinstance(a, bool):
        # 第一个参数是数值：按 (angle, axis) 解释。
        angle, axis = a, b
    else:
        # 第一个参数是轴（序列或轴名）：按 (axis, angle) 解释。
        axis, angle = a, b
    angle = _parse_scalar(angle, InvalidAngleError, InvalidAngleTypeError,
                          "角度")
    nx, ny, nz = normalize_axis(axis, 3)
    if _is_full_turn(angle):
        return (1.0, 0.0, 0.0, 0.0)
    half = 0.5 * angle
    s = math.sin(half)
    return (math.cos(half), nx * s, ny * s, nz * s)


def normalize_quaternion(q):
    """把四元数单位化；零四元数抛 :class:`ZeroQuaternionError`。"""
    w, x, y, z = _parse_quaternion(q)
    norm = math.sqrt(w * w + x * x + y * y + z * z)
    if norm == 0.0:
        raise ZeroQuaternionError("四元数范数为 0，无法单位化")
    return (w / norm, x / norm, y / norm, z / norm)


def slerp(q0, q1, t):
    """四元数最短弧球面插值，返回单位四元数。

    ``t`` 为实数；``t=0`` 返回 ``q0``，``t=1`` 返回与 ``q0`` 同半球的
    ``q1``。结果在返回前单位化，保证 ``| |q| - 1 | <= 1e-9``。
    """
    t = _parse_scalar(t, InvalidInterpolationError,
                      InvalidInterpolationError, "插值参数 t")
    a = normalize_quaternion(q0)
    b = normalize_quaternion(q1)
    dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    if dot < 0.0:
        # 反向四元数表示同一朝向：取短弧。
        dot = -dot
        b = (-b[0], -b[1], -b[2], -b[3])
    if t <= 0.0:
        return a
    if t >= 1.0:
        return b
    if dot > 1.0:
        dot = 1.0
    if dot > 1.0 - 1e-12:
        # 夹角极小：线性插值后单位化，数值更稳定且仍走短弧。
        blended = tuple((1.0 - t) * a[k] + t * b[k] for k in range(4))
        return normalize_quaternion(blended)
    theta = math.acos(dot)
    sin_theta = math.sin(theta)
    w0 = math.sin((1.0 - t) * theta) / sin_theta
    w1 = math.sin(t * theta) / sin_theta
    blended = tuple(w0 * a[k] + w1 * b[k] for k in range(4))
    return normalize_quaternion(blended)


def quaternion_to_matrix(q):
    """单位四元数 -> 3x3 旋转矩阵（返回嵌套元组）。"""
    w, x, y, z = normalize_quaternion(q)
    xx, yy, zz = x * x, y * y, z * z
    xy, xz, yz = x * y, x * z, y * z
    wx, wy, wz = w * x, w * y, w * z
    return (
        (1.0 - 2.0 * (yy + zz), 2.0 * (xy - wz), 2.0 * (xz + wy)),
        (2.0 * (xy + wz), 1.0 - 2.0 * (xx + zz), 2.0 * (yz - wx)),
        (2.0 * (xz - wy), 2.0 * (yz + wx), 1.0 - 2.0 * (xx + yy)),
    )


# ---------------------------------------------------------------------------
# 几何工具：最小包围球（Welzl 随机增量，固定种子保证确定性）
# ---------------------------------------------------------------------------
def _solve_linear(matrix, rhs):
    """高斯消元求解小规模线性方程组；奇异时返回 None。"""
    n = len(matrix)
    aug = [list(matrix[i]) + [rhs[i]] for i in range(n)]
    scale = 1.0
    for row in matrix:
        for value in row:
            scale = max(scale, abs(value))
    for col in range(n):
        pivot = col
        best = abs(aug[col][col])
        for row in range(col + 1, n):
            value = abs(aug[row][col])
            if value > best:
                best = value
                pivot = row
        if best <= 1e-14 * scale:
            return None
        if pivot != col:
            aug[col], aug[pivot] = aug[pivot], aug[col]
        pv = aug[col][col]
        for row in range(col + 1, n):
            factor = aug[row][col] / pv
            if factor != 0.0:
                for k in range(col, n + 1):
                    aug[row][k] -= factor * aug[col][k]
    solution = [0.0] * n
    for row in range(n - 1, -1, -1):
        total = aug[row][n]
        for k in range(row + 1, n):
            total -= aug[row][k] * solution[k]
        solution[row] = total / aug[row][row]
    return solution


def _ball_through(points):
    """穿过给定支撑点集的最小球；仿射相关或奇异时返回 None。

    支撑点集大小不超过 ``dim + 1``。返回 ``((cx, cy[, cz]), r)``。
    """
    k = len(points)
    dim = len(points[0])
    if k == 1:
        return (tuple(points[0]), 0.0)
    base = points[0]
    d = [tuple(points[i][a] - base[a] for a in range(dim))
         for i in range(1, k)]
    matrix = [[2.0 * sum(d[i][a] * d[j][a] for a in range(dim))
               for j in range(k - 1)] for i in range(k - 1)]
    rhs = [sum(d[i][a] * d[i][a] for a in range(dim)) for i in range(k - 1)]
    alpha = _solve_linear(matrix, rhs)
    if alpha is None:
        return None
    center = [base[a] + sum(alpha[j] * d[j][a] for j in range(k - 1))
              for a in range(dim)]
    radius = math.sqrt(sum((points[0][a] - center[a]) ** 2
                           for a in range(dim)))
    return (tuple(center), radius)


def _contains(ball, point):
    center, radius = ball
    d2 = 0.0
    for a, value in enumerate(point):
        diff = value - center[a]
        d2 += diff * diff
    return d2 <= radius * radius + _GEO_EPS * (1.0 + radius * radius)


def _ball_from_support(points):
    """包围给定支撑点集的最小球（枚举其子集作为判定球）。"""
    dim = len(points[0])
    best = None
    for size in range(1, min(len(points), dim + 1) + 1):
        for subset in combinations(points, size):
            candidate = _ball_through(list(subset))
            if candidate is None:
                continue
            if all(_contains(candidate, p) for p in points):
                if best is None or candidate[1] < best[1]:
                    best = candidate
    if best is None:
        # 理论上不会发生；兜底用包围盒中心。
        center = tuple(sum(p[a] for p in points) / len(points)
                       for a in range(dim))
        radius = max(math.dist(center, p) for p in points)
        best = (center, radius)
    return best


def _min_enclosing_ball(points):
    """最小包围球：固定种子的随机增量（对固定维度期望线性）。"""
    pts = list(points)
    if not pts:
        raise EmptySlotsError("空点集没有包围球")
    dim = len(pts[0])
    Random(0x5EED + dim).shuffle(pts)
    ball = None
    for i, p in enumerate(pts):
        if ball is None or not _contains(ball, p):
            ball = _ball_from_support([p])
            for j in range(i):
                q = pts[j]
                if not _contains(ball, q):
                    ball = _ball_from_support([p, q])
                    for k in range(j):
                        r = pts[k]
                        if not _contains(ball, r):
                            ball = _ball_from_support([p, q, r])
                            if dim == 3:
                                for l in range(k):
                                    s = pts[l]
                                    if not _contains(ball, s):
                                        ball = _ball_from_support([p, q, r, s])
    return ball


def minimum_enclosing_radius(points):
    """给定二维/三维点集的最小包围半径（浮点数）。"""
    return _min_enclosing_ball(_parse_points(points))[1]


def min_pairwise_distance(points, other=None):
    """两点集间（``other`` 非空）或点集内部的最小槽位间距。"""
    pts = _parse_points(points)
    if other is None:
        if len(pts) < 2:
            return math.inf
        best = math.inf
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d = math.dist(pts[i], pts[j])
                if d < best:
                    best = d
        return best
    others = _parse_points(other)
    best = math.inf
    for p in pts:
        for q in others:
            d = math.dist(p, q)
            if d < best:
                best = d
    return best


def _parse_points(points):
    """解析槽位点列，校验维度一致且坐标有限。"""
    if isinstance(points, (str, bytes)) or not hasattr(points, "__iter__"):
        raise SlotsTypeError("槽位必须是 (x, y) 或 (x, y, z) 点的可迭代对象，"
                             "得到 %r" % (points,))
    try:
        raw = list(points)
    except TypeError:
        raise SlotsTypeError("槽位必须是点的可迭代对象，得到 %r"
                             % (points,)) from None
    if not raw:
        raise EmptySlotsError("槽位不能为空，至少需要 1 个槽位")
    parsed = []
    dim = None
    for index, point in enumerate(raw):
        if isinstance(point, (str, bytes)) or not hasattr(point, "__iter__"):
            raise InvalidPointError("第 %d 个槽位必须是坐标序列，得到 %r"
                                    % (index, point))
        try:
            coords = tuple(point)
        except TypeError:
            raise InvalidPointError("第 %d 个槽位必须是坐标序列，得到 %r"
                                    % (index, point)) from None
        if len(coords) not in (2, 3):
            raise DimensionMismatchError(
                "第 %d 个槽位必须是二维或三维坐标，实际维度为 %d"
                % (index, len(coords)))
        if dim is None:
            dim = len(coords)
        elif len(coords) != dim:
            raise DimensionMismatchError(
                "槽位维度不一致：第 %d 个是 %d 维，前面是 %d 维"
                % (index, len(coords), dim))
        values = []
        for axis, value in enumerate(coords):
            if isinstance(value, bool) or not isinstance(value, Real):
                raise InvalidPointError(
                    "第 %d 个槽位的第 %d 个坐标不是实数：%r"
                    % (index, axis, value))
            number = float(value)
            if not math.isfinite(number):
                raise InvalidPointError(
                    "第 %d 个槽位的第 %d 个坐标不是有限值：%r"
                    % (index, axis, value))
            values.append(number)
        parsed.append(tuple(values))
    return parsed


# ---------------------------------------------------------------------------
# 主体
# ---------------------------------------------------------------------------
class FormationRotate:
    """编队旋转器：任意轴 + 半径与顺序保持。

    参数
    ----
    slots : 长度 >= 1 的二维 ``(x, y)`` 或三维 ``(x, y, z)`` 坐标序列。
    """

    # ------------------------------------------------------------------
    # 构造
    # ------------------------------------------------------------------
    def __init__(self, slots):
        parsed = _parse_points(slots)
        self._slots = tuple(parsed)
        self._dim = len(parsed[0])
        self._n = len(parsed)
        # 尺寸缓存：避免对同一输入重复做最小包围球。
        self._ball = None
        self._order_cache = None
        self._cache_key = None
        self._cache_value = None

    # ------------------------------------------------------------------
    # 只读属性
    # ------------------------------------------------------------------
    @property
    def slots(self):
        """槽位（只读副本，元组序列）。"""
        return self._slots

    points = slots

    @property
    def dim(self):
        """槽位维度（2 或 3）。"""
        return self._dim

    def __len__(self):
        return self._n

    def __iter__(self):
        return iter(self._slots)

    def __getitem__(self, index):
        return self._slots[index]

    def __repr__(self):
        return "FormationRotate(n=%d, dim=%d)" % (self._n, self._dim)

    # ------------------------------------------------------------------
    # 内部：矩阵作用于槽位
    # ------------------------------------------------------------------
    def _affine(self, matrix, center):
        """返回 ``R (p - c) + c`` 对应的槽位列表。"""
        dim = self._dim
        if center is None:
            center = (0.0,) * dim
        # p' = R p + (c - R c)，把中心折叠成一次平移，减少每点运算量。
        shifted = tuple(
            center[a] - sum(matrix[a][b] * center[b] for b in range(dim))
            for a in range(dim))
        if dim == 2:
            (m00, m01), (m10, m11) = matrix
            tx, ty = shifted
            return [(m00 * x + m01 * y + tx, m10 * x + m11 * y + ty)
                    for x, y in self._slots]
        (m00, m01, m02), (m10, m11, m12), (m20, m21, m22) = matrix
        tx, ty, tz = shifted
        return [(m00 * x + m01 * y + m02 * z + tx,
                 m10 * x + m11 * y + m12 * z + ty,
                 m20 * x + m21 * y + m22 * z + tz)
                for x, y, z in self._slots]

    def _parse_center(self, center):
        if center is None:
            return None
        return _parse_vector(center, self._dim, InvalidCenterError,
                             InvalidCenterError, "旋转中心")

    # ------------------------------------------------------------------
    # 旋转
    # ------------------------------------------------------------------
    def rotate(self, angle, axis=None, center=None):
        """按旋转矩阵旋转槽位，返回新的槽位列表。

        * 二维编队：``axis`` 只用于确定旋向（``+z`` / ``-z``），缺省 ``+z``；
          与解析式 ``R(angle) p`` 一致（绕原点）。
        * 三维编队：``axis`` 为任意非零三维向量（会自动归一化），缺省 ``+z``。
        * ``center`` 缺省为原点；给定则绕该点旋转 ``R (p - c) + c``。
        * 结果列表与输入槽位一一对应，顺序不变；刚体旋转保持所有槽位间
          距离与最小包围半径。
        """
        angle = _parse_scalar(angle, InvalidAngleError, InvalidAngleTypeError,
                              "角度")
        center = self._parse_center(center)
        if self._dim == 2:
            matrix = rotation_matrix_2d(angle, axis)
        else:
            matrix = _rotation_matrix_3d(angle, normalize_axis(axis, 3))

        key = (angle, matrix, center)
        if self._cache_key == key:
            return list(self._cache_value)
        value = self._affine(matrix, center)
        self._cache_key = key
        self._cache_value = value
        return list(value)

    def rotate_axis(self, angle, axis):
        """绕给定轴、绕原点旋转（``rotate`` 的显式别名）。"""
        return self.rotate(angle, axis=axis)

    def rotate_about(self, angle, center, axis=None):
        """绕给定中心（及可选轴）旋转。"""
        return self.rotate(angle, axis=axis, center=center)

    def rotate_centroid(self, angle, axis=None):
        """绕编队质心旋转。"""
        return self.rotate(angle, axis=axis, center=self.centroid())

    def rotate_quaternion(self, quaternion, center=None):
        """按单位四元数（或任意非零四元数）对应的旋转矩阵旋转槽位。"""
        q = normalize_quaternion(quaternion)
        matrix = quaternion_to_matrix(q)
        if self._dim == 2:
            # 二维编队只接受绕 z 轴的四元数，取其在 xy 平面的旋转分量。
            (m00, m01, m02), (m10, m11, m12), (m20, m21, m22) = matrix
            if (abs(m02) > 1e-9 or abs(m12) > 1e-9 or abs(m20) > 1e-9
                    or abs(m21) > 1e-9 or abs(m22 - 1.0) > 1e-9):
                raise InvalidAxisError("二维编队的四元数旋转必须绕 z 轴")
            matrix = ((m00, m01), (m10, m11))
        center = self._parse_center(center)
        return self._affine(matrix, center)

    def interpolate(self, t, q0, q1, center=None):
        """用 ``slerp(q0, q1, t)`` 对应的旋转旋转槽位，返回新槽位列表。

        同时接受 ``interpolate(q0, q1, t)`` 的参数顺序（前两个参数为四元数
        序列、第三个为标量时自动识别）。
        """
        first = t
        if (isinstance(first, (str, bytes))
                or (hasattr(first, "__iter__")
                    and not isinstance(first, Real))):
            # (q0, q1, t) 形式
            q0, q1, t = first, q0, q1
        q = slerp(q0, q1, t)
        return self.rotate_quaternion(q, center=center)

    rotate_interpolated = interpolate

    def interpolated_quaternion(self, t, q0, q1):
        """返回插值后的单位四元数。"""
        return slerp(q0, q1, t)

    def quaternion(self, angle, axis=None):
        """由轴角构造本编队可用的单位四元数。

        二维编队要求轴平行于 z 轴；三维编队支持任意非零轴。
        """
        angle = _parse_scalar(angle, InvalidAngleError, InvalidAngleTypeError,
                              "角度")
        if self._dim == 2:
            sign = _axis_sign(axis, 2)
            return quaternion_from_axis_angle(
                (0.0, 0.0, sign), angle)
        return quaternion_from_axis_angle(normalize_axis(axis, 3), angle)

    rotation_quaternion = quaternion

    @staticmethod
    def slerp(q0, q1, t):
        """四元数最短弧球面插值（便捷静态入口）。"""
        return slerp(q0, q1, t)

    # ------------------------------------------------------------------
    # 平移
    # ------------------------------------------------------------------
    def translate(self, offset):
        """按偏移量平移槽位，返回新的槽位列表（顺序不变）。"""
        if isinstance(offset, (str, bytes)) or not hasattr(offset, "__iter__"):
            raise InvalidOffsetTypeError("偏移量必须是长度为 %d 的实数序列，"
                                         "得到 %r" % (self._dim, offset))
        try:
            items = tuple(offset)
        except TypeError:
            raise InvalidOffsetTypeError("偏移量必须是长度为 %d 的实数序列，"
                                         "得到 %r" % (self._dim, offset)) from None
        if len(items) != self._dim:
            raise InvalidOffsetError("偏移量维度必须为 %d，实际为 %d"
                                     % (self._dim, len(items)))
        deltas = []
        for k, item in enumerate(items):
            if isinstance(item, bool) or not isinstance(item, Real):
                raise InvalidOffsetTypeError("偏移量的第 %d 个分量不是实数：%r"
                                             % (k, item))
            number = float(item)
            if not math.isfinite(number):
                raise InvalidOffsetError("偏移量的第 %d 个分量不是有限值：%r"
                                         % (k, item))
            deltas.append(number)
        return [tuple(p[a] + deltas[a] for a in range(self._dim))
                for p in self._slots]

    # ------------------------------------------------------------------
    # 几何量
    # ------------------------------------------------------------------
    def centroid(self):
        """编队质心（各坐标均值），返回浮点元组。"""
        n = float(self._n)
        return tuple(sum(p[a] for p in self._slots) / n
                     for a in range(self._dim))

    center = centroid

    def bounding_ball(self):
        """最小包围球 ``(center, radius)``；二维为最小包围圆。"""
        if self._ball is None:
            self._ball = _min_enclosing_ball(self._slots)
        return self._ball

    def bounding_radius(self, center=None):
        """最小包围半径；给定 ``center`` 时返回相对该中心的最大距离。

        刚体旋转（绕任意点）保持该值不变。
        """
        if center is None:
            return self.bounding_ball()[1]
        c = _parse_vector(center, self._dim, InvalidCenterError,
                          InvalidCenterError, "中心")
        return max(math.dist(c, p) for p in self._slots)

    radius = bounding_radius

    def enclosing_radius(self):
        """``bounding_radius()`` 的别名。"""
        return self.bounding_radius()

    def min_distance(self, other=None):
        """最小槽位间距。

        ``other`` 为空时返回编队内部最小间距（不足 2 个槽位时为 ``inf``）；
        否则返回本编队与另一编队（``FormationRotate`` 或点列）之间的最小
        槽位间距。刚体变换保持该值不变。
        """
        if other is None:
            return min_pairwise_distance(self._slots)
        if isinstance(other, FormationRotate):
            if other.dim != self._dim:
                raise DimensionMismatchError(
                    "两个编队的维度必须一致：%d != %d"
                    % (self._dim, other.dim))
            other_points = other._slots
        else:
            other_points = _parse_points(other)
            if len(other_points[0]) != self._dim:
                raise DimensionMismatchError(
                    "另一编队的维度必须为 %d，实际为 %d"
                    % (self._dim, len(other_points[0])))
        if self._dim == 2:
            best = math.inf
            for x, y in self._slots:
                for u, v in other_points:
                    d = math.hypot(x - u, y - v)
                    if d < best:
                        best = d
            return best
        best = math.inf
        for p in self._slots:
            for q in other_points:
                d = math.dist(p, q)
                if d < best:
                    best = d
        return best

    pairwise_min_distance = min_distance

    def clearance(self, other):
        """两编队最小包围球之间的间隙（可为负，表示包围球相交）。

        对两个编队施加同一刚体变换时该值严格不变。
        """
        if not isinstance(other, FormationRotate):
            other = FormationRotate(other)
        if other.dim != self._dim:
            raise DimensionMismatchError(
                "两个编队的维度必须一致：%d != %d"
                % (self._dim, other.dim))
        c0, r0 = self.bounding_ball()
        c1, r1 = other.bounding_ball()
        return math.dist(c0, c1) - r0 - r1

    separation = clearance

    def angular_order(self):
        """相对角向顺序（旋转不变）。

        以第 0 个槽位相对质心的方向为基准，其余槽位按相对夹角排序并返回
        下标列表。刚体旋转只给所有夹角加同一常量，故该列表严格不变。
        """
        if self._order_cache is None:
            cx, cy = self.centroid()[:2]
            base = math.atan2(self._slots[0][1] - cy,
                              self._slots[0][0] - cx)
            keys = []
            for index, (x, y) in enumerate(self._slots):
                angle = math.atan2(y - cy, x - cx) - base
                angle %= _TWO_PI
                keys.append((angle, index))
            keys.sort()
            self._order_cache = [index for _, index in keys]
        return list(self._order_cache)

    order = angular_order

    def radial_order(self):
        """相对径向顺序（按到质心的距离排序，旋转不变）。"""
        cx, cy = self.centroid()[:2]
        keys = [(math.hypot(x - cx, y - cy), index)
                for index, (x, y) in enumerate(self._slots)]
        keys.sort()
        return [index for _, index in keys]

    def distances(self):
        """内部全部槽位两两距离（按 (i, j) 字典序），旋转不变。"""
        return [math.dist(self._slots[i], self._slots[j])
                for i in range(self._n) for j in range(i + 1, self._n)]
