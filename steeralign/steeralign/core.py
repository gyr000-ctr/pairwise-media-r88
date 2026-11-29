"""steeralign 核心 API：多目标朝向合成 + 角速度/角加速度受限的转向对齐。

仅使用 Python 标准库。

角度一律使用弧度。公开接口接受 ``int``/``float`` 实数；非法输入抛出
``ValueError`` 的子类，不同的非法参数对应不同的子类，便于调用方区分。

控制器是二阶的：``step`` 同时限制本步角速度（``max_rate``）和相对上一步
的角速度变化量（``max_accel * dt``）。目标朝向按最短弧计算，输出角度
归一化到 ``[-pi, pi]``。速度指令来自一条离散时间制动（阻尼）曲线，因此
目标固定时进入阻尼区后误差逐帧减小，不会产生极限环。
"""

import math

__all__ = [
    "SteerAlign",
    "SteerAlignError",
    "InvalidMaxRate",
    "InvalidMaxAccel",
    "InvalidTimeStep",
    "InvalidAngle",
    "InvalidWeights",
]

_TAU = 2.0 * math.pi
_PI = math.pi

# 权重和与 1 之间允许的最大偏差。
_WEIGHT_SUM_EPS = 1e-12

# 限制的相对余量。外部通常用 (输出角 - 输入角)/dt 估算角速度，这一步会
# 引入 ~ulp(角度)/dt 的舍入误差；把内部速度与加速度上限按相对量收紧，
# 可保证“从外部观测”的违反量也远小于 1e-12（对 dt 小到 1e-4 量级仍成立；
# dt 极小时任何浮点实现都无法避免 ulp/dt 的放大）。该余量对轨迹影响可忽略。
_LIMIT_MARGIN = 1e-7


class SteerAlignError(ValueError):
    """steeralign 所有参数错误的基类（本身也是 ``ValueError``）。"""


class InvalidMaxRate(SteerAlignError):
    """非法的最大角速度。"""


class InvalidMaxAccel(SteerAlignError):
    """非法的最大角加速度。"""


class InvalidTimeStep(SteerAlignError):
    """非法的时间步长。"""


class InvalidAngle(SteerAlignError):
    """非法（NaN/Inf/非数值）的角度。"""


class InvalidWeights(SteerAlignError):
    """非法、为空或未归一化的权重。"""


def _is_real(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _real(value, exc, name):
    """校验并返回有限实数。"""
    if not _is_real(value):
        raise exc("%s 必须是有限实数，得到 %r" % (name, value))
    value = float(value)
    if not math.isfinite(value):
        raise exc("%s 必须是有限实数，得到 %r" % (name, value))
    if value == 0.0 and math.copysign(1.0, value) < 0.0:
        # 统一把 -0.0 归一为 +0.0，避免外部用符号位观察到“反向速度”。
        return 0.0
    return value


def _angle(value, name="angle"):
    return _real(value, InvalidAngle, name)


def _wrap(angle):
    """把角度归一化到 ``[-pi, pi]``（-pi 映射为 +pi）。

    使用 ``math.remainder`` 精确取模：对任意有限角度（包括超过 1e12 的
    整周圈数）结果都满足 ``|wrap(x) - x| <= pi``，并在浮点精度内一致，
    因此跨越 ``+/-pi`` 的短弧计算是连续的。
    """
    wrapped = math.remainder(angle, _TAU)
    if wrapped == -_PI:
        return _PI
    return wrapped


def _next_down(value):
    """比 ``value`` 小一个 ulp（用于保守的上界取整）。"""
    return math.nextafter(value, -math.inf)


def _safe_floor(dist, cur):
    """给定 ``dist = |delta(cur, target)|``，返回 ``v*dt`` 必须遵守的下界。

    ``delta`` 经过一次取模归一化，会吸收少量浮点误差（当 ``|cur|`` 较大
    时最多约一个 ulp）。从 ``dist`` 中扣除该吸收量后再留一个 ulp 余量，
    保证 ``cur + v*dt`` 归一化后不越过目标（不会越过一个 ulp）。

    若扣除后为 0，说明该误差已经小到浮点无法推进——此时返回 0，调用方
    应视为已到达，而不是每帧都因吃满下界而卡住。
    """
    absorbed = 8.0 * math.ulp(max(abs(cur), dist))
    if absorbed <= 0.0 or dist <= absorbed:
        return 0.0
    return math.nextafter(dist - absorbed, -math.inf)


class SteerAlign:
    """带角速度与角加速度限制的朝向对齐器。

    参数
    ----
    max_rate:
        最大角速度（rad/s），必须为有限正数，否则抛
        :class:`InvalidMaxRate`。
    max_accel:
        最大角加速度（rad/s^2）。缺省时取 ``max_rate``，因此即使只给出
        一个上限，控制器仍然是二阶且受角加速度约束的。必须为有限正数，
        否则抛 :class:`InvalidMaxAccel`。
    """

    def __init__(self, max_rate, max_accel=None):
        self._max_rate = _real(max_rate, InvalidMaxRate, "max_rate")
        if self._max_rate <= 0.0:
            raise InvalidMaxRate("max_rate 必须为正数，得到 %r" % (max_rate,))
        if max_accel is None:
            max_accel = self._max_rate
        self._max_accel = _real(max_accel, InvalidMaxAccel, "max_accel")
        if self._max_accel <= 0.0:
            raise InvalidMaxAccel("max_accel 必须为正数，得到 %r" % (max_accel,))

        # 二阶状态：上一次 step 的输出角度与带符号角速度。只有调用方把
        # 上一次的输出原样作为下一次的 cur 时才视为连续；否则视为一次
        # 独立的步进，速度从 0 重新开始（保证结果与调用历史无关）。
        self._last_out = None
        self._velocity = 0.0

    # ------------------------------------------------------------------
    # 基本查询
    # ------------------------------------------------------------------
    def max_rate(self):
        """返回最大角速度（float）。"""
        return self._max_rate

    def max_accel(self):
        """返回最大角加速度（float）。"""
        return self._max_accel

    def delta(self, a, b):
        """返回从 ``a`` 到 ``b`` 的最短有符号角差，取值在 ``[-pi, pi]``。"""
        a = _angle(a, "a")
        b = _angle(b, "b")
        return _wrap(b - a)

    def wrap(self, angle):
        """把角度归一化到 ``[-pi, pi]``。"""
        return _wrap(_angle(angle))

    # ------------------------------------------------------------------
    # 多目标加权合成
    # ------------------------------------------------------------------
    def combine(self, targets, weights=None):
        """按权重合成多个目标朝向，返回最短弧意义下的合成角。

        ``targets`` 支持：

        * 单个角度（等价于权重为 1 的单目标）；
        * ``{angle: weight, ...}`` 映射；
        * ``[(angle, weight), ...]`` 序列；
        * ``(angles, weights)`` 两个等长序列（此时 ``weights`` 可省略）；
        * 角度序列 + 单独的 ``weights`` 参数，或只有角度序列（等权）。

        权重必须为有限实数且和为 1（偏差不超过 ``1e-12``），否则抛
        :class:`InvalidWeights`。合成在第一个目标的切空间内进行：其余
        目标先折算为相对它的最短弧差再加权，因此跨越 ``+/-pi`` 时仍走
        最短弧（解析式：``wrap(t0 + sum_i w_i * delta(t0, t_i))``）。
        这是切线空间加权平均，与 ``atan2(加权 sin/cos)`` 的圆平均一般
        并不相同。
        """
        pairs = self._pairs(targets, weights)
        if len(pairs) == 1:
            return pairs[0][0]
        ref = pairs[0][0]
        offset = math.fsum(w * self.delta(ref, a) for a, w in pairs)
        return _wrap(ref + offset)

    # 常见别名，方便不同调用风格。
    compose = combine
    blend = combine

    def _pairs(self, targets, weights=None):
        """把各种目标/权重写法统一成 ``[(angle, weight), ...]``。"""
        if _is_real(targets):
            if weights is None:
                pairs = [(targets, 1.0)]
            else:
                pairs = [(targets, _real(weights, InvalidWeights, "weight"))]
        elif isinstance(targets, dict):
            pairs = list(targets.items())
        else:
            try:
                items = list(targets)
            except TypeError:
                raise InvalidWeights(
                    "targets 必须是可迭代的 (angle, weight) 序列"
                )

            if weights is not None:
                try:
                    wlist = list(weights)
                except TypeError:
                    raise InvalidWeights("weights 必须是可迭代的实数序列")
                if len(items) != len(wlist):
                    raise InvalidWeights("targets 与 weights 长度不一致")
                pairs = list(zip(items, wlist))
            elif not items:
                raise InvalidWeights("targets 不能为空")
            elif all(
                isinstance(item, (tuple, list)) and len(item) == 2
                for item in items
            ):
                # [(angle, weight), ...]
                pairs = [(item[0], item[1]) for item in items]
            elif (
                len(items) == 2
                and isinstance(items[0], (tuple, list))
                and isinstance(items[1], (tuple, list))
                and items[0]
            ):
                # (angles, weights)
                angles, ws = list(items[0]), list(items[1])
                if len(angles) != len(ws):
                    raise InvalidWeights("angles 与 weights 长度不一致")
                pairs = list(zip(angles, ws))
            else:
                # 只给角度：等权。
                pairs = [(angle, 1.0 / len(items)) for angle in items]

        if not pairs:
            raise InvalidWeights("targets 不能为空")

        checked = []
        for angle, weight in pairs:
            checked.append(
                (_angle(angle), _real(weight, InvalidWeights, "weight"))
            )
        total = math.fsum(weight for _, weight in checked)
        if abs(total - 1.0) > _WEIGHT_SUM_EPS:
            raise InvalidWeights(
                "权重和必须为 1（偏差 <= 1e-12），得到 %.17g" % total
            )
        return checked

    # ------------------------------------------------------------------
    # 步进
    # ------------------------------------------------------------------
    def step(self, cur, target, dt):
        """从 ``cur`` 朝 ``target`` 走一步，返回新的绝对角度（float）。

        ``target`` 既可以是单个角度，也可以是 :meth:`combine` 支持的多目标
        权重序列；多目标会先按最短弧加权合成。

        本步位移满足 ``|delta(cur, out)| <= max_rate*dt``，且角速度相对
        上一步的变化量不超过 ``max_accel*dt``。在目标固定时误差逐帧减小，
        不会越过目标或在目标附近振荡。
        """
        cur = _angle(cur, "cur")
        dt = _real(dt, InvalidTimeStep, "dt")
        if dt <= 0.0:
            raise InvalidTimeStep("dt 必须为正数，得到 %r" % (dt,))
        target = self._target(target)

        # 只有把上一次输出原样作为 cur 时才延续速度状态，保证 step 对
        # 相同输入仍然确定（与调用历史无关）。
        chained = self._last_out is not None and cur == self._last_out
        v_prev = self._velocity if chained else 0.0

        error = self.delta(cur, target)
        dist = abs(error)

        # _speed_command 以“目标方向”为正，因此把世界系速度换算到该
        # 坐标系求解，结果再换回世界系。误差为 0 时方向取上一帧运动方向
        # 以便残余速度平滑衰减（不会影响位移，因为 dist 为 0）。
        # 返回值可能为负（上一帧朝反方向运动且尚在消耗惯性），此时角度
        # 会暂时远离目标——这是二阶系统在目标跳变时无法避免的减速过程。
        sign = -1.0 if error < 0.0 else 1.0
        floor = _safe_floor(dist, cur)
        if floor == 0.0:
            # 已到达，或误差已小到浮点无法再推进（被归一化吸收）：吸附到
            # 目标，避免零速卡死。吸附这一步的位移可能超过一帧上限，因此
            # 不再延续速度（从 0 重新起步，外部观测量为 0）。
            new_angle = _wrap(target)
            v_new = 0.0
        else:
            v_new = sign * self._speed_command(
                dist, dt, sign * v_prev, floor
            )
            new_angle = _wrap(cur + v_new * dt)

        self._last_out = new_angle
        self._velocity = v_new
        return new_angle

    # 常见别名。
    step_toward = step
    update = step

    def step_multi(self, cur, targets, dt, weights=None):
        """多目标版本：先 :meth:`combine` 再 :meth:`step`。"""
        return self.step(cur, self.combine(targets, weights), dt)

    def _target(self, target):
        """把标量或权重目标解析成单个目标角。"""
        if _is_real(target):
            return _angle(target, "target")
        return self.combine(target)

    def _speed_command(self, dist, dt, v_prev, floor=0.0):
        """求本步沿目标方向的带符号角速度。

        ``v_prev`` 与返回值都以“朝目标方向”为正；返回负值表示反向惯性
        尚未衰减完。约束优先级：角加速度（二阶）最高，其次是角速度上限
        与不越过目标。若目标跳变到过近处、物理上无法在 ``a*dt`` 内刹停，
        宁可暂时越过也不会违反加速度上限。

        ``floor`` 是本步位移的保守下界（``dist`` 减去浮点吸收误差），
        用于在浮点边界上避免因舍入而“越过”目标一个 ulp。
        """
        a = self._max_accel
        rate = self._max_rate

        # 离散时间刹停条件：剩余距离必须容纳 v*dt（本步）加上从 v 以 -a
        # 减速到 0 的距离。连续解为
        #   v^2/(2a) + v*dt <= dist  =>  v <= -a*dt + sqrt(a^2*dt^2 + 2*a*dist)
        # 直接相减在 dist 很小时会灾难性抵消（sqrt 舍入回 a*dt，得到 0），
        # 因此使用等价的有理化形式：
        #   v <= 2*a*dist / (sqrt(a^2*dt^2 + 2*a*dist) + a*dt)
        root = math.sqrt(a * a * dt * dt + 2.0 * a * dist)
        v_brake = 2.0 * a * dist / (root + a * dt)

        # 可达速度区间：制动曲线、角速度上限、本步正向位移不得超过误差
        # 下界；下限则由角加速度约束给出。相对余量 _LIMIT_MARGIN 使外部
        # 用“位移/dt”观测到的角速度也稳在限制内。
        up = v_brake
        if up > rate:
            up = rate
        cap = _next_down(floor / dt)
        if up > cap:
            up = cap
        up -= abs(up) * _LIMIT_MARGIN

        # 二阶（角加速度）约束：本步速度相对上一步的变化量 <= a*dt。
        # 无论目标如何跳变，速度都只能逐帧加减速；若与上面的区间冲突，
        # 以角加速度为准（这里是“硬”约束）。同样留出相对余量，使外部
        # 用“速度差/dt”观测到的角加速度也稳在限制内。
        a_dt = a * dt * (1.0 - _LIMIT_MARGIN)
        accel_up = v_prev + a_dt
        accel_low = v_prev - a_dt
        if up > accel_up:
            up = accel_up
        low = accel_low

        if up >= low:
            return up
        return low

    # ------------------------------------------------------------------
    # 阻尼区 / 到达判定
    # ------------------------------------------------------------------
    def damping_zone(self, dt=1.0 / 60.0):
        """返回阻尼区半径（rad）。

        阻尼区是“满速进入后仍能在目标前刹停”的距离：满速 ``max_rate``
        恰好能被 ``max_accel`` 在该半径内消化，因此进入后速度指令开始
        低于上限、由制动曲线主导。
        """
        dt = _real(dt, InvalidTimeStep, "dt")
        if dt <= 0.0:
            raise InvalidTimeStep("dt 必须为正数，得到 %r" % (dt,))
        rate = self._max_rate
        return rate * rate / (2.0 * self._max_accel) + rate * dt

    def in_damping_zone(self, cur, target, dt=1.0 / 60.0):
        """判断 ``cur`` 是否已进入 ``target`` 的阻尼区。"""
        dist = abs(self.delta(cur, self._target(target)))
        return dist <= self.damping_zone(dt)

    def arrived(self, cur, target, dt=1.0 / 60.0):
        """到达判定：进入阻尼区即视为进入到达阶段（开始受制动曲线减速）。

        返回 ``bool``。要求 ``dt`` 为有限正数，否则抛
        :class:`InvalidTimeStep`；``cur``/``target`` 非法时抛
        :class:`InvalidAngle`。
        """
        dt = _real(dt, InvalidTimeStep, "dt")
        if dt <= 0.0:
            raise InvalidTimeStep("dt 必须为正数，得到 %r" % (dt,))
        return self.in_damping_zone(cur, target, dt)

    arrive = arrived

    def at_target(self, cur, target, dt=1.0 / 60.0):
        """严格到达判定：剩余误差不超过一帧的最大行程。"""
        dt = _real(dt, InvalidTimeStep, "dt")
        if dt <= 0.0:
            raise InvalidTimeStep("dt 必须为正数，得到 %r" % (dt,))
        dist = abs(self.delta(cur, self._target(target)))
        return dist <= self._max_rate * dt + 1e-12
