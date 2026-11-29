"""patrolswitch 核心实现（仅标准库）。

三种巡逻模式，均为等价有限状态机：

- ``loop``     循环：``next(i) = (i + 1) % count``
- ``pingpong`` 往返：在端点之间折返，端点不重复访问
               （序列形如 0,1,2,3,2,1,0,1,...）
- ``single``   单程：递增到最后一个端点后停止并标记 done，
               此后 ``next`` 持续返回该端点。

切换模式时各模式自身的历史（往返方向、单程完成标记、
往返/单程共享的端点访问计数）被保留，切回后序列与未切换时
逐帧一致。
"""

__all__ = [
    "PatrolSwitch",
    "PatrolError",
    "InvalidModeError",
    "InvalidCountError",
    "InvalidIndexError",
]

#: 合法模式
MODES = ("loop", "pingpong", "single")


class PatrolError(ValueError):
    """巡逻相关错误的基类（ValueError 子类，便于区分）。"""


class InvalidModeError(PatrolError):
    """非法模式。"""


class InvalidCountError(PatrolError):
    """非法路点数量。"""


class InvalidIndexError(PatrolError):
    """非法索引（越界、非整数、NaN 等）。"""


def _validate_mode(mode):
    if not isinstance(mode, str) or mode not in MODES:
        raise InvalidModeError(
            "非法模式 %r：必须为 'loop'、'pingpong' 或 'single'" % (mode,)
        )
    return mode


class PatrolSwitch:
    """巡逻模式切换器。"""

    def __init__(self, count, mode):
        if isinstance(count, bool) or not isinstance(count, int):
            raise InvalidCountError("count 必须为整数，得到 %r" % (count,))
        if count < 1:
            raise InvalidCountError("count 必须 >= 1，得到 %r" % (count,))
        self._count = count
        self._mode = _validate_mode(mode)
        # 各模式独立历史：切换模式时不清空，切回后原样恢复。
        self._history = {
            "loop": {},
            "pingpong": {"direction": 1},
            "single": {"done": False},
        }
        # 往返与单程共享的端点访问计数。
        self._endpoint_counts = {0: 0, count - 1: 0}

    # ------------------------------------------------------------- 查询

    def mode(self):
        """当前模式名。"""
        return self._mode

    def done(self):
        """单程模式是否已到达终点并停止（始终返回 bool）。"""
        return bool(self._history["single"]["done"])

    @property
    def endpoint_counts(self):
        """往返/单程共享的端点访问计数（返回副本）。"""
        return dict(self._endpoint_counts)

    # ------------------------------------------------------------- 切换

    def switch(self, mode):
        """切换巡逻模式；各模式历史保留，切回后序列与未切换一致。"""
        self._mode = _validate_mode(mode)

    # ------------------------------------------------------------- 步进

    def next(self, i):
        """给定当前索引 i，返回下一索引（int）。"""
        i = self._validate_index(i)
        mode = self._mode
        if mode == "loop":
            return (i + 1) % self._count
        if mode == "pingpong":
            return self._step_pingpong(i)
        return self._step_single(i)

    def _step_pingpong(self, i):
        count = self._count
        if count == 1:
            return 0
        last = count - 1
        hist = self._history["pingpong"]
        if i >= last:
            # 到达右端点：折返，端点不重复访问。
            hist["direction"] = -1
            return last - 1
        if i <= 0:
            # 到达左端点：折返。
            hist["direction"] = 1
            return 1
        nxt = i + hist["direction"]
        if nxt == 0 or nxt == last:
            self._endpoint_counts[nxt] += 1
        return nxt

    def _step_single(self, i):
        last = self._count - 1
        hist = self._history["single"]
        if i >= last:
            # 到达终点：停止并标记；首次到达计一次端点访问。
            if not hist["done"]:
                hist["done"] = True
                self._endpoint_counts[last] += 1
            return last
        nxt = i + 1
        if nxt == last:
            hist["done"] = True
            self._endpoint_counts[last] += 1
        return nxt

    # ------------------------------------------------------------- 校验

    def _validate_index(self, i):
        if isinstance(i, bool):
            i = int(i)
        elif isinstance(i, int):
            pass
        elif isinstance(i, float):
            # NaN（i != i）、无穷、非整数值均非法。
            if i != i or i in (float("inf"), float("-inf")) or not i.is_integer():
                raise InvalidIndexError("非法索引 %r" % (i,))
            i = int(i)
        else:
            raise InvalidIndexError("索引必须为整数，得到 %r" % (i,))
        if i < 0 or i >= self._count:
            raise InvalidIndexError(
                "索引 %d 越界 [0, %d)" % (i, self._count)
            )
        return i
