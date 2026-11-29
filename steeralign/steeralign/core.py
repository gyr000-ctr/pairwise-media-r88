"""steeralign 核心 API（初始未实现，仅标准库）。"""


class SteerAlign:
    def __init__(self, max_rate):
        """构造"""
        raise NotImplementedError

    def delta(self, a, b):
        """最短角差"""
        raise NotImplementedError

    def step(self, cur, target, dt):
        """步进"""
        raise NotImplementedError
