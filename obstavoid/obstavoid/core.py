"""obstavoid 核心 API（初始未实现，仅标准库）。"""


class ObstAvoid:
    def __init__(self, radius, max_turn):
        """构造"""
        raise NotImplementedError

    def avoid(self, pos, dirn, obstacles):
        """避让"""
        raise NotImplementedError

    def blocked(self, pos, dirn, obstacles):
        """是否受阻"""
        raise NotImplementedError
