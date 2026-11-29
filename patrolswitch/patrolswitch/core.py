"""patrolswitch 核心 API（初始未实现，仅标准库）。"""


class PatrolSwitch:
    def __init__(self, count, mode):
        """构造"""
        raise NotImplementedError

    def next(self, i):
        """下一索引"""
        raise NotImplementedError

    def switch(self, mode):
        """切换模式"""
        raise NotImplementedError
