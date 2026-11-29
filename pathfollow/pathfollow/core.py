"""pathfollow 核心 API（初始未实现，仅标准库）。"""


class PathFollow:
    def __init__(self, points, lookahead):
        """构造"""
        raise NotImplementedError

    def at(self, s):
        """位置"""
        raise NotImplementedError

    def tangent(self, s):
        """切线"""
        raise NotImplementedError
