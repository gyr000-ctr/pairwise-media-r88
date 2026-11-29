"""obstavoid 核心 API：射线优先 + 侧向偏置避障（仅标准库）。

模型：智能体视为点半径 ``radius``，障碍物为圆 ``((x, y), r)``，
射线检测时将障碍物半径按智能体半径膨胀。避让时从当前方向出发
扇形投射射线，收集全部命中射线的法线，选择侧向偏置方向后把
候选方向投影回所有法线半空间（n·d >= -1e-12）的可行域内。
"""

import math

__all__ = ["ObstAvoid"]

_HALF_FAN = 3          # 每侧射线数（总射线数 = 2*_HALF_FAN + 1）
_DISC_EPS = 1e-12      # 相切（判别式≈0）不算命中
_T_EPS = 1e-9          # 命中时间容差（允许起点贴在膨胀边界上）
_DOT_EPS = 1e-12       # 法线半空间约束容差


def _finite2(v, name):
    """解析二元数值序列，非法时抛出 ValueError。"""
    try:
        x = float(v[0])
        y = float(v[1])
    except (TypeError, ValueError, IndexError) as exc:
        raise ValueError("%s must be a 2-sequence of numbers, got %r" % (name, v)) from exc
    if not (math.isfinite(x) and math.isfinite(y)):
        raise ValueError("%s must be finite, got %r" % (name, v))
    return x, y


class ObstAvoid:
    """射线优先 + 侧向偏置的圆形障碍避障器。"""

    def __init__(self, radius, max_turn):
        try:
            r = float(radius)
        except (TypeError, ValueError) as exc:
            raise ValueError("radius must be a real number, got %r" % (radius,)) from exc
        if not math.isfinite(r) or r <= 0.0:
            raise ValueError("radius must be positive and finite, got %r" % (radius,))
        try:
            mt = float(max_turn)
        except (TypeError, ValueError) as exc:
            raise ValueError("max_turn must be a real number, got %r" % (max_turn,)) from exc
        if not math.isfinite(mt) or mt <= 0.0:
            raise ValueError("max_turn must be positive and finite, got %r" % (max_turn,))
        self.radius = r
        self.max_turn = mt

    # ------------------------------------------------------------------
    # 内部工具
    # ------------------------------------------------------------------
    def _parse_obstacles(self, obstacles):
        """解析并膨胀障碍物，返回 [(cx, cy, R), ...]。"""
        grow = self.radius
        parsed = []
        for ob in obstacles:
            try:
                center, rad = ob
            except (TypeError, ValueError) as exc:
                raise ValueError("obstacle must be ((x, y), r), got %r" % (ob,)) from exc
            cx, cy = _finite2(center, "obstacle center")
            try:
                rr = float(rad)
            except (TypeError, ValueError) as exc:
                raise ValueError("obstacle radius must be a real number, got %r" % (rad,)) from exc
            if not math.isfinite(rr) or rr < 0.0:
                raise ValueError("obstacle radius must be non-negative and finite, got %r" % (rad,))
            parsed.append((cx, cy, rr + grow))
        return parsed

    @staticmethod
    def _cast(px, py, ux, uy, obs):
        """从 (px,py) 沿单位方向 (ux,uy) 投射射线。

        返回 (t, nx, ny)：最近进入式命中的距离与命中点处单位外法线；
        无命中返回 None。相切（判别式≈0）不算命中。
        """
        best = None
        best_t = None
        for cx, cy, R in obs:
            ocx = px - cx
            ocy = py - cy
            b = ocx * ux + ocy * uy
            c = ocx * ocx + ocy * ocy - R * R
            disc = b * b - c
            if disc <= _DISC_EPS:
                continue
            t = -b - math.sqrt(disc)
            if t < -_T_EPS:
                continue
            if best_t is None or t < best_t:
                hx = px + t * ux - cx
                hy = py + t * uy - cy
                best_t = t
                best = (t, hx / R, hy / R)
        return best

    def _fan_hits(self, px, py, ux, uy, obs):
        """中心射线 + 两侧扇形射线的全部命中 [(t, nx, ny), ...]。"""
        hits = []
        center = self._cast(px, py, ux, uy, obs)
        if center is not None:
            hits.append(center)
        mt = self.max_turn
        for i in range(1, _HALF_FAN + 1):
            a = mt * i / _HALF_FAN
            ca = math.cos(a)
            sa = math.sin(a)
            # 左偏（+a）与右偏（-a）
            hit = self._cast(px, py, ux * ca - uy * sa, ux * sa + uy * ca, obs)
            if hit is not None:
                hits.append(hit)
            hit = self._cast(px, py, ux * ca + uy * sa, uy * ca - ux * sa, obs)
            if hit is not None:
                hits.append(hit)
        return hits

    @staticmethod
    def _project(vx, vy, hits):
        """把 (vx,vy) 投影到全部命中法线半空间 n·d >= -1e-12 的可行域。"""
        for _ in range(8):
            violated = False
            for _, nx, ny in hits:
                d = vx * nx + vy * ny
                if d < -_DOT_EPS:
                    vx -= d * nx
                    vy -= d * ny
                    violated = True
            nrm = math.hypot(vx, vy)
            if nrm < 1e-12:
                return None
            vx /= nrm
            vy /= nrm
            if not violated:
                return vx, vy
        return vx, vy

    def _validate_heading(self, pos, dirn):
        px, py = _finite2(pos, "pos")
        dx, dy = _finite2(dirn, "dirn")
        norm = math.hypot(dx, dy)
        if norm == 0.0:
            raise ValueError("dirn must be a non-zero vector, got %r" % (dirn,))
        return px, py, dx, dy, dx / norm, dy / norm

    # ------------------------------------------------------------------
    # 公共 API
    # ------------------------------------------------------------------
    def blocked(self, pos, dirn, obstacles):
        """沿当前方向的前向射线是否命中（膨胀后的）障碍物。"""
        px, py, _, _, ux, uy = self._validate_heading(pos, dirn)
        obs = self._parse_obstacles(obstacles)
        return self._cast(px, py, ux, uy, obs) is not None

    def side(self, pos, dirn, obstacles):
        """侧向偏置方向：与最近命中法线的侧向分量符号一致。

        返回 +1（左偏）/ -1（右偏）；无命中或法线无侧向分量时返回 0。
        """
        px, py, _, _, ux, uy = self._validate_heading(pos, dirn)
        obs = self._parse_obstacles(obstacles)
        hits = self._fan_hits(px, py, ux, uy, obs)
        if not hits:
            return 0
        _, nx, ny = min(hits, key=lambda h: h[0])
        lat = ny * ux - nx * uy  # 法线在左法线 (-uy, ux) 上的分量
        if lat > 0.0:
            return 1
        if lat < 0.0:
            return -1
        return 0

    def avoid(self, pos, dirn, obstacles):
        """计算避让方向。

        无遮挡时原方向不变；受阻时向最近障碍法线的侧向符号一侧偏置，
        并保证结果避开全部命中射线的法线半空间、转向量模长不超过
        max_turn。
        """
        px, py, dx, dy, ux, uy = self._validate_heading(pos, dirn)
        obs = self._parse_obstacles(obstacles)
        if self._cast(px, py, ux, uy, obs) is None:
            return (dx, dy)  # 无遮挡，方向不变

        hits = self._fan_hits(px, py, ux, uy, obs)
        _, nx, ny = min(hits, key=lambda h: h[0])
        lat = ny * ux - nx * uy
        s = 1.0 if lat >= 0.0 else -1.0

        # 候选方向：向法线侧向符号一侧偏转 max_turn
        ca = math.cos(s * self.max_turn)
        sa = math.sin(s * self.max_turn)
        vx = ux * ca - uy * sa
        vy = ux * sa + uy * ca

        proj = self._project(vx, vy, hits)
        if proj is None:
            # 可行域退化：退而使用最近障碍法线（指向远离障碍一侧）
            proj = self._project(nx, ny, hits)
        if proj is None:
            vx, vy = nx, ny
        else:
            vx, vy = proj

        # 避让速度（方向变化量模长）不超过上限 max_turn
        ex = vx - ux
        ey = vy - uy
        el = math.hypot(ex, ey)
        if el > self.max_turn:
            k = self.max_turn / el
            proj = self._project(ux + ex * k, uy + ey * k, hits)
            if proj is not None:
                vx, vy = proj

        nrm = math.hypot(vx, vy)
        if nrm < 1e-12:
            return (float(nx), float(ny))
        return (vx / nrm, vy / nrm)
