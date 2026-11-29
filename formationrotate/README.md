# formationrotate

## 题面（可直接粘贴）

编队旋转（任意轴 + 半径与顺序保持）。约束：槽位按旋转矩阵变换且与解析式 ≤1e-12；旋转后槽位相对顺序不变（无交换）且最小包围半径保持（≤1e-12）；必须支持绕任意轴（含 Z 翻转）并用四元数插值，插值后单位化（≤1e-9）；旋转后与其他编队的最小间距不减小（≤1e-12）；1 万次不超过 400 ms；非法轴可区分报错。 工作目录为仓库内的 formationrotate/。 验收：cd formationrotate && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd formationrotate && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
