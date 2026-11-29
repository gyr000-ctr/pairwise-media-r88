# obstavoid

## 题面（可直接粘贴）

避障（射线优先 + 侧向偏置）。约束：避让方向避开全部命中射线的法线半空间（≤1e-12）；偏置侧向选择与最近障碍法线符号一致（可测）；无遮挡时方向不变（≤1e-12）；避让速度不超过上限；1 万次不超过 400 ms；非法半径可区分报错。 工作目录为仓库内的 obstavoid/。 验收：cd obstavoid && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd obstavoid && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
