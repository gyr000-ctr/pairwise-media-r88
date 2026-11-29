# steeralign

## 题面（可直接粘贴）

转向对齐（多目标合成 + 角加速度限制）。约束：多目标朝向按权重合成且权重和为 1（≤1e-12），合成方向走最短弧并与解析式 ≤1e-9；必须限制角速度与角加速度（二阶，违反量 ≤1e-12）；到达判定用阻尼区，进入后无极限环（连续 100 帧角度差单调下降）；跨越 ±π 走最短弧；1 万次更新不超过 300 ms；非法角速度上限可区分报错。 工作目录为仓库内的 steeralign/。 验收：cd steeralign && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd steeralign && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
