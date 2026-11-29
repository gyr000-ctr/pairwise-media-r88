# patrolswitch

## 题面（可直接粘贴）

巡逻模式切换（状态机等价 + 历史恢复）。约束：循环/往返/单程三种模式的索引序列必须与等价状态机逐帧一致（≤1e-12）；切换模式时保留并恢复各模式自身历史（往返方向、端点访问计数），恢复后序列与未切换时一致（≤1e-12）；往返模式端点不重复访问且与单程共享端点计数；单程到端点停止并标记；10 万次不超过 300 ms；非法模式可区分报错。 工作目录为仓库内的 patrolswitch/。 验收：cd patrolswitch && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd patrolswitch && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
