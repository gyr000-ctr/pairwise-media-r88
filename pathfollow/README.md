# pathfollow

## 题面（可直接粘贴）

路径跟随（累积弧长表 + 前瞻）。约束：弧长参数化必须用累积弧长表加二分查找，与线性扫描结果一致（≤1e-12）；位置与切线由弧长插值给出并与解析式 ≤1e-9；前瞻段不得与已走过的路径相交（可测）；速度剖面可配且其积分等于总弧长（≤1e-9）；端点钳制不越界；1 万次采样不超过 400 ms；非法前瞻距离可区分报错。 工作目录为仓库内的 pathfollow/。 验收：cd pathfollow && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd pathfollow && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
