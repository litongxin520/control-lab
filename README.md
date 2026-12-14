# control-lab：自动控制理论工具箱

[中文](README.md) | [English](README.en.md)

[![CI](https://github.com/litongxin520/control-lab/actions/workflows/ci.yml/badge.svg)](https://github.com/litongxin520/control-lab/actions/workflows/ci.yml) [![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![GitHub stars](https://img.shields.io/github/stars/litongxin520/control-lab?style=social)](https://github.com/litongxin520/control-lab/stargazers)

![Root locus with direction arrows](docs/root_locus.png)


一个用纯数值方法实现的自动控制理论工具箱（Python + numpy + matplotlib），不依赖
python-control / scipy，适合课程学习、作业验算与二次开发。所有数值都用教材例题
做了单元测试验证。

## 功能

- **传递函数建模**：极点/零点、直流增益、串联/并联/反馈连接、特征多项式
- **时域响应**：RK4 数值积分求阶跃/脉冲响应，上升时间、超调量、调节时间等指标
- **频域分析**：Bode / Nyquist 数据、增益裕度、相位裕度、穿越频率
- **根轨迹**：分支连续性跟踪、分离点解析求解（dK/ds=0）、带方向箭头的绘图
- **稳定性判据**：劳斯判据与临界增益二分搜索、奈奎斯特判据（包围圈数计数）
- **PID 整定**：Ziegler-Nichols（临界比例度法 + 反应曲线法）、ITAE 试凑优化
- **状态空间**：能控/能观性、Ackermann 极点配置、传递函数转能控标准型

## 安装

```bash
pip install -r requirements.txt
```

## 运行示例

教材例题 $G(s)=\dfrac{K_g}{s(s+2)(s+7)}$ 全套分析：

```bash
python examples/demo.py
```

输出（实测）：

```
开环极点: [-7. -2.  0.]
劳斯临界增益 Kg = 126.0 (教材值 126)
分离点 (s, K): [(-0.9183, 6.0411)]
裕度 (K=10): {'gain_margin_db': 22.007, 'phase_margin_deg': 65.883, ...}
K=10 闭环阶跃指标: 超调 3.09%, 调节时间 5.09s
```

图表生成到 `examples/output/`：

| 文件 | 内容 |
|---|---|
| `root_locus.png` | 根轨迹（每条分支带增益增大方向箭头，× 为开环极点） |
| `bode.png` | K=10 时 Bode 图（幅频 + 相频） |
| `nyquist.png` | K=10 时 Nyquist 图（红 × 为 -1 点） |
| `step_response.png` | K=10 闭环单位阶跃响应 |

## 快速上手

```python
from control_lab import TransferFunction, critical_gain, margins, step_response, step_info

g = TransferFunction([1], [1, 9, 14, 0])      # 1/[s(s+2)(s+7)]
print(critical_gain(g))                        # 126.0
print(margins(TransferFunction([10], [1, 9, 14, 0])))
t, y = step_response(g.feedback(), t_end=15)
print(step_info(t, y))
```

## 测试

```bash
python -m unittest discover -s tests -v
```

15 个测试用已知结果验证：临界增益 126、分离点 -0.9183（K=6.0411）、
K=126 时虚轴交点 ±j3.742、二阶系统 ζ=0.5 超调 16.3%、积分环节 Bode
-20dB/dec 与 -90°、奈奎斯特判据 Z 计数、极点配置特征值等。

## 说明与局限

- 奈奎斯特判据实现要求开环无虚轴极点（含积分环节时请先做等效处理或用裕度判断）。
- 脉冲响应只支持严格真分式。
- PID 试凑为随机搜索，结果随种子变化，仅作整定初值参考。

## License

MIT
