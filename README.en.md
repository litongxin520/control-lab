# control-lab

[中文](README.md) | [English](README.en.md)

[![CI](https://github.com/litongxin520/control-lab/actions/workflows/ci.yml/badge.svg)](https://github.com/litongxin520/control-lab/actions/workflows/ci.yml) [![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![GitHub stars](https://img.shields.io/github/stars/litongxin520/control-lab?style=social)](https://github.com/litongxin520/control-lab/stargazers)

![Root locus with direction arrows](docs/root_locus.png)

An automatic control theory toolbox in pure numerical Python (numpy + matplotlib) — no python-control, no scipy. Built for coursework, homework verification and hacking. Every numeric routine is unit-tested against textbook examples.

## Features

- **Transfer-function modeling**: poles/zeros, DC gain, series/parallel/feedback interconnection, characteristic polynomial
- **Time response**: RK4 integration for step/impulse response; rise time, overshoot, settling time
- **Frequency analysis**: Bode / Nyquist data, gain & phase margins, crossover frequencies
- **Root locus**: branch continuity tracking, analytic breakaway points (dK/ds = 0), plots with direction arrows
- **Stability criteria**: Routh criterion with critical-gain bisection, Nyquist encirclement counting
- **PID tuning**: Ziegler–Nichols (ultimate-gain & reaction-curve), ITAE refinement search
- **State space**: controllability/observability, Ackermann pole placement, controllable canonical form

## Quick Start

```bash
git clone https://github.com/litongxin520/control-lab.git
cd control-lab
pip install -r requirements.txt
python examples/demo.py          # generates root-locus / Bode / Nyquist / step plots
python -m unittest discover -s tests -v
```

## Architecture

```
control_lab/
├── tf.py          # transfer functions, interconnection, RK4 response
├── frequency.py   # Bode / Nyquist / margins
├── root_locus.py  # root locus computation & plotting
├── stability.py   # Routh & Nyquist criteria
├── pid.py         # Ziegler-Nichols + ITAE tuning
└── statespace.py  # controllability, Ackermann placement
```

## Examples

| Root locus | Bode |
|---|---|
| ![Root locus](docs/root_locus.png) | ![Bode](docs/bode.png) |

| Nyquist | Step response |
|---|---|
| ![Nyquist](docs/nyquist.png) | ![Step response](docs/step_response.png) |

Verified example: for `G(s) = K / [s(s+2)(s+7)]` the Routh critical gain is exactly **K = 126** (crossing at ±j3.742) — asserted in the test suite.

## Contributing

Issues and PRs are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md).

## License

[MIT](LICENSE)
