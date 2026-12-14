"""PID 整定：Ziegler-Nichols 与试凑（数值优化）。"""
from __future__ import annotations
import numpy as np
from .tf import TransferFunction
from .response import step_response, step_info

def ziegler_nichols_ultimate(ku, pu, kind='PID'):
    table = {'P': (0.5, None, None), 'PI': (0.45, pu/1.2, None),
             'PID': (0.6, pu/2, pu/8)}
    kp_f, ti, td = table[kind]
    kp = kp_f * ku
    ki = kp / ti if ti else 0.0
    kd = kp * td if td else 0.0
    return dict(kp=kp, ki=ki, kd=kd)

def ziegler_nichols_reaction(k, L, T, kind='PID'):
    """反应曲线法：一阶加纯滞后近似 K e^{-Ls}/(Ts+1)。"""
    if kind == 'P': kp, ti, td = T/(k*L), None, None
    elif kind == 'PI': kp, ti, td = 0.9*T/(k*L), L/0.3, None
    else: kp, ti, td = 1.2*T/(k*L), 2*L, 0.5*L
    return dict(kp=kp, ki=kp/ti if ti else 0.0, kd=kp*td if td else 0.0)

def pid_controller(kp, ki, kd, n_filter=100.0):
    """带微分滤波的 PID 传递函数（真分式）。"""
    # (kd s^2 + kp s + ki)/s * n/(s+n) 的近似实现用串联
    if ki == 0 and kd == 0:
        return TransferFunction([kp], [1])
    if kd != 0:
        # (kd s^2 + kp s + ki)/s * N/(s+N)，整体为真分式
        num = n_filter * np.array([kd, kp, ki], dtype=float)
        den = [1, n_filter, 0]
        return TransferFunction(num, den)
    return TransferFunction([kp, ki], [1, 0])

def tune_pid(plant, t_end=20.0, seed=0, iterations=400):
    """随机搜索 + 局部细化，最小化 ITAE + 超调惩罚。"""
    rng = np.random.default_rng(seed)
    t = np.linspace(0, t_end, 1001)
    def cost(params):
        kp, ki, kd = params
        try:
            closed = plant.feedback(pid_controller(kp, ki, kd)) if False else None
        except Exception:
            return np.inf
        # 前向通路 = PID * plant，单位负反馈
        loop = pid_controller(kp, ki, kd).series(plant)
        closed = loop.feedback()
        if not closed.is_stable(): return np.inf
        _, y = step_response(closed, t=t)
        if not np.all(np.isfinite(y)): return np.inf
        itae = np.trapz(t * np.abs(1 - y), t)
        over = max(0.0, y.max() - 1.0)
        return itae + 20 * over**2
    best, best_c = None, np.inf
    center = np.array([1.0, 0.5, 0.1]); scale = np.array([2.0, 1.0, 0.5])
    for it in range(iterations):
        cand = np.abs(center + rng.normal(0, 1, 3) * scale * (0.995 ** it))
        c = cost(cand)
        if c < best_c:
            best, best_c = cand, c; center = cand
    kp, ki, kd = best
    loop = pid_controller(kp, ki, kd).series(plant)
    _, y = step_response(loop.feedback(), t=t)
    return dict(kp=float(kp), ki=float(ki), kd=float(kd), cost=float(best_c),
                step=step_info(t, y))
