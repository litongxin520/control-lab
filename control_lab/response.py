"""时域响应：RK4 数值积分。"""
from __future__ import annotations
import numpy as np

def _simulate(ss, t, u_func, x0=None):
    t = np.asarray(t, float); n = ss.n
    x = np.zeros(n) if x0 is None else np.asarray(x0, float).copy()
    y = np.empty(len(t))
    def f(tt, xx):
        return ss.A @ xx + (ss.B @ np.atleast_1d(u_func(tt))).ravel()
    for i, tt in enumerate(t):
        y[i] = float((ss.C @ x).ravel()[0] + (ss.D @ np.atleast_1d(u_func(tt))).ravel()[0]) if n or True else 0.0
        if i == len(t) - 1 or n == 0: continue
        h = t[i+1] - t[i]
        k1 = f(tt, x); k2 = f(tt + h/2, x + h/2*k1)
        k3 = f(tt + h/2, x + h/2*k2); k4 = f(tt + h, x + h*k3)
        x = x + h/6 * (k1 + 2*k2 + 2*k3 + k4)
    return y

def step_response(tf, t=None, t_end=10.0, n_points=2001):
    if t is None: t = np.linspace(0, t_end, n_points)
    return np.asarray(t), _simulate(tf.to_state_space(), t, lambda tt: 1.0)

def impulse_response(tf, t=None, t_end=10.0, n_points=2001):
    """严格真分式：脉冲响应 = C e^{At} B，即 x(0)=B、u=0。"""
    if len(tf.num) == len(tf.den):
        raise ValueError('非严格真分式含直通项，脉冲响应含 delta 分量，不在此处理')
    if t is None: t = np.linspace(0, t_end, n_points)
    ss = tf.to_state_space()
    return np.asarray(t), _simulate(ss, t, lambda tt: 0.0, x0=ss.B.ravel())

def step_info(t, y):
    """上升时间(10-90%)、峰值、超调量、调节时间(2%)、稳态值。"""
    t, y = np.asarray(t), np.asarray(y)
    y_final = y[-1]; peak_i = int(np.argmax(y)); peak = y[peak_i]
    overshoot = max(0.0, (peak - y_final) / abs(y_final) * 100) if y_final != 0 else 0.0
    def cross(level):
        idx = np.where(y >= level)[0]
        return float(t[idx[0]]) if len(idx) else float('nan')
    rise = cross(0.9*y_final) - cross(0.1*y_final) if y_final > 0 else float('nan')
    band = 0.02 * abs(y_final)
    outside = np.where(np.abs(y - y_final) > band)[0]
    settling = float(t[outside[-1]]) if len(outside) else 0.0
    return dict(rise_time=rise, peak=float(peak), peak_time=float(t[peak_i]),
                overshoot_percent=float(overshoot), settling_time=settling,
                steady_state=float(y_final))
