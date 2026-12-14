"""频域分析：Bode / Nyquist 数据与裕度、奈奎斯特判据。"""
from __future__ import annotations
import numpy as np

def freq_response(tf, w):
    w = np.asarray(w, float)
    return tf(1j * w)

def bode_data(tf, w=None):
    if w is None: w = np.logspace(-3, 3, 2000)
    g = freq_response(tf, w)
    mag_db = 20 * np.log10(np.abs(g))
    phase = np.degrees(np.unwrap(np.angle(g)))
    return w, mag_db, phase

def nyquist_data(tf, w=None):
    if w is None: w = np.logspace(-4, 4, 4000)
    g_pos = freq_response(tf, w)
    g_neg = np.conj(g_pos[::-1])
    return np.concatenate([g_neg, g_pos])

def margins(tf, w=None):
    """增益裕度(dB)、相位裕度(deg) 及对应频率（插值求交点）。"""
    if w is None: w = np.logspace(-4, 4, 20000)
    _, mag, phase = bode_data(tf, w)
    gm = pm = w_pc = w_gc = float('inf')
    # 相位穿越 -180 度
    d = phase + 180
    idx = np.where(np.diff(np.sign(d)) != 0)[0]
    if len(idx):
        i = idx[0]; frac = d[i] / (d[i] - d[i+1])
        w_pc = float(np.exp(np.log(w[i]) + frac * (np.log(w[i+1]) - np.log(w[i]))))
        gm = float(-(mag[i] + frac * (mag[i+1] - mag[i])))
    idx = np.where(np.diff(np.sign(mag)) != 0)[0]
    if len(idx):
        i = idx[0]; frac = mag[i] / (mag[i] - mag[i+1])
        w_gc = float(np.exp(np.log(w[i]) + frac * (np.log(w[i+1]) - np.log(w[i]))))
        pm = float(180 + phase[i] + frac * (phase[i+1] - phase[i]))
    return dict(gain_margin_db=gm, phase_margin_deg=pm,
                phase_crossover_w=w_pc, gain_crossover_w=w_gc)

def nyquist_criterion(tf):
    """奈奎斯特判据（开环无虚轴极点时）：Z = P - N_ccw。
    返回 (闭环右半平面极点数 Z, 开环右半平面极点数 P, 逆时针包围 -1 圈数)。"""
    poles = tf.poles
    if np.any(np.abs(np.real(poles)) < 1e-9):
        raise ValueError('开环含虚轴极点，需绕行处理，本实现不支持')
    P = int(np.sum(np.real(poles) > 0))
    w = np.concatenate([np.logspace(-6, 6, 60000)])
    g = nyquist_data(tf, w)
    z = g + 1.0
    dtheta = np.angle(z[1:] / z[:-1])
    # 闭合曲线：末端回到起点
    dtheta = np.append(dtheta, np.angle(z[0] / z[-1]))
    n_ccw = int(round(np.sum(dtheta) / (2 * np.pi)))
    Z = P - n_ccw
    return Z, P, n_ccw
