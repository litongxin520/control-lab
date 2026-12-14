"""根轨迹计算（连续性跟踪）与绘图（带方向箭头）。"""
from __future__ import annotations
import numpy as np

def root_locus(tf, gains=None):
    if gains is None:
        gains = np.concatenate([[0], np.logspace(-3, 4, 800)])
    n = tf.order
    branches = np.zeros((len(gains), n), dtype=complex)
    prev = None
    for i, k in enumerate(gains):
        roots = np.roots(tf.characteristic(k))
        if prev is not None and n:
            # 贪心最近邻匹配，保证分支连续
            order, used = [], set()
            for p in prev:
                d = [abs(r - p) if j not in used else np.inf for j, r in enumerate(roots)]
                j = int(np.argmin(d)); used.add(j); order.append(j)
            roots = roots[order]
        branches[i] = roots; prev = roots
    return gains, branches

def breakaway_points(tf, gains=None):
    """分离/会合点：K(s) = -den(s)/num(s)，解 dK/ds = 0，取实根且 K>0。"""
    num, den = tf.num, tf.den
    dnum = np.polyder(num) if len(num) > 1 else np.array([0.0])
    dden = np.polyder(den)
    poly = np.polysub(np.convolve(dden, num), np.convolve(den, dnum))
    pts = []
    for r in np.roots(poly):
        if abs(r.imag) > 1e-6:
            continue
        s = r.real
        if abs(np.polyval(num, s)) < 1e-12:
            continue
        k = -np.polyval(den, s) / np.polyval(num, s)
        if k > 0:
            pts.append((float(s), float(k)))
    return sorted(pts)

def plot_root_locus(tf, ax=None, gains=None, title='Root Locus'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    gains, branches = root_locus(tf, gains)
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    for j in range(tf.order):
        x, y = branches[:, j].real, branches[:, j].imag
        ax.plot(x, y, lw=1.4)
        # 按弧长比例放方向箭头（增益增大方向）
        # 按增益采样点比例放箭头（增益对数采样，箭头分布更均匀）
        for frac in (0.35, 0.6, 0.85):
            i = min(max(int(frac * len(x)), 1), len(x) - 1)
            ax.annotate('', xy=(x[i], y[i]), xytext=(x[i-1], y[i-1]),
                        arrowprops=dict(arrowstyle='->', lw=1.6, mutation_scale=18))
    ax.plot(tf.poles.real, tf.poles.imag, 'x', ms=10, mew=2, label='open-loop poles')
    if len(tf.zeros):
        ax.plot(tf.zeros.real, tf.zeros.imag, 'o', ms=8, mfc='none', mew=2, label='open-loop zeros')
    ax.axhline(0, color='k', lw=0.6); ax.axvline(0, color='k', lw=0.6)
    ax.set_xlabel('Real'); ax.set_ylabel('Imag'); ax.set_title(title)
    ax.grid(alpha=0.3); ax.legend(loc='best')
    return ax
