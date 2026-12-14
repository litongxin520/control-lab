"""劳斯判据与临界增益。"""
from __future__ import annotations
import numpy as np

def routh_array(coeffs, eps=1e-9):
    coeffs = np.asarray(coeffs, float)
    n = len(coeffs) - 1
    cols = (n + 2) // 2
    table = np.zeros((n + 1, cols))
    table[0, :len(coeffs[0::2])] = coeffs[0::2]
    if n >= 1:
        table[1, :len(coeffs[1::2])] = coeffs[1::2]
    for i in range(2, n + 1):
        if abs(table[i-1, 0]) < eps:
            table[i-1, 0] = eps  # epsilon 法
        for j in range(cols - 1):
            table[i, j] = (table[i-1, 0] * table[i-2, j+1] - table[i-2, 0] * table[i-1, j+1]) / table[i-1, 0]
    return table

def routh_sign_changes(coeffs):
    first = routh_array(coeffs)[:, 0]
    signs = np.sign(first[np.abs(first) > 1e-12])
    return int(np.sum(np.diff(signs) != 0))

def routh_stable(coeffs):
    return routh_sign_changes(coeffs) == 0 and np.all(np.asarray(coeffs) > 0)

def critical_gain(tf, k_lo=1e-6, k_hi=1e7):
    """开环 G(s) 串联增益 K 时闭环临界稳定增益（二分搜索劳斯符号变化）。"""
    def changes(k): return routh_sign_changes(tf.characteristic(k))
    base = changes(k_lo)
    # 扫描找第一个变化区间
    ks = np.logspace(np.log10(k_lo), np.log10(k_hi), 2000)
    prev_k, prev_c = ks[0], base
    bracket = None
    for k in ks[1:]:
        c = changes(k)
        if c != prev_c:
            bracket = (prev_k, k); break
        prev_k, prev_c = k, c
    if bracket is None:
        return float('inf')
    lo, hi = bracket
    c_lo = changes(lo)
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if changes(mid) == c_lo: lo = mid
        else: hi = mid
    return float(np.sqrt(lo * hi))
