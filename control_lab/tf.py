"""传递函数建模。系数按 s 的降幂排列。"""
from __future__ import annotations
import numpy as np

class TransferFunction:
    def __init__(self, num, den):
        num = np.asarray(num, dtype=float).ravel()
        den = np.asarray(den, dtype=float).ravel()
        num = np.trim_zeros(num, 'f'); den = np.trim_zeros(den, 'f')
        if den.size == 0 or np.all(den == 0):
            raise ValueError('分母不能为零多项式')
        if num.size == 0:
            num = np.array([0.0])
        if num.size - 1 > den.size - 1:
            raise ValueError('只支持真分式/严格真分式传递函数')
        self.num, self.den = num, den
    @property
    def order(self): return len(self.den) - 1
    @property
    def poles(self): return np.roots(self.den) if self.order else np.array([])
    @property
    def zeros(self): return np.roots(self.num) if len(self.num) > 1 else np.array([])
    def __call__(self, s):
        return np.polyval(self.num, s) / np.polyval(self.den, s)
    def dc_gain(self):
        if abs(self.den[-1]) < 1e-14: return float('inf')
        return float(self.num[-1] / self.den[-1])
    def is_stable(self):
        return bool(np.all(np.real(self.poles) < -1e-10)) if self.order else True
    def series(self, other):
        return TransferFunction(np.convolve(self.num, other.num), np.convolve(self.den, other.den))
    __mul__ = series
    def parallel(self, other):
        n = np.polyadd(np.convolve(self.num, other.den), np.convolve(other.num, self.den))
        return TransferFunction(n, np.convolve(self.den, other.den))
    __add__ = parallel
    def feedback(self, other=None, sign=-1):
        """单位反馈（默认负反馈）闭环传递函数。"""
        if other is None:
            other = TransferFunction([1], [1])
        loop_num = np.convolve(self.num, other.num)
        loop_den = np.convolve(self.den, other.den)
        den = np.polyadd(loop_den, -sign * loop_num)
        num = np.convolve(self.num, other.den)
        return TransferFunction(num, den)
    def characteristic(self, gain=1.0):
        """1 + gain*G(s) = 0 的特征多项式系数。"""
        return np.polyadd(self.den, gain * self.num)
    def to_state_space(self):
        """能控标准型。"""
        from .statespace import StateSpace
        n = self.order
        if n == 0:
            return StateSpace(np.zeros((0,0)), np.zeros((0,1)), np.zeros((1,0)), np.array([[self.dc_gain()]]))
        a = self.den / self.den[0]
        b = np.zeros(n + 1); b[n + 1 - len(self.num):] = self.num / self.den[0]
        A = np.zeros((n, n)); A[0, :] = -a[1:]; A[1:, :-1] = np.eye(n - 1)
        B = np.zeros((n, 1)); B[0, 0] = 1.0
        C = (b[1:] - b[0] * a[1:]).reshape(1, n)
        D = np.array([[b[0]]])
        return StateSpace(A, B, C, D)
    def __repr__(self):
        return f'TransferFunction(num={self.num.tolist()}, den={self.den.tolist()})'
