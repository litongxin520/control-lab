"""状态空间模型、能控/能观性与极点配置（Ackermann 公式）。"""
from __future__ import annotations
import numpy as np

class StateSpace:
    def __init__(self, A, B, C, D=None):
        self.A = np.asarray(A, float); self.B = np.asarray(B, float)
        self.C = np.asarray(C, float)
        self.D = np.zeros((self.C.shape[0], self.B.shape[1])) if D is None else np.asarray(D, float)
    @property
    def n(self): return self.A.shape[0]
    @property
    def poles(self): return np.linalg.eigvals(self.A) if self.n else np.array([])
    def controllability_matrix(self):
        blocks, M = [], np.eye(self.n)
        for _ in range(self.n):
            blocks.append(M @ self.B); M = M @ self.A
        return np.hstack(blocks) if blocks else np.zeros((0,0))
    def observability_matrix(self):
        blocks, M = [], np.eye(self.n)
        for _ in range(self.n):
            blocks.append(self.C @ M); M = M @ self.A
        return np.vstack(blocks) if blocks else np.zeros((0,0))
    def is_controllable(self):
        return np.linalg.matrix_rank(self.controllability_matrix()) == self.n
    def is_observable(self):
        return np.linalg.matrix_rank(self.observability_matrix()) == self.n
    def pole_placement(self, desired_poles):
        """Ackermann 公式求状态反馈增益 K（u = -Kx）。"""
        if not self.is_controllable():
            raise ValueError('系统不能控，无法任意配置极点')
        desired = np.poly(np.asarray(desired_poles, dtype=complex))
        if np.max(np.abs(desired.imag)) > 1e-8:
            raise ValueError('期望极点须共轭成对')
        desired = desired.real
        # phi(A) = A^n + a1 A^(n-1) + ... + an I
        phi = np.zeros_like(self.A, dtype=float)
        for i, c in enumerate(desired):
            phi += c * np.linalg.matrix_power(self.A, self.n - i)
        ctrb_inv = np.linalg.inv(self.controllability_matrix())
        K = ctrb_inv[-1:, :] @ phi
        return K
    def closed_loop(self, K):
        return StateSpace(self.A - self.B @ np.asarray(K, float), self.B, self.C, self.D)
