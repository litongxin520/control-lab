import os, sys, unittest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import numpy as np
from control_lab import *

class TestTransferFunction(unittest.TestCase):
    def test_poles_zeros_dc(self):
        g = TransferFunction([2], [1, 3, 2])  # 2/((s+1)(s+2))
        self.assertAlmostEqual(g.dc_gain(), 1.0)
        self.assertTrue(np.allclose(sorted(g.poles.real), [-2, -1]))
        self.assertTrue(g.is_stable())
    def test_feedback(self):
        g = TransferFunction([10], [1, 9, 14, 0])
        closed = g.feedback()
        self.assertAlmostEqual(closed.dc_gain(), 1.0)

class TestResponse(unittest.TestCase):
    def test_second_order_overshoot(self):
        # wn=2, zeta=0.5: 超调 exp(-pi*zeta/sqrt(1-zeta^2)) = 16.3%
        g = TransferFunction([4], [1, 2, 4])
        t, y = step_response(g, t_end=10)
        info = step_info(t, y)
        self.assertAlmostEqual(info['steady_state'], 1.0, places=3)
        self.assertAlmostEqual(info['overshoot_percent'], 16.30, delta=0.6)
    def test_impulse_integrator(self):
        t, y = impulse_response(TransferFunction([1], [1, 1]), t_end=5)
        self.assertAlmostEqual(y[0], 1.0, delta=0.01)
        self.assertAlmostEqual(y[-1], np.exp(-5), delta=0.01)

class TestFrequency(unittest.TestCase):
    def test_integrator_bode(self):
        w, mag, phase = bode_data(TransferFunction([1], [1, 0]), w=np.array([1.0, 10.0]))
        self.assertAlmostEqual(mag[0], 0.0, delta=0.01)
        self.assertAlmostEqual(mag[1], -20.0, delta=0.01)
        self.assertAlmostEqual(phase[0], -90.0, delta=0.01)
    def test_margins_textbook(self):
        # K=10, G=10/[s(s+2)(s+7)]: 增益裕度 20log10(126/10)=22.0 dB
        m = margins(TransferFunction([10], [1, 9, 14, 0]))
        self.assertAlmostEqual(m['gain_margin_db'], 20*np.log10(12.6), delta=0.3)
        self.assertGreater(m['phase_margin_deg'], 0)

class TestStability(unittest.TestCase):
    def test_routh(self):
        self.assertTrue(routh_stable([1, 9, 14, 10]))
        self.assertFalse(routh_stable([1, 9, 14, 200]))
    def test_critical_gain_126(self):
        g = TransferFunction([1], [1, 9, 14, 0])  # Kg/[s(s+2)(s+7)]
        self.assertAlmostEqual(critical_gain(g), 126.0, delta=0.5)
    def test_nyquist_criterion(self):
        stable = TransferFunction([10], [1, 6, 11, 6])   # 10/((s+1)(s+2)(s+3)) 闭环稳定
        z, p, n = nyquist_criterion(stable)
        self.assertEqual((z, p), (0, 0))
        unstable = TransferFunction([100], [1, 6, 11, 6]) # 临界 K=60, K=100 不稳定
        z, p, n = nyquist_criterion(unstable)
        self.assertEqual(z, 2)

class TestRootLocus(unittest.TestCase):
    def test_breakaway(self):
        g = TransferFunction([1], [1, 9, 14, 0])
        pts = breakaway_points(g)
        self.assertTrue(any(abs(s - (-0.9183)) < 0.05 for s, k in pts), pts)
    def test_locus_endpoints(self):
        g = TransferFunction([1], [1, 9, 14, 0])
        gains, branches = root_locus(g, gains=np.array([0.0, 126.0]))
        self.assertTrue(np.allclose(sorted(branches[0].real), [-7, -2, 0], atol=1e-6))
        # K=126 时一对极点在虚轴 +-j3.742
        imag = sorted(abs(branches[1].imag))
        self.assertAlmostEqual(imag[-1], 3.742, delta=0.05)

class TestPID(unittest.TestCase):
    def test_zn_ultimate(self):
        r = ziegler_nichols_ultimate(ku=10, pu=4)
        self.assertAlmostEqual(r['kp'], 6.0); self.assertAlmostEqual(r['ki'], 3.0)
        self.assertAlmostEqual(r['kd'], 3.0)
    def test_tune_pid_stabilizes(self):
        plant = TransferFunction([1], [1, 9, 14, 0])
        r = tune_pid(plant, t_end=20, iterations=200)
        self.assertTrue(np.isfinite(r['cost']))
        self.assertAlmostEqual(r['step']['steady_state'], 1.0, delta=0.05)

class TestStateSpace(unittest.TestCase):
    def test_pole_placement(self):
        g = TransferFunction([1], [1, 9, 14, 0])
        ss = g.to_state_space()
        self.assertTrue(ss.is_controllable())
        K = ss.pole_placement([-2, -3, -4])
        poles = sorted(ss.closed_loop(K).poles.real)
        self.assertTrue(np.allclose(poles, [-4, -3, -2], atol=1e-6))
    def test_observability(self):
        ss = StateSpace([[0,1],[-2,-3]], [[0],[1]], [[1,0]])
        self.assertTrue(ss.is_observable())

if __name__ == '__main__':
    unittest.main()
