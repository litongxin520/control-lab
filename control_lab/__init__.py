"""自动控制理论工具箱。"""
from .tf import TransferFunction
from .statespace import StateSpace
from .response import step_response, impulse_response, step_info
from .frequency import bode_data, nyquist_data, margins, nyquist_criterion
from .stability import routh_array, routh_stable, critical_gain
from .root_locus import root_locus, breakaway_points, plot_root_locus
from .pid import ziegler_nichols_ultimate, ziegler_nichols_reaction, pid_controller, tune_pid
__all__ = [n for n in dir() if not n.startswith('_')]
__version__ = '0.1.0'
