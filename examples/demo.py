"""CLI 示例：教材例题 G(s)=Kg/[s(s+2)(s+7)] 全套分析并生成图表 PNG。
用法：python examples/demo.py [--outdir examples/output]"""
import argparse, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from control_lab import (TransferFunction, step_response, step_info, bode_data,
                         nyquist_data, margins, critical_gain, plot_root_locus,
                         breakaway_points, tune_pid)

def main():
    ap = argparse.ArgumentParser(description='自动控制工具箱示例')
    ap.add_argument('--outdir', default=os.path.join(os.path.dirname(__file__), 'output'))
    args = ap.parse_args(); os.makedirs(args.outdir, exist_ok=True)
    plant = TransferFunction([1], [1, 9, 14, 0])  # 1/[s(s+2)(s+7)]
    print('开环极点:', plant.poles)
    print('劳斯临界增益 Kg =', round(critical_gain(plant), 4), '(教材值 126)')
    print('分离点 (s, K):', [(round(s,4), round(k,4)) for s, k in breakaway_points(plant)])
    print('裕度 (K=10):', {k: round(v,3) for k, v in margins(TransferFunction([10],[1,9,14,0])).items()})
    closed = TransferFunction([10], [1, 9, 14, 0]).feedback()
    t, y = step_response(closed, t_end=15)
    print('K=10 闭环阶跃指标:', {k: round(v,4) for k, v in step_info(t, y).items()})
    print('PID 试凑整定:', tune_pid(plant, t_end=20))
    # 图 1 根轨迹（带箭头）
    fig, ax = plt.subplots(figsize=(7,6)); plot_root_locus(plant, ax=ax, title='Root locus of 1/[s(s+2)(s+7)]')
    ax.set_xlim(-10, 2); ax.set_ylim(-6, 6); fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, 'root_locus.png'), dpi=150); plt.close(fig)
    # 图 2 Bode
    w, mag, phase = bode_data(TransferFunction([10],[1,9,14,0]))
    fig, axes = plt.subplots(2, 1, figsize=(7,6), sharex=True)
    axes[0].semilogx(w, mag); axes[0].set_ylabel('Magnitude (dB)'); axes[0].grid(alpha=.3)
    axes[1].semilogx(w, phase); axes[1].set_ylabel('Phase (deg)'); axes[1].set_xlabel('w (rad/s)'); axes[1].grid(alpha=.3)
    fig.suptitle('Bode plot, K=10'); fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, 'bode.png'), dpi=150); plt.close(fig)
    # 图 3 Nyquist
    g = nyquist_data(TransferFunction([10],[1,9,14,0]))
    fig, ax = plt.subplots(figsize=(7,6)); ax.plot(g.real, g.imag, lw=1.2)
    ax.plot([-1],[0],'rx',ms=12,mew=2); ax.set_xlim(-3,1); ax.set_ylim(-3,3)
    ax.set_xlabel('Real'); ax.set_ylabel('Imag'); ax.set_title('Nyquist plot, K=10'); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir,'nyquist.png'), dpi=150); plt.close(fig)
    # 图 4 阶跃响应
    fig, ax = plt.subplots(figsize=(7,5)); ax.plot(t, y); ax.axhline(1,color='k',lw=.6,ls='--')
    ax.set_xlabel('t (s)'); ax.set_ylabel('y(t)'); ax.set_title('Closed-loop step response, K=10'); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir,'step_response.png'), dpi=150); plt.close(fig)
    print('图表已生成到', args.outdir)

if __name__ == '__main__':
    main()
