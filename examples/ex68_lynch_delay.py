"""
範例 68：方程裡多了過去（Lynch《Dynamical Systems with Applications using Python》第 12 章；lynch_ds 的 L1201–L1207）

`combkit.ds_delay`（第 12 章的數學，numba 加速）。先算、assert，再畫：
    例 12.1：x' = −x(t−1) 的步進法（精確多項式）＝ RK4＋Hermite；
    例 12.3：式 (12.7) 的根 λ_k = W_k(−μ)，μ = π/2 時最右邊一對過虛軸；
    Mackey–Glass：δ = 1（τ = 2）混沌，Lyapunov 指數兩種算法；
    ENSO：Hopf 在 2.0603，書上的 1.84 只是歷史 T = 0.1 的門檻。
`combkit.draw.ds_draw`：HistoryPlot、DelayWindow、DelayBelt、EigenPlane、ScatterImage。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex68_lynch_delay.py LynchDelayExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_delay as D12
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    t, x = D12.ex2_curve("one", T=10.0, h=0.01)
    assert abs(float(x[-1]) - float(D12.steps_x(10.0))) < 1e-8
    assert abs(D12.lambert_roots(math.pi / 2)[0].real) < 1e-12
    V = D12.card_values("mg", "enso")
    assert 0.07 < V["mg"]["lam1"][0] < 0.09
    assert abs(V["enso"]["tau_H"] - 2.0603) < 1e-3 and abs(V["enso"]["th01"] - 1.84) < 0.005
    return V


class LynchDelayExample(ChuScene):
    def construct(self):
        V = check()
        self.show_header("範例 68  方程裡多了過去（Lynch 第 12 章）")
        # 1. 步進法與滑動的窗
        t, x = D12.ex2_curve("one", T=10.0, h=0.01)
        p = DD.HistoryPlot((-1, 10), (-0.8, 1.2), width=6.4, height=2.2, xticks=[-1, 0, 2, 4, 6, 8, 10], yticks=[-0.5, 0, 0.5, 1])
        p.move_to(3.0 * LEFT + 1.4 * UP)
        hist = p.line(t[t <= 0], x[t <= 0], color=DD.HISTORY_COLOR, width=4)
        bands = DD.step_bands(p, list(range(0, 11)))
        tr = ValueTracker(0.1)
        c = DD.grow_curve(p, t, x, tr, dot=False)
        w = DD.DelayWindow(p, t, x, 1.0, tr)
        # 2. 輸送帶：Mackey–Glass
        tm, xm = D12.mg_run(1.0, T=600.0, tail=120.0)
        tm = tm - tm[0]
        belt = DD.DelayBelt(tm, xm, 2.0, tr, width=4.6, height=1.1, ylim=(0.2, 1.5), center=3.0 * LEFT + 1.4 * DOWN, names=("骨髓", "血液"), tex=False, font_size=20)
        # 3. 根過虛軸
        mus = np.linspace(0.4, 2.6, 89)
        F = D12.root_frames(mus, K=2)
        mu = ValueTracker(0.4)
        eig = DD.EigenPlane((-3, 1), (-9, 9), width=3.6, height=4.8, step=(1, 3), numbers=True)
        eig.move_to(3.8 * RIGHT + 0.1 * DOWN)
        pairs = VGroup(*[eig.pair(lambda k=k: complex(np.interp(mu.get_value(), mus, F[:, k].real), np.interp(mu.get_value(), mus, F[:, k].imag))) for k in range(2)])
        assert_in_frame(p, belt, eig)
        self.add(p, bands, hist, c, w, belt, eig, pairs)
        self.say("要知道未來，先給一整段過去")
        self.play(tr.animate.set_value(0.9), mu.animate.set_value(math.pi / 2), run_time=5, rate_func=linear)
        self.say("最右邊那對根一過虛軸，環就出來了")
        self.wait(1)
