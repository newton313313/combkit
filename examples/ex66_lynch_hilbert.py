"""
範例 66：最多幾個環（Lynch《Dynamical Systems with Applications using Python》第 11 章；lynch_ds 的 L1101–L1107）

`combkit.ds_hilbert`（第 11 章的數學，依賴 `combkit.ds_lcbif`，numba 加速）。先算、assert，再畫：
    例 11.2：g₃ 的一對根 0.37415、3.51574，兩邊各一個環（A 環穩定 T = 5.602、O 環不穩定 T = 8.875），畫在 Poincaré 圓盤上；
    非書上：一組二次系統，環恰好在 c = 0.1、0.2、0.3（Newton 解出來）；
    表 11.1：Ĥ(m, n) 與公式 ⌊(2n+1)/3⌋ 一致；
    環的個數的尺：下界靠造，上界靠證。
`combkit.draw.ds_draw`：PoincareDisk、BoundBar、HatTable。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex66_lynch_hilbert.py LynchHilbertExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_hilbert as D11
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = D11.card_values("ex2", "quad3", "hat")
    assert abs(V["ex2"]["th"][0] - 0.37415) < 1e-5 and abs(V["ex2"]["th"][1] - 3.51574) < 1e-5
    assert abs(V["ex2"]["TA"] - 5.6017) < 1e-3 and abs(V["ex2"]["TO"] - 8.8755) < 1e-3
    assert V["ex2"]["IA"] < 0 < V["ex2"]["IO"]
    assert V["quad3"]["cs"] == (0.1, 0.2, 0.3) and list(V["quad3"]["kinds"]) == ["stable", "unstable", "stable"]
    assert V["hat"]["cells"][(2, 7)] == (2 * 7 + 1) // 3 == 5
    return V


class LynchHilbertExample(ChuScene):
    def construct(self):
        V = check()
        self.show_header("範例 66  最多幾個環（Lynch 第 11 章）")
        # 1. 例 11.2：整個平面裝進圓盤
        S, C, R = D11.EX2(), D11.ex2_cycles(), D11.ex2_arcs()
        d = DD.PoincareDisk(radius=2.3)
        d.move_to(3.4 * LEFT + 0.3 * UP)
        L = d.orbit(D11.line_L1(), color=YELLOW, width=2)
        arrows = d.rim_arrows(lambda t: D11.g_theta(S, t), n=20)
        marks = VGroup(d.inf_mark(R["t1"], "saddle"), d.inf_mark(R["t2"], "saddle"))
        A = d.plane_orbit(C["A"]["pts"], color=DD.STABLE_COLOR)
        O = DashedVMobject(d.plane_orbit(C["O"]["pts"], color=DD.UNSTABLE_COLOR), num_dashes=30)
        # 2. 尺
        bar = DD.BoundBar("例 11.2", lo=0, vmax=5, step=1, width=4.6, font_size=24, center=3.6 * RIGHT + 1.6 * UP)
        # 3. 表 11.1
        t = DD.HatTable(V["hat"]["cells"], cw=0.44, ch=0.32, font_size=18)
        t.move_to(3.4 * RIGHT + 0.95 * DOWN)
        box = t.box(2, 7)
        assert_in_frame(d, bar, t)
        self.add(d, L, arrows, marks, bar)
        self.say("一條單行道，兩邊各關住一個環")
        self.play(ShowCreation(A), ShowCreation(O), bar.lo_tr.animate.set_value(2), run_time=2.5)
        self.wait(1)
        self.say("局部算得清：", r"$\hat H(2,7)=5$")
        self.play(FadeIn(t), run_time=1)
        self.play(ShowCreation(box), run_time=1)
        self.wait(1.5)
        bar.clear_updaters()
        self.wait(0.5)
