"""
範例 86：光纖環的兩個倍率（Lynch《Dynamical Systems with Applications using Python》第 16 章；lynch_ds 的 L1601–L1606）

`combkit.ds_apps`（第 16 章的數學：SFR 共振腔 E ↦ A + B E exp(i(|E|² − φ))）。先算、assert，再畫：
    例 16.1(ii)（A = 2.2、B = 0.15）三個不動點：一維求根（|A|² = I(1 + B² − 2B cos I)）與二維 fsolve 相同；
    每個不動點的兩個倍率乘積都是 B²（映射不是全純的，線性化 ξ′ = aξ + b ξ̄，|a|² − |b|² = B²）；
    D = (1 − μ1)(1 − μ2)：雙穩區 4.389–4.914、不穩定區 5.436–12.007（表 16.1）；
    往上掃、往下掃（第二迭代法）在雙穩區停在不同的支上。
`combkit.draw.ds_draw`：FiberRing（光纖環）、MultiplierDisk(inner=B).track（一對倍率）、branch_curves（S 形穩態曲線）、ScatterImage。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex86_lynch_optical.py LynchOpticalExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_apps as D16
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    F1 = D16.fixed_points(2.2, 0.15)
    F2 = D16.fixed_points_2d(2.2, 0.15)
    assert len(F1) == len(F2) == 3 and all(abs(p - q) < 1e-9 for p, q in zip(F1, F2))
    for z in F1:
        m1, m2 = D16.mults(z, 0.15)
        assert abs(m1 * m2 - 0.0225) < 1e-12
        assert abs((1 - m1) * (1 - m2) - D16.slope_D(abs(z) ** 2, 0.15)) < 1e-10
    R = D16.regions(0.15)
    assert [round(v, 3) for v in R["bis"][0][2:]] == [4.389, 4.914] and [round(v, 3) for v in R["uns"][0][2:]] == [5.436, 12.007]
    r = D16.ramp(0.15, 8.0, 4000)
    up = r["I_up"][(r["P_up"] > 4.5) & (r["P_up"] < 4.85)]
    dn = r["I_dn"][(r["P_dn"] > 4.5) & (r["P_dn"] < 4.85)]
    assert up.max() < 4.4 < 5.8 < dn.min()
    return D16.card16("mult"), D16.card16("ramp"), r


class LynchOpticalExample(ChuScene):
    def construct(self):
        M, Rm, r = check()
        self.show_header("範例 86  光纖環的兩個倍率（Lynch 第 16 章）")
        tr, tm = ValueTracker(0), ValueTracker(0)
        ring = DD.FiberRing(center=4.9 * LEFT + 1.35 * UP, radius=0.8, tracker=tr, turns=4.0, bus=0.9, font_size=18)
        disk = DD.MultiplierDisk(inner=M["B"], lim=3, width=2.6, step=(1, 1), font_size=12)
        disk.move_to(4.9 * LEFT + 1.45 * DOWN)
        pair = disk.track(M["mu"], tm)
        b = DD.DataBox((0, 8), (0, 12), width=6.0, height=4.6, xticks=(0, 2, 4, 6, 8), yticks=(0, 4, 8, 12), labels=(r"\lvert A\rvert^2", r"\lvert E\rvert^2"))
        b.move_to(1.8 * RIGHT + 0.2 * UP)
        br = DD.branch_curves(b, Rm["branch"], Rm["stable"], color=GREY_A, unstable_color=GREY_B, width=1.5)
        s_up = DD.ScatterImage(b, r["P_up"], r["I_up"], color=DD.UP_COLOR, px=2.5, dilate=2, floor=0.9, tracker=tm)
        s_dn = DD.ScatterImage(b, r["P_dn"], r["I_dn"], color=DD.DOWN_COLOR, px=2.5, dilate=2, floor=0.9)
        s_dn.set_opacity(0)
        assert_in_frame(Group(ring, disk, b))
        self.add(ring, disk, pair, b, br, s_up, s_dn)
        self.say("兩個倍率，乘積永遠是", r"$B^2$")
        self.play(tr.animate.set_value(1), tm.animate.set_value(1), run_time=6, rate_func=linear)
        self.play(s_dn.animate.set_opacity(1), run_time=1.5)
        self.say("往上在 4.914 跳上去，往下到 4.389 才掉下來")
        self.wait(2)
        for m in (ring, pair, s_up):
            for q in m.get_family():
                q.clear_updaters()
