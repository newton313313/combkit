"""
範例 200：鑽石裡的 NV 鏈——交互作用什麼時候讓靈敏度超過獨立探針？（Saiphet & Braun, PRA 111, 022604 (2025)；atom_zen Z01–Z08）

`combkit.nv_core`（自旋 1 NV 鏈：旋轉座標＋全對全偶極、精確演化、MPS／MPDO 截斷、opEE、QFI）。先算、assert，再畫：
    J_0/2π = μ0 (g μ_B)²/(4π h) = 51.92 MHz·nm³（論文 52）；鏈方向 (1,1,0)、主軸 [111] → q = 1；C(1.5 nm)/2π = 15.41 MHz；
    GHZ 的 QFI = N²、乘積態 = N；N = 2 的 QFI(t) 曲線（論文圖校準參數，見 nv_core docstring）：r = 2.5 nm 超過 2、r = 1.5 nm 只有 1.28。
`combkit.draw.nv_draw`：nv_chain、tn_chain（MPS／MPO／MPDO 張量圖）、plot_frame、curve、R_COLORS。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex200_nv_chain.py NvChainExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import nv_core as NC
from combkit.draw import nv_draw as ND
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    assert f"{NC.j0_mhz_nm3():.2f}" == "51.92" and abs(NC.q_factor() - 1) < 1e-12
    assert f"{NC.c_dip(1.5):.2f}" == "15.41"
    for N in (2, 3):
        g, p = NC.ghz_qfi(N)
        assert abs(g - N * N) < 1e-9 and abs(p - N) < 1e-9
    d = NC.load_data()
    peaks = dict(zip(d["r_list"], d["qfi2_1"].max(axis=1)))
    assert peaks[2.5] > 2.5 and f"{peaks[1.5]:.2f}" == "1.28"
    return d


class NvChainExample(ChuScene):
    def construct(self):
        d = check()
        self.show_header("NV 鏈：交互作用與量子 Fisher 資訊")
        chain = ND.nv_chain(5, 0.75).move_to(LEFT * 4.2 + UP * 1.6)
        mpdo = ND.tn_chain(5, "mpdo", spacing=0.7, radius=0.17, leg=0.4).move_to(LEFT * 4.2 + DOWN * 0.8)
        fr = ND.plot_frame((0, 0.2, 0.05), (0, 3.5, 1), width=4.8, height=3.6, x_label="$t\\ (\\mu s)$", y_label="QFI")
        fr.move_to(RIGHT * 1.0 + UP * 0.2)
        ax = fr[0]
        ref = DashedLine(ax.c2p(0, 2), ax.c2p(0.2, 2), dash_length=0.08, color=GREY_B)
        curves = VGroup(*[ND.curve(ax, d["t"], d["qfi2_1"][k], ND.R_COLORS[r]) for k, r in enumerate(d["r_list"])])
        lg = ND.legend([(ND.R_COLORS[r], f"r = {r} nm", None) for r in d["r_list"]], font_size=18)
        lg.to_edge(RIGHT, buff=0.7).shift(UP * 0.6)
        assert_in_frame(chain, mpdo, fr, lg)
        self.play(FadeIn(chain), FadeIn(mpdo))
        self.say("$C_{\\rm dip}=J_0q/r^3$", "，", f"r = 1.5 nm 時 {NC.c_dip(1.5):.2f} MHz", wait=1.5)
        self.play(FadeIn(fr), ShowCreation(ref))
        self.play(*[ShowCreation(c) for c in curves], FadeIn(lg), run_time=3)
        self.say("N = 2：r = 2.5 nm 超過獨立探針的 2，r = 1.5 nm 反而變小", wait=2)
