"""
範例 108：辮與結——8_18 的閉合辮子（KnotInfo 的辮子字詞）畫成環形、弧依 Fox 3 著色上色（3³ = 27 種著色），
以及 Lissajous 結 (3, 2, 7)（= 5_2）畫成管子。
輸出 ex108_Fox.png 與 ex108_Lissajous.png（960×540）。兩張的計算各約 10 秒。
完整的 12 張在 manim\\projects\\art\\braidart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex108_braid_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.braid_art import *                              # noqa: E402,F401,F403
from combkit import braid_forms as BF                             # noqa: E402


class Fox(BraidPlate):
    plate, pal, title = 1, "LOOM", "Fox 3-Colouring of 8_18"
    sub_tex = r"2\,c(\text{over})\equiv c(\text{in})+c(\text{out})\pmod 3"
    KEY = "ex108"

    def art(self):
        w = BF.knot("8_18")["braid"]
        pd, comps = BF.braid_pd(w)
        k, col = BF.fox(pd, 3)
        assert k == 3                                                # 3³ = 27 種著色（含 3 種常數的）
        lay = BF.braid_layout(w, h=0.06)
        n = BF.strands(w)
        cols = [self.C(1), self.C(3), self.C(2)]
        bg = self.P["bg"][0]

        def build(ras):
            for P, e, ci, _ in lay["pieces"]:
                Q = BF.annulus(P, lay["T"], 2.8, (2.8 - 0.9) / (n - 1), at(0))
                ribbon(ras, Q, hexrgb(cols[col[e]]), 9.0, 6.0, hexrgb(bg))
        self.ras_panel("fox", (-3.3, -2.9, 3.3, 3.6), build)


class Lissajous(BraidPlate):
    plate, pal, title = 2, "TWILL", "Lissajous Knot (3, 2, 7)"
    sub_tex = r"\bigl(\cos(3t+0.7),\ \cos(2t+0.2),\ \cos 7t\bigr)=5_2"
    KEY = "ex108"

    def art(self):
        C = BF.lissajous(3, 2, 7, 0.7, 0.2, 0.0, 4000)
        cp = BF.curve_pd([C])
        assert BF.lissajous_name(BF.pd_jones_2(cp["pd"], cp["comps"]), BF.pd_alexander(cp["pd"], cp["comps"])) == "5_2"
        bg = self.P["bg"][0]
        self.ras_panel("lis", (-3.6, -2.9, 3.6, 3.6),
                       lambda ras: tube(ras, C, BF.view(0.45, 0.62), 2.05, at(0), hexrgb(self.C(1)), 16.0, 6.0, hexrgb(bg)))


if __name__ == "__main__":
    for cls in (Fox, Lissajous):
        out = f"ex108_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
