"""
範例 114：持續同調的條碼——帶雜訊的圓（60 點）的 Vietoris–Rips 條碼（H0 最長的 20 條與全部 H1），
以及 8 字形的條碼（H1 有兩條長的）。
輸出 ex114_Circle.png 與 ex114_Eight.png（960×540）。兩張的計算各不到 1 秒。
完整的 12 張在 manim\\projects\\art\\persart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex114_pers_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.pers_art import *                               # noqa: E402,F401,F403
from combkit import pers_forms as PF                              # noqa: E402


class _Code(PersPlate):
    KEY = "ex114"
    P_fn = None

    def art(self):
        P = type(self).P_fn()
        bars = PF.persistence(P, 2.0, 2)
        self.add(cloud_mob(P, at(-3.5), 1.6, self.P["ink"], 0.04))
        self.add(barcode_mob(bars, 0.0, 6.0, at(0, -2.7)[1], at(0, 3.0)[1], 2.0, [self.C(2), self.C(1)], maxbars={0: 20}))


class Circle(_Code):
    plate, pal, title = 1, "GRAPHITE", "A Noisy Circle"
    sub_tex = r"H_0,\ H_1"
    P_fn = staticmethod(lambda: PF.circle(60, 0.08, 1))


class Eight(_Code):
    plate, pal, title = 2, "NIGHTFALL", "A Figure Eight"
    sub_tex = r"H_0,\ H_1"
    P_fn = staticmethod(lambda: PF.figure8(90, 0.05, 2))


if __name__ == "__main__":
    for cls in (Circle, Eight):
        out = f"ex114_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
