"""
範例 127：多面體的影子——120 胞體投影到 H₄ 的 Coxeter 平面（600 個頂點、1200 條邊，30 重對稱），
以及 Wythoff 萬花筒的 [5,3] 一組：點放在鏡面三角形的 7 個位置，反射出 7 個均勻多面體。
輸出 ex127_Cell120.png 與 ex127_Wythoff.png（960×540）。兩張各約 3–6 秒。
完整的 12 張在 manim\\projects\\art\\polyart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex127_poly_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.poly_art import *                               # noqa: E402,F401,F403
from combkit import poly_forms as PF                              # noqa: E402


class Cell120(PolyPlate):
    plate, pal, title = 1, "SEPIA", "The 120-Cell"
    sub_tex = r"H_4\ \text{Coxeter plane},\ h=30"
    KEY = "ex127"

    def art(self):
        P2, E, ring, h = PF.petrie("120")
        assert h == 30 and len(P2) == 600 and len(E) == 1200
        cols = [self.C(k) for k in (5, 3, 1, 4, 6, 0)]
        nr = int(ring.max())
        R = np.hypot(P2[:, 0], P2[:, 1]).max() * 1.02
        fr = Frame(at(0, 0), 6.2, 6.2, (-R, R, -R, R))
        segs = [(P2[i], P2[j], ramp_hex(cols, (ring[i] + ring[j]) / (2 * nr)), 1.6, -(ring[i] + ring[j])) for i, j in E]
        self.wires(fr, "c120", segs)


class Wythoff(PolyPlate):
    plate, pal, title = 2, "GOUACHE", "Wythoff's Kaleidoscope"
    sub_tex = r"[5,3]:\ \text{seven positions of the point}"
    KEY = "ex127"

    def art(self):
        fc = {3: self.C(1), 4: self.C(2), 5: self.C(3), 6: self.C(4), 10: self.C(6)}
        fr = Frame(at(0, 0), 13.2, 6.3, (-6.6, 6.6, -3.15, 3.15))
        R = rot3(24, -58, 10)
        items = []
        for k, rings in enumerate(PF.RINGS):
            S = PF.solid(PF.wythoff("I", rings))
            items.append((S, R, np.array([-5.4 + 1.8 * k, 0.0]), 0.75, lambda fi, S=S: fc[len(S["F"][fi])]))
        self.solids(fr, "kal", items)


if __name__ == "__main__":
    for cls in (Cell120, Wythoff):
        out = f"ex127_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
