"""
範例 106：Chern–Simons 刺蝟——n = 2 的刺蝟 g = cos f + sin f x̂·e（f = 2π(1 − 3r² + 2r³)）在 z = 0 平面上的刺
（橘色向外、青色向內；映射度 −2），以及 n = 1 的刺蝟接上 Hopf 映射後，S² 赤道上 16 個點的原像：
16 個互相環繞的圓織成一個環面（管子用 z-buffer 畫，前面的會在後面的上切出缺口）。
輸出 ex106_Spines.png 與 ex106_Torus.png（960×540）。管子的點陣約 10 秒。
完整的 12 張在 manim\\projects\\art\\hedgeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex106_hedge_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.hedge_art import *                              # noqa: E402,F401,F403
from combkit import hedge_forms as HF                             # noqa: E402
from combkit import cs_core as CS                                 # noqa: E402


class Spines(HedgePlate):
    plate, pal, title = 1, "QUILL", "A Hedgehog of Degree -2"
    sub_tex = r"g=\cos f+\sin f\,\hat x\cdot e"
    KEY = "ex106"

    def art(self):
        assert round(CS.hedgehog_degree(2)) == -2
        rad = 2.9
        fr = Frame(at(0), 2 * rad, 2 * rad, (-1.0, 1.0, -1.0, 1.0))
        J = 11
        for j in range(J):
            rr = (j + 0.5) / J
            m = max(6, int(round(2 * math.pi * rr * J * 1.15)))
            for q in range(m):
                a = 2 * math.pi * q / m
                p = np.array([rr * math.cos(a), rr * math.sin(a), 0.0])
                v = HF.spines(p, 2)[:2]
                tail = p[:2] - 0.45 / J * v
                P0, P1 = fr.to(tail), fr.to(tail + 0.9 / J * v)
                self.add(arrow(P0, P1 - P0, self.C(1) if v @ p[:2] > 0 else self.C(3), 2.2, 0.07))
        self.add(ring_mob(fr.c, rad, self.P["ink"], 1.2, 0.5))


class Torus(HedgePlate):
    plate, pal, title = 2, "AURORA", "Hopf Torus"
    sub_tex = r"x\mapsto g(x)\,e_3\,g(x)^{-1},\quad n=1"
    KEY = "ex106"

    def art(self):
        c = at(0)
        box = (-BOX_W / 2, c[1] - BOX_H / 2, BOX_W / 2, c[1] + BOX_H / 2)
        bg = self.P["bg"][0]
        path = self.cache(f"torus_{self.KEY}")
        ras = Raster(box, bg, ss=2)
        if not path.exists():
            for j in range(16):
                ph = 2 * math.pi * j / 16
                p = np.array([math.cos(ph), math.sin(ph), 0.0])
                C, = HF.fiber_curves(p, 1, 1600)
                assert np.allclose(HF.hopf(C, [(1, (0, 0, 0), 1.0)]), p, atol=1e-9)
                col = lerp_hex(self.C(5), self.C(2), abs(math.sin(ph / 2)))
                tube_splat(ras, C, view(0.55, 0.62), 4.2, c, hexrgb(col), 6.0, 3.0, hexrgb(bg))
            ras.save(path)
        self.add(ras.mob(self, path))


if __name__ == "__main__":
    for cls in (Spines, Torus):
        out = f"ex106_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
