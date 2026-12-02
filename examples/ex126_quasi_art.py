"""
範例 126：準晶與非週期鋪磚——de Bruijn 五重網格的 Penrose 菱形鋪磚（粗菱形依方向上色），
以及五道平面波的干涉圖 Σ cos(k e_j·x)。
輸出 ex126_Penrose.png 與 ex126_Waves.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\quasiart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex126_quasi_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.quasi_art import *                              # noqa: E402,F401,F403
from combkit import quasi_forms as QF                             # noqa: E402


class Penrose(QuasiPlate):
    plate, pal, title = 1, "GILT", "The Penrose Rhombus Tiling"
    sub_tex = r"\text{de Bruijn's pentagrid}"
    KEY = "ex126"

    def art(self):
        tiles = QF.penrose(16.0)
        kinds = [QF.tile_kind(5, rs) for P, rs, Ks in tiles]
        assert abs(kinds.count(1) / kinds.count(2) - QF.PHI) < 0.05
        bg, ink = self.P["bg"][0], self.P["ink"]
        thick = [self.C(k) for k in (1, 2, 3, 6, 5)]
        pairs = sorted({rs for P, rs, Ks in tiles if QF.tile_kind(5, rs) == 1})
        fr = Frame(at(0, -0.1), 12.2, 6.2, (-14.0, 14.0, -7.1, 7.1))
        polys, cols = [], []
        for P, rs, Ks in tiles:
            c = P.mean(0)
            if abs(c[0]) < 15 and abs(c[1]) < 8:
                polys.append(P)
                cols.append(thick[pairs.index(rs)] if QF.tile_kind(5, rs) == 1 else lerp_hex(bg, ink, 0.78))
        self.polys(fr, "p3", polys, cols, outline=bg, width=1)


class Waves(QuasiPlate):
    plate, pal, title = 2, "PEACOCK", "Five Plane Waves"
    sub_tex = r"\sum_j\cos(k\,e_j\cdot x)"
    KEY = "ex126"

    def art(self):
        cols = [self.C(k) for k in (5, 3, 2, 1, 4, 6)]
        fr = Frame(at(0, -0.1), 12.2, 6.2, (-9.8, 9.8, -4.98, 4.98))
        self.raster(fr, "waves", lambda X, Y: band_rgb_cyclic(QF.waves(X, Y, 5, 2 * np.pi), cols, 10, -5, 5))


if __name__ == "__main__":
    for cls in (Penrose, Waves):
        out = f"ex126_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
