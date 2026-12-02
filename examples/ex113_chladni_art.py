"""
範例 113：對稱的節線——方板的 Chladni 圖形 φ_73 + φ_37（節線畫成沙），以及正六邊形板的一個 D₆ 模態（三角格的 Laplacian）。
輸出 ex113_Square.png 與 ex113_Hexagon.png（960×540）。兩張的計算各約 2 秒。
完整的 12 張在 manim\\projects\\art\\chladniart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex113_chladni_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.chladni_art import *                            # noqa: E402,F401,F403
from combkit import chladni_forms as CF                           # noqa: E402


class Square(ChladniPlate):
    plate, pal, title = 1, "VIOLIN", "Chladni Figure (7, 3)+"
    sub_tex = r"\varphi_{73}+\varphi_{37}"
    KEY = "ex113"

    def art(self):
        fr = Frame(at(0), 6.2, 6.2, (-1.0, 1.0, -1.0, 1.0))
        bg = self.P["bg"][0]
        self.raster(fr, "sq", lambda X, Y: sand_rgb(CF.chladni(7, 3, 1, X, Y), lerp_hex(bg, self.C(1), 0.55), self.C(0), 0.07, bg))


class Hexagon(ChladniPlate):
    plate, pal, title = 2, "MAPLE", "A Hexagonal Plate Mode"
    sub_tex = r"D_6"
    KEY = "ex113"

    def art(self):
        L = 24
        pts, xy, nbr = CF.tri_lattice_domain("hex", L)
        w, V = CF.lattice_modes("hex", L, 20)
        act = CF.group_action("hex", L)
        lam, ids, rep = CF.lattice_classified("hex", L, 20)[6]
        v = CF.symmetric_member(V[:, ids], act, "hex")
        fr = Frame(at(0), 6.2, 6.2, (-L, L, -L, L))
        bg = self.P["bg"][0]

        def build(X, Y):
            a, b = X - Y / math.sqrt(3), 2 * Y / math.sqrt(3)
            inside = np.maximum(np.maximum(np.abs(a), np.abs(b)), np.abs(a + b)) < L
            return sand_rgb(lattice_field(xy, v, X, Y, inside), lerp_hex(bg, self.C(2), 0.5), self.C(0), 0.07, bg)
        self.raster(fr, "hex", build)


if __name__ == "__main__":
    for cls in (Square, Hexagon):
        out = f"ex113_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
