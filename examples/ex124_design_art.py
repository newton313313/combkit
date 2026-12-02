"""
範例 124：有限幾何與組合設計——q = 7 的循環射影平面 PG(2, 7)（57 × 57 的循環關聯矩陣，由 Singer 差集平移），
以及 GF(5) 的 4 個互相正交拉丁方疊成的拼布。
輸出 ex124_Plane.png 與 ex124_Quilt.png（960×540）。兩張各約 1–2 秒。
完整的 12 張在 manim\\projects\\art\\designart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex124_design_art.py
"""
import itertools
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.design_art import *                             # noqa: E402,F401,F403
from combkit import design_forms as DF                            # noqa: E402


class Plane(DesignPlate):
    plate, pal, title = 1, "BLUEPRINT", "PG(2, 7)"
    sub_tex = r"\text{every line is a shift of a Singer difference set}"
    KEY = "ex124"

    def art(self):
        q, v = 7, 57
        D = DF.singer(q)
        assert DF.is_difference_set(D, v)
        bg, ink = self.P["bg"][0], self.P["ink"]
        cols = [self.C(k) for k in (1, 3, 2, 5, 4, 6)] + [ink, lerp_hex(self.C(1), ink, 0.5)]
        C = np.zeros((v, v, 3)) + hexrgb(lerp_hex(bg, ink, 0.05))
        for t in range(v):
            for j, d in enumerate(D):
                C[t, (d + t) % v] = hexrgb(cols[j])
        self.cells(Frame(at(0, -0.1), 6.2, 6.2, (0, v, 0, v)), "pg7", C, gap=0.1)


class Quilt(DesignPlate):
    plate, pal, title = 2, "NAVY", "Four Orthogonal Latin Squares"
    sub_tex = r"L_a(x,y)=ax+y\ \text{over }\mathbb F_5"
    KEY = "ex124"

    def art(self):
        L = DF.mols(5)
        assert all(DF.orthogonal(a, b) for a, b in itertools.combinations(L, 2))
        pal = [self.C(i) for i in (1, 2, 3, 4, 5)]
        s = 1.2
        for x in range(5):
            for y in range(5):
                cx, cy = (y - 2) * s, at(0, (2 - x) * s - 0.1)[1]
                for a in range(4):
                    a0, a1 = math.pi / 2 - math.pi / 2 * a, math.pi / 2 - math.pi / 2 * (a + 1)
                    tri = [(cx, cy)] + [(cx + s * 0.47 * math.cos(t) / max(abs(math.cos(t)), abs(math.sin(t))),
                                         cy + s * 0.47 * math.sin(t) / max(abs(math.cos(t)), abs(math.sin(t)))) for t in np.linspace(a0, a1, 6)]
                    self.add(Polygon(*[[px, py, 0] for px, py in tri]).set_fill(pal[int(L[a][x, y])], 1).set_stroke(self.P["bg"][0], 0.6))


if __name__ == "__main__":
    for cls in (Plane, Quilt):
        out = f"ex124_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
