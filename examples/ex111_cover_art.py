"""
範例 111：覆疊空間的花窗——8 字形的 13 個有基點的 3 葉連通覆疊（Schreier 圖，紅 a、藍 b），
以及 PSL(2, ℤ) 在 P¹(F₁₃) 上的 Schreier 圖（T = z + 1 是圓、S = −1/z 是測地線、∞ 在中心）。
輸出 ex111_Covers.png 與 ex111_PSL.png（960×540）。兩張的計算各不到 1 秒。
完整的 12 張在 manim\\projects\\art\\coverart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex111_cover_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.cover_art import *                              # noqa: E402,F401,F403
from combkit import cover_forms as CF                             # noqa: E402


class Covers(CoverPlate):
    plate, pal, title = 1, "FRESCO", "Thirteen Three-Sheeted Covers"
    sub_tex = r"\text{index-3 subgroups of }F_2"
    KEY = "ex111"

    def art(self):
        cs = CF.covers(3)
        assert len(cs) == 13 == CF.hall(3)
        for k, (a, b) in enumerate(cs):
            r, q = divmod(k, 5)
            self.add(schreier_mob(self, (a, b), [self.C(1), self.C(2)], ((q - 2) * 2.4, at(0, 2.2 - r * 2.3)[1]), 0.6, 3.0))


class PSL(CoverPlate):
    plate, pal, title = 2, "CRYPT", "PSL(2, Z) mod 13"
    sub_tex = r"T(z)=z+1,\ S(z)=-1/z\ \text{on }\mathbb P^1(\mathbb F_{13})"
    KEY = "ex111"

    def art(self):
        p = 13
        T, S = CF.psl_schreier(p)
        fr = Frame(at(0), 6.2, 6.2, (-1.0, 1.0, -1.0, 1.0))
        bg, ink = self.P["bg"][0], self.P["ink"]

        def draw(img, dr, to_px, ss):
            pts = {z: complex(math.cos(math.pi / 2 - 2 * math.pi * z / p), math.sin(math.pi / 2 - 2 * math.pi * z / p)) for z in range(p)}
            pts[p] = 0j
            t = np.linspace(0, 2 * math.pi, 800)
            X, Y = to_px(np.cos(t), np.sin(t))
            dr.line(list(zip(X, Y)), fill=tuple(int(v) for v in hexrgb(lerp_hex(bg, ink, 0.4))), width=ss * 4)
            for z in range(p + 1):
                w = S[z]
                G = np.array([pts[z], pts[w]]) if p in (z, w) else disk_geodesic(pts[z], pts[w], 64)
                X, Y = to_px(G.real, G.imag)
                dr.line(list(zip(X, Y)), fill=tuple(int(v) for v in hexrgb(self.C(1))), width=ss * 5)
        self.pil(fr, "psl", draw)


if __name__ == "__main__":
    for cls in (Covers, PSL):
        out = f"ex111_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
