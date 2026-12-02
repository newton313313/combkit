"""
範例 118：有限域上的橢圓曲線——y² = x³ + x + 1 在 𝔽₁₀₀₉ 上的 1033 個點（顏色 = P = kG 的 k），
以及 p = 83 的超奇異 2-同源圖（8 個頂點，每點度數 3）。
輸出 ex118_Points.png 與 ex118_Isogeny.png（960×540）。兩張各約 2–5 秒。
完整的 12 張在 manim\\projects\\art\\ellipart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex118_ell_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.ell_art import *                                # noqa: E402,F401,F403
from combkit import ell_forms as EF                               # noqa: E402


class Points(EllPlate):
    plate, pal, title = 1, "GARNET", "A Thousand Points"
    sub_tex = r"y^2=x^3+x+1\ \text{over }\mathbb F_{1009},\ \#E=1034"
    KEY = "ex118"

    def art(self):
        a, b, p = EF.HERO
        W = np.array(EF.cyclic_walk(a, b, p), float)
        assert len(W) + 1 == EF.count(a, b, p) == 1034
        cyc = [self.C(k) for k in (1, 2, 4, 3, 6, 5, 1)]
        cols = [ramp_hex(cyc, (k + 1) / (len(W) + 1)) for k in range(len(W))]
        fr = Frame(at(0, -0.15), 5.8, 5.8, (-4, p + 3, -4, p + 3))
        self.dots(fr, "pts", W, cols, r=9.5)


class Isogeny(EllPlate):
    plate, pal, title = 2, "SAFFRON", "Supersingular 2-Isogenies"
    sub_tex = r"p=83:\ 8\ \text{supersingular }j,\ \Phi_2(j,j')=0"
    KEY = "ex118"

    def art(self):
        js, A = EF.supersingular_graph(83)
        assert len(js) == EF.supersingular_count(83) and (A.sum(1) == 3).all()
        fr = Frame(at(0), 6.0, 6.0, (-1.15, 1.15, -1.15, 1.15))
        pos = fr.to(spring_layout(A, seed=1))
        M = np.maximum(A, A.T)
        for i in range(len(js)):
            for j in range(i + 1, len(js)):
                for e in range(M[i, j]):
                    bend = 0.0 if M[i, j] == 1 else (e - (M[i, j] - 1) / 2) * 0.35
                    self.add(polyline(bezier(pos[i], pos[j], bend), self.P["ink"], 2.0, opacity=0.6))
            if A[i, i]:                                            # 自環（例如 j = 1728 → 1728）
                u = pos[i] - pos.mean(0)
                u = u / (np.linalg.norm(u) + 1e-9)
                for e in range(A[i, i]):
                    c = pos[i] + u * (0.2 + 0.1 * e)
                    self.add(Circle(radius=0.18 + 0.1 * e).move_to([c[0], c[1], 0]).set_stroke(self.P["ink"], 2.0, 0.6))
        for i, j in enumerate(js):
            self.add(Dot([pos[i][0], pos[i][1], 0], radius=0.12).set_fill(self.C(1) if j[1] == 0 else self.C(2), 1))


if __name__ == "__main__":
    for cls in (Points, Isogeny):
        out = f"ex118_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
