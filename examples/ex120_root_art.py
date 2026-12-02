"""
範例 120：根系與 Weyl 群——E₈ 的 240 個根投影到 Coxeter 平面（8 圈各 30 個，連內積為 1 的根），
以及仿射 Weyl 群 Ã₂ 的 alcove（顏色是所在的有限腔室，深淺是長度的奇偶）。
輸出 ex120_E8.png 與 ex120_Alcove.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\rootart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex120_root_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.root_art import *                               # noqa: E402,F401,F403
from combkit import root_forms as RF                              # noqa: E402


class E8(RootPlate):
    plate, pal, title = 1, "SAPPHIRE", "E8 in the Coxeter Plane"
    sub_tex = r"240\ \text{roots},\ h=30"
    KEY = "ex120"

    def art(self):
        t = ("E", 8)
        c, h, u, v = RF.coxeter_plane(t)
        R = RF.roots(t)
        assert len(R) == 240 and h == 30
        P = np.c_[R @ u, R @ v]
        rad = np.round(np.hypot(P[:, 0], P[:, 1]), 6)
        ri = np.searchsorted(np.unique(rad), rad)
        cols = [self.C(k) for k in (6, 5, 2, 4, 3, 1, 0, 2)]
        I, J = np.nonzero(np.triu(np.abs(R @ R.T - 1) < 1e-9))
        bg = self.P["bg"][0]
        M = rad.max() * 1.04
        fr = Frame(at(0, -0.1), 6.2, 6.2, (-M, M, -M, M))
        self.segs(fr, "e8", [(P[i], P[j]) for i, j in zip(I, J)], [lerp_hex(bg, cols[ri[i]], 0.4) for i in I], 1.0,
                  P, [cols[k] for k in ri], 7.0)


class Alcove(RootPlate):
    plate, pal, title = 2, "ONYX", "Alcoves of the Affine A2"
    sub_tex = r"\text{colour = finite chamber, shade = parity of the length}"
    KEY = "ex120"

    def art(self):
        t = ("A", 2)
        B = RF.plane2(t)
        cyc = [self.C(k) for k in (1, 3, 2, 5, 4, 6)]
        bg = self.P["bg"][0]
        fr = Frame(at(0, -0.1), 6.2, 6.2, (-4, 4, -4, 4))

        def build(X, Y):
            A = X[..., None] * B[0] + Y[..., None] * B[1]
            L = RF.alcove_length(t, A)
            ch = np.floor(np.mod(np.arctan2(Y, X) - np.pi / 6, 2 * np.pi) / (np.pi / 3)).astype(int) % 6
            base = ramp_rgb(ch / 6, cyc + [cyc[0]])
            return np.where((L % 2 == 1)[..., None], base * 0.55 + np.array(hexrgb(bg)) * 0.45, base)
        self.raster(fr, "alcove", build)


if __name__ == "__main__":
    for cls in (E8, Alcove):
        out = f"ex120_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
