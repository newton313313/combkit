"""
範例 112：Butcher 樹林——5 個頂點的 9 棵有根樹與它們的 γ(t)，以及 RK4 的階星 {z : |R(z) e^{−z}| > 1}。
輸出 ex112_Trees.png 與 ex112_Star.png（960×540）。兩張的計算各不到 1 秒。
完整的 12 張在 manim\\projects\\art\\treeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex112_tree_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.tree_art import *                               # noqa: E402,F401,F403
from combkit import tree_forms as TF                              # noqa: E402


class Trees(TreePlate):
    plate, pal, title = 1, "BIRCH", "Rooted Trees with Five Vertices"
    sub_tex = r"\gamma(t)"
    KEY = "ex112"

    def art(self):
        ts = TF.trees(5)
        assert len(ts) == 9
        for k, t in enumerate(ts):
            x = (k - 4) * 1.4
            self.add(tree_mob(t, (x, at(0, -0.5)[1]), 0.35, self.C(1 + k % 6), 3.0, 0.06))
            self.add(Tex(str(TF.gamma(t)), font_size=30).set_fill(self.P["ink"], 1).move_to([x, at(0, -1.0)[1], 0]))


class Star(TreePlate):
    plate, pal, title = 2, "LICHEN", "Order Star of RK4"
    sub_tex = r"|R(z)e^{-z}|>1"
    KEY = "ex112"

    def art(self):
        num, den = TF.stability(*TF.METHODS["RK4"])
        fr = Frame(at(0), 9.0, 6.2, (-7.0, 7.0, -4.8, 4.8))
        bg = self.P["bg"][0]

        def build(X, Y):
            Z = X + 1j * Y
            with np.errstate(over="ignore", invalid="ignore"):
                v = np.abs(TF.r_eval(num, den, Z) * np.exp(-Z))
            out = np.empty(X.shape + (3,))
            out[:] = hexrgb(bg)
            out[v > 1] = hexrgb(self.C(1))
            return out
        self.raster(fr, "star", build)


if __name__ == "__main__":
    for cls in (Trees, Star):
        out = f"ex112_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
