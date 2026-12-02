"""
範例 107：沙堆的恆等元——128 × 128 方格的沙堆群恆等元 e = (6 − (6)°)°（高度 0–3 四色），
以及無限方格中心放 2^14 = 16384 粒沙、倒到穩定後的圖案（沒有沙也沒倒過的格子是底色）。
輸出 ex107_Identity.png 與 ex107_Pile.png（960×540）。兩張的計算各約 1 秒。
完整的 12 張在 manim\\projects\\art\\sandart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex107_sand_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.sand_art import *                               # noqa: E402,F401,F403
from combkit import sand_forms as SF                              # noqa: E402


class Identity(SandPlate):
    plate, pal, title = 1, "DUNE", "The Identity of the 128 x 128 Sandpile"
    sub_tex = r"e=\bigl(6-(6)^\circ\bigr)^\circ"
    KEY = "ex107"

    def art(self):
        e = SF.identity(128)
        assert SF.burn(e)[0] and np.array_equal(SF.add(e, e), e)       # 遞迴、e + e = e
        fr = Frame(at(0), 6.2, 6.2, (0.0, 128.0, 0.0, 128.0))
        self.grid(fr, "id", e, [self.C(3), self.C(6), self.C(2), self.C(0)])


class Pile(SandPlate):
    plate, pal, title = 2, "CORAL", "16384 Grains at the Origin"
    sub_tex = r"N=2^{14}\ \text{on}\ \mathbb Z^2"
    KEY = "ex107"

    def art(self):
        s, u = SF.center_pile(2 ** 14)
        assert s.sum() == 2 ** 14 and SF._edge_clear(u)                 # 守恆、沒碰到陣列的邊（= 無限格子）
        I, J = np.nonzero(u)
        i0, i1, j0, j1 = I.min() - 1, I.max() + 2, J.min() - 1, J.max() + 2
        Z = s[i0:i1, j0:j1].copy()
        Z[(Z == 0) & (u[i0:i1, j0:j1] == 0)] = -1                      # −1 → cols 的最後一個（底色）
        nr, nc = Z.shape
        fr = Frame(at(0), 6.2 * nc / max(nr, nc), 6.2 * nr / max(nr, nc), (0.0, float(nc), 0.0, float(nr)))
        self.grid(fr, "pile", Z, [self.C(4), self.C(6), self.C(2), self.C(0), self.P["bg"][0]])


if __name__ == "__main__":
    for cls in (Identity, Pile):
        out = f"ex107_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
