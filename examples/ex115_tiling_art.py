"""
範例 115：北極圈——order 60 的 Aztec 鑽石的均勻隨機骨牌鋪磚（domino shuffling，四個方向四種顏色），
以及 16 × 16 × 16 盒子裡的均勻隨機平面分割（coupling from the past）畫成立方體堆疊。
輸出 ex115_Aztec.png 與 ex115_Cubes.png（960×540）。兩張的計算各約 1–3 秒。
完整的 12 張在 manim\\projects\\art\\tilingart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex115_tiling_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.tiling_art import *                             # noqa: E402,F401,F403
from combkit import tiling_forms as TF                            # noqa: E402


class Aztec(TilingPlate):
    plate, pal, title = 1, "AZULEJO", "Aztec Diamond of Order 60"
    sub_tex = r"\text{domino shuffling}"
    KEY = "ex115"

    def art(self):
        n = 60
        G = TF.aztec_grid(TF.aztec(n, 1), n)
        cols = [self.C(1), self.C(2), self.C(3), self.C(4)]
        C = np.empty(G.shape + (3,))
        C[:] = hexrgb(self.P["bg"][0])
        for v in range(4):
            C[G == v] = hexrgb(cols[v])
        self.cells(Frame(at(0), 6.2, 6.2, (0.0, 2.0 * n, 0.0, 2.0 * n)), "az", C, 0.0)


class Cubes(TilingPlate):
    plate, pal, title = 2, "PARQUET", "A Random Plane Partition"
    sub_tex = r"16\times16\times16"
    KEY = "ex115"

    def art(self):
        a = b = c = 16
        H, _ = TF.plane_partition(a, b, c, 1)
        top, left, right = TF.lozenges(H, c)
        s3 = math.sqrt(3) / 2
        span = max((a + b) * s3, c + (a + b) / 2)
        xm, ym = (b - a) * s3 / 2, (c - (a + b) / 2) / 2
        fr = Frame(at(0), 6.2, 6.2, (xm - span / 2, xm + span / 2, ym - span / 2, ym + span / 2))
        polys = left + right + top
        cols = [self.C(4)] * len(left) + [self.C(1)] * len(right) + [self.C(3)] * len(top)
        self.polys(fr, "cubes", polys, cols, outline=self.P["bg"][0])


if __name__ == "__main__":
    for cls in (Aztec, Cubes):
        out = f"ex115_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
