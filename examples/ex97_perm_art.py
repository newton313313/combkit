"""
範例 97：排列多面體的平面藝術——截角八面體（n = 4 的排列多面體）的正面，面依「子集 S ↔ 補集」的方向上色，
以及 100 條線的隨機排序網路（均勻的階梯形楊表經 Edelman–Greene 雙射）。
輸出 ex97_Solid.png 與 ex97_Sorting.png（960×540）。完整的 12 張在
manim\\projects\\art\\permart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex97_perm_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit import perm_forms as PF                              # noqa: E402
from combkit.draw.perm_art import *                               # noqa: E402,F401,F403


class Solid(PermPlate):
    plate, pal, title = 1, "BAUHAUS", "Fourteen Faces"
    sub_tex = r"f=(24,\,36,\,14)"

    def art(self):
        V, P, F = PF.solid()
        R = PF.rot(0.593, -1.15)
        cols = [self.C(k) for k in (0, 1, 2, 4, 5, 6, 3)]
        for f, p in solid_faces(P, F, R, at(0), 1.3,
                                lambda f, nz: shade(cols[PF.axis_class(PF.facet_subset(F[f]))], nz, self.P["bg"][0]),
                                self.P["ink"], 1.4):
            self.add(p)


class Sorting(PermPlate):
    plate, pal, title = 2, "TAILLIGHT", "A Random Sorting Network"
    sub_tex = r"\binom{100}{2}=4950"

    def art(self):
        n = 100
        pos = PF.wiring(n, PF.sorting_network(n, 7))
        T = pos.shape[1] - 1
        cols = ramp([self.C(0), self.C(1), self.C(2), self.C(5), self.C(4)], n)
        for v in range(n):
            hi = v % 12 == 4
            P = np.c_[np.arange(T + 1) / T * 12.9 - 6.45, (pos[v] / (n - 1) - 0.5) * 6.1] + at(0)
            self.add(polyline(P, cols[v], 3.4 if hi else 1.0, opacity=1.0 if hi else 0.42))


if __name__ == "__main__":
    for cls in (Solid, Sorting):
        out = f"ex97_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
