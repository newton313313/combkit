"""
範例 132：格與球堆積——三維格（簡單立方、BCC、FCC、六角）的 Voronoi 胞，
以及六角格依範數 x² + xy + y² 上色的殼層。
輸出 ex132_Cells.png 與 ex132_Shells.png（960×540）。兩張各約 3–5 秒。
完整的 12 張在 manim\\projects\\art\\latticeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex132_lattice_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.lattice_art import *                            # noqa: E402,F401,F403
from combkit import lattice_forms as LF                           # noqa: E402
from combkit import poly_forms as PF                              # noqa: E402


class Cells(LatticePlate):
    plate, pal, title = 1, "TOFFEE", "Voronoi Cells of 3D Lattices"
    sub_tex = r"\text{cube, truncated octahedron, rhombic dodecahedron, prism}"
    KEY = "ex132"

    def art(self):
        R = rot3(28, 62, 8)
        items = []
        for k, name in enumerate(("sc", "bcc", "fcc", "hex")):
            U, F, _ = LF.voronoi_3d(name)
            assert abs(PF.solid_f(PF.solid(U))[2] - len(F)) == 0
            S = PF.solid(U)
            sc = 1.25 / np.linalg.norm(U, axis=1).max()
            items.append((S, R, (-4.95 + 3.3 * k, 0.0), sc, lambda fi, k=k: self.C(1 + k)))
        self.solids(Frame(at(0, 0), 13.2, 4.0, (-6.6, 6.6, -2.0, 2.0)), "cells", items, gap=0.03)


class Shells(LatticePlate):
    plate, pal, title = 2, "GRANITE", "Shells of the Hexagonal Lattice"
    sub_tex = r"x^2+xy+y^2=n"
    KEY = "ex132"

    def art(self):
        X, Nm = LF.short_vectors(LF.cartan("A2"), 2 * 49)
        P = X[:, 0:1] * np.array([1.0, 0.0]) + X[:, 1:2] * np.array([0.5, math.sqrt(3) / 2])
        n = Nm // 2
        shells = sorted(set(n.tolist()))
        dots = [(p, self.C(1 + shells.index(int(m)) % 6), 9.0, 1) for p, m in zip(P, n)]
        self.wires(Frame(at(0, 0), 6.0, 6.0, (-7.4, 7.4, -7.4, 7.4)), "hex", [], dots)


if __name__ == "__main__":
    for cls in (Cells, Shells):
        out = f"ex132_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
