"""
範例 129：類數與二次型——判別式 −23 的全部型在 Poincaré 圓盤裡的軌道（依類上色，h = 3），
以及判別式 −3299 的類群 C₃ × C₉（Gauss 合成；兩個生成元各一種顏色）。
輸出 ex129_HeegnerOrbit.png 與 ex129_ClassGroup.png（960×540）。兩張各約 3–6 秒。
完整的 12 張在 manim\\projects\\art\\classart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex129_class_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.class_art import *                              # noqa: E402,F401,F403
from combkit import class_forms as QF                             # noqa: E402


class HeegnerOrbit(ClassPlate):
    plate, pal, title = 1, "COBALT", "Heegner Orbit of -23"
    sub_tex = r"x^2+xy+6y^2,\ 2x^2\pm xy+3y^2"
    KEY = "ex129"

    def art(self):
        ink, bg = self.P["ink"], self.P["bg"][0]
        fr = Frame(at(0, 0), 6.0, 6.0, (-1.0, 1.0, -1.0, 1.0))
        W, C = QF.heegner_orbit(23, 0.99)
        assert sorted(set(C.tolist())) == [0, 1, 2]
        cols = [ink, self.C(1), self.C(2)]
        layers = [(np.c_[W[C == j].real, W[C == j].imag], cols[j], 5.0) for j in range(3)]
        tiles = lambda Wp, Hp: disk_lines(*fr.grid(2), lerp_hex(bg, ink, 0.07), lerp_hex(bg, ink, 0.24), bg)  # noqa: E731
        self.splat(fr, "orbit", layers, base=tiles)


class ClassGroup(ClassPlate):
    plate, pal, title = 2, "MULBERRY", "The Class Group of -3299"
    sub_tex = r"C_3\times C_9"
    KEY = "ex129"

    def art(self):
        ink, bg = self.P["ink"], self.P["bg"][0]
        F, coords, gens, T = QF.cayley_layout(3299)
        assert QF.invariants(3299) == [3, 9] and len(F) == 27
        Z = []
        for co in coords:                                   # 外環 9、每點掛一個小三角形
            k9, k3 = co
            z = complex(math.cos(2 * math.pi * k9 / 9 + math.pi / 2), math.sin(2 * math.pi * k9 / 9 + math.pi / 2))
            z += 0.33 * complex(math.cos(2 * math.pi * k3 / 3 + math.pi / 2 + math.pi / 9),
                                math.sin(2 * math.pi * k3 / 3 + math.pi / 2 + math.pi / 9))
            Z.append(z)
        P = np.array([[z.real, z.imag] for z in Z])
        E, ecol = [], []
        for j, (g, n) in enumerate(gens):
            for i in range(len(F)):
                E.append((i, T[i][g]))
                ecol.append(self.C(1 + j))
        fr = Frame(at(0, 0), 6.0, 6.0, (-1.45, 1.45, -1.45, 1.45))
        vcol = [self.C(5)] + [ink] * (len(F) - 1)
        self.graph(fr, "g", P, E, ecol, 3.0, vcol, 9.0, halo=bg)


if __name__ == "__main__":
    for cls in (HeegnerOrbit, ClassGroup):
        out = f"ex129_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
