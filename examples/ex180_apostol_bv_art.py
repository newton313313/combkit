"""
範例 180：apostolart 第五批（Apostol《Mathematical Analysis》第 6 章，有界變差與可求長曲線）——
Koch 雪花的內接折線 P_0 … P_5（長度 3(4/3)^k → ∞：連續卻不可求長，定義 6.16；Koch 是書外）；
以及定理 6.6：f = sin x + ½ sin 2x + ⅓ sin 3x 的 |f′| ≤ 3，圖形落在每個「斜率 ±3 的雙錐」裡（level_image 數雙錐的重數），
總變差 V = 16√2/3 − √3 ≈ 5.8104 ≤ 3·2π。
輸出 ex180_KochPolygons.png 與 ex180_SlopeCones.png（960×540）。兩張各約 3–10 秒。
完整的 10 張（41–50）在 manim\\projects\\art\\apostolart\\codes\\art\\plates6.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex180_apostol_bv_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.apostol_art import *                            # noqa: E402,F401,F403
from combkit import bv_forms as BF                                # noqa: E402


class KochPolygons(ApostolPlate):
    plate, pal = 1, "LIMIT_INK"
    title = "A Curve With No Length"
    sub_tex = r"\Lambda(P_k)=3\,(4/3)^k\to\infty"
    KEY = "ex180"

    def art(self):
        ink, bg = self.P["ink"], self.P["bg"][0]
        for k in range(6):
            assert abs(polyline_len(BF.koch47(k)) - float(BF.LEN47[k])) < 1e-9 * float(BF.LEN47[k])
        V5 = BF.koch47(5)
        fr = box_frame((V5.real.min() - 0.05, V5.real.max() + 0.05), (V5.imag.min() - 0.05, V5.imag.max() + 0.05))
        stops = [self.C(2), self.C(5), self.C(1), self.C(3)]
        items = []
        for k in range(6):
            V = BF.koch47(k)
            u = k / 5 * (len(stops) - 1)
            i = min(int(u), len(stops) - 2)
            items.append((np.c_[V.real, V.imag], lerp_hex(stops[i], stops[i + 1], u - i), 4.6 - 0.65 * k))
        self.paths(fr, "koch", polys=[(np.c_[V5.real, V5.imag], lerp_hex(bg, self.C(3), 0.1), None, 0)], items=items)


class SlopeCones(ApostolPlate):
    plate, pal = 2, "TOPO_TEAL"
    title = "Slopes at Most Three"
    sub_tex = r"V_f=\tfrac{16\sqrt2}3-\sqrt3\le3\cdot2\pi"
    KEY = "ex180"

    def art(self):
        assert abs(BF.V49_crit() - BF.V49) < 1e-12 and BF.V49 <= BF.BOUND49
        ink, bg = self.P["ink"], self.P["bg"][0]
        fr = box_frame((-0.2, 2 * math.pi + 0.2), (-1.95, 1.95))
        n = len(BF.X49)

        def count(X, Y):
            c = np.zeros_like(X)
            for x0 in BF.X49:
                c += np.abs(Y - float(BF.f49(x0))) <= BF.A49 * np.abs(X - x0)
            return c
        cols = [lerp_hex(bg, self.C(1), 0.06 + 0.5 * (k / n) ** 1.6) for k in range(n + 1)]
        base = level_image(fr, count, [k - 0.5 for k in range(n + 2)], cols, bg)
        x = np.linspace(0, 2 * math.pi, 1200)
        dots = [(np.array([[x0, float(BF.f49(x0))] for x0 in BF.X49]), self.C(1), 7.0)]
        self.paths(fr, "cones", base=base, top=[(np.c_[x, BF.f49(x)], ink, 3.6)], dots=dots)


if __name__ == "__main__":
    for cls in (KochPolygons, SlopeCones):
        out = f"ex180_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
