"""
範例 137：多體舞蹈——Chenciner–Montgomery 的 8 字形編舞（一個週期），以及半長軸相同的 Kepler 橢圓。
輸出 ex137_FigureEight.png 與 ex137_Kepler.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\orbitart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex137_orbit_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.orbit_art import *                              # noqa: E402,F401,F403
from combkit import orbit_forms as OF                             # noqa: E402


class FigureEight(OrbitPlate):
    plate, pal = 1, "ORRERY"
    title = "The Figure-Eight Choreography"
    sub_tex = r"\text{three equal masses on one curve}"
    KEY = "ex137"

    def art(self):
        X, V = OF.fig8_state()
        t, Xs, Vs = OF.nbody((1, 1, 1), X, V, OF.FIG8["T"], 1201)
        bg = self.P["bg"][0]
        items = []
        for j in range(3):
            items += fade_items(Xs[:400, j, :], self.C(1 + j), bg, 16, 1.0, 3.0)
        self.paths(Frame(at(0, 0), 13.2, 6.29, (-1.25, 1.25, -0.596, 0.596)), "fig8",
                   [(Xs[:, 0, :], lerp_hex(bg, self.P["ink"], 0.2), 6.0)] + items, dots=[(Xs[399], self.P["ink"], 9.0)])


class Kepler(OrbitPlate):
    plate, pal = 2, "ALMAGEST"
    title = "Kepler Orbits"
    sub_tex = r"a=1,\ e=0,\dots,0.92\text{: the same period }2\pi"
    KEY = "ex137"

    def art(self):
        es = OF.KEPLER_E
        items = [(OF.kepler(e), lerp_hex(self.C(2), self.C(1), i / (len(es) - 1)), 2.4, True) for i, e in enumerate(es)]
        self.paths(Frame(at(0, 0), 13.2, 6.29, (-3.5, 2.1, -1.334, 1.334)), "kep", items, dots=[(np.zeros((1, 2)), self.C(3), 10.0)])


if __name__ == "__main__":
    for cls in (FigureEight, Kepler):
        out = f"ex137_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
