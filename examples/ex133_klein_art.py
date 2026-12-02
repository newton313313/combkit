"""
範例 133：Indra 的珍珠——四個圓配對成的 Schottky 群（長度 ≤ 9 的字的像圓），
以及祖母配方 t_a = t_b = 2 的極限集（Apollonius 墊片）。
輸出 ex133_Pearls.png 與 ex133_Gasket.png（960×540）。兩張各約 3–8 秒。
完整的 12 張在 manim\\projects\\art\\kleinart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex133_klein_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import warnings                                                   # noqa: E402
warnings.filterwarnings("ignore", category=RuntimeWarning)        # ∞ 附近的點

from combkit.draw.klein_art import *                              # noqa: E402,F401,F403
from combkit import klein_forms as KF                             # noqa: E402


class Pearls(KleinPlate):
    plate, pal, title = 1, "INDRA", "Indra's Pearls"
    sub_tex = r"\text{a Schottky group: words of length}\le 9"
    KEY = "ex133"

    def art(self):
        bg = self.P["bg"][0]
        gens, circ = KF.schottky([(complex(x, y), 1.06) for x, y, _ in KF.DUST])
        T = KF.tiles(gens, circ, 9, 2e-3)
        cols = [self.C(k) for k in (1, 2, 3, 4)]
        items = [(c, r, lerp_hex(bg, cols[f], max(0.3, 0.8 - 0.07 * lev)), cols[f], 1.0) for c, r, lev, f in sorted(T, key=lambda t: t[2])]
        self.rings(Frame(at(0, 0), 6.2, 6.2, (-2.65, 2.65, -2.65, 2.65)), "pearls", items)


class Gasket(KleinPlate):
    plate, pal, title = 2, "LACQUER", "The Apollonian Gasket"
    sub_tex = r"\mathrm{tr}\,a=\mathrm{tr}\,b=2,\ \mathrm{tr}\,abAB=-2"
    KEY = "ex133"

    def art(self):
        a, b, _ = KF.grandma(2, 2)
        S, F = KF.limit_curve(KF.gens_of(a, b), 3e-3, 80, window=(-1.05, 1.05, -1.05, 1.05))
        cols = [self.C(k) for k in (1, 2, 3, 4)]
        self.segments(Frame(at(0, 0), 6.2, 6.2, (-1.04, 1.04, -1.04, 1.04)), "gasket", S, [cols[f] for f in F], 2.0)


if __name__ == "__main__":
    for cls in (Pearls, Gasket):
        out = f"ex133_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
