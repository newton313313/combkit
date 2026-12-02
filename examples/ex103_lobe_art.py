"""
範例 103：切削穩定葉——順銑（a/D = 0.05）在 (Ω, w) 平面的主導乘子地圖：穩定區依 |μ| 分階，
不穩定區依類別（Hopf 藍、flip 紅）上色，|μ| = 1 的邊界畫成細線；以及車削的 12 個解析穩定瓣與它們的下包絡。
輸出 ex103_Lobes.png 與 ex103_Turning.png（960×540）。第一次執行要算 480×240 格（約 2.5 分鐘，之後讀快取）。
完整的 12 張在 manim\\projects\\art\\lobeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex103_lobe_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.lobe_art import *                               # noqa: E402,F401,F403
from combkit import lobe_forms as LB                              # noqa: E402
from combkit import milling_core as MC                            # noqa: E402


class Lobes(LobePlate):
    plate, pal, title = 1, "OCHRE", "Stability Lobes"
    sub_tex = r"a/D=0.05,\ \text{down-milling}"

    def art(self):
        M = LB.lobe_map()
        fr = Frame(at(0), BOX_W, BOX_H, (*LB.OM, 0.0, 6e-3))
        bg = self.P["bg"][0]
        path = self.cache("lobes")
        if not path.exists():
            X, Y = fr.grid(1)
            A = smooth_up(M["absmu"][::-1], X.shape)                       # 第 0 列是 w 最大
            K = nearest_up(M["kind"][::-1], X.shape)
            idx = np.where(A <= 1, np.searchsorted([0.6, 0.8, 0.95], A), np.where(K == 2, 5, 4))
            cols = [bg, lerp_hex(bg, self.C(2), 0.25), lerp_hex(bg, self.C(2), 0.5), lerp_hex(bg, self.C(2), 0.75), self.C(3), self.C(1)]
            fr.png(stack_rgb(idx, cols, bg), path, 1)
        self.add(self.image(path, fr.w, fr.h, fr.c))
        for _, seg in contours(M["absmu"], M["Om"], M["ws"], [1.0]):
            self.add(polyline(fr.to(seg), self.C(0), 2.0))


class Turning(LobePlate):
    plate, pal, title = 2, "SLATEBLUE", "Lobes of Turning"
    sub_tex = r"w_{\min}=0.298\ \mathrm{mm}"

    def art(self):
        fr = Frame(at(0), BOX_W, BOX_H, (4000.0, 30000.0, 0.0, 3e-3))
        for j, (Om, w) in enumerate(LB.turning_lobes(12)):
            m = (w <= 3e-3) & (Om >= 4000) & (Om <= 30000)
            if m.sum() > 2:
                self.add(polyline(fr.to(np.c_[Om[m], w[m]]), self.C(1 + j % 6), 2.0))
        Og = np.linspace(4000.0, 30000.0, 3000)
        env = MC.analytic_wcrit(Og, LB.k1_full())
        ok = np.isfinite(env) & (env < 3e-3)
        self.add(polyline(fr.to(np.c_[Og[ok], env[ok]]), self.C(0), 3.0))


if __name__ == "__main__":
    for cls in (Lobes, Turning):
        out = f"ex103_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
