"""
範例 176：apostolart 第三批（Apostol《Mathematical Analysis》第 4 章，極限與連續）——
開集的逆像分層：f(z) = |z² − 1| 的 f⁻¹((k/4, (k+1)/4))（k = 0..11，用 level_image 塗色；1 以下兩塊、以上一塊），
以及 cos x 的蛛網圖（cobweb_path、ramp_items）：從 0、1、1.5 出發都收縮到不動點 0.7390851332…（書外）。
輸出 ex176_CassiniBands.png 與 ex176_CosCobweb.png（960×540）。兩張各約 3–10 秒。
完整的 10 張（21–30）在 manim\\projects\\art\\apostolart\\codes\\art\\plates4.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex176_apostol_limit_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.apostol_art import *                            # noqa: E402,F401,F403
from combkit import limit_forms as LF                             # noqa: E402


class CassiniBands(ApostolPlate):
    plate, pal = 1, "SETS_PLUM"
    title = "Open Sets Pull Back to Open Sets"
    sub_tex = r"f(z)=|z^2-1|,\quad f^{-1}\bigl((\tfrac k4,\tfrac{k+1}4)\bigr)"
    KEY = "ex176"

    def art(self):
        edges = [float(v) for v in LF.CASS_LEVELS]
        assert len(edges) == 13 and edges[4] == 1.0
        bg = self.P["bg"][0]
        stops = [self.C(1), self.C(6), self.C(3), self.C(5), self.C(2), self.C(4)]
        cols = [lerp_hex(bg, stops[min(5, k // 2)], 0.82 if k % 2 == 0 else 0.55) for k in range(12)]
        x0, x1, y0, y1 = LF.CASS_BOX
        fr = box_frame((x0, x1), (y0, y1))
        top = [(P, bg, 2.0) for c in edges[1:] for P in LF.cassini_oval(c)]
        self.paths(fr, "cass", base=level_image(fr, lambda X, Y: LF.cassini(X, Y), edges, cols, bg), items=top)


class CosCobweb(ApostolPlate):
    plate, pal = 2, "LIMIT_INK"
    title = "Contractions Have One Fixed Point"
    sub_tex = r"x_{n+1}=\cos x_n\ \to\ 0.7390851332\ldots"
    KEY = "ex176"

    def art(self):
        assert abs(math.cos(LF.DOTTIE) - LF.DOTTIE) < 1e-12
        ink = self.P["ink"]
        fr = box_frame((-0.05, 1.6), (-0.05, 1.6))
        u = np.linspace(0, 1.6, 400)
        items = [(np.c_[u, np.cos(u)], ink, 3.0), (np.c_[u, u], lerp_hex(self.P["bg"][0], ink, 0.4), 2.0)]
        for seed, c in zip(LF.COS_SEEDS, (self.C(1), self.C(2), self.C(3))):
            xs = LF.cos_iter(seed, 14)
            assert abs(xs[-1] - LF.DOTTIE) < 1e-2
            items += ramp_items(cobweb_path(xs), [c, lerp_hex(c, ink, 0.6)], k=40, w=(3.0, 1.2))
        self.paths(fr, "cos", items=items, dots=[(np.array([[LF.DOTTIE, LF.DOTTIE]]), self.C(4), 10.0)])


if __name__ == "__main__":
    for cls in (CassiniBands, CosCobweb):
        out = f"ex176_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
