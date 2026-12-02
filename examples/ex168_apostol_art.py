"""
範例 168：apostolart（Apostol《Mathematical Analysis》第 2 章）——五個全等橢圓的 Venn 圖（32 種「在／不在」的組合都出現），
以及 {1,…,5} 上的 52 個等價關係（每個畫成 5×5 的關係矩陣，同一塊同一色）。
輸出 ex168_Venn5.png 與 ex168_Equiv52.png（960×540）。兩張各約 2–5 秒。
完整的 10 張在 manim\\projects\\art\\apostolart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex168_apostol_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.apostol_art import *                            # noqa: E402,F401,F403
from combkit import apostol_forms as AF                           # noqa: E402


class Venn5(ApostolPlate):
    plate, pal = 1, "SETS_PLUM"
    title = "Five Sets, Thirty-Two Patterns"
    sub_tex = r"2^5=32\ \text{in/out patterns}"
    KEY = "ex168"

    def art(self):
        cnt, comps = AF.venn5_regions()
        assert (cnt > 0).all()                    # 32 個碼都出現（連通與否像素驗不穩，見 apostol_forms 的註解）
        fr = box_frame((-1.5, 1.5), (-1.5, 1.5), (0, 0), 6.3, 6.3)
        base_c = [np.array(hexrgb(self.C(i)), float) for i in range(1, 6)]
        lut = np.array([hexrgb(self.P["bg"][0])] + [np.mean([base_c[k] for k in range(5) if m >> k & 1], 0) for m in range(1, 32)], float)

        def base(W, H):
            x0, x1, y0, y1 = fr.box
            X, Y = np.meshgrid(x0 + (np.arange(W) + 0.5) / W * (x1 - x0), y1 - (np.arange(H) + 0.5) / H * (y1 - y0))
            return lut[AF.venn5_codes(X, Y)]
        self.paths(fr, "venn", [(AF.venn5_ellipse(k), self.P["ink"], 2.0, True) for k in range(5)], base=base)


class Equiv52(ApostolPlate):
    plate, pal = 2, "SETS_VELLUM"
    title = "Fifty-Two Equivalence Relations"
    sub_tex = r"B_5=52"
    KEY = "ex168"

    def art(self):
        P5 = AF.set_partitions(5)
        assert len(P5) == 52
        bg, ink = self.P["bg"][0], self.P["ink"]
        polys = []
        for k, rgs in enumerate(P5):
            r, c = divmod(k, 13)
            cx, cy = -6.09 + 1.015 * c, 2.36 - 1.575 * r
            M = AF.equiv_matrix(rgs)
            for i in range(5):
                for j in range(5):
                    x, y = cx - 0.4 + (j + 0.5) * 0.16, cy + 0.4 - (i + 0.5) * 0.16
                    sq = np.array([[x - 0.068, y - 0.068], [x + 0.068, y - 0.068], [x + 0.068, y + 0.068], [x - 0.068, y + 0.068]])
                    polys.append((sq, self.C(1 + rgs[i] % 6) if M[i, j] else lerp_hex(bg, ink, 0.07), None, 0))
        self.paths(box_frame((-6.6, 6.6), (-3.15, 3.15)), "eq", polys=polys)


if __name__ == "__main__":
    for cls in (Venn5, Equiv52):
        out = f"ex168_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
