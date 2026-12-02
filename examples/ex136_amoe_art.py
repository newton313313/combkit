"""
範例 136：變形蟲與熱帶曲線——1 + z³ + w³ − 6zw 的變形蟲（中間一個洞），以及一條熱帶三次曲線（max-plus）。
輸出 ex136_Amoeba.png 與 ex136_Tropical.png（960×540）。兩張各約 3–6 秒。
完整的 12 張在 manim\\projects\\art\\amoeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex136_amoe_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.amoe_art import *                               # noqa: E402,F401,F403
from combkit import amoe_forms as MF                              # noqa: E402


class Amoeba(AmoePlate):
    plate, pal = 1, "SPORE"
    title = "The Amoeba of a Cubic"
    sub_tex = r"1+z^3+w^3-6zw\ \mapsto\ (\log|z|,\log|w|)"
    KEY = "ex136"

    def art(self):
        bg = self.P["bg"][0]
        box = (-6.3, 6.3, -3.0, 3.0)
        stops = [bg, lerp_hex(bg, self.C(2), 0.55), self.C(2), self.C(0)]

        def make(W, H):
            return density_rgb(MF.amoeba_counts(MF.cubic(6.0), box, W, H, 300000), stops, 0.9)
        self.paths(Frame(at(0, 0), 13.2, 6.29, box), "amoeba", base=make)


class Tropical(AmoePlate):
    plate, pal = 2, "MEMBRANE"
    title = "A Tropical Cubic"
    sub_tex = r"\max_{ij}(a_{ij}+ix+jy)"
    KEY = "ex136"

    def art(self):
        curve = MF.tropical_curve(MF.TROP["cubic2"])
        self.paths(Frame(at(0, 0), 13.2, 6.29, (-8.0, 4.6, -5.0, 1.0)), "trop",
                   trop_items(curve, lambda w, d: self.C(1), 3.0), dots=[(np.array(curve[0]), self.P["ink"], 7.0)])


if __name__ == "__main__":
    for cls in (Amoeba, Tropical):
        out = f"ex136_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
