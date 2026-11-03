"""
範例 70：卡塔蘭物件的平面藝術（catart 的做法）——FlatPlate 是純色底的 Plate，只要寫 art()，底部文字自動加上；
先算、assert，再畫。這裡畫兩張：七邊形的 42 種三角剖分（依 Segner 遞迴 14+5+4+5+14 分欄、依三角形形狀上色）
與 5 個節點的 42 棵二元樹（每棵畫成一幅交替直切橫切的矩形構圖）。輸出 ex70_*.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex70_catalan_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import catalan_forms as CF                           # noqa: E402
from combkit import counting as CT                                # noqa: E402
from combkit.draw.catalan_art import *                            # noqa: E402

RES = (960, 540)


def centers(counts, aspect=1.0, gap=0.8):
    G, s = CF.block_layout(counts, BOX_W, BOX_H, aspect, gap)
    return [at(x, y) for g in G for x, y in g], s


class Heptagons(FlatPlate):
    plate, pal = 1, "MARINE"
    title = "Forty-Two Heptagons"
    sub_tex = r"C_5=14+5+4+5+14=42"

    def art(self):
        T = CT.triangulations(7)
        assert len(T) == 42 and CF.segner_counts(5) == [14, 5, 4, 5, 14]
        C, s = centers(CF.segner_counts(5))
        self.add(VGroup(*[q for D, c in zip(T, C) for q in tri_tile(7, D, c, s * 0.46, self.P["c"], self.P["bg"][0])]))


class Compositions(FlatPlate):
    plate, pal = 2, "BAUHAUS"
    title = "Forty-Two Compositions"
    sub_tex = r"\mathrm{every\ binary\ tree\ with\ 5\ nodes}"

    def art(self):
        T = CT.binary_trees(5)
        assert len(T) == 42 and all(len(CF.mondrian(t)) == 6 for t in T)
        C, s = centers(CF.segner_counts(5), 1.5, 0.5)
        cols = ["#F4EFE3", self.C(0), "#F4EFE3", self.C(2), self.C(1), "#F4EFE3"]
        ink = self.P["ink"]
        self.add(VGroup(*[q for t, c in zip(T, C) for q in mondrian_tile(t, c, 1.5 * s * 0.92, s * 0.92, cols, ink)]))


if __name__ == "__main__":
    outs = []
    for cls in (Heptagons, Compositions):
        out = Path(f"ex70_{cls.__name__}.png")
        render_png(cls, RES, out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, Path("ex70_sheet.png"), cols=2)
    print("wrote ex70_sheet.png")
