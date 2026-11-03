"""
範例 39：多邊形的邊字 → 黏出哪一個曲面、歐拉示性數是多少（Hatcher《Algebraic Topology》第 0 章 p. 5；hatcher_at 的 A003）

`combkit.at_cells.polygon_surface(邊字)` 把多邊形照邊字黏起來：頂點分成幾類（聯集–查找；另一種算法是沿半邊追蹤，
兩者在 `check()` 裡核對）、邊數、χ = V − E + 1、可定向性與曲面的名稱。`combkit.draw.at_draw.GluingPolygon` 畫出邊上的字母與箭頭，
頂點依黏合類上色；`ChiCounter` 是右上角的 χ 計數器。四個邊字：環面 aba⁻¹b⁻¹、Klein 瓶 abab⁻¹、射影平面 aa、虧格 2 的八邊形。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex39_hatcher_cells.py HatcherCellsExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import at_cells as AC
from combkit.draw import at_draw as AD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene
from combkit.draw.styles import zh

WORDS = ["a b a^-1 b^-1", "a b a b^-1", "a a", "a1 b1 a1^-1 b1^-1 a2 b2 a2^-1 b2^-1"]
EXPECT = {"a b a^-1 b^-1": (1, 2, 0), "a b a b^-1": (1, 2, 0), "a a": (1, 1, 1),
          "a1 b1 a1^-1 b1^-1 a2 b2 a2^-1 b2^-1": (1, 4, -2)}


def check():
    """每個邊字：兩種算法的頂點類相同、(V, E, χ) 與預期相同。回傳 polygon_surface 的結果。"""
    out = []
    for w in WORDS:
        s = AC.polygon_surface(w)
        uf = sorted(map(sorted, AC.vertex_classes(w, "uf")))
        tr = sorted(map(sorted, AC.vertex_classes(w, "trace")))
        assert uf == tr, (w, uf, tr)
        assert (s["V"], s["E"], s["chi"]) == EXPECT[w], (w, s["V"], s["E"], s["chi"])
        assert s["chi"] == s["V"] - s["E"] + s["F"]
        out.append(s)
    return out


class HatcherCellsExample(ChuScene):
    def construct(self):
        surfaces = check()
        self.show_header("邊字黏出曲面")
        chi = AD.ChiCounter(None, "黏出來的曲面", None)
        self.play(FadeIn(chi))
        self.say("多邊形的邊照字母兩兩黏起來，會得到哪個曲面？")
        prev = None
        for s, w in zip(surfaces, WORDS):
            poly = AD.GluingPolygon(w, radius=1.5, center=LEFT * 2.2 + DOWN * 0.2)
            info = VGroup(
                Tex(s["tex"], font_size=34),
                zh(s["zh"], font_size=30),
                Tex(r"(V,E,F)=(%d,%d,%d)" % (s["V"], s["E"], s["F"]), font_size=32),
                Tex(r"\chi=%d" % s["chi"], font_size=38).set_color(AD.CHI_COLOR),
            ).arrange(DOWN, buff=0.3).move_to(RIGHT * 2.8 + DOWN * 0.2)
            assert_in_frame(poly, info)
            if prev is None:
                self.play(ShowCreation(poly), FadeIn(info), run_time=1.6)
            else:
                self.play(FadeOut(prev), run_time=0.5)
                self.play(ShowCreation(poly), FadeIn(info), run_time=1.6)
            self.play(chi.change(s["chi"], s["zh"], r"%d-%d+1" % (s["V"], s["E"])))
            self.say(f"{len(s['classes'][0])} 個角黏成同一點：", f"$\\chi={s['chi']}$")
            self.wait(1.0)
            prev = VGroup(poly, info)
        self.say("頂點類、邊、面一數，曲面的 ", "$\\chi$", " 就出來了")
        self.wait(1.0)
