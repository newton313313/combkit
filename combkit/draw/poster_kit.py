"""
poster_kit.py —— 現代主義海報：直式畫面、純色塊、大字母。座標一律用設計稿的像素（左上角為原點、y 向下）。

    PosterPlate          寫 W、H、bg 和 art() 就好；render_png 給什麼解析度都照比例放大
    px(x, y)             設計稿像素 → 畫面座標
    disc(c, r, color)    圓
    shape(pts, color)    多邊形（直線字母）
    font_glyph(fontfile, ch, box, color)   字型的向量外框（fontTools）；box = (x, y, w, h) 是字形外框在設計稿的位置，寬高可以各自縮放
    item(it, color)      一個版面物件（dict：circle／polygon／glyph），多層隨機海報的設計檔用這個格式
    mask_plate(items, W, H)   一層的遮罩場景（黑底白物件）
    outline(fontfile, ch)、aspect(fontfile, ch)   字形輪廓、墨跡寬高比

ManimGL 的填色只吃二次貝茲，TrueType 外框本來就是二次貝茲，所以字母的曲線完全沒有折線化。
這份 ManimGL 的相機把畫面固定成 FW×FH，改 frame 的寬高不影響輸出；直式畫面的做法是 x、y 各自縮放到 FW×FH，
輸出時再被解析度的比例拉回來。只適合沒有描邊的畫面（描邊寬度不會跟著非等比縮放）。
需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
from functools import lru_cache
from pathlib import Path

import numpy as np
from fontTools.pens.recordingPen import RecordingPen
from fontTools.ttLib import TTFont

from combkit.draw.art_kit import *  # noqa: F401,F403
from combkit.draw import art_kit as _ak

FONT_DIR = Path("C:/Windows/Fonts")


@lru_cache(maxsize=None)
def outline(fontfile, ch):
    """字形的輪廓：(每條輪廓的二次貝茲點列 (a, h, b, h, b, …), …)，字型座標、y 向上。快取了，別改回傳的陣列。"""
    f = TTFont(FONT_DIR / fontfile)
    gs = f.getGlyphSet()
    pen = RecordingPen()
    gs[f.getBestCmap()[ord(ch)]].draw(pen)
    out, cur, start = [], [], None

    def line(a, b):
        return [(a + b) / 2, b]

    for op, args in pen.value:
        if op == "moveTo":
            start = np.array(args[0], float)
            cur = [start]
        elif op == "lineTo":
            cur += line(cur[-1], np.array(args[0], float))
        elif op == "qCurveTo":
            P = [np.array(p, float) for p in args]
            for i, h in enumerate(P[:-1]):
                b = P[-1] if i == len(P) - 2 else (h + P[i + 1]) / 2       # 省略的 on-curve 點在兩個控制點中間
                cur += [h, b]
        elif op in ("closePath", "endPath"):
            if np.linalg.norm(cur[-1] - start) > 1e-9:
                cur += line(cur[-1], start)
            out.append(np.array(cur))
    return tuple(out)


def aspect(fontfile, ch):
    """字形墨跡的寬 ÷ 高（給 combkit.poster_layout 排版用）。"""
    A = np.vstack(outline(fontfile, ch))
    w, h = A.max(0) - A.min(0)
    return float(w / h)


class PosterPlate(Plate):
    W, H = 1024, 1536
    bg = "#FFFFFF"

    def construct(self):
        self.ux, self.uy = FW / self.W, FH / self.H
        self.add(Rectangle(width=FW + 0.2, height=FH + 0.2).set_fill(self.bg, 1).set_stroke(width=0))
        self.art()

    def px(self, x, y):
        return np.array([(x - self.W / 2) * self.ux, (self.H / 2 - y) * self.uy, 0.0])

    def disc(self, c, r, color):
        m = Circle(radius=r * self.uy, n_components=32).stretch(self.ux / self.uy, 0)
        return m.move_to(self.px(*c)).set_fill(color, 1).set_stroke(width=0)

    def shape(self, pts, color):
        return Polygon(*[self.px(*p) for p in pts]).set_fill(color, 1).set_stroke(width=0)

    def font_glyph(self, fontfile, ch, box, color):
        C = outline(fontfile, ch)
        A = np.vstack(C)
        lo, hi = A.min(0), A.max(0)
        x, y, w, h = box
        m = VMobject()
        for c in C:
            X = x + (c[:, 0] - lo[0]) / (hi[0] - lo[0]) * w
            Y = y + (hi[1] - c[:, 1]) / (hi[1] - lo[1]) * h
            m.add_subpath(np.c_[(X - self.W / 2) * self.ux, (self.H / 2 - Y) * self.uy, np.zeros(len(X))])
        return m.set_fill(color, 1).set_stroke(width=0)

    def item(self, it, color):
        """一個版面物件：{"circle": [cx, cy, r]}、{"polygon": [[x, y], …]}、{"glyph": "a", "font": "ariblk.ttf", "box": [x, y, w, h]}。"""
        if "circle" in it:
            cx, cy, r = it["circle"]
            return self.disc((cx, cy), r, color)
        if "polygon" in it:
            return self.shape(it["polygon"], color)
        return self.font_glyph(it["font"], it["glyph"], it["box"], color)


def mask_plate(items, W, H):
    """一層的遮罩：黑底、物件全白。給 render_png 用。"""
    class Mask(PosterPlate):
        bg = "#000000"

        def art(self):
            for it in items:
                self.add(self.item(it, "#FFFFFF"))

    Mask.W, Mask.H = W, H
    return Mask
