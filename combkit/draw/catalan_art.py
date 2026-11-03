"""
catalan_art.py —— 卡塔蘭物件的平面藝術（catart）：純色底、無光暈，畫面只有色塊與細線。

    FlatPlate            Plate 的平面版：寫 art() 就好，title 在左下、sub_tex 在右下；作品放在 at(x, y) 換算後的框裡
    tri_tile(m, D, c, r, cols, bg)     三角剖分：c 中心、r 半徑、cols[形狀序號]
    mountain_tile(word, c, cw, ch, color)   Dyck 路徑下方塗滿
    arc_tile(word, c, cw, ch, cols)    配對畫成套疊的半圓，cols[巢狀深度]
    nc_tile(n, B, c, r, cols, ring)    不交叉分割：cols[區塊大小]
    mondrian_tile(tree, c, cw, ch, cols, line)  二元樹的矩形分割，cols[葉子深度]
    poly_tile(cells, c, u, color, bg)  平行四邊形多連方，方格邊長 u
    loom_image(n, stops, path)         n 級 Dyck 字逐條織成圖：每欄一個字、每列一步、顏色＝當時高度

需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit import catalan_forms as CF
from combkit.counting import dyck_words
from combkit.draw.art_kit import *  # noqa: F401,F403
from combkit.draw import art_kit as _ak


def _flat(bg, ink, c, light=True):
    return dict(bg=(bg, bg), c=c, ink=ink, light=light)


_ak.PAL.update({
    "BAUHAUS": _flat("#F4EFE3", "#1B1B1F", ["#E03E2D", "#2455A4", "#F2B91C", "#1B1B1F", "#7E9C83", "#E58F65", "#6C5B7B"]),
    "MARINE":  _flat("#0E2A47", "#F3EBDD", ["#F3EBDD", "#F2A541", "#E4572E", "#5FB0B7", "#A7C957", "#C8553D", "#8AB6D6"], False),
    "TERRA":   _flat("#E9DCC9", "#3A2A1F", ["#B5523B", "#C9A227", "#7E9C83", "#1F2A44", "#D98E73", "#5C7457", "#8C6A4F"]),
    "ROSE":    _flat("#F7D6CF", "#2A1A3A", ["#2A1A3A", "#D1345B", "#F6AE2D", "#2E86AB", "#7B4B94", "#F26419", "#3BB273"]),
    "NIGHT":   _flat("#15151A", "#ECECF0", ["#F2F2F5", "#5B8DEF", "#F2C14E", "#EF5B5B", "#6FCF97", "#BB6BD9", "#F2994A"], False),
    "MINT":    _flat("#D7EBDD", "#12372A", ["#12372A", "#E76F51", "#F4A261", "#2A9D8F", "#264653", "#E9C46A", "#8AB17D"]),
})

BOX_W, BOX_H = 13.2, 6.3
BOX_Y = 0.33


def at(x, y=0.0):
    """作品框的座標（中心在原點）→ 畫面座標。"""
    return np.array([x, y + BOX_Y])


class FlatPlate(Plate):
    """純色底、底部一行字；不用 background() 的漸層與雜訊。"""
    footer = True

    def construct(self):
        self.h = {}
        r = Rectangle(width=FW + 0.2, height=FH + 0.2).set_fill(self.P["bg"][0], 1).set_stroke(width=0)
        self.add(r)
        self.art()
        self.caption()

    def caption(self):
        ink = self.P["ink"]
        t = Text(self.title, font=SANS, font_size=24).set_fill(ink, 0.9)
        t.move_to([-FW / 2 + 0.5 + t.get_width() / 2, -3.62, 0])
        self.add(t)
        if self.sub_tex:
            s = Tex(self.sub_tex, font_size=30).set_fill(ink, 0.9)
            s.move_to([FW / 2 - 0.5 - s.get_width() / 2, -3.62, 0])
            self.add(s)


def poly(pts, color, stroke=None, sw=0.0, opacity=1.0):
    p = Polygon(*to3(pts)).set_fill(color, opacity)
    return p.set_stroke(stroke or color, sw) if sw else p.set_stroke(width=0)


def polygon_xy(m, c, r, start=np.pi / 2):
    """逆時針由頂端開始的 m 邊形頂點。"""
    a = start + TAU * np.arange(m) / m
    return np.c_[np.cos(a), np.sin(a)] * r + np.asarray(c)[:2]


def tri_tile(m, D, c, r, cols, bg):
    V = polygon_xy(m, c, r)
    types = CF.face_types(m)
    return [poly(V[list(f)], cols[types.index(CF.face_type(m, f))], bg, 1.0) for f in CF.triangle_faces(m, D)]


def mountain_tile(word, c, cw, ch, color):
    h = CF.dyck_heights(word)
    n = len(word) // 2
    x0, y0 = c[0] - cw / 2, c[1] - ch / 2
    P = [(x0 + k * cw / (2 * n), y0 + v * ch / n) for k, v in enumerate(h)]
    return [poly(np.array(P), color)]


def arc_tile(word, c, cw, ch, cols, k=56):
    """半圓由外到內畫，後畫的蓋住前畫的，就成了套疊的色帶。"""
    n2 = len(word)
    u = min(cw / (n2 + 0.2), ch / ((n2 + 0.2) / 2))
    y0 = c[1] - (n2 + 0.2) / 4 * u
    out = []
    for i, j, d in CF.arc_depths(word):
        cx = c[0] + ((i + j) / 2 - (n2 - 1) / 2) * u
        r = (j - i + 0.8) / 2 * u
        a = np.linspace(0, np.pi, k)
        out.append(poly(np.c_[cx + r * np.cos(a), y0 + r * np.sin(a)], cols[d % len(cols)]))
    return out


def nc_tile(n, B, c, r, cols, ring):
    V = polygon_xy(n, c, r)
    out = [Circle(radius=r).move_to([c[0], c[1], 0]).set_stroke(ring, 0.8).set_fill(opacity=0)]
    for b in sorted(B, key=len, reverse=True):
        col = cols[(len(b) - 1) % len(cols)]
        if len(b) >= 3:
            out.append(poly(V[list(b)], col))
        elif len(b) == 2:
            out.append(Line(*to3(V[list(b)])).set_stroke(col, 3.2))
        else:
            out.append(Circle(radius=r * 0.1).move_to([*V[b[0]], 0]).set_fill(col, 1).set_stroke(width=0))
    return out


def mondrian_tile(tree, c, cw, ch, cols, line, sw=1.6):
    x0, y0 = c[0] - cw / 2, c[1] - ch / 2
    out = []
    for x, y, w, h, d in CF.mondrian(tree):
        P = np.array([(x, y), (x + w, y), (x + w, y + h), (x, y + h)]) * [cw, ch] + [x0, y0]
        out.append(poly(P, cols[d % len(cols)], line, sw))
    return out


def poly_tile(cells, c, u, color, bg):
    C = np.array(sorted(cells), float)
    mid = (C.min(0) + C.max(0) + 1) / 2
    out = []
    for x, y in C:
        p = (np.array([[0, 0], [1, 0], [1, 1], [0, 1]]) + [x, y] - mid) * u + np.asarray(c)[:2]
        out.append(poly(p, color, bg, 1.0))
    return out


def loom_image(n, stops, path, sx=3, sy=100):
    """stops[h] 是高度 h 的顏色；輸出 RGB PNG。字依字典序排，U 在 D 前。"""
    W = sorted(dyck_words(n), reverse=True)
    A = np.array([CF.dyck_heights(w)[1:] for w in W]).T          # 列 = 步數，欄 = 字
    rgb = np.array([hexrgb(c) for c in stops], np.uint8)[A]
    Image.fromarray(rgb).resize((len(W) * sx, 2 * n * sy), Image.NEAREST).save(path)
    return len(W)
