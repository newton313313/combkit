"""
billi_art.py —— 撞球軌跡（billiart）的畫法：純色底、無光暈。

    BilliPlate                     沿用 KleinPlate；
        paths(fr, name, items, polys, rings, dots, base, top)
                                   同一個畫框的底圖、多邊形、圓、折線、點一次畫進同一張點陣圖：items = [(點 (n, 2), 顏色, 線寬[, 閉合])]
        field(fr, name, F)         (H, W, 3) 的色彩陣列（畫框的 4K 像素大小或它的整數倍）直接當成圖
    trail_counts(P, box, W, H)     折線經過每個像素的次數（沿線段等距取樣），給 counts() 用
    PAL 新增 BAIZE、CUESTICK、CUSHION、MAHOGANY

數學在 combkit/billi_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit.draw.klein_art import *  # noqa: F401,F403   （含 klein_art 以前的調色盤與畫法）
from combkit.draw.klein_art import KleinPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "BAIZE":    _flat("#0F3B2E", "#EEF2E6", ["#EEF2E6", "#F2C14E", "#E76F51", "#8ECAE6", "#F7A6C0", "#B8E07A", "#C9B8F0"], False),
    "CUESTICK": _flat("#F5F0E3", "#24201A", ["#24201A", "#B8432F", "#2C6E8F", "#D19A2A", "#3E7D4F", "#7B4C8C", "#6B7F86"]),
    "CUSHION":  _flat("#1E2A38", "#EAF0F6", ["#EAF0F6", "#7FC8F8", "#FFB35C", "#FF6F91", "#A7E07B", "#C3A6FF", "#FFE066"], False),
    "MAHOGANY": _flat("#2B1410", "#F4E6D8", ["#F4E6D8", "#E9A23B", "#D1495B", "#66A5AD", "#EDD382", "#9C89B8", "#8FBC8F"], False),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def _rgb(c):
    return tuple(int(v) for v in hexrgb(c))


def trail_counts(P, box, W, H, step=0.5):
    """P：(n, 2) 折線；step：取樣間距（像素）。回傳 (H, W) 的計數。"""
    P = np.asarray(P, float)
    x0, x1, y0, y1 = box
    X = (P[:, 0] - x0) / (x1 - x0) * W
    Y = (y1 - P[:, 1]) / (y1 - y0) * H
    cnt = np.zeros((H, W))
    for a in range(len(P) - 1):
        n = max(2, int(np.hypot(X[a + 1] - X[a], Y[a + 1] - Y[a]) / step))
        u = np.linspace(0, 1, n, endpoint=False)
        xi = (X[a] + u * (X[a + 1] - X[a])).astype(int)
        yi = (Y[a] + u * (Y[a + 1] - Y[a])).astype(int)
        ok = (xi >= 0) & (xi < W) & (yi >= 0) & (yi < H)
        np.add.at(cnt, (yi[ok], xi[ok]), 1)
    return cnt


class BilliPlate(KleinPlate):
    def paths(self, fr, name, items=(), polys=(), rings=(), dots=(), base=None, top=()):
        """同一個畫框的東西一次畫進同一張點陣圖（分開畫的話，後畫的不透明底會蓋掉先畫的）。順序：
        base(W, H) → (H, W, 3) 的底圖（4K 像素大小）、polys = [(點, 填色或 None, 邊色或 None, 邊寬)]、
        rings = [(圓心 (x, y), 半徑, 填色或 None, 邊色或 None, 邊寬)]、items（折線，見上）、dots = [(點 (n, 2), 顏色, 半徑（像素）)]、
        top = 最上層的折線（格式同 items）。"""
        def lines(dr, to_px, ss, its):
            for it in its:
                P, col, w = it[:3]
                closed = it[3] if len(it) > 3 else False
                P = np.asarray(P, float)
                if closed:
                    P = np.r_[P, P[:1]]
                X, Y = to_px(P[:, 0], P[:, 1])
                dr.line(list(zip(X.tolist(), Y.tolist())), fill=_rgb(col), width=max(1, int(round(w * ss))), joint="curve")

        def draw(img, dr, to_px, ss):
            if base is not None:
                W, H = fr.pix()
                b = Image.fromarray(np.asarray(base(W, H)).round().clip(0, 255).astype(np.uint8))
                img.paste(b.resize(img.size, Image.NEAREST))
            for P, fill, edge, w in polys:
                P = np.asarray(P, float)
                X, Y = to_px(P[:, 0], P[:, 1])
                dr.polygon(list(zip(X.tolist(), Y.tolist())), fill=_rgb(fill) if fill else None,
                           outline=_rgb(edge) if edge else None, width=max(1, int(round(w * ss))) if edge else 0)
            if rings:
                unit = abs(np.diff(to_px([0, 1], [0, 0])[0])[0])
                for c, r, fill, edge, w in rings:
                    (x,), (y,) = to_px([c[0]], [c[1]])
                    R = r * unit
                    dr.ellipse([x - R, y - R, x + R, y + R], fill=_rgb(fill) if fill else None,
                               outline=_rgb(edge) if edge else None, width=max(1, int(round(w * ss))) if edge else 0)
            lines(dr, to_px, ss, items)
            for P, col, r in dots:
                P = np.asarray(P, float).reshape(-1, 2)
                X, Y = to_px(P[:, 0], P[:, 1])
                q = r * ss
                c = _rgb(col)
                for x, y in zip(X, Y):
                    dr.ellipse([x - q, y - q, x + q, y + q], fill=c)
            lines(dr, to_px, ss, top)
        self.pil(fr, name, draw)

    def field(self, fr, name, make):
        """make(W, H) → (H, W, 3) 的 0–255 陣列（W、H 是畫框的 4K 像素大小）。"""
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            W, H = fr.pix()
            Image.fromarray(np.asarray(make(W, H)).round().clip(0, 255).astype(np.uint8)).save(path)
        self.add(self.image(path, fr.w, fr.h, fr.c))
