"""
klein_art.py —— Indra 的珍珠（kleinart）的畫法：純色底、無光暈。

    KleinPlate                沿用 LatticePlate；
        segments(fr, name, S, cols, width)    很多線段（極限集的折線）一次畫進點陣圖：S 是 (n, 2) 的複數，cols 是每段的顏色
        rings(fr, name, items)                很多圓：items = [(圓心（複數）, 半徑, 填色或 None, 邊色或 None, 邊寬)]
        cpoints(fr, name, Z, cols, r)         複數點（Maskit／Riley 切片）
    PAL 新增 MOONSTONE、LACQUER、INDRA、TWILIGHT

數學在 combkit/klein_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.lattice_art import *  # noqa: F401,F403   （含 lattice_art 以前的調色盤與畫法）
from combkit.draw.lattice_art import LatticePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "MOONSTONE": _flat("#0C1020", "#E8ECF6", ["#E8ECF6", "#8FB8FF", "#FFB4A2", "#B5E48C", "#CDB4DB", "#FFD166", "#72DDF7"], False),
    "LACQUER":   _flat("#1A0E0E", "#F6E7D8", ["#F6E7D8", "#E63946", "#F4A261", "#2A9D8F", "#E9C46A", "#A8DADC", "#B5838D"], False),
    "INDRA":     _flat("#F4F1EA", "#1E1B2E", ["#1E1B2E", "#3A6EA5", "#C0392B", "#D4A017", "#2E8B57", "#7B3F99", "#5D737E"]),
    "TWILIGHT":  _flat("#141022", "#EEE8F6", ["#EEE8F6", "#F72585", "#4CC9F0", "#F9C74F", "#90BE6D", "#B388EB", "#F8961E"], False),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def _rgb(c):
    return tuple(int(v) for v in hexrgb(c))


class KleinPlate(LatticePlate):
    def segments(self, fr, name, S, cols, width=1.6, maxlen=None):
        """maxlen：比這長的線段不畫（端點在 ∞ 附近的線段會橫過整個畫面）；預設是畫框寬度的 5%。"""
        S = np.asarray(S)
        cols = cols if isinstance(cols, (list, tuple, np.ndarray)) else [cols] * len(S)
        x0, x1, y0, y1 = fr.box
        maxlen = maxlen or 0.05 * (x1 - x0)
        ok = np.abs(S[:, 1] - S[:, 0]) < maxlen
        S = S[ok]
        cols = [c for c, k in zip(cols, ok) if k]

        def draw(img, dr, to_px, ss):
            X0, Y0 = to_px(S[:, 0].real, S[:, 0].imag)
            X1, Y1 = to_px(S[:, 1].real, S[:, 1].imag)
            W = max(1, int(round(width * ss)))
            cache = {}
            for x0, y0, x1, y1, c in zip(X0, Y0, X1, Y1, cols):
                if not (np.isfinite(x0) and np.isfinite(x1)):
                    continue
                if c not in cache:
                    cache[c] = _rgb(c)
                dr.line([x0, y0, x1, y1], fill=cache[c], width=W)
        self.pil(fr, name, draw)

    def rings(self, fr, name, items, mask=None):
        """mask = R：畫完後把 |z| > R 的地方塗回底色（例如只看單位圓盤裡面）。"""
        def draw(img, dr, to_px, ss):
            unit = abs(to_px([0, 1], [0, 0])[0][1] - to_px([0, 1], [0, 0])[0][0])
            for c, r, fill, edge, w in items:
                (x,), (y,) = to_px([c.real], [c.imag])
                R = r * unit
                if R < 0.3:
                    continue
                dr.ellipse([x - R, y - R, x + R, y + R], fill=_rgb(fill) if fill else None,
                           outline=_rgb(edge) if edge else None, width=max(1, int(round(w * ss))) if edge else 0)
            if mask is not None:
                from PIL import Image as _Im
                a = np.asarray(img).copy()
                Hh, Ww = a.shape[:2]
                x0, x1, y0, y1 = fr.box
                X = x0 + (np.arange(Ww) + 0.5) / Ww * (x1 - x0)
                Y = y1 - (np.arange(Hh) + 0.5) / Hh * (y1 - y0)
                out = (X[None, :] ** 2 + Y[:, None] ** 2) > (mask * 1.004) ** 2
                a[out] = _rgb(self.P["bg"][0])
                img.paste(_Im.fromarray(a))
        self.pil(fr, name, draw)

    def cpoints(self, fr, name, Z, cols, r=3.0):
        Z = np.asarray(Z)
        cols = cols if isinstance(cols, (list, tuple, np.ndarray)) else [cols] * len(Z)
        self.dots(fr, name, [(np.array([[z.real, z.imag]]), c, r) for z, c in zip(Z, cols)])
