"""
pers_art.py —— 持續同調的條碼（persart）的畫法：點雲、條碼（每一維一塊，依長度排序）、持續圖；純色底、無光暈。

    cloud_mob(P, c, s, color, r)            二維點雲（P 已投影到平面）：置中、乘 s、移到 c
    barcode_mob(bars, x0, x1, y0, y1, rmax, cols, gap, minlen, thick, maxbars, max_thick)
                                            條碼：dims 由上往下（H0、H1、H2…），每條一個長方形，到 rmax 還活著的畫到右邊加箭頭；
                                            長度 < minlen 的不畫；maxbars 限制每一維最多畫幾條（最長的）
    PersPlate                               沿用 ChladniPlate
    PAL 新增 GRAPHITE、NEWSPRINT、NIGHTFALL、PUMICE

數學在 combkit/pers_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.chladni_art import *  # noqa: F401,F403   （含 tree_art 以前的調色盤與畫法）
from combkit.draw.chladni_art import ChladniPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "GRAPHITE":  _flat("#17191C", "#E8E8E4", ["#E8E8E4", "#F2A541", "#4FB3BF", "#E4572E", "#A1C181", "#B79FD6", "#F4D35E"], False),
    "NEWSPRINT": _flat("#F3F1EB", "#23211E", ["#23211E", "#C1442E", "#2A6F97", "#D4A021", "#4E8D5E", "#7D5BA6", "#B86B4B"]),
    "NIGHTFALL": _flat("#0E1525", "#E7ECF4", ["#E7ECF4", "#F7B267", "#62B6CB", "#F25C54", "#B8E1A1", "#C3A6E8", "#FFE66D"], False),
    "PUMICE":    _flat("#EEEDEA", "#1E2228", ["#1E2228", "#3D5A80", "#D1603D", "#3C8D7D", "#D9A441", "#7A5C9E", "#98A2AD"]),
})


def cloud_mob(P, c, s, color, r=0.03):
    P = np.asarray(P, float)[:, :2]
    Q = (P - P.mean(0)) * s + np.asarray(c, float)
    g = VGroup()
    for x, y in Q:
        g.add(Dot([x, y, 0], radius=r).set_fill(color, 1))
    return g


def barcode_mob(bars, x0, x1, y0, y1, rmax, cols, gap=0.25, minlen=0.0, thick=None, maxbars=None, max_thick=0.12):
    """bars：{維數: [(出生, 死亡)]}（依長度由長到短排好）。maxbars：{維數: 最多畫幾條}。回傳 VGroup。"""
    dims = sorted(bars)
    maxbars = maxbars or {}
    B = {d: [(b, e) for b, e in bars[d] if (min(e, rmax) - b) >= minlen][:maxbars.get(d, 10 ** 9)] for d in dims}
    total = sum(len(v) for v in B.values())
    H = (y1 - y0) - gap * (len(dims) - 1)
    h = H / max(total, 1)
    th = thick or min(h * 0.62, max_thick)
    X = lambda v: x0 + min(v, rmax) / rmax * (x1 - x0)
    g = VGroup()
    y = y1
    for d in dims:
        col = cols[d % len(cols)]
        for b, e in B[d]:
            yy = y - h / 2
            g.add(Rectangle(width=max(X(e) - X(b), 0.004), height=th).set_fill(col, 1).set_stroke(width=0)
                  .move_to([(X(b) + X(e)) / 2, yy, 0]))
            if e == math.inf:
                tip = np.array([[X(rmax), yy + th], [X(rmax) + th * 1.6, yy], [X(rmax), yy - th]])
                g.add(Polygon(*[[a, b_, 0] for a, b_ in tip]).set_fill(col, 1).set_stroke(width=0))
            y -= h
        y -= gap
    return g


class PersPlate(ChladniPlate):
    pass
