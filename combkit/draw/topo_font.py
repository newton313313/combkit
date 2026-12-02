"""
topo_font.py —— 拓撲字體的畫法（topofont）。數學在 combkit.topo_letters。

    fibres_of(ch)              快取過的 TL.best_fibres(ch)
    Placed(ch, dx, dy, s)      字母放到畫面上：局部座標 p → s·(p + (dx, 0)) + (0, dy)
    fibre_bundle(pl, stops, width, opacity, every)   粗字母的纖維，顏色沿邊界走一圈；一條邊界一個 VMobject 群
    solid(pl, t, color, bg)    收縮到時間 t 的粗字母（t = 0 是粗字母、t = 1 是骨架），洞用 bg 蓋回去
    skeleton(pl, color, width) 細骨架
    line_of(word, cx, cy, height, gap)   一行字：回傳 [Placed]，寬度由 height 決定；line_fit 反過來由寬度決定
    FontPlate                  FlatPlate 的無文字版

需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
from functools import lru_cache

import numpy as np

from combkit import topo_letters as TL
from combkit.draw.catalan_art import *  # noqa: F401,F403
from combkit.draw.catalan_art import FlatPlate
from combkit.draw.numeral_art import lerp_hexes, place_colors


@lru_cache(maxsize=None)
def fibres_of(ch):
    return TL.best_fibres(ch)


class Placed:
    def __init__(self, ch, dx, dy, s):
        self.ch, self.dx, self.dy, self.s = ch, dx, dy, s

    def xy(self, p):
        return (np.asarray(p, float) + [self.dx, 0.0]) * self.s + [0.0, self.dy]


def segments(A, C, color, width, opacity=1.0):
    """一個 VMobject 裝很多條互不相連的線段；比一條線一個物件快得多。"""
    A3, C3 = to3(A), to3(C)
    P = np.zeros((4 * len(A3) - 1, 3))
    P[0::4], P[1::4], P[2::4] = A3, (A3 + C3) / 2, C3
    P[3::4] = C3[:-1]
    m = VMobject()
    m.set_points(P)
    return m.set_fill(opacity=0).set_stroke(color, width, opacity)


def fibre_bundle(pl, stops, width=1.0, opacity=1.0, every=1, bins=36):
    """沿邊界分成 bins 段，每段一個顏色；stops 是沿邊界走一圈的色標（頭尾最好相同）。"""
    out = []
    cols = place_colors(stops, bins)
    for B, T in fibres_of(pl.ch):
        A, C = pl.xy(B[::every]), pl.xy(T[::every])
        for i, idx in enumerate(np.array_split(np.arange(len(A)), bins)):
            if len(idx):
                out.append(segments(A[idx], C[idx], cols[i], width, opacity))
    return out


def _area(P):
    x, y = P[:, 0], P[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def solid(pl, t, color, bg):
    """外框先塗滿，洞再用底色蓋回去；外框和洞的走向相反，用帶號面積分辨。"""
    F = fibres_of(pl.ch)
    sign = np.sign(_area(max((B for B, _ in F), key=lambda B: abs(_area(B)))))
    rings = sorted(F, key=lambda r: -abs(_area(r[0])))
    return [poly(pl.xy(TL.at_time(B, T, t)), color if np.sign(_area(B)) == sign else bg) for B, T in rings]


def skeleton(pl, color, width=2.0):
    return [path(pl.xy(s), color, width) for s in TL.STROKES[pl.ch]]


def line_of(word, cx, cy, height, gap=0.34):
    """cy 是大寫中線，height 是大寫的高度（y = −1…1 對應 height）。"""
    s = height / 2
    L, w = TL.word_layout(word, gap)
    return [Placed(ch, dx - w / 2 + cx / s, cy, s) for ch, dx in L]


def line_fit(word, cx, cy, width, gap=0.34):
    _, w = TL.word_layout(word, gap)
    return line_of(word, cx, cy, 2 * width / w, gap)


class FontPlate(FlatPlate):
    def caption(self):
        pass
