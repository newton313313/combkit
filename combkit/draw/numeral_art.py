"""
numeral_art.py —— 同心環數字的畫法（ringnum）。數學在 combkit.ring_numerals。

    NumeralPlate         FlatPlate 的無文字版：terms 是數列、u 是環寬；art() 排滿字形，底部加 0–20 的計數鑰匙
    glyph(n, c, u, cols, slot)   一個數字的字形：cols[環序] 是塗滿的顏色、slot 是空格的顏色，正中央一個原點
    glyph_layout(terms, u)       (項數, 中心座標)：桌布與解碼驗證共用同一份版面
    place_colors(stops, n)       把幾個色標內插成 n 個環的顏色（hex）
    SEG_GAP              格與格之間的空隙（單位 u）

v2（單色、沒有刻度）：
    ArcPlate             每環一條圓頭弧線；pal 決定底色與線色，其餘和 NumeralPlate 相同
    arc_glyph(n, c, u, color)   一個數字的字形；0 是一個圓點，所有線都從正上方開始
    arc_stroke(c, r, theta, t, color)   圓頭粗線，theta 是順時針的弧度
    arc_radius(k, u)     第 k 環中心線的半徑；ARC_LINE 是線寬（單位 u）

onlycircle（純同心圓）：
    CirclePlate          幾位數就幾個完整的圓，數字越大圓框越粗；沒有中心點，其餘和 ArcPlate 相同
    circle_glyph(n, c, u, color)   一個數字的字形；粗細見 ring_numerals.circle_width，0 是最細的一圈

需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit import ring_numerals as RN
from combkit.draw.catalan_art import *  # noqa: F401,F403
from combkit.draw.catalan_art import FlatPlate

SEG_GAP = 0.16
KEY_Y = -3.56
ART_W, ART_H = 13.5, 6.72
ART_Y = 0.41
GAP = 0.08


def lerp_hexes(a, b, t):
    A, B = hexrgb(a), hexrgb(b)
    return "#%02X%02X%02X" % tuple(int(round(v)) for v in A + (B - A) * t)


def place_colors(stops, n):
    out = []
    for k in range(n):
        p = k / max(1, n - 1) * (len(stops) - 1)
        i = min(int(p), len(stops) - 2)
        out.append(lerp_hexes(stops[i], stops[i + 1], p - i))
    return out


def sector(c, r0, r1, a0, a1, color):
    """環上的一格；角度由正上方順時針量，單位是弧度。"""
    n = max(3, int((a1 - a0) * 24))
    t = np.pi / 2 - np.linspace(a0, a1, n)
    P = np.r_[np.c_[np.cos(t), np.sin(t)] * r1, (np.c_[np.cos(t), np.sin(t)] * r0)[::-1]] + np.asarray(c)[:2]
    return poly(P, color)


def glyph(n, c, u, cols, slot):
    out = []
    for k, d in RN.rings(n):
        r0, r1 = RN.ring_radii(k, u)
        da = SEG_GAP * u / ((r0 + r1) / 2)
        for s in range(10):
            a0, a1 = TAU * s / 10 + da / 2, TAU * (s + 1) / 10 - da / 2
            out.append(sector(c, r0, r1, a0, a1, cols[k] if s < d else slot))
    out.append(Circle(radius=0.62 * u).move_to([c[0], c[1], 0]).set_fill(cols[0], 1).set_stroke(width=0))
    return out


def glyph_layout(terms, u):
    k, pts = RN.fill_rows(terms, u, ART_W, ART_H, GAP)
    return k, [(x, y + ART_Y) for x, y in pts]


def key_layout(u):
    """0–20 的中心座標，排在底部一行。"""
    D = [2 * RN.glyph_radius(n, u) for n in range(21)]
    space = 0.1
    x = -(sum(D) + space * 20) / 2
    out = []
    for d in D:
        out.append((x + d / 2, KEY_Y))
        x += d + space
    return out


class NumeralPlate(FlatPlate):
    terms = ()
    u = 0.09
    stops = ("#FFFFFF", "#888888")

    def caption(self):
        pass

    def art(self):
        bg, ink = self.P["bg"][0], self.P["ink"]
        slot = lerp_hexes(bg, ink, 0.13)
        k, pts = glyph_layout(self.terms, self.u)
        cols = place_colors(self.stops, len(str(self.terms[k - 1])))
        self.add(VGroup(*[q for n, c in zip(self.terms, pts) for q in glyph(n, c, self.u, cols, slot)]))
        y = KEY_Y + 0.42
        self.add(Line([-ART_W / 2, y, 0], [ART_W / 2, y, 0]).set_stroke(ink, 0.8, 0.35))
        ku = 0.062
        self.add(VGroup(*[q for n, c in zip(range(21), key_layout(ku)) for q in glyph(n, c, ku, cols, slot)]))


# ---------- v2：單色、沒有刻度，弧長由讀者判斷 ----------

ARC_LINE = 0.5


def arc_radius(k, u):
    """第 k 環中心線的半徑，和格子版的環同心。"""
    return sum(RN.ring_radii(k, u)) / 2


def arc_stroke(c, r, theta, t, color):
    """從正上方順時針走 theta 弧度的圓頭粗線；theta = 0 就是一個圓點。"""
    def on(a, rad):
        return np.array([np.sin(a), np.cos(a)]) * rad

    def cap(a, sign):
        u, v = on(a, 1.0), np.array([np.cos(a), -np.sin(a)])
        phi = np.linspace(0, np.pi, 20) if sign > 0 else np.linspace(np.pi, 0, 20)
        return on(a, r) + t / 2 * (np.outer(np.cos(phi), u) + sign * np.outer(np.sin(phi), v))

    if theta == 0:
        return Circle(radius=t / 2).move_to([c[0], c[1] + r, 0]).set_fill(color, 1).set_stroke(width=0)
    A = np.linspace(0, theta, max(2, int(np.degrees(theta) / 2)))
    outer = np.array([on(a, r + t / 2) for a in A])
    inner = np.array([on(a, r - t / 2) for a in A[::-1]])
    return poly(np.vstack([outer, cap(theta, 1), inner, cap(0.0, -1)]) + np.asarray(c)[:2], color)


def arc_glyph(n, c, u, color):
    out = [arc_stroke(c, arc_radius(k, u), d * TAU / 10, ARC_LINE * u, color) for k, d in RN.rings(n)]
    out.append(Circle(radius=0.62 * u).move_to([c[0], c[1], 0]).set_fill(color, 1).set_stroke(width=0))
    return out


class ArcPlate(NumeralPlate):
    def art(self):
        ink = self.P["ink"]
        k, pts = glyph_layout(self.terms, self.u)
        self.add(VGroup(*[q for n, c in zip(self.terms, pts) for q in arc_glyph(n, c, self.u, ink)]))
        ku = 0.062
        self.add(VGroup(*[q for n, c in zip(range(21), key_layout(ku)) for q in arc_glyph(n, c, ku, ink)]))


# ---------- onlycircle：純同心圓，位數＝圓的數目，數字＝圓框粗細 ----------

def circle_glyph(n, c, u, color):
    out = []
    for k, d in RN.rings(n):
        r, t = arc_radius(k, u), RN.circle_width(d, u)
        a = Annulus(inner_radius=r - t / 2, outer_radius=r + t / 2).move_to([c[0], c[1], 0])
        out.append(a.set_fill(color, 1).set_stroke(width=0))
    return out


class CirclePlate(NumeralPlate):
    def art(self):
        ink = self.P["ink"]
        k, pts = glyph_layout(self.terms, self.u)
        self.add(VGroup(*[q for n, c in zip(self.terms, pts) for q in circle_glyph(n, c, self.u, ink)]))
        ku = 0.062
        self.add(VGroup(*[q for n, c in zip(range(21), key_layout(ku)) for q in circle_glyph(n, c, ku, ink)]))
