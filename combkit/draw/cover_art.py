"""
cover_art.py —— 覆疊空間的花窗（coverart）的畫法：大量的線段用 Pillow 在超取樣的畫布上畫（Cayley 樹、測地線、弦），
小的 Schreier 圖用向量（頂點、彎曲的有向邊、自環）；純色底、無光暈。

    pil_canvas(fr, ss)                     Frame 的 4K 點陣（ss 倍超取樣）上的 Pillow 畫布；回傳 (img, draw, to_px)
    pil_save(fr, img, path, ss)            縮小、存檔（交給 Plate.image）
    disk_geodesic(z1, z2, m)               單位圓盤裡兩點之間的測地線（點在圓上也可以：和單位圓正交的圓弧）
    schreier_mob(plate, perms, cols, c, r, width)
                                           小的 Schreier 圖：n 個頂點放在圓上（基點在最上），每個字母一種顏色，
                                           邊是彎曲的弧加箭頭，固定點畫成往外的小圈
    CoverPlate                             沿用 SpinPlate；pil(fr, name, draw_fn)：Pillow 畫的點陣（快取）
    PAL 新增 FRESCO、CRYPT、LEAD、VITRAIL

數學在 combkit/cover_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np
from PIL import Image, ImageDraw

from combkit.draw.spin_art import *  # noqa: F401,F403   （含 wigner_art 以前的調色盤與畫法）
from combkit.draw.spin_art import SpinPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "FRESCO":  _flat("#F3ECE2", "#2B2622", ["#2B2622", "#B5462E", "#2D6A8E", "#D9A23A", "#5E8C61", "#8E5A9B", "#C97B63"]),
    "CRYPT":   _flat("#14121A", "#ECE6F0", ["#ECE6F0", "#E8A33D", "#58A4B0", "#D1495B", "#A3C46C", "#B48CD9", "#F2D07A"], False),
    "LEAD":    _flat("#1A1F24", "#E9EEF0", ["#E9EEF0", "#F05D5E", "#2EC4B6", "#FFBF69", "#7B9EF0", "#C3E991", "#E7A6D1"], False),
    "VITRAIL": _flat("#F4F2EE", "#1D2433", ["#1D2433", "#C0392B", "#1F6FB2", "#E3A008", "#16A085", "#8E44AD", "#D35400"]),
})

PX = 3840 / FW                      # 4K 時每個場景單位的像素數


def pil_canvas(fr, ss=2, bg=(0, 0, 0)):
    W = int(round(fr.w * PX)) * ss
    H = int(round(fr.h * PX)) * ss
    img = Image.new("RGB", (W, H), tuple(int(v) for v in bg))
    x0, x1, y0, y1 = fr.box

    def to_px(x, y):
        return (np.asarray(x) - x0) / (x1 - x0) * W, (y1 - np.asarray(y)) / (y1 - y0) * H
    return img, ImageDraw.Draw(img), to_px


def pil_save(img, path, ss=2):
    W, H = img.size
    img.resize((W // ss, H // ss), Image.LANCZOS).save(path)
    return path


def disk_geodesic(z1, z2, m=32):
    """圓盤裡 z1 到 z2 的測地線。端點在圓上時（|z| = 1）用和單位圓正交的圓弧；兩點和原點共線時是直線。"""
    z1, z2 = complex(z1), complex(z2)
    if abs(z1) > 0.999999 and abs(z2) > 0.999999:
        a1, a2 = math.atan2(z1.imag, z1.real), math.atan2(z2.imag, z2.real)
        d = (a2 - a1 + math.pi) % (2 * math.pi) - math.pi
        if abs(abs(d) - math.pi) < 1e-9:
            return np.linspace(z1, z2, m)
        mid = a1 + d / 2
        R = math.tan(abs(d) / 2)
        cc = complex(math.cos(mid), math.sin(mid)) / math.cos(d / 2)
        t1 = math.atan2((z1 - cc).imag, (z1 - cc).real)
        t2 = math.atan2((z2 - cc).imag, (z2 - cc).real)
        dt = (t2 - t1 + math.pi) % (2 * math.pi) - math.pi
        t = t1 + dt * np.linspace(0, 1, m)
        return cc + R * np.exp(1j * t)
    w = (z2 - z1) / (1 - np.conj(z1) * z2)
    if abs(w) < 1e-12:
        return np.array([z1, z2])
    u = np.linspace(0, 1, m) * w
    return (u + z1) / (1 + np.conj(z1) * u)


def _curve(p, q, bend, m=28):
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = q - p
    n = np.array([-d[1], d[0]])
    s = np.linspace(0, 1, m)[:, None]
    return p + d * s + n * bend * (4 * s * (1 - s))


def schreier_mob(plate, perms, cols, c, r, width=3.0, vr=0.07, head=0.09):
    """perms：每個字母的排列（tuple）；cols：對應的顏色。"""
    n = len(perms[0])
    ang = [math.pi / 2 - 2 * math.pi * k / n for k in range(n)]
    P = [np.array([c[0] + r * math.cos(a), c[1] + r * math.sin(a)]) if n > 1 else np.array(c, float) for a in ang]
    g = VGroup()
    for li, (perm, col) in enumerate(zip(perms, cols)):
        for u in range(n):
            v = perm[u]
            if u == v:
                out = (P[u] - np.asarray(c, float))
                out = out / (np.linalg.norm(out) or 1) if n > 1 else np.array([math.cos(0.6 + 1.9 * li), math.sin(0.6 + 1.9 * li)])
                rot = np.array([[math.cos(0.5 - li), -math.sin(0.5 - li)], [math.sin(0.5 - li), math.cos(0.5 - li)]])
                o = rot @ out
                rr = 0.11 + 0.05 * li
                cc = P[u] + o * rr
                t = np.linspace(0, 2 * math.pi, 40)
                g.add(polyline(np.c_[cc[0] + rr * np.cos(t), cc[1] + rr * np.sin(t)], col, width))
                continue
            back = perms[li][v] == u
            bend = (0.18 + 0.12 * li) * (1 if not back or u < v else 1)
            C = _curve(P[u], P[v], bend)
            g.add(polyline(C, col, width))
            k = len(C) // 2
            dvec = C[k + 1] - C[k - 1]
            dvec = dvec / np.linalg.norm(dvec)
            nrm = np.array([-dvec[1], dvec[0]])
            tip = C[k] + dvec * head * 0.6
            tri = [tip, C[k] - dvec * head * 0.4 + nrm * head * 0.45, C[k] - dvec * head * 0.4 - nrm * head * 0.45]
            g.add(Polygon(*[[a, b, 0] for a, b in tri]).set_fill(col, 1).set_stroke(width=0))
    for k, p in enumerate(P):
        d = Dot([p[0], p[1], 0], radius=vr).set_fill(plate.P["ink"], 1)
        if k == 0:
            d = Dot([p[0], p[1], 0], radius=vr * 1.5).set_fill(plate.P["ink"], 1)
        g.add(d)
    return g


class CoverPlate(SpinPlate):
    def pil(self, fr, name, draw_fn, ss=2):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            img, dr, to_px = pil_canvas(fr, ss, hexrgb(self.P["bg"][0]))
            draw_fn(img, dr, to_px, ss)
            pil_save(img, path, ss)
        self.add(self.image(path, fr.w, fr.h, fr.c))
