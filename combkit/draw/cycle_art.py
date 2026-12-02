"""
cycle_art.py —— 極限環套娃（cycleart）的畫法：相平面的色帶點陣（2 倍超取樣）＋向量細線；純色底、無光暈。

    Frame(c, w, h, box)          畫面上的長方形 (中心 c、寬 w、高 h) 代表相平面的 box = (x0, x1, y0, y1)
        .to(P)                    相平面的點 (m,2) → 場景座標
        .grid(ss=2)               點陣每個（超取樣）像素中心的相平面座標 (X, Y)，大小照 4K
        .png(rgb, path, ss=2)     超取樣的 RGB 縮小（盒狀平均）後存 PNG
    fit_frame(P, c, w, h, pad)   讓點集 P 置中放進 (c, w, h)，等比例
    region_rgb(idx, cols, bg)    整數區域 → 顏色（−1 是底色）
    band_field(F, cols, lo, hi, bands)   連續值分階上色（colorize 的別名，回傳 float）
    smooth_up(F, shape)          粗格點用三次樣條放大（scipy.ndimage.zoom）
    dashed(P, color, width, dash, gap, closed)   虛線折線（依弧長切段）
    ring_mob(c, r, color, width) 圓
    PAL 新增 PEONY、TEAL、COPPER

數學在 combkit/cycle_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit.draw.geo_art import *  # noqa: F401,F403   （含 perm_art、chaos_art、ring_art、catalan_art 的調色盤與畫法）
from combkit.draw.geo_art import GeoPlate
from combkit.draw.ring_art import _flat, W4K, H4K, colorize
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "PEONY":  _flat("#F6E1DE", "#2E1F27", ["#2E1F27", "#C9184A", "#FF8FA3", "#3A6EA5", "#F4A259", "#5E548E", "#7FB069"]),
    "TEAL":   _flat("#0F2E33", "#EAF4F0", ["#EAF4F0", "#F4A259", "#E76F51", "#59C3C3", "#8AB17D", "#B8A1D9", "#F6D365"], False),
    "COPPER": _flat("#2A1810", "#F3E3D3", ["#F3E3D3", "#E07A3F", "#F2C14E", "#4FB3BF", "#C8553D", "#8C6A9F", "#9BC53D"], False),
})


class Frame:
    def __init__(self, c, w, h, box):
        self.c, self.w, self.h = np.asarray(c, float), float(w), float(h)
        self.box = tuple(float(v) for v in box)

    @property
    def scale(self):
        x0, x1, y0, y1 = self.box
        return self.w / (x1 - x0)

    def to(self, P):
        P = np.asarray(P, float)
        x0, x1, y0, y1 = self.box
        X = self.c[0] - self.w / 2 + (P[..., 0] - x0) / (x1 - x0) * self.w
        Y = self.c[1] - self.h / 2 + (P[..., 1] - y0) / (y1 - y0) * self.h
        return np.stack([X, Y], -1)

    def pix(self):
        return int(round(self.w / FW * W4K)), int(round(self.h / FH * H4K))

    def grid(self, ss=2):
        W, Hh = self.pix()
        x0, x1, y0, y1 = self.box
        xs = x0 + (np.arange(W * ss) + 0.5) / (W * ss) * (x1 - x0)
        ys = y1 - (np.arange(Hh * ss) + 0.5) / (Hh * ss) * (y1 - y0)
        return np.meshgrid(xs, ys)

    def png(self, rgb, path, ss=2):
        a = np.asarray(rgb, float)
        H2, W2 = a.shape[:2]
        a = a[:H2 // ss * ss, :W2 // ss * ss].reshape(H2 // ss, ss, W2 // ss, ss, 3).mean((1, 3))
        Image.fromarray(a.round().clip(0, 255).astype(np.uint8)).save(path)
        return path


def fit_frame(P, c, w, h, pad=0.05):
    P = np.asarray(P, float).reshape(-1, 2)
    lo, hi = P.min(0), P.max(0)
    mid, half = (lo + hi) / 2, (hi - lo) / 2 * (1 + pad)
    s = min(w / (2 * half[0]), h / (2 * half[1]))
    hx, hy = w / (2 * s), h / (2 * s)
    return Frame(c, w, h, (mid[0] - hx, mid[0] + hx, mid[1] - hy, mid[1] + hy))


def region_rgb(idx, cols, bg):
    idx = np.asarray(idx)
    C = np.array([hexrgb(c) for c in cols], float)
    out = np.empty(idx.shape + (3,))
    out[:] = hexrgb(bg)
    m = idx >= 0
    out[m] = C[idx[m] % len(C)]
    return out


def band_field(F, cols, lo=None, hi=None, bands=0):
    return colorize(F, cols, lo, hi, bands).astype(float)


def smooth_up(F, shape, order=3):
    from scipy.ndimage import zoom
    F = np.asarray(F, float)
    return zoom(F, (shape[0] / F.shape[0], shape[1] / F.shape[1]), order=order, mode="nearest", grid_mode=True)


def dashed(P, color, width=2.0, dash=0.09, gap=0.07, closed=False, opacity=1.0):
    P = np.asarray(P, float)
    if closed:
        P = np.vstack([P, P[:1]])
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    g = VGroup()
    t = 0.0
    while t < s[-1]:
        a, b = t, min(t + dash, s[-1])
        ts = np.r_[a, s[(s > a) & (s < b)], b]
        Q = np.c_[np.interp(ts, s, P[:, 0]), np.interp(ts, s, P[:, 1])]
        g.add(polyline(Q, color, width, opacity=opacity))
        t += dash + gap
    return g


def ring_mob(c, r, color, width=1.5, opacity=1.0):
    return Circle(radius=r).move_to([c[0], c[1], 0]).set_stroke(color, width, opacity).set_fill(opacity=0)


class CyclePlate(GeoPlate):
    pass
