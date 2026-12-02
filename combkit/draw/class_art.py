"""
class_art.py —— 類數與二次型（classart）的畫法：純色底、無光暈。

    dots_png(fr, path, layers, bg, ss)     散點圖直接畫進點陣圖：layers = [(座標 (n, 2), 顏色, 半徑（4K 像素）)]，依序疊上（PIL 的圓）
    splat_png(fr, path, layers, bg, ss)    同上，但用 numpy 蓋小圓盤（同一層半徑相同；幾百萬點也快）
    density_rgb(fr, P, W, H, col, bg)      點的密度（log）由底色往 col 混，當 splat 的底圖
    disk_lines(X, Y, fill, line, bg)       圓盤上模群基本區域複本的邊（雙曲寬度固定的細線）
    ClassPlate                             沿用 GraphPlate；dots()、splat()：上面兩個存在 _artcache
    PAL 新增 AMBER、COBALT、PARCHMENT、MULBERRY

數學在 combkit/class_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image, ImageDraw

from combkit.draw.graph_art import *  # noqa: F401,F403   （含 graph_art 以前的調色盤與畫法）
from combkit.draw.graph_art import GraphPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "AMBER":     _flat("#1A1208", "#F5E9D6", ["#F5E9D6", "#F2A93B", "#E2583E", "#5DB7B0", "#9A7FD1", "#F6D06F", "#7FB069"], False),
    "COBALT":    _flat("#0B1E3F", "#EAF0FA", ["#EAF0FA", "#FFB547", "#FF6F59", "#43C6AC", "#B39DDB", "#FFE08A", "#7CC6FE"], False),
    "PARCHMENT": _flat("#F3ECDD", "#2A2420", ["#2A2420", "#B33F40", "#2F6690", "#D99A2B", "#3A7D44", "#7A4E8C", "#6C8EAD"]),
    "MULBERRY":  _flat("#F6EEF2", "#2B1A2A", ["#2B1A2A", "#8E3B6E", "#2A7F9E", "#E0A030", "#4E8D5B", "#C4573A", "#6B5CA5"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)

PX = 3840 / FW


def dots_png(fr, path, layers, bg, ss=2):
    W = int(round(fr.w * PX)) * ss
    H = int(round(fr.h * PX)) * ss
    img = Image.new("RGB", (W, H), tuple(int(v) for v in hexrgb(bg)))
    dr = ImageDraw.Draw(img)
    x0, x1, y0, y1 = fr.box
    for P, col, r in layers:
        P = np.asarray(P, float).reshape(-1, 2)
        if not len(P):
            continue
        X = (P[:, 0] - x0) / (x1 - x0) * W
        Y = (y1 - P[:, 1]) / (y1 - y0) * H
        c = tuple(int(v) for v in hexrgb(col))
        rr = np.broadcast_to(np.asarray(r, float) * ss, (len(P),))
        for x, y, q in zip(X, Y, rr):
            dr.ellipse([x - q, y - q, x + q, y + q], fill=c)
    img.resize((W // ss, H // ss), Image.LANCZOS).save(path)
    return path


def splat_png(fr, path, layers, bg, ss=2, base=None):
    """base：可以是函數 base(W, H) → (H, W, 3) 的底圖（超取樣的大小），點蓋在它上面。"""
    W = int(round(fr.w * PX)) * ss
    H = int(round(fr.h * PX)) * ss
    img = np.empty((H, W, 3), np.uint8)
    img[:] = hexrgb(bg) if base is None else np.asarray(base(W, H)).round().clip(0, 255).astype(np.uint8)
    x0, x1, y0, y1 = fr.box
    for P, col, r in layers:
        P = np.asarray(P, float).reshape(-1, 2)
        if not len(P):
            continue
        X = np.floor((P[:, 0] - x0) / (x1 - x0) * W).astype(np.int64)
        Y = np.floor((y1 - P[:, 1]) / (y1 - y0) * H).astype(np.int64)
        R = r * ss
        k = int(np.ceil(R))
        off = [(dx, dy) for dx in range(-k, k + 1) for dy in range(-k, k + 1) if dx * dx + dy * dy <= R * R + 0.25]
        c = hexrgb(col)
        for dx, dy in off:
            xx, yy = X + dx, Y + dy
            m = (xx >= 0) & (xx < W) & (yy >= 0) & (yy < H)
            img[yy[m], xx[m]] = c
    a = img.astype(float).reshape(H // ss, ss, W // ss, ss, 3).mean((1, 3))
    Image.fromarray(a.round().astype(np.uint8)).save(path)
    return path


def density_rgb(fr, P, W, H, col, bg, gamma=0.7):
    """點的個數（每個超取樣像素）取 log 後正規化，由底色往 col 混：(H, W, 3)。"""
    P = np.asarray(P, float).reshape(-1, 2)
    x0, x1, y0, y1 = fr.box
    X = np.floor((P[:, 0] - x0) / (x1 - x0) * W).astype(np.int64)
    Y = np.floor((y1 - P[:, 1]) / (y1 - y0) * H).astype(np.int64)
    m = (X >= 0) & (X < W) & (Y >= 0) & (Y < H)
    cnt = np.bincount(Y[m] * W + X[m], minlength=W * H).reshape(H, W).astype(float)
    u = np.log1p(cnt)
    u = (u / u.max()) ** gamma if u.max() > 0 else u
    b, c = hexrgb(bg).astype(float), hexrgb(col).astype(float)
    return b + (c - b) * u[..., None]


def disk_lines(X, Y, fill, line, bg, eps=0.022, rmax=0.999):
    """圓盤：模群基本區域複本的邊（雙曲距離 < eps 的像素畫成 line），內部 fill，圓外 bg。"""
    from combkit import cover_forms as _cf
    w = X + 1j * Y
    inside = np.abs(w) < rmax
    tau = _cf.to_half(np.where(inside, w, 0))
    z, _, _ = _cf.reduce_modular(tau)
    y = np.maximum(z.imag, 1e-9)
    d = np.minimum((0.5 - np.abs(z.real)) / y, (np.abs(z) ** 2 - 1) / (2 * y))
    out = np.empty(X.shape + (3,))
    out[:] = hexrgb(bg)
    out[inside] = hexrgb(fill)
    out[inside & (d < eps)] = hexrgb(line)
    return out


class ClassPlate(GraphPlate):
    def dots(self, fr, name, layers, ss=2):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            dots_png(fr, path, layers, self.P["bg"][0], ss)
        self.add(self.image(path, fr.w, fr.h, fr.c))

    def splat(self, fr, name, layers, ss=2, base=None):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            splat_png(fr, path, layers, self.P["bg"][0], ss, base)
        self.add(self.image(path, fr.w, fr.h, fr.c))
