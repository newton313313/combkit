"""
gasket_art.py —— Apollonius 墊片與 Ford 圓（gasketart）的畫法：純色底、無光暈。

    pil_circles(fr, path, X, Y, R, fills, bg, outline, width)   依半徑由大到小填色的圓（PIL，2 倍超取樣）
    GasketPlate                      沿用 RootPlate；新增 circles（快取的填色圓）
    PAL 新增 LAGOON、HARBOR、DAWN、SHELL

數學在 combkit/gasket_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.root_art import *  # noqa: F401,F403   （含 root_art 以前的調色盤與畫法）
from combkit.draw.root_art import RootPlate
from combkit.draw.ring_art import _flat
from combkit.draw.cover_art import pil_canvas, pil_save
from combkit.draw import art_kit as _ak

_NEW = {
    "LAGOON": _flat("#06202A", "#E6F1F2", ["#E6F1F2", "#FFB86B", "#3FC1C9", "#FC5185", "#A8E6CF", "#B5A1E6", "#FFE57F"], False),
    "HARBOR": _flat("#141821", "#ECE8DF", ["#ECE8DF", "#E07A5F", "#81B29A", "#F2CC8F", "#3D85C6", "#C49BBB", "#F4A259"], False),
    "DAWN":   _flat("#FBF3EC", "#2C2433", ["#2C2433", "#D1495B", "#00798C", "#EDAE49", "#30638E", "#8E7DBE", "#E8875B"]),
    "SHELL":  _flat("#F4EFE9", "#22303C", ["#22303C", "#C8553D", "#28666E", "#F2A541", "#5C9EAD", "#8F5E9E", "#B7AB98"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def _big_disk(dr, cx, cy, R, W, H, fill):
    """半徑遠大於畫布的圓：畫布全在圓內就整片填色；和圓周相交就用「弧＋往圓心方向截斷」的多邊形（避免巨大座標）。"""
    corners = ((0, 0), (W, 0), (0, H), (W, H))
    if max(math.hypot(x - cx, y - cy) for x, y in corners) <= R:
        dr.rectangle([0, 0, W, H], fill=fill)
        return
    nx, ny = min(max(cx, 0), W), min(max(cy, 0), H)
    if math.hypot(nx - cx, ny - cy) >= R:
        return
    a0 = math.atan2(H / 2 - cy, W / 2 - cx)
    spread = max(abs((math.atan2(y - cy, x - cx) - a0 + math.pi) % (2 * math.pi) - math.pi) for x, y in corners)
    th = np.linspace(a0 - spread * 1.05, a0 + spread * 1.05, 600)
    depth = 3 * (W + H)
    arc = np.c_[cx + R * np.cos(th), cy + R * np.sin(th)]
    inner = np.c_[cx + (R - depth) * np.cos(th[::-1]), cy + (R - depth) * np.sin(th[::-1])]
    P = np.r_[arc, inner]
    dr.polygon([(float(a), float(b)) for a, b in P], fill=fill)


def pil_circles(fr, path, X, Y, R, fills, bg, outline=None, width=1.0, ss=2):
    img, dr, to_px = pil_canvas(fr, ss, hexrgb(bg))
    W, H = img.size
    x0, x1, y0, y1 = fr.box
    s = W / (x1 - x0)
    order = np.argsort(-np.asarray(R))
    px, py = to_px(np.asarray(X, float), np.asarray(Y, float))
    big = 4 * max(W, H)
    for i in order:
        r = R[i] * s
        if r < 0.35:
            continue
        f = fills[i]
        fc = tuple(int(v) for v in hexrgb(f)) if f is not None else None
        oc = tuple(int(v) for v in hexrgb(outline)) if outline else None
        if r > big:
            if fc is not None:
                _big_disk(dr, float(px[i]), float(py[i]), float(r), W, H, fc)
            continue
        if px[i] + r < 0 or px[i] - r > W or py[i] + r < 0 or py[i] - r > H:
            continue
        box = [px[i] - r, py[i] - r, px[i] + r, py[i] + r]
        dr.ellipse(box, fill=fc, outline=oc, width=max(1, int(round(width * ss))) if oc else 0)
    return pil_save(img, path, ss)


class GasketPlate(RootPlate):
    def circles(self, fr, name, X, Y, R, fills, outline=None, width=1.0):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            pil_circles(fr, path, X, Y, R, fills, self.P["bg"][0], outline, width)
        self.add(self.image(path, fr.w, fr.h, fr.c))
