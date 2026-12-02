"""
apostol_art.py —— apostolart（Apostol 第 2 章：集合論的基本概念）的畫法：純色底、無光暈。

    ApostolPlate                      沿用 OrbitPlate（paths、field、pil；底部左邊標題、右邊一行公式）
    box_frame(xr, yr, c, w, h)        資料座標 → 畫面的畫框（等比例；xr、yr 是要放得下的範圍）
    bubble_circles(n, c, R)           Ackermann 編號 n 的遺傳有限集合畫成套疊的泡泡：[(圓心, 半徑, 深度)]
    quad_curve(p, q, bend, m)         p 到 q 的二次 Bézier 曲線（bend：中點往左手邊推出去的比例）
    arrow_head(p, q, size)            指向 q 的實心三角形（方向取 p → q）
    clip_disc(P, R)                   折線留下半徑 R 的圓盤裡的各段
    digit_ramp(plate)                 0–9 十個數字的顏色（沿調色盤 c[1..6] 內插）
    PAL 新增 SETS_NIGHT、SETS_PLUM（深）、SETS_VELLUM、SETS_MIST（淺）；c[1..6] 的角色在四個調色盤裡相同

數學在 apostol_forms.py。需要 manimlib 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]；stills.py 已處理）。
"""
import sys

import numpy as np

from pathlib import Path
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit.draw.orbit_art import *          # noqa: E402,F401,F403
from combkit.draw.orbit_art import OrbitPlate  # noqa: E402
from combkit.draw.ring_art import _flat        # noqa: E402
from combkit.draw import art_kit as _ak        # noqa: E402

#                         底色        文字色      [文字, 金/紅, 青/藍, 珊瑚/黃, 綠, 紫, 橘/灰]
_NEW = {
    "SETS_NIGHT":  _flat("#111827", "#F2EBDD", ["#F2EBDD", "#F4B942", "#4FC3C9", "#E86A5C", "#9CD67A", "#B39DF0", "#F28F3B"], False),
    "SETS_PLUM":   _flat("#1E1326", "#F3E9F2", ["#F3E9F2", "#FFB45A", "#67D5C8", "#FF7A8A", "#B3E37A", "#A9B4FF", "#FFE18C"], False),
    "SETS_VELLUM": _flat("#F4EEE1", "#22201C", ["#22201C", "#B5432F", "#2C6E91", "#D19A2A", "#4D7F4E", "#7A4E8F", "#5D7A84"]),
    "SETS_MIST":   _flat("#E8EEF2", "#1A2430", ["#1A2430", "#C9513A", "#2A6F77", "#DDA23A", "#3F6FB3", "#7E5BA8", "#4D8A5A"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def box_frame(xr, yr, c=(0.0, 0.0), w=13.2, h=6.3):
    """xr = (x0, x1)、yr = (y0, y1) 一定放得下；多出來的方向兩邊平均放寬，保持等比例。c 是 at() 的座標。"""
    mx, my = (xr[0] + xr[1]) / 2, (yr[0] + yr[1]) / 2
    s = min(w / (xr[1] - xr[0]), h / (yr[1] - yr[0]))
    hx, hy = w / (2 * s), h / (2 * s)
    return Frame(at(*c), w, h, (mx - hx, mx + hx, my - hy, my + hy))


def bubble_circles(n, c=(0.0, 0.0), R=1.0, depth=0):
    """n 的二進位第 i 位是 1 ⇔ 編號 i 的集合是元素。元素排在一圈上（一個元素時放中間），一樣大、互不重疊。"""
    c = np.asarray(c, float)
    out = [(c, R, depth)]
    el = [i for i in range(n.bit_length()) if n >> i & 1]
    k = len(el)
    if k == 1:
        out += bubble_circles(el[0], c, 0.58 * R, depth + 1)
    elif k >= 2:
        s = np.sin(np.pi / k)
        r = 0.9 * R * s / (1 + s)
        rho = R - 1.1 * r
        for j, e in enumerate(el):
            t = np.pi / 2 + 2 * np.pi * j / k
            out += bubble_circles(e, c + rho * np.array([np.cos(t), np.sin(t)]), r, depth + 1)
    return out


def quad_curve(p, q, bend=0.2, m=40):
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = q - p
    mid = (p + q) / 2 + bend * np.array([-d[1], d[0]])
    u = np.linspace(0, 1, m)[:, None]
    return (1 - u) ** 2 * p + 2 * u * (1 - u) * mid + u ** 2 * q


def arrow_head(p, q, size=0.06, width=0.75):
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = (q - p) / max(np.linalg.norm(q - p), 1e-12)
    nrm = np.array([-d[1], d[0]])
    base = q - size * d
    return np.array([q, base + width * size / 2 * nrm, base - width * size / 2 * nrm])


def clip_disc(P, R):
    P = np.asarray(P, float)
    inside = np.hypot(P[:, 0], P[:, 1]) <= R
    out, cur = [], []
    for p, ok in zip(P, inside):
        if ok:
            cur.append(p)
        elif cur:
            out.append(np.array(cur))
            cur = []
    if cur:
        out.append(np.array(cur))
    return [s for s in out if len(s) > 1]


def digit_ramp(plate):
    stops = [plate.C(i) for i in (2, 5, 4, 3, 1, 6)]
    out = []
    for d in range(10):
        u = d / 9 * (len(stops) - 1)
        i = min(int(u), len(stops) - 2)
        out.append(lerp_hex(stops[i], stops[i + 1], u - i))
    return out


class ApostolPlate(OrbitPlate):
    KEY = "v1"


# ---------------------------------------------------------------- 第二批（第 3 章，11–20）加的畫法：只新增，不改上面的函數
#   semi_arch(a, b, h, y0, m)        x 軸上 [a, b] 的半橢圓拱（高 h、底在 y = y0）：開區間的「拱門」
#   band_image(fr, dist, radii, cols, bg, ss)   距離圖分層塗色：dist(X, Y) < radii[i] 的最小 i 塗 cols[i]（由外往內），否則 bg
#   PAL 新增 TOPO_TEAL（深）、TOPO_LINEN（淺）；c[1..6] 的角色同上
_NEW3 = {
    "TOPO_TEAL":  _flat("#0E1D21", "#EAF2EE", ["#EAF2EE", "#F2B84B", "#58C4D6", "#EF6F6C", "#A5D86E", "#B49CF2", "#F49A55"], False),
    "TOPO_LINEN": _flat("#F1ECE3", "#1F2328", ["#1F2328", "#B8432F", "#2B6A8F", "#C9952C", "#4F7E4B", "#7B4F92", "#5F7883"]),
}
assert not set(_NEW3) & set(_ak.PAL), set(_NEW3) & set(_ak.PAL)
_ak.PAL.update(_NEW3)


def semi_arch(a, b, h, y0=0.0, m=120):
    t = np.linspace(0, np.pi, m)
    return np.c_[(a + b) / 2 - (b - a) / 2 * np.cos(t), y0 + h * np.sin(t)]


def band_image(fr, dist, radii, cols, bg, ss=2):
    """回傳 base(W, H) 函數（給 paths 的 base=）：每個像素取 ss×ss 個樣本平均。"""
    def base(W, H):
        x0, x1, y0, y1 = fr.box
        xs = x0 + (np.arange(ss * W) + 0.5) / (ss * W) * (x1 - x0)
        ys = y1 - (np.arange(ss * H) + 0.5) / (ss * H) * (y1 - y0)
        X, Y = np.meshgrid(xs, ys)
        D = dist(X, Y)
        out = np.empty(X.shape + (3,))
        out[:] = hexrgb(bg)
        for r, c in sorted(zip(radii, cols), key=lambda t: -t[0]):
            out[D < r] = hexrgb(c)
        return out.reshape(H, ss, W, ss, 3).mean((1, 3))
    return base


# ---------------------------------------------------------------- 第三批（第 4 章，21–30）加的畫法：只新增，不改上面的函數
#   cobweb_path(xs)                  迭代 x₀, x₁, … 的蛛網折線 (x₀,x₀) → (x₀,x₁) → (x₁,x₁) → (x₁,x₂) → …
#   ramp_items(P, stops, k, w)       折線切成 k 段，顏色沿 stops 漸變（items 格式）；w 可以是數字或 (起, 終) 寬度
#   level_image(fr, F, edges, cols, bg, ss)   函數值分層塗色：edges[i] ≤ F < edges[i+1] 塗 cols[i]（nan 與範圍外塗 bg）
#   PAL 新增 LIMIT_INK（深）、LIMIT_PAPER（淺）；c[1..6] 的角色同上
_NEW4 = {
    "LIMIT_INK":   _flat("#141A2E", "#EEF0F7", ["#EEF0F7", "#F5C451", "#62C6F2", "#F2766B", "#9FDB8A", "#C3A6F5", "#F6A35E"], False),
    "LIMIT_PAPER": _flat("#EDF1EA", "#1D2622", ["#1D2622", "#B3412E", "#28678A", "#C99229", "#3F7D4F", "#74508F", "#5B7680"]),
}
assert not set(_NEW4) & set(_ak.PAL), set(_NEW4) & set(_ak.PAL)
_ak.PAL.update(_NEW4)


def cobweb_path(xs):
    xs = [float(v) for v in xs]
    P = [(xs[0], xs[0])]
    for a, b in zip(xs, xs[1:]):
        P += [(a, b), (b, b)]
    return np.array(P)


def ramp_items(P, stops, k=60, w=2.0):
    P = np.asarray(P, float)
    idx = np.linspace(0, len(P) - 1, k + 1).round().astype(int)
    w0, w1 = (w, w) if np.isscalar(w) else w
    out = []
    for i in range(k):
        v = i / max(1, k - 1) * (len(stops) - 1)
        j = min(int(v), len(stops) - 2)
        out.append((P[idx[i]:idx[i + 1] + 1], lerp_hex(stops[j], stops[j + 1], v - j), w0 + (w1 - w0) * i / max(1, k - 1)))
    return out


def level_image(fr, F, edges, cols, bg, ss=2):
    """回傳 base(W, H)（給 paths 的 base=）：F(X, Y) 落在 [edges[i], edges[i+1]) 的像素塗 cols[i]，其餘（含 nan）塗 bg；ss×ss 取樣平均。"""
    def base(W, H):
        x0, x1, y0, y1 = fr.box
        xs = x0 + (np.arange(ss * W) + 0.5) / (ss * W) * (x1 - x0)
        ys = y1 - (np.arange(ss * H) + 0.5) / (ss * H) * (y1 - y0)
        X, Y = np.meshgrid(xs, ys)
        V = F(X, Y)
        out = np.empty(X.shape + (3,))
        out[:] = hexrgb(bg)
        for i, c in enumerate(cols):
            out[(V >= edges[i]) & (V < edges[i + 1])] = hexrgb(c)
        return out.reshape(H, ss, W, ss, 3).mean((1, 3))
    return base


# ---------------------------------------------------------------- 第四批（第 5 章，31–40）加的畫法：只新增，不改上面的函數
#   clip_rect(P, box)                折線留下矩形 box = (x0, x1, y0, y1) 裡的各段（含 nan 的點也當作在外面）
#   seg_in_box(p, slope, box)        過點 p、斜率 slope 的直線在 box 裡的那一段（2 × 2 陣列；碰不到回傳 None）
#   PAL 新增 DERIV_DUSK（深）、DERIV_CREAM（淺）；c[1..6] 的角色同上
_NEW5 = {
    "DERIV_DUSK":  _flat("#17142A", "#F1ECF6", ["#F1ECF6", "#F7C35F", "#5CC8E0", "#F27C84", "#A6DD86", "#B9A3F7", "#F7A46B"], False),
    "DERIV_CREAM": _flat("#F5F0E4", "#211F2B", ["#211F2B", "#B6402F", "#2A6990", "#CF9426", "#467E4D", "#7A4D93", "#5E7782"]),
}
assert not set(_NEW5) & set(_ak.PAL), set(_NEW5) & set(_ak.PAL)
_ak.PAL.update(_NEW5)


def clip_rect(P, box):
    P = np.asarray(P, float)
    x0, x1, y0, y1 = box
    with np.errstate(invalid="ignore"):
        ok = (P[:, 0] >= x0) & (P[:, 0] <= x1) & (P[:, 1] >= y0) & (P[:, 1] <= y1) & np.isfinite(P).all(1)
    out, cur = [], []
    for p, k in zip(P, ok):
        if k:
            cur.append(p)
        elif cur:
            out.append(np.array(cur))
            cur = []
    if cur:
        out.append(np.array(cur))
    return [s for s in out if len(s) > 1]


def seg_in_box(p, slope, box):
    x0, x1, y0, y1 = box
    px, py = float(p[0]), float(p[1])
    if slope == 0:
        return np.array([[x0, py], [x1, py]]) if y0 <= py <= y1 else None
    xa, xb = px + (y0 - py) / slope, px + (y1 - py) / slope
    lo, hi = max(x0, min(xa, xb)), min(x1, max(xa, xb))
    if lo >= hi:
        return None
    return np.array([[lo, py + slope * (lo - px)], [hi, py + slope * (hi - px)]])


# ---------------------------------------------------------------- 第五批（第 6 章，41–50）加的畫法：只新增，不改上面的函數
#   rect(x0, x1, y0, y1)             矩形的四個頂點（polys 用）
#   bow_tie(p, slope, h)             過 p、斜率 ±slope 的雙錐（兩個三角形，x 方向各伸出 h）
#   polyline_len(P)                  折線長（P 是 (n, 2) 陣列或複數陣列）
#   PAL 新增 BV_SLATE（深）、BV_SAND（淺）；c[1..6] 的角色同上
_NEW6 = {
    "BV_SLATE": _flat("#131A22", "#EDF0EA", ["#EDF0EA", "#F3B94D", "#5BC2D8", "#F07A70", "#A4D97F", "#B7A0F2", "#F59F5F"], False),
    "BV_SAND":  _flat("#F3EEE2", "#22211E", ["#22211E", "#B2442F", "#2C6B8E", "#CB9128", "#4A7D4C", "#78508F", "#5C7681"]),
}
assert not set(_NEW6) & set(_ak.PAL), set(_NEW6) & set(_ak.PAL)
_ak.PAL.update(_NEW6)


def rect(x0, x1, y0, y1):
    return np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], float)


def bow_tie(p, slope, h):
    x, y = float(p[0]), float(p[1])
    return [np.array([[x, y], [x + h, y + slope * h], [x + h, y - slope * h]]),
            np.array([[x, y], [x - h, y + slope * h], [x - h, y - slope * h]])]


def polyline_len(P):
    P = np.asarray(P)
    if np.iscomplexobj(P):
        return float(np.sum(np.abs(np.diff(P))))
    return float(np.sum(np.hypot(*np.diff(P, axis=0).T)))
