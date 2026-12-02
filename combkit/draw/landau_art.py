# 由 combkit/tools/sync_from_etudiant_art.py 從 art/landauart 的 codes/landau_art.py 複製；請改那份再同步。
"""
landau_art.py —— landauart（磁場裡的量子）的畫法：純色底、細線、無光暈。

    LanPlate                         沿用 combkit.draw.etu_art.EtuPlate（BD Plakatbau 標題、paths、field、Frame、at、fit、tex）
    PAL 新增 LAN_AURORA、LAN_FLUX（深）、LAN_VELLUM、LAN_FROST（淺）
    arrow(P, Q, col, w, head)        一支箭頭（折線 items：桿＋兩撇箭頭；head 是資料座標的長度）
    dashed(P, on, off, col, w)       折線切成虛線（on、off 是資料座標的弧長）
    proj(P3, elev, azim)             正交投影：回傳 (n, 2) 的畫面座標與深度（> 0 在前）
    depth_items(XY, depth, col, bg, w, back)   依深度把折線切成前、後兩種顏色
    cyc_rgb(u, cols)                 u ∈ [0, 1) 在 cols 之間循環內插 → (…, 3)
    axis_items(fr, box, col, w)      畫框的兩條軸（左、下）

數學在 landau_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.etu_art import *  # noqa: F401,F403
from combkit.draw.etu_art import EtuPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "LAN_AURORA": _flat("#0B1220", "#E9EEF6", ["#E9EEF6", "#F4C95D", "#5CE1C6", "#B99AF5", "#6CB8F6", "#FF5D8F", "#FF8A3D"], False),
    "LAN_FLUX":   _flat("#1A0F1F", "#F5EBF0", ["#F5EBF0", "#FF8A5B", "#FFD36E", "#56D6C9", "#9C8CFF", "#FF5D8F", "#B5E16B"], False),
    "LAN_VELLUM": _flat("#F4EEE1", "#221E19", ["#221E19", "#B6402E", "#2A6F92", "#C68F22", "#4F7F45", "#7A4C93", "#D06A3A"]),
    "LAN_FROST":  _flat("#E7EEF1", "#152430", ["#152430", "#C43D52", "#1E7F86", "#E39B2E", "#4A5FB4", "#7D4E9E", "#3F8F5A"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def arrow(P, Q, col, w, head, ang=26.0):
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    d = Q - P
    n = np.hypot(*d)
    if n < 1e-12:
        return []
    u = d / n
    h = min(head, 0.6 * n)
    out = [(np.array([P, Q]), col, w)]
    for s in (1, -1):
        a = math.radians(ang) * s
        r = np.array([u[0] * math.cos(a) - u[1] * math.sin(a), u[0] * math.sin(a) + u[1] * math.cos(a)])
        out.append((np.array([Q, Q - h * r]), col, w))
    return out


def dashed(P, on, off, col, w):
    P = np.asarray(P, float)
    seg = np.hypot(*np.diff(P, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    out, a = [], 0.0
    while a < s[-1]:
        b = min(a + on, s[-1])
        ts = np.r_[a, s[(s > a) & (s < b)], b]
        out.append((np.column_stack([np.interp(ts, s, P[:, 0]), np.interp(ts, s, P[:, 1])]), col, w))
        a = b + off
    return out


def proj(P3, elev=18.0, azim=0.0):
    """先繞 z 轉 azim（度），再從仰角 elev 看：右 = x'，上 = z cos e + (−y') sin e ⋯；深度 > 0 朝向觀者。"""
    P = np.asarray(P3, float).reshape(-1, 3)
    a, e = math.radians(azim), math.radians(elev)
    x = P[:, 0] * math.cos(a) - P[:, 1] * math.sin(a)
    y = P[:, 0] * math.sin(a) + P[:, 1] * math.cos(a)
    z = P[:, 2]
    up = y * math.sin(e) + z * math.cos(e)
    depth = -y * math.cos(e) + z * math.sin(e)
    return np.column_stack([x, up]), depth


def depth_items(XY, depth, col, bg, w, back=0.35, w_back=None):
    """深度 ≥ 0 的段用 col，< 0 的用 col 與 bg 的混色（比例 back）。"""
    XY = np.asarray(XY, float)
    front = np.asarray(depth) >= 0
    out, i, n = [], 0, len(XY)
    cb = lerp_hex(bg, col, back)
    while i < n - 1:
        j = i + 1
        while j < n - 1 and front[j] == front[i]:
            j += 1
        out.append((XY[i:j + 1], col if front[i] else cb, w if front[i] else (w_back or w)))
        i = j
    return out


def cyc_rgb(u, cols):
    S = np.array([hexrgb(c) for c in cols], float)
    k = len(S)
    x = np.mod(np.asarray(u, float), 1.0) * k
    i = np.floor(x).astype(int) % k
    f = (x - np.floor(x))[..., None]
    f = f * f * (3 - 2 * f)
    return S[i] * (1 - f) + S[(i + 1) % k] * f


def axis_items(box, col, w=2.0):
    x0, x1, y0, y1 = box
    return [(np.array([[x0, y1], [x0, y0], [x1, y0]]), col, w)]


class LanPlate(EtuPlate):
    pass
