# 由 combkit/tools/sync_from_etudiant_art.py 從 art/rpsart 的 codes/rps_art.py 複製；請改那份再同步。
"""
rps_art.py —— 猜拳的裁判（rpsart）的畫法：純色底、細線、無光暈。

    RpsPlate                          沿用 EtuPlate（paths(fr, name, items, polys, rings, dots, base, top)、field、BD Plakatbau 標題）
    PAL 新增 RPS_TERRA（深，赤陶裁判）、RPS_DUSK（深，暮色）、RPS_PAPER（淺，紙）、RPS_LINEN（淺，亞麻）
        c[0] = 字色，c[1..3] = 物種 1、2、3（石頭、布、剪刀），c[4] = 環境 w，c[5] = 延遲，c[6] = 不穩定／命運 A，c[7] = 穩定／命運 B
    tri_frame(c, w, h, pad)           單位三角形（rps_forms.V_UNIT）放進畫面的 Frame
    tri_outline(col, w)               三角形外框（paths 的 items 格式）
    vertex_labels(fr, V, names, col, size, push)   頂點旁的字
    grad_items(P, cols, k, w)         一條折線切成 k 段，顏色沿 cols 漸變
    dashes(P, col, w, on, off)        虛線（以畫框座標的弧長切段）
    ramp_cols(cols, n)                n 個顏色，沿 cols 線性內插
    axis_items(...)                   圖表的軸線與刻度（畫進同一張點陣圖）

數學在 rps_forms.py（combkit.rps）。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.etu_art import *  # noqa: F401,F403
from combkit.draw.etu_art import EtuPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "RPS_TERRA": _flat("#1B1A17", "#F4F1DE", ["#F4F1DE", "#E07A5F", "#F2CC8F", "#81B29A", "#A48BE0", "#4EA8DE", "#F25F8B", "#B5E48C"], False),
    "RPS_DUSK":  _flat("#151A2D", "#ECE9F6", ["#ECE9F6", "#FF8A65", "#FFD166", "#6FD6B8", "#B49CFF", "#62B6F0", "#FF6B9A", "#C5EE8A"], False),
    "RPS_PAPER": _flat("#F3ECDF", "#2A2420", ["#2A2420", "#B4472F", "#B8861C", "#3F7F5E", "#6B52B5", "#2B6EA3", "#BE3B66", "#5F8A2A"]),
    "RPS_LINEN": _flat("#E3E9E5", "#1D2A2E", ["#1D2A2E", "#C0533A", "#B9861E", "#2F7A6A", "#5A4BA6", "#2A6A97", "#AE3762", "#55823A"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def ramp_cols(cols, n):
    cols = list(cols)
    if n == 1:
        return [cols[0]]
    out = []
    for i in range(n):
        u = i / (n - 1) * (len(cols) - 1)
        j = min(int(u), len(cols) - 2)
        out.append(lerp_hex(cols[j], cols[j + 1], u - j))
    return out


def grad_items(P, cols, k=24, w=2.0, w1=None):
    P = np.asarray(P, float)
    idx = np.linspace(0, len(P) - 1, k + 1).round().astype(int)
    cs = ramp_cols(cols, k)
    w1 = w if w1 is None else w1
    return [(P[idx[i]:idx[i + 1] + 1], cs[i], w + (w1 - w) * i / max(k - 1, 1)) for i in range(k)]


def dashes(P, col, w=1.4, on=0.05, off=0.04):
    """P 的單位是畫框的數學座標；on、off 也是。"""
    P = np.asarray(P, float)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    out, a = [], 0.0
    while a < s[-1]:
        b = min(a + on, s[-1])
        u = np.linspace(a, b, 6)
        out.append((np.stack([np.interp(u, s, P[:, 0]), np.interp(u, s, P[:, 1])], 1), col, w))
        a = b + off
    return out


def tri_frame(c, w, h, pad=0.04):
    from combkit import rps_forms as F
    return fit(F.V_UNIT, c, w, h, pad)


def tri_outline(col, w=1.6):
    from combkit import rps_forms as F
    return (F.V_UNIT, col, w, True)


def vertex_labels(fr, V, names, col, size=22, push=0.28):
    """頂點 V（畫框數學座標）往外推 push（畫面單位）放字。"""
    V = np.asarray(V, float)
    c = V.mean(0)
    out = []
    for v, nm in zip(V, names):
        d = v - c
        d = d / np.linalg.norm(d)
        q = fr.to(v[None])[0] + push * d
        out.append(tex(nm, q, col, size))
    return out


def axis_items(xr, yr, col, w=1.2, xt=(), yt=(), tick=0.0):
    """畫框數學座標的軸：xr = (x0, x1, y 位置)、yr = (y0, y1, x 位置)；xt、yt：刻度位置；tick：刻度長（數學座標）。"""
    it = [(np.array([[xr[0], xr[2]], [xr[1], xr[2]]]), col, w), (np.array([[yr[2], yr[0]], [yr[2], yr[1]]]), col, w)]
    for x in xt:
        it.append((np.array([[x, xr[2]], [x, xr[2] - tick[0] if isinstance(tick, tuple) else xr[2] - tick]]), col, w))
    for y in yt:
        it.append((np.array([[yr[2], y], [yr[2] - (tick[1] if isinstance(tick, tuple) else tick), y]]), col, w))
    return it


class RpsPlate(EtuPlate):
    pass
