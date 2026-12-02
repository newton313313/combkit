"""
ising_art.py —— 二維 Ising 模型（isingart）的畫法：純色底、無光暈。

    spin_rgb(S, up, down)         ±1 的自旋陣列 → RGB（給 cells 用）
    cluster_rgb(lab, S, cols, bg) FK 叢集上色：最大的叢集一色，其他依編號雜湊到調色盤，很小的叢集變淡
    dual_walls(S)                 相鄰自旋不同的對偶邊（疇壁）的線段與所屬的輪廓編號
    IsingPlate                    沿用 DesignPlate
    PAL 新增 MAGNET、FROST、KILN、SLEET

數學在 combkit/ising_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.design_art import *  # noqa: F401,F403   （含 design_art 以前的調色盤與畫法）
from combkit.draw.design_art import DesignPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "MAGNET": _flat("#0D1117", "#EDEFF2", ["#EDEFF2", "#FF6B6B", "#4ECDC4", "#FFD93D", "#6C9BD2", "#C77DFF", "#F4A261"], False),
    "FROST":  _flat("#F3F6F9", "#1C2430", ["#1C2430", "#E63946", "#457B9D", "#F4A261", "#2A9D8F", "#8338EC", "#E76F51"]),
    "KILN":  _flat("#160F0C", "#F6EDE4", ["#F6EDE4", "#FF7A45", "#3FA7D6", "#FAD02C", "#7BC67E", "#B892FF", "#E85D75"], False),
    "SLEET":  _flat("#F1F1EE", "#22252B", ["#22252B", "#C1121F", "#1D70A2", "#D98E04", "#2D6A4F", "#6A4C93", "#E07A5F"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def spin_rgb(S, up, down):
    return np.where(np.asarray(S)[..., None] > 0, np.array(hexrgb(up), float), np.array(hexrgb(down), float))


def cluster_rgb(lab, S, cols, bg, small=4):
    lab = np.asarray(lab)
    ids, inv, cnt = np.unique(lab, return_inverse=True, return_counts=True)
    inv = inv.reshape(lab.shape)
    big = int(np.argmax(cnt))
    C = np.array([hexrgb(c) for c in cols], float)
    h = (ids * 2654435761) % len(cols)
    out = C[h[inv]]
    sz = cnt[inv]
    fade = np.array(hexrgb(bg), float)
    out = np.where((sz < small)[..., None], out * 0.25 + fade * 0.75, out)
    out[inv == big] = np.array(hexrgb(cols[0]), float)
    return out


def dual_walls(S):
    """回傳疇壁的線段（格點座標，格子 (i, j) 佔 [j, j+1] × [L−1−i, L−i]）與每條線段所屬的連通輪廓編號、輪廓長度。"""
    S = np.asarray(S)
    L = S.shape[0]
    segs = []
    # 垂直的牆：(i, j) 和 (i, j+1) 不同 → x = j + 1，y 由 L−1−i 到 L−i
    I, J = np.nonzero(S != np.roll(S, -1, 1))
    for i, j in zip(I, J):
        segs.append(((j + 1, L - 1 - i), (j + 1, L - i)))
    I, J = np.nonzero(S != np.roll(S, -1, 0))
    for i, j in zip(I, J):
        segs.append(((j, L - 1 - i), (j + 1, L - 1 - i)))
    # 以端點把線段連成輪廓
    parent = list(range(len(segs)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    ends = {}
    for k, (p, q) in enumerate(segs):
        for e in (p, q):
            key = (e[0] % L, e[1] % L)
            if key in ends:
                ra, rb = find(k), find(ends[key])
                if ra != rb:
                    parent[ra] = rb
            else:
                ends[key] = k
    root = np.array([find(k) for k in range(len(segs))])
    _, cid, size = np.unique(root, return_inverse=True, return_counts=True)
    return segs, cid, size[cid]


class IsingPlate(DesignPlate):
    pass
