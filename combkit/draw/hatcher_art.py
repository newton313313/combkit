# 由 combkit/tools/sync_from_etudiant_art.py 從 art/hatcherart 的 codes/hatcher_art.py 複製；請改那份再同步。
"""
hatcher_art.py —— hatcherart（etudiant／hatcher_ch01：Hatcher 第 0–1 章）的畫法：純色底、細線、無光暈。

    HatcherPlate                       沿用 EtuPlate（標題 BD Plakatbau、右下 sub_tex；paths、field 等都在）
    PAL 新增 HAT_SLATE（深，墨綠黑板）、HAT_INDIGO（深，靛藍）、HAT_VELLUM（淺，羊皮紙）、HAT_FROST（淺，霜白）
    over_under(curves, bg, halo, chunk, lo)
        3D 曲線（已投影成 (x, y, 深度)）的上下穿越：切成短段，依深度由遠到近排；每段先畫底色的「光暈」再畫線，
        線多畫前後各一小段蓋掉自己的光暈（接縫不留缺口）。curves = [(Q (n, 3), 顏色, 線寬, 閉合)]；回傳 paths() 的 items。
        lo：最遠處的顏色往底色混到剩 lo（0 = 不混）。
    shade(col, bg, u, lo)              依深度 u ∈ [0, 1]（1 = 最近）往底色混
    disk_geo(z1, z2, m)                Poincaré 圓盤裡 z1 到 z2 的測地線（先用 Möbius 把 z1 送到 0，直線再送回去）
    arrow_head(p, d, size)             折線用的小箭頭（三角形的三個頂點，給 polys）
    cycle_tex(perm)                    置換（0 起算的 tuple）→ 輪換記號 (1\\,2)（1 起算；恆等 = \\mathrm{id}）

數學在 hatcher_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.etu_art import *  # noqa: F401,F403
from combkit.draw.etu_art import EtuPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "HAT_SLATE":  _flat("#12201B", "#EEEBDD", ["#EEEBDD", "#F2665C", "#59A5D8", "#F4C152", "#A393EB", "#7DD181", "#E5739D"], False),
    "HAT_INDIGO": _flat("#151733", "#ECE8F5", ["#ECE8F5", "#FFB04F", "#5FD3C6", "#FF6F8E", "#B9E36D", "#9EA8FF", "#F6DA72"], False),
    "HAT_VELLUM": _flat("#F3EEE2", "#24201B", ["#24201B", "#C0462F", "#2C6B91", "#D29A2B", "#4C7D46", "#7B4E8F", "#5F7E87"]),
    "HAT_FROST":  _flat("#E8EEF1", "#1A2733", ["#1A2733", "#CF563F", "#287F79", "#DFA035", "#3A63A6", "#8A5AA6", "#5E8A4F"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def shade(col, bg, u, lo=0.35):
    return lerp_hex(bg, col, lo + (1 - lo) * float(np.clip(u, 0, 1)))


def over_under(curves, bg, halo=3.0, chunk=5, lo=0.0, dmin=None, dmax=None):
    """curves = [(Q (n, 3)＝(x, y, 深度), 顏色, 線寬[, 閉合=True])] → paths() 的 items（遠的先畫）。"""
    segs = []
    allz = np.concatenate([np.asarray(c[0], float)[:, 2] for c in curves])
    d0 = allz.min() if dmin is None else dmin
    d1 = allz.max() if dmax is None else dmax
    for c in curves:
        Q, col, w = np.asarray(c[0], float), c[1], c[2]
        closed = c[3] if len(c) > 3 else True
        if closed:
            Q = np.r_[Q, Q[:1]]
        n = len(Q) - 1
        for a in range(0, n, chunk):
            b = min(a + chunk, n)
            d = Q[a:b + 1, 2].mean()
            lo_i, hi_i = max(a - 1, 0), min(b + 1, n)
            if closed:
                idx = np.arange(a - 1, b + 2) % n
                ext = Q[idx, :2]
            else:
                ext = Q[lo_i:hi_i + 1, :2]
            u = (d - d0) / max(d1 - d0, 1e-12)
            segs.append((d, Q[a:b + 1, :2], ext, shade(col, bg, u, 1 - lo) if lo else col, w))
    segs.sort(key=lambda s: s[0])
    items = []
    for d, core, ext, col, w in segs:
        if halo > 0:
            items.append((core, bg, w + 2 * halo))
        items.append((ext, col, w))
    return items


def disk_geo(z1, z2, m=40):
    z1, z2 = complex(z1), complex(z2)
    w2 = (z2 - z1) / (1 - np.conj(z1) * z2)
    w = np.linspace(0, 1, m) * w2
    z = (w + z1) / (1 + np.conj(z1) * w)
    return np.c_[z.real, z.imag]


def arrow_head(p, d, size):
    p, d = np.asarray(p, float), np.asarray(d, float)
    d = d / max(np.linalg.norm(d), 1e-12)
    n = np.array([-d[1], d[0]])
    return np.array([p + d * size, p - d * size * 0.6 + n * size * 0.55, p - d * size * 0.6 - n * size * 0.55])


def cycle_tex(perm):
    perm = tuple(perm)
    seen, cyc = set(), []
    for i in range(len(perm)):
        if i in seen or perm[i] == i:
            seen.add(i)
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j + 1)
            j = perm[j]
        cyc.append(c)
    if not cyc:
        return r"\mathrm{id}"
    return "".join("(" + r"\,".join(str(x) for x in c) + ")" for c in cyc)


class HatcherPlate(EtuPlate):
    pass
