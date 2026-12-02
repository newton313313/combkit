"""
perm_art.py —— 排列多面體的平面藝術（permart）：凸多面體、鋪磚、走法畫成平面色塊與細線；純色底、無光暈。

    PermPlate                  ring_art.RingPlate 的子類別（image、cache 照用）；chaos_art 的 rgb_png 等也一併帶進來
    flat2(P3, R, c, s)         3 維點 → 畫面座標：旋轉 R、正交投影（丟掉 z）、乘 s、移到 c
    solid_faces(P3, faces, R, c, s, color_of, ...)   凸多面體朝向觀者的面（法向量轉完 z > 0），依 color_of(面編號) 上色
    shade(col, nz, bg, k)      依面朝向觀者的程度 nz ∈ [0, 1] 往 bg 混，分 k 階（平面的立體感）
    seg(a, b, color, width)    兩點一條線（2 維座標）
    polyline(P, color, width, closed)
    PAL 新增 PLUM、SLATE、CORAL

數學在 combkit/perm_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.chaos_art import *  # noqa: F401,F403   （含 ring_art、catalan_art 的調色盤，以及 FOREST、PAPER、ABYSS）
from combkit.draw.ring_art import RingPlate, _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "PLUM":  _flat("#2B1B2E", "#F3E9DC", ["#F3E9DC", "#E9B44C", "#9B2335", "#50A2A7", "#E4D6A7", "#7A4E7E", "#D9825B"], False),
    "SLATE": _flat("#DCE1E3", "#1F2933", ["#1F2933", "#D64933", "#3E7CB1", "#F2B134", "#5C946E", "#8E6C8A", "#E8C1A0"]),
    "CORAL": _flat("#FBE8DA", "#2D2A32", ["#2D2A32", "#EE6C4D", "#3D5A80", "#F7B32B", "#98C1D9", "#5B8E7D", "#B56576"]),
})


def flat2(P3, R, c=(0.0, 0.0), s=1.0):
    Q = np.asarray(P3, float) @ np.asarray(R).T
    return Q[..., :2] * s + np.asarray(c)[:2]


def shade(col, nz, bg, k=4, depth=0.55):
    """nz = 1 正對觀者（原色），nz → 0 斜到看不見（往 bg 混 depth）；分 k 階。"""
    t = (1 - np.clip(nz, 0, 1)) * depth
    t = np.round(t * k) / k
    return lerp_hex(col, bg, float(t))


def solid_faces(P3, faces, R, c, s, color_of, line=None, sw=0.0, back=False, opacity=1.0):
    """faces：perm_forms.hull_faces 的輸出。back=True 時只畫背面（給線框的後半用）。回傳 [(面編號, Polygon)]，由遠到近。"""
    P3 = np.asarray(P3, float)
    Q = P3 @ np.asarray(R).T
    out = []
    for f, (idx, nrm) in enumerate(faces):
        nz = (np.asarray(R) @ nrm)[2]
        if (nz <= 1e-9) != back:
            continue
        pts = Q[idx][:, :2] * s + np.asarray(c)[:2]
        col = color_of(f, nz)
        p = Polygon(*to3(pts)).set_fill(col, opacity)
        p.set_stroke(line, sw) if (line and sw) else p.set_stroke(width=0)
        out.append((float(Q[idx][:, 2].mean()), f, p))
    out.sort(key=lambda t: t[0])
    return [(f, p) for _, f, p in out]


def seg(a, b, color, width=2.0, opacity=1.0):
    return Line([a[0], a[1], 0], [b[0], b[1], 0]).set_stroke(color, width, opacity)


def polyline(P, color, width=2.0, closed=False, opacity=1.0):
    m = VMobject().set_points_as_corners(to3(np.asarray(P, float)))
    if closed:
        m.close_path()
    return m.set_stroke(color, width, opacity).set_fill(opacity=0)


class PermPlate(RingPlate):
    pass
