# 由 combkit/tools/sync_from_etudiant_art.py 從 art/kacart 的 codes/kac_art.py 複製；請改那份再同步。
"""
kac_art.py —— kacart（醉漢與電報）的畫法：純色底、無光暈。

    KacPlate                         沿用 combkit.draw.etu_art.EtuPlate（paths、field、pil、caption 用 BD Plakatbau）；
        R、L、CONE、HEAT、WAVE、GOOD    調色盤的角色：往右（F⁺／ρ⁺）、往左、光錐與碰撞、熱方程、波動方程、第六色
        ink、bg、faint(t)            文字色、底色、底色和文字色之間的灰階
        ridges(fr, name, rows, depth) 山脊線（後面的先畫，每條先用底色填滿下方再描線，前面的會遮住後面的）
    dir_items(xy, signs, cR, cL, w)  一條路徑依方向切段上色（+1 用 cR、−1 用 cL）
    dashed(P, on, off)               折線切成虛線段（畫框座標的長度）
    seq_rgb(F, stops, lim, gamma)    非負場 → 色彩（F/lim 的 gamma 次方）
    signed_rgb(F, lim, neg, pos, mid, gamma)   有正負的場 → 色彩（負的往 neg、正的往 pos，0 是 mid）
    PAL 新增 KAC_BRASS、KAC_CABLE（深）、KAC_TAPE、KAC_FOG（淺）；c[1..6] 的角色在四個調色盤裡相同

數學在 kac_forms.py。需要 manimlib 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]；stills.py 已處理）。
"""
import sys

import numpy as np

from pathlib import Path
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit.draw.etu_art import *          # noqa: E402,F401,F403
from combkit.draw.etu_art import EtuPlate   # noqa: E402
from combkit.draw.ring_art import _flat      # noqa: E402
from combkit.draw import art_kit as _ak      # noqa: E402

#                      底色        文字色      [文字, 往右, 往左, 光錐/碰撞, 熱方程, 波動, 第六色]
_NEW = {
    "KAC_BRASS": _flat("#14181F", "#EDE6D6", ["#EDE6D6", "#F2A541", "#3FB8AF", "#E4572E", "#B39DDB", "#8FB8DE", "#A7C957"], False),
    "KAC_CABLE": _flat("#1B1426", "#F3EADF", ["#F3EADF", "#FFB454", "#5ED1C4", "#FF6B5E", "#C7A8FF", "#8EC5FC", "#B5E48C"], False),
    "KAC_TAPE":  _flat("#F3ECDC", "#26211B", ["#26211B", "#C46A12", "#167A73", "#C2372B", "#6E54A3", "#2F6496", "#55833A"]),
    "KAC_FOG":   _flat("#E5EBEE", "#1B2531", ["#1B2531", "#C2700F", "#1C7F78", "#CC3B2E", "#7454A8", "#2E62A0", "#4F8540"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def dir_items(xy, signs, cR, cL, w):
    """xy：(n + 1, 2) 的路徑；signs：(n,) 每一段的方向 ±1。相同方向的連續段合成一條。"""
    xy = np.asarray(xy, float)
    s = np.asarray(signs)
    out, i = [], 0
    for j in range(1, len(s) + 1):
        if j == len(s) or s[j] != s[i]:
            out.append((xy[i:j + 1], cR if s[i] > 0 else cL, w))
            i = j
    return out


def dashed(P, on=0.25, off=0.18):
    P = np.asarray(P, float)
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    out, s = [], 0.0
    while s < seg[-1]:
        e = min(s + on, seg[-1])
        u = np.linspace(s, e, 6)
        out.append(np.c_[np.interp(u, seg, P[:, 0]), np.interp(u, seg, P[:, 1])])
        s = e + off
    return out


def seq_rgb(F, stops, lim=None, gamma=1.0):
    F = np.clip(np.asarray(F, float), 0, None)
    lim = np.nanmax(F) if lim is None else lim
    return colorize((F / lim) ** gamma, stops, 0.0, 1.0)


def signed_rgb(F, lim, neg, pos, mid, gamma=0.6):
    """neg、pos：色標串（從 mid 往外），mid：0 的顏色。"""
    F = np.asarray(F, float)
    u = np.clip(np.abs(F) / lim, 0, 1) ** gamma
    a = colorize(u, [mid] + list(pos), 0.0, 1.0).astype(float)
    b = colorize(u, [mid] + list(neg), 0.0, 1.0).astype(float)
    return np.where((F >= 0)[..., None], a, b).round().astype(np.uint8)


class KacPlate(EtuPlate):
    KEY = "v1"

    @property
    def ink(self):
        return self.P["ink"]

    @property
    def bg(self):
        return self.P["bg"][0]

    def faint(self, t):
        return lerp_hex(self.bg, self.ink, t)

    R = property(lambda self: self.C(1))
    L = property(lambda self: self.C(2))
    CONE = property(lambda self: self.C(3))
    HEAT = property(lambda self: self.C(4))
    WAVE = property(lambda self: self.C(5))
    GOOD = property(lambda self: self.C(6))

    def ridges(self, fr, name, rows, depth=10.0, under=()):
        """rows（後 → 前）= [(點 (n, 2), 線色, 線寬, 底線 y)]；每條先把它和 底線 − depth 之間填成底色。
        under = 先畫的折線（格式同 paths 的 items）。"""
        bg = tuple(int(v) for v in hexrgb(self.bg))

        def draw(img, dr, to_px, ss):
            for P, col, w in under:
                X, Y = to_px(np.asarray(P)[:, 0], np.asarray(P)[:, 1])
                dr.line(list(zip(X.tolist(), Y.tolist())), fill=tuple(int(v) for v in hexrgb(col)), width=max(1, int(round(w * ss))), joint="curve")
            for P, col, w, base in rows:
                P = np.asarray(P, float)
                poly = np.r_[P, [[P[-1, 0], base - depth], [P[0, 0], base - depth]]]
                X, Y = to_px(poly[:, 0], poly[:, 1])
                dr.polygon(list(zip(X.tolist(), Y.tolist())), fill=bg)
                X, Y = to_px(P[:, 0], P[:, 1])
                dr.line(list(zip(X.tolist(), Y.tolist())), fill=tuple(int(v) for v in hexrgb(col)), width=max(1, int(round(w * ss))), joint="curve")
        self.pil(fr, name, draw)
