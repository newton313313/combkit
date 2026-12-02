"""
braid_art.py —— 辮與結（braidart）的畫法：辮子與結畫成有缺口的平面緞帶（上股的外圈是底色，切開下股）、
空間曲線畫成管子、多項式的根畫成點；純色底、無光暈。

    tube(ras, P3, R, s, c, rgb, w, rim, rim_rgb, shade, closed, rim_drop)
                                     空間曲線畫成管子（hedge_art.tube_splat 的改版：外圈的深度再降 rim_drop，
                                     只切開真正在後面的管子，不切到同一條管子相鄰的段落）
    ribbon(ras, P, rgb, w, rim, rim_rgb, shade, closed, rim_drop)
                                     一段折線（場景座標 x、y 與深度 z）畫成緞帶：沿用 hedge_art.tube_splat（R = I、s = 1）；
                                     深度大的在上，外圈 rim 像素寬是 rim_rgb（上股切開下股的缺口）；shade = 0 是平塗
    dots(ras, x, y, z, rgbs, rad)    很多個小圓點（4K 像素半徑 rad），z 大的蓋在上面
    seifert_rgb(X, Y, w, c, r_out, dr, tones, front, back, bg, frac)
                                     閉合辮子的 Seifert 曲面（俯視）：n 個疊起來的圓盤（由外往內一層層蓋上去，tones[k] 是第 k 個），
                                     每個交叉是一條扭半圈的帶子：交叉前後的兩個三角形一個是正面 front、一個是背面 back（依交叉的正負）
    BraidPlate                       沿用 SandPlate；ras_panel(name, box, build)：Raster 的快取（build(ras) 只在快取不存在時呼叫）
    PAL 新增 LOOM、LINEN、TWILL、SILK

數學在 combkit/braid_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.sand_art import *  # noqa: F401,F403   （含 hedge_art 以前的調色盤與畫法、geo_art 的 Raster）
from combkit.draw.sand_art import SandPlate
from combkit.draw.hedge_art import tube_splat, _disc
from combkit.draw.geo_art import Raster, project
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak
from combkit import braid_forms as _bf

_ak.PAL.update({
    "LOOM":  _flat("#1B1714", "#EFE6D8", ["#EFE6D8", "#C8473D", "#4A7BC4", "#E8A93B", "#7FA37A", "#A479B0", "#3E9C9A"], False),
    "LINEN": _flat("#F3EEE4", "#262321", ["#262321", "#B23A48", "#2F5D8C", "#E09F3E", "#4E8B6E", "#7B5EA7", "#C46E54"]),
    "TWILL": _flat("#101828", "#E9EEF4", ["#E9EEF4", "#F28F3B", "#56B4D3", "#F6D55C", "#ED553B", "#9BC59D", "#C49BBB"], False),
    "SILK":  _flat("#FAF3EC", "#2A2433", ["#2A2433", "#D1495B", "#00798C", "#EDAE49", "#30638E", "#8E7DBE", "#66A182"]),
})

_I3 = np.eye(3)


def tube(ras, P3, R, s, c, rgb, w=5.0, rim=2.5, rim_rgb=(0, 0, 0), shade=0.35, closed=True, rim_drop=0.12):
    """hedge_art.tube_splat 的改版：外圈（rim）的深度再降 rim_drop（場景單位），
    所以外圈只切開深度差超過 rim_drop 的東西（真正的交叉），不會切到同一條管子相鄰的段落。"""
    P3 = np.asarray(P3, float)
    if closed:
        P3 = np.vstack([P3, P3[:1]])
    sx, sy, z = project(P3, R, s, c)
    k = ras.k
    seg = np.hypot(np.diff(sx), np.diff(sy)) * k
    m = np.maximum(np.ceil(seg / 0.7).astype(int), 1)
    t = np.concatenate([np.arange(mm) / mm + i for i, mm in enumerate(m)] + [[len(sx) - 1.0]])
    idx = np.arange(len(sx))
    SX, SY, Z = np.interp(t, idx, sx), np.interp(t, idx, sy), np.interp(t, idx, z)
    ss = ras.ss
    Wc, Wr = w * ss, (w + rim) * ss
    dx, dy = _disc(Wr)
    d2 = (dx * dx + dy * dy) / (Wr * Wr)
    core = dx * dx + dy * dy <= Wc * Wc
    dome = np.sqrt(np.clip(1 - d2, 0, 1)) * Wr / k - np.where(core, 0.0, rim_drop)
    rgb = np.asarray(rgb, np.float32)
    rim_rgb = np.asarray(rim_rgb, np.float32)
    dc = np.sqrt(dx * dx + dy * dy) / max(Wc, 1e-9)
    col = np.where(core[:, None], rgb[None, :] * (1 - shade * np.clip(dc, 0, 1)[:, None] ** 2), rim_rgb[None, :])
    off = len(dx)
    chunk = max(1, 1_500_000 // off)
    for a in range(0, len(SX), chunk):
        b = min(a + chunk, len(SX))
        X = (SX[a:b, None] + dx[None, :] / k).ravel()
        Y = (SY[a:b, None] - dy[None, :] / k).ravel()
        Zs = (Z[a:b, None] + dome[None, :]).ravel()
        C = np.broadcast_to(col[None], (b - a, off, 3)).reshape(-1, 3)
        ras.splat(X, Y, Zs, lambda where, C=C: C[where])


def ribbon(ras, P, rgb, w=5.0, rim=3.0, rim_rgb=(0, 0, 0), shade=0.0, closed=False, rim_drop=0.03):
    """平面緞帶：交叉處上下差 2h（h 約 0.06），所以 rim_drop 取小一點。"""
    tube(ras, P, _I3, 1.0, (0.0, 0.0), rgb, w, rim, rim_rgb, shade, closed, rim_drop)


def dots(ras, x, y, z, rgbs, rad=3.0):
    x, y, z = (np.asarray(v, float).ravel() for v in (x, y, z))
    rgbs = np.asarray(rgbs, np.float32).reshape(-1, 3)
    k = ras.k
    dx, dy = _disc(rad * ras.ss)
    off = len(dx)
    chunk = max(1, 2_000_000 // off)
    for a in range(0, len(x), chunk):
        b = min(a + chunk, len(x))
        X = (x[a:b, None] + dx[None, :] / k).ravel()
        Y = (y[a:b, None] - dy[None, :] / k).ravel()
        Z = np.repeat(z[a:b], off)
        C = np.repeat(rgbs[a:b], off, 0)
        ras.splat(X, Y, Z, lambda where, C=C: C[where])


def seifert_rgb(X, Y, w, c, r_out, dr, tones, front, back, bg, frac=1.0):
    """X、Y：像素中心的場景座標。w：辮子字詞（不壓縮欄，每個交叉一欄）。frac：交叉只占欄的中間這一段
    （和 braid_forms.braid_curves(…, pack=False, frac=frac) 畫出來的邊界相同）。"""
    n = _bf.strands(w)
    T = len(w)
    px, py = X - c[0], Y - c[1]
    r = np.hypot(px, py)
    th = np.mod(np.arctan2(py, px), 2 * np.pi)
    xl = th / (2 * np.pi) * T                       # 版面的 x（欄）
    yl = 1 + (r_out - r) / dr                       # 版面的 y（位置，1 在最外圈）
    out = np.empty(X.shape + (3,), float)
    out[:] = hexrgb(bg)
    # 圓盤：看得到的是包含這個點的最內層圓盤 k（半徑 r_out − (k − 1)dr ≥ r）
    k = np.floor(yl).astype(int)                    # r 落在第 k 圈與第 k+1 圈之間 → 看到第 k 個圓盤
    k = np.clip(k, 1, n)
    inside = yl >= 1.0                              # 最外圈（位置 1）之內
    tone = np.array([hexrgb(t) for t in tones], float)
    out[inside] = tone[(k[inside] - 1) % len(tone)]
    # 帶子：第 t 欄的交叉在位置 a、a+1 之間
    t = np.floor(xl).astype(int) % T
    s0 = xl - np.floor(xl)
    s = (s0 - (1 - frac) / 2) / frac
    live = (s >= 0) & (s <= 1)
    s = np.clip(s, 0, 1)
    ss = 0.5 - 0.5 * np.cos(np.pi * s)
    W = np.array(w)
    a = np.abs(W)[t]
    sg = np.sign(W)[t]
    y1 = a + ss
    y2 = a + 1 - ss
    band = live & (yl >= np.minimum(y1, y2)) & (yl <= np.maximum(y1, y2))
    first = s < 0.5
    show_front = np.where(sg > 0, ~first, first)
    out[band & show_front] = hexrgb(front)
    out[band & ~show_front] = hexrgb(back)
    return out


class BraidPlate(SandPlate):
    def ras_panel(self, name, box, build, ss=2):
        path = self.cache(f"{name}_{self.KEY}")
        ras = Raster(box, self.P["bg"][0], ss=ss)
        if not path.exists():
            build(ras)
            ras.save(path)
        self.add(ras.mob(self, path))
        return ras
