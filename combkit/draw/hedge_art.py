"""
hedge_art.py —— Chern–Simons 刺蝟（hedgeart）的畫法：有正負號的密度色階、刺（箭頭）、會互相遮住的管子；純色底、無光暈。

    signed_bands(F, scale, L, gamma)      有號的值 → −L…L 階（|F|/scale 先取 gamma 次方，再分 L 階；0 附近是中間那階）
    arrow(tail, vec, color, width, head)  一根刺：細線加三角形箭頭
    tube_splat(ras, P3, R, s, c, rgb, w, rim, rim_rgb, shade)
                                          3 維閉曲線畫成管子：每個點在畫面上蓋一個圓盤（深度 = 點的深度 + 圓頂），
                                          外圈是 rim 像素寬的底色邊（前面的管子會在後面的管子上切出缺口）；
                                          ras 是 geo_art.Raster（z-buffer），w、rim 用 4K 像素
    HedgePlate                            沿用 ShufflePlate（raster、cells、curve）
    PAL 新增 QUILL、VELLUM、AURORA

數學在 combkit/hedge_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.shuffle_art import *  # noqa: F401,F403   （含 neuro_art 以前的調色盤與畫法、geo_art 的 Raster）
from combkit.draw.shuffle_art import ShufflePlate
from combkit.draw.geo_art import Raster, project, view, PPU  # noqa: F401
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "QUILL":  _flat("#1D1A16", "#F0E6D6", ["#F0E6D6", "#E8A33D", "#C8553D", "#5FA8A0", "#8FB339", "#9C7CC1", "#E56B6F"], False),
    "VELLUM": _flat("#F2EEE3", "#20232A", ["#20232A", "#C0392B", "#2C6E91", "#E0A030", "#4F9D69", "#8E5C9E", "#D98673"]),
    "AURORA": _flat("#0C1424", "#E6EEF5", ["#E6EEF5", "#7FDBDA", "#F79F79", "#B8F2A1", "#C792EA", "#F6D365", "#5DA9E9"], False),
})


def signed_bands(F, scale, L, gamma=0.5):
    F = np.asarray(F, float)
    u = np.clip(np.abs(F) / scale, 0, 1) ** gamma
    k = np.ceil(u * L - 1e-9).astype(int)
    return np.sign(F).astype(int) * np.clip(k, 0, L)


def arrow(tail, vec, color, width=2.0, head=0.07, opacity=1.0):
    tail, vec = np.asarray(tail, float), np.asarray(vec, float)
    L = float(np.hypot(*vec))
    g = VGroup()
    if L < 1e-6:
        return g
    u = vec / L
    nrm = np.array([-u[1], u[0]])
    hl = min(head, 0.45 * L)
    tip = tail + vec
    base = tip - u * hl
    g.add(polyline(np.array([tail, base]), color, width, opacity=opacity))
    tri = np.array([tip, base + nrm * hl * 0.55, base - nrm * hl * 0.55])
    g.add(Polygon(*[[a, b, 0] for a, b in tri]).set_fill(color, opacity).set_stroke(width=0))
    return g


def _disc(rad):
    k = int(np.ceil(rad))
    dy, dx = np.mgrid[-k:k + 1, -k:k + 1]
    m = dx * dx + dy * dy <= rad * rad
    return dx[m].astype(float), dy[m].astype(float)


def tube_splat(ras, P3, R, s, c, rgb, w=5.0, rim=2.5, rim_rgb=(0, 0, 0), shade=0.35, closed=True):
    """w、rim：4K 像素（Raster 的超取樣會自動換算）。P3：(m, 3)；rgb：核心顏色（3,）。"""
    P3 = np.asarray(P3, float)
    if closed:
        P3 = np.vstack([P3, P3[:1]])
    sx, sy, z = project(P3, R, s, c)
    k = ras.k
    seg = np.hypot(np.diff(sx), np.diff(sy)) * k
    m = np.maximum(np.ceil(seg / 0.7).astype(int), 1)                     # 每 0.7 個超取樣像素一點
    t = np.concatenate([np.arange(mm) / mm + i for i, mm in enumerate(m)] + [[len(sx) - 1.0]])
    idx = np.arange(len(sx))
    SX, SY, Z = np.interp(t, idx, sx), np.interp(t, idx, sy), np.interp(t, idx, z)
    ss = ras.ss
    Wc, Wr = w * ss, (w + rim) * ss
    dx, dy = _disc(Wr)
    d2 = (dx * dx + dy * dy) / (Wr * Wr)
    dome = np.sqrt(np.clip(1 - d2, 0, 1)) * Wr / k                         # 圓頂的高度（場景單位）
    core = dx * dx + dy * dy <= Wc * Wc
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


class HedgePlate(ShufflePlate):
    pass
