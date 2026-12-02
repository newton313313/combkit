"""
geo_art.py —— 測地線之花（geoart）的畫法：曲面畫成 z-buffer 點陣（4K、超取樣、依朝向分階變淡），
測地線用向量細線疊在上面，只畫沒被擋住的段；純色底、無光暈。

    Raster(box, bg, ss=2)            畫面上一塊長方形（場景座標 x0, y0, x1, y1）的 4K 點陣，ss 倍超取樣
        .splat(sx, sy, z, color_of)  點雲 → z-buffer（z 大的在前）；color_of(索引) 只替留下的點算顏色
        .centers()                   超取樣像素中心的場景座標 (X, Y)
        .paint(mask, rgb, z=None)    逐像素上色（球面、圓盤直接算每個像素）
        .load(path, key)、.save(path, key)   點陣與 z-buffer 的快取（key 不同就重算）
        .mob(plate, path)            放進畫面的 ImageMobject
        .visible(sx, sy, z, tol)     向量線的每個點有沒有被擋住
    splat_surface(ras, X, ur, vr, R, s, c, color_of)   參數曲面 X(u, v) 取樣到點陣；color_of(U, V, nz, P) → (m, 3)
    sphere_hits(ras, R, s, c)        單位球的每個像素：(mask, 世界座標, nz)
    disk_points(ras, c, s)           Poincaré 圓盤的每個像素：(mask, 複數 z)
    runs(ras, P3, R, s, c, tol)      ℝ³ 曲線 → 看得見的段（場景座標折線的 list）
    shade_rgb(base, nz, toward, k, depth)   依 |nz| 分 k 階往 toward 混
    rgbs(hexes)、mix(a, b, t)        顏色陣列
    view(az, el)                     繞 z 轉 az、再往前傾 el 的旋轉矩陣（列 = 畫面的 x, y, 深度）
    mask_outside(plate, x0, y0, x1, y1)   框外蓋上底色（磚面平移的副本超出框的部分）
    PAL 新增 INDIGO、SAND、OLIVE

數學在 combkit/geo_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import json

import numpy as np
from PIL import Image

from combkit.draw.perm_art import *  # noqa: F401,F403   （含 chaos_art、ring_art、catalan_art 的調色盤與畫法）
from combkit.draw.ring_art import _flat, W4K
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "INDIGO": _flat("#141B3C", "#F1E9DA", ["#F1E9DA", "#F2A65A", "#E85D75", "#56CBF9", "#A3D9B1", "#7D70BA", "#FFD166"], False),
    "SAND":   _flat("#EFE3C8", "#2B2118", ["#2B2118", "#C2452D", "#2F6690", "#E0A100", "#5B8E7D", "#8E5572", "#D97D54"]),
    "OLIVE":  _flat("#23261A", "#EEE8D5", ["#EEE8D5", "#D9A441", "#8FB339", "#E07A5F", "#6FA8DC", "#B5838D", "#F2CC8F"], False),
})

PPU = W4K / FW                     # 4K 每個場景單位的像素數


def rgbs(hexes):
    return np.array([hexrgb(h) for h in hexes], np.float32)


def mix(a, b, t):
    a, b = np.asarray(a, np.float32), np.asarray(b, np.float32)
    return a + (b - a) * np.asarray(t, np.float32)[..., None] if np.ndim(t) else a + (b - a) * t


def shade_rgb(base, nz, toward, k=4, depth=0.5):
    t = np.round((1 - np.clip(np.abs(nz), 0, 1)) * depth * k) / k
    return mix(base, np.broadcast_to(np.asarray(toward, np.float32), np.shape(base)), t)


def view(az, el):
    """先繞 z 軸轉 −az，再繞 x 軸轉 −(π/2 − el)：el = 0 從側面看、el = π/2 從正上方看。列是畫面的 x、y、深度（朝觀者為正）。"""
    ca, sa = np.cos(az), np.sin(az)
    Rz = np.array([[ca, sa, 0], [-sa, ca, 0], [0, 0, 1]])
    t = np.pi / 2 - el
    ct, st = np.cos(t), np.sin(t)
    Rx = np.array([[1, 0, 0], [0, ct, st], [0, -st, ct]])
    return Rx @ Rz


class Raster:
    def __init__(self, box, bg, ss=2):
        self.box = tuple(float(q) for q in box)
        x0, y0, x1, y1 = self.box
        self.ss = int(ss)
        self.W, self.H = int(round((x1 - x0) * PPU)), int(round((y1 - y0) * PPU))
        self.Wn, self.Hn = self.W * self.ss, self.H * self.ss
        self.k = self.Wn / (x1 - x0)
        self.bg = hexrgb(bg).astype(np.float32)
        self.rgb = np.empty((self.Hn, self.Wn, 3), np.float32)
        self.rgb[:] = self.bg
        self.z = np.full((self.Hn, self.Wn), -np.inf, np.float32)
        self._zb = None

    # ---------------------------------------------------------------- 點雲
    def index(self, sx, sy):
        x0, y0, x1, y1 = self.box
        col = np.floor((np.asarray(sx) - x0) * self.k).astype(np.int64)
        row = np.floor((y1 - np.asarray(sy)) * self.k).astype(np.int64)
        ok = (col >= 0) & (col < self.Wn) & (row >= 0) & (row < self.Hn)
        return row, col, ok

    def splat(self, sx, sy, z, color_of):
        row, col, ok = self.index(sx, sy)
        where = np.nonzero(ok.ravel())[0]
        if len(where) == 0:
            return
        idx = (row.ravel() * self.Wn + col.ravel())[where]
        zz = np.asarray(z, np.float32).ravel()[where]
        order = np.lexsort((-zz, idx))
        ids = idx[order]
        first = np.ones(len(ids), bool)
        first[1:] = ids[1:] != ids[:-1]
        sel = order[first]
        I, Z = idx[sel], zz[sel]
        zf = self.z.reshape(-1)
        better = Z > zf[I]
        I, sel, Z = I[better], sel[better], Z[better]
        zf[I] = Z
        self.rgb.reshape(-1, 3)[I] = color_of(where[sel])
        self._zb = None

    # ---------------------------------------------------------------- 逐像素
    def centers(self):
        x0, y0, x1, y1 = self.box
        xs = x0 + (np.arange(self.Wn) + 0.5) / self.k
        ys = y1 - (np.arange(self.Hn) + 0.5) / self.k
        return np.meshgrid(xs, ys)

    def paint(self, mask, rgb, z=None):
        self.rgb[mask] = rgb
        if z is not None:
            self.z[mask] = z
        self._zb = None

    # ---------------------------------------------------------------- 輸出
    def zbuf(self):
        if self._zb is None:
            self._zb = self.z.reshape(self.H, self.ss, self.W, self.ss).max((1, 3))
        return self._zb

    def visible(self, sx, sy, z, tol):
        x0, y0, x1, y1 = self.box
        col = np.floor((np.asarray(sx) - x0) * PPU * self.W / ((x1 - x0) * PPU)).astype(np.int64)
        row = np.floor((y1 - np.asarray(sy)) * self.H / (y1 - y0)).astype(np.int64)
        ok = (col >= 0) & (col < self.W) & (row >= 0) & (row < self.H)
        out = np.zeros(np.shape(sx), bool)
        zb = self.zbuf()
        out[ok] = np.asarray(z)[ok] >= zb[row[ok], col[ok]] - tol
        return out

    def image(self):
        a = self.rgb.reshape(self.H, self.ss, self.W, self.ss, 3).mean((1, 3))
        return np.clip(a.round(), 0, 255).astype(np.uint8)

    def save(self, path, key=""):
        Image.fromarray(self.image()).save(path)
        np.savez_compressed(str(path) + ".z.npz", z=self.zbuf(), key=np.array(json.dumps(key)))
        return path

    def load(self, path, key=""):
        """快取：path 與 z-buffer 都在、而且 key 相同 → 讀回（不再算點陣），傳回 True。"""
        zp = str(path) + ".z.npz"
        try:
            d = np.load(zp)
            if str(d["key"]) != json.dumps(key):
                return False
            img = np.asarray(Image.open(path).convert("RGB"), np.float32)
        except (OSError, KeyError, ValueError):
            return False
        if img.shape[:2] != (self.H, self.W):
            return False
        self.rgb = np.repeat(np.repeat(img, self.ss, 0), self.ss, 1)
        self._zb = d["z"]
        return True

    def mob(self, plate, path):
        x0, y0, x1, y1 = self.box
        return plate.image(path, x1 - x0, y1 - y0, ((x0 + x1) / 2, (y0 + y1) / 2))


def project(P3, R, s, c):
    Q = np.asarray(P3, float) @ np.asarray(R).T
    return Q[..., 0] * s + c[0], Q[..., 1] * s + c[1], Q[..., 2]


def splat_surface(ras, X, ur, vr, R, s, c, color_of, dens=1.05, chunk=1_200_000, h=1e-5):
    """參數曲面 X(U, V)（吃陣列、傳回 (…, 3)）在 ur × vr 上取樣、投影、寫進 z-buffer。法向量用前向差分。"""
    R = np.asarray(R, float)
    a, b = np.linspace(*ur, 81), np.linspace(*vr, 81)
    A, B = np.meshgrid(a, b, indexing="ij")
    P = X(A, B)
    lu = np.max(np.linalg.norm(np.diff(P, axis=0), axis=-1)) / (a[1] - a[0])
    lv = np.max(np.linalg.norm(np.diff(P, axis=1), axis=-1)) / (b[1] - b[0])
    nu = int(np.ceil((ur[1] - ur[0]) * lu * s * ras.k * dens)) + 2
    nv = int(np.ceil((vr[1] - vr[0]) * lv * s * ras.k * dens)) + 2
    us, vs = np.linspace(*ur, nu), np.linspace(*vr, nv)
    bu = max(1, chunk // nv)
    for i in range(0, nu, bu):
        U, V = np.broadcast_arrays(us[i:i + bu, None], vs[None, :])
        P = X(U, V)
        Nn = np.cross(X(U + h, V) - P, X(U, V + h) - P)
        ln = np.linalg.norm(Nn, axis=-1)
        nz = np.where(ln > 0, (Nn @ R[2]) / np.where(ln > 0, ln, 1), 1.0)
        sx, sy, z = project(P, R, s, c)
        Uf, Vf, nzf, Pf = U.ravel(), V.ravel(), nz.ravel(), P.reshape(-1, 3)
        ras.splat(sx.ravel(), sy.ravel(), z.ravel(), lambda w: color_of(Uf[w], Vf[w], nzf[w], Pf[w]))


def sphere_hits(ras, R, s, c, r=1.0):
    X, Y = ras.centers()
    x, y = (X - c[0]) / s, (Y - c[1]) / s
    q = x * x + y * y
    m = q < r * r
    zv = np.sqrt(r * r - q[m])
    W = np.stack([x[m], y[m], zv], -1) @ np.asarray(R, float)
    return m, W, zv / r


def disk_points(ras, c, s):
    X, Y = ras.centers()
    z = ((X - c[0]) + 1j * (Y - c[1])) / s
    m = np.abs(z) < 1
    return m, z[m]


def runs(ras, P3, R, s, c, tol=0.03, jump=0.4, minpts=2, minlen=0.1):
    """ℝ³ 曲線（(m, 3)）沒被擋住的段：依 z-buffer 判斷，畫面上跳太遠（> jump）也斷開；
    比 minlen（場景單位）短的碎段丟掉（輪廓附近擦邊的小刻痕）。"""
    return [P for P in _runs(ras, P3, R, s, c, tol, jump, minpts)
            if np.sum(np.linalg.norm(np.diff(P, axis=0), axis=1)) >= minlen]


def _runs(ras, P3, R, s, c, tol, jump, minpts):
    sx, sy, z = project(P3, R, s, c)
    vis = ras.visible(sx, sy, z, tol)
    pts = np.stack([sx, sy], -1)
    brk = np.r_[True, np.linalg.norm(np.diff(pts, axis=0), axis=1) > jump]
    out, cur = [], []
    for i in range(len(pts)):
        if not vis[i] or brk[i]:
            if len(cur) >= minpts:
                out.append(np.array(cur))
            cur = []
        if vis[i]:
            cur.append(pts[i])
    if len(cur) >= minpts:
        out.append(np.array(cur))
    return out


def chart_runs(P2, box, jump=1.0):
    """平面折線（場景座標）在 box 裡的段；跳太遠就斷開（座標取模之後）。"""
    x0, y0, x1, y1 = box
    P2 = np.asarray(P2, float)
    inside = (P2[:, 0] >= x0) & (P2[:, 0] <= x1) & (P2[:, 1] >= y0) & (P2[:, 1] <= y1)
    brk = np.r_[True, np.linalg.norm(np.diff(P2, axis=0), axis=1) > jump]
    out, cur = [], []
    for i in range(len(P2)):
        if not inside[i] or brk[i]:
            if len(cur) >= 2:
                out.append(np.array(cur))
            cur = []
        if inside[i]:
            cur.append(P2[i])
    if len(cur) >= 2:
        out.append(np.array(cur))
    return out


def mask_outside(plate, x0, y0, x1, y1):
    bg = plate.P["bg"][0]
    big = 40.0
    for cx, cy, w, h in ((x0 - big / 2, 0, big, big), (x1 + big / 2, 0, big, big),
                         ((x0 + x1) / 2, y1 + big / 2, x1 - x0, big), ((x0 + x1) / 2, y0 - big / 2, x1 - x0, big)):
        plate.add(Rectangle(width=w, height=h).move_to([cx, cy, 0]).set_fill(bg, 1).set_stroke(width=0))


class GeoPlate(PermPlate):
    pass
