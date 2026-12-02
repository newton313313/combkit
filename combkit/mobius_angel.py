"""
mobius_angel —— 用數學公式做的莫比烏斯帶（「莫比烏斯天使」：米白金邊、金葉、眼睛、紫色的扭轉處），體素化成假 3D 像素圖（numpy＋Pillow，不需要 manim）

莫比烏斯帶（u ∈ [0, 2π) 繞一圈，v ∈ [−1, 1] 橫過帶子）：
    P(u, v) = C(u) + v·w·b(u)，     C(u) = (Rx sin a, 0, Rz cos a)，a = u + twist_at   （直立的橢圓，z 朝上，u = 0 在扭轉中心）
    b(u) = cos θ(u)·r(u) + sin θ(u)·e_y，r(u) 是橢圓在 x–z 平面的外法向
    扭轉平均（k=None）：     θ(u) = π/2 + u/2
    扭轉集中（k > 0）：       θ(u) = π/2 + π·F(u)，F(u) = ½[tanh(u/k) + tanh((u − 2π)/k) + 1]
        （再線性正規化成 F(0) = 0、F(2π) = 1 精確成立）中間 F ≈ ½：整圈大部分 θ ≈ π，帶子平躺在正面（從正面看像一個 O），
        半圈扭轉全部擠在 u = 0 附近 ±k 之內。
    兩種都有 θ(2π) = θ(0) + π，所以 b(u + 2π) = −b(u)、P(u + 2π, v) = P(u, −v)：只有一個面、一條邊。

上色（照使用者給的 AI 四視圖）：帶子米白、金邊、金色羽葉、一排眼睛；正面底部一隻大眼（直瞳），背面底部一顆金菱形；
扭轉處露出紫色——它在曲面上是**一塊連續的區域**：扭轉中心一側的「朝正面」那面，越過接縫接上另一側的「朝背面」那面，
所以從正面看紫色在右上、從背面看在左上（莫比烏斯帶只有一個面，這樣上色是一致的）。
光線從正上方來（亮度依法向的 z 分量），所以繞 z 軸轉盤時光影不會跟著轉。

體素化：沿 (u, v) 密集取樣，並沿法向取 ±thickness 的幾層；同一個體素以最外層的取樣為準（兩面的顏色才不會互相蓋掉）。
結果是 combkit.sprite_stack 的體積格式 [z, y, x, rgba]（z = 0 是地面），可以直接給 render_stack_image、
turntable_frames、save_turntable_gif，或 ManimGL 的 combkit.draw.sprite_stack_draw.StackSprite。

用法：
    from combkit.mobius_angel import mobius_angel_volume, ortho_views, view_sheet, NAVY
    vol = mobius_angel_volume()                       # 扭轉集中在右上（k=0.45、twist_at=0.55）
    vol_even = mobius_angel_volume(k=None)            # 扭轉平均分布（典型的莫比烏斯帶）
    vol_7 = mobius_angel_volume(variant=7)            # 花紋變體：形狀不變，羽葉／眼睛位置與大小／色調微妙不同
                                                      # （每次出場用不同的 variant，天使就每次都有點不一樣）
    view_sheet(ortho_views(vol), "views.png")         # TOP / SIDE / FRONT / BACK 四視圖（深藍底、像素放大）
    from combkit.sprite_stack import save_turntable_gif
    save_turntable_gif(vol, "spin.gif", frames=60, scale=4, bg=NAVY, shadow=False)
    python -m combkit.mobius_angel                    # 自我測試

另外 voxelize(points, colours, depth_key) 是通用的「曲面取樣點 → 體素」工具，其他參數曲面也能用。
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

# 配色（取自參考圖）
NAVY = (8, 9, 44)
CREAM = (240, 230, 208)
GOLD, GOLD_D, GOLD_L = (222, 152, 52), (156, 92, 34), (250, 200, 100)
PURPLE = (58, 32, 104)
SCLERA, IRIS, PUPIL = (236, 242, 248), (140, 200, 232), (18, 18, 48)

TAU = 2 * np.pi


# ---------------------------------------------------------------- 幾何

def twist_angle(u: np.ndarray, k: float | None = 0.45) -> np.ndarray:
    """θ(u)：帶子寬度方向和外法向的夾角。k=None 平均扭轉；k>0 扭轉集中在 u = 0（＝2π）附近。θ(2π) − θ(0) = π。"""
    u = np.asarray(u, float)
    if k is None:
        return np.pi / 2 + u / 2
    def G(x):
        return np.tanh(x / k) + np.tanh((x - TAU) / k)
    g0, g1 = G(0.0), G(TAU)                         # 正規化：F(0) = 0、F(2π) = 1 精確成立
    F = (G(u) - g0) / (g1 - g0)
    return np.pi / 2 + np.pi * F


def mobius_frame(u: np.ndarray, rx: float = 30.0, rz: float = 40.0, k: float | None = 0.45,
                 twist_at: float = 0.55):
    """中心線 C(u)、寬度方向 b(u)、曲面法向 n(u)（沿中心線），都是 (N, 3)。座標 x 右、y 深度、z 上。
    twist_at：扭轉中心偏離頂端的角度（往 +x，也就是正面看的右邊）。"""
    u = np.asarray(u, float)
    a = u + twist_at
    zero = np.zeros_like(u)
    c = np.stack([rx * np.sin(a), zero, rz * np.cos(a)], -1)
    dc = np.stack([rx * np.cos(a), zero, -rz * np.sin(a)], -1)
    t = dc / np.linalg.norm(dc, axis=-1, keepdims=True)
    r = np.stack([-t[:, 2], zero, t[:, 0]], -1)                      # x–z 平面上和 t 垂直
    r *= np.sign(np.sum(r * c, -1))[:, None]                        # 取外法向
    th = twist_angle(u, k)
    b = np.cos(th)[:, None] * r + np.sin(th)[:, None] * np.array([0.0, 1.0, 0.0])
    n = np.cross(t, b)
    return c, b, n


def mobius_point(u, v, w: float = 12.0, **frame_kw) -> np.ndarray:
    """P(u, v) = C(u) + v·w·b(u)。u、v 同形狀的陣列。"""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    c, b, _ = mobius_frame(u, **frame_kw)
    return c + (v * w)[:, None] * b


# ---------------------------------------------------------------- 體素化

def voxelize(points: np.ndarray, colours: np.ndarray, depth_key: np.ndarray | None = None) -> np.ndarray:
    """曲面取樣點 (N, 3)（x 右、y 深度、z 上，單位＝體素）＋顏色 (N, 3) → 體積 [z, y, x, rgba]（z = 0 是地面）。
    同一個體素被好幾個點蓋到時，depth_key 最大的那個點勝出（例如 |沿法向的偏移|：最外層的顏色留下）。"""
    idx = np.round(points - points.min(0)).astype(int)          # 體積剛好包住物體，最低的點落在 z = 0
    dims = idx.max(0) + 1
    vol = np.zeros((dims[2], dims[1], dims[0], 4), np.uint8)
    order = np.argsort(depth_key, kind="stable") if depth_key is not None else np.arange(len(points))
    X, Y, Z = idx[order, 0], idx[order, 1], idx[order, 2]
    vol[Z, Y, X, :3] = np.clip(colours[order], 0, 255).astype(np.uint8)
    vol[Z, Y, X, 3] = 255
    return vol


# ---------------------------------------------------------------- 花紋

def angel_variation(variant: int = 0) -> dict:
    """花紋的細節參數。variant = 0 是原本的花紋；其他整數照同一套規則、細節微妙不同：
    金羽葉的斜率／相位／粗細、每隻小眼睛的位置與大小（±1.2 體素、±12%）、虹膜的色調、米白的色調（±4%）。
    形狀與體素位置完全不變，只有顏色不同；同一個 variant 每次算出來都一樣。"""
    n = 8
    if not variant:
        return dict(barb_k=1.3, barb_off=0.0, barb_th=2.2, eye_du=np.zeros(n), eye_dv=np.zeros(n),
                    eye_sc=np.ones(n), iris=np.array(IRIS, float), tint=np.ones(3))
    r = np.random.default_rng(7919 * int(variant) + 29)
    return dict(barb_k=r.uniform(1.1, 1.55), barb_off=r.uniform(0, 5), barb_th=r.uniform(1.9, 2.6),
                eye_du=r.uniform(-1.2, 1.2, n), eye_dv=r.uniform(-0.6, 0.6, n), eye_sc=r.uniform(0.88, 1.12, n),
                iris=np.clip(np.array(IRIS, float) * r.uniform(0.85, 1.1, 3), 0, 255), tint=r.uniform(0.96, 1.04, 3))


def angel_texture(s, v, front, L, s_bottom, w, var: dict | None = None):
    """帶子上的花紋。s：沿中心線的弧長（體素，s = 0 是扭轉中心），v ∈ [−1, 1]，front：這一層是不是朝正面的那面。
    var：angel_variation(variant) 的參數（None 是原本的花紋）。"""
    P = var or angel_variation(0)
    vv = v * w
    sd = np.minimum(s, L - s)                       # 離扭轉中心的弧長
    sb = s - s_bottom                               # 離底部的弧長（有號）
    twist = sd < 0.15 * L
    purple = twist & ((front & (s < L / 2)) | (~front & (s > L / 2)))
    out = np.where(purple[:, None], np.array(PURPLE), np.array(CREAM)).astype(float)
    period = L / 8                                  # 8 隻眼睛，一隻在底部
    local = ((sb + period / 2) % period) - period / 2
    j = np.floor((sb + period / 2) / period).astype(int) % 8      # 第幾隻眼睛（0 是底部的大眼）
    bk, bo, bt = P["barb_k"], P["barb_off"], P["barb_th"]
    near_bottom = np.abs(sb) < period * 0.6

    leafzone = (~purple) & (np.abs(local) > 8.0) & (np.abs(local) < period / 2 - 1.0) & ~near_bottom
    barb = ((np.floor(np.abs(local) + bk * np.abs(vv) + bo) % 5) < bt) & (np.abs(vv) > 1.0) & (np.abs(vv) < 6.2)
    out[leafzone & barb] = GOLD
    out[leafzone & (np.abs(vv) < 0.8)] = GOLD_D
    bz = (~purple) & near_bottom & (np.abs(sb) > 11) & (np.abs(sb) < period * 0.6)
    out[bz & ((np.floor(np.abs(sb) + bk * np.abs(vv) + bo) % 5) < bt) & (np.abs(vv) > 1.0) & (np.abs(vv) < 6.5)] = GOLD
    out[bz & (np.abs(vv) < 0.8)] = GOLD_D

    sp = ((np.abs(np.abs(local) - 9.5) < 0.7) & (np.abs(np.abs(vv) - 6.3) < 1.6)) | \
         ((np.abs(np.abs(vv) - 6.3) < 0.6) & (np.abs(np.abs(local) - 9.5) < 1.6))
    out[purple & sp] = GOLD_L

    def eye(du, a, bb, mask, slit=False, dv=0.0, sc=1.0, iris=IRIS):
        a, bb = a * sc, bb * sc
        ev = vv - dv
        e = mask & (np.abs(du) < a) & (np.abs(ev) < bb * np.sqrt(np.clip(1 - (du / a) ** 2, 0, 1)))
        ring = mask & (np.abs(du) < a + 1.2) & \
            (np.abs(ev) < (bb + 1.1) * np.sqrt(np.clip(1 - (du / (a + 1.2)) ** 2, 0, 1))) & ~e
        out[ring] = GOLD
        out[e] = SCLERA
        ir = e & (du ** 2 + ev ** 2 < (0.72 * bb) ** 2)
        out[ir] = iris
        pupil = (np.abs(du) < 0.9) & (np.abs(ev) < 0.6 * bb) if slit else (du ** 2 + ev ** 2 < 1.4 ** 2)
        out[ir & pupil] = PUPIL

    eye(local - P["eye_du"][j], 6.0, 3.8, ~near_bottom, dv=P["eye_dv"][j], sc=P["eye_sc"][j], iris=P["iris"])
    eye(sb, 9.0, 5.4, near_bottom & front, slit=True)                    # 正面底部的大眼
    dia = near_bottom & ~front & (np.abs(sb) * 0.75 + np.abs(vv) < 6.0)  # 背面底部的金菱形
    out[dia] = GOLD_L
    out[dia & (sb * vv > 0)] = GOLD
    out[np.abs(v) > 0.80] = GOLD
    out[np.abs(v) > 0.93] = GOLD_D
    return out * P["tint"]


def mobius_angel_volume(k: float | None = 0.45, twist_at: float = 0.55, rx: float = 30.0, rz: float = 40.0,
                        w: float = 12.0, thickness: float = 1.0, nu: int = 3600, nv: int = 96,
                        nt: int = 9, light: float = 0.18, variant: int = 0) -> np.ndarray:
    """莫比烏斯天使的體積 [z, y, x, rgba]。k=None：扭轉平均；k>0：扭轉集中（越小越集中）。
    rx、rz：橢圓半軸（體素），w：半個帶寬，thickness：沿法向的半厚度（體素）。預設約 107 × 27 × 87。
    variant：花紋變體（0 是原本的花紋；其他整數細節微妙不同，形狀不變，見 angel_variation）。"""
    u = np.linspace(0, TAU, nu, endpoint=False)
    c, b, n = mobius_frame(u, rx=rx, rz=rz, k=k, twist_at=twist_at)
    seg = np.linalg.norm(np.diff(np.vstack([c, c[:1]]), axis=0), axis=-1)
    s = np.concatenate([[0], np.cumsum(seg[:-1])])
    L = seg.sum()
    s_bottom = s[np.argmin(c[:, 2])]
    U, V, T = np.meshgrid(np.arange(nu), np.linspace(-1, 1, nv), np.linspace(-thickness, thickness, nt),
                          indexing="ij")
    U, V, T = U.ravel(), V.ravel(), T.ravel()
    pts = c[U] + (V * w)[:, None] * b[U] + T[:, None] * n[U]
    face = np.sign(T)
    front = face < 0                                # 沿 −n 偏移的那層朝正面（−y 方向，正視圖看得到的那面）
    col = angel_texture(s[U], V, front, L, s_bottom, w, angel_variation(variant))
    nz = (face[:, None] * n[U])[:, 2]
    col *= (0.84 + light * nz)[:, None]                 # 光從正上方來
    return voxelize(pts, col, np.abs(T))


# ---------------------------------------------------------------- 正投影四視圖

def ortho_views(vol: np.ndarray):
    """體積的四個正投影（RGBA，原生像素）：TOP（從上往下）、SIDE（沿 +x 看）、FRONT（從 −y 看）、BACK（從 +y 看，左右鏡射）。"""
    occ = vol[..., 3] > 0

    def first(axis, flip):
        o = np.flip(occ, axis) if flip else occ
        v = np.flip(vol, axis) if flip else vol
        hit = o.any(axis)
        k = o.argmax(axis)
        img = np.take_along_axis(v, np.expand_dims(np.expand_dims(k, axis), -1), axis).squeeze(axis).copy()
        img[~hit] = 0
        return img

    top = first(0, True)[::-1]
    front = first(1, False)[::-1]
    back = first(1, True)[::-1, ::-1]
    side = first(2, False)[::-1]
    return top, side, front, back


def _font(size):
    for f in (r"C:\Windows\Fonts\consolab.ttf", r"C:\Windows\Fonts\arialbd.ttf",
              "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"):
        if os.path.exists(f):
            return ImageFont.truetype(f, size)
    return ImageFont.load_default()


def view_sheet(views, path=None, labels=("TOP", "SIDE", "FRONT", "BACK"), scale: int = 5, bg=NAVY,
               label_colour=CREAM) -> Image.Image:
    """四視圖排成一列（深藍底、分隔線、底下標字），像素用最近鄰放大。path 給了就存檔。"""
    from combkit.sprite_stack import outlined
    font = _font(8 * scale)
    ims = []
    for v in views:
        o = outlined(v, colour=(20, 14, 10, 255))
        ims.append(Image.fromarray(o).resize((o.shape[1] * scale, o.shape[0] * scale), Image.NEAREST))
    ph = max(i.height for i in ims) + 28 * scale
    pws = [max(i.width + 16 * scale, 60 * scale) for i in ims]
    sheet = Image.new("RGB", (sum(pws) + len(pws) - 1, ph), bg)
    d = ImageDraw.Draw(sheet)
    x = 0
    for im, pw, lab in zip(ims, pws, labels):
        sheet.paste(im, (x + (pw - im.width) // 2, (ph - 22 * scale - im.height) // 2 + 2 * scale), im)
        d.text((x + (pw - d.textlength(lab, font=font)) / 2, ph - 16 * scale), lab, fill=label_colour, font=font)
        x += pw
        if x < sheet.width:
            d.line([(x, 0), (x, ph)], fill=(32, 30, 84), width=max(1, scale // 2))
        x += 1
    if path is not None:
        sheet.save(path)
    return sheet


# ---------------------------------------------------------------- 自我測試

def _selftest() -> None:
    import tempfile
    u = np.linspace(0, TAU, 721)
    for k in (None, 0.45, 0.3):
        # 只有一個面、一條邊：b(u + 2π) = −b(u)、n(u + 2π) = −n(u)、P(u + 2π, v) = P(u, −v)
        c0, b0, n0 = mobius_frame(u, k=k)
        if k is None:                                              # 平均扭轉的公式本身就是週期延拓
            c1, b1, n1 = mobius_frame(u + TAU, k=k)
            assert np.allclose(c1, c0, atol=1e-9) and np.allclose(b1, -b0, atol=1e-9) and np.allclose(n1, -n0, atol=1e-9)
        th = twist_angle(np.array([0.0, TAU]), k)
        assert abs(th[1] - th[0] - np.pi) < 1e-12, (k, th)           # 一圈正好轉半圈
        assert np.allclose(np.linalg.norm(b0, axis=1), 1) and np.allclose(np.linalg.norm(n0, axis=1), 1)
        t = np.gradient(c0, axis=0)
        assert np.abs(np.sum(t * b0, 1) / np.linalg.norm(t, axis=1)).max() < 1e-6, "b 要和中心線垂直"
        # 邊界只有一條：v = +1 的邊繞一圈接到 v = −1 的邊
        p_end = mobius_point(np.array([TAU - 1e-12]), np.array([1.0]), k=k)
        p_start = mobius_point(np.array([0.0]), np.array([-1.0]), k=k)
        assert np.allclose(p_end, p_start, atol=1e-6), (k, p_end, p_start)
    # 集中扭轉：離扭轉中心夠遠時帶子平躺（θ ≈ π）
    far = np.linspace(1.6, TAU - 1.6, 50)
    assert np.abs(twist_angle(far, 0.45) - np.pi).max() < 0.03
    assert np.abs(twist_angle(far, None) - np.pi).max() > 0.5        # 平均扭轉就不是
    print("幾何：一個面、一條邊、一圈轉半圈、集中扭轉的平躺區：通過")

    vol = mobius_angel_volume(nu=1800, nv=60)
    occ = vol[..., 3] > 0
    assert occ.sum() > 5000 and occ[0].any(), "體積是空的或沒碰到地面"
    top, side, front, back = ortho_views(vol)
    h, w = front.shape[:2]
    assert front[h // 2, w // 2, 3] == 0 and back[h // 2, w // 2, 3] == 0, "正視圖中央要是洞（像一個 O）"

    def is_col(img, col, tol=40):
        """像素接近 col×f（f 是打光的亮度倍數 0.66–1.02）。"""
        px = img[..., :3].astype(float)
        best = np.min([np.abs(px - np.array(col) * f).sum(-1) for f in np.linspace(0.66, 1.02, 10)], axis=0)
        return (best < tol) & (img[..., 3] > 0)

    def purple_centroid(img):
        ys, xs = np.nonzero(is_col(img, PURPLE, 60))
        assert len(xs) > 100, "看不到紫色"
        return xs.mean() / img.shape[1], ys.mean() / img.shape[0]
    # 紫色是同一塊連續的區域：正面看在右上；背面看（左右鏡射）移到頂端偏左，而且更高
    (fx, fy), (bx, by) = purple_centroid(front), purple_centroid(back)
    assert fx > 0.65 and fy < 0.5 and bx < fx - 0.15 and by < fy, (fx, fy, bx, by)
    bottom_f, bottom_b = front[int(h * 0.8):, int(w * 0.35):int(w * 0.65)], back[int(h * 0.8):, int(w * 0.35):int(w * 0.65)]
    assert is_col(bottom_f, IRIS, 50).sum() > 5 and is_col(bottom_b, IRIS, 50).sum() == 0, "大眼只在正面底部"
    assert is_col(bottom_b, GOLD_L, 50).sum() > 5, "金菱形在背面底部"
    # 側視圖：帶子平躺在正面，所以下半部從側面看很薄
    lower = side[int(side.shape[0] * 0.6):, :, 3] > 0
    assert lower.sum(1).max() <= 6, lower.sum(1).max()
    print("體素與花紋：正視圖是 O、紫色正面右上／背面頂端偏左、大眼在正面底部、菱形在背面底部、側面下半很薄：通過")

    even = mobius_angel_volume(k=None, nu=1800, nv=60)
    _, side_e, _, _ = ortho_views(even)
    assert (side_e[int(side_e.shape[0] * 0.6):, :, 3] > 0).sum(1).max() > 10, "平均扭轉的側面應該比較寬"
    with tempfile.TemporaryDirectory() as td:
        im = view_sheet((top, side, front, back), Path(td) / "v.png", scale=2)
        assert (Path(td) / "v.png").exists() and im.width > 4 * 60
        from combkit.sprite_stack import turntable_frames
        fr = turntable_frames(vol, frames=4, scale=1, bg=NAVY, shadow=False)
        assert len({f.size for f in fr}) == 1
    print("平均扭轉、四視圖圖、轉盤幀：通過")

    # 花紋變體：形狀（體素位置）不變，顏色只有一小部分不同；可重現；不同變體彼此也不同
    v1, v2 = mobius_angel_volume(nu=1800, nv=60, variant=1), mobius_angel_volume(nu=1800, nv=60, variant=2)
    assert np.array_equal(v1[..., 3] > 0, occ) and np.array_equal(v2[..., 3] > 0, occ)
    for a, b in ((v1, vol), (v2, vol), (v1, v2)):
        d = (np.abs(a[..., :3].astype(int) - b[..., :3].astype(int)).max(-1)[occ] > 40).mean()
        assert 0.02 < d < 0.35, d
    assert np.array_equal(v1, mobius_angel_volume(nu=1800, nv=60, variant=1))
    print("花紋變體：形狀不變、顏色微妙不同、可重現：通過")
    print("mobius_angel 全部驗證通過")


if __name__ == "__main__":
    _selftest()
