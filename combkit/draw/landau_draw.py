# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/landau_qhe 的 codes/utils/landau_draw.py 複製；請改那份再同步。
"""
landau_draw.py —— 「磁場裡的量子粒子」系列的調色盤與畫圖元件（ManimGL；場景代理人讀這段）

（相對路徑以 manim\\projects\\etudiant\\topics\\landau_qhe\\codes\\ 為基準。）

調色盤「極光迴旋」（帶電粒子沿地磁場迴旋落進極區，就是極光；背景 #0B1220 寫在 custom_config.yml）：
  CLASSIC #F4C95D 金        古典軌道、mẋ（機械動量）、古典粒子、圓心
  PSI     #5CE1C6 極光綠松  量子波函數 |ψ|²、量子態、密度、Bloch 向量
  AFIELD  #B99AF5 薰衣草紫  向量位勢 A 的箭頭、Landau 規範的 p、北補丁 A_N、路徑 1
  SYMG    #6CB8F6 冰藍      對稱規範的 p 與 A、南補丁 A_S、第二種算法（曲面 S′）、路徑 2
  BFLUX   #FF5D8F 極光玫瑰  磁場 B（⊙／⊗ 記號）、通量管、螺線管、磁單極、通量 Φ
  LEVEL   #E9EEF6 霜白      Landau 能階線、能量梯、主曲線、ρ_xy
  FERMI   #FF8A3D 橘        游標（目前的 Φ、θ、k_y）、費米能、基態粗線、講義的筆誤
  GRID    #4F5B72 石板灰    軸、格線、次要文字、古典直線（虛線）
  GOOD    #9BE15D 草綠      「核對通過」、相等、一致
  DIM     #1C2740 暗面      圓錐面、平台底色、圓盤底
  家族色：AURORA[0..4]（綠松→冰藍→藍紫→紫→粉紫）＝ n = 0..4 的能階、M = 0..4 的圓環；GOLDS[0..4]＝五個速度的古典軌道
  相位色輪：phase_color(φ)、phase_rgba(amp, φ)：φ 從 −π 到 π 依 PHASE_WHEEL 循環（綠松→冰藍→紫→玫瑰→橘→金→綠→綠松）
規則：古典永遠金色、量子永遠綠松；A 永遠紫（對稱規範用冰藍）、B／通量永遠玫瑰；游標永遠橘。

元件（axes 是 ManimGL 的 Axes；凡是 (x, y) 都是數學座標，用 axes.c2p 換算）：
  line_axes(x_range, y_range, width, height)          一般函數圖（不畫刻度數字）
  plane_axes(half=3, side=5)                          等比例的正方形平面座標（x、y ∈ [−half, half]）
  curve(axes, xs, ys, color, width)                   折線（> 400 點自動抽樣）；dashed(curve, n) 虛線版
  vec_arrow(axes, base, vec, color, scale=1, thickness=3)  在 axes 上從 base 畫 vec（長度 ×scale）
  arrow_field(axes, f, box, n=11, color, max_len=0.45, r_skip=0)  向量場箭頭（f(x, y) → (u, v)；長度依 |f| 的平方根縮放）
  b_marks(axes, box, n=5, kind="out")                 ⊙（out，B 出紙面）或 ⊗（in）的格子記號
  level_ladder(axes, energies, x0, x1, colors, width) 水平能階線
  bars(axes, xs, hs, width=0.6, color)                長條（環面態數）
  heat_image(axes, Z, box, kind="psi", vmax=None, color=PSI)  2D 陣列貼成圖（PNG 快取在暫存資料夾）；Z[i, j] 是 x_i、y_j
  phase_image(axes, psi, box, gamma=0.6)              複數波函數：色相 = 相位、亮度 = |ψ|
  phase_wheel(radius=0.35)                            相位色輪小圖例
  density_bands(axes, center, edges, values, color, max_opacity=0.9)  同心圓環帶（徑向密度）
  flux_tube(radius=0.18, color=BFLUX)                 通量管俯視圖（實心圓＋⊙）
  solenoid(height=1.6, width=0.5, turns=7)            螺線管側視圖
  project(v3, elev=20, azim=-60, scale=1)             正交投影（度）→ 畫面 2D 點；polyline3d(points, ...)、arrow3d(a, b, ...)
  sphere_outline(radius, elev, azim, center)          球的外框＋赤道（背面虛線）；latitude(theta, ...)
  bloch_sphere(radius=1.4, elev, azim, center)        Bloch 球（外框、赤道、x y z 軸）；bloch_arrow(n3, ...)
  cone(half_angle, length, elev, azim, center, n=10)   以 +z 為軸的圓錐（母線＋口緣）
  dial(center, radius=0.5)                            單位圓錶盤；dial_dot(dial, phase, color)
  label_box(*parts)                                   圓角框裡的混排文字
"""
from __future__ import annotations

import hashlib
import tempfile
from pathlib import Path

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed

BG = "#0B1220"
CLASSIC = "#F4C95D"
PSI = "#5CE1C6"
AFIELD = "#B99AF5"
SYMG = "#6CB8F6"
BFLUX = "#FF5D8F"
LEVEL = "#E9EEF6"
FERMI = "#FF8A3D"
GRID = "#4F5B72"
GOOD = "#9BE15D"
DIM = "#1C2740"
AURORA = ["#5CE1C6", "#6CB8F6", "#8F9BF7", "#B99AF5", "#E08AE6"]
GOLDS = ["#FFE7A3", "#F8D77E", "#F4C95D", "#E9B23F", "#D8962A"]
PHASE_WHEEL = ["#5CE1C6", "#6CB8F6", "#B99AF5", "#FF5D8F", "#FF8A3D", "#F4C95D", "#9BE15D"]
PALETTE = dict(BG=BG, CLASSIC=CLASSIC, PSI=PSI, AFIELD=AFIELD, SYMG=SYMG, BFLUX=BFLUX, LEVEL=LEVEL, FERMI=FERMI,
               GRID=GRID, GOOD=GOOD, DIM=DIM)
IMG_DIR = Path(tempfile.gettempdir()) / "landau_qhe_img"


def _rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float) / 255


_WHEEL = np.array([_rgb(c) for c in PHASE_WHEEL])


# ------------------------------------------------------------------ 座標與曲線
def line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0):
    return Axes(x_range=list(x_range), y_range=list(y_range), width=width, height=height,
                axis_config={"include_tip": False, "stroke_width": 2, "stroke_color": GRID})


def plane_axes(half=3.0, side=5.0, step=1.0):
    return line_axes((-half, half, step), (-half, half, step), side, side)


def curve(axes, xs, ys, color=LEVEL, width=3.0):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    if len(xs) > 400:
        idx = np.linspace(0, len(xs) - 1, 400).astype(int)
        xs, ys = xs[idx], ys[idx]
    return VMobject().set_points_as_corners([axes.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, width)


def dashed(vmob, n=40):
    return DashedVMobject(vmob, num_dashes=n)


def vec_arrow(axes, base, vec, color=CLASSIC, scale=1.0, thickness=3.0):
    a = np.array(axes.c2p(*base))
    b = np.array(axes.c2p(base[0] + scale * vec[0], base[1] + scale * vec[1]))
    return Arrow(a, b, buff=0, thickness=thickness, max_tip_length_to_length_ratio=0.35).set_color(color)


def arrow_field(axes, f, box, n=11, color=AFIELD, max_len=0.45, r_skip=0.0, opacity=0.85):
    """box = (x0, x1, y0, y1)；長度 ∝ √|f|，最長 max_len（畫面單位）；r_skip 內不畫。"""
    x0, x1, y0, y1 = box
    pts = [(x, y) for x in np.linspace(x0, x1, n) for y in np.linspace(y0, y1, n) if x * x + y * y >= r_skip ** 2]
    U = np.array([f(x, y) for x, y in pts], float)
    mag = np.hypot(U[:, 0], U[:, 1])
    s = np.sqrt(mag / max(mag.max(), 1e-12))
    unit = np.array(axes.c2p(1, 0)) - np.array(axes.c2p(0, 0))
    k = 1.0 / np.linalg.norm(unit)
    g = VGroup()
    for (x, y), u, m, ss in zip(pts, U, mag, s):
        if m < 1e-12 or ss < 0.08:
            continue
        d = u / m * ss * max_len * k
        a = np.array(axes.c2p(x - d[0] / 2, y - d[1] / 2))
        b = np.array(axes.c2p(x + d[0] / 2, y + d[1] / 2))
        g.add(Arrow(a, b, buff=0, thickness=2.0, max_tip_length_to_length_ratio=0.4)
              .set_color(color).set_opacity(opacity))
    return g


def b_marks(axes, box, n=5, kind="out", color=BFLUX, r=0.09, opacity=0.6):
    x0, x1, y0, y1 = box
    g = VGroup()
    for x in np.linspace(x0, x1, n):
        for y in np.linspace(y0, y1, n):
            p = np.array(axes.c2p(x, y))
            c = Circle(radius=r).move_to(p).set_stroke(color, 1.5, opacity)
            if kind == "out":
                m = Dot(p, radius=0.025).set_fill(color, opacity)
            else:
                m = VGroup(Line(p + r * 0.6 * (UL), p + r * 0.6 * DR), Line(p + r * 0.6 * UR, p + r * 0.6 * DL)
                           ).set_stroke(color, 1.5, opacity)
            g.add(VGroup(c, m))
    return g


def level_ladder(axes, energies, x0, x1, colors=None, width=3.0):
    colors = colors or [AURORA[i % len(AURORA)] for i in range(len(energies))]
    return VGroup(*[Line(axes.c2p(x0, e), axes.c2p(x1, e)).set_stroke(c, width) for e, c in zip(energies, colors)])


def bars(axes, xs, hs, width=0.6, color=PSI, opacity=0.85):
    g = VGroup()
    for x, h in zip(xs, hs):
        a, b = np.array(axes.c2p(x - width / 2, 0)), np.array(axes.c2p(x + width / 2, h))
        g.add(Rectangle(width=b[0] - a[0], height=max(b[1] - a[1], 1e-3)).move_to((a + b) / 2)
              .set_fill(color, opacity).set_stroke(width=0))
    return g


# ------------------------------------------------------------------ 圖像（密度、相位）
def _png(rgba):
    IMG_DIR.mkdir(exist_ok=True)
    rgba = np.ascontiguousarray(rgba, np.uint8)
    path = IMG_DIR / (hashlib.sha1(rgba.tobytes() + str(rgba.shape).encode()).hexdigest()[:20] + ".png")
    if not path.exists():
        from PIL import Image
        Image.fromarray(rgba, "RGBA").save(path)
    return str(path)


def _place(img, axes, box):
    x0, x1, y0, y1 = box
    p0, p1 = np.array(axes.c2p(x0, y0)), np.array(axes.c2p(x1, y1))
    img.set_width(float(p1[0] - p0[0]), stretch=True)
    img.set_height(float(p1[1] - p0[1]), stretch=True)
    img.move_to((p0 + p1) / 2)
    return img


def heat_image(axes, Z, box, vmax=None, color=PSI, gamma=0.7):
    """Z[i, j]：x_i（橫）、y_j（縱）。透明→color→近白。回傳 ImageMobject（不能進 VGroup，用 Group）。"""
    Z = np.asarray(Z, float).T[::-1]                       # 列 = y 由上而下
    v = np.clip(Z / (vmax if vmax else max(Z.max(), 1e-300)), 0, 1)
    c = _rgb(color)
    rgb = c[None, None, :] * (1 - np.clip(v - 0.7, 0, 0.3)[..., None] / 0.3 * 0.6) + \
        np.clip(v - 0.7, 0, 0.3)[..., None] / 0.3 * 0.6
    rgba = np.concatenate([rgb * 255, (v ** gamma * 255)[..., None]], axis=-1)
    return _place(ImageMobject(_png(rgba)), axes, box)


def phase_rgb(phase):
    s = (np.asarray(phase, float) + np.pi) / (2 * np.pi) * len(PHASE_WHEEL)
    i0 = np.floor(s).astype(int) % len(PHASE_WHEEL)
    i1 = (i0 + 1) % len(PHASE_WHEEL)
    f = (s - np.floor(s))[..., None]
    return _WHEEL[i0] * (1 - f) + _WHEEL[i1] * f


def phase_color(phase):
    r, g, b = phase_rgb(np.array([phase]))[0]
    return rgb_to_hex((r, g, b))


def phase_rgba(amp, phase, gamma=0.6):
    a = np.clip(np.asarray(amp, float) / max(np.max(amp), 1e-300), 0, 1) ** gamma
    rgb = phase_rgb(phase) * 255
    return np.concatenate([rgb, (a * 255)[..., None]], axis=-1)


def phase_image(axes, psi, box, gamma=0.6):
    psi = np.asarray(psi).T[::-1]
    return _place(ImageMobject(_png(phase_rgba(np.abs(psi), np.angle(psi), gamma))), axes, box)


def phase_wheel(radius=0.35, n=42):
    g = VGroup()
    for k in range(n):
        a0 = -np.pi + 2 * np.pi * k / n
        g.add(AnnularSector(inner_radius=0.55 * radius, outer_radius=radius, angle=2 * np.pi / n + 0.01, start_angle=a0)
              .set_fill(phase_color(a0 + np.pi / n), 1).set_stroke(width=0))
    return g


def density_bands(axes, center, edges, values, color=PSI, max_opacity=0.9):
    """edges：半徑的邊界（數學單位，長度 len(values)+1）；values：每一帶的密度（自動歸一到最大）。"""
    c = np.array(axes.c2p(*center))
    k = np.linalg.norm(np.array(axes.c2p(1, 0)) - np.array(axes.c2p(0, 0)))
    vmax = max(max(values), 1e-300)
    g = VGroup()
    for r0, r1, v in zip(edges[:-1], edges[1:], values):
        if v / vmax < 0.01:
            continue
        g.add(Annulus(inner_radius=max(r0, 1e-4) * k, outer_radius=r1 * k, center=c)
              .set_fill(color, max_opacity * v / vmax).set_stroke(width=0))
    return g


# ------------------------------------------------------------------ 記號
def flux_tube(radius=0.18, color=BFLUX):
    disc = Circle(radius=radius).set_fill(color, 0.35).set_stroke(color, 2.5)
    dot = Dot(radius=0.035).set_fill(color, 1)
    return VGroup(disc, dot)


def solenoid(height=1.6, width=0.5, turns=7, color=BFLUX):
    t = np.linspace(0, 1, 400)
    xs = width / 2 * np.cos(2 * np.pi * turns * t)
    ys = height * (t - 0.5) + 0.06 * np.sin(2 * np.pi * turns * t)
    coil = VMobject().set_points_as_corners([np.array([x, y, 0]) for x, y in zip(xs, ys)]).set_stroke(color, 2.5)
    core = Rectangle(width=0.18 * width, height=height * 1.05).set_fill(color, 0.25).set_stroke(width=0)
    return VGroup(core, coil)


# ------------------------------------------------------------------ 3D 正交投影
def project(v3, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN):
    """方位角 azim、仰角 elev（度）；回傳畫面點（numpy 3 維，z = 0）。"""
    v = np.asarray(v3, float)
    a, e = np.radians(azim), np.radians(elev)
    right = np.array([-np.sin(a), np.cos(a), 0.0])
    up = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)])
    p = np.stack([v @ right, v @ up], axis=-1) * scale
    if p.ndim == 1:
        return np.array([p[0], p[1], 0.0]) + center
    return np.column_stack([p, np.zeros(len(p))]) + center


def depth(v3, elev=20.0, azim=-60.0):
    a, e = np.radians(azim), np.radians(elev)
    view = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    return np.asarray(v3, float) @ view


def polyline3d(points, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN, color=PSI, width=3.0):
    pts = project(np.asarray(points, float), elev, azim, scale, center)
    if len(pts) > 600:
        pts = pts[np.linspace(0, len(pts) - 1, 600).astype(int)]
    return VMobject().set_points_as_corners(list(pts)).set_stroke(color, width)


def arrow3d(a, b, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN, color=FERMI, thickness=3.0):
    return Arrow(project(a, elev, azim, scale, center), project(b, elev, azim, scale, center), buff=0,
                 thickness=thickness, max_tip_length_to_length_ratio=0.3).set_color(color)


def latitude(theta, radius=1.0, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID, width=2.0, n=120):
    """緯度圈 θ（從 +z 量），前半實線、後半虛線。"""
    ph = np.linspace(0, 2 * np.pi, n)
    P = np.column_stack([np.sin(theta) * np.cos(ph), np.sin(theta) * np.sin(ph), np.full(n, np.cos(theta))])
    front = depth(P, elev, azim) >= 0
    g = VGroup()
    for mask, dash in ((front, False), (~front, True)):
        idx = np.where(mask)[0]
        if len(idx) < 2:
            continue
        runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        if len(runs) > 1 and runs[0][0] == 0 and runs[-1][-1] == n - 1:
            runs = [np.concatenate([runs[-1], runs[0]])] + runs[1:-1]
        for r in runs:
            if len(r) < 2:
                continue
            m = VMobject().set_points_as_corners(list(project(P[r], elev, azim, radius, center))).set_stroke(color, width)
            g.add(DashedVMobject(m, num_dashes=max(4, len(r) // 4)) if dash else m)
    return g


def sphere_outline(radius=1.5, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID, width=2.0):
    rim = Circle(radius=radius).move_to(center).set_stroke(color, width)
    return VGroup(rim, latitude(np.pi / 2, radius, elev, azim, center, color, width * 0.8))


def bloch_sphere(radius=1.4, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID):
    g = sphere_outline(radius, elev, azim, center, color)
    for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        g.add(DashedLine(project(-np.array(v, float), elev, azim, radius, center),
                         project(np.array(v, float) * 1.15, elev, azim, radius, center), dash_length=0.06)
              .set_stroke(color, 1.5))
    return g


def bloch_arrow(n3, radius=1.4, elev=20.0, azim=-60.0, center=ORIGIN, color=PSI):
    return arrow3d((0, 0, 0), n3, elev, azim, radius, center, color, thickness=4.0)


def cone(half_angle, length=2.0, elev=20.0, azim=-60.0, center=ORIGIN, scale=1.0, n=10, color=GRID, opacity=0.5):
    """以 +z 為軸、頂點在原點的圓錐：n 條母線＋口緣（緯度圈）。"""
    g = VGroup()
    for k in range(n):
        ph = 2 * np.pi * k / n
        tip = length * np.array([np.sin(half_angle) * np.cos(ph), np.sin(half_angle) * np.sin(ph), np.cos(half_angle)])
        g.add(Line(project((0, 0, 0), elev, azim, scale, center), project(tip, elev, azim, scale, center))
              .set_stroke(color, 1.2, opacity))
    g.add(latitude(half_angle, length * scale, elev, azim, center, color, 1.5))
    return g


def dial(center=ORIGIN, radius=0.5, color=GRID):
    c = Circle(radius=radius).move_to(center).set_stroke(color, 2)
    ticks = VGroup(*[Line(center + 0.88 * radius * np.array([np.cos(a), np.sin(a), 0]),
                          center + radius * np.array([np.cos(a), np.sin(a), 0])).set_stroke(color, 2)
                     for a in np.linspace(0, 2 * np.pi, 4, endpoint=False)])
    g = VGroup(c, ticks)
    g.dial_center, g.dial_radius = np.array(center, float), radius
    return g


def dial_dot(d, phase, color=AFIELD, radius=0.07):
    p = d.dial_center + d.dial_radius * np.array([np.cos(phase), np.sin(phase), 0])
    return Dot(p, radius=radius).set_fill(color, 1).set_stroke(BG, 1.5)


def label_box(*parts, font_size=26, color=WHITE, frame=GRID):
    txt = mixed(*parts, font_size=font_size, color=color)
    box = SurroundingRectangle(txt, buff=0.16).set_stroke(frame, 1.5).set_fill("#141E33", 0.92)
    return VGroup(box, txt)
