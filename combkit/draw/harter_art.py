"""
combkit.draw.harter_art —— Harter 演示庫的萬花筒畫法（harterart 專案《對稱的萬花筒》的 hart.py）：
把一幕資料（dict：kind＝rosette／polar／curves／trail／proj3d／mosaic／mosaics／levels／field／points 與數字陣列）
畫成 ManimGL 物件：`body, motion = DRAW[kind](piece, ch)`；`intro_anim(body, kind)` 是生成動畫，`motion()` 是運動段。

用 combkit 的 art_kit（調色盤、背景、光暈線）。不用 DotCloud／GlowDots（wgpu 的排序問題），光點用疊兩層的 Dot。
畫面：作品圓心 ART（偏上一點），半徑約 3；左下角是字幕，左上角是章名。
"""
import colorsys
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image

from manimlib import *  # noqa: E402,F403

from combkit.draw import art_kit as AK  # noqa: E402

IMG = Path.cwd() / "_artcache" / "img"      # field 的著色圖快取在目前資料夾
ART = np.array([0.0, 0.45, 0.0])
RAD = 2.95

AK.PAL["COSMOS"] = dict(bg=("#1E0C40", "#020108"), c=["#7DF9FF", "#FF5EDB", "#FFE66D", "#FFFFFF"], ink="#F3ECFF", light=False)
CH_PAL = {1: "NOCTURNE", 2: "OCEAN", 3: "ORCHID", 4: "EMBER", 5: "AURORA", 6: "SUNSET", 7: "FOREST", 8: "COSMOS"}
ROMAN = ["", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"]
CJK = "Microsoft JhengHei"
MONO = "Consolas"


def safe(s):
    """JhengHei 缺 U+2212 與 en dash：換成 ASCII 連字號。"""
    return s.replace("−", "-").replace("–", "-")


def pal(ch):
    return AK.PAL[CH_PAL[ch]]


def cols(ch, k):
    return AK.ramp(pal(ch)["c"][:3] + [pal(ch)["c"][0]], max(k, 2))[:k] if k > 1 else [pal(ch)["c"][0]]


def pts3(xy):
    xy = np.asarray(xy, float)
    return np.c_[xy[:, 0], xy[:, 1], np.zeros(len(xy))] if xy.shape[1] == 2 else xy


def line(xy, color, width=2.0, opacity=1.0, smooth=False, colors=None):
    m = VMobject()
    p = pts3(xy) + ART
    if smooth:
        m.set_points_smoothly(p)
    else:
        m.set_points_as_corners(p)
    m.set_fill(opacity=0)
    m.set_stroke(colors if colors else color, width, opacity)
    return m


def glowing(mobs, width=None):
    return VGroup(*[AK.glow(m, width=width) for m in mobs])


def spark(p, color, r=0.055):
    """光點：亮核＋淡暈（都是 VMobject）。"""
    p = np.r_[np.asarray(p, float)[:2], 0] + ART
    halo = Dot(p, radius=r * 3.2).set_fill(color, 0.16).set_stroke(width=0)
    core = Dot(p, radius=r).set_fill(color, 1).set_stroke(width=0)
    return VGroup(halo, core)


def breathe(m, amp=0.06, about=ART, T=2.0):
    """放大再縮回（sin 包絡）；about=None 時以物件自己的中心。"""
    m.save_state()

    def f(mob, a):
        mob.restore()
        mob.scale(1 + amp * np.sin(np.pi * a), about_point=about if about is not None else mob.get_center())
    return UpdateFromAlphaFunc(m, f, run_time=T)


def rot2(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s], [s, c]])


def norm01(arrs):
    lo = min(float(np.min(a)) for a in arrs)
    hi = max(float(np.max(a)) for a in arrs)
    return [(np.asarray(a, float) - lo) / (hi - lo + 1e-12) for a in arrs]


def fit_union(lines, w, h):
    allp = np.vstack([np.asarray(l, float)[:, :2] for l in lines])
    lo, hi = allp.min(0), allp.max(0)
    span = np.maximum(hi - lo, 1e-9)
    s = min(w / span[0], h / span[1])
    c = (lo + hi) / 2
    return [(np.asarray(l, float)[:, :2] - c) * s for l in lines]


# ---------------- 各種畫法：回傳 (主體 VGroup/Group, 運動動畫的工廠) ----------------

def rosette(p, ch):
    ys = norm01(p["ys"])
    n, mirror = p["n"], p["mirror"]
    sector = 2 * np.pi / n / (2 if mirror else 1)
    C = cols(ch, len(ys))
    paths = []
    for j, y in enumerate(ys):
        u = np.linspace(0, 1, len(y))
        r = 0.75 + 2.2 * y
        base = np.c_[r * np.cos(u * sector), r * np.sin(u * sector)]
        copies = [base] + ([base * [1, -1]] if mirror else [])
        nxt = pal(ch)["c"][(j + 1) % 3]
        for k in range(n):
            for b in copies:
                paths.append(line(b @ rot2(2 * np.pi * k / n).T, C[j], 2.2, smooth=p.get("smooth", False), colors=[C[j], nxt, C[j]]))
    body = glowing(paths)
    return body, lambda: Rotate(body, 2 * np.pi / n, about_point=ART, run_time=2.0, rate_func=smooth)


def polar(p, ch):
    cur = p["curves"]
    rmax = max(np.max(r) for _, r in cur)
    if p.get("dots") is not None:
        rmax = max(rmax, np.max(p["dots"][1]))
    s = RAD / rmax
    C = cols(ch, len(cur))
    paths = []
    for j, (th, r) in enumerate(cur):
        xy = np.c_[s * r * np.cos(th), s * r * np.sin(th)]
        paths.append(line(xy, C[j], 2.4, colors=[C[j], pal(ch)["c"][(j + 1) % 3], C[j]]))
    body = glowing(paths)
    if p.get("dots") is not None:
        th, r = p["dots"]
        body.add(VGroup(*[spark((s * rr * np.cos(t), s * rr * np.sin(t)), pal(ch)["c"][2]) for t, rr in zip(th, r)]))
    return body, lambda: Rotate(body, np.pi / 3, about_point=ART, run_time=2.0, rate_func=smooth)


def curves(p, ch):
    lines = list(p["lines"])
    extra = list(p.get("extra", []))
    if p.get("mirror_x"):
        lines = lines + [np.asarray(l) * [-1, 1] for l in lines]
    allL = lines + extra
    if p.get("rot4"):
        fitted = fit_union(allL, 2.6, 2.6)
        fitted = [f + [1.55, 0] for f in fitted]
        groups = [[f @ rot2(k * np.pi / 2).T for f in fitted] for k in range(4)]
        fitted = [f for g in groups for f in g]
        nl = len(allL)
        is_extra = [(i % nl) >= len(lines) for i in range(len(fitted))]
    else:
        fitted = fit_union(allL, 9.0, 5.4)
        is_extra = [i >= len(lines) for i in range(len(fitted))]
    C = cols(ch, max(len(lines), 2))
    paths = []
    for i, (f, ex) in enumerate(zip(fitted, is_extra)):
        if ex:
            paths.append(line(f, pal(ch)["c"][3], 3.2))
        else:
            c = C[i % len(C)]
            paths.append(line(f, c, 1.8, colors=[c, pal(ch)["c"][(i + 1) % 3]]))
    body = glowing(paths)
    return body, lambda: breathe(body, 0.06)


def trail(p, ch):
    n = p["n"]
    paths0 = [np.asarray(q, float)[:, :2] for q in p["paths"]]
    if p.get("many") or n == 1:
        ctr = np.vstack(paths0).mean(0) if not p.get("many") else np.zeros(2)
        paths0 = [q - ctr for q in paths0]
    rmax = max(np.max(np.hypot(*q.T)) for q in paths0)
    paths0 = [q * (RAD / rmax) for q in paths0]
    C = cols(ch, max(len(paths0) * n, 2))
    paths = []
    i = 0
    for k in range(n):
        R = rot2(2 * np.pi * k / n)
        for q in paths0:
            for sgn in ((1, -1) if p.get("mirror") else (1,)):
                paths.append(line((q * [1, sgn]) @ R.T, C[i % len(C)], 2.0, colors=[C[i % len(C)], pal(ch)["c"][3]]))
            i += 1
    body = glowing(paths, width=1.6)
    return body, lambda: Rotate(body, 2 * np.pi / max(n, 3), about_point=ART, run_time=2.0, rate_func=smooth)


def project(P3, az=np.radians(35), el=np.radians(22)):
    P3 = np.asarray(P3, float)
    x, y, z = P3[:, 0], P3[:, 1], P3[:, 2]
    X = x * np.cos(az) - y * np.sin(az)
    Y = (x * np.sin(az) + y * np.cos(az)) * np.sin(el) + z * np.cos(el)
    return np.c_[X, Y]


def proj3d(p, ch):
    s = RAD * 0.92
    rmax = max(np.max(np.linalg.norm(q, axis=1)) for q in p["paths3"])
    s /= max(rmax, 1e-9)
    c = pal(ch)["c"]
    S = s * (rmax if p.get("frames") is None else 1.0)   # 球的半徑：Bloch 向量長度 ≤ 1／2，畫成剛好包住軌跡
    deco = VGroup(Circle(radius=S).move_to(ART).set_stroke(c[3], 1.2, 0.35))
    eq = np.c_[np.cos(np.linspace(0, 2 * np.pi, 120)), np.sin(np.linspace(0, 2 * np.pi, 120)), np.zeros(120)]
    deco.add(line(project(eq) * S, c[3], 1.0, 0.3))
    for ax in np.eye(3):
        deco.add(line(project(np.array([-ax, ax])) * S, c[3], 1.0, 0.25))
    C = [c[0], c[1], c[2]]
    paths = [line(project(q) * s, C[j % 3], 2.4, smooth=True, colors=[C[j % 3], c[3]]) for j, q in enumerate(p["paths3"])]
    body = VGroup(deco, glowing(paths))
    if p.get("frames") is not None:
        F = p["frames"]
        triad = VGroup(*[Line(ART, ART, stroke_width=5, color=C[j]) for j in range(3)])

        def upd(m, a):
            R = F[min(int(a * (len(F) - 1)), len(F) - 1)]
            for j in range(3):
                tip = project(R[:, j][None])[0] * s
                m[j].put_start_and_end_on(ART, ART + np.r_[tip, 0] + 1e-4)
        body.add(triad)
        return body, lambda: UpdateFromAlphaFunc(triad, upd, run_time=2.0)
    head = spark(project(p["paths3"][0][-1:])[0] * s, c[3], 0.07)
    body.add(head)
    return body, lambda: breathe(head, 0.8, about=None)


def _mosaic_color(v, ch, kind, vmax, ncat):
    c = pal(ch)["c"]
    if kind == "phase":
        h = (np.angle(v) / (2 * np.pi)) % 1.0
        r, g, b = colorsys.hsv_to_rgb(h, 0.65, 1.0)
        return rgb_to_hex((r, g, b)), 0.25 + 0.75 * min(abs(v) / vmax, 1)
    if kind == "cat":
        return AK.ramp([c[0], c[1], c[2], c[3]], max(ncat, 2))[int(v) % max(ncat, 2)], 0.92
    a = min(abs(v) / vmax, 1)
    return (c[0] if v >= 0 else c[1]), (0.06 + 0.9 * a if abs(v) > 1e-9 else 0.05)


def mosaic(p, ch):
    M = np.asarray(p["M"])
    kind = "phase" if np.iscomplexobj(M) else ("cat" if p.get("cat") else "div")
    vmax = np.max(np.abs(M)) or 1
    ncat = int(M.max()) + 1 if kind == "cat" else 0
    R, Cn = M.shape
    cells = VGroup()
    if p["layout"] == "grid":
        sz = min(5.6 / Cn, 5.6 / R)
        for i in range(R):
            for j in range(Cn):
                col, op = _mosaic_color(M[i, j], ch, kind, vmax, ncat)
                sq = Square(side_length=sz * 0.9).set_fill(col, op).set_stroke(col, 0.6, 0.5)
                sq.move_to(ART + np.array([(j - (Cn - 1) / 2) * sz, ((R - 1) / 2 - i) * sz, 0]))
                cells.add(sq)
        body = cells
        return body, lambda: Rotate(body, np.pi / 2, about_point=ART, run_time=2.0, rate_func=smooth)
    n = p.get("n", 1)
    r_in, r_out = 0.6, RAD
    dr = (r_out - r_in) / R
    da = 2 * np.pi / n / Cn
    for k in range(n):
        for i in range(R):
            for j in range(Cn):
                col, op = _mosaic_color(M[i, j], ch, kind, vmax, ncat)
                a0 = 2 * np.pi * k / n + j * da
                s = AnnularSector(inner_radius=r_in + i * dr + 0.02, outer_radius=r_in + (i + 1) * dr - 0.02,
                                  angle=da * 0.94, start_angle=a0 + da * 0.03)
                s.set_fill(col, op).set_stroke(col, 0.5, 0.4).shift(ART)
                cells.add(s)
    body = cells
    return body, lambda: Rotate(body, 2 * np.pi / n if n > 1 else np.pi / 3, about_point=ART, run_time=2.0, rate_func=smooth)


def mosaics(p, ch):
    Ms = p["Ms"]
    out = VGroup()
    m = len(Ms)
    for idx, M in enumerate(Ms):
        M = np.asarray(M, float)
        R, Cn = M.shape
        sz = 0.95 / max(R, Cn) * (1.6 if p["layout"] == "grid" else 1.5)
        g = VGroup()
        vmax = np.max(np.abs(M)) or 1
        for i in range(R):
            for j in range(Cn):
                col, op = _mosaic_color(M[i, j], ch, "div", vmax, 0)
                g.add(Square(side_length=sz * 0.88).set_fill(col, op).set_stroke(col, 0.5, 0.4)
                      .move_to([(j - (Cn - 1) / 2) * sz, ((R - 1) / 2 - i) * sz, 0]))
        if p["layout"] == "grid":
            q = int(np.ceil(np.sqrt(m)))
            pos = np.array([((idx % q) - (q - 1) / 2) * 1.95, ((q - 1) / 2 - idx // q) * 1.95, 0])
        else:
            a = np.pi / 2 - 2 * np.pi * idx / m
            pos = 2.15 * np.array([np.cos(a), np.sin(a), 0])
        out.add(g.move_to(ART + pos))
    ring = Circle(radius=2.15).move_to(ART).set_stroke(pal(ch)["c"][3], 1.0, 0.3) if p["layout"] != "grid" else VGroup()
    body = VGroup(ring, out)
    if p["layout"] == "grid":
        return body, lambda: LaggedStart(*[Rotate(g, np.pi / 2) for g in out], lag_ratio=0.08, run_time=2.0)
    return body, lambda: Rotate(out, 2 * np.pi / m, about_point=ART, run_time=2.0, rate_func=smooth)


def levels_old(p, ch):
    C = p["cols"]
    allE = np.concatenate([np.asarray(c, float) for c in C])
    lo, hi = allE.min(), allE.max()
    y = lambda e: -2.4 + 5.0 * (e - lo) / (hi - lo + 1e-12)
    xs = np.linspace(-3.6, 3.6, len(C))
    c = pal(ch)["c"]
    bars, links = VGroup(), VGroup()
    pos = []
    for k, (x, col) in enumerate(zip(xs, C)):
        row = []
        for e in col:
            pt = np.array([x, y(e)])
            bars.add(AK.glow(line(np.array([pt - [0.6, 0], pt + [0.6, 0]]), c[k % 3], 3.0)))
            row.append(pt)
        pos.append(row)
    for k in range(len(C) - 1):
        for a, b in zip(pos[k], pos[k + 1]):
            links.add(DashedLine(ART + np.r_[a + [0.6, 0], 0], ART + np.r_[b - [0.6, 0], 0], dash_length=0.06).set_stroke(c[3], 1.0, 0.45))
    body = VGroup(bars, links)
    return body, lambda: LaggedStart(*[ShowCreation(l) for l in links], lag_ratio=0.02, run_time=2.0)


def levels(p, ch):
    """能階曼陀羅：每一欄是一個扇區裡的同心圓弧（半徑＝能量），相鄰扇區依序用弧線相連。"""
    C = p["cols"]
    m = len(C)
    allE = np.concatenate([np.asarray(c, float) for c in C])
    lo, hi = allE.min(), allE.max()
    rr = lambda e: 0.7 + 2.25 * (e - lo) / (hi - lo + 1e-12)
    sec, gap = 2 * np.pi / m, 0.16
    c = pal(ch)["c"]
    arcs, links = VGroup(), VGroup()
    for k, col in enumerate(C):
        a0 = np.pi / 2 + k * sec + gap
        for e in col:
            arcs.add(Arc(radius=rr(e), start_angle=a0, angle=sec - 2 * gap, arc_center=ART).set_stroke(c[k % 3], 3.0))
    for k in range(m):
        a_end = np.pi / 2 + k * sec + sec - gap
        a_beg = np.pi / 2 + (k + 1) * sec + gap
        for e1, e2 in zip(C[k], C[(k + 1) % m]):
            p1 = ART + rr(e1) * np.array([np.cos(a_end), np.sin(a_end), 0])
            p2 = ART + rr(e2) * np.array([np.cos(a_beg), np.sin(a_beg), 0])
            links.add(CubicBezier(p1, p1 + 0.45 * np.array([-np.sin(a_end), np.cos(a_end), 0]),
                                  p2 - 0.45 * np.array([-np.sin(a_beg), np.cos(a_beg), 0]), p2).set_stroke(c[3], 1.2, 0.55))
    body = VGroup(glowing(list(arcs)), links)
    return body, lambda: Rotate(body, sec, about_point=ART, run_time=2.0, rate_func=smooth)


def _cmap(ch):
    c = pal(ch)["c"]
    stops = [AK.hexrgb(pal(ch)["bg"][1]) / 255, AK.hexrgb(c[1]) / 255, AK.hexrgb(c[0]) / 255, AK.hexrgb(c[3]) / 255]
    def f(t):
        t = np.clip(t, 0, 1) * (len(stops) - 1)
        i = np.minimum(t.astype(int), len(stops) - 2)
        w = (t - i)[..., None]
        S = np.array(stops)
        return S[i] * (1 - w) + S[i + 1] * w
    return f


def field(p, ch):
    Z = np.asarray(p["Z"], float)
    if p.get("polar"):
        N = 480
        yy, xx = np.mgrid[-1:1:N * 1j, -1:1:N * 1j]
        rr, aa = np.hypot(xx, yy), np.mod(np.arctan2(yy, xx), 2 * np.pi)
        bi = np.clip((rr * (Z.shape[0] - 1)).astype(int), 0, Z.shape[0] - 1)
        gi = np.clip((aa / (2 * np.pi) * (Z.shape[1] - 1)).astype(int), 0, Z.shape[1] - 1)
        Zi = Z[bi, gi]
        mask = rr <= 1
    else:
        Zi = Z
        n0, n1 = Z.shape
        yy, xx = np.mgrid[-1:1:n0 * 1j, -1:1:n1 * 1j]
        mask = np.hypot(xx, yy) <= 1
    t = (Zi - Zi[mask].min()) / (Zi[mask].max() - Zi[mask].min() + 1e-12)
    bands = 0.5 + 0.5 * np.cos(2 * np.pi * 9 * t)   # 等高線紋
    rgb = _cmap(ch)(t ** 0.8) * (0.78 + 0.22 * bands[..., None])
    alpha = np.where(mask, 1.0, 0.0)
    img = np.dstack([rgb, alpha[..., None]]) * 255
    IMG.mkdir(parents=True, exist_ok=True)
    key = hashlib.md5(Zi.tobytes() + ch.to_bytes(1, "little") + b"disk").hexdigest()[:10]
    fn = IMG / f"field_{key}.png"
    if not fn.exists():
        Image.fromarray(img.astype(np.uint8)[::-1] if not p.get("polar") else img.astype(np.uint8)).save(fn)
    im = ImageMobject(str(fn), height=2 * RAD * 0.98).move_to(ART)
    body = Group(im)
    if p.get("vec") is not None:
        # 墨西哥帽的溝：沿半徑的平均值最低處
        n0 = Z.shape[0]
        yy, xx = np.mgrid[0:n0, 0:n0]
        rr = np.hypot(xx - (n0 - 1) / 2, yy - (n0 - 1) / 2) / ((n0 - 1) / 2)
        prof = [Z[(rr > a) & (rr < a + 0.02)].mean() for a in np.arange(0.05, 0.95, 0.02)]
        r0 = (0.05 + 0.02 * int(np.argmin(prof)) + 0.01) * RAD * 0.98
        c = pal(ch)["c"]
        body.add(Circle(radius=r0).move_to(ART).set_stroke(c[3], 2.0, 0.8))
        arrows = VGroup()
        for ph, v in list(zip(p["phi"], p["vec"]))[::4]:
            base = ART + r0 * np.array([np.cos(ph), np.sin(ph), 0])
            v = np.asarray(v, float) / (np.linalg.norm(v) + 1e-12) * 0.42
            arrows.add(Arrow(base - np.r_[v, 0] / 2, base + np.r_[v, 0] / 2, buff=0, stroke_width=3, color=c[2]))
        body.add(arrows)
        return body, lambda: LaggedStart(*[Indicate(a, color=c[3], scale_factor=1.3) for a in arrows], lag_ratio=0.06, run_time=2.0)
    return body, lambda: Rotate(im, np.pi / 2, about_point=ART, run_time=2.0, rate_func=smooth)


def points(p, ch):
    P = np.asarray(p["P"], float)
    c = pal(ch)["c"]
    box = (8.4, 5.2) if p.get("scatter") else (5.4, 5.0)
    if p.get("scatter"):
        lo, hi = P.min(0), P.max(0)
        Q = (P - (lo + hi) / 2) / np.maximum(hi - lo, 1e-12) * np.array(box)
    else:
        Q = fit_union([P], *box)[0]
    s = np.asarray(p["s"], float)
    rad = (0.06 + 0.11 * np.sqrt(s / s.max())) if not p.get("scatter") else np.full(len(s), 0.045)
    if p.get("c") is not None:
        ncat = int(np.max(p["c"])) + 1
        palc = AK.ramp([c[0], c[1], c[2], c[3]], max(ncat, 2))
        colors = [palc[int(k)] for k in p["c"]]
    else:
        colors = [c[i % 3] for i in range(len(Q))]
    dots = VGroup(*[spark(q, col, r) for q, col, r in zip(Q, colors, rad)])
    body = VGroup(dots)
    if p.get("labels"):
        body.add(VGroup(*[Text(t, font=MONO, font_size=18).set_color(c[3]).move_to(ART + np.r_[q, 0] + DOWN * 0.38)
                          for q, t in zip(Q, p["labels"])]))
    if p.get("arrows") is not None:
        A = np.asarray(p["arrows"], float)
        sc = (Q.max(0) - Q.min(0)).max() / (P.max(0) - P.min(0)).max()
        cen = ART + np.r_[(Q.max(0) + Q.min(0)) / 2 - (P.max(0) + P.min(0)) / 2 * sc, 0]
        body.add(VGroup(*[Arrow(cen, cen + np.r_[a * sc, 0], buff=0, stroke_width=3, color=c[3]) for a in A]))
        return body, lambda: Rotate(body, np.pi / 3, about_point=cen, run_time=2.0, rate_func=smooth)
    return body, lambda: LaggedStart(*[breathe(d, 0.6, about=None, T=0.8) for d in dots], lag_ratio=1.2 / max(len(dots), 1), run_time=2.0)


DRAW = dict(rosette=rosette, polar=polar, curves=curves, trail=trail, proj3d=proj3d, mosaic=mosaic,
            mosaics=mosaics, levels=levels, field=field, points=points)


def intro_anim(body, kind):
    """生成動畫：線條用 ShowCreation，色塊與光點用 LaggedStart。"""
    if kind in ("mosaic", "mosaics", "points"):
        fam = body if kind != "mosaics" else Group(body[0], *body[1])
        return LaggedStart(*[FadeIn(m, scale=2.0) for m in fam], lag_ratio=min(0.9 / max(len(fam), 1), 0.08), run_time=2.2)
    if kind == "field":
        return LaggedStart(*[FadeIn(m) for m in body], lag_ratio=0.35, run_time=2.2)
    if kind == "levels":
        return LaggedStart(*[ShowCreation(b) for b in body[0]], ShowCreation(body[1]), lag_ratio=0.03, run_time=2.2)
    return ShowCreation(body, lag_ratio=0.12 if kind == "curves" else 0.02, run_time=2.4)
