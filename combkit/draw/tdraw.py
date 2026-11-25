# 由 combkit/tools/sync_from_tu_dg.py 從 tu_dg 專案的 codes/utils/tdraw.py 複製；請改 tu_dg 那份再同步。
r"""
tdraw.py —— tu_dg 的畫圖元件（ManimGL 1.7.2；數學由 utils\dg_core.py 算；由 tu_manifolds 複製，類別都還在，場景代理人看 notes\tdraw_cheatsheet.md 就夠）

（相對路徑以 manim\projects\tu_dg\codes\ 為基準。）場景裡記作 TD：from utils import tdraw as TD

    TD.COLORS                                 配色：chart 藍、chart2 橘、transition 紫、form 綠、vector 黃、point 紅、manifold 灰
    TD.eq_tag("Lemma 1.4", mob)               書上的編號／頁碼（灰色小字），放在公式旁；TD.page_tag("p. 26") 右下角
    TD.View3D、TD.SphereView、TD.projected_curve   直接轉出 combkit.draw.sym_draw 的 3D 投影工具（不用 Surface／Sphere）
    TD.sphere_wire(view, radius, lats, n_lon)  經緯線（前亮後淡）；TD.torus_wire(view, R, r, n_u, n_v)
    TD.grid(xr, yr, step, center, scale)       平面網格線（VGroup）；TD.mapped_grid(f, xr, yr, step, center, scale, n=40)
                                              把網格線逐點送進 f:(x, y) → (X, Y)（座標卡、轉移函數的「變形網格」）
    TD.perm_strings(perm, width, height)       置換的「繩子圖」：上排 1..k 連到下排 σ(i)；交叉數 = 逆序數
    TD.parallelogram(v, w, origin, scale)      v、w 張成的平行四邊形（有號面積 = det；負的畫成另一種顏色）
    TD.covector_lines(a, c_values, center, scale, half)  餘向量 a 的等值線 a·x = c（看成「一疊平行線」）
    TD.arrow(p, v, scale, color)               從 p 出發的向量箭頭（畫面座標 = center + scale·座標）
    TD.field_arrows(X, xr, yr, step, center, scale, length)  平面向量場 X(p) 的箭頭圖（長度縮到 ≤ length；零向量略過；≤ 80 支）
    TD.curve2d(pts, center, scale, color, width)   座標點列 → 畫面折線（積分曲線、參數曲線；自動抽樣到 ≤ 200 點）
    TD.plane_patch(view, p, t1, t2, half, color)   3D 切平面：p ± half·t1 ± half·t2 的四邊形，投影到 2D
    TD.surface_wire(view, P, ur, vr, nu, nv)   參數曲面 P(u, v) 的線框（前亮後淡）；TD.surface_patch(view, P, ur, vr, color, opacity) 填色的一小塊
    TD.mobius_wire(view, half)                 Möbius 帶（tu_ch6 的 Φ，|s| ≤ half）的線框
    TD.orient_loop(center, radius, ccw, color) 小圓箭頭（定向；ccw=False 順時針）
    TD.wire_surface(view, S, ur, vr, nu, nv)   參數曲面線框（WireSurface：向量化，朝鏡頭的面亮、背面淡，一個物件兩條 VMobject；S 是 DG.Surface 或吃陣列的 P(U, V)）；
                                              .redraw(P=None)：換曲面或改 view 之後重算，形變、繞鏡頭都用它
    TD.k_mesh(view, S, ur, vr, nu, nv, vmax)   依 K 上色的網格（KMesh：每格一個多邊形，遠的先畫；cull=True 只畫 N 朝鏡頭的格）；TD.k_color(val, vmax) 負紅、0 灰、正綠
第 7 章（代數畫面；都是 VGroup 子類別，屬性見各類別的 docstring）：
    TD.SpaceBox(dim, label)                    向量空間 = dim 格直排；.cells、.part(i, j)（核／像上色）；dim = 0 畫一條灰線
    TD.ComplexBoxes(dims, names, ranks)        cochain 複形／正合列的方塊圖：每欄分成 im（綠）、H（黃）、往前送（藍），帶子連到下一欄的 im；
                                              ranks=None 表示正合（r_k = d_k − r_{k−1}）；.im(k)、.hom(k)、.fwd(k)、.band(k)
    TD.CDGrid(rows, h_labels, v_labels)        交換圖格子；.node(r, c)、.h(r, c)、.v(r, c)、.tag_h、.tag_v、.route(cells)（給 MoveAlongPath 的折線）
    TD.SnakeLES(rows)                          長正合列（蛇形換行）：每列尾 S 形接到上一列頭；.link(r)、.tag_link(r)
    TD.TexTable(rows)                          Tex 表格（"zh:中文" 用 Text）；.cell(r, c)、.row(r)、.col(c)
    TD.arc(a0, a1, radius, center)、TD.circle_graph(fn, center, radius, gain)   圓弧；圓周上的函數圖 r = R + gain·fn(θ)（外凸＝正）
    TD.CircleCover(center, radius)             Fig. 26.2 的覆蓋：.base、.U（左弧）、.V（右弧）、.A（上）、.B（下）、.tags
    TD.torus_point(u, v, R, r, upright)、TD.TorusCut(view, ...)、TD.tube_circle、TD.long_circle   Fig. 28.1：立著的環面切上下兩拱 .U、.V，交集 .A、.B
    TD.GenusOutline(g, center)                 虧格 g 曲面的平面示意（Fig. 28.3–28.4）；.outer、.holes、.loop(q)（在 x = q 繞頸的圈）、.h(q)
    TD.PolygonWord(word, center, radius)       多邊形字：邊 0 在頂、順時針讀，+ 是箭頭順讀向（Fig. 28.5、28.9）；.edge(i)、.tag(i)、.vert(i)、.corner_dots(classes)
附錄（§A–§E；類別的 .set_rotation(R) 用 UpdateFromAlphaFunc 驅動，不要 always_redraw）：
    TD.RealLine(xr, width, center, step)       實數線：.p(x, lift)、.interval(a, b, lift, left_open, right_open, color)（開端空心、閉端實心；None 延伸到盡頭）、.point(x, lift, color, hollow=)
    TD.FiniteSpace(names, center, radius)      有限拓撲空間：.pts、.dot(x)、.tag(x)、.blob(subset, color)（凸包泡泡）、.blobs(family, colors)（一族開集，大的墊底）
    TD.line3d(view, a, b, color)、TD.arrow3d(view, a, b, color)   3D 線段、箭頭投影（箭頭對著鏡頭時畫成小點）
    TD.Frame3D(view, R, origin, length)        旋轉中的右手座標架：.arrows、.tags、.set_rotation(R)（R 是 3×3 矩陣，直行是三軸的像）
    TD.Brick3D(view, R, origin, size)          六面異色的實心磚（只畫朝向鏡頭的面，凸體所以遮擋正確）：.set_rotation(R)；看得出朝向，給四元數旋轉用
    TD.shell(rin, rout, center, color, opacity, wobble)   環帶（Fig. C.1）；rin = 0 是圓盤；wobble > 0 邊界帶一點波浪
    TD.mat_tex、TD.mat_entry、TD.mat_row、TD.mat_col     矩陣（直接轉出 combkit.draw.sym_draw）：mat_entry(m, i, j) 取一格上色

檔尾自我測試：python utils/tdraw.py（在 codes\ 裡）。
"""
import sys
from pathlib import Path

import numpy as np


from manimlib import *  # noqa: E402,F401,F403

from combkit.draw.sym_draw import SphereView, View3D, mat_col, mat_entry, mat_row, mat_tex, projected_curve  # noqa: E402,F401

COLORS = {
    "chart": "#58C4DD", "chart2": "#F0AC5F", "transition": "#B189E0", "form": "#83C167", "vector": "#FFD166",
    "point": "#FC6255", "manifold": "#8A939E", "neg": "#E8505B", "pos": "#2F9E6B", "grid": "#3A3F47",
}


def eq_tag(text, mob, direction=RIGHT, buff=0.3, font_size=20):
    return Text(text, font="Microsoft JhengHei", font_size=font_size, color=GREY_B).next_to(mob, direction, buff=buff)


def page_tag(text, font_size=18):
    return Text(text, font="Microsoft JhengHei", font_size=font_size, color=GREY_B).to_corner(DR, buff=0.3).shift(0.55 * UP)


def _pt(center, scale, xy):
    return np.array([center[0] + scale * xy[0], center[1] + scale * xy[1], 0.0])


def sphere_wire(view, radius=1.6, lats=(-60, -30, 0, 30, 60), n_lon=8, color=GREY_B, width=1.2, back=0.25):
    out = VGroup()
    for la in lats:
        t = np.radians(la)
        pts = [radius * np.array([np.cos(t) * np.cos(s), np.cos(t) * np.sin(s), np.sin(t)]) for s in np.linspace(0, TAU, 97)]
        out.add(projected_curve(pts, view, color=color, width=width, back=back))
    for k in range(n_lon):
        s = PI * k / n_lon
        pts = [radius * np.array([np.cos(t) * np.cos(s), np.cos(t) * np.sin(s), np.sin(t)]) for t in np.linspace(0, TAU, 97)]
        out.add(projected_curve(pts, view, color=color, width=width, back=back))
    return out


def torus_wire(view, R=1.6, r=0.6, n_u=12, n_v=8, color=GREY_B, width=1.2, back=0.25):
    def P(u, v):
        return np.array([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)])
    out = VGroup()
    for k in range(n_u):
        u = TAU * k / n_u
        out.add(projected_curve([P(u, v) for v in np.linspace(0, TAU, 61)], view, color=color, width=width, back=back))
    for k in range(n_v):
        v = TAU * k / n_v
        out.add(projected_curve([P(u, v) for u in np.linspace(0, TAU, 121)], view, color=color, width=width, back=back))
    return out


def grid(xr=(-2, 2), yr=(-2, 2), step=0.5, center=ORIGIN, scale=1.0, color=COLORS["grid"], width=1.0):
    out = VGroup()
    for x in np.arange(xr[0], xr[1] + 1e-9, step):
        out.add(Line(_pt(center, scale, (x, yr[0])), _pt(center, scale, (x, yr[1]))).set_stroke(color, width))
    for y in np.arange(yr[0], yr[1] + 1e-9, step):
        out.add(Line(_pt(center, scale, (xr[0], y)), _pt(center, scale, (xr[1], y))).set_stroke(color, width))
    return out


def mapped_grid(f, xr=(-1, 1), yr=(-1, 1), step=0.25, center=ORIGIN, scale=1.0, n=40, color=COLORS["chart"], width=1.5):
    """f 回傳 None 的點會切斷那條線（例如不在定義域裡）。"""
    out = VGroup()

    def add_line(pts):
        run = []
        for q in pts:
            img = f(*q)
            if img is None:
                if len(run) > 1:
                    out.add(VMobject().set_points_as_corners(run).set_stroke(color, width))
                run = []
            else:
                run.append(_pt(center, scale, img))
        if len(run) > 1:
            out.add(VMobject().set_points_as_corners(run).set_stroke(color, width))
    for x in np.arange(xr[0], xr[1] + 1e-9, step):
        add_line([(x, y) for y in np.linspace(yr[0], yr[1], n)])
    for y in np.arange(yr[0], yr[1] + 1e-9, step):
        add_line([(x, y) for x in np.linspace(xr[0], xr[1], n)])
    return out


def perm_strings(perm, width=3.0, height=1.6, center=ORIGIN, color=COLORS["chart"], font_size=28):
    """上排 i 連到下排 σ(i)（perm 0 起算）。回傳 VGroup(上排數字, 下排數字, 繩子)；繩子用 smooth 曲線。"""
    k = len(perm)
    xs = np.linspace(-width / 2, width / 2, k) if k > 1 else np.array([0.0])
    top = VGroup(*[Tex(str(i + 1), font_size=font_size).move_to(center + np.array([xs[i], height / 2 + 0.3, 0])) for i in range(k)])
    bot = VGroup(*[Tex(str(i + 1), font_size=font_size).move_to(center + np.array([xs[i], -height / 2 - 0.3, 0])) for i in range(k)])
    ropes = VGroup()
    for i in range(k):
        a = center + np.array([xs[i], height / 2, 0])
        b = center + np.array([xs[perm[i]], -height / 2, 0])
        ropes.add(CubicBezier(a, a + 0.5 * height * DOWN, b + 0.5 * height * UP, b).set_stroke(color, 3))
    return VGroup(top, bot, ropes)


def parallelogram(v, w, origin=ORIGIN, scale=1.0, width=3.0):
    v3, w3 = np.array([v[0], v[1], 0.0]) * scale, np.array([w[0], w[1], 0.0]) * scale
    det = v[0] * w[1] - v[1] * w[0]
    col = COLORS["pos"] if det >= 0 else COLORS["neg"]
    poly = Polygon(origin, origin + v3, origin + v3 + w3, origin + w3).set_stroke(col, width).set_fill(col, 0.3)
    return poly


def covector_lines(a, c_values=(-2, -1, 0, 1, 2), center=ORIGIN, scale=1.0, half=2.5, color=COLORS["form"], width=2.0):
    """a = (a_1, a_2) ≠ 0：等值線 a_1 x + a_2 y = c 夾在 [−half, half]² 裡（座標單位）。"""
    a = np.asarray(a, float)
    nrm = float(a @ a)
    tdir = np.array([-a[1], a[0]]) / np.sqrt(nrm)
    out = VGroup()
    for c in c_values:
        p0 = a * c / nrm
        ts = np.linspace(-3 * half, 3 * half, 241)
        pts = [p0 + t * tdir for t in ts]
        pts = [p for p in pts if abs(p[0]) <= half + 1e-9 and abs(p[1]) <= half + 1e-9]
        if len(pts) > 1:
            out.add(Line(_pt(center, scale, pts[0]), _pt(center, scale, pts[-1])).set_stroke(color, width))
    return out


def arrow(p, v, center=ORIGIN, scale=1.0, color=COLORS["vector"], width=4.0):
    a, b = _pt(center, scale, p), _pt(center, scale, (p[0] + v[0], p[1] + v[1]))
    return Arrow(a, b, buff=0, stroke_width=width).set_color(color)


def field_arrows(X, xr=(-2, 2), yr=(-2, 2), step=0.5, center=ORIGIN, scale=1.0, length=0.4, color=COLORS["vector"], width=2.5):
    pts = [(x, y) for x in np.arange(xr[0], xr[1] + 1e-9, step) for y in np.arange(yr[0], yr[1] + 1e-9, step)]
    assert len(pts) <= 80, f"箭頭太多：{len(pts)}"
    vals = [np.asarray(X(np.array(q, float)), float) for q in pts]
    vmax = max(float(np.linalg.norm(v)) for v in vals) or 1.0
    out = VGroup()
    for q, v in zip(pts, vals):
        n = float(np.linalg.norm(v))
        if n < 1e-9:
            continue
        a = _pt(center, scale, q)
        b = a + np.array([v[0], v[1], 0.0]) / vmax * length * scale
        out.add(Arrow(a, b, buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.35).set_color(color))
    return out


def curve2d(pts, center=ORIGIN, scale=1.0, color=COLORS["chart"], width=3.0, max_points=200):
    pts = np.asarray(pts, float)
    if len(pts) > max_points:
        pts = pts[np.linspace(0, len(pts) - 1, max_points).astype(int)]
    return VMobject().set_points_as_corners([_pt(center, scale, q) for q in pts]).set_stroke(color, width)


def plane_patch(view, p, t1, t2, half=0.6, color=COLORS["form"], opacity=0.25, width=2.0):
    p, t1, t2 = (np.asarray(v, float) for v in (p, t1, t2))
    corners = [view.project(p + half * (s * t1 + u * t2)) for s, u in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
    return Polygon(*corners).set_stroke(color, width).set_fill(color, opacity)


def surface_wire(view, P, ur=(0, 1), vr=(0, 1), nu=12, nv=8, color=GREY_B, width=1.2, back=0.25, n=61):
    out = VGroup()
    for u in np.linspace(ur[0], ur[1], nu + 1):
        out.add(projected_curve([P(u, v) for v in np.linspace(vr[0], vr[1], n)], view, color=color, width=width, back=back))
    for v in np.linspace(vr[0], vr[1], nv + 1):
        out.add(projected_curve([P(u, v) for u in np.linspace(ur[0], ur[1], n)], view, color=color, width=width, back=back))
    return out


def surface_patch(view, P, ur=(0, 1), vr=(0, 1), color=COLORS["form"], opacity=0.3, width=1.5, n=12):
    edge = [(u, vr[0]) for u in np.linspace(ur[0], ur[1], n)] + [(ur[1], v) for v in np.linspace(vr[0], vr[1], n)]
    edge += [(u, vr[1]) for u in np.linspace(ur[1], ur[0], n)] + [(ur[0], v) for v in np.linspace(vr[1], vr[0], n)]
    return Polygon(*[view.project(np.asarray(P(u, v), float)) for u, v in edge]).set_stroke(color, width).set_fill(color, opacity)


def mobius_wire(view, half=0.5, nu=48, nv=4, color=GREY_B, width=1.2, back=0.25):
    def P(t, s):
        r = 1 + s * np.cos(t / 2)
        return np.array([r * np.cos(t), r * np.sin(t), s * np.sin(t / 2)])
    return surface_wire(view, P, (0, TAU), (-half, half), nu, nv, color, width, back, n=97)


def _project_all(view, pts):
    """view.project 的向量化版：(...,3) → 畫面座標 (...,3)。"""
    w = np.asarray(pts, float) @ view.matrix().T
    w = view.scale * w
    w[..., 2] = 0.0
    return w + view.center


def _surf_points(P, U, V):
    f = getattr(P, "r", P)
    try:
        out = np.asarray(f(U, V), float)
        if out.shape == U.shape + (3,):
            return out
    except Exception:  # noqa: BLE001        # 不吃陣列的 P：退回逐點
        pass
    return np.array([np.asarray(f(a, b), float) for a, b in zip(U.ravel(), V.ravel())]).reshape(U.shape + (3,))


def _path_points(runs):
    """多條折線 → 一條 VMobject 的點列（段間靠「句柄貼在前一段終點」斷開，同 VMobject.start_new_path）。"""
    chunks = []
    for r in runs:
        q = np.empty((2 * len(r) - 1, 3))
        q[0::2] = r
        q[1::2] = 0.5 * (r[:-1] + r[1:])
        if chunks:
            chunks.append(chunks[-1][-1:])
        chunks.append(q)
    return np.vstack(chunks) if chunks else np.zeros((3, 3))


class WireSurface(VGroup):
    """參數曲面線框。S：DG.Surface 或吃陣列的 P(U, V) → (...,3)。u = 常數 nu+1 條、v = 常數 nv+1 條，每條 n 點。
    亮暗看該點的面朝不朝鏡頭（不是看深度，環面內圈也對）；back 是背面的不透明度。.near_part、.far_part 兩條 VMobject。
    形變：UpdateFromAlphaFunc(w, lambda m, a: m.redraw(lambda U, V: DG.X_alpha(U, V, a * PI / 2)))。
    繞鏡頭：改 view.theta 後 w.redraw()。不要 always_redraw。"""

    def __init__(self, view, S, ur=(0, TAU), vr=(0, TAU), nu=16, nv=24, n=61, color=GREY_B, width=1.2, back=0.25, facing=True):
        super().__init__()
        self.view, self.P, self.facing = view, S, facing
        a, b = np.linspace(ur[0], ur[1], nu + 1), np.linspace(vr[0], vr[1], nv + 1)
        ss, tt = np.linspace(ur[0], ur[1], n), np.linspace(vr[0], vr[1], n)
        U1, V1 = np.meshgrid(a, tt, indexing="ij")          # u = 常數的線
        U2, V2 = np.meshgrid(ss, b, indexing="ij")          # v = 常數的線（第 0 軸沿線）
        self.grids = [(U1, V1), (U2.T, V2.T)]
        self.h = 1e-3 * max(ur[1] - ur[0], vr[1] - vr[0])
        self.outer = None
        self.near_part, self.far_part = VMobject(), VMobject()
        self.add(self.far_part, self.near_part)
        self.redraw()
        self.far_part.set_stroke(color, width, back if facing else 1.0)
        self.near_part.set_stroke(color, width, 1.0)

    def _facing(self, U, V, pts, P):
        n = np.cross(_surf_points(P, U + self.h, V) - _surf_points(P, U - self.h, V),
                     _surf_points(P, U, V + self.h) - _surf_points(P, U, V - self.h))
        d = self.view.matrix()[2]
        if self.outer is None:                              # 記住哪一側算正面，形變途中不翻面
            c = pts.reshape(-1, 3).mean(axis=0)
            nu = n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-12)
            m = float(np.mean(np.sum(nu * (pts - c), axis=-1)))
            self.outer = np.sign(m) if abs(m) > 0.1 * float(np.std(pts)) else np.sign(float(np.mean(nu @ d))) or 1.0
        return self.outer * (n @ d) >= 0

    def redraw(self, P=None):
        if P is not None:
            self.P = P
        near, far = [], []
        for U, V in self.grids:
            pts = _surf_points(self.P, U, V)
            q = _project_all(self.view, pts)
            mask = self._facing(U, V, pts, self.P) if self.facing else np.ones(U.shape, bool)
            for row, flag in zip(q, mask):
                cut = np.flatnonzero(flag[1:] != flag[:-1]) + 1
                i0 = 0
                for i1 in [*cut, len(row)]:
                    run = row[i0:min(i1 + 1, len(row))]
                    if len(run) > 1:
                        (near if flag[i0] else far).append(run)
                    i0 = i1
        self.near_part.set_points(_path_points(near))
        self.far_part.set_points(_path_points(far))
        return self


def wire_surface(view, S, ur=(0, TAU), vr=(0, TAU), nu=16, nv=24, n=61, color=GREY_B, width=1.2, back=0.25, facing=True):
    return WireSurface(view, S, ur, vr, nu, nv, n, color, width, back, facing)


def k_color(val, vmax=1.0):
    """K 的色階：負 COLORS["neg"]、0 灰、正 COLORS["pos"]；|val| ≥ vmax 飽和。"""
    a = float(np.clip(val / vmax, -1, 1))
    return interpolate_color(COLORS["manifold"], COLORS["pos"] if a >= 0 else COLORS["neg"], abs(a))


class KMesh(VGroup):
    """依 K 上色的網格。S：DG.Surface（用 S.r、S.K、S.N）；或給 K=函數(U, V) 換成別的量（例如主曲率）。每格一個多邊形，遠的先畫。
    cull=True 丟掉 N 背對鏡頭的格：只給外法向的封閉曲面（DG.torus、DG.sphere）；開曲面用 cull=False。
    nu×nv 別超過 60×30；這是靜態圖，換鏡頭呼叫 .redraw()（每次幾百個多邊形，不要逐格動畫）。"""

    def __init__(self, view, S, ur=(0, TAU), vr=(0, TAU), nu=48, nv=24, vmax=1.0, opacity=0.9, stroke=0.0, K=None, cull=True):
        super().__init__()
        self.view, self.S, self.vmax, self.opacity, self.stroke, self.Kf, self.cull = view, S, vmax, opacity, stroke, K or S.K, cull
        self.a, self.b = np.linspace(ur[0], ur[1], nu + 1), np.linspace(vr[0], vr[1], nv + 1)
        self.redraw()

    def redraw(self):
        A, B = np.meshgrid(self.a, self.b, indexing="ij")
        pts = self.S.r(A, B)
        q = _project_all(self.view, pts)
        cA, cB = 0.5 * (A[:-1, :-1] + A[1:, 1:]), 0.5 * (B[:-1, :-1] + B[1:, 1:])
        d = self.view.matrix()[2]
        depth, vals = self.S.r(cA, cB) @ d, self.Kf(cA, cB)
        keep = self.S.N(cA, cB) @ d >= 0 if self.cull else np.ones(cA.shape, bool)
        idx = np.argwhere(keep)
        order = np.argsort(depth[keep])
        self.set_submobjects([])
        for i, j in idx[order]:
            poly = VMobject().set_points_as_corners(np.array([q[i, j], q[i + 1, j], q[i + 1, j + 1], q[i, j + 1], q[i, j]]))
            col = k_color(vals[i, j], self.vmax)
            poly.set_fill(col, self.opacity).set_stroke(col, self.stroke if self.stroke else 0.6, self.opacity)
            self.add(poly)
        return self


def k_mesh(view, S, ur=(0, TAU), vr=(0, TAU), nu=48, nv=24, vmax=1.0, opacity=0.9, stroke=0.0, K=None, cull=True):
    return KMesh(view, S, ur, vr, nu, nv, vmax, opacity, stroke, K, cull)


def orient_loop(center=ORIGIN, radius=0.3, ccw=True, color=COLORS["vector"], width=3.0):
    c = np.asarray(center, float)
    a = (PI / 6, 11 * PI / 6) if ccw else (5 * PI / 6, -5 * PI / 6)
    pts = [c + radius * np.array([np.cos(t), np.sin(t), 0]) for t in np.linspace(a[0], a[1], 40)]
    arc = VMobject().set_points_as_corners(pts).set_stroke(color, width)
    d = pts[-1] - pts[-2]
    d = d / np.linalg.norm(d)
    n = np.array([-d[1], d[0], 0])
    s = 0.45 * radius
    tip = Polygon(pts[-1] + d * s * 0.6, pts[-1] - d * s * 0.4 + n * s * 0.5, pts[-1] - d * s * 0.4 - n * s * 0.5)
    return VGroup(arc, tip.set_stroke(color, 0).set_fill(color, 1))


# ============================================================================= 第 7 章：代數畫面
class SpaceBox(VGroup):
    """向量空間 = dim 個小格直排（編號由下往上 0..dim−1）；center 是格子欄的中心，label 放在正下方。dim = 0 時畫一條灰線（.cells 是空的）。
    .cells、.tag（Tex 或 None）、.part(i, j)（第 i..j−1 格的 VGroup，拿去 .animate.set_fill）。"""

    def __init__(self, dim, label=None, cell=0.36, width=0.6, color=COLORS["chart"], center=ORIGIN, opacity=0.15, font_size=26, stroke=1.2):
        super().__init__()
        self.dim = dim
        self.cell_h = cell
        c = np.asarray(center, float)
        self.cells = VGroup()
        for k in range(dim):
            y = c[1] + (k - (dim - 1) / 2) * cell
            self.cells.add(Rectangle(width=width, height=cell).move_to([c[0], y, 0]).set_stroke(color, stroke).set_fill(color, opacity))
        self.add(self.cells)
        self.stub = None
        if dim == 0:
            self.stub = Line(c + width / 2 * LEFT, c + width / 2 * RIGHT).set_stroke(GREY_B, 2)
            self.add(self.stub)
        self.tag = None
        if label:
            self.tag = Tex(label, font_size=font_size).next_to(c + (max(dim, 1) * cell / 2) * DOWN, DOWN, buff=0.14)
            self.add(self.tag)

    def part(self, i, j):
        return VGroup(*list(self.cells)[i:j])


class ComplexBoxes(VGroup):
    """cochain 複形（或正合列）的方塊圖：dims[k] = dim Cᵏ，ranks[k] = rank d_k（長 len(dims) − 1；None = 正合，r_k = d_k − r_{k−1}）。
    每一欄由下往上：im d_{k−1}（綠，= B^k）、H^k（黃，正合時沒有）、往前送（藍，r_k 格，帶子接到下一欄的綠格）。
    .boxes（SpaceBox）、.bands、.arrows、.im(k)、.hom(k)、.fwd(k)、.band(k)（可能是 None）。"""

    def __init__(self, dims, names=None, ranks=None, cell=0.36, width=0.6, gap=1.2, center=ORIGIN, max_height=3.0, font_size=26,
                 im_color=COLORS["form"], hom_color=COLORS["vector"], fwd_color=COLORS["chart"]):
        super().__init__()
        m = len(dims)
        if ranks is None:
            ranks, prev = [], 0
            for v in dims[:-1]:
                prev = v - prev
                ranks.append(prev)
            assert dims[-1] == prev, "不是正合列：最後一項的維數對不上"
        assert len(ranks) == m - 1
        self.dims, self.ranks = list(dims), list(ranks)
        cell = min(cell, max_height / max(max(dims), 1))
        c = np.asarray(center, float)
        self.boxes = VGroup()
        for k, d in enumerate(dims):
            bx = c + ((k - (m - 1) / 2) * (width + gap)) * RIGHT
            box = SpaceBox(d, names[k] if names else None, cell, width, GREY_B, bx, 0.0, font_size)
            r0 = ranks[k - 1] if k else 0
            r1 = ranks[k] if k < m - 1 else 0
            assert r0 + r1 <= d, f"第 {k} 項的秩超過維數：{r0} + {r1} > {d}"
            box.part(0, r0).set_fill(im_color, 0.6)
            box.part(r0, d - r1).set_fill(hom_color, 0.8)
            box.part(d - r1, d).set_fill(fwd_color, 0.6)
            self.boxes.add(box)
        self.add(self.boxes)
        self.bands, self.arrows, self._band = VGroup(), VGroup(), []
        for k in range(m - 1):
            a, b, r = self.boxes[k], self.boxes[k + 1], ranks[k]
            ax = c[0] + (k - (m - 1) / 2) * (width + gap) + width / 2                  # 維數 0 的欄也要有位置
            bx = c[0] + (k + 1 - (m - 1) / 2) * (width + gap) - width / 2
            ay = a.cells.get_top()[1] if len(a.cells) else c[1]
            by = b.cells.get_bottom()[1] if len(b.cells) else c[1]
            arrow_y = (ay - r * cell / 2 + by + r * cell / 2) / 2
            if r:
                poly = Polygon([ax, ay, 0], [bx, by + r * cell, 0], [bx, by, 0], [ax, ay - r * cell, 0])
                poly.set_stroke(width=0).set_fill(fwd_color, 0.22)
                self.bands.add(poly)
                self._band.append(poly)
            else:
                self._band.append(None)
            self.arrows.add(Arrow([ax + 0.08, arrow_y, 0], [bx - 0.08, arrow_y, 0], buff=0, stroke_width=2.5, max_tip_length_to_length_ratio=0.2).set_color(GREY_A))
        self.add(self.bands, self.arrows)

    def im(self, k):
        return self.boxes[k].part(0, self.ranks[k - 1] if k else 0)

    def hom(self, k):
        r0 = self.ranks[k - 1] if k else 0
        r1 = self.ranks[k] if k < len(self.ranks) else 0
        return self.boxes[k].part(r0, self.dims[k] - r1)

    def fwd(self, k):
        r1 = self.ranks[k] if k < len(self.ranks) else 0
        return self.boxes[k].part(self.dims[k] - r1, self.dims[k])

    def band(self, k):
        return self._band[k]


def _cell_mob(c, font_size):
    if c is None:
        return None
    if isinstance(c, Mobject):
        return c
    if c.startswith("zh:"):
        return Text(c[3:], font="Microsoft JhengHei", font_size=font_size)
    return Tex(c, font_size=font_size)


class CDGrid(VGroup):
    """交換圖格子。rows：列由上到下，元素是 Tex 字串、Mobject 或 None（空格）。
    h_labels {(r, c): tex}：(r,c) → (r,c+1) 箭頭上的字；v_labels {(r, c): tex}：(r,c) 與 (r+1,c) 之間箭頭旁的字。
    v_up=True：直行箭頭由下往上（書上第 25 節的圖：k 在下、k+1 在上）。
    .node(r, c)、.h(r, c)、.v(r, c)、.tag_h(r, c)、.tag_v(r, c)；.route([(r, c), …])：經過各節點中心的折線，配 MoveAlongPath 走鋸齒。"""

    def __init__(self, rows, dx=2.2, dy=1.5, center=ORIGIN, font_size=30, h_labels=None, v_labels=None, v_up=True,
                 h_arrows=True, v_arrows=True, label_size=22, color=GREY_A):
        super().__init__()
        self.R, self.C = len(rows), max(len(r) for r in rows)
        c = np.asarray(center, float)
        self._node, self._h, self._v, self._th, self._tv = {}, {}, {}, {}, {}
        self.node_group, self.arrow_group, self.tag_group = VGroup(), VGroup(), VGroup()
        for r, row in enumerate(rows):
            for k, e in enumerate(row):
                m = _cell_mob(e, font_size)
                if m is None:
                    continue
                m.move_to(c + np.array([(k - (self.C - 1) / 2) * dx, ((self.R - 1) / 2 - r) * dy, 0.0]))
                self._node[r, k] = m
                self.node_group.add(m)
        self.add(self.node_group, self.arrow_group, self.tag_group)
        for (r, k), m in list(self._node.items()):
            nb = self._node.get((r, k + 1))
            if h_arrows and nb is not None:
                a, b = m.get_right() + 0.1 * RIGHT, nb.get_left() + 0.1 * LEFT
                ar = Arrow(a, [b[0], a[1], 0], buff=0, stroke_width=3, max_tip_length_to_length_ratio=0.2).set_color(color)
                self._h[r, k] = ar
                self.arrow_group.add(ar)
                if h_labels and (r, k) in h_labels:
                    tg = Tex(h_labels[r, k], font_size=label_size).next_to(ar, UP, buff=0.07)
                    self._th[r, k] = tg
                    self.tag_group.add(tg)
            nd = self._node.get((r + 1, k))
            if v_arrows and nd is not None:
                top, bot = m.get_bottom() + 0.08 * DOWN, nd.get_top() + 0.08 * UP
                x0 = (top[0] + bot[0]) / 2
                s, e = ([x0, bot[1], 0], [x0, top[1], 0]) if v_up else ([x0, top[1], 0], [x0, bot[1], 0])
                ar = Arrow(s, e, buff=0, stroke_width=3, max_tip_length_to_length_ratio=0.2).set_color(color)
                self._v[r, k] = ar
                self.arrow_group.add(ar)
                if v_labels and (r, k) in v_labels:
                    tg = Tex(v_labels[r, k], font_size=label_size).next_to(ar, RIGHT, buff=0.07)
                    self._tv[r, k] = tg
                    self.tag_group.add(tg)

    def node(self, r, k):
        return self._node[r, k]

    def h(self, r, k):
        return self._h[r, k]

    def v(self, r, k):
        return self._v[r, k]

    def tag_h(self, r, k):
        return self._th[r, k]

    def tag_v(self, r, k):
        return self._tv[r, k]

    def route(self, cells):
        return VMobject().set_points_as_corners([self.node(r, k).get_center() for r, k in cells]).set_stroke(COLORS["vector"], 2.5)


class SnakeLES(CDGrid):
    """長正合列的蛇形排版：rows 由上到下（最低次放最下面）；每一列尾端用 S 形線接到上一列的開頭，標 d^*。
    .link(r)：從第 r 列尾出發的連接線（r = 1..R−1）；.tag_link(r)。其餘同 CDGrid（.h 是同列的箭頭）。"""

    def __init__(self, rows, dx=2.4, dy=1.25, center=ORIGIN, font_size=28, h_labels=None, link_label="d^*", label_size=22, color=GREY_A):
        super().__init__(rows, dx=dx, dy=dy, center=center, font_size=font_size, h_labels=h_labels, v_arrows=False, label_size=label_size, color=color)
        self._link, self._tl = {}, {}
        for r in range(1, self.R):
            p0 = self.node(r, self.C - 1).get_right() + 0.08 * RIGHT
            p3 = self.node(r - 1, 0).get_left() + 0.12 * LEFT
            curve = CubicBezier(p0, p0 + 1.2 * RIGHT + 0.25 * UP, p3 + 1.2 * LEFT + 0.25 * DOWN, p3).set_stroke(color, 2.5)
            tip = Polygon(p3 + 0.12 * RIGHT, p3 + 0.1 * UP + 0.06 * LEFT, p3 + 0.1 * DOWN + 0.06 * LEFT).set_stroke(width=0).set_fill(color, 1)
            g = VGroup(curve, tip)
            self._link[r] = g
            self.arrow_group.add(g)
            if link_label:
                tg = Tex(link_label, font_size=label_size).move_to((p0 + p3) / 2 + 0.2 * UP + 0.5 * RIGHT)
                self._tl[r] = tg
                self.tag_group.add(tg)

    def link(self, r):
        return self._link[r]

    def tag_link(self, r):
        return self._tl[r]


class TexTable(VGroup):
    """簡單表格。rows：字串（Tex；"zh:中文" 用 Text）、Mobject 或 None；欄寬自動，總寬超過 max_width 就整張縮小。
    header=True 時第 0 列下面畫線。.cell(r, c)（None 的格子回傳位置上的點）、.row(r)、.col(c)、.lines。"""

    def __init__(self, rows, center=ORIGIN, font_size=26, row_height=0.46, pad=0.32, header=True, line_color=GREY_C, max_width=12.0):
        super().__init__()
        R, C = len(rows), max(len(r) for r in rows)
        mobs = [[_cell_mob(r[c], font_size) if c < len(r) else None for c in range(C)] for r in rows]
        widths = [max([m.get_width() for m in (mobs[r][c] for r in range(R)) if m is not None] or [0.3]) + pad for c in range(C)]
        total = sum(widths)
        xs = np.cumsum([0] + widths[:-1]) + np.array(widths) / 2 - total / 2
        self._cell = {}
        self.cell_group = VGroup()
        for r in range(R):
            for c in range(C):
                pos = np.array([xs[c], ((R - 1) / 2 - r) * row_height, 0.0])
                m = mobs[r][c] if mobs[r][c] is not None else VectorizedPoint(pos)
                m.move_to(pos)
                self._cell[r, c] = m
                self.cell_group.add(m)
        self.lines = VGroup()
        if header:
            y = (R - 1) / 2 * row_height - row_height / 2
            self.lines.add(Line([-total / 2, y, 0], [total / 2, y, 0]).set_stroke(line_color, 1.5))
        self.add(self.cell_group, self.lines)
        if self.get_width() > max_width:
            self.set_width(max_width)
        self.move_to(center)
        self.R, self.C = R, C

    def cell(self, r, c):
        return self._cell[r, c]

    def row(self, r):
        return VGroup(*[self._cell[r, c] for c in range(self.C)])

    def col(self, c):
        return VGroup(*[self._cell[r, c] for r in range(self.R)])


def arc(a0, a1, radius=1.5, center=ORIGIN, color=COLORS["chart"], width=4.0, n=61):
    """角度 a0 → a1 的圓弧（折線；a1 < a0 就順時針）。"""
    c = np.asarray(center, float)
    return VMobject().set_points_as_corners([c + radius * np.array([np.cos(q), np.sin(q), 0.0]) for q in np.linspace(a0, a1, n)]).set_stroke(color, width)


def circle_graph(fn, center=ORIGIN, radius=1.5, gain=0.5, a_range=(0.0, TAU), color=COLORS["form"], width=3.0, n=241, fill=0.0):
    """圓周上的函數圖：r = radius + gain·fn(θ)，外凸＝正（本系列的畫法，讀本 §5）。
    fn 回傳 None 的地方斷開（例：f_V 只在 V 上有定義）。回傳 VGroup：每段一條折線；fill > 0 時每段先放一塊夾在圓與曲線之間的填色。"""
    c = np.asarray(center, float)
    runs, cur = [], []
    for q in np.linspace(a_range[0], a_range[1], n):
        v = fn(float(q))
        if v is None:
            if len(cur) > 1:
                runs.append(cur)
            cur = []
        else:
            cur.append((float(q), float(v)))
    if len(cur) > 1:
        runs.append(cur)
    out = VGroup()
    for run in runs:
        outer = [c + (radius + gain * v) * np.array([np.cos(q), np.sin(q), 0.0]) for q, v in run]
        if fill > 0:
            inner = [c + radius * np.array([np.cos(q), np.sin(q), 0.0]) for q, _ in reversed(run)]
            out.add(Polygon(*outer, *inner).set_stroke(width=0).set_fill(color, fill))
        out.add(VMobject().set_points_as_corners(outer).set_stroke(color, width))
    return out


class CircleCover(VGroup):
    """Fig. 26.2 的覆蓋：.base 單位圓、.U 左弧 (π/4, 7π/4)、.V 右弧 (−3π/4, 3π/4)、.A 上 (π/4, 3π/4)、.B 下 (5π/4, 7π/4)。
    U、V 畫在圓外兩層（交疊處看得出兩層），A、B 畫在圓上。.tags = VGroup(U, V, A, B 的字)。"""

    def __init__(self, center=ORIGIN, radius=1.5, offset=0.14, font_size=28, u_color=COLORS["chart"], v_color=COLORS["chart2"],
                 ab_color=COLORS["vector"], tags=True):
        super().__init__()
        c = np.asarray(center, float)
        self.base = Circle(radius=radius).move_to(c).set_stroke(GREY_B, 1.5)
        self.U = arc(PI / 4, 7 * PI / 4, radius + offset, c, u_color, 5, 101)
        self.V = arc(-3 * PI / 4, 3 * PI / 4, radius + 2 * offset, c, v_color, 5, 101)
        self.A = arc(PI / 4, 3 * PI / 4, radius, c, ab_color, 7)
        self.B = arc(5 * PI / 4, 7 * PI / 4, radius, c, ab_color, 7)
        self.add(self.base, self.U, self.V, self.A, self.B)
        self.tags = VGroup()
        if tags:
            pos = [(PI, radius + offset + 0.32, "U", u_color), (0.0, radius + 2 * offset + 0.32, "V", v_color),
                   (PI / 2, radius + 2 * offset + 0.32, "A", ab_color), (3 * PI / 2, radius + 2 * offset + 0.32, "B", ab_color)]
            for q, r, s, col in pos:
                self.tags.add(Tex(s, font_size=font_size).set_color(col).move_to(c + r * np.array([np.cos(q), np.sin(q), 0.0])))
            self.add(self.tags)


def torus_point(u, v, R=1.6, r=0.6, upright=False):
    """環面的點。upright=True：環立起來（中心圓在 xz 平面，Fig. 28.1），u = 0 在右、u = π/2 在頂。v 是繞管子的角。"""
    rho = R + r * np.cos(v)
    if upright:
        return np.array([rho * np.cos(u), r * np.sin(v), rho * np.sin(u)])
    return np.array([rho * np.cos(u), rho * np.sin(u), r * np.sin(v)])


def tube_circle(view, u, R=1.6, r=0.6, upright=True, color=COLORS["vector"], width=3.0, back=0.3):
    """繞管子的小圓（u 固定）：Fig. 28.1 的生成元 ω_U、ω_V 方向。"""
    return projected_curve([torus_point(u, v, R, r, upright) for v in np.linspace(0, TAU, 61)], view, color=color, width=width, back=back)


def long_circle(view, v, R=1.6, r=0.6, upright=True, color=COLORS["form"], width=3.0, back=0.3):
    """繞大圈的圓（v 固定）。"""
    return projected_curve([torus_point(u, v, R, r, upright) for u in np.linspace(0, TAU, 121)], view, color=color, width=width, back=back)


class TorusCut(VGroup):
    """Fig. 28.1：立著的環面切成上下兩拱。.U（上拱，u ∈ (−δ, π+δ)）、.V（下拱）、.A（右短圓柱，u ∈ (−δ, δ)）、.B（左短圓柱）。
    配 View3D(theta=-20, phi=80) 最清楚；要分開就 .U.shift(UP)、.V.shift(DOWN)（A、B 只在合起來時顯示）。"""

    def __init__(self, view, R=1.6, r=0.6, delta=0.3, nu=10, nv=8, upright=True, u_color=COLORS["chart"], v_color=COLORS["chart2"],
                 ab_color=COLORS["vector"], width=1.2, back=0.2):
        super().__init__()
        P = lambda u, v: torus_point(u, v, R, r, upright)  # noqa: E731
        self.U = surface_wire(view, P, (-delta, PI + delta), (0, TAU), nu, nv, u_color, width, back)
        self.V = surface_wire(view, P, (PI - delta, TAU + delta), (0, TAU), nu, nv, v_color, width, back)
        self.A = surface_wire(view, P, (-delta, delta), (0, TAU), 2, nv, ab_color, width + 0.8, back)
        self.B = surface_wire(view, P, (PI - delta, PI + delta), (0, TAU), 2, nv, ab_color, width + 0.8, back)
        self.add(self.U, self.V, self.A, self.B)


class GenusOutline(VGroup):
    """虧格 g 曲面的平面示意（Fig. 28.3–28.4）：外輪廓是 g 個橢圓的平滑聯集，每個洞是一隻眼。
    .outer、.holes、.h(q)（相對 center 的 x = q 處輪廓半高）、.loop(q, color)（在 x = q 處繞頸的圈：前實後虛）。"""

    def __init__(self, g=2, center=ORIGIN, a=1.5, b=1.05, color=GREY_A, width=3.0, spacing=1.55):
        super().__init__()
        self.g_num, self.a, self.b, self.power = g, a, b, 4
        self.xs = np.array([(k - (g - 1) / 2) * spacing * a for k in range(g)])
        self.c = np.asarray(center, float)
        lo, hi = self.xs[0] - a, self.xs[-1] + a
        grid_ = (lo + hi) / 2 + (hi - lo) / 2 * np.cos(np.linspace(PI, 0, 90))
        top = [self.c + np.array([q, self.h(q), 0.0]) for q in grid_]
        bot = [self.c + np.array([q, -self.h(q), 0.0]) for q in grid_[::-1]]
        self.outer = VMobject().set_points_as_corners(top + bot[1:]).set_stroke(color, width)
        self.holes = VGroup()
        w, s = 0.55 * a, 0.5 * b
        for x0 in self.xs:
            low = [self.c + np.array([x0 + q, 0.12 * b - s * (1 - (q / w)**2), 0.0]) for q in np.linspace(-w, w, 31)]
            w2 = 0.72 * w
            y2 = 0.12 * b - s * (1 - 0.72**2)
            up = [self.c + np.array([x0 + q, y2 + 0.5 * s * (1 - (q / w2)**2), 0.0]) for q in np.linspace(-w2, w2, 21)]
            self.holes.add(VMobject().set_points_as_corners(low).set_stroke(color, width - 0.5),
                           VMobject().set_points_as_corners(up).set_stroke(color, width - 0.5))
        self.add(self.outer, self.holes)

    def h(self, q):
        v = [self.b * np.sqrt(max(0.0, 1 - ((q - x0) / self.a)**2)) for x0 in self.xs]
        return float(sum(e**self.power for e in v)**(1 / self.power))

    def loop(self, q, color=COLORS["vector"], width=3.0, thick=0.16):
        hh = self.h(q)
        c = self.c + q * RIGHT
        front = [c + np.array([thick * np.cos(a), hh * np.sin(a), 0.0]) for a in np.linspace(-PI / 2, PI / 2, 31)]
        rear = [c + np.array([-thick * np.cos(a), hh * np.sin(a), 0.0]) for a in np.linspace(-PI / 2, PI / 2, 31)]
        return VGroup(VMobject().set_points_as_corners(front).set_stroke(color, width),
                      DashedVMobject(VMobject().set_points_as_corners(rear).set_stroke(color, width - 1), num_dashes=14))


class PolygonWord(VGroup):
    """多邊形字（Fig. 28.5、28.7–28.9）：word = [(字母, ±1), …]（tu_ch7.word("c- b a b- …")）。邊 0 在頂，clockwise=True 順時針讀；
    指數 +1 = 箭頭順著讀的方向，−1 = 逆著，所以畫出來的箭頭就是書上的箭頭。長度 2 的字畫成上下兩段半圓（Fig. 28.9）。
    頂點 i 是邊 i 讀序的起點。.edge(i)（VGroup(線, 箭頭)）、.tag(i)、.vert(i)（位置）、.corner_dots(classes)（依 tu_ch7.word_vertices 上色）。"""

    PALETTE = ("#58C4DD", "#F0AC5F", "#B189E0", "#83C167", "#FFD166", "#FC6255")

    def __init__(self, word, center=ORIGIN, radius=1.8, clockwise=True, colors=None, font_size=30, width=4.0, tags=True):
        super().__init__()
        self.word_list = list(word)
        L = len(word)
        c = np.asarray(center, float)
        step = (-1 if clockwise else 1) * TAU / L
        ang = [PI / 2 - step / 2 + i * step for i in range(L)]
        self._vert = [c + radius * np.array([np.cos(q), np.sin(q), 0.0]) for q in ang]
        letters = []
        for lb, _ in word:
            if lb not in letters:
                letters.append(lb)
        col = colors or {lb: self.PALETTE[i % len(self.PALETTE)] for i, lb in enumerate(letters)}
        self.edges, self.tags = VGroup(), VGroup()
        self.letter_color = col
        for i, (lb, sg) in enumerate(word):
            a, b = self._vert[i], self._vert[(i + 1) % L]
            if L == 2:
                pts = [c + radius * np.array([np.cos(q), np.sin(q), 0.0]) for q in np.linspace(ang[i], ang[i] + step, 41)]
                mid, tang = pts[20], pts[21] - pts[19]
            else:
                pts = [a, b]
                mid, tang = (a + b) / 2, b - a
            tang = sg * tang / np.linalg.norm(tang)
            nrm = np.array([-tang[1], tang[0], 0.0])
            s = 0.17
            tip = Polygon(mid + tang * s * 0.7, mid - tang * s * 0.5 + nrm * s * 0.55, mid - tang * s * 0.5 - nrm * s * 0.55)
            tip.set_stroke(width=0).set_fill(col[lb], 1)
            self.edges.add(VGroup(VMobject().set_points_as_corners(pts).set_stroke(col[lb], width), tip))
            out = (mid - c) / np.linalg.norm(mid - c)
            self.tags.add(Tex(lb, font_size=font_size).set_color(col[lb]).move_to(mid + 0.32 * out))
        self.add(self.edges)
        if tags:
            self.add(self.tags)

    def edge(self, i):
        return self.edges[i]

    def tag(self, i):
        return self.tags[i]

    def vert(self, i):
        return self._vert[i % len(self._vert)]

    def corner_dots(self, classes, radius=0.08):
        pal = ("#FFFFFF", "#FC6255", "#83C167", "#58C4DD", "#FFD166", "#B189E0", "#F0AC5F", "#E8505B")
        return VGroup(*[Dot(self._vert[i], radius=radius, fill_color=pal[k % len(pal)]) for i, k in enumerate(classes)])


# ============================================================================= 附錄（§A–§E）
BG = "#1C1C1E"                                   # custom_config.yml 的背景色：空心端點用它填


def _fmt(v):
    return f"{v:g}"


class RealLine(VGroup):
    """實數線：.p(x, lift) 真實座標 → 畫面點（lift 往上抬，多個區間分層放）；.interval 畫區間（Tu 的 ]a, b[：開端空心、閉端實心；a、b 是 None 就延伸到線的盡頭、不畫端點）；.point 畫點。
    屬性 .line、.ticks、.labels。"""

    def __init__(self, xr=(-1, 3), width=10.0, center=ORIGIN, step=1, color=GREY_B, font_size=24, tick=0.08, stroke=2.0):
        super().__init__()
        self.x0, self.x1 = float(xr[0]), float(xr[1])
        self.k = width / (self.x1 - self.x0)
        self.c = np.array(center, dtype=float)
        self.line = Line(self.p(self.x0), self.p(self.x1)).set_stroke(color, stroke)
        self.ticks, self.labels = VGroup(), VGroup()
        if step:
            for v in np.arange(np.ceil(self.x0 / step) * step, self.x1 + 1e-9, step):
                self.ticks.add(Line(self.p(v) + tick * DOWN, self.p(v) + tick * UP).set_stroke(color, stroke))
                self.labels.add(Tex(_fmt(v + 0.0), font_size=font_size).next_to(self.p(v), DOWN, buff=0.14).set_color(color))         # + 0.0：-0.0 不印負號
        self.add(self.line, self.ticks, self.labels)

    def p(self, x, lift=0.0):
        return self.c + np.array([self.k * (float(x) - (self.x0 + self.x1) / 2), float(lift), 0.0])

    def point(self, x, lift=0.0, color=COLORS["point"], radius=0.075, hollow=False):
        if hollow:
            return Dot(self.p(x, lift), radius=radius, fill_color=BG, fill_opacity=1, stroke_color=color, stroke_width=2.5)
        return Dot(self.p(x, lift), radius=radius, fill_color=color)

    def interval(self, a, b, lift=0.0, left_open=True, right_open=True, color=COLORS["chart"], width=6.0, radius=0.075):
        lo = self.x0 if a is None else float(a)
        hi = self.x1 if b is None else float(b)
        out = VGroup()
        if hi - lo > 1e-9:
            out.add(Line(self.p(lo, lift), self.p(hi, lift)).set_stroke(color, width))
        if a is not None:
            out.add(self.point(a, lift, color, radius, left_open))
        if b is not None and hi - lo > 1e-9:
            out.add(self.point(b, lift, color, radius, right_open))
        return out


def _hull(pts):
    """平面點的凸包（Andrew monotone chain，逆時針，首尾不重複）。"""
    P = sorted({(round(float(q[0]), 6), round(float(q[1]), 6)) for q in pts})

    def half(seq):
        out = []
        for q in seq:
            while len(out) >= 2 and (out[-1][0] - out[-2][0]) * (q[1] - out[-2][1]) - (out[-1][1] - out[-2][1]) * (q[0] - out[-2][0]) <= 0:
                out.pop()
            out.append(q)
        return out[:-1]
    return half(P) + half(P[::-1])


class FiniteSpace(VGroup):
    """有限拓撲空間：名字 names（字串或串列）的點排成一圈（第一點在頂、順時針；2 點左右、4 點方形）。.pts[x]、.dot(x)、.tag(x)。
    .blob(subset, color)：集合 = 包住這些點的泡泡（凸包外擴 pad）；.blobs(family, colors)：一族開集（略過空集，大的墊底，pad 隨大小略增，所以巢狀看得清楚）。"""

    def __init__(self, names="abc", center=ORIGIN, radius=1.0, font_size=28, dot_radius=0.07, color=WHITE, tags=True):
        super().__init__()
        names, n = list(names), len(names)
        c = np.array(center, dtype=float)
        if n == 2:
            ang = [PI, 0.0]
        elif n == 4:
            ang = [3 * PI / 4, PI / 4, -PI / 4, -3 * PI / 4]
        else:
            ang = [PI / 2 - TAU * k / n for k in range(n)]
        self.names = names
        self.R = radius
        self.c = c
        self.pts = {nm: c if n == 1 else c + radius * np.array([np.cos(a), np.sin(a), 0.0]) for nm, a in zip(names, ang)}
        self.dots = VGroup(*[Dot(self.pts[nm], radius=dot_radius, fill_color=color) for nm in names])
        self.tags = VGroup()
        if tags:
            for nm in names:
                d = self.pts[nm] - c
                d = d / np.linalg.norm(d) if np.linalg.norm(d) > 0 else UP
                off = (0.26 + 0.05 * (n - 1)) * max(radius, 0.4) ** 0.5 + 0.17                         # 字放在最大的泡泡外面
                self.tags.add(Tex(str(nm), font_size=font_size).move_to(self.pts[nm] + off * d))
        self.add(self.dots, self.tags)

    def dot(self, x):
        return self.dots[self.names.index(x)]

    def tag(self, x):
        return self.tags[self.names.index(x)]

    def blob(self, subset, color=COLORS["chart"], pad=None, opacity=0.2, width=2.0):
        subset = list(subset)
        assert subset, "空集沒有泡泡"
        if pad is None:
            pad = (0.26 + 0.05 * (len(subset) - 1)) * max(self.R, 0.4) ** 0.5
        ring = [self.pts[q][:2] + pad * np.array([np.cos(a), np.sin(a)]) for q in subset for a in np.linspace(0, TAU, 48, endpoint=False)]
        hull = [np.array([q[0], q[1], 0.0]) for q in _hull(ring)]
        mob = VMobject().set_points_as_corners(hull + [hull[0]])
        return mob.set_stroke(color, width).set_fill(color, opacity)

    def blobs(self, family, colors=None, opacity=0.14, width=2.0):
        fam = sorted([frozenset(U) for U in family if len(U)], key=lambda U: (-len(U), sorted(map(str, U))))
        pal = colors or [COLORS["chart"], COLORS["chart2"], COLORS["form"], COLORS["transition"], COLORS["vector"], COLORS["point"], COLORS["pos"]]
        return VGroup(*[self.blob(U, pal[k % len(pal)], opacity=opacity, width=width) for k, U in enumerate(fam)])


def line3d(view, a, b, color=COLORS["chart"], width=3.0):
    return Line(view.project(a), view.project(b)).set_stroke(color, width)


def arrow3d(view, a, b, color=COLORS["vector"], width=4.0):
    p, q = view.project(a), view.project(b)
    if np.linalg.norm(q - p) < 1e-2:                 # 正對鏡頭：Arrow 長度 0 會壞
        return Dot(p, radius=0.05, fill_color=color)
    return Arrow(p, q, buff=0, stroke_width=width).set_color(color)


class Frame3D(VGroup):
    """右手座標架（三支箭頭 + 三個字）。R 的直行是 e₁、e₂、e₃ 的像；.set_rotation(R) 就地更新，動畫用
    UpdateFromAlphaFunc(fr, lambda m, a: m.set_rotation(TX.rot_matrix(TX.from_axis(n, a * theta))))。朝後（depth < 0）的箭頭變淡。"""

    def __init__(self, view, R=None, origin=(0, 0, 0), length=1.5, colors=None, labels=(r"\mathbf i", r"\mathbf j", r"\mathbf k"), font_size=28, width=5.0):
        super().__init__()
        self.view, self.o, self.L, self.w = view, np.array(origin, dtype=float), float(length), width
        self.cols = colors or (COLORS["chart"], COLORS["chart2"], COLORS["form"])
        self.R_now = np.eye(3) if R is None else np.array(R, dtype=float)
        self.arrows = VGroup(*[arrow3d(view, self.o, self.o + self.L * self.R_now[:, k], self.cols[k], width) for k in range(3)])
        self.tags = VGroup(*[Tex(labels[k], font_size=font_size).set_color(self.cols[k]) for k in range(3)]) if labels else VGroup()
        self.add(self.arrows, self.tags)
        self.set_rotation(self.R_now)

    def set_frame(self, p, R):
        """把標架整個搬到 p、換成 R（直行 = T、N、B）：沿曲線滑動的 Frenet 標架用。"""
        self.o = np.array(p, dtype=float)
        return self.set_rotation(R)

    def set_rotation(self, R):
        self.R_now = np.array(R, dtype=float)
        for k in range(3):
            tip = self.o + self.L * self.R_now[:, k]
            self.arrows[k].become(arrow3d(self.view, self.o, tip, self.cols[k], self.w))
            self.arrows[k].set_opacity(1.0 if self.view.depth(self.R_now[:, k]) >= -1e-9 else 0.4)
            if len(self.tags):
                d = self.view.project(tip) - self.view.project(self.o)
                n = np.linalg.norm(d)
                self.tags[k].move_to(self.view.project(tip) + (0.22 * d / n if n > 1e-6 else 0.22 * UP))
        return self


class Brick3D(VGroup):
    """六面異色的實心磚（size = 三邊長）。凸體，只畫朝向鏡頭的面，所以遮擋正確；不用 Surface。.set_rotation(R) 就地更新。
    ±x 面 藍／深藍、±y 橘／深橘、±z 綠／深綠，看得出朝向。"""

    FACES = [((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((-1, 0, 0), (0, 0, 1), (0, 1, 0)), ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
             ((0, -1, 0), (1, 0, 0), (0, 0, 1)), ((0, 0, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, -1), (0, 1, 0), (1, 0, 0))]

    def __init__(self, view, R=None, origin=(0, 0, 0), size=(1.6, 1.0, 0.45), opacity=0.85):
        super().__init__()
        self.view, self.o, self.s, self.op = view, np.array(origin, dtype=float), np.array(size, dtype=float) / 2, opacity
        self.cols = (COLORS["chart"], "#2E6F86", COLORS["chart2"], "#8A5E2E", COLORS["form"], "#47703A")
        for _ in self.FACES:
            self.add(VMobject())
        self.set_rotation(np.eye(3) if R is None else R)

    def set_rotation(self, R):
        R = np.array(R, dtype=float)
        self.R_now = R
        for mob, (n, u, v), col in zip(self.submobjects, self.FACES, self.cols):
            n, u, v = np.array(n, float), np.array(u, float), np.array(v, float)
            cen = n * self.s
            corners = [cen + a * u * self.s + b * v * self.s for a, b in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
            pts = [self.view.project(self.o + R @ c) for c in corners]
            mob.set_points_as_corners(pts + [pts[0]])
            vis = self.view.depth(R @ n) > 1e-6
            mob.set_fill(col, self.op if vis else 0.0).set_stroke(WHITE, 1.5, 1.0 if vis else 0.0)
        return self


def shell(rin, rout, center=ORIGIN, color=COLORS["chart"], opacity=0.3, wobble=0.0, n=120, width=1.5):
    """環帶 rin < r < rout（rin = 0 是圓盤）；wobble > 0 時半徑乘 1 + wobble·cos 3θ，看起來不是正圓（Fig. C.1）。兩條邊都畫。"""
    c = np.array(center, dtype=float)

    def loop(r, sign):
        return [c + r * (1 + wobble * np.cos(3 * a)) * np.array([np.cos(a), np.sin(a), 0.0]) for a in np.linspace(0, sign * TAU, n + 1)]

    mob = VMobject().set_points_as_corners(loop(rout, 1))
    if rin > 1e-9:
        mob.add_subpath(VMobject().set_points_as_corners(loop(rin, -1)).get_points())
    return mob.set_stroke(color, width).set_fill(color, opacity)


# ============================================================================= 自我測試
def check():
    view = View3D(theta=-30, phi=65, scale=1.0)
    sw = sphere_wire(view, radius=1.5)
    assert len(sw) == 5 + 8 and sw.get_width() < 3.2
    mw = mobius_wire(view)
    assert len(mw) == 49 + 5 and mw.get_width() < 4
    assert len(surface_wire(view, lambda u, v: np.array([u, v, 0.0]), nu=2, nv=3)) == 3 + 4
    assert surface_patch(view, lambda u, v: np.array([u, v, 0.0])).get_width() > 0.5
    assert orient_loop(radius=0.5).get_width() < 1.2
    from combkit import dg_core as DG                      # 新工具：環面線框、K 網格、形變、搬標架
    T_ = DG.torus(2, 1)
    wv = View3D(theta=-30, phi=65, scale=0.9)
    ws = wire_surface(wv, T_, (-PI, PI), (0, TAU), nu=8, nv=12)
    assert ws.near_part.get_num_points() > 100 and ws.far_part.get_num_points() > 100 and abs(ws.get_width() - 0.9 * 6) < 0.6
    w0 = ws.get_width()
    ws.redraw(lambda U, V: 0.5 * T_.r(U, V))
    assert abs(ws.get_width() - 0.5 * w0) < 0.05
    wv.theta = 60
    ws.redraw(T_)
    cat = wire_surface(wv, lambda U, V: DG.X_alpha(U, V, 0.0), (-1, 1), (0, TAU), nu=4, nv=8, n=21)
    cat.redraw(lambda U, V: DG.X_alpha(U, V, 0.7))
    assert cat.near_part.get_num_points() > 0
    km = k_mesh(wv, T_, (-PI, PI), (0, TAU), nu=12, nv=8, vmax=1.0)
    assert 20 < len(km) < 12 * 8 and km.get_width() > 3
    assert k_color(-1.0) != k_color(1.0)
    fr2 = Frame3D(wv, labels=("T", "N", "B"), length=1.0)
    fr2.set_frame((1, 1, 1), np.eye(3))
    assert np.allclose(fr2.arrows[0].get_start(), wv.project((1, 1, 1)), atol=0.1)
    tw = torus_wire(view)
    assert tw.get_width() < 2 * (1.6 + 0.6) + 0.1
    g = grid((-1, 1), (-1, 1), 0.5, scale=2.0)
    assert len(g) == 10 and abs(g.get_width() - 4.0) < 1e-6
    mg = mapped_grid(lambda x, y: (x + 0.3 * y, y), (-1, 1), (-1, 1), 0.5)
    assert len(mg) == 10
    cut = mapped_grid(lambda x, y: None if x > 0.1 else (x, y), (-1, 1), (-1, 1), 0.5)
    assert len(cut) == 3 + 5                             # x = −1, −0.5, 0 三條直線；五條橫線各剩左半
    ps = perm_strings((1, 2, 0))
    assert len(ps[2]) == 3
    pg = parallelogram((3, 1), (1, 2), scale=0.5)
    v = pg.get_vertices()
    area = 0.5 * abs(sum(v[i][0] * v[(i + 1) % 4][1] - v[(i + 1) % 4][0] * v[i][1] for i in range(4)))
    assert abs(area - 5 * 0.25) < 1e-9
    cl = covector_lines((1, 1), (-1, 0, 1), half=2)
    assert len(cl) == 3
    fa = field_arrows(lambda q: np.array([-q[1], q[0]]), (-1, 1), (-1, 1), 1.0, length=0.5)
    assert len(fa) == 8                                  # 3×3 格，中心是零向量
    c2 = curve2d(np.column_stack([np.cos(np.linspace(0, 6, 1000)), np.sin(np.linspace(0, 6, 1000))]), scale=2.0)
    assert len(c2.get_points()) <= 3 * 200 and abs(c2.get_width() - 4.0) < 0.05
    pp = plane_patch(view, (0, 0, 1), (1, 0, 0), (0, 1, 0), half=0.5)
    assert len(pp.get_vertices()) == 4
    # 第 7 章的代數畫面
    sb = SpaceBox(3, r"\mathbb R^3", center=np.array([1.0, 0.5, 0.0]))
    assert len(sb.cells) == 3 and len(sb.part(1, 3)) == 2 and abs(sb.cells.get_center()[1] - 0.5) < 1e-6
    assert sb.tag.get_top()[1] < sb.cells.get_bottom()[1]
    s0 = SpaceBox(0, "0")
    assert len(s0.cells) == 0 and s0.get_height() > 0.1
    cb = ComplexBoxes([1, 2, 2, 1], ["a", "b", "c", "e"])
    assert cb.ranks == [1, 1, 1] and len(cb.bands) == 3 and len(cb.arrows) == 3
    assert [len(cb.im(k)) for k in range(4)] == [0, 1, 1, 1] and [len(cb.hom(k)) for k in range(4)] == [0, 0, 0, 0]
    tri = ComplexBoxes([3, 3], [r"C^0", r"C^1"], ranks=[2])
    assert (len(tri.hom(0)), len(tri.hom(1)), len(tri.fwd(0)), len(tri.im(1))) == (1, 1, 2, 2)
    big = ComplexBoxes([21, 30, 10], ranks=[20, 10], max_height=3.0)
    assert big.get_height() < 3.2 and len(big.hom(0)) == 1 and len(big.hom(1)) == 0 and len(big.hom(2)) == 0
    edge = ComplexBoxes([0, 1, 2, 2, 1, 0], gap=1.0)
    assert edge.ranks == [0, 1, 1, 1, 0] and all(x_.get_length() > 0.5 for x_ in edge.arrows)
    assert abs(edge.arrows[0].get_center()[0] - (edge.boxes[0].get_center()[0] + edge.boxes[1].get_center()[0]) / 2) < 1e-6
    dead = ComplexBoxes([2, 1], ranks=[0])
    assert dead.band(0) is None and len(dead.hom(0)) == 2
    try:
        ComplexBoxes([1, 3])
        raise RuntimeError
    except AssertionError:
        pass
    cd = CDGrid([["a", "b", "c"], ["d", None, "e"]], h_labels={(0, 0): "i"}, v_labels={(0, 2): "d"})
    assert set(cd._h) == {(0, 0), (0, 1)} and set(cd._v) == {(0, 0), (0, 2)} and cd.tag_h(0, 0).get_center()[1] > cd.h(0, 0).get_center()[1]
    assert cd.v(0, 2).get_end()[1] > cd.v(0, 2).get_start()[1]                   # v_up：由下往上
    r_ = cd.route([(1, 0), (0, 0), (0, 2)])
    assert np.allclose(r_.get_start(), cd.node(1, 0).get_center()) and np.allclose(r_.get_end(), cd.node(0, 2).get_center())
    sn = SnakeLES([["a", "b", "c"], ["d", "e", "f"]])
    assert len(sn.link(1)) == 2 and sn.link(1)[0].get_end()[0] < sn.node(0, 0).get_left()[0]
    tt = TexTable([["M", "zh:中文", "H"], ["1", None, "2"]], center=np.array([0.0, 1.0, 0.0]))
    assert tt.cell(1, 1).get_width() < 0.02 and len(tt.row(0)) == 3 and len(tt.col(2)) == 2 and len(tt.lines) == 1
    assert TexTable([["x" * 40] * 6], max_width=8.0).get_width() <= 8.0 + 1e-6
    ar = arc(0, PI, 2.0)
    assert np.allclose(ar.get_end(), [-2, 0, 0], atol=1e-6)
    cg = circle_graph(lambda q: None if abs(q - PI) < 0.3 else 1.0, gain=0.5, fill=0.3)
    assert len(cg) == 4 and abs(cg[1].get_points()[0][0] - 2.0) < 1e-6          # 兩段：斷在 θ = π 附近
    cc = CircleCover()
    assert len(cc.tags) == 4 and cc.U.get_left()[0] < cc.base.get_left()[0] and cc.V.get_right()[0] > cc.base.get_right()[0]
    v28 = View3D(theta=-20, phi=80)
    tc = TorusCut(v28)
    assert tc.U.get_top()[1] > 1.8 and tc.V.get_bottom()[1] < -1.8 and tc.A.get_center()[0] > 1 and tc.B.get_center()[0] < -1
    assert np.allclose(torus_point(PI / 2, 0, 1, 0.5, True), [0, 0, 1.5], atol=1e-9)
    assert tube_circle(v28, 0.0).get_width() < 1.4 and long_circle(v28, 0.0).get_width() > 3
    go = GenusOutline(2)
    assert go.outer.get_width() > 5 and len(go.holes) == 4 and go.h(0.0) > 0.5 and len(go.loop(0.0)) == 2
    GenusOutline(3, a=1.1, b=0.9), GenusOutline(1)
    oc = PolygonWord([("c", -1), ("b", 1), ("a", 1), ("b", -1), ("a", -1), ("d", 1), ("c", 1), ("d", -1)])
    tipdir = lambda i: oc.edge(i)[1].get_vertices()[0] - oc.edge(i)[1].get_center()  # noqa: E731
    assert tipdir(0)[0] < 0 and tipdir(2)[1] < 0 and tipdir(4)[0] > 0 and tipdir(6)[1] > 0     # Fig. 28.5：頂 c 向左、右 a 向下、底 a 向右、左 c 向上
    assert oc.tag(0).get_center()[1] > 1.8 and abs(oc.tag(0).get_center()[0]) < 1e-6 and oc.tag(2).get_center()[0] > 1.8
    assert len(oc.corner_dots([0] * 8)) == 8 and np.allclose(oc.vert(8), oc.vert(0))
    sq = PolygonWord([("a", 1), ("b", 1), ("a", -1), ("b", -1)], radius=1.5)
    assert abs(sq.vert(1)[0] - sq.vert(0)[0] - 1.5 * 2**0.5) < 1e-9 and abs(sq.vert(0)[1] - sq.vert(1)[1]) < 1e-9     # 頂邊水平
    rp = PolygonWord([("a", 1), ("a", 1)], radius=1.2)
    assert abs(rp.edges.get_height() - 2.4) < 0.25
    # 附錄
    rl = RealLine((-1, 3), width=8.0, center=np.array([0.0, 1.0, 0.0]))
    assert abs(rl.p(1)[0]) < 1e-9 and abs(rl.p(3)[0] - 4) < 1e-9 and abs(rl.p(0, 0.5)[1] - 1.5) < 1e-9 and len(rl.ticks) == 5
    iv = rl.interval(0, 2)
    assert len(iv) == 3 and abs(iv[0].get_length() - 4) < 1e-6 and len(rl.interval(None, 2)) == 2 and len(rl.interval(0, 0, left_open=False)) == 1
    fs = FiniteSpace("abc", radius=1.0)
    assert fs.pts["a"][1] > 0.9 and fs.pts["b"][0] > 0.5 and fs.pts["c"][0] < -0.5 and fs.tag("a").get_center()[1] > fs.pts["a"][1] + 0.3    # 第一點在頂、順時針；字在泡泡外
    assert fs.blob("ab").get_width() > 0.8 and len(fs.blobs([frozenset(), frozenset("a"), frozenset("abc")])) == 2
    fs4 = FiniteSpace("abcd", radius=0.8)
    assert fs4.pts["a"][0] < 0 < fs4.pts["b"][0] and fs4.pts["c"][1] < 0
    assert abs(FiniteSpace("ab").pts["b"][0] - 1.0) < 1e-9
    assert len(_hull([(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0.5)])) == 4
    v3d = View3D(theta=-30, phi=65, scale=1.0)
    assert line3d(v3d, (0, 0, 0), (1, 0, 0)).get_length() > 0.5
    assert isinstance(arrow3d(View3D(theta=0, phi=0), (0, 0, 0), (0, 0, 1)), Dot) and isinstance(arrow3d(v3d, (0, 0, 0), (1, 0, 0)), Arrow)
    fr = Frame3D(v3d)
    tip0 = fr.tags[0].get_center().copy()
    rz = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])                         # 繞 z 轉 90°
    fr.set_rotation(rz)
    assert np.allclose(fr.arrows[0].get_end(), v3d.project((0, 1.5, 0)), atol=0.02) and np.linalg.norm(fr.tags[0].get_center() - tip0) > 0.3
    assert len(Frame3D(View3D(theta=0, phi=0)).arrows) == 3                      # k 正對鏡頭：退化成點，不能出錯
    br = Brick3D(v3d)
    assert len(br) == 6 and 1 <= sum(float(m.get_fill_opacity()) > 0 for m in br) <= 3
    br.set_rotation(rz)
    assert 1 <= sum(float(m.get_fill_opacity()) > 0 for m in br) <= 3
    assert sum(float(m.get_fill_opacity()) > 0 for m in Brick3D(View3D(theta=0, phi=0))) == 1
    sh = shell(1.0, 2.0, wobble=0.05)
    assert 3.6 < sh.get_width() < 4.4 and abs(shell(0, 1).get_width() - 2) < 0.05
    assert len(mat_tex([["a", "b"], ["c", "d"]])[0]) == 4 and mat_entry(mat_tex([["a", "b"], ["c", "d"]]), 1, 1) is not None
    print("tdraw：全部驗證通過")


# ============================================================================= 第 3 章（§13–§17）共用元件
# DGScene（say 自動加 say_pad）、HalfPlane（半平面座標框）、球面小工具 sphere_outline／lat_circle／sph_curve／sph_arrow／sph_dot、
# AngleDial（角度轉盤）、MatGrid（矩陣即時數字）、CommSquare（交換方塊）。用法見 notes\tdraw_cheatsheet.md「第 3 章」。
from combkit.draw.scene_base import ChuScene  # noqa: E402


class DGScene(ChuScene):
    """第 3 章場景的基底：類別屬性 say_pad（秒）＝每句 wait ≥ 1 的字幕多停多久；場景不要再覆寫 say。
    連續播放 FullDemo 由 main.py 讀同一個 say_pad。這個類別不能加別的方法（FullDemo 借用 construct 時拿不到）。"""
    say_pad = 0.0

    def say(self, *parts, wait=0.0, **kw):
        return ChuScene.say(self, *parts, wait=(wait + self.say_pad if wait >= 1.0 else wait), **kw)


class HalfPlane(VGroup):
    """半平面座標框：視窗 x ∈ xr、y ∈ yr（yr[0] 通常 0），整個框的中心放在畫面點 center、框寬 width（等比例）。
    .p(x, y) 或 .p((x, y)) → 畫面點；.scale 每單位畫面長；.contains(pt)
    .curve(pts, color, width)       座標點列 (n,2) → 折線，超出視窗的部分剪掉（VGroup，可能多段）
    .geodesic(p, q, color, width)   p 到 q 的測地線段；.full_geodesic(d, R, color, width) 整條半圓（R = inf 為垂直線 x = d）
    .arrow(p, v, color, k, width)   從 p 出發、座標位移 k·v 的箭頭；.dot(p, color, radius)
    內容：.boundary（y = 0 粗灰線）、.grid（整數格線，淡）、.labels（刻度數字，labels=False 不畫）。"""

    def __init__(self, xr=(-3, 3), yr=(0, 4), center=ORIGIN, width=6.0, step=1.0, labels=True, font_size=20,
                 grid_color=COLORS["grid"], boundary_color=GREY_B):
        super().__init__()
        self.xr, self.yr = (float(xr[0]), float(xr[1])), (float(yr[0]), float(yr[1]))
        self.scale = float(width) / (self.xr[1] - self.xr[0])
        self.center = np.asarray(center, float)
        self.grid, self.labels = VGroup(), VGroup()
        for gx in np.arange(np.ceil(self.xr[0] / step) * step, self.xr[1] + 1e-9, step):
            self.grid.add(Line(self.p(gx, self.yr[0]), self.p(gx, self.yr[1])).set_stroke(grid_color, 1.2))
            if labels:
                self.labels.add(Text(_fmt(gx), font_size=font_size, color=GREY_B).next_to(self.p(gx, self.yr[0]), DOWN, buff=0.08))
        for gy in np.arange(np.ceil(self.yr[0] / step) * step, self.yr[1] + 1e-9, step):
            if gy <= 1e-9:
                continue
            self.grid.add(Line(self.p(self.xr[0], gy), self.p(self.xr[1], gy)).set_stroke(grid_color, 1.2))
            if labels:
                self.labels.add(Text(_fmt(gy), font_size=font_size, color=GREY_B).next_to(self.p(self.xr[0], gy), LEFT, buff=0.08))
        self.boundary = Line(self.p(self.xr[0], 0), self.p(self.xr[1], 0)).set_stroke(boundary_color, 4)
        self.add(self.grid, self.boundary, self.labels)

    def p(self, xx, yy=None):
        if yy is None:
            xx, yy = xx[0], xx[1]
        mid = np.array([(self.xr[0] + self.xr[1]) / 2, (self.yr[0] + self.yr[1]) / 2])
        return self.center + self.scale * np.array([float(xx) - mid[0], float(yy) - mid[1], 0.0])

    def contains(self, q, pad=1e-9):
        return self.xr[0] - pad <= q[0] <= self.xr[1] + pad and self.yr[0] - pad <= q[1] <= self.yr[1] + pad

    def curve(self, pts, color=COLORS["chart"], width=3.0, step=0.04):
        pts = np.asarray(pts, float)
        dense = [pts[0]]
        for a, b in zip(pts[:-1], pts[1:]):                      # 加密，讓出界處切得準
            m = max(1, int(np.ceil(np.linalg.norm(b - a) / step)))
            dense.extend(a + (b - a) * s for s in np.arange(1, m + 1) / m)
        out, run = VGroup(), []
        for q in dense:
            if self.contains(q):
                run.append(self.p(q))
            else:
                if len(run) > 1:
                    out.add(VMobject().set_points_as_corners(run).set_stroke(color, width))
                run = []
        if len(run) > 1:
            out.add(VMobject().set_points_as_corners(run).set_stroke(color, width))
        return out

    def geodesic(self, p, q, color=COLORS["chart"], width=3.0, n=81):
        from combkit import dg_core as _DG
        return self.curve(_DG.hp_arc(p, q, n), color, width)

    def full_geodesic(self, d, R, color=COLORS["chart"], width=3.0, n=181):
        if np.isinf(R):
            return self.curve([(d, self.yr[0]), (d, self.yr[1])], color, width)
        a = np.linspace(0, PI, n)
        return self.curve(np.stack([d + R * np.cos(a), R * np.sin(a)], -1), color, width)

    def arrow(self, p, v, color=COLORS["vector"], k=1.0, width=4.0):
        a, b = self.p(p), self.p(p[0] + k * v[0], p[1] + k * v[1])
        return Arrow(a, b, buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.3).set_color(color)

    def dot(self, p, color=COLORS["point"], radius=0.07):
        return Dot(self.p(p), radius=radius).set_color(color)


def sphere_outline(view, radius=1.6, color=GREY_B, width=2.0):
    """正交投影下球的輪廓圓（畫面半徑 radius·view.scale）。"""
    return Circle(radius=radius * view.scale).move_to(view.center).set_stroke(color, width)


def sph_curve(view, P, radius=1.6, color=COLORS["chart"], width=3.0, back=0.25):
    """單位球上的點列 P (n,3) 放大 radius 倍再投影（前亮後淡）。"""
    return projected_curve([radius * np.asarray(q, float) for q in P], view, color=color, width=width, back=back)


def lat_circle(view, phi0, radius=1.6, color=COLORS["chart2"], width=3.0, back=0.25, n=121):
    """餘緯度 φ0（弧度，從北極量）的緯線。"""
    t = np.linspace(0, TAU, n)
    P = np.stack([np.sin(phi0) * np.cos(t), np.sin(phi0) * np.sin(t), np.full(n, np.cos(phi0))], -1)
    return sph_curve(view, P, radius, color, width, back)


def sph_arrow(view, p, v, radius=1.6, length=0.6, color=COLORS["vector"], width=4.0, back=0.35):
    """球面點 p（單位向量）上的切向箭頭：3D 從 radius·p 到 radius·p + length·v；在背面時變淡。"""
    p, v = np.asarray(p, float), np.asarray(v, float)
    m = arrow3d(view, radius * p, radius * p + length * v, color=color, width=width)
    if view.depth(p) < 0:
        m.set_opacity(back)
    return m


def sph_dot(view, p, radius=1.6, color=COLORS["point"], size=0.07, back=0.35):
    m = Dot(view.project(radius * np.asarray(p, float)), radius=size).set_color(color)
    if view.depth(p) < 0:
        m.set_opacity(back)
    return m


class AngleDial(VGroup):
    """角度轉盤（§17.2、17.A、14.5–14.6 共用）：圓、參考方向刻度（a = 0 的方向＝畫面 +x）、指針、累加弧、讀數。
    AngleDial(center, radius=0.8, a0=0.0, label=r"\\zeta", ref_label=r"e_1", color=, places=4)
    .set_angle(a)：指針轉到 a（弧度、ℝ 中的提升值），弧從 a0 畫到 a（多於一圈時半徑逐圈加大 0.12），讀數＝a。
    驅動：UpdateFromAlphaFunc(dial, lambda m, al: m.set_angle(a_of(al)))。.needle、.trail、.readout、.ring。"""

    def __init__(self, center=ORIGIN, radius=0.8, a0=0.0, label=r"\zeta", ref_label=r"e_1", color=COLORS["vector"],
                 places=4, font_size=28):
        super().__init__()
        self.c, self.r, self.a0, self.color = np.asarray(center, float), float(radius), float(a0), color
        self.ring = Circle(radius=self.r).move_to(self.c).set_stroke(GREY_B, 2)
        ticks = VGroup(*[Line(self.c + 0.88 * self.r * np.array([np.cos(q), np.sin(q), 0]),
                              self.c + self.r * np.array([np.cos(q), np.sin(q), 0])).set_stroke(GREY_B, 2) for q in np.arange(4) * PI / 2])
        self.ref = DashedLine(self.c, self.c + 1.25 * self.r * RIGHT).set_stroke(GREY_A, 2)
        ref_tex = Tex(ref_label, font_size=font_size - 6).set_color(GREY_A).next_to(self.ref, RIGHT, buff=0.06)
        self.needle = Arrow(self.c, self.c + self.r * RIGHT, buff=0, stroke_width=5, max_tip_length_to_length_ratio=0.25).set_color(color)
        self.trail = VMobject().set_stroke(color, 3, 0.8)
        lab = Tex(label + "=", font_size=font_size).set_color(color)
        self.readout = DecimalNumber(self.a0, num_decimal_places=places, font_size=font_size, include_sign=True).set_color(color)
        row = VGroup(lab, self.readout).arrange(RIGHT, buff=0.1).next_to(self.ring, DOWN, buff=0.18)
        self.readout_row = row
        self.add(self.ring, ticks, self.ref, ref_tex, self.trail, self.needle, row)
        self.set_angle(self.a0)

    def set_angle(self, a):
        a = float(a)
        d = np.array([np.cos(a), np.sin(a), 0.0])
        self.needle.put_start_and_end_on(self.c, self.c + self.r * d)
        n = max(2, int(abs(a - self.a0) / 0.05) + 2)
        qs = np.linspace(self.a0, a, n)
        rr = 0.45 * self.r + 0.12 * np.abs(qs - self.a0) / TAU
        pts = [self.c + w * np.array([np.cos(q), np.sin(q), 0.0]) for q, w in zip(qs, rr)]
        self.trail.set_points_as_corners(pts if abs(a - self.a0) > 1e-6 else [self.c, self.c + 1e-4 * RIGHT])
        self.readout.set_value(a)
        return self


class MatGrid(VGroup):
    """矩陣的即時數字顯示（§15.5–15.7）：方括號＋每格一個 DecimalNumber。
    MatGrid(M, center, cell=(1.15, 0.55), places=3, font_size=30, color=WHITE)；.set_values(M)；.entry(i, j)；.values
    驅動：UpdateFromAlphaFunc(mg, lambda m, al: m.set_values(DG.Ad(DG.expm(al * A), B)))。"""

    def __init__(self, M, center=ORIGIN, cell=(1.15, 0.55), places=3, font_size=30, color=WHITE):
        super().__init__()
        M = np.asarray(M, float)
        self.nr, self.nc = M.shape
        c = np.asarray(center, float)
        self.cells = VGroup()
        self._e = {}
        for i in range(self.nr):
            for j in range(self.nc):
                d = DecimalNumber(M[i, j], num_decimal_places=places, font_size=font_size, include_sign=False).set_color(color)
                d.move_to(c + np.array([(j - (self.nc - 1) / 2) * cell[0], ((self.nr - 1) / 2 - i) * cell[1], 0.0]))
                self._e[i, j] = d
                self.cells.add(d)
        w, h = self.nc * cell[0] + 0.1, self.nr * cell[1] + 0.1
        x0, x1, y0, y1 = c[0] - w / 2, c[0] + w / 2, c[1] - h / 2, c[1] + h / 2
        k = 0.15
        lb = VMobject().set_points_as_corners([[x0 + k, y1, 0], [x0, y1, 0], [x0, y0, 0], [x0 + k, y0, 0]]).set_stroke(GREY_A, 2.5)
        rb = VMobject().set_points_as_corners([[x1 - k, y1, 0], [x1, y1, 0], [x1, y0, 0], [x1 - k, y0, 0]]).set_stroke(GREY_A, 2.5)
        self.brackets = VGroup(lb, rb)
        self.values = M.copy()
        self.add(self.brackets, self.cells)

    def set_values(self, M):
        M = np.asarray(M, float)
        for (i, j), d in self._e.items():
            d.set_value(M[i, j] if abs(M[i, j]) > 5e-10 else 0.0)
        self.values = M.copy()
        return self

    def entry(self, i, j):
        return self._e[i, j]


class CommSquare(CDGrid):
    """交換方塊（§15.6、15.9）：tl → tr（上，top）、bl → br（下，bottom）、tl ↓ bl（左，left）、tr ↓ br（右，right）。
    CommSquare(tl, tr, bl, br, top, bottom, left, right, center, dx=3.2, dy=2.0)；.node(r, c)、.h(r, 0)、.v(0, c)、.tag_h、.tag_v 同 CDGrid。
    左邊箭頭的字放在箭頭左側。"""

    def __init__(self, tl, tr, bl, br, top=None, bottom=None, left=None, right=None, center=ORIGIN, dx=3.2, dy=2.0,
                 font_size=32, label_size=26, color=GREY_A):
        hl = {k: s for k, s in (((0, 0), top), ((1, 0), bottom)) if s}
        vl = {k: s for k, s in (((0, 0), left), ((0, 1), right)) if s}
        super().__init__([[tl, tr], [bl, br]], dx=dx, dy=dy, center=center, font_size=font_size, h_labels=hl, v_labels=vl,
                         v_up=False, label_size=label_size, color=color)
        if left:
            self.tag_v(0, 0).next_to(self.v(0, 0), LEFT, buff=0.07)
        if bottom:
            self.tag_h(1, 0).next_to(self.h(1, 0), DOWN, buff=0.07)


def check_ch3():
    from combkit import dg_core as _DG
    hpw = HalfPlane((-3, 3), (0, 4), center=(-3.2, 0, 0), width=6)
    assert np.allclose(hpw.p(-3, 0), [-6.2, -2, 0]) and np.allclose(hpw.p(3, 4), [-0.2, 2, 0]) and abs(hpw.scale - 1) < 1e-12
    g = hpw.full_geodesic(0.5, np.sqrt(1.25))
    assert len(g) == 1 and abs(g[0].get_top()[1] - hpw.p(0, np.sqrt(1.25))[1]) < 0.02
    assert len(hpw.full_geodesic(5.0, 3.0)) == 1 and len(hpw.curve([(0, 1), (0, 5), (1, 5), (1, 1)])) == 2      # 出界剪成兩段
    seg = hpw.geodesic((0, 1), (1, 1))
    assert seg[0].get_top()[1] > hpw.p(0, 1.1)[1]
    assert len(HalfPlane(labels=False).labels) == 0
    v3 = View3D(theta=-30, phi=65, scale=1.0, center=(-3.2, 0, 0))
    assert abs(sphere_outline(v3, 1.6).get_width() - 3.2) < 0.02
    assert lat_circle(v3, PI / 3).get_width() > 2.0 and len(sph_curve(v3, _DG.great_arc((1, 0, 0), (0, 0, 1)))) >= 1
    assert isinstance(sph_arrow(v3, (0, 0, 1), (1, 0, 0)), Arrow)
    assert sph_dot(v3, (0, 0, -1)).get_fill_opacity() < 0.5 < sph_dot(v3, (0, 0, 1)).get_fill_opacity()
    dl = AngleDial(center=(4, 2, 0))
    dl.set_angle(PI / 2)
    assert np.allclose(dl.needle.get_end(), [4, 2.8, 0], atol=0.02) and abs(dl.readout.get_value() - PI / 2) < 1e-9
    dl.set_angle(3 * PI)
    assert np.allclose(dl.needle.get_end(), [3.2, 2, 0], atol=0.02) and dl.trail.get_width() > 0.8
    mg = MatGrid(np.eye(2), center=(3, -1, 0))
    mg.set_values([[0.5, -0.25], [1, -0.5]])
    assert abs(mg.entry(0, 1).get_value() + 0.25) < 1e-9 and mg.get_width() > 2.0 and mg.entry(1, 0).get_center()[1] < mg.entry(0, 0).get_center()[1]
    cs = CommSquare(r"\mathfrak{gl}(2)", r"\mathbb R", r"GL(2)", r"\mathbb R^\times", r"\operatorname{tr}", r"\det", r"\exp", r"\exp")
    assert cs.v(0, 0).get_end()[1] < cs.v(0, 0).get_start()[1] and cs.tag_v(0, 0).get_center()[0] < cs.v(0, 0).get_center()[0]
    assert cs.tag_h(1, 0).get_center()[1] < cs.h(1, 0).get_center()[1]
    assert DGScene.say_pad == 0.0 and "say" in DGScene.__dict__
    print("tdraw 第 3 章：元件驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    check_ch3()
