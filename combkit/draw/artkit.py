# 由 combkit/tools/sync_from_tu_dg.py 從 tu_dg 專案的 codes/utils/artkit.py 複製；請改 tu_dg 那份再同步。
"""
artkit.py —— 第 4 章起的美術底層（使用者 2026-11-03：「越漂亮越好」）

（相對路徑以 manim\\projects\\tu_dg\\codes\\ 為基準。）場景裡記作 AK：from utils import artkit as AK

    ART                      配色（深夜藍底上的寶石色），語意色仍用 TD.COLORS
    AK.begin(scene, ...)     每幕 construct 的第一行：鋪背景、開場標題卡，最後縮成左上角標題
    AK.backdrop()            全畫面背景圖（暗藍徑向漸層、暗角、淡點陣、顆粒；utils\\assets\\art_bg.png，缺就自動生成）
    AK.glow(mob, color)      光暈：疊幾層加粗、半透明的描邊；回傳 VGroup(光暈, mob)
    AK.panel(mob, color)     毛玻璃面板（圓角、淡填色、細邊）；回傳面板，自己 add 在 mob 底下
    AK.chip(text, color)     小標籤膠囊（中文或英文短字）
    AK.gradient_line(a, b, c1, c2, width)   漸層線段
    AK.heat(val, vmax)       雙色熱度色（負玫瑰、0 深石板、正青），張量係數格子用
    AK.clear_stage(scene)    淡出背景與標題以外的全部（ArtScene.clear_stage 用它；main.py 的連續播放也接上）
    AK.ArtScene              第 4 章場景的基底（= TD.DGScene + 保留背景的 clear_stage）

連續播放借用 construct：背景由 begin() 加，所以每幕開頭都會重新鋪上；clear_stage 由 main.py 接到連續播放類別上。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np


from manimlib import *  # noqa: E402,F401,F403

from combkit.draw.styles import MUTED_COLOR, zh
from combkit.draw import tdraw as TD

ASSETS = Path(__file__).resolve().parent / "assets"
BG_PATH = ASSETS / "art_bg.png"

ART = {
    "bg": "#0E1320", "ink": "#E8ECF4", "muted": "#8C96AD",
    "teal": "#4FD1C5", "gold": "#F6C177", "rose": "#EB6F92", "iris": "#C4A7E7",
    "foam": "#9CCFD8", "pine": "#3E8FB0", "lime": "#A6E3A1", "peach": "#FAB387",
}
# 語意對照（和 TD.COLORS 同角色，換成這套較飽和、較協調的色）
ROLE = {"chart": ART["foam"], "chart2": ART["peach"], "vector": ART["gold"], "form": ART["lime"],
        "neg": ART["rose"], "point": ART["rose"], "transition": ART["iris"], "frame": ART["muted"]}


# ---------------------------------------------------------------------------- 背景
def make_backdrop(path=BG_PATH, w=1920, h=1080, seed=7):
    """生成背景圖（決定性：同一 seed 同一張）。"""
    from PIL import Image
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:h, 0:w].astype(float)
    u, v = (xx - w / 2) / (w / 2), (yy - h / 2) / (h / 2)
    r = np.sqrt(u * u * 0.85 + v * v)
    base = np.array([14, 19, 32], float)                     # #0E1320
    centre = np.array([30, 38, 60], float)                   # 中心略亮
    t = np.clip(1 - r / 1.25, 0, 1) ** 1.6
    img = base + (centre - base) * t[..., None]
    # 兩團極淡的極光：左上青、右下紫
    a1 = np.exp(-(((u + 0.75) / 0.55) ** 2 + ((v + 0.7) / 0.45) ** 2))
    a2 = np.exp(-(((u - 0.8) / 0.6) ** 2 + ((v - 0.75) / 0.45) ** 2))
    img += a1[..., None] * np.array([10, 34, 38]) * 0.55 + a2[..., None] * np.array([30, 16, 44]) * 0.55
    # 暗角
    img *= (1 - 0.45 * np.clip(r - 0.55, 0, 1) ** 1.5)[..., None]
    # 淡點陣（每 48 px 一點）
    dots = ((xx % 48 < 2) & (yy % 48 < 2)).astype(float)
    img += dots[..., None] * 9 * t[..., None]
    img += rng.normal(0, 1.6, img.shape)                     # 顆粒，避免色帶
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(np.clip(img, 0, 255).astype(np.uint8)).save(path)
    return path


def backdrop():
    if not BG_PATH.exists():
        make_backdrop()
    bg = ImageMobject(str(BG_PATH))
    bg.set_height(FRAME_HEIGHT)
    if bg.get_width() < FRAME_WIDTH:
        bg.set_width(FRAME_WIDTH)
    bg.move_to(ORIGIN)
    bg.fix_in_frame()
    bg.is_backdrop = True
    return bg


# ---------------------------------------------------------------------------- 線條、面板
def glow(mob, color=None, layers=5, spread=7.0, peak=0.22):
    """回傳 VGroup(halo, mob)。halo 是 layers 層加粗描邊，越外越淡；mob 本身不變。"""
    halo = VGroup()
    base_w = max(float(mob.get_stroke_width()), 1.5)
    for k in range(layers, 0, -1):
        c = mob.copy()
        c.set_fill(opacity=0)
        c.set_stroke(color if color is not None else mob.get_stroke_color(),
                     width=base_w + spread * k, opacity=peak * (1 - (k - 1) / layers) ** 1.4 / 2)
        halo.add(c)
    return VGroup(halo, mob)


def panel(mob, color=ART["foam"], buff=0.22, radius=0.18, fill=0.07, stroke=0.35):
    box = RoundedRectangle(width=mob.get_width() + 2 * buff, height=mob.get_height() + 2 * buff, corner_radius=radius)
    box.move_to(mob)
    box.set_fill(color, opacity=fill)
    box.set_stroke(color, width=1.2, opacity=stroke)
    return box


def chip(text, color=ART["gold"], font_size=20):
    t = zh(text, font_size=font_size, color=color)
    box = RoundedRectangle(width=t.get_width() + 0.32, height=t.get_height() + 0.16, corner_radius=0.12)
    box.move_to(t).set_fill(color, opacity=0.12).set_stroke(color, width=1, opacity=0.6)
    return VGroup(box, t)


def gradient_line(a, b, c1=ART["teal"], c2=ART["iris"], width=4):
    ln = Line(np.asarray(a, float), np.asarray(b, float))
    ln.set_stroke([c1, c2], width=width)
    return ln


# ---------------------------------------------------------------------------- 開場與收場
def begin(scene, code, number, title_zh, title_en, pages, hold=1.4):
    """背景＋開場標題卡（約 3.6 秒），結束時標題縮成左上角的標準標題（代號＋§小節＋中文＋頁碼）。
    number 例 "18.1"；pages 例 "p. 152"；title_en 是書上的英文小節標題（短）。"""
    bg = backdrop()
    scene.add(bg)
    scene.bring_to_back(bg)
    big = Text(number, font="Georgia", font_size=120, weight=BOLD)
    big.set_fill([ART["teal"], ART["iris"]], opacity=1)
    sub = zh(title_zh, font_size=46, color=ART["ink"])
    if "<sup>" in title_en:            # 書上標題有上標（例 Λ<sup>k</sup>V）：用 Pango 標記
        en = MarkupText(f"<i>{title_en}</i>", font="Georgia", font_size=24, color=ART["muted"])
    else:
        en = Text(title_en, font="Georgia", font_size=24, slant=ITALIC, color=ART["muted"])
    pg = Text(f"{code}  ·  {pages}", font="Georgia", font_size=20, color=ART["muted"])
    stack = VGroup(big, sub, en, pg).arrange(DOWN, buff=0.28).move_to(0.25 * UP)
    rule = gradient_line(LEFT * 3.2, RIGHT * 3.2, ART["teal"], ART["iris"], 2).next_to(sub, DOWN, buff=0.14)
    en.next_to(rule, DOWN, buff=0.22)
    pg.next_to(en, DOWN, buff=0.18)
    halo = glow(big.copy().set_fill(opacity=0).set_stroke(ART["teal"], 2), ART["teal"], layers=4, spread=9, peak=0.25)[0]
    scene.play(FadeIn(bg, run_time=0.6), FadeIn(halo, scale=0.9), Write(big), run_time=1.1)
    scene.play(FadeIn(sub, shift=0.2 * UP), ShowCreation(rule), run_time=0.7)
    scene.play(FadeIn(en), FadeIn(pg), run_time=0.5)
    scene.wait(hold)
    header = zh(f"{code}  §{number} {title_zh}（{pages}）", font_size=scene.header_font_size, color=MUTED_COLOR)
    header.to_corner(UL, buff=0.35).fix_in_frame()
    scene.play(*[FadeOut(m, shift=0.3 * UP) for m in (big, sub, en, pg, rule, halo)],
               FadeIn(header, shift=0.2 * RIGHT), run_time=0.7)
    scene.header_mob = header
    return bg


def heat(val, vmax=1.0):
    """雙色熱度：負＝玫瑰、0＝深石板、正＝青；|val| ≥ vmax 飽和。張量係數格子、矩陣色塊用。"""
    t = float(np.clip(val / vmax, -1, 1))
    mid = "#2A3348"
    return interpolate_color(mid, ART["teal"], t ** 0.8) if t >= 0 else interpolate_color(mid, ART["rose"], (-t) ** 0.8)


def clear_stage(scene, run_time=0.7):
    keep = [m for m in scene.mobjects if m is scene.frame or m is scene.header_mob or getattr(m, "is_backdrop", False)]
    mobs = [m for m in scene.mobjects if m not in keep]
    if mobs:
        scene.play(*[FadeOut(m) for m in mobs], run_time=run_time)
    scene.caption_mob = None


class ArtScene(TD.DGScene):
    """第 4 章場景基底：say_pad 同 DGScene；clear_stage 保留背景與標題。不要再加別的方法（連續播放借不到）。"""

    def clear_stage(self, run_time=0.7):
        return clear_stage(self, run_time)


# ============================================================================ 第 4 章元件（規劃代理人 2026-11-04 加；上面的 begin、backdrop、clear_stage、ArtScene 不動）
# 一行用法見 notes\tdraw_cheatsheet.md「第 4 章（AK）」；展示幕 scenes\g4_gallery.py。
WARM, COOL, POS, NEG = ART["peach"], ART["teal"], ART["gold"], ART["iris"]
SLATE = "#2A3348"


def garrow(a, b, color=ART["gold"], width=4.0, halo=True, tip=0.25):
    """發光箭頭：VGroup(光暈, Arrow)；[-1] 是箭頭本身。長度 0 時回傳不可見的點。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.linalg.norm(b - a) < 1e-4:
        return VGroup(VGroup(), Dot(a, radius=0.001).set_opacity(0))
    ar = Arrow(a, b, buff=0, stroke_width=width, max_tip_length_to_length_ratio=tip).set_color(color)
    return glow(ar, color, layers=4, spread=5, peak=0.25) if halo else VGroup(VGroup(), ar)


def frame_around(mob, color=ART["gold"], buff=0.12, radius=0.12, width=2.0, halo=True):
    """圍住 mob 的圓角框（加光暈）：分組、框起來用。"""
    box = RoundedRectangle(width=mob.get_width() + 2 * buff, height=mob.get_height() + 2 * buff, corner_radius=radius)
    box.move_to(mob).set_fill(opacity=0).set_stroke(color, width)
    return glow(box, color, layers=3, spread=5, peak=0.22) if halo else VGroup(VGroup(), box)


def tile_card(tex, color=ART["rose"], w=0.62, h=0.86, font_size=30):
    """小牌（洗牌、插槽積木）：圓角牌面＋Tex；VGroup(牌, 字)。"""
    card = RoundedRectangle(width=w, height=h, corner_radius=0.1)
    card.set_fill([color, interpolate_color(color, ART["bg"], 0.55)], opacity=0.9).set_stroke(WHITE, 1.2, opacity=0.5)
    t = Tex(tex, font_size=font_size).set_color(ART["ink"]).move_to(card)
    return VGroup(card, t)


def _spin(points, color, width=2.5, tip=0.11):
    """折線＋三角箭頭（定向小箭頭）。"""
    pts = [np.asarray(q, float) for q in points]
    curve = VMobject().set_points_smoothly(pts).set_stroke(color, width)
    d = pts[-1] - pts[-2]
    n = np.linalg.norm(d)
    d = d / n if n > 1e-9 else RIGHT
    nrm = np.array([-d[1], d[0], 0.0])
    tri = Polygon(pts[-1] + tip * d, pts[-1] - 0.5 * tip * d + 0.55 * tip * nrm, pts[-1] - 0.5 * tip * d - 0.55 * tip * nrm)
    tri.set_fill(color, 1).set_stroke(width=0)
    return VGroup(curve, tri)


class TensorGrid(VGroup):
    """m×n 色塊格：TensorGrid(M, center, cell=0.62, gap=0.08, vmax=None, places=0, numbers=True, v=None, w=None)。
    .cell(i, j)、.num(i, j)、.vbar（左直條 v，暖邊）、.wbar（上橫條 w，冷邊）、.threads（格紋線）；.set_values(M)；
    self.add(g); self.play(g.weave(), run_time=3)＝格紋布織出來。"""

    def __init__(self, M, center=ORIGIN, cell=0.62, gap=0.08, vmax=None, places=0, numbers=True, v=None, w=None,
                 font_size=None, bar_gap=0.34):
        super().__init__()
        M = np.asarray(M, float)
        self.nr, self.nc = M.shape
        self.vmax = float(vmax) if vmax else max(1e-9, float(np.max(np.abs(M))))
        self.pitch, self.cell_size, self.places = cell + gap, cell, places
        c = np.asarray(center, float)
        fs = font_size or int(round(40 * cell))
        self._pos = lambda i, j: c + np.array([(j - (self.nc - 1) / 2) * self.pitch, ((self.nr - 1) / 2 - i) * self.pitch, 0.0])
        self.squares, self.nums, self.threads = VGroup(), VGroup(), VGroup()
        self._sq, self._nm = {}, {}
        for i in range(self.nr):
            for j in range(self.nc):
                sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.16 * cell).move_to(self._pos(i, j))
                sq.set_fill(heat(M[i, j], self.vmax), opacity=0.94).set_stroke(WHITE, 1, opacity=0.16)
                self._sq[i, j] = sq
                self.squares.add(sq)
                if numbers:
                    d = DecimalNumber(_z(M[i, j]), num_decimal_places=places, font_size=fs).set_color(ART["ink"]).move_to(sq)
                    self._nm[i, j] = d
                    self.nums.add(d)
        half_w, half_h = self.nc * self.pitch / 2, self.nr * self.pitch / 2
        x_left = c[0] - half_w - (bar_gap + cell if v is not None else 0.05)
        y_top = c[1] + half_h + (bar_gap + cell if w is not None else 0.05)
        for i in range(self.nr):
            yy = self._pos(i, 0)[1]
            self.threads.add(Line([x_left, yy, 0], [c[0] + half_w + 0.05, yy, 0]).set_stroke(WARM, 2.2, opacity=0.45))
        for j in range(self.nc):
            xx = self._pos(0, j)[0]
            self.threads.add(Line([xx, y_top, 0], [xx, c[1] - half_h - 0.05, 0]).set_stroke(COOL, 2.2, opacity=0.45))
        self.vbar, self.wbar = VGroup(), VGroup()
        if v is not None:
            v = np.asarray(v, float)
            vm = max(1e-9, float(np.max(np.abs(v))))
            for i, q in enumerate(v):
                p = np.array([c[0] - half_w - bar_gap - cell / 2 + gap / 2, self._pos(i, 0)[1], 0])
                self.vbar.add(self._bar_cell(q, vm, p, cell, WARM, fs, places))
        if w is not None:
            w = np.asarray(w, float)
            wm = max(1e-9, float(np.max(np.abs(w))))
            for j, q in enumerate(w):
                p = np.array([self._pos(0, j)[0], c[1] + half_h + bar_gap + cell / 2 - gap / 2, 0])
                self.wbar.add(self._bar_cell(q, wm, p, cell, COOL, fs, places))
        self.values = M.copy()
        self.add(self.threads, self.squares, self.nums, self.vbar, self.wbar)

    @staticmethod
    def _bar_cell(q, vm, p, cell, edge, fs, places):
        sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.5 * cell).move_to(p)
        sq.set_fill(heat(q, vm), opacity=0.9).set_stroke(edge, 2.4)
        d = DecimalNumber(_z(q), num_decimal_places=places, font_size=fs).set_color(ART["ink"]).move_to(sq)
        return VGroup(sq, d)

    def cell(self, i, j):
        return self._sq[i, j]

    def num(self, i, j):
        return self._nm[i, j]

    def pos(self, i, j):
        return self._pos(i, j)

    def set_values(self, M, vmax=None):
        M = np.asarray(M, float)
        vm = float(vmax) if vmax else self.vmax
        for (i, j), sq in self._sq.items():
            sq.set_fill(heat(M[i, j], vm), opacity=0.94)
            if (i, j) in self._nm:
                self._nm[i, j].set_value(_z(M[i, j]))
        self.values = M.copy()
        return self

    def weave(self, lag=0.12):
        """格紋布織出來：兩條色條滑入 → 經緯線依序穿過 → 色塊一格格長出（先 self.add(grid)）。"""
        first = [FadeIn(b, shift=0.3 * s) for b, s in ((self.vbar, RIGHT), (self.wbar, DOWN)) if len(b)]
        threads = LaggedStart(*[ShowCreation(t) for t in self.threads], lag_ratio=lag)
        order = sorted(self._sq, key=lambda ij: ij[0] + ij[1])
        cells = LaggedStart(*[FadeIn(VGroup(self._sq[ij], *([self._nm[ij]] if ij in self._nm else [])), scale=2.5) for ij in order],
                            lag_ratio=lag)
        return AnimationGroup(*([AnimationGroup(*first)] if first else []), threads, cells, lag_ratio=0.35)


def _z(q):
    return 0.0 if abs(q) < 5e-10 else float(q)


class WedgePara(VGroup):
    """有向平行四邊形 u∧v（2D 座標，畫面點 = origin + scale·(x, y)）：WedgePara(u, v, origin, scale=1.0)。
    正定向＝金漸層＋逆時針小箭頭、負＝紫＋順時針、0＝灰。.body、.eu（暖）、.ev（冷）、.spin、.det；.set_vectors(u, v) 重畫
    （UpdateFromAlphaFunc(wp, lambda m, a: m.set_vectors(u, (1 - a) * v + a * u)) 收攏歸零）。"""

    def __init__(self, u, v, origin=ORIGIN, scale=1.0, opacity=0.5, edges=True, spin=True, cu=WARM, cv=COOL, width=4.0):
        super().__init__()
        self.origin, self.s, self.opacity, self.width = np.asarray(origin, float), float(scale), opacity, width
        self.cu, self.cv, self.show_edges, self.show_spin = cu, cv, edges, spin
        self.body, self.eu, self.ev, self.spin = VMobject(), VGroup(), VGroup(), VGroup()
        self.add(self.body, self.spin, self.eu, self.ev)
        self.set_vectors(u, v)

    def set_vectors(self, u, v):
        u, v = np.asarray(u, float)[:2], np.asarray(v, float)[:2]
        o = self.origin
        a, b = o + self.s * np.array([u[0], u[1], 0]), o + self.s * np.array([v[0], v[1], 0])
        self.det = float(u[0] * v[1] - u[1] * v[0])
        area = abs(self.det) * self.s ** 2
        c1, c2 = (POS, WARM) if self.det > 1e-9 else (NEG, ART["pine"]) if self.det < -1e-9 else (ART["muted"], ART["muted"])
        self.body.set_points_as_corners([o, a, a + b - o, b, o])
        self.body.set_fill([c1, c2], opacity=self.opacity * min(1.0, 0.25 + area)).set_stroke(c1, 2, opacity=0.9)
        if self.show_edges:
            self.eu.become(garrow(o, a, self.cu, self.width))
            self.ev.become(garrow(o, b, self.cv, self.width))
        if self.show_spin:
            ctr = (a + b) / 2
            r = 0.22 * min(np.linalg.norm(a - o), np.linalg.norm(b - o), 1.6) if area > 0.05 else 0.0
            if r > 0.04:
                sgn = 1 if self.det > 0 else -1
                ang = np.linspace(0.6, 0.6 + sgn * 1.55 * PI, 24)
                self.spin.become(_spin([ctr + r * np.array([np.cos(t), np.sin(t), 0]) for t in ang], c1))
            else:
                self.spin.become(VGroup(Dot(ctr, radius=0.001).set_opacity(0)))
        return self


class WedgePara3D(VGroup):
    """ℝ³ 的平行四邊形 u∧v 投影：WedgePara3D(view, u, v, origin3=(0,0,0), scale=1.0, color=POS)。
    .body、.eu、.ev、.spin（投影的旋轉小箭頭）；.set_vectors(u, v)。"""

    def __init__(self, view, u, v, origin3=(0, 0, 0), scale=1.0, color=POS, opacity=0.4, edges=True, spin=True, cu=WARM, cv=COOL,
                 width=4.0):
        super().__init__()
        self.view, self.o3, self.s, self.color, self.opacity = view, np.asarray(origin3, float), float(scale), color, opacity
        self.cu, self.cv, self.show_edges, self.show_spin, self.width = cu, cv, edges, spin, width
        self.body, self.eu, self.ev, self.spin = VMobject(), VGroup(), VGroup(), VGroup()
        self.add(self.body, self.spin, self.eu, self.ev)
        self.set_vectors(u, v)

    def set_vectors(self, u, v):
        u, v = np.asarray(u, float), np.asarray(v, float)
        P = self.view.project
        o, s = self.o3, self.s
        a, b = o + s * u, o + s * v
        self.body.set_points_as_corners([P(o), P(a), P(a + b - o), P(b), P(o)])
        self.body.set_fill([self.color, interpolate_color(self.color, ART["bg"], 0.45)], opacity=self.opacity).set_stroke(self.color, 2)
        if self.show_edges:
            self.eu.become(garrow(P(o), P(a), self.cu, self.width))
            self.ev.become(garrow(P(o), P(b), self.cv, self.width))
        if self.show_spin and np.linalg.norm(np.cross(u, v)) > 1e-6:
            e1 = u / np.linalg.norm(u)
            e2 = v - (v @ e1) * e1
            e2 /= np.linalg.norm(e2)
            r = 0.22 * s * min(np.linalg.norm(u), np.linalg.norm(v))
            ctr = (a + b) / 2
            ang = np.linspace(0.6, 0.6 + 1.55 * PI, 24)
            self.spin.become(_spin([P(ctr + r * (np.cos(t) * e1 + np.sin(t) * e2)) for t in ang], self.color))
        return self


class ParaBox3D(VGroup):
    """平行六面體線框（投影）：ParaBox3D(view, u, v, w, origin3=(0,0,0), scale=1.0, color=POS, fill=0.06)；
    12 條邊依深度前亮後淡；.edges、.faces；.set_vectors(u, v, w)。"""

    def __init__(self, view, u, v, w, origin3=(0, 0, 0), scale=1.0, color=POS, fill=0.06, width=2.5):
        super().__init__()
        self.view, self.o3, self.s, self.color, self.fill, self.width = view, np.asarray(origin3, float), float(scale), color, fill, width
        self.edges = VGroup(*[Line(ORIGIN, RIGHT) for _ in range(12)])
        self.faces = VGroup(*[VMobject() for _ in range(6)])
        self.add(self.faces, self.edges)
        self.set_vectors(u, v, w)

    def set_vectors(self, u, v, w):
        E = [self.s * np.asarray(q, float) for q in (u, v, w)]
        o = self.o3
        V = {(i, j, k): o + i * E[0] + j * E[1] + k * E[2] for i in (0, 1) for j in (0, 1) for k in (0, 1)}
        P, D = self.view.project, self.view.depth
        dmid = D(o + 0.5 * (E[0] + E[1] + E[2]))
        pairs = [(a, b) for a in V for b in V if a < b and sum(abs(x - y) for x, y in zip(a, b)) == 1]
        for ln, (a, b) in zip(self.edges, pairs):
            ln.put_start_and_end_on(P(V[a]), P(V[b]))
            front = D((V[a] + V[b]) / 2) >= dmid - 1e-9
            ln.set_stroke(self.color, self.width, opacity=0.95 if front else 0.3)
        quads = []
        for ax in range(3):
            for side in (0, 1):
                ks = [key for key in V if key[ax] == side]
                ks = sorted(ks, key=lambda q: [q[i] for i in range(3) if i != ax])
                ks = [ks[0], ks[1], ks[3], ks[2]]
                quads.append([P(V[q]) for q in ks])
        for f, q in zip(self.faces, quads):
            f.set_points_as_corners(q + [q[0]]).set_fill(self.color, opacity=self.fill).set_stroke(width=0)
        return self


def _box_exit(mob, d, buff):
    d = np.asarray(d, float)
    hw, hh = mob.get_width() / 2, mob.get_height() / 2
    t = min(hw / abs(d[0]) if abs(d[0]) > 1e-9 else np.inf, hh / abs(d[1]) if abs(d[1]) > 1e-9 else np.inf)
    return mob.get_center() + d * (t + buff)


class ArtDiagram(VGroup):
    """交換圖底層：.add_node(key, tex, pos)、.add_arrow(key, a, b, label, side, unique=False)；.node(key)、.arrow(key)、.label(key)；
    unique=True 的箭頭起初是虛線，.ignite(key)→動畫（虛線→實線＋光暈，標籤變金色）。"""

    def __init__(self, font_size=34, label_size=26):
        super().__init__()
        self.fs, self.ls = font_size, label_size
        self.nodes, self.arrows, self.labels, self.solids = {}, {}, {}, {}

    def add_node(self, key, tex, pos):
        m = Tex(tex, font_size=self.fs).set_color(ART["ink"]).move_to(np.asarray(pos, float))
        self.nodes[key] = m
        self.add(m)
        return m

    def add_arrow(self, key, a, b, label=None, side=UP, unique=False, buff=0.16, color=ART["muted"]):
        na, nb = self.nodes[a], self.nodes[b]
        d = nb.get_center() - na.get_center()
        d = d / np.linalg.norm(d)
        s, e = _box_exit(na, d, buff), _box_exit(nb, -d, buff)
        if unique:
            dl = DashedLine(s, e - 0.12 * d, dash_length=0.1).set_stroke(ART["muted"], 2.5)
            nrm = np.array([-d[1], d[0], 0.0])
            tip = Polygon(e, e - 0.2 * d + 0.09 * nrm, e - 0.2 * d - 0.09 * nrm).set_fill(ART["muted"], 1).set_stroke(width=0)
            ar = VGroup(dl, tip)
            self.solids[key] = Arrow(s, e, buff=0, stroke_width=4.5, max_tip_length_to_length_ratio=0.18).set_color(POS)
        else:
            ar = Arrow(s, e, buff=0, stroke_width=3, max_tip_length_to_length_ratio=0.18).set_color(color)
        self.arrows[key] = ar
        self.add(ar)
        if label:
            lab = Tex(label, font_size=self.ls).set_color(ART["ink"])
            lab.next_to((s + e) / 2, np.asarray(side, float), buff=0.1)
            self.labels[key] = lab
            self.add(lab)
        return ar

    def node(self, key):
        return self.nodes[key]

    def arrow(self, key):
        return self.arrows[key]

    def label(self, key):
        return self.labels[key]

    def ignite(self, key, color=POS):
        solid = self.solids[key].set_color(color)
        halo = glow(solid, color, layers=5, spread=8, peak=0.4)[0]
        self.add(halo, solid)
        self.arrows[key + "_solid"] = VGroup(halo, solid)
        anims = [FadeOut(self.arrows[key]), GrowArrow(solid), FadeIn(halo)]
        if key in self.labels:
            anims.append(self.labels[key].animate.set_color(color))
        return AnimationGroup(*anims)


class CommTriangle(ArtDiagram):
    """萬有性質三角形：CommTriangle(a, b, c, top, diag, right, center, w=3.6, h=2.2)：a →top→ b（上）、a →diag→ c（斜）、
    b ⇢right⇢ c（右，唯一箭頭，起初虛線）。節點鍵 "a"、"b"、"c"；箭頭鍵 "top"、"diag"、"right"；tri.ignite("right")。"""

    def __init__(self, a, b, c, top=None, diag=None, right=None, center=ORIGIN, w=3.6, h=2.2, unique="right", **kw):
        super().__init__(**kw)
        o = np.asarray(center, float)
        self.add_node("a", a, o + np.array([-w / 2, h / 2, 0]))
        self.add_node("b", b, o + np.array([w / 2, h / 2, 0]))
        self.add_node("c", c, o + np.array([w / 2, -h / 2, 0]))
        self.add_arrow("top", "a", "b", top, UP, unique == "top")
        self.add_arrow("diag", "a", "c", diag, DL, unique == "diag")
        self.add_arrow("right", "b", "c", right, RIGHT, unique == "right")


class CommSquareArt(ArtDiagram):
    """交換方塊：CommSquareArt(tl, tr, bl, br, top, bottom, left, right, center, dx=3.4, dy=2.0, unique=None)；
    節點鍵 "tl"、"tr"、"bl"、"br"；箭頭鍵 "top"（tl→tr）、"bottom"（bl→br）、"left"（tl→bl）、"right"（tr→br）；
    可再 .add_node/.add_arrow 加第五個節點（Prop 20.8 的 F）。"""

    def __init__(self, tl, tr, bl, br, top=None, bottom=None, left=None, right=None, center=ORIGIN, dx=3.4, dy=2.0, unique=None, **kw):
        super().__init__(**kw)
        o = np.asarray(center, float)
        for k, tex, sx, sy in (("tl", tl, -1, 1), ("tr", tr, 1, 1), ("bl", bl, -1, -1), ("br", br, 1, -1)):
            self.add_node(k, tex, o + np.array([sx * dx / 2, sy * dy / 2, 0]))
        self.add_arrow("top", "tl", "tr", top, UP, unique == "top")
        self.add_arrow("bottom", "bl", "br", bottom, DOWN, unique == "bottom")
        self.add_arrow("left", "tl", "bl", left, LEFT, unique == "left")
        self.add_arrow("right", "tr", "br", right, RIGHT, unique == "right")


def loop_arrow(mob, direction=UP, radius=0.32, color=ART["foam"], label=None, font_size=24):
    """節點上的迴圈箭頭（自映射）：VGroup(弧＋箭頭, 標籤)。"""
    d = np.asarray(direction, float) / np.linalg.norm(direction)
    c = _box_exit(mob, d, radius * 0.75)
    base = np.arctan2(-d[1], -d[0])
    ang = np.linspace(base + 0.55, base + 2 * PI - 0.55, 32)
    arc = _spin([c + radius * np.array([np.cos(t), np.sin(t), 0]) for t in ang], color, 2.5, 0.12)
    out = VGroup(arc)
    if label:
        out.add(Tex(label, font_size=font_size).set_color(color).next_to(c + radius * d, d, buff=0.06))
    return out


class Tower(VGroup):
    """分次塔 Tᵏ(ℝⁿ)：Tower(n, kmax, center, cell=0.3, gap=0.06, layer_gap=0.3, max_cols=16, labels=True)。
    第 k 層 nᵏ 格（多重指標字典序；超過 max_cols 就分成 n^a 列 × n^b 行）；底層 k = 0 在下。
    .layer(k)、.cell(k, idx)（idx：tuple 或平面序號）、.tag(k)（左側 T^k）、.dim(k)（右側維數）；Tower.increasing(n, k)；
    AK.ash(cells)→灰燼落下動畫。"""

    def __init__(self, n, kmax, center=ORIGIN, cell=0.3, gap=0.06, layer_gap=0.3, max_cols=16, labels=True, font_size=24,
                 colors=(ART["teal"], ART["iris"])):
        super().__init__()
        self.n, self.kmax = n, kmax
        pitch = cell + gap
        shapes = []
        for k in range(kmax + 1):
            b = k
            while n ** b > max_cols:
                b -= 1
            shapes.append((n ** (k - b), n ** b))
        total = sum(r * pitch for r, _ in shapes) + layer_gap * kmax
        c = np.asarray(center, float)
        ybase = c[1] - total / 2
        self.layers, self.tags, self.dims = VGroup(), VGroup(), VGroup()
        self._cells = {}
        for k, (rows, cols) in enumerate(shapes):
            col = interpolate_color(colors[0], colors[1], k / max(1, kmax))
            lay = VGroup()
            for idx in range(n ** k):
                r, q = divmod(idx, cols)
                sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.18 * cell)
                sq.move_to(np.array([c[0] + (q - (cols - 1) / 2) * pitch, ybase + (rows - 1 - r) * pitch + pitch / 2, 0]))
                sq.set_fill(col, opacity=0.88).set_stroke(WHITE, 1, opacity=0.2)
                self._cells[k, idx] = sq
                lay.add(sq)
            self.layers.add(lay)
            if labels:
                mid_y = ybase + rows * pitch / 2
                xl = c[0] - max(cols for _, cols in shapes) * pitch / 2 - 0.35
                xr = c[0] + max(cols for _, cols in shapes) * pitch / 2 + 0.35
                tg = Tex(f"T^{{{k}}}", font_size=font_size).set_color(col).move_to([xl, mid_y, 0], aligned_edge=RIGHT)
                dm = Text(str(n ** k), font="Georgia", font_size=font_size - 2).set_color(ART["muted"]).move_to([xr, mid_y, 0], aligned_edge=LEFT)
                self.tags.add(tg)
                self.dims.add(dm)
            ybase += rows * pitch + layer_gap
        self.add(self.layers, self.tags, self.dims)

    def layer(self, k):
        return self.layers[k]

    def cell(self, k, idx):
        if isinstance(idx, (tuple, list)):
            flat = 0
            for i in idx:
                flat = flat * self.n + int(i)
            idx = flat
        return self._cells[k, int(idx)]

    def tag(self, k):
        return self.tags[k]

    def dim(self, k):
        return self.dims[k]

    @staticmethod
    def increasing(n, k):
        import itertools
        return [I for I in itertools.product(range(n), repeat=k) if all(a < b for a, b in zip(I, I[1:]))]


def ash(cells, drop=1.6, color="#4A4F5C", lag=0.03, seed=3):
    """灰燼落下：每格先變灰、再邊落邊淡出（建好就馬上 play；起點在建立時記下）。回傳 LaggedStart。"""
    rng = np.random.default_rng(seed)
    anims = []
    for c in cells:
        c0, col0, op0 = c.get_center().copy(), c.get_fill_color(), float(c.get_fill_opacity())
        jit = rng.uniform(-0.25, 0.25)

        def upd(m, a, c0=c0, col0=col0, op0=op0, jit=jit):
            g, f = min(1.0, a / 0.35), max(0.0, (a - 0.35) / 0.65)
            m.set_fill(interpolate_color(col0, color, g), opacity=op0 * (1 - f))
            m.set_stroke(opacity=0.2 * (1 - f))
            m.move_to(c0 + np.array([jit * f, -drop * f * f, 0]))
        anims.append(UpdateFromAlphaFunc(c, upd))
    return LaggedStart(*anims, lag_ratio=lag)


class CubeLattice(VGroup):
    """等角投影小方塊／小球格：CubeLattice(view, dims=(3,3,3), size=0.42, gap=0.14, style="cube"|"ball", color=ART["muted"], opacity=0.12)。
    (i, j, k)：i 沿 x、j 沿 y、k 沿 z（上）；畫家演算法排深度。.cell(i,j,k)、.center3(i,j,k)、.paint(i,j,k, color, opacity)、
    .box((i0,i1),(j0,j1),(k0,k1), color)→圍住那些格子的 ParaBox3D（框變球不動）。"""

    SHADE = {0: 0.78, 1: 0.62, 2: 1.0}

    def __init__(self, view, dims=(3, 3, 3), size=0.42, gap=0.14, style="cube", color=ART["muted"], opacity=0.12):
        super().__init__()
        self.view, self.dims, self.h, self.pitch, self.style = view, tuple(dims), size / 2, size + gap, style
        self._cells = {}
        keys = [(i, j, k) for i in range(dims[0]) for j in range(dims[1]) for k in range(dims[2])]
        for key in sorted(keys, key=lambda q: view.depth(self.center3(*q))):
            m = self._make(key)
            self._cells[key] = m
            self.add(m)
            self.paint(*key, color, opacity)

    def center3(self, i, j, k):
        return self.pitch * np.array([i - (self.dims[0] - 1) / 2, j - (self.dims[1] - 1) / 2, k - (self.dims[2] - 1) / 2])

    def _make(self, key):
        p, h, P = self.center3(*key), self.h, self.view.project
        if self.style == "ball":
            r = h * self.view.scale
            ball = Circle(radius=r).move_to(P(p))
            hi = Circle(radius=0.38 * r).move_to(P(p) + np.array([-0.32 * r, 0.32 * r, 0]))
            g = VGroup(ball, hi)
            g.axis_faces = []
            return g
        faces, axes = VGroup(), []
        for ax in range(3):
            for sgn in (-1, 1):
                nrm = np.zeros(3)
                nrm[ax] = sgn
                if self.view.depth(nrm) <= 1e-9:
                    continue
                a, b = [i for i in range(3) if i != ax]
                q = []
                for s1, s2 in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
                    w = p + h * nrm
                    w = w + h * s1 * np.eye(3)[a] + h * s2 * np.eye(3)[b]
                    q.append(P(w))
                faces.add(VMobject().set_points_as_corners(q + [q[0]]))
                axes.append(ax)
        faces.axis_faces = axes
        return faces

    def cell(self, i, j, k):
        return self._cells[i, j, k]

    def paint(self, i, j, k, color, opacity=0.9, stroke=None):
        m = self._cells[i, j, k]
        if self.style == "ball":
            m[0].set_fill([interpolate_color(color, WHITE, 0.25), interpolate_color(color, ART["bg"], 0.45)], opacity=opacity)
            m[0].set_stroke(color, 1.2, opacity=min(1.0, opacity + 0.2))
            m[1].set_fill(WHITE, opacity=0.35 * opacity).set_stroke(width=0)
        else:
            for f, ax in zip(m, m.axis_faces):
                f.set_fill(interpolate_color(ART["bg"], color, self.SHADE[ax]), opacity=opacity)
                f.set_stroke(stroke or color, 1.0, opacity=min(1.0, 0.25 + opacity))
        return m

    def box(self, ir, jr, kr, color=ART["gold"], pad=0.08, width=2.5):
        lo = self.center3(ir[0], jr[0], kr[0]) - (self.h + pad)
        hi = self.center3(ir[1], jr[1], kr[1]) + (self.h + pad)
        d = hi - lo
        return ParaBox3D(self.view, (d[0], 0, 0), (0, d[1], 0), (0, 0, d[2]), lo, 1.0, color, fill=0.0, width=width)


class ClockDial(VGroup):
    """ℤ/m 鐘面：ClockDial(m, center, radius=1.0, color=ART["teal"], labels=True)；0 在正上方、順時針。
    .point(k)（k 可為小數）、.dot(k)、.hand、.set_value(k)；.zero（中心的 0 點，起初透明）；.collapse()→鐘面塌成一點的動畫。"""

    def __init__(self, m, center=ORIGIN, radius=1.0, color=ART["teal"], labels=True, font_size=22):
        super().__init__()
        self.m, self.c, self.r, self.color = int(m), np.asarray(center, float), float(radius), color
        rim = Circle(radius=radius).move_to(self.c).set_stroke(color, 2.5).set_fill(color, opacity=0.06)
        self.rim = glow(rim, color, layers=4, spread=6, peak=0.25)
        self.dots, self.nums = VGroup(), VGroup()
        for k in range(self.m):
            self.dots.add(Dot(self.point(k), radius=0.055).set_color(ART["ink"] if k else POS))
            if labels:
                self.nums.add(Text(str(k), font="Georgia", font_size=font_size).set_color(ART["muted"]).move_to(self.c + 1.25 * (self.point(k) - self.c)))
        self.hand = Line(self.c, self.c + 0.78 * (self.point(0) - self.c)).set_stroke(POS, 4)
        self.hub = Dot(self.c, radius=0.06).set_color(POS)
        self.face = VGroup(self.rim, self.dots, self.nums, self.hand, self.hub)
        self.zero = glow(Dot(self.c, radius=0.09).set_color(POS).set_stroke(POS, 2), POS, layers=4, spread=8, peak=0.35)
        self.zero.set_opacity(0)
        self.add(self.face, self.zero)

    def point(self, k):
        a = PI / 2 - TAU * float(k) / self.m
        return self.c + self.r * np.array([np.cos(a), np.sin(a), 0])

    def dot(self, k):
        return self.dots[int(k) % self.m]

    def set_value(self, k):
        self.hand.put_start_and_end_on(self.c, self.c + 0.78 * (self.point(k) - self.c))
        return self

    def collapse(self):
        face0 = self.face.copy()

        def upd(m, a):
            m.face.become(face0.copy().scale(max(1e-3, 1 - 0.985 * a), about_point=m.c).set_opacity(1 - 0.7 * a))
            m.zero[1].set_opacity(a)
            for k, layer in enumerate(m.zero[0]):
                layer.set_stroke(opacity=a * 0.35 * (1 - k / len(m.zero[0])) ** 1.4 / 2 + 0.02 * a)
        return UpdateFromAlphaFunc(self, upd)


class MobiusWire(VGroup):
    """Möbius 帶 2D 投影線框＋雙色面：MobiusWire(view, R=1.6, half=0.5, twist=1.0, n_fib=24, nt=120)。
    纖維方向 d(t) = cos(τt/2 + φ)·徑向 + sin(τt/2 + φ)·z（τ = twist：1＝Möbius、2＝整圈扭（≅ 圓柱）、0＝圓柱；φ = phase，π/2 給 L⊥）；面朝鏡頭青、背面紫（單側性一眼可見）。
    .core、.edges、.fibers、.faces；.point(t, s)；.fiber(t, color)；.section(sfun, color)（s(t) 截面）；.set_twist(τ)。"""

    def __init__(self, view, R=1.6, half=0.5, twist=1.0, n_fib=24, nt=120, color=ART["muted"], front=ART["teal"], back=ART["iris"],
                 face_opacity=0.28, phase=0.0):
        super().__init__()
        self.view, self.R, self.half, self.tw, self.n_fib, self.nt = view, float(R), float(half), float(twist), n_fib, nt
        self.phase = float(phase)
        self.color, self.front, self.back, self.fop = color, front, back, face_opacity
        self.faces = VGroup(*[VMobject() for _ in range(nt)])
        self.edges = VGroup(VMobject(), VMobject())
        self.fibers = VGroup(*[Line(ORIGIN, RIGHT) for _ in range(n_fib)])
        self.core = VMobject()
        self.add(self.faces, self.core, self.fibers, self.edges)
        self.set_twist(twist)

    def dirn(self, t):
        a = self.tw * t / 2 + self.phase
        return np.cos(a) * np.array([np.cos(t), np.sin(t), 0]) + np.sin(a) * np.array([0, 0, 1.0])

    def point3(self, t, s=0.0):
        return self.R * np.array([np.cos(t), np.sin(t), 0]) + s * self.half * self.dirn(t)

    def point(self, t, s=0.0):
        return self.view.project(self.point3(t, s))

    def set_twist(self, tw):
        self.tw = float(tw)
        P, D = self.view.project, self.view.depth
        ts = np.linspace(0, TAU, self.nt + 1)
        order = sorted(range(self.nt), key=lambda k: D(self.point3((ts[k] + ts[k + 1]) / 2)))
        for f, k in zip(self.faces, order):
            t0, t1 = ts[k], ts[k + 1]
            q = [P(self.point3(t0, -1)), P(self.point3(t1, -1)), P(self.point3(t1, 1)), P(self.point3(t0, 1))]
            tm = (t0 + t1) / 2
            nrm = np.cross(self.point3(tm + 1e-3) - self.point3(tm - 1e-3), self.dirn(tm))
            col = self.front if D(nrm) >= 0 else self.back
            f.set_points_as_corners(q + [q[0]]).set_fill(col, opacity=self.fop).set_stroke(col, 0.6, opacity=self.fop)
        for e, s in zip(self.edges, (-1, 1)):
            e.set_points_smoothly([P(self.point3(t, s)) for t in np.linspace(0, TAU, 161)]).set_stroke(self.color, 2.2)
        self.core.set_points_smoothly([P(self.point3(t)) for t in np.linspace(0, TAU, 121)]).set_stroke(self.color, 1.5, opacity=0.6)
        for k, ln in enumerate(self.fibers):
            t = TAU * k / self.n_fib
            ln.put_start_and_end_on(P(self.point3(t, -1)), P(self.point3(t, 1)))
            ln.set_stroke(self.color, 1.2, opacity=0.85 if D(self.point3(t)) >= 0 else 0.3)
        return self

    def fiber(self, t, color=ART["gold"], width=4.0):
        return Line(self.point(t, -1), self.point(t, 1)).set_stroke(color, width)

    def section(self, sfun, color=ART["gold"], width=3.5, n=161):
        """s(t) ∈ [−1, 1]（纖維上的位置）的截面曲線；s(0) ≠ s(2π) 時在 t = 2π 斷開（看得出不連續）。"""
        pts = [self.point(t, float(sfun(t))) for t in np.linspace(0, TAU, n)]
        return VMobject().set_points_smoothly(pts).set_stroke(color, width)


class MatTile(VGroup):
    """矩陣磚：MatTile(M, center, cell=0.46, vmax=None, places=0, label=None, color=ART["foam"])；熱度色格＋圓角外框＋數字＋下方 Tex 標籤。
    .grid（TensorGrid）、.frame、.tag；.cell(i, j)、.set_values(M)。E₁₂、H、[A,B] 這類 2×2 用。"""

    def __init__(self, M, center=ORIGIN, cell=0.46, vmax=None, places=0, label=None, color=ART["foam"], font_size=None, label_size=28):
        super().__init__()
        self.grid = TensorGrid(M, center, cell=cell, gap=0.05, vmax=vmax, places=places, font_size=font_size)
        self.grid.remove(self.grid.threads)
        fr = RoundedRectangle(width=self.grid.squares.get_width() + 0.22, height=self.grid.squares.get_height() + 0.22, corner_radius=0.14)
        self.frame = fr.move_to(self.grid.squares).set_fill(color, opacity=0.06).set_stroke(color, 2)
        self.tag = VGroup()
        if label:
            self.tag = Tex(label, font_size=label_size).set_color(color).next_to(self.frame, DOWN, buff=0.12)
        self.add(self.frame, self.grid, self.tag)

    def cell(self, i, j):
        return self.grid.cell(i, j)

    def set_values(self, M, vmax=None):
        self.grid.set_values(M, vmax)
        return self


class SignTable(VGroup):
    """(k, ℓ) 號表：SignTable(kmax=2, center, cell=0.78)：格 (k, ℓ) 是 (−1)^{kℓ+1}；+ 金色、− 紫色暗。
    .cell(k, l)、.sign(k, l)、.value(k, l)；.row_heads（k）、.col_heads（ℓ）；.light(k, l)→發光動畫。"""

    def __init__(self, kmax=2, center=ORIGIN, cell=0.78, font_size=34):
        super().__init__()
        c = np.asarray(center, float)
        n = kmax + 1
        pitch = cell + 0.1
        self._cell, self._sign, self._val = {}, {}, {}
        self.cells, self.signs, self.row_heads, self.col_heads = VGroup(), VGroup(), VGroup(), VGroup()
        for k in range(n):
            for l in range(n):
                val = (-1) ** (k * l + 1)
                p = c + np.array([(l - (n - 1) / 2) * pitch, ((n - 1) / 2 - k) * pitch, 0])
                col = POS if val > 0 else NEG
                sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.14).move_to(p)
                sq.set_fill(col, opacity=0.5 if val > 0 else 0.16).set_stroke(col, 1.5, opacity=0.8)
                sg = Tex("+" if val > 0 else "-", font_size=font_size).set_color(ART["ink"] if val > 0 else col).move_to(p)
                self._cell[k, l], self._sign[k, l], self._val[k, l] = sq, sg, val
                self.cells.add(sq)
                self.signs.add(sg)
            self.row_heads.add(Tex(str(k), font_size=font_size - 4).set_color(WARM).move_to(c + np.array([-(n + 1) / 2 * pitch, ((n - 1) / 2 - k) * pitch, 0])))
            self.col_heads.add(Tex(str(k), font_size=font_size - 4).set_color(COOL).move_to(c + np.array([(k - (n - 1) / 2) * pitch, (n + 1) / 2 * pitch, 0])))
        self.corner = VGroup(Tex("k", font_size=font_size - 6).set_color(WARM), Tex(r"\ell", font_size=font_size - 6).set_color(COOL))
        self.corner[0].move_to(c + np.array([-(n + 1) / 2 * pitch, (n + 1) / 2 * pitch - 0.14, 0]))
        self.corner[1].move_to(c + np.array([-(n + 1) / 2 * pitch + 0.22, (n + 1) / 2 * pitch + 0.08, 0]))
        self.add(self.cells, self.signs, self.row_heads, self.col_heads, self.corner)

    def cell(self, k, l):
        return self._cell[k, l]

    def sign(self, k, l):
        return self._sign[k, l]

    def value(self, k, l):
        return self._val[k, l]

    def light(self, k, l, color=POS):
        halo = glow(self._cell[k, l].copy().set_fill(opacity=0), color, layers=5, spread=9, peak=0.45)[0]
        self.add(halo)
        return AnimationGroup(FadeIn(halo), Indicate(self._sign[k, l], color=color, scale_factor=1.3))


def covector_stripes(a, center=ORIGIN, scale=1.0, half=2.0, levels=range(-3, 4), color=ART["lime"], band=0.08, width=2.0):
    """餘向量 a 的等值線族 a·x = c（c ∈ levels）剪在正方形 [−half, half]² 裡；相鄰兩線之間交錯淡色帶。VGroup(帶, 線)。
    畫面點 = center + scale·(x, y)。"""
    a = np.asarray(a, float)
    c0 = np.asarray(center, float)
    sq = [np.array(q, float) for q in ((-half, -half), (half, -half), (half, half), (-half, half))]

    def clip(poly, nrm, off, keep_le):
        out = []
        for i in range(len(poly)):
            p, q = poly[i], poly[(i + 1) % len(poly)]
            fp, fq = nrm @ p - off, nrm @ q - off
            inp, inq = (fp <= 1e-12) if keep_le else (fp >= -1e-12), (fq <= 1e-12) if keep_le else (fq >= -1e-12)
            if inp:
                out.append(p)
            if inp != inq:
                out.append(p + (q - p) * (fp / (fp - fq)))
        return out

    to3 = lambda q: c0 + scale * np.array([q[0], q[1], 0])  # noqa: E731
    lines, bands = VGroup(), VGroup()
    lv = sorted(levels)
    for i, cv in enumerate(lv):
        seg = clip(clip(sq, a, cv - 1e-6, False), a, cv + 1e-6, True)
        if len(seg) >= 2:
            pts = sorted(seg, key=lambda q: q @ np.array([-a[1], a[0]]))
            lines.add(Line(to3(pts[0]), to3(pts[-1])).set_stroke(color, width, opacity=1.0 if cv == 0 else 0.75))
        if i + 1 < len(lv) and i % 2 == 0:
            poly = clip(clip(sq, a, cv, False), a, lv[i + 1], True)
            if len(poly) >= 3:
                bands.add(Polygon(*[to3(q) for q in poly]).set_fill(color, opacity=band).set_stroke(width=0))
    return VGroup(bands, lines)


def glass_plane(view, p, t1, t2, half=0.7, color=ART["lime"], opacity=0.22, width=1.6):
    """投影的切平面卡片（毛玻璃）：p ± half·t1 ± half·t2 四角，漸層填色＋亮邊。p、t1、t2 是 3D 世界座標。"""
    p, t1, t2 = (np.asarray(q, float) for q in (p, t1, t2))
    q = [view.project(p + half * (s1 * t1 + s2 * t2)) for s1, s2 in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    card = VMobject().set_points_as_corners(q + [q[0]])
    card.set_fill([color, interpolate_color(color, ART["bg"], 0.6)], opacity=opacity).set_stroke(color, width, opacity=0.8)
    return card


def sphere_art(view, R=2.0, n_lon=6, lats=(-60, -30, 0, 30, 60), color=ART["foam"]):
    """球面底圖：發光輪廓＋淡經緯線（TD.sphere_outline、TD.sphere_wire 的美術版）。VGroup(輪廓光暈組, 經緯線)。"""
    rim = TD.sphere_outline(view, R, color=color, width=2.2)
    rim.set_fill(color, opacity=0.04)
    wire = TD.sphere_wire(view, R, lats=lats, n_lon=n_lon, color=ART["muted"], width=1.0)
    return VGroup(glow(rim, color, layers=4, spread=8, peak=0.2), wire)


def half_plane(xr=(-3, 3), yr=(0, 4), center=ORIGIN, width=6.0, step=1.0, labels=True, color=ART["foam"]):
    """ax+b 群／雙曲半平面的畫布：回傳 VGroup(淡底, TD.HalfPlane)，.H 是 HalfPlane（用 .H.p、.H.arrow、.H.curve）。
    包成 VGroup 才能 FadeIn(scale=…)（HalfPlane.scale 是數字）。"""
    H = TD.HalfPlane(xr, yr, center=center, width=width, step=step, labels=labels, grid_color="#2E3850", boundary_color=color)
    bg = Rectangle(width=width, height=H.scale * (yr[1] - yr[0])).move_to(H.p((xr[0] + xr[1]) / 2, (yr[0] + yr[1]) / 2))
    bg.set_fill([interpolate_color(color, ART["bg"], 0.8), ART["bg"]], opacity=0.35).set_stroke(width=0)
    g = VGroup(bg, H)
    g.H = H
    return g


# ============================================================================ 第 5 章元件（規劃代理人 2026-11-04 加；上面全部不動）
# 一行用法見 notes\tdraw_cheatsheet.md「AK 第 5 章元件」；展示幕 scenes\g5_gallery.py。母題 A–E 見 ref\ai\dg_reader_ch5.md §4。
KPOS = (SLATE, "#7A4A5E", ART["peach"], ART["gold"], "#FFF0C8")      # 曲率熱圖：正＝暖
KNEG = (SLATE, "#2B587A", ART["pine"], ART["teal"], ART["foam"])     # 負＝冷
NIGHT = "#0A0D16"


def _ramp(stops, t):
    t = float(np.clip(t, 0, 1))
    n = len(stops) - 1
    s = t * n
    k = min(int(s), n - 1)
    return interpolate_color(stops[k], stops[k + 1], s - k)


def ink_on(col):
    """在 col 色塊上寫字用的顏色：亮底用夜藍、暗底用墨白。"""
    r, g, b = color_to_rgb(col)
    return ART["bg"] if 0.299 * r + 0.587 * g + 0.114 * b > 0.62 else ART["ink"]


def kheat(val, vmax=1.0):
    """曲率熱度色：正＝暖（酒紅→桃→金→淡金）、0＝深石板、負＝冷（藍→松→青→泡沫）；|val| ≥ vmax 飽和。（AK.heat 是張量格子用的另一套。）"""
    t = float(np.clip(val / vmax, -1, 1))
    return _ramp(KPOS, t ** 0.75) if t >= 0 else _ramp(KNEG, (-t) ** 0.75)


def _shade(col, s):
    """明暗：s < 1 往底色壓暗、s > 1 往白提亮。"""
    return interpolate_color(ART["bg"], col, float(np.clip(s, 0, 1))) if s <= 1 else interpolate_color(col, WHITE, float(min(0.5, s - 1)))


def _para_glyph(p, val, vmax, size):
    """小平行四邊形符號（2-形式）：面積 ∝ |val|、金正紫負（負的鏡射）＋定向小弧。"""
    p = np.asarray(p, float)
    a = min(1.0, abs(val) / vmax) if vmax > 0 else 0.0
    if a < 0.02:
        return VGroup(Dot(p, radius=0.001).set_opacity(0))
    s = size * (0.3 + 0.7 * np.sqrt(a))
    sg = 1 if val > 0 else -1
    sk, hy = 0.34 * s * sg, 0.4 * s
    q = [p + np.array(c) for c in ((-s / 2 - sk / 2, -hy, 0), (s / 2 - sk / 2, -hy, 0), (s / 2 + sk / 2, hy, 0), (-s / 2 + sk / 2, hy, 0))]
    col = POS if sg > 0 else NEG
    body = Polygon(*q).set_fill([col, interpolate_color(col, ART["bg"], 0.45)], opacity=0.92).set_stroke(WHITE, 1.0, opacity=0.55)
    r = 0.16 * s
    ang = np.linspace(0.5, 0.5 + sg * 1.5 * PI, 14)
    spin = _spin([p + r * np.array([np.cos(t), np.sin(t), 0]) for t in ang], ART["bg"], 1.6, 0.05)
    return VGroup(body, spin)


class CurvMatrix(VGroup):
    """母題 A 曲率色塊矩陣：CurvMatrix(M, center, cell=0.7, gap=0.1, vmax=None, places=0, glyph="num"|"para"|"both"|"none", skew=False, texts=None,
    label=None, color=ART["peach"], brackets=True, tint=None)。色塊暖正冷負（AK.kheat），亮度＝大小；glyph="para" 每格一個小平行四邊形（2-形式，金正紫負），
    "both" 再在右下角放小數字，"none" 只有色塊（大矩陣用，例 22×22）；texts[i][j]＝Tex 字串時格中改放 Tex（色仍照 M）。
    skew=True：對角夜黑、上三角暖、下三角冷（互補色）。tint＝單色調（例 ω 用 ART["teal"]、規範項用 ART["muted"]）：色塊＝石板→tint，亮度照 |值|，0 格暗。
    .cell(i,j)、.num(i,j)、.glyph(i,j)、.pos(i,j)、.values；.set_values(M)；.morph_to(M2, **kw)→動畫（要在 play 前一刻呼叫）；
    .ripple(color)→動畫（色塊沿反對角線起伏）；.plate(i, j, tex, color)→規範項薄層（灰，自己 add）；.brackets、.tag。"""

    def __init__(self, M, center=ORIGIN, cell=0.7, gap=0.1, vmax=None, places=0, glyph="num", skew=False, texts=None, label=None,
                 color=ART["peach"], brackets=True, font_size=None, label_size=30, tex_size=None, tint=None):
        super().__init__()
        M = np.asarray(M, float)
        self.tint = tint
        self.nr, self.nc = M.shape
        self.vmax = float(vmax) if vmax else max(1e-9, float(np.max(np.abs(M))))
        self.cell_size, self.pitch, self.places, self.glyph_mode, self.skew = cell, cell + gap, places, glyph, skew
        self.c = np.asarray(center, float)
        self.fs = font_size or int(round(44 * cell))
        self.squares, self.nums, self.glyphs, self.texs = VGroup(), VGroup(), VGroup(), VGroup()
        self._sq, self._nm, self._gl = {}, {}, {}
        for i in range(self.nr):
            for j in range(self.nc):
                p = self._pos0(i, j)
                sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.18 * cell).move_to(p).set_stroke(WHITE, 1, opacity=0.18)
                self._sq[i, j] = sq
                self.squares.add(sq)
                if texts is not None:
                    t = Tex(texts[i][j], font_size=tex_size or int(round(0.62 * self.fs))).set_color(ART["ink"]).move_to(p)
                    if t.get_width() > 0.9 * cell:
                        t.set_width(0.9 * cell)
                    self.texs.add(t)
                elif glyph in ("num", "both"):
                    fs = self.fs if glyph == "num" else int(round(0.5 * self.fs))
                    d = DecimalNumber(_z(M[i, j]), num_decimal_places=places, font_size=fs).set_color(ART["ink"])
                    d.move_to(p if glyph == "num" else p + np.array([0.3 * cell, -0.31 * cell, 0]))
                    self._nm[i, j] = d
                    self.nums.add(d)
                if glyph in ("para", "both") and texts is None:
                    g = _para_glyph(p if glyph == "para" else p + np.array([-0.1, 0.08, 0]) * cell, M[i, j], self.vmax, (0.62 if glyph == "para" else 0.5) * cell)
                    self._gl[i, j] = g
                    self.glyphs.add(g)
        hw, hh = self.nc * self.pitch / 2, self.nr * self.pitch / 2
        self.brackets = VGroup()
        if brackets:
            x0, x1, y0, y1, e = self.c[0] - hw - 0.04, self.c[0] + hw + 0.04, self.c[1] - hh, self.c[1] + hh, 0.13
            for xa, s in ((x0, 1), (x1, -1)):
                self.brackets.add(VMobject().set_points_as_corners([[xa + s * e, y1, 0], [xa, y1, 0], [xa, y0, 0], [xa + s * e, y0, 0]])
                                  .set_stroke(ART["ink"], 2.4, opacity=0.75))
        self.tag = VGroup()
        if label:
            self.tag = Tex(label, font_size=label_size).set_color(color).next_to(self.squares, DOWN, buff=0.2)
        self.values = M.copy()
        self._paint(M)
        self.add(self.squares, self.glyphs, self.nums, self.texs, self.brackets, self.tag)

    def _pos0(self, i, j):
        return self.c + np.array([(j - (self.nc - 1) / 2) * self.pitch, ((self.nr - 1) / 2 - i) * self.pitch, 0.0])

    def pos(self, i, j):
        """格 (i, j) 目前的中心（物件移動、copy 之後也對）。"""
        if len(self.squares) == self.nr * self.nc:
            return self.squares[i * self.nc + j].get_center().copy()
        return self._pos0(i, j)

    # 存取一律走 VGroup 索引（copy() 之後字典會指回原物件，VGroup 屬性才會被重新對應）
    def cell(self, i, j):
        return self.squares[i * self.nc + j]

    def num(self, i, j):
        return self.nums[i * self.nc + j] if len(self.nums) else None

    def glyph(self, i, j):
        return self.glyphs[i * self.nc + j] if len(self.glyphs) else None

    def _cells(self):
        return [((k // self.nc, k % self.nc), sq) for k, sq in enumerate(self.squares)]

    def color_of(self, i, j, v):
        if self.tint is not None:
            a = min(1.0, abs(v) / self.vmax)
            return interpolate_color(SLATE, self.tint, 0.12 + 0.78 * a ** 0.8) if a > 1e-9 else SLATE
        if self.skew:
            if i == j:
                return NIGHT
            t = 0.22 + 0.78 * min(1.0, abs(v) / self.vmax) ** 0.8
            return _ramp(KPOS if i < j else KNEG, t)
        return kheat(v, self.vmax)

    def _paint(self, M):
        for (i, j), sq in self._cells():
            col = self.color_of(i, j, M[i, j])
            sq.set_fill(col, opacity=0.95)
            if len(self.nums):
                self.num(i, j).set_color(ink_on(col))

    def set_values(self, M):
        M = np.asarray(M, float)
        self._paint(M)
        for (i, j), _ in self._cells():
            if len(self.nums):
                self.num(i, j).set_value(_z(round(float(M[i, j]), self.places)))
        for (i, j), _ in self._cells() if len(self.glyphs) else []:
            g = self.glyph(i, j)
            cs = self.squares[0].get_width()                      # 目前格寬（縮放後也對）
            p = self.pos(i, j) if self.glyph_mode == "para" else self.pos(i, j) + np.array([-0.1, 0.08, 0]) * cs
            g.become(_para_glyph(p, M[i, j], self.vmax, (0.62 if self.glyph_mode == "para" else 0.5) * cs))
        self.values = M.copy()
        return self

    def morph_to(self, M2, **kw):
        M0, M1 = self.values.copy(), np.asarray(M2, float)
        return UpdateFromAlphaFunc(self, lambda m, a: m.set_values((1 - a) * M0 + a * M1), **kw)

    def ripple(self, color=ART["gold"], lag=0.12):
        order = sorted(range(len(self.squares)), key=lambda k: k // self.nc + k % self.nc)
        return LaggedStart(*[Indicate(self.squares[k], scale_factor=1.12, color=color) for k in order], lag_ratio=lag)

    def plate(self, i, j, tex, color=ART["muted"], font_size=None):
        """規範項薄層：格子下緣一條半透明灰帶＋小 Tex（自己 self.add／FadeIn）。"""
        c = self.squares[0].get_width()
        band = RoundedRectangle(width=0.94 * c, height=0.34 * c, corner_radius=0.08 * c)
        band.move_to(self.pos(i, j) + np.array([0, -0.3 * c, 0])).set_fill(color, opacity=0.55).set_stroke(WHITE, 1, opacity=0.5)
        t = Tex(tex, font_size=font_size or int(round(0.42 * self.fs))).set_color(ART["ink"]).move_to(band)
        if t.get_width() > 0.86 * c:
            t.set_width(0.86 * c)
        return VGroup(band, t)


class CoeffBars(VGroup):
    """係數條（f₁…f_r、Σ_k、Pf）：CoeffBars(values, labels, center, width=3.0, height=1.6, vmax=None, colors=None, places=0, log=False)。
    正值向上、負值向下（有負值時零線在中間）；條頂數值、條下 Tex 標籤；log=True 用 log(1+|v|) 壓縮高度。
    .bar(k)、.num(k)、.label(k)、.baseline、.values；.set_values(vals)；.lock(ks=None)→動畫（金色扣環＋光暈：共軛下不動）；
    .dim(ks)→動畫（熄滅：奇數條）；.add_bar(label, value, color=NEG)→動畫（右邊長出新條，例 Pf）；.pulse(k, color)→動畫。"""

    def __init__(self, values, labels, center=ORIGIN, width=3.0, height=1.6, vmax=None, colors=None, places=0, log=False, bar_w=None,
                 font_size=24, label_size=28, color=ART["gold"]):
        super().__init__()
        vals = np.asarray(values, float)
        self.n0 = len(vals)
        self.c, self.width, self.height, self.places, self.log, self.fs, self.ls = np.asarray(center, float), width, height, places, log, font_size, label_size
        self.pitch = width / self.n0
        self.bw = bar_w or 0.5 * self.pitch
        neg = bool(np.any(vals < -1e-12))
        self.H = height / 2 if neg else height
        self.base_y = self.c[1] if neg else self.c[1] - height / 2
        self.vmax = float(vmax) if vmax else max(1e-9, float(np.max(np.abs(vals))))
        self.x0 = self.c[0] - width / 2 + self.pitch / 2
        self.colors = list(colors) if colors is not None else [color] * self.n0
        self.bars, self.nums, self.labels, self.locks = VGroup(), VGroup(), VGroup(), VGroup()
        self.baseline = Line([self.c[0] - width / 2, self.base_y, 0], [self.c[0] + width / 2, self.base_y, 0]).set_stroke(ART["muted"], 1.5, opacity=0.7)
        self.values = []
        for k, (v, lab) in enumerate(zip(vals, labels)):
            self._new_slot(k, float(v), lab, self.colors[k])
        self.add(self.baseline, self.bars, self.nums, self.labels, self.locks)

    def _h(self, v):
        a = np.log1p(abs(v)) / np.log1p(self.vmax) if self.log else abs(v) / self.vmax
        return max(0.035, self.H * min(1.0, a))

    def _make_bar(self, k, v, col):
        x, h = self.x0 + k * self.pitch, self._h(v)
        r = RoundedRectangle(width=self.bw, height=h, corner_radius=min(0.08, h / 2.05, self.bw / 2.05))
        r.move_to([x, self.base_y + (h / 2 if v >= 0 else -h / 2), 0])
        dark = interpolate_color(col, ART["bg"], 0.55)
        r.set_fill([col, dark] if v >= 0 else [dark, col], opacity=0.92 if abs(v) > 1e-12 else 0.35).set_stroke(col, 1.4, opacity=0.9)
        return r

    def _place_num(self, k, d, v):
        b = self.bars[k]
        d.next_to(b, UP if v >= 0 else DOWN, buff=0.1)

    def _new_slot(self, k, v, lab, col):
        b = self._make_bar(k, v, col)
        self.bars.add(b)
        d = DecimalNumber(_z(round(v, self.places)), num_decimal_places=self.places, font_size=self.fs).set_color(ART["ink"])
        self.nums.add(d)
        self._place_num(k, d, v)
        lt = Tex(lab, font_size=self.ls).set_color(col)
        lt.move_to([self.x0 + k * self.pitch, self.c[1] - self.height / 2 - 0.32, 0])
        self.labels.add(lt)
        self.values.append(v)
        self.colors = self.colors[:k] + [col] + self.colors[k + 1:] if k < len(self.colors) else self.colors + [col]
        return b, d, lt

    def bar(self, k):
        return self.bars[k]

    def num(self, k):
        return self.nums[k]

    def label(self, k):
        return self.labels[k]

    def set_values(self, vals):
        for k, v in enumerate(vals):
            v = float(v)
            self.bars[k].become(self._make_bar(k, v, self.colors[k]))
            self.nums[k].set_value(_z(round(v, self.places)))
            self._place_num(k, self.nums[k], v)
            self.values[k] = v
        return self

    def lock(self, ks=None, color=ART["gold"]):
        ks = range(len(self.bars)) if ks is None else ks
        anims = []
        for k in ks:
            b = self.bars[k]
            edge = b.get_top() if self.values[k] >= 0 else b.get_bottom()
            clamp = Line(edge + 0.62 * self.bw * LEFT, edge + 0.62 * self.bw * RIGHT).set_stroke(color, 4)
            g = glow(clamp, color, layers=4, spread=6, peak=0.35)
            self.locks.add(g)
            anims.append(FadeIn(g, scale=1.4))
        return LaggedStart(*anims, lag_ratio=0.15)

    def dim(self, ks):
        anims = []
        for k in ks:
            anims += [self.bars[k].animate.set_fill(opacity=0.1).set_stroke(opacity=0.25), self.nums[k].animate.set_opacity(0.3),
                      self.labels[k].animate.set_opacity(0.3)]
        return AnimationGroup(*anims)

    def add_bar(self, label, value, color=NEG):
        k = len(self.bars)
        b, d, lt = self._new_slot(k, float(value), label, color)
        x1 = self.x0 + k * self.pitch + self.pitch / 2
        new_base = Line(self.baseline.get_start(), [x1, self.base_y, 0]).set_stroke(ART["muted"], 1.5, opacity=0.7)
        halo = glow(b.copy().set_fill(opacity=0), color, layers=4, spread=7, peak=0.4)[0]
        self.locks.add(halo)
        return AnimationGroup(Transform(self.baseline, new_base), GrowFromEdge(b, DOWN if value >= 0 else UP), FadeIn(d, shift=0.2 * UP),
                              FadeIn(lt), FadeIn(halo))

    def pulse(self, k, color=ART["gold"]):
        return AnimationGroup(Indicate(self.bars[k], color=color, scale_factor=1.08), Indicate(self.nums[k], color=color))


class BianchiTriangle(VGroup):
    """母題 B 循環三角：BianchiTriangle(vectors, center, radius=1.0, labels=("X","Y","Z"), vec_center=None, scale=0.8, vec_labels=None,
    colors=(桃, 青, 紫), nabla=False)。左：X（上）→Y（右下）→Z（左下）三頂點＋中央順時針循環箭頭；右（vec_center，預設 center + 2.7 RIGHT）：
    三個向量（取前兩個分量）從同一點發出。nabla=True 每頂點加一支 ∇ 小箭頭。
    .verts、.vlabels、.cycle、.vecs、.vtags、.chain（頭尾相接的目標，未加入）、.zero（閉合光環＋0，未加入）；
    .rotate_labels()→動畫（三個標籤沿圓轉一格：X→Y 位置…）；.close_up()→動畫（三向量依序接成閉合三角，終點回到起點、光環亮起）。"""

    def __init__(self, vectors, center=ORIGIN, radius=1.0, labels=("X", "Y", "Z"), vec_center=None, scale=0.8, vec_labels=None,
                 colors=(ART["peach"], ART["teal"], ART["iris"]), nabla=False, font_size=34, vec_size=24):
        super().__init__()
        self.c, self.r = np.asarray(center, float), float(radius)
        self.ang = [PI / 2 - k * TAU / 3 for k in range(3)]
        P = [self.vpos(k) for k in range(3)]
        self.edges = VGroup(*[gradient_line(P[k], P[(k + 1) % 3], colors[k], colors[(k + 1) % 3], 2.5).set_stroke(opacity=0.55) for k in range(3)])
        self.verts = VGroup()
        for k in range(3):
            d = Circle(radius=0.2).move_to(P[k]).set_fill(colors[k], 0.25).set_stroke(colors[k], 2.5)
            self.verts.add(glow(d, colors[k], layers=3, spread=5, peak=0.3))
        self.vlabels = VGroup(*[Tex(lab, font_size=font_size).set_color(ART["ink"]).move_to(P[k]) for k, lab in enumerate(labels)])
        rr = 0.38 * self.r
        ang = np.linspace(PI / 2 + 0.5, PI / 2 + 0.5 - 1.6 * PI, 30)
        self.cycle = _spin([self.c + rr * np.array([np.cos(t), np.sin(t), 0]) for t in ang], ART["gold"], 3, 0.14)
        self.nablas = VGroup()
        if nabla:
            for k in range(3):
                tdir = np.array([np.sin(self.ang[k]), -np.cos(self.ang[k]), 0])
                base = P[k] + 0.3 * (P[k] - self.c) / np.linalg.norm(P[k] - self.c)
                ar = garrow(base, base + 0.45 * tdir, ART["gold"], 3.5)
                self.nablas.add(VGroup(ar, Tex(r"\nabla", font_size=24).set_color(ART["gold"]).next_to(base + 0.22 * tdir, (P[k] - self.c), buff=0.06)))
        self.vc = np.asarray(vec_center, float) if vec_center is not None else self.c + 2.7 * RIGHT
        self.s = float(scale)
        V = [np.array([*np.asarray(v, float)[:2], 0.0]) for v in vectors]
        self.V, self.colors = V, colors
        self.vecs = VGroup(*[garrow(self.vc, self.vc + self.s * V[k], colors[k], 4.5) for k in range(3)])
        self.vtags = VGroup()
        if vec_labels:
            for k in range(3):
                e = self.vc + self.s * V[k]
                dirn = V[k] / (np.linalg.norm(V[k]) + 1e-9)
                self.vtags.add(Tex(vec_labels[k], font_size=vec_size).set_color(colors[k]).next_to(e, dirn if np.linalg.norm(V[k]) > 1e-9 else UP, buff=0.12))
        pts = [np.zeros(3)]
        for k in range(3):
            pts.append(pts[-1] + self.s * V[k])
        off = self.vc - (pts[0] + pts[1] + pts[2]) / 3
        self.chain_pts = [q + off for q in pts]
        self.chain = VGroup(*[garrow(self.chain_pts[k], self.chain_pts[k + 1], colors[k], 4.5) for k in range(3)])
        z0 = self.chain_pts[0]
        ring = Circle(radius=0.14).move_to(z0).set_stroke(ART["gold"], 3).set_fill(ART["gold"], 0.15)
        self.zero = VGroup(glow(ring, ART["gold"], layers=5, spread=8, peak=0.45),
                           Tex("0", font_size=30).set_color(ART["gold"]).next_to(z0, DL, buff=0.12))
        self.add(self.edges, self.verts, self.vlabels, self.cycle, self.nablas, self.vecs, self.vtags)

    def vpos(self, k, shift=0.0):
        a = self.ang[k % 3] - shift
        return self.c + self.r * np.array([np.cos(a), np.sin(a), 0])

    def rotate_labels(self):
        base = [lab.get_center().copy() for lab in self.vlabels]

        def upd(m, a):
            for k, lab in enumerate(m.vlabels):
                th = np.arctan2(base[k][1] - m.c[1], base[k][0] - m.c[0]) - a * TAU / 3
                lab.move_to(m.c + m.r * np.array([np.cos(th), np.sin(th), 0]))
        return UpdateFromAlphaFunc(self, upd)

    def close_up(self, lag=0.7):
        """三向量依序接成閉合三角（標籤跟著移到各邊外側），最後閉合光環亮起。"""
        moves = []
        ctr = sum(self.chain_pts[:3]) / 3
        for k in range(3):
            anims = [Transform(self.vecs[k], self.chain[k], path_arc=-0.3)]
            if len(self.vtags) == 3:
                mid = (self.chain_pts[k] + self.chain_pts[k + 1]) / 2
                d = mid - ctr
                d = d / (np.linalg.norm(d) + 1e-9)
                t = self.vtags[k]
                tgt = mid + d * (0.5 * t.get_width() * abs(d[0]) + 0.5 * t.get_height() * abs(d[1]) + 0.12)
                anims.append(t.animate.move_to(tgt))
            moves.append(AnimationGroup(*anims))
        return Succession(LaggedStart(*moves, lag_ratio=lag), FadeIn(self.zero, scale=1.6))


OCT_POS = {"T": (0, 0, 1), "Bot": (0, 0, -1), "A": (1, 0, 0), "B": (0, 1, 0), "C": (0, -1, 0), "D": (-1, 0, 0)}
OCT_FACES = {"22.5": ("T", "A", "B"), "22.8": ("T", "C", "D"), "22.6": ("Bot", "A", "C"), "22.7": ("Bot", "B", "D")}


class BianchiOctahedron(VGroup):
    """母題 B 八面體（Milnor）：BianchiOctahedron(view, center3=(0,0,0), size=1.3, labels=None, values=None, places=2)。
    六頂點照 DG.octa_vertices：上 T＝Rm(X,Y,Z,W)、下 Bot＝Rm(Z,W,X,Y)、腰 A(+x)、B(+y)、C(−y)、D(−x)；四個陰影面＝四條 Bianchi：
    "22.5"={T,A,B}、"22.8"={T,C,D}（金）、"22.6"={Bot,A,C}、"22.7"={Bot,B,D}（紫）；其餘四面不畫。labels/values：頂點鍵→Tex／數字。
    .chip(k)、.face(name)、.edges、.point(k)；.set_view(view)（轉動：UpdateFromAlphaFunc 裡呼叫）；.light_face(name, color)→動畫；
    .break_face(name)→動畫（閃玫瑰紅＝JR1 合不攏）；.cancel(k)→動畫（頂點閃一下變暗：成對消去）。"""

    def __init__(self, view, center3=(0, 0, 0), size=1.3, labels=None, values=None, places=2, font_size=24,
                 face_colors=None):
        super().__init__()
        self.view, self.o3, self.size = view, np.asarray(center3, float), float(size)
        lab = {"T": "XYZW", "Bot": "ZWXY", "A": "YZXW", "B": "ZXYW", "C": "WYXZ", "D": "XWYZ"}
        labels = labels or {k: f"R_{{{s}}}" for k, s in lab.items()}
        self.face_colors = face_colors or {"22.5": POS, "22.8": POS, "22.6": NEG, "22.7": NEG}
        self.faces = {k: VMobject() for k in OCT_FACES}
        self.face_group = VGroup(*self.faces.values())
        keys = list(OCT_POS)
        opp = {("T", "Bot"), ("A", "D"), ("B", "C")}
        self.pairs = [(a, b) for i, a in enumerate(keys) for b in keys[i + 1:] if (a, b) not in opp and (b, a) not in opp]
        self.edges = VGroup(*[Line(ORIGIN, RIGHT) for _ in self.pairs])
        self.chips = {}
        for k in keys:
            t = Tex(labels[k], font_size=font_size).set_color(ART["ink"])
            parts = [t]
            if values is not None and k in values:
                parts.append(DecimalNumber(_z(round(values[k], places)), num_decimal_places=places, font_size=font_size - 2).set_color(ART["gold"]))
            body = VGroup(*parts).arrange(DOWN, buff=0.06)
            box = RoundedRectangle(width=body.get_width() + 0.22, height=body.get_height() + 0.14, corner_radius=0.1)
            box.move_to(body).set_fill(ART["bg"], 0.82).set_stroke(ART["foam"], 1.2, opacity=0.6)
            self.chips[k] = VGroup(box, body)
        self.chip_group = VGroup(*self.chips.values())
        self.dots = {k: Dot(radius=0.06).set_fill(ART["ink"]) for k in keys}
        self.add(self.face_group, self.edges, VGroup(*self.dots.values()), self.chip_group)
        self.set_view(view)

    def point(self, k):
        return self.view.project(self.o3 + self.size * np.array(OCT_POS[k], float))

    def set_view(self, view):
        self.view = view
        for name, (a, b, c) in OCT_FACES.items():
            q = [self.point(a), self.point(b), self.point(c)]
            col = self.face_colors[name]
            self.faces[name].set_points_as_corners(q + [q[0]])
            if not getattr(self.faces[name], "_styled", False):
                self.faces[name].set_fill([col, interpolate_color(col, ART["bg"], 0.5)], opacity=0.32).set_stroke(col, 2, opacity=0.8)
                self.faces[name]._styled = True
        ctr = self.view.project(self.o3)
        for ln, (a, b) in zip(self.edges, self.pairs):
            ln.put_start_and_end_on(self.point(a), self.point(b))
            mid = self.o3 + self.size * (np.array(OCT_POS[a], float) + np.array(OCT_POS[b], float)) / 2
            ln.set_stroke(ART["foam"], 2.0, opacity=0.9 if self.view.depth(mid - self.o3) >= -1e-9 else 0.28)
        for k, ch in self.chips.items():
            p = self.point(k)
            d = p - ctr
            n = np.linalg.norm(d)
            d = d / n if n > 1e-6 else UP
            self.dots[k].move_to(p)
            ch.move_to(p + d * (0.5 * ch.get_width() * abs(d[0]) + 0.5 * ch.get_height() * abs(d[1]) + 0.1))
        return self

    def chip(self, k):
        return self.chips[k]

    def face(self, name):
        return self.faces[name]

    def light_face(self, name, color=None):
        col = color or self.face_colors[name]
        f = self.faces[name]
        halo = glow(f.copy().set_fill(opacity=0).set_stroke(col, 3), col, layers=4, spread=7, peak=0.4)[0]
        self.add(halo)
        return AnimationGroup(f.animate.set_fill(col, opacity=0.6), FadeIn(halo),
                              *[Indicate(self.chips[k], color=col, scale_factor=1.12) for k in OCT_FACES[name]])

    def break_face(self, name):
        f = self.faces[name]
        a, b, c = (self.point(k) for k in OCT_FACES[name])
        return AnimationGroup(f.animate.set_fill(ART["rose"], opacity=0.55).set_stroke(ART["rose"], 3),
                              Flash((a + b + c) / 3, color=ART["rose"], flash_radius=0.45, line_length=0.2), WiggleOutThenIn(self.chips[OCT_FACES[name][1]]))

    def cancel(self, k, color=ART["muted"]):
        return Succession(Indicate(self.chips[k], color=ART["gold"], scale_factor=1.15), self.chips[k].animate.set_opacity(0.3))


class HomotopyCylinder(VGroup):
    """母題 C 同倫柱 M×[0,1]：HomotopyCylinder(center, radius=1.3, height=2.6, tilt=0.3, base=f0, top=f1, vmax=1.0, n_ring=5, n_sec=28, n_flow=7)。
    f(ρ, θ) → 值（ρ ∈ [0,1]、θ 弧度），底盤（t=0）與頂盤（t=1）是熱圖（AK.kheat，暖正冷負）；透明柱身、背後虛線、前方 n_flow 條流線。
    .base、.top、.walls、.flows、.dots（流光點，起初在底）、.ticks（t=0、t=1）；.y(t)；.disc(t, f, opacity)→新熱盤（自己 add）；
    .slices(n, f)→n 張半透明薄片；.flow(run_time 由 play 給)→動畫（光點沿流線由底流到頂）。"""

    def __init__(self, center=ORIGIN, radius=1.3, height=2.6, tilt=0.3, base=None, top=None, vmax=1.0, n_ring=5, n_sec=28, n_flow=7,
                 color=ART["foam"], flow_color=ART["gold"], ticks=True):
        super().__init__()
        self.c, self.r, self.h, self.ry, self.vmax = np.asarray(center, float), float(radius), float(height), float(radius) * tilt, vmax
        self.n_ring, self.n_sec, self.color = n_ring, n_sec, color
        base = base or (lambda rho, th: 0.0)
        top = top or (lambda rho, th: vmax)
        cx, y0, y1 = self.c[0], self.y(0), self.y(1)
        glass = Polygon([cx - self.r, y0, 0], [cx + self.r, y0, 0], [cx + self.r, y1, 0], [cx - self.r, y1, 0])
        glass.set_fill([interpolate_color(color, ART["bg"], 0.7), ART["bg"]], opacity=0.25).set_stroke(width=0)
        back = DashedVMobject(self._arc(0, 0, PI), num_dashes=22).set_stroke(color, 1.5, opacity=0.5)
        front = self._arc(0, PI, TAU).set_stroke(color, 2, opacity=0.8)
        sides = VGroup(Line([cx - self.r, y0, 0], [cx - self.r, y1, 0]), Line([cx + self.r, y0, 0], [cx + self.r, y1, 0])).set_stroke(color, 2.2, opacity=0.85)
        self.walls = VGroup(glass, back, sides, front)
        self.base = self.disc(0, base)
        self.top = self.disc(1, top)
        self.flows, self.dots = VGroup(), VGroup()
        for k in range(n_flow):
            th = PI + (k + 0.5) / n_flow * PI
            xs = cx + self.r * np.cos(th)
            yo = self.ry * np.sin(th)
            pts = [np.array([xs + 0.07 * self.r * np.sin(2.2 * s * PI + k), y0 + yo + s * (y1 - y0), 0]) for s in np.linspace(0, 1, 16)]
            fl = VMobject().set_points_smoothly(pts).set_stroke([flow_color, ART["teal"]], 2, opacity=0.55)
            self.flows.add(fl)
            self.dots.add(glow(Dot(pts[0], radius=0.05).set_fill(flow_color).set_stroke(flow_color, 2), flow_color, layers=3, spread=6, peak=0.4))
        self.ticks = VGroup()
        if ticks:
            for t, s in ((0, "t=0"), (1, "t=1")):
                self.ticks.add(Tex(s, font_size=24).set_color(ART["muted"]).move_to([cx + self.r + 0.45, self.y(t), 0]))
        self.add(self.walls[:3], self.base, self.flows, self.walls[3], self.top, self.dots, self.ticks)

    def y(self, t):
        return self.c[1] - self.h / 2 + t * self.h

    def _ell(self, t, rho, th):
        return np.array([self.c[0] + self.r * rho * np.cos(th), self.y(t) + self.ry * rho * np.sin(th), 0])

    def _arc(self, t, a, b, n=40):
        return VMobject().set_points_smoothly([self._ell(t, 1, th) for th in np.linspace(a, b, n)])

    def disc(self, t, f, opacity=0.92, rim=True):
        g = VGroup()
        rs, ts = np.linspace(0, 1, self.n_ring + 1), np.linspace(0, TAU, self.n_sec + 1)
        for i in range(self.n_ring):
            for j in range(self.n_sec):
                q = [self._ell(t, rs[i], ts[j]), self._ell(t, rs[i + 1], ts[j]), self._ell(t, rs[i + 1], ts[j + 1]), self._ell(t, rs[i], ts[j + 1])]
                col = kheat(f((rs[i] + rs[i + 1]) / 2, (ts[j] + ts[j + 1]) / 2), self.vmax)
                g.add(Polygon(*q).set_fill(col, opacity).set_stroke(col, 0.5, opacity=opacity))
        if rim:
            e = self._arc(t, 0, TAU, 60).set_stroke(self.color, 2.2)
            g.add(glow(e, self.color, layers=3, spread=5, peak=0.25))
        return g

    def slices(self, n, f, opacity=0.4):
        return VGroup(*[self.disc(t, f, opacity, rim=True) for t in np.linspace(0, 1, n)])

    def flow(self, lag=0.08):
        return LaggedStart(*[MoveAlongPath(d, fl, rate_func=linear) for d, fl in zip(self.dots, self.flows)], lag_ratio=lag)


class PantsCobordism(VGroup):
    """配邊褲管（母題 C 的拓撲兄弟）：PantsCobordism(center, width=3.0, height=2.6, legs=2, color=ART["iris"], ring_color=ART["gold"], tilt=0.28)。
    上口一個環（M₁），下口 legs 個環（legs=2 褲管、1 圓柱、0 碗＝只有一個邊界：M = ∂N）。.top_ring、.rings（全部口，上口在 [0]）、.body；
    .glow_ring(k, color)→動畫。"""

    def __init__(self, center=ORIGIN, width=3.0, height=2.6, legs=2, color=ART["iris"], ring_color=ART["gold"], tilt=0.28):
        super().__init__()
        c = np.asarray(center, float)
        cx, yt, yb = c[0], c[1] + height / 2, c[1] - height / 2
        wt = 0.62 * width if legs == 2 else 0.7 * width
        self.ring_color, self.tilt = ring_color, tilt

        def ell(x0, y0, w, th):
            return np.array([x0 + w / 2 * np.cos(th), y0 + w / 2 * tilt * np.sin(th), 0])

        def bez(p0, p1, p2, p3, n=24):
            return [((1 - s) ** 3) * p0 + 3 * s * (1 - s) ** 2 * p1 + 3 * s * s * (1 - s) * p2 + s ** 3 * p3 for s in np.linspace(0, 1, n)]
        A = lambda *q: np.array([*q, 0.0])  # noqa: E731
        pts = []
        top_front = [ell(cx, yt, wt, th) for th in np.linspace(0, -PI, 30)]          # 右 → 左（前半弧）
        if legs == 2:
            xl, xr, wl = cx - 0.27 * width, cx + 0.27 * width, 0.38 * width
            left = bez(A(cx - wt / 2, yt), A(cx - wt / 2, yt - 0.4 * height), A(xl - wl / 2, yb + 0.45 * height), A(xl - wl / 2, yb))
            legL = [ell(xl, yb, wl, th) for th in np.linspace(PI, TAU, 24)]
            crotch = bez(A(xl + wl / 2, yb), A(xl + wl / 2, yb + 0.3 * height), A(cx - 0.12 * width, yb + 0.48 * height), A(cx, yb + 0.48 * height))
            crotch += bez(A(cx, yb + 0.48 * height), A(cx + 0.12 * width, yb + 0.48 * height), A(xr - wl / 2, yb + 0.3 * height), A(xr - wl / 2, yb))
            legR = [ell(xr, yb, wl, th) for th in np.linspace(PI, TAU, 24)]
            right = bez(A(xr + wl / 2, yb), A(xr + wl / 2, yb + 0.45 * height), A(cx + wt / 2, yt - 0.4 * height), A(cx + wt / 2, yt))
            pts = [*left, *legL, *crotch, *legR, *right, *top_front]                     # 左緣↓、左褲口前弧、褲襠、右褲口、右緣↑、上口前弧
            bottoms = [(xl, wl), (xr, wl)]
        elif legs == 1:
            left = bez(A(cx - wt / 2, yt), A(cx - 0.42 * wt, yt - 0.4 * height), A(cx - 0.42 * wt, yb + 0.4 * height), A(cx - wt / 2, yb))
            legC = [ell(cx, yb, wt, th) for th in np.linspace(PI, TAU, 30)]
            right = [A(2 * cx - q[0], q[1]) for q in reversed(left)]
            pts = [*left, *legC, *right, *top_front]
            bottoms = [(cx, wt)]
        else:
            bowl = bez(A(cx - wt / 2, yt), A(cx - wt / 2, yt - 1.15 * height), A(cx + wt / 2, yt - 1.15 * height), A(cx + wt / 2, yt), 40)
            pts = [*bowl, *top_front]
            bottoms = []
        body = VMobject().set_points_smoothly(pts + [pts[0]])
        body.set_fill([interpolate_color(color, ART["bg"], 0.25), interpolate_color(color, ART["bg"], 0.75)], opacity=0.55).set_stroke(color, 2.4, opacity=0.9)
        self.body = body
        top = VMobject().set_points_smoothly([ell(cx, yt, wt, th) for th in np.linspace(0, TAU, 61)]).set_stroke(ring_color, 3)
        top.set_fill(interpolate_color(color, ART["bg"], 0.8), opacity=0.7)
        self.top_ring = glow(top, ring_color, layers=4, spread=6, peak=0.3)
        self.rings = [self.top_ring]
        brs = VGroup()
        for x0, w in bottoms:
            front = VMobject().set_points_smoothly([ell(x0, yb, w, th) for th in np.linspace(PI, TAU, 31)]).set_stroke(ring_color, 3)
            backa = DashedVMobject(VMobject().set_points_smoothly([ell(x0, yb, w, th) for th in np.linspace(0, PI, 31)]), num_dashes=14)
            backa.set_stroke(ring_color, 2, opacity=0.6)
            g = glow(front, ring_color, layers=4, spread=6, peak=0.3)
            grp = VGroup(backa, g)
            brs.add(grp)
            self.rings.append(grp)
        self.add(body, brs, self.top_ring)

    def glow_ring(self, k, color=None):
        col = color or ART["gold"]
        r = self.rings[k]
        return AnimationGroup(Indicate(r, color=col, scale_factor=1.06), Flash(r.get_center(), color=col, flash_radius=r.get_width() / 2 + 0.1, line_length=0.15))


class PullbackTower(VGroup):
    """母題 D 拉回三層塔：PullbackTower(center, width=4.0, depth=1.2, gap=1.45, labels=("N","M","E"), colors=(泡沫, 桃, 紫), skew=0.6)。
    三張斜投影毛玻璃板（k = 0 底 N、1 中 M、2 頂＝纖維／E），左側 Tex 標籤。.sheet(k)、.tag(k)、.p(k, s, t)（板上局部座標 s, t ∈ [−1, 1] →畫面點）；
    .beam(k_from, k_to, s, t, color)→垂直光束；.drop(mob, k_from, k_to, color)→(動畫, 目標複本)：mob 的複本沿光束降到 k_to 層。"""

    def __init__(self, center=ORIGIN, width=4.0, depth=1.2, gap=1.45, labels=("N", "M", "E"), colors=(ART["foam"], ART["peach"], ART["iris"]),
                 skew=0.6, font_size=32):
        super().__init__()
        self.c, self.w, self.d, self.gap, self.skew = np.asarray(center, float), width, depth, gap, skew
        self.sheets, self.tags = VGroup(), VGroup()
        for k in range(3):
            q = [self.p(k, s, t) for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            sh = Polygon(*q).set_fill([colors[k], interpolate_color(colors[k], ART["bg"], 0.7)], opacity=0.2).set_stroke(colors[k], 2, opacity=0.8)
            self.sheets.add(sh)
            if labels and labels[k]:
                self.tags.add(Tex(labels[k], font_size=font_size).set_color(colors[k]).next_to(self.p(k, -1, 0), LEFT, buff=0.3))
        self.add(self.sheets, self.tags)

    def p(self, k, s, t):
        return self.c + np.array([0, (k - 1) * self.gap, 0]) + s * np.array([self.w / 2, 0, 0]) + t * np.array([self.skew * self.d / 2, self.d / 2 * 0.62, 0])

    def sheet(self, k):
        return self.sheets[k]

    def tag(self, k):
        return self.tags[k]

    def beam(self, k_from, k_to, s=0.0, t=0.0, color=ART["gold"]):
        ln = gradient_line(self.p(k_from, s, t), self.p(k_to, s, t), color, ART["teal"], 2.5).set_stroke(opacity=0.7)
        return glow(ln, color, layers=3, spread=5, peak=0.2)

    def drop(self, mob, k_from, k_to, color=ART["gold"]):
        sh = self.p(k_to, 0, 0) - self.p(k_from, 0, 0)
        tgt = mob.copy().shift(sh)
        trail = VGroup(*[gradient_line(q, q + sh, color, ART["teal"], 2).set_stroke(opacity=0.45)
                         for q in (mob.get_left(), mob.get_center(), mob.get_right())])
        return AnimationGroup(TransformFromCopy(mob, tgt, path_arc=0), ShowCreation(trail, lag_ratio=0.2)), VGroup(tgt, trail)


def glow_paths(sq, path_a=("top", "right"), path_b=("left", "bottom"), ca=ART["gold"], cb=ART["teal"], meet="br"):
    """交換方塊兩路發光匯合（CommSquareArt）：兩條路徑的箭頭依序亮成發光色，終點節點閃光。回傳 Succession；光暈留在畫面（存 sq.path_glows）。"""
    sq.path_glows = VGroup()
    groups = []
    for keys, col in ((path_a, ca), (path_b, cb)):
        anims = []
        for k in keys:
            g = glow(sq.arrow(k).copy().set_color(col).set_stroke(width=5), col, layers=4, spread=7, peak=0.35)
            sq.path_glows.add(g)
            anims.append(AnimationGroup(FadeIn(g[0]), ShowCreation(g[1])))
        groups.append(Succession(*anims))
    node = sq.node(meet)
    return Succession(groups[0], groups[1], AnimationGroup(Flash(node.get_center(), color=ca, flash_radius=0.5), Indicate(node, color=ca)))


class HeatSurface(VGroup):
    """曲率熱圖曲面（不用 Surface／Sphere；小面片＋畫家演算法＋Lambert 明暗）：
    HeatSurface(view, P=None, K=None, ur=(0, π), vr=(0, 2π), nu=28, nv=36, vmax=1.0, scale=1.0, origin3=(0,0,0), opacity=0.97,
    light=(−0.45, 0.55, 0.7), keep=None, cmap=None, patches=None)。P(u, v) → ℝ³、K(u, v) → 值（預設 AK.kheat 暖正冷負；cmap 可換）；
    patches=[(P, K, ur, vr, nu, nv), …] 多片一起排序；keep(p3, 片號) → False 的面片挖掉（只在建立時判斷）。
    .facets；.set_view(view)；.set_surface(P=None, K=None)（形變，面片數不變；多片時給 list）；.project(p3)；.vmax。
    類別方法：.sphere(view, R)、.spheroid(view, a, c)、.torus(view, R, r)、.genus(view, g, R, r)、.graph(view, f, xr, yr, val)。"""

    def __init__(self, view, P=None, K=None, ur=(0, PI), vr=(0, TAU), nu=28, nv=36, vmax=1.0, scale=1.0, origin3=(0, 0, 0), opacity=0.97,
                 light=(-0.45, 0.55, 0.7), keep=None, cmap=None, patches=None, stroke=0.6):
        super().__init__()
        self.view, self.vmax, self.s, self.o3, self.opacity, self.stroke = view, float(vmax), float(scale), np.asarray(origin3, float), opacity, stroke
        L = np.asarray(light, float)
        self.L = L / np.linalg.norm(L)
        self.cmap = cmap or (lambda val: kheat(val, self.vmax))
        self.patches = [list(p) for p in patches] if patches else [[P, K, ur, vr, nu, nv]]
        self._quads()
        self.masks = []
        for pi_, (C, _V) in enumerate(self.q):
            ctr = self.o3 + self.s * C.mean(axis=1)
            self.masks.append(np.array([True if keep is None else bool(keep(p, pi_)) for p in ctr]))
        n = sum(int(m.sum()) for m in self.masks)
        self.facets = VGroup(*[VMobject() for _ in range(n)])
        self.add(self.facets)
        self._paint()

    def _quads(self):
        self.q = []
        for P, K, ur, vr, nu, nv in self.patches:
            us, vs = np.linspace(ur[0], ur[1], nu + 1), np.linspace(vr[0], vr[1], nv + 1)
            G = np.array([[np.asarray(P(a, b), float) for b in vs] for a in us])
            C = np.stack([G[:-1, :-1], G[1:, :-1], G[1:, 1:], G[:-1, 1:]], axis=2).reshape(-1, 4, 3)
            um, vm = (us[:-1] + us[1:]) / 2, (vs[:-1] + vs[1:]) / 2
            V = np.array([[float(K(a, b)) for b in vm] for a in um]).reshape(-1)
            self.q.append((C, V))

    def project(self, p3):
        return self.view.project(self.o3 + self.s * np.asarray(p3, float))

    def _paint(self):
        Mx = self.view.matrix()
        allC = np.concatenate([C[m] for (C, _), m in zip(self.q, self.masks)])
        allV = np.concatenate([V[m] for (_, V), m in zip(self.q, self.masks)])
        W = self.o3 + self.s * allC                                       # (n, 4, 3)
        cam = W @ Mx.T
        depth = cam[:, :, 2].mean(axis=1)
        nrm = np.cross(cam[:, 2] - cam[:, 0], cam[:, 3] - cam[:, 1])
        ln = np.linalg.norm(nrm, axis=1)
        ln[ln < 1e-12] = 1.0
        nrm = nrm / ln[:, None]
        facing = nrm[:, 2]
        nrm[facing < 0] *= -1
        lam = np.clip(nrm @ self.L, 0, 1)
        scr = self.view.center[None, None, :2] + self.view.scale * cam[:, :, :2]
        order = np.argsort(depth)
        for f, k in zip(self.facets, order):
            s = (0.4 + 0.72 * lam[k]) * (1.0 if facing[k] >= 0 else 0.82)
            col = _shade(self.cmap(allV[k]), s)
            pts = [np.array([q[0], q[1], 0.0]) for q in scr[k]]
            f.set_points_as_corners(pts + [pts[0]])
            f.set_fill(col, opacity=self.opacity).set_stroke(col, self.stroke, opacity=self.opacity)
        return self

    def set_view(self, view):
        self.view = view
        return self._paint()

    def set_surface(self, P=None, K=None):
        Ps = P if isinstance(P, (list, tuple)) else [P] * len(self.patches)
        Ks = K if isinstance(K, (list, tuple)) else [K] * len(self.patches)
        for pa, p_, k_ in zip(self.patches, Ps, Ks):
            if p_ is not None:
                pa[0] = p_
            if k_ is not None:
                pa[1] = k_
        self._quads()
        return self._paint()

    @classmethod
    def sphere(cls, view, R=1.0, nu=24, nv=36, vmax=1.5, **kw):
        from combkit import dg_core as DG
        return cls(view, lambda a, b: DG.sphere_point(a, b, R), lambda a, b: 1.0 / R ** 2, (0, PI), (0, TAU), nu, nv, vmax, **kw)

    @classmethod
    def spheroid(cls, view, a=1.0, c=2.0, nu=30, nv=36, vmax=2.0, **kw):
        from combkit import dg_core as DG
        return cls(view, lambda u_, v_: DG.spheroid_point(u_, v_, a, c), lambda u_, v_: DG.spheroid_K(u_, a, c), (0, PI), (0, TAU), nu, nv, vmax, **kw)

    @classmethod
    def torus(cls, view, R=2.0, r=1.0, nu=30, nv=48, vmax=1.0, **kw):
        from combkit import dg_core as DG
        return cls(view, lambda u_, v_: DG.torus_point(u_, v_, R, r), lambda u_, v_: float(DG.K_torus(u_, R, r)), (-PI, PI), (0, TAU), nu, nv, vmax, **kw)

    @classmethod
    def genus(cls, view, g=2, R=1.0, r=0.42, nu=22, nv=44, vmax=2.0, **kw):
        """虧格 g 示意：g = 0 球（半徑 R + r）、g = 1 環面、g ≥ 2 為 g 個環面融合（接縫處挖掉在別的環裡面的面片，K 用 DG.genus_K）。"""
        from combkit import dg_core as DG
        if g == 0:
            return cls.sphere(view, R + r, vmax=vmax, **kw)
        cs = DG.genus_tori(g, R, r)
        patches = []
        for x0 in cs:
            P = (lambda x0: lambda u_, v_: DG.torus_point(u_, v_, R, r) + np.array([x0, 0, 0]))(x0)
            Kf = (lambda x0: lambda u_, v_: DG.genus_K(*(DG.torus_point(u_, v_, R, r) + np.array([x0, 0, 0])), g, R, r))(x0)
            patches.append((P, Kf, (-PI, PI), (0, TAU), nu, nv))
        o3 = np.asarray(kw.get("origin3", (0, 0, 0)), float)
        sc = float(kw.get("scale", 1.0))

        def keep(p, k):
            q = (p - o3) / sc
            for j, x0 in enumerate(cs):
                if j != k and np.hypot(np.hypot(q[0] - x0, q[1]) - R, q[2]) < r:
                    return False
            return True
        return cls(view, patches=patches, vmax=vmax, keep=keep, **kw)

    @classmethod
    def graph(cls, view, f, xr=(-1, 1), yr=(-1, 1), val=None, nu=24, nv=24, vmax=1.0, **kw):
        return cls(view, lambda a, b: np.array([a, b, f(a, b)]), val or f, xr, yr, nu, nv, vmax, **kw)


class HeightField(VGroup):
    """複直線的長度高度場：HeightField(view, h, R=1.6, n_r=14, n_t=40, zscale=0.35, val=None, vmax=None, vmin=None, rings=(0.5, 1.0, 1.5),
    scale=1.0, origin3=(0,0,0), cmap=None, axes=True)。極座標網格 z ∈ ℂ（|z| ≤ R），高度 zscale·h(z)；面片色＝val(z)（預設 h），
    預設色帶 松→紫→桃→金（低→高）；等高環畫在 |z| = rings 上。.surface（HeatSurface）、.rings、.axes；.point(z)（曲面上）、.base(z)（底平面）、
    .set_view(view)。"""

    def __init__(self, view, h, R=1.6, n_r=14, n_t=40, zscale=0.35, val=None, vmax=None, vmin=None, rings=(0.5, 1.0, 1.5), scale=1.0,
                 origin3=(0, 0, 0), cmap=None, axes=True, opacity=0.93):
        super().__init__()
        self.h, self.zs, self.R, self.view, self.s, self.o3 = h, zscale, R, view, float(scale), np.asarray(origin3, float)
        val = val or h
        samp = [float(np.real(val(complex(rr * np.cos(t), rr * np.sin(t))))) for rr in np.linspace(0, R, 9) for t in np.linspace(0, TAU, 9)]
        lo = float(vmin) if vmin is not None else min(samp)
        hi = float(vmax) if vmax is not None else max(samp)
        cm = cmap or (lambda q: _ramp((ART["pine"], ART["iris"], ART["peach"], ART["gold"]), (q - lo) / max(1e-9, hi - lo)))
        P = lambda rr, t: np.array([rr * np.cos(t), rr * np.sin(t), zscale * float(np.real(h(complex(rr * np.cos(t), rr * np.sin(t)))))])  # noqa: E731
        Kv = lambda rr, t: float(np.real(val(complex(rr * np.cos(t), rr * np.sin(t)))))  # noqa: E731
        self.surface = HeatSurface(view, P, Kv, (0, R), (0, TAU), n_r, n_t, 1.0, scale, origin3, opacity, cmap=cm)
        self.rings = VGroup()
        for rr in rings or ():
            pts = [self.point(complex(rr * np.cos(t), rr * np.sin(t))) for t in np.linspace(0, TAU, 73)]
            self.rings.add(VMobject().set_points_smoothly(pts).set_stroke(ART["ink"], 1.6, opacity=0.7))
        self.axes = VGroup()
        if axes:
            for d, lab in ((np.array([1.0, 0, 0]), r"\mathrm{Re}"), (np.array([0, 1.0, 0]), r"\mathrm{Im}")):
                a, b = self._pr(-1.15 * R * d), self._pr(1.25 * R * d)
                self.axes.add(Arrow(a, b, buff=0, stroke_width=2, max_tip_length_to_length_ratio=0.05).set_color(ART["muted"]))
                self.axes.add(Tex(lab, font_size=22).set_color(ART["muted"]).next_to(b, RIGHT if d[0] else UP, buff=0.06))
        self.add(self.axes, self.surface, self.rings)

    def _pr(self, p3):
        return self.view.project(self.o3 + self.s * np.asarray(p3, float))

    def point(self, zc):
        zc = complex(zc)
        return self._pr((zc.real, zc.imag, self.zs * float(np.real(self.h(zc)))))

    def base(self, zc):
        zc = complex(zc)
        return self._pr((zc.real, zc.imag, 0.0))

    def set_view(self, view):
        self.view = view
        self.surface.set_view(view)
        return self


class Counter(VGroup):
    """計數器（Gauss–Bonnet）：Counter(center, label=r"\\frac{1}{2\\pi}\\int K\\,dA", places=4, color=ART["gold"], width=2.6, font_size=54, value=0)。
    毛玻璃面板＋上方 Tex 標籤＋大數字（置中）＋下方進度條。.number、.label、.box、.track、.bar；.set_value(x)；
    .roll(values)→動畫（照陣列逐格滾動，進度條同步）；.roll_to(x)→動畫；.settle(tex=r"\\chi=2")→動畫（數字變金、光暈、標籤換成 χ 膠囊；外框不變大）。"""

    def __init__(self, center=ORIGIN, label=r"\frac{1}{2\pi}\int K\,dA", places=4, color=ART["gold"], width=2.6, font_size=54, label_size=30,
                 value=0.0):
        super().__init__()
        self.c, self.places, self.color = np.asarray(center, float), places, color
        self.label = Tex(label, font_size=label_size).set_color(ART["muted"])
        self.number = DecimalNumber(_z(value), num_decimal_places=places, font_size=font_size, edge_to_fix=ORIGIN).set_color(ART["ink"])
        stack = VGroup(self.label, self.number).arrange(DOWN, buff=0.18).move_to(self.c)
        w = max(width, stack.get_width() + 0.5)
        self.box = RoundedRectangle(width=w, height=stack.get_height() + 0.55, corner_radius=0.2).move_to(self.c + 0.1 * DOWN)
        self.box.set_fill(color, opacity=0.06).set_stroke(color, 1.4, opacity=0.5)
        yb = self.box.get_bottom()[1] + 0.15
        x0, x1 = self.c[0] - w / 2 + 0.25, self.c[0] + w / 2 - 0.25
        self.track = Line([x0, yb, 0], [x1, yb, 0]).set_stroke(ART["muted"], 3, opacity=0.35)
        self.bar = Line([x0, yb, 0], [x0 + 1e-3, yb, 0]).set_stroke([ART["teal"], color], 4)
        self._x0, self._x1, self._yb = x0, x1, yb
        self.num_center = self.number.get_center().copy()
        self.value = float(value)
        self.add(self.box, self.track, self.bar, self.label, self.number)

    def set_value(self, x):
        self.value = float(x)
        self.number.set_value(_z(round(float(x), self.places)))
        self.number.move_to(self.num_center)
        return self

    def _progress(self, a):
        self.bar.put_start_and_end_on(np.array([self._x0, self._yb, 0.0]), np.array([self._x0 + max(1e-3, a * (self._x1 - self._x0)), self._yb, 0.0]))

    def roll(self, values, **kw):
        vals = np.asarray(values, float)

        def upd(m, a):
            s = a * (len(vals) - 1)
            k = min(int(s), len(vals) - 2) if len(vals) > 1 else 0
            v = vals[k] + (vals[min(k + 1, len(vals) - 1)] - vals[k]) * (s - k) if len(vals) > 1 else vals[0]
            m.set_value(v)
            m._progress(a)
        return UpdateFromAlphaFunc(self, upd, **kw)

    def roll_to(self, x, **kw):
        return self.roll(np.linspace(self.value, float(x), 40), **kw)

    def settle(self, tex=None, color=None):
        col = color or self.color
        halo = glow(self.box.copy().set_fill(opacity=0).set_stroke(col, 2.5), col, layers=5, spread=9, peak=0.4)[0]
        anims = [self.number.animate.set_color(col), FadeIn(halo)]
        self.add(halo)
        if tex:
            t = Tex(tex, font_size=30).set_color(col)
            cap = RoundedRectangle(width=t.get_width() + 0.4, height=t.get_height() + 0.16, corner_radius=0.14)
            cap.set_fill(col, 0.14).set_stroke(col, 1.2, opacity=0.7)
            chipg = VGroup(cap, t.move_to(cap)).move_to(self.label)
            self.add(chipg)
            self.chi = chipg
            anims += [FadeOut(self.label, shift=0.2 * UP), FadeIn(chipg, shift=0.2 * UP)]
        return AnimationGroup(*anims)


class CharGrid(VGroup):
    """示性數格子（母題 E）：CharGrid(rows, cols, values, center, cell_w=1.0, cell_h=0.56, gap=0.07, row_w=1.6, font_size=28, head_size=26)。
    rows：流形 Tex 清單（左欄）、cols：示性數 Tex 清單（頂列）、values[i][j]：數字／Tex 字串／None（空格）。格子起初暗、數字未加入；
    .light(i, j, color=None)→動畫（格子點亮、數字由小長大、光暈；正金、負青、0 灰）；.light_row(i)、.light_col(j)；.cell(i,j)、.num(i,j)、.pos(i,j)。"""

    def __init__(self, rows, cols, values, center=ORIGIN, cell_w=1.0, cell_h=0.56, gap=0.07, row_w=1.6, font_size=28, head_size=26):
        super().__init__()
        self.c = np.asarray(center, float)
        self.nr, self.nc, self.cw, self.ch, self.gap, self.row_w = len(rows), len(cols), cell_w, cell_h, gap, row_w
        self.values = values
        self.cells, self.nums, self.heads = VGroup(), VGroup(), VGroup()
        self._cell, self._num = {}, {}
        for i in range(self.nr):
            for j in range(self.nc):
                r = RoundedRectangle(width=cell_w, height=cell_h, corner_radius=0.1).move_to(self.pos(i, j))
                r.set_fill(SLATE, 0.35).set_stroke(ART["muted"], 1, opacity=0.3)
                self._cell[i, j] = r
                self.cells.add(r)
                v = values[i][j]
                if v is None:
                    continue
                t = Tex(str(v) if not isinstance(v, str) else v, font_size=font_size)
                t.set_color(self._col(v)).move_to(self.pos(i, j))
                if t.get_width() > 0.9 * cell_w:
                    t.set_width(0.9 * cell_w)
                self._num[i, j] = t
        for j, s in enumerate(cols):
            self.heads.add(Tex(s, font_size=head_size).set_color(ART["foam"]).move_to(self.pos(-1, j)))
        for i, s in enumerate(rows):
            t = Tex(s, font_size=head_size).set_color(ART["ink"])
            t.move_to(self.pos(i, 0) + np.array([-(cell_w / 2 + gap + row_w / 2), 0, 0]))
            if t.get_width() > row_w:
                t.set_width(row_w)
            self.heads.add(t)
        self.add(self.cells, self.heads, self.nums)

    @staticmethod
    def _col(v):
        if isinstance(v, str):
            return ART["ink"]
        return POS if v > 0 else (ART["teal"] if v < 0 else ART["muted"])

    def pos(self, i, j):
        x = self.c[0] + self.row_w / 2 + (j - (self.nc - 1) / 2) * (self.cw + self.gap)
        y = self.c[1] + ((self.nr - 2) / 2 - i) * (self.ch + self.gap)          # 第 −1 列是表頭；表頭＋各列整體置中
        return np.array([x, y, 0])

    def cell(self, i, j):
        return self._cell[i, j]

    def num(self, i, j):
        return self._num.get((i, j))

    def light(self, i, j, color=None):
        v = self.values[i][j]
        col = color or (self._col(v) if v is not None else ART["muted"])
        anims = [self._cell[i, j].animate.set_fill(col, 0.22).set_stroke(col, 1.6, opacity=0.9)]
        if (i, j) in self._num:
            t = self._num[i, j]
            self.nums.add(t)
            anims.append(FadeIn(t, scale=1.8))
        return AnimationGroup(*anims)

    def light_row(self, i, lag=0.2):
        return LaggedStart(*[self.light(i, j) for j in range(self.nc)], lag_ratio=lag)

    def light_col(self, j, lag=0.2):
        return LaggedStart(*[self.light(i, j) for i in range(self.nr)], lag_ratio=lag)


class ChordDiagram(VGroup):
    """完美配對弦圖（Pfaffian）：ChordDiagram(n, center, radius=1.0, labels=True, font_size=24, color=ART["foam"])。圓上 n 點（1 在左上、順時針）。
    .point(k)（0 起算）、.dots、.nums；.chords(pairs, sign=None, width=4)→VGroup(弦組, 交叉亮點)（+ 金、− 紫；sign 省略時由交叉數定）；
    ChordDiagram.grid(n, center, cols=5, radius=0.36, dx=1.05, dy=1.05)→全部完美配對的小弦圖（每個有 .sign、.pairs，外框照號上色）。"""

    def __init__(self, n=4, center=ORIGIN, radius=1.0, labels=True, font_size=24, color=ART["foam"], dot_r=0.07):
        super().__init__()
        self.n, self.c, self.r = n, np.asarray(center, float), float(radius)
        rim = Circle(radius=radius).move_to(self.c).set_stroke(color, 1.8, opacity=0.7).set_fill(color, 0.04)
        self.rim = glow(rim, color, layers=3, spread=6, peak=0.18)
        self.dots = VGroup(*[Dot(self.point(k), radius=dot_r).set_fill(ART["ink"]).set_stroke(color, 1.5) for k in range(n)])
        self.nums = VGroup()
        if labels:
            for k in range(n):
                d = self.point(k) - self.c
                self.nums.add(Text(str(k + 1), font="Georgia", font_size=font_size).set_color(ART["muted"]).move_to(self.c + d * (1 + 0.28 / self.r)))
        self.add(self.rim, self.dots, self.nums)

    def point(self, k):
        a = PI / 2 + PI / self.n - TAU * k / self.n
        return self.c + self.r * np.array([np.cos(a), np.sin(a), 0])

    def chords(self, pairs, sign=None, width=4.0):
        from combkit import dg_core as DG
        sg = sign if sign is not None else (-1) ** DG.crossings(pairs)
        col = POS if sg > 0 else NEG
        ch = VGroup(*[glow(Line(self.point(a), self.point(b)).set_stroke(col, width), col, layers=3, spread=6, peak=0.3) for a, b in pairs])
        xs = VGroup()
        segs = [(self.point(a), self.point(b)) for a, b in pairs]
        for (p, q), (r_, s_) in __import__("itertools").combinations(segs, 2):
            d1, d2 = q - p, s_ - r_
            den = d1[0] * d2[1] - d1[1] * d2[0]
            if abs(den) < 1e-9:
                continue
            t = ((r_[0] - p[0]) * d2[1] - (r_[1] - p[1]) * d2[0]) / den
            w = ((r_[0] - p[0]) * d1[1] - (r_[1] - p[1]) * d1[0]) / den
            if 0 < t < 1 and 0 < w < 1:
                xs.add(glow(Dot(p + t * d1, radius=0.06).set_fill(WHITE), ART["rose"], layers=3, spread=6, peak=0.45))
        g = VGroup(ch, xs)
        g.sign, g.pairs = sg, pairs
        return g

    @classmethod
    def grid(cls, n, center=ORIGIN, cols=5, radius=0.36, dx=1.05, dy=1.05, width=2.6):
        from combkit import dg_core as DG
        ms = DG.perfect_matchings(n)
        rows = (len(ms) + cols - 1) // cols
        c = np.asarray(center, float)
        out = VGroup()
        for k, (m, s) in enumerate(ms):
            r, q = divmod(k, cols)
            p = c + np.array([(q - (cols - 1) / 2) * dx, ((rows - 1) / 2 - r) * dy, 0])
            d = cls(n, p, radius, labels=False, dot_r=0.035)
            chs = d.chords(m, s, width)
            col = POS if s > 0 else NEG
            fr = RoundedRectangle(width=2 * radius + 0.26, height=2 * radius + 0.26, corner_radius=0.12).move_to(p)
            fr.set_fill(col, 0.06).set_stroke(col, 1.2, opacity=0.6)
            item = VGroup(fr, d, chs)
            item.sign, item.pairs = s, m
            out.add(item)
        return out


class EvenTower(VGroup):
    """偶數次形式塔（23.2，第 4 章分次塔只留偶數層）：EvenTower(n=4, center, cell=0.4, gap=0.08, layer_gap=0.42, show_odd=True, font_size=20)。
    第 k 層 C(n,k) 格（遞增多重指標、字典序），偶數層實心（青→金），奇數層虛線空框；格中小字 12、13…（指標 +1）；左側 Λ^k、右側維數。
    .layer(k)、.cell(k, I)（I 是 0 起算遞增 tuple）、.tag(k)、.dim(k)；.multiply(I, J)→動畫（兩個 Λ² 格的複本飛上 Λ⁴ 合成一格；I∩J ≠ ∅ 時碎成灰＝0）。"""

    def __init__(self, n=4, center=ORIGIN, cell=0.4, gap=0.08, layer_gap=0.42, show_odd=True, font_size=20, colors=(ART["teal"], ART["gold"])):
        super().__init__()
        import itertools as it
        self.n, self.c = n, np.asarray(center, float)
        pitch = cell + gap
        self.idx = {k: list(it.combinations(range(n), k)) for k in range(n + 1)}
        total = (n + 1) * cell + n * layer_gap
        self.layers, self.tags, self.dims = VGroup(), VGroup(), VGroup()
        self._cells = {}
        wmax = max(len(v) for v in self.idx.values()) * pitch
        for k in range(n + 1):
            y = self.c[1] - total / 2 + cell / 2 + k * (cell + layer_gap)
            col = interpolate_color(colors[0], colors[1], k / n)
            lay = VGroup()
            m = len(self.idx[k])
            for q, I in enumerate(self.idx[k]):
                p = np.array([self.c[0] + (q - (m - 1) / 2) * pitch, y, 0])
                sq = RoundedRectangle(width=cell, height=cell, corner_radius=0.2 * cell).move_to(p)
                if k % 2 == 0:
                    sq.set_fill([col, interpolate_color(col, ART["bg"], 0.4)], opacity=0.9).set_stroke(WHITE, 1, opacity=0.25)
                    lab = Text("".join(str(i + 1) for i in I) or "1", font="Georgia", font_size=font_size).set_color(ART["bg"]).move_to(p)
                    g = VGroup(sq, lab)
                else:
                    g = VGroup(DashedVMobject(sq.set_stroke(ART["muted"], 1.2, opacity=0.5), num_dashes=10))
                    if not show_odd:
                        g.set_opacity(0)
                self._cells[k, I] = g
                lay.add(g)
            self.layers.add(lay)
            tcol = col if k % 2 == 0 else ART["muted"]
            self.tags.add(Tex(rf"\Lambda^{{{k}}}", font_size=26).set_color(tcol).move_to([self.c[0] - wmax / 2 - 0.45, y, 0]))
            self.dims.add(Text(str(m), font="Georgia", font_size=22).set_color(ART["muted"]).move_to([self.c[0] + wmax / 2 + 0.35, y, 0]))
            if k % 2 and not show_odd:
                self.tags[-1].set_opacity(0)
                self.dims[-1].set_opacity(0)
        self.add(self.layers, self.tags, self.dims)

    def layer(self, k):
        return self.layers[k]

    def cell(self, k, I):
        return self._cells[k, tuple(I)]

    def tag(self, k):
        return self.tags[k]

    def dim(self, k):
        return self.dims[k]

    def multiply(self, I, J, color=ART["gold"]):
        a, b = self.cell(2, I).copy(), self.cell(2, J).copy()
        K = tuple(sorted(set(I) | set(J)))
        if len(K) < 4 or self.n != 4:
            tgt = (a.get_center() + b.get_center()) / 2 + 0.6 * UP
            return Succession(AnimationGroup(a.animate.move_to(tgt).scale(0.8), b.animate.move_to(tgt).scale(0.8)),
                              AnimationGroup(FadeOut(a, shift=0.6 * DOWN, scale=0.3), FadeOut(b, shift=0.6 * DOWN, scale=0.3)))
        from combkit import dg_core as DG
        sg = DG.perm_sign(list(I) + list(J))
        top = self.cell(4, (0, 1, 2, 3))
        sign = Tex("+" if sg > 0 else "-", font_size=34).set_color(POS if sg > 0 else NEG).next_to(top, RIGHT, buff=0.55)
        return Succession(AnimationGroup(a.animate.move_to(top).scale(0.6), b.animate.move_to(top).scale(0.6), run_time=1.0),
                          AnimationGroup(FadeOut(a), FadeOut(b), Flash(top.get_center(), color=color, flash_radius=0.4), FadeIn(sign, scale=1.6)))


def check():
    bg = backdrop()
    assert abs(bg.get_height() - FRAME_HEIGHT) < 1e-6 and bg.get_width() >= FRAME_WIDTH - 1e-6
    g = glow(Circle(radius=1).set_stroke(ART["teal"], 3))
    assert len(g) == 2 and len(g[0]) == 5 and g[0][0].get_stroke_width() > g[0][-1].get_stroke_width()
    p = panel(Square(1))
    assert abs(p.get_width() - 1.44) < 1e-6
    assert "clear_stage" in ArtScene.__dict__
    # 第 4 章元件
    tg = TensorGrid([[1, 2, 3], [2, 4, 6]], v=(1, 2), w=(1, 2, 3))
    assert len(tg.squares) == 6 and len(tg.vbar) == 2 and len(tg.wbar) == 3 and len(tg.threads) == 5
    assert tg.cell(0, 0).get_center()[0] < tg.cell(0, 2).get_center()[0] and tg.cell(0, 0).get_center()[1] > tg.cell(1, 0).get_center()[1]
    tg.set_values([[0, 0, 8], [-1, 0, -4]])
    assert abs(tg.num(0, 2).get_value() - 8) < 1e-9 and isinstance(tg.weave(), AnimationGroup)
    wp = WedgePara((2, 0), (0, 1))
    assert wp.det == 2 and wp.body.get_width() > 1.9
    wp.set_vectors((0, 1), (2, 0))
    assert wp.det == -2
    wp.set_vectors((1, 0), (1, 0))
    assert wp.det == 0
    vw = TD.View3D(theta=-30, phi=65)
    assert len(WedgePara3D(vw, (1, 0, 0), (0, 1, 0)).spin) == 2 and len(ParaBox3D(vw, (1, 0, 0), (0, 1, 0), (0, 0, 1)).edges) == 12
    tri = CommTriangle(r"V\times W", r"V\otimes W", "Z", r"\otimes", "f", r"\tilde f")
    assert tri.arrow("top").get_end()[0] < tri.node("b").get_left()[0] and isinstance(tri.ignite("right"), AnimationGroup)
    assert "right_solid" in tri.arrows
    sqa = CommSquareArt("A", "B", "C", "D", "f", "g", "h", "k", unique="left")
    assert sqa.node("bl").get_center()[1] < sqa.node("tl").get_center()[1] and "left" in sqa.solids
    tw = Tower(2, 4)
    assert len(tw.layer(4)) == 16 and tw.layer(4).get_center()[1] > tw.layer(0).get_center()[1] and tw.cell(2, (1, 0)) is tw.cell(2, 2)
    t3 = Tower(3, 3, max_cols=9)
    assert len(t3.layer(3)) == 27 and abs(t3.layer(3).get_width() - t3.layer(2).get_width()) < 1e-6 and len(Tower.increasing(3, 2)) == 3
    assert isinstance(ash([tw.cell(1, 0)]), LaggedStart)
    cl = CubeLattice(vw, (3, 3, 3))
    assert len(cl) == 27 and len(cl.cell(0, 0, 0)) == 3
    assert len(CubeLattice(vw, (2, 3, 2), style="ball")) == 12 and len(cl.box((0, 2), (0, 0), (0, 2)).edges) == 12
    cd = ClockDial(4, radius=1.0)
    assert np.allclose(cd.point(0), [0, 1, 0]) and np.allclose(cd.point(1), [1, 0, 0], atol=1e-9)
    cd.set_value(2)
    assert cd.hand.get_end()[1] < 0
    mw = MobiusWire(vw)
    assert len(mw.faces) == 120 and len(mw.fibers) == 24 and np.allclose(mw.point3(TAU, 1), mw.point3(0, -1), atol=1e-9)
    mw.set_twist(2.0)
    assert np.allclose(mw.point3(TAU, 1), mw.point3(0, 1), atol=1e-9)
    assert np.allclose(MobiusWire(vw, nt=8, n_fib=4, phase=PI / 2).dirn(0.0), [0, 0, 1], atol=1e-9)
    mt = MatTile([[0, 1], [0, 0]], label="E_{12}")
    assert len(mt.grid.squares) == 4 and mt.tag.get_center()[1] < mt.frame.get_center()[1]
    st = SignTable()
    assert st.value(1, 1) == 1 and st.value(0, 1) == -1 and st.value(2, 2) == -1 and len(st.cells) == 9
    cs = covector_stripes((2, -1), half=2.0, levels=range(-2, 3))
    assert len(cs[1]) == 5 and len(cs[0]) >= 2
    assert half_plane().H.scale == 1.0 and len(sphere_art(vw)) == 2 and len(loop_arrow(tri.node("a"), label="1")) == 2
    assert len(frame_around(Square(1))) == 2 and len(tile_card("1")) == 2 and len(garrow(ORIGIN, RIGHT)) == 2
    # 第 5 章元件
    assert kheat(1, 1) != kheat(-1, 1) and kheat(0, 1) == kheat(0.0, 5)
    cm = CurvMatrix([[1, 0], [1, 0]], glyph="para", label=r"\Omega")
    assert len(cm.squares) == 4 and cm.cell(0, 0).get_center()[1] > cm.cell(1, 0).get_center()[1] and len(cm.brackets) == 2
    cm.set_values([[-1, -2], [1, 2]])
    assert np.allclose(cm.values, [[-1, -2], [1, 2]]) and isinstance(cm.morph_to([[1, 0], [1, 0]]), UpdateFromAlphaFunc)
    ck = CurvMatrix([[0, 1, 2], [-1, 0, 3], [-2, -3, 0]], skew=True)
    assert ck.cell(0, 0).get_fill_color() == ck.cell(1, 1).get_fill_color() and ck.cell(0, 1).get_fill_color() != ck.cell(1, 0).get_fill_color()
    assert len(cm.plate(0, 1, "dy")) == 2 and len(CurvMatrix([[1, 2], [3, 4]], texts=[["a", "b"], ["c", "d"]]).texs) == 4
    cb = CoeffBars([5, -2], [r"f_1", r"f_2"])
    assert cb.bar(0).get_bottom()[1] > cb.bar(1).get_top()[1] - 1e-6 and cb.num(1).get_center()[1] < cb.baseline.get_center()[1]
    assert isinstance(cb.add_bar(r"\mathrm{Pf}", 3), AnimationGroup) and len(cb.bars) == 3 and isinstance(cb.lock(), LaggedStart)
    cb.set_values([1, 1, 1])
    assert abs(cb.num(0).get_value() - 1) < 1e-9
    bt = BianchiTriangle([(1, -1), (0, 1), (-1, 0)], nabla=True)
    assert np.allclose(bt.chain_pts[3], bt.chain_pts[0]) and len(bt.nablas) == 3 and isinstance(bt.close_up(), Succession)
    oc = BianchiOctahedron(vw, values={"T": -2, "Bot": -2})
    assert len(oc.edges) == 12 and oc.point("T")[1] > oc.point("Bot")[1] and isinstance(oc.light_face("22.5"), AnimationGroup)
    hc = HomotopyCylinder(base=lambda r_, t_: 0.0, top=lambda r_, t_: r_)
    assert len(hc.base) == 5 * 28 + 1 and len(hc.slices(3, lambda r_, t_: 0.5)) == 3 and hc.y(1) > hc.y(0)
    for lg in (0, 1, 2):
        assert len(PantsCobordism(legs=lg).rings) == lg + 1
    pt = PullbackTower()
    assert pt.p(2, 0, 0)[1] > pt.p(0, 0, 0)[1] and len(pt.drop(Dot(pt.p(1, 0, 0)), 1, 0)) == 2
    hs = HeatSurface.sphere(vw, 1.0, nu=8, nv=10)
    assert len(hs.facets) == 80
    hs.set_view(TD.View3D(theta=20, phi=60))
    tor = HeatSurface.torus(vw, 2, 1, nu=8, nv=12)
    assert len(tor.facets) == 96
    g2 = HeatSurface.genus(vw, 2, nu=10, nv=20)
    assert 0 < len(g2.facets) < 400
    hf = HeightField(vw, lambda q: 1 + abs(q) ** 2, R=1.2, n_r=4, n_t=8)
    assert hf.point(1.0)[1] != hf.base(1.0)[1] and len(hf.rings) == 3
    co = Counter()
    co.set_value(1.23456)
    assert abs(co.number.get_value() - 1.2346) < 1e-9 and isinstance(co.roll([0, 1, 2]), UpdateFromAlphaFunc)
    cg = CharGrid([r"\mathbb{CP}^2", "K3"], ["c_1^2", "c_2"], [[9, 3], [0, 24]])
    assert len(cg.cells) == 4 and cg.num(1, 1) is not None and isinstance(cg.light(0, 0), AnimationGroup)
    chd = ChordDiagram(4)
    assert len(chd.chords([(0, 2), (1, 3)])[1]) == 1 and chd.chords([(0, 2), (1, 3)]).sign == -1
    assert len(ChordDiagram.grid(6)) == 15
    et = EvenTower(4)
    assert len(et.layer(2)) == 6 and len(et.layer(4)) == 1 and isinstance(et.multiply((0, 1), (2, 3)), Succession)
    print("artkit：元件驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
