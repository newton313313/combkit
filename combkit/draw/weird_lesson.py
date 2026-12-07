"""
weird_lesson.py —— 怪核（weirdcore）風格的教學影片基底（ManimGL）

想法：背景和裝飾照怪核的畫法（低解析度、粗糙去背、小畫家的字、可以糊），**要讀的東西**（公式、字幕、圖表）放在
白紙或 Windows 95 視窗上，黑字、不糊、不加雜訊。兩種解析度並排本身就是怪核的味道，公式也看得清楚。

    class MyScene(WeirdLesson):
        def construct(self):
            self.backdrop("meadow", [("eye", 3), "house"], seed=3)        # 換背景（硬切＋幾格雜訊）
            self.title("滅絕機率")                                          # 左上角的小畫家標題
            self.deco("你記得這裡嗎？", 0.72, 0.18)                         # 裝飾字（糊的）
            f = self.formula(r"f(s)=\\sum_{k\\ge0}p_k s^k")                 # 白紙上的公式（清楚）
            self.pop(f)
            self.say("把整個分布掛在一條繩子上")                             # 底部字幕（黑底白字）

顏色（小畫家調色盤的純色；白紙上都看得清楚）
    INK 黑、PAPER 白、PRED、PBLUE、PGREEN、PPINK、PORANGE、PYELLOW（只當底色）、SUB／CRI／SUP ＝ 次臨界／臨界／超臨界
調色盤（1.237.0）
    類別屬性 palette = "night"（或 "DONT_PANIC"、dict(sky=…)、一串色碼；寫法見 weird_fx.as_pal）：怪核那一層——背景、標題、裝飾字、眼睛、
    電視頭小孩、閃字——全部換成那組顏色。白紙、黑字、Windows 95 視窗、字幕**不換**（公式要看得清楚）。
    場景中途換：self.set_palette("sepia")（之後做的圖才用新的）。自己畫的向量圖想跟著換：color=self.c(PRED)。
座標
    px(x, y)：畫面比例座標（左上 (0,0)、右下 (1,1)）→ 場景座標。畫面 1280×720，U = 一個像素的場景長度。
WeirdLesson 的方法
    backdrop(scene, props, seed, text, dark, stairs, marks, cut)   怪核背景（weird_fx.compose；圖存在 cache_dir，同樣的參數不重算）
    title(text)、deco(text, x, y, size, color, blur, ghost, deg, box, opacity)
    eye(x, y, h, iris, seed)                                       會眨眼的眼睛（Group）
    eyes(n, seed, box, h, avoid)                                   隨機擺幾隻會眨眼的眼睛：數量、大小、位置都由 seed 決定（1.238.0）
    tex(s, size, color, t2c)、text(s, size, color)、line(*parts, size, color)   黑色的 Tex／中文／中文與公式混排
    paper(mob, pad, fill, stroke)、formula(s, size, ...)           白紙（VGroup(影子, 紙, 內容)，.body 是內容）
    win95(mob 或 size=(w,h), title)                               Windows 95 視窗（.inner 是可以放東西的白色區域、.body 是內容）
    axes(x_range, y_range, width, height)、ticks(ax, xs, ys, size) 黑色座標軸與刻度數字
    say(*parts, wait=None)、clear_say()                            字幕；wait=None 時照字數自動停
    pop(*mobs)、cutaway(*mobs)、clear_stage(keep)                  出現（快）、硬切拿掉、清空舞台（背景與標題留著）
    glitch(frames)、flash_text(text, frames)                       幾格雜訊、幾格黑底紅字
    gif(path, height, title)、play_gif(player, speed, hold, loops) 把現成的 GIF 放進視窗裡播
    person(h, seed)                                                電視頭小孩（ImageMobject），當家族樹上的人
模組函式
    family_tree(par, width, height, r, radial)                     家族樹：.nodes[g]（VGroup）、.edges[g]（VGroup，g ≥ 1）、.pos[g]

注意：ManimGL 的 add_updater 看函式的參數個數決定要不要傳 dt，所以多帶資料時用閉包，不要用預設參數。
"""
import hashlib
from pathlib import Path

import numpy as np
from manimlib import *
from PIL import Image, ImageFilter

from . import weird_fx as Wf

INK, PAPER = "#000000", "#FFFFFF"
PRED, PBLUE, PGREEN, PPINK, PORANGE, PYELLOW = "#FF0000", "#0000FF", "#008000", "#FF00FF", "#FF8000", "#FFFF00"
SUB, CRI, SUP = PGREEN, PORANGE, PPINK
WIN_GREY, WIN_BLUE, WIN_DARK = "#C0C0C0", "#000080", "#808080"
PX_W, PX_H = 1280, 720
U = FRAME_HEIGHT / PX_H
LESSON_FONT = "PMingLiU"                       # 新細明體：系統預設字型，怪核的字就是它


def px(x, y):
    return np.array([(x - 0.5) * FRAME_WIDTH, (0.5 - y) * FRAME_HEIGHT, 0.0])


def family_tree(par, width=6.0, height=3.5, r=0.13, radial=False, fill=PAPER, stroke=INK, stroke_width=3):
    """
    par[g][i] ＝ 第 g 代第 i 個人的父親在第 g−1 代的編號（par[0] = [-1]）。照「子孫多的佔比較寬」排版。
    radial=True 時畫成同心圓（始祖在中心），width 當直徑。回傳 VGroup，另有 .nodes、.edges、.pos（每代一項）。
    """
    G = len(par) - 1
    w = [np.ones(len(p)) for p in par]
    for g in range(G - 1, -1, -1):
        acc = np.zeros(len(par[g]))
        np.add.at(acc, par[g + 1], w[g + 1])
        w[g] = np.maximum(acc, 1.0)
    lo = [np.zeros(len(p)) for p in par]
    hi = [np.ones(len(p)) for p in par]
    for g in range(G):
        for i in range(len(par[g])):
            kids = np.where(par[g + 1] == i)[0]
            if len(kids):
                frac = np.cumsum(np.r_[0, w[g + 1][kids]]) / w[g + 1][kids].sum()
                lo[g + 1][kids] = lo[g][i] + (hi[g][i] - lo[g][i]) * frac[:-1]
                hi[g + 1][kids] = lo[g][i] + (hi[g][i] - lo[g][i]) * frac[1:]
    pos = []
    for g in range(G + 1):
        mid = (lo[g] + hi[g]) / 2
        if radial:
            th, rad = 2 * np.pi * mid + np.pi / 2, (width / 2) * g / max(G, 1)
            pos.append(np.c_[rad * np.cos(th), rad * np.sin(th), np.zeros(len(mid))])
        else:
            pos.append(np.c_[(mid - 0.5) * width, np.full(len(mid), height / 2 - height * g / max(G, 1)), np.zeros(len(mid))])
    out = VGroup()
    out.nodes, out.edges, out.pos = [], [None], pos
    for g in range(1, G + 1):
        e = VGroup(*[Line(pos[g - 1][par[g][i]], pos[g][i], stroke_color=stroke, stroke_width=stroke_width * 0.7) for i in range(len(par[g]))])
        out.edges.append(e)
        out.add(e)
    for g in range(G + 1):
        rr = r if np.isscalar(r) else r[min(g, len(r) - 1)]
        n = VGroup(*[Circle(radius=rr, stroke_color=stroke, stroke_width=stroke_width, fill_color=fill, fill_opacity=1).move_to(p) for p in pos[g]])
        out.nodes.append(n)
        out.add(n)
    return out


class GifPlayer(Group):
    """視窗裡的 GIF：.frames（ImageMobject）、.durations（秒）、.window。用 WeirdLesson.play_gif 播。"""

    def show(self, i):
        i = int(np.clip(i, 0, len(self.frames) - 1))
        for j, f in enumerate(self.frames):
            f.set_opacity(1.0 if j == i else 0.0)
        self.index = i
        return self


class WeirdLesson(Scene):
    cache_dir = None                 # 背景與字的圖存在這裡；None ＝ 執行時所在資料夾的 weird_cache\
    caption_size = 34
    caption_y = -3.42
    grain_amount = 0.10
    palette = None                   # 怪核那一層的調色盤（寫法見 weird_fx.as_pal）；None ＝ 原色

    # ------------------------------------------------------------------ 基本
    def setup(self):
        super().setup()
        self._bg, self._grains, self._title, self._cap, self._noise = None, [], None, None, None
        self._n = 0
        self._pal = Wf.as_pal(self.palette)

    def _cache(self):
        d = Path(self.cache_dir) if self.cache_dir else Path.cwd() / "weird_cache"
        d.mkdir(parents=True, exist_ok=True)
        return d

    def _key(self, *args):
        return hashlib.md5(repr(args).encode("utf-8")).hexdigest()[:16]

    def img(self, make, *key, height=None):
        """make() → PIL 圖；照 key 存檔（已有就不重做）。回傳 ImageMobject，預設一個像素 ＝ U。"""
        pal = getattr(self, "_pal", None) or None
        if pal:
            key = key + (("pal", pal.name),)                                                       # 原色時檔名和以前一樣
        p = self._cache() / f"{self._key(*key)}.png"
        if not p.exists():
            tmp = p.with_name(f"{p.stem}_{id(self)}.tmp.png")
            with Wf.use_palette(pal or "original"):
                make().save(tmp)
            try:
                tmp.replace(p)
            except OSError:
                pass
        with Image.open(p) as im:
            h = im.height
        return ImageMobject(str(p)).set_height(height if height is not None else h * U)

    def set_palette(self, pal):
        """換調色盤（寫法見 weird_fx.as_pal；None 或 "original" ＝ 原色）。之後做的背景、裝飾字、眼睛才用新的，已經在畫面上的不變。"""
        self._pal = Wf.as_pal(pal)
        return self._pal

    def c(self, color, role=None):
        """原配色的色碼 → 目前調色盤裡的色碼（給自己畫的向量圖用；沒有調色盤時原樣回傳）。"""
        pal = getattr(self, "_pal", None)
        return pal.col(color, role) if pal else color

    # ------------------------------------------------------------------ 背景
    def backdrop(self, scene="meadow", props=(), seed=0, text=None, dark=0.0, stairs=False, marks=0, cut=True, bg_res=0.3, rough=0.6):
        def make():
            k = Wf.compose(scene, list(props), text=text, size=(PX_W, PX_H), seed=seed, bg_res=bg_res, rough=rough, stairs=stairs, marks=marks, grain=0)
            im = k.flatten().convert("RGB")
            return Image.blend(im, Image.new("RGB", im.size, "#000000"), dark) if dark else im

        bg = self.img(make, "bg", scene, tuple(map(str, props)), seed, str(text), dark, stairs, marks, bg_res, rough, height=FRAME_HEIGHT)
        if cut and self._bg is not None:
            self.glitch(3)
        if self._bg is not None:
            self.remove(self._bg)
        self._bg = bg
        self.add(bg)
        self.bring_to_back(bg)
        if not self._grains and self.grain_amount:
            self._grains = [self.img(lambda s=s: Wf.grain_layer((PX_W, PX_H), self.grain_amount, s, cell=2), "grain", self.grain_amount, s, height=FRAME_HEIGHT) for s in range(3)]
            st, gs = {"t": 0.0}, self._grains

            def tick(m, dt):
                st["t"] += dt
                i = int(st["t"] * 10) % len(gs)
                for j, g in enumerate(gs):
                    g.set_opacity(1.0 if j == i else 0.0)

            gs[0].add_updater(tick)
        for g in self._grains:
            self.remove(g)
        self.add(*self._grains)
        for g in reversed(self._grains):
            self.bring_to_back(g)
        self.bring_to_back(bg)
        return bg

    def title(self, text, color=INK, box=PYELLOW, size=40, deg=-2.0):
        m = self.img(lambda: Wf.paint_text(text, size, "mingliu.ttc", color, box), "title", text, color, box, size)
        m.rotate(deg * DEGREES).to_corner(UL, buff=0.22)
        if self._title is not None:
            self.remove(self._title)
        self._title = m
        self.add(m)
        return m

    def deco(self, text, x, y, size=44, color=PRED, blur=1.6, ghost=False, deg=0.0, box=None, opacity=0.9, sx=1.0, sy=1.0, add=True):
        """裝飾字：小畫家的字或重影字，預設糊一點。x、y 是畫面比例座標。"""
        def make():
            im = Wf.ghost_text(text, size, "hei", color) if ghost else Wf.paint_text(text, size, None, color, box, sx, sy, seed=len(text))
            pad = int(4 * blur) + 2
            big = Image.new("RGBA", (im.width + 2 * pad, im.height + 2 * pad), (0, 0, 0, 0))
            big.paste(im, (pad, pad))
            return big.filter(ImageFilter.GaussianBlur(blur)) if blur else big

        m = self.img(make, "deco", text, size, color, blur, ghost, box, sx, sy)
        m.rotate(deg * DEGREES).move_to(px(x, y)).set_opacity(opacity)
        if add:
            self.add(m)
        return m

    def eye(self, x, y, h=0.9, iris=None, seed=0, look=(0.0, 0.0), add=True):
        """會眨眼的眼睛。h 是場景單位的高度。"""
        rng = np.random.default_rng(seed)
        iris = iris or Wf.IRISES[int(rng.integers(len(Wf.IRISES)))]
        d = int(h / U / 0.62) + 8
        lids = (1.0, 0.5, 0.12)
        fr = [self.img(lambda l=l: Wf.eye(d, iris, look, l, seed), "eye", d, iris, look, l, seed) for l in lids]
        g = Group(*fr).move_to(px(x, y))
        st = {"t": float(rng.uniform(0, 3)), "T": float(rng.uniform(2.5, 5.0))}

        def tick(m, dt):
            st["t"] += dt
            ph = st["t"] % st["T"]
            i = 0 if ph > 0.24 else (1 if (ph < 0.06 or ph > 0.18) else 2)
            for j, f in enumerate(fr):
                f.set_opacity(1.0 if j == i else 0.0)

        g.add_updater(tick)
        for j, f in enumerate(fr):
            f.set_opacity(1.0 if j == 0 else 0.0)
        if add:
            self.add(g)
        return g

    def eyes(self, n=None, seed=0, box=(0.05, 0.08, 0.95, 0.55), h=(0.35, 1.1), avoid=(), add=True):
        """
        隨機擺幾隻會眨眼的眼睛：數量、大小、位置、虹膜、看的方向都由 seed 決定（同一個 seed 每次相同）。
          n      None：2–6 隻；(最少, 最多)；或一個數字
          box    (x0, y0, x1, y1)：擺在畫面的哪一塊（畫面比例座標）
          h      (最小, 最大)：眼睛高度的範圍（場景單位；小的比較多）
          avoid  [(x, y, r), ...]：要避開的地方（x、y 是畫面比例座標，r 以畫面高為單位），例如公式的位置
        回傳 Group，裡面每一隻是 eye() 的 Group；.spots 是 [(x, y, 高度), ...]。
        """
        rng = np.random.default_rng((int(seed), 1238))
        n = int(rng.integers(2, 7)) if n is None else (int(rng.integers(n[0], n[1] + 1)) if isinstance(n, (tuple, list)) else int(n))
        k = 0.42 / 0.62 / FRAME_HEIGHT                                                              # 高度 → 佔的圓的半徑（畫面高的倍數）
        pts = Wf.scatter(rng, n, box, (h[0] * k, h[1] * k), PX_W / PX_H, avoid=avoid, power=1.5)
        out = Group()
        out.spots = [(round(x, 4), round(y, 4), round(r / k, 2)) for x, y, r in pts]
        for x, y, hh in out.spots:
            look = (round(float(rng.uniform(-1, 1)), 1), round(float(rng.uniform(-1, 1)), 1))
            out.add(self.eye(x, y, hh, seed=int(rng.integers(1 << 30)), look=look, add=False))
        if add:
            self.add(out)
        return out

    def person(self, h=0.9, seed=0):
        d = int(h / U)

        def make():
            im = Wf.tv_figure(d * 2, seed)
            im = im.resize((max(2, im.width // 2), max(2, im.height // 2)))
            return Wf.rough_cutout(im, seed, 2, "#FFFFFF", 0.4)

        return self.img(make, "person", d, seed, height=h)

    # ------------------------------------------------------------------ 看得清楚的東西
    def tex(self, s, size=44, color=INK, t2c=None):
        return Tex(s, font_size=size, fill_color=color, t2c=t2c or {})

    def text(self, s, size=30, color=INK, font=None, **kw):
        return Text(s, font=font or LESSON_FONT, font_size=size, fill_color=color, **kw)

    def line(self, *parts, size=30, color=INK, buff=0.12, t2c=None):
        """中文與公式排成一行：'$' 開頭的是 LaTeX。"""
        mobs = []
        for p in parts:
            if isinstance(p, Mobject):
                mobs.append(p)
            elif p.startswith("$"):
                mobs.append(self.tex(p.strip("$"), size * 1.5, color, t2c))
            else:
                mobs.append(self.text(p, size, color))
        return VGroup(*mobs).arrange(RIGHT, buff=buff)

    def paper(self, mob, pad=0.28, fill=PAPER, stroke=INK, stroke_width=3, shadow=0.09):
        """把 mob 放在一張白紙上（紙跟著 mob 的位置與大小）。回傳 VGroup(影子, 紙, mob)，.body ＝ mob。"""
        rect = Rectangle(width=mob.get_width() + 2 * pad, height=mob.get_height() + 2 * pad, stroke_color=stroke, stroke_width=stroke_width,
                         fill_color=fill, fill_opacity=1).move_to(mob)
        sh = Rectangle(width=rect.get_width(), height=rect.get_height(), stroke_width=0, fill_color=INK, fill_opacity=1).move_to(rect).shift(shadow * (RIGHT + DOWN))
        g = VGroup(sh, rect, mob)
        g.body, g.sheet = mob, rect
        return g

    def formula(self, s, size=46, color=INK, t2c=None, pad=0.28, fill=PAPER):
        g = self.paper(self.tex(s, size, color, t2c), pad=pad, fill=fill)
        g.tex = g.body
        return g

    def win95(self, mob=None, title="untitled", size=None, pad=0.18, bar=0.34):
        """Windows 95 視窗。給 mob 就包住它；給 size=(寬, 高) 就是空的視窗（.inner 是白色區域）。"""
        w, h = (mob.get_width() + 2 * pad, mob.get_height() + 2 * pad) if mob is not None else size
        inner = Rectangle(width=w, height=h, stroke_color=WIN_DARK, stroke_width=2, fill_color=PAPER, fill_opacity=1)
        if mob is not None:
            inner.move_to(mob)
        b = 0.07
        frame = Rectangle(width=w + 2 * b, height=h + bar + 3 * b, stroke_color=INK, stroke_width=2, fill_color=WIN_GREY, fill_opacity=1)
        frame.move_to(inner).shift((bar + b) / 2 * UP)
        tb = Rectangle(width=w, height=bar, stroke_width=0, fill_color=WIN_BLUE, fill_opacity=1).next_to(inner, UP, buff=b)
        tt = Text(title, font="Arial", font_size=18, fill_color=PAPER, weight=BOLD)
        if tt.get_width() > w - bar - 0.3:
            tt.set_width(w - bar - 0.3)
        tt.move_to(tb).align_to(tb, LEFT).shift(0.1 * RIGHT)
        btn = Square(side_length=bar * 0.72, stroke_color=INK, stroke_width=1.5, fill_color=WIN_GREY, fill_opacity=1).move_to(tb).align_to(tb, RIGHT).shift(0.05 * LEFT)
        xx = VGroup(Line(btn.get_corner(UL), btn.get_corner(DR)), Line(btn.get_corner(UR), btn.get_corner(DL))).scale(0.55).set_stroke(INK, 2)
        sh = Rectangle(width=frame.get_width(), height=frame.get_height(), stroke_width=0, fill_color=INK, fill_opacity=1).move_to(frame).shift(0.09 * (RIGHT + DOWN))
        g = VGroup(sh, frame, tb, tt, btn, xx, inner)
        if mob is not None:
            g.add(mob)
        g.inner, g.body = inner, mob
        return g

    def axes(self, x_range, y_range, width=5.0, height=4.0, stroke_width=2.5, tip=False):
        return Axes(x_range=x_range, y_range=y_range, width=width, height=height,
                    axis_config=dict(stroke_color=INK, stroke_width=stroke_width, include_tip=tip, tick_size=0.06))

    def ticks(self, ax, xs=(), ys=(), size=22, fmt="{:g}"):
        g = VGroup()
        for v in xs:
            g.add(self.tex(fmt.format(v) if not isinstance(v, str) else v, size).next_to(ax.c2p(float(v) if not isinstance(v, str) else 0, ax.y_range[0]), DOWN, buff=0.12))
        for v in ys:
            g.add(self.tex(fmt.format(v), size).next_to(ax.c2p(ax.x_range[0], v), LEFT, buff=0.12))
        return g

    # ------------------------------------------------------------------ 字幕
    def make_caption(self, *parts, color=PAPER):
        body = parts[0] if len(parts) == 1 and isinstance(parts[0], Mobject) else self.line(*parts, size=self.caption_size, color=color)
        if body.get_width() > FRAME_WIDTH - 1.0:
            body.set_width(FRAME_WIDTH - 1.0)
        body.move_to(self.caption_y * UP)
        box = Rectangle(width=body.get_width() + 0.5, height=max(body.get_height() + 0.28, 0.62), stroke_width=0, fill_color=INK, fill_opacity=0.88).move_to(body)
        return VGroup(box, body)

    def say(self, *parts, wait=None, color=PAPER):
        """底部字幕（黑底白字，硬切換）。wait=None：照字數自動停（0.9 + 0.16 秒 × 字數，最多 6 秒）；wait=0 不停。"""
        cap = self.make_caption(*parts, color=color)
        if self._cap is not None:
            self.remove(self._cap)
        self._cap = cap
        self.add(cap)
        if wait is None:
            n = sum(len(p.strip("$")) * (0.5 if p.startswith("$") else 1.0) for p in parts if isinstance(p, str))
            wait = min(6.0, 0.9 + 0.16 * n)
        if wait > 0:
            self.wait(wait)
        return cap

    def clear_say(self):
        if self._cap is not None:
            self.remove(self._cap)
            self._cap = None

    # ------------------------------------------------------------------ 出現與消失
    def pop(self, *mobs, run_time=0.3, lag=0.0):
        """快速出現（稍微縮一下）。lag > 0 時一個接一個。"""
        if lag:
            self.play(LaggedStart(*[FadeIn(m, scale=1.06) for m in mobs], lag_ratio=lag), run_time=run_time * (1 + lag * len(mobs)))
        else:
            self.play(*[FadeIn(m, scale=1.06) for m in mobs], run_time=run_time)
        if self._cap is not None:
            self.bring_to_front(self._cap)

    def cutaway(self, *mobs):
        self.remove(*mobs)

    def clear_stage(self, keep=(), glitch=0):
        """硬切：背景、雜訊、標題和 keep 以外的東西全部拿掉（字幕也拿掉）。"""
        stay = [self._bg, self._title, *self._grains, *keep]
        for m in list(self.mobjects):
            if m is not self.frame and all(m is not s for s in stay):
                self.remove(m)
        self._cap = None
        if glitch:
            self.glitch(glitch)

    def glitch(self, frames=4):
        if self._noise is None:
            def noise(s):
                rng = np.random.default_rng(100 + s)
                a = (rng.random((PX_H // 6, PX_W // 6)) * 255).astype(np.uint8)
                a[rng.integers(0, a.shape[0], 6)] = 255
                return Image.fromarray(a, "L").resize((PX_W, PX_H), Image.NEAREST).convert("RGB")

            self._noise = [self.img(lambda s=s: noise(s), "noise", s, height=FRAME_HEIGHT) for s in range(3)]
        for i in range(frames):
            n = self._noise[i % 3]
            self.add(n)
            self.wait(1 / 30)
            self.remove(n)

    def flash_text(self, text, frames=5, color=PRED, size=110):
        """幾格黑底大字（一閃而過的訊息）。"""
        black = Rectangle(width=FRAME_WIDTH + 1, height=FRAME_HEIGHT + 1, stroke_width=0, fill_color=INK, fill_opacity=1)
        t = self.img(lambda: Wf.ghost_text(text, size, "hei", color), "flash", text, size, color)
        if t.get_width() > FRAME_WIDTH - 1:
            t.set_width(FRAME_WIDTH - 1)
        self.add(black, t)
        self.wait(frames / 30)
        self.remove(black, t)

    # ------------------------------------------------------------------ GIF
    def gif(self, path, height=3.6, title=None, step=1):
        """把一支 GIF 放進 Windows 95 視窗。step > 1 時每 step 格取一格（省記憶體）。回傳 GifPlayer（還沒 add）。"""
        path = Path(path)
        with Image.open(path) as im:
            n, w, h = im.n_frames, im.width, im.height
            idx = list(range(0, n, step))
            if idx[-1] != n - 1:
                idx.append(n - 1)
            dur, frames = [], []
            for a, i in enumerate(idx):
                im.seek(i)
                d = im.info.get("duration", 100) / 1000.0
                dur.append(d * (idx[a + 1] - i if a + 1 < len(idx) else 1))
                frame = im.convert("RGB")
                frames.append(self.img(lambda f=frame: f, "gif", path.name, path.stat().st_size, i, height=height))
        win = self.win95(size=(height * w / h, height), title=title or path.name, pad=0.0)
        g = GifPlayer(win, *frames)
        g.window, g.frames, g.durations = win, frames, dur
        for f in frames:
            f.move_to(win.inner)
        g.show(0)
        return g

    def play_gif(self, player, speed=1.0, hold=1.0, loops=1, start=0, end=None, min_dt=1 / 30):
        """一格一格播（每格照 GIF 自己的時間 ÷ speed）。播完停在最後一格 hold 秒。"""
        end = len(player.frames) if end is None else end
        for _ in range(loops):
            for i in range(start, end):
                player.show(i)
                self.wait(max(min_dt, player.durations[i] / speed))
        if hold:
            self.wait(hold)


# ---------------------------------------------------------------- 自我測試
def check():
    assert np.allclose(px(0.5, 0.5), 0) and np.allclose(px(0, 0), [-FRAME_WIDTH / 2, FRAME_HEIGHT / 2, 0]) and abs(U * PX_H - FRAME_HEIGHT) < 1e-12
    par = [np.array([-1]), np.array([0, 0]), np.array([0, 1, 1]), np.array([1, 1, 2])]
    t = family_tree(par, width=6.0, height=3.0)
    assert [len(n) for n in t.nodes] == [1, 2, 3, 3] and [len(e) for e in t.edges[1:]] == [2, 3, 3]
    assert all(abs(t.pos[g][:, 1] - (1.5 - g)).max() < 1e-12 for g in range(4))            # 每一代一列，由上往下
    assert all((np.diff(t.pos[g][:, 0]) > 0).all() for g in range(1, 4))                   # 同一代由左到右、不交叉
    assert abs(t.pos[1][0, 0] + t.pos[1][1, 0]) < 1.6 and t.pos[1][0, 0] < 0 < t.pos[1][1, 0]
    r = family_tree(par, width=6.0, radial=True)
    assert all(abs(np.hypot(r.pos[g][:, 0], r.pos[g][:, 1]) - g).max() < 1e-12 for g in range(4))   # 同心圓：第 g 代在半徑 g
    assert {"backdrop", "title", "deco", "paper", "formula", "win95", "say", "gif", "play_gif", "glitch", "set_palette", "c", "eye", "eyes"} <= set(dir(WeirdLesson))
    assert WeirdLesson.palette is None and WeirdLesson.c(type("S", (), {"_pal": Wf.as_pal("night")})(), "#4CA82C") == Wf.WEIRD_PALS["night"]["grass"]
    assert WeirdLesson.c(type("S", (), {"_pal": None})(), PRED) == PRED
    assert not hasattr(WeirdLesson, "window") or "window" not in WeirdLesson.__dict__      # window 是 ManimGL 的屬性，不能蓋掉
    print("weird_lesson check: px、family_tree（分代、不交叉、同心圓）、WeirdLesson 的方法、調色盤、eyes  OK")
    return True


if __name__ == "__main__":
    check()
