"""
retro_slide.py —— 1980 年代教學錄影帶、字幕機（character generator）畫面的風格，在 ManimGL 裡重現，任何 art_kit.PAL 調色盤都能套。

風格分析（取樣自使用者 2026-11-23 給的 3 張截圖；色碼見 swatch_pal 的 RETRO_GRID、CONGRUENT_SLIDE、CIRCUMCIRCLE）：
  1. 底色不是純黑：墨綠黑、黑紅，帶一點色偏；最亮的字也不是純白，是米白／淡黃綠（錄影帶的黑位抬高、白位壓低）。
  2. 字幕機字體：等寬、筆畫粗細一致，字距非常寬（約半個字寬），行距約兩倍，靠左排；字的邊緣有一點光暈和模糊。
  3. 圖形極簡：細而等寬的線框、單一平塗的實心色（卡其三角形），沒有漸層和陰影；字可以直接疊在圖上。
  4. 片頭（第一張）：紅色透視地板格線消失在地平線，地平線上一個帶格線的紅日；斜體數字由遠到近排成一列，越遠越小越暗。
  5. 動態：字一個一個打出來（打字機＋游標），硬切換場景，不用花俏的轉場。
  6. 訊號瑕疵：解析度低造成的模糊、色度往旁邊滲（chroma bleed）、雜訊、掃描線、四角暗、亮度輕微閃爍。

重現方法（兩層）：
  - 場景裡（本模組）：retro_style 把調色盤「錄影帶化」（降飽和、往底色混一點）；cg_text 排寬字距的等寬字；glow 疊幾層半透明粗描邊
    當光暈；scanlines／vignette 疊在最上層；perspective_grid、grid_sun、depth_numerals 做片頭；type_in 打字機。
  - 渲染後（vhs_post）：用 ffmpeg 縮小再放大（模糊）、chromashift（色滲）、noise（雜訊）、eq（抬黑位、壓飽和）、vignette。
    場景裡的效果在 GPU 上算，換調色盤不用重寫；後製那層才真正有類比訊號的質感。兩層可以分開開關。

用法（examples/ex190_retro_slide.py）：
    class S(RetroSlide, Scene):
        PAL = "CONGRUENT_SLIDE"           # 任何 art_kit.PAL 的名字
        def construct(self):
            t = self.cg_text("Which corresponding parts\\nmust be congruent")
            self.type_in(t)
    渲染完： python -m combkit.draw.retro_slide post 影片.mp4      → 影片_vhs.mp4
"""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from combkit.draw import art_kit as _ak
from combkit.draw import swatch_pal as _sw   # noqa: F401  登記 RETRO_GRID 等調色盤

FONT = "Consolas"                # 字幕機的等寬字；也可用 "Cascadia Mono"、"Courier New"（這台電腦的 Pango 載不到 Lucida Console、OCR A）


# ---------------------------------------------------------------- 顏色

def _rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float) / 255


def _hex(c):
    c = np.clip(np.asarray(c, float), 0, 1)
    return "#%02X%02X%02X" % tuple(int(round(x * 255)) for x in c)


def soften(col, bg, desat=0.2, mix=0.08):
    """錄影帶化：飽和度降 desat，再往底色混 mix。亮的顏色會稍微變暗變灰，像映像管的螢光。"""
    c, b = _rgb(col), _rgb(bg)
    g = c @ np.array([0.299, 0.587, 0.114])
    c = c + (g - c) * desat
    return _hex(c + (b - c) * mix)


def retro_style(pal="CONGRUENT_SLIDE", desat=0.2, mix=0.08):
    """把 art_kit.PAL 的調色盤對應到幻燈片的各個角色。淺色調色盤會自動反轉成深底（這種風格一定是暗底亮字）。

    回傳 dict：bg（底）、edge（四角暗色）、text（字）、fill（實心圖形）、line（線框）、accent（強調、格線）、dim（淡）。
    """
    P = _ak.PAL[pal]
    bg0, bg1 = P["bg"]
    ink, c = P["ink"], list(P["c"])
    if P.get("light"):                       # 淺底調色盤：用壓暗的 ink 當底，原來的底色當字
        bg0, bg1, ink = _hex(_rgb(ink) * 0.45), _hex(_rgb(ink) * 0.22), bg0
    from combkit.draw.swatch_pal import contrast
    s = lambda x: soften(x, bg0, desat, mix)   # noqa: E731
    c = c + [ink] * max(0, 3 - len(c))
    line = max(c[1:], key=lambda x: contrast(x, bg0))          # 線框：除了主色外最看得清楚的那個
    if contrast(line, bg0) < 2.5:
        line = _hex((_rgb(line) + _rgb(ink)) / 2)
    acc = [s(x) for x in dict.fromkeys(c) if contrast(x, bg0) >= 2.0]      # 換色時可以用的主色（太暗的不算）
    return dict(bg=bg0, edge=bg1, text=soften(ink, bg0, desat / 2, mix / 3), fill=s(c[0]), line=s(line), accent=s(c[0]),
                dim=s(c[-1]), accents=acc or [s(c[0])], name=pal)


# ---------------------------------------------------------------- 透視（純數學，check() 測得到）

def project(x, z, horizon=1.2, cam_h=1.6, f=3.0):
    """地板上一點 (x, 0, z)（z 是到攝影機的深度）投影到畫面：X = f·x/z，Y = horizon − f·cam_h/z。"""
    z = np.asarray(z, float)
    return f * np.asarray(x, float) / z, horizon - f * cam_h / z


# ---------------------------------------------------------------- ManimGL 部分（import 時才載入 manimlib）

def _M():
    import manimlib
    return manimlib


def cg_text(text, st, font=FONT, size=40, track=0.45, leading=2.0, color=None):
    """字幕機字：等寬字，每個字往右多推 track 個字寬，行距 leading 倍。回傳 VGroup（每行一個 VGroup，字在裡面）。

    做法：整行用同一個 Text 排（保留基線），再依「第幾欄」把每個字往右推，所以空白也算一欄。
    """
    M = _M()
    lines = text.split("\n")
    rows = M.VGroup()
    probe = M.Text("M" * 10, font=font, font_size=size)
    adv = probe.get_width() / 10                     # 等寬字的字寬
    for k, line in enumerate(lines):
        row = M.Text(line if line.strip() else ".", font=font, font_size=size)
        if not line.strip():
            row.set_opacity(0)
        cols = [i for i, ch in enumerate(line) if not ch.isspace()]
        for glyph, col in zip(row.submobjects, cols):
            glyph.shift(M.RIGHT * col * adv * track)
        row.to_edge(M.LEFT, buff=0).shift(M.DOWN * k * size / 48 * 0.5 * leading)
        rows.add(row)
    rows.set_fill(color or st["text"], 1).set_stroke(width=0)
    return rows


def glow(mob, color, width=10.0, layers=4, opacity=0.10):
    """光暈：layers 層越來越粗、越來越淡的描邊，放在 mob 後面。回傳 VGroup(光暈…, mob)。"""
    M = _M()
    halo = M.VGroup()
    for i in range(layers, 0, -1):
        h = mob.copy().set_fill(opacity=0).set_stroke(color, width * i / layers, opacity * (layers - i + 1) / layers + opacity / 2)
        halo.add(h)
    return M.VGroup(halo, mob)


def scanlines(st, n=180, opacity=0.22):
    """掃描線：n 條半透明暗色細條，固定在畫面上，放在最上層。"""
    M = _M()
    fh, fw = M.FRAME_HEIGHT, M.FRAME_WIDTH
    g = M.VGroup(*[M.Rectangle(fw, fh / n / 2).set_fill(M.BLACK, opacity).set_stroke(width=0)
                   .move_to(M.UP * (fh / 2 - (i + 0.5) * fh / n)) for i in range(n)])
    return g.fix_in_frame().set_z_index(90)


def vignette(st, strength=0.75, res=(320, 180)):
    """四角暗：用 numpy 畫一張徑向漸層的 RGBA 圖（顏色是 edge），當 ImageMobject 蓋在最上層。"""
    M = _M()
    w, h = res
    y, x = np.mgrid[-1:1:h * 1j, -1:1:w * 1j]
    r = np.sqrt((x * 1.0) ** 2 + (y * 1.1) ** 2) / np.sqrt(2.21)
    a = np.clip((r - 0.35) / 0.65, 0, 1) ** 1.6 * strength
    rgba = np.zeros((h, w, 4), np.uint8)
    rgba[..., :3] = (_rgb(st["edge"]) * 255).astype(np.uint8)
    rgba[..., 3] = (a * 255).astype(np.uint8)
    from PIL import Image
    p = Path(tempfile.gettempdir()) / f"combkit_vignette_{st['edge'][1:]}_{int(strength * 100)}.png"
    Image.fromarray(rgba, "RGBA").save(p)
    im = M.ImageMobject(str(p)).set_height(M.FRAME_HEIGHT)
    im.stretch_to_fit_width(M.FRAME_WIDTH)
    return im.fix_in_frame().set_z_index(91)


def perspective_grid(st, offset=0.0, xs=range(-6, 7), z_near=1.0, z_far=40.0, dz=1.0,
                     horizon=1.2, cam_h=1.6, f=3.0, width=2.0):
    """片頭的地板格線：縱線 x = 常數收向消失點，橫線 z = 常數（offset 讓橫線往鏡頭移動），越遠越淡。"""
    M = _M()
    g = M.VGroup()
    zs = np.linspace(z_near, z_far, 40)
    for x in xs:
        X, Y = project(x, zs, horizon, cam_h, f)
        g.add(M.VMobject().set_points_as_corners(np.c_[X, Y, 0 * X]).set_stroke(st["accent"], width, 0.9))
    z = z_far - ((z_far - z_near - offset) % dz)
    while z > z_near:
        (X0, Y), (X1, _) = project(min(xs), z, horizon, cam_h, f), project(max(xs), z, horizon, cam_h, f)
        fade = float(np.clip(1.15 - z / 14, 0.12, 1))                # 越遠越淡（距離霧）
        g.add(M.Line([X0, Y, 0], [X1, Y, 0]).set_stroke(st["accent"], width, fade))
        z -= dz
    return g


def grid_sun(st, radius=2.2, horizon=1.2, n=7):
    """地平線上的紅日：半圓平塗，裡面有格線（橫線往地平線越密），外面一圈光暈。"""
    M = _M()
    disc = M.Circle(radius=radius).set_fill(st["fill"], 0.35).set_stroke(st["accent"], 2, 0.9)
    disc.move_to(M.UP * horizon)
    lines = M.VGroup()
    for i in range(1, n):
        t = (i / n) ** 1.6
        y = t * radius
        half = np.sqrt(radius ** 2 - y ** 2)
        lines.add(M.Line([-half, horizon + y, 0], [half, horizon + y, 0]))
    for x in np.linspace(-radius, radius, n + 2)[1:-1]:
        lines.add(M.Line([x, horizon, 0], [x, horizon + np.sqrt(radius ** 2 - x ** 2), 0]))
    lines.set_stroke(st["accent"], 1.5, 0.6)
    sun = M.VGroup(disc, lines)
    cover = M.Rectangle(M.FRAME_WIDTH, M.FRAME_HEIGHT).set_fill(st["bg"], 1).set_stroke(width=0)
    cover.next_to(M.UP * horizon, M.DOWN, buff=0)                 # 地平線以下遮掉
    return M.VGroup(glow(disc.copy().set_fill(opacity=0), st["accent"], 24, 5, 0.06), sun, cover)


def depth_numerals(st, labels=("1", "2", "3", "4", "5", "6", "7", "8", "9"), z0=1.3, dz=0.9, offset=0.0,
                   horizon=1.2, cam_h=1.6, f=3.0, size=120, font="Times New Roman"):
    """斜體數字沿中線由近到遠排在地板上：大小 ∝ 1/z，顏色由 text 往 bg 漸暗（距離霧）。offset 讓整排往鏡頭移。"""
    M = _M()
    g = M.VGroup()
    for k, s in enumerate(labels):
        z = z0 + k * dz - offset
        if z <= 0.35:
            continue
        _, Y = project(0, z, horizon, cam_h, f)
        m = M.Text(s, font=font, slant=M.ITALIC, font_size=size).set_stroke(width=0)
        m.scale(1 / z).move_to([0, Y, 0], aligned_edge=M.DOWN)
        fog = float(np.clip((z - z0) / (dz * len(labels)), 0, 1))
        m.set_fill(_hex(_rgb(st["text"]) * (1 - 0.8 * fog) + _rgb(st["bg"]) * 0.8 * fog), 1)
        g.add(m)
    return g


# ---------------------------------------------------------------- 把現成的場景改成這種風格

_GREYS = None


def _grey_map():
    global _GREYS
    if _GREYS is None:
        _GREYS = _grey_map0()
    return _GREYS


def _grey_map0():
    """ManimGL 的白與灰階常數 → 亮度比例（白 = 1）。只有「剛好是這些常數」的顏色會被換，所以重複套用不會越換越暗。"""
    M = _M()
    out = {}
    for n in ("WHITE", "GREY_A", "GREY_B", "GREY_C", "GREY_D", "GREY_E", "LIGHT_GREY", "GREY", "DARK_GREY"):
        if hasattr(M, n):
            h = M.color_to_hex(getattr(M, n)) if not isinstance(getattr(M, n), str) else getattr(M, n)
            out[h.upper()] = float(_rgb(h) @ np.array([0.299, 0.587, 0.114]))
    return out


_CACHE = {}               # (調色盤, cmap, hue) → {原色: 新色}
_HUE_OUT = set()          # hue=True 產生過的顏色：再遇到就不換（不然明暗會一直被縮放）


def hue_nearest(h, st):
    """飽和色 → 調色盤主色裡色相最近的那個，明暗按原色的亮度縮放（3D 曲面的明暗、程式算出來的漸層用得到）。"""
    from matplotlib.colors import rgb_to_hsv
    c = _rgb(h)
    hh, ss, vv = rgb_to_hsv(c)
    best = min(st["accents"], key=lambda a: min(abs(rgb_to_hsv(_rgb(a))[0] - hh), 1 - abs(rgb_to_hsv(_rgb(a))[0] - hh)))
    out = _hex(_rgb(best) * float(np.clip(vv / 0.85, 0.3, 1.15)))
    _HUE_OUT.add(out.upper())
    return out


def retro_recolor(mob, st, cmap=None, hue=False, mute=None):
    """把 mob 整個家族的填色與描邊換成幻燈片配色：白／灰 → 底色與字色之間（按原來的亮度），cmap 指定的顏色照 cmap 換；
    hue=True 時其他飽和色（飽和度 > 0.25）換成調色盤裡色相最近的主色；mute=(desat, mix) 時改成保留色相、
    只降飽和往底色混（顏色有意思、不能合併時用）。換過的顏色不會再被換。"""
    M = _M()
    greys = _grey_map()
    cmap = {k.upper(): v for k, v in (cmap or {}).items()}
    done = {v.upper() for v in cmap.values()} | {x.upper() for x in st["accents"]} | {st["text"].upper(), st["bg"].upper()}

    key0 = (st["name"], tuple(sorted(cmap.items())), hue, mute)
    cache = _CACHE.setdefault(key0, {})

    def new(h):
        if not h:
            return None
        h = h.upper()
        if h not in cache:
            cache[h] = new0(h)
        return cache[h]

    def new0(h):
        if h in cmap:
            return cmap[h]
        if h in greys:
            t = greys[h] ** 0.9
            return _hex(_rgb(st["bg"]) * (1 - t) + _rgb(st["text"]) * t)
        if (hue or mute) and h not in done and h not in _HUE_OUT:
            c = _rgb(h)
            if c.max() - c.min() > 0.25 * max(c.max(), 1e-9):
                if hue:
                    return hue_nearest(h, st)
                out = soften(h, st["bg"], *mute)                       # 保留原來的色相，只降飽和、往底色混
                _HUE_OUT.add(out.upper())
                return out
        return None
    for m in mob.get_family():
        if not isinstance(m, M.VMobject):
            continue
        try:
            c = new(M.color_to_hex(m.get_fill_color()))
            if c:
                m.set_fill(c, recurse=False)
            c = new(M.color_to_hex(m.get_stroke_color()))
            if c:
                m.set_stroke(c, recurse=False)
        except Exception:                      # 沒有點的空殼、特殊物件：跳過
            pass
    return mob


def track(text_mob, s, extra, max_grow=None):
    """把已排好的 Text 每個字往右多推 extra（第 k 欄推 k·extra），做出字幕機的寬字距；中文、比例字都可以。

    max_grow：寬度最多變成原來的幾倍（超過就整體縮小）。改現成場景時用 1.0，原來的版面檢查（assert_in_frame）才不會失敗。
    """
    M = _M()
    cols = [i for i, ch in enumerate(s) if not ch.isspace()]
    w, c = text_mob.get_width(), text_mob.get_center()
    for g, col in zip(text_mob.submobjects, cols):
        g.shift(M.RIGHT * col * extra)
    if max_grow is not None and w > 0 and text_mob.get_width() > w * max_grow:
        text_mob.scale(w * max_grow / text_mob.get_width())
    text_mob.move_to(c)                                              # 保持原來的中心
    return text_mob


def patch_text(*modules, name="zh", tracking=0.28, font=None, max_grow=None):
    """把各模組裡的中文字函數（預設 styles.zh 這種 zh(text, font_size=…)）換成加寬字距的版本（字距 = tracking 個字高）。

    要把 import 過它的每個模組都傳進來（例如 styles、scene_base、場景檔本身），因為 from … import zh 是各自綁定的。
    """
    orig = None
    for mod in modules:
        f = getattr(mod, name, None)
        if f is not None and not getattr(f, "_retro", False):
            orig = f
            break
    if orig is None:
        return

    def zh(text, font_size=32, color=None, **kw):
        if font:
            m = _M().Text(text, font=font, font_size=font_size, fill_color=color or _M().WHITE, **kw)
        else:
            m = orig(text, font_size=font_size, **({"color": color} if color is not None else {}), **kw)
        return track(m, text, tracking * font_size / 48 * 0.5, max_grow)
    zh._retro = True
    for mod in modules:
        if hasattr(mod, name):
            setattr(mod, name, zh)


def patch_colors(st, *modules, cmap=None, names=None, hue=False, mute=None):
    """把各模組命名空間裡的顏色常數（from manimlib import * 帶進來的 WHITE、GREY_B、YELLOW…，和 names 裡的自訂常數）
    換成 retro_recolor 會給的顏色。這樣連每格重畫的 always_redraw 物件也是新顏色。names：{常數名: 新顏色}。"""
    M = _M()
    probe = M.VMobject()
    consts = [n for n in dir(M) if n.isupper() and isinstance(getattr(M, n), str) and getattr(M, n).startswith("#")]
    for mod in modules:
        for n in consts:
            if getattr(mod, n, None) == getattr(M, n):
                probe.set_fill(getattr(M, n))
                retro_recolor(probe, st, cmap, hue, mute)
                setattr(mod, n, M.color_to_hex(probe.get_fill_color()))
        for n, v in (names or {}).items():
            if hasattr(mod, n):
                setattr(mod, n, v)


def bokeh(st, n=18, seed=3, res=(640, 360), strength=0.10):
    """散景背景：幾顆很淡、很模糊的圓光（顏色取調色盤主色），當 ImageMobject 放在底色上、內容下面。"""
    M = _M()
    from PIL import Image, ImageFilter
    w, h = res
    rng = np.random.default_rng(seed)
    img = np.zeros((h, w, 3))
    yy, xx = np.mgrid[0:h, 0:w]
    for k in range(n):
        cx, cy, r = rng.uniform(0, w), rng.uniform(0, h), rng.uniform(0.03, 0.09) * w
        col = _rgb(st["accents"][k % len(st["accents"])])
        disc = np.clip(1 - (np.hypot(xx - cx, yy - cy) / r) ** 6, 0, 1) * rng.uniform(0.4, 1.0)
        img += disc[..., None] * col
    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(w * 0.012))
    a = np.asarray(im).astype(float) / 255
    rgba = np.zeros((h, w, 4), np.uint8)
    rgba[..., :3] = (np.clip(a / max(a.max(), 1e-6), 0, 1) * 255).astype(np.uint8)
    rgba[..., 3] = (np.clip(a.max(2) / max(a.max(), 1e-6), 0, 1) * 255 * strength).astype(np.uint8)
    p = Path(tempfile.gettempdir()) / f"combkit_bokeh_{st['name']}_{n}_{seed}_{int(strength * 100)}.png"
    Image.fromarray(rgba, "RGBA").save(p)
    m = M.ImageMobject(str(p)).set_height(M.FRAME_HEIGHT)
    m.stretch_to_fit_width(M.FRAME_WIDTH)
    return m.fix_in_frame().set_z_index(-99)


class RetroSlide:
    """混進 Scene：class S(RetroSlide, Scene)。setup 時設底色、加掃描線與暗角；self.retro_st（簡寫 self.st）是 retro_style 的結果。

    RECOLOR：None 不換色；dict（可以是空的 {}）＝之後 add 進場景的東西都經過 retro_recolor（白灰換成字色，dict 裡的顏色照換）。
    用來把現成的場景（例如 ChuScene 的子類別）改成這種風格；ChuScene 的 clear_stage／fade_all 不會把掃描線淡掉。
    """
    PAL = "CONGRUENT_SLIDE"
    SCANLINES = True
    VIGNETTE = True
    FLICKER = 0.03                     # 亮度閃爍幅度（0 關掉）
    RECOLOR = None
    BOKEH = 0                          # >0：散景背景的圓光數（霓虹發光風格用，約 18）
    HUE = False                        # True：RECOLOR 沒列到的飽和色換成調色盤裡色相最近的主色
    MUTE = None                        # (desat, mix)：RECOLOR 沒列到的飽和色保留色相、降飽和（和 HUE 二選一）

    def setup(self):
        M = _M()
        super().setup()
        self.retro_st = retro_style(self.PAL)
        self.st = self.retro_st            # 簡寫（ex190 用）；模組自己只用 retro_st，場景覆寫 self.st 也不會壞
        self.set_background_color(self.retro_st["bg"])
        self.bg_rect = M.FullScreenRectangle().set_fill(self.retro_st["bg"], 1).set_stroke(width=0).fix_in_frame()
        self.bg_rect.set_z_index(-100)
        if self.BOKEH:
            self.bg_rect = M.Group(self.bg_rect, bokeh(self.retro_st, self.BOKEH))
        self.add(self.bg_rect)
        over = []
        if self.SCANLINES:
            over.append(scanlines(self.retro_st))
        if self.VIGNETTE:
            over.append(vignette(self.retro_st))
        if self.FLICKER:
            fl = M.FullScreenRectangle().set_fill(M.BLACK, 0).set_stroke(width=0).fix_in_frame().set_z_index(92)
            rng = np.random.default_rng(7)
            fl.add_updater(lambda m, dt: m.set_fill(opacity=float(rng.uniform(0, self.FLICKER))))
            over.append(fl)
        self.overlay = M.Group(*over)
        self.add(self.overlay)

    def add(self, *mobs, **kw):
        if self.RECOLOR is not None and getattr(self, "retro_st", None):
            keep = (getattr(self, "overlay", None), getattr(self, "bg_rect", None))
            for m in mobs:
                if m not in keep:
                    retro_recolor(m, self.retro_st, self.RECOLOR, self.HUE, self.MUTE)
        return super().add(*mobs, **kw)

    def play(self, *anims, **kw):
        """動畫開始前先換色：FadeIn、Write 這類動畫在開始時複製目標，只在 add 換色會被複製品蓋回原色。"""
        if self.RECOLOR is not None and getattr(self, "retro_st", None):
            for an in anims:
                m = getattr(an, "mobject", None)
                if m is not None and m is not getattr(self, "overlay", None):
                    retro_recolor(m, self.retro_st, self.RECOLOR, self.HUE, self.MUTE)
        keep = [m for m in (getattr(self, "bg_rect", None), getattr(self, "overlay", None)) if m is not None]
        if keep:                               # 場景自己寫的「淡出全部」（for m in scene.mobjects）不可以把底色、掃描線也淡掉
            anims = tuple(an for an in anims if getattr(an, "mobject", None) not in keep)
            if not anims:
                return None
        out = super().play(*anims, **kw)
        for m in keep:
            if m not in self.mobjects:
                super().add(m)
        return out

    def _keep_out(self, fn, *a, **kw):
        keep = [m for m in (getattr(self, "bg_rect", None), getattr(self, "overlay", None)) if m is not None]
        self.remove(*keep)
        try:
            return fn(*a, **kw)
        finally:
            self.add(*keep)

    # ChuScene 的 clear_stage／fade_all（和場景自己寫的「淡出全部」）會對每個物件 FadeOut：play 已經濾掉底色與掃描線，
    # 不另外拿下再放回（以前那樣做，換場的 0.8 秒會沒有掃描線）。

    def cg_text(self, text, **kw):
        return cg_text(text, self.retro_st, **kw)

    def type_in(self, rows, cps=14, cursor=True, glow_it=True):
        """打字機：一行一行、一個字一個字出現，後面跟著一個方塊游標；打完游標閃兩下消失。"""
        M = _M()
        glyphs = M.VGroup(*[g for r in rows for g in r.submobjects])
        if glow_it:
            halo = M.VGroup(*[glow(g, self.retro_st["text"], 6, 3, 0.07)[0] for g in glyphs])
        cur = M.Rectangle(0.22, 0.32).set_fill(self.retro_st["text"], 0.9).set_stroke(width=0)
        live = M.VGroup()
        shown = M.VGroup(*glyphs)

        def follow(m):
            if shown.submobjects:
                m.next_to(shown.submobjects[-1], M.RIGHT, buff=0.08).align_to(shown.submobjects[-1], M.DOWN)
        if cursor:
            cur.next_to(glyphs[0], M.LEFT, buff=0.08)
            cur.add_updater(follow)
            live.add(cur)
        anims = [M.ShowIncreasingSubsets(shown, rate_func=M.linear, int_func=np.ceil, run_time=len(glyphs) / cps)]
        if glow_it:
            anims.append(M.ShowIncreasingSubsets(halo, rate_func=M.linear, int_func=np.ceil, run_time=len(glyphs) / cps))
        self.add(live)
        self.play(*anims)
        cur.clear_updaters()
        for _ in range(2):
            cur.set_opacity(0)
            self.wait(0.25)
            cur.set_opacity(0.9)
            self.wait(0.25)
        self.remove(cur)
        return M.VGroup(halo, shown) if glow_it else shown


def caption_lines(parts, color, font="DFKai-SB", size=44, tex_scale=1.15, track_em=0.08, max_width=12.4, max_lines=3):
    """字幕：parts 的寫法同 styles.mixed（'$' 開頭是 LaTeX，其餘是中文），中文用 font（預設標楷體），稍微加寬字距；
    超過 max_width 就在標點（，、。：；）或中間斷成兩三行。回傳 VGroup（每行一個 VGroup）。"""
    M = _M()

    def piece(t):
        if t.startswith("$"):
            return M.Tex(t.strip("$"), font_size=size * tex_scale).set_fill(color)
        m = M.Text(t, font=font, font_size=size).set_fill(color, 1).set_stroke(width=0)
        return track(m, t, track_em * size / 48 * 0.5 * 2)

    def line(ps):
        return M.VGroup(*[piece(t) for t in ps if t]).arrange(M.RIGHT, buff=0.1)

    def width(ps):
        return line(ps).get_width()

    parts = [p if isinstance(p, str) else str(p) for p in parts]
    lines, rest = [], list(parts)
    while rest and len(lines) < max_lines - 1 and width(rest) > max_width:
        n_target = max(2, int(np.ceil(width(rest) / max_width)))
        goal = width(rest) / n_target
        best = None                                              # (分數, 第幾段, 斷在段內第幾字)；分數越小越好
        acc, total = 0.0, width(rest)
        PUNCT, CLOSE = "，、。：；？！）」』", "，、。：；？！）」』…"     # 中文句子裡的空白（數字前後）不是斷點

        def score(x, pen):
            short = min(x, total - x)                            # 太短的一行（孤字）重罰
            return abs(x - goal) + pen + (goal if short < 0.28 * total else 0)
        for k, t in enumerate(rest):
            w = width([t])
            if not t.startswith("$"):
                for j in range(1, len(t)):
                    ch, nxt = t[j - 1], t[j]
                    if nxt in CLOSE:                             # 下一行不能以標點開頭
                        continue
                    x = acc + w * j / len(t)
                    if x > max_width:
                        break
                    pen = 0 if ch in PUNCT else goal * 0.6       # 盡量斷在標點後面
                    cand = (score(x, pen), k, j)
                    best = min(best, cand) if best else cand
            nxt_part = rest[k + 1] if k + 1 < len(rest) else ""
            if acc + w <= max_width and nxt_part and nxt_part[:1] not in CLOSE:
                endp = t[-1:] in PUNCT and not t.startswith("$")
                cand = (score(acc + w, 0 if endp else goal * 0.6), k + 1, 0)   # 斷在數學式前後：和字中間一樣罰
                best = min(best, cand) if best else cand
            acc += w + 0.1
        if best is None:
            break
        _, k, j = best
        if j:
            head, tail = rest[:k] + [rest[k][:j]], [rest[k][j:].lstrip()] + rest[k + 1:]
        else:
            head, tail = rest[:k], rest[k:]
        lines.append(head)
        rest = tail
    lines.append(rest)
    g = M.VGroup(*[line(ps) for ps in lines]).arrange(M.DOWN, buff=0.18)
    if g.get_width() > max_width:
        g.set_width(max_width)
    return g


class RetroCaptions:
    """混進 ChuScene 系的場景（放在 RetroSlide 前面）：底部字幕改成大字（預設標楷體 44 號）、自動斷行、
    底邊貼齊 CAPTION_BOTTOM，舊字幕硬切、新字幕一個字一個字打出來（總時間和原本的淡入一樣）。"""
    CAPTION_FONT = "DFKai-SB"
    CAPTION_SIZE = 42
    CAPTION_BOTTOM = -3.8
    CAPTION_WIDTH = 12.0
    CAPTION_LINES = 2
    CONTENT = (-3.0, 3.2, -2.45)       # (原內容下緣, 上緣, 新下緣)：鏡頭拉遠、往下移，空出底部給大字幕；None 不動鏡頭

    def setup(self):
        install_glyph_fallback()
        super().setup()
        if self.CONTENT:
            lo, hi, new_lo = self.CONTENT
            z = (hi - lo) / (hi - new_lo)                        # 上緣不動、下緣從 lo 搬到 new_lo
            cy = hi - hi * z
            frame, M = self.frame, _M()
            orig = frame.to_default_state

            def to_default_state():
                orig()
                frame.set_height(M.FRAME_HEIGHT * z).move_to(cy * M.UP)
                return frame
            frame.to_default_state = to_default_state
            frame.to_default_state()

    def make_caption(self, *parts, color=None, t2c=None):
        M = _M()
        if len(parts) == 1 and isinstance(parts[0], M.Mobject):
            cap = parts[0]
        else:
            cap = caption_lines(parts, self.retro_st["text"], font=self.CAPTION_FONT, size=self.CAPTION_SIZE,
                                max_width=self.CAPTION_WIDTH, max_lines=self.CAPTION_LINES)
        cap.move_to([0, 0, 0]).align_to(self.CAPTION_BOTTOM * M.UP, M.DOWN)
        return cap.fix_in_frame()

    def say(self, *parts, wait: float = 0.0, run_time: float = 0.6, color=None, t2c=None):
        M = _M()
        if wait >= 1.0:                        # tu_dg 的 DGScene 慣例：wait ≥ 1 的字幕多停 say_pad 秒（沒有就是 0）
            wait += getattr(self, "say_pad", 0.0)
        cap = self.make_caption(*parts, color=color, t2c=t2c)
        if getattr(self, "caption_mob", None) is not None:
            self.remove(self.caption_mob)
        leaves = M.VGroup(*cap.family_members_with_points())
        self.play(M.ShowIncreasingSubsets(leaves, rate_func=M.linear, int_func=np.ceil), run_time=run_time)
        self.caption_mob = leaves
        if wait > 0:
            self.wait(wait)
        return leaves


# ---------------------------------------------------------------- 字型缺字：自動換備用字型

FONT_FILES = {                                          # 字型名稱 → 字型檔（查哪些字缺）；其他字型不檢查
    "DFKai-SB": r"C:\Windows\Fonts\kaiu.ttf",
    "Iansui": str(Path.home() / "AppData/Local/Microsoft/Windows/Fonts/Iansui-Regular.ttf"),
    "Microsoft JhengHei": r"C:\Windows\Fonts\msjh.ttc",
    "Consolas": r"C:\Windows\Fonts\consola.ttf",
}
_CMAPS = {}


def font_has(font):
    """回傳 font 有的字（Unicode 碼點集合）；不認得的字型回傳 None（不檢查）。"""
    if font not in _CMAPS:
        f = FONT_FILES.get(font)
        if not f or not Path(f).exists():
            _CMAPS[font] = None
        else:
            from fontTools.ttLib import TTFont, TTCollection
            t = TTCollection(f).fonts[0] if f.lower().endswith(".ttc") else TTFont(f)
            _CMAPS[font] = set(t.getBestCmap())
    return _CMAPS[font]


def glyph_fallback(text, font, fallback="Cambria"):
    """text 裡 font 沒有的字 → {字: fallback}（給 Text 的 t2f）。標楷體沒有 ≤ ⇒ ℝ ∈ ①，芫荽沒有 ≤ ℝ ⟨⟩ 等。"""
    has = font_has(font)
    if has is None:
        return {}
    return {c: fallback for c in dict.fromkeys(text) if not c.isspace() and ord(c) not in has}


def install_glyph_fallback(fallback="Cambria"):
    """讓之後所有的 Text 自動把缺字換成 fallback 字型（Cambria 有全部的數學符號）。重複呼叫沒關係。"""
    M = _M()
    T = M.Text
    if getattr(T.__init__, "_retro_fallback", False):
        return
    orig = T.__init__

    def __init__(self, text, *a, **kw):
        from manimlib.config import manim_config
        font = kw.get("font") or manim_config.text.font
        extra = glyph_fallback(text, font, fallback)
        if extra:
            t2f = dict(kw.get("t2f") or kw.get("text2font") or {})
            for c, f in extra.items():
                t2f.setdefault(c, f)
            kw.pop("text2font", None)
            kw["t2f"] = t2f
        orig(self, text, *a, **kw)
    __init__._retro_fallback = True
    T.__init__ = __init__


# ---------------------------------------------------------------- 後製：類比錄影帶質感

def vhs_filter(strength=1.0, w=1280, h=720, lift=1.0):
    """ffmpeg 濾鏡串：縮到 3/8 再放大（模糊）、色度右移（色滲）、高斯模糊、時間雜訊、抬黑位壓飽和、暗角。"""
    s = strength
    lo = max(160, int(w * (1 - 0.62 * s)) // 2 * 2)
    return (f"scale={lo}:-2:flags=bilinear,scale={w}:{h}:flags=bicubic,"
            f"chromashift=cbh={-int(round(3 * s))}:crh={int(round(4 * s))},"
            f"gblur=sigma={0.7 * s:.2f},noise=alls={int(round(7 * s))}:allf=t+u,"
            f"eq=contrast={1 - 0.05 * s * lift:.2f}:brightness={0.03 * s * lift:.3f}:saturation={1 - 0.15 * s * lift:.2f}:"
            f"gamma={1 + 0.15 * s * lift:.2f},"                     # lift=0：不抬黑位（發光風格要深底）
            f"vignette=PI/9")                                     # 場景裡已經有暗角，這裡只再加一點


def bloom_filter(glow=1.0, w=1280, h=720, threshold=(0.14, 0.14, 0.14)):
    """發光（bloom）：每個色版先扣掉門檻（底色以下壓成黑，底色不會跟著發光），再放大 1.5–4 倍（不會全部變白、保留顏色），
    做三份不同大小的模糊（全尺寸約 2、6、16 像素寬：貼著線的光、中圈、外圈），用 screen 疊回原圖。
    threshold：(r, g, b) 門檻，0–1；vhs_post 會依影片底色自動決定。回傳 filter_complex 片段：輸入 [in]、輸出 [glow]。"""
    g = glow
    tr, tg, tb = threshold if hasattr(threshold, "__len__") else (threshold,) * 3
    layers = [(1, 2.0, 0.9), (2, 3.0, 0.85), (4, 4.0, 0.8)]       # (縮小倍數, 模糊 sigma（縮小後的像素）, 不透明度)
    out = f"[in]split={len(layers) + 1}[base]" + "".join(f"[b{k}]" for k in range(len(layers))) + ";"
    for k, (d, sig, _) in enumerate(layers):
        gain = 1.0 + (0.6 + 0.6 * k) * g                           # 越外圈放越大（細線的光被模糊攤薄）
        mx = [min(1.0, t + (1 - t) / gain) for t in (tr, tg, tb)]
        lv = (f"colorlevels=rimin={tr:.3f}:gimin={tg:.3f}:bimin={tb:.3f}:"
              f"rimax={mx[0]:.3f}:gimax={mx[1]:.3f}:bimax={mx[2]:.3f}")
        sc = f"scale={w // d}:{h // d}," if d > 1 else ""
        up = f",scale={w}:{h}" if d > 1 else ""
        out += f"[b{k}]{lv},{sc}gblur=sigma={sig:.1f},eq=saturation={1 + 0.3 * g:.2f}{up}[g{k}];"
    prev = "base"
    for k, (_, _, op) in enumerate(layers):
        nxt = "glow" if k == len(layers) - 1 else f"x{k}"
        out += f"[{prev}][g{k}]blend=all_mode=screen:all_opacity={min(1.0, op * g):.2f}[{nxt}]"
        out += ";" if k < len(layers) - 1 else ""
        prev = nxt
    return out


def bg_threshold(src, margin=0.10, ffmpeg="ffmpeg"):
    """從影片（或圖）估計發光門檻：抽幾格，每個色版取第 90 百分位（大部分是底色與散景）再加 margin。"""
    import numpy as np
    src = str(src)
    vf = "fps=1/4,scale=160:90" if not src.lower().endswith((".png", ".jpg")) else "scale=160:90"
    raw = subprocess.run([ffmpeg, "-v", "error", "-i", src, "-vf", vf, "-frames:v", "12", "-f", "rawvideo",
                          "-pix_fmt", "rgb24", "-"], capture_output=True).stdout
    a = np.frombuffer(raw, np.uint8).reshape(-1, 3).astype(float) / 255
    return tuple(float(min(0.6, np.percentile(a[:, c], 90) + margin)) for c in range(3))


def vhs_post(src, dst=None, strength=1.0, ffmpeg="ffmpeg", crf=26, glow=0.0):
    """把渲染好的影片（或 png）加上錄影帶質感，寫成 <名字>_vhs.<副檔名>。不覆蓋已存在的檔案。
    glow > 0 時先加發光（bloom_filter），線條、點、字都會發光；0.8–1.2 接近霓虹線條的樣子。"""
    src = Path(src)
    dst = Path(dst) if dst else src.with_name(src.stem + "_vhs" + src.suffix)
    if dst.exists():
        raise FileExistsError(dst)
    w, h = 1280, 720
    if src.suffix.lower() in (".png", ".jpg"):
        from PIL import Image
        w, h = Image.open(src).size
        w, h = w // 2 * 2, h // 2 * 2
    if glow > 0:
        fc = ("[0:v]format=gbrp[in];" + bloom_filter(glow, w, h, bg_threshold(src, ffmpeg=ffmpeg)) + ";[glow]format=yuv420p,"
              + vhs_filter(strength, w, h, lift=0.0) + "[out]")
        cmd = [ffmpeg, "-hide_banner", "-loglevel", "error", "-i", str(src), "-filter_complex", fc, "-map", "[out]"]
        if src.suffix.lower() == ".mp4":
            cmd += ["-map", "0:a?"]
    else:
        cmd = [ffmpeg, "-hide_banner", "-loglevel", "error", "-i", str(src), "-vf", vhs_filter(strength, w, h)]
    if src.suffix.lower() == ".mp4":
        cmd += ["-c:v", "libx264", "-crf", str(crf), "-pix_fmt", "yuv420p", "-c:a", "copy"]   # 雜訊很難壓縮：crf 18 時 16 分鐘要 650 MB，26 約 1/8
    subprocess.run(cmd + [str(dst)], check=True)
    return dst


# ---------------------------------------------------------------- 自我測試

def check(verbose=True):
    from combkit.draw.swatch_pal import contrast, _lum
    n = 0
    for name, P in _ak.PAL.items():                       # 每個調色盤都對得到角色，而且都變成暗底
        st = retro_style(name)
        assert _lum(st["bg"]) < 0.5, (name, st["bg"])
        n += 1
    for name in ("RETRO_GRID", "CONGRUENT_SLIDE", "CIRCUMCIRCLE"):
        st = retro_style(name)
        assert contrast(st["text"], st["bg"]) >= 4.5, (name, contrast(st["text"], st["bg"]))
    assert soften("#FF0000", "#000000", 0, 0) == "#FF0000" and soften("#808080", "#808080") == "#808080"
    X, Y = project([0, 1, -1], [1, 2, 4], horizon=1.0, cam_h=1.0, f=2.0)     # 透視：越遠越靠近地平線、越窄
    assert np.allclose(X, [0, 1, -0.5]) and np.allclose(Y, [-1, 0, 0.5])
    assert "chromashift" in vhs_filter() and "noise" in vhs_filter(0.5)
    assert "blend=all_mode=screen" in bloom_filter(1.0) and bloom_filter(1.0).endswith("[glow]")
    M = _M()                                                                   # 換色：白 → 字色，再套一次不變；cmap 照換
    st = retro_style("CONGRUENT_SLIDE")
    g = M.VGroup(M.Dot(fill_color=M.WHITE), M.Square().set_stroke(M.GREY_B), M.Dot(fill_color="#FFFF00"))
    retro_recolor(g, st, {"#FFFF00": st["fill"]})
    once = [M.color_to_hex(g[0].get_fill_color()).upper(), M.color_to_hex(g[1].get_stroke_color()).upper(),
            M.color_to_hex(g[2].get_fill_color()).upper()]
    assert once[0] == st["text"].upper() and once[2] == st["fill"].upper(), once
    retro_recolor(g, st)
    d = M.Dot(fill_color="#00FF00")                                          # hue：綠 → 主色裡色相最近的，再套一次不變
    retro_recolor(d, st, hue=True)
    h1 = M.color_to_hex(d.get_fill_color()).upper()
    retro_recolor(d, st, hue=True)
    assert h1 != "#00FF00" and M.color_to_hex(d.get_fill_color()).upper() == h1
    assert M.color_to_hex(g[0].get_fill_color()).upper() == once[0]
    t = M.Text("ab c", font_size=48)
    w = t.get_width()
    track(t, "ab c", 0.1)
    assert abs(t.get_width() - (w + 0.3)) < 1e-6                              # 第 0、1、3 欄：最後一個字推 0.3
    g = caption_lines(["這是一句很長很長的字幕，", "$x^2+y^2=1$", "，要自動斷成兩行才放得下，不能超出畫面"], "#FFFFFF",
                      size=44, max_width=8.0)
    assert 2 <= len(g) <= 3 and g.get_width() <= 8.0 + 1e-6, (len(g), g.get_width())
    d = M.Dot(fill_color="#00FF00")
    retro_recolor(d, st, mute=(0.25, 0.08))
    assert M.color_to_hex(d.get_fill_color()).upper() == soften("#00FF00", st["bg"], 0.25, 0.08).upper()
    if font_has("DFKai-SB") is not None:
        assert "≤" in glyph_fallback("字長 ≤ 2", "DFKai-SB") and "字" not in glyph_fallback("字長 ≤ 2", "DFKai-SB")
    t = M.Text("abcd", font_size=48)
    w = t.get_width()
    track(t, "abcd", 0.2, max_grow=1.0)
    assert abs(t.get_width() - w) < 1e-6
    if verbose:
        print(f"retro_slide check: {n} palettes map to slide roles, projection, recolor, tracking & vhs filter OK")
    return True


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "post":           # post 影片 [強度] [發光]
        strength = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
        glow = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
        print(vhs_post(sys.argv[2], strength=strength, glow=glow))
    else:
        check()
