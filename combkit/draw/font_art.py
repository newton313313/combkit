"""
font_art.py —— fontart（新字型測試桌布）的畫法：源樣明體、源起明體、Fira Math 畫進 ManimGL。

    glyph(ch, size, series, var, w, font)   一個字的輪廓（fontTools 直接讀字型檔，所以 EL 特細、TC 丹版都拿得到）；
                                            1 em = size 個畫面單位；anchor="em" 時 em 方框中心在原點（漢字對齊用），
                                            "bbox" 時字形外框中心在原點（數學符號用）
    fira(ch, size, anchor)                  Fira Math 的一個字形
    glyph_row(s, size, ...)                 一串字照前進寬排成一行（無字距調整；漢字、數字夠用）
    hz(s, font_size, series, var, w)        Pango 的 Text（多字的說明文字；字重只有 L 以上，EL 會退成 L）
    ftex(s, font_size)                      Tex 改用 Fira Math（xelatex + unicode-math）
    FontPlate                               沿用 EtuPlate；標題改成中文（源起明體 B）＋英文（源樣明體 L），
                                            右下角是 Fira Math 的公式與字型出處
    zglyph、zrow、zt、ZevPlate             第三批：宙黑體（可變字型）的輪廓、一行字、Pango 字、標題列
    ZevCanvas                               第四批：一次蓋上千個宙黑體字（PIL 設定 wght／wdth／IDSP）與線、多邊形的 4K 點陣

字型是 SIL OFL 1.1（可商用、可嵌入作品）；字型檔不放進 combkit，要先安裝（見 font_forms.FONT_DIR）。
需要 manimlib 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]；stills.py 已處理）。
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit.draw.etu_art import *            # noqa: E402,F401,F403
from combkit.draw.etu_art import EtuPlate     # noqa: E402
from combkit.draw import hk_pal, bm_pal, p2_pal, punk_pal, swatch_pal, flag_pal   # noqa: E402,F401  （登記 HK_*、BM_*、P2_*、PUNK_*、FLAG_*、色卡調色盤）
import svgelements as se                      # noqa: E402
from manimlib.mobject.svg.svg_mobject import VMobjectFromSVGPath   # noqa: E402
from combkit import font_forms as FF          # noqa: E402

PANGO_W = {"EL": "LIGHT", "L": "LIGHT", "R": "NORMAL", "M": "MEDIUM", "SB": "SEMIBOLD", "B": "BOLD", "H": "HEAVY"}
FIRA_PRE = r"\usepackage{amsmath}\usepackage{unicode-math}\setmathfont{Fira Math}"
CREDIT = "GenYo Serif · GenKi Serif · Fira Math — SIL OFL 1.1"


def _mob(d, upm, size):
    if not d.strip():
        return VMobject()
    m = VMobjectFromSVGPath(se.Path(d))
    m.scale(size / upm, about_point=ORIGIN)
    return m


def _place(m, adv, box, upm, size, anchor):
    if anchor == "em":
        m.shift(-np.array([adv / 2, (box[0] + box[1]) / 2, 0]) * size / upm)
    elif anchor == "bbox" and m.has_points():
        m.move_to(ORIGIN)
    return m


def glyph(ch, size=1.0, series="Yo", var="TW", w="R", font=None, anchor="em",
          color=WHITE, opacity=1.0, stroke=0.0, gname=None):
    """一個字的輪廓。font 給路徑就用該檔（字面 0），否則用 Gen{series}Min2-{w}.ttc 的 var 字面。
    stroke > 0 時只描邊（不填色）。gname 給字形名稱時直接用它（例如直排替換後的字形）。"""
    path, idx = (str(font), 0) if font else (str(FF.font_path(series, w)), FF.VARIANT[var])
    d, upm, adv, box = FF.glyph_outline_name(path, idx, gname) if gname else FF.glyph_outline(path, idx, ch)
    m = _place(_mob(d, upm, size), adv, box, upm, size, anchor)
    if stroke > 0:
        m.set_fill(opacity=0).set_stroke(color, stroke, opacity)
    else:
        m.set_fill(color, opacity).set_stroke(width=0)
    return m


def advance(ch, size=1.0, series="Yo", var="TW", w="R", font=None):
    path, idx = (str(font), 0) if font else (str(FF.font_path(series, w)), FF.VARIANT[var])
    d, upm, adv, box = FF.glyph_outline(path, idx, ch)
    return adv * size / upm


def fira(ch, size=1.0, anchor="bbox", **kw):
    return glyph(ch, size, font=FF.FIRA, anchor=anchor, **kw)


def glyph_row(s, size=1.0, track=0.0, **kw):
    """一串字排成一行（基線在 y=0，從 x=0 開始），回傳 VGroup；track 是每字額外間距（em 的倍數）。"""
    g, x = VGroup(), 0.0
    for ch in s:
        a = advance(ch, size, **{k: v for k, v in kw.items() if k in ("series", "var", "w", "font")})
        if ch != " ":
            m = glyph(ch, size, anchor="none", **kw)
            m.shift([x, 0, 0])
            g.add(m)
        x += a + track * size
    return g


def hz(s, font_size=24, series="Yo", var="TW", w="R", color=WHITE, opacity=1.0):
    t = Text(s, font=f"Gen{series}Min2 {var}", weight=PANGO_W[w], font_size=font_size)
    return t.set_fill(color, opacity)


def ftex(s, font_size=30, color=WHITE, opacity=1.0):
    return Tex(s, template="empty_ctex", additional_preamble=FIRA_PRE, font_size=font_size).set_fill(color, opacity)


def vglyph(ch, size=1.0, series="Yo", var="TW", w="R", **kw):
    """直排用的字形：有 GSUB 'vert' 替換字形就用替換後的（「」（）《》… 轉成直式）。"""
    return glyph(ch, size, series=series, var=var, w=w, gname=FF.vert_name(ch, series, var, w), **kw)


CJK_PRE = (r"\usepackage{xeCJK}\setCJKmainfont{GenYoMin2-R.ttc}[Path=" + str(FF.FONT_DIR).replace("\\", "/") +
           r"/, FontIndex=0]")


def ftex_cjk(s, font_size=30, color=WHITE, opacity=1.0):
    """Fira Math 公式裡可以有中文（\text{…} 用源樣明體 TW R）。"""
    return Tex(s, template="empty_ctex", additional_preamble=FIRA_PRE + CJK_PRE, font_size=font_size).set_fill(color, opacity)


def image_mob(pil_image, height, name):
    """PIL 圖存到暫存資料夾再做成 ImageMobject（高度 height 個畫面單位）。"""
    import tempfile
    out = Path(tempfile.gettempdir()) / f"fontart_{name}.png"
    pil_image.save(out)
    return ImageMobject(str(out), height=height)


def lerp_rgb(a, b, t):
    return lerp_hex(a, b, t)


class FontPlate(EtuPlate):
    """左下：中文標題（源起明體 B）＋英文副標（源樣明體 L）；右下：Fira Math 公式（可省）＋字型出處；右上：編號。"""
    title_zh = ""
    title_en = ""
    sub_tex = ""

    def faint(self, t):
        return lerp_hex(self.P["bg"][0], self.P["ink"], t)

    def caption(self):
        ink = self.P["ink"]
        zh = hz(self.title_zh, 34, series="Ki", w="B", color=ink, opacity=0.95)
        en = hz(self.title_en, 17, w="L", color=ink, opacity=0.7)
        block = VGroup(zh, en).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        rule = Line(LEFT, RIGHT).set_width(zh.get_width()).set_stroke(self.C(1), 1.4, 0.8)
        rule.next_to(zh, UP, buff=0.14, aligned_edge=LEFT)
        cap = VGroup(rule, block).to_corner(DL, buff=0.45)
        self.add(cap)
        cr = hz(CREDIT, 12, w="L", color=ink, opacity=0.5).to_corner(DR, buff=0.32)
        self.add(cr)
        if self.sub_tex:
            s = ftex(self.sub_tex, 26, ink, 0.85)
            s.next_to(cr, UP, buff=0.18, aligned_edge=RIGHT)
            self.add(s)
        tag = hz(f"FONT TEST  {self.plate:02d}", 13, w="L", color=ink, opacity=0.5).to_corner(UR, buff=0.38)
        self.add(tag)


# ---------------------------------------------------------------- 第三批：宙黑體（可變字型）
ZEV_CREDIT = "Zev Hei TC 0.008 (Tamcy) · SIL OFL 1.1"


def zglyph(ch, size=1.0, v="N", wght=400, wdth=100, idsp=0, anchor="em", color=WHITE, opacity=1.0, stroke=0.0):
    """宙黑體一個字在 (wght, wdth, IDSP) 的輪廓（fontTools 子集＋instancer）；參數意思同 glyph()。"""
    d, upm, adv, box = FF.zev_outline(ch, v, wght, wdth, idsp)
    m = _place(_mob(d, upm, size), adv, box, upm, size, anchor)
    if stroke > 0:
        m.set_fill(opacity=0).set_stroke(color, stroke, opacity)
    else:
        m.set_fill(color, opacity).set_stroke(width=0)
    return m


def zrow(s, size=1.0, track=0.0, **kw):
    """宙黑體一行（基線 y=0、從 x=0 起）；半形空白照字型的前進寬，全形空白「　」算 1 em。"""
    axes = {k: v for k, v in kw.items() if k in ("v", "wght", "wdth", "idsp")}
    g, x = VGroup(), 0.0
    for ch in s:
        if ch == "　":
            x += size * (1 + track)
            continue
        a = FF.zev_advance(ch, **axes) * size
        if ch != " ":
            m = zglyph(ch, size, anchor="none", **kw)
            m.shift([x, 0, 0])
            g.add(m)
        x += a + track * size
    g.run_width = x
    return g


ZEV_PANGO_W = {200: "ULTRALIGHT", 300: "LIGHT", 400: "NORMAL", 500: "MEDIUM", 600: "SEMIBOLD", 700: "BOLD", 900: "HEAVY"}


def zt(s, font_size=24, wght=400, v="N", color=WHITE, opacity=1.0):
    """宙黑體的 Pango Text（說明文字用）。"""
    return Text(s, font=f"ZevHeiTC-{v}", weight=ZEV_PANGO_W[wght], font_size=font_size).set_fill(color, opacity)


class ZevPlate(FontPlate):
    """第三批：標題、說明、編號、出處全部改用宙黑體。"""

    def caption(self, ink=None):
        ink = ink or self.P["ink"]
        zh = zt(self.title_zh, 34, 700, color=ink, opacity=0.95)
        en = zt(self.title_en, 17, 300, color=ink, opacity=0.7)
        block = VGroup(zh, en).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        rule = Line(LEFT, RIGHT).set_width(zh.get_width()).set_stroke(self.C(1), 1.4, 0.8)
        rule.next_to(zh, UP, buff=0.14, aligned_edge=LEFT)
        self.add(VGroup(rule, block).to_corner(DL, buff=0.45))
        cr = zt(ZEV_CREDIT, 12, 300, color=ink, opacity=0.5).to_corner(DR, buff=0.32)
        self.add(cr)
        if self.sub_tex:
            s = ftex(self.sub_tex, 26, ink, 0.85)
            s.next_to(cr, UP, buff=0.18, aligned_edge=RIGHT)
            self.add(s)
        self.add(zt(f"FONT TEST  {self.plate:02d}", 13, 300, color=ink, opacity=0.5).to_corner(UR, buff=0.38))


# ---------------------------------------------------------------- 第四批：宙黑體＋combkit 的產生器
def _rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


class ZevCanvas:
    """鋪滿畫面的 RGBA 點陣（3840 × 2160），一次蓋上千個宙黑體字（PIL 直接設定可變字型的 wght／wdth／IDSP，任何字都行，
    不必子集化），也可以畫線與多邊形；最後 mob() 變成一張 ImageMobject。座標都是場景座標，h 是字的 em 高度（畫面單位）。"""
    W, H = 3840, 2160

    def __init__(self):
        from PIL import Image
        self.im = Image.new("RGBA", (self.W, self.H), (0, 0, 0, 0))
        self.k = self.W / FW
        self.n = 0

    def px(self, x, y):
        return self.W / 2 + x * self.k, self.H / 2 - y * self.k

    def text(self, s, x, y, h, color, alpha=1.0, wght=400, wdth=100, idsp=0, v="N", angle=0.0):
        """字串 s 的中心（anchor "mm"）放在 (x, y)；angle 是逆時針的角度（度）。"""
        from PIL import Image, ImageDraw
        size = max(4, int(round(h * self.k)))
        f = FF._zev_pil(v, size, int(round(wght)), int(round(wdth)), int(round(idsp)))
        l, t, r, b = f.getbbox(s, anchor="mm")
        if r <= l or b <= t:
            return
        hw, hh = max(-l, r) + 2, max(-t, b) + 2
        m = Image.new("L", (2 * hw, 2 * hh), 0)
        ImageDraw.Draw(m).text((hw, hh), s, font=f, fill=255, anchor="mm")
        if angle:
            m = m.rotate(angle, resample=Image.BICUBIC, expand=True)
        self._paste(m, x, y, color, alpha)

    def _paste(self, m, x, y, color, alpha):
        from PIL import Image
        X, Y = self.px(x, y)
        w, h = m.size
        x0, y0 = int(round(X - w / 2)), int(round(Y - h / 2))
        a0, b0 = max(0, -x0), max(0, -y0)
        a1, b1 = min(w, self.W - x0), min(h, self.H - y0)
        if a1 <= a0 or b1 <= b0:
            return
        m = m.crop((a0, b0, a1, b1))
        if alpha < 1:
            m = m.point([int(v * alpha + 0.5) for v in range(256)])
        patch = Image.new("RGBA", m.size, _rgb(color) + (0,))
        patch.putalpha(m)
        self.im.alpha_composite(patch, (x0 + a0, y0 + b0))
        self.n += 1

    def shapes(self, fn, alpha=1.0, ss=2):
        """fn(draw, P, k)：在 ss 倍大的透明圖層上用不透明的顏色畫（P(x, y) 把場景座標變成圖層像素，k = 每單位幾像素），
        縮回原大小（反鋸齒）後整層乘上 alpha 再疊上去。同一層裡重疊的部分不會變深。"""
        from PIL import Image, ImageDraw
        W, H, k = self.W * ss, self.H * ss, self.k * ss
        layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
        fn(ImageDraw.Draw(layer), lambda x, y: (W / 2 + x * k, H / 2 - y * k), k)
        if ss > 1:
            layer = layer.resize((self.W, self.H), Image.LANCZOS)
        if alpha < 1:
            r, g, b, a = layer.split()
            layer = Image.merge("RGBA", (r, g, b, a.point([int(v * alpha + 0.5) for v in range(256)])))
        self.im.alpha_composite(layer)

    def mob(self, name):
        return image_mob(self.im, FH, name).move_to(ORIGIN)
