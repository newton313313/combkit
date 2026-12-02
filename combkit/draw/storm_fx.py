"""
combkit.draw.storm_fx —— 「閃電＋發光眼睛」的哏圖合成（1.232.0；numpy＋Pillow，不需要 ManimGL）。
整理自 wojak 計畫的 meme67.py（四張「6 7」哏圖）。

    光       blur、screen、bloom（灰階亮線 → 幾種半徑的高斯模糊染色，中心留白）
    背景     clouds（多層雜訊的雲）
    閃電     polyline（中點位移法的折線）、bolt（主幹加分岔）、bolt_layer（畫成灰階圖）
    字       text_masks（Impact 粗體，往右斜，回傳字本身與加粗的外框兩張遮罩）
    量位置   measure_grid（在圖上畫 5% 一格的座標線，用來讀出眼睛位置）
    成品     storm_portrait（一張透明底的人像 → 整張哏圖）
    示範     demo_face（自己畫的一顆頭；範例不用任何外來素材）

顏色一律是 0..1 的 (r, g, b)。座標：畫面是像素；眼睛位置是「佔人像寬、高的比例」。

做的時候學到的：
  - 光暈要用高斯模糊疊，ManimGL 的三層描邊做不出這種光，所以這個模組是純合成。
  - 用 screen 混色（1 − (1 − a)(1 − b)）疊光，不會像相加那樣一下就爆白。
  - 雲要「被閃電照亮」：雲的亮度乘上閃電圖的大半徑模糊，背景才不會像貼上去的。
  - 人像先壓暗、染上環境色，再沿著透明度的邊緣加輪廓光，才會像站在那個場景裡。
  - 眼睛位置沒有辦法自動找，用 measure_grid 輸出一張帶座標線的圖，看圖讀數。
  - 字放在臉的下方；會蓋到嘴的話把 text_y 調大、text_size 調小。

用法：python -m combkit.draw.storm_fx   只跑自我測試（不產生檔案）
"""
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

IMPACT = Path(r"C:\Windows\Fonts\impact.ttf")

# 四組配色（sky 是雲的暗部與亮部）
LOOKS = {
    "violet": dict(sky=((0.03, 0.03, 0.10), (0.30, 0.26, 0.52)), bolt=(0.72, 0.68, 1.00), rim=(0.70, 0.75, 1.00),
                   tint=(0.70, 0.74, 0.95), eye_col=(0.80, 0.85, 1.00)),
    "blue_orange": dict(sky=((0.00, 0.03, 0.12), (0.05, 0.25, 0.60)), bolt=(0.25, 0.65, 1.00), rim=(1.00, 0.55, 0.12),
                        tint=(1.00, 0.72, 0.62), eye_col=(0.25, 0.70, 1.00)),
    "volt": dict(sky=((0.02, 0.07, 0.07), (0.10, 0.42, 0.36)), bolt=(1.00, 0.92, 0.35), rim=(1.00, 0.90, 0.40),
                 tint=(0.80, 0.90, 0.82), eye_col=(1.00, 0.93, 0.45)),
    "red": dict(sky=((0.04, 0.00, 0.01), (0.42, 0.05, 0.06)), bolt=(1.00, 0.25, 0.20), rim=(1.00, 0.20, 0.15),
                tint=(0.95, 0.70, 0.68), eye_col=(1.00, 0.15, 0.10)),
}


# ---------------------------------------------------------------- 光
def _f(im):
    return np.asarray(im, dtype=np.float32) / 255


def blur(a, r):
    """a 是 0..1 的二維陣列；回傳高斯模糊後的陣列。"""
    return _f(Image.fromarray(np.uint8(np.clip(a, 0, 1) * 255)).filter(ImageFilter.GaussianBlur(r)))


def screen(img, add):
    """screen 混色：把 add 的光疊到 img 上。"""
    return 1 - (1 - img) * (1 - np.clip(add, 0, 1))


def bloom(layer, col, gains=((4, 1.2), (14, 1.5), (45, 1.6)), core=1.0):
    """灰階亮線 → 有顏色的光：gains 是 (模糊半徑, 增益)，染上 col；core 是中心留白的強度。"""
    g = sum(k * blur(layer, r) for r, k in gains)
    return np.clip(g[..., None] * np.array(col, dtype=np.float32) + core * layer[..., None], 0, 1)


def clouds(rng, w, h, cells=((270, 0.50), (135, 0.25), (60, 0.15), (25, 0.10))):
    """多層雜訊的雲，0..1。cells 是 (格子大小, 權重)。"""
    a = np.zeros((h, w), dtype=np.float32)
    for cell, wgt in cells:
        n = rng.random((h // cell + 2, w // cell + 2))
        a += wgt * _f(Image.fromarray(np.uint8(n * 255)).resize((w, h), Image.BICUBIC))
    return (a - a.min()) / (a.max() - a.min())


# ---------------------------------------------------------------- 閃電
def polyline(rng, a, b, rough=0.20, n=7):
    """從 a 到 b 的折線：每次把每一段的中點往垂直方向推（中點位移法），做 n 次，共 2**n + 1 個點。"""
    pts = [np.array(a, dtype=float), np.array(b, dtype=float)]
    for _ in range(n):
        new = [pts[0]]
        for p, q in zip(pts[:-1], pts[1:]):
            d = q - p
            new += [(p + q) / 2 + np.array([-d[1], d[0]]) * rng.normal() * rough, q]
        pts = new
        rough *= 0.80
    return pts


def bolt(rng, a, b, level=0, out=None, max_level=3):
    """一道閃電：主幹加分岔。回傳 [(點列, 層級), ...]，層級越大越細越暗。座標單位不限（像素或 ManimGL 單位都可以）。"""
    out = [] if out is None else out
    pts = polyline(rng, a, b)
    out.append((pts, level))
    if level < max_level:
        for _ in range(int(rng.integers(1, max_level + 1 - level))):
            i = int(rng.integers(len(pts) // 6, len(pts) * 5 // 6))
            ang = rng.choice([-1, 1]) * rng.uniform(0.3, 0.9)
            d = (np.array(b, dtype=float) - pts[i]) * rng.uniform(0.45, 0.85)
            c, s = math.cos(ang), math.sin(ang)
            bolt(rng, pts[i], pts[i] + np.array([c * d[0] - s * d[1], s * d[0] + c * d[1]]), level + 1, out, max_level)
    return out


def bolt_layer(bolts, w, h, width=7.0):
    """把 bolt() 的結果畫成 0..1 的灰階圖（之後交給 bloom）。"""
    im = Image.new("L", (w, h), 0)
    d = ImageDraw.Draw(im)
    for pts, level in sorted(bolts, key=lambda t: -t[1]):
        d.line([tuple(p) for p in pts], fill=int(255 * 0.72 ** level), width=max(1, round(width * 0.5 ** level)), joint="curve")
    return _f(im)


# ---------------------------------------------------------------- 字與量位置
def _font(font, size):
    p = Path(font or IMPACT)
    return ImageFont.truetype(str(p), size) if p.exists() else ImageFont.load_default()


def text_masks(text, size, y, w, h, font=None, shear=0.18):
    """一行置中的字，中心在畫面高度的 y（0..1）。回傳 (字, 外框) 兩張 0..1 的遮罩；shear > 0 往右斜。"""
    f = _font(font, size)
    fill = Image.new("L", (w, h), 0)
    d = ImageDraw.Draw(fill)
    x0, y0, x1, y1 = d.textbbox((0, 0), text, font=f)
    pos = ((w - (x1 - x0)) / 2 - x0, y * h - (y1 - y0) / 2 - y0)
    edge = fill.copy()
    d.text(pos, text, font=f, fill=255)
    ImageDraw.Draw(edge).text(pos, text, font=f, fill=255, stroke_width=max(6, size // 22))
    aff = (1, shear, -shear * y * h, 0, 1, 0)
    return [_f(m.transform((w, h), Image.AFFINE, aff, Image.BICUBIC)) for m in (fill, edge)]


def measure_grid(img, out=None, height=760, bg=(90, 120, 90)):
    """在圖上每 5% 畫一條座標線並標數字，用來讀出眼睛的位置（比例）。回傳 PIL 圖；給 out 就存檔。"""
    im = img.convert("RGBA")
    base = Image.new("RGBA", im.size, bg + (255,))
    base.alpha_composite(im)
    base = base.resize((round(im.width * height / im.height), height), Image.LANCZOS).convert("RGB")
    d = ImageDraw.Draw(base)
    for k in range(1, 20):
        x, y = base.width * k / 20, base.height * k / 20
        c = (255, 255, 0) if k % 2 == 0 else (0, 255, 255)
        d.line([(x, 0), (x, base.height)], fill=c, width=1)
        d.line([(0, y), (base.width, y)], fill=c, width=1)
        d.text((x + 2, 2), str(k * 5), fill=(255, 255, 255))
        d.text((2, y + 2), str(k * 5), fill=(255, 255, 255))
    if out:
        base.save(out)
    return base


def demo_face(size=600):
    """示範用的一顆頭（白底黑線、透明背景）；眼睛在 DEMO_EYES。"""
    s = 4
    n = size * s
    im = Image.new("RGBA", (n, n), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    k = n / 100
    ink, skin, lw = (20, 20, 24, 255), (245, 245, 240, 255), round(1.4 * k)
    d.rectangle([32 * k, 70 * k, 68 * k, 101 * k], fill=skin, outline=ink, width=lw)          # 脖子
    d.ellipse([18 * k, 8 * k, 82 * k, 84 * k], fill=skin, outline=ink, width=lw)              # 頭
    for cx in (38, 62):
        d.ellipse([(cx - 5) * k, 39 * k, (cx + 5) * k, 46 * k], fill=ink)                     # 眼睛
        d.line([(cx - 8) * k, 32 * k, (cx + 8) * k, 30 * k], fill=ink, width=lw)              # 眉毛
    d.line([50 * k, 46 * k, 46 * k, 58 * k, 52 * k, 59 * k], fill=ink, width=lw, joint="curve")   # 鼻子
    d.arc([38 * k, 58 * k, 64 * k, 74 * k], 200, 340, fill=ink, width=lw)                     # 嘴（往下彎）
    return im.resize((size, size), Image.LANCZOS)


DEMO_EYES = ((0.38, 0.425), (0.62, 0.425))


# ---------------------------------------------------------------- 成品
def storm_portrait(img, eyes, size=(1080, 1350), height=None, cx=0.5, seed=0, look="violet",
                   sky=None, bolt_col=None, rim=None, tint=None, eye_col=None, eye_r=(0.04, 0.025),
                   lasers=None, ember=None, text=None, text_y=0.845, text_size=310, font=None,
                   n_back=6, n_front=2, shade=0.80):
    """
    一張透明底的人像 → 閃電背景、發光眼睛的哏圖（PIL 圖，RGB）。

    img      PIL 圖（任何模式；會轉 RGBA）。人像貼齊畫面底部。
    eyes     ((fx, fy), ...)：每隻眼睛佔人像寬、高的比例（用 measure_grid 讀）。
    height   人像縮放後的高度（像素）；預設是畫面高的 0.9。cx：人像寬度的哪個比例對準畫面正中央。
    look     LOOKS 的名字；sky、bolt_col、rim、tint、eye_col 可以個別蓋掉。
    eye_r    眼睛光斑的半徑（佔人像寬、高的比例）。
    lasers   每隻眼睛一個角度（度；0 往右、負的往上），畫出往外射的光束。
    ember    (fx, fy)：一顆橘色的小火光（例如菸頭）。
    text     下方的大字；text_y 是字中心的高度比例。
    模糊半徑、線寬是照 1080 寬的畫面定的（固定像素）；要小圖就先做 1080 寬再縮。
    """
    w, h = size
    lk = dict(LOOKS[look])
    for key, val in (("sky", sky), ("bolt", bolt_col), ("rim", rim), ("tint", tint), ("eye_col", eye_col)):
        if val is not None:
            lk[key] = val
    rng = np.random.default_rng(seed)
    col, lo, hi = (np.array(c, dtype=np.float32) for c in (lk["bolt"], *lk["sky"]))
    rim_c = np.array(lk["rim"], dtype=np.float32)

    ch = img.convert("RGBA")
    height = height or round(0.9 * h)
    ch = ch.resize((round(ch.width * height / ch.height), height), Image.LANCZOS)
    ox, oy = round(w / 2 - cx * ch.width), h - ch.height
    full = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    full.paste(ch, (ox, oy))
    rgb, alpha = _f(full)[..., :3], _f(full)[..., 3]
    pos = lambda fx, fy: (ox + fx * ch.width, oy + fy * ch.height)   # noqa: E731
    eye_xy = [pos(*e) for e in eyes]

    def disc(cx_, cy_, rx, ry, val=255):
        m = Image.new("L", (w, h), 0)
        ImageDraw.Draw(m).ellipse([cx_ - rx, cy_ - ry, cx_ + rx, cy_ + ry], fill=val)
        return _f(m)

    # 背景的雲與後面的閃電
    back = []
    for _ in range(n_back):
        x = rng.uniform(0.05, 0.95) * w
        bolt(rng, (x, -30), (x + rng.uniform(-0.45, 0.45) * w, rng.uniform(0.55, 1.05) * h), out=back)
    bl = bolt_layer(back, w, h)
    cl = clouds(rng, w, h)
    ramp = np.linspace(1.0, 0.45, h, dtype=np.float32)[:, None]
    out = lo + (hi - lo) * (cl ** 1.6 * ramp)[..., None]
    out = screen(out, (cl * blur(bl, 110) * 5.0)[..., None] * col)       # 雲被閃電照亮
    out = screen(out, bloom(bl, col))

    # 人像：背後的光、壓暗染色、輪廓光
    out = screen(out, (blur(alpha, 38) * 0.55)[..., None] * rim_c)
    out = out * (1 - alpha[..., None]) + rgb * np.array(lk["tint"], dtype=np.float32) * shade * alpha[..., None]
    inner = _f(Image.fromarray(np.uint8(alpha * 255)).filter(ImageFilter.MinFilter(21)))
    out = screen(out, (np.clip(alpha - blur(inner, 7), 0, 1) * alpha * 0.85)[..., None] * rim_c)

    # 前面的閃電（橫過人像）
    front = []
    for _ in range(n_front):
        a = (rng.choice([-30, w + 30]), rng.uniform(0.05, 0.5) * h)
        bolt(rng, a, (w - a[0] + rng.uniform(-200, 200), rng.uniform(0.45, 0.95) * h), out=front)
    if front:
        out = screen(out, 0.8 * bloom(bolt_layer(front, w, h, 5.0), col))

    # 眼睛：光斑、大光暈、一道橫向的鏡頭光
    ecol = lk["eye_col"]
    rx, ry = eye_r[0] * ch.width, eye_r[1] * ch.height
    em = np.zeros((h, w), dtype=np.float32)
    flare = Image.new("L", (w, h), 0)
    df = ImageDraw.Draw(flare)
    for ex, ey in eye_xy:
        em = np.maximum(em, disc(ex, ey, rx, ry))
        df.line([(ex - 9 * rx, ey), (ex + 9 * rx, ey)], fill=200, width=max(2, round(ry / 3)))
    out = screen(out, bloom(blur(em, 2.5), ecol, gains=((10, 1.4), (35, 2.2), (95, 3.0))))
    out = screen(out, bloom(blur(_f(flare), 3), ecol, gains=((10, 1.5), (30, 1.5)), core=0.6))
    if lasers:
        lm = Image.new("L", (w, h), 0)
        dl = ImageDraw.Draw(lm)
        for (ex, ey), deg in zip(eye_xy, lasers):
            t = math.radians(deg)
            far = 2.5 * max(w, h)
            dl.line([(ex, ey), (ex + far * math.cos(t), ey + far * math.sin(t))], fill=255, width=max(2, round(ry * 0.9)))
        out = screen(out, bloom(blur(_f(lm), 3), ecol, gains=((12, 1.5), (40, 2.0), (100, 2.0))))
    if ember:
        ex, ey = pos(*ember)
        out = screen(out, bloom(disc(ex, ey, 7, 7), (1.0, 0.5, 0.1), gains=((8, 1.5), (30, 2.0))))

    # 字：外框壓暗 → 光暈 → 由白過渡到閃電的顏色
    if text:
        fill, edge = text_masks(text, text_size, text_y, w, h, font)
        out = out * (1 - 0.92 * edge[..., None])
        out = screen(out, bloom(fill, col, gains=((10, 1.0), (40, 1.4)), core=0.0))
        t = np.clip((np.arange(h, dtype=np.float32)[:, None] / h - (text_y - 0.16)) / 0.32, 0, 1)
        tcol = (1 - t)[..., None] * np.ones(3, dtype=np.float32) + t[..., None] * (0.55 + 0.45 * col)
        out = out * (1 - fill[..., None]) + tcol * fill[..., None]

    return finish(out, rng)


def finish(img, rng, chroma=3, vignette=0.30, grain=0.018):
    """收尾：紅藍錯開 chroma 像素、暗角、顆粒。img 是 0..1 的 (h, w, 3)；回傳 PIL 圖。"""
    h, w = img.shape[:2]
    img = np.stack([np.roll(img[..., 0], chroma, axis=1), img[..., 1], np.roll(img[..., 2], -chroma, axis=1)], axis=-1)
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float32)
    r2 = ((xx - w / 2) / (w / 2)) ** 2 + ((yy - h / 2) / (h / 2)) ** 2
    img = img * (1 - vignette * np.clip(r2, 0, 2))[..., None]
    img = img + rng.normal(0, grain, (h, w, 1)).astype(np.float32)
    return Image.fromarray(np.uint8(np.clip(img, 0, 1) * 255))


def check():
    rng = np.random.default_rng(1)
    pts = polyline(rng, (0, 0), (100, 0), n=5)
    assert len(pts) == 2 ** 5 + 1 and np.allclose(pts[0], (0, 0)) and np.allclose(pts[-1], (100, 0))
    bs = bolt(rng, (0, 0), (0, 100))
    assert bs[0][1] == 0 and max(lv for _, lv in bs) <= 3 and len(bs) >= 2
    a = np.zeros((40, 40), dtype=np.float32)
    a[20, 20] = 1
    assert blur(a, 3).max() < 0.2 and abs(blur(a, 3).sum() - 1) < 0.35       # 模糊把亮度攤開（8 位元量化有誤差）
    assert np.allclose(screen(np.full((2, 2, 3), 0.5), np.full((2, 2, 3), 0.5)), 0.75)
    c = clouds(rng, 64, 48)
    assert c.shape == (48, 64) and c.min() == 0 and c.max() == 1
    face = demo_face(200)
    al = np.asarray(face)[..., 3]
    assert all(al[round(fy * 200), round(fx * 200)] == 255 for fx, fy in DEMO_EYES) and al[2, 2] == 0
    im = storm_portrait(face, DEMO_EYES, size=(216, 270), seed=3, text="6 7", text_size=60, lasers=(200, -20), ember=(0.6, 0.7))
    px = np.asarray(im).astype(float)
    assert im.size == (216, 270) and im.mode == "RGB"
    ex, ey = 108 + (DEMO_EYES[0][0] - 0.5) * 243, 270 - 243 + DEMO_EYES[0][1] * 243
    assert px[round(ey), round(ex)].mean() > px.mean() + 40                  # 眼睛比整張圖亮
    assert measure_grid(face, height=100).size == (100, 100)
    print(f"storm_fx check: 折線 {len(pts)} 點、閃電 {len(bs)} 段、哏圖 {im.size[0]}x{im.size[1]} 眼睛亮度 {px[round(ey), round(ex)].mean():.0f}  OK")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
