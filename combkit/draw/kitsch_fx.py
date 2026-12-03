"""
combkit.draw.kitsch_fx —— 「糟糕設計」模板：文字藝術師立體字、過多的描邊與發光、星星邊框、泡泡、閃光（1.234.0）。
核心只用 numpy＋scipy＋Pillow；要放進 ManimGL 場景時用 Kitsch.mobs()（每個字一張圖，可以各自做動畫）。

樣式參考使用者 2026-12-03 給的五張網路哏圖（黃底星星框、藍底蕾絲鐵鍊、橘底水分子、紫底彩球、白底分格的臉）。
這裡只取做法（配色、字的處理、裝飾的種類），字、圖案與簽名都是自己的。

    字        word（字 → 遮罩：拉長壓扁、斜體、直排）、style（遮罩 → 彩色圖：漸層、浮雕、多層描邊、立體擠出、發光、陰影）、
              rotate、arch（拱形）、glitch（橫條錯位）、strike（劃掉＋手寫改正）
    背景      halftone_bg（網點）、moire_bg（同心圓網紋）、panel_bg（白底黑粗線分格）
    裝飾      star、sphere、molecule、bubble、sparkle、cylinder、scatter（把小圖隨機撒在畫面上）、
              star_border、lace_border、chain
    模板      Kitsch（背景＋一層一層的圖）；tpl_star、tpl_lace、tpl_molecule、tpl_balls、tpl_rollcall、TEMPLATES
    ManimGL   Kitsch.mobs(height, folder) → (背景, {名稱: ImageMobject})，位置和 flatten() 的圖一致

「糟糕」的規則（照著做就會像）：
  1. 一張圖至少四種字的處理法，而且互相不搭：一行深度很誇張的立體字、一行斜體加兩層描邊加發光、一行金屬浮雕、一行硬拉長的字。
  2. 字要大到互相壓到、超出邊界一點；行與行不對齊，各自歪一點。
  3. 顏色用全飽和的互補色（黃底配藍字、藍底配紅字、紫底配螢光綠）。
  4. 背景不能空：網點或網紋，上面再撒泡泡、閃光、星星，裝飾要壓在字上。
  5. 硬拉長（sx 0.5 或 sy 1.8）比換字型更有效；立體字的側面用深淺相間的條紋。

做的時候學到的：
  - 描邊和發光都從同一張「到字的距離」圖（scipy 的 distance_transform_edt）算，一次算完；不要用很大的 MaxFilter，慢。
  - 立體擠出：把剪影沿斜方向一格一格平移，由遠到近疊；每個像素記「最靠前的是第幾層」，側面的條紋就照層數上色。
  - 浮雕：把字的遮罩模糊當高度，取梯度和光的方向內積，正的加亮、負的壓暗。
  - 每個字是獨立的一層（Kitsch.put），所以同一份模板可以直接輸出成圖，也可以在 ManimGL 裡一個字一個字彈出來。
  - from manimlib import * 會帶進一個叫 OUT 的向量；輸出資料夾的變數不要叫 OUT。
  - 方形的圖放進 16:9 的場景（解析度 1920×1080、海報置中）；直接給 1080×1080 的解析度，畫面會被橫向壓扁。
  - 微軟正黑體沒有 ∈、∉ 這類符號（會印成方框）；模板的預設字只用中文和英數。

用法：python -m combkit.draw.kitsch_fx   只跑自我測試（不產生檔案）
"""
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont
from scipy import ndimage

# ---------------------------------------------------------------- 字型
_SYS = Path(r"C:\Windows\Fonts")
_USER = Path.home() / "AppData" / "Local" / "Microsoft" / "Windows" / "Fonts"
FONTS = {                                                    # 名稱 → [(檔名, ttc 裡第幾個), ...]，由前往後找第一個存在的
    "hei": [("msjhbd.ttc", 0), ("msjh.ttc", 0)],             # 粗黑體
    "ming": [("GenYoMin2-H.ttc", 1), ("mingliub.ttc", 0), ("mingliu.ttc", 0)],   # 特粗明體（源樣明體 TC）
    "kai": [("kaiu.ttf", 0)],                                # 標楷體
    "impact": [("impact.ttf", 0)],
    "cooper": [("COOPBL.TTF", 0), ("ariblk.ttf", 0)],
    "black": [("ariblk.ttf", 0)],
    "script": [("BRUSHSCI.TTF", 0), ("comicz.ttf", 0)],
}


def font(name, size):
    """FONTS 裡的名稱（或字型檔路徑）→ PIL 字型；都找不到就用 Pillow 內建字型（沒有中文）。"""
    for fn, idx in FONTS.get(name, [(name, 0)]):
        for folder in (_USER, _SYS, Path(".")):
            p = folder / fn
            if p.exists():
                return ImageFont.truetype(str(p), int(size), index=idx)
    return ImageFont.load_default()


def rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float)


# ---------------------------------------------------------------- 字 → 遮罩
def word(text, size=220, font_name="hei", sx=1.0, sy=1.0, shear=0.0, vertical=False, gap=0.0):
    """字 → 緊貼邊界的遮罩（PIL "L"）。sx、sy：寬高各拉幾倍；shear > 0 往右斜；vertical：直排；gap：字距（字高的倍數）。"""
    f = font(font_name, size)
    cells = []
    for ch in (text if (vertical or gap) else [text]):
        x0, y0, x1, y1 = f.getbbox(ch)
        m = Image.new("L", (max(1, x1 - x0) + 4, max(1, y1 - y0) + 4), 0)
        ImageDraw.Draw(m).text((2 - x0, 2 - y0), ch, font=f, fill=255)
        cells.append(m)
    g = int(gap * size)
    if vertical:
        W, H = max(c.width for c in cells), sum(c.height for c in cells) + g * (len(cells) - 1)
        m, y = Image.new("L", (W, H), 0), 0
        for c in cells:
            m.paste(c, ((W - c.width) // 2, y))
            y += c.height + g
    else:
        W, H = sum(c.width for c in cells) + g * (len(cells) - 1), max(c.height for c in cells)
        m, x = Image.new("L", (W, H), 0), 0
        for c in cells:
            m.paste(c, (x, H - c.height))
            x += c.width + g
    if sx != 1.0 or sy != 1.0:
        m = m.resize((max(1, round(m.width * sx)), max(1, round(m.height * sy))), Image.LANCZOS)
    if shear:
        ex = int(abs(shear) * m.height) + 2
        m = m.transform((m.width + ex, m.height), Image.AFFINE, (1, shear, -shear * m.height if shear > 0 else 0, 0, 1, 0), Image.BICUBIC)
    box = m.getbbox()
    return m.crop(box) if box else m


def _over(dst, a_dst, col, a):
    """把顏色 col（3,）或 (H,W,3) 以透明度 a 疊到 (dst, a_dst) 上（直通 alpha）。"""
    a = a[..., None]
    out_a = a + a_dst[..., None] * (1 - a)
    dst[:] = np.where(out_a > 1e-6, (col * a + dst * a_dst[..., None] * (1 - a)) / np.maximum(out_a, 1e-6), dst)
    a_dst[:] = out_a[..., 0]


def extrude_index(sil, n, dx, dy):
    """剪影 sil（0..1）沿 (dx, dy) 一格一格平移 n 次。回傳 (側面的透明度, 每個像素最靠前的是第幾層 1..n，沒有就是 0)。"""
    u = np.array([dx, dy], float)
    u /= max(abs(u).max(), 1e-9)
    alpha, idx = np.zeros_like(sil), np.zeros(sil.shape, int)
    for k in range(n, 0, -1):
        s = ndimage.shift(sil, (round(k * u[1]), round(k * u[0])), order=0, mode="constant")
        alpha = np.maximum(alpha, s)
        idx[s > 0.5] = k
    return alpha, idx


def style(mask, fill="#FFFFFF", grad=None, bevel=0.0, outline=(), extrude=None, glow=None, shadow=None):
    """
    遮罩 → 彩色 RGBA 圖（四周自動留邊）。由下往上疊：發光、陰影、立體側面、描邊（外到內）、字。
      fill     字的顏色；grad=[色, 色, ...] 時改成由上到下的漸層
      bevel    浮雕強度（0 不做；1.0 是明顯的金屬感）
      outline  [(寬度, 顏色), ...]，由內到外
      extrude  dict(n=深度像素, dx, dy=方向, color, color2=None, stripe=6)：側面在 color 與 color2 之間每 stripe 層換一次
      glow     (半徑, 顏色, 強度)
      shadow   (dx, dy, 模糊半徑, 顏色, 透明度)
    """
    ex = extrude or {}
    n = int(ex.get("n", 0))
    ow = sum(w for w, _ in outline)
    pad = int(ow + n + (glow[0] * 2.5 if glow else 0) + (max(abs(shadow[0]), abs(shadow[1])) + shadow[2] * 2 if shadow else 0)) + 6
    A = np.pad(np.asarray(mask, float) / 255, pad)
    H, W = A.shape
    dist = ndimage.distance_transform_edt(A < 0.5)                    # 到字的距離（字裡面是 0）
    rgbc, alpha = np.zeros((H, W, 3)), np.zeros((H, W))
    sil = np.clip(ow - dist + 0.5, 0, 1) if ow else A                 # 含描邊的剪影
    sil = np.maximum(sil, A)
    if glow:
        r, col, gain = glow
        _over(rgbc, alpha, rgb(col), np.clip(gain * np.exp(-np.maximum(dist - ow, 0) / r), 0, 1) * (dist < ow + 4 * r))
    if shadow:
        dx, dy, br, col, al = shadow
        s = ndimage.shift(sil, (dy, dx), order=1, mode="constant")
        _over(rgbc, alpha, rgb(col), al * (ndimage.gaussian_filter(s, br) if br else s))
    if n:
        sa, idx = extrude_index(sil, n, ex.get("dx", 1), ex.get("dy", 1))
        c1, c2 = rgb(ex.get("color", "#333333")), rgb(ex.get("color2") or ex.get("color", "#333333"))
        t = ((idx // max(1, int(ex.get("stripe", 6)))) % 2)[..., None]
        shade = (1 - 0.35 * idx / n)[..., None]                       # 越後面越暗
        _over(rgbc, alpha, (c1 * (1 - t) + c2 * t) * shade, sa)
    acc = ow
    for w, col in reversed(list(outline)):                            # 外到內
        _over(rgbc, alpha, rgb(col), np.clip(acc - dist + 0.5, 0, 1))
        acc -= w
    if grad:
        rows = np.where(A.max(axis=1) > 0.5)[0]
        t = np.clip((np.arange(H) - rows[0]) / max(1, rows[-1] - rows[0]), 0, 1) * (len(grad) - 1)
        i = np.minimum(t.astype(int), len(grad) - 2)
        cols = np.array([rgb(c) for c in grad])
        fc = (cols[i] * (1 - (t - i))[:, None] + cols[i + 1] * (t - i)[:, None])[:, None, :] * np.ones((1, W, 1))
    else:
        fc = rgb(fill) * np.ones((H, W, 3))
    if bevel:
        r = max(2.0, 0.02 * min(mask.size))
        h = ndimage.gaussian_filter(A, r)
        gy, gx = np.gradient(h)
        light = (gx * 0.6 + gy * 0.8) * r * 3.2 * bevel              # 光從左上來
        fc = np.clip(fc + 255 * np.clip(light, -0.6, 0.9)[..., None], 0, 255)
    _over(rgbc, alpha, fc, A)
    out = np.dstack([rgbc, alpha * 255]).round().clip(0, 255).astype(np.uint8)
    return Image.fromarray(out, "RGBA")


def rotate(img, deg):
    return img.rotate(deg, Image.BICUBIC, expand=True)


def arch(img, bend=0.25):
    """拱形字：每一直行往下移 bend·高·(x 到中心的距離)²；bend < 0 往上拱。"""
    a = np.asarray(img)
    H, W = a.shape[:2]
    d = (abs(bend) * H * ((np.arange(W) - W / 2) / (W / 2)) ** 2).round().astype(int)
    ext = int(d.max())
    out = np.zeros((H + ext, W, a.shape[2]), a.dtype)
    for x in range(W):
        y = d[x] if bend > 0 else ext - d[x]
        out[y:y + H, x] = a[:, x]
    return Image.fromarray(out, img.mode)


def glitch(img, rng, bands=4, shift=0.18):
    """把圖切成幾條橫帶，各自左右錯開（最多 shift·寬）。"""
    a = np.asarray(img)
    H, W = a.shape[:2]
    m = int(shift * W) + 1
    out = np.zeros((H, W + 2 * m, a.shape[2]), a.dtype)
    cuts = [0] + sorted(rng.choice(np.arange(1, H), size=min(bands - 1, H - 1), replace=False).tolist()) + [H]
    for y0, y1 in zip(cuts[:-1], cuts[1:]):
        s = int(rng.integers(-m, m + 1))
        out[y0:y1, m + s:m + s + W] = a[y0:y1]
    return Image.fromarray(out, img.mode)


def strike(img, color="#E01010", note="-100", note_size=None):
    """在圖上劃一條斜線，右上角寫一行手寫的改正（note）。回傳加大後的圖。"""
    ns = note_size or img.height // 2
    f = font("script", ns)
    x0, y0, x1, y1 = f.getbbox(note)
    out = Image.new("RGBA", (img.width + ns, img.height + ns), (0, 0, 0, 0))
    out.alpha_composite(img, (ns // 2, ns))
    d = ImageDraw.Draw(out)
    c = tuple(int(v) for v in rgb(color)) + (255,)
    d.line([(ns // 4, ns + img.height * 0.18), (out.width - ns // 4, ns + img.height * 0.95)], fill=c, width=max(3, img.height // 30))
    d.text((out.width // 2 - (x1 - x0) // 2 - x0, -y0 + 2), note, font=f, fill=c)
    d.line([(out.width // 2 - (x1 - x0) // 2 - ns // 4, ns * 0.85), (out.width // 2 - (x1 - x0) // 2, ns * 0.45)], fill=c, width=max(3, img.height // 40))
    return out


# ---------------------------------------------------------------- 背景
def halftone_bg(size, c1="#F7C62F", c2="#F2A81D", pitch=22, r=0.30, glow="#FFF3A0"):
    """網點背景：底色 c1、交錯排列的點 c2（半徑 r·pitch），中間用 glow 打亮。"""
    W, H = size
    y, x = np.mgrid[0:H, 0:W].astype(float)
    row = np.floor(y / pitch)
    u, v = (x + (row % 2) * pitch / 2) % pitch - pitch / 2, y % pitch - pitch / 2
    dot = np.clip(r * pitch - np.hypot(u, v) + 0.5, 0, 1)[..., None]
    rr = np.hypot((x - W / 2) / W, (y - H / 2) / H)[..., None]
    img = (rgb(c1) * (1 - dot) + rgb(c2) * dot) * (1 - 0.0 * rr)
    img = img + (rgb(glow) - img) * np.clip(0.75 - 2.2 * rr, 0, 1) * 0.6
    return Image.fromarray(img.clip(0, 255).astype(np.uint8), "RGB").convert("RGBA")


def moire_bg(size, c1="#F58A1F", c2="#FFD24A", ring=11.0, grid=7.0, centers=((0.5, 0.5),)):
    """同心圓網紋：幾組同心圓和一張斜格子相乘再取正負，看起來像指紋又像舊印刷的網紋。"""
    W, H = size
    y, x = np.mgrid[0:H, 0:W].astype(float)
    v = np.zeros((H, W))
    for cx, cy in centers:
        v += np.sin(np.hypot(x - cx * W, y - cy * H) * 2 * math.pi / ring)
    v = v / len(centers) + 0.9 * np.sin((x + y) * math.pi / grid) * np.sin((x - y) * math.pi / grid)
    t = np.clip(v * 3 + 0.5, 0, 1)[..., None]
    rr = np.hypot((x - W / 2) / W, (y - H / 2) / H)[..., None]
    img = rgb(c1) * (1 - t * (0.35 + 0.5 * np.clip(1 - 1.8 * rr, 0, 1))) + rgb(c2) * t * (0.35 + 0.5 * np.clip(1 - 1.8 * rr, 0, 1))
    return Image.fromarray(img.clip(0, 255).astype(np.uint8), "RGB").convert("RGBA")


def panel_bg(size, bars=((0.0, 0.5, 1.0, 0.5), (0.52, 0.0, 0.52, 0.5)), width=0.03, bg="#FFFFFF", ink="#000000"):
    """白底、黑色粗線分格。bars 是 (x0, y0, x1, y1)（0..1）的線段；width 是線寬（畫面寬的倍數）。"""
    W, H = size
    img = Image.new("RGBA", size, bg)
    d = ImageDraw.Draw(img)
    for x0, y0, x1, y1 in bars:
        d.line([(x0 * W, y0 * H), (x1 * W, y1 * H)], fill=ink, width=int(width * W))
    return img


# ---------------------------------------------------------------- 裝飾（每個都回傳透明底的小圖）
def _disc(d):
    y, x = (np.mgrid[0:d, 0:d] + 0.5 - d / 2) / (d / 2)
    return x, y, np.hypot(x, y)


def star(d=80, fill="#FFFFFF", edge="#F59A1B", points=5, inner=0.42):
    """d×d 的星星，白色加外框。"""
    s = 4
    img = Image.new("RGBA", (d * s, d * s), (0, 0, 0, 0))
    c, R = d * s / 2, d * s / 2 * 0.9
    pts = [(c + (R if k % 2 == 0 else R * inner) * math.sin(k * math.pi / points), c - (R if k % 2 == 0 else R * inner) * math.cos(k * math.pi / points))
           for k in range(2 * points)]
    ImageDraw.Draw(img).polygon(pts, fill=fill, outline=edge, width=max(2, d * s // 22))
    return img.resize((d, d), Image.LANCZOS)


def sphere(d=200, color="#E8101C", spec=0.9):
    """打了光的球（1990 年代 3D 軟體的那種）。"""
    x, y, r = _disc(d)
    z = np.sqrt(np.clip(1 - r * r, 0, 1))
    lam = np.clip(-0.45 * x - 0.55 * y + 0.70 * z, 0, 1)
    hl = np.exp(-((x + 0.36) ** 2 + (y + 0.42) ** 2) / 0.035) * spec
    c = rgb(color) * (0.25 + 0.85 * lam)[..., None] + 255 * hl[..., None]
    a = np.clip((1 - r) * d / 2 + 0.5, 0, 1) * 255
    return Image.fromarray(np.dstack([c.clip(0, 255), a]).astype(np.uint8), "RGBA")


def molecule(d=260, big="#E8101C", small="#F2F2F2", angle=104.5, turn=0.0):
    """水分子：一顆大球加兩顆小球，夾角 angle 度；turn 是整個轉幾度。"""
    img = Image.new("RGBA", (d, d), (0, 0, 0, 0))
    R, r = 0.30 * d, 0.19 * d
    for sgn in (-1, 1):
        th = math.radians(90 + turn + sgn * angle / 2)
        img.alpha_composite(sphere(int(2 * r), small, 0.5), (int(d / 2 + (R + 0.45 * r) * math.cos(th) - r), int(d / 2 + (R + 0.45 * r) * math.sin(th) - r)))
    img.alpha_composite(sphere(int(2 * R), big), (int(d / 2 - R), int(d / 2 - R)))
    return img


def bubble(d=200, tint="#FFFFFF"):
    """半透明的肥皂泡：邊緣亮、中間幾乎透明、左上一個亮點。"""
    x, y, r = _disc(d)
    a = (0.10 + 0.55 * np.clip(r, 0, 1) ** 6 + 0.9 * np.exp(-((x + 0.45) ** 2 + (y + 0.45) ** 2) / 0.02)) * np.clip((1 - r) * d / 2 + 0.5, 0, 1)
    c = rgb(tint) * np.ones((d, d, 3))
    return Image.fromarray(np.dstack([c, a.clip(0, 1) * 255]).astype(np.uint8), "RGBA")


def sparkle(d=160, color="#FFFFFF"):
    """四角的閃光。"""
    x, y, r = _disc(d)
    a = np.maximum(np.exp(-abs(x) * 3.2 - abs(y) * 42), np.exp(-abs(y) * 3.2 - abs(x) * 42)) + np.exp(-r * r / 0.012)
    c = rgb(color) * np.ones((d, d, 3))
    return Image.fromarray(np.dstack([c, (a * (r < 1)).clip(0, 1) * 255]).astype(np.uint8), "RGBA")


def cylinder(w=200, h=260, color="#F07818", ink="#7A3C08"):
    """橘色圓柱（向量畫法：橢圓頂、矩形身、粗外框）。"""
    s = 3
    img = Image.new("RGBA", (w * s, h * s), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    e, lw = int(0.22 * w * s), max(3, w * s // 40)
    d.ellipse([lw, h * s - e - lw, w * s - lw, h * s - lw], fill=color, outline=ink, width=lw)
    d.rectangle([lw, e // 2 + lw, w * s - lw, h * s - e // 2 - lw], fill=color)
    d.line([(lw, e // 2 + lw), (lw, h * s - e // 2 - lw)], fill=ink, width=lw)
    d.line([(w * s - lw, e // 2 + lw), (w * s - lw, h * s - e // 2 - lw)], fill=ink, width=lw)
    d.ellipse([lw, lw, w * s - lw, e + lw], fill=color, outline=ink, width=lw)
    return img.resize((w, h), Image.LANCZOS)


def scatter(size, rng, make, n, smin, smax, margin=0.0, alpha=1.0):
    """透明底的一層：n 個 make(邊長) 的小圖隨機撒在 size 的畫面上，邊長在 smin..smax（像素）。"""
    W, H = size
    layer = Image.new("RGBA", size, (0, 0, 0, 0))
    for _ in range(n):
        d = int(rng.uniform(smin, smax))
        im = make(d)
        if alpha < 1:
            im.putalpha(im.getchannel("A").point(lambda v: int(v * alpha)))
        x = int(rng.uniform(margin * W, (1 - margin) * W) - im.width / 2)
        y = int(rng.uniform(margin * H, (1 - margin) * H) - im.height / 2)
        layer.alpha_composite(im, (max(-im.width + 1, x), max(-im.height + 1, y)))
    return layer


def _put_clip(layer, im, x, y):
    """alpha_composite 不接受負座標；這裡自己裁。"""
    x, y = int(x), int(y)
    box = (max(0, -x), max(0, -y), min(im.width, layer.width - x), min(im.height, layer.height - y))
    if box[2] > box[0] and box[3] > box[1]:
        layer.alpha_composite(im.crop(box), (max(0, x), max(0, y)))


def star_border(size, d=70, fill="#FFFFFF", edge="#F59A1B", inset=0.035, wobble=0.012, seed=0):
    """沿四邊排一圈星星（位置和角度各抖一點）。"""
    W, H = size
    rng = np.random.default_rng(seed)
    layer = Image.new("RGBA", size, (0, 0, 0, 0))
    nx, ny = max(2, round(W / (1.45 * d))), max(2, round(H / (1.45 * d)))
    pts = [(inset * W + (1 - 2 * inset) * W * k / nx, inset * H) for k in range(nx)] + [((1 - inset) * W, inset * H + (1 - 2 * inset) * H * k / ny) for k in range(ny)]
    pts += [((1 - inset) * W - (1 - 2 * inset) * W * k / nx, (1 - inset) * H) for k in range(nx)] + [(inset * W, (1 - inset) * H - (1 - 2 * inset) * H * k / ny) for k in range(ny)]
    for x, y in pts:
        s = rotate(star(int(d * rng.uniform(0.8, 1.15)), fill, edge), rng.uniform(-25, 25))
        _put_clip(layer, s, x + rng.normal(0, wobble * W) - s.width / 2, y + rng.normal(0, wobble * H) - s.height / 2)
    return layer


def lace_border(size, band=0.05, color="#DDE6F2", ink="#9FB0C8"):
    """蕾絲花邊：四邊一條淺色帶，內緣是一排半圓，帶子上打一排小洞。"""
    W, H = size
    b = int(band * W)
    layer = Image.new("RGBA", size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    c, k = tuple(int(v) for v in rgb(color)) + (255,), tuple(int(v) for v in rgb(ink)) + (255,)
    for box in ((0, 0, W, b), (0, H - b, W, H), (0, 0, b, H), (W - b, 0, W, H)):
        d.rectangle(box, fill=c)
    r = b * 0.55
    for i in range(int(W / (2 * r)) + 2):
        x = i * 2 * r
        for yy in (b, H - b):
            d.ellipse([x - r, yy - r, x + r, yy + r], fill=c, outline=k)
        for xx in (b, W - b):
            d.ellipse([xx - r, x - r, xx + r, x + r], fill=c, outline=k)
    h = b * 0.16
    for i in range(int(W / (4 * h)) + 2):
        x = i * 4 * h + 2 * h
        for yy in (b * 0.45, H - b * 0.45):
            d.ellipse([x - h, yy - h, x + h, yy + h], fill=(0, 0, 0, 0), outline=k)
        for xx in (b * 0.45, W - b * 0.45):
            d.ellipse([xx - h, x - h, xx + h, x + h], fill=(0, 0, 0, 0), outline=k)
    return layer


def chain(size, a, b, link=46, color="#C9CDD4", ink="#5B6068"):
    """從 a 到 b（像素座標）的一條鐵鍊：橢圓環一正一側交替。"""
    layer = Image.new("RGBA", size, (0, 0, 0, 0))
    a, b = np.array(a, float), np.array(b, float)
    L = np.linalg.norm(b - a)
    n = max(1, int(L / (0.72 * link)))
    ang = -math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
    for i in range(n + 1):
        w, h = (link, int(link * 0.55)) if i % 2 == 0 else (link, int(link * 0.22))
        el = Image.new("RGBA", (w * 3, h * 3 + 6), (0, 0, 0, 0))
        d = ImageDraw.Draw(el)
        lw = max(3, link * 3 // 9)
        d.ellipse([2, 2, w * 3 - 2, h * 3 + 2], outline=ink, width=lw)
        d.ellipse([5, 5, w * 3 - 5, h * 3 - 1], outline=color, width=max(2, lw - 6))
        el = rotate(el.resize((w, h + 2), Image.LANCZOS), ang)
        p = a + (b - a) * i / n
        _put_clip(layer, el, p[0] - el.width / 2, p[1] - el.height / 2)
    return layer


# ---------------------------------------------------------------- 模板
class Kitsch:
    """一張圖＝背景＋一層一層的圖。put 的 (cx, cy) 是中心位置，用畫面寬高的倍數（0..1，可以超出一點）。"""

    def __init__(self, bg):
        self.bg = bg.convert("RGBA")
        self.size = self.bg.size
        self.layers = []                                         # (名稱, 圖, 左上角 x, 左上角 y)

    def put(self, name, img, cx=0.5, cy=0.5, deg=0.0):
        if deg:
            img = rotate(img, deg)
        self.layers.append((name, img, int(cx * self.size[0] - img.width / 2), int(cy * self.size[1] - img.height / 2)))
        return self

    def full(self, name, layer):
        """整張畫面大小的一層（裝飾）。"""
        self.layers.append((name, layer, 0, 0))
        return self

    def names(self):
        return [n for n, *_ in self.layers]

    def flatten(self):
        out = self.bg.copy()
        for _, im, x, y in self.layers:
            _put_clip(out, im, x, y)
        return out.convert("RGB")

    def mobs(self, height=8.0, folder=None, prefix="kitsch_", center=(0.0, 0.0, 0.0)):
        """→ (背景的 ImageMobject, {名稱: ImageMobject})；整張圖高 height，中心在 center。每一層存成 folder 裡的一張 PNG。"""
        from manimlib import ImageMobject                      # 用到才 import
        folder = Path(folder) if folder else Path.cwd() / "_artcache"
        folder.mkdir(exist_ok=True)
        W, H = self.size
        u = height / H
        c = np.array(center, float)

        def mob(name, im, x, y):
            p = folder / f"{prefix}{name}.png"
            im.save(p)
            return ImageMobject(str(p)).set_height(im.height * u).move_to(c + np.array([(x + im.width / 2 - W / 2) * u, (H / 2 - y - im.height / 2) * u, 0]))

        return mob("bg", self.bg, 0, 0), {n: mob(n, im, x, y) for n, im, x, y in self.layers}


def tpl_star(lines=("今天也要", "好好微分"), size=1440, seed=1):
    """黃色網點、星星邊框、泡泡；上面一行藍色立體黑體，下面一行銅色浮雕明體。"""
    S, rng = size, np.random.default_rng(seed)
    k = Kitsch(halftone_bg((S, S)))
    k.full("disc", scatter((S, S), np.random.default_rng(0), lambda d: sphere(d, "#F2A20C", 0.25), 1, 0.62 * S, 0.62 * S, 0.5, 0.75))
    k.full("stars", star_border((S, S), d=int(0.062 * S), seed=seed))
    k.full("bubbles_back", scatter((S, S), rng, bubble, 9, 0.10 * S, 0.34 * S))
    top = style(word(lines[0], 0.27 * S, "hei", sx=0.82, sy=1.25, shear=0.10), fill="#5566DD", bevel=0.5,
                outline=[(0.006 * S, "#E8ECFF"), (0.006 * S, "#232B6B")], extrude=dict(n=int(0.022 * S), dx=-1, dy=1, color="#1B2156", color2="#2D3890", stripe=5))
    k.put("top", top, 0.50, 0.33, deg=-3)
    bot = style(word(lines[1], 0.24 * S, "ming", sx=0.80, sy=1.35), grad=["#FFE9D2", "#E58A5C", "#B8563A", "#F3B28E"], bevel=1.0,
                extrude=dict(n=int(0.016 * S), dx=1, dy=1, color="#8E3F27", color2="#B7634A", stripe=4), shadow=(8, 10, 6, "#7A4A10", 0.45))
    k.put("bottom", bot, 0.50, 0.74, deg=2)
    k.full("sparkles", scatter((S, S), rng, sparkle, 12, 0.07 * S, 0.20 * S))
    return k


def tpl_lace(lines=("我是", "交換環的", "理想", "（真子集）", "Q.E.D."), size=1440, seed=2):
    """藍底網紋、蕾絲花邊、四角鐵鍊；綠色深立體字、紅色斜體加黃邊加發光、藍色大字、括號小字、拱形英文。"""
    S, rng = size, np.random.default_rng(seed)
    k = Kitsch(moire_bg((S, S), "#1565E0", "#4FB3FF", ring=9.0, grid=6.0, centers=((0.3, 0.6), (0.75, 0.3))))
    k.full("bubbles_back", scatter((S, S), rng, bubble, 8, 0.08 * S, 0.28 * S))
    a = style(word(lines[0], 0.30 * S, "hei", sx=1.0, sy=1.15), fill="#7FD87A", outline=[(0.004 * S, "#3E7A3A")],
              extrude=dict(n=int(0.10 * S), dx=0.25, dy=1, color="#2A3D1E", color2="#5C7A44", stripe=7))
    k.put("a", a, 0.31, 0.30, deg=2)
    note = style(word(lines[3], 0.075 * S, "kai", sx=0.75, sy=1.5), fill="#FFFFFF", outline=[(0.004 * S, "#101010")])
    k.put("note", note, 0.77, 0.16, deg=-8)
    b = style(word(lines[1], 0.24 * S, "hei", sx=0.85, sy=1.15, shear=0.38), fill="#FF1E1E", outline=[(0.007 * S, "#FFF200"), (0.004 * S, "#B8C400")],
              glow=(0.018 * S, "#FF2020", 1.0))
    k.put("b", b, 0.50, 0.55, deg=7)
    c = style(word(lines[2], 0.22 * S, "ming", sx=0.9, sy=1.3), fill="#4A9BDD", bevel=0.4, outline=[(0.004 * S, "#0A0A0A")], shadow=(-14, 6, 0, "#000000", 1.0))
    k.put("c", c, 0.68, 0.79)
    e = arch(style(word(lines[4], 0.085 * S, "cooper", sx=1.2), fill="#FFFFFF", outline=[(0.005 * S, "#000000")], shadow=(6, 6, 0, "#000000", 1.0)), -0.35)
    k.put("e", e, 0.30, 0.83, deg=14)
    deco = lace_border((S, S))
    for p, q in (((0, 0.18 * S), (0.2 * S, 0)), ((0.8 * S, 0), (S, 0.2 * S)), ((0, 0.8 * S), (0.2 * S, S)), ((0.82 * S, S), (S, 0.8 * S))):
        deco.alpha_composite(chain((S, S), p, q, link=int(0.034 * S)))
    k.full("lace", deco)
    k.full("sparkles", scatter((S, S), rng, sparkle, 9, 0.07 * S, 0.18 * S))
    return k


def tpl_molecule(lines=("你不要", "再", "除以零了", "在"), size=1440, seed=3, note="-100"):
    """橘色網紋、水分子、閃光；白字黑邊、紅色浮雕大字、冰藍浮雕字，旁邊一個被劃掉的錯字（lines[3]）和手寫的扣分。"""
    S, rng = size, np.random.default_rng(seed)
    k = Kitsch(moire_bg((S, S), "#F0781A", "#FFF0A0", ring=16.0, grid=9.0))
    k.full("bubbles_back", scatter((S, S), rng, bubble, 10, 0.08 * S, 0.30 * S, alpha=0.8))
    k.full("molecules", scatter((S, S), rng, lambda d: molecule(d, turn=float(rng.uniform(0, 360))), 7, 0.13 * S, 0.34 * S))
    a = style(word(lines[0], 0.27 * S, "hei", sx=0.80, sy=1.45), fill="#FFFDF5", outline=[(0.005 * S, "#111111")], shadow=(10, 8, 0, "#FFFFFF", 0.0))
    k.put("a", a, 0.63, 0.25, deg=-2)
    b = style(word(lines[1], 0.36 * S, "ming", sx=1.05, sy=1.0), fill="#F03030", bevel=1.2, outline=[(0.003 * S, "#FFB0B0")],
              extrude=dict(n=int(0.012 * S), dx=1, dy=1, color="#8A1010", stripe=99), shadow=(14, 14, 10, "#602000", 0.4))
    k.put("b", b, 0.55, 0.58)
    wrong = strike(style(word(lines[3], 0.13 * S, "ming"), fill="#111111"), note=note)
    k.put("wrong", wrong, 0.24, 0.60)
    c = style(word(lines[2], 0.21 * S, "ming", sx=0.95, sy=1.2, shear=0.12), grad=["#FFFFFF", "#BFEAF0", "#E8FBFF", "#9FD8E0"], bevel=1.0,
              extrude=dict(n=int(0.02 * S), dx=-1, dy=0.5, color="#3A3A30", color2="#6A6A58", stripe=3), shadow=(10, 12, 8, "#3A2000", 0.5))
    k.put("c", c, 0.47, 0.86, deg=3)
    k.full("sparkles", scatter((S, S), rng, sparkle, 12, 0.07 * S, 0.20 * S))
    return k


def tpl_balls(lines=("就因為你們這些人都不寫單位", "答案才會", "差一千倍", "期末了才發現"), size=1440, seed=4):
    """紫色網點、彩色大球、泡泡；硬壓扁的紅邊黑字、螢光綠斜體立體字、桃紅深立體字、白色發光直排字。"""
    S, rng = size, np.random.default_rng(seed)
    k = Kitsch(halftone_bg((S, S), "#9B5BEA", "#C9A2FF", pitch=24, r=0.16, glow="#D9C2FF"))
    balls = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    for col, cx, cy, d in (("#F4D03F", 0.13, 0.20, 0.30), ("#E74C3C", 0.33, 0.16, 0.26), ("#58D68D", 0.25, 0.42, 0.26), ("#2E4BE0", 0.10, 0.92, 0.42),
                           ("#FF5FA2", 0.88, 0.34, 0.20), ("#4FD8E8", 0.84, 0.94, 0.26)):
        _put_clip(balls, sphere(int(d * S), col, 0.5), cx * S - d * S / 2, cy * S - d * S / 2)
    k.full("balls", balls)
    k.full("bubbles_back", scatter((S, S), rng, bubble, 9, 0.08 * S, 0.26 * S))
    a = word(lines[0], 0.30 * S, "ming", sx=1.0, sy=1.0)
    a = style(a.resize((int(0.86 * S), int(0.27 * S)), Image.LANCZOS), fill="#080808", outline=[(0.004 * S, "#FF1414")], glow=(0.006 * S, "#FF1414", 0.9))
    k.put("a", a, 0.46, 0.215)
    b = style(word(lines[1], 0.19 * S, "hei", sx=0.9, sy=1.3, shear=0.36), fill="#6CFF12", outline=[(0.004 * S, "#EFFFE0")],
              extrude=dict(n=int(0.02 * S), dx=-1, dy=0.6, color="#0A0A0A", stripe=99), glow=(0.01 * S, "#FFFFFF", 0.7))
    k.put("b", b, 0.62, 0.50, deg=2)
    c = style(word(lines[2], 0.20 * S, "hei", sx=1.05, sy=1.25), fill="#FF12A8",
              extrude=dict(n=int(0.085 * S), dx=-0.45, dy=-1, color="#6E2E3E", color2="#C0566E", stripe=6))
    k.put("c", c, 0.60, 0.80, deg=-3)
    v = style(word(lines[3], 0.058 * S, "hei", vertical=True, gap=0.12), fill="#FFFFFF", glow=(0.012 * S, "#FF7AB8", 1.0))
    k.put("v", v, 0.12, 0.66, deg=7)
    k.full("sparkles", scatter((S, S), rng, sparkle, 10, 0.06 * S, 0.16 * S))
    return k


def tpl_rollcall(face, lines=("集合 S", "屬於", "不屬於", "我也算嗎"), size=(1440, 1280), seed=5, n_crowd=9):
    """白底黑粗線分三格：左上一張臉加一個詞，右上四張臉，下面一群臉各喊一聲（字大小不一、有的橫條錯位），角落一個不是臉的東西。
    face：透明底的臉（PIL 圖）；會轉成灰階。lines＝(標題, 大家喊的, 圓柱喊的, 圓柱旁的小字)。"""
    W, H = size
    rng = np.random.default_rng(seed)
    k = Kitsch(panel_bg(size))
    g = face.convert("RGBA")
    grey = Image.merge("RGBA", (*[g.convert("L")] * 3, g.getchannel("A")))

    def head(h, deg=0.0, squash=1.0):
        im = grey.resize((max(1, int(h * grey.width / grey.height * squash)), int(h)), Image.LANCZOS)
        return rotate(im, deg) if deg else im

    k.put("solo", head(0.17 * H), 0.29, 0.20)
    k.put("title", style(word(lines[0], 0.075 * H, "hei"), fill="#000000"), 0.33, 0.36)
    for i, (cx, cy, h, sq) in enumerate(((0.63, 0.19, 0.22, 1.0), (0.85, 0.03, 0.15, 1.1), (0.82, 0.34, 0.20, 1.15), (0.94, 0.33, 0.20, 1.0))):
        k.put(f"quad{i}", head(h * H, squash=sq), cx, cy)
    cells = [(0.08 + 0.74 * (i % 5) / 4 + rng.uniform(-0.04, 0.04), 0.64 + 0.24 * (i // 5) + rng.uniform(-0.03, 0.03)) for i in range(n_crowd)]
    for i, (cx, cy) in enumerate(cells):
        k.put(f"crowd{i}", head(rng.uniform(0.17, 0.23) * H, deg=float(rng.choice([0, 0, 0, 8, -12, -55])), squash=float(rng.uniform(0.9, 1.15))), cx, cy)
    for i, (cx, cy) in enumerate(cells):
        w = word(lines[1], rng.uniform(0.035, 0.075) * H, "hei", sx=float(rng.uniform(0.8, 1.3)), sy=float(rng.uniform(0.9, 1.5)))
        im = style(w, fill="#000000")
        if rng.random() < 0.55:
            im = glitch(im, rng, bands=4, shift=0.22)
        k.put(f"say{i}", im, cx + rng.uniform(0.07, 0.11), cy + rng.uniform(-0.10, 0.04))
    k.put("odd", cylinder(int(0.10 * W), int(0.14 * H)), 0.90, 0.90)
    k.put("odd_say", style(word(lines[2], 0.05 * H, "hei"), fill="#F07818"), 0.88, 0.78, deg=-6)
    k.put("odd_note", style(word(lines[3], 0.036 * H, "hei"), fill="#000000"), 0.74, 0.955)
    return k


TEMPLATES = {"star": tpl_star, "lace": tpl_lace, "molecule": tpl_molecule, "balls": tpl_balls, "rollcall": tpl_rollcall}


# ---------------------------------------------------------------- 自我測試
def check():
    rng = np.random.default_rng(0)
    box = Image.new("L", (120, 60), 0)
    ImageDraw.Draw(box).rectangle([10, 10, 109, 49], fill=255)                       # 100×40 的矩形當「字」
    # 描邊：寬度 5 的外框把剪影從 100×40 加到約 110×50（圓角）
    o = np.asarray(style(box, fill="#FF0000", outline=[(5, "#00FF00")]))
    a = o[..., 3] > 127
    ys, xs = np.where(a)
    assert (xs.max() - xs.min() + 1, ys.max() - ys.min() + 1) == (110, 50)
    assert tuple(o[o.shape[0] // 2, o.shape[1] // 2, :3]) == (255, 0, 0) and tuple(o[ys.min() + 2, o.shape[1] // 2, :3]) == (0, 255, 0)
    # 立體：沿 (1, 1) 擠 20 格，剪影往右下各多 20；最靠前的層數在 1..20，側面條紋有兩種顏色
    sil = np.pad(np.asarray(box, float) / 255, 30)
    sa, idx = extrude_index(sil, 20, 1, 1)
    ys, xs = np.where(np.maximum(sa, sil) > 0.5)
    assert (xs.max() - xs.min() + 1, ys.max() - ys.min() + 1) == (120, 60) and idx.max() == 20 and idx[sa > 0.5].min() == 1
    e = np.asarray(style(box, fill="#FFFFFF", extrude=dict(n=20, dx=1, dy=1, color="#000000", color2="#0000FF", stripe=5)))
    side = e[(e[..., 3] > 200) & (e[..., :3].sum(axis=2) < 600)]
    assert (side[:, 2] > 100).any() and (side[:, 2] < 30).any()
    # 發光：離字越遠越淡；陰影：往右下偏
    gl = np.asarray(style(box, glow=(8, "#FF00FF", 1.0)))[..., 3]
    cy = gl.shape[0] // 2
    x_edge = np.where(gl[cy] == 255)[0].max()
    assert gl[cy, x_edge + 4] > gl[cy, x_edge + 12] > gl[cy, x_edge + 20] > 0
    # 漸層與浮雕：上下顏色不同；浮雕讓左上緣比右下緣亮
    gr = np.asarray(style(box, grad=["#FF0000", "#0000FF"]))
    assert gr[18, 60, 0] > 200 and gr[gr.shape[0] - 19, 60, 2] > 200
    bv = np.asarray(style(box, fill="#808080", bevel=1.0)).astype(int)
    p = (bv.shape[0] - 40) // 2
    assert bv[p + 1, 60, :3].sum() > bv[p + 38, 60, :3].sum()
    # 斜體、拱形、錯位、劃掉的大小
    assert word("H", 100, "impact", shear=0.3).width > word("H", 100, "impact").width
    im = style(box)
    assert arch(im, 0.25).height == im.height + round(0.25 * im.height) and glitch(im, rng).height == im.height
    assert strike(im).size == (im.width + im.height // 2, im.height + im.height // 2)
    # 背景與裝飾的大小、透明度
    assert halftone_bg((200, 120)).size == moire_bg((200, 120)).size == panel_bg((200, 120)).size == (200, 120)
    for im in (star(64), sphere(64), molecule(64), bubble(64), sparkle(64)):
        a = np.asarray(im)[..., 3]
        assert im.size == (64, 64) and a[0, 0] == 0 and a.max() == 255
    assert np.asarray(sphere(64, "#FF0000"))[20, 20, 0] > np.asarray(sphere(64, "#FF0000"))[50, 50, 0]       # 左上亮、右下暗
    assert cylinder(50, 80).size == (50, 80) and np.asarray(scatter((300, 200), rng, star, 5, 20, 40))[..., 3].max() == 255
    assert np.asarray(star_border((400, 400), 30))[200, 200, 3] == 0 and np.asarray(lace_border((400, 400)))[2, 200, 3] == 255
    assert np.asarray(chain((300, 300), (20, 20), (280, 280)))[..., 3].max() > 200
    # 模板：圖層名稱、flatten 的大小、put 的中心位置
    k = Kitsch(Image.new("RGBA", (200, 100), "#000000")).put("w", Image.new("RGBA", (20, 10), "#FFFFFF"), 0.5, 0.5)
    f = np.asarray(k.flatten())
    assert f.shape == (100, 200, 3) and f[50, 100].sum() == 765 and f[40, 100].sum() == 0 and k.names() == ["w"]
    t = tpl_star(size=360)
    assert t.size == (360, 360) and {"top", "bottom", "stars", "sparkles"} <= set(t.names()) and t.flatten().size == (360, 360)
    assert set(TEMPLATES) == {"star", "lace", "molecule", "balls", "rollcall"}
    print("kitsch_fx check: style（描邊、立體、發光、漸層、浮雕）、word、arch、glitch、strike、背景三種、裝飾八種、Kitsch、tpl_star  OK")


if __name__ == "__main__":
    check()
