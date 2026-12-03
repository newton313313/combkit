"""
combkit.draw.plate_mix —— 把現成圖片（頭像、線稿）塞進數學物件裡的零件（1.233.0；Pillow＋numpy，畫向量的部分用 ManimGL）。
整理自 wojak 計畫的 plates2.py（第 11–30 張範例圖）。圖片加工的基本工具（rgba、cached、duotone、face_tile）在 sprite_kit。

    圖片 → 圖片（PIL）   disc_face（圓形裁切的頭像）、mosaic（一格一張圖的拼貼）、packed_discs（每個圓放一張圖，例如 Apollonius 墊片）、
                         cells_image（格子點陣＋格線）、glow_rgba（黑底的發光圖 → 透明底）
    圖片 → 數字          lineart_points（線稿 → 點雲，最遠點取樣）、tone_grid（線稿 → 每格的深淺）
    圖片 → 字            word_fill、word_outline（sil_text：字填滿剪影、字沿外輪廓）、weight_portrait（ZevCanvas：字重跟著深淺）
    ManimGL              pil_mob、braid_mob（辮子，下股在交叉點切開）、ring_tracks（環上的軌跡，繞回起點時斷開）、
                         perm_layout（4 階排列多面體的平面座標與深度）、simplex（三角形單體的三個頂點）

做的時候學到的：
  - 圓形裁切的臉：把圖放大到比圓略大、頂端對齊（disc_face 的 fit=1.12、top=0.07），讓圓把胸口的平底切掉；
    縮小放在圓的正中間會看到一條白色橫邊。
  - 很粗的底色線（寬度 30 以上）在這台電腦的 ManimGL 畫出來位置會偏，不能拿來「墊在上股底下切開下股」。
    braid_mob 直接把下股在交叉點前後各去掉幾個點。
  - 環形道路（週期座標）的時空圖：位置繞回起點的地方要把折線斷開（ring_tracks），不然會多一條橫過整張圖的線。
  - 線稿取點雲算持續同調：pers_forms.persistence(P, rmax, maxdim) 的 maxdim 要給 2 才有 H₁ 的條碼（要有三角形才知道哪個圈被填掉）。
  - 線稿縮成小格子時線會被平均掉：先做最小值濾波（tone_grid、word_fill 的 min_filter）把線加粗，再縮。
  - attractor3d.render 回傳 (圖, 亮度尺度) 兩個值；單一組起點的 Thomas 點雲很稀疏，先 symmetrize(P, inversion=True)、gain 調到 5。
    它的圖是黑底，要疊在有漸層的背景上先用 glow_rgba 轉成透明底，不然看得到方形的邊。
  - 上千個字的圖（weight_portrait 約 15 秒）用 sprite_kit.cached 存起來，重算別的東西時不必重做。
  - 一張圖上有圖、有字、有公式時，最常出的錯是互相疊到：每張都縮成小圖實際看過，再調位置；說明文字寧可短。
  - 同一個場景裡 Tex 的進度訊息會和檔名印在同一行；用 grep 過濾輸出時不要把那一行濾掉。

用法：python -m combkit.draw.plate_mix   只跑自我測試（不產生檔案）
"""
import math

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

from combkit.draw.sprite_kit import *  # noqa: F401,F403  （manimlib 與 art_kit 的名稱、rgba、cached、duotone、face_tile）
from combkit.draw.sprite_kit import cached


def _rgb(h):
    return tuple(int(round(v)) for v in hexrgb(h))


# ---------------------------------------------------------------- 圖片 → 圖片（PIL）
def disc_face(img, d, bg, fit=1.12, top=0.07):
    """直徑 d 像素的圓形頭像：底色 bg，圖放大到 fit·d（比圓略大）、頂端在 top·d，胸口的平底讓圓切掉。回傳 d×d 的 RGBA。"""
    im = img.convert("RGBA")
    s = fit * d / max(im.size)
    im = im.resize((max(1, round(im.width * s)), max(1, round(im.height * s))), Image.LANCZOS)
    tile = Image.new("RGBA", (d, d), bg)
    tile.alpha_composite(im, ((d - im.width) // 2, max(0, round(top * d))))
    mask = Image.new("L", (2 * d, 2 * d), 0)
    ImageDraw.Draw(mask).ellipse([1, 1, 2 * d - 2, 2 * d - 2], fill=255)
    tile.putalpha(mask.resize((d, d), Image.LANCZOS))
    return tile


def mosaic(tile_at, rows, cols, cell, gap=0, bg="#121214"):
    """rows×cols 的拼貼：tile_at(i, j) 回傳 cell×cell 的 PIL 圖（例如 sprite_kit.face_tile）。格子之間與外圈留 gap 像素。"""
    img = Image.new("RGBA", (cols * cell + (cols + 1) * gap, rows * cell + (rows + 1) * gap), bg)
    for i in range(rows):
        for j in range(cols):
            img.alpha_composite(tile_at(i, j).convert("RGBA"), (gap + j * (cell + gap), gap + i * (cell + gap)))
    return img


def packed_discs(C, kind, faces, cols, size=2160, min_r=13, outer="#17171B", margin=0.985):
    """C：(N, 3) 的圓 (k, kx, ky)（曲率與曲率乘圓心，gasket_forms.gasket 的格式；k < 0 的是外圓）。kind[i] 決定第 i 個圓
    用 faces、cols 的第幾個。半徑 ≥ min_r 像素的圓放頭像（disc_face），更小的只塗底色。回傳 size×size 的 RGBA。"""
    n, S = size, size / 2 * margin
    img = Image.new("RGBA", (n, n), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    d.ellipse([n / 2 - S, n / 2 - S, n / 2 + S, n / 2 + S], fill=outer)
    C = np.asarray(C, float)
    for i in np.argsort(C[:, 0]):
        k, kx, ky = C[i]
        if k <= 0:
            continue
        r, cx, cy = S / k, n / 2 + S * kx / k, n / 2 - S * ky / k
        g = int(kind[i]) % len(faces)
        if r >= min_r:
            t = disc_face(faces[g], int(2 * r) - 2, cols[g])
            img.alpha_composite(t, (int(cx - t.width / 2), int(cy - t.height / 2)))
        else:
            d.ellipse([cx - r + 0.6, cy - r + 0.6, cx + r - 0.6, cy + r - 0.6], fill=cols[g])
    return img


def cells_image(rgb, cell=24, line=None, width=2):
    """(H, W, 3) 的格子顏色 → 每格 cell 像素的圖（最近鄰放大）；line 給顏色就畫格線。"""
    rgb = np.asarray(rgb).astype(np.uint8)
    im = Image.fromarray(rgb).resize((rgb.shape[1] * cell, rgb.shape[0] * cell), Image.NEAREST)
    if line is not None:
        d = ImageDraw.Draw(im)
        col = _rgb(line) if isinstance(line, str) else tuple(line)
        for x in range(0, im.width, cell):
            d.line([x, 0, x, im.height], fill=col, width=width)
        for y in range(0, im.height, cell):
            d.line([0, y, im.width, y], fill=col, width=width)
    return im


def glow_rgba(img, a_gain=1.6, v_gain=1.8):
    """黑底的發光圖（浮點 (H, W, 3)，0–1，例如 attractor3d.render 的第一個回傳值）→ 透明底的 RGBA：亮的地方不透明。"""
    img = np.clip(np.asarray(img, float), 0, 1)
    m = img.max(axis=2, keepdims=True)
    rgb = np.clip(img / np.maximum(m, 1e-6) * np.clip(m * v_gain, 0, 1) ** 0.5, 0, 1)
    a = np.clip(m * a_gain, 0, 1)
    return Image.fromarray((np.dstack([rgb, a[..., 0]]) * 255).astype(np.uint8), "RGBA")


# ---------------------------------------------------------------- 圖片 → 數字
def lineart_points(img, n=240, dark=90, pool=6000, seed=0):
    """線稿上的 n 個點：不透明而且亮度 < dark 的像素隨機取 pool 個，再做最遠點取樣（pers_forms.maxmin）。
    回傳 (n, 2)：中心在原點、圖高 = 2、y 朝上。"""
    from combkit import pers_forms as PF
    a = np.asarray(img.convert("RGBA")).astype(float)
    ys, xs = np.nonzero((a[..., 3] > 128) & (a[..., :3].mean(axis=2) < dark))
    P = np.c_[xs, -ys] / a.shape[0] * 2.0
    P = P[rng(seed).permutation(len(P))[:pool]]
    return PF.maxmin(P - P.mean(0), min(n, len(P)))


def tone_grid(img, cols, rows, frac=0.92, shift=0, min_filter=5):
    """線稿 → rows×cols 的 (深淺 D ∈ [0, 1]，覆蓋率 M ∈ [0, 1])。人物高度佔 frac·rows 格、貼底、水平置中再右移 shift 格。
    先做最小值濾波（把線加粗）再縮小，不然線會被平均掉。"""
    a = np.asarray(img.convert("RGBA")).astype(float)
    lum = Image.fromarray(a[..., :3].mean(axis=2).astype(np.uint8))
    if min_filter > 1:
        lum = lum.filter(ImageFilter.MinFilter(min_filter))
    hgt = max(1, int(rows * frac))
    wid = max(1, min(cols, round(hgt * a.shape[1] / a.shape[0])))
    L = np.asarray(lum.resize((wid, hgt), Image.BOX), float) / 255
    A = np.asarray(Image.fromarray(a[..., 3].astype(np.uint8)).resize((wid, hgt), Image.BOX), float) / 255
    D, M = np.zeros((rows, cols)), np.zeros((rows, cols))
    j0 = int(np.clip((cols - wid) // 2 + shift, 0, cols - wid))
    D[rows - hgt:, j0:j0 + wid] = (1 - L) * (A > 0.5)
    M[rows - hgt:, j0:j0 + wid] = A
    return D, M


# ---------------------------------------------------------------- 圖片 → 字（要有源樣明體／宙黑體）
def word_fill(canvas, img, words, box, cell=22, dark="#111111", light="#BBBBBB", thresh=150, min_filter=11):
    """在 canvas（PIL RGB）的 box=(x0, y0, x1, y1) 裡，用 words 的字填滿 img 的剪影：線稿深的地方用粗體 dark，其他用 light。
    回傳蓋了幾個字。字型與排字用 sil_text（源樣明體）。"""
    from combkit import sil_text as ST
    a = np.asarray(img.convert("RGBA")).astype(float)
    alpha = a[..., 3] / 255
    lum = np.asarray(Image.fromarray(a[..., :3].mean(axis=2).astype(np.uint8)).filter(ImageFilter.MinFilter(min_filter)), float)
    cells, c = ST.fill_cells(alpha, box, cell)
    s, ox, oy, _ = ST.fit_box(alpha, box)
    chars, _ = ST.stream(words)
    dk, lt = _rgb(dark), _rgb(light)
    for k, (x, y) in enumerate(cells):
        i, j = int(np.clip((y - oy) / s, 0, a.shape[0] - 1)), int(np.clip((x - ox) / s, 0, a.shape[1] - 1))
        d = lum[i, j] < thresh
        ST.put(canvas, chars[k % len(chars)], x, y, c * 0.98, dk if d else lt, w="B" if d else "R")
    return len(cells)


def word_outline(canvas, img, words, box, step=25, size=24, color="#AA1122"):
    """在 canvas 的 box 裡，把 words 的字沿 img 的外輪廓一個接一個排（字跟著切線轉）。回傳蓋了幾個字。"""
    from combkit import sil_text as ST
    alpha = np.asarray(img.convert("RGBA")).astype(float)[..., 3] / 255
    chars, _ = ST.stream(words)
    k, col = 0, _rgb(color)
    for C in ST.contour_path(alpha, box, step):
        for x, y, ang in C:
            ST.put(canvas, chars[k % len(chars)], x, y, size, col, angle=-ang, w="B")
            k += 1
    return k


def weight_portrait(D, M, line, ink, out_alpha=0.13, gamma=0.5):
    """字重畫像：每格一個宙黑體字（line 循環），字重 100–900 與不透明度跟著深淺 D；人物外面（M ≤ 0.5）用最細、很淡的字。
    回傳鋪滿 16:9 畫面的 3840×2160 RGBA（font_art.ZevCanvas 的圖）。六千格約 15 秒，記得用 cached 存起來。"""
    from combkit.draw import font_art as FA
    rows, cols = D.shape
    cv = FA.ZevCanvas()
    cw, ch = FW / cols, FH / rows
    for i in range(rows):
        for j in range(cols):
            inside = M[i, j] > 0.5
            wg = 100 + 100 * int(round(8 * D[i, j] ** gamma)) if inside else 100
            cv.text(line[(i * 3 + j) % len(line)], -FW / 2 + (j + 0.5) * cw, FH / 2 - (i + 0.5) * ch, ch * 0.92, ink,
                    alpha=(0.42 + 0.58 * D[i, j] ** gamma) if inside else out_alpha, wght=wg)
    return cv.im


# ---------------------------------------------------------------- ManimGL
def pil_mob(name, make, height, *deps, folder=None, prefix=""):
    """make() 回傳 PIL 圖 → 用 sprite_kit.cached 存檔 → ImageMobject（高度 height）。deps 變了才重做。"""
    return ImageMobject(cached(name, make, *deps, folder=folder, prefix=prefix)).set_height(height)


def braid_pieces(word, cut=3, m=48):
    """辮子 word（±i 表示 σᵢ^±1）每一股每一欄的折線片段：回傳 ([(第幾股, (k, 2) 的版面座標 (x, y))…], 欄數 T, 排列)。
    下股（z < 0）在交叉點前後各去掉 cut 個點，所以一個交叉多出一段。"""
    from combkit import braid_forms as BF
    strands, T = BF.open_strands(list(word), m=m)
    out = []
    for k, S in enumerate(strands):
        for t in range(T):
            seg = S[max(0, t * m):1 + (t + 1) * m]
            pts = seg[:, :2]
            if seg[:, 2].mean() < -0.2:
                c = len(pts) // 2
                out += [(k, pts[:c - cut]), (k, pts[c + cut + 1:])]
            else:
                out.append((k, pts))
    return out, T, BF.perm(list(word))


def braid_mob(word, X, Y, colors, width=15.0, cut=3, m=48):
    """辮子的 VGroup：X(x)、Y(y) 把版面座標（x ∈ [0, T]、y = 1…n）換成畫面座標；第 k 股用 colors[k]。回傳 (VGroup, 欄數 T, 排列)。"""
    pieces, T, pm = braid_pieces(word, cut, m)
    g = VGroup(*[path(np.c_[X(p[:, 0]), Y(p[:, 1])], colors[k % len(colors)], width) for k, p in pieces])
    return g, T, pm


def ring_segments(x, L):
    """週期座標的一條軌跡 x（已取模到 [0, L)）：在繞回起點的地方（相鄰兩點差超過 L/2）斷開，回傳每一段的索引陣列。"""
    cut = np.nonzero(np.abs(np.diff(x)) > L / 2)[0] + 1
    return [s for s in np.split(np.arange(len(x)), cut) if len(s) > 1]


def ring_tracks(t, x, L, TX, PX, colors, width=1.5, opacity=0.85):
    """環上的時空圖：t (T,)、x (T, n)（會自己取模）；TX(t)、PX(s) 換成畫面座標。回傳 VGroup（每段一條折線）。"""
    x = np.mod(np.asarray(x, float), L)
    g = VGroup()
    for i in range(x.shape[1]):
        for seg in ring_segments(x[:, i], L):
            g.add(path(np.c_[TX(t[seg]), PX(x[seg, i])], colors[i % len(colors)], width, opacity=opacity))
    return g


PERM4_BASIS = np.array([[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]], float) / np.sqrt([[2], [6], [12]])


def perm_layout(yaw=34.0, pitch=-25.0, c=(0.0, 0.0), s=1.0):
    """4 階排列多面體（24 個頂點在 ℝ⁴ 的超平面 Σx = 10 上）投影到平面。回傳 dict：V（24 個排列）、xy（(24, 2) 畫面座標）、
    depth（0 最遠、1 最近）、edges（36 對頂點編號，依深度由遠到近）。頂點 v 的 v[i] 是第 i 個東西排第幾。"""
    from combkit import perm_hedron as PH
    V = PH.vertices(4)
    P3 = (np.array(V, float) - 2.5) @ PERM4_BASIS.T
    a, b = math.radians(yaw), math.radians(pitch)
    Ry = np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(b), -math.sin(b)], [0, math.sin(b), math.cos(b)]])
    Q = P3 @ (Rx @ Ry).T
    depth = (Q[:, 2] - Q[:, 2].min()) / np.ptp(Q[:, 2])
    idx = {v: i for i, v in enumerate(V)}
    edges = sorted(((idx[u], idx[v]) for u, v in PH.edges(4)), key=lambda e: depth[e[0]] + depth[e[1]])
    return dict(V=V, xy=Q[:, :2] * s + np.asarray(c, float)[:2], depth=depth, edges=edges)


def simplex(c=(0.0, 0.0), s=1.0):
    """正三角形單體的三個頂點（上、右下、左下），(3, 2)。重心座標 x（Σ = 1）的畫面位置是 x @ V。"""
    return np.array([[0, 1], [math.sqrt(3) / 2, -0.5], [-math.sqrt(3) / 2, -0.5]]) * s + np.asarray(c, float)


def check():
    from combkit import gasket_forms as GF
    from combkit.draw.storm_fx import demo_face
    face = demo_face(200)
    t = np.asarray(disc_face(face, 100, "#336699"))
    assert t.shape == (100, 100, 4) and t[0, 0, 3] == 0 and t[50, 50, 3] == 255 and t[2, 50, 3] > 0     # 角落透明、圓內不透明
    m = mosaic(lambda i, j: Image.new("RGBA", (10, 10), (25 * i, 25 * j, 0, 255)), 3, 4, 10, gap=2, bg="#000000")
    assert m.size == (4 * 10 + 5 * 2, 3 * 10 + 4 * 2) and m.getpixel((2 + 12 * 3 + 5, 2 + 12 * 2 + 5))[:2] == (50, 75) and m.getpixel((0, 0))[:3] == (0, 0, 0)
    C, gen = GF.gasket(GF.root_config((-1, 2, 2, 3)), 40)
    g = np.asarray(packed_discs(C, gen, [face], ["#AA8844"], size=400))
    assert g.shape == (400, 400, 4) and g[0, 0, 3] == 0 and g[200, 200, 3] == 255
    ci = cells_image(np.zeros((3, 5, 3)) + 200, cell=8, line="#000000", width=1)
    assert ci.size == (40, 24) and ci.getpixel((0, 4)) == (0, 0, 0) and ci.getpixel((4, 4)) == (200, 200, 200)
    f = np.zeros((4, 4, 3))
    f[1, 1] = (0.5, 0.25, 0.0)
    ga = np.asarray(glow_rgba(f))
    assert ga[0, 0, 3] == 0 and ga[1, 1, 3] == int(0.5 * 1.6 * 255) and ga[1, 1, 0] > ga[1, 1, 1] > ga[1, 1, 2] == 0
    P = lineart_points(face, 60, dark=120)
    assert P.shape == (60, 2) and np.abs(P).max() <= 2.0 and len({tuple(p) for p in P}) == 60
    D, M = tone_grid(face, 40, 24)
    assert D.shape == M.shape == (24, 40) and 0 <= D.min() and D.max() <= 1 and M[:1].max() == 0 and M[-1].max() > 0.5 and D[M <= 0.5].max() == 0
    pieces, T, pm = braid_pieces((1, -2, 1, -2, 1))
    assert T == 5 and pm == [1, 3, 2] and len(pieces) == 3 * 5 + 5              # 每股每欄一段，五個交叉各多一段
    assert all(len(p) > 1 for _, p in pieces)
    x = np.mod(np.linspace(0, 25, 51), 10.0)
    segs = ring_segments(x, 10.0)
    assert len(segs) == 3 and sum(len(s) for s in segs) == 51
    lay = perm_layout(s=1.5)
    assert len(lay["V"]) == 24 and len(lay["edges"]) == 36 and lay["xy"].shape == (24, 2)
    assert abs(lay["depth"].min()) < 1e-12 and abs(lay["depth"].max() - 1) < 1e-12
    assert np.allclose(PERM4_BASIS @ PERM4_BASIS.T, np.eye(3)) and np.allclose(PERM4_BASIS.sum(axis=1), 0)
    d2 = [np.sum((lay["xy"][i] - lay["xy"][j]) ** 2) for i, j in lay["edges"]]
    assert max(d2) <= 2 * 1.5 ** 2 + 1e-9                                       # 邊長 √2，投影只會變短
    V = simplex((1, 2), 3.0)
    assert np.allclose(V.mean(0), [1, 2]) and np.allclose(np.linalg.norm(V - V.mean(0), axis=1), 3.0)
    assert np.allclose(np.array([1 / 3, 1 / 3, 1 / 3]) @ V, [1, 2])
    print("plate_mix check: disc_face、mosaic、packed_discs、cells_image、glow_rgba、lineart_points、tone_grid、braid_pieces、ring_segments、perm_layout、simplex  OK")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
