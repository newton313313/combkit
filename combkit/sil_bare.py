"""
sil_bare.py —— 文字剪影 GIF 的「去背版」：只留人物主體，透明背景、沒有任何介紹文字；關鍵字約兩倍、字更小。

和 sil_gif.py 一樣三版（flow 流動、rain 如雨若下、blink 關鍵字閃爍）、5 秒 100 格、無縫循環，差別：
    畫布只框住人物（高 720 px，寬依人物而定），背景透明
    格子 10 px（原本 14 px），輪廓上的字 11 px（原本 15 px）
    關鍵字用 keywords_x2.json（AM論文建議工作階段補到約兩倍的原作種子詞；檔案不在時退回 keywords.json）
    rain 版只留落在人物裡的雨
    GIF 只有「全透明／不透明」兩種：「淡」改成把顏色往調色盤的深底色調暗，字本身一律不透明；字的邊緣以 50% 覆蓋為界
輸出 ..\\wallpapers\\gif_bare\\<flow|rain|blink>\\<MyGO|AveMujica>_<團員>_<服裝>.gif ＋ < 5 MB 的 _small.gif（另存，不動原本的 gif\\）

用法（在 codes\\ 裡）：python sil_bare.py all | python sil_bare.py rain 高松燈 | python sil_bare.py（只跑 check）
"""
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from combkit import sil_text as S       # noqa: E402
from combkit import sil_gif as G        # noqa: E402

HEIGHT, PAD = 720, 8
CELL, STEP, EDGE = 10, 12, 11
OUT = S.ROOT / "wallpapers" / "gif_bare"
VERSIONS = G.VERSIONS
KW2 = HERE / "data" / "bandsil_keywords_x2.json"   # combkit 版


@lru_cache(maxsize=None)
def words_for(member):
    src = KW2 if KW2.exists() else S.KEYWORDS
    K = json.loads(src.read_text(encoding="utf-8"))
    return tuple(w for w in K[member]["words"] if all(S.glyph_ok(ch) for ch in w)), src.name


@lru_cache(maxsize=None)
def scene(member, outfit):
    f = dict((o, p) for m, o, p in S.outfits() if m == member)[outfit]
    alpha = S.load_alpha(f)
    ys, xs = np.nonzero(alpha > 0.5)
    sc = (HEIGHT - 2 * PAD) / (ys.max() + 1 - ys.min())
    w = int(math.ceil((xs.max() + 1 - xs.min()) * sc)) + 2 * PAD
    w += w % 2
    box = (PAD, PAD, w - PAD, HEIGHT - PAD)
    cells, cs = S.fill_cells(alpha, box, CELL)
    paths = S.contour_path(alpha, box, STEP)
    words, src = words_for(member)
    chars, idx = S.stream(list(words))
    pal = S.palette_for(member, outfit)
    s2, ox, oy, _ = S.fit_box(alpha, box)
    canvas = Image.new("L", (w, HEIGHT), 0)
    big = Image.fromarray((alpha * 255).astype(np.uint8)).resize((int(alpha.shape[1] * s2), int(alpha.shape[0] * s2)), Image.BILINEAR)
    canvas.paste(big, (int(round(ox)), int(round(oy))))
    grid = np.asarray(canvas.resize((w // CELL, HEIGHT // CELL), Image.BOX), float) / 255
    return w, cells, cs, paths, chars, idx, pal, grid


def put(img, tok, x, y, s, rgb, level, pal, ang=0.0, w="B"):
    """level 0–1：不改透明度，而是把顏色往深底色調暗（GIF 沒有半透明）。"""
    if level <= 0.02:
        return
    bg = np.array(pal[1], float)
    col = tuple(int(v) for v in bg + (np.array(rgb, float) - bg) * min(1.0, level))
    G.put(img, tok, x, y, s, col, 1.0, ang=ang, w=w)


def frame(version, member, outfit, t):
    w, cells, cs, paths, chars, idx, pal, grid = scene(member, outfit)
    img = Image.new("RGBA", (w, HEIGHT), (0, 0, 0, 0))
    L = len(chars)
    ink = pal[3]
    col = lambda j: G.colour(pal, idx[j])                     # noqa: E731
    if version == "flow":
        sh = int(round(L * t)) % L
        for k, (x, y) in enumerate(cells):
            j = (k - sh) % L
            put(img, chars[j], x, y, cs * 0.98, col(j), 0.55 + 0.45 * math.sin(2 * math.pi * (t + y / HEIGHT)), pal)
        n = 0
        for path in paths:
            for x, y, a in path:
                j = (n + sh) % L
                put(img, chars[j], x, y, EDGE, col(j), 1.0, pal, ang=-a, w="M")
                n += 1
    elif version == "rain":
        R, C = grid.shape
        for (x, y) in cells:                                        # 人形一直在，暗暗的
            r, c = int(y // CELL), int(x // CELL)
            j = (r * 7 + c * 13) % L
            put(img, chars[j], x, y, cs * 0.98, col(j), 0.3, pal)
        rng = np.random.default_rng(len(member) * 31 + len(outfit))
        for c in range(C):
            for _ in range(2):
                y0, v, ln = rng.uniform(), int(rng.integers(1, 3)), int(rng.integers(8, 22))
                head = (y0 + v * t) % 1.0 * (R + ln)
                for q in range(ln):
                    r = int(head) - q
                    if 0 <= r < R and grid[r, c] >= 0.5:            # 只留落在人物裡的雨
                        j = (r * 7 + c * 13) % L
                        put(img, chars[j], (c + 0.5) * CELL, (r + 0.5) * CELL, CELL * 0.98, col(j), 0.35 + 0.65 * (1 - q / ln) ** 1.3, pal)
    else:
        rng = np.random.default_rng(len(member) * 17 + len(outfit))
        occ, ph, fq, prev = 0, {}, {}, None
        for k, (x, y) in enumerate(cells):
            j = k % L
            if idx[j] != prev:
                occ += 1
                prev = idx[j]
            if occ not in ph:
                ph[occ], fq[occ] = rng.uniform(), int(rng.integers(1, 4))
            lv = 0.2 + 0.8 * max(0.0, math.sin(2 * math.pi * (fq[occ] * t + ph[occ]))) ** 2 if idx[j] >= 0 else 0.35
            put(img, chars[j], x, y, cs * 0.98, col(j), lv, pal)
        for path in paths:
            for x, y, a in path[::2]:
                put(img, "・", x, y, 9, ink, 0.5, pal, w="R")
    return img


def save_tgif(frames, out, fps=20, scale=1.0, colors=255):
    """RGBA 畫格 → 透明 GIF：全部畫格共用一個調色盤（索引 255 保留給透明），覆蓋 < 50% 的像素算透明。"""
    if scale != 1.0:
        frames = [f.resize((max(2, int(f.width * scale)), max(2, int(f.height * scale))), Image.LANCZOS) for f in frames]
    arrs = []
    for f in frames:
        a = np.asarray(f, float)
        al = a[..., 3:4]
        rgb = np.where(al > 0, a[..., :3] * 255 / np.maximum(al, 1), 0)          # 去掉預乘：邊緣不發黑
        arrs.append((np.clip(rgb, 0, 255).astype(np.uint8), a[..., 3] >= 128))
    sample = np.concatenate([r[m] for r, m in arrs[:: max(1, len(arrs) // 6)]] or [np.zeros((1, 3), np.uint8)])
    sample = sample[:: max(1, len(sample) // 400000)]
    side = int(math.ceil(math.sqrt(len(sample))))
    pad = np.zeros((side * side, 3), np.uint8)
    pad[:len(sample)] = sample
    pal_img = Image.fromarray(pad.reshape(side, side, 3), "RGB").quantize(min(colors, 255), method=Image.MEDIANCUT)
    palette = (pal_img.getpalette()[:765] + [0] * 768)[:765] + [0, 0, 0]
    pal_img.putpalette(palette)
    out_frames = []
    for rgb, m in arrs:
        q = np.asarray(Image.fromarray(rgb, "RGB").quantize(palette=pal_img, dither=Image.NONE)).copy()
        q[~m] = 255
        im = Image.fromarray(q, "P")
        im.putpalette(palette)
        out_frames.append(im)
    out_frames[0].save(out, save_all=True, append_images=out_frames[1:], duration=int(1000 / fps), loop=0,
                       transparency=255, disposal=2, optimize=False)
    return out.stat().st_size


def make(version, member, outfit, n=100, fps=20):
    out_dir = OUT / version
    out_dir.mkdir(parents=True, exist_ok=True)
    big = out_dir / G.name(member, outfit)
    small = out_dir / G.name(member, outfit).replace(".gif", "_small.gif")
    if big.exists() and small.exists():
        print("skip (exists, never overwrite):", version, big.name)
        return
    fr = [frame(version, member, outfit, i / n) for i in range(n)]
    if not big.exists():
        print(version, big.name, f"{save_tgif(fr, big, fps) / 1e6:.1f} MB", flush=True)
    if not small.exists():
        done = False
        for scale in (1.0, 0.75, 0.6, 0.5):
            for colors in (128, 64, 32):
                size = save_tgif(fr, small, fps, scale, colors)
                if size < 5e6:
                    done = True
                    break
            if done:
                break
        assert size < 5e6, (small.name, size)
        print(version, small.name, f"scale {scale}", f"{colors} colors", f"{size / 1e6:.1f} MB", flush=True)


def check():
    m, o, _ = S.outfits()[0]
    for v in VERSIONS:
        a, b = np.asarray(frame(v, m, o, 0.0)), np.asarray(frame(v, m, o, 1.0))
        assert (a == b).all(), v
    w, cells, *_ = scene(m, o)
    assert w <= 720 and len(cells) > 500, (w, len(cells))
    return "ok"


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        print("sil_bare check", check() if S.available() else "ok (skipped: silhouettes or fonts not on this machine)")
    else:
        vers = [a for a in args if a in VERSIONS] or list(VERSIONS)
        who = [a for a in args if a not in VERSIONS and a != "all"]
        for m, o, _ in S.outfits():
            if who and m not in who:
                continue
            for v in vers:
                make(v, m, o)
