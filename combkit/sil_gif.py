"""
sil_gif.py —— 24 套立繪的文字剪影，各做 3 種 5 秒無縫循環 GIF（1280×720，Pillow，只用字）：

    flow    自由發揮（流動）：關鍵字像字幕帶一樣流過剪影（5 秒正好流過整串一次），外輪廓上的字反向繞行，一道亮度波由下往上掃
    rain    如雨若下：關鍵字像雨一樣落下（每條雨 5 秒落下整數圈），落進剪影的字亮起、帶上角色的顏色，人形從雨中浮現
    blink   關鍵字閃爍：剪影填滿關鍵字，每一個詞（每一次出現）各自以 1–3 次／5 秒的節奏明滅

左邊是人物（高約 670 px），右邊是名字、服裝與這組關鍵字。關鍵字、調色盤、剪影都和 sil_text.py 共用。
輸出 ..\\wallpapers\\gif\\<flow|rain|blink>\\<MyGO|AveMujica>_<團員>_<服裝>.gif，以及 < 5 MB 的 _small.gif（格數不變，先減色再縮邊長）。

用法（在 codes\\ 裡）：python sil_gif.py all            三版 × 24 套（已存在就跳過）
                       python sil_gif.py rain 高松燈   只做某一版、某位團員
                       python sil_gif.py              只跑 check()（每一版 t = 0 與 t = 1 逐像素相同）
"""
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from combkit import sil_text as S       # noqa: E402

W, H = 1280, 720
BOX = (40, 25, 720, 695)
CELL, STEP = 14, 16
OUT = S.ROOT / "wallpapers" / "gif"
VERSIONS = ("flow", "rain", "blink")


@lru_cache(maxsize=60000)
def _mask(tok, s, a5, aq, w):
    """字塊的灰階遮罩（快取）：s px、轉 a5×5 度、透明度 aq/10。"""
    n = int(s * 1.5) + 4
    m = Image.new("L", (n, n), 0)
    d = ImageDraw.Draw(m)
    v = int(255 * aq / 10)
    if len(tok) == 1 and ord(tok) >= 0x2E80:
        d.text((n / 2 - s / 2, n / 2 + 0.38 * s), tok, font=S.font("Yo", w, s), fill=v, anchor="ls")
    else:
        d.text((n / 2, n / 2 + 0.3 * s), tok, font=S.font("Yo", w, s * 0.72), fill=v, anchor="ms")
    return m.rotate(a5 * 5, resample=Image.BICUBIC) if a5 else m


def put(img, tok, x, y, s, rgb, alpha=1.0, ang=0.0, w="B"):
    aq = int(round(10 * min(1.0, max(0.0, alpha))))
    if aq == 0:
        return
    m = _mask(tok, int(round(s)), int(round(math.degrees(ang) / 5)) % 72, aq, w)
    img.paste(rgb, (int(x - m.width / 2), int(y - m.height / 2)), m)


@lru_cache(maxsize=None)
def scene(member, outfit):
    """(人物格子, 輪廓點, 字塊, 詞序, 調色盤, 整張畫布的覆蓋率格子)。"""
    f = dict((o, p) for m, o, p in S.outfits() if m == member)[outfit]
    alpha = S.load_alpha(f)
    cells, cs = S.fill_cells(alpha, BOX, CELL)
    paths = S.contour_path(alpha, BOX, STEP)
    words = [w for w in S.keywords()[member]["words"] if all(S.glyph_ok(ch) for ch in w)]
    chars, idx = S.stream(words)
    pal = S.palette_for(member, outfit)
    sc, ox, oy, _ = S.fit_box(alpha, BOX)                     # 整張畫布的人物遮罩 → 雨的格子用
    canvas = Image.new("L", (W, H), 0)
    big = Image.fromarray((alpha * 255).astype(np.uint8)).resize((int(alpha.shape[1] * sc), int(alpha.shape[0] * sc)), Image.BILINEAR)
    canvas.paste(big, (int(round(ox)), int(round(oy))))
    grid = np.asarray(canvas.resize((W // CELL, H // CELL), Image.BOX), float) / 255
    return cells, cs, paths, words, chars, idx, pal, grid


@lru_cache(maxsize=None)
def backdrop(member, outfit):
    """底色漸層＋右邊的文字（每格都一樣，先畫好）。"""
    *_, words, chars, idx, pal, grid = scene(member, outfit)
    key, bg, bg2, ink, cols = pal
    gy, gx = np.mgrid[0:H, 0:W]
    t = np.clip(np.hypot((gx - W * 0.3) / W, (gy - H / 2) / H) / 0.8, 0, 1)[..., None]
    img = Image.fromarray(((1 - t) * np.array(bg) + t * np.array(bg2)).astype(np.uint8))
    d = ImageDraw.Draw(img)
    band = S.MEMBERS[member][0]
    d.text((770, 150), member, font=S.font("Ki", "B", 56), fill=ink, anchor="ls")
    d.text((772, 190), f"{outfit.replace('_', ' ')} · {band}", font=S.font("Yo", "L", 22), fill=ink, anchor="ls")
    y, x = 250, 772
    for k, w in enumerate(words):
        f = S.font("Yo", "R", 24)
        wd = f.getlength(w + "　")
        if x + wd > 1240:
            x, y = 772, y + 40
        d.text((x, y), w, font=f, fill=cols[k % len(cols)], anchor="ls")
        x += wd
    d.text((1250, 700), f"關鍵字：AM論文建議整理的原作種子詞　調色盤 {key}　字型 GenYo / GenKi Serif（SIL OFL）",
           font=S.font("Yo", "L", 12), fill=ink, anchor="rs")
    return img


def colour(pal, k):
    key, bg, bg2, ink, cols = pal
    return cols[k % len(cols)] if k >= 0 else ink


def frame(version, member, outfit, t):
    cells, cs, paths, words, chars, idx, pal, grid = scene(member, outfit)
    img = backdrop(member, outfit).copy()
    L = len(chars)
    ink = pal[3]
    if version == "flow":
        sh = int(round(L * t)) % L                              # 5 秒流過整串一次
        for k, (x, y) in enumerate(cells):
            j = (k - sh) % L
            wave = 0.55 + 0.45 * math.sin(2 * math.pi * (t + (y - BOX[1]) / (BOX[3] - BOX[1])))
            put(img, chars[j], x, y, cs * 0.98, colour(pal, idx[j]), wave)
        n = 0
        for path in paths:
            for x, y, a in path:
                j = (n + sh) % L
                put(img, chars[j], x, y, 15, colour(pal, idx[j]), 0.9, ang=-a, w="M")
                n += 1
    elif version == "rain":
        rng = np.random.default_rng(len(member) * 31 + len(outfit))
        R, C = grid.shape
        for c in range(int((BOX[2] + 20) / CELL)):
            for _ in range(2):                                  # 每欄兩條雨
                y0, v, ln = rng.uniform(), int(rng.integers(1, 3)), int(rng.integers(6, 16))
                head = (y0 + v * t) % 1.0 * (R + ln)
                for q in range(ln):
                    r = int(head) - q
                    if not 0 <= r < R:
                        continue
                    j = (r * 7 + c * 13) % L
                    inside = grid[r, c] >= 0.5
                    fade = (1 - q / ln) ** 1.3
                    if inside:
                        put(img, chars[j], (c + 0.5) * CELL, (r + 0.5) * CELL, CELL * 0.98, colour(pal, idx[j]), 0.35 + 0.65 * fade)
                    else:
                        put(img, chars[j], (c + 0.5) * CELL, (r + 0.5) * CELL, CELL * 0.9, ink, 0.25 * fade, w="R")
        for (x, y) in cells:                                    # 人形淡淡地一直在
            r, c = int(y // CELL), int(x // CELL)
            j = (r * 7 + c * 13) % L
            put(img, chars[j], x, y, cs * 0.98, colour(pal, idx[j]), 0.22)
    else:                                                       # blink
        rng = np.random.default_rng(len(member) * 17 + len(outfit))
        occ, ph, fq, prev = 0, {}, {}, None
        for k, (x, y) in enumerate(cells):
            j = k % L
            if idx[j] != prev:
                occ += 1
                prev = idx[j]
            if occ not in ph:
                ph[occ], fq[occ] = rng.uniform(), int(rng.integers(1, 4))
            a = 0.18 + 0.82 * max(0.0, math.sin(2 * math.pi * (fq[occ] * t + ph[occ]))) ** 2 if idx[j] >= 0 else 0.3
            put(img, chars[j], x, y, cs * 0.98, colour(pal, idx[j]), a)
        for path in paths:
            for x, y, a in path[::2]:
                put(img, "・", x, y, 12, ink, 0.35, w="R")
    return img


def name(member, outfit):
    return S.name(member, outfit).replace(".png", ".gif")


def make(version, member, outfit, n=100, fps=20):
    sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
    from combkit.back_gif import save_gif
    out_dir = OUT / version
    out_dir.mkdir(parents=True, exist_ok=True)
    big = out_dir / name(member, outfit)
    small = out_dir / name(member, outfit).replace(".gif", "_small.gif")
    if big.exists() and small.exists():
        print("skip (exists, never overwrite):", version, big.name)
        return
    fr = [frame(version, member, outfit, i / n) for i in range(n)]
    if not big.exists():
        size = save_gif(fr, big, fps)
        print(version, big.name, f"{size / 1e6:.1f} MB", flush=True)
    if not small.exists():
        done = False
        for scale in (0.75, 0.6, 0.5, 0.4, 0.33):
            for colors in (128, 64, 32):
                size = save_gif(fr, small, fps, scale, colors)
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
        assert (a == b).all(), v                                # 無縫：t = 1 和 t = 0 一樣
    return "ok"


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        print("sil_gif check", check() if S.available() else "ok (skipped: silhouettes or fonts not on this machine)")
    else:
        vers = [a for a in args if a in VERSIONS] or list(VERSIONS)
        who = [a for a in args if a not in VERSIONS and a != "all"]
        for m, o, _ in S.outfits():
            if who and m not in who:
                continue
            for v in vers:
                make(v, m, o)
