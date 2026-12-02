"""
sil_text.py —— MyGO!!!!!／Ave Mujica 十位團員的「文字剪影」與「文字邊緣」：每張立繪的剪影用該團員的關鍵字填滿，外輪廓用關鍵字沿線排一圈。

輸入（只讀）：manim\\..\\workspy813\\huma\\off\\立繪\\剪影\\<團>\\<團員>\\<服裝>_silhouette.png（AM論文建議工作階段的 make_silhouette.py 產生）
關鍵字：codes\\keywords.json（每位團員一組詞與出處；由 AM論文建議工作階段提供的原作種子詞整理）
調色盤：combkit 的 BD_<角色>_CASUAL／STAGE（使用者從立繪取的色，data/palettes.json）；演出服用 STAGE，其他用 CASUAL
字型：源樣明體、源起明體（SIL OFL；見 projects\\art\\fontart）

每張輸出一張 3840×2160：左半「剪影」（輪廓內的格子依序填關鍵字，每個詞一種顏色，詞與詞之間用「・」），
右半「邊緣」（外輪廓重新取樣，字沿著輪廓的切線方向一個接一個排），下方是名字、服裝與這組關鍵字。

    load_alpha(path)                    透明度 → [0, 1] 陣列
    fill_cells(alpha, box, cell)        格子中心與覆蓋率（≥ 0.5 才放字）
    contour_path(alpha, box, step)      外輪廓（skimage.measure.find_contours），依弧長每 step 取一點，附切線角
    stream(words)                       關鍵字 → 一串字（詞之間加「・」），附每個字屬於第幾個詞
    plate(member, outfit, out)          畫一張；check()

用法（在 codes\\ 裡）：python sil_text.py all     全部 24 張（已存在就跳過）
                       python sil_text.py 高松燈  只做這位團員
                       python sil_text.py         只跑 check()
"""
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit import font_forms as FF     # noqa: E402

SRC = next((p for p in Path(__file__).resolve().parents if (p / "workspy813").is_dir()), Path(".")) / "workspy813" / "huma" / "off" / "立繪" / "剪影"
OUT = ROOT / "wallpapers" / "4k"
PALETTES = next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit" / "data" / "palettes.json"
W, H = 3840, 2160
MEMBERS = {   # 中文名 → (樂團, 調色盤代號)
    "高松燈": ("MyGO", "TOMORI"), "千早愛音": ("MyGO", "ANON"), "要樂奈": ("MyGO", "RANA"),
    "長崎爽世": ("MyGO", "SOYO"), "椎名立希": ("MyGO", "TAKI"),
    "豐川祥子": ("Ave Mujica", "SAKIKO"), "若葉睦": ("Ave Mujica", "MUTSUMI"), "八幡海鈴": ("Ave Mujica", "UMIRI"),
    "祐天寺若麥": ("Ave Mujica", "NYAMU"), "三角初華": ("Ave Mujica", "UIKA"),
}


def hexrgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def lum(rgb):
    def ch(v):
        v /= 255
        return v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4
    r, g, b = rgb
    return 0.2126 * ch(r) + 0.7152 * ch(g) + 0.0722 * ch(b)


def contrast(a, b):
    la, lb = sorted((lum(a), lum(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


@lru_cache(maxsize=None)
def palettes():
    return json.loads(PALETTES.read_text(encoding="utf-8"))


def palette_for(member, outfit):
    key = f"BD_{MEMBERS[member][1]}_{'STAGE' if outfit.startswith('演出服') else 'CASUAL'}"
    P = palettes()[key]
    bg = hexrgb(P["bg"][0])
    cols = [hexrgb(c) for c in P["c"] + [P["ink"]]]
    cols = [c for c in dict.fromkeys(cols) if contrast(c, bg) >= 3.0] or [hexrgb(P["ink"])]   # 在底色上看得清楚的才用
    return key, bg, hexrgb(P["bg"][1]), hexrgb(P["ink"]), cols


@lru_cache(maxsize=None)
def font(series, w, px):
    return ImageFont.truetype(str(FF.font_path(series, w)), max(1, int(px)), index=0)


KEYWORDS = HERE / "data" / "bandsil_keywords.json"   # combkit 版：關鍵字在 combkit/data


@lru_cache(maxsize=None)
def keywords():
    return json.loads(KEYWORDS.read_text(encoding="utf-8"))


def available():
    """素材（使用者的剪影資料夾）和字型都在才能畫；別台電腦沒有時 check() 略過。"""
    return SRC.exists() and FF.fonts_installed()


def outfits():
    """[(團員, 服裝, 剪影檔)]，依樂團、團員、服裝排序。"""
    out = []
    for band in ("MyGO", "Ave Mujica"):
        for mdir in sorted((SRC / band).iterdir()):
            for f in sorted(mdir.glob("*_silhouette.png")):
                out.append((mdir.name, f.name[:-len("_silhouette.png")], f))
    return out


def load_alpha(path):
    return np.asarray(Image.open(path).convert("RGBA"), float)[..., 3] / 255


def fit_box(alpha, box):
    """人物外框（透明度 > 0.5）等比縮放放進 box=(x0, y0, x1, y1)：回傳 (scale, ox, oy, 外框)。"""
    ys, xs = np.nonzero(alpha > 0.5)
    r0, r1, c0, c1 = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
    bw, bh = box[2] - box[0], box[3] - box[1]
    s = min(bw / (c1 - c0), bh / (r1 - r0))
    ox = box[0] + (bw - s * (c1 - c0)) / 2 - s * c0
    oy = box[1] + (bh - s * (r1 - r0)) / 2 - s * r0
    return s, ox, oy, (r0, r1, c0, c1)


def fill_cells(alpha, box, cell):
    """格子（畫面像素）：回傳 [(x, y)]（覆蓋率 ≥ 0.5 的格子中心，由上而下、由左而右）。"""
    s, ox, oy, _ = fit_box(alpha, box)
    small = Image.fromarray((alpha * 255).astype(np.uint8)).resize(
        (max(1, int(round(alpha.shape[1] * s / cell))), max(1, int(round(alpha.shape[0] * s / cell)))), Image.BOX)
    A = np.asarray(small, float) / 255
    cw, ch = alpha.shape[1] * s / A.shape[1], alpha.shape[0] * s / A.shape[0]
    return [(ox + (c + 0.5) * cw, oy + (r + 0.5) * ch) for r in range(A.shape[0]) for c in range(A.shape[1]) if A[r, c] >= 0.5], (cw + ch) / 2


def contour_path(alpha, box, step):
    """外輪廓 → [(x, y, 切線角)]，依弧長每 step 像素一點；只留長度 > 8 step 的輪廓，最長的先。"""
    from skimage import measure
    s, ox, oy, _ = fit_box(alpha, box)
    A = np.pad(alpha > 0.5, 2).astype(float)
    cs = sorted(measure.find_contours(A, 0.5), key=len, reverse=True)
    out = []
    for C in cs:
        P = np.c_[ox + (C[:, 1] - 2) * s, oy + (C[:, 0] - 2) * s]
        seg = np.hypot(*np.diff(P, axis=0).T)
        L = np.r_[0, np.cumsum(seg)]
        if L[-1] < 8 * step:
            continue
        u = np.arange(0, L[-1], step)
        X, Y = np.interp(u, L, P[:, 0]), np.interp(u, L, P[:, 1])
        ang = np.arctan2(np.gradient(Y), np.gradient(X))
        out.append(list(zip(X, Y, ang)))
    return out


def stream(words):
    """關鍵字 → 一格一格的「字塊」：漢字、假名一格一個；英數字兩個一格（不然拉丁字母會排得很稀）；空白略過；詞與詞之間一個「・」。"""
    chars, idx = [], []
    for k, w in enumerate(words):
        buf = ""
        for ch in w + "\0":
            if ch != "\0" and ord(ch) < 0x2E80 and ch != " ":
                buf += ch
                if len(buf) == 2:
                    chars.append(buf)
                    idx.append(k)
                    buf = ""
                continue
            if buf:
                chars.append(buf)
                idx.append(k)
                buf = ""
            if ch not in ("\0", " "):
                chars.append(ch)
                idx.append(k)
        chars.append("・")
        idx.append(-1)
    return chars, idx


def glyph_ok(ch):
    return FF.has_glyph(FF.font_path("Yo", "R"), 0, ch)


def put(img, ch, x, y, px_size, rgb, angle=0.0, series="Yo", w="R"):
    """一個字塊以 em 方框中心放在 (x, y)；兩個拉丁字母的字塊並排置中。angle 為畫面上的旋轉（弧度，逆時針）。"""
    s = int(round(px_size))
    n = int(s * 1.5) + 4
    m = Image.new("L", (n, n), 0)
    f = font(series, w, s)
    if len(ch) == 1 and ord(ch) >= 0x2E80:
        ImageDraw.Draw(m).text((n / 2 - s / 2, n / 2 + 0.38 * s), ch, font=f, fill=255, anchor="ls")
    else:
        fl = font(series, w, s * 0.72)                                 # 兩個拉丁字母要擠進一個 em：縮小到 0.72
        ImageDraw.Draw(m).text((n / 2, n / 2 + 0.3 * s), ch, font=fl, fill=255, anchor="ms")
    if angle:
        m = m.rotate(math.degrees(angle), resample=Image.BICUBIC)
    img.paste(rgb, (int(x - n / 2), int(y - n / 2)), m)


def plate(member, outfit, sil_path, out):
    band = MEMBERS[member][0]
    K = keywords()[member]
    words = [w for w in K["words"] if all(glyph_ok(ch) for ch in w)]
    key, bg, bg2, ink, cols = palette_for(member, outfit)
    alpha = load_alpha(sil_path)
    img = Image.new("RGB", (W, H), bg)
    gy, gx = np.mgrid[0:H, 0:W]
    t = np.clip(np.hypot((gx - W / 2) / W, (gy - H / 2) / H) / 0.75, 0, 1)[..., None]
    img = Image.fromarray(((1 - t) * np.array(bg) + t * np.array(bg2)).astype(np.uint8))
    d = ImageDraw.Draw(img)
    chars, idx = stream(words)
    # 左：剪影
    cells, cs = fill_cells(alpha, (140, 110, 1840, 1840), 20)
    for k, (x, y) in enumerate(cells):
        j = k % len(chars)
        col = cols[idx[j] % len(cols)] if idx[j] >= 0 else ink
        put(img, chars[j], x, y, cs * 0.98, col, w="B")
    # 右：邊緣
    n = 0
    for path in contour_path(alpha, (2000, 110, 3700, 1840), 34):
        for x, y, a in path:
            j = n % len(chars)
            col = cols[idx[j] % len(cols)] if idx[j] >= 0 else ink
            put(img, chars[j], x, y, 33, col, angle=-a, w="M")
            n += 1
    # 文字
    d.text((140, 1960), member, font=font("Ki", "B", 64), fill=ink, anchor="ls")
    d.text((140 + font("Ki", "B", 64).getlength(member) + 36, 1960), f"{outfit.replace('_', ' ')} · {band}", font=font("Yo", "L", 34), fill=ink, anchor="ls")
    d.text((140, 2030), "・".join(words), font=font("Yo", "R", 26), fill=cols[0], anchor="ls")
    d.text((W - 60, 2100), f"剪影 · 邊緣　關鍵字：{K['source']}　調色盤 {key}　字型 GenYo / GenKi Serif（SIL OFL）",
           font=font("Yo", "L", 20), fill=(*ink,), anchor="rs")
    d.text((990, 1900), "剪影", font=font("Yo", "L", 26), fill=ink, anchor="ms")
    d.text((2850, 1900), "邊緣", font=font("Yo", "L", 26), fill=ink, anchor="ms")
    out.parent.mkdir(parents=True, exist_ok=True)
    img.save(out)
    return len(cells), n


def name(member, outfit):
    band = "MyGO" if MEMBERS[member][0] == "MyGO" else "AveMujica"
    return f"{band}_{member}_{outfit}.png"


def check():
    O = outfits()
    assert len(O) == 24 and {m for m, _, _ in O} == set(MEMBERS), (len(O), {m for m, _, _ in O} ^ set(MEMBERS))
    K = {k: v for k, v in keywords().items() if not k.startswith("_")}
    assert set(K) == set(MEMBERS), set(K) ^ set(MEMBERS)
    c, i = stream(["Ave Mujica", "迷子"])
    assert c == ["Av", "e", "Mu", "ji", "ca", "・", "迷", "子", "・"] and i == [0, 0, 0, 0, 0, -1, 1, 1, -1], (c, i)
    for m, v in K.items():
        assert 8 <= len(v["words"]) <= 40 and v["source"], m
        bad = [w for w in v["words"] if not all(glyph_ok(ch) for ch in w)]
        assert not bad, (m, bad)
    for m, o, _ in O:
        key, bg, _, ink, cols = palette_for(m, o)
        assert cols and all(contrast(c, bg) >= 3.0 for c in cols), key
    a = np.zeros((40, 30))
    a[5:35, 8:22] = 1
    cells, cs = fill_cells(a, (0, 0, 300, 400), 20)
    assert 170 <= len(cells) <= 230, len(cells)                         # 14×30 的方塊放大 13.3 倍、格子 20 px：約 9.3×20 ≈ 187 格（邊上的格子看覆蓋率）
    (path,) = contour_path(a, (0, 0, 300, 400), 10)
    assert abs(len(path) * 10 - 2 * (14 + 30) * 400 / 30) < 60           # 周長 ≈ 2(14 + 30)·縮放
    return "ok"


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        print("sil_text check", check() if available() else "ok (skipped: silhouettes or fonts not on this machine)")
    else:
        for m, o, f in outfits():
            if args != ["all"] and m not in args:
                continue
            out = OUT / name(m, o)
            if out.exists():
                print("skip (exists, never overwrite):", out.name)
                continue
            nc, ne = plate(m, o, f, out)
            print(out.name, nc, "cells", ne, "edge chars")
