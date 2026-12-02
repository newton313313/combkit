"""
font_forms.py —— fontart（新字型測試桌布）的資料與數學：純 Python，不需要 manimlib。

字型檔（使用者 2026-11-16 安裝在 %LOCALAPPDATA%\\Microsoft\\Windows\\Fonts）：
    源樣明體 GenYoMin2-<字重>.ttc、源起明體 GenKiMin2-<字重>.ttc（SIL OFL 1.1；每個 ttc 有 4 個字面：0 TW 月版、1 TC 丹版、2 JP、3 PJP）
    Fira Math FiraMath-Regular.otf 0.3.4（SIL OFL 1.1；MiKTeX 內附的官方版）

    font_path(series, w)          "Yo"／"Ki" 與字重 EL L R M SB B H → ttc 路徑
    FIRA                          Fira Math 的路徑
    glyph_outline(path, idx, ch)  fontTools 讀出字形：(SVG path 字串, unitsPerEm, 前進寬, OS/2 上下界)
    has_glyph(path, idx, ch)
    weight_class(series, w)       OS/2 usWeightClass（第 1 張圖下方的數字）
    ink_fraction(series, w, ch)   字在 em 方框裡的墨量（256 px 點陣，PIL）
    glyph_diff(ch, a, b)          兩個字面（(series, idx)）同一字的點陣差 / 字的墨量（第 2 張圖）
    pi_digits(n)                  π 的前 n 位（"31415…"，mpmath）
    catalan(n)、dyck_paths(n)     卡塔蘭數、半長 n 的 Dyck 路徑（±1 序列）
    pascal_rows(n)                巴斯卡三角前 n 列
    BOPOMOFO                      37 個注音符號（U+3105–U+3129）與分類
    check()                       斷言；π、卡塔蘭、二項式係數和 sage_check\\font_forms_sage.json（SageMath 10.9）對照

用法：python font_forms.py   跑 check()
"""
import json
import math
import os
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
FONT_DIR = Path(os.environ.get("LOCALAPPDATA", "")) / "Microsoft" / "Windows" / "Fonts"
WEIGHTS = ["EL", "L", "R", "M", "SB", "B", "H"]
VARIANT = {"TW": 0, "TC": 1, "JP": 2, "PJP": 3}
_FIRA_CAND = [FONT_DIR / "FiraMath-Regular.otf",
              Path.home() / "AppData" / "Local" / "Programs" / "MiKTeX" / "fonts" / "opentype" / "public" / "firamath" / "FiraMath-Regular.otf"]
FIRA = next((p for p in _FIRA_CAND if p.exists()), _FIRA_CAND[0])
SAGE_JSON = HERE / "sage_check" / "font_forms_sage.json"


def font_path(series="Yo", w="R"):
    assert series in ("Yo", "Ki") and w in WEIGHTS, (series, w)
    return FONT_DIR / f"Gen{series}Min2-{w}.ttc"


@lru_cache(maxsize=None)
def _tt(path, idx):
    from fontTools.ttLib import TTFont
    return TTFont(str(path), fontNumber=idx, lazy=True)


@lru_cache(maxsize=None)
def _cmap(path, idx):
    return _tt(path, idx).getBestCmap()


def has_glyph(path, idx, ch):
    return ord(ch) in _cmap(str(path), idx)


@lru_cache(maxsize=None)
def glyph_outline(path, idx, ch):
    """(d, upm, advance, (descender, ascender))；d 是字型座標（y 向上）的 SVG path 字串。"""
    name = _cmap(str(path), idx).get(ord(ch))
    if name is None:
        raise KeyError(f"{Path(path).name}[{idx}] has no glyph for {ch!r} U+{ord(ch):04X}")
    return glyph_outline_name(str(path), idx, name)


@lru_cache(maxsize=None)
def glyph_outline_name(path, idx, name):
    """同 glyph_outline，但直接給字形名稱（例如直排替換後的 uniFE41）。"""
    from fontTools.pens.svgPathPen import SVGPathPen
    f = _tt(str(path), idx)
    gs = f.getGlyphSet()
    pen = SVGPathPen(gs)
    gs[name].draw(pen)
    os2 = f["OS/2"]
    return pen.getCommands(), f["head"].unitsPerEm, f["hmtx"][name][0], (os2.sTypoDescender, os2.sTypoAscender)


def weight_class(series="Yo", w="R"):
    return _tt(str(font_path(series, w)), 0)["OS/2"].usWeightClass


@lru_cache(maxsize=None)
def _bitmap(path, idx, ch, px=256):
    import numpy as np
    from PIL import Image, ImageDraw, ImageFont
    f = ImageFont.truetype(str(path), px, index=idx)
    im = Image.new("L", (px + 64, px + 64), 0)
    ImageDraw.Draw(im).text((32, 32), ch, font=f, fill=255)
    return np.asarray(im, float) / 255


def ink_fraction(series="Yo", w="R", ch="永", px=256):
    """字的墨量 = 點陣灰階總和 / em 方框面積（px²）。"""
    return float(_bitmap(str(font_path(series, w)), 0, ch, px).sum() / px ** 2)


def glyph_diff(ch, a=("Yo", "TW"), b=("Yo", "TC"), w="R", px=128):
    """兩個字面同一字的點陣差（L1）除以 a 的墨量；0 = 完全相同。"""
    A = _bitmap(str(font_path(a[0], w)), VARIANT[a[1]], ch, px)
    B = _bitmap(str(font_path(b[0], w)), VARIANT[b[1]], ch, px)
    return float(abs(A - B).sum() / max(A.sum(), 1e-9))


# ---------------------------------------------------------------- 第二批（11–17）的字型資料
BLOCKS = [("Basic Latin", 0x20, 0x7E), ("Latin-1", 0xA0, 0xFF), ("Latin Ext-A", 0x100, 0x17F), ("Combining", 0x300, 0x36F),
          ("Greek", 0x370, 0x3FF), ("Cyrillic", 0x400, 0x4FF), ("Bopomofo", 0x3100, 0x312F), ("Bopomofo Ext", 0x31A0, 0x31BF),
          ("Hiragana", 0x3040, 0x309F), ("Katakana", 0x30A0, 0x30FF), ("Hangul", 0xAC00, 0xD7A3), ("CJK", 0x4E00, 0x9FFF),
          ("CJK Ext A", 0x3400, 0x4DBF), ("CJK Ext B", 0x20000, 0x2A6DF), ("CJK Ext C–F", 0x2A700, 0x2EBEF),
          ("CJK Ext G", 0x30000, 0x3134F), ("CJK Ext H", 0x31350, 0x323AF), ("CJK Compat", 0xF900, 0xFAFF),
          ("Arrows", 0x2190, 0x21FF), ("Math Operators", 0x2200, 0x22FF), ("Math Alphanumeric", 0x1D400, 0x1D7FF)]


def coverage(path, idx, lo, hi):
    """字型在 [lo, hi] 碼位範圍裡有幾個字。"""
    return sum(lo <= c <= hi for c in _cmap(str(path), idx))


def block_chars(path, idx, lo, hi):
    return [chr(c) for c in sorted(_cmap(str(path), idx)) if lo <= c <= hi]


@lru_cache(maxsize=None)
def vert_map(path, idx):
    """GSUB 'vert'（直排替換）：{橫排字形名稱: 直排字形名稱}。"""
    gsub = _tt(str(path), idx)["GSUB"].table
    out = {}
    for fr in gsub.FeatureList.FeatureRecord:
        if fr.FeatureTag == "vert":
            for li in fr.Feature.LookupListIndex:
                for st in gsub.LookupList.Lookup[li].SubTable:
                    st = getattr(st, "ExtSubTable", st)
                    if hasattr(st, "mapping"):
                        out.update(st.mapping)
    return out


def vert_name(ch, series="Yo", var="TW", w="R"):
    """直排時用的字形名稱（沒有替換就是原字形）。"""
    p, i = str(font_path(series, w)), VARIANT[var]
    n = _cmap(p, i)[ord(ch)]
    return vert_map(p, i).get(n, n)


VERT_PUNCT = "「」『』（）《》〈〉【】…"          # 有直排替換字形的標點
CENTER_PUNCT = "，。、；：！？"                  # 台灣寫法置中，不需要替換
IROHA = "いろはにほへとちりぬるをわかよたれそつねならむ"
KATA = "アイウエオカキクケコサシスセソ"
GENKI_BREAKS = "既污銬嗨"                          # 源起明體與源樣明體差最多的常用字（R，1000 px 點陣的差異像素最多）


def run_advance(s, series="Yo", var="TW", w="R"):
    """一串字的前進寬總和（em）。"""
    p, i = str(font_path(series, w)), VARIANT[var]
    f = _tt(p, i)
    upm = f["head"].unitsPerEm
    return sum(f["hmtx"][_cmap(p, i)[ord(c)]][0] for c in s) / upm


def diff_rgba(ch, a=("Yo", "TW"), b=("Ki", "TW"), w="R", px=1200, cols=((0, 0, 0), (200, 0, 0), (0, 0, 200))):
    """兩個字面同一字疊在一起的 RGBA 點陣：兩邊都有 = cols[0]、只有 a = cols[1]、只有 b = cols[2]，其餘透明。
    回傳 (PIL 圖, 只有 a 的像素數, 只有 b 的像素數, 差異像素的重心 (x, y))。"""
    import numpy as np
    from PIL import Image
    A = _bitmap(str(font_path(a[0], w)), VARIANT[a[1]], ch, px) > 0.5
    B = _bitmap(str(font_path(b[0], w)), VARIANT[b[1]], ch, px) > 0.5
    img = np.zeros(A.shape + (4,), np.uint8)
    for m, c in ((A & B, cols[0]), (A & ~B, cols[1]), (~A & B, cols[2])):
        img[m] = (*c, 255)
    D = A ^ B
    ys, xs = np.nonzero(D)
    cen = (float(xs.mean()), float(ys.mean())) if len(xs) else (A.shape[1] / 2, A.shape[0] / 2)
    return Image.fromarray(img, "RGBA"), int((A & ~B).sum()), int((~A & B).sum()), cen


# ---------------------------------------------------------------- 數學
@lru_cache(maxsize=None)
def pi_digits(n):
    """π 的前 n 位數字（含開頭的 3），字串。多算 10 位再截斷，避免最後一位被四捨五入。"""
    import mpmath
    with mpmath.workdps(n + 20):
        s = mpmath.nstr(mpmath.pi, n + 10, strip_zeros=False)
    return s.replace(".", "")[:n]


def catalan(n):
    return math.comb(2 * n, n) // (n + 1)


def dyck_paths(n):
    """半長 n 的所有 Dyck 路徑（+1 上、−1 下，不低於 0），字典序。"""
    out = []

    def go(p, h, up):
        if len(p) == 2 * n:
            out.append(tuple(p))
            return
        if up < n:
            go(p + [1], h + 1, up + 1)
        if h > 0:
            go(p + [-1], h - 1, up)
    go([], 0, 0)
    return out


def pascal_rows(n):
    return [[math.comb(r, k) for k in range(r + 1)] for r in range(n)]


BOPOMOFO = [chr(c) for c in range(0x3105, 0x312A)]           # ㄅ … ㄩ，37 個
INITIALS, FINALS, MEDIALS = BOPOMOFO[:21], BOPOMOFO[21:34], BOPOMOFO[34:]   # 聲母 21、韻母 13、介音 ㄧㄨㄩ
TONES = ["ˉ", "ˊ", "ˇ", "ˋ", "˙"]

# 第 2 張圖：月版（TW）與丹版（TC）字形差最多的常用字（掃描 2500 個常用字後挑出；check() 確認差異都 > 0.05）
MOON_CINNABAR = "為真才慎眾填社音曾鎮意直祝尚禍益令冷鈴福教值神青"


def _sage():
    return json.loads(SAGE_JSON.read_text(encoding="utf-8"))


def check():
    # 字型檔都在
    for s in ("Yo", "Ki"):
        for w in WEIGHTS:
            assert font_path(s, w).exists(), font_path(s, w)
    assert FIRA.exists(), FIRA
    # 字重：usWeightClass 嚴格遞增、墨量也嚴格遞增
    wc = [weight_class("Yo", w) for w in WEIGHTS]
    assert wc == sorted(wc) and len(set(wc)) == 7, wc
    ink = [ink_fraction("Yo", w) for w in WEIGHTS]
    assert all(a < b for a, b in zip(ink, ink[1:])), ink
    # 月版／丹版：挑出的字都真的不同；「永」兩版相同（對照組）
    for ch in MOON_CINNABAR:
        assert glyph_diff(ch) > 0.05, (ch, glyph_diff(ch))
    assert glyph_diff("永") < 0.01
    # 注音
    assert len(BOPOMOFO) == 37 and BOPOMOFO[0] == "ㄅ" and BOPOMOFO[-1] == "ㄩ" and MEDIALS == ["ㄧ", "ㄨ", "ㄩ"]
    assert FINALS[0] == "ㄚ" and FINALS[-1] == "ㄦ" and INITIALS[-1] == "ㄙ"
    for ch in BOPOMOFO + TONES:
        assert has_glyph(font_path("Yo", "H"), 0, ch), ch
    # 數學（獨立算法 + SageMath）
    S = _sage()
    assert pi_digits(len(S["pi"])) == S["pi"]
    assert [catalan(n) for n in range(len(S["catalan"]))] == S["catalan"]
    assert all(len(dyck_paths(n)) == catalan(n) for n in range(9))
    assert pascal_rows(len(S["binomial"])) == S["binomial"]
    for r, row in enumerate(pascal_rows(32)):                 # Lucas：C(n,k) 為奇數 ⇔ k & n == k
        assert all((v % 2 == 1) == ((k & r) == k) for k, v in enumerate(row))
    # 第二批
    yo = font_path("Yo", "R")
    assert coverage(yo, 0, 0xAC00, 0xD7A3) == 2350                      # KS X 1001 的 2350 個韓文音節
    assert coverage(yo, 0, 0x31A0, 0x31BF) == 28 and coverage(yo, 0, 0x31350, 0x323AF) == 2
    assert coverage(FIRA, 0, 0x4E00, 0x9FFF) == 0 and coverage(FIRA, 0, 0x1D400, 0x1D7FF) == 440
    for ch in VERT_PUNCT:
        assert vert_name(ch) != _cmap(str(yo), 0)[ord(ch)], ch           # 有直排字形
    for ch in CENTER_PUNCT:
        assert vert_name(ch) == _cmap(str(yo), 0)[ord(ch)], ch           # 沒有替換（台灣寫法本來就置中）
    assert run_advance(IROHA, var="PJP") < run_advance(IROHA, var="JP") == len(IROHA)
    for ch in GENKI_BREAKS:
        assert sum(diff_rgba(ch, px=1000)[1:3]) > 2000, ch
    assert sum(diff_rgba("永", px=1000)[1:3]) < 200
    for c in (0x301, 0x300, 0x302, 0x30C, 0x304, 0x30D, 0x30B, 0x358, 0x207F):   # 台羅、白話字的附加符號
        assert has_glyph(yo, 0, chr(c)), hex(c)
    return dict(weight_class=wc, ink=[round(x, 4) for x in ink])


# ---------------------------------------------------------------- 第三批（18–27）：宙黑體（可變字型）
# 宙黑體 Zev Hei TC（Tamcy，github.com/chiron-fonts/zev-hei-tc，版本 0.008，SIL OFL 1.1；以思源黑體／昭源黑體改造，英文嵌入 Mona Sans）。
# 2026-11-30 裝在 FONT_DIR（只裝給目前的使用者）。兩個可變字型檔：N 版「完全拔腳」、F 版「保留底腳」。
# 三個軸：wght 200–900（預設 200）、wdth 75–125（預設 100）、IDSP 0–500（表意文字字距，預設 0）。
# fontTools 4.25 的 getGlyphSet 沒有 location 參數，所以先把可變字型「子集化」成這批圖要用的字（第一次約 40 秒，
# 存在 cache/），再用 varLib.instancer 取出任意位置的靜態字型（每個位置約 0.5 秒，lru_cache）。
ZEV_VARIANTS = ("N", "F")
ZEV_SAMPLE_STEP = 41                       # N／F 差異排名：CJK 基本區每 41 個碼位取一個（約 510 字）
ZEV_TEXT = ("永宙黑體字天地玄黃宇宙洪荒日月盈昃辰宿列張寒來暑往秋收冬藏閏餘成歲律呂調陽雲騰致雨露結為霜金生麗水玉出崑岡"
            "離格通知隨機漫步常返暫留首次回家原點鑑定結果第號漫步者重新收容訊號異常臨界縮放還在外面的機率平均時間無限大"
            "一二三四五六七八九十百千萬零字重寬距拔腳保留底完全版本可變型粗細窄體標點符號，。、；：！？「」『』（）《》—…・")
ZEV_COMMON = ("口日目且直具皿血益盒盤合品吉古告害各名舍活洒密括話語器圖國園員買貴質真其典興單"
              "足走是星昌晶晶昆昔普景暑曾最會書畫昌益盟盡監益盧冒冊曲由甲申里量童重黃責貧貪")
ZEV_LATIN = ("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 .,:;!?'\"()[]/-+=%&@#*αβγτ≥≤→∞·×")


def zev_path(v="N"):
    assert v in ZEV_VARIANTS, v
    return FONT_DIR / f"ZevHeiTC-{v}-VF.ttf"


def zev_installed():
    return all(zev_path(v).exists() for v in ZEV_VARIANTS)


def zev_sample():
    """N／F 差異排名用的抽樣字（CJK 基本區等距抽樣），也一起放進子集。"""
    return "".join(chr(c) for c in range(0x4E00, 0x9FA6, ZEV_SAMPLE_STEP))


def _zev_cache():
    d = HERE / "cache"
    d.mkdir(exist_ok=True)
    return d


@lru_cache(maxsize=None)
def zev_subset_path(v="N"):
    """可變字型子集化成 ZEV_TEXT＋ZEV_LATIN＋抽樣字（保留三個軸），存在 cache/zev_<v>_sub.ttf。"""
    import hashlib
    text = ZEV_TEXT + ZEV_COMMON + ZEV_LATIN + zev_sample()
    key = hashlib.md5((text + str(zev_path(v).stat().st_size)).encode("utf-8")).hexdigest()[:8]
    out = _zev_cache() / f"zev_{v}_sub_{key}.ttf"
    if not out.exists():
        from fontTools import subset
        from fontTools.ttLib import TTFont
        f = TTFont(str(zev_path(v)))
        s = subset.Subsetter(subset.Options(layout_features=["*"], name_IDs=["*"], notdef_outline=True, glyph_names=True))
        s.populate(text=text)
        s.subset(f)
        f.save(str(out))
    return out


@lru_cache(maxsize=None)
def zev_font(v="N", wght=400, wdth=100, idsp=0):
    """可變字型在 (wght, wdth, IDSP) 的靜態實例（fontTools TTFont）。"""
    from fontTools.ttLib import TTFont
    from fontTools.varLib import instancer
    f = TTFont(str(zev_subset_path(v)))
    return instancer.instantiateVariableFont(f, {"wght": float(wght), "wdth": float(wdth), "IDSP": float(idsp)})


@lru_cache(maxsize=None)
def zev_outline(ch, v="N", wght=400, wdth=100, idsp=0):
    """(d, upm, 前進寬, (descender, ascender))，和 glyph_outline 同格式。
    可變字型的筆畫輪廓互相重疊（靜態字型會先合併），ManimGL 的填色會把重疊處變成洞，
    所以先用 skia-pathops 把輪廓聯集（simplify）再輸出。"""
    import pathops
    from fontTools.pens.svgPathPen import SVGPathPen
    f = zev_font(v, wght, wdth, idsp)
    name = f.getBestCmap().get(ord(ch))
    if name is None:
        raise KeyError(f"宙黑體子集裡沒有 {ch!r}（U+{ord(ch):04X}）；請加進 font_forms.ZEV_TEXT 或 ZEV_LATIN")
    gs = f.getGlyphSet()
    path = pathops.Path()
    gs[name].draw(pathops.PathPen(path, glyphSet=gs))
    path.simplify(fix_winding=True)
    pen = SVGPathPen(gs)
    path.draw(pen)
    os2 = f["OS/2"]
    return pen.getCommands(), f["head"].unitsPerEm, f["hmtx"][name][0], (os2.sTypoDescender, os2.sTypoAscender)


def zev_advance(ch, v="N", wght=400, wdth=100, idsp=0):
    """前進寬（em 的倍數）。"""
    d, upm, adv, box = zev_outline(ch, v, wght, wdth, idsp)
    return adv / upm


def zev_run_advance(s, v="N", wght=400, wdth=100, idsp=0):
    return sum(zev_advance(ch, v, wght, wdth, idsp) for ch in s)


@lru_cache(maxsize=None)
def _zev_pil(v, px, wght, wdth, idsp):
    from PIL import ImageFont
    f = ImageFont.truetype(str(zev_path(v)), px)
    f.set_variation_by_axes([wght, wdth, idsp])
    return f


@lru_cache(maxsize=None)
def zev_bitmap(ch, v="N", wght=400, wdth=100, idsp=0, px=256):
    """PIL（FreeType 直接讀可變字型、設定三個軸）畫出的灰階點陣，0–1。
    PIL 從上升線（hhea ascender = 1.16 em）往下畫，字最低到 1.34 em、最寬到 1.25 em，
    所以畫布取 1.6 em＋64 px 見方。（2026-11-30 以前畫布只有 px＋64 高，字的底部被裁掉，墨量偏低約 10%。）"""
    import numpy as np
    from PIL import Image, ImageDraw
    side = int(px * 1.6) + 64
    im = Image.new("L", (side, side), 0)
    ImageDraw.Draw(im).text((32, 32), ch, font=_zev_pil(v, px, wght, wdth, idsp), fill=255)
    a = np.asarray(im, float) / 255
    assert not (a[-1].any() or a[:, -1].any()), f"zev_bitmap：{ch!r} 碰到畫布邊緣"
    return a


@lru_cache(maxsize=None)
def _zev_tt(v):
    from fontTools.ttLib import TTFont
    return TTFont(str(zev_path(v)), lazy=True)


def zev_location(v="N", wght=400, wdth=100, idsp=0):
    """使用者座標 → 正規化座標：(值 − 預設)/(端點 − 預設)，夾在 [−1, 1]，再經 avar 的分段線性對應。"""
    from fontTools.varLib.models import normalizeLocation, piecewiseLinearMap
    f = _zev_tt(v)
    axes = {a.axisTag: (a.minValue, a.defaultValue, a.maxValue) for a in f["fvar"].axes}
    L = normalizeLocation({"wght": wght, "wdth": wdth, "IDSP": idsp}, axes)
    if "avar" in f:
        L = {k: piecewiseLinearMap(x, f["avar"].segments[k]) if k in f["avar"].segments else x for k, x in L.items()}
    return L


def zev_coords(ch, v="N", wght=400, wdth=100, idsp=0):
    """gvar 插值後的輪廓點（不經 instancer）：P = P₀ + Σ_k s_k(L)·Δ_k。
    s_k 是各軸 tent 函數的乘積（supportScalar）；沒有寫出的 delta 用 IUP 補。回傳 (點 (n, 2), 輪廓終點)。"""
    import numpy as np
    from fontTools.varLib.models import supportScalar
    from fontTools.varLib.iup import iup_delta
    f = _zev_tt(v)
    name = f.getBestCmap()[ord(ch)]
    g = f["glyf"][name]
    if g.isComposite():
        raise ValueError(f"{ch!r} 是複合字形，zev_coords 不處理")
    c, ends, _ = g.getCoordinates(f["glyf"])
    P0 = np.array(c, float)
    n = len(P0)
    P = P0.copy()
    L = zev_location(v, wght, wdth, idsp)
    for var in f["gvar"].variations.get(name, []):
        s = supportScalar(L, var.axes)
        if s:
            d = list(var.coordinates)
            if any(x is None for x in d):
                d = iup_delta(d, [tuple(p) for p in P0] + [(0, 0)] * 4, list(ends))   # 後 4 個是 phantom point
            P += s * np.array(d[:n], float)
    return P, tuple(ends)


def zev_shape(ch, v="N", wght=400, wdth=100, idsp=0):
    """插值後的輪廓，用 skia-pathops 聯集（重疊的筆畫合成一塊）。回傳 pathops.Path（單位 = 字型單位）。"""
    import copy
    import pathops
    from fontTools.ttLib.tables._g_l_y_f import GlyphCoordinates
    f = _zev_tt(v)
    name = f.getBestCmap()[ord(ch)]
    g = copy.deepcopy(f["glyf"][name])
    g.coordinates = GlyphCoordinates([tuple(p) for p in zev_coords(ch, v, wght, wdth, idsp)[0]])
    path = pathops.Path()
    g.draw(pathops.PathPen(path), f["glyf"])
    path.simplify(fix_winding=True)
    return path


@lru_cache(maxsize=None)
def zev_nf_xor(ch, wght=400):
    """N 版與 F 版輪廓（各自聯集後）的對稱差面積，字型單位²；0 = 字形完全相同。"""
    import pathops
    return abs(pathops.op(zev_shape(ch, "N", wght), zev_shape(ch, "F", wght), pathops.PathOp.XOR).area)


def zev_nf_same(ch, wghts=(200, 400, 900)):
    """N、F 在這幾個字重的輪廓都完全相同（對稱差面積 0）。
    不能用點陣比：宙黑體沒有 hinting 指令，FreeType 會自動 hinting，相同的輪廓也可能畫出不同的點陣。
    也不能直接比 glyf／gvar 的點：F 版多出的底腳有時整塊藏在筆畫裡，點不同但形狀一樣。"""
    return all(zev_nf_xor(ch, w) == 0 for w in wghts)


def zev_ink(ch="永", v="N", wght=400, wdth=100, px=256):
    """墨量 = 點陣灰階總和 / em 方框面積。"""
    return float(zev_bitmap(ch, v, wght, wdth, 0, px).sum() / px ** 2)


def zev_nf_diff(ch, wght=400, px=128):
    """N 版與 F 版同一字的點陣差（L1）除以 N 的墨量；0 = 完全相同。"""
    A, B = zev_bitmap(ch, "N", wght, 100, 0, px), zev_bitmap(ch, "F", wght, 100, 0, px)
    return float(abs(A - B).sum() / max(A.sum(), 1e-9))


@lru_cache(maxsize=None)
def zev_nf_ranking(chars=None, wght=400, px=128):
    """依 N／F 差異由大到小排序：[(字, 差異)]。chars=None 用等距抽樣（統計用）；給字串就排那些字（畫面用常用字）。"""
    pool = dict.fromkeys(chars if chars else zev_sample())
    return tuple(sorted(((ch, zev_nf_diff(ch, wght, px)) for ch in pool), key=lambda t: -t[1]))


def zev_nf_rgba(ch, wght=400, px=600, cols=((0, 0, 0), (200, 0, 0), (0, 0, 200))):
    """N、F 疊圖：共同的部分 cols[0]、只有 N cols[1]、只有 F cols[2]。回傳 (PIL RGBA, 只有 N 的像素數, 只有 F 的像素數)。"""
    import numpy as np
    from PIL import Image
    A, B = zev_bitmap(ch, "N", wght, 100, 0, px) > 0.5, zev_bitmap(ch, "F", wght, 100, 0, px) > 0.5
    # 裁成 em 方框（上 sTypoAscender、下 sTypoDescender、寬 1 em）外加 0.05 em：PIL 的基線在 32 + ascent
    os2, upm = _zev_tt("N")["OS/2"], _zev_tt("N")["head"].unitsPerEm
    base = 32 + _zev_pil("N", px, wght, 100, 0).getmetrics()[0]
    pad = round(0.05 * px)
    r0, r1 = base - round(os2.sTypoAscender / upm * px) - pad, base - round(os2.sTypoDescender / upm * px) + pad
    A, B = A[r0:r1, 32 - pad:32 + px + pad], B[r0:r1, 32 - pad:32 + px + pad]
    out = np.zeros(A.shape + (4,), np.uint8)
    for mask, col in ((A & B, cols[0]), (A & ~B, cols[1]), (~A & B, cols[2])):
        out[mask, :3] = col
        out[mask, 3] = 255
    return Image.fromarray(out, "RGBA"), int((A & ~B).sum()), int((~A & B).sum())


def zev_check():
    """宙黑體：軸、寬度、字距、字重、N／F 差異、字集；回傳摘要。"""
    from fontTools.ttLib import TTFont
    full = TTFont(str(zev_path("N")), lazy=True)
    axes = {a.axisTag: (a.minValue, a.defaultValue, a.maxValue) for a in full["fvar"].axes}
    assert axes == {"wght": (200, 200, 900), "wdth": (75, 100, 125), "IDSP": (0, 0, 500)}, axes
    assert full["OS/2"].fsType == 0                                   # 可安裝嵌入，沒有限制
    assert len(full["fvar"].instances) == 96
    # 寬度軸：漢字前進寬 = wdth%（程式調整）；IDSP：漢字多 IDSP/1000 em，拉丁字不變
    for w in (75, 80, 90, 100, 110, 120, 125):
        assert abs(zev_advance("宙", wdth=w) - w / 100) < 1e-9, w
    for d in (0, 10, 100, 500):
        assert abs(zev_advance("宙", idsp=d) - (1 + d / 1000)) < 1e-9, d
    assert zev_advance("H", idsp=500) == zev_advance("H", idsp=0)
    assert zev_advance("H", wdth=75) < zev_advance("H") < zev_advance("H", wdth=125)
    # 字重越重墨越多
    ink = [zev_ink("永", wght=w) for w in (200, 300, 400, 500, 600, 700, 900)]
    assert all(a < b for a, b in zip(ink, ink[1:])), ink
    # 點陣沒有被畫布裁掉（zev_bitmap 自己也會 assert）；墨量 ≈ 聯集後的輪廓面積 ÷ em²
    for w in (200, 900):
        area = zev_shape("永", "N", w).area / 1000 ** 2
        assert abs(zev_ink("永", wght=w) - abs(area)) < 0.01, (w, zev_ink("永", wght=w), area)
    # 自己寫的 gvar 插值（zev_coords）和 fontTools instancer 給的輪廓一樣（第二種算法）
    import pathops
    inst = zev_font("N", 900, 100, 0)
    gs = inst.getGlyphSet()
    p = pathops.Path()
    gs[inst.getBestCmap()[ord("永")]].draw(pathops.PathPen(p, glyphSet=gs))
    p.simplify(fix_winding=True)
    assert abs(pathops.op(p, zev_shape("永", "N", 900), pathops.PathOp.XOR).area) < 1.0
    # N／F：拉丁字完全相同；漢字有差的是底部
    assert all(zev_nf_diff(c) == 0 for c in "AHgx0") and all(zev_nf_same(c) for c in "AHgx0")
    rank = zev_nf_ranking()
    same = sum(zev_nf_same(c) for c, _ in rank)
    assert rank[0][1] > 0.05 and 0 < same < len(rank)
    assert all(not zev_nf_same(c) for c, _ in rank[:12])                 # 點陣差最大的字，輪廓確實不同
    cov = coverage(zev_path("N"), 0, 0x4E00, 0x9FFF)
    assert cov == 20992 and coverage(zev_path("N"), 0, 0xAC00, 0xD7A3) == 11172 and len(_cmap(str(zev_path("N")), 0)) == 46847
    return dict(ink=[round(x, 4) for x in ink], top_nf=[c for c, _ in rank[:8]],
                same_nf=same, sampled=len(rank), cjk=cov)


def fonts_installed():
    return FIRA.exists() and all(font_path(s, w).exists() for s in ("Yo", "Ki") for w in WEIGHTS)


if __name__ == "__main__":
    if not fonts_installed():                                  # 別台電腦沒裝字型：只驗數學
        S = _sage()
        assert pi_digits(len(S["pi"])) == S["pi"] and [catalan(n) for n in range(len(S["catalan"]))] == S["catalan"]
        assert pascal_rows(len(S["binomial"])) == S["binomial"]
        print("font_forms check ok (math only; fonts not installed)")
    else:
        print(check())
        if zev_installed():                                    # 第三批：宙黑體（沒裝就略過）
            print("zev:", zev_check())
        print("font_forms check ok")
