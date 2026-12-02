"""
ring_art.py —— 環形道路塞車的平面藝術（jamcode）：時空圖畫成色帶與條碼；純色底、無光暈。

    RingPlate                 catalan_art.FlatPlate 的子類別；image(path, w, h, c) 把 PNG 放進畫面（寬高用畫面單位）
    px(w, h)                  畫面單位 → 4K 像素（3840×2160 時的寬高），陣列照這個大小算，預覽時由相機縮小
    colorize(F, stops, lo, hi, bands)   陣列 → RGB：先正規化到 [0, 1]；bands > 0 時先分成 bands 階（平面色塊）
    field_png(F, stops, path, ...)      colorize 後存 PNG
    polar_png(F, stops, path, size, r_in, ...)   F 的欄（時間）→ 半徑、列（位置）→ 角度；環外填 bg；2 倍超取樣
    PAL 新增 ASPHALT、SIGNAL、TAILLIGHT、CHALK、SODIUM、DUSK

數學在 combkit/ring_barcode.py（模擬來自 combkit/ring_ovm.py）。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit.draw.catalan_art import *  # noqa: F401,F403
from combkit.draw.catalan_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "ASPHALT":   _flat("#1E1F24", "#ECE7DC", ["#E8463A", "#F2994A", "#F2C14E", "#ECE7DC", "#5B8DEF", "#6FCF97"], False),
    "SIGNAL":    _flat("#F4EFE3", "#1B1B1F", ["#1B1B1F", "#E03E2D", "#F2B91C", "#2E8B57", "#2455A4", "#E58F65"]),
    "TAILLIGHT": _flat("#0B1026", "#F3EBDD", ["#FF3B30", "#FF9F0A", "#FFD60A", "#F3EBDD", "#3A4A8C", "#64D2FF"], False),
    "CHALK":     _flat("#E6E4DF", "#23262B", ["#23262B", "#C8553D", "#2E86AB", "#F6AE2D", "#6C5B7B", "#3BB273"]),
    "SODIUM":    _flat("#1A120B", "#F7E6C4", ["#FFB347", "#F7E6C4", "#C8553D", "#7A3B1E", "#5FB0B7", "#F2C14E"], False),
    "DUSK":      _flat("#2A1A3A", "#F7D6CF", ["#F7D6CF", "#F26419", "#F6AE2D", "#2E86AB", "#D1345B", "#86BBD8"], False),
})

W4K, H4K = 3840, 2160


def px(w, h):
    return int(round(w / FW * W4K)), int(round(h / FH * H4K))


def colorize(F, stops, lo=None, hi=None, bands=0):
    F = np.asarray(F, float)
    lo = np.nanmin(F) if lo is None else lo
    hi = np.nanmax(F) if hi is None else hi
    u = np.clip((F - lo) / (hi - lo), 0.0, 1.0)
    if bands:
        u = np.minimum(np.floor(u * bands), bands - 1) / max(bands - 1, 1)
    S = np.array([hexrgb(c) for c in stops], float)
    k = u * (len(S) - 1)
    i = np.minimum(k.astype(int), len(S) - 2)
    f = (k - i)[..., None]
    return (S[i] * (1 - f) + S[i + 1] * f).round().astype(np.uint8)


def field_png(F, stops, path, lo=None, hi=None, bands=0):
    Image.fromarray(colorize(F, stops, lo, hi, bands)).save(path)
    return path


def polar_png(F, stops, path, size, r_in=0.2, lo=None, hi=None, bands=0, bg="#000000", theta0=0.0):
    """方形 size×size。半徑 r_in..1 對應 F 的第 0..W−1 欄（時間往外）；角度逆時針從 theta0 起，對應位置 0..L
    （F 的列 0 是位置 L，所以列 = (1 − θ/2π)·H）。"""
    H, W = F.shape
    n = 2 * size
    y, x = np.mgrid[0:n, 0:n]
    X, Y = (x + 0.5) / n * 2 - 1, 1 - (y + 0.5) / n * 2
    R = np.hypot(X, Y)
    th = np.mod(np.arctan2(Y, X) - theta0, 2 * np.pi)
    inside = (R >= r_in) & (R <= 1.0)
    col = np.clip(((R - r_in) / (1 - r_in) * (W - 1)).round().astype(int), 0, W - 1)
    row = np.clip(((1 - th / (2 * np.pi)) * H).astype(int), 0, H - 1)
    rgb = colorize(F[row, col], stops, lo if lo is not None else np.nanmin(F), hi if hi is not None else np.nanmax(F), bands)
    rgb[~inside] = hexrgb(bg).astype(np.uint8)
    Image.fromarray(rgb).resize((size, size), Image.LANCZOS).save(path)
    return path


class RingPlate(FlatPlate):
    def image(self, path, w, h=None, c=(0.0, 0.0)):
        m = ImageMobject(str(path))
        m.set_width(w) if h is None else m.set_width(w, stretch=True).set_height(h, stretch=True)
        return m.move_to([c[0], c[1], 0])

    def cache(self, name):
        BG_DIR.mkdir(exist_ok=True)
        return BG_DIR / f"{type(self).__name__}_{name}.png"
