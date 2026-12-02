"""
chroma.py —— 色差（chromatic aberration）的合成（numpy＋scipy，不 import manim）。

做法是先有每一層的遮罩（0–1 的覆蓋率），合成時 R、G、B 三個通道各用一份位移過的遮罩：
R 往 angle 方向移 amount 像素、B 往反方向、G 不動。最後整張圖可以再加鏡頭式的放射狀色差。

    channel_shift(mask, amount, angle)   回傳 (R, G, B) 三份遮罩；amount 是像素、angle 是度（0 = 往右，90 = 往上）
    composite(bg, layers, shape)         layers = [(mask, color, amount, angle[, opacity, blend])]，由下往上疊；回傳 H×W×3 的 float（0–255）
    Canvas(bg, shape).add(mask, color, amount, angle, opacity, blend)   同上，但一次只要一層的遮罩；.img 是結果
    BLENDS               normal（蓋上去）、multiply（變暗：相乘）、screen（變亮：反相相乘再反相）
    radial(img, amount)                  放射狀色差：R 從中心往外放大、B 縮小，畫面四角的位移是 amount 像素
    to_uint8(img)

遮罩邊緣外的部分沿用邊上的值（mode = "nearest"），所以超出畫面的字母位移後不會在邊上露出一條縫。
"""
from __future__ import annotations

import math

import numpy as np


def channel_shift(mask, amount, angle=0.0):
    from scipy.ndimage import shift
    if amount == 0:
        return mask, mask, mask
    dx, dy = amount * math.cos(math.radians(angle)), -amount * math.sin(math.radians(angle))   # 影像的 y 向下
    R = shift(mask, (dy, dx), order=1, mode="nearest")
    B = shift(mask, (-dy, -dx), order=1, mode="nearest")
    return R, mask, B


def _rgb(c):
    if isinstance(c, str):
        h = c.lstrip("#")
        return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float)
    return np.asarray(c, float)


BLENDS = ("normal", "multiply", "screen")


class Canvas:
    """一層一層疊：add() 之後遮罩就可以丟掉，所以層數不受記憶體限制。"""

    def __init__(self, bg, shape):
        self.img = np.empty((*shape, 3))
        self.img[:] = _rgb(bg)

    def add(self, mask, color, amount=0.0, angle=0.0, opacity=1.0, blend="normal"):
        assert blend in BLENDS, blend
        col = _rgb(color)
        for k, m in enumerate(channel_shift(np.clip(mask, 0, 1) * opacity, amount, angle)):
            old = self.img[..., k]
            new = col[k] if blend == "normal" else old * col[k] / 255 if blend == "multiply" else 255 - (255 - old) * (255 - col[k]) / 255
            self.img[..., k] = old * (1 - m) + new * m
        return self


def composite(bg, layers, shape):
    """layers 的每一項是 (mask, color, amount, angle) 或再加 (opacity, blend)。"""
    c = Canvas(bg, shape)
    for L in layers:
        c.add(*L)
    return c.img


def radial(img, amount):
    from scipy.ndimage import map_coordinates
    if amount == 0:
        return img
    H, W = img.shape[:2]
    cy, cx = (H - 1) / 2, (W - 1) / 2
    k = amount / math.hypot(cx, cy)
    Y, X = np.mgrid[0:H, 0:W].astype(float)
    out = img.copy()
    for ch, s in ((0, 1 + k), (2, 1 - k)):          # R 放大 = 取樣點往中心縮
        out[..., ch] = map_coordinates(img[..., ch], [cy + (Y - cy) / s, cx + (X - cx) / s], order=1, mode="nearest")
    return out


def to_uint8(img):
    return np.uint8(np.clip(np.rint(img), 0, 255))


def check() -> bool:
    rng = np.random.default_rng(1)
    m = np.zeros((40, 60))
    m[10:30, 20:40] = 1.0
    R, G, B = channel_shift(m, 3, 0)
    assert np.array_equal(G, m) and np.allclose(R[:, 23:43], m[:, 20:40]) and np.allclose(B[:, 17:37], m[:, 20:40])
    R, _, B = channel_shift(m, 2, 90)                                      # 往上：R 的列號變小
    assert np.allclose(R[8:28], m[10:30]) and np.allclose(B[12:32], m[10:30])
    img0 = composite("#102030", [(m, "#FF8000", 0, 0)], m.shape)
    assert np.allclose(img0[15, 25], [255, 128, 0]) and np.allclose(img0[0, 0], [16, 32, 48])
    img1 = composite("#102030", [(m, "#FF8000", 3, 0)], m.shape)
    assert np.allclose(img1[15, 21], [16, 128, 0]) and np.allclose(img1[15, 41], [255, 32, 48])   # 左緣偏藍、右緣偏紅
    base = composite("#102030", [], m.shape)
    assert np.allclose(composite("#102030", [(m, "#FF8000", 0, 0, 0.0, "normal")], m.shape), base)          # 透明度 0 = 沒這層
    half = composite("#102030", [(m, "#FF8000", 0, 0, 0.5, "normal")], m.shape)
    assert np.allclose(half[15, 25], ([16, 32, 48] + np.array([255, 128, 0])) / 2)                         # 0.5 = 兩色平均
    assert np.allclose(composite("#102030", [(m, "#FFFFFF", 0, 0, 1, "multiply")], m.shape), base)       # 乘白色不變
    assert np.allclose(composite("#102030", [(m, "#000000", 0, 0, 1, "screen")], m.shape), base)         # screen 黑色不變
    mul = composite("#808080", [(m, "#808080", 0, 0, 1, "multiply")], m.shape)
    assert np.allclose(mul[15, 25], 128 * 128 / 255) and np.allclose(mul[0, 0], 128)
    c = Canvas("#102030", m.shape).add(m, "#FF8000", 3, 0).add(m, "#000000", 0, 0, 0.25)
    assert np.allclose(c.img, composite("#102030", [(m, "#FF8000", 3, 0), (m, "#000000", 0, 0, 0.25, "normal")], m.shape))
    x = rng.random((50, 70, 3)) * 255
    assert np.array_equal(radial(x, 0), x)
    y = radial(x, 4)
    assert np.allclose(y[..., 1], x[..., 1]) and abs(y[24, 34, 0] - x[24, 34, 0]) < 1e-6 + 255 * 0.2
    edge = np.zeros((51, 71, 3))
    edge[:, 60:] = 255
    r = radial(edge, 5)
    assert r[25, 60, 0] < 255 and r[25, 59, 2] > 0                       # 右側：R 放大，邊界往外退；B 縮小，邊界往內伸
    return True


if __name__ == "__main__":
    assert check()
    print("chroma OK")
