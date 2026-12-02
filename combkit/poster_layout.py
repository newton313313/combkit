"""
poster_layout.py —— 海報的隨機版面（numpy，不 import manim）。座標是設計稿像素：左上角為原點、y 向下。

    stream(seed, k)                 第 k 層的亂數流；新增或刪掉別層不會影響這一層
    pick(rng, v)                    v 是 [最小, 最大] 就在中間均勻抽，是一個數字就照用
    inside(box, W, H)               長方形 (x, y, w, h) 在畫面內的面積比例
    disc_inside(c, r, W, H)         圓在畫面內的面積比例（數值積分）
    overlap(a, b)                   兩個長方形重疊的面積 ÷ 較小者的面積
    letters(word, aspect, W, H, rng, height, layout, bleed, max_overlap)
                                    → [(ch, (x, y, w, h))]；aspect(ch) 是字形墨跡的寬 ÷ 高，由呼叫的人給
    circles(W, H, rng, count, radius, bleed)   → [((cx, cy), r)]
    LAYOUTS                         zigzag（兩欄交錯，像 Nyamutsu 原海報）、scatter（亂撒）、line（一行）

每個物件至少要有 1 − bleed 的面積在畫面裡，否則重抽；字母之間的重疊不超過 max_overlap，放不下就縮小再試。
"""
from __future__ import annotations

import math

import numpy as np

LAYOUTS = ("zigzag", "scatter", "line")


def stream(seed: int, k: int) -> np.random.Generator:
    return np.random.default_rng([int(seed), int(k)])


def pick(rng, v):
    if isinstance(v, (list, tuple)):
        return float(rng.uniform(v[0], v[1]))
    return float(v)


def inside(box, W, H) -> float:
    x, y, w, h = box
    iw = max(0.0, min(x + w, W) - max(x, 0.0))
    ih = max(0.0, min(y + h, H) - max(y, 0.0))
    return iw * ih / (w * h)


def disc_inside(c, r, W, H, n=64) -> float:
    t = (np.arange(n) + 0.5) / n * 2 - 1
    X, Y = np.meshgrid(c[0] + r * t, c[1] + r * t)
    disc = t[None, :] ** 2 + t[:, None] ** 2 <= 1
    ok = (X >= 0) & (X <= W) & (Y >= 0) & (Y <= H)
    return float((disc & ok).sum() / disc.sum())


def overlap(a, b) -> float:
    iw = max(0.0, min(a[0] + a[2], b[0] + b[2]) - max(a[0], b[0]))
    ih = max(0.0, min(a[1] + a[3], b[1] + b[3]) - max(a[1], b[1]))
    return iw * ih / min(a[2] * a[3], b[2] * b[3])


def _ok(box, placed, W, H, bleed, max_overlap):
    return inside(box, W, H) >= 1 - bleed - 1e-9 and all(overlap(box, b) <= max_overlap for _, b in placed)


def letters(word, aspect, W, H, rng, height=(280, 420), layout="zigzag", bleed=0.35, max_overlap=0.12, tries=300):
    assert layout in LAYOUTS, layout
    chars = [c for c in word if not c.isspace()]
    n = len(chars)
    placed = []
    if layout == "line":
        widths = [aspect(c) for c in chars]
        h = min(pick(rng, height), 0.94 * W / (sum(widths) + 0.08 * (n - 1)))
        y = float(rng.uniform(0.08 * H, 0.92 * H - h))
        x = (W - h * (sum(widths) + 0.08 * (n - 1))) / 2
        for c, a in zip(chars, widths):
            placed.append((c, (x, y, a * h, h)))
            x += (a + 0.08) * h
        return placed
    rows = math.ceil(n / 2)
    for i, c in enumerate(chars):
        scale = 1.0
        for t in range(tries):
            if t and t % 60 == 0:
                scale *= 0.9                                   # 一直放不下就縮小
            h = pick(rng, height) * scale
            w = aspect(c) * h
            if layout == "zigzag":
                row, col = divmod(i, 2)
                cy = (row + 0.5) * H / rows + rng.uniform(-0.18, 0.18) * H / rows
                lo, hi = (-bleed * w, 0.55 * W - w) if col == 0 else (0.45 * W, W - (1 - bleed) * w)
                x = float(rng.uniform(lo, max(lo, hi)))
                box = (x, cy - h / 2, w, h)
            else:
                box = (float(rng.uniform(-bleed * w, W - (1 - bleed) * w)), float(rng.uniform(-bleed * h, H - (1 - bleed) * h)), w, h)
            if _ok(box, placed, W, H, bleed, max_overlap):
                break
        else:
            raise RuntimeError(f"放不下第 {i} 個字母 {c!r}：字高範圍太大或 max_overlap 太小")
        placed.append((c, box))
    return placed


def circles(W, H, rng, count=(3, 5), radius=(250, 520), bleed=0.6, tries=300):
    n = int(round(pick(rng, count))) if not isinstance(count, (list, tuple)) else int(rng.integers(count[0], count[1] + 1))
    out = []
    for _ in range(n):
        for _ in range(tries):
            r = pick(rng, radius)
            c = (float(rng.uniform(-r, W + r)), float(rng.uniform(-r, H + r)))
            if disc_inside(c, r, W, H) >= 1 - bleed:
                break
        else:
            raise RuntimeError("圓放不進畫面：半徑太大或 bleed 太小")
        out.append((c, r))
    return out


def check() -> bool:
    W, H = 1024, 1536
    asp = {c: 0.8 for c in "Nyamutsu"}.get
    assert abs(inside((-50, 0, 100, 100), W, H) - 0.5) < 1e-12 and inside((0, 0, 10, 10), W, H) == 1
    assert abs(disc_inside((0, 500), 100, W, H) - 0.5) < 0.02 and disc_inside((500, 500), 100, W, H) == 1
    assert overlap((0, 0, 10, 10), (5, 0, 10, 10)) == 0.5 and overlap((0, 0, 10, 10), (20, 0, 5, 5)) == 0
    for layout in LAYOUTS:
        for seed in range(12):
            a = letters("Nyamutsu", asp, W, H, stream(seed, 1), layout=layout)
            b = letters("Nyamutsu", asp, W, H, stream(seed, 1), layout=layout)
            assert a == b and "".join(c for c, _ in a) == "Nyamutsu"                       # 同一個種子同一個版面
            assert all(inside(box, W, H) >= 0.65 - 1e-9 for _, box in a)
            if layout != "line":
                assert all(overlap(p[1], q[1]) <= 0.12 for i, p in enumerate(a) for q in a[:i])
    assert letters("Nyamutsu", asp, W, H, stream(1, 1)) != letters("Nyamutsu", asp, W, H, stream(2, 1))
    assert letters("Nyamutsu", asp, W, H, stream(1, 1)) != letters("Nyamutsu", asp, W, H, stream(1, 2))  # 各層的亂數流不同
    for seed in range(12):
        C = circles(W, H, stream(seed, 0))
        assert 3 <= len(C) <= 5 and all(disc_inside(c, r, W, H) >= 0.4 - 1e-9 and 250 <= r <= 520 for c, r in C)
    return True


if __name__ == "__main__":
    assert check()
    print("poster_layout OK")
