"""
ell_art.py —— 有限域上的橢圓曲線（ellipart）的畫法：純色底、無光暈。

    ramp_rgb(t, cols)        t ∈ [0, 1] 的陣列 → RGB（多色線性內插）
    ramp_hex(cols, t)        單一值的版本（回傳 hex）
    bezier(p, q, bend, m)    p 到 q 的二次 Bézier 曲線（多重邊用）
    spring_layout(A, seed)   Fruchterman–Reingold 佈局（numpy），座標正規化到 [−1, 1]²
    EllPlate                 沿用 ModPlate；新增 dots（PIL 畫點）、segs（PIL 畫線段）
    PAL 新增 GARNET、CELADON、MALACHITE、SAFFRON

數學在 combkit/ell_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.mod_art import *  # noqa: F401,F403   （含 mod_art 以前的調色盤與畫法）
from combkit.draw.mod_art import ModPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "GARNET":    _flat("#170E13", "#F3E9E2", ["#F3E9E2", "#E0475B", "#F4A259", "#5B9E8D", "#F4E285", "#9D7BC4", "#64B6E0"], False),
    "CELADON":   _flat("#EEF2EA", "#1E2A26", ["#1E2A26", "#C8553D", "#2D7DD2", "#E89B2C", "#3E8E7E", "#8963BA", "#D97B93"]),
    "MALACHITE": _flat("#0B1A17", "#E6F0EA", ["#E6F0EA", "#F2C14E", "#4CB5AE", "#F78154", "#A7D676", "#B49FD8", "#5FA8D3"], False),
    "SAFFRON":   _flat("#F7F1E3", "#2A2118", ["#2A2118", "#D1495B", "#2E86AB", "#E09F3E", "#3B8B5A", "#7B5EA7", "#E07A5F"]),
})


def ramp_rgb(t, cols):
    C = np.array([hexrgb(c) for c in cols], float)
    t = np.clip(np.asarray(t, float), 0.0, 1.0) * (len(C) - 1)
    i = np.minimum(t.astype(int), len(C) - 2)
    f = (t - i)[..., None]
    return C[i] * (1 - f) + C[i + 1] * f


def ramp_hex(cols, t):
    t = min(max(float(t), 0.0), 1.0) * (len(cols) - 1)
    i = min(int(t), len(cols) - 2)
    return lerp_hex(cols[i], cols[i + 1], t - i)


def bezier(p, q, bend=0.0, m=24):
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = q - p
    c = (p + q) / 2 + bend * np.array([-d[1], d[0]])
    s = np.linspace(0, 1, m)[:, None]
    return (1 - s) ** 2 * p + 2 * s * (1 - s) * c + s ** 2 * q


def spring_layout(A, seed=0, it=800):
    n = len(A)
    W = (((A + A.T) > 0) & ~np.eye(n, dtype=bool)).astype(float)
    X = np.random.default_rng(seed).normal(size=(n, 2))
    k = 1.0 / np.sqrt(n)
    for s in range(it):
        D = X[:, None, :] - X[None, :, :]
        d = np.linalg.norm(D, axis=2) + 1e-9
        F = ((k * k / d ** 2)[..., None] * D).sum(1) - ((W * d / k)[..., None] * D).sum(1)
        L = np.linalg.norm(F, axis=1) + 1e-12
        t = 0.1 * (1 - s / it) + 0.002
        X += F / L[:, None] * np.minimum(L, t)[:, None]
    X -= X.mean(0)
    return X / np.abs(X).max()


class EllPlate(ModPlate):
    def dots(self, fr, name, P, cols, r=5.0):
        """P：資料座標 (n, 2)；cols：hex 的 list；r：4K 的像素半徑。"""
        P = np.asarray(P, float)

        def draw(img, dr, to_px, ss):
            X, Y = to_px(P[:, 0], P[:, 1])
            for x, y, c in zip(X, Y, cols):
                dr.ellipse([x - r * ss, y - r * ss, x + r * ss, y + r * ss], fill=tuple(int(v) for v in hexrgb(c)))
        self.pil(fr, name, draw)

    def segs(self, fr, name, S, cols, width=2.0, P=None, pcols=None, r=4.0):
        """S：線段 [(p, q)]（資料座標）；可另外在上面畫點 P。"""
        def draw(img, dr, to_px, ss):
            for (p, q), c in zip(S, cols):
                (x1, x2), (y1, y2) = to_px([p[0], q[0]], [p[1], q[1]])
                dr.line([x1, y1, x2, y2], fill=tuple(int(v) for v in hexrgb(c)), width=max(1, int(round(width * ss))))
            if P is not None:
                X, Y = to_px(np.asarray(P, float)[:, 0], np.asarray(P, float)[:, 1])
                for x, y, c in zip(X, Y, pcols):
                    dr.ellipse([x - r * ss, y - r * ss, x + r * ss, y + r * ss], fill=tuple(int(v) for v in hexrgb(c)))
        self.pil(fr, name, draw)
