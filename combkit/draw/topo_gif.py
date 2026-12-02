"""
topo_gif.py —— 拓撲字體的收縮動畫（GIF）：粗字母沿纖維收縮回細骨架，停一下，再長回來。數學在 combkit.topo_letters。
只用 numpy 和 PIL，不需要 ManimGL。

    ring_colors(stops, n)       沿邊界走一圈的 n 個顏色（stops 均勻分布、線性內插）
    RetractFrames(word, ...)    .frame(t) 回傳時間 t 的 PIL 圖（t = 0 是粗字母、t = 1 是骨架）
    loop_times(fps, hold0, move, hold1)   一輪的時間序列：停、收縮、停、長回來（cos 緩動）
    save_gif(frames, path, fps)  共用一份調色盤存成無限循環的 GIF

畫法：同一條邊界上相鄰兩條纖維夾出一個四邊形 (1−t)B_i、(1−t)B_{i+1}、T_{i+1}、T_i。纖維互不交叉，
所以這些四邊形剛好鋪滿收縮到 t 的粗字母，洞自然留空；每個四邊形依它在邊界上的位置上色，色帶就是纖維的走向。
"""
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw

from combkit import topo_letters as TL

SWEEP = ("#5FB0B7", "#5B8DEF", "#BB6BD9", "#EF5B5B", "#F2C14E", "#6FCF97", "#5FB0B7")


@lru_cache(maxsize=None)
def _fibres(ch):
    return TL.best_fibres(ch)


def _rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float)


def ring_colors(stops, n):
    S = np.array([_rgb(c) for c in stops])
    u = np.linspace(0, len(S) - 1, n, endpoint=False)
    k = np.minimum(u.astype(int), len(S) - 2)
    f = (u - k)[:, None]
    return [tuple(int(round(v)) for v in c) for c in (1 - f) * S[k] + f * S[k + 1]]


class RetractFrames:
    def __init__(self, word, size=(1200, 480), pad=70, ss=3, stops=SWEEP, bg="#10131C", bone="#F4EFE3", gap=0.34):
        self.size, self.ss, self.bg, self.bone = size, ss, bg, bone
        L, width = TL.word_layout(word, gap)
        allB = np.vstack([B + [dx, 0] for ch, dx in L for B, _ in _fibres(ch)])
        y0, y1 = allB[:, 1].min(), allB[:, 1].max()
        W, H = size
        s = min((W - 2 * pad) / width, (H - 2 * pad) / (y1 - y0)) * ss
        ox, oy = W * ss / 2 - s * width / 2, H * ss / 2 + s * (y0 + y1) / 2

        def px(P, dx):
            return np.column_stack([ox + s * (P[:, 0] + dx), oy - s * P[:, 1]])

        self.rings = [(px(B, dx), px(T, dx), ring_colors(stops, len(B))) for ch, dx in L for B, T in _fibres(ch)]
        self.bones = [px(P, dx) for ch, dx in L for P in TL.STROKES[ch]]
        self.bone_w = max(2, round(0.022 * s))

    def frame(self, t):
        W, H = self.size
        img = Image.new("RGB", (W * self.ss, H * self.ss), self.bg)
        d = ImageDraw.Draw(img)
        for B, T, cols in self.rings:
            A = TL.at_time(B, T, t)
            A1, T1 = np.roll(A, -1, axis=0), np.roll(T, -1, axis=0)
            for i in range(len(A)):
                d.polygon([tuple(A[i]), tuple(A1[i]), tuple(T1[i]), tuple(T[i])], fill=cols[i], outline=cols[i])
        r = self.bone_w / 2
        for P in self.bones:
            d.line([tuple(p) for p in P], fill=self.bone, width=self.bone_w, joint="curve")
            for x, y in (P[0], P[-1]):
                d.ellipse([x - r, y - r, x + r, y + r], fill=self.bone)
        return img.resize((W, H), Image.LANCZOS)


def loop_times(fps=25, hold0=0.6, move=1.6, hold1=0.6):
    n0, n1, nm = round(hold0 * fps), round(hold1 * fps), round(move * fps)
    go = [0.5 - 0.5 * np.cos(np.pi * k / nm) for k in range(1, nm)]
    return [0.0] * n0 + go + [1.0] * n1 + go[::-1]


def save_gif(frames, path, fps=25):
    """相同的連續格 PIL 會自動合併成較長的一格，總長不變。"""
    pal = frames[0].quantize(colors=255, method=Image.Quantize.MEDIANCUT)
    q = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
    q[0].save(path, save_all=True, append_images=q[1:], duration=round(1000 / fps), loop=0, disposal=1)
