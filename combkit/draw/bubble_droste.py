"""
bubble_droste.py —— 兩張「想事情」的圖互相塞進對方的對話氣泡，無限嵌套（德羅斯特效應）的靜止圖與無縫循環 GIF。
出自 projects/art/bubbleloop（2026-11-12）；只用 numpy、scipy、Pillow，不需要 manimgl。

輸入：兩張正方形 RGBA 圖（氣泡內部是透明的，用 alpha 當遮罩）；Pic 收路徑或 PIL Image。
做法：
    把「客圖」以相似變換放進「主圖」的氣泡：客圖座標 x_g = P + (x_h - C_h) / S
        C_h  主圖氣泡（最大的透明連通塊）的重心；S 縮放比；P 客圖上對準氣泡中心的那一點
    A 的氣泡裡放 B、B 的氣泡裡放 A …… 每一層都直接從原圖的 mipmap 金字塔取樣，不會越套越糊。
    主圖不透明的地方蓋住客圖；客圖超出正方形的部分當白色（P 要選得讓客圖的邊落在氣泡外）。
    兩層 A→B→A 合成一個縮放 S² 的相似變換，有固定點 F。
    GIF 的第 t 幀（0 ≤ t < 1）視窗 = F + S^(2t)·(W* − F)；W* 選得讓縮完一輪的視窗整個落在看得穿兩層氣泡的地方，t = 1 時剛好回到第一幀，無縫循環。

    Pic(path)                         讀圖、建金字塔、找氣泡重心
    Droste([A, B], scale, anchor)     render(window, size, start)、frame(t, size, start)、fixed_point(start)
    Droste.auto(pics, scale)          自動選 anchor：客圖右、下邊落在氣泡外，循環視窗夠大，臉露最多
    make(a, b, out)                   一次做完 still_a/b.png、loop.gif、loop_out.gif，以及壓到 5 MB 以下的 *_small.gif
    save_gif_small(frames, out)       同 save_gif，但縮小幀直到檔案小於 limit_mb
    save_gif(frames, out, fps)        8 幀拼圖取共用 256 色調色盤
    demo_pics(n)                      合成兩張測試圖（圓點人＋透明橢圓氣泡）
    check()                           自我測試：循環首尾一致、固定點、每層都有畫到
"""
from pathlib import Path

import numpy as np
from PIL import Image



class Pic:
    """一張圖：mipmap 金字塔（premultiplied RGBA，float32）與氣泡重心。"""

    def __init__(self, path):
        im = (path if isinstance(path, Image.Image) else Image.open(path)).convert("RGBA")
        a = np.asarray(im).astype(np.float32) / 255.0
        a[..., :3] *= a[..., 3:4]                      # premultiplied
        self.n = a.shape[0]
        assert a.shape[0] == a.shape[1], "要正方形的圖"
        self.pyr = [a]
        while self.pyr[-1].shape[0] > 8:
            b = self.pyr[-1]
            h = b.shape[0] // 2 * 2
            b = b[:h, :h]
            self.pyr.append(0.25 * (b[0::2, 0::2] + b[1::2, 0::2] + b[0::2, 1::2] + b[1::2, 1::2]))
        self.center, self.bbox = bubble_center(a[..., 3], bbox=True)

    def alpha(self, xy):
        """原圖座標 xy（N×2）的 alpha（最近鄰；圖外 = 1）。"""
        a = self.pyr[0][..., 3]
        j, i = np.floor(xy[:, 0]).astype(int), np.floor(xy[:, 1]).astype(int)
        inside = (i >= 0) & (i < self.n) & (j >= 0) & (j < self.n)
        out = np.ones(len(xy), np.float32)
        out[inside] = a[i[inside], j[inside]]
        return out

    def sample(self, x, y, spacing):
        """在原圖座標 (x, y) 取樣；spacing = 每個輸出像素對應幾個原圖像素（選 mipmap 層）。圖外當白色不透明。"""
        m = int(np.clip(np.floor(np.log2(max(spacing, 1.0))), 0, len(self.pyr) - 1))
        img = self.pyr[m]
        k = 2.0 ** m
        u, v = x / k - 0.5, y / k - 0.5                # 第 j 格的中心在原圖 (j + 0.5)·k
        n = img.shape[0]
        inside = (x >= 0) & (x < self.n) & (y >= 0) & (y < self.n)
        u = np.clip(u, 0, n - 1.001)
        v = np.clip(v, 0, n - 1.001)
        i0, j0 = np.floor(v).astype(int), np.floor(u).astype(int)
        fv, fu = (v - i0)[:, None], (u - j0)[:, None]
        c = (img[i0, j0] * (1 - fu) * (1 - fv) + img[i0, j0 + 1] * fu * (1 - fv)
             + img[i0 + 1, j0] * (1 - fu) * fv + img[i0 + 1, j0 + 1] * fu * fv)
        c[~inside] = 1.0
        return c


def bubble_center(alpha, bbox=False):
    """透明區（alpha < 0.5）裡最大的連通塊 = 氣泡內部；回傳它的重心 (x, y)（bbox=True 時再加外框 (x0, x1, y0, y1)）。"""
    from scipy import ndimage
    lab, n = ndimage.label(alpha < 0.5)
    assert n >= 1, "圖上沒有透明的氣泡"
    sizes = ndimage.sum(np.ones_like(alpha), lab, range(1, n + 1))
    ys, xs = np.nonzero(lab == 1 + int(np.argmax(sizes)))
    c = np.array([xs.mean(), ys.mean()])
    return (c, (xs.min(), xs.max() + 1, ys.min(), ys.max() + 1)) if bbox else c


class Droste:
    """pics = [A, B]：A 的氣泡放 B、B 的氣泡放 A。scale = S，anchor = P（客圖上對準氣泡中心的點，原圖座標）。"""

    def __init__(self, pics, scale=0.38, anchor=(600.0, 800.0), max_depth=40):
        self.pics, self.S, self.P, self.max_depth = pics, scale, np.asarray(anchor, float), max_depth

    @classmethod
    def auto(cls, pics, scale=0.38, min_loop=0.55, step=10.0):
        """自動選 anchor P（任意兩張「氣泡內透明」的圖都能用）：
            P_x  取氣泡重心的 x，但不超過上限（客圖右邊要落在氣泡右緣外，不然會有硬邊）
            P_y  從上限（客圖下邊落在氣泡下緣外）往上找，第一個讓兩個方向的循環視窗都 ≥ min_loop·n 的值；
                 P_y 越大，客圖越往上移，露出越多臉；找不到就取循環視窗最大的那個。"""
        n = pics[0].n
        assert all(p.n == n for p in pics), "兩張圖要一樣大"
        c = np.mean([p.center for p in pics], 0)
        bx = n - max((p.bbox[1] - p.center[0]) for p in pics) / scale
        by = n - max((p.bbox[3] - p.center[1]) for p in pics) / scale
        px = min(c[0], bx)
        best = None
        for py in np.arange(by, c[1] - step, -step):
            D = cls(pics, scale, (px, py))
            L = min(D.loop_window(0)[2], D.loop_window(1)[2])
            if best is None or L > best[0]:
                best = (L, D)
            if L >= min_loop * n:
                return D
        return best[1]

    def to_guest(self, host, xy):
        return self.P + (xy - self.pics[host].center) / self.S

    def to_host(self, host, xy):
        return self.pics[host].center + self.S * (xy - self.P)

    def fixed_point(self, start=0):
        """A→B→A 兩層合成的相似變換的固定點（在 start 圖的座標）。"""
        f = np.array([1000.0, 1000.0])
        for _ in range(200):                           # 收縮映射，迭代就收斂
            f = self.to_host(start, self.to_host(1 - start, f))
        return f

    def render(self, window, size, start=0):
        """window = (x0, y0, side)：start 圖座標裡的正方形視窗；輸出 size×size 的 RGB uint8。"""
        x0, y0, side = window
        g = (np.arange(size) + 0.5) / size * side
        X, Y = np.meshgrid(x0 + g, y0 + g)
        xy = np.stack([X.ravel(), Y.ravel()], 1)
        out = np.zeros((size * size, 3), np.float32)
        trans = np.ones(size * size, np.float32)
        idx = np.arange(size * size)
        spacing = side / size
        pic = start
        for _ in range(self.max_depth):
            c = self.pics[pic].sample(xy[:, 0], xy[:, 1], spacing)
            out[idx] += trans[idx, None] * c[:, :3]
            trans[idx] *= 1.0 - c[:, 3]
            keep = trans[idx] > 1e-3
            idx, xy = idx[keep], xy[keep]
            if len(idx) == 0:
                break
            xy = self.to_guest(pic, xy)
            spacing /= self.S
            pic = 1 - pic
        out += trans[:, None] * 1.0                    # 最深處（小於一個像素）當白色
        return (np.clip(out, 0, 1).reshape(size, size, 3) * 255 + 0.5).astype(np.uint8)

    def see_through(self, start, xy):
        """xy（start 圖座標）是否透過兩層氣泡看到第 2 層：start 透明，而且換到客圖後也透明。"""
        A, B = self.pics[start], self.pics[1 - start]
        ok = A.alpha(xy) < 0.5
        return ok & (B.alpha(self.to_guest(start, xy)) < 0.5)

    def loop_window(self, start=0, samples=64):
        """可以無縫循環的最大視窗 W*（固定點在視窗裡的相對位置和整張圖一樣）：
        要求 T(W*) = F + S²(W* − F) 整個落在「看得穿兩層氣泡」的區域，這樣縮完一輪的畫面就和第一幀一模一樣。"""
        n = self.pics[start].n
        f = self.fixed_point(start)
        u = f / n
        g = (np.arange(samples) + 0.5) / samples
        X, Y = np.meshgrid(g, g)
        rel = np.stack([X.ravel(), Y.ravel()], 1) - u
        lo, hi = 0.0, float(n)
        for _ in range(40):
            L = 0.5 * (lo + hi)
            pts = f + self.S ** 2 * L * rel
            if self.see_through(start, pts).all():
                lo = L
            else:
                hi = L
        L = lo * 0.98
        x0, y0 = f - L * u
        return (x0, y0, L)

    def frame(self, t, size, start=0, window=None):
        """循環的第 t 幀（0 ≤ t < 1）：視窗從 W*（loop_window）往固定點縮 S^(2t) 倍；t = 0 與 t = 1 相同。"""
        if window is None:
            window = self.loop_window(start)
        x0, y0, L = window
        f = self.fixed_point(start)
        z = self.S ** (2 * t)
        x0, y0 = f + z * (np.array([x0, y0]) - f)
        return self.render((x0, y0, L * z), size, start)


def save_gif(frames, out, fps=25, colors=256):
    ims = [Image.fromarray(f) for f in frames]
    pick = ims[:: max(1, len(ims) // 8)][:8]                           # 從 8 幀拼一張圖取共用調色盤（兩個角色的顏色都要有），避免閃爍
    w, h = pick[0].size
    mosaic = Image.new("RGB", (w * len(pick), h))
    for k, im in enumerate(pick):
        mosaic.paste(im, (w * k, 0))
    pal = mosaic.quantize(colors, method=Image.Quantize.MEDIANCUT)
    q = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in ims]
    q[0].save(out, save_all=True, append_images=q[1:], duration=round(1000 / fps), loop=0, optimize=True)
    return out


def save_gif_small(frames, out, fps=25, limit_mb=5.0, side=640):
    """同 save_gif，但把幀縮小到檔案小於 limit_mb（MB）：從邊長 side 起，每次縮 12%，直到夠小。幀數不變，循環照樣無縫。"""
    out = Path(out)
    big = [Image.fromarray(f) for f in frames]
    side = min(side, big[0].size[0])
    while True:
        small = [np.asarray(im.resize((side, side), Image.LANCZOS)) for im in big]
        save_gif(small, out, fps)
        if out.stat().st_size < limit_mb * 1e6 or side <= 160:
            return out, side
        side = int(side * 0.88)


def make(a_path, b_path, out, scale=0.38, anchor=None, still=2000, size=800, frames=72, fps=24, gif=True, stills=True,
         big=True, small=True, limit_mb=5.0):
    """一次做完：out/still_a.png、still_b.png（整張圖）、loop.gif（往裡放大）、loop_out.gif（往外拉遠），
    以及壓到 limit_mb 以下的 loop_small.gif、loop_out_small.gif。big=False 只做 _small 版。
    anchor=None 時自動選（Droste.auto）。回傳用到的 Droste。"""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pics = [Pic(a_path), Pic(b_path)]
    D = Droste.auto(pics, scale) if anchor is None else Droste(pics, scale, anchor)
    W = [D.loop_window(0), D.loop_window(1)]
    print(f"scale {D.S}  anchor ({D.P[0]:.0f}, {D.P[1]:.0f})  loop window {W[0][2]:.0f} / {pics[0].n}")
    if stills:
        for s, name in ((0, "a"), (1, "b")):
            p = out / f"still_{name}.png"
            Image.fromarray(D.render((0, 0, D.pics[s].n), still, s)).save(p)
            print("wrote", p)
    if gif:
        fr = [D.frame(i / frames, size, 0, W[0]) for i in range(frames)]
        for name, seq in (("loop", fr), ("loop_out", fr[::-1])):
            if big:
                p = out / f"{name}.gif"
                save_gif(seq, p, fps)
                print("wrote", p, f"{p.stat().st_size // 1024} KB")
            if small:
                p, side = save_gif_small(seq, out / f"{name}_small.gif", fps, limit_mb)
                print("wrote", p, f"{side}x{side}", f"{p.stat().st_size // 1024} KB")
    return D


def demo_pics(n=400):
    """兩張合成的測試圖：白底、左上透明橢圓氣泡（深色外框）、右下一個彩色圓臉。"""
    from PIL import ImageDraw
    out = []
    for face, line in (((190, 214, 180), (20, 60, 30)), ((196, 178, 220), (30, 20, 50))):
        im = Image.new("RGBA", (n, n), (255, 255, 255, 255))
        d = ImageDraw.Draw(im)
        d.ellipse([0.03 * n, 0.06 * n, 0.57 * n, 0.40 * n], fill=(0, 0, 0, 0), outline=line + (255,), width=max(2, n // 80))
        d.ellipse([0.45 * n, 0.40 * n, 1.25 * n, 1.20 * n], fill=face + (255,), outline=line + (255,), width=max(2, n // 80))
        d.ellipse([0.62 * n, 0.66 * n, 0.70 * n, 0.74 * n], fill=line + (255,))
        d.ellipse([0.84 * n, 0.66 * n, 0.92 * n, 0.74 * n], fill=line + (255,))
        out.append(im)
    return out


def check(verbose=True):
    A, B = (Pic(im) for im in demo_pics(400))
    D = Droste([A, B], 0.38, (120.0, 150.0))
    f = D.fixed_point(0)
    g = D.to_host(0, D.to_host(1, f))
    assert np.allclose(f, g, atol=1e-6), (f, g)
    f0 = D.frame(0.0, 160).astype(int)
    f1 = D.frame(1.0, 160).astype(int)
    assert np.abs(f0 - f1).mean() < 2.0, np.abs(f0 - f1).mean()        # 循環首尾一致
    assert D.loop_window(0)[2] > 0.1 * A.n                                # 循環視窗不是退化的
    fh = D.frame(0.5, 160).astype(int)
    assert np.abs(f0 - fh).mean() > 0.5, np.abs(f0 - fh).mean()           # 中間那幀真的不一樣
    Da = Droste.auto([A, B])
    assert min(Da.loop_window(0)[2], Da.loop_window(1)[2]) > 0.1 * A.n    # 自動選的參數也能循環
    import tempfile                                                       # _small 版真的壓到上限以下
    with tempfile.TemporaryDirectory() as td:
        fr = [D.frame(i / 6, 400) for i in range(6)]
        lim = save_gif(fr, Path(td) / "b.gif").stat().st_size * 0.7 / 1e6
        p, side = save_gif_small(fr, Path(td) / "s.gif", limit_mb=lim, side=400)
        assert p.stat().st_size < lim * 1e6 and side < 400, (p.stat().st_size, lim, side)
    big = D.render((0, 0, 400), 400)
    cx, cy = A.center.astype(int)
    assert (big[cy, cx] < 250).any() or (big[cy - 20:cy + 20, cx - 20:cx + 20] < 250).any()   # 氣泡裡有畫到下一層
    if verbose:
        print("bubble_droste check: OK (loop seamless, fixed point, nested)")
    return True


if __name__ == "__main__":
    check()
