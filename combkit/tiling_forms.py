"""
tiling_forms.py —— 北極圈（tilingart）的數學：Aztec 鑽石的均勻隨機骨牌鋪磚（domino shuffling，Elkies–Kuperberg–Larsen–Propp）、
六邊形的均勻隨機菱形鋪磚（盒子裡的平面分割，monotone coupling from the past）、鋪磚個數（Kasteleyn、MacMahon）。

座標：格子的方格以左下角 (x, y) 表示（y 往上）。order n 的 Aztec 鑽石 = { (x, y) : |x + ½| + |y + ½| ≤ n }。
骨牌 (x, y, "h") 佔 (x, y)、(x+1, y)；(x, y, "v") 佔 (x, y)、(x, y+1)。
在 order n，橫的骨牌若左格的 x + y + n 是偶數就是 N（往上走）、否則是 S；直的骨牌若上格的 x + y + n 是偶數就是 W、否則是 E。

    aztec(n, seed)                 均勻隨機的 order n 鋪磚：list of (x, y, 方向, 種類)，方向 ∈ {N, S, E, W}
    aztec_grid(tiling, n)          (2n, 2n) 的整數陣列：每格的方向編號（0 N、1 S、2 E、3 W，−1 在鑽石外）；第 0 列是最上面
    frozen(grid)                   四個角上同一方向的凍結區（從角落 flood fill）
    aztec_count(n)                 2^(n(n+1)/2)
    kasteleyn_aztec(n)             Kasteleyn 矩陣（黑格 × 白格，橫邊 1、直邊 i），|det| = 鋪磚數
    rect_count(m, n)               m × n 矩形的骨牌鋪磚數（Kasteleyn 的乘積公式，mpmath 60 位數後取整）
    plane_partition(a, b, c, seed) a × b 的平面分割（值 ≤ c，往右、往下不增），均勻隨機（CFTP）
    macmahon(a, b, c)              盒子 a × b × c 裡的平面分割個數 ∏ (i+j+k−1)/(i+j+k−2)
    lozenges(H, c)                 平面分割 → 菱形（三種方向的平行四邊形）的頂點，給畫圖用
    arctic(t)                      Aztec 鑽石的北極圓（縮放到 |x| + |y| ≤ 1 的鑽石：x² + y² = ½）
    check()                        所有核對（含讀 data/tiling_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（tilingart 的 12 張）
HERO_N, HERO_SEED = 200, 1
GROWTH = (4, 8, 16, 32, 64, 128)
DENSITY_N, DENSITY_SAMPLES = 100, 24
FLUCT_N, FLUCT_SAMPLES = 160, 6
BOX = (30, 30, 30)
BOXES = ((12, 20, 28), (24, 24, 8), (8, 30, 18), (20, 20, 20))
KAST_N = 4
RECT_MAX = 12

DIRS = "NSEW"


# ================================================================ Aztec 鑽石
def _in_aztec(x, y, n):
    return abs(x + 0.5) + abs(y + 0.5) <= n


def _dir(d, n):
    x, y, k = d
    if k == "h":
        return "N" if (x + y + n) % 2 == 0 else "S"
    return "W" if (x + y + 1 + n) % 2 == 0 else "E"


def aztec(n, seed=0):
    rng = np.random.default_rng(seed)
    tiles = set()
    for m in range(0, n):
        # 1. 刪掉相撞的一對（S 在 N 上面、E 在 W 左邊）
        by = {}
        for d in tiles:
            by[d] = _dir(d, m)
        dead = set()
        for d, t in by.items():
            x, y, k = d
            if t == "S" and k == "h":
                o = (x, y - 1, "h")
                if by.get(o) == "N":
                    dead.add(d)
                    dead.add(o)
            elif t == "E" and k == "v":
                o = (x + 1, y, "v")
                if by.get(o) == "W":
                    dead.add(d)
                    dead.add(o)
        # 2. 滑動
        moved = set()
        for d, t in by.items():
            if d in dead:
                continue
            x, y, k = d
            dx, dy = {"N": (0, 1), "S": (0, -1), "E": (1, 0), "W": (-1, 0)}[t]
            moved.add((x + dx, y + dy, k))
        # 3. 填空的 2×2
        occ = set()
        for x, y, k in moved:
            occ.add((x, y))
            occ.add((x + 1, y) if k == "h" else (x, y + 1))
        M = m + 1
        for y in range(M - 1, -M - 1, -1):
            for x in range(-M, M):
                if not _in_aztec(x, y, M) or (x, y) in occ:
                    continue
                blk = [(x, y), (x + 1, y), (x, y - 1), (x + 1, y - 1)]
                assert all(_in_aztec(*c, M) and c not in occ for c in blk), (m, x, y)
                if rng.random() < 0.5:
                    moved.add((x, y, "h"))
                    moved.add((x, y - 1, "h"))
                else:
                    moved.add((x, y - 1, "v"))
                    moved.add((x + 1, y - 1, "v"))
                occ.update(blk)
        tiles = moved
    return [(x, y, _dir((x, y, k), n), k) for x, y, k in sorted(tiles)]


def aztec_grid(tiling, n):
    G = np.full((2 * n, 2 * n), -1, int)
    for x, y, t, k in tiling:
        v = DIRS.index(t)
        for cx, cy in ((x, y), (x + 1, y) if k == "h" else (x, y + 1)):
            G[n - 1 - cy, cx + n] = v
    return G


def frozen(G):
    """四個角的凍結區：從鑽石的頂端（N）、底端（S）、右端（E）、左端（W）開始，同方向的格子 flood fill。"""
    from scipy.ndimage import label
    n = G.shape[0] // 2
    F = np.zeros(G.shape, bool)
    seeds = {0: (0, n - 1), 1: (2 * n - 1, n - 1), 2: (n - 1, 2 * n - 1), 3: (n - 1, 0)}
    for v, (r, c) in seeds.items():
        lab, _ = label(G == v)
        if G[r, c] == v:
            F |= lab == lab[r, c]
    return F


def aztec_count(n):
    return 2 ** (n * (n + 1) // 2)


def kasteleyn_aztec(n):
    """黑格（x + y 偶數）× 白格；鄰格是橫的給 1、直的給 i。"""
    cells = [(x, y) for x in range(-n, n) for y in range(-n, n) if _in_aztec(x, y, n)]
    B = [c for c in cells if (c[0] + c[1]) % 2 == 0]
    W = [c for c in cells if (c[0] + c[1]) % 2 == 1]
    wi = {c: k for k, c in enumerate(W)}
    K = np.zeros((len(B), len(W)), complex)
    for i, (x, y) in enumerate(B):
        for dx, dy, w in ((1, 0, 1), (-1, 0, 1), (0, 1, 1j), (0, -1, 1j)):
            j = wi.get((x + dx, y + dy))
            if j is not None:
                K[i, j] = w
    return K, B, W


def rect_count(m, n):
    if (m * n) % 2:
        return 0
    import mpmath as mp
    mp.mp.dps = 60
    v = mp.mpf(1)
    for j in range(1, math.ceil(m / 2) + 1):
        for k in range(1, math.ceil(n / 2) + 1):
            v *= 4 * mp.cos(mp.pi * j / (m + 1)) ** 2 + 4 * mp.cos(mp.pi * k / (n + 1)) ** 2
    return int(mp.nint(v))


def arctic(t):
    return np.c_[np.cos(t), np.sin(t)] / math.sqrt(2)


# ================================================================ 平面分割（CFTP）
def _sweep(H, U, c):
    """一次 heat-bath（先 i + j 偶的格子、再奇的），H 是 (a, b)，往右、往下不增，0 ≤ H ≤ c。U：(2, a, b)。"""
    a, b = H.shape
    I, J = np.indices(H.shape)
    for par in (0, 1):
        P = np.pad(H, 1, constant_values=0)
        P[0, :] = c
        P[:, 0] = c
        P[0, 0] = c
        up, left = P[:-2, 1:-1], P[1:-1, :-2]
        down, right = P[2:, 1:-1], P[1:-1, 2:]
        hi = np.minimum(np.minimum(up, left), c)
        lo = np.maximum(down, right)
        new = lo + np.floor(U[par] * (hi - lo + 1)).astype(int)
        m = (I + J) % 2 == par
        H = np.where(m, new, H)
    return H


def plane_partition(a, b, c, seed=0):
    """均勻隨機（coupling from the past）：從全 c 與全 0 兩個極端同時跑，用同一串亂數，直到相遇。"""
    T = 64
    while True:
        rngs = []
        top = np.full((a, b), c)
        bot = np.zeros((a, b), int)
        # 時間 −T … −1，分成 [−T, −T/2)、…、[−64, 0) 幾段；每一段用自己的種子，加長時重用後面幾段
        blocks = []
        t = T
        while t >= 64:
            blocks.append(t)
            t //= 2
        for t in blocks:
            rng = np.random.default_rng([seed, t])
            steps = t // 2 if t > 64 else 64
            for _ in range(steps):
                U = rng.random((2, a, b))
                top = _sweep(top, U, c)
                bot = _sweep(bot, U, c)
        if np.array_equal(top, bot):
            return top, T
        T *= 2


def macmahon(a, b, c):
    v = Fraction(1)
    for i in range(1, a + 1):
        for j in range(1, b + 1):
            for k in range(1, c + 1):
                v *= Fraction(i + j + k - 1, i + j + k - 2)
    assert v.denominator == 1
    return v.numerator


def lozenges(H, c):
    """平面分割 H（a × b）的立方體堆疊，在等角投影下的三種菱形（頂面、左面、右面）。
    回傳 (頂面 list, 左面 list, 右面 list)，每個是 4 個 2 維頂點。投影：(i, j, k) ↦ (√3/2 (j − i), k − (i + j)/2)。"""
    a, b = H.shape
    s3 = math.sqrt(3) / 2

    def P(i, j, k):
        return (s3 * (j - i), k - (i + j) / 2)
    top, left, right = [], [], []
    for j in range(b):                                  # 後牆（i = 0 那一側）露出的部分：高度 H[0, j] … c
        for k in range(H[0, j], c):
            left.append([P(0, j, k), P(0, j + 1, k), P(0, j + 1, k + 1), P(0, j, k + 1)])
    for i in range(a):                                  # 另一面後牆（j = 0）
        for k in range(H[i, 0], c):
            right.append([P(i, 0, k), P(i + 1, 0, k), P(i + 1, 0, k + 1), P(i, 0, k + 1)])
    for i in range(a):
        for j in range(b):
            h = H[i, j]
            top.append([P(i, j, h), P(i, j + 1, h), P(i + 1, j + 1, h), P(i + 1, j, h)])
            # 往下（i+1）方向露出的面：高度從 H[i+1, j] 到 h
            hd = H[i + 1, j] if i + 1 < a else 0
            for k in range(hd, h):
                left.append([P(i + 1, j, k), P(i + 1, j + 1, k), P(i + 1, j + 1, k + 1), P(i + 1, j, k + 1)])
            hr = H[i, j + 1] if j + 1 < b else 0
            for k in range(hr, h):
                right.append([P(i, j + 1, k), P(i + 1, j + 1, k), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)])
    return top, left, right


# ================================================================ 核對
def _sage():
    p = DATA / "tiling_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def _valid_aztec(tiling, n):
    cells = set()
    for x, y, t, k in tiling:
        for c in ((x, y), (x + 1, y) if k == "h" else (x, y + 1)):
            assert c not in cells and _in_aztec(*c, n)
            cells.add(c)
    return len(cells) == 2 * n * (n + 1)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/tiling_forms_sage.json missing"
    g = 0
    for n, cnt in S["aztec_count"].items():
        n = int(n)
        assert aztec_count(n) == cnt
        if n <= 6:
            K, B, W = kasteleyn_aztec(n)
            assert abs(abs(np.linalg.det(K)) - cnt) < 1e-6 * cnt, n
    for key, cnt in S["rect"].items():
        m, n = map(int, key.split("x"))
        assert rect_count(m, n) == cnt, key
    for key, cnt in S["macmahon"].items():
        a, b, c = map(int, key.split("x"))
        assert macmahon(a, b, c) == cnt, key
    g += 1
    # 均勻性：order 2（8 種）與 order 3（64 種）的經驗分佈，卡方檢定（固定種子）
    from collections import Counter
    for n, N_ in ((2, 8000), (3, 16000)):
        C = Counter(tuple(aztec(n, 1000 + s)) for s in range(N_))
        assert len(C) == aztec_count(n), (n, len(C))
        e = N_ / aztec_count(n)
        chi2 = sum((v - e) ** 2 / e for v in C.values())
        df = aztec_count(n) - 1
        assert chi2 < df + 5 * math.sqrt(2 * df), (n, chi2, df)
    for n in (1, 5, 30):
        assert _valid_aztec(aztec(n, 7), n)
    # 平面分割：合法、在盒子裡；2×2×2 的 20 種的經驗分佈
    H, T = plane_partition(*BOX[:2], BOX[2], 3)
    assert (np.diff(H, axis=0) <= 0).all() and (np.diff(H, axis=1) <= 0).all() and H.max() <= BOX[2] and H.min() >= 0
    C = Counter(tuple(plane_partition(2, 2, 2, s)[0].ravel()) for s in range(4000))
    assert len(C) == macmahon(2, 2, 2) == 20
    chi2 = sum((v - 200) ** 2 / 200 for v in C.values())
    assert chi2 < 19 + 5 * math.sqrt(38), chi2
    top, left, right = lozenges(H, BOX[2])
    a, b, c = BOX                                       # 三種菱形各有 ab、bc、ca 個（菱形鋪磚的不變量）
    assert len(top) == a * b and len(left) == c * b and len(right) == c * a
    g += 1
    print(f"tiling_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
