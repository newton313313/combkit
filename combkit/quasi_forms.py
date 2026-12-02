"""
quasi_forms.py —— 準晶與非週期鋪磚（quasiart）的數學：de Bruijn 的多重網格（五重網格 → Penrose 菱形鋪磚，
四族 → Ammann–Beenker，n 族的一般情形）、頂點的提升與垂直空間（接受域）、頂點組態、繞射強度、
Robinson 三角形的 deflation、切割投影的 Fibonacci 鏈、代換字（Fibonacci、Tribonacci、銀比、Thue–Morse、
倍週期、Rudin–Shapiro）與因子複雜度、準週期的波干涉。

    multigrid(n, gamma, R)          n 族網格（奇數 n 用 n 個方向 2πj/n；偶數 n 用 n/2 個方向 2πj/n）在 |x| < R 內的交點
                                    → 菱形：(四個頂點, 方向對 (r, s), 頂點的整數座標 K)
    penrose(R)、ammann(R)            γ 取一般位置（Penrose 的 Σγ = 0）
    vertices(tiles)                 頂點、提升 K ∈ ℤⁿ、相鄰的菱形角
    vertex_types(tiles, r)          內部頂點的組態（角的循環序列，取最小的旋轉／鏡射代表）
    perp(K)                         Penrose 的垂直空間座標與指標 ΣK_j
    diffraction(P, kmax, m)         |Σ e^{ik·x}|²/N² 的格點值
    robinson(gen)                   Robinson 三角形 deflation（從 10 個三角形的輪子開始）
    fibonacci_cp(n)                 切割投影：ℤ² 中斜率 1/φ 的帶裡的點 → L/S 序列
    substitution(rules, start, n)   代換字的前 n 個字母
    complexity(w, n)                長度 n 的相異因子個數
    waves(X, Y, n, k)               Σ_j cos(k e_j·x)
    check()                         所有核對（含讀 data/quasi_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
PHI = (1 + math.sqrt(5)) / 2

# ---------------------------------------------------------------- 參數（quasiart 的 12 張）
PENROSE_GAMMA = (0.1123, 0.2271, 0.3412, -0.1539, -0.5267)
PENROSE_R = 26.0
AMMANN_GAMMA = (0.1531, 0.2763, 0.4127, 0.0719)
AMMANN_R = 20.0
GALLERY = (7, 9, 11, 12, 13, 15)
WORDS = ("fibonacci", "tribonacci", "silver", "thue_morse", "period_doubling", "rudin_shapiro")
RULES = {"fibonacci": {"0": "01", "1": "0"},
         "tribonacci": {"0": "01", "1": "02", "2": "0"},
         "silver": {"0": "001", "1": "0"},
         "thue_morse": {"0": "01", "1": "10"},
         "period_doubling": {"0": "01", "1": "00"}}
WORD_N = 10000



def directions(n):
    m = n if n % 2 else n // 2
    a = 2 * np.pi * np.arange(m) / n
    return np.c_[np.cos(a), np.sin(a)]


def multigrid(n, gamma, R):
    E = directions(n)
    m = len(E)
    gamma = np.asarray(gamma, float)
    assert len(gamma) == m
    tiles = []
    kmax = int(R) + 2
    for r in range(m):
        for s in range(r + 1, m):
            A = np.array([E[r], E[s]])
            det = np.linalg.det(A)
            if abs(det) < 1e-12:
                continue
            Ainv = np.linalg.inv(A)
            for kr in range(-kmax, kmax + 1):
                for ks in range(-kmax, kmax + 1):
                    x = Ainv @ np.array([kr - gamma[r], ks - gamma[s]])
                    if x @ x > R * R:
                        continue
                    K = np.ceil(E @ x + gamma).astype(np.int64)
                    corners = []
                    for dr, ds in ((0, 0), (1, 0), (1, 1), (0, 1)):
                        Kc = K.copy()
                        Kc[r], Kc[s] = kr + dr, ks + ds
                        corners.append(Kc)
                    P = np.array([Kc @ E for Kc in corners])
                    tiles.append((P, (r, s), np.array(corners)))
    return tiles


@lru_cache(maxsize=None)
def penrose(R=PENROSE_R):
    return multigrid(5, PENROSE_GAMMA, R)


@lru_cache(maxsize=None)
def ammann(R=AMMANN_R):
    return multigrid(8, AMMANN_GAMMA, R)


def tile_kind(n, rs):
    """菱形的形狀編號 1, 2, …：奇數 n 時兩個方向的夾角是 2πd/n，偶數 n（n/2 個方向）時是 πd/(n/2)·…；
    夾角 θ 與 π − θ 是同一種菱形，所以奇數取 min(d, n − d)、偶數取 min(d, n/2 − d)。"""
    r, s = rs
    m = n if n % 2 else n // 2
    d = (s - r) % m
    return min(d, m - d)


def vertices(tiles):
    """頂點（以整數提升 K 為鍵）：位置、K、以及每個相鄰菱形在這個頂點的角（弧度）。"""
    V = {}
    for P, rs, Ks in tiles:
        for i in range(4):
            key = tuple(int(x) for x in Ks[i])
            a, b = P[i - 1] - P[i], P[(i + 1) % 4] - P[i]
            ang = math.acos(np.clip(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)), -1, 1))
            mid = math.atan2(*(a / np.linalg.norm(a) + b / np.linalg.norm(b))[::-1])
            if key not in V:
                V[key] = [P[i], []]
            V[key][1].append((mid, ang))
    return V


def _canon(seq):
    seq = list(seq)
    cands = []
    for s in (seq, seq[::-1]):
        for i in range(len(s)):
            cands.append(tuple(s[i:] + s[:i]))
    return min(cands)


def vertex_types(tiles, rmax, unit=math.pi / 5):
    V = vertices(tiles)
    types = {}
    pos = {}
    for key, (p, corners) in V.items():
        if p @ p > rmax * rmax:
            continue
        tot = sum(a for _, a in corners)
        if abs(tot - 2 * math.pi) > 1e-6:
            continue                                               # 邊界上的頂點
        seq = [int(round(a / unit)) for _, a in sorted(corners)]
        t = _canon(seq)
        types[t] = types.get(t, 0) + 1
        pos[key] = (p, t)
    return types, pos


def perp(K):
    """Penrose：垂直空間 Σ K_j e_j^⊥（e_j^⊥ 的角是 4πj/5）與指標 Σ K_j。"""
    K = np.asarray(K, float)
    a = 4 * np.pi * np.arange(5) / 5
    return K @ np.c_[np.cos(a), np.sin(a)], int(round(K.sum()))


def diffraction(P, kmax, m=301):
    P = np.asarray(P, np.float32)
    ks = np.linspace(-kmax, kmax, m).astype(np.float32)
    KX, KY = np.meshgrid(ks, ks)
    kx, ky = KX.ravel(), KY.ravel()
    re = np.zeros(kx.shape, np.float64)
    im = np.zeros(kx.shape, np.float64)
    for c in range(0, len(P), 512):
        Q = P[c:c + 512]
        ph = np.outer(kx, Q[:, 0]) + np.outer(ky, Q[:, 1])
        re += np.cos(ph).sum(1)
        im += np.sin(ph).sum(1)
    I = (re * re + im * im) / len(P) ** 2
    return ks, I.reshape(m, m)


def robinson(gen):
    """Robinson 三角形（0：細的半菱形、1：粗的半菱形），由 10 個 0 型三角形的輪子開始。"""
    tris = []
    for i in range(10):
        b = complex(math.cos((2 * i - 1) * math.pi / 10), math.sin((2 * i - 1) * math.pi / 10))
        c = complex(math.cos((2 * i + 1) * math.pi / 10), math.sin((2 * i + 1) * math.pi / 10))
        if i % 2 == 0:
            b, c = c, b
        tris.append((0, 0j, b, c))
    for _ in range(gen):
        new = []
        for col, A, B, C in tris:
            if col == 0:
                P = A + (B - A) / PHI
                new += [(0, C, P, B), (1, P, C, A)]
            else:
                Q = B + (A - B) / PHI
                Rr = B + (C - B) / PHI
                new += [(1, Rr, C, A), (1, Q, Rr, B), (0, Rr, Q, A)]
        tris = new
    return tris


def substitution(rules, start, n):
    w = start
    while len(w) < n:
        w = "".join(rules[ch] for ch in w)
    return w[:n]


def rudin_shapiro(n):
    out = []
    for k in range(n):
        c = 0
        b = bin(k)[2:]
        for i in range(len(b) - 1):
            if b[i] == "1" and b[i + 1] == "1":
                c += 1
        out.append("0" if c % 2 == 0 else "1")
    return "".join(out)


def word(name, n=WORD_N):
    if name == "rudin_shapiro":
        return rudin_shapiro(n)
    return substitution(RULES[name], "0", n)


def floor_k_alpha(k):
    """⌊kα⌋，α = 2 − φ = 1/φ²：用 ⌊kφ⌋ = (k + ⌊√(5k²)⌋)//2 精確計算（整數運算）。"""
    if k == 0:
        return 0
    return 2 * k - (k + math.isqrt(5 * k * k)) // 2 - 1


def fibonacci_cp(n):
    """切割投影：ℤ² 中沿斜率 1/φ 的直線、寬度 |e₁·v| + |e₂·v| 的帶裡的格點路徑。
    這條路徑的步伐是特徵 Sturmian 字 s_k = ⌊(k+2)α⌋ − ⌊(k+1)α⌋（α = 1/φ²），也就是 Fibonacci 字（'0' = 橫、'1' = 直）；
    截距正好落在窗口邊界上，所以用整數算 ⌊kα⌋，不用浮點的窗口判斷。回傳 (序列, 路徑上的格點, (u, v, 截距, 寬度))。"""
    seq = "".join(str(floor_k_alpha(k + 2) - floor_k_alpha(k + 1)) for k in range(n))
    steps = np.array([[1, 0] if ch == "0" else [0, 1] for ch in seq])
    pts = np.r_[[[0, 0]], np.cumsum(steps, axis=0)]
    u = np.array([PHI, 1.0]) / math.hypot(PHI, 1)          # 平行方向（斜率 1/φ）
    v = np.array([-1.0, PHI]) / math.hypot(PHI, 1)         # 垂直方向
    width = abs(np.array([1.0, 0.0]) @ v) + abs(np.array([0.0, 1.0]) @ v)
    t = pts @ v
    off = float(t.min())
    assert t.max() < off + width + 1e-9
    return seq, pts, (u, v, off, width)


def complexity(w, n):
    return len({w[i:i + n] for i in range(len(w) - n + 1)})


def waves(X, Y, n=5, k=2 * np.pi):
    E = directions(n) if n % 2 else directions(n)
    out = np.zeros_like(X)
    for e in E:
        out += np.cos(k * (X * e[0] + Y * e[1]))
    return out


# ================================================================ 核對
def _sage():
    p = DATA / "quasi_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/quasi_forms_sage.json missing"
    g = 0
    for name in WORDS:
        w = word(name, S["n"])
        assert w == S["words"][name], name
        for k in range(1, 13):
            assert complexity(w[:2000], k) == S["complexity"][name][k - 1], (name, k)
    cp, pts, _ = fibonacci_cp(S["n"])
    assert cp == S["words"]["fibonacci"]                          # 切割投影 = 代換 = Sage
    g += 1
    for gen in range(1, 9):
        T = robinson(gen)
        c0 = sum(1 for t in T if t[0] == 0)
        c1 = len(T) - c0
        assert (c0, c1) == (10 * S["fib"][2 * gen - 1], 10 * S["fib"][2 * gen]), (gen, c0, c1)
    g += 1
    # 第二種算法：Penrose 的性質
    tiles = penrose(14.0)
    kinds = [tile_kind(5, rs) for P, rs, Ks in tiles]
    thick, thin = kinds.count(1), kinds.count(2)
    types, pos = vertex_types(tiles, 10.0)
    assert len(types) == 7, types                                  # 內部頂點的角排列：觀察到 7 種（不是定理，是回歸測試）
    for key, (p, t) in pos.items():
        q, idx = perp(key)
        assert idx in (1, 2, 3, 4), idx
    # 每條內部的邊恰好被兩個菱形共用
    edges = {}
    for P, rs, Ks in tiles:
        for i in range(4):
            e = tuple(sorted((tuple(Ks[i]), tuple(Ks[(i + 1) % 4]))))
            edges[e] = edges.get(e, 0) + 1
    assert max(edges.values()) == 2
    big = penrose(PENROSE_R)
    kk = [tile_kind(5, rs) for P, rs, Ks in big]
    assert abs(kk.count(1) / kk.count(2) - PHI) < 0.02, kk.count(1) / kk.count(2)
    ka = [tile_kind(8, rs) for P, rs, Ks in ammann(24.0)]
    assert abs(ka.count(1) / ka.count(2) - math.sqrt(2)) < 0.03, ka.count(1) / ka.count(2)   # Ammann–Beenker：菱形：正方形 → √2
    g += 1
    print(f"quasi_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
