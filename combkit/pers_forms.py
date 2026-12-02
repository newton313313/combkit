"""
pers_forms.py —— 持續同調的條碼（persart）的數學：點雲（圓、8 字形、環面、Klein 瓶、球面、三個圓）、
Vietoris–Rips 過濾、Z/2 係數的持續同調（邊界矩陣約化，欄用 Python 整數當位元集合，clearing）、Betti 曲線、一維函數的 sublevel 持續。

點雲用固定的線性同餘亂數產生（lcg(seed, k)），SageMath 腳本用同一個公式重建同一組點。
Rips 的濾值 = 邊長（兩點距離）；單純形的濾值 = 最長的邊。

    lcg(seed, k)                     k 個 [0, 1) 的亂數：x ← (1103515245 x + 12345) mod 2^31
    circle(n, noise, seed, r, c)、figure8(n, noise, seed)、torus(n, seed)、klein(n, seed)、sphere(n, seed)、
    three_circles(n, seed)           點雲（n × 維數）
    maxmin(P, k)                     最遠點取樣（從第 0 點開始）
    rips(P, rmax, maxdim)            濾值 ≤ rmax 的單純形（到 maxdim 維）：list of (濾值, 維數, 頂點 tuple)
    persistence(P, rmax, maxdim)     條碼：{維數: [(出生, 死亡)]}，到 rmax 還活著的死亡是 inf
    betti(bars, r)                   半徑 r 時的 Betti 數
    sublevel(f)                      一維函數 f（取樣值）的 H0 sublevel 持續：[(出生, 死亡, 最小值位置, 鞍點位置)]，最後一條到 inf
    random_walk(n, seed)             11 的函數：隨機相位的正弦波之和
    check()                          所有核對（含讀 data/pers_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（persart 的 12 張）
CIRCLE = dict(n=60, noise=0.08, seed=1)
FIG8 = dict(n=90, noise=0.05, seed=2)
TORUS = dict(n=2000, seed=3, k=300, rmax=2.0)
KLEIN = dict(n=2000, seed=4, k=300, rmax=2.0)
SPHERE = dict(n=200, seed=5, k=45, rmax=1.6)
THREE = dict(n=120, seed=6)
NOISES = (0.0, 0.08, 0.16, 0.24, 0.32, 0.40)
WALK_N, WALK_SEED = 400, 7
LOOM = 40


# ================================================================ 亂數與點雲
def lcg(seed, k):
    x = (seed * 2654435761 + 12345) % 2 ** 31
    out = np.empty(k)
    for i in range(k):
        x = (1103515245 * x + 12345) % 2 ** 31
        out[i] = (x + 0.5) / 2 ** 31
    return out


def _gauss(u1, u2):
    return np.sqrt(-2 * np.log(u1)) * np.cos(2 * np.pi * u2)


def circle(n, noise=0.0, seed=1, r=1.0, c=(0.0, 0.0)):
    u = lcg(seed, 3 * n).reshape(n, 3)
    t = 2 * np.pi * u[:, 0]
    rr = r + noise * _gauss(u[:, 1], u[:, 2])
    return np.c_[c[0] + rr * np.cos(t), c[1] + rr * np.sin(t)]


def figure8(n, noise=0.0, seed=2):
    u = lcg(seed, 4 * n).reshape(n, 4)
    left = u[:, 3] < 0.5
    t = 2 * np.pi * u[:, 0]
    rr = 1 + noise * _gauss(u[:, 1], u[:, 2])
    x = np.where(left, -1, 1) + rr * np.cos(t)
    return np.c_[x, rr * np.sin(t)]


def torus(n, seed=3, R=2.0, r=1.0):
    """均勻（依面積）取樣：拒絕法用 (R + r cos v)/(R + r) 的接受率。"""
    u = lcg(seed, 12 * n).reshape(-1, 3)
    U, V, A = 2 * np.pi * u[:, 0], 2 * np.pi * u[:, 1], u[:, 2]
    keep = A < (R + r * np.cos(V)) / (R + r)
    U, V = U[keep][:n], V[keep][:n]
    return np.c_[(R + r * np.cos(V)) * np.cos(U), (R + r * np.cos(V)) * np.sin(U), r * np.sin(V)]


def klein(n, seed=4, R=2.0, r=1.0):
    """ℝ⁴ 裡的 Klein 瓶：((R + r cos v) cos u, (R + r cos v) sin u, r sin v cos(u/2), r sin v sin(u/2))。"""
    u = lcg(seed, 2 * n).reshape(n, 2)
    U, V = 2 * np.pi * u[:, 0], 2 * np.pi * u[:, 1]
    return np.c_[(R + r * np.cos(V)) * np.cos(U), (R + r * np.cos(V)) * np.sin(U),
                 r * np.sin(V) * np.cos(U / 2), r * np.sin(V) * np.sin(U / 2)]


def sphere(n, seed=5):
    u = lcg(seed, 4 * n).reshape(n, 4)
    g = np.c_[_gauss(u[:, 0], u[:, 1]), _gauss(u[:, 2], u[:, 3]), _gauss(u[:, 1], u[:, 0])]
    return g / np.linalg.norm(g, axis=1, keepdims=True)


def three_circles(n, seed=6):
    k = n // 3
    return np.vstack([circle(k, 0.03, seed, 0.45, (-2.6, 0.0)), circle(k, 0.03, seed + 10, 0.9, (-0.6, 0.0)),
                      circle(n - 2 * k, 0.03, seed + 20, 1.5, (2.2, 0.0))])


def maxmin(P, k):
    idx = [0]
    d = np.linalg.norm(P - P[0], axis=1)
    for _ in range(k - 1):
        j = int(np.argmax(d))
        idx.append(j)
        d = np.minimum(d, np.linalg.norm(P - P[j], axis=1))
    return P[idx]


# ================================================================ Rips 與持續同調
def rips(P, rmax, maxdim=2):
    n = len(P)
    D = np.linalg.norm(P[:, None] - P[None], axis=-1)
    S = [(0.0, 0, (i,)) for i in range(n)]
    adj = D <= rmax
    nb = [set(np.nonzero(adj[i])[0].tolist()) - {i} for i in range(n)]
    for i in range(n):
        for j in nb[i]:
            if j > i:
                S.append((float(D[i, j]), 1, (i, j)))
    if maxdim >= 2:
        for i in range(n):
            for j in [x for x in nb[i] if x > i]:
                for k in [x for x in nb[i] & nb[j] if x > j]:
                    S.append((float(max(D[i, j], D[i, k], D[j, k])), 2, (i, j, k)))
                    if maxdim >= 3:
                        for l in [x for x in nb[i] & nb[j] & nb[k] if x > k]:
                            S.append((float(max(D[i, j], D[i, k], D[j, k], D[i, l], D[j, l], D[k, l])), 3, (i, j, k, l)))
    S.sort(key=lambda s: (s[0], s[1], s[2]))
    return S


def persistence(P, rmax, maxdim=2):
    S = rips(P, rmax, maxdim)
    pos = {s[2]: k for k, s in enumerate(S)}
    bydim = {}
    for k, s in enumerate(S):
        bydim.setdefault(s[1], []).append(k)
    cleared = set()                                    # 正的單純形（是某一欄的 low：出生後被殺）
    killers = set()                                    # 負的單純形（殺死一個類別）
    pairs = {}                                         # 出生單純形的位置 → 死亡單純形的位置
    for d in range(maxdim, 0, -1):
        pivots = {}
        for k in bydim.get(d, []):
            if k in cleared:
                continue
            verts = S[k][2]
            col = 0
            for f in range(len(verts)):
                col |= 1 << pos[verts[:f] + verts[f + 1:]]
            while col:
                low = col.bit_length() - 1
                if low in pivots:
                    col ^= pivots[low]
                else:
                    pivots[low] = col
                    pairs[low] = k
                    cleared.add(low)
                    killers.add(k)
                    break
    bars = {d: [] for d in range(maxdim)}
    for k, s in enumerate(S):
        d = s[1]
        if d >= maxdim or k in killers:
            continue
        if k in pairs:
            b, e = s[0], S[pairs[k]][0]
            if e > b:
                bars[d].append((b, e))
        elif k not in cleared:
            bars[d].append((s[0], math.inf))
    for d in bars:
        bars[d].sort(key=lambda be: (-(be[1] - be[0]), be[0]))
    return bars


def betti(bars, r):
    return {d: sum(1 for b, e in B if b <= r < e) for d, B in bars.items()}


def sublevel(f):
    """一維 H0 sublevel 持續：依值由小到大加入點，合併時較年輕（最小值較高）的分量死亡（elder rule）。"""
    f = np.asarray(f, float)
    n = len(f)
    order = np.argsort(f, kind="stable")
    par = [-1] * n
    birth = {}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    bars = []
    for i in order.tolist():
        par[i] = i
        birth[i] = i
        for j in (i - 1, i + 1):
            if 0 <= j < n and par[j] >= 0:
                a, b = find(i), find(j)
                if a == b:
                    continue
                ma, mb = birth[a], birth[b]
                old, young = (a, b) if f[ma] <= f[mb] else (b, a)
                if f[birth[young]] < f[i]:
                    bars.append((float(f[birth[young]]), float(f[i]), birth[young], i))
                par[young] = old
    root = find(order[0])
    bars.append((float(f[birth[root]]), math.inf, birth[root], None))
    return bars


def random_walk(n=WALK_N, seed=WALK_SEED):
    """11 的函數：14 個隨機相位的正弦波（振幅 k^−0.6）之和，取 n 點（名字沿用，不是漫步）。"""
    u = lcg(seed, 28)
    x = np.linspace(0, 2 * np.pi, n)
    return sum(k ** -0.6 * np.sin(k * x + 2 * np.pi * u[k]) * (0.5 + u[14 + k - 1]) for k in range(1, 15))


# ================================================================ 核對
def _sage():
    p = DATA / "pers_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def clouds():
    return {
        "circle": (circle(**CIRCLE), 2.0, 2),
        "figure8": (figure8(**FIG8), 2.2, 2),
        "torus": (maxmin(torus(TORUS["n"], TORUS["seed"]), TORUS["k"]), TORUS["rmax"], 2),
        "klein": (maxmin(klein(KLEIN["n"], KLEIN["seed"]), KLEIN["k"]), KLEIN["rmax"], 2),
        "sphere": (maxmin(sphere(SPHERE["n"], SPHERE["seed"]), SPHERE["k"]), SPHERE["rmax"], 3),
        "three": (three_circles(**THREE), 3.2, 2),
    }


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/pers_forms_sage.json missing"
    g = 0
    C = clouds()
    for name, v in S["clouds"].items():
        P, rmax, md = C[name]
        assert np.allclose(P, v["points"], atol=1e-9), name
        bars = persistence(P, rmax, md)
        for r, bs in v["betti"]:
            mine = betti(bars, r)
            assert [mine.get(d, 0) for d in range(len(bs))] == bs, (name, r, mine, bs)
    g += 1
    # 第二種算法：H0 的條碼 = 最小生成樹的邊長（Kruskal），個數 n − 1 條有限 + 1 條無限
    from scipy.sparse.csgraph import minimum_spanning_tree
    for name in ("circle", "figure8", "three"):
        P, rmax, md = C[name]
        D = np.linalg.norm(P[:, None] - P[None], axis=-1)
        mst = np.sort(minimum_spanning_tree(D).data)
        bars = persistence(P, rmax, md)
        fin = np.sort([e for b, e in bars[0] if e < math.inf])
        assert len(fin) == len(P) - 1 and np.allclose(fin, mst), name
    # Euler 示性數：Σ(−1)^d β_d = Σ(−1)^d #(d 維單純形)（在每個半徑）
    P, rmax, md = C["circle"]
    Sx = rips(P, rmax, md)
    bars = persistence(P, rmax, md)
    for r in (0.2, 0.5, 1.0, 1.5):
        chi = sum((-1) ** s[1] for s in Sx if s[0] <= r and s[1] < md)
        tri = sum(1 for s in Sx if s[0] <= r and s[1] == md)
        b = betti(bars, r)
        # 2 骨架：χ = β0 − β1 + β2'，β2' = (#三角形) − rank ∂2 ≥ 0；這裡驗 β0 − β1 ≤ χ_1 + #三角形
        assert b[0] - b[1] <= chi + tri
    # sublevel：條碼的個數 = 局部最小值的個數
    f = random_walk()
    sb = sublevel(f)
    nmin = sum(1 for i in range(len(f)) if (i == 0 or f[i] < f[i - 1]) and (i == len(f) - 1 or f[i] < f[i + 1]))
    assert len(sb) == nmin
    for b, e, i, j in sb:
        assert f[i] == b and (j is None or f[j] == e)
    g += 1
    print(f"pers_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
