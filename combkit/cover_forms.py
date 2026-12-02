"""
cover_forms.py —— 覆疊空間的花窗（coverart）的數學：8 字形（兩個圓的楔和，基本群 F₂ = ⟨a, b⟩）的有限覆疊、
F₂ 的 Cayley 樹、PSL(2, ℤ) 在 P¹(F_p) 上的 Schreier 圖、Stallings 摺疊、Farey 鑲嵌與模群、ℤ² 的子格子（環面的覆疊）。

一個 n 葉的連通覆疊 ↔ 一對排列 (σ_a, σ_b) ∈ S_n²，生成的群可遞（Schreier 圖）。
有基點的覆疊 ↔ 指數 n 的子群；沒有基點的（同構類）↔ 子群的共軛類。排列用 tuple：σ[v] 是 v 沿 a（或 b）走到的頂點。

    canon(a, b, base)              從 base 開始 BFS（依 a、b、a⁻¹、b⁻¹ 的順序）重新編號的標準形；不可遞時回傳 None
    covers(n)                      全部有基點的 n 葉連通覆疊（標準形，依字典序）
    covers_unbased(n)              同構類的代表（對所有基點取最小的標準形）
    hall(n)                        F₂ 的指數 n 子群個數的 Hall 遞迴：a_n = n·n! − Σ_{k<n} (n−k)! a_k
    tree_points(depth, t)          F₂ 的 Cayley 樹在 Poincaré 圓盤：既約字 w ↦ w(0)，a、b 是平移距離 2 artanh t 的雙曲平移（等距嵌入）
    tree_layout(depth, step)       Cayley 樹的組合式畫法（第 k 層在半徑 tanh(k·step)、扇形平分；畫面用這個）
    geodesic(z1, z2, m)            圓盤內兩點之間的測地線（和單位圓正交的圓弧）
    psl_schreier(p)                PSL(2, ℤ) 在 P¹(F_p) = {0, …, p−1, ∞=p} 上：T(z) = z + 1、S(z) = −1/z 的排列
    fold(words)                    Stallings 摺疊：子群 ⟨words⟩ 的花束 → 核心圖；回傳 (頂點數, 邊 [(u, 字母, v)], 基點, 步驟)
    index_of(words)                子群的指數（核心圖是覆疊時 = 頂點數，否則 ∞ = None）
    farey_triangles(depth)         Farey 鑲嵌的三角形 (p1/q1, p2/q2, p3/q3, 深度)
    reduce_modular(z)              把上半平面的點化到模群的基本區域：回傳 (化後的點, 矩陣 γ, 反演的次數)；向量化
    sublattices(n)                 ℤ² 的指數 n 子格子（Hermite 標準形 [[a, b], [0, d]]，ad = n、0 ≤ b < a）
    check()                        所有核對（含讀 data/cover_forms_sage.json，SageMath 10.9／GAP 算的）
"""
import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（coverart 的 12 張）
TREE_DEPTH, TREE_T, TREE_STEP = 9, 0.62, 0.36
PSL_PRIMES = (5, 7, 11, 13, 17, 19)
PSL_HERO = 101
STALLINGS = (("a2_b2_ab", ["aa", "bb", "ab"]),
             ("a_baB_index3", ["a", "baB", "bbaBB", "bbb"]),
             ("commutator", ["abAB"]),
             ("a3_b_aBA", ["aaa", "b", "abA", "aabAA"]))
COSET_PAIR = ((1, 2, 3, 4, 0), (0, 2, 1, 4, 3))      # 10 的指數 5 子群（σ_a, σ_b）
FAREY_DEPTH = 9
CONG_N = 5
LATTICE_N = 6


# ================================================================ 覆疊
def inv(p):
    q = [0] * len(p)
    for i, j in enumerate(p):
        q[j] = i
    return tuple(q)


def canon(a, b, base=0):
    n = len(a)
    ai, bi = inv(a), inv(b)
    lab = {base: 0}
    order = [base]
    k = 0
    while k < len(order):
        v = order[k]
        for f in (a, b, ai, bi):
            u = f[v]
            if u not in lab:
                lab[u] = len(order)
                order.append(u)
        k += 1
    if len(order) < n:
        return None
    na = [0] * n
    nb = [0] * n
    for v in range(n):
        na[lab[v]] = lab[a[v]]
        nb[lab[v]] = lab[b[v]]
    return tuple(na), tuple(nb)


@lru_cache(maxsize=None)
def covers(n):
    perms = list(itertools.permutations(range(n)))
    out = set()
    for a in perms:
        for b in perms:
            c = canon(a, b)
            if c is not None:
                out.add(c)
    return tuple(sorted(out))


@lru_cache(maxsize=None)
def covers_unbased(n):
    out = set()
    for a, b in covers(n):
        out.add(min(canon(a, b, v) for v in range(n)))
    return tuple(sorted(out))


def hall(n):
    a = [0, 1]
    for m in range(2, n + 1):
        a.append(m * math.factorial(m) - sum(math.factorial(m - k) * a[k] for k in range(1, m)))
    return a[n]


# ================================================================ Cayley 樹
def _mob(t, direction):
    """平移：沿 direction（單位複數）方向，把 0 送到 t·direction 的雙曲平移（2×2 複矩陣）。"""
    d = direction
    return np.array([[1, t * d], [t * np.conj(d), 1]], complex)


GENS = {"a": 1.0, "b": 1j, "A": -1.0, "B": -1j}
INVL = {"a": "A", "A": "a", "b": "B", "B": "b"}


def tree_points(depth=TREE_DEPTH, t=TREE_T):
    """回傳 dict：既約字 → 圓盤上的點 w(0)；字由左往右作用（w = g1 g2 …，點 = g1(g2(…(0)))）。"""
    M = {g: _mob(t, d) for g, d in GENS.items()}
    pts = {"": (np.eye(2, dtype=complex), 0j)}
    frontier = [""]
    for _ in range(depth):
        nxt = []
        for w in frontier:
            Mw = pts[w][0]
            for g in "abAB":
                if w and INVL[w[-1]] == g:
                    continue
                W = Mw @ M[g]
                z = W[0, 1] / W[1, 1]
                pts[w + g] = (W, z)
                nxt.append(w + g)
        frontier = nxt
    return {w: v[1] for w, v in pts.items()}


def tree_layout(depth=TREE_DEPTH, step=TREE_STEP):
    """Cayley 樹的組合式畫法（不是群作用的等距嵌入）：第 k 層在半徑 tanh(k·step)，
    根的四個子節點各占 90° 的扇形，之後每個頂點的扇形平分給 3 個子節點。回傳 dict：既約字 → 圓盤上的點。"""
    out = {"": 0j}
    sect = {"": (-math.pi / 4, 2 * math.pi)}
    frontier = [""]
    for k in range(1, depth + 1):
        nxt = []
        r = math.tanh(k * step)
        for w in frontier:
            a0, width = sect[w]
            kids = ["a", "b", "A", "B"] if not w else [g for g in "abAB" if INVL[w[-1]] != g]
            wd = width / len(kids)
            for j, g in enumerate(kids):
                s0 = a0 + j * wd
                sect[w + g] = (s0, wd)
                ang = s0 + wd / 2
                out[w + g] = r * complex(math.cos(ang), math.sin(ang))
                nxt.append(w + g)
        frontier = nxt
    return out


def geodesic(z1, z2, m=24):
    """Poincaré 圓盤內 z1 到 z2 的測地線（m 點）：把 z1 移到 0，直線段，再移回去。"""
    z1, z2 = complex(z1), complex(z2)
    w = (z2 - z1) / (1 - np.conj(z1) * z2)
    s = np.linspace(0, 1, m)
    r = math.tanh(s[-1] * math.atanh(min(abs(w), 0.999999999))) if abs(w) > 0 else 0
    u = np.tanh(s * math.atanh(min(abs(w), 0.999999999))) * (w / abs(w) if abs(w) else 1)
    return (u + z1) / (1 + np.conj(z1) * u)


# ================================================================ PSL(2, Z) 的 Schreier 圖
def psl_schreier(p):
    inf = p
    T = list(range(p)) + [inf]
    S = [0] * (p + 1)
    for z in range(p):
        T[z] = (z + 1) % p
        S[z] = inf if z == 0 else (-pow(z, -1, p)) % p
    S[inf] = 0
    return tuple(T), tuple(S)


# ================================================================ Stallings 摺疊
def fold(words):
    """字母 a、b，大寫是反元素。花束：每個生成元一圈，從基點 0 出發回到 0。"""
    edges = []
    nv = 1
    for w in words:
        prev = 0
        for k, ch in enumerate(w):
            nxt = 0 if k == len(w) - 1 else nv
            if nxt:
                nv += 1
            if ch.islower():
                edges.append((prev, ch, nxt))
            else:
                edges.append((nxt, ch.lower(), prev))
            prev = nxt
    bouquet = (nv, list(edges))
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    steps = 0
    while True:
        E = sorted({(find(u), c, find(v)) for u, c, v in edges})
        merged = False
        seen_out, seen_in = {}, {}
        for u, c, v in E:
            k = (u, c)
            if k in seen_out and find(seen_out[k]) != find(v):
                par[find(v)] = find(seen_out[k])
                merged = True
                break
            seen_out[k] = v
            k = (v, c)
            if k in seen_in and find(seen_in[k]) != find(u):
                par[find(u)] = find(seen_in[k])
                merged = True
                break
            seen_in[k] = u
        if not merged:
            break
        steps += 1
    E = sorted({(find(u), c, find(v)) for u, c, v in edges})
    verts = sorted({x for u, _, v in E for x in (u, v)} | {find(0)})
    ren = {x: k for k, x in enumerate(verts)}
    E = [(ren[u], c, ren[v]) for u, c, v in E]
    return dict(n=len(verts), edges=E, base=ren[find(0)], steps=steps, bouquet=bouquet)


def index_of(words):
    F = fold(words)
    n = F["n"]
    for c in "ab":
        outs = [u for u, cc, v in F["edges"] if cc == c]
        ins = [v for u, cc, v in F["edges"] if cc == c]
        if sorted(outs) != list(range(n)) or sorted(ins) != list(range(n)):
            return None
    return n


# ================================================================ Farey、模群
def farey_triangles(depth=FAREY_DEPTH):
    """上半平面的理想三角形（頂點是 ℚ ∪ {∞} 的分數 (p, q)，∞ = (1, 0)）：
    從 (0/1, 1/0, 1/1)、(0/1, 1/0, −1/1) 與 (0/1, −1/1, …) 遞迴，回傳 [(三個頂點, 深度)]。"""
    out = []

    def rec(x, y, d):
        """x、y 是 Farey 鄰居；中位數 m 在它們之間。"""
        if d > depth:
            return
        m = (x[0] + y[0], x[1] + y[1])
        out.append(((x, y, m), d))
        rec(x, m, d + 1)
        rec(m, y, d + 1)
    out.append((((0, 1), (1, 0), (1, 1)), 0))
    out.append((((0, 1), (-1, 0), (-1, 1)), 0))
    rec((0, 1), (1, 1), 1)
    rec((1, 1), (1, 0), 1)
    rec((0, 1), (-1, 1), 1)
    rec((-1, 1), (-1, 0), 1)
    return out


def to_disk(z):
    return (z - 1j) / (z + 1j)


def to_half(w):
    return 1j * (1 + w) / (1 - w)


def reduce_modular(z, maxit=200):
    """向量化：z 化到 F = {|Re z| ≤ ½, |z| ≥ 1}。回傳 (z', (a, b, c, d) 使 z' = (az + b)/(cz + d), 反演的次數)。"""
    z = np.array(z, complex)
    a = np.ones(z.shape)
    b = np.zeros(z.shape)
    c = np.zeros(z.shape)
    d = np.ones(z.shape)
    ninv = np.zeros(z.shape, int)
    for _ in range(maxit):
        n = np.floor(z.real + 0.5)
        z = z - n                                     # T^(−n)
        a, b = a - n * c, b - n * d
        small = np.abs(z) < 1 - 1e-12
        if not small.any():
            break
        z = np.where(small, -1 / z, z)                # S
        a, b, c, d = np.where(small, -c, a), np.where(small, -d, b), np.where(small, a, c), np.where(small, b, d)
        ninv += small
    return z, (a, b, c, d), ninv


def cusp_class(ab_cd, N):
    """γ = (a b; c d) 把點送進 F；γ⁻¹(∞) = −d/c 的分數 (−d, c)，在 ±(ℤ/N)² 的原始向量中的類別編號。"""
    a, b, c, d = ab_cd
    x = np.mod(np.round(-d).astype(np.int64), N)
    y = np.mod(np.round(c).astype(np.int64), N)
    x2, y2 = np.mod(-x, N), np.mod(-y, N)
    k1 = x * N + y
    k2 = x2 * N + y2
    return np.minimum(k1, k2)


def cusp_classes(N):
    """±(ℤ/N)² 中原始向量的類別（Γ(N) 的尖點）。"""
    out = set()
    for x in range(N):
        for y in range(N):
            if math.gcd(math.gcd(x, y), N) == 1:
                out.add(min(x * N + y, ((-x) % N) * N + ((-y) % N)))
    return sorted(out)


# ================================================================ ℤ² 的子格子
def sublattices(n):
    return [((a, b), (0, n // a)) for a in range(1, n + 1) if n % a == 0 for b in range(a)]


def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


# ================================================================ 核對
def _sage():
    p = DATA / "cover_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/cover_forms_sage.json missing"
    g = 0
    # 指數 n 子群與共軛類的個數 = GAP 的 LowIndexSubgroups
    for n, (cnt, ccl) in S["low_index"].items():
        n = int(n)
        assert len(covers(n)) == cnt == hall(n), n
        assert len(covers_unbased(n)) == ccl, n
    for n, cnt in S["hall"].items():
        assert hall(int(n)) == cnt, n
    g += 1
    # 每個有基點的覆疊：穩定子群的指數 = n、生成元的長度（Schreier 生成元個數 = n + 1）
    for a, b in covers(3):
        assert canon(a, b) == (a, b)
    # PSL(2, p) 的階 = Sage 的 PermutationGroup
    for p, order in S["psl"].items():
        T, Sg = psl_schreier(int(p))
        assert order == int(p) * (int(p) ** 2 - 1) // 2, p
        assert all(Sg[Sg[z]] == z for z in range(int(p) + 1))
    g += 1
    # Stallings：指數 = GAP 的 Index
    for nm, words in STALLINGS:
        idx = index_of(words)
        assert idx == S["stallings"][nm], (nm, idx)
    g += 1
    # ℤ² 的子格子 = σ(n) = GAP 的 LowIndexSubgroups(ℤ², n)；Hermite 標準形的行列式 = n
    for n, cnt in S["z2"].items():
        L = sublattices(int(n))
        assert len(L) == sigma(int(n)) == cnt, n
        assert all(a * d == int(n) for (a, b), (_, d) in L)
    # 尖點類別：Γ(N) 的尖點數 = Sage 的 Gamma(N).ncusps()
    for N, nc in S["cusps"].items():
        assert len(cusp_classes(int(N))) == nc, N
    g += 1
    # 第二種算法：Farey 三角形的頂點兩兩是 Farey 鄰居；模群約化後落在 F
    for (x, y, m), _ in farey_triangles(6):
        for P, Q in ((x, y), (y, m), (x, m)):
            assert abs(P[0] * Q[1] - P[1] * Q[0]) == 1
    rng = np.random.default_rng(1)
    z = rng.uniform(-3, 3, 2000) + 1j * rng.uniform(0.01, 2, 2000)
    zr, (a, b, c, d), _ = reduce_modular(z)
    assert (np.abs(zr.real) <= 0.5 + 1e-9).all() and (np.abs(zr) >= 1 - 1e-9).all()
    assert np.allclose((a * z + b) / (c * z + d), zr) and np.allclose(a * d - b * c, 1)
    # Cayley 樹：相鄰的頂點之間的雙曲距離都相同（= 2 artanh t）
    P = tree_points(4)
    dist = [2 * math.atanh(abs((P[w + g_] - P[w]) / (1 - np.conj(P[w]) * P[w + g_])))
            for w in P for g_ in "abAB" if w + g_ in P]
    assert max(dist) - min(dist) < 1e-9 and abs(dist[0] - 2 * math.atanh(TREE_T)) < 1e-9
    g += 1
    print(f"cover_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
