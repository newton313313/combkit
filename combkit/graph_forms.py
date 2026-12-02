"""
graph_forms.py —— 有名的圖（graphart）的數學：Petersen 圖、三次籠、Hoffman–Singleton 圖、廣義 Petersen 圖、
Shrikhande 圖與 4×4 車圖（同譜不同構）、譜、色多項式的根、自同構群的階與頂點軌道、強正則圖（含 Higman–Sims）、
Ramsey 著色、Kneser 圖與 Lovász 定理、snark（需要 4 種邊色的三次圖）。

圖用 (n, edges) 表示：頂點 0…n−1，edges 是排好序的 (u, v)，u < v。

    graph(n, E)、adjacency(G)、neighbors(G)、complement(G)
    cycle、complete、circulant(n, S)、lcf(n, code)、gp(n, k)、kneser(n, k)、petersen()、coxeter()、tietze()
    hoffman_singleton()           Robertson：5 個五邊形 P_h、5 個五角星 Q_i，P_{h,j} ~ Q_{i, hi+j}
    clebsch()、shrikhande()、rook(m, n)、paley(p)、schlafli()、flower_snark(n)
    golay()、s3622()、higman_sims()   擴張 QR 碼 → S(5,8,24) → S(3,6,22) → Higman–Sims 圖（100 頂點）
    gf16_ramsey()                 K16 的 3 色邊著色（GF(16)* 的立方剩餘類），每色都是 Clebsch 圖
    named(key)                    data/graph_named.json 裡的圖（取自 Sage 的圖庫：Balaban 10 籠、Tutte 12 籠、Folkman 圖、幾個 snark）
    distances(G)、girth(G)、diameter(G)、degrees(G)
    spectrum(G)                   鄰接矩陣的特徵值與重數
    srg_params(G)                 強正則參數 (n, k, λ, μ) 或 None
    aut_order(G)、aut_orbits(G)   自同構群的階（穩定子鏈：每一步用回溯判斷「有沒有自同構把 v 送到 w」）與頂點軌道
    chromatic_poly(G)             色多項式（係數由低次到高次）：P(x) = Σ_j a_j x(x−1)…(x−j+1)，a_j = 分成 j 個獨立集的方法數
    atlas7()                      7 個頂點的連通圖（networkx 的 Atlas，853 個）
    clique_number(G)、independence_number(G)、colorable(G, k)、chromatic_number(G)
    edge3_colorable(G)、edge_coloring(G)   三次圖的 3 邊著色（回溯＋強迫傳遞）；snark 的最少第 4 色邊數的 4 邊著色
    lovasz_coloring(n, k)         Kneser 圖 K(n, k) 用 n − 2k + 2 色的著色
    layout_*                      各張的版面座標
    check()                       所有核對（含讀 data/graph_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
PHI = (1 + 5 ** 0.5) / 2

# ---------------------------------------------------------------- 參數（graphart 的 12 張）
LCF = {"K4": (4, (2,)), "K33": (6, (3,)), "Heawood": (14, (5, -5)), "McGee": (24, (12, 7, -7)),
       "TutteCoxeter": (30, (-13, -9, 7, -7, 9, 13)), "Frucht": (12, (-5, -2, -4, 2, 5, -2, 2, 5, -2, -5, 4, 2)),
       "Gray": (54, (-25, 7, -7, 13, -13, 25)), "Pappus": (18, (5, 7, -7, 7, -7, -5)),
       "Foster": (90, (17, -9, 37, -37, 9, -17))}
GP_GALLERY = ((5, 2), (6, 2), (8, 3), (10, 2), (10, 3), (12, 5), (7, 2), (24, 5))
CAGES = ("K4", "K33", "Petersen", "Heawood", "McGee", "TutteCoxeter", "Balaban10Cage", "Tutte12Cage")
SPECTRA = ("Petersen", "Clebsch", "Shrikhande", "Rook44", "Schlafli", "HoffmanSingleton", "Heawood", "Coxeter",
           "TutteCoxeter", "Desargues", "Dodecahedron", "Paley13", "MobiusKantor", "Pappus", "HigmanSims", "Frucht")
SYMMETRY = ("Frucht", "Tietze", "Pappus", "Coxeter", "Folkman", "Nauru", "Gray", "Foster")
SRG = ("Petersen", "Clebsch", "Shrikhande", "Schlafli", "HoffmanSingleton", "Paley29", "HigmanSims")
RAMSEY = (("C5", 3, 3), ("C8_14", 3, 4), ("C13_15", 3, 5), ("Paley17", 4, 4))
KNESER = ((5, 2), (6, 2), (7, 2), (7, 3), (8, 3), (9, 4))
SNARKS = ("Petersen", "BlanusaFirstSnark", "BlanusaSecondSnark", "FlowerJ5", "DoubleStarSnark", "FlowerJ7",
          "SzekeresSnark", "WatkinsSnark")


# ---------------------------------------------------------------- 基本
def graph(n, E):
    S = set()
    for u, v in E:
        u, v = int(u), int(v)
        assert u != v
        S.add((min(u, v), max(u, v)))
    return (int(n), tuple(sorted(S)))


def adjacency(G):
    n, E = G
    A = np.zeros((n, n), np.int64)
    for u, v in E:
        A[u, v] = A[v, u] = 1
    return A


def neighbors(G):
    n, E = G
    N = [[] for _ in range(n)]
    for u, v in E:
        N[u].append(v)
        N[v].append(u)
    return [sorted(x) for x in N]


def degrees(G):
    return [len(x) for x in neighbors(G)]


def complement(G):
    n, E = G
    S = set(E)
    return graph(n, [(u, v) for u, v in itertools.combinations(range(n), 2) if (u, v) not in S])


def cycle(n):
    return graph(n, [(i, (i + 1) % n) for i in range(n)])


def complete(n):
    return graph(n, itertools.combinations(range(n), 2))


def circulant(n, S):
    return graph(n, [(i, (i + s) % n) for i in range(n) for s in S])


def lcf(n, code):
    E = [(i, (i + 1) % n) for i in range(n)]
    E += [(i, (i + code[i % len(code)]) % n) for i in range(n)]
    G = graph(n, E)
    assert set(degrees(G)) == {3}, (n, code)
    return G


def gp(n, k):
    E = [(i, (i + 1) % n) for i in range(n)] + [(i, n + i) for i in range(n)] + [(n + i, n + (i + k) % n) for i in range(n)]
    return graph(2 * n, E)


def kneser_sets(n, k):
    return list(itertools.combinations(range(n), k))


def kneser(n, k):
    V = kneser_sets(n, k)
    return graph(len(V), [(a, b) for a, b in itertools.combinations(range(len(V)), 2) if not set(V[a]) & set(V[b])])


def petersen():
    return kneser(5, 2)


def coxeter():
    E = []
    for i in range(7):
        E += [(i, (i + 1) % 7), (7 + i, 7 + (i + 2) % 7), (14 + i, 14 + (i + 3) % 7), (21 + i, i), (21 + i, 7 + i), (21 + i, 14 + i)]
    return graph(28, E)


def tietze():
    """把 Petersen 圖的一個頂點換成三角形。"""
    n, E = petersen()
    v = 0
    nb = [u for a, b in E for u in (a, b) if v in (a, b) and u != v]
    keep = [(a, b) for a, b in E if v not in (a, b)]
    m = {u: i for i, u in enumerate(u for u in range(n) if u != v)}
    E2 = [(m[a], m[b]) for a, b in keep]
    t = [n - 1, n, n + 1]
    E2 += [(t[0], t[1]), (t[1], t[2]), (t[0], t[2])] + [(t[i], m[nb[i]]) for i in range(3)]
    return graph(n + 2, E2)


def hoffman_singleton():
    P = lambda h, j: 5 * h + j % 5                       # noqa: E731
    Q = lambda i, j: 25 + 5 * i + j % 5                  # noqa: E731
    E = []
    for h in range(5):
        for j in range(5):
            E += [(P(h, j), P(h, j + 1)), (Q(h, j), Q(h, j + 2))]
            for i in range(5):
                E.append((P(h, j), Q(i, h * i + j)))
    return graph(50, E)


def clebsch():
    return graph(16, [(a, b) for a, b in itertools.combinations(range(16), 2) if bin(a ^ b).count("1") in (1, 4)])


def shrikhande():
    idx = lambda a, b: 4 * (a % 4) + b % 4               # noqa: E731
    E = []
    for a in range(4):
        for b in range(4):
            for da, db in ((1, 0), (0, 1), (1, 1)):
                E.append((idx(a, b), idx(a + da, b + db)))
    return graph(16, E)


def rook(m, n):
    V = [(a, b) for a in range(m) for b in range(n)]
    return graph(m * n, [(i, j) for i, j in itertools.combinations(range(m * n), 2)
                         if V[i][0] == V[j][0] or V[i][1] == V[j][1]])


def paley(p):
    sq = {(x * x) % p for x in range(1, p)}
    return graph(p, [(a, b) for a, b in itertools.combinations(range(p), 2) if (b - a) % p in sq])


def schlafli():
    """27 條線：a_i、b_i（i = 0…5）、c_ij；交於一點的圖是 srg(27,10,1,5)，它的補圖是 Schläfli 圖。"""
    L = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", p) for p in itertools.combinations(range(6), 2)]

    def meet(x, y):
        if x[0] == "c" and y[0] == "c":
            return not set(x[1]) & set(y[1])
        if x[0] == "c" or y[0] == "c":
            c, o = (x, y) if x[0] == "c" else (y, x)
            return o[1] in c[1]
        return x[0] != y[0] and x[1] != y[1]
    I = graph(27, [(i, j) for i, j in itertools.combinations(range(27), 2) if meet(L[i], L[j])])
    return complement(I)


def flower_snark(n):
    a, b, c, d = (lambda i: i % n), (lambda i: n + i % n), (lambda i: 2 * n + i % n), (lambda i: 3 * n + i % n)
    E = []
    for i in range(n):
        E += [(a(i), b(i)), (a(i), c(i)), (a(i), d(i)), (b(i), b(i + 1))]
        E += [(c(i), c(i + 1)) if i < n - 1 else (c(i), d(0)), (d(i), d(i + 1)) if i < n - 1 else (d(i), c(0))]
    return graph(4 * n, E)


# ---------------------------------------------------------------- Golay 碼、S(3,6,22)、Higman–Sims
@lru_cache(maxsize=None)
def golay():
    """擴張二元 QR 碼（長度 24，位置 0…22 與 ∞ = 23）。回傳 12 列的生成矩陣（GF(2) 的 int 位元）。"""
    p = 23
    Qr = {(x * x) % p for x in range(1, p)}
    for base in ({0} | Qr, {0} | (set(range(1, p)) - Qr), Qr, set(range(1, p)) - Qr):
        rows = []
        for s in range(p):
            v = 0
            for x in base:
                v |= 1 << ((x + s) % p)
            rows.append(v)
        B = _gf2_basis(rows)
        if len(B) == 12:
            gen = []
            for v in B:
                par = bin(v).count("1") % 2
                gen.append(v | (par << 23))
            W = _weights(gen)
            if W == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}:
                return tuple(gen)
    raise RuntimeError("no Golay code")


def _gf2_basis(rows):
    basis = []
    for v in rows:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return basis


def _weights(gen):
    W = {}
    for m in range(1 << len(gen)):
        v = 0
        for i, g in enumerate(gen):
            if m >> i & 1:
                v ^= g
        w = bin(v).count("1")
        W[w] = W.get(w, 0) + 1
    return dict(sorted(W.items()))


@lru_cache(maxsize=None)
def octads():
    gen = golay()
    out = []
    for m in range(1 << 12):
        v = 0
        for i, g in enumerate(gen):
            if m >> i & 1:
                v ^= g
        if bin(v).count("1") == 8:
            out.append(tuple(i for i in range(24) if v >> i & 1))
    return out


@lru_cache(maxsize=None)
def s3622():
    """含 ∞（23）和 0 的 77 個 octad 去掉這兩點：點集 {1, …, 22} 上的 S(3,6,22)。x ↦ 2x mod 23 是它的 11 階自同構。"""
    H = [tuple(sorted(set(o) - {0, 23})) for o in octads() if 0 in o and 23 in o]
    return sorted(H)


@lru_cache(maxsize=None)
def higman_sims():
    """頂點：0 = 新的點 ∗、1…22 = 點、23…99 = 77 個 hexad。∗ ~ 點；點 ~ 含它的 hexad；hexad ~ 不相交的 hexad。"""
    H = s3622()
    E = [(0, x) for x in range(1, 23)]
    for k, h in enumerate(H):
        E += [(x, 23 + k) for x in h]
    for i, j in itertools.combinations(range(len(H)), 2):
        if not set(H[i]) & set(H[j]):
            E.append((23 + i, 23 + j))
    return graph(100, E)


# ---------------------------------------------------------------- GF(16) 與 R(3,3,3)
def _gf16_mul(a, b):
    r = 0
    for i in range(4):
        if b >> i & 1:
            r ^= a << i
    for i in range(7, 3, -1):
        if r >> i & 1:
            r ^= 0b10011 << (i - 4)                      # x⁴ + x + 1
    return r


@lru_cache(maxsize=None)
def gf16_log():
    lg, x = {}, 1
    for k in range(15):
        lg[x] = k
        x = _gf16_mul(x, 2)
    assert len(lg) == 15
    return lg


def gf16_ramsey():
    """K16 的邊 {a, b} 著第 log(a ⊕ b) mod 3 色（a − b = a ⊕ b）。回傳三個色類的圖。"""
    lg = gf16_log()
    cls = [[], [], []]
    for a, b in itertools.combinations(range(16), 2):
        cls[lg[a ^ b] % 3].append((a, b))
    return [graph(16, c) for c in cls]


# ---------------------------------------------------------------- 有名的圖
def named_data():
    return json.loads((DATA / "graph_named.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=None)
def named(key):
    if key in LCF:
        n, code = LCF[key]
        return lcf(n, code)
    simple = {"Petersen": petersen, "Coxeter": coxeter, "Tietze": tietze, "HoffmanSingleton": hoffman_singleton,
              "Clebsch": clebsch, "Shrikhande": shrikhande, "Rook44": lambda: rook(4, 4), "Schlafli": schlafli,
              "HigmanSims": higman_sims, "Paley13": lambda: paley(13), "Paley17": lambda: paley(17),
              "Paley29": lambda: paley(29), "Desargues": lambda: gp(10, 3), "Dodecahedron": lambda: gp(10, 2),
              "MobiusKantor": lambda: gp(8, 3), "Nauru": lambda: gp(12, 5), "Durer": lambda: gp(6, 2),
              "FlowerJ5": lambda: flower_snark(5), "FlowerJ7": lambda: flower_snark(7),
              "C5": lambda: cycle(5), "C8_14": lambda: circulant(8, (1, 4)), "C13_15": lambda: circulant(13, (1, 5))}
    if key in simple:
        return simple[key]()
    d = named_data()[key]
    return graph(d["n"], d["edges"])


def named_pos(key):
    d = named_data()[key]
    return np.array(d["pos"], float)


# ---------------------------------------------------------------- 不變量
def distances(G):
    n, E = G
    N = neighbors(G)
    D = np.full((n, n), -1, np.int64)
    for s in range(n):
        D[s, s] = 0
        q = [s]
        while q:
            nq = []
            for u in q:
                for w in N[u]:
                    if D[s, w] < 0:
                        D[s, w] = D[s, u] + 1
                        nq.append(w)
            q = nq
    return D


def diameter(G):
    D = distances(G)
    assert (D >= 0).all()
    return int(D.max())


def girth(G):
    n, E = G
    N = neighbors(G)
    best = math.inf
    for s in range(n):
        dist, par = {s: 0}, {s: -1}
        q = [s]
        while q:
            nq = []
            for u in q:
                for w in N[u]:
                    if w not in dist:
                        dist[w], par[w] = dist[u] + 1, u
                        nq.append(w)
                    elif par[u] != w:
                        best = min(best, dist[u] + dist[w] + 1)
            q = nq
    return best


def spectrum(G, dec=6):
    w = np.linalg.eigvalsh(adjacency(G).astype(float))
    out = {}
    for x in w:
        k = round(float(x), dec) + 0.0
        out[k] = out.get(k, 0) + 1
    return sorted(out.items(), key=lambda t: -t[0])


def srg_params(G):
    n, E = G
    A = adjacency(G)
    k = set(A.sum(1).tolist())
    if len(k) != 1:
        return None
    k = k.pop()
    A2 = A @ A
    lam = {int(A2[u, v]) for u, v in E}
    mu = {int(A2[u, v]) for u, v in itertools.combinations(range(n), 2) if not A[u, v]}
    if len(lam) == 1 and len(mu) <= 1:
        return (n, int(k), lam.pop(), mu.pop() if mu else 0)
    return None


def local_graph(G, v):
    """v 的鄰域導出的子圖：(頂點數, 邊數, 連通分量數)。"""
    N = neighbors(G)
    S = N[v]
    E = [(a, b) for a, b in itertools.combinations(S, 2) if b in N[a]]
    comp = {x: x for x in S}

    def find(x):
        while comp[x] != x:
            x = comp[x]
        return x
    for a, b in E:
        comp[find(a)] = find(b)
    return (len(S), len(E), len({find(x) for x in S}))


# ---------------------------------------------------------------- 自同構
def _extend(D, src, dst):
    """有沒有保持距離的雙射（就是自同構）把 src[i] 送到 dst[i]？回溯，候選要和已指定的點距離都一致。"""
    n = len(D)
    f = -np.ones(n, np.int64)
    used = np.zeros(n, bool)
    for a, b in zip(src, dst):
        if f[a] >= 0 and f[a] != b:
            return None
        if used[b] and f[a] != b:
            return None
        f[a] = b
        used[b] = True
    S = list(dict.fromkeys(src))
    if not np.all(D[np.ix_(S, S)] == D[np.ix_(f[S], f[S])]):
        return None
    rest = [v for v in np.argsort(D[S[0]], kind="stable") if f[v] < 0] if S else list(range(n))
    order = list(S) + [int(v) for v in rest]
    k0 = len(S)

    def rec(k):
        if k == n:
            return True
        u = order[k]
        src_ = order[:k]
        img = f[src_]
        cand = np.nonzero(~used & np.all(D[:, img] == D[u, src_], axis=1))[0]
        for w in cand:
            f[u] = w
            used[w] = True
            if rec(k + 1):
                return True
            used[w] = False
        f[u] = -1
        return False
    import sys
    sys.setrecursionlimit(max(1000, 4 * n))
    return f.copy() if rec(k0) else None


def aut_order(G):
    D = distances(G)
    n = len(D)
    fixed, order = [], 1
    while True:
        grown = False
        for v in range(n):
            if v in fixed:
                continue
            same = [w for w in range(n) if w not in fixed and
                    all(D[w, a] == D[v, a] for a in fixed) and D[w].tolist().count(1) == D[v].tolist().count(1)]
            orb = [w for w in same if w == v or _extend(D, fixed + [v], fixed + [w]) is not None]
            if len(orb) > 1:
                order *= len(orb)
                fixed.append(v)
                grown = True
                break
        if not grown:
            return order


def aut_orbits(G):
    D = distances(G)
    n = len(D)
    orbit = [-1] * n
    reps = []
    for v in range(n):
        if orbit[v] >= 0:
            continue
        orbit[v] = len(reps)
        reps.append(v)
        for w in range(v + 1, n):
            if orbit[w] < 0 and sorted(D[w].tolist()) == sorted(D[v].tolist()) and _extend(D, [v], [w]) is not None:
                orbit[w] = orbit[v]
    return orbit


# ---------------------------------------------------------------- 色多項式與著色
def chromatic_poly(G):
    """係數（由低次到高次）。a_j：把頂點分成 j 個非空獨立集的方法數（子集 DP，n ≤ 12）。"""
    n, E = G
    assert n <= 12
    nb = [0] * n
    for u, v in E:
        nb[u] |= 1 << v
        nb[v] |= 1 << u
    full = (1 << n) - 1
    indep = [False] * (1 << n)
    indep[0] = True
    for S in range(1, 1 << n):
        low = (S & -S).bit_length() - 1
        T = S & ~(1 << low)
        indep[S] = indep[T] and not (nb[low] & T)

    @lru_cache(maxsize=None)
    def f(S):
        if S == 0:
            return (1,)
        low = S & -S
        rest = S ^ low
        acc = {}
        T = rest
        while True:
            B = T | low
            if indep[B]:
                for j, c in enumerate(f(S ^ B)):
                    if c:
                        acc[j + 1] = acc.get(j + 1, 0) + c
            if T == 0:
                break
            T = (T - 1) & rest
        m = max(acc) if acc else 0
        return tuple(acc.get(j, 0) for j in range(m + 1))
    a = f(full)
    poly = [0] * (n + 1)
    for j, c in enumerate(a):
        if not c:
            continue
        ff = [1]                                         # x(x−1)…(x−j+1) 的係數
        for t in range(j):
            ff = [0] + ff
            for i in range(len(ff) - 1):
                ff[i] -= t * ff[i + 1]
        for i, x in enumerate(ff):
            poly[i] += c * x
    return poly


@lru_cache(maxsize=None)
def atlas7():
    import networkx as nx
    out = []
    for g in nx.graph_atlas_g():
        if g.number_of_nodes() == 7 and nx.is_connected(g):
            out.append(graph(7, g.edges()))
    return out


def chromatic_roots7():
    """853 個圖的色多項式的根（每個圖 7 個，含 0）。"""
    R = []
    for G in atlas7():
        c = chromatic_poly(G)
        R.append(np.roots(c[::-1]))
    return R


def _bk(R, P, X, N, best):
    if not P and not X:
        best[0] = max(best[0], len(R))
        return
    if len(R) + len(P) <= best[0]:
        return
    u = max(P | X, key=lambda v: len(P & N[v]))
    for v in list(P - N[u]):
        _bk(R | {v}, P & N[v], X & N[v], N, best)
        P = P - {v}
        X = X | {v}


def clique_number(G):
    N = [set(x) for x in neighbors(G)]
    best = [0]
    _bk(set(), set(range(G[0])), set(), N, best)
    return best[0]


def independence_number(G):
    return clique_number(complement(G))


def colorable(G, k):
    """k 著色（DSATUR 順序的回溯）；回傳顏色或 None。"""
    n = G[0]
    N = neighbors(G)
    col = [-1] * n

    def rec(done):
        if done == n:
            return True
        best, bs = -1, (-1, -1)
        for v in range(n):
            if col[v] < 0:
                sat = len({col[w] for w in N[v] if col[w] >= 0})
                key = (sat, len(N[v]))
                if key > bs:
                    best, bs = v, key
        v = best
        used = {col[w] for w in N[v] if col[w] >= 0}
        top = max(col) + 1
        for c in range(min(k, top + 1)):                 # 對稱性：新顏色只試一種
            if c not in used:
                col[v] = c
                if rec(done + 1):
                    return True
        col[v] = -1
        return False
    import sys
    sys.setrecursionlimit(max(1000, 4 * n))
    return list(col) if rec(0) else None


def chromatic_number(G):
    k = 1
    while colorable(G, k) is None:
        k += 1
    return k


def lovasz_coloring(n, k):
    """顏色 = min(S)（若 min(S) ≤ n − 2k），否則第 n − 2k + 1 色（剩下的集合都在 2k − 1 個元素裡，兩兩相交）。"""
    return [min(min(S), n - 2 * k + 1) for S in kneser_sets(n, k)]


# ---------------------------------------------------------------- 邊著色
def _edge_index(G):
    n, E = G
    inc = [[] for _ in range(n)]
    for i, (u, v) in enumerate(E):
        inc[u].append(i)
        inc[v].append(i)
    return inc


def edge_color_search(G, budget=0):
    """三次（或子三次）圖的邊著色：顏色 0、1、2，第 4 色（3）最多用 budget 次。每步挑選擇最少的邊（fail-first）。"""
    n, E = G
    inc = _edge_index(G)
    m = len(E)
    adjE = [sorted(set(inc[a] + inc[b]) - {e}) for e, (a, b) in enumerate(E)]
    col = [-1] * m
    used4 = [0]
    for c, e in enumerate(inc[0]):                       # 顏色可以互換：頂點 0 的三條邊固定成 0、1、2
        col[e] = c

    def options(e):
        used = {col[f] for f in adjE[e] if col[f] >= 0}
        o = [c for c in range(3) if c not in used]
        if used4[0] < budget and 3 not in used:
            o.append(3)
        return o

    def rec(left):
        if left == 0:
            return True
        best, bo = None, None
        for e in range(m):
            if col[e] < 0:
                o = options(e)
                if bo is None or len(o) < len(bo):
                    best, bo = e, o
                    if len(o) <= 1:
                        break
        if not bo:
            return False
        for c in bo:
            col[best] = c
            used4[0] += c == 3
            if rec(left - 1):
                return True
            used4[0] -= c == 3
            col[best] = -1
        return False
    import sys
    sys.setrecursionlimit(max(1000, 4 * m))
    return list(col) if rec(sum(1 for c in col if c < 0)) else None


def edge3_colorable(G):
    return edge_color_search(G, 0)


def edge_coloring(G, kmax=4):
    """回傳 (邊色, 第 4 色的邊數)：第 4 色用得最少的 4 邊著色。"""
    for k in range(kmax + 1):
        c = edge_color_search(G, k)
        if c is not None:
            return c, sum(1 for x in c if x == 3)
    return None, None


# ---------------------------------------------------------------- 版面
def ring(m, r=1.0, phase=math.pi / 2):
    a = phase - 2 * math.pi * np.arange(m) / m
    return np.c_[r * np.cos(a), r * np.sin(a)]


def layout_lcf(n):
    return ring(n)


def layout_gp(n, k, r2=0.55):
    return np.vstack([ring(n), ring(n, r2)])


def layout_petersen_star():
    """Kneser 標號的經典畫法：外圈 {a, a+1} 放在第 3a 個位置（相鄰的位置不相交），內圈 {i, i+2} 在 3(i−2) 的位置畫成五角星。"""
    V = kneser_sets(5, 2)
    P = np.zeros((10, 2))
    out, inn = ring(5), ring(5, 0.5)
    for idx, (a, b) in enumerate(V):
        d = b - a
        if d in (1, 4):
            i = a if d == 1 else b
            P[idx] = out[(3 * i) % 5]
        else:
            i = a if d == 2 else b
            P[idx] = inn[(3 * (i - 2)) % 5]
    return P


def layout_petersen3():
    """以頂點 0 為中心的 3 重對稱畫法：3 個鄰居在內圈（間隔 120°）；距離 2 的 6 個點本身連成一個 6 圈，排成外圈六邊形；
    每個內圈的點連到六邊形正對面的兩點。"""
    G = petersen()
    N = neighbors(G)
    D = distances(G)
    n1 = N[0]
    n2 = [w for w in range(10) if D[0, w] == 2]
    cyc = [n2[0]]
    while len(cyc) < 6:
        cyc.append([w for w in N[cyc[-1]] if w in n2 and w not in cyc][0])
    H = ring(6)
    P = np.zeros((10, 2))
    for i, w in enumerate(cyc):
        P[w] = H[i]
    base = None
    for u in n1:
        a, b = [cyc.index(w) for w in N[u] if w in n2]
        assert (a - b) % 6 == 3                          # 正對面
        pa = math.atan2(H[a][1], H[a][0])
        cands = [pa + math.pi / 2, pa - math.pi / 2]
        if base is None:
            ang = cands[0]
            base = ang
        else:
            dev = lambda t: abs(((t - base) % (2 * math.pi / 3) + math.pi / 3) % (2 * math.pi / 3) - math.pi / 3)  # noqa: E731
            ang = min(cands, key=dev)
        P[u] = 0.42 * np.array([math.cos(ang), math.sin(ang)])
    return P


def layout_around(G, v, radii=(0.0, 0.45, 1.0)):
    """以 v 為中心：鄰居在第一圈、距離 2 的在第二圈（排在它的鄰居旁邊）。"""
    D = distances(G)
    N = neighbors(G)
    P = np.zeros((G[0], 2))
    n1 = N[v]
    for i, u in enumerate(n1):
        a = math.pi / 2 - 2 * math.pi * i / len(n1)
        P[u] = radii[1] * np.array([math.cos(a), math.sin(a)])
    for i, u in enumerate(n1):
        a0 = math.pi / 2 - 2 * math.pi * i / len(n1)
        kids = [w for w in N[u] if D[v, w] == 2]
        for j, w in enumerate(kids):
            a = a0 + (j - (len(kids) - 1) / 2) * 2 * math.pi / len(n1) / (len(kids) + 0.6)
            P[w] = radii[2] * np.array([math.cos(a), math.sin(a)])
    return P


def layout_hs(rq=0.56):
    """Hoffman–Singleton：τ：P_{h,j} → P_{h,j+1}、Q_{i,j} → Q_{i,j+1} 是沒有不動點的 5 階自同構。
    P_{h,j} 放在外圈第 5j + h 個位置、Q_{i,j} 放在內圈第 5j + i 個位置（各 25 個），τ 就是轉 72°。"""
    P = np.zeros((50, 2))
    for h in range(5):
        for j in range(5):
            a = math.pi / 2 - 2 * math.pi * (5 * j + h) / 25
            P[5 * h + j] = [math.cos(a), math.sin(a)]
            b = a - math.pi / 25
            P[25 + 5 * h + j] = [rq * math.cos(b), rq * math.sin(b)]
    return P


def layout_coxeter():
    """a_i 外圈、d_i 在 a_i 內側，b_i（{7/2} 星）、c_i（{7/3} 星）左右錯開。"""
    P = np.zeros((28, 2))
    P[0:7] = ring(7, 1.0)
    P[21:28] = ring(7, 0.74)
    P[7:14] = ring(7, 0.5, math.pi / 2 + math.pi / 14)
    P[14:21] = ring(7, 0.27, math.pi / 2 - math.pi / 14)
    return P


def layout_kneser(n, k):
    """Kneser 圖 K(n, k) 的 n 重對稱畫法：集合 S 放在 Σ_{x∈S} e^{2πix/n} 的方向，半徑依軌道（x ↦ x+1）排成同心圓，
    元素越集中的軌道放越外圈；Σ = 0 的軌道（如 {i, i+3} ⊂ ℤ₆）放在最內圈，角度取 min(S)。"""
    V = kneser_sets(n, k)
    w = np.exp(2j * np.pi * np.arange(n) / n)
    orb = {}
    for S in V:
        key = min(tuple(sorted((x + t) % n for x in S)) for t in range(n))
        orb.setdefault(key, []).append(S)
    keys = sorted(orb, key=lambda K: -abs(w[list(K)].sum()))
    R = np.linspace(1.0, 0.32, len(keys)) if len(keys) > 1 else [1.0]
    P = np.zeros((len(V), 2))
    idx = {S: i for i, S in enumerate(V)}
    for r, K in zip(R, keys):
        for S in orb[K]:
            z = w[list(S)].sum()
            a = math.atan2(z.imag, z.real) if abs(z) > 1e-9 else 2 * math.pi * min(S) / n + math.pi / n
            P[idx[S]] = r * np.array([math.cos(a + math.pi / 2), math.sin(a + math.pi / 2)])
    return P


def layout_hs100():
    """Higman–Sims：∗ 在中心；22 點依 x ↦ 2x mod 23 的兩個軌道排兩圈；77 個 hexad 依同一個 11 階作用排 7 圈。"""
    H = s3622()
    P = np.zeros((100, 2))
    for m in range(11):
        a = math.pi / 2 - 2 * math.pi * m / 11
        P[pow(2, m, 23)] = 0.32 * np.array([math.cos(a), math.sin(a)])
        P[(5 * pow(2, m, 23)) % 23] = 0.46 * np.array([math.cos(a + math.pi / 11), math.sin(a + math.pi / 11)])
    idx = {h: k for k, h in enumerate(H)}
    seen, orbits = set(), []
    for h in H:
        if h in seen:
            continue
        orb = []
        g = h
        for m in range(11):
            orb.append(g)
            seen.add(g)
            g = tuple(sorted((2 * x) % 23 for x in g))
        orbits.append(orb)
    assert len(orbits) == 7 and all(len(set(o)) == 11 for o in orbits)
    for r, orb in enumerate(orbits):
        for m, h in enumerate(orb):
            a = math.pi / 2 - 2 * math.pi * m / 11 + (r % 2) * math.pi / 11
            P[23 + idx[h]] = (0.62 + 0.064 * r) * np.array([math.cos(a), math.sin(a)])
    return P


# ---------------------------------------------------------------- 核對
def _sage():
    p = DATA / "graph_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def all_named():
    keys = set(CAGES) | set(SPECTRA) | set(SYMMETRY) | set(SRG) | set(SNARKS) | {"Durer", "Paley17", "C5", "C8_14", "C13_15"}
    return sorted(keys)


def sage_input(path):
    """寫出 Sage 對照要用的圖（邊表）。"""
    rec = {"graphs": {k: [named(k)[0], [list(e) for e in named(k)[1]]] for k in all_named()},
           "gp": {f"{n},{k}": [list(e) for e in gp(n, k)[1]] for n, k in GP_GALLERY},
           "kneser": {f"{n},{k}": [list(e) for e in kneser(n, k)[1]] for n, k in KNESER},
           "ramsey16": [[list(e) for e in G[1]] for G in gf16_ramsey()],
           "s3622": [list(h) for h in s3622()]}
    Path(path).write_text(json.dumps(rec), encoding="utf-8")


WANT_AUT = {"K4": 24, "K33": 72, "Petersen": 120, "Heawood": 336, "McGee": 32, "TutteCoxeter": 1440,
            "Balaban10Cage": 80, "Tutte12Cage": 12096, "Frucht": 1, "Tietze": 12, "Pappus": 216, "Coxeter": 336,
            "Folkman": 3840, "Nauru": 144, "Gray": 1296, "Foster": 4320, "HoffmanSingleton": 252000}


def check(full=True):
    # 籠：三次、girth
    want_g = {"K4": 3, "K33": 4, "Petersen": 5, "Heawood": 6, "McGee": 7, "TutteCoxeter": 8, "Balaban10Cage": 10,
              "Tutte12Cage": 12}
    for k, g in want_g.items():
        G = named(k)
        assert set(degrees(G)) == {3} and girth(G) == g, (k, girth(G))
    # Hoffman–Singleton、Higman–Sims、Clebsch、Schläfli、Shrikhande、車圖、Paley：強正則參數
    want_srg = {"Petersen": (10, 3, 0, 1), "Clebsch": (16, 5, 0, 2), "Shrikhande": (16, 6, 2, 2), "Rook44": (16, 6, 2, 2),
                "Schlafli": (27, 16, 10, 8), "HoffmanSingleton": (50, 7, 0, 1), "Paley29": (29, 14, 6, 7),
                "HigmanSims": (100, 22, 0, 6), "Paley13": (13, 6, 2, 3), "Paley17": (17, 8, 3, 4)}
    for k, p in want_srg.items():
        assert srg_params(named(k)) == p, (k, srg_params(named(k)))
    assert len(golay()) == 12 and len(octads()) == 759 and len(s3622()) == 77
    H = s3622()
    for T in itertools.combinations(range(1, 23), 3):                 # S(3,6,22)：每 3 點恰在一個 hexad
        if T[0] == 1 and T[1] == 2:
            assert sum(1 for h in H if set(T) <= set(h)) == 1
    assert set(H) == {tuple(sorted((2 * x) % 23 for x in h)) for h in H}          # x ↦ 2x 保持設計
    tau = lambda v: 5 * (v // 5) + (v % 5 + 1) % 5                                 # noqa: E731  P_{h,j}→P_{h,j+1}，Q 同
    E = set(hoffman_singleton()[1])
    assert {tuple(sorted((tau(u), tau(v)))) for u, v in E} == E                    # 畫成轉 72° 的那個自同構
    # 同譜不同構：Shrikhande 與 4×4 車圖
    s1, s2 = spectrum(named("Shrikhande")), spectrum(named("Rook44"))
    assert s1 == s2 == [(6.0, 1), (2.0, 6), (-2.0, 9)]
    assert local_graph(named("Shrikhande"), 0) == (6, 6, 1) and local_graph(named("Rook44"), 0) == (6, 6, 2)  # C6 對 2K3
    # Ramsey
    for key, s, t in RAMSEY:
        G = named(key)
        assert clique_number(G) < s and independence_number(G) < t, key
    R3 = gf16_ramsey()
    for G in R3:
        assert clique_number(G) == 2 and srg_params(G) == (16, 5, 0, 2)
    # Kneser：Lovász 著色是好的著色，色數 n − 2k + 2
    for n, k in KNESER:
        G = kneser(n, k)
        c = lovasz_coloring(n, k)
        assert all(c[u] != c[v] for u, v in G[1]) and len(set(c)) == n - 2 * k + 2
    for n, k in ((5, 2), (6, 2), (7, 3), (9, 4)):
        assert colorable(kneser(n, k), n - 2 * k + 1) is None              # 少一色不行
    # snark：不能 3 邊著色；最少的第 4 色邊
    for key in SNARKS:
        G = named(key)
        assert set(degrees(G)) == {3} and girth(G) >= 5, key
        assert edge3_colorable(G) is None, key
    # 色多項式：7 頂點的 853 個連通圖
    A7 = atlas7()
    assert len(A7) == 853
    P = chromatic_poly(petersen())
    assert P[::-1] == [1, -15, 105, -455, 1353, -2861, 4275, -4305, 2606, -704, 0], P[::-1]
    for k, a in WANT_AUT.items():                                       # Tutte 12 籠要 75 秒，只在 full 時算
        if full or k != "Tutte12Cage":
            assert aut_order(named(k)) == a, (k, aut_order(named(k)), a)
    sg = _sage()
    if sg is None:
        print("graph_forms check: Sage json missing (data/graph_forms_sage.json)")
        return
    for k, rec in sg["graphs"].items():
        G = named(k)
        assert rec["n"] == G[0] and rec["m"] == len(G[1]), k
        assert rec["girth"] == (girth(G) if girth(G) < math.inf else -1), k
        sp = spectrum(G)
        assert len(rec["spectrum"]) == len(sp), k
        for (a, m), (b, m2) in zip(sorted(sp), sorted((x, y) for x, y in rec["spectrum"])):
            assert abs(a - b) < 1e-6 and m == m2, (k, a, b)
        if k in WANT_AUT:
            assert rec["aut"] == WANT_AUT[k], (k, rec["aut"])
        if rec.get("orbits") is not None and k in SYMMETRY:
            assert rec["orbits"] == len(set(aut_orbits(G))), k
        if rec.get("srg") is not None:
            assert tuple(rec["srg"]) == srg_params(G), k
        if rec.get("chromatic_index") is not None and k in SNARKS:
            assert rec["chromatic_index"] == 4
        if rec.get("clique") is not None:
            assert rec["clique"] == clique_number(G) and rec["alpha"] == independence_number(G), k
    assert all(sg["iso"].values()), [k for k, v in sg["iso"].items() if not v]
    for key, rec in sg["gp"].items():
        n, k = map(int, key.split(","))
        assert rec["iso"] and rec["aut"] == aut_order(gp(n, k)), key
    for key, rec in sg["kneser"].items():
        n, k = map(int, key.split(","))
        assert rec["iso"] and rec["chi"] == n - 2 * k + 2, key
    assert all(r["clebsch"] for r in sg["ramsey16"])
    mine = sorted(tuple(chromatic_poly(G)) for G in atlas7())
    assert [tuple(x) for x in sg["chromatic7"]] == mine
    assert sg["golay_weights"] == {"0": 1, "8": 759, "12": 2576, "16": 759, "24": 1}
    assert sg["s3622_is_design"] and sg["hs_isomorphic"] and sg["hoffman_isomorphic"]
    print("graph_forms check: ok (Sage json %s)" % sg.get("sage", "?"))


if __name__ == "__main__":
    import sys
    import time
    t = time.time()
    check(full="--full" in sys.argv)
    print(f"{time.time() - t:.1f}s")
