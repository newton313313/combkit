"""
perm_forms.py —— 排列多面體的平面藝術（permart）用的幾何與數字（numpy＋scipy；不 import manim）。

排列的寫法沿用 combkit/sjt.py 與 perm_hedron.py：頂點是 (1..n) 的排列向量，兩頂點相鄰 ⇔ 只差把兩個相差 1 的值互換。

一、立體（n = 4 的截角八面體與其他凸多面體）
    proj(V)                    R^n 的點 → 和 (1, …, 1) 垂直的 n − 1 維正交座標（中心在原點）
    hull_faces(P)              3 維點集的凸包 → [(頂點編號，逆時針), 外法向量]；共面的三角形合成一面
    fvector(P)                 點集凸包的 f 向量（不論維數；不含空面與整體）
    rot(az, el)                旋轉矩陣：先繞 z 轉 az，再繞 x 轉 el；轉完以後 +z 朝向觀者
    solid()                    截角八面體：V（排列）、P（3 維座標）、faces；facet_subset(face) 給這一面的子集 S
    axis_class(S)              面的 7 種方向：六邊形 0..3（單點 {i} 或其補集）、正方形 4..6（含位置 1 的那一對）
二、鋪磚
    hex_tiles(r)               n = 3：正六邊形的平移 L = a·g₁ + b·g₂（|a|、|b|、|a + b| ≤ r），回傳 (a, b, 中心)
    honeycomb(r, R)            n = 4：截角八面體的平移（A₃* 格點），中心離原點 ≤ R
    covolume(n)                格點基本區域的體積 √det(Gram)；等於多面體的體積 → 鋪滿空間
三、走法
    walk(kind, n)              "sjt"、"heap"、"lex" 的排列序列（換成頂點：取逆排列）
    steps(seq)                 每一步是不是多面體的邊（SJT 全是；Heap 有些是弦）
    barcode(kind, n)           (n, n!) 陣列：第 t 欄是第 t 個排列（由上到下是位置 1..n）
四、其他投影與計數
    coxeter(n)                 Coxeter 平面的投影 z = Σ v_k ω^k（ω = e^{2πi/n}）；邊依互換的值 k ↔ k + 1 分色
    weak_order(n)              弱 Bruhat 序的哈斯圖：層 = 逆序數，同層依投影排列；邊依交換的位置分色
    mahonian(n)                逆序數的分布 1, n − 1, …（q 階乘的係數）
    fubini_grid()              {1, 2, 3, 4} 的 75 個有序分割（= 截角八面體的 75 個面，含整體），排成 5 × 15
    zonotope_steps(order)      線段 [e_i, e_j] 依序做 Minkowski 和：每一步的點集（最後一步就是截角八面體）
    net(tries)                 截角八面體的展開圖：隨機生成樹展開，找不重疊、最能填滿畫框的那一個
五、排序網路（random sorting network）
    staircase(n)、syt_all(shape)、hook_walk(shape, rng)    階梯形 δ_n 的標準楊表（全部／均勻抽一個：Greene–Nijenhuis–Wilf）
    edelman_greene(T, n)       標準楊表 → w₀ 的約化字（Edelman–Greene 雙射）；均勻的楊表 → 均勻的排序網路
    reduced_word_count(n)      w₀ 的約化字個數（弱序的極大鏈數，動態規劃）；= Stanley 公式
    wiring(n, word)            每個值在各時刻的位置（畫成線）
numbers()、check()（讀 data/perm_forms_sage.json：SageMath 對照）

SageMath 對照：manim\\projects\\art\\permart\\codes\\sage_check\\perm_forms_sage.py → data/perm_forms_sage.json。
"""
import json
import math
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

from combkit import heap_perm as HP
from combkit import perm_hedron as PH
from combkit import sjt as SJ

SAGE_JSON = Path(__file__).resolve().parent / "data" / "perm_forms_sage.json"
ZONO_ORDER = ((0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3))     # 08：Minkowski 和的線段順序


# ---------------------------------------------------------------------------
# 一、立體
# ---------------------------------------------------------------------------
def proj(V):
    V = np.asarray(V, float)
    n = V.shape[-1]
    return (V - (n + 1) / 2) @ np.array(SJ._basis(n)).T


def _poly2(Q):
    """平面點集的凸包頂點（逆時針）。"""
    if len(Q) < 3:
        return list(range(len(Q)))
    return list(ConvexHull(Q).vertices)


def hull_faces(P):
    P = np.asarray(P, float)
    h = ConvexHull(P)
    groups = []
    for simplex, eq in zip(h.simplices, h.equations):
        for g in groups:
            if np.allclose(g[0], eq, atol=1e-7):
                g[1].update(simplex.tolist())
                break
        else:
            groups.append([eq, set(simplex.tolist())])
    out = []
    for eq, idx in groups:
        nrm = eq[:3] / np.linalg.norm(eq[:3])
        idx = sorted(idx)
        c = P[idx].mean(0)
        u = P[idx[0]] - c
        u /= np.linalg.norm(u)
        w = np.cross(nrm, u)
        Q = np.c_[(P[idx] - c) @ u, (P[idx] - c) @ w]
        out.append(([idx[k] for k in _poly2(Q)], nrm))
    return out


def fvector(P):
    P = np.unique(np.round(np.asarray(P, float), 9), axis=0)
    if len(P) == 1:
        return [1]
    c = P.mean(0)
    _, s, Vt = np.linalg.svd(P - c)
    d = int((s > 1e-8).sum())
    Q = (P - c) @ Vt[:d].T
    if d == 1:
        return [2, 1]
    if d == 2:
        k = len(_poly2(Q))
        return [k, k, 1]
    if d == 3:
        F = hull_faces(Q)
        f0 = len({i for f, _ in F for i in f})
        f2 = len(F)
        return [f0, f0 + f2 - 2, f2, 1]
    raise ValueError(d)


def rot(az, el):
    ca, sa, ce, se = math.cos(az), math.sin(az), math.cos(el), math.sin(el)
    Rz = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, ce, -se], [0, se, ce]])
    return Rx @ Rz


@lru_cache(maxsize=None)
def solid():
    V = PH.vertices(4)
    P = proj(V)
    return V, P, hull_faces(P)


def facet_subset(face):
    """這一面的頂點有共同的「位置子集 S 拿最小的 |S| 個值」；回傳 S（位置 1..4）。"""
    V, _, _ = solid()
    perms = [V[i] for i in face[0]]
    for r in (1, 2, 3):
        for S in combinations(range(1, 5), r):
            if all({p[i - 1] for i in S} == set(range(1, r + 1)) for p in perms):
                return frozenset(S)
    raise ValueError(face)


def axis_class(S):
    S = frozenset(S)
    if len(S) in (1, 3):
        i = next(iter(S)) if len(S) == 1 else next(iter(set(range(1, 5)) - S))
        return i - 1
    T = S if 1 in S else frozenset(set(range(1, 5)) - S)
    return 4 + sorted(T - {1})[0] - 2


# ---------------------------------------------------------------------------
# 二、鋪磚
# ---------------------------------------------------------------------------
def hex_tiles(r):
    g = PH.lattice_gens(3)
    out = []
    for a in range(-r, r + 1):
        for b in range(-r, r + 1):
            if abs(a + b) <= r:
                L = np.array(g[0]) * a + np.array(g[1]) * b
                out.append((a, b, proj(L + 2.0)))          # +2 = 中心 (2, 2, 2)，proj 會減掉
    return out


def honeycomb(r, R):
    g = np.array(PH.lattice_gens(4)[:3], float)
    out = []
    for c in product(range(-r, r + 1), repeat=3):
        L = np.array(c) @ g
        x = proj(L + 2.5)
        if np.linalg.norm(x) <= R:
            out.append((c, x))
    return out


def covolume(n):
    g = np.array(PH.lattice_gens(n)[: n - 1], float)
    return math.sqrt(np.linalg.det(g @ g.T))


# ---------------------------------------------------------------------------
# 三、走法
# ---------------------------------------------------------------------------
def walk(kind, n):
    if kind == "sjt":
        seq = SJ.sjt(n)
    elif kind == "heap":
        seq = HP.heap_recursive(n)
    elif kind == "lex":
        seq = list(permutations(range(1, n + 1)))
    else:
        raise ValueError(kind)
    return [SJ.inverse(p) for p in seq]


def steps(seq, closed=False):
    E = {frozenset(e) for e in PH.edges(len(seq[0]))}
    pairs = list(zip(seq, seq[1:])) + ([(seq[-1], seq[0])] if closed else [])
    return [frozenset(p) in E for p in pairs]


def barcode(kind, n):
    seq = [SJ.inverse(v) for v in walk(kind, n)]
    return np.array(seq, int).T


# ---------------------------------------------------------------------------
# 四、其他投影與計數
# ---------------------------------------------------------------------------
def coxeter(n):
    V = PH.vertices(n)
    w = np.exp(2j * np.pi * np.arange(n) / n)
    z = {v: complex(np.dot(np.array(v, float) - (n + 1) / 2, w)) for v in V}
    E = []
    for a, b in PH.edges(n):
        i, j = PH.edge_places(a, b)
        E.append((a, b, min(a[i], a[j])))
    return z, E


def mahonian(n):
    c = [0] * (comb(n, 2) + 1)
    for p in permutations(range(1, n + 1)):
        c[SJ.inversions(p)] += 1
    return c


def weak_order(n, spread=None):
    """回傳 pos{w: (x, y)}（y = 逆序數，x ∈ [−½, ½]·同層寬度）與邊 [(w, w', k)]（交換位置 k, k+1，k 從 1 起）。"""
    W = list(permutations(range(1, n + 1)))
    u = np.array(SJ._basis(n)[0])
    key = {w: float(np.dot(np.array(w, float), u)) for w in W}
    layers = {}
    for w in W:
        layers.setdefault(SJ.inversions(w), []).append(w)
    top = max(len(L) for L in layers.values())
    pos = {}
    for r, L in layers.items():
        L.sort(key=lambda w: (key[w], w))
        m = len(L)
        width = (m / top) ** (spread if spread is not None else 1.0)
        for k, w in enumerate(L):
            pos[w] = ((k - (m - 1) / 2) / max(m - 1, 1) * width if m > 1 else 0.0, r)
    E = []
    for w in W:
        for k in range(n - 1):
            if w[k] < w[k + 1]:
                v = list(w)
                v[k], v[k + 1] = v[k + 1], v[k]
                E.append((w, tuple(v), k + 1))
    return pos, E


def fubini_grid():
    """75 個有序分割依塊數 1, 2, 3, 4 排（1 + 14 + 36 + 24）；每個給 (塊數, 各位置所在的塊 0..k−1)。"""
    out = []
    for bl in PH.ordered_partitions(4):
        lab = [0] * 4
        for b, B in enumerate(bl):
            for i in B:
                lab[i - 1] = b
        out.append((len(bl), tuple(lab)))
    return sorted(out)


def zonotope_steps(order=ZONO_ORDER, n=4):
    pts = [np.zeros(n)]
    out = []
    for i, j in order:
        a, b = np.eye(n)[i], np.eye(n)[j]
        pts = [p + q for p in pts for q in (a, b)]
        pts = list(np.unique(np.round(np.array(pts), 9), axis=0))
        out.append(np.array(pts))
    return out


def _sat_overlap(A, B, tol=1e-7):
    for P in (A, B):
        for k in range(len(P)):
            e = P[(k + 1) % len(P)] - P[k]
            ax = np.array([-e[1], e[0]])
            a, b = A @ ax, B @ ax
            if a.max() <= b.min() + tol or b.max() <= a.min() + tol:
                return False
    return True


def _local2(P, face):
    idx, nrm = face
    Q = P[idx]
    c = Q.mean(0)
    u = Q[0] - c
    u /= np.linalg.norm(u)
    w = np.cross(nrm, u)
    return np.c_[(Q - c) @ u, (Q - c) @ w]


def unfold(seed):
    """隨機 DFS 生成樹展開；回傳 {面編號: 2 維多邊形} 與樹的邊，或重疊時回傳 None。"""
    _, P, F = solid()
    rng = np.random.default_rng(seed)
    edge_face = {}
    for f, (idx, _) in enumerate(F):
        for k in range(len(idx)):
            edge_face.setdefault(frozenset((idx[k], idx[(k + 1) % len(idx)])), []).append(f)
    root = int(rng.integers(len(F)))
    place = {root: _local2(P, F[root])}
    tree, stack = [], [root]
    while stack:
        f = stack.pop() if rng.random() < 0.6 else stack.pop(0)
        idx = F[f][0]
        ks = list(range(len(idx)))
        rng.shuffle(ks)
        for k in ks:
            a, b = idx[k], idx[(k + 1) % len(idx)]
            g = [h for h in edge_face[frozenset((a, b))] if h != f][0]
            if g in place:
                continue
            L = _local2(P, F[g])
            gi = F[g][0]
            la, lb = L[gi.index(a)], L[gi.index(b)]
            pa, pb = place[f][k], place[f][(k + 1) % len(idx)]
            th = math.atan2(*(pb - pa)[::-1]) - math.atan2(*(lb - la)[::-1])
            Rm = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
            Q = (L - la) @ Rm.T + pa
            if any(_sat_overlap(Q, place[h]) for h in place):
                return None
            place[g] = Q
            tree.append((f, g))
            stack.append(g)
    return place, tree


def _fit(place, w, h, angles=72):
    pts = np.vstack(list(place.values()))
    best = (0, 0.0)
    for k in range(angles):
        t = math.pi * k / angles
        Rm = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
        Q = pts @ Rm.T
        span = Q.max(0) - Q.min(0)
        s = min(w / span[0], h / span[1])
        if s > best[1]:
            best = (t, s)
    return best


@lru_cache(maxsize=None)
def net(tries=400, w=13.2, h=6.3):
    best = None
    for seed in range(tries):
        r = unfold(seed)
        if r is None:
            continue
        t, s = _fit(r[0], w, h)
        if best is None or s > best[0]:
            best = (s, t, seed, r)
    s, t, seed, (place, tree) = best
    Rm = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
    pts = np.vstack(list(place.values())) @ Rm.T
    mid = (pts.max(0) + pts.min(0)) / 2
    return {f: (Q @ Rm.T - mid) for f, Q in place.items()}, tree, seed


# ---------------------------------------------------------------------------
# 五、排序網路
# ---------------------------------------------------------------------------
def staircase(n):
    return tuple(range(n - 1, 0, -1))


def _corners(shape):
    return [i for i in range(len(shape)) if shape[i] > 0 and (i + 1 == len(shape) or shape[i + 1] < shape[i])]


def syt_all(shape):
    """形狀 shape 的全部標準楊表（list of list of rows）；由最大的數放在角落遞迴。"""
    N = sum(shape)
    if N == 0:
        return [[[] for _ in shape]]
    out = []
    for i in _corners(list(shape)):
        s = list(shape)
        s[i] -= 1
        for T in syt_all(tuple(s)):
            T = [row[:] for row in T]
            T[i].append(N)
            out.append(T)
    return out


def hook_walk(shape, rng):
    """Greene–Nijenhuis–Wilf：均勻抽一個標準楊表。"""
    s = list(shape)
    T = [[0] * r for r in shape]
    for m in range(sum(shape), 0, -1):
        r = int(rng.integers(m))                      # 均勻抽一格：先依列長找列
        i = 0
        while r >= s[i]:
            r -= s[i]
            i += 1
        j = r
        while True:
            arm = s[i] - 1 - j
            leg = 0
            while i + 1 + leg < len(s) and s[i + 1 + leg] > j:
                leg += 1
            if arm + leg == 0:
                break
            k = int(rng.integers(arm + leg))
            if k < arm:
                j = j + 1 + k
            else:
                i = i + 1 + (k - arm)
        T[i][j] = m
        s[i] -= 1
    return T


def edelman_greene(T, n):
    """T：階梯形 δ_n 的標準楊表。每次取最大數所在的角落 (i, j)（i + j = n − 2）記下 s_{j+1}，
    把空格往 (0, 0) 滑（換成上、左兩鄰較大的那個），(0, 0) 補一個比全部都小的數。回傳 1 起算的交換位置。
    （和「補 0、全部加 1」等價：只比大小，所以改成每次補 0, −1, −2, …，最大的數依序是 N, N − 1, …）"""
    T = [row[:] for row in T]
    N = comb(n, 2)
    where = {T[i][j]: (i, j) for i in range(len(T)) for j in range(len(T[i]))}
    order = list(range(N, 0, -1))                     # 目前的數由大到小（新補的數永遠最小，接在後面）
    word = []
    for t in range(N):
        i, j = where.pop(order[t])
        word.append(j + 1)
        while (i, j) != (0, 0):
            up = T[i - 1][j] if i > 0 else None
            left = T[i][j - 1] if j > 0 else None
            if left is None or (up is not None and up > left):
                T[i][j] = up
                where[up] = (i, j)
                i -= 1
            else:
                T[i][j] = left
                where[left] = (i, j)
                j -= 1
        T[0][0] = -t
        where[-t] = (0, 0)
        order.append(-t)
    return word


def is_reduced_w0(word, n):
    p = list(range(1, n + 1))
    for k in word:
        if p[k - 1] > p[k]:
            return False
        p[k - 1], p[k] = p[k], p[k - 1]
    return p == list(range(n, 0, -1))


def reduced_word_count(n):
    from functools import lru_cache as _lc

    @_lc(maxsize=None)
    def f(w):
        if all(w[k] > w[k + 1] for k in range(n - 1)):
            return 1
        s = 0
        for k in range(n - 1):
            if w[k] < w[k + 1]:
                v = list(w)
                v[k], v[k + 1] = v[k + 1], v[k]
                s += f(tuple(v))
        return s

    return f(tuple(range(1, n + 1)))


def stanley(n):
    num = factorial(comb(n, 2))
    den = 1
    for k in range(1, n):
        den *= (2 * k - 1) ** (n - k)
    return num // den


def sorting_network(n, seed):
    return edelman_greene(hook_walk(staircase(n), np.random.default_rng(seed)), n)


def wiring(n, word):
    """pos[v][t]：值 v（0..n−1）在第 t 步之後的位置（t = 0..N）。"""
    p = list(range(n))
    pos = np.zeros((n, len(word) + 1), int)
    pos[p, 0] = np.arange(n)
    for t, k in enumerate(word, 1):
        p[k - 1], p[k] = p[k], p[k - 1]
        for i, v in enumerate(p):
            pos[v, t] = i
    return pos


# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def numbers():
    V, P, F = solid()
    sizes = sorted(len(f) for f, _ in F)
    H4 = walk("heap", 4)
    return dict(
        f4=tuple(fvector(P)[:3]), sizes=(sizes.count(4), sizes.count(6)),
        f5=tuple(PH.face_counts(5)), f6=tuple(PH.face_counts(6)),
        vol3=float(ConvexHull(proj(PH.vertices(3))[:, :2]).volume), vol4=float(ConvexHull(P).volume),
        cov3=covolume(3), cov4=covolume(4),
        edges4=PH.edge_count(4), fubini4=PH.ordered_bell(4),
        heap_chords=sum(1 for s in steps(H4) if not s), sjt_closed=all(steps(walk("sjt", 4), closed=True)),
        mahonian4=tuple(mahonian(4)), mahonian5=tuple(mahonian(5)),
        zono=tuple(tuple(fvector(Z)) for Z in zonotope_steps()),
        rw=tuple(reduced_word_count(n) for n in range(3, 7)),
        surface=6 * 2 + 8 * 3 * math.sqrt(3),
    )


def _sage():
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else {}


def check():
    N = numbers()
    V, P, F = solid()
    # 一、截角八面體：24 頂點、36 邊、14 面（6 正方形、8 六邊形）；面 ↔ 子集；7 種方向各兩面
    assert N["f4"] == (24, 36, 14) and N["sizes"] == (6, 8)
    subs = [facet_subset(f) for f in F]
    assert len(set(subs)) == 14 and all(len(f[0]) == PH.facet_vertex_count(4, len(S)) for f, S in zip(F, subs))
    cls = [axis_class(S) for S in subs]
    assert sorted(cls) == sorted(list(range(7)) * 2)
    for f, S in zip(F, subs):                          # 外法向量 ∝ proj(−1_S)（S 拿小的值 → 往 −1_S 那邊）
        ind = np.array([-1.0 if i + 1 in S else 0.0 for i in range(4)])
        d = proj(ind + 2.5)
        assert np.allclose(f[1], d / np.linalg.norm(d), atol=1e-9)
    # 二、鋪磚：體積 = 格點的基本體積
    assert abs(N["vol3"] - 3 * math.sqrt(3)) < 1e-9 and abs(N["cov3"] - N["vol3"]) < 1e-9
    assert abs(N["vol4"] - 32) < 1e-9 and abs(N["cov4"] - 32) < 1e-9
    assert len(hex_tiles(2)) == 19
    # 三、走法：SJT 是漢米爾頓圈（每步都是邊）；Heap 也走遍 24 個頂點，但有些步是弦
    for kind in ("sjt", "heap", "lex"):
        assert sorted(walk(kind, 4)) == sorted(V)
    assert N["sjt_closed"] and N["heap_chords"] == sum(1 for i, j in HP.heap_swaps(4) if j - i > 1)
    B = barcode("sjt", 5)
    assert B.shape == (5, 120) and all(sorted(B[:, t]) == [1, 2, 3, 4, 5] for t in range(120))
    # 四、Coxeter 投影：轉 2π/n = 位置循環移位，點集不變
    for n in (5, 6):
        z, E = coxeter(n)
        Z = np.array(list(z.values()))
        w = np.exp(2j * np.pi / n)
        assert len(E) == PH.edge_count(n)
        assert all(np.abs(Z - x * w).min() < 1e-9 for x in Z)
    pos, E = weak_order(5)
    assert len(E) == PH.edge_count(5) and sorted(pos[w][1] for w in pos) == sorted(
        r for r, m in enumerate(N["mahonian5"]) for _ in range(m))
    g = fubini_grid()
    assert len(g) == 75 == N["fubini4"] and [sum(1 for k, _ in g if k == b) for b in (1, 2, 3, 4)] == [1, 14, 36, 24]
    assert N["zono"][-1] == (24, 36, 14, 1)
    Z = zonotope_steps()[-1] + 1                        # 加 (1, …, 1)：頂點就是排列
    assert {tuple(int(round(x)) for x in z) for z in Z[[i for i in ConvexHull(proj(Z)).vertices]]} == set(V)
    # 展開圖：13 條樹邊、每一面都等距（邊長 √2）、互不重疊、總面積 = 表面積
    place, tree, _ = net()
    assert len(place) == 14 and len(tree) == 13
    area = 0.0
    for f, Q in place.items():
        e = np.linalg.norm(np.roll(Q, -1, 0) - Q, axis=1)
        assert np.allclose(e, math.sqrt(2))
        area += 0.5 * abs(np.dot(Q[:, 0], np.roll(Q[:, 1], -1)) - np.dot(Q[:, 1], np.roll(Q[:, 0], -1)))
    assert abs(area - N["surface"]) < 1e-9
    assert not any(_sat_overlap(place[a], place[b]) for a, b in combinations(place, 2))
    # 五、排序網路：Edelman–Greene 是雙射（n = 4、5 全部楊表 → 全部約化字），個數 = Stanley 公式
    for n in (3, 4, 5):
        T = syt_all(staircase(n))
        words = {tuple(edelman_greene(t, n)) for t in T}
        assert len(words) == len(T) == reduced_word_count(n) == stanley(n)
        assert all(is_reduced_w0(w, n) for w in words)
    assert N["rw"] == tuple(stanley(n) for n in range(3, 7)) == (2, 16, 768, 292864)
    rng = np.random.default_rng(0)                      # hook walk 均勻：δ_4 的 16 個楊表，各約 1/16
    T16 = [str(t) for t in syt_all(staircase(4))]
    cnt = np.zeros(16)
    for _ in range(4000):
        cnt[T16.index(str(hook_walk(staircase(4), rng)))] += 1
    assert cnt.min() > 180 and cnt.max() < 320
    w = sorting_network(12, 1)
    assert len(w) == comb(12, 2) and is_reduced_w0(w, 12)
    pos = wiring(12, w)
    assert (pos[:, -1] == np.arange(12)[::-1]).all()
    # Sage
    S = _sage()
    if S:
        for n in (3, 4, 5, 6):
            assert S["f_vector"][str(n)] == [1] + PH.face_counts(n)          # Sage 多一個空面
        assert abs(S["vol3"] - N["vol3"]) < 1e-9 and abs(S["vol4"] - N["vol4"]) < 1e-9
        assert abs(S["cov3"] - N["cov3"]) < 1e-9 and abs(S["cov4"] - N["cov4"]) < 1e-9
        assert sorted(S["face_sizes4"]) == sorted(len(f) for f, _ in F)
        assert [tuple(x) for x in S["zono_f"]] == [(1,) + z for z in N["zono"]]
        assert tuple(S["mahonian"]["4"]) == N["mahonian4"] and tuple(S["mahonian"]["5"]) == N["mahonian5"]
        assert tuple(S["rw"]) == N["rw"]
        E4 = {frozenset(map(tuple, e)) for e in S["edges4"]}
        assert E4 == {frozenset(e) for e in PH.edges(4)}
        H4 = walk("heap", 4)
        assert sum(1 for a, b in zip(H4, H4[1:]) if frozenset((a, b)) not in E4) == N["heap_chords"]
        sj = walk("sjt", 4)
        assert all(frozenset((a, b)) in E4 for a, b in zip(sj, sj[1:] + sj[:1]))
        assert S["sjt_hamiltonian"] and S["fubini4"] == N["fubini4"]
    return bool(S)


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("perm_forms：截角八面體、鋪磚體積、SJT／Heap、Coxeter 投影、弱序、75 個面、Minkowski 和、展開圖、排序網路全部驗證通過"
          + ("（已和 Sage 對照）" if sage else "（Sage 未對照）"))
