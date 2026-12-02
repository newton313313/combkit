"""
poly_forms.py —— 多面體與四維正多胞體（polyart）的數學：六個四維正多胞體、單純形／超立方體／正軸體、
Coxeter 平面的投影、Schlegel 圖、600 胞體的 Hopf 十邊形、Wythoff 萬花筒（Platonic、Archimedes 與扭稜多面體）、
展開圖、帶狀多面體、面格、f-向量與 Steinitz 區域、四維多胞體的截面。

    hull(V)                       凸包的刻面：(頂點指標的 frozenset, 單位外法向量 n, h)，刻面在 n·x = h 上
    face_levels(V)                各維的面（由刻面兩兩相交得到）；f_vector(V)；min_edges(V) 最短距離的頂點對
    simplex(n)、cube(n)、cross(n)、cell24()、cell600()、cell120()、duoprism(p, q)
    REGULAR                       六個四維正多胞體（名稱、Schläfli 記號、Coxeter 型）；regular(key) 取頂點
    simple_roots_A/B/F4/H4、coxeter_plane(S)   Coxeter 元 c = s₁⋯s_n、Coxeter 數 h、平面的正交基
    petrie(key)                   正多胞體投影到 Coxeter 平面（2D 座標、邊、每個頂點所在的環）
    family_petrie(kind, n)        n 維單純形、超立方體、正軸體的 Coxeter 平面投影
    schlegel(V, k, delta)         從第 k 個刻面外一點做中心投影，得到 3D 的 Schlegel 圖與每個頂點的 4D 深度
    qmul(a, b)、hopf_decagons()   單位四元數；600 胞體（二元二十面體群 2I）被 ⟨ζ⟩（10 階）的陪集分成 12 個大圓十邊形
    stereo(Q, p)                  S³ → ℝ³ 的球極投影
    mirrors(g)、wythoff(g, rings)、snub(g)    g = "T"、"O"、"I"：反射群的鏡面與 Wythoff 構造
    solid(V)                      3D 凸多面體：頂點、面（從外面看逆時針）、法向量；vertex_config(S) 頂點組態（如 3.4.3.4）
    unfold(S, seed, tries)        找不重疊的展開圖（對偶圖的生成樹，凸多邊形的分離軸檢驗）
    zonohedron(G)                 帶狀多面體（線段 [−g/2, g/2] 的 Minkowski 和）：面依法向量分組，每面是 zonogon
    steinitz_points()             各族 3 維多胞體的 (f₀, f₂)
    slice4(V, E, d, t)            四維多胞體與超平面 d·x = t 的截面（3D 凸多面體）
    check()                       所有核對（含讀 data/poly_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import fsolve, nnls
from scipy.spatial import ConvexHull

DATA = Path(__file__).resolve().parent / "data"
PHI = (1 + 5 ** 0.5) / 2

# ---------------------------------------------------------------- 參數（polyart 的 12 張）
REGULAR = {  # key: (名稱, Schläfli 記號, Coxeter 型)
    "5":   ("5-cell", "{3,3,3}", "A4"),
    "8":   ("tesseract", "{4,3,3}", "B4"),
    "16":  ("16-cell", "{3,3,4}", "B4"),
    "24":  ("24-cell", "{3,4,3}", "F4"),
    "120": ("120-cell", "{5,3,3}", "H4"),
    "600": ("600-cell", "{3,3,5}", "H4"),
}
FAMILY_N = (4, 5, 6, 7, 8, 9)
SCHLEGEL_DELTA = {"5": 0.9, "8": 0.6, "16": 0.4, "24": 0.5, "120": 0.2, "600": 0.033, "duo": 0.5}   # 要小於 schlegel_limit
RINGS = ((0,), (1,), (2,), (0, 1), (1, 2), (0, 2), (0, 1, 2))
ZONO = ("RD", "RI", "RT", "tCO", "RE", "tID", "P7", "P12")
SLICES = ("8", "24", "600", "120")                       # 頂點先（8、600）、胞先（24、120）
SLICE_S = {"8": ("3/4", "1/2", "3/8", "1/4", "1/8", "0"),   # 截面的高度 t = s · h_max（s 是分數，Sage 用同一個字串）
           "24": ("1", "4/5", "3/5", "2/5", "1/5", "0"),
           "600": ("9/10", "4/5", "1/2", "2/5", "1/5", "0"),
           "120": ("1", "4/5", "3/5", "3/10", "1/5", "0")}
NAMES = {"3.3.3": "tetrahedron", "4.4.4": "cube", "3.3.3.3": "octahedron", "5.5.5": "dodecahedron",
         "3.3.3.3.3": "icosahedron", "3.6.6": "truncated tetrahedron", "3.4.3.4": "cuboctahedron",
         "3.8.8": "truncated cube", "4.6.6": "truncated octahedron", "3.4.4.4": "rhombicuboctahedron",
         "4.6.8": "truncated cuboctahedron", "3.3.3.3.4": "snub cube", "3.5.3.5": "icosidodecahedron",
         "3.10.10": "truncated dodecahedron", "5.6.6": "truncated icosahedron", "3.4.5.4": "rhombicosidodecahedron",
         "4.6.10": "truncated icosidodecahedron", "3.3.3.3.5": "snub dodecahedron"}
PLATONIC = ("3.3.3", "4.4.4", "3.3.3.3", "5.5.5", "3.3.3.3.3")
ARCHIMEDEAN = ("3.6.6", "3.4.3.4", "3.8.8", "4.6.6", "3.4.4.4", "4.6.8", "3.3.3.3.4",
               "3.5.3.5", "3.10.10", "5.6.6", "3.4.5.4", "4.6.10", "3.3.3.3.5")
LATTICE_SEED, LATTICE_N = 7, 160                         # Steinitz 圖的隨機格點多面體


# ---------------------------------------------------------------- 基本工具
def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def _parity(p):
    return sum(1 for a in range(len(p)) for b in range(a + 1, len(p)) if p[a] > p[b]) % 2


EVEN4 = [p for p in itertools.permutations(range(4)) if _parity(p) == 0]


def _key(p, dec=6):
    return tuple(int(v) for v in np.round(np.asarray(p, float) * 10 ** dec))


def dedupe(P, dec=6):
    seen, out = set(), []
    for p in np.asarray(P, float):
        k = _key(p, dec)
        if k not in seen:
            seen.add(k)
            out.append(p)
    return np.array(out)


def affine_coords(V):
    """V 在仿射包裡的座標：以重心為原點的正交基（列是基向量）。"""
    V = np.asarray(V, float)
    c = V.mean(0)
    U, s, Wt = np.linalg.svd(V - c, full_matrices=False)
    r = int((s > 1e-9 * max(s[0], 1.0)).sum())
    return (V - c) @ Wt[:r].T, c, Wt[:r]


def hull(V):
    """刻面：(頂點指標的 frozenset, 單位外法向量 n（原座標）, h)，n·x = h。用所有點判斷共面，不靠三角化。
    輸入點可以有不是頂點的（落在面或邊上）：只有落在 d 個線性獨立的刻面上的點才算頂點，刻面的指標集合只留頂點。"""
    V = np.asarray(V, float)
    X, c, B = affine_coords(V)
    H = ConvexHull(X)
    d = X.shape[1]
    tol = 1e-7 * max(1.0, np.abs(X).max())
    raw, seen = [], set()
    for eq in H.equations:
        n, b = eq[:-1], eq[-1]
        idx = frozenset(np.nonzero(np.abs(X @ n + b) < tol)[0].tolist())
        if idx in seen:
            continue
        seen.add(idx)
        raw.append((idx, n, b))
    ext = set()
    for i in range(len(X)):
        Ns = [n for idx, n, b in raw if i in idx]
        if len(Ns) >= d and np.linalg.matrix_rank(np.array(Ns), tol=1e-7) == d:
            ext.add(i)
    out = []
    for idx, n, b in raw:
        n0 = n @ B
        out.append((frozenset(idx & ext), n0, float(-b + n0 @ c)))
    return out


def extreme_points(V):
    """凸包的頂點（指標，由小到大）。"""
    return sorted(set().union(*[f[0] for f in hull(V)]))


def face_levels(V, facets=None):
    """各維的面（頂點集合）：k 維面 = (k+1) 維面與刻面的交集中維數是 k 的。"""
    V = np.asarray(V, float)
    X, c, B = affine_coords(V)
    d = X.shape[1]
    F = [f[0] for f in (facets if facets is not None else hull(V))]
    dims = {}

    def dim(S):
        if S not in dims:
            P = X[sorted(S)]
            dims[S] = int(np.linalg.matrix_rank(P[1:] - P[0], tol=1e-7)) if len(S) > 1 else 0
        return dims[S]
    L = {d - 1: set(F)}
    for k in range(d - 2, -1, -1):
        cand = set()
        for A in L[k + 1]:
            for G in F:
                I = A & G
                if I and I != A:
                    cand.add(I)
        L[k] = {I for I in cand if dim(I) == k}
    return L


def f_vector(V, facets=None):
    L = face_levels(V, facets)
    return tuple(len(L[k]) for k in range(len(L)))


def min_edges(V, rtol=1e-6):
    V = np.asarray(V, float)
    D = np.linalg.norm(V[:, None] - V[None], axis=-1)
    np.fill_diagonal(D, np.inf)
    m = D.min()
    i, j = np.nonzero(np.triu(D < m * (1 + rtol), 1))
    return list(zip(i.tolist(), j.tolist()))


# ---------------------------------------------------------------- 多胞體
def simplex(n):
    return np.eye(n + 1)


def cube(n):
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)))


def cross(n):
    return np.vstack([np.eye(n), -np.eye(n)])


def cell24():
    out = set()
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.product((1.0, -1.0), repeat=2):
            v = [0.0] * 4
            v[i], v[j] = a, b
            out.add(tuple(v))
    return np.array(sorted(out))


@lru_cache(maxsize=None)
def _cell600():
    out = [s * e for e in np.eye(4) for s in (1.0, -1.0)]
    out += [np.array(s) for s in itertools.product((0.5, -0.5), repeat=4)]
    for sg in itertools.product((1, -1), repeat=3):
        base = np.array([0.0, sg[0] * 0.5, sg[1] * PHI / 2, sg[2] / (2 * PHI)])
        for p in EVEN4:
            out.append(base[list(p)])
    return dedupe(out)


def cell600():
    return _cell600().copy()


@lru_cache(maxsize=None)
def _cell120():
    V = _cell600()
    return np.array([V[sorted(f[0])].mean(0) for f in hull(V)])


def cell120():
    """600 胞體的 600 個四面體胞的重心（對偶）。"""
    return _cell120().copy()


def duoprism(p, q):
    a = 2 * np.pi * np.arange(p) / p
    b = 2 * np.pi * np.arange(q) / q
    return np.array([[math.cos(x), math.sin(x), math.cos(y), math.sin(y)] for x in a for y in b])


def regular(key):
    return {"5": lambda: simplex(4), "8": lambda: cube(4), "16": lambda: cross(4), "24": cell24,
            "120": cell120, "600": cell600}[key]()


# ---------------------------------------------------------------- Coxeter 平面
def _e(n, i):
    v = np.zeros(n)
    v[i] = 1.0
    return v


def simple_roots_A(n):
    return np.array([_e(n + 1, i) - _e(n + 1, i + 1) for i in range(n)])


def simple_roots_B(n):
    return np.array([_e(n, i) - _e(n, i + 1) for i in range(n - 1)] + [_e(n, n - 1)])


def simple_roots_F4():
    return np.array([_e(4, 1) - _e(4, 2), _e(4, 2) - _e(4, 3), _e(4, 3), 0.5 * np.array([1.0, -1, -1, -1])])


def simple_roots_of(R, v=None):
    """非晶體的根系也適用：正根中不能寫成其他正根的非負組合的就是單根。"""
    R = np.asarray(R, float)
    v = np.arange(1, R.shape[1] + 1) * np.array([1.0, PHI, PHI ** 2, PHI ** 3, 2.7, 3.1][:R.shape[1]]) + 0.1234 \
        if v is None else v
    pos = R[R @ v > 0]
    simple = []
    for i, a in enumerate(pos):
        _, res = nnls(np.delete(pos, i, axis=0).T, a)
        if res > 1e-9:
            simple.append(a)
    return np.array(simple)


def simple_roots(t):
    if t == "A4":
        return simple_roots_A(4)
    if t == "B4":
        return simple_roots_B(4)
    if t == "F4":
        return simple_roots_F4()
    if t == "H4":
        S = simple_roots_of(_cell600())
        assert len(S) == 4
        return S
    raise ValueError(t)


def refl(a):
    a = np.asarray(a, float)
    return np.eye(len(a)) - 2 * np.outer(a, a) / (a @ a)


def coxeter_plane(S):
    c = np.eye(S.shape[1])
    for a in S:
        c = c @ refl(a)
    h, P = 1, c.copy()
    while not np.allclose(P, np.eye(len(c)), atol=1e-8):
        P = P @ c
        h += 1
        assert h < 200
    w, Vv = np.linalg.eig(c)
    k = int(np.argmin(np.abs(w - np.exp(2j * np.pi / h))))
    v = Vv[:, k]
    u, s = v.real, v.imag
    u = u / np.linalg.norm(u)
    s = s - (s @ u) * u
    s = s / np.linalg.norm(s)
    return c, h, u, s


def rings_of(P2, dec=4):
    r = np.round(np.hypot(P2[:, 0], P2[:, 1]), dec)
    levels = sorted(set(r.tolist()))
    return np.array([levels.index(x) for x in r]), levels


@lru_cache(maxsize=None)
def _petrie(key):
    V = regular(key)
    c, h, u, s = coxeter_plane(simple_roots(REGULAR[key][2]))
    Vc = V - V.mean(0)
    P2 = np.c_[Vc @ u, Vc @ s]
    E = min_edges(V)
    ring, levels = rings_of(P2)
    return P2, E, ring, h


def petrie(key):
    P2, E, ring, h = _petrie(key)
    return P2.copy(), list(E), ring.copy(), h


@lru_cache(maxsize=None)
def _family(kind, n):
    if kind == "simplex":
        V, S = simplex(n), simple_roots_A(n)
    elif kind == "cube":
        V, S = cube(n), simple_roots_B(n)
    else:
        V, S = cross(n), simple_roots_B(n)
    c, h, u, s = coxeter_plane(S)
    Vc = V - V.mean(0)
    P2 = np.c_[Vc @ u, Vc @ s]
    E = min_edges(V)
    ring, levels = rings_of(P2)
    return P2, E, ring, h


def family_petrie(kind, n):
    P2, E, ring, h = _family(kind, n)
    return P2.copy(), list(E), ring.copy(), h


def family_f(kind, n):
    """公式：f_k(Δ_n) = C(n+1, k+1)，f_k(□_n) = 2^{n−k} C(n, k)，f_k(◇_n) = 2^{k+1} C(n, k+1)。"""
    if kind == "simplex":
        return tuple(math.comb(n + 1, k + 1) for k in range(n))
    if kind == "cube":
        return tuple(2 ** (n - k) * math.comb(n, k) for k in range(n))
    return tuple(2 ** (k + 1) * math.comb(n, k + 1) for k in range(n))


# ---------------------------------------------------------------- Schlegel 圖
def schlegel(V, k=0, delta=0.3, facets=None):
    """從刻面 k 外面一點 p = c + δ·R·n 做中心投影到刻面所在的超平面。回傳 3D 座標、4D 深度（離刻面的距離）、刻面。"""
    V = affine_coords(V)[0]                              # 先換到仿射包的座標（5 胞體在 ℝ⁵ 裡）
    F = hull(V) if facets is None else facets
    idx, n, h = F[k]
    c = V[sorted(idx)].mean(0)
    R = np.linalg.norm(V, axis=1).max()
    p = c + delta * R * n
    t = (h - n @ p) / ((V - p) @ n)
    X = p + t[:, None] * (V - p)
    B = np.linalg.svd(np.eye(len(n)) - np.outer(n, n))[0][:, :len(n) - 1].T
    Y = (X - c) @ B.T
    depth = h - V @ n
    return Y, depth, F


def schlegel_limit(V, k=0):
    """視點 p = c + δ·R·n 要在刻面 k 的外側、其他刻面的內側（只看得到這一個刻面）：δ 的上限。"""
    V = affine_coords(V)[0]
    F = hull(V)
    idx, n, h = F[k]
    c = V[sorted(idx)].mean(0)
    R = np.linalg.norm(V, axis=1).max()
    lim = np.inf
    for j, (idx2, n2, h2) in enumerate(F):
        if j != k and (n2 @ n) > 1e-12:
            lim = min(lim, (h2 - n2 @ c) / (R * (n2 @ n)))
    return lim


# ---------------------------------------------------------------- 四元數與 Hopf 十邊形
def qmul(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    w1, x1, y1, z1 = np.moveaxis(a, -1, 0)
    w2, x2, y2, z2 = np.moveaxis(b, -1, 0)
    return np.stack([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
                     w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
                     w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2], -1)


def qconj(a):
    a = np.array(a, float)
    a[..., 1:] *= -1
    return a


def hopf_map(q, u):
    """h(q) = q u q̄（u 是純四元數），在右陪集 q⟨ζ⟩ 上是常數。"""
    U = np.r_[0.0, u]
    return qmul(qmul(q, U), qconj(q))[..., 1:]


@lru_cache(maxsize=None)
def _hopf():
    G = _cell600()
    zeta = [g for g in G if abs(g[0] - PHI / 2) < 1e-9][0]            # 實部 cos 36°：10 階
    u = unit(zeta[1:])
    powers = [np.r_[1.0, 0, 0, 0]]
    for _ in range(9):
        powers.append(qmul(powers[-1], zeta))
    left = {i for i in range(len(G))}
    index = {_key(g): i for i, g in enumerate(G)}
    cosets = []
    while left:
        i = min(left)
        C = [index[_key(qmul(G[i], z))] for z in powers]
        cosets.append(C)
        left -= set(C)
    return G, cosets, u, zeta


def hopf_decagons():
    G, cosets, u, zeta = _hopf()
    return G.copy(), [list(c) for c in cosets], u.copy(), zeta.copy()


def hopf_pole():
    """S² 上 12 個底點（正二十面體）的一個面心 b，取 h(p) = b 的 p 當投影極點：沒有十邊形經過它，圖形有 3 重對稱。"""
    G, cosets, u, zeta = _hopf()
    base = np.array([unit(hopf_map(G[c[0]], u)) for c in cosets])
    D = base @ base.T
    np.fill_diagonal(D, -2)
    i = 0
    nb = np.argsort(-D[i])[:5]
    j = nb[0]
    k = [m for m in nb[1:] if D[j, m] > 0.4][0]
    b = unit(base[i] + base[j] + base[k])
    r = unit(np.r_[1 + u @ b, np.cross(u, b)])
    return r, b, base


def stereo(Q, p):
    """S³ → ℝ³：從 p 投影到 p 的正交補空間（基是 B 的列）。"""
    Q = np.asarray(Q, float)
    B = np.linalg.svd(np.eye(4) - np.outer(p, p))[0][:, :3].T
    return (Q @ B.T) / (1 - Q @ p)[..., None], B


# ---------------------------------------------------------------- 3D：Wythoff 構造
def _h3_roots():
    out = [s * e for e in np.eye(3) for s in (1.0, -1.0)]
    for sg in itertools.product((1, -1), repeat=3):
        base = np.array([sg[0] * PHI / 2, sg[1] * 0.5, sg[2] / (2 * PHI)])
        for k in range(3):
            out.append(np.roll(base, k))
    return np.array(out)


@lru_cache(maxsize=None)
def mirrors(g):
    """單位鏡面法向量，排成鏈 0 —p— 1 —q— 2（p ≥ q）；基本腔室是 {x : a_i·x ≥ 0}。"""
    if g == "T":
        S = np.array([[0, 1, -1], [1, -1, 0], [0, 1, 1]], float)
    elif g == "O":
        S = np.array([[0, 0, 1], [0, 1, -1], [1, -1, 0]], float)
    else:
        S = simple_roots_of(_h3_roots(), v=np.array([1.0, PHI, PHI ** 2 + 0.1]))
    S = np.array([unit(a) for a in S])
    G = S @ S.T
    mid = [i for i in range(3) if all(abs(G[i, j]) > 1e-9 for j in range(3) if j != i)][0]
    ends = [i for i in range(3) if i != mid]
    lab = {e: int(round(math.pi / (math.pi - math.acos(np.clip(G[e, mid], -1, 1))))) for e in ends}
    ends.sort(key=lambda e: -lab[e])
    order = [ends[0], mid, ends[1]]
    return S[order], (lab[ends[0]], lab[ends[1]])


def orbit(v, gens, limit=200):
    pts = [np.asarray(v, float)]
    seen = {_key(v)}
    i = 0
    while i < len(pts):
        for M in gens:
            w = M @ pts[i]
            k = _key(w)
            if k not in seen:
                seen.add(k)
                pts.append(w)
                assert len(pts) <= limit
        i += 1
    return np.array(pts)


def wythoff_point(g, rings):
    S, pq = mirrors(g)
    r = np.array([1.0 if i in rings else 0.0 for i in range(3)])
    return np.linalg.solve(S, r)


def wythoff(g, rings):
    S, pq = mirrors(g)
    V = orbit(wythoff_point(g, rings), [refl(a) for a in S])
    return V / np.linalg.norm(V, axis=1).max()


def snub_point(g):
    S, pq = mirrors(g)
    R = [refl(a) for a in S]
    rot = [R[0] @ R[1], R[1] @ R[2], R[0] @ R[2]]

    def v_of(x):
        return unit(np.linalg.solve(S, np.array([x[0], x[1], 1.0])))

    def f(x):
        v = v_of(x)
        e = [np.linalg.norm(v - M @ v) for M in rot]
        return [e[0] - e[1], e[1] - e[2]]
    x = fsolve(f, [1.0, 1.0], xtol=1e-14)
    assert max(abs(np.array(f(x)))) < 1e-10
    return v_of(x), rot


def snub(g):
    v, rot = snub_point(g)
    return orbit(v, rot)


def order_face(V, idx, n):
    idx = list(idx)
    P = V[idx]
    c = P.mean(0)
    a = unit(P[0] - c)
    b = np.cross(n, a)
    ang = np.arctan2((P - c) @ b, (P - c) @ a)
    return [idx[i] for i in np.argsort(ang)]


def solid(V):
    """3D 凸多面體：只留凸包的頂點（重新編號），面從外面看逆時針。"""
    V = np.asarray(V, float)
    keep = extreme_points(V)
    V = V[keep]
    F, N = [], []
    for idx, n, h in hull(V):
        F.append(order_face(V, idx, n))
        N.append(n)
    return {"V": V, "F": F, "N": np.array(N)}


def solid_f(S):
    E = {frozenset(e) for f in S["F"] for e in zip(f, f[1:] + f[:1])}
    return (len(S["V"]), len(E), len(S["F"]))


def vertex_config(S, v=0):
    nxt, prv = {}, {}
    for fi, f in enumerate(S["F"]):
        if v in f:
            k = f.index(v)
            nxt[fi] = f[(k + 1) % len(f)]
            prv[fi] = f[(k - 1) % len(f)]
    start = next(iter(nxt))
    seq, cur = [], start
    while True:
        seq.append(len(S["F"][cur]))
        cur = [g for g in prv if prv[g] == nxt[cur]][0]
        if cur == start:
            break
    rots = [tuple(seq[i:] + seq[:i]) for i in range(len(seq))]
    rots += [tuple(reversed(r)) for r in rots]
    return ".".join(str(x) for x in min(rots))


@lru_cache(maxsize=None)
def kaleidoscope():
    """{(g, rings 或 'snub'): 頂點}，g = T、O、I。"""
    out = {}
    for g in "TOI":
        for r in RINGS:
            out[(g, r)] = wythoff(g, r)
        out[(g, "snub")] = snub(g)
    return out


@lru_cache(maxsize=None)
def _uniform():
    """頂點組態 → 3D 多面體（5 個 Platonic 與 13 個 Archimedes）。"""
    out = {}
    for key, V in kaleidoscope().items():
        S = solid(V)
        out.setdefault(vertex_config(S), S)
    return out


def uniform(cfg):
    S = _uniform()[cfg]
    return {"V": S["V"].copy(), "F": [list(f) for f in S["F"]], "N": S["N"].copy()}


def face_counts(S):
    c = {}
    for f in S["F"]:
        c[len(f)] = c.get(len(f), 0) + 1
    return dict(sorted(c.items()))


def edge_over_radius(S):
    f = S["F"][0]
    return float(np.linalg.norm(S["V"][f[0]] - S["V"][f[1]]) / np.linalg.norm(S["V"], axis=1).max())


# ---------------------------------------------------------------- 展開圖
def _dual_adjacency(S):
    emap = {}
    for fi, f in enumerate(S["F"]):
        for a, b in zip(f, f[1:] + f[:1]):
            emap.setdefault(frozenset((a, b)), []).append(fi)
    adj = {i: [] for i in range(len(S["F"]))}
    for e, fs in emap.items():
        assert len(fs) == 2, fs
        i, j = fs
        adj[i].append((j, tuple(sorted(e))))
        adj[j].append((i, tuple(sorted(e))))
    return adj


def _tree(adj, root, rng, mode):
    """mode 0：亂序 BFS（比較緊湊）；mode 1：隨機權重的 Prim。回傳 (父, 子, 邊) 的順序。"""
    seen, order = {root}, []
    if mode == 0:
        q = [root]
        while q:
            nq = []
            for f in q:
                nb = list(adj[f])
                rng.shuffle(nb)
                for g, e in nb:
                    if g not in seen:
                        seen.add(g)
                        order.append((f, g, e))
                        nq.append(g)
            rng.shuffle(nq)
            q = nq
        return order
    import heapq
    hp = [(rng.random(), root, g, e) for g, e in adj[root]]
    heapq.heapify(hp)
    while hp:
        w, f, g, e = heapq.heappop(hp)
        if g in seen:
            continue
        seen.add(g)
        order.append((f, g, e))
        for h2, e2 in adj[g]:
            if h2 not in seen:
                heapq.heappush(hp, (rng.random(), g, h2, e2))
    return order


def _place(S, root, order):
    V, F, N = S["V"], S["F"], S["N"]
    f0 = F[root]
    a = unit(V[f0[1]] - V[f0[0]])
    b = np.cross(N[root], a)
    pos = {root: {v: np.array([(V[v] - V[f0[0]]) @ a, (V[v] - V[f0[0]]) @ b]) for v in f0}}
    for par, ch, (ea, eb) in order:
        A, B = pos[par][ea], pos[par][eb]
        cen = np.mean(list(pos[par].values()), axis=0)
        e2 = B - A
        m = unit(np.array([-e2[1], e2[0]]))
        if (cen - A) @ m > 0:
            m = -m
        e3 = V[eb] - V[ea]
        L = np.linalg.norm(e3)
        eh = e3 / L
        d = {}
        for v in F[ch]:
            w = V[v] - V[ea]
            al = w @ eh
            d[v] = A + (al / L) * e2 + np.linalg.norm(w - al * eh) * m
        pos[ch] = d
    return [np.array([pos[i][v] for v in F[i]]) for i in range(len(F))]


def _sat(P, Q, eps):
    for poly in (P, Q):
        n = len(poly)
        for i in range(n):
            e = poly[(i + 1) % n] - poly[i]
            ax = np.array([-e[1], e[0]]) / np.linalg.norm(e)
            a, b = P @ ax, Q @ ax
            if a.max() <= b.min() + eps or b.max() <= a.min() + eps:
                return False
    return True


def _fit(polys, aspect):
    P = np.vstack(polys)
    best = None
    for th in np.linspace(0, np.pi, 90, endpoint=False):
        R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        Q = P @ R.T
        w, h = np.ptp(Q[:, 0]), np.ptp(Q[:, 1])
        s = max(w / aspect, h)
        if best is None or s < best[0]:
            best = (s, th)
    return best


def any_overlap(polys, eps=1e-6):
    C = np.array([p.mean(0) for p in polys])
    r = np.array([np.linalg.norm(p - p.mean(0), axis=1).max() for p in polys])
    D = np.linalg.norm(C[:, None] - C[None], axis=-1)
    I, J = np.nonzero(np.triu(D < (r[:, None] + r[None]) - eps, 1))
    return any(_sat(polys[i], polys[j], eps) for i, j in zip(I, J))


def _face_key(S, i):
    return ",".join(f"{x:.4f}" for x in S["V"][S["F"][i]].mean(0) + 0.0)


def unfold_search(S, seed=0, tries=400, aspect=1.25):
    """找不重疊、最緊湊的展開圖：回傳 (根, [(父, 子)], 旋轉角, 得分)，面用重心的字串表示（和面的編號無關）。"""
    adj = _dual_adjacency(S)
    rng = np.random.default_rng(seed)
    big = max(len(f) for f in S["F"])
    roots = [i for i, f in enumerate(S["F"]) if len(f) == big]
    best = None
    for t in range(tries):
        root = int(rng.choice(roots))
        order = _tree(adj, root, rng, t % 2)
        polys = _place(S, root, order)
        if any_overlap(polys):
            continue
        s, th = _fit(polys, aspect)
        if best is None or s < best[3]:
            best = (_face_key(S, root), [(_face_key(S, a), _face_key(S, b)) for a, b, e in order], th, s)
    assert best is not None, "no net found"
    return best


def place_tree(S, root_key, pairs, th=0.0):
    """依存下來的樹把面攤平；回傳每個面（依 S["F"] 的順序）的 2D 多邊形，置中、轉 th。"""
    keys = {_face_key(S, i): i for i in range(len(S["F"]))}
    adj = _dual_adjacency(S)
    root = keys[root_key]
    order = []
    for a, b in pairs:
        i, j = keys[a], keys[b]
        e = [e for g, e in adj[i] if g == j]
        assert len(e) == 1, (a, b)
        order.append((i, j, e[0]))
    polys = _place(S, root, order)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    Q = [p @ R.T for p in polys]
    c = (np.vstack(Q).min(0) + np.vstack(Q).max(0)) / 2
    return [q - c for q in Q], order


NETS_FILE = DATA / "poly_nets.json"


def make_nets(tries=500):
    """搜尋 13 個 Archimedes 多面體的展開圖，存到 data/poly_nets.json（只在檔案不存在時用）。"""
    out = {}
    for k, cfg in enumerate(ARCHIMEDEAN):
        root, pairs, th, s = unfold_search(uniform(cfg), seed=11 + k, tries=tries)
        out[cfg] = {"root": root, "tree": pairs, "theta": th, "score": s}
        print(cfg, round(s, 3), flush=True)
    NETS_FILE.write_text(json.dumps(out, indent=0), encoding="utf-8")
    return out


@lru_cache(maxsize=None)
def nets():
    """{頂點組態: (每個面的 2D 多邊形, 樹的邊數)}。"""
    rec = json.loads(NETS_FILE.read_text(encoding="utf-8")) if NETS_FILE.exists() else make_nets()
    out = {}
    for cfg in ARCHIMEDEAN:
        r = rec[cfg]
        polys, order = place_tree(uniform(cfg), r["root"], [tuple(p) for p in r["tree"]], r["theta"])
        out[cfg] = (polys, len(order))
    return out


# ---------------------------------------------------------------- 帶狀多面體
def _half(P):
    out = []
    for p in P:
        p = unit(p)
        if not any(abs(abs(p @ q) - 1) < 1e-9 for q in out):
            out.append(p)
    return np.array(out)


def _icosa_vertices():
    out = []
    for s1, s2 in itertools.product((1, -1), repeat=2):
        base = np.array([0.0, s1 * 1.0, s2 * PHI])
        for k in range(3):
            out.append(np.roll(base, k))
    return np.array(out)


def generators(name):
    ico = _icosa_vertices()
    if name == "RD":
        return _half(np.array(list(itertools.product((1.0, -1.0), repeat=3))))
    if name == "RT":
        return _half(ico)
    if name == "RI":
        return _half(ico)[:5]
    if name == "tCO":
        return _half(np.vstack([np.eye(3), [[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1], [0, 1, 1], [0, 1, -1]]]))
    if name == "RE":
        dod = list(itertools.product((1.0, -1.0), repeat=3))
        for s1, s2 in itertools.product((1, -1), repeat=2):
            base = np.array([0.0, s1 / PHI, s2 * PHI])
            for k in range(3):
                dod.append(np.roll(base, k))
        return _half(np.array(dod))
    if name == "tID":
        D = np.linalg.norm(ico[:, None] - ico[None], axis=-1)
        mids = [(ico[i] + ico[j]) / 2 for i, j in zip(*np.nonzero(np.triu(np.abs(D - 2) < 1e-9, 1)))]
        return _half(np.array(mids))
    if name.startswith("P"):
        n = int(name[1:])
        a = 2 * np.pi * np.arange(n) / n
        return np.array([unit([math.cos(x), math.sin(x), 0.9]) for x in a])
    raise ValueError(name)


def zonohedron(G):
    """面：對每個法向 ±m（兩個生成元的外積），面中心 Σ sign(g·m) g/2，面是共面生成元的 zonogon。"""
    G = np.array([unit(g) for g in G])
    n = len(G)
    normals = {}
    for i, j in itertools.combinations(range(n), 2):
        m = np.cross(G[i], G[j])
        if np.linalg.norm(m) < 1e-9:
            continue
        m = unit(m)
        k = next(t for t in range(3) if abs(m[t]) > 1e-9)
        m = m if m[k] > 0 else -m
        normals.setdefault(_key(m, 6), m)
    polys, kinds, Ns = [], [], []
    for m in normals.values():
        for sgn in (1.0, -1.0):
            nn = sgn * m
            dots = G @ nn
            K = [k for k in range(n) if abs(dots[k]) < 1e-9]
            c = sum(np.sign(dots[k]) * G[k] for k in range(n) if k not in K) / 2
            e1 = unit(G[K[0]])
            e2 = np.cross(nn, e1)
            gens = []
            for k in K:
                g = G[k]
                ang = math.atan2(g @ e2, g @ e1)
                if ang < -1e-9 or ang > math.pi - 1e-9:
                    g, ang = -g, math.atan2(-g @ e2, -g @ e1)
                gens.append((max(ang, 0.0), g))              # 不用 % π：−1e-17 % π 會變成 π，排到最後
            gens.sort(key=lambda t: t[0])
            p = c - sum(g for a, g in gens) / 2
            pts = [p]
            for a, g in gens:
                pts.append(pts[-1] + g)
            for a, g in gens[:-1]:
                pts.append(pts[-1] - g)
            polys.append(np.array(pts))
            kinds.append(len(K))
            Ns.append(nn)
    Vk, V = {}, []
    F = []
    for P in polys:
        f = []
        for p in P:
            k = _key(p, 6)
            if k not in Vk:
                Vk[k] = len(V)
                V.append(p)
            f.append(Vk[k])
        F.append(f)
    return {"V": np.array(V), "F": F, "N": np.array(Ns), "K": kinds}


def face_shape(S, fi):
    """四邊形：兩邊夾角（銳角，度，取到 0.1）；多邊形：邊數。"""
    f = S["F"][fi]
    if len(f) != 4:
        return len(f)
    V = S["V"]
    a, b = V[f[1]] - V[f[0]], V[f[3]] - V[f[0]]
    ang = math.degrees(math.acos(np.clip(abs(a @ b) / np.linalg.norm(a) / np.linalg.norm(b), 0, 1)))
    return round(ang, 1)


# ---------------------------------------------------------------- Steinitz
def prism(n):
    a = 2 * np.pi * np.arange(n) / n
    return np.array([[math.cos(x), math.sin(x), z] for z in (-0.5, 0.5) for x in a])


def antiprism(n):
    a = 2 * np.pi * np.arange(n) / n
    return np.array([[math.cos(x + (math.pi / n if z > 0 else 0)), math.sin(x + (math.pi / n if z > 0 else 0)), z]
                     for z in (-0.5, 0.5) for x in a])


@lru_cache(maxsize=None)
def lattice_polys():
    """{0,…,4}³ 中隨機取 6–14 個格點的凸包（共面的多，f-向量落在 Steinitz 區域內部）。"""
    rng = np.random.default_rng(LATTICE_SEED)
    out = []
    while len(out) < LATTICE_N:
        k = int(rng.integers(6, 15))
        P = rng.integers(0, 5, size=(k, 3))
        P = np.unique(P, axis=0)
        if len(P) < 4 or np.linalg.matrix_rank(P[1:] - P[0]) < 3:
            continue
        S = solid(P.astype(float))
        out.append((P.tolist(), solid_f(S)))
    return out


@lru_cache(maxsize=None)
def steinitz_points():
    fam = {"Platonic": [], "Archimedean": [], "Catalan": [], "prisms": [], "antiprisms": [], "pyramids": [],
           "bipyramids": [], "zonohedra": [], "lattice": [], "lattice duals": []}
    for cfg in PLATONIC:
        f = solid_f(uniform(cfg))
        fam["Platonic"].append((f[0], f[2]))
    for cfg in ARCHIMEDEAN:
        f = solid_f(uniform(cfg))
        fam["Archimedean"].append((f[0], f[2]))
        fam["Catalan"].append((f[2], f[0]))
    for n in range(3, 61):
        fam["prisms"].append((2 * n, n + 2))
        fam["antiprisms"].append((2 * n, 2 * n + 2))
        fam["pyramids"].append((n + 1, n + 1))
        fam["bipyramids"].append((n + 2, 2 * n))
    for z in ZONO:
        S = zonohedron(generators(z))
        fam["zonohedra"].append((len(S["V"]), len(S["F"])))
    for P, f in lattice_polys():
        fam["lattice"].append((f[0], f[2]))
        fam["lattice duals"].append((f[2], f[0]))
    return fam


# ---------------------------------------------------------------- 截面
@lru_cache(maxsize=None)
def slice_setup(key):
    """(頂點, 邊, 方向 d, h_max)。8、600：頂點先（d 是一個頂點）；24、120：胞先（d 是一個刻面的法向量）。"""
    V = regular(key)
    E = min_edges(V)
    if key == "8":
        d = np.ones(4)                                   # 頂點 (1, 1, 1, 1) 的方向
    elif key == "600":
        d = np.array([1.0, 0, 0, 0])                     # 頂點 1
    else:
        d = hull(V)[0][1]                                # 一個刻面的法向量
    h = V @ d
    return V, E, d, float(h.max())


def slice4(V, E, d, t, tol=1e-9):
    V = np.asarray(V, float)
    h = V @ d
    P = [V[i] for i in range(len(V)) if abs(h[i] - t) < tol]
    for i, j in E:
        a, b = h[i] - t, h[j] - t
        if (a < -tol and b > tol) or (a > tol and b < -tol):
            s = a / (a - b)
            P.append(V[i] + s * (V[j] - V[i]))
    P = dedupe(P)
    dn = unit(d)
    B = np.linalg.svd(np.eye(4) - np.outer(dn, dn))[0][:, :3].T
    return solid(P @ B.T)


@lru_cache(maxsize=None)
def _slices():
    from fractions import Fraction
    out = {}
    for key in SLICES:
        V, E, d, hm = slice_setup(key)
        for s in SLICE_S[key]:
            out[(key, s)] = slice4(V, E, d, float(Fraction(s)) * hm)
    return out


def slices():
    return _slices()


# ---------------------------------------------------------------- 給 Sage 的輸入
def sage_input(path):
    """寫出 Sage 對照要用的輸入：隨機格點多面體的點、兩個極帶狀多面體的生成元（有理近似；一般位置，組合型不變）、截面的高度。"""
    from fractions import Fraction
    rec = {"lattice": [P for P, f in lattice_polys()],
           "polar": {z: [[str(Fraction(float(x)).limit_denominator(10 ** 7)) for x in g] for g in generators(z)]
                     for z in ("P7", "P12")},
           "slices": SLICE_S}
    Path(path).write_text(json.dumps(rec), encoding="utf-8")


# ---------------------------------------------------------------- 核對
def _sage():
    p = DATA / "poly_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def check():
    # 六個正多胞體的 f-向量、Coxeter 數
    want = {"5": (5, 10, 10, 5), "8": (16, 32, 24, 8), "16": (8, 24, 32, 16), "24": (24, 96, 96, 24),
            "120": (600, 1200, 720, 120), "600": (120, 720, 1200, 600)}
    hs = {"5": 5, "8": 8, "16": 8, "24": 12, "120": 30, "600": 30}
    fv = {}
    for k in REGULAR:
        fv[k] = f_vector(regular(k))
        assert fv[k] == want[k], (k, fv[k])
        P2, E, ring, h = petrie(k)
        assert h == hs[k] and len(E) == want[k][1], (k, h, len(E))
        # 投影有 h 重旋轉對稱：每個環上的點數是 h 的倍數
        assert all(np.sum(ring == r) % h == 0 for r in set(ring.tolist())), k
    fduo = f_vector(duoprism(6, 6))
    assert fduo == (36, 72, 48, 12), fduo
    # 各族
    for kind in ("simplex", "cube", "cross"):
        for n in FAMILY_N:
            P2, E, ring, h = family_petrie(kind, n)
            ff = family_f(kind, n)
            assert len(E) == ff[1], (kind, n)
            assert h == (n + 1 if kind == "simplex" else 2 * n)
        for n in (3, 4, 5):
            V = {"simplex": simplex, "cube": cube, "cross": cross}[kind](n)
            assert f_vector(V) == family_f(kind, n), (kind, n)
    # Schlegel：刻面上的頂點不動、其餘落在刻面內部
    for k in list(REGULAR) + ["duo"]:
        V = duoprism(6, 6) if k == "duo" else regular(k)
        Y, depth, F = schlegel(V, 0, SCHLEGEL_DELTA[k])
        assert np.all(depth > -1e-9)
        assert SCHLEGEL_DELTA[k] < schlegel_limit(V), (k, schlegel_limit(V))
    # Hopf
    G, cosets, u, zeta = hopf_decagons()
    idx = {_key(g): i for i, g in enumerate(G)}
    for a in G[::7]:
        for b in G[::11]:
            assert _key(qmul(a, b)) in idx                      # 2I 對乘法封閉
    assert len(cosets) == 12 and all(len(c) == 10 for c in cosets)
    for c in cosets:
        for i in range(10):
            assert abs(G[c[i]] @ G[c[(i + 1) % 10]] - PHI / 2) < 1e-9   # 相鄰是 600 胞體的邊（36°）
    r, b, base = hopf_pole()
    Db = base @ base.T
    np.fill_diagonal(Db, -2)
    assert all(np.sum(np.abs(row - 1 / 5 ** 0.5) < 1e-9) == 5 for row in Db)   # 底點是正二十面體
    # Wythoff：18 個均勻多面體
    U = _uniform()
    assert set(U) == set(PLATONIC) | set(ARCHIMEDEAN), sorted(U)
    for cfg, S in U.items():
        f = solid_f(S)
        assert f[0] - f[1] + f[2] == 2
        L = [np.linalg.norm(S["V"][a] - S["V"][b]) for fc in S["F"] for a, b in zip(fc, fc[1:] + fc[:1])]
        assert max(L) - min(L) < 1e-9, cfg                       # 所有邊等長
        for fc, n in zip(S["F"], S["N"]):                        # 每面是正多邊形
            P = S["V"][fc]
            rr = np.linalg.norm(P - P.mean(0), axis=1)
            assert np.ptp(rr) < 1e-9
    # 展開圖：面數 − 1 條樹邊、沒有重疊、邊長保持
    for cfg, (polys, ne) in nets().items():
        S = uniform(cfg)
        assert ne == len(S["F"]) - 1 and not any_overlap(polys)
        for P, fc in zip(polys, S["F"]):
            l2 = np.linalg.norm(P - np.roll(P, -1, 0), axis=1)
            l3 = np.linalg.norm(S["V"][fc] - S["V"][np.roll(fc, -1)], axis=1)
            assert np.allclose(l2, l3, atol=1e-9)
    # 帶狀多面體：Euler、一般位置時 f₂ = n(n−1)
    zf = {}
    for z in ZONO:
        S = zonohedron(generators(z))
        f = solid_f(S)
        assert f[0] - f[1] + f[2] == 2, z
        zf[z] = f
        S2 = solid(S["V"])
        assert solid_f(S2) == f, z                                 # 和凸包算的一樣
    for z in ("P7", "P12"):
        n = int(z[1:])
        assert zf[z][2] == n * (n - 1)
    # 面格
    for V in (cube(3), cross(3), cell24()):
        L = face_levels(V)
        assert sum(len(x) for x in L.values()) + 2 in (28, 242)
    # 截面
    for (key, s), S in slices().items():
        f = solid_f(S)
        assert f[0] - f[1] + f[2] == 2, (key, s)
    sg = _sage()
    if sg is None:
        print("poly_forms check: Sage json missing (data/poly_forms_sage.json)")
        return
    for k in REGULAR:
        assert tuple(sg["regular"][k]) == fv[k], k
    assert tuple(sg["duoprism66"]) == fduo
    for kind in ("simplex", "cube", "cross"):
        for n in sg["family"][kind]:
            assert tuple(sg["family"][kind][n]) == family_f(kind, int(n)), (kind, n)
    for k, hh in sg["coxeter_h"].items():
        assert hh == {"A4": 5, "B4": 8, "F4": 12, "H4": 30}[k]
    snub = DATA / "poly_snub_sage.json"            # 扭稜十二面體：Sage 只精確解出扭稜點（AA 的凸包太慢），沒有 f-向量
    uni = dict(sg["uniform"])
    partial = []
    if snub.exists():
        for cfg, rec in json.loads(snub.read_text(encoding="utf-8")).items():
            if cfg == "sage":
                continue
            S = uniform(cfg)
            assert rec["orbit"] == len(S["V"]) and rec["nearest"] == 5, cfg
            assert abs(rec["edge_over_R"] - edge_over_radius(S)) < 1e-9, cfg
            partial.append(cfg)
    for cfg, rec in uni.items():
        S = uniform(cfg)
        assert tuple(rec["f"]) == solid_f(S), cfg
        assert {int(a): b for a, b in rec["faces"].items()} == face_counts(S), cfg
        assert abs(rec["edge_over_R"] - edge_over_radius(S)) < 1e-9, cfg
        assert tuple(rec["polar_f"]) == solid_f(S)[::-1], cfg
    for z, f in sg["zono"].items():
        assert tuple(f) == zf[z], (z, f, zf[z])
    for name, rec in sg["lattice"].items():
        Vv = {"cube": cube(3), "octahedron": cross(3), "24-cell": cell24()}[name]
        L = face_levels(Vv)
        assert rec["sizes"] == [1] + [len(L[k]) for k in range(len(L))] + [1], name
        covers = sum(len(F) for F in L[0]) + sum(sum(1 for G in L[k + 1] for F in L[k] if F <= G) for k in range(len(L) - 1)) \
            + len(L[len(L) - 1])
        assert rec["covers"] == covers, (name, covers)
    lp = lattice_polys()
    assert len(sg["lattice_polys"]) == len(lp)
    for (P, f), g in zip(lp, sg["lattice_polys"]):
        assert tuple(g) == f, (P, f, g)
    for k, rec in sg["slices"].items():
        key, s = k.split("|")
        S = slices()[(key, s)]
        assert tuple(rec) == solid_f(S), k
        assert {int(a): b for a, b in sg["slice_faces"][k].items()} == face_counts(S), k
    assert sg["hopf"]["order"] == 120 and sg["hopf"]["id"] == [120, 5] and sg["hopf"]["cosets"] == 12
    miss = sorted((set(PLATONIC) | set(ARCHIMEDEAN)) - set(uni) - set(partial))
    note = (f"; f-vector not Sage-checked (only the exact snub point): {partial}" if partial else "") +         (f"; not Sage-checked: {miss}" if miss else "")
    print("poly_forms check: ok (Sage json %s)%s" % (sg.get("sage", "?"), note))


if __name__ == "__main__":
    import time
    t = time.time()
    check()
    print(f"{time.time() - t:.1f}s")
