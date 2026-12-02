"""
chladni_forms.py —— 對稱的節線（chladniart）的數學：方板、圓板、正六邊形與正三角形的振動模態（膜的 Laplace 特徵函數），
依對稱群 D₄、D₆、D₃ 的不可約表示分類；簡併模態的疊加；振子鏈與振子環的正規模態；節域個數；兩平方和的簡併。

    square_mode(m, n, X, Y)          方板 [−1, 1]²（Neumann）：cos(mπ(x+1)/2) cos(nπ(y+1)/2)，λ = (π/2)²(m² + n²)
    chladni(m, n, sign, X, Y)        Chladni 的組合 φ_mn ± φ_nm
    circle_mode(m, k, X, Y)          圓板（Dirichlet）：J_m(j_{m,k} r) cos(mθ)
    tri_lattice_domain(shape, L)     三角格上的六邊形（shape="hex"，邊長 L 格）或正三角形（"tri"）的內點、座標、鄰接
    lattice_modes(shape, L, k)       圖 Laplacian（6 個鄰居、Dirichlet 邊界）最小的 k 個特徵值與特徵向量
    group_action(shape, pts)         D₆（或 D₃）的每個元素作用在格點上的排列：dict 名稱 → 排列、所屬共軛類
    CHAR_D4、CHAR_D6、CHAR_D3        特徵標表（列 = 不可約表示、欄 = 共軛類），和 Sage 對照
    classify(vecs, action, table)    一組特徵向量（同一個特徵值的特徵空間）的不可約表示（投影算子 P = (d/|G|) Σ χ(g)* g）
    d4_classify(F)                   方板的網格函數在 D₄ 下屬於哪個不可約表示（投影）
    chain_modes(N)、ring_modes(N)    固定端的振子鏈、振子環（Laplacian 的特徵值與模態）
    nodal_domains(F)                 網格函數的節域個數（正負區域的連通分量，scipy.ndimage.label）
    r2(n)                            n = a² + b² 的整數解個數（含正負與順序）
    check()                          所有核對（含讀 data/chladni_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（chladniart 的 12 張）
SQUARE_GALLERY = ((1, 2, 1), (1, 2, -1), (1, 3, 1), (1, 3, -1), (2, 3, 1), (2, 3, -1),
                  (1, 4, 1), (2, 4, -1), (3, 4, 1), (1, 5, -1), (2, 5, 1), (3, 5, -1))
MIX = (3, 5)
CIRCLE_GALLERY = ((0, 2), (1, 1), (2, 1), (3, 1), (1, 2), (4, 1), (2, 2), (0, 3), (5, 1), (3, 2), (6, 1), (4, 2))
HEX_L, HEX_K = 36, 40
TRI_L, TRI_K = 60, 30
CHAIN_N, RING_N = 24, 12
HERO = (7, 3, 1)
R2_MAX = 26


# ================================================================ 方板、圓板
def square_mode(m, n, X, Y):
    return np.cos(m * np.pi * (X + 1) / 2) * np.cos(n * np.pi * (Y + 1) / 2)


def chladni(m, n, sign, X, Y):
    return square_mode(m, n, X, Y) + sign * square_mode(n, m, X, Y)


def circle_mode(m, k, X, Y):
    from scipy.special import jv, jn_zeros
    j = jn_zeros(m, k)[-1]
    R = np.hypot(X, Y)
    T = np.arctan2(Y, X)
    F = jv(m, j * R) * np.cos(m * T)
    return np.where(R <= 1, F, np.nan)


def bessel_zero(m, k):
    from scipy.special import jn_zeros
    return float(jn_zeros(m, k)[-1])


# ================================================================ 三角格上的區域
E1 = np.array([1.0, 0.0])
E2 = np.array([0.5, math.sqrt(3) / 2])
NB = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


@lru_cache(maxsize=None)
def tri_lattice_domain(shape, L):
    """內點（邊界上的點是 Dirichlet 的 0，不算未知數）。回傳 (axial 座標 list, xy 陣列, 鄰接 list)。"""
    pts = []
    if shape == "hex":
        for a in range(-L, L + 1):
            for b in range(-L, L + 1):
                c = -a - b
                if max(abs(a), abs(b), abs(c)) < L:
                    pts.append((a, b))
    else:                                  # 正三角形：重心在原點，頂點在 (2L/3)·…；用 a, b ≥ 1、a + b ≤ L − 1 再平移
        for a in range(1, L):
            for b in range(1, L - a):
                pts.append((a, b))
    idx = {p: k for k, p in enumerate(pts)}
    xy = np.array([a * E1 + b * E2 for a, b in pts])
    if shape == "tri":
        xy = xy - (L / 3) * (E1 + E2)
    nbr = [[idx[(a + da, b + db)] for da, db in NB if (a + da, b + db) in idx] for a, b in pts]
    return tuple(pts), xy, tuple(tuple(n) for n in nbr)


@lru_cache(maxsize=None)
def lattice_modes(shape, L, k):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh
    pts, xy, nbr = tri_lattice_domain(shape, L)
    n = len(pts)
    rows, cols, vals = [], [], []
    for i, nb in enumerate(nbr):
        rows.append(i)
        cols.append(i)
        vals.append(6.0)
        for j in nb:
            rows.append(i)
            cols.append(j)
            vals.append(-1.0)
    M = coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsc()
    w, V = eigsh(M, k=k, sigma=0, which="LM", tol=1e-12)
    o = np.argsort(w)
    return w[o], V[:, o]


def group_action(shape, L):
    """格點的排列：旋轉 60°（axial (a, b) → (−b, a + b)）與鏡射 (a, b) → (b, a)。三角形用 D₃（旋轉 120°）。"""
    pts, xy, nbr = tri_lattice_domain(shape, L)
    idx = {p: k for k, p in enumerate(pts)}
    if shape == "hex":
        def rot(p):
            a, b = p
            return (-b, a + b)

        def ref(p):
            a, b = p
            return (b, a)
        nrot = 6
    else:                                  # 三角形的內點 (a, b, c = L − a − b)：旋轉 = 循環 (a, b, c)，鏡射 = 交換 a、b
        def rot(p):
            a, b = p
            return (b, L - a - b)

        def ref(p):
            a, b = p
            return (b, a)
        nrot = 3
    elems = {}
    for k in range(nrot):
        for s in (0, 1):
            perm = []
            for p in pts:
                q = p
                if s:
                    q = ref(q)
                for _ in range(k):
                    q = rot(q)
                perm.append(idx[q])
            elems[(k, s)] = np.array(perm)
    return elems


def _class_hex(k, s):
    if s == 0:
        return {0: "e", 3: "r3", 1: "r1", 5: "r1", 2: "r2", 4: "r2"}[k]
    return "s" if k % 2 == 0 else "sr"


def _class_tri(k, s):
    return "s" if s else ("e" if k == 0 else "r")


# 特徵標表：欄依 CLASSES 的順序
CLASSES_D6 = ("e", "r1", "r2", "r3", "s", "sr")
SIZES_D6 = (1, 2, 2, 1, 3, 3)
CHAR_D6 = {"A1": (1, 1, 1, 1, 1, 1), "A2": (1, 1, 1, 1, -1, -1), "B1": (1, -1, 1, -1, 1, -1),
           "B2": (1, -1, 1, -1, -1, 1), "E1": (2, 1, -1, -2, 0, 0), "E2": (2, -1, -1, 2, 0, 0)}
CLASSES_D3 = ("e", "r", "s")
SIZES_D3 = (1, 2, 3)
CHAR_D3 = {"A1": (1, 1, 1), "A2": (1, 1, -1), "E": (2, -1, 0)}
CLASSES_D4 = ("e", "r", "r2", "s", "d")
SIZES_D4 = (1, 2, 1, 2, 2)
CHAR_D4 = {"A1": (1, 1, 1, 1, 1), "A2": (1, 1, 1, -1, -1), "B1": (1, -1, 1, 1, -1), "B2": (1, -1, 1, -1, 1),
           "E": (2, 0, -2, 0, 0)}


def classify(V, action, shape):
    """V：(n, d) 的特徵空間基底。回傳 {不可約表示: 投影後的維數}。"""
    classes, table = (CLASSES_D6, CHAR_D6) if shape == "hex" else (CLASSES_D3, CHAR_D3)
    cls = _class_hex if shape == "hex" else _class_tri
    order = len(action)
    out = {}
    for name, chi in table.items():
        d = chi[0]
        P = np.zeros_like(V)
        for (k, s), perm in action.items():
            c = chi[classes.index(cls(k, s))]
            if c:
                P += c * V[perm]                      # (g·f)(x) = f(g⁻¹x)；特徵標是實數、類別在取逆之下不變
        P *= d / order
        rank = np.linalg.matrix_rank(P, tol=1e-6 * max(1.0, np.abs(V).max()))
        if rank:
            out[name] = rank
    return out


def eigenspaces(w, tol=1e-7):
    groups, cur = [], [0]
    for i in range(1, len(w)):
        if abs(w[i] - w[cur[-1]]) < tol * max(1, abs(w[i])):
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    return groups


def lattice_classified(shape, L, k):
    """每個特徵空間：(特徵值, 指標 list, {不可約表示: 維數})；最後一個特徵空間可能不完整，丟掉。"""
    w, V = lattice_modes(shape, L, k)
    act = group_action(shape, L)
    out = []
    for g in eigenspaces(w)[:-1]:
        out.append((float(w[g[0]]), g, classify(V[:, g], act, shape)))
    return out


def symmetric_member(V, action, shape):
    """特徵空間裡對鏡射 (a, b) → (b, a) 對稱的那個向量（看起來比較整齊）；沒有就回傳第一個。"""
    perm = action[(0, 1)]
    for v in V.T:
        u = v + v[perm]
        if np.linalg.norm(u) > 1e-6 * np.linalg.norm(v):
            return u / np.abs(u).max()
    return V[:, 0] / np.abs(V[:, 0]).max()


# ================================================================ 方板的 D₄ 分類（網格函數）
def d4_classify(F):
    """F：方形網格（中心對稱）上的函數。D₄ 的元素：旋轉 90°（np.rot90）、鏡射（左右）。"""
    def g(k, s, A):
        B = np.fliplr(A) if s else A
        return np.rot90(B, k)
    cls = {(0, 0): "e", (1, 0): "r", (3, 0): "r", (2, 0): "r2", (0, 1): "s", (2, 1): "s", (1, 1): "d", (3, 1): "d"}
    best, val = None, -1
    for name, chi in CHAR_D4.items():
        P = np.zeros_like(F)
        for (k, s), c in cls.items():
            P += chi[CLASSES_D4.index(c)] * g(k, s, F)
        P *= chi[0] / 8
        v = np.linalg.norm(P) / np.linalg.norm(F)
        if v > val:
            best, val = name, v
    return best, val


# ================================================================ 振子鏈、振子環
def chain_modes(N):
    k = np.arange(1, N + 1)
    lam = 2 - 2 * np.cos(k * np.pi / (N + 1))
    j = np.arange(1, N + 1)
    V = np.sin(np.outer(j, k) * np.pi / (N + 1))
    return lam, V


def ring_modes(N):
    k = np.arange(N)
    return 2 - 2 * np.cos(2 * np.pi * k / N)


# ================================================================ 節域、兩平方和
def nodal_domains(F):
    from scipy.ndimage import label
    G = np.nan_to_num(F, nan=0.0)
    n1 = label(G > 0)[1]
    n2 = label(G < 0)[1]
    return n1 + n2


def r2(n):
    c = 0
    m = int(math.isqrt(n))
    for a in range(-m, m + 1):
        b2 = n - a * a
        b = math.isqrt(b2)
        if b * b == b2:
            c += 1 if b == 0 else 2
    return c


# ================================================================ 核對
def _sage():
    p = DATA / "chladni_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def _table_matches(mine, classes, sizes, sage):
    """Sage 的表：rows、class sizes、element orders。允許列與欄的重排：比對「（大小、階）排序後的欄」下的列集合。"""
    rows = sage["rows"]
    if sorted(sizes) != sorted(sage["sizes"]):
        return False
    import itertools
    mine_rows = list(mine.values())
    for perm in itertools.permutations(range(len(classes))):
        if any(sizes[perm[i]] != sage["sizes"][i] for i in range(len(classes))):
            continue
        cand = sorted(tuple(r[perm[i]] for i in range(len(classes))) for r in mine_rows)
        if cand == sorted(tuple(r) for r in rows):
            return True
    return False


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/chladni_forms_sage.json missing"
    g = 0
    for nm, (mine, classes, sizes) in {"D4": (CHAR_D4, CLASSES_D4, SIZES_D4), "D6": (CHAR_D6, CLASSES_D6, SIZES_D6),
                                         "D3": (CHAR_D3, CLASSES_D3, SIZES_D3)}.items():
        assert _table_matches(mine, classes, sizes, S["char"][nm]), nm
        # 正交關係（第二種核對）
        G = sum(sizes)
        R = np.array(list(mine.values()), float)
        assert np.allclose((R * np.array(sizes)) @ R.T / G, np.eye(len(R)))
    g += 1
    for (m, k), z in S["bessel"]:
        assert abs(bessel_zero(m, k) - z) < 1e-10, (m, k)
    lam, V = chain_modes(CHAIN_N)
    assert np.allclose(np.sort(lam), S["chain"], atol=1e-10)
    assert np.allclose(np.sort(ring_modes(RING_N)), S["ring"], atol=1e-10)
    for n, c in S["r2"]:
        assert r2(n) == c, n
    g += 1
    # 六邊形與三角形的模態：每個特徵空間的維數 = 不可約表示的維數；投影的維數加起來 = 特徵空間的維數
    for shape, L, k in (("hex", 20, 30), ("tri", 30, 20)):
        for lam_, ids, rep in lattice_classified(shape, L, k):
            assert sum(rep.values()) == len(ids), (shape, lam_, rep)
            for nm, r in rep.items():                             # 偶然的簡併會讓一個特徵空間含不只一個表示
                assert r % (CHAR_D6 if shape == "hex" else CHAR_D3)[nm][0] == 0, (shape, lam_, rep)
    # 和 Sage 對照：小的六邊形的特徵值（Sage 的 RDF 矩陣）
    w, _ = lattice_modes("hex", S["hex_small"]["L"], len(S["hex_small"]["eig"]) + 2)
    assert np.allclose(w[:len(S["hex_small"]["eig"])], S["hex_small"]["eig"], atol=1e-9)
    g += 1
    # 方板：Chladni 組合的 D₄ 分類；φ_mn 的節域個數 = (m + 1)(n + 1)
    x = (np.arange(400) + 0.5) / 200 - 1
    X, Y = np.meshgrid(x, x)
    for m, n in ((1, 2), (2, 3), (3, 5), (0, 4)):
        assert nodal_domains(square_mode(m, n, X, Y)) == (m + 1) * (n + 1)
    for m, n, s in SQUARE_GALLERY:
        name, v = d4_classify(chladni(m, n, s, X, Y))
        assert v > 0.999, (m, n, s, name, v)
    g += 1
    print(f"chladni_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
