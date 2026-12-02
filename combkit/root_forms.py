"""
root_forms.py —— 根系與 Weyl 群（rootart）的數學：A–G 型與 H₃、H₄ 的根系（由單根做反射閉包）、Cartan 矩陣與逆矩陣、
Coxeter 元與 Coxeter 平面的投影（E₈ 的 240 個根）、指數與 |W|、根的高度、仿射 Weyl 群的 alcove 與長度、
Bruhat 序、球面上的 Coxeter 排列、Freudenthal 的權重數、A₂ 的晶體圖（半標準 Young 表）。

    simple_roots(t)               t = ("A", 3)、("E", 8)、("H", 4)…：單根（列）；A_n 在 ℝ^{n+1}，G₂ 在 ℝ³（和 Sage 同座標）
    roots(t)                      全部根（反射閉包）；positive(t) 正根；heights(t) 正根的高度
    cartan(t)、cartan_inverse(t)  a_ij = 2(α_i, α_j)/(α_i, α_i)（Sage 的慣例）；逆矩陣是 Fraction
    coxeter_plane(t)              Coxeter 元 c = s₁⋯s_n、Coxeter 數 h、平面的正交基 (u, v)
    exponents(t)                  c 的特徵值角度給的指數；height_exponents(t) 由高度分割的共軛（Kostant）
    weyl_order(t)                 ∏(m_i + 1)
    weyl_group(t)                 有限 Weyl 群的全部元素（矩陣，BFS），與長度
    bruhat_covers(t)              Bruhat 序的覆蓋關係
    sphere_length(t, X)           球面上的點 x 所在腔室的長度 #{α > 0 : (α, x) < 0}
    alcove_length(t, X)           平面上的點所在 alcove 的長度；alcove_counts(t, K) 長度 ≤ K 的元素個數（BFS）
    bott_counts(t, K)             Bott 公式 ∏ (1 − q^{m+1})/((1 − q)(1 − q^m)) 的係數
    fundamental_weights(t)、freudenthal(t, lam)   權重與重數（dict：權的座標 → 重數）
    tableaux(shape, n)、crystal_edges(shape, n)    A_{n−1} 的半標準 Young 表與 f_i 的邊
    check()                       所有核對（含讀 data/root_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
PHI = (1 + 5 ** 0.5) / 2

# ---------------------------------------------------------------- 參數（rootart 的 12 張）
HERO = ("E", 8)
GALLERY = (("F", 4), ("E", 6), ("E", 7), ("H", 4), ("B", 6), ("A", 6))
RANK2 = (("A", 2), ("B", 2), ("G", 2))
SPHERE = (("B", 3), ("H", 3))
BRUHAT = (("A", 3), ("B", 3))
A2_WEIGHTS = ((1, 0), (1, 1), (2, 1), (3, 0), (2, 2), (4, 1))
G2_WEIGHTS = ((1, 0), (0, 1), (2, 0), (1, 1), (3, 0), (0, 2))
CRYSTALS = ((2, 1), (4, 2))
YOUNG = (("A", 8), ("B", 8), ("C", 8), ("D", 8), ("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2))
INVERSE = (("E", 8), ("E", 7), ("E", 6), ("F", 4), ("G", 2))
ALCOVE_K = 12


def _e(n, i):
    v = np.zeros(n)
    v[i] = 1.0
    return v


def _h4_roots():
    out = []
    for i in range(4):
        for s in (1, -1):
            out.append(s * _e(4, i))
    for s in itertools.product((0.5, -0.5), repeat=4):
        out.append(np.array(s))
    even = [p for p in itertools.permutations(range(4)) if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 == 0]
    for sg in itertools.product((1, -1), repeat=3):
        base = np.array([0.0, sg[0] * 0.5, sg[1] * PHI / 2, sg[2] / (2 * PHI)])
        for p in even:
            out.append(base[list(p)])
    return np.array(out)


def _h3_roots():
    out = []
    for i in range(3):
        for s in (1, -1):
            out.append(s * _e(3, i))
    for sg in itertools.product((1, -1), repeat=3):
        base = np.array([sg[0] * PHI / 2, sg[1] * 0.5, sg[2] / (2 * PHI)])
        for k in range(3):
            out.append(np.roll(base, k))
    return np.array(out)


def _dedupe(R):
    keys, out = set(), []
    for r in R:
        k = tuple(np.round(r * 1e6).astype(np.int64))
        if k not in keys:
            keys.add(k)
            out.append(r)
    return np.array(out)


@lru_cache(maxsize=None)
def simple_roots(t):
    T, n = t
    if T == "A":
        return np.array([_e(n + 1, i) - _e(n + 1, i + 1) for i in range(n)])
    if T in "BCD":
        S = [_e(n, i) - _e(n, i + 1) for i in range(n - 1)]
        S.append({"B": _e(n, n - 1), "C": 2 * _e(n, n - 1), "D": _e(n, n - 2) + _e(n, n - 1)}[T])
        return np.array(S)
    if T == "G":
        return np.array([[0.0, 1, -1], [1.0, -2, 1]])
    if T == "F":
        return np.array([_e(4, 1) - _e(4, 2), _e(4, 2) - _e(4, 3), _e(4, 3), 0.5 * np.array([1.0, -1, -1, -1])])
    if T == "E":
        S = [0.5 * np.array([1.0, -1, -1, -1, -1, -1, -1, 1]), _e(8, 0) + _e(8, 1), _e(8, 1) - _e(8, 0)]
        S += [_e(8, i) - _e(8, i - 1) for i in range(2, 7)]
        return np.array(S[:n])
    if T == "H":
        R = _h3_roots() if n == 3 else _h4_roots()
        v = np.arange(1, n + 1) * np.array([1.0, PHI, PHI ** 2, PHI ** 3][:n]) + 0.1234
        pos = R[R @ v > 0]
        from scipy.optimize import nnls
        simple = []
        for i, a in enumerate(pos):
            others = np.delete(pos, i, axis=0).T
            _, res = nnls(others, a)
            if res > 1e-9:
                simple.append(a)
        assert len(simple) == n, (t, len(simple))
        return np.array(simple)
    raise ValueError(t)


def reflect(x, a):
    return x - 2 * (x @ a) / (a @ a) * a[..., :] if np.ndim(x) == 1 else x - np.outer(2 * (x @ a) / (a @ a), a)


@lru_cache(maxsize=None)
def roots(t):
    if t[0] == "H":
        return _h3_roots() if t[1] == 3 else _h4_roots()
    S = simple_roots(t)
    found = {tuple(np.round(a * 2).astype(int)): a for a in S}
    frontier = list(S)
    while frontier:
        new = []
        for x in frontier:
            for a in S:
                y = reflect(x, a)
                k = tuple(np.round(y * 2).astype(int))
                if k not in found:
                    found[k] = y
                    new.append(y)
        frontier = new
    return np.array(list(found.values()))


def coefficients(t, R=None):
    S = simple_roots(t)
    R = roots(t) if R is None else R
    C, *_ = np.linalg.lstsq(S.T, R.T, rcond=None)
    return C.T


@lru_cache(maxsize=None)
def positive(t):
    R = roots(t)
    if t[0] == "H":
        S = simple_roots(t)
        C = coefficients(t, R)
        return R[(C > -1e-9).all(1)]
    C = coefficients(t, R)
    return R[(np.round(C) >= 0).all(1)]


def heights(t):
    return np.round(coefficients(t, positive(t)).sum(1)).astype(int)


def cartan(t):
    S = simple_roots(t)
    G = S @ S.T
    return np.round(2 * G / np.diag(G)[:, None]).astype(int)


def cartan_inverse(t):
    A = [[Fraction(int(v)) for v in row] for row in cartan(t)]
    n = len(A)
    M = [row + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [v / piv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def reflection_matrix(a):
    a = np.asarray(a, float)
    return np.eye(len(a)) - 2 * np.outer(a, a) / (a @ a)


@lru_cache(maxsize=None)
def coxeter_plane(t):
    S = simple_roots(t)
    c = np.eye(S.shape[1])
    for a in S:
        c = c @ reflection_matrix(a)
    h, P = 1, c.copy()
    while not np.allclose(P, np.eye(len(c)), atol=1e-8):
        P = P @ c
        h += 1
        assert h < 100
    w, V = np.linalg.eig(c)
    k = int(np.argmin(np.abs(w - np.exp(2j * np.pi / h))))
    v = V[:, k]
    u, s = v.real, v.imag
    u = u / np.linalg.norm(u)
    s = s - (s @ u) * u
    s = s / np.linalg.norm(s)
    return c, h, u, s


def exponents(t):
    c, h, u, s = coxeter_plane(t)
    w = np.linalg.eigvals(c)
    S = simple_roots(t)
    ang = np.mod(np.angle(w) / (2 * np.pi) * h, h)
    m = sorted(int(round(a)) for a in ang)
    m = [x for x in m if x != 0]                      # ℝ^{n+1} 裡多出的固定方向（A 型、G₂）特徵值是 1
    return sorted(m)[:len(S)] if len(m) >= len(S) else m


def height_exponents(t):
    H = heights(t)
    cnt = np.bincount(H)[1:]
    return sorted(int((cnt >= j).sum()) for j in range(1, cnt[0] + 1))


def weyl_order(t):
    return math.prod(m + 1 for m in exponents(t))


@lru_cache(maxsize=None)
def weyl_group(t):
    """全部元素（矩陣）與長度（BFS 距離）。"""
    S = simple_roots(t)
    gens = [reflection_matrix(a) for a in S]
    I = np.eye(S.shape[1])
    key = lambda M: tuple(np.round(M * 1e6).astype(np.int64).ravel())
    els, lens, seen = [I], [0], {key(I): 0}
    k = 0
    while k < len(els):
        for g in gens:
            M = els[k] @ g
            kk = key(M)
            if kk not in seen:
                seen[kk] = len(els)
                els.append(M)
                lens.append(lens[k] + 1)
        k += 1
    return els, lens, seen


@lru_cache(maxsize=None)
def bruhat_covers(t):
    els, lens, seen = weyl_group(t)
    key = lambda M: tuple(np.round(M * 1e6).astype(np.int64).ravel())
    T = [reflection_matrix(a) for a in positive(t)]
    covers = []
    for i, M in enumerate(els):
        for R in T:
            j = seen[key(M @ R)]
            if lens[j] == lens[i] + 1:
                covers.append((i, j))
    return covers


def sphere_length(t, X):
    P = positive(t)
    return ((X @ P.T) < 0).sum(-1)


def alcove_length(t, X):
    P = positive(t)
    B = X @ P.T
    return np.where(B > 0, np.floor(B), np.floor(-B) + 1).sum(-1).astype(int)


def chamber_index(t, X):
    """點 x 所在的有限 Weyl 腔室：以正根的符號向量編號（0…|W|−1，依長度排序）。"""
    P = positive(t)
    sg = (X @ P.T) < 0
    return sg


def alcove_counts(t, K=ALCOVE_K):
    S = simple_roots(t)
    P = positive(t)
    theta = P[np.argmax(coefficients(t, P).sum(1))]
    thv = 2 * theta / (theta @ theta)
    gens = [(reflection_matrix(a), np.zeros(S.shape[1])) for a in S]
    gens.append((reflection_matrix(theta), thv))           # s₀(x) = x − ((x, θ) − 1)θ^∨
    x0 = fundamental_weights(t).sum(0)
    x0 = x0 / (x0 @ theta) * 0.37                           # 基本 alcove 內部的一點（(x, θ) = 0.37）
    key = lambda y: tuple(np.round(y * 1e6).astype(np.int64))
    frontier = [(np.eye(S.shape[1]), np.zeros(S.shape[1]))]
    seen = {key(x0)}
    counts = [1]
    for _ in range(K):
        new = []
        for M, b in frontier:
            for G, c in gens:
                M2, b2 = M @ G, M @ c + b                   # (w s)(x) = w(s x)
                y = M2 @ x0 + b2
                k = key(y)
                if k not in seen:
                    seen.add(k)
                    new.append((M2, b2))
        counts.append(len(new))
        frontier = new
    return counts


def bott_counts(t, K=ALCOVE_K):
    m = exponents(t)
    num = np.zeros(K + 1, dtype=object)
    num[0] = 1
    poly = num.copy()
    for e in m:
        # × (1 − q^{e+1})/(1 − q) = 1 + q + … + q^e，再 × 1/(1 − q^e)
        a = np.zeros(K + 1, dtype=object)
        for d in range(e + 1):
            a[d:] += poly[:K + 1 - d] if d <= K else 0
        poly = a
        b = poly.copy()
        for d in range(e, K + 1):
            b[d] += b[d - e]
        poly = b
    return [int(v) for v in poly]


# ================================================================ 權與晶體
@lru_cache(maxsize=None)
def fundamental_weights(t):
    S = simple_roots(t)
    Cv = 2 * S / (S * S).sum(1)[:, None]
    X = np.linalg.inv(S @ Cv.T)
    return X @ S


def _wkey(v):
    return tuple(np.round(np.asarray(v) * 6).astype(np.int64))


def freudenthal(t, lam):
    """V(λ) 的權與重數；λ 是基本權座標。回傳 dict：_wkey(權) → (權向量, 重數)。"""
    S = simple_roots(t)
    W = fundamental_weights(t)
    P = positive(t)
    L = np.asarray(lam, float) @ W
    rho = W.sum(0)
    c0 = (L + rho) @ (L + rho)
    mult = {_wkey(L): (L, 1)}
    level = [L]
    while level:
        cand = {}
        for mu in level:
            for a in S:
                nu = mu - a
                cand[_wkey(nu)] = nu
        nxt = []
        for k, nu in cand.items():
            if k in mult:
                continue
            s = 0.0
            for a in P:
                j = 1
                while True:
                    kk = _wkey(nu + j * a)
                    if kk not in mult:
                        if j > 50:
                            break
                        # 權的 α-弦是連續的，缺一個就停
                        break
                    s += mult[kk][1] * ((nu + j * a) @ a)
                    j += 1
            den = c0 - (nu + rho) @ (nu + rho)
            m = 2 * s / den if abs(den) > 1e-9 else 0
            mi = int(round(m))
            if mi > 0:
                assert abs(m - mi) < 1e-6, m
                mult[k] = (nu, mi)
                nxt.append(nu)
        level = nxt
    return mult


def weyl_dimension(t, lam):
    W = fundamental_weights(t)
    P = positive(t)
    L = np.asarray(lam, float) @ W
    rho = W.sum(0)
    return round(float(np.prod([((L + rho) @ a) / (rho @ a) for a in P])))


def plane2(t):
    """A₂、G₂ 的 ℝ³（和為 0）平面的正交基。"""
    return np.array([[1, -1, 0], [1, 1, -2]]) / np.array([[2 ** 0.5], [6 ** 0.5]])


def tableaux(shape, n):
    """形狀 shape、元素 1…n 的半標準 Young 表（列遞增、行嚴格遞增），每個是 tuple of rows。"""
    cells = [(r, c) for r, L in enumerate(shape) for c in range(L)]
    out = []

    def rec(k, T):
        if k == len(cells):
            out.append(tuple(tuple(row) for row in T))
            return
        r, c = cells[k]
        lo = 1
        if c > 0:
            lo = max(lo, T[r][c - 1])
        if r > 0:
            lo = max(lo, T[r - 1][c] + 1)
        for v in range(lo, n + 1):
            T[r].append(v)
            rec(k + 1, T)
            T[r].pop()
    rec(0, [[] for _ in shape])
    return out


def f_op(T, i):
    """Kashiwara 的 f_i：讀字（由下到上逐列、左到右），括號規則（i+1 是「(」、i 是「)」），把最右邊沒配對的 i 改成 i+1。"""
    cells = [(r, c) for r in range(len(T) - 1, -1, -1) for c in range(len(T[r]))]
    word = [T[r][c] for r, c in cells]
    stack, unmatched_i = [], []
    for k, x in enumerate(word):
        if x == i + 1:
            stack.append(k)
        elif x == i:
            if stack:
                stack.pop()
            else:
                unmatched_i.append(k)
    if not unmatched_i:
        return None
    k = unmatched_i[-1]
    r, c = cells[k]
    rows = [list(row) for row in T]
    rows[r][c] = i + 1
    return tuple(tuple(row) for row in rows)


def crystal_edges(shape, n):
    B = tableaux(shape, n)
    idx = {T: k for k, T in enumerate(B)}
    E = []
    for T in B:
        for i in range(1, n):
            U = f_op(T, i)
            if U is not None:
                E.append((idx[T], idx[U], i))
    return B, E


def tableau_weight(T, n):
    w = np.zeros(n)
    for row in T:
        for v in row:
            w[v - 1] += 1
    return w


# ================================================================ 核對
def _sage():
    p = DATA / "root_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def tname(t):
    return f"{t[0]}{t[1]}"


ALL_TYPES = (("A", 2), ("A", 3), ("A", 6), ("A", 8), ("B", 2), ("B", 3), ("B", 6), ("B", 8), ("C", 8), ("D", 8),
             ("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2))


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/root_forms_sage.json missing"
    g = 0
    for t in ALL_TYPES:
        v = S["types"][tname(t)]
        assert len(roots(t)) == v["nroots"], t
        assert cartan(t).tolist() == v["cartan"], (t, cartan(t).tolist(), v["cartan"])
        assert exponents(t) == v["exponents"] == height_exponents(t), (t, exponents(t), v["exponents"])
        assert weyl_order(t) == v["order"], t
        assert np.bincount(heights(t))[1:].tolist() == v["heights"], t
        assert coxeter_plane(t)[1] == v["h"], t
    for t in INVERSE:
        inv = [[str(x) for x in row] for row in cartan_inverse(t)]
        assert inv == S["inverse"][tname(t)], t
    for t in (("H", 3), ("H", 4)):
        v = S["types"][tname(t)]
        assert len(roots(t)) == v["nroots"] and coxeter_plane(t)[1] == v["h"], t
        assert math.prod(m + 1 for m in exponents(t)) == v["order"], (t, exponents(t))
    g += 1
    for t in BRUHAT:
        els, lens, _ = weyl_group(t)
        v = S["bruhat"][tname(t)]
        assert len(bruhat_covers(t)) == v["covers"], (t, len(bruhat_covers(t)), v["covers"])
        assert np.bincount(lens).tolist() == v["ranks"], t
    for t in RANK2:
        v = S["affine"][tname(t)]
        assert alcove_counts(t) == v == bott_counts(t), (t, alcove_counts(t), v, bott_counts(t))
    g += 1
    for t, lams in ((("A", 2), A2_WEIGHTS), (("G", 2), G2_WEIGHTS)):
        B = plane2(t)
        for lam in lams:
            mine = freudenthal(t, lam)
            sage = S["weights"][f"{tname(t)}:{lam[0]},{lam[1]}"]
            a = sorted((round(float(B[0] @ w), 6), round(float(B[1] @ w), 6), m) for w, m in mine.values())
            b = sorted((round(x, 6), round(y, 6), m) for x, y, m in sage)
            assert a == b, (t, lam)
            assert sum(m for _, m in mine.values()) == weyl_dimension(t, lam)
    g += 1
    for shape in CRYSTALS:
        B, E = crystal_edges(shape, 3)
        v = S["crystals"][f"{shape[0]},{shape[1]}"]
        assert len(B) == v["n"] and sorted((i, len([e for e in E if e[2] == i])) for i in (1, 2)) == sorted(map(tuple, v["edges_by_color"]))
        mine = {(tuple(map(tuple, B[a])), tuple(map(tuple, B[b])), i) for a, b, i in E}
        assert mine == {(tuple(map(tuple, x)), tuple(map(tuple, y)), i) for x, y, i in v["edges"]}, shape
    g += 1
    # 第二種算法：E₈ 的 240 個根、每個根 56 個內積 1 的鄰居、Coxeter 平面上 8 圈各 30 個
    R = roots(("E", 8))
    G = R @ R.T
    assert len(R) == 240 and ((np.abs(G - 1) < 1e-9).sum(1) == 56).all()
    c, h, u, v = coxeter_plane(("E", 8))
    rad = np.round(np.hypot(R @ u, R @ v), 6)
    assert sorted(np.unique(rad, return_counts=True)[1].tolist()) == [30] * 8
    for t in RANK2 + SPHERE:
        P = positive(t)
        assert len(P) == len(roots(t)) // 2
    g += 1
    print(f"root_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
