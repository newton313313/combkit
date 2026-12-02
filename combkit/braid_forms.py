"""
braid_forms.py —— 辮與結（braidart）的數學：辮子字詞、閉合、Burau 表示、Alexander 與 Jones 多項式、
Fox 著色、Seifert 圓，以及空間曲線（環面結、Lissajous 結、Borromean 環）投影後的 PD 碼。

辮子字詞是整數的 list：i 表示 σ_i，−i 表示 σ_i⁻¹（股的位置 1…n）。慣例和 SageMath 的 BraidGroup 相同：
  - perm(w)[p − 1] = 從位置 p 出發、由左往右走完整個字詞後的位置（= Sage 的 Braid.permutation()）。
  - burau(w, reduced) 和 Sage 的 burau_matrix(reduced) 逐項相同（ρ(σ_i) 是右乘，見 _gen）。
  - σ_i 是正交叉：畫成時間往右、位置往上時，從 i+1 往下走的那股在上面。閉合的 writhe = 指數和。
多項式（Laurent，整數係數）存成 dict {次方: 係數}；Jones 的次方用 2 × (t 的次方)（連結會有半整數次方），
函數名稱帶 _2 的就是這種「兩倍次方」。

    knot_table(max_c)               KnotInfo 的質結表（3–12 交叉，2977 個）：dict(name, c, alt, braid)
    perm(w, n)、components(w, n)    排列、閉合後的分量數
    burau(w, n, reduced)            Burau 矩陣（精確整數）：(lo, A)，A[d − lo, i, j] 是 t^d 的係數
    alexander(w, n)                 Alexander 多項式：det(I − ρ̃(β))·(1 − t)/(1 − tⁿ)，在單位根上數值求值再 FFT 還原
    jones_2(w, n)                   Jones 多項式：Kauffman 括號在 Temperley–Lieb 代數裡逐個交叉展開（Catalan(n) 維）
    braid_pd(w, n)                  閉合辮子的 (PD 碼, 各分量的邊)（KnotTheory 慣例：[進入的下股, 逆時針的另外三條邊]）
    pd_jones_2(pd, comps)、pd_alexander(pd, comps)、pd_signs(pd, comps)
                                    PD 碼的 Jones（括號的邊界收縮法）、Alexander（Wirtinger 的 Fox 矩陣）、writhe
    fox(pd, p)                      p 著色：(著色空間的維數, 一個用到最多顏色的非常數著色 {弧: 顏色})
    arcs(pd)                        每條邊屬於哪一條弧（上股連續的那一段）
    torus_alexander(p, q)、torus_jones_2(p, q)   環面結的公式（第二種算法）
    braid_layout(w, n)              辮子畫圖用的片段：每段 (點列 (m, 3)：時間、位置、上下), 邊, 分量；可壓縮成欄
    open_strands(w, n)              不閉合的辮子，每一股的折線（織紋用）
    braid_curves(w, n)、annulus(P, T, r_out, dr)
                                    每個分量的閉曲線；版面座標 → 環形（位置 1 在最外圈，保持定向，不是鏡像）
    curve_pd(curves, R)             空間閉曲線（list of (m, 3)）投影到 R 的前兩列 → PD 碼、交叉點、上下、正負號
    lissajous(nx, ny, nz, px, py, pz, m)、torus_curve(p, q, m)、borromean(m)
    identify(J2, A)                 在結表裡找 Jones（含鏡像）與 Alexander 都相同的結
    check()                         所有核對（含讀 data/braid_forms_sage.json，SageMath 10.9 算的）

數字都和 SageMath 對照過（見 projects/art/braidart/codes/README.md）。
"""
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（braidart 的 12 張）
WEAVE = (("hair", [1, -2]), ("twist3", [1, 2]), ("plain4", [1, -2, 3]), ("rib5", [1, 2, 3, 4]),
         ("plain5", [1, -2, 3, -4]), ("chain6", [1, 3, 5, -2, -4]))
GCD_P = tuple(range(2, 7))
GCD_Q = tuple(range(1, 9))
TORUS3D = ((2, 3), (3, 4), (2, 5), (3, 5), (2, 7), (4, 5))
TABLE_MAX = 8
ROOTS_MAX = 12
TAPESTRY_MAX = 10
BURAU_WORD, BURAU_K = [1, -2], 24
FOX = (("3_1", 3), ("4_1", 5), ("5_2", 7), ("6_2", 11), ("6_3", 13), ("7_5", 17), ("7_6", 19), ("8_6", 23),
       ("8_17", 37), ("8_18", 3), ("9_40", 5), ("9_41", 7))
LISSAJOUS = (("5_2", (3, 2, 7, 0.7, 0.2)), ("6_1", (3, 2, 5, 1.5, 0.2)), ("7_4", (3, 2, 7, 0.1, 0.7)),
             ("8_21", (3, 4, 5, 0.2, 0.8)), ("10_58", (3, 4, 7, 0.1, 0.7)), ("3_1#3_1*", (3, 5, 7, 0.7, 1.0)))
SEIFERT = (("T(2,5)", [1] * 5), ("4_1", [1, -2, 1, -2]), ("T(3,4)", [1, 2] * 4),
           ("6_3", [1, 1, -2, 1, -2, -2]), ("8_12", [1, -2, 1, 3, -2, -4, 3, -4]), ("T(4,5)", [1, 2, 3] * 5))


# ================================================================ Laurent 多項式（dict）
def lp_clean(p):
    return {e: c for e, c in p.items() if c}


def lp_add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return lp_clean(out)


def lp_mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            out[e1 + e2] = out.get(e1 + e2, 0) + c1 * c2
    return lp_clean(out)


def lp_eval(p, x):
    return sum(c * x ** e for e, c in p.items())


def lp_list(p):
    return sorted([[int(e), int(c)] for e, c in p.items() if c])


def lp_from(lst):
    return {int(e): int(c) for e, c in lst}


def lp_mirror(p):
    return {-e: c for e, c in p.items()}


def lp_div_exact(p, q):
    """p / q（整數係數、整除），否則 ValueError。"""
    p = lp_clean(dict(p))
    qe, ql = max(q), min(q)
    qc = q[qe]
    out = {}
    while p:
        e = max(p)
        if e - qe < min(p) - ql:
            raise ValueError("not divisible")
        c, r = divmod(p[e], qc)
        if r:
            raise ValueError("not divisible")
        out[e - qe] = c
        p = lp_add(p, {k + e - qe: -c * v for k, v in q.items()})
    return out


def alex_normalize(p):
    """Alexander 多項式的標準形：對稱（Δ(t) = Δ(1/t)）、Δ(1) > 0；p 只確定到 ±tᵏ。"""
    p = lp_clean(p)
    lo, hi = min(p), max(p)
    s = lo + hi
    assert s % 2 == 0, p
    q = {e - s // 2: c for e, c in p.items()}
    if lp_eval(q, 1) < 0:
        q = {e: -c for e, c in q.items()}
    return q


# ================================================================ 結表
@lru_cache(maxsize=None)
def _table():
    with open(DATA / "knot_table.json", encoding="utf-8") as f:
        return tuple(json.load(f)["knots"])


def knot_table(max_c=ROOTS_MAX, min_c=3):
    return [d for d in _table() if min_c <= d["c"] <= max_c]


def knot(name):
    for d in _table():
        if d["name"] == name:
            return d
    raise KeyError(name)


def strands(w):
    return max(abs(x) for x in w) + 1


# ================================================================ 排列、分量
def perm(w, n=None):
    n = n or strands(w)
    out = []
    for p in range(1, n + 1):
        q = p
        for x in w:
            i = abs(x)
            if q == i:
                q = i + 1
            elif q == i + 1:
                q = i
        out.append(q)
    return out


def cycles(w, n=None):
    P = perm(w, n)
    seen, cyc = set(), []
    for s in range(1, len(P) + 1):
        if s in seen:
            continue
        c = []
        while s not in seen:
            seen.add(s)
            c.append(s)
            s = P[s - 1]
        cyc.append(c)
    return cyc


def components(w, n=None):
    return len(cycles(w, n))


# ================================================================ Burau（精確）
def _gen(i, s, n, reduced):
    """ρ(σ_i^s) 的 (lo, A)：lo = −1，A[0]、A[1]、A[2] 是 t⁻¹、1、t 的係數矩陣（Sage 的慣例）。"""
    m = n - 1 if reduced else n
    A = np.zeros((3, m, m), np.int64)
    A[1] = np.eye(m, dtype=np.int64)
    if reduced and i == 1:
        A[1][:, 0] = 0
        if s > 0:
            A[2][:, 0] = -1                       # 第一欄全是 −t
        else:
            A[0][0, 0] = -1                       # [0, 0] = −t⁻¹，其餘列的第一欄 = −1
            A[1][1:, 0] = -1
        return -1, A
    a = i - 2 if reduced else i - 1
    b = a + 1
    A[1][a, a] = A[1][b, b] = 0
    if s > 0:                                      # [[1 − t, t], [1, 0]]
        A[1][a, a], A[2][a, a], A[2][a, b], A[1][b, a] = 1, -1, 1, 1
    else:                                          # [[0, 1], [t⁻¹, 1 − t⁻¹]]
        A[1][a, b], A[0][b, a], A[1][b, b], A[0][b, b] = 1, 1, 1, -1
    return -1, A


def pm_mul(P, Q):
    (lp_, A), (lq, B) = P, Q
    out = np.zeros((A.shape[0] + B.shape[0] - 1,) + (A.shape[1], B.shape[2]), np.int64)
    for d in range(B.shape[0]):
        if B[d].any():
            out[d:d + A.shape[0]] += np.einsum("dij,jk->dik", A, B[d])
    return pm_trim((lp_ + lq, out))


def pm_trim(P):
    lo, A = P
    nz = np.nonzero(A.reshape(A.shape[0], -1).any(1))[0]
    if len(nz) == 0:
        return 0, A[:1] * 0
    return lo + int(nz[0]), A[nz[0]:nz[-1] + 1]


def burau(w, n=None, reduced=False):
    n = n or strands(w)
    m = n - 1 if reduced else n
    P = (0, np.eye(m, dtype=np.int64)[None])
    for x in w:
        P = pm_mul(P, _gen(abs(x), 1 if x > 0 else -1, n, reduced))
    return P


def pm_entry(P, i, j):
    lo, A = P
    return lp_clean({lo + d: int(A[d, i, j]) for d in range(A.shape[0])})


# ================================================================ Alexander（Burau、數值 FFT）
def _gen_num(i, s, n, z):
    """reduced Burau 的生成元在 t = z（向量）時的數值矩陣 (N, n−1, n−1)。"""
    m = n - 1
    N = len(z)
    M = np.broadcast_to(np.eye(m, dtype=complex), (N, m, m)).copy()
    if i == 1:
        if s > 0:
            M[:, :, 0] = -z[:, None]
        else:
            M[:, :, 0] = -1
            M[:, 0, 0] = -1 / z
        return M
    a, b = i - 2, i - 1
    if s > 0:
        M[:, a, a], M[:, a, b], M[:, b, a], M[:, b, b] = 1 - z, z, 1, 0
    else:
        M[:, a, a], M[:, a, b], M[:, b, a], M[:, b, b] = 0, 1, 1 / z, 1 - 1 / z
    return M


def _poly_from_values(vals, z, N):
    """Laurent 多項式在 N 次單位根 z_k 的值 → {次方: 係數}（次方 ∈ (−N/2, N/2]）。"""
    co = np.fft.fft(vals) / N                    # co[d] = Σ_k v_k z_k^{−d} / N
    out = {}
    for d in range(N):
        c = co[d]
        e = d if d <= N // 2 else d - N
        r = round(c.real)
        assert abs(c.real - r) < 1e-6 and abs(c.imag) < 1e-6, (c, e)
        if r:
            out[e] = int(r)
    return out


def alexander(w, n=None):
    n = n or strands(w)
    if n == 1:
        return {0: 1}
    c, m = len(w), n - 1
    N = 1 << int(math.ceil(math.log2(2 * c * m + 2 * n + 8)))
    z = np.exp(2j * np.pi * np.arange(N) / N)
    M = np.broadcast_to(np.eye(m, dtype=complex), (N, m, m)).copy()
    for x in w:
        M = M @ _gen_num(abs(x), 1 if x > 0 else -1, n, z)
    D = np.linalg.det(np.eye(m)[None] - M) * (1 - z)
    P = _poly_from_values(D, z, N)
    Q = lp_div_exact(P, {0: 1, n: -1})
    return alex_normalize(Q)


# ================================================================ Jones（Temperley–Lieb）
@lru_cache(maxsize=None)
def _tl(n):
    """n 股 TL 代數的基底（2n 個邊界點的非交叉配對：上 0…n−1、下 n…2n−1），
    右乘 e_i 的作用（目標、是否產生圈），閉合後的圈數。"""
    order = list(range(n)) + [n + j for j in range(n - 1, -1, -1)]

    def gen(seq):
        if not seq:
            yield []
            return
        a = seq[0]
        for k in range(1, len(seq), 2):
            for left in gen(seq[1:k]):
                for right in gen(seq[k + 1:]):
                    yield [(a, seq[k])] + left + right

    basis = []
    for pairs in gen(order):
        p = [0] * (2 * n)
        for a, b in pairs:
            p[a], p[b] = b, a
        basis.append(tuple(p))
    index = {d: k for k, d in enumerate(basis)}
    act = {}
    for i in range(1, n):
        a, b = n + i - 1, n + i
        tgt, loop = [], []
        for d in basis:
            p = list(d)
            if p[a] == b:
                tgt.append(index[d])
                loop.append(True)
            else:
                x, y = p[a], p[b]
                p[x], p[y], p[a], p[b] = y, x, b, a
                tgt.append(index[tuple(p)])
                loop.append(False)
        act[i] = (np.array(tgt), np.array(loop))
    loops = []
    for d in basis:
        seen, cnt = set(), 0
        for s in range(2 * n):
            if s in seen:
                continue
            cnt += 1
            v, use_match = s, True
            while v not in seen:
                seen.add(v)
                v = d[v] if use_match else (v + n if v < n else v - n)
                use_match = not use_match
        loops.append(cnt)
    ident = index[tuple([n + j for j in range(n)] + list(range(n)))]
    return basis, act, np.array(loops), ident


def _shift(S, k):
    out = np.zeros_like(S)
    if k > 0:
        out[..., k:] = S[..., :-k]
    elif k < 0:
        out[..., :k] = S[..., -k:]
    else:
        out[...] = S
    return out


def bracket_A(w, n=None):
    """閉合辮子的 Kauffman 括號（⟨圈⟩ = 1），A 的 Laurent 多項式 {次方: 係數}。"""
    n = n or strands(w)
    basis, act, loops, ident = _tl(n)
    E = 3 * len(w) + 2 * n + 4                         # 每個交叉 A^±1，每次產生圈再 ×δ（±2）
    W = 2 * E + 1
    S = np.zeros((len(basis), W), np.int64)
    S[ident, E] = 1
    for x in w:
        tgt, lp = act[abs(x)]
        s = 1 if x > 0 else -1
        T = _shift(S, s)                                  # 正交叉：A·id + A⁻¹·e_i
        U = _shift(S, -s)
        U[lp] = -_shift(U[lp], 2) - _shift(U[lp], -2)     # 產生圈的乘 δ = −A² − A⁻²
        np.add.at(T, tgt, U)
        S = T
    assert not S[:, :2].any() and not S[:, -2:].any(), "exponent window too small"
    out = {}
    for L in np.unique(loops):
        row = S[loops == L].sum(0)
        poly = {e - E: int(c) for e, c in enumerate(row) if c}
        dpow = {0: 1}
        for _ in range(L - 1):
            dpow = lp_mul(dpow, {2: -1, -2: -1})
        out = lp_add(out, lp_mul(poly, dpow))
    return out


def jones_from_bracket(br, writhe):
    """V(t) = (−A³)^(−w) ⟨L⟩，A = t^(−1/4) → {2 × (t 的次方): 係數}。"""
    sgn = -1 if writhe % 2 else 1
    out = {}
    for a, c in br.items():
        e = a - 3 * writhe                       # A 的次方
        assert e % 2 == 0
        out[-e // 2] = out.get(-e // 2, 0) + sgn * c
    return lp_clean(out)


def jones_2(w, n=None):
    return jones_from_bracket(bracket_A(w, n), sum(1 if x > 0 else -1 for x in w))


def jones_eval(J2, t):
    return sum(c * t ** (e / 2) for e, c in J2.items())


# ================================================================ 環面結的公式
def torus_alexander(p, q):
    num = lp_mul({p * q: 1, 0: -1}, {1: 1, 0: -1})
    return alex_normalize(lp_div_exact(num, lp_mul({p: 1, 0: -1}, {q: 1, 0: -1})))


def torus_jones_2(p, q):
    """V = t^((p−1)(q−1)/2) (1 − t^(p+1) − t^(q+1) + t^(p+q)) / (1 − t²)（正的 T(p, q)，gcd = 1）。"""
    num = {0: 1, p + 1: -1, q + 1: -1, p + q: 1}
    V = lp_div_exact(num, {0: 1, 2: -1})
    sh = (p - 1) * (q - 1)
    return {2 * e + sh: c for e, c in V.items()}


# ================================================================ 辮子 → PD 碼
def _walk(w, n):
    """沿著每個分量走：每次經過交叉都換一條新邊。回傳 in_edge、out_edge（(交叉, 'up'/'down') → 邊）、
    slot[k][p]（第 k 個交叉之前、位置 p 的邊，k = 0…c）、邊所屬的分量。"""
    c = len(w)
    slot = [[0] * (n + 1) for _ in range(c + 1)]
    ein, eout, comp_of = {}, {}, {}
    started = set()
    label, ci = 0, 0
    for p0 in range(1, n + 1):
        if p0 in started:
            continue
        label += 1
        first = cur = label
        comp_of[cur] = ci
        p, k = p0, 0
        started.add(p0)
        passed = False
        while True:
            slot[k][p] = cur
            if k == c:
                k = 0
                if p == p0:
                    break
                started.add(p)
                slot[0][p] = cur
            a = abs(w[k])
            if p in (a, a + 1):
                role = "up" if p == a else "down"
                ein[(k, role)] = cur
                label += 1
                cur = label
                comp_of[cur] = ci
                eout[(k, role)] = cur
                p = a + 1 if role == "up" else a
                passed = True
            k += 1
        if not passed:
            raise ValueError("a strand with no crossing")
        # 最後一條邊就是第一條邊
        for d in (ein, eout):
            for key, v in d.items():
                if v == cur:
                    d[key] = first
        for row in slot:
            for j in range(len(row)):
                if row[j] == cur:
                    row[j] = first
        del comp_of[cur]
        label -= 1
        ci += 1
    return ein, eout, slot, comp_of


def braid_pd(w, n=None):
    """閉合辮子的 PD 碼與各分量的邊（依定向）：(pd, comps)。"""
    n = n or strands(w)
    ein, eout, _, comp_of = _walk(w, n)
    pd = []
    for k, x in enumerate(w):
        under, over = ("up", "down") if x > 0 else ("down", "up")
        a, c = ein[(k, under)], eout[(k, under)]
        oi, oo = ein[(k, over)], eout[(k, over)]
        pd.append([a, oo, c, oi] if x > 0 else [a, oi, c, oo])
    comps = {}
    for e, ci in comp_of.items():
        comps.setdefault(ci, []).append(e)
    return pd, [sorted(v) for _, v in sorted(comps.items())]


# ================================================================ PD 碼的不變量
def _next_map(comps):
    nxt = {}
    for comp in comps:
        for k, e in enumerate(comp):
            nxt[e] = comp[(k + 1) % len(comp)]
    return nxt


def pd_signs(pd, comps):
    """每個交叉的正負號：上股由 d → b 是正（KnotTheory：X[a, b, c, d] 正 ⇔ b 是 d 的下一條）。"""
    nxt = _next_map(comps)
    out = []
    for a, b, c, d in pd:
        assert nxt[a] == c, "under strand must go a → c"
        assert nxt[d] == b or nxt[b] == d
        out.append(1 if nxt[d] == b else -1)
    return out


def pd_writhe(pd, comps):
    return sum(pd_signs(pd, comps))


def pd_bracket_A(pd):
    """Kauffman 括號（⟨圈⟩ = 1）：X[a, b, c, d] = A⟨(a b)(c d)⟩ + A⁻¹⟨(a d)(b c)⟩，邊界收縮法。"""
    rem = [tuple(X) for X in pd]
    states = {frozenset(): {0: 1}}
    done = set()
    order = []
    front = set()
    while rem:
        best = max(range(len(rem)), key=lambda k: (sum(e in front for e in rem[k]), -k))
        X = rem.pop(best)
        order.append(X)
        for e in X:
            front ^= {e} if X.count(e) == 1 else set()
    for X in order:
        a, b, c, d = X
        new = {}
        for key, poly in states.items():
            for pairs, wexp in ((((a, b), (c, d)), 1), (((a, d), (b, c)), -1)):
                m = {}
                for x, y in key:
                    m[x], m[y] = y, x
                loops = 0
                for x, y in pairs:
                    if x == y:
                        loops += 1
                        continue
                    ox, oy = m.get(x), m.get(y)
                    if ox is None and oy is None:
                        m[x], m[y] = y, x
                    elif oy is None:
                        del m[x]
                        m[ox], m[y] = y, ox
                    elif ox is None:
                        del m[y]
                        m[oy], m[x] = x, oy
                    elif ox == y:
                        del m[x], m[y]
                        loops += 1
                    else:
                        del m[x], m[y]
                        m[ox], m[oy] = oy, ox
                k2 = frozenset((min(u, v), max(u, v)) for u, v in m.items() if u < v)
                p2 = {e + wexp: cc for e, cc in poly.items()}
                for _ in range(loops):
                    p2 = lp_mul(p2, {2: -1, -2: -1})
                new[k2] = lp_add(new.get(k2, {}), p2)
        states = {k: v for k, v in new.items() if v}
    assert list(states) == [frozenset()]
    return lp_div_exact(states[frozenset()], {2: -1, -2: -1})


def pd_jones_2(pd, comps):
    return jones_from_bracket(pd_bracket_A(pd), pd_writhe(pd, comps))


def arcs(pd):
    """每條邊所屬的弧：上股經過的交叉不切斷，所以 b、d 同一條弧。回傳 {邊: 弧的編號 0…}。"""
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b, c, d in pd:
        for e in (a, b, c, d):
            f(e)
        par[f(b)] = f(d)
    roots = sorted({f(e) for e in par})
    idx = {r: k for k, r in enumerate(roots)}
    return {e: idx[f(e)] for e in par}


def pd_alexander(pd, comps):
    """Alexander 多項式（結）：Wirtinger 表現的 Fox 導數取交換化，刪一列一欄取行列式（單位根上數值求值）。"""
    A = arcs(pd)
    m = max(A.values()) + 1
    c = len(pd)
    sg = pd_signs(pd, comps)
    N = 1 << int(math.ceil(math.log2(2 * c + 8)))
    z = np.exp(2j * np.pi * np.arange(N) / N)
    M = np.zeros((N, c, m), complex)
    for r, ((a, b, cc, d), s) in enumerate(zip(pd, sg)):
        o = A[b]
        if s > 0:
            M[:, r, o] += 1 - z
            M[:, r, A[a]] += z
            M[:, r, A[cc]] += -1
        else:
            M[:, r, o] += z - 1
            M[:, r, A[a]] += 1
            M[:, r, A[cc]] += -z
    D = np.linalg.det(M[:, 1:, 1:])
    return alex_normalize(_poly_from_values(D, z, N))


def fox(pd, p):
    """p 著色：每個交叉 2·(上股的弧) − (下股進) − (下股出) ≡ 0 (mod p)。回傳 (零空間維數, 著色 {邊: 顏色})。"""
    A = arcs(pd)
    m = max(A.values()) + 1
    rows = []
    for a, b, c, d in pd:
        r = [0] * m
        r[A[b]] = (r[A[b]] + 2) % p
        r[A[a]] = (r[A[a]] - 1) % p
        r[A[c]] = (r[A[c]] - 1) % p
        rows.append(r)
    basis = nullspace_mod(rows, m, p)
    best, bestk = None, -1
    # 找用到最多顏色的非常數著色：試基底向量的小整數組合
    import itertools
    for coefs in itertools.product(range(p), repeat=min(len(basis), 3)):
        v = [0] * m
        for cf, bv in zip(coefs, basis):
            v = [(x + cf * y) % p for x, y in zip(v, bv)]
        k = len(set(v))
        if k > bestk:
            best, bestk = v, k
    col = {e: best[A[e]] for e in A}
    return len(basis), col


def nullspace_mod(rows, m, p):
    M = [list(r) for r in rows]
    piv_cols, r = [], 0
    for col in range(m):
        pr = next((i for i in range(r, len(M)) if M[i][col] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][col], -1, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] % p:
                f = M[i][col]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv_cols.append(col)
        r += 1
    free = [c for c in range(m) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [0] * m
        v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-M[i][fc]) % p
        basis.append(v)
    return basis


# ================================================================ 畫圖用：辮子的片段
def columns(w, pack=True):
    """每個交叉放在第幾欄。pack：不共用位置的交叉（|i − j| ≥ 2，可交換）可以放同一欄。"""
    if not pack:
        return list(range(len(w)))
    last, col = {}, []
    for x in w:
        i = abs(x)
        k = max(last.get(i, -1), last.get(i + 1, -1)) + 1
        col.append(k)
        last[i] = last[i + 1] = k
    return col


def smoothstep(s):
    return 0.5 - 0.5 * np.cos(np.pi * s)


def braid_layout(w, n=None, pack=True, m=48, h=1.0):
    """畫閉合辮子的片段。座標 (x, y, z)：x 是欄（0…T），y 是位置（1…n），z 是上下（+h 在上、−h 在下）。
    回傳 dict(T, pieces=[(P (k, 3), 邊, 分量, kind)], pd, comp_of)；kind = 'straight' / 'under' / 'over'。
    交叉的曲線在中間切成兩半：前半是進來的邊、後半是出去的邊。"""
    n = n or strands(w)
    ein, eout, slot, comp_of = _walk(w, n)
    col = columns(w, pack)
    T = max(col) + 1
    pieces = []
    busy = {}                                          # (欄, 位置) → 交叉 k
    for k, x in enumerate(w):
        a = abs(x)
        busy[(col[k], a)] = busy[(col[k], a + 1)] = k
    s = np.linspace(0, 1, m)
    for k, x in enumerate(w):
        a = abs(x)
        x0 = col[k]
        for role in ("up", "down"):
            y0, y1 = (a, a + 1) if role == "up" else (a + 1, a)
            over = (role == "down") == (x > 0)
            Y = y0 + (y1 - y0) * smoothstep(s)
            Z = (h if over else -h) * np.sin(np.pi * s) ** 2
            P = np.stack([x0 + s, Y, Z], 1)
            half = m // 2
            kind = "over" if over else "under"
            pieces.append((P[:half + 1], ein[(k, role)], comp_of[ein[(k, role)]], kind))
            pieces.append((P[half:], eout[(k, role)], comp_of[eout[(k, role)]], kind))
    # 直線：每個位置在沒有交叉的欄
    # 每個欄 t、位置 p 的邊：找這欄之前最後一個經過 p 的交叉的出口，或 slot[0][p]
    for p in range(1, n + 1):
        cur = slot[0][p]
        run_start = None
        for t in range(T + 1):
            if t < T and (t, p) in busy:
                if run_start is not None:
                    pieces.append((np.array([[run_start, p, 0.0], [t, p, 0.0]]), cur, comp_of[cur], "straight"))
                    run_start = None
                k = busy[(t, p)]
                a = abs(w[k])
                role_out = "up" if p == a + 1 else "down"          # 出去之後在 p 的那股
                cur = eout[(k, role_out)]
            else:
                if run_start is None:
                    run_start = t
        if run_start is not None and run_start < T:
            pieces.append((np.array([[run_start, p, 0.0], [T, p, 0.0]]), cur, comp_of[cur], "straight"))
    pd, comps = braid_pd(w, n)
    return dict(T=T, n=n, pieces=pieces, comp_of=comp_of, col=col, pd=pd, comps=comps)


def braid_curves(w, n=None, pack=True, m=48, h=1.0, frac=1.0):
    """閉合辮子每個分量的閉曲線（版面座標 (x, y, z)，x ∈ [0, T)，每欄 m 點；分量的順序和 braid_pd 相同）。
    frac：交叉只占欄的中間這一段（其餘是直的）。"""
    n = n or strands(w)
    col = columns(w, pack)
    T = max(col) + 1
    busy = {}
    for k, x in enumerate(w):
        busy[(col[k], abs(x))] = busy[(col[k], abs(x) + 1)] = k
    s = (np.arange(m) + 0.5) / m                      # 交叉在 s = 0.5，避開取樣點（否則投影找交叉會重複）
    sc = np.clip((s - (1 - frac) / 2) / frac, 0, 1)
    curves, seen = [], set()
    for p0 in range(1, n + 1):
        if p0 in seen:
            continue
        pts, p = [], p0
        while True:
            seen.add(p)
            for t in range(T):
                if (t, p) in busy:
                    x = w[busy[(t, p)]]
                    a = abs(x)
                    role = "up" if p == a else "down"
                    q = a + 1 if role == "up" else a
                    over = (role == "down") == (x > 0)
                    pts.append(np.stack([t + s, p + (q - p) * smoothstep(sc), (h if over else -h) * np.sin(np.pi * sc) ** 2], 1))
                    p = q
                else:
                    pts.append(np.stack([t + s, np.full(m, float(p)), np.zeros(m)], 1))
            if p == p0:
                break
        curves.append(np.concatenate(pts))
    return curves, T


def open_strands(w, n=None, pack=True, m=48, h=1.0):
    """不閉合的辮子：每一股（依起點 1…n）的折線（版面座標 (x, y, z)，x ∈ [0, T]）。回傳 (list, T)。"""
    n = n or strands(w)
    col = columns(w, pack)
    T = max(col) + 1
    busy = {}
    for k, x in enumerate(w):
        busy[(col[k], abs(x))] = busy[(col[k], abs(x) + 1)] = k
    s = (np.arange(m) + 0.5) / m
    out = []
    for p0 in range(1, n + 1):
        pts, p = [np.array([[0.0, p0, 0.0]])], p0
        for t in range(T):
            if (t, p) in busy:
                x = w[busy[(t, p)]]
                a = abs(x)
                role = "up" if p == a else "down"
                q = a + 1 if role == "up" else a
                over = (role == "down") == (x > 0)
                pts.append(np.stack([t + s, p + (q - p) * smoothstep(s), (h if over else -h) * np.sin(np.pi * s) ** 2], 1))
                p = q
            else:
                pts.append(np.stack([t + s, np.full(m, float(p)), np.zeros(m)], 1))
        pts.append(np.array([[float(T), p, 0.0]]))
        out.append(np.concatenate(pts))
    return out, T


def annulus(P, T, r_out, dr, c=(0.0, 0.0), dtheta=0.02):
    """(x, y, z) → 環形：θ = 2πx/T（逆時針），r = r_out − (y − 1)·dr；位置 1 在最外圈（保持定向，不鏡像）。
    直線段依角度補點。回傳 (k, 3)：畫面的 x、y 與 z。"""
    P = np.asarray(P, float)
    if len(P) == 2 and P[0, 1] == P[1, 1]:
        k = max(2, int(abs(P[1, 0] - P[0, 0]) * 2 * np.pi / T / dtheta) + 2)
        P = np.stack([np.linspace(P[0, 0], P[1, 0], k), np.full(k, P[0, 1]), np.zeros(k)], 1)
    th = 2 * np.pi * P[:, 0] / T
    r = r_out - (P[:, 1] - 1) * dr
    return np.stack([c[0] + r * np.cos(th), c[1] + r * np.sin(th), P[:, 2]], 1)


# ================================================================ 空間曲線 → PD
def curve_pd(curves, R=None):
    """閉曲線（list of (m, 3)，最後一點不重複第一點）投影到 R 的前兩列，第三列是深度（大的在前）。
    回傳 dict(pd, comps（各分量的邊）, xs（交叉點的畫面座標）, signs, pair（每個交叉的 (上股分量, 下股分量)）, ncomp)。"""
    R = np.eye(3) if R is None else np.asarray(R, float)
    P2 = []
    for ci, C in enumerate(curves):
        Q = np.asarray(C, float) @ R.T
        P2.append(Q)
    A0, A1, Z0, Z1, CI, SI, LEN = [], [], [], [], [], [], []
    for ci, Q in enumerate(P2):
        m = len(Q)
        A0.append(Q[:, :2])
        A1.append(np.roll(Q[:, :2], -1, 0))
        Z0.append(Q[:, 2])
        Z1.append(np.roll(Q[:, 2], -1))
        CI.append(np.full(m, ci))
        SI.append(np.arange(m))
        LEN.append(np.full(m, m))
    A0, A1, Z0, Z1 = map(np.concatenate, (A0, A1, Z0, Z1))
    CI, SI, LEN = map(np.concatenate, (CI, SI, LEN))
    M = len(A0)
    D = A1 - A0
    hits = []
    lo = np.minimum(A0, A1)
    hi = np.maximum(A0, A1)
    for i0 in range(0, M, 400):
        i1 = min(M, i0 + 400)
        I = np.arange(i0, i1)[:, None]
        J = np.arange(M)[None, :]
        ok = (J > I)
        ok &= (lo[None, :, 0] <= hi[i0:i1, None, 0]) & (hi[None, :, 0] >= lo[i0:i1, None, 0])
        ok &= (lo[None, :, 1] <= hi[i0:i1, None, 1]) & (hi[None, :, 1] >= lo[i0:i1, None, 1])
        same = CI[i0:i1, None] == CI[None, :]
        adj = same & ((np.abs(SI[i0:i1, None] - SI[None, :]) <= 1) |
                      (np.abs(SI[i0:i1, None] - SI[None, :]) == LEN[i0:i1, None] - 1))
        ok &= ~adj
        ii, jj = np.nonzero(ok)
        ii = ii + i0
        if len(ii) == 0:
            continue
        p, r = A0[ii], D[ii]
        q, s = A0[jj], D[jj]
        den = r[:, 0] * s[:, 1] - r[:, 1] * s[:, 0]
        qp = q - p
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / den
            u = (qp[:, 0] * r[:, 1] - qp[:, 1] * r[:, 0]) / den
        good = (np.abs(den) > 1e-14) & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
        for a, b, ta, ub in zip(ii[good], jj[good], t[good], u[good]):
            xy = A0[a] + ta * D[a]
            if any(np.hypot(*(xy - h[4])) < 1e-9 for h in hits[-8:]):
                continue                              # 交叉剛好在取樣點上：相鄰兩段各算到一次
            hits.append((a, b, ta, ub, xy))
    # 每次經過交叉：(分量, 參數) ；每個交叉兩次經過
    passes = {ci: [] for ci in range(len(curves))}
    X = []
    for k, (a, b, ta, ub, _) in enumerate(hits):
        za = Z0[a] + ta * (Z1[a] - Z0[a])
        zb = Z0[b] + ub * (Z1[b] - Z0[b])
        assert abs(za - zb) > 1e-6, "projection not generic"
        over_is_a = za > zb
        xy = A0[a] + ta * D[a]
        X.append(dict(xy=xy, over=a if over_is_a else b, under=b if over_is_a else a,
                      t_over=ta if over_is_a else ub, t_under=ub if over_is_a else ta))
        passes[CI[a]].append((SI[a] + ta, k, "o" if over_is_a else "u"))
        passes[CI[b]].append((SI[b] + ub, k, "u" if over_is_a else "o"))
    ein, eout = {}, {}
    label = 0
    comp_edges = []
    for ci in range(len(curves)):
        ps = sorted(passes[ci])
        if not ps:
            raise ValueError("component with no crossing")
        first = label + 1
        # 邊編號：第 j 次經過之後的邊 = first + j；第 0 次之前的邊 = first + len − 1
        for j, (_, k, role) in enumerate(ps):
            eout[(k, role)] = first + j
            ein[(k, role)] = first + (j - 1) % len(ps)
        comp_edges.append(list(range(first, first + len(ps))))
        label += len(ps)
    pd, signs, cc = [], [], []
    for k, Xk in enumerate(X):
        o, u = Xk["over"], Xk["under"]
        vo, vu = D[o], D[u]
        cr = vu[0] * vo[1] - vu[1] * vo[0]             # cross(u, v)
        a, c = ein[(k, "u")], eout[(k, "u")]
        oi, oo = ein[(k, "o")], eout[(k, "o")]
        pd.append([a, oo, c, oi] if cr < 0 else [a, oi, c, oo])
        signs.append(1 if cr < 0 else -1)
        cc.append((int(CI[o]), int(CI[u])))
    return dict(pd=pd, comps=comp_edges, xs=np.array([Xk["xy"] for Xk in X]).reshape(-1, 2), signs=signs,
                pair=cc, ncomp=len(curves))


def linking_numbers(cp):
    """curve_pd 的結果 → L[i, j] = 分量 i 在上、j 在下的交叉的正負號總和（i ≠ j 時就是連結數，L 對稱）。"""
    k = cp["ncomp"]
    L = np.zeros((k, k), int)
    for (o, u), s in zip(cp["pair"], cp["signs"]):
        if o != u:
            L[o, u] += s
    return L


def gauss_linking(C1, C2):
    """Gauss 連結積分（數值）：(1/4π) ∮∮ (r1 − r2)·(dr1 × dr2) / |r1 − r2|³。"""
    r1, r2 = np.asarray(C1, float), np.asarray(C2, float)
    d1 = np.roll(r1, -1, 0) - r1
    d2 = np.roll(r2, -1, 0) - r2
    m1 = r1 + d1 / 2
    m2 = r2 + d2 / 2
    tot = 0.0
    for i0 in range(0, len(m1), 300):
        R = m1[i0:i0 + 300, None, :] - m2[None, :, :]
        cr = np.cross(d1[i0:i0 + 300, None, :], d2[None, :, :])
        tot += np.sum(np.einsum("ijk,ijk->ij", R, cr) / np.linalg.norm(R, axis=-1) ** 3)
    return tot / (4 * np.pi)


# ================================================================ 空間曲線
def lissajous(nx, ny, nz, px, py, pz=0.0, m=3000):
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    return np.stack([np.cos(nx * t + px), np.cos(ny * t + py), np.cos(nz * t + pz)], 1)


def torus_curve(p, q, m=3000, R=1.0, r=0.42):
    """T(p, q)：繞中心軸 p 圈、繞管子 q 圈（p 股的閉合辮子 (σ1…σ_(p−1))^q）。"""
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    rr = R + r * np.cos(q * t)
    return np.stack([rr * np.cos(p * t), rr * np.sin(p * t), -r * np.sin(q * t)], 1)    # 正的 T(p, q)（不是鏡像）


def borromean(m=2000, a=2.0, b=1.0):
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    c, s = np.cos(t), np.sin(t)
    z = np.zeros_like(t)
    return [np.stack([a * c, b * s, z], 1), np.stack([z, a * c, b * s], 1), np.stack([b * s, z, a * c], 1)]


def view(az, el):
    """繞 z 轉 az、再往前傾 el（和 geo_art.view 相同）：列 = 畫面的 x、y、深度。"""
    ca, sa, ce, se = math.cos(az), math.sin(az), math.cos(el), math.sin(el)
    Rz = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, ce, -se], [0, se, ce]])
    return Rx @ Rz


# ================================================================ 認結
@lru_cache(maxsize=None)
def _invariants(max_c=ROOTS_MAX):
    out = {}
    for d in knot_table(max_c):
        out[d["name"]] = (jones_2(d["braid"]), alexander(d["braid"]))
    return out


def identify(J2, A, max_c=ROOTS_MAX):
    """結表裡 Jones（或其鏡像）與 Alexander 都相同的結 → [(名字, 是否鏡像)]。"""
    hits = []
    for nm, (Jk, Ak) in _invariants(max_c).items():
        if Ak != A:
            continue
        if Jk == J2:
            hits.append((nm, False))
        elif lp_mirror(Jk) == J2:
            hits.append((nm, True))
    return hits


def lissajous_name(J2, A):
    """Lissajous 結的名字：結表裡唯一的那一個；不在表裡但 Jones、Alexander 等於 3_1 # 3_1* 的叫 '3_1#3_1*'。"""
    hits = identify(J2, A)
    if len(hits) == 1:
        return hits[0][0]
    t = knot("3_1")["braid"]
    if not hits and J2 == lp_mul(jones_2(t), lp_mirror(jones_2(t))) and A == lp_mul(alexander(t), alexander(t)):
        return "3_1#3_1*"
    return None


# ================================================================ 核對
@lru_cache(maxsize=None)
def _sage():
    p = DATA / "braid_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def sage_data():
    return _sage()


def lucas(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/braid_forms_sage.json missing"
    ok = 0
    # ---- 結表（3–12 交叉，2977 個）：TL 的 Jones、Burau 的 Alexander = Sage；PD 的兩種算法也相同
    table = knot_table(ROOTS_MAX)
    assert len(table) == 2977 and len(knot_table(TABLE_MAX)) == 35 and len(knot_table(TAPESTRY_MAX)) == 249
    for d in table:
        nm, w = d["name"], d["braid"]
        J, A = jones_2(w), alexander(w)
        assert J == lp_from(S["jones"][nm]), nm
        assert A == lp_from(S["alexander"][nm]), nm
        pd, comps = braid_pd(w)
        assert len(comps) == 1 and pd_jones_2(pd, comps) == J and pd_alexander(pd, comps) == A, nm
        det = S["det"][nm]
        assert abs(lp_eval(A, -1)) == det == round(abs(jones_eval(J, -1 + 0j))), nm       # |Δ(−1)| = |V(−1)| = 行列式
        assert lp_eval(A, 1) == 1 and jones_eval(J, 1) == 1
    ok += 1
    # ---- 環面結：公式 = Burau / TL = Sage
    for key, v in S["torus"].items():
        p, q = map(int, key.split(","))
        w = list(range(1, p)) * q
        assert torus_alexander(p, q) == alexander(w) == lp_from(v["alex"]), key
        assert torus_jones_2(p, q) == jones_2(w) == lp_from(v["jones"]), key
    ok += 1
    # ---- 排列與分量數
    for key, v in S["perm"].items():
        if key.startswith("T"):
            p, q = map(int, key[1:].split(","))
            w = list(range(1, p)) * q
            assert components(w) == math.gcd(p, q) == v["comps"], key
        else:
            base, r = key.split("^")
            w = dict(WEAVE + (("twist2", [1]),))[base] * int(r)
            assert components(w) == v["comps"], key
        assert perm(w) == v["perm"], key
    ok += 1
    # ---- Burau 矩陣逐項相同；(σ1σ2⁻¹)^k 在 t = −1 的跡是 Lucas 數 L_2k
    for key, M in S["burau"].items():
        n, word, kind = key.split(":")
        n = int(n)
        if word.startswith("["):
            base, k = word.split("^")
            w = [int(x) for x in base.strip("[]").split(",")] * int(k)
        else:
            w = [int(word)]
        P = burau(w, n, reduced=(kind == "r"))
        for i, row in enumerate(M):
            for j, ent in enumerate(row):
                assert pm_entry(P, i, j) == lp_from(ent), key
    for k in range(1, BURAU_K + 1):
        P = burau(BURAU_WORD * k, reduced=True)
        tr = sum(lp_eval(pm_entry(P, i, i), -1) for i in range(2))
        assert tr == lucas(2 * k), k
    ok += 1
    # ---- Fox 著色：非常數著色的個數 p^k − p = Sage；著色在每個交叉都成立
    for key, cnt in S["colorings"].items():
        nm, p = key.split(":")
        p = int(p)
        pd, comps = braid_pd(knot(nm)["braid"])
        k, col = fox(pd, p)
        assert p ** k - p == cnt, key
        for a, b, c, dd in pd:
            assert (2 * col[b] - col[a] - col[c]) % p == 0 and col[b] == col[dd]
        if k > 1:
            assert len(set(col.values())) > 1
    ok += 1
    # ---- Seifert 圓 = 股數；閉合辮子的 Seifert 曲面的虧格 (c − n + 1)/2（= Sage 的 Link.genus()，那是圖的曲面的虧格）
    #      ≥ 結的虧格（KnotInfo 的 three_genus）≥ Alexander 多項式的次數。
    #      SEIFERT 的六個：曲面的虧格 = Alexander 的次數，所以這個曲面是最小的（= 結的虧格）
    for nm, v in S["seifert"].items():
        w = knot(nm)["braid"]
        n = strands(w)
        gs = (len(w) - n + 1) // 2
        assert v["circles"] == n and v["genus"] == gs >= v["three_genus"] >= max(alexander(w)), nm
    for nm, w in SEIFERT:
        v = S["seifert_braids"][nm]
        n = strands(w)
        gs = (len(w) - n + 1) // 2
        assert v["circles"] == n and v["comps"] == components(w) == 1 and v["genus"] == gs
        assert gs == max(alexander(w)), nm
        if v["three_genus"] is not None:
            assert v["three_genus"] == gs and knot(nm)["braid"] == w, nm
        else:
            p, q = map(int, nm[2:-1].split(","))
            assert gs == (p - 1) * (q - 1) // 2, nm
    ok += 1
    # ---- 環形畫法沒有鏡像：畫出來的曲線重新找交叉 → Jones 相同（≤ 8 交叉的 35 個）
    for d in knot_table(TABLE_MAX):
        cur, T = braid_curves(d["braid"])
        n = strands(d["braid"])
        cp = curve_pd([annulus(C, T, 1.0, 0.7 / (n - 1)) for C in cur])
        assert pd_jones_2(cp["pd"], cp["comps"]) == lp_from(S["jones"][d["name"]]), d["name"]
    ok += 1
    # ---- Lissajous 結：認出的名字 = Sage 的 KnotInfo；Alexander、Jones = Sage（Sage 自己取樣曲線、建 PD）
    for nm, (nx, ny, nz, fx, fy) in LISSAJOUS:
        cp = curve_pd([lissajous(nx, ny, nz, fx, fy, 0.0, 2400)])
        J, A = pd_jones_2(cp["pd"], cp["comps"]), pd_alexander(cp["pd"], cp["comps"])
        v = S["lissajous"][nm]
        assert lissajous_name(J, A) == nm, nm
        assert A == lp_from(v["alex"]) and len(cp["pd"]) == v["crossings"], nm
        if v["jones"] is not None:
            assert J == lp_from(v["jones"]), nm
        else:
            assert J == lp_from(S["lissajous"]["square_ref"]["jones"])
            assert v["homfly"] == S["lissajous"]["square_ref"]["homfly_product"]
        if "#" in nm:
            assert v["knotinfo"] == "KnotInfo['K3_1']*KnotInfo['K3_1m']"
        else:
            assert f"K{nm}" in v["knotinfo"], (nm, v["knotinfo"])
    ok += 1
    # ---- 3D 環面結：Sage 從正上方看的 PD → 公式；KnotInfo 的名字
    names = {"2,3": "K3_1", "3,4": "K8_19", "2,5": "K5_1", "3,5": "K10_124", "2,7": "K7_1", "4,5": None}
    for key, v in S["torus3d"].items():
        p, q = map(int, key.split(","))
        assert lp_from(v["alex"]) == torus_alexander(p, q) and lp_from(v["jones"]) == torus_jones_2(p, q), key
        assert v["knotinfo"] == (None if names[key] is None else f"KnotInfo['{names[key]}']"), key
        cp = curve_pd([torus_curve(p, q, 3000)])
        assert len(cp["pd"]) == v["crossings"] == (p - 1) * q
    ok += 1
    # ---- Borromean 環：Jones = (σ1σ2⁻¹)³ 的閉合；兩兩是不相連的兩個圈（Jones = −t^½ − t^−½）、連結數 0
    B = borromean(2000)
    v = S["borromean"]
    cp = curve_pd(B, view(0.5, 0.7))
    assert v["comps"] == 3 and lp_from(v["jones"]) == lp_from(v["braid_jones"]) == jones_2([1, -2] * 3)
    assert pd_jones_2(cp["pd"], cp["comps"]) == jones_2([1, -2] * 3) and (linking_numbers(cp) == 0).all()
    for key, pv in v["pairs"].items():
        i, j = int(key[0]), int(key[1])
        assert lp_from(pv["jones"]) == {1: -1, -1: -1} and pv["lk"] == 0
        assert abs(gauss_linking(B[i], B[j])) < 1e-6
    ok += 1
    print(f"braid_forms.check: {ok} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
