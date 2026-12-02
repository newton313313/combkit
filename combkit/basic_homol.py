"""
basic_homol.py（由 armstrong_bt 的 codes\\utils\\bt_homol.py 同步）—— Armstrong《Basic Topology》第 8 章 Simplicial homology 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BH：from utils import basic_homol as BH。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。複形的寫法同 bt_tri；鏈（chain）寫成 {由小到大的頂點 tuple: 整數係數}，
有向單形 (v₀, …, v_q) 換成排序後的 tuple 乘上置換的正負號。

一、鏈與邊界（§8.1、8.2）
    osimp(seq)、chain(...)、add、scale、bd(c)（∂(v₀…v_q) = Σ(−1)ⁱ(v₀…v̂ᵢ…v_q)）、cycle_of(vertices)（頂點的圈 → 1 鏈）
    FIG82：p. 174 的例子 ∂((e,a,b) + (e,b,c) + (e,c,d)) = (a,b) + (b,c) + (c,d) + (d,e) + (e,a)
    smith_full(A)：U A V = D（整數）；solve_int(A, b)；is_boundary(K, z)、homologous(K, z₁, z₂)
二、例子（§8.3）
    FIG85（例 1）、例 2（H₀ 的秩 = 連通塊）、fundamental_cycle（例 3：環面）、cone_d（例 4：∂d + d∂ = 1）、球面（例 5）、π₁ 交換化 = H₁（定理 8.3）
    問題：mobius_problem3、torus_problem4_5、dunce_hat、mobius_center（問題 9）、holed(K, k)（問題 10、16–18）、projective(n)（問題 8、19）
三、單純映射與鏈映射（§8.4）
    chain_map(s, c)：s_q(σ) = (s(v₀), …, s(v_q))，有重複就是 0；lemma84_ok；HEX_TO_TRI（z ↦ z²：基本圈 ↦ 2 倍）、對蹠映射的度數
四、星形重分（§8.5）
    stellar(K, A, v)、chi_map（重分鏈映射 χ）、theta_map（v ↦ A 的第一個頂點）；θχ = 1、χ 是鏈映射；重心重分 = 一串星形重分
五、不變性（§8.6）
    chain_homotopy(K, L, s, t)：兩個接近的單純映射之間的鏈同倫 d（問題 26–28），∂d + d∂ = t − s
    betti(K)：有理秩算的 Betti 數（大複形用）
六、Sage 對照：check() 讀 sage_check/bt_homol_sage.json（先 python utils/bt_homol.py --sage-input，再在 sage_check\\ 裡 sage_run.bat bt_homol_sage.py）
"""
import functools
import itertools
import json
from pathlib import Path

import numpy as np

try:
    from . import basic_tri as BT
    from . import basic_surf as BS
except ImportError:                                                   # 直接執行 python utils/bt_homol.py
    import basic_tri as BT
    import basic_surf as BS

SAGE_DIR = Path(__file__).resolve().parent / "data"
closure, f_vector, euler, homology = BT.closure, BT.f_vector, BT.euler, BT.homology


# =============================================================================
# 一、鏈與邊界
# =============================================================================
def perm_sign(seq):
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1


def osimp(seq):
    """有向單形 → (排序後的 tuple, ±1)；有重複的頂點回傳 None。"""
    if len(set(seq)) < len(seq):
        return None
    return tuple(sorted(seq)), perm_sign(list(seq))


def chain(*terms):
    """chain((係數, (v₀, …, v_q)), …)。"""
    c = {}
    for coef, seq in terms:
        o = osimp(seq)
        if o is None:
            continue
        k, s = o
        c[k] = c.get(k, 0) + s * coef
    return {k: v for k, v in c.items() if v}


def add(*cs):
    out = {}
    for c in cs:
        for k, v in c.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def scale(a, c):
    return {k: a * v for k, v in c.items() if a * v}


def sub(c1, c2):
    return add(c1, scale(-1, c2))


def bd_simplex(key):
    return {key[:i] + key[i + 1:]: (-1) ** i for i in range(len(key))} if len(key) > 1 else {}


def bd(c):
    return add(*[scale(v, bd_simplex(k)) for k, v in c.items()]) if c else {}


def cycle_of(vs):
    """頂點的圈 v₀ v₁ … v_k v₀ → 1 鏈 (v₀,v₁) + … + (v_k,v₀)。"""
    return chain(*[(1, (vs[i], vs[(i + 1) % len(vs)])) for i in range(len(vs))])


def chain_str(c, names=None):
    names = names or {}
    out = []
    for k in sorted(c):
        v = c[k]
        s = "(" + ",".join(str(names.get(x, x)) for x in k) + ")"
        out.append(("+" if v > 0 else "−") + ("" if abs(v) == 1 else str(abs(v))) + s)
    return " ".join(out).lstrip("+") if out else "0"


# p. 174 圖 8.2：e 在中間，a、b、c、d 在外面；三個三角形 (e,a,b)、(e,b,c)、(e,c,d)
FIG82_TRIS = [("e", "a", "b"), ("e", "b", "c"), ("e", "c", "d")]
FIG82_B = cycle_of(["a", "b", "c", "d", "e"])


def fig82():
    c = chain(*[(1, t) for t in FIG82_TRIS])
    return bd(c), FIG82_B


# ---------- 整數線性代數 ----------
def smith_full(A):
    """整數矩陣 A（m × n）→ (D, U, V)，U A V = D 對角、dᵢ | dᵢ₊₁、U、V 可逆。"""
    m = len(A)
    n = len(A[0]) if m else 0
    A = [row[:] for row in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]

    def swap_rows(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        for M in (A, V):
            for row in M:
                row[i], row[j] = row[j], row[i]

    def row_op(i, j, q):                                             # row_i −= q·row_j
        A[i] = [x - q * y for x, y in zip(A[i], A[j])]
        U[i] = [x - q * y for x, y in zip(U[i], U[j])]

    def col_op(i, j, q):                                             # col_i −= q·col_j
        for M in (A, V):
            for row in M:
                row[i] -= q * row[j]
    t = 0
    while t < min(m, n):
        cand = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j]]
        if not cand:
            break
        _, i, j = min(cand)
        swap_rows(t, i)
        swap_cols(t, j)
        while True:
            for i in range(t + 1, m):
                if A[i][t]:
                    row_op(i, t, A[i][t] // A[t][t])
            for j in range(t + 1, n):
                if A[t][j]:
                    col_op(j, t, A[t][j] // A[t][t])
            rest = [(abs(A[i][t]), i, "r") for i in range(t + 1, m) if A[i][t]] + [(abs(A[t][j]), j, "c") for j in range(t + 1, n) if A[t][j]]
            if rest:
                _, k, kind = min(rest)
                (swap_rows if kind == "r" else swap_cols)(t, k)
                continue
            bad = next((i for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % A[t][t]), None)
            if bad is not None:
                A[t] = [x + y for x, y in zip(A[t], A[bad])]
                U[t] = [x + y for x, y in zip(U[t], U[bad])]
                continue
            break
        if A[t][t] < 0:
            A[t] = [-x for x in A[t]]
            U[t] = [-x for x in U[t]]
        t += 1
    return A, U, V


def _matmul(A, B):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]


def solve_int(A, b):
    """A x = b 的整數解（沒有就回傳 None）。"""
    m = len(A)
    n = len(A[0]) if m else 0
    if n == 0:
        return [] if not any(b) else None
    D, U, V = smith_full(A)
    c = [sum(u * x for u, x in zip(row, b)) for row in U]
    y = [0] * n
    for i in range(m):
        d = D[i][i] if i < n else 0
        if d:
            if c[i] % d:
                return None
            y[i] = c[i] // d
        elif c[i]:
            return None
    x = [sum(v * yy for v, yy in zip(row, y)) for row in V]
    assert [sum(a * xx for a, xx in zip(row, x)) for row in A] == list(b)
    return x


def is_boundary(K, z):
    """z（q 鏈）是不是 K 的某個 (q+1) 鏈的邊界；是就回傳那個鏈。"""
    if not z:
        return {}
    q = len(next(iter(z))) - 1
    d = BT.by_dim(K)
    rows = d.get(q, [])
    cols = d.get(q + 1, [])
    if not cols:
        return None
    A = BT.boundary_matrix(K, q + 1)
    b = [z.get(r, 0) for r in rows]
    assert set(z) <= set(rows)
    x = solve_int(A, b)
    if x is None:
        return None
    return {cols[j]: v for j, v in enumerate(x) if v}


def homologous(K, z1, z2):
    return is_boundary(K, sub(z1, z2)) is not None


# =============================================================================
# 二、例子
# =============================================================================
FIG85 = closure([(1, 2), (1, 4), (2, 3, 4)])                       # p. 179 圖 8.5：v₁…v₄、一個三角形 (v₂, v₃, v₄)


def cycle_rank(K):
    """Z₁ 的秩 = E − V + (連通塊數)。"""
    return len(BS.edges(K)) - len(BS.verts(K)) + len(BS.components(K))


def fundamental_cycle(K):
    """可定向閉曲面：所有三角形相容定向的和（例 3）。"""
    ok, o = BS.orient(K)
    assert ok
    return chain(*[(1, ot) for ot in o.values()])


def cone_d(apex, c):
    """例 4 的 d：σ 不含頂點 apex 時 d(σ) = (apex, σ)，否則 0。"""
    return add(*[scale(v, chain((1, (apex,) + k))) for k, v in c.items() if apex not in k]) if c else {}


def cone_identity_ok(L, apex):
    """在 CL 上檢查 ∂d(σ) + d∂(σ) = σ（每個正維單形）。"""
    K = BT.cone(L, apex)
    for s in K:
        if len(s) == 1:
            continue
        c = {s: 1}
        if add(bd(cone_d(apex, c)), cone_d(apex, bd(c))) != c:
            return False
    return True


def ab_vs_H1(K):
    g, r = BT.presentation(K)
    return BT.abelianize(g, r), homology(K)[1]


def mobius_problem3():
    """問題 3：Möbius 帶（圖 6.2 的 5 格長條）的三角形照順序一個接一個相容定向，回傳總和的邊界：
    (係數 ±1 的邊數, 係數 ±2 的邊, 其他)。"""
    order = []
    n = 5
    a = list(range(n)) + [n]
    b = list(range(n, 2 * n)) + [None]
    a[n], b[n] = b[0], a[0]
    for i in range(n):
        order += [(a[i], a[i + 1], b[i]), (a[i + 1], b[i], b[i + 1])]
    ors = [order[0]]
    for t in order[1:]:
        prev = ors[-1]
        e = set(prev) & set(t)
        assert len(e) == 2
        pe = [(prev[i], prev[(i + 1) % 3]) for i in range(3)]
        x, y = next(p for p in pe if set(p) == e)
        w = next(z for z in t if z not in e)
        ors.append((y, x, w))
    c = chain(*[(1, t) for t in ors])
    dc = bd(c)
    ones = [k for k, v in dc.items() if abs(v) == 1]
    twos = [k for k, v in dc.items() if abs(v) == 2]
    assert set(ones) == set(BT.boundary_edges(BT.MOBIUS))
    return len(ones), twos, len(dc) - len(ones) - len(twos)


def dual_bipartite(K):
    et = BS.edge_tris(K)
    col = {}
    T = BS.tris(K)
    for s in T:
        if s in col:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            t = stack.pop()
            for e in itertools.combinations(t, 2):
                for u in et[e]:
                    if u == t:
                        continue
                    if u not in col:
                        col[u] = 1 - col[t]
                        stack.append(u)
                    elif col[u] == col[t]:
                        return False, None
    return True, col


def torus_problem4_5():
    """問題 4：每對相鄰三角形都不相容——對偶圖是二部圖才做得到（3 × 3 格子是：上、下三角形兩色）；
    相容定向後把一色全部反過來，總和的邊界 = 每條邊都 ±2（回傳 (二部, 係數集合, 邊數)）。
    問題 5：全部相容只有一個反過來 ⇒ 邊界 = ∓2 ∂(那個三角形)。"""
    bip, col = dual_bipartite(BT.TORUS9)
    F = fundamental_cycle(BT.TORUS9)
    G = {k: (v if col[k] == 0 else -v) for k, v in F.items()}
    dG = bd(G)
    p4 = (bip, sorted({abs(v) for v in dG.values()}), len(dG))
    t0 = sorted(F)[0]
    wrong = dict(F)
    wrong[t0] = -wrong[t0]
    dw = bd(wrong)
    return p4, dw == scale(-2 * F[t0], bd_simplex(t0)), max(abs(v) for v in dw.values()), len(dw)


def dunce_hat(m=3):
    """三角形的三條邊照 a a a⁻¹ 粘（圖 5.11）：每邊分 m 段（標 a₀…a_{m−1}），內圈 3m 個新點、一個中心點；
    外圈與內圈之間是一圈長條，內圈做錐。外圈只沿著 a 粘，不會多粘別的邊。"""
    outer = list(range(m)) + list(range(m)) + [0] + [m - k for k in range(1, m)]
    N = 3 * m
    inner = list(range(m, m + N))
    c = m + N
    tris = []
    for k in range(N):
        o0, o1, i0, i1 = outer[k], outer[(k + 1) % N], inner[k], inner[(k + 1) % N]
        tris += [(o0, o1, i1), (o0, i1, i0), (i0, i1, c)]
    assert all(len(set(t)) == 3 for t in tris) and len({tuple(sorted(t)) for t in tris}) == len(tris)
    return closure(tris)


def mobius_center(n=3):
    """問題 9：中線是子複形的 Möbius 帶：上 t、中 m、下 b 三排各 n 點，第 n 欄粘回第 0 欄時上下對調。"""
    t = list(range(n)) + [2 * n]
    mm = list(range(n, 2 * n)) + [n]
    b = list(range(2 * n, 3 * n)) + [0]
    tris = []
    for i in range(n):
        tris += [(t[i], t[i + 1], mm[i]), (t[i + 1], mm[i], mm[i + 1]), (mm[i], mm[i + 1], b[i]), (mm[i + 1], b[i], b[i + 1])]
    K = closure(tris)
    return K, list(range(n, 2 * n))


def problem9(n=3):
    K, centre = mobius_center(n)
    assert BS.surface_report(K, boundary=True)[0]
    circ = BS.boundary_circles(K)
    assert len(circ) == 1 and len(circ[0]) == 2 * n
    z1 = cycle_of(circ[0])
    z = cycle_of(centre)
    signs = [s for s in (2, -2) if homologous(K, z1, scale(s, z))]
    return K, signs


def holed(K, k):
    """挖掉 k 個頂點互不相交的三角形（回溯找第一組）→ 有 k 個邊界圓的曲面。"""
    T = BS.tris(K)

    def dfs(start, used, out):
        if len(out) == k:
            return out
        for i in range(start, len(T)):
            if not set(T[i]) & used:
                r = dfs(i + 1, used | set(T[i]), out + [T[i]])
                if r:
                    return r
        return None
    out = dfs(0, set(), [])
    assert out is not None
    H = closure([t for t in BS.tris(K) if t not in out])
    assert BS.surface_report(H, boundary=True)[0] and len(BS.boundary_circles(H)) == k
    return H


def problem10(K):
    """三個洞的邊界圓 z₁、z₂、z₃：找 λ, μ ∈ {±1} 使 z₃ ~ λz₁ + μz₂。"""
    H = holed(K, 3)
    z = [cycle_of(c) for c in BS.boundary_circles(H)]
    sols = [(l, m) for l in (1, -1) for m in (1, -1) if homologous(H, z[2], add(scale(l, z[0]), scale(m, z[1])))]
    return H, sols


def cross_polytope(n):
    """∂(n+1 維正交多面體) ≅ Sⁿ：頂點 ±eᵢ（i < n + 1），每個坐標選一個號的頂點張成一個 n 單形。"""
    tops = [tuple(2 * i + s for i, s in enumerate(signs)) for signs in itertools.product((0, 1), repeat=n + 1)]
    return closure(tops), {2 * i + s: 2 * i + 1 - s for i in range(n + 1) for s in (0, 1)}


@functools.lru_cache(maxsize=None)
def projective(n):
    """Pⁿ = Sⁿ／對蹠：正交多面體重分一次再取商（問題 8；條件 (a)(b) 檢查過）。"""
    K, g = cross_polytope(n)
    K1, rel = BT.barycentric(K)
    g1 = BT.act_sd(K, g, rel)
    assert BT.prob28_ok(K1, g1) == (True, True)
    _, Q = BT.orbit_scheme(K1, g1)
    return frozenset(Q)


def betti(K):
    """有理係數的 Betti 數（numpy 秩；大複形用，不含撓）。"""
    fv = f_vector(K)
    rk = {}
    for q in range(1, len(fv)):
        M = np.array(BT.boundary_matrix(K, q), dtype=float)
        rk[q] = int(np.linalg.matrix_rank(M)) if M.size else 0
    return [fv[q] - rk.get(q, 0) - rk.get(q + 1, 0) for q in range(len(fv))]


def two_tetra():
    """問題 11(b)：兩個空心四面體沿一條邊粘。"""
    return BT.TETRA | closure([(0, 1, 4), (0, 1, 5), (0, 4, 5), (1, 4, 5)])


# =============================================================================
# 三、單純映射與鏈映射
# =============================================================================
def chain_map(s, c):
    """單純映射 s（頂點 → 頂點）誘導的 s_q。"""
    return add(*[scale(v, chain((1, tuple(s[x] for x in k)))) for k, v in c.items()]) if c else {}


def lemma84_ok(K, s):
    return all(bd(chain_map(s, {k: 1})) == chain_map(s, bd({k: 1})) for k in K)


HEX = closure([(i, (i + 1) % 6) for i in range(6)])
TRI3 = closure([(0, 1), (1, 2), (0, 2)])
HEX_TO_TRI = {i: i % 3 for i in range(6)}                            # z ↦ z²（第 6 章 circle_star_m(2) 的頂點對應）


def degree_examples():
    """(圓 z ↦ z²：s(六邊形的圈) = 2 × 三角形的圈, 八面體對蹠：s(基本圈) = −基本圈)。"""
    hz = cycle_of(list(range(6)))
    tz = cycle_of([0, 1, 2])
    d2 = chain_map(HEX_TO_TRI, hz) == scale(2, tz)
    F = fundamental_cycle(BT.OCTA)
    anti = chain_map(BT.ANTIPODE, F) == scale(-1, F)
    return d2, anti


# =============================================================================
# 四、星形重分
# =============================================================================
def stellar(K, A, v):
    """K'：不含 A 的單形不動；A < B 的 B 換成錐 v * (B 邊界上不含 A 的單形)。"""
    A = tuple(sorted(A))
    sA = set(A)
    out = {s for s in K if not sA <= set(s)}
    for B in K:
        if sA <= set(B):
            for r in range(1, len(B)):
                for f in itertools.combinations(B, r):
                    if not sA <= set(f):
                        out.add(tuple(sorted(f + (v,))))
    out.add((v,))
    return out


def chi_map(A, v, c):
    """重分鏈映射 χ：σ 含 A 時把 σ 寫成 (v₀…v_k = A 的頂點, 其餘)，χ(σ) = Σ(−1)ⁱ(v, v₀…v̂ᵢ…v_k, 其餘)；否則 χ(σ) = σ。"""
    A = tuple(sorted(A))
    out = []
    for key, coef in c.items():
        if not set(A) <= set(key):
            out.append({key: coef})
            continue
        rest = tuple(x for x in key if x not in A)
        sgn = perm_sign(list(A + rest)) * perm_sign(list(key))          # (A, rest) 相對於排序的正負號
        terms = [((-1) ** i * sgn * coef, (v,) + A[:i] + A[i + 1:] + rest) for i in range(len(A))]
        out.append(chain(*terms))
    return add(*out) if out else {}


def theta_map(K1, A, v):
    """θ：K' → K，v ↦ A 的第一個頂點，其他不動。"""
    s = {x: x for x in BS.verts(K1)}
    s[v] = tuple(sorted(A))[0]
    return s


def stellar_checks(K, A, v=None):
    """回傳 (χ 是鏈映射, θχ = 1, 同調相同, χ 相同)。"""
    v = max(BS.verts(K)) + 1 if v is None else v
    K1 = stellar(K, A, v)
    chain_ok = all(bd(chi_map(A, v, {k: 1})) == chi_map(A, v, bd({k: 1})) for k in K)
    th = theta_map(K1, A, v)
    inv_ok = all(chain_map(th, chi_map(A, v, {k: 1})) == {k: 1} for k in K)
    return chain_ok, inv_ok, homology(K1) == homology(K), euler(K1) == euler(K)


def _relabel(K):
    lab = {x: i for i, x in enumerate(sorted({x for s in K for x in s}, key=str))}
    return {tuple(sorted(lab[x] for x in s)) for s in K}


def bary_by_stellar(K):
    """依維數由大到小，把 K 的每個單形都做一次星形重分 → 重心重分（f 向量相同）。"""
    cur = {tuple(map(str, s)) for s in K}
    orig = sorted(K, key=lambda s: -len(s))
    for A in orig:
        if len(A) == 1:
            continue
        cur = stellar(cur, tuple(map(str, A)), "b" + "".join(map(str, A)))
    return cur


FIG88 = dict(A=(0, 1), v=3)                                         # p. 187 圖 8.8：把邊 (v₀, v₁) 星形重分（重心 v 編號 3）


def fig88():
    """χ(v₀, v₁, v₂) = (v, v₁, v₂) − (v, v₀, v₂)；∂χ = χ∂。"""
    c = chi_map((0, 1), 3, {(0, 1, 2): 1})
    lhs = bd(c)
    rhs = chi_map((0, 1), 3, bd({(0, 1, 2): 1}))
    return c, lhs == rhs


# =============================================================================
# 五、不變性：鏈同倫
# =============================================================================
def chain_homotopy(K, L, s, t):
    """接近的單純映射 s, t：K → L（每個 σ 的 s(σ) ∪ t(σ) 是 L 的單形 = carrier）。
    依維數歸納：d(σ) = carrier 頂點 w 上的錐 (w, t(σ) − s(σ) − d∂σ)（問題 26–28）。"""
    Ls = set(L)
    d = {}
    for key in sorted(K, key=len):
        car = tuple(sorted({s[x] for x in key} | {t[x] for x in key}))
        assert car in Ls, ("不接近", key)
        rhs = sub(sub(chain_map(t, {key: 1}), chain_map(s, {key: 1})), add(*[scale(v, d[k]) for k, v in bd({key: 1}).items()]) if len(key) > 1 else {})
        c = cone_d(car[0], rhs)
        assert bd(c) == rhs
        assert all(set(k) <= set(car) for k in c)                  # d(σ) 落在 carrier 裡
        d[key] = c
    return d


def chain_homotopy_ok(K, L, s, t):
    d = chain_homotopy(K, L, s, t)
    for key in K:
        dbd = add(*[scale(v, d[k]) for k, v in bd({key: 1}).items()]) if len(key) > 1 else {}
        if add(bd(d[key]), dbd) != sub(chain_map(t, {key: 1}), chain_map(s, {key: 1})):
            return False
    return True


def close_pair(K):
    """K¹ → K 的兩個單純逼近（恆等映射）：重心 Â ↦ A 的最小／最大頂點。"""
    K1, lab = BS.sd(K)
    inv = {i: f for f, i in lab.items()}
    s = {i: min(inv[i]) for i in inv}
    t = {i: max(inv[i]) for i in inv}
    return K1, lab, s, t


def sd_chain(lab, c):
    """1 鏈的重分：(a, b) ↦ (a, ab) + (ab, b)（用 K¹ 的編號）。"""
    out = []
    for (a, b), v in c.items():
        A, B, E = lab[frozenset([a])], lab[frozenset([b])], lab[frozenset([a, b])]
        out.append(scale(v, chain((1, (A, E)), (1, (E, B)))))
    return add(*out)


# =============================================================================
# 六、自我測試與 Sage 對照
# =============================================================================
TORUS_Z1 = cycle_of([0, 1, 2])          # 水平（緯向）
TORUS_Z2 = cycle_of([0, 3, 6])          # 直（經向）
TORUS_ZD = cycle_of([0, 4, 8])          # 對角（圖 8.4）
TORUS_ROW1 = cycle_of([3, 4, 5])        # 和 z₁ 平行的另一圈（圖 8.3 的管子）


@functools.lru_cache(maxsize=None)
def _named():
    d = {"FIG85": FIG85, "DUNCE": dunce_hat(3), "MOB_C": mobius_center(3)[0], "T3H": holed(BT.TORUS9, 3), "K3H": holed(BT.KLEIN9, 3),
         "TWO_TET": two_tetra(), "P1": projective(1), "P2": projective(2), "P3": projective(3), "BOUQ3": BT.bouquet(3)}
    for k in (1, 2, 3, 4):
        d[f"S2_{k}holes"] = holed(BS.sd(BT.TETRA)[0], k)
    d["H2_2"] = holed(BS.H_complex(2), 2)
    d["M2_1"] = holed(BS.M_complex(2), 1)
    return {k: frozenset(v) for k, v in d.items()}


def named():
    return {k: set(v) for k, v in _named().items()}


EXPECT = {"FIG85": [[0], [0], []], "DUNCE": [[0], [], []], "MOB_C": [[0], [0], []], "T3H": [[0], [0, 0, 0, 0], []],
          "K3H": [[0], [0, 0, 0, 0], []], "TWO_TET": [[0], [], [0, 0]], "P1": [[0], [0]], "P2": [[0], [2], []],
          "BOUQ3": [[0], [0, 0, 0]], "S2_1holes": [[0], [], []], "S2_2holes": [[0], [0], []], "S2_3holes": [[0], [0, 0], []],
          "S2_4holes": [[0], [0, 0, 0], []], "H2_2": [[0], [0] * 5, []], "M2_1": [[0], [0, 0], []]}
HOMOLOGOUS_TESTS = {}


def homologous_tests():
    """Sage 對照用：(複形, z, 預期是不是邊界)。"""
    K = BT.TORUS9
    t = {"diag": (K, sub(add(TORUS_Z1, TORUS_Z2), TORUS_ZD), True), "row": (K, sub(TORUS_Z1, TORUS_ROW1), True),
         "z1": (K, TORUS_Z1, False), "2z1": (K, scale(2, TORUS_Z1), False), "z1mz2": (K, sub(TORUS_Z1, TORUS_Z2), False)}
    Km, centre = mobius_center(3)
    z1 = cycle_of(BS.boundary_circles(Km)[0])
    zc = cycle_of(centre)
    t["mob2"] = (Km, sub(z1, scale(2, zc)), True) if homologous(Km, z1, scale(2, zc)) else (Km, add(z1, scale(2, zc)), True)
    t["mob1"] = (Km, sub(z1, zc), False)
    P2 = projective(2)
    t["p2gen"] = (P2, cycle_of(_p2_loop(P2)), False)
    t["p2gen2"] = (P2, scale(2, cycle_of(_p2_loop(P2))), True)
    return t


def _p2_loop(P2):
    """P² 裡一個不可縮的圈：G(K, L) 的生成元中，交換化後階 2 的那一個所對應的邊路徑（從極大樹走）。"""
    for c in BS.fundamental_cycles(P2):
        z = cycle_of(c)
        if is_boundary(P2, z) is None and is_boundary(P2, scale(2, z)) is not None:
            return c
    raise AssertionError


def check():
    # 一、鏈與邊界
    for K in (BT.TETRA, BT.TORUS9, BT.OCTA, BT.simplex_boundary(3), BT.closure([tuple(range(5))])):
        assert all(bd(bd({k: 1})) == {} for k in K)                              # 引理 8.1
    assert chain((1, (0, 1, 2))) == chain((1, (1, 2, 0))) == scale(-1, chain((1, (1, 0, 2))))
    assert bd(chain((1, ("u", "v", "w")))) == chain((1, ("v", "w")), (1, ("w", "u")), (1, ("u", "v")))
    d82, B = fig82()
    assert d82 == B and bd(B) == {} and bd(cycle_of(list("uvwxy"))) == {}
    D, U, V = smith_full([[2, 4], [6, 8]])
    assert _matmul(_matmul(U, [[2, 4], [6, 8]]), V) == D and (D[0][0], D[1][1]) == (2, 4)
    # 圖 8.3、8.4：環面
    K = BT.TORUS9
    assert bd(TORUS_Z1) == bd(TORUS_Z2) == bd(TORUS_ZD) == {}
    assert homologous(K, TORUS_ZD, add(TORUS_Z1, TORUS_Z2))                   # 對角 ~ z₁ + z₂
    assert homologous(K, TORUS_Z1, TORUS_ROW1)
    assert not homologous(K, TORUS_Z1, TORUS_Z2) and is_boundary(K, TORUS_Z1) is None and is_boundary(K, scale(2, TORUS_Z1)) is None
    half = is_boundary(K, sub(add(TORUS_Z1, TORUS_Z2), TORUS_ZD))
    assert half is not None and len(half) == 9 and set(abs(v) for v in half.values()) == {1}   # 「半個環面」：9 個三角形
    # 二、例子
    assert homology(FIG85) == [[0], [0], []] and cycle_rank(FIG85) == 2
    z1 = cycle_of([1, 2, 4])
    z2 = cycle_of([2, 3, 4])
    assert bd(chain((1, (2, 3, 4)))) == z2 and is_boundary(FIG85, z2) is not None and is_boundary(FIG85, z1) is None
    assert add(z1, z2) == cycle_of([1, 2, 3, 4])                              # z₃ = z₁ + z₂
    two = BT.TETRA | closure([(10, 11), (11, 12), (10, 12)])
    assert homology(two)[0] == [0, 0] and len(BS.components(two)) == 2         # 定理 8.2
    F = fundamental_cycle(K)
    assert bd(F) == {} and len(F) == 18
    assert homology(K)[2] == [0] and homology(holed(K, 1))[2] == [] and homology(BT.KLEIN9)[2] == []
    assert cone_identity_ok(BT.TORUS9, 99) and cone_identity_ok(BT.TETRA, 99)  # 例 4
    C = BT.cone(BT.TORUS9, 99)
    assert is_boundary(C, TORUS_Z1) == cone_d(99, TORUS_Z1) or bd(cone_d(99, TORUS_Z1)) == TORUS_Z1
    assert homology(C) == [[0], [], [], []]                                     # 問題 7
    for n in range(5):                                                           # 例 5、定理 8.12
        h = homology(BT.simplex_boundary(n))
        assert h == [([0, 0] if n == 0 else [0])] + [[] for _ in range(1, n)] + ([[0]] if n > 0 else [])
    for KK in (BT.TORUS9, BT.KLEIN9, BT.p2_from_mobius(), BT.double_torus(), dunce_hat(3), BT.bouquet(3), FIG85):
        ab, h1 = ab_vs_H1(KK)
        assert ab == h1                                                          # 定理 8.3
    assert mobius_problem3()[0] == 10 and len(mobius_problem3()[1]) == 1 and mobius_problem3()[2] == 0
    p4, wrong_ok, mx, nE = torus_problem4_5()
    assert p4 == (True, [2], 27) and wrong_ok and mx == 2 and nE == 3
    assert problem9(3)[1] in ([2], [-2])
    _, s10 = problem10(BT.TORUS9)
    assert len(s10) == 1
    _, s10k = problem10(BT.KLEIN9)
    assert s10k == []
    for k, KK in named().items():
        if k in EXPECT:
            assert homology(KK) == EXPECT[k], (k, homology(KK))
    assert betti(projective(3)) == [1, 0, 0, 1] and betti(projective(2)) == [1, 0, 0] and betti(projective(1)) == [1, 1]   # 問題 19
    for p, r in ((1, 1), (1, 2), (2, 2)):                                        # 問題 17
        assert betti(holed(BS.H_complex(p), r)) == [1, 2 * p + r - 1, 0]
    for q, s in ((1, 1), (2, 1), (3, 2)):                                        # 問題 18
        assert betti(holed(BS.M_complex(q), s)) == [1, q + s - 1, 0]
    for k, KK in BS.named().items():                                             # 定理 8.15
        assert (homology(KK)[2] == [0]) == BS.orientable(KK), k
    # 三、單純映射
    assert all(lemma84_ok(KK, s) for KK, s in ((HEX, HEX_TO_TRI), (BT.OCTA, BT.ANTIPODE)))
    assert degree_examples() == (True, True)
    # 四、星形重分
    tri = closure([(0, 1, 2)])
    assert f_vector(stellar(tri, (0, 1, 2), 3)) == [4, 6, 3] and f_vector(stellar(tri, (0, 1), 3)) == [4, 5, 2]
    c88, ok88 = fig88()
    assert ok88 and c88 == chain((1, (3, 1, 2)), (-1, (3, 0, 2)))
    for KK, A in ((BT.TORUS9, (0, 1, 4)), (BT.TORUS9, (0, 1)), (BT.TETRA, (0, 1, 2)), (BT.closure([(0, 1, 2, 3)]), (0, 1, 2, 3)), (BT.p2_from_mobius(), (0, 1))):
        assert stellar_checks(KK, A) == (True, True, True, True)
    for KK in (tri, BT.TETRA, BT.closure([(0, 1, 2, 3)]), BT.TORUS9):
        assert f_vector(bary_by_stellar(KK)) == f_vector(BS.sd(KK)[0])
    # 五、鏈同倫
    K1, lab, s, t = close_pair(BT.TORUS9)
    assert chain_homotopy_ok(K1, BT.TORUS9, s, t)
    zz = sd_chain(lab, TORUS_Z1)
    assert bd(zz) == {} and chain_map(s, zz) == TORUS_Z1 == chain_map(t, zz)
    zd = sd_chain(lab, TORUS_ZD)
    assert homologous(BT.TORUS9, chain_map(s, zd), chain_map(t, zd))
    K1t, _, st, tt = close_pair(BT.TETRA)
    assert chain_homotopy_ok(K1t, BT.TETRA, st, tt)
    # 六、Sage
    sj = SAGE_DIR / "basic_homol_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        for k, KK in named().items():
            if k != "P3":                                                     # P³（192 個四面體）的純 Python Smith 太慢：只比 Sage
                assert [sorted(v) for v in S["homology"][k]] == homology(KK), k
        assert [sorted(v) for v in S["homology"]["P3"]] == [[0], [2], [], [0]]                        # 問題 19：n = 3 奇數 ⇒ H₃ = ℤ
        assert S["pi1_ab"]["DUNCE"] == [] and S["pi1_trivial"]["DUNCE"]
        for k, (KK, z, exp) in homologous_tests().items():
            assert S["solvable"][k] == exp, k
        assert S["stellar_f"] == {"tri_face": [4, 6, 3], "tri_edge": [4, 5, 2], "torus_tri": [10, 30, 20], "tet": [5, 10, 10, 4]}
        assert S["sd_homology_same"]
    return sj.exists()


def sage_input():
    d = {"complexes": {k: [list(s) for s in BS.facets(K)] for k, K in named().items()}, "solve": {}}
    for k, (K, z, exp) in homologous_tests().items():
        q = len(next(iter(z))) - 1
        rows = BT.by_dim(K)[q]
        d["solve"][k] = dict(A=BT.boundary_matrix(K, q + 1), b=[z.get(r, 0) for r in rows])
    d["stellar"] = {"tri": [[0, 1, 2]], "torus": [list(s) for s in BS.facets(BT.TORUS9)], "tet": [[0, 1, 2, 3]]}
    (SAGE_DIR / "basic_homol_input.json").write_text(json.dumps(d), encoding="utf-8")


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_homol_input.json")
    sage = check()
    print("bt_homol：鏈與邊界、同調群的例子、單純映射、星形重分、鏈同倫全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_homol_sage.json）"))
