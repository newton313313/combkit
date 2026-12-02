"""
basic_tri.py（由 armstrong_bt 的 codes\\utils\\bt_tri.py 同步）—— Armstrong《Basic Topology》第 6 章 Triangulations 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BT：from utils import basic_tri as BT。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。單純複形一律用「頂點編號的 tuple 的集合」表示（只給極大單形，closure 補齊所有面）。

一、單純複形（§6.1）
    closure(facets)、f_vector(K)、euler(K)、is_surface(K)（每條邊在 1 或 2 個三角形裡、每點的 link 是一條路徑或圈）、boundary_edges(K)
    TETRA（四面體表面 = S²）、MOBIUS（5 個方格的長條粘成 Möbius 帶，10 點）、TORUS9 / KLEIN9（3 × 3 格子，9 點 27 邊 18 面）、CYL
    BAD_TORUS1：只用一個正方形加一條對角線「粘成環面」——不是單純複形（同一組頂點出現兩次）
    cone(K, apex)、p2_from_mobius()（Möbius ∪ 邊界的錐 = P²）、double_torus()（兩個 TORUS9 挖掉一個三角形粘起來，15 點）
    homology(K)：自己的整數 Smith 標準形（Sage 對照）
二、重心重分（§6.2）
    barycentric(K)：頂點 = 單形（以 frozenset 表示）、單形 = 由小到大的鏈；sd_counts(n, m)；mesh_triangle(m)（正三角形，邊長 1）與界 (2/3)^m
三、單純逼近（§6.3）
    EX68：K 的頂點 0, 1/3, 1、L 的頂點 0, 2/3, 1、f(x) = x²（p. 129）；approx_count(m)：Kᵐ → L 的單純逼近有幾個（0、0、32；不遞減的 6 個）
    circle_star_m(deg)：圓（三角形邊界）上 z ↦ z^deg 要重分幾次才滿足星形條件 f(star(u)) ⊂ star(v)
四、邊群（§6.4）
    maximal_tree(K, root)、presentation(K, L_edges)：G(K, L) 的生成元（K − L 的邊，i < j）與關係（每個三角形 g_ij g_jk = g_ik）
    abelianize(gens, rels)：交換化的不變量（Smith 標準形）；BOUQUET(n)（n 個三角形共用一點 → 自由群 n 個生成元）
五、軌道空間的三角剖分（§6.5）
    OCTA：正八面體（6 點、8 面）；ANTIPODE；orbit_scheme(K, g)：K/G 的頂點方案；prob28_ok(K, g)：問題 28 的條件 (a)(b)
    moment_curve(k, m)：問題 25 的點 (i, i², …, i^{2m+1})，任 2m + 2 個都在一般位置（行列式 ≠ 0）
六、無限複形（§6.6）
    aerial_count(n)：宇宙電視天線（F₂ 的 Cayley 樹）裡字長 ≤ n 的頂點數 1 + 2(3ⁿ − 1)；schreier_rank(k)：F₂ 的指數 k 子群的秩 k + 1（Nielsen–Schreier）
    line_circles_rank(N)：實數線在每個整數掛一個圓（只取 N 個）→ π₁ 自由，N 個生成元
七、Sage 對照：check() 讀 sage_check/bt_tri_sage.json（先 python utils/bt_tri.py --sage-input，再在 sage_check\\ 裡 sage_run.bat bt_tri_sage.py）
"""
import itertools
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"


# =============================================================================
# 一、單純複形
# =============================================================================
def closure(facets):
    K = set()
    for f in facets:
        f = tuple(sorted(f))
        for r in range(1, len(f) + 1):
            K.update(itertools.combinations(f, r))
    return K


def by_dim(K):
    d = {}
    for s in K:
        d.setdefault(len(s) - 1, []).append(s)
    return {k: sorted(v) for k, v in sorted(d.items())}


def f_vector(K):
    d = by_dim(K)
    return [len(d.get(k, [])) for k in range(max(d) + 1)]


def euler(K):
    return sum((-1) ** k * n for k, n in enumerate(f_vector(K)))


def facets_of(K):
    return sorted(s for s in K if not any(set(s) < set(t) for t in K if len(t) == len(s) + 1))


def boundary_edges(K):
    tri = [s for s in K if len(s) == 3]
    cnt = {}
    for t in tri:
        for e in itertools.combinations(t, 2):
            cnt[e] = cnt.get(e, 0) + 1
    return sorted(e for e, c in cnt.items() if c == 1)


def is_surface(K):
    """每條邊在 1 或 2 個三角形裡；每點的 link（對面的邊）是一條路徑或一個圈。"""
    tri = [s for s in K if len(s) == 3]
    cnt = {}
    for t in tri:
        for e in itertools.combinations(t, 2):
            cnt[e] = cnt.get(e, 0) + 1
    if any(c > 2 for c in cnt.values()) or any(e not in cnt for e in K if len(e) == 2):
        return False
    for v in {x for s in K for x in s}:
        link = [tuple(x for x in t if x != v) for t in tri if v in t]
        deg = {}
        for a, b in link:
            deg[a] = deg.get(a, 0) + 1
            deg[b] = deg.get(b, 0) + 1
        if any(x > 2 for x in deg.values()):
            return False
        adj = {}                                                      # link 連通
        for a, b in link:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        seen, stack = set(), [next(iter(adj))]
        while stack:
            x = stack.pop()
            if x not in seen:
                seen.add(x)
                stack += adj[x]
        if seen != set(adj):
            return False
    return True


TETRA = closure([(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])


def strip_complex(n=5, twist=True):
    """n 個方格的長條（上排 a₀…a_n、下排 b₀…b_n，每格一條對角線）；最後一欄粘回第一欄（twist 時上下對調）。"""
    a = list(range(n)) + [None]
    b = list(range(n, 2 * n)) + [None]
    a[n], b[n] = (b[0], a[0]) if twist else (a[0], b[0])
    tris = []
    for i in range(n):
        tris += [(a[i], a[i + 1], b[i]), (a[i + 1], b[i], b[i + 1])]
    return closure(tris)


MOBIUS = strip_complex(5, True)
CYL = strip_complex(5, False)


def grid_surface(twist=False, n=3):
    """n × n 格子（每格一條對角線），左右粘、上下粘（twist 時上下粘反向）→ 環面或 Klein 瓶。"""
    def v(i, j):
        i %= n
        if j == n:
            j, i = 0, ((n - i) % n if twist else i)
        return i + n * (j % n)
    tris = []
    for i in range(n):
        for j in range(n):
            tris += [(v(i, j), v(i + 1, j), v(i + 1, j + 1)), (v(i, j), v(i, j + 1), v(i + 1, j + 1))]
    return closure(tris)


TORUS9 = grid_surface(False)
KLEIN9 = grid_surface(True)
BAD_TORUS1_TRIS = [(0, 0, 0), (0, 0, 0)]                              # 一個正方形、四角都是同一點：兩個三角形的頂點組相同 ⇒ 不是單純複形


def cone(K, apex):
    return K | {tuple(sorted(s + (apex,))) for s in K} | {(apex,)}


def p2_from_mobius():
    L = closure(boundary_edges(MOBIUS))
    return MOBIUS | cone(L, 100)


def double_torus():
    """兩個 TORUS9：第二個的頂點 +9；把第二個的三角形 (9, 10, 13) 粘到第一個的 (0, 1, 4)，再把兩個三角形都拿掉。"""
    A = facets_of(TORUS9)
    B = [tuple(x + 9 for x in t) for t in facets_of(TORUS9)]
    ta, tb = (0, 1, 4), (9, 10, 13)
    assert ta in A and tb in B
    ren = {9: 0, 10: 1, 13: 4}
    B2 = [tuple(sorted(ren.get(x, x) for x in t)) for t in B if t != tb]
    return closure([t for t in A if t != ta] + B2)


def _smith(M):
    A = [row[:] for row in M]
    m, n = len(A), (len(A[0]) if A else 0)
    diag, t = [], 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        while True:
            i, j = piv
            A[t], A[i] = A[i], A[t]
            for row in A:
                row[t], row[j] = row[j], row[t]
            p = A[t][t]
            for i in range(t + 1, m):
                q = A[i][t] // p
                if q:
                    A[i] = [x - q * y for x, y in zip(A[i], A[t])]
            for j in range(t + 1, n):
                q = A[t][j] // p
                if q:
                    for row in A:
                        row[j] -= q * row[t]
            rest = [(i, t) for i in range(t + 1, m) if A[i][t]] + [(t, j) for j in range(t + 1, n) if A[t][j]]
            if rest:
                piv = min(rest, key=lambda ij: abs(A[ij[0]][ij[1]]))
                continue
            bad = next(((i, j) for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % p), None)
            if bad:
                A[t] = [x + y for x, y in zip(A[t], A[bad[0]])]
                piv = (t, t)
                continue
            break
        diag.append(abs(A[t][t]))
        t += 1
    return diag


def boundary_matrix(K, k):
    d = by_dim(K)
    rows = {s: i for i, s in enumerate(d.get(k - 1, []))}
    M = [[0] * len(d.get(k, [])) for _ in rows]
    for j, s in enumerate(d.get(k, [])):
        for i in range(len(s)):
            M[rows[s[:i] + s[i + 1:]]][j] += (-1) ** i
    return M


def homology(K):
    """每一維的不變量（Sage 的寫法：0 = ℤ，d > 1 = ℤ/d；排序過）。"""
    fv = f_vector(K)
    sn = {k: _smith(boundary_matrix(K, k)) for k in range(1, len(fv))}
    out = []
    for k in range(len(fv)):
        rk, rk1 = len(sn.get(k, [])), len(sn.get(k + 1, []))
        out.append(sorted([x for x in sn.get(k + 1, []) if x > 1] + [0] * (fv[k] - rk - rk1)))
    return out


# =============================================================================
# 二、重心重分
# =============================================================================
def barycentric(K):
    """K¹：頂點是 K 的單形（frozenset），單形是嚴格遞增的鏈 A₀ < A₁ < … < A_k。"""
    simp = [frozenset(s) for s in K]
    out = set()
    for top in simp:
        faces = [f for f in simp if f <= top]
        for r in range(1, len(top) + 1):
            for chain in itertools.combinations(sorted(faces, key=len), r):
                if all(chain[i] < chain[i + 1] for i in range(len(chain) - 1)):
                    out.add(tuple(sorted(chain, key=lambda f: (len(f), sorted(map(str, f))))))
    relabel = {}
    for ch in out:
        for f in ch:
            relabel.setdefault(f, len(relabel))
    return {tuple(sorted(relabel[f] for f in ch)) for ch in out}, relabel


def sd_counts(n, m):
    """n 維單形（含所有面）做 m 次重心重分後的 f 向量。"""
    K = closure([tuple(range(n + 1))])
    for _ in range(m):
        K, _ = barycentric(K)
    return f_vector(K)


TRI_PTS = {0: np.array([0.0, 0.0]), 1: np.array([1.0, 0.0]), 2: np.array([0.5, math.sqrt(3) / 2])}


def sd_geometric(m):
    """正三角形（邊長 1）做 m 次重心重分：回傳 (三角形列表（座標）, mesh)。"""
    tris = [(TRI_PTS[0], TRI_PTS[1], TRI_PTS[2])]
    for _ in range(m):
        new = []
        for a, b, c in tris:
            g = (a + b + c) / 3
            mids = {(0, 1): (a + b) / 2, (1, 2): (b + c) / 2, (0, 2): (a + c) / 2}
            P = [a, b, c]
            for i, j in mids:
                for v in (i, j):
                    new.append((P[v], mids[(i, j)], g))
        tris = new
    mesh = max(max(np.linalg.norm(p - q) for p, q in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))) for t in tris)
    return tris, mesh


# =============================================================================
# 三、單純逼近
# =============================================================================
EX68 = dict(K=[Fr(0), Fr(1, 3), Fr(1)], L=[Fr(0), Fr(2, 3), Fr(1)], f=lambda x: x * x)


def subdivide_1d(vs, m):
    for _ in range(m):
        vs = sorted(set(vs) | {(vs[i] + vs[i + 1]) / 2 for i in range(len(vs) - 1)})
    return vs


def _carrier(L, y):
    """y 在 L（排序過的頂點）裡的 carrier（閉單形）：頂點就是 [y, y]，否則包含它的那一段。"""
    if y in L:
        return (y, y)
    for a, b in zip(L, L[1:]):
        if a < y < b:
            return (a, b)
    raise ValueError(y)


def approx_ok(Kv, s, L, f, samples=60):
    """s：Kv 的頂點 → L 的頂點；檢查單純（相鄰頂點的像相鄰或相同）且 s(x) ∈ carrier(f(x))（每段取樣＋f 的像碰到 L 頂點的點）。"""
    adj = set(zip(L, L[1:])) | {(b, a) for a, b in zip(L, L[1:])}
    for (x0, x1), (y0, y1) in zip(zip(Kv, Kv[1:]), zip(s, s[1:])):
        if y0 != y1 and (y0, y1) not in adj:
            return False
        pts = [x0 + (x1 - x0) * Fr(k, samples) for k in range(samples + 1)]
        for v in L:                                                   # f(x) = v 的點（f = x² 單調）
            r = math.sqrt(float(v))
            if float(x0) < r < float(x1):
                pts.append(Fr(r).limit_denominator(10 ** 12))
        for x in pts:
            t = (x - x0) / (x1 - x0)
            sx = y0 + (y1 - y0) * t
            fx = f(x)
            a, b = _carrier(L, fx) if fx in L else _carrier(L, fx)
            if fx in L:
                if abs(float(sx - fx)) > 1e-9:
                    return False
            elif not (a <= sx <= b):
                return False
    return True


def approx_list(m, monotone=False):
    """Kᵐ → L 的所有單純逼近（頂點對應）；monotone=True 只留不遞減的（K² 上：全部 32 個，其中不遞減的 6 個）。"""
    Kv = subdivide_1d(EX68["K"], m)
    L = EX68["L"]
    sols = []
    for s in itertools.product(L, repeat=len(Kv)):
        if s[0] == 0 and s[-1] == 1 and (not monotone or list(s) == sorted(s)) and approx_ok(Kv, s, L, EX68["f"]):
            sols.append(s)
    return Kv, sols


def approx_count(m, monotone=False):
    return len(approx_list(m, monotone)[1])


def ex68_witness():
    """K 本身（不重分）：s(0) = 0、s(1) = 1、s(1/3) 被逼成 2/3；書上的破綻（p. 129）：x = 1/2 時 f = 1/4 的 carrier 是 [0, 2/3]，但 s(1/2) = 3/4。"""
    s13 = Fr(2, 3)
    x = Fr(1, 2)
    sx = s13 + (1 - s13) * (x - Fr(1, 3)) / (1 - Fr(1, 3))
    return s13, x, sx, _carrier(EX68["L"], EX68["f"](x))


def circle_star_m(deg=2, nK=3, nL=3, max_m=6):
    """圓 = 正 nK 邊形（頂點在 k/nK 圈）；L 同理 nL。f(θ) = deg·θ。找最小的 m 使得 Kᵐ 的每個頂點 u 都有 L 的頂點 v，
    f(star(u)) ⊂ star(v)（星形 = 以頂點為中心、半徑一格的開弧）。回傳 (m, 頂點對應)。"""
    for m in range(max_m + 1):
        N = nK * 2 ** m
        ok, smap = True, {}
        for k in range(N):
            u = Fr(k, N)
            c, r = (deg * u) % 1, Fr(abs(deg), N)                     # 像是開弧 (c − r, c + r)
            found = None
            for j in range(nL):
                v = Fr(j, nL)
                dist = min((c - v) % 1, (v - c) % 1)
                if dist + r <= Fr(1, nL):                             # 開弧包含：端點可以相等
                    found = j
                    break
            if found is None:
                ok = False
                break
            smap[k] = found
        if ok:
            return m, smap
    return None, None


# =============================================================================
# 四、邊群 G(K, L)
# =============================================================================
def maximal_tree(K, root=None):
    edges = sorted(s for s in K if len(s) == 2)
    verts = sorted({s[0] for s in K if len(s) == 1})
    root = verts[0] if root is None else root
    seen, tree, frontier = {root}, [], [root]
    while frontier:
        nxt = []
        for x in frontier:
            for a, b in edges:
                y = b if a == x else (a if b == x else None)
                if y is not None and y not in seen:
                    seen.add(y)
                    tree.append((min(x, y), max(x, y)))
                    nxt.append(y)
        frontier = nxt
    assert seen == set(verts), "不連通"
    return sorted(tree)


def presentation(K, L_edges=None):
    """G(K, L)：生成元 = K − L 的邊 (i, j)、i < j；關係 = K 的每個三角形 (i, j, k)：g_ij g_jk g_ik⁻¹ = 1（L 的邊當成 1）。"""
    L_edges = set(maximal_tree(K) if L_edges is None else L_edges)
    gens = [e for e in sorted(s for s in K if len(s) == 2) if e not in L_edges]
    rels = []
    for i, j, k in sorted(s for s in K if len(s) == 3):
        word = [((i, j), 1), ((j, k), 1), ((i, k), -1)]
        rels.append([(g, e) for g, e in word if g not in L_edges])
    return gens, rels


def abelianize(gens, rels):
    idx = {g: n for n, g in enumerate(gens)}
    M = [[0] * len(gens) for _ in rels]
    for r, rel in enumerate(rels):
        for g, e in rel:
            M[r][idx[g]] += e
    sn = _smith(M) if rels else []
    return sorted([d for d in sn if d > 1] + [0] * (len(gens) - len(sn)))


def bouquet(n):
    """n 個三角形共用頂點 0（圖 6.13）。"""
    return closure([(0, 2 * i + 1) for i in range(n)] + [(0, 2 * i + 2) for i in range(n)] + [(2 * i + 1, 2 * i + 2) for i in range(n)])


def simplex_boundary(n):
    return closure(itertools.combinations(range(n + 2), n + 1))


# =============================================================================
# 五、軌道空間的三角剖分
# =============================================================================
OCTA_PTS = {0: (1, 0, 0), 1: (-1, 0, 0), 2: (0, 1, 0), 3: (0, -1, 0), 4: (0, 0, 1), 5: (0, 0, -1)}
OCTA = closure([(a, b, c) for a in (0, 1) for b in (2, 3) for c in (4, 5)])
ANTIPODE = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4}


def act_sd(K, g, relabel):
    """把頂點上的作用 g 推到重心重分：K¹ 的頂點是 K 的單形（frozenset），g 作用在每個元素上。"""
    inv = {v: f for f, v in relabel.items()}
    return {v: relabel[frozenset(g[x] for x in inv[v])] for v in inv}


def orbit_scheme(K, g):
    """G = {1, g}：頂點的軌道（取最小代表）、K/G 的單形（頂點換成軌道後的集合）。"""
    orb = {v: min(v, g[v]) for v in {s[0] for s in K if len(s) == 1}}
    S = {tuple(sorted({orb[x] for x in s})) for s in K}
    return orb, closure(facets_of(S)) if S else S


def prob28_ok(K, g):
    """(a) 1 單形的兩個頂點不在同一軌道；(b) 若 v₀…v_k a、v₀…v_k b 都是單形且 a、b 同一軌道，則有 h ∈ G 固定 vᵢ 且 h(a) = b。"""
    edges = [s for s in K if len(s) == 2]
    a_ok = all(g[x] != y for x, y in edges)
    b_ok = True
    simp = set(K)
    for s in K:
        for a in s:
            base = tuple(x for x in s if x != a)
            b = g[a]
            t = tuple(sorted(base + (b,)))
            if b not in base and t in simp and b != a:
                if not all(g[x] == x for x in base):                  # 只有 h = g 能把 a 送到 b，g 必須固定 base
                    b_ok = False
    return a_ok, b_ok


def octa_quotients():
    """K、K¹、K² 的商：(f 向量, χ, 條件 (a)(b))。"""
    out = {}
    K, g = OCTA, ANTIPODE
    for m in range(3):
        orb, Q = orbit_scheme(K, g)
        out[m] = dict(fK=f_vector(K), fQ=f_vector(Q), chiQ=euler(Q), cond=prob28_ok(K, g), Q=Q)
        if m < 2:
            K1, rel = barycentric(K)
            g = act_sd(K, g, rel)
            K = K1
    return out


def moment_curve(k, m):
    """x_i = (i, i², …, i^{2m+1})，i = 1..k；任 2m + 2 個點（齊次座標補 1）的行列式都 ≠ 0。"""
    d = 2 * m + 1
    pts = [[Fr(i) ** p for p in range(1, d + 1)] for i in range(1, k + 1)]
    for sub in itertools.combinations(pts, d + 1):
        M = [[Fr(1)] + p for p in sub]
        if _det(M) == 0:
            return False
    return True


def _det(M):
    M = [row[:] for row in M]
    n, det = len(M), Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            q = M[r][c] / M[c][c]
            M[r] = [x - q * y for x, y in zip(M[r], M[c])]
    return det


# =============================================================================
# 六、無限複形
# =============================================================================
def aerial_count(n):
    """F₂ = ⟨x, y⟩ 的 Cayley 樹：字長 ≤ n 的元素個數 1 + 4(3ⁿ − 1)/2。"""
    words, frontier = {()}, [()]
    for _ in range(n):
        nxt = []
        for w in frontier:
            for a in ("x", "X", "y", "Y"):
                if w and w[-1] == {"x": "X", "X": "x", "y": "Y", "Y": "y"}[a]:
                    continue
                nxt.append(w + (a,))
        words |= set(nxt)
        frontier = nxt
    return len(words)


def schreier_rank(k):
    """F₂ → ℤ_k（x ↦ 1、y ↦ 0）的核：陪集圖有 k 點、2k 邊 ⇒ 秩 = 2k − k + 1 = k + 1。"""
    V = k
    E = 2 * k                                                         # 每個陪集各出一條 x 邊、一條 y 邊
    return E - V + 1


def line_circles_rank(N):
    """實數線 [0, N] 上每個整數 1..N 掛一個三角形（圖 6.19）：生成元數 = 邊 − 點 + 1 = N。"""
    tris = []
    v = N + 1                                                         # 線上的點 0..N
    edges = [(i, i + 1) for i in range(N)]
    for i in range(1, N + 1):
        a, b = v, v + 1
        v += 2
        edges += [(i, a), (i, b), (a, b)]
    K = closure(edges)
    gens, rels = presentation(K)
    return len(gens), len(rels)


# =============================================================================
# 七、自我測試與 Sage 對照
# =============================================================================
def named():
    return {"TETRA": TETRA, "MOBIUS": MOBIUS, "CYL": CYL, "TORUS9": TORUS9, "KLEIN9": KLEIN9, "P2": p2_from_mobius(),
            "DT": double_torus(), "BOUQUET3": bouquet(3), "OCTA_Q2": octa_quotients()[2]["Q"], "S3BD": simplex_boundary(3)}


EXPECT = {"TETRA": [[0], [], [0]], "MOBIUS": [[0], [0], []], "CYL": [[0], [0], []], "TORUS9": [[0], [0, 0], [0]],
          "KLEIN9": [[0], [0, 2], []], "P2": [[0], [2], []], "DT": [[0], [0, 0, 0, 0], [0]], "BOUQUET3": [[0], [0, 0, 0]],
          "OCTA_Q2": [[0], [2], []], "S3BD": [[0], [], [], [0]]}


def check():
    # 一
    assert f_vector(TETRA) == [4, 6, 4] and euler(TETRA) == 2
    assert f_vector(MOBIUS) == [10, 20, 10] and euler(MOBIUS) == 0 and len(boundary_edges(MOBIUS)) == 10
    assert f_vector(CYL) == [10, 20, 10] and len(boundary_edges(CYL)) == 10
    assert f_vector(TORUS9) == [9, 27, 18] and f_vector(KLEIN9) == [9, 27, 18]
    assert all(is_surface(K) for K in (TETRA, MOBIUS, CYL, TORUS9, KLEIN9))
    assert len(set(map(lambda t: tuple(sorted(t)), BAD_TORUS1_TRIS))) == 1          # 兩個三角形同一組頂點
    P2 = p2_from_mobius()
    assert f_vector(P2) == [11, 30, 20] and euler(P2) == 1 and is_surface(P2) and not boundary_edges(P2)
    DT = double_torus()
    assert f_vector(DT) == [15, 51, 34] and euler(DT) == -2 and is_surface(DT)
    for k, K in named().items():
        assert homology(K) == EXPECT[k], (k, homology(K))
    # 二
    assert sd_counts(2, 1) == [7, 12, 6] and sd_counts(2, 2) == [25, 60, 36]
    assert sd_counts(3, 1) == [15, 50, 60, 24] and sd_counts(1, 3) == [9, 8]
    meshes = [sd_geometric(m)[1] for m in range(4)]
    assert abs(meshes[0] - 1) < 1e-12 and abs(meshes[1] - 1 / math.sqrt(3)) < 1e-12
    assert all(meshes[m] <= (2 / 3) ** m + 1e-12 for m in range(4)) and len(sd_geometric(2)[0]) == 36
    # 三
    assert [approx_count(m) for m in range(3)] == [0, 0, 32] and approx_count(2, monotone=True) == 6
    s13, x, sx, car = ex68_witness()
    assert (s13, x, sx, car) == (Fr(2, 3), Fr(1, 2), Fr(3, 4), (Fr(0), Fr(2, 3)))
    m, smap = circle_star_m(2)
    assert m == 1 and [smap[k] for k in range(6)] == [0, 1, 2, 0, 1, 2]               # 六邊形 → 三角形，繞兩圈
    assert [circle_star_m(d)[0] for d in (1, 2, 3, 4)] == [0, 1, 3, 2]          # 度數 3 反而要 3 次：像的位置落在 1/3 的格線之間
    # 四
    for n in (1, 2, 3):
        g, r = presentation(bouquet(n))
        assert len(g) == n and r == []
    gT, rT = presentation(TORUS9)
    assert (len(gT), len(rT)) == (19, 18) and abelianize(gT, rT) == [0, 0]
    gK, rK = presentation(KLEIN9)
    assert abelianize(gK, rK) == [0, 2]
    gP, rP = presentation(P2)
    assert abelianize(gP, rP) == [2]
    gD, rD = presentation(DT)
    assert abelianize(gD, rD) == [0, 0, 0, 0]
    g3, r3 = presentation(simplex_boundary(3))
    assert abelianize(g3, r3) == [] and (len(g3), len(r3)) == (6, 10)          # S³ = 4 單形的邊界：10 個三角形全是關係
    # 五
    Q = octa_quotients()
    assert Q[0]["fQ"] == [3, 3, 1] and Q[0]["chiQ"] == 1                              # K/G 是一個三角形（圓盤）
    assert Q[0]["cond"] == (True, False)
    assert Q[1]["fK"] == [26, 72, 48]
    assert Q[2]["fQ"] == [Q[2]["fK"][0] // 2, Q[2]["fK"][1] // 2, Q[2]["fK"][2] // 2] and Q[2]["chiQ"] == 1 and Q[2]["cond"] == (True, True)
    assert moment_curve(7, 1) and moment_curve(8, 1)
    # 六
    assert [aerial_count(n) for n in range(4)] == [1, 5, 17, 53]
    assert [schreier_rank(k) for k in (1, 2, 3)] == [2, 3, 4]
    assert line_circles_rank(4) == (4, 0)
    # 七、Sage
    sj = SAGE_DIR / "basic_tri_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        for k, K in named().items():
            assert [sorted(v) for v in S["homology"][k]] == homology(K), k
        assert S["fvec_sd"] == {"tri1": [7, 12, 6], "tri2": [25, 60, 36], "tet1": [15, 50, 60, 24]}
        for k in ("TORUS9", "KLEIN9", "P2", "DT", "TETRA"):
            assert sorted(S["pi1_ab"][k]) == sorted(S["pres_ab"][k]) == {"TORUS9": [0, 0], "KLEIN9": [0, 2], "P2": [2], "DT": [0, 0, 0, 0], "TETRA": []}[k]
        assert S["klein_nonabelian"] and S["bouquet3_free_rank"] == 3
        assert S["planar"] == {"K5": False, "K33": False, "K4": True}
        assert S["moment_ok"]
    return sj.exists()


def sage_input():
    d = {"complexes": {k: [list(s) for s in facets_of(K)] for k, K in named().items()}, "pres": {}}
    for k in ("TORUS9", "KLEIN9", "P2", "DT", "TETRA"):
        gens, rels = presentation(named()[k])
        idx = {g: n + 1 for n, g in enumerate(gens)}
        d["pres"][k] = dict(n=len(gens), rels=[[idx[g] * e for g, e in r] for r in rels if r])
    (SAGE_DIR / "basic_tri_input.json").write_text(json.dumps(d), encoding="utf-8")


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_tri_input.json")
    sage = check()
    print("bt_tri：單純複形、重心重分、單純逼近、邊群、軌道空間的三角剖分、無限複形全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_tri_sage.json）"))
