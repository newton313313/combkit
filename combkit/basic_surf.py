"""
basic_surf.py（由 armstrong_bt 的 codes\\utils\\bt_surf.py 同步）—— Armstrong《Basic Topology》第 7 章 Surfaces 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BS：from utils import basic_surf as BS。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。複形的寫法同 bt_tri（頂點編號 tuple 的集合，closure 補齊面）。

一、組合曲面與定向（§7.2）
    surface_report(K)：二維、連通、每條邊恰在 2 個三角形、每點的 link 是一個圈（≥ 3 點）→ 組合曲面；boundary=True 時允許邊界
    orient(K)：BFS 把三角形一個個定向；成功回傳 (True, 定向)，卡住回傳 (False, 三角形的圈 A₁…A_k)（圖 7.12）
    induced(order)：三角形 v₀v₁v₂ 誘導的邊方向 v₀→v₁、v₁→v₂、v₂→v₀；orientation_signs(K, h)：單純同胚保持／反轉定向（問題 9）
二、Euler 示性數（§7.3）
    dual_graph(K, tree)：極大樹 T 的對偶圖 Γ（頂點 = 三角形、邊 = 不在 T 裡的邊）；χ(K) = χ(T) + χ(Γ)（引理 7.6）
    TN_split(K)：K² 裡 N(T) ∪ N(Γ) = |K|、交集是 N(T) 的邊界圓（§7.3 的 (a)(b)）
三、加厚與手術（引理 7.3、7.4、7.10，定理 7.11、7.12、7.14）
    sd(K)：快速重心重分；thicken(K, L)：K² 裡碰到 L 的單形（N）與其餘（M）；thicken_type → disc / cylinder / mobius
    star_chain(K, cyc)：N 由閉星形一個個接起來：χ 一直是 1，最後一個交 6 點 4 邊 ⇒ χ(N) = 0
    separates(K, edges)、fundamental_cycles(K)、surgery(K, curves)：K* = M ∪ 邊界圓的錐，χ(K*) = χ(K) + 2 或 + 1
    reduce_to_sphere(name)：一直做手術直到 χ = 2（推論 7.12）；KLEIN_CURVES：問題 17 的三條曲線
四、曲面符號（§7.5）
    word_H(p)、word_M(q)、word_Hr(p, r)、word_Mr(q, s)、word_info(word)：頂點、邊、χ、可定向、邊界圓、種類
    polygon_model(K)：問題 6 的多邊形模型（n 個三角形 → n + 2 邊），問題 15：χ(K) = χ(Γ) + 1
    pi1_ab(word)：π₁ 交換化（H(p) → ℤ^{2p}、M(q) → ℤ/2 ⊕ ℤ^{q−1}）
五、標準曲面的三角剖分與自由作用
    connected_sum、H_complex(p)、M_complex(q)、classify(K)；center_grid、FREE_ACTIONS（問題 8、10、14）
六、Sage 對照：check() 讀 sage_check/bt_surf_sage.json（先 python utils/bt_surf.py --sage-input，再在 sage_check\\ 裡 sage_run.bat bt_surf_sage.py）
"""
import functools
import itertools
import json
from pathlib import Path

try:
    from . import basic_tri as BT
except ImportError:                                                   # 直接執行 python utils/bt_surf.py
    import basic_tri as BT

SAGE_DIR = Path(__file__).resolve().parent / "data"
closure, f_vector, euler = BT.closure, BT.f_vector, BT.euler


# =============================================================================
# 共用
# =============================================================================
def tris(K):
    return sorted(s for s in K if len(s) == 3)


def edges(K):
    return sorted(s for s in K if len(s) == 2)


def verts(K):
    return sorted(s[0] for s in K if len(s) == 1)


def facets(K):
    """O(N) 版的極大單形。"""
    non = set()
    for s in K:
        if len(s) > 1:
            for i in range(len(s)):
                non.add(s[:i] + s[i + 1:])
    return sorted(s for s in K if s not in non)


def edge_tris(K):
    d = {}
    for t in tris(K):
        for e in itertools.combinations(t, 2):
            d.setdefault(e, []).append(t)
    return d


class _UF:
    def __init__(self, items):
        self.p = {x: x for x in items}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)

    def classes(self):
        return len({self.find(x) for x in self.p})


def components(K):
    uf = _UF(verts(K))
    for a, b in edges(K):
        uf.union(a, b)
    groups = {}
    for f in facets(K):
        groups.setdefault(uf.find(f[0]), []).append(f)
    return [closure(g) for g in groups.values()]


def curve_complex(cyc):
    return closure([tuple(sorted((cyc[i], cyc[(i + 1) % len(cyc)]))) for i in range(len(cyc))])


# =============================================================================
# 一、組合曲面與定向
# =============================================================================
def surface_report(K, boundary=False):
    """回傳 (是不是, 理由)。boundary=False：閉組合曲面（§7.2 的四個條件）；True：允許邊界（問題 5）。"""
    fv = f_vector(K)
    if len(fv) != 3:
        return False, "維數不是 2"
    et = edge_tris(K)
    if any(e not in et for e in edges(K)):
        return False, "有不在三角形裡的邊"
    ok = (1, 2) if boundary else (2,)
    if any(len(v) not in ok for v in et.values()):
        return False, "有邊不在恰好 2 個三角形裡" if not boundary else "有邊在 3 個以上三角形裡"
    if len(components(K)) != 1:
        return False, "不連通"
    vt = {}
    for t in tris(K):
        for v in t:
            vt.setdefault(v, []).append(t)
    for v in verts(K):
        link = [tuple(x for x in t if x != v) for t in vt.get(v, [])]
        deg = {}
        for a, b in link:
            deg[a] = deg.get(a, 0) + 1
            deg[b] = deg.get(b, 0) + 1
        uf = _UF(list(deg))
        for a, b in link:
            uf.union(a, b)
        if not link or uf.classes() != 1 or any(x > 2 for x in deg.values()):
            return False, f"頂點 {v} 的 link 不是一個圈或一條路徑"
        is_cycle = all(x == 2 for x in deg.values())
        if not boundary and (not is_cycle or len(deg) < 3):
            return False, f"頂點 {v} 的 link 不是 ≥ 3 點的圈"
    return True, "ok"


def induced(order):
    """三角形 (v₀, v₁, v₂) 誘導的邊方向：刪 vᵢ，i 偶數照順序、i 奇數反過來 ⇒ v₀→v₁、v₁→v₂、v₂→v₀。"""
    out = []
    for i in range(3):
        face = order[:i] + order[i + 1:]
        out.append(face if i % 2 == 0 else face[::-1])
    return sorted(out, key=lambda e: order.index(e[0]))


def _dir_edges(o):
    a, b, c = o
    return {(a, b), (b, c), (c, a)}


def orient(K):
    """(True, {三角形: 有序三元組}) 或 (False, [A₁, …, A_k])：相鄰的 Aᵢ、Aᵢ₊₁ 相容，A_k、A₁ 不相容。"""
    T = tris(K)
    et = edge_tris(K)
    o, parent = {T[0]: T[0]}, {T[0]: None}
    queue = [T[0]]
    for t in queue:
        for e in itertools.combinations(t, 2):
            a, b = e if e in _dir_edges(o[t]) else (e[1], e[0])           # t 沿 a → b 走這條邊
            for u in et[e]:
                if u == t:
                    continue
                w = next(x for x in u if x not in e)
                want = (b, a, w)                                         # 相容：u 沿 b → a 走
                if u not in o:
                    o[u], parent[u] = want, t
                    queue.append(u)
                elif _dir_edges(o[u]) != _dir_edges(want):
                    pu, pt = [u], [t]
                    while parent[pu[-1]] is not None:
                        pu.append(parent[pu[-1]])
                    while parent[pt[-1]] is not None:
                        pt.append(parent[pt[-1]])
                    common = set(pu) & set(pt)
                    lca = next(x for x in pu if x in common)
                    cyc = pu[:pu.index(lca) + 1] + pt[:pt.index(lca)][::-1]
                    return False, cyc
    return True, o


def orientable(K):
    return orient(K)[0]


def orientation_signs(K, h):
    """單純同胚 h（頂點的置換）對每個三角形的定向是保持 (+1) 還是反轉 (−1)；K 要可定向。"""
    ok, o = orient(K)
    assert ok
    signs = set()
    for t, ot in o.items():
        img = tuple(h[x] for x in ot)
        signs.add(1 if _dir_edges(img) == _dir_edges(o[tuple(sorted(img))]) else -1)
    return signs


# =============================================================================
# 二、Euler 示性數
# =============================================================================
def dual_graph(K, tree=None):
    tree = set(BT.maximal_tree(K) if tree is None else tree)
    et = edge_tris(K)
    nodes = tris(K)
    gedges = [tuple(et[e]) for e in edges(K) if e not in tree]
    return nodes, gedges


def graph_connected(nodes, gedges):
    uf = _UF(nodes)
    for a, b in gedges:
        uf.union(a, b)
    return uf.classes() == 1


def dual_numbers(K):
    """(χ(T), χ(Γ), Γ 的秩 1 − χ(Γ), Γ 連通, Γ 是樹)。"""
    T = BT.maximal_tree(K)
    nodes, ge = dual_graph(K, T)
    chiT = len(verts(K)) - len(T)
    chiG = len(nodes) - len(ge)
    return chiT, chiG, 1 - chiG, graph_connected(nodes, ge), chiG == 1


# =============================================================================
# 三、重心重分、加厚與手術
# =============================================================================
def sd(K):
    """快速重心重分：(K¹, lab)，lab[frozenset(K 的單形)] = K¹ 的頂點編號。"""
    simp = sorted(K, key=lambda s: (len(s), s))
    lab = {frozenset(s): i for i, s in enumerate(simp)}
    out = []
    for f in facets(K):
        for perm in itertools.permutations(f):
            out.append(tuple(sorted(lab[frozenset(perm[:r])] for r in range(1, len(f) + 1))))
    return closure(out), lab


def push(L, lab):
    """子複形 L ⊂ K 推到 K¹ 裡（L¹，用 K¹ 的編號）。"""
    out = []
    for f in facets(L):
        for perm in itertools.permutations(f):
            out.append(tuple(sorted(lab[frozenset(perm[:r])] for r in range(1, len(f) + 1))))
    return closure(out)


@functools.lru_cache(maxsize=None)
def _sd2_cached(key):
    K = set(key)
    K1, lab1 = sd(K)
    K2, lab2 = sd(K1)
    return K1, lab1, K2, lab2


def sd2(K):
    return _sd2_cached(frozenset(K))


def thicken(K, L):
    """N = K² 裡碰到 |L| 的單形（加上面），M = 不碰 |L| 的單形（加上面）。L² 在 K² 裡是滿子複形，所以「碰到」= 有頂點在 L² 裡。"""
    K1, lab1, K2, lab2 = sd2(K)
    L2 = push(push(L, lab1), lab2)
    Lv = {s[0] for s in L2 if len(s) == 1}
    F = facets(K2)
    N = closure([f for f in F if any(x in Lv for x in f)])
    M = closure([f for f in F if not any(x in Lv for x in f)])
    return dict(K2=K2, L2=L2, N=N, M=M)


def boundary_circles(C):
    be = BT.boundary_edges(C)
    adj = {}
    for a, b in be:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    assert all(len(v) == 2 for v in adj.values())
    seen, out = set(), []
    for s in adj:
        if s in seen:
            continue
        cyc, prev, x = [s], None, s
        seen.add(s)
        while True:
            nxt = [y for y in adj[x] if y != prev][0] if prev is not None else adj[x][0]
            if nxt == s:
                break
            cyc.append(nxt)
            seen.add(nxt)
            prev, x = x, nxt
        out.append(cyc)
    return out


def piece_type(C):
    """有邊界的曲面塊：disc（χ = 1、1 個邊界圓）、cylinder（χ = 0、2 個）、mobius（χ = 0、1 個）。"""
    assert surface_report(C, boundary=True)[0]
    chi, b = euler(C), len(boundary_circles(C))
    return {(1, 1): "disc", (0, 2): "cylinder", (0, 1): "mobius"}.get((chi, b), f"chi={chi},b={b}")


def thicken_type(K, cyc_or_L):
    L = curve_complex(cyc_or_L) if isinstance(cyc_or_L, list) else cyc_or_L
    return piece_type(thicken(K, L)["N"])


def star_chain(K, cyc):
    """引理 7.10：沿 L¹ 走（頂點、邊中點交替），每次加一個閉星形 star(w, K²)：
    回傳 (每一步聯集的 χ, 每一步交集的 (點, 邊))；聯集最後 = N。"""
    K1, lab1, K2, lab2 = sd2(K)
    n = len(cyc)
    walk = []
    for i in range(n):
        walk.append(lab1[frozenset([cyc[i]])])
        walk.append(lab1[frozenset([cyc[i], cyc[(i + 1) % n]])])
    F = facets(K2)
    U, chis, meets = set(), [], []
    for w in walk:
        w2 = lab2[frozenset([w])]
        st = closure([f for f in F if w2 in f])
        if U:
            I = U & st
            fv = f_vector(I)
            meets.append((fv[0], fv[1] if len(fv) > 1 else 0))
        U |= st
        chis.append(euler(U))
    return chis, meets, U


def separates(K, edge_list):
    """|K| − |L| 有幾塊：三角形之間只能穿過不在 L 裡的邊。"""
    Le = {tuple(sorted(e)) for e in edge_list}
    uf = _UF(tris(K))
    for e, ts in edge_tris(K).items():
        if e not in Le and len(ts) == 2:
            uf.union(*ts)
    return uf.classes()


def cyc_edges(cyc):
    return [tuple(sorted((cyc[i], cyc[(i + 1) % len(cyc)]))) for i in range(len(cyc))]


def fundamental_cycles(K):
    """極大樹 + 一條非樹邊 → 一個簡單閉折線（頂點的圈）。"""
    T = BT.maximal_tree(K)
    adj = {}
    for a, b in T:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    root = verts(K)[0]
    par, order = {root: None}, [root]
    for x in order:
        for y in adj.get(x, []):
            if y not in par:
                par[y] = x
                order.append(y)
    Ts = set(T)
    out = []
    for a, b in edges(K):
        if (a, b) in Ts:
            continue
        pa, pb = [a], [b]
        while par[pa[-1]] is not None:
            pa.append(par[pa[-1]])
        while par[pb[-1]] is not None:
            pb.append(par[pb[-1]])
        common = set(pa) & set(pb)
        lca = next(x for x in pa if x in common)
        out.append(pa[:pa.index(lca) + 1] + pb[:pb.index(lca)][::-1])
    return out


def surgery(K, curves):
    """沿幾條互不相交的簡單閉折線做手術：K* = M ∪ (M 的每個邊界圓的錐)。"""
    L = set()
    for c in curves:
        L |= curve_complex(c)
    th = thicken(K, L)
    M = th["M"]
    circles = boundary_circles(M)
    apex = max(verts(th["K2"])) + 1
    Ks = set(M)
    for c in circles:
        Ks |= BT.cone(curve_complex(c), apex)
        apex += 1
    pieces = [piece_type(C) for C in components(th["N"])]
    return dict(Kstar=Ks, N=th["N"], M=M, circles=len(circles), pieces=pieces,
                chiN=euler(th["N"]), chiM=euler(M), chiK=euler(K), chiKstar=euler(Ks))


def classify(K):
    """閉組合曲面 → ("S2", 0)、("H", p)、("M", q)。"""
    chi = euler(K)
    if orientable(K):
        return ("S2", 0) if chi == 2 else ("H", (2 - chi) // 2)
    return ("M", 2 - chi)


def first_nonseparating(K):
    for c in fundamental_cycles(K):
        if len(c) >= 3 and separates(K, cyc_edges(c)) == 1:
            return c
    return None


@functools.lru_cache(maxsize=None)
def reduce_to_sphere(name):
    """推論 7.12：一直沿不分割的曲線做手術直到 χ = 2；回傳每一步 (χ 前, 加厚的種類, χ 後, 三角形數)。"""
    K = named()[name]
    steps = []
    while euler(K) < 2:
        c = first_nonseparating(K)
        assert c is not None
        r = surgery(K, [c])
        steps.append((r["chiK"], r["pieces"][0], r["chiKstar"], len(tris(r["Kstar"]))))
        K = r["Kstar"]
    ok, _ = surface_report(K)
    assert ok and euler(K) == 2
    return tuple(steps)


# KLEIN9（3 × 3，左右直接粘、上下反向粘，同圖 7.16）的頂點 v(i, j) = i + 3j。問題 17 的三條曲線（水平、直、對角；直線平移到格線上）：
KLEIN_CURVES = {"row0": [0, 1, 2],                                   # 水平：沿不反向的方向繞 → 圓柱、不分割 → 球面
                "col0": [0, 3, 6],                                   # 直的 i = 0：穿過反向的接縫一次 → Möbius 帶 → P²
                "diag": [0, 4, 8],                                   # 對角線：也穿過反向接縫一次 → Möbius 帶 → P²
                "col1": [1, 4, 7, 2, 5, 8]}                          # 書外的第四條：i = 1 與 i = 2 連成一條 → 圓柱，但會分割 → 兩個 P²


def klein_curves():
    out = {}
    for k, c in KLEIN_CURVES.items():
        K = BT.KLEIN9
        assert all(e in K for e in cyc_edges(c))
        r = surgery(K, [c])
        parts = components(r["Kstar"])
        out[k] = dict(piece=r["pieces"][0], separates=separates(K, cyc_edges(c)), chi_after=r["chiKstar"],
                      result=sorted(classify(P) for P in parts))
    return out


def TN_split(K):
    """§7.3：N(T)、N(Γ) 都在 K² 裡；檢查 (a) 聯集是全部三角形、(b) 交集是一個圈（= N(T) 的邊界圓）、N(T) 是圓盤。"""
    T = closure(BT.maximal_tree(K))
    K1, lab1, K2, lab2 = sd2(K)
    T1v = {lab1[frozenset(s)] for s in T}                          # K¹ 裡 T¹ 的頂點
    G1 = {s for s in K1 if not any(x in T1v for x in s)}           # Γ¹ = K¹ 裡不碰 T 的單形
    NT = thicken(K, T)["N"]
    G2v = {s[0] for s in push(G1, lab2) if len(s) == 1}
    NG = closure([f for f in facets(K2) if any(x in G2v for x in f)])
    I = NT & NG
    allT = set(tris(K2))
    union_ok = set(tris(NT)) | set(tris(NG)) == allT and not (set(tris(NT)) & set(tris(NG)))
    circ = boundary_circles(NT)
    inter_ok = (len(f_vector(I)) == 2 and len(circ) == 1 and {s for s in I if len(s) == 2} == set(BT.boundary_edges(NT)))
    return dict(NT=piece_type(NT), NG_pieces=len(components(NG)), union_ok=union_ok, inter_ok=inter_ok,
                chiNT=euler(NT), chiNG=euler(NG), nT=len(tris(NT)), nG=len(tris(NG)))


def mobius_witness(K):
    """圖 7.12：定向卡住時的三角形圈 → K¹ 裡穿過重心與邊中點的折線，加厚（在 K³ 裡）是 Möbius 帶。"""
    ok, cyc = orient(K)
    assert not ok
    K1, lab1 = sd(K)
    path = []
    k = len(cyc)
    for i in range(k):
        a, b = cyc[i], cyc[(i + 1) % k]
        e = tuple(sorted(set(a) & set(b)))
        path += [lab1[frozenset(a)], lab1[frozenset(e)]]
    return len(cyc), thicken_type(K1, path)


# =============================================================================
# 四、曲面符號
# =============================================================================
def word_H(p):
    w = []
    for i in range(1, p + 1):
        w += [(f"a{i}", 1), (f"b{i}", 1), (f"a{i}", -1), (f"b{i}", -1)]
    return w


def word_M(q):
    w = []
    for i in range(1, q + 1):
        w += [(f"a{i}", 1), (f"a{i}", 1)]
    return w


def word_holes(r):
    w = []
    for j in range(1, r + 1):
        w += [(f"x{j}", 1), (f"y{j}", 1), (f"x{j}", -1)]
    return w


def word_Hr(p, r):
    return word_H(p) + word_holes(r)


def word_Mr(q, s):
    return word_M(q) + word_holes(s)


def word_str(w):
    return " ".join(str(l) + ("⁻¹" if e == -1 else "") for l, e in w)


def word_info(w):
    """多邊形的邊依序讀；成對的字母要粘起來，單獨的是邊界。回傳 V、E、χ、可定向、邊界圓數、種類 (H/M, 屬, 邊界)。"""
    n = len(w)
    pos = {}
    for k, (l, e) in enumerate(w):
        tail, head = (k, (k + 1) % n) if e == 1 else ((k + 1) % n, k)
        pos.setdefault(l, []).append((tail, head, e))
    assert all(len(v) in (1, 2) for v in pos.values())
    uf = _UF(range(n))
    for l, ps in pos.items():
        if len(ps) == 2:
            uf.union(ps[0][0], ps[1][0])
            uf.union(ps[0][1], ps[1][1])
    V = uf.classes()
    E = len(pos)
    chi = V - E + 1
    ori = all(sorted(x[2] for x in ps) == [-1, 1] for ps in pos.values() if len(ps) == 2)
    bed = [(uf.find(ps[0][0]), uf.find(ps[0][1])) for ps in pos.values() if len(ps) == 1]
    bnodes = {x for e in bed for x in e}
    buf = _UF(bnodes)
    for a, b in bed:
        buf.union(a, b)
    b = buf.classes() if bed else 0
    capped = chi + b
    kind = ("H", (2 - capped) // 2, b) if ori else ("M", 2 - capped, b)
    return dict(V=V, E=E, chi=chi, orientable=ori, boundary=b, kind=kind, sides=n)


def pi1_ab(w):
    """閉曲面、多邊形的頂點全部粘成一點時 π₁ = ⟨字母 | w⟩；回傳交換化的不變量（0 = ℤ）。"""
    info = word_info(w)
    assert info["V"] == 1 and info["boundary"] == 0
    gens = sorted({l for l, _ in w})
    return BT.abelianize(gens, [w])


def free_rank(w):
    """有邊界的曲面 ≃ 圖：π₁ 是秩 1 − χ 的自由群（問題 27、30）。"""
    info = word_info(w)
    assert info["boundary"] >= 1
    return 1 - info["chi"]


def polygon_model(K):
    """問題 6：沿對偶圖的生成樹一個個加三角形，得到 n + 2 邊的多邊形；回傳 (三角形順序, 有向邊 [(u, v)])。"""
    T = tris(K)
    et = edge_tris(K)
    order, parent, via = [T[0]], {T[0]: None}, {}
    for t in order:
        for e in itertools.combinations(t, 2):
            for u in et.get(e, []):
                if u not in parent:
                    parent[u], via[u] = t, e
                    order.append(u)
    a, b, c = T[0]
    poly = [(a, b, T[0]), (b, c, T[0]), (c, a, T[0])]
    for t in order[1:]:
        p, e = parent[t], via[t]
        k = next(i for i, (x, y, own) in enumerate(poly) if own == p and {x, y} == set(e))
        x, y, _ = poly[k]
        w = next(z for z in t if z not in e)
        poly[k:k + 1] = [(x, w, t), (w, y, t)]
    return order, [(x, y) for x, y, _ in poly]


def polygon_word(K):
    _, poly = polygon_model(K)
    return [(tuple(sorted((x, y))), 1 if x < y else -1) for x, y in poly]


def polygon_numbers(K):
    """(三角形數 n, 多邊形邊數, 粘成的圖 Γ 的點數、邊數, χ(Γ) + 1)。"""
    _, poly = polygon_model(K)
    gv = {x for e in poly for x in e}
    ge = {tuple(sorted(e)) for e in poly}
    return len(tris(K)), len(poly), len(gv), len(ge), len(gv) - len(ge) + 1


# =============================================================================
# 五、標準曲面的三角剖分、自由作用
# =============================================================================
def connected_sum(K1, K2):
    """各挖一個三角形，把三個頂點對齊粘起來（K2 的編號平移到 K1 之後）。"""
    off = max(verts(K1)) + 1
    A = tris(K1)
    B = [tuple(x + off for x in t) for t in tris(K2)]
    ta, tb = A[-1], B[0]
    ren = dict(zip(tb, ta))
    B2 = [tuple(sorted(ren.get(x, x) for x in t)) for t in B if t != tb]
    return closure([t for t in A if t != ta] + B2)


@functools.lru_cache(maxsize=None)
def _H(p):
    K = BT.TORUS9
    for _ in range(p - 1):
        K = connected_sum(K, BT.TORUS9)
    return frozenset(K)


@functools.lru_cache(maxsize=None)
def _M(q):
    P2 = BT.p2_from_mobius()
    K = P2
    for _ in range(q - 1):
        K = connected_sum(K, P2)
    return frozenset(K)


def H_complex(p):
    return set(_H(p))


def M_complex(q):
    return set(_M(q))


def center_grid(nx, ny):
    """nx × ny 的方格環面，每格加中心點切成 4 個三角形（對反射對稱，作用才會是單純的）。"""
    def c(i, j):
        return (i % nx) + nx * (j % ny)

    def z(i, j):
        return nx * ny + (i % nx) + nx * (j % ny)
    out = []
    for i in range(nx):
        for j in range(ny):
            a, b, cc, d, m = c(i, j), c(i + 1, j), c(i + 1, j + 1), c(i, j + 1), z(i, j)
            out += [(a, b, m), (b, cc, m), (cc, d, m), (d, a, m)]
    return closure(out)


def center_action(nx, ny, flip):
    """(x, y) ↦ (x + nx/2, −y)（flip，反轉定向）或 (x + nx/2, y)（平移，保持定向），都沒有固定點、g² = 1。"""
    h = nx // 2
    g = {}
    for i in range(nx):
        for j in range(ny):
            g[i + nx * j] = (i + h) % nx + nx * ((-j if flip else j) % ny)
            g[nx * ny + i + nx * j] = nx * ny + (i + h) % nx + nx * ((-j - 1 if flip else j) % ny)
    return g


def free_quotient(nx=6, ny=3, flip=True):
    K = center_grid(nx, ny)
    g = center_action(nx, ny, flip)
    assert {tuple(sorted(g[x] for x in t)) for t in tris(K)} == set(tris(K))          # 單純作用
    assert all(g[g[x]] == x and g[x] != x for x in g)
    _, Q = BT.orbit_scheme(K, g)
    return dict(K=K, Q=Q, fK=f_vector(K), fQ=f_vector(Q), cond=BT.prob28_ok(K, g), signs=orientation_signs(K, g),
                surface=surface_report(Q)[0], cls=classify(Q), chiK=euler(K), chiQ=euler(Q))


TORUS_SWAP = {i + 3 * j: j + 3 * i for i in range(3) for j in range(3)}            # (i, j) ↦ (j, i)：反轉定向
TORUS_SHIFT = {i + 3 * j: (i + 1) % 3 + 3 * j for i in range(3) for j in range(3)}  # (i, j) ↦ (i + 1, j)：保持定向


# =============================================================================
# 六、自我測試與 Sage 對照
# =============================================================================
@functools.lru_cache(maxsize=None)
def _named():
    d = {"TETRA": BT.TETRA, "TORUS9": BT.TORUS9, "KLEIN9": BT.KLEIN9, "P2": BT.p2_from_mobius(), "DT": BT.double_torus()}
    for p in (1, 2, 3):
        d[f"H{p}"] = H_complex(p)
    for q in (1, 2, 3, 4):
        d[f"M{q}"] = M_complex(q)
    d["KQ"] = free_quotient(6, 3, True)["Q"]
    d["TQ"] = free_quotient(6, 3, False)["Q"]
    return {k: frozenset(v) for k, v in d.items()}


def named():
    return {k: set(v) for k, v in _named().items()}


CLASS = {"TETRA": ("S2", 0), "TORUS9": ("H", 1), "KLEIN9": ("M", 2), "P2": ("M", 1), "DT": ("H", 2),
         "H1": ("H", 1), "H2": ("H", 2), "H3": ("H", 3), "M1": ("M", 1), "M2": ("M", 2), "M3": ("M", 3), "M4": ("M", 4),
         "KQ": ("M", 2), "TQ": ("H", 1)}


def surgery_samples():
    """Sage 對照用：一次手術的結果（和加厚的 N）。"""
    out = {}
    for name, curve in (("TORUS9", [0, 1, 2]), ("KLEIN9_row0", KLEIN_CURVES["row0"]), ("KLEIN9_col0", KLEIN_CURVES["col0"])):
        K = BT.TORUS9 if name == "TORUS9" else BT.KLEIN9
        r = surgery(K, [curve])
        out[name + "_star"] = r["Kstar"]
        out[name + "_N"] = r["N"]
    return out


def check():
    # 一、組合曲面、定向
    for k, K in named().items():
        assert surface_report(K)[0], k
        assert classify(K) == CLASS[k], (k, classify(K))
    assert not surface_report(BT.MOBIUS)[0] and surface_report(BT.MOBIUS, boundary=True)[0]
    assert surface_report(closure([(0, 1, 2)]), boundary=True)[0]
    assert induced((0, 1, 2)) == [(0, 1), (1, 2), (2, 0)]
    assert orientable(BT.TORUS9) and not orientable(BT.KLEIN9) and not orientable(BT.p2_from_mobius())
    k_cyc, kind = mobius_witness(BT.KLEIN9)
    assert kind == "mobius" and k_cyc >= 3
    assert mobius_witness(BT.p2_from_mobius())[1] == "mobius"
    assert orientation_signs(BT.TORUS9, TORUS_SWAP) == {-1} and orientation_signs(BT.TORUS9, TORUS_SHIFT) == {1}
    # 二、Euler 示性數
    assert dual_numbers(BT.TETRA) == (1, 1, 0, True, True)
    assert dual_numbers(BT.TORUS9) == (1, -1, 2, True, False)                     # 圖 7.14：Γ ≃ 兩個圈
    assert dual_numbers(BT.KLEIN9)[2] == 2 and dual_numbers(BT.p2_from_mobius())[2] == 1 and dual_numbers(BT.double_torus())[2] == 4
    for K in (BT.TETRA, BT.TORUS9, BT.KLEIN9, BT.p2_from_mobius(), BT.double_torus()):
        chiT, chiG, _, conn, _ = dual_numbers(K)
        assert conn and chiT == 1 and euler(K) == chiT + chiG <= 2                # 引理 7.6
        assert euler(sd(K)[0]) == euler(K)                                         # 引理 7.9
    S = TN_split(BT.TORUS9)
    assert S["NT"] == "disc" and S["union_ok"] and S["inter_ok"] and S["NG_pieces"] == 1
    S2 = TN_split(BT.TETRA)
    assert S2["NT"] == "disc" and S2["union_ok"] and S2["inter_ok"]
    # 引理 7.8：環面 = 上兩排 ∪ 下一排（兩個圓柱，交在兩個圓）
    T9 = tris(BT.TORUS9)
    A = closure([t for t in T9 if any(x < 3 for x in t) and any(3 <= x < 6 for x in t)])
    B = closure([t for t in T9 if t not in A])
    assert euler(A | B) == euler(A) + euler(B) - euler(A & B) == 0
    # 定理 7.7：四面體的每條簡單閉折線都分割；環面有不分割的
    for c in ([0, 1, 2], [0, 1, 2, 3], [0, 2, 1, 3]):
        assert separates(BT.TETRA, cyc_edges(c)) == 2
    assert separates(BT.TORUS9, cyc_edges([0, 1, 2])) == 1
    # 三、加厚與手術
    assert thicken_type(BT.TORUS9, closure(BT.maximal_tree(BT.TORUS9))) == "disc"               # 引理 7.3
    assert thicken_type(BT.TORUS9, [0, 1, 2]) == "cylinder"                                       # 引理 7.4
    assert thicken_type(BT.KLEIN9, KLEIN_CURVES["col0"]) == "mobius"
    chis, meets, U = star_chain(BT.TORUS9, [0, 1, 2])
    assert chis == [1] * 5 + [0] and meets == [(3, 2)] * 4 + [(6, 4)]                             # 引理 7.10
    assert U == thicken(BT.TORUS9, curve_complex([0, 1, 2]))["N"]
    r = surgery(BT.TORUS9, [[0, 1, 2]])
    assert (r["chiK"], r["chiN"], r["chiM"], r["chiKstar"], r["circles"]) == (0, 0, 0, 2, 2)    # 定理 7.11
    assert classify(r["Kstar"]) == ("S2", 0)
    rp = surgery(BT.KLEIN9, [KLEIN_CURVES["col0"]])
    assert (rp["chiKstar"], rp["circles"], rp["pieces"]) == (1, 1, ["mobius"]) and classify(rp["Kstar"]) == ("M", 1)
    KC = klein_curves()
    assert KC == {"row0": dict(piece="cylinder", separates=1, chi_after=2, result=[("S2", 0)]),
                  "col0": dict(piece="mobius", separates=1, chi_after=1, result=[("M", 1)]),
                  "diag": dict(piece="mobius", separates=1, chi_after=1, result=[("M", 1)]),
                  "col1": dict(piece="cylinder", separates=2, chi_after=2, result=[("M", 1), ("M", 1)])}, KC
    assert [s[1] for s in reduce_to_sphere("TORUS9")] == ["cylinder"]
    assert [s[1] for s in reduce_to_sphere("P2")] == ["mobius"]
    assert [(s[0], s[2]) for s in reduce_to_sphere("DT")] == [(-2, 0), (0, 2)]
    assert [(s[0], s[2]) for s in reduce_to_sphere("KLEIN9")] in ([(0, 1), (1, 2)], [(0, 2)])
    # 四、曲面符號
    for p in (1, 2, 3):
        i = word_info(word_H(p))
        assert (i["V"], i["E"], i["chi"], i["orientable"], i["kind"], i["sides"]) == (1, 2 * p, 2 - 2 * p, True, ("H", p, 0), 4 * p)
        assert pi1_ab(word_H(p)) == [0] * (2 * p)
    for q in (1, 2, 3, 4):
        i = word_info(word_M(q))
        assert (i["V"], i["E"], i["chi"], i["orientable"], i["kind"]) == (1, q, 2 - q, False, ("M", q, 0))
        assert pi1_ab(word_M(q)) == [0] * (q - 1) + [2]
    assert word_info([("a", 1), ("a", -1)])["kind"] == ("H", 0, 0)                               # 球面
    assert word_info(word_H(1) + [("c", 1), ("c", 1)])["kind"] == ("M", 3, 0)                     # 問題 4：T # P² = M(3)
    assert word_info(word_H(1) + [("c", 1), ("d", 1), ("c", -1), ("d", -1)])["kind"] == ("H", 2, 0)   # 問題 3
    assert word_info(word_M(1) + [("c", 1), ("c", 1)])["kind"] == ("M", 2, 0)
    for m, n in ((1, 1), (1, 2), (2, 1), (2, 3)):                                                 # 定理 7.2
        assert word_info(word_H(m) + [(f"c{i}", 1) for i in range(n) for _ in (0, 1)])["kind"] == ("M", 2 * m + n, 0)
    for p, r in ((0, 1), (0, 2), (0, 3), (1, 1), (2, 2)):                                         # 問題 28、27、30
        i = word_info(word_Hr(p, r))
        assert i["sides"] == 4 * p + 3 * r and i["kind"] == ("H", p, r) and i["chi"] == 2 - 2 * p - r
        assert free_rank(word_Hr(p, r)) == 2 * p + r - 1
    for q, s in ((1, 1), (2, 1), (2, 2)):                                                         # 問題 29
        i = word_info(word_Mr(q, s))
        assert i["kind"] == ("M", q, s) and free_rank(word_Mr(q, s)) == q + s - 1
    for k in ("TETRA", "TORUS9", "KLEIN9", "P2", "DT"):                                           # 問題 6、15
        K = named()[k]
        n, sides, gv, ge, chi1 = polygon_numbers(K)
        assert sides == n + 2 and chi1 == euler(K) and gv == len(verts(K))
        assert word_info(polygon_word(K))["kind"][:2] == CLASS[k] or CLASS[k] == ("S2", 0) and word_info(polygon_word(K))["kind"][:2] == ("H", 0)
    # 五、自由作用（問題 8、10、14）
    fq = free_quotient(6, 3, True)
    assert fq["fK"] == [36, 108, 72] and fq["fQ"] == [18, 54, 36] and fq["cond"] == (True, True)
    assert fq["signs"] == {-1} and fq["surface"] and fq["cls"] == ("M", 2) and fq["chiK"] == 2 * fq["chiQ"] == 0
    ft = free_quotient(6, 3, False)
    assert ft["signs"] == {1} and ft["cls"] == ("H", 1)
    Qo = BT.octa_quotients()
    assert euler(BT.OCTA) == 2 * Qo[1]["chiQ"] == 2 * Qo[2]["chiQ"]
    # 六、Sage
    sj = SAGE_DIR / "basic_surf_sage.json"
    if sj.exists():
        Sg = json.loads(sj.read_text(encoding="utf-8"))
        for k, K in named().items():
            c = CLASS[k]
            h = {("S2", 0): [[0], [], [0]]}.get(c) or ([[0], [0] * (2 * c[1]), [0]] if c[0] == "H" else [[0], [0] * (c[1] - 1) + [2], []])
            assert [sorted(v) for v in Sg["homology"][k]] == h, k
            assert Sg["euler"][k] == euler(K) and Sg["pseudomanifold"][k]
        for k, K in surgery_samples().items():
            assert Sg["euler"][k] == euler(K), k
        assert [sorted(v) for v in Sg["homology"]["TORUS9_star"]] == [[0], [], [0]]
        assert [sorted(v) for v in Sg["homology"]["KLEIN9_col0_star"]] == [[0], [2], []]
        assert [sorted(v) for v in Sg["homology"]["TORUS9_N"]] == [[0], [0], []]
        for g in ("1", "2", "3"):
            assert [sorted(v) for v in Sg["std_or"][g]] == [sorted(v) for v in Sg["homology"]["H" + g]]
        for g in ("1", "2", "3", "4"):
            assert [sorted(v) for v in Sg["std_nonor"][g]] == [sorted(v) for v in Sg["homology"]["M" + g]]
        for p in ("1", "2", "3"):
            assert sorted(Sg["word_ab"]["H" + p]) == sorted(pi1_ab(word_H(int(p))))
        for q in ("1", "2", "3", "4"):
            assert sorted(Sg["word_ab"]["M" + q]) == sorted(pi1_ab(word_M(int(q))))
        assert sorted(Sg["word_ab"]["TP2"]) == [0, 0, 2]                                              # T # P² 的 π₁ 交換化 = M(3) 的
        assert Sg["sd_euler"] == {"TORUS9": 0, "KLEIN9": 0, "P2": 1}
        assert sorted(Sg["pi1_ab"]["H2"]) == [0, 0, 0, 0] and sorted(Sg["pi1_ab"]["KQ"]) == [0, 2]
    return sj.exists()


def sage_input():
    d = {"complexes": {k: [list(s) for s in facets(K)] for k, K in named().items()},
         "surgery": {k: [list(s) for s in facets(K)] for k, K in surgery_samples().items()},
         "words": {**{f"H{p}": [[l, e] for l, e in word_H(p)] for p in (1, 2, 3)},
                   **{f"M{q}": [[l, e] for l, e in word_M(q)] for q in (1, 2, 3, 4)},
                   "TP2": [[l, e] for l, e in word_H(1) + [("c", 1), ("c", 1)]]}}
    (SAGE_DIR / "basic_surf_input.json").write_text(json.dumps(d), encoding="utf-8")


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_surf_input.json")
    sage = check()
    print("bt_surf：組合曲面、定向、Euler 示性數、加厚與手術、曲面符號、自由作用全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_surf_sage.json）"))
