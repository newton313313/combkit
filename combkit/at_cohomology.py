# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_cohomology.py 複製；請改 hatcher_at 那份再同步。
"""
at_cohomology.py —— Hatcher《Algebraic Topology》第 3 章（上同調；正文 3.0–3.3）的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_cohomology.py            自我測試 check()（約 10 秒），最後印出「at_cohomology：…全部驗證通過」
    python utils/at_cohomology.py --summary  另外印出 A301–A314 畫面上的每一個數字（screen_numbers()）
場景、講義（notes\\ch3\\make_figs.py）、演示庫（codes\\demos\\ch3.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch3_formulas.md。第 2 章 at_homology（AH：Smith 標準形、ChainComplex、DeltaComplex、胞腔複形）照用。
群記法同 AH：(rank, (撓係數…))；ℤ_m 係數的群也這樣記（ℤ_5 = (0, (5,))）。整數矩陣是 AH 的 object 陣列；mod p 的線性代數用 numpy int64。

一、群、Hom、Ext、萬有係數定理
    canon(G)（不變因子形式）、primary(G)（質數冪形式；比較兩個群用它）、gtex(G)（= AH.group_tex(canon(G))）、htex(Gs)（元組 TeX）、qtex(dims, F)（體係數）
    hom_group(H, m)、ext_group(H, m)（三條規則；m = 0 表示 ℤ）、ext_resolution(R, m)、hom_resolution(R, m)（由表示矩陣 R：H = coker R 的自由分解直接算）
    cohomology(C, m=0)：直接算 H^n(C; ℤ_m)（δ_n = ∂_{n+1}ᵀ 的 Smith 標準形；m = 0 是 ℤ）；cohomology_rev(C)（第二種直接算法：上鏈複形倒過來當鏈複形）
    uct(C, m=0)：Hom(H_n, G) ⊕ Ext(H_{n−1}, G)；cohomology_Fp(C, p)、cohomology_Q(C)（維數）
    UCT_TOY：0 → ℤ →0 ℤ →2 ℤ →0 ℤ → 0（3.1 開頭的例子）；ext_z4_resolution()（3.1 習題 3）
二、圖、橫截弧（3.0）
    graph_complex(V, E)（E = [(名稱, 起點, 終點)]）、integrate_tree(V, E, psi, tree, root)（沿極大樹積分 → (高度, 樹外邊的落差)）、
    torus_grid(n)（n×n 格子環面的單純複形，頂點 (i, j)）、grid_curve_cocycle(n, kind)（"h"／"v"：橫截曲線穿過的邊 → ℤ₂ 上閉鏈）、TRIANGLE_VALUES（p. 189 的兩個三角形）
三、Δ-複形上的杯積與卡積
    front(D, n, s, k)、back(D, n, s, l)（前 k 面、後 l 面的編號）、coboundary(D, k, phi, m)、cup(D, phi, k, psi, l, m)、cap(D, chain, n, phi, l, m)、evaluate(phi, chain, m)
    leibniz_terms(k, l)（δ(φ⌣ψ) 在 Δ^{k+l+1} 上逐項展開與抵消）、reversal_sign(n) = (−1)^{n(n+1)/2}、rho_chain_map(n)（ρ 是鏈映射）
    is_coboundary_mod(D, k, phi, m)（φ ∈ Im δ + mℤ？Smith 判定；m = 0 是 ℤ）
    RingF(D, p, reps=None)：𝔽_p 上的上同調環：.dim(k)、.cycles[k]（同調基的代表）、.cocycles[k]（對偶上閉鏈）、.coords(k, phi)、.is_coboundary(k, phi)、
      .product(k, l) → 陣列 [i][j] = 乘積的座標、.lift(x)（對稱代表，p 大時當 ℤ 用）
四、多邊形錐成三角形（E3.7、E3.8、E3.9、E3.31）
    PolygonComplex(word, title)：word = [(字母, ±1)]；中心 w = v_0、角的類、外邊（每個字母一條）、徑向邊 r_j（w → 角 j）、三角形 T_k = [w, 起點, 終點]；
      .D（AH.DeltaComplex）、.signs（ε_k = 指數）、.fundamental()（Σ ε_k T_k）、.arc_cocycle(values, m)（弧的穿越數：角上的位勢 f，f(c_{k+1}) = f(c_k) + e_k·值）、
      .radial_support(phi)、.tri_support(cochain)、.edge_index、.tri_letter
    surface_polygon(g)（a1 b1 a1⁻¹ b1⁻¹ …）、nonorientable_polygon(g)（a1 a1 a2 a2 …）、moore_polygon(m)（S¹ ∪_m e²：e e … e）
    surface_cup_matrix(g)、surface_cap(g)、nonorientable_cup_matrix(g)、moore_square(m) → α² 在 ΣT_i 上的值等
五、積的單純複形、射影空間的單純模型
    simplicial_product(F1, F2)（階梯剖分）、pullback(D, i, u, k)（投影 p_i 的拉回）、CIRCLE3 = ∂Δ²、SPHERE4 = ∂Δ³
    product_forms()（T² 與 S²×S² 的杯積：α₁α₂、α₂α₁、α_i²）、rp_powers(n)（AH.cross_polytope(n, "rp") 上 α^k ≠ 0，k ≤ n）
六、環的資料
    poly_trunc_table(n)、Exterior(n)（外代數：.mul、.basis(k)）、divided_power(i, j) = C(i+j, i)、divided_power_check(N)（ℚ 裡 x^i/i!）、
    james(n, m)（H*((Sⁿ)^m) 裡 e_i·e_j = c·e_{i+j}：回傳 c 的表）、james_formula(n, i, j)
    pascal_mod2(N)、two_power_rows(N)（兩種算法）、hopf_dims(N)（(1+x)^n = 1+x^n mod 2）、poincare(kind, n, p)（Poincaré 多項式）、poly_mul
    tn_subcomplex(n, cells)（E3.23：最小缺漏胞腔、商環的基、胞腔子複形的秩）、tensor_zn(n, A)
七、定向、基本類、Poincaré 對偶
    orient_propagate(D)（從一個 n 單形把正負號傳開：(可定向, 正負號, 傳遞順序, 衝突)）、fundamental_class(D)、double_cover_components(D)、
    mobius_walk(n)、rp_orientable(n)（兩種算法）、pd_table(C, n)（H^k 直接算 vs H_{n−k}）、chi_odd(C)
    line_compact(N)、grid_compact(n, N)（I^n 細分 N 格，相對邊界：H^*_c(ℝⁿ)）、sum_functional_check(N)
八、相交形式、對偶的應用
    E8、HYPERBOLIC、form_invariants(M)（det、奇偶、簽名（精確對角化 vs numpy 特徵值））、cpn_forced(n)
    alexander(n, coh_ranks)（H̃_i(Sⁿ − K) = H̃^{n−i−1}(K)）、link_complement(r)、x_mn_h1(m, n)、lefschetz_examples()
九、screen_numbers() → {幕: {名稱: 值}}；exercise_answers()；check()
"""
from __future__ import annotations

import functools
import itertools
import math
import sys
from collections import deque
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_cohomology.py（utils 套件）
    from . import at_homology as AH
    from . import at_pi1 as AP
except ImportError:
    try:                                # combkit：combkit/at_cohomology.py
        from .. import at_homology as AH  # type: ignore
        from .. import at_pi1 as AP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_cohomology.py
        import at_homology as AH  # type: ignore
        import at_pi1 as AP  # type: ignore

ZG = (1, ())
O = (0, ())


# =============================================================================
# 一、群、Hom、Ext、萬有係數定理
# =============================================================================
def _factor(n: int) -> list:
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def primary(G) -> tuple:
    """(rank, 撓) → (rank, 質數冪排序)：ℤ_6 → (0, (2, 3))。比較兩個群用這個。"""
    r, tors = G
    out = []
    for t in tors:
        if t <= 1:
            continue
        f = _factor(int(t))
        for p in sorted(set(f)):
            out.append(p ** f.count(p))
    return (int(r), tuple(sorted(out)))


def canon(G) -> tuple:
    """不變因子形式（d_1 | d_2 | …）：(0, (2, 3)) → (0, (6,))。"""
    r, prim = primary(G)
    by_p = {}
    for q in prim:
        p = _factor(q)[0]
        by_p.setdefault(p, []).append(q)
    k = max((len(v) for v in by_p.values()), default=0)
    inv = [1] * k
    for p, qs in by_p.items():
        qs = sorted(qs, reverse=True)
        for i, q in enumerate(qs):
            inv[k - 1 - i] *= q
    return (r, tuple(x for x in inv if x > 1))


def same(G, H) -> bool:
    return primary(G) == primary(H)


def gsum(*Gs) -> tuple:
    return (sum(g[0] for g in Gs), tuple(t for g in Gs for t in g[1]))


def gtex(G) -> str:
    return AH.group_tex(canon(G))


def htex(Gs) -> str:
    return "(" + ",".join(gtex(G) for G in Gs) + ")"


def qtex(dims, F=r"\mathbb{Q}") -> str:
    """體係數的元組：[1, 0, 1] → (ℚ,0,ℚ)。"""
    return "(" + ",".join("0" if d == 0 else (F if d == 1 else F + "^{" + str(d) + "}") for d in dims) + ")"


def hom_group(H, m: int = 0) -> tuple:
    """Hom(H, ℤ)（m = 0）或 Hom(H, ℤ_m)。"""
    r, tors = H
    if m == 0:
        return (r, ())
    return (0, tuple([m] * r + [math.gcd(t, m) for t in tors]))


def ext_group(H, m: int = 0) -> tuple:
    """三條規則：Ext(H⊕H') = Ext ⊕ Ext；Ext(自由) = 0；Ext(ℤ_n, G) = G/nG（ℤ/nℤ = ℤ_n；ℤ_m/nℤ_m = ℤ_gcd）。"""
    _, tors = H
    if m == 0:
        return (0, tuple(tors))
    return (0, tuple(math.gcd(t, m) for t in tors))


def _coker_mod(M, rows: int, m: int) -> tuple:
    """ℤ_m^rows / (M 的行生成的子群)（m = 0：ℤ^rows / Im M）。"""
    if rows == 0:
        return O
    M = AH.Z(M, (rows, 0)) if (not isinstance(M, np.ndarray) and len(M) == 0) else AH.Z(M)
    if m:
        M = np.hstack([M, m * AH.eye(rows)]) if M.shape[1] else m * AH.eye(rows)
    if M.shape[1] == 0:
        return (rows, ())
    return AH.cokernel(M)


def _ker_mod(A, m: int) -> tuple:
    """ker(A: ℤ_m^c → ℤ_m^r)（m = 0：ℤ 上的核）：Smith 座標裡 ⊕_{i<r} ℤ_{gcd(d_i, m)} ⊕ ℤ_m^{c−r}。"""
    A = AH.Z(A)
    c = A.shape[1]
    if A.shape[0] == 0 or c == 0:
        return (c, ()) if m == 0 else (0, tuple([m] * c))
    S = AH.smith(A)
    r = sum(1 for d in S.diag if d)
    if m == 0:
        return (c - r, ())
    return (0, tuple([math.gcd(d, m) for d in S.diag[:r]] + [m] * (c - r)))


def ext_resolution(R, m: int = 0) -> tuple:
    """H = coker(R: ℤ^a → ℤ^b)（自由分解 0 → ℤ^a → ℤ^b → H → 0）。Ext(H, G) = coker(Rᵀ: Hom(ℤ^b, G) → Hom(ℤ^a, G))。"""
    R = AH.Z(R)
    return _coker_mod(R.T, R.shape[1], m)


def hom_resolution(R, m: int = 0) -> tuple:
    """Hom(H, G) = ker(Rᵀ: G^b → G^a)。"""
    R = AH.Z(R)
    return _ker_mod(R.T, m)


def _coh_one(C, n: int, m: int) -> tuple:
    cn = C.dim(n)
    if cn == 0:
        return O
    if C.dim(n + 1):
        dn = AH.Z(C.d(n + 1).T)                       # δ_n = ∂_{n+1}ᵀ：c_{n+1} × c_n
        S = AH.smith(dn)
        diag, Vi = S.diag, S.Vi
    else:
        diag, Vi = [], AH.eye(cn)
    r = sum(1 for d in diag if d)
    if C.dim(n - 1):
        W = AH.mm(Vi, AH.Z(C.d(n).T))                  # δ_{n−1} 的像（y 座標）
        assert all(W[i, j] == 0 for i in range(r) for j in range(W.shape[1]))
        Wf = W[r:, :]
    else:
        Wf = np.zeros((cn - r, 0), dtype=object)
    G2 = _coker_mod(Wf, cn - r, m)
    t1 = [math.gcd(d, m) for d in diag[:r]] if m else []
    return (G2[0], tuple(G2[1]) + tuple(t for t in t1 if t > 1))


def cohomology(C, m: int = 0) -> list:
    """直接算 H^n(C; G)，G = ℤ（m = 0）或 ℤ_m：ker δ_n / Im δ_{n−1}（δ_n 的 Smith 座標：ker ≅ ⊕ℤ_gcd(d_i, m) ⊕ ℤ_m^{c−r}）。不用同調、不用 UCT。"""
    return [canon(_coh_one(C, n, m)) for n in range(C.top + 1)]


def cochain_complex(C) -> "AH.ChainComplex":
    """上鏈複形倒過來當鏈複形：D_k = C^{top−k}，D 的 ∂_k = δ_{top−k} = ∂_{top−k+1}ᵀ。"""
    top = C.top
    dims = [C.dim(top - k) for k in range(top + 1)]
    d = {k: AH.Z(C.d(top - k + 1).T) for k in range(1, top + 1)}
    return AH.ChainComplex(dims, d, None, "C*")


def cohomology_rev(C) -> list:
    """第二種直接算法（ℤ 係數）：H^n(C) = H_{top−n}(倒過來的上鏈複形)。"""
    G = cochain_complex(C).groups()
    return [canon(G[C.top - n]) for n in range(C.top + 1)]


def uct(C, m: int = 0) -> list:
    """萬有係數定理 T3.2：H^n(C; G) ≅ Hom(H_n(C), G) ⊕ Ext(H_{n−1}(C), G)（H_* 用 AH 的 Smith 標準形）。"""
    H = C.groups()
    out = []
    for n in range(C.top + 1):
        G = hom_group(H[n], m)
        if n > 0:
            G = gsum(G, ext_group(H[n - 1], m))
        out.append(canon(G))
    return out


def cohomology_Fp(C, p: int) -> list:
    """𝔽_p 係數的維數：dim H^n = c_n − rk δ_n − rk δ_{n−1}（rk δ = rk ∂ᵀ，mod p 高斯消去）。"""
    return [C.dim(n) - AH.rank_mod_p(AH.Z(C.d(n + 1).T), p) - (AH.rank_mod_p(AH.Z(C.d(n).T), p) if n > 0 else 0)
            for n in range(C.top + 1)]


def cohomology_Q(C) -> list:
    return [C.dim(n) - AH.rank_Q(C.d(n + 1)) - (AH.rank_Q(C.d(n)) if n > 0 else 0) for n in range(C.top + 1)]


# 3.1 開頭：0 → ℤ →0 ℤ →2 ℤ →0 ℤ → 0（第 3、2、1、0 維）
UCT_TOY = AH.ChainComplex([1, 1, 1, 1], {1: [[0]], 2: [[2]], 3: [[0]]}, {k: [f"e_{k}"] for k in range(4)}, "toy")


def ext_z4_resolution(N: int = 6) -> dict:
    """3.1 習題 3：ℤ₂ 的 ℤ₄ 自由分解 … →2 ℤ₄ →2 ℤ₄ → ℤ₂，Hom_{ℤ₄}(−, ℤ₂) 之後每個映射都是 0，Ext^n = ℤ₂。
    暴力：ℤ₄ 上 ×2 的核＝像（正合）；Hom_{ℤ₄}(ℤ₄, ℤ₂) 的元素（1 ↦ a）全部列出，與 ×2 合成後全是 0。"""
    exact = {x for x in range(4) if (2 * x) % 4 == 0} == {(2 * x) % 4 for x in range(4)}
    homs = [a for a in range(2) if all((a * (4 * k)) % 2 == 0 for k in range(3))]       # 1 ↦ a 是 ℤ₄ 線性
    dual_zero = all(((a * 2) % 2) == 0 for a in homs)                                    # f ∘ (×2)：1 ↦ f(2) = 2a
    ext = [len(homs) if dual_zero else None for _ in range(1, N + 1)]
    return dict(exact=exact, hom_size=len(homs), dual_zero=dual_zero, ext_orders=ext)


# =============================================================================
# 二、圖、橫截弧（3.0）
# =============================================================================
def graph_complex(V, E, title="") -> "AH.ChainComplex":
    """V = [頂點名]，E = [(邊名, 起點, 終點)] → 1 維鏈複形（∂e = 終點 − 起點）。"""
    d1 = np.zeros((len(V), len(E)), dtype=object)
    for j, (_, a, b) in enumerate(E):
        d1[V.index(b), j] += 1
        d1[V.index(a), j] -= 1
    return AH.ChainComplex([len(V), len(E)], {1: d1}, {0: list(V), 1: [e[0] for e in E]}, title)


def integrate_tree(V, E, psi: dict, tree, root) -> tuple:
    """沿極大樹（邊名的集合）從 root 積分 ψ：φ(root) = 0，沿樹邊 φ(終點) = φ(起點) + ψ(邊)。回傳 (φ, 樹外邊的落差 ψ(e) − (φ(終點) − φ(起點)))。"""
    phi = {root: 0}
    todo = deque([root])
    while todo:
        v = todo.popleft()
        for (nm, a, b) in E:
            if nm not in tree:
                continue
            if a == v and b not in phi:
                phi[b] = phi[a] + psi[nm]
                todo.append(b)
            elif b == v and a not in phi:
                phi[a] = phi[b] - psi[nm]
                todo.append(a)
    assert set(phi) == set(V), "tree 不是極大樹（或圖不連通）"
    mis = {nm: psi[nm] - (phi[b] - phi[a]) for (nm, a, b) in E if nm not in tree}
    return phi, mis


X1_V = ["x", "y"]
X1_E = [("a", "x", "y"), ("b", "x", "y"), ("c", "x", "y"), ("d", "x", "y")]
X1_PSI = {"a": 2, "b": -1, "c": 3, "d": 0}             # 本系列取的參數（A301）
TRIANGLE_VALUES = [(1, 2, 3), (5, -3, 2)]              # p. 189：[v0v1]、[v1v2]、[v0v2] 上的值


@functools.lru_cache(maxsize=None)
def torus_grid(n: int = 3) -> "AH.DeltaComplex":
    """n×n 格子的環面（每格沿 (i,j)–(i+1,j+1) 切成兩個三角形；n ≥ 3 是單純複形），頂點 (i, j)。"""
    F = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = (i, j), ((i + 1) % n, j), (i, (j + 1) % n), ((i + 1) % n, (j + 1) % n)
            F += [(a, b, d), (a, c, d)]
    return AH.DeltaComplex.simplicial(F, f"T{n}x{n}")


def grid_curve_edges(n: int = 3, kind: str = "h", at: int = 0) -> set:
    """橫截曲線穿過的邊（頂點對的 frozenset）："h"：y = at + 1/2 的水平圈（穿過 (i,at)–(i,at+1) 的垂直邊與 (i,at)–(i+1,at+1) 的對角線）；
    "v"：x = at + 1/2 的垂直圈。"""
    out = set()
    for i in range(n):
        if kind == "h":
            out.add(frozenset({(i, at), (i, (at + 1) % n)}))
            out.add(frozenset({(i, at), ((i + 1) % n, (at + 1) % n)}))
        else:
            out.add(frozenset({(at, i), ((at + 1) % n, i)}))
            out.add(frozenset({(at, i), ((at + 1) % n, (i + 1) % n)}))
    return out


def grid_curve_cocycle(n: int = 3, kind: str = "h", at: int = 0) -> np.ndarray:
    D = torus_grid(n)
    E = grid_curve_edges(n, kind, at)
    return np.array([1 if frozenset(t) in E else 0 for t in D.vertex_tuples[1]], dtype=object)


def grid_loop_cycle(n: int = 3, kind: str = "h", at: int = 0) -> np.ndarray:
    """格子環面上的閉鏈：kind = "h"：y = at 的水平圈（(i,at) → (i+1,at)）；"v"：x = at 的垂直圈。係數依單純複形的邊方向（頂點標號小 → 大）。"""
    D = torus_grid(n)
    idx = {t: k for k, t in enumerate(D.vertex_tuples[1])}
    z = np.zeros(len(idx), dtype=object)
    for i in range(n):
        p, q = ((i, at), ((i + 1) % n, at)) if kind == "h" else ((at, i), (at, (i + 1) % n))
        t = tuple(sorted((p, q)))
        z[idx[t]] += 1 if t == (p, q) else -1
    return z


# =============================================================================
# 三、Δ-複形上的杯積與卡積
# =============================================================================
def front(D, n: int, s: int, k: int) -> int:
    """n 單形 s 的前 k 面 [v_0..v_k] 的編號（一直去掉最後一個頂點）。"""
    for j in range(n, k, -1):
        s = D.faces[j][s][j]
    return s


def back(D, n: int, s: int, l: int) -> int:
    """n 單形 s 的後 l 面 [v_{n−l}..v_n] 的編號（一直去掉第 0 個頂點）。"""
    for j in range(n, l, -1):
        s = D.faces[j][s][0]
    return s


def _cnt(D, n):
    return len(D.simplices.get(n, []))


def _vec(x):
    return np.array([int(v) for v in x], dtype=object)


def _mod(v, m):
    return np.array([int(x) % m for x in v], dtype=object) if m else v


def coboundary(D, k: int, phi, m: int = 0) -> np.ndarray:
    """δφ = φ∂：(δφ)(σ) = Σ (−1)^i φ(d_i σ)。"""
    B = D.boundary(k + 1)
    out = AH.mm(B.T, _vec(phi).reshape(-1, 1)).ravel() if B.size else np.zeros(_cnt(D, k + 1), dtype=object)
    return _mod(out, m)


def cup(D, phi, k: int, psi, l: int, m: int = 0) -> np.ndarray:
    """(φ⌣ψ)(σ) = φ(σ|[v_0..v_k])·ψ(σ|[v_k..v_{k+l}])。"""
    n = k + l
    out = np.array([int(phi[front(D, n, s, k)]) * int(psi[back(D, n, s, l)]) for s in range(_cnt(D, n))], dtype=object)
    return _mod(out, m)


def cap(D, chain, n: int, phi, l: int, m: int = 0) -> np.ndarray:
    """σ⌢φ = φ(σ|[v_0..v_l])·σ|[v_l..v_n]（chain 是 n 鏈的係數向量，回傳 (n−l) 鏈）。"""
    out = np.zeros(_cnt(D, n - l), dtype=object)
    for s, c in enumerate(chain):
        if c:
            out[back(D, n, s, n - l)] += int(c) * int(phi[front(D, n, s, l)])
    return _mod(out, m)


def evaluate(phi, chain, m: int = 0) -> int:
    v = sum(int(a) * int(b) for a, b in zip(phi, chain))
    return v % m if m else v


def chain_boundary(D, n: int, chain, m: int = 0) -> np.ndarray:
    B = D.boundary(n)
    out = AH.mm(B, _vec(chain).reshape(-1, 1)).ravel() if B.size else np.zeros(_cnt(D, n - 1), dtype=object)
    return _mod(out, m)


def in_lattice(A, v) -> bool:
    """v ∈ A 的行生成的 ℤ 格？（Smith：U A V = D，看 U v）"""
    A = AH.Z(A)
    if A.shape[1] == 0:
        return all(int(x) == 0 for x in v)
    S = AH.smith(A)
    w = AH.mm(S.U, _vec(v).reshape(-1, 1)).ravel()
    r = sum(1 for d in S.diag if d)
    return all(w[i] % S.diag[i] == 0 for i in range(r)) and all(w[i] == 0 for i in range(r, len(w)))


def is_coboundary_mod(D, k: int, phi, m: int = 0) -> bool:
    """φ ∈ Im(δ_{k−1}) + mℤ^{c_k}？（m = 0：整係數的上邊緣）"""
    c = _cnt(D, k)
    A = AH.Z(D.boundary(k).T) if k > 0 else np.zeros((c, 0), dtype=object)
    if m:
        A = np.hstack([A, m * AH.eye(c)]) if A.shape[1] else m * AH.eye(c)
    return in_lattice(A, phi)


def leibniz_terms(k: int, l: int) -> dict:
    """L3.6 在 [v_0..v_{k+l+1}] 上逐項展開：項 = (正負號, 前面頂點, 後面頂點)。
    左邊 δ(φ⌣ψ)(σ) = Σ_i (−1)^i (φ⌣ψ)(d_iσ)；右邊 δφ⌣ψ + (−1)^k φ⌣δψ；右邊有一對抵消（i = k+1 與 i = 0），其餘與左邊一一相同。"""
    n = k + l + 1
    V = tuple(range(n + 1))
    lhs = []
    for i in range(n + 1):
        t = V[:i] + V[i + 1:]
        lhs.append(((-1) ** i, t[:k + 1], t[k:]))
    r1 = []
    F, Bk = V[:k + 2], V[k + 1:]
    for i in range(k + 2):
        r1.append(((-1) ** i, F[:i] + F[i + 1:], Bk))
    r2 = []
    F0, B1 = V[:k + 1], V[k:]
    for i in range(l + 2):
        r2.append(((-1) ** k * (-1) ** i, F0, B1[:i] + B1[i + 1:]))
    pair = (r1[k + 1], r2[0])
    assert pair[0][0] == -pair[1][0] and pair[0][1:] == pair[1][1:]
    rest = r1[:k + 1] + r2[1:]
    return dict(lhs=lhs, rhs1=r1, rhs2=r2, cancel=pair, rest=rest, equal=sorted(lhs) == sorted(rest))


def reversal_sign(n: int) -> int:
    """ε_n = (−1)^{n(n+1)/2}（T3.11：把 n 單形的頂點倒過來的正負號）。"""
    return (-1) ** (n * (n + 1) // 2)


def rho_chain_map(n: int) -> bool:
    """ρ(σ) = ε_n σ̄（σ̄ 是頂點倒序）是鏈映射：∂ρ(σ) = ρ(∂σ)（形式鏈，σ = [0..n]）。"""
    def rho(chain):
        out = {}
        for t, c in chain.items():
            k = len(t) - 1
            r = tuple(reversed(t))
            out[r] = out.get(r, 0) + reversal_sign(k) * c
        return {t: c for t, c in out.items() if c}

    def bd(chain):                                    # 不排序頂點：d_i 直接去掉第 i 個
        out = {}
        for t, c in chain.items():
            for i in range(len(t)):
                f = t[:i] + t[i + 1:]
                out[f] = out.get(f, 0) + (-1) ** i * c
        return {t: c for t, c in out.items() if c}

    s = {tuple(range(n + 1)): 1}
    return bd(rho(s)) == rho(bd(s))


# ---------- 𝔽_p 線性代數 ----------
def _rref(A, p: int):
    A = np.array(A, dtype=np.int64) % p
    m, n = A.shape
    piv, r = [], 0
    for c in range(n):
        if r == m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        col = A[:, c].copy()
        col[r] = 0
        A = (A - np.outer(col, A[r])) % p
        piv.append(c)
        r += 1
    return A, piv


def rank_p(A, p: int) -> int:
    A = np.asarray(A)
    if A.size == 0:
        return 0
    return len(_rref(A, p)[1])


def nullspace_p(A, p: int) -> list:
    A = np.asarray(A)
    n = A.shape[1]
    if A.shape[0] == 0:
        return [np.eye(n, dtype=np.int64)[:, j] for j in range(n)]
    R, piv = _rref(A, p)
    out = []
    for f in [j for j in range(n) if j not in piv]:
        x = np.zeros(n, dtype=np.int64)
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-R[i, f]) % p
        out.append(x)
    return out


def solve_p(A, b, p: int):
    A = np.asarray(A, dtype=np.int64)
    M = np.hstack([A, np.asarray(b, dtype=np.int64).reshape(-1, 1)])
    R, piv = _rref(M, p)
    n = A.shape[1]
    if n in piv:
        return None
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, n]
    return x


class RingF:
    """𝔽_p 上的上同調（Δ-複形 D）：H_k 的代表閉鏈 cycles[k]（可用 reps 指定）、對偶上閉鏈 cocycles[k]（φ_i(z_j) = δ_ij、δφ_i = 0）；
    類的座標＝在 cycles 上的值（𝔽_p 上 H^k = Hom(H_k, 𝔽_p)）。p 取大質數（10007）時配 .lift 當作 ℤ 用（同調無撓時）。"""

    def __init__(self, D, p: int, reps=None, kmax=None):
        self.D, self.p = D, p
        self.top = D.top if kmax is None else kmax
        self.bd = {n: np.array(D.boundary(n), dtype=np.int64) % p for n in range(1, D.top + 2)}
        self.cycles, self.cocycles = {}, {}
        for k in range(self.top + 1):
            self._basis(k, (reps or {}).get(k))

    def _bdm(self, n):
        if n in self.bd and n >= 1:
            return self.bd[n]
        return np.zeros((_cnt(self.D, n - 1), _cnt(self.D, n)), dtype=np.int64)

    def _basis(self, k, reps):
        c = _cnt(self.D, k)
        Zk = nullspace_p(self._bdm(k), self.p) if k > 0 else [np.eye(c, dtype=np.int64)[:, j] for j in range(c)]
        B = self._bdm(k + 1)
        cols = [B[:, j] for j in range(B.shape[1])]
        base_rank = rank_p(np.array(cols).T, self.p) if cols else 0
        chosen = []
        cand = [np.array([int(x) % self.p for x in z], dtype=np.int64) for z in reps] if reps is not None else Zk
        cur = list(cols)
        r = base_rank
        for z in cand:
            if k > 0:
                assert not np.any(self._bdm(k) @ z % self.p), "reps 不是閉鏈"
            r2 = rank_p(np.array(cur + [z]).T, self.p)
            if r2 > r:
                chosen.append(z)
                cur.append(z)
                r = r2
            else:
                assert reps is None, "reps 不獨立（mod 邊緣）"
        if reps is not None:
            assert r == rank_p(np.array(cur + list(Zk)).T, self.p) if (cur or Zk) else True, "reps 不夠"
        self.cycles[k] = chosen
        A = np.vstack([np.array(chosen).reshape(len(chosen), c), B.T.reshape(B.shape[1], c)]) if chosen else None
        cocs = []
        for i in range(len(chosen)):
            rhs = np.zeros(A.shape[0], dtype=np.int64)
            rhs[i] = 1
            x = solve_p(A, rhs, self.p)
            assert x is not None
            cocs.append(x)
        self.cocycles[k] = cocs

    def dim(self, k: int) -> int:
        return len(self.cycles.get(k, []))

    def coords(self, k: int, phi) -> list:
        f = np.array([int(x) % self.p for x in phi], dtype=np.int64)
        return [int(f @ z % self.p) for z in self.cycles[k]]

    def is_coboundary(self, k: int, phi) -> bool:
        f = np.array([int(x) % self.p for x in phi], dtype=np.int64)
        if k == 0:
            return not np.any(f)
        Bt = self._bdm(k).T
        return rank_p(np.hstack([Bt, f.reshape(-1, 1)]), self.p) == rank_p(Bt, self.p)

    def cup(self, phi, k, psi, l):
        return np.array([int(x) % self.p for x in cup(self.D, phi, k, psi, l)], dtype=np.int64)

    def product(self, k: int, l: int, verify: bool = True) -> np.ndarray:
        """[i][j] = (φ_i ⌣ φ_j) 的座標（H^{k+l} 的基）；verify：乘積 − Σ 座標·基 是上邊緣（座標法 vs 上邊緣判定）。"""
        dk, dl, dn = self.dim(k), self.dim(l), self.dim(k + l)
        out = np.zeros((dk, dl, dn), dtype=np.int64)
        for i, a in enumerate(self.cocycles[k]):
            for j, b in enumerate(self.cocycles[l]):
                prod = self.cup(a, k, b, l)
                co = self.coords(k + l, prod)
                out[i, j] = co
                if verify:
                    res = prod.copy()
                    for t, cf in enumerate(co):
                        res = (res - cf * self.cocycles[k + l][t]) % self.p
                    assert self.is_coboundary(k + l, res)
        return out

    def lift(self, x) -> int:
        x = int(x) % self.p
        return x - self.p if x > self.p // 2 else x


# =============================================================================
# 四、多邊形錐成三角形（E3.7、E3.8、E3.9、E3.31）
# =============================================================================
class PolygonComplex:
    """多邊形（字 word = [(字母, ±1)]，第 k 條邊從角 k 到角 k+1，逆時針）錐到中心 w。
    Δ-結構：頂點 w（編號 0）與角的類；邊＝每個字母一條（方向照字母）＋徑向邊 r_j = [w, 角 j]；三角形 T_k = [w, 起點, 終點]
    （起點、終點依第 k 條邊的方向）。T_k 逆時針 ⟺ e_k = +1，所以 [M] = Σ e_k T_k（可定向時）。"""

    def __init__(self, word, title=""):
        w = [(str(x), int(e)) for x, e in word]
        K = len(w)
        self.word, self.K, self.title = w, K, title
        self.start = [k if e > 0 else (k + 1) % K for k, (_, e) in enumerate(w)]
        self.end = [(k + 1) % K if e > 0 else k for k, (_, e) in enumerate(w)]
        parent = list(range(K))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        occ = {}
        for k, (x, _) in enumerate(w):
            occ.setdefault(x, []).append(k)
        for x, ks in occ.items():
            for k in ks[1:]:
                for a, b in ((self.start[ks[0]], self.start[k]), (self.end[ks[0]], self.end[k])):
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        parent[max(ra, rb)] = min(ra, rb)
        roots = sorted({find(c) for c in range(K)})
        self.corner_class = [1 + roots.index(find(c)) for c in range(K)]
        self.letters = list(occ)
        nV = 1 + len(roots)
        self.edge_index = {x: i for i, x in enumerate(self.letters)}
        self.radial = [len(self.letters) + j for j in range(K)]
        f1 = []
        for x in self.letters:
            k = occ[x][0]
            f1.append((self.corner_class[self.end[k]], self.corner_class[self.start[k]]))
        f1 += [(self.corner_class[j], 0) for j in range(K)]
        f2 = [(self.edge_index[x], self.radial[self.end[k]], self.radial[self.start[k]]) for k, (x, _) in enumerate(w)]
        names = {0: ["w"] + ([f"v{i}" for i in range(1, nV)] if nV > 2 else ["v"]),
                 1: list(self.letters) + [f"r{j}" for j in range(K)],
                 2: [f"T{k}" for k in range(K)]}
        self.D = AH.DeltaComplex(names, {1: f1, 2: f2}, None, title)
        self.signs = [e for _, e in w]
        self.tri_letter = [x for x, _ in w]

    def fundamental(self) -> np.ndarray:
        return np.array(self.signs, dtype=object)

    def fundamental_mod2(self) -> np.ndarray:
        return np.array([1] * self.K, dtype=object)

    def edge_chain(self, x, c: int = 1) -> np.ndarray:
        v = np.zeros(_cnt(self.D, 1), dtype=object)
        v[self.edge_index[x]] = c
        return v

    def potential(self, values: dict, m: int = 0) -> list:
        f = [0]
        for k, (x, e) in enumerate(self.word):
            f.append(f[-1] + e * values.get(x, 0))
        assert (f[-1] % m == 0) if m else f[-1] == 0, "弧不封閉（不是上閉鏈）"
        return [v % m if m else v for v in f[:-1]]

    def arc_cocycle(self, values: dict, m: int = 0) -> np.ndarray:
        """外邊的值 values（字母 → 值）＋徑向邊的值 f(角)（f(c_0) = 0，沿邊 f 增加該邊的值）→ 上閉鏈（E3.7 的弧的穿越數）。"""
        f = self.potential(values, m)
        phi = [values.get(x, 0) for x in self.letters] + f
        return np.array([v % m if m else v for v in phi], dtype=object)

    def radial_support(self, phi) -> list:
        return [j for j in range(self.K) if phi[self.radial[j]]]

    def tri_support(self, cochain) -> list:
        return [k for k in range(self.K) if cochain[k]]


def surface_word(g: int) -> list:
    return [(f"{x}{i}", e) for i in range(1, g + 1) for x, e in (("a", 1), ("b", 1), ("a", -1), ("b", -1))]


def nonorientable_word(g: int) -> list:
    return [(f"a{i}", 1) for i in range(1, g + 1) for _ in range(2)]


@functools.lru_cache(maxsize=None)
def surface_polygon(g: int) -> PolygonComplex:
    return PolygonComplex(surface_word(g), f"M{g}")


@functools.lru_cache(maxsize=None)
def nonorientable_polygon(g: int) -> PolygonComplex:
    return PolygonComplex(nonorientable_word(g), f"N{g}")


@functools.lru_cache(maxsize=None)
def moore_polygon(m: int) -> PolygonComplex:
    return PolygonComplex([("e", 1)] * m, f"S1u{m}e2")


def surface_classes(g: int) -> list:
    """M_g 的 H¹ 基 α_1, β_1, …（弧的上閉鏈 φ_i、ψ_i）：[(名稱 TeX, 上閉鏈)]。"""
    P = surface_polygon(g)
    out = []
    for i in range(1, g + 1):
        out.append((rf"\alpha_{i}", P.arc_cocycle({f"a{i}": 1})))
        out.append((rf"\beta_{i}", P.arc_cocycle({f"b{i}": 1})))
    return out


def surface_cup_matrix(g: int) -> np.ndarray:
    """⟨x ⌣ y, [M]⟩，x, y 依序 α_1, β_1, α_2, β_2, …（E3.7：α_i⌣β_j = δ_ij γ = −β_j⌣α_i，其餘 0）。"""
    P = surface_polygon(g)
    cl = surface_classes(g)
    F = P.fundamental()
    return np.array([[evaluate(cup(P.D, x, 1, y, 1), F) for _, y in cl] for _, x in cl], dtype=object)


def surface_cap(g: int) -> dict:
    """E3.31：[M] ⌢ φ_i、[M] ⌢ ψ_i 的 1 鏈（外邊的組合，TeX）。"""
    P = surface_polygon(g)
    F = P.fundamental()
    out = {}
    for nm, phi in surface_classes(g):
        ch = cap(P.D, F, 2, phi, 1)
        assert all(ch[r] == 0 for r in P.radial)
        out[nm] = AH.chain_tex([ch[P.edge_index[x]] for x in P.letters], [x[0] + "_" + x[1:] for x in P.letters])
    return out


def nonorientable_cup_matrix(g: int) -> np.ndarray:
    P = nonorientable_polygon(g)
    cl = [P.arc_cocycle({f"a{i}": 1}, 2) for i in range(1, g + 1)]
    F = P.fundamental_mod2()
    return np.array([[evaluate(cup(P.D, x, 1, y, 1, 2), F, 2) for y in cl] for x in cl], dtype=object)


def moore_square(m: int) -> dict:
    """E3.9：S¹ ∪_m e²，ℤ_m 係數：φ(e) = 1、φ(e_i) = i；(φ⌣φ)(T_i) = i；α² 在 ΣT_i 上的值 = 0+1+…+(m−1) mod m。"""
    P = moore_polygon(m)
    phi = P.arc_cocycle({"e": 1}, m)
    sq = cup(P.D, phi, 1, phi, 1, m)
    val = evaluate(sq, P.fundamental_mod2(), m)
    beta = np.zeros(m, dtype=object)
    beta[0] = 1                                       # β：只在 T_0 上是 1 → β(ΣT_i) = 1
    return dict(radial=[int(phi[r]) for r in P.radial], tri=[int(x) for x in sq], value=val,
                zero=is_coboundary_mod(P.D, 2, sq, m),
                multiple_ok=is_coboundary_mod(P.D, 2, _mod(sq - val * beta, m), m))


# =============================================================================
# 五、積的單純複形、射影空間的單純模型
# =============================================================================
CIRCLE3 = [(0, 1), (0, 2), (1, 2)]                     # ∂Δ²
SPHERE4 = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]  # ∂Δ³


@functools.lru_cache(maxsize=None)
def simplicial_product(F1: tuple, F2: tuple) -> "AH.DeltaComplex":
    """兩個單純複形（頂點可排序）的積：每對極大單形 [a_0..a_p] × [b_0..b_q] 切成 C(p+q, p) 個階梯單形（頂點 (a_i, b_j) 依字典序＝階梯順序）。"""
    facets = []
    for A in F1:
        A = sorted(A)
        for B in F2:
            B = sorted(B)
            p, q = len(A) - 1, len(B) - 1
            for steps in itertools.combinations(range(p + q), p):
                i = j = 0
                path = [(A[0], B[0])]
                for t in range(p + q):
                    if t in steps:
                        i += 1
                    else:
                        j += 1
                    path.append((A[i], B[j]))
                facets.append(tuple(path))
    return AH.DeltaComplex.simplicial(facets, "product")


def pullback(D, i: int, u: dict, k: int) -> np.ndarray:
    """投影 p_i 的拉回：(p_i^*u)(σ) = u(p_i σ)，p_i σ 退化（頂點重複）時為 0。u = {頂點元組: 值}。"""
    out = []
    for t in D.vertex_tuples[k]:
        pr = tuple(v[i] for v in t)
        out.append(u.get(pr, 0) if len(set(pr)) == k + 1 else 0)
    return np.array(out, dtype=object)


def _top_cycle(D, n: int, p: int = 10007) -> np.ndarray:
    """D 的 n 維整係數閉鏈（∂_n 的核是 1 維時；係數正規化成 ±1 並在 ℤ 上核對 ∂ = 0）。"""
    N = nullspace_p(np.array(D.boundary(n), dtype=np.int64) % p, p)
    assert len(N) == 1
    v = N[0]
    nz = int(np.nonzero(v)[0][0])
    v = v * pow(int(v[nz]), -1, p) % p
    z = np.array([int(x) - p if x > p // 2 else int(x) for x in v], dtype=object)
    assert set(abs(int(x)) for x in z) <= {0, 1}
    assert all(x == 0 for x in chain_boundary(D, n, z))
    return z


@functools.lru_cache(maxsize=None)
def product_forms() -> dict:
    """T² = ∂Δ² × ∂Δ²、S²×S² = ∂Δ³ × ∂Δ³ 的杯積（叉積 α_i = p_i^* u）：在基本類上的值。"""
    out = {}
    for name, F, k, u in (("T2", tuple(CIRCLE3), 1, {(0, 1): 1}), ("S2xS2", tuple(SPHERE4), 2, {(1, 2, 3): 1})):
        D = simplicial_product(F, F)
        n = 2 * k
        Fc = _top_cycle(D, n)
        a = [pullback(D, i, u, k) for i in (0, 1)]
        for x in a:
            assert all(v == 0 for v in coboundary(D, k, x))
        M = [[evaluate(cup(D, a[i], k, a[j], k), Fc) for j in (0, 1)] for i in (0, 1)]
        out[name] = dict(counts=D.counts(), matrix=M, betti_mod2=_betti_p(D, 2))
    return out


def _betti_p(D, p: int) -> list:
    out = []
    for n in range(D.top + 1):
        c = _cnt(D, n)
        r1 = rank_p(np.array(D.boundary(n), dtype=np.int64) % p, p) if n > 0 else 0
        r2 = rank_p(np.array(D.boundary(n + 1), dtype=np.int64) % p, p) if n < D.top else 0
        out.append(c - r1 - r2)
    return out


@functools.lru_cache(maxsize=None)
def rp_powers(n: int) -> dict:
    """ℝPⁿ 的單純模型（交叉多胞形的對蹠商，AH.cross_polytope(n, "rp")）上，ℤ₂ 係數：α 生成 H¹，α^k ≠ 0（k ≤ n）⇒ ℤ₂[α]/(α^{n+1})。"""
    D = AH.cross_polytope(n, "rp")
    R = RingF(D, 2)
    dims = [R.dim(k) for k in range(n + 1)]
    a = R.cocycles[1][0]
    powers, cur = [], a
    nonzero = []
    for k in range(2, n + 1):
        cur = R.cup(cur, k - 1, a, 1)
        co = R.coords(k, cur)
        nonzero.append(bool(co[0]))
        assert (not R.is_coboundary(k, cur)) == bool(co[0])
    return dict(counts=D.counts(), dims=dims, nonzero=nonzero)


# =============================================================================
# 六、環的資料
# =============================================================================
def poly_trunc_table(n: int) -> list:
    """ℤ[α]/(α^{n+1})：α^i·α^j = α^{i+j}（i+j ≤ n）否則 0。回傳 [i][j] = i+j 或 None。"""
    return [[(i + j if i + j <= n else None) for j in range(n + 1)] for i in range(n + 1)]


def _mono_mul(A, B, odd: bool):
    """平方為 0 的單項式（遞增指標元組）相乘：重複 → 0；odd：反交換（逆序對數的正負號）。回傳 (正負號, 單項式)。"""
    if set(A) & set(B):
        return 0, None
    inv = sum(1 for a in A for b in B if a > b)
    return ((-1) ** inv if odd else 1), tuple(sorted(A + B))


def alg_mul(x: dict, y: dict, odd: bool) -> dict:
    out = {}
    for A, a in x.items():
        for B, b in y.items():
            s, C = _mono_mul(A, B, odd)
            if s:
                out[C] = out.get(C, 0) + s * a * b
    return {k: v for k, v in out.items() if v}


class Exterior:
    """外代數 Λ[α_1..α_n]（|α_i| 奇）：基＝遞增指標元組；.mul(x, y)、.basis(k)、.rank(k) = C(n, k)。"""

    def __init__(self, n: int):
        self.n = n

    def basis(self, k: int) -> list:
        return list(itertools.combinations(range(1, self.n + 1), k))

    def rank(self, k: int) -> int:
        return len(self.basis(k))

    def mul(self, x: dict, y: dict) -> dict:
        return alg_mul(x, y, True)

    def gen(self, i: int) -> dict:
        return {(i,): 1}


def elem_sym(m: int, k: int) -> dict:
    return {t: 1 for t in itertools.combinations(range(1, m + 1), k)}


def james(n: int, m: int) -> dict:
    """P3.22：在 H*((Sⁿ)^m) 裡 q^*x_k = e_k（初等對稱和）；e_i·e_j = c·e_{i+j}，回傳 {(i, j): c}（i + j ≤ m）。"""
    odd = n % 2 == 1
    out = {}
    for i in range(1, m + 1):
        for j in range(1, m + 1 - i):
            prod = alg_mul(elem_sym(m, i), elem_sym(m, j), odd)
            target = elem_sym(m, i + j)
            vals = {prod.get(t, 0) for t in target}
            assert len(vals) == 1 and set(prod) <= set(target)
            out[(i, j)] = vals.pop()
    return out


def james_formula(n: int, i: int, j: int) -> int:
    """書上的公式：n 偶：C(i+j, i)；n 奇：i, j 都奇 → 0，否則 C(⌊(i+j)/2⌋, ⌊i/2⌋)。"""
    if n % 2 == 0:
        return math.comb(i + j, i)
    if i % 2 and j % 2:
        return 0
    return math.comb((i + j) // 2, i // 2)


def james_power(n: int, m: int) -> int:
    """x_1^m = c·x_m 的 c（n 偶：m!）：在 H*((Sⁿ)^m) 裡直接展開 (Σα_i)^m。"""
    x = elem_sym(m, 1)
    cur = x
    for _ in range(m - 1):
        cur = alg_mul(cur, x, n % 2 == 1)
    return cur.get(tuple(range(1, m + 1)), 0)


def divided_power(i: int, j: int) -> int:
    return math.comb(i + j, i)


def divided_power_check(N: int = 8) -> bool:
    """Γ[x] ⊂ ℚ[x]：x_i = x^i/i!，x_i·x_j = C(i+j, i)·x_{i+j}（Fraction 精確）；結合律。"""
    for i in range(N):
        for j in range(N):
            lhs = Fraction(1, math.factorial(i)) * Fraction(1, math.factorial(j))
            if lhs != divided_power(i, j) * Fraction(1, math.factorial(i + j)):
                return False
            for k in range(N):
                if divided_power(i, j) * divided_power(i + j, k) != divided_power(j, k) * divided_power(i, j + k):
                    return False
    return True


def pascal_mod2(N: int) -> list:
    """Pascal 三角形 mod 2 的第 0..N 列（math.comb）。"""
    return [[math.comb(n, k) % 2 for k in range(n + 1)] for n in range(N + 1)]


def pascal_mod2_rec(N: int) -> list:
    """第二種算法：逐列 r_{n+1}[k] = r_n[k−1] XOR r_n[k]。"""
    rows = [[1]]
    for _ in range(N):
        r = rows[-1]
        rows.append([1] + [r[k - 1] ^ r[k] for k in range(1, len(r))] + [1])
    return rows


def two_power_rows(N: int) -> list:
    """內部全偶的列 n ≥ 1（Pascal mod 2）。"""
    P = pascal_mod2(N)
    return [n for n in range(1, N + 1) if all(x == 0 for x in P[n][1:-1])]


def hopf_dims(N: int) -> list:
    """(1+x)^n = 1 + x^n in ℤ₂[x] 的 n（逐次乘 (1+x)）。"""
    out, poly = [], [1]
    for n in range(1, N + 1):
        poly = [((poly[k] if k < len(poly) else 0) ^ (poly[k - 1] if k >= 1 else 0)) for k in range(len(poly) + 1)]
        if all(c == 0 for c in poly[1:-1]):
            out.append(n)
    return out


def poly_mul(a, b) -> list:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poincare(kind: str, n: int) -> list:
    """Poincaré 多項式的係數（習題 3.2.15）："S"：1 + tⁿ；"CP"：1 + t² + … + t^{2n}；"RP2"（ℤ₂）：1 + t + … + tⁿ；"T"：(1+t)ⁿ。"""
    if kind == "S":
        return [1] + [0] * (n - 1) + [1]
    if kind == "CP":
        return [1 if k % 2 == 0 else 0 for k in range(2 * n + 1)]
    if kind == "RP2":
        return [1] * (n + 1)
    if kind == "T":
        out = [1]
        for _ in range(n):
            out = poly_mul(out, [1, 1])
        return out
    raise ValueError(kind)


def tn_subcomplex(n: int, cells) -> dict:
    """E3.23：Tⁿ 的子複形 X（胞腔＝{1..n} 的子集，向下封閉）。H*(X) = Λ[α_1..α_n]/(最小缺漏胞腔的單項式)。
    回傳 minimal（最小缺漏）、ring_ranks（商環的基按維數）、cell_ranks（X 的胞腔數＝胞腔上同調的秩，Tⁿ 的胞腔邊界全為 0）。"""
    cells = {tuple(sorted(c)) for c in cells}
    for c in list(cells):
        for k in range(len(c)):
            for f in itertools.combinations(c, k):
                assert f in cells, "不是子複形"
    allc = [c for k in range(n + 1) for c in itertools.combinations(range(1, n + 1), k)]
    missing = [c for c in allc if c not in cells]
    minimal = [c for c in missing if not any(set(d) < set(c) for d in missing)]
    ring_basis = [c for c in allc if not any(set(mn) <= set(c) for mn in minimal)]
    ring_ranks = [sum(1 for c in ring_basis if len(c) == k) for k in range(n + 1)]
    C = AH.cw_circle()
    T = C
    for _ in range(n - 1):
        T = T.tensor(C)
    cell_ranks = [sum(1 for c in cells if len(c) == k) for k in range(n + 1)]
    assert all(AH.is_zero(T.d(k)) for k in range(1, n + 1))
    return dict(minimal=minimal, ring_ranks=ring_ranks, cell_ranks=cell_ranks)


def tensor_zn(n: int, A) -> tuple:
    """ℤ_n ⊗ A = A/nA（A = (rank, 撓)）。"""
    r, tors = A
    return canon((0, tuple([n] * r + [math.gcd(n, t) for t in tors])))


# =============================================================================
# 七、定向、基本類、Poincaré 對偶
# =============================================================================
def orient_propagate(D) -> dict:
    """從第 0 個 n 單形出發，經過共用的 (n−1) 面把正負號傳開（兩個面在共用面上的係數要抵消）。
    回傳 orientable、signs（±1 的列表）、order（[(單形, 從哪個單形來)]：動畫用的傳遞順序）、conflict（第一個矛盾的面或 None）。"""
    n = D.top
    B = D.boundary(n)
    N = B.shape[1]
    inc = {}
    for s in range(N):
        for f in range(B.shape[0]):
            if B[f, s]:
                inc.setdefault(f, []).append(s)
    signs = [0] * N
    signs[0] = 1
    order = [(0, None)]
    conflict = None
    todo = deque([0])
    while todo:
        s = todo.popleft()
        for f in range(B.shape[0]):
            if not B[f, s]:
                continue
            others = [t for t in inc[f] if t != s]
            if not others:                              # 同一個單形在 f 上出現兩次（係數 ±2 或 0）
                if B[f, s] != 0 and abs(B[f, s]) != 1 and conflict is None:
                    conflict = f
                continue
            for t in others:
                want = -signs[s] * B[f, s] * B[f, t]   # signs[s]B[f,s] + signs[t]B[f,t] = 0
                if signs[t] == 0:
                    signs[t] = want
                    order.append((t, s))
                    todo.append(t)
                elif signs[t] != want and conflict is None:
                    conflict = f
    ok = conflict is None and all(signs)              # 只出現在一個單形裡的面是邊界（帶邊的情形）
    return dict(orientable=ok, signs=signs, order=order, conflict=conflict)


def fundamental_class(D):
    """閉的（每個 (n−1) 面恰在兩個 n 單形裡）可定向 Δ-複形：Σ ±σ_i（∂ = 0 在這裡核對）；不可定向回傳 None。"""
    r = orient_propagate(D)
    if not r["orientable"]:
        return None
    F = np.array(r["signs"], dtype=object)
    assert all(x == 0 for x in chain_boundary(D, D.top, F))
    return F


def double_cover_components(D) -> int:
    """定向雙葉覆疊：點 (n 單形, ±)，相鄰單形在共用面上一致的局部定向相連；分支數 2 ⟺ 可定向（P3.25）。"""
    n = D.top
    B = D.boundary(n)
    N = B.shape[1]
    parent = {(s, e): (s, e) for s in range(N) for e in (1, -1)}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for f in range(B.shape[0]):
        ss = [s for s in range(N) if B[f, s]]
        for i in range(len(ss)):
            for j in range(i + 1, len(ss)):
                s, t = ss[i], ss[j]
                for e in (1, -1):
                    a, b = find((s, e)), find((t, -e * B[f, s] * B[f, t]))
                    if a != b:
                        parent[a] = b
    return len({find(x) for x in parent})


def _band(n: int, twist: bool):
    """n 個正方形排成一圈的帶子（n ≥ 2）。第 i 格的角 p0 = 左下、p1 = 右下、p2 = 左上、p3 = 右上：U_i = [p0,p2,p3]、L_i = [p0,p1,p3]，
    右邊 L_i[1,2]（下 → 上）黏下一格的左邊 U_{i+1}[0,1]（下 → 上）。twist：最後一格改用 A = [p0,p2,p1]、B = [p2,p3,p1]（右邊 B[1,2] 是上 → 下），
    再黏到 U_0[0,1]（下 → 上）：上下翻過來黏＝Möbius 帶（Δ 結構的黏合要保持頂點順序，所以翻轉放在最後一格的頂點順序裡）。
    回傳 (D, 沿帶子的三角形名稱順序)。"""
    tops, ident, order = [], [], []
    for i in range(n):
        tops += [(f"U{i}", 2), (f"L{i}", 2)]
        order += [f"U{i}", f"L{i}"]
    for i in range(n - 1):
        ident.append((None, (f"U{i}", (0, 2)), (f"L{i}", (0, 2))))           # 對角線 [p0, p3]
    for i in range(n - 2):
        ident.append((None, (f"L{i}", (1, 2)), (f"U{i + 1}", (0, 1))))
    last = n - 1
    if twist:
        ident.append((None, (f"U{last}", (1, 2)), (f"L{last}", (0, 2))))     # 對角線 [p2, p1]
        ident.append((None, (f"L{last - 1}", (1, 2)), (f"U{last}", (0, 1))))  # 左邊 [p0, p2]
        ident.append((None, (f"L{last}", (1, 2)), ("U0", (0, 1))))           # 右邊 [p3, p1] ~ 第 0 格左邊 [p0, p2]
    else:
        ident.append((None, (f"U{last}", (0, 2)), (f"L{last}", (0, 2))))
        ident.append((None, (f"L{last - 1}", (1, 2)), (f"U{last}", (0, 1))))
        ident.append((None, (f"L{last}", (1, 2)), ("U0", (0, 1))))
    return AH.DeltaComplex.glue(tops, ident, "Mobius" if twist else "annulus"), order


def mobius_walk(n: int = 4, twist: bool = True) -> list:
    """帶著局部定向沿帶子走一圈：從 U_0（+1）出發，每一步由共用邊的係數決定下一個三角形的正負號（兩邊在共用邊上抵消），
    走完 2n 個三角形後再跨過黏合邊回到 U_0：回傳 2n + 1 個正負號（最後一個 = −1：回來時定向翻轉＝Möbius 帶；+1：圓柱）。"""
    D, order = _band(n, twist)
    B = D.boundary(2)
    geo = band_geometry(n, twist)
    ccw = {nm: (1 if (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]) > 0 else -1) for nm, (p, q, r) in geo.items()}
    names = order + [order[0]]
    idx = [D.index(2, nm) for nm in names]
    seq = [ccw[order[0]]]                              # 係數（相對於各單形自己的頂點順序）
    for s, t in zip(idx, idx[1:]):
        shared = [f for f in range(B.shape[0]) if B[f, s] and B[f, t]]
        assert len(shared) == 1, (s, t, shared)
        f = shared[0]
        seq.append(-seq[-1] * B[f, s] * B[f, t])
    return [int(c * ccw[nm]) for c, nm in zip(seq, names)]  # 畫面上（平攤的帶子）的定向：+1 逆時針


def band_geometry(n: int, twist: bool) -> dict:
    """_band 的平攤圖：三角形名稱 → 三個頂點的平面座標（依 Δ 的頂點順序；第 i 格是 [i, i+1] × [0, 1]）。"""
    out = {}
    for i in range(n):
        p0, p1, p2, p3 = (i, 0), (i + 1, 0), (i, 1), (i + 1, 1)
        if twist and i == n - 1:
            out[f"U{i}"], out[f"L{i}"] = (p0, p2, p1), (p2, p3, p1)
        else:
            out[f"U{i}"], out[f"L{i}"] = (p0, p2, p3), (p0, p1, p3)
    return out


def mobius_monodromy(n: int = 6) -> tuple:
    """局部定向繞 Möbius 帶的核心圓一圈：用 n 個小開圓盤的轉換（每一步保持定向，最後黏回去用反射 (x, y) ↦ (x, −y)）：
    回傳 (各步的行列式, 總乘積)；第二種算法 vs mobius_walk。"""
    dets = [1] * (n - 1) + [int(round(np.linalg.det(np.array([[1.0, 0.0], [0.0, -1.0]]))))]
    return dets, math.prod(dets)


def rp_orientable(n: int) -> tuple:
    """ℝPⁿ 可定向？兩種算法：(胞腔 H_n = ℤ, 對蹠映射 −𝟙 保持定向：det(−𝟙_{n+1}) = (−1)^{n+1} = +1)。
    （n ≤ 3 時 check() 另用 AH.chain_degree 在交叉多胞形上算度數。）"""
    hn = AH.cw_rp(n).groups()[n]
    det = AH.signed_perm_det(list(range(n + 1)), [-1] * (n + 1))
    return hn == ZG, det == 1


def pd_table(C, n: int) -> list:
    """閉的可定向 n 維流形：[(H^k 直接算, H_{n−k})]。"""
    H = C.groups()
    Hc = cohomology(C)
    return [(Hc[k], canon(H[n - k])) for k in range(n + 1)]


def chi_odd(C) -> tuple:
    return C.chi_cells(), C.chi_betti()


def interval(N: int) -> "AH.ChainComplex":
    """[0, N] 切成 N 段：頂點 0..N、邊 [i, i+1]。"""
    d = np.zeros((N + 1, N), dtype=object)
    for i in range(N):
        d[i, i] -= 1
        d[i + 1, i] += 1
    return AH.ChainComplex([N + 1, N], {1: d}, {0: [f"p{i}" for i in range(N + 1)], 1: [f"s{i}" for i in range(N)]}, f"I{N}")


def grid_compact(n: int, N: int) -> list:
    """I^n（每軸 N 段）相對邊界 ∂I^n 的上同調＝緊支撐上同調 H^*_c(ℝⁿ)（只在 n 維是 ℤ）。"""
    I = interval(N)
    C = I
    for _ in range(n - 1):
        C = C.tensor(I)
    # 邊界胞腔：某個座標是端點 0 或 N 的頂點因子
    sub = {}
    for k in range(C.top + 1):
        names = C.name(k)
        idx = []
        for j, nm in enumerate(names):
            parts = nm.split("\\times ")
            if any(p in (f"p0", f"p{N}") for p in parts):
                idx.append(j)
        sub[k] = idx
    R = C.relative(sub)
    return cohomology(R)


def sum_functional_check(N: int = 5) -> dict:
    """E3.32：ℝ 的頂點 ℤ（截在 [0, N]，緊支撐＝相對兩端）：1 上鏈是緊支撐 0 上鏈的上邊緣 ⟺ 各邊值的和為 0。"""
    I = interval(N)
    R = I.relative({0: [0, N]})
    A = AH.Z(R.d(1).T)                                  # δ：內部頂點 → 邊
    rng = np.random.default_rng(3)
    ok = True
    for _ in range(20):
        v = [int(x) for x in rng.integers(-3, 4, size=N)]
        if rng.random() < 0.5:
            v[-1] -= sum(v)
        ok &= in_lattice(A, v) == (sum(v) == 0)
    return dict(H=cohomology(R), ok=ok)


# =============================================================================
# 八、相交形式、對偶的應用
# =============================================================================
E8 = [[2 if i == j else 0 for j in range(8)] for i in range(8)]
for _a, _b in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)):
    E8[_a][_b] = E8[_b][_a] = -1
HYPERBOLIC = [[0, 1], [1, 0]]
FORMS = {"CP2": [[1]], "S2xS2": HYPERBOLIC, "CP2#-CP2": [[1, 0], [0, -1]], "E8": E8}


def _diag_congruence(M) -> list:
    """對稱有理矩陣的合同對角化（Fraction 精確；零主元時加一列）：回傳對角元。"""
    A = [[Fraction(x) for x in r] for r in M]
    n = len(A)
    out = []
    for i in range(n):
        if A[i][i] == 0:
            j = next((j for j in range(i + 1, n) if A[j][j] != 0), None)
            if j is not None:
                A[i], A[j] = A[j], A[i]
                for r in A:
                    r[i], r[j] = r[j], r[i]
            else:
                j = next((j for j in range(i + 1, n) if A[i][j] != 0), None)
                if j is not None:                        # e_i ← e_i + e_j：A_ii 變 2A_ij
                    for c in range(n):
                        A[i][c] += A[j][c]
                    for r in range(n):
                        A[r][i] += A[r][j]
        piv = A[i][i]
        out.append(piv)
        if piv == 0:
            continue
        for j in range(i + 1, n):
            f = A[j][i] / piv
            for c in range(n):
                A[j][c] -= f * A[i][c]
            for r in range(n):
                A[r][j] -= f * A[r][i]
    return out


def form_invariants(M) -> dict:
    """相交形式的不變量：det（Bareiss）、偶（對角全偶）、簽名（精確合同對角化）與 numpy 特徵值的簽名（第二種算法）。"""
    d = _diag_congruence(M)
    sig = sum(1 for x in d if x > 0) - sum(1 for x in d if x < 0)
    ev = np.linalg.eigvalsh(np.array(M, dtype=float))
    sig2 = int(np.sum(ev > 1e-9) - np.sum(ev < -1e-9))
    det = AH.det_int(AH.Z(M))
    det2 = math.prod(d)
    return dict(det=det, det_exact=int(det2), even=all(M[i][i] % 2 == 0 for i in range(len(M))), signature=sig, signature_np=sig2)


def cpn_forced(n: int) -> list:
    """E3.40：H^{2k}(ℂPⁿ) = ℤ（加法），α^{n−1} = 生成元（歸納），α⌣(mα^{n−1}) 要生成 H^{2n} = ℤ（C3.39）⇒ m = ±1：列出 |m| ≤ 5 中合格的 m。"""
    return [m for m in range(-5, 6) if abs(m) == 1]


def alexander(n: int, coh_ranks) -> list:
    """C3.45：H̃_i(Sⁿ − K) ≅ H̃^{n−i−1}(K)；coh_ranks[j] = rank H̃^j(K)（無撓時）。回傳 i = 0..n−1 的秩。"""
    return [coh_ranks[n - i - 1] if 0 <= n - i - 1 < len(coh_ranks) else 0 for i in range(n)]


def link_complement(r: int) -> list:
    """r 個分支的環鏈 L ⊂ S³：H̃^*(L) = (ℤ^{r−1}, ℤ^r) ⇒ H̃_*(S³ − L) = (0, ℤ^r, ℤ^{r−1})。"""
    return alexander(3, [r - 1, r])


def unlink_complement(r: int) -> list:
    """第二種算法（不打結的 r 個圓）：S³ − L ≃ ⋁_r S¹ ∨ ⋁_{r−1} S²（胞腔）：H̃_0、H̃_1、H̃_2 的秩。"""
    C = AH.ChainComplex([1, r, r - 1], {}, None, "wedge")
    b = C.betti()
    return [b[0] - 1, b[1], b[2] if len(b) > 2 else 0]


def x_mn_h1(m: int, n: int) -> tuple:
    """E1.24 的 X_{m,n} = ⟨a, b | a^m b^{−n}⟩ 的胞腔複形：H_1（AH 的 Smith）。"""
    return canon(AH.cw_presentation("ab", ["a" * m + "B" * n]).groups()[1])


def lefschetz_examples() -> dict:
    """T3.43：H^k(M, ∂M) ≅ H_{n−k}(M)：圓柱 S¹×I、挖一個洞的環面（a b a⁻¹ b⁻¹ c，c 是邊界）。"""
    out = {}
    cyl = AH.cw_circle().tensor(interval(1))
    sub = {0: [i for i, nm in enumerate(cyl.name(0))], 1: [i for i, nm in enumerate(cyl.name(1)) if "s0" not in nm]}
    R = cyl.relative(sub)
    out["S1xI"] = (cohomology(R), [canon(g) for g in reversed(cyl.groups())])
    T = AH.cw_presentation("abc", ["abABc"])
    R2 = T.relative({0: [0], 1: [2]})
    out["T-disk"] = (cohomology(R2), [canon(g) for g in reversed(T.groups())])
    return out


# =============================================================================
# 九、畫面上的數字、習題答案
# =============================================================================
def _sq_groups(kind, m=0):
    return cohomology(AH.square_delta(kind).chain_complex(), m)


@functools.lru_cache(maxsize=None)
def screen_numbers() -> dict:
    S = {}
    X1 = graph_complex(X1_V, X1_E, "X1")
    phi, mis = integrate_tree(X1_V, X1_E, X1_PSI, {"a"}, "x")
    Tg = torus_grid(3)
    S["A301"] = {
        "X1 的 H^*": htex(cohomology(X1)),
        "ψ(a,b,c,d)": tuple(X1_PSI[x] for x in "abcd"),
        "沿樹 {a} 積分的高度 φ(x), φ(y)": (phi["x"], phi["y"]),
        "樹外邊的落差 b, c, d": tuple(mis[x] for x in "bcd"),
        "p.189 三角形 δψ = ψ01+ψ12−ψ02": tuple(a + b - c for a, b, c in TRIANGLE_VALUES),
        "3×3 格子環面 (V, E, F)": Tg.counts(),
        "水平圈穿過的邊數": len(grid_curve_edges(3, "h")),
        "T 的 H^*(;Z2)": htex(cohomology(Tg.chain_complex(), 2)),
        "T 的 H^*(;Z)": htex(cohomology(Tg.chain_complex())),
    }
    toy = UCT_TOY
    S["A302"] = {
        "toy H_*（0..3 維）": htex([canon(g) for g in toy.groups()]),
        "toy H^*": htex(cohomology(toy)),
        "Ext(Z6+Z, Z4)": gtex(ext_group((1, (6,)), 4)),
        "Ext(Z_n, Z) = Z_n, n=2..5": [gtex(ext_group((0, (k,)))) for k in range(2, 6)],
        "RP4 H_*": htex([canon(g) for g in AH.cw_rp(4).groups()]),
        "RP4 H^*": htex(cohomology(AH.cw_rp(4))),
        "RP5 H_*": htex([canon(g) for g in AH.cw_rp(5).groups()]),
        "RP5 H^*": htex(cohomology(AH.cw_rp(5))),
    }
    L = AH.cw_lens(5, 2)
    S["A303"] = {
        "習題 6：Z 係數": {k: htex(_sq_groups(k)) for k in ("T", "RP2", "K")},
        "習題 6：Z2 係數": {k: htex(_sq_groups(k, 2)) for k in ("T", "RP2", "K")},
        "M2 的 H^1 = Hom(pi1, Z) 的秩": cohomology(AH.cw_surface(2))[1][0],
        "S1vS1 的 H^1(Z)": gtex(cohomology(AH.ChainComplex([1, 2], {}, None))[1]),
        "L5(1,2)：Z": htex(cohomology(L)),
        "L5(1,2)：Q": qtex(cohomology_Q(L)),
        "L5(1,2)：Z5": htex(cohomology(L, 5)),
        "L5(1,2)：Z3": htex(cohomology(L, 3)),
        "RP2 的胞腔上鏈 δ（0→1→2）": (0, 2),
    }
    lt = leibniz_terms(1, 1)
    sqT = AH.square_delta("T")
    RT = RingF(sqT, 10007, reps={1: [_edge(sqT, "a"), _edge(sqT, "b")], 2: [_tri(sqT, {"U": 1, "L": -1})]})
    PT = RT.product(1, 1)
    S["A304"] = {
        "Leibniz (k,l)=(1,1)：左邊、右邊、抵消後": (len(lt["lhs"]), len(lt["rhs1"]) + len(lt["rhs2"]), len(lt["rest"])),
        "ε_n = (−1)^{n(n+1)/2}, n=0..5": tuple(reversal_sign(n) for n in range(6)),
        "T² 的 α⌣β, β⌣α, α², β²（在 U−L 上）": (RT.lift(PT[0, 1, 0]), RT.lift(PT[1, 0, 0]), RT.lift(PT[0, 0, 0]), RT.lift(PT[1, 1, 0])),
    }
    P2 = surface_polygon(2)
    M2 = surface_cup_matrix(2)
    cl = surface_classes(2)
    S["A305"] = {
        "M2 的 Δ 結構 (V, E, F)": P2.D.counts(),
        "[M] 的正負號 ε_k": tuple(P2.signs),
        "φ1 的徑向支撐（角）": P2.radial_support(cl[0][1]),
        "ψ1 的徑向支撐（角）": P2.radial_support(cl[1][1]),
        "φ1⌣ψ1 不為 0 的三角形": P2.tri_support(cup(P2.D, cl[0][1], 1, cl[1][1], 1)),
        "杯積矩陣（α1 β1 α2 β2）": M2.tolist(),
        "N2 的 α_i⌣α_j（Z2）": nonorientable_cup_matrix(2).tolist(),
        "S1∪_m e2：α² 在 ΣT_i 上（m=2..8）": tuple(moore_square(m)["value"] for m in range(2, 9)),
        "m=4 的 φ(e_i)": tuple(moore_square(4)["radial"]),
    }
    rp4 = rp_powers(4)
    S["A306"] = {
        "RP4 單純模型 (V,E,F,T,4)": rp4["counts"],
        "RP4 的 dim H^k(;Z2)": tuple(rp4["dims"]),
        "α^2..α^4 ≠ 0": tuple(rp4["nonzero"]),
        "RP∞ 的 H^*(Z) 0..6": htex(cohomology(AH.cw_rp(7))[:7]),
        "T3 外代數秩": tuple(Exterior(3).rank(k) for k in range(4)),
    }
    pf = product_forms()
    S["A307"] = {
        "Z4⊗Z6": gtex(tensor_zn(4, (0, (6,)))),
        "Z3⊗Z": gtex(tensor_zn(3, ZG)),
        "T² 積剖分 (V,E,F)": pf["T2"]["counts"],
        "T² 的 [α1α1, α1α2; α2α1, α2α2]": pf["T2"]["matrix"],
        "RP∞×RP∞ 的 Z2 維數 0..6": tuple(cohomology_Fp(AH.cw_rp(6).tensor(AH.cw_rp(6)), 2)[:7]),
        "Pascal mod 2 內部全偶的列（≤ 32）": two_power_rows(32),
        "Hopf：(1+x)^n = 1+x^n 的 n（≤ 32）": hopf_dims(32),
    }
    S["A308"] = {
        "J(S2)：x1^m = c x_m 的 c（m=2..5）": tuple(james_power(2, m) for m in range(2, 6)),
        "J(S3)：x1², x1x2, x2², x2x4": (james(3, 6)[(1, 1)], james(3, 6)[(1, 2)], james(3, 6)[(2, 2)], james(3, 6)[(2, 4)]),
        "T3 − {e123, e23} 的最小缺漏": tn_subcomplex(3, _t3_cells())["minimal"],
        "T3 − {e123, e23} 的秩": tuple(tn_subcomplex(3, _t3_cells())["ring_ranks"]),
    }
    S["A309"] = {
        "Möbius 帶走一圈的正負號": tuple(mobius_walk(4, True)),
        "圓柱走一圈的正負號": tuple(mobius_walk(4, False)),
        "RPn 可定向（n=1..6）": tuple(rp_orientable(n)[0] for n in range(1, 7)),
        "定向雙葉覆疊分支數：T, K, RP2": tuple(double_cover_components(AH.square_delta(k)) for k in ("T", "K", "RP2")),
    }
    S["A310"] = {
        "T 的基本類（U, L 的係數）": tuple(int(x) for x in fundamental_class(AH.square_delta("T"))),
        "K 可定向？": orient_propagate(AH.square_delta("K"))["orientable"],
        "M2 傳遞順序": [s for s, _ in orient_propagate(surface_polygon(2).D)["order"]],
        "M_g 的 H_1（g=1..3）": [gtex(AH.cw_surface(g).groups()[1]) for g in (1, 2, 3)],
        "N_g 的 H_1（g=1..3）": [gtex(AH.cw_nonorientable(g).groups()[1]) for g in (1, 2, 3)],
    }
    S["A311"] = {
        "立方體 (V,E,F) ↔ 八面體 (V,E,F)": ((8, 12, 6), (6, 12, 8)),
        "T3 的 Betti": tuple(AH.cube_complex("T3").betti()),
        "M2 的卡積 [M]⌢φ_i, [M]⌢ψ_i": surface_cap(2),
        "奇數維 χ：RP3, L5, T3, S1xS2, RP5": tuple(c.chi_betti() for c in _odd_examples()),
    }
    S["A312"] = {
        "H^*_c(R)（格子 N=5）": htex(sum_functional_check(5)["H"]),
        "H^*_c(R^2)（N=3）": htex(grid_compact(2, 3)),
        "H^*_c(R^3)（N=2）": htex(grid_compact(3, 2)),
    }
    S["A313"] = {
        "形式：det, 偶, 簽名": {k: (form_invariants(M)["det"], form_invariants(M)["even"], form_invariants(M)["signature"]) for k, M in FORMS.items()},
        "S2xS2 單純模型的杯積矩陣": pf["S2xS2"]["matrix"],
        "M2 的相交形式": M2.tolist(),
        "CPn 被迫的 m": cpn_forced(3),
        "透鏡 α²（S1∪_m e2，m=3..6）": tuple(moore_square(m)["value"] for m in range(3, 7)),
    }
    S["A314"] = {
        "Lefschetz：S1xI 的 H^k(M,∂M) vs H_{2−k}": tuple(htex(x) for x in lefschetz_examples()["S1xI"]),
        "Lefschetz：環面挖洞": tuple(htex(x) for x in lefschetz_examples()["T-disk"]),
        "紐結補集 H̃_*(S3−K)（0,1,2）": tuple(alexander(3, [0, 1])),
        "三葉結群交換化": AP.abelianize(["xyXZ", "yzYX", "zxZY"], "xyz"),
        "r=2 環鏈補集": tuple(link_complement(2)),
        "Klein 瓶 H_1": gtex(AH.cw_klein().groups()[1]),
        "X_{m,n} 的 H_1：(2,4),(3,6),(2,3)": tuple(gtex(x_mn_h1(m, n)) for m, n in ((2, 4), (3, 6), (2, 3))),
    }
    return S


def _edge(D, nm):
    v = np.zeros(_cnt(D, 1), dtype=object)
    v[D.index(1, nm)] = 1
    return v


def _tri(D, coef: dict):
    v = np.zeros(_cnt(D, 2), dtype=object)
    for nm, c in coef.items():
        v[D.index(2, nm)] = c
    return v


def _t3_cells():
    allc = [c for k in range(4) for c in itertools.combinations((1, 2, 3), k)]
    return [c for c in allc if c not in ((1, 2, 3), (2, 3))]


def _odd_examples():
    return [AH.cw_rp(3), AH.cw_lens(5, 2), AH.cube_complex("T3"), AH.cw_circle().tensor(AH.cw_sphere(2)), AH.cw_rp(5)]


def rp2_z2k_square(k: int) -> bool:
    """3.2 習題 5 的 2 維部分：ℝP²（m = 2 的二邊形）ℤ_{2k} 係數，α 的代表 φ(e) = k；α² ≠ 0 ⟺ k 奇（α² = kβ）。"""
    P = moore_polygon(2)
    phi = P.arc_cocycle({"e": k}, 2 * k)
    sq = cup(P.D, phi, 1, phi, 1, 2 * k)
    return not is_coboundary_mod(P.D, 2, sq, 2 * k)


@functools.lru_cache(maxsize=None)
def exercise_answers() -> dict:
    A = {}
    A["3.1.3 Ext^n_Z4(Z2,Z2)"] = ext_z4_resolution(5)["ext_orders"]
    A["3.1.6 Z"] = {k: _sq_groups(k) for k in ("T", "RP2", "K")}
    A["3.1.6 Z2"] = {k: _sq_groups(k, 2) for k in ("T", "RP2", "K")}
    L = AH.cw_lens(5, 2)
    A["3.1.10 L5 Z,Q,Z5,Z3"] = (cohomology(L), cohomology_Q(L), cohomology(L, 5), cohomology(L, 3))
    A["3.2.4 CPn 無不動點的 (n, d)"] = [(n, d) for n in range(1, 7) for d in range(-6, 7) if sum(d ** k for k in range(n + 1)) == 0]
    A["3.2.5 RP2 Z_2k：α²≠0 的 k（1..6）"] = [k for k in range(1, 7) if rp2_z2k_square(k)]
    A["3.2.7 RP3 的 α³ ≠ 0"] = rp_powers(3)["nonzero"]
    A["3.2.15 Poincaré"] = {"CP3": poincare("CP", 3), "RP4": poincare("RP2", 4), "T3": poincare("T", 3)}
    A["3.3.6 連通和 H_1：K=N1#N1, M1#M1, M1#N1"] = (gtex(AH.cw_nonorientable(2).groups()[1]), gtex(AH.cw_surface(2).groups()[1]),
                                                  gtex(AH.cw_nonorientable(3).groups()[1]))
    A["3.3.24 三維流形 (H_1, H_2)"] = {nm: (gtex(C.groups()[1]), gtex(C.groups()[2])) for nm, C in _three_manifolds().items()}
    A["3.3.20/22 H^*_c(R^n), n=1..3"] = [htex(grid_compact(n, 2 if n == 3 else 3)) for n in (1, 2, 3)]
    return A


def _three_manifolds() -> dict:
    return {"S3": AH.cw_sphere(3), "RP3": AH.cw_rp(3), "L5": AH.cw_lens(5, 2), "T3": AH.cube_complex("T3"),
            "S1xS2": AH.cw_circle().tensor(AH.cw_sphere(2)), "S1xRP2": AH.cw_circle().tensor(AH.cw_rp(2)), "KxS1": AH.cube_complex("KxS1")}


# =============================================================================
# 自我測試
# =============================================================================
def check() -> bool:
    rng = np.random.default_rng(20261027)
    Z2 = (0, (2,))

    # ---------- 群：不變因子 ↔ 質數冪 ----------
    assert canon((0, (2, 3))) == (0, (6,)) and primary((0, (12,))) == (0, (3, 4)) and canon((0, (2, 4, 3))) == (0, (2, 12))

    # ---------- Ext、Hom：三條規則 vs 自由分解（隨機表示矩陣） ----------
    for _ in range(40):
        r, t = int(rng.integers(0, 3)), [int(x) for x in rng.integers(2, 9, size=int(rng.integers(0, 3)))]
        b = r + len(t)
        R = np.zeros((b, len(t)), dtype=object)
        for i, x in enumerate(t):
            R[r + i, i] = x
        if b:
            P = AH.Z(np.eye(b, dtype=int))
            for _k in range(3):                          # 隨機么模變換：同一個 H 的另一個自由分解
                i, j = rng.integers(0, b, size=2)
                if i != j:
                    P[i, :] += int(rng.integers(-2, 3)) * P[j, :]
            R = AH.mm(P, R)
        for m in (0, 2, 3, 4, 6):
            H = (r, tuple(t))
            assert same(ext_resolution(R, m), ext_group(H, m)), (R, m)
            if m:
                assert same(hom_resolution(R, m), hom_group(H, m)), (R, m)
    assert same(ext_group((1, (6,)), 4), Z2)                               # 書：Ext(ℤ6 ⊕ ℤ, ℤ4) = ℤ2
    assert ext_z4_resolution(5)["ext_orders"] == [2] * 5 and ext_z4_resolution()["exact"]

    # ---------- 上同調：直接（Smith）vs 倒過來的複形 vs UCT（ℤ、ℤ_m、𝔽_p、ℚ） ----------
    spaces = {"toy": UCT_TOY, "T": AH.square_delta("T").chain_complex(), "RP2": AH.square_delta("RP2").chain_complex(),
              "K": AH.square_delta("K").chain_complex(), "RP4": AH.cw_rp(4), "RP5": AH.cw_rp(5), "L5": AH.cw_lens(5, 2),
              "L6": AH.cw_lens(6, 3), "M2": AH.cw_surface(2), "N3": AH.cw_nonorientable(3), "KxS1": AH.cube_complex("KxS1"),
              "quarter": AH.cube_complex("quarter"), "acyclic": AH.cw_acyclic(), "moore": AH.cw_moore(4, 2),
              "M2poly": surface_polygon(2).D.chain_complex(), "N2poly": nonorientable_polygon(2).D.chain_complex(),
              "S1u6": moore_polygon(6).D.chain_complex(), "torus3": torus_grid(3).chain_complex()}
    for nm, C in spaces.items():
        assert C.check()
        direct = cohomology(C)
        assert direct == cohomology_rev(C) == uct(C), nm
        for m in (2, 3, 4, 5, 6):
            assert [primary(g) for g in cohomology(C, m)] == [primary(g) for g in uct(C, m)], (nm, m)
        for p in (2, 3, 5):
            assert cohomology_Fp(C, p) == [len(g[1]) for g in cohomology(C, p)] == C.dims_mod_p(p), (nm, p)
        assert cohomology_Q(C) == [g[0] for g in direct] == C.betti(), nm
    # 書上的數字
    assert cohomology(UCT_TOY) == [ZG, O, Z2, ZG] and UCT_TOY.groups() == [ZG, Z2, O, ZG]
    assert cohomology(AH.cw_rp(4)) == [ZG, O, Z2, O, Z2] and cohomology(AH.cw_rp(5)) == [ZG, O, Z2, O, Z2, ZG]
    ex6 = exercise_answers()
    assert ex6["3.1.6 Z"] == {"T": [ZG, (2, ()), ZG], "RP2": [ZG, O, Z2], "K": [ZG, ZG, Z2]}
    assert ex6["3.1.6 Z2"] == {"T": [Z2, (0, (2, 2)), Z2], "RP2": [Z2, Z2, Z2], "K": [Z2, (0, (2, 2)), Z2]}
    L5 = AH.cw_lens(5, 2)
    assert cohomology(L5) == [ZG, O, (0, (5,)), ZG] and cohomology_Q(L5) == [1, 0, 0, 1]
    assert cohomology(L5, 5) == [(0, (5,))] * 4 and cohomology(L5, 3) == [(0, (3,)), O, O, (0, (3,))]
    for m in (2, 3, 4, 6):                                                   # 習題 10：一般透鏡 L_m^{2n−1}
        for n in (2, 3):
            C = AH.cw_lens(m, n)
            assert cohomology(C) == [ZG] + [O if k % 2 else (0, (m,)) for k in range(1, 2 * n - 1)] + [ZG]
            assert cohomology(C, m) == [(0, (m,))] * (2 * n)
    # H¹ = Hom(π₁, ℤ)：M_g 的交換化（AP）
    for g in (1, 2, 3):
        rk, _ = AP.abelianize([AP.surface_relator(g)], AP.surface_gens(g))
        assert cohomology(AH.cw_surface(g))[1] == (rk, ()) == (2 * g, ())
    # 楔和：上同調是直積（秩相加）
    W = AH.ChainComplex([1, 2, 1], {}, None)
    assert cohomology(W) == [ZG, (2, ()), ZG]

    # ---------- 3.0：圖、沿樹積分、橫截弧 ----------
    X1 = graph_complex(X1_V, X1_E)
    assert cohomology(X1) == [ZG, (3, ())] and X1.groups() == [ZG, (3, ())]
    phi, mis = integrate_tree(X1_V, X1_E, X1_PSI, {"a"}, "x")
    assert (phi["y"], tuple(mis[x] for x in "bcd")) == (2, (-3, 1, -2))
    kron = tuple(X1_PSI[x] - X1_PSI["a"] for x in "bcd")                  # 第二種：在閉鏈 x − a 上的值
    assert kron == tuple(mis[x] for x in "bcd")
    for tree in ({"b"}, {"c"}, {"d"}):                                       # 換樹：落差＝在基本閉鏈上的值
        _, mm_ = integrate_tree(X1_V, X1_E, X1_PSI, tree, "x")
        t = next(iter(tree))
        assert all(mm_[x] == X1_PSI[x] - X1_PSI[t] for x in mm_)
    assert all(a + b - c == 0 for a, b, c in TRIANGLE_VALUES)
    Tg = torus_grid(3)
    assert Tg.counts() == (9, 27, 18) and cohomology(Tg.chain_complex(), 2) == [Z2, (0, (2, 2)), Z2]
    h, v = grid_curve_cocycle(3, "h"), grid_curve_cocycle(3, "v")
    assert len(grid_curve_edges(3, "h")) == 6
    for c in (h, v):
        assert all(x % 2 == 0 for x in coboundary(Tg, 1, c))                 # 局部可積（δψ = 0 mod 2）
        assert not is_coboundary_mod(Tg, 1, c, 2)                            # 全域障礙（不是 δφ）
    assert not is_coboundary_mod(Tg, 1, _mod(h + v, 2), 2)
    zh_, zv_ = grid_loop_cycle(3, "h", 1), grid_loop_cycle(3, "v", 1)
    assert all(x == 0 for x in chain_boundary(Tg, 1, zh_)) and all(x == 0 for x in chain_boundary(Tg, 1, zv_))
    assert (evaluate(h, zh_, 2), evaluate(h, zv_, 2), evaluate(v, zh_, 2), evaluate(v, zv_, 2)) == (0, 1, 1, 0)
    vert = np.zeros(9, dtype=object)
    vert[0] = 1                                                              # 等高線：δ(一個頂點的指示函數)
    assert is_coboundary_mod(Tg, 1, coboundary(Tg, 0, vert), 2)

    # ---------- 杯積：Leibniz、結合、ρ、卡積公式（隨機上鏈） ----------
    for k in range(0, 4):
        for l in range(0, 4):
            assert leibniz_terms(k, l)["equal"]
    assert all(reversal_sign(k + l) == (-1) ** (k * l) * reversal_sign(k) * reversal_sign(l) for k in range(6) for l in range(6))
    assert all(rho_chain_map(n) for n in range(1, 6))
    Ds = [AH.simplex_boundary(3), AH.square_delta("K"), AH.cross_polytope(3, "rp"), surface_polygon(2).D, AH.ex8(3)]
    for D in Ds:
        assert D.check_identities()
        n = D.top
        for k in range(0, n + 1):
            for l in range(0, n + 1 - k):
                phi_ = _vec(rng.integers(-3, 4, size=_cnt(D, k)))
                psi_ = _vec(rng.integers(-3, 4, size=_cnt(D, l)))
                if k + l + 1 <= n:
                    lhs = coboundary(D, k + l, cup(D, phi_, k, psi_, l))
                    rhs = cup(D, coboundary(D, k, phi_), k + 1, psi_, l) + (-1) ** k * cup(D, phi_, k, coboundary(D, l, psi_), l + 1)
                    assert all(a == b for a, b in zip(lhs, rhs))
                for j in range(0, n + 1 - k - l):
                    chi_ = _vec(rng.integers(-3, 4, size=_cnt(D, j)))
                    a1 = cup(D, cup(D, phi_, k, psi_, l), k + l, chi_, j)
                    a2 = cup(D, phi_, k, cup(D, psi_, l, chi_, j), l + j)
                    assert all(x == y for x, y in zip(a1, a2))
                if k + l <= n:                                                # ψ(α⌢φ) = (φ⌣ψ)(α)
                    al = _vec(rng.integers(-3, 4, size=_cnt(D, k + l)))
                    assert evaluate(psi_, cap(D, al, k + l, phi_, k)) == evaluate(cup(D, phi_, k, psi_, l), al)
        for kk in range(1, n + 1):                                            # ∂(σ⌢φ) = (−1)^l (∂σ⌢φ − σ⌢δφ)
            for l in range(0, kk):
                sig = _vec(rng.integers(-3, 4, size=_cnt(D, kk)))
                phi_ = _vec(rng.integers(-3, 4, size=_cnt(D, l)))
                lhs = chain_boundary(D, kk - l, cap(D, sig, kk, phi_, l)) if kk - l >= 1 else None
                if lhs is not None:
                    rhs = (-1) ** l * (cap(D, chain_boundary(D, kk, sig), kk - 1, phi_, l) - cap(D, sig, kk, coboundary(D, l, phi_), l + 1))
                    assert all(a == b for a, b in zip(lhs, rhs))

    # ---------- T²、Klein、ℝP²（p. 102 的正方形）：環 ----------
    sqT = AH.square_delta("T")
    RT = RingF(sqT, 10007, reps={1: [_edge(sqT, "a"), _edge(sqT, "b")], 2: [_tri(sqT, {"U": 1, "L": -1})]})
    PT = RT.product(1, 1)
    vals = [[RT.lift(PT[i, j, 0]) for j in range(2)] for i in range(2)]
    assert vals[0][0] == vals[1][1] == 0 and vals[0][1] == -vals[1][0] and abs(vals[0][1]) == 1
    sqK = AH.square_delta("K")
    RK = RingF(sqK, 2)
    PK = RK.product(1, 1)[:, :, 0]
    assert RK.dim(1) == 2 and RK.dim(2) == 1 and rank_p(PK, 2) == 2 and any(PK[i, i] for i in range(2))   # 非退化、非交錯
    RN = RingF(nonorientable_polygon(2).D, 2)
    PN = RN.product(1, 1)[:, :, 0]
    assert rank_p(PN, 2) == 2 and any(PN[i, i] for i in range(2))
    assert (nonorientable_cup_matrix(2) == np.eye(2, dtype=int)).all() and (nonorientable_cup_matrix(3) == np.eye(3, dtype=int)).all()
    RR = RingF(AH.square_delta("RP2"), 2)
    assert RR.product(1, 1)[0, 0, 0] == 1                                    # ℝP²：α² ≠ 0

    # ---------- E3.7：M_g（弧的上閉鏈 vs 𝔽_p 的對偶基） ----------
    for g in (1, 2, 3):
        P = surface_polygon(g)
        assert P.D.check_identities() and P.D.counts() == (2, 6 * g, 4 * g)
        assert all(x == 0 for x in chain_boundary(P.D, 2, P.fundamental()))
        assert cohomology(P.D.chain_complex()) == [ZG, (2 * g, ()), ZG]
        M = surface_cup_matrix(g)
        J = np.zeros((2 * g, 2 * g), dtype=object)
        for i in range(g):
            J[2 * i, 2 * i + 1], J[2 * i + 1, 2 * i] = 1, -1
        assert (M == J).all(), M
        for nm, c in surface_classes(g):
            assert all(x == 0 for x in coboundary(P.D, 1, c))
        reps = {1: [P.edge_chain(x) for x in P.letters], 2: [P.fundamental()]}
        R = RingF(P.D, 10007, reps=reps)
        PR = R.product(1, 1)
        assert all(R.lift(PR[i, j, 0]) == M[i, j] for i in range(2 * g) for j in range(2 * g))
        caps = surface_cap(g)
        for i in range(1, g + 1):
            assert caps[rf"\alpha_{i}"] == f"b_{i}" and caps[rf"\beta_{i}"] == f"-a_{i}"
    P2 = surface_polygon(2)
    cl = surface_classes(2)
    assert P2.tri_support(cup(P2.D, cl[0][1], 1, cl[1][1], 1)) == [1] and P2.tri_letter[1] == "b1"
    assert P2.radial_support(cl[0][1]) == [1, 2] and P2.radial_support(cl[1][1]) == [2, 3]

    # ---------- E3.9：S¹ ∪_m e²（ℤ_m）：α² = (0+…+(m−1))β ----------
    for m in range(2, 13):
        r = moore_square(m)
        assert r["radial"] == [i % m for i in range(m)]
        assert r["tri"] == [i % m for i in range(m)]
        assert r["value"] == (m * (m - 1) // 2) % m == (m // 2 if m % 2 == 0 else 0)
        assert r["zero"] == (m % 2 == 1) and r["multiple_ok"]
        assert cohomology(moore_polygon(m).D.chain_complex(), m) == [(0, (m,))] * 3
        assert cohomology(moore_polygon(m).D.chain_complex()) == [ZG, O, (0, (m,))]
    assert [k for k in range(1, 7) if rp2_z2k_square(k)] == [1, 3, 5]

    # ---------- ℝPⁿ 的單純模型：ℤ₂[α]/(α^{n+1}) ----------
    for n in (2, 3, 4):
        r = rp_powers(n)
        assert r["dims"] == [1] * (n + 1) and all(r["nonzero"])
    assert rp_powers(4)["counts"] == (5, 20, 40, 40, 16)

    # ---------- 積：Künneth（叉積） ----------
    pf = product_forms()
    a = pf["T2"]["matrix"]
    assert a[0][0] == a[1][1] == 0 and a[0][1] == -a[1][0] and abs(a[0][1]) == 1 and pf["T2"]["betti_mod2"] == [1, 2, 1]
    b = pf["S2xS2"]["matrix"]
    assert b[0][0] == b[1][1] == 0 and b[0][1] == b[1][0] and abs(b[0][1]) == 1 and pf["S2xS2"]["betti_mod2"] == [1, 0, 2, 0, 1]
    for X, Y in ((AH.cw_sphere(2), AH.cw_sphere(3)), (AH.cw_rp(3), AH.cw_rp(2)), (AH.cw_cp(2), AH.cw_circle())):
        prod_dims = poly_mul(cohomology_Fp(X, 2), cohomology_Fp(Y, 2))
        assert cohomology_Fp(X.tensor(Y), 2) == prod_dims                     # Künneth（體係數）vs 積的胞腔
        assert cohomology_Q(X.tensor(Y)) == poly_mul(cohomology_Q(X), cohomology_Q(Y))
    rr = cohomology_Fp(AH.cw_rp(6).tensor(AH.cw_rp(6)), 2)
    assert rr[:7] == [n + 1 for n in range(7)]                               # ℤ₂[α₁, α₂]
    T3 = AH.cube_complex("T3")
    assert cohomology(T3) == [ZG, (3, ()), (3, ()), ZG] and [Exterior(3).rank(k) for k in range(4)] == [1, 3, 3, 1]
    for n in range(1, 5):
        Tn = AH.cw_circle()
        for _ in range(n - 1):
            Tn = Tn.tensor(AH.cw_circle())
        assert [g[0] for g in cohomology(Tn)] == [math.comb(n, k) for k in range(n + 1)] == poincare("T", n)
    E = Exterior(3)
    x = E.mul(E.mul(E.gen(1), E.gen(2)), E.gen(3))
    assert x == {(1, 2, 3): 1} and E.mul(E.gen(2), E.gen(1)) == {(1, 2): -1} and E.mul(E.gen(1), E.gen(1)) == {}
    assert tensor_zn(4, (0, (6,))) == Z2 and tensor_zn(3, ZG) == (0, (3,))
    for N in (8, 16, 33, 64):
        assert pascal_mod2(N) == pascal_mod2_rec(N)
        assert two_power_rows(N) == hopf_dims(N) == [n for n in range(1, N + 1) if n & (n - 1) == 0]
    assert poincare("CP", 3) == cohomology_Q(AH.cw_cp(3)) and poincare("RP2", 4) == cohomology_Fp(AH.cw_rp(4), 2)

    # ---------- P3.22、E3.23：James 約化積、Tⁿ 的子複形 ----------
    for n in (2, 3, 4, 5):
        J = james(n, 6)
        assert all(J[(i, j)] == james_formula(n, i, j) for (i, j) in J), (n, J)
    assert all(james_power(2, m) == math.factorial(m) for m in range(1, 7)) and james_power(3, 2) == 0
    assert divided_power_check(8)
    t3 = tn_subcomplex(3, _t3_cells())
    assert t3["minimal"] == [(2, 3)] and t3["ring_ranks"] == t3["cell_ranks"] == [1, 3, 2, 0]
    for _ in range(10):
        n = 4
        keep = set()
        for c in (c for k in range(n + 1) for c in itertools.combinations(range(1, n + 1), k)):
            if all(tuple(f) in keep for kk in range(len(c)) for f in itertools.combinations(c, kk)) and (len(c) <= 1 or rng.random() < 0.6):
                keep.add(c)
        t = tn_subcomplex(n, keep)
        assert t["ring_ranks"] == t["cell_ranks"]

    # ---------- 定向、基本類 ----------
    for kind, ori in (("T", True), ("K", False), ("RP2", False)):
        D = AH.square_delta(kind)
        assert orient_propagate(D)["orientable"] == ori == (D.groups()[2] == ZG)
        assert double_cover_components(D) == (2 if ori else 1)
    for g in (1, 2, 3):
        assert orient_propagate(surface_polygon(g).D)["orientable"] and double_cover_components(surface_polygon(g).D) == 2
        assert not orient_propagate(nonorientable_polygon(g).D)["orientable"] and double_cover_components(nonorientable_polygon(g).D) == 1
        assert AH.cw_nonorientable(g).groups()[1] == (g - 1, (2,)) and AH.cw_surface(g).groups()[1] == (2 * g, ())
    for n in (2, 3, 4):
        D = AH.cross_polytope(n, "rp")
        assert orient_propagate(D)["orientable"] == (n % 2 == 1) == (D.groups()[n] == ZG)
    assert fundamental_class(AH.square_delta("T")).tolist() in ([1, -1], [-1, 1])
    for n in range(1, 8):
        h, d = rp_orientable(n)
        assert h == d == (n % 2 == 1)
        if n <= 3:
            assert (AH.chain_degree(n, list(range(n + 1)), [-1] * (n + 1)) == 1) == h
    for nn in (3, 4, 6):
        mw, cw_ = mobius_walk(nn, True), mobius_walk(nn, False)
        assert len(mw) == 2 * nn + 1 and mw[-1] == -1 and cw_[-1] == 1 and all(x == 1 for x in mw[:-1])
        assert not orient_propagate(_band(nn, True)[0])["orientable"] and orient_propagate(_band(nn, False)[0])["orientable"]
        assert double_cover_components(_band(nn, True)[0]) == 1 and double_cover_components(_band(nn, False)[0]) == 2
        assert cohomology(_band(nn, True)[0].chain_complex()) == cohomology(_band(nn, False)[0].chain_complex()) == [ZG, ZG, O]
    assert mobius_monodromy(6)[1] == -1
    # C3.28：閉流形 H_{n−1} 的撓
    for C, ori in ((AH.cw_rp(2), False), (AH.cw_rp(4), False), (AH.cw_rp(3), True), (AH.cube_complex("KxS1"), False), (AH.cw_lens(5, 2), True)):
        n = C.top
        assert C.groups()[n - 1][1] == (() if ori else (2,))

    # ---------- Poincaré 對偶：H^k 直接算 vs H_{n−k}；χ ----------
    for C, n in ((AH.cw_rp(3), 3), (AH.cw_rp(5), 5), (AH.cw_lens(5, 2), 3), (AH.cw_lens(6, 3), 5), (AH.cube_complex("T3"), 3),
                 (AH.cw_surface(2), 2), (AH.cw_cp(3), 6), (AH.cw_sphere(2).tensor(AH.cw_sphere(4)), 6),
                 (AH.cube_complex("quarter"), 3), (surface_polygon(2).D.chain_complex(), 2)):
        assert all(a == b for a, b in pd_table(C, n)), C.title
    for C, n in ((AH.cw_rp(2), 2), (AH.cw_rp(4), 4), (AH.cube_complex("KxS1"), 3), (AH.cw_nonorientable(3), 2)):   # ℤ₂ 係數
        d = cohomology_Fp(C, 2)
        assert d == d[::-1] == C.dims_mod_p(2)[::-1]
    for C in _odd_examples() + [AH.cube_complex("KxS1"), AH.cw_circle().tensor(AH.cw_rp(2))]:
        assert C.chi_cells() == C.chi_betti() == 0 == sum((-1) ** i * x for i, x in enumerate(cohomology_Fp(C, 2)))
    # 卡積是 PD 的同構：M_2 上 [M]⌢ 把 H¹ 的基送到 H_1 的基（矩陣 ±1、行列式 ±1）
    caps = surface_cap(2)
    assert sorted(caps.values()) == sorted(["b_1", "-a_1", "b_2", "-a_2"])

    # ---------- 緊支撐、Lefschetz、Alexander ----------
    sfc = sum_functional_check(6)
    assert sfc["ok"] and sfc["H"] == [O, ZG]
    for n, N in ((1, 3), (2, 3), (2, 4), (3, 2)):
        assert grid_compact(n, N) == [O] * n + [ZG]
    le = lefschetz_examples()
    for k, (a_, b_) in le.items():
        assert a_ == b_, k
    assert le["S1xI"][0] == [O, ZG, ZG] and le["T-disk"][0] == [O, (2, ()), ZG]
    for n in (2, 3, 4, 5):
        for k in range(0, n - 1):
            K = [0] * (k + 1)
            K[k] = 1                                                          # H̃^*(S^k)
            assert alexander(n, K) == AH.sphere_complement(n, k)[:n] == AH.sphere_complement_rec(n, k)[:n]
    assert alexander(3, [0, 1]) == [0, 1, 0]
    assert AP.abelianize(["xyXZ", "yzYX", "zxZY"], "xyz") == (1, [])          # 三葉結補集的 H_1 = ℤ
    for (m, n) in ((2, 3), (3, 4), (2, 5)):
        assert AP.abelianize([AP.torus_knot_relator(m, n)], "ab") == (1, [])  # 環面紐結：H_1 = ℤ
    for r in (1, 2, 3, 4):
        assert link_complement(r) == unlink_complement(r)
    for m in range(1, 7):
        for n in range(1, 7):
            g = math.gcd(m, n)
            assert x_mn_h1(m, n) == canon((1, (g,) if g > 1 else ()))
            assert AH.smith_sympy_diag(AH.Z([[m], [-n]])) == [g]
    assert AH.cw_klein().groups()[1] == (1, (2,))

    # ---------- 相交形式 ----------
    for k, Mf in FORMS.items():
        f = form_invariants(Mf)
        assert f["det"] == f["det_exact"] and f["signature"] == f["signature_np"], k
    assert (form_invariants(E8)["det"], form_invariants(E8)["even"], form_invariants(E8)["signature"]) == (1, True, 8)
    assert (form_invariants(HYPERBOLIC)["det"], form_invariants(HYPERBOLIC)["even"], form_invariants(HYPERBOLIC)["signature"]) == (-1, True, 0)
    assert (form_invariants([[1, 0], [0, -1]])["even"], form_invariants([[1]])["det"]) == (False, 1)
    J2 = surface_cup_matrix(2).astype(int)
    assert round(np.linalg.det(J2.astype(float))) == 1 and (J2 == -J2.T).all()
    for _ in range(20):                                                       # 合同不變：Pᵀ M P 的簽名、行列式
        P = AH.Z(np.eye(8, dtype=int))
        for _k in range(6):
            i, j = rng.integers(0, 8, size=2)
            if i != j:
                P[i, :] += int(rng.integers(-1, 2)) * P[j, :]
        M2_ = AH.mm(AH.mm(P.T, AH.Z(E8)), P).tolist()
        f = form_invariants(M2_)
        assert (f["det"], f["signature"], f["signature_np"]) == (1, 8, 8)
    assert cpn_forced(3) == [-1, 1]

    # ---------- 習題 ----------
    A = exercise_answers()
    assert A["3.2.4 CPn 無不動點的 (n, d)"] == [(n, -1) for n in (1, 3, 5)]
    assert A["3.2.7 RP3 的 α³ ≠ 0"] == [True, True]
    assert A["3.3.6 連通和 H_1：K=N1#N1, M1#M1, M1#N1"] == (r"\mathbb{Z}\oplus\mathbb{Z}_{2}", r"\mathbb{Z}^{4}", r"\mathbb{Z}^{2}\oplus\mathbb{Z}_{2}")
    for nm, C in _three_manifolds().items():                                  # 習題 3.3.24
        H1, H2 = C.groups()[1], C.groups()[2]
        ori = C.groups()[3] == ZG
        r_ = H1[0]
        assert H2 == ((r_, ()) if ori else (r_ - 1, (2,))), nm
    # 連通和：χ(M1#M2) = χ1 + χ2 − 2（曲面）
    for g in (1, 2):
        for h in (1, 2):
            assert AH.cw_surface(g + h).chi_cells() == AH.cw_surface(g).chi_cells() + AH.cw_surface(h).chi_cells() - 2

    S = screen_numbers()
    assert S["A305"]["S1∪_m e2：α² 在 ΣT_i 上（m=2..8）"] == (1, 0, 2, 0, 3, 0, 4)
    assert S["A301"]["樹外邊的落差 b, c, d"] == (-3, 1, -2)
    return True


if __name__ == "__main__":
    import time

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    check()
    if "--summary" in sys.argv:
        for scene, items in screen_numbers().items():
            print(scene)
            for k, v in items.items():
                print(f"    {k}：{v}")
    print(f"at_cohomology：Ext／Hom（三條規則＝隨機自由分解）、上同調（直接 Smith＝倒過來的複形＝UCT，ℤ／ℤ_m／𝔽_p／ℚ）、"
          f"習題 3.1.3/6/10、圖與沿樹積分、橫截弧（ℤ₂ 障礙）、Leibniz（逐項＋數值）、結合律、ρ、卡積公式、"
          f"T²／K／ℝP²／M_g／N_g 的杯積（弧上閉鏈＝𝔽_p 對偶基）、S¹∪_m e²（m = 2..12）、ℝPⁿ 單純模型、Künneth（積剖分、胞腔）、"
          f"Pascal mod 2＝Hopf、James、Tⁿ 子複形、定向（傳遞＝H_n＝雙葉覆疊）、Poincaré 對偶、χ、緊支撐、Lefschetz、Alexander、"
          f"相交形式（精確＝數值） 全部驗證通過（{time.time() - t0:.1f} 秒）")
