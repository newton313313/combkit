# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_appendix.py 複製；請改 hatcher_at 那份再同步。
"""
at_appendix.py —— Hatcher《Algebraic Topology》附錄（Appendix，書 pp. 519–539）的數學（純 Python＋numpy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_appendix.py            自我測試 check()，最後印出「at_appendix：…全部驗證通過（x 秒）」
    python utils/at_appendix.py --summary  另外印出 A901–A907 畫面上的每一個數字（screen_numbers()）
場景（記作 AApp）、講義（notes\\app\\make_figs.py）、演示庫（codes\\demos\\app.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\app_formulas.md。照用（不改）：at_cells（AC：Cells、radial_retract）、at_homology（AH：ChainComplex、DeltaComplex、cw_*）、
at_cohomology（ACo：canon、gtex）、at_cohomology_x（ACx：shuffles）。群記法同 ACo：(rank, (撓係數…))。分數一律 Fraction（記作 Fr）。

一、A901 胞腔複形的拓樸（PA.1、PA.2、X4）
    line_cells_met(a, b)：ℝ（0 胞腔＝整數、1 胞腔＝(n, n+1)）裡緊緻集 [a, b] 碰到的胞腔 → (0 胞腔串列, 1 胞腔左端串列)（公式）
    line_cells_sampled(a, b, step)：同一件事用取樣（每個樣本點落在哪個胞腔）；line_subcomplex(a, b)：包住 [a, b] 的最小子複形的胞腔數 (c0, c1)
    earring_point(k)（夏威夷耳環第 k 個圓 C_k：圓心 (1/k, 0)、半徑 1/k 的最遠點 p_k = (2/k, 0)）、earring_dist(k) = 2/k、
    earring_swallowed(rho)：半徑 rho 的球整個包住的圓 C_k 中最小的 k（2/k < rho）；wedge_preimages(k_max)：楔和 ⋁S¹（CW 拓樸）裡 {p_k} 在每個 Φ_k 下的原像點數（全是 1 ⇒ 閉、離散）
二、A902 鄰域 N_ε(A)（PA.3–PA.5）
    DiskCW(zeros)：D² 的胞腔結構（∂D² 上的 0 胞腔在角度 zeros、1 胞腔＝相鄰兩點之間的開弧、2 胞腔＝開圓盤，特徵映射＝恆等）；
      .arc_of(φ)、.s_of(i, φ)／.phi_of(i, s)（第 i 個 1 胞腔的特徵映射 D¹ = [−1, 1] → 弧）、
      .in_N(q, A, eps)：照 p. 522 的歸納定義判斷點 q 是否在 N_ε(A)（A = dict(zeros=…, arcs=…, disk=bool, points=[…])；eps = (ε₁, ε₂)）、
      .collar_formula(q, arcs, eps)：A 是幾段閉弧時 N_ε(A) 的顯式公式（r > 1−ε₂ 且角度落在延長 ε₁·弧長/2 的範圍）——第二種算法
    pa4_schedule(m, top)：PA.4 的時間表（n 維在 t ∈ [1/2ⁿ, 1/2ⁿ⁻¹]，n = m+1..top）；pa4_retract(q, t, eps)：0 胞腔 x = (1, 0) 的 N_ε(x) 先徑向推到邊界、再沿弧縮到 x
    grid_points(n)：圓盤上的格點（核對用）
三、A903 積（TA.6、Dowker 的例子）
    dowker_witness(a, b, J)：給 U = ⋁[0, a_s)、V = ⋁[0, b_j)（a：序列 t ↦ a_t，b：j ↦ b_j），照 p. 524 造 t_j > max(j, 1/b_j)、k > 1/a_t，
      回傳 dict(t, a_t, k, t_k, point, in_U, in_V)；P 的點 (1/s_j, 1/s_j) 在 U×V 裡 ⇒ 楔點在積拓樸下是 P 的極限點
    dowker_cell_count(seqs, J)：每個閉胞腔 I_s × I_j 恰含 P 的一點（⇒ P 在 CW 拓樸下閉）；TA6_EXAMPLES（(X×Y)_c = X×Y 的條件，資料）
四、A904 ENR 與被 CW 複形支配的空間（TA.7、CA.8–CA.10、PA.11、CA.12）
    dyadic_cells(levels, R)：K = 單位圓 ⊂ ℝ²，方框 [−R, R]² 裡 TA.7 證明的二進方塊（第 k 層邊長 1/2^k，不碰 K 且不在更早的方塊裡；由上而下切）→ {k: [(x0, y0)…]}
    dyadic_cells_bottom_up(levels, R)：第二種算法（每一層列舉全部方塊，留下「不碰 K 而父方塊碰 K」的）；square_meets_circle(x0, y0, h)（精確 Fraction）
    cone_embed(theta, t, deg)／cone_unembed(p, deg)：CA.10 把 X = S¹ ∪_deg e² 放進 ℝ²×ℝ²×ℝ：線段 ((1−t)x, t·f(x), t)，f(x) = x^deg；
      cone_project(p, c, H)：投影到 ℝ³（畫圖用；投影下線段會交叉，ℝ⁵ 裡不交）；cone_min_gap(deg, n)：ℝ⁵ 裡不同線段的最小距離（取樣）
    collapse_map(theta, c, w)：CA.9 的 f_i：弧 (c−w, c+w) 同胚地壓到 S¹ − {−1}、弧外送到 −1；circle_embedding(theta, arcs)：(f_1, …, f_m)：S¹ → (S¹)^m ⊂ ℝ^{2m}
    stable_rank(maps, N)：一串整數矩陣（週期重複）合成 N 次後的秩（正向極限 ⊗ℚ 的秩）；DOMINATION（X = S¹∨S¹、Y = S¹ 的 i_*、r_*）、telescope_chain()（PA.11 的四個望遠鏡的 H_1 秩）
五、A905 緊緻開拓樸（PA.13–PA.16，有限空間是本系列的例子）
    FiniteSpace(points, minimal, name)：有限空間（minimal[p] = 含 p 的最小開集 U_p）；.is_open(A)、.opens()、.leq(x, y)（y ∈ U_x）；
      from_subbasis(points, sub)、SIERPINSKI（{0, 1}，開集 ∅、{1}、{0, 1}）、PSEUDO_CIRCLE（a, b 開點、c, d 閉點：S¹ 的四點模型）、DISCRETE2
    continuous_maps(Y, X)、product(Y, Z)、compact_open(Y, X)（子基 M(K, U)，K ⊆ Y 全都緊緻）、pointwise_space(Y, X)（逐點序的上集拓樸——第二種算法）
    exp_law(X, Y, Z)：PA.14 的 f ↦ f̂ 是不是 C(Y×Z, X) → C(Z, C(Y, X)) 的雙射、是不是同胚（有限空間不是 Hausdorff，書外）→ dict
    path_boxes(f, L, eps, n)：PA.13 的盒子 K_i × U_i（K_i = [i/n, (i+1)/n]、U_i = f(c_i) ± ε/2）與 δ = ε/2 − 最大振幅；in_boxes(g, boxes)、sup_dist(f, g)
六、A906 商映射、HEP 與 Strøm 的定理（PA.17、PA.18）
    in_Y(x, t)（Y = X×{0} ∪ A×I，X = [0, 1]、A = (0, 1]）、in_O(x, t)（O = {t < x 或 t = 0}）、strom_witness(n)（(0, 0) 的 1/n 鄰域裡不在 O 的點）、
    closure_witness(n)（(1/n, 1) ∈ Y → (0, 1) ∉ Y：Y 不閉 ⇒ 不是 Hausdorff 空間的收縮核）、O_relatively_open(n)（O∩(X×0)、O∩(A×I) 在格點上是開的）
    cyl_retract(u, s)（映射柱座標 u ∈ [0, 1]（X 在 u = 1）：M_f×I → M_f×0 ∪ X×I，就是 AC.radial_retract_exact 限制在 u ≥ 0）、cyl_retract_numeric(u, s)
七、A907 單純 CW 結構與單純集（Δ-複形、sΔ-複形、PA.19、積）
    monotone(k, n)（Δ[n] 的 k 單形 = 非遞減序列 [k] → [n]，個數 C(n+k+1, k+1)）、product_simplices(p, q, k)（Δ[p]×Δ[q] 的非退化 k 單形）、
    chains_in_grid(p, q, k)（[p]×[q] 裡長 k+1 的嚴格遞增鏈的個數，動態規劃——第二種算法）、nondeg_counts(p, q)、
    ez_factor(simplex)（PA.19：k 單形 = g*(τ)，g 滿射、τ 非退化，唯一）、ez_count(p, q, k)（Σ_j N_j·C(k, j) vs C(p+k+1,k+1)·C(q+k+1,k+1)）、
    rotation_triangle()：Δ² 的三條邊以 1/3 旋轉黏起來（邊字 aaa）：胞腔 (1,1,1)、可排序的頂點順序個數、重心細分後的 Δ-複形（胞腔數、χ、H_*）
八、習題（X1–X5，讀本 L565–L574）
    x1_cover_cells(n_sheets, base)（覆疊的胞腔數＝葉數 × 底的胞腔數）
九、screen_numbers() → {"A901": {…}, …, "A907": {…}}；check()
"""
from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction as Fr
from math import comb

import numpy as np

try:                                    # hatcher_at：codes/utils/at_appendix.py（utils 套件）
    from . import at_cells as AC
    from . import at_cohomology as ACo
    from . import at_cohomology_x as ACx
    from . import at_homology as AH
except ImportError:
    try:                                # combkit：combkit/at_appendix.py
        from .. import at_cells as AC  # type: ignore
        from .. import at_cohomology as ACo  # type: ignore
        from .. import at_cohomology_x as ACx  # type: ignore
        from .. import at_homology as AH  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_appendix.py
        import at_cells as AC  # type: ignore
        import at_cohomology as ACo  # type: ignore
        import at_cohomology_x as ACx  # type: ignore
        import at_homology as AH  # type: ignore

TAU = 2 * math.pi


def htex(Gs) -> str:
    return "(" + ",".join(ACo.gtex(G) for G in Gs) + ")"


# =============================================================================
# 一、A901 胞腔複形的拓樸
# =============================================================================
def line_cells_met(a, b):
    """[a, b] 碰到的 0 胞腔 n（a ≤ n ≤ b）與 1 胞腔 (n, n+1)（a − 1 < n < b）。"""
    a, b = Fr(a), Fr(b)
    return list(range(math.ceil(a), math.floor(b) + 1)), list(range(math.floor(a), math.ceil(b)))


def line_cells_sampled(a, b, step=Fr(1, 64)):
    """第二種算法：在 [a, b] 上取樣（含兩端），每個樣本點 x：整數 → 0 胞腔 x，否則 → 1 胞腔 ⌊x⌋。"""
    a, b, step = Fr(a), Fr(b), Fr(step)
    zeros, ones = set(), set()
    x = a
    pts = []
    while x < b:
        pts.append(x)
        x += step
    pts.append(b)
    pts += [Fr(n) for n in range(math.ceil(a), math.floor(b) + 1)]      # 整數點本身也是樣本
    for x in pts:
        if x.denominator == 1:
            zeros.add(int(x))
        else:
            ones.add(math.floor(x))
    return sorted(zeros), sorted(ones)


def line_subcomplex(a, b):
    lo, hi = math.floor(Fr(a)), math.ceil(Fr(b))
    return hi - lo + 1, hi - lo


def earring_point(k: int):
    return (Fr(2, k), Fr(0))


def earring_dist(k: int) -> Fr:
    x, y = earring_point(k)
    assert y == 0
    return x                                                                # 在 x 軸上：距離就是 x 座標


def earring_swallowed(rho) -> int:
    """C_k ⊂ B(0, rho) ⟺ 2/k < rho；回傳最小的 k。"""
    rho = Fr(rho)
    k = math.floor(2 / rho) + 1
    return k


def wedge_preimages(k_max: int = 6) -> tuple:
    """⋁S¹_k（每個圓一個 1 胞腔、共用一個 0 胞腔）：{p_k} 在 Φ_j 下的原像（p_k 是第 k 瓣的中點 s = 0）。"""
    return tuple(sum(1 for k in range(1, k_max + 1) if k == j) for j in range(1, k_max + 1))


# =============================================================================
# 二、A902 鄰域 N_ε(A)
# =============================================================================
class DiskCW:
    """D² 的胞腔結構：0 胞腔在 ∂D² 的角度 zeros（遞增、[0, 2π)），1 胞腔 i ＝ 角度 (zeros[i], zeros[i+1]) 的開弧，2 胞腔＝開圓盤。"""

    def __init__(self, zeros=(0.0, math.pi)):
        self.zeros = [float(z) % TAU for z in zeros]
        self.m = len(self.zeros)

    def _end(self, i):
        a = self.zeros[i]
        b = self.zeros[(i + 1) % self.m]
        if b <= a:
            b += TAU
        return a, b

    def arc_len(self, i) -> float:
        a, b = self._end(i)
        return b - a

    def arc_of(self, phi, tol=1e-12):
        """角度 φ 在哪個 1 胞腔（回傳 i）；是 0 胞腔時回傳 ("z", j)。"""
        phi = phi % TAU
        for j, z in enumerate(self.zeros):
            if min(abs(phi - z), TAU - abs(phi - z)) < tol:
                return ("z", j)
        for i in range(self.m):
            a, b = self._end(i)
            p = phi if phi >= a else phi + TAU
            if a < p < b:
                return i
        raise ValueError(phi)

    def s_of(self, i, phi) -> float:
        a, b = self._end(i)
        p = phi % TAU
        if p < a:
            p += TAU
        return 2 * (p - a) / (b - a) - 1

    def phi_of(self, i, s) -> float:
        a, b = self._end(i)
        return (a + (s + 1) / 2 * (b - a)) % TAU

    # ---- p. 522 的歸納定義 ----
    def _N0(self, A) -> set:
        z = set(A.get("zeros", ()))
        for i in A.get("arcs", ()):
            z |= {i, (i + 1) % self.m}
        if A.get("disk"):
            z |= set(range(self.m))
        for q in A.get("points", ()):
            r = math.hypot(*q)
            if abs(r - 1) < 1e-12:
                c = self.arc_of(math.atan2(q[1], q[0]))
                if isinstance(c, tuple):
                    z.add(c[1])
        return z

    def _in_N1(self, i, s, A, eps) -> bool:
        e1 = eps[0]
        if A.get("disk") or i in A.get("arcs", ()):
            return True
        for q in A.get("points", ()):
            if abs(math.hypot(*q) - 1) < 1e-12:
                c = self.arc_of(math.atan2(q[1], q[0]))
                if c == i and abs(self.s_of(i, math.atan2(q[1], q[0])) - s) < e1:
                    return True
        N0 = self._N0(A)
        end = (i + 1) % self.m if s > 0 else i
        return abs(s) > 1 - e1 and end in N0

    def in_boundary_N(self, phi, A, eps) -> bool:
        c = self.arc_of(phi)
        if isinstance(c, tuple):
            return c[1] in self._N0(A)
        return self._in_N1(c, self.s_of(c, phi), A, eps)

    def in_N(self, q, A, eps) -> bool:
        x, y = float(q[0]), float(q[1])
        r = math.hypot(x, y)
        if r > 1 + 1e-12:
            return False
        if abs(r - 1) < 1e-12:
            return self.in_boundary_N(math.atan2(y, x), A, eps)
        if A.get("disk"):
            return True
        e2 = eps[1]
        for p in A.get("points", ()):
            if math.hypot(*p) < 1 - 1e-12 and math.hypot(x - p[0], y - p[1]) < e2:
                return True
        return r > 1 - e2 and self.in_boundary_N(math.atan2(y, x), A, eps)

    def collar_formula(self, q, arcs, eps) -> bool:
        """A = 幾段閉弧（子複形）時的顯式公式：角度在 [θ_a − δ_左, θ_b + δ_右]（δ = ε₁·相鄰弧長/2；端點開）、
        邊界上或 r > 1 − ε₂。第二種算法（不走歸納定義）。"""
        x, y = float(q[0]), float(q[1])
        r = math.hypot(x, y)
        if r > 1 + 1e-12 or (r < 1 - 1e-12 and r <= 1 - eps[1]):
            return False
        phi = math.atan2(y, x) % TAU
        for i in arcs:
            a, b = self._end(i)
            lo = a - eps[0] * self.arc_len((i - 1) % self.m) / 2
            hi = b + eps[0] * self.arc_len((i + 1) % self.m) / 2
            for p in (phi, phi + TAU, phi - TAU):
                if a <= p <= b or lo < p < hi:
                    return True
        return False


def pa4_schedule(m: int = 0, top: int = 3) -> tuple:
    """PA.4：x ∈ X^m − X^{m−1}；n 維（n > m）的那一層在 t ∈ [1/2ⁿ, 1/2ⁿ⁻¹] 徑向壓到 N^{n−1}_ε(x)。"""
    return tuple((Fr(1, 2 ** n), Fr(1, 2 ** (n - 1))) for n in range(m + 1, top + 1))


def pa4_retract(q, t, eps=(0.3, 0.3)):
    """DiskCW((0, π)) 的 0 胞腔 x = (1, 0) 的 N_ε(x)：t ∈ [1/4, 1/2] 徑向推到邊界（2 維那層），t ∈ [1/2, 1] 沿弧縮到 x（1 維那層）。"""
    x, y = float(q[0]), float(q[1])
    r, phi = math.hypot(x, y), math.atan2(y, x)
    if t > 0.25:
        s = min((t - 0.25) / 0.25, 1.0)
        r = r + s * (1 - r)
    if t > 0.5:
        s = min((t - 0.5) / 0.5, 1.0)
        phi = phi * (1 - s)
    return np.array([r * math.cos(phi), r * math.sin(phi)])


def grid_points(n: int = 41):
    xs = np.linspace(-1, 1, n)
    pts = [(x, y) for x in xs for y in xs if x * x + y * y < 1 - 1e-9]
    pts += [(math.cos(a), math.sin(a)) for a in np.linspace(0, TAU, 4 * n, endpoint=False)]
    return pts


# =============================================================================
# 三、A903 積
# =============================================================================
def dowker_witness(a, b, J: int = 5) -> dict:
    """p. 524：t_j = max(j, ⌊1/b_j⌋) + 1（> max(j, 1/b_j)）、k = ⌊1/a_t⌋ + 1（> 1/a_t），點 (1/t_k, 1/t_k) ∈ I_t × I_k。"""
    def t(j):
        return max(j, math.floor(1 / Fr(b(j)))) + 1

    at = Fr(a(t))
    k = max(1, math.floor(1 / at) + 1)
    tk = t(k)
    pt = Fr(1, tk)
    return dict(t=tuple(t(j) for j in range(1, J + 1)), a_t=at, k=k, t_k=tk, point=(pt, pt),
                in_U=pt < at, in_V=pt < Fr(b(k)))


def dowker_cell_count(seqs, J: int = 6) -> list:
    """seqs：幾個序列（函式 j ↦ s_j）；P = {(1/s_j, 1/s_j) ∈ I_s × I_j}。回傳每個閉胞腔 I_s × I_j 裡 P 的點數（只看列出的序列與 j ≤ J）。"""
    P = [(si, j, Fr(1, s(j))) for si, s in enumerate(seqs) for j in range(1, J + 1)]
    out = []
    for si in range(len(seqs)):
        for j in range(1, J + 1):
            out.append(sum(1 for (sj, jj, v) in P if sj == si and jj == j and 0 < v <= 1))   # 兩座標 > 0：在開胞腔裡
    return out


TA6_EXAMPLES = [   # (X, Y, (X×Y)_c = X×Y？, 理由)——TA.6 的條件（資料）
    ("S¹", "S¹", True, "有限複形（局部緊緻）"),
    ("ℝ", "ℝ", True, "兩邊都可數個胞腔"),
    ("任意 CW", "I", True, "I 局部緊緻（同倫 X×I）"),
    ("⋁_s I_s", "⋁_j I_j", False, "Dowker：不可數個胞腔、兩邊都不局部緊緻"),
]


# =============================================================================
# 四、A904 ENR 與支配
# =============================================================================
def square_meets_circle(x0, y0, h) -> bool:
    """閉方塊 [x0, x0+h]×[y0, y0+h] 與單位圓相交 ⟺ 到原點的最小距離² ≤ 1 ≤ 最大距離²（精確）。"""
    x0, y0, h = Fr(x0), Fr(y0), Fr(h)

    def lo(a, w):
        return Fr(0) if a <= 0 <= a + w else min(abs(a), abs(a + w))

    mn = lo(x0, h) ** 2 + lo(y0, h) ** 2
    mx = max(abs(x0), abs(x0 + h)) ** 2 + max(abs(y0), abs(y0 + h)) ** 2
    return mn <= 1 <= mx


def dyadic_cells(levels: int = 3, R: int = 2) -> dict:
    out = {k: [] for k in range(levels + 1)}
    todo = [(Fr(x), Fr(y)) for x in range(-R, R) for y in range(-R, R)]
    for k in range(levels + 1):
        h = Fr(1, 2 ** k)
        nxt = []
        for x0, y0 in todo:
            if square_meets_circle(x0, y0, h):
                nxt += [(x0 + dx * h / 2, y0 + dy * h / 2) for dx in (0, 1) for dy in (0, 1)]
            else:
                out[k].append((x0, y0))
        todo = nxt
    return out


def dyadic_cells_bottom_up(levels: int = 3, R: int = 2) -> dict:
    out = {}
    for k in range(levels + 1):
        h = Fr(1, 2 ** k)
        n = 2 * R * 2 ** k
        cells = []
        for i in range(n):
            for j in range(n):
                x0, y0 = -R + i * h, -R + j * h
                if square_meets_circle(x0, y0, h):
                    continue
                if k == 0:
                    cells.append((x0, y0))
                    continue
                H = 2 * h
                px, py = -R + math.floor((x0 + R) / H) * H, -R + math.floor((y0 + R) / H) * H
                if square_meets_circle(px, py, H):
                    cells.append((x0, y0))
        out[k] = sorted(cells)
    return out


def cone_embed(theta, t, deg: int = 2) -> np.ndarray:
    """CA.10：x = e^{iθ} ∈ S¹ = ∂D²，f(x) = x^deg ∈ A = S¹ ⊂ ℝ²；線段點 ((1−t)x, t·f(x), t) ∈ ℝ²×ℝ²×ℝ。"""
    x = np.array([math.cos(theta), math.sin(theta)])
    f = np.array([math.cos(deg * theta), math.sin(deg * theta)])
    return np.r_[(1 - t) * x, t * f, t]


def cone_unembed(p, deg: int = 2):
    """反過來（0 < t < 1）：t 是最後一個座標、x = u/(1−t)；回傳 (θ, t)，並檢查 w = t·f(x)。"""
    p = np.asarray(p, float)
    t = p[4]
    x = p[:2] / (1 - t)
    th = math.atan2(x[1], x[0])
    w = t * np.array([math.cos(deg * th), math.sin(deg * th)])
    assert np.allclose(w, p[2:4], atol=1e-9)
    return th, t


def cone_project(p, c: float = 0.45, H: float = 1.6) -> np.ndarray:
    """ℝ⁵ → ℝ³ 的投影（畫圖用）：(u + c·w, H·t)。"""
    p = np.asarray(p, float)
    return np.array([p[0] + c * p[2], p[1] + c * p[3], H * p[4]])


def cone_min_gap(deg: int = 2, n: int = 24, ts=(0.25, 0.5, 0.75)) -> tuple:
    """ℝ⁵ 裡：不同 θ（t < 1）的點的最小距離；投影到 ℝ³ 後的最小距離（會變成 0 附近＝交叉）。"""
    pts = [(th, t) for th in np.linspace(0, TAU, n, endpoint=False) for t in ts]
    d5, d3 = 9.0, 9.0
    for (a, s), (b, t) in itertools.combinations(pts, 2):
        if abs(a - b) < 1e-12:
            continue
        P, Q = cone_embed(a, s, deg), cone_embed(b, t, deg)
        d5 = min(d5, float(np.linalg.norm(P - Q)))
        d3 = min(d3, float(np.linalg.norm(cone_project(P) - cone_project(Q))))
    return d5, d3


def cone_crossing(t: float = 0.75, c: float = 0.45) -> dict:
    """deg = 2 的投影交叉點：同一高度 t 上 g(z) = (1−t)z + c·t·z² 在 z ≠ w 時相等 ⟺ z + w = −(1−t)/(ct)，
    即 z, w = e^{±iα}、cos α = −(1−t)/(2ct)（要 t ≥ 1/(1+2c)）。回傳 α、投影後的距離（0）、ℝ⁵ 裡的距離（> 0）。"""
    a, b = 1 - t, c * t
    al = math.acos(-a / (2 * b))
    P, Q = cone_embed(al, t), cone_embed(-al, t)
    return dict(alpha=al, t_min=1 / (1 + 2 * c), d3=float(np.linalg.norm(cone_project(P, c) - cone_project(Q, c))),
                d5=float(np.linalg.norm(P - Q)))


def collapse_map(theta, c, w) -> np.ndarray:
    """CA.9 的 f_i（M = S¹，球 B_i ＝ 弧 (c−w, c+w)）：B_i 同胚地映到 S¹ − {−1}，弧外 ↦ −1。"""
    d = (theta - c + math.pi) % TAU - math.pi
    if abs(d) >= w:
        return np.array([-1.0, 0.0])
    phi = math.pi * d / w
    return np.array([math.cos(phi), math.sin(phi)])


def circle_embedding(theta, arcs=((0.0, 2.2), (math.pi, 2.2))) -> np.ndarray:
    return np.concatenate([collapse_map(theta, c, w) for c, w in arcs])


DOMINATION = {   # X = S¹_a ∨ S¹_b、Y = S¹：i = 第一個圓的包含、r = 壓掉第二個圓；H_1 上的矩陣
    "i": [[1], [0]], "r": [[1, 0]],
}


def stable_rank(maps, N: int = 12) -> int:
    """週期重複 maps（整數矩陣，從右往左作用：G_0 → G_1 → …）合成 N 個之後的秩（正向極限 ⊗ ℚ 的秩）。"""
    M = None
    for k in range(N):
        A = np.array(maps[k % len(maps)], dtype=object)
        M = A if M is None else AH.mm(A, M)
    return AH.rank_Q(M)


def telescope_chain() -> dict:
    """PA.11：T(ir, ir, …) ≃ T(r, i, r, i, …) ≃ T(i, r, i, r, …) ≃ T(ri, ri, …) ≃ Y：四個望遠鏡的 H_1 秩（正向極限）。"""
    i, r = DOMINATION["i"], DOMINATION["r"]
    ir = AH.mm(np.array(i, dtype=object), np.array(r, dtype=object)).tolist()
    ri = AH.mm(np.array(r, dtype=object), np.array(i, dtype=object)).tolist()
    return {"ir": ir, "ri": ri,
            "T(ir,ir,…)": stable_rank([ir]), "T(r,i,r,i,…)": stable_rank([r, i]),
            "T(i,r,i,r,…)": stable_rank([i, r]), "T(ri,ri,…)": stable_rank([ri])}


# =============================================================================
# 五、A905 緊緻開拓樸（有限空間）
# =============================================================================
class FiniteSpace:
    """有限空間：points（可雜湊的標籤）、minimal[p] = U_p（含 p 的最小開集）。開集＝每個點的 U_p 都在裡面的集合。"""

    def __init__(self, points, minimal, name=""):
        self.points = list(points)
        self.U = {p: frozenset(minimal[p]) for p in self.points}
        self.name = name

    @classmethod
    def from_subbasis(cls, points, sub, name=""):
        pts = list(points)
        U = {p: frozenset(pts) for p in pts}
        for S in sub:
            S = frozenset(S)
            for p in S:
                U[p] = U[p] & S
        return cls(pts, U, name)

    def is_open(self, A) -> bool:
        A = frozenset(A)
        return all(self.U[p] <= A for p in A)

    def opens(self) -> list:
        out = []
        for k in range(len(self.points) + 1):
            for A in itertools.combinations(self.points, k):
                if self.is_open(A):
                    out.append(frozenset(A))
        return out

    def leq(self, x, y) -> bool:
        """特殊化序：x ≤ y ⟺ y ∈ U_x（開集＝上集）。"""
        return y in self.U[x]

    def __len__(self):
        return len(self.points)


SIERPINSKI = FiniteSpace([0, 1], {0: [0, 1], 1: [1]}, "Sierpinski")
PSEUDO_CIRCLE = FiniteSpace("abcd", {"a": "a", "b": "b", "c": "abc", "d": "abd"}, "四點圓")
DISCRETE2 = FiniteSpace([0, 1], {0: [0], 1: [1]}, "兩點離散")
POINT = FiniteSpace([0], {0: [0]}, "一點")


def is_continuous(f: dict, Y: FiniteSpace, X: FiniteSpace) -> bool:
    """f: Y → X（dict）連續 ⟺ f(U_y) ⊆ U_{f(y)}。"""
    return all(f[q] in X.U[f[y]] for y in Y.points for q in Y.U[y])


def continuous_maps(Y: FiniteSpace, X: FiniteSpace) -> list:
    out = []
    for vals in itertools.product(X.points, repeat=len(Y)):
        f = dict(zip(Y.points, vals))
        if is_continuous(f, Y, X):
            out.append(tuple(vals))
    return out


def continuous_maps_preimage(Y: FiniteSpace, X: FiniteSpace) -> list:
    """第二種算法：開集的原像是開集（全部開集都檢查）。"""
    opX = X.opens()
    out = []
    for vals in itertools.product(X.points, repeat=len(Y)):
        f = dict(zip(Y.points, vals))
        if all(Y.is_open([y for y in Y.points if f[y] in U]) for U in opX):
            out.append(tuple(vals))
    return out


def product(Y: FiniteSpace, Z: FiniteSpace) -> FiniteSpace:
    pts = [(y, z) for y in Y.points for z in Z.points]
    return FiniteSpace(pts, {(y, z): [(a, b) for a in Y.U[y] for b in Z.U[z]] for y, z in pts}, f"{Y.name}×{Z.name}")


def compact_open(Y: FiniteSpace, X: FiniteSpace) -> FiniteSpace:
    """C(Y, X) 的緊緻開拓樸：子基 M(K, U) = {f : f(K) ⊆ U}，K ⊆ Y（有限集都緊緻）、U 開。點＝ f 的值元組（依 Y.points 的順序）。"""
    maps = continuous_maps(Y, X)
    sub = []
    for k in range(len(Y) + 1):
        for K in itertools.combinations(range(len(Y)), k):
            for U in X.opens():
                sub.append([f for f in maps if all(f[i] in U for i in K)])
    return FiniteSpace.from_subbasis(maps, sub, f"C({Y.name},{X.name})")


def pointwise_space(Y: FiniteSpace, X: FiniteSpace) -> FiniteSpace:
    """第二種算法：連續映射的逐點序 f ≤ g ⟺ 每個 y 都 f(y) ≤ g(y)；開集＝上集（U_f = {g : g ≥ f}）。"""
    maps = continuous_maps(Y, X)
    return FiniteSpace(maps, {f: [g for g in maps if all(X.leq(a, b) for a, b in zip(f, g))] for f in maps},
                       f"C({Y.name},{X.name})序")


def same_space(A: FiniteSpace, B: FiniteSpace) -> bool:
    return set(A.points) == set(B.points) and all(A.U[p] == B.U[p] for p in A.points)


def exp_law(X: FiniteSpace, Y: FiniteSpace, Z: FiniteSpace) -> dict:
    """PA.14 (b)(c)：f: Y×Z → X ↦ f̂: Z → X^Y，f̂(z)(y) = f(y, z)。回傳兩邊的個數、雙射與否、（兩邊都取緊緻開拓樸時）同胚與否。"""
    YZ = product(Y, Z)
    left = compact_open(YZ, X)
    XY = compact_open(Y, X)
    right = compact_open(Z, XY)
    idx = {p: i for i, p in enumerate(YZ.points)}

    def hat(f):
        return tuple(tuple(f[idx[(y, z)]] for y in Y.points) for z in Z.points)

    img = {f: hat(f) for f in left.points}
    bij = len(set(img.values())) == len(img) and set(img.values()) == set(right.points)
    homeo = bij and all(frozenset(img[g] for g in left.U[f]) == right.U[img[f]] for f in left.points)
    return dict(left=len(left), right=len(right), bijective=bij, homeomorphic=homeo)


def path_boxes(f, L: float, eps: float, n: int = None) -> dict:
    """PA.13（X = ℝ、Y = I）：K_i = [i/n, (i+1)/n]，U_i = (f(c_i) − ε/2, f(c_i) + ε/2)，c_i 中點；n 取使 L/(2n) < ε/3 的最小值（L：Lipschitz 常數）。
    回傳 dict(n, boxes=[(a, b, lo, hi)], osc（取樣的最大 |f − f(c_i)|）, delta = ε/2 − osc)：B_δ(f) ⊆ ∩M(K_i, U_i) ⊆ B_{5ε/6}(f)。"""
    if n is None:
        n = math.floor(3 * L / (2 * eps)) + 1
    boxes, osc = [], 0.0
    for i in range(n):
        a, b = i / n, (i + 1) / n
        c = (a + b) / 2
        fc = f(c)
        boxes.append((a, b, fc - eps / 2, fc + eps / 2))
        osc = max(osc, max(abs(f(t) - fc) for t in np.linspace(a, b, 201)))
    return dict(n=n, boxes=boxes, osc=osc, delta=eps / 2 - osc)


def in_boxes(g, boxes, m: int = 201) -> bool:
    return all(lo < g(t) < hi for a, b, lo, hi in boxes for t in np.linspace(a, b, m))


def sup_dist(f, g, m: int = 4001) -> float:
    return max(abs(f(t) - g(t)) for t in np.linspace(0, 1, m))


# =============================================================================
# 六、A906 HEP 與 Strøm
# =============================================================================
def in_Y(x, t) -> bool:
    x, t = Fr(x), Fr(t)
    return (t == 0 and 0 <= x <= 1) or (0 < x <= 1 and 0 <= t <= 1)


def in_O(x, t) -> bool:
    x, t = Fr(x), Fr(t)
    return in_Y(x, t) and (t < x or t == 0)


def strom_witness(n: int):
    """(0, 0) ∈ O，但距離 √5/(3n) < 1/n 的 (1/(3n), 2/(3n)) 在 Y 裡、不在 O 裡 ⇒ O 在 Y 裡不開。"""
    p = (Fr(1, 3 * n), Fr(2, 3 * n))
    return p, in_Y(*p), in_O(*p), (p[0] ** 2 + p[1] ** 2) < Fr(1, n * n)


def closure_witness(n: int):
    """(1/n, 1) ∈ Y、距 (0, 1) 為 1/n，而 (0, 1) ∉ Y ⇒ Y 在 X×I 裡不閉 ⇒ 不是收縮核（Hausdorff 空間的收縮核是閉的）。"""
    return (Fr(1, n), Fr(1)), in_Y(Fr(1, n), 1), in_Y(0, 1)


def O_relatively_open(n: int = 12) -> bool:
    """格點核對：O ∩ (A×I) 的每一點 (x, t)（x > 0）有一個 A×I 裡的小鄰域留在 O 裡（半徑 (x − t)/2 或 x/2）；O ∩ (X×0) = X×0。"""
    pts = [(Fr(i, n), Fr(j, n)) for i in range(1, n + 1) for j in range(n + 1)]
    for x, t in pts:
        if not in_O(x, t) or t == 0:
            continue
        rho = (x - t) / 2
        for dx, dt in ((rho / 2, 0), (-rho / 2, 0), (0, rho / 2), (0, -rho / 2), (rho / 3, rho / 3)):
            q = (x + dx, t + dt)
            if 0 < q[0] <= 1 and 0 <= q[1] <= 1 and not in_O(*q):
                return False
    return all(in_O(Fr(i, n), 0) for i in range(n + 1))


def cyl_retract(u, s):
    """映射柱 M_f 的座標 (x, u)（u ∈ [0, 1]，X 在 u = 1、Y 在 u = 0）：(u, s) ↦ AC.radial_retract_exact(u, s)（從 (0, 2) 徑向投影，限制在 u ≥ 0）。"""
    return AC.radial_retract_exact(Fr(u), Fr(s))


def cyl_retract_numeric(u, s):
    x, s2 = AC.radial_retract_numeric(float(u), float(s))
    return float(np.atleast_1d(x)[0]), float(s2)


# =============================================================================
# 七、A907 單純 CW 結構與單純集
# =============================================================================
def monotone(k: int, n: int) -> list:
    """Δ[n]（= Δ(Δⁿ)）的 k 單形：非遞減序列 (a_0 ≤ … ≤ a_k)，a_i ∈ {0..n}。"""
    return list(itertools.combinations_with_replacement(range(n + 1), k + 1))


def product_simplices(p: int, q: int, k: int) -> list:
    """Δ[p]×Δ[q] 的非退化 k 單形：(a, b) 使相鄰的 (a_i, b_i) 全都不同（g* 只對每個因子作用，退化＝某個 s_i 同時重複）。"""
    out = []
    for a in monotone(k, p):
        for b in monotone(k, q):
            v = list(zip(a, b))
            if all(v[i] != v[i + 1] for i in range(k)):
                out.append(tuple(v))
    return out


def chains_in_grid(p: int, q: int, k: int) -> int:
    """第二種算法：[p]×[q]（積序）裡長 k+1 的嚴格遞增鏈個數（動態規劃）。"""
    pts = [(i, j) for i in range(p + 1) for j in range(q + 1)]
    cnt = {v: 1 for v in pts}
    for _ in range(k):
        cnt = {v: sum(cnt[u] for u in pts if u != v and u[0] <= v[0] and u[1] <= v[1]) for v in pts}
    return sum(cnt.values())


def nondeg_counts(p: int, q: int) -> tuple:
    return tuple(len(product_simplices(p, q, k)) for k in range(p + q + 2))


def ez_factor(simplex):
    """PA.19（Eilenberg–Zilber）：k 單形（頂點序列，可有相鄰重複）＝ g*(τ)：τ = 去掉相鄰重複的序列、g：[k] → [j] 是滿射（非遞減）。"""
    tau, g = [], []
    for v in simplex:
        if not tau or tau[-1] != v:
            tau.append(v)
        g.append(len(tau) - 1)
    return tuple(g), tuple(tau)


def ez_count(p: int, q: int, k: int) -> tuple:
    """(Σ_j N_j·C(k, j), C(p+k+1, k+1)·C(q+k+1, k+1))：每個 k 單形唯一地是 g*(τ)，[k] → [j] 的非遞減滿射有 C(k, j) 個。"""
    N = nondeg_counts(p, q)
    return sum(N[j] * comb(k, j) for j in range(min(k, len(N) - 1) + 1)), comb(p + k + 1, k + 1) * comb(q + k + 1, k + 1)


def rotation_triangle() -> dict:
    """p. 534：Δ² 的三條邊以 1/3 旋轉黏起來（[v0,v1] → [v1,v2] → [v2,v0]，邊字 aaa）。
    (1) 胞腔 (1, 1, 1)、H_* = M(ℤ_3, 1)（AH.cw_moore(3, 1)）；(2) 頂點的 6 種排序中與黏合相容的個數（0：要 v0<v1 ⟺ v1<v2 ⟺ v2<v0）；
    (3) 重心細分後依「頂點 < 邊中點 < 重心」排序的 Δ-複形：頂點 V、M、C；邊 h1、h2（半邊兩類）、e_0..e_2（v_i–C）、f_0..f_2（中點–C）；6 個三角形。"""
    cw = AH.cw_moore(3, 1)
    ok = 0
    for perm in itertools.permutations(range(3)):
        lt = {(perm[i], perm[j]) for i in range(3) for j in range(i + 1, 3)}
        conds = [(0, 1) in lt, (1, 2) in lt, (2, 0) in lt]
        ok += len(set(conds)) == 1
    simp = {0: ["V", "M", "C"], 1: ["h1", "h2", "e0", "e1", "e2", "f01", "f12", "f20"],
            2: [f"T{i}" for i in range(6)]}
    E = {name: i for i, name in enumerate(simp[1])}
    f1 = [(1, 0), (1, 0), (2, 0), (2, 0), (2, 0), (2, 1), (2, 1), (2, 1)]       # (d_0, d_1)
    # 三角形 [v_i, m, C]：d_0 = [m, C]、d_1 = [v_i, C]、d_2 = [v_i, m]（半邊的類）
    tri = [("f01", "e0", "h1"), ("f01", "e1", "h2"), ("f12", "e1", "h1"), ("f12", "e2", "h2"), ("f20", "e2", "h1"), ("f20", "e0", "h2")]
    f2 = [tuple(E[x] for x in t) for t in tri]
    D = AH.DeltaComplex(simp, {1: f1, 2: f2}, title="旋轉三角形的重心細分")
    return dict(cells=(1, 1, 1), cw_groups=[ACo.canon(G) for G in cw.groups()], orderable=ok,
                sd_counts=D.counts(), sd_chi=D.chi, sd_groups=[ACo.canon(G) for G in D.groups()], sd_ok=D.check_identities())


# =============================================================================
# 八、習題
# =============================================================================
def x1_cover_cells(n_sheets: int, base: AC.Cells) -> AC.Cells:
    """習題 X1：覆疊 X̃ → X 的胞腔＝每個胞腔的 n 個提升。"""
    return AC.Cells(*[n_sheets * c for c in base.c])


# =============================================================================
# 九、screen_numbers、check
# =============================================================================
def _frs(xs) -> tuple:
    return tuple(str(Fr(x)) for x in xs)


def _b_sq(j):
    return Fr(1, j * j)


def _a_sum3(t):
    return Fr(1, t(1) + t(2) + t(3))


def screen_numbers() -> dict:
    S = {}
    z, o = line_cells_met(Fr(-5, 2), Fr(16, 5))
    S["A901"] = {
        "[−2.5, 3.2] 碰到的 0 胞腔、1 胞腔個數": (len(z), len(o)),
        "[−2.5, 3.2] 碰到的 0 胞腔": tuple(z),
        "包住 [−2.5, 3.2] 的最小子複形 [−3, 4] 的胞腔 (c0, c1)": line_subcomplex(Fr(-5, 2), Fr(16, 5)),
        "耳環：p_k 到楔點的距離，k=1..5": _frs(earring_dist(k) for k in range(1, 6)),
        "耳環：半徑 1/2 的球整個包住 C_k 的最小 k": earring_swallowed(Fr(1, 2)),
        "楔和：{p_k} 在每個 Φ_k 下的原像點數（k=1..6）": wedge_preimages(6),
    }
    X = DiskCW((0.0, math.pi))
    eps = (0.2, 0.25)
    S["A902"] = {
        "PA.4 時間表：n=1,2,3 的 [1/2ⁿ, 1/2ⁿ⁻¹]": tuple(_frs(iv) for iv in pa4_schedule(0, 3)),
        "上弧的 N_ε：角度範圍（度）": (round(-eps[0] * 90), round(180 + eps[0] * 90)),
        "ε = (ε₁, ε₂)": eps,
        "PA.3：A=圓心、B=下半圓弧，距離與可用的 ε₂ 上限": (1, "1/2"),
        "S² = 上半球 ∪ 下半球（交＝赤道）：H̃_2(S²)、H̃_1(S¹)": (ACo.gtex(AH.cw_sphere(2).groups()[2]), ACo.gtex(AH.cw_circle().groups()[1])),
    }
    W = dowker_witness(_a_sum3, _b_sq)
    S["A903"] = {
        "S¹×S¹ 的胞腔": (AC.sphere(1) * AC.sphere(1)).c,
        "Dowker：b_j=1/j²，t_1..t_5": W["t"],
        "Dowker：a_t=1/(t_1+t_2+t_3)": str(W["a_t"]),
        "Dowker：k、t_k": (W["k"], W["t_k"]),
        "Dowker：點 (1/t_k, 1/t_k)": _frs(W["point"]),
        "Dowker：1/t_k < a_t、1/t_k < b_k": (W["in_U"], W["in_V"]),
        "TA.6 的例子：(X×Y)_c = X×Y？": tuple(e[2] for e in TA6_EXAMPLES),
    }
    dy = dyadic_cells(3, 2)
    tc = telescope_chain()
    S["A904"] = {
        "二進方塊（方框 [−2,2]²、K=單位圓）每層個數，k=0..3": tuple(len(dy[k]) for k in range(4)),
        "CA.10：S¹∪_2e² 放進 ℝ^k×ℝ^m×ℝ 的維數 (k, m, 總)": (2, 2, 5),
        "CA.10：f(x)=f(−x)（θ=π/6 與 7π/6，t=1 的端點重合）": bool(np.allclose(cone_embed(math.pi / 6, 1.0), cone_embed(7 * math.pi / 6, 1.0))),
        "CA.10：投影到 ℝ³ 的交叉（t=3/4、θ=±α，α 取整度；ℝ⁵ 距離兩位）": (round(math.degrees(cone_crossing(0.75)["alpha"])),
                                                              round(cone_crossing(0.75)["d5"], 2)),
        "CA.9：S¹ 用兩段弧 → (S¹)²⊂ℝ⁴": (2, 4),
        "PA.11：ir、ri 在 H_1 上": (str(tc["ir"]), str(tc["ri"])),
        "PA.11：四個望遠鏡的 H_1 秩": (tc["T(ir,ir,…)"], tc["T(r,i,r,i,…)"], tc["T(i,r,i,r,…)"], tc["T(ri,ri,…)"]),
        "小挑戰：方框 [−3,3]² 第 0 層方塊數": len(dyadic_cells(0, 3)[0]),
    }
    e1 = exp_law(SIERPINSKI, SIERPINSKI, SIERPINSKI)
    e2 = exp_law(SIERPINSKI, SIERPINSKI, PSEUDO_CIRCLE)
    pb = path_boxes(lambda t: math.sin(TAU * t), TAU, 1.2)
    S["A905"] = {
        "|C(S,S)|（S＝Sierpinski）": len(continuous_maps(SIERPINSKI, SIERPINSKI)),
        "四點圓的開集數＝|C(四點圓,S)|": (len(PSEUDO_CIRCLE.opens()), len(continuous_maps(PSEUDO_CIRCLE, SIERPINSKI))),
        "|C(S×S,S)|、|C(S,C(S,S))|": (e1["left"], e1["right"]),
        "|C(S×四點圓,S)|、|C(四點圓,C(S,S))|": (e2["left"], e2["right"]),
        "指數律：雙射、同胚（兩例）": (e1["bijective"], e1["homeomorphic"], e2["bijective"], e2["homeomorphic"]),
        "PA.13：f=sin 2πt、ε=1.2 的盒子數 n": pb["n"],
        "PA.13：δ=ε/2−振幅（兩位小數）": round(pb["delta"], 2),
        "小挑戰：|C(S,四點圓)|": len(continuous_maps(SIERPINSKI, PSEUDO_CIRCLE)),
    }
    S["A906"] = {
        "Strøm 反例：(0,0) 的 1/n 鄰域裡不在 O 的點，n=1..3": tuple(_frs(strom_witness(n)[0]) for n in range(1, 4)),
        "Y 不閉：(1/n,1)∈Y、(0,1)∈Y？": (closure_witness(5)[1], closure_witness(5)[2]),
        "r(1/2,1/2)、r(9/10,1/2)、r(1,1/2)": tuple(_frs(cyl_retract(u, Fr(1, 2))) for u in (Fr(1, 2), Fr(9, 10), Fr(1))),
    }
    rt = rotation_triangle()
    S["A907"] = {
        "Δ(Δ¹)×Δ(Δ¹) 非退化單形數（維 0..3）": nondeg_counts(1, 1),
        "Δ(Δ²)×Δ(Δ¹) 非退化單形數（維 0..4）": nondeg_counts(2, 1),
        "Δᵖ×Δ^q 的頂維單形數 (1,1),(2,1),(2,2),(3,2)": tuple(comb(p + q, p) for p, q in ((1, 1), (2, 1), (2, 2), (3, 2))),
        "Δ(Δ¹)×Δ(Δ¹) 的 k 單形數 (k+2)²，k=0..4": tuple(ez_count(1, 1, k)[1] for k in range(5)),
        "Δ[1] 的 k 單形數、非退化數，k=0..3": (tuple(len(monotone(k, 1)) for k in range(4)), tuple(comb(2, k + 1) for k in range(4))),
        "旋轉三角形：胞腔、可排序的頂點順序（共 6 種）": (rt["cells"], rt["orderable"]),
        "旋轉三角形的 H_*": htex(rt["cw_groups"]),
        "重心細分後的胞腔、χ": (rt["sd_counts"], rt["sd_chi"]),
        "Δⁿ 重心細分的頂維單形數 n=1,2,3": tuple(math.factorial(n + 1) for n in (1, 2, 3)),
        "習題 X1：S²→RP² 的胞腔（底、覆疊）": (AC.rp(2).c, x1_cover_cells(2, AC.rp(2)).c),
    }
    return S


def check() -> bool:
    S = screen_numbers()
    # ---- A901 ----
    for a, b in ((Fr(-5, 2), Fr(16, 5)), (Fr(0), Fr(3)), (Fr(1, 3), Fr(2, 3)), (Fr(-7, 4), Fr(-1))):
        assert line_cells_met(a, b) == line_cells_sampled(a, b), (a, b)
    assert S["A901"]["[−2.5, 3.2] 碰到的 0 胞腔、1 胞腔個數"] == (6, 7)
    assert S["A901"]["包住 [−2.5, 3.2] 的最小子複形 [−3, 4] 的胞腔 (c0, c1)"] == (8, 7)
    for k in range(1, 8):
        P = np.array([1 / k, 0.0]) + (1 / k) * np.array([1.0, 0.0])            # 圓心 + 半徑·(1, 0)
        assert abs(np.linalg.norm(P) - float(earring_dist(k))) < 1e-12
    rho = Fr(1, 2)
    k0 = earring_swallowed(rho)
    assert Fr(2, k0) < rho <= Fr(2, k0 - 1) and k0 == 5
    assert S["A901"]["楔和：{p_k} 在每個 Φ_k 下的原像點數（k=1..6）"] == (1,) * 6
    # ---- A902 ----
    X = DiskCW((0.0, math.pi))
    eps = (0.2, 0.25)
    pts = grid_points(41)
    A, B = dict(arcs=[0]), dict(arcs=[1])
    AB = dict(zeros=[0, 1])
    for q in pts:
        assert X.in_N(q, A, eps) == X.collar_formula(q, [0], eps), q
        assert X.in_N(q, B, eps) == X.collar_formula(q, [1], eps), q
        assert (X.in_N(q, A, eps) and X.in_N(q, B, eps)) == X.in_N(q, AB, eps), q          # PA.5 的 N(A)∩N(B) = N(A∩B)
    C, Bd = dict(points=[(0.0, 0.0)]), dict(arcs=[1])
    assert not any(X.in_N(q, C, (0.2, 0.45)) and X.in_N(q, Bd, (0.2, 0.45)) for q in pts)            # PA.3：ε₂ < 1/2 時分開
    assert any(X.in_N(q, C, (0.2, 0.6)) and X.in_N(q, Bd, (0.2, 0.6)) for q in pts)                 # ε₂ 太大就碰在一起
    x0 = dict(zeros=[0])
    e4 = (0.3, 0.3)
    Nx = [q for q in pts if X.in_N(q, x0, e4)]
    assert Nx
    for q in Nx:
        for t in np.linspace(0, 1, 9):
            assert X.in_N(pa4_retract(q, t, e4), x0, e4) or np.allclose(pa4_retract(q, t, e4), [1, 0])
        assert np.allclose(pa4_retract(q, 1.0, e4), [1, 0])
    assert S["A902"]["PA.4 時間表：n=1,2,3 的 [1/2ⁿ, 1/2ⁿ⁻¹]"] == (("1/2", "1"), ("1/4", "1/2"), ("1/8", "1/4"))
    assert S["A902"]["上弧的 N_ε：角度範圍（度）"] == (-18, 198)
    # ---- A903 ----
    W = dowker_witness(_a_sum3, _b_sq)
    assert W["t"] == (2, 5, 10, 17, 26) and W["k"] == 18 and W["t_k"] == 325 and W["in_U"] and W["in_V"]
    for a, b in ((lambda t: Fr(1, t(1)), lambda j: Fr(1, 2 ** j)), (lambda t: Fr(1, 1000), lambda j: Fr(1, 3)),
                 (lambda t: Fr(1, t(5) * t(2)), lambda j: Fr(1, j ** 3 + 7))):
        w = dowker_witness(a, b)
        assert w["in_U"] and w["in_V"] and all(w["t"][j - 1] > max(j, 1 / b(j)) for j in range(1, 6)) and w["k"] > 1 / w["a_t"]
    assert set(dowker_cell_count([lambda j: j, lambda j: 2 * j, lambda j: j * j + 1])) == {1}
    assert (AC.sphere(1) * AC.sphere(1)).c == (1, 2, 1)
    # ---- A904 ----
    for lv, R in ((3, 2), (4, 2), (2, 3)):
        td, bu = dyadic_cells(lv, R), dyadic_cells_bottom_up(lv, R)
        assert all(sorted(td[k]) == bu[k] for k in range(lv + 1)), (lv, R)
        area = sum(len(td[k]) * Fr(1, 4 ** k) for k in td)
        assert area < (2 * R) ** 2
    d5, d3 = cone_min_gap(2)
    assert d5 > 0.05, d5                                         # ℝ⁵ 裡分開（取樣）
    cr = cone_crossing(0.75)
    assert cr["d3"] < 1e-12 and cr["d5"] > 0.3 and 0.75 > cr["t_min"]                # 投影到 ℝ³ 會交叉（精確的交叉點）
    try:
        cone_crossing(0.5)
        raise AssertionError("t < 1/(1+2c) 不該有交叉")
    except ValueError:
        pass
    for th in np.linspace(0.1, 6.2, 13):
        for t in (0.2, 0.5, 0.8):
            a, s = cone_unembed(cone_embed(th, t))
            assert abs((a - th + math.pi) % TAU - math.pi) < 1e-9 and abs(s - t) < 1e-12
    assert np.allclose(cone_embed(math.pi / 6, 1.0)[2:4], cone_embed(7 * math.pi / 6, 1.0)[2:4])
    ths = np.linspace(0, TAU, 360, endpoint=False)
    E = [circle_embedding(t) for t in ths]
    gaps = min(np.linalg.norm(E[i] - E[j]) for i in range(0, 360, 7) for j in range(360) if i != j)
    assert gaps > 1e-4
    tc = telescope_chain()
    assert tc["ri"] == [[1]] and AH.mm(np.array(tc["ir"], dtype=object), np.array(tc["ir"], dtype=object)).tolist() == tc["ir"]
    assert (tc["T(ir,ir,…)"], tc["T(r,i,r,i,…)"], tc["T(i,r,i,r,…)"], tc["T(ri,ri,…)"]) == (1, 1, 1, 1)
    assert sum(tc["ir"][i][i] for i in range(2)) == 1                              # 冪等矩陣的秩＝跡
    # ---- A905 ----
    for Y, Xs in ((SIERPINSKI, SIERPINSKI), (PSEUDO_CIRCLE, SIERPINSKI), (SIERPINSKI, PSEUDO_CIRCLE), (PSEUDO_CIRCLE, PSEUDO_CIRCLE),
                  (DISCRETE2, SIERPINSKI)):
        assert sorted(continuous_maps(Y, Xs)) == sorted(continuous_maps_preimage(Y, Xs))
        assert same_space(compact_open(Y, Xs), pointwise_space(Y, Xs)), (Y.name, Xs.name)
    assert len(continuous_maps(PSEUDO_CIRCLE, SIERPINSKI)) == len(PSEUDO_CIRCLE.opens()) == 7
    assert len(continuous_maps(SIERPINSKI, SIERPINSKI)) == 3
    for trip in ((SIERPINSKI, SIERPINSKI, SIERPINSKI), (SIERPINSKI, SIERPINSKI, PSEUDO_CIRCLE), (SIERPINSKI, PSEUDO_CIRCLE, SIERPINSKI),
                 (PSEUDO_CIRCLE, SIERPINSKI, DISCRETE2), (SIERPINSKI, DISCRETE2, PSEUDO_CIRCLE)):
        e = exp_law(*trip)
        assert e["bijective"] and e["left"] == e["right"], [s.name for s in trip]
        assert e["homeomorphic"], [s.name for s in trip]
    assert S["A905"]["|C(S×S,S)|、|C(S,C(S,S))|"] == (6, 6)
    pc = PSEUDO_CIRCLE
    assert S["A905"]["小挑戰：|C(S,四點圓)|"] == sum(1 for x in pc.points for y in pc.points if pc.leq(x, y)) == 8   # S → Y ＝ Y 裡的 x ≤ y
    assert S["A904"]["小挑戰：方框 [−3,3]² 第 0 層方塊數"] == 36 - sum(
        1 for x in range(-3, 3) for y in range(-3, 3) if (max(abs(x), abs(x + 1)) ** 2 + max(abs(y), abs(y + 1)) ** 2 >= 1
                                                          and (0 if x <= 0 <= x + 1 else min(abs(x), abs(x + 1))) ** 2
                                                          + (0 if y <= 0 <= y + 1 else min(abs(y), abs(y + 1))) ** 2 <= 1)) == 24
    f = lambda t: math.sin(TAU * t)                                                # noqa: E731
    pb = path_boxes(f, TAU, 1.2)
    assert pb["n"] == 8 and pb["osc"] < 0.4 and pb["delta"] > 0
    for c in (0.9, 0.5, 0.2):
        g = lambda t, c=c: f(t) + c * pb["delta"] * math.sin(17 * t)                # noqa: E731
        assert in_boxes(g, pb["boxes"])
    for c in (0.3, 0.45, 0.7):
        g = lambda t, c=c: f(t) + c * math.cos(5 * t)                               # noqa: E731
        if in_boxes(g, pb["boxes"]):
            assert sup_dist(f, g) < 5 * 1.2 / 6
    # ---- A906 ----
    for n in range(1, 30):
        p, iy, io, close = strom_witness(n)
        assert iy and not io and close and in_O(0, 0)
        q, a, b = closure_witness(n)
        assert a and not b
    assert O_relatively_open(12)
    for u in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(9, 10), Fr(1)):
        for s in (Fr(0), Fr(1, 4), Fr(1, 2), Fr(1)):
            ue, se = cyl_retract(u, s)
            un, sn = cyl_retract_numeric(u, s)
            assert abs(float(ue) - un) < 1e-9 and abs(float(se) - sn) < 1e-9, (u, s)
            assert se == 0 or ue == 1                                                  # 落在 M_f×0 ∪ X×I
            if s == 0 or u == 1:
                assert (ue, se) == (u, s)                                              # 上面的點不動
    assert S["A906"]["r(1/2,1/2)、r(9/10,1/2)、r(1,1/2)"] == (("2/3", "0"), ("1", "1/3"), ("1", "1/2"))
    # ---- A907 ----
    for p, q in ((1, 1), (2, 1), (2, 2), (3, 1), (3, 2)):
        N = nondeg_counts(p, q)
        assert N == tuple(chains_in_grid(p, q, k) for k in range(p + q + 2)), (p, q)
        assert N[p + q] == comb(p + q, p) == len(ACx.shuffles(p, q)) and N[p + q + 1] == 0
        assert sum((-1) ** k * N[k] for k in range(len(N))) == 1                       # χ(Δᵖ×Δ^q) = 1
        for k in range(6):
            a, b = ez_count(p, q, k)
            assert a == b, (p, q, k)
    assert nondeg_counts(1, 1) == (4, 5, 2, 0)
    for k in range(4):
        seen = set()
        for a in monotone(k, 1):
            for b in monotone(k, 1):
                g, tau = ez_factor(tuple(zip(a, b)))
                assert len(set(g)) == len(tau) and list(g) == sorted(g)                   # g 滿射、非遞減
                assert tuple(tau[i] for i in g) == tuple(zip(a, b))                       # g*(τ) 還原
                assert all(tau[i] != tau[i + 1] for i in range(len(tau) - 1))
                seen.add((g, tau))
        assert len(seen) == (k + 2) ** 2
    for n in range(4):
        for k in range(5):
            assert len(monotone(k, n)) == comb(n + k + 1, k + 1)
            assert sum(1 for s in monotone(k, n) if len(set(s)) == k + 1) == comb(n + 1, k + 1)
    rt = rotation_triangle()
    assert rt["orderable"] == 0 and rt["sd_ok"]
    assert rt["cw_groups"] == rt["sd_groups"] == [(1, ()), (0, (3,)), (0, ())]
    assert rt["sd_counts"] == (3, 8, 6) and rt["sd_chi"] == 1 == AC.Cells(1, 1, 1).chi
    assert S["A907"]["旋轉三角形的 H_*"] == r"(\mathbb{Z},\mathbb{Z}_{3},0)"
    assert AH.barycentric([(0, 1, 2)]).counts()[-1] == 6
    assert x1_cover_cells(2, AC.rp(2)) == AC.sphere2(2) and x1_cover_cells(2, AC.rp(2)).chi == 2 * AC.rp(2).chi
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
    print(f"at_appendix：PA.1（公式＝取樣）、耳環 vs 楔和、N_ε（歸納定義＝顯式公式、PA.5 的 N(A)∩N(B)=N(A∩B)、PA.3、PA.4 的收縮）、"
          f"Dowker（四組 a、b）、二進方塊（由上而下＝由下而上）、CA.10 嵌入（ℝ⁵ 不交、反函數）、CA.9、PA.11 望遠鏡、"
          f"有限空間的緊緻開拓樸（子基＝逐點序）、指數律（雙射、同胚，五例）、PA.13 盒子、Strøm 反例、映射柱收縮（精確＝數值）、"
          f"單純集（非退化＝鏈計數、Eilenberg–Zilber 計數與分解、頂維＝洗牌）、旋轉三角形（胞腔＝重心細分） 全部驗證通過（{time.time() - t0:.1f} 秒）")
