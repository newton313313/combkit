# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_pi1.py 複製；請改 hatcher_at 那份再同步。
"""
at_pi1.py —— Hatcher《Algebraic Topology》第 1 章（基本群；含 1.A、1.B）的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_pi1.py            自我測試 check()（約 6 秒），最後印出「at_pi1：…全部驗證通過」
    python utils/at_pi1.py --summary  另外印出 A101–A117 畫面上的每一個數字（screen_numbers()）
場景、講義（notes\\ch1\\make_figs.py）、演示庫（codes\\demos\\ch1.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch1_formulas.md。圖與生成樹用第 0 章的 at_cells（記作 AC）。sympy 只在 abelianize() 裡用（延後 import）。

一、繞數、提升、環繞數（A101、A103–A105）
    omega(n, s) = e^{2πins}（複數）；helix_point(s) = (cos 2πs, sin 2πs, s)；lift_turns(z) 迴圈 z（複數陣列）沿螺旋線的提升（單位：圈，從 0 起）
    winding_unwrap(z)（展開角度）、winding_integral(z)（中點法 (1/2πi)∮dz/z）——兩種獨立算法
    loop_product(f, g)(s)、loop_inverse(f)(s)：道路的積（先 f 後 g）與反向；FREEHAND(s)：一條隨手畫的迴圈（繞 2 圈，在 S¹ 上）
    poly_loop(coeffs, r, n)（p(re^{2πis})）、poly_winding(coeffs, r, method="unwrap"|"argument"|"roots")、fta_loop(coeffs, r, s)（書的 f_r）、
      fta_bound(coeffs) = max(1, Σ|a_i|)；P_A104 = z³ − z + 1、R_A104 = (2.5, 1.0, 0.5)
    brouwer_ray(x, hx)（從 h(x) 經 x 的射線打到 S¹ 的點 r(x)）、brouwer_ray_bisect（二分法）、H_A104(x)、brouwer_fixed_point(h)
    BU_F(p)（一個具體的 S² → ℝ²）、BU_POINT（f(x) = f(−x) 的點，閉式）、bu_search(n)（格點搜尋）、odd_loop(q)(s)（h(s+1/2) = −h(s) 的迴圈）、
      tetra_cover_ok(x)（四面體四面的徑向投影：沒有對蹠點對）
    閉曲線（N×3 陣列）：circle_A(n)、b_loop(k, n)（B_k：繞 A k 次）、BORROMEAN(n)（三個橢圓）、hopf_pair(n)、
      apart_AB(n)、apart_C(n)（A、B 拉開時 C 先後穿過 A、B、A、B）、torus_knot(m, n, N, R, r)（K_{m,n}：經度 m 圈、經圓 n 圈）
      linking_gauss(c1, c2)（Gauss 積分）、linking_crossings(c1, c2)（投影交叉點符號和的一半）、crossings(c1, c2=None)（投影交叉點：位置、上下、符號）
      disk_word(curve, disks)（曲線穿過圓盤的順序 → 字）、min_self_distance(c)
二、道路的同倫（A102）
    assoc_phi(s)（過 (1/2, 1/4)、(3/4, 1/2) 的分段線性）、v_homotopy(f)(s, t) = f(min(2s, 2 − 2s, 1 − t))（f·f̄ ≃ c 的 V 形正方形）、
      line_homotopy(f0, f1)(s, t)、A102_F(s)（例子道路）、V_REGIONS（V 的三塊：哪裡 t 不變、哪裡 s 不變）
三、自由群、自由積、群表示（A107–A110、A116、A117）
    字＝字串，小寫是生成元、大寫是反元素（"aB" = ab⁻¹）。parse("b^4a^5(ab)^2a^{-3}")、reduce(w)、mul(*ws)、inv(w)、word_tex(w)、
      exp_sum(w, g)、is_reduced(w)、reduce_steps(w)（消去的順序，給方塊動畫）、sanov(w)（F₂ → SL(2,ℤ) 的忠實表示：a ↦ [[1,2],[0,1]]、b ↦ [[1,0],[2,1]]）
      left_action(g, w)（書上證結合律的 L_g）
    自由積 ℤ_m * ℤ_n：fp_reduce(w, orders)、fp_elements(orders, L)（長度 ≤ L 的約化字）、D_INF_REP（ℤ₂*ℤ₂ → 仿射映射的表示）
    abelianize(relators, gens) → (自由秩, [撓係數])（sympy Smith 標準形）、hom_count(relators, gens, k)（|Hom(G, ℤ_k)| 暴力數）、
      hom_count_predicted(rank, torsion, k)、ab_tex(rank, torsion)
    coset_enumerate(relators, gens, subgroup=()) → (陪集數, 置換)（Todd–Coxeter，HLT＋重合）、matrix_group_order(mats, mod)
    群表示：surface_relator(g)（M_g）、nonorientable_relator(g)（N_g）、torus_knot_relator(m, n)（a^m b^{-n}）、
      trefoil_wirtinger()、KLEIN_RELATORS（aba⁻¹b 與 aacc）、PRESENTATIONS（ℤ_n、ℤ₂×ℤ₂、Q₈、D₈、B(2,3)、ℤ₂*ℤ₂ …）
    van Kampen：cube_graph()（AC.Graph，12 邊）、suspension_three()（三點懸垂：兩個開集 → ℤ*ℤ、三個開集 → 錯的 ℤ*ℤ*ℤ）、
      lines_complement_rank(n)（ℝ³ 去掉 n 條過原點的直線：2n − 1）、torus_knot_invariants(m, n)、B3_SL2（(2,3) 的 SL(2,ℤ) 驗證）
      vk_grid(m, n, stagger)（證明裡 I×I 的長方形 R_1, R_2, …）、vk_gamma(rects, r)（路徑 γ_r）、vk_max_overlap(rects, method)（每點最多在幾塊裡）
四、覆疊空間（A111–A115）
    Cover(perms, base=0, name="")：perms = {"a": [...], "b": [...]}（v 沿 a 邊走到 perms["a"][v]）。.n、.act(v, w)、.closes(w)、.edges()、
      .spanning_tree()、.schreier_basis()（極大樹 + 剩下的邊）、.rank、.canonical(v)（有基點的同構類）、.is_connected()、
      .is_normal()、.deck_group()（保持標號的自同構，[置換]）、.monodromy()（⟨a, b⟩ 產生的置換群）、.centralizer()、.components()
    stallings(words) → Cover（摺疊；有限指數時是完整的覆疊，否則 .complete 為 False 的核心圖）
    BOOK_COVERS[k]（k = 1…9，p. 58 表的有限覆疊，置換照書上的圖讀出）、BOOK_BASES[k]（k = 1…14，書上的基）、
      infinite_cover(k)（k = 10…14：step(v, 字母) 的規則）、ball(step, base, radius)（截斷）、line_schreier(k, verts)（(10)(11) 以 b 線為樹的基）、cover_layout(k)（畫圖用座標、邊、基點）
    perm_cycles(p)、group_type(perms)（"Z4"、"Z2xZ2"…）、transitive_pairs(n)、cover_representatives(n)（每個同構類一個代表）、cover_ring_layout(n)、count_covers(n) → dict(pointed, unpointed, …)（暴力列舉）、hall_count(n, r)（Hall 遞迴）、
      circle_covers(n)（S¹ 的 n 葉覆疊 ↔ Σ_n 的共軛類：分支數）
    fractal_tree(levels, lam)（p. 59 的萬有覆疊：頂點座標、邊、標號、層）、tree_counts(levels)、segments_cross(segs)
    bipartite_tree(m, n, depth)（T_{m,n} 的各層）、lattice_cover(N)（ℤ² 格子＝F₂' 的覆疊）、commutator_basis(M, N)
    schreier_rank(n, r) = 1 + n(r − 1)
五、1.B
    sinf_contract(x, t)（t ∈ [0, 1] 平移、[1, 2] 直線收縮到 e₁；正規化之前的向量）、sinf_min_norm(x)、
    bar_simplices(m, n)（Bℤ_m 的 n 維單形 [g1|…|gn]）、bar_boundary(chain, m)（Δ 複形的邊界）、bs_affine(w)（BS(1,2) → 仿射）、
    graph_of_groups_degree(indices)（Bass–Serre 樹的度數）、cover_chi(n, chi)（n 葉覆疊 χ 乘 n）
六、screen_numbers() → {幕: {名稱: 值}}；check()
"""
from __future__ import annotations

import itertools
import math
import re
import sys
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_pi1.py（utils 套件）
    from . import at_cells as AC
except ImportError:
    try:                                # combkit：combkit/at_pi1.py
        from .. import at_cells as AC  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_pi1.py
        import at_cells as AC  # type: ignore

PI = math.pi
TAU = 2 * math.pi


# =============================================================================
# 一、繞數、提升、環繞數
# =============================================================================
def omega(n, s):
    """ω_n(s) = e^{2πins}（T1.7）。"""
    return np.exp(1j * TAU * n * np.asarray(s, float))


def helix_point(s) -> np.ndarray:
    """螺旋線 s ↦ (cos 2πs, sin 2πs, s)；往下投影就是 p: ℝ → S¹。"""
    return np.array([math.cos(TAU * s), math.sin(TAU * s), float(s)])


def lift_turns(z) -> np.ndarray:
    """迴圈（複數陣列，z[0] 在正實軸上）沿 p: ℝ → S¹ 的提升，從 0 起；單位：圈。"""
    z = np.asarray(z, complex)
    ang = np.unwrap(np.angle(z))
    return (ang - ang[0]) / TAU


def winding_unwrap(z) -> float:
    """繞數，算法一：沿迴圈把輻角展開（提升的終點）。"""
    return float(lift_turns(z)[-1])


def winding_integral(z) -> float:
    """繞數，算法二：(1/2πi)∮dz/z 的中點法（Σ Δz / z_mid）。"""
    z = np.asarray(z, complex)
    dz = np.diff(z)
    mid = 0.5 * (z[1:] + z[:-1])
    return float(np.sum(dz / mid).imag / TAU)


def loop_product(f, g):
    """f·g：前半段走 f（兩倍速），後半段走 g（書 p. 26）。f(1) = g(0)。"""
    return lambda s: f(2 * s) if s <= 0.5 else g(2 * s - 1)


def loop_inverse(f):
    return lambda s: f(1 - s)


def _freehand(s):
    z = (1 + 0.3 * np.sin(3 * TAU * s)) * np.exp(2j * TAU * s) + 0.4 * np.exp(-1j * TAU * s)
    return z / np.abs(z)


FREEHAND = _freehand                    # 隨手畫的迴圈：主項模 ≥ 0.7 > 0.4 ⇒ 繞 2 圈（Rouché）；正規化到 S¹，基點 (1, 0)


def poly_loop(coeffs, r, n=721):
    s = np.linspace(0, 1, n)
    return np.polyval(coeffs, r * np.exp(1j * TAU * s))


def poly_winding(coeffs, r, method="unwrap", n=2001) -> int:
    """|z| = r 在多項式下的像繞 0 幾圈。unwrap：展開輻角；argument：(1/2πi)∮p'/p dz；roots：numpy 的根中 |z| < r 的個數。"""
    if method == "roots":
        return int(np.sum(np.abs(np.roots(coeffs)) < r))
    if method == "unwrap":
        return int(round(winding_unwrap(poly_loop(coeffs, r, n))))
    if method == "argument":
        s = np.linspace(0, 1, n, endpoint=False)
        z = r * np.exp(1j * TAU * s)
        integrand = np.polyval(np.polyder(coeffs), z) / np.polyval(coeffs, z) * (1j * TAU * z)
        return int(round((integrand.mean() / (1j * TAU)).real))
    raise ValueError(method)


def fta_loop(coeffs, r, s):
    """書 T1.8 的 f_r(s) = (p(re^{2πis})/p(r)) / |p(re^{2πis})/p(r)|（S¹ 上、基點 1 的迴圈）。"""
    w = np.polyval(coeffs, r * np.exp(1j * TAU * np.asarray(s, float))) / np.polyval(coeffs, r)
    return w / np.abs(w)


def fta_bound(coeffs) -> float:
    c = np.asarray(coeffs, complex) / coeffs[0]
    return float(max(1.0, np.sum(np.abs(c[1:]))))


P_A104 = [1, 0, -1, 1]                  # z³ − z + 1
R_A104 = (2.5, 1.0, 0.5)                # 繞數 3、2、0


def brouwer_ray(x, hx) -> np.ndarray:
    """從 h(x) 經 x 的射線離開 D² 的點 r(x)（解 |h + t(x − h)| = 1, t ≥ 1）。"""
    x, hx = np.asarray(x, float), np.asarray(hx, float)
    d = x - hx
    a, b, c = d @ d, hx @ d, hx @ hx - 1
    t = (-b + math.sqrt(b * b - a * c)) / a
    return hx + t * d


def brouwer_ray_bisect(x, hx, iters=60) -> np.ndarray:
    x, hx = np.asarray(x, float), np.asarray(hx, float)
    d = x - hx
    lo, hi = 1.0, 1.0
    while np.linalg.norm(hx + hi * d) < 1:
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if np.linalg.norm(hx + mid * d) < 1 else (lo, mid)
    return hx + 0.5 * (lo + hi) * d


_R90 = np.array([[0.0, -1.0], [1.0, 0.0]])
H_A104_C = np.array([0.3, 0.1])


def H_A104(x) -> np.ndarray:
    """A104 的例子 h: D² → D²：h(x) = ½·(旋轉 90°)x + (0.3, 0.1)（|h(x)| ≤ 0.5 + 0.32 < 1）。"""
    return 0.5 * _R90 @ np.asarray(x, float) + H_A104_C


def brouwer_fixed_point(method="linear") -> np.ndarray:
    """H_A104 的不動點：linear 解 (I − ½R)x = c；iterate 迭代（壓縮映射，比例 ½）。"""
    if method == "linear":
        return np.linalg.solve(np.eye(2) - 0.5 * _R90, H_A104_C)
    x = np.zeros(2)
    for _ in range(80):
        x = H_A104(x)
    return x


def BU_F(p) -> np.ndarray:
    """一個具體的 f: S² → ℝ²：f(x, y, z) = (x + 0.6z + 0.3y², y − 0.5z + 0.4xz)。奇部分 (x + 0.6z, y − 0.5z)。"""
    x, y, z = p
    return np.array([x + 0.6 * z + 0.3 * y * y, y - 0.5 * z + 0.4 * x * z])


BU_POINT = np.array([-0.6, 0.5, 1.0]) / math.sqrt(1.61)   # 奇部分為 0：x = −0.6z、y = 0.5z


def bu_search(n=181) -> np.ndarray:
    """格點搜尋 |f(x) − f(−x)| 的最小值（上半球，z ≥ 0）。"""
    best, arg = 1e9, None
    for th in np.linspace(0, PI / 2, n):
        for ph in np.linspace(0, TAU, 2 * n, endpoint=False):
            p = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
            v = np.linalg.norm(BU_F(p) - BU_F(-p))
            if v < best:
                best, arg = v, p
    return arg


def odd_loop(q, wiggle=0.12):
    """h(s) = exp(2πi(q s + wiggle·sin 4πs))：q 奇數時 h(s + ½) = −h(s)（奇映射在赤道上的像）。"""
    return lambda s: np.exp(1j * TAU * (q * np.asarray(s, float) + wiggle * np.sin(2 * TAU * np.asarray(s, float))))


TETRA_NORMALS = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)


def tetra_face(x) -> int:
    """S² 上的點屬於四面體哪一面的徑向投影（閉集 A_i = {x : ⟨x, n_i⟩ 最大}）。"""
    return int(np.argmax(TETRA_NORMALS @ np.asarray(x, float)))


def tetra_cover_ok(x, tol=1e-12) -> bool:
    """x 與 −x 不在同一個閉集裡（⟨x, n_i⟩ 的最大值 > 0 > 最小值，因為 Σn_i = 0）。"""
    v = TETRA_NORMALS @ np.asarray(x, float)
    sets_x = {i for i in range(4) if v[i] >= v.max() - tol}
    sets_mx = {i for i in range(4) if -v[i] >= (-v).max() - tol}
    return not (sets_x & sets_mx)


# ---------- 閉曲線 ----------
def _close_loop(f, n):
    s = np.linspace(0, 1, n + 1)
    return np.array([f(t) for t in s])


def circle_A(n=120, R=1.0) -> np.ndarray:
    return _close_loop(lambda t: np.array([R * math.cos(TAU * t), R * math.sin(TAU * t), 0.0]), n)


def b_loop(k, n=120, R=1.0, r=0.4) -> np.ndarray:
    """B_k：環面 (R, r) 上經度 1 圈、經圓 k 圈的曲線，對 A（核心圓）的環繞數 k；k = 0 是 A 外面的同心圓。"""
    return _close_loop(lambda t: np.array([(R + r * math.cos(TAU * k * t)) * math.cos(TAU * t) if k else (R + r) * math.cos(TAU * t),
                                           (R + r * math.cos(TAU * k * t)) * math.sin(TAU * t) if k else (R + r) * math.sin(TAU * t),
                                           -r * math.sin(TAU * k * t) if k else 0.0]), n)


def BORROMEAN(n=120) -> list:
    """三個互相垂直的橢圓（半軸 2、1）：任兩個不互鎖，三個拆不開。"""
    return [_close_loop(lambda t: np.array([2 * math.cos(TAU * t), math.sin(TAU * t), 0.0]), n),
            _close_loop(lambda t: np.array([0.0, 2 * math.cos(TAU * t), math.sin(TAU * t)]), n),
            _close_loop(lambda t: np.array([math.sin(TAU * t), 0.0, 2 * math.cos(TAU * t)]), n)]


def hopf_pair(n=120) -> list:
    """互鎖的 A、B（Hopf 環）：A 在 xy 平面（圓心原點），B 在 xz 平面（圓心 (1, 0, 0)）。"""
    return [circle_A(n), _close_loop(lambda t: np.array([1 + math.cos(TAU * t), 0.0, math.sin(TAU * t)]), n)]


APART_CENTERS = ((-1.3, 0.0), (1.3, 0.0))   # 拉開的 A、B：z = 0 平面上半徑 APART_RADIUS 的圓
APART_RADIUS = 0.7


def apart_AB(n=120) -> list:
    return [_close_loop(lambda t, c=c: np.array([c[0] + APART_RADIUS * math.cos(TAU * t), c[1] + APART_RADIUS * math.sin(TAU * t), 0.0]), n)
            for c in APART_CENTERS]


def _apart_c(t):
    x = -1.3 * math.cos(2 * TAU * t) + 0.25 * math.sin(TAU * t)
    y = 0.6 * math.sin(2 * TAU * t) + 0.3 * math.cos(TAU * t)
    z = -0.8 * math.sin(4 * TAU * t) * math.cos(TAU * (t - 0.125))
    return np.array([x, y, z])


def apart_C(n=240) -> np.ndarray:
    """A、B 拉開時的 C：t = 0, 1/4, 1/2, 3/4 依序往下穿 A、往下穿 B、往上穿 A、往上穿 B ⇒ 字 aba⁻¹b⁻¹（書 p. 23）。"""
    return _close_loop(lambda t: _apart_c(t - 0.5 / n), n)          # 錯開半步：取樣點不落在穿越點上


def torus_knot(m, n, N=240, R=1.6, r=0.6) -> np.ndarray:
    """K_{m,n}：z ↦ (z^m, z^n)，經度（繞 z 軸）m 圈、經圓 n 圈（AC.torus_point(u, v) 的 u = 2πms、v = 2πns）。"""
    return _close_loop(lambda s: AC.torus_point(TAU * m * (s + 0.37 / N), TAU * n * (s + 0.37 / N), R, r), N)   # 錯開取樣（交叉點不落在取樣點上）


def linking_gauss(c1, c2) -> float:
    """Gauss 環繞積分 (1/4π)∮∮ (r1 − r2)·(dr1 × dr2)/|r1 − r2|³（中點法）。"""
    c1, c2 = np.asarray(c1, float), np.asarray(c2, float)
    d1, d2 = np.diff(c1, axis=0), np.diff(c2, axis=0)
    m1, m2 = 0.5 * (c1[1:] + c1[:-1]), 0.5 * (c2[1:] + c2[:-1])
    R = m1[:, None, :] - m2[None, :, :]
    cr = np.cross(d1[:, None, :], d2[None, :, :])
    return float(np.sum(np.einsum("ijk,ijk->ij", R, cr) / np.linalg.norm(R, axis=2) ** 3) / (4 * PI))


def crossings(c1, c2=None, axis=2):
    """投影（沿 axis 看，預設從 +z 往下看）的交叉點：[(點, 上面的曲線 0/1, 符號, i, j)]；c2 省略就是自交叉。
    符號：上線方向 u、下線方向 v，(u × v)·(+z) > 0 記 +1（與 Gauss 積分同號，check() 核對）。"""
    same = c2 is None
    c1 = np.asarray(c1, float)
    c2 = c1 if same else np.asarray(c2, float)
    keep = [k for k in range(3) if k != axis]
    P, Q = c1[:, keep], c2[:, keep]
    out = []
    for i in range(len(P) - 1):
        p, r = P[i], P[i + 1] - P[i]
        q, s = Q[:-1], Q[1:] - Q[:-1]
        den = r[0] * s[:, 1] - r[1] * s[:, 0]
        ok = np.abs(den) > 1e-14
        qp = q - p
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / den
            u = (qp[:, 0] * r[1] - qp[:, 1] * r[0]) / den
        hit = ok & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
        for j in np.nonzero(hit)[0]:
            if same and (j <= i + 1 or (i == 0 and j == len(P) - 2)):
                continue
            z1 = c1[i, axis] + t[j] * (c1[i + 1, axis] - c1[i, axis])
            z2 = c2[j, axis] + u[j] * (c2[j + 1, axis] - c2[j, axis])
            d1, d2 = c1[i + 1] - c1[i], c2[j + 1] - c2[j]
            over, under = (d1, d2) if z1 > z2 else (d2, d1)
            sign = 1 if np.cross(over, under)[axis] > 0 else -1
            out.append((p + t[j] * r, 0 if z1 > z2 else 1, sign, i, int(j)))
    return out


def linking_crossings(c1, c2) -> float:
    """環繞數＝兩條曲線之間交叉點符號和的一半。"""
    return sum(x[2] for x in crossings(c1, c2)) / 2


def min_self_distance(c, skip=3) -> float:
    c = np.asarray(c, float)[:-1]
    n = len(c)
    D = np.linalg.norm(c[:, None, :] - c[None, :, :], axis=2)
    idx = np.arange(n)
    gap = np.abs(idx[:, None] - idx[None, :])
    gap = np.minimum(gap, n - gap)
    return float(D[gap > skip].min())


def min_distance(c1, c2) -> float:
    c1, c2 = np.asarray(c1, float), np.asarray(c2, float)
    return float(np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=2).min())


def disk_word(curve, disks, letters="ab") -> str:
    """曲線穿過 z = 0 平面上的圓盤（(圓心, 半徑)）的順序：往下穿＝小寫、往上穿＝大寫。"""
    c = np.asarray(curve, float)
    w = []
    for i in range(len(c) - 1):
        z0, z1 = c[i, 2], c[i + 1, 2]
        if (z0 > 0) == (z1 > 0) or z0 == z1:
            continue
        t = z0 / (z0 - z1)
        pt = c[i, :2] + t * (c[i + 1, :2] - c[i, :2])
        for (cx, cy, rad), L in zip(disks, letters):
            if math.hypot(pt[0] - cx, pt[1] - cy) < rad:
                w.append(L if z1 < z0 else L.upper())
    return "".join(w)


# =============================================================================
# 二、道路的同倫
# =============================================================================
def assoc_phi(s) -> float:
    """f·(g·h) = ((f·g)·h)∘φ 的 φ：過 (0,0)、(1/2,1/4)、(3/4,1/2)、(1,1)，斜率 1/2、1、2。"""
    s = float(s)
    if s <= 0.5:
        return s / 2
    if s <= 0.75:
        return s - 0.25
    return 2 * s - 1


def v_homotopy(f):
    """f·f̄ ≃ c 的同倫 H(s, t) = f(min(2s, 2 − 2s, 1 − t))（書：f_t 在 [0, 1−t] 是 f、之後停住；h_t = f_t·f̄_t）。"""
    return lambda s, t: f(min(2 * s, 2 - 2 * s, 1 - t))


def v_homotopy_book(f):
    """同一個同倫照書的定義逐步組出來：f_t(u) = f(min(u, 1 − t))、h_t = f_t · \\bar f_t。"""
    def h(s, t):
        ft = lambda u: f(min(u, 1 - t))           # noqa: E731
        return loop_product(ft, loop_inverse(ft))(s)
    return h


def V_REGION(s, t) -> str:
    """V 形把 I×I 分成三塊："left"（H = f(2s)，與 t 無關）、"right"（f(2 − 2s)）、"top"（f(1 − t)，與 s 無關）。"""
    m = min(2 * s, 2 - 2 * s, 1 - t)
    return "top" if m == 1 - t and 1 - t < min(2 * s, 2 - 2 * s) else ("left" if s <= 0.5 else "right")


def line_homotopy(f0, f1):
    return lambda s, t: (1 - t) * np.asarray(f0(s)) + t * np.asarray(f1(s))


def A102_F(s) -> np.ndarray:
    """A102 的例子道路：(3s, sin πs)（從 (0, 0) 到 (3, 0)）。"""
    return np.array([3 * s, math.sin(PI * s)])


# =============================================================================
# 三、自由群、自由積、群表示
# =============================================================================
def _expand(tokens_str: str) -> str:
    s = tokens_str.replace(" ", "").replace("{", "").replace("}", "")
    out, i = [], 0

    def read_exp(j):
        if j < len(s) and s[j] == "^":
            m = re.match(r"\^(-?\d+)", s[j:])
            return int(m.group(1)), j + len(m.group(0))
        if j < len(s) and s[j] == "'":
            return -1, j + 1
        return 1, j

    while i < len(s):
        ch = s[i]
        if ch == "(":
            depth, j = 1, i + 1
            while depth:
                depth += {"(": 1, ")": -1}.get(s[j], 0)
                j += 1
            inner = _expand(s[i + 1:j - 1])
            e, i = read_exp(j)
            out.append(inner * e if e >= 0 else inv(inner) * (-e))
        elif ch.isalpha():
            e, i = read_exp(i + 1)
            out.append(ch * e if e >= 0 else ch.upper() * (-e))
        elif ch in "1e":
            i += 1
        else:
            raise ValueError(f"看不懂的字：{tokens_str}")
    return "".join(out)


def parse(word: str) -> str:
    """"b^4a^5b^2a^{-3}" → "bbbbaaaaabbAAA"（約化）；也收 (ab)^2、a'。"""
    return reduce(_expand(word))


def reduce(w: str) -> str:
    st = []
    for x in w:
        if st and st[-1] == x.swapcase():
            st.pop()
        else:
            st.append(x)
    return "".join(st)


def reduce_steps(w: str) -> list:
    """自由約化時被消掉的位置對 (i, j)（原字的編號），依消去的先後；給「字的方塊列」動畫。"""
    st, steps = [], []
    for j, x in enumerate(w):
        if st and w[st[-1]] == x.swapcase():
            steps.append((st.pop(), j))
        else:
            st.append(j)
    return steps


def is_reduced(w: str) -> bool:
    return all(w[i] != w[i + 1].swapcase() for i in range(len(w) - 1))


def inv(w: str) -> str:
    return w[::-1].swapcase()


def mul(*ws) -> str:
    return reduce("".join(ws))


def exp_sum(w: str, g: str) -> int:
    return w.count(g.lower()) - w.count(g.upper())


def syllables(w: str) -> list:
    """"bbbbaaaaabbAAA" → [("b", 4), ("a", 5), ("b", 2), ("a", -3)]。"""
    out = []
    for x in w:
        g, e = x.lower(), (1 if x.islower() else -1)
        if out and out[-1][0] == g:
            out[-1] = (g, out[-1][1] + e)
            if out[-1][1] == 0:
                out.pop()
        else:
            out.append((g, e))
    return out


def word_tex(w: str) -> str:
    """TeX：b^{4}a^{5}b^{2}a^{-3}（指數 1 省略）；空字是 e。"""
    if not w:
        return "e"
    return "".join(g if e == 1 else f"{g}^{{{e}}}" for g, e in syllables(w))


_SANOV = {"a": np.array([[1, 2], [0, 1]], dtype=object), "b": np.array([[1, 0], [2, 1]], dtype=object)}


def sanov(w: str) -> tuple:
    """F(a, b) → SL(2, ℤ) 的忠實表示（Sanov）：a ↦ [[1,2],[0,1]]、b ↦ [[1,0],[2,1]]；回傳 4 元組。"""
    M = np.array([[1, 0], [0, 1]], dtype=object)
    for x in w:
        A = _SANOV[x.lower()]
        if x.isupper():
            A = np.array([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]], dtype=object)
        M = M.dot(A)
    return tuple(int(v) for v in M.flatten())


def left_action(g: str, w: str) -> str:
    """書上證結合律用的 L_g：約化字的集合 W 上的左乘（一個字母一個字母地乘上去再約化）。"""
    out = w
    for x in reversed(g):
        out = out[1:] if out and out[0] == x.swapcase() else x + out
    return out


# ---------- 自由積 ℤ_{m1} * ℤ_{m2} * …（order 0 = ℤ） ----------
def fp_reduce(w, orders: dict) -> tuple:
    """自由積的約化：w = [(生成元, 指數)]；同一個因子相鄰就合併、指數模 order、0 就刪掉。回傳約化後的 tuple。"""
    out = []
    for g, e in w:
        if out and out[-1][0] == g:
            e = out.pop()[1] + e
        o = orders[g]
        if o:
            e %= o
        if e:
            out.append((g, e))
    return tuple(out)


def fp_elements(orders: dict, L: int) -> list:
    """長度（音節數）≤ L 的約化字（ℤ₂*ℤ₂：e, a, b, ab, ba, aba, bab, abab, baba）。"""
    gens = sorted(orders)
    elems = [()]
    frontier = [()]
    for _ in range(L):
        new = []
        for w in frontier:
            for g in gens:
                if w and w[-1][0] == g:
                    continue
                exps = range(1, orders[g]) if orders[g] else (1, -1)
                for e in exps:
                    new.append(w + ((g, e),))
        elems += new
        frontier = new
    return elems


D_INF_REP = {"a": np.array([[-1, 0], [0, 1]]), "b": np.array([[-1, 1], [0, 1]])}   # a: x ↦ −x、b: x ↦ 1 − x（仿射，作用在 (x, 1)）


def d_inf_matrix(w) -> tuple:
    M = np.eye(2, dtype=int)
    for g, e in w:
        for _ in range(e % 2):
            M = M @ D_INF_REP[g]
    return tuple(int(v) for v in M.flatten())


# ---------- 交換化 ----------
def relation_matrix(relators, gens) -> list:
    return [[exp_sum(parse(r) if not set(r) <= set(gens + gens.upper()) else r, g) for g in gens] for r in relators]


def abelianize(relators, gens: str) -> tuple:
    """⟨gens | relators⟩ 的交換化 ≅ ℤ^rank ⊕ ⊕ℤ_{d_i}（sympy Smith 標準形；對角元取絕對值）。回傳 (rank, [d_i > 1])。"""
    from sympy import Matrix, ZZ
    from sympy.matrices.normalforms import smith_normal_form
    M = relation_matrix(relators, gens)
    if not M:
        return len(gens), []
    S = smith_normal_form(Matrix(M), domain=ZZ)
    diag = [abs(int(S[i, i])) for i in range(min(S.shape))]
    nonzero = [d for d in diag if d != 0]
    return len(gens) - len(nonzero), sorted(d for d in nonzero if d > 1)


def hom_count(relators, gens: str, k: int) -> int:
    """|Hom(G, ℤ_k)|：暴力數 x ∈ (ℤ_k)^{gens} 使每個關係子的指數和 ≡ 0。"""
    M = relation_matrix(relators, gens)
    cnt = 0
    for x in itertools.product(range(k), repeat=len(gens)):
        if all(sum(r[i] * x[i] for i in range(len(gens))) % k == 0 for r in M):
            cnt += 1
    return cnt


def hom_count_predicted(rank, torsion, k) -> int:
    out = k ** rank
    for d in torsion:
        out *= math.gcd(d, k)
    return out


def ab_tex(rank, torsion) -> str:
    parts = [rf"\mathbb{{Z}}_{{{d}}}" for d in torsion]
    if rank == 1:
        parts.append(r"\mathbb{Z}")
    elif rank > 1:
        parts.append(rf"\mathbb{{Z}}^{{{rank}}}")
    return r"\oplus".join(parts) if parts else "0"


# ---------- Todd–Coxeter ----------
def coset_enumerate(relators, gens: str, subgroup=(), limit=200000):
    """Todd–Coxeter（HLT 法＋重合處理）：⟨gens | relators⟩ 中子群 ⟨subgroup⟩ 的陪集。回傳 (指數, {字母: 置換})。"""
    cols = list(gens) + [g.upper() for g in gens]
    inv_ = {c: c.swapcase() for c in cols}
    rels = [parse(r) for r in relators]
    rels = [r for r in rels if r]
    table = [dict.fromkeys(cols)]
    p = [0]

    def rep(c):
        r = c
        while p[r] != r:
            r = p[r]
        while p[c] != r:
            p[c], c = r, p[c]
        return r

    def define(c, x):
        d = len(table)
        if d > limit:
            raise RuntimeError("陪集太多")
        table.append(dict.fromkeys(cols))
        p.append(d)
        table[c][x] = d
        table[d][inv_[x]] = c
        return d

    def coincidence(a, b):
        q = []

        def merge(k, l):
            k, l = rep(k), rep(l)
            if k == l:
                return
            if l < k:
                k, l = l, k
            p[l] = k
            q.append(l)

        merge(a, b)
        i = 0
        while i < len(q):
            e = q[i]
            i += 1
            for x in cols:
                f = table[e][x]
                if f is not None:
                    table[f][inv_[x]] = None
                    e1, f1 = rep(e), rep(f)
                    if table[e1][x] is not None:
                        merge(f1, table[e1][x])
                    elif table[f1][inv_[x]] is not None:
                        merge(e1, table[f1][inv_[x]])
                    else:
                        table[e1][x] = f1
                        table[f1][inv_[x]] = e1

    def scan_and_fill(c, w):
        f, b, i, j = c, c, 0, len(w) - 1
        while True:
            while i <= j and table[f][w[i]] is not None:
                f = table[f][w[i]]
                i += 1
            if i > j:
                if f != b:
                    coincidence(f, b)
                return
            while j >= i and table[b][inv_[w[j]]] is not None:
                b = table[b][inv_[w[j]]]
                j -= 1
            if j < i:
                coincidence(f, b)
                return
            if i == j:
                table[f][w[i]] = b
                table[b][inv_[w[i]]] = f
                return
            define(f, w[i])

    for w in subgroup:
        w = parse(w)
        if w:
            scan_and_fill(0, w)
    a = 0
    while a < len(table):
        if p[a] == a:
            for w in rels:
                if p[a] != a:
                    break
                scan_and_fill(a, w)
            if p[a] == a:
                for x in cols:
                    if table[a][x] is None:
                        define(a, x)
        a += 1
    live = [c for c in range(len(table)) if p[c] == c]
    idx = {c: k for k, c in enumerate(live)}
    perms = {g: [idx[rep(table[c][g])] for c in live] for g in gens}
    return len(live), perms


def matrix_group_order(mats, mod=None, limit=10000) -> int:
    """矩陣生成的群的階（閉包；mod 給了就模 mod）。第二種算法，與 Todd–Coxeter 對照。"""
    def key(M):
        M = np.asarray(M)
        if mod:
            M = np.mod(M, mod)
        return tuple(np.round(np.asarray(M, complex).flatten(), 9).tolist())

    I = np.eye(len(mats[0]), dtype=np.asarray(mats[0]).dtype)
    seen = {key(I): I}
    frontier = [I]
    while frontier:
        new = []
        for M in frontier:
            for G in mats:
                P = M @ G
                if mod:
                    P = np.mod(P, mod)
                k = key(P)
                if k not in seen:
                    seen[k] = P
                    new.append(P)
                    if len(seen) > limit:
                        raise RuntimeError("太大")
        frontier = new
    return len(seen)


def surface_relator(g: int) -> str:
    return "".join(f"{x}{y}{x.upper()}{y.upper()}" for x, y in zip("acegikmo"[:g], "bdfhjlnp"[:g]))


def surface_gens(g: int) -> str:
    return "".join(x + y for x, y in zip("acegikmo"[:g], "bdfhjlnp"[:g]))


def nonorientable_relator(g: int) -> str:
    return "".join(x + x for x in "abcdefgh"[:g])


def torus_knot_relator(m: int, n: int) -> str:
    return "a" * m + "B" * n


KLEIN_RELATORS = ("abAb", "aacc")       # 正方形 aba⁻¹b、沿對角線 c 剪開重黏成 a²c²（p. 51）

QUAT = {"a": np.array([[1j, 0], [0, -1j]]), "b": np.array([[0, 1], [-1, 0]], complex)}
PRESENTATIONS = {                       # 名稱: (生成元, 關係子, 階, 第二種算法的矩陣, 模數)
    "Z3": ("a", ["aaa"], 3, [np.array([[0, -1], [1, -1]])], None),
    "Z5": ("a", ["aaaaa"], 5, [np.array([[math.cos(TAU / 5), -math.sin(TAU / 5)], [math.sin(TAU / 5), math.cos(TAU / 5)]])], None),
    "Z2xZ2": ("ab", ["aa", "bb", "abab"], 4, [np.diag([-1, 1]), np.diag([1, -1])], None),
    "Q8": ("ab", ["aaaa", "aaBB", "abaB"], 8, [QUAT["a"], QUAT["b"]], None),
    "D8": ("ab", ["aa", "bb", "abababab"], 8, [np.array([[1, 0], [0, -1]]), np.array([[0, 1], [1, 0]])], None),
    "B(2,3)": ("ab", ["aaa", "bbb", "ababab", "abbabbabb"], 27,
               [np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]]), np.array([[1, 0, 0], [0, 1, 1], [0, 0, 1]])], 3),
}


def trefoil_wirtinger() -> tuple:
    """三葉結的 Wirtinger 表示（習題 1.2.22）：生成元 x, y, z，關係 xyx⁻¹ = z、yzy⁻¹ = x、zxz⁻¹ = y。"""
    return "xyz", ["xyXZ", "yzYX", "zxZY"]


def cube_graph():
    return AC.Graph(8, AC.CUBE_EDGES, pos=[(x + 0.35 * t, y + 0.25 * t) for x, y, t in AC.CUBE_VERTS], name="立方體")


def suspension_three() -> dict:
    """三點 a, b, c 的懸垂（θ 圖：兩個錐點、三條弧）。A_x = X − {x} ≃ S¹；兩兩交集可縮；三個交集＝兩個錐點，不連通。"""
    G = AC.Graph(2, [(0, 1), (0, 1), (0, 1)])
    two = dict(pieces=2, factors=[1, 1], ab=(2, []))           # π₁(A_a) * π₁(A_b)，N 平凡（交集單連通）
    three = dict(pieces=3, factors=[1, 1, 1], ab=(3, []))      # 錯誤地用三個開集：ℤ*ℤ*ℤ
    return dict(graph=G, rank=G.circles, two=two, three=three)


def lines_complement_rank(n: int, method="chi") -> int:
    """習題 1.2.4：ℝ³ 去掉 n 條過原點的直線 ≃ S² 去掉 2n 點。chi：1 − χ（χ = 2 − 2n）；graph：平面去 2n − 1 點 ≃ 2n − 1 個圓的楔和。"""
    if method == "chi":
        return 1 - (2 - 2 * n)
    k = 2 * n - 1
    return AC.Graph(1, [(0, 0)] * k).circles


def torus_knot_invariants(m: int, n: int) -> dict:
    """G_{m,n} = ⟨a, b | a^m = b^n⟩：交換化；G/C ≅ ℤ_m*ℤ_n 的交換化（階 mn）與最大撓階 max(m, n) ⇒ 讀回 {m, n}。"""
    ab = abelianize([torus_knot_relator(m, n)], "ab")
    q = abelianize(["a" * m, "b" * n], "ab")
    order = int(np.prod(q[1])) if q[0] == 0 else None
    mx = max(m, n)
    return dict(ab=ab, quotient_ab=q, quotient_order=order, max_torsion=mx, recovered=tuple(sorted((order // mx, mx))))


B3_SL2 = {"a": np.array([[0, 1], [-1, 0]]), "b": np.array([[0, 1], [-1, 1]])}   # σ1σ2σ1、σ1σ2 在 SL(2, ℤ)：a² = b³ = −I


def mat_word(w: str, rep: dict) -> np.ndarray:
    M = np.eye(2, dtype=int)
    for x in w:
        A = rep[x.lower()]
        if x.isupper():
            A = np.round(np.linalg.inv(A)).astype(int)
        M = M @ A
    return M


def vk_grid(m: int = 4, n: int = 3, stagger: bool = True) -> list:
    """van Kampen 證明的 I×I 切法（p. 45）：n 列（由下而上），每列切成長方形 R_1, R_2, …（由左而右）；stagger 時奇數列的直線錯開半格，
    每點最多在 3 塊裡（不錯開時格點在 4 塊裡）。回傳 [(x0, x1, y0, y1)]，依 R_1, R_2, … 的順序。"""
    rects = []
    for j in range(n):
        if stagger and j % 2 == 1:
            xs = [0.0] + [(k + 0.5) / m for k in range(m)] + [1.0]
        else:
            xs = [k / m for k in range(m + 1)]
        rects += [(xs[i], xs[i + 1], j / n, (j + 1) / n) for i in range(len(xs) - 1)]
    return rects


def vk_gamma(rects, r: int) -> list:
    """γ_r：把 R_1…R_r 與其餘隔開的折線，從左邊 (0, y) 走到右邊 (1, y')（F 限制在 γ_r 上是基點的迴圈）。"""
    if r == 0:
        y = rects[0][2]
        return [(0.0, y), (1.0, y)]
    x0, x1, y0, y1 = rects[r - 1]
    if abs(x1 - 1.0) < 1e-12:
        return [(0.0, y1), (1.0, y1)]
    return [(0.0, y1), (x1, y1), (x1, y0), (1.0, y0)]


def vk_max_overlap(rects, method="corners") -> int:
    """一點最多落在幾個（閉）長方形裡。corners：只看長方形的角；grid：所有直線座標的交點（超集合）。"""
    if method == "corners":
        pts = [(x, y) for x0, x1, y0, y1 in rects for x in (x0, x1) for y in (y0, y1)]
    else:
        xs = sorted({v for r in rects for v in r[:2]})
        ys = sorted({v for r in rects for v in r[2:]})
        pts = [(x, y) for x in xs for y in ys] + [((xs[i] + xs[i + 1]) / 2, y) for i in range(len(xs) - 1) for y in ys]
    e = 1e-12
    return max(sum(x0 - e <= x <= x1 + e and y0 - e <= y <= y1 + e for x0, x1, y0, y1 in rects) for x, y in pts)


# =============================================================================
# 四、覆疊空間
# =============================================================================
def _perm_inv(p):
    q = [0] * len(p)
    for i, j in enumerate(p):
        q[j] = i
    return q


class Cover:
    """有限葉的覆疊 ⇔ 生成元的置換（書 p. 68）。v 沿 g 邊走到 perms[g][v]；沿 G（反向）走到逆置換。字 w 從 v 出發的提升終點 = act(v, w)。"""

    def __init__(self, perms: dict, base: int = 0, name: str = ""):
        self.gens = "".join(sorted(perms))
        self.perms = {g: list(perms[g]) for g in self.gens}
        for g in self.gens:
            self.perms[g.upper()] = _perm_inv(self.perms[g])
        self.n = len(perms[self.gens[0]])
        self.base = base
        self.name = name
        self.complete = True

    def step(self, v, x):
        return self.perms[x][v]

    def act(self, v, w):
        for x in w:
            v = self.perms[x][v]
        return v

    def closes(self, w, v=None) -> bool:
        v = self.base if v is None else v
        return self.act(v, parse(w) if not set(w) <= set(self.gens + self.gens.upper()) else w) == v

    def edges(self) -> list:
        return [(v, self.perms[g][v], g) for g in self.gens for v in range(self.n)]

    def spanning_tree(self, root=None) -> dict:
        """BFS 極大樹：{頂點: 從基點沿樹走到它的字}；字母順序 a, A, b, B, …"""
        root = self.base if root is None else root
        paths = {root: ""}
        queue = [root]
        order = [c for g in self.gens for c in (g, g.upper())]
        while queue:
            v = queue.pop(0)
            for x in order:
                u = self.perms[x][v]
                if u not in paths:
                    paths[u] = paths[v] + x
                    queue.append(u)
        return paths

    def tree_edges(self) -> set:
        paths = self.spanning_tree()
        out = set()
        for v, w in paths.items():
            if w:
                prev = self.act(self.base, w[:-1])
                x = w[-1]
                out.add((prev, v, x) if x.islower() else (v, prev, x.lower()))
        return out

    def schreier_basis(self) -> list:
        """極大樹 T 以外的每條邊 v —g→ u 給一個基元素 γ_v g γ_u⁻¹（P1A.2；個數 = E − V + 1 = 1 + n(r − 1)）。"""
        paths = self.spanning_tree()
        T = self.tree_edges()
        out = []
        for v, u, g in self.edges():
            if (v, u, g) in T:
                T = T - {(v, u, g)}             # 重邊時只拿掉一條
                continue
            out.append(mul(paths[v], g, inv(paths[u])))
        return out

    @property
    def rank(self) -> int:
        return len(self.edges()) - self.n + 1

    def canonical(self, v=None) -> tuple:
        """以 v 為基點、BFS 重新編號後的置換：兩個有基點的覆疊同構 ⇔ canonical 相等。"""
        v = self.base if v is None else v
        lab = {v: 0}
        queue = [v]
        order = [c for g in self.gens for c in (g, g.upper())]
        while queue:
            x = queue.pop(0)
            for c in order:
                u = self.perms[c][x]
                if u is not None and u not in lab:
                    lab[u] = len(lab)
                    queue.append(u)
        return tuple(tuple(sorted((lab[x], lab[self.perms[g][x]]) for x in lab if self.perms[g][x] is not None)) for g in self.gens)

    def components(self) -> int:
        parent = list(range(self.n))

        def find(a):
            while parent[a] != a:
                a = parent[a]
            return a

        for v, u, _ in self.edges():
            parent[find(v)] = find(u)
        return len({find(v) for v in range(self.n)})

    def is_connected(self) -> bool:
        return self.components() == 1

    def deck_group(self) -> list:
        """deck 變換（保持標號與方向的自同構）：把基點送到 v、canonical 相同的 v 各給一個；回傳置換的串列。"""
        c0 = self.canonical()
        out = []
        for v in range(self.n):
            if self.canonical(v) == c0:
                paths = self.spanning_tree()
                phi = [None] * self.n
                for u, w in paths.items():
                    phi[u] = self.act(v, w)
                out.append(tuple(phi))
        return out

    def is_normal(self) -> bool:
        return len(self.deck_group()) == self.n

    def monodromy(self) -> set:
        """⟨perms⟩ 產生的置換群（右作用的閉包）。"""
        gens = [tuple(self.perms[g]) for g in self.gens]
        e = tuple(range(self.n))
        seen, frontier = {e}, [e]
        while frontier:
            new = []
            for p in frontier:
                for g in gens:
                    q = tuple(g[p[i]] for i in range(self.n))
                    if q not in seen:
                        seen.add(q)
                        new.append(q)
            frontier = new
        return seen

    def centralizer(self) -> list:
        """與每個生成元置換可交換的置換（暴力；n ≤ 7）＝deck 群（第二種算法）。"""
        out = []
        for s in itertools.permutations(range(self.n)):
            if all(s[self.perms[g][v]] == self.perms[g][s[v]] for g in self.gens for v in range(self.n)):
                out.append(s)
        return out


def perm_order(p) -> int:
    p = list(p)
    e = list(range(len(p)))
    q, k = p[:], 1
    while q != e:
        q = [p[i] for i in q]
        k += 1
    return k


def perm_cycles(p) -> int:
    """置換的循環個數（含不動點）。"""
    seen, cnt = set(), 0
    for i in range(len(p)):
        if i not in seen:
            cnt += 1
            while i not in seen:
                seen.add(i)
                i = p[i]
    return cnt


def group_type(perms) -> str:
    """小群的名字（由階與元素的階）：1、Z2、Z3、Z4、Z2xZ2、…"""
    perms = list(perms)
    n = len(perms)
    orders = sorted(perm_order(p) for p in perms)
    if n == 1:
        return "1"
    if max(orders) == n:
        return f"Z{n}"
    if n == 4 and max(orders) == 2:
        return "Z2xZ2"
    return f"order {n}"


def stallings(words, gens="ab") -> Cover:
    """Stallings 摺疊：把每個字畫成基點上的花瓣，再把同一點出發、同標號的邊合併。結果是子群 ⟨words⟩ 的核心圖；
    每個頂點都有每種標號的進出邊（.complete）時，它就是對應的有限葉覆疊。"""
    edges = []
    nv = 1
    for w in words:
        w = parse(w) if not set(w) <= set(gens + gens.upper()) else reduce(w)
        cur = 0
        for k, x in enumerate(w):
            nxt = 0 if k == len(w) - 1 else nv
            if nxt:
                nv += 1
            edges.append((cur, x, nxt) if x.islower() else (nxt, x.lower(), cur))
            cur = nxt
    parent = list(range(nv))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    while True:
        E = {(find(u), g, find(v)) for u, g, v in edges}
        out, inn, merged = {}, {}, False
        for u, g, v in sorted(E):
            if (u, g) in out and out[(u, g)] != v:
                parent[find(v)] = find(out[(u, g)])
                merged = True
                break
            out[(u, g)] = v
            if (v, g) in inn and inn[(v, g)] != u:
                parent[find(u)] = find(inn[(v, g)])
                merged = True
                break
            inn[(v, g)] = u
        edges = list(E)
        if not merged:
            break
    verts = sorted({find(0)} | {x for u, _, v in edges for x in (u, v)}, key=lambda x: (x != find(0), x))
    lab = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    perms = {g: [None] * n for g in gens}
    for u, g, v in edges:
        perms[g][lab[u]] = lab[v]
    C = Cover.__new__(Cover)
    C.gens, C.n, C.base, C.name = gens, n, 0, "stallings"
    C.perms = dict(perms)
    for g in gens:
        q = [None] * n
        for i, j in enumerate(perms[g]):
            if j is not None:
                q[j] = i
        C.perms[g.upper()] = q
    C.complete = all(x is not None for g in gens for x in perms[g])
    C.n_edges = len(edges)
    return C


def stallings_rank(C: Cover) -> int:
    return C.n_edges - C.n + 1


# p. 58 的表（書上的圖讀出的置換；0 號頂點是粗黑點 x̃₀）。(4) 與 (3) 同一個圖、基點換成 1。
BOOK_COVERS = {
    1: Cover({"a": [0, 1], "b": [1, 0]}, name="(1)"),
    2: Cover({"a": [1, 0], "b": [1, 0]}, name="(2)"),
    3: Cover({"a": [2, 1, 0], "b": [1, 0, 2]}, name="(3)"),          # 0 中間、1 左（a 圈、b 二邊形）、2 右（b 圈、a 二邊形）
    4: Cover({"a": [2, 1, 0], "b": [1, 0, 2]}, base=1, name="(4)"),
    5: Cover({"a": [1, 2, 0], "b": [1, 2, 0]}, name="(5)"),
    6: Cover({"a": [1, 2, 0], "b": [2, 0, 1]}, name="(6)"),
    7: Cover({"a": [1, 2, 3, 0], "b": [3, 0, 1, 2]}, name="(7)"),
    8: Cover({"a": [1, 0, 3, 2], "b": [2, 3, 0, 1]}, name="(8)"),
    9: Cover({"a": [3, 2, 1, 0], "b": [1, 2, 3, 0]}, name="(9)"),
}
BOOK_BASES = {
    1: ["a", "b^2", "bab^-1"],
    2: ["a^2", "b^2", "ab"],
    3: ["a^2", "b^2", "aba^-1", "bab^-1"],
    4: ["a", "b^2", "ba^2b^-1", "baba^-1b^-1"],
    5: ["a^3", "b^3", "ab^-1", "b^-1a"],
    6: ["a^3", "b^3", "ab", "ba"],
    7: ["a^4", "b^4", "ab", "ba", "a^2b^2"],
    8: ["a^2", "b^2", "(ab)^2", "(ba)^2", "ab^2a"],
    9: ["a^2", "b^4", "ab", "ba^2b^-1", "bab^-2"],
    10: "b^{2n}ab^{-2n-1}, b^{2n+1}ab^{-2n}",
    11: "b^nab^{-n}",
    12: ["a"],
    13: ["ab"],
    14: ["a", "bab^-1"],
}
BOOK_SHEETS = {1: 2, 2: 2, 3: 3, 4: 3, 5: 3, 6: 3, 7: 4, 8: 4, 9: 4}
BOOK_NORMAL = (1, 2, 5, 6, 7, 8, 11)


def book_basis(k, N=2) -> list:
    """BOOK_BASES[k] 的字（(10)、(11) 取 |n| ≤ N）。"""
    if k == 10:
        return [parse(f"b^{2*n}ab^{-2*n-1}") for n in range(-N, N + 1)] + [parse(f"b^{2*n+1}ab^{-2*n}") for n in range(-N, N + 1)]
    if k == 11:
        return [parse(f"b^{n}ab^{-n}") for n in range(-N, N + 1)]
    return [parse(w) for w in BOOK_BASES[k]]


def infinite_cover(k):
    """(10)–(14) 的規則 step(v, 字母)、基點。(10)(11)：頂點是整數、b 往右一格；(12)–(14)：核心圖＋往外長的樹（頂點 = (核心頂點, 約化字)）。"""
    if k == 10:
        def step(v, x):
            if x in "bB":
                return v + (1 if x == "b" else -1)
            return v ^ 1                                    # a 把 2n、2n+1 互換（兩條 a 邊圍成的圓）
        return step, 0
    if k == 11:
        return (lambda v, x: v + (1 if x == "b" else -1) if x in "bB" else v), 0
    core = stallings(book_basis(k))

    def step(v, x):
        c, w = v
        if not w:
            u = core.perms[x][c]
            if u is not None:
                return (u, "")
        if w and w[-1] == x.swapcase():
            return (c, w[:-1])
        return (c, w + x)
    return step, (0, "")


def ball(step, base, radius, letters="aAbB") -> tuple:
    """從基點沿 step 走 ≤ radius 步能到的頂點與邊 (v, u, 標號)（截斷的無限覆疊）。"""
    dist = {base: 0}
    order = [base]
    queue = [base]
    while queue:
        v = queue.pop(0)
        if dist[v] == radius:
            continue
        for x in letters:
            u = step(v, x)
            if u not in dist:
                dist[u] = dist[v] + 1
                order.append(u)
                queue.append(u)
    E = []
    for v in order:
        for g in "ab":
            u = step(v, g)
            if u in dist:
                E.append((v, u, g))
    return order, E, dist


def closes_inf(step, base, w) -> bool:
    v = base
    for x in w:
        v = step(v, x)
    return v == base


def ball_schreier(step, base, radius) -> list:
    """截斷的覆疊上的 Schreier 生成元：BFS 樹以外、兩端都在球內的邊。"""
    order, E, dist = ball(step, base, radius)
    paths = {base: ""}
    for v in order:
        for x in "aAbB":
            u = step(v, x)
            if u in dist and u not in paths and dist[u] == dist[v] + 1:
                paths[u] = paths[v] + x
    tree = set()
    for v, w in paths.items():
        if w:
            prev = base
            for x in w[:-1]:
                prev = step(prev, x)
            x = w[-1]
            tree.add((prev, v, x) if x.islower() else (v, prev, x.lower()))
    return [mul(paths[v], g, inv(paths[u])) for v, u, g in E if (v, u, g) not in tree]


def line_schreier(k, verts) -> list:
    """(10)、(11)：極大樹取 b 那條線（γ_v = b^v），每條 a 邊 v → a(v)（v ∈ verts）給 b^v a b^{−a(v)}。"""
    step, _ = infinite_cover(k)
    bp = lambda v: "b" * v if v >= 0 else "B" * (-v)          # noqa: E731
    return [mul(bp(v), "a", inv(bp(step(v, "a")))) for v in verts]


def normal_in_window(step, base, radius=2, L=4) -> bool:
    """球內每個頂點 v：長度 ≤ L 的字在 v 閉合 ⇔ 在基點閉合（H_v = H）。"""
    order, _, _ = ball(step, base, radius)
    words = ["".join(t) for k in range(1, L + 1) for t in itertools.product("aAbB", repeat=k)]
    words = [w for w in words if is_reduced(w)]

    def closes_at(v, w):
        u = v
        for x in w:
            u = step(u, x)
        return u == v

    ref = [closes_at(base, w) for w in words]
    return all([closes_at(v, w) for w in words] == ref for v in order)


def cover_layout(k, radius=3) -> dict:
    """畫 p. 58 第 k 個覆疊用的資料：pos（頂點座標，約在 [−1.6, 1.6]×[−1, 1]）、edges [(v, u, 標號)]、base（頂點編號）、
    loop_dirs {邊編號: 角度}、basis（書上的基，TeX）。無限的 (10)–(14) 截斷在 radius 步內。"""
    if k in BOOK_COVERS:
        C = BOOK_COVERS[k]
        n = C.n
        if k in (1,):
            pos = [(-0.6, 0), (0.6, 0)]
        elif k == 2:
            pos = [(0, -0.8), (0, 0.8)]
        elif k in (3, 4):
            pos = [(0, 0), (-1.1, 0), (1.1, 0)]
        elif k in (5, 6):
            pos = [(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in (-90, 30, 150)]
        elif k in (7, 8):
            pos = [(0, -1), (1, 0), (0, 1), (-1, 0)]
        else:                                               # (9)：b 的 4-循環排成正方形
            pos = [(-0.8, -0.7), (0.8, -0.7), (0.8, 0.7), (-0.8, 0.7)]
        E = C.edges()
        base = C.base
        verts = list(range(n))
    else:
        step, b0 = infinite_cover(k)
        order, E, dist = ball(step, b0, radius)
        verts = order
        if k in (10, 11):
            pos = [(0.55 * v, 0.0) for v in order]
        else:
            tree = fractal_tree(radius + 2)
            core_pos = {12: {0: (0, 0)}, 13: {0: (0, 0), 1: (0.0, 0.0)}, 14: {0: (0, 0), 1: (0.0, 0.0)}}[k]
            pos = []
            for c, w in order:
                if k == 12:
                    pos.append(tuple(tree["pos"][reduce(w)]) if w else (0, 0))
                elif k == 13:
                    shift = {0: (-0.5, 0.0), 1: (0.5, 0.0)}[c]
                    q = tree["pos"].get(reduce(w), (0, 0))
                    pos.append((shift[0] + 0.5 * q[0], shift[1] + 0.5 * q[1]))
                else:
                    shift = {0: (-0.45, 0.0), 1: (0.45, 0.0)}[c]
                    q = tree["pos"].get(reduce(w), (0, 0))
                    pos.append((shift[0] + 0.6 * q[0], shift[1] + 0.6 * q[1]))
            _ = core_pos
        idx = {v: i for i, v in enumerate(order)}
        E = [(idx[v], idx[u], g) for v, u, g in E]
        base = 0
    return dict(pos=np.array(pos, float), edges=E, base=base, verts=verts,
                basis=BOOK_BASES[k] if isinstance(BOOK_BASES[k], str) else [word_tex(parse(w)) for w in BOOK_BASES[k]])


# ---------- 計數 ----------
def transitive_pairs(n: int) -> list:
    """Σ_n × Σ_n 中生成可遞子群的置換對 (a, b)。"""
    out = []
    for a in itertools.permutations(range(n)):
        for b in itertools.permutations(range(n)):
            if Cover({"a": a, "b": b}).is_connected():
                out.append((a, b))
    return out


def count_covers(n: int) -> dict:
    """S¹∨S¹ 的連通 n 葉覆疊。pointed：有基點（＝指數 n 的子群）；unpointed：無基點（＝共軛類）。暴力：canonical 形式去重。"""
    pairs = transitive_pairs(n)
    pointed = set()
    unpointed = set()
    for a, b in pairs:
        C = Cover({"a": a, "b": b})
        pointed.add(C.canonical(0))
        unpointed.add(frozenset(C.canonical(v) for v in range(n)))
    orbits = set()
    perms = list(itertools.permutations(range(n)))
    for a, b in pairs:
        orbits.add(min((tuple(s[a[_perm_inv(s)[i]]] for i in range(n)), tuple(s[b[_perm_inv(s)[i]]] for i in range(n))) for s in perms))
    return dict(pairs=len(pairs), pointed=len(pointed), unpointed=len(unpointed), conj_orbits=len(orbits))


def cover_representatives(n: int) -> list:
    """S¹∨S¹ 的連通 n 葉覆疊，每個同構類（無基點）取一個代表：[(Cover, 有基點的個數＝不同的 canonical 數)]。
    頂點依 canonical 重新編號；畫圖時頂點放在圓上（cover_ring_layout）。n = 2：3 個（1+1+1）；n = 3：7 個（有基點合計 13）。"""
    seen, out = set(), []
    for a, b in transitive_pairs(n):
        C = Cover({"a": a, "b": b})
        key = frozenset(C.canonical(v) for v in range(n))
        if key in seen:
            continue
        seen.add(key)
        can = min(key)
        perms = {g: [None] * n for g in "ab"}
        for g, pairs in zip("ab", can):
            for x, y in pairs:
                perms[g][x] = y
        out.append((Cover(perms, name=f"{n} 葉 #{len(out) + 1}"), len(key)))
    return out


def cover_ring_layout(n: int, radius: float = 0.8) -> np.ndarray:
    """n 個頂點放在圓上（0 號在最下面）。"""
    return np.array([(radius * math.cos(-PI / 2 + TAU * k / n), radius * math.sin(-PI / 2 + TAU * k / n)) for k in range(n)])


def hall_count(n: int, r: int = 2) -> int:
    """F_r 的指數 n 子群個數（M. Hall 1949 遞迴）：a_n = n(n!)^{r−1} − Σ_{k<n} ((n−k)!)^{r−1} a_k。"""
    a = {}
    for m in range(1, n + 1):
        a[m] = m * math.factorial(m) ** (r - 1) - sum(math.factorial(m - k) ** (r - 1) * a[k] for k in range(1, m))
    return a[n]


def circle_covers(n: int) -> list:
    """S¹ 的 n 葉覆疊 ↔ Σ_n 的共軛類（循環型）：[(循環型, 分支數)]。"""
    out = []

    def parts(m, mx):
        if m == 0:
            yield ()
            return
        for k in range(min(m, mx), 0, -1):
            for p in parts(m - k, k):
                yield (k,) + p

    for p in parts(n, n):
        perm, start = [], 0
        for k in p:
            perm += [start + (i + 1) % k for i in range(k)]
            start += k
        out.append((p, Cover({"a": perm}).components()))
    return out


def schreier_rank(n: int, r: int = 2) -> int:
    return 1 + n * (r - 1)


# ---------- 萬有覆疊的樹（p. 59） ----------
_DIR = {"a": (1, 0), "A": (-1, 0), "b": (0, 1), "B": (0, -1)}


def fractal_tree(levels: int, lam: float = 1 / 3) -> dict:
    """p. 59：字 w（約化）的頂點在 Σ_k dir(w_k)·(1 − λ)λ^{k−1}；第 k 層的頂點往外的半段長 λ^k。
    回傳 pos {字: (x, y)}、edges [(父字, 子字, 標號 a|b, 層)]（a 邊水平、往右；b 邊垂直、往上）、stubs（最後一層的開放半段）。"""
    pos = {"": (0.0, 0.0)}
    edges = []
    frontier = [""]
    for k in range(1, levels + 1):
        new = []
        for w in frontier:
            for x in "aAbB":
                if w and w[-1] == x.swapcase():
                    continue
                c = w + x
                d = _DIR[x]
                L = (1 - lam) * lam ** (k - 1)
                pos[c] = (pos[w][0] + d[0] * L, pos[w][1] + d[1] * L)
                edges.append((w, c, x.lower(), k))
                new.append(c)
        frontier = new
    stubs = []
    for w in frontier:
        k = len(w)
        for x in "aAbB":
            if w and w[-1] == x.swapcase():
                continue
            d = _DIR[x]
            stubs.append((pos[w], (pos[w][0] + d[0] * lam ** k, pos[w][1] + d[1] * lam ** k), x.lower()))
    return dict(pos=pos, edges=edges, stubs=stubs, lam=lam)


def tree_counts(levels: int) -> list:
    """第 n 層的新頂點數：列舉約化字 vs 公式 4·3^{n−1}（回傳列舉的結果）。"""
    T = fractal_tree(levels)
    return [sum(1 for w in T["pos"] if len(w) == k) for k in range(1, levels + 1)]


def segments_cross(segs) -> int:
    """線段（(p, q)）兩兩真相交（不共端點）的對數。"""
    cnt = 0
    S = [(np.asarray(p, float), np.asarray(q, float)) for p, q in segs]

    def orient(a, b, c):
        v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return 0 if abs(v) < 1e-12 else (1 if v > 0 else -1)

    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            p1, q1 = S[i]
            p2, q2 = S[j]
            if any(np.allclose(x, y) for x in (p1, q1) for y in (p2, q2)):
                continue
            o1, o2, o3, o4 = orient(p1, q1, p2), orient(p1, q1, q2), orient(p2, q2, p1), orient(p2, q2, q1)
            if o1 * o2 < 0 and o3 * o4 < 0:
                cnt += 1
    return cnt


def bipartite_tree(m: int, n: int, depth: int, root_degree=None) -> dict:
    """T_{m,n}（E1.35）：根是 A 型（度 m），A 型與 B 型（度 n）交替。回傳 layers（各層頂點數）、parent、kind、pos（放射狀）。"""
    deg = {"A": m, "B": n}
    kinds, parent, layer = ["A"], [None], [0]
    frontier = [0]
    for d in range(1, depth + 1):
        new = []
        for v in frontier:
            k = kinds[v]
            children = deg[k] - (0 if parent[v] is None else 1)
            for _ in range(children):
                kinds.append("B" if k == "A" else "A")
                parent.append(v)
                layer.append(d)
                new.append(len(kinds) - 1)
        frontier = new
    layers = [layer.count(d) for d in range(depth + 1)]
    ang = {0: (0.0, TAU)}
    pos = {0: (0.0, 0.0)}
    for v in range(1, len(kinds)):
        pass
    kids = {v: [u for u in range(len(kinds)) if parent[u] == v] for v in range(len(kinds))}
    queue = [0]
    while queue:
        v = queue.pop(0)
        a0, a1 = ang[v]
        ks = kids[v]
        for i, u in enumerate(ks):
            b0 = a0 + (a1 - a0) * i / len(ks)
            b1 = a0 + (a1 - a0) * (i + 1) / len(ks)
            ang[u] = (b0, b1)
            mid = 0.5 * (b0 + b1)
            rad = layer[u]
            pos[u] = (rad * math.cos(mid), rad * math.sin(mid))
            queue.append(u)
    return dict(layers=layers, parent=parent, kind=kinds, pos=[pos[v] for v in range(len(kinds))])


def bipartite_layers_formula(m, n, depth) -> list:
    out = [1]
    for d in range(1, depth + 1):
        if d == 1:
            out.append(m)
        else:
            out.append(out[-1] * ((n if d % 2 == 0 else m) - 1))
    return out


def lattice_cover(N: int) -> tuple:
    """F₂' 的覆疊＝ℤ² 格子（a 往右、b 往上）；極大樹＝x 軸 ∪ 所有直線（習題 1.A.6）。回傳 (step, base)。"""
    def step(v, x):
        d = _DIR[x]
        return (v[0] + d[0], v[1] + d[1])
    return step, (0, 0)


def commutator_basis(M: int, N: int) -> list:
    """{a^m b^n a b^{−n} a^{−m−1} : |m| ≤ M, 1 ≤ |n| ≤ N}（書的答案）。"""
    return [parse(f"a^{m}b^{n}ab^{-n}a^{-m-1}") for m in range(-M, M + 1) for n in range(-N, N + 1) if n]


def lattice_schreier(M: int, N: int) -> list:
    """格子 [−M, M]×[−N, N] 上，用「x 軸＋直線」的樹算 Schreier 生成元（不在樹上的 a 邊）。"""
    path = lambda m, n: ("a" * m if m >= 0 else "A" * (-m)) + ("b" * n if n >= 0 else "B" * (-n))   # noqa: E731
    return [mul(path(m, n), "a", inv(path(m + 1, n))) for m in range(-M, M + 1) for n in range(-N, N + 1) if n]


# =============================================================================
# 五、1.B
# =============================================================================
def sinf_contract(x, t) -> np.ndarray:
    """E1B.3：t ∈ [0, 1]：f_t = (1 − t)x + t·(0, x1, x2, …)；t ∈ [1, 2]：g = (2 − t)·shift(x) + (t − 1)e₁（未正規化；x 的最後一格必須是 0）。"""
    x = np.asarray(x, float)
    sh = np.concatenate([[0.0], x[:-1]])
    if t <= 1:
        return (1 - t) * x + t * sh
    e1 = np.zeros_like(x)
    e1[0] = 1.0
    return (2 - t) * sh + (t - 1) * e1


def sinf_min_norm(x, n=2001) -> float:
    return float(min(np.linalg.norm(sinf_contract(x, t)) for t in np.linspace(0, 2, n)))


def sinf_lower_bound(x) -> float:
    """第一段 |f_t|² ≥ (1−t)² + t² − 2t(1−t)|⟨x, Sx⟩| 的最小值（|⟨x, Sx⟩| < 1 ⇒ > 0）；第二段 ≥ min((2−t)², …) 的下界 1/2。"""
    x = np.asarray(x, float) / np.linalg.norm(x)
    c = abs(float(x[:-1] @ x[1:]))
    ts = np.linspace(0, 1, 2001)
    first = np.sqrt(np.min((1 - ts) ** 2 + ts ** 2 - 2 * ts * (1 - ts) * c))
    return float(min(first, math.sqrt(0.5)))


def bar_simplices(m: int, n: int) -> list:
    """Bℤ_m 的 n 維單形 [g1|…|gn]（g_i ∈ ℤ_m）：共 m^n 個。"""
    return list(itertools.product(range(m), repeat=n))


def bar_face(s, i, m) -> tuple:
    """d_i[g1|…|gn]：i = 0 去掉 g1；i = n 去掉 gn；其他把 g_i、g_{i+1} 相乘（ℤ_m 裡相加）。"""
    n = len(s)
    if i == 0:
        return s[1:]
    if i == n:
        return s[:-1]
    return s[:i - 1] + ((s[i - 1] + s[i]) % m,) + s[i + 1:]


def bar_boundary(chain: dict, m: int) -> dict:
    out = {}
    for s, c in chain.items():
        for i in range(len(s) + 1):
            f = bar_face(s, i, m)
            out[f] = out.get(f, 0) + (-1) ** i * c
    return {k: v for k, v in out.items() if v}


def eg_simplices_count(m: int, n: int) -> int:
    """EG 的 n 維單形 [g0, …, gn] 的個數 m^{n+1}；G 自由作用 ⇒ BG 有 m^{n+1}/m 個。"""
    return m ** (n + 1) // m


def bs_affine(w: str) -> tuple:
    """BS(1,2) = ⟨a, b | bab⁻¹a⁻²⟩ → 仿射映射（作用在 x 上，左邊的字母最後作用）：a: x ↦ x + 1、b: x ↦ 2x。回傳 (斜率, 截距)（Fraction）。"""
    A, B = (Fraction(1), Fraction(1)), (Fraction(2), Fraction(0))
    M = (Fraction(1), Fraction(0))
    for x in w:
        g = {"a": A, "b": B}[x.lower()]
        if x.isupper():
            g = (1 / g[0], -g[1] / g[0])
        M = (M[0] * g[0], M[0] * g[1] + M[1])
    return M


def graph_of_groups_degree(indices) -> int:
    """Bass–Serre 樹的頂點度數＝Σ 邊群在頂點群裡的指數（BS(1,2)：1 + 2 = 3）。"""
    return sum(indices)


def cover_chi(n: int, chi: int) -> int:
    return n * chi


# =============================================================================
# 六、畫面上的數字
# =============================================================================
def _lk(c1, c2) -> int:
    return int(round(linking_gauss(c1, c2)))


def screen_numbers() -> dict:
    """A101–A117 畫面上的每一個數字（場景的 check_math() 只 assert 自己用到的那些）。"""
    S = {}
    A = circle_A()
    bor = BORROMEAN()
    ab2 = apart_AB()
    C = apart_C()
    hop = hopf_pair()
    S["A101"] = {
        "B_n 對 A 的環繞數 n = -1..3": {k: _lk(b_loop(k), A) for k in (-1, 0, 1, 2, 3)},
        "Borromean 兩兩環繞數": tuple(_lk(bor[i], bor[j]) for i, j in ((0, 1), (0, 2), (1, 2))),
        "拉開的 A、B 時 C 的字": disk_word(C, [(*APART_CENTERS[0], APART_RADIUS), (*APART_CENTERS[1], APART_RADIUS)]),
        "C 對 A、B 的環繞數": (_lk(C, ab2[0]), _lk(C, ab2[1])),
        "互鎖 A、B 的環繞數": abs(_lk(*hop)),
        "預告": {"R3-A": "Z", "不互鎖": "Z*Z", "互鎖": "ZxZ"},
    }
    S["A102"] = {
        "結合律 φ 的轉折點": ((0.5, 0.25), (0.75, 0.5)),
        "φ 三段斜率": (Fraction(1, 2), 1, 2),
        "V 形同倫的 t": (0, 0.2, 0.4, 0.6, 0.8, 1.0),
        "h_t 折返點 f(1-t) 的 x 座標": tuple(round(float(A102_F(1 - t)[0]), 2) for t in (0, 0.2, 0.4, 0.6, 0.8, 1.0)),
    }
    s = np.linspace(0, 1, 721)
    S["A103"] = {
        "ω_3 提升終點": int(round(winding_unwrap(omega(3, s)))),
        "ω_2·ω_-1 提升終點": int(round(winding_unwrap(np.array([loop_product(lambda u: omega(2, u), lambda u: omega(-1, u))(x) for x in s])))),
        "隨手迴圈的繞數": int(round(winding_unwrap(FREEHAND(s)))),
    }
    roots = sorted(np.abs(np.roots(P_A104)))
    S["A104"] = {
        "p(z)": "z^3-z+1",
        "r 與繞數": {r: poly_winding(P_A104, r) for r in R_A104},
        "根的模數": tuple(round(float(x), 4) for x in roots),
        "書的界 max(1, Σ|a_i|)": fta_bound(P_A104),
        "h 的不動點": tuple(round(float(v), 3) for v in brouwer_fixed_point()),
    }
    S["A105"] = {
        "Borsuk–Ulam 的點 x": tuple(round(float(v), 3) for v in BU_POINT),
        "f(x) = f(-x)": tuple(round(float(v), 3) for v in BU_F(BU_POINT)),
        "赤道上奇映射的繞數": int(round(winding_unwrap(odd_loop(1)(s)))),
        "奇映射 q = 1, 3, -1 的繞數": tuple(int(round(winding_unwrap(odd_loop(q)(s)))) for q in (1, 3, -1)),
        "四面體閉集數": 4,
        "環面 π1": "ZxZ",
        "ω_32 的 (p, q)": (3, 2),
        "ω_32 投影交叉數": len(crossings(torus_knot(3, 2))),
    }
    S["A106"] = {
        "π1(R^n - 0)": {2: "Z", 3: "0", 4: "0"},
        "π1(S^n)": {1: "Z", 2: "0", 3: "0"},
    }
    S["A107"] = {
        "字": word_tex(parse("a^5b^2a^-3ba^2")),
        "乘積": (word_tex(parse("b^4a^5b^2a^-3")), word_tex(parse("a^4b^-1ab^3")), word_tex(mul(parse("b^4a^5b^2a^-3"), parse("a^4b^-1ab^3")))),
        "反元素": (word_tex(parse("ab^2a^-3b^-4")), word_tex(inv(parse("ab^2a^-3b^-4")))),
        "消去的字母數": len(parse("b^4a^5b^2a^-3")) + len(parse("a^4b^-1ab^3")) - len(mul(parse("b^4a^5b^2a^-3"), parse("a^4b^-1ab^3"))),
        "Z2*Z2 長度 ≤ 4 的元素數": len(fp_elements({"a": 2, "b": 2}, 4)),
    }
    cube = cube_graph()
    S["A108"] = {
        "立方體 V, E, 樹邊, 秩": (cube.V, cube.E, len(cube.spanning_tree()), cube.circles),
        "三點懸垂 兩個開集 交換化秩": suspension_three()["two"]["ab"][0],
        "三點懸垂 三個開集（錯） 交換化秩": suspension_three()["three"]["ab"][0],
        "R3 去 n 條直線 秩 n=1..4": tuple(lines_complement_rank(n) for n in (1, 2, 3, 4)),
        "長方形網格 4×3 錯開：塊數、每點最多幾塊": (len(vk_grid(4, 3)), vk_max_overlap(vk_grid(4, 3))),
        "不錯開：每點最多幾塊": vk_max_overlap(vk_grid(4, 3, False)),
    }
    ti23, ti34 = torus_knot_invariants(2, 3), torus_knot_invariants(3, 4)
    S["A109"] = {
        "K_{2,3} 交換化": ti23["ab"],
        "K_{2,3} G/C 交換化的階、最大撓階": (ti23["quotient_order"], ti23["max_torsion"]),
        "K_{3,4} G/C 交換化的階、最大撓階": (ti34["quotient_order"], ti34["max_torsion"]),
        "K_{2,3}, K_{3,4} 投影交叉數": (len(crossings(torus_knot(2, 3))), len(crossings(torus_knot(3, 4)))),
    }
    S["A110"] = {
        "M_g 交換化 g=1,2,3": {g: abelianize([surface_relator(g)], surface_gens(g)) for g in (1, 2, 3)},
        "N_g 交換化 g=1,2,3": {g: abelianize([nonorientable_relator(g)], "abcdefgh"[:g]) for g in (1, 2, 3)},
        "Klein aba^-1b、a^2c^2 交換化": (abelianize(["abAb"], "ab"), abelianize(["aacc"], "ac")),
        "Z_3 = <a|a^3>": abelianize(["aaa"], "a"),
    }
    S["A111"] = {f"({k})": dict(sheets=BOOK_COVERS[k].n, rank=BOOK_COVERS[k].rank, normal=BOOK_COVERS[k].is_normal(),
                                basis=[word_tex(parse(w)) for w in BOOK_BASES[k]],
                                schreier=[word_tex(w) for w in BOOK_COVERS[k].schreier_basis()]) for k in range(1, 10)}
    S["A111"]["(11) 基"] = "b^nab^{-n}"
    S["A112"] = {
        "樹第 n 層新頂點數 n=1..4": tuple(tree_counts(4)),
        "第 n 階段線段長 n=1..4": tuple(Fraction(2) * Fraction(1, 3) ** (n - 1) for n in range(1, 5)),
        "T_{2,3} 各層": tuple(bipartite_tree(2, 3, 4)["layers"]),
    }
    c2, c3 = count_covers(2), count_covers(3)
    S["A113"] = {
        "連通 2、3 葉覆疊（無基點）": (c2["unpointed"], c3["unpointed"]),
        "連通 2、3 葉覆疊（有基點）": (c2["pointed"], c3["pointed"]),
        "S1 的 3 葉覆疊 分支數": tuple(c for _, c in circle_covers(3)),
        "7 個 3 葉覆疊各自的基點數": tuple(k for _, k in cover_representatives(3)),
        "7 個 3 葉覆疊的 (a, b)": tuple((tuple(C.perms["a"]), tuple(C.perms["b"])) for C, _ in cover_representatives(3)),
        "(3)→(4) 共軛元": "b",
    }
    S["A114"] = {
        "deck 群": {f"({k})": group_type(BOOK_COVERS[k].deck_group()) for k in range(1, 10)},
        "正規": BOOK_NORMAL,
        "M_11 → M_3 χ": (2 - 2 * 11, 5, 2 - 2 * 3),
        "π1(RP^n)": "Z2",
    }
    S["A115"] = {
        "指數 3 子群的秩": schreier_rank(3),
        "指數 n 秩 n=1..4": tuple(schreier_rank(n) for n in range(1, 5)),
        "F2' 基 (m, n) → a^m b^n a b^-n a^(-m-1)": {(m, n): word_tex(parse(f"a^{m}b^{n}ab^{-n}a^{-m-1}")) for m, n in ((0, 1), (0, -1), (1, 1), (-1, 2))},
    }
    rng = np.random.default_rng(1)
    xs = [np.concatenate([v / np.linalg.norm(v), [0.0]]) for v in rng.normal(size=(5, 5))]
    S["A116"] = {
        "S^∞ 截斷 R^6 的最小模（5 個隨機點）": round(min(sinf_min_norm(x) for x in xs), 3),
        "Bℤ2、Bℤ3 的 n 維單形數 n=0..3": ({n: len(bar_simplices(2, n)) for n in range(4)}, {n: len(bar_simplices(3, n)) for n in range(4)}),
    }
    S["A117"] = {
        "<a,b|a^2=b^3> 交換化": abelianize(["aaBBB"], "ab"),
        "BS(1,2) 樹的度數": graph_of_groups_degree([1, 2]),
        "曲面 M_2 = F_2 <- Z -> F_2": "K(G,1)",
    }
    return S


# =============================================================================
# 自我測試
# =============================================================================
def check() -> bool:
    rng = np.random.default_rng(20261027)
    s = np.linspace(0, 1, 721)

    # ---------- 繞數：展開 vs 積分 ----------
    for n in range(-3, 4):
        z = omega(n, s)
        assert abs(winding_unwrap(z) - n) < 1e-9 and abs(winding_integral(z) - n) < 1e-3
    assert abs(winding_unwrap(FREEHAND(s)) - 2) < 1e-9 and abs(winding_integral(FREEHAND(s)) - 2) < 1e-3
    assert abs(FREEHAND(0.0) - 1) < 1e-12
    prod = np.array([loop_product(lambda u: omega(2, u), lambda u: omega(-1, u))(x) for x in s])
    assert round(winding_unwrap(prod)) == 1 == round(winding_integral(prod))
    hel = np.array([helix_point(x) for x in (0, 0.25, 1, 2.5)])
    assert np.allclose(hel[:, :2], np.array([[1, 0], [0, 1], [1, 0], [-1, 0]]), atol=1e-12)
    assert np.allclose(lift_turns(omega(3, s))[-1], 3)

    # ---------- 代數基本定理：三種算法 ----------
    for coeffs in (P_A104, [1, -2, 3, -1, 0.5], [1, 0, 0, 0, -1], [2, 1j, -3]):
        for r in (0.3, 0.5, 0.95, 1.2, 2.5):
            if np.min(np.abs(np.abs(np.roots(coeffs)) - r)) < 0.02:
                continue
            w = poly_winding(coeffs, r, "roots")
            assert w == poly_winding(coeffs, r, "unwrap") == poly_winding(coeffs, r, "argument"), (coeffs, r)
    assert [poly_winding(P_A104, r) for r in R_A104] == [3, 2, 0]
    assert fta_bound(P_A104) == 2.0
    r = 2.5
    for t in np.linspace(0, 1, 11):                                   # p_t = z³ + t(−z + 1) 在 |z| = r 上沒有根
        pt = [1, 0, -t, t]
        assert np.min(np.abs(poly_loop(pt, r))) > 0.5 * r ** 3
    assert abs(fta_loop(P_A104, 2.5, 0.0) - 1) < 1e-12
    assert round(winding_unwrap(fta_loop(P_A104, 2.5, s))) == 3 and round(winding_unwrap(fta_loop(P_A104, 0.5, s))) == 0

    # ---------- Brouwer ----------
    for _ in range(50):
        x = rng.uniform(-0.7, 0.7, 2)
        hx = H_A104(x)
        if np.linalg.norm(x - hx) < 1e-3:
            continue
        p1, p2 = brouwer_ray(x, hx), brouwer_ray_bisect(x, hx)
        assert abs(np.linalg.norm(p1) - 1) < 1e-12 and np.allclose(p1, p2, atol=1e-9)
        assert np.dot(p1 - hx, x - hx) > 0
    th = rng.uniform(0, TAU)
    xb = np.array([math.cos(th), math.sin(th)])
    assert np.allclose(brouwer_ray(xb, H_A104(xb)), xb)                 # 邊界上 r(x) = x
    fp1, fp2 = brouwer_fixed_point("linear"), brouwer_fixed_point("iterate")
    assert np.allclose(fp1, fp2) and np.allclose(H_A104(fp1), fp1)
    assert max(np.linalg.norm(H_A104(np.array([math.cos(a), math.sin(a)]) * rr)) for a in np.linspace(0, TAU, 37) for rr in (0, 0.5, 1)) < 1

    # ---------- Borsuk–Ulam ----------
    assert abs(np.linalg.norm(BU_POINT) - 1) < 1e-12 and np.allclose(BU_F(BU_POINT), BU_F(-BU_POINT))
    g = bu_search(91)
    assert min(np.linalg.norm(g - BU_POINT), np.linalg.norm(g + BU_POINT)) < 0.05
    eq = np.array([np.array([math.cos(TAU * x), math.sin(TAU * x), 0.0]) for x in s])
    gz = np.array([complex(*(BU_F(p) - BU_F(-p))) for p in eq])
    assert round(winding_unwrap(gz)) == 1 == round(winding_integral(gz))
    for q in (1, 3, -1, 5):
        h = odd_loop(q)
        assert np.allclose(h(s[:361] + 0.5), -h(s[:361]))
        wq = round(winding_unwrap(h(s)))
        assert wq == q == round(winding_integral(h(s))) and wq % 2 == 1
    for _ in range(2000):
        v = rng.normal(size=3)
        assert tetra_cover_ok(v / np.linalg.norm(v))
    assert np.allclose(TETRA_NORMALS.sum(axis=0), 0)

    # ---------- 環繞數：Gauss 積分 vs 交叉點 ----------
    A = circle_A(160)
    for k in (-2, -1, 0, 1, 2, 3):
        B = b_loop(k, 200)
        g1, g2 = linking_gauss(B, A), linking_crossings(B, A)
        assert abs(g1 - k) < 0.02 and g2 == k, (k, g1, g2)
        assert min_distance(A, B) > 0.3
    bor = BORROMEAN(160)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        assert abs(linking_gauss(bor[i], bor[j])) < 0.02 and linking_crossings(bor[i], bor[j]) == 0
        assert min_distance(bor[i], bor[j]) > 0.2
    hop = hopf_pair(160)
    assert abs(abs(linking_gauss(*hop)) - 1) < 0.02 and abs(linking_crossings(*hop)) == 1
    AB, C = apart_AB(160), apart_C(400)
    word = disk_word(C, [(*APART_CENTERS[0], APART_RADIUS), (*APART_CENTERS[1], APART_RADIUS)])
    assert word == "abAB" and reduce(word) == word and sanov(word) != sanov("")
    for k, L in ((0, "a"), (1, "b")):
        lk1, lk2 = linking_gauss(C, AB[k]), linking_crossings(C, AB[k])
        assert abs(lk1) < 0.02 and lk2 == 0 == exp_sum(word, L)
        assert min_distance(C, AB[k]) > 0.1
    assert abs(linking_gauss(*AB)) < 0.02 and min_self_distance(C) > 0.05
    for m, n in ((2, 3), (3, 4), (3, 2), (2, 5)):
        K = torus_knot(m, n, 360)
        assert min_self_distance(K) > 0.05
        assert len(crossings(K)) == n * (m - 1) == len(crossings(torus_knot(m, n, 240))), (m, n)   # 從上往下看：n(m − 1) 個交叉點
    assert min_self_distance(torus_knot(2, 2, 360)) < 1e-9               # gcd = 2：2 對 1，不是嵌入

    # ---------- 道路的同倫 ----------
    fs = [lambda u: np.array([u, u * u]), lambda u: np.array([1 + u, math.sin(3 * u)]), lambda u: np.array([2 - u, 2 * u])]
    f, gg, hh = [lambda u, F=F: F(u) for F in fs]
    gg = lambda u: fs[1](u) - fs[1](0) + fs[0](1)                        # noqa: E731
    hh = lambda u: fs[2](u) - fs[2](0) + gg(1)                           # noqa: E731
    left = loop_product(f, loop_product(gg, hh))
    right = loop_product(loop_product(f, gg), hh)
    for x in np.linspace(0, 1, 41):
        assert np.allclose(left(x), right(assoc_phi(x)))
    assert [assoc_phi(x) for x in (0, 0.5, 0.75, 1)] == [0, 0.25, 0.5, 1]
    H1, H2 = v_homotopy(A102_F), v_homotopy_book(A102_F)
    for t in np.linspace(0, 1, 6):
        for x in np.linspace(0, 1, 21):
            assert np.allclose(H1(x, t), H2(x, t))
        assert np.allclose(H1(0, t), A102_F(0)) and np.allclose(H1(1, t), A102_F(0))
    for x in np.linspace(0, 1, 21):
        assert np.allclose(H1(x, 0), loop_product(A102_F, loop_inverse(A102_F))(x)) and np.allclose(H1(x, 1), A102_F(0))
    assert V_REGION(0.5, 0.5) == "top" and V_REGION(0.1, 0.5) == "left" and V_REGION(0.9, 0.5) == "right"

    # ---------- 自由群：書的例子；約化 vs Sanov 矩陣 ----------
    w1, w2 = parse("b^4a^5b^2a^-3"), parse("a^4b^-1ab^3")
    assert mul(w1, w2) == parse("b^4a^5b^2ab^-1ab^3")
    assert sanov(w1 + w2) == sanov(mul(w1, w2)) == sanov(parse("b^4a^5b^2ab^-1ab^3"))
    assert inv(parse("ab^2a^-3b^-4")) == parse("b^4a^3b^-2a^-1")
    assert sanov(parse("ab^2a^-3b^-4") + parse("b^4a^3b^-2a^-1")) == (1, 0, 0, 1)
    assert word_tex(parse("a^5b^2a^-3ba^2")) == "a^{5}b^{2}a^{-3}ba^{2}"
    assert len(reduce_steps(w1 + w2)) == 3
    for _ in range(300):
        u = "".join(rng.choice(list("aAbB"), rng.integers(0, 10)))
        v = "".join(rng.choice(list("aAbB"), rng.integers(0, 10)))
        assert (reduce(u) == reduce(v)) == (sanov(u) == sanov(v))             # Sanov 表示忠實
        assert left_action(reduce(u + v), "") == left_action(reduce(u), left_action(reduce(v), ""))   # L_{gg'} = L_g L_{g'}
        assert left_action(reduce(u), reduce(v)) == reduce(u + v)
    E = fp_elements({"a": 2, "b": 2}, 4)
    assert len(E) == 9 == len({d_inf_matrix(w) for w in E})
    ab_ = (("a", 1), ("b", 1))
    assert d_inf_matrix(fp_reduce((("a", 1),) + ab_ + (("a", 1),), {"a": 2, "b": 2})) == d_inf_matrix((("b", 1), ("a", 1)))  # a(ab)a⁻¹ = ba = (ab)⁻¹
    assert fp_reduce((("a", 1),) + ab_ + (("a", 1),), {"a": 2, "b": 2}) == (("b", 1), ("a", 1))
    T = np.array(d_inf_matrix(ab_)).reshape(2, 2)
    assert T[0, 0] == 1 and T[0, 1] != 0                                  # ab 是平移（無限階）
    assert len(fp_elements({"a": 0, "b": 0}, 2)) == 1 + 4 + 8                      # 音節指數只取 ±1

    # ---------- 交換化：Smith 標準形 vs |Hom(G, ℤ_k)| ----------
    cases = [([surface_relator(g)], surface_gens(g), (2 * g, [])) for g in (1, 2)]
    cases += [([nonorientable_relator(g)], "abcd"[:g], (g - 1, [2])) for g in (1, 2, 3)]
    cases += [(["abAb"], "ab", (1, [2])), (["aacc"], "ac", (1, [2])), (["aaa"], "a", (0, [3]))]
    cases += [([torus_knot_relator(m, n)], "ab", (1, [])) for m, n in ((2, 3), (3, 4), (2, 5))]
    cases += [([torus_knot_relator(2, 2)], "ab", (1, [2])), (["aa", "bbb"], "ab", (0, [6])), (["aaa", "bbbb"], "ab", (0, [12]))]
    cases += [(trefoil_wirtinger()[1], trefoil_wirtinger()[0], (1, [])), (["aaBBB"], "ab", (1, [])), (["baBAA"], "ab", (1, []))]
    cases += [(["abAB", "c"], "abc", (2, [])), (PRESENTATIONS["Q8"][1], "ab", (0, [2, 2]))]
    for rels, gens, expect in cases:
        got = abelianize(rels, gens)
        assert got == expect, (rels, got, expect)
        for k in range(2, 7 if len(gens) <= 3 else 5):
            assert hom_count(rels, gens, k) == hom_count_predicted(*got, k), (rels, k)
    assert surface_relator(2) == "abABcdCD"
    # 三點懸垂：正確 ℤ*ℤ（交換化 ℤ²）vs 錯誤 ℤ*ℤ*ℤ（ℤ³）；圖的圈秩 2
    su = suspension_three()
    assert su["rank"] == 2 == su["two"]["ab"][0] != su["three"]["ab"][0] == 3
    for n in range(1, 7):
        assert lines_complement_rank(n, "chi") == lines_complement_rank(n, "graph") == 2 * n - 1
    for m_, n_ in ((4, 3), (3, 4), (5, 5)):
        R1, R0 = vk_grid(m_, n_), vk_grid(m_, n_, False)
        assert vk_max_overlap(R1) == vk_max_overlap(R1, "grid") == 3 and vk_max_overlap(R0) == vk_max_overlap(R0, "grid") == 4
        assert abs(sum((x1 - x0) * (y1 - y0) for x0, x1, y0, y1 in R1) - 1) < 1e-12
        for r_ in range(len(R1) + 1):
            g_ = vk_gamma(R1, r_)
            assert g_[0][0] == 0.0 and g_[-1][0] == 1.0
    cube = cube_graph()
    assert (cube.V, cube.E, len(cube.spanning_tree("bfs")), len(cube.spanning_tree("kruskal")), cube.circles) == (8, 12, 7, 7, 5)
    assert cube.collapse(cube.spanning_tree()) == (1, 5)

    # ---------- 環面紐結群 ----------
    for m, n in ((2, 3), (3, 4), (2, 5), (3, 5), (4, 5)):
        ti = torus_knot_invariants(m, n)
        assert ti["ab"] == (1, []) and ti["quotient_order"] == m * n and ti["recovered"] == (min(m, n), max(m, n))
    pairs = [(m, n) for m in range(2, 12) for n in range(m + 1, 12) if math.gcd(m, n) == 1]
    assert len({(m * n, max(m, n)) for m, n in pairs}) == len(pairs)       # (mn, max) 決定 {m, n}
    a2, b3 = mat_word("aa", B3_SL2), mat_word("bbb", B3_SL2)
    assert (a2 == -np.eye(2)).all() and (b3 == -np.eye(2)).all()
    for w in ("a", "b", "aB", "abAB"):
        M = mat_word(w, B3_SL2)
        assert (M @ a2 == a2 @ M).all()                                    # a² = b³ 在中心

    # ---------- Todd–Coxeter vs 矩陣群 ----------
    for name, (gens, rels, order, mats, mod) in PRESENTATIONS.items():
        idx, _ = coset_enumerate(rels, gens)
        assert idx == order == matrix_group_order(mats, mod), (name, idx, order)
    for X in PRESENTATIONS["B(2,3)"][3]:
        pass
    H3 = [np.array([[1, x, z], [0, 1, y], [0, 0, 1]]) for x in range(3) for y in range(3) for z in range(3)]
    assert all((np.linalg.matrix_power(M, 3) % 3 == np.eye(3)).all() for M in H3)   # 指數 3
    idx, perms = coset_enumerate(["aa", "bb", "abababab"], "ab")             # 習題 1.3.12：8 葉、D₈ 的 Cayley 圖
    C12 = Cover(perms)
    assert idx == 8 and C12.is_normal() and len(C12.deck_group()) == 8
    und = AC.Graph(8, sorted({tuple(sorted((v, C12.perms[g][v]))) for g in "ab" for v in range(8)}))
    assert und.E == 8 and und.components() == 1 and und.circles == 1                 # 二邊形合併後是一個八邊形
    idx, perms = coset_enumerate(["aaa", "bbb", "ababab", "abbabbabb"], "ab")   # 習題 1.3.13：27 葉
    C13 = Cover(perms)
    ab_perm = [C13.perms["b"][C13.perms["a"][v]] for v in range(27)]
    faces = (perm_cycles(C13.perms["a"]), perm_cycles(C13.perms["b"]), perm_cycles(ab_perm))
    assert idx == 27 and C13.is_normal() and faces == (9, 9, 9) and 27 - 54 + sum(faces) == 0   # 9 個 aaa、9 個 bbb、9 個 ababab：環面
    assert coset_enumerate(["aaa", "bbb", "abab"], "ab")[0] == 12                # (3, 3, 2) 三角群 ≅ A₄
    assert coset_enumerate(["aaa", "bbb", "abab"], "ab", subgroup=["a"])[0] == 4  # ⟨a⟩ ≅ ℤ₃ 的指數 12/3
    assert coset_enumerate(["aaa", "bbb", "ab"], "ab", subgroup=["a"])[0] == 1

    # ---------- p. 58 的覆疊：書上的圖讀出的置換 vs 書上的基（Stallings 摺疊） ----------
    for k, Cv in BOOK_COVERS.items():
        basis = book_basis(k)
        assert all(Cv.closes(w) for w in basis), k
        assert Cv.n == BOOK_SHEETS[k] and Cv.is_connected()
        St = stallings(basis)
        assert St.complete and St.n == Cv.n and stallings_rank(St) == len(basis) == Cv.rank == schreier_rank(Cv.n), k
        assert St.canonical() == Cv.canonical(), k                        # 摺疊出來的覆疊＝圖上讀出的覆疊
        sch = Cv.schreier_basis()
        assert len(sch) == len(basis) and all(Cv.closes(w) for w in sch)
        assert stallings(sch).canonical() == Cv.canonical()               # Schreier 基生成同一個子群
        assert (k in BOOK_NORMAL) == Cv.is_normal() == (len(Cv.centralizer()) == Cv.n), k
        assert len(Cv.deck_group()) == len(Cv.centralizer())
        if Cv.is_normal():
            assert len(Cv.monodromy()) == Cv.n                            # 正規 ⇒ 單值群正則作用
    assert BOOK_COVERS[3].canonical(1) == BOOK_COVERS[4].canonical() and BOOK_COVERS[3].canonical() != BOOK_COVERS[4].canonical()
    for w in book_basis(4):                                                # H₄ = b⁻¹H₃b
        assert BOOK_COVERS[3].closes(mul("b", w, "B"))
    assert BOOK_COVERS[5].canonical() != BOOK_COVERS[6].canonical()
    assert {BOOK_COVERS[5].canonical(v) for v in range(3)}.isdisjoint({BOOK_COVERS[6].canonical(v) for v in range(3)})
    assert group_type(BOOK_COVERS[7].deck_group()) == "Z4" == group_type(BOOK_COVERS[7].centralizer())
    assert group_type(BOOK_COVERS[8].deck_group()) == "Z2xZ2" == group_type(BOOK_COVERS[8].centralizer())
    for k in (10, 11, 12, 13, 14):
        step, b0 = infinite_cover(k)
        for w in book_basis(k, 3):
            assert closes_inf(step, b0, w), (k, w)
        assert normal_in_window(step, b0) == (k in BOOK_NORMAL), k
    for k in (12, 13, 14):
        St = stallings(book_basis(k))
        assert not St.complete and stallings_rank(St) == len(book_basis(k))
        assert not closes_inf(*infinite_cover(k), "b") and not closes_inf(*infinite_cover(k), "bb")   # 無限指數：b^k 都不閉合
    # (10)、(11)：用「b 那條線」當樹的 Schreier 生成元就是書上的基
    for k in (10, 11):
        assert set(line_schreier(k, range(-4, 6) if k == 10 else range(-2, 3))) == set(book_basis(k, 2)), k
        step, b0 = infinite_cover(k)
        assert all(closes_inf(step, b0, w) for w in ball_schreier(step, b0, 6))
    # 有基點／無基點的連通 n 葉覆疊：暴力 vs Hall 遞迴、canonical 去重 vs 共軛軌道
    for n, (pt, up) in ((1, (1, 1)), (2, (3, 3)), (3, (13, 7))):
        c = count_covers(n)
        assert c["pointed"] == pt == hall_count(n) and c["unpointed"] == up == c["conj_orbits"], (n, c)
        assert c["pairs"] == pt * math.factorial(n - 1)
    for n in range(1, 4):
        for a, b in transitive_pairs(n)[:20]:
            assert len(Cover({"a": a, "b": b}).schreier_basis()) == schreier_rank(n)
    assert hall_count(4) == 71
    for n, (up, pt) in ((2, (3, 3)), (3, (7, 13))):
        reps = cover_representatives(n)
        assert len(reps) == up and sum(k for _, k in reps) == pt and all(C.is_connected() for C, _ in reps)
    cc = circle_covers(3)
    assert [p for p, _ in cc] == [(3,), (2, 1), (1, 1, 1)] and [c for _, c in cc] == [1, 2, 3]
    # 3 個生成元：指數 2 子群秩 1 + 2·2 = 5
    C3 = Cover({"a": [1, 0], "b": [0, 1], "c": [1, 0]})
    assert len(C3.schreier_basis()) == schreier_rank(2, 3) == 5

    # ---------- 萬有覆疊的樹 ----------
    cnt = tree_counts(5)
    assert cnt == [4 * 3 ** (n - 1) for n in range(1, 6)]
    T = fractal_tree(4)
    assert len({tuple(np.round(p, 12)) for p in T["pos"].values()}) == len(T["pos"])   # 頂點不重合
    segs = [(T["pos"][u], T["pos"][v]) for u, v, _, _ in T["edges"]]
    assert segments_cross(segs) == 0
    assert all(abs(x) < 1 and abs(y) < 1 for x, y in T["pos"].values())
    for u, v, lab, k in T["edges"]:
        L = math.dist(T["pos"][u], T["pos"][v])
        assert abs(L - (2 / 3) * (1 / 3) ** (k - 1)) < 1e-12
        assert (lab == "a") == (abs(T["pos"][u][1] - T["pos"][v][1]) < 1e-12)
    for lam in (0.2, 0.45):
        T2 = fractal_tree(3, lam)
        assert segments_cross([(T2["pos"][u], T2["pos"][v]) for u, v, _, _ in T2["edges"]]) == 0
    for m, n in ((2, 3), (3, 4), (2, 2)):
        assert bipartite_tree(m, n, 5)["layers"] == bipartite_layers_formula(m, n, 5)
    # F₂' 的覆疊：書的基＝格子上的 Schreier 生成元；都在交換子群裡
    cb, ls = commutator_basis(2, 2), lattice_schreier(2, 2)
    assert cb == ls and all(exp_sum(w, "a") == 0 == exp_sum(w, "b") for w in cb)
    step, b0 = lattice_cover(3)
    assert all(closes_inf(step, b0, w) for w in cb)
    assert len(stallings(cb[:6]).perms["a"]) > 0 and stallings_rank(stallings(cb)) == len(cb)   # 這些字自由獨立

    # ---------- 1.B ----------
    for _ in range(30):
        v = rng.normal(size=5)
        x = np.concatenate([v / np.linalg.norm(v), [0.0]])
        m1, m2 = sinf_min_norm(x, 801), sinf_lower_bound(x)
        assert m1 > 0.3 and m1 >= m2 - 1e-9
        assert np.allclose(sinf_contract(x, 0), x) and np.allclose(sinf_contract(x, 2), np.eye(6)[0])
    for m in (2, 3):
        for n in range(1, 4):
            sims = bar_simplices(m, n)
            assert len(sims) == m ** n == eg_simplices_count(m, n)
            for sm in sims:
                assert bar_boundary(bar_boundary({sm: 1}, m), m) == {}
    for w in ("", "a", "ab", "bab", "aB"):
        pass
    assert bs_affine("baBAA") == (1, 0) and bs_affine("baB") == bs_affine("aa")
    assert bs_affine("ab") != bs_affine("ba")
    assert graph_of_groups_degree([1, 2]) == 3
    assert cover_chi(5, 2 - 2 * 3) == 2 - 2 * 11 == -20
    for m in range(1, 5):
        for n in range(1, 5):
            assert cover_chi(n, 2 - 2 * (m + 1)) == 2 - 2 * (m * n + 1)
    for n in range(1, 6):                                                  # n 葉覆疊圖：V = n、E = 2n、秩 1 + n
        assert 1 - cover_chi(n, -1) == schreier_rank(n)
    # Klein 瓶：格子對稱（x, y）↦ ((−1)^n x + m, y + n)，平移子群指數 2
    def kmul(g, h):
        return ((-1) ** g[1] * h[0] + g[0], g[1] + h[1])
    gs = [(m_, n_) for m_ in range(-2, 3) for n_ in range(-2, 3)]
    assert all(kmul((0, 1), (0, 1)) == (0, 2) for _ in [0]) and kmul((1, 1), (1, 1)) == (0, 2)
    assert {n_ % 2 for _, n_ in gs} == {0, 1}

    S = screen_numbers()
    assert S["A101"]["B_n 對 A 的環繞數 n = -1..3"] == {-1: -1, 0: 0, 1: 1, 2: 2, 3: 3}
    assert S["A101"]["Borromean 兩兩環繞數"] == (0, 0, 0) and S["A101"]["拉開的 A、B 時 C 的字"] == "abAB"
    assert S["A103"]["ω_3 提升終點"] == 3 and S["A103"]["ω_2·ω_-1 提升終點"] == 1 and S["A103"]["隨手迴圈的繞數"] == 2
    assert S["A104"]["r 與繞數"] == {2.5: 3, 1.0: 2, 0.5: 0}
    assert S["A107"]["乘積"][2] == "b^{4}a^{5}b^{2}ab^{-1}ab^{3}" and S["A107"]["反元素"][1] == "b^{4}a^{3}b^{-2}a^{-1}"
    assert S["A108"]["立方體 V, E, 樹邊, 秩"] == (8, 12, 7, 5)
    assert S["A112"]["樹第 n 層新頂點數 n=1..4"] == (4, 12, 36, 108)
    assert S["A113"]["連通 2、3 葉覆疊（無基點）"] == (3, 7) and S["A113"]["連通 2、3 葉覆疊（有基點）"] == (3, 13)
    assert S["A114"]["deck 群"]["(7)"] == "Z4" and S["A114"]["deck 群"]["(8)"] == "Z2xZ2"
    assert S["A115"]["指數 3 子群的秩"] == 4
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
    print(f"at_pi1：繞數（展開＝積分＝根數）、提升、Brouwer 射線（公式＝二分法）、Borsuk–Ulam（閉式＝格點）、環繞數（Gauss 積分＝交叉點）、"
          f"Borromean 與 aba⁻¹b⁻¹、環面紐結交叉數、道路積與 V 形同倫、自由群（約化＝Sanov 矩陣）、ℤ₂*ℤ₂、交換化（Smith＝Hom 計數）、"
          f"Todd–Coxeter＝矩陣群、p. 58 的 14 個覆疊（置換＝Stallings 摺疊、Schreier 基、正規、deck 群）、覆疊計數（暴力＝Hall）、"
          f"萬有覆疊的樹、F₂' 的基、S^∞ 收縮、bar 複形 ∂²=0、BS(1,2) "
          f"全部驗證通過（{time.time() - t0:.1f} 秒）")
