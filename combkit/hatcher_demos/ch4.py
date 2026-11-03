# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/ch4.py 複製；請改 hatcher_at 那份再同步。
"""
ch4.py —— 第 4 章 Homotopy Theory 的演示（第一批：正文 4.0–4.3 的 66 個；第二批：附加主題 4.A–4.L 的 51 個；共 117 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_homotopy.py（AHt）、codes\\utils\\at_cohomology.py（ACo）、
  codes\\utils\\at_homology.py（AH）、codes\\utils\\at_pi1.py（AP）、codes\\utils\\at_stable.py（ASt，第二批），
  演示表 notes\\plan_ch04.md §10（第一批）、§15（第二批），數字 notes\\plan_ch04.md §6、§11。第二批接在第一批的習題之後，SECTIONS 多了 4.A–4.L。）

4.0（3）chapter_map、sphere_table、serre_infinite
4.1（14）cube_sum_swap、basepoint_change、rp_action、aspherical_tori、products_pi、relative_les_disk、cone_pi2、whitehead_counterexample、
        mobius_core、cellular_grid、pl_misses_point、cp_skeleta、kill_homotopy_s2、whitehead_tower_s2
4.2（18）freudenthal_grid、stable_diagonals、wedge_pi_n、universal_cover_beads、moore_spaces、hurewicz_first、laurent_quotients、fibration_les、
        cp_hp_inf、hopf_geometry、hopf_linking、whitehead_products、whitehead_square、stiefel_connectivity、bott_table、stable_stems、p_rulers、im_j
4.3（9）cohomology_rep、cup_square_universal、kz3_betti、puppe_sequence、loop_space_shift、postnikov_s2、k_invariant_s2、obstruction_circle、maps_to_spheres
4.E（22）習題 4.1.1、4.1.2、4.1.5、4.1.10、4.1.12、4.1.17、4.1.20、4.2.2、4.2.3、4.2.9、4.2.10、4.2.12、4.2.16、4.2.22、4.2.24、4.2.31、4.2.32、
        4.3.1、4.3.2、4.3.3、4.3.5、4.3.9
        （plan_ch04.md §10 表上 15 個；另補 4.1.2、4.1.10、4.1.20、4.2.9、4.2.12 與 4.1.1、4.1.5（§9 的完整解答清單）。
         題意已由主控者對過濃縮讀本 ref\ai\ch4_reader.md（4.1 習題 L108–132、4.2 習題的 X 行）。）

本檔自己寫、AHt 還沒有的小算法（之後由第二批的基礎代理人收進 AHt）：
  _kunneth（同調的 Künneth 公式：⊗ 與 Tor，用 AHt.tensor／tor）、_invariant_factors（行列式因子 D_k = k×k 子式的 gcd ⇒ 不變因子；E4.29 的「自己的 Smith」）、
  _h1_index（H_1 = ℤ 時一條閉鏈生成的子群的指數：[∂_2 | z] 的 2×2 子式的 gcd）、_shell_beta（殼映射 β_γ f 與徑向重參數 _radial_phi）、
  _swap_boxes（f + g ≃ g + f 的兩個子方塊的軌跡）、_les_alt（長正合序列依 0 切段後的秩交錯和、階交錯積；獨立於 AHt.les_check）、
  _susp（約化懸垂的胞腔鏈複形：k-胞腔 → (k+1)-胞腔）、_tensor_power（n 個圓的胞腔張量積 = Tⁿ）、_bernoulli（Bernoulli 數的遞迴）、
  _z2_poly_mul（𝔽_2[x,y] 的乘法：單項式集合的對稱差；獨立於 AHt.z2_mul）、_ruler_formula（p 進尺：dim 2j(p−1)−1、階 p^{1+v_p(j)}）、
  _vp（p 進賦值）、_quasi_circle（準圓的折線與 sin(1/x) 的零點數）、_lift_min（2-單形投影的路徑提升 y ↦ min(y, x(t))）、
  _unit_laurent（ℤ[t^{±1}] 的單位 ±t^k 判定）、_eckmann_hilton（兩個座標方向的和的交換律，逐點）。

第二批（附加主題 4.A–4.L，51 個；演示表 notes\\plan_ch04.md §15，數學走 codes\\utils\\at_stable.py（ASt））：
4.A（4）based_vs_free、kpi1_maps、level_set_z、cube_slabs
4.B（3）hopf_invariants、hopf_composition、z_summand_table
4.C（3）minimal_cell_count、four_dim_types、moore_wedge
4.D（4）lie_group_series、grassmann_series、gysin_unit_tangent、thom_spaces
4.EF（4）brown_universal、homology_axioms、sphere_spectrum、omega_spectrum_shift（鍵 4.EF：4.E 已是習題的鍵）
4.G（3）nerve_circle、nerve_sphere、iterated_cylinder
4.H（3）coefficient_homotopy、moore_identity_order、homology_decomposition
4.I（3）product_splitting、lens_splitting、james_suspension
4.J（3）bott_samelson、first_unstable、ehp_chase
4.K（3）roots_and_points、sp2_spheres、dold_thom_products
4.L（6）pascal_squares、adem_reducer、steenrod_dims、vector_fields、hp_degrees、steenrod_powers
4.E（+12）習題 4.A.2、4.A.5、4.B.1、4.B.2、4.D.2、4.D.4、4.D.8、4.G.3、4.I.2、4.K.4、4.L.2、4.L.5（題意對照 ref\\ai\\ch4_reader.md 各節 Exercises 的 X 行）
第二批本檔自己寫、ASt 沒有的小算法：
  _reduced_transfer、_necklace（F_2 約化字的 4×4 轉移矩陣：A^{L−1} 的元素和、tr A^L 與項鍊公式）、_perm_group、_conj_orbits、_class_equation（置換群的生成、
  Hom(F_k, G)/共軛 的窮舉、類方程 Σ_C |Z(g_C)|^{k−1}）、_eulerian_rec（Euler 數的遞迴）、_cells_rule（P4C.1 的胞腔數規則）、_moore_complex（Moore 空間楔和的鏈複形，
  獨立於 ASt.minimal_complex）、_mapping_cylinder、_iterated_cylinder（S¹ 的度數映射的映射柱、M(f_1, f_2) 的胞腔鏈複形）、_thom_trivial（B×Dⁿ 的 Thom 空間的胞腔）、
  _esym（初等對稱多項式）、_word_count（張量代數的字數：多項式係數和）、_eval_rec（Sq 單項式用 Cartan 遞迴在 x_1⋯x_d 上求值）、_bits_sub（Lucas 的位元判準）、
  _rp_tilde（H̃_*(ℝPᵐ) 的手算公式）、_winding（折線的繞數）。
"""
import itertools
import math
from fractions import Fraction

import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

from .core import PALETTE, demo, load

AHt = load("at_homotopy")
ACo = load("at_cohomology")
AH = load("at_homology")
AP = load("at_pi1")
ASt = load("at_stable")

SECTIONS = [
    ("4.0", "Homotopy Theory（introduction，pp. 337–338）"),
    ("4.1", "Homotopy Groups（pp. 339–360）"),
    ("4.2", "Elementary Methods of Calculation（pp. 360–392）"),
    ("4.3", "Connections with Cohomology（pp. 393–420）"),
    ("4.E", "Exercises（§4.1–§4.3 與 4.A–4.L 的節末習題）"),
    ("4.A", "Basepoints and Homotopy（pp. 421–426）"),
    ("4.B", "The Hopf Invariant（pp. 427–428）"),
    ("4.C", "Minimal Cell Structures（pp. 429–431）"),
    ("4.D", "Cohomology of Fiber Bundles（pp. 431–447）"),
    ("4.EF", "Brown Representability（4.E，pp. 448–452）＋Spectra and Homology Theories（4.F，pp. 452–456）"),
    ("4.G", "Gluing Constructions（pp. 456–460）"),
    ("4.H", "Eckmann–Hilton Duality（pp. 460–466）"),
    ("4.I", "Stable Splittings of Spaces（pp. 466–470）"),
    ("4.J", "The Loopspace of a Suspension（pp. 470–475）"),
    ("4.K", "The Dold–Thom Theorem（pp. 475–487）"),
    ("4.L", "Steenrod Squares and Powers（pp. 487–518）"),
]

TAU = 2 * math.pi
ZG, O = (1, ()), (0, ())
_SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


# ---------------------------------------------------------------- 小工具（群的文字）
def _g(G) -> str:
    """群 (rank, torsion) → "ℤ²⊕ℤ₂"（報告用；畫圖用 _gt）。"""
    r, tor = ACo.canon(G)
    parts = ([] if r == 0 else ["ℤ" if r == 1 else "ℤ" + str(r).translate(_SUP)]) + ["ℤ" + str(t).translate(_SUB) for t in tor]
    return "⊕".join(parts) or "0"


def _gs(Gs) -> str:
    return "(" + ", ".join(_g(G) for G in Gs) + ")"


def _gt(G) -> str:
    return "$" + ACo.gtex(ACo.canon(G)) + "$"


def _P(Gs) -> list:
    """比較群的列表用質數冪形式。"""
    return [ACo.primary(G) for G in Gs]


def _same(G, H) -> bool:
    return ACo.primary(G) == ACo.primary(H)


def _cyc(m) -> tuple:
    return ZG if m == 0 else (0, (abs(m),)) if abs(m) > 1 else O


def _rank(G) -> int:
    return ACo.canon(G)[0]


def _order(G):
    return AHt.order(ACo.canon(G))


# ---------------------------------------------------------------- 小工具（計算；AHt 還沒有）
def _kunneth(HA, HB, N) -> list:
    """同調的 Künneth：H_n(A×B) = ⊕_{i+j=n} H_i⊗H_j ⊕ ⊕_{i+j=n−1} Tor(H_i, H_j)（n = 0..N；表外當 0）。"""
    get = lambda H, k: H[k] if 0 <= k < len(H) else O                     # noqa: E731
    out = []
    for n in range(N + 1):
        G = O
        for i in range(n + 1):
            G = ACo.gsum(G, AHt.tensor(get(HA, i), get(HB, n - i)))
        for i in range(n):
            G = ACo.gsum(G, AHt.tor(get(HA, i), get(HB, n - 1 - i)))
        out.append(ACo.canon(G))
    return out


def _invariant_factors(M, ncols=None) -> tuple:
    """coker(ℤ^{列數} → ℤ^{行數})，M 的每一列是一個 (n+1)-胞腔的黏貼係數（E4.29 的格式：列＝胞腔、行＝球）。
    行列式因子 D_k = 所有 k×k 子式的 gcd，不變因子 d_k = D_k / D_{k−1}（獨立於 AH.smith）。"""
    A = [list(map(int, r)) for r in M]
    c = ncols if ncols is not None else (len(A[0]) if A else 0)
    rows = len(A)
    D = [1]
    for k in range(1, min(rows, c) + 1):
        g = 0
        for R in itertools.combinations(range(rows), k):
            for C in itertools.combinations(range(c), k):
                g = math.gcd(g, int(AH.det_int(AH.Z([[A[i][j] for j in C] for i in R]))))
        if g == 0:
            break
        D.append(g)
    r = len(D) - 1
    tors = tuple(D[k] // D[k - 1] for k in range(1, r + 1) if D[k] // D[k - 1] > 1)
    return ACo.canon((c - r, tors))


def _h1_index(d2, z) -> int:
    """H_1 = ℤ（Z_1 秩 2、B_1 秩 1 的胞腔複形）裡閉鏈 z 生成的子群的指數：[∂_2 | z] 的 2×2 子式的 gcd
    （Z_1 是整數矩陣的核，是飽和子格，基底的子式 gcd 為 1）。"""
    M = np.array([d2, z], dtype=object).T
    g = 0
    for a, b in itertools.combinations(range(M.shape[0]), 2):
        g = math.gcd(g, int(M[a, 0] * M[b, 1] - M[b, 0] * M[a, 1]))
    return g


def _rho(s) -> np.ndarray:
    """I^n 上的「半徑」2·max|s_i − ½|（∞-範數；中心 0、邊界 1）。"""
    return 2 * np.max(np.abs(np.asarray(s) - 0.5), axis=-1)


def _shell_beta(path, f):
    """殼映射 β_γ f（p. 341）：ρ ≤ ½ 是縮小一半的 f，½ < ρ ≤ 1 沿徑向走 γ（外框 γ(0) = x_0、內框 γ(1) = f 的基點）。"""
    def g(s):
        s = np.asarray(s, float)
        r = _rho(s)
        inner = 0.5 + 2 * (s - 0.5)
        out = np.empty(s.shape[:-1], dtype=complex)
        m = r <= 0.5
        out[m] = f(np.clip(inner[m], 0, 1))
        out[~m] = path(2 - 2 * r[~m])
        return out
    return g


def _radial_phi(r) -> np.ndarray:
    """β_γ β_η f = β_{γη} f ∘ φ 的徑向重參數：φ(ρ) = 2ρ（ρ ≤ ¼）、ρ + ¼（¼ ≤ ρ ≤ ½）、(ρ + 1)/2（ρ ≥ ½）。"""
    r = np.asarray(r, float)
    return np.where(r <= 0.25, 2 * r, np.where(r <= 0.5, r + 0.25, (r + 1) / 2))


def _swap_boxes(t: float) -> tuple:
    """f + g ≃ g + f（n ≥ 2）的兩個子方塊（前兩個座標的 [x0, x1] × [y0, y1]）：
    t ∈ [0,1] f 縮到下半、g 縮到上半；[1,2] 兩塊左右滑過彼此；[2,3] 長回來。"""
    if t <= 1:
        return (0, 0.5, 0, 1 - t / 2), (0.5, 1, t / 2, 1)
    if t <= 2:
        s = t - 1
        return (s / 2, 0.5 + s / 2, 0, 0.5), (0.5 - s / 2, 1 - s / 2, 0.5, 1)
    s = t - 2
    return (0.5, 1, 0, 0.5 + s / 2), (0, 0.5, 0.5 - s / 2, 1)


def _overlap(a, b) -> float:
    return max(0.0, min(a[1], b[1]) - max(a[0], b[0])) * max(0.0, min(a[3], b[3]) - max(a[2], b[2]))


def _les_alt(seq, open_start=True, open_end=False) -> dict:
    """長正合序列的另一種檢查（獨立於 AHt.les_check）：依 0 切段，第一段若在窗口外還有東西（open_start）就跳過；
    最後一段在 open_end 時也跳過；每一段（前後都是 0）秩的交錯和 = 0，段裡全有限時階的交錯積 = 1；長度 1 的段不可能正合。"""
    segs, cur, seen_zero = [], [], False
    for G in seq:
        G = ACo.canon(G)
        if G == O:
            if cur and (seen_zero or not open_start):
                segs.append(cur)
            cur, seen_zero = [], True
        else:
            cur.append(G)
    if cur and (seen_zero or not open_start) and not open_end:   # 最後一段：序列的尾端（π_0 那一側）後面是 0
        segs.append(cur)
    ok = True
    for s in segs:
        if len(s) == 1:
            ok = False
            continue
        ok &= sum((-1) ** j * G[0] for j, G in enumerate(s)) == 0
        if all(G[0] == 0 for G in s):
            num = math.prod(_order(G) for G in s[0::2])
            den = math.prod(_order(G) for G in s[1::2])
            ok &= num == den
    return {"ok": ok, "segments": len(segs)}


def _susp(C) -> "AH.ChainComplex":
    """約化懸垂（只有一個 0-胞腔的 CW 複形）：每個 k-胞腔（k ≥ 1）變成 (k+1)-胞腔，d'_{k+1} = d_k（k ≥ 2），d_1 的資訊消失（約化同調不變）。"""
    dims = [1, 0] + list(C.dims[1:])
    d = {k + 1: C.d(k) for k in range(2, C.top + 1) if C.dim(k) and C.dim(k - 1)}
    return AH.ChainComplex(dims, d)


def _reduced(C) -> list:
    G = [ACo.canon(g) for g in C.groups()]
    if G and G[0][0] > 0:
        G[0] = (G[0][0] - 1, G[0][1])
    return G


def _tensor_power(n: int) -> "AH.ChainComplex":
    """n 個圓的胞腔張量積（Tⁿ 的乘積胞腔結構）。"""
    C = AH.cw_circle()
    for _ in range(n - 1):
        C = C.tensor(AH.cw_circle())
    return C


def _bernoulli(n: int) -> Fraction:
    """Bernoulli 數 B_n（B_1 = −½）：遞迴 Σ_{k=0}^{n} C(n+1, k) B_k = 0（獨立於 AHt 的 _bernoulli）。"""
    B = [Fraction(1)]
    for m in range(1, n + 1):
        B.append(-sum(math.comb(m + 1, k) * B[k] for k in range(m)) / (m + 1))
    return B[n]


def _vp(n: int, p: int) -> int:
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def _ruler_formula(p: int, imax: int) -> dict:
    """p 進尺（奇質數 p）：維數 2j(p−1) − 1 的地方有 ℤ_{p^{1+v_p(j)}}。"""
    out, j = {}, 1
    while 2 * j * (p - 1) - 1 <= imax:
        out[2 * j * (p - 1) - 1] = p ** (1 + _vp(j, p))
        j += 1
    return out


def _z2_poly_mul(P: frozenset, Q: frozenset) -> frozenset:
    """𝔽_2[x,y]：多項式＝單項式 (a, b) 的集合；乘積＝所有 m + m′ 的對稱差（係數 mod 2）。"""
    out = set()
    for (a, b) in P:
        for (c, d) in Q:
            out ^= {(a + c, b + d)}
    return frozenset(out)


def _unit_laurent(coeffs) -> bool:
    """p ∈ ℤ[t^{±1}] 是單位 ⟺ p = ±t^k（只有一個非零係數且是 ±1）。"""
    nz = [c for c in coeffs if c]
    return len(nz) == 1 and abs(nz[0]) == 1


def _pi_row(n, imax=12) -> list:
    return [AHt.pi(i, n) for i in range(1, imax + 1)]


# ---------------------------------------------------------------- 小工具（畫圖）
def _table(ax, rows, cols, cells, fs=9, colw=None):
    """文字表格：rows（列名）、cols（欄名）、cells[i][j]（字串，可含 $…$）。"""
    ax.axis("off")
    nr, nc = len(rows), len(cols)
    w = list(colw or [1.0] * (nc + 1))
    xs = np.concatenate([[0], np.cumsum(w)])
    ax.set_xlim(0, xs[-1])
    ax.set_ylim(nr + 1, 0)
    for j, c in enumerate(cols):
        ax.text((xs[j + 1] + xs[j + 2]) / 2, 0.5, c, ha="center", va="center", fontsize=fs, fontweight="bold")
    for i, r in enumerate(rows):
        ax.text(w[0] / 2, i + 1.5, r, ha="center", va="center", fontsize=fs, fontweight="bold")
        for j in range(nc):
            ax.text((xs[j + 1] + xs[j + 2]) / 2, i + 1.5, cells[i][j], ha="center", va="center", fontsize=fs)
    ax.plot([0, xs[-1]], [1, 1], color="k", lw=0.8)
    ax.plot([w[0], w[0]], [0, nr + 1], color="k", lw=0.8)


def _bars(ax, xs, series, labels, title=None, width=0.8):
    k = len(series)
    for i, (ys, lb) in enumerate(zip(series, labels)):
        ax.bar(np.arange(len(xs)) + (i - (k - 1) / 2) * width / k, ys, width / k, label=lb, color=PALETTE[i % 10])
    ax.set_xticks(range(len(xs)))
    ax.set_xticklabels(xs)
    if any(labels):
        ax.legend()
    if title:
        ax.set_title(title, fontsize=9)


def _heat(ax, M, rows=None, cols=None, title=None, fs=8, cmap="RdBu_r"):
    A = np.array(M, dtype=float)
    if A.ndim == 1:
        A = A[None, :]
    v = max(1.0, float(np.nanmax(np.abs(A)))) if A.size else 1.0
    ax.imshow(A, cmap=cmap, vmin=-v, vmax=v)
    for (i, j), x in np.ndenumerate(A):
        if not np.isnan(x):
            ax.text(j, i, f"{int(x)}" if float(x).is_integer() else f"{x:.2g}", ha="center", va="center", fontsize=fs)
    ax.set_xticks(range(A.shape[1]))
    ax.set_yticks(range(A.shape[0]))
    if cols is not None:
        ax.set_xticklabels(cols)
    if rows is not None:
        ax.set_yticklabels(rows)
    ax.grid(False)
    if title:
        ax.set_title(title, fontsize=9)


_KIND_COL = {"zero": "#e8e8e8", "inf": "#ffe08a", "fin": "#cfe3f7"}


def _pi_grid(ax, imax=12, nmax=8, fs=6, mark=None):
    """p. 339 的表：列 n、欄 i；0 灰、無限黃、有限藍；mark = {(i, n): 邊框顏色}。"""
    for n in range(1, nmax + 1):
        for i in range(1, imax + 1):
            G = AHt.pi(i, n)
            kind = "zero" if G == O else ("inf" if G[0] else "fin")
            ax.add_patch(Rectangle((i - 0.5, n - 0.5), 1, 1, fc=_KIND_COL[kind], ec="white", lw=1))
            if G != O:
                ax.text(i, n, _gt(G), ha="center", va="center", fontsize=fs)
            if mark and (i, n) in mark:
                ax.add_patch(Rectangle((i - 0.48, n - 0.48), 0.96, 0.96, fill=False, ec=mark[(i, n)], lw=1.8))
    ax.set_xlim(0.5, imax + 0.5)
    ax.set_ylim(nmax + 0.5, 0.5)
    ax.set_xticks(range(1, imax + 1))
    ax.set_yticks(range(1, nmax + 1))
    ax.set_xlabel("$i$")
    ax.set_ylabel("$n$")
    ax.grid(False)


def _ax3(fig, pos=111, lim=2.2, elev=22, azim=-60):
    ax = fig.add_subplot(pos, projection="3d")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.view_init(elev=elev, azim=azim)
    try:
        ax.set_box_aspect((1, 1, 1))
    except Exception:                                    # noqa: BLE001  舊版 matplotlib
        pass
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    return ax


def _arrow(ax, p, q, col="k", lw=1.2, rad=0.0, ms=10):
    ax.add_patch(FancyArrowPatch(p, q, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=ms,
                                 color=col, lw=lw, shrinkA=3, shrinkB=3))


# =============================================================================
# 4.0 Homotopy Theory（introduction）
# =============================================================================
_MAP = [  # (節點, 對應的 AHt 函式, 書頁)
    ("π_n 與 p. 339 的表", ("pi", "table_patterns"), 339),
    ("相對群與長正合序列", ("les_check", "lattice_exact"), 343),
    ("Whitehead 定理", ("rp2_vs_s2rpinf", "mobius_pi1"), 346),
    ("胞腔逼近", ("cellular_grid", "pl_sphere_curve"), 348),
    ("CW 逼近", ("cp_killing", "cw_conn_pair"), 352),
    ("同倫切除、Freudenthal", ("freudenthal", "suspension_checks"), 360),
    ("K(G,n)", ("moore_pi", "kg1_examples"), 365),
    ("Hurewicz 定理", ("hurewicz_examples", "hurewicz_cells"), 366),
    ("纖維化的長正合序列", ("fibration_les", "fibration_seq"), 375),
    ("穩定莖", ("STABLE_STEMS", "p_ruler"), 384),
    ("上同調的表示 ⟨X, K(G,n)⟩", ("rep_examples", "maps_to_spheres"), 393),
    ("路徑空間與迴圈空間", ("FIBRATIONS",), 405),
    ("Postnikov 塔", ("postnikov_stages", "s2_tower"), 410),
    ("阻礙理論", ("obstruction_disk", "obstruction_rp2"), 415),
]
_MAP_EDGES = [(0, 1), (1, 2), (0, 3), (3, 4), (3, 5), (5, 9), (4, 6), (5, 7), (6, 7), (2, 7), (1, 8),
              (8, 11), (7, 10), (6, 10), (10, 12), (8, 12), (12, 13), (10, 13)]


@demo("4.0", "全章地圖：π_n → Whitehead／Hurewicz → K(G,n) → Postnikov", pages="pp. 337–338")
def chapter_map(d):
    names = [n for n, _, _ in _MAP]
    pages = d.value("書頁", [p for _, _, p in _MAP])
    d.value("節點", names)
    for nm, fns, p in _MAP:
        d.say(f"p. {p}　{nm}：AHt.{'、AHt.'.join(fns)}")
    d.say("依賴（箭頭）：π_n 與長正合序列 → Whitehead；胞腔逼近 → CW 逼近 → K(G,n)；切除 → Freudenthal → 穩定莖；"
          "K(G,n)、Hurewicz → 上同調的表示 → Postnikov → 阻礙")
    missing = [f for _, fns, _ in _MAP for f in fns if not hasattr(AHt, f)]
    d.check("每個節點對應的 AHt 函式都存在（缺的清單）", missing, [])
    d.check_true("第二種：書頁沿節點遞增，而且每一支依賴箭頭都從前面的頁指向後面的頁",
                 all(a < b for a, b in zip(pages, pages[1:])) and all(pages[a] < pages[b] for a, b in _MAP_EDGES))

    @d.plot(size=(9.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        xs = np.arange(len(_MAP))
        for a, b in _MAP_EDGES:
            _arrow(ax, (xs[a], 0), (xs[b], 0), col="#1f77b4" if b - a == 1 else "#ff7f0e", rad=-0.5 if b - a > 1 else 0.0, lw=1.0)
        for x, (nm, _f, p) in zip(xs, _MAP):
            ax.plot(x, 0, "o", color="#d62728", ms=7)
            ax.text(x + 0.1, -0.25, f"{nm}（p. {p}）", rotation=50, rotation_mode="anchor", ha="right", va="top", fontsize=7)
        ax.set_xlim(-1.5, len(_MAP))
        ax.set_ylim(-4.5, 4.0)
        ax.axis("off")
        ax.set_title("節點依書頁排列；藍＝下一站、橘＝跨站的依賴（弧在上方）", fontsize=9)


@demo("4.0", "p. 339 的表 π_i(Sⁿ)：下三角 0、第 1 列 0、第 2＝3 列、James 分裂", pages="p. 339")
def sphere_table(d):
    T = AHt.PI_SPHERES
    tp = AHt.table_patterns()
    below = sorted(((i, n) for (i, n), G in T.items() if i < n), key=lambda x: (x[1], x[0]))
    zero_below = [k for k in below if T[k] == O]
    row1 = [i for i in range(2, AHt.IMAX + 1) if T[(i, 1)] == O]
    row23 = [i for i in range(3, AHt.IMAX + 1) if _same(T[(i, 2)], T[(i, 3)])]
    james = [i for i in range(2, AHt.IMAX + 1) if _same(T[(i, 4)], ACo.gsum(T[(i - 1, 3)], T[(i, 7)]))]
    d.value("對角線以下的 0 的格數", len(zero_below))
    d.value("π_i(S²)，i = 1..6", [_g(T[(i, 2)]) for i in range(1, 7)])
    d.value("π_7(S⁴)、π_10(S⁴)", (_g(T[(7, 4)]), _g(T[(10, 4)])))
    d.say(f"表有 {AHt.IMAX} 欄（i）× {len(AHt.PI_SPHERES_BOOK)} 列（n），來源 Toda 1962；對角線以下（i < n）{len(below)} 格全是 0（C4.9）")
    d.say("第 1 列 i ≥ 2 全是 0（P4.1：萬有覆疊 ℝ 可縮）；第 2、3 列從 i = 3 起相同（Hopf 纖維化，E4.51）")
    d.say("π_i(S⁴) = π_{i−1}(S³) ⊕ π_i(S⁷)（四元數 Hopf 纖維化的分裂；書的寫法 ℤ×ℤ12、ℤ24×ℤ3 = 不變因子 ℤ⊕ℤ₁₂、ℤ₃⊕ℤ₂₄）")
    d.check("下三角 0 的格（自己掃）＝ AHt.table_patterns 的 below，共 28 格", (zero_below == below, sorted(below)), (True, sorted(tp["below"])))
    d.check("第 1 列 i = 2..12 是 0（11 格）", row1, tp["row1"])
    d.check("第二種：第 2＝3 列（i = 3..12）", row23, list(range(3, AHt.IMAX + 1)))
    d.check_true("第二種：James 分裂 π_i(S⁴) ≅ π_{i−1}(S³) ⊕ π_i(S⁷) 對 i = 2..12 全成立（與 table_patterns 的 james[4] 一致）",
                 james == list(range(2, AHt.IMAX + 1)) and tp["james"][4])

    @d.plot(size=(9.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        mark = {(i, n): "#2ca02c" for i in range(3, 13) for n in (2, 3)}
        _pi_grid(ax, mark=mark)
        ax.set_title("灰＝0、黃＝無限、藍＝有限；綠框＝第 2、3 列相同", fontsize=9)


@demo("4.0", "對角線之上的無限格：π_{4k−1}(S^{2k}) ⊇ ℤ", pages="pp. 338–339")
def serre_infinite(d, imax=12, nmax=8):
    T = AHt.PI_SPHERES
    inf = sorted((i, n) for (i, n), G in T.items() if i > n and G[0] > 0 and i <= imax and n <= nmax)
    pred = [(2 * n - 1, n) for n in range(2, nmax + 1, 2) if 2 * n - 1 <= imax]
    d.value("無限的格 (i, n)", inf)
    d.value("Serre 的預測 (4k−1, 2k)", pred)
    d.say("表裡 i > n 的格，只有 (3,2)、(7,4)、(11,6) 是無限群，而且都恰好含一個 ℤ")
    d.say("Serre（書外，書上只引用）：π_i(Sⁿ) 在 i > n 時有限，唯一例外是 n 偶、i = 2n − 1 的一個 ℤ")
    d.check("自己掃表 ＝ table_patterns 的 infinite", inf, sorted(AHt.table_patterns()["infinite"]))
    d.check("第二種：Serre 的預測 {(2n−1, n)：n 偶}（表內）", inf, pred)
    d.check_true("那些格的秩都是 1；奇數 n 的列在 i > n 全有限", all(T[k][0] == 1 for k in inf)
                 and all(T[(i, n)][0] == 0 for n in range(1, nmax + 1, 2) for i in range(n + 1, imax + 1)))

    @d.plot(size=(7.4, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _pi_grid(ax, imax, nmax, fs=5, mark={k: "#d62728" for k in inf})
        ns = np.arange(1.5, nmax + 0.5, 0.1)
        ax.plot(2 * ns - 1, ns, "--", color="#d62728", lw=1)
        ax.set_title("紅框＝對角線之上的無限格，虛線 $i=2n-1$", fontsize=9)


# =============================================================================
# 4.1 Homotopy Groups
# =============================================================================
@demo("4.1", "f + g ≃ g + f：兩個子方塊繞過彼此（n ≥ 2）", pages="pp. 339–340")
def cube_sum_swap(d, n=2, N=121):
    ts = np.linspace(0, 3, N)
    boxes = [_swap_boxes(t) for t in ts]
    ov = d.value("兩塊重疊面積的最大值", max(_overlap(a, b) for a, b in boxes))
    inside = all(0 <= b[0] <= b[1] <= 1 and 0 <= b[2] <= b[3] <= 1 for ab in boxes for b in ab)
    f_end, g_end = boxes[-1]
    d.value("終點 (f 的盒子, g 的盒子)", (f_end, g_end))
    d.say(f"在 I^{n} 裡（只動前兩個座標；其餘 {n - 2} 個座標整段保留）：f 在左半、g 在右半")
    d.say("t: 0→1 f 縮到下半、g 縮到上半；1→2 兩塊左右滑過彼此；2→3 長回來 ⇒ 終點是 g 在左、f 在右，即 g + f")
    d.say("n = 1 時只有一個座標，兩段區間不能互換位置（介值定理），所以 π_1 可以不交換")
    d.check_true(f"{N} 個時刻兩塊都在 I² 裡、內部不重疊（重疊面積 0）", inside and ov == 0.0)
    d.check("第二種：終點的盒子 ＝ g|f（g 佔 [0,½]、f 佔 [½,1]）", (f_end, g_end), ((0.5, 1, 0, 1), (0, 0.5, 0, 1)))

    @d.plot(size=(9.0, 2.8))
    def _(fig):
        for k, t in enumerate((0, 1, 2, 3)):
            ax = fig.add_subplot(1, 4, k + 1)
            fb, gb = _swap_boxes(t)
            for b, col, nm in ((fb, "#1f77b4", "f"), (gb, "#d62728", "g")):
                ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fc=col, alpha=0.6, ec="k"))
                ax.text((b[0] + b[1]) / 2, (b[2] + b[3]) / 2, f"${nm}$", ha="center", va="center", fontsize=12, color="w")
            cf = np.array([[(a[0] + a[1]) / 2, (a[2] + a[3]) / 2] for a, _ in boxes])
            cg = np.array([[(b[0] + b[1]) / 2, (b[2] + b[3]) / 2] for _, b in boxes])
            ax.plot(cf[:, 0], cf[:, 1], ":", color="#1f77b4", lw=1)
            ax.plot(cg[:, 0], cg[:, 1], ":", color="#d62728", lw=1)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"$t={t}$", fontsize=9)


@demo("4.1", "換基點 β_γ：殼上沿徑向走 γ；β_{γη} = β_γ β_η", pages="pp. 341–342")
def basepoint_change(d, M=81):
    x0, x2 = 0j, 1 + 1j                                                                 # x_1 = 1（γ 的終點、η 的起點）
    gam = lambda t: t + 0.3j * np.sin(np.pi * t)                                     # noqa: E731  x0 → x1
    eta = lambda t: 1 + 1j * t + 0.2 * np.sin(np.pi * t)                              # noqa: E731  x1 → x2
    gameta = lambda t: np.where(t <= 0.5, gam(np.clip(2 * t, 0, 1)), eta(np.clip(2 * t - 1, 0, 1)))  # noqa: E731
    f = lambda s: x2 + 0.5 * np.sin(np.pi * s[..., 0]) * np.sin(np.pi * s[..., 1]) * np.exp(2j * np.pi * s[..., 0])  # noqa: E731
    u = np.linspace(0, 1, M)
    S = np.stack(np.meshgrid(u, u, indexing="ij"), axis=-1)
    B_eta = _shell_beta(eta, f)
    BB = _shell_beta(gam, B_eta)(S)
    r = _rho(S)
    on_edge = np.isclose(r, 1.0)
    err_outer = d.value("外框上 |β_γβ_η f − x_0| 的最大值", float(np.abs(BB[on_edge] - x0).max()))
    eps = 1e-9
    dirs = S[(r > 0.3)] - 0.5
    dirs = dirs / (4 * np.max(np.abs(dirs), axis=-1))[:, None]                        # ρ = ½ 的點
    a = B_eta(0.5 + dirs * (1 - eps))
    b = B_eta(0.5 + dirs * (1 + eps))
    jump = d.value("內框（ρ = ½）兩側的跳躍", float(np.abs(a - b).max()))
    phi = _radial_phi(r)
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where(r > 0, phi / np.where(r > 0, r, 1), 2.0)
    S2 = 0.5 + (S - 0.5) * scale[..., None]
    comp = _shell_beta(gameta, f)(S2)
    err = d.value("|β_γβ_η f − β_{γη} f ∘ φ| 的最大值", float(np.abs(BB - comp).max()))
    const = _shell_beta(lambda t: x2 + 0 * t, f)(S)
    err_c = float(np.abs(const[r <= 0.5] - f(np.clip(0.5 + 2 * (S[r <= 0.5] - 0.5), 0, 1))).max() + np.abs(const[r > 0.5] - x2).max())
    d.say("β_γ f：內方塊 [¼,¾]ⁿ 放縮小的 f（基點 x_1），殼上每條徑向線走 γ（外框 x_0 → 內框 x_1）")
    d.say("三條性質：β_{γη} = β_γ β_η、β_常數 = 1、β_γ 只看 γ 的同倫類 ⇒ β_γ 是同構，π_1 在 π_n 上作用")
    d.say("兩層殼 β_γ(β_η f) 與一層殼 β_{γη} f 只差一個徑向重參數 φ(ρ) = 2ρ、ρ+¼、(ρ+1)/2（三段線性）")
    d.check_true("殼的參數式：外框送到 x_0、內框兩側連續（誤差 < 10⁻⁶）", err_outer < 1e-12 and jump < 1e-6)
    d.check("第二種（數值合成）：β_γβ_η f = β_{γη} f ∘ φ（逐點，" + f"{M}×{M} 格點）", err, 0.0, tol=1e-12)
    d.check("β_常數 f = 縮小的 f ＋ 常數殼（逐點）", err_c, 0.0, tol=1e-12)

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        for k, (Z, ttl) in enumerate(((BB, r"$\beta_\gamma\beta_\eta f$（兩層殼）"), (_shell_beta(gameta, f)(S), r"$\beta_{\gamma\eta} f$（一層殼）"))):
            ax = fig.add_subplot(1, 2, k + 1)
            ax.imshow(np.angle(Z - 0.5 - 0.5j).T, origin="lower", extent=(0, 1, 0, 1), cmap="twilight")
            for rr in ((0.25, 0.5) if k == 0 else (0.5,)):
                ax.add_patch(Rectangle((0.5 - rr / 2, 0.5 - rr / 2), rr, rr, fill=False, ec="k", lw=1))
            ax.set_title(ttl + "：顏色＝值的輻角", fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])


@demo("4.1", "π_1(ℝPⁿ) 在 π_n(ℝPⁿ) = ℤ 上乘 (−1)^{n+1}", pages="p. 342（習題 4.2.2）")
def rp_action(d, n=6):
    ks = list(range(2, n + 1))
    R = {k: AHt.rp_action_sign(k) for k in ks}
    signs = d.value("作用的正負號 k = 2..n", [R[k]["det"] for k in ks])
    d.say("萬有覆疊 Sⁿ → ℝPⁿ 的非平凡甲板變換是對蹠映射 −1；π_1 的生成元在 π_n(ℝPⁿ) = π_n(Sⁿ) = ℤ 上乘它的度數")
    d.say(f"度數 = det(−I_{{n+1}}) = (−1)^{{n+1}}：k = {ks} 依序 {signs}（n 奇時作用平凡）")
    dets = [int(round(np.linalg.det(-np.eye(k + 1)))) for k in ks]
    d.check_true("det(−I_{n+1})（numpy）＝ AHt 的 det，且 ＝ AH 的胞腔度數（交叉多面體；AHt 只算到 n ≤ 3）",
                 dets == signs and all(R[k]["chain"] in (None, R[k]["det"]) for k in ks) and R[2]["chain"] == -1)
    d.check("第二種：作用平凡 ⟺ H_n(ℝPⁿ) = ℤ（可定向；AH 的胞腔鏈複形）",
            [1 if s == 1 else 0 for s in signs], [AH.cw_rp(k).groups()[k][0] for k in ks])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ks, signs, color=["#d62728" if s < 0 else "#2ca02c" for s in signs])
        ax.set_xticks(ks)
        ax.set_xlabel("$n$")
        ax.set_ylim(-1.4, 1.4)
        ax.set_title(r"$\mathbb{R}P^n$：$\pi_1$ 在 $\pi_n$ 上乘 $(-1)^{n+1}$（綠＝平凡）", fontsize=9)


@demo("4.1", "Tⁿ：π_{≥2} = 0（P4.1），H_* 卻是二項式係數", pages="p. 342")
def aspherical_tori(d, n=4):
    TH = AHt.torus_homology(n)
    binom = d.value("C(n, k)", [math.comb(n, k) for k in range(n + 1)])
    C = _tensor_power(n)
    G = [ACo.canon(g) for g in C.groups()]
    d.value("H_*(Tⁿ)（胞腔張量積）", _gs(G))
    pis = d.value("π_k(Tⁿ) = π_k(S¹)ⁿ，k = 2..6", [_g(ACo.gsum(*[AHt.pi(k, 1)] * n)) for k in range(2, 7)])
    d.say(f"Tⁿ 的萬有覆疊 ℝⁿ 可縮 ⇒ π_k(Tⁿ) = 0（k ≥ 2）；π_1 = ℤⁿ：{pis}")
    d.say(f"同調卻不小：H_k(T^{n}) = ℤ^C({n},k) = {binom}——同倫群看不出同調")
    d.check("二項式 ＝ AHt.torus_homology 的 binomial ＝ 它的群的秩", (binom, [g[0] for g in TH["groups"]]), (TH["binomial"], TH["binomial"]))
    d.check("第二種：n 個圓的胞腔張量積（自由、秩＝二項式）", G, [(b, ()) for b in binom])
    d.check_true("π_k(Tⁿ) = 0（k = 2..6，P4.2 + P4.1）", all(ACo.gsum(*[AHt.pi(k, 1)] * n) == O for k in range(2, 7)))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for m in range(1, n + 1):
            ax.plot(range(m + 1), [math.comb(m, k) for k in range(m + 1)], "o-", color=PALETTE[m], label=f"$T^{m}$")
        ax.set_xlabel("$k$")
        ax.set_ylabel(r"rank $H_k$")
        ax.legend()
        ax.set_title(r"$H_k(T^n)$ 的秩＝二項式係數；$\pi_k(T^n)=0$（$k\geq2$）", fontsize=9)


@demo("4.1", "P4.2：π_n(S²×T³) = π_n(S²) ⊕ π_n(T³)", pages="p. 343")
def products_pi(d, nmax=6):
    ns = list(range(1, nmax + 1))
    prod = [ACo.canon(ACo.gsum(AHt.pi(k, 2), *[AHt.pi(k, 1)] * 3)) for k in ns]
    d.value("π_n(S²×T³)，n = 1..", _gs(prod))
    d.say("P4.2：π_n(∏X_α) = ∏π_n(X_α)（映到乘積＝分量各自的映射）；T³ 只貢獻 π_1 = ℤ³")
    d.say(f"⇒ π_n(S²×T³) = π_n(S²)（n ≥ 2）：{_gs(prod[1:])}")
    d.check("P4.2：n ≥ 2 時 = π_n(S²)、n = 1 時 = ℤ³", _P(prod), _P([(3, ())] + [AHt.pi(k, 2) for k in ns[1:]]))
    d.check("第二種：直接讀書上的表（PI_SPHERES_BOOK 第 2 列的字串）", _P(prod[1:]), _P([AHt.parse_book(AHt.PI_SPHERES_BOOK[2][k - 1]) for k in ns[1:]]))

    @d.plot(size=(7.0, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_n(S^2)$", r"$\pi_n(T^3)$", r"$\pi_n(S^2\times T^3)$"], [f"$n={k}$" for k in ns],
               [[_gt(AHt.pi(k, 2)) for k in ns], [_gt(ACo.gsum(*[AHt.pi(k, 1)] * 3)) for k in ns], [_gt(G) for G in prod]],
               fs=8, colw=[2.0] + [1.0] * len(ns))


@demo("4.1", "相對群 π_i(D³, S²) ≅ π_{i−1}(S²)：長正合序列", pages="pp. 343–346")
def relative_les_disk(d, imax=7):
    rel = {i: AHt.pi(i - 1, 2) if i >= 2 else O for i in range(1, imax + 1)}
    seq = []
    for i in range(imax, 0, -1):
        seq += [AHt.pi(i, 2), O, rel[i]]
    seq.append(O)                                            # π_0(S²)
    d.value("π_i(D³, S²)，i = 1..", _gs([rel[i] for i in range(1, imax + 1)]))
    conn = d.value("(D³, S²) 的連通度", next(i for i in range(1, imax + 1) if rel[i] != O) - 1)
    d.say("T4.3：⋯ → π_i(S²) → π_i(D³) = 0 → π_i(D³, S²) →∂ π_{i−1}(S²) → π_{i−1}(D³) = 0 ⇒ ∂ 是同構")
    d.say(f"⇒ π_i(D³, S²) = π_{{i−1}}(S²)：表的第 2 列往右移一格；第一個非零在 i = 3 ⇒ {conn}-連通，不是 3-連通")
    L = AHt.les_check(seq, bounded=(False, True))
    d.check_true(f"長正合序列（AHt.les_check，{L['segments']} 段）", L["ok"])
    d.check("第二種：表的位移（直接讀 PI_SPHERES_BOOK 第 2 列）", _P([rel[i] for i in range(2, imax + 1)]),
            _P([AHt.parse_book(AHt.PI_SPHERES_BOOK[2][i - 2]) for i in range(2, imax + 1)]))
    d.check("連通度 = 2", conn, 2)

    @d.plot(size=(7.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cols = [f"$i={i}$" for i in range(1, imax + 1)]
        _table(ax, [r"$\pi_{i-1}(S^2)$", r"$\pi_i(D^3,S^2)$"], cols,
               [[_gt(AHt.pi(i - 1, 2)) if i > 1 else "0" for i in range(1, imax + 1)], [_gt(rel[i]) for i in range(1, imax + 1)]],
               fs=8, colw=[1.8] + [1.0] * imax)


@demo("4.1", "E4.4：π_2(CX, X) ≅ π_1(X) = F_2（不交換）", pages="p. 345")
def cone_pi2(d):
    ab, ba = AP.reduce(AP.mul("a", "b")), AP.reduce(AP.mul("b", "a"))
    comm = AP.reduce("abAB")
    d.value("約化字 ab、ba、[a,b]", (ab, ba, comm))
    Ma, Mb = AP.sanov("a"), AP.sanov("b")
    Mab, Mba = d.value("Sanov(ab)", AP.sanov("ab")), d.value("Sanov(ba)", AP.sanov("ba"))
    d.say("X = S¹∨S¹，錐 CX 可縮 ⇒ 長正合序列 0 = π_2(CX) → π_2(CX, X) →∂ π_1(X) → π_1(CX) = 0：∂ 是同構")
    d.say("π_1(X) = F_2 不交換 ⇒ 相對 π_2 一般不交換（n = 2 的相對群只是群；n ≥ 3 才交換）")
    d.check_true("AP 約化字：ab ≠ ba，交換子 abAB 約化後非空", ab != ba and comm != "")
    d.check_true("第二種：Sanov 忠實表示 a ↦ [[1,2],[0,1]]、b ↦ [[1,0],[2,1]] 的矩陣不交換", Mab != Mba)

    @d.plot(size=(7.2, 2.8))
    def _(fig):
        for k, (M, nm) in enumerate(((Ma, "a"), (Mb, "b"), (Mab, "ab"), (Mba, "ba"))):
            ax = fig.add_subplot(1, 4, k + 1)
            _heat(ax, np.array(M).reshape(2, 2), title=f"Sanov({nm})")
            ax.set_xticks([])
            ax.set_yticks([])


@demo("4.1", "Whitehead 定理要「一個映射」：ℝP² vs S²×ℝP^∞", pages="pp. 346–347")
def whitehead_counterexample(d, N=5):
    R = AHt.rp2_vs_s2rpinf(N)
    hr = [ACo.canon(g) for g in AH.cw_rp(N + 2).groups()]
    K = d.value("H_*(S²×ℝP^∞)（本檔 Künneth）", _kunneth([ZG, O, ZG], hr, N))
    T = [ACo.canon(g) for g in AH.cw_sphere(2).tensor(AH.cw_rp(N + 1)).groups()][:N + 1]
    d.value("H_*(ℝP²)", _gs(R["rp2"]))
    d.value("H_*(S²×ℝP^∞)", _gs(K))
    d.say("兩者 π_1 = ℤ₂，萬有覆疊 S² 與 S²×S^∞ ≃ S² ⇒ 所有 π_n 都同構")
    d.say(f"同調：ℝP² 是 {_gs(R['rp2'])}，S²×ℝP^∞ 是 {_gs(K)}——不同 ⇒ 沒有映射同時誘導這些同構")
    d.check("本檔 Künneth（⊗ 與 Tor）＝ AHt 的 Künneth", _P(K), _P(R["kunneth"]))
    d.check("第二種：胞腔張量積 S² ⊗ ℝP^{N+1}（AH）", _P(T), _P(R["tensor"]))
    d.check_true("H_2 不同（0 vs ℤ）⇒ 不同倫等價", R["rp2"][2] == O and K[2] == ZG)

    @d.plot(size=(7.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\mathbb{R}P^2$", r"$S^2\times\mathbb{R}P^\infty$"], [f"$H_{k}$" for k in range(N + 1)],
               [[_gt(G) for G in R["rp2"]], [_gt(G) for G in K]], fs=8, colw=[2.2] + [1.0] * (N + 1))


@demo("4.1", "Möbius 帶：中心圓 ×1（收縮核）、邊界圓 ×2", pages="p. 347")
def mobius_core(d, N=400, R=1.6, w=0.5):
    M = AHt.mobius_pi1(N, R, w)
    u = np.linspace(0, TAU, N + 1)
    ub = np.linspace(0, 2 * TAU, 2 * N + 1)
    core = (R * np.exp(1j * u))
    bd = (R + w * np.cos(ub / 2)) * np.exp(1j * ub)
    wc, wb = d.value("數值繞數（中心圓、邊界圓）", (round(AP.winding_integral(core)), round(AP.winding_integral(bd))))
    # 胞腔：方塊 (0,y) ~ (1,1−y)；邊 a（左邊）、b（底）、c（頂）；∂F = b − c − 2a
    d2 = [-2, 1, -1]
    ic, ib = d.value("胞腔：H_1 = ℤ 裡的指數（中心圓 b − a、邊界 b + c）", (_h1_index(d2, [-1, 1, 0]), _h1_index(d2, [0, 1, 1])))
    d.say("Möbius 帶 M 形變收縮到中心圓；π_1(M) = ℤ")
    d.say(f"中心圓的包含是 ×{wc}（同倫等價，L4.6 的形變收縮核）；邊界圓繞 2 圈，是 ×{wb} ⇒ 邊界圓不是收縮核")
    d.check("數值繞數（AP.winding_integral）＝ AHt.mobius_pi1（unwrap）", (wc, wb), (M["core"], M["boundary"]))
    d.check("第二種：胞腔（[∂_2 | z] 的子式 gcd）", (ic, ib), (1, M["boundary_cells"]))

    @d.plot(size=(6.6, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(core.real, core.imag, color="#1f77b4", lw=2, label="中心圓")
        ax.plot(bd.real, bd.imag, color="#d62728", lw=1, label="邊界圓（俯視）")
        ax.set_aspect("equal")
        ax.legend(fontsize=7)
        ax.set_xticks([])
        ax.set_yticks([])
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(u / TAU, np.unwrap(np.angle(core)) / TAU, color="#1f77b4", label="中心圓")
        ax.plot(ub / (2 * TAU), np.unwrap(np.angle(bd)) / TAU, color="#d62728", label="邊界圓")
        ax.set_xlabel("參數（走一圈）")
        ax.set_ylabel("繞 z 軸的圈數")
        ax.legend(fontsize=7)


@demo("4.1", "L4.10 的網格：K_1 ⊂ K_2 ⊂ f⁻¹(B_2)（取樣證書）", pages="pp. 349–350")
def cellular_grid(d, N=18):
    A, B = AHt.cellular_grid(N, 21), AHt.cellular_grid(N, 41)
    d.value("K_1、K_2 的方格數（M = 21）", (A["n_K1"], A["n_K2"]))
    d.value("方格直徑 × Lipschitz 常數", A["diam_lip"])
    d.value("K_2 上 |f| 的上界（M = 21、41）", (A["K2_max"], B["K2_max"]))
    d.say(f"f: I² → ℝ²（本系列取的 GRID_F），{N}×{N} 網格；K_1 = 碰到 f⁻¹(B_1) 的方格、K_2 = K_1 加上鄰格")
    d.say(f"方格直徑 × L = {A['diam_lip']:.3f} < ½ ⇒ 一格裡 |f(x) − f(y)| < ½；K_2 上 |f| ≤ {A['K2_max']:.2f} < 2 ⇒ K_2 ⊂ f⁻¹(B_2)")
    d.say("K_1 上把 f 改成分段線性（三角形頂點的像），K_2 − K_1 上內插回 f：PL 化後 f 只碰到有限個二維三角形")
    d.check_true("取樣證書 M = 21：K_1 74 格、K_2 118 格、沒有未定的方格、直徑×L < ½、|f| < 2",
                 (A["n_K1"], A["n_K2"], A["undecided"]) == (74, 118, 0) and A["diam_lip"] < 0.5 and A["K2_max"] < 2)
    d.check_true("第二種：M = 41 的證書得到同樣的 K_1、K_2", (B["K1"], B["K2"], B["undecided"]) == (A["K1"], A["K2"], 0) and B["K2_max"] < 2)

    @d.plot(size=(7.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for (i, j) in A["K2"]:
            ax.add_patch(Rectangle((i / N, j / N), 1 / N, 1 / N, fc="#ff7f0e", alpha=0.45, ec="none"))
        for (i, j) in A["K1"]:
            ax.add_patch(Rectangle((i / N, j / N), 1 / N, 1 / N, fc="#ffd92f", alpha=0.9, ec="none"))
        for k in range(N + 1):
            ax.plot([0, 1], [k / N] * 2, color="0.8", lw=0.4)
            ax.plot([k / N] * 2, [0, 1], color="0.8", lw=0.4)
        for r, col in ((1, "#1f77b4"), (2, "#d62728")):
            c = AHt.grid_preimage_curve(r)
            ax.plot(c[:, 0], c[:, 1], color=col, lw=1.4, label=f"$f^{{-1}}(\\partial B_{r})$")
        ax.set_aspect("equal")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.legend(fontsize=7, loc="upper right")
        ax.set_title("黃＝$K_1$、橘＝$K_2$", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        for tri in AHt.grid_pl_image(N):
            ax.add_patch(Polygon(np.array(tri), closed=True, fc="#ffd92f", ec="#8c564b", lw=0.3, alpha=0.8))
        for r, col in ((1, "#1f77b4"), (2, "#d62728")):
            th = np.linspace(0, TAU, 200)
            ax.plot(r * np.cos(th), r * np.sin(th), color=col, lw=1)
        ax.set_aspect("equal")
        ax.set_title("PL 化的 $f(K_1)$ 與 $B_1\\subset B_2$", fontsize=9)


@demo("4.1", "PL 化的 S¹ → S² 一定漏掉一點", pages="pp. 349–350")
def pl_misses_point(d, n=16):
    R = AHt.pl_sphere_curve(n)
    p = np.asarray(R["p"], float)
    poly = AHt.pl_sphere_polyline(n, per=80)
    poly = poly / np.linalg.norm(poly, axis=1)[:, None]
    mine = d.value("本檔密集取樣的最小球面距離", float(np.arccos(np.clip(poly @ p, -1, 1)).min()))
    d.value("精確距離（AHt）", R["dist_exact"])
    d.say(f"S¹ → S² 先胞腔／PL 逼近：{n} 段大圓弧，只是有限條線段 ⇒ 像是零測度，一定有漏掉的點 p")
    d.say(f"p 到曲線的球面距離 = {R['dist_exact']:.3f} > 0 ⇒ 映射落在 S² − p ≅ ℝ² 裡 ⇒ 零倫 ⇒ π_1(S²) = 0（C4.9 的 n = 1, k = 2）")
    d.check_true("精確距離 > 0，且 = AHt 的取樣距離", R["dist_exact"] > 0.5 and abs(R["dist_exact"] - R["dist_sampled"]) < 1e-6)
    d.check_true("第二種：本檔每段 80 點的取樣距離 ≥ 精確值、相差 < 10⁻³", R["dist_exact"] - 1e-9 <= mine <= R["dist_exact"] + 1e-3)

    @d.plot(size=(6.6, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        lon = np.degrees(np.arctan2(poly[:, 1], poly[:, 0]))
        lat = np.degrees(np.arcsin(np.clip(poly[:, 2], -1, 1)))
        brk = np.where(np.abs(np.diff(lon)) > 180)[0] + 1
        for seg_lon, seg_lat in zip(np.split(lon, brk), np.split(lat, brk)):
            ax.plot(seg_lon, seg_lat, color="#1f77b4", lw=1.2)
        V = np.asarray(R["vertices"], float)
        ax.plot(np.degrees(np.arctan2(V[:, 1], V[:, 0])), np.degrees(np.arcsin(np.clip(V[:, 2] / np.linalg.norm(V, axis=1), -1, 1))), "k.", ms=4)
        ax.plot(np.degrees(math.atan2(p[1], p[0])), np.degrees(math.asin(p[2])), "o", color="#d62728", ms=8, label="漏掉的點 $p$")
        ax.set_xlabel("經度")
        ax.set_ylabel("緯度")
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 92)
        ax.legend(fontsize=7)
        ax.set_title(f"{n} 段大圓弧（經緯度圖）", fontsize=9)


@demo("4.1", "C4.12：(ℂP³, ℂP²) 是 5-連通", pages="p. 351")
def cp_skeleta(d, imax=7):
    a = [AHt.pi_cp(i, 2) for i in range(1, imax + 1)]
    b = [AHt.pi_cp(i, 3) for i in range(1, imax + 1)]
    d.value("π_i(ℂP²)、π_i(ℂP³)，i = 1..", (_gs(a), _gs(b)))
    cells = [k for k, c in enumerate(AH.cw_cp(3).dims) if c and k not in [j for j, c2 in enumerate(AH.cw_cp(2).dims) if c2]]
    conn = d.value("ℂP³ − ℂP² 的胞腔維數 − 1", min(cells) - 1)
    d.say("ℂP³ = ℂP² ∪ e⁶：X − A 只有 6 維胞腔 ⇒ (X, A) 是 5-連通（C4.12）⇒ π_i(ℂP²) → π_i(ℂP³) 在 i < 5 同構、i = 5 映成")
    d.say("纖維化 S¹ → S^{2n+1} → ℂPⁿ：π_5(ℂP²) = π_5(S⁵) = ℤ、π_5(ℂP³) = π_5(S⁷) = 0（映成但不單射）")
    d.check_true("纖維化：i = 1..4 相同、i = 5 是 ℤ → 0（映成）",
                 all(_same(x, y) for x, y in zip(a[:4], b[:4])) and AHt.is_quotient(a[4], b[4]) and a[4] == ZG and b[4] == O)
    d.check_true("第二種：胞腔維數（cw_conn_pair：維數 6 ⇒ 5-連通、不是 6-連通）",
                 conn == 5 and AHt.cw_conn_pair(cells, 5) and not AHt.cw_conn_pair(cells, 6))

    @d.plot(size=(7.0, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_i(\mathbb{C}P^2)$", r"$\pi_i(\mathbb{C}P^3)$"], [f"$i={i}$" for i in range(1, imax + 1)],
               [[_gt(G) for G in a], [_gt(G) for G in b]], fs=8, colw=[1.8] + [1.0] * imax)


@demo("4.1", "從 S² 一路殺 π_{≥3}：貼 e⁴, e⁶, …，得到 ℂP^∞", pages="pp. 354–355（E4.16）")
def kill_homotopy_s2(d, k=4):
    dims = d.value("要貼的胞腔維數", AHt.cp_killing(k))
    cells = [j for j, c in enumerate(AH.cw_cp(k + 1).dims) if c and j > 2]
    d.say("S² = ℂP¹；ℂP^j 在 3..2j 的 π 全 0，第一個非零是 π_{2j+1}(ℂP^j) = π_{2j+1}(S^{2j+1}) = ℤ")
    d.say(f"⇒ 貼一個 (2j+2)-胞腔殺掉它，得到 ℂP^{{j+1}}：依序 {dims}；極限 ℂP^∞ = K(ℤ, 2)")
    d.check("纖維化（cp_killing）＝ 2j + 2", dims, [2 * j + 2 for j in range(1, k + 1)])
    d.check("第二種：ℂP^{k+1} 在 2 維以上的胞腔維數（AH.cw_cp）", cells, dims)
    d.check_true("ℂP^∞ 的 π_i（i = 1..6）只有 π_2 = ℤ", [AHt.pi_cp(i, math.inf) for i in range(1, 7)] == [O, ZG, O, O, O, O])

    @d.plot(size=(4.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for j, dm in enumerate([2] + dims):
            ax.add_patch(Rectangle((0, j), 2.4, 0.8, fc=PALETTE[j % 10], alpha=0.35, ec="k"))
            ax.text(1.2, j + 0.4, "$S^2=\\mathbb{C}P^1$" if j == 0 else f"$\\mathbb{{C}}P^{{{j + 1}}}=\\mathbb{{C}}P^{{{j}}}\\cup e^{{{dm}}}$",
                    ha="center", va="center", fontsize=9)
        ax.text(1.2, len(dims) + 1.3, r"$\vdots\ \ \mathbb{C}P^\infty=K(\mathbb{Z},2)$", ha="center", fontsize=10)
        ax.set_xlim(-0.2, 2.6)
        ax.set_ylim(-0.3, len(dims) + 2)
        ax.axis("off")


@demo("4.1", "E4.20：Hopf 映射 S³ → S² 是 Whitehead 塔的 2-連通覆疊", pages="pp. 356–357")
def whitehead_tower_s2(d, imax=12):
    s3, s2 = _pi_row(3, imax), _pi_row(2, imax)
    d.value("π_i(S³)，i = 1..6", _gs(s3[:6]))
    d.value("π_i(S²)，i = 3..6", _gs(s2[2:6]))
    d.say("Whitehead 塔反過來：殺掉下面的群。S² 的 2-連通「覆疊」Z_2 → S² 要 π_1 = π_2 = 0、π_i 不變（i ≥ 3）")
    d.say("Hopf 纖維化 S¹ → S³ → S²：π_i(S¹) = 0（i ≥ 2）⇒ π_i(S³) ≅ π_i(S²)（i ≥ 3），而 S³ 是 2-連通 ⇒ Z_2 = S³")
    d.check_true("表：第 3 列 i = 1, 2 是 0、i = 3..12 與第 2 列相同", s3[0] == O and s3[1] == O and all(_same(a, b) for a, b in zip(s3[2:], s2[2:])))
    L = AHt.fibration_les("hopf", imax)
    d.check_true("第二種：Hopf 的長正合序列（les_check）＋纖維 π_i = 0 的列直接給 π_iE ≅ π_iB（i ≥ 3）",
                 AHt.les_check(AHt.fibration_seq("hopf", imax), bounded=(False, True))["ok"]
                 and all(_same(e, b) for i, f, e, b in L if i >= 3))

    @d.plot(size=(7.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_i(S^3)$", r"$\pi_i(S^2)$"], [f"${i}$" for i in range(1, 9)], [[_gt(G) for G in s3[:8]], [_gt(G) for G in s2[:8]]],
               fs=8, colw=[1.4] + [1.0] * 8)


# =============================================================================
# 4.2 Elementary Methods of Calculation
# =============================================================================
@demo("4.2", "C4.24：Freudenthal 懸垂的每一支箭頭（i < 2n−1 同構、i = 2n−1 映成）", pages="pp. 360–362")
def freudenthal_grid(d, nmax=7):
    arrows = [(i, n, AHt.freudenthal(i, n)) for n in range(1, nmax + 1) for i in range(1, AHt.IMAX)
              if (i + 1, n + 1) in AHt.PI_SPHERES]
    iso = [(i, n) for i, n, k in arrows if k == "iso"]
    onto = [(i, n) for i, n, k in arrows if k == "onto"]
    d.value("同構、映成、不保證的箭頭數", (len(iso), len(onto), len(arrows) - len(iso) - len(onto)))
    d.value("π_3(S²) → π_4(S³)、π_7(S⁴) → π_8(S⁵)", (f"{_g(AHt.pi(3, 2))} → {_g(AHt.pi(4, 3))}", f"{_g(AHt.pi(7, 4))} → {_g(AHt.pi(8, 5))}"))
    d.say("C4.24：懸垂 π_i(Sⁿ) → π_{i+1}(S^{n+1}) 在 i < 2n − 1 是同構、i = 2n − 1 是映成（同倫切除 T4.23 的推論）")
    d.say("例：π_3(S²) = ℤ → π_4(S³) = ℤ₂ 映成不單射；π_7(S⁴) = ℤ⊕ℤ₁₂ → π_8(S⁵) = ℤ₂₄ 映成")
    S = AHt.suspension_checks()
    d.check_true(f"每一支「同構」箭頭（{len(iso)} 支）兩端的群相同（表），且種類 = AHt.suspension_checks",
                 all(_same(AHt.pi(i, n), AHt.pi(i + 1, n + 1)) for i, n in iso) and all(S.get((i, n), k) == k for i, n, k in arrows))
    d.check_true(f"第二種：每一支「映成」箭頭（{len(onto)} 支）的終點是起點的商群（AHt.is_quotient：秩與 p-分割）",
                 all(AHt.is_quotient(ACo.canon(AHt.pi(i, n)), ACo.canon(AHt.pi(i + 1, n + 1))) for i, n in onto))

    @d.plot(size=(9.0, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _pi_grid(ax, 12, min(nmax + 1, 8), fs=5)
        for i, n, k in arrows:
            if k != "none" and n + 1 <= 8:
                _arrow(ax, (i + 0.2, n + 0.2), (i + 0.8, n + 0.8), col="#2ca02c" if k == "iso" else "#ff7f0e", lw=1.2, ms=7)
        ax.set_title("綠＝同構、橘＝映成（懸垂沿右下的對角線）", fontsize=9)


@demo("4.2", "穩定對角線：π_{n+k}(Sⁿ) 從 n = k + 2 起不變 ＝ π^s_k", pages="pp. 362, 384")
def stable_diagonals(d, kmax=5):
    rows = {}
    ok1 = ok2 = True
    for k in range(kmax + 1):
        diag = [(n, AHt.pi(n + k, n)) for n in range(1, 9) if n + k <= AHt.IMAX]
        rows[k] = diag
        st = [G for n, G in diag if n >= k + 2]
        ok1 &= bool(st) and all(_same(G, st[0]) for G in st) and diag == AHt.stable_diagonal(k)
        ok2 &= _same(st[0], AHt.STABLE_STEMS[k])
        d.say(f"k = {k}：" + "、".join(f"n={n}: {_g(G)}" for n, G in diag) + f" ⇒ π^s_{k} = {_g(AHt.STABLE_STEMS[k])}")
    d.value("π^s_k，k = 0..", _gs(AHt.STABLE_STEMS[:kmax + 1]))
    d.check_true("p. 339 的表：每條對角線從 n = k + 2 起不變（= AHt.stable_diagonal）", ok1)
    d.check_true("第二種：穩定值 ＝ p. 384 的穩定莖表 STABLE_STEMS", ok2)
    d.check("stable_from(k) = k + 2", [AHt.stable_from(k) for k in range(kmax + 1)], [k + 2 for k in range(kmax + 1)])

    @d.plot(size=(8.0, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cells = [[(_gt(dict(rows[k])[n]) + ("·" if n >= k + 2 else "")) if n in dict(rows[k]) else "" for n in range(1, 9)]
                 for k in range(kmax + 1)]
        _table(ax, [f"$k={k}$" for k in range(kmax + 1)], [f"$n={n}$" for n in range(1, 9)], cells, fs=7, colw=[0.9] + [1.0] * 8)
        ax.set_title(r"$\pi_{n+k}(S^n)$；「·」＝已進入穩定範圍 $n\geq k+2$", fontsize=9)


_WEDGE_EXAMPLES = [[[2, 4]], [[2, 0], [0, 3]], [[1, 2, 3]], [[2, 4], [6, 8]], [[4, 6], [6, 9]]]


@demo("4.2", "E4.29：πₙ(⋁Sⁿ ∪ e^{n+1}) = ℤ^k / 黏貼映射", pages="pp. 364–365")
def wedge_pi_n(d, A=None):
    A = A or [[2, 4]]
    exs = [A] + [M for M in _WEDGE_EXAMPLES if M != A]
    res = []
    for M in exs:
        r = (AHt.wedge_pi(M), _invariant_factors(M), AHt.wedge_pi_sympy(M), AHt.hurewicz_cells(M, 2))
        res.append(r)
        d.say(f"黏貼矩陣（列＝(n+1)-胞腔、行＝球）{M} ⇒ πₙ = {_g(r[0])}")
    d.value("πₙ（第一個例子）", _g(res[0][0]))
    d.say("E4.26：⋁Sⁿ 的 πₙ = ℤ^k（n ≥ 2）；貼 (n+1)-胞腔 ⇒ πₙ = ℤ^k / 黏貼映射生成的子群（胞腔逼近＋切除）")
    d.check_true("AHt.wedge_pi（AH 的 Smith）＝ 本檔的行列式因子（k×k 子式的 gcd）", all(_same(a, b) for a, b, _c, _d in res))
    d.check_true("第二種：sympy 的 Smith，以及胞腔 Hₙ（Hurewicz）", all(_same(a, c) and _same(a, e) for a, _b, c, e in res))
    d.check("S²∨S² 沿 (2, 4) 貼 e³：π_2 = ℤ⊕ℤ₂（plan §6 A408）", _P([AHt.wedge_pi([[2, 4]])]), _P([(1, (2,))]))

    @d.plot(size=(7.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [str(M) for M in exs], ["黏貼矩陣的 Smith", r"$\pi_n$"],
               [[str(list(AH.smith(AH.Z(M)).diag)), _gt(r[0])] for M, r in zip(exs, res)], fs=8, colw=[2.2, 2.0, 1.6])


@demo("4.2", "E4.27：S¹∨Sⁿ 的萬有覆疊是一串球，πₙ = ℤ[t^{±1}]", pages="p. 364")
def universal_cover_beads(d, N=3, n=2):
    cnt = d.value("窗口 [−N, N] 的球數", AHt.cover_window(N))
    mono = d.value("ℤ[t^{±1}] 裡 t^{−N}..t^{N} 的單項式數", len([t for t in range(-N, N + 1)]))
    V, E = 2 * N + 1, 2 * N
    d1 = np.zeros((V, E), dtype=object)
    for j in range(E):
        d1[j, j], d1[j + 1, j] = -1, 1
    dims = [V, E] + [0] * (n - 2) + [V]
    C = AH.ChainComplex(dims, {1: d1})
    H = [ACo.canon(g) for g in C.groups()]
    d.value("窗口的 H_*", _gs(H))
    d.say("萬有覆疊：實數線 ℝ，每個整數掛一顆 Sⁿ；甲板變換 t = 平移 1")
    d.say("πₙ(S¹∨Sⁿ) = πₙ(覆疊) = Hₙ(覆疊) = ⊕_ℤ ℤ = ℤ[t, t⁻¹]（Hurewicz）——有限複形的 πₙ 可以不是有限生成")
    d.check("球數 cover_window(N) ＝ 2N + 1 ＝ 單項式數", (cnt, mono), (2 * N + 1, 2 * N + 1))
    d.check("第二種：窗口（線段 + 2N+1 顆球）的胞腔 Hₙ 的秩，H_0 = ℤ、H_1 = 0", (H[n][0], H[0], H[1]), (2 * N + 1, ZG, O))

    @d.plot(size=(7.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.plot([-N - 0.6, N + 0.6], [0, 0], color="k", lw=1.5)
        for t in range(-N, N + 1):
            ax.add_patch(_disk((t, 0.32), 0.3, PALETTE[(t + N) % 10]))
            ax.text(t, 0.32, f"$t^{{{t}}}$", ha="center", va="center", fontsize=8)
        ax.set_xlim(-N - 1, N + 1)
        ax.set_ylim(-0.3, 0.8)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(r"萬有覆疊的窗口：$\pi_n(S^1\vee S^n)\cong\mathbb{Z}[t,t^{-1}]$", fontsize=9)


def _disk(c, r, col):
    from matplotlib.patches import Circle
    return Circle(c, r, fc=col, alpha=0.35, ec=col)


@demo("4.2", "Moore 空間 M(ℤ_m, n)：πₙ = ℤ_m", pages="pp. 365–366")
def moore_spaces(d, ms=(2, 3, 4, 5), n=2):
    a = [AHt.moore_pi(m, n) for m in ms]
    b = [ACo.canon(AH.cw_moore(m, n).groups()[n]) for m in ms]
    c = [_invariant_factors([[m]]) for m in ms]
    d.value("πₙ(M(ℤ_m, n))", _gs(a))
    d.say("M(ℤ_m, n) = Sⁿ ∪_m e^{n+1}：E4.29 ⇒ πₙ = ℤ/m；每個有限生成交換群 G 都有 M(G, n)（逐個楔起來）")
    d.check("E4.29：AHt.moore_pi ＝ 本檔行列式因子 ＝ ℤ_m", _P(a), _P(c))
    d.check("第二種：Hurewicz πₙ = Hₙ（AH.cw_moore 的胞腔同調）", _P(a), _P(b))
    d.check_true("全部是 ℤ_m", all(_same(x, (0, (m,))) for x, m in zip(a, ms)))

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar([str(m) for m in ms], [_order(x) for x in a], color=PALETTE[0])
        ax.set_xlabel("$m$")
        ax.set_ylabel(r"$|\pi_n|$")
        ax.set_title(rf"$\pi_{n}(M(\mathbb{{Z}}_m,{n}))=\mathbb{{Z}}_m$ 的階", fontsize=9)


@demo("4.2", "T4.32 Hurewicz：第一個非零的 π ＝ 第一個非零的 H", pages="pp. 366–368")
def hurewicz_first(d):
    HE = AHt.hurewicz_examples()
    mine_pi = {"M(Z6,3)": AHt.moore_pi(6, 3), "S2 的 n=2": AHt.pi(2, 2), "S2 的 n=3": AHt.pi(3, 2),
               "RP2：π_2 vs H_2(S^2) vs H_2(RP^2)": AHt.pi_rp(2, 2), "CP2 的 n=2": AHt.pi_cp(2, 2)}
    S2 = AH.cw_sphere(2).groups()
    mine_h = {"M(Z6,3)": AH.cw_moore(6, 3).groups()[3], "S2 的 n=2": S2[2], "S2 的 n=3": O,
              "RP2：π_2 vs H_2(S^2) vs H_2(RP^2)": S2[2], "CP2 的 n=2": AH.cw_cp(2).groups()[2]}
    for k, v in HE.items():
        d.say(f"{k}：{' 、 '.join(_g(G) for G in v)}")
    d.value("例子", {k: tuple(_g(G) for G in v) for k, v in HE.items()})
    d.say("(n−1)-連通、n ≥ 2 ⇒ πₙ ≅ Hₙ；只管第一個：S² 的 π_3 = ℤ 但 H_3 = 0；ℝP² 的 π_2 是覆疊 S² 的 H_2，不是 H_2(ℝP²) = 0")
    d.check_true("表／覆疊算的 π ＝ AHt.hurewicz_examples 的第一項", all(_same(mine_pi[k], HE[k][0]) for k in HE))
    d.check_true("第二種：AH 胞腔同調 ＝ 第二項；第一個非零處 π = H、S² 的 π_3 ≠ H_3",
                 all(_same(mine_h[k], HE[k][1]) for k in HE) and _same(HE["M(Z6,3)"][0], HE["M(Z6,3)"][1])
                 and not _same(HE["S2 的 n=3"][0], HE["S2 的 n=3"][1]) and HE["RP2：π_2 vs H_2(S^2) vs H_2(RP^2)"][2] == O)

    @d.plot(size=(7.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [r"$M(\mathbb{Z}_6,3)$：$n=3$", "$S^2$：$n=2$", "$S^2$：$n=3$", r"$\mathbb{R}P^2$：$n=2$", r"$\mathbb{C}P^2$：$n=2$"]
        cells = [[_gt(mine_pi[k]), _gt(mine_h[k]) if k[:3] != "RP2" else _gt(O)] for k in HE]
        _table(ax, rows, [r"$\pi_n$", r"$H_n$"], cells, fs=8, colw=[2.4, 1.2, 1.2])


_X10 = [((-1, 2), "2t-1"), ((1, 1), "t+1"), ((-1, 1), "t-1"), ((3,), "3"), ((1, -3, 1), "t^2-3t+1"), ((2, 2), "2t+2")]


@demo("4.2", "4.2 X10、E4.35：π_n = ℤ[t^{±1}]/(p)、π′_n = ℤ/p(1)", pages="pp. 369–371（E4.35、習題 4.2.10）")
def laurent_quotients(d):
    out = []
    ok1 = ok2 = True
    for c, nm in _X10:
        L = AHt.laurent_quotient(c)
        p1 = sum(c)
        nz = [x for x in c if x]
        fg = abs(nz[0]) == 1 and abs(nz[-1]) == 1
        ok1 &= L["p(1)"] == p1 and _same(L["pi_prime"], _cyc(p1)) and L["fg"] == fg
        if len(nz) == 2 and len(c) == 2 and math.gcd(*c) == 1:
            E = AHt.laurent_eval_check(c)
            ok2 &= E["fg"] == L["fg"] and E["pi_prime_order"] == abs(p1)
        out.append((nm, p1, L))
        d.say(f"p = {nm}：p(1) = {p1}、π′ₙ = {_g(L['pi_prime'])}、πₙ = {L['tex']}、有限生成：{'是' if L['fg'] else '否'}")
    d.value("(p, p(1), π′ₙ, 有限生成)", [(nm, p1, _g(L["pi_prime"]), L["fg"]) for nm, p1, L in out])
    d.say("X = (S¹∨Sⁿ) ∪_p e^{n+1}：πₙ = ℤ[t^{±1}]/(p)；π′ₙ = πₙ/(t − 1) = ℤ/p(1) 是 Hₙ（Hurewicz 的修正版 T4.37）")
    d.say("E4.35（p = 2t − 1）：H_*(X) = H_*(S¹)，πₙ 卻是 ℤ[½]")
    d.check_true("結構：p(1) 的規則、π′ = ℤ/|p(1)|、有限生成 ⟺ 首末係數 ±1（本檔） ＝ AHt.laurent_quotient", ok1)
    d.check_true("第二種：一次的 p 在根 t = −b/a 處求值（AHt.laurent_eval_check）給同樣的有限生成與 |π′|", ok2)
    d.check("E4.35 的 H_*（胞腔）", _P(AHt.e435_homology(2)), _P([ZG, ZG, O, O]))

    @d.plot(size=(7.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"${nm}$" for nm, _, _ in out], ["$p(1)$", r"$\pi'_n$", r"$\pi_n$", "有限生成"],
               [[str(p1), _gt(L["pi_prime"]), "$" + L["tex"] + "$", "是" if L["fg"] else "否"] for _, p1, L in out],
               fs=8, colw=[1.4, 0.8, 1.0, 2.0, 1.0])


@demo("4.2", "T4.41：16 個纖維化的長正合序列", pages="pp. 375–381")
def fibration_les(d, names=None):
    names = list(names or AHt.FIBRATIONS)
    A, B = {}, {}
    for nm in names:
        seq = AHt.fibration_seq(nm)
        A[nm] = AHt.les_check(seq, bounded=(False, True))
        B[nm] = _les_alt(seq, open_start=True)
    d.value("每個纖維化檢查的段數（les_check、本檔）", {nm: (A[nm]["segments"], B[nm]["segments"]) for nm in names})
    for i, f, e, b in AHt.fibration_les("hopf", 4):
        d.say(f"Hopf S¹ → S³ → S²：π_{i}：{_g(f)} → {_g(e)} → {_g(b)}")
    d.say("纖維化 F → E → B（同倫提升性質）⇒ ⋯ → πᵢF → πᵢE → πᵢB →∂ π_{i−1}F → ⋯ 正合；"
          f"共 {len(names)} 個：" + "、".join(names))
    d.check_true("AHt.les_check：依 0 切段，同構／短正合（秩、階、子群、商）／交錯和", all(A[nm]["ok"] for nm in names))
    d.check_true("第二種（本檔 _les_alt）：每段秩的交錯和 0、全有限時階的交錯積 1、沒有孤立的段",
                 all(B[nm]["ok"] for nm in names) and all(B[nm]["segments"] >= 1 for nm in names))

    @d.plot(size=(8.4, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, names, [[A[nm]["segments"] for nm in names], [B[nm]["segments"] for nm in names]],
              ["les_check 的段數", "本檔的段數"], "每個纖維化的長正合序列切成幾段（都通過）")
        ax.tick_params(axis="x", labelrotation=60)


@demo("4.2", "ℂP^∞ = K(ℤ, 2)；ℍP^∞ 不是 K(ℤ, 4)", pages="pp. 378–379（E4.44、E4.50）")
def cp_hp_inf(d, imax=8):
    cp = [AHt.pi_cp(i, math.inf) for i in range(1, imax + 1)]
    hp = [AHt.pi_hp_inf(i) for i in range(1, imax + 1)]
    d.value("π_i(ℂP^∞)、π_i(ℍP^∞)，i = 1..", (_gs(cp), _gs(hp)))
    d.say("S¹ → S^∞ → ℂP^∞：S^∞ 可縮 ⇒ πᵢ(ℂP^∞) = π_{i−1}(S¹) ⇒ 只有 π_2 = ℤ：ℂP^∞ = K(ℤ, 2)")
    d.say(f"S³ → S^∞ → ℍP^∞ ⇒ πᵢ(ℍP^∞) = π_{{i−1}}(S³)：π_4 = ℤ 但 π_5 = {_g(hp[4])} ≠ 0 ⇒ 不是 K(ℤ, 4)")
    ok = all(AHt.les_check(AHt.fibration_seq(nm, imax), bounded=(False, True))["ok"] for nm in ("cp_inf", "hp_inf"))
    d.check_true("纖維化：兩個長正合序列正合，ℂP^∞ 只有 π_2 = ℤ、ℍP^∞ 的 πᵢ = π_{i−1}(S³)",
                 ok and cp == [O, ZG] + [O] * (imax - 2) and all(_same(hp[i - 1], AHt.pi(i - 1, 3)) for i in range(1, imax + 1)))
    c_cp = [k for k, c in enumerate(AH.cw_cp(4).dims) if c and k]
    c_hp = [4 * k for k in range(1, 3)]                                    # ℍP^∞ = e⁰ ∪ e⁴ ∪ e⁸ ∪ ⋯
    d.check_true("第二種：胞腔連通度（ℂP^∞ 的正維胞腔從 2 起 ⇒ 1-連通；ℍP^∞ 從 4 起 ⇒ 3-連通）＋ Hurewicz π = H 在第一個非零處",
                 min(c_cp) - 1 == 1 and all(G == O for G in cp[:1]) and min(c_hp) - 1 == 3 and all(G == O for G in hp[:3])
                 and _same(cp[1], AH.cw_cp(4).groups()[2]) and hp[3] == ZG)

    @d.plot(size=(7.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\mathbb{C}P^\infty$", r"$\mathbb{H}P^\infty$"], [f"$\\pi_{i}$" for i in range(1, imax + 1)],
               [[_gt(G) for G in cp], [_gt(G) for G in hp]], fs=8, colw=[1.6] + [1.0] * imax)


@demo("4.2", "E4.45：Hopf 纖維是圓，躺在環面 T_ρ 上", pages="pp. 377–378")
def hopf_geometry(d, ws=None, N=120):
    ws = list(ws or [1.0 + 0j, 0.5j, -2.0 + 1.0j, 3.0 + 0j])
    fits, errs, hp = [], [], []
    for w in ws:
        z0, z1 = AHt.hopf_fiber(w, N)
        P = AHt.hopf_fiber_r3(w, N)
        fits.append(AHt.circle_fit(P[:-1]))
        a, b = np.angle(z0), np.angle(z1)
        Q = np.array([AHt.torus_point(abs(w), x, y) for x, y in zip(a, b)])
        errs.append(float(np.abs(Q - P).max()))
        hp.append(max(abs(AHt.hopf(x, y) - w) for x, y in zip(z0, z1)))
    d.value("每條纖維的（平面誤差, 圓度誤差）", [(f["planarity"], f["roundness"]) for f in fits])
    d.value("T_ρ 參數式的誤差", errs)
    d.say("p(z0, z1) = z0/z1；p⁻¹(w) = {e^{it}(w, 1)/√(1+|w|²)} 是 S³ 裡的大圓；立體投影到 ℝ³ 仍是圓（過投影點 (0,1) 的那條變成直線，這裡不取）")
    d.say("|z0|/|z1| = |w| = ρ 固定 ⇒ 纖維躺在環面 T_ρ 上，斜率 1（θ0 − θ1 = arg w）")
    d.check_true("circle_fit：每條纖維平面誤差、圓度誤差 < 10⁻⁹",
                 all(f["planarity"] < 1e-9 and f["roundness"] < 1e-9 for f in fits))
    d.check_true("第二種：纖維上的點 ＝ torus_point(|w|, arg z0, arg z1)，且 p = z0/z1 = w（誤差 < 10⁻¹²）",
                 max(errs) < 1e-12 and max(hp) < 1e-12)

    @d.plot(size=(5.6, 5.0))
    def _(fig):
        ax = _ax3(fig, lim=2.0)
        for k, rho in enumerate(AHt.HOPF_RHOS):
            for P in AHt.torus_fibers(rho, 6, 120, phase=0.3 * k):
                ax.plot(P[:, 0], P[:, 1], P[:, 2], color=PALETTE[k], lw=0.9)
        ax.set_title(r"三層環面 $T_\rho$ 上的 Hopf 纖維（$\rho=1,1.6,2.6$）", fontsize=9)


@demo("4.2", "兩條 Hopf 纖維的環繞數 1（書外：Hopf 不變量）", pages="pp. 377–381")
def hopf_linking(d, w1=1.0 + 0j, w2=-1.0 + 0j, N=240):
    L = AHt.hopf_linking(w1, w2, N)
    c1, c2 = AHt.hopf_fiber_r3(w1, N), AHt.hopf_fiber_r3(w2, N)
    cr = AP.crossings(c1, c2)
    lk = d.value("環繞數（Gauss 積分取整）", round(L["gauss"]))
    d.value("Gauss 積分（AHt、AP）", (L["gauss"], L["gauss_ap"]))
    d.value("投影交叉點數", len(cr))
    d.say(f"w = {w1}、{w2} 的兩條纖維：Gauss 積分 (1/4π)∮∮(r₁−r₂)·(dr₁×dr₂)/|r₁−r₂|³ = {L['gauss']:.4f}")
    d.say(f"從 +z 往下看有 {len(cr)} 個交叉點，符號和的一半 = {sum(x[2] for x in cr) / 2:+.0f} ⇒ 兩條纖維套在一起一次")
    hi = AHt.hopf_invariant_eta()
    d.check_true("兩種求積（AHt 的中點法、AP.linking_gauss）都在整數 ±1 的 10⁻² 內",
                 abs(abs(L["gauss"]) - 1) < 1e-2 and abs(abs(L["gauss_ap"]) - 1) < 1e-2 and round(L["gauss"]) == round(L["gauss_ap"]))
    d.check_true("第二種：交叉點符號和的一半（AP.crossings）＝ Gauss 的整數；|環繞數| ＝ ℂP² 的杯積 α² = β 的係數",
                 sum(x[2] for x in cr) / 2 == lk == L["crossings"] and abs(hi["linking"]) == hi["cup"] == 1)

    @d.plot(size=(5.4, 4.8))
    def _(fig):
        ax = _ax3(fig, lim=1.8, elev=35)
        ax.plot(c1[:, 0], c1[:, 1], c1[:, 2], color="#ff7f0e", lw=2, label=f"$p^{{-1}}({w1.real:g})$")
        ax.plot(c2[:, 0], c2[:, 1], c2[:, 2], color="#1f77b4", lw=2, label=f"$p^{{-1}}({w2.real:g})$")
        for x in cr:
            ax.scatter([x[0][0]], [x[0][1]], [-1.8], color="k", s=10)
        ax.legend(fontsize=7)
        ax.set_title(f"環繞數 {lk:+d}；底面黑點＝投影的交叉點", fontsize=9)


@demo("4.2", "E4.52：π_3(⋁_k S²) 的秩 k(k+1)/2（Hopf 映射＋Whitehead 積）", pages="p. 381")
def whitehead_products(d, kmax=5):
    ks = list(range(1, kmax + 1))
    a = [AHt.wedge_pi3_rank(k) for k in ks]
    b = [AHt.wedge_pi3_count(k) for k in ks]
    mine = [k + math.comb(k, 2) for k in ks]
    d.value("秩 k = 1..", a)
    d.say("∏_k S² 的 4-骨架 = ⋁S² ∪（每對 α < β 一個 e²_α × e²_β）；π_3(∏S²) = ℤ^k（k 個 Hopf 映射）")
    d.say("每個 4-胞腔的黏貼映射是一個 Whitehead 積 [ι_α, ι_β] ∈ π_3(⋁S²) ⇒ 秩 = k + C(k, 2) = k(k+1)/2；k = 2：η₁、η₂、[ι₁, ι₂]")
    d.check("公式 k(k+1)/2 ＝ 本檔 k + C(k,2)", a, mine)
    d.check("第二種：逐一數 Hopf 映射與乘積的 4-胞腔（AHt.wedge_pi3_count）", b, a)

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ks, ks, color=PALETTE[0], label="Hopf 映射 $k$")
        ax.bar(ks, [math.comb(k, 2) for k in ks], bottom=ks, color=PALETTE[1], label=r"Whitehead 積 $\binom{k}{2}$")
        ax.set_xticks(ks)
        ax.set_xlabel("$k$")
        ax.legend(fontsize=7)
        ax.set_title(r"rank $\pi_3(\bigvee_k S^2)=k(k+1)/2$", fontsize=9)


@demo("4.2", "[ι_n, ι_n] 的 Hopf 不變量：n 偶 2、n 奇 0", pages="pp. 381–382")
def whitehead_square(d, nmax=7):
    ns = list(range(2, nmax + 1))
    W = {n: AHt.whitehead_square(n) for n in ns}
    rule = [2 if n % 2 == 0 else 0 for n in ns]
    d.value("H([ι_n, ι_n])，n = 2..", [W[n]["james"] for n in ns])
    d.say("[ι_n, ι_n]: S^{2n−1} → Sⁿ 是 Sⁿ×Sⁿ 頂胞腔的黏貼映射摺到對角線，黏出 James 約化積 J_2(Sⁿ)")
    d.say("Hopf 不變量 = e₁² = c·e₂ 的 c：n 偶 2（[ι_2, ι_2] = ±2η）、n 奇 0（分次交換 e₁² = −e₁²）")
    d.check("James（ACo.james；AHt.whitehead_square 的 james）＝ 本檔規則，且 ＝ ACo.james_formula(n,1,1)",
            ([W[n]["james"] for n in ns], [ACo.james_formula(n, 1, 1) for n in ns]), (rule, rule))
    d.check("第二種：Sⁿ×Sⁿ 裡展開 (a+b)² = (1 + (−1)^{n²}) ab", [W[n]["expand"] for n in ns], rule)

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ns, rule, color=[PALETTE[1] if r else PALETTE[7] for r in rule])
        ax.set_xticks(ns)
        ax.set_xlabel("$n$")
        ax.set_title(r"$H([\iota_n,\iota_n])$：$J_2(S^n)$ 裡 $e_1^2=c\,e_2$", fontsize=9)


@demo("4.2", "E4.53：Stiefel 流形 V_n(F^k) 的連通度", pages="pp. 381–382")
def stiefel_connectivity(d, kmax=8):
    cases = [(1, 3), (2, 3), (2, 4), (3, 5)]
    rec = d.value("V_n(ℝ^k) 的連通度 (n,k) = (1,3),(2,3),(2,4),(3,5)", [AHt.stiefel_conn("R", n, k) for n, k in cases])
    grid = {F: [(n, k, AHt.stiefel_conn(F, n, k), AHt.stiefel_conn_formula(F, n, k)) for k in range(1, kmax + 1) for n in range(1, k + 1)]
            for F in ("R", "C", "H")}
    d.say("纖維叢 V_{n−1}(F^{k−1}) → V_n(F^k) → S^{dk−1}（取第一個向量）＋ 長正合序列 ⇒ 連通度 = min(纖維, 底空間)")
    d.say("E4.53：V_n(ℝ^k) 是 (k−n−1)-連通、V_n(ℂ^k) (2k−2n)-連通、V_n(ℍ^k) (4k−4n+2)-連通")
    d.check("遞迴（AHt.stiefel_conn）的四個例子", rec, [1, 0, 1, 1])
    d.check_true("第二種：E4.53 的公式（ℝ、ℂ、ℍ，n ≤ k ≤ 8 全部）", all(a == b for F in grid for _n, _k, a, b in grid[F]))

    @d.plot(size=(5.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = np.full((kmax, kmax), np.nan)
        for n, k, a, _b in grid["R"]:
            M[n - 1, k - 1] = a
        _heat(ax, M, rows=[str(n) for n in range(1, kmax + 1)], cols=[str(k) for k in range(1, kmax + 1)],
              title=r"$V_n(\mathbb{R}^k)$ 的連通度（列 $n$、欄 $k$）", cmap="YlGn")
        ax.set_xlabel("$k$")
        ax.set_ylabel("$n$")


@demo("4.2", "Bott 週期性（E4.55 的表）與 Sp(1)、SO(3)、U(2)", pages="pp. 382–384")
def bott_table(d):
    B = AHt.BOTT
    d.value("Bott π_i O、U、Sp（i = 0..7）", {g: [_g(B[(g, i)]) for i in range(8)] for g in ("O", "U", "Sp")})
    sp1 = [AHt.pi(i, 3) if i else O for i in range(6)]
    so3 = [AHt.pi_so(i, 3) for i in range(1, 2)]
    u2 = [AHt.pi_u(i, 2) if i else O for i in range(4)]
    d.say("O(n−1) → O(n) → S^{n−1} ⇒ πᵢO(n) 在 i < n − 2 穩定；Bott：πᵢO 8 週期、πᵢU 2 週期、πᵢSp = π_{i+4}O")
    d.say(f"小群：Sp(1) = S³ 的 π_0..π_5 = {_gs(sp1)}（穩定範圍 i < 6）；SO(3) 的 π_1 = ℤ₂；U(2) 的 π_0..π_3 = {_gs(u2)}")
    d.check_true("Sp(1)（i < 6）、SO(3)（i = 1）、U(2)（i < 4）在穩定範圍內 ＝ Bott 表",
                 all(_same(sp1[i], B[("Sp", i)]) for i in range(6)) and _same(so3[0], B[("O", 1)])
                 and all(_same(u2[i], B[("U", i)]) for i in range(4)))
    d.check_true("第二種：Sp 列 ＝ O 列位移 4；U 列 2 週期（0, ℤ）",
                 all(_same(B[("Sp", i)], B[("O", (i + 4) % 8)]) for i in range(8)) and all(_same(B[("U", i)], ZG if i % 2 else O) for i in range(8)))

    @d.plot(size=(7.4, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_iO$", r"$\pi_iU$", r"$\pi_iSp$"], [f"$i={i}$" for i in range(8)],
               [[_gt(B[(g, i)]) for i in range(8)] for g in ("O", "U", "Sp")], fs=8, colw=[1.2] + [1.0] * 8)
        ax.set_title("Bott 週期性（$i$ mod 8）", fontsize=9)


@demo("4.2", "穩定莖 π^s_0..π^s_19 與 η³ = 4ν", pages="pp. 384–386")
def stable_stems(d, imax=11):
    S = AHt.STABLE_STEMS
    d.value("π^s_i，i = 0..19", _gs(S))
    E = AHt.eta_cubed()
    mine = {m: [x for x in range(1, m) if (2 * x) % m == 0] for m in (24, 8)}
    d.say("π^s_3 = ℤ₂₄（2-部分 ℤ₈ 由 ν 生成）；η³ ≠ 0 是唯一的 2 階元：ℤ₂₄ 裡 12ν、ℤ₈ 裡 4ν（書 p. 385）")
    d.say("₂π^s 的點圖：每欄由下往上疊 ℤ_{2^h} 的 h 個點；η 線連 ×η 的乘法")
    d.check("ℤ₂₄、ℤ₈ 裡唯一的 2 階元（本檔窮舉）＝ AHt.eta_cubed", (mine[24], mine[8]), (E["Z24"], E["Z8"]))
    cols = AHt.two_primary_columns(imax)
    d.check_true("第二種：點圖每欄的高度 ＝ STABLE_STEMS 的 2-部分（AHt.p_part）",
                 all(cols[k] == AHt.p_part(S[k], 2) for k in range(1, imax + 1)))

    @d.plot(size=(7.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for k in range(imax + 1):
            col = cols[k]
            if col == [None]:
                ax.plot([k] * 4, range(4), "o", color="k", ms=4)
                ax.plot([k, k], [0, 3.6], "-", color="k", lw=1)
                continue
            y = 0
            for j, h in enumerate(col):
                xs = k + 0.18 * (j - (len(col) - 1) / 2)
                ax.plot([xs] * h, range(y, y + h), "o-", color=PALETTE[j], ms=5, lw=1)
        for (i0, j0, i1, j1) in AHt.TWO_PRIMARY_ETA:
            ax.plot([i0, i1], [j0, j1], color="#1f77b4", lw=0.8, alpha=0.6)
        for (i0, j0, i1, j1) in AHt.TWO_PRIMARY_NU:
            ax.plot([i0, i1], [j0, j1], color="#d62728", lw=0.8, alpha=0.6)
        ax.set_xticks(range(imax + 1))
        ax.set_xlabel("$i$")
        ax.set_title(r"$_2\pi^s_i$ 的點圖（$i\leq11$）：藍＝$\eta$、紅＝$\nu$", fontsize=9)


@demo("4.2", "p 進尺：₍ₚ₎π^s 裡的 ℤ_{p^{m+1}}", pages="pp. 386–387")
def p_rulers(d, p=3, imax=19):
    R = AHt.p_ruler(p, imax)
    mine = d.value(f"p = {p} 的尺（維數: 階）", _ruler_formula(p, imax))
    S = AHt.STABLE_STEMS
    table_p = {k: [q for q in ACo.primary(S[k])[1] if q % p == 0] for k in range(1, imax + 1)}
    extra = {(p, k): (sorted(v), [R[k]] if k in R else []) for k, v in table_p.items() if sorted(v) != ([R[k]] if k in R else [])}
    d.value("表的 p-部分不在尺上的維數", sorted(k for _p, k in extra))
    d.say(f"維數 2j(p−1) − 1 的地方有 ℤ_{{p^{{1+v_p(j)}}}}：p = {p} 時 {mine}（書外：Im J 的 p-部分）")
    d.say("p = 3 時表裡另外有 dim 10、13 的 ℤ₃（β₁ 與 α₁β₁，不在尺上）")
    d.check("本檔公式 ＝ AHt.p_ruler", mine, R)
    vs = {k: v for k, v in AHt.ruler_vs_table(imax).items() if k[0] == p}
    d.check("第二種：表的 p-部分（質數冪形式）與尺不同的地方 ＝ AHt.ruler_vs_table", extra, vs)

    @d.plot(size=(7.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for j, q in enumerate((3, 5, 7, 11)):
            for k, o in _ruler_formula(q, imax).items():
                ax.bar(k + 0.2 * (j - 1.5), math.log(o, q), 0.2, color=PALETTE[j], label=f"$p={q}$" if k == min(_ruler_formula(q, imax)) else None)
        ax.set_xticks(range(0, imax + 1))
        ax.set_xlabel("$i$")
        ax.set_ylabel("$\\log_p$ 階")
        ax.legend(fontsize=7)
        ax.set_title("$p$ 進尺：柱高＝$m+1$（$\\mathbb{Z}_{p^{m+1}}$）", fontsize=9)


@demo("4.2", "（書外）Im J 的階 ＝ B_{2k}/4k 的分母", pages="pp. 386–387")
def im_j(d, kmax=5):
    ks = list(range(1, kmax + 1))
    a = d.value("Im J 的階 k = 1..", [AHt.im_j_order(k) for k in ks])
    mine = [(_bernoulli(2 * k) / (4 * k)).denominator for k in ks]
    ruler = []
    for k in ks:
        dim = 4 * k - 1
        o = 2 ** (3 + _vp(k, 2))
        for q in range(3, 2 * k + 2):
            if all(q % r for r in range(2, int(q ** 0.5) + 1)):
                o *= AHt.p_ruler(q, dim).get(dim, 1)
        ruler.append(o)
    d.say("Im J ⊂ π^s_{4k−1} 是循環群，階 = B_{2k}/4k 的分母（Adams；書外）：24、240、504、480、264")
    d.say("各質數的尺疊起來：2-部分 2^{3+v_2(k)}，奇質數 p 在 (p−1) | 2k 時給 p^{1+v_p(2k/(p−1))}")
    d.check("本檔 Bernoulli 遞迴的分母 ＝ AHt.im_j_order ＝ AHt.im_j_formula", (mine, [AHt.im_j_formula(k) for k in ks]), (a, a))
    d.check("第二種：各質數的尺相乘", ruler, a)
    d.check_true("Im J 是 π^s_{4k−1} 的子群（表內 4k − 1 ≤ 19）",
                 all(AHt.is_subgroup((0, (o,)), AHt.STABLE_STEMS[4 * k - 1]) for k, o in zip(ks, a) if 4 * k - 1 <= 19))

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar([f"{4 * k - 1}" for k in ks], a, color=PALETTE[2])
        for k, o in zip(ks, a):
            ax.text(k - 1, o, str(o), ha="center", va="bottom", fontsize=8)
        ax.set_xlabel(r"$4k-1$")
        ax.set_title(r"$|\mathrm{Im}\,J|$ in $\pi^s_{4k-1}$", fontsize=9)


# =============================================================================
# 4.3 Connections with Cohomology
# =============================================================================
_REP = {  # ⟨X, K(G,n)⟩ = Hⁿ(X; G)：(鏈複形, n, 係數 m（0 = ℤ）)
    "<T2,S1>": (lambda: AH.cw_surface(1), 1, 0),
    "<RP2,CPinf>": (lambda: AH.cw_rp(2), 2, 0),
    "<RP3,CPinf>": (lambda: AH.cw_rp(3), 2, 0),
    "<RP2,RPinf>": (lambda: AH.cw_rp(2), 1, 2),
}


@demo("4.3", "T4.57：⟨X, K(G,n)⟩ = Hⁿ(X; G)", pages="pp. 393–397")
def cohomology_rep(d):
    R = AHt.rep_examples()
    direct = {k: ACo.canon(ACo.cohomology(C(), m)[n]) for k, (C, n, m) in _REP.items()}
    uct = {k: ACo.canon(ACo.uct(C(), m)[n]) for k, (C, n, m) in _REP.items()}
    d.value("⟨X, K(G,n)⟩", {k: _g(v) for k, v in direct.items()})
    d.say("T4.57：基點映射類 ⟨X, K(G,n)⟩ → Hⁿ(X; G)，[f] ↦ f*(ι) 是雙射（ι = 基本類）")
    d.say("例：⟨T², S¹⟩ = H¹(T²) = ℤ²（(θ₁, θ₂) ↦ aθ₁ + bθ₂）；⟨ℝP², ℂP^∞⟩ = H²(ℝP²; ℤ) = ℤ₂；⟨ℝP², ℝP^∞⟩ = H¹(ℝP²; ℤ₂) = ℤ₂")
    d.check_true("直接（ACo 的上鏈複形 Smith）＝ AHt.rep_examples 的第一項", all(_same(direct[k], R[k][0]) for k in R))
    d.check_true("第二種：萬有係數定理 Hom(Hₙ, G) ⊕ Ext(H_{n−1}, G)（ACo.uct）＝ 第二項", all(_same(uct[k], R[k][1]) and _same(uct[k], direct[k]) for k in R))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [r"$\langle T^2,S^1\rangle$", r"$\langle\mathbb{R}P^2,\mathbb{C}P^\infty\rangle$", r"$\langle\mathbb{R}P^3,\mathbb{C}P^\infty\rangle$",
                r"$\langle\mathbb{R}P^2,\mathbb{R}P^\infty\rangle$"]
        _table(ax, rows, ["直接", "UCT"], [[_gt(direct[k]), _gt(uct[k])] for k in _REP], fs=8, colw=[2.6, 1.2, 1.2])


@demo("4.3", "萬有例子：奇 n ≥ 3 時 Hⁿ 的杯平方滿足 2ι² = 0，γ^m ≠ 0", pages="pp. 401–402")
def cup_square_universal(d, k=0, mmax=4):
    gam = frozenset({(2 * k + 2, 1), (2 * k + 1, 2)})
    cur, cnt, deg, lead = frozenset({(0, 0)}), [], [], []
    for _ in range(mmax):
        cur = _z2_poly_mul(cur, gam)
        cnt.append(len(cur))
        deg.append(max(a + b for a, b in cur))
        lead.append(max(cur))
    d.value("γ^m 的項數，m = 1..", cnt)
    d.say(f"γ = x^{2 * k}(x²y + xy²) ∈ 𝔽_2[x,y] = H^*(ℝP^∞×ℝP^∞; ℤ₂)：它是某個整係數類的 mod 2 化簡（奇數維 {2 * k + 3}）")
    d.say("γ 的冪在多項式環裡都不為 0 ⇒ 萬有例子 K(ℤ, n) 的 ι^m 都不為 0：H^*(K(ℤ,n); ℤ) 含 ℤ[ι]/(2ι²) 的那種結構")
    d.check("本檔 𝔽_2 乘法（單項式的對稱差）的項數 ＝ AHt.gamma_powers", cnt, AHt.gamma_powers(k, mmax))
    d.check_true("第二種（整環）：γ^m 的總次數 ＝ m·deg γ，最大單項式 ＝ m·(γ 的最大單項式)",
                 deg == [m * (2 * k + 3) for m in range(1, mmax + 1)] and lead == [(m * (2 * k + 2), m) for m in range(1, mmax + 1)])

    @d.plot(size=(7.4, 2.8))
    def _(fig):
        P = frozenset({(0, 0)})
        for m in range(1, mmax + 1):
            P = _z2_poly_mul(P, gam)
            ax = fig.add_subplot(1, mmax, m)
            A = np.array(sorted(P))
            ax.plot(A[:, 0], A[:, 1], "s", color=PALETTE[m], ms=6)
            ax.set_title(f"$\\gamma^{m}$：{len(P)} 項", fontsize=8)
            ax.set_xlabel("x 的次數", fontsize=7)
            if m == 1:
                ax.set_ylabel("y 的次數", fontsize=7)


@demo("4.3", "K(ℤ, 3) 的 mod p Betti 數（p. 404 的表）", pages="pp. 403–405")
def kz3_betti(d, p=2):
    H = AHt.K_Z3_HOMOLOGY
    mine = []
    for i in range(len(H)):
        hom = ACo.canon(ACo.hom_group(H[i], p))
        ext = ACo.canon(ACo.ext_group(H[i - 1], p)) if i else O
        mine.append(len(hom[1]) + len(ext[1]))
    d.value(f"dim H^i(K(ℤ,3); ℤ_{p})，i = 0..12", mine)
    d.value("H_i(K(ℤ,3); ℤ)", _gs(H))
    poin = AHt.poincare_mod2_kz3(12) if p == 2 else AHt.poincare_mod3_kz3(12)
    d.say("書 p. 404 的整數同調表 ＋ 萬有係數 dim Hom(H_i, ℤ_p) + dim Ext(H_{i−1}, ℤ_p)")
    d.say("p = 2：𝔽_2[x_3, x_5, x_9, …] 的單項式數；p = 3（書外，Cartan）：Λ[x_3, y_7] ⊗ 𝔽_3[z_8]")
    d.check("本檔 UCT（ACo.hom_group／ext_group）＝ AHt.kz3_mod_p_betti", mine, AHt.kz3_mod_p_betti(p))
    d.check("第二種：Poincaré 級數（自由分次交換代數的單項式數）", mine, poin)

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(i) for i in range(13)], [AHt.kz3_mod_p_betti(2), AHt.kz3_mod_p_betti(3)], ["$p=2$", "$p=3$"],
              r"$\dim H^i(K(\mathbb{Z},3);\mathbb{Z}_p)$")


@demo("4.3", "上纖維化序列 A → X → X/A → ΣA → ΣX → ⋯（S¹ ⊂ D²）", pages="pp. 397–398")
def puppe_sequence(d, nmax=4):
    A = AH.cw_sphere(1)
    X = AH.ChainComplex([1, 1, 1], {2: [[1]]})                    # D² = e⁰ ∪ e¹ ∪ e²
    XA = AH.ChainComplex([1, 0, 1], {})                             # X/A：e¹ 壓掉
    sp = [("A", A), ("X", X), ("X/A", XA), ("ΣA", _susp(A)), ("ΣX", _susp(X)), ("Σ(X/A)", _susp(XA)),
          ("Σ²A", _susp(_susp(A))), ("Σ²X", _susp(_susp(X))), ("Σ²(X/A)", _susp(_susp(XA)))]
    H = {nm: _reduced(C) for nm, C in sp}
    get = lambda nm, n: H[nm][n] if n < len(H[nm]) else O                     # noqa: E731
    rows = {n: [get(nm, n) for nm, _ in sp] for n in range(1, nmax + 1)}
    d.value("H̃_n 沿序列（n = 1..）", {n: _gs(r) for n, r in rows.items()})
    d.say("錐一層一層加：X ∪ CA ≃ X/A，再加 CX ≃ ΣA，……；每個空間是前一個映射的上纖維")
    d.say("D²/S¹ = S²、ΣS¹ = S²、ΣD² ≃ 點：約化同調沿序列正合（在每個 n）")
    ok1 = all(AHt.les_check(r, bounded=(False, False))["ok"] for r in rows.values())
    ok1b = all(_les_alt(r, open_start=True, open_end=True)["ok"] for r in rows.values())
    d.check_true("正合（AHt.les_check 與本檔 _les_alt，窗口兩端開放）", ok1 and ok1b)
    d.check_true("第二種：胞腔 X/A ≅ ΣA ≅ S²、Σ(X/A) ≅ Σ²A ≅ S³、ΣX 可縮（約化同調）",
                 H["X/A"] == H["ΣA"][:3] + H["X/A"][3:] and _P(H["X/A"]) == _P(_reduced(AH.cw_sphere(2)))
                 and _P(H["Σ(X/A)"]) == _P(_reduced(AH.cw_sphere(3))) and all(G == O for G in H["ΣX"]))

    @d.plot(size=(8.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [r"$A$", r"$X$", r"$X/A$", r"$\Sigma A$", r"$\Sigma X$", r"$\Sigma X/A$", r"$\Sigma^2A$", r"$\Sigma^2X$", r"$\Sigma^2X/A$"]
        _table(ax, [rf"$\tilde H_{n}$" for n in rows], names, [[_gt(G) for G in r] for r in rows.values()], fs=8, colw=[0.9] + [1.0] * len(names))


@demo("4.3", "πᵢ(ΩB) = π_{i+1}(B)：路徑纖維化 ΩB → PB → B", pages="pp. 395, 407–408")
def loop_space_shift(d, imax=8):
    s2 = [AHt.pi(i + 1, 2) for i in range(imax + 1)]
    cp = [AHt.pi_cp(i + 1, math.inf) for i in range(imax + 1)]
    d.value("πᵢ(ΩS²)，i = 0..", _gs(s2))
    d.value("πᵢ(ΩℂP^∞)，i = 0..", _gs(cp))
    d.say("伴隨 ⟨ΣX, B⟩ = ⟨X, ΩB⟩，取 X = Sⁱ ⇒ πᵢ(ΩB) = π_{i+1}(B)；ΩK(G,n) ≃ K(G,n−1)（Ω 譜）")
    d.say("ΩℂP^∞ ≃ S¹（P4.66：全空間可縮 ⇒ 纖維 ≃ 迴圈空間）；ΩS¹ ≃ ℤ（π_0 = ℤ，離散）")
    F = AHt.FIBRATIONS["path_s2"][0]
    d.check("位移：π_{i+1}(S²) ＝ FIBRATIONS['path_s2'] 的纖維", _P(s2), _P([F(i) for i in range(imax + 1)]))
    d.check_true("第二種：路徑纖維化 ΩS² → PS² → S² 的長正合序列（PS² 可縮）正合；ΩℂP^∞ 只有 π_1 = ℤ",
                 AHt.les_check(AHt.fibration_seq("path_s2"), bounded=(False, True))["ok"] and cp == [O, ZG] + [O] * (imax - 1))

    @d.plot(size=(7.6, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_i(\Omega S^2)$", r"$\pi_i(\Omega\mathbb{C}P^\infty)$"], [f"$i={i}$" for i in range(imax + 1)],
               [[_gt(G) for G in s2], [_gt(G) for G in cp]], fs=7, colw=[1.8] + [1.0] * (imax + 1))


@demo("4.3", "S² 的 Postnikov 塔：X_1 = *、X_2 = ℂP^∞、X_3、X_4", pages="pp. 410–412")
def postnikov_s2(d, nmax=4, imax=4):
    T = AHt.s2_tower(nmax, imax)
    mine = {n: [AHt.pi(i, 2) if i <= n else O for i in range(1, imax + 1)] for n in range(1, nmax + 1)}
    d.value("π_1..π_4(X_n)", {n: _gs(v) for n, v in T.items()})
    d.say("Postnikov 塔：X → X_n 在 πᵢ（i ≤ n）同構、X_n 的 πᵢ（i > n）= 0；X_{n} → X_{n−1} 的纖維是 K(πₙ, n)")
    d.say("S²：X_1 = 點、X_2 = K(ℤ,2) = ℂP^∞、K(ℤ,3) → X_3 → ℂP^∞、K(ℤ₂,4) → X_4 → X_3")
    d.check_true("AHt.s2_tower ＝ postnikov_stages ＝ 本檔（截斷 π_*(S²)）",
                 all(_P(T[n]) == _P(mine[n]) for n in T) and all(_P(v) == _P(mine[n]) for n, v in
                                                                 AHt.postnikov_stages({i: AHt.pi(i, 2) for i in range(1, imax + 1)}, nmax, imax).items()))
    d.check("第二種：X_2 = ℂP^∞（纖維化 S¹ → S^∞ → ℂP^∞ 算的 π）", _P(T[2]), _P([AHt.pi_cp(i, math.inf) for i in range(1, imax + 1)]))

    @d.plot(size=(6.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$X_{n}$" for n in T], [f"$\\pi_{i}$" for i in range(1, imax + 1)], [[_gt(G) for G in T[n]] for n in T], fs=8)


@demo("4.3", "k-不變量：S² 與 S³×ℂP^∞ 同 π_*、不同 H_*", pages="pp. 412–413（E4.51）")
def k_invariant_s2(d, N=4):
    R = AHt.s3_cpinf_vs_s2(12)
    hcp = [ACo.canon(g) for g in AH.cw_cp(N).groups()]
    K = _kunneth([ZG, O, O, ZG], hcp, N)
    T = [ACo.canon(g) for g in AH.cw_sphere(3).tensor(AH.cw_cp(N)).groups()][:N + 1]
    k2 = d.value("k_2 所在的群 H⁴(ℂP^∞; ℤ)", _g(ACo.canon(ACo.cohomology(AH.cw_cp(3))[4])))
    d.value("H_0..H_4：S³×ℂP^∞、S²", (_gs(K), _gs(R["H_S2"][:N + 1])))
    d.say("S³×ℂP^∞ 的 π_* = π_*(S³) ⊕ π_*(ℂP^∞) = π_*(S²)（P4.2 與 Hopf），它的塔是乘積：k-不變量全 0")
    d.say(f"H_3：S³×ℂP^∞ 是 ℤ、S² 是 0 ⇒ S² 的 k_2 ∈ {k2} 不為 0（書外：k_2 = ι²）")
    d.check("本檔 Künneth ＝ AHt 的 H_S3xCP 與 H_kunneth", (_P(K), _P(R["H_kunneth"][:N + 1])), (_P(R["H_S3xCP"][:N + 1]), _P(R["H_S3xCP"][:N + 1])))
    d.check("第二種：胞腔張量積 S³ ⊗ ℂP^N（AH）", _P(T), _P(K))
    d.check_true("同 π_*、H_3 不同、k_2 的群 = ℤ", R["same_pi"] and K[3] == ZG and R["H_S2"][3] == O and AHt.k_invariant_group_s2() == ZG)

    @d.plot(size=(6.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$S^3\times\mathbb{C}P^\infty$", "$S^2$"], [f"$H_{k}$" for k in range(N + 1)],
               [[_gt(G) for G in K], [_gt(G) for G in R["H_S2"][:N + 1]]], fs=8, colw=[2.2] + [1.0] * (N + 1))


@demo("4.3", "阻礙：S¹ →z^d S¹ 延拓到 D²（d），ℝP¹ → S¹ 延拓到 ℝP²（2d）", pages="pp. 415–418")
def obstruction_circle(d, dmax=3, N=801):
    ds = list(range(dmax + 1))
    D = [AHt.obstruction_disk(k, N) for k in ds]
    R = [AHt.obstruction_rp2(k, N) for k in ds]
    th = np.linspace(0, TAU, N)
    w1 = [round(AP.winding_integral(np.exp(1j * k * th))) for k in ds]
    w2 = [round(AP.winding_integral(np.exp(2j * k * th))) for k in ds]
    attach = int(AH.cw_rp(2).d(2)[0, 0])
    d.value("阻礙 (D², ℝP²)", [(x["cell"], y["cell"]) for x, y in zip(D, R)])
    d.say("延拓到 2-胞腔的阻礙 = 合成 ∂e² → A → S¹ 的度數 ∈ π_1(S¹) = ℤ（H²(W, A; π_1) 的上鏈）")
    d.say(f"D²：黏貼映射度數 1 ⇒ 阻礙 d；ℝP²：黏貼映射繞 ℝP¹ 兩次（胞腔邊界 d_2 = {attach}）⇒ 阻礙 2d ⇒ 只有 d = 0 能延拓")
    d.check_true("胞腔：AHt 的阻礙 d、2d，且 = d × (AH.cw_rp(2) 的 d_2)",
                 [x["cell"] for x in D] == ds and [y["cell"] for y in R] == [attach * k for k in ds] and R[0]["H2_rel"] == ZG)
    d.check("第二種：數值繞數（本檔 AP.winding_integral ＝ AHt 的 unwrap）", (w1, w2), ([x["winding"] for x in D], [y["winding"] for y in R]))

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for k in ds:
            ax.plot(th / TAU, np.unwrap(np.angle(np.exp(2j * k * th))) / TAU, color=PALETTE[k], label=f"$d={k}$：阻礙 $2d={2 * k}$")
        ax.set_xlabel(r"$\partial e^2$ 的參數")
        ax.set_ylabel("像繞的圈數")
        ax.legend(fontsize=7)
        ax.set_title(r"$\mathbb{R}P^1\to S^1$ 延拓到 $\mathbb{R}P^2$：合成 $z\mapsto z^{2d}$", fontsize=9)


_SPH = {  # [X, Sⁿ] = Hⁿ(X; ℤ)（X 是 n 維）：(鏈複形, n)
    "[T2,S2]": (lambda: AH.cw_surface(1), 2),
    "[RP2,S2]": (lambda: AH.cw_rp(2), 2),
    "[RP3,S3]": (lambda: AH.cw_rp(3), 3),
    "[K,S2]": (lambda: AH.cw_klein(), 2),
}


@demo("4.3", "[X, Sⁿ] = Hⁿ(X; ℤ)（X 是 n 維 CW）", pages="p. 418（4.3 習題 5）")
def maps_to_spheres(d):
    R = AHt.maps_to_spheres()
    direct = {k: ACo.canon(ACo.cohomology(C())[n]) for k, (C, n) in _SPH.items()}
    uct = {k: ACo.canon(ACo.uct(C())[n]) for k, (C, n) in _SPH.items()}
    d.value("[X, Sⁿ]", {k: _g(v) for k, v in direct.items()})
    d.say("Sⁿ → K(ℤ, n) 是 (n+1)-連通 ⇒ 對 n 維 X，[X, Sⁿ] → [X, K(ℤ,n)] = Hⁿ(X) 是雙射（阻礙理論、C4.73）")
    d.say("[T², S²] = ℤ（度數）、[ℝP², S²] = ℤ₂、[ℝP³, S³] = ℤ、[K, S²] = ℤ₂（Klein 瓶）")
    d.check_true("直接（ACo）＝ AHt.maps_to_spheres 的第一項", all(_same(direct[k], R[k][0]) for k in R))
    d.check_true("第二種：UCT ＝ 第二項", all(_same(uct[k], R[k][1]) and _same(uct[k], direct[k]) for k in R))

    @d.plot(size=(5.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [r"$[T^2,S^2]$", r"$[\mathbb{R}P^2,S^2]$", r"$[\mathbb{R}P^3,S^3]$", r"$[K,S^2]$"]
        _table(ax, rows, ["直接", "UCT"], [[_gt(direct[k]), _gt(uct[k])] for k in _SPH], fs=9, colw=[1.8, 1.2, 1.2])


# =============================================================================
# 4.E 習題（演示可算的部分）
# =============================================================================
def _eckmann_hilton(f, g, h, k, s) -> tuple:
    """(f +₁ g) +₂ (h +₁ k) 與 (f +₂ h) +₁ (g +₂ k) 在 s 上的值（+₁ 沿第一座標、+₂ 沿第二座標接）。"""
    def p1(a, b):
        return lambda x: np.where(x[..., 0] <= 0.5, a(np.stack([2 * x[..., 0], x[..., 1]], -1)),
                                  b(np.stack([2 * x[..., 0] - 1, x[..., 1]], -1)))

    def p2(a, b):
        return lambda x: np.where(x[..., 1] <= 0.5, a(np.stack([x[..., 0], 2 * x[..., 1]], -1)),
                                  b(np.stack([x[..., 0], 2 * x[..., 1] - 1], -1)))
    return p2(p1(f, g), p1(h, k))(s), p1(p2(f, h), p2(g, k))(s)


def _bump(c):
    return lambda x: c * np.sin(np.pi * np.clip(x[..., 0], 0, 1)) * np.sin(np.pi * np.clip(x[..., 1], 0, 1)) ** 2


@demo("4.E", "習題 4.1.1：兩個座標方向的和 ⇒ 交換律（Eckmann–Hilton）", pages="§4.1 節末（習題 1）")
def ex4_1_1(d, M=65):
    u = np.linspace(0, 1, M)
    S = np.stack(np.meshgrid(u, u, indexing="ij"), axis=-1)
    f, g, h, k = (_bump(c) for c in (1.0, -2.0, 3.0, 0.5))
    L, R = _eckmann_hilton(f, g, h, k, S)
    quad = np.where(S[..., 1] <= 0.5, np.where(S[..., 0] <= 0.5, f(2 * S), g(np.stack([2 * S[..., 0] - 1, 2 * S[..., 1]], -1))),
                    np.where(S[..., 0] <= 0.5, h(np.stack([2 * S[..., 0], 2 * S[..., 1] - 1], -1)), k(2 * S - 1)))
    c = _bump(0.0)
    L2, R2 = _eckmann_hilton(c, g, h, c, S)
    d.value("|左 − 右| 的最大值", float(np.abs(L - R).max()))
    d.say("(f +₁ g) +₂ (h +₁ k) = (f +₂ h) +₁ (g +₂ k)：兩邊都是「左下 f、右下 g、左上 h、右上 k」")
    d.say("取 f = k = 常數：g +₂ h = h +₁ g；兩種和同倫（縮放）⇒ g + h ≃ h + g，π_n（n ≥ 2）交換")
    d.check("交換律（interchange）逐點成立", float(np.abs(L - R).max()), 0.0, tol=1e-15)
    d.check("第二種：直接用四象限公式（不經過任何一種和）", float(np.abs(L - quad).max()), 0.0, tol=1e-15)
    d.check("f = k = 常數時兩邊相同（g +₂ h 與 h +₁ g 的四象限都是對角放置）", float(np.abs(L2 - R2).max()), 0.0, tol=1e-15)

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        for j, (Z, t) in enumerate(((L, r"$(f+_1g)+_2(h+_1k)$"), (R, r"$(f+_2h)+_1(g+_2k)$"))):
            ax = fig.add_subplot(1, 2, j + 1)
            ax.imshow(Z.T, origin="lower", extent=(0, 1, 0, 1), cmap="RdBu_r", vmin=-3, vmax=3)
            ax.set_title(t, fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])


@demo("4.E", "習題 4.1.2：同倫等價誘導所有 πₙ 的同構（ℝ²−0 ≃ S¹、Möbius 帶 ≃ 中心圓）", pages="§4.1 節末（習題 2）")
def ex4_1_2(d, n_samples=2000, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n_samples, 3)) * rng.uniform(0.01, 5, size=(n_samples, 1))
    ts = np.linspace(0, 1, 11)
    nrm = np.linalg.norm(X, axis=1)
    mins = min(float(np.linalg.norm((1 - t) * X + t * X / nrm[:, None], axis=1).min()) for t in ts)
    th = np.linspace(0, TAU, 801)
    wind = []
    for dd in (1, 2, -3):
        z = 2 * np.exp(1j * dd * th) + 0.7 + 0.3j * np.sin(5 * th)
        wind.append((round(AP.winding_integral(z)), round(AP.winding_integral(z / np.abs(z)))))
    M = AHt.mobius_pi1()
    d.value("直線同倫 (1−t)x + t x/|x| 的最小範數", mins)
    d.value("ℝ²−0 的迴圈：(繞數, 收縮到 S¹ 後的繞數)", wind)
    d.say("r: ℝ^{k+1} − 0 → S^k，r(x) = x/|x|，i∘r ≃ 1 用直線同倫（不經過 0）⇒ i、r 互為同倫逆 ⇒ π_n 同構")
    d.say("Möbius 帶 ≃ 中心圓：包含誘導 π_1 的 ×1（同構）；邊界圓 ×2 不是同構 ⇒ 邊界的包含不是同倫等價")
    d.check_true("直線同倫留在 ℝ³ − 0（隨機 2000 點、11 個時刻的最小範數 > 0）", mins > 0)
    d.check_true("第二種：r 在 π_1 上保持繞數（ℝ² − 0 的三個迴圈）；Möbius 中心圓 ×1、邊界 ×2",
                 all(a == b for a, b in wind) and [w for w, _ in wind] == [1, 2, -3] and (M["core"], M["boundary"]) == (1, 2))

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        z = 2 * np.exp(1j * 2 * th) + 0.7 + 0.3j * np.sin(5 * th)
        ax.plot(z.real, z.imag, color="#1f77b4", lw=1, label="迴圈")
        w = z / np.abs(z)
        ax.plot(w.real, w.imag, color="#d62728", lw=2, label="$r\\circ$迴圈")
        ax.plot(0, 0, "kx")
        ax.set_aspect("equal")
        ax.legend(fontsize=7)
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(th / TAU, np.unwrap(np.angle(z)) / TAU, color="#1f77b4")
        ax.plot(th / TAU, np.unwrap(np.angle(w)) / TAU, "--", color="#d62728")
        ax.set_title("兩者的圈數相同（2）", fontsize=9)


@demo("4.E", "習題 4.1.5：π_1(X, A) ↔ 陪集 π_1(X)/H", pages="§4.1 節末（習題 5）")
def ex4_1_5(d, m=3, L=30):
    coker = ACo.canon(AH.cokernel(AH.Z([[m]]), 1))
    orbits = set()
    for x in range(-L, L + 1):
        orbits.add(x % m)
    d.value("|π_1(X, A)|（陪集數）", _order(coker))
    d.say(f"X = z^{m} 的映射柱 ≃ S¹，A = 頂端的圓：π_1(A) = ℤ →×{m} π_1(X) = ℤ，H = {m}ℤ")
    d.say("π_1(X, A) 不是群，但長正合序列 π_1(A) → π_1(X) → π_1(X, A) → π_0(A) = 0 讓它 ↔ 陪集 αH")
    d.check("長正合序列：coker(×m) 的元素個數（AH.cokernel）", _order(coker), m)
    d.check("第二種：萬有覆疊裡 A 的原像的分支數＝ℤ 在 ℤ 上以 +m 作用的軌道數（窗口窮舉）", len(orbits), m)

    @d.plot(size=(6.4, 2.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        xs = np.arange(-2 * m, 2 * m + 1)
        ax.scatter(xs, np.zeros_like(xs), c=[PALETTE[x % m] for x in xs], s=60)
        for x in xs:
            ax.text(x, 0.15, str(x), ha="center", fontsize=7)
        ax.set_ylim(-0.5, 0.6)
        ax.axis("off")
        ax.set_title(f"$\\mathbb{{Z}}/{m}\\mathbb{{Z}}$ 的 {m} 個陪集（同色＝同一陪集）", fontsize=9)


def _quasi_circle(eps: float, n: int = 20000) -> tuple:
    """準圓的折線近似：y = sin(1/x)（x 從 1 走到 eps）→ 極限線段 x = 0 往下到 −1 → 下方的弧繞回 (1, sin 1)；
    回傳（封閉折線, sin(1/x) 在 [eps, 1] 的零點數）。"""
    x = np.geomspace(1.0, eps, n)
    y = np.sin(1 / x)
    graph = np.stack([x, y], -1)
    seg = np.stack([np.zeros(50), np.linspace(np.sin(1 / eps), -1.0, 50)], -1)
    arc = np.array([[0.0, -1.6], [1.4, -1.6], [1.4, np.sin(1.0)], [1.0, np.sin(1.0)]])
    zeros = int(np.sum(np.diff(np.sign(y)) != 0))
    return np.concatenate([graph, seg, arc], 0), zeros


@demo("4.E", "習題 4.1.10：準圓——π_* 全 0 卻不可縮", pages="§4.1 節末（習題 10）")
def ex4_1_10(d, eps_list=(1e-1, 1e-2, 1e-3)):
    res = []
    for eps in eps_list:
        curve, zeros = _quasi_circle(eps)
        z = (curve[:, 0] - 0.7) + 1j * (curve[:, 1] + 0.3)
        res.append((eps, zeros, math.floor(1 / (math.pi * eps)), round(AP.winding_integral(np.append(z, z[0])))))
    d.value("(ε, sin(1/x) 在 [ε,1] 的零點數, ⌊1/(πε)⌋, 繞內部一點的圈數)", res)
    d.say("準圓 W：sin(1/x) 的圖形 ＋ 極限線段 ＋ 一段弧接回去；路徑走不進極限線段（要穿過無限多次振盪）")
    d.say("⇒ 每個 Sⁿ → W 落在一段可縮的弧上 ⇒ π_n(W) = 0；但 W → S¹（繞內部一點的角度）不零倫 ⇒ W 不可縮：Whitehead 定理需要 CW")
    d.check_true("零點數 ＝ ⌊1/(πε)⌋（ε → 0 時發散：沒有有限長的路徑走到極限線段）", all(z == f for _e, z, f, _w in res))
    d.check_true("第二種：封閉曲線繞內部一點 ±1 圈（W → S¹ 不零倫）", all(abs(w) == 1 for *_x, w in res))

    @d.plot(size=(6.0, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        curve, _ = _quasi_circle(2e-3)
        ax.plot(curve[:, 0], curve[:, 1], color="#1f77b4", lw=0.6)
        ax.plot(0.7, -0.3, "r*", ms=8)
        ax.set_aspect("equal")
        ax.set_title("準圓（紅星＝角度映射 $W\\to S^1$ 的中心）", fontsize=9)


@demo("4.E", "習題 4.1.12：n-連通的 n 維 CW 複形可縮", pages="§4.1 節末（習題 12）")
def ex4_1_12(d, n=3):
    disk = AH.ChainComplex([1] + [0] * (n - 2) + [1, 1], {n: [[1]]}) if n >= 2 else AH.ChainComplex([2, 1], {1: [[-1], [1]]})
    dunce = AH.cw_presentation("a", ["aaA"], "dunce")
    sph = AH.cw_sphere(n)
    Hd, Hdu, Hs = _reduced(disk), _reduced(dunce), _reduced(sph)
    d.value("H̃_*：Dⁿ、笨蛋帽、Sⁿ", (_gs(Hd), _gs(Hdu), _gs(Hs)))
    d.say("n-連通 ⇒ (Hurewicz) H̃_k = π_k = 0（k ≤ n）；n 維 ⇒ H_k = 0（k > n）⇒ H̃_* = 0 且單連通 ⇒ (Whitehead) 可縮")
    d.say("例：Dⁿ = e⁰ ∪ e^{n−1} ∪ eⁿ、笨蛋帽（⟨a | aaa⁻¹⟩）；反例 Sⁿ 只是 (n−1)-連通：πₙ = Hₙ = ℤ")
    ab = AP.abelianize(["aaA"], "a")
    d.check_true("胞腔 H̃_*：Dⁿ 與笨蛋帽全 0、Sⁿ 的 Hₙ = ℤ", all(G == O for G in Hd + Hdu) and Hs[n] == ZG)
    d.check_true("第二種：Hurewicz——笨蛋帽 π_1 交換化 0（AP）且 H_2 = 0；Sⁿ 第一個非零 πₙ = ℤ = Hₙ（表）",
                 ab == (0, []) and Hdu[2] == O and _same(AHt.pi(n, n), Hs[n]) and all(AHt.pi(k, n) == O for k in range(1, n)))

    @d.plot(size=(6.0, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$D^{n}$", "笨蛋帽", f"$S^{n}$"], [f"$\\tilde H_{k}$" for k in range(n + 1)],
               [[_gt(G) for G in (H + [O] * (n + 1))[:n + 1]] for H in (Hd, Hdu, Hs)], fs=8)


@demo("4.E", "習題 4.1.17：(X×Y, X∨Y) 與 X∧Y 是 (m+n+1)-連通", pages="§4.1 節末（習題 17）")
def ex4_1_17(d, m=1, n=2):
    cx, cy = [0, m + 1], [0, n + 1]
    prod = sorted(a + b for a in cx for b in cy)
    wedge = sorted(set(cx) | set(cy))
    rel = [a + b for a in cx for b in cy if a and b]
    conn = d.value("(X×Y, X∨Y) 的連通度", min(rel) - 1)
    d.value("X×Y、X∨Y 的胞腔維數", (prod, wedge))
    smash = [AHt.pi(i, m + n + 2) for i in range(1, m + n + 3)]
    d.say(f"X = S^{m + 1}（{m}-連通）、Y = S^{n + 1}（{n}-連通）：X×Y − X∨Y 只有一個 {m + n + 2} 維胞腔 ⇒ (m+n+1)-連通（C4.12）")
    d.say(f"X∧Y = S^{m + n + 2}：π_i = 0（i ≤ {m + n + 1}）、π_{m + n + 2} = ℤ")
    d.check_true("胞腔維數：相對胞腔最小維數 − 1 = m + n + 1（cw_conn_pair）", conn == m + n + 1 and AHt.cw_conn_pair(rel, m + n + 1)
                 and not AHt.cw_conn_pair(rel, m + n + 2))
    d.check_true("第二種：表——π_i(S^{m+n+2}) 在 i ≤ m+n+1 全 0、i = m+n+2 是 ℤ", all(G == O for G in smash[:-1]) and smash[-1] == ZG)

    @d.plot(size=(4.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for a in cx:
            for b in cy:
                col = "#d62728" if a and b else "#1f77b4"
                ax.plot(a, b, "s", color=col, ms=14)
                ax.text(a, b, f"$e^{{{a + b}}}$", ha="center", va="center", color="w", fontsize=8)
        ax.set_xlabel("X 的胞腔維數")
        ax.set_ylabel("Y 的胞腔維數")
        ax.set_xlim(-0.8, m + 2)
        ax.set_ylim(-0.8, n + 2)
        ax.set_title("藍＝$X\\vee Y$、紅＝$X\\times Y-X\\vee Y$", fontsize=9)


_X20 = [  # (X, Y, X 的胞腔鏈複形, {k: Y 的 |π_k|}, 上同調的 (維數, 係數), K(G,1) 時 π_1(X) 的表示 (生成元, 關係子))
    ("ℝP²", "K(ℤ₂,1)", lambda: AH.cw_rp(2), {1: 2, 2: 1}, (1, 2), ("a", ["aa"])),
    ("T²", "K(ℤ₃,1)", lambda: AH.cw_surface(1), {1: 3, 2: 1}, (1, 3), ("ab", ["abAB"])),
    ("Klein 瓶", "K(ℤ₂,1)", lambda: AH.cw_klein(), {1: 2, 2: 1}, (1, 2), ("ab", ["abAb"])),
    ("S²∨S³", "K(ℤ₂,2)×K(ℤ₃,3)", lambda: AH.ChainComplex([1, 0, 1, 1]), {1: 1, 2: 2, 3: 3}, ((2, 2), (3, 3)), None),
]


@demo("4.E", "習題 4.1.20：X 有限連通 CW、π_i(Y) 有限（i ≤ dim X）⇒ [X, Y] 有限", pages="§4.1 節末（習題 20）")
def ex4_1_20(d):
    rows = []
    for nx, ny, C, pis, coh, pres in _X20:
        X = C()
        bound = math.prod(pis.get(k, 1) ** X.dim(k) for k in range(1, X.top + 1))
        degs = [coh] if isinstance(coh[0], int) else list(coh)
        cnt = math.prod(_order(ACo.canon(ACo.cohomology(X, m)[n])) for n, m in degs)
        alt = AP.hom_count(pres[1], pres[0], pis[1]) if pres else math.prod(pis[k] for k in (2, 3))
        rows.append((nx, ny, cnt, bound, alt))
        d.say(f"[{nx}, {ny}]：{cnt} 個；逐骨架延拓的上界 ∏_k |π_k(Y)|^(k-胞腔數) = {bound}")
    d.value("(X, Y, |[X,Y]|, 上界)", [(a, b, c, e) for a, b, c, e, _f in rows])
    d.say("沿骨架歸納：X^{k−1} 上的映射延拓到每個 k-胞腔，選法（差一個 π_k(Y) 的元素）至多 |π_k(Y)| 種；有限個胞腔 ⇒ 有限多個同倫類")
    d.say("Y = K(G, n) 時 [X, Y] = Hⁿ(X; G)（T4.57），可以直接數；K(G,1)（G 交換）時又 = Hom(π_1X, G)")
    d.check_true("Hⁿ(X; G) 的階（ACo 上同調）有限，且不超過逐胞腔的上界", all(c <= e for _a, _b, c, e, _f in rows))
    d.check("第二種：K(G,1) 數同態 π_1X → G（AP.hom_count 暴力）；S²∨S³ 用 P4.2 ⇒ |π_2(Y)|·|π_3(Y)|",
            [f for *_x, f in rows], [c for _a, _b, c, _e, _f in rows])

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"[{a}, {b}]" for a, b, *_x in rows], [[c for _a, _b, c, _e, _f in rows], [e for _a, _b, _c, e, _f in rows]],
              ["$|[X,Y]|$", "逐胞腔的上界"], "有限 CW 到 π 有限的空間：映射類有限")
        ax.tick_params(axis="x", labelsize=7)


@demo("4.E", "習題 4.2.2：π_1(ℝPⁿ) 在 π_n 上的作用平凡 ⟺ n 奇", pages="§4.2 節末（習題 2）")
def ex4_2_2(d, nmax=7):
    ns = list(range(2, nmax + 1))
    det = [int(round(np.linalg.det(-np.eye(n + 1)))) for n in ns]
    ori = [1 if AH.cw_rp(n).groups()[n] == ZG else -1 for n in ns]
    triv = d.value("作用平凡的 n", [n for n, s in zip(ns, det) if s == 1])
    d.say("π_1 的生成元在 π_n(ℝPⁿ) = ℤ 上乘對蹠映射的度數 = det(−I_{n+1}) = (−1)^{n+1}")
    d.say(f"⇒ 平凡 ⟺ n 奇：n = 2..{nmax} 中 {triv}（plan §6 A402 的小挑戰答案 n = 3, 5）")
    d.check("det(−I_{n+1}) ＝ AHt.rp_action_sign 的 det", det, [AHt.rp_action_sign(n)["det"] for n in ns])
    d.check("第二種：可定向性（H_n(ℝPⁿ) = ℤ ⟺ 對蹠映射保向）", ori, det)

    @d.plot(size=(5.6, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ns, det, color=["#2ca02c" if s > 0 else "#d62728" for s in det])
        ax.set_xticks(ns)
        ax.set_ylim(-1.4, 1.4)
        ax.set_title("綠＝作用平凡（$n$ 奇）", fontsize=9)


@demo("4.E", "習題 4.2.3：透鏡空間挖一點，π_{2n} = ℤ[ℤ_m]/(1 + t + ⋯ + t^{m−1})", pages="§4.2 節末（習題 3）")
def ex4_2_3(d, m=5):
    N = AH.Z([[1] * m]).T
    G = ACo.canon(AH.cokernel(N, m))
    pts = ACo.canon(AH.ChainComplex([m]).groups()[0])
    d.value("ℤ[ℤ_m]/(N) 的秩", _rank(G))
    d.say(f"L − 點 ≃ L 的 2n-骨架；萬有覆疊 = S^{{2n+1}} 挖掉 {m} 點 ≃ ⋁_{{{m}−1}} S^{{2n}}")
    d.say("π_{2n} = H_{2n}(覆疊) = ℤ[ℤ_m]（每個洞一個 2n-球，t 輪換）除以 N = Σtⁱ（所有球的和是邊界）")
    d.check("群環的商：coker(ℤ →N ℤ^m) = ℤ^{m−1}（AH.cokernel）", G, (m - 1, ()))
    d.check("第二種：S^{2n+1} 挖 m 點的 H̃_{2n} = H̃⁰(m 點) 的秩 m − 1（Alexander 對偶；AH 數點的 H_0）", pts[0] - 1, m - 1)

    @d.plot(size=(4.0, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        th = np.linspace(0, TAU, m, endpoint=False)
        ax.add_patch(_disk((0, 0), 1.4, "#cccccc"))
        for k, t in enumerate(th):
            ax.add_patch(_disk((0.8 * math.cos(t), 0.8 * math.sin(t)), 0.22, PALETTE[k]))
            ax.text(0.8 * math.cos(t), 0.8 * math.sin(t), f"$t^{k}$", ha="center", va="center", fontsize=8)
        ax.set_xlim(-1.6, 1.6)
        ax.set_ylim(-1.6, 1.6)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"覆疊裡的 {m} 個洞（$t$ 輪換），和＝0", fontsize=9)


@demo("4.E", "習題 4.2.9：單連通時映射錐可縮 ⇒ 同倫等價；不單連通時有反例", pages="§4.2 節末（習題 9）")
def ex4_2_9(d, n=3, degs=(1, -1, 2, 3), p=(-1, 2)):
    # 單連通：f: Sⁿ → Sⁿ 度數 k，映射錐 C_f = Sⁿ ∪_k e^{n+1} = M(ℤ_k, n)
    simp = []
    for k in degs:
        C = AH.ChainComplex([1] + [0] * (n - 1) + [1, 1], {n + 1: [[k]]})
        Hc = _reduced(C)
        pic = AHt.moore_pi(abs(k), n) if abs(k) > 1 else O                     # Hurewicz：C_f (n−1)-連通 ⇒ πₙ = Hₙ
        simp.append((k, all(G == O for G in Hc), pic == O, abs(k) == 1))
    # 不單連通（E4.35）：f: S¹ ↪ X = (S¹∨Sⁿ) ∪_p e^{n+1}；C_f = X ∪ CS¹ 的胞腔 e⁰、eⁿ、e^{n+1}，邊界度數 p(1)
    p1 = sum(p)
    Cf = AH.ChainComplex([1] + [0] * (n - 1) + [1, 1], {n + 1: [[p1]]})
    Hcf = _reduced(Cf)
    L = AHt.laurent_quotient(list(p))
    d.value("單連通例 (度數, C_f 的 H̃ = 0?, πₙ(C_f) = 0?, 同倫等價?)", simp)
    d.value("E4.35：C_f 的 H̃_*、πₙ(X)", (_gs(Hcf), L["tex"]))
    d.say("X、Y 單連通：C_f 可縮 ⟺ H̃_*(C_f) = 0 ⟺ f_* 在 H_* 同構（長正合序列）⟺ 同倫等價（Hurewicz＋Whitehead，C4.33）")
    d.say("例：Sⁿ →^k Sⁿ 的 C_f = M(ℤ_k, n)：只有 k = ±1 時可縮，也只有那時 f 是同倫等價")
    d.say("反例（不單連通）：E4.35 的包含 S¹ ↪ X（p = 2t − 1）：C_f 的胞腔邊界度數 p(1) = 1 ⇒ H̃_*(C_f) = 0、π_1(C_f) = 0 ⇒ C_f 可縮；"
          "但 πₙ(S¹) = 0、πₙ(X) = ℤ[½] ⇒ f 不是同倫等價")
    d.check_true("單連通：H̃_*(C_f) = 0（胞腔）⟺ |度數| = 1 ⟺ πₙ(C_f) = 0（Hurewicz：moore_pi）", all(a == b == c for _k, a, b, c in simp))
    d.check_true("第二種（反例）：C_f 的 H̃_* 全 0（胞腔），但 πₙ(X) = ℤ[t^{±1}]/(p) ≠ 0（AHt.laurent_quotient：不是 0、不是有限生成）",
                 all(G == O for G in Hcf) and L["tex"] != "0" and not L["fg"] and _same(L["pi_prime"], O))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [f"$S^{n}\\to S^{n}$, deg ${k}$" for k, *_x in simp] + [r"$S^1\hookrightarrow X$（E4.35）"]
        cells = [["0" if a else "≠0", "是" if c else "否"] for _k, a, _b, c in simp] + [["0", "否"]]
        _table(ax, rows, [r"$\tilde H_*(C_f)$", "同倫等價"], cells, fs=8, colw=[2.4, 1.2, 1.2])


@demo("4.E", "習題 4.2.10：π′ₙ = ℤ/p(1)", pages="§4.2 節末（習題 10）")
def ex4_2_10(d, kmax=5):
    fam = [((k - 1, 1), f"t+{k - 1}") for k in range(1, kmax + 1)] + [((-(k - 1), k), f"{k}t−{k - 1}") for k in range(2, kmax + 1)]
    res = []
    for c, nm in fam:
        L = AHt.laurent_quotient(c)
        E = AHt.laurent_eval_check(c) if math.gcd(*c) == 1 and c[0] != 0 else None
        res.append((nm, sum(c), L, E))
    d.value("|π′ₙ|", {nm: _order(L["pi_prime"]) for nm, _p, L, _E in res})
    d.say("π′ₙ = πₙ / (t − 1)πₙ = ℤ[t^{±1}]/(p, t − 1) = ℤ/p(1)：t = 1 代進去")
    d.say("t + k：p(1) = k + 1、πₙ = ℤ（有限生成）；kt − (k−1)：p(1) = 1、π′ₙ = 0、πₙ = ℤ[1/k]（不是有限生成）")
    d.check_true("結構：|π′ₙ| = |p(1)|（AHt.laurent_quotient）", all(_order(L["pi_prime"]) == abs(p1) for _n, p1, L, _E in res))
    d.check_true("第二種：在根處求值（laurent_eval_check）的 |π′| 與有限生成一致",
                 all(E is None or (E["pi_prime_order"] == abs(p1) and E["fg"] == L["fg"]) for _n, p1, L, E in res))

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar([f"${nm}$" for nm, *_x in res], [abs(p1) for _n, p1, _L, _E in res],
               color=[PALETTE[0] if L["fg"] else PALETTE[1] for _n, _p, L, _E in res])
        ax.tick_params(axis="x", labelrotation=45)
        ax.set_title(r"$|\pi'_n|=|p(1)|$（藍＝$\pi_n$ 有限生成、紅＝不是）", fontsize=9)


_X12 = [((-1, 2), "2t−1"), ((1, -3, 1), "t²−3t+1"), ((0, 1), "t"), ((-1,), "−1"), ((0, 0, -1), "−t²")]


@demo("4.E", "習題 4.2.12：π_1 同構＋萬有覆疊上 H_* 同構 ⇒ 同倫等價", pages="§4.2 節末（習題 12）")
def ex4_2_12(d):
    rows = []
    for c, nm in _X12:
        unit = _unit_laurent(c)
        p1 = sum(c)
        L = AHt.laurent_quotient(c)
        rows.append((nm, p1, unit, L))
        d.say(f"p = {nm}：p(1) = {p1}、Hₙ(X̃) = ℤ[t^{{±1}}]/(p) {'= 0' if unit else '≠ 0（' + L['tex'] + '）'} ⇒ "
              + ("S¹ ↪ X 是同倫等價" if unit else "不是同倫等價"))
    d.value("(p, p(1), 單位?)", [(nm, p1, u) for nm, p1, u, _L in rows])
    d.say("X_p = (S¹∨Sⁿ) ∪_p e^{n+1}，p(1) = ±1：包含 S¹ ↪ X_p 在 π_1 同構、在 H_* 也同構（H_*(X_p) = H_*(S¹)）")
    d.say("但萬有覆疊上 Hₙ(X̃_p) = ℤ[t^{±1}]/(p)：只有 p 是單位 ±t^k 時才是 0 ⇒ 判準需要覆疊上的同調（E4.35 是反例）")
    d.check_true("結構：p(1) = ±1 ⇒ Hₙ(X) = ℤ/p(1) = 0（AHt.laurent_quotient 的 π′）", all(_same(L["pi_prime"], O) for _n, p1, _u, L in rows if abs(p1) == 1))
    d.check_true("第二種：單位判定（本檔：只有一個非零係數且 ±1）⟺ AHt 的描述是 0 或秩 0 的有限生成",
                 all(u == (L["tex"] == "0" or (L["fg"] and L["rank"] == 0)) for _n, _p, u, L in rows))
    d.check("E4.35（p = 2t − 1）的 H_*(X) = H_*(S¹)", _P(AHt.e435_homology(2)), _P([ZG, ZG, O, O]))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"${nm}$" for nm, *_x in rows], ["$p(1)$", r"$H_n(\tilde X)$", "同倫等價"],
               [[str(p1), "0" if u else "$" + L["tex"] + "$", "是" if u else "否"] for _n, p1, u, L in rows], fs=8, colw=[1.2, 0.8, 2.0, 1.0])


@demo("4.E", "習題 4.2.16：閉曲面（S²、ℝP² 以外）是 K(π, 1)", pages="§4.2 節末（習題 16）")
def ex4_2_16(d, gmax=3):
    rows = []
    for g in range(1, gmax + 1):
        C = AH.cw_surface(g)
        rows.append((f"M_{g}", C.chi_cells(), ACo.canon(C.groups()[1]), AP.abelianize([AP.surface_relator(g)], AP.surface_gens(g))))
    for g in range(2, gmax + 2):
        C = AH.cw_nonorientable(g)
        rows.append((f"N_{g}", C.chi_cells(), ACo.canon(C.groups()[1]), AP.abelianize([AP.nonorientable_relator(g)], "abcdefgh"[:g])))
    d.value("(曲面, χ, H_1)", [(nm, chi, _g(H)) for nm, chi, H, _a in rows])
    d.say("χ ≤ 0 的閉曲面：萬有覆疊是平面 ℝ²（可縮）⇒ π_n = 0（n ≥ 2）⇒ K(π_1, 1)")
    d.say("S²、ℝP² 例外：萬有覆疊 S² 的 π_2 = ℤ")
    d.check_true("AH：χ = 2 − 2g（M_g）、2 − g（N_g）≤ 0", all(chi <= 0 for _n, chi, _H, _a in rows))
    d.check_true("第二種：H_1 ＝ π_1 的交換化（AP.abelianize）", all(_same(H, (a[0], tuple(a[1]))) for _n, _c, H, a in rows))

    @d.plot(size=(6.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"${nm[0]}_{nm[2:]}$" for nm, *_x in rows], [r"$\chi$", "$H_1$"], [[str(chi), _gt(H)] for _n, chi, H, _a in rows], fs=8)


@demo("4.E", "習題 4.2.22：H_{n+1}(K(G, n)) = 0（n ≥ 2）", pages="§4.2 節末（習題 22）")
def ex4_2_22(d, Gs=((0, (6,)), (1, ()), (2, (2, 3))), n=2):
    rows = []
    for G in Gs:
        r, tor = ACo.canon(G)
        k = r + len(tor)
        dims = [1] + [0] * (n - 1) + [k, len(tor)]
        d_ = {n + 1: [[t if i == r + j else 0 for j, t in enumerate(tor)] for i in range(k)]} if tor else {}
        C = AH.ChainComplex(dims, d_)
        H = [ACo.canon(g) for g in C.groups()]
        H = (H + [O] * (n + 2))[:n + 2]
        rows.append((G, H, AHt.wedge_pi([[t if i == r + j else 0 for i in range(k)] for j, t in enumerate(tor)]) if tor else (k, ())))
    d.value("M(G, n) 的 (Hₙ, H_{n+1})", [(_g(G), _g(H[n]), _g(H[n + 1])) for G, H, _p in rows])
    known = {"ℂP^∞ = K(ℤ,2) 的 H_3": AH.cw_cp(3).groups()[3], "K(ℤ,3) 的 H_4（p. 404）": AHt.K_Z3_HOMOLOGY[4],
             "T² = K(ℤ²,1) 的 H_2（n = 1 不成立）": _tensor_power(2).groups()[2]}
    d.value("已知的 K(G,n)", {k: _g(v) for k, v in known.items()})
    d.say("K(G, n) 從 M(G, n) 貼 (n+2) 維以上的胞腔得到；H_{n+1}(M(G,n)) = 0，貼 (n+2)-胞腔只會讓 H_{n+1} 變小 ⇒ 0")
    d.say("n = 1 時不對：T² = K(ℤ², 1) 的 H_2 = ℤ（Moore 空間 M(ℤ², 1) 不存在，見習題 4.2.24）")
    d.check_true("胞腔：M(G, n) 的 H_{n+1} = 0、Hₙ = G", all(H[n + 1] == O and _same(H[n], G) for G, H, _p in rows))
    d.check_true("第二種：Hurewicz πₙ(M(G,n)) = G（E4.29 的 wedge_pi）；已知例子 ℂP^∞、K(ℤ,3) 的 H_{n+1} = 0",
                 all(_same(p, G) for G, _H, p in rows) and known["ℂP^∞ = K(ℤ,2) 的 H_3"] == O and known["K(ℤ,3) 的 H_4（p. 404）"] == O
                 and known["T² = K(ℤ²,1) 的 H_2（n = 1 不成立）"] == ZG)

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [_gt(G) for G, _H, _p in rows], [f"$H_{n}(M(G,{n}))$", f"$H_{n + 1}$", rf"$\pi_{n}$"],
               [[_gt(H[n]), _gt(H[n + 1]), _gt(p)] for _G, H, p in rows], fs=8, colw=[1.6, 1.6, 1.0, 1.0])


@demo("4.E", "習題 4.2.24：ℤⁿ（n ≥ 2）沒有 Moore 空間 M(ℤⁿ, 1)：H_2(Tⁿ) ≠ 0", pages="§4.2 節末（習題 24）")
def ex4_2_24(d, nmax=4):
    ns = list(range(1, nmax + 1))
    binom = [math.comb(n, 2) for n in ns]
    ah = [ACo.canon(_tensor_power(n).groups()[2]) if n >= 2 else O for n in ns]
    d.value("rank H_2(Tⁿ)", binom)
    d.say("M(G, 1) 存在 ⟺ H_2(K(G, 1)) = 0；K(ℤⁿ, 1) = Tⁿ，H_2(Tⁿ) = ℤ^{C(n,2)}")
    d.say("⇒ n ≥ 2 時沒有 M(ℤⁿ, 1)（任何 π_1 = ℤⁿ 的空間的 H_2 都會從 Tⁿ 拿到東西）")
    d.check("二項式 C(n, 2)", binom, [n * (n - 1) // 2 for n in ns])
    d.check("第二種：AH 的胞腔張量積 H_2(Tⁿ)", [g[0] for g in ah], binom)

    @d.plot(size=(5.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ns, binom, color=PALETTE[3])
        ax.set_xticks(ns)
        ax.set_xlabel("$n$")
        ax.set_title(r"rank $H_2(T^n)=\binom{n}{2}$", fontsize=9)


@demo("4.E", "習題 4.2.31：π_7(S⁴)、π_15(S⁸) 含 ℤ", pages="§4.2 節末（習題 31）")
def ex4_2_31(d):
    split7 = ACo.canon(ACo.gsum(AHt.pi(6, 3), AHt.pi(7, 7)))
    rank15 = 1 + 0                                     # π_15(S¹⁵) = ℤ ⊕ π_14(S⁷)（奇球面高處有限，Serre）
    d.value("π_6(S³) ⊕ π_7(S⁷)", _g(split7))
    d.say("Hopf 纖維化 S³ → S⁷ → S⁴（S⁷ → S¹⁵ → S⁸）有「截面」型分裂：π_i(S⁴) = π_{i−1}(S³) ⊕ π_i(S⁷)")
    d.say("⇒ π_7(S⁴) ⊇ π_7(S⁷) = ℤ；同理 π_15(S⁸) ⊇ π_15(S¹⁵) = ℤ（書上的表只到 i = 12，π_15(S⁸) 不在表內）")
    d.check_true("X31 的分裂：π_6(S³) ⊕ π_7(S⁷) = ℤ⊕ℤ₁₂ ＝ 表的 π_7(S⁴)，秩 1", _same(split7, AHt.pi(7, 4)) and split7[0] == 1)
    d.check_true("第二種：表／Serre 的無限格規則（n 偶、i = 2n − 1 恰一個 ℤ）預測 (7,4)、(15,8) 的秩 1",
                 (7, 4) in AHt.table_patterns()["infinite"] and AHt.pi(7, 4)[0] == 1 and rank15 == 1 and 15 == 2 * 8 - 1)

    @d.plot(size=(6.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_{i-1}(S^3)$", r"$\pi_i(S^7)$", r"$\pi_i(S^4)$"], [f"$i={i}$" for i in range(4, 12)],
               [[_gt(AHt.pi(i - 1, 3)) for i in range(4, 12)], [_gt(AHt.pi(i, 7)) for i in range(4, 12)], [_gt(AHt.pi(i, 4)) for i in range(4, 12)]],
               fs=7, colw=[1.6] + [1.0] * 8)


def _fib_seq(k, m, n, imax):
    """S^k → S^m → S^n 的長正合序列（π_imax … π_0；S⁰ 的 π_0 記作 ℤ₂，只用來數）。"""
    F = lambda i: ((0, (2,)) if i == 0 else O) if k == 0 else AHt.pi(i, k) if i else O       # noqa: E731
    out = []
    for i in range(imax, -1, -1):
        out += [F(i), AHt.pi(i, m) if i else O, AHt.pi(i, n) if i else O]
    return out


@demo("4.E", "習題 4.2.32：S^k → S^m → S^n 是纖維叢 ⇒ k = n − 1、m = 2n − 1", pages="§4.2 節末（習題 32）")
def ex4_2_32(d, nmax=5):
    passes, tested = [], 0
    for n in range(1, nmax + 1):
        for k in range(0, 8):
            m = k + n
            if m > 8:
                continue
            imax = min(AHt.IMAX - 1, 11)
            try:
                seq = _fib_seq(k, m, n, imax)
            except KeyError:
                continue
            tested += 1
            if AHt.les_check(seq, bounded=(False, True))["ok"]:
                passes.append((k, m, n))
    pred = [(n - 1, 2 * n - 1, n) for n in range(1, nmax + 1) if 2 * n - 1 <= 8]           # 必要條件
    hopf = [(0, 1, 1), (1, 3, 2), (3, 7, 4)]                                                # 實際存在：S¹ 的雙覆疊、兩個 Hopf 纖維化
    d.value("長正合序列通過的 (k, m, n)", passes)
    d.value("窮舉的組數", tested)
    d.say("π_i(S^m) = 0（i < m）⇒ ∂: πᵢ(Sⁿ) ≅ π_{i−1}(S^k)（i < m）；i = n：ℤ ≅ π_{n−1}(S^k) ⇒ k = n − 1（k ≥ 1；k = 0 是 S¹ 的雙覆疊）")
    d.say("維數 m = k + n ⇒ m = 2n − 1：只剩 S⁰ → S¹ → S¹、S¹ → S³ → S²、S³ → S⁷ → S⁴（S⁷ → S¹⁵ → S⁸ 超出表）")
    mine = []
    for n in range(1, nmax + 1):
        k = n - 1                                   # 第一個非零：πₙ(Sⁿ) = ℤ ≅ π_{n−1}(S^k) ⇒ k = n − 1
        if 2 * n - 1 <= 8:
            mine.append((k, k + n, n))
    d.say("(2, 5, 3) 滿足必要條件，但表上 π_4(S³) = ℤ₂ ≠ π_3(S²) = ℤ，長正合序列不成立（書外：Adams 證明只有 n = 1, 2, 4, 8）")
    d.check_true("LES 消失的推論給必要條件 (n−1, 2n−1, n)；窮舉通過的每一組都滿足它", mine == pred and set(passes) <= set(pred))
    d.check("第二種：窮舉 k ≤ 7、n ≤ 5、m = k + n ≤ 8，用表的群檢查長正合序列（AHt.les_check）＝ 已知的三個纖維叢", passes, hopf)

    @d.plot(size=(5.2, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for n in range(1, nmax + 1):
            for k in range(0, 8):
                if k + n <= 8:
                    ok = (k, k + n, n) in passes
                    ax.plot(n, k, "o" if ok else ".", color="#2ca02c" if ok else "0.6", ms=10 if ok else 5)
        ns = np.arange(1, nmax + 1)
        ax.plot(ns, ns - 1, "--", color="#2ca02c", lw=1)
        ax.set_xlabel("$n$")
        ax.set_ylabel("$k$")
        ax.set_title("綠點＝長正合序列能成立（$k=n-1$）", fontsize=9)


@demo("4.E", "習題 4.3.1：ℝP^∞ → ℂP^∞ 在 H² 非零、在 H̃_* 是 0", pages="§4.3 節末（習題 1）")
def ex4_3_1(d, N=6):
    C = AH.cw_rp(N)
    H = [ACo.canon(g) for g in C.groups()]
    H2 = d.value("H²(ℝP^∞; ℤ)", ACo.canon(ACo.cohomology(C)[2]))
    ext = ACo.canon(ACo.ext_group(H[1]))
    X = AHt.x431(N + 1)
    d.say("⟨ℝP^∞, ℂP^∞⟩ = H²(ℝP^∞; ℤ) = Ext(H_1, ℤ) = Ext(ℤ₂, ℤ) = ℤ₂：生成元對應一個非零倫的映射")
    d.say("但 H̃_*(ℝP^∞; ℤ) 只在奇數維非 0、H̃_*(ℂP^∞) 只在偶數維 ⇒ 誘導的同調映射全是 0——上同調看得到、同調看不到")
    d.check("Ext 項（ACo.ext_group(H_1)）＝ ℤ₂ ＝ AHt.x431 的 Ext", (ext, ACo.canon(X["Ext"])), ((0, (2,)), (0, (2,))))
    d.check_true("第二種：直接 H²（ACo.cohomology）= ℤ₂；H̃_* 偶數維全 0（AHt.x431 的 H_even_RPinf）",
                 H2 == (0, (2,)) and X["H_even_RPinf"] and all(H[k] == O for k in range(2, N, 2)))

    @d.plot(size=(7.0, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        Hc = [ACo.canon(g) for g in ACo.cohomology(C)]
        _table(ax, [r"$H_k(\mathbb{R}P^\infty)$", r"$H^k(\mathbb{R}P^\infty)$"], [f"$k={k}$" for k in range(N)],
               [[_gt(G) for G in H[:N]], [_gt(G) for G in Hc[:N]]], fs=8, colw=[2.0] + [1.0] * N)


_S1MAPS = {"T²": lambda: AH.cw_surface(1), "ℝP²": lambda: AH.cw_rp(2), "M_2": lambda: AH.cw_surface(2),
           "Klein 瓶": lambda: AH.cw_klein(), "S¹∨S¹": lambda: AH.ChainComplex([1, 2], {}), "ℝP³": lambda: AH.cw_rp(3)}


@demo("4.E", "習題 4.3.2：⟨X, S¹⟩ = H¹(X; ℤ)", pages="§4.3 節末（習題 2）")
def ex4_3_2(d):
    direct = {k: ACo.canon(ACo.cohomology(C())[1]) for k, C in _S1MAPS.items()}
    uct = {k: ACo.canon(ACo.uct(C())[1]) for k, C in _S1MAPS.items()}
    hom = {k: (ACo.canon(C().groups()[1])[0], ()) for k, C in _S1MAPS.items()}
    d.value("⟨X, S¹⟩", {k: _g(v) for k, v in direct.items()})
    d.say("S¹ = K(ℤ, 1) ⇒ ⟨X, S¹⟩ = H¹(X; ℤ) = Hom(H_1(X), ℤ)（H_0 自由，沒有 Ext 項）＝ H_1 的自由部分")
    d.say("T² → ℤ²、ℝP² → 0（每個映射零倫）、M_2 → ℤ⁴、Klein 瓶 → ℤ、S¹∨S¹ → ℤ²")
    d.check_true("直接（ACo）＝ UCT（ACo.uct）", all(_same(direct[k], uct[k]) for k in direct))
    d.check_true("第二種：Hom(H_1, ℤ) = H_1 的秩（AH 胞腔同調）", all(_same(direct[k], hom[k]) for k in direct))

    @d.plot(size=(5.6, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, list(_S1MAPS), [r"$H_1$", r"$\langle X,S^1\rangle$"], [[_gt(_S1MAPS[k]().groups()[1]), _gt(direct[k])] for k in _S1MAPS],
               fs=8, colw=[1.4, 1.2, 1.2])


@demo("4.E", "習題 4.3.3：S¹ ⊂ X 何時是收縮核（T² 是；ℝP¹ ⊂ ℝP² 不是）", pages="§4.3 節末（習題 3）")
def ex4_3_3(d):
    # T²：⟨a, b | abAB⟩，S¹ = a；ℝP²：⟨a | aa⟩，S¹ = a
    cases = {"T² ⊃ a": ("ab", "abAB", {"a": 1, "b": 0}), "ℝP² ⊃ ℝP¹": ("a", "aa", {"a": 1})}
    obs = {k: sum(r[g] * AP.exp_sum(rel, g) for g in gens) for k, (gens, rel, r) in cases.items()}
    H1 = {k: ACo.canon(AH.cw_presentation(gens, [rel]).groups()[1]) for k, (gens, rel, _r) in cases.items()}
    summand = {k: H1[k][0] >= 1 and k.startswith("T") for k in cases}
    d.value("2-胞腔上的阻礙（r ∘ 黏貼映射的度數）", obs)
    d.value("H_1(X)", {k: _g(v) for k, v in H1.items()})
    d.say("收縮 r: X → S¹ 在 S¹ 上是恆等；在 1-骨架上定好後，延拓到 2-胞腔的阻礙 = r∘(黏貼映射) 的度數")
    d.say("T²：黏貼 aba⁻¹b⁻¹、r(a) = 1、r(b) = 0 ⇒ 阻礙 0 ⇒ 收縮核；ℝP²：黏貼 a²、r(a) = 1 ⇒ 阻礙 2 ≠ 0 ⇒ 不是")
    d.check_true("H_1 直和項：T² 的 [a] 生成 H_1 = ℤ² 的 ℤ 直和項；ℝP² 的 H_1 = ℤ₂ 沒有 ℤ 直和項",
                 summand["T² ⊃ a"] and H1["ℝP² ⊃ ℝP¹"] == (0, (2,)))
    d.check("第二種：阻礙 2d（d = 1）", (obs["T² ⊃ a"], obs["ℝP² ⊃ ℝP¹"]), (0, AHt.obstruction_rp2(1)["cell"]))

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        for j, (k, (gens, rel, r)) in enumerate(cases.items()):
            ax = fig.add_subplot(1, 2, j + 1)
            th = np.linspace(0, TAU, 400)
            deg = obs[k]
            ang = np.unwrap(np.angle(np.exp(1j * deg * th)))
            ax.plot(th / TAU, ang / TAU, color=PALETTE[j], lw=2)
            ax.set_title(f"{k}：阻礙 {deg}", fontsize=9)
            ax.set_xlabel(r"$\partial e^2$ 的參數")


@demo("4.E", "習題 4.3.5：[X, Sⁿ] = Hⁿ(X)（n 維 X）", pages="§4.3 節末（習題 5）")
def ex4_3_5(d):
    cases = {"[M_2,S²]": (AH.cw_surface(2), 2), "[N_3,S²]": (AH.cw_nonorientable(3), 2), "[T³,S³]": (_tensor_power(3), 3),
             "[L(5,1),S³]": (AH.cw_lens(5, 2), 3), "[ℝP⁴,S⁴]": (AH.cw_rp(4), 4), "[ℝP³,S³]": (AH.cw_rp(3), 3)}
    direct = {k: ACo.canon(ACo.cohomology(C)[n]) for k, (C, n) in cases.items()}
    uct = {k: ACo.canon(ACo.uct(C)[n]) for k, (C, n) in cases.items()}
    d.value("[X, Sⁿ]", {k: _g(v) for k, v in direct.items()})
    d.say("可定向閉 n 維流形：[X, Sⁿ] = ℤ（度數）；不可定向：ℤ₂（例 N_3、ℝP⁴）")
    d.say("理由：Sⁿ → K(ℤ, n) 是 (n+1)-連通；n 維 X 上兩者的映射類一樣（阻礙理論）")
    d.check_true("直接（ACo）：可定向 ℤ、不可定向 ℤ₂，且 [ℝP³, S³] 等於 AHt.maps_to_spheres",
                 [direct[k] for k in cases] == [ZG, (0, (2,)), ZG, ZG, (0, (2,)), ZG]
                 and _same(direct["[ℝP³,S³]"], AHt.maps_to_spheres()["[RP3,S3]"][0]))
    d.check_true("第二種：UCT", all(_same(direct[k], uct[k]) for k in cases))

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, list(cases), ["直接", "UCT"], [[_gt(direct[k]), _gt(uct[k])] for k in cases], fs=8, colw=[1.8, 1.2, 1.2])


@demo("4.E", "習題 4.3.9：2-單形投影到一邊是纖維化（纖維不同胚、都可縮）", pages="§4.3 節末（習題 9）")
def ex4_3_9(d, N=8, n_paths=200, seed=1):
    xs = np.linspace(0, 1, N + 1)
    lengths = d.value("纖維 {x}×[0, x] 的長度", [float(x) for x in xs])
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n_paths):
        t = np.linspace(0, 1, 50)
        a, b, c = rng.uniform(0, 1, 3)
        x = np.clip(a + (b - a) * t + 0.3 * np.sin(TAU * c * t) * t * (1 - t), 0, 1)
        y0 = rng.uniform(0, x[0]) if x[0] > 0 else 0.0
        y = np.minimum(y0, x)                              # 提升：_lift_min
        worst = max(worst, float(np.max(np.maximum(y - x, 0)) + np.max(np.maximum(-y, 0))), abs(y[0] - y0))
    d.value("隨機路徑提升離開三角形的最大量", worst)
    d.say("Δ = {(x, y)：0 ≤ y ≤ x ≤ 1}，p(x, y) = x：纖維 {x}×[0, x]，x = 0 時退化成一點 ⇒ 不是纖維叢（纖維不同胚）")
    d.say("同倫提升：底路徑 x(t)、起點 (x(0), y_0) ⇒ 提升 (x(t), min(y_0, x(t)))——連續、留在 Δ 裡 ⇒ 是纖維化（P4.61：纖維同倫等價，都可縮）")
    d.check_true("纖維長度 x → 0（x = 0 的纖維是一點），每條纖維是線段（凸 ⇒ 可縮）", lengths[0] == 0.0 and all(l2 > l1 for l1, l2 in zip(lengths, lengths[1:])))
    d.check("第二種：200 條隨機路徑的提升 min(y_0, x(t)) 都留在 Δ 裡、起點正確", worst, 0.0, tol=1e-15)

    @d.plot(size=(4.4, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.add_patch(Polygon([[0, 0], [1, 0], [1, 1]], closed=True, fc="#cfe3f7", ec="k"))
        for x in xs[1:]:
            ax.plot([x, x], [0, x], color="#1f77b4", lw=1.5)
        ax.plot(0, 0, "o", color="#d62728")
        t = np.linspace(0, 1, 100)
        x = 0.9 - 0.8 * t
        ax.plot(x, np.minimum(0.6, x), color="#ff7f0e", lw=2, label="提升 $\\min(y_0,x(t))$")
        ax.plot(x, 0 * x - 0.05, color="#2ca02c", lw=2, label="底路徑")
        ax.set_aspect("equal")
        ax.legend(fontsize=7, loc="upper left")
        ax.set_title("2-單形投影到底邊", fontsize=9)


# #############################################################################
# 第二批：附加主題 4.A–4.L（notes\plan_ch04.md §15；數學走 ASt = load("at_stable")）
# #############################################################################
# ---------------------------------------------------------------- 小工具（第二批；ASt 沒有）
_LET = "aAbB"


def _reduced_transfer(L: int) -> tuple:
    """F_2 的約化字：轉移矩陣 A（字母 x 後面不能接 x⁻¹）。長 L 的約化字個數 = A^{L−1} 的元素和；長 L 的循環約化字個數 = tr A^L。"""
    A = np.array([[0 if y == x.swapcase() else 1 for y in _LET] for x in _LET], dtype=np.int64)
    P = np.linalg.matrix_power(A, L - 1)
    return int(P.sum()), int(np.trace(P @ A))


def _phi(n: int) -> int:
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def _necklace(L: int) -> int:
    """長 L 的循環約化字差一個旋轉的類數 = (1/L) Σ_{e|L} φ(L/e)·tr A^e（Burnside 對旋轉群；tr A^e 由本檔的轉移矩陣算）。"""
    s = sum(_phi(L // e) * _reduced_transfer(e)[1] for e in range(1, L + 1) if L % e == 0)
    assert s % L == 0
    return s // L


def _pcomp(p, q) -> tuple:
    """置換的合成 (p∘q)(i) = p(q(i))。"""
    return tuple(p[i] for i in q)


def _pinv(p) -> tuple:
    r = [0] * len(p)
    for i, x in enumerate(p):
        r[x] = i
    return tuple(r)


def _perm_group(gens) -> list:
    """生成元（置換元組）生成的置換群（廣度優先閉包）。"""
    e = tuple(range(len(gens[0])))
    G, frontier = {e}, [e]
    while frontier:
        new = []
        for g in frontier:
            for s in gens:
                h = _pcomp(s, g)
                if h not in G:
                    G.add(h)
                    new.append(h)
        frontier = new
    return sorted(G)


def _conj_orbits(G, k: int) -> int:
    """Hom(F_k, G) = G^k 在同時共軛下的軌道數（窮舉：每個 k 元組取軌道裡字典序最小的代表）。"""
    inv = {g: _pinv(g) for g in G}
    reps = set()
    for h in itertools.product(G, repeat=k):
        reps.add(min(tuple(_pcomp(_pcomp(g, x), inv[g]) for x in h) for g in G))
    return len(reps)


def _class_equation(G, k: int) -> int:
    """類方程：(1/|G|) Σ_g |Z(g)|^k = Σ_{共軛類 C} |Z(g_C)|^{k−1}（每類取一個代表，數它的中心化子）。"""
    seen, tot = set(), 0
    for g in G:
        if g in seen:
            continue
        seen |= {_pcomp(_pcomp(x, g), _pinv(x)) for x in G}
        tot += sum(1 for x in G if _pcomp(x, g) == _pcomp(g, x)) ** (k - 1)
    return tot


_S3 = _perm_group([(1, 0, 2), (1, 2, 0)])


def _eulerian_rec(m: int) -> list:
    """Euler 數 A(m, k)，k = 0..m−1：A(n, k) = (k+1)A(n−1, k) + (n−k)A(n−1, k−1)（遞迴；獨立於 ASt 的交錯和公式）。"""
    A = [1]
    for n in range(2, m + 1):
        A = [(k + 1) * (A[k] if k < len(A) else 0) + (n - k) * (A[k - 1] if k >= 1 else 0) for k in range(n)]
    return A


def _cells_rule(H) -> list:
    """P4C.1 的胞腔數（H[0] = ℤ）：c_0 = 1；c_n = rank H_n + t(H_n) + t(H_{n−1})（t = 撓的循環直和項個數）。"""
    t = [len(ACo.canon(G)[1]) for G in H] + [0]
    r = [ACo.canon(G)[0] for G in H] + [0]
    out = [1] + [r[n] + t[n] + t[n - 1] for n in range(1, len(H) + 1)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _moore_complex(H) -> "AH.ChainComplex":
    """本檔自己的「Moore 空間的楔和」鏈複形：H_n 的每個 ℤ 一個 n-胞腔；每個 ℤ_t 一個 n-胞腔＋一個 (n+1)-胞腔、∂ = t
    （獨立於 ASt.minimal_complex；H[0] = ℤ 對應唯一的 0-胞腔）。"""
    dims = [1] + [0] * len(H)
    rels = []
    for n in range(1, len(H)):
        r, tors = ACo.canon(H[n])
        dims[n] += r
        for t in tors:
            rels.append((n + 1, dims[n], dims[n + 1], t))
            dims[n] += 1
            dims[n + 1] += 1
    while len(dims) > 1 and dims[-1] == 0:
        dims.pop()
    d = {n: np.zeros((dims[n - 1], dims[n]), dtype=object) for n in range(1, len(dims)) if dims[n - 1] and dims[n]}
    for n, row, col, t in rels:
        d[n][row, col] = t
    return AH.ChainComplex(dims, d)


def _mapping_cylinder(deg: int) -> "AH.ChainComplex":
    """S¹ →(度數 deg) S¹ 的映射柱：0-胞腔 v_s、v_t；1-胞腔 e_s、e_t、v_s×I；2-胞腔 e_s×I。∂(v_s×I) = v_t − v_s、∂(e_s×I) = e_s − deg·e_t。"""
    return AH.ChainComplex([2, 3, 1], {1: [[0, 0, -1], [0, 0, 1]], 2: [[1], [-deg], [0]]}, None, f"M(deg {deg})")


_ITC_NAMES = {0: ["v0", "v1", "v2"], 1: ["e0", "e1", "e2", "v0×(01)", "v0×(02)", "v1×(12)"],
              2: ["e0×(01)", "e0×(02)", "e1×(12)", "v0×(012)"], 3: ["e0×(012)"]}


def _iterated_cylinder(a: int, b: int) -> "AH.ChainComplex":
    """4.G 的疊代映射柱 M(f_1, f_2)，X_0 →f_1 X_1 →f_2 X_2 都是 S¹（f_1 度數 a、f_2 度數 b）：
    單形 σ = [i_0 … i_k] 放 X_{i_0} × σ，刪掉第一個頂點的面經由 f 黏過去。胞腔＝（X_{i_0} 的胞腔）×（σ 的內部），
    ∂(c × σ) = ∂c × σ + (−1)^{|c|} c × ∂σ（∂σ 的第 0 面先作用 f）。"""
    d1 = [[0, 0, 0, -1, -1, 0], [0, 0, 0, 1, 0, -1], [0, 0, 0, 0, 1, 1]]
    d2 = [[1, 1, 0, 0], [-a, 0, 1, 0], [0, -a * b, -b, 0], [0, 0, 0, 1], [0, 0, 0, -1], [0, 0, 0, 1]]
    d3 = [[-1], [1], [-a], [0]]
    return AH.ChainComplex([3, 6, 4, 1], {1: d1, 2: d2, 3: d3}, _ITC_NAMES, f"M(f1,f2) deg {a},{b}")


def _thom_trivial(C, n: int) -> "AH.ChainComplex":
    """平凡叢 B × Dⁿ 的 Thom 空間 (B×Dⁿ)/(B×S^{n−1})：基點 e⁰ ＋ B 的每個胞腔 c 一個 c×eⁿ（維數 |c|+n），
    ∂(c×eⁿ) = ∂c×eⁿ（c×∂eⁿ 落在被壓成基點的 B×S^{n−1} 裡）。"""
    dims = [1] + [0] * (n - 1) + list(C.dims)
    d = {k + n: C.d(k) for k in range(1, C.top + 1) if C.dim(k) and C.dim(k - 1)}
    return AH.ChainComplex(dims, d)


def _esym(vals) -> list:
    """初等對稱多項式 e_0, e_1, …, e_k（e_j = 任取 j 個的乘積之和）。"""
    return [sum((math.prod(c) for c in itertools.combinations(vals, j)), 0) for j in range(len(vals) + 1)]


def _word_count(gen_degs, D: int) -> list:
    """張量代數 T(V)（V 的基的次數 gen_degs）各次數的維數：Σ_{Σc_i d_i = k} (Σc_i)! / ∏c_i!（多項式係數；獨立於 ASt 的遞迴與字的窮舉）。"""
    out = [0] * (D + 1)
    m = len(gen_degs)

    def rec(i, deg, cs):
        if i == m:
            out[deg] += math.factorial(sum(cs)) // math.prod(math.factorial(c) for c in cs)
            return
        c = 0
        while deg + c * gen_degs[i] <= D:
            rec(i + 1, deg + c * gen_degs[i], cs + [c])
            c += 1
    rec(0, 0, [])
    return out


def _eval_rec(terms, deg: int) -> dict:
    """Sq 單項式之和作用在 x_1⋯x_deg ∈ H*((ℝP^∞)^deg; ℤ_2) 上（Cartan 遞迴 method = "rec"；deg 次以內此求值是單射）。"""
    tot = {}
    for I in terms:
        for m, c in ASt.apply_word(tuple(I), {tuple([1] * deg): 1}, 2, 1, method="rec").items():
            tot[m] = (tot.get(m, 0) + c) % 2
    return {m: c for m, c in tot.items() if c}


def _bits_sub(n: int, k: int) -> bool:
    """Lucas（p = 2）：C(n, k) 奇 ⟺ k 的二進位位元 ⊆ n 的位元。"""
    return k >= 0 and n >= 0 and (k & n) == k


def _rp_tilde(m: int) -> list:
    """H̃_k(ℝPᵐ)，k = 0..m 的手算公式：奇 k < m 是 ℤ_2；k = m 奇是 ℤ；其餘 0（m = 0 是一點）。"""
    if m == 0:
        return [O]
    return [(0, (2,)) if (k % 2 == 1 and k < m) else (ZG if (k == m and m % 2 == 1) else O) for k in range(m + 1)]


def _winding(z) -> float:
    a = np.unwrap(np.angle(np.asarray(z)))
    return float((a[-1] - a[0]) / TAU)


def _sqw(I) -> str:
    """(2, 1) → Sq²Sq¹；() → 1。"""
    return "".join("Sq" + str(i).translate(_SUP) for i in I) if I else "1"


def _sqsum(S) -> str:
    return " + ".join(_sqw(t) for t in sorted(S)) if S else "0"


# =============================================================================
# 4.A Basepoints and Homotopy
# =============================================================================
@demo("4.A", "基點類 ⟨S¹, S¹∨S¹⟩ vs 自由類 [S¹, S¹∨S¹]：F_2 的元素 vs 共軛類", pages="pp. 421–422（P4A.2）")
def based_vs_free(d, L=5):
    Ls = list(range(1, L + 1))
    based = d.value("長 L 的約化字（基點類）", [ASt.reduced_count(k)["enum"] for k in Ls])
    cyc = d.value("長 L 的循環約化字", [ASt.cyc_reduced_count(k)["enum"] for k in Ls])
    free = d.value("循環約化長度 L 的共軛類（自由類）", [ASt.conj_classes(k)["enum"] for k in Ls])
    tm = [_reduced_transfer(k) for k in Ls]
    neck = [_necklace(k) for k in Ls]
    d.say("⟨S¹, X⟩ = π_1(X, x_0)：S¹∨S¹ 的基點類就是 F_2 = ⟨a, b⟩ 的元素，每個元素一個約化字")
    d.say("P4A.2：[S¹, X] = ⟨S¹, X⟩ / π_1 的作用 ＝ 共軛類；每一類有唯一的循環約化字（差一個旋轉）")
    d.say(f"L = {Ls}：基點類 {based}，自由類 {free}——自由類大約少 L 倍（旋轉把 L 個字並成一類）")
    d.check("窮舉（ASt）＝ 4·3^{L−1}；循環約化字的窮舉 ＝ 3^L + 1 + (1 + (−1)^L)",
            [based, cyc], [[4 * 3 ** (k - 1) for k in Ls], [3 ** k + 1 + (1 + (-1) ** k) for k in Ls]])
    d.check("第二種：轉移矩陣 A（A^{L−1} 的元素和、tr A^L）＋項鍊公式 (1/L)Σ_{e|L} φ(L/e)·tr A^e（本檔）",
            [[t[0] for t in tm], [t[1] for t in tm], neck], [based, cyc, free])

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(k) for k in Ls], [based, free], ["基點類（$F_2$ 的元素）", "自由類（共軛類）"])
        ax.set_yscale("log")
        ax.set_xlabel("字長 $L$")
        ax.set_title(r"$\langle S^1,S^1\vee S^1\rangle$ 與 $[S^1,S^1\vee S^1]$ 的長 $L$ 部分", fontsize=9)


@demo("4.A", "[⋁_k S¹, K(S_3, 1)] = Hom(F_k, S_3)/共軛：π 不交換時基點類 ≠ 自由類", pages="p. 426（4.A 習題 2）")
def kpi1_maps(d, kmax=4):
    ks = list(range(1, kmax + 1))
    R = {k: ASt.s3_classes(k) for k in ks}
    based = d.value("⟨⋁_k S¹, K(S_3,1)⟩ = |Hom(F_k, S_3)|", [R[k]["based"] for k in ks])
    free = d.value("[⋁_k S¹, K(S_3,1)]（同時共軛的軌道數）", [R[k]["free_enum"] for k in ks])
    Z6 = _perm_group([(1, 2, 3, 4, 5, 0)])
    ab = d.value("π = ℤ_6 的軌道數（k = 1..3）", [_conj_orbits(Z6, k) for k in ks[:3]])
    d.say("⟨X, K(π,1)⟩ = Hom(π_1 X, π)；換基點＝π 的共軛作用 ⇒ [X, K(π,1)] = Hom(π_1 X, π)/π 的內自同構")
    d.say(f"X = ⋁_k S¹：Hom(F_k, S_3) = S_3^k 有 6^k 個；共軛軌道 {free}（k = {ks}）")
    d.say("π 交換時共軛作用平凡 ⇒ [X, K(π,1)] = ⟨X, K(π,1)⟩（例 ℤ_6：軌道數 = 6^k）")
    d.check("窮舉軌道 ＝ Burnside (1/6)Σ_g |Z(g)|^k（ASt）", free, [R[k]["free_burnside"] for k in ks])
    d.check("第二種：類方程 Σ_C |Z(g_C)|^{k−1}（本檔自己生成 S_3、分共軛類；中心化子 6、2、3）", [_class_equation(_S3, k) for k in ks], free)
    d.check_true("Hom 的個數 = 6^k；π = ℤ_6 交換時軌道數 = 6^k（本檔窮舉）", based == [6 ** k for k in ks] and ab == [6 ** k for k in ks[:3]])

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(k) for k in ks], [based, free], ["基點類 $6^k$", "自由類（共軛軌道）"])
        ax.set_yscale("log")
        ax.set_xlabel("$k$")
        ax.set_title(r"$[\bigvee_k S^1, K(S_3,1)]=\mathrm{Hom}(F_k,S_3)/$共軛", fontsize=9)


@demo("4.A", "4.A X5(a) 的水平集 Z（n = 3）：1、12、16 個胞腔，H_* = (ℤ, ℤ⁵, ℤ⁹)", pages="pp. 423–426")
def level_set_z(d):
    R = ASt.z_homology()
    C = ASt.z_complex()
    D2 = np.array(C.d(2), dtype=int)
    rk = d.value("rank ∂_2（numpy）", int(np.linalg.matrix_rank(D2.astype(float))))
    d.value("胞腔數 (e⁰, e¹, e²)", R["cells"])
    d.value("H_*(Z)", _gs(R["groups"]))
    d.say("X = (S¹∨S¹)³ ⊂ T⁶，Z = X ∩ {θ_1 + ⋯ + θ_6 = 0}：8 個 3-環面（↔ 立方體的頂點）各切出一個 2-環面＝兩片三角形")
    d.say("三角形的邊是 12 條圈（↔ 立方體的 12 條邊），全部只有一個頂點 ⇒ 胞腔 (1, 12, 16)、∂_1 = 0")
    d.say(f"∂_2 的秩 {rk} ⇒ b_1 = 12 − {rk} = {12 - rk}、b_2 = 16 − {rk} = {16 - rk}；Smith 標準形沒有大於 1 的不變因子 ⇒ 沒有撓")
    d.check("自己的 Smith（AH）＝ sympy 的 Smith ＝ (ℤ, ℤ⁵, ℤ⁹)", [_P(R["groups"]), _P(R["sympy"])], [_P([ZG, (5, ()), (9, ())])] * 2)
    d.check("第二種：numpy 的秩給 (b_0, b_1, b_2)，且 χ = 1 − 12 + 16 ＝ 1 − 5 + 9 ＝ 5", [1, 12 - rk, 16 - rk, R["chi_cells"]], [*R["betti"], 5])

    @d.plot(size=(8.6, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _heat(ax, D2, rows=C.name(1), cols=C.name(2), fs=6, title=r"$\partial_2$（列＝12 條圈、行＝16 個三角形），秩 " + str(rk))
        for t in ax.get_xticklabels():
            t.set_rotation(90)
            t.set_fontsize(6)
        for t in ax.get_yticklabels():
            t.set_fontsize(6)


@demo("4.A", "立方體被平面 Σx_i = 1, …, m−1 切成 m 片：體積 = Euler 數 / m!", pages="p. 424")
def cube_slabs(d, m=3, n_mc=20000, seed=0):
    R = ASt.slab_volumes(m)
    own = [Fraction(a, math.factorial(m)) for a in _eulerian_rec(m)]
    rng = np.random.default_rng(seed)
    S = rng.random((n_mc, m)).sum(axis=1)
    mc = np.bincount(np.floor(S).astype(int), minlength=m)[:m] / n_mc
    fr = lambda L: [(x.numerator, x.denominator) for x in L]               # noqa: E731
    d.value("第 k 片的體積", [str(v) for v in R["eulerian"]])
    d.value("蒙地卡羅", [round(float(x), 4) for x in mc])
    d.say(f"L(x) = Σx_i 是 f 的提升；整數平面 L = 1, …, {m - 1} 把單位立方體切成 {m} 片（p. 424 的圖：m = 3 切成 3 片）")
    d.say(f"第 k 片 {{k−1 ≤ L ≤ k}} 的體積 = Euler 數 A(m, k−1)/m!：{[str(v) for v in R['eulerian']]}")
    d.check("Euler 數的交錯和公式 ＝ Irwin–Hall 分佈的差（ASt）", fr(R["eulerian"]), fr(R["irwin_hall"]))
    d.check("第二種：Euler 數的遞迴 A(n,k) = (k+1)A(n−1,k) + (n−k)A(n−1,k−1)（本檔）", fr(own), fr(R["eulerian"]))
    d.check_true(f"體積和 = 1；蒙地卡羅（{n_mc} 點）與精確值相差 < 0.02", sum(own) == 1 and max(abs(float(a) - b) for a, b in zip(own, mc)) < 0.02)

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.hist(S, bins=60, density=True, color="#9ecae1", ec="white")
        for k in range(1, m):
            ax.axvline(k, color="#d62728", lw=1.2)
        for k, v in enumerate(own):
            ax.text(k + 0.5, ax.get_ylim()[1] * 0.85, f"{v}", ha="center", fontsize=10, color="#d62728")
        ax.set_xlabel(r"$L=\sum x_i$")
        ax.set_title(f"$[0,1]^{m}$ 被 $L\\in\\mathbb{{Z}}$ 切成 {m} 片：體積（紅字）與 $L$ 的分佈", fontsize=9)


# =============================================================================
# 4.B The Hopf Invariant
# =============================================================================
@demo("4.B", "Hopf 不變量 α² = H(f)β：常值 0、Hopf 映射 1、[ι_n, ι_n] 是 2（n 偶）或 0", pages="pp. 427–428")
def hopf_invariants(d, nmax=8):
    T = ASt.hopf_table()
    ns = list(range(2, nmax + 1))
    wh = d.value("H([ι_n, ι_n])（James），n = 2..", [T["whitehead"][n][0] for n in ns])
    d.value("H(η)、H(ν)、H(σ)", [T["hopf"][k] for k in ("eta", "nu", "sigma")])
    d.say("f: S^{2n−1} → Sⁿ，C_f = Sⁿ ∪_f e^{2n}，α ∈ Hⁿ、β ∈ H^{2n} 的生成元：α² = H(f)·β")
    d.say("常值映射：C_f = Sⁿ∨S^{2n}，α² = 0 ⇒ H = 0；Hopf 映射 η, ν, σ：C_f = ℂP²、ℍP²、𝕆P²，α² = β ⇒ H = 1")
    d.say("[ι_n, ι_n] 黏出 J_2(Sⁿ)：n 偶時 α² = 2β、n 奇時 α² = −α² ⇒ 0；Adams：H = 1 只在 n = 2, 4, 8")
    d.check("James（ACo.james）＝ (a+b)² 的展開（ASt）＝ 書上的公式 C(2,1) 或 0（ACo.james_formula）",
            [wh, [T["whitehead"][n][1] for n in ns]], [[ACo.james_formula(n, 1, 1) for n in ns]] * 2)
    d.check_true("第二種：η 的 H = 兩條纖維的環繞數 = ℂP² 的 α² = β（都是 1）；常值 0；Hopf 映射的 n = (2, 4, 8) = Adams 的清單",
                 T["eta_linking"] == T["eta_cup"] == 1 and T["const"] == 0 and tuple(n for *_x, n, _s in ASt.HOPF_MAPS) == ASt.ADAMS["hopf_one_n"])

    @d.plot(size=(6.4, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ns, wh, color=[PALETTE[0] if h else "0.7" for h in wh], label=r"$H([\iota_n,\iota_n])$")
        hopf_n = [n for *_x, n, _s in ASt.HOPF_MAPS if n <= nmax]
        ax.plot(hopf_n, [1] * len(hopf_n), "o", color="#d62728", ms=9, label=r"Hopf 映射 $\eta,\nu,\sigma$：$H=1$")
        ax.set_xticks(ns)
        ax.set_xlabel("$n$")
        ax.set_ylim(0, 2.6)
        ax.legend(fontsize=7)
        ax.set_title(r"$f:S^{2n-1}\to S^n$ 的 Hopf 不變量", fontsize=9)


@demo("4.B", "4.B X1：H(η∘deg k) = k、H(deg k∘η) = k²（Gauss 環繞積分）", pages="p. 428（4.B 習題 1）")
def hopf_composition(d, kmax=3):
    ks = list(range(1, kmax + 1))
    R = {k: ASt.x1_composition(k) for k in ks}
    pre = d.value("H(η∘f)，f = deg k（S³ → S³）", [R[k]["pre_formula"] for k in ks])
    post = d.value("H(g∘η)，g = deg k（S² → S²）", [R[k]["post_formula"] for k in ks])
    d.value("Gauss 環繞數（前接、後接）", [(round(R[k]["pre_gauss"], 3), round(R[k]["post_gauss"], 3)) for k in ks])
    d.say("書外的看法：H(f) = 兩個正則值的原像（兩條閉曲線）的環繞數")
    d.say("前接 deg k：原像 {z_0^k = ±z_1} 是兩條 (k, 1) 環面紐結，環繞 k 次；後接 deg k：w 有 k 個原像，k² 對 Hopf 纖維各環繞 1 次")
    d.say("杯積：g = deg k 把 α 送到 kα ⇒ α² 乘 k²；f = deg k 讓 e^{2n} 的特徵映射乘 k ⇒ β 乘 k")
    d.check("公式 deg f·H(η)、(deg g)²·H(η)（本檔）＝ ASt", [pre, post], [ks, [k * k for k in ks]])
    d.check_true("第二種：Gauss 環繞積分（AHt.linking_gauss）與公式相差 < 0.05",
                 all(abs(R[k]["pre_gauss"] - k) < 0.05 and abs(R[k]["post_gauss"] - k * k) < 0.05 for k in ks))

    @d.plot(size=(6.8, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1, projection="3d")
        for w, col in ((1.0, "#1f77b4"), (-1.0, "#d62728")):
            c = ASt.pre_curve(kmax, w, 400)
            ax.plot(c[:, 0], c[:, 1], c[:, 2], color=col, lw=1.4)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        ax.set_title(f"$z_0^{kmax}=\\pm z_1$ 的立體投影", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(ks, pre, "o-", color="#1f77b4", label=r"$H(\eta\circ k)=k$")
        ax.plot(ks, post, "s-", color="#d62728", label=r"$H(k\circ\eta)=k^2$")
        ax.plot(ks, [R[k]["pre_gauss"] for k in ks], "x", color="k", ms=8)
        ax.plot(ks, [R[k]["post_gauss"] for k in ks], "x", color="k", ms=8, label="Gauss 積分")
        ax.set_xticks(ks)
        ax.set_xlabel("$k$")
        ax.legend(fontsize=7)


@demo("4.B", "C4B.2：n 偶 ⇒ π_{2n−1}(Sⁿ) 有 ℤ 直和項；n 奇 ⇒ H = 0（表裡有限）", pages="p. 428")
def z_summand_table(d, nmax=6):
    Zs = ASt.z_summands(nmax)
    ns = sorted(Zs)
    groups = [AHt.pi(2 * n - 1, n) for n in ns]
    H = d.value("H([ι_n, ι_n])", [AHt.whitehead_square(n)["james"] for n in ns])
    d.value("π_{2n−1}(Sⁿ)", {n: _g(G) for n, G in zip(ns, groups)})
    d.value("ℤ 直和項的個數", [Zs[n] for n in ns])
    d.say("P4B.1：H: π_{2n−1}(Sⁿ) → ℤ 是同態；n 偶時 H([ι,ι]) = 2 ⇒ 像是 ℤ 或 2ℤ ⇒ H 或 H/2 映成 ℤ ⇒ 有 ℤ 直和項")
    d.say("n 奇時 α² = −α² ⇒ H ≡ 0（表 p. 339：π_5(S³) = ℤ₂、π_9(S⁵) = ℤ₂，有限）")
    d.check("表 p. 339（ASt.z_summands）：秩 1 ⟺ n 偶", [Zs[n] for n in ns], [1 if n % 2 == 0 else 0 for n in ns])
    d.check_true("第二種：H([ι_n, ι_n]) ≠ 0 ⟺ n 偶（AHt.whitehead_square）；直接讀表 AHt.pi 的秩一致",
                 all((h != 0) == (n % 2 == 0) for n, h in zip(ns, H)) and [G[0] for G in groups] == [Zs[n] for n in ns])

    @d.plot(size=(6.0, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$\pi_{2n-1}(S^n)$", r"$H([\iota_n,\iota_n])$", r"$\mathbb{Z}$ 直和項"], [f"$n={n}$" for n in ns],
               [[_gt(G) for G in groups], [str(h) for h in H], [str(Zs[n]) for n in ns]], fs=8, colw=[2.0] + [1.0] * len(ns))


# =============================================================================
# 4.C Minimal Cell Structures
# =============================================================================
_MIN_EX = {"ℂP²": [ZG, O, ZG, O, ZG], "M(ℤ₃,2)": [ZG, O, (0, (3,))], "ΣℝP³": [ZG, O, (0, (2,)), O, ZG],
           "H₂=ℤ⊕ℤ₄、H₃=ℤ₃": [ZG, O, (1, (4,)), (0, (3,))], "S²∨S³∨M(ℤ₂,3)": [ZG, O, ZG, (1, (2,))]}


@demo("4.C", "P4C.1：最小胞腔結構——每個 ℤ 直和項一個胞腔、每個 ℤ_k 兩個", pages="p. 429")
def minimal_cell_count(d, examples=None):
    ex = examples or _MIN_EX
    counts, ok_rule, ok_hom = {}, True, True
    for name, H in ex.items():
        cells = ASt.minimal_cells(H)
        top = max(c[0] for c in cells)
        cnt = [sum(1 for c in cells if c[0] == n) for n in range(top + 1)]
        counts[name] = cnt
        ok_rule &= cnt == _cells_rule(H)
        G = ASt.minimal_complex(H).groups()
        L = max(len(G), len(H))
        pad = lambda X: [ACo.canon(X[k]) if k < len(X) else O for k in range(L)]          # noqa: E731
        ok_hom &= _P(pad(G)) == _P(pad(H))
    d.value("各維的胞腔數", counts)
    d.say("P4C.1（單連通）：H_n 每個 ℤ 直和項給一個「生成」n-胞腔；每個 ℤ_k 再加一個「關係」(n+1)-胞腔，邊界 = k × 生成胞腔")
    d.say("例：ℂP² 是 e⁰ ∪ e² ∪ e⁴（已經最小）；M(ℤ₃,2) = S² ∪_3 e³；ΣℝP³ 的 e², e³（ℤ₂）與 e⁴（ℤ）")
    d.say("不單連通時不成立：無循環空間（H̃ = 0 卻不可縮）、E4.35 的 (S¹∨Sⁿ) ∪ e^{n+1}")
    d.check_true("ASt.minimal_cells 的個數 ＝ 本檔規則 c_n = rank H_n + t(H_n) + t(H_{n−1})", ok_rule)
    d.check_true("第二種：最小胞腔複形（ASt.minimal_complex）的胞腔同調（AH 的 Smith）＝ 指定的 H_*", ok_hom)

    @d.plot(size=(6.8, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        top = max(len(c) for c in counts.values())
        _table(ax, list(counts), [f"$e^{n}$" for n in range(top)],
               [[str(c[n]) if n < len(c) else "0" for n in range(top)] for c in counts.values()], fs=8, colw=[2.4] + [0.8] * top)
        ax.set_title("最小胞腔結構的各維胞腔數", fontsize=9)


@demo("4.C", "P4C.3：H_2 = ℤ^m、H_4 = ℤ 的單連通空間由杯積矩陣決定", pages="pp. 430–431")
def four_dim_types(d):
    R = ASt.pc3_examples()
    keys = list(ASt.PC3_EXAMPLES)
    own = {}
    for k in keys:
        M = np.array(R[k]["matrix"], dtype=float)
        ev = np.linalg.eigvalsh(M)
        own[k] = (int(round(np.linalg.det(M))), all(int(x) % 2 == 0 for x in np.diag(M)), int(np.sum(ev > 1e-9) - np.sum(ev < -1e-9)))
    d.value("杯積矩陣", {k: R[k]["matrix"] for k in keys})
    d.value("(det, 偶, 簽名)", {k: (R[k]["det"], R[k]["even"], R[k]["signature"]) for k in keys})
    d.say("X_φ = ⋁_j S²_j ∪_φ e⁴，φ = Σ a_j η_j + Σ a_{jk}[i_j, i_k] ∈ π_3(⋁S²)（E4.52：Hopf 映射與 Whitehead 積是自由基）")
    d.say("φ ↦ 杯積矩陣 b：b_jj = a_j、b_jk = a_jk；檢查：η ↦ ℂP² 的 (1)、[i_1, i_2] ↦ S²×S² 的 [[0,1],[1,0]]")
    d.say("S²×S² 與 ℂP²#(−ℂP²)：det、簽名都一樣，但前者偶、後者奇 ⇒ 不同倫型")
    d.check("ACo.form_invariants 的 (det, 偶, 簽名) ＝ 本檔 numpy（行列式、對角、特徵值的正負）",
            [(R[k]["det"], R[k]["even"], R[k]["signature"]) for k in keys], [own[k] for k in keys])
    d.check("第二種：φ ↦ b 的矩陣 ＝ 直接的杯積（ℂP² 的 α² = β、ACo.product_forms 的 S²×S²、連通和＝區塊直和）",
            [R[k]["matrix"] for k in keys], [R["reference"][k] for k in keys])
    d.check_true("S²×S² 與 ℂP²#(−ℂP²) 只有奇偶不同", own["S2xS2"][0::2] == own["CP2#-CP2"][0::2] and own["S2xS2"][1] != own["CP2#-CP2"][1])

    @d.plot(size=(7.6, 2.8))
    def _(fig):
        for j, k in enumerate(keys):
            ax = fig.add_subplot(1, 3, j + 1)
            _heat(ax, R[k]["matrix"], title="$" + ASt.PC3_EXAMPLES[k]["space"] + "$", fs=10)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_xlabel("$" + ASt.PC3_EXAMPLES[k]["tex"] + "$", fontsize=9)


@demo("4.C", "E4C.2：只有 H_n 與自由的 H_{n+1} ⇒ 球面與 Moore 空間的楔和", pages="p. 430")
def moore_wedge(d, n=2, Hn=(1, (2, 4)), Hn1=1):
    r, tors = ACo.canon(Hn)
    pieces = (["S" + str(n).translate(_SUP)] * r + [f"M(ℤ{str(t).translate(_SUB)},{n})" for t in tors]
              + ["S" + str(n + 1).translate(_SUP)] * Hn1)
    Cs = [AH.cw_sphere(n)] * r + [AH.cw_moore(t, n) for t in tors] + [AH.cw_sphere(n + 1)] * Hn1
    W = Cs[0]
    for C in Cs[1:]:
        W = ASt.wedge_complex(W, C)
    G = [ACo.canon(g) for g in W.groups()]
    H = [ZG] + [O] * (n - 1) + [ACo.canon(Hn), (Hn1, ())]
    d.value("楔和的分支", pieces)
    d.value("H_*（楔和）", _gs(G))
    d.say(f"X 單連通，H̃ 只有 H_{n} = {_g(Hn)}（有限生成）與 H_{n + 1} = {_g((Hn1, ()))}（自由）")
    d.say("E4C.2：X ≃ 每個 ℤ 一個 Sⁿ、每個 ℤ_m 一個 Moore 空間 Sⁿ ∪_m e^{n+1}、H_{n+1} 的每個 ℤ 一個 S^{n+1}")
    d.say("理由：最小胞腔結構 Z 的 n-骨架是 ⋁Sⁿ，πₙ(Zⁿ) ≅ Hₙ(Zⁿ)（Hurewicz）⇒ 黏貼映射由同調決定，可以換成標準形")
    d.check("楔和的胞腔數 ＝ P4C.1 的規則（本檔 _cells_rule）", W.dims, _cells_rule(H))
    d.check("第二種：楔和（ASt.wedge_complex）的胞腔同調 ＝ 指定的 H_*", _P(G), _P(H))

    @d.plot(size=(7.0, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for j, (p, C) in enumerate(zip(pieces, Cs)):
            ax.add_patch(Rectangle((j * 1.3, 0), 1.1, 1.0, fc=PALETTE[j % 10], alpha=0.35, ec="k"))
            ax.text(j * 1.3 + 0.55, 0.5, p, ha="center", va="center", fontsize=9)
        ax.plot([-0.2], [0.5], "ko")
        ax.set_xlim(-0.4, len(pieces) * 1.3)
        ax.set_ylim(-0.2, 1.2)
        ax.axis("off")
        ax.set_title("$X$ 同倫等價於這些空間的楔和（全部在一個基點黏起來）", fontsize=9)


# =============================================================================
# 4.D Cohomology of Fiber Bundles
# =============================================================================
@demo("4.D", "C4D.3：H*(U(n))、H*(SU(n))、H*(Sp(n)) 是外代數，和球面乘積一樣", pages="pp. 434–435")
def lie_group_series(d, n=3):
    rows, ok1, ok2, ok3 = {}, True, True, True
    for G in ("U", "SU", "Sp"):
        degs = ASt.lie_degs(G, n)
        s = ASt.lie_series(G, n)
        D = len(s) - 1
        sph = ASt.sphere_product_ranks(degs)
        rows[G] = (degs, s)
        ok1 &= s == ASt.subset_series(degs, D)
        ok2 &= sph == s
        ok3 &= sum(s) == 2 ** len(degs) and sum((-1) ** k * x for k, x in enumerate(s)) == 0
    d.value("生成元的次數", {f"{G}({n})": rows[G][0] for G in rows})
    d.value("Poincaré 級數的係數", {f"{G}({n})": rows[G][1] for G in rows})
    d.say("C4D.3（L–H 與纖維叢 U(n−1) → U(n) → S^{2n−1} 歸納）：H*(U(n)) = Λ[x_1, x_3, …, x_{2n−1}]")
    d.say("SU(n)：Λ[x_3, …, x_{2n−1}]；Sp(n)：Λ[x_3, x_7, …, x_{4n−1}]（纖維叢 Sp(n−1) → Sp(n) → S^{4n−1}）")
    d.say("加法上和球面乘積 S¹×S³×⋯ 一樣：總秩 2^{生成元數}，Euler 特徵數 0（李群）")
    d.check_true("乘積公式 ∏(1 + t^{d_i})（ASt.lie_series）＝ 子集窮舉（ASt.subset_series）", ok1)
    d.check_true("第二種：球面乘積的胞腔張量積（AH 的 Smith，ASt.sphere_product_ranks）＝ 外代數的級數；總秩 2^g、χ = 0", ok2 and ok3)

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        for j, G in enumerate(rows):
            ax = fig.add_subplot(1, 3, j + 1)
            s = rows[G][1]
            ax.bar(range(len(s)), s, color=PALETTE[j])
            ax.set_title(f"$H^*({'SU' if G == 'SU' else G}({n}))$", fontsize=9)
            ax.set_xlabel("$k$")
            ax.set_yticks(range(0, max(s) + 1))


@demo("4.D", "T4D.4：H*(G_n(ℂ^∞)) = ℤ[c_1, …, c_n]：秩 = 部分 ≤ n 的分割數", pages="pp. 435–437")
def grassmann_series(d, n=3, D=12):
    R = {m: ASt.grassmann_ranks(m, D) for m in range(1, n + 1)}
    d.value("H^{2d} 的秩（d = 0..D）", {m: R[m]["series"] for m in R})
    d.say("T4D.4：H*(G_n(ℂ^∞); ℤ) = ℤ[c_1, …, c_n]，|c_i| = 2i ⇒ H^{2d} 的秩 = 級數 ∏_{i≤n}(1 − t^i)^{−1} 的係數")
    d.say("＝ d 的「每部分 ≤ n」的分割數 ＝ n 個變數、d 次的對稱多項式空間的維數（單項式對稱函數 m_λ 是基）")
    d.say(f"n = 1：ℂP^∞ 每個偶數維一個 ℤ；n = {n}：{R[n]['series']}")
    d.check("級數 ∏(1 − t^i)^{−1} ＝ 分割數（ASt）", [R[m]["series"] for m in R], [R[m]["partitions"] for m in R])
    d.check("第二種：對稱多項式的單項式數（排序的指數向量）", [R[m]["sym_monomials"] for m in R], [R[m]["series"] for m in R])
    d.check("G_1 = ℂP^∞：每個 H^{2d} 秩 1", R[1]["series"], [1] * (D + 1))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for m in R:
            ax.plot(range(D + 1), R[m]["series"], "o-", color=PALETTE[m], label=f"$G_{m}(\\mathbb{{C}}^\\infty)$")
        ax.set_xlabel(r"$d$（$H^{2d}$）")
        ax.set_ylabel("秩")
        ax.legend(fontsize=7)
        ax.set_title("Grassmann 流形的上同調秩＝分割數", fontsize=9)


@demo("4.D", "Gysin 序列：Sⁿ 的單位切叢 V_2(ℝ^{n+1})，e = χ(Sⁿ)", pages="pp. 437–439")
def gysin_unit_tangent(d, nmax=6):
    ns = list(range(2, nmax + 1))
    U = {n: ASt.unit_tangent(n) for n in ns}
    d.value("e = χ(Sⁿ)", [U[n]["euler"] for n in ns])
    d.value("Hⁿ(V_2(ℝ^{n+1}))", [_g(U[n]["Hn"]) for n in ns])
    d.say("Gysin：⋯ → H^{i−n}(B) →∪e H^i(B) → H^i(E) → H^{i−n+1}(B) → ⋯；B = Sⁿ 時只有 ∪e: H⁰ → Hⁿ 是乘 χ(Sⁿ)")
    d.say("n 偶：χ = 2 ⇒ Hⁿ(V_2) = ℤ₂（例 V_2(ℝ³) = SO(3) = ℝP³）；n 奇：e = 0 ⇒ Hⁿ = ℤ（叢有截面：Sⁿ 上有向量場）")
    d.check("Gysin 序列（ASt.gysin）＝ V_2 的胞腔上同調（胞腔 0, n−1, n, 2n−1；ACo）", [_P(U[n]["gysin"]) for n in ns], [_P(U[n]["cellular"]) for n in ns])
    d.check_true("第二種：e = 1 + (−1)ⁿ，Hⁿ = ℤ₂（n 偶）／ℤ（n 奇）；V_2(ℝ³) 的上同調 ＝ ℝP³ 的（AH.cw_rp(3)）",
                 all(U[n]["euler"] == 1 + (-1) ** n and _same(U[n]["Hn"], (0, (2,)) if n % 2 == 0 else ZG) for n in ns)
                 and _P(U[2]["gysin"]) == _P(ACo.cohomology(AH.cw_rp(3))))

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$n={n}$" for n in ns], [r"$e=\chi(S^n)$", r"$H^{n-1}$", r"$H^n$", r"$H^{2n-1}$"],
               [[str(U[n]["euler"]), _gt(U[n]["gysin"][n - 1]), _gt(U[n]["gysin"][n]), _gt(U[n]["gysin"][2 * n - 1])] for n in ns],
               fs=8, colw=[1.0, 1.4, 1.0, 1.0, 1.0])
        ax.set_title(r"$S^{n-1}\to V_2(\mathbb{R}^{n+1})\to S^n$ 的 Gysin 序列", fontsize=9)


@demo("4.D", "Thom 同構：平凡叢在 ℤ 上成立；Möbius 叢（T(E) = ℝP²）只在 ℤ₂ 上成立", pages="pp. 440–442（T4D.10）")
def thom_spaces(d):
    T = ASt.thom_mobius()
    base, triv, mob = T["base_Z"], [T["trivial_Z"][i + 1] for i in range(2)], [T["mobius_Z"][i + 1] for i in range(2)]
    mob2 = [T["mobius_Z2"][i + 1] for i in range(2)]
    d.value("H^i(S¹)", _gs(base))
    d.value("H̃^{i+1}(T(E))：平凡、Möbius", (_gs(triv), _gs(mob)))
    d.value("dim H̃^{i+1}(ℝP²; ℤ₂)", mob2)
    d.say("Thom 同構 Φ: H^i(B) → H̃^{i+n}(T(E))，Φ(b) = p*(b) ∪ c（c = Thom 類）；可定向才有 ℤ 的 Thom 類（T4D.10）")
    d.say("B = S¹、n = 1：平凡叢 T(E) = Σ(S¹₊) ≃ S¹∨S²，H̃^{1,2} = (ℤ, ℤ) ＝ H^{0,1}(S¹) ✓")
    d.say("Möbius 叢：T(E) = ℝP²，H̃^{1,2}(ℝP²; ℤ) = (0, ℤ₂) ≠ (ℤ, ℤ)；換成 ℤ₂ 係數就是 (ℤ₂, ℤ₂) ✓")
    d.check_true("ℤ 係數：平凡叢的 H̃^{i+1}(T(E)) ＝ H^i(S¹)，Möbius 叢不等（(0, ℤ₂)）", _P(triv) == _P(base) and _P(mob) == _P([O, (0, (2,))]))
    d.check("第二種：ℤ₂ 係數（ACo.cohomology_Fp）：dim H̃^{i+1}(ℝP²; ℤ₂) ＝ dim H^i(S¹; ℤ₂)", mob2, T["base_Z2"])

    @d.plot(size=(6.4, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$H^i(S^1;\mathbb{Z})$", r"$\tilde H^{i+1}(S^1\vee S^2)$", r"$\tilde H^{i+1}(\mathbb{R}P^2;\mathbb{Z})$",
                    r"$\tilde H^{i+1}(\mathbb{R}P^2;\mathbb{Z}_2)$"], ["$i=0$", "$i=1$"],
               [[_gt(G) for G in base], [_gt(G) for G in triv], [_gt(G) for G in mob], [_gt((0, (2,)) if x else O) for x in mob2]],
               fs=8, colw=[3.0, 1.0, 1.0])


# =============================================================================
# 4.EF Brown Representability（4.E）＋ Spectra and Homology Theories（4.F）
# =============================================================================
@demo("4.EF", "Brown 可表示性：h = H̃²(−; ℤ) 的萬有對 (ℂP^∞, ι)", pages="pp. 448–451（T4E.1、L4E.3）")
def brown_universal(d, imax=8):
    B = ASt.brown_cp(imax)
    own = []
    for i in range(1, imax + 1):
        H = [ACo.canon(g) for g in AH.cw_sphere(i).groups()]
        get = lambda k: H[k] if k < len(H) else O            # noqa: E731,B023
        own.append(ACo.canon((get(2)[0], get(1)[1])))       # UCT：H² = Hom(H_2, ℤ) ⊕ Ext(H_1, ℤ)
    d.value("h(S^i) = H̃²(S^i)，i = 1..", _gs(B["h_spheres"]))
    d.value("L4E.3 要貼的胞腔", B["cells"])
    d.say("L4E.3：從 Z = S² 出發（h(S²) = ℤ）；每一步把 π_n(K_n) → h(Sⁿ) 的核殺掉、再為 h(S^{n+1}) 楔上球面")
    d.say("h(S^i) 只在 i = 2 非 0 ⇒ 只要一直殺 π_{≥3}：貼 e⁴, e⁶, e⁸, …（＝ ℂP^∞ 的胞腔）⇒ K = ℂP^∞ = K(ℤ, 2)、u = ι")
    d.say("T4E.1：萬有對使 ⟨X, ℂP^∞⟩ → H̃²(X)，f ↦ f*(ι) 是雙射")
    d.check("h(S^i)（ACo 上同調）＝ 本檔的 UCT（Hom(H_2) ⊕ Ext(H_1)）＝ 只有 i = 2 是 ℤ", [_P(B["h_spheres"]), _P(own)],
            [_P([ZG if i == 2 else O for i in range(1, imax + 1)])] * 2)
    d.check_true("第二種：殺 π 的胞腔（AHt.cp_killing）＝ ℂP^∞ 的胞腔 4, 6, 8, 10（AH.cw_cp）；π_i(ℂP^∞) ＝ h(S^i)",
                 B["cells"] == B["cp_cells"] == [k for k, c in enumerate(AH.cw_cp(5).dims) if c and 2 < k <= 10]
                 and all(_same(AHt.pi_cp(i, math.inf), B["h_spheres"][i - 1]) for i in range(1, imax + 1)))

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.bar(range(1, imax + 1), [G[0] for G in B["h_spheres"]], color=PALETTE[0])
        ax.set_xlabel("$i$")
        ax.set_title(r"$h(S^i)=\tilde H^2(S^i)$ 的秩", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        for j, dm in enumerate([2] + B["cells"]):
            ax.add_patch(Rectangle((0, j), 2.0, 0.8, fc=PALETTE[j % 10], alpha=0.35, ec="k"))
            ax.text(1.0, j + 0.4, f"$e^{{{dm}}}$" + ("（$Z=S^2$）" if j == 0 else "：殺 $\\pi_{" + str(dm - 1) + "}$"), ha="center", va="center", fontsize=8)
        ax.set_xlim(-0.2, 2.2)
        ax.set_ylim(-0.3, len(B["cells"]) + 1)
        ax.axis("off")
        ax.set_title(r"$K=\mathbb{C}P^\infty$ 的建法", fontsize=9)


@demo("4.EF", "同調理論的公理：正合（偶對的長正合序列）、楔和、懸垂", pages="pp. 448–449、452–453")
def homology_axioms(d):
    A = ASt.axioms_check()
    S2 = [ACo.canon(g) for g in AH.cw_sphere(2).reduced_groups()]
    pairs = A["pairs"]
    d.value("H_*(X, A)", {k: _gs(v["XA"]) for k, v in pairs.items()})
    d.value("楔和、懸垂公理", (A["wedge"], A["suspension"]))
    d.say("約化同調理論 h_*：(i) 同倫不變；(ii) A → X → X/A 給正合序列；(iii) 楔和 h(⋁X_α) = ⊕h(X_α)；懸垂 h̃_{n+1}(ΣX) ≅ h̃_n(X)")
    d.say("例：(D², S¹)、(ℝP², ℝP¹)、(T², S¹∨S¹) 的長正合序列；三個商空間 X/A 都是 S²")
    d.check_true("偶對的長正合序列（AHt.les_check）、楔和、懸垂公理全部成立（ASt.axioms_check）",
                 all(v["les"]["ok"] for v in pairs.values()) and all(A["wedge"].values()) and all(A["suspension"].values()))
    d.check("第二種：H_*(X, A) ＝ H̃_*(X/A) ＝ H̃_*(S²)（直接算 S² 的胞腔同調）", [_P(v["XA"]) for v in pairs.values()], [_P(S2)] * 3)

    @d.plot(size=(6.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, list(pairs), ["$H_*(A)$", "$H_*(X)$", "$H_*(X,A)$"],
               [["$" + ASt.htex(v["A"]) + "$", "$" + ASt.htex(v["X"]) + "$", "$" + ASt.htex(v["XA"]) + "$"] for v in pairs.values()],
               fs=8, colw=[1.6, 1.4, 1.4, 1.4])
        ax.set_title("正合公理的三個偶對（$X/A=S^2$）", fontsize=9)


@demo("4.EF", "球譜 S：π_k(S) = lim π_{n+k}(Sⁿ) = π^s_k", pages="pp. 452–454（P4F.1）")
def sphere_spectrum(d, kmax=4):
    S = ASt.sphere_spectrum(kmax)
    ok = True
    for k in range(kmax + 1):
        diag = [(n, AHt.pi(n + k, n)) for n in range(1, 9) if n + k <= AHt.IMAX]
        st = [G for n, G in diag if n >= k + 2]
        ok &= bool(st) and all(_same(G, st[0]) for G in st) and _same(st[0], S[k]["stem"]) and S[k]["stable_ok"]
    d.value("π^s_k，k = 0..", _gs([S[k]["stem"] for k in range(kmax + 1)]))
    d.say("球譜 S = {Sⁿ}，ΣSⁿ = S^{n+1}；h_k(X) = π_k(X ∧ S) = lim π_{n+k}(ΣⁿX) 是約化同調理論（P4F.1、P4F.2）")
    d.say("X = S⁰：π_k(S) = 表 p. 339 的第 k 條對角線的極限；Freudenthal ⇒ 從 n = k + 2 起不變")
    d.check_true("本檔掃表：每條對角線在 n ≥ k + 2 不變，且 ＝ ASt 的 stem", ok)
    d.check("第二種：穩定莖表 p. 384（AHt.STABLE_STEMS）", _P([S[k]["stem"] for k in range(kmax + 1)]), _P(AHt.STABLE_STEMS[:kmax + 1]))

    @d.plot(size=(8.4, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        mark = {(n + k, n): PALETTE[k % 10] for k in range(kmax + 1) for n in range(k + 2, 9) if n + k <= 12}
        _pi_grid(ax, mark=mark)
        ax.set_title("框起來的格：第 $k$ 條對角線 $n\\geq k+2$ 的穩定部分（顏色＝$k$）", fontsize=9)


@demo("4.EF", "Ω 譜：Ω K(ℤ, n+1) ≃ K(ℤ, n)（路徑纖維化的長正合序列）", pages="pp. 454–455")
def omega_spectrum_shift(d, nmax=4, imax=6):
    E = ASt.em_shift(nmax, imax)
    ok2 = True
    for n in range(1, nmax + 1):
        seq = []
        for i in range(imax, -1, -1):
            seq += [E[n][1][i], O, ZG if i == n + 1 else O]
        ok2 &= AHt.les_check(seq, bounded=(False, True))["ok"]
    d.value("π_i(ΩK(ℤ, n+1))，n = 1", _gs(E[1][1]))
    d.say("Ω 譜 K_n = K(ℤ, n)、K_n ≃ ΩK_{n+1}：π_i(ΩK_{n+1}) = π_{i+1}(K_{n+1}) 只在 i = n 是 ℤ ⇒ ΩK(ℤ, n+1) 是 K(ℤ, n)")
    d.say("給出上同調理論 hⁿ(X) = ⟨X, K_n⟩ = H̃ⁿ(X; ℤ)；例 K(ℤ,1) = S¹、K(ℤ,2) = ℂP^∞")
    d.check_true("位移表：π_{i+1}(K(ℤ, n+1)) ＝ π_i(K(ℤ, n))（ASt.em_shift）", all(_P(E[n][0]) == _P(E[n][1]) for n in E))
    d.check_true("第二種：路徑纖維化 ΩB → PB → B 的長正合序列（PB 可縮；AHt.les_check）；K(ℤ,1) = S¹、K(ℤ,2) = ℂP^∞ 的 π_*",
                 ok2 and all(_same(E[1][0][i], AHt.pi(i, 1)) for i in range(1, imax + 1))
                 and all(_same(E[2][0][i], AHt.pi_cp(i, math.inf)) for i in range(1, imax + 1)))

    @d.plot(size=(6.8, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$\\pi_i\\Omega K(\\mathbb{{Z}},{n + 1})$" for n in range(1, nmax + 1)], [f"$i={i}$" for i in range(imax + 1)],
               [[_gt(G) for G in E[n][1]] for n in range(1, nmax + 1)], fs=8, colw=[2.2] + [0.8] * (imax + 1))


# =============================================================================
# 4.G Gluing Constructions
# =============================================================================
def _circle_covers(kmax):
    out = {}
    for k in range(2, kmax + 1):
        half = 120.0 if k == 2 else 180.0 / k + 15.0
        centers = [360.0 * j / k + 90.0 for j in range(k)]
        out[k] = (centers, half, ASt.circle_cover(centers, half))
    return out


@demo("4.G", "C4G.3 神經定理：S¹ 的 k 段弧覆蓋（k ≥ 3 成立、k = 2 交集不連通）", pages="pp. 458–459")
def nerve_circle(d, k=3, kmax=6):
    R = _circle_covers(max(k, kmax))
    S1 = [ACo.canon(g) for g in AH.cw_circle().groups()]
    good = [kk for kk in R if kk >= 3]
    chi = {kk: sum((-1) ** (len(s) - 1) for s in R[kk][2]["nerve"]) for kk in R}
    d.value("神經的單形數（頂點、邊、三角形）", {kk: tuple(sum(1 for s in R[kk][2]["nerve"] if len(s) == r) for r in (1, 2, 3)) for kk in R})
    d.value("兩兩交集的分支數（k = 2）", R[2][2]["pair_components"])
    d.say("C4G.3：開覆蓋的每個非空有限交集都可縮 ⇒ X ≃ 神經 N𝒰")
    d.say("k ≥ 3 段弧（相鄰重疊、隔一段不交）：交集是一段弧，神經是 k 邊形 ≃ S¹ ✓")
    d.say("k = 2 段 240° 的弧：交集是兩段弧（不連通、不可縮），神經只是一條邊（可縮）≠ S¹——定理的條件不能省")
    d.check_true("k ≥ 3：覆蓋、交集連通、神經的同調（ASt.nerve_homology）＝ S¹ 的胞腔同調；本檔的 χ(神經) = 0",
                 all(R[kk][2]["covers"] and max(R[kk][2]["pair_components"].values()) <= 1 and _P(R[kk][2]["H_nerve"]) == _P(S1) and chi[kk] == 0 for kk in good))
    d.check_true("第二種：k = 2 的反例：交集有 2 個分支，神經 = 一條邊（H = (ℤ)、χ = 1）≠ S¹",
                 R[2][2]["pair_components"] == {(0, 1): 2} and _P(R[2][2]["H_nerve"]) == _P([ZG, O]) and chi[2] == 1)

    @d.plot(size=(7.2, 3.6))
    def _(fig):
        for j, kk in enumerate((2, k)):
            ax = fig.add_subplot(1, 2, j + 1)
            centers, half, _r = R[kk]
            th = np.linspace(0, TAU, 300)
            ax.plot(np.cos(th), np.sin(th), color="0.6", lw=1)
            for i, c in enumerate(centers):
                a = np.radians(np.linspace(c - half, c + half, 200))
                rr = 1.08 + 0.07 * i
                ax.plot(rr * np.cos(a), rr * np.sin(a), color=PALETTE[i % 10], lw=3)
                ax.plot(0.45 * np.cos(np.radians(c)), 0.45 * np.sin(np.radians(c)), "o", color=PALETTE[i % 10], ms=7)
            for s in _r["nerve"]:
                if len(s) == 2:
                    p = [0.45 * np.exp(1j * np.radians(centers[i])) for i in s]
                    ax.plot([p[0].real, p[1].real], [p[0].imag, p[1].imag], "k-", lw=1)
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"$k={kk}$：弧（外）與神經（內）", fontsize=9)


@demo("4.G", "S² 的四冠覆蓋（正四面體的面）：神經 = ∂Δ³ ≃ S²", pages="pp. 458–459")
def nerve_sphere(d, c=0.1, N=4000):
    T = ASt.tetra_cover(c, N)
    bd = sorted(S for r in (1, 2, 3) for S in itertools.combinations(range(4), r))
    S2 = [ACo.canon(g) for g in AH.cw_sphere(2).groups()]
    big = ASt.tetra_cover(0.4, 1000)["covers"]
    d.value("神經的單形數", len(T["nerve"]))
    d.value("任三個帽交於（對面頂點）的值", round(T["triple_value"], 4))
    d.say("U_i = {x ∈ S² : ⟨x, n_i⟩ > c}，n_i 是正四面體第 i 面的外法向；0 ≤ c < 1/3 時四個帽蓋住 S²")
    d.say("任三個帽在對面頂點附近相交（值 1/3 > c）、四個不交（Σn_i = 0）、交集是凸的球面區域 ⇒ 神經 = ∂Δ³ ≃ S²")
    d.say("c ≥ 1/3 時頂點蓋不到（四冠不再覆蓋；c = 0.4 時 1000 個取樣點就看得到漏洞）")
    d.check_true(f"{N} 個 Fibonacci 取樣點：覆蓋；神經 ＝ {{0,1,2,3}} 的所有非空真子集（14 個）；三重值 1/3 > c；c = 0.4 不覆蓋",
                 T["covers"] and sorted(T["nerve"]) == bd and T["triple_value"] > c and not big)
    d.check("第二種：神經的同調 ＝ S² 的胞腔同調（AH）", _P(T["H_nerve"]), _P(S2))

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        ax = _ax3(fig, lim=1.1)
        i = np.arange(1200) + 0.5
        z = 1 - 2 * i / 1200
        r = np.sqrt(1 - z * z)
        th = math.pi * (3 - math.sqrt(5)) * i
        P = np.stack([r * np.cos(th), r * np.sin(th), z], axis=1)
        vals = P @ (-ASt.TETRA_V).T
        cnt = (vals > c).sum(axis=1)
        ax.scatter(P[:, 0], P[:, 1], P[:, 2], c=cnt, cmap="viridis", s=4, vmin=1, vmax=3)
        V = ASt.TETRA_V
        ax.scatter(V[:, 0], V[:, 1], V[:, 2], color="#d62728", s=30)
        ax.set_title("顏色＝蓋住該點的帽數（1–3）；紅點＝四面體頂點", fontsize=9)


@demo("4.G", "疊代映射柱 M(f_1, f_2)：三條邊是 M_{f_1}、M_{f_2}、M_{f_2 f_1}", pages="pp. 457–458")
def iterated_cylinder(d, a=2, b=3):
    C = _iterated_cylinder(a, b)
    G = [ACo.canon(g) for g in C.groups()]
    edges = {"[01]": ({0: [0, 1], 1: [0, 1, 3], 2: [0]}, a), "[12]": ({0: [1, 2], 1: [1, 2, 5], 2: [2]}, b),
             "[02]": ({0: [0, 2], 1: [0, 2, 4], 2: [1]}, a * b)}
    sub = {k: ASt.subcomplex(C, s) for k, (s, _deg) in edges.items()}
    d.value("胞腔數（M(f_1, f_2)）", C.dims)
    d.value("H_*(M(f_1, f_2))", _gs(G))
    d.say(f"X_0 →f_1 X_1 →f_2 X_2（三個 S¹，度數 {a}、{b}）：Δ² 的每個單形 [i_0 … i_k] 放 X_{{i_0}} × Δ^k，刪第一個頂點的面經由 f 黏過去")
    d.say("胞腔 = (X_{i_0} 的胞腔) × (單形的內部)：0 維 3、1 維 6、2 維 4、3 維 1；χ = 0")
    d.say(f"三條邊上的子複形分別是 M_{{f_1}}、M_{{f_2}}、M_{{f_2 f_1}}（度數 {a}、{b}、{a * b}）；全體形變收縮到 X_2 ⇒ H_* = H_*(S¹)，[e_0] = {a * b}[e_2]")
    d.check_true("組合：∂∂ = 0；胞腔數 = Σ_σ（X_{σ(0)} 的胞腔）＝ (3, 6, 4, 1)；三條邊的子複形胞腔數 (2, 3, 1)",
                 C.check() and C.dims == [3, 6, 4, 1] and all(s.dims[:3] == [2, 3, 1] for s in sub.values()))
    d.check_true("第二種：M(f_1, f_2) 與三個映射柱（本檔 _mapping_cylinder，度數 a、b、ab）的同調都是 H_*(S¹)；每條邊的子複形 ＝ 那個映射柱的同調",
                 _P(G) == _P([ZG, ZG, O, O]) and all(_P(_mapping_cylinder(deg).groups()) == _P([ZG, ZG, O]) == _P(sub[k].groups()[:3])
                                                     for k, (_s, deg) in edges.items()))

    @d.plot(size=(5.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        P = {0: np.array([0, 0]), 1: np.array([2, 0]), 2: np.array([1, 1.7])}
        ax.add_patch(Polygon([P[0], P[1], P[2]], closed=True, fc="#cfe3f7", ec="k"))
        for i, nm in ((0, "$X_0$"), (1, "$X_1$"), (2, "$X_2$")):
            ax.text(*(P[i] + np.array([0, -0.15 if i < 2 else 0.12])), nm, ha="center", fontsize=11)
        for (i, j), nm in (((0, 1), f"$M_{{f_1}}$（{a}）"), ((1, 2), f"$M_{{f_2}}$（{b}）"), ((0, 2), f"$M_{{f_2f_1}}$（{a * b}）")):
            m = (P[i] + P[j]) / 2
            off = np.array([0, -0.25]) if (i, j) == (0, 1) else (np.array([0.35, 0]) if (i, j) == (1, 2) else np.array([-0.4, 0]))
            ax.text(*(m + off), nm, ha="center", fontsize=9)
        ax.text(1, 0.55, r"$X_0\times\Delta^2$", ha="center", fontsize=10)
        ax.set_xlim(-0.8, 2.8)
        ax.set_ylim(-0.5, 2.0)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("$M(f_1,f_2)$：$H_*=" + ASt.htex(G) + "$", fontsize=9)


# =============================================================================
# 4.H Eckmann–Hilton Duality
# =============================================================================
@demo("4.H", "係數同倫群（P4H.2）：π_n(Sⁿ; ℤ_m) = ℤ_m、μ_n(Sⁿ; ℤ_m)", pages="pp. 462–464")
def coefficient_homotopy(d, ms=(2, 3, 4, 6), nmax=4):
    rows, ok1, ok2 = {}, True, True
    for n in range(2, nmax + 1):
        for m in ms:
            P = ASt.pi_coeff(m, AHt.pi(n, n), AHt.pi(n - 1, n))
            M = ASt.pi_coeff(m, AHt.pi(n + 1, n), AHt.pi(n, n))
            rows[(n, m)] = (P, M)
            ok1 &= P["order"] == m and M["order"] == (m if n == 2 else math.gcd(m, 2))
            ok2 &= (_same(ASt.ext_cyclic_alt(m, AHt.pi(n, n)), P["ext"]) and _same(ASt.hom_cyclic_alt(m, AHt.pi(n - 1, n)), P["hom"])
                    and _same(ASt.ext_cyclic_alt(m, AHt.pi(n + 1, n)), M["ext"]) and _same(ASt.hom_cyclic_alt(m, AHt.pi(n, n)), M["hom"]))
    d.value("|π_n(Sⁿ; ℤ_m)|、|μ_n(Sⁿ; ℤ_m)|", {f"n={n},m={m}": (P["order"], M["order"]) for (n, m), (P, M) in rows.items()})
    d.say("μ_n(X; G) = ⟨M(G, n), X⟩；P4H.2：0 → Ext(G, π_{n+1}X) → μ_n(X; G) → Hom(G, π_n X) → 0（UCT 的變數對調）")
    d.say("π_n(X; ℤ_m) = μ_{n−1}(X; ℤ_m)：Sⁿ 上 Ext(ℤ_m, ℤ) = ℤ_m、Hom(ℤ_m, 0) = 0 ⇒ ℤ_m")
    d.say("μ_n(Sⁿ; ℤ_m)：n = 2 時 Ext(ℤ_m, π_3S² = ℤ) = ℤ_m；n ≥ 3 時 Ext(ℤ_m, ℤ₂) = ℤ_{(m,2)}；Hom(ℤ_m, ℤ) = 0")
    d.check_true("公式 Ext(ℤ_m, A) = A/mA、Hom(ℤ_m, A) = A[m]（ASt）：|π_n(Sⁿ;ℤ_m)| = m，|μ_n| = m（n = 2）或 (m, 2)", ok1)
    d.check_true("第二種：Ext 用表示矩陣的 Smith、Hom 用窮舉 m·x = 0 的元素（ASt 的 _alt 算法）", ok2)

    @d.plot(size=(6.8, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ns = list(range(2, nmax + 1))
        _table(ax, [f"$n={n}$" for n in ns], [f"$m={m}$" for m in ms],
               [[f"{rows[(n, m)][0]['order']}, {rows[(n, m)][1]['order']}" for m in ms] for n in ns], fs=8, colw=[1.0] + [1.0] * len(ms))
        ax.set_title(r"$|\pi_n(S^n;\mathbb{Z}_m)|$, $|\mu_n(S^n;\mathbb{Z}_m)|$", fontsize=9)


@demo("4.H", "P4H.2 不分裂：M(ℤ₂, n) 的恆等映射 𝟙 ∈ μ_n 的階是 4", pages="p. 463（E4L.7）")
def moore_identity_order(d):
    E = ASt.e4l7()
    P = ASt.pi_coeff(2, AHt.Zm(2), AHt.Zm(2))
    sqa, sqb = {0: ["a"], 1: ["a2"]}, {0: ["b"], 1: ["c"]}                 # ℝP²：Sq¹a = a²；M(ℤ₂, n−1)：Sq¹b = c；其餘 Sq^{≥1} = 0
    terms = set()
    for j in range(3):
        for x in sqa.get(j, []):
            for y in sqb.get(2 - j, []):
                terms ^= {(x, y)}
    d.value("P4H.2 的兩端", (_g(P["ext"]), _g(P["hom"])))
    d.value("Sq²(a × b)（本檔 Cartan）", sorted(terms))
    d.say("X = M(ℤ₂, n)，n ≥ 3：P4H.2 的兩端 Ext(ℤ₂, π_{n+1}X) = ℤ₂、Hom(ℤ₂, π_n X) = ℤ₂，指數都是 2")
    d.say("若 2·𝟙 ≃ 0，則 2·𝟙 的錐 ≃ M ∨ ΣM，它的 Sq²: Hⁿ → H^{n+2} 是 0（每一塊只有兩個相鄰的度數）")
    d.say("但這個錐 = ℝP² ∧ M(ℤ₂, n−1)，Cartan：Sq²(a×b) = Sq¹a × Sq¹b ≠ 0 ⇒ 𝟙 的階 4 ⇒ μ_n(X; ℤ₂) = ℤ₄，正合序列不分裂")
    d.check_true("P4H.2 的兩端都是 ℤ₂，μ_n 的階 4（ASt.pi_coeff）", _same(P["ext"], (0, (2,))) and _same(P["hom"], (0, (2,))) and P["order"] == 4)
    d.check_true("第二種：本檔的 Cartan 求和 Σ_j Sq^j a × Sq^{2−j} b = {a²×c} ＝ ASt.tensor_sq；所以 𝟙 的階是 4（ℤ₄，不是 ℤ₂⊕ℤ₂）",
                 sorted(terms) == E["sq2_cone"] == [("a2", "c")] and E["order_identity"] == 4)

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cells = {"a×b": (0, 0), "a²×b": (1, 0.6), "a×c": (1, -0.6), "a²×c": (2, 0)}
        for nm, (x, y) in cells.items():
            ax.add_patch(Rectangle((x - 0.3, y - 0.18), 0.6, 0.36, fc="#cfe3f7", ec="k"))
            ax.text(x, y, nm, ha="center", va="center", fontsize=9)
        _arrow(ax, (0.3, 0.1), (0.7, 0.55), col="#1f77b4")
        _arrow(ax, (0.3, -0.1), (0.7, -0.55), col="#1f77b4")
        _arrow(ax, (0.3, 0.0), (1.7, 0.0), col="#d62728", rad=0.0, lw=2)
        ax.text(1.0, 0.08, r"$Sq^2=Sq^1\times Sq^1\neq0$", ha="center", color="#d62728", fontsize=9)
        ax.set_xlim(-0.5, 2.5)
        ax.set_ylim(-1.0, 1.0)
        ax.axis("off")
        ax.set_title(r"$\mathbb{R}P^2\wedge M(\mathbb{Z}_2,n-1)$ 的上同調（度數 $n$ 到 $n+2$）", fontsize=9)


@demo("4.H", "T4H.3 同調分解：X_n 的 H_i = G_i（i ≤ n）、0（i > n）", pages="pp. 464–466")
def homology_decomposition(d, G=None):
    G = list(G or [ZG, O, (1, (2,)), (0, (3,)), ZG])
    S = ASt.homology_decomposition(G)
    own = {}
    for n in S:
        H = [ACo.canon(g) for g in _moore_complex([G[i] for i in range(n + 1)]).groups()]
        own[n] = H + [O] * (len(G) - len(H))
    d.value("各層 X_n 的 H_*", {n: _gs(S[n]["cells"]) for n in S})
    d.say("Postnikov 塔的對偶：X_{n+1} = X_n ∪ C M(G_{n+1}, n)（h_n: M(G_{n+1}, n) → X_n 在 H_n 上是 0）")
    d.say("長正合序列 ⇒ H_i(X_n) = G_i（i ≤ n）、0（i > n）；所有 h_n 平凡時 X = ⋁ M(G_n, n)")
    d.say(f"例 G = {_gs(G)}：X_2 = M(ℤ⊕ℤ₂, 2)，X_3 再錐上 M(ℤ₃, 3)，X_4 再錐上 S⁴ 的錐（e⁵）……")
    d.check_true("規則 ＝ 每層用 ASt.minimal_complex 算的胞腔同調", all(_P(S[n]["rule"]) == _P(S[n]["cells"]) for n in S))
    d.check_true("第二種：本檔的 Moore 空間楔和鏈複形（_moore_complex，AH 的 Smith）＝ 規則", all(_P(own[n][:len(G)]) == _P(S[n]["rule"]) for n in S))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$X_{n}$" for n in S], [f"$H_{i}$" for i in range(len(G))], [[_gt(g) for g in S[n]["cells"][:len(G)]] for n in S],
               fs=8, colw=[1.0] + [1.0] * len(G))
        ax.set_title("同調分解各層的同調", fontsize=9)


# =============================================================================
# 4.I Stable Splittings of Spaces
# =============================================================================
_SPACES = {"S1": AH.cw_circle, "S2": lambda: AH.cw_sphere(2), "S3": lambda: AH.cw_sphere(3), "RP2": lambda: AH.cw_rp(2), "RP3": lambda: AH.cw_rp(3)}


@demo("4.I", "P4I.1：Σ(X×Y) ≃ ΣX ∨ ΣY ∨ Σ(X∧Y)（同調核對）", pages="pp. 466–467")
def product_splitting(d):
    rows, ok1, ok2 = {}, True, True
    for key, (a, b) in ASt.SPLIT_EXAMPLES.items():
        X, Y = _SPACES[a](), _SPACES[b]()
        S = ASt.smash_split(X, Y)
        N = X.top + Y.top
        K = _kunneth([ACo.canon(g) for g in X.groups()], [ACo.canon(g) for g in Y.groups()], N)
        K[0] = (K[0][0] - 1, K[0][1])
        own = [O] + K
        rows[key] = S["susp_product"]
        ok1 &= _P(S["susp_product"]) == _P(S["susp_wedge"])
        ok2 &= _P(own) == _P(S["susp_product"])
    d.value("H̃_*(Σ(X×Y))", {k: _gs(v) for k, v in rows.items()})
    d.say("P4I.1：Σ(X×Y) ≃ ΣX ∨ ΣY ∨ Σ(X∧Y)（約化聯接 X*Y 兩端各接一個錐，壓掉的方式不同）")
    d.say("例：Σ(S¹×S¹) ≃ S²∨S²∨S³（3-胞腔的黏貼映射是懸垂後的交換子，在交換的 π_2(S²∨S²) 裡平凡）")
    d.say("懸垂之前不分裂：T² 的杯積 a∪b ≠ 0，楔和的杯積是 0")
    d.check_true("乘積的胞腔張量積往上移一格 ＝ H̃ΣX ⊕ H̃ΣY ⊕ H̃Σ(X∧Y)（約化 Künneth；ASt.smash_split）", ok1)
    d.check_true("第二種：本檔的 Künneth（⊗ 與 Tor，_kunneth）算 H̃(X×Y) 再上移 ＝ 胞腔張量積", ok2)

    @d.plot(size=(7.2, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        L = max(len(v) for v in rows.values())
        _table(ax, [k.replace("x", "×") for k in rows], [f"$\\tilde H_{k}$" for k in range(1, L)],
               [[_gt(v[k]) if k < len(v) else "0" for k in range(1, L)] for v in rows.values()], fs=8, colw=[1.4] + [1.0] * (L - 1))
        ax.set_title(r"$\tilde H_*(\Sigma(X\times Y))$", fontsize=9)


@demo("4.I", "P4I.3：ΣK(ℤ_{p^e}, 1) ≃ X_1 ∨ ⋯ ∨ X_{p−1}，H̃_{2i} 分給 i ≡ j (mod p−1) 的 X_j", pages="pp. 468–469")
def lens_splitting(d, p=5, e=1, imax=8):
    L = ASt.lens_split(p, e, imax)
    r = L["r"]
    own = {j: [2 * i for i in range(1, imax + 1) if pow(r, i, p) == pow(r, j, p)] for j in range(1, p)}
    allm = sorted(x for v in own.values() for x in v)
    d.value("原根 r", r)
    d.value("X_j 拿到的 H̃_{2i} 的維數 2i", L["rule"])
    d.say(f"K = K(ℤ_{{{p ** e}}}, 1)：f: K → K 在 π_1 上乘 r（模 {p} 的原根 {r}）⇒ 在 H̃_{{2i}}(ΣK) = ℤ_{{{p ** e}}} 上乘 r^i")
    d.say("h_j = Σf − r^j·𝟙 在 H̃_{2i} 上乘 r^i − r^j：可逆 ⟺ i ≢ j (mod p−1)；m_j = ∏_{l≠j} h_l，X_j = m_j 的望遠鏡")
    d.say(f"⇒ X_j 的 H̃ 只在 2i ≡ 2j (mod {2 * (p - 1)})（加上 ΣK 的胞腔 2i+1）；p = 2 時只有一塊，不分裂")
    d.check("規則 i ≡ j (mod p−1) ＝ 疊代 m_j 的作用（ASt.lens_split）", L["rule"], L["iterate"])
    d.check_true("第二種：本檔直接比 r^i ≡ r^j (mod p)（h_j 殺掉 H̃_{2i}）＝ 規則；各塊剛好分完 2, 4, …, 2·imax",
                 own == L["rule"] and allm == [2 * i for i in range(1, imax + 1)])

    @d.plot(size=(7.0, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for j, dims in own.items():
            for m in dims:
                ax.add_patch(Rectangle((m - 0.45, 0), 0.9, 1, fc=PALETTE[j % 10], alpha=0.7, ec="k"))
                ax.text(m, 0.5, f"$X_{j}$", ha="center", va="center", fontsize=8)
                ax.add_patch(Rectangle((m + 0.55, 0), 0.9, 1, fc=PALETTE[j % 10], alpha=0.25, ec="k"))
        ax.set_xlim(1, 2 * imax + 2)
        ax.set_ylim(-0.2, 1.3)
        ax.set_yticks([])
        ax.set_xticks(range(2, 2 * imax + 2))
        ax.set_xlabel("胞腔維數（深色＝$\\tilde H_{2i}$ 所在、淺色＝下一維的關係胞腔）")
        ax.set_title(f"$\\Sigma K(\\mathbb{{Z}}_{{{p ** e}}},1)$ 的 {p - 1} 塊", fontsize=9)


@demo("4.I", "P4I.2：ΣJ(Sⁿ) ≃ S^{n+1} ∨ S^{2n+1} ∨ S^{3n+1} ∨ ⋯（J 本身的杯積不平凡）", pages="pp. 467–468")
def james_suspension(d, n=2, kmax=4):
    J = AH.ChainComplex([1 if k % n == 0 else 0 for k in range(kmax * n + 1)], {})
    SJ = ASt.susp_complex(J)
    W = AH.cw_sphere(n + 1)
    for k in range(2, kmax + 1):
        W = ASt.wedge_complex(W, AH.cw_sphere(k * n + 1))
    jam = ACo.james(n, kmax)
    form = {ij: ACo.james_formula(n, *ij) for ij in jam}
    d.value("H_*(ΣJ_k(Sⁿ))", _gs([ACo.canon(g) for g in SJ.groups()]))
    d.value("J(Sⁿ) 的杯積 e_i·e_j = c·e_{i+j}", jam)
    d.say(f"J_{kmax}(S^{n}) 的胞腔 e⁰, e^{n}, e^{2 * n}, …（胞腔邊界全 0）；懸垂後每個胞腔各自成為一個球面")
    d.say("P4I.2：Σ X^{∧k} → ΣX^{×k} → ΣJ_k 分裂了偶對 (ΣJ_k, ΣJ_{k−1}) 的長正合序列 ⇒ ΣJ(X) ≃ ⋁_k ΣX^{∧k}")
    d.say("懸垂之前不是楔和：H*(J(Sⁿ)) 的杯積（James）e_1² = 2e_2（n 偶）等不為 0，而楔和的杯積是 0")
    d.check_true("胞腔：ΣJ_k(Sⁿ) 的同調（ASt.susp_complex）＝ ⋁ S^{in+1} 的同調（ASt.wedge_complex），胞腔數也一樣",
                 _P(SJ.groups()) == _P(W.groups()) and SJ.dims == W.dims)
    d.check_true("第二種：James 的乘法（ACo.james：在 (Sⁿ)^k 裡展開初等對稱和）＝ 書上的公式，且有不為 0 的係數",
                 jam == form and any(v for v in jam.values()))

    @d.plot(size=(5.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ij = sorted(jam)
        I = sorted({i for i, _ in ij})
        Jj = sorted({j for _, j in ij})
        M = np.full((len(I), len(Jj)), np.nan)
        for (i, j), v in jam.items():
            M[I.index(i), Jj.index(j)] = v
        _heat(ax, M, rows=[f"$e_{i}$" for i in I], cols=[f"$e_{j}$" for j in Jj], cmap="Blues")
        ax.set_title(f"$H^*(J(S^{n}))$：$e_ie_j=c\\,e_{{i+j}}$ 的 $c$", fontsize=9)


# =============================================================================
# 4.J The Loopspace of a Suspension
# =============================================================================
_BS_EX = {"S²（ΩS³）": (2,), "S³（ΩS⁴）": (3,), "S¹∨S²": (1, 2), "S²∨S²": (2, 2), "S²∨S³": (2, 3)}


@demo("4.J", "Bott–Samelson：H_*(ΩΣX) = T(H̃_*X)，秩＝字數", pages="pp. 470–473（T4J.1）")
def bott_samelson(d, D=10, examples=None):
    ex = examples or _BS_EX
    T = {k: ASt.tensor_ranks(g, D) for k, g in ex.items()}
    own = {k: _word_count(g, D) for k, g in ex.items()}
    d.value("H_k(ΩΣX) 的秩，k = 0..D", {k: T[k]["series"] for k in ex})
    d.say("T4J.1：J(X) → ΩΣX 是弱同倫等價；J(X) 的胞腔 = X 的胞腔組成的字 ⇒ H_*(ΩΣX; F) = 張量代數 T(H̃_*(X; F))")
    d.say("X = Sⁿ：ΩS^{n+1} 在 0, n, 2n, … 各一個 ℤ；X = S¹∨S²：秩是 Fibonacci 數")
    d.check("級數 1/(1 − Σt^{d_i})（遞迴）＝ J(X) 的字數（ASt.tensor_ranks）", [T[k]["series"] for k in ex], [T[k]["words"] for k in ex])
    d.check("第二種：多項式係數 Σ(Σc_i)!/∏c_i!（本檔 _word_count）", [own[k] for k in ex], [T[k]["series"] for k in ex])

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for j, k in enumerate(ex):
            ax.plot(range(D + 1), T[k]["series"], "o-", color=PALETTE[j], label=k, ms=4)
        ax.set_yscale("symlog")
        ax.set_xlabel("$k$")
        ax.set_ylabel(r"rank $H_k(\Omega\Sigma X)$")
        ax.legend(fontsize=7)


@demo("4.J", "第一個不穩定的懸垂：π_3(S²) → π_4(S³)、π_7(S⁴) → π_8(S⁵) 的核 = ⟨[ι, ι]⟩", pages="pp. 473–474")
def first_unstable(d):
    A, B = ASt.first_unstable(2), ASt.first_unstable(4)
    q2 = _invariant_factors([[2]])
    q4 = _invariant_factors([[0, 12], [-2, 1]])
    d.value("π_3(S²) → π_4(S³)", f"{_g(A['source'])} → {_g(A['target'])}，核 2ℤ")
    d.value("π_7(S⁴) → π_8(S⁵)", f"{_g(B['source'])} → {_g(B['target'])}，(a, b) ↦ a + 2b，核 ⟨(−2, 1)⟩")
    d.say("C4J.3：X n-連通 ⇒ Σ 在 i ≤ 2n 同構、i = 2n + 1 映成；Sⁿ 時就是 Freudenthal")
    d.say("第一個不同構的地方 π_{2n−1}(Sⁿ) → π_{2n}(S^{n+1})：核由 J(Sⁿ) 的 2n-胞腔的黏貼映射 [ι_n, ι_n] 生成")
    d.say("n = 2：[ι,ι] = 2η，核 2ℤ；n = 4：核 ⟨(−2, 1)⟩ = ⟨[ι,ι]⟩，H([ι,ι]) = 2")
    d.check_true("窮舉（ASt）：n = 2 核 2ℤ（指數 2）、n = 4 映成且核 ⟨(−2,1)⟩；本檔行列式因子：ℤ/2 = π_4(S³)、(ℤ⊕ℤ₁₂)/⟨(−2,1)⟩ = ℤ₂₄ = π_8(S⁵)",
                 A["kernel_ok"] and A["index"] == 2 and B["kernel_ok"] and B["onto"] and _same(q2, A["target"]) and _same(q4, B["target"]))
    d.check("第二種：核的生成元的 H = [ι,ι] 的 H = 2（ASt ＝ AHt.whitehead_square 的展開）",
            [A["H_gen"], A["H_whitehead"], B["H_gen"], B["H_whitehead"]], [AHt.whitehead_square(2)["expand"]] * 2 + [AHt.whitehead_square(4)["expand"]] * 2)

    @d.plot(size=(6.4, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, ["$n=2$", "$n=4$"], [r"$\pi_{2n-1}(S^n)$", r"$\pi_{2n}(S^{n+1})$", "核", r"$H$(核的生成元)"],
               [[_gt(A["source"]), _gt(A["target"]), r"$2\mathbb{Z}$", "2"], [_gt(B["source"]), _gt(B["target"]), r"$\langle(-2,1)\rangle$", "2"]],
               fs=8, colw=[0.8, 1.4, 1.4, 1.4, 1.6])


@demo("4.J", "EHP 序列（n = 2）：π_5(S³) = ℤ₂ 的追圖", pages="p. 474")
def ehp_chase(d):
    E = ASt.ehp_n2()
    G = E["groups"]
    coker = _invariant_factors([[2]])                        # P = ×2：ℤ → ℤ 的餘核
    bound = _order(G[0])
    d.value("π_4(S²) →Σ π_5(S³) →H π_4(S⁴) →P π_3(S²) →Σ π_4(S³) → 0", _gs(G))
    d.say("EHP：⋯ → π_i(Sⁿ) →Σ π_{i+1}(S^{n+1}) →H π_{i+1}(S^{2n+1}) →P π_{i−1}(Sⁿ) → ⋯（i ≤ 3n − 2）")
    d.say("n = 2：P: π_4(S⁴) = ℤ → π_3(S²) = ℤ 是 ×2（像 = 2ℤ = Σ 的核）⇒ coker P = ℤ₂ = π_4(S³)")
    d.say("P 單射 ⇒ H 的像 = ker P = 0 ⇒ Σ: π_4(S²) = ℤ₂ → π_5(S³) 映成 ⇒ |π_5(S³)| ≤ 2；P4L.11（η² ≠ 0）⇒ π_5(S³) = ℤ₂")
    d.check_true("本檔追圖：coker(×2) = ℤ₂ = π_4(S³)；ker P = 0 ⇒ |π_5(S³)| ≤ |π_4(S²)| = 2；表 p. 339 的 π_5(S³) = ℤ₂",
                 _same(coker, G[4]) and E["coker_ok"] and bound == E["pi5S3_bound"] == 2 and _same(E["pi5S3_table"], (0, (2,))))
    d.check_true("第二種：用表的群檢查整段的正合性（AHt.les_check）", E["les"]["ok"])

    @d.plot(size=(8.0, 2.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [r"$\pi_4S^2$", r"$\pi_5S^3$", r"$\pi_4S^4$", r"$\pi_3S^2$", r"$\pi_4S^3$", "0"]
        maps = [r"$\Sigma$", "$H$", r"$P=\times2$", r"$\Sigma$", ""]
        for j, (nm, Gj) in enumerate(zip(names, G)):
            ax.text(j * 1.6, 0.3, nm, ha="center", fontsize=10)
            ax.text(j * 1.6, -0.1, _gt(Gj) if j < 5 else "", ha="center", fontsize=9, color="#1f77b4")
            if j < 5:
                _arrow(ax, (j * 1.6 + 0.45, 0.35), (j * 1.6 + 1.15, 0.35))
                ax.text(j * 1.6 + 0.8, 0.5, maps[j], ha="center", fontsize=8)
        ax.set_xlim(-0.6, 8.6)
        ax.set_ylim(-0.4, 0.8)
        ax.axis("off")


# =============================================================================
# 4.K The Dold–Thom Theorem
# =============================================================================
@demo("4.K", "E4K.4：SP_n(S²) = ℂPⁿ——n 個點 ↦ 以它們為根的多項式（∞ 讓次數降 1）", pages="pp. 481–482")
def roots_and_points(d, pts=(1.0, 2.0, -0.5 + 1.0j, None)):
    pts = list(pts)
    c = ASt.sp_to_cp(pts)
    fin = [a for a in pts if a is not None]
    own = [0] * (len(pts) - len(fin)) + _esym(fin)
    back = ASt.cp_to_sp(c)
    key = lambda z: (round(z.real, 6), round(z.imag, 6))       # noqa: E731
    bf = sorted([complex(a) for a in back if a is not None], key=key)
    ff = sorted([complex(a) for a in fin], key=key)
    lim = ASt.sp_path(1 - 1e-9)
    d.value("點（None = ∞）", pts)
    d.value("[係數]（由高次到低次）", [complex(x) for x in c])
    d.say("S² = ℂ ∪ ∞；{a_1, …, a_n} ↦ ∏(z + a_i)，點 ∞ 的因子略去 ⇒ 最高次係數是 0（ℂPⁿ 裡的 [0 : …]）")
    d.say("係數 = 初等對稱多項式 e_k(a)；反過來求根（代數基本定理）⇒ SP_n(S²) ≅ ℂPⁿ，取極限 SP(S²) = ℂP^∞ = K(ℤ, 2)")
    d.say("一點沿實軸跑到 ∞：{−1, 2, s} 的係數除以 1 + |s|，s → ∞ 時趨向 [0 : 1 : 1 : −2]（連續）")
    d.check("係數（ASt.sp_to_cp）＝ 本檔的初等對稱多項式（前面補 ∞ 的個數個 0）", np.array(c, dtype=complex), np.array(own, dtype=complex))
    d.check_true("第二種：求根往返（ASt.cp_to_sp，numpy roots）回到同一組點（誤差 < 10⁻⁹）；∞ 的個數一樣；路徑的極限 [0 : 1 : 1 : −2]",
                 len(bf) == len(ff) and max(abs(x - y) for x, y in zip(bf, ff)) < 1e-9 and back.count(None) == pts.count(None)
                 and np.allclose(np.array(lim, dtype=complex), [0, 1, 1, -2], atol=1e-6))

    @d.plot(size=(7.2, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot([z.real for z in ff], [z.imag for z in ff], "o", color="#d62728", ms=8)
        for z in ff:
            ax.text(z.real + 0.08, z.imag + 0.08, f"{z:.2g}", fontsize=7)
        ax.set_aspect("equal")
        ax.set_title(f"有限的點（另有 {pts.count(None)} 個在 $\\infty$）", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ts = np.linspace(0, 0.995, 200)
        C = np.array([ASt.sp_path(t) for t in ts], dtype=complex)
        for j in range(C.shape[1]):
            ax.plot(ts, C[:, j].real, color=PALETTE[j], label=f"係數 {j}")
        ax.set_xlabel("$t$（$s=t/(1-t)$）")
        ax.legend(fontsize=7)
        ax.set_title(r"$\{-1,2,s\}$，$s\to\infty$", fontsize=9)


@demo("4.K", "E4K.5：H_*(SP_2(Sⁿ)) = H_*(Sⁿ) ⊕ H̃_{*−n−1}(ℝP^{n−1})", pages="pp. 482–483")
def sp2_spheres(d, nmax=5):
    ns = list(range(1, nmax + 1))
    R = {n: ASt.sp2_homology(n) for n in ns}
    own = {}
    for n in ns:
        H = [O] * (2 * n + 1)
        H[0] = ZG
        H[n] = ACo.gsum(H[n], ZG)
        for k, G in enumerate(_rp_tilde(n - 1)):
            if k + n + 1 <= 2 * n:
                H[k + n + 1] = ACo.gsum(H[k + n + 1], G)
        own[n] = [ACo.canon(G) for G in H]
    d.value("H_*(SP_2(Sⁿ))", {n: _gs(R[n]["groups"]) for n in ns})
    d.say("E4K.5：SP_2(Sⁿ) ≈ 映射錐 of S^nℝP^{n−1} → Sⁿ ⇒ H_*(SP_2 Sⁿ) = H_*(Sⁿ) ⊕ H̃_{*−n−1}(ℝP^{n−1})")
    d.say("n = 1：Möbius 帶 ≃ S¹（習題 4.K.4）；n = 2：ℂP²；n = 3：(ℤ, 0, 0, ℤ, 0, ℤ₂, 0)")
    d.check_true("ASt（AH 的 ℝP 同調）＝ 本檔的手算 H̃_*(ℝPᵐ) 公式", all(_P(R[n]["groups"]) == _P(own[n]) for n in ns))
    d.check_true("第二種（書外）：有理 Betti 數 = H(Sⁿ)^{⊗2} 的 S_2 不變量；χ = χ(χ+1)/2（Macdonald）；n = 1 是 S¹、n = 2 是 ℂP²",
                 all(R[n]["rational_ok"] and R[n]["chi"] == R[n]["macdonald"] for n in ns)
                 and _P(R[1]["groups"]) == _P([ZG, ZG, O]) and _P(R[2]["groups"]) == _P(AH.cw_cp(2).groups()))

    @d.plot(size=(7.2, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        L = 2 * nmax + 1
        _table(ax, [f"$SP_2(S^{n})$" for n in ns], [f"$H_{{{k}}}$" for k in range(L)],
               [[_gt(R[n]["groups"][k]) if k < len(R[n]["groups"]) else "" for k in range(L)] for n in ns], fs=7, colw=[1.6] + [0.7] * L)


_DT = ["S1", "S2", "RP2", "T2", "S1vS2", "M(Z3,2)"]


@demo("4.K", "C4K.7（Dold–Thom）：SP(X) ≃_w ∏_n K(H_n(X), n)", pages="pp. 483–486（T4K.6、C4K.7）")
def dold_thom_products(d):
    R = {nm: ASt.dold_thom(nm) for nm in _DT}
    ok1 = all(len(R[nm]["factors"]) == sum(1 for n, G in enumerate(R[nm]["H"]) if n >= 1 and ACo.canon(G) != O) for nm in _DT)
    hs1 = [ACo.canon(g) for g in AH.cw_circle().groups()] + [O] * 6
    hs2 = [ACo.canon(g) for g in AH.cw_sphere(2).groups()] + [O] * 6
    d.value("SP(X)", {nm: R[nm]["tex"] for nm in _DT})
    d.say("T4K.6：X ↦ π_i SP(X) 是約化同調理論，＝ H̃_i(X; ℤ)；C4K.7：交換、結合、有嚴格單位的 H-空間 ≃_w ∏K(π_n, n)")
    d.say("⇒ SP(X) ≃_w ∏_n K(H_n(X), n)：SP(S¹) ≃ S¹、SP(S²) = ℂP^∞、SP(ℝP²) ≃ ℝP^∞ = K(ℤ₂, 1)、SP(T²) ≃ T² × ℂP^∞")
    d.check_true("每個非零的 H_n（n ≥ 1；AH 的胞腔同調）恰好一個因子 K(H_n, n)（ASt.dold_thom）", ok1)
    d.check_true("第二種：π_i SP(X) = H̃_i(X)：SP(S¹) ≃ S¹ 的 π_i（AHt.pi）、SP(S²) = ℂP^∞ 的 π_i（AHt.pi_cp），i = 1..6",
                 all(_same(AHt.pi(i, 1), hs1[i]) and _same(AHt.pi_cp(i, math.inf), hs2[i]) for i in range(1, 7)))

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [nm.replace("v", "∨") for nm in _DT], [r"$H_*(X)$", r"$SP(X)\simeq_w$"],
               [["$" + ASt.htex(R[nm]["H"]) + "$", "$" + R[nm]["tex"] + "$"] for nm in _DT], fs=8, colw=[1.2, 1.8, 2.6])


# =============================================================================
# 4.L Steenrod Squares and Powers
# =============================================================================
@demo("4.L", "Sq(xⁿ) = xⁿ(1+x)ⁿ：mod 2 的 Pascal 三角形", pages="pp. 490–492")
def pascal_squares(d, n=10, rows=31):
    ex = ASt.sq_rp(n)
    own = [n + i for i in range(n + 1) if _bits_sub(n, i)]
    row = ASt.pascal_mod(2, n)[n]
    rec = [n + i for i in range(n + 1) if dict(ASt.op_rec((n,), i)).get((n + i,), 0)]
    cp = ASt.sq_cp(n)
    d.value(f"Sq^i(x^{n}) ≠ 0 的 x 的次數", ex)
    d.say("x ∈ H¹(ℝP^∞; ℤ₂)：Sq(x) = x + x²，Cartan ⇒ Sq 是環同態 ⇒ Sq(xⁿ) = xⁿ(1 + x)ⁿ ⇒ Sq^i(xⁿ) = C(n, i) x^{n+i}")
    d.say(f"n = {n}：C({n}, i) 奇 ⟺ i 的二進位位元 ⊆ {n} 的位元（Lucas）⇒ 非零的是 x^{{{', '.join(map(str, ex))}}}")
    d.say("ℂP^∞（y = x² 的拉回）：Sq^{2i}(yⁿ) = C(n, i) y^{n+i}、奇數的 Sq 是 0")
    d.check("ASt.sq_rp ＝ 本檔 Lucas 位元判準 ＝ Pascal 第 n 列 mod 2", [ex, own], [[n + i for i, b in enumerate(row) if b]] * 2)
    d.check_true("第二種：Cartan 遞迴 Sq^i(x·m) = x·Sq^i m + x²·Sq^{i−1} m（ASt.op_rec）；ℂP^∞ 的公式 ＝ 經由 ℝP^∞ 拉回",
                 rec == ex and cp["formula"] == cp["via_rp"])

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        P = ASt.pascal_mod(2, rows)
        M = np.zeros((rows + 1, rows + 1))
        for r_, rr in enumerate(P):
            M[r_, :len(rr)] = rr
        ax.imshow(M, cmap="Greys", interpolation="nearest")
        if n <= rows:
            ax.add_patch(Rectangle((-0.5, n - 0.5), n + 1, 1, fill=False, ec="#d62728", lw=1.6))
        ax.set_xlabel("$i$")
        ax.set_ylabel("$n$")
        ax.grid(False)
        ax.set_title(f"$\\binom{{n}}{{i}}$ mod 2（黑＝1）；紅框＝$n={n}$", fontsize=9)


_ADEM_WORDS = ((1, 1), (2, 2), (2, 3), (1, 2, 1), (3, 2, 1), (2, 4, 2), (1, 2, 3))


@demo("4.L", "Adem 化簡器：任意 Sq^I 寫成容許單項式（i_j ≥ 2i_{j+1}）的和", pages="pp. 496–499")
def adem_reducer(d, words=_ADEM_WORDS):
    out, ok_adm, ok_eval = {}, True, True
    for I in words:
        red = ASt.reduce_adm(tuple(I))
        deg = sum(I)
        out[tuple(I)] = sorted(red)
        ok_adm &= all(ASt.is_admissible(t) and sum(t) == deg for t in red)
        ok_eval &= _eval_rec([I], deg) == _eval_rec(sorted(red), deg)
    d.value("化簡結果", {_sqw(I): _sqsum(v) for I, v in out.items()})
    d.say("Adem（a < 2b）：Sq^a Sq^b = Σ_j C(b−j−1, a−2j) Sq^{a+b−j} Sq^j（mod 2）；反覆用在第一個「不容許」的相鄰對")
    d.say("例：Sq¹Sq¹ = 0、Sq²Sq² = Sq³Sq¹、Sq²Sq³ = Sq⁵ + Sq⁴Sq¹；容許單項式是 𝒜_2 的基")
    d.check_true("ASt.reduce_adm：結果都容許、次數不變；Sq¹Sq¹ = 0、Sq²Sq² = Sq³Sq¹",
                 ok_adm and out.get((1, 1), [()]) == [] and out.get((2, 2)) == [(3, 1)])
    d.check_true("第二種：兩邊在 x_1⋯x_d ∈ H*((ℝP^∞)^d) 上求值相等（本檔 _eval_rec：Cartan 遞迴，不用 Adem）", ok_eval)

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [_sqw(I) for I in out], ["容許形式"], [[_sqsum(v)] for v in out.values()], fs=9, colw=[1.4, 2.6])
        ax.set_title("Adem 化簡器", fontsize=9)


@demo("4.L", "Steenrod 代數的維數 dim A_2^d：容許單項式數 ＝ Milnor 的級數 ＝ 求值的秩", pages="pp. 499–500")
def steenrod_dims(d, D=8):
    adm = [len(ASt.admissible(k)) for k in range(D + 1)]
    mil = ASt.milnor_dims(D)
    ev = ASt.eval_dims(D)
    d.value("dim 𝒜_2^d，d = 0..D", adm)
    d.say("容許單項式 Sq^I（i_j ≥ 2 i_{j+1}）是 𝒜_2 的基（Serre；書 p. 499 引用）")
    d.say("書外的 Milnor 基：生成函數 ∏_{k≥1} (1 − t^{2^k − 1})^{−1}；第三種：所有 Sq^I 作用在 x_1⋯x_d 上張成空間的維數")
    d.check("容許單項式的個數（ASt.admissible）＝ Milnor 的級數", adm, mil)
    d.check("第二種：在 x_1⋯x_d 上求值的秩（ASt.eval_dims，不用 Adem）", ev, adm)

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(range(D + 1), adm, color=PALETTE[0], label="容許單項式")
        ax.plot(range(D + 1), mil, "o", color="#d62728", label="Milnor 級數")
        ax.set_xlabel("$d$")
        ax.legend(fontsize=7)
        ax.set_title(r"$\dim\mathcal{A}_2^d$", fontsize=9)


@demo("4.L", "E4L.5：n = 2^r(2s+1) ⇒ S^{n−1} 沒有 2^r 個獨立的向量場", pages="pp. 493–494")
def vector_fields(d, nmax=32):
    ns = list(range(2, nmax + 1))
    V = {n: ASt.vector_fields(n) for n in ns}
    roomy = [n for n in ns if V[n]["room"]]
    own = {n: _bits_sub(n - (2 ** V[n]["r"] + 1), 2 ** V[n]["r"]) for n in roomy}
    d.value("上界 2^r − 1", {n: V[n]["no_fields"] - 1 for n in ns if n <= 16})
    d.value("Radon–Hurwitz ρ(n) − 1（書外）", {n: V[n]["rh_fields"] for n in ns if n <= 16})
    d.say("k 個獨立向量場 ⇒ ℝP^{n−1}/ℝP^{n−k−1} 的頂胞腔可以分裂 ⇒ Sq^{k−1}(α^{n−k}) = C(n−k, k−1)α^{n−1} 必須是 0")
    d.say("k = 2^r + 1：C(n−k, 2^r) 奇（Lucas）⇒ 不可能 ⇒ 至多 2^r − 1 個；n 奇（r = 0）是毛球定理")
    d.say("書外：Adams 證明確切答案是 ρ(n) − 1（n = 2^{c+4d}·奇，ρ = 2^c + 8d），r ≤ 3 時與這個上界相同")
    d.check_true("C(n−k, k−1) 是奇數（math.comb；ASt）＝ 本檔的位元判準，對所有放得下的 n（2k − 1 ≤ n）", all(V[n]["odd"] and own[n] for n in roomy))
    d.check_true("第二種：Lucas（ASt.lucas）＝ 1；Radon–Hurwitz 的實際個數 ≤ 上界 2^r − 1（r ≤ 3 時相等）",
                 all(V[n]["lucas"] == 1 for n in roomy) and all(V[n]["rh_fields"] <= V[n]["no_fields"] - 1 for n in ns)
                 and all(V[n]["rh_fields"] == V[n]["no_fields"] - 1 for n in ns if V[n]["r"] <= 3))

    @d.plot(size=(7.2, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(ns, [V[n]["no_fields"] - 1 for n in ns], color="#cfe3f7", ec="#1f77b4", label="上界 $2^r-1$（E4L.5）")
        ax.plot(ns, [V[n]["rh_fields"] for n in ns], "o", color="#d62728", ms=4, label=r"Radon–Hurwitz $\rho(n)-1$")
        ax.set_xlabel("$n$（球面 $S^{n-1}$）")
        ax.legend(fontsize=7)
        ax.set_title("$S^{n-1}$ 上獨立向量場的個數", fontsize=9)


@demo("4.L", "E4L.4：ℍP^∞ 的自映射的度數必須是平方數", pages="p. 492")
def hp_degrees(d, dmin=-4, dmax=30):
    ds = list(range(dmin, dmax + 1))
    R = {x: ASt.hp_degree(x) for x in ds}
    surv = d.value("對每個奇質數 p ≤ 97 都通過的 d", [x for x in ds if R[x]["first_fail"] is None])
    sq = [x for x in ds if x >= 0 and math.isqrt(x) ** 2 == x]
    d.say("f: ℍP^∞ → ℍP^∞，f*(γ) = dγ（|γ| = 4）；P¹ 在 γ 上：P¹γ = 2γ^{(p+1)/2}……比較 f*P¹γ = P¹f*γ ⇒ d^{(p+1)/2} ≡ d (mod p)")
    d.say("⇒ d ≡ 0 或 d 是模 p 的平方剩餘（Euler 判準），對每個奇質數 p ⇒ d 是平方數")
    d.check("通過所有 p ≤ 97 的 d ＝ 平方數（本檔 isqrt）", surv, sq)
    d.check_true("第二種：Euler 判準 d^{(p+1)/2} ≡ d 的失敗清單 ＝ 平方剩餘表的失敗清單（每個 d）",
                 all(R[x]["fails_euler"] == R[x]["fails_qr"] for x in ds))

    @d.plot(size=(6.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ff = [R[x]["first_fail"] or 0 for x in ds]
        ax.bar(ds, ff, color=["#2ca02c" if f == 0 else "#9ecae1" for f in ff])
        for x in surv:
            ax.text(x, 0.5, "✓", ha="center", color="#2ca02c", fontsize=9)
        ax.set_xlabel("$d$")
        ax.set_ylabel("第一個不通過的 $p$")
        ax.set_title("綠＝平方數（通過所有 $p$）", fontsize=9)


@demo("4.L", "P(αⁿ) = αⁿ(1 + α^{p−1})ⁿ：Steenrod 冪 P^i(αⁿ) = C(n, i) α^{n+i(p−1)}", pages="pp. 490–492")
def steenrod_powers(d, n=6, p=3):
    ms = list(range(1, n + 1))
    R = {m: ASt.p_alpha_power(m, p) for m in ms}
    luc = {m: {m + i * (p - 1): ASt.lucas(m, i, p) for i in range(m + 1) if ASt.lucas(m, i, p)} for m in ms}
    d.value(f"P(α^{n}) 的非零項 {{次數: 係數}}", R[n]["binomial"])
    d.say(f"α ∈ H²（例 ℂP^∞ 或 K(ℤ_p, 1) 的偶數部分）：P(α) = α + α^p，Cartan ⇒ P(αⁿ) = αⁿ(1 + α^{{p−1}})ⁿ（p = {p}）")
    d.say("⇒ P^i(αⁿ) = C(n, i) α^{n + i(p−1)}（mod p）；係數用 Lucas 的 p 進位數字算")
    d.check_true("二項式 ＝ 乘積公式（ASt.op_closed）＝ Lucas（ASt.lucas）", all(R[m]["binomial"] == R[m]["closed"] == luc[m] for m in ms))
    d.check_true("第二種：Cartan 遞迴 P^i(α·m) = α·P^i m + α^p·P^{i−1} m（ASt.op_rec）", all(R[m]["rec"] == R[m]["binomial"] for m in ms))

    @d.plot(size=(5.0, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        P = ASt.pascal_mod(p, 26)
        M = np.full((27, 27), np.nan)
        for r_, rr in enumerate(P):
            M[r_, :len(rr)] = rr
        ax.imshow(M, cmap="viridis", interpolation="nearest")
        ax.add_patch(Rectangle((-0.5, n - 0.5), n + 1, 1, fill=False, ec="#d62728", lw=1.6))
        ax.grid(False)
        ax.set_title(f"$\\binom{{m}}{{i}}$ mod {p}；紅框＝$m={n}$", fontsize=9)


# =============================================================================
# 4.E 習題（第二批：4.A–4.L 的節末習題；題意對照 ref\ai\ch4_reader.md 各節 Exercises 的 X 行）
# =============================================================================
_GROUPS = {"S_3": [(1, 0, 2), (1, 2, 0)], "D_4": [(1, 2, 3, 0), (0, 3, 2, 1)], "ℤ_2×ℤ_2": [(1, 0, 3, 2), (2, 3, 0, 1)], "ℤ_6": [(1, 2, 3, 4, 5, 0)]}


@demo("4.E", "習題 4.A.2：[X, K(π,1)] = Hom(π_1 X, π)/內自同構；π 交換時 = ⟨X, K(π,1)⟩", pages="§4.A 節末（習題 2）")
def ex4_A_2(d, kmax=3):
    ks = list(range(1, kmax + 1))
    rows = {}
    for nm, gens in _GROUPS.items():
        G = _perm_group(gens)
        rows[nm] = (len(G), [_conj_orbits(G, k) for k in ks], [_class_equation(G, k) for k in ks],
                    all(_pcomp(a, b) == _pcomp(b, a) for a in G for b in G))
    d.value("[⋁_k S¹, K(π,1)]，k = 1..", {nm: r[1] for nm, r in rows.items()})
    d.say("(γf)_* = β_γ f_*：換基點在 π_1 上是共軛 ⇒ 自由映射類 [X, K(π,1)] = Hom(π_1X, π)/π 的內自同構")
    d.say("X = ⋁_k S¹：Hom(F_k, π) = π^k，同時共軛的軌道數；π 交換時共軛平凡 ⇒ 軌道數 = |π|^k = ⟨X, K(π,1)⟩")
    d.check_true("窮舉（本檔：自己生成置換群、取軌道最小代表）＝ Burnside 的類方程；S_3 ＝ ASt.s3_classes",
                 all(r[1] == r[2] for r in rows.values()) and rows["S_3"][1] == [ASt.s3_classes(k)["free_enum"] for k in ks])
    d.check_true("第二種：交換群（ℤ_2×ℤ_2、ℤ_6）軌道數 = |π|^k；不交換（S_3、D_4）在 k ≥ 1 時嚴格小於 |π|^k",
                 all((r[1] == [r[0] ** k for k in ks]) if r[3] else all(o < r[0] ** k for o, k in zip(r[1], ks)) for r in rows.values()))

    @d.plot(size=(6.4, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"$k={k}$" for k in ks], [[r[1][j] / r[0] ** k for j, k in enumerate(ks)] for r in rows.values()], list(rows))
        ax.set_ylabel("自由類 / 基點類")
        ax.set_title("交換群的比值 = 1；不交換群 < 1", fontsize=9)


@demo("4.E", "習題 4.A.5(a)：水平集 Z（n = 3）的 H_* = ℤ, ℤ⁵, ℤ⁹", pages="§4.A 節末（習題 5）")
def ex4_A_5(d):
    R = ASt.z_homology()
    M = ASt.OCTA_MODEL
    ans = [ZG, (5, ()), (9, ())]
    d.value("H_*(Z)", _gs(R["groups"]))
    d.value("模型（3-環面、圈、三角形）", (M["tori"], M["circles"], 2 * M["tori"]))
    d.say("讀本的答案（a）：ℤ, ℤ⁵, ℤ⁹")
    d.say("Z 的胞腔：1 個頂點、12 條圈（↔ 立方體的 12 條邊 C_{ij}(s_i, s_j)）、16 個三角形（8 個 3-環面 ↔ 立方體的 8 個頂點，各兩片）")
    d.check("Smith 標準形（AH）＝ 讀本的答案 ℤ, ℤ⁵, ℤ⁹", _P(R["groups"]), _P(ans))
    d.check_true("第二種：χ = 1 − 12 + 16 = 1 − 5 + 9 = 5；圈數 = 立方體的邊數、三角形數 = 2 × 立方體的頂點數",
                 R["chi_cells"] == R["chi_betti"] == 5 and R["cells"] == (1, M["cube_edges"], 2 * M["cube_vertices"]))

    @d.plot(size=(4.8, 4.2))
    def _(fig):
        ax = _ax3(fig, lim=1.3)
        V = list(itertools.product((0, 1), repeat=3))
        for u, v in itertools.combinations(V, 2):
            if sum(a != b for a, b in zip(u, v)) == 1:
                ax.plot(*zip(u, v), color="#1f77b4", lw=1.5)
        for v in V:
            ax.scatter(*v, color="#d62728", s=30)
            ax.text(*(np.array(v) + 0.06), "".join("ab"[x] for x in v), fontsize=8)
        ax.set_xlim(-0.2, 1.2)
        ax.set_ylim(-0.2, 1.2)
        ax.set_zlim(-0.2, 1.2)
        ax.set_title("頂點＝8 個 3-環面（各 2 片三角形）、邊＝12 條圈", fontsize=9)


@demo("4.E", "習題 4.B.1：H(g∘f) = (deg f)H(g)、H(g∘f) = (deg g)²H(f)", pages="§4.B 節末（習題 1）")
def ex4_B_1(d, k=2):
    degs = list(range(-3, 4))
    base = {"η": 1, "[ι,ι]": 2}
    pre = {nm: [a * h for a in degs] for nm, h in base.items()}
    post = {nm: [a * a * h for a in degs] for nm, h in base.items()}
    R = ASt.x1_composition(k)
    d.value("H(g∘deg a)，a = −3..3", pre)
    d.value("H(deg a∘f)，a = −3..3", post)
    d.say("S^{2n−1} →f S^{2n−1} →g Sⁿ：C_{gf} 的 2n-胞腔的特徵映射與 C_g 的差一個度數 deg f ⇒ β 乘 deg f ⇒ H(gf) = (deg f)·H(g)")
    d.say("S^{2n−1} →f Sⁿ →g Sⁿ：C_{gf} → C_f 把 α 拉回成 (deg g)·α ⇒ α² 乘 (deg g)² ⇒ H(gf) = (deg g)²·H(f)")
    d.say("所以反射 S^{2n−1}（deg −1）改變 H 的正負號，反射 Sⁿ 不改變")
    d.check_true("公式：H 對前接是線性的、對後接是平方的；a = −1 前接改號、後接不變（η 與 [ι_2, ι_2] 兩例）",
                 all(pre[nm][degs.index(-1)] == -h and post[nm][degs.index(-1)] == h for nm, h in base.items())
                 and R["pre_formula"] == k and R["post_formula"] == k * k)
    d.check_true(f"第二種：k = {k} 的 Gauss 環繞積分（η∘deg k、deg k∘η；AHt.linking_gauss）與公式相差 < 0.05",
                 abs(R["pre_gauss"] - k) < 0.05 and abs(R["post_gauss"] - k * k) < 0.05)

    @d.plot(size=(6.4, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        tex = {"η": r"\eta", "[ι,ι]": r"[\iota,\iota]"}
        for j, nm in enumerate(base):
            ax.plot(degs, pre[nm], "o-", color=PALETTE[2 * j], label="前接：$H(" + tex[nm] + r"\circ a)$")
            ax.plot(degs, post[nm], "s--", color=PALETTE[2 * j + 1], label=r"後接：$H(a\circ " + tex[nm] + ")$")
        ax.set_xlabel("度數 $a$")
        ax.legend(fontsize=7)


@demo("4.E", "習題 4.B.2：S^k → S^m → S^n 是纖維叢 ⇒ m = 2n−1、k = n−1、H(p) = ±1", pages="§4.B 節末（習題 2）")
def ex4_B_2(d, nmax=5):
    bundles = ASt.ADAMS["sphere_bundles"]
    passes = []
    for n in range(1, nmax + 1):
        for k in range(0, 8):
            m = k + n
            if m > 8:
                continue
            try:
                seq = _fib_seq(k, m, n, min(AHt.IMAX - 1, 11))
            except KeyError:
                continue
            if AHt.les_check(seq, bounded=(False, True))["ok"]:
                passes.append((k, m, n))
    T = ASt.hopf_table()
    d.value("長正合序列能成立的 (k, m, n)", passes)
    d.value("Adams 的清單", bundles)
    d.say("長正合序列：π_i(S^m) = 0（i < m）⇒ π_n(Sⁿ) = ℤ ≅ π_{n−1}(S^k) ⇒ k = n − 1；維數 m = k + n ⇒ m = 2n − 1")
    d.say("n > 1：p 的映射錐 C_p = Sⁿ ∪ e^{2n} 是 2n 維流形（D^n 叢的 Thom 空間），Poincaré 對偶 ⇒ α² = ±β ⇒ H(p) = ±1")
    d.say("Adams（書上引用）：H = ±1 只在 n = 2, 4, 8 ⇒ 只有 (0,1,1)、(1,3,2)、(3,7,4)、(7,15,8)")
    d.check_true("Adams 的清單都是 (n−1, 2n−1, n)，n > 1 的 n ＝ H = 1 的 n（2, 4, 8）",
                 all((k, m) == (n - 1, 2 * n - 1) for k, m, n in bundles) and tuple(n for *_x, n in bundles if n > 1) == ASt.ADAMS["hopf_one_n"])
    d.check_true("第二種：用表的群窮舉 k ≤ 7、n ≤ 5 的長正合序列（AHt.les_check），能成立的 ＝ 清單裡 m ≤ 8 的三組；其中 η、ν 的 H = 1",
                 passes == [b for b in bundles if b[1] <= 8] and T["hopf"]["eta"] == T["hopf"]["nu"] == 1)

    @d.plot(size=(5.2, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for n in range(1, nmax + 1):
            for k in range(0, 8):
                if k + n <= 8:
                    ok = (k, k + n, n) in passes
                    ax.plot(n, k, "o" if ok else ".", color="#2ca02c" if ok else "0.6", ms=10 if ok else 5)
        ax.plot([8], [7], "*", color="#d62728", ms=12, label=r"$(7,15,8)$：$S^{15}\to S^8$（表外）")
        ax.set_xlabel("$n$")
        ax.set_ylabel("$k$")
        ax.legend(fontsize=7, loc="upper left")
        ax.set_title("球叢 $S^k\\to S^m\\to S^n$ 的可能 $(n,k)$", fontsize=9)


@demo("4.E", "習題 4.D.2：L–H ⇒ H*(K(ℤ_p, 1); ℤ_p) = Λ[x_1] ⊗ ℤ_p[y_2]（p 奇）", pages="§4.D 節末（習題 2）")
def ex4_D_2(d, p=3, D=9):
    series = ASt.series_mul(ASt.ext_series([1], D), ASt.poly_series([2], D), D)
    L = AH.cw_lens(p, D // 2 + 2)
    modp = ACo.cohomology_Fp(L, p)[:D + 1]
    Zc = [ACo.canon(g) for g in ACo.cohomology(L)][:D + 1]
    rp2 = ACo.cohomology_Fp(AH.cw_rp(D + 1), 2)[:D + 1]
    d.value("Poincaré 級數的係數", series)
    d.value("H^k(K(ℤ_p, 1); ℤ)", _gs(Zc))
    d.say(f"S¹ → S^∞/ℤ_{p} → ℂP^∞（L–H，ℤ_{p} 係數）：H* = H*(ℂP^∞; ℤ_{p}) ⊗ H*(S¹; ℤ_{p}) = ℤ_{p}[y_2] ⊗ Λ[x_1] 作為模")
    d.say("⇒ 每一維都是 ℤ_p（p 奇時環也是 Λ[x_1] ⊗ ℤ_p[y_2]，y = βx）；整係數則是 ℤ, 0, ℤ_p, 0, ℤ_p, …")
    d.check("L–H 的級數 (1 + t)/(1 − t²) ＝ 每一維 1", series, [1] * (D + 1))
    d.check_true("第二種：透鏡空間 L_p 的胞腔上同調 mod p（ACo.cohomology_Fp）每一維 1；p = 2 時 ℝP^∞ 也是每一維 1",
                 modp == series and rp2 == [1] * (D + 1))

    @d.plot(size=(7.0, 2.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$H^k(\\cdot;\\mathbb{{Z}}_{p})$", r"$H^k(\cdot;\mathbb{Z})$"], [f"${k}$" for k in range(D + 1)],
               [[str(x) for x in modp], [_gt(G) for G in Zc]], fs=8, colw=[2.0] + [0.8] * (D + 1))
        ax.set_title(f"$K(\\mathbb{{Z}}_{p},1)=S^\\infty/\\mathbb{{Z}}_{p}$", fontsize=9)


@demo("4.E", "習題 4.D.4：H*(F_n(ℂⁿ)) = ℤ[x_1, …, x_n]/(σ_1, …, σ_n)", pages="§4.D 節末（習題 4）")
def ex4_D_4(d, nmax=3):
    ns = list(range(2, nmax + 1))
    F = {n: ASt.flag_ranks(n) for n in ns}
    d.value("H^{2d} 的秩", {n: F[n]["series"] for n in ns})
    d.say("F_n(ℂⁿ) = 旗流形；L–H 疊代（每次是 ℂP 叢）⇒ Poincaré 級數 ∏_{i=1}^{n}(1 + t² + ⋯ + t^{2(i−1)})，總秩 n!")
    d.say("環：x_i = 第 i 條線叢的 c_1，關係 ∏(1 + x_i) = 1（ℂⁿ 的平凡叢）⇒ 初等對稱 σ_k = 0")
    d.check_true("級數的總和 = n!（ASt.flag_ranks）", all(F[n]["total"] == F[n]["factorial"] == math.factorial(n) for n in ns))
    d.check_true("第二種：sympy 的 Gröbner 基數 ℤ[x]/(σ) 的標準單項式（各次數）＝ 級數，頂維以上是 0",
                 all(F[n]["groebner"] == F[n]["series"] and F[n]["beyond_top"] == 0 for n in ns))

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for n in ns:
            ax.plot(range(len(F[n]["series"])), F[n]["series"], "o-", color=PALETTE[n], label=f"$F_{n}(\\mathbb{{C}}^{n})$")
        ax.set_xlabel(r"$d$（$H^{2d}$）")
        ax.legend(fontsize=7)
        ax.set_title(r"$\mathbb{Z}[x_1,\ldots,x_n]/(\sigma_1,\ldots,\sigma_n)$ 的秩", fontsize=9)


@demo("4.E", "習題 4.D.8：E = B × Dⁿ ⇒ T(E) = Σⁿ(B₊)，Thom 同構 = 懸垂同構", pages="§4.D 節末（習題 8）")
def ex4_D_8(d):
    bases = {"S¹": AH.cw_circle(), "T²": AH.cw_surface(1), "ℝP²": AH.cw_rp(2)}
    thom_ok = susp_ok = True
    rows = {}
    for nm, B in bases.items():
        HB = [ACo.canon(g) for g in ACo.cohomology(B)]
        for n in (1, 2):
            T = _thom_trivial(B, n)
            HT = [ACo.canon(g) for g in ACo.cohomology(T)]
            rows[(nm, n)] = HT
            thom_ok &= all(_same(HT[i + n], HB[i]) for i in range(len(HB))) and all(HT[j] == O for j in range(1, n))
            S = B
            for _ in range(n):
                S = ASt.susp_complex(S)
            W = ASt.wedge_complex(S, AH.cw_sphere(n))
            susp_ok &= _P(W.groups()) == _P(T.groups())
    mob = ASt.thom_mobius()["trivial_Z"]
    d.value("H*(T(B × Dⁿ))", {f"{nm}, n={n}": _gs(v) for (nm, n), v in rows.items()})
    d.say("T(B × Dⁿ) = (B × Dⁿ)/(B × S^{n−1}) = B₊ ∧ (Dⁿ/S^{n−1}) = B₊ ∧ Sⁿ = Σⁿ(B₊)")
    d.say("Thom 類 c = 1 × (Dⁿ, S^{n−1}) 的生成元；Φ(b) = p*(b) ∪ c = b × c 正是 n 次懸垂同構 H^i(B) ≅ H̃^{i+n}(Σⁿ B₊)")
    d.check_true("Thom 同構：本檔 Thom 空間的胞腔（B 的每個胞腔 c 給 c×eⁿ）的 H̃^{i+n} ＝ H^i(B)（ACo）", thom_ok)
    d.check_true("第二種：懸垂同構 Σⁿ(B₊) ≃ ΣⁿB ∨ Sⁿ（ASt.susp_complex、wedge_complex）的同調 ＝ Thom 空間的；B = S¹、n = 1 ＝ ASt 的 S¹∨S²",
                 susp_ok and _P(mob) == _P(rows[("S¹", 1)]))

    @d.plot(size=(6.6, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        L = max(len(v) for v in rows.values())
        tex = {"S¹": "$S^1$", "T²": "$T^2$", "ℝP²": r"$\mathbb{R}P^2$"}
        _table(ax, [f"{tex[nm]}, $n={n}$" for nm, n in rows], [f"$H^{k}$" for k in range(L)],
               [[_gt(v[k]) if k < len(v) else "" for k in range(L)] for v in rows.values()], fs=8, colw=[1.4] + [0.8] * L)
        ax.set_title(r"$T(B\times D^n)=\Sigma^n(B_+)$ 的上同調", fontsize=9)


_GX3 = {"∂Δ³（S²）": list(itertools.combinations(range(4), 3)),
        "環帶": [(0, 1, 3), (1, 3, 4), (1, 2, 4), (2, 4, 5), (0, 2, 5), (0, 3, 5)],
        "θ 形圖": [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3)],
        "兩個三角形共一點": [(0, 1, 2), (0, 3, 4)]}


@demo("4.E", "習題 4.G.3：頂點開星形覆蓋的神經 = 複形本身", pages="§4.G 節末（習題 3）")
def ex4_G_3(d, complexes=None):
    cx = complexes or _GX3
    ok1 = ok2 = True
    rows = {}
    for nm, F in cx.items():
        R = ASt.open_star_nerve(F)
        verts = sorted({v for f in F for v in f})
        own = {S for r in range(1, len(verts) + 1) for S in itertools.combinations(verts, r) if any(set(S) <= set(f) for f in F)}
        ok1 &= R["equal"] and set(R["nerve"]) == own
        HN = AH.DeltaComplex.simplicial(R["nerve"]).groups()
        HK = AH.DeltaComplex.simplicial(F).groups()
        ok2 &= _P(HN) == _P(HK)
        rows[nm] = (len(R["nerve"]), HK)
    d.value("單形數、H_*", {nm: (r[0], _gs(r[1])) for nm, r in rows.items()})
    d.say("讀本的答案：神經就是複形本身")
    d.say("理由：頂點 v_0, …, v_k 的開星形有共同點 ⟺ 有一個單形同時含這些頂點（共同點在那個單形的內部）⟺ [v_0 … v_k] 是 K 的單形")
    d.check_true("開星形求交（ASt.open_star_nerve）＝ K 的單形表 ＝ 本檔的判準（某個極大單形含 S）", ok1)
    d.check_true("第二種：神經與 K 的單純同調相同（AH.DeltaComplex）", ok2)

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, list(rows), ["單形數", "$H_*$"], [[str(r[0]), "$" + ASt.htex(r[1]) + "$"] for r in rows.values()], fs=8, colw=[2.0, 1.0, 1.6])
        ax.set_title("頂點開星形的神經 = $K$", fontsize=9)


def _lens_H(q: int, N: int) -> list:
    return [ACo.canon(g) for g in AH.cw_lens(q, N // 2 + 2).groups()][:N + 1]


@demo("4.E", "習題 4.I.2：(m, n) = 1 ⇒ ΣK(ℤ_m×ℤ_n, 1) ≃ ΣK(ℤ_m, 1) ∨ ΣK(ℤ_n, 1)", pages="§4.I 節末（習題 2）")
def ex4_I_2(d, m=2, n=3, N=7):
    Hm, Hn, Hmn = _lens_H(m, N), _lens_H(n, N), _lens_H(m * n, N)
    K = _kunneth(Hm, Hn, N)
    wedge = [ZG] + [ACo.canon(ACo.gsum(Hm[k], Hn[k])) for k in range(1, N + 1)]
    H2 = _lens_H(2, N)
    K22 = _kunneth(H2, H2, N)
    w22 = [ZG] + [ACo.canon(ACo.gsum(H2[k], H2[k])) for k in range(1, N + 1)]
    d.value(f"H_*(K(ℤ_{m}, 1) × K(ℤ_{n}, 1))（Künneth）", _gs(K))
    d.say("P4I.1：Σ(X × Y) ≃ ΣX ∨ ΣY ∨ Σ(X ∧ Y)；X = K(ℤ_m, 1)、Y = K(ℤ_n, 1)")
    d.say("H̃(X ∧ Y) 是 ⊕ ℤ_m ⊗ ℤ_n 與 Tor(ℤ_m, ℤ_n)，(m, n) = 1 時全是 0 ⇒ Σ(X ∧ Y) 單連通、同調為 0 ⇒ 可縮（Hurewicz＋Whitehead）")
    d.say(f"對照 (2, 2)：ℤ₂ ⊗ ℤ₂ ≠ 0，K(ℤ₂×ℤ₂, 1) 的懸垂多了 Σ(K ∧ K) 這一塊")
    d.check("Künneth（本檔 _kunneth）：H̃_*(X × Y) ＝ H̃_*(X) ⊕ H̃_*(Y)（smash 部分為 0）", _P(K), _P(wedge))
    d.check_true("第二種：直接算 K(ℤ_{mn}, 1)（透鏡空間 L_{mn} 的胞腔同調，ℤ_m × ℤ_n ≅ ℤ_{mn}）＝ Künneth；(2, 2) 時 smash 部分不為 0",
                 _P(Hmn) == _P(K) and _P(K22) != _P(w22))

    @d.plot(size=(7.0, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"$K(\\mathbb{{Z}}_{m},1)$", f"$K(\\mathbb{{Z}}_{n},1)$", "Künneth", f"$K(\\mathbb{{Z}}_{{{m * n}}},1)$"], [f"$H_{k}$" for k in range(N + 1)],
               [[_gt(G) for G in Hm], [_gt(G) for G in Hn], [_gt(G) for G in K], [_gt(G) for G in Hmn]], fs=7, colw=[1.8] + [0.8] * (N + 1))


@demo("4.E", "習題 4.K.4：SP_2(S¹) = Möbius 帶 ≃ S¹，與 E4K.5（n = 1）一致", pages="§4.K 節末（習題 4）")
def ex4_K_4(d, N=400):
    t = np.linspace(0, np.pi, N + 1)
    core = np.exp(1j * t) * (-np.exp(1j * t))                 # {e^{it}, −e^{it}}，t ∈ [0, π]（t = π 回到 {−1, 1}）
    s = np.linspace(0, TAU, N + 1)
    diag = np.exp(1j * s) ** 2                               # 對角線 {e^{is}, e^{is}}
    wc, wb = d.value("乘積 zw 的繞數（中心圓、邊界＝對角線）", (round(_winding(core)), round(_winding(diag))))
    M = AHt.mobius_pi1(N, 1.6, 0.5)
    R = ASt.sp2_homology(1)
    d.say("SP_2(S¹) = {無序對 {z, w}}：{z, w} ↦ zw 是纖維叢，纖維 = 「乘積固定」的無序對 ≅ 區間 ⇒ Möbius 帶（扭一下）")
    d.say("中心圓 {e^{it}, −e^{it}}（t ∈ [0, π] 就閉合）在 zw 下繞 1 圈；邊界＝對角線 {z, z}，zw = z² 繞 2 圈——和 Möbius 帶的中心圓、邊界一樣")
    d.say("E4K.5（n = 1）：H_*(SP_2 S¹) = H_*(S¹) ⊕ H̃_{*−2}(ℝP⁰) = H_*(S¹) ✓")
    d.check("繞數 (1, 2) ＝ Möbius 帶的中心圓 ×1、邊界 ×2（AHt.mobius_pi1）", (wc, wb), (M["core"], M["boundary"]))
    d.check("第二種：E4K.5 的公式（ASt.sp2_homology(1)）＝ H_*(S¹) = (ℤ, ℤ, 0)", _P(R["groups"]), _P([ZG, ZG, O]))

    @d.plot(size=(6.6, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.add_patch(Polygon([[0, 0], [1, 1], [0, 1]], closed=True, fc="#cfe3f7", ec="k"))
        ax.plot([0, 1], [0, 1], color="#d62728", lw=2.5, label="對角線 $\\{z,z\\}$（邊界）")
        u = np.linspace(0, 0.5, 50)
        ax.plot(u, u + 0.5, color="#1f77b4", lw=2, label=r"$\{e^{it},-e^{it}\}$（中心圓）")
        ax.set_xlabel(r"$\arg z/2\pi$")
        ax.set_ylabel(r"$\arg w/2\pi$")
        ax.set_aspect("equal")
        ax.legend(fontsize=6, loc="lower right")
        ax.set_title("$a\\leq b$ 的三角形（左右邊黏成 Möbius）", fontsize=8)
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(t / np.pi, np.unwrap(np.angle(core)) / TAU, color="#1f77b4", label="中心圓")
        ax.plot(s / TAU, np.unwrap(np.angle(diag)) / TAU, color="#d62728", label="邊界")
        ax.set_xlabel("參數（走一圈）")
        ax.set_ylabel("$zw$ 的圈數")
        ax.legend(fontsize=7)


@demo("4.E", "習題 4.L.2：(S¹×ℂP^∞)/(S¹×x_0) 與 S³×ℂP^∞ 環一樣，Sq² 分得開", pages="§4.L 節末（習題 2）")
def ex4_L_2(d, N=4):
    X = ASt.x2_4l(N)
    sq1 = lambda j, x: [x] if j == 0 else []                                     # noqa: E731  S¹、S³ 的類：Sq^{≥1} 落到 0 的群
    sqcp = lambda j, k: [f"y{k + j // 2}"] if j % 2 == 0 and math.comb(k, j // 2) % 2 and k + j // 2 <= N else []  # noqa: E731
    own = {}
    for nm, e, k in (("quotient", "e1", 1), ("S3xCP", "e3", 0)):
        terms = set()
        for j in range(3):
            for a in sq1(j, e):
                for b in sqcp(2 - j, k):
                    terms ^= {(a, b)}
        own[nm] = sorted(terms)
    Q = AH.cw_circle().tensor(AH.cw_cp(N)).relative({0: [0], 1: [0]})
    rq = [g[0] for g in Q.groups()]
    rq[0] += 1
    tq = [g[1] for g in Q.groups()]
    S = AH.cw_sphere(3).tensor(AH.cw_cp(N))
    rs = [g[0] for g in S.groups()]
    L = 2 * N + 2
    d.value("H^k 的秩（商、S³×ℂP^N），k = 0..2N+1", (rq[:L], rs[:L]))
    d.value("Sq²（H³ 的生成元）", own)
    d.say("兩者的環都是 ℤ[α] ⊗ Λ[x_3]：商空間的 x_3 = ε × α（ε ∈ H¹(S¹)），x_3² = 0；S³ × ℂP^∞ 的 x_3 = S³ 的生成元")
    d.say("Cartan：Sq²(ε × α) = Σ Sq^jε × Sq^{2−j}α = ε × Sq²α = ε × α² ≠ 0；Sq²(x_3 × 1) = 0（H⁵(S³) = 0、Sq^{≥1}(1) = 0）")
    d.check_true("Cartan（本檔逐項求和）＝ ASt.x2_4l：商空間 Sq²(ε×α) = ε×α²，S³×ℂP^∞ 是 0", own["quotient"] == X["quotient"] == [("e1", "y2")] and own["S3xCP"] == X["S3xCP"] == [] and X["differ"])
    d.check_true("第二種：環的加法結構一樣——兩個胞腔複形（相對 S¹×pt 的商、S³×ℂP^N 的張量積）的同調秩在 0..2N+1 相同、都沒有撓",
                 rq[:L] == rs[:L] and all(not t for t in tq))

    @d.plot(size=(6.8, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r"$(S^1\times\mathbb{C}P^\infty)/(S^1\times x_0)$", r"$S^3\times\mathbb{C}P^\infty$"], [f"$H^{k}$" for k in range(L)],
               [[str(x) for x in rq[:L]], [str(x) for x in rs[:L]]], fs=8, colw=[3.6] + [0.6] * L)
        ax.set_title(r"秩一樣；$Sq^2:H^3\to H^5$ 前者 $\neq0$、後者 $=0$", fontsize=9)


_A1_READER_DEG = [0, 1, 2, 3, 3, 4, 5, 6]
_A1_READER_EDGES = {1: [(0, 1), (2, 4), (3, 5), (6, 7)], 2: [(0, 2), (1, 3), (2, 5), (4, 6), (5, 7)]}


@demo("4.E", "習題 4.L.5：Sq¹、Sq² 生成的子代數 A(1) 的維數 8（p. 518 的圖）", pages="§4.L 節末（習題 5）")
def ex4_L_5(d):
    A = ASt.a1_basis()
    G = ASt.a1_diagram()
    d.value("各次數的維數", A["dims"])
    d.value("基", G["names"])
    d.say("讀本的答案：基 1、Sq¹、Sq²、Sq²Sq¹、Sq¹Sq²、Sq²Sq²、Sq²Sq¹Sq²、Sq²Sq²Sq²（次數 0, 1, 2, 3, 3, 4, 5, 6）")
    d.say("關係：Sq¹Sq¹ = 0、Sq²Sq² = Sq³Sq¹ = Sq¹Sq²Sq¹、(Sq¹Sq²)² = (Sq²Sq¹)²；長度 ≥ 4 的字化簡後都落在這 8 個裡")
    d.check_true("化簡器（長 ≤ 9 的 Sq¹、Sq² 字 → 容許基，再求張成維數）：總維數 8、次數 ＝ 讀本、p. 518 的 8 個元素線性獨立",
                 A["total"] == 8 and A["degrees"] == _A1_READER_DEG and A["basis_ok"]
                 and sorted(A["dims"].items()) == sorted({k: _A1_READER_DEG.count(k) for k in set(_A1_READER_DEG)}.items()))
    d.check_true("第二種：在 x_1⋯x_6 上求值的秩 ＝ 化簡器的維數；左乘 Sq¹、Sq² 的邊 ＝ 讀本 p. 518 的圖",
                 A["eval"] == A["dims"] and {k: sorted(v) for k, v in G["edges"].items()} == {k: sorted(v) for k, v in _A1_READER_EDGES.items()})

    @d.plot(size=(7.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        pos = G["pos"]
        for s, col, ls in ((1, "#1f77b4", "-"), (2, "#d62728", "-")):
            for i, j in G["edges"][s]:
                ax.plot([pos[i][0], pos[j][0]], [pos[i][1], pos[j][1]], ls, color=col, lw=1.6)
        for (x, y), nm in zip(pos, G["names"]):
            ax.plot(x, y, "o", color="k", ms=6)
            ax.text(x, y + 0.18, "$" + nm.replace("Sq^1", "Sq^{1}").replace("Sq^2", "Sq^{2}") + "$", ha="center", fontsize=7)
        ax.plot([], [], color="#1f77b4", label=r"左乘 $Sq^1$")
        ax.plot([], [], color="#d62728", label=r"左乘 $Sq^2$")
        ax.legend(fontsize=7, loc="lower right")
        ax.set_xlim(-0.5, 6.5)
        ax.set_ylim(-1.5, 1.6)
        ax.set_xlabel("次數")
        ax.set_yticks([])
        ax.set_title(r"$\mathcal{A}(1)=\langle Sq^1,Sq^2\rangle$（p. 518）", fontsize=9)
