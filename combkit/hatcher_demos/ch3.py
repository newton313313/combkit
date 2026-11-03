# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/ch3.py 複製；請改 hatcher_at 那份再同步。
"""
ch3.py —— 第 3 章 Cohomology 的演示（第一批：正文 3.0–3.3 的 50 個；第二批：附加主題 3.A–3.H 的 46 個；共 96 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_cohomology.py（ACo）、codes\\utils\\at_homology.py（AH）、
  codes\\utils\\at_pi1.py（AP）、codes\\utils\\at_cells.py（AC），演示表 notes\\plan_ch03.md §10，中文術語 notes\\plan_ch03.md §0（同構寫 ≅）。）

3.0（4）graph_cohomology、integrate_along_tree、transverse_curves、triangle_values
3.1（5）uct_toy、ext_table、rp_cohomology、lens_coefficients、hom_pi1
3.2（10）leibniz、graded_commutative、surface_cup、nonorientable_cup、moore_square、rp_ring、products_kunneth、hopf_pascal、
        james_products、tn_subcomplex_ring
3.3（11）orientation_walk、rp_orientability、fundamental_classes、cap_surface、poincare_duality_table、odd_euler、compact_supports、
        intersection_forms、alexander_duality、embedding_obstruction、lefschetz_duality
3.E（20）習題 3.1.3、3.1.6、3.1.8、3.1.10、3.2.1、3.2.3、3.2.4、3.2.5、3.2.6、3.2.7、3.2.15、3.2.18、3.3.6、3.3.9、3.3.16、3.3.20、
        3.3.22、3.3.24、3.3.26、3.3.27

本檔自己寫、ACo 還沒有的小算法（之後收進 ACo）：_ext_rule／_hom_rule（Ext、Hom 的 gcd 規則，獨立於 ACo.ext_group）、
  _rp_formula（H^*(ℝPⁿ; ℤ_m) 的手算答案）、_lens_formula（透鏡四種係數的讀本答案）、_arc_counts（三角形裡連接兩邊的弧數）、
  _std_J（標準辛矩陣）、_lucas_rows（Lucas 定理：Pascal 列內部全偶的 n）、_ideal_ranks（外代數的單項式理想：用 Exterior.mul 生成）、
  _disk_pair（Dⁿ = e⁰ ∪ e^{n−1} ∪ eⁿ 的胞腔鏈複形）、_z4_brute（ℤ₄ 上 ×2 的核／像與 Hom_{ℤ₄}(ℤ₄, ℤ₂) 的暴力列舉）、
  _series_div（冪級數除法：Poincaré 級數的閉式）、_tensor_g／_tor_g／_kunneth_h（同調的 Künneth 公式，含 Tor）、
  _cs_rule（連通和 H_1 的規則）、_egcd／_bezout_vec（擴展歐幾里得）、_symplectic_basis（反對稱么模形式的辛基底，整係數）、_pfaffian（Pfaffian 展開）。

第二批（附加主題 3.A–3.H，46 個；演示表 notes\\plan_ch03x.md §10，數字 §6；數學走 codes\\utils\\at_cohomology_x.py（ACx），另用 AHt、ASt）：
接在第一批的習題之後，第一批的 50 個演示沒有改；SECTIONS 多了 3.A–3.H（Bockstein 用鍵 3.EB，因為 3.E 已是習題的鍵），3.E 的說明改成含 3.A–3.H。
3.A（3）uct_homology_toy、tor_by_resolution、coefficient_counts
3.B（4）moore_product、kunneth_products、shuffle_triangulation、cube_face_signs
3.C（5）truncated_hopf、cp_infinity_product、divided_power_dual、gamma_mod_p、james_tensor_algebra
3.D（5）so_cell_series、so_integral_homology、stiefel_homology、rotation_ball、belt_trick
3.EB（5）bockstein_cochains、lens_bockstein_ring、minimal_blocks、rp_inf_square、so_bockstein（鍵 3.EB：3.E 已是習題的鍵）
3.F（4）direct_limits、padic_arithmetic、lim_one_truncation、hom_ext_sequences
3.G（4）transfer_covers、cyclic_invariants、monomial_reynolds、weyl_orders
3.H（4）twisted_circle、klein_characters、twisted_duality、tree_ends（3.H 習題 5 併在 tree_ends）
3.E（+12）習題 3.A.1、3.A.6、3.B.1、3.C.7、3.C.11、3.C.13、3.D.2、3.D.3、3.E.1、3.F.6、3.H.1、3.H.2（題意對照 ref\\ai\\ch3_reader.md 各節 Exercises 的 X 行）
第二批本檔自己寫、ACx 沒有的小算法：
  _rp_hom_formula（H_*(ℝPⁿ; ℤ_m) 的手算答案）、_zp_count（群裡 ℤ_p 直和項的個數）、_tensor_named（胞腔張量積並追蹤胞腔名稱，照 AH 的基的次序）、
  _qbinom（Gauss 二項式：格路徑下方面積的生成函數）、_conv（係數卷積）、_poly_prod（多項式連乘，截斷）、_word_rec（字數的遞迴 w(k) = Σ w(k − d)）、
  _pi_own（T3D.2 的 p_i：最小的 2 的冪使 i·p_i ≥ n）、_so_free_own（SO(n) 自由部分的度數）、_stiefel_formula（V_{n,2} 的同調）、_mod2_total（UCT 數 ℤ_2 總維數）、
  _rodrigues、_householder、_quat_rot（旋轉的三種寫法）、_vp（p 進賦值）、_block_rule（P3E.3 單塊的 BH 規則）、_digits_own（p 進位數字：逐次除以 p）、
  _ker_coker_brute（×n：ℤ_m → ℤ_m 的核、餘核窮舉）、_kernel_vec（∂ 的整數核，Smith）、_weight_inv（E3G.3 的權重條件窮舉）、_orbit_count（單項群不變式＝指數都被 d 整除的多重集）、
  _cartan_own、_positive_roots（Dynkin 圖的 Cartan 矩陣、單反射生成正根）、_fox1（一維表示的 Fox 導數）、_twisted_cover_minus（雙葉覆疊的 C⁻ 鏈複形）、
  _perm_mat（ℤ[ℤ_m] 的 t 作用）、_reduced_words（約化字的窮舉）、_element_orders（有限交換群元素階的窮舉）、_pont_sign（Tⁿ 胞腔的 Pontryagin 積的號）、_lattice_count。
"""
import itertools
import math
from fractions import Fraction

import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

from .core import PALETTE, demo, load

ACo = load("at_cohomology")
AH = load("at_homology")
AP = load("at_pi1")
AC = load("at_cells")
ACx = load("at_cohomology_x")                 # 第二批（3.A–3.H）
AHt = load("at_homotopy")
ASt = load("at_stable")

SECTIONS = [
    ("3.0", "Cohomology（introduction，pp. 185–189）"),
    ("3.1", "Cohomology Groups（pp. 190–206）"),
    ("3.2", "Cup Product（pp. 206–230）"),
    ("3.3", "Poincaré Duality（pp. 230–260）"),
    ("3.E", "Exercises（§3.1–§3.3 與 3.A–3.H 的節末習題）"),
    ("3.A", "Universal Coefficients for Homology（pp. 261–267）"),
    ("3.B", "The General Künneth Formula（pp. 268–280）"),
    ("3.C", "H-Spaces and Hopf Algebras（pp. 281–292）"),
    ("3.D", "The Cohomology of SO(n)（pp. 292–302）"),
    ("3.EB", "Bockstein Homomorphisms（3.E，pp. 303–310）"),
    ("3.F", "Limits and Ext（pp. 311–321）"),
    ("3.G", "Transfer Homomorphisms（pp. 321–327）"),
    ("3.H", "Local Coefficients（pp. 327–336）"),
]

TAU = 2 * math.pi
ZG, O, Z2 = (1, ()), (0, ()), (0, (2,))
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


def _cyc(m) -> tuple:
    """ℤ（m = 0）或 ℤ_m。"""
    return ZG if m == 0 else (0, (m,))


def _cnt(D, n) -> int:
    return len(D.simplices.get(n, []))


def _ovec(x) -> np.ndarray:
    return np.array([int(v) for v in x], dtype=object)


def _rvec(rng, n, lo=-3, hi=3) -> np.ndarray:
    return _ovec(rng.integers(lo, hi + 1, size=n))


def _order(G) -> float:
    r, tor = G
    return math.inf if r else math.prod(tor) if tor else 1


def _coef_name(m) -> str:
    return "ℤ" if m == 0 else "ℤ" + str(m).translate(_SUB)


def _coef_tex(m) -> str:
    return r"$\mathbb{Z}$" if m == 0 else rf"$\mathbb{{Z}}_{{{m}}}$"


# ---------------------------------------------------------------- 小工具（計算；ACo 還沒有）
def _ext_rule(H, m=0) -> tuple:
    """Ext(H, G) 的 gcd 規則（G = ℤ 或 ℤ_m）：自由部分給 0，ℤ_t 給 ℤ/tℤ = ℤ_t（m = 0）或 ℤ_m/tℤ_m = ℤ_gcd(t, m)。"""
    tors = [t if m == 0 else math.gcd(t, m) for t in H[1]]
    return ACo.canon((0, tuple(t for t in tors if t > 1)))


def _hom_rule(H, m=0) -> tuple:
    """Hom(H, G)：Hom(ℤ, G) = G、Hom(ℤ_t, ℤ) = 0、Hom(ℤ_t, ℤ_m) = ℤ_gcd(t, m)。"""
    if m == 0:
        return (H[0], ())
    tors = [m] * H[0] + [math.gcd(t, m) for t in H[1]]
    return ACo.canon((0, tuple(t for t in tors if t > 1)))


def _rp_formula(n, m) -> list:
    """H^k(ℝPⁿ; G) 的手算：胞腔上鏈的 δ_k = ×2（k 奇）或 0（k 偶）；G = ℤ（m = 0）或 ℤ_m。"""
    out = []
    for k in range(n + 1):
        if k == 0 or (k == n and n % 2 == 1):
            out.append(_cyc(m))
        elif m == 0:
            out.append(Z2 if k % 2 == 0 else O)
        else:
            g = math.gcd(2, m)
            out.append((0, (g,)) if g > 1 else O)
    return out


def _lens_formula(m, n, kind, p=0) -> list:
    """習題 3.1.10 的讀本答案（L_m^{2n−1}）：kind = "Z"、"Q"（回傳維數）、"Zm"、"Zp"（回傳維數）。"""
    N = 2 * n - 1
    if kind == "Z":
        return [ZG] + [O if k % 2 else (0, (m,)) for k in range(1, N)] + [ZG]
    if kind == "Q":
        return [1] + [0] * (N - 1) + [1]
    if kind == "Zm":
        return [(0, (m,))] * (N + 1)
    return [1] * (N + 1) if m % p == 0 else [1] + [0] * (N - 1) + [1]


def _arc_counts(a, b, c) -> tuple:
    """三角形 [v0 v1 v2] 的邊值 a = ψ(01)、b = ψ(12)、c = ψ(02)（c = a + b）：橫截弧的條數 |a|、|b|、|c|，
    連接兩邊的弧數 n_ab（繞 v1）、n_ac（繞 v0）、n_bc（繞 v2）= (|x| + |y| − |z|)/2。"""
    A, B, Cc = abs(a), abs(b), abs(c)
    return (_half(A + B - Cc), _half(A + Cc - B), _half(B + Cc - A))


def _half(x):
    """x/2（整除就回 int，否則回 float，核對「是非負整數」用）。"""
    return x // 2 if x % 2 == 0 else x / 2


def _std_J(g) -> np.ndarray:
    """標準辛矩陣：區塊 [[0, 1], [−1, 0]]，基 α_1, β_1, α_2, β_2, …"""
    J = np.zeros((2 * g, 2 * g), dtype=object)
    for i in range(g):
        J[2 * i, 2 * i + 1], J[2 * i + 1, 2 * i] = 1, -1
    return J


def _lucas_rows(N) -> list:
    """Lucas 定理：C(n, k) 奇 ⟺ k 的二進位位元 ⊆ n 的；內部（0 < k < n）全偶的列 n。"""
    return [n for n in range(1, N + 1) if all((k & ~n) != 0 for k in range(1, n))]


def _ideal_ranks(n, minimal) -> list:
    """Λ[α_1..α_n] / (最小缺漏單項式生成的理想)：理想用 Exterior.mul 把生成元乘上每個基單項式得到，回傳商的各維秩。"""
    E = ACo.Exterior(n)
    basis = [b for k in range(n + 1) for b in E.basis(k)]
    ideal = set()
    for mn in minimal:
        gen = {(): 1}
        for i in mn:
            gen = E.mul(gen, E.gen(i))
        for b in basis:
            ideal |= {mono for mono, c in E.mul(gen, {b: 1}).items() if c}
    return [math.comb(n, k) - sum(1 for x in ideal if len(x) == k) for k in range(n + 1)]


def _disk_pair(n) -> "AH.ChainComplex":
    """Dⁿ = e⁰ ∪ e^{n−1} ∪ eⁿ（n ≥ 2；e^{n−1} ∪ e⁰ = S^{n−1}，∂eⁿ = e^{n−1}）。"""
    assert n >= 2
    dims = [0] * (n + 1)
    dims[0] += 1
    dims[n - 1] += 1
    dims[n] += 1
    return AH.ChainComplex(dims, {n: [[1]]}, None, f"D{n}")


def _z4_brute() -> dict:
    """ℤ₄ 上 ×2 的核與像（暴力列舉）；Hom_{ℤ₄}(ℤ₄, ℤ₂) 的元素 1 ↦ a（a ∈ ℤ₂，要 ℤ₄ 線性：f(4·1) = 4a = 0 mod 2）；f∘(×2)：1 ↦ f(2) = 2a mod 2。"""
    ker2 = sorted({x for x in range(4) if (2 * x) % 4 == 0})
    im2 = sorted({(2 * x) % 4 for x in range(4)})
    homs = [a for a in range(2) if all(((x * a) % 2) == ((x % 4) * a) % 2 for x in range(8))]
    dual = [(2 * a) % 2 for a in homs]
    return dict(ker2=ker2, im2=im2, homs=homs, dual=dual)


def _series_div(num, den, N) -> list:
    """冪級數 num/den 的前 N+1 項（den[0] = ±1）。"""
    num = list(num) + [0] * (N + 1)
    out = []
    for k in range(N + 1):
        c = num[k] - sum(out[j] * (den[k - j] if k - j < len(den) else 0) for j in range(max(0, k - len(den) + 1), k))
        out.append(c // den[0])
    return out


def _tensor_g(A, B) -> tuple:
    r1, t1 = A
    r2, t2 = B
    tors = list(t2) * r1 + list(t1) * r2 + [math.gcd(a, b) for a in t1 for b in t2]
    return ACo.canon((r1 * r2, tuple(x for x in tors if x > 1)))


def _tor_g(A, B) -> tuple:
    tors = [math.gcd(a, b) for a in A[1] for b in B[1]]
    return ACo.canon((0, tuple(x for x in tors if x > 1)))


def _kunneth_h(HX, HY) -> list:
    """同調的 Künneth 公式：H_n(X×Y) ≅ ⊕_{i+j=n} H_i⊗H_j ⊕ ⊕_{i+j=n−1} Tor(H_i, H_j)。"""
    out = []
    for n in range(len(HX) + len(HY) - 1):
        parts = [_tensor_g(HX[i], HY[n - i]) for i in range(len(HX)) if 0 <= n - i < len(HY)]
        parts += [_tor_g(HX[i], HY[n - 1 - i]) for i in range(len(HX)) if 0 <= n - 1 - i < len(HY)]
        out.append(ACo.canon(ACo.gsum(*parts)))
    return out


def _cs_rule(H1a, H1b, both_nonorientable) -> tuple:
    """習題 3.3.6(a)（曲面，i = 1 = n − 1）：H_1(M_1 ♯ M_2) = H_1(M_1) ⊕ H_1(M_2)，兩個都不可定向時其中一個 ℤ₂ 變成 ℤ。"""
    r = H1a[0] + H1b[0]
    tors = list(H1a[1]) + list(H1b[1])
    if both_nonorientable:
        tors.remove(2)
        r += 1
    return ACo.canon((r, tuple(tors)))


def _egcd(a, b) -> tuple:
    """(s, t, g)：s·a + t·b = g = gcd(a, b)（g 可能為負，由呼叫者處理）。"""
    if b == 0:
        return 1, 0, a
    s, t, g = _egcd(b, a % b)
    return t, s - (a // b) * t, g


def _bezout_vec(a) -> tuple:
    """整數向量 a → (g, c)：Σ a_i c_i = g = gcd(a) ≥ 0。"""
    g, c = 0, [0] * len(a)
    for i, x in enumerate(a):
        x = int(x)
        if x == 0:
            continue
        if g == 0:
            g, c = x, [0] * len(a)
            c[i] = 1
            continue
        s, t, g2 = _egcd(g, x)
        c = [s * ci for ci in c]
        c[i] += t
        g = g2
    if g < 0:
        g, c = -g, [-ci for ci in c]
    return g, c


def _symplectic_basis(M) -> np.ndarray:
    """整係數反對稱、行列式 1 的矩陣 M（ω(u, v) = uᵀMv）→ 么模 P（行 e_1, f_1, e_2, f_2, …）使 PᵀMP = 標準 J（習題 3.3.27 的歸納證明）：
    取 e = 第一個基向量，ω(e, ·) 的係數 gcd = 1（M 么模）⇒ 擴展歐幾里得找 f，ω(e, f) = 1；v ↦ v − ω(v, f)e + ω(v, e)f 投影到 ⟨e, f⟩^⊥，
    投影的像的格用 Smith 取基 B，對 BᵀMB 遞迴。"""
    M = AH.Z(M)
    n = M.shape[0]
    if n == 0:
        return AH.Z(np.zeros((0, 0), dtype=object), (0, 0))

    def w(u, v):
        return int(AH.mm(AH.mm(AH.Z([list(u)]), M), AH.Z([[x] for x in v]))[0, 0])

    e = np.zeros(n, dtype=object)
    e[0] = 1
    row = [w(e, np.eye(n, dtype=int)[:, j].astype(object)) for j in range(n)]
    g, c = _bezout_vec(row)
    assert g == 1, "不是么模的反對稱形式"
    f = np.array(c, dtype=object)
    cols = []
    for i in range(n):
        v = np.zeros(n, dtype=object)
        v[i] = 1
        cols.append(v - w(v, f) * e + w(v, e) * f)
    A = AH.Z(np.array(cols, dtype=object).T, (n, n))
    S = AH.smith(A)
    dg = [int(S.D[i, i]) for i in range(n) if S.D[i, i] != 0]
    assert all(x == 1 for x in dg) and len(dg) == n - 2
    B = AH.Z(S.Ui[:, :n - 2], (n, n - 2))
    Mp = AH.mm(AH.mm(B.T, M), B)
    Pp = _symplectic_basis(Mp)
    rest = AH.mm(B, Pp) if n > 2 else AH.Z(np.zeros((n, 0), dtype=object), (n, 0))
    P = np.zeros((n, n), dtype=object)
    P[:, 0], P[:, 1] = e, f
    if n > 2:
        P[:, 2:] = rest
    return P


def _pfaffian(M) -> int:
    """Pf(A) = Σ_j (−1)^{j+1} a_{0j} Pf(A 去掉第 0、j 列行)（反對稱矩陣，偶數階）。"""
    n = len(M)
    if n == 0:
        return 1
    tot = 0
    for j in range(1, n):
        if M[0][j]:
            keep = [i for i in range(n) if i not in (0, j)]
            tot += (-1) ** (j + 1) * int(M[0][j]) * _pfaffian([[M[a][b] for b in keep] for a in keep])
    return tot


def _random_unimodular(rng, n, steps=6) -> np.ndarray:
    P = AH.Z(np.eye(n, dtype=int))
    for _ in range(steps):
        i, j = (int(x) for x in rng.integers(0, n, size=2))
        if i != j:
            P[i, :] += int(rng.integers(-1, 2)) * P[j, :]
    return P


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


def _heat(ax, M, rows=None, cols=None, title=None, fs=8):
    """整數矩陣的熱圖（數字寫在格子裡）。"""
    A = np.array(M, dtype=float)
    if A.ndim == 1:
        A = A[None, :]
    v = max(1.0, float(np.abs(A).max())) if A.size else 1.0
    ax.imshow(A, cmap="RdBu_r", vmin=-v, vmax=v)
    for (i, j), x in np.ndenumerate(A):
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


def _draw_graph(ax, V, E, tree=(), labels=None):
    """頂點排在圓上，重邊畫成不同彎度的弧（箭頭＝邊的方向）；樹邊畫粗綠色，labels[邊名] 寫在弧的中點。"""
    n = len(V)
    pos = {v: np.array([math.cos(math.pi + TAU * i / n), math.sin(math.pi + TAU * i / n)]) if n > 1 else np.zeros(2)
           for i, v in enumerate(V)}
    keys = [frozenset((a, b)) for _, a, b in E]
    seen = {}
    for (nm, a, b), key in zip(E, keys):
        k = seen.get(key, 0)
        seen[key] = k + 1
        tot = keys.count(key)
        P, Q = pos[a], pos[b]
        col, lw = ("#2ca02c", 2.6) if nm in tree else ("#1f77b4", 1.4)
        if a == b:
            ax.add_patch(_circle(P + np.array([0, 0.25 * (k + 1)]), 0.25 * (k + 1), col, lw))
            mid = P + np.array([0, 0.5 * (k + 1)])
        else:
            rad = 0.0 if tot == 1 else 0.7 * (k - (tot - 1) / 2) / ((tot - 1) / 2)
            if tuple(sorted((a, b))) != (a, b):
                rad = -rad
            ax.add_patch(FancyArrowPatch(P, Q, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=12,
                                         color=col, lw=lw, shrinkA=6, shrinkB=6))
            dx, dy = Q - P
            mid = (P + Q) / 2 + np.array([rad * dy, -rad * dx]) / 2
        ax.text(*mid, labels.get(nm, nm) if labels else nm, ha="center", va="center", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    for v, p in pos.items():
        ax.plot(*p, "ko", ms=6)
        ax.text(p[0] * 1.18, p[1] * 1.18 + 0.02, v, ha="center", va="center", fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.3, 1.3)
    ax.axis("off")


def _circle(c, r, col, lw):
    from matplotlib.patches import Circle
    return Circle(c, r, fill=False, color=col, lw=lw)


def _stix(fig):
    """微軟雅黑沒有 ⌣、⌢（U+2323、U+2322）：含 \\smile、\\frown 的字串改用 STIX 排數學。"""
    for t in fig.findobj(lambda o: hasattr(o, "get_text") and hasattr(o, "set_math_fontfamily")):
        if "\\smile" in t.get_text() or "\\frown" in t.get_text():
            t.set_math_fontfamily("stix")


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


# =============================================================================
# 3.0 Cohomology（introduction）
# =============================================================================
@demo("3.0", "圖的 H⁰、H¹：δ = ∂ᵀ", pages="pp. 185–187")
def graph_cohomology(d, V=None, E=None):
    V = list(V or ACo.X1_V)
    E = list(E or ACo.X1_E)
    C = ACo.graph_complex(V, E)
    H = d.value("H^*（直接 Smith）", ACo.cohomology(C))
    idx = {v: i for i, v in enumerate(V)}
    G = AC.Graph(len(V), [(idx[a], idx[b]) for _, a, b in E])
    c = G.components()
    tree = [E[i][0] for i in G.spanning_tree("bfs")]
    r = d.value("E − V + c", len(E) - len(V) + c)
    d.value("生成樹（AC）", tree)
    d.say(f"圖 X：V = {len(V)}、E = {len(E)}、{c} 個分支；上鏈 C⁰ = ℤ^V、C¹ = ℤ^E，δ₀ = ∂₁ᵀ（δφ(e) = φ(終點) − φ(起點)）")
    d.say(f"H⁰ = ker δ₀ = 分支上的常數函數 = ℤ^{c}；H¹ = coker δ₀ = ℤ^{r}（每條樹外邊一個生成元）")
    d.check("H⁰ = ℤ^c、H¹ = ℤ^{E−V+c}（直接 Smith）", _P(H), _P([(c, ()), (r, ())]))
    d.check("第二種算法：樹外邊數 E − |T|（AC 的生成樹）", len(E) - len(tree), H[1][0])
    d.check("H^n = Hom(H_n, ℤ)（萬有係數：圖的 H₀ 自由，沒有 Ext 項）", _P(ACo.uct(C)), _P(H))

    @d.plot(size=(6.4, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _draw_graph(ax, V, E, tree)
        ax.set_title(f"綠色＝生成樹；藍色的 {r} 條樹外邊各給 $H^1$ 一個生成元：$H^1\\cong\\mathbb{{Z}}^{{{r}}}$", fontsize=9)


@demo("3.0", "沿極大樹積分 ψ：落差＝在基本閉鏈上的值", pages="pp. 186–187")
def integrate_along_tree(d, tree="a"):
    V, E, psi = ACo.X1_V, ACo.X1_E, dict(ACo.X1_PSI)
    phi, mis = ACo.integrate_tree(V, E, psi, {tree}, "x")
    d.value("高度 φ", phi)
    d.value("樹外邊的落差", mis)
    d.say(f"ψ = {psi}；沿樹 {{{tree}}} 從 x 積分：φ(x) = 0、φ(y) = {phi['y']}")
    d.say("樹外邊 e 的落差 ψ(e) − (φ(終點) − φ(起點))＝ψ 在基本閉鏈 e − (樹上的路) 上的值；全為 0 ⟺ ψ = δφ")
    keys = sorted(mis)
    d.check("落差 = ψ(e) − ψ(t)（基本閉鏈 e − t 上的值）", [mis[e] for e in keys], [psi[e] - psi[tree] for e in keys])
    others = [nm for nm, _, _ in E if nm != tree]
    ok = True
    table = {tree: [mis.get(nm, 0) for nm, _, _ in E]}
    for t2 in others:
        _, m2 = ACo.integrate_tree(V, E, psi, {t2}, "x")
        table[t2] = [m2.get(nm, 0) for nm, _, _ in E]
        ok &= all(m2[e] == mis.get(e, 0) - mis.get(t2, 0) for e in m2)
    d.check_true("第二種算法：換樹重新積分，新落差 = 舊落差 − 舊落差(t′)（同一個上同調類）", ok)
    C = ACo.graph_complex(V, E)
    delta0 = AH.Z(C.d(1)).T
    pv = [psi[nm] for nm, _, _ in E]
    rest = [psi[nm] - mis.get(nm, 0) for nm, _, _ in E]
    d.check_true("第二種算法（Smith 格判定）：ψ ∉ Im δ，ψ − 落差 ∈ Im δ", (not ACo.in_lattice(delta0, pv)) and ACo.in_lattice(delta0, rest))

    @d.plot(size=(7.2, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _draw_graph(ax, V, E, {tree}, {nm: f"{nm}: {psi[nm]}" for nm, _, _ in E})
        ax.set_title(f"$\\psi$ 的值；樹 = {{{tree}}}，$\\varphi(y)={phi['y']}$", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        _bars(ax, [nm for nm, _, _ in E], [table[t] for t in table], [f"樹 {{{t}}}" for t in table], "四種樹的落差（樹邊為 0）")


@demo("3.0", "格子環面上的 ℤ₂ 橫截曲線：局部可積、全域有障礙", pages="pp. 187–188")
def transverse_curves(d, n=3):
    Tg = ACo.torus_grid(n)
    h, v = ACo.grid_curve_cocycle(n, "h"), ACo.grid_curve_cocycle(n, "v")
    d.value("格子環面 (V, E, F)", Tg.counts())
    d.value("H^*(T; ℤ₂)", ACo.cohomology(Tg.chain_complex(), 2))
    d.say(f"{n}×{n} 格子環面；水平曲線 y = 1/2 穿過 {len(ACo.grid_curve_edges(n, 'h'))} 條邊，ψ_h = 穿過的邊上取 1（mod 2）")
    d.say("每個三角形被曲線穿過 0 或 2 條邊 ⇒ δψ ≡ 0；但沿垂直迴圈積分得 1 ≠ 0 ⇒ ψ 不是 δφ")
    ok_cocycle = all(x % 2 == 0 for c in (h, v) for x in ACo.coboundary(Tg, 1, c))
    ok_not = not ACo.is_coboundary_mod(Tg, 1, h, 2) and not ACo.is_coboundary_mod(Tg, 1, v, 2)
    d.check_true("δψ ≡ 0（mod 2）且 ψ 不是上邊緣（Smith 格判定）", ok_cocycle and ok_not)
    zh, zv = ACo.grid_loop_cycle(n, "h", 1), ACo.grid_loop_cycle(n, "v", 1)
    vals = d.value("(ψ_h(z_h), ψ_h(z_v), ψ_v(z_h), ψ_v(z_v))",
                   (ACo.evaluate(h, zh, 2), ACo.evaluate(h, zv, 2), ACo.evaluate(v, zh, 2), ACo.evaluate(v, zv, 2)))
    d.check("第二種算法：在兩個迴圈上的值（Kronecker 配對）", vals, (0, 1, 1, 0))
    d.check("H¹(T; ℤ₂) = ℤ₂²（兩條曲線是對偶基）", _P(ACo.cohomology(Tg.chain_complex(), 2)), _P([Z2, (0, (2, 2)), Z2]))

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(n + 1):
            ax.plot([0, n], [i, i], color="0.75", lw=0.8)
            ax.plot([i, i], [0, n], color="0.75", lw=0.8)
        for i in range(n):
            for j in range(n):
                ax.plot([i, i + 1], [j, j + 1], color="0.75", lw=0.8)
        for kind, col in (("h", "#d62728"), ("v", "#1f77b4")):
            for e in ACo.grid_curve_edges(n, kind):
                p, q = sorted(e)
                dx, dy = ((q[0] - p[0] + 1) % n) - 1, ((q[1] - p[1] + 1) % n) - 1
                if dx < 0 or dy < 0 or (dx == 0 and dy == 0):
                    p, dx, dy = q, -dx, -dy
                ax.plot([p[0], p[0] + dx], [p[1], p[1] + dy], color=col, lw=3, alpha=0.7)
        ax.plot([0, n], [0.5, 0.5], "--", color="#d62728", lw=1.5, label="水平曲線（$\\psi_h$）")
        ax.plot([0.5, 0.5], [0, n], "--", color="#1f77b4", lw=1.5, label="垂直曲線（$\\psi_v$）")
        ax.set_aspect("equal")
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title("粗線＝曲線穿過的邊（取 1 mod 2）；對邊相黏成環面", fontsize=9)


@demo("3.0", "p. 189 的三角形：ψ₀₁ + ψ₁₂ = ψ₀₂ 與橫截弧", pages="p. 189")
def triangle_values(d):
    out = []
    for a, b, c in ACo.TRIANGLE_VALUES:
        out.append(_arc_counts(a, b, c))
        d.say(f"邊值 (ψ₀₁, ψ₁₂, ψ₀₂) = ({a}, {b}, {c})：弧數 (繞 v₁, 繞 v₀, 繞 v₂) = {out[-1]}")
    d.value("弧數", out)
    d.check_true("上閉鏈條件 ψ₀₁ + ψ₁₂ = ψ₀₂（δψ = 0）", all(a + b - c == 0 for a, b, c in ACo.TRIANGLE_VALUES))
    d.check_true("第二種算法：弧數 (|x|+|y|−|z|)/2 都是非負整數，且每邊的弧數加起來＝|邊值|",
                 all(all(isinstance(x, int) and x >= 0 for x in arcs) and arcs[0] + arcs[1] == abs(a)
                     and arcs[0] + arcs[2] == abs(b) and arcs[1] + arcs[2] == abs(c)
                     for arcs, (a, b, c) in zip(out, ACo.TRIANGLE_VALUES)))

    @d.plot(size=(7.2, 3.6))
    def _(fig):
        P = np.array([[0, 0], [1, 0], [0.5, 0.87]])          # v0, v1, v2
        for k, ((a, b, c), (nab, nac, nbc)) in enumerate(zip(ACo.TRIANGLE_VALUES, out)):
            ax = fig.add_subplot(1, 2, k + 1)
            ax.add_patch(Polygon(P, closed=True, fill=False, lw=1.5))
            for i, nm in enumerate(("v_0", "v_1", "v_2")):
                ax.text(*(P[i] + (P[i] - P.mean(0)) * 0.18), f"${nm}$", ha="center", va="center")
            for (vtx, e1, e2, cnt, col) in ((1, 0, 2, nab, "#d62728"), (0, 1, 2, nac, "#1f77b4"), (2, 0, 1, nbc, "#2ca02c")):
                o1, o2 = [i for i in range(3) if i != vtx]
                for t in range(1, int(cnt) + 1):
                    s = 0.5 * t / (int(cnt) + 1)
                    A_ = P[vtx] + s * (P[o1] - P[vtx])
                    B_ = P[vtx] + s * (P[o2] - P[vtx])
                    ax.plot([A_[0], B_[0]], [A_[1], B_[1]], color=col, lw=1.5)
            ax.text(0.5, -0.1, f"$\\psi_{{01}}={a}$", ha="center")
            ax.text(0.86, 0.47, f"$\\psi_{{12}}={b}$", ha="left")
            ax.text(0.14, 0.47, f"$\\psi_{{02}}={c}$", ha="right")
            ax.set_xlim(-0.35, 1.35)
            ax.set_ylim(-0.25, 1.05)
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"弧數 {nab}、{nac}、{nbc}", fontsize=9)


# =============================================================================
# 3.1 Cohomology Groups
# =============================================================================
@demo("3.1", "玩具複形 0→ℤ→0 ℤ→2 ℤ→0 ℤ→0：萬有係數定理", pages="pp. 190–191")
def uct_toy(d):
    C = ACo.UCT_TOY
    H = d.value("H_*", C.groups())
    Hc = d.value("H^*（直接）", ACo.cohomology(C))
    d.say(f"H_* = {_gs(H)}；上鏈複形 δ = ∂ᵀ：H^* = {_gs(Hc)}——ℤ₂ 從 H_1 移到 H^2（Ext 項）")
    d.check("直接 Smith：H^* = (ℤ, 0, ℤ₂, ℤ)", _P(Hc), _P([ZG, O, Z2, ZG]))
    d.check("第二種算法：UCT Hom(H_n, ℤ) ⊕ Ext(H_{n−1}, ℤ)", _P(ACo.uct(C)), _P(Hc))
    d.check("第二種算法：上鏈複形倒過來當鏈複形", _P(ACo.cohomology_rev(C)), _P(Hc))

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [f"n = {n}" for n in range(4)]
        cells = [[_gt(H[n]), _gt(ACo.hom_group(H[n])), _gt(ACo.ext_group(H[n - 1]) if n else O), _gt(Hc[n])] for n in range(4)]
        _table(ax, rows, ["$H_n$", r"$\mathrm{Hom}(H_n,\mathbb{Z})$", r"$\mathrm{Ext}(H_{n-1},\mathbb{Z})$", "$H^n$"], cells)


@demo("3.1", "Ext、Hom 的表：三條規則 vs 隨機自由分解", pages="pp. 193–195")
def ext_table(d, Hs=None, ms=(0, 2, 3, 4, 6), seed=1):
    Hs = list(Hs or [(1, ()), (0, (2,)), (0, (6,)), (1, (6,)), (2, (4, 3))])
    rng = np.random.default_rng(seed)
    ext = {(H, m): ACo.ext_group(H, m) for H in Hs for m in ms}
    hom = {(H, m): ACo.hom_group(H, m) for H in Hs for m in ms}
    d.value("Ext", {f"Ext({_g(H)}, {_coef_name(m)})": _g(G) for (H, m), G in ext.items()})
    d.say("Ext(H ⊕ H′, G) = Ext(H, G) ⊕ Ext(H′, G)；Ext(自由, G) = 0；Ext(ℤ_n, G) = G/nG")
    d.check("書上的例子 Ext(ℤ ⊕ ℤ₆, ℤ₄) = ℤ₂", _P([ACo.ext_group((1, (6,)), 4)]), _P([Z2]))
    d.check_true("ACo 的三條規則 = 本檔的 gcd 規則（Ext 與 Hom）",
                 all(ACo.same(ext[k], _ext_rule(*k)) and ACo.same(hom[k], _hom_rule(*k)) for k in ext))
    ok = True
    for H in Hs:
        r, t = H
        b = r + len(t)
        R = np.zeros((b, len(t)), dtype=object)
        for i, x in enumerate(t):
            R[r + i, i] = x
        R = AH.mm(_random_unimodular(rng, b), AH.Z(R, (b, len(t))))
        for m in ms:
            ok &= ACo.same(ACo.ext_resolution(R, m), ext[(H, m)])
            if m:
                ok &= ACo.same(ACo.hom_resolution(R, m), hom[(H, m)])
    d.check_true("第二種算法：隨機自由分解 0 → ℤ^a →R ℤ^b → H → 0，Ext = coker Rᵀ、Hom = ker Rᵀ", ok)

    @d.plot(size=(7.0, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [_gt(H) for H in Hs], [_coef_tex(m) for m in ms], [[_gt(ext[(H, m)]) for m in ms] for H in Hs], fs=8,
               colw=[1.4] + [1.0] * len(ms))
        ax.set_title(r"$\mathrm{Ext}(H,G)$：列 $H$、欄 $G$", fontsize=9)


@demo("3.1", "H^*(ℝPⁿ; ℤ_m)：胞腔上鏈 δ = ×2 或 0", pages="pp. 196–200")
def rp_cohomology(d, n=5, ms=(0, 2, 3, 4)):
    C = AH.cw_rp(n)
    res = {m: ACo.cohomology(C, m) for m in ms}
    for m in ms:
        d.say(f"H^*(ℝP{str(n).translate(_SUP)}; {_coef_name(m)}) = {_gs(res[m])}")
    d.value("H^*", {_coef_name(m): _gs(G) for m, G in res.items()})
    d.check_true("直接 Smith = 手算（δ_k = ×2（k 奇）或 0（k 偶））", all(_P(res[m]) == _P(_rp_formula(n, m)) for m in ms))
    d.check_true("第二種算法：UCT（Hom(H_k) ⊕ Ext(H_{k−1})，H_* 用 AH）", all(_P(res[m]) == _P(ACo.uct(C, m)) for m in ms))
    d.check("第二種算法：𝔽₂ 維數（mod 2 高斯消去）每維都是 1", ACo.cohomology_Fp(C, 2), [1] * (n + 1))

    @d.plot(size=(7.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [_coef_tex(m) for m in ms], [f"$H^{k}$" for k in range(n + 1)], [[_gt(G) for G in res[m]] for m in ms])
        ax.set_title(rf"$H^k(\mathbb{{R}}P^{{{n}}};G)$", fontsize=9)


@demo("3.1", "透鏡空間的四種係數：ℤ、ℚ、ℤ_m、ℤ_p", pages="p. 205（習題 10）")
def lens_coefficients(d, m=5, n=2, p=3):
    L = AH.cw_lens(m, n)
    Z_, Q_, Zm, Zp = ACo.cohomology(L), ACo.cohomology_Q(L), ACo.cohomology(L, m), ACo.cohomology_Fp(L, p)
    d.value("H^*(L; ℤ)", _gs(Z_))
    d.value("dim H^*(L; ℚ)", Q_)
    d.value("H^*(L; ℤ_m)", _gs(Zm))
    d.value(f"dim H^*(L; ℤ_{p})", Zp)
    d.say(f"L_{m}^{2 * n - 1}：胞腔每維一個，d_{{2k}} = ×{m}、d_{{2k+1}} = 0")
    d.check_true("直接算 = 讀本答案（ℤ：ℤ 在 0 與 2n−1、ℤ_m 在偶數維；ℚ；ℤ_m：每維；ℤ_p：p | m 像 ℤ_m，否則像 ℚ）",
                 _P(Z_) == _P(_lens_formula(m, n, "Z")) and Q_ == _lens_formula(m, n, "Q") and _P(Zm) == _P(_lens_formula(m, n, "Zm"))
                 and Zp == _lens_formula(m, n, "Zp", p))
    d.check_true("第二種算法：UCT（ℤ、ℤ_m、ℤ_p）與 Betti 數",
                 _P(ACo.uct(L)) == _P(Z_) and _P(ACo.uct(L, m)) == _P(Zm) and [len(G[1]) for G in ACo.uct(L, p)] == Zp and Q_ == L.betti())

    @d.plot(size=(7.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        N = 2 * n
        rows = [r"$\mathbb{Z}$", r"$\mathbb{Q}$（維數）", rf"$\mathbb{{Z}}_{{{m}}}$", rf"$\mathbb{{Z}}_{{{p}}}$（維數）"]
        cells = [[_gt(G) for G in Z_], [str(x) for x in Q_], [_gt(G) for G in Zm], [str(x) for x in Zp]]
        _table(ax, rows, [f"$H^{k}$" for k in range(N)], cells, colw=[1.6] + [1.0] * N)
        ax.set_title(rf"$L_{{{m}}}^{{{2 * n - 1}}}$ 的上同調", fontsize=9)


@demo("3.1", "H¹(X) = Hom(π₁X, ℤ)：曲面", pages="p. 198")
def hom_pi1(d, gmax=4):
    ori, non, ori_ab, non_ab = [], [], [], []
    for g in range(1, gmax + 1):
        ori.append(ACo.cohomology(AH.cw_surface(g))[1])
        non.append(ACo.cohomology(AH.cw_nonorientable(g))[1])
        r, _ = AP.abelianize([AP.surface_relator(g)], AP.surface_gens(g))
        ori_ab.append((r, ()))
        gens = "abcdefghij"[:g]
        r2, _ = AP.abelianize(["".join(x * 2 for x in gens)], gens)
        non_ab.append((r2, ()))
    d.value("H¹(M_g)", [_g(G) for G in ori])
    d.value("H¹(N_g)", [_g(G) for G in non])
    d.say("H¹(X; ℤ) = Hom(H₁X, ℤ) = Hom(π₁X, ℤ)（H₀ 自由，Ext 項為 0；ℤ 交換，同態經過交換化）")
    d.check("胞腔上同調：H¹(M_g) = ℤ^{2g}、H¹(N_g) = ℤ^{g−1}",
            _P(ori + non), _P([(2 * g, ()) for g in range(1, gmax + 1)] + [(g - 1, ()) for g in range(1, gmax + 1)]))
    d.check("第二種算法：π₁ 的交換化（AP）的秩＝Hom(π₁, ℤ) 的秩（撓被 Hom(−, ℤ) 殺掉）", _P(ori_ab + non_ab), _P(ori + non))

    @d.plot(size=(6.0, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"g={g}" for g in range(1, gmax + 1)], [[G[0] for G in ori], [G[0] for G in non]],
              ["$H^1(M_g)$ 的秩", "$H^1(N_g)$ 的秩"], r"$H^1=\mathrm{Hom}(\pi_1,\mathbb{Z})$：$N_g$ 的 $\mathbb{Z}_2$ 消失")


# =============================================================================
# 3.2 Cup Product
# =============================================================================
def _sx(t) -> str:
    return "[" + "".join(str(x) for x in t) + "]"


@demo("3.2", "L3.6：杯積的 Leibniz 公式逐項展開", pages="p. 206")
def leibniz(d, k=1, l=1, seed=0):
    T = ACo.leibniz_terms(k, l)
    d.value("左邊項數", len(T["lhs"]))
    d.value("右邊項數（抵消前）", len(T["rhs1"]) + len(T["rhs2"]))
    s, f, b = T["cancel"][0]
    d.say(f"在 [v_0..v_{k + l + 1}] 上展開：右邊兩項 ±φ{_sx(f)}ψ{_sx(b)} 抵消（i = k+1 與 i = 0），其餘 {len(T['rest'])} 項與左邊一一相同")
    d.check_true("逐項比對：抵消一對後，右邊＝左邊", T["equal"] and len(T["rest"]) == len(T["lhs"]) == k + l + 2)
    rng = np.random.default_rng(seed)
    D = AH.simplex_boundary(k + l + 1)
    ok = True
    for _ in range(5):
        phi, psi = _rvec(rng, _cnt(D, k)), _rvec(rng, _cnt(D, l))
        lhs = ACo.coboundary(D, k + l, ACo.cup(D, phi, k, psi, l))
        rhs = ACo.cup(D, ACo.coboundary(D, k, phi), k + 1, psi, l) + (-1) ** k * ACo.cup(D, phi, k, ACo.coboundary(D, l, psi), l + 1)
        ok &= all(a == b_ for a, b_ in zip(lhs, rhs))
    d.check_true(f"第二種算法：∂Δ^{k + l + 2} 上 5 組隨機整數上鏈的數值核對", ok)

    @d.plot(size=(7.0, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.axis("off")
        ax.text(0.02, 0.95, r"左邊 $\delta(\varphi\smile\psi)(\sigma)$", fontsize=10, transform=ax.transAxes)
        for i, (sg, F, B) in enumerate(T["lhs"]):
            ax.text(0.04, 0.85 - 0.08 * i, f"{'+' if sg > 0 else '-'} φ{_sx(F)} ψ{_sx(B)}", fontsize=10, transform=ax.transAxes)
        ax.text(0.52, 0.95, r"右邊 $\delta\varphi\smile\psi+(-1)^k\varphi\smile\delta\psi$", fontsize=10, transform=ax.transAxes)
        allr = T["rhs1"] + T["rhs2"]
        for i, (sg, F, B) in enumerate(allr):
            canc = (sg, F, B) in T["cancel"]
            ax.text(0.54, 0.85 - 0.08 * i, f"{'+' if sg > 0 else '-'} φ{_sx(F)} ψ{_sx(B)}" + ("   （抵消）" if canc else ""),
                    fontsize=10, color="#d62728" if canc else "k", transform=ax.transAxes)
        _stix(fig)


@demo("3.2", "分次交換：ε_n = (−1)^{n(n+1)/2} 與 ρ 是鏈映射", pages="pp. 215–216")
def graded_commutative(d, N=6):
    eps = d.value("ε_n", [ACo.reversal_sign(n) for n in range(2 * N)])
    d.say("把 n 單形的頂點倒過來：ρ(σ) = ε_n σ̄；ρ 是鏈映射且鏈同倫於恆等 ⇒ φ⌣ψ = (−1)^{kℓ} ψ⌣φ（T3.11）")
    d.check_true("ε_{k+ℓ} = (−1)^{kℓ} ε_k ε_ℓ（0 ≤ k, ℓ < N）",
                 all(eps[k + l] == (-1) ** (k * l) * eps[k] * eps[l] for k in range(N) for l in range(N)))
    d.check_true("第二種算法：ρ 是鏈映射（形式鏈 ∂ρσ = ρ∂σ，n = 1..N−1）", all(ACo.rho_chain_map(n) for n in range(1, N)))
    sq = AH.square_delta("T")
    ea = np.zeros(_cnt(sq, 1), dtype=object)
    eb = ea.copy()
    ea[sq.index(1, "a")] = 1
    eb[sq.index(1, "b")] = 1
    top = np.zeros(_cnt(sq, 2), dtype=object)
    top[sq.index(2, "U")], top[sq.index(2, "L")] = 1, -1
    R = ACo.RingF(sq, 10007, reps={1: [ea, eb], 2: [top]})
    PT = R.product(1, 1)
    vals = d.value("T² 上 ⟨x_i⌣x_j, [T]⟩", [[R.lift(PT[i, j, 0]) for j in range(2)] for i in range(2)])
    d.check_true("例子：T² 上 α⌣β = −β⌣α、α² = β² = 0（𝔽_p 上同調環）", vals[0][1] == -vals[1][0] != 0 and vals[0][0] == vals[1][1] == 0)

    @d.plot(size=(5.6, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = [[eps[k + l] * eps[k] * eps[l] for l in range(N)] for k in range(N)]
        _heat(ax, M, [f"k={k}" for k in range(N)], [f"ℓ={l}" for l in range(N)],
              r"$\varepsilon_{k+\ell}\varepsilon_k\varepsilon_\ell=(-1)^{k\ell}$")


@demo("3.2", "M_g 的杯積矩陣：α_i·β_j = δ_ij γ", pages="pp. 207–208（E3.7）")
def surface_cup(d, g=2):
    M = d.value("⟨x⌣y, [M]⟩", ACo.surface_cup_matrix(g))
    P = ACo.surface_polygon(g)
    d.say(f"4g = {4 * g} 邊形錐到中心：Δ-結構 (V, E, F) = {P.D.counts()}；α_i、β_i 是弧的上閉鏈（穿過 a_i、b_i 的次數）")
    d.check("弧的上閉鏈：矩陣＝標準辛矩陣 J", M.tolist(), _std_J(g).tolist())
    R = ACo.RingF(P.D, 10007, reps={1: [P.edge_chain(x) for x in P.letters], 2: [P.fundamental()]})
    PR = R.product(1, 1)
    M2 = [[R.lift(PR[i, j, 0]) for j in range(2 * g)] for i in range(2 * g)]
    d.check("第二種算法：𝔽_p 上同調環的對偶基（RingF，代表閉鏈 a_i、b_i、[M]）", M2, M.tolist())
    d.check("H^*(M_g) = (ℤ, ℤ^{2g}, ℤ)", _P(ACo.cohomology(P.D.chain_complex())), _P([ZG, (2 * g, ()), ZG]))

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [f"$\\{x}_{i}$" for i in range(1, g + 1) for x in ("alpha", "beta")]
        _heat(ax, M, names, names, r"$\langle x\smile y,[M_g]\rangle$")
        _stix(fig)


@demo("3.2", "N_g 的杯積（ℤ₂）：α_i² ≠ 0、α_i α_j = 0", pages="p. 208（E3.8）")
def nonorientable_cup(d, g=3):
    M = d.value("⟨x⌣y, [N]⟩（mod 2）", ACo.nonorientable_cup_matrix(g))
    P = ACo.nonorientable_polygon(g)
    d.say(f"a₁a₁a₂a₂… 的 {2 * g} 邊形；ℤ₂ 係數 H¹ = ℤ₂^{g}，杯積配對＝單位矩陣（非退化、不交錯 ⇒ 不可定向）")
    d.check("弧的上閉鏈：矩陣＝單位矩陣", np.array(M).tolist(), np.eye(g, dtype=int).tolist())
    R = ACo.RingF(P.D, 2)
    PN = R.product(1, 1)[:, :, 0]
    d.check_true("第二種算法：RingF(·, 2) 的配對秩 = g 且有 x² ≠ 0（𝔽₂ 上非退化、不交錯 ⟺ 合同於單位矩陣）",
                 R.dim(1) == g and ACo.rank_p(PN, 2) == g and any(PN[i, i] % 2 for i in range(g)))
    d.check("H^*(N_g; ℤ₂) = (ℤ₂, ℤ₂^g, ℤ₂)", _P(ACo.cohomology(P.D.chain_complex(), 2)), _P([Z2, (0, (2,) * g), Z2]))

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [f"$\\alpha_{i}$" for i in range(1, g + 1)]
        _heat(ax, np.array(M, dtype=int), names, names, r"$\langle x\smile y,[N_g]\rangle$（mod 2）")
        _stix(fig)


@demo("3.2", "S¹ ∪_m e²（ℤ_m）：α² = (0+1+…+(m−1))β", pages="pp. 208–209（E3.9）")
def moore_square(d, m=4, mmax=10):
    r = ACo.moore_square(m)
    d.value("φ 在徑向邊上", r["radial"])
    d.value("(φ⌣φ)(T_i)", r["tri"])
    val = d.value("α² 在 ΣT_i 上", r["value"])
    d.say(f"m = {m}：φ(e) = 1、φ(r_i) = i ⇒ (φ⌣φ)(T_i) = i；Σ i = m(m−1)/2 ≡ {val}（mod {m}）——m 偶時 α² = (m/2)β ≠ 0")
    d.check("求值：(φ⌣φ)(T_i) = i、和 = m(m−1)/2 mod m", (r["tri"], val), ([i % m for i in range(m)], (m * (m - 1) // 2) % m))
    d.check_true("第二種算法（Smith 格判定）：α² − cβ 是上邊緣；α² 是上邊緣 ⟺ c = 0 ⟺ m 奇",
                 r["multiple_ok"] and r["zero"] == (val == 0) == (m % 2 == 1))
    vals = [ACo.moore_square(k)["value"] for k in range(2, mmax + 1)]
    d.value(f"c（m = 2..{mmax}）", vals)

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.bar(range(m), r["tri"], color=PALETTE[0])
        ax.set_xlabel("$T_i$")
        ax.set_title(rf"$(\varphi\smile\varphi)(T_i)=i$（$m={m}$）", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ax.bar(range(2, mmax + 1), vals, color=[PALETTE[1] if v else PALETTE[7] for v in vals])
        ax.set_xlabel("m")
        ax.set_title(r"$\alpha^2=c\beta$ 的 $c$：$m$ 偶時 $c=m/2$", fontsize=9)
        _stix(fig)


@demo("3.2", "ℝPⁿ 的單純模型：H^*(ℝPⁿ; ℤ₂) = ℤ₂[α]/(α^{n+1})", pages="pp. 210–212（T3.12）")
def rp_ring(d, n=3):
    D = AH.cross_polytope(n, "rp")
    R = ACo.RingF(D, 2)
    a = R.cocycles[1][0]
    pows = {1: a}
    for k in range(2, n + 1):
        pows[k] = ACo.cup(D, pows[k - 1], k - 1, a, 1, 2)
    d.value("單形數", D.counts())
    co = d.value("α^k 的座標", [int(R.coords(k, pows[k])[0]) for k in range(1, n + 1)])
    d.say(f"交叉多胞形 ∂(±e_i) 的對蹠商：單形數 {D.counts()}；α 生成 H¹(ℝP{str(n).translate(_SUP)}; ℤ₂)，逐次杯積 α^k")
    d.check("每個 H^k(ℝPⁿ; ℤ₂) 一維", [R.dim(k) for k in range(n + 1)], [1] * (n + 1))
    d.check("α^k 在 H^k 的基上的座標 = 1（k = 1..n）", co, [1] * n)
    d.check_true("第二種算法（Smith 格判定，不經 RingF）：α^k 不是上邊緣",
                 all(not ACo.is_coboundary_mod(D, k, pows[k], 2) for k in range(1, n + 1)))

    @d.plot(size=(6.0, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cnt = D.counts()
        ax.bar(range(n + 1), cnt, color=PALETTE[0])
        for k in range(n + 1):
            ax.text(k, cnt[k], "1" if k == 0 else rf"$\alpha^{k}\neq0$", ha="center", va="bottom", fontsize=9)
        ax.set_xlabel("維數 k")
        ax.set_ylabel("單形數")
        ax.set_title(rf"$\mathbb{{R}}P^{{{n}}}$ 的單純模型：$\mathbb{{Z}}_2[\alpha]/(\alpha^{{{n + 1}}})$", fontsize=9)


@demo("3.2", "Künneth：T²、S²×S²、ℝP^∞×ℝP^∞", pages="pp. 214–220")
def products_kunneth(d, N=5):
    pf = ACo.product_forms()
    a, b = pf["T2"]["matrix"], pf["S2xS2"]["matrix"]
    d.value("T² 的 ⟨α_i⌣α_j⟩", a)
    d.value("S²×S² 的 ⟨α_i⌣α_j⟩", b)
    d.say(f"積的階梯剖分：T² 的單形數 {pf['T2']['counts']}、S²×S² 的 {pf['S2xS2']['counts']}；α_i = p_i^*u（叉積）")
    d.check_true("積剖分的叉積：T² 交錯 ±1（α₁α₂ = −α₂α₁），S²×S² 對稱 ±1（α₁α₂ = α₂α₁）、α_i² = 0",
                 a[0][0] == a[1][1] == 0 and a[0][1] == -a[1][0] and abs(a[0][1]) == 1
                 and b[0][0] == b[1][1] == 0 and b[0][1] == b[1][0] and abs(b[0][1]) == 1)
    S1, S2 = AH.cw_circle(), AH.cw_sphere(2)
    t2 = ACo.cohomology_Q(S1.tensor(S1))
    s22 = ACo.cohomology_Q(S2.tensor(S2))
    rr = d.value(f"dim H^k(ℝP^{N}×ℝP^{N}; ℤ₂)", ACo.cohomology_Fp(AH.cw_rp(N).tensor(AH.cw_rp(N)), 2))
    d.check_true("第二種算法：胞腔張量積的 Betti 數 = Poincaré 多項式相乘 = 積剖分的 mod 2 Betti 數",
                 t2 == ACo.poly_mul([1, 1], [1, 1]) == pf["T2"]["betti_mod2"]
                 and s22 == ACo.poly_mul([1, 0, 1], [1, 0, 1]) == pf["S2xS2"]["betti_mod2"])
    d.check("ℤ₂[α₁, α₂]：k 次的單項式有 k+1 個（k ≤ N）", rr[:N + 1], [k + 1 for k in range(N + 1)])

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        for i, (ys, ttl) in enumerate(((t2, "$T^2$"), (s22, r"$S^2\times S^2$"), (rr[:N + 1], rf"$\mathbb{{R}}P^{N}\times\mathbb{{R}}P^{N}$（$\mathbb{{Z}}_2$）"))):
            ax = fig.add_subplot(1, 3, i + 1)
            ax.bar(range(len(ys)), ys, color=PALETTE[i])
            ax.set_title(ttl, fontsize=9)
            ax.set_xlabel("k")


@demo("3.2", "Hopf：ℝⁿ 是可除代數 ⇒ n = 2^r（Pascal mod 2）", pages="pp. 220–222")
def hopf_pascal(d, N=32):
    rows = ACo.pascal_mod2(N)
    tp = d.value("內部全偶的列", ACo.two_power_rows(N))
    d.say("(1+x)^n = 1 + x^n in ℤ₂[x] ⟺ 0 < k < n 時 C(n, k) 都偶 ⟺ n 是 2 的冪；Hopf 的論證用 H^*(ℝP^{n−1}×ℝP^{n−1}; ℤ₂)")
    d.check("Pascal mod 2（math.comb 與逐列 XOR）：內部全偶 ⟺ n = 2^r",
            (rows == ACo.pascal_mod2_rec(N), tp), (True, [2 ** r for r in range(N.bit_length()) if 2 ** r <= N]))
    d.check("第二種算法：(1+x)^n 逐次乘（ACo.hopf_dims）與 Lucas 定理（位元包含）", (ACo.hopf_dims(N), _lucas_rows(N)), (tp, tp))

    @d.plot(size=(5.4, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        A = np.zeros((N + 1, N + 1))
        for n, r in enumerate(rows):
            A[n, :len(r)] = r
        ax.imshow(A, cmap="Greys", interpolation="nearest")
        for n in tp:
            ax.axhline(n, color="#d62728", lw=0.8, alpha=0.6)
        ax.grid(False)
        ax.set_xlabel("k")
        ax.set_ylabel("n")
        ax.set_title(r"$\binom{n}{k}$ mod 2；紅線＝內部全偶的列 $n=2^r$", fontsize=9)


@demo("3.2", "James 約化積 J(Sⁿ)：e_i e_j = c e_{i+j}", pages="pp. 224–225（P3.22）")
def james_products(d, m=5):
    Je, Jo = ACo.james(2, m), ACo.james(3, m)
    d.value("n 偶（n = 2）的 c(i, j)", Je)
    d.value("n 奇（n = 3）的 c(i, j)", Jo)
    d.say("H^*((Sⁿ)^m) 裡 q^*x_k = e_k（初等對稱和）；n 偶：除冪代數 Γ[x]（c = C(i+j, i)），n 奇：Λ[x₁] ⊗ Γ[x₂]")
    d.check_true("對稱和展開 = 書上的公式（n = 2、3）",
                 all(Je[k] == ACo.james_formula(2, *k) for k in Je) and all(Jo[k] == ACo.james_formula(3, *k) for k in Jo))
    d.check_true("第二種算法：x₁^m = m!·x_m（n 偶，直接展開 (Σα_i)^m）；n 奇 x₁² = 0；除冪代數 x^i/i! 精確驗證",
                 all(ACo.james_power(2, k) == math.factorial(k) for k in range(1, m + 1)) and ACo.james_power(3, 2) == 0
                 and ACo.divided_power_check(m))

    @d.plot(size=(7.2, 3.6))
    def _(fig):
        for i, (J, ttl) in enumerate(((Je, "$n$ 偶：$\\binom{i+j}{i}$"), (Jo, "$n$ 奇"))):
            ax = fig.add_subplot(1, 2, i + 1)
            M = np.full((m, m), np.nan)
            for (a_, b_), c in J.items():
                M[a_ - 1, b_ - 1] = c
            ax.imshow(np.nan_to_num(M, nan=0), cmap="Blues")
            for (a_, b_), c in J.items():
                ax.text(b_ - 1, a_ - 1, str(c), ha="center", va="center", fontsize=9)
            ax.set_xticks(range(m))
            ax.set_xticklabels(range(1, m + 1))
            ax.set_yticks(range(m))
            ax.set_yticklabels(range(1, m + 1))
            ax.grid(False)
            ax.set_xlabel("j")
            ax.set_ylabel("i")
            ax.set_title(ttl, fontsize=9)


@demo("3.2", "E3.23：Tⁿ 的子複形，H^* = Λ/(最小缺漏胞腔)", pages="pp. 225–226（E3.23）")
def tn_subcomplex_ring(d, n=3, cells=None):
    allc = [c for k in range(n + 1) for c in itertools.combinations(range(1, n + 1), k)]
    cells = list(cells) if cells is not None else [c for c in allc if c not in ((1, 2, 3), (2, 3))]
    t = ACo.tn_subcomplex(n, cells)
    d.value("最小缺漏胞腔", t["minimal"])
    d.value("商環的秩", t["ring_ranks"])
    d.say(f"Tⁿ 的胞腔 ↔ {{1..{n}}} 的子集（胞腔邊界全 0）；子複形 X 的 H^* = Λ[α_1..α_n]/(α_S：S 是最小缺漏胞腔)")
    d.check("商環的基（不含最小缺漏的子集）＝ X 的胞腔數（胞腔上同調）", t["ring_ranks"], t["cell_ranks"])
    d.check("第二種算法：用 Exterior.mul 把最小缺漏單項式乘上每個基單項式生成理想，Λ 的秩減去理想的秩",
            _ideal_ranks(n, t["minimal"]), t["cell_ranks"])

    @d.plot(size=(6.4, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        pos = {}
        for k in range(n + 1):
            lev = [c for c in allc if len(c) == k]
            for i, c in enumerate(lev):
                pos[c] = ((i - (len(lev) - 1) / 2) * 1.2, k)
        cs = set(map(tuple, cells))
        for c in allc:
            for f in itertools.combinations(c, len(c) - 1) if c else []:
                ax.plot([pos[c][0], pos[f][0]], [pos[c][1], pos[f][1]], color="0.8", lw=0.8, zorder=0)
        for c in allc:
            col = "#1f77b4" if c in cs else ("#d62728" if c in t["minimal"] else "0.6")
            ax.scatter(*pos[c], s=500, color=col, zorder=2)
            ax.text(*pos[c], "".join(map(str, c)) or "∅", ha="center", va="center", color="white", fontsize=8, zorder=3)
        ax.axis("off")
        ax.set_title("藍＝X 的胞腔；紅＝最小缺漏（理想的生成元）；灰＝其他缺漏", fontsize=9)


# =============================================================================
# 3.3 Poincaré Duality
# =============================================================================
def _draw_band(ax, n, twist, title):
    geo = ACo.band_geometry(n, twist)
    for i, (nm, pts) in enumerate(geo.items()):
        ax.add_patch(Polygon(np.array(pts, dtype=float), closed=True, fc=PALETTE[0] if nm.startswith(("U", "A")) else PALETTE[5],
                             ec="k", alpha=0.45, lw=0.8))
        c = np.mean(np.array(pts, dtype=float), axis=0)
        ax.text(*c, nm, ha="center", va="center", fontsize=7)
    ax.plot([0, 0], [0, 1], color="#d62728", lw=3)
    ax.plot([n, n], [0, 1], color="#d62728", lw=3)
    ax.set_xlim(-0.3, n + 0.3)
    ax.set_ylim(-0.4, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=9)


@demo("3.3", "沿 Möbius 帶傳遞局部定向：回來時翻號", pages="pp. 233–234")
def orientation_walk(d, n=4):
    mw, cw = ACo.mobius_walk(n, True), ACo.mobius_walk(n, False)
    Db, _ = ACo._band(n, True)
    Dc, _ = ACo._band(n, False)
    d.value("Möbius 帶的正負號序列", mw)
    d.value("圓柱的正負號序列", cw)
    d.say(f"{n} 個正方形（{2 * n} 個三角形）排成一圈；從 U₀ 帶著 +1 出發，經過共用邊時要在邊上抵消")
    d.say("走完一圈回到 U₀：圓柱得 +1（一致），Möbius 帶得 −1（矛盾 ⇒ 不可定向）")
    d.check("傳遞正負號：回到 U₀ 時（Möbius, 圓柱）", (mw[-1], cw[-1], all(x == 1 for x in mw[:-1])), (-1, 1, True))
    d.check("第二種算法：定向雙葉覆疊的分支數（Möbius 1、圓柱 2）與小圓盤轉換的行列式乘積",
            (ACo.double_cover_components(Db), ACo.double_cover_components(Dc), ACo.mobius_monodromy(n)[1]), (1, 2, -1))
    d.check("兩者 H_* 相同 (ℤ, ℤ, 0)：H₂ = 0（有邊界），定向要靠局部傳遞", (_P(Db.groups()), _P(Dc.groups())), (_P([ZG, ZG, O]),) * 2)

    @d.plot(size=(7.2, 3.6))
    def _(fig):
        _draw_band(fig.add_subplot(2, 1, 1), n, False, "圓柱：右邊（紅）直接黏回左邊，回來 +1")
        _draw_band(fig.add_subplot(2, 1, 2), n, True, "Möbius 帶：最後一格翻過來黏，回來 $-1$")


@demo("3.3", "ℝPⁿ 可定向 ⟺ n 奇", pages="p. 234")
def rp_orientability(d, nmax=7):
    res = [ACo.rp_orientable(n) for n in range(1, nmax + 1)]
    d.value("(H_n = ℤ?, det(−𝟙) = 1?)", res)
    d.say("ℝPⁿ = Sⁿ/±1：對蹠映射 −𝟙 保持定向 ⟺ det(−𝟙_{n+1}) = (−1)^{n+1} = 1 ⟺ n 奇")
    d.check("胞腔 H_n(ℝPⁿ) = ℤ ⟺ n 奇", [h for h, _ in res], [n % 2 == 1 for n in range(1, nmax + 1)])
    d.check("第二種算法：det(−𝟙_{n+1}) = 1（帶號置換的行列式）", [x for _, x in res], [h for h, _ in res])
    d.check("第二種算法：交叉多胞形上對蹠映射的度數（n ≤ 3）與定向傳遞（n = 2, 3）",
            [AH.chain_degree(n, list(range(n + 1)), [-1] * (n + 1)) == 1 for n in (1, 2, 3)]
            + [ACo.orient_propagate(AH.cross_polytope(n, "rp"))["orientable"] for n in (2, 3)], [True, False, True, False, True])

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ns = list(range(1, nmax + 1))
        ax.scatter(ns, [1] * nmax, s=300, c=["#2ca02c" if h else "#d62728" for h, _ in res])
        ax.scatter(ns, [0] * nmax, s=300, c=["#2ca02c" if x else "#d62728" for _, x in res])
        ax.set_yticks([0, 1])
        ax.set_yticklabels([r"$\det(-I_{n+1})=1$", r"$H_n=\mathbb{Z}$"])
        ax.set_xticks(ns)
        ax.set_xlabel("n")
        ax.set_ylim(-0.6, 1.6)
        ax.set_title(r"$\mathbb{R}P^n$ 可定向（綠）$\Leftrightarrow$ $n$ 奇", fontsize=9)


@demo("3.3", "基本類：傳遞正負號 ⟺ H_n = ℤ", pages="pp. 235–236（T3.26）")
def fundamental_classes(d):
    items = [("T²", AH.square_delta("T")), ("K", AH.square_delta("K")), ("M₂", ACo.surface_polygon(2).D),
             ("N₂", ACo.nonorientable_polygon(2).D), ("S²", AH.cross_polytope(2, "sphere")), ("ℝP²", AH.cross_polytope(2, "rp")),
             ("ℝP³", AH.cross_polytope(3, "rp")), ("S³", AH.cross_polytope(3, "sphere"))]
    rows = []
    for nm, D in items:
        n = max(D.simplices)
        op = ACo.orient_propagate(D)["orientable"]
        hn = D.groups()[n] == ZG
        dc = ACo.double_cover_components(D)
        fc = ACo.fundamental_class(D)
        bd0 = fc is not None and all(x == 0 for x in ACo.chain_boundary(D, n, fc))
        rows.append((nm, n, op, hn, dc, bd0))
    d.value("（名稱, n, 傳遞, H_n=ℤ, 雙葉覆疊分支, ∂[M]=0）", rows)
    d.say("閉流形（每個 (n−1) 面恰在兩個 n 單形裡）：把正負號從一個 n 單形傳開，不矛盾 ⟺ Σ±σ 是閉鏈 ⟺ H_n = ℤ")
    d.check("傳遞正負號（T²、M₂、S²、ℝP³、S³ 可定向）", [r[2] for r in rows], [True, False, True, False, True, False, True, True])
    d.check("第二種算法：H_n = ℤ（AH 的 Smith）、雙葉覆疊 2 個分支、Σ±σ 的邊界為 0",
            [(r[3], r[4] == 2, r[5]) for r in rows], [(r[2], r[2], r[2]) for r in rows])

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        yes, no = "可", "否"
        _table(ax, [r[0] for r in rows], ["n", "傳遞", "$H_n=\\mathbb{Z}$", "雙葉覆疊分支"],
               [[str(r[1]), yes if r[2] else no, yes if r[3] else no, str(r[4])] for r in rows], fs=8)


@demo("3.3", "E3.31：M_g 上的卡積（α_i ↦ b_i、β_i ↦ −a_i）", pages="pp. 241–242（E3.31）")
def cap_surface(d, g=2):
    caps = d.value("[M]⌢x", ACo.surface_cap(g))
    P = ACo.surface_polygon(g)
    F = P.fundamental()
    cl = ACo.surface_classes(g)
    Mc = [[ACo.evaluate(cl[j][1], ACo.cap(P.D, F, 2, cl[i][1], 1)) for j in range(2 * g)] for i in range(2 * g)]
    d.value("ψ([M]⌢φ)", Mc)
    d.say("σ⌢φ = φ(σ|[v_0..v_ℓ]) σ|[v_ℓ..v_n]；[M] = Σ ε_k T_k；Poincaré 對偶 D(φ) = [M]⌢φ 把 H¹ 的基送到 H₁ 的基")
    d.check("卡積：[M]⌢α_i = b_i、[M]⌢β_i = −a_i",
            caps, {k: v for i in range(1, g + 1) for k, v in ((rf"\alpha_{i}", f"b_{i}"), (rf"\beta_{i}", f"-a_{i}"))})
    d.check("第二種算法：ψ([M]⌢φ) = (φ⌣ψ)([M])（與杯積矩陣相同）", Mc, ACo.surface_cup_matrix(g).tolist())
    d.check("D 是同構：矩陣的行列式 = 1", AH.det_int(AH.Z(Mc)), 1)

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [f"$\\{x}_{i}$" for i in range(1, g + 1) for x in ("alpha", "beta")]
        _heat(ax, Mc, [f"φ={s}" for s in names], [f"ψ={s}" for s in names], r"$\psi([M]\frown\varphi)$")
        _stix(fig)


@demo("3.3", "Poincaré 對偶表：H^k ≅ H_{n−k}", pages="pp. 239–245（T3.30）")
def poincare_duality_table(d):
    items = [("ℝP³", AH.cw_rp(3), 3), ("L(5,2)", AH.cw_lens(5, 2), 3), ("T³", AH.cube_complex("T3"), 3), ("M₂", AH.cw_surface(2), 2),
             ("ℂP³", AH.cw_cp(3), 6), ("S²×S⁴", AH.cw_sphere(2).tensor(AH.cw_sphere(4)), 6)]
    tabs = {nm: ACo.pd_table(C, n) for nm, C, n in items}
    d.value("H^k", {nm: _gs([a for a, _ in t]) for nm, t in tabs.items()})
    d.say("閉的可定向 n 維流形：H^k(M) ≅ H_{n−k}(M)（[M]⌢·）；ℤ₂ 係數不需要可定向")
    d.check_true("直接算的 H^k = AH 的 H_{n−k}", all(ACo.same(a, b) for t in tabs.values() for a, b in t))
    d.check_true("第二種算法：UCT（Hom(H_k) ⊕ Ext(H_{k−1})）的 H^k = H_{n−k}",
                 all(ACo.same(ACo.uct(C)[k], C.groups()[n - k]) for _, C, n in items for k in range(n + 1)))
    ok2 = True
    for C in (AH.cw_rp(2), AH.cw_rp(4), AH.cube_complex("KxS1"), AH.cw_nonorientable(3)):
        dd = ACo.cohomology_Fp(C, 2)
        ok2 &= dd == dd[::-1]
    d.check_true("不可定向（ℝP²、ℝP⁴、K×S¹、N₃）用 ℤ₂：dim H^k = dim H^{n−k}", ok2)

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cells = [[_gt(t[k][0]) if k < len(t) else "" for k in range(7)] for t in tabs.values()]
        _table(ax, [nm for nm, _, _ in items], [f"$H^{k}$" for k in range(7)], cells, fs=8)
        ax.set_title(r"每一列左右對稱（$\mathbb{Z}$ 的部分）；撓從 $H^k$ 移到 $H_{k-1}$", fontsize=9)


@demo("3.3", "C3.37：奇數維閉流形 χ = 0", pages="p. 247（C3.37）")
def odd_euler(d):
    items = [("ℝP³", AH.cw_rp(3)), ("L(5,2)", AH.cw_lens(5, 2)), ("T³", AH.cube_complex("T3")),
             ("S¹×S²", AH.cw_circle().tensor(AH.cw_sphere(2))), ("ℝP⁵", AH.cw_rp(5)), ("K×S¹", AH.cube_complex("KxS1"))]
    chis = d.value("χ（胞腔）", {nm: C.chi_cells() for nm, C in items})
    d.say("ℤ₂ 係數的 Poincaré 對偶：dim H^k = dim H^{n−k}，n 奇時交錯和兩兩抵消 ⇒ χ = 0（不必可定向）")
    d.check_true("胞腔數的交錯和 = 0", all(v == 0 for v in chis.values()))
    d.check_true("第二種算法：Betti 數的交錯和 = 0，𝔽₂ 維數的交錯和 = 0",
                 all(C.chi_betti() == 0 == sum((-1) ** i * x for i, x in enumerate(ACo.cohomology_Fp(C, 2))) for _, C in items))

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i, (nm, C) in enumerate(items):
            dims = [C.dim(k) for k in range(C.top + 1)]
            ax.bar(np.arange(len(dims)) + i * 0.13 - 0.33, [(-1) ** k * x for k, x in enumerate(dims)], 0.13, label=nm, color=PALETTE[i])
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel("k")
        ax.set_ylabel("$(-1)^k c_k$")
        ax.legend(ncol=3)
        ax.set_title("每個例子 $(-1)^k c_k$ 加起來都是 0", fontsize=9)


@demo("3.3", "緊支撐上同調 H^*_c(ℝⁿ)：只有 H^n_c = ℤ", pages="pp. 242–245")
def compact_supports(d, n=2, N=3):
    H, H2 = ACo.grid_compact(n, N), ACo.grid_compact(n, N + 1)
    d.value(f"H^*_c(ℝ^{n})（{N} 格）", _gs(H))
    sfc = ACo.sum_functional_check(N)
    d.say(f"I^{n} 切成 {N}^{n} 格，相對邊界 ∂I^{n}：H^*(I^n, ∂I^n) = H^*_c(ℝⁿ)；細分改變不影響答案")
    d.check("格子相對邊界（N 格與 N+1 格）", (_P(H), _P(H2)), (_P([O] * n + [ZG]),) * 2)
    d.check_true("第二種算法（n = 1）：1 上鏈是緊支撐 0 上鏈的上邊緣 ⟺ 和為 0（隨機 20 個；格判定）；H^*_c(ℝ) = (0, ℤ)",
                 sfc["ok"] and _P(sfc["H"]) == _P([O, ZG]))
    d.check("PD：H^k_c(ℝⁿ) ≅ H_{n−k}(ℝⁿ)（ℝⁿ 可縮：只有 H_0 = ℤ）", _P(H), _P([ZG if n - k == 0 else O for k in range(n + 1)]))

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(N):
            for j in range(N):
                ax.add_patch(Rectangle((i, j), 1, 1, fc=PALETTE[0], alpha=0.25, ec="k"))
        ax.plot([0, N, N, 0, 0], [0, 0, N, N, 0], color="#d62728", lw=3, label=r"$\partial I^2$（上鏈在這裡取 0）")
        ax.text(N / 2, N / 2, r"$H^2_c(\mathbb{R}^2)\cong\mathbb{Z}$", ha="center", va="center", fontsize=12)
        ax.set_aspect("equal")
        ax.set_xlim(-0.3, N + 0.3)
        ax.set_ylim(-0.6, N + 0.3)
        ax.legend(loc="lower center", fontsize=8)
        ax.axis("off")


@demo("3.3", "相交形式：ℂP²、S²×S²、ℂP²♯−ℂP²、E₈", pages="pp. 250–251")
def intersection_forms(d, seed=7, trials=10):
    inv = {k: ACo.form_invariants(M) for k, M in ACo.FORMS.items()}
    d.value("(det, 偶, 簽名)", {k: (f["det"], f["even"], f["signature"]) for k, f in inv.items()})
    d.say("閉的可定向 4 維流形：H² × H² → ℤ 的杯積配對是么模對稱形式（det = ±1）；不變量：秩、簽名、奇偶")
    d.check("書上的不變量", {k: (f["det"], f["even"], f["signature"]) for k, f in inv.items()},
            {"CP2": (1, False, 1), "S2xS2": (-1, True, 0), "CP2#-CP2": (-1, False, 0), "E8": (1, True, 8)})
    d.check_true("第二種算法：Bareiss 行列式 = 精確合同對角化的乘積；精確簽名 = numpy 特徵值的簽名",
                 all(f["det"] == f["det_exact"] and f["signature"] == f["signature_np"] for f in inv.values()))
    rng = np.random.default_rng(seed)
    ok = True
    for _ in range(trials):
        P = _random_unimodular(rng, 8)
        f = ACo.form_invariants(AH.mm(AH.mm(P.T, AH.Z(ACo.E8)), P).tolist())
        ok &= (f["det"], f["even"], f["signature"]) == (1, True, 8)
    d.check_true(f"隨機合同 PᵀE₈P（{trials} 次）：det、奇偶、簽名不變", ok)

    @d.plot(size=(7.6, 2.8))
    def _(fig):
        for i, (k, M) in enumerate(ACo.FORMS.items()):
            ax = fig.add_subplot(1, 4, i + 1)
            _heat(ax, M, title={"CP2": r"$\mathbb{C}P^2$", "S2xS2": r"$S^2\times S^2$", "CP2#-CP2": r"$\mathbb{C}P^2\sharp\overline{\mathbb{C}P^2}$",
                                "E8": "$E_8$"}[k], fs=6)
            ax.set_xticks([])
            ax.set_yticks([])


@demo("3.3", "Alexander 對偶：紐結與環鏈的補集", pages="pp. 254–255（C3.45、C3.46）")
def alexander_duality(d, rmax=4):
    knot = d.value("H̃_*(S³ − K)", ACo.alexander(3, [0, 1]))
    links = d.value("H̃_*(S³ − L)，r = 1..", [ACo.link_complement(r) for r in range(1, rmax + 1)])
    d.say("H̃_i(Sⁿ − K) ≅ H̃^{n−i−1}(K)：紐結 K ≅ S¹ ⇒ 補集的 H₁ = ℤ（與怎麼打結無關）")
    d.check("Alexander 公式：紐結補集 H̃_* = (0, ℤ, 0)", knot, [0, 1, 0])
    tre = AP.abelianize(["xyXZ", "yzYX", "zxZY"], "xyz")
    tor = [AP.abelianize([AP.torus_knot_relator(m, n)], "ab") for m, n in ((2, 3), (3, 4), (2, 5))]
    d.check("第二種算法：π₁ 的交換化（AP）：三葉結（Wirtinger）、環面紐結 (2,3)、(3,4)、(2,5) 的 H₁ = ℤ",
            [tre] + tor, [(1, [])] * 4)
    d.check("第二種算法：不打結的 r 個圓 S³ − L ≃ ⋁_r S¹ ∨ ⋁_{r−1} S²（胞腔）", links, [ACo.unlink_complement(r) for r in range(1, rmax + 1)])
    d.check_true("球面 S^k ⊂ Sⁿ：Alexander = AH 的 sphere_complement",
                 all(ACo.alexander(n, [0] * k + [1]) == AH.sphere_complement(n, k)[:n] for n in (2, 3, 4) for k in range(n - 1)))

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"r={r}" for r in range(1, rmax + 1)], [[L[i] for L in links] for i in range(3)],
              [r"$\tilde H_0$", r"$\tilde H_1$", r"$\tilde H_2$"], r"$r$ 個分支的環鏈補集：$\tilde H_*=(0,\mathbb{Z}^r,\mathbb{Z}^{r-1})$")


@demo("3.3", "嵌入的障礙：H₁ 有撓 ⇒ 不能嵌入 S³", pages="p. 255")
def embedding_obstruction(d, Mmax=6):
    H1 = {(m, n): ACo.x_mn_h1(m, n) for m in range(1, Mmax + 1) for n in range(1, Mmax + 1)}
    kl = d.value("H_*(K)", _gs(AH.cw_klein().groups()))
    kc = d.value("H^*(K)", _gs(ACo.cohomology(AH.cw_klein())))
    d.say("K ⊂ S³ 緊、局部可縮：H̃_0(S³ − K) ≅ H̃²(K) 是自由的；但 H̃²(K) ⊇ Ext(H₁K, ℤ) ⇒ H₁(K) 必須無撓")
    d.say("Klein 瓶 H₁ = ℤ ⊕ ℤ₂、X_{m,n}（E1.24）gcd(m, n) > 1 時 H₁ = ℤ ⊕ ℤ_gcd ⇒ 都不能嵌入 S³（或 ℝ³）")
    d.check("AH 的 Smith：H₁(X_{m,n}) = ℤ ⊕ ℤ_gcd(m,n)、Klein 瓶 H² = ℤ₂（撓）",
            ({k: v for k, v in H1.items()}, ACo.cohomology(AH.cw_klein())[2]),
            ({(m, n): ACo.canon((1, (math.gcd(m, n),) if math.gcd(m, n) > 1 else ())) for (m, n) in H1}, Z2))
    d.check_true("第二種算法：sympy 的 Smith 對角 [gcd(m, n)]",
                 all(AH.smith_sympy_diag(AH.Z([[m], [-n]])) == [math.gcd(m, n)] for (m, n) in H1))

    @d.plot(size=(5.2, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        G = np.array([[math.gcd(m, n) for n in range(1, Mmax + 1)] for m in range(1, Mmax + 1)])
        ax.imshow(G > 1, cmap="Reds", vmin=0, vmax=1.5)
        for (i, j), x in np.ndenumerate(G):
            ax.text(j, i, str(x), ha="center", va="center", fontsize=9)
        ax.set_xticks(range(Mmax))
        ax.set_xticklabels(range(1, Mmax + 1))
        ax.set_yticks(range(Mmax))
        ax.set_yticklabels(range(1, Mmax + 1))
        ax.set_xlabel("n")
        ax.set_ylabel("m")
        ax.grid(False)
        ax.set_title(r"$\gcd(m,n)$；紅＝$H_1(X_{m,n})$ 有撓，不能嵌入 $S^3$", fontsize=9)


@demo("3.3", "Lefschetz 對偶：H^k(M, ∂M) ≅ H_{n−k}(M)", pages="pp. 253–254（T3.43）")
def lefschetz_duality(d):
    le = ACo.lefschetz_examples()
    d.value("S¹×I：H^*(M, ∂M)", _gs(le["S1xI"][0]))
    d.value("挖洞環面：H^*(M, ∂M)", _gs(le["T-disk"][0]))
    d.say("帶邊的緊流形：相對上鏈（在 ∂M 上取 0）的上同調 ≅ H_{n−k}(M)；圓柱 ∂ = 兩個圓，挖洞環面 ∂ = 一個圓 c")
    d.check("相對上鏈的上同調（書上的值）", (_P(le["S1xI"][0]), _P(le["T-disk"][0])), (_P([O, ZG, ZG]), _P([O, (2, ()), ZG])))
    d.check_true("第二種算法：H_{n−k}(M)（AH 的 Smith，倒過來排）", all(_P(a) == _P(b) for a, b in le.values()))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [r"$S^1\times I$", "挖洞環面"]
        cells = [[_gt(G) for G in le[k][0]] + [_gt(G) for G in le[k][1]] for k in ("S1xI", "T-disk")]
        _table(ax, rows, [r"$H^0(M,\partial M)$", r"$H^1(M,\partial M)$", r"$H^2(M,\partial M)$", "$H_2(M)$", "$H_1(M)$", "$H_0(M)$"],
               cells, fs=8, colw=[1.3] + [1.0] * 6)


# =============================================================================
# 3.E 習題
# =============================================================================
@demo("3.E", "習題 3.1.3：Ext^n_{ℤ₄}(ℤ₂, ℤ₂) = ℤ₂（每個 n）", pages="§3.1 習題 3")
def ex3_1_3(d, N=5):
    z = _z4_brute()
    A = ACo.ext_z4_resolution(N)
    d.value("ℤ₄ 上 ×2 的核、像", (z["ker2"], z["im2"]))
    d.value("Hom_{ℤ₄}(ℤ₄, ℤ₂) 的元素 1 ↦ a", z["homs"])
    d.say("自由分解 … →×2 ℤ₄ →×2 ℤ₄ → ℤ₂ → 0（ker ×2 = im ×2 = {0, 2}）；取 Hom_{ℤ₄}(−, ℤ₂) 後每個映射是 a ↦ 2a = 0")
    d.check("正合（暴力列舉 ℤ₄）＝ ACo 的判定", (z["ker2"] == z["im2"] == [0, 2], A["exact"]), (True, True))
    d.check("第二種算法：Hom 的元素全列（2 個），與 ×2 合成全為 0 ⇒ Ext^n = ℤ₂（階 2）",
            [len(z["homs"]) if not any(z["dual"]) else None] * N, A["ext_orders"])

    @d.plot(size=(7.2, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.axis("off")
        ax.text(0.5, 0.75, r"$\cdots\overset{2}{\rightarrow}\mathbb{Z}_4\overset{2}{\rightarrow}\mathbb{Z}_4\overset{2}{\rightarrow}\mathbb{Z}_4\to\mathbb{Z}_2\to0$",
                ha="center", fontsize=13)
        ax.text(0.5, 0.35, r"$0\to\mathbb{Z}_2\overset{0}{\rightarrow}\mathbb{Z}_2\overset{0}{\rightarrow}\mathbb{Z}_2\overset{0}{\rightarrow}\cdots$",
                ha="center", fontsize=13)
        ax.text(0.5, 0.05, r"$\mathrm{Ext}^n_{\mathbb{Z}_4}(\mathbb{Z}_2,\mathbb{Z}_2)=\ker 0/\mathrm{im}\,0=\mathbb{Z}_2$", ha="center", fontsize=11)


@demo("3.E", "習題 3.1.6：T²、ℝP²、K 的單純上同調（ℤ、ℤ₂）", pages="§3.1 習題 6")
def ex3_1_6(d):
    ans = {0: {"T": [ZG, (2, ()), ZG], "RP2": [ZG, O, Z2], "K": [ZG, ZG, Z2]},
           2: {"T": [Z2, (0, (2, 2)), Z2], "RP2": [Z2, Z2, Z2], "K": [Z2, (0, (2, 2)), Z2]}}
    res = {m: {k: ACo.cohomology(AH.square_delta(k).chain_complex(), m) for k in ("T", "RP2", "K")} for m in (0, 2)}
    d.value("ℤ", {k: _gs(v) for k, v in res[0].items()})
    d.value("ℤ₂", {k: _gs(v) for k, v in res[2].items()})
    d.say("p. 102 的正方形（兩個三角形 U、L）：δ = ∂ᵀ 直接算；ℤ₂ 係數下 T² 與 K 分不開")
    d.check_true("直接 Smith = 讀本答案", all(_P(res[m][k]) == _P(ans[m][k]) for m in (0, 2) for k in ans[m]))
    d.check_true("第二種算法：UCT（H_* 用 AH）", all(_P(res[m][k]) == _P(ACo.uct(AH.square_delta(k).chain_complex(), m))
                                            for m in (0, 2) for k in ans[m]))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, ["$T^2$", r"$\mathbb{R}P^2$", "$K$"], [r"$H^*(\,;\mathbb{Z})$", r"$H^*(\,;\mathbb{Z}_2)$"],
               [["$" + ACo.htex(res[0][k]) + "$", "$" + ACo.htex(res[2][k]) + "$"] for k in ("T", "RP2", "K")], colw=[1, 2.5, 2.5])


@demo("3.E", "習題 3.1.8：H^*(Sⁿ; G)，胞腔 vs (Dⁿ, S^{n−1}) 的長正合序列", pages="§3.1 習題 8")
def ex3_1_8(d, n=3, ms=(0, 2, 6)):
    cell = {m: ACo.cohomology(AH.cw_sphere(n), m) for m in ms}
    Dn = _disk_pair(n)
    rel = Dn.relative({0: [0], n - 1: [0]})
    relc = {m: ACo.cohomology(rel, m) for m in ms}
    d.value("H^*(Sⁿ; G)（胞腔）", {_coef_name(m): _gs(v) for m, v in cell.items()})
    d.say(f"Dⁿ = e⁰ ∪ e^{n - 1} ∪ eⁿ（∂eⁿ = e^{n - 1}，可縮）；Sⁿ = Dⁿ/S^{{n−1}} ⇒ H̃^i(Sⁿ) ≅ H^i(Dⁿ, S^{{n−1}}) ≅ H̃^{{i−1}}(S^{{n−1}})")
    d.check_true("胞腔：H^i(Sⁿ; G) = G（i = 0, n），其餘 0", all(_P(cell[m]) == _P([_cyc(m)] + [O] * (n - 1) + [_cyc(m)]) for m in ms))
    ok =_P(Dn.groups()) == _P([ZG] + [O] * n)
    for m in ms:
        les = [_cyc(m)]                                          # H̃^*(S⁰; G) = G（在 0 維）
        for _ in range(n):
            les = [O] + les                                      # 長正合序列：H̃^i(S^k) ≅ H̃^{i−1}(S^{k−1})
        red = [O] + cell[m][1:]
        ok &= _P(relc[m]) == _P(les) == _P(red)
    d.check_true("第二種算法：相對上鏈 H^*(Dⁿ, S^{n−1}; G)（Dⁿ 可縮）= 由 S⁰ 逐次平移的長正合序列 = 胞腔的約化上同調", ok)

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        K = 5
        cells = [[_gt(G) for G in ACo.cohomology(AH.cw_sphere(k))] + [""] * (K - k) for k in range(1, K + 1)]
        _table(ax, [f"$S^{k}$" for k in range(1, K + 1)], [f"$H^{i}$" for i in range(K + 1)], cells, fs=8)


@demo("3.E", "習題 3.1.10：透鏡空間的 ℤ_p 係數（p | m 像 ℤ_m，否則像 ℚ）", pages="§3.1 習題 10")
def ex3_1_10(d, ms=(2, 3, 4, 5, 6), ns=(2, 3), ps=(2, 3, 5)):
    res = {(m, n, p): ACo.cohomology_Fp(AH.cw_lens(m, n), p) for m in ms for n in ns for p in ps}
    d.value("dim H^*(L_m^{2n−1}; ℤ_p)", {f"m={m},n={n},p={p}": v for (m, n, p), v in res.items()})
    d.say("UCT：H^k(L; ℤ_p) = Hom(H_k, ℤ_p) ⊕ Ext(H_{k−1}, ℤ_p)，H_k = ℤ_m（k 奇 < 2n−1）；Hom(ℤ_m, ℤ_p) = ℤ_gcd(m,p)")
    d.check_true("直接算（mod p 高斯消去）= 讀本規則", all(v == _lens_formula(m, n, "Zp", p) for (m, n, p), v in res.items()))
    d.check_true("第二種算法：UCT（Hom ⊕ Ext 的 ℤ_p 個數）", all([len(G[1]) for G in ACo.uct(AH.cw_lens(m, n), p)] == v
                                                     for (m, n, p), v in res.items()))
    d.check_true("ℤ 與 ℤ_m 係數也照讀本（直接 Smith）",
                 all(_P(ACo.cohomology(AH.cw_lens(m, n))) == _P(_lens_formula(m, n, "Z"))
                     and _P(ACo.cohomology(AH.cw_lens(m, n), m)) == _P(_lens_formula(m, n, "Zm")) for m in ms for n in ns))

    @d.plot(size=(5.4, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = [[res[(m, ns[0], p)][1] for p in ps] for m in ms]
        _heat(ax, M, [f"m={m}" for m in ms], [f"p={p}" for p in ps], rf"$\dim H^1(L_m^{{{2 * ns[0] - 1}}};\mathbb{{Z}}_p)$：$p\mid m$ 時 1")


def _square_T_matrix():
    sq = AH.square_delta("T")
    ea = np.zeros(_cnt(sq, 1), dtype=object)
    eb = ea.copy()
    ea[sq.index(1, "a")] = 1
    eb[sq.index(1, "b")] = 1
    top = np.zeros(_cnt(sq, 2), dtype=object)
    top[sq.index(2, "U")], top[sq.index(2, "L")] = 1, -1
    R = ACo.RingF(sq, 10007, reps={1: [ea, eb], 2: [top]})
    PT = R.product(1, 1)
    return [[R.lift(PT[i, j, 0]) for j in range(2)] for i in range(2)]


@demo("3.E", "習題 3.2.1：M_g → ⋁_g T² 算 H^*(M_g)", pages="§3.2 習題 1")
def ex3_2_1(d, g=3):
    M = d.value("M_g 的杯積矩陣（弧）", ACo.surface_cup_matrix(g))
    T = d.value("T² 的杯積矩陣（RingF）", _square_T_matrix())
    s = T[0][1]
    B = np.zeros((2 * g, 2 * g), dtype=object)
    for i in range(g):
        B[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.array(T, dtype=object) * s
    d.say("q: M_g → ⋁_g T²（把 g 個柄之間的圓壓掉）在 H¹、H² 上是同構；⋁ 的上同調環是直積：不同 T² 的類相乘為 0")
    d.say(f"T² 的配對 ⟨α⌣β, [T]⟩ = {s}（[T] 的正負號選法），乘上 {s} 讓 ⟨α⌣β⟩ = 1 之後逐塊放上對角")
    d.check("弧的上閉鏈：M_g 的矩陣 = 標準辛矩陣", M.tolist(), _std_J(g).tolist())
    d.check("第二種算法：g 塊 T² 的矩陣（p. 102 正方形的 𝔽_p 環）沿對角放＝M_g 的矩陣（塊外為 0：直積）", B.tolist(), M.tolist())

    @d.plot(size=(5.2, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = [f"$\\{x}_{i}$" for i in range(1, g + 1) for x in ("alpha", "beta")]
        _heat(ax, M, names, names, r"$H^*(M_g)$：$g$ 塊 $T^2$")
        for i in range(g):
            ax.add_patch(Rectangle((2 * i - 0.5, 2 * i - 0.5), 2, 2, fill=False, ec="#2ca02c", lw=2))


@demo("3.E", "習題 3.2.3：n > m ⇒ ℝPⁿ → ℝP^m 在 H¹(; ℤ₂) 上是 0", pages="§3.2 習題 3")
def ex3_2_3(d, n=3, m=2):
    tn, tm = ACo.poly_trunc_table(n), ACo.poly_trunc_table(m)
    d.say(f"若 f^*α = α：f^*(α^{m + 1}) = (f^*α)^{m + 1} = α^{m + 1}；左邊在 ℝP^{m} 裡 α^{m + 1} = 0，右邊在 ℝP^{n} 裡 ≠ 0（{m + 1} ≤ {n}）")
    d.check("截斷多項式環：ℤ₂[α]/(α^{m+1}) 裡 α·α^m = 0、ℤ₂[α]/(α^{n+1}) 裡 = α^{m+1}", (tm[1][m] is None, tn[1][m]), (True, m + 1))
    nz = ACo.rp_powers(n)["nonzero"]
    d.value(f"ℝP^{n} 的 α²..α^{n} ≠ 0", nz)
    d.check("第二種算法（單純模型）：ℝPⁿ 上 α^{m+1} ≠ 0；ℝP^m 的模型沒有 (m+1) 維單形 ⇒ α^{m+1} = 0",
            (nz[m - 1], max(AH.cross_polytope(m, "rp").simplices)), (True, m))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for row, (N, lab) in enumerate(((n, rf"$\mathbb{{R}}P^{n}$"), (m, rf"$\mathbb{{R}}P^{m}$"))):
            for k in range(1, n + 1):
                ok = k <= N
                ax.add_patch(Rectangle((k - 0.4, -row - 0.4), 0.8, 0.8, fc="#2ca02c" if ok else "#d62728", alpha=0.5))
                ax.text(k, -row, rf"$\alpha^{k}$", ha="center", va="center")
            ax.text(0.2, -row, lab, ha="right", va="center")
        ax.set_xlim(-0.8, n + 0.6)
        ax.set_ylim(-1.6, 0.6)
        ax.axis("off")
        ax.set_title("綠＝非零，紅＝0：$f^*$ 保持 $\\alpha^{m+1}$ 不可能", fontsize=9)


@demo("3.E", "習題 3.2.4：ℂPⁿ 的自映射，Lefschetz 數 Σd^k", pages="§3.2 習題 4")
def ex3_2_4(d, nmax=8, dmax=10):
    L = lambda n, dd: sum(dd ** k for k in range(n + 1))          # noqa: E731
    sols = d.value("L(f) = 0 的 (n, d)", [(n, dd) for n in range(1, nmax + 1) for dd in range(-dmax, dmax + 1) if L(n, dd) == 0])
    d.say("f^*α = dα ⇒ f^* 在 H^{2k} 上是 ×d^k，L(f) = 1 + d + … + dⁿ；L(f) = 0 只在 n 奇、d = −1（f^*α = −α）")
    ref = [x for x in ACo.exercise_answers()["3.2.4 CPn 無不動點的 (n, d)"]]
    d.check("暴力 |d| ≤ dmax：解是 (n 奇, −1)；與 ACo.exercise_answers 相同（n ≤ 6）",
            (sols, [x for x in sols if x[0] <= 6 and abs(x[1]) <= 6]), ([(n, -1) for n in range(1, nmax + 1, 2)], ref))
    roots = []
    for n in range(1, nmax + 1):
        r = np.roots([1] * (n + 1))
        roots.append([int(round(z.real)) for z in r if abs(z.imag) < 1e-7 and abs(z.real - round(z.real)) < 1e-7])
    d.check("第二種算法：1 + x + … + xⁿ 的整數根（numpy.roots）只有 −1（n 奇）", roots, [[-1] if n % 2 else [] for n in range(1, nmax + 1)])

    @d.plot(size=(6.4, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ds = list(range(-5, 6))
        M = np.array([[np.sign(L(n, dd)) for dd in ds] for n in range(1, nmax + 1)])
        ax.imshow(M, cmap="coolwarm", vmin=-1, vmax=1)
        for (i, j), x in np.ndenumerate(M):
            if x == 0:
                ax.text(j, i, "0", ha="center", va="center", fontsize=10, fontweight="bold")
        ax.set_xticks(range(len(ds)))
        ax.set_xticklabels(ds)
        ax.set_yticks(range(nmax))
        ax.set_yticklabels(range(1, nmax + 1))
        ax.set_xlabel("d")
        ax.set_ylabel("n")
        ax.grid(False)
        ax.set_title("$L(f)$ 的正負號；0 只出現在 $d=-1$、$n$ 奇", fontsize=9)


@demo("3.E", "習題 3.2.5（2 維部分）：ℝP² 的 ℤ_{2k} 係數，α² = kβ", pages="§3.2 習題 5")
def ex3_2_5(d, kmax=6):
    sq = d.value("α² ≠ 0？（k = 1..）", [ACo.rp2_z2k_square(k) for k in range(1, kmax + 1)])
    d.say("ℝP² = 二邊形 e e；ℤ_{2k} 係數 H¹ = ℤ₂，代表 φ(e) = k；(φ⌣φ) 在 ΣT_i 上 = k·k·… ⇒ α² = kβ，≠ 0 ⟺ k 奇")
    d.check("H¹(ℝP²; ℤ_{2k}) = ℤ₂（α 存在）", [_P([ACo.cohomology(AH.cw_rp(2), 2 * k)[1]]) for k in range(1, kmax + 1)], [_P([Z2])] * kmax)
    d.check("第二種算法：α² ≠ 0（Smith 格判定）⟺ k 奇", sq, [k % 2 == 1 for k in range(1, kmax + 1)])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(range(1, kmax + 1), [int(x) for x in sq], color=[PALETTE[1] if x else PALETTE[7] for x in sq])
        ax.set_xlabel("k")
        ax.set_yticks([0, 1])
        ax.set_yticklabels([r"$\alpha^2=0$", r"$\alpha^2\neq0$"])
        ax.set_title(r"$H^*(\mathbb{R}P^2;\mathbb{Z}_{2k})$：$\alpha^2=k\beta$", fontsize=9)


@demo("3.E", "習題 3.2.6：[z_i] ↦ [z_i^d] 在 H^{2k}(ℂPⁿ) 上是 ×d^k", pages="§3.2 習題 6")
def ex3_2_6(d, dd=2, n=3, seed=2):
    co = []
    for k in range(n + 1):
        p = [1]
        for _ in range(k):
            p = ACo.poly_mul(p, [0, dd])
        co.append(p[k])
    d.value("f^* 在 H^{2k} 上的倍數", co)
    d.say(f"f^*α = {dd}α（限制到 ℂP¹ 是 z ↦ z^{dd}，度數 {dd}）；環同態 ⇒ f^*(α^k) = (dα)^k = d^k α^k")
    d.check("多項式環 ℤ[α]/(α^{n+1})：(dα)^k 的係數", co, [dd ** k for k in range(n + 1)])
    rng = np.random.default_rng(seed)
    w = complex(*rng.normal(size=2))
    r = np.roots([1] + [0] * (dd - 1) + [-w])
    loc = [1 if abs(dd * z ** (dd - 1)) ** 2 > 0 else 0 for z in r]          # 全純：Jacobian = |f′|² > 0
    deg = sum(loc)
    d.value("ℂP¹ 上 z^d = w 的原像數、局部度數和", (len(r), deg))
    d.check("第二種算法：ℂP¹ 的度數（原像數，局部度數全 +1）× 乘法性 deg^k", [deg ** k for k in range(n + 1)], co)

    @d.plot(size=(6.0, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.bar(range(n + 1), co, color=PALETTE[0])
        ax.set_xlabel("k")
        ax.set_title(rf"$f^*$ 在 $H^{{2k}}$ 上：${dd}^k$", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ax.scatter(r.real, r.imag, color=PALETTE[1], label=f"$z^{dd}=w$ 的根")
        ax.scatter([w.real], [w.imag], color="k", marker="x", label="w")
        ax.set_aspect("equal")
        ax.legend(fontsize=7)
        ax.set_title(f"{len(r)} 個原像，度數 {deg}", fontsize=9)


@demo("3.E", "習題 3.2.7：ℝP³ 與 ℝP² ∨ S³ 群相同、環不同", pages="§3.2 習題 7")
def ex3_2_7(d):
    W = AH.ChainComplex([1, 1, 1, 1], {1: [[0]], 2: [[2]], 3: [[0]]}, None, "RP2vS3")
    R3 = AH.cw_rp(3)
    d.value("H^*(ℝP³)", _gs(ACo.cohomology(R3)))
    d.value("H^*(ℝP² ∨ S³)", _gs(ACo.cohomology(W)))
    d.say("兩者的上同調群（ℤ 與 ℤ₂）一樣；但 ℤ₂ 係數下 ℝP³ 有 α³ ≠ 0，而 ℝP² ∨ S³ 的環是直積：α 來自 ℝP²，α³ ∈ H³(ℝP²) = 0")
    d.check("上同調群相同（ℤ、ℤ₂；直接 Smith）", (_P(ACo.cohomology(R3)), _P(ACo.cohomology(R3, 2))), (_P(ACo.cohomology(W)), _P(ACo.cohomology(W, 2))))
    P2 = AH.cross_polytope(2, "rp")
    RR = ACo.RingF(P2, 2)
    a = RR.cocycles[1][0]
    a2 = ACo.cup(P2, a, 1, a, 1, 2)
    d.check("第二種算法（單純模型）：ℝP³ 的 α², α³ ≠ 0；ℝP² 的 α² ≠ 0 但沒有 3 維單形 ⇒ 楔和裡 α³ = 0",
            (ACo.rp_powers(3)["nonzero"], int(RR.coords(2, a2)[0]), max(P2.simplices)), ([True, True], 1, 2))

    @d.plot(size=(6.0, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for row, (lab, ok3) in enumerate(((r"$\mathbb{R}P^3$", True), (r"$\mathbb{R}P^2\vee S^3$", False))):
            for k in (1, 2, 3):
                ok = ok3 or k < 3
                ax.add_patch(Rectangle((k - 0.4, -row - 0.4), 0.8, 0.8, fc="#2ca02c" if ok else "#d62728", alpha=0.5))
                ax.text(k, -row, rf"$\alpha^{k}$", ha="center", va="center")
            ax.text(0.4, -row, lab, ha="right", va="center")
        ax.set_xlim(-1.4, 3.6)
        ax.set_ylim(-1.6, 0.6)
        ax.axis("off")
        ax.set_title(r"$\mathbb{Z}_2$ 係數：綠＝非零、紅＝0", fontsize=9)


@demo("3.E", "習題 3.2.15：Poincaré 級數，積上相乘", pages="§3.2 習題 15")
def ex3_2_15(d, n=4):
    Tn = AH.cw_circle()
    for _ in range(n - 1):
        Tn = Tn.tensor(AH.cw_circle())
    cells = {"S": ACo.cohomology_Q(AH.cw_sphere(n)), "CP": ACo.cohomology_Q(AH.cw_cp(n)), "RP2": ACo.cohomology_Fp(AH.cw_rp(n), 2),
             "T": ACo.cohomology_Q(Tn)}
    d.value("Poincaré 多項式（係數）", {k: ACo.poincare(k, n) for k in cells})
    d.say(f"Sⁿ：1 + tⁿ；ℂPⁿ：(1 − t^{{2n+2}})/(1 − t²)；ℝPⁿ（ℤ₂）：(1 − t^{{n+1}})/(1 − t)；Tⁿ：(1+t)ⁿ（n = {n}）")
    d.check_true("ACo.poincare = 胞腔上同調的維數", all(ACo.poincare(k, n) == v for k, v in cells.items()))
    cp = _series_div([1] + [0] * (2 * n + 1) + [-1], [1, 0, -1], 2 * n)
    rp = _series_div([1] + [0] * n + [-1], [1, -1], n)
    d.check("第二種算法：閉式的冪級數除法（ℂPⁿ、ℝPⁿ）", (cp, rp), (ACo.poincare("CP", n), ACo.poincare("RP2", n)))
    ok = True
    for X, Y in ((AH.cw_sphere(2), AH.cw_cp(2)), (AH.cw_rp(3), AH.cw_rp(2)), (AH.cw_cp(2), AH.cw_circle())):
        ok &= ACo.cohomology_Fp(X.tensor(Y), 2) == ACo.poly_mul(ACo.cohomology_Fp(X, 2), ACo.cohomology_Fp(Y, 2))
    d.check_true("第二種算法：積的胞腔（張量積）的 𝔽₂ 維數 = Poincaré 多項式相乘（S²×ℂP²、ℝP³×ℝP²、ℂP²×S¹）", ok)

    @d.plot(size=(7.2, 3.2))
    def _(fig):
        ttl = {"S": f"$S^{n}$", "CP": rf"$\mathbb{{C}}P^{n}$", "RP2": rf"$\mathbb{{R}}P^{n}$（$\mathbb{{Z}}_2$）", "T": f"$T^{n}$"}
        for i, (k, v) in enumerate(cells.items()):
            ax = fig.add_subplot(1, 4, i + 1)
            ax.bar(range(len(v)), v, color=PALETTE[i])
            ax.set_title(ttl[k], fontsize=9)
            ax.set_xlabel("i")


@demo("3.E", "習題 3.2.18：M_g 的每個 α ≠ 0 都有 β 使 αβ ≠ 0", pages="§3.2 習題 18")
def ex3_2_18(d, g=2, c=1):
    M = np.array(ACo.surface_cup_matrix(g), dtype=object)
    det = d.value("det（M_g 的杯積矩陣）", AH.det_int(AH.Z(M)))
    N = np.array(ACo.nonorientable_cup_matrix(g + 1), dtype=int)
    d.say("若 M_g = A ∨ B 非平凡，H¹ = H¹(A) ⊕ H¹(B) 且 A、B 的類相乘為 0；取 α ∈ H¹(A) ≠ 0，它的對偶 β 只能在 H¹(A) ⇒ H¹(B) = 0 …")
    d.say("關鍵是配對非退化：每個 α ≠ 0 有 β 使 ⟨α⌣β, [M]⟩ ≠ 0")
    d.check("矩陣非奇異：det = 1（M_g）、mod 2 秩 = g+1（N_{g+1}）", (det, ACo.rank_p(N, 2)), (1, g + 1))
    found, total = 0, 0
    for a in itertools.product(range(-c, c + 1), repeat=2 * g):
        if any(a):
            total += 1
            row = AH.mm(AH.Z([list(a)]), AH.Z(M))[0]
            found += any(int(x) != 0 for x in row)
    f2 = all(any((np.array(a) @ N)[j] % 2 for j in range(g + 1)) for a in itertools.product(range(2), repeat=g + 1) if any(a))
    d.value("係數 |·| ≤ c 的 α 個數、找得到 β 的個數", (total, found))
    d.check("第二種算法：暴力列舉 α（係數 |·| ≤ c），每個都找得到基向量 β；N_{g+1} 的 ℤ₂ 版本也是", (found, f2), (total, True))

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        alphas = [a for a in itertools.product(range(-c, c + 1), repeat=2 * g) if any(a)][:20]
        A = [list(AH.mm(AH.Z([list(a)]), AH.Z(M))[0]) for a in alphas]
        _heat(ax, np.array(A, dtype=int).T, [f"β={j + 1}" for j in range(2 * g)], ["" for _ in alphas],
              r"$\langle\alpha\smile\beta_j,[M]\rangle$（每欄一個 $\alpha$，前 20 個）", fs=6)
        _stix(fig)


@demo("3.E", "習題 3.3.6：連通和的同調與 χ", pages="§3.3 習題 6")
def ex3_3_6(d):
    cases = [("K = N₁♯N₁", "ab", "aabb", Z2, Z2, True, 1, 1), ("M₁♯M₁", "abcd", "abABcdCD", (2, ()), (2, ()), False, 0, 0),
             ("M₁♯N₁", "abc", "abABcc", (2, ()), Z2, False, 0, 1)]
    rows = []
    for nm, gens, word, Ha, Hb, both, chia, chib in cases:
        C = AH.cw_presentation(gens, [word])
        rows.append((nm, C.groups()[1], _cs_rule(Ha, Hb, both), C.chi_cells(), chia + chib - 2))
    d.value("（名稱, H₁ 胞腔, H₁ 規則, χ, χ₁+χ₂−2）", [(a, _g(b), _g(c), x, y) for a, b, c, x, y in rows])
    d.say("連通和：兩個多邊形的字接起來；(a) 0 < i < n 時 H_i 相加，兩個都不可定向時一個 ℤ₂ 變 ℤ；(b) χ = χ₁ + χ₂ − χ(Sⁿ)")
    d.check_true("胞腔（字接起來的一胞腔表示）= (a) 的規則", all(ACo.same(b, c) for _, b, c, _, _ in rows))
    d.check_true("第二種算法：χ（胞腔）= χ₁ + χ₂ − 2", all(x == y for *_, x, y in rows))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [r[0] for r in rows], ["字", "$H_1$", r"$\chi$"], [[c[2], _gt(r[1]), str(r[3])] for c, r in zip(cases, rows)],
               colw=[1.4, 1.4, 1.2, 0.8])


@demo("3.E", "習題 3.3.9：p 葉覆疊的度數 ±p", pages="§3.3 習題 9")
def ex3_3_9(d, p=3, g=2):
    F = lambda t: p * t                          # noqa: E731
    deg = d.value("circle_degree(z^p)、(z̄^p)", (AH.circle_degree(F), AH.circle_degree(lambda t: -p * t)))
    pre = AH.preimages(F, 1.0)
    d.value("原像與局部度數", pre)
    d.say(f"z ↦ z^{p} 是 S¹ 的 {p} 葉覆疊；度數＝提升的總增量／2π＝每個原像的局部度數（覆疊在小球上是同胚，±1）之和")
    d.check("提升的總增量：度數 = ±p", deg, (p, -p))
    d.check("第二種算法：原像個數 = p，局部度數全 +1，和 = p", (len(pre), sum(s for _, s in pre)), (p, p))
    d.check("曲面的 p 葉覆疊：χ(M_{p(g−1)+1}) = p·χ(M_g)", AH.cw_surface(p * (g - 1) + 1).chi_cells(), p * AH.cw_surface(g).chi_cells())

    @d.plot(size=(6.0, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        t = np.linspace(0, TAU, 600)
        ax.plot(t, (p * t) % TAU, ".", ms=1.5, color=PALETTE[0])
        ax.axhline(1.0, color=PALETTE[1], lw=1)
        for th, s in pre:
            ax.plot(th, 1.0, "o", color=PALETTE[1])
        ax.set_xlabel(r"$\theta$")
        ax.set_ylabel(r"$p\theta$ mod $2\pi$")
        ax.set_title(f"$z\\mapsto z^{p}$：$y=1$ 有 {len(pre)} 個原像，度數 {p}", fontsize=9)


@demo("3.E", "習題 3.3.16：卡積與杯積的結合律（H_* 是右 H^* 模）", pages="§3.3 習題 16")
def ex3_3_16(d, seed=5, trials=3):
    rng = np.random.default_rng(seed)
    ok1 = ok2 = True
    cnt = 0
    for D in (ACo.surface_polygon(2).D, AH.simplex_boundary(3)):
        n = max(D.simplices)
        for k in range(n + 1):
            for l in range(n + 1 - k):
                for _ in range(trials):
                    a = _rvec(rng, _cnt(D, n))
                    phi, psi = _rvec(rng, _cnt(D, k)), _rvec(rng, _cnt(D, l))
                    lhs = ACo.cap(D, ACo.cap(D, a, n, phi, k), n - k, psi, l)
                    rhs = ACo.cap(D, a, n, ACo.cup(D, phi, k, psi, l), k + l)
                    ok1 &= all(x == y for x, y in zip(lhs, rhs))
                    j = n - k - l
                    chi = _rvec(rng, _cnt(D, j))
                    e1 = ACo.evaluate(chi, lhs)
                    e2 = ACo.evaluate(ACo.cup(D, ACo.cup(D, phi, k, psi, l), k + l, chi, j), a)
                    ok2 &= e1 == e2
                    cnt += 1
    d.value("隨機測試組數", cnt)
    d.say("σ⌢φ = φ(σ|前 k 面)·σ|後面；兩次卡積先取前 k 面再取接著的 ℓ 面，正好是 (φ⌣ψ) 在前 k+ℓ 面上的值 ⇒ H_* 是右 H^* 模")
    d.check_true("隨機上鏈（M₂ 的 8 個三角形、∂Δ⁴）：(α⌢φ)⌢ψ = α⌢(φ⌣ψ)", ok1)
    d.check_true("第二種算法：再用 χ 求值，χ((α⌢φ)⌢ψ) = ((φ⌣ψ)⌣χ)(α)（卡積公式 + 杯積結合律）", ok2)

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.axis("off")
        xs = np.linspace(0.1, 0.9, 6)
        ax.plot(xs, [0.5] * 6, "k-")
        for i, x in enumerate(xs):
            ax.plot(x, 0.5, "ko")
            ax.text(x, 0.4, f"$v_{i}$", ha="center")
        ax.annotate("", xy=(xs[2], 0.7), xytext=(xs[0], 0.7), arrowprops=dict(arrowstyle="<->", color=PALETTE[0]))
        ax.text((xs[0] + xs[2]) / 2, 0.75, r"$\varphi$（$k=2$）", ha="center", color=PALETTE[0])
        ax.annotate("", xy=(xs[3], 0.7), xytext=(xs[2], 0.7), arrowprops=dict(arrowstyle="<->", color=PALETTE[1]))
        ax.text((xs[2] + xs[3]) / 2, 0.75, r"$\psi$", ha="center", color=PALETTE[1])
        ax.annotate("", xy=(xs[5], 0.25), xytext=(xs[3], 0.25), arrowprops=dict(arrowstyle="<->", color=PALETTE[2]))
        ax.text((xs[3] + xs[5]) / 2, 0.12, "剩下的單形", ha="center", color=PALETTE[2])
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 0.9)
        ax.set_title(r"$(\sigma\frown\varphi)\frown\psi=(\varphi\smile\psi)(\sigma|[v_0..v_3])\,\sigma|[v_3..v_5]$", fontsize=10)
        _stix(fig)


@demo("3.E", "習題 3.3.20：連通非緊 X 的 H⁰_c = 0", pages="§3.3 習題 20")
def ex3_3_20(d, Ns=(2, 3, 4)):
    g1 = [ACo.grid_compact(1, N)[0] for N in Ns]
    g2 = [ACo.grid_compact(2, N)[0] for N in Ns[:2]]
    d.value("H⁰_c(ℝ)、H⁰_c(ℝ²)", (g1, g2))
    d.say("緊支撐 0 上閉鏈＝局部常數且支撐緊的函數；X 連通 ⇒ 常數，X 非緊 ⇒ 常數只能是 0")
    d.check_true("格子相對邊界：H⁰_c(ℝ) = H⁰_c(ℝ²) = 0（不同細分）", all(G == O for G in g1 + g2))
    ranks, comp = [], []
    for N in Ns:
        R = ACo.interval(N).relative({0: [0, N]})
        ranks.append((AH.rank_Q(AH.Z(R.d(1))), R.dim(0)))
        comp.append(ACo.cohomology(ACo.interval(N))[0])
    d.check_true("第二種算法：δ₀ 在內部頂點上單射（秩 = 內部頂點數）；對照緊的 [0, N]：H⁰ = ℤ ≠ 0",
                 all(a == b for a, b in ranks) and all(G == ZG for G in comp))

    @d.plot(size=(6.4, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        N = Ns[-1]
        ax.plot([0, N], [0, 0], "k-")
        ax.plot(range(1, N), [0] * (N - 1), "o", color=PALETTE[0], ms=9, label="內部頂點（緊支撐上鏈可取值）")
        ax.plot([0, N], [0, 0], "o", color="#d62728", ms=9, label="端點（取 0，代表 ∞）")
        ax.legend(loc="upper center", fontsize=8)
        ax.set_ylim(-0.5, 0.8)
        ax.axis("off")
        ax.set_title(r"$\delta\varphi=0$ $\Rightarrow$ $\varphi$ 常數 $\Rightarrow$ $\varphi=0$", fontsize=9)


@demo("3.E", "習題 3.3.22：H^n_c(X×ℝ) ≅ H^{n−1}_c(X)，H^*_c(ℝⁿ)", pages="§3.3 習題 22")
def ex3_3_22(d, nmax=3):
    Hs = {n: ACo.grid_compact(n, 3 if n < 3 else 2) for n in range(1, nmax + 1)}
    d.value("H^*_c(ℝⁿ)", {n: _gs(H) for n, H in Hs.items()})
    d.say("I^n 的格子相對邊界；ℝⁿ = ℝ^{n−1} × ℝ：每乘一個 ℝ，緊支撐上同調往上移一格")
    d.check_true("格子：H^*_c(ℝⁿ) = ℤ 只在 n 維", all(_P(H) == _P([O] * n + [ZG]) for n, H in Hs.items()))
    ok = all(Hs[n][0] == O and all(ACo.same(Hs[n][k], Hs[n - 1][k - 1]) for k in range(1, n + 1)) for n in range(2, nmax + 1))
    ok &= _P(Hs[1]) == _P(ACo.sum_functional_check(3)["H"])
    d.check_true("第二種算法：H^k_c(ℝⁿ) = H^{k−1}_c(ℝ^{n−1})（兩次獨立的格子計算），n = 1 對照和函數判定", ok)

    @d.plot(size=(5.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [rf"$\mathbb{{R}}^{n}$" for n in Hs], [f"$H^{k}_c$" for k in range(nmax + 1)],
               [[_gt(H[k]) if k < len(H) else "" for k in range(nmax + 1)] for H in Hs.values()])


@demo("3.E", "習題 3.3.24：閉 3 維流形 H₂ = ℤ^r 或 ℤ^{r−1} ⊕ ℤ₂", pages="§3.3 習題 24")
def ex3_3_24(d):
    mans = {"S³": AH.cw_sphere(3), "ℝP³": AH.cw_rp(3), "L(5,2)": AH.cw_lens(5, 2), "T³": AH.cube_complex("T3"),
            "S¹×S²": AH.cw_circle().tensor(AH.cw_sphere(2)), "S¹×ℝP²": AH.cw_circle().tensor(AH.cw_rp(2)), "K×S¹": AH.cube_complex("KxS1")}
    H = {nm: [ACo.canon(G) for G in C.groups()] for nm, C in mans.items()}
    d.value("H_*", {nm: _gs(v) for nm, v in H.items()})
    d.say("H₁ = ℤ^r ⊕ F：可定向時 PD ＋ UCT ⇒ H₂ ≅ H¹ = ℤ^r；不可定向時 ℤ₂ 係數的 PD 與 χ = 0 ⇒ H₂ = ℤ^{r−1} ⊕ ℤ₂")
    rule = {nm: (v[1][0], (), True) if v[3] == ZG else (v[1][0] - 1, (2,), False) for nm, v in H.items()}
    d.check_true("AH 的胞腔同調 = 規則（7 個流形；r = 0, 1, 3 與兩個不可定向）",
                 all(ACo.same(H[nm][2], (r, t)) for nm, (r, t, _) in rule.items()))
    S1 = AH.cw_circle().groups()
    kun = {"S¹×S²": _kunneth_h(S1, AH.cw_sphere(2).groups()), "S¹×ℝP²": _kunneth_h(S1, AH.cw_rp(2).groups()),
           "T³": _kunneth_h(AH.cw_surface(1).groups(), S1), "K×S¹": _kunneth_h(AH.cw_klein().groups(), S1)}
    d.check_true("第二種算法：同調的 Künneth 公式（含 Tor）= 積／立方體的胞腔", all(_P(kun[nm]) == _P(H[nm]) for nm in kun))

    @d.plot(size=(6.8, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, list(H), ["$H_1$", "$H_2$", "$H_3$", "可定向"], [[_gt(v[1]), _gt(v[2]), _gt(v[3]), "是" if rule[nm][2] else "否"]
                                                                for nm, v in H.items()], fs=8)


@demo("3.E", "習題 3.3.26：S²×S⁸ ♯ S⁴×S⁶ 與 ℂP⁵ 同 Betti、環不同", pages="§3.3 習題 26")
def ex3_3_26(d):
    S = AH.cw_sphere
    b1, b2 = ACo.cohomology_Q(S(2).tensor(S(8))), ACo.cohomology_Q(S(4).tensor(S(6)))
    bs = d.value("Betti(連通和)", [1] + [b1[k] + b2[k] for k in range(1, 10)] + [1])
    d.say("連通和（10 維）：0 < k < 10 時 H^k 相加；兩個 Betti 數列合起來正好是 ℂP⁵ 的 1, 0, 1, 0, …, 1")
    d.check("Betti 數（積的胞腔）= ℂP⁵ 的 Poincaré 多項式", bs, ACo.poincare("CP", 5))
    cp = {(2 * i, 2 * j) for i in range(1, 5) for j in range(1, 5) if i + j <= 5}
    cs = {(2, 8), (8, 2), (4, 6), (6, 4)}
    d.value("非零乘積的次數對（ℂP⁵、連通和）", (sorted(cp), sorted(cs)))
    d.say("連通和裡只有 PD 強迫的乘積非零：x₂x₈ = x₄x₆ = 生成元；x₂² ∈ H⁴ 來自 S²×S⁸ 的部分，但 H⁴(S²×S⁸) = 0 ⇒ x₂² = 0")
    d.check("第二種算法：x₂²——ℂP⁵ 的 α·α = α²（截斷表）≠ 0；連通和 H⁴(S²×S⁸) = 0 ⇒ 0",
            (ACo.poly_trunc_table(5)[1][1], b1[4]), (2, 0))

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        degs = [2, 4, 6, 8]
        for i, (P_, ttl) in enumerate(((cp, r"$\mathbb{C}P^5$"), (cs, r"$S^2\times S^8\sharp S^4\times S^6$"))):
            ax = fig.add_subplot(1, 2, i + 1)
            M = [[1 if (a, b) in P_ else 0 for b in degs] for a in degs]
            _heat(ax, M, [f"$H^{a}$" for a in degs], [f"$H^{b}$" for b in degs], ttl + "：乘積非零（1）")


@demo("3.E", "習題 3.3.27：反對稱么模形式的辛基底", pages="§3.3 習題 27")
def ex3_3_27(d, g=2, seed=3):
    rng = np.random.default_rng(seed)
    J = AH.Z(_std_J(g))
    P0 = _random_unimodular(rng, 2 * g, 10)
    M = AH.mm(AH.mm(P0.T, J), P0)
    P = _symplectic_basis(M)
    MJ = AH.mm(AH.mm(P.T, M), P)
    d.value("M = P₀ᵀJP₀", M.tolist())
    d.value("找到的 P", P.tolist())
    d.say("歸納：取 e，ω(e, ·) 的係數 gcd = 1 ⇒ 有 f 使 ω(e, f) = 1；⟨e, f⟩^⊥ 是直和項，在它上面重複——得到 2×2 標準區塊（M_g 的杯積配對就是這樣）")
    d.check("PᵀMP = 標準 J，且 P 么模", (MJ.tolist(), abs(AH.det_int(P))), (J.tolist(), 1))
    pf = _pfaffian(M.tolist())
    d.check("第二種算法：Pfaffian = ±1，det M = Pf² = 1；Pf(J) = 1、M_g 的杯積矩陣 Pf = 1",
            (abs(pf), AH.det_int(M), pf ** 2, _pfaffian(J.tolist()), _pfaffian(ACo.surface_cup_matrix(g).tolist())), (1, 1, 1, 1, 1))

    @d.plot(size=(7.0, 3.4))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), np.array(M.tolist(), dtype=int), title=r"$M=P_0^{T}JP_0$")
        _heat(fig.add_subplot(1, 2, 2), np.array(MJ.tolist(), dtype=int), title=r"$P^{T}MP=J$")


# #############################################################################
# 第二批：附加主題 3.A–3.H（notes\plan_ch03x.md §10；數學走 ACx = load("at_cohomology_x")）
# #############################################################################
# ---------------------------------------------------------------- 小工具（第二批；ACx 沒有）
def _rp_hom_formula(n, m=0) -> list:
    """H_k(ℝPⁿ; G) 的手算（G = ℤ：m = 0，或 ℤ_m）：胞腔 ∂_k = 1 + (−1)^k（k 偶是 ×2）；⊗ℤ_m 之後 ×2 變成 ×(2 mod m)。"""
    out = []
    for k in range(n + 1):
        if k == 0 or (k == n and n % 2 == 1):
            out.append(_cyc(m))
        elif m == 0:
            out.append(Z2 if k % 2 == 1 else O)
        else:
            g = math.gcd(2, m)
            out.append((0, (g,)) if g > 1 else O)
    return out


def _zp_count(G, p) -> int:
    """G 的循環直和項裡 ℤ 與 ℤ_{p^k} 的個數（G 是 ℤ_p 係數的群時＝維數）。"""
    r, tors = ACo.primary(G)
    return r + sum(1 for q in tors if q % p == 0)


def _tensor_named(C, D, nC, nD):
    """C ⊗ D（AH.ChainComplex.tensor）並追蹤胞腔名稱：基的次序照 AH（p 由小到大、C 的胞腔、D 的胞腔）。"""
    T = C.tensor(D)
    names = {n: [f"{nC[p][i]}\\times {nD[n - p][j]}" for p in range(n + 1) for i in range(C.dim(p)) for j in range(D.dim(n - p))]
             for n in range(T.top + 1)}
    return T, names


def _poly_prod(polys, D=None) -> list:
    """多項式（係數串列）連乘；D 給定時截斷到 t^D。"""
    out = [1]
    for P in polys:
        new = [0] * (len(out) + len(P) - 1)
        for i, a in enumerate(out):
            if a:
                for j, b in enumerate(P):
                    new[i + j] += a * b
        out = new
    if D is not None:
        out = (list(out) + [0] * (D + 1))[:D + 1]
    return out


def _conv(a, b) -> list:
    """係數卷積 (Σa_i z^i)(Σb_j z^j)（ℂP^∞ 的乘法；獨立於 ACx 的 conv 與 numpy）。"""
    return _poly_prod([list(a), list(b)])


def _qbinom(a, b) -> list:
    """Gauss 二項式 [a+b, a]_q 的係數：∏_{k=1}^{a} (1 − q^{b+k}) / (1 − q^k)（冪級數除法 _series_div）。"""
    num = _poly_prod([[1] + [0] * (b + k - 1) + [-1] for k in range(1, a + 1)])
    den = _poly_prod([[1] + [0] * (k - 1) + [-1] for k in range(1, a + 1)])
    return _series_div(num, den, a * b)


def _word_rec(degs, D) -> list:
    """生成元度數 degs 的有序字，各度數的個數：w(0) = 1、w(k) = Σ_d w(k − d)。"""
    w = [1] + [0] * D
    for k in range(1, D + 1):
        w[k] = sum(w[k - g] for g in degs if g <= k)
    return w


def _pi_own(i, n) -> int:
    """T3D.2 的 p_i：最小的 2 的冪使 i·p_i ≥ n。"""
    p = 1
    while i * p < n:
        p *= 2
    return p


def _so_free_own(n) -> list:
    """SO(n) 有理同調的球面度數：SO(2k+1)：3, 7, …, 4k−1；SO(2k+2) 再加 2k+1（= n − 1）。"""
    k = (n - 1) // 2
    return [4 * i - 1 for i in range(1, k + 1)] + ([n - 1] if n % 2 == 0 else [])


def _stiefel_formula(n) -> list:
    """V_{n,2}（2n−3 維）的同調：n 奇：ℤ（0）、ℤ_2（n−2）、ℤ（2n−3）；n 偶：ℤ（0、n−2、n−1、2n−3）。"""
    H = [O] * (2 * n - 2)
    H[0] = H[2 * n - 3] = ZG
    if n % 2:
        H[n - 2] = Z2
    else:
        H[n - 2] = H[n - 1] = ZG
    return H


def _mod2_total(H) -> int:
    """UCT：Σ_k dim H_k(; ℤ_2) = Σ_k (rank H_k + H_k 的 2-撓個數 + H_{k−1} 的 2-撓個數)。"""
    t2 = [_zp_count(G, 2) - ACo.primary(G)[0] for G in H]
    return sum(ACo.primary(G)[0] for G in H) + 2 * sum(t2)


def _rodrigues(axis, angle) -> np.ndarray:
    """繞單位軸 axis 轉 angle：R = I + sinθ K + (1 − cosθ) K²。"""
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * K @ K


def _householder(v) -> np.ndarray:
    v = np.asarray(v, float)
    return np.eye(len(v)) - 2 * np.outer(v, v) / (v @ v)


def _quat_rot(q) -> np.ndarray:
    """單位四元數 q = (w, x, y, z) 的共軛作用 v ↦ q v q̄ 的 3×3 矩陣（展開公式）。"""
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def _vp(n, p) -> int:
    n, v = abs(n), 0
    while n and n % p == 0:
        n //= p
        v += 1
    return v


def _block_rule(k, p) -> tuple:
    """P3E.3 的單塊 ℤ →×k ℤ（x 在 n 維、y 在 n+1 維）：p ∤ k ⇒ mod p 全 0；v_p(k) = 1 ⇒ β 同構、BH = 0；v_p(k) ≥ 2 ⇒ β = 0、BH = (1, 1)。
    回傳 (H^n, H^{n+1} 的 ℤ_p 維數, β 的秩, BH 的 (n, n+1))。"""
    v = _vp(k, p)
    dims = (1, 1) if v else (0, 0)
    return dims, 1 if v == 1 else 0, (1, 1) if v >= 2 else (0, 0)


def _digits_own(x, p, k) -> list:
    """p 進位數字：b = x mod p（分數用 p 的逆元），x ← (x − b)/p，重複 k 次。"""
    x = Fraction(x)
    out = []
    for _ in range(k):
        b = (x.numerator * pow(x.denominator, -1, p)) % p
        out.append(b)
        x = (x - b) / p
    return out


def _ker_coker_brute(n, m) -> tuple:
    """×n：ℤ_m → ℤ_m 的核與餘核的階（逐個元素窮舉）。"""
    ker = sum(1 for x in range(m) if (n * x) % m == 0)
    im = len({(n * x) % m for x in range(m)})
    return ker, m // im


def _kernel_vec(M) -> list:
    """整數矩陣 M 的整數核的一組基（AH 的 Smith：V 的後幾行）。"""
    S = AH.smith(AH.Z(M))
    r = sum(1 for x in S.diag if x)
    return [list(S.V[:, j]) for j in range(r, S.V.shape[1])]


def _weight_inv(p, dd, D) -> list:
    """E3G.3／E3G.4：α^ε b^k（度數 ε + 2k）的權重 γ^{k+ε}，γ 的階 dd：不變 ⟺ dd | k + ε（窮舉 (ε, k)）。"""
    out = [(e, k, e + 2 * k) for e in (0, 1) for k in range(D // 2 + 1) if e + 2 * k <= D and (k + e) % dd == 0]
    return sorted(out, key=lambda t: (t[2], t[0]))


def _orbit_count(n, dd, k) -> int:
    """單項群（置換 × 每個座標的 dd 次單位根）在 k 次單項式上的不變式維數：指數都被 dd 整除的多重集 {a_1..a_n}（Σa_i = k）的個數。"""
    if k % dd:
        return 0
    return sum(1 for c in itertools.combinations_with_replacement(range(k // dd + 1), n) if sum(c) == k // dd)


def _cartan_own(name) -> np.ndarray:
    """Dynkin 圖的 Cartan 矩陣 A_ij = ⟨α_i^∨, α_j⟩（Bourbaki 編號：E_n 的 2 接在 4 上；F4 的 2 ⇒ 3；G2 的長短根比 √3）。"""
    if name == "G2":
        return np.array([[2, -1], [-3, 2]])
    if name == "F4":
        return np.array([[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
    n = int(name[1:])
    A = 2 * np.eye(n, dtype=int)
    edges = [(1, 3), (2, 4)] + [(i, i + 1) for i in range(3, n)]
    for a, b in edges:
        A[a - 1, b - 1] = A[b - 1, a - 1] = -1
    return A


def _positive_roots(A) -> int:
    """從單根出發用單反射 s_i(β) = β − (Σ_j A_ij b_j) α_i 生成全部正根（係數都 ≥ 0 的才留下），回傳個數。"""
    n = A.shape[0]
    roots = {tuple(int(i == j) for j in range(n)) for i in range(n)}
    frontier = list(roots)
    while frontier:
        new = []
        for b in frontier:
            for i in range(n):
                c = int(sum(A[i, j] * b[j] for j in range(n)))
                g = tuple(b[j] - (c if j == i else 0) for j in range(n))
                if all(x >= 0 for x in g) and any(g) and g not in roots:
                    roots.add(g)
                    new.append(g)
        frontier = new
    return len(roots)


def _fox1(word, g, ch) -> int:
    """一維表示 ch（字母 ↦ ±1）下的 Fox 導數 ∂word/∂g：∂(uv) = ∂u + u·∂v，∂g/∂g = 1，∂g⁻¹/∂g = −g⁻¹（大寫是反元素）。"""
    tot, pref = 0, 1
    for c in word:
        v = ch[c.lower()]
        if c == g:
            tot += pref
        elif c == g.upper():
            tot -= pref * v                      # v⁻¹ = v（±1）
        pref *= v
    return tot


def _twisted_cover_minus() -> "AH.ChainComplex":
    """E3H.3 的 C⁻：S¹ 的雙葉覆疊（v_0, v_1；e_0：v_0 → v_1、e_1：v_1 → v_0），T 交換兩個提升；
    C⁻ 的基 v_0 − v_1、e_0 − e_1，∂ 在這組基下的係數就是 H_*(S¹; ℤ̃) 的鏈複形。"""
    D = np.array([[-1, 1], [1, -1]], dtype=object)      # 列 v_0, v_1；行 e_0, e_1
    w = D @ np.array([1, -1], dtype=object)
    assert w[1] == -w[0]
    return AH.ChainComplex([1, 1], {1: [[int(w[0])]]}, None, "C-")


def _perm_mat(m, k=1) -> list:
    """ℤ[ℤ_m] 裡 t^k 的作用（m×m 置換矩陣 e_j ↦ e_{j+k}）。"""
    return [[1 if (i - j - k) % m == 0 else 0 for j in range(m)] for i in range(m)]


def _reduced_words(g, L) -> int:
    """⋁_g S¹ 的 π_1 = F_g：長 L 的約化字的個數（逐字母生成，不接自己的反元素）。"""
    letters = [chr(ord("a") + i) for i in range(g)]
    letters += [c.upper() for c in letters]
    words = [""]
    for _ in range(L):
        words = [w + c for w in words for c in letters if not (w and w[-1] == c.swapcase())]
    return len(words)


def _element_orders(G, nmax) -> list:
    """有限交換群 ℤ_{t_1} ⊕ ⋯ 的每個元素的階（窮舉），回傳出現過的階 n（2..nmax）。"""
    tors = ACo.canon(G)[1]
    seen = set()
    for x in itertools.product(*[range(t) for t in tors]):
        seen.add(math.lcm(*[t // math.gcd(t, xi) for t, xi in zip(tors, x)]) if tors else 1)
    return [n for n in range(2, nmax + 1) if n in seen]


def _pont_sign(I, J) -> int:
    """Tⁿ 的胞腔 e_I·e_J（I、J 遞增）：相交 ⇒ 0；否則把 I + J 排好的號 (−1)^{逆序數}。"""
    if set(I) & set(J):
        return 0
    return (-1) ** sum(1 for a in I for b in J if a > b)


def _ptxt(c) -> str:
    """係數串列 → "2 + z − z²"（報告用）。"""
    out = ""
    for i, a in enumerate(c):
        if a == 0:
            continue
        mono = "" if i == 0 else "z" if i == 1 else "z" + str(i).translate(_SUP)
        coef = str(abs(a)) if (abs(a) != 1 or i == 0) else ""
        out += (" − " if a < 0 else " + ") if out else ("−" if a < 0 else "")
        out += coef + mono
    return out or "0"


def _lattice_count(m, n, k) -> int:
    return sum(1 for i in range(m + 1) if 0 <= k - i <= n)


_I_CPLX = AH.ChainComplex([2, 1], {1: [[-1], [1]]}, {0: ["0", "1"], 1: ["e"]}, "I")      # 區間：de = 1 − 0


# =============================================================================
# 3.A Universal Coefficients for Homology
# =============================================================================
@demo("3.A", "ℤ →×2 ℤ 與 ℝPⁿ 的 H_*(; ℤ_m)：⊗ 項與 Tor 項", pages="pp. 261–264（T3A.3）")
def uct_homology_toy(d, m=2, n=4):
    T, R = ACx.TOY, AH.cw_rp(n)
    HT = d.value("玩具 ℤ →×2 ℤ 的 H_*", T.groups())
    HTm = d.value(f"玩具的 H_*(; ℤ_{m})（直接）", ACx.homology_coeff(T, m))
    HR = d.value(f"H_*(ℝP^{n})", R.groups())
    HRm = d.value(f"H_*(ℝP^{n}; ℤ_{m})（直接）", ACx.homology_coeff(R, m))
    split = d.value("ℝPⁿ 每一維的 (⊗ 項, Tor 項)", ACx.homology_split(R, m))
    d.say(f"玩具 C = (ℤb →×2 ℤa)：H_* = {_gs(HT)}；⊗ℤ_{m} 之後 ×2 變 ×{2 % m}：H_*(C; ℤ_{m}) = {_gs(HTm)}")
    d.say("T3A.3：0 → H_n ⊗ G → H_n(C; G) → Tor(H_{n−1}, G) → 0 分裂（不自然）：多出來的那塊是下一維的撓爬上來")
    d.say(f"ℝP^{n}：H_* = {_gs(HR)}，ℤ_{m} 係數 {_gs(HRm)}；第 k 維的 (⊗, Tor) = " + "、".join(f"({_g(a)}, {_g(b)})" for a, b in split))
    d.check("直接算（C ⊗ (ℤ →m ℤ) 的同調）＝ T3A.3 的 H_n⊗ℤ_m ⊕ Tor(H_{n−1}, ℤ_m)",
            _P(HTm) + _P(HRm), _P(ACx.uct_homology(T, m)) + _P(ACx.uct_homology(R, m)))
    d.check("第二種算法：本檔的手算公式（胞腔 ∂_k = ×2 或 0，⊗ℤ_m）", _P(HRm), _P(_rp_hom_formula(n, m)))
    if all(m % q for q in range(2, int(m ** 0.5) + 1)) and m > 1:
        d.check("第二種算法：m 是質數時 dim H_k(; ℤ_m) = mod m 秩（AH 的 dims_mod_p）", [_zp_count(G, m) for G in HRm], R.dims_mod_p(m))

    @d.plot(size=(6.8, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [f"k = {k}" for k in range(n + 1)]
        cells = [[_gt(HR[k]), _gt(split[k][0]), _gt(split[k][1]), _gt(HRm[k])] for k in range(n + 1)]
        _table(ax, rows, ["$H_k$", rf"$H_k\otimes\mathbb{{Z}}_{{{m}}}$", rf"$\mathrm{{Tor}}(H_{{k-1}},\mathbb{{Z}}_{{{m}}})$",
                          rf"$H_k(\mathbb{{R}}P^{{{n}}};\mathbb{{Z}}_{{{m}}})$"], cells, colw=[0.8, 1, 1.3, 1.6, 1.6])


@demo("3.A", "Tor 的表：自由分解 H_1(F_A ⊗ F_B) vs gcd 規則", pages="pp. 263–265（P3A.5）")
def tor_by_resolution(d, N=6, A=(1, (4, 6)), B=(0, (6, 9))):
    tab = ACx.tor_table(N)
    ks = list(range(2, N + 1))
    ords = d.value(f"|Tor(ℤ_a, ℤ_b)|，a, b = 2..{N}（自由分解）", [[int(_order(G)) for G in row] for row in tab])
    TAB = d.value(f"Tor({_g(A)}, {_g(B)})（自由分解）", ACx.tor_resolution(A, B))
    TEN = d.value(f"{_g(A)} ⊗ {_g(B)}（H_0(F_A ⊗ F_B)）", ACx.tensor_resolution(A, B))
    d.say("Tor(A, B) = H_1(F_A ⊗ F_B)：A、B 各取自由分解 0 → ℤ^s →(撓係數的對角) ℤ^{r+s} → A → 0，張量積是 2 項的鏈複形")
    d.say("P3A.5：Tor(A, B) ≅ Tor(B, A)、Tor(⊕A_i, B) = ⊕Tor(A_i, B)、自由 ⇒ 0、Tor(ℤ_n, A) = ker(×n)；故 Tor(ℤ_a, ℤ_b) = ℤ_gcd(a,b)")
    d.say(f"例：Tor({_g(A)}, {_g(B)}) = {_g(TAB)}（ℤ 的部分不貢獻），{_g(A)} ⊗ {_g(B)} = {_g(TEN)}")
    d.check("自由分解的階 ＝ gcd(a, b)", ords, [[math.gcd(a, b) for b in ks] for a in ks])
    d.check("第二種算法：gcd 規則（AHt.tor／tensor、本檔 _tor_g）＝ 自由分解；且 Tor(A, B) ≅ Tor(B, A)",
            [_P([TAB]), _P([TEN]), _P([ACx.tor_resolution(B, A)]), _P([_tor_g(A, B)])],
            [_P([AHt.tor(A, B)]), _P([AHt.tensor(A, B)]), _P([TAB]), _P([TAB])])

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _heat(ax, ords, [str(a) for a in ks], [str(b) for b in ks])
        ax.set_xlabel("$b$")
        ax.set_ylabel("$a$")
        ax.set_title(r"$|\mathrm{Tor}(\mathbb{Z}_a,\mathbb{Z}_b)|=\gcd(a,b)$（自由分解算出）", fontsize=9)


@demo("3.A", "C3A.6–C3A.7：透鏡 L_m 的 ℤ_p 個數；度數 d 的映射在哪些係數上同構", pages="pp. 265–266（C3A.6、C3A.7）")
def coefficient_counts(d, m=12, n=2, ps=(2, 3, 5), deg=2):
    L = AH.cw_lens(m, n)
    H = d.value(f"H_*(L_{m})（{2 * n - 1} 維）", L.groups())
    rule = d.value("C3A.6(b) 的個數（列：p）", [[ACx.mod_p_count(H[k], H[k - 1] if k else O, p) for k in range(len(H))] for p in ps])
    direct = [[_zp_count(G, p) for G in ACx.homology_coeff(L, p)] for p in ps]
    iso = ACx.detect_iso(deg, ps)
    d.value(f"C3A.7：度數 {deg} 在 ℚ、ℤ_p 上同構？", {("ℚ" if k == "Q" else f"ℤ_{k}"): v[0] for k, v in iso.items() if k in ("Q",) + tuple(ps)})
    d.say("C3A.6(b)：H_n(X; ℤ_p) 的 ℤ_p 個數 = H_n 的 ℤ 個數 + H_n 的 ℤ_{p^k} 個數 + H_{n−1} 的 ℤ_{p^k} 個數")
    d.say(f"L_{m} 的 H_* = {_gs(H)}：p = {list(ps)} 的個數 {rule}（p ∤ {m} 時像 ℚ：只剩頭尾）")
    d.say(f"C3A.7：f 在 H_*(; ℤ) 上同構 ⟺ 在 ℚ 與每個 ℤ_p 上同構；度數 {deg} 的 S¹ → S¹ 在 ℤ_p 上同構 ⟺ p ∤ {deg}（映射錐 S¹ ∪_{deg} e² 的 H̃ = 0）")
    d.check("個數規則（ACx.mod_p_count）＝ 直接算 H_n(L; ℤ_p)（係數的自由分解）", rule, direct)
    d.check("第二種算法：mod p 秩（AH 的 dims_mod_p）", rule, [L.dims_mod_p(p) for p in ps])
    brute = [len({(deg * x) % p for x in range(p)}) == p for p in ps]
    cone = AH.ChainComplex([1, 1, 1], {2: [[deg]]}, None, "cone")
    cone_zero = [all(_zp_count(G, p) == 0 for G in ACx.homology_coeff(cone, p)[1:]) and _zp_count(ACx.homology_coeff(cone, p)[0], p) == 1 for p in ps]
    d.check("C3A.7（ACx）：映射錐 H̃ = 0 ⟺ ×d 可逆，每個係數都一致", [iso[k][0] == iso[k][1] for k in ("Q",) + tuple(ps) + ("Z",)], [True] * (len(ps) + 2))
    d.check("第二種算法：×d 在 ℤ_p 上是否一一（窮舉）＝ 映射錐的 ℤ_p 係數同調（直接算）是否只剩 H_0", brute, cone_zero)

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _heat(ax, rule, [f"$\\mathbb{{Z}}_{{{p}}}$" for p in ps], [f"$H_{k}$" for k in range(len(H))])
        ax.set_title(f"$L_{{{m}}}$ 的 $H_k(\\,;\\mathbb{{Z}}_p)$ 裡 $\\mathbb{{Z}}_p$ 的個數（C3A.6(b)）", fontsize=9)


# =============================================================================
# 3.B The General Künneth Formula
# =============================================================================
@demo("3.B", "E3B.4：兩個 Moore 空間的積，H_3 的生成元是 Tor 閉鏈", pages="pp. 270–272（E3B.4）")
def moore_product(d, m=4, n=6):
    E = ACx.e3b4(m, n)
    X, Y = AH.cw_moore(m, 1), AH.cw_moore(n, 1)
    P, names = _tensor_named(X, Y, X.names, Y.names)
    H = d.value("H_0..H_4（胞腔乘積的 Smith）", P.groups())
    d.value("各維胞腔數", E["cells"])
    cyc = d.value("H_3 的閉鏈係數 (e¹×e², e²×e¹)", E["tor_cycle"])
    d.say(f"X = S¹ ∪_{m} e²、Y = S¹ ∪_{n} e²：乘積有 9 個胞腔 e^i × e^j，d(a×b) = da×b + (−1)^i a×db")
    d.say(f"H_1 = ℤ_{m} ⊕ ℤ_{n} ≅ {_g(H[1])}；H_2 = ℤ_{E['q']}（叉積 e¹×e¹ 生成）；H_3 = ℤ_{E['q']}：生成元 {cyc[0]}·e¹×e² + {cyc[1]}·e²×e¹ 不是叉積")
    d.check("胞腔乘積的 Smith（AH）＝ Künneth（ACx：⊗ 與 Tor）", _P(H), _P(E["kunneth"]))
    i12, i21 = names[3].index("e^1\\times e^2"), names[3].index("e^2\\times e^1")
    v = [0] * P.dim(3)
    v[i12], v[i21] = cyc
    dv = [int(x) for x in AH.mm(P.d(3), AH.Z([[x] for x in v]))[:, 0]]
    q = math.gcd(m, n)
    B4 = AH.Z(P.d(4))
    d.check_true(f"第二種算法：閉鏈在 ker ∂_3 裡、不在 Im ∂_4 裡、{q} 倍在 Im ∂_4 裡（Smith 格判定）",
                 all(x == 0 for x in dv) and not ACo.in_lattice(B4, v) and ACo.in_lattice(B4, [q * x for x in v]))
    d.check("H_3 = Tor(H_1(X), H_1(Y)) = ℤ_gcd(m,n)（本檔的 gcd 規則）", _P([H[3]]), _P([_tor_g((0, (m,)), (0, (n,)))]))

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(3):
            for j in range(3):
                ax.plot(i, j, "o", ms=34, color="#d62728" if (i, j) in ((1, 2), (2, 1)) else "#1f77b4", alpha=0.8)
                ax.text(i, j, f"$e^{i}\\times e^{j}$", ha="center", va="center", fontsize=7, color="white")
        coef = {1: m, 2: n}
        for i in range(3):
            for j in range(3):
                if i == 2:
                    ax.annotate("", (1.15, j), (1.85, j), arrowprops=dict(arrowstyle="->", color="0.3"))
                    ax.text(1.5, j + 0.12, f"{coef[1]}", ha="center", fontsize=8)
                if j == 2:
                    ax.annotate("", (i, 1.15), (i, 1.85), arrowprops=dict(arrowstyle="->", color="0.3"))
                    ax.text(i + 0.12, 1.5, f"{'' if i % 2 == 0 else '−'}{coef[2]}", ha="left", fontsize=8)
        ax.set_xlim(-0.6, 2.6)
        ax.set_ylim(-0.6, 2.6)
        ax.set_xticks(range(3))
        ax.set_yticks(range(3))
        ax.set_xlabel("$X$ 的胞腔維數 $i$")
        ax.set_ylabel("$Y$ 的胞腔維數 $j$")
        ax.set_title(f"紅色兩格組成 $H_3$ 的閉鏈 {cyc[0]}·$e^1\\times e^2$ + {cyc[1]}·$e^2\\times e^1$", fontsize=9)


@demo("3.B", "Künneth：ℝP^a × ℝP^b、透鏡 × Moore；體係數時維數卷積", pages="pp. 273–276（T3B.6、C3B.7）")
def kunneth_products(d, a=2, b=3, m=4, k=6):
    pairs = [(f"ℝP^{a}×ℝP^{b}", AH.cw_rp(a), AH.cw_rp(b)), (f"L_{m}×M(ℤ_{k},2)", AH.cw_lens(m, 2), AH.cw_moore(k, 2))]
    cell, kun, own, f2, conv = [], [], [], [], []
    for nm, X, Y in pairs:
        P = X.tensor(Y)
        cell.append(d.value(f"{nm} 的 H_*（胞腔乘積）", P.groups()))
        kun.append(ACx.kunneth_homology(X.groups(), Y.groups(), P.top))
        own.append(_kunneth_h(X.groups(), Y.groups()))
        f2.append(d.value(f"{nm} 的 ℤ_2 維數", P.dims_mod_p(2)))
        conv.append(ACx.kunneth_field(X.dims_mod_p(2), Y.dims_mod_p(2)))
    d.say("T3B.6：H_n(X×Y) ≅ ⊕_i H_i(X)⊗H_{n−i}(Y) ⊕ ⊕_i Tor(H_i(X), H_{n−i−1}(Y))（分裂但不自然）")
    d.say(f"ℝP^{a}×ℝP^{b}：H_* = {_gs(cell[0])}；Tor(ℤ_2, ℤ_2) 讓奇數維多出 ℤ_2")
    d.say(f"L_{m}×M(ℤ_{k},2)：H_* = {_gs(cell[1])}；體係數（C3B.7）只剩張量積：維數是兩邊的卷積")
    d.check("胞腔乘積的 Smith ＝ T3B.6（ACx.kunneth_homology）", [_P(c) for c in cell], [_P(c) for c in kun])
    d.check("第二種算法：本檔的 Künneth（_kunneth_h：⊗ 與 Tor 的 gcd 規則）", [_P(c) for c in cell], [_P(c) for c in own])
    d.check("C3B.7：ℤ_2 維數（乘積的 mod 2 秩）＝ 兩邊維數的卷積", f2, conv)

    @d.plot(size=(7.0, 3.2))
    def _(fig):
        for t, (nm, _, _) in enumerate(pairs):
            ax = fig.add_subplot(1, 2, t + 1)
            ns = list(range(len(cell[t])))
            ax.bar(ns, f2[t], color=PALETTE[t], alpha=0.7, label="$\\mathbb{Z}_2$ 維數")
            ax.plot(ns, [ACo.primary(G)[0] for G in cell[t]], "ko-", ms=4, label="秩（$\\mathbb{Q}$）")
            ax.set_xticks(ns)
            ax.set_xlabel("$n$")
            ax.legend()
            ax.set_title(nm.replace("ℝP", "RP").replace("ℤ", "Z"), fontsize=9)


@demo("3.B", "單形叉積：Δ^m × Δ^n 的格路徑、|σ| 與號", pages="pp. 277–278")
def shuffle_triangulation(d, m=2, n=1, pairs=((1, 1), (2, 1), (2, 2), (3, 2))):
    S = ACx.shuffles(m, n)
    d.value("格路徑（步、|σ|、號）", [(s, a, sg) for s, a, sg, _ in S])
    cnt = d.value("洗牌數（ACx 列舉）", [len(ACx.shuffles(a, b)) for a, b in pairs])
    d.say(f"Δ^{m} × Δ^{n} 切成單形：每條從 (0,0) 走到 ({m},{n}) 的格路徑（右 R、上 U）給一個 {m + n} 維單形，頂點 (i_k, j_k)")
    d.say("|σ| = 路徑下方的格子數，號 (−1)^{|σ|}；∂(f×g) = ∂f×g + (−1)^m f×∂g 在單純鏈上逐項成立")
    d.check("路徑數 ＝ 二項式 C(m+n, m)", cnt, [math.comb(a + b, a) for a, b in pairs])
    own = []
    for a, b in pairs:
        areas = [0] * (a * b + 1)
        for s, ar, sg, _ in ACx.shuffles(a, b):
            areas[ar] += 1
        own.append(areas)
    d.check("第二種算法：|σ| 的分布 ＝ Gauss 二項式 [m+n, m]_q 的係數（本檔：乘積公式的冪級數除法）", own, [_qbinom(a, b) for a, b in pairs])
    d.check_true("Leibniz 公式逐項成立（ACx.shuffle_leibniz，(m, n) 跑上面的四組）", all(ACx.shuffle_leibniz(a, b) for a, b in pairs))

    @d.plot(size=(7.0, 2.8))
    def _(fig):
        for t, (s, ar, sg, verts) in enumerate(S):
            ax = fig.add_subplot(1, len(S), t + 1)
            for i in range(m + 1):
                ax.plot([i, i], [0, n], color="0.85", lw=0.8)
            for j in range(n + 1):
                ax.plot([0, m], [j, j], color="0.85", lw=0.8)
            xs, ys = zip(*verts)
            ax.fill_between(xs, ys, step=None, color=PALETTE[t % 10], alpha=0.25)
            ax.plot(xs, ys, "o-", color=PALETTE[t % 10], lw=2)
            ax.set_aspect("equal")
            ax.set_xlim(-0.3, m + 0.3)
            ax.set_ylim(-0.3, n + 0.3)
            ax.set_xticks(range(m + 1))
            ax.set_yticks(range(n + 1))
            ax.set_title(f"{s}：|σ| = {ar}，號 {'+' if sg > 0 else '−'}", fontsize=9)


@demo("3.B", "P3B.1：∂(e_1×⋯×e_n) 的 2n 個面與號", pages="p. 270（P3B.1）")
def cube_face_signs(d, n=3):
    F = d.value("ACx.cube_faces：(面, 號)", ACx.cube_faces(n))
    form = {nm: sg for _, _, sg, nm in ACx.cube_faces_formula(n)}
    T, names = _I_CPLX, dict(_I_CPLX.names)
    for _ in range(n - 1):
        T, names = _tensor_named(T, _I_CPLX, names, _I_CPLX.names)
    col = [int(x) for x in T.d(n)[:, 0]]
    tensor = {nm: c for nm, c in zip(names[n - 1], col) if c}
    d.say(f"I = e⁰_0 ∪ e⁰_1 ∪ e，de = 1 − 0；Iⁿ = I × ⋯ × I，∂(e×⋯×e) = Σ_i (−1)^{{i+1}} e×⋯×(1 − 0)×⋯×e")
    d.say(f"n = {n}：{2 * n} 個面，第 i 個因子換成 1 的號 (−1)^{{i+1}}、換成 0 的號 (−1)^i（交換兩個因子 T_*(a×b) = (−1)^{{ij}} b×a）")
    d.check("ACx 的 ∂ ＝ 公式（逐面比號）", {nm: sg for nm, sg in F}, form)
    d.check("第二種算法：區間鏈複形的 n 次張量積（AH 的 ∂(x⊗y) = ∂x⊗y + (−1)^p x⊗∂y）的頂胞腔邊界", tensor, form)
    d.check_true(f"{2 * n} 個面、號的和 0、∂∂ = 0（張量積的鏈複形）", len(tensor) == 2 * n and sum(tensor.values()) == 0 and T.check())
    d.check("交換因子的號 (−1)^{ij}，(i, j) = (1,1), (1,2), (2,2)", [ACx.swap_sign(1, 1), ACx.swap_sign(1, 2), ACx.swap_sign(2, 2)], [-1, 1, 1])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        labels = list(form)
        vals = [form[k] for k in labels]
        ax.bar(range(len(labels)), vals, color=["#2ca02c" if v > 0 else "#d62728" for v in vals])
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels([f"${k}$" for k in labels], rotation=30, fontsize=7)
        ax.set_yticks([-1, 0, 1])
        ax.set_title(f"$\\partial(e\\times\\cdots\\times e)$ 在 $I^{{{n}}}$ 的 {2 * n} 個面上的號", fontsize=9)


# =============================================================================
# 3.C H-Spaces and Hopf Algebras
# =============================================================================
@demo("3.C", "E3C.3：F[α]/(αⁿ) 是 Hopf 代數 ⟺ n 是 p 的冪（ℝPⁿ 是 H-空間的候選）", pages="pp. 284–285（E3C.3、C3C.2）")
def truncated_hopf(d, p=2, N=16, show=(4, 6, 8)):
    ns = list(range(2, N + 1))
    R = {n: ACx.truncated_hopf_ok(n, p) for n in ns}
    d.value(f"ℤ_{p}[α]/(αⁿ) 是 Hopf？n = {list(show)}", [R[n]["hopf"] for n in show])
    d.value("n = 6：Δ(α^k) 留下的 i（C(6, i) 奇）", R[6]["surviving"] if p == 2 else None)
    cand = d.value("ℝPⁿ 是 H-空間的候選 n（n ≤ 31）", ACx.rp_hspace_candidates(31))
    d.say(f"Δα = α⊗1 + 1⊗α 是環同態 ⇒ Δ(α^k) = Σ C(k, i) α^i ⊗ α^{{k−i}}；要和 αⁿ = 0 相容，Δ(αⁿ) = 0 ⟺ 0 < i < n 的 C(n, i) ≡ 0 (mod {p})")
    d.say(f"n = 6、p = 2：C(6, 2) = {math.comb(6, 2)} 是奇數，α²⊗α⁴ 消不掉 ⇒ 不是 Hopf 代數")
    d.say(f"C3C.2：ℝPⁿ 是 H-空間 ⇒ n + 1 是 2 的冪：候選 {cand}（Adams 之後只剩 1、3、7）")
    d.check_true("check_hopf（Δ 是環同態）⟺ 二項式全為 0 ⟺ n 是 p 的冪（ACx 三種）", all(R[n]["hopf"] == R[n]["binom"] == R[n]["power"] for n in ns))
    own_b = [n for n in ns if all(math.comb(n, i) % p == 0 for i in range(1, n))]
    own_pow = [p ** k for k in range(1, 10) if p ** k <= N]
    d.check("第二種算法：本檔用 math.comb 逐個算 C(n, i) mod p ＝ p 的冪 ＝ ACx 判定是 Hopf 的 n", [own_b, [n for n in ns if R[n]["hopf"]]], [own_pow, own_pow])
    d.check("hopf_heights（ASt.lucas）在 p = 2, 3, 5、n ≤ 64：恰好是 p 的冪；ℝPⁿ 候選 = 2^k − 1",
            [ACx.hopf_heights(q, 64) for q in (2, 3, 5)] + [cand], [[q ** k for k in range(1, 7) if q ** k <= 64] for q in (2, 3, 5)] + [[2 ** k - 1 for k in range(1, 6)]])

    @d.plot(size=(6.4, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for n in range(N + 1):
            for i in range(n + 1):
                odd = math.comb(n, i) % p
                ax.plot(i - n / 2, -n, "s", ms=6, color=("#1f77b4" if odd else "0.9"))
            if n >= 2 and R[n]["hopf"]:
                ax.text(n / 2 + 1.2, -n, f"n = {n}：Hopf", fontsize=7, va="center", color="#d62728")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Pascal 三角形 mod {p}（藍＝非 0）：內部全 0 的列 $\\Leftrightarrow$ $\\mathbb{{Z}}_{{{p}}}[\\alpha]/(\\alpha^n)$ 是 Hopf 代數", fontsize=9)


@demo("3.C", "ℂP^∞ 的 H-空間乘法：多項式相乘（係數卷積），根取聯集", pages="p. 282")
def cp_infinity_product(d, a=(1, 1), b=(2, -1)):
    R = ACx.cp_inf_mult(list(a), list(b))
    own = d.value("(Σa_i z^i)(Σb_j z^j) 的係數（本檔卷積）", _conv(a, b))
    d.value("乘積的根", R["roots_product"])
    d.say("ℂP^∞ = 非零多項式（係數到某一項為止）/ 純量；兩條線 ↔ 兩個多項式的根，乘法 = 多項式相乘（根的聯集）")
    d.say(f"例：({_ptxt(a)})·({_ptxt(b)}) = {_ptxt(own)}，係數 {own}；單位元 = 常數多項式 1")
    d.check("ACx 的卷積 ＝ numpy.polymul ＝ 本檔的卷積", [R["conv"], R["numpy"]], [own, own])
    roots = sorted(np.round(np.roots(own[::-1]).real, 9)) if len(own) > 1 else []
    union = sorted(np.round(np.concatenate([np.roots(list(a)[::-1]), np.roots(list(b)[::-1])]).real, 9))
    d.check("第二種算法：乘積的根 ＝ 兩個因子的根的聯集（numpy.roots 各自解）", [roots, sorted(R["roots_product"])], [union, sorted(R["roots_union"])])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ra, rb = np.roots(list(a)[::-1]), np.roots(list(b)[::-1])
        ax.plot(ra.real, ra.imag, "o", ms=10, color="#1f77b4", label="$f$ 的根")
        ax.plot(rb.real, rb.imag, "s", ms=10, color="#d62728", label="$g$ 的根")
        rp = np.roots(own[::-1])
        ax.plot(rp.real, rp.imag, "k+", ms=14, mew=2, label="$fg$ 的根")
        ax.axhline(0, color="0.6", lw=0.8)
        ax.legend()
        ax.set_title("根的聯集", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        _bars(ax, [f"$z^{i}$" for i in range(len(own))], [own], [""], "乘積的係數（卷積）")


@demo("3.C", "對偶 Hopf 代數：ℤ[x]* = Γ[α]（除冪）、Λ 自對偶", pages="pp. 289–291（P3C.10、E3C.11）")
def divided_power_dual(d, D=8):
    P = ACx.HopfAlg([("poly", 2, None)], 0, "Z[x]")
    G = ACx.HopfAlg([("gamma", 2, None)], 0, "Gamma")
    E = ACx.HopfAlg([("ext", 1, None)], 0, "Lambda")
    K = D // 2
    gam = d.value("Γ 的乘法 α_iα_j = c·α_{i+j} 的 c（i, j ≤ D/2）", [[G.mul({(i,): 1}, {(j,): 1}).get((i + j,), 0) for j in range(K + 1 - i)] for i in range(K + 1)])
    dual = P.dual_constants(D)["mult"]
    dm = [[dual.get(((i,), (j,), (i + j,)), 0) for j in range(K + 1 - i)] for i in range(K + 1)]
    d.say("H_*(J(S²)) = ℤ[x]（Pontryagin 積）；對偶的 H^*(J(S²)) = Γ[α]：α_1² = 2α_2、α_1α_2 = 3α_3，一般 α_iα_j = C(i+j, i) α_{i+j}")
    d.say("對偶：A* 的乘法 ＝ A 的餘乘法的係數；ℤ[x] 的 Δ(x^n) = Σ C(n, i) x^i ⊗ x^{n−i} ⇒ 對偶基的乘積 C(i+j, i)")
    d.check_true("is_dual：ℤ[x]* ≅ Γ[α]（乘法與餘乘法都互換）、Λ[α]* ≅ Λ[α]", ACx.is_dual(P, G, D) and ACx.is_dual(E, E, D))
    d.check("第二種算法：Γ 的結構常數 ＝ ℤ[x] 的 Δ 的係數（dual_constants）＝ C(i+j, i)（ACo.divided_power）",
            [gam, dm], [[[ACo.divided_power(i, j) for j in range(K + 1 - i)] for i in range(K + 1)]] * 2)
    d.check("Γ 的 Δα_n = Σ α_i ⊗ α_{n−i}（係數都是 1，n = 0..D/2）",
            [sorted(G.coproduct((nn,)).values()) for nn in range(K + 1)], [[1] * (nn + 1) for nn in range(K + 1)])

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = [[math.comb(i + j, i) if i + j <= K else 0 for j in range(K + 1)] for i in range(K + 1)]
        _heat(ax, M, [f"$\\alpha_{i}$" for i in range(K + 1)], [f"$\\alpha_{j}$" for j in range(K + 1)])
        ax.set_title(r"$\Gamma[\alpha]$：$\alpha_i\alpha_j=\binom{i+j}{i}\alpha_{i+j}$（$=\mathbb{Z}[x]$ 的 $\Delta$ 係數）", fontsize=9)


@demo("3.C", "Γ_{ℤ_p}[α]：截斷高度都是 p，係數的 Lucas 規則", pages="pp. 286–287（L3C.6、E3C.6）")
def gamma_mod_p(d, p=3, N=3):
    R = ACx.gamma_mod_p(p, N)
    hts = d.value(f"α_1, α_{p}, …, α_{{{p}^{N - 1}}} 的截斷高度", R["heights"])
    c13 = d.value(f"α_1^{p}、α_{p}^{p} 的係數", (ACx.gamma_coeff([p], p)["c"], ACx.gamma_coeff([0, p], p)["c"]))
    L = d.value("Lucas：C(10, 3)、10 與 3 的 3 進位、mod 3", ACx.lucas_digits(10, 3, 3))
    d.say(f"α_1^k = k!·α_k ⇒ α_1^{p} = {p}!·α_{p} ≡ 0；一般 α_{{p^i}}^h = (h p^i)!/(p^i!)^h · α_{{h p^i}}，h = p 時第一次 ≡ 0 (mod {p})")
    d.say(f"所以 Γ_ℤ_{p}[α] ≅ ⊗_i ℤ_{p}[α_{{p^i}}]/(α_{{p^i}}^{p})（只是代數同構，不是多項式環）；α_1^{p} = {c13[0]}α_{p}、α_{p}^{p} = {c13[1]}α_{{{p * p}}}")
    own = []
    for i in range(N):
        q, h = p ** i, 1
        while (math.factorial(h * q) // math.factorial(q) ** h) % p:
            h += 1
        own.append(h)
    d.check("第一個 ≡ 0 的冪（本檔直接算階乘）＝ ACx 的截斷高度 ＝ p", [hts, own], [[p] * N, [p] * N])
    ok = True
    for digs in itertools.product(range(p + 1), repeat=N):
        g = ACx.gamma_coeff(list(digs), p)
        exact = math.factorial(sum(a * p ** i for i, a in enumerate(digs))) // math.prod(math.factorial(p ** i) ** a for i, a in enumerate(digs))
        ok &= g["c"] == exact and g["rule_nonzero"] == all(a < p for a in digs) and (exact % p != 0) == g["rule_nonzero"]
    d.check_true(f"第二種算法：每組位數 (n_0..n_{N - 1}) ∈ {{0..{p}}}：精確 n!/∏(p^i!)^{{n_i}} ＝ ACx，且 ≢ 0 (mod p) ⟺ 每個 n_i < p（Lucas 規則）", ok)
    lucas = math.prod(math.comb(int(a), int(b)) for a, b in zip(L["n_digits"], L["k_digits"]))
    d.check("Lucas：C(10, 3) mod 3 ＝ 位數的二項式乘積（本檔）", [math.comb(10, 3) % 3, lucas % 3], [L["mod"], L["lucas"]])

    @d.plot(size=(5.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = [[(math.factorial(a + b * p) // (math.factorial(p) ** b)) % p for b in range(p + 1)] for a in range(p + 1)]
        _heat(ax, M, [f"$\\alpha_1^{a}$" for a in range(p + 1)], [f"$\\alpha_{p}^{b}$" for b in range(p + 1)])
        ax.set_title(f"$\\alpha_1^a\\alpha_{p}^b$ 的係數 mod {p}：$a$ 或 $b$ 到 {p} 就變 0", fontsize=9)


@demo("3.C", "P3C.8：H_*(J(X)) = T H̃_*(X)（張量代數）的秩", pages="pp. 287–288（P3C.8）")
def james_tensor_algebra(d, degs=(2, 3), D=9):
    R = ACx.pontryagin_J(list(degs), D)
    s = d.value(f"J(⋁ S^{list(degs)}) 的秩，度數 0..{D}", R["series"])
    own = _word_rec(degs, D)
    d.say(f"J(X) 的胞腔 = X 的胞腔的有序字；Pontryagin 積 = 字的串接 ⇒ H_*(J(X)) = T H̃_*(X)（X = 球面的楔和時）")
    d.say(f"生成元的度數 {list(degs)}：度數 k 的秩 = 度數和為 k 的字數 = 1/(1 − Σ t^d) 的係數：{s}")
    d.check("級數 1/(1 − Σ t^d)（ASt.tensor_ranks）＝ 字的計數", R["series"], R["words"])
    d.check("第二種算法：本檔的遞迴 w(k) = Σ_d w(k − d)", own, R["series"])
    d.check("特例：J(Sⁿ) 的 H_* = ℤ[x]（只在 n 的倍數是 1）、J(S¹∨S¹) 是 2^k",
            [ACx.pontryagin_J([3], 9)["series"], ACx.pontryagin_J([1, 1], 6)["series"]], [[1 if k % 3 == 0 else 0 for k in range(10)], [2 ** k for k in range(7)]])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(k) for k in range(D + 1)], [s], [""], f"$H_k(J(S^{{{degs[0]}}}\\vee S^{{{degs[1] if len(degs) > 1 else degs[0]}}}))$ 的秩（每項＝前 {degs[0]}、前 {degs[-1]} 項之和）")
        ax.set_xlabel("$k$")


# =============================================================================
# 3.D The Cohomology of SO(n)
# =============================================================================
@demo("3.D", "P3D.1、T3D.2：SO(n) 的胞腔 ↔ {1..n−1} 的子集；ℤ_2 上同調的級數", pages="pp. 294–297（P3D.1、T3D.2）")
def so_cell_series(d, n=5, ns=(3, 4, 5, 6, 7)):
    cells = ACx.so_cells(n)
    d.value(f"SO({n}) 的胞腔（容許序列）個數", len(cells))
    ser = d.value(f"SO({n}) 的 ℤ_2 級數係數（T3D.2）", ACx.so_z2_series(n))
    odd = [i for i in range(1, n) if i % 2]
    pis = d.value(f"p_i（i = {odd}）", [ACx.p_i(i, n) for i in odd])
    d.say(f"P3D.1：SO({n}) 的胞腔 e^I ↔ 容許序列 I = (i_1 > ⋯ > i_m)（{{1..{n - 1}}} 的子集），維數 Σ i_k：共 2^{n - 1} = {2 ** (n - 1)} 個")
    d.say(f"T3D.2：H^*(SO(n); ℤ_2) = ⊗_{{i 奇}} ℤ_2[β_i]/(β_i^{{p_i}})，p_i = 使 i·p_i ≥ n 的最小 2 的冪：{dict(zip(odd, pis))}")
    d.say(f"級數 ∏_{{i 奇}} (1 + t^i + ⋯ + t^{{i(p_i−1)}}) = ∏_{{i<n}} (1 + t^i)（胞腔數）；最高次 = dim SO({n}) = {ACx.so_dim(n)}")
    d.check("T3D.2 的級數 ＝ 胞腔數 ∏(1 + t^i)（ACx 兩種），n = " + str(list(ns)), [ACx.so_z2_series(k) for k in ns], [ACx.cell_series(k) for k in ns])
    byd = [0] * (ACx.so_dim(n) + 1)
    for I in cells:
        byd[sum(I)] += 1
    d.check("第二種算法：本檔的多項式連乘 ∏(1 + t^i)、逐個胞腔依維數計數、p_i 的定義直接找",
            [_poly_prod([[1] + [0] * (i - 1) + [1] for i in range(1, n)]), byd, [_pi_own(i, n) for i in odd]], [ser, ser, pis])
    rho = ACx.rho_star_rank(n)
    d.check(f"ρ* 單射：基的像在 ℤ_2[α_1..α_{{n−1}}]/(α_j^{{j+1}}) 裡的秩 ＝ 2^{{n−1}}", [rho["rank"], rho["basis"], rho["cells"]], [2 ** (n - 1)] * 3)

    @d.plot(size=(6.6, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for t, k in enumerate(ns):
            s = ACx.so_z2_series(k)
            ax.plot(range(len(s)), s, "o-", ms=3, color=PALETTE[t], label=f"SO({k})")
        ax.set_xlabel("維數")
        ax.set_ylabel(r"$\dim H^k(SO(n);\mathbb{Z}_2)$")
        ax.legend()
        ax.set_title(r"$\prod_{i<n}(1+t^i)$ 的係數（對稱：Poincaré 對偶）", fontsize=9)


@demo("3.D", "P3D.3：H_*(SO(n); ℤ)，n ≤ 8——只有 ℤ 與 ℤ_2，自由部分是 Λ", pages="pp. 299–301（P3D.3）")
def so_integral_homology(d, nmax=8, show=5):
    ns = list(range(2, nmax + 1))
    R = {n: ACx.so_homology(n) for n in ns}
    H5 = d.value(f"H_*(SO({show}))", R[show]["formula"])
    d.value(f"SO({show}) 自由部分的度數", ACx.so_free_degs(show))
    d.say("P3D.3：de^i = 2e^{i−1}（i 偶）、0（i 奇），乘積照 Leibniz 帶號；C_*(SO(2k+1)) ≅ C²⊗C⁴⊗⋯⊗C^{2k}（每塊 e⁰, e^{2i−1}, e^{2i}, e^{2i}e^{2i−1}）")
    d.say(f"SO({show})：H_* = {_gs(H5)}；去掉 ℤ_2 之後像 S³ × S⁷（Λ[a_3, a_7]）")
    d.check(f"P3D.3 的公式直接寫 ∂ ＝ 張量積 C²⊗C⁴⊗⋯（n = 2..{nmax}）", [_P(R[n]["formula"]) for n in ns], [_P(R[n]["tensor"]) for n in ns])
    free = [[ACo.primary(G)[0] for G in R[n]["formula"]] for n in ns]
    d.check("第二種算法：自由部分的秩 ＝ Λ 的級數（ASt.ext_series）＝ 本檔 ∏(1 + t^d)，d = 3, 7, …（偶數 n 再加 n−1）",
            [free, free], [[ACx.so_free_series(n) for n in ns], [_poly_prod([[1] + [0] * (g - 1) + [1] for g in _so_free_own(n)], ACx.so_dim(n)) for n in ns]])
    d.check("UCT 數 ℤ_2 總維數 ＝ 2^{n−1}（胞腔數）；χ = 0；SO(3) = ℝP³、SO(4) ≅ ℝP³×S³（本檔 Künneth）",
            [[_mod2_total(R[n]["formula"]) for n in ns], [sum((-1) ** k * f for k, f in enumerate(fr)) for fr in free],
             _P(R[3]["formula"]), _P(R[4]["formula"])],
            [[2 ** (n - 1) for n in ns], [0] * len(ns), _P(AH.cw_rp(3).groups()), _P(_kunneth_h(AH.cw_rp(3).groups(), AH.cw_sphere(3).groups()))])

    @d.plot(size=(7.2, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"SO({show})"], [str(k) for k in range(len(H5))], [[_gt(G) for G in H5]], fs=8)
        ax.set_title(f"$H_k(SO({show});\\mathbb{{Z}})$，$k=0..{len(H5) - 1}$", fontsize=9)


@demo("3.D", "Stiefel 流形 V_{n,2}：胞腔 vs 單位切叢的 Gysin", pages="pp. 301–302")
def stiefel_homology(d, n=5, ns=(3, 4, 5, 6, 7)):
    H = d.value(f"H_*(V_{{{n},2}})", ACx.stiefel_homology(n, 2))
    Hc = d.value(f"H^*(V_{{{n},2}})（胞腔上鏈）", ACo.cohomology(ACx.so_chain_complex(n, n - 2)))
    gy = d.value(f"H^*(V_{{{n},2}})（S^{n - 1} 的單位切叢，Gysin）", ASt.unit_tangent(n - 1)["gysin"])
    d.say(f"V_{{n,k}} = SO(n)/SO(n−k)：胞腔是 i_m ≥ n−k 的容許序列；V_{{{n},2}} 的胞腔 e⁰, e^{n - 2}, e^{n - 1}, e^{{{n - 1},{n - 2}}}")
    d.say(f"n 奇：H_{{n−2}} = ℤ_2（d e^{{n−1}} = 2e^{{n−2}}）；n 偶：ℤ 與 ℤ（d = 0）。V_{{{n},2}}：H_* = {_gs(H)}")
    d.check(f"P3D.3 型公式的胞腔同調 ＝ 本檔的手算（n = {list(ns)}）", [_P(ACx.stiefel_homology(k, 2)) for k in ns], [_P(_stiefel_formula(k)) for k in ns])
    d.check("第二種算法：Gysin 序列（ASt.unit_tangent，Euler 類 = χ(S^{n−1})）＝ 胞腔上同調；UCT 也一樣", [_P(gy), _P(ACo.uct(ACx.so_chain_complex(n, n - 2)))], [_P(Hc), _P(Hc)])

    @d.plot(size=(6.8, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        rows = [f"V({k},2)" for k in ns]
        top = 2 * max(ns) - 3
        cells = [[_gt(G) if j < len(ACx.stiefel_homology(k, 2)) else "" for j, G in enumerate(ACx.stiefel_homology(k, 2) + [O] * (top + 1))][:top + 1] for k in ns]
        _table(ax, rows, [str(j) for j in range(top + 1)], cells, fs=7)
        ax.set_title(r"$H_j(V_{n,2};\mathbb{Z})$：$n$ 奇有 $\mathbb{Z}_2$，$n$ 偶是兩個 $\mathbb{Z}$", fontsize=9)


@demo("3.D", "SO(3) ≈ ℝP³：繞 x 轉 |x|π；兩面鏡子 ρ(v) 轉 2θ", pages="pp. 293–295")
def rotation_ball(d, x=(0.8, 0.45, 0.4), thetas=(30, 45)):
    x = np.array(x, float)
    R = ACx.rotation_from_vector(x)
    r = np.linalg.norm(x)
    d.value("φ(x)", np.round(R, 6))
    d.value("|x|、轉角 |x|π（度）", (round(r, 6), round(180 * r, 4)))
    ang = d.value("ρ(v) 的旋轉角（v 與 e_1 夾 θ）", [round(ACx.rotation_angle(ACx.rho_v(np.array([math.cos(math.radians(t)), math.sin(math.radians(t)), 0.0]))), 9) for t in thetas])
    u = x / r
    d.say("φ：D³ → SO(3)，x ↦ 繞軸 x 轉 |x|π；|x| = 1 時 φ(x) = φ(−x)（轉 π 與轉 −π 相同）⇒ SO(3) ≈ D³/對蹠 = ℝP³")
    d.say(f"ρ(v) = r(v)r(e_1)（r = 對 v^⊥ 的鏡射）：兩面鏡子夾 θ ⇒ 旋轉 2θ：θ = {list(thetas)}° ⇒ {ang}°（P^{{n−1}} ↪ SO(n)）")
    d.check_true("φ(x) ∈ SO(3)（RᵀR = I、det = 1）、R x = x、tr R = 1 + 2cos(|x|π)；邊界上 φ(u) = φ(−u)",
                 np.allclose(R.T @ R, np.eye(3)) and abs(np.linalg.det(R) - 1) < 1e-9 and np.allclose(R @ x, x)
                 and abs(np.trace(R) - 1 - 2 * math.cos(r * math.pi)) < 1e-9 and np.allclose(ACx.rotation_from_vector(u), ACx.rotation_from_vector(-u)))
    q = np.concatenate([[math.cos(r * math.pi / 2)], math.sin(r * math.pi / 2) * u])
    d.check_true("第二種算法：本檔的 Rodrigues 公式、四元數 q = (cos(θ/2), sin(θ/2)u) 的共軛作用都得到同一個 φ(x)",
                 np.allclose(_rodrigues(u, r * math.pi), R) and np.allclose(_quat_rot(q), R))
    vs = [np.array([math.cos(math.radians(t)), math.sin(math.radians(t)), 0.0]) for t in thetas]
    e1 = np.array([1.0, 0, 0])
    d.check_true("第二種算法：ρ(v) ＝ 本檔的兩個 Householder 鏡射之積；轉角 = 2θ；經線角度加倍（p. 295）",
                 all(np.allclose(ACx.rho_v(v), _householder(v) @ _householder(e1)) for v in vs)
                 and np.allclose(ang, [2 * t for t in thetas]) and all(abs(ACx.meridian_double(math.radians(t)) - 2 * math.radians(t)) < 1e-9 for t in (30, 60)))

    @d.plot(size=(7.0, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        th = np.linspace(0, TAU, 200)
        ax.plot(np.cos(th), np.sin(th), color="0.4")
        ax.annotate("", (x[0], x[1]), (0, 0), arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=2))
        ax.plot([u[0], -u[0]], [u[1], -u[1]], "o", color="#d62728", ms=8)
        ax.plot([u[0], -u[0]], [u[1], -u[1]], "--", color="#d62728", lw=1)
        ax.text(x[0], x[1] + 0.12, "$x$", ha="center")
        ax.text(u[0] + 0.08, u[1] + 0.1, "$u$", color="#d62728")
        ax.text(-u[0] - 0.15, -u[1] - 0.15, "$-u$", color="#d62728")
        ax.set_aspect("equal")
        ax.set_xlim(-1.4, 1.4)
        ax.set_ylim(-1.4, 1.4)
        ax.set_title("球 $D^3$（投影到 xy）：邊界的對蹠點黏起來", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ts = np.linspace(0, 180, 37)
        ax.plot(ts, [ACx.rotation_angle(ACx.rho_v(np.array([math.cos(math.radians(t)), math.sin(math.radians(t)), 0.0]))) for t in ts], "o", ms=3, label=r"$\rho(v)$ 的轉角")
        ax.plot(ts, np.minimum(2 * ts, 360 - 2 * ts), color="#d62728", lw=1, label=r"$2\theta$（取 $\leq 180°$）")
        ax.set_xlabel(r"$v$ 與 $e_1$ 的夾角 $\theta$（度）")
        ax.legend()
        ax.set_title("兩次鏡射 = 旋轉 $2\\theta$", fontsize=9)


@demo("3.D", "（書外）皮帶把戲：2π 迴圈提升到 S³ 不閉合、4π 閉合", pages="p. 302（3.D 習題 2 的圖像；書外）")
def belt_trick(d, ks=(1, 2, 3, 4), N=200):
    ends = d.value("2πk 迴圈在 S³ 上的提升終點（k = " + str(list(ks)) + "）", [np.round(ACx.belt_lift(k, N), 9) for k in ks])
    H1 = d.value("H_1(SO(3))（P3D.3 的胞腔）", ACx.so_homology(3)["formula"][1])
    d.say("S³（單位四元數）→ SO(3)，q ↦ (v ↦ q v q̄) 是 2 對 1 的覆疊；繞 z 軸轉 2πk 的迴圈提升成 q(t) = (cos πkt, 0, 0, sin πkt)")
    d.say("k = 1：從 1 走到 −1，不閉合 ⇒ 不零倫；k = 2：回到 1 ⇒ 4π 迴圈零倫（皮帶轉兩圈可以解開）⇒ π_1 SO(3) = ℤ_2")
    d.check("終點 = (−1)^k", [list(e) for e in ends], [[(-1) ** k, 0, 0, 0] for k in ks])
    ts = np.linspace(0, 1, 11)
    ok = all(np.allclose(_quat_rot([math.cos(math.pi * k * t), 0, 0, math.sin(math.pi * k * t)]), _rodrigues([0, 0, 1], TAU * k * t)) for k in ks for t in ts)
    d.check_true("第二種算法：提升路徑經 q ↦ 共軛作用（本檔展開公式）＝ 繞 z 軸轉 2πkt（本檔 Rodrigues），逐點", ok)
    d.check("胞腔結構：H_1(SO(3)) = ℤ_2 ＝ H_1(ℝP³)（π_1 交換 ⇒ = π_1）", _P([H1, AH.cw_rp(3).groups()[1]]), _P([Z2, Z2]))

    @d.plot(size=(6.6, 3.0))
    def _(fig):
        t = np.linspace(0, 1, N)
        for j, k in enumerate(ks[:2]):
            ax = fig.add_subplot(1, 2, j + 1)
            ax.plot(t, np.cos(np.pi * k * t), label="實部 $w$")
            ax.plot(t, np.sin(np.pi * k * t), label="$z$ 分量")
            ax.axhline(0, color="0.6", lw=0.8)
            ax.set_xlabel("$t$")
            ax.legend()
            ax.set_title(f"轉 {2 * k}π：終點 $w = {(-1) ** k}$", fontsize=9)


# =============================================================================
# 3.EB Bockstein Homomorphisms（書上 3.E；鍵 3.EB：3.E 已是習題）
# =============================================================================
_BOCK_SPACES = {"RP3": ("ℝP³", lambda: AH.cw_rp(3)), "L4": ("L_4 = S³/ℤ_4", lambda: AH.cw_lens(4, 2)), "RP4": ("ℝP⁴", lambda: AH.cw_rp(4)),
                "RP2xRP2": ("ℝP²×ℝP²", lambda: AH.cw_rp(2).tensor(AH.cw_rp(2))), "M4": ("M(ℤ_4, 2)", lambda: AH.cw_moore(4, 2))}


@demo("3.EB", "上鏈的 Bockstein：提升 φ̃、δφ̃ = pη ⇒ β[φ] = [η]；β 的秩與 BH", pages="pp. 303–305（C3E.4）")
def bockstein_cochains(d, names=("RP3", "L4", "RP4", "RP2xRP2"), p=2):
    B, M, Fp, free = {}, {}, {}, {}
    for nm in names:
        C = _BOCK_SPACES[nm][1]()
        B[nm] = ACx.bockstein_ranks(C, p)
        Hz = ACo.cohomology(C)
        M[nm] = ACx.bh_minimal(Hz, p)
        Fp[nm] = ACo.cohomology_Fp(C, p)
        free[nm] = [ACo.primary(G)[0] for G in Hz]
        d.value(f"{_BOCK_SPACES[nm][0]}：dim、rank β、BH", (B[nm]["dims"], B[nm]["rank"], B[nm]["bh"]))
    d.say(f"0 → ℤ_{p} →×{p} ℤ_{{{p * p}}} → ℤ_{p} → 0 的連接映射 β：上閉鏈 φ（mod {p}）提升成整數 φ̃，δφ̃ = {p}η，β[φ] = [η mod {p}]；β² = 0")
    d.say("BH^n = Ker β / Im β；C3E.4：H^*(; ℤ) 的撓都是 p 階 ⟺ BH^n 的維數 ＝ H^n(; ℤ) 的秩")
    d.say("ℝP³ 與 L_4 的 mod 2 維數都是 (1, 1, 1, 1)：ℝP³ 的 β₁ 秩 1、BH = (1, 0, 0, 1)；L_4 的 β 全 0、BH = (1, 1, 1, 1) ⇒ L_4 一定有 4 階元素")
    d.check("上鏈提升（ACx.bockstein_ranks）＝ P3E.3 的逐塊規則（由 ℤ 上同調）：rank β 與 BH", [[B[nm]["rank"], B[nm]["bh"]] for nm in names], [[M[nm]["rank"], M[nm]["bh"]] for nm in names])
    d.check("第二種算法：dim H^n(; ℤ_p) ＝ ACo.cohomology_Fp；BH^n = dim − rank β_n − rank β_{n−1}（定義）",
            [[B[nm]["dims"], B[nm]["bh"]] for nm in names],
            [[Fp[nm], [B[nm]["dims"][k] - B[nm]["rank"][k] - (B[nm]["rank"][k - 1] if k else 0) for k in range(len(Fp[nm]))]] for nm in names])
    d.check("C3E.4：BH ＝ ℤ 上同調的秩 ⟺ 撓都是 p 階（L_4 不是）", [B[nm]["bh"] == free[nm] for nm in names],
            [all(q == p for G in ACo.cohomology(_BOCK_SPACES[nm][1]()) for q in ACo.primary(G)[1] if q % p == 0) for nm in names])

    @d.plot(size=(7.0, 3.2))
    def _(fig):
        for t, nm in enumerate(names[:2]):
            ax = fig.add_subplot(1, 2, t + 1)
            k = len(B[nm]["dims"])
            _bars(ax, [str(j) for j in range(k)], [B[nm]["dims"], B[nm]["rank"], B[nm]["bh"]], ["$\\dim H^n(\\,;\\mathbb{Z}_2)$", "rank $\\beta_n$", "$\\dim BH^n$"])
            ax.set_title(_BOCK_SPACES[nm][0].replace("ℝP", "RP").replace("ℤ", "Z"), fontsize=9)
            ax.set_xlabel("$n$")


@demo("3.EB", "E3E.2：透鏡空間的環 ℤ_m[x, y] 的截斷；β(x y^k) = y^{k+1}、x² = (m/2)y", pages="pp. 304–305（E3E.2）")
def lens_bockstein_ring(d, m=3, n=2, ms=(2, 3, 4, 6)):
    R = ACx.lens_ring(m, n)
    d.value(f"H^*(S^{2 * n + 1}/ℤ_{m}; ℤ_{m}) 的基 x^ε y^k", R["basis"])
    rk = d.value("β 的秩（度數 0..%d，環模型）" % (2 * n + 1), R["ring_rank"])
    x2 = d.value(f"x² = c·y 的 c，m = {list(ms)}", [ACx.lens_ring(k, n)["x2"] for k in ms])
    d.say(f"L = S^{2 * n + 1}/ℤ_{m}：每維一個胞腔，H^k(L; ℤ_{m}) = ℤ_{m}；x ∈ H¹、y = βx ∈ H²，基 x^ε y^k")
    d.say("β 是導子：β(ab) = β(a)b + (−1)^{|a|} aβ(b) ⇒ β(y^k) = 0、β(x y^k) = y^{k+1}；m 偶時 x² = (m/2)y，m 奇時 x² = 0")
    cells = ACx.bockstein_ranks(AH.cw_lens(m, n + 1), m)["rank"]
    d.check_true("導子公式在整個環上成立（ACx.lens_ring，m = %s）" % list(ms), all(ACx.lens_ring(k, n)["derivation"] for k in ms))
    d.check("第二種算法：上鏈提升的 β（胞腔 L 的上鏈，m 是質數）＝ 環模型的 β 的秩", cells, rk)
    d.check("x² 的係數 ＝ ACo.moore_square(m)（2-骨架 S¹ ∪_m e² 上直接算杯積）＝ m/2 或 0", [x2, [ACo.moore_square(k)["value"] for k in ms]],
            [[k // 2 if k % 2 == 0 else 0 for k in ms]] * 2)

    @d.plot(size=(6.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for (e, k) in R["basis"]:
            deg = e + 2 * k
            ax.plot(deg, 0, "o", ms=20, color="#1f77b4" if e else "#2ca02c", alpha=0.85)
            ax.text(deg, 0, ("$x$" if e else "") + (f"$y^{k}$" if k > 1 else "$y$" if k == 1 else ("" if e else "1")), ha="center", va="center", color="white", fontsize=8)
            if e and deg + 1 <= 2 * n + 1:
                ax.annotate("", (deg + 0.75, 0), (deg + 0.25, 0), arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.6))
                ax.text(deg + 0.5, 0.12, r"$\beta$", ha="center", color="#d62728")
        ax.set_xlim(-0.6, 2 * n + 1.6)
        ax.set_ylim(-0.5, 0.5)
        ax.set_yticks([])
        ax.set_xticks(range(2 * n + 2))
        ax.set_xlabel("度數")
        ax.grid(False)
        ax.set_title(f"$H^*(S^{{{2 * n + 1}}}/\\mathbb{{Z}}_{{{m}}};\\mathbb{{Z}}_{{{m}}})$：$\\beta(xy^k)=y^{{k+1}}$", fontsize=9)


@demo("3.EB", "P3E.3：最小鏈複形 ℤ →×k ℤ 逐塊——ℤ_p 被 β 配對消掉，ℤ_{p^2} 以上留下", pages="p. 305（P3E.3）")
def minimal_blocks(d, ks=(2, 3, 4, 8, 9), ps=(2, 3)):
    T = ACx.p3e3_table(ks, ps)
    d.value("(k, p) ↦ BH 的 (n, n+1)：(上鏈, 規則)", T)
    d.say("每個有限生成的鏈複形（自由）都拆成 ℤ（一維）與 ℤ →×k ℤ 的塊；ℤ_p 係數只看得到 p | k 的塊（H^n、H^{n+1} 各一個 ℤ_p）")
    d.say("v_p(k) = 1：β 是同構 ⇒ BH = 0；v_p(k) ≥ 2：β = 0 ⇒ BH 兩個都留下；這就是 P3E.3 的表")
    d.check("上鏈提升 ＝ 由 ℤ 上同調的規則（ACx 兩種）", [T[(k, p)][0] for k in ks for p in ps], [T[(k, p)][1] for k in ks for p in ps])
    own = [_block_rule(k, p) for k in ks for p in ps]
    got = []
    for k in ks:
        for p in ps:
            Bk = ACx.bockstein_ranks(ACx.minimal_block(k), p)
            got.append((tuple(Bk["dims"][1:3]), Bk["rank"][1], tuple(Bk["bh"][1:3])))
    d.check("第二種算法：本檔的 v_p(k) 規則（mod p 維數、β 的秩、BH）＝ 上鏈的結果", got, own)

    @d.plot(size=(5.6, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        cells = [[f"{T[(k, p)][0]}" + ("  β≅" if _block_rule(k, p)[1] else "") for p in ps] for k in ks]
        _table(ax, [f"k = {k}" for k in ks], [f"p = {p}" for p in ps], cells, colw=[0.8, 1.4, 1.4])
        ax.set_title(r"$\mathbb{Z}\overset{\times k}{\longrightarrow}\mathbb{Z}$ 的 $BH$ 維數 $(n, n+1)$", fontsize=9)


@demo("3.EB", "E3E.5：ℝP^∞×ℝP^∞——ℤ_2[x, y] 上 β 的格子，拼回 H^*(; ℤ)", pages="pp. 306–307（E3E.5）")
def rp_inf_square(d, N=8):
    R = ACx.rp_square_beta(N)
    H = d.value(f"H^n(ℝP^∞×ℝP^∞; ℤ)，n = 0..{N}", R["H"])
    d.value("Im β 的維數", R["im"])
    d.value("β(xy)、β(x²y)", (R["beta_xy"], R["beta_x2y"]))
    d.say("H^*(; ℤ_2) = ℤ_2[x, y]，β x = x²、β y = y²，β 是導子：β(x^a y^b) = a x^{a+1}y^b + b x^a y^{b+1}")
    d.say("每個 2×2 方塊（a, b 的奇偶）上 Ker β = Im β ⇒ BH 只剩 1（n = 0）⇒ 撓都是 2 階，H^n(; ℤ) = ℤ_2^{dim Im β_{n−1}}（C3E.4）")
    d.check("Im β 的維數（矩陣秩）＝ 公式；Ker = Im（n ≥ 1）；H^n 的 ℤ_2 個數 ＝ dim Im β_{n−1}",
            [R["im"], R["ker_eq_im"], [len(ACo.primary(G)[1]) for G in H[1:]], H[0]], [R["im_formula"], True, R["im"][1:], ZG])
    d.check("第二種算法：胞腔乘積 ℝP^{N+1}×ℝP^{N+1} 的上同調（ACx.rp2_integral：ACo.cohomology）", _P(ACx.rp2_integral(N)), _P(H))
    HX = AH.cw_rp(N + 1).groups()
    HP = _kunneth_h(HX, HX)
    uct = [ACo.canon(ACo.gsum(_hom_rule(HP[k]), _ext_rule(HP[k - 1]) if k else O)) for k in range(N + 1)]
    d.check("第二種算法：本檔的 Künneth（同調）＋ 本檔的 Hom／Ext 規則（UCT）", _P(uct), _P(H))
    d.check_true("關係 ν² + λ²μ + λμ² ≡ 0（ACx）", R["nu_relation_zero"])

    @d.plot(size=(4.8, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        K = 6
        L = ACx.lattice_beta_edges(K)
        for (a, b), (c, e) in L["edges"]:
            ax.plot([a, c], [b, e], color="#1f77b4", lw=1.6)
        mk = {"oo": ("o", "k", "k"), "mixed": ("D", "#ff7f0e", "#ff7f0e"), "ee": ("o", "white", "k")}
        for (a, b), kind in L["kinds"].items():
            m_, fc, ec = mk[kind]
            ax.plot(a, b, m_, ms=7, mfc=fc, mec=ec)
        ax.set_xlabel("$x$ 的次數 $a$")
        ax.set_ylabel("$y$ 的次數 $b$")
        ax.set_aspect("equal")
        ax.set_title(r"$x^ay^b$ 與 $\beta$ 的線段（p. 306）：每塊 Ker = Im", fontsize=9)


@demo("3.EB", "E3E.7：SO(5) 的 BH、H^*(; ℤ)；y² = x³ ≠ 0，與 ℝP⁷×S³ 群同、環不同", pages="pp. 308–310（E3E.7）")
def so_bockstein(d, n=5):
    R = ACx.so_bockstein(n)
    H = d.value(f"H^i(SO({n}); ℤ)", R["H_Z"])
    d.value(f"SO({n})：dim、rank β、BH", (R["dim"], R["rank"], R["bh"]))
    d.say(f"H^*(SO({n}); ℤ_2) = ⊗ ℤ_2[β_i]/(β_i^{{p_i}})，β β_{{2k−1}} = β_{{2k}}（Sq¹）；BH 的維數 ＝ 自由部分的秩 ⇒ 撓都是 2 階")
    d.say(f"H^i(SO({n}); ℤ) 的撓 = ℤ_2^{{rank β_{{i−1}}}}：{_gs(H)}")
    d.check("由 β 的秩預測的 H^*(; ℤ) ＝ ACx 的整數上同調；BH ＝ 自由部分的秩；β² = 0",
            [_P(R["H_pred"]), R["bh"], R["beta_sq_zero"]], [_P(H), R["free"], True])
    d.check("第二種算法：3.D 的胞腔鏈複形（P3D.3）的 Smith ＋ UCT（ACo.uct）", _P(ACo.uct(ACx.so_chain_complex(n))), _P(H))
    if n == 5:
        G = ACx.so5_generators()
        d.value("ρ(y²)、ρ(x³)、β(β_1β_3)", (G["y2"], G["x3"], G["beta_b1b3"]))
        P = AH.cw_rp(7).tensor(AH.cw_sphere(3))
        # 本檔的 ℤ_2[a]/(a⁸) ⊗ Λ[s] 模型：3 維的 Ker β 只有 s，s² = 0
        mono = [(i, e) for i in range(8) for e in (0, 1)]
        deg3 = [mm_ for mm_ in mono if mm_[0] + 3 * mm_[1] == 3]
        beta = {mm_: ({(mm_[0] + 1, mm_[1])} if mm_[0] % 2 and mm_[0] + 1 < 8 else set()) for mm_ in deg3}

        def _xor(sets):
            out = set()
            for s_ in sets:
                out ^= s_
            return out

        kers = [S for r_ in range(1, len(deg3) + 1) for S in itertools.combinations(deg3, r_) if not _xor(beta[x] for x in S)]
        sq_zero = all(not _xor({(2 * x[0], 0)} if x[1] == 0 and 2 * x[0] < 8 else set() for x in S) for S in kers)   # 特徵 2：交叉項抵消
        d.check_true("y² = x³ ≠ 0（ρ(y²) = β_1⁶ = ρ(x³)）；ℝP⁷×S³ 的 H^*(; ℤ) 與 SO(5) 相同（胞腔乘積），"
                     "但它的 3 維整數類約化成 s、s² = 0（本檔的 ℤ_2[a]/(a⁸)⊗Λ[s] 模型）",
                     G["y2_eq_x3"] and G["y2_nonzero"] and _P(ACo.cohomology(P)) == _P(H) and len(kers) == 1 and kers[0] == ((0, 1),) and sq_zero)

    @d.plot(size=(6.8, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(i) for i in range(len(R["dim"]))], [R["dim"], R["rank"], R["bh"]], ["$\\dim H^i(\\,;\\mathbb{Z}_2)$", "rank $\\beta_i$", "$\\dim BH^i$"])
        ax.set_xlabel("$i$")
        ax.set_title(f"$SO({n})$：$BH$ ＝ 自由部分（{', '.join(str(i) for i, b in enumerate(R['bh']) if b)} 維）", fontsize=9)


# =============================================================================
# 3.F Limits and Ext
# =============================================================================
@demo("3.F", "正向極限：ℤ →×2 ℤ →×2 ⋯ = ℤ[1/2]；度數 p 的望遠鏡", pages="pp. 311–313")
def direct_limits(d, maps=(2, 2, 2), p=2, N=3):
    a = d.value("3 ∈ G_2、6 ∈ G_3 的值（ℤ →×2 ℤ →×2 ⋯）", (ACx.direct_limit_rep(list(maps), 2, 3), ACx.direct_limit_rep(list(maps), 3, 6)))
    q = d.value("×2, ×3, ×4：1 ∈ G_3 的值", ACx.direct_limit_rep([2, 3, 4], 3, 1))
    d.value("ℤ_{2^∞} 的元素例：1/2 + 3/4 mod 1", (Fraction(1, 2) + Fraction(3, 4)) % 1)
    TH = ACx.telescope_h(p, N, 2)
    coords = d.value(f"度數 {p} 的 S² 望遠鏡（N = {N}）：e²_i 的類（倍數 × e²_N）", TH["coords"])
    d.say("lim→ G_i：元素 = 某個 G_i 的元素，往下傳到相等就算相等；G_i ↔ (1/∏_{j<i} a_j)ℤ ⊂ ℚ")
    d.say(f"3 ∈ G_2 與 6 ∈ G_3 都是 {a[0]}（同一個元素）；×2, ×3, ×4, … 得 ℚ；望遠鏡把正向極限變成空間：H_2 = ℤ[1/{p}]，M(ℤ[1/{p}], 2)")
    d.check("G_i 的元素 g ↦ g/∏_{j<i} a_j（ACx）＝ 本檔直接約分", [a, q], [(Fraction(3, 4), Fraction(3, 4)), Fraction(1, 24)])
    T = ACx.telescope_complex(p, N, 2)
    B = AH.Z(T.d(3))
    own = []
    for i in range(N + 1):
        c = p ** (N - i)
        v = np.zeros(N + 1, dtype=object)
        v[i] += 1
        v[N] -= c
        w = v.copy()
        w[N] = w[N] - 1
        own.append(ACo.in_lattice(B, v) and not ACo.in_lattice(B, w))
    d.check("望遠鏡（ACx：Smith 求座標）：e²_i = p^{N−i}·e²_N ＝ 極限裡的 1/p^i（× p^N）", coords, [ACx.direct_limit_rep([p] * N, i, 1) * p ** N for i in range(N + 1)])
    d.check_true("第二種算法：本檔的格判定 e²_i − p^{N−i}e²_N ∈ Im ∂_3（差 1 就不在）；H_*(T_N) = H_*(S²)",
                 all(own) and _P(T.groups()) == _P([ZG, O, ZG, O]))

    @d.plot(size=(6.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(5):
            for g in range(-2 ** i, 2 ** i + 1):
                x = g / 2 ** i
                if -1 <= x <= 1:
                    ax.plot(x, i, "|", ms=8, color=PALETTE[i])
        ax.set_yticks(range(5))
        ax.set_yticklabels([f"$G_{i}=\\frac{{1}}{{{2 ** i}}}\\mathbb{{Z}}$" for i in range(5)])
        ax.set_xlabel("在 $\\mathbb{Q}$ 裡的位置")
        ax.set_title(r"$\lim_{\rightarrow}(\mathbb{Z}\overset{\times 2}{\longrightarrow}\mathbb{Z}\overset{\times 2}{\longrightarrow}\cdots)=\mathbb{Z}[1/2]$", fontsize=9)


@demo("3.F", "p 進整數：位數、逐位進位、餘數樹（−1 = ⋯2222，1/2 = ⋯1112）", pages="pp. 312–314（E3F.7 之前）")
def padic_arithmetic(d, x=-1, p=3, k=5):
    dx = d.value(f"{x} 的 {p} 進位（低位在前）", ACx.padic_digits(x, p, k))
    h = Fraction(1, 2)
    dh = d.value(f"1/2 的 {p} 進位", ACx.padic_digits(h, p, k))
    res = d.value(f"1/2 mod {p}^j，j = 1..{k}", ACx.padic_residues(h, p, k))
    mul = d.value(f"⋯{''.join(str(c) for c in reversed(dh))} × 2 的逐位 (位, 進位)", ACx.padic_mul_small(dh, 2, p))
    d.say(f"ℤ̂_{p} = lim← ℤ/{p}^j：一個元素 = 一串相容的餘數 = 餘數樹裡往下的一條路 = 位數 b_0 + b_1·{p} + b_2·{p}² + ⋯")
    d.say(f"{x} = ⋯{''.join(str(c) for c in reversed(dx))}（每位都是 {p - 1}）；1/2 = ⋯{''.join(str(c) for c in reversed(dh))}：乘 2 之後每一位都進位，只剩 1")
    d.check("ACx 的位數 ＝ 本檔逐次除以 p（分數用逆元）", [dx, dh, ACx.padic_digits(Fraction(-1, 2), p, k)], [_digits_own(x, p, k), _digits_own(h, p, k), _digits_own(Fraction(-1, 2), p, k)])
    d.check("第二種算法：逐位乘 2 得 1、逐位加 (1/2) + (−1) = −1/2；餘數 = Σ_{i<j} b_i p^i",
            [[c for c, _ in mul], ACx.padic_add(dh, dx, p), res], [_digits_own(1, p, k), _digits_own(Fraction(-1, 2), p, k), [sum(b * p ** i for i, b in enumerate(dh[:j])) for j in range(1, k + 1)]])
    T = ACx.padic_tree(p, 3)
    d.check_true("餘數樹：第 j 層 p^j 個節點，父節點 = mod p^{j−1}", T["sizes"] == [p ** j for j in range(4)] and all(par == (j - 1, r % p ** (j - 1)) for (j, r), par in T["parent"].items()))

    @d.plot(size=(6.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        depth = 3
        pos = {}
        for j in range(depth + 1):
            n_ = p ** j
            for r in range(n_):
                pos[(j, r)] = ((r + 0.5) / n_, -j)
        for (j, r), par in T["parent"].items():
            ax.plot(*zip(pos[par], pos[(j, r)]), color="0.8", lw=0.8)
        path = [(0, 0)] + [(j, res[j - 1]) for j in range(1, depth + 1)]
        ax.plot(*zip(*[pos[q_] for q_ in path]), color="#d62728", lw=2.5, label="1/2 的路")
        for (j, r), (xx, yy) in pos.items():
            ax.text(xx, yy, str(r), ha="center", va="center", fontsize=6 if j == 3 else 8,
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
        ax.axis("off")
        ax.legend(loc="lower right")
        ax.set_title(f"餘數樹（p = {p}）：$\\hat{{\\mathbb{{Z}}}}_{{{p}}}$ 的元素＝一條往下的路", fontsize=9)


@demo("3.F", "lim¹：截斷的 φ（對角 p、下面 −1）的餘核 ℤ_{p^N}；E3F.7 的判準", pages="pp. 313–316（E3F.7、T3F.8）")
def lim_one_truncation(d, p=2, Nmax=6, xs=(5, -1, Fraction(1, 2), Fraction(1, 4)), q=3):
    Ns = list(range(1, Nmax + 1))
    L = {N: ACx.lim1_truncated(p, N) for N in Ns}
    orders = d.value(f"截斷 φ（p = {p}，N = 1..{Nmax}）的餘核階", [int(_order(L[N]["coker"])) for N in Ns])
    isint = d.value(f"E3F.7（p = {q}）：x ∈ ℤ？x = {[str(x) for x in xs]}", [ACx.lim1_is_integer(x, q)["integer_like"] for x in xs])
    d.say("0 → lim← G_i → ∏G_i →δ ∏G_i → lim¹ G_i → 0，δ(g_i) = (g_i − φ(g_{i+1}))；G_i = ℤ、φ = ×p：lim← = 0，lim¹ = ℤ̂_p/ℤ")
    d.say(f"截斷到 N 項：矩陣對角 {p}、下面 −1，餘核 ℤ_{{{p}^N}}（階 {orders}）——極限就是 ℤ̂_{p}；x ∈ ℤ̂_p 在餘核裡是 0 ⟺ x ∈ ℤ")
    d.check("Smith（AH）＝ 行列式（Bareiss）＝ sympy 的不變因子 ＝ p^N", [[int(_order(L[N]["coker"])), L[N]["det"], int(L[N]["sympy"][-1])] for N in Ns], [[p ** N] * 3 for N in Ns])
    own = []
    for N in Ns:
        M = np.zeros((N, N), dtype=object)
        for i in range(N):
            M[i, i] = p
            if i + 1 < N:
                M[i + 1, i] = -1
        S = AH.smith(AH.Z(M))
        own.append([int(x) for x in S.diag])
    d.check("第二種算法：本檔自己寫矩陣再做 Smith：不變因子 (1, …, 1, p^N)", own, [[1] * (N - 1) + [p ** N] for N in Ns])
    d.check("E3F.7 的判準（尾端位數全 0 或全 p−1）＝ x 真的是整數；Mittag-Leffler：×p 的鏈指數 p^k（不穩定）、滿射的鏈指數 1",
            [isint, ACx.mittag_leffler("times_p", 5, p)["index"], ACx.mittag_leffler("surjective", 5, p)["stable"]],
            [[Fraction(x).denominator == 1 for x in xs], [p ** k for k in range(5)], True])

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        N = 4
        M = [[p if i == j else -1 if i == j + 1 else 0 for j in range(N)] for i in range(N)]
        _heat(ax, M, title=f"截斷的 $\\varphi$（$p={p}$，$N={N}$）")
        ax = fig.add_subplot(1, 2, 2)
        ax.semilogy(Ns, orders, "o-")
        ax.set_xlabel("$N$")
        ax.set_title(f"餘核的階 $= {p}^N$", fontsize=9)


@demo("3.F", "P3F.11：0 → ℤ →×n ℤ → ℤ_n → 0 的兩條 Hom–Ext 六項序列", pages="pp. 317–319（P3F.11）")
def hom_ext_sequences(d, m=4, n=6, M=12):
    R = ACx.hom_ext_six(m, n)
    d.value(f"第一條（G = ℤ_{m}：Hom(G, ·)、Ext(G, ·)）", R["seq1"])
    d.value(f"第二條（Hom(·, G)、Ext(·, G)）", R["seq2"])
    G = (0, (m,))
    own1 = [O, O, _hom_rule(G, n), _ext_rule(G, 0), _ext_rule(G, 0), _ext_rule(G, n)]
    own2 = [_hom_rule((0, (n,)), m), _hom_rule(ZG, m), _hom_rule(ZG, m), _ext_rule((0, (n,)), m), _ext_rule(ZG, m), _ext_rule(ZG, m)]
    k, c = _ker_coker_brute(n, m)
    d.say(f"(1) 0 → Hom(G, ℤ) → Hom(G, ℤ) → Hom(G, ℤ_{n}) → Ext(G, ℤ) →×{n} Ext(G, ℤ) → Ext(G, ℤ_{n}) → 0：{_gs(R['seq1'])}")
    d.say(f"(2) 0 → Hom(ℤ_{n}, G) → Hom(ℤ, G) →×{n} Hom(ℤ, G) → Ext(ℤ_{n}, G) → Ext(ℤ, G) = 0：{_gs(R['seq2'])}")
    d.say(f"×{n}：ℤ_{m} → ℤ_{m} 的核 {k} 階、餘核 {c} 階 = gcd({m}, {n})")
    d.check("ACo 的 Hom／Ext ＝ 本檔的 gcd 規則（_hom_rule、_ext_rule）", [_P(R["seq1"]), _P(R["seq2"])], [_P(own1), _P(own2)])
    d.check("第二種算法：×n 的核、餘核（逐個元素窮舉）＝ 序列裡 Hom(G, ℤ_n)、Ext(G, ℤ_n)、Hom(ℤ_n, G)、Ext(ℤ_n, G) 的階",
            [k, c, k, c], [int(_order(R["seq1"][2])), int(_order(R["seq1"][5])), int(_order(R["seq2"][0])), int(_order(R["seq2"][3]))])
    allok = all(ACx.hom_ext_six(a, b)["exact"] and AHt.les_check([O] + ACx.hom_ext_six(a, b)["seq1"] + [O])["ok"]
                and AHt.les_check([O] + ACx.hom_ext_six(a, b)["seq2"] + [O])["ok"] for a in range(2, M + 1) for b in range(2, M + 1))
    d.check_true(f"m, n ≤ {M} 全部正合（ACx 的核／餘核判定 ＋ AHt.les_check 的階交錯積）", allok)

    @d.plot(size=(7.2, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.axis("off")
        for row, seq in enumerate((R["seq1"], R["seq2"])):
            items = ["0"] + [_gt(G_) for G_ in seq] + ["0"]
            for j, s in enumerate(items):
                ax.text(j, -row, s, ha="center", va="center", fontsize=10)
                if j < len(items) - 1:
                    ax.annotate("", (j + 0.7, -row), (j + 0.3, -row), arrowprops=dict(arrowstyle="->", color="0.4"))
        ax.set_xlim(-0.5, 7.5)
        ax.set_ylim(-1.6, 0.6)
        ax.set_title(f"P3F.11（$m={m}$，$n={n}$）：上＝第一條、下＝第二條", fontsize=9)


# =============================================================================
# 3.G Transfer Homomorphisms
# =============================================================================
@demo("3.G", "轉移：π_♯τ = m ⇒ τ*π* = m（Sⁿ → ℝPⁿ、S³ → L_3）", pages="pp. 321–322")
def transfer_covers(d, m=2, top=3, ms=(2, 3)):
    R = {k: ACx.transfer(k, top) for k in ms}
    d.value(f"S^{top} → S^{top}/ℤ_m：(π*, τ*, τ*π*) 在 H^{top} 上", {k: (R[k]["pi_star"], R[k]["tau_star"], R[k]["tau_star_pi_star"]) for k in ms})
    d.value("S² → ℝP²：π* 在 H² 上的值", ACx.transfer(2, 2)["pi_star"])
    d.say("m 葉覆疊 π：X̃ → X：τ(σ) = σ 的 m 個提升之和，是鏈映射；π_♯τ = m ⇒ τ*π* = ×m ⇒ π* 的核是 m-撓")
    d.say(f"S^{top} → ℝP^{top}：H^{top} 上 π* = ×2（度數 2）、τ* = ×1；S² → ℝP²：H²(ℝP²) = ℤ_2 是撓，π* = 0（落在核裡）")
    d.check_true("π_♯、τ 是鏈映射，π_♯τ = m，τ*π* = m（ACx，m = %s）" % list(ms),
                 all(R[k]["chain_maps"] and R[k]["pi_tau"] and R[k]["tau_star_pi_star"] == k for k in ms))
    own = []
    for k in ms:
        Ct = ACx.cyclic_cover(k, top)
        f = _kernel_vec(Ct.d(top))[0]                       # 覆疊的基本閉鏈（ℤ[ℤ_m] 的 N）
        piv = next(j for j, x in enumerate(f) if x)
        psi = [0] * k
        psi[piv] = 1 if f[piv] > 0 else -1                   # ψ(f) = 1 的上閉鏈
        own.append((abs(int(sum(f))), abs(sum(psi))))       # π*φ = (1,…,1)：在 f 上的值；τ*ψ(e) = ψ(Σ 提升)
    d.check("第二種算法：上同調的值（本檔：覆疊頂維 ∂ 的整數核 f，π*φ(f) = Σf_j、τ*ψ(e) = ψ(Σ 提升)）", own, [(R[k]["pi_star"], R[k]["tau_star"]) for k in ms])
    d.check("覆疊與底空間的上同調（ACx 的等變胞腔）＝ S^n、透鏡空間的胞腔上同調（ACo.cohomology）", [_P(R[k]["H_cover"]) + _P(R[k]["H_base"]) for k in ms],
            [_P(ACo.cohomology(AH.cw_sphere(top))) + _P(ACo.cohomology(AH.cw_lens(k, (top + 1) // 2))) for k in ms])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"m = {k}" for k in ms], [[R[k]["pi_star"] for k in ms], [R[k]["tau_star"] for k in ms], [R[k]["tau_star_pi_star"] for k in ms]],
              [r"$\pi^*$", r"$\tau^*$", r"$\tau^*\pi^*$"], f"$H^{top}$ 上的倍數：$\\tau^*\\pi^*=m$")


@demo("3.G", "E3G.3–E3G.4：Aut(ℤ_p) 的子群作用在 Λ[α]⊗ℤ_p[b] 上，權重 0 的才留下", pages="pp. 322–324（E3G.3、E3G.4）")
def cyclic_invariants(d, p=5, dd=None, D=20, cases=((5, None), (7, None), (7, 3))):
    R = ACx.invariants_cyclic(p, dd, D)
    e = p - 1 if dd is None else dd
    inv = d.value(f"p = {p}、子群階 {e}：不變的 (ε, k, 度數)", R["invariants"])
    gens = d.value("生成元度數 (|x|, |y|)，" + "、".join(f"(p, d) = ({a}, {b if b else a - 1})" for a, b in cases), [ACx.invariants_cyclic(a, b, D)["gens"] for a, b in cases])
    d.say(f"K(ℤ_{p}, 1) 的 H^*(; ℤ_{p}) = Λ[α] ⊗ ℤ_{p}[b]（|α| = 1、|b| = 2；b 書上記 β）；Aut(ℤ_{p}) = ℤ_{p}^× 作用：α ↦ γα、b ↦ γb")
    d.say(f"γ = 原根^{{(p−1)/d}}（階 d）乘 α^ε b^k 以 γ^{{k+ε}}：不變 ⟺ d | k + ε。p = {p}：生成元 x = αb^{{{e - 1}}}（{2 * e - 1} 維）、y = b^{e}（{2 * e} 維）")
    d.say(f"轉移（P3G.1）⇒ 不變量 = 某空間的上同調：Λ[x_{{{2 * e - 1}}}] ⊗ ℤ_{p}[y_{{{2 * e}}}]；E3G.4：d | p − 1 給 (2d − 1, 2d)")
    d.check("權重條件 ＝ 平均算子 (1/d)Σγ（ACx 兩種）", R["invariants"], R["average"])
    d.check("第二種算法：本檔窮舉 (ε, k) 的 d | k + ε；生成元 (2d − 1, 2d)", [_weight_inv(p, e, D), gens],
            [inv, [(2 * (b if b else a - 1) - 1, 2 * (b if b else a - 1)) for a, b in cases]])

    @d.plot(size=(7.0, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        K = D // 2 + 1
        W = [[(k + eps) % e for k in range(K)] for eps in (0, 1)]
        ax.imshow(W, cmap="Pastel1", aspect="auto")
        for eps in (0, 1):
            for k in range(K):
                good = (k + eps) % e == 0 and eps + 2 * k <= D
                ax.text(k, eps, f"{eps + 2 * k}" if good else str(W[eps][k]), ha="center", va="center", fontsize=8,
                        color="#d62728" if good else "0.4", fontweight="bold" if good else "normal")
        ax.set_yticks([0, 1])
        ax.set_yticklabels(["$b^k$", r"$\alpha b^k$"])
        ax.set_xticks(range(K))
        ax.set_xlabel("$k$")
        ax.grid(False)
        ax.set_title(f"權重 $k+\\varepsilon$ mod {e}（紅＝權重 0，寫度數）", fontsize=9)


@demo("3.G", "E3G.6：單項群作用在 ℤ_p[β_1..β_n] 上，Reynolds 算子的秩 = 級數；|Γ| = 度數之積", pages="pp. 324–326（E3G.6、E3G.7）")
def monomial_reynolds(d, n=2, dd=2, p=5, D=8, more=((3, 2, 7, 12),)):
    R = ACx.monomial_invariants(n, dd, p, D)
    d.value(f"n = {n}、d = {dd}、p = {p}：不變式維數（β 次數 0..{D}）", R["reynolds"])
    d.value("|Γ|、度數、度數之積", (R["order"], R["degrees"], R["prod_degrees"]))
    d.say(f"Γ = Σ_{n} ⋉ (μ_{dd})^{n}（置換 × 每個座標乘 {dd} 次單位根，{dd} | p − 1），|Γ| = {dd}^{n}·{n}! = {R['order']}，p ∤ |Γ|")
    d.say(f"不變式 = (β_1^{dd}, …, β_n^{dd}) 的對稱多項式 = ℤ_{p}[σ_1, …, σ_n]，度數 {R['degrees']}（β 次數），積 = |Γ|")
    d.check("Reynolds 算子 Σγ 的秩（ACx）＝ 級數 1/∏(1 − t^{d_i})；|Γ| = 度數之積", [R["reynolds"], R["order"]], [R["series"], R["prod_degrees"]])
    own = [_orbit_count(n, dd, k) for k in range(D + 1)]
    ser = _series_div([1], _poly_prod([[1] + [0] * (g - 1) + [-1] for g in R["degrees"]]), D)
    d.check("第二種算法：本檔數「指數都被 d 整除的多重集」、本檔的冪級數除法", [own, ser], [R["reynolds"], R["reynolds"]])
    ok = True
    for (n2, d2, p2, D2) in more:
        R2 = ACx.monomial_invariants(n2, d2, p2, D2)
        ok &= R2["reynolds"] == [_orbit_count(n2, d2, k) for k in range(D2 + 1)] and R2["order"] == d2 ** n2 * math.factorial(n2) == R2["prod_degrees"]
    d.check_true(f"再一組 (n, d, p, D) = {list(more)}：Reynolds ＝ 多重集計數、|Γ| = dⁿ n! = 度數之積", ok)

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(k) for k in range(D + 1)], [R["reynolds"], own], ["Reynolds 秩", "多重集計數"], "不變式的維數（β 的次數）")


@demo("3.G", "（書外）p. 326 的度數表：|W| = 度數之積；Σ(d_i − 1) = 正根數", pages="p. 326（表；書外：Weyl 群的階）")
def weyl_orders(d, names=("G2", "F4", "E6", "E7", "E8")):
    W = {nm: ACx.weyl_order(nm) for nm in names}
    orders = d.value("|W|（度數之積）", {nm: W[nm]["degrees"] for nm in names})
    roots = d.value("正根數（本檔用 Cartan 矩陣生成）", {nm: _positive_roots(_cartan_own(nm)) for nm in names})
    book = math.prod(ACx.WEYL_BOOK_E7)
    d.say("p. 326：緊 Lie 群 G 的 H^*(BG; ℚ) 是多項式環，生成元的度數（表上的數 ×2）；這些數也是 Weyl 群 W 的不變式度數")
    d.say("（書外）|W| = 度數之積，正根數 = Σ(d_i − 1)，秩 = 度數的個數；書上 E_7 少印 18：積 %d ≠ |W(E_7)|（勘誤）" % book)
    d.check("度數之積（WEYL 表）＝ r!·∏(最高根係數)·det Cartan（ACx 兩種）", [W[nm]["degrees"] for nm in names], [W[nm]["formula"] for nm in names])
    d.check("第二種算法：本檔的 Dynkin 圖 Cartan 矩陣、單反射生成正根：正根數 ＝ Σ(d_i − 1)、秩 ＝ 度數個數",
            [[roots[nm], _cartan_own(nm).shape[0]] for nm in names], [[sum(g - 1 for g in ACx.WEYL[nm]), len(ACx.WEYL[nm])] for nm in names])
    cl = {"SU3": math.factorial(3), "SU4": math.factorial(4), "Sp2": 2 ** 2 * 2, "Sp3": 2 ** 3 * 6, "SO8": 2 ** 3 * 24, "SO10": 2 ** 4 * 120}
    d.check("古典型：SU(n) 是 n!、Sp(n) 是 2ⁿn!、SO(2n) 是 2^{n−1}n!；書上 E_7 的 6 個數不合（積與正根數都不對）",
            [[math.prod(ACx.WEYL[k]) for k in cl], book != W["E7"]["degrees"] if "E7" in W else True, sum(g - 1 for g in ACx.WEYL_BOOK_E7) != 63],
            [list(cl.values()), True, True])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.bar(range(len(names)), [orders[nm] for nm in names], color=PALETTE[:len(names)])
        ax.set_yscale("log")
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([f"${nm[0]}_{nm[1:]}$" for nm in names])
        for i, nm in enumerate(names):
            ax.text(i, orders[nm] * 1.3, f"{orders[nm]:,}", ha="center", fontsize=7)
        ax.set_title("例外群的 $|W|$ ＝ 度數之積（對數座標）", fontsize=9)


# =============================================================================
# 3.H Local Coefficients
# =============================================================================
@demo("3.H", "S¹ 上扭一圈的 ℤ：∂e¹ = (t − 1)e⁰ ↦ −2；ℤ[ℤ_3] 係數 = 3 葉覆疊", pages="pp. 328–330（E3H.2、E3H.3）")
def twisted_circle(d, T=-1):
    L = ACx.cyclic_local(0, 1, [[T]])
    H = d.value(f"H_*(S¹; ℤ_t↦{T})", ACx.local_homology(L))
    Hc = d.value(f"H^*(S¹; ℤ_t↦{T})", ACx.local_cohomology(L))
    L3 = ACx.cyclic_local(0, 1, _perm_mat(3))
    H3 = d.value("S¹ 用 ℤ[ℤ_3]：H_0, H_1", ACx.local_homology(L3))
    d.say("C_*(S̃¹) = C_*(ℝ)：每維一個 ℤ[t^{±1}] 的生成元，∂ẽ¹ = (t − 1)ẽ⁰；⊗_π M：t 換成 M 上的作用 T")
    d.say(f"T = {T}：∂e¹ = (T − 1)e⁰ = {T - 1}e⁰ ⇒ H_0 = {_g(H[0])}、H_1 = {_g(H[1])}；上鏈 δ = ∂ᵀ ⇒ H⁰ = {_g(Hc[0])}、H¹ = {_g(Hc[1])}")
    d.say("E3H.2：M = ℤ[π/π′]（ℤ[ℤ_3]，t ↦ 循環置換）⇒ H_*(X; M) ＝ 對應覆疊（三角形）的同調 = (ℤ, ℤ)")
    P = ACx.presentation_complex("a", [], {"a": [[T]]})
    d.check("局部係數鏈複形 ∂ = [T − 1]；與 ⟨a | ⟩ 的表示複形（Fox）相同", [[int(x) for x in L.d(1).reshape(-1)], _P(ACx.local_homology(P)[:2])], [[T - 1], _P(H)])
    tri = AH.ChainComplex([3, 3], {1: [[-1, 0, 1], [1, -1, 0], [0, 1, -1]]}, None, "triangle")
    ok = [_P(_twisted_cover_minus().groups())] if T == -1 else [_P(H)]
    d.check("第二種算法：雙葉覆疊的 C⁻（本檔：基 v_0 − v_1、e_0 − e_1）＝ ℤ̃ 係數；三角形（3 葉覆疊）的胞腔同調 ＝ ℤ[ℤ_3] 係數",
            ok + [_P(tri.groups())], [_P(H), _P(H3)])

    @d.plot(size=(5.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        th = np.linspace(0, TAU, 17)[:-1]
        ax.plot(np.cos(np.linspace(0, TAU, 200)), np.sin(np.linspace(0, TAU, 200)), color="0.4")
        for t in th:
            sgn = math.cos(t / 2)                       # 繞一圈纖維翻面
            c = np.array([math.cos(t), math.sin(t)])
            v = 0.35 * sgn * c
            ax.annotate("", c + v, c - 0.02 * c, arrowprops=dict(arrowstyle="->", color="#1f77b4" if sgn > 0 else "#d62728", lw=1.4))
        ax.plot([1.0, 1.0], [-0.05, 0.05], "k", lw=3)
        ax.text(1.12, 0, "接縫", fontsize=8, va="center")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"纖維 $\\mathbb{{Z}}$ 繞一圈翻面（$+1\\mapsto -1$）：$H_0={_gt(H[0])[1:-1]}$", fontsize=9)


@demo("3.H", "Klein 瓶 ⟨a, b | aba⁻¹b⟩ 的三個 ±1 字元；定向特徵是唯一給 H_2 = ℤ 的", pages="pp. 330–333")
def klein_characters(d):
    K = ACx.klein_table()
    Ocv = ACx.orientation_character(*ACx.KLEIN)
    d.value("(χ(a), χ(b)) ↦ H_*(K; ℤ_χ)", {k: _gs(v) for k, v in K.items()})
    d.value("定向特徵", Ocv["twisted_H2"])
    gens, rels = ACx.KLEIN
    own = {}
    for ch in ACx.chars(gens):
        C = AH.ChainComplex([1, 2, 1], {1: [[ch[g] - 1 for g in gens]], 2: [[_fox1(rels[0], g, ch)] for g in gens]}, None, "K_chi")
        own[(ch["a"], ch["b"])] = C.groups()
    d.say("π_1(K) = ⟨a, b | a b a⁻¹ b⟩，H_1 = ℤ ⊕ ℤ_2；字元 χ：π_1 → {±1} = Aut ℤ 有 4 個（χ(b)² = 1 由關係自動成立）")
    d.say("一個 0 胞腔、兩個 1 胞腔、一個 2 胞腔：∂_1 = [χ(a) − 1, χ(b) − 1]、∂_2 = Fox 導數 [∂r/∂a, ∂r/∂b] 在 χ 下的值")
    d.say(f"只有 χ = {Ocv['twisted_H2'][0]}（a 反轉定向）給 H_2 = ℤ：這就是定向特徵，雙葉覆疊是環面（可定向）")
    d.check("唯一 H_2(; ℤ_χ) = ℤ 的非平凡字元 ＝ 雙葉覆疊可定向的字元（ACx 兩種）；平凡字元 ＝ 普通同調", [Ocv["twisted_H2"], Ocv["cover_orientable"], _P(K[(1, 1)])],
            [[(-1, 1)], [(-1, 1)], _P(AH.cw_klein().groups())])
    d.check("第二種算法：本檔的一維 Fox 導數（∂(uv) = ∂u + u∂v）組出的鏈複形，四個字元的 H_*", [_P(own[k]) for k in sorted(K)], [_P(K[k]) for k in sorted(K)])

    @d.plot(size=(6.0, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        keys = sorted(K, reverse=True)
        _table(ax, [f"χ = ({a:+d}, {b:+d})" for a, b in keys], ["$H_0$", "$H_1$", "$H_2$"], [[_gt(G) for G in K[k]] for k in keys], colw=[1.4, 1, 1, 1])
        i = keys.index(Ocv["twisted_H2"][0])
        ax.add_patch(Rectangle((0.02, i + 1.05), 4.36, 0.9, fill=False, ec="#d62728", lw=1.6))
        ax.set_title("Klein 瓶：紅框＝定向特徵（$H_2=\\mathbb{Z}$）", fontsize=9)


@demo("3.H", "T3H.6：不可定向閉流形 H^k(M; ℤ) ≅ H_{n−k}(M; ℤ̃)", pages="pp. 335–336（T3H.6）")
def twisted_duality(d, names=("RP2", "RP4", "K", "N3")):
    cw = {"RP2": AH.cw_rp(2), "RP4": AH.cw_rp(4), "K": AH.cw_klein(), "N3": AH.cw_nonorientable(3)}
    T = {nm: ACx.t3h6_table(nm) for nm in names}
    for nm in names:
        d.value(f"{nm}：H^k(ℤ)、H_{{n−k}}(ℤ̃)", (_gs(T[nm]["H^k(Z)"]), _gs(T[nm]["H_{n-k}(Zt)"])))
    d.say("M 不可定向：ℤ̃ = 由定向特徵扭的 ℤ；H_n(M; ℤ̃) ≅ H_n(M̃) = ℤ（扭曲的基本類，E3H.3）")
    d.say("用 ℤ[i]（γ(a + bi) = a + ω(γ)bi）係數，與純虛的 [M] 卡積：H^k(M; ℤ) ≅ H_{n−k}(M; ℤ̃)、H^k(M; ℤ̃) ≅ H_{n−k}(M; ℤ)")
    d.check_true("兩個同構逐維成立、H_n(M; ℤ̃) = ℤ（ACx：局部係數同調 vs 上同調）",
                 all(all(T[nm]["ok1"]) and all(T[nm]["ok2"]) and T[nm]["H_*(Zt)"][-1] == ZG for nm in names))
    d.check("第二種算法：普通的 ℤ 上同調與同調（AH 的胞腔複形 ℝPⁿ、Klein 瓶、N_3；ACo.cohomology）",
            [[_P(T[nm]["H^k(Z)"]), _P(T[nm]["H_{n-k}(Z)"])] for nm in names], [[_P(ACo.cohomology(cw[nm])), _P(cw[nm].groups()[::-1])] for nm in names])
    R3 = ACx.t3h6_table("RP3")
    d.check("對照：ℝP³ 可定向，定向特徵平凡——普通 Poincaré 對偶 H^k(ℤ) ≅ H_{3−k}(ℤ) 成立，換成非平凡的 ℤ̃ 就不成立",
            [_P(R3["H^k(Z)"]) == _P(R3["H_{n-k}(Z)"]), any(R3["ok1"])], [True, False])

    @d.plot(size=(7.0, 3.0))
    def _(fig):
        for t, nm in enumerate(names[:2]):
            ax = fig.add_subplot(1, 2, t + 1)
            n = T[nm]["n"]
            _table(ax, [f"k = {k}" for k in range(n + 1)], ["$H^k(\\mathbb{Z})$", "$H_{n-k}(\\tilde{\\mathbb{Z}})$"],
                   [[_gt(T[nm]["H^k(Z)"][k]), _gt(T[nm]["H_{n-k}(Zt)"][k])] for k in range(n + 1)], fs=8)
            ax.set_title(nm.replace("RP", "$\\mathbb{R}P^{") + "}$" if nm.startswith("RP") else nm, fontsize=9)


@demo("3.H", "P3H.5、3.H 習題 5：⋁_g S¹ 的萬有覆疊是樹，H¹(X; ℤ[π]) = 端點的個數", pages="pp. 334–336（P3H.5；3.H 習題 5）")
def tree_ends(d, g=2, depth=3):
    R = ACx.tree_ends(g, depth)
    br = d.value(f"g = {g} 的樹：半徑 i 的球外分支數 − 1，i = 0..{depth}", R["enum"])
    own = [_reduced_words(g, i + 1) - 1 for i in range(depth + 1)]
    GR = ACx.group_ring_torus()
    d.say(f"X = ⋁_{g} S¹，X̃ = {2 * g}-正則樹 T；P3H.5：H^n(X; ℤ[π]) ≅ H^n_c(X̃) = lim→ H^n(X̃, X̃ − T_i)（T_i = 半徑 i 的球）")
    d.say(f"H¹(X̃, X̃ − T_i) 的秩 = （T_i 外的分支數）− 1 = {2 * g}·{2 * g - 1}^i − 1：{br} → 無窮多 ⇒ H¹ = ⊕_∞ ℤ（g > 1）；g = 1 恆為 1 ⇒ H¹ = ℤ")
    d.check("球外分支數 − 1：窮舉（ACx）＝ 公式 2g(2g−1)^i − 1", R["enum"], R["formula"])
    d.check("第二種算法：本檔逐字母生成長 i + 1 的約化字（每個分支的起點）；g = 1 恆為 1", [own, ACx.tree_ends(1, depth)["enum"]], [R["enum"], [1] * (depth + 1)])
    d.check("P3H.5 的例：H¹(S¹; ℤ[π]) = ℤ ＝ H¹_c(ℝ)（AHt.laurent_quotient vs ACo.grid_compact）", _P([GR["T1_H1"]]), _P([GR["Rn_c"][1][1]]))

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        dirs = {"a": np.array([1.0, 0]), "A": np.array([-1.0, 0]), "b": np.array([0, 1.0]), "B": np.array([0, -1.0])}
        if g > 2:
            dirs = {c: np.array([math.cos(TAU * k / (2 * g)), math.sin(TAU * k / (2 * g))]) for k, c in enumerate(
                [chr(ord("a") + i) for i in range(g)] + [chr(ord("A") + i) for i in range(g)])}

        def grow(w, pos, L, lev):
            if lev > depth:
                return
            for c, v in dirs.items():
                if w and w[-1] == c.swapcase():
                    continue
                q_ = pos + L * v
                ax.plot(*zip(pos, q_), color=PALETTE[lev % 10], lw=2.2 - 0.4 * lev)
                grow(w + c, q_, L / 2, lev + 1)

        grow("", np.zeros(2), 1.0, 0)
        ax.add_patch(_circle(np.zeros(2), 1.0, "#d62728", 1.2))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"$\\bigvee_{g} S^1$ 的萬有覆疊（深度 {depth + 1}）；紅圈 = $T_0$ 的鄰域：外面 {br[0] + 1} 支", fontsize=9)


# =============================================================================
# 3.E 習題（第二批：3.A–3.H 的節末習題；題意對照 ref\ai\ch3_reader.md 各節 Exercises 的 X 行）
# =============================================================================
@demo("3.E", "習題 3.A.1：χ(X) = Σ(−1)ⁿ dim H_n(X; F)，任何體 F", pages="§3.A 節末（習題 1）")
def ex3_A_1(d):
    sp = {"ℝP⁴": AH.cw_rp(4), "L_4": AH.cw_lens(4, 2), "Klein 瓶": AH.cw_klein(), "M(ℤ_6,2)": AH.cw_moore(6, 2), "ℝP²×ℝP³": AH.cw_rp(2).tensor(AH.cw_rp(3))}
    fields = ("ℚ", 2, 3)

    def alt(v):
        return sum((-1) ** k * x for k, x in enumerate(v))

    tab = d.value("Σ(−1)ⁿ dim H_n(X; F)（列：空間；欄：ℚ、ℤ_2、ℤ_3）", {nm: [alt(C.dims_Q() if F == "ℚ" else C.dims_mod_p(F)) for F in fields] for nm, C in sp.items()})
    chi = d.value("χ（胞腔數交錯和）", {nm: C.chi_cells() for nm, C in sp.items()})
    d.say("H_*(X) 有限生成 ⇒ 每個體 F 上 dim H_n(X; F) 的交錯和都是 χ(X)：mod p 時 ℤ_{p^k} 在 H_n、H_{n+1} 各給一個（C3A.6(b)），交錯和抵消")
    d.say(f"例：L_4 的 ℤ_2 維數 {sp['L_4'].dims_mod_p(2)}、ℚ 維數 {sp['L_4'].dims_Q()}，交錯和都是 {chi['L_4']}")
    d.check("體係數維數的交錯和（AH 的 mod p 秩、ℚ 秩）＝ χ", [tab[nm] for nm in sp], [[chi[nm]] * len(fields) for nm in sp])
    d.check("第二種算法：胞腔數交錯和 ＝ Betti 數交錯和 ＝ 直接算 H_n(X; ℤ_p) 的維數交錯和（ACx.homology_coeff）",
            [[C.chi_cells(), C.chi_betti(), alt([_zp_count(G, 2) for G in ACx.homology_coeff(C, 2)])] for C in sp.values()], [[chi[nm]] * 3 for nm in sp])

    @d.plot(size=(6.6, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        labs = [nm.replace("ℝP", "RP").replace("ℤ", "Z") for nm in sp]
        _bars(ax, labs, [[tab[nm][j] for nm in sp] for j in range(len(fields))] + [[chi[nm] for nm in sp]],
              ["$\\mathbb{Q}$", "$\\mathbb{Z}_2$", "$\\mathbb{Z}_3$", "$\\chi$（胞腔）"], "各體係數維數的交錯和")


@demo("3.E", "習題 3.A.6：Tor(A, B) 是撓群，有 n 階元素 ⟺ A、B 都有", pages="§3.A 節末（習題 6）")
def ex3_A_6(d, A=(0, (4, 6)), B=(0, (6, 9)), nmax=12):
    R = ACx.x6_orders(A, B, nmax)
    T = d.value(f"Tor({_g(A)}, {_g(B)})", R["tor"])
    d.value(f"Tor 裡出現的元素階（≤ {nmax}）", R["orders"])
    eA, eB, eT = _element_orders(A, nmax), _element_orders(B, nmax), _element_orders(T, nmax)
    d.say("Tor(A, B) 由 A、B 的有限生成子群決定（3.A 習題 4），f.g. 時 Tor(ℤ_a, ℤ_b) = ℤ_gcd(a,b)，ℤ 的部分不貢獻 ⇒ 撓群")
    d.say(f"A = {_g(A)} 的元素階 {eA}，B = {_g(B)} 的 {eB}；Tor = {_g(T)} 的 {eT}：恰好是兩邊都有的")
    d.check("Tor 有 n 階元素 ＝ A、B 都有（ACx：撓係數有 n 的倍數）", R["orders"], R["both"])
    d.check("第二種算法：本檔逐個元素求階（窮舉）：Tor 的階 ＝ A 與 B 共有的階", [eT, R["orders"]], [[n for n in eA if n in eB], R["both"]])
    d.check_true("Tor 是撓群（秩 0）；Tor(ℤ ⊕ A, B) = Tor(A, B)", ACo.primary(T)[0] == 0 and ACo.primary(ACx.tor_resolution(ACo.gsum(ZG, A), B)) == ACo.primary(T))

    @d.plot(size=(6.4, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ns = list(range(2, nmax + 1))
        M = [[1 if n in e else 0 for n in ns] for e in (eA, eB, eT)]
        _heat(ax, M, ["$A$", "$B$", "Tor"], [str(n) for n in ns])
        ax.set_title("有 $n$ 階元素（1）：Tor 那一列 ＝ 上兩列的交集", fontsize=9)


@demo("3.E", "習題 3.B.1：ℝP^m × ℝP^n 的 H_*、H^*（ℤ、ℤ_2）", pages="§3.B 節末（習題 1）")
def ex3_B_1(d, m=2, n=3):
    Hz = d.value(f"H_*(ℝP^{m}×ℝP^{n}; ℤ)", ACx.rp_product(m, n, 0))
    d2 = d.value(f"dim H_*(; ℤ_2)", ACx.rp_product(m, n, 2))
    P = AH.cw_rp(m).tensor(AH.cw_rp(n))
    Hc = d.value(f"H^*(ℝP^{m}×ℝP^{n}; ℤ)", ACo.cohomology(P))
    d.say(f"Künneth：H_*(ℝP^{m}×ℝP^{n}) = {_gs(Hz)}；ℤ_2 係數：dim H_k = #{{(i, j)：i + j = k，i ≤ {m}，j ≤ {n}}} = {d2}")
    d.say(f"上同調：UCT（或上同調的 Künneth）：H^* = {_gs(Hc)}；ℤ_2 上 H^* 與 H_* 維數相同")
    d.check("ACx（Künneth）＝ 胞腔乘積的 Smith；ℤ_2 維數 ＝ 乘積的 mod 2 秩", [_P(Hz), d2], [_P(P.groups()), P.dims_mod_p(2)])
    uct = [ACo.canon(ACo.gsum(_hom_rule(Hz[k]), _ext_rule(Hz[k - 1]) if k else O)) for k in range(len(Hz))]
    d.check("第二種算法：格點計數 #{(i, j)}；本檔的 Hom／Ext 規則從 H_* 算 H^*；dim H^*(; ℤ_2) = cohomology_Fp",
            [d2, _P(uct), ACo.cohomology_Fp(P, 2)], [[_lattice_count(m, n, k) for k in range(m + n + 1)], _P(Hc), d2])

    @d.plot(size=(4.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(m + 1):
            for j in range(n + 1):
                ax.plot(i, j, "o", ms=12, color=PALETTE[(i + j) % 10])
                ax.text(i, j, str(i + j), ha="center", va="center", color="white", fontsize=8)
        ax.set_xticks(range(m + 1))
        ax.set_yticks(range(n + 1))
        ax.set_xlabel(f"$\\mathbb{{R}}P^{{{m}}}$ 的胞腔維數 $i$")
        ax.set_ylabel(f"$\\mathbb{{R}}P^{{{n}}}$ 的胞腔維數 $j$")
        ax.set_aspect("equal")
        ax.set_title(f"$\\mathbb{{Z}}_2$ 維數＝對角線上的格點數：{d2}", fontsize=9)


@demo("3.E", "習題 3.C.7：ℤ_p[x] 的原始元素（|x| 偶：x^{p^i}；|x| 奇、p 奇：x、x^{2p^i}）", pages="§3.C 節末（習題 7）")
def ex3_C_7(d, p=3, N=30):
    ev = d.value(f"|x| 偶：原始的 x^k（k ≤ {N}）", ACx.primitives_Zp_x(p, False, N))
    od = d.value(f"|x| 奇：原始的 x^k（k ≤ {N}）", ACx.primitives_Zp_x(p, True, N))
    d.say("Δx = x⊗1 + 1⊗x；Δ(x^k) = (x⊗1 + 1⊗x)^k，x^k 原始 ⟺ 交叉項 x^i⊗x^{k−i}（0 < i < k）的係數全 ≡ 0 (mod p)")
    d.say("|x| 偶：係數 C(k, i)；|x| 奇：(1⊗x)(x⊗1) = −x⊗x，兩者 q-交換（q = −1），係數是 Gauss 二項式 [k, i]_{q=−1}")
    d.check("ACx 的零空間（直接解原始元素）＝ 讀本的規則", [ev, od], [ACx.primitives_rule(p, False, N), ACx.primitives_rule(p, True, N)])

    def qb(k, i):
        return sum(c * (-1) ** j for j, c in enumerate(_qbinom(i, k - i)))

    own_e = [k for k in range(1, N + 1) if all(math.comb(k, i) % p == 0 for i in range(1, k))]
    own_o = [k for k in range(1, N + 1) if all(qb(k, i) % p == 0 for i in range(1, k))]
    d.check("第二種算法：本檔逐項算交叉係數（偶：math.comb；奇：Gauss 二項式在 q = −1）", [own_e, own_o], [ev, od])

    @d.plot(size=(6.6, 2.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for row, ks in enumerate((ev, od)):
            ax.plot(range(1, N + 1), [row] * N, "o", color="0.88", ms=7)
            ax.plot(ks, [row] * len(ks), "o", color=PALETTE[row], ms=9)
            for k in ks:
                ax.text(k, row + 0.28, str(k), ha="center", fontsize=8)
        ax.set_yticks([0, 1])
        ax.set_yticklabels(["$|x|$ 偶", "$|x|$ 奇"])
        ax.set_ylim(-0.6, 1.7)
        ax.set_xlabel("$k$")
        ax.grid(False)
        ax.set_title(f"$\\mathbb{{Z}}_{{{p}}}[x]$ 裡原始的 $x^k$", fontsize=9)


@demo("3.E", "習題 3.C.11：H_*(Tⁿ; ℤ) 的 Pontryagin 環 = Λ_ℤ[x_1..x_n]", pages="§3.C 節末（習題 11）")
def ex3_C_11(d, n=3):
    R = ACx.torus_pontryagin(n)
    d.value("各維的秩（外代數、胞腔、二項式）", (R["ext_ranks"], R["cell_ranks"], R["binom"]))
    subsets = [tuple(c) for k in range(n + 1) for c in itertools.combinations(range(1, n + 1), k)]
    d.say(f"Tⁿ = (S¹)ⁿ 是拓撲群；胞腔 e_I（I ⊂ {{1..{n}}}），乘法 e_I·e_J = ±e_{{I∪J}}（不相交）或 0：這就是外代數 Λ[x_1..x_{n}]")
    d.say("號 = 把 I + J 排好的逆序數；x_i² = 0、x_i x_j = −x_j x_i")
    d.check("外代數的秩 ＝ 胞腔的秩 ＝ C(n, k)（ACx）", [R["ext_ranks"], R["cell_ranks"]], [R["binom"], R["binom"]])
    E = ACo.Exterior(n)

    def prod(I, J):
        s = _pont_sign(I, J)
        return {tuple(sorted(I + J)): s} if s else {}

    ok_ext = all({k: v for k, v in E.mul({I: 1}, {J: 1}).items() if v} == prod(I, J) for I in subsets for J in subsets)
    ok_assoc = all(_pont_sign(I, J) * _pont_sign(tuple(sorted(I + J)), K) == _pont_sign(J, K) * _pont_sign(I, tuple(sorted(J + K)))
                   for I in subsets for J in subsets for K in subsets if not (set(I) & set(J) or set(J) & set(K) or set(I) & set(K)))
    ok_comm = all(_pont_sign(I, J) == (-1) ** (len(I) * len(J)) * _pont_sign(J, I) for I in subsets for J in subsets)
    d.check_true("第二種算法：本檔的胞腔積號（逆序數）＝ ACo.Exterior 的乘法；結合、分次交換（e_Ie_J = (−1)^{|I||J|} e_Je_I）", ok_ext and ok_assoc and ok_comm)

    @d.plot(size=(5.6, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        pos = {}
        for k in range(n + 1):
            row = [I for I in subsets if len(I) == k]
            for j, I in enumerate(row):
                pos[I] = (j - (len(row) - 1) / 2, k)
        for I in subsets:
            for J in subsets:
                if len(J) == len(I) + 1 and set(I) <= set(J):
                    ax.plot(*zip(pos[I], pos[J]), color="0.8", lw=1)
        for I, (x, y) in pos.items():
            ax.text(x, y, "$e_{" + ("".join(map(str, I)) or "\\emptyset") + "}$", ha="center", va="center", fontsize=9,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=PALETTE[len(I)]))
        ax.axis("off")
        ax.set_title(f"$H_*(T^{n})$ 的胞腔：乘上 $x_i$ 往上走一層（秩 {R['binom']}）", fontsize=9)


@demo("3.E", "習題 3.C.13：Λ_R[α] 與 ℤ_p[α]/(α^p) 自對偶", pages="§3.C 節末（習題 13）")
def ex3_C_13(d, ps=(2, 3, 5), D=24):
    hts = d.value("ℤ_p[α]/(α^p) 的對偶裡 γ = (α)* 的冪第一次為 0 的次數（p = %s）" % list(ps),
                  [ACx.dual_power_height(ACx.HopfAlg([("trunc", 2, p)], p), D) for p in ps])
    polyh = d.value("對照：ℤ_p[α]（不截斷）的對偶的高度", [ACx.dual_power_height(ACx.HopfAlg([("poly", 2, None)], p), D) for p in ps])
    d.say("對偶基 γ_k = (α^k)*：γ_1^k = (Δ 的係數之積)·γ_k = k!·γ_k；k < p 時 k! ≢ 0 (mod p)，k = p 時 p! ≡ 0")
    d.say("所以 (ℤ_p[α]/(α^p))* = ℤ_p[γ]/(γ^p)，基 α^k ↦ k!γ_k 是 Hopf 代數同構；Λ_R[α]*（α 奇）＝ Λ_R[α]")
    d.say("對照：ℤ_p[α] 的對偶是 Γ 的 mod p，γ^p = 0 ⇒ 不是多項式環，ℤ_p[α] 不自對偶")
    d.check_true("Λ_R[α] 自對偶（is_dual，R = ℤ、ℤ_2、ℤ_3）", all(ACx.is_dual(ACx.HopfAlg([("ext", 1, None)], q), ACx.HopfAlg([("ext", 1, None)], q), 6) for q in (0, 2, 3)))
    d.check("對偶的截斷高度 = p（ACx.dual_power_height）＝ 原本的 α^p = 0", hts, list(ps))
    d.check("第二種算法：本檔算 k! mod p 第一次為 0 的 k；ℤ_p[α] 的對偶也在 p 截斷（所以不自對偶）",
            [[next(k for k in range(1, D) if math.factorial(k) % p == 0) for p in ps], polyh], [list(ps), list(ps)])

    @d.plot(size=(6.4, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [str(k) for k in range(1, 7)], [[math.factorial(k) % p for k in range(1, 7)] for p in ps], [f"p = {p}" for p in ps],
              r"$\gamma_1^k=k!\,\gamma_k$：$k!$ mod $p$（$k=p$ 第一次為 0）")


@demo("3.E", "習題 3.D.2：π_1 SO(n) ≅ ℤ_2（n ≥ 3）——由胞腔結構；生成迴圈與它的兩倍", pages="§3.D 節末（習題 2）")
def ex3_D_2(d, nmax=8):
    ns = list(range(2, nmax + 1))
    H1 = d.value(f"H_1(SO(n))，n = 2..{nmax}", [ACx.so_homology(n)["formula"][1] for n in ns])
    d2 = d.value("∂e² 在 e¹ 上的係數（n ≥ 3）", [int(ACx.so_chain_complex(n).d(2)[0, 0]) for n in ns[1:]])
    d.say("SO(n) 的 2-骨架 = e⁰ ∪ e¹ ∪ e² = P² ⊂ SO(n)（P3D.1：只有 {1}、{2} 兩個胞腔），∂e² = 2e¹ ⇒ π_1(SO(n)) = π_1(P²) = ℤ_2（n ≥ 3）")
    d.say("生成迴圈：e¹ = 繞一軸轉 0 → 2π；它的兩倍（4π）零倫——（書外）皮帶把戲：S³ 上的提升 2π 不閉合、4π 閉合")
    d.check("H_1 = π_1（交換）：SO(2) = S¹ 是 ℤ，n ≥ 3 是 ℤ_2（P3D.3 的胞腔同調）", _P(H1), _P([ZG] + [Z2] * (len(ns) - 1)))
    d.check("胞腔結構：1-骨架只有一個 e¹，∂e² = 2e¹（P3D.3 的 ∂）", [[ACx.so_chain_complex(n).dims[1] for n in ns[1:]], d2], [[1] * (len(ns) - 1), [2] * (len(ns) - 1)])
    d.check("第二種算法（書外）：皮帶提升的終點 (−1)^k：2π 迴圈 −1（不閉合）、4π 迴圈 +1", [round(float(ACx.belt_lift(1)[0]), 9), round(float(ACx.belt_lift(2)[0]), 9)], [-1.0, 1.0])

    @d.plot(size=(6.0, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, ["$H_1=\\pi_1$"], [f"SO({n})" for n in ns], [[_gt(G) for G in H1]], fs=9)


@demo("3.E", "習題 3.D.3：H_*(SO(5); ℤ) 的 Pontryagin 環", pages="§3.D 節末（習題 3）")
def ex3_D_3(d):
    H = d.value("H_*(SO(5))（P3D.3 的 Smith）", ACx.so_homology(5)["formula"])
    C = ACx.so_chain_complex(5)
    m2 = d.value("dim H_*(SO(5); ℤ_2)", C.dims_mod_p(2))
    free = [ACo.primary(G)[0] for G in H]
    d.say("SO(5) 是李群：Pontryagin 積 H_* ⊗ H_* → H_*；ℤ_2 上 H_*(SO(n); ℤ_2) = Λ_{ℤ_2}[e_1, …, e_{n−1}]（P3D.1 的胞腔）")
    d.say("ℤ 上：自由部分 Λ[a_3, a_7]（a_3a_7 是頂類 H_10 = ℤ），撓部分是 ℤ_2；整數環 = 這兩塊在 ℤ_2 環裡的像（e_1² = 0、2e_1 = 0 …）")
    d.check("自由部分的秩 ＝ Λ[a_3, a_7] 的秩（ASt.ext_series）；H_3、H_7 的自由秩 1、H_10 = ℤ", [free, free[3], free[7], H[10]],
            [ASt.ext_series([3, 7], 10), 1, 1, ZG])
    d.check("第二種算法：ℤ_2 維數（胞腔鏈複形的 mod 2 秩）＝ Λ_{ℤ_2}[e_1..e_4] 的級數 ∏(1 + t^i)；總維數 16 ＝ UCT 數",
            [m2, sum(m2), _mod2_total(H)], [_poly_prod([[1] + [0] * (i - 1) + [1] for i in range(1, 5)]), 16, 16])

    @d.plot(size=(7.2, 2.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, ["$H_k$", "$\\mathbb{Z}_2$ 維數"], [str(k) for k in range(11)], [[_gt(G) for G in H], [str(x) for x in m2]], fs=8)
        ax.set_title("$SO(5)$：自由部分 $\\Lambda[a_3,a_7]$（3、7、10 維）＋ $\\mathbb{Z}_2$", fontsize=9)


@demo("3.E", "習題 3.E.1：H^*(K(ℤ_m, 1); ℤ_k)（k | m）裡 x² = ?", pages="§3.E 節末（習題 1）")
def ex3_E_1(d, cases=((2, 2), (4, 2), (6, 2), (12, 4), (8, 4)), n=3):
    X = {c: ACx.x_square_mod(*c) for c in cases}
    vals = d.value("x² = c·y 的 c（(m, k) = %s）" % list(cases), [X[c]["cell"] for c in cases])
    d.say("H^*(K(ℤ_m,1); ℤ_m) = Λ[x] ⊗ ℤ_m[y]（m 偶時 x² = (m/2)y）；k | m 時 ℤ_k 係數就是 ⊗ℤ_k（每維一個 ℤ_k）")
    d.say("約化 mod k：x² = (m/2 mod k)·y；m/k 偶 ⇒ m/2 是 k 的倍數 ⇒ x² = 0（Λ_{ℤ_k}[x]⊗ℤ_k[y]）；m/k 奇 ⇒ x² = (k/2)y ≠ 0")
    d.check("胞腔杯積（ACo.moore_square(m) 的值 mod k）＝ 規則（m/k 偶 ⇒ 0；奇 ⇒ k/2）", vals, [X[c]["rule"] for c in cases])
    own = [(m // 2) % k if m % 2 == 0 else 0 for m, k in cases]
    zk = all(all(ACo.same(G, (0, (k,))) for G in ACo.cohomology(AH.cw_lens(m, n), k)) for m, k in cases)
    d.check("第二種算法：本檔把 ℤ_m 的 x² = (m/2)y 直接約化 mod k；E3E.2 的環模型 lens_ring 的 x² mod k", [own, [ACx.lens_ring(m, 2)["x2"] % k for m, k in cases]], [vals, vals])
    d.check_true(f"k | m ⇒ H^i(L_m^{2 * n - 1}; ℤ_k) = ℤ_k（每一維，ACo.cohomology）", zk)

    @d.plot(size=(5.6, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, [f"(m, k) = ({m}, {k})" for m, k in cases], ["m/k", "$x^2$"], [[str(m // k), f"{v}y" if v else "0"] for (m, k), v in zip(cases, vals)], colw=[1.6, 1, 1])


@demo("3.E", "習題 3.F.6：Ext(ℤ_{p^∞}, ℤ_p) ≅ ℤ_p", pages="§3.F 節末（習題 6）")
def ex3_F_6(d, p=3, N=4):
    R = ACx.ext_zpinf_zp(p, N)
    d.value(f"截斷 N = 1..{N} 的 Ext(ℤ_{{p^∞}}, ℤ_{p})", R["coker"])
    d.say(f"ℤ_{{p^∞}} = ⟨e_1, e_2, … | p e_1 = 0、p e_j = e_{{j−1}}⟩：自由分解 0 → F_R →φ F → ℤ_{{p^∞}} → 0，φ(r_1) = p e_1、φ(r_j) = p e_j − e_{{j−1}}")
    d.say(f"Hom(F, ℤ_{p}) → Hom(F_R, ℤ_{p})：f ↦ (f(φ r_j)) = (0, −f_1, −f_2, …)（mod {p} 時 p e_j 消失）：像是「往後移一格」，只漏掉第一個座標 ⇒ 餘核 ℤ_{p}")
    d.check("ACx 的截斷餘核：每個 N 都是 ℤ_p", _P(R["coker"]), _P([(0, (p,))] * N))
    own = []
    for k in range(1, N + 1):
        M = np.zeros((k, k), dtype=np.int64)
        for j in range(1, k):
            M[j, j - 1] = (-1) % p                       # f(φ r_j) = −f_{j−1}（第 j 列、第 j−1 行）
        own.append((k - ACo.rank_p(M, p), ACo.solve_p(M, [1] + [0] * (k - 1), p) is None))
    d.check("第二種算法（移位論證）：本檔自己寫 mod p 矩陣，餘核維數 1、第一個座標 r_1* 不在像裡", own, [(1, True)] * N)

    @d.plot(size=(4.6, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        M = [[-1 if j == i - 1 else 0 for j in range(N)] for i in range(N)]
        _heat(ax, M, [f"$r_{i + 1}$" for i in range(N)], [f"$f_{j + 1}$" for j in range(N)])
        ax.set_title(f"mod {p} 的 $\\varphi^*$：第一列全 0 $\\Rightarrow$ 餘核 $\\mathbb{{Z}}_{{{p}}}$", fontsize=9)


@demo("3.E", "習題 3.H.1：S¹ 上非平凡的 ℤ 叢：H_0 = ℤ_2、H_1 = 0；H⁰ = 0、H¹ = ℤ_2", pages="§3.H 節末（習題 1）")
def ex3_H_1(d):
    L = ACx.cyclic_local(0, 1, [[-1]])
    H = d.value("H_0, H_1", ACx.local_homology(L))
    Hc = d.value("H⁰, H¹", ACx.local_cohomology(L))
    d.say("纖維 ℤ 的群叢繞一圈作用 −1：C_*(S¹; E) = (ℤe¹ →(t−1 ↦ −2) ℤe⁰) ⇒ H_0 = ℤ_2、H_1 = 0")
    d.say("上鏈 Hom_{ℤ[π]}(C_*(ℝ), ℤ̃)：δ = ∂ᵀ = (−2) ⇒ H⁰ = ker = 0、H¹ = coker = ℤ_2（沒有平行的整體截面，但有一個 2 階的類）")
    d.check("局部係數（ACx）＝ 讀本的答案", [_P(H), _P(Hc)], [_P([Z2, O]), _P([O, Z2])])
    rev = AH.ChainComplex([1, 1], {1: AH.Z(L.d(1)).T}, None, "cochain")       # 上鏈複形倒過來當鏈複形：0 維 ↔ C¹
    d.check("第二種算法：上同調＝ ∂ 的轉置倒過來的鏈複形的同調；同調＝雙葉覆疊的 C⁻（本檔）", [_P(rev.groups()[::-1]), _P(_twisted_cover_minus().groups())], [_P(Hc), _P(H)])

    @d.plot(size=(5.0, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _table(ax, ["同調", "上同調"], ["0", "1"], [[_gt(H[0]), _gt(H[1])], [_gt(Hc[0]), _gt(Hc[1])]], colw=[1.2, 1, 1])
        ax.set_title(r"$S^1$ 上扭一圈的 $\mathbb{Z}$：$H_*$ 與 $H^*$ 錯開一維", fontsize=9)


@demo("3.E", "習題 3.H.2：不可定向閉曲面 N_g 的 H_n(N_g; ℤ̃) = ℤ_2, ℤ^{g−1}, ℤ", pages="§3.H 節末（習題 2）")
def ex3_H_2(d, gmax=5):
    gs = list(range(1, gmax + 1))
    H = {}
    for g in gs:
        gens, rels = ACx.nonorientable(g)
        H[g] = ACx.local_homology(ACx.presentation_complex(gens, rels, {c: [[-1]] for c in gens}))
    d.value("H_*(N_g; ℤ̃)，g = 1..%d" % gmax, {g: _gs(H[g]) for g in gs})
    d.say("N_g = ⟨a_1..a_g | a_1²⋯a_g²⟩，定向特徵：每個 a_i ↦ −1；∂_1 = [−2, …, −2]、∂_2 = Fox 導數 ⇒ H_0 = ℤ_2、H_1 = ℤ^{g−1}、H_2 = ℤ")
    d.say("T3H.6：H_{2−k}(N_g; ℤ̃) ≅ H^k(N_g; ℤ) = (ℤ, ℤ^{g−1}, ℤ_2) 倒過來")
    d.check("局部係數同調（ACx：表示複形）＝ 讀本的答案", [_P(H[g]) for g in gs], [_P([Z2, (g - 1, ()), ZG]) for g in gs])
    d.check("第二種算法：T3H.6 —— 普通 ℤ 上同調（AH 的 N_g 胞腔複形、ACo.cohomology）倒過來", [_P(H[g]) for g in gs], [_P(ACo.cohomology(AH.cw_nonorientable(g))[::-1]) for g in gs])

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        _bars(ax, [f"$N_{g}$" for g in gs], [[ACo.primary(H[g][1])[0] for g in gs]], [""], r"$H_1(N_g;\tilde{\mathbb{Z}})=\mathbb{Z}^{g-1}$ 的秩（$H_0=\mathbb{Z}_2$、$H_2=\mathbb{Z}$）")
