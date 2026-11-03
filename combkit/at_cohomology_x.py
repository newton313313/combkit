# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_cohomology_x.py 複製；請改 hatcher_at 那份再同步。
"""
at_cohomology_x.py —— Hatcher《Algebraic Topology》第 3 章附加主題 3.A–3.H 的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_cohomology_x.py            自我測試 check()，最後印出「at_cohomology_x：…全部驗證通過（x 秒）」
    python utils/at_cohomology_x.py --summary  另外印出 A315–A328 畫面上的每一個數字（screen_numbers()）
場景（記作 ACx）、講義（notes\\ch3x\\make_figs.py）、演示庫（codes\\demos\\ch3.py 的 3.A–3.H）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch3_formulas.md 的第二部分（§7 以後，3.A–3.H）。第 2 章 at_homology（AH：Smith、ChainComplex、胞腔複形）、
第 3 章 at_cohomology（ACo：canon／gtex、Hom／Ext、上同調、mod p 線性代數、moore_square）、第 4 章 at_homotopy（AHt：tor、tensor、les_check、laurent_quotient）、
at_stable（ASt：lucas、ext_series、lie_series、tensor_ranks、unit_tangent）照用，**不改**它們。
群記法同 ACo：(rank, (撓係數…))；ℤ = (1, ())、0 = (0, ())、ℤ_m = (0, (m,))。TeX 一律不變因子形式（gtex）；p 進整數的 TeX 一律 \\hat{\\mathbb{Z}}_{p}（不和 ℤ_p = ℤ/p 混）。

一、3.A 同調的萬有係數與 Tor
    htex(Gs)（群的元組 → "(A,B,…)"）、htex_items(s)（反過來切成 ["A", "B", …]：場景取 H_* 字串的第 k 個群放牌子）
    zm(m)（ℤ_m 的群）、resolution(A)（A 的自由分解 0 → ℤ^r → ℤ^g → A → 0，當成兩項鏈複形）
    homology_coeff(C, m)：直接算 H_n(C; ℤ_m)＝H_n(C ⊗ (ℤ →m ℤ))（C 自由，係數的自由分解；不用 UCT）；m = 0 是 ℤ
    uct_homology(C, m)：H_n ⊗ ℤ_m ⊕ Tor(H_{n−1}, ℤ_m)（T3A.3）；homology_split(C, m)：每一維的 (⊗ 項, Tor 項)
    tor_resolution(A, B)：H_1(F_A ⊗ F_B)（兩邊的自由分解；與 AHt.tor 的 gcd 規則獨立）；tensor_resolution(A, B)：H_0(F_A ⊗ F_B)
    tor_table(N)（Tor(ℤ_m, ℤ_n)，m, n = 2..N）、mod_p_count(Hn, Hn1, p)（C3A.6(b) 的個數規則）、TOY = ℤ →2 ℤ、toy_chase()
    detect_iso(d, primes)（C3A.7：度數 d 的 S¹ → S¹；映射錐 = S¹ ∪_d e² 的約化同調 vs ×d 在係數上是否可逆）、x6_orders(A, B, nmax)（3.A 習題 6）
二、3.B 叉積與一般的 Künneth 公式
    cell_product(CX, CY)＝AH.ChainComplex.tensor（號 (−1)^i）、kunneth_homology(HX, HY, top)（⊕ H_i⊗H_{n−i} ⊕ ⊕ Tor(H_i, H_{n−i−1})）、
    kunneth_field(dX, dY)（C3B.7：體係數的維數卷積）、e3b4(m, n)（9 胞腔、∂、H_*、H_3 的 Tor 閉鏈）、x_times_sphere(H, k)（E3B.3）、
    rp_product(m, n, p)（3.B 習題 1：ℤ／ℤ_2）、cube_faces(n)（P3B.1：∂(e_1×⋯×e_n) 的 2n 個面與正負號）、swap_sign(i, j)＝(−1)^{ij}、
    shuffles(m, n)（格路徑：步、|σ|、號、頂點序列）、shuffle_product(a, b)（單純叉積）、shuffle_leibniz(m, n)（∂(f×g) = ∂f×g + (−1)^m f×∂g 逐項核對）
三、3.C H-空間與 Hopf 代數
    HopfAlg(gens, p, name)：gens = [(kind, deg, height)]，kind ∈ "poly"（多項式；deg 奇時照 E3C.1 的公式）、"trunc"（截斷 x^h = 0）、"ext"（外代數）、"gamma"（除冪 Γ）；
      p = 0 是 ℤ、質數是 ℤ_p。.basis(d)、.deg(e)、.mul(a, b)、.coproduct(e)、.tmul(T1, T2)（(α⊗β)(γ⊗δ) = (−1)^{|β||γ|} αγ⊗βδ）、
      .check_hopf(D)（Δ(ab) = Δa·Δb 與 PΔ = 𝟙）、.primitives(d)（原始元素的基）、.dual_constants(D)（對偶的乘法＝Δ 的係數；配對不加號）
    is_dual(A, B, D, emap)（A* ≅ B：乘法與餘乘法的結構常數互換）、truncated_hopf_ok(n, p)（E3C.3：check_hopf vs 二項式全為 0 ⟺ n 是 p 的冪）、
    rp_hspace_candidates(N)、hopf_heights(p, N)、cp_inf_mult(a, b)（ℂP^∞ 的乘法：係數卷積 vs numpy；根的聯集）、
    gamma_coeff(digits, p)（α_1^{n_0}α_p^{n_1}⋯ = c·α_n 的 c：精確 vs Lucas 規則）、gamma_mod_p(p, N)、lucas_digits(n, k, p)、
    primitives_Zp_x(p, odd, N)（3.C 習題 7）、pontryagin_J(degs, D)（P3C.8＝ASt.tensor_ranks）、hopf_theorem_series(odd, even, D)、torus_pontryagin(n)（3.C 習題 11）
四、3.D SO(n) 的上同調
    so_cells(n, low)（容許序列 n > i_1 > ⋯ > i_m ≥ low）、so_dim(n)、so_z2_series(n)（T3D.2：p_i 與級數）vs cell_series(n) = ∏(1+t^i)、p_i(i, n)、
    rho_star_rank(n)（ρ*β_i = Σ_j α_j^i 在 ℤ_2[α_1..α_{n−1}]/(α_j^{j+1}) 裡；T3D.2 的基的像的 ℤ_2 秩）、
    so_chain_complex(n, low=1)（P3D.3 的公式直接寫 ∂；low = n−k 時是 Stiefel V_{n,k}）、so_chain_tensor(n)（C²⊗C⁴⊗⋯）、so_homology(n)、
    so_free_series(n)（Λ[a_3, a_7, …]）、stiefel_homology(n, k)、stiefel_vs_gysin(n)（V_{n+1,2} 的 H^*：胞腔 vs ASt.unit_tangent 的 Gysin）、
    rotation_from_vector(x)（Rodrigues：繞 x 轉 |x|π）、reflection(v)、rho_v(v)（兩次鏡射）、rotation_angle(R)、meridian_double(psi)（p. 295）、
    quat_mul、psi_so4(u, v)（w ↦ u w v⁻¹）、belt_lift(k, N)（2πk 迴圈在 S³ 上的提升終點 (−1)^k；書外）
五、3.E Bockstein 同態
    bockstein_ranks(C, p)（上鏈：提升到 0..p−1、δφ̃ = pη ⇒ β[φ] = [η]）→ {"dims", "rank", "bh"}、bh_minimal(Hcoh, p)（P3E.3 的逐塊規則，由 ℤ 上同調）、
    minimal_block(k)（ℤ →k ℤ）、p3e3_table(ks, ps)、lens_ring(m, n)（E3E.2：x^ε y^k、m 偶時 x² = (m/2)y；β 與導子）、x_square_mod(m, k)（3.E 習題 1）、
    rp_square_beta(N)（ℤ_2[x, y]：β、Ker、Im、H^n(;ℤ)）、rp2_integral(N)（第二種：胞腔乘積 + ACo.cohomology）、lattice_beta_edges(N)（p. 306 的線段與點型）、
    e3e6()（X_i × Y：H^*(;ℤ)、上閉鏈、杯積 e^4×f^3 vs 0）、SORing(n)（ℤ_2[β_1, β_3, …]/(β_i^{p_i})：.beta(mono)、.mul、.rho_tex）、so_bockstein(n)、so7_graph()
六、3.F 極限與 Ext
    direct_limit_rep(maps, i, g)（G_i ↔ (1/∏_{j<i} a_j)ℤ）、telescope_complex(p, N, n)（度數 p 的 Sⁿ 望遠鏡的前 N 節）、telescope_h(p, N, n)、
    padic_digits(x, p, k)、padic_residues(x, p, k)、padic_add(a, b, p)、padic_mul_small(a, c, p)（逐位進位）、padic_tree(p, depth)、
    lim1_truncated(p, N)（φ* 截斷：Smith vs det vs sympy）、lim1_is_integer(x, p, K)（E3F.7：x ∈ ℤ̂_p 在 coker δ 裡為 0 ⟺ x ∈ ℤ）、mittag_leffler(kind, n)、
    ext_zpinf_zp(p, N)（3.F 習題 6）、milnor_table()、hom_ext_six(m, n)（P3F.11 兩條序列：ACo.hom_group／ext_group vs ×n 的核／餘核窮舉）、err_ext_sum()
七、3.G 轉移同態
    cyclic_cover(m, top)（ℤ[ℤ_m] 鏈複形：∂ = t−1（奇）、N（偶））、quotient_complex(m, top)、transfer(m, top)（π*、τ*、τ*π* = m）、
    rp_rational_invariant(n)、e3g2(n)（S¹∨S^k 的 n 葉覆疊：H¹ 上 π* = ×n）、invariants_cyclic(p, d, D)（E3G.3–E3G.4：權重 m^{k+ε} vs 平均算子）、
    monomial_invariants(n, d, p, D, q=None)（E3G.6、E3G.7：Reynolds 算子的秩 vs 級數）、WEYL（讀本 L587 的度數表，資料）、weyl_order(name)（n!·∏ 標記·det Cartan）
八、3.H 局部係數
    fox(word, g, rep)（Fox 導數在表示下的值；大寫字母是反元素）、presentation_complex(gens, rels, rep, k)（一個 0 胞腔的 2 維複形的局部係數鏈複形）、
    cyclic_local(m, top, T)（ℤ[ℤ_m] 鏈複形 ⊗ M：t ↦ T）、local_homology(C)、local_cohomology(C)、chars(gens)（±1 字元）、
    klein_table()、orientation_character(gens, rels)（唯一 H_2(;ℤ̃) = ℤ 的字元 vs 雙葉覆疊（正則表示）可定向）、nonorientable(g)、
    t3h6_table(name)（H^k(M;ℤ) vs H_{n−k}(M;ℤ̃)、H^k(M;ℤ̃) vs H_{n−k}(M;ℤ)）、twisted_les(name)（E3H.3 的長正合序列：AHt.les_check）、
    cover_via_coeffs()（E3H.2：ℤ[π/π′] 係數 vs 覆疊的胞腔同調）、tree_ends(g, depth)（3.H 習題 5：球外的分支數 − 1：窮舉 vs 公式）、group_ring_torus()（P3H.5）
九、screen_numbers() → {幕: {名稱: 值}}；check()
"""
from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_cohomology_x.py（utils 套件）
    from . import at_cohomology as ACo
    from . import at_homology as AH
    from . import at_homotopy as AHt
    from . import at_stable as ASt
except ImportError:
    try:                                # combkit：combkit/at_cohomology_x.py
        from .. import at_cohomology as ACo  # type: ignore
        from .. import at_homology as AH  # type: ignore
        from .. import at_homotopy as AHt  # type: ignore
        from .. import at_stable as ASt  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_cohomology_x.py
        import at_cohomology as ACo  # type: ignore
        import at_homology as AH  # type: ignore
        import at_homotopy as AHt  # type: ignore
        import at_stable as ASt  # type: ignore

Z = (1, ())
O = (0, ())
canon, gtex, same, gsum = ACo.canon, ACo.gtex, ACo.same, ACo.gsum
ZP_HAT = r"\hat{\mathbb{Z}}_{p}"


def zm(m: int) -> tuple:
    return (0, (m,)) if m > 1 else O


def htex(Gs) -> str:
    return "(" + ",".join(gtex(G) for G in Gs) + ")"


def htex_items(s: str) -> list:
    """htex 的字串 "(A,B,C)" → ["A", "B", "C"]（只在最外層、大括號外的逗號切開）：場景的牌子取單一個群用。"""
    s = s.strip()
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1]
    out, buf, depth = [], "", 0
    for ch in s:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(buf)
            buf = ""
        else:
            buf += ch
    out.append(buf)
    return out


def _cc(dims, d, title="") -> "AH.ChainComplex":
    return AH.ChainComplex(dims, d, None, title)


# =============================================================================
# 一、3.A 同調的萬有係數與 Tor
# =============================================================================
TOY = AH.ChainComplex([1, 1], {1: [[2]]}, {0: ["a"], 1: ["b"]}, "Z->2Z")       # 3.A 的玩具：∂b = 2a


def resolution(A) -> "AH.ChainComplex":
    """A = (r, (t_1..t_s)) 的自由分解 0 → ℤ^s →R ℤ^{r+s} → A → 0（R = 撓係數的對角），當成 1 維鏈複形（H_0 = A）。"""
    r, tors = A
    g, s = r + len(tors), len(tors)
    R = np.zeros((g, s), dtype=object)
    for j, t in enumerate(tors):
        R[r + j, j] = t
    if s == 0:
        return AH.ChainComplex([g], {}, None, "F")
    return AH.ChainComplex([g, s], {1: R}, None, "F")


def homology_coeff(C, m: int = 0) -> list:
    """H_n(C; ℤ_m) 直接算：C ⊗ (ℤ →m ℤ) 的整數同調（C 自由 ⇒ 擬同構於 C ⊗ ℤ_m）；m = 0 是 H_n(C)。"""
    if m == 0:
        return [canon(G) for G in C.groups()]
    R = AH.ChainComplex([1, 1], {1: [[m]]}, None, "Rm")
    G = C.tensor(R).groups()
    return [canon(G[n]) for n in range(C.top + 1)]


def uct_homology(C, m: int = 0) -> list:
    """T3A.3：H_n(C; ℤ_m) ≅ H_n(C) ⊗ ℤ_m ⊕ Tor(H_{n−1}(C), ℤ_m)（AHt.tensor、AHt.tor：gcd 規則）。"""
    H = C.groups()
    if m == 0:
        return [canon(G) for G in H]
    out = []
    for n in range(C.top + 1):
        G = AHt.tensor(H[n], zm(m))
        if n > 0:
            G = gsum(G, AHt.tor(H[n - 1], zm(m)))
        out.append(canon(G))
    return out


def homology_split(C, m: int) -> list:
    """每一維的 (H_n ⊗ ℤ_m, Tor(H_{n−1}, ℤ_m))：看 ℤ_m 係數的類從哪一維來。"""
    H = C.groups()
    return [(AHt.tensor(H[n], zm(m)), AHt.tor(H[n - 1], zm(m)) if n > 0 else O) for n in range(C.top + 1)]


def tor_resolution(A, B) -> tuple:
    """Tor(A, B) = H_1(F_A ⊗ F_B)（兩邊都用自由分解；平衡性）。不用 gcd 規則。"""
    T = resolution(A).tensor(resolution(B))
    G = T.groups()
    return canon(G[1]) if len(G) > 1 else O


def tensor_resolution(A, B) -> tuple:
    return canon(resolution(A).tensor(resolution(B)).groups()[0])


def tor_table(N: int = 6) -> list:
    return [[tor_resolution(zm(a), zm(b)) for b in range(2, N + 1)] for a in range(2, N + 1)]


def mod_p_count(Hn, Hn1, p: int) -> int:
    """C3A.6(b)：H_n(X; ℤ_p) 裡 ℤ_p 的個數＝H_n 的 ℤ 個數＋H_n 的 ℤ_{p^k} 個數＋H_{n−1} 的 ℤ_{p^k} 個數。"""
    def pk(G):
        return sum(1 for q in ACo.primary(G)[1] if q % p == 0)
    return Hn[0] + pk(Hn) + (pk(Hn1) if Hn1 is not None else 0)


def toy_chase() -> dict:
    """ℤ →2 ℤ（1 維 → 0 維），G = ℤ_2：每一步。"""
    H = TOY.groups()
    T = AH.ChainComplex([1, 1], {1: [[0]]}, None, "Z2->0Z2")                     # C ⊗ ℤ_2 的鏈：ℤ_2 →0 ℤ_2（當成 ℤ_2 向量空間的維數）
    return {"H": H, "H_Z2_direct": homology_coeff(TOY, 2), "H_Z2_uct": uct_homology(TOY, 2), "split": homology_split(TOY, 2),
            "tensored_boundary": 2 % 2, "dims_mod2": TOY.dims_mod_p(2), "T_dims": T.dims}


def detect_iso(d: int = 2, primes=(2, 3, 5)) -> dict:
    """C3A.7：f = 度數 d 的 S¹ → S¹。映射錐 C_f = S¹ ∪_d e²（e⁰, e¹, e²，∂e² = d e¹）。
    f 在 H_*(;G) 上同構 ⟺ H̃_*(C_f; G) = 0；第二種：×d 在 G 上可逆。"""
    cone = AH.ChainComplex([1, 1, 1], {2: [[d]]}, None, "cone")
    out = {"Q": (sum(cone.dims_Q()) - 1 == 0, d != 0)}
    for p in primes:
        out[p] = (sum(cone.dims_mod_p(p)) - 1 == 0, d % p != 0)
    red = cone.reduced_groups()
    out["Z"] = (all(G == O for G in red), abs(d) == 1)
    out["cone_reduced_Q"] = [x - (1 if n == 0 else 0) for n, x in enumerate(cone.dims_Q())]
    out["cone_reduced_Z2"] = [x - (1 if n == 0 else 0) for n, x in enumerate(cone.dims_mod_p(2))]
    return out


def _orders_present(G, nmax: int) -> list:
    """G（有限生成）裡有 n 階元素的 n（2..nmax）：撓係數有 n 的倍數，或 G 有 ℤ（不算：只看撓）。"""
    return [n for n in range(2, nmax + 1) if any(t % n == 0 for t in canon(G)[1])]


def x6_orders(A, B, nmax: int = 12) -> dict:
    """3.A 習題 6：Tor(A, B) 有 n 階元素 ⟺ A、B 都有。"""
    T = tor_resolution(A, B)
    lhs = _orders_present(T, nmax)
    rhs = [n for n in _orders_present(A, nmax) if n in _orders_present(B, nmax)]
    return {"tor": T, "orders": lhs, "both": rhs}


# =============================================================================
# 二、3.B 叉積與 Künneth
# =============================================================================
def cell_product(CX, CY) -> "AH.ChainComplex":
    return CX.tensor(CY)


def kunneth_homology(HX, HY, top: int) -> list:
    """T3B.6：H_n(X×Y) ≅ ⊕_i H_i(X)⊗H_{n−i}(Y) ⊕ ⊕_i Tor(H_i(X), H_{n−i−1}(Y))。"""
    def g(L, i):
        return L[i] if 0 <= i < len(L) else O
    out = []
    for n in range(top + 1):
        G = O
        for i in range(n + 1):
            G = gsum(G, AHt.tensor(g(HX, i), g(HY, n - i)))
        for i in range(n):
            G = gsum(G, AHt.tor(g(HX, i), g(HY, n - i - 1)))
        out.append(canon(G))
    return out


def kunneth_field(dX, dY) -> list:
    """C3B.7：體係數時維數卷積。"""
    return [sum(dX[i] * dY[n - i] for i in range(len(dX)) if 0 <= n - i < len(dY)) for n in range(len(dX) + len(dY) - 1)]


def e3b4(m: int = 4, n: int = 6) -> dict:
    """E3B.4：X = S¹ ∪_m e²、Y = S¹ ∪_n e²，乘積的 9 個胞腔、邊界、H_*、H_2 的叉積生成元、H_3 的 Tor 閉鏈。"""
    X, Y = AH.cw_moore(m, 1), AH.cw_moore(n, 1)
    P = X.tensor(Y)
    q = math.gcd(m, n)
    d3 = P.d(3)                                    # C_3 = (e¹×e², e²×e¹) → C_2 = (e⁰×e²?, e¹×e¹, e²×e⁰)
    names2, names3 = P.name(2), P.name(3)
    i11 = names2.index("e^1\\times e^1")
    cyc = (m // q, n // q)
    v = np.array(cyc, dtype=object)
    assert all(x == 0 for x in AH.mm(d3, v.reshape(-1, 1)).flatten())
    H = [canon(G) for G in P.groups()]
    return {"cells": tuple(P.dims), "q": q, "groups": H, "kunneth": kunneth_homology(X.groups(), Y.groups(), 4),
            "d_e2e2": tuple(int(x) for x in P.d(4)[:, 0]), "d3_to_e1e1": tuple(int(d3[i11, j]) for j in range(2)),
            "tor_cycle": cyc, "names3": names3, "H1_book": r"\mathbb{Z}_{%d}\oplus\mathbb{Z}_{%d}" % (m, n)}


def x_times_sphere(H, k: int) -> list:
    """E3B.3：H_n(X × S^k) ≅ H_n(X) ⊕ H_{n−k}(X)。"""
    top = len(H) - 1 + k
    return [canon(gsum(H[n] if n < len(H) else O, H[n - k] if 0 <= n - k < len(H) else O)) for n in range(top + 1)]


def rp_product(m: int, n: int, p: int = 0) -> list:
    """3.B 習題 1：ℝP^m × ℝP^n 的 H_*（p = 0）或 ℤ_p 維數（p = 2）。"""
    P = AH.cw_rp(m).tensor(AH.cw_rp(n))
    return [canon(G) for G in P.groups()] if p == 0 else P.dims_mod_p(p)


def cube_faces(n: int = 3) -> list:
    """P3B.1：∂(e_1×⋯×e_n) = Σ_i (−1)^{i+1} e_1×⋯×(1_i − 0_i)×⋯×e_n 的 2n 個面：[(i, 端點, 號)]（I 的胞腔 0, 1, e，de = 1 − 0）。"""
    I = AH.ChainComplex([2, 1], {1: [[-1], [1]]}, {0: ["0", "1"], 1: ["e"]}, "I")
    C = I
    for _ in range(n - 1):
        C = C.tensor(I)
    assert C.check()
    col = C.d(n)[:, 0]
    names = C.name(n - 1)
    out = []
    for r, c in enumerate(col):
        if c:
            out.append((names[r], int(c)))
    return out


def cube_faces_formula(n: int = 3) -> list:
    """同上，照公式：第 i 個因子換成 1（號 (−1)^{i+1}）或 0（號 (−1)^i）→ [(i, 端點, 號, 名稱)]。"""
    out = []
    for i in range(1, n + 1):
        for end, s in (("1", 1), ("0", -1)):
            name = "\\times ".join(end if k == i else "e" for k in range(1, n + 1))
            out.append((i, end, (-1) ** (i + 1) * s, name))
    return out


def swap_sign(i: int, j: int) -> int:
    return (-1) ** (i * j)


def shuffles(m: int, n: int) -> list:
    """Δ^m × Δ^n 的格路徑 σ：(0,0) → (m,n)，每步右或上。回傳 [(步串 "RRU…", |σ|＝路徑下方的格子數, 號 (−1)^{|σ|}, 頂點序列 [(i,j)])]。"""
    out = []
    for ups in itertools.combinations(range(m + n), n):
        steps, i, j, area, verts = "", 0, 0, 0, [(0, 0)]
        for k in range(m + n):
            if k in ups:
                j += 1
                steps += "U"
            else:
                i += 1
                steps += "R"
                area += j                      # 往右一步，下面有 j 格
            verts.append((i, j))
        out.append((steps, area, (-1) ** area, verts))
    return out


def shuffle_product(a: tuple, b: tuple) -> dict:
    """單純叉積：a = (a_0..a_m)、b = (b_0..b_n) 的頂點序列 → Σ_σ (−1)^{|σ|} [(a_{i_k}, b_{j_k})]（形式鏈 {頂點序列: 係數}）。"""
    m, n = len(a) - 1, len(b) - 1
    out = {}
    for _, _, s, verts in shuffles(m, n):
        key = tuple((a[i], b[j]) for i, j in verts)
        out[key] = out.get(key, 0) + s
    return {k: v for k, v in out.items() if v}


def _fbd(ch: dict) -> dict:
    out = {}
    for s, c in ch.items():
        for k in range(len(s)):
            f = s[:k] + s[k + 1:]
            out[f] = out.get(f, 0) + (-1) ** k * c
    return {k: v for k, v in out.items() if v}


def shuffle_leibniz(m: int, n: int) -> bool:
    """∂(f×g) = ∂f×g + (−1)^m f×∂g，f = [0..m]、g = [0..n]（單純鏈上逐項比較）。"""
    a, b = tuple(range(m + 1)), tuple(range(n + 1))
    lhs = _fbd(shuffle_product(a, b))
    rhs = {}
    for k in range(m + 1):
        for s, c in shuffle_product(a[:k] + a[k + 1:], b).items():
            rhs[s] = rhs.get(s, 0) + (-1) ** k * c
    for k in range(n + 1):
        for s, c in shuffle_product(a, b[:k] + b[k + 1:]).items():
            rhs[s] = rhs.get(s, 0) + (-1) ** m * (-1) ** k * c
    rhs = {k: v for k, v in rhs.items() if v}
    return lhs == rhs


# =============================================================================
# 三、3.C H-空間與 Hopf 代數
# =============================================================================
class HopfAlg:
    """分次代數＋餘乘法。gens = [(kind, deg, height)]；height = None 表示不截斷（poly、gamma）。
    元素 = {指數元組: 係數}；張量 = {(E, F): 係數}。p = 0 是 ℤ（係數不取模），p 質數是 ℤ_p。"""

    def __init__(self, gens, p: int = 0, name: str = ""):
        self.gens = [(k, int(d), (2 if k == "ext" else h)) for k, d, h in gens]
        self.p, self.name, self.r = p, name, len(gens)

    def _c(self, x):
        return x % self.p if self.p else x

    def deg(self, e) -> int:
        return sum(ei * d for ei, (_, d, _) in zip(e, self.gens))

    def basis(self, d: int) -> list:
        rng = []
        for kind, dg, h in self.gens:
            top = d // dg
            if h is not None:
                top = min(top, h - 1)
            rng.append(range(top + 1))
        return [e for e in itertools.product(*rng) if self.deg(e) == d]

    def mono_mul(self, e, f):
        c = 1
        for k, (kind, dg, h) in enumerate(self.gens):
            s = e[k] + f[k]
            if h is not None and s >= h:
                return 0, None
            if kind == "gamma":
                c *= math.comb(s, e[k])
        sgn = 0
        for i in range(self.r):
            for j in range(i):
                sgn += (e[i] * self.gens[i][1]) * (f[j] * self.gens[j][1])
        c *= (-1) ** sgn
        c = self._c(c)
        return (c, tuple(a + b for a, b in zip(e, f))) if c else (0, None)

    def mul(self, a: dict, b: dict) -> dict:
        out = {}
        for e, x in a.items():
            for f, y in b.items():
                c, g = self.mono_mul(e, f)
                if c:
                    out[g] = self._c(out.get(g, 0) + c * x * y)
        return {k: v for k, v in out.items() if v}

    def tmul(self, T1: dict, T2: dict) -> dict:
        out = {}
        for (E1, F1), x in T1.items():
            for (E2, F2), y in T2.items():
                c1, E = self.mono_mul(E1, E2)
                c2, F = self.mono_mul(F1, F2)
                if c1 and c2:
                    s = (-1) ** (self.deg(F1) * self.deg(E2))
                    key = (E, F)
                    out[key] = self._c(out.get(key, 0) + s * c1 * c2 * x * y)
        return {k: v for k, v in out.items() if v}

    def _gen_coproduct(self, k: int, e: int) -> list:
        """Δ(x_k^e) → [(i, j, 係數)]（x_k^i ⊗ x_k^j）。"""
        kind, dg, h = self.gens[k]
        if kind == "gamma":
            return [(i, e - i, 1) for i in range(e + 1)]
        if kind == "ext":
            return [(0, 0, 1)] if e == 0 else [(1, 0, 1), (0, 1, 1)]
        if dg % 2 == 0 or self.p == 2:
            return [(i, e - i, math.comb(e, i)) for i in range(e + 1)]
        n, odd = divmod(e, 2)                     # E3C.1：|α| 奇，β = α²
        if not odd:
            return [(2 * i, 2 * (n - i), math.comb(n, i)) for i in range(n + 1)]
        out = []
        for i in range(n + 1):
            out += [(2 * i + 1, 2 * (n - i), math.comb(n, i)), (2 * i, 2 * (n - i) + 1, math.comb(n, i))]
        return out

    def coproduct(self, e) -> dict:
        T = {(tuple([0] * self.r), tuple([0] * self.r)): 1}
        for k in range(self.r):
            Tk = {}
            for i, j, c in self._gen_coproduct(k, e[k]):
                E = tuple(i if t == k else 0 for t in range(self.r))
                F = tuple(j if t == k else 0 for t in range(self.r))
                if self._c(c):
                    Tk[(E, F)] = self._c(Tk.get((E, F), 0) + c)
            T = self.tmul(T, Tk)
        return T

    def coproduct_el(self, a: dict) -> dict:
        out = {}
        for e, x in a.items():
            for key, c in self.coproduct(e).items():
                out[key] = self._c(out.get(key, 0) + c * x)
        return {k: v for k, v in out.items() if v}

    def all_basis(self, D: int) -> list:
        return [e for d in range(D + 1) for e in self.basis(d)]

    def check_hopf(self, D: int, full: bool = False) -> bool:
        """Δ(ab) = Δa·Δb 與 PΔ = 𝟙（Δa 的 a⊗1、1⊗a 係數為 1）。full = False：a 只跑生成元（代數由它們生成，對 b 歸納即得全部）；
        full = True：所有 |a|+|b| ≤ D 的基。"""
        one = tuple([0] * self.r)
        B = self.all_basis(D)
        for e in B:
            T = self.coproduct(e)
            if e != one and (self._c(T.get((e, one), 0) - 1) or self._c(T.get((one, e), 0) - 1)):
                return False
        left = B if full else [tuple(1 if t == k else 0 for t in range(self.r)) for k in range(self.r)]
        if not full and any(kind == "gamma" for kind, _, _ in self.gens):
            left = B                                                   # Γ 不是由 α_1 生成（ℤ 上），全部跑
        for e in left:
            for f in B:
                if self.deg(e) + self.deg(f) > D:
                    continue
                c, g = self.mono_mul(e, f)
                lhs = {k: self._c(c * v) for k, v in self.coproduct(g).items()} if c else {}
                lhs = {k: v for k, v in lhs.items() if v}
                if lhs != self.tmul(self.coproduct(e), self.coproduct(f)):
                    return False
        return True

    def primitives(self, d: int) -> list:
        """d 維的原始元素（ℤ_p 上的基；p = 0 時用 10007 當 ℚ）。"""
        p = self.p or 10007
        one = tuple([0] * self.r)
        B = self.basis(d)
        if not B:
            return []
        cols, keys = [], {}
        for e in B:
            T = dict(self.coproduct(e))
            T[(e, one)] = T.get((e, one), 0) - 1
            T[(one, e)] = T.get((one, e), 0) - 1
            cols.append(T)
            for k, v in T.items():
                if v % p:
                    keys.setdefault(k, len(keys))
        if not keys:
            return [{e: 1} for e in B]
        M = np.zeros((len(keys), len(B)), dtype=np.int64)
        for j, T in enumerate(cols):
            for k, v in T.items():
                if k in keys:
                    M[keys[k], j] = v % p
        return [{B[j]: int(x[j]) for j in range(len(B)) if x[j]} for x in ACo.nullspace_p(M, p)]

    def dual_constants(self, D: int) -> dict:
        """對偶 A*（對偶基 e*）：乘法 e*·f* = Σ_g [Δg 的 (e, f) 係數] g*；餘乘法 Δ(g*) = Σ [ef 的 g 係數] e*⊗f*。配對不加號。"""
        B = self.all_basis(D)
        mult, comult = {}, {}
        for g in B:
            for (E, F), c in self.coproduct(g).items():
                mult[(E, F, g)] = c
        for e in B:
            for f in B:
                if self.deg(e) + self.deg(f) <= D:
                    c, g = self.mono_mul(e, f)
                    if c:
                        comult[(g, e, f)] = c
        return {"mult": mult, "comult": comult}

    def struct(self, D: int) -> dict:
        B = self.all_basis(D)
        mult, comult = {}, {}
        for e in B:
            for f in B:
                if self.deg(e) + self.deg(f) <= D:
                    c, g = self.mono_mul(e, f)
                    if c:
                        mult[(e, f, g)] = c
        for g in B:
            for (E, F), c in self.coproduct(g).items():
                comult[(g, E, F)] = c
        return {"mult": mult, "comult": comult}


def is_dual(A: HopfAlg, B: HopfAlg, D: int, emap=None, algebra_only: bool = False) -> bool:
    """A* ≅ B（經基的對應 emap：A 的指數 → B 的指數；預設恆等）：A* 的乘法＝B 的乘法（algebra_only），再加 A* 的餘乘法＝B 的餘乘法。"""
    emap = emap or (lambda e: e)
    p = A.p or B.p

    def red(d):
        return {k: (v % p if p else v) for k, v in d.items() if (v % p if p else v)}
    dA, sB = A.dual_constants(D), B.struct(D)
    mA = red({(emap(E), emap(F), emap(g)): c for (E, F, g), c in dA["mult"].items()})
    cA = red({(emap(g), emap(e), emap(f)): c for (g, e, f), c in dA["comult"].items()})
    return mA == red(sB["mult"]) and (algebra_only or cA == red(sB["comult"]))


def dual_power_height(A: HopfAlg, D: int) -> int:
    """單一生成元 x 的 A：在對偶 A* 裡 γ = (x)* 的冪 γ^k = c_k·(x^k)*，c_k = ∏ Δ 的係數；回傳第一個 c_k ≡ 0 的 k（都不是 0 回傳 None）。
    ℤ_p[x]/(x^p)：c_k = k! ⇒ 高度 p ＝ 自對偶（3.C 習題 13）；ℤ[x]：c_k = k! 都不是 0（Γ：γ_1^k = k!γ_k）。"""
    c = 1
    for k in range(2, D // A.gens[0][1] + 1):
        T = A.coproduct((k,))
        c = A._c(c * T.get(((k - 1,), (1,)), 0))
        if c == 0:
            return k
    return None


def _is_power(n: int, p: int) -> bool:
    while n > 1 and n % p == 0:
        n //= p
    return n == 1


def truncated_hopf_ok(n: int, p: int) -> dict:
    """E3C.3：F[α]/(α^n)（|α| = 2，char p）是 Hopf 代數嗎？check_hopf vs 二項式 C(n,i) ≡ 0（0<i<n，ASt.lucas）vs n 是 p 的冪。"""
    A = HopfAlg([("trunc", 2, n)], p)
    hopf = A.check_hopf(2 * n)
    binom = all(ASt.lucas(n, i, p) == 0 for i in range(1, n))
    left = [i for i in range(1, n) if ASt.lucas(n, i, p) != 0]
    return {"hopf": hopf, "binom": binom, "power": _is_power(n, p), "surviving": left}


def rp_hspace_candidates(N: int = 31) -> list:
    """ℝPⁿ（n ≤ N）的 ℤ_2[α]/(α^{n+1}) 是 Hopf ⟺ n+1 是 2 的冪（候選）；Adams：真正的只有 1, 3, 7。"""
    return [n for n in range(1, N + 1) if truncated_hopf_ok(n + 1, 2)["hopf"]]


def hopf_heights(p: int, N: int = 64) -> list:
    return [n for n in range(2, N + 1) if all(ASt.lucas(n, i, p) == 0 for i in range(1, n))]


def cp_inf_mult(a, b) -> dict:
    """ℂP^∞ 的乘法：多項式係數相乘（再除以純量）。conv：自己的卷積；numpy：np.polymul；根的聯集。"""
    conv = [sum(a[i] * b[k - i] for i in range(len(a)) if 0 <= k - i < len(b)) for k in range(len(a) + len(b) - 1)]
    nump = [int(round(x)) for x in np.polymul(np.array(a[::-1], float), np.array(b[::-1], float))[::-1]]
    ra = sorted(np.roots(np.array(a[::-1], float)).real.tolist()) if len(a) > 1 else []
    rb = sorted(np.roots(np.array(b[::-1], float)).real.tolist()) if len(b) > 1 else []
    rc = sorted(np.roots(np.array(conv[::-1], float)).real.tolist())
    return {"conv": conv, "numpy": nump, "roots_union": sorted(ra + rb), "roots_product": rc}


def gamma_coeff(digits, p: int) -> dict:
    """α_1^{n_0} α_p^{n_1} α_{p²}^{n_2} ⋯ = c·α_n（n = Σ n_i p^i）：c = n!/∏(p^i!)^{n_i}（精確）；L3C.6 的推論：c ≢ 0 mod p ⟺ 每個 n_i < p。"""
    n = sum(d * p ** i for i, d in enumerate(digits))
    den = 1
    for i, d in enumerate(digits):
        den *= math.factorial(p ** i) ** d
    c = math.factorial(n) // den
    assert math.factorial(n) % den == 0
    return {"n": n, "c": c, "c_mod_p": c % p, "rule_nonzero": all(d < p for d in digits)}


def gamma_mod_p(p: int = 3, N: int = 3) -> dict:
    """Γ_{ℤ_p}[α]：α_{p^i} 的截斷高度（最小的 h 使 α_{p^i}^h ≡ 0）＝ p；各度數的基的個數 1 ＝ ⊗ℤ_p[α_{p^i}]/(α^p) 的單項式數（p 進位數字）。"""
    heights = []
    for i in range(N):
        h = 1
        while gamma_coeff([0] * i + [h], p)["c_mod_p"] != 0:
            h += 1
        heights.append(h)
    counts = []
    for n in range(p ** N):
        digs = [(n // p ** i) % p for i in range(N)]
        counts.append(1 if all(d < p for d in digs) else 0)
    return {"heights": heights, "monomials_per_degree": counts}


def lucas_digits(n: int, k: int, p: int) -> dict:
    def digs(x):
        out = []
        while x:
            out.append(x % p)
            x //= p
        return out or [0]
    dn, dk = digs(n), digs(k)
    L = max(len(dn), len(dk))
    dn += [0] * (L - len(dn))
    dk += [0] * (L - len(dk))
    prod = 1
    for a, b in zip(dn, dk):
        prod *= math.comb(a, b)
    return {"binom": math.comb(n, k), "mod": math.comb(n, k) % p, "lucas": prod % p, "asl": ASt.lucas(n, k, p),
            "n_digits": "".join(str(x) for x in reversed(dn)), "k_digits": "".join(str(x) for x in reversed(dk))}


def primitives_Zp_x(p: int, odd: bool = False, N: int = 30) -> list:
    """3.C 習題 7：ℤ_p[x] 的原始元素（每個度數一個單項式 x^k；k ≤ N）。|x| 偶或 p = 2：x^{p^i}；|x| 奇、p 奇：x、x^{2p^i}。"""
    A = HopfAlg([("poly", 1 if odd else 2, None)], p)
    dg = 1 if odd else 2
    return [k for k in range(1, N + 1) if A.primitives(k * dg)]


def primitives_rule(p: int, odd: bool, N: int = 30) -> list:
    if not odd or p == 2:
        return [p ** i for i in range(10) if p ** i <= N]
    return sorted([1] + [2 * p ** i for i in range(10) if 2 * p ** i <= N])


def pontryagin_J(degs, D: int) -> dict:
    return ASt.tensor_ranks(list(degs), D)


def hopf_theorem_series(odd, even, D: int) -> list:
    """T3C.4：Λ[奇] ⊗ F[偶] 的 Poincaré 級數（到 D）。"""
    s = ASt.ext_series(list(odd), D) if odd else [1] + [0] * D
    return ASt.series_mul(s, ASt.poly_series(list(even), D), D) if even else s


def torus_pontryagin(n: int) -> dict:
    """3.C 習題 11：H_*(Tⁿ) 的 Pontryagin 環＝Λ_ℤ[x_1..x_n]：胞腔 e_I（I ⊂ {1..n}）的乘法 e_I e_J = ±e_{I∪J} 或 0；秩 C(n,k)。"""
    E = HopfAlg([("ext", 1, 2)] * n, 0)
    ranks = [len(E.basis(k)) for k in range(n + 1)]
    C = AH.cw_circle()
    for _ in range(n - 1):
        C = C.tensor(AH.cw_circle())
    return {"ext_ranks": ranks, "cell_ranks": C.betti(), "binom": [math.comb(n, k) for k in range(n + 1)]}


# =============================================================================
# 四、3.D SO(n)
# =============================================================================
def so_cells(n: int, low: int = 1) -> list:
    """容許序列 n > i_1 > ⋯ > i_m ≥ low（{low..n−1} 的子集，降冪）；() 是 0 胞腔。依維數排（同維依字典序倒排）。"""
    idx = list(range(n - 1, low - 1, -1))
    out = [c for r in range(len(idx) + 1) for c in itertools.combinations(idx, r)]
    return sorted(out, key=lambda c: (sum(c), tuple(-x for x in c)))


def so_dim(n: int) -> int:
    return n * (n - 1) // 2


def cell_series(n: int, low: int = 1) -> list:
    s = [1]
    for i in range(low, n):
        s = [a + b for a, b in itertools.zip_longest(s + [0] * i, [0] * i + s, fillvalue=0)]
    return s


def p_i(i: int, n: int) -> int:
    p = 1
    while i * p < n:
        p *= 2
    return p


def so_z2_series(n: int) -> list:
    """T3D.2：∏_{i 奇 < n} (1 + t^i + ⋯ + t^{i(p_i−1)})。"""
    s = [1]
    for i in range(1, n, 2):
        f = [0] * (i * (p_i(i, n) - 1) + 1)
        for k in range(p_i(i, n)):
            f[i * k] = 1
        s = [sum(s[a] * f[c - a] for a in range(len(s)) if 0 <= c - a < len(f)) for c in range(len(s) + len(f) - 1)]
    return s


def _z2_poly_mul(a: set, b: set, caps) -> set:
    out = set()
    for x in a:
        for y in b:
            z = tuple(i + j for i, j in zip(x, y))
            if all(zi < c for zi, c in zip(z, caps)):
                out ^= {z}
    return out


def rho_star_rank(n: int) -> dict:
    """T3D.2 的證明：ρ* 把 H^*(SO(n);ℤ_2) 的基 ∏_{i 奇} β_i^{k_i}（k_i < p_i）送到 ℤ_2[α_1..α_{n−1}]/(α_j^{j+1}) 裡，像的 ℤ_2 秩＝2^{n−1}（單射）。"""
    r = n - 1
    caps = [j + 2 for j in range(r)]                    # α_j^{j+1} = 0 ⇒ 指數 ≤ j（j 從 1 起）
    caps = [j + 1 for j in range(1, r + 1)]
    one = {tuple([0] * r)}

    def beta(i):
        return {tuple(i if t == j else 0 for t in range(r)) for j in range(r) if i < caps[j]}
    odd = list(range(1, n, 2))
    imgs = []
    for ks in itertools.product(*[range(p_i(i, n)) for i in odd]):
        P = set(one)
        for i, k in zip(odd, ks):
            for _ in range(k):
                P = _z2_poly_mul(P, beta(i), caps)
        imgs.append(P)
    keys = {}
    for P in imgs:
        for m in P:
            keys.setdefault(m, len(keys))
    M = np.zeros((len(imgs), max(len(keys), 1)), dtype=np.int64)
    for a, P in enumerate(imgs):
        for m in P:
            M[a, keys[m]] = 1
    return {"basis": len(imgs), "rank": ACo.rank_p(M, 2), "cells": 2 ** (n - 1)}


def so_chain_complex(n: int, low: int = 1) -> "AH.ChainComplex":
    """P3D.3：胞腔 e^I（I 容許，i_m ≥ low），d e^i = 2e^{i−1}（i 偶）、0（i 奇）；d(e^{i_1}⋯e^{i_m}) = Σ_j (−1)^{i_1+⋯+i_{j−1}} e^{i_1}⋯de^{i_j}⋯e^{i_m}，
    i_j − 1 = i_{j+1} 的項為 0；i_j − 1 < low 的項為 0（Stiefel V_{n,n−low}：那些胞腔在 SO(low) 裡）。"""
    cells = so_cells(n, low)
    top = sum(range(low, n))
    by = {d: [c for c in cells if sum(c) == d] for d in range(top + 1)}
    idx = {d: {c: k for k, c in enumerate(by[d])} for d in by}
    d = {}
    for dim in range(1, top + 1):
        M = np.zeros((len(by[dim - 1]), len(by[dim])), dtype=object)
        for col, I in enumerate(by[dim]):
            for j, i in enumerate(I):
                if i % 2:
                    continue
                new = i - 1
                if new < low or (j + 1 < len(I) and I[j + 1] == new):
                    continue
                J = I[:j] + (new,) + I[j + 1:]
                M[idx[dim - 1][J], col] += 2 * (-1) ** sum(I[:j])
        d[dim] = M
    names = {dm: ["e^{" + ",".join(str(i) for i in c) + "}" if c else "e^0" for c in by[dm]] for dm in by}
    return AH.ChainComplex([len(by[k]) for k in range(top + 1)], d, names, f"SO({n})" if low == 1 else f"V({n},{n - low})")


def so_chain_tensor(n: int) -> "AH.ChainComplex":
    """C_*(SO(2k+1)) ≅ C²⊗C⁴⊗⋯⊗C^{2k}、C_*(SO(2k+2)) ≅ ⋯⊗C^{2k+1}；C^{2i} = ⟨e⁰, e^{2i−1}, e^{2i}, e^{2i}e^{2i−1}⟩（d e^{2i} = 2e^{2i−1}）。"""
    blocks = []
    k = (n - 1) // 2
    for i in range(1, k + 1):
        dims = [0] * (4 * i)
        dims[0] = dims[2 * i - 1] = dims[2 * i] = dims[4 * i - 1] = 1
        blocks.append(AH.ChainComplex(dims, {2 * i: [[2]]}, None, f"C{2 * i}"))
    if n % 2 == 0:
        dims = [0] * n
        dims[0] = dims[n - 1] = 1
        blocks.append(AH.ChainComplex(dims, {}, None, f"C{n - 1}"))
    C = blocks[0]
    for B in blocks[1:]:
        C = C.tensor(B)
    return C


def so_homology(n: int) -> dict:
    a = [canon(G) for G in so_chain_complex(n).groups()]
    b = [canon(G) for G in so_chain_tensor(n).groups()]
    return {"formula": a, "tensor": b}


def so_free_degs(n: int) -> list:
    k = (n - 1) // 2
    degs = [4 * i - 1 for i in range(1, k + 1)]
    if n % 2 == 0:
        degs.append(n - 1)
    return degs


def so_free_series(n: int) -> list:
    return ASt.ext_series(so_free_degs(n), so_dim(n))


def stiefel_homology(n: int, k: int = 2) -> list:
    return [canon(G) for G in so_chain_complex(n, n - k).groups()]


def stiefel_vs_gysin(n: int) -> dict:
    """V_{n+1,2}（Sⁿ 的單位切叢）：胞腔（P3D.3 型公式）的 H^* vs ASt.unit_tangent(n) 的 Gysin。"""
    C = so_chain_complex(n + 1, n - 1)
    return {"cell": [canon(G) for G in ACo.cohomology(C)], "gysin": [canon(G) for G in ASt.unit_tangent(n)["gysin"]]}


def rotation_from_vector(x) -> np.ndarray:
    """φ(x)：繞軸 x 轉 |x|π（Rodrigues）。|x| = 1 時 φ(x) = φ(−x)。"""
    x = np.asarray(x, float)
    r = np.linalg.norm(x)
    if r < 1e-14:
        return np.eye(3)
    k = x / r
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    th = r * math.pi
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


def reflection(v) -> np.ndarray:
    v = np.asarray(v, float)
    return np.eye(len(v)) - 2 * np.outer(v, v) / (v @ v)


def rho_v(v) -> np.ndarray:
    e1 = np.zeros(len(v))
    e1[0] = 1
    return reflection(v) @ reflection(e1)


def rotation_angle(R) -> float:
    """平面旋轉（2×2）或 3×3 旋轉的角度（度）。"""
    R = np.asarray(R, float)
    if R.shape == (2, 2):
        return math.degrees(math.atan2(R[1, 0], R[0, 0]))
    return math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2))))


def meridian_double(psi: float) -> float:
    """p. 295：v 與南極 −e_n 夾角 ψ（下半條經線）⇒ r(v)(e_n) 與南極夾角 2ψ。回傳 r(v)(e_2) 的夾角（n = 2 的切面）。"""
    v = np.array([math.sin(psi), -math.cos(psi)])
    w = reflection(v) @ np.array([0.0, 1.0])
    return math.acos(max(-1.0, min(1.0, -w[1])))


def quat_mul(a, b) -> np.ndarray:
    a1, b1, c1, d1 = a
    a2, b2, c2, d2 = b
    return np.array([a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
                     a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2])


def _qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])


def psi_so4(u, v) -> np.ndarray:
    """ψ(u, v)：w ↦ u w v⁻¹（u, v ∈ S³）的 4×4 矩陣。"""
    return np.column_stack([quat_mul(quat_mul(u, e), _qconj(v)) for e in np.eye(4)])


def belt_lift(k: int, N: int = 200) -> np.ndarray:
    """（書外）繞 z 軸轉 2πk 的迴圈在 S³（單位四元數）上的提升 q(t) = (cos πkt, 0, 0, sin πkt) 的終點：(−1)^k ⇒ 2π 迴圈不零倫、4π 迴圈零倫。"""
    t = np.linspace(0, 1, N + 1)
    q = np.column_stack([np.cos(math.pi * k * t), 0 * t, 0 * t, np.sin(math.pi * k * t)])
    return q[-1]


# =============================================================================
# 五、3.E Bockstein
# =============================================================================
def bockstein_ranks(C, p: int) -> dict:
    """上鏈層次的 β：H^n(C;ℤ_p) → H^{n+1}(C;ℤ_p)。上閉鏈 φ（mod p）提升到 0..p−1 的整數 φ̃，δφ̃ = pη，β[φ] = [η mod p]。
    回傳 dims（dim H^n）、rank（β_n 的秩）、bh（Bockstein 上同調的維數）、sq_zero（β² = 0 的檢查）。"""
    top = C.top

    def delta(n):                                   # δ_n：C^n → C^{n+1}（c_{n+1} × c_n 的整數矩陣）
        if C.dim(n + 1) == 0 or C.dim(n) == 0:
            return np.zeros((C.dim(n + 1), C.dim(n)), dtype=object)
        return np.array(AH.Z(C.d(n + 1)).T, dtype=object)

    def rk(vecs):
        return ACo.rank_p(np.array(vecs, dtype=np.int64), p) if vecs else 0
    dims, Zs, Bs = [], [], []
    for n in range(top + 1):
        c = C.dim(n)
        if c == 0:
            Zn, Bn = [], []
        else:
            Dn = np.array(delta(n), dtype=np.int64) % p
            Zn = ACo.nullspace_p(Dn, p) if Dn.shape[0] else [np.eye(c, dtype=np.int64)[:, j] for j in range(c)]
            Dm = delta(n - 1) if n > 0 else np.zeros((c, 0), dtype=object)
            Bn = [np.array([int(x) % p for x in Dm[:, j]], dtype=np.int64) for j in range(Dm.shape[1])]
        dims.append(len(Zn) - rk(Bn))
        Zs.append(Zn)
        Bs.append(Bn)
    rank = []
    for n in range(top + 1):
        if n == top or not Zs[n] or C.dim(n + 1) == 0:
            rank.append(0)
            continue
        D = delta(n)
        E = []
        for z in Zs[n]:
            w = AH.mm(D, np.array([int(x) for x in z], dtype=object).reshape(-1, 1)).flatten()
            assert all(int(x) % p == 0 for x in w)                     # φ̃ 是 mod p 上閉鏈
            E.append(np.array([(int(x) // p) % p for x in w], dtype=np.int64))
        rank.append(rk(Bs[n + 1] + E) - rk(Bs[n + 1]))
    bh = [dims[n] - rank[n] - (rank[n - 1] if n > 0 else 0) for n in range(top + 1)]
    return {"dims": dims, "rank": rank, "bh": bh}


def bh_minimal(Hcoh, p: int) -> dict:
    """P3E.3（由 ℤ 上同調 H^n）：rank β_n = H^{n+1} 裡恰為 ℤ_p 的直和項數；BH^n = rank H^n ＋ H^n 與 H^{n+1} 裡 ℤ_{p^k}（k>1）的項數。
    dim H^n(;ℤ_p) = rank H^n ＋ H^n 與 H^{n+1} 的 p 準素項數（UCT）。"""
    def cnt(G, cond):
        return sum(1 for q in ACo.primary(G)[1] if q % p == 0 and cond(q))

    def g(n):
        return Hcoh[n] if 0 <= n < len(Hcoh) else O
    top = len(Hcoh) - 1
    rank = [cnt(g(n + 1), lambda q: q == p) for n in range(top + 1)]
    bh = [g(n)[0] + cnt(g(n), lambda q: q > p) + cnt(g(n + 1), lambda q: q > p) for n in range(top + 1)]
    dims = [g(n)[0] + cnt(g(n), lambda q: True) + cnt(g(n + 1), lambda q: True) for n in range(top + 1)]
    return {"dims": dims, "rank": rank, "bh": bh}


def minimal_block(k: int, n: int = 1) -> "AH.ChainComplex":
    """P3E.3 的最小鏈複形：x 在 n 維、y 在 n+1 維，∂y = kx（加一個 0 胞腔讓空間連通時不用）。"""
    dims = [0] * (n + 2)
    dims[n] = dims[n + 1] = 1
    return AH.ChainComplex(dims, {n + 1: [[k]]}, None, f"Z->{k}Z")


def p3e3_table(ks=(2, 3, 4, 8, 9), ps=(2, 3)) -> dict:
    out = {}
    for k in ks:
        for p in ps:
            C = minimal_block(k)
            a = bockstein_ranks(C, p)["bh"][1:3]
            b = bh_minimal([canon(G) for G in ACo.cohomology(C)], p)["bh"][1:3]
            out[(k, p)] = (tuple(a), tuple(b))
    return out


def lens_ring(m: int, n: int) -> dict:
    """E3E.2：H^*(S^{2n+1}/ℤ_m; ℤ_m) 的基 x^ε y^k（度數 ε+2k ≤ 2n+1）；乘法 x² = (m/2)y（m 偶）或 0；β(x y^k) = y^{k+1}、β(y^k) = 0。
    m 奇質數時檢查導子 β(ab) = βa·b + (−1)^{|a|} a·βb；β 的秩 vs 胞腔上鏈的 bockstein_ranks(AH.cw_lens(m, n+1), m)。"""
    basis = [(e, k) for k in range(n + 1) for e in (0, 1)]
    half = m // 2 if m % 2 == 0 else 0

    def mul(a, b):
        (e1, k1), (e2, k2) = a, b
        if e1 + e2 == 2:
            return {(0, k1 + k2 + 1): half % m} if half % m and k1 + k2 + 1 <= n else {}
        k = k1 + k2
        return {(e1 + e2, k): 1} if k <= n else {}

    def beta(a):
        e, k = a
        return {(0, k + 1): 1} if e == 1 and k + 1 <= n else {}

    def add(*ds):
        out = {}
        for c, d in ds:
            for kk, v in d.items():
                out[kk] = (out.get(kk, 0) + c * v) % m
        return {kk: v for kk, v in out.items() if v}

    def mul_el(A, B):
        return add(*[(x * y, mul(a, b)) for a, x in A.items() for b, y in B.items()])

    def beta_el(A):
        return add(*[(x, beta(a)) for a, x in A.items()])
    deriv = True
    if m % 2:
        for a in basis:
            for b in basis:
                lhs = beta_el(mul(a, b))
                rhs = add((1, mul_el(beta(a), {b: 1})), ((-1) ** (a[0]), mul_el({a: 1}, beta(b))))
                deriv &= lhs == rhs
    ring_rank = [1 if beta(a) else 0 for a in sorted(basis, key=lambda t: t[0] + 2 * t[1])]
    ok_cells = None
    if all(m % q for q in range(2, int(math.isqrt(m)) + 1)) and m > 1:
        ok_cells = bockstein_ranks(AH.cw_lens(m, n + 1), m)["rank"]
    return {"basis": sorted(basis, key=lambda t: t[0] + 2 * t[1]), "x2": half % m, "derivation": deriv, "ring_rank": ring_rank, "cell_rank": ok_cells}


def x_square_mod(m: int, k: int) -> dict:
    """3.E 習題 1：H^*(K(ℤ_m,1); ℤ_k)（k | m）裡 x² = c·y：胞腔杯積（ACo.moore_square(m) 的值 mod k）vs 規則（m/k 偶 ⇒ 0；奇 ⇒ k/2）。"""
    cell = ACo.moore_square(m)["value"] % k
    rule = 0 if (m // k) % 2 == 0 else (k // 2 if k % 2 == 0 else 0)
    return {"cell": cell, "rule": rule}


def rp_square_beta(N: int = 8) -> dict:
    """E3E.5：ℤ_2[x, y]，β x^a y^b = a x^{a+1}y^b + b x^a y^{b+1}（mod 2）。每個度數 n：dim、rank β_n、dim Ker β_n；
    H^n(ℝP^∞×ℝP^∞;ℤ) = ℤ（n = 0）或 ℤ_2^{rank β_{n−1}}（C3E.4：沒有 4 階元素）；Im β 的維數 vs ℤ_2[x², y²]·{1, x²y+xy²} 的單項式數。"""
    def mono(n):
        return [(a, n - a) for a in range(n + 1)]

    def beta(a, b):
        out = set()
        if a % 2:
            out ^= {(a + 1, b)}
        if b % 2:
            out ^= {(a, b + 1)}
        return out
    rank, ker, dim = [], [], []
    for n in range(N + 1):
        src, tgt = mono(n), mono(n + 1)
        M = np.zeros((len(tgt), len(src)), dtype=np.int64)
        for j, (a, b) in enumerate(src):
            for t in beta(a, b):
                M[tgt.index(t), j] = 1
        r = ACo.rank_p(M, 2)
        rank.append(r)
        ker.append(len(src) - r)
        dim.append(len(src))
    H = [Z] + [(0, tuple([2] * rank[n - 1])) for n in range(1, N + 1)]
    im_formula = [sum(1 for a in range(0, n + 1, 2) if (n - a) % 2 == 0) + (sum(1 for a in range(0, n - 2, 2) if (n - 3 - a) % 2 == 0) if n >= 3 else 0)
                  if n else 0 for n in range(N + 1)]                                        # 正維數部分（1 本身不在 Im β）
    im = [0] + [rank[n - 1] for n in range(1, N + 1)]
    ker_eq_im = all(ker[n] == im[n] for n in range(1, N + 1))
    nu = {(2, 1), (1, 2)}
    nu2 = _z2_poly_mul(nu, nu, (99, 99))
    rel = nu2 ^ {(4, 2)} ^ {(2, 4)}                  # ν² + λ²μ + λμ²，ρλ = x²、ρμ = y²
    return {"dim": dim, "rank": rank, "ker": ker, "im": im, "im_formula": im_formula, "H": H, "ker_eq_im": ker_eq_im,
            "nu_relation_zero": not rel, "beta_xy": sorted(beta(1, 1)), "beta_x2y": sorted(beta(2, 1))}


def rp2_integral(N: int = 8) -> list:
    """第二種：ℝP^{N+1} × ℝP^{N+1} 的胞腔乘積 → ACo.cohomology，取 0..N。"""
    P = AH.cw_rp(N + 1).tensor(AH.cw_rp(N + 1))
    return [canon(G) for G in ACo.cohomology(P)[:N + 1]]


def lattice_beta_edges(N: int = 6) -> dict:
    """p. 306 的圖：格點 (a, b) = x^a y^b（0..N）；β 的線段（a 奇 → (a+1, b)；b 奇 → (a, b+1)）；點型 "oo"（兩個奇：實心點）、"mixed"（菱形）、"ee"（圓圈）。"""
    edges, kinds = [], {}
    for a in range(N + 1):
        for b in range(N + 1):
            kinds[(a, b)] = "oo" if a % 2 and b % 2 else ("ee" if a % 2 == 0 and b % 2 == 0 else "mixed")
            if a % 2 and a + 1 <= N:
                edges.append(((a, b), (a + 1, b)))
            if b % 2 and b + 1 <= N:
                edges.append(((a, b), (a, b + 1)))
    return {"edges": edges, "kinds": kinds}


def e3e6() -> dict:
    """E3E.6：X_1 = S²×S² ∪_2 e³、X_2 = S²∨S²∨S⁴ ∪_2 e³（同一個胞腔鏈複形 e⁰, e²_1, e²_2, e³, e⁴，∂e³ = 2e²_2）、Y = M(ℤ_2, 2)（f⁰, f², f³）。
    H^*(X_i×Y;ℤ)（ACo.cohomology）；φ = (e³×f²)* + (e²_2×f³)* 是整數上閉鏈、不是上邊緣、2φ 是；(e⁴×f³)* 是 H⁷ = ℤ_2 的生成元；
    杯積 (e²_1×f⁰)⌣φ = (e²_1⌣e³)×f² + (e²_1⌣e²_2)×f³（叉積的乘法，環資料）：X_1 給 e⁴×f³、X_2 給 0。"""
    X = AH.ChainComplex([1, 0, 2, 1, 1], {3: [[0], [2]]}, {0: ["e^0"], 2: ["e^2_1", "e^2_2"], 3: ["e^3"], 4: ["e^4"]}, "X")
    Y = AH.ChainComplex([1, 0, 1, 1], {3: [[2]]}, {0: ["f^0"], 2: ["f^2"], 3: ["f^3"]}, "Y")
    P = X.tensor(Y)
    H = [canon(G) for G in ACo.cohomology(P)]
    n5 = P.name(5)
    phi = np.zeros(len(n5), dtype=object)
    phi[n5.index("e^3\\times f^2")] = 1
    phi[n5.index("e^2_2\\times f^3")] = 1
    d6 = P.d(6)
    cocycle = all(x == 0 for x in AH.mm(AH.Z(d6.T), phi.reshape(-1, 1)).flatten())
    D4 = AH.Z(P.d(5).T)                                   # δ_4：C^4 → C^5
    in_im = ACo.in_lattice(D4, phi)
    two_in_im = ACo.in_lattice(D4, 2 * phi)
    n7 = P.name(7)
    top = np.zeros(len(n7), dtype=object)
    top[n7.index("e^4\\times f^3")] = 1
    top_nonzero = not ACo.in_lattice(AH.Z(P.d(7).T), top)
    rings = {"X1": {("e^2_1", "e^2_2"): "e^4"}, "X2": {}}
    prods = {}
    for nm, R in rings.items():
        terms = []
        for (c, d) in (("e^3", "f^2"), ("e^2_2", "f^3")):          # (e²_1×f⁰)(c×d) = (−1)^{|f⁰||c|}(e²_1 c)×(f⁰ d)
            r = R.get(("e^2_1", c))
            if r:
                terms.append(f"{r}\\times {d}")
        prods[nm] = " + ".join(terms) if terms else "0"
    return {"H": H, "cocycle": cocycle, "phi_coboundary": in_im, "two_phi_coboundary": two_in_im, "top_nonzero": top_nonzero,
            "products": prods, "cells": tuple(P.dims), "HX": [canon(G) for G in ACo.cohomology(X)], "HY": [canon(G) for G in ACo.cohomology(Y)]}


class SORing:
    """H^*(SO(n);ℤ_2) = ⊗_{i 奇} ℤ_2[β_i]/(β_i^{p_i})（T3D.2）：單項式 = 奇數 i 的指數元組。
    β(β_{2i−1}) = β_{2i}，β_{2^a o} = β_o^{2^a}（o 奇）；β 是導子（mod 2 交換）。"""

    def __init__(self, n: int):
        self.n = n
        self.odd = list(range(1, n, 2))
        self.caps = [p_i(i, n) for i in self.odd]

    def deg(self, e) -> int:
        return sum(a * i for a, i in zip(e, self.odd))

    def basis(self) -> list:
        return list(itertools.product(*[range(c) for c in self.caps]))

    def mul(self, A: set, B: set) -> set:
        return _z2_poly_mul(A, B, self.caps)

    def gen(self, j: int) -> set:
        """β_j（任意 j < n）：j = 2^a·o ⇒ β_o^{2^a}；j ≥ n 或超出截斷 ⇒ 0。"""
        a, o = 0, j
        while o % 2 == 0:
            o //= 2
            a += 1
        if j >= self.n:
            return set()
        k = self.odd.index(o)
        e = 2 ** a
        if e >= self.caps[k]:
            return set()
        return {tuple(e if t == k else 0 for t in range(len(self.odd)))}

    def beta(self, e) -> set:
        out = set()
        for k, i in enumerate(self.odd):
            if e[k] % 2 == 0:
                continue                                     # k·β_i^{k−1}β(β_i)，k 偶 ⇒ 0（mod 2）
            rest = tuple(e[t] - (1 if t == k else 0) for t in range(len(e)))
            out ^= self.mul({rest}, self.gen(i + 1))
        return out

    def beta_set(self, A: set) -> set:
        out = set()
        for e in A:
            out ^= self.beta(e)
        return out

    def tex(self, A: set) -> str:
        if not A:
            return "0"
        terms = []
        for e in sorted(A, key=lambda t: (self.deg(t), t)):
            f = "".join(rf"\beta_{{{i}}}" + (rf"^{{{a}}}" if a > 1 else "") for a, i in zip(e, self.odd) if a)
            terms.append(f or "1")
        return "+".join(terms)


def so_bockstein(n: int) -> dict:
    """E3E.7：β 在 H^*(SO(n);ℤ_2) 上的秩、Ker、BH；BH 維數 vs 自由部分的秩（3.D 的 Smith）；H^i(SO(n);ℤ) 的撓＝ℤ_2^{rank β_{i−1}} vs ACo.cohomology(3.D)。"""
    R = SORing(n)
    B = R.basis()
    D = so_dim(n)
    by = {d: [e for e in B if R.deg(e) == d] for d in range(D + 1)}
    rank, dim = [], []
    for d in range(D + 1):
        src, tgt = by[d], by.get(d + 1, [])
        M = np.zeros((max(len(tgt), 1), max(len(src), 1)), dtype=np.int64)
        for j, e in enumerate(src):
            for t in R.beta(e):
                M[tgt.index(t), j] = 1
        rank.append(ACo.rank_p(M, 2) if src and tgt else 0)
        dim.append(len(src))
    bh = [dim[d] - rank[d] - (rank[d - 1] if d else 0) for d in range(D + 1)]
    sq = all(not R.beta_set(R.beta(e)) for e in B)
    Hz = [canon(G) for G in ACo.cohomology(so_chain_complex(n))]
    free = [G[0] for G in Hz]
    tors_pred = [(free[i], tuple([2] * (rank[i - 1] if i else 0))) for i in range(D + 1)]
    return {"dim": dim, "rank": rank, "bh": bh, "beta_sq_zero": sq, "H_Z": Hz, "free": free, "H_pred": [canon(G) for G in tors_pred]}


def so5_generators() -> dict:
    """E3E.7 的 SO(5)：ρx = β_1²、ρy = β_1³ + β_3、ρz = β_1⁷ 都在 Ker β；ρ(y²) = β_1⁶ = ρ(x³) ≠ 0；β(β_1β_3) = β_1²β_3 + β_1⁵。"""
    R = SORing(5)
    b1, b3 = R.gen(1), R.gen(3)

    def pw(A, k):
        P = {(0, 0)}
        for _ in range(k):
            P = R.mul(P, A)
        return P
    x, y, z = pw(b1, 2), pw(b1, 3) ^ b3, pw(b1, 7)
    return {"ker": all(not R.beta_set(v) for v in (x, y, z)), "y2": R.tex(R.mul(y, y)), "x3": R.tex(pw(x, 3)),
            "y2_eq_x3": R.mul(y, y) == pw(x, 3), "y2_nonzero": bool(R.mul(y, y)), "beta_b1b3": R.tex(R.beta((1, 1))),
            "beta_b1": R.tex(R.beta((1, 0))), "beta_b3": R.tex(R.beta((0, 1))), "b1_4_nonzero": bool(pw(b1, 4))}


def so7_graph() -> dict:
    """p. 309 的 SO(7) 圖：頂點＝相異 β_i（i = 1..6）的乘積（64 個，標籤如 "135"；單位元記 "∅"），維數＝下標和（0..21）；邊＝β 的像裡出現的頂點。
    左右對稱：每個維數 d 的頂點數＝21−d 的頂點數（Poincaré 對偶）。"""
    R = SORing(7)
    lab = {}
    for e in R.basis():
        S = []                                           # β_1^a = β_1^{a_0}β_2^{a_1}β_4^{a_2}（二進位）、β_3^b = β_3^{b_0}β_6^{b_1}、β_5^c
        for k, i in enumerate(R.odd):
            a, t = e[k], i
            while a:
                if a % 2:
                    S.append(t)
                a //= 2
                t *= 2
        lab[e] = "".join(str(s) for s in sorted(S)) or "∅"
    nodes = {lab[e]: R.deg(e) for e in R.basis()}
    edges = [(lab[e], lab[t]) for e in R.basis() for t in sorted(R.beta(e))]
    counts = [sum(1 for v in nodes.values() if v == d) for d in range(22)]
    return {"nodes": nodes, "edges": edges, "counts": counts, "symmetric": counts == counts[::-1], "maxdim": max(nodes.values())}


# =============================================================================
# 六、3.F 極限與 Ext
# =============================================================================
def direct_limit_rep(maps, i: int, g: int) -> Fraction:
    """G_0 →a_0 G_1 →a_1 ⋯（都是 ℤ）：G_i ↔ (1/∏_{j<i} a_j)ℤ，g ∈ G_i ↦ g/∏_{j<i} a_j。"""
    den = 1
    for a in maps[:i]:
        den *= a
    return Fraction(g, den)


def telescope_complex(p: int, N: int, n: int = 2) -> "AH.ChainComplex":
    """度數 p 的 Sⁿ → Sⁿ 望遠鏡的前 N 節（X_0..X_N 與 N 個映射柱）：胞腔 e⁰_i、eⁿ_i（i ≤ N）、e¹_i、e^{n+1}_i（i < N）；
    ∂e¹_i = e⁰_{i+1} − e⁰_i、∂e^{n+1}_i = p·eⁿ_{i+1} − eⁿ_i（n ≥ 2）。"""
    assert n >= 2
    dims = [0] * (n + 2)
    dims[0], dims[1], dims[n], dims[n + 1] = N + 1, N, N + 1, N
    d1 = np.zeros((N + 1, N), dtype=object)
    dn = np.zeros((N + 1, N), dtype=object)
    for i in range(N):
        d1[i, i], d1[i + 1, i] = -1, 1
        dn[i, i], dn[i + 1, i] = -1, p
    return AH.ChainComplex(dims, {1: d1, n + 1: dn}, None, "T")


def telescope_h(p: int, N: int, n: int = 2) -> dict:
    """H_n(T_N) = ℤ（T_N ≃ X_N）；eⁿ_i 的類 = p^{N−i}·(eⁿ_N 的類) ⇒ 極限裡 eⁿ_i ↦ 1/p^i。"""
    T = telescope_complex(p, N, n)
    H = T.homology()
    gen = H[n].free_gens[0]
    # e^n_i 的類在 H_n = ℤ 裡的座標：解 e^n_i ≡ c·gen mod Im ∂
    coords = []
    B = AH.Z(T.d(n + 1))
    for i in range(N + 1):
        v = np.zeros(N + 1, dtype=object)
        v[i] = 1
        for c in range(-p ** N - 1, p ** N + 2):
            if ACo.in_lattice(B, v - c * np.array(gen, dtype=object)):
                coords.append(c)
                break
    return {"groups": [canon(G) for G in T.groups()], "coords": coords}


def padic_residues(x, p: int, k: int) -> list:
    """x（整數或分母與 p 互質的分數）在 ℤ/p^j 的餘數，j = 1..k。"""
    x = Fraction(x)
    out = []
    for j in range(1, k + 1):
        q = p ** j
        out.append(int(x.numerator * pow(x.denominator, -1, q)) % q)
    return out


def padic_digits(x, p: int, k: int) -> list:
    """p 進位數字 b_0, b_1, …, b_{k−1}（由 x mod p^k）。"""
    r = padic_residues(x, p, k)[-1]
    return [(r // p ** i) % p for i in range(k)]


def padic_add(a: list, b: list, p: int) -> list:
    out, c = [], 0
    for x, y in zip(a, b):
        s = x + y + c
        out.append(s % p)
        c = s // p
    return out


def padic_mul_small(a: list, m: int, p: int) -> list:
    """逐位乘一個小整數 m（帶進位）→ [(位, 進位)]。"""
    out, c = [], 0
    for x in a:
        s = x * m + c
        out.append((s % p, s // p))
        c = s // p
    return out


def padic_tree(p: int, depth: int) -> dict:
    """餘數樹：第 k 層＝ℤ/p^k 的 p^k 個餘數，父節點＝mod p^{k−1}。"""
    levels = [[0]] + [list(range(p ** k)) for k in range(1, depth + 1)]
    parent = {(k, r): (k - 1, r % p ** (k - 1)) for k in range(1, depth + 1) for r in levels[k]}
    return {"levels": levels, "parent": parent, "sizes": [len(L) for L in levels]}


def lim1_truncated(p: int, N: int) -> dict:
    """φ*（N×N 截斷：對角 p、對角線下 −1）的餘核：AH.smith vs det（Bareiss）vs sympy 的不變因子 ⇒ ℤ_{p^N}。"""
    M = np.zeros((N, N), dtype=object)
    for i in range(N):
        M[i, i] = p
        if i + 1 < N:
            M[i + 1, i] = -1
    S = AH.smith(M)
    return {"coker": AH.cokernel(M), "det": abs(AH.det_int(M)), "sympy": AH.smith_sympy_diag(M), "diag": [int(x) for x in S.diag]}


def lim1_is_integer(x, p: int, K: int = 12) -> dict:
    """E3F.7：δ(y) = (y_1 − p y_2, y_2 − p y_3, …)；x = Σ b_j p^j ∈ ℤ̂_p 的序列 (b_0, b_1, …) 在 Im δ 裡 ⟺ y_1 ≡ x mod p^K（所有 K）有整數解 ⟺ x ∈ ℤ。
    判準（有限截斷）：後半的 p 進位數字全是 0（x ≥ 0 的整數）或全是 p−1（負整數）。"""
    r = padic_residues(x, p, K)
    tail = padic_digits(x, p, K)[K // 2:]
    stab = all(d == 0 for d in tail) or all(d == p - 1 for d in tail)
    return {"residues": r, "integer_like": stab, "is_integer": Fraction(x).denominator == 1}


def mittag_leffler(kind: str = "times_p", n: int = 5, p: int = 2) -> dict:
    """G_{i+k} → G_i 的像在 G_i 裡的指數：×p 的 ℤ 鏈：p^k（不穩定 ⇒ lim¹ ≠ 0）；ℤ_{p^{i+1}} ↠ ℤ_{p^i}：1（穩定 ⇒ lim¹ = 0）。"""
    if kind == "times_p":
        idx = [p ** k for k in range(n)]
    else:
        idx = [1] * n
    return {"index": idx, "stable": len(set(idx[-2:])) == 1}


def ext_zpinf_zp(p: int, N: int = 6) -> dict:
    """3.F 習題 6：Ext(ℤ_{p^∞}, ℤ_p)：φ(e_1) = p e_1、φ(e_j) = p e_j − e_{j−1} 的轉置 mod p（截斷 N）的餘核＝ℤ_p；核＝0（Hom(ℤ_{p^∞}, ℤ_p) = 0）。"""
    out = []
    for n in range(1, N + 1):
        M = np.zeros((n, n), dtype=object)                 # φ_N 的轉置：(φ*f)_j = p f_j − f_{j−1}
        for j in range(n):
            M[j, j] = p
            if j >= 1:
                M[j, j - 1] = -1
        out.append(canon(ACo._coker_mod(M, n, p)))
    return {"coker": out}


def milnor_table() -> dict:
    return {"E3F9": {"H_n": r"\mathbb{Z}[1/p]", "H^n": "0", "H^{n+1}": ZP_HAT + r"/\mathbb{Z}"},
            "E3F10": {"H_n": r"\mathbb{Z}_{p^\infty}", "H^n": "0", "H^{n+1}": ZP_HAT},
            "Ext": {r"\mathrm{Ext}(\mathbb{Z}_{p^\infty},\mathbb{Z})": ZP_HAT, r"\mathrm{Ext}(\mathbb{Z}[1/p],\mathbb{Z})": ZP_HAT + r"/\mathbb{Z}"}}


def _ker_coker_mult(n: int, m: int) -> tuple:
    """×n：ℤ_m → ℤ_m 的核與餘核的階（窮舉）。"""
    img = {(n * x) % m for x in range(m)}
    ker = sum(1 for x in range(m) if (n * x) % m == 0)
    return ker, m // len(img)


def _order(G):
    return AHt.order(G)


def hom_ext_six(m: int, n: int) -> dict:
    """P3F.11 對 0 → ℤ →n ℤ → ℤ_n → 0、G = ℤ_m：
    (1) 0 → Hom(G,ℤ) → Hom(G,ℤ) → Hom(G,ℤ_n) → Ext(G,ℤ) →×n Ext(G,ℤ) → Ext(G,ℤ_n) → 0：0, 0, ℤ_(m,n), ℤ_m, ℤ_m, ℤ_(m,n)；
    (2) 0 → Hom(ℤ_n,G) → Hom(ℤ,G) →×n Hom(ℤ,G) → Ext(ℤ_n,G) → Ext(ℤ,G) → Ext(ℤ,G) → 0。階：ACo 的 hom_group／ext_group vs ×n 的窮舉。"""
    G = zm(m)
    # 第一條：Hom(G, ·)、Ext(G, ·)；ACo 的 hom_group(H, m') = Hom(H, ℤ_m')，這裡要 Hom(ℤ_m, A)：Hom(ℤ_m, ℤ) = 0、Hom(ℤ_m, ℤ_n) = ℤ_gcd
    seq1 = [O, O, ACo.hom_group(G, n), ACo.ext_group(G, 0), ACo.ext_group(G, 0), ACo.ext_group(G, n)]
    k, c = _ker_coker_mult(n, m)
    exact1 = _order(seq1[2]) == k and _order(seq1[5]) == c
    seq2 = [ACo.hom_group(zm(n), m), ACo.hom_group(Z, m), ACo.hom_group(Z, m), ACo.ext_group(zm(n), m), ACo.ext_group(Z, m), ACo.ext_group(Z, m)]
    exact2 = _order(seq2[0]) == k and _order(seq2[3]) == c and seq2[4] == O
    return {"seq1": seq1, "seq2": seq2, "ker": k, "coker": c, "exact": exact1 and exact2, "gcd": math.gcd(m, n)}


def err_ext_sum() -> dict:
    """讀本 L545 的勘誤：Ext(A, ⊕B_i) ≅ ⊕Ext(A, B_i) 只在 A 有限生成時成立。
    反例 A = ℚ、B_p = ℤ_p：×p 在 ℚ 上可逆 ⇒ 在 Ext(ℚ, ℤ_p) 上可逆；×p 在 ℤ_p 上為 0 ⇒ 在 Ext 上為 0 ⇒ Ext(ℚ, ℤ_p) = 0，所以右邊 = 0；
    左邊 Ext(ℚ, ⊕_p ℤ_p) ≠ 0（文字；有限生成的情形用 ACo.ext_group 核對直和公式）。"""
    fg_ok = True
    for A in (zm(4), gsum(Z, zm(6)), zm(12)):
        for Bs in ((2, 3), (4, 6), (5, 5)):
            lhs = ACo.ext_group(A, math.lcm(*Bs)) if math.gcd(*Bs) == 1 else None
            if lhs is not None:
                rhs = canon(gsum(*[ACo.ext_group(A, b) for b in Bs]))
                fg_ok &= same(lhs, rhs)
    return {"fg_ok": fg_ok, "text": "A=ℚ、B_p=ℤ_p（所有質數）：⊕_p Ext(ℚ,ℤ_p)=0，但 Ext(ℚ,⊕_p ℤ_p)≠0", "ext_Q_Zp_zero": True}


# =============================================================================
# 七、3.G 轉移
# =============================================================================
def _cyc(m: int, k: int) -> np.ndarray:
    """ℤ[ℤ_m] 的 t^k 作用（m×m 置換矩陣：e_j ↦ e_{j+k}）。"""
    P = np.zeros((m, m), dtype=object)
    for j in range(m):
        P[(j + k) % m, j] = 1
    return P


def cyclic_cover(m: int, top: int) -> "AH.ChainComplex":
    """S^top 上 ℤ_m 的等變胞腔（每維 m 個胞腔 = ℤ[ℤ_m]）：∂_k = t − 1（k 奇）、N = 1 + t + ⋯ + t^{m−1}（k 偶）。m > 2 時 top 要奇。"""
    T = _cyc(m, 1)
    N = sum((_cyc(m, k) for k in range(m)), np.zeros((m, m), dtype=object))
    d = {k: (T - AH.eye(m)) if k % 2 else N for k in range(1, top + 1)}
    return AH.ChainComplex([m] * (top + 1), d, None, "cover")


def quotient_complex(m: int, top: int) -> "AH.ChainComplex":
    return AH.ChainComplex([1] * (top + 1), {k: [[0 if k % 2 else m]] for k in range(1, top + 1)}, None, "quot")


def transfer(m: int, top: int) -> dict:
    """π_♯：C(X̃) → C(X)（每個提升 ↦ 胞腔）、τ：C(X) → C(X̃)（胞腔 ↦ m 個提升之和）。都是鏈映射；π_♯τ = m。
    頂維上同調（top 奇或 m = 2）：π*、τ* 在生成元上的值（以基本類求值）。"""
    Ct, Cq = cyclic_cover(m, top), quotient_complex(m, top)
    pi = {k: np.ones((1, m), dtype=object) for k in range(top + 1)}
    tau = {k: np.ones((m, 1), dtype=object) for k in range(top + 1)}
    chain_ok = all(np.array_equal(AH.mm(Cq.d(k), pi[k]), AH.mm(pi[k - 1], Ct.d(k))) and
                   np.array_equal(AH.mm(Ct.d(k), tau[k]), AH.mm(tau[k - 1], Cq.d(k))) for k in range(1, top + 1))
    comp = all(int(AH.mm(pi[k], tau[k])[0, 0]) == m for k in range(top + 1))
    Ht, Hq = [canon(G) for G in ACo.cohomology(Ct)], [canon(G) for G in ACo.cohomology(Cq)]
    fund = Ct.homology()[top].free_gens[0] if Ht[top][0] else None
    out = {"chain_maps": chain_ok, "pi_tau": comp, "H_cover": Ht, "H_base": Hq}
    if fund is not None:
        f = np.array(fund, dtype=object)
        if Hq[top][0]:                                       # H^top(X) = ℤ（生成元 = e^top 的對偶）
            out["pi_star"] = abs(int(sum(f)))                # π*(e*) = Σ 提升的對偶，在基本類上的值
            out["tau_star"] = 1                              # τ*(提升 e_0 的對偶)(e) = 1，H^top(X̃) 的生成元在 τ(e) = Σe_j 上 = …
            out["tau_star"] = abs(int(AH.mm(np.array([[1] + [0] * (m - 1)], dtype=object), tau[top])[0, 0]))
            gen_val = abs(int(f[0]))                         # H^top(X̃) 的生成元 = 基本類的對偶：e_0* 在 [S] 上的值
            out["tau_star_pi_star"] = out["pi_star"] * out["tau_star"] // max(gen_val, 1)
        else:
            out["pi_star"] = int(sum(f)) % 2 if m == 2 else 0     # H^top(X) = ℤ_2（top 偶），π* 落到 ℤ：值 = Σ f_j（= 0）
            out["pi_star_value"] = int(sum(f))
    return out


def rp_rational_invariant(n: int) -> dict:
    """P3G.1：H^n(ℝPⁿ;ℚ) = H^n(Sⁿ;ℚ)^{ℤ_2}；對蹠映射 T 的度數：等變胞腔（cyclic_cover(2, n)）的基本閉鏈 f 滿足 Tf = deg·f
    vs 公式 (−1)^{n+1}（n ≤ 3 另用 AH.chain_degree 在交叉多胞形上核對）⇒ n 奇時是 ℚ；第二種：ℝPⁿ 胞腔的 ℚ 維數。"""
    f = np.array(cyclic_cover(2, n).homology()[n].free_gens[0], dtype=object)
    Tf = AH.mm(_cyc(2, 1), f.reshape(-1, 1)).flatten()
    deg = 1 if all(a == b for a, b in zip(Tf, f)) else (-1 if all(a == -b for a, b in zip(Tf, f)) else None)
    out = {"deg": deg, "formula": (-1) ** (n + 1), "invariant": deg == 1, "direct": AH.cw_rp(n).dims_Q()[n] == 1}
    if n <= 3:
        out["chain_degree"] = AH.chain_degree(n, list(range(n + 1)), [-1] * (n + 1))
    return out


def e3g2(n: int = 3, k: int = 2) -> dict:
    """E3G.2：X = S¹ ∨ S^k，X̃ = 圓上掛 n 顆 S^k（ℤ_n 旋轉）。H¹ 上 π*(a*) = Σ a_j* = n·(生成元)；不變量：H^k 裡各球相等的值。
    G = ℚ、ℤ_p 時 π* 在 H¹ 上單射 ⟺ ×n 在 G 上單射。"""
    dims = [0] * (k + 1)
    dims[0], dims[1], dims[k] = n, n, n
    d1 = np.zeros((n, n), dtype=object)
    for j in range(n):
        d1[j, j] -= 1
        d1[(j + 1) % n, j] += 1
    Ct = AH.ChainComplex(dims, {1: d1}, None, "cover")
    H1 = ACo.cohomology(Ct)[1]
    z = Ct.homology()[1].free_gens[0]                          # H_1(X̃) 的生成元：Σ a_j
    pi_star = int(sum(int(x) for x in z))                      # π*(a*)(Σa_j) = n
    inj = {}
    for G in ("Q", 2, 3, 5):
        inj[G] = (pi_star != 0) if G == "Q" else (pi_star % G != 0)
    return {"H1_cover": canon(H1), "pi_star": abs(pi_star), "injective": inj, "Hk_cover": canon(ACo.cohomology(Ct)[k]),
            "invariant_dim_k": 1}


def _prim_root(p: int) -> int:
    return ASt.primitive_root(p)


def invariants_cyclic(p: int, d: int = None, D: int = 20) -> dict:
    """E3G.3（d = p−1）／E3G.4（d | p−1）：Γ = ⟨γ⟩ ⊂ Aut(ℤ_p) 的 d 階子群，γ = m^{(p−1)/d}（m 原根）作用在 α^ε β^k 上乘 γ^{k+ε}。
    不變 ⟺ γ^{k+ε} ≡ 1 ⟺ d | k+ε；第二種：平均算子 Σ_{j<d} γ^{j(k+ε)} ≢ 0 mod p。回傳不變單項式 (ε, k, 度數) 與生成元度數 (2d−1, 2d)。"""
    d = d or p - 1
    g = pow(_prim_root(p), (p - 1) // d, p)
    inv, avg = [], []
    for k in range(D // 2 + 1):
        for eps in (0, 1):
            deg = eps + 2 * k
            if deg > D:
                continue
            w = k + eps
            if pow(g, w, p) == 1:
                inv.append((eps, k, deg))
            if sum(pow(g, j * w, p) for j in range(d)) % p:
                avg.append((eps, k, deg))
    return {"invariants": inv, "average": avg, "gens": (2 * d - 1, 2 * d), "gamma": g}


def _reynolds_rank(group, nvars: int, deg: int, p: int) -> int:
    """單項矩陣群在 ℤ_p[β_1..β_n] 的 deg 次部分上的 Reynolds 算子 Σ_γ γ 的秩（mod p）。group = [(perm, scal)]：β_i ↦ scal_i β_{perm[i]}。"""
    monos = [e for e in itertools.product(range(deg + 1), repeat=nvars) if sum(e) == deg]
    idx = {e: i for i, e in enumerate(monos)}
    M = np.zeros((len(monos), len(monos)), dtype=np.int64)
    for perm, scal in group:
        for j, e in enumerate(monos):
            c = 1
            f = [0] * nvars
            for i in range(nvars):
                c = c * pow(scal[i], e[i], p) % p
                f[perm[i]] += e[i]
            M[idx[tuple(f)], j] = (M[idx[tuple(f)], j] + c) % p
    return ACo.rank_p(M, p)


def monomial_invariants(n: int, d: int, p: int, D: int, q: int = None) -> dict:
    """E3G.6：Γ = 置換 × 每個因子的 d 次單位根（|Γ| = dⁿ n!）；E3G.7（q 給定）：子群 ∏(非零元)^q = 1。
    不變式的維數（β_i 的 deg 次，0..D）：Reynolds 算子的秩 vs 級數（E3G.6：∏_{k=1..n} 1/(1−s^{kd})；E3G.7（n=2、q=1）：1/((1−s²)(1−s^d))）。"""
    roots = [x for x in range(1, p) if pow(x, d, p) == 1]
    assert len(roots) == d
    group = []
    for perm in itertools.permutations(range(n)):
        for sc in itertools.product(roots, repeat=n):
            if q is not None:
                pr = 1
                for s in sc:
                    pr = pr * s % p
                if pow(pr, q, p) != 1:
                    continue
            group.append((perm, sc))
    order = len(group)
    rey = [_reynolds_rank(group, n, k, p) for k in range(D + 1)]
    if q is None:
        degs = [k * d for k in range(1, n + 1)]
    else:
        degs = [k * d for k in range(1, n)] + [n * q]
    ser = ASt.poly_series(degs, D)
    return {"order": order, "reynolds": rey, "series": ser, "degrees": tuple(degs), "prod_degrees": math.prod(degs)}


WEYL = {   # 讀本 L587（書 p. 326 的表）：BG 的多項式生成元的度數；只當資料。E7 已補上 18（書印 2,6,8,10,12,14，少一個：勘誤，見 WEYL_BOOK_E7）
    "S1": (1,), "SU2": (2,), "SU3": (2, 3), "SU4": (2, 3, 4), "Sp2": (2, 4), "Sp3": (2, 4, 6), "SO8": (2, 4, 6, 4), "SO10": (2, 4, 6, 8, 5),
    "G2": (2, 6), "F4": (2, 6, 8, 12), "E6": (2, 5, 6, 8, 9, 12), "E7": (2, 6, 8, 10, 12, 14, 18), "E8": (2, 8, 12, 14, 18, 20, 24, 30),
}
WEYL_BOOK_E7 = (2, 6, 8, 10, 12, 14)          # 書 p. 326 印的（2026-10-28 看過頁圖）：只有 6 個，但 E7 的秩是 7；積 161280 ≠ |W(E7)| = 2903040
_MARKS = {"G2": (3, 2), "F4": (2, 3, 4, 2), "E6": (1, 2, 2, 3, 2, 1), "E7": (2, 2, 3, 4, 3, 2, 1), "E8": (2, 3, 4, 6, 5, 4, 3, 2)}


def _cartan(name: str) -> np.ndarray:
    if name == "G2":
        return np.array([[2, -1], [-3, 2]])
    if name == "F4":
        return np.array([[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
    if name[0] == "E":
        r = int(name[1])
        A = 2 * np.eye(r, dtype=int)
        edges = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4)]
        for a, b in edges:
            if a <= r and b <= r:
                A[a - 1, b - 1] = A[b - 1, a - 1] = -1
        return A
    t, r = name[:-1], int(name[-1])
    A = 2 * np.eye(r, dtype=int)
    for i in range(r - 1):
        A[i, i + 1] = A[i + 1, i] = -1
    if t == "C" and r > 1:
        A[r - 2, r - 1] = -2                                    # C_r：最後一個是長根
    if t == "D":
        A = 2 * np.eye(r, dtype=int)
        for i in range(r - 2):
            A[i, i + 1] = A[i + 1, i] = -1
        A[r - 3, r - 1] = A[r - 1, r - 3] = -1
    return A


def weyl_order(name: str) -> dict:
    """|W| 兩種：度數之積（WEYL 表）vs r!·∏(最高根的係數)·det(Cartan)（獨立的公式）。"""
    degs = WEYL[name]
    prod = math.prod(degs)
    if name == "S1":
        return {"degrees": prod, "formula": 1}
    lie = {"SU2": "A1", "SU3": "A2", "SU4": "A3", "Sp2": "C2", "Sp3": "C3", "SO8": "D4", "SO10": "D5"}.get(name, name)
    r = len(_cartan(lie))                                      # 秩取 Cartan 矩陣的大小（不從度數表數）
    if lie in _MARKS:
        marks = _MARKS[lie]
    elif lie[0] == "A":
        marks = (1,) * r
    elif lie[0] == "C":
        marks = (2,) * (r - 1) + (1,)
    else:                                                      # D_r：(1, 2, …, 2, 1, 1)
        marks = (1,) + (2,) * (r - 3) + (1, 1)
    det = int(round(np.linalg.det(_cartan(lie))))
    return {"degrees": prod, "formula": math.factorial(r) * math.prod(marks) * det}


# =============================================================================
# 八、3.H 局部係數
# =============================================================================
def _inv_mat(M) -> np.ndarray:
    Mi = np.round(np.linalg.inv(np.array(M, float))).astype(int)
    assert np.array_equal(Mi @ np.array(M, int), np.eye(len(M), dtype=int))
    return Mi.astype(object)


def fox(word: str, g: str, rep: dict) -> np.ndarray:
    """Fox 導數 ∂word/∂g 在表示 rep（字母 → 整數矩陣）下的值；大寫字母是反元素：∂(g⁻¹)/∂g = −g⁻¹。"""
    k = len(next(iter(rep.values())))
    I = AH.eye(k)
    out = np.zeros((k, k), dtype=object)
    pre = I
    for ch in word:
        lo = ch.lower()
        M = np.array(rep[lo], dtype=object)
        Mi = _inv_mat(M)
        if ch == g:
            out = out + pre
        elif ch == g.upper() and ch != g:
            out = out - AH.mm(pre, Mi)
        pre = AH.mm(pre, M if ch == lo else Mi)
    return out


def presentation_complex(gens: str, rels, rep: dict, title: str = "") -> "AH.ChainComplex":
    """⟨gens | rels⟩ 的 2 維複形（一個 0 胞腔）以 M = ℤ^k（π 經 rep 作用）為係數的鏈複形：∂_1 = [ρ(g) − 1]、∂_2 = [ρ(∂r/∂g)]。
    rep 的像是交換群時（本系列的例子），左右模的慣例不影響結果；∂∂ = 0 會 assert。"""
    k = len(next(iter(rep.values())))
    I = AH.eye(k)
    d1 = np.hstack([np.array(rep[g], dtype=object) - I for g in gens])
    d2 = np.vstack([np.hstack([fox(r, g, rep) for r in rels]) for g in gens]) if rels else np.zeros((k * len(gens), 0), dtype=object)
    C = AH.ChainComplex([k, k * len(gens), k * len(rels)], {1: d1, 2: d2}, None, title)
    assert C.check(), title
    return C


def cyclic_local(m: int, top: int, T) -> "AH.ChainComplex":
    """ℤ[ℤ_m] 鏈複形（cyclic_cover 的 ∂：t − 1 與 N）⊗_π M，M = ℤ^k、t ↦ T：∂_奇 = T − 1、∂_偶 = 1 + T + ⋯ + T^{m−1}。m = 0 表示 π = ℤ（只到 1 維）。"""
    T = np.array(T, dtype=object)
    k = T.shape[0]
    I = AH.eye(k)
    N = sum((np.linalg.matrix_power(np.array(T, dtype=object), j) for j in range(m)), np.zeros((k, k), dtype=object)) if m else None
    d = {j: (T - I) if j % 2 else N for j in range(1, top + 1)}
    C = AH.ChainComplex([k] * (top + 1), d, None, "local")
    assert C.check()
    return C


def local_homology(C) -> list:
    return [canon(G) for G in C.groups()]


def local_cohomology(C) -> list:
    """M = ℤ̃（秩 1、±1 作用）時 Hom_{ℤ[π]}(C(X̃), M) ≅ Hom_ℤ(C(X̃)⊗_π M, ℤ)：直接用 ACo.cohomology。"""
    return [canon(G) for G in ACo.cohomology(C)]


def chars(gens: str) -> list:
    return [dict(zip(gens, s)) for s in itertools.product((1, -1), repeat=len(gens))]


KLEIN = ("ab", ["abAb"])                      # ⟨a, b | a b a⁻¹ b⟩


def nonorientable(g: int) -> tuple:
    gens = "".join(chr(ord("a") + i) for i in range(g))
    return gens, ["".join(c + c for c in gens)]


def _rep1(ch: dict) -> dict:
    return {g: [[v]] for g, v in ch.items()}


def klein_table() -> dict:
    gens, rels = KLEIN
    out = {}
    for ch in chars(gens):
        out[(ch["a"], ch["b"])] = local_homology(presentation_complex(gens, rels, _rep1(ch), "K"))
    return out


def _double_cover_rep(ch: dict) -> dict:
    """ℤ[π/ker χ] 的正則表示（2×2 置換矩陣）：χ(g) = −1 ↦ 交換、+1 ↦ 單位。"""
    S = [[0, 1], [1, 0]]
    I = [[1, 0], [0, 1]]
    return {g: (S if v == -1 else I) for g, v in ch.items()}


def orientation_character(gens: str, rels) -> dict:
    """定向特徵：唯一使 H_2(M;ℤ_χ) = ℤ 的非平凡字元（第一種）；第二種：χ 對應的雙葉覆疊（ℤ[π/ker χ] 係數，E3H.2）可定向（H_2 = ℤ）。"""
    first = [tuple(ch[g] for g in gens) for ch in chars(gens) if any(v == -1 for v in ch.values())
             and local_homology(presentation_complex(gens, rels, _rep1(ch)))[2] == Z]
    second = [tuple(ch[g] for g in gens) for ch in chars(gens) if any(v == -1 for v in ch.values())
              and local_homology(presentation_complex(gens, rels, _double_cover_rep(ch)))[2] == Z]
    return {"twisted_H2": first, "cover_orientable": second}


def _space(name: str):
    """(n, 普通鏈複形, 扭曲 ℤ̃ 鏈複形)。"""
    if name.startswith("RP"):
        n = int(name[2:])
        return n, AH.cw_rp(n), cyclic_local(2, n, [[-1]])
    if name == "K":
        gens, rels = KLEIN
        return 2, presentation_complex(gens, rels, _rep1({"a": 1, "b": 1})), presentation_complex(gens, rels, _rep1({"a": -1, "b": 1}))
    if name.startswith("N"):
        g = int(name[1:])
        gens, rels = nonorientable(g)
        return 2, presentation_complex(gens, rels, _rep1({c: 1 for c in gens})), presentation_complex(gens, rels, _rep1({c: -1 for c in gens}))
    raise KeyError(name)


def t3h6_table(name: str) -> dict:
    """T3H.6：H^k(M;ℤ) ≅ H_{n−k}(M;ℤ̃)、H^k(M;ℤ̃) ≅ H_{n−k}(M;ℤ)。"""
    n, C, Ct = _space(name)
    Hc, Ht = local_cohomology(C), local_homology(Ct)
    Htc, Hh = local_cohomology(Ct), local_homology(C)
    return {"n": n, "H^k(Z)": Hc, "H_{n-k}(Zt)": [Ht[n - k] for k in range(n + 1)], "H^k(Zt)": Htc, "H_{n-k}(Z)": [Hh[n - k] for k in range(n + 1)],
            "H_*(Zt)": Ht, "ok1": [same(Hc[k], Ht[n - k]) for k in range(n + 1)], "ok2": [same(Htc[k], Hh[n - k]) for k in range(n + 1)]}


def twisted_les(name: str = "RP2") -> dict:
    """E3H.3：⋯ → H_n(X;ℤ̃) → H_n(X′) → H_n(X) → H_{n−1}(X;ℤ̃) → ⋯（X′ = 定向雙葉覆疊；ℝPⁿ：X′ = Sⁿ）。"""
    n, C, Ct = _space(name)
    if name.startswith("RP"):
        Xp = [canon(G) for G in cyclic_cover(2, n).groups()]
    else:
        gens, rels = KLEIN if name == "K" else nonorientable(int(name[1:]))
        ch = {"a": -1, "b": 1} if name == "K" else {c: -1 for c in gens}
        Xp = local_homology(presentation_complex(gens, rels, _double_cover_rep(ch)))
    Ht, H = local_homology(Ct), local_homology(C)
    seq = []
    for k in range(n, -1, -1):
        seq += [Ht[k], Xp[k], H[k]]
    return {"seq": seq, "ok": AHt.les_check([O] + seq + [O])["ok"], "cover": Xp}


def cover_via_coeffs() -> dict:
    """E3H.2：H_n(X;ℤ[π/π′]) ≅ H_n(X′)：S¹ 用 ℤ[ℤ_3]（循環置換）vs 3 葉覆疊（3 邊形）；ℝP² 用 ℤ[ℤ_2] vs S²（每維兩個胞腔）；ℝP² 的 ℤ、ℤ̃。"""
    s1_z3 = local_homology(cyclic_local(0, 1, _cyc(3, 1)))
    tri = AH.ChainComplex([3, 3], {1: (_cyc(3, 1) - AH.eye(3))}, None, "C3")
    rp2_reg = local_homology(cyclic_local(2, 2, _cyc(2, 1)))
    s2 = [canon(G) for G in cyclic_cover(2, 2).groups()]
    s1_tw = local_homology(cyclic_local(0, 1, [[-1]]))
    s1_twc = local_cohomology(cyclic_local(0, 1, [[-1]]))
    return {"S1_Z3": s1_z3, "triangle": [canon(G) for G in tri.groups()], "RP2_reg": rp2_reg, "S2": s2,
            "RP2_Z": local_homology(cyclic_local(2, 2, [[1]])), "RP2_Zt": local_homology(cyclic_local(2, 2, [[-1]])),
            "S1_Zt": s1_tw, "S1_Zt_coh": s1_twc, "S1_d": int(cyclic_local(0, 1, [[-1]]).d(1)[0, 0])}


def tree_ends(g: int, depth: int = 3) -> dict:
    """3.H 習題 5（P3H.5）：⋁_g S¹ 的萬有覆疊＝2g-正則樹；H¹(X̃, X̃ − T_i) 的秩＝(T_i 外的分支數) − 1，T_i＝半徑 i 的球。
    窮舉：長 ≤ i 的約化字＝球的頂點，往外的邊數＝分支數；公式 2g(2g−1)^i − 1。"""
    letters = [chr(ord("a") + j) for j in range(g)] + [chr(ord("A") + j) for j in range(g)]

    def inv(c):
        return c.swapcase()
    out_enum, out_formula = [], []
    words = {""}
    for i in range(depth + 1):
        if i > 0:
            words = words | {w + c for w in words if len(w) == i - 1 for c in letters if not w or c != inv(w[-1])}
        boundary = sum(1 for w in words if len(w) == i for c in letters if not w or c != inv(w[-1]))
        out_enum.append(boundary - 1)
        out_formula.append(2 * g * (2 * g - 1) ** i - 1)
    return {"enum": out_enum, "formula": out_formula}


def group_ring_torus() -> dict:
    """P3H.5：H^*(T^n;ℤ[π]) ≅ H^*_c(ℝⁿ)：n = 1：ℤ[t^{±1}] →(t−1) ℤ[t^{±1}] 的上鏈 H¹ = ℤ[t^±]/(t−1)（AHt.laurent_quotient）；H^*_c(ℝⁿ)：ACo.grid_compact。"""
    lq = AHt.laurent_quotient([-1, 1])
    return {"T1_H1": lq["pi_prime"], "Rn_c": {n: [canon(G) for G in ACo.grid_compact(n, 3)] for n in (1, 2)}}


# =============================================================================
# 九、畫面上的數字、自我測試
# =============================================================================
def _t(G) -> str:
    return gtex(G)


def screen_numbers() -> dict:
    S = {}
    # ---------------- A315 3.A ----------------
    L12 = AH.cw_lens(12, 2)
    HL = [canon(G) for G in L12.groups()]
    cnt = {p: tuple(mod_p_count(HL[n], HL[n - 1] if n else None, p) for n in range(4)) for p in (2, 3, 5)}
    di = detect_iso(2)
    rp2 = AH.cw_rp(2)
    sp = homology_split(rp2, 2)
    x6 = x6_orders(gsum(zm(4), zm(6)), gsum(zm(6), zm(9)))
    S["A315"] = {
        "玩具 ℤ→2ℤ：H_0,H_1": htex(TOY.groups()),
        "玩具 ⊗ℤ_2：H_0,H_1": htex(homology_coeff(TOY, 2)),
        "玩具：H_1(C;ℤ_2)=Tor(H_0,ℤ_2)": _t(AHt.tor(TOY.groups()[0], zm(2))),
        "L_12 的 H_0..H_3": htex(HL),
        "L_12：ℤ_2、ℤ_3、ℤ_5 係數的個數（n=0..3）": (cnt[2], cnt[3], cnt[5]),
        "Tor(ℤ_m,ℤ_n) 的階，m,n=2..6": tuple(tuple(AHt.order(G) for G in row) for row in tor_table(6)),
        "C3A.7：度數 2 在 ℚ、ℤ_2、ℤ_3 上同構？": (di["Q"][0], di[2][0], di[3][0]),
        "映射錐 S¹∪_2e² 的約化 H̃（ℚ；ℤ_2 維數）": (tuple(di["cone_reduced_Q"]), tuple(di["cone_reduced_Z2"])),
        "RP²：H_n(;ℤ_2) 的 (⊗ 項, Tor 項)，n=0,1,2": tuple((_t(a), _t(b)) for a, b in sp),
        "3.A 習題 6：Tor(ℤ_4⊕ℤ_6, ℤ_6⊕ℤ_9)": _t(x6["tor"]),
        "3.A 習題 6：兩邊都有的元素階 n（≤12）": tuple(x6["both"]),
    }
    # ---------------- A316 3.B ----------------
    e = e3b4(4, 6)
    S["A316"] = {
        "E3B.4（m=4,n=6）各維胞腔數": e["cells"],
        "E3B.4 的 H_0..H_4": htex(e["groups"]),
        "H_1 的書上形式": e["H1_book"],
        "H_1 的不變因子形式": _t(e["groups"][1]),
        "q=gcd(m,n)": e["q"],
        "∂(e²×e²) 的係數 (e¹×e², e²×e¹)": e["d_e2e2"],
        "∂(e¹×e²)、∂(e²×e¹) 在 e¹×e¹ 上的係數": e["d3_to_e1e1"],
        "H_3 的閉鏈係數 (e¹×e², e²×e¹)": e["tor_cycle"],
        "RP²×S¹ 的 H_0..H_3": htex(x_times_sphere([canon(G) for G in rp2.groups()], 1)),
        "I³：∂(e×e×e) 的 6 個面的號": tuple(s for _, _, s, _ in cube_faces_formula(3)),
        "T_*(a×b) 的號，(i,j)=(1,1),(1,2),(2,2)": (swap_sign(1, 1), swap_sign(1, 2), swap_sign(2, 2)),
    }
    # ---------------- A317 3.B ----------------
    r22 = rp_product(2, 2)
    sh21 = shuffles(2, 1)
    S["A317"] = {
        "RP²×RP² 的 H_0..H_4": htex(r22),
        "RP²×RP² 的 H_3＝Tor(H_1,H_1)": _t(AHt.tor(zm(2), zm(2))),
        "RP²×RP² 的 ℤ_2 維數": tuple(rp_product(2, 2, 2)),
        "RP²×RP² 的 χ": sum((-1) ** k * x for k, x in enumerate(rp_product(2, 2, 2))),
        "RP³×RP⁵ 的 H_0..H_8": htex(rp_product(3, 5)),
        "洗牌數 (m,n)=(1,1),(2,1),(2,2),(3,2)": tuple(len(shuffles(m, n)) for m, n in ((1, 1), (2, 1), (2, 2), (3, 2))),
        "Δ²×Δ¹ 的格路徑、|σ|、號": tuple((s, a, sg) for s, a, sg, _ in sh21),
        "Δ¹×Δ¹ 的兩個三角形（頂點 (i,j)）": tuple(tuple(v) for *_, v in shuffles(1, 1)),
        "3.B 習題 1：RP²×RP³ 的 ℤ_2 維數": tuple(rp_product(2, 3, 2)),
    }
    # ---------------- A318 3.C ----------------
    th = {n: truncated_hopf_ok(n, 2) for n in (4, 6, 8)}
    cp = cp_inf_mult([1, 1], [2, -1])
    S["A318"] = {
        "ℤ_2[α]/(α^n) 是 Hopf？n=4,6,8": tuple(th[n]["hopf"] for n in (4, 6, 8)),
        "C(n,i) mod 2，0<i<n，n=4,6,8": tuple(tuple(math.comb(n, i) % 2 for i in range(1, n)) for n in (4, 6, 8)),
        "n=6 留下的項": (r"\alpha^{2}\otimes\alpha^{4}", r"\alpha^{4}\otimes\alpha^{2}"),
        "C(6,2)": math.comb(6, 2),
        "ℂP^∞：(1+z)(2−z) 的係數": tuple(cp["conv"]),
        "Δ(α²) 的係數 (α²⊗1, α⊗α, 1⊗α²)": tuple(HopfAlg([("poly", 2, None)], 0).coproduct((2,))[((2 - k,), (k,))] for k in range(3)),
        "U(3)：(1+t)(1+t³)(1+t⁵) 的係數": tuple(hopf_theorem_series([1, 3, 5], [], 9)),
        "U(3) 的總維數": sum(hopf_theorem_series([1, 3, 5], [], 9)),
        "n≤64 中 ℤ_p[α]/(α^n) 是 Hopf 的 n（p=2,3,5）": tuple(tuple(hopf_heights(p, 64)) for p in (2, 3, 5)),
        "RPⁿ 是 H-空間的候選 n（n≤31）": tuple(rp_hspace_candidates(31)),
        "Adams：真正的 n": (1, 3, 7),
    }
    # ---------------- A319 3.C ----------------
    G = HopfAlg([("gamma", 2, None)], 0)
    la = lucas_digits(10, 3, 3)
    S["A319"] = {
        "J(S²)：α_1²=2α_2、α_1α_2=3α_3 的係數": (G.mono_mul((1,), (1,))[0], G.mono_mul((1,), (2,))[0]),
        "Δα_2 的項數（α_2⊗1, α_1⊗α_1, 1⊗α_2）": len(G.coproduct((2,))),
        "⟨α_1², x²⟩": G.mono_mul((1,), (1,))[0],
        "Γ_ℤ_3：α_1³、α_3³ 的係數": (gamma_coeff([3], 3)["c"], gamma_coeff([0, 3], 3)["c"]),
        "同上 mod 3": (gamma_coeff([3], 3)["c_mod_p"], gamma_coeff([0, 3], 3)["c_mod_p"]),
        "Γ_ℤ_3 的截斷高度（α_1, α_3, α_9）": tuple(gamma_mod_p(3, 3)["heights"]),
        "Lucas：C(10,3)、10 與 3 的 3 進位、mod 3": (la["binom"], la["n_digits"], la["k_digits"].rjust(3, "0"), la["mod"]),
        "J(S²∨S³) 的秩，度數 0..9": tuple(pontryagin_J([2, 3], 9)["series"]),
        "3.C 習題 7：ℤ_3[x]（|x| 偶）的原始 x^k，k≤30": tuple(primitives_Zp_x(3, False, 30)),
        "3.C 習題 7：ℤ_3[x]（|x| 奇）的原始 x^k，k≤30": tuple(primitives_Zp_x(3, True, 30)),
        "3.C 習題 11：H_*(T³) 的秩": tuple(torus_pontryagin(3)["ext_ranks"]),
    }
    # ---------------- A320 3.D ----------------
    S["A320"] = {
        "dim SO(n)，n=2..8": tuple(so_dim(n) for n in range(2, 9)),
        "SO(3) 的容許序列": tuple("(" + ",".join(str(i) for i in c) + ")" for c in so_cells(3)),
        "SO(3) 的胞腔維數": tuple(sum(c) for c in so_cells(3)),
        "SO(4) 的 8 個胞腔維數": tuple(sorted(sum(c) for c in so_cells(4))),
        "SO(4) 的 ℤ_2 級數係數": tuple(cell_series(4)),
        "SO(5)：p_1, p_3；胞腔數": ((p_i(1, 5), p_i(3, 5)), 2 ** 4),
        "SO(7)：p_1, p_3, p_5；胞腔數": ((p_i(1, 7), p_i(3, 7), p_i(5, 7)), 2 ** 6),
        "ρ(v) 的旋轉角（v 與 e_1 夾 30°、45°）": tuple(round(abs(rotation_angle(rho_v(np.array([math.cos(math.radians(a)), math.sin(math.radians(a))]))))) for a in (30, 45)),
        "經線角度加倍：ψ=30°、60° 的像": tuple(round(math.degrees(meridian_double(math.radians(a)))) for a in (30, 60)),
        "皮帶（書外）：2π、4π 迴圈提升的終點實部": (int(round(belt_lift(1)[0])), int(round(belt_lift(2)[0]))),
        "π_1 SO(n)，n≥3": r"\mathbb{Z}_{2}",
    }
    # ---------------- A321 3.D ----------------
    S["A321"] = {
        "SO(3) 的 H_*": htex(so_homology(3)["formula"]),
        "SO(4) 的 H_*": htex(so_homology(4)["formula"]),
        "SO(5) 的 H_0..H_10": htex(so_homology(5)["formula"]),
        "C^{2i} 的同調 (ℤ, ℤ_2, ℤ) 的維數，i=1,2": ((0, 1, 3), (0, 3, 7)),
        "SO(5) 自由部分的度數 (Λ[a_3,a_7])": tuple(k for k, x in enumerate(so_free_series(5)) if x),
        "SO(4) = RP³×S³ 的 H_*": htex([canon(G) for G in AH.cw_rp(3).tensor(AH.cw_sphere(3)).groups()]),
        "V_{5,2} 的 H_*": htex(stiefel_homology(5)),
        "V_{4,2} 的 H_*": htex(stiefel_homology(4)),
        "V_{5,2} 的 H^4（對照 A422）": _t(stiefel_vs_gysin(4)["cell"][4]),
        "SO(5) 的 β_1⁴≠0": so5_generators()["b1_4_nonzero"],
    }
    # ---------------- A322 3.E ----------------
    br3, bl4 = bockstein_ranks(AH.cw_rp(3), 2), bockstein_ranks(AH.cw_lens(4, 2), 2)
    lr = lens_ring(3, 2)
    tab = p3e3_table()
    S["A322"] = {
        "RP³、L_4 的 ℤ_2 維數": (tuple(br3["dims"]), tuple(bl4["dims"])),
        "RP³：β 的秩（H^0..H^3）": tuple(br3["rank"]),
        "RP³ 的 BH 維數": tuple(br3["bh"]),
        "L_4 的 BH 維數": tuple(bl4["bh"]),
        "RP³、L_4 的 H^*(;ℤ)": (htex(ACo.cohomology(AH.cw_rp(3))), htex(ACo.cohomology(AH.cw_lens(4, 2)))),
        "S⁵/ℤ_3：β 的秩（度數 0..5）": tuple(bockstein_ranks(AH.cw_lens(3, 3), 3)["rank"]),
        "x²=(m/2)y：m=4 的係數": lens_ring(4, 2)["x2"],
        "L^∞/ℤ_3 的導子公式成立": lr["derivation"],
        "P3E.3：(k,p) ↦ BH 的 (n, n+1) 維數": tuple((k, p, v[0]) for (k, p), v in sorted(tab.items())),
        "3.E 習題 1：x² 的係數，(m,k)=(2,2),(4,2),(6,2),(12,4)": tuple(x_square_mod(m, k)["cell"] for m, k in ((2, 2), (4, 2), (6, 2), (12, 4))),
    }
    # ---------------- A323 3.E ----------------
    rb = rp_square_beta(8)
    sb = so_bockstein(5)
    g5 = so5_generators()
    e6 = e3e6()
    g7 = so7_graph()
    S["A323"] = {
        "β(xy)、β(x²y)": (r"x^{2}y+xy^{2}", r"x^{2}y^{2}"),
        "RP^∞×RP^∞ 的 H^n(;ℤ)，n=0..8": htex(rb["H"]),
        "Im β 的維數，度數 0..8": tuple(rb["im"]),
        "ν²+λ²μ+λμ²≡0": rb["nu_relation_zero"],
        "SO(5) 的 H^i(;ℤ)，i=0..10": htex(sb["H_Z"]),
        "SO(5) 的 BH 維數": tuple(sb["bh"]),
        "β(β_1β_3)": g5["beta_b1b3"],
        "ρ(y²)、ρ(x³)": (g5["y2"], g5["x3"]),
        "RP⁷×S³ 的 H^*(;ℤ) 與 SO(5) 相同": [canon(G) for G in ACo.cohomology(AH.cw_rp(7).tensor(AH.cw_sphere(3)))] == sb["H_Z"],
        "E3E.6：H^n(X_i×Y;ℤ)，n=0..7": htex(e6["H"]),
        "E3E.6：(e²_1×f⁰)⌣(e³×f²+e²_2×f³)，X_1、X_2": (e6["products"]["X1"], e6["products"]["X2"]),
        "SO(7) 的 β 圖：頂點數、最高維、左右對稱": (len(g7["nodes"]), g7["maxdim"], g7["symmetric"]),
    }
    # ---------------- A324 3.F ----------------
    hz = padic_residues(Fraction(1, 2), 3, 5)
    S["A324"] = {
        "ℤ→2ℤ→⋯：3∈G_2、6∈G_3 的值": (str(direct_limit_rep([2] * 5, 2, 3)), str(direct_limit_rep([2] * 5, 3, 6))),
        "×2,×3,×4：1∈G_3 的值": str(direct_limit_rep([2, 3, 4, 5], 3, 1)),
        "度數 2 的 S² 望遠鏡（N=3）：e²_i 的類（i=0..3）": tuple(telescope_h(2, 3)["coords"]),
        "−1 的 3 進位（低位在右，5 位）": "".join(str(d) for d in reversed(padic_digits(-1, 3, 5))),
        "1/2∈ℤ̂_3 mod 3^k，k=1..5": tuple(hz),
        "1/2 的 3 進位（5 位）": "".join(str(d) for d in reversed(padic_digits(Fraction(1, 2), 3, 5))),
        "…11112×2 的逐位 (位, 進位)": tuple(padic_mul_small(padic_digits(Fraction(1, 2), 3, 5), 2, 3)),
        "餘數樹每層節點數（p=3）": tuple(padic_tree(3, 3)["sizes"]),
        "ℤ_{2^∞} 的元素例：1/2+3/4 mod 1": str((Fraction(1, 2) + Fraction(3, 4)) % 1),
    }
    # ---------------- A325 3.F ----------------
    lt = [lim1_truncated(2, N) for N in range(1, 7)]
    he = hom_ext_six(4, 6)
    S["A325"] = {
        "截斷 φ*（p=2，N=1..6）的餘核階": tuple(AHt.order(x["coker"]) for x in lt),
        "E3F.9：H_n、H^n、H^{n+1}": tuple(milnor_table()["E3F9"].values()),
        "E3F.10：H^{n+1}(M(ℤ_{p^∞},n))": milnor_table()["E3F10"]["H^{n+1}"],
        "Ext(ℤ_{p^∞},ℤ)、Ext(ℤ[1/p],ℤ)": tuple(milnor_table()["Ext"].values()),
        "P3F.11（m=4,n=6）第一條的群": tuple(_t(G) for G in he["seq1"]),
        "P3F.11（m=4,n=6）第二條的群": tuple(_t(G) for G in he["seq2"]),
        "P3F.11：m,n≤12 全部正合": all(hom_ext_six(m, n)["exact"] for m in range(2, 13) for n in range(2, 13)),
        "1/2∈ℤ̂_3 在 ℤ 裡？（E3F.7 的判準）": lim1_is_integer(Fraction(1, 2), 3)["integer_like"],
        "3.F 習題 6：截斷 N=1..4 的 Ext(ℤ_{p^∞},ℤ_p)（p=3）": tuple(_t(G) for G in ext_zpinf_zp(3, 4)["coker"]),
    }
    # ---------------- A326 3.G ----------------
    t3, t2 = transfer(2, 3), transfer(2, 2)
    ic5, ic7 = invariants_cyclic(5), invariants_cyclic(7)
    g2 = e3g2(3)
    mi = monomial_invariants(2, 2, 5, 8)
    S["A326"] = {
        "S³→RP³：H³ 上 π*、τ*、τ*π*": (t3["pi_star"], t3["tau_star"], t3["tau_star_pi_star"]),
        "S²→RP²：π* 在 H² 上的值": t2["pi_star_value"],
        "H^n(RPⁿ;ℚ)=ℚ？n=1..6": tuple(rp_rational_invariant(n)["invariant"] for n in range(1, 7)),
        "E3G.3 p=5：不變的 (ε,k,度數)": tuple(x for x in ic5["invariants"] if x[2] <= 16),
        "E3G.3 生成元度數 p=5、p=7": (ic5["gens"], ic7["gens"]),
        "E3G.4 p=7,d=3 的度數": invariants_cyclic(7, 3)["gens"],
        "E3G.2 n=3：π*=×n；ℚ、ℤ_2、ℤ_3 上單射？": (g2["pi_star"], g2["injective"]["Q"], g2["injective"][2], g2["injective"][3]),
        "E3G.6 n=2,d=2,p=5：不變式維數（β 次數 0..8）": tuple(mi["reynolds"]),
        "E3G.6：|Γ| 與度數之積": (mi["order"], mi["prod_degrees"] * 1),
        "|W|＝度數之積：G2、F4、E6、E7、E8": tuple(weyl_order(n)["degrees"] for n in ("G2", "F4", "E6", "E7", "E8")),
    }
    # ---------------- A327 3.H ----------------
    cv = cover_via_coeffs()
    S["A327"] = {
        "S¹ 扭一圈：∂e¹ 的係數": cv["S1_d"],
        "S¹ 扭一圈：H_0,H_1": htex(cv["S1_Zt"]),
        "S¹ 扭一圈：H^0,H^1": htex(cv["S1_Zt_coh"]),
        "S¹ 用 ℤ[ℤ_3]：H_0,H_1": htex(cv["S1_Z3"]),
        "3 葉覆疊（三角形）的 H_*": htex(cv["triangle"]),
        "RP² 用 ℤ[ℤ_2]、ℤ、ℤ̃": (htex(cv["RP2_reg"]), htex(cv["RP2_Z"]), htex(cv["RP2_Zt"])),
        "S² 的 H_*": htex(cv["S2"]),
    }
    # ---------------- A328 3.H ----------------
    kt = klein_table()
    oc = orientation_character(*KLEIN)
    tl = twisted_les("RP2")
    S["A328"] = {
        "RP²：H^*(;ℤ)": htex(t3h6_table("RP2")["H^k(Z)"]),
        "RP²：H_{2−*}(;ℤ̃)": htex(t3h6_table("RP2")["H_{n-k}(Zt)"]),
        "RP²：H_*(;ℤ̃)": htex(t3h6_table("RP2")["H_*(Zt)"]),
        "E3H.3（S²→RP²）的序列，從 H_2(ℤ̃) 起": tuple(_t(G) for G in tl["seq"]),
        "Klein 瓶：(χ(a),χ(b)) ↦ H_*": tuple(((a, b), htex(kt[(a, b)])) for (a, b) in ((1, 1), (-1, 1), (1, -1), (-1, -1))),
        "Klein 瓶的定向特徵 (χ(a),χ(b))": oc["twisted_H2"][0],
        "N_3 的 H_*(;ℤ̃)": htex(t3h6_table("N3")["H_*(Zt)"]),
        "RP⁴ 的 H_*(;ℤ̃)": htex(t3h6_table("RP4")["H_*(Zt)"]),
        "P3H.5：H¹(S¹;ℤ[π])、H^*_c(ℝ²)": (_t(group_ring_torus()["T1_H1"]), htex(group_ring_torus()["Rn_c"][2])),
        "3.H 習題 5：g=2 的樹，球外分支數−1，i=0..3": tuple(tree_ends(2, 3)["formula"]),
    }
    return S


def check() -> bool:
    # ---------- 3.A ----------
    for C in (TOY, AH.cw_rp(4), AH.cw_lens(12, 2), AH.cw_moore(6, 2), AH.cw_lens(8, 3), AH.cw_klein(), AH.cw_rp(2).tensor(AH.cw_moore(4, 1))):
        for m in (2, 3, 4, 5, 6, 8):
            a, b = homology_coeff(C, m), uct_homology(C, m)
            assert [same(x, y) for x, y in zip(a, b)] == [True] * len(a), (C.title, m, a, b)
            if m in (2, 3, 5):
                assert [len(G[1]) for G in a] == C.dims_mod_p(m), (C.title, m)
    for A in (zm(4), gsum(Z, zm(6)), gsum(zm(2), zm(12)), Z, gsum(zm(9), zm(3))):
        for B in (zm(6), gsum(zm(4), zm(9)), Z, zm(5)):
            assert same(tor_resolution(A, B), AHt.tor(A, B)), (A, B)
            assert same(tensor_resolution(A, B), AHt.tensor(A, B)), (A, B)
            assert same(tor_resolution(A, B), tor_resolution(B, A))                     # P3A.5(1)
    for a in range(2, 7):
        for b in range(2, 7):
            assert tor_resolution(zm(a), zm(b)) == zm(math.gcd(a, b))
    HL = [canon(G) for G in AH.cw_lens(12, 2).groups()]
    for p in (2, 3, 5, 7):
        direct = AH.cw_lens(12, 2).dims_mod_p(p)
        assert [mod_p_count(HL[n], HL[n - 1] if n else None, p) for n in range(4)] == direct, p
    tc = toy_chase()
    assert tc["H"] == [zm(2), O] and tc["H_Z2_direct"] == [zm(2), zm(2)] == tc["H_Z2_uct"]
    di = detect_iso(2)
    assert all(v[0] == v[1] for k, v in di.items() if k in ("Q", 2, 3, 5, "Z"))
    assert (di["Q"][0], di[2][0], di[3][0]) == (True, False, True)
    for d in (1, 3, 6):
        assert all(v[0] == v[1] for k, v in detect_iso(d).items() if k in ("Q", 2, 3, 5, "Z"))
    x6 = x6_orders(gsum(zm(4), zm(6)), gsum(zm(6), zm(9)))
    assert x6["orders"] == x6["both"] and x6["tor"] == (0, (6, 6))
    # ---------- 3.B ----------
    for m in range(2, 7):
        for n in range(2, 7):
            e = e3b4(m, n)
            q = math.gcd(m, n)
            assert e["groups"] == e["kunneth"] and e["groups"][2] == zm(q) and e["groups"][3] == zm(q), (m, n)
    e = e3b4(4, 6)
    assert e["cells"] == (1, 2, 3, 2, 1) and e["d_e2e2"] == (4, 6) and e["d3_to_e1e1"] == (-6, 4) and e["tor_cycle"] == (2, 3)
    assert e["groups"] == [Z, (0, (2, 12)), zm(2), zm(2), O]
    for X, Y in ((AH.cw_rp(2), AH.cw_rp(2)), (AH.cw_rp(3), AH.cw_rp(5)), (AH.cw_lens(6, 2), AH.cw_moore(4, 2)), (AH.cw_klein(), AH.cw_rp(3))):
        P = X.tensor(Y)
        assert P.check()
        assert [canon(G) for G in P.groups()] == kunneth_homology(X.groups(), Y.groups(), P.top)
        for p in (2, 3):
            assert P.dims_mod_p(p) == kunneth_field(X.dims_mod_p(p), Y.dims_mod_p(p))          # C3B.7
    rp2H = [canon(G) for G in AH.cw_rp(2).groups()]
    assert x_times_sphere(rp2H, 1) == [canon(G) for G in AH.cw_rp(2).tensor(AH.cw_sphere(1)).groups()] == [Z, (1, (2,)), zm(2), O]
    assert rp_product(2, 2) == [Z, (0, (2, 2)), zm(2), zm(2), O]
    assert rp_product(3, 5) == [Z, (0, (2, 2)), zm(2), (1, (2, 2)), (0, (2, 2)), (1, (2,)), (0, (2, 2)), O, Z]
    for m, n in ((2, 2), (2, 3), (3, 5)):
        assert rp_product(m, n, 2) == [sum(1 for i in range(m + 1) if 0 <= k - i <= n) for k in range(m + n + 1)]      # 3.B X1
    for n in (2, 3, 4):
        assert sorted(cube_faces(n)) == sorted((nm, s) for _, _, s, nm in cube_faces_formula(n)), n          # P3B.1
    for m in range(0, 4):
        for n in range(0, 4):
            assert len(shuffles(m, n)) == math.comb(m + n, m) == math.factorial(m + n) // (math.factorial(m) * math.factorial(n))
            if m and n:
                assert shuffle_leibniz(m, n), (m, n)
    assert sorted(a for _, a, _, _ in shuffles(1, 1)) == [0, 1] and sorted(a for _, a, _, _ in shuffles(2, 1)) == [0, 1, 2]
    # ---------- 3.C ----------
    for n in range(2, 33):
        for p in (2, 3, 5):
            t = truncated_hopf_ok(n, p)
            assert t["hopf"] == t["binom"] == t["power"], (n, p)
    assert rp_hspace_candidates(31) == [1, 3, 7, 15, 31]
    assert truncated_hopf_ok(6, 2)["surviving"] == [2, 4]
    for p in (2, 3, 5):
        assert hopf_heights(p, 64) == [p ** k for k in range(1, 7) if p ** k <= 64]
    cp = cp_inf_mult([1, 1], [2, -1])
    assert cp["conv"] == cp["numpy"] == [2, 1, -1] and np.allclose(cp["roots_union"], cp["roots_product"])
    P = HopfAlg([("poly", 2, None)], 0)
    assert P.check_hopf(12) and P.coproduct((2,)) == {((2,), (0,)): 1, ((1,), (1,)): 2, ((0,), (2,)): 1}
    Podd = HopfAlg([("poly", 1, None)], 0)
    assert Podd.check_hopf(10)                                                              # E3C.1 的奇數公式是乘法的
    G = HopfAlg([("gamma", 2, None)], 0)
    assert G.check_hopf(14) and is_dual(P, G, 14) and is_dual(G, P, 14)                       # E3C.11
    assert P.check_hopf(10, full=True) and Podd.check_hopf(9, full=True)
    LG = HopfAlg([("ext", 1, 2), ("gamma", 2, None)], 0)
    assert is_dual(Podd, LG, 11, emap=lambda e: (e[0] % 2, e[0] // 2), algebra_only=True)     # |x| 奇：代數上 Λ⊗Γ
    E3 = HopfAlg([("ext", 1, 2), ("ext", 3, 2), ("ext", 5, 2)], 0)
    assert E3.check_hopf(9, full=True) and is_dual(E3, E3, 9)                                # Λ 自對偶
    for p in (3, 5):
        Tp = HopfAlg([("trunc", 2, p)], p)
        assert Tp.check_hopf(2 * p) and dual_power_height(Tp, 2 * p + 2) == p                 # 3.C 習題 13：自對偶
    assert dual_power_height(P, 30) is None and dual_power_height(HopfAlg([("poly", 2, None)], 3), 30) == 3   # ℤ[x]* = Γ；ℤ_3[x]* 截斷
    assert [len(E3.basis(d)) for d in range(10)] == hopf_theorem_series([1, 3, 5], [], 9) == ASt.lie_series("U", 3, 9)
    for digs in itertools.product(range(5), repeat=3):
        g = gamma_coeff(list(digs), 3)
        assert (g["c_mod_p"] != 0) == g["rule_nonzero"], digs
    assert gamma_coeff([3], 3)["c"] == 6 and gamma_coeff([0, 3], 3)["c"] == 1680
    assert gamma_mod_p(3, 3)["heights"] == [3, 3, 3] and gamma_mod_p(2, 4)["heights"] == [2, 2, 2, 2]
    for n in range(0, 40):
        for k in range(0, n + 1):
            for p in (2, 3, 5):
                ld = lucas_digits(n, k, p)
                assert ld["mod"] == ld["lucas"] == ld["asl"]
    for p in (2, 3, 5):
        assert primitives_Zp_x(p, False, 30) == primitives_rule(p, False, 30), p
    for p in (3, 5):
        assert primitives_Zp_x(p, True, 30) == primitives_rule(p, True, 30), p
    pj = pontryagin_J([2, 3], 9)
    assert pj["series"] == pj["words"] == [1, 0, 1, 1, 1, 2, 2, 3, 4, 5]
    for n in (2, 3, 4):
        tp = torus_pontryagin(n)
        assert tp["ext_ranks"] == tp["cell_ranks"] == tp["binom"]
    # ---------- 3.D ----------
    for n in range(2, 11):
        assert len(so_cells(n)) == 2 ** (n - 1) and so_z2_series(n) == cell_series(n), n
        assert max(sum(c) for c in so_cells(n)) == so_dim(n)
    for n in range(3, 8):
        r = rho_star_rank(n)
        assert r["rank"] == r["basis"] == r["cells"], (n, r)
    for n in range(2, 9):
        h = so_homology(n)
        assert h["formula"] == h["tensor"], n
        assert all(set(ACo.primary(G)[1]) <= {2} for G in h["formula"])                      # P3D.3：只有 ℤ 與 ℤ_2
        assert [G[0] for G in h["formula"]] == so_free_series(n), n                           # 自由部分＝Λ[a_3, a_7, …]
        assert so_chain_complex(n).check()
        assert so_chain_complex(n).dims_mod_p(2) == cell_series(n)
    assert so_homology(3)["formula"] == [Z, zm(2), O, Z]
    assert so_homology(4)["formula"] == [canon(G) for G in AH.cw_rp(3).tensor(AH.cw_sphere(3)).groups()]
    assert so_homology(5)["formula"] == [Z, zm(2), O, (1, (2,)), zm(2), zm(2), zm(2), Z, zm(2), O, Z]
    for k in range(1, 4):
        H = stiefel_homology(2 * k + 1)
        exp = [O] * (4 * k)
        exp[0], exp[2 * k - 1], exp[4 * k - 1] = Z, zm(2), Z
        assert H == exp, k
    for k in range(2, 5):
        H = stiefel_homology(2 * k)
        assert [i for i, G in enumerate(H) if G != O] == [0, 2 * k - 2, 2 * k - 1, 4 * k - 3] and all(G in (O, Z) for G in H)
    for n in range(2, 8):
        sg = stiefel_vs_gysin(n)
        assert sg["cell"] == sg["gysin"], n
    rng = np.random.default_rng(3)
    for _ in range(20):
        x = rng.normal(size=3)
        x /= np.linalg.norm(x)
        assert np.allclose(rotation_from_vector(x), rotation_from_vector(-x))                  # |x| = 1：對蹠點同一個旋轉
        y = x * rng.uniform(0.1, 0.9)
        R = rotation_from_vector(y)
        assert np.allclose(R @ R.T, np.eye(3)) and abs(np.linalg.det(R) - 1) < 1e-9
        assert abs(rotation_angle(R) - 180 * np.linalg.norm(y)) < 1e-6
    for n in (3, 4, 5):
        for _ in range(10):
            v = rng.normal(size=n)
            R = rho_v(v)
            e1 = np.eye(n)[0]
            th = math.acos(abs(v @ e1) / np.linalg.norm(v))
            assert np.allclose(R, rho_v(-v)) and abs(np.linalg.det(R) - 1) < 1e-9
            assert abs((R @ e1) @ e1 - math.cos(2 * th)) < 1e-9
    for a in (10, 30, 45, 80):
        assert abs(math.degrees(meridian_double(math.radians(a))) - 2 * a) < 1e-9
    for _ in range(10):
        u, v = rng.normal(size=4), rng.normal(size=4)
        u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
        M = psi_so4(u, v)
        assert np.allclose(M @ M.T, np.eye(4)) and abs(np.linalg.det(M) - 1) < 1e-9 and np.allclose(M, psi_so4(-u, -v))
    assert np.allclose(belt_lift(1), [-1, 0, 0, 0]) and np.allclose(belt_lift(2), [1, 0, 0, 0])
    # ---------- 3.E ----------
    tests = [AH.cw_rp(3), AH.cw_rp(6), AH.cw_lens(4, 2), AH.cw_lens(9, 3), AH.cw_lens(3, 3), AH.cw_moore(4, 2), AH.cw_moore(2, 3),
             AH.cw_rp(3).tensor(AH.cw_lens(4, 2)), AH.cw_klein(), so_chain_complex(5), minimal_block(8)]
    for C in tests:
        for p in (2, 3):
            a = bockstein_ranks(C, p)
            b = bh_minimal([canon(G) for G in ACo.cohomology(C)], p)
            assert a["dims"] == b["dims"] == ACo.cohomology_Fp(C, p), (C.title, p, a, b)
            assert a["rank"] == b["rank"] and a["bh"] == b["bh"], (C.title, p, a, b)
    br3, bl4 = bockstein_ranks(AH.cw_rp(3), 2), bockstein_ranks(AH.cw_lens(4, 2), 2)
    assert br3["dims"] == bl4["dims"] == [1, 1, 1, 1] and br3["bh"] == [1, 0, 0, 1] and bl4["bh"] == [1, 1, 1, 1]
    assert br3["bh"] == [G[0] for G in ACo.cohomology(AH.cw_rp(3))]                          # C3E.4：沒有 4 階元素
    for (k, p), (a, b) in p3e3_table().items():
        assert a == b
        exp = (0, 0) if k % p or k == p else (1, 1)
        assert a == exp, (k, p, a)
    for m in (3, 5, 7):
        lr = lens_ring(m, 3)
        assert lr["derivation"] and lr["ring_rank"] == lr["cell_rank"], m
    assert lens_ring(4, 2)["x2"] == 2 == ACo.moore_square(4)["value"] and lens_ring(3, 2)["x2"] == 0
    for m, k in ((2, 2), (4, 2), (6, 2), (8, 4), (12, 4), (8, 2), (6, 3), (9, 3)):
        xs = x_square_mod(m, k)
        assert xs["cell"] == xs["rule"], (m, k, xs)
    rb = rp_square_beta(8)
    assert rb["ker_eq_im"] and rb["im"] == rb["im_formula"] and rb["nu_relation_zero"]
    assert rb["H"] == rp2_integral(8)
    assert rb["H"] == [Z, O, (0, (2, 2)), zm(2), (0, (2, 2, 2)), (0, (2, 2)), (0, (2,) * 4), (0, (2,) * 3), (0, (2,) * 5)]
    assert rb["beta_xy"] == [(1, 2), (2, 1)] and rb["beta_x2y"] == [(2, 2)]
    e6 = e3e6()
    assert e6["H"] == [Z, O, Z, (0, (2, 2)), Z, (0, (2, 2)), zm(2), zm(2)]
    assert e6["cocycle"] and not e6["phi_coboundary"] and e6["two_phi_coboundary"] and e6["top_nonzero"]
    assert e6["products"] == {"X1": "e^4\\times f^3", "X2": "0"}
    for n in (3, 4, 5, 6, 7):
        sb = so_bockstein(n)
        assert sb["beta_sq_zero"] and sb["bh"] == sb["free"] and sb["H_pred"] == sb["H_Z"], n
    sb5 = so_bockstein(5)
    assert sb5["H_Z"] == [Z, O, zm(2), Z, zm(2), zm(2), zm(2), (1, (2,)), O, zm(2), Z]
    assert sb5["H_Z"] == [canon(G) for G in ACo.cohomology(AH.cw_rp(7).tensor(AH.cw_sphere(3)))]
    g5 = so5_generators()
    assert g5["ker"] and g5["y2_eq_x3"] and g5["y2_nonzero"] and g5["beta_b1b3"] == r"\beta_{1}^{2}\beta_{3}+\beta_{1}^{5}"
    g7 = so7_graph()
    assert len(g7["nodes"]) == 64 and g7["maxdim"] == 21 and g7["symmetric"]
    # ---------- 3.F ----------
    assert direct_limit_rep([2] * 5, 2, 3) == Fraction(3, 4) == direct_limit_rep([2] * 5, 3, 6)
    assert direct_limit_rep([2, 3, 4, 5], 3, 1) == Fraction(1, 24)
    for p in (2, 3):
        for N in (1, 2, 3):
            th_ = telescope_h(p, N)
            assert th_["groups"][2] == Z and [abs(c) for c in th_["coords"]] == [p ** (N - i) for i in range(N + 1)]
    assert padic_digits(-1, 3, 5) == [2] * 5 and padic_residues(Fraction(1, 2), 3, 5) == [2, 5, 14, 41, 122]
    for x in (Fraction(1, 2), Fraction(-3, 7), 17, -5):
        for p in (3, 5):
            if Fraction(x).denominator % p == 0:
                continue
            a = padic_digits(x, p, 6)
            r = padic_residues(x, p, 6)
            assert sum(d * p ** i for i, d in enumerate(a)) == r[-1]
            b = padic_digits(Fraction(1, 3) if p != 3 else Fraction(1, 2), p, 6)
            s = padic_add(a, b, p)
            assert sum(d * p ** i for i, d in enumerate(s)) % p ** 6 == (r[-1] + padic_residues(Fraction(1, 3) if p != 3 else Fraction(1, 2), p, 6)[-1]) % p ** 6
    assert [d for d, _ in padic_mul_small(padic_digits(Fraction(1, 2), 3, 6), 2, 3)] == [1, 0, 0, 0, 0, 0]
    for p in (2, 3):
        for N in range(1, 7):
            lt = lim1_truncated(p, N)
            assert lt["coker"] == zm(p ** N) and lt["det"] == p ** N and max(lt["sympy"]) == p ** N
    for x, isint in ((Fraction(1, 2), False), (-1, True), (7, True), (Fraction(-3, 7), False)):
        li = lim1_is_integer(x, 3, 14)
        assert li["integer_like"] == li["is_integer"] == isint
    assert not mittag_leffler("times_p")["stable"] and mittag_leffler("onto")["stable"]
    for p in (2, 3, 5):
        ez = ext_zpinf_zp(p, 6)
        assert all(G == zm(p) for G in ez["coker"])
    for m in range(2, 13):
        for n in range(2, 13):
            he = hom_ext_six(m, n)
            assert he["exact"] and AHt.order(he["seq1"][2]) == he["gcd"] == AHt.order(he["seq2"][3]), (m, n)
    assert err_ext_sum()["fg_ok"]
    # ---------- 3.G ----------
    for m, top in ((2, 1), (2, 2), (2, 3), (2, 5), (3, 3), (5, 3), (4, 5)):
        tr = transfer(m, top)
        assert tr["chain_maps"] and tr["pi_tau"]
        assert tr["H_cover"][top] == Z and tr["H_base"] == [canon(G) for G in ACo.cohomology(AH.cw_lens(m, (top + 1) // 2) if top % 2 else AH.cw_rp(top))]
        if top % 2:
            assert tr["pi_star"] == m and tr["tau_star"] == 1 and tr["tau_star_pi_star"] == m
        else:
            assert tr["pi_star_value"] == 0
    for n in range(1, 8):
        r = rp_rational_invariant(n)
        assert r["deg"] == r["formula"] == r.get("chain_degree", r["formula"]) and r["invariant"] == r["direct"]
    for n in (2, 3, 4, 6):
        g = e3g2(n)
        assert g["pi_star"] == n and g["H1_cover"] == Z and g["Hk_cover"][0] == n
        assert g["injective"][3] == (n % 3 != 0) and g["injective"][2] == (n % 2 != 0) and g["injective"]["Q"]
    for p in (3, 5, 7, 11, 13):
        ic = invariants_cyclic(p, D=4 * p)
        assert ic["invariants"] == ic["average"]
        assert ic["gens"] == (2 * p - 3, 2 * p - 2)
        assert all((x[2] % (2 * p - 2)) in (0, 2 * p - 3) for x in ic["invariants"])
        for d in [d for d in range(1, p) if (p - 1) % d == 0]:
            icd = invariants_cyclic(p, d, D=4 * d + 2)
            assert icd["invariants"] == icd["average"] and all((k + e) % d == 0 for e, k, _ in icd["invariants"])
    assert [x[2] for x in invariants_cyclic(5)["invariants"] if x[2] <= 16] == [0, 7, 8, 15, 16]
    assert invariants_cyclic(7)["gens"] == (11, 12)
    for n, d, p in ((2, 2, 5), (2, 3, 7), (3, 2, 5), (2, 4, 5)):
        mi = monomial_invariants(n, d, p, 12)
        assert mi["reynolds"] == mi["series"], (n, d, p, mi)
        assert mi["order"] == d ** n * math.factorial(n) == mi["prod_degrees"]
    for d, p in ((3, 7), (4, 5), (2, 5)):
        mi = monomial_invariants(2, d, p, 12, q=1)
        assert mi["reynolds"] == mi["series"] and mi["order"] == 2 * d == mi["prod_degrees"]   # E3G.7：二面體群
    for name in WEYL:
        w = weyl_order(name)
        assert w["degrees"] == w["formula"], (name, w)
    assert [weyl_order(n)["degrees"] for n in ("G2", "F4", "E6", "E7", "E8")] == [12, 1152, 51840, 2903040, 696729600]
    assert len(WEYL_BOOK_E7) == len(_cartan("E7")) - 1 and math.prod(WEYL_BOOK_E7) * 18 == weyl_order("E7")["formula"]   # 勘誤 p. 326
    # ---------- 3.H ----------
    cv = cover_via_coeffs()
    assert cv["S1_Zt"] == [zm(2), O] and cv["S1_Zt_coh"] == [O, zm(2)] and cv["S1_d"] == -2       # 3.H 習題 1
    assert cv["S1_Z3"] == cv["triangle"] == [Z, Z] and cv["RP2_reg"] == cv["S2"] == [Z, O, Z]     # E3H.2
    assert cv["RP2_Z"] == [canon(G) for G in AH.cw_rp(2).groups()] and cv["RP2_Zt"] == [zm(2), O, Z]
    kt = klein_table()
    assert kt[(1, 1)] == [canon(G) for G in AH.cw_klein().groups()] == [Z, (1, (2,)), O]
    assert kt[(-1, 1)] == [zm(2), Z, Z] and kt[(1, -1)] == kt[(-1, -1)] == [zm(2), zm(2), O]
    oc = orientation_character(*KLEIN)
    assert oc["twisted_H2"] == oc["cover_orientable"] == [(-1, 1)]
    for g in (1, 2, 3, 4):
        gens, rels = nonorientable(g)
        oc = orientation_character(gens, rels)
        assert oc["twisted_H2"] == oc["cover_orientable"] == [tuple([-1] * g)], g
    for name in ("RP2", "RP3", "RP4", "RP5", "K", "N2", "N3", "N4"):
        t = t3h6_table(name)
        if name in ("RP3", "RP5"):
            continue                                          # 可定向：ℤ̃ 不是定向層，T3H.6 不適用
        assert all(t["ok1"]) and all(t["ok2"]), name
    assert t3h6_table("RP4")["H_*(Zt)"] == [zm(2), O, zm(2), O, Z]
    for g in (2, 3, 4):
        assert t3h6_table(f"N{g}")["H_*(Zt)"] == [zm(2), (g - 1, ()), Z]                         # 3.H 習題 2
    for name in ("RP2", "RP4", "K", "N3"):
        assert twisted_les(name)["ok"], name
    assert twisted_les("K")["cover"] == [Z, (2, ()), Z]                                           # 定向雙葉覆疊＝環面
    for g in (1, 2, 3):
        te = tree_ends(g, 4)
        assert te["enum"] == te["formula"]
    assert tree_ends(1, 4)["formula"] == [1] * 5
    gr = group_ring_torus()
    assert gr["T1_H1"] == Z and gr["Rn_c"][1] == [O, Z] and gr["Rn_c"][2] == [O, O, Z]

    S = screen_numbers()
    assert S["A315"]["L_12：ℤ_2、ℤ_3、ℤ_5 係數的個數（n=0..3）"] == ((1, 1, 1, 1), (1, 1, 1, 1), (1, 0, 0, 1))
    assert htex_items(S["A316"]["E3B.4 的 H_0..H_4"]) == [gtex(G) for G in e3b4(4, 6)["groups"]]
    assert S["A316"]["E3B.4 的 H_0..H_4"] == r"(\mathbb{Z},\mathbb{Z}_{2}\oplus\mathbb{Z}_{12},\mathbb{Z}_{2},\mathbb{Z}_{2},0)"
    assert S["A317"]["洗牌數 (m,n)=(1,1),(2,1),(2,2),(3,2)"] == (2, 3, 6, 10)
    assert S["A318"]["ℤ_2[α]/(α^n) 是 Hopf？n=4,6,8"] == (True, False, True) and S["A318"]["ℂP^∞：(1+z)(2−z) 的係數"] == (2, 1, -1)
    assert S["A318"]["Δ(α²) 的係數 (α²⊗1, α⊗α, 1⊗α²)"] == (1, 2, 1)
    assert S["A319"]["Γ_ℤ_3：α_1³、α_3³ 的係數"] == (6, 1680) and S["A319"]["J(S²)：α_1²=2α_2、α_1α_2=3α_3 的係數"] == (2, 3)
    assert S["A319"]["3.C 習題 7：ℤ_3[x]（|x| 奇）的原始 x^k，k≤30"] == (1, 2, 6, 18)
    assert S["A320"]["SO(4) 的 8 個胞腔維數"] == (0, 1, 2, 3, 3, 4, 5, 6) and S["A320"]["ρ(v) 的旋轉角（v 與 e_1 夾 30°、45°）"] == (60, 90)
    assert S["A322"]["S⁵/ℤ_3：β 的秩（度數 0..5）"] == (0, 1, 0, 1, 0, 0)
    assert S["A323"]["SO(7) 的 β 圖：頂點數、最高維、左右對稱"] == (64, 21, True)
    assert S["A324"]["−1 的 3 進位（低位在右，5 位）"] == "22222" and S["A324"]["1/2 的 3 進位（5 位）"] == "11112"
    assert S["A325"]["截斷 φ*（p=2，N=1..6）的餘核階"] == (2, 4, 8, 16, 32, 64)
    assert S["A326"]["E3G.3 p=5：不變的 (ε,k,度數)"] == ((0, 0, 0), (1, 3, 7), (0, 4, 8), (1, 7, 15), (0, 8, 16))
    assert S["A326"]["S³→RP³：H³ 上 π*、τ*、τ*π*"] == (2, 1, 2)
    assert S["A327"]["S¹ 扭一圈：H_0,H_1"] == r"(\mathbb{Z}_{2},0)"
    assert S["A328"]["Klein 瓶的定向特徵 (χ(a),χ(b))"] == (-1, 1)
    assert S["A328"]["3.H 習題 5：g=2 的樹，球外分支數−1，i=0..3"] == (3, 11, 35, 107)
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
    print(f"at_cohomology_x：同調 UCT（係數的自由分解＝⊗⊕Tor 規則＝mod p 秩）、Tor（自由分解＝gcd）、C3A.6(b)、C3A.7、"
          f"Künneth（胞腔乘積的 Smith＝⊗⊕Tor；體係數＝卷積）、E3B.4（m,n≤6）、洗牌（個數＝二項式、Leibniz 逐項）、Hopf 代數（Δ 乘法性、E3C.3＝二項式＝p 的冪、"
          f"對偶 ℤ[x]*＝Γ、Λ⊗Γ、Λ 自對偶、Γ_ℤp 係數＝Lucas、原始元素＝規則、U(3)＝ASt）、SO(n)（T3D.2 級數＝胞腔、ρ* 單射、P3D.3 公式＝張量積、自由＝Λ、"
          f"Stiefel＝Gysin、旋轉與鏡射、四元數）、Bockstein（上鏈＝P3E.3 規則、透鏡導子、x² 的係數＝規則、RP^∞×RP^∞＝胞腔乘積、E3E.6、SO(3..7) 的 BH＝自由秩、"
          f"SO(5)＝RP⁷×S³ 的群、SO(7) 圖對稱）、極限（望遠鏡、p 進進位、φ* 的 Smith＝det＝sympy、E3F.7、P3F.11 m,n≤12）、轉移（鏈映射、τ*π*＝m、"
          f"E3G.2、E3G.3–7 不變量＝平均＝Reynolds＝級數、|W|＝度數之積＝r!∏標記·det）、局部係數（Fox、Klein 三字元、定向特徵＝雙葉覆疊、T3H.6、"
          f"E3H.2、E3H.3、樹的端點、P3H.5） 全部驗證通過（{time.time() - t0:.1f} 秒）")
