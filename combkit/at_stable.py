# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_stable.py 複製；請改 hatcher_at 那份再同步。
"""
at_stable.py —— Hatcher《Algebraic Topology》第 4 章第二批（附加主題 4.A–4.L）的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_stable.py            自我測試 check()，最後印出「at_stable：…全部驗證通過（x 秒）」
    python utils/at_stable.py --summary  另外印出 A418–A431 畫面上的每一個數字（screen_numbers()）
場景（記作 ASt）、講義（notes\\ch4x\\make_figs.py）、演示庫（codes\\demos\\ch4.py 的 4.A–4.L）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch4_formulas.md 的第二批（§7 以後）。第一批 at_homotopy（AHt：π_i(Sⁿ) 表、穩定莖、les_check、Hopf 纖維、環繞數）、
第 3 章 at_cohomology（ACo：gtex、上同調、相交形式、James）、第 2 章 at_homology（AH：胞腔鏈複形、Smith）、第 1 章 at_pi1（AP：字）照用。
群記法同 ACo：(rank, (撓係數…))；ℤ = (1, ())、0 = (0, ())、ℤ_m = (0, (m,))。mod p 多項式 = dict {指數元組: 係數}。

一、4.A 基點與自由同倫
    reduced_count(L)（F_2 長 L 的約化字：窮舉 vs 4·3^{L−1}）、cyc_reduced_count(L)（循環約化字：窮舉 vs 3^L+1+(1+(−1)^L)）、
    conj_classes(L)（循環約化長度 L 的共軛類＝自由類 [S¹, S¹∨S¹]：窮舉最小旋轉 vs 項鍊公式 (1/L)Σ_{e|L} φ(L/e) c_e）
    s3_classes(k)（Hom(F_k, S_3) 的個數 6^k 與共軛軌道數：窮舉軌道 vs Burnside；4.A X2 的 [⋁_k S¹, K(S_3,1)]）
    z_complex()（4.A X5(a)：n = 3 的水平集 Z：1 個頂點、12 條圈（↔ 立方體的邊）、16 個三角形（每個 3-環面兩片）的胞腔鏈複形）、
      z_homology()（自己的 Smith vs sympy vs χ = 5）、slab_volumes(m)（立方體被 L = Σx_i 的整數平面切成 m 片：Euler 數 vs Irwin–Hall）、OCTA_MODEL
二、4.B Hopf 不變量
    HOPF_MAPS（η、ν、σ：C_f = ℂP²、ℍP²、𝕆P²，H = 1）、hopf_table()（常值 0、Hopf 1、[ι,ι] 的 ±2／0：AHt.whitehead_square）、
    pre_curve(k, w, N)（{z0^k = w·z1} ⊂ S³ 的立體投影）、x1_composition(k)（X1：H(η∘deg k) = k、H(deg k∘η) = k²；公式 vs Gauss 環繞積分）、
    ADAMS（H = 1 只有 n = 2,4,8；可除代數 1,2,4,8；H-空間球面 0,1,3,7；球叢 (0,1,1),(1,3,2),(3,7,4),(7,15,8)）、z_summands()（C4B.2 對表）
三、4.C 最小胞腔結構
    minimal_cells(H)（P4C.1：每個循環直和項一個生成胞腔、每個撓項再一個關係胞腔）、minimal_complex(H)（胞腔鏈複形；AH 的同調 = H）、
    pc3_matrix(eta, wh, m)（P4C.3：φ = Σa_jη_j + Σa_{jk}[i_j,i_k] ↦ 對稱矩陣 b）、PC3_EXAMPLES、pc3_examples()（ACo.form_invariants；對照 ACo 的杯積矩陣）
四、4.D 纖維叢的上同調
    series_mul、ext_series(degs, D)、poly_series(degs, D)、subset_series(degs, D)（外代數：子集窮舉）、lie_series(G, n, D)（U、SU、Sp：C4D.3）、
    sphere_product_ranks(degs)（AH：球面乘積的胞腔張量積）、grassmann_ranks(n, D)（T4D.4：級數 vs 分割數 vs 對稱多項式的單項式數）、
    flag_ranks(n)（F_n(ℂⁿ)：∏(1+…+t^{i−1}) vs sympy Gröbner 的餘不變量）、klein_vs_torus()（L–H 不是環同構）、
    gysin(rB, n, e_mat, D)（Gysin 序列由 ∪e 的矩陣解出 H*(E)）、gysin_e2(rB, n, pmax)（兩列的「小譜序列」表，書外的預告）、
    v2_cells(n)（V_2(ℝ^{n+1}) 的胞腔 0, n−1, n, 2n−1）、unit_tangent(n)（e = χ(Sⁿ)；Gysin vs 胞腔）、circle_bundles()（Hopf、S^{2n+1} → ℂPⁿ、ℂP^∞）、
    thom_mobius()（Möbius 線叢的 Thom 空間 = ℝP²：ℤ 上 Thom 同構不成立、ℤ_2 上成立；平凡叢 = Σ(S¹₊)）
五、4.E–4.F Brown 可表示性、譜
    brown_cp()（h = H̃²：h(S^i) 只在 i = 2 非 0；L4E.3 要貼的胞腔 = AHt.cp_killing = ℂP^∞ 的胞腔）、sphere_spectrum(kmax)、em_shift(nmax, imax)、
    subcomplex(C, sub)、pair_les(C, sub)（偶對的長正合序列：AHt.les_check）、wedge_complex(C, D)、susp_complex(C)、axioms_check()（同倫、正合、楔和、懸垂）
六、4.G 黏合構造與神經
    nerve(sets)、nerve_homology(sets)、circle_cover(centers, half, N)、tetra_cover(c, N)、cover_examples()（S¹ 三弧／二弧、S² 四冠）、open_star_nerve(facets)（X3）
七、4.H Eckmann–Hilton 對偶
    ext_cyclic(m, A)、hom_cyclic(m, A)（Ext(ℤ_m, A) = A/mA、Hom(ℤ_m, A) = A[m]：公式 vs AH.cokernel／窮舉）、
    pi_coeff(m, pin, pinm1)（P4H.2：π_n(X;ℤ_m) 的兩端）、coeff_examples()、homology_decomposition(G)（T4H.3 各層的 H_*）、DUALITY_TABLE（8 列）
八、4.I 穩定分裂
    reduced_complex(C)、smash_split(X, Y)（H̃_*(Σ(X×Y)) = 乘積的胞腔張量 vs H̃ΣX ⊕ H̃ΣY ⊕ Künneth(X∧Y)）、SPLIT_EXAMPLES、
    primitive_root(p)、lens_split(p, e, imax)（P4I.3：H_{2i}(ΣK(ℤ_{p^e},1)) 分給 X_j，i ≡ j mod p−1；規則 vs 疊代 m_j 的作用）
九、4.J 懸垂的迴圈空間
    tensor_ranks(gen_degs, D)（Bott–Samelson：1/(1 − Σt^d) vs J(X) 的字數）、c4j3_vs_c424()、first_unstable(n)（n = 2、4 的核；H = ±2）、ehp_n2()（EHP 追圖）
十、4.K Dold–Thom
    sp_to_cp(points)（E4K.4：點 a ↦ 因子 z+a，∞ 讓次數降 1）、cp_to_sp(coeffs)、sp_path(t)、sp2_homology(n)（E4K.5 的公式 vs 有理轉移＋Macdonald χ，書外）、
    dold_thom(name)（SP(X) ≃_w ∏K(H_n(X), n)：AH 的同調 → TeX）
十一、4.L Steenrod 平方與冪
    binom(m, n)（書的慣例：m < 0、n < 0、m < n 時 0）、lucas(m, n, p)、op_closed(e, i, p, s)／op_rec(e, i, p, s)（Sq^i、P^i 在單項式上：乘積公式 vs Cartan 遞迴）、
    apply_word(I, poly, p, s, method)、sq_rp(n)（Sq(xⁿ) = xⁿ(1+x)ⁿ 的指數）、sq_cp(n)、sq_hp(n)、pascal_mod(p, rows)、
    adem(a, b)、reduce_adm(I)（Adem 化簡器 → 容許基）、admissible(d)、excess(I)、milnor_dims(D)、eval_dims(D)（在 x1⋯x_d 上的秩，不用 Adem）、
    adem_check(D)（每條 Adem 關係在 𝔽_2[x_1..x_k] 上兩邊相等）、p4l8(imax)、p4l11()、sq74_relations()、a1_basis()、A1_NODES、a1_diagram()、
    kz2_generators(n, D)、kz_generators(n, D)（書外：K(ℤ,n)，末項 ≠ 1）、split_graph_rp(N)、vector_fields(n)、radon_hurwitz(n)、
    SqModule、tensor_sq(M, N, k, x, y)、e4l7()（M(ℤ_2,n) 的 𝟙 階 4）、x2_4l()、t4l9_degrees(nmax)（C4L.10：只剩 2、4）、
    奇質數：p_alpha_power(n, p)（P(αⁿ) = αⁿ(1+α^{p−1})ⁿ）、p_adem(a, b, p)、p_adem_check(p, D)、adm_p_count(p, D) vs milnor_p_dims(p, D)、
    split_graph_k3(N)、zero_free_rows(N, p)（p. 492 的「n = 3^k m − 1 的列沒有 0」只對 m = 1, 2 成立：勘誤）、p_relations(p, n)（p. 501 奇質數的關係，求值核對）、
    hp_degree(d, pmax)（E4L.4：Euler 判準 vs 平方剩餘表）、half_factorial(p)、a_normalization(p, imax)、x3_4l()、lefschetz_hp(d, n)
十二、screen_numbers() → {幕: {名稱: 值}}；check()
"""
from __future__ import annotations

import functools
import itertools
import math
import sys
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_stable.py（utils 套件）
    from . import at_cohomology as ACo
    from . import at_homology as AH
    from . import at_homotopy as AHt
    from . import at_pi1 as AP
except ImportError:
    try:                                # combkit：combkit/at_stable.py
        from .. import at_cohomology as ACo  # type: ignore
        from .. import at_homology as AH  # type: ignore
        from .. import at_homotopy as AHt  # type: ignore
        from .. import at_pi1 as AP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_stable.py
        import at_cohomology as ACo  # type: ignore
        import at_homology as AH  # type: ignore
        import at_homotopy as AHt  # type: ignore
        import at_pi1 as AP  # type: ignore

Z = (1, ())
O = (0, ())
canon, gtex, same, gsum = ACo.canon, ACo.gtex, ACo.same, ACo.gsum
Zm = AHt.Zm


def htex(Gs) -> str:
    return "(" + ",".join(gtex(G) for G in Gs) + ")"


# =============================================================================
# 一、4.A 基點與自由同倫
# =============================================================================
LETTERS = "aAbB"


def _inv(c: str) -> str:
    return c.swapcase()


def _words(L: int):
    return ("".join(w) for w in itertools.product(LETTERS, repeat=L))


def reduced_count(L: int) -> dict:
    """F_2 裡長 L 的約化字（＝基點類 ⟨S¹, S¹∨S¹⟩ = π_1 中長 L 的元素）：窮舉（AP.is_reduced）vs 4·3^{L−1}。"""
    n = sum(1 for w in _words(L) if AP.is_reduced(w))
    return {"enum": n, "formula": 4 * 3 ** (L - 1)}


def _cyc_reduced(w: str) -> bool:
    return AP.is_reduced(w) and (len(w) < 2 or w[0] != _inv(w[-1]))


def cyc_reduced_count(L: int) -> dict:
    n = sum(1 for w in _words(L) if _cyc_reduced(w))
    return {"enum": n, "formula": 3 ** L + 1 + (1 + (-1) ** L)}


def _phi(n: int) -> int:
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def conj_classes(L: int) -> dict:
    """自由類 [S¹, S¹∨S¹] = F_2 的共軛類；每類有唯一的循環約化字（差一個旋轉）。窮舉：最小旋轉的個數；公式：項鍊 (1/L)Σ_{e|L} φ(L/e) c_e。"""
    reps = set()
    for w in _words(L):
        if _cyc_reduced(w):
            reps.add(min(w[i:] + w[:i] for i in range(L)))
    c = {e: cyc_reduced_count(e)["formula"] for e in range(1, L + 1)}
    f = sum(_phi(L // e) * c[e] for e in range(1, L + 1) if L % e == 0)
    assert f % L == 0
    return {"enum": len(reps), "formula": f // L}


S3 = list(itertools.permutations(range(3)))


def _pmul(p, q):           # (p∘q)(i) = p(q(i))
    return tuple(p[q[i]] for i in range(3))


def _pinv(p):
    r = [0] * 3
    for i, x in enumerate(p):
        r[x] = i
    return tuple(r)


def s3_classes(k: int) -> dict:
    """[⋁_k S¹, K(S_3,1)] = Hom(F_k, S_3)/共軛（4.A X2）：Hom 的個數 6^k；軌道數：窮舉 vs Burnside (1/6)Σ_g |C(g)|^k。"""
    homs = list(itertools.product(S3, repeat=k))
    seen, orbits = set(), 0
    for h in homs:
        if h in seen:
            continue
        orbits += 1
        for g in S3:
            seen.add(tuple(_pmul(_pmul(g, x), _pinv(g)) for x in h))
    burn = sum(sum(1 for x in S3 if _pmul(g, x) == _pmul(x, g)) ** k for g in S3)
    assert burn % 6 == 0
    return {"based": len(homs), "free_enum": orbits, "free_burnside": burn // 6}


def z_complex() -> "AH.ChainComplex":
    """4.A X5(a)（n = 3）：Z = (S¹∨S¹)³ ∩ {Σθ = 0}。8 個 3-環面 v = (s0,s1,s2) ∈ {a,b}³（↔ 立方體頂點）各切出一個 2-環面＝兩片三角形
    T1 = {x+y+z = 1}、T2 = {x+y+z = 2}；三條邊都是圈 C_{ij}(s_i, s_j)（平面 x_i + x_j = 1，由 e_i 走到 e_j；↔ 立方體的 12 條邊）。
    ∂T1 = C12 − C02 + C01、∂T2 = −∂T1（本檔的定向推導見 ch4_formulas.md §7 A418）。"""
    circles = [(i, j, si, sj) for (i, j) in ((0, 1), (0, 2), (1, 2)) for si in (0, 1) for sj in (0, 1)]
    idx = {c: n for n, c in enumerate(circles)}
    cols = []
    for v in itertools.product((0, 1), repeat=3):
        col = [0] * 12
        col[idx[(0, 1, v[0], v[1])]] += 1
        col[idx[(0, 2, v[0], v[2])]] -= 1
        col[idx[(1, 2, v[1], v[2])]] += 1
        cols.append(col)
        cols.append([-x for x in col])
    d2 = AH.Z([[cols[c][r] for c in range(16)] for r in range(12)])
    d1 = AH.Z(np.zeros((1, 12), dtype=int))
    names = {0: ["v"], 1: [f"C{i}{j}({'ab'[si]}{'ab'[sj]})" for (i, j, si, sj) in circles],
             2: [f"T{t}({''.join('ab'[x] for x in v)})" for v in itertools.product((0, 1), repeat=3) for t in (1, 2)]}
    return AH.ChainComplex([1, 12, 16], {1: d1, 2: d2}, names, "Z (4.A X5a)")


def z_homology() -> dict:
    C = z_complex()
    g = C.groups()
    gs = [canon((r, tuple(t))) for r, t in C.homology_sympy()]
    return {"cells": tuple(C.dims), "groups": g, "sympy": gs, "chi_cells": C.chi_cells(), "chi_betti": C.chi_betti(),
            "betti": tuple(G[0] for G in g)}


def _eulerian(m: int, k: int) -> int:
    return sum((-1) ** j * math.comb(m + 1, j) * (k + 1 - j) ** m for j in range(k + 2))


def _irwin_hall_cdf(m: int, x: int) -> Fraction:
    return Fraction(sum((-1) ** j * math.comb(m, j) * (x - j) ** m for j in range(x + 1)), math.factorial(m))


def slab_volumes(m: int = 3) -> dict:
    """立方體 [0,1]^m 被 L = Σx_i 的整數平面切成 m 片（p. 424 的圖：m = 3 被 L = 1, 2 切成 3 片）；第 k 片的體積：Euler 數 A(m, k−1)/m! vs Irwin–Hall。"""
    e = [Fraction(_eulerian(m, k), math.factorial(m)) for k in range(m)]
    ih = [_irwin_hall_cdf(m, k + 1) - _irwin_hall_cdf(m, k) for k in range(m)]
    return {"slabs": m, "cuts": tuple(range(1, m)), "eulerian": e, "irwin_hall": ih}


OCTA_MODEL = {"tori": 8, "circles": 12, "zero_cells": 1, "cube_vertices": 8, "cube_edges": 12, "octa_faces": 8, "octa_edges": 12,
              "octa_vertices": 6, "symmetry": 48}


# =============================================================================
# 二、4.B Hopf 不變量
# =============================================================================
HOPF_MAPS = [("eta", r"\eta", 2, r"\mathbb{C}P^2"), ("nu", r"\nu", 4, r"\mathbb{H}P^2"), ("sigma", r"\sigma", 8, r"\mathbb{O}P^2")]


def hopf_table() -> dict:
    """H(f)：常值映射 0（C_f = Sⁿ∨S^{2n}，α 只在 Sⁿ 上）、三個 Hopf 映射 1（C_f 的環 ℤ[α]/(α³)）、[ι_n,ι_n] 的 H = 2（n 偶）、0（n 奇）。"""
    wh = {n: AHt.whitehead_square(n) for n in range(2, 9)}
    eta = AHt.hopf_invariant_eta()
    return {"const": 0, "hopf": {name: 1 for name, *_ in HOPF_MAPS}, "eta_linking": abs(eta["linking"]), "eta_cup": eta["cup"],
            "whitehead": {n: (w["james"], w["expand"]) for n, w in wh.items()}}


def pre_curve(k: int, w: complex = 1.0, N: int = 400) -> np.ndarray:
    """{(z0, z1) ∈ S³ : z0^k = w·z1}（度數 k 的 S³ → S³，(z0,z1) ↦ (z0^k, z1)/‖·‖，再接 Hopf 映射後，w 的原像）的立體投影（N+1 點）。"""
    aw = abs(w)
    lo, hi = 0.0, 1.0
    for _ in range(80):                                   # r² + r^{2k}/|w|² = 1
        mid = (lo + hi) / 2
        if mid * mid + mid ** (2 * k) / aw ** 2 < 1:
            lo = mid
        else:
            hi = mid
    r = lo
    t = np.linspace(0, 2 * np.pi, N + 1)
    z0 = r * np.exp(1j * t)
    z1 = z0 ** k / w
    return AHt.stereo(AHt.to_r4(z0, z1))


def x1_composition(k: int, N: int = 120) -> dict:
    """4.B X1：H(η∘f) = deg f·H(η) = k；H(g∘η) = (deg g)²·H(η) = k²（g(z) = z^k）。算法二：原像的 Gauss 環繞數（書外：H = 環繞數）。
    前者：{z0^k = z1} 與 {z0^k = −z1} 兩條曲線；後者：z^k = 1 與 z^k = −1 的 k 個根上的 Hopf 纖維，兩兩環繞數相加。"""
    pre = AHt.linking_gauss(pre_curve(k, 1.0, 160 * k), pre_curve(k, -1.0, 160 * k))
    r1 = [np.exp(2j * np.pi * j / k) for j in range(k)]
    r2 = [np.exp(1j * np.pi * (2 * j + 1) / k) for j in range(k)]
    F1 = [AHt.hopf_fiber_r3(u, N) for u in r1]
    F2 = [AHt.hopf_fiber_r3(u, N) for u in r2]
    post = sum(AHt.linking_gauss(a, b) for a in F1 for b in F2)
    return {"pre_formula": k, "post_formula": k * k, "pre_gauss": abs(pre), "post_gauss": abs(post)}


ADAMS = {"hopf_one_n": (2, 4, 8), "division_algebra_dims": (1, 2, 4, 8), "h_space_spheres": (0, 1, 3, 7),
         "sphere_bundles": ((0, 1, 1), (1, 3, 2), (3, 7, 4), (7, 15, 8))}


def z_summands(nmax: int = 6) -> dict:
    """C4B.2：n 偶 ⇒ π_{2n−1}(Sⁿ) 有 ℤ 直和項（H 或 H/2 映成 ℤ）；n 奇 ⇒ H = 0，表裡 π_{2n−1}(Sⁿ) 有限（Serre）。表 p. 339 只到 i ≤ 12。"""
    return {n: AHt.pi(2 * n - 1, n)[0] for n in range(2, nmax + 1) if 2 * n - 1 <= AHt.IMAX}


# =============================================================================
# 三、4.C 最小胞腔結構
# =============================================================================
def minimal_cells(H) -> list:
    """P4C.1：H = [H_0, H_1, …]（單連通，H_0 = ℤ、H_1 = 0）。回傳 [(維數, 種類, 說明)]：e⁰（"base"）、每個循環直和項一個生成胞腔（"gen"）、
    每個撓項 ℤ_k 再一個 (n+1) 維關係胞腔（"rel"，邊界 = k × 生成胞腔）。"""
    cells = [(0, "base", "")]
    for n, G in enumerate(H):
        if n == 0:
            continue
        r, tors = canon(G)
        cells += [(n, "gen", "Z")] * r
        for t in tors:
            cells.append((n, "gen", f"Z{t}"))
            cells.append((n + 1, "rel", t))
    return sorted(cells, key=lambda c: (c[0], c[1] != "base", c[1] == "rel"))


def minimal_complex(H) -> "AH.ChainComplex":
    cells = minimal_cells(H)
    top = max(c[0] for c in cells)
    by = {n: [c for c in cells if c[0] == n] for n in range(top + 1)}
    dims = [len(by[n]) for n in range(top + 1)]
    d = {}
    for n in range(1, top + 1):
        M = np.zeros((dims[n - 1], dims[n]), dtype=int)
        gens = [k for k, c in enumerate(by[n - 1]) if c[1] == "gen" and c[2].startswith("Z") and c[2] != "Z"]
        rels = [k for k, c in enumerate(by[n]) if c[1] == "rel"]
        for g, rcol in zip(gens, rels):
            M[g, rcol] = by[n][rcol][2]
        d[n] = AH.Z(M)
    return AH.ChainComplex(dims, d, None, "minimal")


def pc3_matrix(eta, wh=None, m=None) -> np.ndarray:
    """P4C.3：φ = Σ a_j η_j + Σ_{j<k} a_{jk}[i_j, i_k] ↦ 杯積矩陣 b（b_jj = a_j、b_jk = b_kj = a_jk）。eta = [a_j]、wh = {(j, k): a_jk}。"""
    m = m or len(eta)
    b = np.zeros((m, m), dtype=int)
    for j, a in enumerate(eta):
        b[j, j] = a
    for (j, k), a in (wh or {}).items():
        b[j, k] = b[k, j] = a
    return b


PC3_EXAMPLES = {"CP2": dict(eta=[1], wh={}, tex=r"\eta_1", space=r"\mathbb{C}P^2"),
                "S2xS2": dict(eta=[0, 0], wh={(0, 1): 1}, tex=r"[i_1,i_2]", space=r"S^2\times S^2"),
                "CP2#-CP2": dict(eta=[1, -1], wh={}, tex=r"\eta_1-\eta_2", space=r"\mathbb{C}P^2\#\overline{\mathbb{C}P^2}")}


def pc3_examples() -> dict:
    """三個例子：矩陣、ACo.form_invariants（det、奇偶、簽名）；對照：ℂP² 的 α² = β（ACo）、S²×S² 的杯積矩陣（ACo.product_forms）、連通和＝區塊直和。"""
    out = {}
    for k, ex in PC3_EXAMPLES.items():
        b = pc3_matrix(ex["eta"], ex["wh"])
        inv = ACo.form_invariants(b.tolist())
        out[k] = {"matrix": b.tolist(), "det": inv["det"], "even": inv["even"], "signature": inv["signature"]}
    ref = {"CP2": [[1]], "S2xS2": [[abs(x) for x in r] for r in ACo.product_forms()["S2xS2"]["matrix"]], "CP2#-CP2": [[1, 0], [0, -1]]}
    out["reference"] = ref
    return out


# =============================================================================
# 四、4.D 纖維叢的上同調
# =============================================================================
def series_mul(a, b, D: int) -> list:
    out = [0] * (D + 1)
    for i, x in enumerate(a[:D + 1]):
        if x:
            for j, y in enumerate(b[:D + 1 - i]):
                out[i + j] += x * y
    return out


def ext_series(degs, D: int) -> list:
    s = [1] + [0] * D
    for d in degs:
        f = [0] * (D + 1)
        f[0] = 1
        if d <= D:
            f[d] += 1
        s = series_mul(s, f, D)
    return s


def poly_series(degs, D: int) -> list:
    s = [1] + [0] * D
    for d in degs:
        f = [1 if k % d == 0 else 0 for k in range(D + 1)]
        s = series_mul(s, f, D)
    return s


def subset_series(degs, D: int) -> list:
    """外代數的基＝生成元的子集：窮舉子集、依次數計數（與 ext_series 的乘積公式獨立）。"""
    s = [0] * (D + 1)
    for r in range(len(degs) + 1):
        for S in itertools.combinations(degs, r):
            if sum(S) <= D:
                s[sum(S)] += 1
    return s


def lie_degs(G: str, n: int) -> list:
    return {"U": [2 * i - 1 for i in range(1, n + 1)], "SU": [2 * i - 1 for i in range(2, n + 1)],
            "Sp": [4 * i - 1 for i in range(1, n + 1)]}[G]


def lie_series(G: str, n: int, D: int = None) -> list:
    degs = lie_degs(G, n)
    D = sum(degs) if D is None else D
    return ext_series(degs, D)


def sphere_product_ranks(degs) -> list:
    """H_*(S^{d1}×…×S^{dk})：AH 胞腔鏈複形的張量積（Smith）——與外代數的級數獨立（C4D.3 之後的那句：同調和球面乘積一樣）。"""
    C = AH.cw_sphere(degs[0])
    for d in degs[1:]:
        C = C.tensor(AH.cw_sphere(d))
    return [G[0] for G in C.groups()]


def _partitions_max(d: int, n: int) -> int:
    @functools.lru_cache(None)
    def p(k, m):
        if k == 0:
            return 1
        if m == 0:
            return 0
        return sum(p(k - j * m, m - 1) for j in range(k // m + 1))
    return p(d, n)


def grassmann_ranks(n: int, D: int) -> dict:
    """T4D.4：H^{2d}(G_n(ℂ^∞)) 的秩：級數 ∏_{i≤n}(1−t^i)^{−1} vs 部分 ≤ n 的分割數 vs n 個變數、d 次對稱多項式的維數（排序的指數向量個數）。"""
    s = poly_series(range(1, n + 1), D)
    parts = [_partitions_max(d, n) for d in range(D + 1)]
    sym = [sum(1 for e in itertools.product(range(d + 1), repeat=n) if sum(e) == d and list(e) == sorted(e, reverse=True)) for d in range(D + 1)]
    return {"series": s, "partitions": parts, "sym_monomials": sym}


def flag_ranks(n: int) -> dict:
    """F_n(ℂⁿ)：H^{2d} 的秩。算法一：級數 ∏_{i=1}^n (1+t+…+t^{i−1})；算法二：4.D X4 的 ℤ[x_1..x_n]/(σ_1..σ_n)，用 sympy 的 Gröbner 基數標準單項式。"""
    s = [1]
    for i in range(1, n + 1):
        s = series_mul(s + [0] * (n * n), [1] * i, n * (n - 1) // 2)
    s = s[:n * (n - 1) // 2 + 1]
    import sympy as sp
    X = sp.symbols(f"x1:{n + 1}")
    sig = [sum(sp.prod(c) for c in itertools.combinations(X, k)) for k in range(1, n + 1)]
    G = sp.groebner(sig, *X, order="grevlex")
    lead = [sp.Poly(g, *X).monoms(order="grevlex")[0] for g in G.exprs]
    top = n * (n - 1) // 2
    std = [0] * (top + 2)
    for e in itertools.product(range(top + 1), repeat=n):
        if sum(e) <= top + 1 and not any(all(e[i] >= m[i] for i in range(n)) for m in lead):
            std[sum(e)] += 1
    return {"series": s, "groebner": std[:top + 1], "beyond_top": std[top + 1], "total": sum(s), "factorial": math.factorial(n)}


def flag_total(n: int, k: int) -> dict:
    """F_n(ℂ^k)：H* 自由、基 x_1^{i_1}⋯x_n^{i_n}，i_j ≤ k−j（p. 436）：數基 vs k!/(k−n)!。"""
    cnt = sum(1 for _ in itertools.product(*[range(k - j + 1) for j in range(1, n + 1)]))
    return {"count": cnt, "formula": math.factorial(k) // math.factorial(k - n)}


def klein_vs_torus() -> dict:
    """L–H 只是模同構：Klein 瓶（S¹ 上的 S¹ 叢）與 T² 的 ℤ_2 上同調維數都是 1, 2, 1，但 Klein 瓶有平方不為 0 的一維類（ACo 的杯積矩陣）。"""
    K = np.array(ACo.nonorientable_cup_matrix(2)) % 2
    T = np.array(ACo.surface_cup_matrix(1)) % 2
    return {"dims_K": ACo.cohomology_Fp(AH.cw_klein(), 2), "dims_T": ACo.cohomology_Fp(AH.cw_surface(1), 2),
            "K_squares": [int(K[i, i]) for i in range(2)], "T_squares": [int(T[i, i]) for i in range(2)]}


def _cok(M, rows: int) -> tuple:
    if rows == 0:
        return O
    if M is None or M.size == 0:
        return (rows, ())
    return canon(AH.cokernel(AH.Z(M), rows=rows))


def _ker_rank(M, cols: int) -> int:
    if cols == 0:
        return 0
    if M is None or M.size == 0:
        return cols
    return cols - AH.rank_Q(AH.Z(M))


def gysin(rB, n: int, e_mat, D: int = None) -> list:
    """Gysin 序列（p. 438）：S^{n−1} → E → B 可定向，H*(B) 自由（秩 rB[i]），∪e：H^i(B) → H^{i+n}(B) 的矩陣 e_mat(i)（rB[i+n] × rB[i]）。
    H^i(E) ≅ Coker(∪e: H^{i−n} → H^i) ⊕ Ker(∪e: H^{i−n+1} → H^{i+1})（後者自由，所以分裂）。回傳 H^0..H^D(E)。"""
    D = len(rB) + n - 2 if D is None else D
    r = lambda i: rB[i] if 0 <= i < len(rB) else 0      # noqa: E731

    def mat(i):
        if r(i) == 0 or r(i + n) == 0:
            return None
        return np.array(e_mat(i), dtype=int).reshape(r(i + n), r(i))
    out = []
    for i in range(D + 1):
        c = _cok(mat(i - n), r(i))
        k = _ker_rank(mat(i - n + 1), r(i - n + 1))
        out.append(canon((c[0] + k, c[1])))
    return out


def gysin_e2(rB, n: int, pmax: int) -> dict:
    """兩列的 E_2 表（書外的預告：最簡單的譜序列）：列 q = n−1、0；行 p = 0..pmax；格子 H^p(B)⊗H^q(S^{n−1})；d：(p, n−1) → (p+n, 0) 就是 ∪e。"""
    cell = lambda p: (r"\mathbb{Z}" if rB[p] == 1 else (rf"\mathbb{{Z}}^{{{rB[p]}}}" if rB[p] else "0")) if p < len(rB) else "0"  # noqa: E731
    rows = [[cell(p) for p in range(pmax + 1)] for _ in (n - 1, 0)]
    arrows = [(p, p + n) for p in range(pmax + 1) if p + n <= pmax and p < len(rB) and rB[p] and p + n < len(rB) and rB[p + n]]
    return {"q": (n - 1, 0), "rows": rows, "d_arrows": arrows}


def v2_cells(n: int) -> "AH.ChainComplex":
    """V_2(ℝ^{n+1})（Sⁿ 的單位切叢）的胞腔結構（3.D）：胞腔 0, n−1, n, 2n−1；∂e^n = (1+(−1)^n) e^{n−1}、其餘 0。"""
    dims = [0] * (2 * n)
    for k in (0, n - 1, n, 2 * n - 1):
        dims[k] += 1
    d = {n: [[1 + (-1) ** n]]} if n >= 2 else {}
    return AH.ChainComplex(dims, d, None, f"V2(R{n + 1})")


def unit_tangent(n: int) -> dict:
    """Sⁿ 的單位切叢 S^{n−1} → V_2(ℝ^{n+1}) → Sⁿ：e = χ(Sⁿ)（Gysin 的 ∪e：H⁰ → Hⁿ 乘 χ）；H*(V_2) 由 Gysin vs 胞腔上同調（ACo）。"""
    chi = AH.cw_sphere(n).chi_cells()
    rB = [1] + [0] * (n - 1) + [1]
    gy = gysin(rB, n, lambda i: [[chi]] if i == 0 else [[0]], 2 * n - 1)
    cell = ACo.cohomology(v2_cells(n))
    return {"euler": chi, "gysin": gy, "cellular": cell, "Hn": gy[n]}


def circle_bundles(nmax: int = 4) -> dict:
    """S¹ → S^{2n+1} → ℂPⁿ：e = 生成元，∪e 在 ℂPⁿ 上是同構（直到頂維）⇒ Gysin 給 H*(S^{2n+1})；對照 AH 的 S^{2n+1}。E4D.5：ℂP^∞ 時 ∪e 全是同構 ⇒ ℤ[e]。"""
    out = {}
    for n in range(1, nmax + 1):
        rB = [1 if k % 2 == 0 else 0 for k in range(2 * n + 1)]
        gy = gysin(rB, 2, lambda i: [[1]], 2 * n + 1)
        out[n] = {"gysin": gy, "sphere": ACo.cohomology(AH.cw_sphere(2 * n + 1))}
    return out


def thom_mobius() -> dict:
    """Thom 空間：平凡 D¹ 叢 S¹×D¹ 的 T(E) = Σ(S¹₊) ≃ S¹∨S²（4.D X8），Möbius 叢的 T(E) = ℝP²。
    Thom 同構 H^i(S¹) ≅ H̃^{i+1}(T(E))：平凡叢 ℤ 上成立；Möbius 叢只在 ℤ_2 上成立（不可定向，T4D.10）。"""
    wedge = AH.ChainComplex([1, 1, 1], {}, None, "S1vS2")
    rp2 = AH.cw_rp(2)
    base_Z = ACo.cohomology(AH.cw_circle())
    return {"base_Z": base_Z, "trivial_Z": ACo.cohomology(wedge), "mobius_Z": ACo.cohomology(rp2),
            "base_Z2": ACo.cohomology_Fp(AH.cw_circle(), 2), "mobius_Z2": ACo.cohomology_Fp(rp2, 2)}


# =============================================================================
# 五、4.E–4.F Brown 可表示性、譜
# =============================================================================
def brown_cp(imax: int = 8) -> dict:
    """h = H̃²(−;ℤ)：h(S^i)（ACo 上同調）只在 i = 2 是 ℤ ⇒ L4E.3 從 S² 起，π_i(K) → h(S^i) 的核要一路殺掉（i ≥ 3）：
    貼的胞腔維數 = AHt.cp_killing（由 ℂP^k 的 π_* 算）＝ ℂP^∞ 的胞腔 4, 6, 8, 10。"""
    h = [ACo.cohomology(AH.cw_sphere(i))[2] if i >= 2 else O for i in range(1, imax + 1)]
    return {"h_spheres": h, "cells": AHt.cp_killing(4), "cp_cells": [2 * k + 2 for k in range(1, 5)]}


def sphere_spectrum(kmax: int = 4) -> dict:
    """球譜：π_k = lim π_{n+k}(Sⁿ)（表 p. 339 的對角線）從 n = k+2 起固定 ＝ π^s_k（表 p. 384）。"""
    out = {}
    for k in range(kmax + 1):
        diag = AHt.stable_diagonal(k)
        out[k] = {"diag": diag, "from": AHt.stable_from(k), "stem": AHt.STABLE_STEMS[k],
                  "stable_ok": all(same(G, AHt.STABLE_STEMS[k]) for n, G in diag if n >= AHt.stable_from(k))}
    return out


def em_shift(nmax: int = 4, imax: int = 6) -> dict:
    """Ω K(ℤ, n+1) ≃ K(ℤ, n)：π_i(ΩK(ℤ,n+1)) = π_{i+1}(K(ℤ,n+1)) 逐格等於 π_i(K(ℤ,n))（Ω 譜的位移表）。"""
    pk = lambda i, n: Z if i == n else O        # noqa: E731
    return {n: ([pk(i, n) for i in range(imax + 1)], [pk(i + 1, n + 1) for i in range(imax + 1)]) for n in range(1, nmax + 1)}


def subcomplex(C, sub: dict) -> "AH.ChainComplex":
    dims = [len(sub.get(n, [])) for n in range(C.top + 1)]
    d = {}
    for n in range(1, C.top + 1):
        if dims[n] and dims[n - 1]:
            d[n] = AH.Z(C.d(n)[np.ix_(sub[n - 1], sub[n])])
    return AH.ChainComplex(dims, d, None, C.title + "_sub")


def pair_les(C, sub: dict) -> dict:
    """偶對 (X, A) 的長正合序列 ⋯ → H_n(A) → H_n(X) → H_n(X,A) → H_{n−1}(A) → ⋯ → H_0(X,A) → 0（同調理論的正合公理）：AHt.les_check。"""
    A = subcomplex(C, sub)
    HA, HX, HR = A.groups(), C.groups(), C.relative(sub).groups()
    g = lambda L, n: L[n] if n < len(L) else O     # noqa: E731
    seq = [O]
    for n in range(C.top, -1, -1):
        seq += [g(HA, n), g(HX, n), g(HR, n)]
    seq.append(O)
    return {"A": HA, "X": HX, "XA": HR, "les": AHt.les_check(seq)}


def wedge_complex(C, D) -> "AH.ChainComplex":
    """兩個只有一個 0 胞腔的 CW 的楔和（0 胞腔合併；其餘胞腔並排，邊界分塊對角）。"""
    top = max(C.top, D.top)
    dims = [1] + [C.dim(n) + D.dim(n) for n in range(1, top + 1)]
    d = {}
    for n in range(2, top + 1):
        M = np.zeros((dims[n - 1], dims[n]), dtype=object)
        if C.dim(n) and C.dim(n - 1):
            M[:C.dim(n - 1), :C.dim(n)] = C.d(n)
        if D.dim(n) and D.dim(n - 1):
            M[C.dim(n - 1):, C.dim(n):] = D.d(n)
        d[n] = AH.Z(M)
    return AH.ChainComplex(dims, d, None, f"{C.title}v{D.title}")


def susp_complex(C) -> "AH.ChainComplex":
    """約化懸垂 ΣX（X 只有一個 0 胞腔）：e⁰ ＋ 每個 n 胞腔（n ≥ 1）一個 (n+1) 胞腔，∂ 照搬（差正負號不影響同調）。"""
    dims = [1, 0] + [C.dim(n) for n in range(1, C.top + 1)]
    d = {n + 1: AH.Z(-C.d(n)) for n in range(2, C.top + 1) if C.dim(n) and C.dim(n - 1)}
    return AH.ChainComplex(dims, d, None, "S" + C.title)


def axioms_check() -> dict:
    """同調理論的公理在小 CW 上：(ii) 正合：(D², S¹)、(ℝP², ℝP¹)、(T², S¹∨S¹)；(iii) 楔和：H̃(X∨Y) = H̃(X)⊕H̃(Y)；懸垂：H̃_{n+1}(ΣX) = H̃_n(X)。"""
    D2 = AH.ChainComplex([1, 1, 1], {2: [[1]]}, None, "D2")
    T2 = AH.cw_surface(1)
    pairs = {"(D2,S1)": pair_les(D2, {0: [0], 1: [0]}), "(RP2,RP1)": pair_les(AH.cw_rp(2), {0: [0], 1: [0]}),
             "(T2,S1vS1)": pair_les(T2, {0: [0], 1: [0, 1]})}
    wedges = {}
    for a, b in ((AH.cw_rp(2), AH.cw_sphere(2)), (T2, AH.cw_rp(3)), (AH.cw_moore(3, 2), AH.cw_rp(2))):
        W = wedge_complex(a, b).reduced_groups()
        ra, rb = a.reduced_groups(), b.reduced_groups()
        n = len(W)
        g = lambda L, k: L[k] if k < len(L) else O    # noqa: E731
        wedges[f"{a.title}v{b.title}"] = all(same(W[k], gsum(g(ra, k), g(rb, k))) for k in range(n))
    susp = {}
    for X in (AH.cw_rp(2), AH.cw_rp(3), T2, AH.cw_moore(4, 2)):
        S = susp_complex(X).reduced_groups()
        R = X.reduced_groups()
        susp[X.title] = all(same(S[k + 1], R[k]) for k in range(len(R))) and same(S[0], O)
    return {"pairs": pairs, "wedge": wedges, "suspension": susp}


# =============================================================================
# 六、4.G 黏合構造與神經
# =============================================================================
def nerve(sets) -> list:
    """覆蓋的神經：頂點 = 集合的編號，單形 = 交集非空的編號子集。回傳所有單形（排序的元組）。"""
    k = len(sets)
    out = []
    for r in range(1, k + 1):
        for S in itertools.combinations(range(k), r):
            inter = set.intersection(*[sets[i] for i in S])
            if inter:
                out.append(S)
    return out


def nerve_homology(sets) -> list:
    return AH.DeltaComplex.simplicial(nerve(sets)).groups()


def _runs_cyclic(pts: set, N: int) -> int:
    if not pts:
        return 0
    if len(pts) == N:
        return 1
    return sum(1 for i in pts if (i - 1) % N not in pts)


def circle_cover(centers_deg, half_deg: float, N: int = 720) -> dict:
    """S¹ 上 N 個取樣點；弧 U_i = 與中心角距 < half 的點。回傳集合、神經、神經的同調、兩兩交集的分支數。"""
    ang = [360.0 * j / N for j in range(N)]
    dist = lambda a, c: abs((a - c + 180.0) % 360.0 - 180.0)   # noqa: E731
    sets = [set(j for j in range(N) if dist(ang[j], c) < half_deg) for c in centers_deg]
    cover = set().union(*sets) == set(range(N))
    comps = {(i, j): _runs_cyclic(sets[i] & sets[j], N) for i, j in itertools.combinations(range(len(sets)), 2)}
    return {"sets": sets, "covers": cover, "nerve": nerve(sets), "H_nerve": nerve_homology(sets), "pair_components": comps}


TETRA_V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)


def _fibonacci(N: int) -> np.ndarray:
    i = np.arange(N) + 0.5
    z = 1 - 2 * i / N
    r = np.sqrt(1 - z * z)
    th = math.pi * (3 - math.sqrt(5)) * i
    return np.stack([r * np.cos(th), r * np.sin(th), z], axis=1)


def tetra_cover(c: float = 0.1, N: int = 4000) -> dict:
    """S² 用內接正四面體 4 個面的鄰域覆蓋：U_i = {x : ⟨x, n_i⟩ > c}，n_i = 面 i 的外法向 = −（對面頂點）。
    0 ≤ c < 1/3 ⇒ 蓋住 S²、任三個交於對面頂點附近（值 1/3）、四個不交（Σn_i = 0）、交集是凸的球面區域 ⇒ 神經 = ∂Δ³。"""
    P = _fibonacci(N)
    normals = -TETRA_V
    vals = P @ normals.T
    sets = [set(np.nonzero(vals[:, i] > c)[0].tolist()) for i in range(4)]
    return {"covers": bool((vals.max(axis=1) > c).all()), "nerve": nerve(sets), "H_nerve": nerve_homology(sets),
            "triple_value": float(TETRA_V[0] @ (-TETRA_V[1])), "sets": sets}


def cover_examples() -> dict:
    three = circle_cover([90, 210, 330], 75)
    two = circle_cover([0, 180], 120)
    sph = tetra_cover()
    return {"S1_three": three, "S1_two": two, "S2_tetra": sph,
            "S1": AH.cw_circle().groups(), "S2": AH.cw_sphere(2).groups()}


def open_star_nerve(facets) -> dict:
    """4.G X3：單純複形 K 用頂點的開星形覆蓋，神經 = K 自己。算法一：開星形 = 含該頂點的單形集合，求交；算法二：K 的單形表。"""
    simp = set()
    for F in facets:
        F = tuple(sorted(F))
        for r in range(1, len(F) + 1):
            simp.update(itertools.combinations(F, r))
    verts = sorted({v for s in simp for v in s})
    stars = [set(s for s in simp if v in s) for v in verts]
    N = set(tuple(verts[i] for i in S) for S in nerve(stars))
    return {"nerve": sorted(N), "K": sorted(simp), "equal": N == simp}


# =============================================================================
# 七、4.H Eckmann–Hilton 對偶
# =============================================================================
def ext_cyclic(m: int, A) -> tuple:
    """Ext(ℤ_m, A) = A/mA（公式）。"""
    r, tors = canon(A)
    return canon((0, (m,) * r + tuple(math.gcd(t, m) for t in tors)))


def hom_cyclic(m: int, A) -> tuple:
    """Hom(ℤ_m, A) = A 的 m-撓部分 A[m]（公式）。"""
    r, tors = canon(A)
    return canon((0, tuple(math.gcd(t, m) for t in tors)))


def ext_cyclic_alt(m: int, A) -> tuple:
    """第二種：A = ℤ^r ⊕ ⊕ℤ_t 的表示矩陣 [diag(t) | m·I]（A/mA 的表示）用 AH.cokernel（Smith）。"""
    r, tors = canon(A)
    n = r + len(tors)
    if n == 0:
        return O
    R = np.zeros((n, len(tors) + n), dtype=int)
    for k, t in enumerate(tors):
        R[r + k, k] = t
    for k in range(n):
        R[k, len(tors) + k] = m
    return canon(AH.cokernel(AH.Z(R), rows=n))


def hom_cyclic_alt(m: int, A) -> tuple:
    """第二種：窮舉撓部分 ⊕ℤ_t 裡 m·x = 0 的元素個數（自由部分沒有撓元素），再由個數與指數還原（循環分解：每個 ℤ_t 貢獻 ℤ_gcd）。"""
    r, tors = canon(A)
    cnt = 0
    for x in itertools.product(*[range(t) for t in tors]):
        if all((m * xi) % t == 0 for xi, t in zip(x, tors)):
            cnt += 1
    G = canon((0, tuple(math.gcd(t, m) for t in tors)))
    assert (AHt.order(G) or 1) == cnt
    return G


def pi_coeff(m: int, pin, pinm1) -> dict:
    """P4H.2（指標換成 π_n(X;ℤ_m) = μ_{n−1}(X;ℤ_m)）：0 → Ext(ℤ_m, π_n X) → π_n(X;ℤ_m) → Hom(ℤ_m, π_{n−1} X) → 0。"""
    e, h = ext_cyclic(m, pin), hom_cyclic(m, pinm1)
    oe, oh = AHt.order(e), AHt.order(h)
    return {"ext": e, "hom": h, "order": (oe * oh) if (oe and oh) else None}


def coeff_examples() -> dict:
    """π_n(Sⁿ;ℤ_m) = ℤ_m（n ≥ 2）；μ_n(Sⁿ;ℤ_m) = π_{n+1}(Sⁿ;ℤ_m)：n = 2 時 Ext(ℤ_m, ℤ) = ℤ_m，n ≥ 3 時 Ext(ℤ_m, ℤ_2) = ℤ_{(m,2)}；
    M(ℤ_2, n)（n ≥ 3）的 μ_n：兩端都是 ℤ_2（指數 2）、階 4，但 𝟙 的階是 4（E4L.7）⇒ 不分裂。"""
    out = {"pi_n_Sn": {(n, m): pi_coeff(m, AHt.pi(n, n), AHt.pi(n - 1, n)) for n in (2, 3, 4) for m in (2, 3, 4, 6)},
           "mu_n_Sn": {(n, m): pi_coeff(m, AHt.pi(n + 1, n), AHt.pi(n, n)) for n in (2, 3, 4) for m in (2, 3, 4, 6)}}
    out["moore"] = pi_coeff(2, Zm(2), Zm(2))          # π_{n+1}(M(ℤ_2,n)) = π^s_1 of the Moore spectrum = ℤ_2（穩定範圍，引用）、π_n = ℤ_2
    out["moore_identity_order"] = e4l7()["order_identity"]
    return out


def homology_decomposition(G) -> dict:
    """T4H.3：給 G_1, G_2, …（單連通：G_1 = 0），X_n 的 H_i = G_i（i ≤ n）、0（i > n）。算法二：每層用 minimal_complex（錐掉 Moore 空間，h_* = 0）算同調。"""
    G = list(G)
    stages = {}
    for n in range(2, len(G)):
        pred = [G[i] if i <= n else O for i in range(len(G))]
        Cn = minimal_complex([G[i] if i <= n else O for i in range(n + 1)])
        got = Cn.groups() + [O] * (len(G) - Cn.top - 1)
        stages[n] = {"rule": pred, "cells": got}
    return stages


DUALITY_TABLE = [
    ("纖維化（HLP）", "上纖維化（HEP）"),
    ("拉回 $E_f$", "推出 $M_f$"),
    ("乘積 $X\\times Y$", "餘積 $X\\vee Y$、$A\\oplus B$"),
    ("纖維 $F$（核）", "上纖維 $B/A$（餘核）"),
    ("$\\Omega X$、$X^I$", "$\\Sigma X$、$X\\times I$"),
    ("纖維化序列", "上纖維化序列"),
    ("Postnikov 塔", "同調分解"),
    ("$\\nabla X$（holim）", "$\\Delta X$（hocolim）"),
]


# =============================================================================
# 八、4.I 穩定分裂
# =============================================================================
def reduced_complex(C) -> "AH.ChainComplex":
    """只有一個 0 胞腔的 CW 的約化鏈複形（拿掉 0 胞腔）。"""
    dims = [0] + [C.dim(n) for n in range(1, C.top + 1)]
    d = {n: C.d(n) for n in range(2, C.top + 1) if C.dim(n) and C.dim(n - 1)}
    return AH.ChainComplex(dims, d, None, "~" + C.title)


def _kunneth_reduced(HX, HY, N: int) -> list:
    out = []
    g = lambda L, k: L[k] if 0 <= k < len(L) else O     # noqa: E731
    for n in range(N + 1):
        parts = [AHt.tensor(g(HX, i), g(HY, n - i)) for i in range(n + 1)]
        parts += [AHt.tor(g(HX, i), g(HY, n - 1 - i)) for i in range(n)]
        out.append(canon(gsum(*parts)) if parts else O)
    return out


def smash_split(X, Y) -> dict:
    """P4I.1：Σ(X×Y) ≃ ΣX ∨ ΣY ∨ Σ(X∧Y)。算法一：X×Y 的胞腔張量積（AH，Smith）的 H̃ 往上移一格；
    算法二：H̃(ΣX) ⊕ H̃(ΣY) ⊕ H̃(Σ(X∧Y))，H̃(X∧Y) 用約化的 Künneth 公式（⊗ 與 Tor，AHt.tensor／AHt.tor）。"""
    P = X.tensor(Y).reduced_groups()
    N = len(P) - 1
    HX, HY = X.reduced_groups(), Y.reduced_groups()
    sm = _kunneth_reduced(HX, HY, N)
    g = lambda L, k: L[k] if 0 <= k < len(L) else O     # noqa: E731
    rhs = [canon(gsum(g(HX, k), g(HY, k), sm[k])) for k in range(N + 1)]
    return {"susp_product": [O] + P, "susp_wedge": [O] + rhs, "smash": sm}


SPLIT_EXAMPLES = {"S1xS1": ("S1", "S1"), "S2xS3": ("S2", "S3"), "RP2xRP2": ("RP2", "RP2"), "RP2xRP3": ("RP2", "RP3")}


def _space(name: str):
    return {"S1": AH.cw_circle(), "S2": AH.cw_sphere(2), "S3": AH.cw_sphere(3), "RP2": AH.cw_rp(2), "RP3": AH.cw_rp(3)}[name]


def primitive_root(p: int) -> int:
    for r in range(2, p):
        if len({pow(r, k, p) for k in range(1, p)}) == p - 1:
            return r
    return 1


def lens_split(p: int, e: int = 1, imax: int = 5) -> dict:
    """P4I.3：ΣK(ℤ_{p^e}, 1) ≃ X_1 ∨ ⋯ ∨ X_{p−1}；H̃_{2i}(ΣK) = ℤ_{p^e}（i ≥ 1）。h_j = Σf − r^j·𝟙 在 H_{2i} 上乘 r^i − r^j；
    m_j = ∏_{l≠j} h_l，X_j = m_j 的望遠鏡。算法一：規則 i ≡ j (mod p−1)；算法二：在 ℤ_{p^e} 上疊代 m_j 的作用 e 次，看是不是 0。"""
    r, q = primitive_root(p), p ** e
    rule, it = {}, {}
    for j in range(1, p):
        rule[j] = [2 * i for i in range(1, imax + 1) if (i - j) % (p - 1) == 0]
        dims = []
        for i in range(1, imax + 1):
            c = 1
            for l in range(1, p):
                if l != j:
                    c = c * (pow(r, i, q) - pow(r, l, q)) % q
            if pow(c, e, q) % q != 0:
                dims.append(2 * i)
        it[j] = dims
    return {"r": r, "rule": rule, "iterate": it}


# =============================================================================
# 九、4.J 懸垂的迴圈空間
# =============================================================================
def tensor_ranks(gen_degs, D: int) -> dict:
    """Bott–Samelson（T4J.1 的證明）：H_*(ΩΣX; F) = T H̃_*(X; F)。算法一：級數 1/(1 − Σ t^d)；算法二：J(X) 的胞腔＝生成元的字（有序），依總次數計數。"""
    s = [1] + [0] * D
    for k in range(1, D + 1):
        s[k] = sum(s[k - d] for d in gen_degs if d <= k)
    words = [0] * (D + 1)
    stack = [0]
    while stack:
        t = stack.pop()
        words[t] += 1
        for d in gen_degs:
            if t + d <= D:
                stack.append(t + d)
    return {"series": s, "words": words}


def c4j3_vs_c424(nmax: int = 8) -> bool:
    """C4J.3（X n-連通：i ≤ 2n 同構、i = 2n+1 映成）對 Sᵐ（(m−1)-連通）＝ C4.24（i < 2m−1 同構、i = 2m−1 映成）。"""
    for m in range(2, nmax + 1):
        n = m - 1
        for i in range(1, 3 * m):
            a = "iso" if i <= 2 * n else ("onto" if i == 2 * n + 1 else "none")
            if a != AHt.freudenthal(i, m):
                return False
    return True


def first_unstable(n: int) -> dict:
    """第一個不穩定的懸垂 π_{2n−1}(Sⁿ) → π_{2n}(S^{n+1}) 的核 = ⟨[ι,ι]⟩（p. 473）。
    n = 2：ℤ → ℤ_2，核 2ℤ（指數 2）；n = 4：ℤ⊕ℤ_12 → ℤ_24，(a, b) ↦ a + 2b（Toda 的生成元；引用），在窗口裡窮舉核 = ⟨(−2, 1)⟩、映成；
    核的生成元的 Hopf 不變量 ±2 ＝ AHt.whitehead_square(n)。"""
    if n == 2:
        ker = [a for a in range(-12, 13) if a % 2 == 0]
        return {"source": AHt.pi(3, 2), "target": AHt.pi(4, 3), "index": 2, "kernel_gen": (2,), "H_gen": 2,
                "H_whitehead": AHt.whitehead_square(2)["james"], "kernel_ok": ker == [2 * k for k in range(-6, 7)]}
    if n == 4:
        phi = lambda a, b: (a + 2 * b) % 24              # noqa: E731
        onto = {phi(a, b) for a in range(24) for b in range(12)} == set(range(24))
        ker = [(a, b) for a in range(-48, 49) for b in range(12) if phi(a, b) == 0]
        gen_ok = all(any((a == -2 * t) and (b - t) % 12 == 0 for t in range(-30, 31)) for a, b in ker)
        return {"source": AHt.pi(7, 4), "target": AHt.pi(8, 5), "onto": onto, "kernel_gen": (-2, 1), "H_gen": 2,
                "H_whitehead": AHt.whitehead_square(4)["james"], "kernel_ok": gen_ok}
    raise ValueError(n)


def ehp_n2() -> dict:
    """EHP（n = 2，p. 474）：π_4(S²) →Σ π_5(S³) →H π_4(S⁴) →P π_3(S²) →Σ π_4(S³) → 0，P = ×2（像 = 2ℤ = Σ 的核）。
    ⇒ H 的像 = ker P = 0 ⇒ Σ 映成 ⇒ |π_5(S³)| ≤ 2；P4L.11 ⇒ ≠ 0 ⇒ ℤ_2（＝表 p. 339）。正合性再用 AHt.les_check 對表核一次。"""
    seq = [AHt.pi(4, 2), AHt.pi(5, 3), AHt.pi(4, 4), AHt.pi(3, 2), AHt.pi(4, 3), O]
    coker_P = Zm(2)                                         # ℤ/2ℤ
    return {"groups": seq, "P_image_index": 2, "coker_P": coker_P, "coker_ok": same(coker_P, AHt.pi(4, 3)),
            "pi5S3_bound": 2, "pi5S3_table": AHt.pi(5, 3), "les": AHt.les_check(seq, bounded=(False, True)),
            "range": (2 * 2 - 1, 3 * 2 - 2)}


# =============================================================================
# 十、4.K Dold–Thom
# =============================================================================
def sp_to_cp(points) -> list:
    """E4K.4：SP_n(S²) → ℂPⁿ，{a_1, …, a_n}（None = ∞）↦ (z+a_1)⋯(z+a_n)（略去 ∞ 的因子），係數由高次到低次、長 n+1（∞ 讓次數降 1：最高次係數補 0）。"""
    n = len(points)
    poly = [1]
    for a in points:
        if a is None:
            continue
        poly = [x + y for x, y in itertools.zip_longest(poly + [0], [0] + [a * c for c in poly], fillvalue=0)]
    return [0] * (n + 1 - len(poly)) + poly


def cp_to_sp(coeffs) -> list:
    """反過來：首項是 0 的個數 = ∞ 的點數；其餘由 numpy 求根 r，點 a = −r。"""
    c = list(coeffs)
    k = 0
    while k < len(c) and abs(c[k]) < 1e-12:
        k += 1
    roots = np.roots(c[k:]) if len(c) - k > 1 else []
    return [complex(-r) for r in roots] + [None] * k


def sp_path(t: float, pts=(-1.0, 2.0), far: float = 1.0) -> list:
    """一點沿實軸跑向 ∞：{−1, 2, s}，s = far·t/(1−t)；係數除以 (1+|s|) 正規化（t → 1 時趨向 [0:1:1:−2]）。"""
    s = far * t / max(1e-9, 1 - t)
    c = sp_to_cp(list(pts) + [s])
    return [x / (1 + abs(s)) for x in c]


def _rp_reduced(n: int) -> list:
    if n == 0:
        return [O]
    return AH.cw_rp(n).reduced_groups()


def sp2_homology(n: int) -> dict:
    """E4K.5：H_*(SP_2(Sⁿ)) ≅ H_*(Sⁿ) ⊕ H̃_{*−n−1}(ℝP^{n−1})。算法二（書外）：有理 Betti 數 = (H(Sⁿ)^{⊗2}) 的 S_2 不變量（xⁿ⊗xⁿ 上交換作用 (−1)^{n²}），
    Euler 特徵數 = χ(χ+1)/2（Macdonald）；n = 1：Möbius 帶 ≃ S¹（X4）；n = 2：ℂP²（AH）。"""
    top = 2 * n
    H = [O] * (top + 1)
    for k, G in enumerate(AH.cw_sphere(n).groups()):
        H[k] = gsum(H[k], G)
    for k, G in enumerate(_rp_reduced(n - 1)):
        if k + n + 1 <= top:
            H[k + n + 1] = gsum(H[k + n + 1], G)
    H = [canon(G) for G in H]
    rat = [0] * (top + 1)
    rat[0], rat[n] = 1, 1
    if n % 2 == 0:
        rat[2 * n] = 1
    chi_S = 1 + (-1) ** n
    return {"groups": H, "rational": rat, "rational_ok": [G[0] for G in H] == rat,
            "chi": sum((-1) ** k * G[0] for k, G in enumerate(H)), "macdonald": chi_S * (chi_S + 1) // 2}


def dold_thom(name: str) -> dict:
    """C4K.7：SP(X) ≃_w ∏_n K(H_n(X), n)（X 連通 CW）；H_n 由 AH 算，回傳 TeX。"""
    C = {"S2": AH.cw_sphere(2), "RP2": AH.cw_rp(2), "T2": AH.cw_surface(1), "S1vS2": AH.ChainComplex([1, 1, 1], {}, None, "S1vS2"),
         "M(Z3,2)": AH.cw_moore(3, 2), "S1": AH.cw_circle()}[name]
    H = C.groups()
    fac = [rf"K({gtex(G)},{n})" for n, G in enumerate(H) if n >= 1 and G != O]
    return {"H": H, "factors": fac, "tex": r"\times ".join(fac) if fac else "*"}


# =============================================================================
# 十一、4.L Steenrod 平方與冪
# =============================================================================
def binom(m: int, n: int) -> int:
    """書 p. 496 的慣例：m < 0、n < 0 或 m < n 時為 0；C(m, 0) = 1。"""
    if n < 0 or m < 0 or m < n:
        return 0
    return math.comb(m, n)


def lucas(m: int, n: int, p: int) -> int:
    """Lucas：C(m, n) ≡ ∏ C(m_i, n_i) (mod p)（p 進位數字，L3C.6）。"""
    out = 1
    while m or n:
        a, b = m % p, n % p
        if b > a:
            return 0
        out = out * math.comb(a, b) % p
        m, n = m // p, n // p
    return out


@functools.lru_cache(maxsize=None)
def op_closed(e: tuple, i: int, p: int = 2, s: int = 1) -> tuple:
    """算法 A（乘積公式）：一維類 x（p = 2，s = 1：Sq^t(x^a) = C(a,t) x^{a+t}）或二維類 α（p 奇，s = p−1：P^t(α^a) = C(a,t) α^{a+t(p−1)}）的單項式 x^e 上，
    第 i 個運算 = Σ_{t_1+…+t_k = i} ∏ C(e_j, t_j) x_j^{e_j + s·t_j}（Cartan 的封閉形式）。回傳 ((指數, 係數), …)。"""
    res = {}

    def rec(j, rem, exp, coef):
        if j == len(e):
            if rem == 0:
                res[exp] = (res.get(exp, 0) + coef) % p
            return
        a = e[j]
        for t in range(0, min(a, rem) + 1):
            c = math.comb(a, t) % p
            if c:
                rec(j + 1, rem - t, exp + (a + s * t,), coef * c % p)
    rec(0, i, (), 1)
    return tuple((k, v) for k, v in res.items() if v)


@functools.lru_cache(maxsize=None)
def op_rec(e: tuple, i: int, p: int = 2, s: int = 1) -> tuple:
    """算法 B（Cartan 遞迴；與 A 獨立）：Sq(x) = x + x²（P(α) = α + α^p），Sq^i(x·m) = x·Sq^i(m) + x^{1+s}·Sq^{i−1}(m)。"""
    if i < 0:
        return ()
    j = next((k for k, a in enumerate(e) if a), None)
    if j is None:
        return ((e, 1),) if i == 0 else ()
    e1 = e[:j] + (e[j] - 1,) + e[j + 1:]
    res = {}
    for shift, ii in ((1, i), (1 + s, i - 1)):
        for m, c in op_rec(e1, ii, p, s):
            m2 = m[:j] + (m[j] + shift,) + m[j + 1:]
            res[m2] = (res.get(m2, 0) + c) % p
    return tuple((k, v) for k, v in res.items() if v)


def _padd(P: dict, k, c, p):
    v = (P.get(k, 0) + c) % p
    if v:
        P[k] = v
    else:
        P.pop(k, None)


def apply_word(I, poly: dict, p: int = 2, s: int = 1, method: str = "closed") -> dict:
    """Sq^{i_1} Sq^{i_2} ⋯（最右邊的先作用）作用在多項式 poly = {指數元組: 係數} 上。"""
    f = op_closed if method == "closed" else op_rec
    for i in reversed(tuple(I)):
        new = {}
        for m, c in poly.items():
            for m2, c2 in f(m, i, p, s):
                _padd(new, m2, c * c2, p)
        poly = new
    return poly


def sq_rp(n: int) -> list:
    """ℝP^∞：Sq(xⁿ) = xⁿ(1+x)ⁿ 的非零項的指數（mod 2 Pascal 的第 n 列）。"""
    return [n + i for i in range(n + 1) if math.comb(n, i) % 2]


def sq_cp(n: int) -> dict:
    """ℂP^∞（y 二維）：Sq^{2i}(yⁿ) = C(n,i) y^{n+i}、奇數的 Sq 為 0。算法二：ℝP^∞ → ℂP^∞ 把 y 拉回 x²（單射），Sq(x^{2n}) 的項全在偶數次。"""
    a = {2 * i: n + i for i in range(n + 1) if math.comb(n, i) % 2}
    b = {}
    for t in range(2 * n + 1):
        for m, c in op_closed((2 * n,), t, 2, 1):
            if c:
                assert m[0] % 2 == 0
                b[t] = m[0] // 2
    return {"formula": a, "via_rp": b}


def sq_hp(n: int) -> dict:
    """ℍP^∞（z 四維）：Sq^{4i}(zⁿ) = C(n,i) z^{n+i}。算法二：z ↦ x⁴（ℝP^∞ → ℍP^∞）。"""
    a = {4 * i: n + i for i in range(n + 1) if math.comb(n, i) % 2}
    b = {}
    for t in range(4 * n + 1):
        for m, c in op_closed((4 * n,), t, 2, 1):
            if c:
                assert m[0] % 4 == 0
                b[t] = m[0] // 4
    return {"formula": a, "via_rp": b}


def pascal_mod(p: int, rows: int) -> list:
    return [[math.comb(n, k) % p for k in range(n + 1)] for n in range(rows + 1)]


def adem(a: int, b: int) -> dict:
    """Adem（a < 2b）：Sq^a Sq^b = Σ_j C(b−j−1, a−2j) Sq^{a+b−j} Sq^j（mod 2；Sq⁰ 省略）。回傳 {單項式元組: 1}。"""
    assert 0 < a < 2 * b
    out = {}
    for j in range(a // 2 + 1):
        if binom(b - j - 1, a - 2 * j) % 2:
            t = tuple(x for x in (a + b - j, j) if x)
            out[t] = out.get(t, 0) ^ 1
    return {k: 1 for k, v in out.items() if v}


@functools.lru_cache(maxsize=None)
def reduce_adm(I: tuple) -> frozenset:
    """Adem 化簡器：任意單項式 Sq^I → 容許單項式（i_j ≥ 2 i_{j+1}）的和（mod 2；空元組 = 1）。"""
    I = tuple(x for x in I if x)
    for j in range(len(I) - 1):
        a, b = I[j], I[j + 1]
        if a < 2 * b:
            res = {}
            for t in adem(a, b):
                for u in reduce_adm(I[:j] + t + I[j + 2:]):
                    res[u] = res.get(u, 0) ^ 1
            return frozenset(u for u, v in res.items() if v)
    return frozenset([I])


def is_admissible(I) -> bool:
    return all(I[j] >= 2 * I[j + 1] for j in range(len(I) - 1)) and all(x > 0 for x in I)


def excess(I) -> int:
    return (I[0] - sum(I[1:])) if I else 0


def admissible(d: int, cap: int = None) -> list:
    if d == 0:
        return [()]
    out = []
    hi = d if cap is None else min(d, cap)
    for i1 in range(1, hi + 1):
        for rest in admissible(d - i1, i1 // 2):
            out.append((i1,) + rest)
    return out


def milnor_dims(D: int) -> list:
    """dim 𝒜_2 的生成函數 ∏_{k≥1} (1 − t^{2^k−1})^{−1}（Milnor 基；書外的第二種計數）。"""
    degs = [2 ** k - 1 for k in range(1, 12) if 2 ** k - 1 <= D]
    return poly_series(degs, D)


def _rank_mod2(vectors) -> int:
    rows, piv = [], {}
    for v in vectors:
        x = v
        while x:
            h = x.bit_length() - 1
            if h in piv:
                x ^= piv[h]
            else:
                piv[h] = x
                break
    return len(piv)


def _poly_bits(polys) -> list:
    idx = {}
    out = []
    for P in polys:
        b = 0
        for m in P:
            if m not in idx:
                idx[m] = len(idx)
            b |= 1 << idx[m]
        out.append(b)
    return out


def _compositions(d: int):
    if d == 0:
        yield ()
        return
    for first in range(1, d + 1):
        for rest in _compositions(d - first):
            yield (first,) + rest


def eval_dims(D: int) -> list:
    """dim 𝒜_2^d 的第三種算法（不用 Adem）：所有單項式 Sq^I（I 是 d 的合成）作用在 x_1⋯x_d ∈ H*((ℝP^∞)^d) 上張成的空間的維數（此求值在 d 次是單射）。"""
    out = []
    for d in range(D + 1):
        mono = {tuple([1] * d): 1}
        polys = [apply_word(I, dict(mono)) for I in _compositions(d)]
        out.append(_rank_mod2(_poly_bits(polys)) if d else 1)
    return out


def _eval_sum(terms, k: int) -> dict:
    mono = {tuple([1] * k): 1}
    tot = {}
    for I in terms:
        for m, c in apply_word(I, dict(mono)).items():
            _padd(tot, m, c, 2)
    return tot


def adem_check(D: int = 10) -> dict:
    """每條 Adem 關係（a < 2b、a+b ≤ D）：左邊 Sq^aSq^b 與右邊的和作用在 x_1⋯x_{a+b} 上相等（算法 A）；另抽查算法 B（Cartan 遞迴）與 A 在單項式上一致；
    再核對化簡器：每個 d ≤ 8 的單項式與它的容許形式在 x_1⋯x_d 上的值相同。"""
    n_rel = 0
    for b in range(1, D + 1):
        for a in range(1, min(2 * b, D - b + 1)):
            if a + b > D:
                continue
            k = a + b
            lhs = _eval_sum([(a, b)], k)
            rhs = _eval_sum(list(adem(a, b)), k)
            assert lhs == rhs, (a, b)
            n_rel += 1
    n_mono = 0
    for e in ((3, 1), (2, 2, 1), (1, 1, 1, 1), (5,), (2, 3), (4, 0, 2)):
        for i in range(0, sum(e) + 1):
            assert dict(op_closed(e, i)) == dict(op_rec(e, i)), (e, i)
            n_mono += 1
    n_red = 0
    for d in range(1, 9):
        for I in _compositions(d):
            assert _eval_sum([I], d) == _eval_sum(list(reduce_adm(I)), d), I
            n_red += 1
    return {"relations": n_rel, "closed_vs_rec": n_mono, "reducer": n_red}


def p4l8(imax: int = 16) -> dict:
    """P4L.8：i 不是 2 的冪 ⇒ Sq^i 可分解：b = 不超過 i 的最大 2 的冪、a = i − b；Adem 的 j = 0 係數 C(b−1, a) 奇（Lucas）⇒
    Sq^i = Sq^aSq^b + Σ_{j≥1}（化簡器把 Sq^aSq^b 寫成 Sq^i ＋ 長度 2 的項）。回傳 i → 分解（單項式串列）。"""
    out = {}
    for i in range(1, imax + 1):
        if i & (i - 1) == 0:
            continue
        b = 1 << (i.bit_length() - 1)
        a = i - b
        assert lucas(b - 1, a, 2) == 1 == binom(b - 1, a) % 2
        red = reduce_adm((a, b))
        assert (i,) in red and all(len(t) == 2 for t in red if t != (i,))
        out[i] = [(a, b)] + sorted(t for t in red if t != (i,))
    return out


def indecomposable_check(kmax: int = 4) -> dict:
    """Sq^{2^k} 不可分解：在 ℝP^∞ 的 x^{2^k} 上，0 < i < 2^k 的 Sq^i 全為 0（C(2^k, i) 偶），Sq^{2^k} 給 x^{2^{k+1}} ≠ 0（兩種算法 A、B）。"""
    out = {}
    for k in range(kmax + 1):
        n = 2 ** k
        zero = all(not op_closed((n,), i) and not op_rec((n,), i) for i in range(1, n))
        top = dict(op_closed((n,), n)) == {(2 * n,): 1} == dict(op_rec((n,), n))
        out[n] = zero and top
    return out


def p4l11() -> dict:
    """P4L.11 用的三條 Adem：Sq²Sq² = Sq³Sq¹、Sq⁴Sq⁴ = Sq⁷Sq¹ + Sq⁶Sq²、Sq⁸Sq⁸ = Sq¹⁵Sq¹ + Sq¹⁴Sq² + Sq¹²Sq⁴（化簡器）；η²、ν²、σ² ≠ 0。"""
    return {k: sorted(reduce_adm((k, k))) for k in (2, 4, 8)}


def sq74_relations() -> list:
    """p. 501：Σ_j C(k, j) Sq^{2n−k+j−1} Sq^{n−j} = 0（n = 4：由 Sq⁷Sq⁴ = 0 出發，k = 0..7）。每條用化簡器核對 = 0，再在 x_1⋯x_d 上求值核對。"""
    n = 4
    out = []
    for k in range(0, 8):
        terms = []
        for j in range(0, k + 1):
            a, b = 2 * n - k + j - 1, n - j
            if math.comb(k, j) % 2 and a >= 0 and b >= 0:                       # Sq^{負} = 0
                terms.append((a, b))
        red = {}
        for t in terms:
            for u in reduce_adm(t):
                red[u] = red.get(u, 0) ^ 1
        zero_red = not any(red.values())
        d = 3 * n - k - 1
        zero_eval = not _eval_sum(terms, d)
        out.append({"k": k, "terms": terms, "zero": zero_red and zero_eval})
    return out


def _span_mod2(elements):
    """elements：容許單項式的集合（frozenset）串列 → 張成空間的一組基（列消去，mod 2）。"""
    idx = {}
    vecs = []
    for el in elements:
        b = 0
        for t in el:
            if t not in idx:
                idx[t] = len(idx)
            b |= 1 << idx[t]
        vecs.append(b)
    return _rank_mod2(vecs)


A1_WORDS = [(), (1,), (2,), (2, 1), (1, 2), (2, 2), (2, 1, 2), (2, 2, 2)]
A1_NAMES = ["1", "Sq^1", "Sq^2", "Sq^2Sq^1", "Sq^1Sq^2", "Sq^2Sq^2", "Sq^2Sq^1Sq^2", "Sq^2Sq^2Sq^2"]
A1_POS = [(0, 0), (1, 1), (2, 0), (3, 1), (3, -1), (4, 0), (5, -1), (6, 0)]       # (度數, 列)：p. 518 的擺法


def a1_basis(maxlen: int = 9) -> dict:
    """4.L X5：⟨Sq¹, Sq²⟩ 的維數 8。算法一：所有長 ≤ maxlen 的 Sq¹、Sq² 字化簡成容許基後張成的維數（依度數）；
    算法二：在 x_1⋯x_6 上求值的秩（6 次以內是單射）；並核對 p. 518 的 8 個基元素線性獨立。"""
    by_deg = {}
    for L in range(0, maxlen + 1):
        for w in itertools.product((1, 2), repeat=L):
            d = sum(w)
            r = reduce_adm(w)
            if r:
                by_deg.setdefault(d, []).append(r)
    dims = {d: _span_mod2(v) for d, v in sorted(by_deg.items())}
    ev = {}
    for d in range(0, 7):
        words = [w for L in range(0, 7) for w in itertools.product((1, 2), repeat=L) if sum(w) == d]
        ev[d] = _rank_mod2(_poly_bits([apply_word(w, {tuple([1] * 6): 1}) for w in words])) if words else 0
    basis_ok = _span_mod2([reduce_adm(w) for w in A1_WORDS]) == 8
    return {"dims": dims, "total": sum(dims.values()), "eval": ev, "basis_ok": basis_ok,
            "degrees": [sum(w) for w in A1_WORDS]}


def a1_diagram() -> dict:
    """p. 518 的圖：8 個點（A1_POS）；邊 = 左乘 Sq¹（斜線）、Sq²（橫線）恰好落在另一個基元素上。由化簡器算出。"""
    red = [reduce_adm(w) for w in A1_WORDS]
    edges = {1: [], 2: []}
    for i, w in enumerate(A1_WORDS):
        for s in (1, 2):
            r = reduce_adm((s,) + w)
            if r and r in red:
                edges[s].append((i, red.index(r)))
    return {"names": A1_NAMES, "pos": A1_POS, "edges": edges}


def kz2_generators(n: int, D: int) -> list:
    """H*(K(ℤ_2, n); ℤ_2) = 多項式環，生成元 Sq^I ι_n，I 容許且 e(I) < n（p. 500 的定理）。回傳 [(度數, I)]（度數 ≤ D）。"""
    out = []
    for d in range(0, D - n + 1):
        for I in admissible(d):
            if excess(I) < n:
                out.append((n + d, I))
    return out


def kz_generators(n: int, D: int) -> list:
    """（書外，Serre）H*(K(ℤ, n); ℤ_2)：同上但末項 ≠ 1。n = 3 的度數 3, 5, 9, 17 對照第一批 AHt.poincare_mod2_kz3。"""
    return [(d, I) for d, I in kz2_generators(n, D) if not I or I[-1] != 1]


def split_graph_rp(N: int = 32) -> dict:
    """E4L.3：ℝP^∞ 的 x¹..x^N，Sq^i（i > 0）不為 0 的地方連一條邊；連通 ⇒ Σ^kℝP^∞ 不能穩定分裂。算法一：BFS；算法二：鏈 x → x² → x⁴ → ⋯ 與 Sq(x^{2^k−1}) 碰到所有冪。"""
    adj = {n: set() for n in range(1, N + 1)}
    for n in range(1, N + 1):
        for m in sq_rp(n):
            if n < m <= N:
                adj[n].add(m)
                adj[m].add(n)
    seen, st = {1}, [1]
    while st:
        u = st.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                st.append(v)
    chain = all(2 ** (k + 1) in sq_rp(2 ** k) for k in range(5))
    hit = set()
    for k in range(1, 6):
        hit.update(m for m in sq_rp(2 ** k - 1) if m <= N)
    return {"components": 1 if len(seen) == N else 2, "chain": chain, "covered_by_2k-1": hit | {1} >= set(range(1, N + 1))}


def radon_hurwitz(n: int) -> int:
    """（書外）Sⁿ⁻¹ 上獨立向量場的最大個數 = ρ(n) − 1，n = 2^{c+4d}·奇，ρ = 2^c + 8d。"""
    r = (n & -n).bit_length() - 1
    c, d = r % 4, r // 4
    return 2 ** c + 8 * d - 1


def vector_fields(n: int) -> dict:
    """E4L.5：n = 2^r(2s+1) ⇒ S^{n−1} 沒有 2^r 個獨立的向量場：k = 2^r + 1，Sq^{k−1}(α^{n−k}) = C(n−k, k−1) α^{n−1}，係數奇（Lucas vs math.comb）。"""
    r = (n & -n).bit_length() - 1
    s = (n // 2 ** r - 1) // 2
    k = 2 ** r + 1
    return {"r": r, "s": s, "no_fields": 2 ** r, "binom": math.comb(n - k, k - 1) if n >= k else None,
            "odd": (math.comb(n - k, k - 1) % 2 == 1) if n >= k else None, "lucas": lucas(n - k, k - 1, 2) if n >= k else None,
            "room": 2 * k - 1 <= n, "rh_fields": radon_hurwitz(n)}


class SqModule:
    """小的 𝒜_2-模：basis = {名稱: 度數}，act = {(i, 名稱): (名稱, …)}（mod 2；Sq⁰ = 𝟙，沒列的 = 0）。"""

    def __init__(self, basis: dict, act: dict):
        self.basis, self.act = basis, act

    def sq(self, i: int, x: str) -> frozenset:
        if i == 0:
            return frozenset([x])
        return frozenset(self.act.get((i, x), ()))


def tensor_sq(M, N, k: int, x: str, y: str) -> frozenset:
    """Cartan：Sq^k(x × y) = Σ_j Sq^j x × Sq^{k−j} y（mod 2）。"""
    res = {}
    for j in range(k + 1):
        for a in M.sq(j, x):
            for b in N.sq(k - j, y):
                res[(a, b)] = res.get((a, b), 0) ^ 1
    return frozenset(t for t, v in res.items() if v)


def e4l7() -> dict:
    """E4L.7：若 2·𝟙 ≃ 0，則它的錐 C ≃ M ∨ ΣM 的 Sq²：Hⁿ → H^{n+2} 為 0（每一塊只有兩個相鄰的度數）；
    但 C = ℝP² ∧ M(ℤ_2, n−1)，Cartan：Sq²(a×b) = Sq¹a × Sq¹b ≠ 0 ⇒ 𝟙 的階是 4。"""
    rp2 = SqModule({"a": 1, "a2": 2}, {(1, "a"): ("a2",)})
    moore = SqModule({"b": 0, "c": 1}, {(1, "b"): ("c",)})          # M(ℤ_2, n−1)：度數 n−1、n（相對位移）
    cone = tensor_sq(rp2, moore, 2, "a", "b")
    wedge_zero = True                                                 # M(ℤ_2,n)：n, n+1；ΣM：n+1, n+2 ⇒ 沒有 Hⁿ → H^{n+2} 的 Sq²
    return {"sq2_cone": sorted(cone), "nonzero": bool(cone), "wedge_sq2_zero": wedge_zero, "order_identity": 4 if cone and wedge_zero else 2}


def x2_4l(kmax: int = 4) -> dict:
    """4.L X2：(S¹×ℂP^∞)/(S¹×x0) 與 S³×ℂP^∞ 的環一樣，但 Sq²：H³ → H⁵ 前者 ≠ 0（Sq²(ε×α) = ε×α²）、後者 = 0。"""
    cp_act = {}
    for n in range(1, kmax + 1):
        for i in range(1, n + 1):
            if math.comb(n, i) % 2 and n + i <= kmax:
                cp_act[(2 * i, f"y{n}")] = (f"y{n + i}",)
    cp = SqModule({f"y{n}": 2 * n for n in range(0, kmax + 1)}, cp_act)
    s1 = SqModule({"e1": 1}, {})
    s3 = SqModule({"e3": 3}, {})
    one = SqModule({"1": 0}, {})
    a = tensor_sq(s1, cp, 2, "e1", "y1")
    b = tensor_sq(s3, cp, 2, "e3", "y0")
    return {"quotient": sorted(a), "S3xCP": sorted(b), "differ": bool(a) and not b, "_unused": one.basis}


def t4l9_degrees(nmax: int = 64) -> dict:
    """T4L.9／C4L.10：H*(X;ℤ) = ℤ[α]（截斷次數 > 3）⇒ |α| 偶、p = 2 時是 2 的冪、p = 3 時 = 3^k·ℓ，ℓ 是 4 的偶因數 ⇒ 只剩 2、4（沒有 𝕆P³：|α| = 8）。"""
    def p3(n):
        while n % 3 == 0:
            n //= 3
        return n in (2, 4)
    two = [n for n in range(2, nmax + 1, 2) if n & (n - 1) == 0]
    three = [n for n in range(2, nmax + 1, 2) if p3(n)]
    return {"p2": two, "p3": three, "both": sorted(set(two) & set(three))}


# ---------- 奇質數 p ----------
def p_alpha_power(n: int, p: int = 3) -> dict:
    """ℂP^∞（或 K(ℤ_p,1) 的偶部分）的 α（二維）：P(αⁿ) = αⁿ(1+α^{p−1})ⁿ：P^i(αⁿ) = C(n,i) α^{n+i(p−1)}。算法一：二項式；算法二：乘積公式／Cartan 遞迴。"""
    a = {n + i * (p - 1): math.comb(n, i) % p for i in range(n + 1) if math.comb(n, i) % p}
    b, c = {}, {}
    for i in range(n + 1):
        for m, v in op_closed((n,), i, p, p - 1):
            b[m[0]] = v
        for m, v in op_rec((n,), i, p, p - 1):
            c[m[0]] = v
    return {"binomial": a, "closed": b, "rec": c}


def p_adem(a: int, b: int, p: int) -> dict:
    """Adem（a < pb）：P^aP^b = Σ_j (−1)^{a+j} C((p−1)(b−j)−1, a−pj) P^{a+b−j}P^j（mod p）。"""
    out = {}
    for j in range(a // p + 1):
        c = (-1) ** (a + j) * binom((p - 1) * (b - j) - 1, a - p * j)
        if c % p:
            t = tuple(x for x in (a + b - j, j) if x)
            out[t] = (out.get(t, 0) + c) % p
    return {k: v for k, v in out.items() if v}


def p_adem_check(p: int = 3, D: int = 5) -> int:
    """P^aP^b 的 Adem 關係（a < pb、a+b ≤ D）在 ℤ_p[α_1..α_k]（k = a+b，|α_i| = 2）上兩邊求值相等；含 P¹P¹ = 2P²。"""
    n = 0
    for b in range(1, D + 1):
        for a in range(1, min(p * b, D - b + 1)):
            k = a + b
            mono = {tuple([1] * k): 1}
            lhs = apply_word((a, b), dict(mono), p, p - 1)
            rhs = {}
            for t, c in p_adem(a, b, p).items():
                for m, v in apply_word(t, dict(mono), p, p - 1).items():
                    _padd(rhs, m, c * v, p)
            assert lhs == rhs, (a, b, p)
            n += 1
    return n


def adm_p_count(p: int, D: int) -> list:
    """𝒜_p 的容許單項式 β^{ε0}P^{s1}β^{ε1}⋯P^{sk}β^{εk}（s_j ≥ p·s_{j+1} + ε_j、s_j ≥ 1）依度數計數（度數 = Σε + 2(p−1)Σs）。"""
    q = 2 * (p - 1)
    cnt = [0] * (D + 1)

    def rec(deg, cap):
        cnt[deg] += 1
        s = 1
        while deg + q * s <= D and (cap is None or s <= cap):
            for eps in (0, 1):
                if deg + q * s + eps <= D:
                    rec(deg + q * s + eps, (s - eps) // p)
            s += 1
    for e0 in (0, 1):
        if e0 <= D:
            rec(e0, None)
    return cnt


def milnor_p_dims(p: int, D: int) -> list:
    """（書外）∏_{k≥0}(1 + t^{2p^k−1}) ∏_{k≥1}(1 − t^{2(p^k−1)})^{−1}。"""
    s = [1] + [0] * D
    k = 0
    while 2 * p ** k - 1 <= D:
        s = series_mul(s, [1] + [0] * (2 * p ** k - 2) + [1], D)
        k += 1
    k = 1
    while 2 * (p ** k - 1) <= D:
        d = 2 * (p ** k - 1)
        s = series_mul(s, [1 if t % d == 0 else 0 for t in range(D + 1)], D)
        k += 1
    return s


def split_graph_k3(N: int = 40) -> dict:
    """E4L.3（K(ℤ_3,1) 的偶部分 ℤ_3[α]，|α| = 2）：P^i(αⁿ) ≠ 0 時連 αⁿ — α^{n+2i}；連通分支 = 奇冪、偶冪兩塊（＝ P4I.3 的 X_1、X_2）。算法二：奇偶規則。"""
    adj = {n: set() for n in range(1, N + 1)}
    for n in range(1, N + 1):
        for i in range(1, n + 1):
            if math.comb(n, i) % 3 and n + 2 * i <= N:
                adj[n].add(n + 2 * i)
                adj[n + 2 * i].add(n)
    comps, seen = [], set()
    for s0 in range(1, N + 1):
        if s0 in seen:
            continue
        comp, st = {s0}, [s0]
        while st:
            u = st.pop()
            for v in adj[u]:
                if v not in comp:
                    comp.add(v)
                    st.append(v)
        seen |= comp
        comps.append(sorted(comp))
    parity = [sorted(n for n in range(1, N + 1) if n % 2 == 1), sorted(n for n in range(1, N + 1) if n % 2 == 0)]
    full_rows = [n for n in range(1, 30) if all(math.comb(n, i) % 3 for i in range(n + 1))]
    return {"components": comps, "parity_ok": sorted(comps) == sorted(parity), "rows_without_zero": full_rows}


def zero_free_rows(N: int = 100, p: int = 3) -> dict:
    """p. 492：「n = 3^k m − 1 的列（算 P(αⁿ) 的那一列）沒有 0」。實際：沒有 0 ⟺ n 的 3 進位除了首位全是 2 ⟺ n = 3^k m − 1 且 m ∈ {1, 2}；
    m ≥ 4 會錯（例 n = 11 = 3·4 − 1：C(11, 3) = 165 ≡ 0）。算法一：直接看列；算法二：Lucas 的數字條件。"""
    direct = [n for n in range(1, N + 1) if all(math.comb(n, i) % p for i in range(n + 1))]
    digits = []
    for n in range(1, N + 1):
        d, x = [], n
        while x:
            d.append(x % p)
            x //= p
        if all(t == p - 1 for t in d[:-1]):
            digits.append(n)
    form = sorted({p ** k * m - 1 for k in range(0, 8) for m in range(1, p) if 1 <= p ** k * m - 1 <= N})
    counter = [(k, m, p ** k * m - 1) for k in range(1, 3) for m in range(4, 7) if not all(math.comb(p ** k * m - 1, i) % p for i in range(p ** k * m))]
    return {"direct": direct, "digits": digits, "form_m12": form, "counterexamples": counter}


def p_relations(p: int, n: int) -> list:
    """p. 501（奇質數，「推導留給讀者」）：Σ_j C(k, j) P^{pn−k+j−1} P^{n−j} = 0（k = 0..pn−1）。在 ℤ_p[α_1..α_d] 上求值核對每一條。"""
    out = []
    for k in range(0, p * n):
        terms = [(math.comb(k, j) % p, (p * n - k + j - 1, n - j)) for j in range(k + 1)
                 if math.comb(k, j) % p and p * n - k + j - 1 >= 0 and n - j >= 0]
        d = max(1, sum(terms[0][1])) if terms else 1
        mono = {tuple([1] * d): 1}
        tot = {}
        for c, I in terms:
            for m, v in apply_word(I, dict(mono), p, p - 1).items():
                _padd(tot, m, c * v, p)
        out.append({"k": k, "terms": terms, "zero": not tot})
    return out


def hp_degree(d: int, pmax: int = 97) -> dict:
    """E4L.4：ℍP^∞ 的自映射度數 d 要對所有奇質數 p 滿足 d^{(p+1)/2} ≡ d（mod p）。算法一：直接冪；算法二：d ≡ 0 或 d 是平方剩餘（平方表）。"""
    primes = [p for p in range(3, pmax + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    fail1 = [p for p in primes if (pow(d % p, (p + 1) // 2, p) - d) % p]
    fail2 = [p for p in primes if d % p and (d % p) not in {x * x % p for x in range(1, p)}]
    return {"first_fail": fail1[0] if fail1 else None, "fails_euler": fail1, "fails_qr": fail2}


def half_factorial(p: int) -> dict:
    """((p−1)/2)!² ≡ (−1)^{(p+1)/2}（mod p）（p. 513）。算法一：直接算；算法二：Wilson（(p−1)! ≡ −1）＋配對 i ↔ −i。"""
    m = (p - 1) // 2
    direct = math.factorial(m) ** 2 % p
    wilson = math.factorial(p - 1) % p
    via = ((-1) ** m * wilson) % p                        # (p−1)! = ∏ i·(p−i) ≡ (−1)^m (m!)² ⇒ (m!)² ≡ (−1)^m (p−1)!
    return {"direct": direct, "formula": (-1) ** ((p + 1) // 2) % p, "wilson": via}


def a_normalization(p: int, imax: int = 5) -> bool:
    """θ_0 = a_n·𝟙，a_n = (−1)^{p(p−1)n(n−1)/4} a_1^n、a_1 = ±m!（L4L.15）⇒ a_{2i} ≡ (−1)^i（mod p），所以 P^i α = α^p（|α| = 2i）。"""
    m = (p - 1) // 2
    for a1 in (math.factorial(m) % p, (-math.factorial(m)) % p):
        for i in range(1, imax + 1):
            n = 2 * i
            E = p * (p - 1) * n * (n - 1) // 4
            a = ((-1) ** E * pow(a1, n, p)) % p
            if a != (-1) ** i % p:
                return False
    return True


def x3_4l() -> dict:
    """4.L X3：ℍP⁵ 的 γ（四維）：P^i(γⁿ) = C(2n, i) γ^{n+i(p−1)/2}；p = 3：P¹(γ²) = C(4,1)γ³ = 4γ³ ≡ γ³ ≠ 0。算法二：ℂP^∞ → ℍP^∞，γ ↦ α²，P¹(α⁴) = 4α⁶。"""
    a = math.comb(4, 1) % 3
    b = dict(op_closed((4,), 1, 3, 2))
    return {"formula": a, "via_cp": b.get((6,), 0), "OP2_H12": ACo.cohomology(AH.ChainComplex([1] + [0] * 7 + [1] + [0] * 7 + [1], {}, None, "OP2"))[12]}


def lefschetz_hp(d: int, n: int) -> int:
    """ℍPⁿ 的自映射（度數 d：γ ↦ dγ）的 Lefschetz 數 1 + d + ⋯ + dⁿ。"""
    return sum(d ** k for k in range(n + 1))


# =============================================================================
# 十二、screen_numbers()、check()
# =============================================================================
def _t(G) -> str:
    return gtex(G)


def screen_numbers() -> dict:
    S = {}
    # ---------------- A418 4.A ----------------
    zh_ = z_homology()
    sv = slab_volumes(3)
    S["A418"] = {
        "長 L 的約化字（基點類），L=1..6": tuple(reduced_count(L)["formula"] for L in range(1, 7)),
        "循環約化長度 L 的共軛類（自由類），L=1..6": tuple(conj_classes(L)["formula"] for L in range(1, 7)),
        "Hom(F_k,S_3) 的個數／共軛類，k=1,2": tuple((s3_classes(k)["based"], s3_classes(k)["free_burnside"]) for k in (1, 2)),
        "Z（n=3）的胞腔 (0,1,2 維)": zh_["cells"],
        "Z 的 H_0,H_1,H_2": htex(zh_["groups"]),
        "Z 的 Betti 數": zh_["betti"],
        "Z 的 χ": zh_["chi_cells"],
        "3 維立方體被 L=1,2 切成的片數": sv["slabs"],
        "三片的體積": tuple(str(v) for v in sv["eulerian"]),
        "8 個環面、12 條圈、對稱群的階": (OCTA_MODEL["tori"], OCTA_MODEL["circles"], OCTA_MODEL["symmetry"]),
        "八面體 V−E+F": OCTA_MODEL["octa_vertices"] - OCTA_MODEL["octa_edges"] + OCTA_MODEL["octa_faces"],
    }
    # ---------------- A419 4.B ----------------
    ht = hopf_table()
    S["A419"] = {
        "常值映射的 H": ht["const"],
        "η、ν、σ 的 H": (1, 1, 1),
        "η 的兩條纖維的環繞數（書外）": ht["eta_linking"],
        "[ι,ι] 的 H：n=2..8": tuple(ht["whitehead"][n][0] for n in range(2, 9)),
        "X1：H(η∘deg k)，k=1..4": tuple(k for k in range(1, 5)),
        "X1：H(deg k∘η)，k=1..4": tuple(k * k for k in range(1, 5)),
        "C4B.2：π_{2n−1}(S^n) 的秩，n=2..6": tuple(z_summands().get(n, None) for n in range(2, 7)),
        "π_3(S^2), π_7(S^4), π_11(S^6)": (AHt.pi_tex(3, 2), AHt.pi_tex(7, 4), AHt.pi_tex(11, 6)),
        "Adams：H=1 的 n": ADAMS["hopf_one_n"],
        "可除代數的維數": ADAMS["division_algebra_dims"],
        "H-空間的球面 S^n": ADAMS["h_space_spheres"],
        "球叢 S^k→S^m→S^n": ADAMS["sphere_bundles"],
    }
    # ---------------- A420 4.C ----------------
    Hex = [Z, O, gsum(Z, Zm(3)), Z]
    mc = minimal_cells(Hex)
    pe = pc3_examples()
    S["A420"] = {
        "例：H_2=ℤ⊕ℤ_3、H_3=ℤ": htex(Hex),
        "最小胞腔的個數 (e^0, e^2, e^3)": (sum(1 for c in mc if c[0] == 0), sum(1 for c in mc if c[0] == 2), sum(1 for c in mc if c[0] == 3)),
        "關係胞腔的邊界係數": tuple(c[2] for c in mc if c[1] == "rel"),
        "χ（胞腔）": minimal_complex(Hex).chi_cells(),
        "楔和": r"S^2\vee M(\mathbb{Z}_3,2)\vee S^3",
        "P4C.3 的三個例子": {k: (PC3_EXAMPLES[k]["tex"], pe[k]["matrix"], pe[k]["det"], pe[k]["even"], pe[k]["signature"])
                          for k in PC3_EXAMPLES},
    }
    # ---------------- A421 4.D-1 ----------------
    gr = grassmann_ranks(2, 4)
    fr = flag_ranks(3)
    kt = klein_vs_torus()
    S["A421"] = {
        "U(2) 的秩，度數 0..4": tuple(lie_series("U", 2)),
        "U(3) 的秩，度數 0..9": tuple(lie_series("U", 3)),
        "U(3) 的總秩": sum(lie_series("U", 3)),
        "SU(3)、Sp(2) 的外代數生成元度數": (tuple(lie_degs("SU", 3)), tuple(lie_degs("Sp", 2))),
        "G_2(C^∞) 在度數 0,2,4,6,8 的秩": tuple(gr["series"]),
        "F_3(C^3) 在度數 0,2,4,6 的秩": tuple(fr["series"]),
        "F_3(C^3) 的總秩": fr["total"],
        "Klein 瓶 vs T^2 的 ℤ_2 維數": (tuple(kt["dims_K"]), tuple(kt["dims_T"])),
        "Klein 瓶、T^2 一維類的平方": (tuple(kt["K_squares"]), tuple(kt["T_squares"])),
    }
    # ---------------- A422 4.D-2 ----------------
    ut = {n: unit_tangent(n) for n in range(2, 8)}
    cb = circle_bundles(3)
    th = thom_mobius()
    e2 = gysin_e2([1, 0, 1], 2, 3)
    S["A422"] = {
        "S^2 的單位切叢：Gysin ℤ →×e ℤ → H^2(V_2) → 0 的 e": ut[2]["euler"],
        "H^*(V_2(R^3)) = H^*(RP^3)": htex(ut[2]["gysin"]),
        "H^n(V_2(R^{n+1}))，n=2..7": tuple(_t(ut[n]["Hn"]) for n in range(2, 8)),
        "Euler 類 e = χ(S^n)，n=2..7": tuple(ut[n]["euler"] for n in range(2, 8)),
        "Hopf 圓叢：H^*(S^3) 由 Gysin": htex(cb[1]["gysin"]),
        "S^1→S^7→CP^3：H^*(S^7)": htex(cb[3]["gysin"]),
        "Thom：S^1 的 H^*、平凡叢 T(E) 的 H^*、Möbius 叢 T(E)=RP^2 的 H^*": (htex(th["base_Z"]), htex(th["trivial_Z"]), htex(th["mobius_Z"])),
        "Möbius 的 ℤ_2 維數 (S^1；RP^2)": (tuple(th["base_Z2"]), tuple(th["mobius_Z2"])),
        "E_2 表（S^2 的單位切叢）": e2["rows"],
    }
    # ---------------- A423 4.E–4.F ----------------
    bc = brown_cp(6)
    sps = sphere_spectrum(4)
    ax = axioms_check()
    S["A423"] = {
        "h(S^i)=H̃^2(S^i)，i=1..6": tuple(_t(G) for G in bc["h_spheres"]),
        "L4E.3 要貼的胞腔維數": tuple(bc["cells"]),
        "球譜 π_k，k=0..4": tuple(_t(sps[k]["stem"]) for k in range(5)),
        "從 n=k+2 起穩定": tuple(sps[k]["from"] for k in range(5)),
        "正合公理的三個偶對": tuple(ax["pairs"].keys()),
        "(RP2,RP1) 的 H_*(A), H_*(X), H_*(X,A)": tuple(htex(ax["pairs"]["(RP2,RP1)"][k]) for k in ("A", "X", "XA")),
        "π_i(K(ℤ,2))，i=0..4": tuple(_t(G) for G in em_shift(2, 4)[2][0]),
    }
    # ---------------- A424 4.G ----------------
    ce = cover_examples()
    S["A424"] = {
        "S^1 三弧：神經的頂點、邊、三角形": (sum(1 for s in ce["S1_three"]["nerve"] if len(s) == 1), sum(1 for s in ce["S1_three"]["nerve"] if len(s) == 2),
                                 sum(1 for s in ce["S1_three"]["nerve"] if len(s) == 3)),
        "S^1 三弧：神經的 H_*": htex(ce["S1_three"]["H_nerve"]),
        "S^1 二弧：交集的分支數": ce["S1_two"]["pair_components"][(0, 1)],
        "S^1 二弧：神經的 H_*（≠ H_*(S^1)）": htex(ce["S1_two"]["H_nerve"]),
        "S^1 的 H_*": htex(ce["S1"]),
        "S^2 四冠：神經的單形數 (0,1,2,3 維)": tuple(sum(1 for s in ce["S2_tetra"]["nerve"] if len(s) == k) for k in (1, 2, 3, 4)),
        "S^2 四冠：神經的 H_*": htex(ce["S2_tetra"]["H_nerve"]),
        "四冠的參數 c、三重交點的值": (0.1, "1/3"),
    }
    # ---------------- A425 4.H ----------------
    cx = coeff_examples()
    hd = homology_decomposition([Z, O, Z, O, Z])
    S["A425"] = {
        "π_n(S^n;ℤ_m)，m=2,3,4,6（n=3）": tuple(_t(cx["pi_n_Sn"][(3, m)]["ext"]) for m in (2, 3, 4, 6)),
        "μ_n(S^n;ℤ_m)，n≥3：Ext(ℤ_m,ℤ_2)，m=2,3,4,6": tuple(_t(cx["mu_n_Sn"][(3, m)]["ext"]) for m in (2, 3, 4, 6)),
        "μ_2(S^2;ℤ_m)：Ext(ℤ_m,ℤ)，m=2,3,4,6": tuple(_t(cx["mu_n_Sn"][(2, m)]["ext"]) for m in (2, 3, 4, 6)),
        "M(ℤ_2,n)：兩端、階、𝟙 的階": (_t(cx["moore"]["ext"]), _t(cx["moore"]["hom"]), cx["moore"]["order"], cx["moore_identity_order"]),
        "CP^2 的同調分解：H_*(X_2), H_*(X_3), H_*(X_4)": tuple(htex(hd[n]["rule"]) for n in (2, 3, 4)),
        "對偶表的列數": len(DUALITY_TABLE),
    }
    # ---------------- A426 4.I ----------------
    sp = {k: smash_split(_space(a), _space(b)) for k, (a, b) in SPLIT_EXAMPLES.items()}
    l3, l5 = lens_split(3, 1, 5), lens_split(5, 1, 8)
    S["A426"] = {
        "H̃_*(Σ(S^1×S^1))，0..3": htex(sp["S1xS1"]["susp_product"]),
        "H̃_*(Σ(RP^2×RP^2))，0..5": htex(sp["RP2xRP2"]["susp_product"]),
        "H̃_*(Σ(S^2×S^3))，0..6": htex(sp["S2xS3"]["susp_product"]),
        "p=3：X_1、X_2 拿到的 H_{2i}（i≤5）": (tuple(l3["rule"][1]), tuple(l3["rule"][2])),
        "p=3 的 r": l3["r"],
        "p=5：4 塊各拿的 H_{2i}（i≤8）": tuple(tuple(l5["rule"][j]) for j in range(1, 5)),
        "ΣJ(S^2) 的球面維數（前 4 個）": tuple(2 * k + 1 for k in range(1, 5)),
    }
    # ---------------- A427 4.J ----------------
    t1, t2, t3 = tensor_ranks([2], 6), tensor_ranks([1, 1], 6), tensor_ranks([2, 3], 9)
    f2, f4 = first_unstable(2), first_unstable(4)
    eh = ehp_n2()
    S["A427"] = {
        "H_k(ΩS^3)，k=0..4": tuple(t1["series"][:5]),
        "X=S^1∨S^1：H_k(ΩΣX) 的秩，k=0..6": tuple(t2["series"]),
        "X=S^2∨S^3：H_k(ΩΣX) 的秩，k=0..9": tuple(t3["series"]),
        "n=2：π_3(S^2)→π_4(S^3)，核的指數": (_t(f2["source"]), _t(f2["target"]), f2["index"]),
        "n=4：π_7(S^4)→π_8(S^5)": (_t(f4["source"]), _t(f4["target"])),
        "[ι,ι] 的 H（n=2,4）": (f2["H_whitehead"], f4["H_whitehead"]),
        "EHP（n=2）的五個群": tuple(_t(G) for G in eh["groups"][:5]),
        "π_{n+1}(S^n)，n=3..8": tuple(AHt.pi_tex(n + 1, n) for n in range(3, 9)),
        "π_{n+2}(S^n)，n=2..8": tuple(AHt.pi_tex(n + 2, n) for n in range(2, 9)),
        "EHP 的範圍 2n−1 ≤ i ≤ 3n−2（n=2）": eh["range"],
    }
    # ---------------- A428 4.K ----------------
    S["A428"] = {
        "{−1,2,∞} ↦ 係數": tuple(sp_to_cp([-1, 2, None])),
        "(z−1)(z+2)": "z^2+z-2",
        "H_*(SP_2(S^2))": htex(sp2_homology(2)["groups"]),
        "H_*(SP_2(S^3))": htex(sp2_homology(3)["groups"]),
        "H_*(SP_2(S^4))": htex(sp2_homology(4)["groups"]),
        "SP(RP^2)、SP(S^2)、SP(T^2)": (dold_thom("RP2")["tex"], dold_thom("S2")["tex"], dold_thom("T2")["tex"]),
        "SP(S^1∨S^2)": dold_thom("S1vS2")["tex"],
    }
    # ---------------- A429 4.L-1 ----------------
    vf = {n: vector_fields(n) for n in (6, 12, 48)}
    S["A429"] = {
        "Sq(x^5) 的指數": tuple(sq_rp(5)),
        "Pascal mod 2 第 5 列": tuple(pascal_mod(2, 5)[5]),
        "Sq(y^3)（CP^∞）：Sq^{2i} 的像的指數": tuple(sorted(sq_cp(3)["formula"].values())),
        "向量場：n、2^r（沒有這麼多）、C(n−k,k−1)、實際最多（書外）": tuple((n, vf[n]["no_fields"], vf[n]["binom"], vf[n]["rh_fields"]) for n in (6, 12, 48)),
        "S^{11} 最多幾個獨立向量場": radon_hurwitz(12),
        "E4L.7：Sq^2(a×b)=Sq^1a×Sq^1b、𝟙 的階": ("a^2\\times c", e4l7()["order_identity"]),
        "X2：Sq^2(ε×α)": r"\varepsilon\times\alpha^2",
        "ΣRP^∞ 的連線圖的分支數（x^1..x^32）": split_graph_rp(32)["components"],
    }
    # ---------------- A430 4.L-2 ----------------
    a1 = a1_basis()
    S["A430"] = {
        "Sq^1Sq^2、Sq^2Sq^2、Sq^2Sq^4 的容許形式": tuple(sorted(reduce_adm(t)) for t in ((1, 2), (2, 2), (2, 4))),
        "Sq^6 的分解": p4l8(6)[6],
        "dim 𝒜_2，度數 0..9": tuple(milnor_dims(9)),
        "⟨Sq^1,Sq^2⟩ 的維數與度數": (a1["total"], tuple(a1["degrees"])),
        "沒有 OP^3：Z[α] 的 |α|": tuple(t4l9_degrees()["both"]),
        "Sq^4Sq^4、Sq^8Sq^8 的容許形式": (tuple(p4l11()[4]), tuple(p4l11()[8])),
        "H^*(K(ℤ_2,2)) 生成元度數": tuple(d for d, _ in kz2_generators(2, 17)),
        "H^*(K(ℤ_2,3)) 生成元度數（≤12）": tuple(d for d, _ in kz2_generators(3, 12)),
        "Sq^7Sq^4 那組關係的條數": len(sq74_relations()),
    }
    # ---------------- A431 4.L-3 ----------------
    pa = p_alpha_power(5, 3)
    S["A431"] = {
        "P(α^5) mod 3：(指數, 係數)": tuple(sorted(pa["binomial"].items())),
        "Pascal mod 3 第 5 列": tuple(pascal_mod(3, 5)[5]),
        "沒有 0 的 mod 3 列（n<30）": tuple(split_graph_k3(40)["rows_without_zero"]),
        "K(ℤ_3,1) 偶部分的連線分支": 2,
        "勘誤 p. 492：n=3^k·m−1 的反例 (k,m,n)": zero_free_rows(40, 3)["counterexamples"][0],
        "E4L.4：d=2,3,−1 第一個擋掉的 p": (hp_degree(2)["first_fail"], hp_degree(3)["first_fail"], hp_degree(-1)["first_fail"]),
        "E4L.4：d=4,9 在 p≤97 都過": (hp_degree(4)["first_fail"], hp_degree(9)["first_fail"]),
        "((p−1)/2)!^2 mod p，p=3,5,7,11,13": tuple(half_factorial(p)["direct"] for p in (3, 5, 7, 11, 13)),
        "同上寫成 ±1": tuple(1 if half_factorial(p)["direct"] == 1 else -1 for p in (3, 5, 7, 11, 13)),
        "X3：P^1(γ^2)=C(4,1)γ^3 的係數 mod 3": x3_4l()["formula"],
        "P^1P^1 = 2P^2（p=3）的係數": p_adem(1, 1, 3)[(2,)],
        "dim 𝒜_3，度數 0..12": tuple(adm_p_count(3, 12)),
        "mod p Hopf 不變量 1：π^s_{2p−3} 的 p 部分（p=3,5）": (AHt.p_part(AHt.STABLE_STEMS[3], 3), AHt.p_part(AHt.STABLE_STEMS[7], 5)),
    }
    return S


def check() -> bool:
    # ---------- 4.A ----------
    for L in range(1, 7):
        a, b = reduced_count(L), cyc_reduced_count(L)
        assert a["enum"] == a["formula"] and b["enum"] == b["formula"], L
        c = conj_classes(L)
        assert c["enum"] == c["formula"], (L, c)
    assert [conj_classes(L)["formula"] for L in range(1, 7)] == [4, 8, 12, 26, 52, 132]
    for k in (1, 2, 3):
        s = s3_classes(k)
        assert s["free_enum"] == s["free_burnside"] and s["based"] == 6 ** k
    assert s3_classes(1)["free_enum"] == 3 and s3_classes(2)["free_enum"] == 11
    zh_ = z_homology()
    assert zh_["cells"] == (1, 12, 16) and zh_["groups"] == [Z, (5, ()), (9, ())] and zh_["sympy"] == zh_["groups"]
    assert zh_["chi_cells"] == zh_["chi_betti"] == 5                                    # 4.A X5(a)：ℤ, ℤ⁵, ℤ⁹
    sv = slab_volumes(3)
    assert sv["eulerian"] == sv["irwin_hall"] == [Fraction(1, 6), Fraction(2, 3), Fraction(1, 6)]
    for m in range(1, 7):
        sv = slab_volumes(m)
        assert sv["eulerian"] == sv["irwin_hall"] and sum(sv["eulerian"]) == 1
    assert OCTA_MODEL["octa_vertices"] - OCTA_MODEL["octa_edges"] + OCTA_MODEL["octa_faces"] == 2
    assert OCTA_MODEL["symmetry"] == 2 ** 3 * math.factorial(3) and 2 * OCTA_MODEL["tori"] == 16

    # ---------- 4.B ----------
    ht = hopf_table()
    assert ht["eta_linking"] == 1 and ht["eta_cup"] == 1
    assert all(ht["whitehead"][n] == ((2, 2) if n % 2 == 0 else (0, 0)) for n in range(2, 9))
    for k in range(1, 5):
        x = x1_composition(k)
        assert abs(x["pre_gauss"] - x["pre_formula"]) < 0.02 and abs(x["post_gauss"] - x["post_formula"]) < 0.02, (k, x)
    zs = z_summands()
    assert zs == {2: 1, 3: 0, 4: 1, 5: 0, 6: 1}
    assert all(k == n - 1 and m == 2 * n - 1 for k, m, n in ADAMS["sphere_bundles"])       # 4.B X2
    assert ADAMS["hopf_one_n"] == ADAMS["division_algebra_dims"][1:]                    # H = 1 ⟺ ℝⁿ 是可除代數（n > 1）
    assert tuple(d - 1 for d in ADAMS["division_algebra_dims"]) == ADAMS["h_space_spheres"]

    # ---------- 4.C ----------
    Hex = [Z, O, gsum(Z, Zm(3)), Z]
    C = minimal_complex(Hex)
    assert all(same(a, b) for a, b in zip(C.groups(), Hex)) and C.dims == [1, 0, 2, 2]
    assert C.chi_cells() == C.chi_betti() == 1
    for H in ([Z, O, Zm(6)], [Z, O, (2, (4,)), (1, (2,))], [Z, O, O, Zm(5), Z]):
        assert all(same(a, b) for a, b in zip(minimal_complex(H).groups(), H)), H
    pe = pc3_examples()
    assert pe["CP2"]["matrix"] == pe["reference"]["CP2"] and pe["S2xS2"]["matrix"] == pe["reference"]["S2xS2"]
    assert pe["CP2#-CP2"]["matrix"] == pe["reference"]["CP2#-CP2"]
    assert (pe["CP2"]["det"], pe["S2xS2"]["det"], pe["CP2#-CP2"]["det"]) == (1, -1, -1)
    assert (pe["CP2"]["even"], pe["S2xS2"]["even"], pe["CP2#-CP2"]["even"]) == (False, True, False)
    assert (pe["CP2"]["signature"], pe["S2xS2"]["signature"], pe["CP2#-CP2"]["signature"]) == (1, 0, 0)

    # ---------- 4.D ----------
    for G, n in (("U", 1), ("U", 2), ("U", 3), ("U", 4), ("SU", 3), ("SU", 4), ("Sp", 2)):
        degs = lie_degs(G, n)
        D = sum(degs)
        a = lie_series(G, n)
        assert a == subset_series(degs, D) == sphere_product_ranks(degs)[:D + 1], (G, n)
        assert sum(a) == 2 ** len(degs)
    assert lie_series("U", 2) == [1, 1, 0, 1, 1]
    for n in (1, 2, 3):
        g = grassmann_ranks(n, 8)
        assert g["series"] == g["partitions"] == g["sym_monomials"], n
    assert grassmann_ranks(2, 4)["series"] == [1, 1, 2, 2, 3]
    for n in (2, 3):
        f = flag_ranks(n)
        assert f["series"] == f["groebner"] and f["beyond_top"] == 0 and f["total"] == f["factorial"]
    for n, k in ((2, 3), (3, 3), (2, 4), (3, 5)):
        ft = flag_total(n, k)
        assert ft["count"] == ft["formula"]
    kt = klein_vs_torus()
    assert kt["dims_K"] == kt["dims_T"] == [1, 2, 1] and any(kt["K_squares"]) and not any(kt["T_squares"])
    for n in range(2, 8):
        u = unit_tangent(n)
        assert all(same(a, b) for a, b in zip(u["gysin"], u["cellular"])), n
        assert u["euler"] == (2 if n % 2 == 0 else 0) and same(u["Hn"], Zm(2) if n % 2 == 0 else Z)
    assert all(same(a, b) for a, b in zip(unit_tangent(2)["gysin"], ACo.cohomology(AH.cw_rp(3))))       # V_2(ℝ³) = SO(3) = ℝP³
    for n, d in circle_bundles(4).items():
        assert all(same(a, b) for a, b in zip(d["gysin"], d["sphere"])), n
    cpinf = gysin([1 if k % 2 == 0 else 0 for k in range(13)], 2, lambda i: [[1]], 11)
    assert all(same(G, O) for G in cpinf[1:]) and same(cpinf[0], Z)                       # E4D.5：S^∞ 可縮 ⇔ ∪e 全同構
    th = thom_mobius()
    assert [G for G in th["trivial_Z"][1:]] == th["base_Z"] and th["mobius_Z"][1] == O and th["mobius_Z"][2] == Zm(2)
    assert th["mobius_Z2"][1:] == th["base_Z2"]

    # ---------- 4.E–4.F ----------
    bc = brown_cp(8)
    assert [i + 1 for i, G in enumerate(bc["h_spheres"]) if G != O] == [2] and bc["cells"] == bc["cp_cells"]
    sps = sphere_spectrum(4)
    assert all(sps[k]["stable_ok"] for k in sps) and [AHt.gtex(sps[k]["stem"]) for k in range(5)] == [r"\mathbb{Z}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{24}", "0"]
    assert all(a == b for a, b in em_shift(4, 6).values())
    ax = axioms_check()
    assert all(p["les"]["ok"] for p in ax["pairs"].values()) and all(ax["wedge"].values()) and all(ax["suspension"].values())

    # ---------- 4.G ----------
    ce = cover_examples()
    t3 = ce["S1_three"]
    assert t3["covers"] and all(v == 1 for v in t3["pair_components"].values()) and len(t3["nerve"]) == 6
    assert all(same(a, b) for a, b in zip(t3["H_nerve"], ce["S1"]))
    t2 = ce["S1_two"]
    assert t2["covers"] and t2["pair_components"][(0, 1)] == 2 and t2["H_nerve"] == [Z, O]
    sp2 = ce["S2_tetra"]
    assert sp2["covers"] and len(sp2["nerve"]) == 4 + 6 + 4 and all(same(a, b) for a, b in zip(sp2["H_nerve"], ce["S2"]))
    assert abs(sp2["triple_value"] - 1 / 3) < 1e-12
    for K in ([(0, 1, 2, 3)], [(0, 1), (1, 2), (2, 0)], [(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 2, 3)]):
        assert open_star_nerve(K)["equal"]

    # ---------- 4.H ----------
    for m in (2, 3, 4, 6, 12):
        for A in (Z, Zm(2), Zm(12), (1, (12,)), (0, (3, 24)), O, (2, (2, 4))):
            assert same(ext_cyclic(m, A), ext_cyclic_alt(m, A)) and same(hom_cyclic(m, A), hom_cyclic_alt(m, A)), (m, A)
            if A[0] == 0 and len(A[1]) == 1:                                          # 循環群之間：Ext、Hom 對稱，對照 ACo
                assert same(ext_cyclic(m, A), ACo.ext_group(Zm(m), A[1][0])) and same(hom_cyclic(m, A), ACo.hom_group(Zm(m), A[1][0]))
    cx = coeff_examples()
    assert all(same(cx["pi_n_Sn"][(n, m)]["ext"], Zm(m)) and cx["pi_n_Sn"][(n, m)]["hom"] == O for n in (2, 3, 4) for m in (2, 3, 4, 6))
    assert all(same(cx["mu_n_Sn"][(3, m)]["ext"], Zm(math.gcd(m, 2)) if m % 2 == 0 else O) for m in (2, 3, 4, 6))
    assert all(same(cx["mu_n_Sn"][(2, m)]["ext"], Zm(m)) for m in (2, 3, 4, 6))
    assert cx["moore"]["order"] == 4 and cx["moore_identity_order"] == 4
    for G in ([Z, O, Z, O, Z], [Z, O, (2, ()), O, Z], [Z, O, Zm(2), Zm(3), Z]):
        for n, st in homology_decomposition(G).items():
            assert all(same(a, b) for a, b in zip(st["rule"], st["cells"])), (G, n)
    assert all(same(a, b) for a, b in zip(homology_decomposition([Z, O, Z, O, Z])[4]["cells"], AH.cw_cp(2).groups()))
    assert len(DUALITY_TABLE) == 8

    # ---------- 4.I ----------
    for k, (a, b) in SPLIT_EXAMPLES.items():
        sp = smash_split(_space(a), _space(b))
        assert all(same(x, y) for x, y in zip(sp["susp_product"], sp["susp_wedge"])), k
    assert smash_split(_space("S1"), _space("S1"))["susp_product"] == [O, O, (2, ()), Z]
    for p in (3, 5, 7):
        for e in (1, 2):
            ls = lens_split(p, e, 3 * p)
            assert ls["rule"] == ls["iterate"], (p, e)
            assert sorted(d for v in ls["rule"].values() for d in v) == [2 * i for i in range(1, 3 * p + 1)]
    assert lens_split(3, 1, 5)["rule"] == {1: [2, 6, 10], 2: [4, 8]}

    # ---------- 4.J ----------
    for degs in ([2], [1, 1], [2, 3], [1, 2], [3]):
        t = tensor_ranks(degs, 10)
        assert t["series"] == t["words"], degs
    assert tensor_ranks([1, 1], 6)["series"] == [2 ** k for k in range(7)]
    assert tensor_ranks([2], 4)["series"] == [1, 0, 1, 0, 1]
    for n in (2, 3, 4):                                                               # James：J(Sⁿ) 每 n 維一個胞腔（ACo）
        assert tensor_ranks([n], 4 * n)["series"] == [1 if k % n == 0 else 0 for k in range(4 * n + 1)]
    assert c4j3_vs_c424()
    f2, f4 = first_unstable(2), first_unstable(4)
    assert f2["kernel_ok"] and f2["H_gen"] == f2["H_whitehead"] == 2
    assert f4["onto"] and f4["kernel_ok"] and f4["H_gen"] == f4["H_whitehead"] == 2
    eh = ehp_n2()
    assert eh["coker_ok"] and eh["les"]["ok"] and same(eh["pi5S3_table"], Zm(2))
    assert all(same(AHt.pi(n + 1, n), Zm(2)) for n in range(3, 9)) and all(same(AHt.pi(n + 2, n), Zm(2)) for n in range(2, 9))

    # ---------- 4.K ----------
    assert sp_to_cp([-1, 2, None]) == [0, 1, 1, -2]
    for pts in ([-1, 2, None], [1j, -1j, 0.5], [None, None, 3.0], [2.0, 2.0, -0.5 + 1j]):
        back = cp_to_sp(sp_to_cp(pts))
        fin = sorted([complex(p) for p in pts if p is not None], key=lambda z: (z.real, z.imag))
        got = sorted([z for z in back if z is not None], key=lambda z: (z.real, z.imag))
        assert len(fin) == len(got) and all(abs(a - b) < 1e-6 for a, b in zip(fin, got)) and back.count(None) == pts.count(None)
    assert max(abs(a - b) for a, b in zip(sp_path(0.999999), [0, 1, 1, -2])) < 1e-4
    for n in range(1, 7):
        s = sp2_homology(n)
        assert s["rational_ok"] and s["chi"] == s["macdonald"], n
    assert sp2_homology(1)["groups"] == [Z, Z, O] and all(same(a, b) for a, b in zip(sp2_homology(2)["groups"], AH.cw_cp(2).groups()))
    assert htex(sp2_homology(3)["groups"]) == htex([Z, O, O, Z, O, Zm(2), O])
    assert dold_thom("RP2")["tex"] == r"K(\mathbb{Z}_{2},1)" and dold_thom("S2")["tex"] == r"K(\mathbb{Z},2)"

    # ---------- 4.L：p = 2 ----------
    for n in range(0, 40):
        assert sq_rp(n) == [m[0] for i in range(n + 1) for m, c in op_closed((n,), i) if c]
        assert all(lucas(n, i, 2) == math.comb(n, i) % 2 and lucas(n, i, 3) == math.comb(n, i) % 3 for i in range(n + 1))
    assert sq_rp(5) == [5, 6, 9, 10]
    for n in range(1, 9):
        a, b = sq_cp(n), sq_hp(n)
        assert a["formula"] == a["via_rp"] and b["formula"] == b["via_rp"], n
    ac = adem_check(10)
    assert ac["relations"] == 30 and ac["reducer"] == 255
    assert reduce_adm((1, 2)) == {(3,)} and reduce_adm((2, 2)) == {(3, 1)} and reduce_adm((2, 4)) == {(6,), (5, 1)}
    assert all(reduce_adm((1, 2 * i)) == {(2 * i + 1,)} and reduce_adm((1, 2 * i + 1)) == frozenset() for i in range(1, 8))
    md, ed = milnor_dims(9), eval_dims(9)
    ad = [len(admissible(d)) for d in range(10)]
    assert md == ed == ad == [1, 1, 1, 2, 2, 2, 3, 4, 4, 5], (md, ed, ad)
    assert [len(admissible(d)) for d in range(30)] == milnor_dims(29)
    p8 = p4l8(16)
    assert p8[6] == [(2, 4), (5, 1)] and p8[3] == [(1, 2)] and p8[7] == [(3, 4)]
    assert all(indecomposable_check(4).values())
    p11 = p4l11()
    assert p11[2] == [(3, 1)] and p11[4] == [(6, 2), (7, 1)] and p11[8] == [(12, 4), (14, 2), (15, 1)]
    rel = sq74_relations()
    assert len(rel) == 8 and all(r["zero"] for r in rel)
    assert [r["terms"] for r in rel[1:3]] == [[(6, 4), (7, 3)], [(5, 4), (7, 2)]]
    a1 = a1_basis()
    assert a1["total"] == 8 and a1["basis_ok"] and sorted(a1["degrees"]) == [0, 1, 2, 3, 3, 4, 5, 6]
    assert a1["dims"] == {0: 1, 1: 1, 2: 1, 3: 2, 4: 1, 5: 1, 6: 1} and all(a1["eval"][d] == a1["dims"].get(d, 0) for d in range(7))
    dg = a1_diagram()
    assert sorted(dg["edges"][1]) == [(0, 1), (2, 4), (3, 5), (6, 7)]
    assert sorted(dg["edges"][2]) == [(0, 2), (1, 3), (2, 5), (4, 6), (5, 7)]
    assert [d for d, _ in kz2_generators(2, 17)] == [2, 3, 5, 9, 17] and [d for d, _ in kz2_generators(1, 20)] == [1]
    gens = [d for d, _ in kz_generators(3, 17)]
    assert gens == [3, 5, 9, 17]
    assert poly_series(gens, 12) == AHt.poincare_mod2_kz3(12)                       # 對照第一批：K(ℤ,3) 的 mod 2 Betti
    sg = split_graph_rp(32)
    assert sg["components"] == 1 and sg["chain"] and sg["covered_by_2k-1"]
    for n in (6, 12, 48, 10, 20, 24, 40, 80):
        v = vector_fields(n)
        assert v["odd"] and v["lucas"] == 1 and v["room"] and v["rh_fields"] < v["no_fields"]
        if v["r"] <= 3:
            assert v["rh_fields"] == v["no_fields"] - 1                               # r ≤ 3：書的界是準的
    assert vector_fields(48)["rh_fields"] == 8 and vector_fields(48)["no_fields"] == 16 and radon_hurwitz(12) == 3
    e7 = e4l7()
    assert e7["sq2_cone"] == [("a2", "c")] and e7["order_identity"] == 4
    x2 = x2_4l()
    assert x2["differ"] and x2["quotient"] == [("e1", "y2")]
    assert t4l9_degrees()["both"] == [2, 4]

    # ---------- 4.L：p 奇 ----------
    for p in (3, 5):
        for n in range(1, 12):
            pa = p_alpha_power(n, p)
            assert pa["binomial"] == pa["closed"] == pa["rec"], (p, n)
    assert sorted(p_alpha_power(5, 3)["binomial"].items()) == [(5, 1), (7, 2), (9, 1), (11, 1), (13, 2), (15, 1)]
    assert p_adem(1, 1, 3) == {(2,): 2} and p_adem(1, 1, 5) == {(2,): 2}
    assert p_adem_check(3, 5) > 5 and p_adem_check(5, 4) > 3
    for p, D in ((3, 60), (5, 50), (7, 40)):
        assert adm_p_count(p, D) == milnor_p_dims(p, D), p
    kg = split_graph_k3(40)
    assert kg["parity_ok"] and len(kg["components"]) == 2 and kg["rows_without_zero"][:5] == [1, 2, 5, 8, 17]
    zf = zero_free_rows(200, 3)
    assert zf["direct"] == zf["digits"] == zf["form_m12"] and (1, 4, 11) in zf["counterexamples"]      # 書 p. 492 的勘誤
    for p, n in ((3, 1), (3, 2), (5, 1), (5, 2)):
        assert all(r["zero"] for r in p_relations(p, n)), (p, n)
    assert not reduce_adm((5, 3)) and not reduce_adm((3, 2))                                       # p. 501 的「Sq⁵Sq³ = Sq³Sq² = 0」
    for d in range(-30, 60):
        h = hp_degree(d)
        assert h["fails_euler"] == h["fails_qr"], d
        sq = d >= 0 and math.isqrt(d) ** 2 == d
        assert (h["first_fail"] is None) == sq, d                                    # p ≤ 97 擋掉所有非平方數（|d| < 60）
    assert (hp_degree(2)["first_fail"], hp_degree(3)["first_fail"], hp_degree(-1)["first_fail"]) == (3, 5, 3)
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        hf = half_factorial(p)
        assert hf["direct"] == hf["formula"] == hf["wilson"], p
        assert a_normalization(p)
    x3 = x3_4l()
    assert x3["formula"] == x3["via_cp"] == 1 and x3["OP2_H12"] == O
    for d in range(-5, 30):
        if d % 3 in (0, 1):
            assert all(lefschetz_hp(d, n) != 0 for n in range(1, 7))
    assert lefschetz_hp(-1, 3) == 0

    S = screen_numbers()
    assert S["A418"]["Z 的 H_0,H_1,H_2"] == r"(\mathbb{Z},\mathbb{Z}^{5},\mathbb{Z}^{9})"
    assert S["A419"]["[ι,ι] 的 H：n=2..8"] == (2, 0, 2, 0, 2, 0, 2)
    assert S["A420"]["最小胞腔的個數 (e^0, e^2, e^3)"] == (1, 2, 2)
    assert S["A422"]["H^n(V_2(R^{n+1}))，n=2..7"] == (r"\mathbb{Z}_{2}", r"\mathbb{Z}", r"\mathbb{Z}_{2}", r"\mathbb{Z}", r"\mathbb{Z}_{2}", r"\mathbb{Z}")
    assert S["A424"]["S^1 三弧：神經的頂點、邊、三角形"] == (3, 3, 0) and S["A424"]["S^2 四冠：神經的單形數 (0,1,2,3 維)"] == (4, 6, 4, 0)
    assert S["A426"]["p=3：X_1、X_2 拿到的 H_{2i}（i≤5）"] == ((2, 6, 10), (4, 8))
    assert S["A428"]["{−1,2,∞} ↦ 係數"] == (0, 1, 1, -2)
    assert S["A430"]["dim 𝒜_2，度數 0..9"] == (1, 1, 1, 2, 2, 2, 3, 4, 4, 5)
    assert S["A431"]["E4L.4：d=2,3,−1 第一個擋掉的 p"] == (3, 5, 3)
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
    print(f"at_stable：F_2 的基點類＝4·3^(L−1)、自由類＝項鍊公式、S_3 的軌道（窮舉＝Burnside）、4.A X5(a) 的 Z（Smith＝sympy＝χ）、"
          f"立方體薄片（Euler 數＝Irwin–Hall）、Hopf 不變量（James＝展開、X1 的 k 與 k²＝Gauss 環繞數）、最小胞腔（規則＝AH 同調）、P4C.3、"
          f"Leray–Hirsch 的級數（乘積＝子集＝球面乘積的胞腔張量）、Grassmann（級數＝分割＝對稱單項式）、旗（級數＝Gröbner）、Gysin（＝胞腔、＝球面）、Thom、"
          f"Brown（h(S^i)＝ℂP^∞ 胞腔）、同調理論公理、神經定理（S¹、S²、開星形）、P4H.2（公式＝Smith＝窮舉）、同調分解、穩定分裂（張量＝Künneth）、"
          f"P4I.3（規則＝疊代）、張量代數（級數＝字數）、EHP、Dold–Thom（E4K.5＝有理轉移＝Macdonald）、Sq 的兩種算法、Adem（每條關係求值相等、"
          f"化簡器＝求值）、dim 𝒜_2（容許＝Milnor＝求值的秩）、𝒜(1) 維數 8、P4L.8、P4L.11、Sq⁷Sq⁴ 的 8 條、K(ℤ_2,n)、向量場、E4L.7、"
          f"P(αⁿ) 三種算法、P 的 Adem、dim 𝒜_p（容許＝Milnor）、E4L.4（Euler＝平方表）、((p−1)/2)!²（直接＝Wilson） 全部驗證通過（{time.time() - t0:.1f} 秒）")
