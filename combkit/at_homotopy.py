# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_homotopy.py 複製；請改 hatcher_at 那份再同步。
"""
at_homotopy.py —— Hatcher《Algebraic Topology》第 4 章第一批（正文 4.0–4.3：同倫論）的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_homotopy.py            自我測試 check()（約 3 秒），最後印出「at_homotopy：…全部驗證通過」
    python utils/at_homotopy.py --summary  另外印出 A401–A417 畫面上的每一個數字（screen_numbers()）
場景（記作 AHt）、講義（notes\\ch4\\make_figs.py）、演示庫（codes\\demos\\ch4.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch4_formulas.md。第 1 章 at_pi1（AP：字、環繞數）、第 2 章 at_homology（AH：胞腔鏈複形、Smith）、
第 3 章 at_cohomology（ACo：canon／gtex、Hom／Ext、上同調、James）照用。
群記法同 ACo：(rank, (撓係數…))；ℤ = (1, ())、0 = (0, ())、ℤ_m = (0, (m,))。TeX 一律不變因子形式（ACo.gtex：ℤ_3⊕ℤ_24，不寫 ℤ_24×ℤ_3）。

【資料表（只當資料；check() 核對的是它們之間、以及它們和書上定理之間的一致性）】
    PI_SPHERES_BOOK[n] = 書 p. 339 的第 n 列（i = 1..12，書的寫法 "ZxZ12"、"Z24xZ3"）；來源 [Toda 1962]，n ≤ 8、i ≤ 12
    PI_SPHERES[(i, n)]（群）；pi(i, n)：表內查表，表外用書上證明過的規則（i < n → 0；n = 1 → 0；Freudenthal 穩定範圍 → STABLE_STEMS；
      n = 2、i ≥ 3 → π_i(S³)），都不行就 KeyError；pi_tex(i, n)；book_tex(s)（書的寫法 → TeX，例 ℤ×ℤ_12，只在 A401 並列一次用）
    PROOF[(i, n)]：這一格在書裡怎麼來的（"C4.9"、"C4.25"、"P4.1"、"E4.51"、"C4J.4"、"4.J+P4L.11"、"Toda"＝只是引用）；proof_status(i, n)
    STABLE_STEMS_BOOK、STABLE_STEMS[k]（π^s_k，k = 0..19；書 p. 384 的表，[Toda 1962]）
    BOTT_BOOK、BOTT[("O"|"U"|"Sp", i mod 8)]（書 p. 384 上的表，E4.55）
    K_Z3_HOMOLOGY（H_i(K(ℤ,3);ℤ)，i = 0..12，書 p. 404 上）
    TWO_PRIMARY_ETA、TWO_PRIMARY_NU（書 p. 385 的 ₂π^s 點圖裡 i ≤ 11 的 η、ν 連線；只引用）、two_primary_columns(imax)（每欄 ℤ_{2^h} 的 h，由 STABLE_STEMS 算）
一、群的小算術
    Zm(m)、grp(r, *tors)、parse_book(s)、order(G)（無限 → None）、is_finite(G)、is_quotient(G, H)（H 是 G 的商？）、is_subgroup(H, G)、
    p_part(G, p)（p 部分：ℤ_{p^a} 的指數清單）、odd_part(G)、tor(G, H)、tensor(G, H)；canon、gtex、same、gsum 照用 ACo
二、表的規律（4.1 開頭、C4.9、P4.1、E4.51、C4.24、Serre）
    freudenthal(i, n) → "iso"（i < 2n−1）| "onto"（i = 2n−1）| "none"；suspension_checks()（表裡每一支箭頭）
    stable_diagonal(k)（[(n, π_{n+k}(Sⁿ))]）、stable_from(k) = k+2、table_patterns()（下三角 0、第 1 列 0、第 2＝3 列、James 分裂、無限的格）
三、長正合序列
    les_check(seq, bounded=(True, True))：依 0 切段；長 2 的段要同構、長 3 的段（短正合）秩相加＋階相乘＋子群／商、更長的段秩交錯和 0（全有限時階交錯積 1）
    lattice_exact(RG, F, RH, Gm, RK)：給定表示矩陣與同態矩陣時直接驗 Im = Ker（Smith）
    FIBRATIONS：名稱 → (F, E, B 的 π_i 函式, TeX)；fibration_les(name, imax) → [(i, π_iF, π_iE, π_iB)]、fibration_seq(name, imax)（攤平給 les_check）
      "hopf"（S¹→S³→S²）、"hopf_h"（S³→S⁷→S⁴）、"hopf_o"（S⁷→S¹⁵→S⁸）、"cp2"、"cp3"（S¹→S^{2n+1}→ℂPⁿ）、"cp_inf"、"hp_inf"、
      "rp2"、"rp3"（S⁰→Sⁿ→ℝPⁿ）、"line"（ℤ→ℝ→S¹）、"so3"（SO(2)→SO(3)→S²）、"so4"（SO(3)→SO(4)→S³）、"u2"（U(1)→U(2)→S³）、"sp2"（Sp(1)→Sp(2)→S⁷，穩定範圍）、
      "s3_s2_cp"（S³→S²→ℂP^∞）、"path_s2"（ΩS²→PS²→S²）
    pi_cp(i, n)、pi_hp_inf(i)、pi_rp(i, n)、pi_so(i, n)（n ≤ 4，以及 Spin(5)=Sp(2)、Spin(6)=SU(4) 的穩定範圍，書外）、pi_classical(G, n, i)（穩定範圍 → BOTT）
    stiefel_conn(field, n, k)（遞迴：纖維叢 V_{n−1}(F^{k−1}) → V_n(F^k) → S^{dk−1}）vs stiefel_conn_formula（E4.53：k−n−1、2k−2n、4k−4n+2）
    cp_killing(kmax)：從 S² 一路殺 π_{≥3} 要貼的胞腔維數（π_*(ℂP^k) 由纖維化算）vs ℂP^∞ 的胞腔
四、Hopf 纖維化（E4.45）
    hopf(z0, z1) = z0/z1、hopf_s2(z0, z1)（(2z0z̄1, |z0|²−|z1|²) ∈ S²）、w_to_s2(w)（反立體投影）、hopf_fiber(w, N) → (z0, z1) 陣列、
    to_r4、stereo(p4)（從 (0,1) 投影：(x1, x2, x4)/(1−x3)；T_0 → z 軸、T_∞ → xy 平面單位圓）、hopf_fiber_r3(w, N)（N+1 個點，首尾相同）、
    torus_point(rho, a, b)（T_ρ：r0/r1 = ρ）、torus_fibers(rho, k, N)（T_ρ 上 k 條斜率 1 的纖維）、circle_fit(pts)（中心、半徑、平面誤差）、
    linking_gauss(c1, c2)（本檔的 Gauss 積分）、hopf_linking(w1, w2, N) → {"gauss", "gauss_ap", "crossings", "n_crossings"}
    hopf_invariant_eta()（環繞數 vs ℂP² 的 α² = β）、whitehead_square(n)（[ι_n, ι_n] 的 Hopf 不變量：James 的 e₁² = 2e₂ vs (a+b)² 展開）
五、胞腔與 π_n（4.2）
    wedge_pi(attach)（E4.29：⊕ℤ / 黏貼映射；AH.cokernel）vs wedge_pi_sympy（sympy Smith）vs hurewicz_cells（胞腔 H_n，AH.ChainComplex）
    laurent_quotient(coeffs)（ℤ[t^{±1}]/(p)：p(1)、π′_n = ℤ/p(1)、是否有限生成、秩、描述 TeX；E4.35、4.2 X10）、laurent_eval_check(coeffs)（第二種：在根處求值）
    cover_window(N) = 2N+1（E4.27）、wedge_pi3_rank(k) = k(k+1)/2 vs wedge_pi3_count(k)（Hopf 映射數＋積的 4 胞腔數）
    moore_pi(m, n)、e435_homology()（E4.35 的胞腔同調 = S¹）
六、Whitehead 定理、胞腔逼近、CW 逼近（4.1）
    rp_action_sign(n)（ℝPⁿ 的 π_1 在 π_n 上：對蹠映射的度數；AH.chain_degree vs det(−I)）、torus_homology(n)（二項式 vs AH）、
    rp2_vs_s2rpinf(N)（H_0..H_N：Künneth vs 胞腔張量積）、mobius_pi1()（中心圓 1、邊界圓 2：數值繞數 vs 胞腔）、
    cellular_grid(N, M)（L4.10 的網格 K_1 ⊂ K_2 ⊂ f^{-1}(B_2)；具體的 f 見 GRID_F；Lipschitz 證書）、grid_preimage_curve(r)（f^{-1}(∂B_r)）、grid_pl_image(N)、pl_sphere_curve(n)（S¹ → S² 的 PL 化與漏掉的點）、pl_sphere_polyline(n, per)（PL 曲線沿大圓弧的點列，畫圖用）、
    cw_conn_pair(cells_dims, n)（C4.12：X−A 的胞腔維數 > n ⇒ n-連通）
七、Hurewicz、K(G,n)、上同調的表示（4.2、4.3）
    hurewicz_examples()、kg1_examples()（S¹、Tⁿ、ℝP^∞、L^∞、M_g：H_1 = π_1^{ab}，兩種算法）
    rep_examples()（⟨X, K(G,n)⟩ = Hⁿ(X;G)：直接上同調 vs UCT）、maps_to_spheres()（[X, Sⁿ] = Hⁿ(X)，4.3 X5）、x431()（4.3 X1）
    z2_poly(…)：𝔽_2[x,y] 多項式（dict）乘法；gamma_powers(k, mmax)（γ = x^{2k}(x²y+xy²) 的冪都不為 0；項數）
    kz3_mod2_betti()（整數表 → UCT）vs poincare_mod2_kz3(dmax)（𝔽_2[x_3,x_5,x_9,x_17]）；kz3_mod3_betti() vs Λ[x_3,y_7]⊗𝔽_3[z_8]（書外，Cartan）
八、Postnikov 與阻礙（4.3）
    postnikov_stages(pis, nmax)、s2_tower(nmax)、k_invariant_group_s2()（H⁴(ℂP^∞;ℤ)）、s3_cpinf_vs_s2()（同 π_*、不同 H_*）、
    obstruction_disk(d)（S¹ →d S¹ 延拓到 D²：阻礙 d；胞腔 vs 數值繞數）、obstruction_rp2(d)（ℝP¹ → S¹ 延拓到 ℝP²：2d）
九、穩定莖（4.2）
    p_ruler(p, imax)（ₚπ^s 裡的 ℤ_{p^{m+1}}，dim 2j(p−1)−1、p^m ∥ j）、ruler_vs_table(imax)、im_j_order(k)（Bernoulli：B_{2k}/4k 的分母）vs im_j_formula(k)、
    eta_cubed()（ℤ_24 裡 η³ = 12ν；ℤ_8 裡 4ν：唯一的 2 階元）、graded_sign(i, j) = (−1)^{ij}
十、screen_numbers() → {幕: {名稱: 值}}；check()
"""
from __future__ import annotations

import functools
import math
import sys
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_homotopy.py（utils 套件）
    from . import at_cohomology as ACo
    from . import at_homology as AH
    from . import at_pi1 as AP
except ImportError:
    try:                                # combkit：combkit/at_homotopy.py
        from .. import at_cohomology as ACo  # type: ignore
        from .. import at_homology as AH  # type: ignore
        from .. import at_pi1 as AP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_homotopy.py
        import at_cohomology as ACo  # type: ignore
        import at_homology as AH  # type: ignore
        import at_pi1 as AP  # type: ignore

Z = (1, ())
O = (0, ())
canon, gtex, same, gsum, primary = ACo.canon, ACo.gtex, ACo.same, ACo.gsum, ACo.primary


# =============================================================================
# 一、群的小算術
# =============================================================================
def Zm(m: int) -> tuple:
    return (0, (int(m),)) if m > 1 else O


def grp(r: int = 0, *tors) -> tuple:
    return canon((int(r), tuple(int(t) for t in tors)))


def parse_book(s: str) -> tuple:
    """書的寫法 → 群："0"、"Z"、"Z12"、"ZxZ12"、"Z24xZ3"、"Z2xZ2"、"Z2^3"、"Z480xZ2"。"""
    r, tors = 0, []
    for part in s.replace(" ", "").split("x"):
        if part in ("0", ""):
            continue
        base, _, k = part.partition("^")
        k = int(k) if k else 1
        if base == "Z":
            r += k
        else:
            tors += [int(base[1:])] * k
    return canon((r, tuple(tors)))


def book_tex(s: str) -> str:
    """書的寫法照抄成 TeX（ℤ×ℤ_12、ℤ_24×ℤ_3、ℤ_2^3）。只在 A401「書的寫法 vs 不變因子」並列一次用。"""
    out = []
    for part in s.replace(" ", "").split("x"):
        base, _, k = part.partition("^")
        t = r"\mathbb{Z}" if base == "Z" else ("0" if base == "0" else r"\mathbb{Z}_{" + base[1:] + "}")
        out.append(t + ("^{" + k + "}" if k else ""))
    return r"\times".join(out)


def order(G):
    r, tors = G
    return None if r else int(np.prod([int(t) for t in tors], dtype=object)) if tors else 1


def is_finite(G) -> bool:
    return G[0] == 0


def _factor(n: int) -> dict:
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def p_part(G, p: int) -> list:
    """撓部分的 p 部分：ℤ_{p^a} 的指數 a（由大到小）。"""
    return sorted((_factor(t).get(p, 0) for t in G[1] if _factor(t).get(p, 0)), reverse=True)


def primes_of(G) -> set:
    return {p for t in G[1] for p in _factor(t)}


def odd_part(G) -> tuple:
    """去掉自由部分與 2-撓：奇數階的撓部分（質數冪形式）。"""
    return tuple(sorted(q for q in primary(G)[1] if q % 2))


def is_quotient(G, H) -> bool:
    """H 是 G 的商（有映成 G → H）？秩 H ≤ 秩 G，且對每個 p，(H 的 p-分割，自由部分算 ∞) 逐項 ≤ (G 的)。"""
    if H[0] > G[0]:
        return False
    for p in primes_of(G) | primes_of(H):
        g = [math.inf] * G[0] + p_part(G, p)
        h = [math.inf] * H[0] + p_part(H, p)
        if len(h) > len(g) or any(a > b for a, b in zip(h, g)):
            return False
    return True


def is_subgroup(H, G) -> bool:
    """H 同構於 G 的子群？秩 H ≤ 秩 G，且 H 的撓（p-分割）逐項 ≤ G 的撓。"""
    if H[0] > G[0]:
        return False
    for p in primes_of(H):
        g, h = p_part(G, p), p_part(H, p)
        if len(h) > len(g) or any(a > b for a, b in zip(h, g)):
            return False
    return True


def tor(G, H) -> tuple:
    """Tor(G, H)（f.g. 交換群）：⊕ ℤ_gcd(a, b)（a、b 跑兩邊的撓係數）。"""
    return canon((0, tuple(math.gcd(a, b) for a in G[1] for b in H[1])))


def tensor(G, H) -> tuple:
    r = G[0] * H[0]
    t = [b for b in H[1]] * G[0] + [a for a in G[1]] * H[0] + [math.gcd(a, b) for a in G[1] for b in H[1]]
    return canon((r, tuple(t)))


# =============================================================================
# 資料表
# =============================================================================
# 書 p. 339（[Toda 1962]）：第 n 列是 π_i(Sⁿ)，i = 1..12。頁圖 ref\png\p339_top.png 核對過（2026-10-28）。
PI_SPHERES_BOOK = {
    1: ["Z", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0"],
    2: ["0", "Z", "Z", "Z2", "Z2", "Z12", "Z2", "Z2", "Z3", "Z15", "Z2", "Z2xZ2"],
    3: ["0", "0", "Z", "Z2", "Z2", "Z12", "Z2", "Z2", "Z3", "Z15", "Z2", "Z2xZ2"],
    4: ["0", "0", "0", "Z", "Z2", "Z2", "ZxZ12", "Z2xZ2", "Z2xZ2", "Z24xZ3", "Z15", "Z2"],
    5: ["0", "0", "0", "0", "Z", "Z2", "Z2", "Z24", "Z2", "Z2", "Z2", "Z30"],
    6: ["0", "0", "0", "0", "0", "Z", "Z2", "Z2", "Z24", "0", "Z", "Z2"],
    7: ["0", "0", "0", "0", "0", "0", "Z", "Z2", "Z2", "Z24", "0", "0"],
    8: ["0", "0", "0", "0", "0", "0", "0", "Z", "Z2", "Z2", "Z24", "0"],
}
IMAX, NMAX = 12, 8
PI_SPHERES = {(i, n): parse_book(PI_SPHERES_BOOK[n][i - 1]) for n in PI_SPHERES_BOOK for i in range(1, IMAX + 1)}

# 書 p. 384 下（[Toda 1962]）：π^s_k，k = 0..19（讀本 L218：已對頁圖）。
STABLE_STEMS_BOOK = ["Z", "Z2", "Z2", "Z24", "0", "0", "Z2", "Z240", "Z2^2", "Z2^3", "Z6", "Z504", "0", "Z3", "Z2^2",
                     "Z480xZ2", "Z2^2", "Z2^4", "Z8xZ2", "Z264xZ2"]
STABLE_STEMS = [parse_book(s) for s in STABLE_STEMS_BOOK]

# 書 p. 384 上（E4.55，Bott 週期性）：i mod 8 = 0..7。頁圖 ref\png\p384_top.png 核對過。
BOTT_BOOK = {"O": ["Z2", "Z2", "0", "Z", "0", "0", "0", "Z"],
             "U": ["0", "Z", "0", "Z", "0", "Z", "0", "Z"],
             "Sp": ["0", "0", "0", "Z", "Z2", "Z2", "0", "Z"]}
BOTT = {(g, i): parse_book(BOTT_BOOK[g][i]) for g in BOTT_BOOK for i in range(8)}

# 書 p. 404 上：H_i(K(ℤ,3);ℤ)，i = 0..12（頁圖 ref\png\p404_top.png 核對過）。
K_Z3_HOMOLOGY_BOOK = ["Z", "0", "0", "Z", "0", "Z2", "0", "Z3", "Z2", "Z2", "Z3", "Z10", "Z2"]
K_Z3_HOMOLOGY = [parse_book(s) for s in K_Z3_HOMOLOGY_BOOK]

# 書 p. 385 的 ₂π^s 點圖（只引用 i ≤ 11）：η 連線 (i, 第幾個點, i+1, 第幾個點)；點的編號：每欄由下往上，先第一個摘要的鏈、再第二個…
TWO_PRIMARY_ETA = [(0, 0, 1, 0), (1, 0, 2, 0), (2, 0, 3, 2), (7, 0, 8, 0), (8, 0, 9, 0), (8, 1, 9, 1), (9, 2, 10, 0), (10, 0, 11, 2)]
TWO_PRIMARY_NU = [(0, 0, 3, 0), (3, 0, 6, 0)]
TWO_PRIMARY_NAMES = {(1, 0): r"\eta", (3, 0): r"\nu", (7, 0): r"\sigma", (8, 1): r"\varepsilon", (9, 2): r"\mu", (11, 0): r"\zeta"}


def two_primary_columns(imax: int = 11) -> dict:
    """每欄 ₂π^s_i 的鏈長（ℤ_{2^h} 的 h；自由的 ℤ 記成 None＝一整串往上）。由 STABLE_STEMS 算。"""
    out = {}
    for i in range(imax + 1):
        G = STABLE_STEMS[i]
        out[i] = [None] * G[0] + p_part(G, 2)
    return out


def _proof(i: int, n: int) -> str:
    if i < n:
        return "C4.9"
    if i == n:
        return "C4.25"
    if n == 1:
        return "P4.1"
    if n == 2 and i >= 3:
        return "E4.51" if i == 3 else "E4.51+Toda"      # π_i(S²) ≅ π_i(S³)：同構是書證的，值是引用的
    if i == n + 1 and n >= 3:
        return "C4J.4"
    if i == n + 2 and n >= 2:
        return "4.J+P4L.11"
    if (n, i) in ((4, 7), (6, 11)):
        return "Toda (ℤ 直和項：C4B.2)"
    return "Toda"


PROOF = {(i, n): _proof(i, n) for n in PI_SPHERES_BOOK for i in range(1, IMAX + 1)}


def proof_status(i: int, n: int) -> str:
    """"書證"（第 4 章正文或附加主題證明了這一格的值）或 "引用"。"""
    p = PROOF[(i, n)]
    return "書證" if not p.startswith("Toda") and "Toda" not in p else "引用"


def pi(i: int, n: int) -> tuple:
    """π_i(Sⁿ)。表內查表；表外：i < n → 0（C4.9）；n = 1、i ≥ 2 → 0（P4.1）；n ≥ i+2（穩定範圍）→ π^s_{i−n}；
    n = 2、i ≥ 3 → π_i(S³)（E4.51）；否則 KeyError。"""
    if i < 0 or n < 1:
        raise KeyError((i, n))
    if (i, n) in PI_SPHERES:
        return PI_SPHERES[(i, n)]
    if i == 0:
        return O
    if i < n:
        return O
    if n == 1:
        return O if i >= 2 else Z
    if i < 2 * n - 1 and i - n < len(STABLE_STEMS):
        return STABLE_STEMS[i - n]
    if n == 2 and i >= 3:
        return pi(i, 3)
    raise KeyError((i, n))


def pi_tex(i: int, n: int) -> str:
    return gtex(pi(i, n))


def htex(Gs) -> str:
    return "(" + ",".join(gtex(G) for G in Gs) + ")"


# =============================================================================
# 二、表的規律
# =============================================================================
def freudenthal(i: int, n: int) -> str:
    """C4.24：Σ: π_i(Sⁿ) → π_{i+1}(S^{n+1}) 在 i < 2n−1 同構、i = 2n−1 映成。"""
    return "iso" if i < 2 * n - 1 else ("onto" if i == 2 * n - 1 else "none")


def suspension_checks() -> dict:
    """表裡每一支 (i, n) → (i+1, n+1)：iso 的兩端同構、onto 的右端是左端的商。回傳 {(i, n): 種類}。"""
    out = {}
    for n in range(1, NMAX):
        for i in range(1, IMAX):
            k = freudenthal(i, n)
            A, B = PI_SPHERES[(i, n)], PI_SPHERES[(i + 1, n + 1)]
            if k == "iso":
                assert same(A, B), (i, n)
            elif k == "onto":
                assert is_quotient(A, B), (i, n)
            out[(i, n)] = k
    return out


def stable_from(k: int) -> int:
    return k + 2


def stable_diagonal(k: int) -> list:
    """表中的第 k 條對角線 [(n, π_{n+k}(Sⁿ))]（n+k ≤ 12）。"""
    return [(n, PI_SPHERES[(n + k, n)]) for n in range(1, NMAX + 1) if 1 <= n + k <= IMAX]


def table_patterns() -> dict:
    below = [(i, n) for (i, n) in PI_SPHERES if i < n]
    row1 = [i for i in range(2, IMAX + 1) if PI_SPHERES[(i, 1)] == O]
    row23 = [i for i in range(3, IMAX + 1) if same(PI_SPHERES[(i, 2)], PI_SPHERES[(i, 3)])]
    infinite = sorted((i, n) for (i, n), G in PI_SPHERES.items() if G[0] and i > n)
    james = {}
    for m, (lo, hi) in {2: (1, 3), 4: (3, 7), 8: (7, 15)}.items():      # π_i(S^{2n}) ≅ π_{i−1}(S^{2n−1}) ⊕ π_i(S^{4n−1})
        james[m] = all(same(PI_SPHERES[(i, m)], gsum(pi(i - 1, lo) if i > 1 else O, pi(i, hi))) for i in range(2, IMAX + 1))
    odd6 = all(odd_part(PI_SPHERES[(i, 6)]) == odd_part(gsum(pi(i - 1, 5), pi(i, 11))) and
               PI_SPHERES[(i, 6)][0] == gsum(pi(i - 1, 5), pi(i, 11))[0] for i in range(2, IMAX + 1))
    return {"below": below, "row1": row1, "row23": row23, "infinite": infinite, "james": james, "james_odd_S6": odd6}


# =============================================================================
# 三、長正合序列
# =============================================================================
def _ses_ok(A, B, C) -> bool:
    if B[0] != A[0] + C[0]:
        return False
    if is_finite(B) and order(B) != order(A) * order(C):
        return False
    return is_subgroup(A, B) and is_quotient(B, C)


def les_check(seq, bounded=(True, True)) -> dict:
    """seq = 群的串列（依箭頭方向）。依 0 切段；bounded[0] = False 時第一段（還沒碰到 0）不檢查（窗口外還有東西），bounded[1] 同理。
    長 1：不可能（0 → A → 0 正合 ⇒ A = 0）；長 2：同構；長 3：短正合；更長：秩交錯和 0、全有限時階的交錯積 1。"""
    segs, cur, start_open = [], [], not bounded[0]
    for G in seq:
        if G == O:
            if cur:
                segs.append((cur, start_open))
            cur, start_open = [], False
        else:
            cur.append(G)
    end_open = bool(cur) and not bounded[1]
    if cur:
        segs.append((cur, start_open))
    checked, ok, bad = 0, True, []
    for k, (s, op) in enumerate(segs):
        if op or (k == len(segs) - 1 and end_open):
            continue
        checked += 1
        if len(s) == 1:
            good = False
        elif len(s) == 2:
            good = same(s[0], s[1])
        elif len(s) == 3:
            good = _ses_ok(*s)
        else:
            good = sum((-1) ** j * G[0] for j, G in enumerate(s)) == 0
            if good and all(is_finite(G) for G in s):
                num = den = 1
                for j, G in enumerate(s):
                    if j % 2 == 0:
                        num *= order(G)
                    else:
                        den *= order(G)
                good = num == den
        ok &= good
        if not good:
            bad.append(s)
    return {"ok": ok, "segments": checked, "bad": bad}


def lattice_exact(RG, F, RH, Gm, RK) -> bool:
    """G = ℤ^a/Im RG →F→ H = ℤ^b/Im RH →Gm→ K = ℤ^c/Im RK 在 H 正合？（Im F + Im RH = {y : Gm y ∈ Im RK}；Smith 求核、ACo.in_lattice 判定）"""
    F, RH, Gm, RK = AH.Z(F), AH.Z(RH), AH.Z(Gm), AH.Z(RK)
    b = F.shape[0]
    imL = np.concatenate([F, RH], axis=1) if RH.size else F
    for col in imL.T:                                     # Im ⊆ Ker
        if not ACo.in_lattice(RK, AH.mm(Gm, AH.Z([list(col)]).T).ravel()):
            return False
    M = np.concatenate([Gm, -RK], axis=1) if RK.size else Gm   # Ker：Gm y − RK z = 0 的整數解，投影到 y
    S = AH.smith(M)
    r = sum(1 for d in S.diag if d)
    for j in range(r, M.shape[1]):
        y = S.V[:b, j]
        if not ACo.in_lattice(imL, y):
            return False
    return True


# —— 各空間的 π_i ——
def pi_cp(i: int, n: int) -> tuple:
    """ℂPⁿ（n = ∞ 用 math.inf）：纖維化 S¹ → S^{2n+1} → ℂPⁿ（E4.44）⇒ π_1 = 0、π_2 = ℤ、π_i = π_i(S^{2n+1})（i ≥ 3）。"""
    if i <= 1:
        return O
    if i == 2:
        return Z
    return O if n == math.inf else pi(i, 2 * n + 1)


def pi_hp_inf(i: int) -> tuple:
    """ℍP^∞：S³ → S^∞ → ℍP^∞ ⇒ π_i = π_{i−1}(S³)（E4.50）。"""
    return pi(i - 1, 3) if i >= 1 else O


def pi_rp(i: int, n: int) -> tuple:
    """ℝPⁿ（n ≥ 2）：π_1 = ℤ_2，π_i = π_i(Sⁿ)（i ≥ 2，覆疊 P4.1）。"""
    return Zm(2) if i == 1 else (O if i == 0 else pi(i, n))


def pi_so(i: int, n: int) -> tuple:
    """π_i(SO(n))：SO(1) = 點、SO(2) = S¹、SO(3) = ℝP³（萬有覆疊 S³）、SO(4) ≅ S³ × SO(3)（同胚，書外）。"""
    if i == 0:
        return O
    if n == 1:
        return O
    if n == 2:
        return Z if i == 1 else O
    if n == 3:
        return Zm(2) if i == 1 else pi(i, 3)
    if n == 4:
        return Zm(2) if i == 1 else gsum(pi(i, 3), pi(i, 3))
    raise KeyError(n)


def pi_u(i: int, n: int) -> tuple:
    """U(1) = S¹、U(2) ≅ S¹ × S³（同胚，書外）。"""
    if n == 1:
        return Z if i == 1 else O
    if n == 2:
        return gsum(Z if i == 1 else O, pi(i, 3))
    raise KeyError(n)


def pi_classical(G: str, n: int, i: int) -> tuple:
    """穩定範圍（E4.55 的三個纖維叢）：O(n)：i < n−1；U(n)：i < 2n；Sp(n)：i < 4n+2 ⇒ 等於 BOTT。"""
    lim = {"O": n - 1, "U": 2 * n, "Sp": 4 * n + 2}[G]
    if i >= lim:
        raise KeyError((G, n, i))
    return BOTT[(G, i % 8)]


def pi_sp2(i: int) -> tuple:
    return pi_classical("Sp", 2, i)


FIBRATIONS = {
    "hopf": (lambda i: Z if i == 1 else O, lambda i: pi(i, 3), lambda i: pi(i, 2), (r"S^1", r"S^3", r"S^2")),
    "hopf_h": (lambda i: pi(i, 3), lambda i: pi(i, 7), lambda i: pi(i, 4), (r"S^3", r"S^7", r"S^4")),
    "hopf_o": (lambda i: pi(i, 7), lambda i: pi(i, 15), lambda i: pi(i, 8), (r"S^7", r"S^{15}", r"S^8")),
    "cp2": (lambda i: Z if i == 1 else O, lambda i: pi(i, 5), lambda i: pi_cp(i, 2), (r"S^1", r"S^5", r"\mathbb{C}P^2")),
    "cp3": (lambda i: Z if i == 1 else O, lambda i: pi(i, 7), lambda i: pi_cp(i, 3), (r"S^1", r"S^7", r"\mathbb{C}P^3")),
    "cp_inf": (lambda i: Z if i == 1 else O, lambda i: O, lambda i: pi_cp(i, math.inf), (r"S^1", r"S^\infty", r"\mathbb{C}P^\infty")),
    "hp_inf": (lambda i: pi(i, 3), lambda i: O, pi_hp_inf, (r"S^3", r"S^\infty", r"\mathbb{H}P^\infty")),
    "rp2": (lambda i: Zm(2) if i == 0 else O, lambda i: pi(i, 2) if i else O, lambda i: pi_rp(i, 2), (r"S^0", r"S^2", r"\mathbb{R}P^2")),
    "rp3": (lambda i: Zm(2) if i == 0 else O, lambda i: pi(i, 3) if i else O, lambda i: pi_rp(i, 3), (r"S^0", r"S^3", r"\mathbb{R}P^3")),
    "line": (lambda i: Z if i == 0 else O, lambda i: O, lambda i: Z if i == 1 else O, (r"\mathbb{Z}", r"\mathbb{R}", r"S^1")),
    "so3": (lambda i: pi_so(i, 2), lambda i: pi_so(i, 3), lambda i: pi(i, 2), (r"SO(2)", r"SO(3)", r"S^2")),
    "so4": (lambda i: pi_so(i, 3), lambda i: pi_so(i, 4), lambda i: pi(i, 3), (r"SO(3)", r"SO(4)", r"S^3")),
    "u2": (lambda i: pi_u(i, 1), lambda i: pi_u(i, 2), lambda i: pi(i, 3), (r"U(1)", r"U(2)", r"S^3")),
    "sp2": (lambda i: pi(i, 3), pi_sp2, lambda i: pi(i, 7), (r"Sp(1)", r"Sp(2)", r"S^7")),
    "s3_s2_cp": (lambda i: pi(i, 3), lambda i: pi(i, 2), lambda i: pi_cp(i, math.inf), (r"S^3", r"S^2", r"\mathbb{C}P^\infty")),
    "path_s2": (lambda i: pi(i + 1, 2), lambda i: O, lambda i: pi(i, 2), (r"\Omega S^2", r"PS^2", r"S^2")),
}
FIB_IMAX = {"hopf_o": 12, "sp2": 9, "cp2": 12, "cp3": 12, "hopf_h": 12, "path_s2": 11}


def fibration_les(name: str, imax: int = None) -> list:
    """[(i, π_iF, π_iE, π_iB)]，i = imax..0（π_0 當群：離散纖維記成它的點數的循環群，只用來數）。"""
    F, E, B, _ = FIBRATIONS[name]
    imax = FIB_IMAX.get(name, 10) if imax is None else imax
    return [(i, F(i), E(i), B(i)) for i in range(imax, -1, -1)]


def fibration_seq(name: str, imax: int = None) -> list:
    """攤平：π_imax F → π_imax E → π_imax B → π_{imax−1} F → … → π_0 B。"""
    out = []
    for _, f, e, b in fibration_les(name, imax):
        out += [f, e, b]
    return out


def stiefel_conn(field: str, n: int, k: int) -> int:
    """遞迴：V_1(F^k) = S^{dk−1}（(dk−2)-連通）；V_{n−1}(F^{k−1}) → V_n(F^k) → S^{dk−1} 的長正合序列 ⇒ 連通度 = min(纖維, 底空間)。"""
    d = {"R": 1, "C": 2, "H": 4}[field]
    if n == 1:
        return d * k - 2
    return min(stiefel_conn(field, n - 1, k - 1), d * k - 2)


def stiefel_conn_formula(field: str, n: int, k: int) -> int:
    """E4.53：V_n(ℝ^k) (k−n−1)-、V_n(ℂ^k) (2k−2n)-、V_n(ℍ^k) (4k−4n+2)-連通。"""
    return {"R": k - n - 1, "C": 2 * k - 2 * n, "H": 4 * k - 4 * n + 2}[field]


def cp_killing(kmax: int = 4) -> list:
    """從 S² = ℂP¹ 開始殺 π_{≥3}：ℂP^k 在 3..2k 的 π 全 0、第一個非 0 是 π_{2k+1} = ℤ（纖維化 S¹ → S^{2k+1} → ℂP^k）
    ⇒ 貼一個 (2k+2)-胞腔，得到 ℂP^{k+1}。回傳要貼的胞腔維數。"""
    dims = []
    for k in range(1, kmax + 1):
        first = next(i for i in range(3, 2 * k + 3) if pi_cp(i, k) != O)
        assert pi_cp(first, k) == Z
        dims.append(first + 1)
    return dims


# =============================================================================
# 四、Hopf 纖維化（E4.45）
# =============================================================================
def hopf(z0, z1):
    return complex(z0) / complex(z1) if z1 != 0 else complex("inf")


def hopf_s2(z0, z1) -> np.ndarray:
    """(z0, z1) ∈ S³ ↦ (2 z0 z̄1, |z0|² − |z1|²) ∈ S² ⊂ ℝ³（＝ z0/z1 的反立體投影）。"""
    x = 2 * z0 * np.conj(z1)
    return np.array([x.real, x.imag, abs(z0) ** 2 - abs(z1) ** 2])


def w_to_s2(w) -> np.ndarray:
    """ℂ ∪ ∞ → S²：w ↦ (2w, |w|² − 1)/(|w|² + 1)（∞ ↦ 北極）。"""
    if w == complex("inf") or abs(w) == math.inf:
        return np.array([0.0, 0.0, 1.0])
    a = abs(w) ** 2
    return np.array([2 * w.real, 2 * w.imag, a - 1]) / (a + 1)


def hopf_fiber(w, N: int = 120):
    """p⁻¹(w)：(z0, z1) = e^{it}(w, 1)/√(1+|w|²)（w = ∞：(e^{it}, 0)）；t 等分 N 段、首尾相同（N+1 點）。"""
    t = np.linspace(0, 2 * np.pi, N + 1)
    e = np.exp(1j * t)
    if w == complex("inf"):
        return e, 0 * e
    s = math.sqrt(1 + abs(w) ** 2)
    return e * w / s, e / s


def to_r4(z0, z1) -> np.ndarray:
    return np.stack([np.real(z0), np.imag(z0), np.real(z1), np.imag(z1)], axis=-1)


def stereo(p4) -> np.ndarray:
    """從 (z0, z1) = (0, 1)（ℝ⁴ 的 (0,0,1,0)）立體投影：(x1, x2, x4)/(1 − x3)。"""
    p4 = np.asarray(p4, float)
    return p4[..., [0, 1, 3]] / (1 - p4[..., 2:3])


def hopf_fiber_r3(w, N: int = 120) -> np.ndarray:
    return stereo(to_r4(*hopf_fiber(w, N)))


HOPF_RHOS = (1.0, 1.6, 2.6)               # 本系列取的：畫面上的三層環面 T_ρ（ρ 大 → 細、靠近單位圓 T_∞）


def torus_point(rho: float, a: float, b: float) -> np.ndarray:
    """T_ρ 上的點：r0 = ρ/√(1+ρ²)、r1 = 1/√(1+ρ²)、(z0, z1) = (r0 e^{ia}, r1 e^{ib})，立體投影到 ℝ³。"""
    s = math.sqrt(1 + rho * rho)
    return stereo(to_r4(rho / s * np.exp(1j * a), 1 / s * np.exp(1j * b)))


def torus_fibers(rho: float, k: int, N: int = 120, phase: float = 0.0) -> list:
    """T_ρ 上 k 條纖維（θ0 − θ1 = 常數 = phase + 2πj/k，斜率 1）＝ hopf_fiber(ρ e^{i(phase+2πj/k)})。"""
    return [hopf_fiber_r3(rho * np.exp(1j * (phase + 2 * np.pi * j / k)), N) for j in range(k)]


def circle_fit(pts) -> dict:
    """3D 點是不是一個圓：平面（最小奇異值）、中心（平面上最小平方擬合）、半徑偏差。"""
    P = np.asarray(pts, float)[:-1]
    c0 = P.mean(axis=0)
    U, s, Vt = np.linalg.svd(P - c0)
    n = Vt[2]
    e1, e2 = Vt[0], Vt[1]
    x, y = (P - c0) @ e1, (P - c0) @ e2
    A = np.stack([x, y, np.ones_like(x)], axis=1)
    sol = np.linalg.lstsq(A, x * x + y * y, rcond=None)[0]
    cx, cy = sol[0] / 2, sol[1] / 2
    r = math.sqrt(sol[2] + cx * cx + cy * cy)
    rad = np.hypot(x - cx, y - cy)
    return {"center": c0 + cx * e1 + cy * e2, "radius": r, "normal": n, "planarity": float(np.abs((P - c0) @ n).max()),
            "roundness": float(np.abs(rad - r).max())}


def linking_gauss(c1, c2) -> float:
    """Gauss 環繞積分（本檔自己的寫法：每段用端點的梯形近似，與 AP.linking_gauss 的中點法互為對照）。"""
    c1, c2 = np.asarray(c1, float), np.asarray(c2, float)
    d1, d2 = np.diff(c1, axis=0), np.diff(c2, axis=0)
    tot = 0.0
    for a, b in ((c1[:-1], c2[:-1]), (c1[1:], c2[1:]), (c1[:-1], c2[1:]), (c1[1:], c2[:-1])):
        R = a[:, None, :] - b[None, :, :]
        tot += np.sum(np.einsum("ijk,ijk->ij", R, np.cross(d1[:, None, :], d2[None, :, :])) / np.linalg.norm(R, axis=2) ** 3)
    return float(tot / 4 / (4 * np.pi))


def hopf_linking(w1=1.0 + 0j, w2=-1.0 + 0j, N: int = 240) -> dict:
    c1, c2 = hopf_fiber_r3(complex(w1), N), hopf_fiber_r3(complex(w2), N)
    cr = AP.crossings(c1, c2)
    return {"gauss": linking_gauss(c1, c2), "gauss_ap": AP.linking_gauss(c1, c2), "crossings": AP.linking_crossings(c1, c2),
            "n_crossings": len(cr)}


def hopf_invariant_eta() -> dict:
    """η：Hopf 不變量 = 兩條纖維的環繞數（書外，4.B）vs C_η = ℂP² 的 α² = 1·β（AH.cw_cp 的胞腔＋ℂP² 的環）。"""
    lk = hopf_linking()
    cp2 = ACo.cohomology(AH.cw_cp(2))
    ring = 1 if cp2[2] == Z and cp2[4] == Z else None         # ℤ[α]/(α³)：α² 生成 H⁴（A306）
    return {"linking": round(lk["gauss"]), "cup": ring}


def whitehead_square(n: int = 2) -> dict:
    """[ι_n, ι_n]：S^{2n−1} → Sⁿ 黏出 J_2(Sⁿ) 的 2n 胞腔；H = α² 的係數。
    算法一：James（ACo.james(n, 2)：e₁·e₁ = c·e₂）；算法二：Sⁿ×Sⁿ 裡 (a+b)² = a² + ab + ba + b² = (1 + (−1)^{n·n}) ab。"""
    c1 = ACo.james(n, 2)[(1, 1)]
    c2 = 1 + (-1) ** (n * n)
    return {"james": c1, "expand": c2}


# =============================================================================
# 五、胞腔與 π_n
# =============================================================================
def wedge_pi(attach) -> tuple:
    """E4.29：X = ⋁ Sⁿ_α ∪ e^{n+1}_β，attach = 每個 β 一行（[φ_β] 在 ⊕ℤ 的座標）⇒ π_n(X) = ⊕ℤ / ⟨[φ_β]⟩（AH 自己的 Smith）。"""
    M = AH.Z(attach)
    return AH.cokernel(M.T)


def wedge_pi_sympy(attach) -> tuple:
    M = AH.Z(attach).T
    diag = [d for d in AH.smith_sympy_diag(M) if d]
    return AH.group(M.shape[0] - len(diag), diag)


def hurewicz_cells(attach, n: int = 2) -> tuple:
    """同一個 X 的胞腔同調 H_n（AH.ChainComplex，d_{n+1} = 黏貼映射的度數矩陣）。"""
    M = AH.Z(attach).T
    a, b = M.shape
    dims = [1] + [0] * (n - 1) + [a, b]
    return AH.ChainComplex(dims, {n + 1: M} if a and b else {}).groups()[n]


def _laurent_mul(p, q):
    return [sum(p[i] * q[k - i] for i in range(len(p)) if 0 <= k - i < len(q)) for k in range(len(p) + len(q) - 1)]


def laurent_quotient(coeffs) -> dict:
    """ℤ[t^{±1}]/(p)，p = Σ coeffs[k] t^k（4.2 X10、E4.35）。π′_n = π_n/(t−1) = ℤ/p(1)；
    有限生成 ⟺ p ≠ 0 且最高、最低係數都是 ±1（此時秩 = 次數差）；常數 c：ℤ_c[t^{±1}]（不是有限生成）。"""
    c = list(coeffs)
    while c and c[-1] == 0:
        c.pop()
    lo = next(k for k, x in enumerate(c) if x)
    c = c[lo:]
    p1 = sum(c)
    deg = len(c) - 1
    fg = abs(c[0]) == 1 and abs(c[-1]) == 1
    if deg == 0:
        desc = r"\mathbb{Z}_{" + str(abs(c[0])) + r"}[t^{\pm1}]" if abs(c[0]) > 1 else "0"
    elif fg:
        desc = gtex((deg, ()))
    elif deg == 1:
        a, b = c[1], c[0]                                     # a t + b = 0 ⇒ t = −b/a
        desc = r"\mathbb{Z}[\frac{1}{" + str(abs(a)) + "}]" if abs(b) == 1 else r"\mathbb{Z}[t^{\pm1}]/(p)"
    else:
        desc = r"\mathbb{Z}[t^{\pm1}]/(p)"
    return {"p(1)": p1, "pi_prime": Zm(abs(p1)) if p1 else Z, "fg": fg, "rank": deg if fg else None, "tex": desc}


def laurent_eval_check(coeffs, N: int = 6) -> dict:
    """第二種算法（一次多項式 a t + b，gcd(a,b) = 1）：t ↦ r = −b/a 的求值 ℤ[t^{±1}] → ℚ，核 = (p)；
    像 = ℤ[1/a, 1/b] 的子環 ⇒ 有限生成 ⟺ |a| = |b| = 1。檢查：像裡有 1/|a|^k（k ≤ N）時 |a| > 1 ⇒ 不是有限生成；
    π′：像 / (r − 1)·像 的階 = |p(1)| / gcd(...)：直接數 ℤ/(a+b)。"""
    b, a = coeffs[0], coeffs[1]
    r = Fraction(-b, a)
    elems = {r ** k for k in range(-N, N + 1)}
    denoms = {x.denominator for x in elems}
    fg = max(denoms) == 1 and all(x.numerator in (1, -1) for x in elems)
    return {"root": r, "max_denominator": max(denoms), "fg": fg, "pi_prime_order": abs(a + b)}


def cover_window(N: int = 3) -> int:
    """E4.27：S¹ ∨ Sⁿ 的萬有覆疊＝ℝ，每個整數掛一顆 Sⁿ；窗口 [−N, N] 裡的球數。"""
    return len(range(-N, N + 1))


def wedge_pi3_rank(k: int) -> int:
    return k * (k + 1) // 2


def wedge_pi3_count(k: int) -> int:
    """E4.52：π_3(⋁_k S²) 的基 = k 個 Hopf 映射（π_3(∏S²) = ⊕π_3(S²)）＋ ∏S² 的 4 胞腔 e²_α×e²_β（α < β）的黏貼映射：逐一數。"""
    hopf_maps = sum(1 for _ in range(k))
    cells4 = sum(1 for a in range(k) for b in range(k) if a < b)
    return hopf_maps + cells4


def moore_pi(m: int, n: int) -> tuple:
    """M(ℤ_m, n) = Sⁿ ∪_m e^{n+1}：π_n = ℤ/m（E4.29）。"""
    return wedge_pi([[m]])


def e435_homology(n: int = 2) -> list:
    """E4.35：X = (S¹ ∨ Sⁿ) ∪ e^{n+1}，黏貼 2t − 1：胞腔邊界的度數 2 − 1 = 1 ⇒ H_*(X) = H_*(S¹)。"""
    dims = [1, 1] + [0] * (n - 2) + [1, 1]
    return AH.ChainComplex(dims, {n + 1: [[2 - 1]]}).groups()


# =============================================================================
# 六、Whitehead 定理、胞腔逼近、CW 逼近
# =============================================================================
@functools.lru_cache(maxsize=None)
def rp_action_sign(n: int) -> dict:
    """ℝPⁿ：π_1 = ℤ_2 的生成元在 π_n(ℝPⁿ) = π_n(Sⁿ) = ℤ 上乘以對蹠映射的度數（4.2 X2）。
    算法一：det(−I_{n+1})；算法二：保持定向 ⟺ ℝPⁿ 可定向 ⟺ H_n(ℝPⁿ;ℤ) = ℤ（AH 的胞腔鏈）；
    算法三（只 n ≤ 3，較慢）：交叉多胞形上的鏈映射（AH.chain_degree）；n > 3 時 "chain" = None。"""
    d1 = AH.chain_degree(n, list(range(n + 1)), [-1] * (n + 1)) if n <= 3 else None
    d2 = int(round(np.linalg.det(-np.eye(n + 1))))
    d3 = 1 if canon(AH.cw_rp(n).groups()[n]) == Z else -1
    return {"chain": d1, "det": d2, "orient": d3}


def torus_homology(n: int) -> dict:
    """Tⁿ（K(ℤⁿ,1)）：秩 C(n, i)（Künneth）vs 胞腔張量積（AH：S¹ 的胞腔鏈複形 n 次張量）。"""
    C = AH.cw_circle()
    for _ in range(n - 1):
        C = C.tensor(AH.cw_circle())
    return {"binomial": [math.comb(n, i) for i in range(n + 1)], "cells": [g[0] for g in C.groups()],
            "groups": [canon(g) for g in C.groups()]}


def _kunneth(HA, HB, N) -> list:
    out = []
    for n in range(N + 1):
        G = O
        for i in range(n + 1):
            if i < len(HA) and n - i < len(HB):
                G = gsum(G, tensor(HA[i], HB[n - i]))
            if i < len(HA) and n - i - 1 >= 0 and n - i - 1 < len(HB):
                G = gsum(G, tor(HA[i], HB[n - i - 1]))
        out.append(canon(G))
    return out


def rp2_vs_s2rpinf(N: int = 5) -> dict:
    """ℝP² 與 S²×ℝP^∞（π_* 同構，H_* 不同）：H_0..H_N。S²×ℝP^∞：Künneth（Tor 項）vs 胞腔張量積（AH：S² ⊗ ℝP^{N+2}）。"""
    rp2 = [canon(g) for g in AH.cw_rp(2).groups()] + [O] * (N - 2)
    hr = [canon(g) for g in AH.cw_rp(N + 2).groups()]
    k = _kunneth([Z, O, Z], hr, N)
    t = [canon(g) for g in AH.cw_sphere(2).tensor(AH.cw_rp(N + 2)).groups()][:N + 1]
    return {"rp2": rp2[:N + 1], "kunneth": k, "tensor": t}


def mobius_pi1(N: int = 400, R: float = 1.6, w: float = 0.5) -> dict:
    """Möbius 帶 ≃ 中心圓：中心圓的包含在 π_1 上是 ×1、邊界圓是 ×2（E4.43 的帶子；繞 z 軸的繞數 = 收縮到中心圓後的度數）。
    算法一：數值繞數（AP.winding_unwrap）；算法二：胞腔（中心圓 1 個 1-胞腔、邊界 = 2 條半邊都蓋中心圓一次 ⇒ 2）。"""
    u = np.linspace(0, 2 * np.pi, N + 1)
    core = np.exp(1j * u)
    ub = np.linspace(0, 4 * np.pi, 2 * N + 1)                 # 邊界：u 走 4π 才回原點
    bd = (R + w * np.cos(ub / 2)) * np.exp(1j * ub) / R
    return {"core": round(AP.winding_unwrap(core)), "boundary": round(AP.winding_unwrap(bd)), "boundary_cells": 1 + 1}


GRID_SCALE, GRID_WIGGLE = 4.5, 0.2


def GRID_F(s, t):
    """L4.10 示意用的 f: I² → e² ≅ ℝ²（本系列取的）：f = 4.5·(s − ½, t − ½) + 0.2·(sin 2πt, sin 2πs)。"""
    return np.stack([GRID_SCALE * (s - 0.5) + GRID_WIGGLE * np.sin(2 * np.pi * t),
                     GRID_SCALE * (t - 0.5) + GRID_WIGGLE * np.sin(2 * np.pi * s)], axis=-1)


GRID_LIP = GRID_SCALE + 2 * np.pi * GRID_WIGGLE           # ‖Df‖ ≤ 4.5 + 0.4π（Lipschitz 常數的上界）


def _cube_min_max(N, M):
    """每個方格上 |f| 的樣本最小、最大值（M×M 個樣本點）＋誤差界 L·h/√2。"""
    h = 1.0 / (N * (M - 1))
    lo, hi = np.zeros((N, N)), np.zeros((N, N))
    g = np.linspace(0, 1, M)
    for i in range(N):
        for j in range(N):
            S, T = np.meshgrid((i + g) / N, (j + g) / N, indexing="ij")
            r = np.linalg.norm(GRID_F(S, T), axis=-1)
            lo[i, j], hi[i, j] = r.min(), r.max()
    return lo, hi, GRID_LIP * h / math.sqrt(2)


@functools.lru_cache(maxsize=None)
def cellular_grid(N: int = 18, M: int = 21) -> dict:
    """L4.10 的網格（Hatcher 的 B_1 ⊂ B_2：半徑 1、2）：K_1 = 碰到 f⁻¹(B_1) 的方格、K_2 = 碰到 K_1 的方格（含只碰一角）。
    證書：方格上 |f| 的樣本最小 < 1 ⇒ 碰到；樣本最小 − 誤差 ≥ 1 ⇒ 沒碰到；兩者都不是就 None（check() 要求沒有 None）。
    另檢查：方格直徑 × L < 1/2（書上「|f(x) − f(y)| < 1/2」）、K_2 上 |f| < 2（K_2 ⊂ f⁻¹(B_2)）。"""
    lo, hi, err = _cube_min_max(N, M)
    meets = np.where(lo < 1, True, np.where(lo - err >= 1, False, None))
    K1 = sorted((i, j) for i in range(N) for j in range(N) if meets[i, j] is True)
    S1 = set(K1)
    K2 = sorted((i, j) for i in range(N) for j in range(N) if any((i + a, j + b) in S1 for a in (-1, 0, 1) for b in (-1, 0, 1)))
    k2max = max(hi[i, j] + err for i, j in K2)
    return {"N": N, "K1": K1, "K2": K2, "n_K1": len(K1), "n_K2": len(K2), "undecided": int(sum(1 for x in meets.ravel() if x is None)),
            "diam_lip": GRID_LIP * math.sqrt(2) / N, "K2_max": float(k2max)}


def grid_preimage_curve(r: float, n: int = 96) -> np.ndarray:
    """f⁻¹(∂B_r) ⊂ I²（f = GRID_F 近似相似變換，對 (½, ½) 是星形）：每個方向二分法解 |f(½ + ρ(cos φ, sin φ))| = r；回傳 (n+1)×2，首尾相同。"""
    out = []
    for ph in np.linspace(0, 2 * np.pi, n + 1):
        d = np.array([math.cos(ph), math.sin(ph)])
        lo, hi = 0.0, 0.5
        for _ in range(60):
            mid = (lo + hi) / 2
            x = 0.5 + mid * d
            if np.linalg.norm(GRID_F(x[0], x[1])) < r:
                lo = mid
            else:
                hi = mid
        out.append(0.5 + lo * d)
    return np.array(out)


def grid_pl_image(N: int = 18, cells=None) -> list:
    """K_1（或給定的方格）的 PL 化：每個方格沿 (i,j)–(i+1,j+1) 切成兩個三角形，頂點的像 f(v)；回傳 [三角形的三個像點 (2D)]。"""
    G = cellular_grid(N)
    cells = G["K1"] if cells is None else cells
    tris = []
    for i, j in cells:
        v = {(a, b): GRID_F((i + a) / N, (j + b) / N) for a in (0, 1) for b in (0, 1)}
        tris.append([v[(0, 0)], v[(1, 0)], v[(1, 1)]])
        tris.append([v[(0, 0)], v[(1, 1)], v[(0, 1)]])
    return tris


def _slerp_arc(a, b, n=24):
    om = math.acos(max(-1.0, min(1.0, float(a @ b))))
    if om < 1e-12:
        return np.array([a] * n)
    t = np.linspace(0, 1, n)[:, None]
    return (np.sin((1 - t) * om) * a + np.sin(t * om) * b) / math.sin(om)


@functools.lru_cache(maxsize=None)
def pl_sphere_curve(n: int = 16) -> dict:
    """A405 的白板例：f: S¹ → S²（一條繞來繞去的曲線，本系列取的）在 n 個點取樣，PL 化成 n 段大圓弧；找一個沒被碰到的點 p。
    算法一：p 到每段大圓弧的精確球面距離（投影到弧所在的大圓、夾在端點之間）；算法二：每段弧密集取樣的最近距離。"""
    s = np.linspace(0, 1, n, endpoint=False)
    th = 2 * np.pi * s
    lat = 0.55 * np.sin(3 * th)
    V = np.stack([np.cos(lat) * np.cos(th), np.cos(lat) * np.sin(th), np.sin(lat)], axis=1)
    k = np.arange(400) + 0.5                                  # Fibonacci 球面上的候選點
    phi = np.arccos(1 - 2 * k / 400)
    gold = np.pi * (3 - math.sqrt(5))
    C = np.stack([np.sin(phi) * np.cos(gold * k), np.sin(phi) * np.sin(gold * k), np.cos(phi)], axis=1)

    def exact(p):
        best = math.inf
        for a, b in zip(V, np.roll(V, -1, axis=0)):
            nrm = np.cross(a, b)
            nrm /= np.linalg.norm(nrm)
            q = p - (p @ nrm) * nrm
            if np.linalg.norm(q) > 1e-12:
                q /= np.linalg.norm(q)
                ab = math.acos(np.clip(a @ b, -1, 1))
                if abs(math.acos(np.clip(a @ q, -1, 1)) + math.acos(np.clip(q @ b, -1, 1)) - ab) < 1e-9:
                    best = min(best, math.acos(np.clip(p @ q, -1, 1)))
                    continue
            best = min(best, math.acos(np.clip(p @ a, -1, 1)), math.acos(np.clip(p @ b, -1, 1)))
        return best

    p = max(C, key=exact)
    d1 = exact(p)
    d2 = min(float(np.min(np.arccos(np.clip(_slerp_arc(a, b, 200) @ p, -1, 1)))) for a, b in zip(V, np.roll(V, -1, axis=0)))
    return {"vertices": V, "p": p, "dist_exact": d1, "dist_sampled": d2}


def pl_sphere_polyline(n: int = 16, per: int = 7) -> np.ndarray:
    """pl_sphere_curve(n) 的 n 段大圓弧，每段 per 個點（含起點），首尾相同：(n·per+1)×3（n = 16、per = 7 → 113 點，畫圖用）。"""
    V = pl_sphere_curve(n)["vertices"]
    pts = [_slerp_arc(a, b, per + 1)[:-1] for a, b in zip(V, np.roll(V, -1, axis=0))]
    P = np.concatenate(pts)
    return np.concatenate([P, P[:1]])


def cw_conn_pair(cell_dims, n: int) -> bool:
    """C4.12：X − A 的胞腔維數都 > n ⇒ (X, A) n-連通。"""
    return all(d > n for d in cell_dims)


# =============================================================================
# 七、Hurewicz、K(G,n)、上同調的表示
# =============================================================================
def hurewicz_examples() -> dict:
    """第一個非 0 的 π_n 與 H_n（T4.32）：π 由 E4.29／表／覆疊算，H 由 AH 的胞腔鏈複形算。"""
    out = {}
    out["M(Z6,3)"] = (moore_pi(6, 3), canon(AH.cw_moore(6, 3).groups()[3]))
    out["S2 的 n=2"] = (pi(2, 2), canon(AH.cw_sphere(2).groups()[2]))
    out["S2 的 n=3"] = (pi(3, 2), canon(AH.cw_sphere(2).groups()[3]) if len(AH.cw_sphere(2).groups()) > 3 else O)
    out["RP2：π_2 vs H_2(S^2) vs H_2(RP^2)"] = (pi_rp(2, 2), canon(AH.cw_sphere(2).groups()[2]), canon(AH.cw_rp(2).groups()[2]))
    out["CP2 的 n=2"] = (pi_cp(2, 2), canon(AH.cw_cp(2).groups()[2]))
    return out


def kg1_examples() -> dict:
    """K(G,1)：H_1 = G^{ab}（n = 1 的 Hurewicz，A215）。算法一：胞腔 H_1（AH）；算法二：AP 交換化或直接寫出的 G^{ab}。"""
    N = 7
    out = {
        "S1": (canon(AH.cw_circle().groups()[1]), Z),
        "T3": (canon(AH.cube_complex("T3").groups()[1]), (3, ())),
        "RPinf": (canon(AH.cw_rp(N).groups()[1]), Zm(2)),
        "L5inf": (canon(AH.cw_lens(5, 4).groups()[1]), Zm(5)),
        "M2": (canon(AH.cw_surface(2).groups()[1]), canon(tuple(_ab(AP.abelianize([AP.surface_relator(2)], AP.surface_gens(2)))))),
    }
    return out


def _ab(x):
    return (x[0], tuple(x[1]))


def rep_examples() -> dict:
    """T4.57：⟨X, K(G,n)⟩ = Hⁿ(X;G)：直接上同調（ACo.cohomology）vs UCT（ACo.uct）。"""
    out = {}
    for nm, C, n, m in (("<T2,S1>", AH.cw_surface(1), 1, 0), ("<RP2,CPinf>", AH.cw_rp(2), 2, 0), ("<RP3,CPinf>", AH.cw_rp(3), 2, 0),
                        ("<RP2,RPinf>", AH.cw_rp(2), 1, 2)):
        out[nm] = (canon(ACo.cohomology(C, m)[n]), canon(ACo.uct(C, m)[n]))
    return out


def maps_to_spheres() -> dict:
    """4.3 X5：n 維 CW 複形 X：[X, Sⁿ] = Hⁿ(X;ℤ)（直接 vs UCT）。"""
    out = {}
    for nm, C, n in (("[T2,S2]", AH.cw_surface(1), 2), ("[RP2,S2]", AH.cw_rp(2), 2), ("[RP3,S3]", AH.cw_rp(3), 3),
                     ("[K,S2]", AH.cw_klein(), 2)):
        out[nm] = (canon(ACo.cohomology(C)[n]), canon(ACo.uct(C)[n]))
    return out


def x431(N: int = 7) -> dict:
    """4.3 X1：ℝP^∞ → ℂP^∞（H² 的生成元的拉回）：H̃_*(ℝP^∞) 只在奇數維非 0、H̃_*(ℂP^∞) 只在偶數維 ⇒ 在 H̃_* 上為 0；
    H²(ℝP^∞;ℤ) = ℤ_2 ≠ 0（= Ext(H_1, ℤ)）。"""
    H = [canon(g) for g in AH.cw_rp(N).groups()]
    even_zero = all(H[k] == O for k in range(2, N, 2))
    return {"H_even_RPinf": even_zero, "H2": canon(ACo.cohomology(AH.cw_rp(N))[2]), "Ext": canon(ACo.ext_group(H[1]))}


def z2_mul(p: dict, q: dict) -> dict:
    """𝔽_2[x, y] 的乘法：多項式 = {(a, b): 1}（係數 mod 2）。"""
    out = {}
    for (a, b) in p:
        for (c, d) in q:
            k = (a + c, b + d)
            out[k] = out.get(k, 0) ^ 1
    return {k: 1 for k, v in out.items() if v}


def gamma_powers(k: int = 0, mmax: int = 4) -> list:
    """γ = x^{2k}(x²y + xy²) 的冪 γ^m 的項數（都 > 0：在多項式環 𝔽_2[x,y] 裡），m = 1..mmax。"""
    g = {(2 * k + 2, 1): 1, (2 * k + 1, 2): 1}
    out, cur = [], {(0, 0): 1}
    for _ in range(mmax):
        cur = z2_mul(cur, g)
        out.append(len(cur))
    return out


def kz3_mod_p_betti(p: int) -> list:
    """K(ℤ,3) 的 H^i(;ℤ_p) 維數（i = 0..12），由書的整數同調表 + UCT：秩 + #(p | 撓 at i) + #(p | 撓 at i−1)。"""
    out = []
    for i, G in enumerate(K_Z3_HOMOLOGY):
        a = G[0] + sum(1 for t in G[1] if t % p == 0)
        b = sum(1 for t in K_Z3_HOMOLOGY[i - 1][1] if t % p == 0) if i else 0
        out.append(a + b)
    return out


def _poincare_free(gens_even_poly, gens_odd_ext, dmax) -> list:
    """多項式生成元（度數）⊗ 外代數生成元（度數）的 Poincaré 級數係數 0..dmax。"""
    c = [1] + [0] * dmax
    for d in gens_even_poly:
        for k in range(d, dmax + 1):
            c[k] += c[k - d]
    for d in gens_odd_ext:
        c = [c[k] + (c[k - d] if k >= d else 0) for k in range(dmax + 1)]
    return c


def poincare_mod2_kz3(dmax: int = 12) -> list:
    """H*(K(ℤ,3);ℤ_2) = ℤ_2[x_3, x_5, x_9, x_17, …]（書 p. 404，Serre）。"""
    return _poincare_free([2 ** i + 1 for i in range(1, 6)], [], dmax)


def poincare_mod3_kz3(dmax: int = 12) -> list:
    """書外（Cartan）：H*(K(ℤ,3);ℤ_3) 在 ≤ 12 維 = Λ[x_3, y_7] ⊗ ℤ_3[z_8]（下一個生成元在 19 維以上）。"""
    return _poincare_free([8], [3, 7], dmax)


# =============================================================================
# 八、Postnikov 與阻礙
# =============================================================================
def postnikov_stages(pis: dict, nmax: int, imax: int = None) -> dict:
    """pis = {i: π_i(X)}；X_n 保留 π_{i ≤ n}、殺掉 π_{i > n}（E4.16）。回傳 {n: [π_1(X_n), …, π_imax(X_n)]}。"""
    imax = max(pis) if imax is None else imax
    return {n: [pis.get(i, O) if i <= n else O for i in range(1, imax + 1)] for n in range(1, nmax + 1)}


def s2_tower(nmax: int = 4, imax: int = 4) -> dict:
    return postnikov_stages({i: pi(i, 2) for i in range(1, imax + 1)}, nmax, imax)


def k_invariant_group_s2() -> tuple:
    """k_2 ∈ H⁴(X_2; π_3 S²) = H⁴(ℂP^∞; ℤ)（ℂP^∞ 的 4 維上同調只看 5-骨架以內：ℂP³）。"""
    return canon(ACo.cohomology(AH.cw_cp(3))[4])


def s3_cpinf_vs_s2(imax: int = 12) -> dict:
    """E4.51：S² 與 S³×ℂP^∞ 的 π_i 一樣（P4.2 的乘積），H_* 不一樣（H_3：0 vs ℤ；Künneth vs 胞腔張量積）。"""
    same_pi = all(same(pi(i, 2), gsum(pi(i, 3), pi_cp(i, math.inf))) for i in range(1, imax + 1))
    H = [canon(g) for g in AH.cw_sphere(3).tensor(AH.cw_cp(3)).groups()][:5]
    Hk = _kunneth([Z, O, O, Z], [Z, O, Z, O, Z, O, Z], 4)
    return {"same_pi": same_pi, "H_S3xCP": H, "H_kunneth": Hk, "H_S2": [Z, O, Z, O, O]}


def obstruction_disk(d: int, N: int = 801) -> dict:
    """S¹ →(z^d) S¹ 延拓到 D²：阻礙 = d ∈ H²(D², S¹; ℤ) = ℤ。算法一：胞腔（黏貼映射度數 1 × d）；算法二：數值繞數。"""
    z = np.exp(1j * d * np.linspace(0, 2 * np.pi, N))
    return {"cell": 1 * d, "winding": round(AP.winding_unwrap(z))}


def obstruction_rp2(d: int, N: int = 801) -> dict:
    """ℝP¹ →(度數 d) S¹ 延拓到 ℝP²：2-胞腔的黏貼映射繞 ℝP¹ 兩次 ⇒ 合成的度數 = 2d（胞腔阻礙）；數值：z ↦ z^{2d}。
    另：H²(ℝP², ℝP¹; ℤ) = ℤ（相對胞腔上鏈），阻礙類 = 2d。"""
    z = np.exp(1j * 2 * d * np.linspace(0, 2 * np.pi, N))
    C = AH.cw_rp(2)
    rel = C.relative({0: [0], 1: [0]})
    return {"cell": 2 * d, "winding": round(AP.winding_unwrap(z)), "H2_rel": canon(ACo.cohomology(rel)[2])}


# =============================================================================
# 九、穩定莖
# =============================================================================
def p_ruler(p: int, imax: int = 19) -> dict:
    """p. 387：ℤ_{p^{m+1}} ⊂ ₚπ^s_{2j(p−1)−1}，p^m ∥ j（p 奇）。回傳 {維數: p 部分的階}。"""
    out = {}
    j = 1
    while 2 * j * (p - 1) - 1 <= imax:
        m = 0
        while j % p ** (m + 1) == 0:
            m += 1
        out[2 * j * (p - 1) - 1] = p ** (m + 1)
        j += 1
    return out


def ruler_vs_table(imax: int = 19) -> dict:
    """每個奇質數 p ≤ imax+1：表的 p 部分的最大循環因子 vs 尺；回傳不由尺說明的 p 部分（應只有 3 在 10、13 維：β_1、α_1β_1）。"""
    extra = {}
    for p in (3, 5, 7, 11, 13, 17, 19):
        ru = p_ruler(p, imax)
        for i in range(1, imax + 1):
            got = [p ** a for a in p_part(STABLE_STEMS[i], p)]
            want = [ru[i]] if i in ru else []
            if got != want:
                extra[(p, i)] = (got, want)
    return extra


def _bernoulli(n: int) -> Fraction:
    B = [Fraction(1)]
    for m in range(1, n + 1):
        B.append(-sum(math.comb(m + 1, k) * B[k] for k in range(m)) / (m + 1))
    return B[n]


def im_j_order(k: int) -> int:
    """（書外）Im J ⊂ π^s_{4k−1} 的階 = B_{2k}/4k 的分母（Adams）。"""
    return (_bernoulli(2 * k) / (4 * k)).denominator


def im_j_formula(k: int) -> int:
    """第二種：2 部分 2^{ν_2(4k)+1}（二進尺）× 每個 (p−1) | 2k 的奇質數 p 的 p^{ν_p(k)+1}（p 進尺）。"""
    v2 = 0
    while (4 * k) % 2 ** (v2 + 1) == 0:
        v2 += 1
    out = 2 ** (v2 + 1)
    for p in range(3, 2 * k + 2, 2):
        if all(p % q for q in range(2, int(p ** 0.5) + 1)) and (2 * k) % (p - 1) == 0:
            vp = 0
            while k % p ** (vp + 1) == 0:
                vp += 1
            out *= p ** (vp + 1)
    return out


def eta_cubed() -> dict:
    """η³ 是 2 階元（2η = 0），而 ℤ_24、ℤ_8 都只有一個 2 階元：m/2 ⇒ ℤ_24 裡 η³ = 12ν、₂π^s_3 = ℤ_8 裡 η³ = 4ν。"""
    def order2(m):
        return [x for x in range(1, m) if (2 * x) % m == 0]
    return {"Z24": order2(order(STABLE_STEMS[3])), "Z8": order2(2 ** p_part(STABLE_STEMS[3], 2)[0])}


def graded_sign(i: int, j: int) -> int:
    return (-1) ** (i * j)


# =============================================================================
# 十、畫面上的數字
# =============================================================================
@functools.lru_cache(maxsize=None)
def screen_numbers() -> dict:
    S = {}
    pat = table_patterns()
    S["A401"] = {
        "π_i(S^2), i=1..6": [pi_tex(i, 2) for i in range(1, 7)],
        "表的範圍 (imax, nmax)": (IMAX, NMAX),
        "對角線以下的 0 的格數": len(pat["below"]),
        "第 1 列 i≥2 的 0 的格數": len(pat["row1"]),
        "第 2、3 列相同的 i": (pat["row23"][0], pat["row23"][-1]),
        "π_i(S^4)=π_{i-1}(S^3)⊕π_i(S^7)：i=7,10": (pi_tex(7, 4), pi_tex(10, 4)),
        "書的寫法 vs 不變因子": [(book_tex(PI_SPHERES_BOOK[4][6]), pi_tex(7, 4)), (book_tex(PI_SPHERES_BOOK[4][9]), pi_tex(10, 4))],
        "對角線之上的無限格 (i,n)": pat["infinite"],
    }
    S["A402"] = {
        "RP^n 上 π_1 的作用 (−1)^{n+1}，n=2..6": tuple(rp_action_sign(n)["det"] for n in range(2, 7)),
        "T^3 的 H_*": htex(torus_homology(3)["groups"]),
        "π_n(S^2×T^3)=π_n(S^2)，n=2..6": [pi_tex(n, 2) for n in range(2, 7)],
        "4.2 X2：作用平凡的 n（n=2..6）": tuple(n for n in range(2, 7) if rp_action_sign(n)["det"] == 1),
    }
    S["A403"] = {
        "F_2 的 ab 與 ba（約化後）": (AP.reduce("ab"), AP.reduce("ba")),
        "π_i(D^3,S^2)=π_{i-1}(S^2)，i=1..6": ["0"] + [pi_tex(i - 1, 2) for i in range(2, 7)],
        "(D^3,S^2) 的連通度": 2,
    }
    rr = rp2_vs_s2rpinf(5)
    mb = mobius_pi1()
    S["A404"] = {
        "Möbius：中心圓、邊界圓在 π_1 上乘": (mb["core"], mb["boundary"]),
        "RP2 的 H_0..H_5": htex(rr["rp2"]),
        "S2×RPinf 的 H_0..H_5": htex(rr["kunneth"]),
        "兩者的 π_1": gtex(Zm(2)),
    }
    G = cellular_grid()
    pl = pl_sphere_curve()
    S["A405"] = {
        "網格 N（方格邊長 1/N）": G["N"],
        "K_1、K_2 的方格數": (G["n_K1"], G["n_K2"]),
        "方格直徑×L（< 1/2）": round(G["diam_lip"], 3),
        "K_2 上 |f| 的上界（< 2）": round(G["K2_max"], 2),
        "PL 曲線的段數": len(pl["vertices"]),
        "漏掉的點到 PL 曲線的球面距離": round(pl["dist_exact"], 2),
        "C4.12：(CP3, CP2) 的連通度": 5,
        "π_i(CP^2)，i=2..5": [gtex(pi_cp(i, 2)) for i in range(2, 6)],
        "π_5(CP^3)": gtex(pi_cp(5, 3)),
    }
    S["A406"] = {
        "從 S^2 殺 π_{≥3}：要貼的胞腔維數": tuple(cp_killing(4)),
        "X_2 = CP^∞ 的 π_1..π_4": [gtex(pi_cp(i, math.inf)) for i in range(1, 5)],
        "Whitehead 塔 Z_2 = S^3 的 π_1..π_6": [pi_tex(i, 3) for i in range(1, 7)],
        "S^2 的 π_3..π_6": [pi_tex(i, 2) for i in range(3, 7)],
    }
    grid = {n: [(i, freudenthal(i, n)) for i in range(n, min(2 * n, IMAX))] for n in range(2, 7)}
    S["A407"] = {
        "Freudenthal 格子 n=2..6：(i, 種類)": grid,
        "π_3(S^2) → π_4(S^3)": (pi_tex(3, 2), pi_tex(4, 3), freudenthal(3, 2)),
        "π_7(S^4) → π_8(S^5)": (pi_tex(7, 4), pi_tex(8, 5), freudenthal(7, 4)),
        "穩定對角線 k=0..4": [gtex(STABLE_STEMS[k]) for k in range(5)],
        "從 n=k+2 起穩定，k=0..4": tuple(stable_from(k) for k in range(5)),
        "π_n(S^n)": gtex(Z),
    }
    S["A408"] = {
        "S2∨S2∪e3 沿 (2,4)：π_2": gtex(wedge_pi([[2, 4]])),
        "Smith 對角": tuple(AH.smith(AH.Z([[2], [4]])).diag),
        "覆疊窗口 [−3,3] 的球數": cover_window(3),
        "M(Z_m,n) 的 π_n，m=2..5": [gtex(moore_pi(m, 2)) for m in range(2, 6)],
        "π_n(⋁_3 S^n) 的秩": 3,
    }
    xs = [((-1, 2), r"2t-1"), ((1, 1), r"t+1"), ((-1, 1), r"t-1"), ((3,), "3")]
    S["A409"] = {
        "M(Z6,3)：π_3, H_3": tuple(gtex(g) for g in hurewicz_examples()["M(Z6,3)"]),
        "S^2：π_3, H_3": (pi_tex(3, 2), "0"),
        "RP^2：π_2, H_2(S^2), H_2(RP^2)": tuple(gtex(g) for g in hurewicz_examples()["RP2：π_2 vs H_2(S^2) vs H_2(RP^2)"]),
        "4.2 X10：(p, p(1), π'_n, π_n, 有限生成)": [(t, laurent_quotient(c)["p(1)"], gtex(laurent_quotient(c)["pi_prime"]),
                                                   laurent_quotient(c)["tex"], laurent_quotient(c)["fg"]) for c, t in xs],
        "E4.35 胞腔邊界的度數": 2 - 1,
        "E4.35 的 H_*": htex([canon(g) for g in e435_homology(2)]),
    }
    S["A410"] = {
        "π_i(CP^∞)，i=1..5": [gtex(pi_cp(i, math.inf)) for i in range(1, 6)],
        "π_i(HP^∞)，i=4..7": [gtex(pi_hp_inf(i)) for i in range(4, 8)],
        "π_i(RP^3)，i=1..6": [gtex(pi_rp(i, 3)) for i in range(1, 7)],
        "ℝ→S^1：π_1E, π_1B, π_0F": ("0", gtex(Z), gtex(Z)),
    }
    lk = hopf_linking()
    S["A411"] = {
        "兩條纖維的環繞數": abs(round(lk["gauss"])),
        "Gauss 積分（數值）": round(abs(lk["gauss"]), 3),
        "投影的交叉點數": lk["n_crossings"],
        "T_ρ 的 ρ（畫面上的三層環面）": HOPF_RHOS,
        "π_i(S^3)=π_i(S^2)，i=3..12": [pi_tex(i, 3) for i in range(3, IMAX + 1)],
        "X31：π_7(S^4)": pi_tex(7, 4),
        "S^2 與 S^3×CP^∞ 的 H_3": ("0", gtex(Z)),
    }
    S["A412"] = {
        "π_3(S^2∨S^2) 的秩": wedge_pi3_rank(2),
        "k 顆 S^2：秩 k(k+1)/2，k=1..5": tuple(wedge_pi3_rank(k) for k in range(1, 6)),
        "[ι_2,ι_2] 的 Hopf 不變量": whitehead_square(2)["james"],
        "Bott π_i O，i=0..7": [gtex(BOTT[("O", i)]) for i in range(8)],
        "Bott π_i U，i=0..7": [gtex(BOTT[("U", i)]) for i in range(8)],
        "Bott π_i Sp，i=0..7": [gtex(BOTT[("Sp", i)]) for i in range(8)],
        "V_2(R^4) 的連通度": stiefel_conn("R", 2, 4),
        "V_n(R^k) 的連通度 (n,k)=(1,3),(2,3),(2,4),(3,5)": tuple(stiefel_conn("R", n, k) for n, k in ((1, 3), (2, 3), (2, 4), (3, 5))),
    }
    S["A413"] = {
        "π^s_i，i=0..19": [gtex(G) for G in STABLE_STEMS],
        "η^3 在 Z24、Z8 裡": (eta_cubed()["Z24"][0], 24, eta_cubed()["Z8"][0], 8),
        "p 進尺 p=3（維數: 階）": p_ruler(3), "p 進尺 p=5": p_ruler(5), "p 進尺 p=7": p_ruler(7), "p 進尺 p=11": p_ruler(11),
        "Im J 的階 k=1..5": tuple(im_j_order(k) for k in range(1, 6)),
        "₂π^s 每欄的鏈長 i≤11": two_primary_columns(11),
    }
    rep = rep_examples()
    S["A414"] = {
        "<T2,S1> = H^1(T2;Z)": gtex(rep["<T2,S1>"][0]),
        "<RP2,CP∞> = H^2(RP2;Z)": gtex(rep["<RP2,CPinf>"][0]),
        "H_i(K(Z,3))，i=0..12": [gtex(G) for G in K_Z3_HOMOLOGY],
        "mod 2 Betti，i=0..12": tuple(kz3_mod_p_betti(2)),
        "γ^m 的項數，m=1..4": tuple(gamma_powers(0, 4)),
    }
    S["A415"] = {
        "π_i(ΩS^2)，i=0..4": [pi_tex(i + 1, 2) for i in range(5)],
        "π_0(ΩS^1)": gtex(Z),
        "π_i(ΩCP^∞)，i=0..3": [gtex(pi_cp(i + 1, math.inf)) for i in range(4)],
    }
    tw = s2_tower(4, 4)
    sc = s3_cpinf_vs_s2()
    S["A416"] = {
        "S^2 的塔 π_1..π_4(X_n)，n=1..4": {n: [gtex(g) for g in tw[n]] for n in tw},
        "k_2 所在的群 H^4(CP^∞;Z)": gtex(k_invariant_group_s2()),
        "S^3×CP^∞ 的 H_0..H_4": htex(sc["H_S3xCP"]),
        "S^2 的 H_0..H_4": htex(sc["H_S2"]),
        "RP^2：π_1 在 π_2 上": rp_action_sign(2)["det"],
    }
    mts = maps_to_spheres()
    x1 = x431()
    S["A417"] = {
        "S^1→S^1 度數 d 延拓到 D^2 的阻礙，d=0..3": tuple(obstruction_disk(d)["cell"] for d in range(4)),
        "RP^1→S^1 延拓到 RP^2 的阻礙 2d，d=0..3": tuple(obstruction_rp2(d)["cell"] for d in range(4)),
        "[T2,S2], [RP2,S2], [RP3,S3]": tuple(gtex(mts[k][0]) for k in ("[T2,S2]", "[RP2,S2]", "[RP3,S3]")),
        "4.3 X1：H^2(RP^∞;Z)": gtex(x1["H2"]),
    }
    return S


# =============================================================================
# check()
# =============================================================================
def check() -> bool:
    # ---------- 群的小算術 ----------
    assert parse_book("Z24xZ3") == (0, (3, 24)) and parse_book("ZxZ12") == (1, (12,)) and parse_book("Z2^3") == (0, (2, 2, 2))
    assert is_quotient(parse_book("ZxZ12"), Zm(24)) and not is_quotient(Zm(12), Zm(24)) and is_quotient(Z, Zm(7))
    assert is_subgroup(Zm(3), Zm(24)) and not is_subgroup(Zm(2), Z) and is_subgroup(Zm(2), parse_book("ZxZ12"))
    for G in (Z, Zm(4), (1, (6,)), (0, (2, 4))):                 # tor／tensor 對照 ACo：G ⊗ ℤ_m、Tor(G, ℤ_m) = Hom 與 Ext 的關係
        for m in (2, 3, 4, 6):
            assert same(tensor(G, Zm(m)), ACo.tensor_zn(m, G))
            assert same(tor(G, Zm(m)), canon((0, tuple(math.gcd(t, m) for t in G[1]))))
    assert gtex(PI_SPHERES[(10, 4)]) == r"\mathbb{Z}_{3}\oplus\mathbb{Z}_{24}" and book_tex("Z24xZ3") == r"\mathbb{Z}_{24}\times\mathbb{Z}_{3}"

    # ---------- π_i(Sⁿ) 的表：書上的定理逐格核對 ----------
    pat = table_patterns()
    assert len(pat["below"]) == 28 and all(PI_SPHERES[c] == O for c in pat["below"])                       # C4.9
    assert len(pat["row1"]) == 11                                                                           # P4.1
    assert pat["row23"] == list(range(3, 13))                                                              # E4.51
    assert all(pat["james"].values()) and pat["james_odd_S6"]                                               # p. 339 的 James 分裂
    assert pat["infinite"] == [(3, 2), (7, 4), (11, 6)]                                                     # Serre；C4B.2
    assert all(PI_SPHERES[(n, n)] == Z for n in range(1, 9))                                                # C4.25
    assert all(PI_SPHERES[(n + 1, n)] == Zm(2) for n in range(3, 9))                                        # C4J.4
    assert all(PI_SPHERES[(n + 2, n)] == Zm(2) for n in range(2, 9))                                        # 4.J
    sc = suspension_checks()                                                                                # C4.24（同構＝相等、映成＝商）
    assert sc[(3, 2)] == "onto" and sc[(7, 4)] == "onto" and sc[(2, 2)] == "iso"
    for k in range(0, 6):                                                                                   # 穩定對角線 = 書 p. 384 的表
        assert all(same(G, STABLE_STEMS[k]) for n, G in stable_diagonal(k) if n >= stable_from(k)), k
    assert pi(14, 9) == STABLE_STEMS[5]
    assert pi(13, 9) == STABLE_STEMS[4] and pi(30, 1) == O and pi(3, 20) == O
    assert proof_status(3, 2) == "書證" and proof_status(6, 2) == "引用" and proof_status(4, 3) == "書證"

    # ---------- 長正合序列：表 × 纖維化 × Bott 互相核對 ----------
    for name in FIBRATIONS:
        r = les_check(fibration_seq(name), bounded=(False, True))
        assert r["ok"] and r["segments"] >= 1, (name, r)
    assert [i for i in range(1, 13) if not same(pi_cp(i, 2), O)] == [2, 5, 6, 7, 8, 9, 10, 11, 12]
    # C4.12：(ℂP³, ℂP²) 5-連通 ⇒ π_i 同構 i < 5、π_5 映成；(ℂP^∞, S²) 3-連通；(ℍP^∞, S⁴) 7-連通（兩種算法：纖維化 vs 表＋胞腔）
    assert cw_conn_pair([6], 5) and all(same(pi_cp(i, 2), pi_cp(i, 3)) for i in range(1, 5)) and is_quotient(pi_cp(5, 2), pi_cp(5, 3))
    assert all(same(pi(i, 2), pi_cp(i, math.inf)) for i in range(1, 3)) and is_quotient(pi(3, 2), pi_cp(3, math.inf))
    assert all(same(pi(i, 4), pi_hp_inf(i)) for i in range(1, 7)) and is_quotient(pi(7, 4), pi_hp_inf(7))
    assert [gtex(pi_hp_inf(i)) for i in range(4, 8)] == [r"\mathbb{Z}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{12}"]
    # 穩定範圍 vs Bott：Sp(1) = S³（i < 6）、SO(3)（i < 2）、SO(4)（i < 3）、U(1)、U(2)（i < 2、4）
    assert all(same(pi(i, 3), pi_classical("Sp", 1, i)) for i in range(1, 6))
    assert all(same(pi_so(i, 3), pi_classical("O", 3, i)) for i in range(1, 2))
    assert all(same(pi_so(i, 4), pi_classical("O", 4, i)) for i in range(1, 3))
    assert all(same(pi_u(i, 2), pi_classical("U", 2, i)) for i in range(1, 4))
    assert all(BOTT[("Sp", i)] == BOTT[("O", (i + 4) % 8)] for i in range(8))                               # Ω⁴ 位移
    # 直接驗 ker = im（小例子，矩陣給定）：Hopf：π_2(S²) = ℤ →(1) π_1(S¹) = ℤ → π_1(S³) = 0；SO(2) → SO(3)：ℤ →(2) ℤ → ℤ_2 → 0
    assert lattice_exact(AH.Z(np.zeros((1, 0), int)), [[1]], AH.Z(np.zeros((1, 0), int)), AH.Z(np.zeros((0, 1), int)), AH.Z(np.zeros((0, 0), int)))
    assert lattice_exact(AH.Z(np.zeros((1, 0), int)), [[2]], AH.Z(np.zeros((1, 0), int)), [[1]], [[2]])
    assert not lattice_exact(AH.Z(np.zeros((1, 0), int)), [[4]], AH.Z(np.zeros((1, 0), int)), [[1]], [[2]])
    for f in ("R", "C", "H"):                                                                               # E4.53 的連通度
        for k in range(2, 8):
            for n in range(1, k + 1):
                assert stiefel_conn(f, n, k) == stiefel_conn_formula(f, n, k), (f, n, k)
    assert cp_killing(4) == [4, 6, 8, 10] and [2 * k + 2 for k in range(1, 5)] == cp_killing(4)             # = ℂP^∞ 的胞腔 e⁴, e⁶, …

    # ---------- Hopf 纖維化 ----------
    rng = np.random.default_rng(20261028)
    for _ in range(20):
        v = rng.normal(size=4)
        v /= np.linalg.norm(v)
        z0, z1 = complex(v[0], v[1]), complex(v[2], v[3])
        assert np.allclose(hopf_s2(z0, z1), w_to_s2(hopf(z0, z1)), atol=1e-12)                              # 兩種公式
        w = hopf(z0, z1)
        a, b = hopf_fiber(w, 16)
        assert np.allclose([hopf(x, y) for x, y in zip(a, b)], w) and np.allclose(abs(a) ** 2 + abs(b) ** 2, 1)
    zax = stereo(to_r4(*hopf_fiber(0j, 8))[1:-1])
    assert np.allclose(zax[:, :2], 0)                                                                       # T_0 → z 軸
    assert np.allclose(np.linalg.norm(hopf_fiber_r3(complex("inf"), 8), axis=1), 1)                       # T_∞ → 單位圓
    for w in (0.5, 1.0, 2.0j, -1.5 + 0.5j):                                                                 # 纖維投影後是圓（Villarceau）
        cf = circle_fit(hopf_fiber_r3(complex(w), 96))
        assert cf["planarity"] < 1e-9 and cf["roundness"] < 1e-9
        rho, ang = abs(w), np.angle(w)
        pts = hopf_fiber_r3(complex(w), 32)
        tpts = np.array([torus_point(rho, ang + t, t) for t in np.linspace(0, 2 * np.pi, 33)])
        assert np.allclose(pts, tpts, atol=1e-9)                                                            # 落在 T_ρ 上、斜率 1
    lk = hopf_linking()
    assert abs(abs(lk["gauss"]) - 1) < 2e-3 and abs(lk["gauss"] - lk["gauss_ap"]) < 2e-3 and lk["crossings"] == round(lk["gauss"])
    lk2 = hopf_linking(0.5 + 0.5j, 2.0 - 1.0j)
    assert round(lk2["gauss"]) == round(lk["gauss"]) == lk2["crossings"]
    hi = hopf_invariant_eta()
    assert abs(hi["linking"]) == hi["cup"] == 1
    ws = whitehead_square(2)
    assert ws["james"] == ws["expand"] == 2 and whitehead_square(3)["james"] == whitehead_square(3)["expand"] == 0

    # ---------- 胞腔與 π_n ----------
    for A in ([[2, 4]], [[6]], [[2, 0], [0, 3]], [[1, 2, 3], [4, 5, 6]], [[2, 4], [6, 8]], [[0, 0]]):
        g1, g2, g3 = wedge_pi(A), wedge_pi_sympy(A), hurewicz_cells(A)
        assert same(g1, g2) and same(g1, g3), A                                                              # E4.29 = Hurewicz
    assert wedge_pi([[2, 4]]) == (1, (2,)) and cover_window(3) == 7
    assert all(wedge_pi3_rank(k) == wedge_pi3_count(k) for k in range(1, 9))
    for c, pp, fg in (((-1, 2), 1, False), ((1, 1), 2, True), ((-1, 1), 0, True), ((3,), 3, False), ((1, 0, 1), 2, True)):
        L = laurent_quotient(c)
        assert abs(L["p(1)"]) == pp and L["fg"] == fg, c
    for c in ((-1, 2), (1, 1), (-1, 1), (1, 3), (2, 3)):
        L, E = laurent_quotient(c), laurent_eval_check(c)
        assert L["fg"] == E["fg"] and abs(L["p(1)"]) == E["pi_prime_order"], c
    assert laurent_quotient((-1, 2))["tex"] == r"\mathbb{Z}[\frac{1}{2}]"
    assert [canon(g) for g in e435_homology(2)] == [Z, Z, O, O] and [canon(g) for g in e435_homology(3)] == [Z, Z, O, O, O]

    # ---------- Whitehead 反例、作用、胞腔逼近 ----------
    for n in range(1, 9):
        a = rp_action_sign(n)
        assert a["det"] == a["orient"] == (-1) ** (n + 1) and a["chain"] in (None, a["det"])
    assert all(rp_action_sign(n)["chain"] == (-1) ** (n + 1) for n in range(1, 4))
    for n in (2, 3, 4):
        th = torus_homology(n)
        assert th["binomial"] == th["cells"]
    assert canon(AH.cube_complex("T3").groups()[2]) == (3, ())
    rr = rp2_vs_s2rpinf(6)
    assert rr["kunneth"] == rr["tensor"] and rr["kunneth"][:6] == [Z, Zm(2), Z, (0, (2, 2)), O, (0, (2, 2))]
    assert rr["rp2"][:3] == [Z, Zm(2), O]
    mb = mobius_pi1()
    assert (mb["core"], mb["boundary"]) == (1, 2) and mb["boundary_cells"] == 2
    G1, G2 = cellular_grid(18, 21), cellular_grid(18, 41)
    assert G1["undecided"] == 0 and G2["undecided"] == 0 and G1["K1"] == G2["K1"] and G1["K2"] == G2["K2"]
    assert G1["diam_lip"] < 0.5 and G1["K2_max"] < 2 and set(G1["K1"]) <= set(G1["K2"])
    assert len(grid_pl_image(18)) == 2 * G1["n_K1"]
    for r in (1.0, 2.0):
        cv = grid_preimage_curve(r)
        assert np.allclose(np.linalg.norm(GRID_F(cv[:, 0], cv[:, 1]), axis=1), r, atol=1e-9)
        assert cv.min() > 0 and cv.max() < 1                                                                # f⁻¹(B_2) 在 I² 裡面
    pl = pl_sphere_curve()
    assert pl["dist_exact"] > 0.3 and abs(pl["dist_exact"] - pl["dist_sampled"]) < 1e-3
    pp = pl_sphere_polyline()
    assert len(pp) == 113 and np.allclose(np.linalg.norm(pp, axis=1), 1) and float(np.min(np.arccos(np.clip(pp @ pl["p"], -1, 1)))) >= pl["dist_exact"] - 1e-9

    # ---------- Hurewicz、K(G,1)、表示 ----------
    for k, v in hurewicz_examples().items():
        if k == "S2 的 n=3":
            assert v == (Z, O)                                                                                # 只管第一個
        elif k.startswith("RP2"):
            assert v == (Z, Z, O)
        else:
            assert same(v[0], v[1]), k
    for k, (a, b) in kg1_examples().items():
        assert same(a, b), k
    for k, (a, b) in rep_examples().items():
        assert same(a, b), k
    assert rep_examples()["<T2,S1>"][0] == (2, ()) and rep_examples()["<RP2,CPinf>"][0] == Zm(2)
    for k, (a, b) in maps_to_spheres().items():
        assert same(a, b), k
    x1 = x431()
    assert x1["H_even_RPinf"] and x1["H2"] == x1["Ext"] == Zm(2)
    assert all(c > 0 for c in gamma_powers(0, 6)) and all(c > 0 for c in gamma_powers(2, 4)) and gamma_powers(0, 4)[:3] == [2, 2, 4]
    assert kz3_mod_p_betti(2) == poincare_mod2_kz3(12) == [1, 0, 0, 1, 0, 1, 1, 0, 1, 2, 1, 1, 2]
    assert kz3_mod_p_betti(3) == poincare_mod3_kz3(12)
    assert K_Z3_HOMOLOGY[3] == Z and AH.group(0, [])[0] == 0

    # ---------- Postnikov、阻礙 ----------
    tw = s2_tower(4, 4)
    assert tw[1] == [O, O, O, O] and tw[2] == [O, Z, O, O] and tw[3] == [O, Z, Z, O]
    assert tw[2] == [pi_cp(i, math.inf) for i in range(1, 5)]                                               # X_2 = ℂP^∞（兩種）
    assert k_invariant_group_s2() == Z
    sv = s3_cpinf_vs_s2()
    assert sv["same_pi"] and sv["H_S3xCP"] == sv["H_kunneth"] and sv["H_S3xCP"][3] == Z and sv["H_S2"][3] == O
    for d in range(-3, 5):
        a, b = obstruction_disk(d), obstruction_rp2(d)
        assert a["cell"] == a["winding"] == d and b["cell"] == b["winding"] == 2 * d and b["H2_rel"] == Z

    # ---------- 穩定莖 ----------
    assert ruler_vs_table(19) == {(3, 10): ([3], []), (3, 13): ([3], [])}                                    # 尺之外只有 β_1、α_1β_1
    for k in range(1, 9):
        assert im_j_order(k) == im_j_formula(k), k
    for k in range(1, 6):                                                                                   # Im J = 4k−1 維的最大循環因子
        assert max(STABLE_STEMS[4 * k - 1][1]) == im_j_order(k), k
    assert eta_cubed() == {"Z24": [12], "Z8": [4]}
    cols = two_primary_columns(11)
    assert cols[3] == [3] and cols[7] == [4] and cols[9] == [1, 1, 1] and cols[0] == [None]
    for i, a, j, b in TWO_PRIMARY_ETA + TWO_PRIMARY_NU:                                                      # 點圖連線的端點都存在
        for c, h in ((i, a), (j, b)):
            assert c == 0 or h < sum(cols[c]), (c, h)
    assert graded_sign(1, 1) == -1 and graded_sign(3, 3) == -1 and graded_sign(1, 2) == 1

    S = screen_numbers()
    assert S["A401"]["π_i(S^2), i=1..6"] == ["0", r"\mathbb{Z}", r"\mathbb{Z}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{2}", r"\mathbb{Z}_{12}"]
    assert S["A402"]["RP^n 上 π_1 的作用 (−1)^{n+1}，n=2..6"] == (-1, 1, -1, 1, -1)
    assert S["A412"]["k 顆 S^2：秩 k(k+1)/2，k=1..5"] == (1, 3, 6, 10, 15)
    assert S["A413"]["Im J 的階 k=1..5"] == (24, 240, 504, 480, 264)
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
    print(f"at_homotopy：π_i(Sⁿ) 表（C4.9、P4.1、E4.51、C4.24、C4.25、C4J.4、James 分裂、Serre 的無限格）、穩定對角線＝π^s 表、"
          f"16 個纖維化的長正合序列（表×Bott×覆疊×胞腔連通度）、Stiefel 連通度（遞迴＝公式）、Hopf 纖維（兩種投影公式、圓、T_ρ、"
          f"環繞數 Gauss＝交叉點）、[ι,ι] 的 H（James＝展開）、E4.29（Smith＝sympy＝胞腔 H_n）、ℤ[t^±1]/(p)（結構＝求值）、"
          f"ℝPⁿ 的作用（鏈映射＝行列式）、Künneth＝胞腔張量、L4.10 網格（兩種取樣證書）、PL 曲線（精確＝取樣）、K(G,1)、"
          f"⟨X,K(G,n)⟩（直接＝UCT）、K(ℤ,3) 的 mod 2／mod 3 Betti（UCT＝Poincaré 級數）、Postnikov、阻礙（胞腔＝繞數）、"
          f"p 進尺、Im J（Bernoulli＝尺） 全部驗證通過（{time.time() - t0:.1f} 秒）")
