# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch6.py 複製；請改 harter_sym 那份再同步。
"""
ch6.py —— 第 6 章 Theory and Applications of Symmetry Representation Products 的演示（30 個）

（相對路徑以 C:\\mypython\\manim\\projects\\harter_sym\\codes\\ 為基準；數學模組 utils/sym_prod.py，式子與筆誤見 ../ref/md/ch06_formulas.md。）

outer_product_group —— §6.1A —— 外積群 O_h^A×O_h^B（2304 個元素）、直積矩陣 (6.1.7ₓ)、36 個兩粒子態 = 九個 (α,β) 各一次
free_two_particle_levels —— §6.1A —— 不相互作用的兩粒子能階 ε^α + ε^β（(6.1.10)–(6.1.11)）＝ 36×36 對角化
t1u_coupling_table —— §6.1B —— T1u⊗T1u 的頻率 (6.1.14)–(6.1.15)、歸一化常數 N (6.1.16c)、耦合係數表 (6.1.19c)
pair_interaction_splitting —— §6.1B —— 兩粒子相互作用 V 把 (T1u,T1u) 九重能階分成 A1g、Eg、T1g、T2g（Fig. 6.1.2(b)）
d4_chain_coupling —— §6.1C —— O⊃D4⊃D2 鏈：D2 乘法表 (6.1.20)、D4 的 E⊗E (6.1.23) 與 E⊗A2／B1／B2 (6.1.26)
t1t1_chain_equations —— §6.1C —— 解 (6.1.27b)–(6.1.29) 的未知數 a…k 得 (6.1.30)；照印的 d = c/√2 無解
trigonal_chain_coupling —— §6.1C —— O⊃D3⊃C2 鏈：D3 的 (6.1.35a,b)、三方標記的 T1⊗T1 (6.1.36) 與四方表的同型投影相同
scalar_coupling —— §6.2A —— 與純量耦合：C^{αα0}_{ij} = δ_ij/√ℓ（(6.2.2)–(6.2.6)，更正的 (6.2.3)）
irrep_types_and_squares —— §6.2B —— 三型 irrep（Frobenius–Schur 指標）與對稱／反對稱平方 (6.2.7)
repeated_irreps_t_group —— §6.2C —— T 群的 T⊗T = A + ¹E + ²E + 2T (6.2.10)；借超群 O 分開兩份 T
cg_orthonormality_completeness —— §6.2D —— 耦合係數的正交、完備 (6.2.12)–(6.2.14) 與因式分解引理 (6.2.15)
symmetry_unit_vectors —— §6.3A —— 四方 x̂1,x̂2,x̂3 與三方 v̂1,v̂2,v̂3（v̂3 ∥ (111)）：向量 = T1u
unit_tensors_nine —— §6.3B —— 九個單位張量 (6.3.6) = (6.1.19c) 的九行；正交歸一、在 O_h 下照 irrep 變換
quadratic_polynomials —— §6.3C —— 二次多項式 (6.3.7)–(6.3.9)、1⊗1 = 0⊕1⊕2 ↓ O_h、D^{Eg}(R3) = diag(1,−1)
stress_strain_components —— §6.3D —— 應力的對稱化分量 (6.3.13)、面力 (6.3.12)、均勻應變 (6.3.14)
elastic_constant_counts —— §6.3E —— 彈性常數個數 81 → 36 → 21；O_h 3、等向 2、D4h 7→6、C3v 8→6（暴力法 = 張量定理）
elastic_moduli_springs —— §6.3E —— 彈簧模型 (6.3.41) 的 k^{A1},k^E,k^{T2} 與 B、μ、Y、σ、各向異性 A (6.3.43)（Kittel 晶體）
c3v_electric_magnetic_fields —— §6.3F —— C3v 下 E → A1⊕E、B → A2⊕E；P^E_{12}B̂1 = −B̂2 (6.3.47)；電致 4、磁致 2
six_well_tensor_operators —— §6.4A —— 六井的三個不變算子 (6.4.8)、H 的展開 (6.4.9)–(6.4.10)、參數定理 (6.4.11)
wigner_eckart_six_well —— §6.4B —— Wigner–Eckart (6.4.15)–(6.4.17)：六井偶極矩陣元 = C × 約化矩陣元；強度 1:3（Fig. 6.4.1）
lorentz_forced_oscillator —— §6.5A —— Lorentz 振子的穩態落後 ρ、振幅 R（Fig. 6.5.1）與暫態；解析式 = scipy 積分
smith_circle_resonance —— §6.5A —— 近共振 S/(Δ − iΓ) 的 Smith 圓 (6.5.9)–(6.5.11) 與 Fig. 6.5.2 的 Re、Im 曲線
dielectric_function —— §6.5B —— 介電函數 ε(ω) (6.5.21)（更正的虛部）、ω_c = √(ω0² + ω_p²)、不透明帶（Fig. 6.5.4）
radiation_scattering_phasors —— §6.5B —— 輻射阻尼 Γ、古典電子半徑、Rayleigh 藍天 ω⁴、響應羅盤四點（Fig. 6.5.8）
xf6_ir_raman —— §6.5C —— XF6 的紅外（T1u）、Raman（A1g+Eg+T2g）、靜默（T2u）；C^{T2u Eg T1u}_{323} = −1
overtone_decomposition —— §6.6 —— 泛音 Sym^n 的分解（Newton ＝ 單項式基底）、Pascal 簡併、組合頻 Eg⊗T1u
vibronic_hamiltonian_symmetry —— §6.7A —— 用耦合係數組出 E⊗e 振電 Hamilton 量 (6.7.1)＝(6.7.6a)，O 的 24 個元素下不變
jahn_teller_theorem —— §6.7B —— 每個簡併 irrep 的對稱平方都含非全對稱的 irrep（O_h、D4、D3、C3v、T）
jt_potential_sheets —— §6.7C —— 墨西哥帽 (6.7.8)、Renner 翹曲的極小與鞍點、繞谷底一圈電子態變號 (6.7.9)
jt_vibronic_levels —— §6.7C —— 振電能階（二維振子對角化 ＝ 更正 (6.7.15) 的徑向方程）、有效位能的極小
"""
from __future__ import annotations

import math
import re
from functools import lru_cache

import numpy as np

from .core import PALETTE, demo, load

SP = load("sym_prod")
SO = SP.SO

SECTIONS = [
    ("6.1A", "Noninteracting Particles"), ("6.1B", "Interacting Particles"),
    ("6.1C", "Subgroup Chain Labeling for Coupling Coefficients"), ("6.2A", "Products Involving Invariants or Scalars"),
    ("6.2B", "Symmetry Relations"), ("6.2C", "Product Analysis with Repeated Irreps"), ("6.2D", "Orthonormality and Completeness"),
    ("6.3A", "Symmetry-Defined Unit Vectors"), ("6.3B", "Symmetry-Defined Unit Tensors"),
    ("6.3C", "Symmetry-Defined Coordinates and Polynomials"), ("6.3D", "Symmetry-Defined Bulk Behavior in Solids"),
    ("6.3E", "Symmetry Theory of Tensor Relations (Elastic Constants)"), ("6.3F", "Symmetry-Defined Electric and Magnetic Fields"),
    ("6.4A", "Symmetry-Defined Operators"), ("6.4B", "Wigner-Eckart Theorem and Transition Selection Rules"),
    ("6.5A", "Effect of Light on Matter"), ("6.5B", "Effect of Matter on Light"),
    ("6.5C", "Two Types of Spectroscopy for Vibrational Analysis"), ("6.6", "Multiply Excited Quantum Vibration States"),
    ("6.7A", "Symmetry Analysis of Vibronic Hamiltonians"), ("6.7B", "The Jahn-Teller Theorem"),
    ("6.7C", "Dynamic Jahn-Teller and Renner Effects"),
]


# ======================================================================== 小工具
@lru_cache(maxsize=None)
def _S(group: str = "Oh", basis: str = "tetragonal"):
    """irrep 組（快取）：Oh、O（basis 照 sym_prod）、D4、D2、D3、C3、T、Q、C3v。"""
    if group == "Oh":
        return SP.ohset(basis)
    if group == "O":
        return SP.oset(basis)
    return {"D4": SP.d4set, "D2": SP.d2set, "D3": SP.d3set, "C3": SP.c3set, "T": SP.tset,
            "Q": SP.qset, "C3v": SP.c3vset}[group]()


def _nm(a: str) -> str:
    """說明用的純文字 irrep 名：T_{1u} → T1u、^1E → ¹E。"""
    return a.replace("^1", "¹").replace("^2", "²").replace("_{", "").replace("}", "").replace("_", "")


def _m(a: str) -> str:
    """圖上用的 mathtext irrep 名。"""
    return "$" + ("{}" + a if a.startswith("^") else a) + "$"


def _dec(dct: dict, tex: bool = False) -> str:
    parts = [(str(n) if n > 1 else "") + (_m(a) if tex else _nm(a)) for a, n in dct.items()]
    return (r" $\oplus$ " if tex else " ⊕ ").join(parts) if parts else "0"


def _cls_label(g: str) -> str:
    """O_h 元素名 → 類名（r1 → r、R1^2 → R²、I.R1 → IR）。"""
    if g == "1":
        return "1"
    s = re.sub(r"(?<=[rRi])\d", "", g.replace(".", ""))
    return s.replace("^2", "²").replace("^3", "³")


def _intertwiner(S1, a: str, S2, b: str) -> np.ndarray:
    """Schur：U = Σ_g D1(g) X D2(g)† 滿足 D1(g)U = U D2(g)；歸一成么正（a、b 等價時）。"""
    n = S1.dim(a)
    X = np.arange(1, n * n + 1, dtype=float).reshape(n, n)
    M = sum(S1.D[a][g] @ X @ S2.D[b][g].conj().T for g in S1.elems)
    return M / math.sqrt(np.trace(M.conj().T @ M).real / n)


def _cols_of(cols, gamma, omega=None):
    return [k for k, (c, w, _m_) in enumerate(cols) if c == gamma and (omega is None or w == omega)]


def _sym_content(S, a: str) -> dict:
    """α⊗α 的對稱部分（與基底選法無關）：f^γ_+ = Tr[(1 + 交換)/2 · P^γ]/ℓ^γ，P^γ 是耦合係數給的同型投影（重複的 irrep 也對）。"""
    C, cols = SP.cg(S, a, a)
    ell = S.dim(a)
    SW = np.zeros((ell * ell, ell * ell))
    for i in range(ell):
        for j in range(ell):
            SW[i * ell + j, j * ell + i] = 1.0
    Ps = (np.eye(ell * ell) + SW) / 2
    out = {}
    for g in dict.fromkeys(c for c, _, _ in cols):
        idx = _cols_of(cols, g)
        n = int(round((np.trace(Ps @ C[:, idx] @ C[:, idx].conj().T) / S.dim(g)).real))
        if n:
            out[g] = n
    return out


def _heat(ax, M, title="", xt=None, yt=None, fs=7, fmt="{:.2f}", vmax=None, rot=0):
    """矩陣熱圖＋非零格子的數字。"""
    M = np.asarray(np.real(M), dtype=float)
    v = vmax or (np.nanmax(np.abs(M)) if np.isfinite(M).any() else 1.0) or 1.0
    ax.imshow(M, cmap="RdBu_r", vmin=-v, vmax=v)
    for (i, j), x in np.ndenumerate(M):
        if np.isfinite(x) and abs(x) > 1e-9:
            ax.text(j, i, fmt.format(x).replace("-", "−"), ha="center", va="center", fontsize=fs,
                    color="white" if abs(x) > 0.6 * v else "black")
    ax.set_xticks(range(M.shape[1]))
    ax.set_yticks(range(M.shape[0]))
    if xt is not None:
        ax.set_xticklabels(xt, fontsize=fs, rotation=rot)
    if yt is not None:
        ax.set_yticklabels(yt, fontsize=fs)
    ax.grid(False)
    ax.set_title(title)


def _levels(ax, x, items, color, w=0.6, fs=7, right=True, gap=0.0):
    """能階欄：items = [(E, 標籤)]；相同能量的標籤合併；gap > 0 時把太近的標籤上下推開（線不動）。"""
    merged = {}
    for E, t in items:
        merged.setdefault(round(float(E), 6), []).append(t)
    Es = sorted(merged)
    ys = list(Es)
    for n in range(1, len(ys)):
        ys[n] = max(ys[n], ys[n - 1] + gap)
    for E, y in zip(Es, ys):
        ax.hlines(E, x - w / 2, x + w / 2, color=color, lw=2)
        txt = "，".join(t for t in merged[E] if t)
        if txt:
            ax.text(x + w / 2 + 0.05 if right else x - w / 2 - 0.05, y, txt, va="center",
                    ha="left" if right else "right", fontsize=fs)


def _V3(g: str) -> np.ndarray:
    """O_h 元素 g 的 3×3 正交矩陣（sym_oct 的數值）。"""
    return np.asarray(SO.OH.num[g]).real.astype(float)


SF6_CM = {"nu_1": (775, "A_{1g}"), "nu_2": (644, "E_g"), "nu_3": (965, "T_{1u}"), "nu_4": (617, "T_{1u}"),
          "nu_5": (524, "T_{2g}"), "nu_6": (363, "T_{2u}")}       # SF6 的六個基頻（cm⁻¹，plan_ch06 卡片 H612）


# ======================================================================== §6.1A
@demo("6.1A", "外積群與直積矩陣：八面體上的兩個粒子", pages="pp. 444–448")
def outer_product_group(d, g_a="r2", g_b="i5"):
    S = _S("Oh")
    A = d.value("D_T1g", S.D["T_{1g}"][g_a].real)
    B = d.value("D_Eu", S.D["E_u"][g_b].real)
    K = d.value("kron", np.kron(A, B))
    freq = d.value("outer_freq", SP.outer_frequencies())
    d.value("n_states", 36)
    d.value("outer_order", 48 ** 2)
    P = SP.outer_op(g_a, g_b)
    d.value("outer_op_trace", float(np.trace(P)))
    d.say("兩個粒子各在六個井之一：|i,j⟩ = |i⟩_A|j⟩_B 共 36 個 (6.1.1)，正交歸一 (6.1.3)。")
    d.say(f"不相互作用時對稱是外積群 O_h^A×O_h^B：(a,b)|k,l⟩ = a|k⟩ b|l⟩、(a,b)(a',b') = (aa',bb')，共 48² = 2304 個元素 (6.1.4)–(6.1.6)。")
    d.say(f"直積矩陣 𝒟^{{αβ}}_{{ij:kl}} = 𝒟^α_{{ik}}𝒟^β_{{jl}} (6.1.7)：例 𝒟^{{T1g}}({g_a}) ⊗ 𝒟^{{Eu}}({g_b}) 是 6×6，每個 2×2 塊 = 第一個矩陣的一格乘第二個 (6.1.7ₓ)。")
    d.say("雙指標照字典序 11, 12, 21, … 排列 (6.1.8)；特徵標相乘 χ^{αβ}(a,b) = χ^α(a)χ^β(b) (6.1.9)。")
    d.say("單粒子六井 = A1g ⊕ Eg ⊕ T1u，所以 36 個兩粒子態恰好是外積群的九個 irrep 𝒟^α⊗𝒟^β 各一次。")
    d.check("Tr(𝒟^α⊗𝒟^β) = χ^α χ^β (6.1.9)", np.trace(K), np.trace(A) * np.trace(B))
    d.check("36 維置換表示的跡 = 兩個單粒子跡之積（第二種算法）", np.trace(P),
            np.trace(SP.site_perm(g_a)) * np.trace(SP.site_perm(g_b)))
    d.check_true("外積群的乘法與特徵標 (6.1.6)、(6.1.9)（隨機元素對，模組核對）", SP.outer_trace_check())
    d.check("九個 (α,β) 的維數和 = 36", sum(S.dim(a) * S.dim(b) * f for (a, b), f in freq.items()), 36)
    if (g_a, g_b) == ("r2", "i5"):
        bk = SP.KRON_617X_BOOK
        d.check("與書上 (6.1.7ₓ) 的兩個因子之積逐格相同", K, np.kron(bk["T1"], bk["E"]))

    @d.plot(size=(10, 3.6))
    def _(fig):
        gs = fig.add_gridspec(1, 3, width_ratios=[3, 2.2, 6])
        _heat(fig.add_subplot(gs[0]), A, r"$\mathcal{D}^{T_{1g}}$" + f"({g_a})", fs=8)
        _heat(fig.add_subplot(gs[1]), B, r"$\mathcal{D}^{E_u}$" + f"({g_b})", fs=8)
        lab = [f"{i}{j}" for i in range(1, 4) for j in range(1, 3)]
        _heat(fig.add_subplot(gs[2]), K, r"$\mathcal{D}^{T_{1g}}\otimes\mathcal{D}^{E_u}$（6×6，字典序）", xt=lab, yt=lab, fs=8)


@demo("6.1A", "不相互作用的兩粒子能階：能量相加", pages="pp. 448–450")
def free_two_particle_levels(d, SA=1.0, SB=0.25, H=0.0):
    lvA = d.value("levels_A", SP.six_levels(H, SA, 0.0))
    lvB = d.value("levels_B", SP.six_levels(H, SB, 0.0))
    lv = d.value("levels_AB", SP.two_particle_levels(SA, SB, H))
    num = d.value("eig_36", np.sort(SP.two_particle_numeric(SA, SB, H)))
    HA, HB = SP.six_hamiltonian(H, SA, 0.0), SP.six_hamiltonian(H, SB, 0.0)
    own = np.sort(np.linalg.eigvalsh(np.kron(HA, np.eye(6)) + np.kron(np.eye(6), HB)))
    flat = np.sort(np.concatenate([[E] * g for E, _, _, g in lv]))
    d.say(f"單粒子六井（T = 0）：ε^{{A1g}} = H − 4S、ε^{{T1u}} = H、ε^{{Eg}} = H + 2S；A 取 S_A = {SA}、B 取 S_B = {SB}（本系列卡片）。")
    d.say("不相互作用：H = (H_A, 1) + (1, H_B)，|αβ ij⟩ 的能量是 ε^α + ε^β (6.1.10)–(6.1.11)，簡併度 ℓ^αℓ^β。")
    d.say("九個能階：" + "、".join(f"{E:g}({g})" for E, _, _, g in lv) + "。")
    d.say("Fig. 6.1.2(a) 的上下次序需要 S_B < S_A/3（B 的間距較小，九條線才不交錯）。")
    d.check("能量相加 ＝ 36×36 的 H_A⊗1 + 1⊗H_B 直接對角化", flat, own)
    d.check("模組的數值對角化相同", num, own)
    d.check("單粒子能階（含簡併 1、3、2）＝ 6×6 對角化",
            np.sort([lvA["A_{1g}"]] + [lvA["T_{1u}"]] * 3 + [lvA["E_g"]] * 2), np.sort(np.linalg.eigvalsh(HA)))

    @d.plot(size=(8, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        _levels(ax, 0, [(E, _m(a)) for a, E in lvA.items()], PALETTE[0], fs=8)
        _levels(ax, 1.3, [(E, _m(a)) for a, E in lvB.items()], PALETTE[1], fs=8)
        _levels(ax, 2.8, [(E, _m(a) + r"$\otimes$" + _m(b) + f"（{g}）") for E, a, b, g in lv], PALETTE[2], fs=7)
        ax.set_xticks([0, 1.3, 2.8])
        ax.set_xticklabels(["粒子 A", "粒子 B", "兩粒子（簡併）"])
        ax.set_xlim(-0.5, 4.6)
        ax.set_ylabel("能量 $E$")
        ax.grid(False)


# ======================================================================== §6.1B
@demo("6.1B", "T1u⊗T1u 的頻率與耦合係數表 (6.1.19c)", pages="pp. 450–454")
def t1u_coupling_table(d, a="T_{1u}", b="T_{1u}"):
    S = _S("Oh", "nonkosher")
    freq = d.value("frequencies", SP.diag_frequencies(a, b))
    own = {g: int(round((np.vdot(S.chi(g), S.chi(a) * S.chi(b)) / S.order).real)) for g in S.names}
    own = {g: n for g, n in own.items() if n}
    reps = [c[0] for c in SP.GROUP_OF["Oh"].classes]
    idx = [S.elems.index(r) for r in reps]
    d.value("class_labels", [_cls_label(r) for r in reps])
    rows = d.value("class_rows", {g: S.chi(g)[idx].real for g in list(freq) + [a, b]})
    d.value("chi_product", (S.chi(a) * S.chi(b))[idx].real)
    C, cols = SP.cg(S, a, b)
    d.value("C", C.real)
    d.value("cols", cols)
    g1 = "T_{1g}" if "T_{1g}" in freq else list(freq)[-1]
    N = d.value("N_" + _nm(g1), SP.cg_norms(S, a, b, g1))
    first = next(((n, k, l), v) for (n, k, l), v in N if v > 1e-12)
    d.value("N_first", first)
    d.say(f"對角子群 O_h^{{AB}} 下的頻率 f^γ = (1/48)Σ χ^{{γ*}}χ^αχ^β (6.1.14)：{_nm(a)}⊗{_nm(b)} = {_dec(freq)} (6.1.15)。")
    d.say("例：χ^{T1u}χ^{T1u} 在十個類上 = 9, 0, 1, 1, 1, 9, 0, 1, 1, 1 ＝ A1g、Eg、T1g、T2g 四列之和。")
    d.say(f"投影法 (6.1.16)–(6.1.18)：{_nm(g1)} 的 N_nkl（更正的 (6.1.16c)：⟨kl|P^γ_nn|kl⟩）第一個不為零的是 N_{first[0]} = {first[1]:.4f}。")
    d.say("於是 |T1g 1⟩ = (|2,3⟩ − |3,2⟩)/√2 (6.1.17)；九行合起來就是表 (6.1.19c)（非 kosher 的 T2g 基底 yz, xz, xy）。")
    d.say("書上筆誤：(6.1.16c) 中間式應為 ⟨αβ,kl|P^γ_nn|αβ,kl⟩；p. 451 的 Figure 4.1.2 應為 Fig. 6.1.2。")
    d.check("頻率：模組 ＝ 自己用特徵標正交算", freq, own)
    d.check("Σ f^γ ℓ^γ = ℓ^α ℓ^β", sum(S.dim(g) * n for g, n in freq.items()), S.dim(a) * S.dim(b))
    d.check("C 么正（C†C = 1）", C.conj().T @ C, np.eye(C.shape[1]))
    d.check_true("C†(𝒟^α⊗𝒟^β)(g)C = ⊕𝒟^γ(g) 對 48 個 g (6.1.19a,b)", SP.cg_reduces(S, a, b, C, cols))
    if a == b == "T_{1u}":
        d.check_true("投影法的表 ＝ 書上的 (6.1.19c) 逐格相同", SP.compare_table(C, cols, SP.CG_619C_BOOK)["equal"])
        k = _cols_of(cols, "T_{1g}")[0]
        d.check("|T1g 1⟩ 的 (2,3)、(3,2) 係數 = ±1/√2 (6.1.17)", [C[5, k].real, C[7, k].real], [1 / math.sqrt(2), -1 / math.sqrt(2)])

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        x = np.arange(len(idx))
        for n, g in enumerate(freq):
            ax.plot(x, rows[g], "o-", color=PALETTE[n % 10], lw=1, ms=3, label=r"$\chi^{" + g + "}$")
        ax.plot(x, (S.chi(a) * S.chi(b))[idx].real, "ks--", ms=6, mfc="none", label=r"$\chi^{\alpha}\chi^{\beta}$")
        ax.plot(x, sum(n * rows[g] for g, n in freq.items()), "k+", ms=10, label="四列之和")
        ax.set_xticks(x)
        ax.set_xticklabels(d.values["class_labels"])
        ax.set_xlabel("類")
        ax.set_ylabel("特徵標")
        ax.legend(ncol=2)
        lab = [f"{i}{j}" for i in range(1, S.dim(a) + 1) for j in range(1, S.dim(b) + 1)]
        ct = [_m(c) + f"{m + 1}" for c, w, m in cols]
        _heat(fig.add_subplot(1, 2, 2), C, "耦合係數（列 $ij$，行 $\\gamma m$）", xt=ct, yt=lab, fs=6, rot=90)


@demo("6.1B", "兩粒子相互作用使 (T1u,T1u) 能階分裂", pages="pp. 450–454")
def pair_interaction_splitting(d, v0=1.0, v1=0.5, v2=0.25, K=0.1, W=0.05):
    v = dict(v0=v0, v1=v1, v2=v2, K=K, W=W)
    V = d.value("V", SP.pair_V(**v))
    split = d.value("split", SP.t1u_split(v))
    direct = d.value("split_direct_only", SP.t1u_split(dict(v, K=0.0, W=0.0)))
    num = d.value("eig_9", SP.t1u_split_numeric(v))
    d.value("V_11_11", V[0, 0])
    d.value("V_16_16", V[5, 5])
    d.value("V_12_12", V[1, 1])
    formula = {"A_{1g}": (v0 + v2) / 2 + 2 * W, "E_g": (v0 + v2) / 2 - W, "T_{2g}": v1 + K, "T_{1g}": v1 - K}
    perms = [SP.site_perm(g) for g in _S("Oh").elems]
    inv = all(np.allclose(np.kron(P, P) @ V @ np.kron(P, P).T, V) for P in perms)
    PR = np.kron(np.eye(6), SP.site_perm("R1"))
    d.value("commutes_with_1R1", bool(np.allclose(PR @ V @ PR.T, V)))
    d.say(f"本系列的 V：直接項 V(0) = {v0}、V(√2) = {v1}、V(2) = {v2}，近鄰交換 K = {K}、近鄰成對穿隧 W = {W}。")
    d.say(f"⟨1,1|V|1,1⟩ = {V[0, 0]:g} ≠ ⟨1,6|V|1,6⟩ = {V[5, 5]:g}：(1, R1) 不再是對稱 (6.1.12)，只剩對角子群 {{(a,a)}}（48 個）(6.1.13)。")
    d.say("用 (6.1.19c) 的耦合係數組成 |γ m⟩，一階位移 ⟨γ m|V|γ m⟩：" + "、".join(f"{_nm(g)} {e:.4f}" for g, e in split.items()) + "。")
    d.say("只有直接項時：" + "、".join(f"{_nm(g)} {e:.4f}" for g, e in direct.items()) + "（局域井只分「同軸／不同軸」兩種）。")
    d.say("書上筆誤：(6.1.12) 前的 g = (1,R1) 得 |1,6⟩；要得 |1,3⟩ 應取 (1,r1)，結論一樣。")
    d.check_true("V 與所有 48 個 (a,a) 對易（暴力法）", inv)
    d.check("一階位移 ＝ 解析式 A1g = (V0+V2)/2 + 2W、Eg = (V0+V2)/2 − W、T2g = V1 + K、T1g = V1 − K",
            [split[g] for g in formula], list(formula.values()))
    d.check("耦合係數法 ＝ 9×9 子空間直接對角化（第二種算法）",
            np.sort(np.concatenate([[e] * _S("Oh").dim(g) for g, e in split.items()])), num)

    @d.plot(size=(8, 4.2))
    def _(fig):
        ax = fig.add_subplot()
        dims = {g: _S("Oh").dim(g) for g in split}
        _levels(ax, 0, [(0.0, r"$T_{1u}\otimes T_{1u}$（9）")], "k", fs=8, right=False)
        _levels(ax, 1.4, [(e, _m(g) + f"（{dims[g]}）") for g, e in direct.items()], PALETTE[0], fs=8)
        _levels(ax, 3.0, [(e, _m(g) + f"（{dims[g]}）") for g, e in split.items()], PALETTE[1], fs=8, gap=0.04)
        for g in split:
            ax.plot([0.3, 1.1], [0, direct[g]], color="0.6", lw=0.7)
            ax.plot([1.7, 2.7], [direct[g], split[g]], color="0.6", lw=0.7)
        ax.set_xticks([0, 1.4, 3.0])
        ax.set_xticklabels(["無相互作用", "只有直接項", "全部 V"])
        ax.set_xlim(-1.6, 4.4)
        ax.set_ylabel(r"一階位移 $\langle\gamma m|V|\gamma m\rangle$")
        ax.grid(False)


# ======================================================================== §6.1C
@demo("6.1C", "O⊃D4⊃D2 鏈：D2 乘法表與 D4 的 E⊗E", pages="pp. 454–457")
def d4_chain_coupling(d):
    D2, D4 = _S("D2"), _S("D4")
    tab = d.value("d2_table", SP.d2_table())
    own = {}
    for a in D2.names:
        for b in D2.names:
            pr = D2.chi(a) * D2.chi(b)
            own[(a, b)] = next(g for g in D2.names if np.allclose(D2.chi(g), pr))
    C, cols = SP.cg(D4, "E", "E")
    d.value("C623", C.real)
    d.value("cols623", cols)
    C626 = d.value("C626", {x: SP.cg(D4, "E", x)[0].real for x in ("A_2", "B_1", "B_2")})
    d.say("一維 irrep 的乘積還是一維：D2 的乘法表 (6.1.20)，例 B1⊗B2 = A2；耦合係數只有 1 與 0。")
    d.say("D4 的 E⊗E：先用 D2 標記把不允許的組合填 0，剩未知數 a…h (6.1.21b)；R3 的矩陣方程 (6.1.22) 給 b = a、c = −d、f = −e、h = g。")
    d.say("歸一化得 (6.1.23)：(1/√2)[[1,1,0,0],[0,0,1,1],[0,0,−1,1],[1,−1,0,0]]（行 A1, B1, A2, B2）；另有 E⊗A2、E⊗B1、E⊗B2 三張 2×2 (6.1.26)。")
    d.say("書上筆誤：(6.1.22) 第二式的 𝒟^{B1}(r) 應為 (R)。")
    d.check("D2 乘法表：模組 ＝ 書上 (6.1.20) 照抄的表", tab, SP.D2_TABLE_BOOK)
    d.check("D2 乘法表：自己用特徵標相乘", tab, own)
    d.check("投影法的 E⊗E ＝ 書上 (6.1.23)", C.real, SP.CG_623_BOOK)
    d.check("E⊗A2、E⊗B1、E⊗B2 ＝ 書上 (6.1.26)", np.array([C626[x] for x in C626]),
            np.array([SP.CG_626_BOOK[x] for x in C626]))
    d.check_true("C 把 D4 的 E⊗E 約化成 A1⊕B1⊕A2⊕B2（8 個元素）", SP.cg_reduces(D4, "E", "E", C, cols))

    @d.plot(size=(9.5, 4))
    def _(fig):
        from matplotlib.colors import ListedColormap
        ax = fig.add_subplot(1, 2, 1)
        M = np.array([[D2.names.index(tab[(a, b)]) for b in D2.names] for a in D2.names])
        ax.imshow(M, cmap=ListedColormap(PALETTE[:4]), alpha=0.45)
        for (i, j), k in np.ndenumerate(M):
            ax.text(j, i, _m(D2.names[k]), ha="center", va="center", fontsize=11)
        ax.set_xticks(range(4))
        ax.set_yticks(range(4))
        ax.set_xticklabels([_m(a) for a in D2.names])
        ax.set_yticklabels([_m(a) for a in D2.names])
        ax.set_title(r"$D_2$ 乘法表 (6.1.20)")
        ax.grid(False)
        _heat(fig.add_subplot(1, 2, 2), C, r"$D_4$：$E\otimes E$ (6.1.23)", xt=[_m(c) for c, _, _ in cols],
              yt=["$B_1B_1$", "$B_1B_2$", "$B_2B_1$", "$B_2B_2$"], fs=9)


@demo("6.1C", "解 (6.1.29)：T1⊗T1 的四方鏈耦合係數", pages="pp. 457–461")
def t1t1_chain_equations(d):
    sol = SP.solve_6129()
    bad = SP.solve_6129(True)
    d.value("relations", {k: str(v) for k, v in sol["relations"].items()})
    vals = d.value("values_exact", sol["values"])
    letters = sorted(vals)
    d.value("letters", letters)
    d.value("values", np.array([float(vals[c]) for c in letters]))
    C30, c30 = SP.cg(_S("O", "tetragonal"), "T_1", "T_1")
    C19, c19 = SP.cg(_S("O", "nonkosher"), "T_1", "T_1")
    d.value("C630", C30.real)
    d.value("cols630", c30)
    diff = [k for k in range(C30.shape[1]) if not np.allclose(C30[:, k], C19[:, k])]
    d.value("flipped_cols", [c30[k] for k in diff])
    d.say("(6.1.27b)：T1⊗T1 的 9×9 表先照 D4、D2 標記填 0，剩未知數 a…k；代入 R1 的矩陣方程 (6.1.28)–(6.1.29)。")
    d.say("解出 b = a/√2、d = −√2c、e = −√3c、g = −f、h = √2f、j = i、k = √2i；歸一後 a = √6/3、b = c = √3/3、d = −√6/3、e = −1、f = i = j = √2/2、g = −√2/2、h = k = 1。")
    d.say("這就是表 (6.1.30)（kosher 的 T2 基底），和 (6.1.19c) 只差一個 T2 分量的整體號。")
    d.say("書上筆誤：p. 460 的 d = c/√2 應為 d = −√2c（照印代回去方程組無解）；(6.1.29) 第 9 列 (b, C, −E) 應為 (b, −d/2, −√3d/2)。")
    d.check_true("解出的關係式自洽且歸一後 ＝ (6.1.30)", sol["consistent"] and sol["equals_630"])
    d.check("照印的 d = c/√2 加進去 → 無解", bad["consistent"], False)
    d.check_true("投影法（第二種算法）的 T1⊗T1 ＝ 書上 (6.1.30) 逐格相同", SP.compare_table(C30, c30, SP.CG_630_BOOK)["equal"])
    d.check_true("kosher 與非 kosher 只差一個 T2 行的整體號",
                 len(diff) == 1 and c30[diff[0]][0] == "T_2" and np.allclose(C30[:, diff[0]], -C19[:, diff[0]]))

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        import sympy as sp
        ax = fig.add_subplot(1, 2, 1)
        y = d.values["values"]
        ax.bar(letters, y, color=[PALETTE[0] if t >= 0 else PALETTE[1] for t in y])
        for xk, (c, t) in enumerate(zip(letters, y)):
            ax.text(xk, t + (0.06 if t >= 0 else -0.06), "$" + sp.latex(vals[c]) + "$", ha="center",
                    va="bottom" if t >= 0 else "top", fontsize=8)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylim(-1.35, 1.35)
        ax.set_xlabel("未知數 (6.1.27b)")
        ax.set_ylabel("歸一後的值")
        lab = [f"{i}{j}" for i in range(1, 4) for j in range(1, 4)]
        _heat(fig.add_subplot(1, 2, 2), C30, r"$T_1\otimes T_1$（四方鏈）(6.1.30)", xt=[_m(c) + f"{m + 1}" for c, _, m in c30],
              yt=lab, fs=6, rot=90)


@demo("6.1C", "O⊃D3⊃C2 鏈：三方標記的耦合係數 (6.1.35)–(6.1.36)", pages="pp. 461–464")
def trigonal_chain_coupling(d):
    D3 = _S("D3")
    Ca, ca = SP.cg(D3, "E", "E")
    Cb, cb = SP.cg(D3, "E", "A_2")
    C36, c36 = SP.cg_book("636")
    C30, c30 = SP.cg_book("630")
    d.value("C635a", Ca.real)
    d.value("C635b", Cb.real)
    d.value("C636", C36.real)
    d.value("cols636", c36)
    U = d.value("U_tet_to_trig", _intertwiner(_S("O", "tetragonal"), "T_1", _S("O", "trigonal_book"), "T_1").real)
    UU = np.kron(U, U)
    err = 0.0
    for g in ("A_1", "E", "T_1", "T_2"):
        i36, i30 = _cols_of(c36, g), _cols_of(c30, g)
        P36 = C36[:, i36] @ C36[:, i36].conj().T
        P30 = C30[:, i30] @ C30[:, i30].conj().T
        err = max(err, float(np.abs(UU @ P36 @ UU.conj().T - P30).max()))
    d.value("projector_error", err)
    d.say("三方鏈 D3 = {1, r1, r1², i2, i4, i5}、C2 = {1, i4}；𝒟^E(r1) 是轉 120° 的矩陣。")
    d.say("D3 的 E⊗E (6.1.35a)：(1/√2)[[1,0,1,0],[0,1,0,−1],[0,−1,0,−1],[1,0,−1,0]]（行 A1, A2, E_A, E_B）；E⊗A2 = [[0,−1],[1,0]] (6.1.35b)。")
    d.say("同一個 T1⊗T1 換成三方標記（T1 基底 v1, v2, v3，v3 ∥ (111)）就是另一張 9×9 表 (6.1.36)。")
    d.say("兩張表的每個同型子空間投影 P^γ 與基底無關：用 T1 的換基矩陣 U（Schur 交織算子）把三方的 P^γ 轉回四方，完全相同。")
    d.say("書上筆誤：(6.1.36) 表頭的 T2⊗T1 應為 T1⊗T1（T2⊗T1 沒有 A1，表裡卻有 A1 行）。")
    d.check("投影法的 D3 E⊗E ＝ 書上 (6.1.35a)", Ca.real, SP.CG_635A_BOOK)
    d.check("投影法的 D3 E⊗A2 ＝ 書上 (6.1.35b)", Cb.real, SP.CG_635B_BOOK)
    d.check_true("三方 T1⊗T1 ＝ 書上 (6.1.36) 逐格相同", SP.compare_table(C36, c36, SP.CG_636_BOOK)["equal"])
    d.check("(U⊗U)P^γ_三方(U⊗U)† ＝ P^γ_四方（四個 γ；第二種算法）", err, 0.0)
    d.check("U 的第三行 ∥ (111)/√3", np.abs(U[:, 2]), np.ones(3) / math.sqrt(3))

    @d.plot(size=(10.5, 4.3))
    def _(fig):
        lab = [f"{i}{j}" for i in range(1, 4) for j in range(1, 4)]
        _heat(fig.add_subplot(1, 2, 1), C30, "四方鏈 (6.1.30)", xt=[_m(c) + f"{m + 1}" for c, _, m in c30], yt=lab, fs=6, rot=90)
        _heat(fig.add_subplot(1, 2, 2), C36, "三方鏈 (6.1.36)", xt=[_m(c) + f"{m + 1}" for c, _, m in c36], yt=lab, fs=6, rot=90)


# ======================================================================== §6.2
@demo("6.2A", "與純量耦合：C^{αα0}_{ij} = δ_ij/√ℓ", pages="pp. 464–465")
def scalar_coupling(d, alpha="T_{1u}"):
    S = _S("Oh")
    ell = S.dim(alpha)
    C, cols = SP.cg(S, alpha, alpha, ["A_{1g}"])
    col = d.value("column", C[:, 0].real)
    St = S.stack(alpha)
    num = np.einsum("gi,gj->ij", St[:, :, 0], St[:, :, 0]) / S.order
    den = math.sqrt((np.einsum("g,g->", St[:, 0, 0], St[:, 0, 0]) / S.order).real)
    direct = d.value("formula_623", (num / den).real)
    allcol = d.value("scalar_entry_all", {a: float(SP.cg(S, a, a, ["A_{1g}"])[0][0, 0].real) for a in S.names})
    c3 = d.value("C3_1x2", _S("C3").decompose(_S("C3").chi("1_3") * _S("C3").chi("2_3")))
    d.say("純量 irrep 0 與任何 α 相乘還是 α：C^{0αβ}_{·ij} = δ^{αβ}δ_ij (6.2.2)。")
    d.say("反過來 α⊗β 含純量的條件是 β = α*（第一型 α* = α）：C^{αβ0}_{ij} = δ^{α*β}δ_ij/√ℓ^α (6.2.5)–(6.2.6)。")
    d.say(f"例：{_nm(alpha)}⊗{_nm(alpha)} 的 A1g 行 = δ_ij/√{ell} = {1 / math.sqrt(ell):.4f}（T1u 時就是 √3/3）。")
    d.say("第二種算法用 (6.2.3) 直接平均：分子 (1/°G)Σ𝒟_ik𝒟_jl、分母取根號（書上筆誤：(6.2.3) 分母漏了根號；(6.2.5) 左邊的 𝒟 應為 𝒞）。")
    d.say(f"第二型的例子：C3 的 1_3⊗2_3 = {_dec(c3)}（共軛的一對才合成純量）。")
    d.check(f"投影法的 A1g 行 = δ_ij/√{ell}", col, np.eye(ell).ravel() / math.sqrt(ell))
    d.check("(6.2.3) 直接平均（更正的根號）＝ δ_ij/√ℓ", direct, np.eye(ell) / math.sqrt(ell))
    d.check("十個 O_h irrep 的純量係數 = 1/√ℓ", list(allcol.values()), [1 / math.sqrt(S.dim(a)) for a in S.names])
    d.check_true("模組核對 (6.2.5)–(6.2.6)：O_h、O、C3、T（含第二型）",
                 all(SP.scalar_cg_check(_S(g)) for g in ("Oh", "O", "C3", "T")))

    @d.plot(size=(9.5, 3.8))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), col.reshape(ell, ell), _m(alpha) + r"$\otimes$" + _m(alpha) + r" 的 $A_{1g}$ 行（$i\times j$）",
              xt=[str(j + 1) for j in range(ell)], yt=[str(i + 1) for i in range(ell)], fs=9, fmt="{:.4f}")
        ax = fig.add_subplot(1, 2, 2)
        x = np.arange(len(S.names))
        ax.bar(x, list(allcol.values()), color=PALETTE[0], label="投影法")
        ax.plot(x, [1 / math.sqrt(S.dim(a)) for a in S.names], "r_", ms=18, mew=2, label=r"$1/\sqrt{\ell}$")
        ax.set_xticks(x)
        ax.set_xticklabels([_m(a) for a in S.names], fontsize=8)
        ax.set_ylabel(r"$\mathcal{C}^{\alpha\alpha 0}_{11}$")
        ax.legend()


@demo("6.2B", "三型 irrep 與對稱／反對稱平方 (6.2.7)", pages="pp. 465–466")
def irrep_types_and_squares(d):
    fs, ty = {}, {}
    for g in ("O", "C3", "T", "Q"):
        S = _S(g)
        for a in S.names:
            fs[(g, a)] = SP.fs_indicator(S, a)
            ty[(g, a)] = SP.irrep_type(S, a)
    d.value("fs_indicator", fs)
    d.value("irrep_type", ty)
    O = _S("O")
    sq = d.value("squares_O", {a: SP.sym_squares(O, a) for a in ("E", "T_1", "T_2")})
    cs = {a: SP.cg_symmetry(O, a) for a in sq}
    d.say("Frobenius–Schur 指標 (1/°G)Σχ(g²)：+1 第一型（實）、0 第二型（與共軛不等價，成對出現）、−1 第三型（必複但與共軛等價）。")
    d.say("O 全是 +1；C3 的 0_3, 1_3, 2_3 → 1, 0, 0；T 的 A, ¹E, ²E, T → 1, 0, 0, 1；四元數群的二維 irrep → −1。")
    d.say("α⊗α 的對稱部分特徵標 χ₊ = (χ(g)² + χ(g²))/2、反對稱 χ₋ = (χ(g)² − χ(g²))/2 (6.2.7)；C_{ij,m} = ±C_{ji,m}。")
    d.say("O：[E]² = A1⊕E / A2、[T1]² = [T2]² = A1⊕E⊕T2 / T1（斜線左邊對稱、右邊反對稱）。")
    d.say("書上筆誤：p. 465 引的「Eq. (6.1.1)」應為 (6.1.19c)。")
    tmap = {1: 1, 2: 0, 3: -1}
    d.check("FS 指標 ＝ 不變雙線性型判型（第二種算法）", list(fs.values()), [tmap[t] for t in ty.values()])
    d.check_true("對稱／反對稱平方 ＝ 耦合係數行的 ij↔ji 對稱性（第二種算法）",
                 all(set(sq[a][0]) == {g for (g, w), s in cs[a].items() if s == 1}
                     and set(sq[a][1]) == {g for (g, w), s in cs[a].items() if s == -1} for a in sq))
    d.check("對稱部分維數 = ℓ(ℓ+1)/2", [sum(O.dim(g) * n for g, n in sq[a][0].items()) for a in sq],
            [O.dim(a) * (O.dim(a) + 1) // 2 for a in sq])

    @d.plot(size=(10.5, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        keys = list(fs)
        x = np.arange(len(keys))
        ax.bar(x, [fs[k] for k in keys], color=[PALETTE[{"O": 0, "C3": 1, "T": 2, "Q": 3}[k[0]]] for k in keys])
        ax.set_xticks(x)
        ax.set_xticklabels([f"{g}\n" + _m(a) for g, a in keys], fontsize=7)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylabel("Frobenius–Schur 指標")
        ax.set_ylim(-1.3, 1.3)
        ax = fig.add_subplot(1, 2, 2)
        xs = np.arange(len(sq))
        bottom = np.zeros(len(sq))
        allg = []
        for a in sq:
            for part in (0, 1):
                for g in sq[a][part]:
                    if (g, part) not in allg:
                        allg.append((g, part))
        for n, (g, part) in enumerate(allg):
            h = np.array([O.dim(g) * sq[a][part].get(g, 0) for a in sq])
            ax.bar(xs, h, bottom=bottom, color=PALETTE[n % 10], hatch="//" if part else None, edgecolor="k", lw=0.5,
                   label=_m(g) + ("（反對稱）" if part else "（對稱）"))
            bottom += h
        ax.set_xticks(xs)
        ax.set_xticklabels([r"$[" + a + r"]^2$" for a in sq])
        ax.set_ylabel("維數")
        ax.legend(fontsize=7, ncol=2)


@demo("6.2C", "重複的 irrep：T 群的 T⊗T = A + ¹E + ²E + 2T", pages="p. 466")
def repeated_irreps_t_group(d):
    T, O = _S("T"), _S("O", "tetragonal")
    freq = d.value("frequencies", SP.diag_frequencies("T", "T", T))
    dec = T.decompose(T.chi("T") ** 2)
    C, cols = SP.cg(T, "T", "T")
    d.value("C", C)
    d.value("cols", cols)
    iT = _cols_of(cols, "T")
    PT = C[:, iT] @ C[:, iT].conj().T
    CO, cO = SP.cg(O, "T_1", "T_1")
    i12 = _cols_of(cO, "T_1") + _cols_of(cO, "T_2")
    PO = CO[:, i12] @ CO[:, i12].conj().T
    ov = d.value("overlap_T_vs_T1T2", np.abs(C[:, iT].conj().T @ CO[:, i12]))
    d.say("T（12 個轉動）的 T⊗T = A ⊕ ¹E ⊕ ²E ⊕ 2T (6.2.10)：T 出現兩次，耦合係數多了重數指標 ω。")
    d.say("投影法加 Gram–Schmidt 可以給兩份正交的 T，但哪兩份不唯一——任何 2×2 么正混合都行。")
    d.say("借超群 O：T 的 T 就是 O 的 T1 限制下來，O 的 T1⊗T1 = A1⊕E⊕T1⊕T2，T1 與 T2 正好把兩份 T 分開（E → ¹E⊕²E）。")
    d.say("書上說一般的重數問題仍未解決；這裡的核對只用與選法無關的量：T 的整個同型投影 = O 的 P^{T1} + P^{T2}。")
    d.check("頻率：類和公式 ＝ χ^T 平方直接分解", freq, dec)
    d.check_true("兩份 T 的 C 么正且約化 T⊗T（12 個元素）",
                 np.allclose(C.conj().T @ C, np.eye(9)) and SP.cg_reduces(T, "T", "T", C, cols))
    d.check("T 的同型投影（兩份）＝ O 的 T1 與 T2 投影之和（第二種算法）", PT, PO)

    @d.plot(size=(10, 4))
    def _(fig):
        lab = [f"{i}{j}" for i in range(1, 4) for j in range(1, 4)]
        _heat(fig.add_subplot(1, 2, 1), np.abs(C), "$|\\mathcal{C}|$（T 群，投影法）", xt=[_m(c) + f"{w + 1}.{m + 1}" for c, w, m in cols],
              yt=lab, fs=6, rot=90)
        _heat(fig.add_subplot(1, 2, 2), ov, "兩份 T 與 O 的 $T_1$、$T_2$ 行的重疊", xt=[_m(cO[k][0]) + f"{cO[k][2] + 1}" for k in i12],
              yt=[f"T{cols[k][1] + 1}.{cols[k][2] + 1}" for k in iT], fs=7)


@demo("6.2D", "耦合係數的正交、完備與因式分解引理", pages="pp. 466–467")
def cg_orthonormality_completeness(d, group="O", a="T_1", b="T_2"):
    S = _S(group)
    C, cols = SP.cg(S, a, b)
    la, lb = S.dim(a), S.dim(b)
    Da, Db = S.stack(a), S.stack(b)
    err = 0.0
    sample = None
    for g in dict.fromkeys(c for c, _, _ in cols):
        Dg = S.stack(g)
        lg = S.dim(g)
        L = lg / S.order * np.einsum("gik,gjl,gmn->ijmkln", Da, Db, Dg.conj())
        R = np.zeros_like(L)
        for w in sorted({w for c, w, _ in cols if c == g}):
            Cw = C[:, _cols_of(cols, g, w)].reshape(la, lb, lg)
            R = R + np.einsum("ijm,kln->ijmkln", Cw, Cw.conj())
        err = max(err, float(np.abs(L - R).max()))
        if sample is None or lg > sample[0]:
            sample = (lg, L.ravel().real, R.ravel().real, g)
    d.value("C", C.real)
    d.value("cols", cols)
    d.value("lemma_max_error", err)
    d.value("decomposition", {g: sum(1 for c, w, m in cols if c == g and m == 0) for g in dict.fromkeys(c for c, _, _ in cols)})
    d.say(f"耦合係數矩陣 C 的行正交歸一 Σ_ij C*_ij,m C_ij,m' = δ (6.2.12a)、列完備 Σ C_ij,m C*_i'j',m = δ (6.2.12b)：C 是么正。")
    d.say("反過來 𝒟^a⊗𝒟^b = C(⊕𝒟^γ)C† (6.2.13)–(6.2.14)。")
    d.say("因式分解引理 (6.2.15)：(ℓ^γ/°G)Σ_g 𝒟^a_ik 𝒟^b_jl 𝒟^{γ*}_mn = Σ_ω C^{abγ_ω}_{ij,m} C^{abγ_ω*}_{kl,n}——三個矩陣元的群平均拆成兩個耦合係數。")
    d.say(f"這裡 {group} 群的 {_nm(a)}⊗{_nm(b)} = {_dec(d.values['decomposition'])}；第 6.4 節的 Wigner–Eckart 定理就從這條引理來。")
    d.check("C†C = 1（正交歸一）", C.conj().T @ C, np.eye(C.shape[1]))
    d.check("CC† = 1（完備）", C @ C.conj().T, np.eye(C.shape[0]))
    d.check("(6.2.15) 左右兩邊：自己用 einsum 逐指標比（最大誤差）", err, 0.0)
    d.check_true("模組核對：O_h 的 T1u⊗T1u 么正、T 群 T⊗T→T（兩份 ω）的引理",
                 SP.unitarity_check(_S("Oh"), "T_{1u}", "T_{1u}") and SP.factorization_lemma(_S("T"), "T", "T", "T"))

    @d.plot(size=(9.5, 4))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), np.abs(C.conj().T @ C), r"$|\mathcal{C}^\dagger\mathcal{C}|$", fs=6, fmt="{:.0f}")
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(sample[1], sample[2], "o", ms=3, color=PALETTE[0], label=f"γ = {_nm(sample[3])} 的全部指標")
        lim = max(1e-3, np.abs(sample[1]).max()) * 1.1
        ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.7, label="y = x")
        ax.set_xlabel(r"左邊 $(\ell^\gamma/{}^\circ G)\sum_g \mathcal{D}\mathcal{D}\mathcal{D}^*$")
        ax.set_ylabel(r"右邊 $\sum_\omega \mathcal{C}\mathcal{C}^*$")
        ax.legend()


# ======================================================================== §6.3A–C
@demo("6.3A", "對稱定義的單位向量：四方與三方", pages="pp. 467–469")
def symmetry_unit_vectors(d):
    S, St = _S("Oh"), _S("Oh", "trigonal")
    chi = d.value("vector_chi", np.array([np.trace(_V3(g)) for g in S.elems]))
    dec = d.value("vector_irreps", S.decompose(chi))
    U = _intertwiner(S, "T_{1u}", St, "T_{1u}").real
    if U[:, 2].sum() < 0:
        U = -U
    d.value("U_trig", U)
    v1, v2, v3 = (d.value(f"v{k + 1}", U[:, k]) for k in range(3))
    rot = d.value("D_T1u_trig_r1", St.D["T_{1u}"]["r1"].real)
    d.say(f"O_h 作用在 3 維向量上的 48 個 3×3 矩陣，跡分解 = {_dec(dec)}：x̂1, x̂2, x̂3 是 T1u 的一組基底 (6.3.1)。")
    d.say("四方鏈 O_h ⊃ D4h：x̂3 沿 C4 軸（A2u），x̂1, x̂2 成 E_u 的一對。")
    d.say("三方鏈 O_h ⊃ D3d：v̂3 = (111)/√3 沿 C3 軸（A2u），v̂1, v̂2 在垂直面上成 E_u (6.3.2)–(6.3.3)；r1 在 (v̂1, v̂2) 上轉 120°。")
    d.say("換基矩陣 U 由 Schur 交織算子 Σ_g 𝒱(g) X 𝒟^{T1u}_三方(g)† 求出，不必猜。")
    d.say("書上筆誤：p. 468 的 D3 應為 D3d、x̂¹ 應為 x̂²；(6.3.3b) 的 O_h ⊃ D3d ⊃ C2v 應為 C2h。")
    d.check("向量表示 = T1u（特徵標分解）", dec, {"T_{1u}": 1})
    d.check("v̂3 = (111)/√3", v3, np.ones(3) / math.sqrt(3))
    d.check("U 正交，且 𝒱(g)U = U𝒟^{T1u}_三方(g) 對 48 個 g", [np.abs(U.T @ U - np.eye(3)).max(),
            max(np.abs(_V3(g) @ U - U @ St.D["T_{1u}"][g].real).max() for g in S.elems)], [0.0, 0.0])
    d.check("r1 固定 v̂3、R3 固定 x̂3（轉軸）", [_V3("r1") @ v3, _V3("R3") @ np.array([0, 0, 1.0])], [v3, np.array([0, 0, 1.0])])

    @d.plot(size=(6.4, 5.2))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        for s in (-1, 1):
            for t in (-1, 1):
                for k in range(3):
                    p = np.zeros((2, 3)) + 0.0
                    p[:, k] = [-1, 1]
                    p[:, (k + 1) % 3] = s
                    p[:, (k + 2) % 3] = t
                    ax.plot(*(0.6 * p.T), color="0.8", lw=0.7)
        E3 = np.eye(3)
        for k in range(3):
            ax.quiver(0, 0, 0, *E3[k], color=PALETTE[0], arrow_length_ratio=0.12)
            ax.text(*(1.12 * E3[k]), r"$\hat x_" + str(k + 1) + "$", color=PALETTE[0])
            ax.quiver(0, 0, 0, *U[:, k], color=PALETTE[1], arrow_length_ratio=0.12)
            ax.text(*(1.15 * U[:, k]), r"$\hat v_" + str(k + 1) + "$", color=PALETTE[1])
        ax.set_xlim(-1, 1)
        ax.set_ylim(-1, 1)
        ax.set_zlim(-1, 1)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel("z")
        ax.set_title("藍：四方 $\\hat x_i$　紅：三方 $\\hat v_i$（$\\hat v_3$ ∥ (111)）")


@demo("6.3B", "九個單位張量 (6.3.6)", pages="pp. 469–470")
def unit_tensors_nine(d):
    T = d.value("tensors", SP.unit_tensors())
    keys = SP.TENSOR_KEYS
    stack = np.array([T[k] for k in keys])
    book = np.array([SP.CG_619C_BOOK[:, n].reshape(3, 3) for n in range(9)])
    gram = d.value("gram", np.einsum("aij,bij->ab", stack, stack))
    sym = [np.allclose(t, t.T) for t in stack]
    d.say("兩個向量的直積 x̂_i x̂_j 有 9 個；用 T1u⊗T1u 的耦合係數組合：T̂^γ_m = Σ C_ij,m x̂_i x̂_j (6.3.4)。")
    d.say("T̂^{A1g} = 1/√3、T̂^{Eg}_1 = diag(1,1,−2)/√6、T̂^{Eg}_2 = diag(−1,1,0)/√2、T̂^{T1g}（反對稱）、T̂^{T2g}（對稱的 yz, xz, xy）(6.3.6)。")
    d.say("它們在 O_h 下照 irrep 變換：𝒱T̂^γ_m𝒱ᵀ = Σ 𝒟^γ_m'm T̂^γ_m' (6.3.5)；九個矩陣就是表 (6.1.19c) 的九行（非 kosher 的張量）。")
    d.say("A1g、Eg、T2g 是對稱張量（6 個），T1g 是反對稱（3 個）——之後的應力、應變、極化率都用這個分法。")
    d.check("模組的張量 ＝ 書上表 (6.1.19c) 的行（reshape 成 3×3）", stack, book)
    d.check("Frobenius 內積正交歸一", gram, np.eye(9))
    d.check_true("48 個 g 下照 irrep 變換 (6.3.5)（模組核對）", SP.tensor_transform_check())
    d.check("對稱的是 A1g、Eg、T2g，反對稱的是 T1g", sym, [k[0] != "T_{1g}" for k in keys])

    @d.plot(size=(7.5, 6.2))
    def _(fig):
        ax = fig.add_subplot()
        big = np.full((11, 11), np.nan)
        for n in range(9):
            r, c = divmod(n, 3)
            big[4 * r:4 * r + 3, 4 * c:4 * c + 3] = stack[n]
        ax.imshow(big, cmap="RdBu_r", vmin=-0.9, vmax=0.9)
        for n, k in enumerate(keys):
            r, c = divmod(n, 3)
            ax.text(4 * c + 1, 4 * r - 0.75, r"$\hat{\mathbf{T}}^{" + k[0] + "}_" + str(k[1] + 1) + "$", ha="center", fontsize=9)
            for (i, j), x in np.ndenumerate(stack[n]):
                if abs(x) > 1e-9:
                    ax.text(4 * c + j, 4 * r + i, f"{x:.2f}".replace("-", "−"), ha="center", va="center", fontsize=7)
        ax.set_xlim(-0.6, 10.6)
        ax.set_ylim(10.6, -1.4)
        ax.axis("off")


@demo("6.3C", "二次多項式與點對稱諧函數 (6.3.7)–(6.3.9)", pages="pp. 470–471")
def quadratic_polynomials(d, g="R3"):
    import sympy as sp
    P = d.value("polys", SP.poly_from_tensors())
    o3 = d.value("o3_to_Oh", SP.o3_labels())
    x, y, z = SP.XS
    eq = all(sp.simplify(P[k] - SP.POLY_639.get(k, 0)) == 0 for k in P)
    V = _V3(g)
    pts = np.random.default_rng(6).normal(size=(12, 3))
    fE = [sp.lambdify((x, y, z), P[("E_g", m)]) for m in range(2)]
    A = np.array([[f(*p) for f in fE] for p in pts])
    B = np.array([[f(*(V.T @ p)) for f in fE] for p in pts])
    Dfit = d.value("D_Eg_from_polys", np.linalg.lstsq(A, B, rcond=None)[0])
    Drep = d.value("D_Eg_rep", _S("Oh", "nonkosher").D["E_g"][g].real)
    d.say("把單位張量的 x̂_i 換成座標 x_i：p^γ_m = Σ C_ij,m x_i x_j (6.3.7)；反對稱的 T1g 變成 0。")
    d.say("(6.3.9)：(x²+y²+z²)/√3 ∈ A1g；(x²+y²−2z²)/√6、(−x²+y²)/√2 ∈ Eg；√2yz、√2xz、√2xy ∈ T2g。")
    d.say("O3 的 1⊗1 = 0⊕1⊕2 ↓ O_h：0⁺ → A1g、1⁺ → T1g、2⁺ → Eg⊕T2g（d 軌域在立方場分成 eg、t2g）。")
    d.say(f"座標跟基向量一樣變 (6.3.8)：p_m(𝒱ᵀx) = Σ 𝒟_m'm p_m'(x)；例 {g}：x² − y² → −(x² − y²)，𝒟^{{Eg}}({g}) = diag(1, −1)。")
    d.check_true("由張量得的多項式 ＝ 書上 (6.3.9)（sympy）", eq)
    d.check("在隨機點上擬合的 𝒟^{Eg}(g) ＝ 表示矩陣（第二種算法）", Dfit, Drep, tol=1e-8)
    d.check_true("48 個 g 的多項式變換 (6.3.8)（模組核對）", SP.poly_transform_check())
    d.check("2⁺ ↓ O_h = Eg ⊕ T2g", o3["2^+"], {"E_g": 1, "T_{2g}": 1})

    @d.plot(size=(10.5, 3.6))
    def _(fig):
        u = np.linspace(-1, 1, 121)
        X, Y = np.meshgrid(u, u)
        panels = [(("E_g", 1), "xy", r"$p^{E_g}_2=(-x^2+y^2)/\sqrt{2}$"), (("T_{2g}", 2), "xy", r"$p^{T_{2g}}_3=\sqrt{2}\,xy$"),
                  (("E_g", 0), "xz", r"$p^{E_g}_1$（$y=0$ 平面）")]
        for n, (k, plane, ttl) in enumerate(panels):
            ax = fig.add_subplot(1, 3, n + 1)
            f = sp.lambdify((x, y, z), P[k])
            Z = f(X, Y, 0 * X) if plane == "xy" else f(X, 0 * X, Y)
            Z = np.broadcast_to(Z, X.shape)
            ax.contourf(X, Y, Z, 21, cmap="RdBu_r")
            ax.contour(X, Y, Z, [0], colors="k", linewidths=0.7)
            ax.set_aspect("equal")
            ax.set_xlabel("x")
            ax.set_ylabel("y" if plane == "xy" else "z")
            ax.set_title(ttl, fontsize=9)
            ax.grid(False)


# ======================================================================== §6.3D–F
@demo("6.3D", "應力與應變的對稱化分量", pages="pp. 471–476")
def stress_strain_components(d, p=1.0, amp=0.25):
    ex = d.value("stress_examples_module", SP.stress_examples())
    mats = {"pressure": p * np.eye(3), "uniaxial": np.diag([0.0, 0.0, 1.0]),
            "shear12": np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]]), "torque": np.array([[0, 0, 0], [0, 0, 1.0], [0, -1.0, 0]])}
    comps = d.value("components", {n: SP.tensor_components(M) for n, M in mats.items()})
    F = d.value("face_forces_shear", SP.face_forces(mats["shear12"]))
    S0 = d.value("strain_Eg1", amp * SP.unit_tensors()[("E_g", 0)])
    Snum = d.value("strain_numeric", SP.strain_of_displacement(lambda r: S0 @ r))
    rng = np.random.default_rng(3)
    M = rng.normal(size=(3, 3))
    back = SP.tensor_from_components(SP.tensor_components(M))
    d.say("面上的力 𝐅(P) = T·n̂ (6.3.10)；立方體第 j 面受力 𝐅(j) = T·x̂_j = Σ_i T_ij x̂_i (6.3.12)。")
    d.say(f"對稱化分量 𝒯^γ_m = Σ C_ij,m 𝒯_ij (6.3.13)：等向壓力 p → 𝒯^{{A1g}} = √3p = {comps['pressure'][('A_{1g}', 0)]:.4f}；"
          f"純張力 ẑẑ → 𝒯^{{A1g}} = 0.5774、𝒯^{{Eg}}_1 = −0.8165。")
    d.say("剪切 𝒯_12 = 𝒯_21 = 1 → 𝒯^{T2g}_3 = √2；扭矩 𝒯_23 = −𝒯_32 = 1 → 𝒯^{T1g}_1 = √2（平衡時扭矩為零，只剩 6 個分量）。")
    d.say(f"應變 S = ∇𝐬 (6.3.14)：均勻應變 𝐬(𝐫) = 𝒮𝐫，例 𝒮 = {amp}·T̂^{{Eg}}_1（x、y 伸長、z 縮短，體積不變）；轉動 T1g 不算應變。")
    d.say("書上筆誤：Fig. 6.3.4 的 S^E_2 應為 (−x1x1 + x2x2)/√2；Fig. 6.3.2 圖說的 fore 應為 force。")
    nz = lambda c: {k: v for k, v in c.items() if abs(v) > 1e-12}  # noqa: E731
    d.check_true("四個例子：自己造的張量 ＝ 模組的 stress_examples（p = 1 時）",
                 p != 1.0 or all(nz(comps[n]).keys() == ex[n].keys() and np.allclose(list(nz(comps[n]).values()), list(ex[n].values())) for n in ex))
    d.check("等向壓力 → 𝒯^{A1g} = √3p、純張力 → (1/√3, −2/√6)",
            [comps["pressure"][("A_{1g}", 0)], comps["uniaxial"][("A_{1g}", 0)], comps["uniaxial"][("E_g", 0)]],
            [math.sqrt(3) * p, 1 / math.sqrt(3), -2 / math.sqrt(6)])
    d.check("(6.3.13a) 再 (6.3.13b) 還原任意 3×3 張量", back, M)
    d.check("面力 𝐅(j) = T 的第 j 行", np.array(F), mats["shear12"].T)
    d.check("數值微分的應變 ＝ 𝒮（均勻應變與點無關）", Snum, S0, tol=1e-6)

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        keys = SP.TENSOR_KEYS
        x = np.arange(9)
        names = {"pressure": "等向壓力", "uniaxial": "純張力 $\\hat z\\hat z$", "shear12": "剪切 12", "torque": "扭矩 23"}
        for n, k in enumerate(mats):
            ax.bar(x + (n - 1.5) * 0.2, [comps[k][kk] for kk in keys], 0.2, color=PALETTE[n], label=names[k])
        ax.set_xticks(x)
        ax.set_xticklabels([_m(g) + f"{m + 1}" for g, m in keys], fontsize=8, rotation=45)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylabel(r"$\mathcal{T}^\gamma_m$")
        ax.legend(fontsize=7)
        ax = fig.add_subplot(1, 2, 2)
        sq = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [-1, -1]], float) * 0.5
        ax.plot(sq[:, 0], sq[:, 1], "k--", lw=1, label="原來")
        de = sq + sq @ np.array([[S0[0, 0], S0[0, 2]], [S0[2, 0], S0[2, 2]]]).T
        ax.plot(de[:, 0], de[:, 1], color=PALETTE[1], lw=2, label=r"$\mathcal{S}=" + f"{amp}" + r"\,\hat{\mathbf{T}}^{E_g}_1$")
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("z")
        ax.set_title("均勻應變的截面（$y=0$）")
        ax.legend(fontsize=8)


@demo("6.3E", "彈性常數的個數：81 → 36 → 21 → 3", pages="pp. 476–481")
def elastic_constant_counts(d):
    bf = d.value("counts_bruteforce", SP.elastic_counts())
    ch = d.value("counts_characters", SP.elastic_counts_chars())
    S = _S("Oh")
    St = S.stack("T_{1u}")
    chi2 = np.einsum("gii->g", St @ St)
    sym2 = d.value("Sym2_vector", S.decompose((S.chi("T_{1u}") ** 2 + chi2) / 2))
    own = (sum(f * f for f in sym2.values()), sum(f * (f + 1) // 2 for f in sym2.values()))
    d.say("Hooke 定律 𝒯_hi = Σ k_hi,jk 𝒮_jk (6.3.15)：一般 3⁴ = 81 個；應力、應變各對稱 → 36；能量存在（互易）→ 21。")
    d.say("張量定理 (6.3.20)：對稱標記相同的兩個分量之間最多一個常數；O_h 的應力、應變都是 A1g⊕Eg⊕T2g，6×6 的表只有對角的 k^{A1}, k^E, k^{T2} (6.3.22)。")
    d.say(f"所以立方晶體 36 → {bf['Oh']['36']}、21 → {bf['Oh']['21']}；等向（O3）只剩 2 個；D4h：{bf['D4h']['36']} → {bf['D4h']['21']}；C3v：{bf['C3v']['36']} → {bf['C3v']['21']}。")
    d.say("書上筆誤：(6.3.15a) 正文的 𝒮_ik 應為 𝒮_jk；(6.3.18)、(6.3.19)、(6.3.21) 的 (A2g) 應為 (B2g)。")
    d.check("O_h：暴力法（解不變方程）＝ 張量定理（特徵標）", [bf["Oh"]["36"], bf["Oh"]["21"]], list(ch["Oh"][:2]))
    d.check("D4h、C3v：暴力法 ＝ 張量定理", [bf["D4h"]["36"], bf["D4h"]["21"], bf["C3v"]["36"], bf["C3v"]["21"]],
            [*ch["D4h"], *ch["C3v"]])
    d.check("自己算 Sym²(T1u) = A1g⊕Eg⊕T2g → Σf² = 3、Σf(f+1)/2 = 3", own, (bf["Oh"]["36"], bf["Oh"]["21"]))
    d.check("沒有對稱：81、36、21", list(bf["none"].values()), [81, 36, 21])

    @d.plot(size=(8.5, 4))
    def _(fig):
        ax = fig.add_subplot()
        cases = ["none", "Oh", "iso", "D4h", "C3v"]
        names = ["無對稱", "$O_h$", "等向", "$D_{4h}$", "$C_{3v}$"]
        x = np.arange(len(cases))
        for n, kk in enumerate(("81", "36", "21")):
            h = [bf[c][kk] for c in cases]
            ax.bar(x + (n - 1) * 0.26, h, 0.26, color=PALETTE[n], label={"81": "全部 81", "36": "對稱 36", "21": "互易 21"}[kk])
            for xi, hi in zip(x, h):
                ax.text(xi + (n - 1) * 0.26, hi * 1.08, str(hi), ha="center", fontsize=7)
        ax.set_yscale("log")
        ax.set_ylim(1, 200)
        ax.set_xticks(x)
        ax.set_xticklabels(names)
        ax.set_ylabel("獨立常數的個數")
        ax.legend()


@demo("6.3E", "彈簧模型的模數與立方各向異性 (6.3.29)–(6.3.43)", pages="pp. 481–489")
def elastic_moduli_springs(d, j=1, k=1, l=1):
    from fractions import Fraction
    kA, kE, kT2 = d.value("k_sym", SP.spring_model(j, k, l))
    bonds = d.value("k_bonds", SP.spring_model_bonds(j, k, l))
    mod = d.value("moduli_exact", SP.moduli(Fraction(kA), Fraction(kE), Fraction(kT2)))
    num = d.value("moduli_numeric", SP.moduli_numeric(kA, kE, kT2))
    A_cr = d.value("anisotropy", {c: SP.anisotropy(*v) for c, v in SP.CUBIC_KITTEL.items()})
    own = {c: (c11 - c12 - 2 * c44) / c44 for c, (c11, c12, c44) in SP.CUBIC_KITTEL.items()}
    d.value("moduli_float", {n: float(v) for n, v in mod.items()})
    d.say(f"鈣鈦礦（SrTiO₃）的中心力彈簧 j, k, l = {j}, {k}, {l}（單位 1/4a）：k^{{A1}} = j+4k+4l = {kA}、k^E = j+k+l = {kE}、k^{{T2}} = 2k+2l = {kT2} (6.3.41)。")
    d.say("Cartesian ↔ 對稱化 (6.3.27)–(6.3.28)：k_11,11 = k^{A1}/3 + 2k^E/3、k_11,22 = (k^{A1} − k^E)/3、k_12,12 = k^{T2}/2。")
    d.say(f"模數：B = k^{{A1}}/3 = {mod['B']}、μ = k^{{T2}}/2 = {mod['mu']}、Y = 3k^Ek^{{A1}}/(2k^{{A1}}+k^E) = {mod['Y']}、σ = (k^{{A1}}−k^E)/(2k^{{A1}}+k^E) = {mod['sigma']}。")
    d.say(f"各向異性 A = (k_11,11 − k_11,22 − 2k_12,12)/k_12,12 (6.3.43) = {mod['A']}；k^E = k^{{T2}} 時 A = 0（等向，例 j = 2, k = l = 1）。")
    d.say("Kittel 的立方晶體：" + "、".join(f"{c} {a:.2f}" for c, a in A_cr.items()) + "（Fig. 6.3.9 的標記）。")
    d.say("書上筆誤：(6.3.28)ₓ 的 k_11,11 + 2k_11,12 應為 2k_11,22；(6.3.36b) 的 σ 定義少了除號；Fig. 6.3.9 兩軸標反了。")
    d.check("(6.3.41) 公式 ＝ 逐根彈簧加總的晶格（暴力法）", [kA, kE, kT2], [bonds["kA"], bonds["kE"], bonds["kT2"]])
    d.check("B、μ、Y、σ：公式（精確分數）＝ 對 Cartesian 張量做三個「實驗」", [float(mod[n]) for n in ("B", "mu", "Y", "sigma")],
            [num[n] for n in ("B", "mu", "Y", "sigma")])
    d.check("B = Y/3(1−2σ) (6.3.38)（精確）", mod["B"], mod["Y"] / (3 * (1 - 2 * mod["sigma"])))
    d.check("中心力彈簧滿足 Cauchy 關係 k_11,22 = k_12,12", mod["k1122"], mod["k1212"])
    d.check("各向異性：模組 ＝ 自己的公式", list(A_cr.values()), list(own.values()))
    d.check_true("與 Fig. 6.3.9 標的一位小數相符", all(abs(A_cr[c] - a) <= 0.051 for c, a in SP.FIG639_A_BOOK.items()))

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        names = ["B", "mu", "Y", "sigma", "A", "k1111", "k1122", "k1212"]
        tex = ["$B$", r"$\mu$", "$Y$", r"$\sigma$", "$A$", "$k_{11,11}$", "$k_{11,22}$", "$k_{12,12}$"]
        vals = [float(mod[n]) for n in names]
        ax.bar(range(len(names)), vals, color=[PALETTE[n % 10] for n in range(len(names))])
        for n, v in enumerate(vals):
            ax.text(n, v + (0.1 if v >= 0 else -0.1), f"{v:.4g}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(tex)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_title(f"彈簧模型 j, k, l = {j}, {k}, {l}（單位 1/4a）")
        ax = fig.add_subplot(1, 2, 2)
        cs = list(A_cr)
        ax.bar(range(len(cs)), [A_cr[c] for c in cs], color=PALETTE[0], label="Kittel 常數算的 $A$")
        ax.plot([n for n, c in enumerate(cs) if c in SP.FIG639_A_BOOK], [SP.FIG639_A_BOOK[c] for c in cs if c in SP.FIG639_A_BOOK],
                "r_", ms=14, mew=2, label="Fig. 6.3.9 的標記")
        ax.set_xticks(range(len(cs)))
        ax.set_xticklabels(cs, fontsize=8)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylabel("各向異性 $A$")
        ax.legend(fontsize=8)


@demo("6.3F", "C3v 下的電場與磁場；電致與磁致伸縮", pages="pp. 489–492")
def c3v_electric_magnetic_fields(d):
    S = _S("C3v")
    ME = {g: SP.c3v_field(g, "E") for g in S.elems}
    MB = {g: SP.c3v_field(g, "B") for g in S.elems}
    chiE = d.value("chi_E", np.array([np.trace(ME[g]) for g in S.elems]))
    chiB = d.value("chi_B", np.array([np.trace(MB[g]) for g in S.elems]))
    decE, decB = S.decompose(chiE), S.decompose(chiB)
    d.value("irreps", {"E": decE, "B": decB})
    e1 = np.array([1.0, 0, 0])
    rE1 = d.value("rE1", ME["r"] @ e1)
    s3B1 = d.value("s3B1", MB["s3"] @ e1)
    s3E2 = d.value("s3E2", ME["s3"] @ np.array([0, 1.0, 0]))
    DE = S.D["E"]
    own = sum(DE[g][0, 1].conjugate() * (MB[g] @ e1) for g in S.elems).real * 2 / 6
    P12 = d.value("P12_B1", SP.p3_12("B"))
    d.value("P12_B1_book", SP.p3_12_book())
    st = d.value("striction", SP.striction_counts())
    stc = SP.striction_counts_chars()
    d.say("電場是極向量：鏡面 σ3 照普通方式反射；磁場是軸向量（電流環），多乘 det = −1：σ3𝐁3 = −𝐁3（電流環反向）(Fig. 6.3.10)。")
    d.say(f"跡（1, r, r², σ1, σ2, σ3）：𝐄 = {chiE.real.astype(int).tolist()} → {_dec(decE)} (6.3.46)；𝐁 = {chiB.real.astype(int).tolist()} → {_dec(decB)} (6.3.48)。")
    d.say("r𝐄1 = −½𝐄1 + (√3/2)𝐄2、σ3𝐄2 = −𝐄2；σ3𝐁1 = −𝐁1、σ3𝐁2 = 𝐁2（Fig. 6.3.11，更正後）。")
    d.say("基本算子 P^E_12 = (2/6)Σ𝒟^E_12(g)* g (6.3.47)：P^E_12 B̂1 = −B̂2 ⇒ B̂1 = B̂^E_2、B̂2 = −B̂^E_1、B̂3 = B̂^{A2}。")
    d.say(f"伸縮 𝒮_ij = Σ ε_ij,k ℰ_k (6.3.50)：C3v 的應變 = 2A1⊕2E ⇒ 電致 {st[('C3v', 'E')]} 個、磁致 {st[('C3v', 'B')]} 個；O_h 都是 0。")
    d.say("書上筆誤：Fig. 6.3.11 的 rE1 = ½E1 + … 應為 −½E1 + …；(6.3.47) 的每個 3/2 應為 √3/2（照印算得 −3B̂2）。")
    d.check("𝐄 → A1⊕E、𝐁 → A2⊕E（自己分解 ＝ 模組）", {"E": decE, "B": decB}, SP.c3v_field_irreps())
    d.check("r𝐄1 = (−½, √3/2, 0)、σ3𝐁1 = −𝐁1、σ3𝐄2 = −𝐄2", [rE1, s3B1, s3E2],
            [np.array([-0.5, math.sqrt(3) / 2, 0]), -e1, np.array([0, -1.0, 0])])
    d.check("P^E_12 B̂1：模組 ＝ 自己的投影求和 ＝ −B̂2", [P12, own], [np.array([0, -1.0, 0])] * 2)
    d.check("伸縮常數：暴力法 ＝ Hom 維數（特徵標）", [st[("C3v", "E")], st[("C3v", "B")]], [stc["E"], stc["B"]])

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        tri = np.array([[math.cos(math.radians(a)), math.sin(math.radians(a))] for a in (0, 120, 240, 0)])
        ax.plot(tri[:, 0], tri[:, 1], "k-", lw=0.8)
        for a, nm in ((0, r"$\sigma_3$"), (60, r"$\sigma_2$"), (120, r"$\sigma_1$")):
            c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
            ax.plot([-1.2 * c, 1.2 * c], [-1.2 * s, 1.2 * s], ":", color="0.5", lw=0.8)
            ax.text(1.27 * c, 1.27 * s, nm, ha="center", va="center", fontsize=8)
        e2 = np.array([0, 0.85, 0])
        arr = [(e1, PALETTE[0], r"$\mathbf{E}_1$", "-", (-0.25, 0.1)), (rE1, PALETTE[0], r"$r\mathbf{E}_1$", "--", (-0.35, 0.05)),
               (e2, PALETTE[2], r"$\mathbf{E}_2$", "-", (0.06, 0.0)), (ME["s3"] @ e2, PALETTE[2], r"$\sigma_3\mathbf{E}_2$", "--", (0.06, -0.05))]
        for v, c, nm, ls, off in arr:
            ax.annotate("", xy=v[:2] * 0.95, xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=c, lw=1.8, ls=ls))
            ax.text(*(v[:2] + np.array(off)), nm, color=c, fontsize=9)
        ax.text(0, -1.62, r"軸向量多乘 $\det$：$\sigma_3\mathbf{B}_1=-\mathbf{B}_1$，$\sigma_3\mathbf{B}_2=\mathbf{B}_2$", ha="center",
                fontsize=8, color=PALETTE[1])
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.8, 1.4)
        ax.set_title("平面上的場（$\\sigma_3$ 沿 $x$）")
        ax.grid(False)
        ax = fig.add_subplot(1, 2, 2)
        x = np.arange(len(S.elems))
        ax.bar(x - 0.2, chiE.real, 0.4, color=PALETTE[0], label=r"$\chi(\mathbf{E})$")
        ax.bar(x + 0.2, chiB.real, 0.4, color=PALETTE[1], label=r"$\chi(\mathbf{B})$")
        ax.set_xticks(x)
        ax.set_xticklabels(["1", "$r$", "$r^2$", r"$\sigma_1$", r"$\sigma_2$", r"$\sigma_3$"])
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylabel("跡")
        ax.legend()


# ======================================================================== §6.4
@demo("6.4A", "六井的不可約張量算子與參數定理", pages="pp. 492–497")
def six_well_tensor_operators(d, H=0.0, S=1.0, T=0.5):
    inv = d.value("invariants", SP.six_invariants())
    VA, VT, VE = inv["A"], inv["T"], inv["E"]
    Hm = d.value("H", SP.six_hamiltonian(H, S, T))
    lev = d.value("levels", {"A_{1g}": H - T - 4 * S, "T_{1u}": H + T, "E_g": H - T + 2 * S})
    back = d.value("params_from_levels", SP.six_from_levels(lev["A_{1g}"], lev["T_{1u}"], lev["E_g"]))
    d.value("first_rows", {"A": VA[0], "T": math.sqrt(3) * VT[0], "E": math.sqrt(2) * VE[0]})
    n_th = d.value("n_params", SP.param_count({"A_{1g}": 1, "E_g": 1, "T_{1u}": 1}))
    n_bf = SP.commutant_count([SP.site_perm(g) for g in _S("Oh").elems])
    n_sf6 = d.value("n_params_SF6_vib", SP.param_count(SP.xf6_selection()["vib"]))
    d.say("單位張量算子 V^γ_m = Σ C_ij,m |α i⟩⟨β j| (6.4.4)，在群下照 𝒟^γ 變 (6.4.5)。")
    d.say("六井有三個不變（A1g）算子 (6.4.8)：|A1g⟩⟨A1g|、Σ|T1u j⟩⟨T1u j|/√3、Σ|Eg j⟩⟨Eg j|/√2；第一列 [1/6…]、[½, −½, 0…]/√3、[⅓, ⅓, −⅙…]/√2。")
    d.say(f"H ↔ [H, −T, −S, −S, −S, −S] = ε^A V1 + √3ε^T V2 + √2ε^E V3 (6.4.9)：本系列 H = {H}、S = {S}、T = {T} → 能階 "
          + "、".join(f"{_nm(g)} {e:g}" for g, e in lev.items()) + "；反推 (6.4.10) 得回原參數。")
    d.say(f"參數定理 (6.4.11)：n = Σ f(f+1)/2；六井 {n_th} 個、SF6 的 15 維振動 {n_sf6} 個。")
    d.say("書上筆誤：(6.4.8b,c) 的列少了負號（三列相加必須是 [1 0 0 0 0 0]）。")
    d.check("V1 + √3V2 + √2V3 = 1（完備；更正的號）", VA + math.sqrt(3) * VT + math.sqrt(2) * VE, np.eye(6))
    d.check("H = ε^A V1 + √3ε^T V2 + √2ε^E V3 (6.4.9)",
            lev["A_{1g}"] * VA + math.sqrt(3) * lev["T_{1u}"] * VT + math.sqrt(2) * lev["E_g"] * VE, Hm)
    d.check("能階公式 ＝ 6×6 直接對角化", np.sort([lev["A_{1g}"]] + [lev["T_{1u}"]] * 3 + [lev["E_g"]] * 2), np.linalg.eigvalsh(Hm))
    d.check("反推 (6.4.10) 得回 H、T、S", [back["H"], back["T"], back["S"]], [H, T, S])
    d.check("參數定理 ＝ 與 48 個置換矩陣對易的對稱矩陣個數（暴力法）", n_th, n_bf)

    @d.plot(size=(9.5, 4))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), Hm, "六井 $H$（第一列 $[H,-T,-S,-S,-S,-S]$）", xt=[str(i) for i in range(1, 7)],
              yt=[str(i) for i in range(1, 7)], fs=8, fmt="{:g}")
        ax = fig.add_subplot(1, 2, 2)
        _levels(ax, 0, [(e, _m(g) + f"（{_S('Oh').dim(g)}）") for g, e in lev.items()], PALETTE[2], fs=9)
        ax.set_xlim(-0.6, 1.6)
        ax.set_xticks([])
        ax.set_ylabel("能量")
        ax.set_title(f"$H={H:g},\\ S={S:g},\\ T={T:g}$")
        ax.grid(False)


@demo("6.4B", "Wigner–Eckart 定理：六井的偶極躍遷與強度", pages="pp. 497–503")
def wigner_eckart_six_well(d):
    st = SP.SIX_STATES
    X = [np.diag(SP.SITES[:, i]).astype(float) for i in range(3)]
    T1 = [st[("T_{1u}", k)] for k in range(3)]
    E = [st[("E_g", j)] for j in range(2)]
    A1 = st[("A_{1g}", 0)]
    M = d.value("M_E_to_T", np.array([[[T1[k] @ X[i] @ E[j] for k in range(3)] for j in range(2)] for i in range(3)]))
    C, cols = SP.cg(_S("Oh"), "T_{1u}", "E_g", ["T_{1u}"])
    C3 = C.real.reshape(3, 2, 3)
    R = d.value("reduced_E_T", float(np.sum(C3 * M) / 3))
    Mp = np.array([[[E[k] @ X[i] @ T1[j] for k in range(2)] for j in range(3)] for i in range(3)])
    Cp = SP.cg(_S("Oh"), "T_{1u}", "T_{1u}", ["E_g"])[0].real.reshape(3, 3, 2)
    Rp = d.value("reduced_T_E", float(np.sum(Cp * Mp) / 2))
    Rp_book = d.value("reduced_T_E_book", float(np.sum(Cp * Mp) / 3))
    ref = abs(M[2, 0, 2])
    ratios = d.value("ratios", {(k + 1, j + 1): M[k, j, k] / ref for k in range(3) for j in range(2)})
    RA = d.value("reduced_A_T", float(T1[0] @ X[0] @ A1))
    I1 = np.array([sum(M[0, j, k] ** 2 for k in range(3)) for j in range(2)])
    I3 = np.array([sum(M[2, j, k] ** 2 for k in range(3)) for j in range(2)])
    d.value("intensity_pol1", I1 / I1.sum())
    d.value("intensity_pol3", I3 / I3.sum())
    d.value("ratio_AE", (RA / R) ** 2)
    we = SP.we_check()
    wi = SP.we_intensities()
    d.say("Wigner–Eckart (6.4.15)：⟨γ k|T^α_i|β j⟩ = C^{αβγ}_{ij,k}⟨γ‖T^α‖β⟩——幾何部分全由耦合係數決定，物理只剩一個約化矩陣元。")
    d.say(f"六井（井在單位距離、q = 1）的偶極 x_i ∈ T1u：⟨T1 3|z|E1⟩ = {M[2, 0, 2]:.4f}、⟨T1 1|x|E1⟩ = {M[0, 0, 0]:.4f}、⟨T1 1|x|E2⟩ = {M[0, 1, 0]:.4f}；i ≠ k 全為零。")
    d.say("除以 0.8165 得書上 (6.4.17) 的比例 −½, −½, 1, √3/2, −√3/2, 0。")
    d.say(f"約化矩陣元 ⟨T1‖T1‖E⟩ = {R:.4f}、⟨T1‖T1‖A1⟩ = {RA:.4f}；T1u → Eg 用更正的 1/ℓ^γ 得 {Rp:.4f}，照印的 1/ℓ^α 得 {Rp_book:.4f}（還原不了矩陣元）。")
    d.say(f"強度（Fig. 6.4.1）：極化 1 時 (T1u→Eg1):(T1u→Eg2) = 1:3、極化 3 時 1:0；(6.4.19) 的比 (R_A/R_E)² = {(RA / R) ** 2:.4f}。")
    d.say("書上筆誤：(6.4.15b) 的 1/ℓ^α 應為 1/ℓ^γ；p. 500 的 E1g 應為 Eg；A1g ↔ Eg 偶極禁戒（g⊗u）。")
    d.check("矩陣元 ＝ C × 約化矩陣元（自己算的 E→T1u，全部 18 個）", M, C3 * R)
    d.check("T1u→Eg：更正 (6.4.15b) 的 R 還原全部矩陣元", Mp, Cp * Rp)
    d.check("比例 ＝ 書上 (6.4.17)", [ratios[k] for k in SP.WE_617_BOOK], list(SP.WE_617_BOOK.values()))
    d.check("強度 1:3、1:0 與 (R_A/R_E)² ＝ 模組", [*(I1 / I1.sum()), *(I3 / I3.sum()), (RA / R) ** 2],
            [*wi["pol1"], *wi["pol3"], wi["AE"]])
    d.check_true("模組 we_check：三種躍遷擬合成功，照印的 1/ℓ^α 對 T1u→Eg 失敗",
                 we["E_T"]["ok"] and we["A_T"]["ok"] and we["T_E"]["ok"] and not we["T_E"]["ok_book"])

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        keys = list(SP.WE_617_BOOK)
        x = np.arange(len(keys))
        ax.bar(x, [ratios[k] for k in keys], color=PALETTE[0], label="數值矩陣元 / 0.8165")
        ax.plot(x, list(SP.WE_617_BOOK.values()), "r_", ms=16, mew=2, label="書上 (6.4.17)")
        ax.set_xticks(x)
        ax.set_xticklabels([rf"$\langle T_1{k}|x_{k}|E{j}\rangle$" for k, j in keys], fontsize=7, rotation=20)
        ax.axhline(0, color="k", lw=0.6)
        ax.legend(fontsize=8)
        ax = fig.add_subplot(1, 2, 2)
        for n, (I, lab) in enumerate(((I1 / I1.sum(), "極化 1（$x$）"), (I3 / I3.sum(), "極化 3（$z$）"))):
            for j in range(2):
                ax.vlines(j + 1 + 0.08 * (n - 0.5) * 2, 0, I[j], color=PALETTE[n + 1], lw=5, label=lab if j == 0 else None)
        ax.set_xticks([1, 2])
        ax.set_xticklabels([r"$T_{1u}\to E_g1$", r"$T_{1u}\to E_g2$"])
        ax.set_ylabel("相對強度")
        ax.set_xlim(0.4, 2.6)
        ax.legend(fontsize=8)


# ======================================================================== §6.5A
@demo("6.5A", "Lorentz 振子：穩態落後與暫態", pages="pp. 503–509")
def lorentz_forced_oscillator(d, f0=5.0, gamma=0.5, A=20.0, fs=4.9, tmax=4.0, n=400):
    w0, ws = 2 * math.pi * f0, 2 * math.pi * fs
    panel = d.value("panel_fs", np.array(SP.FIG651["fs"]))
    Rr = np.array([SP.lorentz_steady(2 * math.pi * f, w0, gamma, A) for f in panel])
    R_i, rho_i = d.value("R", Rr[:, 0]), d.value("rho_deg", Rr[:, 1])
    tr = d.value("transient", SP.lorentz_transient(ws, w0, gamma, A))
    ts = d.value("t", np.linspace(0, tmax, n))
    x = d.value("x", SP.lorentz_closed(ts, ws, w0, gamma, A))
    xn = SP.lorentz_numeric(ts, ws, w0, gamma, A)
    d.value("stimulus", A * np.cos(ws * ts))
    Rres = SP.lorentz_steady(w0, w0, gamma, A)[0]
    fgrid = d.value("f_grid", np.linspace(3.0, 7.0, 401))
    d.value("R_grid", np.array([SP.lorentz_steady(2 * math.pi * f, w0, gamma, A)[0] for f in fgrid]))
    d.value("rho_grid", np.array([SP.lorentz_steady(2 * math.pi * f, w0, gamma, A)[1] for f in fgrid]))
    d.say("受迫阻尼振子 ẍ + 2Γẋ + ω0²x = (q/μ)E (6.5.1)（書上筆誤：第一項印成 x，應為 ẍ）。")
    d.say(f"暫態 x_T = a e^{{−Γt}}cos(ω_Γ t − α)，ω_Γ = √(ω0² − Γ²) = {tr['wg']:.4f}（ω0 = {w0:.4f}、Γ = {gamma}）(6.5.3)–(6.5.4)。")
    d.say("穩態 R = A/√((ω0²−ω_s²)² + (2Γω_s)²)、ρ = tan⁻¹[2Γω_s/(ω0²−ω_s²)] (6.5.5)：" + "、".join(f"{f:g} Hz {r:.2f}°" for f, r in zip(panel, rho_i)) + "。")
    d.say(f"刺激 {A:g} m/s² 時 R = " + "、".join(f"{r:.4f}" for r in R_i) + f" m；共振時 R/A = 1/(2Γω0) = {Rres / A:.5f} s²，落後 90°。")
    d.say("(6.5.7)–(6.5.8) 的 tan 形式在共振時是 0/0；直接解 a cos α、a sin α 兩式就好。")
    d.check("解析式 (6.5.6) ＝ scipy 直接積分（最大差）", float(np.abs(x - xn).max()), 0.0, tol=1e-6)
    d.check("共振：R/A = 1/(2Γω0)、ρ = 90°", [Rres / A, SP.lorentz_steady(w0, w0, gamma, A)[1]], [1 / (2 * gamma * w0), 90.0])
    d.check("ω_Γ = √(ω0² − Γ²)", tr["wg"], math.sqrt(w0 ** 2 - gamma ** 2))
    if (f0, gamma) == (5.0, 0.5):
        d.check("六幅的 ρ 取一位小數 ＝ 書上 Fig. 6.5.1", np.round(rho_i, 1), np.array(SP.FIG651_RHO_BOOK))

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        Rs = SP.lorentz_steady(ws, w0, gamma, A)[0]
        ax.plot(ts, x, color=PALETTE[1], lw=1.2, label="響應 $x(t)$")
        ax.plot(ts, Rs * np.cos(ws * ts), color=PALETTE[0], lw=0.8, alpha=0.6,
                label=r"刺激 $\cos\omega_s t$（縮放成 $R$）")
        ax.set_xlabel("時間 $t$ (s)")
        ax.set_ylabel("$x$ (m)")
        ax.set_title(f"$f_s={fs:g}$ Hz，$f_0={f0:g}$ Hz")
        ax.legend(fontsize=7, loc="upper left")
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(fgrid, d.values["R_grid"], color=PALETTE[1], label="$R$")
        ax.plot(panel, R_i, "o", color=PALETTE[1])
        ax.set_xlabel("刺激頻率 $f_s$ (Hz)")
        ax.set_ylabel("振幅 $R$ (m)")
        ax2 = ax.twinx()
        ax2.plot(fgrid, d.values["rho_grid"], color=PALETTE[2], label=r"$\rho$")
        ax2.plot(panel, rho_i, "s", color=PALETTE[2], ms=4)
        ax2.set_ylabel(r"落後 $\rho$（度）")
        ax2.grid(False)
        ax.legend(loc="upper left")
        ax2.legend(loc="center right")


@demo("6.5A", "近共振：Lorentz 線形與 Smith 圓", pages="pp. 509–512")
def smith_circle_resonance(d, S=1.0, gamma=0.1, w0=1.0, A=2.0):
    dl = d.value("delta", np.linspace(-1.0, 1.0, 401))
    z = d.value("smith", SP.smith(dl, S, gamma))
    w = d.value("w", np.linspace(0.5, 1.5, 200001))
    Rw = SP.response(w, w0, gamma, A)
    i_im, i_re1, i_re2 = int(np.argmax(Rw.imag)), int(np.argmax(Rw.real)), int(np.argmin(Rw.real))
    pk = d.value("peaks", {"im_max": float(Rw.imag[i_im]), "w_im": float(w[i_im]), "re_max": float(Rw.real[i_re1]),
                           "w_re_max": float(w[i_re1]), "re_min": float(Rw.real[i_re2]), "w_re_min": float(w[i_re2]),
                           "dc": float(SP.response(0.0, w0, gamma, A).real)})
    sc = SP.smith_check(S, gamma)
    d.say("近共振把 ω0² − ω² ≈ 2ω0Δ（Δ = ω0 − ω_s）：R e^{iρ} ≈ S/(Δ − iΓ)，S = A/2ω0 (6.5.9)；R² = S²/(Δ² + Γ²) 是 Lorentz 線形。")
    d.say(f"Δ 變動時 S/(Δ − iΓ) 走在直徑 S/Γ = {S / gamma:g}（沿虛軸）的圓上——Smith 圓 (6.5.10)；R = (S/Δ)cos ρ = (S/Γ)sin ρ (6.5.11)。")
    d.say(f"完整響應（Fig. 6.5.2：ω0 = {w0:g}、Γ = {gamma:g}、A = {A:g}）：Im R 最大 {pk['im_max']:.2f}（ω = {pk['w_im']:.3f}）、"
          f"Re R {pk['re_max']:.2f}（{pk['w_re_max']:.3f}）與 {pk['re_min']:.2f}（{pk['w_re_min']:.3f}）、DC = A/ω0² = {pk['dc']:.4f} (6.5.12)。")
    d.say("書上筆誤：(6.5.11) 第二式的 (B/Γ)sin ρ 應為 (S/Γ)sin ρ。")
    d.check("Smith 圓：|z − iS/2Γ| = S/2Γ（所有 Δ）", np.abs(z - 1j * S / (2 * gamma)), np.full(dl.shape, S / (2 * gamma)))
    d.check("Lorentz 線形 |z|² = S²/(Δ² + Γ²)", np.abs(z) ** 2, S ** 2 / (dl ** 2 + gamma ** 2))
    d.check("R = (S/Δ)cos ρ = (S/Γ)sin ρ（模組 smith_check 的殘差）", [sc["R_cos"], sc["R_sin"], sc["diameter"]], [0.0, 0.0, S / gamma])
    d.check("DC 響應 = A/ω0²", pk["dc"], A / w0 ** 2)
    if (S, gamma, w0, A) == (1.0, 0.1, 1.0, 2.0):
        f = SP.fig652()
        d.check("自己的格點峰值 ＝ 模組 fig652（Fig. 6.5.2）", [pk["im_max"], pk["re_max"], pk["re_min"]], [f["im_max"], f["re_max"], f["re_min"]], tol=1e-6)

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        wf = np.linspace(0.3, 1.7, 2001)
        Rf = SP.response(wf, w0, gamma, A)
        ax.plot(Rf.real, Rf.imag, color=PALETTE[0], label="完整 $Re^{i\\rho}$")
        ax.plot(z.real, z.imag, "--", color=PALETTE[1], label=r"$S/(\Delta-i\Gamma)$")
        th = np.linspace(0, 2 * np.pi, 200)
        ax.plot(S / (2 * gamma) * np.cos(th), S / (2 * gamma) * (1 + np.sin(th)), ":", color="0.4", lw=0.8, label="Smith 圓")
        ax.set_aspect("equal")
        ax.set_xlabel("Re")
        ax.set_ylabel("Im")
        ax.legend(fontsize=7)
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(wf, Rf.real, color=PALETTE[2], label="Re $R$")
        ax.plot(wf, Rf.imag, color=PALETTE[3], label="Im $R$")
        ax.plot([pk["w_im"], pk["w_re_max"], pk["w_re_min"]], [pk["im_max"], pk["re_max"], pk["re_min"]], "ko", ms=3)
        ax.set_xlabel(r"$\omega$")
        ax.set_ylabel("響應")
        ax.legend(fontsize=8)


# ======================================================================== §6.5B
@demo("6.5B", "介電函數 ε(ω) 與不透明帶", pages="pp. 512–515")
def dielectric_function(d, w0=1.0, wp=1.0, gammas=(0.0, 0.1, 0.2)):
    w = d.value("w", np.linspace(0.0, 2.5, 500))
    eps = d.value("eps", {g: SP.epsilon(w, w0, wp, g) for g in gammas})
    wc = d.value("w_c", math.sqrt(w0 ** 2 + wp ** 2))
    own = lambda om, g: 1 + wp ** 2 / (w0 ** 2 - om ** 2 - 2j * g * om)  # noqa: E731
    e1 = d.value("eps_at_w0_G01", complex(SP.epsilon(w0, w0, wp, 0.1)))
    e1b = d.value("eps_at_w0_G01_book", complex(SP.epsilon(w0, w0, wp, 0.1, book=True)))
    band = (w > w0 + 1e-3) & (w < wc - 1e-3)
    re0 = np.real(own(w, 0.0))
    d.value("eps_samples", {"0": float(np.real(own(0.0, 0.0))), "1.2": float(np.real(own(1.2, 0.0))), "2": float(np.real(own(2.0, 0.0)))})
    d.value("n_at_2", math.sqrt(np.real(own(2.0, 0.0))))
    d.say("極化 𝐏 = Nq𝐱 = χε0𝐄，Lorentz 振子給 ε(ω) = n² = 1 + ω_p²/(ω0² − ω² − 2iΓω)，ω_p² = Nq²/με0 (6.5.13)–(6.5.22)。")
    d.say(f"Fig. 6.5.4（ω0 = {w0:g}、ω_p = {wp:g}）：ε(0) = {1 + wp ** 2 / w0 ** 2:.4f}；Γ = 0 時 ε < 0 恰在 (ω0, ω_c)，ω_c = √(ω0² + ω_p²) = {wc:.4f}——光進不去（不透明）。")
    d.say(f"ε(1.2) = {np.real(own(1.2, 0.0)):.4f}（不透明）、ε(2) = {np.real(own(2.0, 0.0)):.4f}（n = {math.sqrt(np.real(own(2.0, 0.0))):.4f} < 1，相速度大於 c）。")
    d.say(f"書上筆誤：(6.5.21) 虛部分子少了 2；Γ = 0.1、ω = ω0：更正 ε = {e1.real:g} + {e1.imag:.4g}i，照印 {e1b.real:g} + {e1b.imag:.4g}i。")
    d.check("模組的實虛部公式 ＝ 直接的複數 1 + ω_p²/(ω0² − ω² − 2iΓω)", np.array([eps[g] for g in gammas]),
            np.array([own(w, g) for g in gammas]))
    d.check("ε(0) = 1 + ω_p²/ω0²、Re ε(ω_c) = 0（Γ = 0）", [np.real(own(0.0, 0.0)), np.real(own(wc, 0.0))], [1 + wp ** 2 / w0 ** 2, 0.0])
    d.check_true("Γ = 0：ε < 0 恰在 (ω0, ω_c)（格點）", bool(np.all(re0[band] < 0) and np.all(re0[(w < w0 - 1e-3) | (w > wc + 1e-3)] > 0)))
    if (w0, wp) == (1.0, 1.0):
        f = SP.fig654()
        d.check("與模組 fig654 的數相同", [f["eps0"], f["wc"], f["e12"], f["e2"]],
                [np.real(own(0.0, 0.0)), wc, np.real(own(1.2, 0.0)), np.real(own(2.0, 0.0))])

    @d.plot(size=(10.5, 4))
    def _(fig):
        for n, part in enumerate(("real", "imag")):
            ax = fig.add_subplot(1, 2, n + 1)
            for k, g in enumerate(gammas):
                y = getattr(eps[g], part)
                y = np.where(np.abs(y) > 12, np.nan, y)
                ax.plot(w, y, color=PALETTE[k], label=rf"$\Gamma={g:g}$")
            ax.axvspan(w0, wc, color="0.85", label="不透明帶（Γ = 0）")
            ax.axhline(0, color="k", lw=0.6)
            ax.set_ylim(-8, 10)
            ax.set_xlabel(r"$\omega$")
            ax.set_ylabel(r"Re $\varepsilon$" if part == "real" else r"Im $\varepsilon$")
            ax.legend(fontsize=7)


@demo("6.5B", "輻射阻尼、藍天與響應羅盤", pages="pp. 515–523")
def radiation_scattering_phasors(d, eps=0.2, blue=450e-9, red=700e-9):
    from scipy.integrate import quad
    be = d.value("book_examples", SP.book_examples())
    bc = SP.BOOK_CONST
    q, m, e0, c = bc["q"], bc["m"], bc["eps0"], bc["c"]
    r_e = d.value("r_classical", q ** 2 / (4 * math.pi * e0 * m * c ** 2))
    G = d.value("Gamma_vis", q ** 2 * be["w_vis"] ** 2 / (12 * math.pi * c ** 3 * e0 * m))
    ray = d.value("rayleigh", SP.rayleigh(blue, red))
    w0 = SP.RAYLEIGH_CARD["w0"]
    wb, wr = 2 * math.pi * c / blue, 2 * math.pi * c / red
    full = (wb / wr) ** 4 * ((w0 ** 2 - wr ** 2) / (w0 ** 2 - wb ** 2)) ** 2
    ph = d.value("phasors", SP.phasor_points(eps))
    own = [(r, abs(1 + eps * np.exp(1j * math.radians(r + 90))), math.degrees(np.angle(1 + eps * np.exp(1j * math.radians(r + 90))))) for r, _, _ in ph]
    d.say(f"偶極輻射的功率 P = q²ω⁴x²/(6πc³ε0)·cos²（角積分 ∫sin³θ dθ = 4/3）⇒ 阻尼 Γ = q²ω²/(12πc³ε0m) (6.5.28)–(6.5.30)。")
    d.say(f"600 THz 的電子：Γ = {G:.2e} s⁻¹，95% 衰減約 3/(2Γ) = {be['t_vis']:.1e} s（{be['n_vis']:.1e} 次振盪）；6 THz：{be['t_ir']:.1e} s。")
    d.say(f"散射截面 = [入射強度][π r_cl²][8ω⁴/3|ω0² − ω² − 2iΓω|²] (6.5.31)–(6.5.33)，r_cl = q²/4πε0mc² = {r_e:.2e} m、π r_cl² = {math.pi * r_e ** 2:.1e} m²。")
    d.say(f"藍天：{blue * 1e9:.0f} nm 對 {red * 1e9:.0f} nm，ω⁴ 律 {ray['law4']:.2f} 倍、含共振因子 {ray['full']:.2f} 倍。")
    d.say(f"響應羅盤（Fig. 6.5.8，|E^R| = {eps}）：振子落後 ρ、下游的輻射場再落後 π/2 (6.5.34)–(6.5.35)；和波 = " +
          "、".join(f"ρ = {r}° → {a:.4f}（落後 {l:.2f}°）" for r, a, l in ph) + "：變慢、吸收、變快、放大。")
    d.say("書上筆誤：(6.5.31a) 入射場應為 E0e^{i(kz−ωt)}，且分母已含相位 ρ；p. 523 的「ρ − 90° = 270°」應為 ρ = −90°。")
    d.check("古典電子半徑、Γ：自己用書上常數 ＝ 模組", [r_e, G], [be["r_e"], be["G_vis"]])
    d.check("角積分 ∫₀^π sin³θ dθ：模組 ＝ scipy quad ＝ 4/3", [SP.radiation_integral(), quad(lambda t: math.sin(t) ** 3, 0, math.pi)[0]], [4 / 3, 4 / 3])
    d.check("Rayleigh：ω⁴ 律 = (λ_r/λ_b)⁴、含共振因子（自己算）", [ray["law4"], ray["full"]], [(red / blue) ** 4, full])
    d.check("羅盤四點：模組 ＝ 自己的 |1 + ε e^{i(ρ+π/2)}| 與相位", np.array([[a, l] for _, a, l in ph]), np.array([[a, l] for _, a, l in own]))

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        lam = np.linspace(380e-9, 750e-9, 300)
        om = 2 * math.pi * c / lam
        law = (red / lam) ** 4
        fl = law * ((w0 ** 2 - wr ** 2) / (w0 ** 2 - om ** 2)) ** 2
        ax.plot(lam * 1e9, law, color=PALETTE[0], label=r"$\omega^4$ 律")
        ax.plot(lam * 1e9, fl, "--", color=PALETTE[1], label="含共振因子")
        ax.plot([blue * 1e9, red * 1e9], [ray["law4"], 1.0], "ko", ms=4)
        ax.set_xlabel("波長 (nm)")
        ax.set_ylabel(f"散射強度（相對 {red * 1e9:.0f} nm）")
        ax.legend(fontsize=8)
        ax = fig.add_subplot(1, 2, 2)
        for n, (r, a, l) in enumerate(ph):
            zr = eps * np.exp(1j * math.radians(r + 90))
            y0 = 0.32 * (1.5 - n)
            ax.annotate("", xy=(1, y0), xytext=(0, y0), arrowprops=dict(arrowstyle="->", color="0.5"))
            ax.annotate("", xy=(1 + zr.real, y0 + zr.imag), xytext=(1, y0), arrowprops=dict(arrowstyle="->", color=PALETTE[1]))
            ax.annotate("", xy=(1 + zr.real, y0 + zr.imag), xytext=(0, y0), arrowprops=dict(arrowstyle="->", color=PALETTE[0], lw=1.5))
            ax.text(1.28, y0, rf"$\rho={r}^\circ$：{a:.3f}", fontsize=8, va="center")
        ax.set_xlim(-0.05, 1.9)
        ax.set_ylim(-0.75, 0.75)
        ax.set_aspect("equal")
        ax.set_title("灰：入射　紅：輻射場　藍：和波")
        ax.grid(False)
        ax.set_yticks([])


# ======================================================================== §6.5C、§6.6
@demo("6.5C", "XF6 的紅外與 Raman 選擇規則", pages="pp. 523–532")
def xf6_ir_raman(d):
    sel = d.value("selection", SP.xf6_selection())
    num = d.value("derivative_norms", SP.xf6_selection_numeric())
    ir_num = {a for a, (p, al) in num.items() if p > 1e-6 and a in sel["vib"]}
    ra_num = {a for a, (p, al) in num.items() if al > 1e-6 and a in sel["vib"]}
    C, cols = SP.cg(_S("Oh"), "T_{2u}", "E_g", ["T_{1u}"])
    c323 = d.value("C_T2u_Eg_T1u_323", float(C[2 * 2 + 1, 2].real))
    comb = d.value("nu6_plus_nu2", SP.combination("T_{2u}", "E_g"))
    d.value("SF6_cm", SF6_CM)
    S = _S("Oh")
    d.say("偶極 𝐩 = Σq_i𝐫_i (6.5.36)，對振動座標展開 (6.5.37)：一階項不為零才有紅外吸收——只有 T1u 的模（O_h 沒有永久偶極）。")
    d.say(f"XF6 的 21 個座標 − 平移 T1u − 轉動 T1g ＝ 振動 {_dec(sel['vib'])}（15 維）。")
    d.say("Raman：𝐩 = ε0α·𝐄 (6.5.39)，極化率 α 是對稱二階張量 A1g⊕Eg⊕T2g ⇒ ν1, ν2, ν5；紅外 ν3, ν4（T1u）；ν6（T2u）兩者皆非；g/u 互斥。")
    d.say("SF6：紅外 965、617 cm⁻¹；Raman 775、644、524 cm⁻¹；靜默 363 cm⁻¹。")
    d.say(f"二階：C^{{T2u Eg T1u}}_{{323}} = {c323:g}，T2u⊗Eg = {_dec(comb)} 含 T1u ⇒ 組合帶 ν6 + ν2 可以紅外活性（Fig. 6.5.11）。")
    d.say("書上筆誤：Fig. 6.5.14 的圖說「x, y 減少、z 增加」與 T̂^{Eg}_1 = diag(1,1,−2)/√6 反號；p. 527 的 p = αε0 應為 αε0E。")
    d.check("紅外：特徵標法 ＝ 剛性離子偶極導數不為零的模（數值）", set(sel["ir"]), ir_num)
    d.check("Raman：特徵標法 ＝ 鍵極化率導數不為零的模（數值）", set(sel["raman"]), ra_num)
    d.check_true("紅外與 Raman 互斥、振動維數 15", sel["exclusive"] and sum(S.dim(a) * n for a, n in sel["vib"].items()) == 15)
    d.check("C^{T2u Eg T1u}_{323} = −1、ν6+ν2 含 T1u", [c323, comb.get("T_{1u}", 0)], [-1.0, 1])

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        keys = list(num)
        x = np.arange(len(keys))
        ax.bar(x - 0.2, [num[k][0] for k in keys], 0.4, color=PALETTE[1], label="偶極導數（紅外）")
        ax.bar(x + 0.2, [num[k][1] for k in keys], 0.4, color=PALETTE[0], label="極化率導數（Raman）")
        ax.set_xticks(x)
        ax.set_xticklabels([_m(k) for k in keys])
        ax.set_ylabel("導數的範數（數值模型）")
        ax.legend(fontsize=8)
        ax = fig.add_subplot(1, 2, 2)
        col = {"ir": PALETTE[1], "raman": PALETTE[0], "silent": "0.5"}
        for nu, (cm, a) in SF6_CM.items():
            kind = "ir" if a in sel["ir"] else ("raman" if a in sel["raman"] else "silent")
            ax.vlines(cm, 0, 1, color=col[kind], lw=3)
            ax.text(cm, 1.03, rf"$\nu_{nu[-1]}$" + "\n" + _m(a), ha="center", fontsize=8)
        for kind, lab in (("ir", "紅外"), ("raman", "Raman"), ("silent", "靜默")):
            ax.plot([], [], color=col[kind], lw=3, label=lab)
        ax.set_ylim(0, 1.35)
        ax.set_yticks([])
        ax.set_xlabel("SF$_6$ 波數 (cm$^{-1}$)")
        ax.legend(fontsize=8, loc="upper left")


@demo("6.6", "泛音與組合頻：對稱冪的分解", pages="pp. 532–538")
def overtone_decomposition(d, alpha="T_{2u}", nmax=4):
    S = _S("Oh")
    ell = S.dim(alpha)
    ov = d.value("overtones", {n: SP.overtone(alpha, n, S) for n in range(1, nmax + 1)})
    pas = d.value("pascal", {n: SP.pascal(ell, n) for n in range(1, nmax + 1)})
    d.value("pascal_l2_l3", {2: [SP.pascal(2, n) for n in range(1, 5)], 3: [SP.pascal(3, n) for n in range(1, 5)]})
    eg = d.value("Eg_overtones", {n: SP.overtone("E_g", n, S) for n in (2, 3)})
    comb = d.value("Eg_x_T1u", SP.combination("E_g", "T_{1u}"))
    chi_err = max(float(np.abs(SP.sym_power_chi(S, alpha, n) - SP.sym_power_chi_monomial(S, alpha, n)).max()) for n in (2, 3))
    d.say("n 個聲子在 ℓ 維簡併模上：(a†)ⁿ|0⟩ 的組合數 C(ℓ+n−1, n)（Pascal；ℓ = 2：2, 3, 4, 5；ℓ = 3：3, 6, 10, 15）(6.6.1)。")
    d.say("玻色子可交換 ⇒ 只剩對稱冪 Symⁿ：|(2)γ m⟩ = Σ C^{ααγ}_ij,m a†_i a†_j|0⟩/√2 只取對稱的 γ (6.6.3)–(6.6.4)。")
    d.say(f"{_nm(alpha)}：" + "；".join(f"{n}ν → {_dec(ov[n])}" for n in ov) + "（Fig. 6.6.1(a)）。")
    d.say(f"Eg：2 → {_dec(eg[2])}、3 → {_dec(eg[3])}；組合頻 ν2 + ν3：Eg⊗T1u = {_dec(comb)}（不同模不用對稱化）。")
    d.say("非諧項只能是耦合成純量的多項式：Hénon–Heiles V = λ(x³ − 3xy²) = λρ³cos3φ 在 C3v 下不變。書上筆誤：p. 532 的 Σ_{i,j} 應為 Σ_{α,i}。")
    d.check_true("每個 n 的維數和 = Pascal C(ℓ+n−1, n)", all(sum(S.dim(a) * k for a, k in ov[n].items()) == pas[n] for n in ov))
    d.check("Newton 遞迴 ＝ 單項式基底直接求跡（n = 2, 3；最大差）", chi_err, 0.0, tol=1e-8)
    d.check("2 次泛音 ＝ 對稱平方 χ₊（第二種算法）", ov[2], SP.sym_squares(S, alpha)[0])
    d.check_true("Hénon–Heiles 勢在 C3v 下不變（sympy）", SP.henon_heiles_check())

    @d.plot(size=(8.5, 4.2))
    def _(fig):
        ax = fig.add_subplot()
        names = [a for a in S.names if any(a in ov[n] for n in ov)]
        bottom = np.zeros(len(ov))
        xs = np.array(list(ov))
        for k, a in enumerate(names):
            h = np.array([S.dim(a) * ov[n].get(a, 0) for n in ov])
            ax.bar(xs, h, bottom=bottom, color=PALETTE[k % 10], edgecolor="k", lw=0.4, label=_m(a))
            for xi, hi, bi, n in zip(xs, h, bottom, ov):
                if hi:
                    ax.text(xi, bi + hi / 2, (str(ov[n][a]) if ov[n][a] > 1 else "") + _m(a), ha="center", va="center", fontsize=7)
            bottom += h
        ax.plot(xs, [pas[n] for n in ov], "k_", ms=30, mew=1.5, label="Pascal")
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{n}ν" for n in ov])
        ax.set_ylim(0, 1.18 * max(pas.values()))
        ax.set_ylabel("維數")
        ax.set_title(_m(alpha) + " 的泛音")
        ax.legend(fontsize=7, ncol=2)


# ======================================================================== §6.7
@demo("6.7A", "振電 Hamilton 量的對稱分析：用耦合係數組出 E⊗e", pages="pp. 538–541")
def vibronic_hamiltonian_symmetry(d, j=1.0, k=1.0, r=-0.2):
    O = _S("O", "tetragonal")
    C, cols = SP.cg(O, "E", "E")
    C = C.real
    iA, iE = _cols_of(cols, "A_1"), _cols_of(cols, "E")
    VE = [C[:, c].reshape(2, 2) for c in iE]              # 電子算子 V^E_m = Σ C_ij,m |i⟩⟨j|
    d.value("C_ExE", C)
    d.value("cols", cols)
    d.value("V_E", VE)

    def h_cg(x):
        xx = np.outer(x, x).ravel()
        qA = C[:, iA[0]] @ xx                              # [xx]^{A1} = ρ²/√2
        qE = [C[:, c] @ xx for c in iE]                   # [xx]^E_m
        return (math.sqrt(2) * k * qA * np.eye(2) + math.sqrt(2) * j * sum(x[m] * VE[m] for m in range(2))
                + 2 * r * sum(qE[m] * VE[m] for m in range(2)))

    rng = np.random.default_rng(67)
    pts = rng.normal(size=(6, 2)) * 0.6
    err_build = max(float(np.abs(h_cg(p) - SP.jt_matrix(*p, j, k, r)).max()) for p in pts)
    err_inv = max(float(np.abs(O.D["E"][g].real @ SP.jt_matrix(*p, j, k, r) @ O.D["E"][g].real.T
                                - SP.jt_matrix(*(O.D["E"][g].real @ p), j, k, r)).max()) for g in O.elems for p in pts)
    cub = lambda p: sum((C[:, c] @ np.outer(p, p).ravel()) * p[m] for m, c in enumerate(iE))  # noqa: E731
    err_cub = max(abs(cub(p) - (p[0] ** 3 - 3 * p[0] * p[1] ** 2) / math.sqrt(2)) for p in pts)
    sq = d.value("E_square", SP.sym_squares(O, "E"))
    d.value("errors", {"build": err_build, "invariance": err_inv, "cubic": err_cub})
    d.say("振電 Hamilton 量 (6.7.1)：H = H⁰ + Σ H^α_i x^α_i + Σ H[αβ]^γ_m [x^αx^β]^γ_m，[x^αx^β]^γ_m = Σ C_ij,m x^α_i x^β_j；每一項都要耦合成純量。")
    d.say("電子在 E（基底 |E1⟩ ~ 2z²−x²−y²、|E2⟩ ~ x²−y²）時，2×2 的電子算子 E⊗E = A1 ⊕ A2 ⊕ E；實對稱的是 A1（單位）與 E 的兩個 V^E_m。")
    d.say("所以能和電子耦合的振動是 A1（不破對稱）與 e 模（Jahn–Teller 活性）：線性項 √2 j Σ x_m V^E_m、二次項 2r Σ [xx]^E_m V^E_m、加上 kρ²。")
    d.say("組出來就是 (6.7.6a)：[[jx1 + kρ² + r(x1²−x2²), −jx2 + 2rx1x2], [−jx2 + 2rx1x2, −jx1 + kρ² − r(x1²−x2²)]]。")
    d.say("三次的純量 Σ_m [xx]^E_m x_m = (x1³ − 3x1x2²)/√2 ∝ ρ³cos3φ——Renner 翹曲的來源。書上筆誤：(6.7.1b) 的 C_ijk 應為 C_ijm。")
    d.check("用耦合係數組出的 H ＝ (6.7.6a)（隨機 6 點，最大差）", err_build, 0.0)
    d.check("𝒟^E(g) H(x) 𝒟^E(g)ᵀ = H(𝒟^E(g)x) 對 O 的 24 個 g（最大差）", err_inv, 0.0)
    d.check("[[xx]^E x]^{A1} = (x1³ − 3x1x2²)/√2", err_cub, 0.0)
    d.check("[E]² = (A1 ⊕ E) / A2", sq, ({"A_1": 1, "E": 1}, {"A_2": 1}))

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ph = np.linspace(0, 360, 361)
        c, s = np.cos(np.radians(ph)), np.sin(np.radians(ph))
        ax.plot(ph, [C[:, iE[0]] @ np.outer([a, b], [a, b]).ravel() for a, b in zip(c, s)], color=PALETTE[0], label=r"$[xx]^E_1=\cos2\phi/\sqrt{2}$")
        ax.plot(ph, [C[:, iE[1]] @ np.outer([a, b], [a, b]).ravel() for a, b in zip(c, s)], color=PALETTE[1], label=r"$[xx]^E_2=-\sin2\phi/\sqrt{2}$")
        ax.plot(ph, [cub(np.array([a, b])) for a, b in zip(c, s)], color=PALETTE[2], label=r"$[[xx]^Ex]^{A_1}=\cos3\phi/\sqrt{2}$")
        ax.set_xlabel(r"$\phi$（度），$\rho=1$")
        ax.set_xticks([0, 60, 120, 180, 240, 300, 360])
        ax.set_ylim(-0.8, 1.3)
        ax.legend(fontsize=7, loc="upper center", ncol=2)
        ax = fig.add_subplot(1, 2, 2)
        rho = 0.5
        ev = np.array([np.linalg.eigvalsh(SP.jt_matrix(rho * a, rho * b, j, k, r)) for a, b in zip(c, s)])
        ev0 = np.array([np.linalg.eigvalsh(SP.jt_matrix(rho * a, rho * b, j, k, 0.0)) for a, b in zip(c, s)])
        ax.plot(ph, ev[:, 0], color=PALETTE[3], label=rf"$\varepsilon_-$，$r={r:g}$")
        ax.plot(ph, ev[:, 1], color=PALETTE[4], label=rf"$\varepsilon_+$，$r={r:g}$")
        ax.plot(ph, ev0[:, 0], "--", color="0.5", lw=0.8, label="$r=0$")
        ax.plot(ph, ev0[:, 1], "--", color="0.5", lw=0.8)
        ax.set_xlabel(rf"$\phi$（度），$\rho={rho}$")
        ax.set_ylabel("本徵值")
        ax.set_xticks([0, 60, 120, 180, 240, 300, 360])
        ax.legend(fontsize=7)


@demo("6.7B", "Jahn–Teller 定理：簡併態的對稱平方", pages="pp. 541–543")
def jahn_teller_theorem(d):
    groups = {"Oh": "A_{1g}", "D4": "A_1", "D3": "A_1", "C3v": "A_1", "T": "A"}
    active, agree = {}, True
    for g, triv in groups.items():
        S = _S(g)
        for a in S.names:
            if S.dim(a) < 2:
                continue
            sym, anti = SP.sym_squares(S, a)
            agree &= sym == _sym_content(S, a)
            active[(g, a)] = {c: n for c, n in sym.items() if c != triv}
    d.value("active_modes", active)
    vib = SP.xf6_selection()["vib"]
    d.value("XF6_active_for_T1g", {c for c in active[("Oh", "T_{1g}")] if c in vib})
    d.value("XF6_active_for_Eg", {c for c in active[("Oh", "E_g")] if c in vib})
    S = _S("Oh")
    deg = [a for a in S.names if S.dim(a) >= 2]
    tab = np.array([[1 if c in SP.sym_squares(S, a)[0] else (-1 if c in SP.sym_squares(S, a)[1] else 0) for c in S.names] for a in deg])
    d.value("Oh_table", tab)
    d.say("在對稱構型展開 (6.7.2)–(6.7.3)：一階項 ⟨γ i|∂H/∂x^α|γ j⟩ 要不為零，α 必須出現在電子態的對稱平方 [γ]² 裡（實的 Hamilton 量）。")
    d.say("Case 1：一維電子態 [γ]² = A1，只有全對稱的模能推它，不破對稱；Case 2–3：簡併態的 [γ]² 一定含非全對稱的 irrep。")
    d.say("O_h：[Eg]² ∖ A1g = Eg、[T1g]² ∖ A1g = Eg ⊕ T2g——分子若有這些振動模就會沿它們變形（Jahn–Teller 定理）。")
    d.say(f"XF6 的振動含 Eg、T2g，所以 T1g 電子態對 {sorted(_nm(c) for c in d.values['XF6_active_for_T1g'])} 模不穩定。")
    d.say("例外：自旋的 Kramers 二重（時間反演給反對稱平方）與線性分子（Renner 效應，下一節）。")
    d.check_true("五個群（O_h、D4、D3、C3v、T）的每個簡併 irrep 都有非全對稱的活性模", all(bool(v) for v in active.values()))
    d.check_true("對稱平方（χ₊ 公式）＝ Tr[(1+交換)/2 · P^γ]/ℓ^γ（耦合係數的同型投影，第二種算法；含 T 群重複的 T）", agree)
    d.check("O_h 的 [Eg]²、[T1g]² 的活性模", [active[("Oh", "E_g")], active[("Oh", "T_{1g}")]],
            [{"E_g": 1}, {"E_g": 1, "T_{2g}": 1}])

    @d.plot(size=(8.5, 4))
    def _(fig):
        from matplotlib.colors import ListedColormap
        ax = fig.add_subplot()
        ax.imshow(tab, cmap=ListedColormap(["#f4a6a6", "white", "#9ecae1"]), vmin=-1, vmax=1)
        for (i, jx), v in np.ndenumerate(tab):
            if v:
                ax.text(jx, i, "對稱" if v > 0 else "反對稱", ha="center", va="center", fontsize=7)
        ax.set_xticks(range(len(S.names)))
        ax.set_xticklabels([_m(a) for a in S.names])
        ax.set_yticks(range(len(deg)))
        ax.set_yticklabels([r"$[" + a + r"]^2$" for a in deg])
        ax.set_title("$O_h$：簡併態平方的內容（藍＝對稱，可作線性振電耦合）")
        ax.grid(False)


@demo("6.7C", "E⊗e 墨西哥帽、Renner 翹曲與轉一圈的負號", pages="pp. 543–548")
def jt_potential_sheets(d, j=1.0, k=1.0, r=-0.2):
    rho0, e0 = d.value("moat", SP.jt_min(j, k))
    rr = np.linspace(0, 2 * rho0 + 0.5, 20001)
    lower = SP.jt_sheets(rr, 0.0, j, k, 0.0)[1]
    ren = d.value("renner", SP.renner_extrema(j, k, r))
    rng = np.random.default_rng(7)
    pts = rng.normal(size=(8, 2)) * 0.7
    ev = np.array([np.linalg.eigvalsh(SP.jt_matrix(*p, j, k, r)) for p in pts])
    sh = np.array([SP.jt_sheets(math.hypot(*p), math.degrees(math.atan2(p[1], p[0])), j, k, r)[::-1] for p in pts])
    phis, vecs, sign, ana = SP.jt_eigvec_track(j)
    d.value("track_phi", phis)
    d.value("track_vec", vecs)
    d.value("track_analytic", ana)
    d.value("sign_after_loop", sign)
    u = np.linspace(-1.1, 1.1, 161)
    X, Y = np.meshgrid(u, u)
    Z = d.value("lower_sheet_grid", SP.jt_sheets(np.hypot(X, Y), np.degrees(np.arctan2(Y, X)), j, k, r)[1])
    d.say("E⊗e (6.7.6)：本徵值 ε± = kρ² ± (j²ρ² + 2jrρ³cos3φ + r²ρ⁴)^{1/2} (6.7.8)，兩片位能面在 ρ = 0 相交（錐形交叉）。")
    d.say(f"r = 0：ε± = kρ² ± jρ，墨西哥帽的谷底 ρ0 = j/2k = {rho0:.4f}、深 −j²/4k = {e0:.4f}（Fig. 6.7.1(a)、6.7.3）。")
    d.say(f"Renner 項 r = {r}：jr < 0 時下層極小在 φ = {ren['min_phi']}°，ρ = {ren['rho_min']:.4f}、ε = {ren['e_min']:.4f}；鞍點 ρ = {ren['rho_saddle']:.4f}、"
          f"ε = {ren['e_saddle']:.4f}；位障 {ren['barrier']:.4f}。")
    d.say("沿谷底繞一圈，下層電子態 |ε−⟩ = sin(φ/2)|E1⟩ + cos(φ/2)|E2⟩ (6.7.9) 回來變號 −1 ⇒ 振電角動量 l 只能是半整數 (6.7.12)–(6.7.13)。")
    d.say("書上筆誤：p. 546 的「r > 0 時極小在 60°、180°、300°」應為 jr < 0；p. 549 第一行的 sin φ、cos φ 應為 sin(φ/2)、cos(φ/2)。")
    d.check("2×2 矩陣直接對角化 ＝ (6.7.8) 的 ε−、ε+（隨機 8 點）", ev, sh)
    d.check("r = 0 的谷底：公式 ＝ 格點最小", [rr[int(np.argmin(lower))], float(lower.min())], [rho0, e0], tol=1e-4)
    d.check("Renner 極小、鞍點：公式 ＝ 格點；位障 = j²|r|/2(k²−r²)",
            [ren["e_min"], ren["e_saddle"], ren["barrier"]], [ren["grid_min"], ren["grid_saddle"], j * j * abs(r) / (2 * (k * k - r * r))], tol=1e-6)
    d.check("繞一圈的號 = −1；數值本徵向量 ＝ 解析式 (6.7.9)", [sign, float(np.abs(np.sum(vecs * ana, axis=1)).min())], [-1.0, 1.0])

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        lv = np.linspace(Z.min(), Z.min() + 0.6, 16)
        cs = ax.contourf(X, Y, Z, lv, cmap="viridis", extend="max")
        fig.colorbar(cs, ax=ax, shrink=0.8, label=r"$\varepsilon_-$")
        for p in ren["min_phi"]:
            ax.plot(ren["rho_min"] * math.cos(math.radians(p)), ren["rho_min"] * math.sin(math.radians(p)), "r*", ms=9)
        from matplotlib.patches import Circle
        ax.add_patch(Circle((0, 0), rho0, fill=False, ls="--", color="w", lw=0.8))
        ax.set_aspect("equal")
        ax.set_xlabel("$x_1$")
        ax.set_ylabel("$x_2$")
        ax.set_title(rf"下層位能面，$r={r:g}$（虛線：$r=0$ 的谷底）", fontsize=9)
        ax.grid(False)
        ax = fig.add_subplot(1, 2, 2)
        ax.plot(phis, vecs[:, 0], "o", ms=3, color=PALETTE[0], label=r"數值 $\langle E_1|\varepsilon_-\rangle$")
        ax.plot(phis, vecs[:, 1], "s", ms=3, color=PALETTE[1], label=r"數值 $\langle E_2|\varepsilon_-\rangle$")
        ax.plot(phis, ana[:, 0], color=PALETTE[0], lw=0.8, label=r"$\sin(\phi/2)$")
        ax.plot(phis, ana[:, 1], color=PALETTE[1], lw=0.8, label=r"$\cos(\phi/2)$")
        ax.set_xticks([0, 90, 180, 270, 360])
        ax.set_xlabel(r"$\phi$（度）")
        ax.set_title("繞谷底一圈：電子態變號")
        ax.legend(fontsize=7)


@demo("6.7C", "動態 Jahn–Teller：振電能階與有效位能", pages="pp. 548–550")
def jt_vibronic_levels(d, j=1.0, k=1.0, r=-0.2):
    from scipy.optimize import minimize_scalar
    lv0 = d.value("levels_r0", SP.jt_vibronic_levels(j, k, 0.0))
    lvr = d.value("levels_r", SP.jt_vibronic_levels(j, k, r))
    rad = d.value("radial_by_l", {l: SP.jt_radial_levels(l, j, k, count=3) for l in (0.5, 1.5, 2.5)})
    merged = np.sort(np.concatenate(list(rad.values())))[:6]
    book_l = d.value("radial_book_l12", float(SP.jt_radial_levels(0.5, j, k, count=1, book=True)[0]))
    emin = d.value("eff_min_l12", SP.jt_effective_min(0.5, -1, j, k))
    emin_fig = d.value("eff_min_l12_fig675", SP.jt_effective_min(0.5, -1, j, k, book_fig=True))
    own = minimize_scalar(lambda x: float(SP.jt_effective(x, 0.5, -1, j, k)), bounds=(0.2, 4.0), method="bounded", options={"xatol": 1e-9})
    d.say("動態 JT：H = ½(p1² + p2²) + (6.7.6a)（ħ = 質量 = 1），在二維振子基底 ⊗ 電子 |E1⟩, |E2⟩ 上對角化。")
    d.say("r = 0：最低 " + "、".join(f"{e:.4f}" for e, _, _ in lv0[:6]) + "，全是二重的 E（振電角動量 l = ±½, ±3/2, …）。")
    d.say("更正的徑向方程 (6.7.15)：½[−∂ρ² − (1/ρ)∂ρ + (l²+¼)/ρ²]R± + (kρ² ± jρ)R± ∓ (il/2ρ²)R∓ = ER±；依 l 分："
          + "；".join(f"l = {l:g}：" + "、".join(f"{e:.4f}" for e in v[:2]) for l, v in rad.items()) + "。")
    d.say(f"r = {r}：" + "、".join(f"{lab} {e:.4f}" for e, _, lab in lvr[:5]) + "——一維的 A1、A2 分出來，基態永遠是 E。")
    d.say(f"有效位能 (l²+¼)/2ρ² + kρ² − jρ：l = ½ 的極小 {emin[1]:.4f}（ρ = {emin[0]:.3f}）；Fig. 6.7.5 畫的是 2 倍離心：{emin_fig[1]:.4f}（ρ = {emin_fig[0]:.3f}）。")
    d.say(f"書上筆誤：(6.7.15) 把 kρ² ± jρ 放進 ½[…] 裡（等於 k、j 減半），照印的 l = ½ 最低 {book_l:.4f}；交叉項的 ± 也反了（不影響能譜）。")
    d.check("二維振子對角化 ＝ 更正 (6.7.15) 的徑向有限差分（最低 6 個）", np.array([e for e, _, _ in lv0[:6]]), merged, tol=1e-4)
    d.check_true("r = 0 的能階全是二重 E；r ≠ 0 的基態是 E", all(g == 2 and lab == "E" for _, g, lab in lv0) and lvr[0][2] == "E")
    d.check("有效位能極小：模組格點 ＝ scipy 有界最小化", list(emin), [own.x, own.fun], tol=1e-4)
    d.check("Fig. 6.7.5 的版本極小在 (1, 0.5)", list(emin_fig), [1.0, 0.5], tol=1e-4)

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        rho = np.linspace(0.15, 2.2, 400)
        for n, l in enumerate((0.5, 1.5, 2.5)):
            ax.plot(rho, SP.jt_effective(rho, l, -1, j, k), color=PALETTE[n], label=rf"$l={l:g}$ 下層")
        ax.plot(rho, SP.jt_effective(rho, 0.5, +1, j, k), "--", color=PALETTE[0], label=r"$l=\frac{1}{2}$ 上層")
        ax.plot(*emin, "ko", ms=4)
        ax.set_ylim(-0.5, 6)
        ax.set_xlabel(r"$\rho$")
        ax.set_ylabel("有效位能")
        ax.legend(fontsize=7)
        ax = fig.add_subplot(1, 2, 2)
        _levels(ax, 0, [(e, "") for e, _, _ in lv0[:8]], PALETTE[0], fs=7)
        _levels(ax, 1.6, [(e, _m(lab)) for e, _, lab in lvr[:8]], PALETTE[1], fs=7)
        ax.set_xticks([0, 1.6])
        ax.set_xticklabels(["$r=0$（全是 $E$）", rf"$r={r:g}$"])
        ax.set_xlim(-0.6, 2.6)
        ax.set_ylabel("振電能量")
        ax.grid(False)
