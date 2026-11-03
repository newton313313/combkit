# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch4.py 複製；請改 harter_sym 那份再同步。
"""
ch4.py —— 第 4 章 Higher Finite Symmetry and Induced Representations 的演示（26 個）

（相對路徑以 C:\\mypython\\manim\\projects\\harter_sym\\codes\\ 為基準；數學模組 utils/sym_oct.py（SO）與 utils/sym_nonabel.py（SN）；
 書上的筆誤照 ..\\ref\\md\\ch04_formulas.md 用更正後的式子，另以「書上筆誤：…」說明。）

octahedral_group_s4            —— §4.1A —— 24 個轉動 ↔ 四條體對角線的置換（O ≅ S4）、類大小、r3R2 = R1 的四元數號
octahedral_class_algebra       —— §4.1A —— 暴力乘法表算類代數 (4.1.6)、c_i 的冪 (4.1.7)、最小方程 (4.1.8) 與本徵值
octahedral_character_table     —— §4.1A —— c_i 的 Lagrange 冪等元 (4.1.9)–(4.1.10) → 特徵標表 (4.1.11)；跡、正交性
oh_direct_product_characters   —— §4.1B —— 48 個帶號置換矩陣 ＝ O_h；10×10 表 ＝ C_i ⊗ O；T_{1u} 列 ＝ 3×3 矩陣的跡
td_isomorphic_to_o             —— §4.1C —— T_d ≅ O（R、i 換成 IR、Ii）；T_d 保住正四面體，O 的 R3 把它翻成對偶四面體
tetrahedral_t_th_characters    —— §4.1D —— T 的四個類與複特徵標 (4.1.20)、O 的 irrep 限制到 T、T_h；黃金比的二十面體
tetragonal_chain_split         —— §4.2A —— O⊃D4⊃D2 冪等元把 ℙ^{T1} 拆成三個 (4.2.9)–(4.2.10)；kosher 𝒟^{T2} (4.2.16)
e_irrep_six_matrices           —— §4.2A —— 𝒟^E 由二次式基底算出、只有 6 種 (4.2.19)；P^E_1 的前置因子 2/3（書印 3/4）
trigonal_and_traveling_bases   —— §4.2A —— 三方基底 𝒯(4←3) (4.2.31)、(4.2.28) 的筆誤；行進波 C4、C3 基底 (4.2.35)–(4.2.36)
subgroup_correlation_levels    —— §4.2B —— 相關表 (4.2.42)–(4.2.46) 由特徵標重算；Fig. 4.2.3 的兩張能階分裂圖
conjugate_normal_subgroups     —— §4.2C —— D2' 與 D2：同一張特徵標表、不同相關 (4.2.48)；共軛類與正規子群
six_site_model_induced         —— §4.3A —— 六點模型 (4.3.2)–(4.3.3)、陪集 (4.3.9)、0_4↑O 的置換矩陣與跡 ⇒ A1+E+T1
six_site_levels_projection     —— §4.3B —— 投影出的本徵向量 (4.3.20)–(4.3.27) 與能階 (4.3.28)；能階對 T 的圖
classical_six_mass_modes       —— §4.3B —— 古典版 (4.3.2)：ω² 公式、ω = (−α/m)^{1/2}（書印漏負號）、矩陣指數核對週期
frobenius_reciprocity_induced  —— §4.3C —— 十二個子群的 Frobenius 互反 (4.3.29)；自寫 (4.3.34) 的 1_4↑O = T1+T2
coset_factored_energy          —— §4.3C —— 只用 6 個陪集代表與 H 的第一列算能階 (4.3.44)–(4.3.46)（書印 H−T+2S）
spontaneous_breaking_induced   —— §4.3D —— S、T → 0 六重簡併；A'↑O_h、E(C4v)↑O_h、D6 的誘導、正則表示 (4.3.47)–(4.3.51)
quadrupole_field_d4h           —— §4.3E —— 電四極 V_Q：對稱基底 (4.3.56)、一階斜率、迴避交叉 Q = 2S（Fig. 4.3.5）
dipole_field_c4v_stark         —— §4.3E —— 電偶極 V_D：(4.3.66)、只有二階 Stark、D = ±8 的能階、(4.3.69)–(4.3.71)（Fig. 4.3.7）
magnetic_c4_and_field_111      —— §4.3E —— 磁場 C4（Peierls 相位）的 Zeeman 分裂；(111) 電場 C3v 的兩個 2×2 (4.3.80)–(4.3.82)
xf6_projection_analysis        —— §4.4A —— XF6 的 21 個座標：A、B、C 軌道的誘導表示分類、等型投影的秩、零動量 |c⟩、|c'⟩
xf6_frequencies_and_fit        —— §4.4B —— 三列力常數 (4.4.22) 補齊 21×21、頻率公式 (4.4.23)–(4.4.29)、UF6 擬合 k/j（Fig. 4.4.5–6）
xf6_t1u_isotope_shift          —— §4.4B —— T_{1u} 的 2×2 (4.4.33)–(4.4.34)、³²S/³⁴S 同位素位移 (4.4.38)、本徵向量 (4.4.39)
normal_coordinates_hamiltonian —— §4.4C —— 正則座標 q = ⟨e|m|x⟩、H = Σ½(p²+ω²q²)；模態解 vs 矩陣指數、能量守恆
ladder_operators_truncated     —— §4.4D —— 截斷的升降算子、[a,a†] 的 −n 格、H 的本徵值、x 的本徵值 ＝ Hermite 根
vibration_degeneracy_pascal    —— §4.4D —— 簡併度 C(ℓ+n−1, n) 的 Pascal 表 (4.4.64)、SF6 態數 40／965／11674、轉折點 (4.4.71)
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import sympy as sp

from .core import PALETTE, demo, load

SO = load("sym_oct")
SN = load("sym_nonabel")
O = SO.O
OH = SO.OH
NAMES = list(O.names)

SECTIONS = [
    ("4.1A", "The Octahedral Group (O)"),
    ("4.1B", "Full Octahedral Group (Oh)"),
    ("4.1C", "Full Tetrahedral Symmetry Td"),
    ("4.1D", "Partial Tetrahedral Symmetries T and Th"),
    ("4.2A", "Subgroup Chains and Idempotent Splitting"),
    ("4.2B", "More Subgroup Correlations"),
    ("4.2C", "Conjugate and Normal Subgroups"),
    ("4.3A", "Octahedral Models and Induced Representations"),
    ("4.3B", "Model Solving and Induced Representation Reduction"),
    ("4.3C", "Frobenius Reciprocity Theorem and Factored P Operators"),
    ("4.3D", "Spontaneous or Internal Symmetry Breaking"),
    ("4.3E", "External Symmetry Breaking"),
    ("4.4A", "Projection Analysis"),
    ("4.4B", "Solving Equations of Motion"),
    ("4.4C", "Classical Canonical Coordinates"),
    ("4.4D", "Elementary Quantum Theory of Vibrations"),
]


# ---------------------------------------------------------------- 小工具
def _c(M) -> np.ndarray:
    """sympy 矩陣（或巢狀串列）→ numpy 複數陣列。"""
    rows = M.tolist() if hasattr(M, "tolist") else M
    return np.array([[complex(sp.sympify(x)) for x in row] for row in rows])


def _r(M) -> np.ndarray:
    return _c(M).real


def _m(name: str) -> str:
    """irrep／元素名 → mathtext。"""
    return "$" + name.replace("\\mathbf 1", "1") + "$"


def _fr(v, den: int = 64) -> str:
    """小數 → 分數字串（−、/）。"""
    v = float(np.real(v))
    if abs(v) < 1e-12:
        return "0"
    f = Fraction(v).limit_denominator(den)
    if abs(float(f) - v) > 1e-9:
        return f"{v:.3g}".replace("-", "−")
    s = str(abs(f.numerator)) + ("" if f.denominator == 1 else f"/{f.denominator}")
    return ("−" if f < 0 else "") + s


def _heat(ax, A, rows, cols, fs=8, cmap="RdBu_r", fmt=_fr, vmax=None):
    """有數字的熱圖（0 不標）。"""
    A = np.asarray(A, float)
    vm = vmax or max(1e-9, float(np.abs(A).max()))
    ax.imshow(A, cmap=cmap, vmin=-vm, vmax=vm, aspect="auto")
    for (i, j), v in np.ndenumerate(A):
        if abs(v) > 1e-12:
            ax.text(j, i, fmt(v), ha="center", va="center", fontsize=fs, color="w" if abs(v) > 0.62 * vm else "k")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=fs)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows, fontsize=fs)
    ax.grid(False)


def _qmul(p, q):
    """Hamilton 四元數乘積 (w, x, y, z)。"""
    w1, x1, y1, z1 = p
    w2, x2, y2, z2 = q
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def _gv(x: dict, G=O) -> np.ndarray:
    """群代數元素 {g: 係數} → 長度 °G 的向量。"""
    return np.array([complex(sp.sympify(x.get(g, 0))) for g in G.names])


_CLS = {g: k for k, C in enumerate(O.classes) for g in C}
_SIZES = np.array([len(C) for C in O.classes], float)
_OHCLS = {g: k for k, C in enumerate(OH.classes) for g in C}
_OHSIZES = np.array([len(C) for C in OH.classes], float)
_CH_O = _c(SO.O_CHARS)
_CH_OH = _c(SO.OH_CHARS)
_MATS = {g: _r(O.mats[g]) for g in NAMES}
_KEY = {tuple(np.rint(_MATS[g]).astype(int).ravel()): g for g in NAMES}
_CACHE: dict = {}


def _name_of(A) -> str:
    return _KEY[tuple(np.rint(A).astype(int).ravel())]


def _order(A) -> int:
    B, n = A.copy(), 1
    while not np.allclose(B, np.eye(3)):
        B, n = B @ A, n + 1
    return n


def _struct() -> np.ndarray:
    """O 的類代數結構常數 N[i, j, k]（c_i c_j = Σ_k N[i,j,k] c_k），用 24×24 乘法表暴力數。"""
    if "N" not in _CACHE:
        N = np.zeros((5, 5, 5))
        for i, Ci in enumerate(O.classes):
            for j, Cj in enumerate(O.classes):
                for a in Ci:
                    for b in Cj:
                        N[i, j, _CLS[O.mul(a, b)]] += 1
        _CACHE["N"] = N / _SIZES[None, None, :]
    return _CACHE["N"]


def _cmul(x, y) -> np.ndarray:
    return np.einsum("i,j,ijk->k", x, y, _struct())


def _freq(chars, table, sizes, order) -> np.ndarray:
    """f^α = (1/°G) Σ_k °c_k χ^α_k* χ_k（numpy 版）。"""
    return ((np.conj(table) @ (sizes * np.asarray(chars, complex))) / order).real


def _sub_chars(key) -> np.ndarray:
    G, el, labels, chars = SO.SUB[key]
    if chars is None:
        return _c(SO.sub_chars(key))
    return _c(chars)


def _corr_np(key) -> np.ndarray:
    """n_{αa} = (1/°H) Σ_h χ^α(h) χ^a(h)*（大群的類特徵標 × 子群逐元素特徵標）。"""
    G, el, labels, _ = SO.SUB[key]
    tab, cls = (_CH_O, _CLS) if G == "O" else (_CH_OH, _OHCLS)
    X = _sub_chars(key)
    chiG = np.array([[tab[a, cls[h]] for h in el] for a in range(tab.shape[0])])
    return (chiG @ X.conj().T).real / len(el)


def _induced_char_np(G, sub, chi: dict) -> np.ndarray:
    """誘導特徵標（每個類一個值）：χ↑(g) = (1/°H) Σ_{x∈G} χ(x⁻¹gx)。"""
    out = []
    for C in G.classes:
        g = C[0]
        out.append(sum(chi.get(G.mul(G.inv(x), g, x), 0) for x in G.names) / len(sub))
    return np.array(out, complex)


def _cube(ax, s=1.0, color="0.65"):
    for a, b in itertools.combinations(itertools.product([-s, s], repeat=3), 2):
        if sum(x != y for x, y in zip(a, b)) == 1:
            ax.plot(*zip(a, b), color=color, lw=0.8)


def _octa(ax, P, color=PALETTE[0], lw=0.9):
    for i, j in itertools.combinations(range(len(P)), 2):
        if abs(np.dot(P[i], P[j])) < 1e-9:
            ax.plot(*P[[i, j]].T, color=color, lw=lw)


# ================================================================ §4.1 八面體群與特徵標
@demo("4.1A", "八面體群 O：24 個轉動 ＝ 四條體對角線的 4! 個置換", pages="pp. 227–231")
def octahedral_group_s4(d, show=("r1", "R1^2", "R3", "i4"), product=("r3", "R2")):
    M = _MATS
    perms = {g: SO.diag_perm(g) for g in NAMES}
    cyc = d.value("對角線置換", {g: SO.cycle_str(perms[g]) for g in NAMES})
    turn = {g: SO.o_turn(g) for g in NAMES}
    d.value("轉軸（單位向量）", {g: np.round(turn[g][0], 6) for g in NAMES})
    d.value("轉角（度）", {g: turn[g][1] for g in NAMES})
    d.value("代表元素（角, 置換）", {g: (turn[g][1], cyc[g]) for g in show})
    reps = [C[0] for C in O.classes]
    sizes = d.value("類大小（矩陣共軛暴力算）", [len({_name_of(M[x] @ M[r] @ M[x].T) for x in NAMES}) for r in reps])
    orders = d.value("各類元素的階", [_order(M[r]) for r in reps])
    a, b = product
    ab = d.value("乘積 ab", O.mul(a, b))
    hp = SO.nomogram_product(a, b)
    q = _qmul(SO.o_quat(a), SO.o_quat(b))
    qab = SO.o_quat(ab)
    sign = 1 if np.allclose(q, qab) else (-1 if np.allclose(q, -qab) else 0)
    d.value("Hamilton 圖", {"軸": np.round(hp["axis"], 6), "角": round(float(hp["deg"]), 6), "自旋½號": hp["sign"]})
    d.value("計數", "8×3 = 6×4 = 12×2 = 24 = 4!")
    tab = d.value("乘法表的類號（列 a、行 b）", np.array([[_CLS[O.mul(x, y)] for y in NAMES] for x in NAMES]))
    d.say("立方體的 24 個轉動（Fig. 4.1.2）：R_k 繞座標軸 90°、r_k 繞體對角線 120°、i_k 繞稜中點連線 180°；計數 8×3 = 6×4 = 12×2 = 24。")
    d.say("每個轉動把四條體對角線換位（Fig. 4.1.1(c)）：r1 = [132]、R1² = [13][24]、R3 = [1423]、i4 = [12]，24 個全部照 (4.2.28)。")
    d.say("g ↦ 置換 保乘法且一對一 ⇒ O ≅ S4；共軛把元素分成五類 (4.1.1)：大小 1, 8, 3, 6, 6、階 1, 3, 2, 4, 2。")
    d.say(f"乘積 ab ＝ 先 b 後 a：{a}·{b} = {ab}（p. 229）；Hamilton 圖上兩段半角弧頭尾相接，四元數的號 = {sign:+d}（自旋 ½，第 5 章）。")
    d.check("24 個置換 ＝ 書 (4.2.28)", cyc, {g: SO.O_PERM_BOOK[g] for g in NAMES})
    hom = all(perms[O.mul(x, y)] == {k: perms[x][perms[y][k]] for k in perms[y]} for x in NAMES for y in NAMES)
    d.check_true("g ↦ 置換是同態（576 個乘積）且 24 個置換互不相同 ⇒ O ≅ S4",
                 hom and len({tuple(sorted(p.items())) for p in perms.values()}) == 24)
    d.check("類大小（矩陣共軛）＝ 模組 O_CLASS_SIZES", sizes, SO.O_CLASS_SIZES)
    d.check("各類元素的階", orders, [1, 3, 2, 4, 2])
    d.check_true("3×3 矩陣乘積 ＝ 乘法表（576 對）", all(np.allclose(M[x] @ M[y], M[O.mul(x, y)]) for x in NAMES for y in NAMES))
    d.check("書上乘積 r3R2 = R1、R1²i4 = R3、R1R2 = r1、r1i1 = R1³、r1R3 = i1",
            [O.mul(x, y) for x, y, _ in SO.O_PRODUCTS_BOOK], [z for _, _, z in SO.O_PRODUCTS_BOOK])
    d.check("四元數 q(a)q(b) = ±q(ab) 的號 ＝ Hamilton 圖的號", sign, hp["sign"])

    @d.plot(size=(9, 4))
    def _(fig):
        from matplotlib.colors import ListedColormap
        ax = fig.add_subplot(1, 2, 1)
        ax.imshow(tab, cmap=ListedColormap(PALETTE[:5]), interpolation="nearest")
        bnd = np.cumsum([0] + SO.O_CLASS_SIZES) - 0.5
        for t in bnd[1:-1]:
            ax.axhline(t, color="w", lw=1.2)
            ax.axvline(t, color="w", lw=1.2)
        cen = (bnd[:-1] + bnd[1:]) / 2
        labs = ["$1$", "$r$", "$R^2$", "$R$", "$i$"]
        ax.set_xticks(cen)
        ax.set_xticklabels(labs)
        ax.set_yticks(cen)
        ax.set_yticklabels(labs)
        ax.set_xlabel("右因子 b（先做）")
        ax.set_ylabel("左因子 a")
        ax.set_title("乘法表 ab：顏色 ＝ 乘積所在的類")
        ax.grid(False)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(range(5), sizes, color=PALETTE[:5])
        for k, r in enumerate(reps):
            ax2.text(k, sizes[k] + 0.2, f"{turn[r][1]}°\n{cyc[r] or '( )'}", ha="center", fontsize=8)
        ax2.set_xticks(range(5))
        ax2.set_xticklabels(["$1$", "$r_k,r_k^2$", "$R_k^2$", "$R_k,R_k^3$", "$i_k$"], fontsize=8)
        ax2.set_ylabel("類大小")
        ax2.set_ylim(0, 10.8)
        ax2.set_title("五個類：1 + 8 + 3 + 6 + 6 = 24")


@demo("4.1A", "O 的類代數 (4.1.6) 與 c_i 的最小方程 (4.1.8)", pages="pp. 231–233")
def octahedral_class_algebra(d, cls=4, power=5):
    N = _struct()
    e = np.eye(5)
    d.value("結構常數 N[i,j,k]", N)
    d.value("(4.1.3) 的三次乘法", {f"{a}·i1": O.mul(a, "i1") for a in ("R1^2", "R2^2", "R3^2")})
    poly = d.value("最小多項式係數（高次在前）", [int(c) for c in O.min_poly_class(cls).all_coeffs()])
    deg = len(poly) - 1
    pw = [e[0]]
    for _ in range(max(power, deg)):
        pw.append(_cmul(pw[-1], e[cls]))
    pw = d.value("c 的冪（類向量，列 n = 0, 1, …）", np.array(pw))
    Mi = d.value("乘 c 的 5×5 矩陣（類代數的正則表示）", N[cls].T)
    eig = d.value("本徵值", np.sort(np.linalg.eigvals(Mi).real))
    roots = d.value("最小多項式的根", np.sort(np.roots(poly).real))
    cen = d.value("°c χ^α / ℓ^α（每個 irrep）", (_SIZES[cls] * _CH_O[:, cls] / _CH_O[:, 0]).real)
    relation = sum(c * pw[deg - k] for k, c in enumerate(poly))
    d.say("類算子 (4.1.1)：c_r（8 個）、c_{R²}（3）、c_R（6）、c_i（6）；c_{R²}c_i 的 18 項只算三次：R1²i1 = R2、R2²i1 = i2、R3²i1 = R2³ ⇒ c_{R²}c_i = 2c_R + c_i (4.1.3)。")
    d.say("把 24×24 乘法表按類加總得整張表 (4.1.6)：c_r² = 8 + 4c_r + 8c_{R²}、c_R² = c_i² = 6 + 3c_r + 2c_{R²}、c_Rc_i = 3c_r + 4c_{R²}。")
    d.say("c_i 的冪 (4.1.7)：c_i³ = 16c_R + 20c_i、c_i⁴ = 120 + 108c_r + 104c_{R²}、c_i⁵ = 640c_R + 656c_i。")
    d.say("⇒ 最小方程 (4.1.8) c⁵ − 40c³ + 144c = (c+6)(c−6)(c+2)(c−2)c = 0；五個根 ＝ c_i 在五個 irrep 上的值 °c_iχ_i/ℓ。")
    d.say("書上筆誤：(4.1.6) 第三列的列標印 c_R，應為 c_{R²}；(4.1.7) 的 c_i⁵ = 320c_R + 20c_i⁴ + 256c_i 應為 20c_i³（照印的不滿足 (4.1.8)）。")
    d.check("暴力類代數 ＝ 書 (4.1.6)（上三角十格）", [N[i, j] for i, j in sorted(SO.O_CLASS_ALG_BOOK)],
            np.array([SO.O_CLASS_ALG_BOOK[k] for k in sorted(SO.O_CLASS_ALG_BOOK)], float))
    d.check("c_{R²}c_i = 2c_R + c_i (4.1.3)", N[2, 4], [0, 0, 0, 2, 1])
    d.check_true("類代數可交換：c_a c_b = c_b c_a", np.allclose(N, N.transpose(1, 0, 2)))
    if cls == 4:
        d.check("c_i 的冪（暴力）＝ 模組 (4.1.7)", pw[:6], np.array(SO.CI_POWERS, float))
        wrong = d.value("書上照印的 c_i⁵", 320 * e[3] + 20 * pw[4] + 256 * e[4])
        d.check_true("書上的 c_i⁵（含 20c_i⁴）不滿足 (4.1.8)", not np.allclose(wrong - 40 * pw[3] + 144 * pw[1], 0))
    d.check("最小方程作用在類向量上 ＝ 0", relation, np.zeros(5))
    d.check("多項式的根 ＝ 乘 c 矩陣的本徵值（第二種算法）", roots, eig, tol=1e-7)
    d.check("本徵值 ＝ °cχ/ℓ（特徵標表，第三種算法）", eig, np.sort(cen), tol=1e-7)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        x = np.linspace(roots[0] - 1.2, roots[-1] + 1.2, 400)
        y = np.polyval(poly, x)
        lim = 1.3 * max(1.0, np.abs(np.polyval(poly, np.linspace(roots[0], roots[-1], 400))).max())
        ax.plot(x, y, color=PALETTE[0], label="最小多項式 p(c)")
        ax.axhline(0, color="k", lw=0.6)
        for r in roots:
            labs = [SO.O_IRREP_NAMES[a] for a in range(5) if abs(cen[a] - r) < 1e-6]
            ax.plot(r, 0, "o", color=PALETTE[1])
            ax.text(r, 0.08 * lim, ",".join(_m(s) for s in labs), ha="center", fontsize=9)
        ax.set_ylim(-lim, lim)
        ax.set_xlabel("c 的本徵值")
        ax.set_ylabel("p(c)")
        ax.set_title("根 ↔ 不可約表示")
        ax.legend(loc="lower right")
        ax2 = fig.add_subplot(1, 2, 2)
        cl = ["$1$", "$c_r$", "$c_{R^2}$", "$c_R$", "$c_i$"]
        _heat(ax2, Mi, cl, cl)
        ax2.set_title(f"乘以 {cl[cls]} 的矩陣（行 ＝ 被乘的類）")


@demo("4.1A", "由 c_i 的冪等元得到 O 的特徵標表 (4.1.9)–(4.1.11)", pages="pp. 232–233")
def octahedral_character_table(d, show="T_2"):
    e = np.eye(5)
    roots = sorted(SO.CI_ROOTS)
    P = {}
    for rho in roots:
        x = e[0].copy()
        for r in roots:
            if r != rho:
                x = _cmul(x, (e[4] - r * e[0]) / (rho - r))
        P[SO.CI_ROOTS[rho]] = x
    names = SO.O_IRREP_NAMES
    Pm = d.value("冪等元的類係數（列 A1 … T2）", np.array([P[a] for a in names]))
    dims = d.value("維度 ℓ = (24·係數₁)^{1/2}", np.sqrt(24 * Pm[:, 0]))
    chars = d.value("特徵標表（由冪等元）", 24 * Pm / dims[:, None])
    pw = [e[0]]
    for _ in range(4):
        pw.append(_cmul(pw[-1], e[4]))
    pt2 = d.value("ℙ^{T2} 由 (4.1.9) 的多項式", (pw[4] + 2 * pw[3] - 36 * pw[2] - 72 * pw[1]) / (-256))
    reps = [C[0] for C in O.classes]
    tr = d.value("不可約表示矩陣的跡", np.array([[np.trace(_r(SO.irrep(a, g))) for g in reps] for a in names]))
    ang = np.radians([SO.o_turn(g)[1] for g in reps])
    d.value("Γ 名", dict(zip(names, SO.O_IRREP_ALT)))
    d.value(f"ℙ^{show}", SN.ga_tex(O, SO.o_central(show)))
    d.say("c_i 的五個根各給一個全對易冪等元：ℙ^α = Π_{r≠ρ}(c_i − r)/(ρ − r) (4.1.9)；例 ℙ^{T2} = (c_i⁴ + 2c_i³ − 36c_i² − 72c_i)/(−256) = (3 − c_{R²} − c_R + c_i)/8。")
    d.say("五個 (4.1.10)：ℙ^{A1} = Σ/24、ℙ^E = (2 − c_r + 2c_{R²})/12、ℙ^{T1} = (3 − c_{R²} + c_R − c_i)/8 …")
    d.say("ℙ^α = (ℓ^α/24) Σ_g χ^α(g)* g：單位元的係數 ℓ²/24 給維度，其餘係數 × 24/ℓ 就是特徵標表 (4.1.11)。")
    d.say("1 + 1 + 4 + 9 + 9 = 24；T1 的特徵標 ＝ 轉動矩陣的跡 1 + 2cos θ（例 χ^{T1}(R) = 1 + 2cos 90° = 1）；下標 1、2 ＝ 對 R 偶、奇 (4.1.12)。")
    d.check("冪等元 ＝ 書 (4.1.10)", Pm, np.array([[float(x) for x in SO.O_CLASS_IDEMP_BOOK[a]] for a in names]))
    d.check("ℙ^{T2}：多項式形 ＝ Lagrange 積", pt2, P["T_2"])
    d.check("特徵標（冪等元）＝ 書 (4.1.11)", chars, _r(SO.O_CHARS))
    d.check("特徵標 ＝ 不可約表示矩陣的跡（第二種算法）", tr, chars)
    d.check("列正交 Σ_k °c_k χ^α_k χ^β_k = 24 δ", chars @ np.diag(_SIZES) @ chars.T, 24 * np.eye(5))
    d.check("T1：χ = 1 + 2cos θ", chars[3], 1 + 2 * np.cos(ang))
    d.check_true("ℙ^αℙ^β = δℙ^α 且 Σℙ^α = 1",
                 all(np.allclose(_cmul(Pm[a], Pm[b]), Pm[a] if a == b else 0) for a in range(5) for b in range(5))
                 and np.allclose(Pm.sum(0), e[0]))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        rows = [f"{_m(a)} ({_m(g)})" for a, g in zip(names, SO.O_IRREP_ALT)]
        _heat(ax, chars, rows, ["$1$", "$r$", "$R^2$", "$R$", "$i$"], fs=9)
        ax.set_title("特徵標表 (4.1.11)")
        ax2 = fig.add_subplot(1, 2, 2)
        left = 0.0
        for k, a in enumerate(names):
            ax2.barh(0, dims[k] ** 2, left=left, color=PALETTE[k], edgecolor="w")
            if dims[k] ** 2 < 2:
                ax2.text(left + 0.2, 0.5 + 0.14 * k, f"{_m(a)}：{int(round(dims[k] ** 2))}", ha="left", va="center", fontsize=9)
            else:
                ax2.text(left + dims[k] ** 2 / 2, 0, f"{_m(a)}\n{int(round(dims[k] ** 2))}", ha="center", va="center", fontsize=9)
            left += dims[k] ** 2
        ax2.set_xlim(0, 24)
        ax2.set_ylim(-0.5, 0.85)
        ax2.set_yticks([])
        ax2.set_xlabel("Σ ℓ² = 24（°O）")
        ax2.set_title("維度平方和")


@demo("4.1B", "O_h = O × C_i：48 個帶號置換矩陣與 10×10 特徵標表", pages="pp. 234–235")
def oh_direct_product_characters(d, row="T_{1u}"):
    mats = []
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3):
            A = np.zeros((3, 3))
            for i in range(3):
                A[p[i], i] = s[i]
            mats.append(A)
    keys = {tuple(A.astype(int).ravel()) for A in mats}
    closed = all(tuple((A @ B).astype(int).ravel()) in keys for A in mats for B in mats)
    ohkeys = {tuple(_r(OH.mats[g]).astype(int).ravel()) for g in OH.names}
    X = d.value("O_h 特徵標表", _r(SO.OH_CHARS))
    K = np.kron(np.array([[1, 1], [1, -1]]), _r(SO.O_CHARS))
    reps = [C[0] for C in OH.classes]
    k = SO.OH_IRREP_NAMES.index(row)
    tr = d.value("3×3 矩陣的跡（每個類）", np.array([np.trace(_r(OH.mats[g])) for g in reps]))
    d.value(f"{row} 列", X[k])
    d.value("類大小", _OHSIZES)
    d.value("𝒟^{T1u}(Ir1)", _r(SO.irrep("T_{1u}", "I.r1")))
    d.say("O_h = O × C_i (4.1.13)：48 = 3!·2³ ＝ 三個座標軸的排列 × 正負號 (4.1.14)；r1|x1⟩ = |x2⟩、I|x_k⟩ = −|x_k⟩ (4.1.15)。")
    d.say("特徵標 (4.1.16)：χ^{αg}(Ig) = χ^α(g)、χ^{αu}(Ig) = −χ^α(g) ⇒ 10×10 表 ＝ C_i 表 ⊗ O 表（四塊 ± 的 O 表）。")
    d.say("T_{1u} ＝ 向量 (x, y, z)：特徵標就是 3×3 矩陣的跡 (3, 0, −1, 1, −1, −3, 0, 1, −1, 1)；𝒟^{αu}(IR) = −𝒟^α(R) (4.1.18)。")
    d.say("書上筆誤：(4.1.17) 右下的 ξ^{T2u}_{IR} 應為 χ^{T2u}_{IR}。")
    d.check_true("48 個帶號置換矩陣對乘法封閉（成群）", closed and len(keys) == 48)
    d.check_true("這 48 個矩陣 ＝ 模組 O_h 的 48 個元素", keys == ohkeys)
    d.check("10×10 表 ＝ C_i ⊗ O（kron）", X, K)
    d.check(f"{row} 列 ＝ 3×3 矩陣的跡（第二種算法）", X[SO.OH_IRREP_NAMES.index("T_{1u}")], tr)
    d.check("列正交 Σ °c χχ = 48δ", X @ np.diag(_OHSIZES) @ X.T, 48 * np.eye(10))
    d.check("𝒟^{T1u}(Ir1) = −𝒟^{T1}(r1) (4.1.18)", _r(SO.irrep("T_{1u}", "I.r1")), -_r(SO.irrep("T_1", "r1")))

    @d.plot(size=(7.5, 5))
    def _(fig):
        from matplotlib.patches import Rectangle
        ax = fig.add_subplot()
        cols = ["$1$", "$r$", "$R^2$", "$R$", "$i$", "$I$", "$Ir$", "$IR^2$", "$IR$", "$Ii$"]
        _heat(ax, X, [_m(a) for a in SO.OH_IRREP_NAMES], cols, fs=8)
        ax.add_patch(Rectangle((-0.5, k - 0.5), 10, 1, fill=False, ec="k", lw=2))
        ax.axhline(4.5, color="k", lw=0.8)
        ax.axvline(4.5, color="k", lw=0.8)
        ax.set_title(f"四塊 ＝ ± O 表；框 ＝ {_m(row)}")


@demo("4.1C", "T_d ≅ O：R、i 換成 IR、Ii", pages="p. 236")
def td_isomorphic_to_o(d, flip="R3"):
    TD = SO.TD
    phi = SO.O_TO_TD
    TM = {g: _r(TD.mats[g]) for g in TD.names}
    hom = all(np.allclose(TM[phi[a]] @ TM[phi[b]], TM[phi[O.mul(a, b)]]) for a in NAMES for b in NAMES)
    V = np.array([SO.R_AXES[k] for k in (1, 2, 3, 4)], float)
    Vset = {tuple(v) for v in V.astype(int)}
    keep = all({tuple(np.rint(TM[g] @ v).astype(int)) for v in V} == Vset for g in TD.names)
    img = {tuple(np.rint(_MATS[flip] @ v).astype(int)) for v in V}
    dets = d.value("det（T_d 的 24 個）", {g: int(round(np.linalg.det(TM[g]))) for g in TD.names})
    d.value("正四面體頂點（r_k 的軸）", V)
    d.value(f"{flip} 作用後的頂點", np.array(sorted(img)))
    d.value("T_d 類大小", [len(C) for C in TD.classes])
    d.say("T_d = {1, r, r², R², IR, IR³, Ii}（p. 236）：把 O 的 R_k、i_k 換成 IR_k、Ii_k（轉反射 S4、鏡面），其餘不變。")
    d.say("這個對應保乘法 ⇒ T_d ≅ O，特徵標表 (4.1.11) 照用（只改類名）。")
    d.say("T_d 的 24 個矩陣都保住正四面體 {r_k 的軸}；O 的 R3 卻把它翻成對偶的四面體（頂點全變號）。")
    d.say("12 個真轉動 {1, r, r², R²} ＝ T、12 個非真轉動 det = −1。")
    d.check_true("模組 O.iso_to(T_d) 為真", O.iso_to(TD, phi))
    d.check_true("自算：φ(a)φ(b) = φ(ab)（576 對，矩陣乘積）", hom)
    d.check_true("T_d 每個元素保住正四面體的頂點集合", keep)
    d.check_true(f"O 的 {flip} 把正四面體變成 −（對偶四面體）", img == {tuple(-np.array(v)) for v in Vset})
    d.check("det = +1 與 −1 各 12 個", sorted(dets.values()).count(1), 12)
    d.check("T_d 類大小 ＝ O 的 1, 8, 3, 6, 6", [len(C) for C in TD.classes], SO.O_CLASS_SIZES)

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        _cube(ax)
        for i, j in itertools.combinations(range(4), 2):
            ax.plot(*V[[i, j]].T, color=PALETTE[0], lw=2)
            ax.plot(*(-V[[i, j]]).T, color=PALETTE[1], lw=1.2, ls="--")
        for k in range(4):
            ax.text(*(1.15 * V[k]), f"$r_{k + 1}$", color=PALETTE[0], fontsize=10)
        ax.plot([0, 0], [0, 0], [-1.4, 1.4], color=PALETTE[2], lw=1.5)
        ax.text(0, 0, 1.5, "$IR_3$ 軸", color=PALETTE[2], fontsize=9)
        ax.set_box_aspect((1, 1, 1), zoom=1.05)
        ax.set_axis_off()
        ax.set_title("實線：T_d 保住的四面體；虛線：R3 翻出的對偶四面體", fontsize=9)


@demo("4.1D", "T 與 T_h 的特徵標 (4.1.20)；黃金比的二十面體", pages="pp. 236–237")
def tetrahedral_t_th_characters(d, ratio=None):
    T = SO.TGRP
    sizes = d.value("T 的類大小", [len(C) for C in T.classes])
    X = d.value("T 特徵標表", _c(SO.T_CHARS))
    Xca = _c(T.char_table_class_algebra()[1])
    ocls = [_CLS[C[0]] for C in T.classes]
    res = {a: _CH_O[k, ocls] for k, a in enumerate(SO.O_IRREP_NAMES)}
    d.value("O 的 irrep 限制到 T", res)
    sz = np.array(sizes, float)
    phi = float(SO.GOLDEN)
    from scipy.optimize import brentq
    a_star = d.value("兩種稜長相等的長寬比", brentq(lambda a: 2 * a * a - 2 * a + 2 - 4, 1.0, 3.0))
    a = phi if ratio is None else ratio
    Vt = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            Vt += [(0, s1, s2 * a), (s1, s2 * a, 0), (s2 * a, 0, s1)]
    Vt = d.value("三個矩形的 12 個頂點", np.array(Vt, float))
    D = np.linalg.norm(Vt[:, None] - Vt[None], axis=2)
    nb = d.value("每個頂點距離 2 的鄰居數", [int(np.sum(np.abs(D[i] - 2) < 1e-9)) for i in range(12)])
    d.value("黃金比", phi)
    d.say("T = {1, r_k, r_k², R_k²}（12 個）；在 T 裡 r_k 與 r_k² 不共軛 ⇒ 四個類，大小 1, 4, 4, 3 (4.1.19)。")
    d.say("(4.1.20)：χ^A = 1、χ^ε = (1, ε, ε*, 1)、χ^{ε*} = (1, ε*, ε, 1)、χ^T = (3, 0, 0, −1)，ε = e^{2πi/3}；T_h = T × C_i。")
    d.say("O 的 irrep 限制到 T：A1、A2 → A，E → ¹E + ²E（一對共軛），T1、T2 → T。")
    d.say("T_h 的三個互相垂直的矩形，長寬比 = (1+√5)/2 = 1.6180 時 12 個頂點等距相連 ⇒ 二十面體 I_h（Fig. 4.1.6）。")
    d.say("書上筆誤：(4.1.20) 第 3 列的標記也印 χ^ε，應為共軛 χ^{ε*}。")
    d.check("T 的類大小 1, 4, 4, 3", sizes, [1, 4, 4, 3])
    d.check_true("r1 與 r1² 在 T 裡不同類、在 O 裡同類", T.class_of("r1") != T.class_of("r1^2") and _CLS["r1"] == _CLS["r1^2"])
    d.check("書 (4.1.20) ＝ T 的類代數算出的表", X, Xca)
    d.check("O 的 E 限制到 T ＝ ¹E + ²E（第二種算法）", res["E"], X[1] + X[2])
    d.check("O 的 T1 限制到 T ＝ χ^T", res["T_1"], X[3])
    d.check("列正交 Σ °c χ χ* = 12δ（複數）", X @ np.diag(sz) @ X.conj().T, 12 * np.eye(4))
    d.check("T_h 表 ＝ C_i ⊗ T", _c(SO.TH_CHARS), np.kron(np.array([[1, 1], [1, -1]]), X))
    d.check("兩種稜長相等 ⇔ a² − a − 1 = 0 ⇒ a = 黃金比", a_star, phi)
    if ratio is None:
        d.check("黃金比時每個頂點有 5 個等距鄰居（二十面體）", nb, [5] * 12)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        t = np.linspace(0, 2 * np.pi, 200)
        ax.plot(np.cos(t), np.sin(t), color="0.7", lw=0.8)
        offs = [(0.08, 0.08), (0.08, 0.08), (0.08, -0.2), (0.08, 0.08)]
        for k, nm in enumerate(SO.T_IRREP_NAMES):
            z = X[k, 1]
            ax.plot(z.real, z.imag, "o", color=PALETTE[k], ms=8)
            ax.text(z.real + offs[k][0], z.imag + offs[k][1], _m(nm), fontsize=11, color=PALETTE[k])
        ax.set_aspect("equal")
        ax.set_xlim(-1.4, 1.5)
        ax.set_ylim(-1.3, 1.3)
        ax.set_xlabel("Re χ($r_1$)")
        ax.set_ylabel("Im χ($r_1$)")
        ax.set_title("T 的四個 irrep 在 $r_1$ 的特徵標")
        ax2 = fig.add_subplot(1, 2, 2)
        aa = np.linspace(1.0, 2.3, 200)
        ax2.plot(aa, 2 + 0 * aa, color=PALETTE[0], label="矩形短邊 2")
        ax2.plot(aa, np.sqrt(2 * aa ** 2 - 2 * aa + 2), color=PALETTE[1], label="相鄰矩形頂點的距離")
        ax2.axvline(phi, color="k", ls="--", lw=0.8)
        ax2.text(phi + 0.03, 1.55, f"φ = {phi:.4f}", fontsize=9)
        ax2.set_xlabel("矩形長寬比 a")
        ax2.set_ylabel("距離")
        ax2.set_title("a = φ 時 30 條稜等長")
        ax2.legend(loc="upper left")


# ================================================================ §4.2 子群鏈與相關
@demo("4.2A", "O⊃D4⊃D2：冪等元把 T1 的 ℙ 拆成三個；kosher 的 T2 矩陣", pages="pp. 237–242")
def tetragonal_chain_split(d, alpha="T_1"):
    P = SO.chain_split(alpha)
    V = d.value("P^α_j 的係數（列 j、行 24 個元素）", np.array([_gv(x).real for x in P]))
    d.value("P^α_j（TeX）", [SN.ga_tex(O, x) for x in P])
    ell = len(P)
    Ej = SO.elementary_from_irrep(SO.TETRA[alpha], ell)
    Vel = np.array([_gv(Ej[(j, j)]).real for j in range(ell)])
    d4 = SO.d4_idempotents()
    d.value("D4⊃D2 的六個冪等元", {k: SN.ga_tex(O, v) for k, v in d4.items()})
    d.value("鏈標記（D4, D2）", SO.TETRA_LABELS[alpha])
    T1 = {g: _r(SO.irrep("T_1", g)) for g in NAMES}
    T2 = {g: _r(SO.irrep("T_2", g)) for g in NAMES}
    S = np.diag([1.0, -1.0, 1.0])
    d.value("𝒟^{T2}(R3)", T2["R3"])
    D4 = SO.SUB["D4"][1]
    blk = all(np.allclose(T1[g][:2, 2], 0) and np.allclose(T1[g][2, :2], 0) for g in D4)
    d.say("D4 = {1, R3, R3², R3³, R1², R2², i3, i4} ⊃ D2 = {1, R1², R2², R3²}：六個冪等元相加 = 1 (4.2.8)（P^E_1 = P^E p^{B1}、P^E_2 = P^E p^{B2}）。")
    d.say("ℙ^{T1} 乘上 (4.2.8)：只剩三項 P^{T1}_1 + P^{T1}_2 + P^{T1}_3 (4.2.9)；例 P^{T1}_1 = (1 + R1² − R2² − R3² + R1 + R1³ − i5 − i6)/8 (4.2.10)。")
    d.say("鏈標記 (4.2.11)：x̂ = |T1 E B1⟩、ŷ = |T1 E B2⟩、ẑ = |T1 A2 A2⟩；𝒟^{T1}↓D4 = E ⊕ A2，D4 的 8 個矩陣都是 2+1 塊對角 (4.2.13)。")
    d.say("T2 的 kosher 版 (4.2.16)：𝒟^{T2}(g) = χ^{A2}(g) S𝒟^{T1}(g)S、S = diag(1, −1, 1)，讓 D4 的 E 塊與 T1 相同、右下 = B2。")
    if alpha == "T_1":
        d.check("鏈分裂 ＝ 書 (4.2.10)（÷8）", V, np.array([_gv(SO.P410_BOOK[j]).real for j in range(3)]) / 8)
    d.check("鏈分裂 ＝ (ℓ/24)Σ𝒟_jj(g)* g（由 irrep 矩陣，第二種算法）", V, Vel)
    PP = [[O.ga_mul(P[a], P[b]) for b in range(ell)] for a in range(ell)]
    d.check_true("P_aP_b = δ_ab P_a（群代數乘法）", all(np.allclose(_gv(PP[a][b]), _gv(P[a]) if a == b else 0)
                                                     for a in range(ell) for b in range(ell)))
    d.check("D4⊃D2 六個冪等元相加 = 1 (4.2.8)", sum(_gv(v).real for v in d4.values()), np.eye(24)[0])
    d.check_true("D4 的 8 個 𝒟^{T1} 都是 2+1 塊對角", blk)
    d.check_true("kosher 公式 ＝ 模組 𝒟^{T2} ＝ 書 (4.2.16) 全部 24 個",
                 all(np.allclose(SO.chi_A2(g) * S @ T1[g] @ S, T2[g]) and np.allclose(_r(SO.signed_perm(SO.T2_BOOK[g])), T2[g])
                     for g in NAMES))

    @d.plot(size=(9.5, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        _heat(ax, 8 * V, [f"$P^{{{alpha}}}_{j + 1}$" for j in range(ell)], [_m(O.tex[g]) for g in NAMES], fs=8, fmt=lambda v: f"{v:+.0f}" if abs(v - round(v)) < 1e-9 else f"{v:.2f}")
        ax.tick_params(axis="x", labelrotation=90)
        ax.set_title(f"8 × 係數：(4.2.10) 每列 8 項（D4⊃D2 標記 {', '.join(a + '/' + b for a, b in SO.TETRA_LABELS[alpha])}）", fontsize=10)


@demo("4.2A", "E 表示只有 6 種矩陣；P(E,1) 的前置因子 2/3", pages="pp. 242–244")
def e_irrep_six_matrices(d, book_prefactor=0.75):
    Q1 = np.diag([-1.0, -1.0, 2.0]) / math.sqrt(6)
    Q2 = np.diag([1.0, -1.0, 0.0]) / math.sqrt(2)
    Qs = [Q1, Q2]
    DE = {g: np.array([[np.trace(Qs[j] @ _MATS[g] @ Qs[k] @ _MATS[g].T) for k in range(2)] for j in range(2)]) for g in NAMES}
    d.value("𝒟^E（二次式基底，24 個）", DE)
    groups = {}
    for g in NAMES:
        groups.setdefault(tuple(np.round(DE[g], 9).ravel()), []).append(g)
    cosets = d.value("相同 𝒟^E 的元素（6 組）", list(groups.values()))
    Y = SO.p418("A1", 1)
    Y2 = O.ga_mul(Y, Y)
    y, y2 = _gv(Y).real, _gv(Y2).real
    cs = np.linspace(0.4, 0.9, 101)
    defect = d.value("‖x² − x‖（x = c·Y）", np.array([np.linalg.norm(c * c * y2 - c * y) for c in cs]))
    good = SO.p418("A1")
    bad = SO.p418("A1", sp.nsimplify(book_prefactor))
    d.value("P^E_1 單位元係數（正確／照印）", (float(good["1"]), float(bad["1"])))
    d.value("𝒟^{T1u}(Ir1)", _r(SO.irrep("T_{1u}", "I.r1")))
    d.say("E 的基底取二次式 |E,1⟩ ~ (2z² − x² − y²)/√6（D4 的 A1）、|E,2⟩ ~ (x² − y²)/√2（B1）：𝒟^E_{jk}(g) = Tr(Q_j M Q_k Mᵀ)。")
    d.say("24 個 𝒟^E 只有 6 種 (4.2.19)：每個 D2 陪集一種（O/D2 ≅ S3），例 𝒟^E(r1) ＝ 轉 120°、𝒟^E(R3) = diag(1, −1)。")
    d.say("(4.2.18)：P^E_1 = ℙ^E P^{A1} = (2/3)(P^{A1} − ½r1P^{A1} − ½r1²P^{A1})，單位元的係數 1/12 = ℓ^E/°G。")
    d.say(f"書上筆誤：(4.2.18b,c) 前置因子印 3/4（單位元係數 3/32），不是冪等元；只有 c = 2/3 讓 (cY)² = cY。")
    d.say("Fig. 4.2.1：𝒟^{T1u}(Ir1) = −𝒟^{T1}(r1)、𝒟^{T1u}_{21}(Ir1) = −1 (4.2.20)、𝒟^{T1u}(IR1²) = diag(−1, 1, 1) (4.2.21)。")
    d.check_true("二次式算的 𝒟^E ＝ 模組 irrep（24 個）", all(np.allclose(DE[g], _r(SO.irrep("E", g))) for g in NAMES))
    d.check("相同矩陣的 6 組 ＝ D2 陪集（E_COSET_CLASSES）", sorted(map(sorted, cosets)), sorted(map(sorted, SO.E_COSET_CLASSES)))
    d.check_true("書 (4.2.19) 的 6 個矩陣相符", all(np.allclose(DE[g], _r(M)) for g, M in SO.E_BOOK_REPS.items()))
    d.check_true("ℙ^E · P^{A1}(D4) ＝ p418（2/3，群代數乘法）",
                 np.allclose(_gv(O.ga_mul(SO.o_central("E"), SO.d4_idempotents()["A1"])), _gv(good)))
    d.check_true("2/3 是冪等元、照印的 3/4 不是", O.ga_eq(O.ga_mul(good, good), good) and not O.ga_eq(O.ga_mul(bad, bad), bad))
    d.check("‖x² − x‖ 的零點在 c = 2/3", cs[np.argmin(defect)], 2 / 3, tol=6e-3)
    d.check("𝒟^{T1u}(IR1²) = diag(−1, 1, 1) (4.2.21)", _r(SO.irrep("T_{1u}", "I.R1^2")), np.diag([-1.0, 1, 1]))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        flag = np.array([[0.15, 0], [1.0, 0], [1.0, 0.12], [0.55, 0.12], [0.55, 0.3], [0.4, 0.3], [0.4, 0.12], [0.15, 0.12], [0.15, 0]]).T
        for k, grp in enumerate(SO.E_COSET_CLASSES):
            Mg = DE[grp[0]]
            F = Mg @ flag
            ax.fill(F[0], F[1], color=PALETTE[k], alpha=0.75)
            tip = Mg @ np.array([1.22, 0.22])
            ax.text(tip[0], tip[1], _m(O.tex[grp[0]]), ha="center", va="center", fontsize=10, color=PALETTE[k])
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.45, 1.45)
        ax.set_xlabel("$|E,1\\rangle$ 分量")
        ax.set_ylabel("$|E,2\\rangle$ 分量")
        ax.set_title("6 種 $\\mathcal{D}^E$ 作用在旗子上（D3 的樣子）")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(cs, defect, color=PALETTE[0])
        for c, lab, col, yy in ((2 / 3, "2/3（正確）", PALETTE[2], 0.92), (book_prefactor, f"{_fr(book_prefactor)}（書印）", PALETTE[1], 0.72)):
            ax2.axvline(c, color=col, ls="--", lw=1)
            ax2.text(c + 0.005, defect.max() * yy, lab, color=col, fontsize=9)
        ax2.set_xlabel("前置因子 c")
        ax2.set_ylabel("$\\|x^2-x\\|$")
        ax2.set_title("冪等的條件只在 c = 2/3")


@demo("4.2A", "三方基底 T(4←3) 與行進波 C4、C3 基底", pages="pp. 244–251")
def trigonal_and_traveling_bases(d, show="R1^2"):
    T43 = _r(SO.T43)
    T1 = {g: _r(SO.irrep("T_1", g)) for g in NAMES}
    trig = {g: T43.T @ T1[g] @ T43 for g in NAMES}
    d.value("𝒯(4←3)", T43)
    d.value(f"𝒟_trig({show})", trig[show])
    D3, C2 = SO.SUB["D3"][1], ["1", "i4"]
    U = _c(SO.TMOV4)
    d.value("𝒯（C4 行進波，行 1_4, 3_4, 0_4）", U)
    c4 = {g: U.conj().T @ T1[g] @ U for g in NAMES}
    eps = np.exp(2j * np.pi / 3)
    c3r1 = d.value("𝒟^{T1}(r1) 的 C3 基底", _c(SO.irrep("T_1", "r1", "c3")))
    ev = d.value("𝒟^{T1}(R3) 的本徵值（numpy）", np.sort_complex(np.linalg.eigvals(T1["R3"])))
    typo = {k: (float(b), float(r)) for k, (b, r) in SO.TRIG_T1_BOOK_TYPOS.items()}
    d.value("(4.2.28) 筆誤（照印, 更正）", typo)
    col = trig["r2^2"][:, 0].copy()
    col_book = col.copy()
    col_book[1] = typo[("r2^2", 1, 0)][0]
    d.say("O⊃D3⊃C2（D3 = {1, r1, r1², i2, i4, i5}、C2 = {1, i4}）：v̂1 = (1,−1,0)/√2 沿 i4 軸、v̂2 = (1,1,−2)/√6、v̂3 = (1,1,1)/√3 沿 r1 軸 (4.2.26)。")
    d.say("𝒟_trig = 𝒯†𝒟^{T1}𝒯 (4.2.32)：D3 的元素 2+1 塊對角、C2 全對角；四方對角的 R1² 變成不對角 (4.2.28)。")
    d.say("書上筆誤：(4.2.28) 𝒟21(r2²) 印 √3/3 應 √3/6、𝒟21(r2) 印 −√3/3 應 −√3/6、𝒟23(R2²) 印 √2/2 應 √2/3（照印的第一行不是單位向量）。")
    d.say("行進波 (4.2.36)：|1_4⟩ = (−x̂ − iŷ)/√2、|3_4⟩ = (x̂ − iŷ)/√2、|0_4⟩ = ẑ ⇒ 𝒯†𝒟^{T1}(R3)𝒯 = diag(−i, i, 1)。")
    d.say("書上筆誤：(4.2.36) 右邊印 diag(i, −i, 1)，那是 R3³。C3 行進波（仿 (4.2.36)）：𝒟^{T1}(r1) = diag(ε*, ε, 1)，ε = e^{2πi/3}。")
    d.check("𝒯(4←3) ＝ 投影算出的基底 TRIG_U_T1", T43, _r(SO.TRIG_U_T1))
    d.check("𝒯 是正交矩陣", T43.T @ T43, np.eye(3))
    d.check_true("𝒯†𝒟𝒯 ＝ 模組三方 irrep（24 個）", all(np.allclose(trig[g], _r(SO.irrep("T_1", g, "trigonal"))) for g in NAMES))
    d.check_true("書 (4.2.28) 的類代表相符", all(np.allclose(trig[g], _r(M)) for g, M in SO.TRIG_T1_BOOK.items()))
    d.check_true("D3 的 6 個 2+1 塊對角、C2 的全對角",
                 all(np.allclose(trig[g][:2, 2], 0) and np.allclose(trig[g][2, :2], 0) for g in D3)
                 and all(np.allclose(trig[g], np.diag(np.diag(trig[g]))) for g in C2))
    d.check("更正值 ＝ 計算值（三個筆誤）", [trig[g][i, j] for (g, i, j) in typo], [r for _, r in typo.values()])
    d.check_true("照印的 r2² 第一行不是單位向量、更正的是", abs(np.linalg.norm(col) - 1) < 1e-12 and abs(np.linalg.norm(col_book) - 1) > 1e-3)
    d.check("𝒯†𝒟(R3)𝒯 = diag(−i, i, 1)", c4["R3"], np.diag([-1j, 1j, 1]))
    d.check("本徵值 {−i, i, 1}（numpy 對角化，第二種算法）", ev, np.sort_complex(np.array([-1j, 1j, 1])))
    d.check("書印的 diag(i, −i, 1) ＝ 𝒟(R3³)", _c(SO.D436_BOOK), c4["R3^3"])
    d.check("C3 基底：𝒟^{T1}(r1) = diag(ε*, ε, 1)", c3r1, np.diag([eps.conjugate(), eps, 1]))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        t = np.linspace(0, 2 * np.pi, 200)
        ax.plot(np.cos(t), np.sin(t), color="0.75", lw=0.8)
        pts = [(-1j, "$1_4$", 0), (1j, "$3_4$", 0), (1, "$0_4\\ 0_3$", 0),
               (eps.conjugate(), "$1_3$", 1), (eps, "$2_3$", 1)]
        for z, lab, k in pts:
            ax.plot(z.real, z.imag, "o" if k == 0 else "s", color=PALETTE[k], ms=8)
            ax.text(z.real * 1.18, z.imag * 1.18, lab, ha="center", va="center", fontsize=10, color=PALETTE[k])
        ax.plot([], [], "o", color=PALETTE[0], label="$\\mathcal{D}^{T_1}(R_3)$ 的本徵值")
        ax.plot([], [], "s", color=PALETTE[1], label="$\\mathcal{D}^{T_1}(r_1)$ 的本徵值")
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.legend(loc="lower left", fontsize=7)
        ax.set_title("行進波 ＝ 本徵值的相位")
        ax2 = fig.add_subplot(1, 2, 2)
        ph = np.linspace(0, 2 * np.pi, 200)
        for k, (vec, lab) in enumerate(((U[:, 0], "$|1_4\\rangle$"), (U[:, 1], "$|3_4\\rangle$"))):
            xy = np.array([(vec[:2] * np.exp(-1j * p)).real for p in ph])
            ax2.plot(xy[:, 0], xy[:, 1], color=PALETTE[k], label=lab + "（行進波）")
            ax2.annotate("", xy=xy[12], xytext=xy[0], arrowprops=dict(arrowstyle="->", color=PALETTE[k], lw=1.5))
        ax2.plot(np.cos(ph) / np.sqrt(2), 0 * ph, color=PALETTE[2], lw=2.5, label="$\\hat x$ 駐波")
        ax2.set_aspect("equal")
        ax2.set_xlim(-1, 1)
        ax2.set_ylim(-1, 1)
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        ax2.legend(loc="upper right", fontsize=7)
        ax2.set_title("圓偏振 ↔ 線偏振")


def _chain_levels(ax, third, title):
    """Fig. 4.2.3 式的三欄能階圖：O → D4 → (D2 或 C4)；能量是示意值。"""
    x = [0.0, 1.7, 3.4]
    w = 0.9
    for n, a in enumerate(SO.O_IRREP_NAMES):
        col = PALETTE[n]
        e0 = 3.2 * n
        ax.plot([x[0], x[0] + w], [e0, e0], color=col, lw=2.5)
        ax.text(x[0] - 0.08, e0, _m(a), ha="right", va="center", fontsize=9, color=col)
        rows = SO.TETRA_LABELS[a]
        lab3 = [b for _, b in rows] if third == "D2" else SO.MOV4_LABELS[a]
        d4 = []
        for r, _ in rows:
            if r not in d4:
                d4.append(r)
        e4 = {r: e0 + 1.0 * (i - (len(d4) - 1) / 2) for i, r in enumerate(d4)}
        for r in d4:
            ax.plot([x[1], x[1] + w], [e4[r], e4[r]], color=col, lw=2)
            ax.plot([x[0] + w, x[1]], [e0, e4[r]], color=col, lw=0.6, ls=":")
            ax.text(x[1] + w / 2, e4[r] + 0.12, _m(r), ha="center", va="bottom", fontsize=7, color=col)
            members = [k for k, (rr, _) in enumerate(rows) if rr == r]
            for j, k in enumerate(members):
                e3 = e4[r] + 0.55 * (j - (len(members) - 1) / 2)
                ax.plot([x[2], x[2] + w], [e3, e3], color=col, lw=1.6)
                ax.plot([x[1] + w, x[2]], [e4[r], e3], color=col, lw=0.6, ls=":")
                ax.text(x[2] + w + 0.06, e3, _m(lab3[k]), ha="left", va="center", fontsize=7, color=col)
    ax.set_xticks([x[0] + w / 2, x[1] + w / 2, x[2] + w / 2])
    ax.set_xticklabels(["$O$", "$D_4$", "$D_2$" if third == "D2" else "$C_4$"])
    ax.set_yticks([])
    ax.set_xlim(-0.6, x[2] + w + 0.6)
    ax.set_ylim(-1.5, 3.2 * 4 + 1.6)
    ax.set_ylabel("能量（示意）")
    ax.set_title(title)
    ax.grid(False)


@demo("4.2B", "相關表 (4.2.42)–(4.2.46) 與 Fig. 4.2.3 的能階分裂", pages="pp. 251–253")
def subgroup_correlation_levels(d, keys=("D4", "C4", "D3", "C3", "C2v", "C3v", "C4v")):
    tabs = {k: _r(SO.correlation(k)) for k in keys}
    d.value("相關表（列 O 或 O_h 的 irrep、行子群的 irrep）", tabs)
    d.value("子群的 irrep 名", {k: SO.SUB[k][2] for k in keys})
    C4el = SO.SUB["C4"][1]
    t1c4 = d.value("χ^{T1}↓C4", np.array([_CH_O[3, _CLS[h]] for h in C4el]))
    X4 = _sub_chars("C4")
    d.value("C4 特徵標 (4.2.43)", X4)
    d.say("相關表只靠特徵標：n_{αa} = (1/°H) Σ_h χ^α(h) χ^a(h)*（大群的類特徵標限制到子群的元素）。")
    d.say("(4.2.42a) O↓D4：A1→A1、A2→B1、E→A1+B1、T1→E+A2、T2→E+B2；(4.2.42b) O↓C4：T1→0_4+1_4+3_4（χ^{1_4}(R3) = −i，本章照書）。")
    d.say("例：χ^{T1}↓C4 = (3, 1, −1, 1) = χ^{0_4} + χ^{1_4} + χ^{3_4}；(4.2.44) O↓D3：T1→A2+E、T2→A1+E。")
    d.say("O_h↓C4v、C3v、C2v (4.2.46)：T_{1u}↓C4v = A'+E、E_g↓C4v = A'+B'、T_{1u}↓C3v = A'+E、E_g↓C3v = E。")
    d.say("Fig. 4.2.3：冪等元怎麼拆，能階就怎麼拆；O→D4→D2（駐波，Stark）與 O→D4→C4（行進波，Zeeman）去掉標記是同一張圖。")
    d.check_true("模組相關表 ＝ 書（CORR_BOOK）", all(np.allclose(tabs[k], _r(SO.CORR_BOOK[k])) for k in keys if k in SO.CORR_BOOK))
    d.check_true("numpy 特徵標內積重算 ＝ 模組（第二種算法）", all(np.allclose(_corr_np(k), tabs[k]) for k in keys))
    dims_ok = all(np.allclose(tabs[k] @ _sub_chars(k)[:, 0].real, (_CH_O if SO.SUB[k][0] == "O" else _CH_OH)[:, 0].real) for k in keys)
    d.check_true("維度守恆 Σ_a n_{αa} ℓ^a = ℓ^α", dims_ok)
    d.check("χ^{T1}↓C4 = χ^{0_4} + χ^{1_4} + χ^{3_4}", t1c4, X4[0] + X4[1] + X4[3])
    d.check("T_{1u}↓C4v = A' + E", _r(SO.correlation("C4v"))[SO.OH_IRREP_NAMES.index("T_{1u}")], [1, 0, 0, 0, 1])

    @d.plot(size=(9.5, 4.6))
    def _(fig):
        _chain_levels(fig.add_subplot(1, 2, 1), "D2", "$O\\supset D_4\\supset D_2$（駐波）")
        _chain_levels(fig.add_subplot(1, 2, 2), "C4", "$O\\supset D_4\\supset C_4$（行進波）")


@demo("4.2C", "D2' 與 D2：同一張特徵標表、不同的相關；共軛與正規", pages="pp. 253–255")
def conjugate_normal_subgroups(d, H1=("1", "R3^2", "i3", "i4"), H2=("1", "R1^2", "R2^2", "R3^2")):
    def conj_classes(H):
        return {frozenset(O.mul(g, h, O.inv(g)) for h in H) for g in NAMES}
    c1 = d.value("D2' 的共軛子群", sorted(sorted(s) for s in conj_classes(H1)))
    c2 = d.value("D2 的共軛子群", sorted(sorted(s) for s in conj_classes(H2)))
    t1 = d.value("相關 O↓D2'", _r(SO.correlation("D2'")))
    t2 = d.value("相關 O↓D2", _r(SO.correlation("D2")))
    d.value("標記", {"D2'": SO.SUB["D2'"][2], "D2": SO.SUB["D2"][2]})
    subs4 = [sorted(h) for h in SO.subgroups_of_order(O, 4)]
    klein = [h for h in subs4 if all(_order(_MATS[g]) <= 2 for g in h)]
    nnorm = sum(len(conj_classes(h)) == 1 for h in klein)
    d.value("O 裡的 D2 型子群（Klein）", klein)
    d.say("D2' = {1, R3², i3, i4} 與 D2 = {1, R1², R2², R3²} 都是 Klein 四元群：特徵標表相同 (4.2.47)。")
    d.say("但在 O 裡的相關不同 (4.2.48)：E↓D2' = A1 + A2，E↓D2 = 2A1（E 兩個分量在 D2 裡無法區分）；T1、T2 兩者都 → 三個不同的一維。")
    d.say("D2' 有三個共軛 {1, R3², i3, i4}、{1, R2², i1, i2}、{1, R1², i5, i6}（三個座標軸輪流）；D2 對所有 g 都 gD2g⁻¹ = D2：正規子群。")
    d.say("書上筆誤：p. 255「Section 4.2.A(b)」應為 4.2.A(a)。")
    d.check("D2' 的共軛 ＝ 模組 conjugates（3 個）", c1, sorted(sorted(s) for s in SO.conjugates(list(H1))))
    d.check("D2 只有自己（正規）", len(c2), 1)
    d.check_true("模組 is_normal：D2 是、D2' 不是", O.is_normal(list(H2)) and not O.is_normal(list(H1)))
    d.check("E↓D2' = A1 + A2", t1[2], [1, 0, 1, 0])
    d.check("E↓D2 = 2A1", t2[2], [2, 0, 0, 0])
    d.check_true("numpy 特徵標重算兩張相關表（第二種算法）", np.allclose(_corr_np("D2'"), t1) and np.allclose(_corr_np("D2"), t2))
    d.check("Klein 子群 4 個、其中正規 1 個（習題 4.1.3）", (len(klein), nnorm),
            (len(SO.problem_413()["D2"]), sum(n for _, n in SO.problem_413()["D2"])))

    @d.plot(size=(9, 4))
    def _(fig):
        rows = [_m(a) for a in SO.O_IRREP_NAMES]
        ax = fig.add_subplot(1, 2, 1)
        _heat(ax, t1, rows, [_m(a) for a in SO.SUB["D2'"][2]], fs=10, cmap="Blues", vmax=2.5)
        ax.set_title("$O\\downarrow D_2'$（3 個共軛）")
        ax2 = fig.add_subplot(1, 2, 2)
        _heat(ax2, t2, rows, [_m(a) for a in SO.SUB["D2"][2]], fs=10, cmap="Blues", vmax=2.5)
        ax2.set_title("$O\\downarrow D_2$（正規）")


# ================================================================ §4.3 誘導表示與六點模型
@demo("4.3A", "六點模型與 0₄↑O 的誘導表示", pages="pp. 255–260")
def six_site_model_induced(d, H=0.0, T=0.3, S=-1.0):
    Hs, Ts, Ss = sp.symbols("H T S")
    k_, t_ = sp.symbols("k t")
    Hsym = d.value("⟨H⟩ (4.3.3)", SO.six_H(Hs, Ts, Ss))
    A = d.value("−⟨a⟩ (4.3.2)", SO.six_accel(k_, t_))
    I0 = SO.six_induced("0_4")
    In = {g: _r(I0[g]) for g in NAMES}
    i4img = d.value("i4：頂點 j → (4.3.11)", [int(np.argmax(In["i4"][:, j])) + 1 for j in range(6)])
    reps = [C[0] for C in O.classes]
    tr = d.value("每個類的跡", np.array([np.trace(In[g]) for g in reps]))
    f_mod = d.value("0_4↑O 的成分（A1, A2, E, T1, T2）", [int(x) for x in O.frequencies(list(tr))])
    f_np = _freq(tr, _CH_O, _SIZES, 24)
    chi04 = {h: 1 for h in SO.SUB["C4"][1]}
    f_ind = _freq(_induced_char_np(O, SO.SUB["C4"][1], chi04), _CH_O, _SIZES, 24)
    cos = d.value("陪集 lC4（l = 陪集代表）", {l: [O.mul(l, h) for h in SO.SUB["C4"][1]] for l in SO.SITE_LEADERS})
    Hn = _r(SO.six_H(H, T, S))
    comm = max(np.abs(Hn @ In[g] - In[g] @ Hn).max() for g in NAMES)
    d.value("頂點 |1⟩…|6⟩", SO.SITES)
    d.value("數值 H（H, T, S）", Hn)
    d.say("六個谷在八面體頂點 +z, −z, +x, −x, +y, −y（Fig. 4.3.1）：相鄰穿隧 S（12 條稜）、對面穿隧 T (4.3.3)；古典版 (4.3.2) 用 h = 2k + t、s = k/2。")
    d.say("|1⟩ 的局部對稱 C4 = {1, R3, R3², R3³}：|1⟩ = P^{0_4}|1⟩ (4.3.6)–(4.3.7)；|g⟩ = g|1⟩ 只看 g 落在哪個陪集 (4.3.8)。")
    d.say("陪集 (4.3.9)：R1²C4 = {R1², i4, R2², i3}、r1C4 = {r1, i1, r4, R2} …；代表 1, R1², r1, r2, r1², r2² 給六個頂點 (4.3.10)。")
    d.say("ℐ^{0_4↑O}(g) ＝ 頂點的置換矩陣 (4.3.12)；i4：(1,2,3,4,5,6) → (2,1,6,5,4,3) (4.3.11)；跡 (6, 0, 2, 2, 0) ⇒ 0_4↑O = A1 ⊕ E ⊕ T1。")
    d.say("書上筆誤：(4.3.2a) 左邊矩陣右下印 ⟨y|a|6⟩，應為 ⟨6|a|6⟩。")
    d.check("−⟨a⟩ ＝ ⟨H⟩(h = 2k + t, T = t, S = k/2)", A, SO.six_H(2 * k_ + t_, t_, k_ / 2))
    d.check_true("ℐ^{0_4↑O}(g) ＝ 頂點置換 site_perm(g)（24 個）", all(np.allclose(In[g], _r(SO.site_perm(g))) for g in NAMES))
    d.check("i4 的置換 (4.3.11)", i4img, [2, 1, 6, 5, 4, 3])
    d.check("跡 (6, 0, 2, 2, 0)", tr, [6, 0, 2, 2, 0])
    d.check("成分：模組 ＝ numpy 內積 ＝ 誘導特徵標公式", (list(f_mod), list(np.round(f_np, 9))), ([1, 0, 1, 1, 0], list(np.round(f_ind, 9))))
    d.check_true("陪集 ＝ 書 (4.3.9)，且同一陪集送 |1⟩ 到同一頂點",
                 all(set(cos[l]) == set(b) for l, b in SO.COSETS_439_BOOK.items())
                 and all(len({SO.site_of(g) for g in cos[l]}) == 1 for l in cos))
    d.check("[H, ℐ(g)] = 0（24 個，對稱性）", comm, 0.0)

    @d.plot(size=(9, 4.2))
    def _(fig):
        P = np.array(SO.SITES, float)
        ax = fig.add_subplot(1, 2, 1, projection="3d")
        _octa(ax, P)
        for i, j in ((0, 1), (2, 3), (4, 5)):
            ax.plot(*P[[i, j]].T, color=PALETTE[1], lw=1, ls=":")
        ax.scatter(*P.T, s=60, color=PALETTE[3], depthshade=False)
        for i in range(6):
            ax.text(*(1.22 * P[i]), str(i + 1), fontsize=11, ha="center")
        ax.plot([], [], color=PALETTE[0], label="S（相鄰）")
        ax.plot([], [], color=PALETTE[1], ls=":", label="T（對面）")
        ax.legend(loc="upper left", fontsize=8)
        ax.set_box_aspect((1, 1, 1), zoom=1.3)
        ax.set_axis_off()
        ax.set_title("六點模型")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(range(5), tr, color=PALETTE[:5])
        ax2.set_xticks(range(5))
        ax2.set_xticklabels(["$1$", "$r$", "$R^2$", "$R$", "$i$"])
        ax2.set_ylabel("跡 ＝ 不動的頂點數")
        ax2.set_title("$0_4\\uparrow O = A_1\\oplus E\\oplus T_1$")
        ax2.set_ylim(0, 7)


@demo("4.3B", "投影出的本徵向量 (4.3.20)–(4.3.27) 與能階 (4.3.28)", pages="pp. 260–264")
def six_site_levels_projection(d, H=0.0, T=0.0, S=-1.0):
    keys = [k for k in SO.SIX_VECTORS_BOOK if k[1] in SO.MOV4_LABELS[k[0]]]
    vb = {k: _c(SO.SIX_VECTORS_BOOK[k]).ravel() for k in keys}
    vp = {k: _c(SO.six_projected(k[0], SO.MOV4_LABELS[k[0]].index(k[1]))).ravel() for k in keys}
    vc = {k: _c(SO.six_coset_vector(k[0], SO.MOV4_LABELS[k[0]].index(k[1]))).ravel() for k in keys}
    d.value("本徵向量（鏈標記 → 6 維）", vb)
    Hs, Ts, Ss = sp.symbols("H T S")
    lev = SO.SIX_LEVELS
    E = {a: float(lev[a].subs({Hs: H, Ts: T, Ss: S})) for a in lev}
    d.value("能階公式 (4.3.28)", lev)
    d.value("能階（數值）", E)
    Hn = _r(SO.six_H(H, T, S))
    ev = d.value("numpy 本徵值", np.linalg.eigvalsh(Hn))
    want = np.sort([E["A_1"]] + [E["T_1"]] * 3 + [E["E"]] * 2)
    Ts_ = np.linspace(-1, 1, 41)
    scan = d.value("能階對 T 的掃描", {a: np.array([float(lev[a].subs({Hs: H, Ts: t, Ss: S})) for t in Ts_]) for a in lev})
    d.value("T 網格", Ts_)
    vx = _c(SO.SIX_VECTORS_BOOK[("T_1", "x")]).ravel()
    d.say("投影 (4.3.19)：|e^α_j⟩ = P^α_{j,0_4}|1⟩/(N^α)^{1/2}，P^α_{jk} = (ℓ/24)Σ_g 𝒟^α_{jk}(g)* g（T1 用行進波 (4.2.35)）。")
    d.say("(4.3.20)–(4.3.26)：|e^{A1}⟩ = (1,1,1,1,1,1)/√6、|e^E_{0_4}⟩ = (2,2,−1,−1,−1,−1)/2√3、|e^E_{2_4}⟩ = (0,0,1,1,−1,−1)/2、|e^{T1}_{1_4}⟩ = (0,0,−1,1,−i,i)/2。")
    d.say("實的組合 (4.3.27)：|e^{T1}_x⟩ = (|3⟩ − |4⟩)/√2、|e^{T1}_y⟩ = (|5⟩ − |6⟩)/√2、|e^{T1}_z⟩ = (|1⟩ − |2⟩)/√2。")
    d.say(f"能階 (4.3.28)：E^{{A1}} = H + T + 4S、E^{{T1}} = H − T、E^E = H + T − 2S；本例 {E['A_1']:g}、{E['T_1']:g}（三重）、{E['E']:g}（二重）。")
    d.say("E^{A1} + 3E^{T1} + 2E^E = 6H（跡）；T = 0 時 |E^{T1} − E^{A1}| : |E^E − E^{T1}| = 4|S| : 2|S| = 2 : 1（甲烷的 A1T1E 叢，Fig. 4.3.3）。")
    d.check_true("投影（24 項）＝ 陪集和（6 項）＝ 書 (4.3.20)–(4.3.26)",
                 all(np.allclose(vp[k], vb[k]) and np.allclose(vc[k], vb[k]) for k in keys))
    d.check_true("每個投影向量都是 H 的本徵向量（本徵值 ＝ (4.3.28)）",
                 all(np.allclose(Hn @ vb[k], E[k[0]] * vb[k]) for k in keys))
    d.check("numpy 對角化 ＝ 公式（含簡併 1, 3, 2）", ev, want)
    d.check("跡恆等式 E^{A1} + 3E^{T1} + 2E^E − 6H", sp.simplify(lev["A_1"] + 3 * lev["T_1"] + 2 * lev["E"] - 6 * Hs), 0)
    d.check("|e^{T1}_x⟩ = (−|e_{1_4}⟩ + |e_{3_4}⟩)/√2 (4.3.27)", vx, (-vb[("T_1", "1_4")] + vb[("T_1", "3_4")]) / np.sqrt(2))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, a in enumerate(("A_1", "T_1", "E")):
            ax.plot(Ts_, scan[a], color=PALETTE[[0, 3, 2][k]], label=_m(a) + f"（{[1, 3, 2][k]} 重）")
        for t in np.linspace(-1, 1, 9):
            ax.plot([t] * 6, np.linalg.eigvalsh(_r(SO.six_H(H, float(t), S))), "k.", ms=3)
        ax.axvline(T, color="0.5", ls="--", lw=0.8)
        ax.set_xlabel("對面穿隧 T")
        ax.set_ylabel("能量")
        ax.set_title(f"能階（S = {S:g}；點 ＝ numpy）")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        show = [("A_1", "0_4"), ("E", "0_4"), ("E", "2_4"), ("T_1", "0_4")]
        w = 0.2
        for k, key in enumerate(show):
            ax2.bar(np.arange(6) + (k - 1.5) * w, vb[key].real, w, color=PALETTE[[0, 2, 5, 3][k]],
                    label=f"{_m(key[0])} ${key[1]}$")
        ax2.set_xticks(range(6))
        ax2.set_xticklabels([f"|{i + 1}⟩" for i in range(6)])
        ax2.axhline(0, color="k", lw=0.6)
        ax2.set_ylabel("振幅")
        ax2.set_title("投影出的實本徵向量")
        ax2.legend(fontsize=7, ncol=2)


@demo("4.3B", "古典六質點：ω² 公式與 ω = √(−α/m)", pages="pp. 257–260")
def classical_six_mass_modes(d, k=1.0, t=0.5, m=1.0):
    from scipy.linalg import expm
    A = _r(SO.six_accel(k, t)) / m
    lam = d.value("−a/m 的本徵值 ω²（numpy）", np.linalg.eigvalsh(A))
    hs, ts, ss = 2 * k + t, t, k / 2
    Hs, Ts, Ss = sp.symbols("H T S")
    w2 = {a: float(SO.SIX_LEVELS[a].subs({Hs: hs, Ts: ts, Ss: ss})) / m for a in SO.SIX_LEVELS}
    d.value("ω² 公式（h = 2k+t、s = k/2 代入 (4.3.28)）", w2)
    om = d.value("ω", {a: math.sqrt(v) for a, v in w2.items()})
    alpha = d.value("a 的本徵值 α（≤ 0）", np.linalg.eigvalsh(-A * m))
    G = np.block([[np.zeros((6, 6)), np.eye(6)], [-A, np.zeros((6, 6))]])
    ret = {}
    for key, a in ((("A_1", "0_4"), "A_1"), (("E", "0_4"), "E"), (("T_1", "x"), "T_1")):
        v = _r(SO.SIX_VECTORS_BOOK[key]).ravel()
        Tp = 2 * np.pi / om[a]
        s = expm(G * Tp) @ np.concatenate([v, np.zeros(6)])
        ret[a] = float(np.abs(s[:6] - v).max())
    d.value("一個週期後的偏差（矩陣指數）", ret)
    ks = np.linspace(0, 2, 41)
    d.value("t/k 網格", ks)
    d.say("古典版 (4.3.2)：質點在八面體頂點徑向振動，相鄰彈簧 k 與對面耦合 t：−⟨a⟩ 與 ⟨H⟩ 同形，h = 2k + t、s = k/2。")
    d.say(f"代入 (4.3.28)：ω²(A1) = (4k + 2t)/m、ω²(T1) = 2k/m、ω²(E) = (k + 2t)/m；本例 {w2['A_1']:g}、{w2['T_1']:g}、{w2['E']:g}。")
    d.say("對稱投影出的向量 (4.3.20)–(4.3.27) 就是簡正模；一個週期 2π/ω 後回到原處（用矩陣指數 e^{Gt} 驗）。")
    d.say("書上筆誤：(4.3.18) 印 ω = (α/m)^{1/2}；−⟨a⟩ 正定，a 的本徵值 α ≤ 0，應為 ω = (−α/m)^{1/2}。")
    d.check("numpy ω² ＝ 公式（簡併 1, 3, 2）", lam, np.sort([w2["A_1"]] + [w2["T_1"]] * 3 + [w2["E"]] * 2))
    d.check_true("a 的本徵值 ≤ 0 ⇒ ω = (−α/m)^{1/2}", np.all(alpha <= 1e-12))
    d.check("ω = (−α/m)^{1/2} ＝ √(ω²)", np.sqrt(-alpha / m)[::-1], np.sqrt(lam))
    d.check("簡正模一個週期後回到原處（矩陣指數，第二種算法）", max(ret.values()), 0.0, tol=1e-8)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for c, a, f in ((PALETTE[0], "A_1", lambda x: 4 * k + 2 * x * k), (PALETTE[3], "T_1", lambda x: 2 * k + 0 * x),
                        (PALETTE[2], "E", lambda x: k + 2 * x * k)):
            ax.plot(ks, np.sqrt(f(ks) / m), color=c, label=_m(a))
        ax.axvline(t / k, color="0.5", ls="--", lw=0.8)
        for a in ("A_1", "T_1", "E"):
            ax.plot(t / k, om[a], "ko", ms=4)
        ax.set_xlabel("t / k")
        ax.set_ylabel("ω（$\\sqrt{k/m}$ 為單位）")
        ax.set_title("六質點的三個頻率")
        ax.legend()


@demo("4.3C", "Frobenius 互反 (4.3.29) 與 1₄↑O = T1 ⊕ T2", pages="pp. 264–267")
def frobenius_reciprocity_induced(d, keys=("C1", "C2", "C2z", "C3", "C4", "D2", "D2'", "D3", "D4", "T", "C3v", "C4v")):
    res = {k: SO.frobenius(k) for k in keys}
    npairs = sum(len(v) for v in res.values())
    allsame = all(a == b == c for v in res.values() for a, b, c in v.values())
    d.value("Frobenius（由矩陣, 由公式, 相關表）", res)
    d.value("核對的 (子群, irrep) 對數", npairs)
    C4 = SO.SUB["C4"][1]
    chi14 = {h: complex(sp.sympify(x)) for h, x in zip(C4, SO.SUB["C4"][3][1])}
    L = SO.SITE_LEADERS
    mine = {}
    for g in NAMES:
        Mg = np.zeros((6, 6), complex)
        for i, li in enumerate(L):
            for j, lj in enumerate(L):
                x = O.mul(O.inv(li), g, lj)
                if x in chi14:
                    Mg[i, j] = chi14[x]
        mine[g] = Mg
    I14 = SO.six_induced("1_4")
    reps = [C[0] for C in O.classes]
    tr = np.array([np.trace(mine[g]) for g in reps])
    f14 = d.value("1_4↑O 的成分", _freq(tr, _CH_O, _SIZES, 24))
    d.value("ℐ^{1_4↑O}(i4) (4.3.34ₓ)", mine["i4"])
    MOV = {g: _c(SO.irrep("T_1", g, "c4")) for g in NAMES}
    a = SO.MOV4_LABELS["T_1"].index("1_4")
    Pm = sum(3 / 24 * np.conj(MOV[g][a, a]) * mine[g] for g in NAMES)
    Nn = d.value("N^{T1}_{1_4} = ⟨1|P^{T1}_{1_4 1_4}|1⟩", Pm[0, 0].real)
    hom = all(np.allclose(mine[x] @ mine[y], mine[O.mul(x, y)]) for x in NAMES for y in NAMES)
    frC4 = res["C4"] if "C4" in res else SO.frobenius("C4")
    fC4 = np.array([frC4[lab][0] for lab in SO.SUB["C4"][2]], float)
    d.say("Frobenius 互反 (4.3.29)：f^α(D^a↑G) = f^a(𝒟^α↓H)——誘導表示的成分直接讀相關表的一行（0_4 行 ＝ A1, E, T1；1_4 行 ＝ T1, T2）。")
    d.say("誘導矩陣 (4.3.34)：ℐ_{ij}(g) = D^a(l_i⁻¹ g l_j)（若在 H 內）否則 0；1_4 的 ℐ(i4) 元素 ±i (4.3.34ₓ)。")
    d.say("證明骨架：右保鑣為 a 的基本算子 P^α_{ja} 恰有 f^a(𝒟^α↓H) 組，每組一份 𝒟^α，範數 N^α_a = ℓ^α°H/°G ≠ 0 (4.3.35)–(4.3.38)。")
    d.say("例：𝒟^{T1}(P^{1_4}) = diag(1, 0, 0) (4.3.39) ⇒ 𝒯†ℐ^{1_4↑O}𝒯 = 𝒟^{T1} ⊕ 𝒟^{T2} (4.3.40)；N^{T1}_{1_4} = 3·4/24 = 1/2。")
    d.check_true(f"{len(keys)} 個子群、{npairs} 對：誘導矩陣的跡 ＝ 誘導特徵標公式 ＝ 相關表", allsame)
    d.check_true("自寫 (4.3.34) 的 ℐ^{1_4↑O} ＝ 模組 six_induced（24 個）", all(np.allclose(mine[g], _c(I14[g])) for g in NAMES))
    d.check("ℐ^{1_4↑O}(i4) ＝ 書 (4.3.34ₓ)", mine["i4"], _c(SO.SIX_INDUCED_1_4_I4_BOOK))
    d.check_true("自寫的 ℐ 保乘法（576 對）", hom)
    d.check("1_4↑O = T1 ⊕ T2（numpy 特徵標）", f14, [0, 0, 0, 1, 1])
    d.check("N^{T1}_{1_4} = ℓ°H/°G = 1/2 (4.3.38)", Nn, 0.5)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        Mi = mine["i4"]
        ax.imshow(np.angle(np.where(np.abs(Mi) > 0, Mi, np.nan)), cmap="twilight", vmin=-np.pi, vmax=np.pi)
        for (i, j), v in np.ndenumerate(Mi):
            if abs(v) > 1e-12:
                ax.text(j, i, {1j: "i", -1j: "−i", 1: "1", -1: "−1"}.get(complex(np.round(v, 9)), f"{v:.2f}"),
                        ha="center", va="center", fontsize=11)
        ax.set_xticks(range(6))
        ax.set_xticklabels([f"|{l}⟩" for l in range(1, 7)])
        ax.set_yticks(range(6))
        ax.set_yticklabels([f"⟨{l}|" for l in range(1, 7)])
        ax.grid(False)
        ax.set_title("$\\mathcal{I}^{1_4\\uparrow O}(i_4)$（顏色 ＝ 相位）")
        ax2 = fig.add_subplot(1, 2, 2)
        _heat(ax2, fC4, [_m(x) for x in SO.SUB["C4"][2]], [_m(a) for a in SO.O_IRREP_NAMES], fs=10, cmap="Blues", vmax=2)
        ax2.set_title("$f^\\alpha(a\\uparrow O)$ ＝ 相關表 (4.2.42b) 的轉置")


@demo("4.3C", "分解的 P 算子：只用 6 個陪集代表算能階 (4.3.41)–(4.3.46)", pages="pp. 266–268")
def coset_factored_energy(d, irreps=("A_1", "E", "T_1")):
    Hs, Ts, Ss = sp.symbols("H T S")
    Hm = SO.six_H(Hs, Ts, Ss)
    row = list(Hm.row(0))
    L = SO.SITE_LEADERS
    W, mine, full = {}, {}, {}
    for al in irreps:
        a = SO.MOV4_LABELS[al].index("0_4")
        w = [sp.conjugate(SO.irrep(al, l, "c4")[a, a]) for l in L]
        W[al] = [complex(x).real for x in w]
        mine[al] = sp.simplify(sum(row[SO.site_of(l)] * wl for l, wl in zip(L, w)))
        v = SO.six_projected(al, a)
        full[al] = sp.simplify((v.H * Hm * v)[0])
    d.value("權重 𝒟^α_{0_4 0_4}(l)*（l = 1, R1², r1, r2, r1², r2²）", W)
    d.value("陪集和的能階", mine)
    d.value("⟨1|H|l⟩", row)
    ell, oH, oG = 2, 4, 24
    vE = math.sqrt(ell * oH / oG) * np.array(W["E"]) if "E" in W else None
    d.value("|E_{0_4 0_4}⟩ 由 (4.3.44)", vE)
    book = Hs - Ts + 2 * Ss
    d.say("陪集分解 (4.3.41)：g = lh，𝒟^α_{jk}(lh) = D^k(h)𝒟^α_{jk}(l) (4.3.42) ⇒ 24 項只剩 6 個陪集代表（°G/°H = 4 倍省工）。")
    d.say("(4.3.44)：|α_{ja}⟩ = (ℓ°H/°G)^{1/2} Σ_l 𝒟^α_{ja}(l)*|l⟩；(4.3.46)：⟨α_{ja}|H|α_{jb}⟩ = Σ_l ⟨1|H|l⟩𝒟^α_{ab}(l)*——只用 H 的第一列。")
    d.say("例 E：⟨1|H|l⟩ = (H, T, S, S, S, S)、𝒟^E_{0_4 0_4}(l) = (1, 1, −½, −½, −½, −½) ⇒ H + T − 2S；A1：H + T + 4S；T1：H − T。")
    d.say("T2 不含 0_4（T2↓C4 = 1_4 + 3_4 + 2_4）⇒ 範數 0：六點模型裡沒有 T2。")
    d.say("書上筆誤：(4.3.46ₓ) 結果印 H − T + 2S，應為 H + T − 2S（＝ (4.3.28)）。")
    d.check_true("陪集和 ＝ 模組 six_coset_energy ＝ (4.3.28)",
                 all(sp.simplify(mine[a] - SO.six_coset_energy(a)) == 0 and sp.simplify(mine[a] - SO.SIX_LEVELS[a]) == 0 for a in irreps))
    d.check_true("陪集和 ＝ 24 項投影向量的期望值 ⟨v|H|v⟩（第二種算法）", all(sp.simplify(mine[a] - full[a]) == 0 for a in irreps))
    if "E" in irreps:
        d.check_true("書印的 H − T + 2S ≠ H + T − 2S", sp.simplify(book - mine["E"]) != 0)
        d.check("(4.3.44) 的係數向量 ＝ 書 (4.3.21)", vE, _r(SO.SIX_VECTORS_BOOK[("E", "0_4")]).ravel())
    d.check_true("T2 不含 0_4", "0_4" not in SO.MOV4_LABELS["T_2"])

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        wd = 0.8 / len(irreps)
        for k, al in enumerate(irreps):
            ax.bar(np.arange(6) + (k - (len(irreps) - 1) / 2) * wd, W[al], wd, color=PALETTE[[0, 2, 3, 4][k % 4]],
                   label=f"{_m(al)}：${sp.latex(mine[al])}$")
        ax.set_xticks(range(6))
        labs = [f"{_m(O.tex[l])}\n$\\langle1|H|l\\rangle={sp.latex(row[SO.site_of(l)])}$" for l in L]
        ax.set_xticklabels(labs, fontsize=8)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylabel("$\\mathcal{D}^\\alpha_{0_4 0_4}(l)^*$")
        ax.set_title("能階 ＝ Σ_l（第一列）×（權重）")
        ax.legend(fontsize=8)


@demo("4.3D", "自發對稱破缺：S, T → 0 的六重簡併與誘導表示", pages="pp. 268–271")
def spontaneous_breaking_induced(d, H=0.0, T0=0.0, S0=-1.0):
    fr = SO.frobenius("C4v")
    labs = SO.SUB["C4v"][2]
    nm = SO.OH_IRREP_NAMES
    up = {a: [nm[i] for i, n in enumerate(fr[a][0]) for _ in range(n)] for a in ("A'", "E")}
    d.value("A'↑O_h、E(C4v)↑O_h", up)
    C4v = SO.SUB["C4v"][1]
    X = _sub_chars("C4v")
    fnp = {a: _freq(_induced_char_np(OH, C4v, dict(zip(C4v, X[labs.index(a)]))), _CH_OH, _OHSIZES, 48) for a in ("A'", "E")}
    d6 = d.value("D6 的誘導 (4.3.49)–(4.3.51)", SO.d6_induced_examples())
    d6n = SN.D6_IRREP_NAMES
    d6dim = [row[0] for row in SN.D6_CHARS_BOOK]
    reg = np.array([24, 0, 0, 0, 0])
    freg = d.value("正則表示 0_1↑O 的成分", _freq(reg, _CH_O, _SIZES, 24))
    lam = np.linspace(0, 1, 26)
    lv = d.value("能階對 λ（S = λS0、T = λT0）", np.array([SO.six_numeric(H, l * T0, l * S0) for l in lam]))
    d.value("λ 網格", lam)
    d.say("S, T → 0：六個谷互不穿隧，六重簡併——對稱自發地「破」成局部的 C4（或 C4v）；穿隧打開後才分成 A1 + T1 + E。")
    d.say("O_h 版 (4.3.47)：D^{A'}(C4v)↑O_h = A1g ⊕ E_g ⊕ T1u；(4.3.48)：D^E(C4v)↑O_h = T1g ⊕ T2g ⊕ T1u ⊕ T2u（相關表 (4.2.46c) 的兩行）。")
    d.say("D6（第 3 章）(4.3.49)–(4.3.51)：0_2↑D6 = A1 + E1 + E2 + B1、1_2↑D6 = A2 + B2 + E1 + E2、0_6↑D6 = A1 + A2、3_6↑D6 = B1 + B2。")
    d.say("H = {1} 時誘導 ＝ 正則表示：0_1↑O = A1 + A2 + 2E + 3T1 + 3T2（f^α = ℓ^α，1 + 1 + 4 + 9 + 9 = 24）。")
    d.check("A'↑O_h = A1g + E_g + T1u (4.3.47)", sorted(up["A'"]), sorted(["A_{1g}", "E_g", "T_{1u}"]))
    d.check("E↑O_h = T1g + T2g + T1u + T2u (4.3.48)", sorted(up["E"]), sorted(["T_{1g}", "T_{2g}", "T_{1u}", "T_{2u}"]))
    d.check_true("自寫誘導特徵標 (O_h，48 項) ＝ 模組 frobenius", all(np.allclose(fnp[a], np.array(fr[a][0], float)) for a in fnp))
    d.check("D6：0_2↑ = A1 + E1 + E2 + B1", sorted(d6n[i] for i, n in enumerate(d6["0_2"]) if n), sorted(["A_1", "E_1", "E_2", "B_1"]))
    d.check("D6：維度 Σ f ℓ = °D6/°H（0_2: 6、0_6: 2、3_6: 2）",
            [int(np.dot(d6[k], d6dim)) for k in ("0_2", "0_6", "3_6")], [6, 2, 2])
    d.check("正則表示：f^α = ℓ^α（numpy）＝ 模組", freg, d6["regular_O"])
    d.check("λ = 0：六個能階全等於 H", lv[0], np.full(6, H))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for j in range(6):
            ax.plot(lam, lv[:, j], color=PALETTE[0 if j == 0 else (3 if j < 4 else 2)], lw=1.5)
        ax.text(1.01, lv[-1, 0], "$A_1$", va="center")
        ax.text(1.01, lv[-1, 2], "$T_1$", va="center")
        ax.text(1.01, lv[-1, 5], "$E$", va="center")
        ax.text(0.02, H + 0.25, "六重簡併", fontsize=9)
        ax.set_xlim(0, 1.12)
        ax.set_xlabel("穿隧強度 λ（S = λS0、T = λT0）")
        ax.set_ylabel("能量")
        ax.set_title(f"$0_4\\uparrow O$：λ → 0 併成六重（S0 = {S0:g}、T0 = {T0:g}）")


@demo("4.3E", "電四極場 D4h：(4.3.56)、一階斜率、迴避交叉（Fig. 4.3.5）", pages="pp. 271–276")
def quadrupole_field_d4h(d, H=0.0, S=-1.0, Qmax=8.0, n=41, Qtest=1.3):
    from scipy.optimize import minimize_scalar
    B = _r(SO.VQ_BASIS)
    red = _r(SO.vq_reduced(Qtest, H, S))
    full = _r(SO.vq_matrix(Qtest, H, S))
    Qs = np.linspace(-Qmax, Qmax, n)
    sc = d.value("Fig. 4.3.5 掃描", SO.vq_scan(Qs, H, S))
    ev = np.array([np.linalg.eigvalsh(_r(SO.vq_matrix(float(q), H, S))) for q in Qs])
    mine = np.sort(np.array([sc["A1g-"], sc["Eu"], sc["Eu"], sc["A2u"], sc["A1g+"], sc["B1g"]]).T, axis=1)

    def gap(q):
        return float(np.diff(np.linalg.eigvalsh(_r(SO.vq_reduced(float(q), H, S))[3:5, 3:5]))[0])
    opt = minimize_scalar(gap, bounds=(-Qmax, Qmax), method="bounded", options={"xatol": 1e-9})
    Qm, gm = SO.vq_avoided(S)
    d.value("迴避交叉（Q*, 最小間距）", (float(opt.x), opt.fun))
    h = 1e-5
    blk = lambda q: np.linalg.eigvalsh(_r(SO.vq_reduced(float(q), H, S))[3:5, 3:5])  # noqa: E731
    sl = (blk(h) - blk(-h)) / (2 * h)
    slopes = d.value("一階斜率（數值；A1g, E_g[A1g], A2u）", {"A_{1g}": sl[0], "E_g[A_{1g}]": sl[1],
                                                   "A_{2u}": (_r(SO.vq_reduced(h, H, S))[2, 2] - _r(SO.vq_reduced(-h, H, S))[2, 2]) / (2 * h)})
    U = _r(SO.VQ_HIGHQ)
    Q_, H_, S_ = sp.symbols("Q H S")
    blk_sym = SO.vq_reduced(Q_, H_, S_)[3:5, 3:5]
    a1, e0 = _r(SO.SIX_VECTORS_BOOK[("A_1", "0_4")]).ravel(), _r(SO.SIX_VECTORS_BOOK[("E", "0_4")]).ravel()
    polar = d.value("極區態 (4.3.58)", U[0, 0] * a1 + U[0, 1] * e0)
    equat = d.value("赤道態 (4.3.59)", U[1, 0] * a1 + U[1, 1] * e0)
    corr = _r(SO.correlation("D4h"))
    nm, sub = SO.OH_IRREP_NAMES, SO.SUB["D4h"][2]
    d.value("相關 (4.3.53)", {a: [sub[i] for i in range(len(sub)) if corr[nm.index(a), i]] for a in ("A_{1g}", "T_{1u}", "E_g")})
    d.say("沿 z 的電四極場只抬高 |1⟩、|2⟩：⟨H + V_Q⟩ = ⟨H⟩ + diag(Q, Q, 0, 0, 0, 0) (4.3.52)，T = 0；對稱降為 D4h。")
    d.say("相關 (4.3.53)：A1g → A1g、T1u → A2u ⊕ E_u、E_g → A1g ⊕ B1g；對稱基底下 (4.3.56) 只剩一個 2×2（兩個 A1g）。")
    d.say("一階斜率：A2u 1、A1g 1/3、E_g[A1g] 2/3、E_u 與 B1g 0；兩條 A1g 在 Q = 2S 迴避交叉，最小間距 4√2|S| (4.3.60)。")
    d.say("高 |Q|：極區態 (1,1,0,0,0,0)/√2 與赤道態 (0,0,1,1,1,1)/2 (4.3.58)–(4.3.59)，在其中矩陣 ((H+Q, S√8), (S√8, H+2S)) (4.3.60)。")
    d.say("書上筆誤：(4.3.53b) 左邊印 𝒟^{T1g} 應 𝒟^{T1u}；p. 276 的 |[E_g]⟩ 應為 |[E_u]⟩。")
    d.check("對稱基底 Bᵀ(H+V_Q)B ＝ (4.3.56)（數值 Q）", B.T @ full @ B, red)
    d.check("掃描 ＝ 6×6 numpy 對角化（每個 Q）", mine, ev)
    d.check("迴避交叉 Q* = 2S（數值極小化 vs 模組）", float(opt.x), float(Qm), tol=1e-5)
    d.check("最小間距 4√2|S|", opt.fun, float(gm), tol=1e-7)
    d.check("一階斜率 ＝ VQ_SLOPES", [slopes["A_{1g}"], slopes["E_g[A_{1g}]"], slopes["A_{2u}"]],
            [float(SO.VQ_SLOPES["A_{1g}"]), float(SO.VQ_SLOPES["E_g[A_{1g}]"]), float(SO.VQ_SLOPES["A_{2u}"])], tol=1e-6)
    d.check("高 Q 基底的 2×2 ＝ (4.3.60)", sp.simplify(SO.VQ_HIGHQ * blk_sym * SO.VQ_HIGHQ.T - SO.VQ_460_BOOK.subs({sp.Symbol("Q"): Q_})), sp.zeros(2))
    d.check("極區 (1,1,0,0,0,0)/√2、赤道 (0,0,1,1,1,1)/2", (polar, equat),
            (np.array([1, 1, 0, 0, 0, 0]) / np.sqrt(2), np.array([0, 0, 1, 1, 1, 1]) / 2))

    @d.plot(size=(7, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        cmap = {"A1g-": (PALETTE[0], "$A_{1g}$"), "A1g+": (PALETTE[0], None), "Eu": (PALETTE[3], "$E_u$（二重）"),
                "A2u": (PALETTE[1], "$A_{2u}$"), "B1g": (PALETTE[2], "$B_{1g}$")}
        for key, (c, lab) in cmap.items():
            ax.plot(sc["Q"], sc[key], color=c, label=lab)
        ax.annotate("", xy=(float(opt.x), max(blk(opt.x))), xytext=(float(opt.x), min(blk(opt.x))),
                    arrowprops=dict(arrowstyle="<->", color="k"))
        ax.text(float(opt.x) + 0.2, np.mean(blk(opt.x)), f"{opt.fun:.4f}", fontsize=9)
        ax.set_xlabel("四極場 Q")
        ax.set_ylabel("能量")
        ax.set_title(f"Fig. 4.3.5（H = {H:g}、S = {S:g}）")
        ax.legend(fontsize=8)


@demo("4.3E", "電偶極場 C4v：只有二階 Stark（Fig. 4.3.7）", pages="pp. 276–281")
def dipole_field_c4v_stark(d, H=0.0, S=-1.0, Dmax=8.0, n=41, Dtest=1.7):
    B = _r(SO.VD_BASIS)
    red = _r(SO.vd_reduced(Dtest, H, S))
    full = _r(SO.vd_matrix(Dtest, H, S))
    Ds = np.linspace(-Dmax, Dmax, n)
    sc = d.value("Fig. 4.3.7 掃描", SO.vd_scan(Ds, H, S))
    blk = lambda D: np.linalg.eigvalsh(_r(SO.vd_reduced(float(D), H, S))[2:5, 2:5])  # noqa: E731
    h = 1e-3
    c2 = (blk(h) - 2 * blk(0.0) + blk(-h)) / (2 * h * h)
    Ss = sp.Symbol("S")
    want2 = {k: float(v.subs(Ss, S)) for k, v in SO.VD_SECOND_ORDER.items()}
    # 依未微擾能量排序：H+4S（A1g）、H（T1u）、H−2S（E_g）
    order = sorted([("A_{1g}", H + 4 * S), ("T_{1u}", H), ("E_g", H - 2 * S)], key=lambda x: x[1])
    d.value("二階係數（數值有限差分）", dict(zip([o[0] for o in order], c2)))
    d.value("二階係數（公式）", want2)
    last = np.linalg.eigvalsh(_r(SO.vd_matrix(Dmax, H, S)))
    d.value(f"D = {Dmax:g} 的六個能階", last)
    a1 = B[:, 3]
    tb = _r(SO.VD_T1U_BOOK).ravel()
    D_, H_, S_ = sp.symbols("D H S")
    rot = sp.simplify(SO.VD_469 * SO.vd_reduced(D_, H_, S_)[2:5, 2:5] * SO.VD_469.T - SO.VD_469_RESULT)
    k1 = B[:, 2] / np.sqrt(2) + B[:, 3] / np.sqrt(6) + B[:, 4] / np.sqrt(3)
    k2 = -B[:, 2] / np.sqrt(2) + B[:, 3] / np.sqrt(6) + B[:, 4] / np.sqrt(3)
    d.value("|1⟩、|2⟩ 由 (4.3.70)–(4.3.71)", (k1, k2))
    d.say("沿 z 的均勻電場：|1⟩ 降 D、|2⟩ 升 D (4.3.61)；O_h↓C4v：A1g → A'、T1u → A' ⊕ E、E_g → A' ⊕ B' (4.3.62)。")
    d.say("三個 [A'] 態 (4.3.63)：A1g (1,1,1,1,1,1)/√6、E_g (2,2,−1,−1,−1,−1)/√12、T1u (1,−1,0,0,0,0)/√2；(4.3.66) 的 3×3 對角是 H、H + 4S、H − 2S。")
    d.say("IV_DI = −V_D (4.3.67)：同宇稱之間的矩陣元為 0 ⇒ 沒有一階 Stark；二階係數 A1g D²/12S、T1u D²/4S、E_g −D²/3S（和為 0）。")
    d.say(f"高 D (4.3.69)：場把 |1⟩、|2⟩ 和赤道環分開；D = {Dmax:g} 時 [A'] 三根 {sc[chr(65) + chr(39) + '1'][-1]:.4f}、"
          f"{sc[chr(65) + chr(39) + '2'][-1]:.4f}、{sc[chr(65) + chr(39) + '3'][-1]:.4f}（E 與 B' 不動）。")
    d.say("書上筆誤：(4.3.63) T1u 印 (1/√2, 1/√2, 0, …)（與 A1g 不正交）；(4.3.66) A1g 對角印 H − 4S；p. 279「−2D/√3」應 −√2D/√3；(4.3.71) 第一個係數漏負號。")
    d.check("對稱基底 Bᵀ(H+V_D)B ＝ (4.3.66)（數值 D）", B.T @ full @ B, red)
    d.check_true("照印的 T1u 向量與 A1g 不正交、更正的正交", abs(tb @ a1) > 0.1 and abs(B[:, 2] @ a1) < 1e-12)
    d.check("二階係數：有限差分 ＝ VD_SECOND_ORDER（第二種算法）", c2, [want2[o[0]] for o in order], tol=1e-5)
    d.check("二階係數和 = 0", sum(want2.values()), 0.0)
    d.check(f"D = {Dmax:g}：掃描 ＝ 6×6 numpy", sorted([sc[k][-1] for k in ("A'1", "A'2", "A'3", "E", "B'")] + [sc["E"][-1]]), last)
    d.check("(4.3.69) 旋轉後的 3×3", rot, sp.zeros(3))
    d.check("(4.3.70)–(4.3.71)：|1⟩ = e1、|2⟩ = e2（第一個係數 −1/√2）", (k1, k2), (np.eye(6)[0], np.eye(6)[1]))

    @d.plot(size=(7, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        for k, (key, lab) in enumerate((("A'1", "$A'$"), ("A'2", None), ("A'3", None), ("E", "$E$（二重）"), ("B'", "$B'$"))):
            c = PALETTE[0] if key.startswith("A") else (PALETTE[3] if key == "E" else PALETTE[2])
            ax.plot(sc["D"], sc[key], color=c, label=lab)
        dd = np.linspace(-3, 3, 50)
        for o, c0 in zip(order, (H + 4 * S, H, H - 2 * S)):
            ax.plot(dd, c0 + want2[o[0]] * dd ** 2, "k:", lw=0.8)
        ax.plot([], [], "k:", lw=0.8, label="二階近似")
        ax.set_xlabel("偶極場 D")
        ax.set_ylabel("能量")
        ax.set_title(f"Fig. 4.3.7（H = {H:g}、S = {S:g}）")
        ax.legend(fontsize=8)


@demo("4.3E", "磁場 C4 的 Zeeman 分裂與 (111) 電場 C3v", pages="pp. 281–285")
def magnetic_c4_and_field_111(d, beta=0.3, dfield=2.0, H=0.0, S=-1.0, Sp=-0.5):
    lv = d.value(f"磁場 β = {beta:g} 的能階", SO.vb_levels(beta, H, S))
    ev = np.linalg.eigvalsh(SO.vb_matrix(beta, H, S))
    want = [H + 2 * S * math.sin(beta), H - 2 * S * math.sin(beta), H - 2 * S * math.cos(beta)]
    h = 1e-6
    slope = (SO.vb_levels(h, H, S)["1_4"] - SO.vb_levels(-h, H, S)["1_4"]) / (2 * h)
    d.value("1_4 的一階斜率", slope)
    l111 = d.value(f"(111) 場 d = {dfield:g} 的能階", SO.v111_levels(dfield, H, S))
    e111 = np.linalg.eigvalsh(_r(SO.v111_matrix(dfield, H, S)))
    rA = H + 2 * S + np.array([-1, 1]) * math.sqrt(4 * S * S + dfield ** 2)
    rE = H - S + np.array([-1, 1]) * math.sqrt(S * S + dfield ** 2)
    d.value("A' 的兩根（2×2 閉式）", rA)
    d.value("E 的兩根（各二重）", rE)
    tun, Mt = SO.v111_tunnel(Sp, S, H)
    tunf = d.value("D3d 穿隧能階（S' 不同）", {k: float(v) for k, v in tun.items()})
    et = np.linalg.eigvalsh(_r(Mt))
    bs = np.linspace(0, 1.5, 31)
    vb = d.value("磁場掃描（β, 6 個能階）", np.array([np.linalg.eigvalsh(SO.vb_matrix(float(b), H, S)) for b in bs]))
    ds = np.linspace(0, 4, 41)
    v1 = d.value("(111) 場掃描（d, 6 個能階）", np.array([np.linalg.eigvalsh(_r(SO.v111_matrix(float(x), H, S))) for x in ds]))
    d.say("磁場 C4 (4.3.73)：A1 → 0_4、T1 → 0_4 ⊕ 1_4 ⊕ 3_4、E → 0_4 ⊕ 2_4；書上沒有模型，本系列讓赤道四谷的穿隧帶 Peierls 相位 e^{iβ}。")
    d.say(f"1_4：H + 2S sin β、3_4：H − 2S sin β、2_4：H − 2S cos β；一階只有 T1 分裂（斜率 ±2S，Zeeman）；β = {beta:g}：{lv['1_4']:.4f}、{lv['3_4']:.4f}、{lv['2_4']:.4f}。")
    d.say("(111) 電場 (4.3.74)：+z、+x、+y 降 d；O_h↓C3v：A1g → A'、T1u → A' + E、E_g → E (4.3.75)。")
    d.say(f"兩個 2×2 (4.3.80)、(4.3.82)：((H+4S, −d), (−d, H)) 與 ((H−2S, −d), (−d, H))（兩份）；d = {dfield:g}：A' {rA[0]:.4f}、{rA[1]:.4f}，E {rE[0]:.4f}、{rE[1]:.4f}。")
    d.say("D3d 穿隧 (4.3.87)–(4.3.88)：同側 S、順場—逆場 S'：A1g = H+2S+2S'、A2u = H+2S−2S'、E_g = H−S−S'、E_u = H−S+S'。書上筆誤：(4.3.73) 的 0_4 印成字母 O_4；(4.3.75)「O⊃C3v」應 O_h⊃C3v。")
    d.check("磁場：模組公式 ＝ 6×6 Hermitian 對角化", np.sort(list(lv.values())), ev)
    d.check("1_4、3_4、2_4 ＝ H ± 2S sin β、H − 2S cos β", [lv["1_4"], lv["3_4"], lv["2_4"]], want)
    d.check("一階 Zeeman 斜率 = 2S", slope, 2 * S, tol=1e-6)
    d.check("(111)：模組 ＝ 6×6 numpy", np.sort([e for e, _ in l111]), e111)
    d.check("(111)：2×2 閉式 ＝ 6×6 numpy（第二種算法）", np.sort(np.concatenate([rA, rE, rE])), e111)
    d.check("D3d 穿隧公式 ＝ 數值對角化", np.sort([tunf["A_{1g}"], tunf["A_{2u}"]] + [tunf["E_g"]] * 2 + [tunf["E_u"]] * 2), et)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for j in range(6):
            ax.plot(bs, vb[:, j], color=PALETTE[j], lw=1.3)
        ax.axvline(beta, color="0.5", ls="--", lw=0.8)
        ax.set_xlabel("Peierls 相位 β")
        ax.set_ylabel("能量")
        ax.set_title("磁場 $C_4$：簡併全拆開")
        ax2 = fig.add_subplot(1, 2, 2)
        for j in range(6):
            ax2.plot(ds, v1[:, j], color=[PALETTE[0], PALETTE[3], PALETTE[3], PALETTE[0], PALETTE[3], PALETTE[3]][j], lw=1.3)
        ax2.plot([], [], color=PALETTE[0], label="$A'$")
        ax2.plot([], [], color=PALETTE[3], label="$E$（二重）")
        ax2.axvline(dfield, color="0.5", ls="--", lw=0.8)
        ax2.set_xlabel("(111) 場 d")
        ax2.set_title("(111) 電場 $C_{3v}$")
        ax2.legend(fontsize=8)


# ================================================================ §4.4 六氟化物 XF6
def _xf6_atoms(v, bond=1.0):
    """21 維位移 → (7 個原子位置, 7 個位移向量)；原子 0–5 ＝ SITES 上的 F、6 ＝ X。"""
    pos = np.vstack([np.array(SO.SITES, float) * bond, np.zeros(3)])
    disp = np.zeros((7, 3))
    for n, (_, atom, vec) in enumerate(SO.XF6_COORDS_LIST):
        disp[atom] += v[n] * np.array(vec, float)
    return pos, disp


@demo("4.4A", "XF6 的投影分析：A、B、C 軌道的誘導表示與 T1u 座標", pages="pp. 286–292")
def xf6_projection_analysis(d, m=19, M=32, show=("T_{1u}", 0, 0, "B")):
    G = {g: SO.xf6_rep(g) for g in OH.names}
    hom = all(np.allclose(G[a] @ G[b], G[OH.mul(a, b)]) for a in OH.names for b in OH.names)
    reps = [C[0] for C in OH.classes]
    blocks = {"A": slice(0, 6), "B": slice(6, 18), "C": slice(18, 21), "all": slice(0, 21)}
    tr = d.value("每個軌道的跡（10 個類）", {k: np.array([np.trace(G[g][s, s]) for g in reps]) for k, s in blocks.items()})
    fr = d.value("成分（列 O_h irrep）", {k: _freq(tr[k], _CH_OH, _OHSIZES, 48) for k in blocks})
    cls = SO.xf6_classify()
    dims = _CH_OH[:, 0].real
    ranks = {a: int(np.linalg.matrix_rank(SO.xf6_isotypic(a), tol=1e-8)) for a in SO.OH_IRREP_NAMES}
    d.value("等型投影的秩", ranks)
    al, j, k, orb = show
    v = d.value(f"P^{al}_{{{j}{k}}}|{orb}⟩", SO.xf6_projected(al, j, k, orb))
    c, cp, t = SO.xf6_c_vectors(m, M)
    mass = np.array([M if atom == 6 else m for _, atom, _ in SO.XF6_COORDS_LIST], float)
    dirs = np.array([vec for _, _, vec in SO.XF6_COORDS_LIST], float)
    mom = d.value("動量 Σ m x（|c⟩, |c'⟩, |t⟩）", [dirs.T @ (mass * x) for x in (c, cp, t)])
    d.value("|c⟩、|c'⟩、|t⟩", (c, cp, t))
    d.value("21 個座標名", SO.XF6_NAMES)
    d.say("XF6（Fig. 4.4.1）：中心 X（質量 M）、六個 F（m）；21 個座標分三個軌道：A 徑向 6、B 切向 12、C 中心 3，每個用陪集代表命名。")
    d.say("A：|A⟩ = P^{0_4}|A⟩，A'(C4v)↑O_h = A1g ⊕ E_g ⊕ T1u；B：|B⟩ = P^E_1|B⟩、P^E_1 = ¼(1 − R3² − IR1² + IR2²) ⇒ E↑O_h = T1g ⊕ T2g ⊕ T1u ⊕ T2u；C：T1u (4.4.3)–(4.4.9)。")
    d.say("21 = A1g + E_g + T1g + T2g + T2u + 3T1u（1 + 2 + 3 + 3 + 3 + 9）；扣掉平移 T1u 與轉動 T1g 剩 15 個真振動。")
    d.say("投影 (4.4.13)：|e^{T1u}_{11}B⟩ = (|B⟩ + |R1B⟩ + |R1³B⟩ − |R2²B⟩)/2——四個赤道 F 一起沿 x 平移。")
    d.say("T1u 的三種原始運動 (4.4.18)–(4.4.20)：|c⟩（軸向 F 1、赤道 −½）、|c'⟩（F 全 M、中心 −6m）、|t⟩（平移）；前兩個動量為 0。書上筆誤：(4.4.12b) 多一個 N^{T1g}_2。")
    d.check_true("xf6_rep 保乘法（48×48 對）", hom)
    d.check_true("跡算出的成分 ＝ 模組 xf6_classify（A、B、C、全部）", all(np.allclose(fr[k], cls[k]) for k in blocks))
    d.check_true("等型投影的秩 ＝ f^α ℓ^α（第二種算法）", all(ranks[a] == int(round(cls["all"][i] * dims[i])) for i, a in enumerate(SO.OH_IRREP_NAMES)))
    if show == ("T_{1u}", 0, 0, "B"):
        idx = [SO.XF6_NAMES.index(x) for x in ("B", "R1B", "R1^3B", "R2^2B")]
        d.check("(4.4.13)：|B⟩、|R1B⟩、|R1³B⟩、|R2²B⟩ 的係數 ½, ½, ½, −½", v[idx], [0.5, 0.5, 0.5, -0.5])
    d.check("|c⟩、|c'⟩ 動量為 0；|t⟩ 動量 (6m + M)x̂", np.array(mom), np.array([[0, 0, 0], [0, 0, 0], [6 * m + M, 0, 0]], float))
    d.check("15 個真振動", int(sum(cls["all"][i] * dims[i] for i in range(10))) - 6, 15)

    @d.plot(size=(9.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        x = np.arange(10)
        bottom = np.zeros(10)
        for kk, (orbk, col) in enumerate((("A", PALETTE[0]), ("B", PALETTE[1]), ("C", PALETTE[2]))):
            hgt = np.array(cls[orbk]) * dims
            ax.bar(x, hgt, bottom=bottom, color=col, label=f"{orbk} 軌道")
            bottom += hgt
        ax.set_xticks(x)
        ax.set_xticklabels([_m(a) for a in SO.OH_IRREP_NAMES], fontsize=8, rotation=45)
        ax.set_ylabel("f × ℓ（佔的座標數）")
        ax.set_title("21 = 6 + 12 + 3")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2, projection="3d")
        pos, disp = _xf6_atoms(v)
        _octa(ax2, pos[:6], color="0.7", lw=0.7)
        ax2.scatter(*pos[:6].T, s=50, color=PALETTE[2], depthshade=False)
        ax2.scatter(*pos[6], s=90, color=PALETTE[3], depthshade=False)
        ax2.quiver(*pos.T, *(0.9 * disp).T, color=PALETTE[1], lw=2)
        ax2.set_box_aspect((1, 1, 1), zoom=1.3)
        ax2.set_axis_off()
        ax2.set_title(f"${al}$ 模（{orb} 軌道投影）")


@demo("4.4B", "XF6 的頻率：三列力常數、公式與 UF6 擬合（Fig. 4.4.5–4.4.6）", pages="pp. 292–299")
def xf6_frequencies_and_fit(d, k=0.18, j=1.0, b=0.2, m=19, M=32, uf6=(19, 240, 624, 667)):
    from scipy.optimize import brentq
    Fg = SO.xf6_force(k, j, b)
    Fr = SO.xf6_force_from_rows(k, j, b)
    Fb = SO.xf6_force_from_rows(k, j, b, book=True)
    t = SO.xf6_translation(0)
    d.value("(4.4.22) 的三列", SO.xf6_rows(k, j, b))
    w2 = d.value("21 個 ω²（numpy）", SO.xf6_numeric(k, j, b, m, M))
    f = d.value("ω² 公式", SO.xf6_formulas(k, j, b, m, M))
    want = np.sort(np.concatenate([np.zeros(6)] + [np.full(SO.XF6_DEG[a], f[a]) for a in SO.XF6_DEG]))
    cs = d.value("陪集和 (4.4.23)–(4.4.29)", SO.xf6_coset_omega2(k, j, b, m))
    mu, Mu, nu_t, nu_a = uf6
    kj_fit = brentq(lambda x: math.sqrt(SO.xf6_formulas(x, 1.0, 0.0, mu, Mu)["T_{1u}+"] / SO.xf6_formulas(x, 1.0, 0.0, mu, Mu)["A_{1g}"]) - nu_t / nu_a, 0.0, 1.0)
    fit = d.value("UF6 擬合", SO.uf6_fit(mu, Mu))
    scU = d.value("UF6 曲線（ω/√(j/m)）", SO.xf6_scan(None, mu, Mu, 0.0))
    scS = d.value("SF6 曲線", SO.xf6_scan(None, m, M, b))
    d.value("SF6 預測（A1g = 775 定尺度）", SO.sf6_predict(k, b, m, M)["pred"])
    d.say("441 個力常數只要寫三列（21 + 15 + 3 = 39，(4.4.22)）：其餘由 O_h 對稱補齊，與彈簧幾何（F–F k、X–F j、彎曲 b）算的完全相同。")
    d.say("一列一個頻率 (4.4.23)–(4.4.26)：(ω^{T2u})² = (k+b)/m、(ω^{T2g})² = 2(k+b)/m、(ω^{A1g})² = (j+4k)/m、(ω^{Eg})² = (j+k)/m；ω(T2g)/ω(T2u) = √2。")
    d.say("UF6（m = 19、M = 240、b = 0）：k = 0 時 A1g = E_g = 1、T1u+ = 1.0763（以 √(j/m) 為單位）；由 624/667 定出 k/j = 0.1958。")
    d.say("書上筆誤：(4.4.22) 印 ⟨B|F|C1⟩ = −b/2、⟨C1|F|C1⟩ = 2(j+b)，應為 −b 與 2j + 4b：照印的讓整個分子平移也有回復力。")
    d.check("三列 ＋ 對稱 ＝ 彈簧幾何的 21×21", Fr, Fg)
    d.check("正確的 F 讓平移沒有力", Fr @ t, np.zeros(21))
    d.check_true("照印的 F 讓平移有力", np.abs(Fb @ t).max() > 1e-3)
    d.check("21 個 ω²：numpy ＝ 公式（含 6 個 0 與簡併）", w2, want, tol=1e-9)
    d.check("陪集和 ＝ 公式（A1g、Eg、T2g、T2u）", [cs[a] for a in ("A_{1g}", "E_g", "T_{2g}", "T_{2u}")],
            [f[a] for a in ("A_{1g}", "E_g", "T_{2g}", "T_{2u}")])
    d.check("ω(T2g)/ω(T2u) = √2", math.sqrt(f["T_{2g}"] / f["T_{2u}"]), math.sqrt(2))
    d.check("UF6 k/j：brentq 自解 ＝ 模組 uf6_fit", kj_fit, fit["kj"], tol=1e-8)
    d.check("UF6 k = 0：A1g、Eg、T1u+", [scU["A_{1g}"][0], scU["E_g"][0], round(scU["T_{1u}+"][0], 4)], [1.0, 1.0, 1.0763])

    @d.plot(size=(9.5, 4))
    def _(fig):
        for n, (sc, title, kv) in enumerate(((scU, f"UF6（M = {Mu}、b = 0）", fit["kj"]), (scS, f"SF6（M = {M}、b = {b:g}）", k))):
            ax = fig.add_subplot(1, 2, n + 1)
            for q, a in enumerate(SO.XF6_DEG):
                ax.plot(sc["kj"], sc[a], color=PALETTE[q], label=_m(a))
            ax.axvline(kv, color="0.4", ls="--", lw=0.8)
            ax.set_xlabel("k / j")
            ax.set_ylabel("ω（$\\sqrt{j/m}$ 為單位）")
            ax.set_title(title)
            if n == 0:
                ax.legend(fontsize=7, ncol=2)


@demo("4.4B", "T1u 的 2×2 與 ³²S/³⁴S 同位素位移 (4.4.33)–(4.4.39)", pages="pp. 295–301")
def xf6_t1u_isotope_shift(d, k=0.18, j=1.0, b=0.2, m=19, M1=32, M2=34):
    A = d.value("(4.4.33) 的 2×2", np.array(SO.xf6_t1u_matrix(k, j, b, m, M1), float))
    Ab = np.array(SO.xf6_t1u_matrix(k, j, b, m, M1, book=True), float)
    red = SO.xf6_t1u_reduced(k, j, b, m, M1)[2]
    sec = d.value("S、P、λ±", SO.xf6_secular(k, j, b, m, M1))
    lam = np.sort(np.linalg.eigvals(A).real)[::-1]
    iso = d.value("同位素比 ω±(M1)/ω±(M2)", SO.xf6_isotope(k, j, b, m, M1, M2))

    def t1u_full(Mx):
        w = SO.xf6_numeric(k, j, b, m, Mx)
        s = SO.xf6_secular(k, j, b, m, Mx)
        return np.array([w[np.argmin(np.abs(w - s[key]))] for key in ("lp", "lm")])
    r_full = np.sqrt(t1u_full(M1) / t1u_full(M2))
    vec = d.value("本徵向量與位移 (4.4.39)", SO.xf6_t1u_vectors(k, j, b, m, M1))
    exp = {s: a / bb for s, (a, bb) in SO.SF6_ISO_EXP.items()}
    d.value("實驗比 965/948、615/612", exp)
    Ms = np.linspace(20, 80, 61)
    curve = d.value("ω± 對中心質量 M（√(j/m) 為單位）", np.array([[math.sqrt(SO.xf6_secular(k, j, b, m, x)[key] * m) for key in ("lp", "lm")] for x in Ms]))
    d.value("M 網格", Ms)
    d.say("T1u 出現三次（|c⟩、|c'⟩、平移），扣掉平移剩一個 2×2 (4.4.33)：((9k+2j+b)/3m, 2(j−b)(M+6m)/3m; (j−b)/3mM, (j+2b)(M+6m)/3mM)。")
    d.say("久期方程 (4.4.34)：λ² − Sλ + P = 0，S = (3k+j+b)/m + (2j+4b)/M、P = (kj+2kb+jb)(M+6m)/m²M；SF6（k = 0.18j、b = 0.2j）：λ+ = 0.1375j、λ− = 0.0415j。")
    d.say(f"只有 T1u 會動中心原子 ⇒ 同位素只移 T1u：ω±(³²S)/ω±(³⁴S) = {iso[0]:.4f}、{iso[1]:.4f}（書 1.0173、1.0064；實驗 {exp['+']:.4f}、{exp['-']:.4f}）。")
    d.say(f"本徵向量 (4.4.39)：(+) 中心 {vec['+']['center']:.4f} 與軸向 F {vec['+']['axial']:.4f} 反向、赤道 {vec['+']['equatorial']:.4f}；(−) 中心 {vec['-']['center']:.4f}、軸向 {vec['-']['axial']:.4f}、赤道 {vec['-']['equatorial']:.4f}。")
    d.say("書上筆誤：(4.4.33) 右上印 2(j+b)(M+6m)/3m，應為 2(j−b)(M+6m)/3m（只有 j−b 的行列式才是 P）。")
    d.check("(4.4.33) ＝ 由 21 維 |c⟩、|c'⟩ 直接算的 2×2", A, red)
    d.check("跡 = S、行列式 = P", (np.trace(A), np.linalg.det(A)), (sec["S"], sec["P"]))
    d.check_true("照印的右上元素給錯的行列式", abs(np.linalg.det(Ab) - sec["P"]) > 1e-4)
    d.check("λ± ＝ 2×2 本徵值", lam, [sec["lp"], sec["lm"]])
    d.check("同位素比：2×2 ＝ 21 維全對角化（第二種算法）", np.array(iso), r_full, tol=1e-9)
    d.check("同位素比 (1.0172, 1.0065)", [round(x, 4) for x in iso], [1.0172, 1.0065])
    d.check_true("(+) 模的中心與軸向 F 反向", vec["+"]["center"] * vec["+"]["axial"] < 0)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(Ms, curve[:, 0], color=PALETTE[0], label="$T_{1u}+$")
        ax.plot(Ms, curve[:, 1], color=PALETTE[1], label="$T_{1u}-$")
        for Mx, ls, yy in ((M1, "--", 0.98), (M2, ":", 0.9)):
            ax.axvline(Mx, color="0.4", ls=ls, lw=0.9)
            ax.text(Mx + 0.8, curve[:, 0].max() * yy, f"M = {Mx}", fontsize=8)
        ax.set_xlabel("中心原子質量 M")
        ax.set_ylabel("ω（$\\sqrt{j/m}$ 為單位）")
        ax.set_title("同位素只移 $T_{1u}$")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        parts = ("center", "axial", "equatorial")
        x = np.arange(3)
        ax2.bar(x - 0.18, [vec["+"][p] for p in parts], 0.36, color=PALETTE[0], label="(+)")
        ax2.bar(x + 0.18, [vec["-"][p] for p in parts], 0.36, color=PALETTE[1], label="(−)")
        ax2.set_xticks(x)
        ax2.set_xticklabels(["中心 X", "軸向 F", "赤道 F"])
        ax2.axhline(0, color="k", lw=0.6)
        ax2.set_ylabel("x 位移")
        ax2.set_title("$T_{1u}$ 兩個模的位移（Fig. 4.4.7a）")
        ax2.legend(fontsize=8)


@demo("4.4C", "正則座標：H = Σ½(p² + ω²q²)", pages="pp. 301–303")
def normal_coordinates_hamiltonian(d, k=0.18, j=1.0, b=0.2, m=19, M=32, kick="A", t_max=150.0, n_t=301):
    from scipy.linalg import eigh, expm
    F = SO.xf6_force(k, j, b)
    Mm = SO.xf6_mass(m, M).astype(float)
    w2, E = eigh(F, Mm)
    w2 = np.clip(w2, 0, None)
    om = np.sqrt(w2)
    d.value("21 個 ω", om)
    x0 = np.zeros(21)
    x0[SO.XF6_NAMES.index(kick)] = 1.0
    q0 = d.value("初始正則座標 q(0) = Eᵀm x(0)", E.T @ Mm @ x0)
    ts = np.linspace(0, t_max, n_t)
    q = q0[None, :] * np.cos(np.outer(ts, om))
    p = -q0[None, :] * om[None, :] * np.sin(np.outer(ts, om))
    X = q @ E.T
    d.value("x(t)：被推的座標與中心 C3", {"t": ts, kick: X[:, SO.XF6_NAMES.index(kick)], "C3": X[:, 20]})
    Ht = 0.5 * (p ** 2 + w2[None, :] * q ** 2).sum(1)
    Em = 0.5 * w2 * q0 ** 2
    f = SO.xf6_formulas(k, j, b, m, M)
    labs = [min(f, key=lambda a: abs(f[a] - x)) if x > 1e-10 else "0" for x in w2]
    share = {}
    for lab, e_ in zip(labs, Em):
        share[lab] = share.get(lab, 0.0) + e_
    d.value("各模分到的能量", share)
    G = np.block([[np.zeros((21, 21)), np.eye(21)], [-np.linalg.solve(Mm, F), np.zeros((21, 21))]])
    s_end = expm(G * ts[-1]) @ np.concatenate([x0, np.zeros(21)])
    d.say("正則座標 (4.4.44)：q = ⟨e|m|x⟩、p = ⟨e|m|ẋ⟩，|e⟩ 是 m-正交歸一的簡正模（Eᵀ m E = 1、Eᵀ F E = diag ω²）。")
    d.say("H = Σ ½(p² + ω²q²) (4.4.48)：21 個互不相干的振子；q(t) = q(0) cos ωt，零頻的 6 個（平移、轉動）不動。")
    d.say(f"本例把座標 |{kick}⟩（+z 的 F 徑向）推 1 單位放手：能量只進 A1g、E_g、T1u 這些含 A 軌道的模。")
    d.say("書上筆誤：(4.4.47) 印 ∂H/∂q = −ṗ = −ω²q_j；應為 ∂H/∂q^α_i = −ṗ^α_i = ω²q^α_i。")
    d.check("Eᵀ m E = 1", E.T @ Mm @ E, np.eye(21), tol=1e-8)
    d.check("Eᵀ F E = diag(ω²)", E.T @ F @ E, np.diag(w2), tol=1e-8)
    d.check("模態解 ＝ 矩陣指數 e^{Gt}（t = t_max，第二種算法）", X[-1], s_end[:21], tol=1e-7)
    d.check("H(t) 守恆 ＝ ½ x(0)ᵀF x(0)", Ht, np.full(n_t, 0.5 * x0 @ F @ x0), tol=1e-9)
    d.check_true("能量只進含 A 軌道的模（A1g、E_g、T1u±）", set(a for a, v in share.items() if v > 1e-12) <= {"A_{1g}", "E_g", "T_{1u}+", "T_{1u}-"})

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(ts, X[:, SO.XF6_NAMES.index(kick)], color=PALETTE[0], label=f"$|{kick}\\rangle$（被推的 F）")
        ax.plot(ts, X[:, 20], color=PALETTE[1], label="$|C_3\\rangle$（中心 z）")
        ax.set_xlabel("時間（$\\sqrt{m/j}$ 為單位）")
        ax.set_ylabel("位移")
        ax.set_title("x(t) ＝ Σ 正則座標")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        keys = [a for a in SO.XF6_DEG if share.get(a, 0) > 1e-12]
        ax2.bar(range(len(keys)), [share[a] for a in keys], color=PALETTE[:len(keys)])
        ax2.set_xticks(range(len(keys)))
        ax2.set_xticklabels([_m(a) for a in keys])
        ax2.set_ylabel("½ω²q(0)²")
        ax2.set_title(f"能量分配（總和 {Ht[0]:.4f}，守恆）")


@demo("4.4D", "截斷的升降算子與振子能階", pages="pp. 303–305")
def ladder_operators_truncated(d, nmax=6, omega=1.0, nbig=40, nshow=5):
    a, ad = SO.ladder(nmax)
    d.value("a（截斷）", a)
    comm = d.value("[a, a†]", a @ ad - ad @ a)
    lev = d.value("ħω(a†a + ½) 的本徵值", np.linalg.eigvalsh(omega * (ad @ a + 0.5 * np.eye(nmax + 1))))
    A, Ad = SO.ladder(nbig)
    q = (A + Ad) / math.sqrt(2 * omega)
    p = 1j * math.sqrt(omega / 2) * (Ad - A)
    Hqp = 0.5 * (p @ p + omega ** 2 * q @ q).real
    eq = np.linalg.eigvalsh(Hqp)
    xs = d.value(f"x = (a + a†)/√2 的本徵值（{nmax + 1} 維）", np.linalg.eigvalsh((a + ad) / math.sqrt(2)))
    from numpy.polynomial.hermite import hermgauss, hermval
    roots = hermgauss(nmax + 1)[0]
    xg = np.linspace(-4.5, 4.5, 400)
    psi = []
    for n_ in range(nshow):
        c = np.zeros(n_ + 1)
        c[-1] = 1
        psi.append(hermval(xg, c) * np.exp(-xg ** 2 / 2) / math.sqrt(2 ** n_ * math.factorial(n_) * math.sqrt(math.pi)))
    psi = d.value("ψ_n(x)（n = 0…）", np.array(psi))
    d.value("x 網格", xg)
    d.say("升降算子 (4.4.50)：a = (√ω q + ip/√ω)/√(2ħ)、a† 共軛；a|n⟩ = √n|n−1⟩（次對角線 √1, √2, …）。")
    d.say(f"截斷到 n ≤ {nmax}：[a, a†] = diag(1, …, 1, −{nmax})——最後一格是截斷造成的，不是物理。")
    d.say("H = ħω(a†a + ½)：本徵值 ½, 3/2, 5/2, …；用 q、p 的截斷矩陣組 (p² + ω²q²)/2，除了最高一格外都正確。")
    d.say("書上筆誤：(4.4.49)、(4.4.51a) 印 [q,p] = 1ħ、[a,a†] = 1ħ；應為 [q,p] = iħ、[a,a†] = 1。")
    d.check("[a,a†] = diag(1,…,1,−n) ＝ 模組", comm, SO.ladder_commutator(nmax))
    d.check("ħω(a†a+½) ＝ osc_levels", lev, SO.osc_levels(nmax, omega))
    d.check("(p² + ω²q²)/2（大截斷）的低能階 ＝ (n + ½)ω（第二種算法）", eq[:nmax + 1], omega * (np.arange(nmax + 1) + 0.5), tol=1e-9)
    d.check("x 的本徵值 ＝ Hermite 多項式 H_{n+1} 的根（Gauss 點）", xs, roots, tol=1e-9)
    xw = np.linspace(-12, 12, 2401)
    pw_ = np.array([hermval(xw, np.eye(n_ + 1)[n_]) * np.exp(-xw ** 2 / 2) / math.sqrt(2 ** n_ * math.factorial(n_) * math.sqrt(math.pi))
                    for n_ in range(nshow)])
    d.check("ψ_n 正交歸一（數值積分）", np.trapz(pw_[:, None, :] * pw_[None, :, :], xw, axis=2), np.eye(nshow), tol=1e-8)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _heat(ax, a, [str(i) for i in range(nmax + 1)], [str(i) for i in range(nmax + 1)], fs=8, cmap="Blues",
              fmt=lambda v: f"√{int(round(v * v))}")
        ax.set_xlabel("行 n")
        ax.set_ylabel("列 n'")
        ax.set_title("降算子 a：⟨n−1|a|n⟩ = √n")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(xg, 0.5 * omega ** 2 * xg ** 2, color="0.5", lw=1)
        for n_ in range(nshow):
            E_ = omega * (n_ + 0.5)
            tp = math.sqrt(2 * E_) / omega
            ax2.plot([-tp, tp], [E_, E_], color="0.7", lw=0.6)
            ax2.plot(xg, E_ + 0.45 * psi[n_], color=PALETTE[n_ % 10], label=f"n = {n_}")
        ax2.set_ylim(0, nshow + 0.6)
        ax2.set_xlim(-4.5, 4.5)
        ax2.set_xlabel("q（$\\sqrt{\\hbar/\\omega}$ 為單位）")
        ax2.set_ylabel("能量（ħω）")
        ax2.set_title("$\\psi_n$ 疊在能階上")
        ax2.legend(fontsize=7, loc="upper right")


@demo("4.4D", "簡併度 Pascal 表與 SF6 的態數", pages="pp. 305–308")
def vibration_degeneracy_pascal(d, ell=3, n=2, emax=(1000, 2000, 3000), E_top=3000):
    deg = d.value("d(ℓ, n) = C(ℓ+n−1, n)", SO.degeneracy(ell, n))
    states = d.value(f"ℓ = {ell}、n = {n} 的態", SO.harmonic_states(ell, n))
    pas = d.value("Pascal 表（列 n = 0…4、行 ℓ = 1…5）", np.array(SO.PASCAL_464))
    brute = np.array([[sum(1 for c in itertools.product(range(nn + 1), repeat=ll) if sum(c) == nn) for ll in range(1, 6)] for nn in range(5)])
    modes = SO.SF6_NU_FIG
    E = max(E_top, max(emax))
    dens = np.zeros(E + 1, dtype=np.int64)
    dens[0] = 1
    for nu, l_ in modes.values():
        new = np.zeros_like(dens)
        for k_ in range(E // nu + 1):
            new[k_ * nu:] += math.comb(l_ + k_ - 1, k_) * dens[:E + 1 - k_ * nu]
        dens = new
    cum = np.cumsum(dens)
    counts = d.value("能量 ≤ Emax 的態數（生成函數）", {e: int(cum[e]) for e in emax})
    mod = [SO.state_count(e) for e in emax]
    tp = d.value("轉折點 q(TP) = [(2n+ℓ)ħ/ω]^{1/2}（n=2, ℓ=3）", SO.turning_point(2, 3, 1.0))
    d.value("SF6 頻率（cm⁻¹, 簡併）", modes)
    d.value("累積態數 N(E)", cum)
    d.say("ℓ 重簡併的振子（如 T1u 的 ℓ = 3）放 n 個量子：分法 d(n) = C(ℓ+n−1, n) (4.4.64)–(4.4.65)——Pascal 三角形的斜行。")
    d.say(f"例 ℓ = 3、n = 2：六個態 (2,0,0)、(0,2,0)、(0,0,2)、(1,1,0)、(1,0,1)、(0,1,1)；E_g（ℓ = 2）的 2ν2 有三個。")
    d.say("SF6 六個模（Fig. 4.4.6 的頻率）的組合能階：≤ 1000 cm⁻¹ 有 40 個、≤ 2000 有 965 個、≤ 3000 有 11674 個——很快變成準連續。")
    d.say("轉折點 (4.4.71)：q(TP) = [(2n+ℓ)ħ/ω]^{1/2}，n = 2、ℓ = 3 ⇒ √7 = 2.6458。書上筆誤：p. 306 的 2ν3 態列 |0,0,1⟩ 應為 |0,1,1⟩。")
    d.check("C(ℓ+n−1, n) ＝ 窮舉計數 ＝ harmonic_states 的長度", (deg, SO.degeneracy_count(ell, n)), (len(states), len(states)))
    d.check("Pascal 表 ＝ 窮舉（第二種算法）", pas, brute)
    d.check("態數：生成函數 ＝ 模組遞迴", [counts[e] for e in emax], mod)
    if tuple(emax) == (1000, 2000, 3000):
        d.check("40、965、11674", [counts[e] for e in emax], [40, 965, 11674])
    d.check("轉折點 √7（E = (n+ℓ/2)ω = ½ω²q²）", tp, math.sqrt(2 * (2 + 3 / 2)))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.semilogy(np.arange(E + 1), cum, color=PALETTE[0], lw=1.2)
        for e in emax:
            ax.plot(e, cum[e], "o", color=PALETTE[1])
            ax.text(e, cum[e] * 1.6, str(int(cum[e])), ha="center", fontsize=9)
        ax.set_xlabel("能量（$cm^{-1}$，不計零點）")
        ax.set_ylabel("累積態數 N(E)")
        ax.set_ylim(0.8, cum[-1] * 8)
        ax.set_title("SF6 的振動態數")
        ax2 = fig.add_subplot(1, 2, 2)
        _heat(ax2, pas, [f"n={i}" for i in range(5)], [f"ℓ={i}" for i in range(1, 6)], fs=9, cmap="Blues", vmax=pas.max() * 1.3)
        ax2.set_title("簡併度 $\\binom{\\ell+n-1}{n}$ (4.4.64)")
