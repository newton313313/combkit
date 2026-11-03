# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch2.py 複製；請改 harter_sym 那份再同步。
"""
ch2.py —— 第 2 章 Basic Theory and Applications of Symmetry Representations（Abelian Symmetry Groups）的演示（30 個）

（相對路徑以 C:\\mypython\\manim\\projects\\harter_sym\\ 為基準：數學模組 codes\\utils\\sym_abel.py（下稱 SA），
式號、筆誤與更正見 ref\\md\\ch02_formulas.md，已核對的數字見 notes\\plan_ch02.md §6。運動方程一律 ẍ = −𝒜x；ħ = 1。）

d2_flip_group_table —— §2.1 —— 吊扇葉片的 D2 翻轉群：3×3 轉動矩陣、RzRy = Rx、乘法表 (2.1.3)（置換表示核對）
c2_commuting_symmetry —— §2.2 —— 兩擺的 R 與 𝒜 對易（Definition 1）、一般 2×2 的條件 p = s、q = r、R 把解送到解
group_axioms_and_counts —— §2.2 —— (2.2.10) 6 階循環群 vs (2.2.11) 只差結合律的「假群」（100 組）；Fig. 2.2.2 群與 Abel 群個數
c2_projector_normal_modes —— §2.3 —— R² = 1 ⇒ 𝒫± ⇒ 簡正模 (1, ±1)/√2、α₊ = b、α₋ = 2a + b（ω = 1、11/10）
beats_and_detuning —— §2.3 —— 拍 x₁ = cos(Δωt/2)cos ω̄t、t = 10π 完全轉移；沒有 C2 時最多轉移 sin 2θ = 0.8944
lissajous_on_potential —— §2.3(a) —— 三種耦合 21/20、13/10、2 的 Lissajous 曲線、閉合時間 t_LJ、拍數、位能橢圓主軸
phasor_clocks —— §2.3(b) —— 相量 𝒞 = Ce^{−iωt}：|z₁|、|z₂| 在 t = 0…1 s、z₁ = −i cot(πt/2) z₂、Re = x、Im = v/ω
c2_irreps_reduction_3x3 —— §2.4 —— 𝒪(R) 的投影算符兩種算法、T†𝒪(R)T = diag(1, 1, −1)、重複頻率 f⁺ = 2、f⁻ = 1
three_pendulums_partial —— §2.5 —— 三擺 (2.5.1c) 部分約化成 2×2 ⊕ 1×1（(2,2) 元更正為 2A + b）、ω = 1、√3、√2
c3_ring_projectors_and_modes —— §2.6 —— C3 環：單位根、𝒫 的連乘＝特徵標＝外積、T†𝓡(r)T = diag(1, ε, ε*)、簡併模的拍
cn_ring_spectrum —— §2.7 —— C6 環 ω² = 0, 1, 3, 4, 3, 1、|k_n⟩ 與 cos／sin 駐波是本徵向量、習題 2.7.1(e)
dispersion_brillouin_alias —— §2.7 —— C24 色散 ω = 2√a sin(k/2)、小 k 級數、群速度、第一 Brillouin 區、混疊 k = 2, 7, −3
broken_symmetry_bands —— §2.7A —— 軟硬彈簧交錯 C24 → C12：聲學帶、光學帶、能隙、k = π 的兩個駐波、習題 2.7.3
galloping_wave_envelope —— §2.7B —— 奔馳波 (I, R) = (1.2, 0.6)、(1, 0.9)：SWR = 1/3、1/19、包絡極大 I + R、極小 I − R
galloping_zero_velocity —— §2.7B —— Re ψ 零點的速度在 cΔ 與 c/Δ 之間（數值微分核對）、Fig. 2.7.9 七種 Δ 的零點軌跡
cn_fourier_vs_fft —— §2.7C —— C_n 投影 ＝ 離散 Fourier（numpy FFT）；12 質量環方波的 cos 係數（習題 2.8.3）vs 連續方波
d2_rectangle_modes —— §2.8 —— D2 長方形四擺：正則表示、投影算符兩種算法、ω² = 1, 5/2, 7/2, 4、模形
commuting_idempotents —— §2.9 —— 𝒫^{x±}𝒫^{y±} 的四個乘積、(2.9.4) g𝒫 = D(g)𝒫、改用 (x, z) 得到同樣四個冪等元（唯一）
abelian_groups_order8 —— §2.10 —— 8 階 Abel 群 C8、C4×C2、C2×C2×C2 的元素階數；外積特徵標表 ＝ Kronecker 積；gcd 判準
point_groups_c2h_c2v —— §2.11 —— 點群 C2h、C2v（≅ C2×C2）、(2.11.4)(2.11.5)、書上的 C2v 不封閉、S4 生成 C4
clocktane_weak_potential —— §2.12A —— C12 轉子：自由能階 m²、V = −2cos 12φ 的 G(±12) = −1、(2.12.17) 2×2、二階微擾、能隙 2|G|
tight_binding_bloch_band —— §2.12A(c) —— 強位能 V = 360：全基底 ＝ 分塊、Bloch 定理、最低帶 H − 2S cos k、C3／C4 緊束縛能階
mathieu_and_kronig_penney —— §2.12A(d) —— Mathieu 帶邊（兩種算法）、方井 Fourier 係數（閉式 vs FFT）、Kronig–Penney 能隙閉合
parameter_fitting_useless —— §2.12A(e) —— 餘弦參數越加越多：最小平方 ＝ 離散 Fourier；7 個參數必然擬合 12 個能階
ammonia_two_level —— §2.12B —— 氨 2×2：ε = H ∓ S、穿隧 P_dn = sin² St（expm 核對）、電場雙曲線 (2.12.34)、23.87 GHz
landau_zener_sweep —— §2.12B —— 外場線性掃過迴避交叉：跳到另一支的機率 e^{−πS²/β}（書外；數值積分核對）
square_well_s_matrix —— §2.12C —— 方井 S 矩陣 (2.12.38) ＝ 直接解邊界條件；本徵向量 (1, ±1)/√2、相移 δ±、偶／奇駐波
ramsauer_transmission —— §2.12C —— 穿透率 T(e)、共振 2la = nπ 時 T = 1 且 cos(δ₊ − δ₋) = 0（Ramsauer–Townsend）
crossing_matrix_well —— §2.12D —— 穿越矩陣 C：兩個台階相乘、det C = 1、C ↔ S（S₁₁ = C₂₁/C₁₁）、束縛態幾何作圖（習題 2.12.2）
wkb_barrier_valley_bands —— §2.12D —— C_barrier·C_valley 的半跡 √(1+θ²) cos α、[C_bC_v]^n = 1、(2.12.60) ＝ 緊束縛、WKB 帶寬
"""
from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction

import numpy as np
import sympy as sp

from .core import PALETTE, demo, load

SA = load("sym_abel")

SECTIONS = [
    ("2.1", "Symmetry Groups"),
    ("2.2", "Representing Symmetry and Symmetry Groups"),
    ("2.3", "Solving a Problem with Symmetry Analysis (C2)"),
    ("2.3(a)", "Configuration Space View: Lissajous Figures"),
    ("2.3(b)", "Phase Space View: Phasors"),
    ("2.4", "Irreducible Representations"),
    ("2.5", "Partially Solving a Problem with Symmetry Analysis"),
    ("2.6", "An Example with Slightly Higher Symmetry (C3)"),
    ("2.7", "More Examples with Cn Symmetry: One-Dimensional Lattices"),
    ("2.7A", "Symmetry Breaking"),
    ("2.7B", "Galloping Waves"),
    ("2.7C", "Comparison with Fourier Analysis"),
    ("2.8", "Other Types of Abelian Symmetry"),
    ("2.9", "Theory of Commuting Idempotents"),
    ("2.10", "General Theory of Abelian Groups"),
    ("2.11", "Some Abelian Point Symmetries"),
    ("2.12A", "Bohr Levels and Bloch Waves: C12 Clocktane Orbitals"),
    ("2.12A(c)", "Very Hindered Rotation: Bloch Waves and Tunneling"),
    ("2.12A(d)", "Intermediate Potentials: Exact Solutions"),
    ("2.12A(e)", "When Is Parameter Fitting Useless?"),
    ("2.12B", "C2 Symmetry and the Two-Level System"),
    ("2.12C", "C2 Symmetry Analysis and Scattering Theory"),
    ("2.12D", "Crossing Matrices and One-Dimensional Tunneling"),
]

TWO_PI = 2 * math.pi


# ---------------------------------------------------------------- 小工具
_TEX = {"1": "1", "Rx": "$R_x$", "Ry": "$R_y$", "Rz": "$R_z$", "R": "$R$", "r": "$r$", "I": "$I$",
        "sxy": r"$\sigma_{xy}$", "sxz": r"$\sigma_{xz}$", "syz": r"$\sigma_{yz}$", "S4": "$S_4$"}


def _tex(g) -> str:
    return _TEX.get(g, str(g))


def _fl(M):
    """sympy 數／矩陣、串列 → float（numpy）。整數陣列也一律轉成 float。"""
    if isinstance(M, sp.MatrixBase):
        return np.array(M.evalf(), dtype=float)
    if isinstance(M, sp.Basic):
        return float(M)
    return np.asarray(M, dtype=float)


def _cx(M):
    if isinstance(M, sp.MatrixBase):
        return np.array(M.evalf(), dtype=complex)
    return np.asarray(M, dtype=complex)


def _frac(v) -> str:
    """格子裡的數字：小分母分數就寫分數，否則 3 位小數。"""
    v = float(v)
    f = Fraction(v).limit_denominator(24)
    if abs(float(f) - v) < 1e-9:
        return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"
    return f"{v:.3f}"


def _table_grid(ax, rows, names, title, row_labels=None, col_labels=None):
    """乘法表（列 g、行 h 的格子 = gh）畫成色塊：names 裡每個元素一種顏色；不在 names 裡的塗深灰。"""
    import matplotlib.patches as mpatches
    idx = {g: i for i, g in enumerate(names)}
    nr, nc = len(rows), len(rows[0])
    for i, r in enumerate(rows):
        for j, c in enumerate(r):
            k = idx.get(c)
            fc = PALETTE[k % len(PALETTE)] if k is not None else "#606060"
            ax.add_patch(mpatches.Rectangle((j, i), 1, 1, facecolor=fc, alpha=0.35 if k is not None else 0.85,
                                            edgecolor="white", lw=1.5))
            ax.text(j + 0.5, i + 0.5, _tex(c), ha="center", va="center", fontsize=9,
                    color="black" if k is not None else "white")
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(nc) + 0.5)
    ax.set_xticklabels(col_labels or [_tex(h) for h in names[:nc]])
    ax.set_yticks(np.arange(nr) + 0.5)
    ax.set_yticklabels(row_labels or [_tex(g) for g in names[:nr]])
    ax.xaxis.tick_top()
    ax.grid(False)
    ax.tick_params(length=0)
    ax.set_xlabel(title, fontsize=9)


def _mat_heat(ax, M, title, labels=True):
    M = np.real(np.asarray(M, dtype=complex))
    vmax = 1.8 * max(float(np.abs(M).max()), 1e-12)          # 顏色調淡，格子裡的黑字才看得清
    ax.imshow(M, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    if labels:
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                ax.text(j, i, _frac(M[i, j]), ha="center", va="center", fontsize=8)
    ax.set_xticks(range(M.shape[1]))
    ax.set_xticklabels([str(j + 1) for j in range(M.shape[1])])
    ax.set_yticks(range(M.shape[0]))
    ax.set_yticklabels([str(i + 1) for i in range(M.shape[0])])
    ax.grid(False)
    ax.set_title(title, fontsize=9)


def _unit_circle(ax, r=1.0):
    th = np.linspace(0, TWO_PI, 181)
    ax.plot(r * np.cos(th), r * np.sin(th), color="#999999", lw=0.8)
    ax.axhline(0, color="#bbbbbb", lw=0.6)
    ax.axvline(0, color="#bbbbbb", lw=0.6)
    ax.set_aspect("equal")


# =============================================================================
# §2.1–2.2 群、表示、公理
# =============================================================================
@demo("2.1", "D2 翻轉群：轉動矩陣與乘法表", pages="pp. 59–62")
def d2_flip_group_table(d):
    names = SA.D2_NAMES
    mats = {g: _fl(SA.ROT3[g]) for g in names}
    rows = [list(r) for r in SA.table_rows(SA.table_from_matrices(SA.ROT3), names)]
    perm_rows = [list(r) for r in SA.table_rows(SA.table_from_matrices(SA.D2_REP4_BOOK), names)]
    book = [list(r) for r in SA.D2_TABLE_BOOK]
    d.value("轉動矩陣", mats)
    d.value("乘法表", rows)
    rz_ry = d.value("RzRy", mats["Rz"] @ mats["Ry"])
    d.say("吊扇葉片的四個「看起來一樣」的位置 1、Rx、Ry、Rz：繞 x、y、z 軸轉 180°，矩陣 diag(1,−1,−1)、diag(−1,1,−1)、diag(−1,−1,1)。")
    d.say("(2.1.1)–(2.1.2)：先 Ry 再 Rz（矩陣 RzRy）＝ Rx——對角元逐項相乘得 diag(1,−1,−1)。")
    d.say("(2.1.3)：每兩個矩陣相乘、認出結果是哪一個，填成 4×4 乘法表；對角線全是 1，每個元素是自己的反元素。")
    d.say("表對主對角線對稱 ⇒ 任兩個操作可交換：這是 Abel 群（§2.8 的 D2 ≅ C2×C2）。")
    d.say("第二種算法：改用四個位置態的置換矩陣 (2.8.2a)（4×4）相乘，得到同一張表——乘法表與用哪一種表示無關。")
    d.check("(2.1.1) RzRy = Rx", rz_ry, mats["Rx"])
    d.check_true("3×3 矩陣相乘的表 ＝ 書上 (2.1.3)", rows == book)
    d.check_true("第二種算法：4×4 置換表示 (2.8.2a) 給同一張表", perm_rows == book)
    d.check_true("Abel（表對稱）且對角線全是 1", SA.is_abelian(SA.D2_TABLE) and all(rows[i][i] == "1" for i in range(4)))

    @d.plot(size=(9, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _table_grid(ax, rows, names, "(2.1.3) 乘法表：列 g、行 h 的格子 = gh")
        ax2 = fig.add_subplot(1, 2, 2)
        x = np.arange(3)
        for i, g in enumerate(names):
            ax2.bar(x + (i - 1.5) * 0.2, np.diag(mats[g]), 0.18, color=PALETTE[i], label=_tex(g))
        ax2.set_xticks(x)
        ax2.set_xticklabels(["x 分量", "y 分量", "z 分量"])
        ax2.set_ylim(-1.5, 1.9)
        ax2.set_ylabel("對角元")
        ax2.legend(ncol=4, loc="upper center")
        ax2.set_title("四個操作的 3×3 對角矩陣")


@demo("2.2", "C2 對稱：R 與加速度矩陣對易", pages="pp. 63–66")
def c2_commuting_symmetry(d, a=sp.Rational(21, 200), b=1, x0=(1.0, 0.3), tmax=40.0):
    A, R = SA.accel2(a, b), SA.R2
    d.value("加速度矩陣 𝒜", A)
    d.value("R", R)
    p, q, r, s = sp.symbols("p q r s")
    M = sp.Matrix([[p, q], [r, s]])
    cond = d.value("一般 2×2 的 MR − RM", M * R - R * M)
    sol = d.value("對易條件", sp.solve(list(cond), [p, q], dict=True))
    bad = sp.Matrix([[1, 2], [3, 4]])
    comm_bad = d.value("反例 [[1,2],[3,4]] 的 MR − RM", SA.commutator(bad, R))
    ts = d.value("t", np.linspace(0, tmax, 401))
    X = d.value("x(t)（x(0) = x0）", SA.Modal(A, x0)(ts))
    Y = d.value("由 R·x0 出發的解", SA.Modal(A, _fl(R) @ np.asarray(x0, float))(ts))
    Vv = np.linalg.eigh(_fl(A))[1]
    VRV = Vv.T @ _fl(R) @ Vv
    d.say("兩個相同的擺加一根扭力彈簧：(2.2.1c) 𝒜 = [[a+b, −a], [−a, a+b]]，a = k/mℓ²、b = g/ℓ（本系列 a = 21/200、b = 1）。")
    d.say("書上筆誤：(2.2.1c) 下印 a ≡ 2k/mℓ²，應為 k/mℓ²（p. 71 的 α₋ = 2a + b = 2k/mℓ² + g/ℓ 才對得上）。")
    d.say("(2.2.2)–(2.2.3)：左右對調 R|1⟩ = |2⟩、R|2⟩ = |1⟩，矩陣 [[0,1],[1,0]]；(2.2.4)–(2.2.6)：對稱 ⇔ 𝒜R = R𝒜（Definition 1）。")
    d.say("一般 [[p,q],[r,s]]：MR − RM = [[q−r, p−s], [s−p, r−q]] = 0 ⇔ p = s、q = r（(2.2.6c)：對角相等、非對角相等）。")
    d.say("(2.2.8)–(2.2.9)：R 么正（R†R = 1），𝒜 = R𝒜R†；與 𝒜 對易的所有么正 R 構成 𝒜 的對稱群，這裡是 C2 = {1, R}（(2.2.12)）。")
    d.say("動力學的意義：從 R·x(0) 出發的解就是 R·x(t)——把整段運動左右對調仍是一個解。")
    d.check("(2.2.6) [𝒜, R] = 0", SA.commutator(A, R), sp.zeros(2, 2))
    d.check_true("一般 2×2 與 R 對易 ⇔ p = s、q = r", sol == [{p: s, q: r}])
    d.check("(2.2.8)–(2.2.9) RR† = 1、R𝒜R† = 𝒜", (R * R.T).row_join(R * A * R.T), sp.eye(2).row_join(A))
    d.check("第二種算法（動力學）：從 R·x0 出發的解 ＝ R·x(t)", Y, X[:, ::-1], tol=1e-10)
    d.check("第三種：numpy 求 𝒜 的本徵向量，同時把 R 對角化", VRV - np.diag(np.diag(VRV)), np.zeros((2, 2)), tol=1e-12)

    @d.plot(size=(9.5, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(ts, X[:, 0], color=PALETTE[0], lw=1.2, label="$x_1(t)$")
        ax.plot(ts, X[:, 1], color=PALETTE[1], lw=1.2, label="$x_2(t)$")
        ax.plot(ts, Y[:, 1], "--", color=PALETTE[2], lw=1, label="R 像的 $x_2$")
        ax.plot(ts, Y[:, 0], ":", color=PALETTE[3], lw=1.4, label="R 像的 $x_1$")
        ax.set_xlabel("t")
        ax.set_ylabel("位移")
        ax.legend(ncol=2, fontsize=7)
        ax.set_title("R 把解送到解（兩擺對調）")
        _mat_heat(fig.add_subplot(1, 2, 2), _fl(comm_bad), "反例 [[1,2],[3,4]]：MR − RM ≠ 0")


def _assoc_failures_by_hand(names, rows):
    """不靠 sym_abel：直接查照抄的表，列出 (xy)z ≠ x(yz) 的 (x, y, z)。"""
    idx = {g: i for i, g in enumerate(names)}

    def mul(x, y):
        return rows[idx[x]][idx[y]]

    return [(x, y, z) for x in names for y in names for z in names if mul(mul(x, y), z) != mul(x, mul(y, z))]


def _npart(e: int) -> int:
    """分割數 p(e)（動態規劃）。"""
    pp = [1] + [0] * e
    for k in range(1, e + 1):
        for m in range(k, e + 1):
            pp[m] += pp[m - k]
    return pp[e]


def _abelian_count_partitions(n: int) -> int:
    out = 1
    for e in sp.factorint(n).values():
        out *= _npart(int(e))
    return out


@demo("2.2", "群的公理：循環群、只差結合律的假群、群的個數", pages="pp. 66–69")
def group_axioms_and_counts(d, nmax=16):
    c6 = SA.table_from_rows(SA.C6_NAMES, SA.C6_BOOK)
    ng = SA.table_from_rows(SA.NOT_GROUP_NAMES, SA.NOT_GROUP_BOOK)
    ax6 = d.value("(2.2.10) 公理", SA.axioms(c6))
    axn = d.value("(2.2.11) 公理", SA.axioms(ng))
    fails = SA.assoc_failures(ng)
    mine = _assoc_failures_by_hand(SA.NOT_GROUP_NAMES, SA.NOT_GROUP_BOOK)
    d.value("(2.2.11) 不結合的 (x,y,z) 組數", len(fails))

    def t(x, y):
        return ng[(x, y)]

    path = d.value("((ab)c, a(bc))", (t(t("a", "b"), "c"), t("a", t("b", "c"))))
    orders = list(range(1, nmax + 1))
    counts = d.value("群的個數（階 1–nmax）", [SA.GROUP_COUNTS[n] for n in orders])
    ab = d.value("Abel 群的個數", [SA.abelian_count(n) for n in orders])
    d.value("64 階：群（更正）、群（書上）、Abel", (SA.GROUP_COUNTS[64], SA.GROUP_COUNT_64_BOOK, SA.abelian_count(64)))
    pure = d.value("1–64 中只有 Abel 群的階數", [n for n in range(1, 65) if SA.GROUP_COUNTS[n] == SA.abelian_count(n)])
    d.say("Table 2.2.1 的四條公理：封閉、結合、單位元、反元素（另外每列每行每個元素恰好出現一次）。")
    d.say("(2.2.10)：A 生成的 6 階循環群，A⁶ = 1——四條公理都成立，而且可交換。")
    d.say("(2.2.11)：封閉、單位元、反元素、拉丁方都成立，只有結合律壞了：(ab)c = dc = a，a(bc) = af = c；216 組中 100 組不結合。")
    d.say("Fig. 2.2.2：階 n 的群個數；Abel 群個數 = Π_p p(e_p)（n = Π p^{e_p}，p(e) 是分割數，§2.10 的定理）。")
    d.say("書上筆誤：Fig. 2.2.2 印 64 階有 294 個群（1930 年的舊數），1964 年更正為 267；Abel 的 11 個無誤。")
    d.check_true("(2.2.10) 四條公理全成立、Abel、A 的階 = 6",
                 all(ax6.values()) and SA.is_abelian(c6) and SA.element_order(c6, "A") == 6)
    d.check_true("(2.2.11) 封閉、單位元、反元素、拉丁方都成立，只有結合律不成立",
                 bool(axn["closure"] and axn["identity"] and axn["inverses"] and axn["latin"] and not axn["associative"]))
    d.check("(ab)c = dc = a，a(bc) = af = c", path, ("a", "c"))
    d.check("不結合 100 組：sym_abel ＝ 自己查表重數", [len(fails), len(mine)], [100, 100])
    d.check("Abel 群個數（1–64）：sym_abel ＝ 分割數自己重算", [SA.abelian_count(n) for n in range(1, 65)],
            [_abelian_count_partitions(n) for n in range(1, 65)])
    d.check("1–64 中只有 Abel 群的階數共 28 個", len(pure), 28)
    rows_ng = [list(r) for r in SA.NOT_GROUP_BOOK]

    @d.plot(size=(9.5, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _table_grid(ax, rows_ng, SA.NOT_GROUP_NAMES, "(2.2.11)：只有結合律不成立（100 組）")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(orders, counts, color="#bbbbbb", label="群的個數")
        ax2.bar(orders, ab, width=0.5, color=PALETTE[0], label="其中 Abel 群")
        ax2.set_xticks(orders)
        ax2.set_xlabel("階 n")
        ax2.set_ylabel("個數")
        ax2.legend()
        ax2.set_title("Fig. 2.2.2：階 1–16 的群")


# =============================================================================
# §2.3 用 C2 解題、組態空間、相量
# =============================================================================
@demo("2.3", "C2 投影算符與兩擺的簡正模", pages="pp. 69–72")
def c2_projector_normal_modes(d, a=sp.Rational(21, 200), b=1, tmax=30.0):
    A = SA.accel2(a, b)
    Pm, Pc = SA.c2_projectors(), SA.c2_projectors_char()
    Pp, Pn = d.value("𝒫⁺", Pc[1]), d.value("𝒫⁻", Pc[-1])
    ep = d.value("|e₊⟩", Pp[:, 0] * sp.sqrt(2))
    en = d.value("|e₋⟩", Pn[:, 0] * sp.sqrt(2))
    al = d.value("(α₊, α₋)", SA.normal2(a, b))
    d.value("(ω₊, ω₋)", tuple(sp.sqrt(x) for x in al))
    ts = d.value("t", np.linspace(0, tmax, 301))
    Xp = d.value("純 (+) 模 x(t)", SA.Modal(A, _fl(ep).ravel())(ts))
    Xn = d.value("純 (−) 模 x(t)", SA.Modal(A, _fl(en).ravel())(ts))
    d.say("(2.3.1)：R² = 1 ⇒ (R − 1)(R + 1) = 0；(2.3.2) 對最小方程的根連乘（第 1 章 Hamilton–Cayley 同一招）⇒ 𝒫± = (1 ± R)/2。")
    d.say("(2.3.3)：𝒫⁺𝒫⁻ = 0、𝒫⁺ + 𝒫⁻ = 1；(2.3.4)：|e±⟩ = 𝒫±|1⟩√2 = (1, ±1)/√2——本徵向量完全由對稱決定。")
    d.say("(2.3.5)：α₊ = b = g/ℓ、α₋ = 2a + b；本系列 a = 21/200、b = 1 ⇒ α = 1、121/100，ω₊ = 1、ω₋ = 11/10。")
    d.say("⟨e₊|𝒜|e₋⟩ = ⟨1|𝒜𝒫⁺𝒫⁻|1⟩ = 0：兩個模不耦合；(2.3.6)–(2.3.8) 每個模各自以 ω± 振盪。")
    d.check("(2.3.2) 最小方程連乘 ＝ 特徵標 (1 ± R)/2", Pm[1].row_join(Pm[-1]), Pp.row_join(Pn))
    d.check("(2.3.3) 𝒫⁺𝒫⁻ = 0、𝒫⁺ + 𝒫⁻ = 1", (Pp * Pn).row_join(Pp + Pn), sp.zeros(2, 2).row_join(sp.eye(2)))
    d.check("𝒜|e±⟩ = α±|e±⟩（α₊ = b、α₋ = 2a + b）", (A * ep - al[0] * ep).row_join(A * en - al[1] * en), sp.zeros(2, 2))
    d.check("第二種算法：numpy 對角化 𝒜", np.linalg.eigvalsh(_fl(A)), sorted(float(x) for x in al))
    d.check("(2.3.5) ⟨e₊|𝒜|e₋⟩ = 0", (ep.T * A * en)[0, 0], 0)

    @d.plot(size=(9.5, 3.6))
    def _(fig):
        for i, (X, lab) in enumerate(((Xp, "(+) 模：同相，$\\omega_+$"), (Xn, "(−) 模：反相，$\\omega_-$"))):
            ax = fig.add_subplot(1, 2, i + 1)
            ax.plot(ts, X[:, 0], color=PALETTE[0], label="$x_1$")
            ax.plot(ts, X[:, 1], "--", color=PALETTE[1], label="$x_2$")
            ax.set_xlabel("t")
            ax.set_ylabel("位移")
            ax.set_title(lab)
            ax.legend(loc="upper right")


@demo("2.3", "拍：能量在兩擺間來回；沒有 C2 就轉移不完全", pages="pp. 72–74")
def beats_and_detuning(d, a=sp.Rational(21, 200), b=1, b2=sp.Rational(221, 200), tmax=70.0, npts=1401):
    A = SA.accel2(a, b)
    wp, wm = (math.sqrt(_fl(x)) for x in SA.normal2(a, b))
    dw, wbar = wm - wp, (wm + wp) / 2
    ts = d.value("t", np.linspace(0, tmax, npts))
    mod = SA.Modal(A, (1.0, 0.0))
    X = d.value("x(t)（x(0) = (1, 0)）", mod(ts))
    Xo = SA.ode_solve(A, (1.0, 0.0), (0.0, 0.0), ts[::10])
    env = d.value("包絡 (cos Δωt/2, sin Δωt/2)", np.column_stack([np.cos(dw * ts / 2), np.sin(dw * ts / 2)]))
    t_tr, t_back = d.value("完全轉移、回來的時間", SA.beat_times2(a, b))
    x_tr = d.value("x(π/Δω)", mod(float(t_tr)))
    Ad = _fl(SA.detuned_matrix(a, b, b2))
    _, Vd = np.linalg.eigh(Ad)
    amp = d.value("沒有 C2：x₂ 最大振幅（本徵向量）", 2 * abs(Vd[0, 0] * Vd[1, 0]))
    sin2th = d.value("sin 2θ（tan 2θ = 2a/(b₂ − b₁)）", math.sin(math.atan2(2 * _fl(a), _fl(b2) - _fl(b))))
    modd = SA.Modal(Ad, (1.0, 0.0))
    Xd = d.value("沒有 C2 的 x(t)", modd(ts))
    num_max = d.value("長時間數值的 max|x₂|", float(np.abs(modd(np.linspace(0, 3000, 300001))[:, 1]).max()))
    d.say("從 x = (1, 0) 靜止放手 ＝ 兩個模各一半：(2.3.8) ⇒ x₁ = cos(Δωt/2)cos ω̄t、x₂ = sin(Δωt/2)sin ω̄t。")
    d.say("Δω = ω₋ − ω₊ = 1/10：t = π/Δω = 10π = 31.4159 能量全在右擺，t = 20π = 62.8319 回到左擺（拍頻 ＝ 兩個本徵頻率之差）。")
    d.say("沒有 C2（Fig. 2.3.2(b)）：右擺短一點，b₂ = b₁ + a；本徵向量轉 θ，tan 2θ = 2a/(b₂ − b₁) = 2。")
    d.say("x₂(t) = sin 2θ·sin ω̄t·sin(Δωt/2) 的最大振幅只到 sin 2θ = 2/√5 = 0.8944——轉移不完全。")
    d.check("Modal 解析解 ＝ solve_ivp 數值積分", X[::10], Xo, tol=1e-7)
    d.check("x₁ = cos(Δωt/2)cos ω̄t、x₂ = sin(Δωt/2)sin ω̄t",
            X, np.column_stack([env[:, 0] * np.cos(wbar * ts), env[:, 1] * np.sin(wbar * ts)]), tol=1e-10)
    d.check("t = π/Δω = 10π：|x| = (0, 1)（能量全在右擺）", np.abs(x_tr), [0.0, 1.0], tol=1e-9)
    d.check("沒有 C2：本徵向量算的振幅 ＝ sin 2θ", amp, sin2th, tol=1e-12)
    d.check("第二種算法：長時間數值 max|x₂| ≈ sin 2θ", num_max, sin2th, tol=3e-3)

    @d.plot(size=(10, 3.7))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(ts, X[:, 0], color=PALETTE[0], lw=0.8, label="$x_1$")
        ax.plot(ts, X[:, 1], color=PALETTE[1], lw=0.8, label="$x_2$")
        for sgn in (1, -1):
            ax.plot(ts, sgn * env[:, 0], "--", color=PALETTE[0], lw=0.8)
            ax.plot(ts, sgn * env[:, 1], "--", color=PALETTE[1], lw=0.8)
        ax.axvline(float(t_tr), color="#888888", lw=0.8)
        ax.set_xlabel("t")
        ax.set_ylabel("位移")
        ax.set_title("C2 對稱：完全轉移（t = 10π）")
        ax.legend(loc="lower left", fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(ts, Xd[:, 0], color=PALETTE[0], lw=0.8, label="$x_1$")
        ax2.plot(ts, Xd[:, 1], color=PALETTE[1], lw=0.8, label="$x_2$")
        ax2.axhline(sin2th, ls="--", color=PALETTE[3], lw=0.8, label="$\\sin 2\\theta$")
        ax2.axhline(-sin2th, ls="--", color=PALETTE[3], lw=0.8)
        ax2.set_xlabel("t")
        ax2.set_title("沒有 C2：最多轉移 0.8944")
        ax2.legend(loc="lower left", fontsize=7)


@demo("2.3(a)", "組態空間：Lissajous 曲線與位能橢圓", pages="pp. 74–77")
def lissajous_on_potential(d, ratios=(sp.Rational(21, 20), sp.Rational(13, 10), sp.Integer(2)), npts=1500):
    res, ends, sa_axes, num_axes, exact_ok = {}, [], [], [], []
    for rho in ratios:
        a = SA.a_for_ratio(rho)
        cl = SA.closure(rho)
        tlj = float(cl["t_LJ"])
        ts = np.linspace(0, tlj, npts)
        x1, x2 = SA.lissajous(ts, rho)
        F = _fl(SA.quad_potential(a, 1))
        al, V = np.linalg.eigh(F)
        sa_axes.append([float(x) for x in SA.ellipse_axes(a, 1)])
        num_axes.append([1 / math.sqrt(al[0]), 1 / math.sqrt(al[1]), abs(V[0, 0]), abs(V[1, 0])])
        ends.append([x1[-1], x2[-1]])
        tp, tm = 2 * sp.pi, 2 * sp.pi / rho                      # ω₊ = 1、ω₋ = ρ 的週期
        tb = sp.Abs(tp * tm / (tm - tp))
        exact_ok.append(all(sp.simplify(e) == 0 for e in (cl["n_plus"] * tp - cl["t_LJ"], cl["n_minus"] * tm - cl["t_LJ"],
                                                           (cl["n_minus"] - cl["n_plus"]) * tb - cl["t_LJ"], tb - cl["t_beat"])))
        res[str(rho)] = dict(rho=rho, a=a, n_plus=cl["n_plus"], n_minus=cl["n_minus"], t_LJ=cl["t_LJ"], t_beat=cl["t_beat"],
                             beats=cl["beats"], F=F, axes=SA.ellipse_axes(a, 1), x1=x1, x2=x2)
    d.value("三種耦合", res)
    mid = ratios[len(ratios) // 2]
    tsm = np.linspace(0, float(SA.closure(mid)["t_LJ"]), 200)
    lj = np.column_stack(SA.lissajous(tsm, mid))
    ljn = SA.lissajous_numeric(tsm, mid)
    d.say("兩個一維振子 ＝ 一個二維振子：(2.3.9) V = ½xᵀ𝓕x 的等位線是主軸在 ±45° 的橢圓（C2 對稱），V = ½ 的半軸 1/√α±。")
    d.say("ω₊ = 1、b = 1，ω₋/ω₊ = ρ ⇔ a = (ρ² − 1)/2：ρ = 21/20、13/10、2 ⇒ a = 41/800、69/200、3/2。")
    d.say("從 (1, 0) 靜止放手：x₁,₂ = (cos t ± cos ρt)/2，在 (x₁, x₂) 平面畫出 Lissajous 曲線；純模就是沿主軸來回。")
    d.say("(2.3.11)–(2.3.13)：ω₊/ω₋ = n₊/n₋ ⇒ t_LJ = n₊t₊ = n₋t₋ = (n₋ − n₊)|t_BEAT|：40π（1 拍）、20π（3 拍）、2π（1 拍）。")
    d.say("書上筆誤：p. 77 印 ω₊ = 2π、ω₋ = π，應為 ω₊ = π、ω₋ = 2π——(+) 模是低頻的那一個（Fig. 2.3.7 的 0.5 Hz、1 Hz）。")
    d.check("三條曲線在 t_LJ 回到 (1, 0)（閉合）", ends, [[1.0, 0.0]] * len(ratios), tol=1e-9)
    d.check_true("(2.3.11)–(2.3.13) t_LJ = n₊t₊ = n₋t₋ = (n₋ − n₊)|t_BEAT|（sympy 精確）", all(exact_ok))
    d.check("位能橢圓半軸：numpy 對角化 𝓕 ＝ ellipse_axes；主軸在 ±45°",
            num_axes, [[x, y, 1 / math.sqrt(2), 1 / math.sqrt(2)] for x, y in sa_axes], tol=1e-9)
    d.check("第二種算法：Lissajous 閉式 ＝ 數值積分（中耦合一整圈）", lj, ljn, tol=1e-7)

    @d.plot(size=(11, 4.0))
    def _(fig):
        g = np.linspace(-1.15, 1.15, 161)
        G1, G2 = np.meshgrid(g, g)
        for i, r in enumerate(res.values()):
            ax = fig.add_subplot(1, 3, i + 1)
            F = r["F"]
            Vg = 0.5 * (F[0, 0] * G1 ** 2 + 2 * F[0, 1] * G1 * G2 + F[1, 1] * G2 ** 2)
            ax.contour(G1, G2, Vg, levels=(0.125, 0.5, 1.125), colors="#999999", linewidths=0.8)
            ax.plot(r["x1"], r["x2"], color=PALETTE[i], lw=0.6)
            ax.plot([-1.1, 1.1], [-1.1, 1.1], "--", color=PALETTE[3], lw=0.8)
            ax.plot([-1.1, 1.1], [1.1, -1.1], "--", color=PALETTE[4], lw=0.8)
            ax.set_aspect("equal")
            ax.set_xlim(-1.15, 1.15)
            ax.set_ylim(-1.15, 1.15)
            ax.set_xlabel("$x_1$")
            ax.set_ylabel("$x_2$")
            ax.set_title(f"$\\omega_-/\\omega_+={sp.latex(r['rho'])}$，{r['beats']} 拍", fontsize=10)


@demo("2.3(b)", "相空間：兩擺的相量鐘", pages="pp. 77–79")
def phasor_clocks(d, nu_plus=0.5, nu_minus=1.0, times=(0.0, 0.25, 0.5, 0.75, 1.0), tmax=2.0):
    wp, wm = TWO_PI * nu_plus, TWO_PI * nu_minus
    dw = wm - wp
    tt = np.asarray(times, float)
    Z = d.value("z₁, z₂（各時刻）", np.array([SA.phasors(t, (nu_plus, nu_minus)) for t in tt]))
    mags = d.value("|z₁|, |z₂|", np.abs(Z))
    A = np.array([[(wp ** 2 + wm ** 2) / 2, -(wm ** 2 - wp ** 2) / 2], [-(wm ** 2 - wp ** 2) / 2, (wp ** 2 + wm ** 2) / 2]])
    mod = SA.Modal(A, (1.0, 0.0))
    ts = d.value("t", np.linspace(0, tmax, 241))
    X, Vv = mod(ts), mod.velocity(ts)
    d.value("x(t)", X)
    Zt = np.array([SA.phasors(t, (nu_plus, nu_minus)) for t in ts])
    d.value("z(t)", Zt)
    inner = [i for i, t in enumerate(tt) if abs(math.sin(dw * t / 2)) > 1e-9]
    vp, vm = (Vv[:, 0] + Vv[:, 1]) / wp, (Vv[:, 0] - Vv[:, 1]) / wm
    d.say("相量（p. 78）：𝒞 = Ce^{−iωt}，實部 ＝ 位置、虛部 ＝ v/ω；在複數平面上順時針轉。")
    d.say("Fig. 2.3.7：ν₊ = ½ Hz、ν₋ = 1 Hz；從 x = (1, 0) 放手 ⇒ z₁,₂ = (e^{−iω₊t} ± e^{−iω₋t})/2。")
    d.say("t = 0, ¼, ½, ¾, 1 s：|z₁| = 1, 0.9239, 0.7071, 0.3827, 0；|z₂| = 0, 0.3827, 0.7071, 0.9239, 1——能量由左擺流到右擺。")
    d.say("z₁ = −i cot(Δωt/2)·z₂：x₁ 的相量順時針領先 90°；落後的那一個從領先的那一個收能量。")
    d.check("|z₁| = |cos(Δωt/2)|、|z₂| = |sin(Δωt/2)|", mags,
            np.column_stack([np.abs(np.cos(dw * tt / 2)), np.abs(np.sin(dw * tt / 2))]), tol=1e-12)
    d.check("z₁ = −i cot(Δωt/2)·z₂（相差 90°）", Z[inner, 0], -1j / np.tan(dw * tt[inner] / 2) * Z[inner, 1], tol=1e-12)
    d.check("第二種算法：Re z ＝ 位置 x(t)（Modal 解析解）", Zt.real, X, tol=1e-9)
    d.check("Im z ＝ 各模的 v/ω 之和（Modal 速度）", Zt.imag, np.column_stack([(vp + vm) / 2, (vp - vm) / 2]), tol=1e-9)

    @d.plot(size=(10, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _unit_circle(ax)
        for i, t in enumerate(tt):
            c = PALETTE[i % len(PALETTE)]
            for j, mk in ((0, "o"), (1, "s")):
                z = Z[i, j]
                ax.annotate("", xy=(z.real, z.imag), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=c, lw=1.2))
                ax.plot(z.real, z.imag, mk, color=c, ms=5)
            ax.plot([], [], "-", color=c, label=f"t = {t:g} s")
        ax.plot([], [], "o", color="k", ms=4, label="$z_1$")
        ax.plot([], [], "s", color="k", ms=4, label="$z_2$")
        ax.set_xlim(-1.15, 1.15)
        ax.set_ylim(-1.15, 1.15)
        ax.set_xlabel("Re z（位置）")
        ax.set_ylabel("Im z（v/ω）")
        ax.legend(fontsize=6, loc="upper left", ncol=2)
        ax.set_title("相量鐘（順時針）")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(ts, X[:, 0], color=PALETTE[0], label="$x_1 = \\mathrm{Re}\\, z_1$")
        ax2.plot(ts, X[:, 1], color=PALETTE[1], label="$x_2 = \\mathrm{Re}\\, z_2$")
        ax2.plot(ts, np.abs(Zt[:, 0]), "--", color=PALETTE[0], lw=0.8, label="$|z_1|$")
        ax2.plot(ts, np.abs(Zt[:, 1]), "--", color=PALETTE[1], lw=0.8, label="$|z_2|$")
        ax2.set_xlabel("t (s)")
        ax2.legend(fontsize=7, loc="lower left")
        ax2.set_title("位置與相量長度")


# =============================================================================
# §2.4–2.5 不可約表示、部分解題
# =============================================================================
@demo("2.4", "C2 不可約表示：3×3 表示約化成 D+、D+、D−", pages="pp. 79–82")
def c2_irreps_reduction_3x3(d):
    chars, OR = SA.C2_CHARS, SA.O_R3
    to_c2, from_c2 = {"1": "1", "R": "r"}, {"1": "1", "r": "R"}
    hom = all(chars[al][g] * chars[al][h] == chars[al][from_c2[SA.C2_TABLE[(to_c2[g], to_c2[h])]]]
              for al in chars for g in ("1", "R") for h in ("1", "R"))
    Pr = SA.rep_projectors(SA.O_REP3, chars)
    Pm = SA.c2_projectors(OR)
    d.value("𝒪(R)", OR)
    d.value("𝒪(𝒫⁺)、𝒪(𝒫⁻)", (Pr["+"], Pr["-"]))
    T = d.value("T（(2.4.7)）", SA.T3)
    red = d.value("T†𝒪(R)T", sp.simplify(T.H * OR * T))
    f = d.value("重複頻率 f", SA.multiplicities(SA.O_REP3, chars))
    d.say("(2.4.1)–(2.4.2)：1 = 𝒫⁺ + 𝒫⁻、R = 𝒫⁺ − 𝒫⁻；Table 2.4.1：D⁺ = (1, 1)、D⁻ = (1, −1)，(2.4.4) D(g)D(g') = D(gg')。")
    d.say("(2.4.5) 一個 3×3 的 𝒪(R)（第 1、3 分量對調）；(2.4.6) 𝒪(𝒫^α) = ½Σ_g D^α(g)*𝒪(g)，也可由最小方程連乘得到。")
    d.say("(2.4.7)：取 𝒪(𝒫⁺) 的第 1、2 行與 𝒪(𝒫⁻) 的第 1 行各自歸一當 T 的三行；(2.4.8) T†𝒪(R)T = diag(1, 1, −1)。")
    d.say("(2.4.10)：3×3 表示 ＝ D⁺ ⊕ D⁺ ⊕ D⁻；重複頻率 f^α = ½Σ_g D^α(g)*χ(g) = 2、1（χ = 跡 = 3、1）。")
    d.check_true("(2.4.4) D^α(g)D^α(g') = D^α(gg')（C2 的 8 個乘積）", hom)
    d.check("(2.4.6) 特徵標公式 ＝ 最小方程 R² − 1 = 0 的投影算符", Pr["+"].row_join(Pr["-"]), Pm[1].row_join(Pm[-1]))
    d.check("(2.4.8) T†𝒪(R)T = diag(1, 1, −1)", red, sp.diag(1, 1, -1))
    d.check("重複頻率 f⁺ = 2、f⁻ = 1 ＝ 投影算符的跡（秩）", [f["+"], f["-"]], [Pr["+"].trace(), Pr["-"].trace()])
    d.check("(2.4.1)–(2.4.2) 1 = 𝒫⁺ + 𝒫⁻、𝒪(R) = 𝒫⁺ − 𝒫⁻", (Pr["+"] + Pr["-"]).row_join(Pr["+"] - Pr["-"]), sp.eye(3).row_join(OR))

    @d.plot(size=(10, 4.0))
    def _(fig):
        for i, (M, lab) in enumerate(((OR, "(2.4.5) $O(R)$"), (Pr["+"], "(2.4.6) $O(P^+)$"), (Pr["-"], "$O(P^-)$"))):
            _mat_heat(fig.add_subplot(1, 3, i + 1), _fl(M), lab)


@demo("2.5", "部分約化：三個擺（中間的較重）", pages="pp. 82–84")
def three_pendulums_partial(d, m=1, M=2, k=1, l=1, g=1):
    kw = dict(m=m, M=M, k=k, l=l, g=g)
    Ac = d.value("𝒜（(2.5.1c)）", SA.accel3(**kw))
    a, A_, b = sp.S(k) / (sp.S(m) * sp.S(l) ** 2), sp.S(k) / (sp.S(M) * sp.S(l) ** 2), sp.S(g) / sp.S(l)
    red = d.value("T†𝒜T（(2.5.3)，更正）", SA.reduce3(**kw))
    want = sp.Matrix([[a + b, -sp.sqrt(2) * a, 0], [-sp.sqrt(2) * A_, 2 * A_ + b, 0], [0, 0, a + b]])
    blk = sorted(red[:2, :2].eigenvals().keys(), key=float)
    w2 = d.value("ω²（由小到大）", SA.omega2_3(**kw))
    d.value("ω", [math.sqrt(float(x)) for x in w2])
    vecs = {b: sp.Matrix([1, 1, 1]), b + a + 2 * A_: sp.Matrix([1, -2 * sp.S(m) / M, 1]), a + b: sp.Matrix([1, 0, -1])}
    d.value("本徵向量 {ω²: v}", vecs)
    d.say("Fig. 2.5.1：三擺，中間的質量 M，兩根彈簧；(2.5.1c) a = k/mℓ²、A = k/Mℓ²、b = g/ℓ；本系列 m = 1、M = 2 ⇒ a = 1、A = ½、b = 1。")
    d.say("對稱只有左右對調 R（C2），T = (2.4.7)：T†𝒜T = 2×2 ⊕ 1×1（(2.5.3)）——只能部分約化。")
    d.say("書上筆誤：(2.5.3) 的 (2,2) 元印 A + b，應為 2A + b（它就是 ⟨2|𝒜|2⟩）。")
    d.say("奇模 (1, 0, −1)：ω² = a + b = 2；偶的 2×2 還要自己解：b = 1（(1,1,1)，一起擺）與 b + a + 2A = 3（(1, −2m/M, 1)）。")
    d.say("ω = 1.0000、1.4142、1.7321；f⁺ = 2 的 (+) 子空間裡，對稱不夠大就分不開兩個模。")
    d.check("(2.5.3) T†𝒜T（(2,2) 元 2A + b）", red, want)
    d.check("2×2 塊的本徵值 b、b + a + 2A", blk, sorted([b, b + a + 2 * A_], key=float))
    d.check("第二種算法：numpy 對角化整個 3×3", np.sort(np.linalg.eigvals(_fl(Ac)).real), sorted(float(x) for x in w2), tol=1e-10)
    d.check_true("三個本徵向量 (1,1,1)、(1,−2m/M,1)、(1,0,−1)",
                 all(sp.simplify(Ac * v - lam * v).is_zero_matrix for lam, v in vecs.items()))

    @d.plot(size=(9.5, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        x = np.arange(1, 4)
        for i, (lam, v) in enumerate(sorted(vecs.items(), key=lambda kv: float(kv[0]))):
            vv = _fl(v).ravel()
            ax.bar(x + (i - 1) * 0.25, vv / np.abs(vv).max(), 0.22, color=PALETTE[i],
                   label=f"$\\omega^2$ = {_frac(float(lam))}")
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(["擺 1 (m)", "擺 2 (M)", "擺 3 (m)"])
        ax.set_ylabel("模形（歸一到最大 1）")
        ax.legend(fontsize=7)
        ax.set_title("三個簡正模")
        ax2 = fig.add_subplot(1, 2, 2)
        for i, x2 in enumerate(w2):
            ax2.hlines(math.sqrt(float(x2)), 0, 1, color=PALETTE[i], lw=2)
            ax2.text(1.05, math.sqrt(float(x2)), f"$\\omega$ = {math.sqrt(float(x2)):.4f}", va="center", fontsize=8)
        ax2.set_xlim(0, 1.8)
        ax2.set_xticks([])
        ax2.set_ylabel("$\\omega$")
        ax2.set_title("頻率")


# =============================================================================
# §2.6 C3
# =============================================================================
@demo("2.6", "C3 環：單位根、投影算符與簡正模", pages="pp. 84–91")
def c3_ring_projectors_and_modes(d, a=1, b=1, tmax=12.0):
    Rr = d.value("𝓡(r)（(2.6.7)）", SA.cyclic_rep(3))
    A = d.value("𝒜（(2.6.1)）", SA.ring_matrix(3, a, b))
    Pmin, Pch = SA.cn_projectors_minimal(3), SA.cn_projectors_char(3)
    d.value("𝒫^{k₃}", Pch)
    d.value("特徵標表 (2.6.5)", SA.cn_char_table(3))
    eps = d.value("單位根 ε^k", [SA.eps(3, k) for k in range(3)])
    W = d.value("T 的三行 |k₃⟩", np.column_stack([SA.wave_vector(3, k) for k in range(3)]))
    DR = W.conj().T @ _cx(Rr) @ W
    DA = W.conj().T @ _fl(A) @ W
    w1, w2 = math.sqrt(b), math.sqrt(3 * a + b)
    d.value("ω（b、3a+b 開根號）", (w1, w2, w2))
    ts = d.value("t", np.linspace(0, tmax, 361))
    X = d.value("拍 x(t)（x(0) = (√3, 0, 0)）", SA.Modal(A, (math.sqrt(3), 0.0, 0.0))(ts))
    c1, c2 = np.cos(w1 * ts), np.cos(w2 * ts)
    Xf = np.column_stack([(c1 + 2 * c2), (c1 - c2), (c1 - c2)]) / math.sqrt(3)
    d.say("三個擺排成一圈（(2.6.1)，a = b = 1）：轉 120° 的 r 滿足 r³ = 1，(2.6.2) 是 C3 的表。")
    d.say("r³ − 1 = (r − 1)(r − ε)(r − ε*) = 0，ε = e^{2πi/3} = −½ + (√3/2)i：(2.6.3) 三個 𝒫 用 (2.3.2) 連乘或 (2.6.6b) 特徵標都一樣。")
    d.say("(2.6.9)：T†𝓡(r)T = diag(1, ε, ε*)，同一個 T 把 𝒜 對角化成 diag(b, 3a+b, 3a+b) ⇒ ω = 1、2、2（簡併來自還沒用上的反射）。")
    d.say("(2.6.4) 是譜分解 g = Σ D(g)𝒫（書上筆誤：p. 87 說 spectral decomposition (2.6.3)，應為 (2.6.4)）。")
    d.say("拍（p. 91）：x(0) = (√3, 0, 0) = |e₁⟩ + √2|e_Re⟩ ⇒ x₁ = (cos t + 2cos 2t)/√3、x₂ = x₃ = (cos t − cos 2t)/√3。")
    d.check("(2.3.2) 連乘 ＝ (2.6.6b) 特徵標和（三個 𝒫）", sp.Matrix.hstack(*[Pmin[k] for k in range(3)]),
            sp.Matrix.hstack(*[Pch[k] for k in range(3)]))
    d.check("第二種算法：𝒫^{k₃} ＝ |k₃⟩⟨k₃|（numpy 外積）", np.hstack([SA.to_np(Pch[k]) for k in range(3)]),
            np.hstack([np.outer(W[:, k], W[:, k].conj()) for k in range(3)]), tol=1e-12)
    d.check("(2.6.9) T†𝓡(r)T = diag(1, ε, ε*)", DR, np.diag([complex(e) for e in eps]), tol=1e-12)
    d.check("T†𝒜T = diag(b, 3a+b, 3a+b)", DA, np.diag([b, 3 * a + b, 3 * a + b]), tol=1e-12)
    d.check("拍：Modal ＝ (cos t + 2cos 2t)/√3、(cos t − cos 2t)/√3", X, Xf, tol=1e-10)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _unit_circle(ax)
        labs = ["$\\varepsilon^0 = 1$", "$\\varepsilon$", "$\\varepsilon^* = \\varepsilon^2$"]
        for k, e in enumerate(eps):
            z = complex(e)
            ax.plot(z.real, z.imag, "o", color=PALETTE[k], ms=9)
            ax.annotate(labs[k], (z.real, z.imag), textcoords="offset points", xytext=(8, 6 if z.imag >= 0 else -14), fontsize=9)
        ax.set_xlim(-1.4, 1.6)
        ax.set_ylim(-1.3, 1.3)
        ax.set_title("$r^3 = 1$ 的三個根 ＝ $D^{k_3}(r)$")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(ts, X[:, 0], color=PALETTE[0], label="$x_1$")
        ax2.plot(ts, X[:, 1], "--", color=PALETTE[1], label="$x_2 = x_3$")
        ax2.set_xlabel("t")
        ax2.set_ylabel("位移")
        ax2.legend(loc="upper right", fontsize=7)
        ax2.set_title("$|e_1\\rangle+\\sqrt{2}|e_{Re}\\rangle$ 的拍")


# =============================================================================
# §2.7 C_n 與一維晶格
# =============================================================================
@demo("2.7", "Cn 擺環的頻譜：ω² = b + 2a(1 − cos k)", pages="pp. 91–95")
def cn_ring_spectrum(d, n=6, a=1, b=0):
    w2x = d.value("ω²(k_n)，k = 0..n−1（精確）", SA.ring_omega2(n, a, b))
    w2 = np.array([float(x) for x in w2x])
    d.value("ω", np.sqrt(w2))
    A = _fl(SA.ring_matrix(n, a, b))
    W = d.value("|k_n⟩（行）", np.column_stack([SA.wave_vector(n, k) for k in range(n)]))
    kn = TWO_PI * np.arange(n) / n
    ks = [k for k in range(1, n) if 2 * k < n]
    Cw = np.column_stack([SA.cos_wave(n, k) for k in ks] + [SA.sin_wave(n, k) for k in ks])
    Cw2 = np.concatenate([w2[ks], w2[ks]])
    p271 = d.value("習題 2.7.1(e) ω（n = 4、5、8）", {m: np.array([float(x) for x in SA.problem_271(m)]) for m in (4, 5, 8)})
    d.say("n 個擺成環（(2.7.1)）：對稱群 C_n，(2.7.2) 不可約表示 D^{k_n}(r) = e^{ik_n}，k_n = 2πk/n。")
    d.say("(2.7.3)：|k_n⟩ = 𝒫^{k_n}|1⟩√n 的分量 e^{−ik_n p}/√n——不必解任何方程，對稱就給出全部本徵向量。")
    d.say("(2.7.4)：𝒜|k_n⟩ = [b + 2a(1 − cos k_n)]|k_n⟩；n = 6、a = 1、b = 0：ω² = 0, 1, 3, 4, 3, 1，ω = 0, 1, 1.7321, 2, 1.7321, 1。")
    d.say("Fig. 2.7.3：正 n 邊形頂點的水平座標 2a(1 − cos k_n) + b 就是能階；±k 兩兩簡併，(2.7.5) 的 cos／sin 駐波是實的組合。")
    d.check("第二種算法：numpy 對角化 n×n 的 𝒜", np.sort(np.linalg.eigvalsh(A)), np.sort(w2), tol=1e-12)
    d.check("(2.7.3)–(2.7.4) 𝒜|k_n⟩ = ω²(k_n)|k_n⟩（每個 k）", A @ W, W * w2, tol=1e-12)
    d.check("|k_n⟩ 正交歸一（W†W = 1）", W.conj().T @ W, np.eye(n), tol=1e-12)
    d.check("(2.7.5) cos／sin 駐波也是本徵向量", A @ Cw, Cw * Cw2, tol=1e-12)
    d.check("習題 2.7.1(e)：ω = 2 sin(πk/n)（n = 4、5、8）", np.concatenate([p271[m] for m in (4, 5, 8)]),
            np.concatenate([2 * np.abs(np.sin(np.pi * np.arange(m) / m)) for m in (4, 5, 8)]), tol=1e-12)

    @d.plot(size=(10, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        th = np.linspace(0, TWO_PI, 181)
        cx = 2 * a + b
        ax.plot(cx - 2 * a * np.cos(th), 2 * a * np.sin(th), color="#bbbbbb", lw=0.8)
        px, py = cx - 2 * a * np.cos(kn), 2 * a * np.sin(kn)
        ax.plot(np.append(px, px[0]), np.append(py, py[0]), "-o", color=PALETTE[0], ms=5)
        for x, y, k in zip(px, py, range(n)):
            ax.plot([x, x], [y, -2.6 * a], ":", color="#888888", lw=0.8)
            ax.annotate(f"k={k}", (x, y), textcoords="offset points", xytext=(4, 4), fontsize=7)
        ax.plot(w2, np.full(n, -2.6 * a), "s", color=PALETTE[1], ms=6, label="$\\omega^2$ 能階")
        ax.set_aspect("equal")
        ax.set_xlabel("$\\omega^2 = b + 2a(1-\\cos k_n)$")
        ax.set_yticks([])
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title(f"Fig. 2.7.3：$C_{{{n}}}$ 的 n 邊形投影")
        ax2 = fig.add_subplot(1, 2, 2)
        kc = np.linspace(-math.pi, math.pi, 301)
        ax2.plot(kc, np.sqrt(b + 2 * a * (1 - np.cos(kc))), color="#999999", lw=1, label="連續 $\\omega(k)$")
        kb = TWO_PI * np.array(SA.brillouin(n)) / n
        ax2.plot(kb, np.sqrt(b + 2 * a * (1 - np.cos(kb))), "o", color=PALETTE[0], label=f"n = {n}")
        ax2.set_xlabel("$k_n$")
        ax2.set_ylabel("$\\omega$")
        ax2.legend(fontsize=7)
        ax2.set_title("頻率對波數")


@demo("2.7", "色散、第一 Brillouin 區與混疊", pages="pp. 95–97")
def dispersion_brillouin_alias(d, n=24, a=1.0, n_alias=5, ks_alias=(2, 7, -3), kseries=0.2):
    ks = d.value("第一 Brillouin 區的 k", np.array(SA.brillouin(n)))
    kk = TWO_PI * ks / n
    w = d.value("ω(k_n)", SA.dispersion(kk, a, 0))
    kc = np.linspace(-math.pi, math.pi, 401)
    wc = d.value("連續 ω(k)", SA.dispersion(kc, a, 0))
    vg = np.gradient(wc, kc)
    pos = (kc > 0.05) & (kc < math.pi - 0.05)
    ser = d.value("小 k 級數 √a k − √a k³/24", float(SA.dispersion_series(kseries, a)))
    ex = float(SA.dispersion(np.array([kseries]), a, 0)[0])
    vals = d.value("混疊：各 k 在 5 個擺上的值", np.array([SA.alias_values(n_alias, k) for k in ks_alias]))
    al = d.value("alias(n, k)", [SA.alias(n_alias, k) for k in ks_alias])
    d.value("書上的開區間只含幾個整數", sum(1 for k in range(-n, n + 1) if -n / 2 < k < n / 2))
    d.say("(2.7.6)：b = 0 時 ω(k) = √(2a(1 − cos k)) = 2√a sin(k/2)；小 k：√a k − √a k³/24，相速度 √a（= 1）。")
    d.say("n = 24（Fig. 2.7.4）：24 個點落在同一條色散曲線上；群速度 dω/dk = √a cos(k/2) 在 Brillouin 邊界降到 0。")
    d.say("(2.7.7)：k 與 k ± Nn 給同一個表示——第一 Brillouin 區 −n/2 < k ≤ n/2（n 偶）、|k| ≤ (n−1)/2（n 奇），各 n 個。")
    d.say("書上筆誤：p. 96 兩端都寫 <，n 偶時只剩 n − 1 個整數。")
    d.say("混疊（Fig. 2.7.5）：n = 5 時 k = 2、7、−3 三條連續餘弦穿過同樣五個點 1, −0.8090, 0.3090, 0.3090, −0.8090——只讀得到 k mod n。")
    d.check("(2.7.6) √(2a(1 − cos k)) = 2√a|sin(k/2)|", w, 2 * math.sqrt(a) * np.abs(np.sin(kk / 2)), tol=1e-12)
    d.check("小 k 級數 ≈ 精確值（差是 k⁵ 階）", ser, ex, tol=1e-5)
    d.check("第二種算法：群速度數值微分 ＝ √a cos(k/2)", vg[pos], math.sqrt(a) * np.cos(kc[pos] / 2), tol=2e-3)
    d.check_true("Brillouin 區正好 n 個整數，mod n 各不相同", len(ks) == n and sorted(int(k) % n for k in ks) == list(range(n)))
    d.check("混疊：各 k 的值都一樣 ＝ cos(2π·alias·p/n)", vals,
            np.tile(np.cos(TWO_PI * al[0] * np.arange(n_alias) / n_alias), (len(ks_alias), 1)), tol=1e-12)
    d.check_true("alias(n, k) 全部化成同一個 k", len(set(al)) == 1)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(kc, wc, color="#999999", lw=1, label="$2\\sqrt{a}\\,|\\sin(k/2)|$")
        ax.plot(kk, w, "o", color=PALETTE[0], ms=4, label=f"n = {n}")
        ax.plot(kc, math.sqrt(a) * np.abs(kc), "--", color=PALETTE[1], lw=0.8, label="$\\sqrt{a}\\,|k|$")
        ax.plot(kc[pos], vg[pos], ":", color=PALETTE[2], label="群速度")
        ax.set_ylim(0, 2.3 * math.sqrt(a))
        ax.set_xlabel("k")
        ax.set_ylabel("$\\omega$")
        ax.legend(fontsize=7, loc="upper center")
        ax.set_title("色散（Fig. 2.7.4）")
        ax2 = fig.add_subplot(1, 2, 2)
        xs = np.linspace(0, n_alias, 400)
        for i, k in enumerate(ks_alias):
            ax2.plot(xs, np.cos(TWO_PI * k * xs / n_alias), color=PALETTE[i], lw=1, label=f"k = {k}")
        ax2.plot(np.arange(n_alias), vals[0], "ko", ms=6, label="五個擺")
        ax2.set_xlabel("擺的位置 p")
        ax2.legend(fontsize=7, loc="lower right", ncol=2)
        ax2.set_title("混疊（Fig. 2.7.5）")


@demo("2.7A", "對稱破缺：C24 → C12 的聲學帶、光學帶與能隙", pages="pp. 97–100")
def broken_symmetry_bands(d, n=24, abar=1.5, alow=0.5, b=0.0):
    Ab = SA.broken_ring_matrix(n, abar, alow, b)
    ev = d.value("24×24 數值 ω²", np.sort(np.linalg.eigvalsh(Ab)))
    m = n // 2
    kk = d.value("C12 的 k", TWO_PI * np.array(SA.brillouin(m)) / m)
    ac, op = SA.broken_bands(kk, abar, alow, b)
    d.value("聲學帶、光學帶 ω²(k)", (ac, op))
    blk = np.array([np.linalg.eigvalsh(SA.broken_block(k, abar, alow, b)) for k in kk])
    soft, hard = SA.broken_standing(n)
    d.value("k = π 的駐波（軟、硬）", (soft, hard))
    kc = np.linspace(-math.pi, math.pi, 301)
    acc, opc = SA.broken_bands(kc, abar, alow, b)
    aavg = (abar + alow) / 2
    fold = (b + 2 * aavg * (1 - np.cos(kc / 2)), b + 2 * aavg * (1 + np.cos(kc / 2)))
    p273 = SA.problem_273()
    p273_bands = np.sort(np.concatenate([[x, y] for x, y in p273["bands"].values()]))
    d.value("習題 2.7.3（C8 → C4，ā = 1.2、a̲ = 0.8）的 ω²", p273_bands)
    d.say("每隔一條彈簧變軟（(2.7.8)：a̲ = ½、ā = 3/2、b = 0）：C24 → C12，單位格變成兩個擺。")
    d.say("(2.7.9)：每個 C12 波數 k 剩一個 2×2（偶、奇格點）；(2.7.10) ω² = b + ā + a̲ ∓ √(ā² + a̲² + 2āa̲ cos k) = 2 ∓ √(5/2 + (3/2)cos k)。")
    d.say("書上筆誤：(2.7.9)–(2.7.10) 對角元少了 b（書上的圖都取 b = 0）。")
    d.say("聲學帶 ω² ∈ [0, 1]、光學帶 [3, 4]；C24 在 k = π 的二重 ω² = 2 裂成 2a̲ = 1 與 2ā = 3——能隙打開。")
    d.say("兩個駐波（〔注 5〕）：(1, −1, −1, 1, …) 只拉軟彈簧（ω² = 2a̲），(1, 1, −1, −1, …) 只拉硬彈簧（ω² = 2ā）。")
    d.check("(2.7.10) 公式 ＝ 24×24 數值對角化", np.sort(np.concatenate([ac, op])), ev, tol=1e-10)
    d.check("(2.7.9) 每個 k 的 2×2 本徵值 ＝ (2.7.10)", blk, np.column_stack([ac, op]), tol=1e-12)
    d.check("k = π 駐波：𝒜·軟 = (2a̲ + b)·軟、𝒜·硬 = (2ā + b)·硬",
            np.concatenate([Ab @ soft - (2 * alow + b) * soft, Ab @ hard - (2 * abar + b) * hard]), np.zeros(2 * n), tol=1e-12)
    d.check("能隙：聲學帶頂 2·min + b、光學帶底 2·max + b", [ac.max(), op.min()],
            [2 * min(abar, alow) + b, 2 * max(abar, alow) + b], tol=1e-12)
    d.check("習題 2.7.3：C8 → C4 的公式 ＝ 數值", p273_bands, np.sort(p273["numeric"]), tol=1e-9)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.axhspan(ac.max(), op.min(), color="#eeeeee", label="能隙")
        ax.plot(kc, acc, color=PALETTE[0], label="聲學帶")
        ax.plot(kc, opc, color=PALETTE[1], label="光學帶")
        ax.plot(kc, fold[0], "--", color="#999999", lw=0.8, label=f"$C_{{{n}}}$（摺疊）")
        ax.plot(kc, fold[1], "--", color="#999999", lw=0.8)
        ax.plot(kk, ac, "o", color=PALETTE[0], ms=4)
        ax.plot(kk, op, "o", color=PALETTE[1], ms=4)
        ax.set_xlabel(f"$C_{{{m}}}$ 的波數 k")
        ax.set_ylabel("$\\omega^2$")
        ax.legend(fontsize=7, loc="center left")
        ax.set_title("能帶（Fig. 2.7.7）")
        ax2 = fig.add_subplot(1, 2, 2)
        p = np.arange(n)
        ax2.stem(p, soft + 0.3, linefmt="C0-", markerfmt="C0o", basefmt="C0:", bottom=0.3, label=f"只拉軟彈簧（$\\omega^2$ = {2 * alow + b:g}）")
        ax2.stem(p, hard - 0.3, linefmt="C3-", markerfmt="C3s", basefmt="C3:", bottom=-0.3, label=f"只拉硬彈簧（$\\omega^2$ = {2 * abar + b:g}）")
        ax2.set_xlabel("格點 p")
        ax2.set_yticks([])
        ax2.set_ylim(-0.6, 0.75)
        ax2.legend(fontsize=7, loc="upper right")
        ax2.set_title("k = π 的兩個駐波")


@demo("2.7B", "奔馳波：駐波比與包絡", pages="pp. 100–102")
def galloping_wave_envelope(d, cases=((1.2, 0.6), (1.0, 0.9)), nt=10, nx=241):
    x = d.value("x", np.linspace(0, TWO_PI, nx))
    tt = TWO_PI * np.arange(nt) / nt
    xd = np.linspace(0, TWO_PI, 4001)
    out, env_chk, mm, mm_want, ratios, swrs = [], [], [], [], [], []
    for I_, R_ in cases:
        D = SA.swr(sp.nsimplify(I_), sp.nsimplify(R_))
        env = SA.gallop_envelope(x, I_, R_)
        psi = np.array([SA.gallop_psi(x, t, I_, R_) for t in tt])
        mag = np.abs(SA.gallop_psi(xd, 0.37, I_, R_))
        out.append(dict(I=I_, R=R_, SWR=D, envelope=env, re_psi=psi.real))
        env_chk.append((env, np.abs(psi[3])))
        mm.append([mag.max(), mag.min()])
        mm_want.append([I_ + R_, I_ - R_])
        ratios.append(mag.min() / mag.max())
        swrs.append(float(D))
    d.value("兩種奔馳波", out)
    d.say("(2.7.12)：ψ = (Ie^{ikx} + Re^{−ikx})e^{−iωt}——R = 0 是行波，R = I 是駐波，中間就是「奔馳波」。")
    d.say("(2.7.14)：|ψ| = [I² + R² + 2IR cos 2kx]^{1/2} 不隨時間變，極大 I + R、極小 I − R。")
    d.say("(2.7.13)：駐波比 Δ = (I − R)/(I + R) = 極小/極大；(a) I = 1.2、R = 0.6：Δ = 1/3；(b) I = 1、R = 0.9：Δ = 1/19。")
    d.say("書上筆誤：p. 102 文字把 SWR 說成極大對極小，應為極小對極大。")
    d.say("圖中一週期 10 個時刻的 Re ψ 疊在包絡 ±|ψ| 裡：Δ 越小越像駐波，波峰在包絡的窄處「奔跑」。")
    d.check("(2.7.14) 包絡 ＝ |ψ(x, t)|（直接算 (2.7.12)）", np.concatenate([e for e, _ in env_chk]),
            np.concatenate([p for _, p in env_chk]), tol=1e-12)
    d.check("包絡極大 I + R、極小 I − R（密格點數值）", mm, mm_want, tol=1e-9)
    d.check("第二種算法：Δ = (I − R)/(I + R) ＝ 數值 |ψ|min/|ψ|max", swrs, ratios, tol=1e-9)

    @d.plot(size=(10, 3.7))
    def _(fig):
        import matplotlib.cm as cm
        for i, c in enumerate(out):
            ax = fig.add_subplot(1, 2, i + 1)
            for j, row in enumerate(c["re_psi"]):
                ax.plot(x, row, color=cm.viridis(j / max(nt - 1, 1)), lw=0.8)
            ax.plot(x, c["envelope"], "k", lw=1.6, label="$\\pm|\\psi|$")
            ax.plot(x, -c["envelope"], "k", lw=1.6)
            ax.set_xlabel("kx")
            ax.set_ylabel("Re $\\psi$")
            ax.legend(loc="upper right", fontsize=7)
            ax.set_title(f"I = {c['I']:g}、R = {c['R']:g}：SWR = {c['SWR']}", fontsize=10)


@demo("2.7B", "奔馳波的零點速度：在 cΔ 與 c/Δ 之間", pages="pp. 102–104")
def galloping_zero_velocity(d, deltas=(1 / 3, 1 / 19), swr_list=(1, 0.5, 0.1, 0, -0.1, -0.5, -1), nt=60, h=1e-6):
    tv = np.linspace(0, math.pi, 361)
    vcurves = d.value("v(t)/c（各 Δ）", {D: np.array([SA.zero_velocity(t, D) for t in tv]) for D in deltas})
    v_num, v_for, re0 = [], [], []
    for D in deltas:
        I_, R_ = (1 + D) / 2, (1 - D) / 2
        for t0 in (0.2, 0.7, 1.2, 1.5):
            zs = SA.gallop_zeros(t0, D)
            z0 = zs[np.argmin(np.abs(zs - math.pi))]
            zp, zm = SA.gallop_zeros(t0 + h, D), SA.gallop_zeros(t0 - h, D)
            zp, zm = zp[np.argmin(np.abs(zp - z0))], zm[np.argmin(np.abs(zm - z0))]
            v_num.append((zp - zm) / (2 * h))
            v_for.append(SA.zero_velocity(t0, D))
            re0.extend(np.real(SA.gallop_psi(zs, t0, I_, R_)))
    ends = [[SA.zero_velocity(0.0, D), SA.zero_velocity(math.pi / 2, D)] for D in deltas]
    tt = np.linspace(0, TWO_PI, nt)
    traj = d.value("Fig. 2.7.9 的零點軌跡 {Δ: [(x, t)]}",
                   {D: np.array([(z, t) for t in tt for z in SA.gallop_zeros(t, D)]) for D in swr_list})
    d.value("v 的範圍 [v(0), v(π/2)]", ends)
    d.say("Re ψ 的零點（I = (1+Δ)/2、R = (1−Δ)/2）：tan kx = −cot ωt/Δ（p. 104）。")
    d.say("零點速度 v = cΔ/(Δ² sin²ωt + cos²ωt)（習題 2.7.2）：ωt = 0 時最慢 cΔ，ωt = π/2 時最快 c/Δ。")
    d.say("(a) Δ = 1/3：0.3333c–3c；(b) Δ = 1/19：0.0526c–19c——零點一下子爬、一下子衝，所以叫「奔馳」。")
    d.say("Fig. 2.7.9：Δ = 1 行波（等速直線）、Δ = 0 駐波（零點不動）、Δ < 0 往反方向奔馳。")
    d.say("§2.7C：C_n 的表示理論本身就是 Fourier 分析；這些波都是 |k⟩ 與 |−k⟩ 的組合。")
    d.check("第二種算法：v 公式 ＝ 零點位置的數值微分", v_num, v_for, tol=1e-6)
    d.check("零點真的是 Re ψ = 0（代回 (2.7.12)）", np.array(re0), np.zeros(len(re0)), tol=1e-12)
    d.check("v 的範圍：v(0) = cΔ、v(π/2) = c/Δ", ends, [[D, 1 / D] for D in deltas], tol=1e-12)

    @d.plot(size=(10.5, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        gap = TWO_PI * 1.25
        for i, D in enumerate(swr_list):
            pts = traj[D]
            ax.plot(pts[:, 0] + i * gap, pts[:, 1], ".", color=PALETTE[i % len(PALETTE)], ms=2)
            ax.text(i * gap + math.pi, TWO_PI * 1.04, f"Δ={D:g}", ha="center", fontsize=7)
        ax.set_xticks([])
        ax.set_ylim(0, TWO_PI * 1.12)
        ax.set_xlabel("各小格：x ∈ [0, 2π)")
        ax.set_ylabel("ct")
        ax.set_title("Fig. 2.7.9：零點軌跡")
        ax2 = fig.add_subplot(1, 2, 2)
        for i, D in enumerate(deltas):
            ax2.semilogy(tv, vcurves[D], color=PALETTE[i], label=f"Δ = {D:.4g}")
            ax2.axhline(D, ls=":", color=PALETTE[i], lw=0.8)
            ax2.axhline(1 / D, ls=":", color=PALETTE[i], lw=0.8)
        ax2.set_xlabel("$\\omega t$")
        ax2.set_ylabel("v / c")
        ax2.legend(fontsize=7)
        ax2.set_title("零點速度（在 cΔ 與 c/Δ 之間）")


@demo("2.7C", "Cn 表示理論 ＝ 離散 Fourier 分析：12 質量環的方波", pages="p. 104；習題 2.8.3（p. 148）")
def cn_fourier_vs_fft(d, n=12):
    p = np.arange(n)
    th = TWO_PI * (p + 0.5) / n
    s = d.value("方波 s_p", -np.sign(np.cos(th)))
    P = SA.cn_projectors_np(n)
    parts = np.array([P[k] @ s for k in range(n)])
    W = np.column_stack([SA.wave_vector(n, k) for k in range(n)])
    amp = d.value("⟨k|s⟩", W.conj().T @ s)
    X = np.fft.fft(s)
    m = np.arange(1, n // 2 + 1)
    norm = np.where(2 * m == n, 1.0 / n, 2.0 / n)
    c_dir = d.value("cos 係數 c_m（直接求和）", norm * np.array([np.sum(s * np.cos(mm * th)) for mm in m]))
    c_fft = norm * np.real(np.exp(-1j * np.pi * m / n) * X[m])
    c_cont = d.value("連續方波的係數", np.array([-(4 / np.pi) * (-1) ** ((mm - 1) // 2) / mm if mm % 2 else 0.0 for mm in m]))
    d.say("§2.7C：用不同波長的波分析系統就是 Fourier 分析；C_n 的不可約表示 |k⟩ 正是離散 Fourier 基底。")
    d.say("(2.6.6b) 𝒫^{k} = (1/n)Σ e^{−ikm} r^m 作用在任一位移 s 上：𝒫^{k}s = ⟨k|s⟩|k⟩，而 ⟨k|s⟩ = √n·(numpy ifft)。")
    d.say("習題 2.8.3：12 個質量的方波（前 3 個在下、中間 6 個在上、後 3 個在下）分解成 cos(m θ_p)，θ_p = 2π(p + ½)/12。")
    d.say("有限環 c₁ = −(√6+√2)/3 = −1.2879、c₃ = √2/3 = 0.4714、c₅ = −(√6−√2)/3 = −0.3451；連續方波 −4/π、4/3π、−4/5π。")
    d.say("12 個點只容得下 m ≤ 6 的波：比 6 更短的波會混疊回來（§2.7 的混疊），所以有限環的係數與連續的不同。")
    d.check("(2.6.4) 完備：Σ_k 𝒫^{k}s = s", parts.sum(axis=0), s, tol=1e-12)
    d.check("第二種算法：⟨k|s⟩ ＝ √n·numpy ifft", amp, np.sqrt(n) * np.fft.ifft(s), tol=1e-12)
    d.check("cos 係數：直接求和 ＝ FFT（移半格）", c_dir, c_fft, tol=1e-12)
    if n == 12:
        c283 = SA.problem_283()["c"]
        d.check("習題 2.8.3：sympy 精確係數 ＝ 數值", c_dir, [float(c283[mm]) for mm in m], tol=1e-12)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        tc = np.linspace(0, TWO_PI, 400)
        ax.plot(th, s, "ks", ms=6, label="12 個質量")
        for i, M in enumerate((1, 3, 5)):
            f = sum(c_dir[mm - 1] * np.cos(mm * tc) for mm in range(1, M + 1))
            ax.plot(tc, f, color=PALETTE[i], lw=1, label=f"m ≤ {M}")
        ax.set_xlabel("$\\theta$")
        ax.set_ylabel("位移")
        ax.legend(fontsize=7, loc="upper right")
        ax.set_title("方波的部分和")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(m - 0.18, c_dir, 0.36, color=PALETTE[0], label=f"有限環 n = {n}")
        ax2.bar(m + 0.18, c_cont, 0.36, color=PALETTE[1], label="連續方波")
        ax2.axhline(0, color="k", lw=0.6)
        ax2.set_xticks(m)
        ax2.set_xlabel("m")
        ax2.set_ylabel("$c_m$")
        ax2.legend(fontsize=7)
        ax2.set_title("cos 係數")


# =============================================================================
# §2.8–2.11 其他 Abel 對稱
# =============================================================================
@demo("2.8", "D2 = C2×C2：長方形四擺的簡正模", pages="pp. 104–108")
def d2_rectangle_modes(d, A=sp.Rational(11, 4), a=sp.Rational(-1, 2), b=sp.Integer(-1), c=sp.Rational(-1, 4)):
    M = d.value("𝒜（(2.8.1a)）", SA.d2_matrix(A, a, b, c))
    reps = SA.D2_REP4
    Pp, Pc = SA.d2_projectors_product(), SA.d2_projectors_char()
    irr = list(Pc)
    w2 = d.value("ω²(α)", SA.d2_omega2(A, a, b, c))
    d.value("ω(α)", {al: math.sqrt(float(w2[al])) for al in irr})
    vec = d.value("|e^α⟩ = 2𝒫^α|1⟩", {al: 2 * Pc[al][:, 0] for al in irr})
    d.say("四個質量在長方形四角（1 左上、2 右上、3 左下、4 右下），彈簧 k_a（橫）、k_b（直）、k_c（對角）：對稱群 D2 = {1, Rx, Ry, Rz}。")
    d.say("(2.8.1a) 改寫成 ẍ = −𝒜x，本系列 (A, a, b, c) = (11/4, −1/2, −1, −1/4)（g/ℓ = 1、k_a = ½、k_b = 1、k_c = ¼）。")
    d.say("書上筆誤：(2.8.1a) 右邊沒有負號、(2.8.1b) 的 A 帶負號，與 Fig. 2.8.2 的 (A ± a ± b ± c)^{1/2} 號規不一致。")
    d.say("(2.8.2)：Rx = (1 2)(3 4)、Ry = (1 3)(2 4)、Rz = (1 4)(2 3)；(2.8.5b) 𝒫^{x±}𝒫^{y±} 四個乘積 ＝ (2.8.6) 的特徵標公式。")
    d.say("Fig. 2.8.2：ω² = A + a + b + c = 1、A − a + b − c = 5/2、A + a − b − c = 7/2、A − a − b + c = 4 ⇒ ω = 1、1.5811、1.8708、2。")
    d.check_true("(2.8.2) 由群表算的正則表示 ＝ 書上 (2.8.2a) 照抄", all(reps[g] == SA.D2_REP4_BOOK[g] for g in SA.D2_NAMES))
    d.check("四個操作都與 𝒜 對易", sp.Matrix.hstack(*[reps[g] * M - M * reps[g] for g in SA.D2_NAMES]), sp.zeros(4, 16))
    d.check("(2.8.5b) 𝒫^{x±}𝒫^{y±} ＝ (2.8.6) 特徵標公式", sp.Matrix.hstack(*[Pp[al] for al in irr]), sp.Matrix.hstack(*[Pc[al] for al in irr]))
    d.check("第二種算法：numpy 對角化 𝒜", np.linalg.eigvalsh(_fl(M)), sorted(float(w2[al]) for al in irr), tol=1e-12)
    d.check("𝒜|e^α⟩ = ω²(α)|e^α⟩，|e^α⟩ = ½(1, ±1, ±1, ±1)",
            sp.Matrix.hstack(*[M * vec[al] - w2[al] * vec[al] for al in irr]), sp.zeros(4, 4))

    @d.plot(size=(10, 3.3))
    def _(fig):
        ax = fig.add_subplot()
        pos = np.array([[0.0, 1.0], [1.4, 1.0], [0.0, 0.0], [1.4, 0.0]])
        springs = (((0, 1), "-"), ((2, 3), "-"), ((0, 2), "--"), ((1, 3), "--"), ((0, 3), ":"), ((1, 2), ":"))
        for i, al in enumerate(irr):
            off = np.array([i * 2.5, 0.0])
            P = pos + off
            for (u, v), st in springs:
                ax.plot([P[u, 0], P[v, 0]], [P[u, 1], P[v, 1]], st, color="#999999", lw=0.8)
            vv = _fl(vec[al]).ravel()
            for j in range(4):
                up = vv[j] > 0
                ax.scatter(P[j, 0], P[j, 1], s=170, marker="^" if up else "v", color=PALETTE[0] if up else PALETTE[1], zorder=3)
                ax.text(P[j, 0] - 0.22, P[j, 1] + 0.12, str(j + 1), fontsize=7)
            ax.text(off[0] + 0.7, -0.55, f"{al}：$\\omega^2$ = {_frac(float(w2[al]))}", ha="center", fontsize=9)
            ax.text(off[0] + 0.7, -0.85, f"$\\omega$ = {math.sqrt(float(w2[al])):.4f}", ha="center", fontsize=9)
        ax.set_xlim(-0.5, 3 * 2.5 + 1.9)
        ax.set_ylim(-1.05, 1.45)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("▲ 向上、▼ 向下（實線 $k_a$、虛線 $k_b$、點線 $k_c$）", fontsize=9)


@demo("2.9", "可交換冪等元：乘積分解與唯一性", pages="pp. 109–110")
def commuting_idempotents(d):
    R = {g: _fl(SA.D2_REP4[g]) for g in SA.D2_NAMES}
    E = np.eye(4)

    def half(g):
        return {+1: (E + R[g]) / 2, -1: (E - R[g]) / 2}

    Px, Py, Pz = half("Rx"), half("Ry"), half("Rz")
    sg = (1, -1)
    xy = {(s, t): Px[s] @ Py[t] for s in sg for t in sg}
    xz = {(s, t): Px[s] @ Pz[t] for s in sg for t in sg}
    irr = {al: _fl(P) for al, P in SA.d2_projectors_char().items()}

    def name_of(P):
        hit = [al for al, Q in irr.items() if np.allclose(P, Q)]
        return hit[0] if hit else "?"

    lab_xy = d.value("𝒫^{x s}𝒫^{y t} 是哪個 irrep", {k: name_of(P) for k, P in xy.items()})
    lab_xz = d.value("𝒫^{x s}𝒫^{z t} 是哪個 irrep", {k: name_of(P) for k, P in xz.items()})
    d.value("四個不可約冪等元 𝒫^α", irr)
    comm = [A_ @ B_ - B_ @ A_ for F1, F2 in ((Px, Py), (Px, Pz), (Py, Pz)) for A_ in F1.values() for B_ in F2.values()]
    Ps = list(xy.values())
    orth = [Ps[i] @ Ps[j] - (Ps[i] if i == j else 0 * E) for i in range(4) for j in range(4)]
    eig = [R[g] @ irr[al] - SA.D2_CHARS[al][g] * irr[al] for g in SA.D2_NAMES for al in irr]
    d.say("(2.9.1)–(2.9.2)：兩組可交換的冪等元 {p^j}（由 Rx）與 {q^k}（由 Ry），各自加起來是 1。")
    d.say("(2.9.3)：p^j = p^j q¹ + … + p^j q^m——把 1 = Σp 乘上 1 = Σq，得到更細的冪等元 p^j q^k（書上筆誤：該行 p^m q^k 應為 p^j q^k）。")
    d.say("D2 的四個乘積 𝒫^{x±}𝒫^{y±} 已經是秩 1，不能再分：它們就是 A1、B2、B1、A2 的 𝒫^α。")
    d.say("(2.9.4)：g𝒫^α = D^α(g)𝒫^α——不可約冪等元是每個群元素的共同本徵算符。")
    d.say("(2.9.5)–(2.9.7) 唯一性：改用 Rx 與 Rz 的冪等元相乘，得到的還是同樣四個 𝒫^α（只是標記換了）。")
    d.check("𝒫^{x±}、𝒫^{y±}、𝒫^{z±} 兩兩對易", np.array(comm), np.zeros((len(comm), 4, 4)), tol=1e-12)
    d.check("(2.9.2)–(2.9.3) 四個乘積完備、互相正交、冪等", np.array([sum(Ps) - E] + orth), np.zeros((17, 4, 4)), tol=1e-12)
    d.check_true("第二種算法：(x, y) 乘積 ＝ 特徵標公式 (2.8.6) 的四個 𝒫^α", sorted(lab_xy.values()) == sorted(irr))
    d.check_true("(2.9.5)–(2.9.7) 唯一：(x, z) 乘積得到同樣四個冪等元", sorted(lab_xz.values()) == sorted(irr))
    d.check("(2.9.4) g𝒫^α = D^α(g)𝒫^α（4 × 4 組）", np.array(eig), np.zeros((16, 4, 4)), tol=1e-12)
    order = list(irr)
    big = np.block([[irr[order[0]], irr[order[1]]], [irr[order[2]], irr[order[3]]]])

    @d.plot(size=(9.5, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.imshow(big, cmap="RdBu_r", vmin=-0.5, vmax=0.5)
        for i in range(8):
            for j in range(8):
                ax.text(j, i, _frac(big[i, j]), ha="center", va="center", fontsize=6)
        ax.axhline(3.5, color="k", lw=1.2)
        ax.axvline(3.5, color="k", lw=1.2)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        ax.set_title(f"四個 $P^\\alpha$（±1/4）：左上 {order[0]}、右上 {order[1]}、左下 {order[2]}、右下 {order[3]}", fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        rows = [[lab_xy[(s, t)] for t in sg] + [lab_xz[(s, t)] for t in sg] for s in sg]
        _table_grid(ax2, rows, order, "乘積 $P^{x\\pm}P^{y\\pm}$ 與 $P^{x\\pm}P^{z\\pm}$",
                    row_labels=["x+", "x−"], col_labels=["y+", "y−", "z+", "z−"])


def _elem_order(e, orders) -> int:
    out = 1
    for ei, ni in zip(e, orders):
        out = out * (ni // math.gcd(ei, ni)) // math.gcd(out, ni // math.gcd(ei, ni))
    return out


@demo("2.10", "有限 Abel 群 ＝ 循環群的外積（8 階的三種）", pages="pp. 110–112")
def abelian_groups_order8(d, n=8):
    types = d.value(f"{n} 階 Abel 群的結構", SA.abelian_types(n))
    dist, mine = {}, {}
    for orders in types:
        elems, table = SA.abelian_group(orders)
        dist[orders] = {int(k): int(v) for k, v in SA.order_counts(table).items()}
        mine[orders] = dict(Counter(_elem_order(e, orders) for e in elems))
    d.value("元素階數分布", dist)
    T2 = SA.cn_char_table(2)
    kron = d.value("C2×C2 外積表（Kronecker 積）", SA.outer_char_table(T2, T2))
    ch22 = SA.abelian_char_table((2, 2))[2]
    d2 = sp.Matrix([[SA.D2_CHARS[al][g] for g in SA.D2_NAMES] for al in ("A1", "B2", "B1", "A2")])
    C42 = SA.to_np(SA.abelian_char_table((4, 2))[2])
    pairs = ((3, 2), (2, 2), (4, 2), (3, 4), (2, 5), (4, 6), (5, 7))
    cyc = d.value("C_p×C_q 是不是循環", {pq: SA.is_cyclic(pq) for pq in pairs})
    ab64 = d.value("Abel 群個數（1–64）", [SA.abelian_count(k) for k in range(1, 65)])
    d.say("§2.10：G = H × K ⇔ 每個 g 唯一寫成 h_i k_j 且 h、k 可交換；外積的特徵標表 ＝ 兩張表的 Kronecker 積。")
    d.say("定理：每個有限 Abel 群都是循環群（質數冪階）的外積；C_p × C_q ≅ C_pq ⇔ gcd(p, q) = 1（C3×C2 ≅ C6，C2×C2 不是 C4）。")
    d.say("8 階三種：C8（階 1, 2, 4, 8 的元素 1, 1, 2, 4 個）、C4×C2（1, 3, 4, 0）、C2×C2×C2（1, 7, 0, 0）——階數分布就分得開。")
    d.say("D2 = C2×C2：Kronecker 積正好是 (2.8.7) 的 A1、B2、B1、A2 表；72 階的 Abel 群有 6 種（p. 111）。")
    d.check_true("元素階數分布：sym_abel ＝ 自己用 lcm(n_i/gcd(e_i, n_i)) 重算", dist == mine)
    d.check("外積特徵標表 ＝ abelian_char_table((2,2)) ＝ D2 的 (2.8.7)", kron.row_join(ch22), d2.row_join(d2))
    d.check("第二種算法：C4×C2 特徵標正交 χχ† = 8·1", C42 @ C42.conj().T, 8 * np.eye(8), tol=1e-12)
    d.check_true("C_p×C_q 循環 ⇔ gcd(p, q) = 1", all(cyc[pq] == (math.gcd(*pq) == 1) for pq in pairs))
    d.check("72 階 Abel 群 6 種（結構列舉 ＝ 分割數公式）", [len(SA.abelian_types(72)), SA.abelian_count(72)], [6, 6])

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ords = sorted({k for dd in dist.values() for k in dd} | {n})
        x = np.arange(len(ords))
        wdt = 0.8 / len(types)
        for i, o in enumerate(types):
            ax.bar(x + (i - (len(types) - 1) / 2) * wdt, [dist[o].get(k, 0) for k in ords], wdt, color=PALETTE[i],
                   label="×".join(f"C{q}" for q in o))
        ax.set_xticks(x)
        ax.set_xticklabels([str(k) for k in ords])
        ax.set_xlabel("元素的階")
        ax.set_ylabel("元素個數")
        ax.legend(fontsize=7)
        ax.set_title(f"{n} 階 Abel 群的元素階數")
        ax2 = fig.add_subplot(1, 2, 2)
        ks = np.arange(1, 65)
        only = np.array([SA.GROUP_COUNTS[k] == SA.abelian_count(k) for k in ks])
        ax2.bar(ks[only], np.array(ab64)[only], color=PALETTE[0], label="只有 Abel 群（28 個）")
        ax2.bar(ks[~only], np.array(ab64)[~only], color="#bbbbbb", label="另有非 Abel 群")
        ax2.set_xlabel("階 n")
        ax2.set_ylabel("Abel 群個數")
        ax2.legend(fontsize=7)
        ax2.set_title("Abel 群個數 ＝ $\\prod_p\\, p(e_p)$")


def _point_name(M) -> str:
    for g, P in SA.POINT3.items():
        if np.allclose(_fl(P), M):
            return g
    return "?"


def _point_rows(names):
    mats = {g: _fl(SA.POINT3[g]) for g in names}
    return [[_point_name(mats[g] @ mats[h]) for h in names] for g in names]


@demo("2.11", "Abel 點群：C2h、C2v 與書上不封閉的集合", pages="pp. 112–115")
def point_groups_c2h_c2v(d):
    P = {g: _fl(M) for g, M in SA.POINT3.items()}
    d.value("3×3 點操作", P)
    rows_h = d.value("C2h 乘法表", _point_rows(SA.C2H))
    rows_v = d.value("C2v 乘法表", _point_rows(SA.C2V))
    rows_b = d.value("書上 {1, Rz, σxy, σyz} 的乘積", _point_rows(SA.C2V_BOOK))
    sa_h = [list(r) for r in SA.table_rows(SA.point_table(SA.C2H), SA.C2H)]
    sa_v = [list(r) for r in SA.table_rows(SA.point_table(SA.C2V), SA.C2V)]
    oc = d.value("C2h、C2v 的元素階數", [SA.order_counts(SA.point_table(SA.C2H)), SA.order_counts(SA.point_table(SA.C2V))])
    S4 = P["S4"]
    d.value("S4 生成的階", SA.generated_order(SA.POINT3["S4"]))
    d.say("(2.11.1)–(2.11.2)：鏡射 σxy = diag(1,1,−1) 等、反演 I = −1；每一個單獨都生成一個 2 階群（C_h、C_i、C_2 共用 (2.11.3) 的表）。")
    d.say("(2.11.4)：𝒱(I)𝒱(σxy) = diag(−1,−1,1) = 𝒱(Rz)；(2.11.5)：σxz·σyz = Rz。")
    d.say("C2h = {1, Rz, I, σxy}、C2v = {1, Rz, σxz, σyz} 都封閉、可交換，元素階數 {1:1, 2:3} ⇒ 都 ≅ C2×C2（不是 C4）。")
    d.say("書上筆誤：p. 114 的 C2v 印 {1, Rz, σxy, σyz}——不封閉，σxy·σyz = Ry 不在集合裡（圖右的灰格）。")
    d.say("S4（90° 轉動接著反演）：S4² = Rz、S4⁴ = 1，生成 4 階循環群（Fig. 2.11.1 的 C2S ≅ C4）；32 個晶體點群中 16 個是 Abel。")
    d.check("(2.11.4) 𝒱(I)𝒱(σxy) = 𝒱(Rz)；(2.11.5) σxz·σyz = Rz", np.hstack([P["I"] @ P["sxy"], P["sxz"] @ P["syz"]]),
            np.hstack([P["Rz"], P["Rz"]]), tol=1e-12)
    d.check_true("C2h、C2v 是群；sym_abel 的表 ＝ 自己用 numpy 相乘的表",
                 SA.is_group(SA.C2H) and SA.is_group(SA.C2V) and rows_h == sa_h and rows_v == sa_v)
    d.check_true("書上的 C2v 不封閉：σxy·σyz = Ry", (not SA.is_group(SA.C2V_BOOK)) and rows_b[2][3] == "Ry")
    d.check_true("兩者都 ≅ C2×C2：元素階數 {1:1, 2:3}，可交換",
                 all(dict(o) == {1: 1, 2: 3} for o in oc) and SA.is_abelian(SA.point_table(SA.C2H)) and SA.is_abelian(SA.point_table(SA.C2V)))
    d.check("S4² = Rz、S4⁴ = 1（S4 生成 C4）", np.hstack([S4 @ S4, np.linalg.matrix_power(S4, 4)]),
            np.hstack([P["Rz"], np.eye(3)]), tol=1e-12)

    @d.plot(size=(11, 4.4))
    def _(fig):
        for i, (rows, names, lab) in enumerate(((rows_h, SA.C2H, "$C_{2h}$"), (rows_v, SA.C2V, "$C_{2v}$"),
                                                 (rows_b, SA.C2V_BOOK, "書上的「$C_{2v}$」：不封閉"))):
            _table_grid(fig.add_subplot(1, 3, i + 1), rows, names, lab)


# =============================================================================
# §2.12A C12「時鐘烷」
# =============================================================================
@demo("2.12A", "C12 時鐘烷：自由轉子與弱位能打開的能隙", pages="pp. 115–122")
def clocktane_weak_potential(d, V=2.0, n=12, m=5):
    G = -V / 2
    phi = np.linspace(0, TWO_PI, 4096, endpoint=False)
    G_num = d.value("G(n) 數值積分", np.mean(-V * np.cos(n * phi) * np.exp(-1j * n * phi)))
    Gs = sp.nsimplify(G)
    pe = d.value(f"(2.12.17) 2×2 精確 ε(±{m})、ε(±{n - m})", SA.pair_exact(m, Gs, n))
    pp = d.value("(2.12.17) 一階微擾", SA.pair_pert(m, Gs, n))
    H2 = np.array([[m ** 2, G], [G, (m - n) ** 2]], float)
    bands = SA.rotor_bands(V, 3, n)
    kap = sorted(bands)
    d.value("能帶 {κ: 最低 3 個}", bands)
    full = d.value(f"全基底 ε(κ = {m}) 最低兩個", np.array(bands[m][:2]))
    pert2 = d.value("二階微擾（含 m ± n 與 m − 2n）",
                    [m ** 2 + G ** 2 / (m ** 2 - (m - n) ** 2) + G ** 2 / (m ** 2 - (m + n) ** 2),
                     (m - n) ** 2 + G ** 2 / ((m - n) ** 2 - m ** 2) + G ** 2 / ((m - n) ** 2 - (m - 2 * n) ** 2)])
    e6 = d.value(f"κ = {n // 2}：ε(c)、ε(s)", np.array(bands[n // 2][:2]))
    gap = d.value("能隙", float(e6[1] - e6[0]))
    free = {k: sorted((k + n * N) ** 2 for N in range(-3, 4))[:3] for k in kap}
    d.value("V = 0 摺疊的能階", free)
    c6, s6 = np.cos(6 * phi) / math.sqrt(math.pi), np.sin(6 * phi) / math.sqrt(math.pi)
    gram = TWO_PI * np.array([[np.mean(c6 * c6), np.mean(c6 * s6)], [np.mean(s6 * c6), np.mean(s6 * s6)]])
    d.say("自由轉子 (2.12.1)–(2.12.5)：⟨φ|m⟩ = e^{imφ}/√2π、ε_m = m²E（E = ħ²/2μr² = 1），±m 二重簡併；(2.12.8) cos／sin 駐波。")
    d.say("加 12 個井 V(φ) = −V cos 12φ（V = 2）：(2.12.12)–(2.12.14) 只有 G(±12) = −V/2 = −1，只耦合 m 與 m ± 12（同一個 C12 irrep）。")
    d.say("(2.12.17)：|5⟩、|−7⟩ 的 2×2 ⇒ 37 ∓ √145 = 24.9584、49.0416；一階微擾 25 ∓ 1/24；全基底 24.9546、49.0384（多了 |17⟩、|−19⟩）。")
    d.say("(2.12.18)–(2.12.19)：m = ±6 在 Brillouin 邊界簡併，G 把它裂成 ε(c₆) = 36 + G = 35、ε(s₆) = 37：能隙 2|G(12)| = 2。")
    d.say("弱位能只在 Brillouin 邊界（及 κ = 0 的 ±12 等處）打開能隙，其餘能階幾乎還是 m²。")
    d.check("G(±12) = −V/2：數值積分 (2.12.14)", G_num, G, tol=1e-12)
    d.check("(2.12.17) 2×2 閉式 ＝ numpy 對角化", [float(x) for x in pe], np.linalg.eigvalsh(H2), tol=1e-12)
    d.check("全基底數值 ≈ 二階微擾（差 < 1e-4 的量級）", full, pert2, tol=2e-5)
    d.check(f"(2.12.19) κ = {n // 2} 的能隙 ≈ 2|G(12)|", gap, 2 * abs(G), tol=5e-3)
    d.check("(2.12.8) cos／sin 駐波正交歸一（數值積分）", gram, np.eye(2), tol=1e-12)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for j in range(2):
            ax.plot(kap, [free[k][j] for k in kap], "o", mfc="none", color="#888888", ms=6, label="V = 0" if j == 0 else None)
            ax.plot(kap, [bands[k][j] for k in kap], ".", color=PALETTE[j], ms=8, label=f"V = {V:g}，第 {j + 1} 帶")
        ax.set_xlabel("$C_{12}$ 的 irrep κ")
        ax.set_ylabel("能量（E = 1）")
        ax.set_ylim(-5, 160)
        ax.legend(fontsize=7, loc="upper center")
        ax.set_title("Fig. 2.12.1：Bohr 能階摺進 Brillouin 區")
        ax2 = fig.add_subplot(1, 2, 2)
        ph = np.linspace(0, TWO_PI / 4, 300)
        ax2.plot(ph, np.cos(6 * ph), color=PALETTE[0], label=f"$\\cos 6\\phi$（{e6[0]:.4f}）")
        ax2.plot(ph, np.sin(6 * ph), color=PALETTE[1], label=f"$\\sin 6\\phi$（{e6[1]:.4f}）")
        ax2.plot(ph, -np.cos(12 * ph) / 2, "--", color="#888888", lw=0.8, label="$V(\\phi)$（縮小）")
        ax2.set_xlabel("$\\phi$")
        ax2.legend(fontsize=7, loc="lower left")
        ax2.set_title("m = ±6 的兩個駐波")


@demo("2.12A(c)", "強位能：Bloch 波與緊束縛餘弦帶", pages="pp. 122–126")
def tight_binding_bloch_band(d, V=360.0, n=12, mmax=72, kappa=1):
    tf = SA.tight_fit(V, n)
    kap = sorted(tf["levels"])
    lev = d.value("最低帶 12 個能階", np.array([tf["levels"][k] for k in kap]))
    kk = TWO_PI * np.array(kap) / n
    H, S = d.value("H", tf["H"]), d.value("S", tf["S"])
    d.value("帶寬 4S、最大偏差", (tf["width"], tf["dev"]))
    model = H - 2 * S * np.cos(kk)
    _, Hfull = SA.rotor_matrix(V, mmax, n)
    full = np.sort(np.linalg.eigvalsh(Hfull))[:n]
    tbev = np.sort(np.linalg.eigvalsh(_fl(SA.tb_matrix(n, H, S))))
    Hs, Ss = sp.symbols("H S")
    tb34 = d.value("C3、C4 的緊束縛能階", (SA.tb_levels(3, Hs, Ss), SA.tb_levels(4, Hs, Ss)))
    phi = np.linspace(0, TWO_PI, 721)
    shift = 720 // n

    def bloch(k):
        ms, Hb = SA.rotor_block(k, V, 8, n)
        c = np.linalg.eigh(Hb)[1][:, 0]
        return np.exp(1j * np.outer(phi, ms)) @ c / math.sqrt(TWO_PI)

    psi = bloch(kappa)
    u = np.exp(-1j * kappa * phi) * psi
    psi0, psi6 = bloch(0), bloch(n // 2)
    psi0 = psi0 / np.exp(1j * np.angle(psi0[np.argmax(np.abs(psi0))]))
    psi6 = psi6 / np.exp(1j * np.angle(psi6[np.argmax(np.abs(psi6))]))
    d.value("Bloch 波 ψ(φ)（κ = 0、n/2）", (psi0, psi6))
    d.say("V = 360（很高的位障）：12 個井幾乎隔開，最低 12 個態擠成一條窄帶（Fig. 2.12.1(c)）。")
    d.say("(2.12.22)–(2.12.23)：同一個 irrep κ 的態 ψ = e^{iκφ}u(φ)，u 以 2π/12 為週期——Bloch 波。")
    d.say("(2.12.23′)：只留最近鄰穿隧 −S 的 n×n 矩陣；(2.12.24)–(2.12.25) 由 C_n 投影得 ε(k) = H − 2S cos k。")
    d.say("擬合：H = −208.6223、S = 0.0897、帶寬 4S = 0.3588；12 個能階與餘弦的最大差 0.0004（書上兩個式子都編 (2.12.23)）。")
    d.say("C3：H − 2S、H + S、H + S（書上筆誤：Fig. 2.12.4 印 H + 2S）；C4：H − 2S、H、H、H + 2S。")
    d.check("第二種算法：全基底（|m| ≤ mmax）最低 12 個 ＝ 12 個 C12 子空間各自的最低能階", full, np.sort(lev), tol=1e-9)
    d.check("(2.12.23′) n×n 緊束縛矩陣的本徵值 ＝ (2.12.25) H − 2S cos k", tbev, np.sort(model), tol=1e-10)
    d.check_true("最低帶與 H − 2S cos k 的最大偏差 < 0.001", tf["dev"] < 1e-3 and abs(np.abs(lev - model).max() - tf["dev"]) < 1e-12)
    d.check("C3、C4 的緊束縛能階（(2.12.25)）", sp.Matrix([list(tb34[0]) + list(tb34[1])]),
            sp.Matrix([[Hs - 2 * Ss, Hs + Ss, Hs + Ss, Hs - 2 * Ss, Hs, Hs + 2 * Ss, Hs]]))
    d.check("Bloch 定理：u(φ + 2π/12) = u(φ)", u[shift:], u[:-shift], tol=1e-9)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        kc = np.linspace(-math.pi, math.pi, 200)
        ax.plot(kc, H - 2 * S * np.cos(kc), color="#999999", label="$H-2S\\cos k$")
        ax.plot(kk, lev, "o", color=PALETTE[0], label="精確（12 個）")
        ax.set_xlabel("k")
        ax.set_ylabel("能量")
        ax.legend(fontsize=7)
        ax.set_title(f"V = {V:g} 的最低帶（帶寬 {tf['width']:.4f}）")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(phi, psi0.real, color=PALETTE[0], lw=1, label="κ = 0")
        ax2.plot(phi, psi6.real, color=PALETTE[1], lw=1, label=f"κ = {n // 2}")
        vmax = max(np.abs(psi0).max(), 1e-12)
        ax2.plot(phi, -vmax * np.cos(n * phi) * 0.3 - vmax * 1.25, "--", color="#888888", lw=0.7, label="$V(\\phi)$ 形狀")
        ax2.set_xlabel("$\\phi$")
        ax2.set_ylabel("Re $\\psi$")
        ax2.legend(fontsize=7, loc="upper right")
        ax2.set_title("Bloch 波：每個井一個峰、相位依 κ 轉")


@demo("2.12A(d)", "中等位能的精確解：Mathieu 帶邊與 Kronig–Penney", pages="pp. 126–129")
def mathieu_and_kronig_penney(d, vmax=20.0, nv=21, U=20.0, Emax=45.0, nE=451, n=12):
    vps = d.value("V′", np.linspace(0, vmax, nv))
    E1 = d.value("Mathieu 帶邊 [V′][帶][下, 上]", np.array([SA.mathieu_edges(v, 3) for v in vps]))
    E2 = np.array([SA.mathieu_edges_scipy(v, 3) for v in vps])
    mlist = (0, n, 2 * n, 3 * n)
    G = d.value("方井 G(0)、G(n)、G(2n)、G(3n)", [SA.square_well_G(mm, U, n) for mm in mlist])
    Gf = [SA.square_well_G_fft(mm, U, n) for mm in mlist]
    Es = d.value("E", np.linspace(0.05, Emax, nE))
    ht = d.value("KP 半跡 ½tr", np.array([SA.kp_half_trace(E, U) for E in Es]))
    h10, h10o = SA.kp_half_trace(10.0, U), SA.kp_half_trace_ode(10.0, U)
    gap_at, gap_off = SA.kp_gap_near(20, 36), SA.kp_gap_near(21, 36)
    d.value("能隙寬：(U, E) = (20, 36) 與 (21, 36)", (gap_at, gap_off))
    d.say("(2.12.26)–(2.12.29)：V(φ) = −V cos nφ 換成 t = nφ/2 是 Mathieu 方程；縮放單位 V′ = V/36、ε′ = ε/36（n = 12）。")
    d.say("書上筆誤：能量單位印 [2m²ħ²/n²μr²]，應為 n²ħ²/8μr²。V′ = 0 時能隙起於 1、4、9（第 N 個在 N²）。")
    d.say("帶邊：週期 π 與反週期解的本徵值；Fourier 矩陣對角化 ＝ scipy 的 mathieu_a(j, q)、mathieu_b(j+1, q)（q = V′/2）。")
    d.say("方井 n 個（p. 127）：G(0) = U/2、G((2N+1)n) = (−1)^{N+1}U/((2N+1)π)、G(2Nn) = 0（書上筆誤：印 (−1)^N 4π/(2N+1)）。")
    d.say("Kronig–Penney（Fig. 2.12.6，井寬 ＝ 位障寬 ＝ π/2）：|½ tr(M_位障 M_井)| ≤ 1 是能帶；U = 20、E = 36 能隙閉合（偶然簡併）。")
    d.check("Mathieu 帶邊：Fourier 矩陣對角化 ＝ scipy mathieu_a/b", E1, E2, tol=1e-8)
    d.check("V′ = 0：帶 [0,1]、[1,4]、[4,9]（能隙起於 1、4、9）", E1[0], [[0, 1], [1, 4], [4, 9]], tol=1e-9)
    d.check("方井 Fourier 係數：閉式 ＝ FFT（取樣 12288 點，差 ~1e-5）", [complex(x) for x in G], Gf, tol=1e-4)
    d.check("KP 半跡：閉式傳遞矩陣 ＝ solve_ivp（E = 10）", h10, h10o, tol=1e-7)
    d.check_true("偶然簡併：U = 20、E = 36 能隙閉合，U = 21 時打開（> 0.1）", gap_at < 1e-6 and gap_off > 0.1)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for j in range(3):
            ax.fill_between(vps, E1[:, j, 0], E1[:, j, 1], color=PALETTE[j], alpha=0.45, label=f"第 {j + 1} 帶")
        ax.set_xlabel("V′ = V/36")
        ax.set_ylabel("ε′ = ε/36")
        ax.legend(fontsize=7, loc="lower left")
        ax.set_title("Fig. 2.12.5：Mathieu 帶")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.fill_between(Es, -1, 1, where=np.abs(ht) <= 1, color=PALETTE[2], alpha=0.25, label="能帶 |½tr| ≤ 1")
        ax2.plot(Es, np.clip(ht, -3, 3), color=PALETTE[0], lw=1, label="½tr（截在 ±3）")
        ax2.axhline(1, color="#888888", lw=0.6)
        ax2.axhline(-1, color="#888888", lw=0.6)
        if abs(U - 20) < 1e-12 and Emax > 36:
            ax2.axvline(36, ls=":", color=PALETTE[1], label="E = 36 能隙閉合")
        ax2.set_ylim(-3.2, 3.2)
        ax2.set_xlabel("E")
        ax2.legend(fontsize=7, loc="lower right")
        ax2.set_title(f"Kronig–Penney，U = {U:g}")


@demo("2.12A(e)", "參數擬合何時沒用：餘弦項越加越多", pages="p. 129")
def parameter_fitting_useless(d, Vs=(360.0, 72.0, 36.0), n=12):
    kap = np.array(SA.brillouin(n))
    kk = TWO_PI * kap / n
    X = np.column_stack([np.cos(j * kk) for j in range(n // 2 + 1)])
    res = {}
    for V in Vs:
        b = SA.rotor_bands(V, 1, n)
        lev = np.array([b[int(k)][0] for k in kap])
        coefs, resid = [], []
        for p in range(1, n // 2 + 2):
            c = np.linalg.lstsq(X[:, :p], lev, rcond=None)[0]
            coefs.append(c)
            resid.append(float(np.abs(lev - X[:, :p] @ c).max()))
        dft = np.array([np.mean(lev * np.cos(j * kk)) * (1 if j in (0, n // 2) else 2) for j in range(n // 2 + 1)])
        res[V] = dict(levels=lev, width=float(lev.max() - lev.min()), resid=np.array(resid), coefs=coefs, dft=dft,
                      H=coefs[1][0], S=-coefs[1][1] / 2, T=-coefs[2][2] / 2)
    d.value("各 V 的擬合", res)
    d.say("(c) 的緊束縛模型把每條帶當成孤立的，H、S 是「未知」參數；帶間混合會讓間距偏離純餘弦。")
    d.say("補救辦法是加參數：次近鄰穿隧 T（cos 2k）、再次近鄰（cos 3k）……12 個能階只有 7 個不同值，7 個參數必然完全擬合。")
    d.say("12 點上的 cos jk 互相正交 ⇒ 最小平方係數就是離散 Fourier 係數（每多一項，前面的不變）。")
    d.say("V = 360：兩參數就夠（最小平方 H = −208.6225、最大差 0.0002）；V = 36：要很多項才擬得好——這就是模型失效的訊號。")
    d.say("能隙大、位障高時穿隧模型有物理意義；需要的參數跟能階一樣多時，擬合本身就不帶任何資訊。")
    d.check("最小平方係數 ＝ 離散 Fourier 係數（7 參數，各 V）", np.concatenate([res[V]["coefs"][-1] for V in Vs]),
            np.concatenate([res[V]["dft"] for V in Vs]), tol=1e-9)
    d.check("前 2 個係數與全部 7 個的前 2 個相同（正交）", np.concatenate([res[V]["coefs"][1] for V in Vs]),
            np.concatenate([res[V]["dft"][:2] for V in Vs]), tol=1e-9)
    d.check("7 個參數必然精確擬合（殘差 0）", [res[V]["resid"][-1] for V in Vs], [0.0] * len(Vs), tol=1e-9)
    if 360.0 in res:
        r = res[360.0]
        d.check_true("V = 360：兩參數最小平方 H = −208.6225、最大差 0.0002",
                     abs(r["H"] + 208.6225) < 1e-4 and abs(r["resid"][1] - 0.0002) < 5e-5)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ps = np.arange(1, n // 2 + 2)
        for i, V in enumerate(Vs):
            r = res[V]
            ax.semilogy(ps, np.maximum(r["resid"] / r["width"], 1e-16), "o-", color=PALETTE[i], label=f"V = {V:g}")
        ax.set_xlabel("參數個數（1, cos k, cos 2k, …）")
        ax.set_ylabel("最大殘差 / 帶寬")
        ax.legend(fontsize=7)
        ax.set_title("參數加到 7 個必然擬合")
        ax2 = fig.add_subplot(1, 2, 2)
        V = Vs[-1]
        r = res[V]
        kc = np.linspace(-math.pi, math.pi, 200)
        ax2.plot(kk, r["levels"], "ko", ms=5, label=f"精確 V = {V:g}")
        for p, col in ((2, PALETTE[0]), (3, PALETTE[1])):
            c = r["coefs"][p - 1]
            ax2.plot(kc, sum(c[j] * np.cos(j * kc) for j in range(p)), color=col, lw=1, label=f"{p} 個參數")
        ax2.set_xlabel("k")
        ax2.set_ylabel("能量")
        ax2.legend(fontsize=7)
        ax2.set_title("寬帶：兩參數的餘弦不夠")


# =============================================================================
# §2.12B 兩能階系統
# =============================================================================
@demo("2.12B", "C2 兩能階系統：氨的穿隧與電場", pages="pp. 129–132")
def ammonia_two_level(d, H=0.0, S=1.0, pEs=(0.0, 1.0, 2.0, 3.0), nt=121):
    Hm = np.array([[H, -S], [-S, H]])
    Pc = SA.c2_projectors_char()
    ep, en = _fl(Pc[1][:, 0]).ravel() * math.sqrt(2), _fl(Pc[-1][:, 0]).ravel() * math.sqrt(2)
    lv = d.value("ε(pE)（(2.12.34)）", np.array([[float(x) for x in SA.two_level(p, H, S)] for p in pEs]))
    lv_num = np.array([np.linalg.eigvalsh(SA.two_level_matrix(p, H, S)) for p in pEs])
    ts = d.value("t", np.linspace(0, TWO_PI / S, nt))
    Pup, Pdn = SA.tunnel_populations(ts, S)
    d.value("P_up、P_dn", (Pup, Pdn))
    Pdn_num = SA.tunnel_numeric(ts, H, S)
    nh = d.value("NH3 (3,3) 反轉線", SA.nh3_numbers())
    small = float(SA.two_level(0.05, H, S)[1]) - H
    d.say("(2.12.30b)：N 原子在上（|1⟩）或在下（|2⟩），穿隧矩陣元 −S；左右（上下）對調的 C2 與 𝓗 對易。")
    d.say("(2.12.32)：𝒫± 給 |±⟩ = (|1⟩ ± |2⟩)/√2，ε⁽⁺⁾ = H − S、ε⁽⁻⁾ = H + S；H = 0、S = 1 ⇒ −1、+1，分裂 2S = 2——與兩擺是同一個矩陣。")
    d.say("從 |1⟩ 出發：P_up = cos² St、P_dn = sin² St，週期 π/S = 3.1416、上→下 π/2S = 1.5708。")
    d.say("(2.12.33)–(2.12.34) 加電場：ε = H ± √(S² + (pE)²)：pE = 0, 1, 2, 3 → ±1, ±1.4142, ±2.2361, ±3.1623；小場 ≈ S + (pE)²/2S，大場 ≈ pE。")
    d.say("真的氨：ν = 23.8701 GHz ⇒ 2S = hν = 9.872×10⁻⁵ eV、週期 1/ν = 41.89 ps（引用值）。")
    d.check("(2.12.32) 𝒫± 的向量是本徵向量，ε = H ∓ S", np.concatenate([Hm @ ep - (H - S) * ep, Hm @ en - (H + S) * en]), np.zeros(4), tol=1e-12)
    d.check("第二種算法：(2.12.34) 閉式 ＝ numpy 對角化 (2.12.33)", lv, lv_num, tol=1e-12)
    d.check("穿隧 P_dn = sin² St ＝ expm 數值演化", Pdn, Pdn_num, tol=1e-9)
    d.check("小場：ε − H ≈ S + (pE)²/2S（pE = 0.05）", small, S + 0.05 ** 2 / (2 * S), tol=1e-6)
    d.check("NH3：2S = hν（eV）、週期 1/ν（ps）", [nh["2S_eV"], nh["period_ps"]], [SA.H_PLANCK_EV * SA.NH3_NU, 1e12 / SA.NH3_NU], tol=1e-9)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        pe = np.linspace(-4, 4, 200)
        ax.plot(pe, H - np.sqrt(S ** 2 + pe ** 2), color=PALETTE[0], label="$\\varepsilon_-$")
        ax.plot(pe, H + np.sqrt(S ** 2 + pe ** 2), color=PALETTE[1], label="$\\varepsilon_+$")
        ax.plot(pe, H + pe, "--", color="#999999", lw=0.8, label="漸近線 $H\\pm pE$")
        ax.plot(pe, H - pe, "--", color="#999999", lw=0.8)
        ax.plot(pEs, lv[:, 0], "o", color=PALETTE[0])
        ax.plot(pEs, lv[:, 1], "o", color=PALETTE[1])
        ax.set_xlabel("pE")
        ax.set_ylabel("能量")
        ax.legend(fontsize=7, loc="upper center")
        ax.set_title("(2.12.34) 迴避交叉")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(ts, Pup, color=PALETTE[0], label="$P_{up}=\\cos^2 St$")
        ax2.plot(ts, Pdn, color=PALETTE[1], label="$P_{dn}=\\sin^2 St$")
        ax2.set_xlabel("t")
        ax2.set_ylabel("機率")
        ax2.legend(fontsize=7, loc="center right")
        ax2.set_title("穿隧：N 原子上下翻")


@demo("2.12B", "外場掃過迴避交叉：Landau–Zener（書外補充）", pages="pp. 130–132")
def landau_zener_sweep(d, S=1.0, betas=(4.0, 0.25)):
    pf = d.value("跳到另一支的機率：公式", [SA.lz_formula(b, S) for b in betas])
    pn = d.value("跳到另一支的機率：數值積分", [SA.lz_numeric(b, S) for b in betas])
    lo, hi = (float(x) for x in SA.two_level(0.0, 0.0, S))
    bc = np.logspace(-1, 1.5, 120)
    d.value("β 曲線", (bc, np.exp(-np.pi * S ** 2 / bc)))
    d.say("把 (2.12.33) 的場線性掃過：pE = βt，兩條「對角」能階 ∓βt 在 t = 0 相交，穿隧 S 讓它們迴避（最小能隙 2S）。")
    d.say("書外補充（Landau–Zener）：從下面那支出發，掃完留在「跳到另一支」的機率 e^{−πS²/β}。")
    d.say("β = 4（快）：0.4559——幾乎直穿；β = 1/4（慢）：3.5×10⁻⁶——絕熱地沿雙曲線轉彎。")
    d.say("C2 對稱（pE = 0）把 |1⟩、|2⟩ 混成 |±⟩；場破壞 C2，大場時本徵態又回到 |1⟩ 或 |2⟩。")
    d.check("第二種算法：數值積分 iψ′ = 𝓗(t)ψ ＝ e^{−πS²/β}", pn, pf, tol=2e-3)
    d.check("交叉點（pE = 0）的最小能隙 = 2S", hi - lo, 2 * S, tol=1e-12)
    d.check_true("慢掃（β ≤ S²/2）兩種算法都 < 1e-4：絕熱跟隨", all(p < 1e-4 and q < 1e-4 for b, p, q in zip(betas, pf, pn) if b <= S ** 2 / 2))

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        pe = np.linspace(-4, 4, 200)
        ax.plot(pe, -pe, "--", color="#999999", lw=0.8, label="無穿隧（對角 $\\mp pE$）")
        ax.plot(pe, pe, "--", color="#999999", lw=0.8)
        ax.plot(pe, -np.sqrt(S ** 2 + pe ** 2), color=PALETTE[0], label="絕熱能階")
        ax.plot(pe, np.sqrt(S ** 2 + pe ** 2), color=PALETTE[0])
        ax.annotate("", xy=(0, S), xytext=(0, -S), arrowprops=dict(arrowstyle="<->", color=PALETTE[1]))
        ax.text(0.15, 0, "2S", color=PALETTE[1])
        ax.set_xlabel("pE = βt")
        ax.set_ylabel("能量")
        ax.legend(fontsize=7, loc="upper center")
        ax.set_title("迴避交叉")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.loglog(bc, np.exp(-np.pi * S ** 2 / bc), color=PALETTE[0], label="$e^{-\\pi S^2/\\beta}$")
        ax2.loglog(betas, pn, "s", color=PALETTE[1], label="數值積分")
        ax2.set_ylim(1e-8, 2)
        ax2.set_xlabel("掃描速率 β")
        ax2.set_ylabel("跳到另一支的機率")
        ax2.legend(fontsize=7, loc="lower right")
        ax2.set_title("Landau–Zener")


# =============================================================================
# §2.12C–D 散射、穿越矩陣
# =============================================================================
@demo("2.12C", "對稱方井的 S 矩陣：偶、奇兩個散射通道", pages="pp. 132–135")
def square_well_s_matrix(d, e=5.0, V=25.0, a=1.0):
    l, k = d.value("(l, k)（(2.12.37)）", SA.wavenumbers(e, V))
    S = d.value("S（(2.12.38)）", SA.s_matrix(e, V, a))
    Sd = SA.s_matrix_direct(e, V, a)
    dp, dm = d.value("(δ₊, δ₋)", SA.phase_shifts(e, V, a))
    d.value("|S₁₁|²、|S₂₁|²", (abs(S[0, 0]) ** 2, abs(S[1, 0]) ** 2))
    Xp, Xm = np.array([1.0, 1.0]) / math.sqrt(2), np.array([1.0, -1.0]) / math.sqrt(2)
    R2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    S0 = SA.s_matrix(e, 1e-12, a)
    x = d.value("x", np.linspace(-4, 4, 801))
    inside = np.abs(x) <= a
    Ap = math.cos(l * a) / math.cos(k * a + dp)
    Bm = -math.sin(l * a) / math.cos(k * a + dm)
    psi_p = d.value("偶駐波 (2.12.43)", np.where(inside, np.cos(l * x), Ap * np.cos(k * np.abs(x) + dp)))
    psi_m = d.value("奇駐波 (2.12.44)", np.where(inside, np.sin(l * x), -np.sign(x) * Bm * np.cos(k * np.abs(x) + dm)))
    d.say("(2.12.35)–(2.12.37)：井內位能 0、井外 V（ħ = 1、2m = 1）；e = E − V，井內 l = √(e + V)、井外 k = √e（書上筆誤：印成乘以／除以 h，應為除以 ħ）。")
    d.say("(2.12.38)：S 把兩個入射振幅 (I₁, I₂) 送到兩個出射振幅；書上筆誤：D ≡ −e^{2ika}(…) 多了負號（V → 0 時 S₁₂ 應為 1）。")
    d.say("C2（左右對調）與 S 對易 ⇒ (2.12.40) 本徵向量 𝒳± = (1, ±1)/√2，本徵值 e^{2iδ±}：散射拆成偶、奇兩個通道。")
    d.say("相移：tan(ka + δ₊) = (l/k) tan la、tan(ka + δ₋) = −(l/k) cot la；e = 5：δ₊ = −0.2919、δ₋ = −1.0675。")
    d.say("|S₁₁|² = 0.5098（反射）、|S₂₁|² = 0.4902（穿透）；偶／奇駐波 (2.12.43)(2.12.44) 在井外是 cos(k|x| + δ±)。")
    d.check("(2.12.38)（D 已更正）＝ 直接解 4 個邊界條件", S, Sd, tol=1e-10)
    d.check("S 么正、對稱、與 R 對易（C2）", np.hstack([S @ S.conj().T, S - S.T, S @ R2 - R2 @ S]),
            np.hstack([np.eye(2), np.zeros((2, 2)), np.zeros((2, 2))]), tol=1e-12)
    d.check("S𝒳± = e^{2iδ±}𝒳±（相移由閉式算）", np.concatenate([S @ Xp - np.exp(2j * dp) * Xp, S @ Xm - np.exp(2j * dm) * Xm]),
            np.zeros(4), tol=1e-10)
    d.check("偶、奇駐波在 x = a 斜率連續", [-l * math.sin(l * a), l * math.cos(l * a)],
            [-Ap * k * math.sin(k * a + dp), Bm * k * math.sin(k * a + dm)], tol=1e-10)
    d.check("V → 0：S₁₂ → 1；書上的號規 S_書 = −S", [S0[0, 1], *SA.s_matrix(e, V, a, book=True).ravel()],
            [1.0, *(-S).ravel()], tol=1e-8)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        top = 1.05 * max(np.abs(psi_p).max(), np.abs(psi_m).max())
        well = np.where(inside, -top - 0.7, -top - 0.2)
        ax.plot(x, well, color="#888888", lw=1, label="位能（示意）")
        ax.plot(x, psi_p, color=PALETTE[0], label="偶 $\\cos(k|x|+\\delta_+)$")
        ax.plot(x, psi_m, color=PALETTE[1], label="奇 $\\cos(k|x|+\\delta_-)$")
        ax.axvline(-a, ls=":", color="#888888", lw=0.8)
        ax.axvline(a, ls=":", color="#888888", lw=0.8)
        ax.set_xlabel("x")
        ax.set_ylabel("$\\psi$")
        ax.legend(fontsize=7, loc="upper right")
        ax.set_title(f"e = {e:g}：偶、奇駐波")
        ax2 = fig.add_subplot(1, 2, 2)
        _unit_circle(ax2)
        for z, lab, c in ((np.exp(2j * dp), "$e^{2i\\delta_+}$", PALETTE[0]), (np.exp(2j * dm), "$e^{2i\\delta_-}$", PALETTE[1]),
                          (S[0, 0], "$S_{11}$", PALETTE[2]), (S[1, 0], "$S_{21}$", PALETTE[3])):
            ax2.plot(z.real, z.imag, "o", color=c, ms=7)
            ax2.annotate(lab, (z.real, z.imag), textcoords="offset points", xytext=(6, 4), fontsize=9)
        ax2.set_xlim(-1.3, 1.3)
        ax2.set_ylim(-1.3, 1.3)
        ax2.set_title("S 的本徵值與矩陣元")


@demo("2.12C", "穿透率與 Ramsauer–Townsend 共振", pages="pp. 135–137")
def ramsauer_transmission(d, V=25.0, a=1.0, emin=0.2, emax=70.0, ne=350):
    es = d.value("e", np.linspace(emin, emax, ne))
    T = d.value("T(e)", SA.transmission(es, V, a))
    sample = (2.0, 5.0, 20.0, 50.0)
    Tdir = [abs(SA.s_matrix_direct(x, V, a)[1, 0]) ** 2 for x in sample]
    res = d.value("共振 e（2la = nπ）", SA.resonances(V, a, emax))
    Tres = [float(SA.transmission(x, V, a)) for x in res]
    cosd = [math.cos(p - m) for p, m in (SA.phase_shifts(x, V, a) for x in res)]
    ddiff = d.value("(δ₊ − δ₋) mod π", np.array([(lambda pm: (pm[0] - pm[1]) % math.pi)(SA.phase_shifts(x, V, a)) for x in es]))
    unit = [abs(SA.s_matrix(x, V, a)[0, 0]) ** 2 + abs(SA.s_matrix(x, V, a)[1, 0]) ** 2 for x in sample]
    d.say("穿透率 T = |S₂₁|² = 1/(1 + V² sin²(2la)/(4e(e + V)))（由 (2.12.38)，書外補的閉式）。")
    d.say("sin 2la = 0（2la = nπ）時 T = 1：井剛好容下整數個半波長，反射完全相消——Ramsauer–Townsend 效應。")
    d.say("V = 25、a = 1：e = 4π² − 25 = 14.4784、25π²/4 − 25 = 36.6850、9π² − 25 = 63.8264。")
    d.say("(2.12.48)–(2.12.49)：反射 ∝ cos(δ₊ − δ₋)，共振時 δ₊ − δ₋ = (2n+1)π/2（書上筆誤：印 nπ/2；(2.12.49) 前因子 2A⁻ 應為 A⁻/√2）。")
    d.check("第二種算法：T 閉式 ＝ |S₂₁|²（直接解邊界條件）", [float(SA.transmission(x, V, a)) for x in sample], Tdir, tol=1e-10)
    d.check("共振 2la = nπ：T = 1", Tres, [1.0] * len(res), tol=1e-12)
    d.check("共振時 cos(δ₊ − δ₋) = 0（反射消失）", cosd, [0.0] * len(res), tol=1e-9)
    d.check("|S₁₁|² + |S₂₁|² = 1（么正）", unit, [1.0] * len(sample), tol=1e-12)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(es, T, color=PALETTE[0])
        for r in res:
            ax.axvline(r, ls=":", color=PALETTE[1], lw=0.8)
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("e = E − V")
        ax.set_ylabel("T(e)")
        ax.set_title("穿透率：共振 T = 1")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(es, ddiff, ".", color=PALETTE[2], ms=2)
        ax2.axhline(math.pi / 2, ls="--", color="#888888", lw=0.8, label="$\\pi/2$")
        for r in res:
            ax2.axvline(r, ls=":", color=PALETTE[1], lw=0.8)
        ax2.set_ylim(0, math.pi)
        ax2.set_xlabel("e")
        ax2.set_ylabel("$(\\delta_+-\\delta_-)$ mod $\\pi$")
        ax2.legend(fontsize=7)
        ax2.set_title("相移差：共振時 = $\\pi/2$")


@demo("2.12D", "穿越矩陣 C：台階相乘、det C = 1、C 與 S 互換", pages="pp. 137–138")
def crossing_matrix_well(d, e=5.0, V=25.0, a=1.0, w=2.0, emin=0.2, emax=60.0, ne=300):
    C = d.value("C（(2.12.51)）", SA.crossing_well(e, V, a))
    Cs = SA.crossing_well_steps(e, V, a)
    S = SA.s_matrix(e, V, a)
    Sc, Cb = SA.s_from_c(C), SA.c_from_s(S)
    d.value("書上 S₁₁ = C₂₁/C₁₂（筆誤）與更正 C₂₁/C₁₁", (C[1, 0] / C[0, 1], C[1, 0] / C[0, 0]))
    es = d.value("e", np.linspace(emin, emax, ne))
    Cl = np.array([SA.crossing_well(x, V, a) for x in es])
    c11, c12 = d.value("|C₁₁|²、|C₁₂|²", (np.abs(Cl[:, 0, 0]) ** 2, np.abs(Cl[:, 0, 1]) ** 2))
    bg = d.value("習題 2.12.2 幾何作圖 (k, δ, E)", SA.bound_geometric(V, w))
    bf = d.value("有限差分 E", SA.bound_fd(V, w))
    d.say("(2.12.50)：一個位能台階的穿越矩陣把右邊的 (R₂, L₂) 送到左邊的 (R₁, L₁)（書上筆誤：g_j 的 2m/ħ 應為 2m/ħ²）。")
    d.say("(2.12.51)：方井的 C ＝ 兩個台階相乘（外 → 井、井 → 外，g = ik、il）；det C = 1、T = 1/|C₁₁|²。")
    d.say("(2.12.52)：C 與 S 互換；書上筆誤：S₁₁ = C₂₁/C₁₂ 應為 C₂₁/C₁₁。")
    d.say("C 的好處是可以串接：週期位能就是一串 C 相乘（下一個演示）。")
    d.say("e < 0 的束縛態（習題 2.12.2，井寬 w = 2）：k = √V sin δ 與 k = (nπ − 2δ)/w 的交點 ⇒ E = 1.7068、6.7379、14.7262、24.0717。")
    d.check("(2.12.51) 閉式 ＝ 兩個台階 (2.12.50b) 相乘", C, Cs, tol=1e-10)
    d.check("det C = 1", np.linalg.det(C), 1.0, tol=1e-10)
    d.check("(2.12.52a) 由 C 算 S（S₁₁ = C₂₁/C₁₁）＝ (2.12.38)", Sc, S, tol=1e-10)
    d.check("(2.12.52b) 由 S 算回 C", Cb, C, tol=1e-10)
    d.check("T = 1/|C₁₁|² ＝ |S₂₁|²", 1 / abs(C[0, 0]) ** 2, abs(S[1, 0]) ** 2, tol=1e-12)
    d.check("第二種算法：束縛態幾何作圖 ＝ 有限差分", [x[2] for x in bg], bf, tol=1e-6)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.semilogy(es, c11, color=PALETTE[0], label="$|C_{11}|^2 = 1/T$")
        ax.semilogy(es, np.maximum(c12, 1e-12), color=PALETTE[1], label="$|C_{12}|^2 = 1/T - 1$")
        ax.set_xlabel("e = E − V")
        ax.legend(fontsize=7)
        ax.set_title("穿越矩陣元（det C = 1）")
        ax2 = fig.add_subplot(1, 2, 2)
        dl = np.linspace(0, math.pi / 2, 200)
        ax2.plot(dl, math.sqrt(V) * np.sin(dl), color="k", label="$k=\\sqrt{V}\\sin\\delta$")
        for nn in range(1, len(bg) + 1):
            ax2.plot(dl, (nn * math.pi - 2 * dl) / w, "--", color=PALETTE[nn % len(PALETTE)], lw=0.9, label=f"n = {nn}")
        for kx, dx, _E in bg:
            ax2.plot(dx, kx, "o", color=PALETTE[3], ms=6)
        ax2.set_ylim(0, math.sqrt(V) * 1.15)
        ax2.set_xlabel("$\\delta$")
        ax2.set_ylabel("k")
        ax2.legend(fontsize=6, loc="upper left", ncol=2)
        ax2.set_title("習題 2.12.2：束縛態的幾何作圖")


@demo("2.12D", "WKB 穿越矩陣：位障 × 山谷 → 能帶與穿隧參數 S", pages="pp. 138–141")
def wkb_barrier_valley_bands(d, theta=3.0, n=6, Vp=10.0, vps=(4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0)):
    Cb = d.value("C_barrier（(2.12.54)）", SA.c_barrier(theta))
    al = d.value("α", np.linspace(0, TWO_PI, 721))
    ht = d.value("½ tr(C_b C_v)", np.array([0.5 * np.trace(Cb @ SA.c_valley(x)).real for x in al]))
    r = math.sqrt(1 + theta ** 2)
    prod = Cb @ SA.c_valley(0.7)
    ms = list(range(1, (n + 1) // 2))
    alphas = [math.acos(math.cos(TWO_PI * mm / n) / r) for mm in ms]
    powers = [np.linalg.matrix_power(Cb @ SA.c_valley(x), n) for x in alphas]
    clus, tbm = [], []
    for j in (0, 1):
        clus.extend(SA.wkb_cluster(0.0, 1.0, theta, n, j))
        Sj = (-1) ** j / (TWO_PI * r)
        tbm.extend(-2 * Sj * math.cos(TWO_PI * mm / n) for mm in range(n))
    wk = d.value(f"wkb_vs_exact(V′ = {Vp:g})", SA.wkb_vs_exact(Vp))
    a0, b1 = SA.mathieu_edges(Vp, 1)[0]
    sweep = d.value("V′ 掃描：(V′, 精確帶寬, WKB 4S)", [(v, SA.wkb_vs_exact(v)["exact"], SA.wkb_vs_exact(v)["wkb"]) for v in vps])
    d.say("(2.12.53)–(2.12.55)：WKB 下，位障的穿越矩陣只看 θ = e^{∫|k|dx}，山谷只看相位 α = ∫k dx。")
    d.say("(2.12.56)–(2.12.57)：一個週期 C_b C_v 的半跡 √(1+θ²) cos α；n 個週期接成環要 [C_bC_v]^n = 1 ⇒ √(1+θ²) cos α = cos(2πm/n)。")
    d.say("書上筆誤：(2.12.56) 的 (2,1) 元印 −iθe^{−iα}，應為 −iθe^{iα}（跡不受影響）。")
    d.say("θ 大時能帶只在 α ≈ (j + ½)π 附近一小段：(2.12.58)–(2.12.60) 能階簇 E_j − (−1)^j(ħω/π)cos k/√(1+θ²) ＝ 緊束縛 H − 2S cos k。")
    d.say("S = (−1)^j ħω/(2π√(1+θ²))（書上筆誤：「依 (−i)^j 交替」應為 (−1)^j）；Mathieu V′ = 10 最低帶：精確 0.0100、WKB 0.0089（比 0.8958）。")
    d.check("(2.12.57) ½ tr(C_b C_v) = √(1+θ²) cos α", ht, r * np.cos(al), tol=1e-12)
    d.check("det C_b = det C_v = 1；(2,1) 元 = −iθe^{iα}",
            [np.linalg.det(Cb), np.linalg.det(SA.c_valley(0.7)), prod[1, 0]], [1.0, 1.0, -1j * theta * np.exp(0.7j)], tol=1e-12)
    d.check("[C_bC_v]^n = 1（在 √(1+θ²) cos α = cos(2πm/n) 的 α）", np.hstack(powers), np.hstack([np.eye(2)] * len(powers)), tol=1e-9)
    d.check("(2.12.60) 能階簇 ＝ 緊束縛 H − 2S cos k（j = 0、1）", clus, tbm, tol=1e-12)
    d.check("第二種算法：Mathieu 精確帶寬 scipy ＝ Fourier 矩陣對角化", wk["exact"], b1 - a0, tol=1e-8)

    @d.plot(size=(10, 3.9))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.fill_between(al, -1, 1, where=np.abs(ht) <= 1, color=PALETTE[2], alpha=0.3, label="能帶 |½tr| ≤ 1")
        ax.plot(al, ht, color=PALETTE[0], label="$\\sqrt{1+\\theta^2}\\cos\\alpha$")
        ax.axhline(1, color="#888888", lw=0.6)
        ax.axhline(-1, color="#888888", lw=0.6)
        ax.set_xlabel("$\\alpha$")
        ax.legend(fontsize=7, loc="upper right")
        ax.set_title(f"θ = {theta:g}：窄帶在 α ≈ (j+½)π")
        ax2 = fig.add_subplot(1, 2, 2)
        sv = np.array(sweep)
        ax2.semilogy(sv[:, 0], sv[:, 1], "o-", color=PALETTE[0], label="精確（Mathieu）")
        ax2.semilogy(sv[:, 0], sv[:, 2], "s--", color=PALETTE[1], label="WKB 4S")
        ax2.set_xlabel("V′")
        ax2.set_ylabel("最低帶寬")
        ax2.legend(fontsize=7)
        ax2.set_title("WKB 穿隧帶寬 vs 精確")
