# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch7.py 複製；請改 harter_sym 那份再同步。
r"""
ch7.py —— 第 7 章 R3 and U2 Coupling, Rotors and Oscillators（書上 Ch. 7：Theory and Application of Symmetry
Representation Products, Continuous Rotation Groups）的演示（30 個）

（相對路徑以 C:\mypython\manim\projects\harter_sym\codes\ 為基準；數學取自 utils/sym_coup.py（SC）、utils/sym_rot.py（RT）、
utils/sym_oct.py（SO）；書上的筆誤照 ref/md/ch07_formulas.md 用更正後的式子，另在說明裡註明。）

hyperfine_coupled_states —— §7.1A —— ½⊗½ = 1⊕0：降算子、Racah、sympy 三種 CG 表；aJ^p·J^e 的三重態 +a/4、單重態 −3a/4
hydrogen_21cm_breit_rabi —— §7.1A —— 書上常數算 a = 1422.17 MHz、21 cm 線；加磁場的 Breit–Rabi 圖（4×4 對角化 ＝ 解析式）
p2_terms_pauli —— §7.1B —— (np)² 的 Pauli 允許項 ¹S ³P ¹D（數值 ＝ (7.2.34) 對稱性）、(7.1.17) 拉伸 CG、1⊗1 表的交換對稱
spin_orbit_fine_structure —— §7.1C —— ⟨S·l⟩ = l/2、−(l+1)/2；氫 2p 分裂 (3/2)a_so ＝ Dirac (7.1.27) ＝ α²/32
p2_ls_jj_correlation —— §7.1C —— (2p)² 從 LS（Slater F2）到 jj（ζl·s）的相關圖，同 J 不交叉
coupling_cone_cg99 —— §7.1D —— C^{9 9 J}_{m −m 0} 與向量錐的古典範圍、節點數 j1+j2−J、投影定理
vector_products_spherical —— §7.2A —— [A¹×B¹]^k_q：點積、叉積、無跡張量；(7.2.7) 么正表（更正一格）、[r r]² = √(2/3)X²
scalar_coupling_factorization —— §7.2B —— C^{jj0} = (−1)^{j−m}/√(2j+1)、純量態不變、因式分解引理 (7.2.25) 的數值積分
wigner_3j_symmetry —— §7.2C —— 3j 表、置換／反號對稱、j1 = j2 的交換對稱、3j 正交
racah_boson_su2_formulas —— §7.2D —— Racah 式 (7.2.57)、Schwinger 玻色子 (7.2.54)（補 ½ 次方）、(7.2.50)、SU(2) 多項式表示與特徵標
spin_half_j1_tensors —— §7.3A —— 自旋 ½ 與 j = 1 的 T^k_q（(7.3.3)、(7.3.12)）、R J_z R†、Fig. 7.3.1 的期望值
unit_tensor_tables —— §7.3A —— 單位張量 v^k_q 的表（Table 7.1–7.2）、跡正交、E_24 的展開 (7.3.15)
wigner_eckart_ratio —— §7.3B —— 由 J 做的 T¹、T²：矩陣元 ÷ CG = 約化矩陣元；單位張量 (7.3.22) 由 (7.3.20b) 重算
crystal_field_d_shell —— §7.3C —— d 軌域在 V⁽⁴⁾ 下 T2 −4Dq、E +6Dq（Wigner–Eckart ＝ 球面直接積分）
crystal_field_f_shell —— §7.3C —— f 殼的 V⁽⁴⁾、V⁽⁶⁾ 分裂（T1u／T2u 更正）與混合參數 ν 的能階圖
reduced_matrix_6j —— §7.3D —— ⟨l‖X^k‖l⟩ 兩式、氫 ⟨r⁴⟩、6j 三種算法、d² 的約化因子 4/7
rigid_rotor_re_surface —— §7.4A —— 剛體轉子 RE 曲面 (7.4.5) ＝ 張量式 (7.4.10)、量子能階等高線、錐角、對稱陀螺
asymmetric_rotor_levels —— §7.4A —— J = 10 不對稱陀螺（Fig. 7.4.2）：成對能階、D2 標記 (7.4.16)、超精細分裂、相關圖 Fig. 7.4.4
sf6_octahedral_clusters —— §7.4B —— J = 30 八面體陀螺的 C4／C3 叢、分裂樣式 (7.4.20)–(7.4.21)、分隔線角、(7.4.22)
t46_mixed_tensor —— §7.4B —— T^{4,6}(ν)：(7.4.24) 號的更正、能階隨 ν、C2 叢 0₂↑O、1₂↑O
spinor_euler_states —— §7.5A —— Euler 角旋量 (7.5.2)、自旋向量、2π 變號
spinor_crank_evolution —— §7.5B —— H → (ω0, ω) (7.5.5)、e^{−iω0t}R[φθωt] ＝ e^{−iHt}、自旋向量繞曲柄進動
oscillator_spin_variables —— §7.5C —— 二維振子 = 兩態系統：Lissajous 解析 ＝ solve_ivp、(J_x, J_y, J_z) ＝ 自旋向量、H_c 守恆
polarization_ellipse_stokes —— §7.5D —— 偏振橢圓 (7.5.20)、Stokes 向量的圓／線兩種算法 (7.5.25)、半角變全角
faraday_birefringence —— §7.5E —— Faraday 旋轉（繞 C 軸）與雙折射（繞 A 軸）的 Stokes 進動
lissajous_closure_beats —— §7.5E —— 閉合條件 (7.5.33)–(7.5.34) 的玫瑰軌跡、拍頻 (7.5.31)、局域模能量轉移
anharmonic_local_modes —— §7.5F —— 非諧 RE 曲面 (7.5.39)：分岔 a_x I = Ω、局域模角 60°、70.53°、量子雙重態
h2plus_lcao —— §7.6A —— H₂⁺ 的 LCAO：S、A、B 閉式 ＝ 數值積分、V± (7.6.24) ＝ 廣義本徵值、極小 2.4928
h2_heitler_london_mo —— §7.6A —— H₂ 的 Heitler–London、MO、CI 位能曲線，三種 4×4 同本徵值，Fig. 7.6.3 的相關
hybrid_orbitals_huckel —— §7.6B —— 混成鍵角、XY₂ 組態 s^{1.6}p^{4.4}、Hückel 苯與丁二烯、八面體配位基的對稱組合
"""
import math

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_3j as _w3j

from .core import PALETTE, demo, load
from matplotlib.patches import Rectangle  # noqa: E402（core 先設好 Agg）

SC = load("sym_coup")
RT = load("sym_rot")
SO = load("sym_oct")
H_ = SC.HALF

SECTIONS = [
    ("7.1A", "Two-Particle Spin States: Hydrogen Hyperfine Structure"),
    ("7.1B", "Two-Electron Atomic Configurations"),
    ("7.1C", "Spin-Orbital Coupling"),
    ("7.1D", "Geometrical Interpretation of Angular-Momentum Coupling"),
    ("7.2A", "Scalars, Vectors, and Tensors"),
    ("7.2B", "The General R3 Scalar Coupling"),
    ("7.2C", "Wigner 3j Coefficients and Symmetry Relations"),
    ("7.2D", "Clebsch-Gordan and Wigner Coefficient Formulas"),
    ("7.3A", "Construction of R3 Tensor Operators"),
    ("7.3B", "The Wigner-Eckart Theorem for R3"),
    ("7.3C", "Evaluation of Crystal Field Splitting"),
    ("7.3D", "Evaluation of Reduced Matrix Elements"),
    ("7.4A", "Rigid Rotors (D∞ ⊃ D2 Symmetry)"),
    ("7.4B", "Semirigid Spherical Tops (Octahedral Symmetry)"),
    ("7.5A", "Euler-Angle Definition of Spinor States"),
    ("7.5B", "Axis-Angle Definition of Spinor Operators"),
    ("7.5C", "Rotational Angle Parameters for a 2D Harmonic Oscillator"),
    ("7.5D", "Polarization Ellipsometry Coordinates"),
    ("7.5E", "Generalized Lissajous Trajectories and Related Dynamics"),
    ("7.5F", "Rotational Energy Surface Description of Anharmonic Vibrations"),
    ("7.6A", "Electronic Models for Diatomic Molecules"),
    ("7.6B", 'How to "Point" Electronic Orbitals'),
]

IRC = {"A_1": PALETTE[0], "A_2": PALETTE[1], "E": PALETTE[2], "T_1": PALETTE[3], "T_2": PALETTE[4], "B_1": PALETTE[5], "B_2": PALETTE[6]}


# ---------------------------------------------------------------- 小工具
def _n(M):
    """sympy Matrix／數 → numpy complex 陣列。"""
    return np.array(sp.Matrix(M).evalf(), dtype=complex)


def _fl(M):
    return np.real(_n(M))


def _lev(ax, x, y, color, text=None, w=0.6, fs=8):
    """能階圖的一條水平線（可加標籤）。"""
    ax.hlines(y, x - w / 2, x + w / 2, color=color, lw=2)
    if text:
        ax.text(x + w / 2 + 0.05, y, text, va="center", fontsize=fs)


def _sph_grid(nb, ng):
    """β ∈ [0°, 180°]、γ ∈ [0°, 360°] 的網格（度）→ (β, γ)。"""
    G, Bt = np.meshgrid(np.linspace(0.0, 360.0, ng), np.linspace(0.0, 180.0, nb))
    return Bt, G


def _unit(Bt, G):
    b, g = np.radians(Bt), np.radians(G)
    return np.stack([np.sin(b) * np.cos(g), np.sin(b) * np.sin(g), np.cos(b)], axis=-1)


def _sphere_map(ax, fig, G, Bt, F, title, cmap="viridis"):
    cs = ax.contourf(G, Bt, F, 30, cmap=cmap)
    fig.colorbar(cs, ax=ax, fraction=0.046)
    ax.set_xlabel(r"$\gamma$（度）")
    ax.set_ylabel(r"$\beta$（度）")
    ax.invert_yaxis()
    ax.set_title(title)
    ax.grid(False)
    return cs


# ======================================================================== §7.1A
@demo("7.1A", "氫原子超精細結構：½⊗½ = 1⊕0", pages="pp. 553–558")
def hyperfine_coupled_states(d, beta=60.0):
    M, rows, cols = SC.cg_table(H_, H_)
    C = d.value("CG表(7.1.7)", _fl(M))
    d.value("列(m_p,m_e)", [f"({a},{b})" for a, b in rows])
    d.value("行(J,M)", [f"({a},{b})" for a, b in cols])
    Cl = _fl(SC.cg_table(H_, H_, "lowering")[0])
    Cr = _fl(SC.cg_table(H_, H_, "racah")[0])
    Hm = d.value("J^p·J^e(4×4)", _fl(SC.hyperfine_matrix()))
    ev = d.value("本徵值(單位a)", np.linalg.eigvalsh(Hm))
    form = sorted((J * (J + 1) - 1.5) / 2 for J in (1, 1, 1, 0))
    Dp = d.value("C†(D½⊗D½)C", _fl(SC.d_half_product(beta)))
    d.say("兩個自旋 ½（質子、電子）有 4 個乘積態 |m_p⟩|m_e⟩；½⊗½ = 1⊕0，C†(D^½⊗D^½)C = D¹⊕D⁰ (7.1.6)")
    d.say(f"左上 3×3 就是 D¹(0β0)：β = {beta:g}° 時 (1,1) 元 = cos²(β/2) = {Dp[0, 0]:.4f}（書上筆誤：(7.1.6a) 印 sin²）")
    d.say("從 |↑↑⟩ 用 J₋ = J₋^p + J₋^e 降一次 (7.1.8)–(7.1.10)：|1 0⟩ = (|↑↓⟩ + |↓↑⟩)/√2；與它正交得單重態 |0 0⟩ = (|↑↓⟩ − |↓↑⟩)/√2 (7.1.11)")
    d.say("接觸相互作用 aJ^p·J^e = (a/2)[J(J+1) − 3/4 − 3/4] (7.1.13)：三重態 +a/4（3 個）、單重態 −3a/4（1 個），間隔正好是 a (7.1.14)")
    d.say("三重態對交換 p↔e 對稱、單重態反對稱（看 CG 表 |↑↓⟩、|↓↑⟩ 兩列的號）")
    d.check("降算子 (7.1.8)–(7.1.11) ＝ sympy 的 CG", Cl, C)
    d.check("Racah 式 (7.2.57) ＝ sympy 的 CG", Cr, C)
    d.check("＝ 書上的表 (7.1.7)", C, _fl(SC.CG_717_BOOK))
    d.check("4×4 對角化 ＝ ½[J(J+1) − 3/2]（1/4 三次、−3/4 一次）", ev, form)
    d.check("C†(D½⊗D½)C 左上 3×3 ＝ RT.wigner_d(1, β)", Dp[:3, :3], RT.wigner_d(1, beta))
    d.check("(1,1) 元 = cos²(β/2)", Dp[0, 0], math.cos(math.radians(beta) / 2) ** 2)

    @d.plot(size=(9.5, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.hlines(0, 0, 1, color="gray", lw=2)
        ax.text(0.5, 0.06, "4 個乘積態", ha="center", fontsize=8)
        _lev(ax, 2.0, 0.25, PALETTE[0], "三重態 J=1（3 個）+a/4", w=0.8)
        _lev(ax, 2.0, -0.75, PALETTE[1], "單重態 J=0（1 個）−3a/4", w=0.8)
        for y, c in ((0.25, PALETTE[0]), (-0.75, PALETTE[1])):
            ax.plot([1, 1.6], [0, y], ls=":", color=c)
        ax.annotate("", xy=(1.45, -0.75), xytext=(1.45, 0.25), arrowprops=dict(arrowstyle="<->"))
        ax.text(1.38, -0.25, "a", ha="right")
        ax.set_xlim(-0.1, 4.6)
        ax.set_xticks([])
        ax.set_ylabel("能量（單位 a）")
        ax.set_title("接觸相互作用 (7.1.13)")
        ax2 = fig.add_subplot(1, 2, 2)
        names = [r"$|\uparrow\uparrow\rangle$", r"$|\uparrow\downarrow\rangle$", r"$|\downarrow\uparrow\rangle$", r"$|\downarrow\downarrow\rangle$"]
        xs = np.arange(4)
        for k, (J, Mz) in enumerate([(1, 1), (1, 0), (1, -1), (0, 0)]):
            ax2.bar(xs + (k - 1.5) * 0.2, C[:, k], width=0.2, color=PALETTE[k], label=f"$|{J},{Mz}\\rangle$")
        ax2.set_xticks(xs)
        ax2.set_xticklabels(names)
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_ylabel("耦合係數 C")
        ax2.set_title("CG 表 (7.1.7) 的四行")
        ax2.legend(fontsize=7)


@demo("7.1A", "21 cm 線與 Breit–Rabi 圖", pages="pp. 558–561")
def hydrogen_21cm_breit_rabi(d, x_max=2.0, n_x=41):
    nb = SC.hyperfine_numbers()
    names = {"a_erg": "a(erg)", "a_MHz": "a/h(MHz)", "a_over_2pi": "a/2π(erg)", "nu_MHz": "ν觀測(MHz)", "E_eV": "hν(eV)",
             "E_erg": "hν(erg)", "wavenumber": "波數(1/cm)", "wavelength_cm": "波長(cm)"}
    for k, nm in names.items():
        d.value(nm, nb[k])
    red = d.value("乘約化質量因子(MHz)", nb["a_MHz"] * (1 + 1 / 1836.15267343) ** -3)
    Jh = RT.jmat(0.5)
    one = np.eye(2)
    HF = np.real(sum(np.kron(Jh[k], one) @ np.kron(one, Jh[k]) for k in ("Jx", "Jy", "Jz")))
    Sz = np.real(np.kron(one, Jh["Jz"]))
    xs = d.value("x = g_eμ_B B/a", np.linspace(0.0, x_max, n_x))
    num = d.value("Breit–Rabi能階(單位a)", np.array([np.linalg.eigvalsh(HF + x * Sz) for x in xs]))
    ana = np.array([sorted([0.25 + x / 2, 0.25 - x / 2, -0.25 + 0.5 * math.hypot(1, x), -0.25 - 0.5 * math.hypot(1, x)]) for x in xs])
    d.say("(7.1.12)：a = (8π/3)g_eβ_e g_pβ_p|ψ_1s(0)|²，|ψ_1s(0)|² = 1/(πa₀³)；書上的常數給 "
          f"a = {nb['a_erg']:.4e} erg = h × {nb['a_MHz']:.2f} MHz")
    d.say(f"書上筆誤：(7.1.15) 印 a = 1.500×10⁻¹⁸ erg，那正好是 a/2π = {nb['a_over_2pi']:.4e}（h 與 ħ 混了）")
    d.say(f"觀測 ν = 1420.405751800 MHz：hν = {nb['E_eV']:.4e} eV（書 p. 559 印 10⁻⁵，應 10⁻⁶）、"
          f"{nb['wavenumber']:.6f} cm⁻¹、λ = {nb['wavelength_cm']:.3f} cm——星際氫的 21 cm 線")
    d.say(f"理論比觀測大約 0.1%：主要是約化質量 (1 + m_e/m_p)⁻³，乘上後 {red:.2f} MHz")
    d.say("加磁場（只算電子的 Zeeman 項 x S_z^e，x = g_eμ_B B/a）：m_F = ±1 的 1/4 ± x/2 是直線，"
          "m_F = 0 的兩條 −1/4 ± ½√(1+x²) 互相排斥（Breit–Rabi）")
    d.check("a/h = 1422.17 MHz（書上的常數）", nb["a_MHz"], 1422.17, tol=1e-5)
    d.check("hν(eV) ＝ 波數 × hc（hc = 1.23984198×10⁻⁴ eV·cm）", nb["E_eV"] / (nb["wavenumber"] * 1.23984198e-4), 1.0, tol=1e-8)
    d.check("a/2π = 1.4998×10⁻¹⁸ erg（書上 (7.1.15) 印的數）", nb["a_over_2pi"] / 1.4998e-18, 1.0, tol=1e-4)
    d.check("Breit–Rabi：4×4 對角化 ＝ 解析式", num, ana, tol=1e-12)
    d.check("x = 0：+1/4（3 個）、−3/4（1 個）", num[0], [-0.75, 0.25, 0.25, 0.25], tol=1e-12)

    @d.plot(size=(9.5, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        curves = [(0.25 + xs / 2, r"$F=1, m_F=+1$"), (0.25 - xs / 2, r"$F=1, m_F=-1$"),
                  (-0.25 + 0.5 * np.hypot(1, xs), r"$F=1, m_F=0$"), (-0.25 - 0.5 * np.hypot(1, xs), r"$F=0, m_F=0$")]
        for k, (y, lab) in enumerate(curves):
            ax.plot(xs, y, color=PALETTE[k], label=lab)
        for k in range(4):
            ax.plot(xs[::4], num[::4, k], "o", ms=3, mfc="none", color="k")
        ax.set_xlabel(r"$x = g_e\mu_B B/a$")
        ax.set_ylabel("能量（單位 a）")
        ax.set_title("Breit–Rabi（線＝解析，○＝對角化）")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        vals = [nb["a_MHz"], red, nb["nu_MHz"]]
        ax2.bar(range(3), vals, color=PALETTE[:3])
        for k, v in enumerate(vals):
            ax2.text(k, v + 0.1, f"{v:.2f}", ha="center", fontsize=8)
        ax2.set_xticks(range(3))
        ax2.set_xticklabels(["書上常數", "乘約化質量", "觀測"])
        ax2.set_ylim(1418, 1423.5)
        ax2.set_ylabel("頻率（MHz）")
        ax2.set_title("21 cm 線的頻率")


# ======================================================================== §7.1B
@demo("7.1B", "兩電子組態 (np)²：Pauli 只留 ¹S、³P、¹D", pages="pp. 560–564")
def p2_terms_pauli(d, l=1, j1=2, j2=1, m1=1, m2=0):
    terms = d.value("等價(np)²的項", SC.two_electron_terms(l, l, True))
    sym = SC.terms_by_symmetry(l, l, True)
    pp = d.value("不等價npn'p的項", SC.two_electron_terms(l, l, False))
    hund = d.value("Hund次序(低→高)", SC.hund_order(list(terms)))
    st, stb = SC.stretched_cg(j1, j2, m1, m2), SC.stretched_cg(j1, j2, m1, m2, book=True)
    ex = SC.cg(j1, j2, j1 + j2, m1, m2, m1 + m2)
    d.value("(7.1.17)更正", str(sp.nsimplify(st)))
    d.value("(7.1.17)照印", str(sp.nsimplify(stb)))
    err = max(abs(float(SC.stretched_cg(j1, j2, a, b)) - SC.cg_float(j1, j2, SC.S_(j1) + SC.S_(j2), a, b, a + b))
              for a in SC.ms(j1) for b in SC.ms(j2))
    T, rows, cols = SC.cg_table(l, l)
    Tn = d.value("l⊗l CG表(7.1.19)", _fl(T))
    swap = [rows.index((b, a)) for a, b in rows]
    sgn = np.array([(-1) ** int(2 * l - J) for J, _ in cols], float)
    nst = 2 * (2 * l + 1)
    d.say(f"(np)²：每個電子 {2 * l + 1} 個軌道 × 2 個自旋，乘積空間 {nst ** 2} 維；l⊗l = {'⊕'.join(str(L) for L in range(2 * l, -1, -1))} (7.1.18)")
    d.say(f"最大 J 的耦合係數 (7.1.17)：例 C^{{{j1} {j2} {j1 + j2}}}_{{{m1} {m2} {m1 + m2}}} = {sp.nsimplify(st)}；"
          f"書上筆誤：分母第四個印 (j1+m2)!，應 (j2+m2)!（照印給 {sp.nsimplify(stb)}）")
    d.say("(7.2.34)：C^{l l L}_{m2 m1 M} = (−1)^{2l−L}C^{l l L}_{m1 m2 M} ⇒ 偶 L 的軌道對稱、奇 L 反對稱；自旋 S = 1 對稱、S = 0 反對稱")
    d.say(f"Pauli 要總波函數反對稱 (7.1.20)–(7.1.21)：只剩 {terms}，共 {sum(terms.values())} = C({nst},2)；不等價的 npn'p 全留，共 {sum(pp.values())}")
    d.say(f"Hund：{' < '.join(hund)}（＝ Slater 模型 −5F₂、F₂、10F₂ 的次序）；書上筆誤：Fig. 7.1.2 圖說的 ³D 應 ³P")
    d.check_true("數值（L²、S² 同時對角化）＝ (7.2.34) 的對稱性＋Pauli", terms == sym)
    d.check("總態數 = C(2(2l+1), 2)", sum(terms.values()), math.comb(nst, 2))
    d.check("不等價 npn'p 全留：(2(2l+1))² 個", sum(pp.values()), nst ** 2)
    d.check("(7.1.17)（更正 (j2+m2)!）＝ sympy 的 CG", float(st), float(ex))
    d.check("(7.1.17) 對所有 m ＝ cg_float（最大誤差）", err, 0.0, tol=1e-12)
    d.check_true("照印的 (j1+m2)! 給錯的值", abs(float(stb) - float(ex)) > 1e-3)
    d.check("交換 m1↔m2 乘 (−1)^{2l−L} (7.2.34)", Tn[swap, :], Tn * sgn)
    d.check_true("Hund 次序 ＝ Slater F₂ 模型的次序（l = 1）", l != 1 or hund == sorted(SC.SLATER_P2, key=SC.SLATER_P2.get))

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        im = ax.imshow(Tn, cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([f"{a},{b}" for a, b in cols], rotation=90, fontsize=6)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([f"{a},{b}" for a, b in rows], fontsize=6)
        ax.set_xlabel("(L, M)")
        ax.set_ylabel(r"$(m_1, m_2)$")
        ax.set_title(f"${l}\\otimes{l}$ 的耦合係數 (7.1.19)")
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.046)
        ax2 = fig.add_subplot(1, 2, 2)
        keys = sorted(set(terms) | set(pp), key=lambda t: (SC.SPEC.index(t[1]), t[0]))
        xs = np.arange(len(keys))
        ax2.bar(xs - 0.2, [terms.get(k, 0) for k in keys], 0.4, color=PALETTE[0], label="等價 (np)²")
        ax2.bar(xs + 0.2, [pp.get(k, 0) for k in keys], 0.4, color=PALETTE[1], label="不等價 npn'p")
        ax2.set_xticks(xs)
        ax2.set_xticklabels([f"$^{{{k[0]}}}{k[1]}$" for k in keys])
        ax2.set_ylabel("態數 (2S+1)(2L+1)")
        ax2.set_title("Pauli 允許的項 (7.1.20)–(7.1.21)")
        ax2.legend()


# ======================================================================== §7.1C
@demo("7.1C", "自旋–軌道耦合與氫的精細結構", pages="pp. 564–566")
def spin_orbit_fine_structure(d, l=1, n_max=3):
    so = SC.spin_orbit(l)
    js = sorted(so, reverse=True)
    d.value("j", js)
    vals = d.value("⟨S·l⟩", np.array([so[j][0] for j in js]))
    degs = d.value("簡併", np.array([so[j][1] for j in js]))
    err = max(abs(SC.spin_orbit(ll)[j][0] - 0.5 * (j * (j + 1) - ll * (ll + 1) - 0.75)) for ll in (1, 2, 3) for j in (ll + 0.5, ll - 0.5))
    fs = SC.fine_structure()
    for k in ("shift1s_eV", "d2p_eV", "d2p_cm", "d2p_GHz", "d2p_so_eV", "d2p_book_eV"):
        d.value(k, fs[k])
    lad = []
    for n in range(2, n_max + 1):
        for k2 in range(1, 2 * n, 2):
            j = k2 / 2
            names = [f"{n}{'spdfgh'[ll]}_{{{k2}/2}}" for ll in range(n) if abs(ll - j) == 0.5]
            lad.append((n, j, "$" + ",".join(names) + "$", (SC.dirac_level(n, j) + 1 / (2 * n * n)) * SC.HARTREE_CM))
    d.value("Dirac位移(1/cm)", [(n, j, round(y, 6)) for n, j, _, y in lad])
    a2 = SC.ALPHA ** 2
    d.say("單電子 l⊗½ = (l+½)⊕(l−½) (7.1.24)；S·l = ½[J² − l² − S²] ⇒ ⟨S·l⟩ = l/2（j = l+½）、−(l+1)/2（j = l−½）")
    d.say(f"l = {l}：⟨S·l⟩ = {vals[0]:.2f}（{degs[0]} 個態）、{vals[1]:.2f}（{degs[1]} 個態），重心 Σ(2j+1)⟨S·l⟩ = 0")
    d.say("書上筆誤：(7.1.26) 少一個 ½，應 (a_so/2)[j(j+1) − l(l+1) − 3/4]，照印的分裂會加倍")
    d.say(f"a_so = Z⁴α²/(2n³l(l+½)(l+1)) (7.1.25b)：2p_3/2 − 2p_1/2 = (3/2)a_so = α²/32 = {fs['d2p_eV']:.4e} eV = "
          f"{fs['d2p_cm']:.4f} cm⁻¹ = {fs['d2p_GHz']:.2f} GHz ＝ Dirac 公式 (7.1.27) 的差")
    d.say(f"1s 的相對論位移 −α²/8 a.u. = {fs['shift1s_eV']:.4e} eV；書上筆誤：Fig. 7.1.3 的 3d_3/2、3d_1/2 應 3d_5/2、3d_3/2")
    d.check("數值對角化 S·l ＝ ½[j(j+1) − l(l+1) − 3/4]（l = 1, 2, 3；最大誤差）", err, 0.0, tol=1e-12)
    d.check("重心 Σ(2j+1)⟨S·l⟩ = 0", float(np.sum(vals * degs)), 0.0, tol=1e-12)
    d.check("Dirac (7.1.27) 的 2p 分裂 ÷ (3/2)a_so（更正的 (7.1.26)）", fs["d2p_eV"] / fs["d2p_so_eV"], 1.0)
    d.check("2p 分裂 ÷ (α²/32 hartree)", fs["d2p_eV"] / (a2 / 32 * SC.HARTREE_EV), 1.0)
    d.check("照印的 (7.1.26) 給兩倍", fs["d2p_book_eV"] / fs["d2p_eV"], 2.0)
    d.check("1s 位移 ÷ (−α²/8 hartree)", fs["shift1s_eV"] / (-a2 / 8 * SC.HARTREE_EV), 1.0)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ls = np.array([1, 2, 3])
        ax.bar(ls - 0.18, 0.5 * ls, 0.36, color=PALETTE[0], label=r"$j=l+\frac{1}{2}$")
        ax.bar(ls + 0.18, -(ls + 1) / 2, 0.36, color=PALETTE[1], label=r"$j=l-\frac{1}{2}$")
        for ll in ls:
            s = SC.spin_orbit(int(ll))
            ax.plot([ll - 0.18, ll + 0.18], [s[ll + 0.5][0], s[ll - 0.5][0]], "kx")
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xticks(ls)
        ax.set_xlabel("l")
        ax.set_ylabel(r"$\langle S\cdot l\rangle$")
        ax.set_title("(7.1.25)：長條＝公式、×＝數值對角化")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        for n, j, lab, y in lad:
            _lev(ax2, n, y, PALETTE[int(round(j - 0.5))], lab, w=0.4, fs=7)
        ax2.set_xlim(1.6, n_max + 1.3)
        ax2.set_xticks(range(2, n_max + 1))
        ax2.set_xlabel("n")
        ax2.set_ylabel("Dirac 位移 − Bohr（cm$^{-1}$）")
        ax2.set_title("氫的精細結構 (7.1.27)")


@demo("7.1C", "LS 與 jj 耦合的相關圖 (2p)²", pages="pp. 566–567")
def p2_ls_jj_correlation(d, n_x=31, zeta=4.0, F2=1.0):
    xs = d.value("x", np.linspace(0.0, 1.0, n_x))
    E = {0: [], 1: [], 2: []}
    tr = []
    for x in xs:
        lv = SC.p2_levels(float(x), F2, zeta)
        byJ = {0: [], 1: [], 2: []}
        for e, J, g in lv:
            byJ[J].append(e)
        for J in E:
            E[J].append(sorted(byJ[J]))
        tr.append(sum(e * g for e, J, g in lv))
    E = {J: np.array(v) for J, v in E.items()}
    for J in E:
        d.value(f"E(J={J})", E[J])
    want0 = np.array(sorted([-5 * F2, 10 * F2]) + [-5 * F2] + sorted([-5 * F2, F2]))
    want1 = np.array(sorted([-2 * zeta, zeta]) + [-zeta / 2] + sorted([-zeta / 2, zeta]))
    cnt = SC.ls_jj_counts()
    d.value("J值(LS, jj)", (cnt["ls"], cnt["jj"]))
    d.say("(2p)² 的 15 個 Pauli 允許態有兩種分類：LS（先耦合 L、S 再耦合 J）與 jj（每個電子先 l⊗½ = j，再 j1⊗j2）(Fig. 7.1.4)")
    d.say(f"本系列的數值模型：H = (1−x)H_C + xζΣl_i·s_i，H_C 用 Slater 的 −5F₂（³P）、F₂（¹D）、10F₂（¹S）；ζ = {zeta:g}")
    d.say("x = 0：³P_0,1,2 = −5、¹D₂ = 1、¹S₀ = 10；x = 1：(½)² J=0 → −2ζ、(3/2,½) J=1,2 → −ζ/2、(3/2)² J=0,2 → +ζ")
    d.say("兩邊的 J 值都是 0、0、1、2、2；J 是好量子數，同 J 的曲線不交叉（非交叉規則）")
    d.say("書上筆誤：Fig. 7.1.4(a) 最上一組的 3/2⊗1/2 應 3/2⊗3/2；(b) 的 (0⊕1⊕2)⊗1 少一個 1")
    d.check("x = 0（LS）：J=0 {−5,10}、J=1 {−5}、J=2 {−5,1}（單位 F₂）", np.concatenate([E[J][0] for J in (0, 1, 2)]), want0, tol=1e-7)
    d.check("x = 1（jj）＝ 單電子 ζl·s 的和", np.concatenate([E[J][-1] for J in (0, 1, 2)]), want1, tol=1e-7)
    d.check("LS 與 jj 的 J 值相同", cnt["ls"], cnt["jj"])
    d.check("跡 Σ(2J+1)E = −30F₂(1−x)（自旋–軌道項無跡）", np.array(tr), -30 * F2 * (1 - xs), tol=1e-7)
    d.check_true("同 J 不交叉", np.min(E[0][:, 1] - E[0][:, 0]) > 1e-3 and np.min(E[2][:, 1] - E[2][:, 0]) > 1e-3)

    @d.plot(size=(7, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        for J in (0, 1, 2):
            for k in range(E[J].shape[1]):
                ax.plot(xs, E[J][:, k], color=PALETTE[J], lw=1.8, label=f"J = {J}" if k == 0 else None)
        for y, t in ((-5 * F2, r"$^3P$"), (F2, r"$^1D$"), (10 * F2, r"$^1S$")):
            ax.text(-0.03, y, t, ha="right", va="center")
        for y, t in ((-2 * zeta, r"$(\frac{1}{2})^2$"), (-zeta / 2, r"$(\frac{3}{2},\frac{1}{2})$"), (zeta, r"$(\frac{3}{2})^2$")):
            ax.text(1.03, y, t, ha="left", va="center")
        ax.set_xlim(-0.15, 1.3)
        ax.set_xlabel("x（0 = LS 耦合，1 = jj 耦合）")
        ax.set_ylabel(r"能量（單位 $F_2$）")
        ax.set_title(f"(2p)² 的 LS → jj 相關（$\\zeta$ = {zeta:g}）")
        ax.legend(loc="upper center")


# ======================================================================== §7.1D
@demo("7.1D", "角動量耦合的向量錐：C^{9 9 J} 與古典範圍", pages="pp. 567–570")
def coupling_cone_cg99(d, j1=9, j2=9, Js=(18, 17, 16), Ms=(0, -5, -10)):
    cur = {J: SC.cg_curve(j1, j2, J, 0) for J in Js}
    peaks = d.value("峰值|C|(M=0)", np.array([np.abs(cur[J][1]).max() for J in Js]))
    rng = d.value("古典範圍(M=0)", np.array([SC.classical_range(j1, j2, J, 0) for J in Js]))
    nodes = d.value("節點數", np.array([SC.sign_changes(cur[J][1]) for J in Js]))
    d.value("m", cur[Js[0]][0])
    for J in Js:
        d.value(f"C(J={J},M=0)", cur[J][1])
    Jt = Js[0]
    tilt = {M: SC.cg_curve(j1, j2, Jt, M) for M in Ms}
    rngM = d.value(f"J={Jt}各M的古典範圍", np.array([SC.classical_range(j1, j2, Jt, M) for M in Ms]))
    proj = np.array([float(np.sum(tilt[M][0] * tilt[M][1] ** 2)) for M in Ms])
    projf = d.value("⟨m1⟩(投影定理)", np.array([M * (Jt * (Jt + 1) + j1 * (j1 + 1) - j2 * (j2 + 1)) / (2 * Jt * (Jt + 1)) for M in Ms]))
    L1, L2 = math.sqrt(j1 * (j1 + 1)), math.sqrt(j2 * (j2 + 1))
    geo = []
    for J in Js:
        LJ = math.sqrt(J * (J + 1))
        c = (LJ ** 2 + L1 ** 2 - L2 ** 2) / (2 * LJ * L1)
        geo.append(L1 * math.sqrt(1 - c * c))
    Js_ = j1 + j2
    lg = math.lgamma
    stretched = math.exp(0.5 * (2 * lg(Js_ + 1) + lg(2 * j1 + 1) + lg(2 * j2 + 1) - 2 * lg(j1 + 1) - 2 * lg(j2 + 1) - lg(2 * Js_ + 1)))
    d.value("C^{j1 j2 J}_{000}(7.1.17)", stretched)
    d.say("向量模型 (Fig. 7.1.6)：|J| = √(J(J+1)) 與 z 軸夾 Θ（cos Θ = M/|J|），j1 繞 J 轉、與 J 夾 θ₁₃（餘弦定律）⇒ 古典轉折點 m1 = |j1|cos(Θ ± θ₁₃)")
    d.say(f"C^{{{j1} {j2} J}}_{{m −m 0}}：J = {', '.join(map(str, Js))} 的峰 {', '.join(f'{p:.4f}' for p in peaks)}，"
          f"古典範圍 ±{', ±'.join(f'{r:.3f}' for r in rng[:, 1])}，節點 {', '.join(map(str, nodes))} = j1 + j2 − J")
    d.say("耦合係數在古典範圍內振盪（像 WKB 波函數），出了範圍就迅速消失 (Fig. 7.1.7)")
    d.say(f"J = {Jt} 的傾斜錐 M = {', '.join(map(str, Ms))}：範圍 " + "、".join(f"[{a:.3f}, {b:.3f}]" for a, b in rngM)
          + "；⟨m1⟩ 由投影定理給")
    d.say("書上筆誤：Fig. 7.1.7 圖說的 k = 0、−5、−10 應 0、5、10（格內標題 m3 = 0、−5、−10）")
    d.check("(7.1.17)：最大 J 的 C^{j1 j2 J}_{0 0 0}（9 9 18：C(18,9)·18!/√36! = 0.5104）＝ cg_float", stretched,
            SC.cg_float(j1, j2, Js_, 0, 0, 0))
    d.check("Σ_m |C|² = 1（每個 J）", [np.sum(cur[J][1] ** 2) for J in Js], np.ones(len(Js)))
    d.check("節點數 = j1 + j2 − J", nodes, [j1 + j2 - J for J in Js])
    d.check("M = 0 的轉折點 = |j1| sin θ₁₃（餘弦定律）", rng[:, 1], geo)
    d.check("投影定理 ⟨m1⟩ = M[J(J+1) + j1(j1+1) − j2(j2+1)]/(2J(J+1))", proj, projf, tol=1e-9)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, J in enumerate(Js):
            m, v = cur[J]
            ax.plot(m, v, "o-", ms=3, color=PALETTE[k], label=f"J = {J}")
            ax.axvspan(rng[k, 0], rng[k, 1], color=PALETTE[k], alpha=0.08)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel(r"$m$")
        ax.set_ylabel(r"$C^{j_1 j_2 J}_{m,-m,0}$")
        ax.set_title(f"j1 = {j1}、j2 = {j2}（陰影＝古典範圍）")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        for k, M in enumerate(Ms):
            m, v = tilt[M]
            ax2.plot(m, v, "o-", ms=3, color=PALETTE[k + 3], label=f"M = {M}")
            ax2.axvspan(rngM[k, 0], rngM[k, 1], color=PALETTE[k + 3], alpha=0.1)
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_xlabel(r"$m_1$")
        ax2.set_ylabel(r"$C^{j_1 j_2 J}_{m_1,M-m_1,M}$")
        ax2.set_title(f"J = {Jt} 的傾斜錐")
        ax2.legend()


# ======================================================================== §7.2A
@demo("7.2A", "純量、向量、張量積：[A¹×B¹]^k_q 與 (7.2.7)", pages="pp. 570–572")
def vector_products_spherical(d, A=(1.0, 2.0, -0.5), B=(0.3, -1.0, 2.0)):
    A, B = np.asarray(A, float), np.asarray(B, float)
    s2 = math.sqrt(2)

    def sph(v):
        return {1: -(v[0] + 1j * v[1]) / s2, 0: complex(v[2]), -1: (v[0] - 1j * v[1]) / s2}

    a, b = sph(A), sph(B)
    d.value("A的圓分量(7.2.3)", np.array([a[1], a[0], a[-1]]))
    keys = list(SC.T727_COLS)
    prod = {kq: sum(SC.cg_float(1, 1, kq[0], m1, kq[1] - m1, kq[1]) * a[m1] * b[kq[1] - m1] for m1 in (1, 0, -1) if abs(kq[1] - m1) <= 1)
            for kq in keys}
    pv = d.value("[A×B]^k_q(k=2…0)", np.array([prod[kq] for kq in keys]))
    Tn = d.value("(7.2.7) 9×9", _n(SC.table_727()))
    ABv = np.array([A[i] * B[j] for i in range(3) for j in range(3)])
    bad = [tuple(int(x) for x in rc) for rc in np.argwhere(np.abs(Tn - _n(SC.T727_BOOK)) > 1e-12)]
    d.value("照印錯的格", [(SC.T727_ROWS[r], SC.T727_COLS[c]) for r, c in bad])
    c724 = SC.check_724()
    rr = SC.rr_tensor()
    ratios = np.array([complex(sp.N(rr[q][2])) for q in (2, 1, 0, -1, -2)])
    d.value("[rr]²₁", str(rr[1][0]))
    ck = SC.ck_formula(2, 0)
    dot, cr = float(A @ B), np.cross(A, B)
    d.say("圓分量 (7.2.3)：A¹₁ = −(A_x + iA_y)/√2、A¹₀ = A_z、A¹₋₁ = (A_x − iA_y)/√2")
    d.say("耦合 [A¹×B¹]^k_q = Σ C^{1 1 k}_{m1 m2 q}A_{m1}B_{m2}：k = 0 是點積 −A·B/√3 (7.2.4)、k = 1 是叉積 i(A×B)/√2 (7.2.5)、k = 2 是無跡對稱張量 (7.2.6)")
    d.say(f"A = {tuple(A)}、B = {tuple(B)}：[ ]⁰₀ = {prod[(0, 0)].real:.4f} = −A·B/√3、[ ]¹₀ = {prod[(1, 0)]:.4f} = i(A×B)_z/√2")
    d.say("(7.2.7)：九個 A_iB_j ↔ 九個 [ ]^k_q 是 9×9 么正矩陣，所以 Σ|[ ]^k_q|² = |A|²|B|²")
    d.say("書上筆誤：(7.2.7) 的 (xy, [ ]²₋₂) 格印 −½，應 −i/2（只差這一格）；(7.2.8) 的下標 k,g 應 k,q")
    d.say("A = B = r：[r¹r¹]²_q = √(2/3)X²_q (7.2.9)；書上筆誤：[rr]²₁ 印 −(x−iy)z，應 −(x+iy)z；(7.2.11) 是 C^{k−1 1 k} 的三個式子")
    d.check("[A×B]⁰₀ = −A·B/√3 (7.2.4)", prod[(0, 0)], -dot / math.sqrt(3))
    d.check("[A×B]¹₀ = i(A×B)_z/√2 (7.2.5)", prod[(1, 0)], 1j * cr[2] / s2)
    d.check("[A×B]²₀ = (−A_xB_x − A_yB_y + 2A_zB_z)/√6 (7.2.6)", prod[(2, 0)], (-A[0] * B[0] - A[1] * B[1] + 2 * A[2] * B[2]) / math.sqrt(6))
    d.check("數值 CG 的耦合 ＝ 表 (7.2.7)（sympy）乘 A_iB_j", ABv @ Tn, pv)
    d.check("(7.2.7) 是么正矩陣 T†T = 1", Tn.conj().T @ Tn, np.eye(9))
    d.check("Σ|[A×B]^k_q|² = |A|²|B|²", float(np.sum(np.abs(pv) ** 2)), float((A @ A) * (B @ B)))
    d.check_true("(7.2.4b)–(7.2.6b) 符號運算全對（check_724）", all(c724.values()))
    d.check("照印只錯 (xy, [ ]²₋₂) 一格", bad, [(1, 4)])
    d.check("[r¹r¹]²_q ÷ X²_q = √(2/3)（q = 2…−2）", ratios, np.full(5, math.sqrt(2 / 3)))
    d.check("(7.2.11)：k = 2、q = 0 ＝ C^{1 1 2}_{−1 1 0}、C_{0 0 0}、C_{1 −1 0}", [float(x) for x in ck],
            [float(SC.cg(1, 1, 2, -1, 1, 0)), float(SC.cg(1, 1, 2, 0, 0, 0)), float(SC.cg(1, 1, 2, 1, -1, 0))])

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        im = ax.imshow(np.abs(Tn), cmap="viridis")
        for r, c in bad:
            ax.add_patch(Rectangle((c - 0.5, r - 0.5), 1, 1, fill=False, ec="red", lw=2))
        ax.set_xticks(range(9))
        ax.set_xticklabels([f"{k},{q}" for k, q in keys], rotation=90, fontsize=7)
        ax.set_yticks(range(9))
        ax.set_yticklabels([i + j for i, j in SC.T727_ROWS], fontsize=7)
        ax.set_xlabel("[ ]$^k_q$ 的 (k, q)")
        ax.set_ylabel(r"$A_iB_j$")
        ax.set_title("|(7.2.7)|（紅框＝書上印錯的格）")
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.046)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(range(9), np.abs(pv) ** 2, color=[PALETTE[2 - k] for k, _ in keys])
        ax2.set_xticks(range(9))
        ax2.set_xticklabels([f"{k},{q}" for k, q in keys], rotation=90, fontsize=7)
        ax2.set_ylabel(r"$|[A\times B]^k_q|^2$")
        ax2.set_title(f"和 = |A|²|B|² = {float((A @ A) * (B @ B)):.3f}")


# ======================================================================== §7.2B
@demo("7.2B", "純量耦合與因式分解引理 (7.2.25)", pages="pp. 572–576")
def scalar_coupling_factorization(d, j=1.5, euler=(40.0, 70.0, 20.0), case=(1, 0.5, 1.5, (0, 0.5, 0.5), (1, -0.5, 0.5)), n_max=10):
    jj = SC.S_(j)
    msj = SC.ms(jj)
    mf = np.array([float(m) for m in msj])
    coef = d.value("C^{jj0}_{m,−m,0}", np.array([float(SC.cg(jj, jj, 0, m, -m, 0)) for m in msj]))
    form = np.array([float(SC.scalar_cg(jj, m)) for m in msj])
    n = len(msj)
    v = np.zeros(n * n)
    for a in range(n):
        v[a * n + (n - 1 - a)] = coef[a]
    Dj = RT.wigner_D(float(j), *euler)
    v2 = np.kron(Dj, Dj) @ v
    sg = np.array([[(-1) ** int(round(mf[a] - mf[b])) for b in range(n)] for a in range(n)])
    j1, j2, j3, (m1, m2, m3), (n1, n2, n3) = case
    target = d.value("CG·CG/(2j3+1)", float(SC.cg(j1, j2, j3, m1, m2, m3) * SC.cg(j1, j2, j3, n1, n2, n3) / (2 * SC.S_(j3) + 1)))

    def idx(jx, m):
        return int(round(jx - m))

    def quad_beta(npts):
        x, w = np.polynomial.legendre.leggauss(npts)
        tot = 0.0
        for xk, wk in zip(x, w):
            bd = math.degrees(math.acos(xk))
            tot += wk * (RT.wigner_d(j3, bd)[idx(j3, m3), idx(j3, n3)] * RT.wigner_d(j1, bd)[idx(j1, m1), idx(j1, n1)]
                         * RT.wigner_d(j2, bd)[idx(j2, m2), idx(j2, n2)])
        return float(np.real(tot)) / 2

    ns = np.arange(1, n_max + 1)
    vals = np.array([quad_beta(int(k)) for k in ns])
    errs = d.value("誤差vs點數", np.abs(vals - target))
    full = SC.factorization_check()
    d.say("純量耦合 (7.2.12)：|0 0⟩ = Σ_m C^{j j 0}_{m,−m,0}|m⟩|−m⟩，C^{j j 0}_{m,−m,0} = (−1)^{j−m}/√(2j+1)")
    d.say(f"j = {j}：係數 {', '.join(f'{c:+.4f}' for c in coef)}（號交錯）；它在任何轉動 D^j⊗D^j 下不變")
    d.say("不變性等價於 (7.2.20a)：D^{j*}_{m'm} = (−1)^{m'−m}D^j_{−m',−m}（共軛表示與原表示等價）")
    d.say("因式分解引理 (7.2.25)：∫d(αβγ) D^{j3*}D^{j1}D^{j2} = C^{j1 j2 j3}_{m1 m2 m3}C^{j1 j2 j3}_{m1' m2' m3'}/(2j3+1)——三個 D 的群平均拆成兩個耦合係數")
    d.say(f"數值：α、γ 的積分給 δ(m3 − m1 − m2)，剩下 β 用 Gauss–Legendre；被積函數是 cos β 的多項式，{int(np.argmax(errs < 1e-13)) + 1} 點起就精確")
    d.check("C^{j j 0}_{m,−m,0} = (−1)^{j−m}/√(2j+1) (7.2.12)", coef, form)
    d.check("純量態在 D^j⊗D^j 下不變", v2, v)
    d.check("(7.2.20a) D^{j*}_{m'm} = (−1)^{m'−m}D^j_{−m',−m}", np.conj(Dj), sg * Dj[::-1, ::-1])
    d.check(f"因式分解 (7.2.25)：β 的 Gauss–Legendre（{n_max} 點）＝ CG 乘積/(2j3+1)", vals[-1], target, tol=1e-12)
    d.check("SC.factorization_check（四組，含 α、γ 積分）", full, 0.0, tol=1e-10)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, jx in enumerate((0.5, 1, 1.5, 2)):
            mm = [float(m) for m in SC.ms(jx)]
            ax.plot(mm, [float(SC.scalar_cg(jx, m)) for m in SC.ms(jx)], "o-", color=PALETTE[k], label=f"j = {jx:g}")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("m")
        ax.set_ylabel(r"$C^{j\,j\,0}_{m,-m,0}$")
        ax.set_title("純量耦合係數 (7.2.12)")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.semilogy(ns, np.maximum(errs, 1e-17), "o-", color=PALETTE[1])
        ax2.set_xlabel("Gauss–Legendre 點數")
        ax2.set_ylabel("|積分 − CG·CG/(2j3+1)|")
        ax2.set_title("因式分解引理 (7.2.25) 的數值核對")


# ======================================================================== §7.2C
@demo("7.2C", "Wigner 3j 符號與對稱關係", pages="pp. 576–578")
def wigner_3j_symmetry(d, j1=1, j2=1, j3=2):
    J1, J2, J3 = (SC.S_(x) for x in (j1, j2, j3))
    d.value("(1 1 0;1 −1 0)", str(SC.threej(1, 1, 0, 1, -1, 0)))
    d.value("(1 1 2;1 −1 0)", str(SC.threej(1, 1, 2, 1, -1, 0)))
    m1s, m2s = SC.ms(J1), SC.ms(J2)
    tab = np.zeros((len(m1s), len(m2s)))
    ph = (-1) ** int(J1 + J2 + J3)
    e_sym = e_odd = e_cyc = e_flip = 0.0
    for a, m1 in enumerate(m1s):
        for b, m2 in enumerate(m2s):
            m3 = -(m1 + m2)
            if abs(m3) > J3:
                continue
            t = float(SC.threej(J1, J2, J3, m1, m2, m3))
            tab[a, b] = t
            e_sym = max(e_sym, abs(t - float(_w3j(J1, J2, J3, m1, m2, m3))))
            e_odd = max(e_odd, abs(t - ph * float(SC.threej(J2, J1, J3, m2, m1, m3))))
            e_cyc = max(e_cyc, abs(t - float(SC.threej(J3, J1, J2, m3, m1, m2))))
            e_flip = max(e_flip, abs(t - ph * float(SC.threej(J1, J2, J3, -m1, -m2, -m3))))
    d.value("3j表(列m1,行m2)", tab)

    def tj(x1, x2, x3, y1, y2, y3):
        return (-1) ** int(round(x1 - x2 - y3)) * SC.cg_float(x1, x2, x3, y1, y2, -y3) / math.sqrt(2 * x3 + 1)

    Jr = [float(J1 + J2) - k for k in range(int(J1 + J2 - abs(J1 - J2)) + 1)]
    mm3 = 0.0 if float(J1 + J2) % 1 == 0 else 0.5
    G = np.array([[sum((2 * Ja + 1) * tj(float(J1), float(J2), Ja, float(m1), -mm3 - float(m1), mm3)
                       * tj(float(J1), float(J2), Jb, float(m1), -mm3 - float(m1), mm3)
                       for m1 in m1s if abs(-mm3 - float(m1)) <= float(J2)) for Jb in Jr] for Ja in Jr])
    jx = float(J1)
    e_ex = 0.0
    for L in range(0, int(2 * jx) + 1):
        for x in SC.ms(jx):
            for y in SC.ms(jx):
                if abs(x + y) <= L:
                    e_ex = max(e_ex, abs(SC.cg_float(jx, jx, L, y, x, x + y) - (-1) ** int(round(2 * jx - L)) * SC.cg_float(jx, jx, L, x, y, x + y)))
    exch = d.value("C^{jjL}_{1,−1,0} 與 _{−1,1,0}", np.array([[SC.cg_float(1, 1, L, 1, -1, 0), SC.cg_float(1, 1, L, -1, 1, 0)] for L in (0, 1, 2)]))
    d.say("3j 符號 (7.2.30a)：(j1 j2 j3; m1 m2 m3) = (−1)^{j1−j2−m3}C^{j1 j2 j3}_{m1 m2 −m3}/√(2j3+1)（m1 + m2 + m3 = 0）")
    d.say("例：(1 1 0; 1 −1 0) = 1/√3、(1 1 2; 1 −1 0) = 1/√30 = 0.1826")
    d.say("對稱 (7.2.31)–(7.2.32)：行的循環置換不變；奇置換、或所有 m 變號，乘 (−1)^{j1+j2+j3}")
    d.say("(7.2.33)–(7.2.34)：C^{j2 j1 j3}_{m2 m1 m3} = (−1)^{j1+j2−j3}C^{j1 j2 j3}_{m1 m2 m3}；j1 = j2 時偶 j3 對稱、奇 j3 反對稱（兩電子 Pauli 的根據）")
    d.say("正交 (7.2.36)：Σ_{m1 m2}(2j3+1)(j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3) = δ_{j3 j3'}")
    d.say("書上筆誤：p. 576 第二行中間項的下列應隨上列置換成 m2 m1 m3")
    d.check("(1 1 2; 1 −1 0) = 1/√30", float(SC.threej(1, 1, 2, 1, -1, 0)), 1 / math.sqrt(30))
    d.check("(7.2.30a) ＝ sympy 的 wigner_3j（全部 m）", e_sym, 0.0, tol=1e-12)
    d.check("奇置換乘 (−1)^{j1+j2+j3}", e_odd, 0.0, tol=1e-12)
    d.check("循環置換不變", e_cyc, 0.0, tol=1e-12)
    d.check("m → −m 乘 (−1)^{j1+j2+j3}", e_flip, 0.0, tol=1e-12)
    d.check("3j 正交（j3 的 Gram 矩陣 = 1）", G, np.eye(len(Jr)))
    d.check("(7.2.34) 交換對稱（cg_float，全部 L、m）", e_ex, 0.0, tol=1e-12)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        lim = np.abs(tab).max()
        ax.imshow(tab, cmap="RdBu_r", vmin=-lim, vmax=lim)
        for a in range(tab.shape[0]):
            for b in range(tab.shape[1]):
                ax.text(b, a, f"{tab[a, b]:.3f}", ha="center", va="center", fontsize=8)
        ax.set_xticks(range(len(m2s)))
        ax.set_xticklabels([str(m) for m in m2s])
        ax.set_yticks(range(len(m1s)))
        ax.set_yticklabels([str(m) for m in m1s])
        ax.set_xlabel(r"$m_2$")
        ax.set_ylabel(r"$m_1$")
        ax.set_title(f"3j ({j1} {j2} {j3}; m1 m2 −m1−m2)")
        ax.grid(False)
        ax2 = fig.add_subplot(1, 2, 2)
        xs = np.arange(3)
        ax2.bar(xs - 0.18, exch[:, 0], 0.36, color=PALETTE[0], label=r"$C^{11L}_{1,-1,0}$")
        ax2.bar(xs + 0.18, exch[:, 1], 0.36, color=PALETTE[1], label=r"$C^{11L}_{-1,1,0}$")
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_xticks(xs)
        ax2.set_xticklabels(["L = 0", "L = 1", "L = 2"])
        ax2.set_title("(7.2.34)：奇 L 換號、偶 L 不變")
        ax2.legend()


# ======================================================================== §7.2D
@demo("7.2D", "Racah 式、Schwinger 玻色子與 SU(2) 多項式表示", pages="pp. 578–584")
def racah_boson_su2_formulas(d, j1=1, j2=0.5, d_scalar=2, euler=(20.0, 50.0, 80.0)):
    M, rows, cols = SC.cg_table(j1, j2)
    Ts = d.value("CG表(sympy)", _fl(M))
    Tr = _fl(SC.cg_table(j1, j2, "racah")[0])
    Tf = np.array([[SC.cg_float(j1, j2, J, a, b, m) for (J, m) in cols] for (a, b) in rows])
    bos = np.array([[float(SC.boson_cg(j1, j2, J, a, b, m)) if a + b == m else 0.0 for (J, m) in cols] for (a, b) in rows])
    J0 = SC.S_(j1) + SC.S_(j2)
    nrm = SC.boson_norm(J0, J0 - 1, SC.S_(j1) - SC.S_(j2), 2 * J0, True)
    nrm_b = SC.boson_norm(J0, J0 - 1, SC.S_(j1) - SC.S_(j2), 2 * J0, False)
    d.value("模方(加½次方, 照印)", (str(nrm), str(nrm_b)))
    ds = SC.det_scalar_state(d_scalar)
    rs = np.arange(2 * d_scalar + 1)
    good = {(int(r), 2 * d_scalar - int(r), 2 * d_scalar - int(r), int(r)) for r in rs}
    dcoef = d.value("(7.2.50)係數", np.array([float(ds.get((int(r), 2 * d_scalar - int(r), 2 * d_scalar - int(r), int(r)), 0)) for r in rs]))
    extra = [float(ds[k]) for k in ds if k not in good]
    u1, u2 = RT.su2_euler(*euler), RT.su2_darboux(30.0, 60.0, 110.0)
    jl = (0.5, 1, 1.5, 2)
    errD = max(np.abs(SC.su2_irrep_formula(jx, u1) - RT.wigner_D(jx, *euler)).max() for jx in jl)
    errH = max(np.abs(SC.su2_irrep_formula(jx, u1 @ u2) - SC.su2_irrep_formula(jx, u1) @ SC.su2_irrep_formula(jx, u2)).max() for jx in jl)
    om = d.value("ω(度)", np.linspace(1.0, 719.0, 145))
    chi = {jx: np.array([np.trace(SC.su2_irrep_formula(jx, RT.su2_darboux(30.0, 60.0, w))).real for w in om]) for jx in jl}
    chif = {jx: np.sin((2 * jx + 1) * np.radians(om) / 2) / np.sin(np.radians(om) / 2) for jx in jl}
    d.value("χ^j(ω)", chi)
    d.say(f"Racah 的封閉式 (7.2.57)（Schwinger 振子推出，照印正確）逐格等於 sympy 的 CG（{j1}⊗{j2}）；大 J 用整數階乘的 cg_float")
    d.say("Schwinger：2j 個玻色子做出 |j m⟩；耦合態 (7.2.54) = 純量 (a¹₁a²₂ − a¹₂a²₁)^{N/2−j} 乘上拉伸態")
    d.say(f"書上筆誤：(7.2.54) 方括號漏了 ½ 次方——照印的態模方 {nrm_b} ≠ 1；加上後模方 {nrm}，且與 CG 逐一相同；其後的指數 N/2−r 應 N/2−j−r")
    d.say(f"(7.2.50)：(a¹₁a²₂ − a¹₂a²₁)^{{2d}}|0⟩ 歸一後 = Σ(−1)^r|r 2d−r, 2d−r r⟩/√(2d+1)（d = {d_scalar}：{2 * d_scalar + 1} 項、{4 * d_scalar} 個玻色子；書印 N = 2d 應 4d）")
    d.say("(7.2.38)：D^j_{mn}(u) 是 u 的 2j 次齊次多項式 ⇒ 同態 D(u1u2) = D(u1)D(u2)；特徵標 χ^j(ω) = sin((2j+1)ω/2)/sin(ω/2)")
    d.check("Racah (7.2.57) ＝ sympy 的 CG", Tr, Ts)
    d.check("cg_float（整數階乘的 Racah 式）＝ sympy", Tf, Ts)
    d.check("(7.2.54)（補 ½ 次方）的玻色子內積 ＝ CG", bos, Ts)
    d.check("補 ½ 次方後歸一", float(nrm), 1.0)
    d.check_true("照印的 (7.2.54) 不歸一", abs(float(nrm_b) - 1) > 1e-6)
    d.check("(7.2.50) 係數 = (−1)^r/√(2d+1)，其他佔據數為 0", np.concatenate([dcoef, extra]),
            np.concatenate([[(-1) ** int(r) / math.sqrt(2 * d_scalar + 1) for r in rs], np.zeros(len(extra))]))
    d.check("(7.2.38) ＝ RT.wigner_D（j = ½…2）", errD, 0.0, tol=1e-12)
    d.check("同態 D(u1u2) = D(u1)D(u2)", errH, 0.0, tol=1e-12)
    d.check("tr D^j(ω) = sin((2j+1)ω/2)/sin(ω/2)", np.concatenate([chi[jx] for jx in jl]), np.concatenate([chif[jx] for jx in jl]), tol=1e-9)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, jx in enumerate(jl):
            ax.plot(om, chif[jx], color=PALETTE[k], label=f"j = {jx:g}")
            ax.plot(om[::6], chi[jx][::6], "o", ms=3, mfc="none", color=PALETTE[k])
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel(r"轉角 $\omega$（度）")
        ax.set_ylabel(r"$\chi^j(\omega)$")
        ax.set_title("SU(2) 特徵標（線＝公式，○＝(7.2.38) 的跡）")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(rs, dcoef, color=[PALETTE[0] if c > 0 else PALETTE[1] for c in dcoef])
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_xlabel("r")
        ax2.set_ylabel("係數")
        ax2.set_title(f"(7.2.50) 的純量態（d = {d_scalar}）")


# ======================================================================== §7.3A
@demo("7.3A", "張量算子：自旋 ½ 與 j = 1 的 T^k_q", pages="pp. 584–590")
def spin_half_j1_tensors(d, beta0=60.0, beta=45.0, n_beta=73):
    T = SC.spin_half_T()
    for kq, Mx in T.items():
        d.value(f"T(½½)^{kq[0]}_{kq[1]}", _fl(Mx))
    err_book = max(np.abs(_n(T[kq]) - _n(SC.T733_BOOK[kq])).max() for kq in T)
    Tc = SC.spin_half_cart()
    err_cart = max(np.abs(_n(t) - _n(s) / math.sqrt(2)).max() for t, s in zip(Tc, SC.PAULI_S))
    T1 = SC.tensor_j1()
    err_j1 = max(np.abs(_n(T1[kq]) - _n(SC.T7312_BOOK[kq])).max() for kq in T1)
    for kq in ((2, 0), (1, 0), (0, 0)):
        d.value(f"T(11)^{kq[0]}_{kq[1]}", _fl(T1[kq]))
    rel = SC.j1_relations()
    ex = SC.expectation_rotation(beta0, beta)
    for k in ("Jx", "Jz", "rotated", "p_up", "p_dn"):
        d.value(k, ex[k])
    bs = d.value("β", np.linspace(0, 180, n_beta))
    cur = [SC.expectation_rotation(beta0, x) for x in bs]
    jz = d.value("⟨J_z'⟩(β)", np.array([c["rotated"] for c in cur]))
    pup = np.array([c["p_up"] for c in cur])
    rj = SC.rotated_Jz_check(beta)
    d.say("張量算子 (7.3.1a)：T(j j)^k_q = Σ C^{j j k}_{m m' q}|j m⟩⟨j −m'|(−1)^{j−m'}——用 ket-bra 做出按 D^k 變換的算子")
    d.say("自旋 ½ (7.3.3)：T¹₁ = [[0,1],[0,0]]、T¹₀ = diag(−1,1)/√2、T¹₋₁ = [[0,0],[−1,0]]、T⁰₀ = −1/√2；笛卡兒分量 (7.3.4) = σ/√2")
    d.say("j = 1 的九個 (7.3.12)：T¹₋₁ = J₋/2、T¹₀ = J_z/√2、T¹₁ = −J₊/2 (7.3.13)；T²₀ = diag(1,−2,1)/√6、T⁰₀ = 1/√3")
    d.say("轉動 (7.3.7)–(7.3.8)：R(0β0)J_zR† = sin β J_x + cos β J_z")
    d.say(f"Fig. 7.3.1（本系列）：|ψ⟩ = R(0,{beta0:g}°,0)|↑⟩：⟨J_x⟩ = {ex['Jx']:.4f}、⟨J_z⟩ = {ex['Jz']:.4f}；"
          f"z 軸轉 {beta:g}°：⟨J_z'⟩ = {ex['rotated']:.4f} = ½(p↑ − p↓)，p↑ = {ex['p_up']:.4f}")
    d.check("自旋 ½ 的 T^k_q (7.3.3) ＝ 書上", err_book, 0.0, tol=1e-12)
    d.check("(7.3.4) T_x, T_y, T_z = σ/√2", err_cart, 0.0, tol=1e-12)
    d.check_true("j = 1 的九個 ＝ 書上 (7.3.12)，且 (7.3.13) 成立", err_j1 < 1e-12 and rel)
    d.check("R(0β0)J_zR† = sin β J_x + cos β J_z（rotated_Jz_check）", rj, 0.0, tol=1e-12)
    d.check("⟨J_z'⟩ = ½cos(β0 − β)（解析）", jz, 0.5 * np.cos(np.radians(beta0 - bs)))
    d.check("⟨J_z'⟩ = ½(p↑ − p↓) = p↑ − ½ (7.3.10a)", jz, pup - 0.5)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(bs, jz, color=PALETTE[0], label=r"$\langle J_{z'}\rangle$")
        ax.plot(bs, pup, color=PALETTE[2], ls="--", label=r"$p_\uparrow$")
        ax.plot(bs, 1 - pup, color=PALETTE[1], ls="--", label=r"$p_\downarrow$")
        ax.axvline(beta, color="gray", lw=0.8)
        ax.set_xlabel(r"z 軸轉角 $\beta$（度）")
        ax.set_title(f"|ψ⟩ = R(0,{beta0:g}°,0)|↑⟩ 的期望值")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        vals = [ex["Jx"], ex["Jz"], ex["rotated"], ex["p_up"], ex["p_dn"]]
        ax2.bar(range(5), vals, color=PALETTE[:5])
        for k, v in enumerate(vals):
            ax2.text(k, v + 0.02, f"{v:.4f}", ha="center", fontsize=7)
        ax2.set_xticks(range(5))
        ax2.set_xticklabels([r"$\langle J_x\rangle$", r"$\langle J_z\rangle$", r"$\langle J_{z'}\rangle$", r"$p_\uparrow$", r"$p_\downarrow$"])
        ax2.set_ylim(0, 1.1)
        ax2.set_title(f"Fig. 7.3.1：β = {beta:g}°")


@demo("7.3A", "單位張量 v^k_q 的表（Table 7.1–7.2）與展開", pages="pp. 590–597")
def unit_tensor_tables(d, j=2, k=4, a=2, b=4):
    jj, kk = SC.S_(j), SC.S_(k)
    num, den = SC.v_table(jj, kk)
    nd = len(SC.ms(jj))
    d.value("分子", [[str(x) for x in num.row(r)] for r in range(nd)])
    d.value("分母²(q)", dict(den))
    tot = sum(_n(SC.unit_v(jj, jj, kk, q)) for q in range(-int(k), int(k) + 1))
    d.value("Σ_q v^k_q", np.real(tot))
    rebuilt = np.array([[float(num[r, c]) / math.sqrt(den[abs(c - r)]) for c in range(nd)] for r in range(nd)])
    book = SC.V_TABLES_BOOK.get((jj, kk))
    V = {(kx, q): _n(SC.unit_v(jj, jj, kx, q)) for kx in range(nd) for q in range(-kx, kx + 1)}
    keys = list(V)
    G = np.array([[np.trace(V[p].conj().T @ V[r]) for r in keys] for p in keys])
    c = SC.elementary_expansion(jj, a, b)
    d.value(f"E_{a}{b}的展開", {kq: str(v) for kq, v in c.items()})
    Eab = np.zeros((nd, nd))
    Eab[a - 1, b - 1] = 1
    rec = sum(complex(sp.N(v)) * V[kq] for kq, v in c.items())
    d.say("單位張量 (7.3.14)、(7.3.17)：v^k_q = (−1)^{2j}T^k_q，⟨j m|v^k_q|j m'⟩ = (−1)^{j−m}√(2k+1)(k j j; q m' −m)")
    d.say("Table 7.1–7.2 把 q = −k…k 的 2k+1 個矩陣疊在同一個 (2j+1)² 陣列：每條對角線是一個 q，寫成「分子/√分母²」")
    d.say(f"j = {j}、k = {k}：分母² 依 q = 0…k 為 {[den[q] for q in sorted(den)]}" + ("（與書上的表逐格相同）" if book else ""))
    d.say("(2j+1)² 個 v^k_q 在跡內積下正交歸一：tr(v^{k†}_q v^{k'}_{q'}) = δδ ⇒ 任何 (2j+1)×(2j+1) 矩陣都能用它們展開")
    d.say(f"(7.3.15)：E_ab = Σ c^k_q v^k_q，c^k_q = conj(v^k_q[a,b])；E_{a}{b} = " + " + ".join(f"({v})v^{kq[0]}_{kq[1]}" for kq, v in c.items()))
    d.say("書上筆誤：Table 7.4 標題 Tensonrs 應 Tensors（Table 7.1–7.4 的 j ≤ 2 格子全部核對無誤）")
    d.check("分子/√分母² 重建 ＝ Σ_q v^k_q", rebuilt, np.real(tot))
    if book is not None:
        d.check_true("＝ 書上 Table 7.1–7.2（分子與分母²）", np.allclose(_n(num), _n(book[0])) and dict(den) == dict(book[1]))
    d.check("跡內積 tr(v^{k†}_q v^{k'}_{q'}) = δδ（(2j+1)² 個）", G, np.eye(len(keys)))
    d.check(f"(7.3.15) E_{a}{b} = Σ c^k_q v^k_q 重建", rec, Eab)
    d.check("Σ|c^k_q|² = 1", float(sum(abs(complex(sp.N(v))) ** 2 for v in c.values())), 1.0)
    if (j, a, b) == (2, 2, 4):
        d.check("E_24 = −√(8/14) v⁴₂ + √(3/7) v²₂", [float(c[(4, 2)]), float(c[(2, 2)])], [-math.sqrt(8 / 14), math.sqrt(3 / 7)])

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        R = np.real(tot)
        lim = np.abs(R).max()
        ax.imshow(R, cmap="RdBu_r", vmin=-lim, vmax=lim)
        for r in range(nd):
            for cc in range(nd):
                s = str(num[r, cc]).replace("sqrt", "√")
                if s != "0":
                    ax.text(cc, r, s, ha="center", va="center", fontsize=7)
        ms_ = [str(m) for m in SC.ms(jj)]
        ax.set_xticks(range(nd))
        ax.set_xticklabels(ms_)
        ax.set_yticks(range(nd))
        ax.set_yticklabels(ms_)
        ax.set_xlabel("m'")
        ax.set_ylabel("m")
        ax.set_title(f"j = {j} 的 $v^{k}$ 分子（分母² " + ",".join(str(den[q]) for q in sorted(den)) + "）", fontsize=9)
        ax.grid(False)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.imshow(np.abs(G), cmap="Greys")
        ax2.set_title(r"$|\mathrm{tr}(v^{k\dagger}_q v^{k'}_{q'})|$ = 單位矩陣")
        ax2.set_xlabel("(k', q') 的序號")
        ax2.set_ylabel("(k, q) 的序號")
        ax2.grid(False)


# ======================================================================== §7.3B
@demo("7.3B", "Wigner–Eckart 定理：矩陣元 ÷ CG ＝ 常數", pages="pp. 597–599")
def wigner_eckart_ratio(d, j=2, euler=(30.0, 50.0, 70.0), cases=((2, 1, 1), (1.5, 0.5, 1), (2, 2, 4))):
    we = SC.we_operator_check(j, euler)
    d.value("轉動誤差", we["rot_err"])
    d.value("⟨j‖J‖j⟩", we["red_J"][0])
    d.value("⟨j‖T²‖j⟩", we["red_T2"][0])
    Jm = RT.jmat(j)
    s2 = math.sqrt(2)
    Js = {1: -(Jm["Jx"] + 1j * Jm["Jy"]) / s2, 0: Jm["Jz"], -1: (Jm["Jx"] - 1j * Jm["Jy"]) / s2}
    T2 = {q: sum(SC.cg_float(1, 1, 2, q1, q - q1, q) * Js[q1] @ Js[q - q1] for q1 in (1, 0, -1) if abs(q - q1) <= 1) for q in range(-2, 3)}
    msj = [float(m) for m in SC.ms(j)]
    pts = {1: [], 2: []}
    sel_ok = True
    for kx, Tq in ((1, Js), (2, T2)):
        for q in range(-kx, kx + 1):
            for ia, m1 in enumerate(msj):
                for ib, m2 in enumerate(msj):
                    cgv = SC.cg_float(kx, j, j, q, m2, m1)
                    val = Tq[q][ia, ib]
                    if abs(cgv) < 1e-12:
                        sel_ok &= bool(abs(val) < 1e-12)
                    else:
                        pts[kx].append((cgv, val.real))
    pts = {kx: np.array(v) for kx, v in pts.items()}
    d.value("散點(CG, 矩陣元)", pts)
    jf = float(j)
    red_T2f = (3 * jf * jf - jf * (jf + 1)) / math.sqrt(6) / SC.cg_float(2, j, j, 0, j, j)
    redv, redf = [], []
    for j1x, j2x, kx in cases:
        J1, J2 = SC.S_(j1x), SC.S_(j2x)
        acc = 0.0
        for q in range(-kx, kx + 1):
            Vq = _fl(SC.unit_v(J1, J2, kx, q))
            for ia, m1 in enumerate(SC.ms(J1)):
                for ib, m2 in enumerate(SC.ms(J2)):
                    acc += SC.cg_float(kx, J2, J1, q, m2, m1) * Vq[ia, ib]
        redv.append(acc / float(2 * J1 + 1))
        redf.append((-1) ** int(kx + J1 - J2) * math.sqrt((2 * kx + 1) / float(2 * J1 + 1)))
    d.value("單位張量約化矩陣元(7.3.20b)", np.array(redv))
    d.say("Wigner–Eckart (7.3.20)：⟨j1 m1|T^k_q|j2 m2⟩ = C^{k j2 j1}_{q m2 m1}⟨j1‖T^k‖j2⟩——所有 m 的依賴都在耦合係數，物理只剩一個約化矩陣元")
    d.say("書上筆誤：(7.3.20a) 的 C^{k j2 j3} 與 (7.3.20b) 的 1/(2j3+1) 應是 j1；變換式的 Σ_{m1'} 應 Σ_{q'}；p. 598「(7.3.32)」應 (7.2.32)")
    d.say(f"j = {j}：T¹ = J 的球分量，每個非零元 ÷ CG 都 = {we['red_J'][0]:.4f} = −√(j(j+1))（號照書上 C^{{k j2 j1}} 的次序）")
    d.say(f"T² = [J×J]²：T²₀ = (3J_z² − J²)/√6，約化矩陣元 {we['red_T2'][0]:.4f}；CG = 0 的地方矩陣元也是 0（選擇規則）")
    d.say("單位張量 (7.3.22)：⟨j1‖v^k‖j2⟩ = (−1)^{k+j1−j2}√((2k+1)/(2j1+1))，把所有矩陣元乘 CG 加起來 (7.3.20b) 就重得它")
    d.check("轉動 R T^k_q R† = Σ D^k_{q'q}T^k_{q'}（(7.3.1b)，k = 1, 2）", we["rot_err"], 0.0, tol=1e-12)
    d.check("⟨j‖J‖j⟩ = −√(j(j+1))，且每個比值一樣（[平均, 最大偏差]）", list(we["red_J"]), [-math.sqrt(jf * (jf + 1)), 0.0], tol=1e-12)
    d.check("⟨j‖T²‖j⟩ ＝ ⟨j j|T²₀|j j⟩ ÷ C^{2 j j}_{0 j j}", we["red_T2"][0], red_T2f)
    d.check_true("選擇規則：CG = 0 ⇒ 矩陣元 = 0", sel_ok)
    d.check("(7.3.20b)（更正 1/(2j1+1)）重算單位張量 ＝ (7.3.22)", redv, redf)

    @d.plot(size=(7, 4.2))
    def _(fig):
        ax = fig.add_subplot()
        xs = np.linspace(-1, 1, 3)
        for kx, slope, col, lab in ((1, we["red_J"][0], PALETTE[0], r"$T^1=J$"), (2, we["red_T2"][0], PALETTE[1], r"$T^2=[J\times J]^2$")):
            ax.plot(pts[kx][:, 0], pts[kx][:, 1], "o", color=col, label=f"{lab}：斜率 {slope:.4f}")
            ax.plot(xs, slope * xs, "--", color=col, lw=1)
        ax.set_xlabel(r"$C^{k\,j\,j}_{q\,m_2\,m_1}$")
        ax.set_ylabel(r"$\langle j\,m_1|T^k_q|j\,m_2\rangle$")
        ax.set_title(f"j = {j}：矩陣元 ∝ 耦合係數（斜率＝約化矩陣元）")
        ax.legend(fontsize=8)


# ======================================================================== §7.3C
@demo("7.3C", "八面體晶體場中的 d 軌域：T2 −4Dq、E +6Dq", pages="pp. 599–600")
def crystal_field_d_shell(d, n_phi=181):
    Mn = d.value("V⁽⁴⁾(單位D⟨2‖X⁴‖2⟩)", _fl(SC.crystal_matrix(2, 4)))
    lv = SC.crystal_levels(2, 4)
    d.value("能階(精確)", [(str(e), lab, g) for e, lab, g in lv])
    ex = np.array([float(e) for e, _, _ in lv])
    degs = [g for _, _, g in lv]
    labs = [lab for _, lab, _ in lv]
    unit = d.value("單位D⟨2‖X⁴‖2⟩/(15√14)", ex * 15 * math.sqrt(14))
    r4 = d.value("單位D⟨r⁴⟩", ex * math.sqrt(2 / 7))
    Dq = d.value("單位Dq", r4 / (2 / 105))
    direct = np.array(SC.crystal_direct(2, 4))
    d.say("八面體晶體場 (7.3.25)：V⁽⁴⁾ = D[x⁴ + y⁴ + z⁴ − (3/5)r⁴] = D[(2/√70)(X⁴₄ + X⁴₋₄) + (2/5)X⁴₀]")
    d.say("Wigner–Eckart：⟨2 m|V⁽⁴⁾|2 m'⟩ = Σ_q c_q C^{4 2 2}_{q m' m}⟨2‖X⁴‖2⟩——5×5 矩陣 (7.3.27) 只有對角與 m − m' = ±4 的角")
    d.say(f"本徵值 (7.3.28)：{labs[0]} {unit[0]:.0f}、{labs[1]} {unit[1]:+.0f}（單位 D⟨2‖X⁴‖2⟩/(15√14)）；重心 3(−8) + 2(12) = 0")
    d.say("⟨2‖X⁴‖2⟩ = √(2/7)⟨r⁴⟩ (7.3.40) ⇒ −8/105、+4/35（單位 D⟨r⁴⟩）＝ −4Dq、+6Dq，10Dq = E − T2")
    d.say("第二種算法：直接在球面上積分 ∫Y*_{2m}V Y_{2m'}dΩ 再對角化——同一組數；E（x²−y²、z²）的瓣指向配位基所在的 C4 軸，所以在上")
    d.say("書上筆誤：(7.3.28b) 右邊 ket 應 |2,2⟩ + |2,−2⟩")
    d.check("sympy 精確本徵值 ＝ numpy 對角化", np.linalg.eigvalsh(Mn), np.repeat(ex, degs))
    d.check("T2 −8、E +12（單位 D⟨2‖X⁴‖2⟩/(15√14)，(7.3.28)）", unit, [-8, 12])
    d.check("乘 ⟨2‖X⁴‖2⟩ = √(2/7)⟨r⁴⟩ ＝ 球面直接積分（單位 D⟨r⁴⟩）", np.repeat(r4, degs), direct, tol=1e-9)
    d.check("重心 Σ 簡併 × 能量 = 0", float(np.dot(unit, degs)), 0.0, tol=1e-9)
    d.check_true("O 標記：T2（3 個）在下、E（2 個）在上", labs == ["T_2", "E"] and degs == [3, 2])
    d.check("T2 = −4Dq、E = +6Dq", Dq, [-4, 6])

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _lev(ax, 0, 0, "gray", "自由離子 d（5）", w=0.8)
        for y, lab, g in zip(Dq, labs, degs):
            _lev(ax, 2, y, IRC[lab], f"${lab}$（{g}）{y:+.0f}Dq", w=0.8)
            ax.plot([0.4, 1.6], [0, y], ls=":", color=IRC[lab])
        ax.annotate("", xy=(2.6, Dq[0]), xytext=(2.6, Dq[1]), arrowprops=dict(arrowstyle="<->"))
        ax.text(2.7, 0, "10Dq", va="center")
        ax.set_xlim(-0.6, 4.2)
        ax.set_xticks([])
        ax.set_ylabel("能量（Dq）")
        ax.set_title("d 軌域在 $V^{(4)}$ 中的分裂")
        ax2 = fig.add_subplot(1, 2, 2)
        ph = np.linspace(0, 360, n_phi)
        r = np.radians(ph)
        ax2.plot(ph, np.cos(r) ** 4 + np.sin(r) ** 4 - 0.6, color="k", label=r"$V^{(4)}/D$（$z=0$）")
        ax2.plot(ph, 0.4 * np.cos(2 * r) ** 2, color=IRC["E"], label=r"$|x^2-y^2|^2$（E）")
        ax2.plot(ph, 0.4 * np.sin(2 * r) ** 2, color=IRC["T_2"], label=r"$|xy|^2$（$T_2$）")
        ax2.set_xlabel(r"$\varphi$（度，xy 平面）")
        ax2.set_title("E 的瓣指向位能高的 C4 軸")
        ax2.legend(fontsize=7)


@demo("7.3C", "f 殼（j = 3）的四階、六階晶體場與參數定理", pages="pp. 600–603")
def crystal_field_f_shell(d, n_nu=73):
    d4, d6 = 2 / (15 * math.sqrt(22)), 1 / math.sqrt(858)
    lv4, lv6 = SC.crystal_levels(3, 4), SC.crystal_levels(3, 6)
    u4 = d.value("V⁽⁴⁾(單位δ⁽⁴⁾)", np.array([float(e) / d4 for e, _, _ in lv4]))
    u6 = d.value("V⁽⁶⁾(單位δ⁽⁶⁾)", np.array([float(e) / d6 for e, _, _ in lv6]))
    lab4, lab6 = [x for _, x, _ in lv4], [x for _, x, _ in lv6]
    g4, g6 = [g for _, _, g in lv4], [g for _, _, g in lv6]
    d.value("標記(V4, V6)", (lab4, lab6))
    M4, M6 = _fl(SC.crystal_matrix(3, 4)) / d4, _fl(SC.crystal_matrix(3, 6)) / d6
    d.value("V⁽⁴⁾/δ⁽⁴⁾(7×7)", M4)
    nus = d.value("ν(度)", np.linspace(0, 180, n_nu))
    lev = d.value("cosν V4 + sinν V6 的能階", np.array([np.linalg.eigvalsh(math.cos(math.radians(x)) * M4 + math.sin(math.radians(x)) * M6) for x in nus]))
    c4, c6 = dict(zip(lab4, u4)), dict(zip(lab6, u6))
    dim = dict(zip(lab4, g4))
    lin = {lab: (c4[lab], c6[lab]) for lab in lab4}
    ana = np.array([sorted(v for lab in lin for v in [lin[lab][0] * math.cos(math.radians(x)) + lin[lab][1] * math.sin(math.radians(x))] * dim[lab])
                    for x in nus])
    direct = np.array(SC.crystal_direct(3, 4))
    d.say("f 殼（j = 3）的 V⁽⁴⁾ (7.3.29)：7×7 的整數矩陣；本徵值 A2u −12δ⁽⁴⁾、T2u −2δ⁽⁴⁾、T1u +6δ⁽⁴⁾，δ⁽⁴⁾ = 2D⟨3‖X⁴‖3⟩/(15√22)")
    d.say("V⁽⁶⁾ (7.3.35)：A2u −12δ⁽⁶⁾、T1u −5δ⁽⁶⁾、T2u +9δ⁽⁶⁾，δ⁽⁶⁾ = E⟨3‖X⁶‖3⟩/√858（間隔 7 與 14）")
    d.say("書上筆誤：(7.3.31)–(7.3.34a) 與 Fig. 7.3.2 把 T1u、T2u 對調（(x²−y²)z 屬 T2u）；(7.3.36)–(7.3.37b) 少 √(7/13)、多一個 4")
    d.say("j = 3 = A2 + T1 + T2 各出現一次，本徵向量由 O 對稱決定、與 V⁽⁴⁾:V⁽⁶⁾ 的比無關：能階是 cos ν、sin ν 的線性函數")
    d.say("改變 ν 可以排出任何次序（參數定理）：兩個約化矩陣元決定整個 f 殼的分裂")
    d.check("V⁽⁴⁾：A2 −12、T2 −2、T1 +6（單位 δ⁽⁴⁾）", u4, [-12, -2, 6])
    d.check("V⁽⁶⁾：A2 −12、T1 −5、T2 +9（單位 δ⁽⁶⁾）", u6, [-12, -5, 9])
    d.check_true("O 標記（更正版）：V⁽⁴⁾ A2 T2 T1、V⁽⁶⁾ A2 T1 T2（由低到高）", lab4 == ["A_2", "T_2", "T_1"] and lab6 == ["A_2", "T_1", "T_2"])
    d.check("乘 ⟨3‖X⁴‖3⟩ = (√22/11)⟨r⁴⟩ ＝ 球面直接積分", np.repeat(u4 * d4 * math.sqrt(22) / 11, g4), direct, tol=1e-9)
    d.check("重心為零（V⁽⁴⁾、V⁽⁶⁾）", [float(np.dot(u4, g4)), float(np.dot(u6, g6))], [0.0, 0.0], tol=1e-9)
    d.check("混合 cosν V⁽⁴⁾ + sinν V⁽⁶⁾：對角化 ＝ 各 irrep 的線性式", lev, ana, tol=1e-9)

    @d.plot(size=(7.5, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        r = np.radians(nus)
        for lab in lin:
            y = lin[lab][0] * np.cos(r) + lin[lab][1] * np.sin(r)
            ax.plot(nus, y, color=IRC[lab], lw=2, label=f"${lab}$u（{dim[lab]}）")
        for k in range(lev.shape[1]):
            ax.plot(nus[::6], lev[::6, k], "k.", ms=3)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_xlabel(r"混合角 $\nu$（度）：$\cos\nu\,V^{(4)}/\delta^{(4)} + \sin\nu\,V^{(6)}/\delta^{(6)}$")
        ax.set_ylabel("能量")
        ax.set_title("f 殼的晶體場分裂（線＝線性式，點＝7×7 對角化）")
        ax.legend(fontsize=8)


# ======================================================================== §7.3D
@demo("7.3D", "約化矩陣元：單電子 ⟨l‖X^k‖l⟩、氫的 ⟨r⁴⟩、兩電子的 6j", pages="pp. 603–608")
def reduced_matrix_6j(d, l=2, k=4, Ls=(2, 3, 4), n_list=(3, 4, 5, 6, 7)):
    reds = {(lp, kk, ll): SC.reduced_X(lp, kk, ll) for lp, kk, ll in ((l, k, l), (3, 4, 3), (3, 6, 3))}
    d.value("⟨l'‖X^k‖l⟩/⟨r^k⟩", {key: str(v[0]) for key, v in reds.items()})
    r4 = d.value("氫⟨r⁴⟩_nd(a0⁴)", {n: int(SC.r4_hydrogen(n, 2)) for n in n_list})
    r4num = SC.r_power_numeric(3, 2, 4)
    six = {L: SC.sixj(l, k, l, L, l, L) for L in Ls}
    six_cg = {L: SC.sixj_from_cg(k, l, l, L, l, L) for L in Ls}
    d.value("{l k l; L l L}", {L: str(v) for L, v in six.items()})
    fac = d.value("d²約化因子", np.array([float(SC.d2_factor(L, k, l)) for L in Ls]))
    facn = np.array([SC.d2_factor_numeric(L, k, l) for L in Ls])
    d.say("單電子 (7.3.38)–(7.3.40)：⟨l'‖X^k‖l⟩ = √((2l+1)/(2l'+1))C^{k l l'}_{000}⟨r^k⟩ = √(2l+1)(−1)^{k−l}(k l l'; 0 0 0)⟨r^k⟩")
    d.say("⟨2‖X⁴‖2⟩ = √(2/7)⟨r⁴⟩ = 0.5345⟨r⁴⟩、⟨3‖X⁴‖3⟩ = (√22/11)⟨r⁴⟩、⟨3‖X⁶‖3⟩ = −(10√429/429)⟨r⁶⟩")
    d.say(f"氫的 ⟨r⁴⟩（Bockasten 的式子）：3d = {r4.get(3)} a₀⁴、4d = {r4.get(4)} a₀⁴（＝ R_nl 直接積分）；書上筆誤：作者名 Bockaster 應 Bockasten、式號 (74.3.41b) 應 (7.3.41b)")
    d.say("兩電子 (7.3.41)–(7.3.48)：X^k_tot = X^k(1) + X^k(2)，再用一次 Wigner–Eckart；四個耦合係數的和就是 6j (7.3.49)")
    d.say("(7.3.50)：⟨[l²]L‖X^k‖[l²]L⟩/⟨l‖X^k‖l⟩ = 2(−1)^{k+2l+L}√((2l+1)(2L+1)){l k l; L l L}；d² ¹D：2·5·(2/35) = 4/7 = 0.5714")
    d.say("第二種算法：在兩電子耦合態 |[l l]L L⟩ 直接算 X⊗1 + 1⊗X 的期望值再除以 C^{k L L}_{0 L L}——兩個 d 電子的 L = 2 能階只感到 57% 的晶體場")
    d.check_true("(7.3.40b) 兩式（CG 式與 3j 式）相同", all(sp.simplify(v[0] - v[1]) == 0 for v in reds.values()))
    d.check("⟨2‖X⁴‖2⟩ = √(2/7)⟨r⁴⟩", float(reds[(l, k, l)][0]) if (l, k) == (2, 4) else math.sqrt(2 / 7), math.sqrt(2 / 7))
    d.check("⟨r⁴⟩_3d：Bockasten 式 ＝ R_nl 直接積分（sympy）", int(SC.r4_hydrogen(3, 2)), int(r4num))
    d.check("6j：sympy ＝ (7.3.49) 四個 CG 的和", [float(six[L]) for L in Ls], [float(six_cg[L]) for L in Ls])
    d.check("d² 約化因子：6j 式 (7.3.50) ＝ 兩電子態直接算", fac, facn, tol=1e-9)
    if (l, k) == (2, 4) and 2 in Ls:
        d.check("d² ¹D（L = 2）= 4/7", fac[list(Ls).index(2)], 4 / 7)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ns = list(r4)
        ax.semilogy(ns, [r4[n] for n in ns], "o-", color=PALETTE[0], label="Bockasten 式")
        ax.semilogy([3], [float(r4num)], "rx", ms=10, label="R_nl 直接積分")
        ax.set_xlabel("n（nd 軌域）")
        ax.set_ylabel(r"$\langle r^4\rangle$（$a_0^4$）")
        ax.set_title("氫的 ⟨r⁴⟩")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.bar(range(len(Ls)), fac, color=PALETTE[1], label="6j 式 (7.3.50)")
        ax2.plot(range(len(Ls)), facn, "kx", ms=10, label="兩電子態直接算")
        for i, v in enumerate(fac):
            ax2.text(i, v + 0.02 * np.sign(v), f"{v:.4f}", ha="center", fontsize=8)
        ax2.axhline(0, color="k", lw=0.5)
        ax2.set_xticks(range(len(Ls)))
        ax2.set_xticklabels([f"L = {L}" for L in Ls])
        ax2.set_ylabel("⟨[l²]L‖X‖[l²]L⟩ / ⟨l‖X‖l⟩")
        ax2.set_title(f"l = {l}、k = {k} 的兩電子約化因子")
        ax2.legend(fontsize=8)


# ======================================================================== §7.4A
@demo("7.4A", "剛體轉子的 RE 曲面與錐角", pages="pp. 608–613")
def rigid_rotor_re_surface(d, J=10, A=0.2, B=0.4, C=0.6, n_grid=61):
    Bt, G = _sph_grid(n_grid, 2 * n_grid - 1)
    E1 = SC.re_rigid_euler(Bt, G, J, A, B, C)
    E2 = SC.re_rigid_tensor(Bt, G, J, A, B, C)
    b, g = np.radians(Bt), np.radians(G)
    E3 = SC.re_rigid(np.stack([-np.sin(b) * np.cos(g), np.sin(b) * np.sin(g), np.cos(b)], axis=-1), J, A, B, C)
    d.value("β網格", Bt[:, 0])
    d.value("γ網格", G[0])
    d.value("E(β,γ)", E1)
    lv = d.value("量子能階", np.array([e for e, _ in SC.rigid_levels(J, A, B, C)]))
    L2 = J * (J + 1)
    ext = d.value("谷/鞍/山", np.array([L2 * A, L2 * B, L2 * C]))
    sad = float(SC.re_rigid_euler(90.0, 90.0, J, A, B, C))
    Ks = np.array([J, J - 1, J - 2], float)
    cones = d.value("錐角Θ_JK", np.array(SC.cone_angles(J, [int(x) for x in Ks])))
    cone2 = np.degrees(np.arctan2(np.sqrt(L2 - Ks ** 2), Ks))
    Kf = np.arange(0, J + 1, dtype=float)
    sym_form = d.value("對稱陀螺E(K)(A=B)", A * L2 + (C - A) * Kf ** 2)
    sym_num = np.unique(np.round(sorted(e for e, _ in SC.rigid_levels(J, A, A, C)), 8))
    stc = SC.symmetric_top_check(J, A, C)
    d.say("高 J 的半古典圖像：角動量 J 在本體座標裡的方向 n 決定轉動能量；每個量子態對應 RE 曲面上一條等能量線")
    d.say(f"錐角 (7.4.2b)：cos Θ_JK = K/√(J(J+1))；J = {J}：Θ = " + "、".join(f"{c:.1f}°" for c in cones) + f"（K = {J}、{J - 1}、{J - 2}）")
    d.say("RE 曲面 (7.4.3)–(7.4.5)：E(n) = J(J+1)[A n_x² + B n_y² + C n_z²]；張量形式 (7.4.9)–(7.4.10) 同值")
    d.say(f"A, B, C = {A}, {B}, {C}：x 軸是谷（{ext[0]:.0f}）、z 軸是山（{ext[2]:.0f}）、y 軸是鞍（{ext[1]:.0f} = 分隔線）")
    d.say(f"對稱陀螺 A = B (7.4.15)：E = BJ(J+1) + (C − B)K²：K = 0、5、10 → {sym_form[0]:.0f}、{sym_form[min(5, J)]:.0f}、{sym_form[J]:.0f}")
    d.say("書上筆誤：Fig. 7.4.1(d) 標 J = 8，正文與圖說都是 J = 10（21 條路徑）；(7.4.12) 左邊 bra 應 |J J⟩")
    d.check("Euler 式 (7.4.4)–(7.4.5) ＝ 張量式 (7.4.10)", E1, E2)
    d.check("＝ 向量式 J(J+1)(An_x² + Bn_y² + Cn_z²)", E1, E3)
    d.check("網格的極小、y 軸鞍點、極大 = J(J+1)(A, B, C)", [E1.min(), sad, E1.max()], ext, tol=1e-9)
    d.check_true("量子能階都在 [J(J+1)A, J(J+1)C] 內", lv.min() > ext[0] and lv.max() < ext[2])
    d.check("錐角 arccos 式 ＝ arctan 式", cones, cone2)
    d.check("對稱陀螺 (7.4.15) ＝ 對角化（最大誤差）", stc, 0.0, tol=1e-9)
    d.check("對稱陀螺的不同能階 ＝ K = 0…J 的公式", sym_num, sym_form, tol=1e-7)

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _sphere_map(ax, fig, G, Bt, E1, f"RE 曲面（J = {J}）與量子能階等高線")
        ax.contour(G, Bt, E1, levels=np.sort(lv), colors="k", linewidths=0.5)
        ax.contour(G, Bt, E1, levels=[ext[1]], colors="red", linewidths=1.5)
        ax.text(0, 90, "x", color="w", ha="center", va="center")
        ax.text(90, 90, "y", color="w", ha="center", va="center")
        ax.text(180, 5, "z", color="k", ha="center", va="top")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(Kf, sym_form, color=PALETTE[0], label="BJ(J+1) + (C−B)K²")
        ax2.plot(Kf[:len(sym_num)], sym_num, "o", mfc="none", color="k", label="對角化")
        ax2.set_xlabel("K")
        ax2.set_ylabel("E（cm$^{-1}$）")
        ax2.set_title(f"對稱陀螺 A = B = {A}、C = {C}")
        ax2.legend()


@demo("7.4A", "J = 10 不對稱陀螺：成對能階、D2 標記與相關圖", pages="pp. 613–618")
def asymmetric_rotor_levels(d, J=10, A=0.2, B=0.4, C=0.6, n_B=21, n_pair=4):
    lv = SC.rigid_levels(J, A, B, C)
    E = d.value("能階(1/cm)", np.array([e for e, _ in lv]))
    d.value("D2標記", [x for _, x in lv])
    asym = np.linalg.eigvalsh(RT.asym_matrix_formula(J, A, B, C))
    L2 = J * (J + 1)
    sep = d.value("分隔線BJ(J+1)", B * L2)
    low = [(lv[2 * i], lv[2 * i + 1]) for i in range(n_pair)]
    high = [(lv[-2 * i - 2], lv[-2 * i - 1]) for i in range(n_pair)]
    lsplit = d.value("C2(x)叢分裂(1/cm)", np.array([p[1][0] - p[0][0] for p in low]))
    hsplit = d.value("C2(z)叢分裂(1/cm)", np.array([p[1][0] - p[0][0] for p in high]))
    fine = d.value("精細間距(1/cm)", (E[2] + E[3]) / 2 - (E[0] + E[1]) / 2)
    d.value("精細(GHz)", fine * SC.CM_TO_GHZ)
    d.value("超精細(Hz)", lsplit * SC.CM_TO_GHZ * 1e9)
    ind = SC.d2_induced()
    want_low = [set(ind[("x", "0_2" if i % 2 == 0 else "1_2")].split("+")) for i in range(n_pair)]
    want_high = [set(ind[("z", "0_2" if i % 2 == 0 else "1_2")].split("+")) for i in range(n_pair)]
    got_low, got_high = [{p[0][1], p[1][1]} for p in low], [{p[0][1], p[1][1]} for p in high]
    Bs = d.value("B掃描", np.linspace(A, C, n_B))
    corr = d.value("相關圖", SC.rigid_correlation(J, Bs, A, C))
    d.say(f"J = {J}、A, B, C = {A}, {B}, {C} cm⁻¹ (Fig. 7.4.2)：{2 * J + 1} 個能階由對角化 H = AJ_x² + BJ_y² + CJ_z²")
    d.say(f"分隔線 BJ(J+1) = {sep:.1f} cm⁻¹ 以下的能階成對、繞 x 軸（C2(x) 叢），以上的繞 z 軸（C2(z) 叢）")
    d.say("D2 ⊃ C2 的誘導 (7.4.16)：0₂(C2(x))↑D2 = A1 + B1、1₂ = A2 + B2；C2(z)：A1 + B2、A2 + B1——每一對的標記")
    d.say(f"最低一對 ({lv[0][1]}, {lv[1][1]}) {E[0]:.4f}；精細間距 {fine:.4f} cm⁻¹ = {fine * SC.CM_TO_GHZ:.1f} GHz（書上筆誤：印 150 GHz，應 160）")
    d.say("超精細（成對的分裂）由下往上 " + "、".join(f"{x:.2e}" for x in lsplit) + " cm⁻¹：越靠近分隔線穿隧越快"
          "（書上筆誤：Fig. 7.4.2 第二圈 7.7×10⁻⁶ cm⁻¹ = 230 kHz 應 7.7×10⁻⁵ = 2.3 MHz）")
    d.say(f"相關圖 Fig. 7.4.4：B 從 A 到 C，左端長形對稱陀螺（最低 {L2 * A:.0f}）、右端扁形（最高 {L2 * C:.0f}）；p. 616 的 Θ_JJ 應 Θ_JK")
    d.check("(J_x², J_y², J_z²) 對角化 ＝ RT.asym_matrix_formula (5.5.54)", E, asym, tol=1e-9)
    d.check_true("成對的標記 ＝ (7.4.16) 的誘導表示（C2(x) 叢與 C2(z) 叢）", got_low == want_low and got_high == want_high)
    d.check("相關圖端點：B = A 時最低 J(J+1)A、B = C 時最高 J(J+1)C", [corr[0, 0], corr[-1, -1]], [L2 * A, L2 * C], tol=1e-9)
    d.check_true("越靠近分隔線分裂越大（穿隧）", bool(np.all(np.diff(lsplit) > 0) and np.all(np.diff(hsplit) > 0)))
    if (J, A, B, C) == (10, 0.2, 0.4, 0.6):
        f7 = SC.fig742()
        d.check("＝ 本系列卡片 SC.fig742()（最低能階、分隔線、精細間距）", [E[0], sep, fine], [f7["levels"][0][0], f7["separatrix"], f7["fine_cm"]])

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k in range(corr.shape[1]):
            ax.plot(Bs, corr[:, k], color="gray", lw=0.8)
        ax.plot(Bs, Bs * L2, "r--", lw=1, label="分隔線 BJ(J+1)")
        ax.axvline(B, color=PALETTE[0], lw=1)
        ax.set_xlabel("B（cm$^{-1}$）")
        ax.set_ylabel("E（cm$^{-1}$）")
        ax.set_title(f"相關圖 Fig. 7.4.4（J = {J}）")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        idx = np.arange(1, n_pair + 1)
        ax2.semilogy(idx, np.abs(lsplit), "o-", color=PALETTE[0], label="C2(x) 叢（分隔線下）")
        ax2.semilogy(idx, np.abs(hsplit), "s-", color=PALETTE[1], label="C2(z) 叢（分隔線上）")
        ax2.set_xticks(idx)
        ax2.set_xlabel("第幾對（從外側往分隔線）")
        ax2.set_ylabel("成對分裂（cm$^{-1}$）")
        ax2.set_title("超精細分裂：近分隔線穿隧快")
        ax2.legend(fontsize=8)


# ======================================================================== §7.4B
@demo("7.4B", "八面體陀螺 J = 30：能階叢與分裂樣式", pages="pp. 618–625")
def sf6_octahedral_clusters(d, J=30, n_grid=61, seed=3):
    cl = SC.octa_clusters(J)
    d.value("C4叢(K4,標記)", [(c["K"], "+".join(c["labels"])) for c in cl if c["kind"] == "C4"])
    d.value("C3叢(K3,標記)", [(c["K"], "+".join(c["labels"])) for c in cl if c["kind"] == "C3"])
    ratios = {(c["kind"], c["K"]): {lab: o / c["S"] for lab, o in c["offsets"].items()} for c in cl if abs(c["S"]) > 1e-9}
    d.value("偏移/S", {f"{kk[0]} K={kk[1]}": {lab: round(v, 3) for lab, v in r.items()} for kk, r in ratios.items()})

    def per(kind):
        return 4 if kind == "C4" else 3

    show = [kk for kk in (("C4", J - 2), ("C4", J - 1), ("C4", J - 4), ("C3", J)) if kk in ratios]     # 卡片上的四叢（遠離分隔線）
    pat_err = max(abs(ratios[kk][lab] - SC.CLUSTER_PATTERNS[(kk[0], kk[1] % per(kk[0]))][lab]) for kk in show for lab in ratios[kk])

    def frob(kind, K):
        f = SO.frobenius(kind)[f"{K % per(kind)}_{per(kind)}"][0]
        return sorted(nm for a, nm in enumerate(SO.O_IRREP_NAMES) for _ in range(int(f[a])))

    lab_ok = all(sorted(c["labels"]) == frob(c["kind"], c["K"]) for c in cl)
    m04 = d.value("0₄模型", SC.octa_model_04())
    dims = {"A_1": 1, "A_2": 1, "E": 2, "T_1": 3, "T_2": 3}
    m04x = sorted(v for lab, v in m04.items() for _ in range(dims[lab]))
    S6 = np.array(SO.SITES, float)
    adj = np.linalg.eigvalsh(np.array([[1.0 if abs(a @ b) < 1e-9 else 0.0 for b in S6] for a in S6]))
    bottom = d.value("最低10個", SC.bottom_sequence(J))
    sepa = SC.separatrix_angles()
    cut = d.value("截止K4,K3", SC.cluster_cutoffs(J))
    cones = d.value(f"錐角(K={J}…{J - 6})", np.array(SC.cone_angles(J, range(J, J - 7, -1))))
    rng = np.random.default_rng(seed)
    bb, gg = rng.uniform(0, 180, 50), rng.uniform(0, 360, 50)
    re1 = SC.octa_re(_unit(bb, gg))
    re2 = SC.octa_re_euler(bb, gg)
    Bt, G = _sph_grid(n_grid, 2 * n_grid - 1)
    F = SC.octa_re_euler(Bt, G)
    d.say("八面體陀螺 (7.4.17)–(7.4.18)：H = BJ² + 10t(J_x⁴ + J_y⁴ + J_z⁴ − (3/5)J⁴)；RE 曲面 ∝ n_x⁴ + n_y⁴ + n_z⁴ − 3/5")
    d.say(f"t > 0：六個 C4 軸是山（+2/5）、八個 C3 軸是谷（−4/15）、C2 是鞍（−1/10）；分隔線與 C4 軸夾 {sepa[0]:.2f}°、與 C3 軸夾 {sepa[1]:.2f}°")
    d.say(f"J = {J}：截止 K4 = √(J(J+1))cos 35.26° = {cut[0]:.2f}、K3 = {cut[1]:.2f}；錐角 " + "、".join(f"{c:.1f}°" for c in cones))
    d.say("C4 叢（6 態，由高往下 K4 = J…）的標記 ＝ (K4 mod 4)↑O；C3 叢（8 態，由低往上）＝ (K3 mod 3)↑O（誘導表示）")
    d.say("叢內樣式 (7.4.20)–(7.4.21)：0₄↑O：A1 4S、T1 0、E −2S（＝ 八面體鄰接矩陣的本徵值）；1₄↑O：T2 +2S、T1 −2S；0₃↑O：A2 3S、T2 S、T1 −S、A1 −3S")
    d.say("書上筆誤：(7.4.20) 的 1₄ 一欄兩行都印 T2 = 2S，第二行應 T1 = −2S；(7.4.18) 的上標 4 應在 J 上")
    d.say("最低 10 個 (7.4.22)：" + " ".join(bottom))
    d.check_true("C4、C3 叢的標記 ＝ (K mod 4)↑O、(K mod 3)↑O（SO.frobenius）", lab_ok)
    d.check_true(f"K4 = J−1, J−2, J−4 與 K3 = J 的偏移/S ≈ 更正的 (7.4.20)–(7.4.21)（最大差 {pat_err:.3f} < 0.1）", pat_err < 0.1)
    d.check("0₄↑O 模型（octa_model_04）＝ 八面體鄰接矩陣本徵值", m04x, adj, tol=1e-9)
    if J == 30:
        d.check("最低 10 個 ＝ (7.4.22)", bottom, ["A_1", "T_1", "T_2", "A_2", "T_2", "E", "T_1", "T_2", "E", "T_1"])
    d.check("分隔線角（brentq）＝ arccos√(2/3)", sepa[0], math.degrees(math.acos(math.sqrt(2 / 3))), tol=1e-8)
    d.check("RE：n_x⁴+n_y⁴+n_z⁴−3/5 ＝ (7.4.19) 的角函數", re1, re2)

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _sphere_map(ax, fig, G, Bt, F, "RE 曲面 $n_x^4+n_y^4+n_z^4-3/5$", cmap="coolwarm")
        c3b = math.degrees(math.acos(1 / math.sqrt(3)))
        ax.plot([0, 90, 180, 270, 360] * 1, [90] * 5, "k^", ms=6, label="C4（山）")
        ax.plot([45, 135, 225, 315] * 2, [c3b] * 4 + [180 - c3b] * 4, "wv", mec="k", ms=6, label="C3（谷）")
        ax.plot([45, 135, 225, 315], [90] * 4, "ks", mfc="none", ms=6, label="C2（鞍）")
        ax.legend(fontsize=7, loc="lower right")
        ax2 = fig.add_subplot(1, 2, 2)
        for i, kk in enumerate(show):
            for lab, v in ratios[kk].items():
                _lev(ax2, 2 * i, v, IRC[lab], f"${lab}$", w=0.9, fs=7)
        ax2.set_xticks([2 * i for i in range(len(show))])
        ax2.set_xticklabels([f"{kk[0]}\nK={kk[1]}" for kk in show], fontsize=8)
        ax2.set_xlim(-0.8, 2 * len(show))
        ax2.set_ylabel("(E − 重心)/S")
        ax2.set_title(f"J = {J} 的叢內樣式 (7.4.20)–(7.4.21)")


@demo("7.4B", "四階＋六階張量 T^{4,6}(ν)：谷從 C3 移到 C2", pages="pp. 625–628")
def t46_mixed_tensor(d, J=10, n_nu=37, J_big=30, nu_units=2.0, n_grid=61):
    sg = d.value("[C3,T]大小", SC.t46_sign_check())
    nus = d.value("ν(弧度)", np.linspace(0.0, math.pi, n_nu))
    lev = d.value(f"J={J}能階", np.array([np.linalg.eigvalsh(SC.t46_operator(J, x)) for x in nus]))
    cl = d.value(f"J={J_big}最低兩叢", SC.t46_clusters(J_big, nu_units))
    fr = SO.frobenius("C2")
    want = [sorted(nm for a, nm in enumerate(SO.O_IRREP_NAMES) for _ in range(int(fr[key][0][a]))) for key in ("A", "B")]
    H = SC.t46_operator(J, 0.7)
    R4, R3 = RT.D_axis(J, (0, 0, 1), 90), RT.D_axis(J, (1, 1, 1), 120)
    comm = max(np.abs(R4 @ H - H @ R4).max(), np.abs(R3 @ H - H @ R3).max())
    rng = np.random.default_rng(5)
    v = rng.normal(size=(200, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    nu = nu_units * math.pi / 6
    Bt, G = _sph_grid(n_grid, 2 * n_grid - 1)
    with np.errstate(all="ignore"):
        e46 = SC.re46(v, 0.0)
        Emap = SC.re46(_unit(Bt, G), nu)
        c2v = float(SC.re46(np.array([1.0, 1.0, 0.0]) / math.sqrt(2), nu))
    eoct = math.sqrt(7 / 12) * math.sqrt(9 / (4 * math.pi)) * 20 / 8 * SC.octa_re(v)
    d.value("RE(ν)網格", Emap)
    d.say("四階與六階張量的混合 (7.4.23)–(7.4.25)：T^{4,6}(ν) = T^{[4]}cos ν + T^{[6]}sin ν，兩者都是 O 的純量（與 C4、C3 對易）")
    d.say(f"書上筆誤：(7.4.24) 的 T^{{[4]}} = √(7/12)[T⁴₀ − √(5/14)(T⁴₄ + T⁴₋₄)] 應 +：照印的與繞 (111) 的 120° 不對易（[C3, T] 大小 {sg['T4-']:.3f}）")
    d.say("RE 曲面 (7.4.26)–(7.4.27)：ν = 0 就是 (7.4.19) 的四階曲面；ν 變大，最低點從 C3 軸移到 C2 軸（ν = π/3 時 12 個 C2 谷）")
    d.say(f"J = {J_big}、ν = {nu_units:g}π/6：最低兩叢各 12 個態 {'+'.join(cl[0])}、{'+'.join(cl[1])} ＝ 0₂↑O、1₂↑O（C2 位置的誘導表示）")
    d.say(f"J = {J} 的 {2 * J + 1} 個能階隨 ν 的相關圖：O 的對稱讓不同標記的能階可以交叉")
    d.check_true("T^{[4]} 用 + 號與 C3 對易、照印的 − 號不對易；T^{[6]} 對易", sg["T4+"] < 1e-12 and sg["T4-"] > 0.1 and sg["T6"] < 1e-12)
    d.check("T^{4,6}(ν) 與 C4、C3 對易（O 的純量）", comm, 0.0, tol=1e-10)
    d.check(f"J = {J_big} 最低兩叢 ＝ 0₂↑O、1₂↑O（SO.frobenius）", [sorted(cl[0]), sorted(cl[1])], want)
    d.check("(7.4.26) 在 ν = 0 ＝ (7.4.19) 的四階 RE 曲面 × 常數", e46, eoct)
    d.check_true(f"ν = {nu_units:g}π/6 的 RE 最低點在 C2 軸", abs(float(np.nanmin(Emap)) - c2v) < 1e-9)

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        nd = np.degrees(nus)
        for k in range(lev.shape[1]):
            ax.plot(nd, lev[:, k], color=PALETTE[k % 5], lw=0.9)
        ax.axvline(math.degrees(nu), color="gray", ls="--", lw=0.8)
        ax.set_xlabel(r"$\nu$（度）")
        ax.set_ylabel(r"$T^{4,6}(\nu)$ 的本徵值")
        ax.set_title(f"J = {J} 的能階相關")
        ax2 = fig.add_subplot(1, 2, 2)
        _sphere_map(ax2, fig, G, Bt, Emap, f"RE 曲面 ν = {nu_units:g}π/6", cmap="coolwarm")
        ax2.plot([45, 135, 225, 315], [90] * 4, "ks", mfc="none", ms=6)
        ax2.text(45, 98, "C2", fontsize=8, ha="center", va="top")


# ======================================================================== §7.5A
@demo("7.5A", "Euler 角定義的旋量態與自旋向量", pages="pp. 628–631")
def spinor_euler_states(d, alpha=0.0, beta=90.0, gamma=0.0, n_beta=37):
    psi = d.value("ψ", SC.spinor_euler(alpha, beta, gamma))
    S = d.value("⟨J⟩", SC.spin_vector(psi))
    a, b = math.radians(alpha), math.radians(beta)
    Sf = 0.5 * np.array([math.cos(a) * math.sin(b), math.sin(a) * math.sin(b), math.cos(b)])
    Jh = RT.jmat(0.5)
    Sq = np.array([np.real(psi.conj() @ Jh[k] @ psi) for k in ("Jx", "Jy", "Jz")])
    psi360 = SC.spinor_euler(alpha, beta, gamma + 360.0)
    S77 = SC.spin_vector(SC.spinor_euler(alpha, beta, gamma + 77.0))
    bs = d.value("β", np.linspace(0, 180, n_beta))
    p1 = d.value("|ψ1|²(β)", np.array([abs(SC.spinor_euler(alpha, x, gamma)[0]) ** 2 for x in bs]))
    path = d.value("⟨J⟩(β)", np.array([SC.spin_vector(SC.spinor_euler(alpha, x, gamma)) for x in bs]))
    d.say("旋量 (7.5.2)：(ψ1, ψ2) = R(αβγ)|↑⟩ = (e^{−iα/2}cos(β/2), e^{iα/2}sin(β/2))e^{−iγ/2}，R = e^{−iαJ_z}e^{−iβJ_y}e^{−iγJ_z}")
    d.say("書上筆誤：p. 630 說「繞 x、y、z 軸」，應 z、y、z")
    d.say("自旋向量 (Fig. 7.5.2)：⟨J⟩ = ½(cos α sin β, sin α sin β, cos β)——β、α 是它在球面上的極角、方位角；γ 只是整體相位")
    d.say(f"({alpha:g}°, {beta:g}°, {gamma:g}°)：ψ = ({psi[0]:.4f}, {psi[1]:.4f})、⟨J⟩ = ({S[0]:.4f}, {S[1]:.4f}, {S[2]:.4f})")
    d.say("γ 加 360° 旋量變號（2π 轉動 = −1），⟨J⟩ 不變：自旋向量是旋量的「平方」，球面角是旋量角的兩倍")
    d.check("spinor_euler ＝ RT.su2_euler(α,β,γ) 的第一行", psi, RT.su2_euler(alpha, beta, gamma)[:, 0])
    d.check("⟨J⟩ = ½(cos α sin β, sin α sin β, cos β)", S, Sf)
    d.check("＝ ⟨ψ|J|ψ⟩（RT.jmat(½) 直接算）", S, Sq)
    d.check("γ + 360° ⇒ ψ → −ψ", psi360, -psi)
    d.check("γ 只改整體相位：⟨J⟩ 不變", S77, S)
    d.check("|ψ1|² = cos²(β/2)", p1, np.cos(np.radians(bs) / 2) ** 2)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(bs, p1, color=PALETTE[0], label=r"$|\psi_1|^2=\cos^2(\beta/2)$")
        ax.plot(bs, 1 - p1, color=PALETTE[1], label=r"$|\psi_2|^2=\sin^2(\beta/2)$")
        ax.axvline(beta, color="gray", ls="--", lw=0.8)
        ax.set_xlabel(r"$\beta$（度）")
        ax.set_ylabel("機率")
        ax.set_title("旋量分量 (7.5.2)")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        t = np.linspace(0, 2 * np.pi, 200)
        ax2.plot(0.5 * np.cos(t), 0.5 * np.sin(t), color="lightgray")
        ax2.plot(np.hypot(path[:, 0], path[:, 1]), path[:, 2], color=PALETTE[2], label=r"$\beta$ 從 0 到 180°")
        ax2.plot([math.hypot(S[0], S[1])], [S[2]], "o", color=PALETTE[1], label="本例")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$\sqrt{\langle J_x\rangle^2+\langle J_y\rangle^2}$")
        ax2.set_ylabel(r"$\langle J_z\rangle$")
        ax2.set_title("自旋向量在子午面上（半徑 ½）")
        ax2.legend(fontsize=8)


# ======================================================================== §7.5B
@demo("7.5B", "軸角（曲柄）表示：自旋向量繞 ω 進動", pages="pp. 631–633")
def spinor_crank_evolution(d, A=4.0, B=0.0, C=1.0, D=2.0, t_max=3.0, n_t=61):
    H = SC.osc_hamiltonian(A, B, C, D)
    o = SC.h_to_omega(H)
    for k in ("omega0", "omega_vec", "omega", "theta", "phi", "omega0_book"):
        d.value(k, o[k])
    ev = d.value("本徵值", np.linalg.eigvalsh(H))
    psi0 = np.array([1.0, 0.0], complex)
    ts = d.value("t", np.linspace(0.0, t_max, n_t))
    ps = np.array([SC.evolve(H, psi0, x) for x in ts])
    pc = np.array([SC.crank_evolve(H, psi0, x) for x in ts])
    Sv = d.value("⟨J⟩(t)", np.array([SC.spin_vector(p) for p in ps]))
    wh = o["omega_vec"] / o["omega"]
    T = 2 * math.pi / o["omega"]
    ST = SC.spin_vector(SC.evolve(H, psi0, T))
    d.say("任意 2×2 Hermite H = ω0·1 + ½ω·σ (7.5.4)–(7.5.5)：ω0 = (H11 + H22)/2、ω = (2Re H21, 2Im H21, H11 − H22)")
    d.say(f"書上筆誤：(7.5.5e)、(7.5.12) 的 ω0 = (H11 + H12)/2 應 (H11 + H22)/2（照印給 {o['omega0_book']:g}）；p. 632「(7.4.5f)」應 (7.5.5f)")
    d.say(f"H = [[A, B−iC],[B+iC, D]]，(A,B,C,D) = ({A:g},{B:g},{C:g},{D:g})：ω0 = {o['omega0']:g}、ω = {tuple(np.round(o['omega_vec'], 4))}、"
          f"|ω| = {o['omega']:.4f}、θ = {o['theta']:.2f}°、φ = {o['phi']:.2f}°")
    d.say(f"本徵值 ω0 ± |ω|/2 = {ev[1]:.4f}、{ev[0]:.4f}")
    d.say("時間演化 (7.5.7)：|ψ(t)⟩ = e^{−iω0t}R[φ θ ωt]|ψ(0)⟩——自旋向量繞「曲柄」ω 以角速度 |ω| 進動（Fig. 7.5.3）")
    d.check("本徵值 = ω0 ± |ω|/2", ev, [o["omega0"] - o["omega"] / 2, o["omega0"] + o["omega"] / 2])
    d.check("e^{−iHt}ψ0（expm）＝ e^{−iω0t}R[φθωt]ψ0（曲柄式）", ps, pc, tol=1e-12)
    d.check("S·ω̂ 守恆", Sv @ wh, np.full(len(ts), Sv[0] @ wh))
    d.check("|S| = ½", np.linalg.norm(Sv, axis=1), np.full(len(ts), 0.5))
    d.check("週期 2π/|ω| 後自旋向量回到原處", ST, Sv[0])

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, lab in enumerate((r"$\langle J_x\rangle$", r"$\langle J_y\rangle$", r"$\langle J_z\rangle$")):
            ax.plot(ts, Sv[:, k], color=PALETTE[k], label=lab)
        ax.set_xlabel("t")
        ax.set_title(f"自旋向量（週期 2π/|ω| = {T:.3f}）")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(Sv[:, 1], Sv[:, 2], color=PALETTE[3], label="S(t) 在 yz 面的投影")
        ax2.annotate("", xy=(0.5 * wh[1], 0.5 * wh[2]), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="k"))
        ax2.text(0.5 * wh[1], 0.5 * wh[2], r" $\hat\omega$")
        ax2.plot([Sv[0, 1]], [Sv[0, 2]], "o", color=PALETTE[1])
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$\langle J_y\rangle$")
        ax2.set_ylabel(r"$\langle J_z\rangle$")
        ax2.set_title("繞曲柄的錐形進動")
        ax2.legend(fontsize=8)


# ======================================================================== §7.5C
@demo("7.5C", "二維振子的角動量變數：Lissajous 與自旋向量", pages="pp. 633–636")
def oscillator_spin_variables(d, A=4.0, B=0.0, C=1.0, D=2.0, psi0=(1.0, 0.5), t_max=2 * math.pi, n_t=400):
    p0 = np.asarray(psi0, complex)
    ts = d.value("t", np.linspace(0.0, t_max, n_t))
    tr = d.value("x1,p1,x2,p2", SC.lissajous(A, B, C, D, p0, ts))
    trn = SC.lissajous_numeric(A, B, C, D, p0, ts)
    x1, p1, x2, p2 = tr.T
    jv = SC.jvars(x1, p1, x2, p2)
    Jv = d.value("J_x,J_y,J_z", np.stack([jv["Jx"], jv["Jy"], jv["Jz"]], axis=1))
    sv = np.array([SC.spin_vector([a + 1j * b, c + 1j * e]) for a, b, c, e in tr])
    hc = d.value("H_c(t)", SC.hc_value(A, B, C, D, x1, p1, x2, p2))
    half = 0.5 * float(np.real(p0.conj() @ SC.osc_hamiltonian(A, B, C, D) @ p0))
    d.say("二維振子 (7.5.8)–(7.5.11)：令 ψ_j = x_j + ip_j，iψ̇ = Hψ 就是兩個耦合振子的 Hamilton 方程 (7.5.10a)（C 項是 Coriolis 耦合）")
    d.say("古典能量 (7.5.10b)：H_c = (A/2)(p1²+x1²) + (D/2)(p2²+x2²) + B(p1p2+x1x2) + C(x1p2 − x2p1) = ½⟨ψ|H|ψ⟩")
    d.say("角動量變數 (7.5.13)：J_x = x1x2 + p1p2、J_y = x1p2 − x2p1、J_z = ½(x1² − x2² + p1² − p2²)、J_0 = I/2")
    d.say("⇒ H_c = BJ_x + CJ_y + (A−D)/2·J_z + (A+D)/2·J_0 (7.5.14a)；書上筆誤：(7.5.13) 的 J_z = (ψ1*ψ1 + ψ2*ψ2)/2 應減號")
    d.say(f"(A,B,C,D) = ({A:g},{B:g},{C:g},{D:g})、ψ0 = {tuple(psi0)}：H_c = {half:.4f} 守恆；(J_x, J_y, J_z) 就是旋量的自旋向量（二維振子 = 兩態系統）")
    d.check("解析 e^{−iHt}ψ0 ＝ solve_ivp 積分 (7.5.10a)", tr, trn, tol=1e-8)
    d.check("(J_x, J_y, J_z)（(7.5.13) 更正）＝ spin_vector(ψ)", Jv, sv)
    d.check("H_c 守恆且 = ½⟨ψ|H|ψ⟩", hc, np.full(len(ts), half), tol=1e-9)
    d.check("(7.5.14a) ＝ (7.5.10b) ＝ ½⟨ψ|H|ψ⟩（隨機點，hc_check）", SC.hc_check(), 0.0, tol=1e-12)
    d.check("I = x1² + p1² + x2² + p2² 守恆", jv["J0"] * 2, np.full(len(ts), float(np.vdot(p0, p0).real)), tol=1e-9)

    @d.plot(size=(10, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(x1, x2, color=PALETTE[0], lw=0.9)
        ax.plot([x1[0]], [x2[0]], "o", color=PALETTE[1])
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x_1$")
        ax.set_ylabel(r"$x_2$")
        ax.set_title("Lissajous 軌跡（Coriolis 耦合）")
        ax2 = fig.add_subplot(1, 2, 2)
        for k, lab in enumerate((r"$J_x$", r"$J_y$", r"$J_z$")):
            ax2.plot(ts, Jv[:, k], color=PALETTE[k], label=lab)
        ax2.set_xlabel("t")
        ax2.set_title("角動量變數 (7.5.13)")
        ax2.legend(fontsize=8)


# ======================================================================== §7.5D
@demo("7.5D", "偏振橢圓與 Stokes 向量", pages="pp. 636–641")
def polarization_ellipse_stokes(d, phi=20.0, psi=15.0, I=1.0, n_Phi=181):
    a, b = math.sqrt(I) * math.cos(math.radians(psi)), math.sqrt(I) * math.sin(math.radians(psi))
    R, L = (a + b) / math.sqrt(2), (a - b) / math.sqrt(2)
    for k, v in (("a", a), ("b", b), ("R", R), ("L", L)):
        d.value(k, v)
    Sc = d.value("Stokes(S_A,S_B,S_C)", SC.stokes_circular(R, L, phi))
    st = SC.state_circular(R, L, phi)
    So = SC.stokes_of(st)
    nu = d.value("ν(度)", 0.5 * math.degrees(math.acos(Sc[0] / I)))
    vt = d.value("ϑ(度)", 0.5 * math.degrees(math.atan2(Sc[2], Sc[1])))
    X, Y = d.value("X", math.sqrt(I) * math.cos(math.radians(nu))), d.value("Y", math.sqrt(I) * math.sin(math.radians(nu)))
    Sl = SC.stokes_linear(X, Y, vt)
    Sl2 = SC.stokes_of(SC.state_linear(X, Y, vt))
    Phis = np.linspace(0, 360, n_Phi)
    Ef = d.value("E(Φ)", SC.ellipse_field(st, Phis))
    Ef2 = SC.ellipse_circular_formula(R, L, phi, Phis)
    eC, eA = d.value("Euler(C軸)", (2 * phi, 90 - 2 * psi)), d.value("Euler(A軸)", (2 * vt, 2 * nu))
    d.say("偏振光 = 二維振子：E = Re(ψ_x, ψ_y)e^{−iΦ} (7.5.15)；線基底 |x⟩、|y⟩ 與圓基底 |r⟩ = (|x⟩ + i|y⟩)/√2、|l⟩ (7.5.16)–(7.5.19)")
    d.say(f"圓基底：長軸方位 φ，半軸 a = (R+L)/√2 = √I cos ψ、b = (R−L)/√2 = √I sin ψ (7.5.20)；φ = {phi:g}°、ψ = {psi:g}°：a = {a:.4f}、b = {b:.4f}、R = {R:.4f}、L = {L:.4f}")
    d.say("Stokes 向量 (7.5.21)–(7.5.25)：I(cos2ψ cos2φ, cos2ψ sin2φ, sin2ψ) = (X² − Y², 2XY cos2ϑ, 2XY sin2ϑ)")
    d.say(f"= ({Sc[0]:.4f}, {Sc[1]:.4f}, {Sc[2]:.4f})；線基底 ν = {nu:.2f}°、ϑ = {vt:.2f}°、X = {X:.4f}、Y = {Y:.4f}")
    d.say(f"半角變全角 (7.5.26)–(7.5.27)：C 軸的 Euler 角 (2φ, 90° − 2ψ) = ({eC[0]:.2f}°, {eC[1]:.2f}°)、A 軸 (2ϑ, 2ν) = ({eA[0]:.2f}°, {eA[1]:.2f}°)；北極右旋圓、赤道線偏振")
    d.say("書上筆誤：(7.5.20c,d) 漏 √（a = √I cos ψ）；(7.5.23) 的 sin²φ 應 sin2φ、σ_C 應 diag(1,−1)；(7.5.24) 的 sin²ϑ 應 sin2ϑ；Fig. 7.5.4 圖說把 |l⟩、|r⟩ 說反")
    d.check("Stokes：圓基底公式 (7.5.25) ＝ ⟨ψ|σ|ψ⟩（態 (7.5.19)）", So, Sc)
    d.check("線基底公式 (7.5.25) 與線基底的態 (7.5.17) 給同一個向量", np.concatenate([Sl, Sl2]), np.concatenate([Sc, Sc]))
    d.check("E(Φ)：Re(ψe^{−iΦ}) ＝ (7.5.20a,b)（更正 √I）", Ef, Ef2)
    d.check("純態 |S| = I", float(np.linalg.norm(Sc)), I)
    d.check_true("σ 的圓、線兩種基底表示 (7.5.21)–(7.5.22)、|r⟩ 逆時針轉（正文）", SC.pauli_bases()["ok"] and SC.handedness_check())
    if (phi, psi, I) == (20.0, 15.0, 1.0):
        cd = SC.ellipse_card()
        d.check("＝ 本系列卡片 SC.ellipse_card()", [a, b, R, L, nu, vt], [cd["a"], cd["b"], cd["R"], cd["L"], cd["nu"], cd["vartheta"]])

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(Ef[:, 0], Ef[:, 1], color=PALETTE[0], label="E(Φ)")
        f = math.radians(phi)
        u, w = np.array([math.cos(f), math.sin(f)]), np.array([-math.sin(f), math.cos(f)])
        box = np.array([a * u + b * w, -a * u + b * w, -a * u - b * w, a * u - b * w, a * u + b * w])
        ax.plot(box[:, 0], box[:, 1], ls=":", color="gray", label="2a × 2b 盒")
        ax.plot([-a * u[0], a * u[0]], [-a * u[1], a * u[1]], color=PALETTE[1], lw=1, label=f"長軸 φ = {phi:g}°")
        ax.plot([X, -X, -X, X, X], [Y, Y, -Y, -Y, Y], ls="--", color=PALETTE[2], lw=0.8, label="2X × 2Y 盒（線基底）")
        ax.annotate("", xy=Ef[3], xytext=Ef[0], arrowprops=dict(arrowstyle="->", color=PALETTE[0]))
        ax.set_aspect("equal")
        ax.set_xlabel(r"$E_x$")
        ax.set_ylabel(r"$E_y$")
        ax.set_title("偏振橢圓 (7.5.20)")
        ax.legend(fontsize=7, loc="lower right")
        ax2 = fig.add_subplot(1, 2, 2)
        t = np.linspace(0, 2 * np.pi, 200)
        ax2.plot(I * np.cos(t), I * np.sin(t), color="lightgray")
        ax2.plot([0, Sc[0]], [0, Sc[1]], color=PALETTE[3])
        ax2.plot([Sc[0]], [Sc[1]], "o", color=PALETTE[3], label=f"(S_A, S_B)，S_C = {Sc[2]:.4f}")
        ax2.plot([Sl[0]], [Sl[1]], "kx", ms=10, label="線基底算的")
        ax2.text(0.3 * I, 0.05 * I, f"2φ = {2 * phi:g}°")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$S_A$")
        ax2.set_ylabel(r"$S_B$")
        ax2.set_title("Poincaré–Stokes 球的赤道投影")
        ax2.legend(fontsize=7, loc="lower left")


# ======================================================================== §7.5E
@demo("7.5E", "Faraday 旋轉與雙折射：Stokes 向量的進動", pages="pp. 641–644")
def faraday_birefringence(d, C=0.3, A=1.0, t=2.0, A2=1.5, D2=1.0, n_t=61):
    fc, bc = SC.faraday_check(C, A, t), SC.birefringence_check(A2, D2, t)
    for k, v in fc.items():
        d.value("Faraday " + k, v)
    for k, v in bc.items():
        d.value("雙折射 " + k, v)
    cd = SC.ellipse_card()
    psiF = SC.state_circular(cd["R"], cd["L"], SC.ELLIPSE_CARD["phi"])
    tF = np.linspace(0, math.pi / abs(C), n_t)
    HF = SC.osc_hamiltonian(A, 0, C, A)
    SF = d.value("Faraday S(t)", np.array([SC.stokes_of(SC.evolve(HF, psiF, x)) for x in tF]))
    psiB = SC.state_linear(math.cos(0.4), math.sin(0.4), 10.0)
    tB = np.linspace(0, 2 * math.pi / abs(A2 - D2), n_t)
    HB = SC.osc_hamiltonian(A2, 0, 0, D2)
    SB = d.value("雙折射 S(t)", np.array([SC.stokes_of(SC.evolve(HB, psiB, x)) for x in tB]))

    def rot(v, ang, ax):
        c, s = math.cos(ang), math.sin(ang)
        if ax == "C":
            return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]])
        return np.array([v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]])

    SFr = np.array([rot(SF[0], 2 * C * x, "C") for x in tF])
    SBr = np.array([rot(SB[0], (A2 - D2) * x, "A") for x in tB])
    d.say("Faraday 效應 (7.5.29)：A = D、B = 0、C ≠ 0（磁場沿光軸）⇒ ω 沿 C 軸，Stokes 向量繞 C 軸轉 2Ct：橢圓率 ψ 不變、長軸轉 Ct")
    d.say(f"C = {C:g}、t = {t:g}：長軸轉 {fc['dphi']:.2f}°（= Ct），S_C = {fc['SC0']:.4f} 不變")
    d.say("雙折射 (7.5.30)：B = C = 0、A ≠ D ⇒ ω 沿 A 軸，盒角 ν 不變、相位差 ϑ 變 (A − D)t/2")
    d.say(f"A − D = {A2 - D2:g}、t = {t:g}：ϑ 變 {bc['dvt']:.2f}°、S_A = {bc['SA0']:.4f} 不變")
    d.say("書上筆誤：(7.5.28) 印 C(x1p1 − x2p1)，應 x1p2；Fig. 7.5.7 圖說的 Figure 7.11(a) 應 7.5.7(a)")
    d.check("Faraday：S_C 守恆", SF[:, 2], np.full(n_t, SF[0, 2]))
    d.check("Faraday：e^{−iHt} 的 Stokes ＝ 繞 C 軸轉 2Ct 的轉動矩陣", SF, SFr)
    d.check("長軸轉角 = Ct（度）", fc["dphi"], fc["expected"])
    d.check("雙折射：S_A 守恆", SB[:, 0], np.full(n_t, SB[0, 0]))
    d.check("雙折射：e^{−iHt} 的 Stokes ＝ 繞 A 軸轉 (A−D)t", SB, SBr)
    d.check("ϑ 變 (A − D)t/2（度）", bc["dvt"], bc["expected"])

    @d.plot(size=(10, 4.2))
    def _(fig):
        t_ = np.linspace(0, 2 * np.pi, 200)
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(np.cos(t_), np.sin(t_), color="lightgray")
        ax.plot(SF[:, 0], SF[:, 1], "o-", ms=2, color=PALETTE[0], label="S(t)：繞 C 軸")
        ax.plot([SF[0, 0]], [SF[0, 1]], "s", color=PALETTE[1], label="t = 0")
        ax.set_aspect("equal")
        ax.set_xlabel(r"$S_A$")
        ax.set_ylabel(r"$S_B$")
        ax.set_title(f"Faraday（C = {C:g}，S_C = {SF[0, 2]:.3f}）")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(np.cos(t_), np.sin(t_), color="lightgray")
        ax2.plot(SB[:, 1], SB[:, 2], "o-", ms=2, color=PALETTE[2], label="S(t)：繞 A 軸")
        ax2.plot([SB[0, 1]], [SB[0, 2]], "s", color=PALETTE[1], label="t = 0")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$S_B$")
        ax2.set_ylabel(r"$S_C$")
        ax2.set_title(f"雙折射（A − D = {A2 - D2:g}，S_A = {SB[0, 0]:.3f}）")
        ax2.legend(fontsize=7)


@demo("7.5E", "廣義 Lissajous：閉合條件與局域模拍", pages="pp. 644–649")
def lissajous_closure_beats(d, NH=2, NL=1, phi=75.0, theta=90.0, n_t=600, A_beat=3.0, B_beat=1.0):
    clo = SC.closure(NH, NL)
    d.value("ω0/Ω", str(clo["ratio"]))
    d.value("瓣數", clo["petals"])
    tab = {(nh, nl): (str(SC.closure(nh, nl)["ratio"]), SC.closure(nh, nl)["petals"]) for nh, nl in ((2, 1), (6, 1), (1, -6))}
    d.value("閉合表", tab)
    cn = SC.closure_numeric(NH, NL, phi, theta)
    for k, v in cn.items():
        d.value(k, v)
    nv = RT.axis_vec(phi, theta)
    w, w0 = NH - NL, (NH + NL) / 2
    Hm = w0 * np.eye(2) + w / 2 * sum(nv[i] * SC.SIG_C[i] for i in range(3))
    A_, D_, B_, C_ = Hm[0, 0].real, Hm[1, 1].real, Hm[1, 0].real, Hm[1, 0].imag
    psi0 = SC.spinor_euler(15.0, 90.0, 0.0)
    ts = np.linspace(0, 2 * math.pi / abs(NL), n_t)
    tr = d.value("軌跡x1,p1,x2,p2", SC.lissajous(A_, B_, C_, D_, psi0, ts))
    bt = SC.beat(A_beat, B_beat, 0.0, A_beat)
    for k in ("omega", "omega0", "half_beat_time"):
        d.value("拍 " + k, bt[k])
    tb = np.linspace(0, 2 * bt["half_beat_time"], 121)
    Hb = SC.osc_hamiltonian(A_beat, B_beat, 0.0, A_beat)
    pb = d.value("|ψ1|²,|ψ2|²", np.array([np.abs(SC.evolve(Hb, np.array([1, 0], complex), x)) ** 2 for x in tb]))
    ph = np.abs(SC.evolve(Hb, np.array([1, 0], complex), bt["half_beat_time"])) ** 2
    d.say("本徵頻率 ω_H、ω_L 可公約時軌跡閉合 (7.5.33)–(7.5.34)：ω_H/ω_L = N_H/N_L ⇒ ω0/Ω = (N_H + N_L)/(N_H − N_L)（Ω = |ω|/2）")
    d.say("(2,1)：ω0/Ω = 3、3 瓣；(6,1)：7/5、7 瓣；(1,−6)：−5/7、−5 瓣（反向）")
    d.say(f"數值：曲柄 (φ, θ) = ({phi:g}°, {theta:g}°)，積分到 Υ = 2π/|N_L| 回到原點（誤差 {cn['back']:.1e}）、Υ/2 不回（{cn['half']:.3f}）")
    d.say("拍頻 (7.5.31)–(7.5.32)：|ω| = √((A−D)² + 4B² + 4C²) = 兩本徵頻率之差")
    d.say(f"局域模拍 A = D = {A_beat:g}、B = {B_beat:g}：能量在兩個振子間來回，半拍 π/|ω| = {bt['half_beat_time']:.4f} 時全部轉移")
    d.say("書上筆誤：Fig. 7.5.10 圖說 (a) 的 N_L = 6 應 −6；p. 648 的「(5.8)」應 (7.5.34b)")
    d.check("ω0/Ω = (N_H+N_L)/(N_H−N_L) ＝ 由 H 算的 ω0/(|ω|/2)", float(clo["ratio"]), cn["omega0_over_Omega"])
    d.check_true("積分到 Υ = 2π/|N_L| 回到原點、Υ/2 不回", cn["back"] < 1e-8 and cn["half"] > 1e-3)
    d.check("解析 e^{−iHt}ψ0 ＝ solve_ivp（在 Υ）", cn["analytic"], 0.0, tol=1e-8)
    d.check("解析軌跡首尾相同（閉合）", tr[-1], tr[0], tol=1e-9)
    d.check("|ω| = √((A−D)² + 4B² + 4C²) ＝ 本徵值差", bt["omega"], bt["eig_diff"])
    d.check("局域模拍：半拍時能量全部轉到第二個振子", ph, [0.0, 1.0], tol=1e-12)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(tr[:, 0], tr[:, 2], color=PALETTE[0], lw=0.9)
        ax.plot([tr[0, 0]], [tr[0, 2]], "o", color=PALETTE[1])
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x_1$")
        ax.set_ylabel(r"$x_2$")
        ax.set_title(f"$(N_H, N_L)$ = ({NH}, {NL})：{clo['petals']} 瓣閉合軌跡")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(tb, pb[:, 0], color=PALETTE[0], label=r"$|\psi_1|^2$")
        ax2.plot(tb, pb[:, 1], color=PALETTE[1], label=r"$|\psi_2|^2$")
        ax2.axvline(bt["half_beat_time"], color="gray", ls="--", lw=0.8)
        ax2.set_xlabel("t")
        ax2.set_title(f"局域模拍（A = D = {A_beat:g}、B = {B_beat:g}）")
        ax2.legend(fontsize=8)


# ======================================================================== §7.5F
@demo("7.5F", "非諧振動的 RE 曲面：分岔與局域模", pages="pp. 649–654")
def anharmonic_local_modes(d, Omega=1.0, I=1.0, axs=(0.5, 1.0, 2.0, 3.0), j=5, ax_q=0.5, n_ax=21):
    fps = [SC.anharmonic_fixed_points(Omega, x, I) for x in axs]
    form = d.value("β*公式(度)", np.array([f["formula"] for f in fps]))
    numer = d.value("β*數值(度)", np.array([f["numeric"] for f in fps]))
    mask = np.array([x * I > Omega * 1.05 for x in axs])
    bs = np.linspace(0, 180, 721)
    Hb = {x: (I / 2) * Omega * np.cos(np.radians(bs)) + x * I * I / 4 * np.sin(np.radians(bs)) ** 2 for x in axs}
    grid = np.array([bs[np.argmax(Hb[x])] for x in axs])
    lv = d.value(f"j={j},a_x={ax_q}能階", SC.local_mode_levels(j, Omega, ax_q))
    pair, nxt = lv[0] - lv[1], lv[1] - lv[2]
    axg = d.value("a_x掃描", np.linspace(0, 1.0, n_ax))
    lvg = d.value("能階vs a_x", np.array([SC.local_mode_levels(j, Omega, x) for x in axg]))
    cb = Omega / (2 * ax_q * j)
    Ecl = d.value("古典RE極大", Omega * j * cb + ax_q * j * j * (1 - cb * cb) if cb < 1 else Omega * j)
    d.say("非諧二維振子 (7.5.35)–(7.5.39)：H = J0ω0 + (I/2)Ω cos β + a_x(I²/4)cos²α sin²β——準自旋球面上的 RE 曲面")
    d.say("書上筆誤：(7.5.39a) 的係數 a₂ 應 a_x；Fig. 7.5.11 圖說 (b) 的 C = 10 應 1.0")
    d.say("dH/dβ = 0 (7.5.40)：β = 0、π、arccos(Ω/(a_x I))；a_x I < Ω 只有極點，a_x I = Ω 分岔，之後長出兩個新極大 = 局域模")
    d.say(f"Ω = {Omega:g}、I = {I:g}：a_x = " + "、".join(f"{x:g} → β* = {f:.2f}°" for x, f in zip(axs, form)) + "（＝ 球面上數值求極大）")
    d.say(f"量子版 H = ΩJ_A + a_xJ_B²（j = {j}、a_x = {ax_q:g}）：最高兩個能階分裂 {pair:.1e}，遠小於下一個間隔 {nxt:.2f}——"
          f"局域模雙重態（兩個等價極大之間穿隧）；古典極大 {Ecl:.3f} ≈ {lv[0]:.3f}")
    d.check("極大的位置：公式 arccos(Ω/(a_x I)) ＝ scipy 在球面上求極大（a_x I > Ω）", numer[mask], form[mask], tol=1e-5)
    d.check_true("沿 α = 0 子午線的網格極大（0.25° 步）＝ 公式", float(np.max(np.abs(grid - form))) <= 0.25 + 1e-9)
    d.check_true("a_x I ≤ Ω 時極大在極點（β* = 0）", all(f == 0.0 for f, x in zip(form, axs) if x * I <= Omega))
    d.check_true("量子最高兩能階成對（分裂 < 10⁻³ × 下一間隔）", abs(pair) < 1e-3 * abs(nxt))
    d.check_true("最高雙重態 ≈ 古典 RE 極大（差 < 2%）", abs(lv[0] - Ecl) / abs(Ecl) < 0.02)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, x in enumerate(axs):
            ax.plot(bs, Hb[x], color=PALETTE[k], label=f"$a_x$ = {x:g}")
            ax.plot([form[k]], [np.interp(form[k], bs, Hb[x])], "o", color=PALETTE[k])
        ax.set_xlabel(r"$\beta$（度，$\alpha$ = 0）")
        ax.set_ylabel("H − J0ω0")
        ax.set_title("RE 曲面的子午線 (7.5.39)")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        for k in range(lvg.shape[1]):
            ax2.plot(axg, lvg[:, k], color=PALETTE[k % 2], lw=1)
        ax2.axvline(ax_q, color="gray", ls="--", lw=0.8)
        ax2.set_xlabel(r"$a_x$")
        ax2.set_ylabel("能階")
        ax2.set_title(f"量子版 j = {j}：頂端兩條合成雙重態")


# ======================================================================== §7.6A
@demo("7.6A", "H₂⁺ 的 LCAO：σ_g、σ_u 位能曲線", pages="pp. 654–662")
def h2plus_lcao(d, R=2.0, R_min=0.6, R_max=8.0, n_R=50):
    it = SC.h2p_integrals(R)
    q = SC.h2p_quadrature(R)
    for k in "SAB":
        d.value(k, it[k])
    V = d.value("V±(R)−ε1s", SC.h2p_V(R))
    Vg = SC.h2p_V_generalized(R)
    mc = SC.h2p_matrix_check(R)
    mn = SC.h2p_min()
    d.value("極小(R, V)", (mn["R"], mn["V"]))
    Rs = d.value("R網格", np.linspace(R_min, R_max, n_R))
    curves = d.value("V+,V−", np.array([SC.h2p_V(r) for r in Rs]))
    d.say("H₂⁺ 的 LCAO：兩個 1s 軌域 |a)、|b)；C2（反演）投影出 σ_g = (|a) + |b))/√(2(1+S))、σ_u = (|a) − |b))/√(2(1−S))")
    d.say("廣義本徵值 (7.6.10)–(7.6.14)：det|H − ES| = 0 ⇒ E± = (h ± s)/(1 ± S)；書上筆誤：(7.6.13) 的左因子印 [[1,S],[S,1]]，應 [[1,−S],[−S,1]]")
    d.say(f"積分 (7.6.21b)–(7.6.23)，R = {R:g}：S = {it['S']:.4f}、A = (a|1/r_b|a) = {it['A']:.4f}、B = (a|1/r_b|b) = {it['B']:.4f}"
          "（書上 (7.6.22) 的被積函數與 (7.6.23) 的號要更正）")
    d.say("位能 (7.6.24)：V± − ε_1s = (1/R)[(1+R)e^{−2R} ± (1 − 2R²/3)e^{−R}]/[1 ± (R²/3 + R + 1)e^{−R}]")
    d.say(f"V⁺ 極小 R = {mn['R']:.4f} a.u.、{mn['V']:.4f} a.u.（書 ≈ 2.5、−0.065；精確解 2.00、−0.1026）；V⁻ 處處排斥（反鍵）")
    d.check("閉式 S、A、B ＝ 球體座標的數值積分", [it[k] for k in "SAB"], [q[k] for k in "SAB"], tol=1e-8)
    d.check("V± (7.6.24) ＝ 廣義本徵值 det|H − ES| = 0", V, Vg, tol=1e-10)
    d.check_true("(7.6.13)：更正的 [[1,−S],[−S,1]] 給 S⁻¹H，照印的不對", mc["good"] and not mc["book"])
    d.check("極小：連續極小 ＝ 格點（R、V）", [mn["R"], mn["V"]], [mn["R_grid"], mn["V_grid"]], tol=1e-3)
    d.check_true("V⁻ > 0（σ_u 排斥）", bool(np.all(curves[:, 1] > 0)))

    @d.plot(size=(7, 4.2))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(Rs, curves[:, 0], color=PALETTE[0], label=r"$V^+$（$\sigma_g$，成鍵）")
        ax.plot(Rs, curves[:, 1], color=PALETTE[1], label=r"$V^-$（$\sigma_u$，反鍵）")
        ax.plot([mn["R"]], [mn["V"]], "o", color=PALETTE[0])
        ax.annotate(f"LCAO 極小 ({mn['R']:.3f}, {mn['V']:.4f})", (mn["R"], mn["V"]), xytext=(3.5, -0.1), arrowprops=dict(arrowstyle="->"), fontsize=8)
        ax.plot([2.0], [-0.1026], "k*", ms=9, label="精確解 (2.00, −0.1026)")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_ylim(-0.15, 0.4)
        ax.set_xlabel("R（a.u.）")
        ax.set_ylabel(r"$V - \varepsilon_{1s}$（a.u.）")
        ax.set_title("H₂⁺ 的位能曲線 (7.6.24)")
        ax.legend(fontsize=8)


@demo("7.6A", "H₂：Heitler–London、MO 與 CI", pages="pp. 662–674")
def h2_heitler_london_mo(d, R=1.4, R_min=0.8, R_max=5.0, n_R=40, n_s=21):
    g = SC.h2_integrals(R)
    gn = SC.h2_integrals_numeric(R)
    for k in "SABCDEFG":
        d.value(k, g[k])
    hl, hlb, mo, ci = SC.hl_min(), SC.hl_min(True), SC.mo_min(), SC.ci_min()
    for nm, v in (("HL極小", hl), ("HL照印R³/3", hlb), ("MO極小", mo), ("CI極小", ci)):
        d.value(nm, (v["R"], v["E"]))
    e_gen = d.value("4×4本徵值", SC.h2_generalized(R))
    e_vb = np.sort(np.linalg.eigvals(SC.vb_matrix(R)).real)
    e_mo = np.sort(np.linalg.eigvalsh(SC.mo_matrix(R)))
    lc = SC.limit_check(R)
    Rs = d.value("R網格", np.linspace(R_min, R_max, n_R))
    cur = d.value("HL¹Σg,HL³Σu,MO,CI", np.array([[SC.hl_energy(r), SC.hl_energy(r, triplet=True), SC.mo_matrix(r)[0, 0] + 1 / r + 1,
                                                   SC.h2_generalized(r)[0] + 1 / r + 1] for r in Rs]))
    ss = d.value("s", np.linspace(0, 1, n_s))
    f763 = d.value("Fig.7.6.3能階", np.array([[e for e, _ in SC.fig763_levels(s, R)] for s in ss]))
    d.say("H₂ 的四個兩電子組態 |aa)、|bb)、|ab)、|ba) (7.6.36)：七個積分 A…G (7.6.37)；C = 5/8、E = G（交換積分）")
    d.say("書上筆誤：(7.6.32a) 的 R³/3 應 R³/6（兩中心數值積分給的 D 與 R³/6 相同）")
    d.say(f"Heitler–London (7.6.30)–(7.6.31)：¹Σ_g 極小 R = {hl['R']:.4f}、{hl['E']:.4f} a.u.（書 1.6、−0.115；照印 R³/3 給 {hlb['R']:.4f}、{hlb['E']:.4f}）；³Σ_u 排斥")
    d.say(f"單一組態 MO (σ_g)²：R = {mo['R']:.4f}、{mo['E']:.4f}；兩個 ¹Σ_g 組態交互作用（1s 基底的完整 CI）：{ci['R']:.4f}、{ci['E']:.4f}——變分原理：CI 最低")
    d.say("三種 4×4（廣義本徵值、更正的 VB (7.6.40)、更正的 MO (7.6.47)）本徵值相同；書上 (7.6.40)、(7.6.47)、(7.6.48)–(7.6.49) 有幾個分母印錯")
    d.say("Fig. 7.6.3 的數值版：單電子積分乘 s、兩電子積分乘 1 − s，s 從 0（價鍵極限）到 1（分子軌域極限）")
    d.check("C、D、E、F 閉式 ＝ 兩中心多極展開的數值積分", [g[k] for k in "CDEF"], [gn[k] for k in "CDEF"], tol=1e-4)
    d.check("廣義本徵值 ＝ 更正的 VB (7.6.40)", e_gen, e_vb, tol=1e-9)
    d.check("廣義本徵值 ＝ 更正的 MO (7.6.47)", e_gen, e_mo, tol=1e-9)
    d.check("只留 C、G：MO、VB 都是 0 與 (1+S²)(C+G)/(1−S²)²（(7.6.48)–(7.6.49)）", [lc["mo"], lc["vb"]], [[0, lc["target"]], [0, lc["target"]]], tol=1e-9)
    d.check_true("變分原理：CI 極小 ≤ HL、MO", ci["E"] <= hl["E"] + 1e-12 and ci["E"] <= mo["E"] + 1e-12)

    @d.plot(size=(10.5, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        labs = [r"HL $^1\Sigma_g$", r"HL $^3\Sigma_u$", r"MO $(\sigma_g)^2$", "CI"]
        for k in range(4):
            ax.plot(Rs, cur[:, k], color=PALETTE[k], label=labs[k])
        for v, c in ((hl, PALETTE[0]), (mo, PALETTE[2]), (ci, PALETTE[3])):
            ax.plot([v["R"]], [v["E"]], "o", color=c)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_ylim(-0.2, 0.5)
        ax.set_xlabel("R（a.u.）")
        ax.set_ylabel(r"$E - 2\varepsilon_{1s}$（a.u.）")
        ax.set_title("H₂ 的位能曲線")
        ax.legend(fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        for k in range(4):
            ax2.plot(ss, f763[:, k], color=PALETTE[k + 4], lw=1.5)
        ax2.set_xlabel("s（0 = 價鍵極限，1 = 分子軌域極限）")
        ax2.set_ylabel("能量（a.u.）")
        ax2.set_title(f"Fig. 7.6.3 的數值版（R = {R:g}）")


# ======================================================================== §7.6B
@demo("7.6B", "怎麼「指向」軌域：混成、Hückel 與八面體配位", pages="pp. 674–682")
def hybrid_orbitals_huckel(d, two_phi=104.5):
    ang = d.value("sp,sp²,sp³鍵角", np.array([SC.hybrid_angle(n) for n in ("sp", "sp2", "sp3")]))
    hy, hyb = SC.xy2_hybrids(two_phi), SC.xy2_hybrids(two_phi, book_sign=True)
    cfg = SC.xy2_config(two_phi)
    d.value("組態(s, p)", (cfg[0], cfg[1]))
    tp = d.value("2φ(度)", np.linspace(90.0, 180.0, 91))
    c2 = np.cos(np.radians(tp))
    sexp, pexp = 2 / (1 - c2), (4 - 6 * c2) / (1 - c2)
    bz, bd = SC.benzene(), SC.butadiene()
    d.value("苯能階(單位S)", bz["levels"])
    d.value("丁二烯能階(單位S)", bd["levels"])
    d.value("共軛能(苯, 丁二烯)", (bz["gain"], bd["gain"]))
    oc = d.value("八面體配位", SC.octa_sigma())
    lg = SC.ligand_states()
    d.value("(7.6.65)係數", lg["computed"])
    py = SC.py_check()
    d.say("(7.6.51)：p_x = (−Y¹₁ + Y¹₋₁)r√(4π/3)/√2 = x、p_y = i(Y¹₁ + Y¹₋₁)r√(4π/3)/√2 = y；書上筆誤：p_y 的 Y¹₋₁ 前印 −（給 −ix）")
    d.say("等價混成 sp^n：s 成分 λ² = 1/(n+1)，鍵角 cos θ = −λ²/(1 − λ²) = −1/n：sp 180°、sp² 120°、sp³ 109.47°")
    d.say(f"XY₂ (7.6.54)–(7.6.61)：鍵角 2φ = {two_phi:g}° ⇒ 組態 s^{cfg[0]:.2f}p^{cfg[1]:.2f}（90°：s²p⁴、180°：s¹p⁵）；書上筆誤：(7.6.56) 的 a' 應取 +√2λ")
    d.say("Hückel 苯（C6 環）：ε = H − 2S cos(2πk/6) → H−2S、H−S(2)、H+S(2)、H+2S；六個 π 電子 6H − 8S，比三個局域雙鍵多 2S（書印 H − 8S）")
    d.say(f"丁二烯（4 原子鏈）：H ∓ 1.6180S、H ∓ 0.6180S；共軛能 (2√5 − 4)S = {bd['gain']:.4f}S（書印 0.047S）")
    aprime = oc["A'"]
    d.say(f"八面體 σ 配位 (7.6.62)–(7.6.65)：0₄↑O = {oc['0_4']}、A'↑O_h = {aprime}；π 配位 E↑O_h = {oc['E']}")
    d.say("書上筆誤：Fig. 7.6.7 的 [TiF₆]³⁺ 應 3−；p. 681 最後一行的 |T1,y⟩ = |p⁰⟩ 應 |T1,z⟩")
    d.check("sp^n 鍵角 = arccos(−1/n)", ang, np.degrees(np.arccos([-1.0, -0.5, -1 / 3])))
    d.check("sp³ 鍵角 ＝ (7.6.53) 的 p 部分向量夾角", SC.sp3_vectors_angle(), ang[2])
    d.check_true("XY₂ 混成（a' = +√2λ）正交歸一；照印 −√2λ 不正交", np.allclose(hy["overlap"], np.eye(3)) and not np.allclose(hyb["overlap"], np.eye(3)))
    d.check("組態指數：係數平方加總 ＝ (7.6.61) 公式", [cfg[0], cfg[1]], [cfg[2], cfg[3]])
    d.check("Hückel 苯：環的對角化 ＝ H − 2S cos(2πk/6)", bz["levels"], bz["formula"])
    d.check("苯 6H − 8S、共軛 2S", [bz["total_S"], bz["gain"]], [-8.0, 2.0])
    d.check("丁二烯：鏈的對角化 ＝ −2cos(kπ/5)，共軛能 = 2√5 − 4", list(bd["levels"]) + [bd["gain"]], list(bd["formula"]) + [2 * math.sqrt(5) - 4])
    d.check_true("配位基對稱組合：O 投影算子 ＝ (7.6.65)，6×6 正交", lg["orthogonal"] and lg["projectors"] and lg["same"])
    d.check("(7.6.51) 更正的 p_y = y", py["py"], py["y"])

    @d.plot(size=(10.5, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(tp, sexp, color=PALETTE[0], label="s 的佔據")
        ax.plot(tp, pexp, color=PALETTE[1], label="p 的佔據")
        ax.axvline(two_phi, color="gray", ls="--", lw=0.8)
        ax.text(two_phi + 1, 3.0, f"H$_2$O {two_phi:g}°：s$^{{{cfg[0]:.2f}}}$p$^{{{cfg[1]:.2f}}}$", fontsize=8)
        ax.set_xlabel(r"鍵角 $2\phi$（度）")
        ax.set_ylabel("電子數")
        ax.set_title("XY₂ 的組態 (7.6.61)")
        ax.legend(fontsize=8)
        ax2 = fig.add_subplot(1, 2, 2)
        for x0, lv, nm in ((0.0, bz["levels"], "苯"), (2.2, bd["levels"], "丁二烯")):
            vals, cnts = np.unique(np.round(lv, 6), return_counts=True)
            for v, c in zip(vals, cnts):
                for i in range(c):
                    _lev(ax2, x0 + (i - (c - 1) / 2) * 0.7, v, PALETTE[0] if v < 0 else PALETTE[1], w=0.55)
                ax2.text(x0 + 0.35 * c + 0.1, v, f"{v:+.3f}", va="center", fontsize=7)
            ax2.text(x0, 2.5, nm, ha="center")
        ax2.set_xlim(-1.0, 3.6)
        ax2.set_ylim(-2.4, 2.8)
        ax2.set_xticks([])
        ax2.set_ylabel("(E − H)/S")
        ax2.set_title("Hückel π 能階（藍＝成鍵）")
