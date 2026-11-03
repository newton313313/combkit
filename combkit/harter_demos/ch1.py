# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch1.py 複製；請改 harter_sym 那份再同步。
"""
ch1.py —— 第 1 章 A Review of Matrix Algebra and Quantum Mechanics 的演示（28 個）

（相對路徑以 C:\\mypython\\manim\\projects\\harter_sym\\ 為基準：數學模組 codes\\utils\\sym_mat.py（SM），
  式子與筆誤 ref\\md\\ch01_formulas.md，場景卡 notes\\plan_ch01.md §6。ħ = 1；本系列把書上的 P₂（ε = 5）寫成 P₅。）

analyzer_transformation_matrix —— §1.1A —— 分析器的轉換矩陣 U(θ)、通過率 cos²(θ/2) 表、Axioms 1–3
axiom4_interference —— §1.1A —— Axiom 4：0°→90°→180° 四種情形、振幅相加的干涉項 −1/2、習題 1.1.1
unitarity_and_zeno —— §1.1A —— 公理 ⇒ T†T = 1、U(a)U(b) = U(a+b)、擋板不是么正、習題 1.1.2 逐步轉動 cos^{2n}(π/4n)
ket_in_rotated_basis —— §1.1B —— ket 是行、bra 是列：|1⟩ 在 60° 基底 = (√3/2, −i/2)、內積、(1.1.12a) 完備、轉 360° 變號
schrodinger_two_state_beat —— §1.1B —— (1.1.17) 兩態 H = [[3,1],[1,3]]：P₁ = cos²t（閉式 ＝ solve_ivp ＝ expm ＝ 投影算符）
elementary_operators —— §1.1C(a) —— e_ij = |i⟩⟨j| 的作用與乘法表、H = ΣH_ij e_ij、外積 |1⟩⟨1|、(1.1.19c) 筆誤
change_of_basis_invariants —— §1.1C(b) —— H' = THT†：σz → cosθ σz − sinθ σy；本徵值、跡、行列式不變
secular_equation_2x2 —— §1.2A —— M = [[4,1],[3,2]]：ε² − 6ε + 5 = 0、ε = 1、5；非零解 ⇔ M − ε1 的最小奇異值 = 0
secular_coefficients_three_ways —— §1.2A —— 習題 1.2.3：係數的三種算法（−49、504、−1296）與換基底不變
hamilton_cayley_projectors —— §1.2B(a) —— 𝔭₁、𝔭₅、(1.2.11)、P₁ = ¼[[1,−1],[−3,3]]、P₅ = ¼[[3,1],[3,1]]（對 numpy 左右本徵向量）
biorthogonal_eigenvectors —— §1.2B(a) —— Fig. 1.2.1：bra／ket 方向角 −45°、−71.57°、18.43°、45°；單位圓 → 橢圓；反覆作用趨向 45°
degenerate_minimal_equation —— §1.2B(a) —— 重根：(1.2.16) 的最小方程 ε² − 1、P± = (1 ± H)/2；Jordan 塊的冪零 N（附錄 C）
projector_completeness_lagrange —— §1.2B(b) —— (1.2.17)–(1.2.19)、p. 24 筆誤、Lagrange 基底 Σℓ_j = 1、v = P₁v + P₅v
spectral_power_m50 —— §1.2B(c) —— (1.2.21) M = P₁ + 5P₅、(1.2.22) M⁵⁰ = P₁ + 5⁵⁰P₅（35 位整數）
matrix_functions_sqrt_exp —— §1.2B(c) —— f(M) = Σf(ε)P：四個平方根 ±P₁ ± √5P₅（對 sqrtm）、e^{0.1M}（對 expm）
commuting_joint_projectors —— §1.2B(d) —— N = [[5,−1],[−3,7]] = 8P₁ + 4P₅；習題 1.2.6 的聯合投影 (1,4)、(3,1)、(3,4)
adjugate_eigenvectors —— §1.2B(e) —— (1.2.7) adj(M − ε)(M − ε) = S(ε)1；adj 給 4P₁、−4P₅；3×3 例子；(B.9) 反矩陣與 p. 48 筆誤
scattering_matrix_flux —— §1.3A —— S = (1/5)[[3,4i],[4i,3]]：流量守恆、反射 0.36／穿透 0.64、本徵相位 ±53.13°
density_matrix_purity —— §1.3B —— 純態 tr ρ² = 1、量了走哪條 5/8、½·1 → ½；Bloch 向量與純度曲線
coupled_oscillator_modes —— §1.4A —— 𝓕、m、a = m⁻¹𝓕（p. 32 筆誤）、ω² = 1、3、模態 (1,±1)、𝓕 = V 的 Hessian
unequal_mass_generalized —— §1.4A —— m₂ = 2m₁：a 不對稱、ω² = (3 ∓ √3)/2、EᵀmE = 1、簡正模解 ＝ solve_ivp
beat_energy_exchange —— §1.4B —— k₁₂ = ¼：t = 13.98 能量到 m₂、週期 27.96；H = ½Σ(p² + ω²q²) 守恆
spring_hessian_rule —— §1.4B —— Fig. 1.4.2：⟨i|F|j⟩ = Σk c_i c_j ＝ 位能的 Hessian（一維鏈與平面上三根彈簧）
delta_sequence_integrals —— §1.5A —— δ_σ 高斯序列：∫δ_σ cos = e^{−σ²/2} = 0.6065、0.8825、0.9950；篩選性質 (1.5.3b)
fourier_completeness —— §1.5B —— Fourier 矩陣么正（正交 + 完備）、F†D₁F 對角 = i sin(kh)/h、Dirichlet 核 → δ
adjoint_differential_operator —— §1.5C —— (1.5.12) M†f = (μ*f)'' − (ν*f)' + λ*f、D₁ 反對稱、(1.5.10) 的符號筆誤
resolvent_partial_fractions —— §1.5D —— Q_λ = adj/S = P₁/(λ−1) + P₅/(λ−5)、Q₃ = −¼[[1,1],[3,−1]]、(1.5.13) 幾何級數
contour_integral_projectors —— §1.5D —— (1/2πi)∮ 繞 1、5 → P₁、P₅、兩個都繞 → 1、乘 λ → M；(1.5.20) 筆誤；Jordan 的 N = e₁₂
"""
import math

import numpy as np
import sympy as sp
from scipy import integrate, linalg

from .core import PALETTE, demo, load

SM = load("sym_mat")

SECTIONS = [
    ("1.1A", "Transformation Matrix"),
    ("1.1B", "Row and Column Matrices: State Vectors"),
    ("1.1C(a)", "Elementary Operators"),
    ("1.1C(b)", "Change of Basis"),
    ("1.2A", "The Secular Equation"),
    ("1.2B(a)", "Eigenvector Projectors"),
    ("1.2B(b)", "Completeness and Orthogonality of Projectors"),
    ("1.2B(c)", "Spectral Decomposition"),
    ("1.2B(d)", "Simultaneous Diagonalization of Commuting Matrices"),
    ("1.2B(e)", "Eigenvectors from Adjuncts"),
    ("1.3A", "Scattering Matrix"),
    ("1.3B", "Density Matrix"),
    ("1.4A", "Force, Mass, and Acceleration Matrices"),
    ("1.4B", "Potential Energy and Hamiltonian Functions"),
    ("1.5A", "Functional Scalar Products"),
    ("1.5B", "Orthonormality and Completeness"),
    ("1.5C", "Differential Operators and Conjugates"),
    ("1.5D", "Resolvents"),
]

KET_C, BRA_C, P1_C, P5_C = "#17becf", "#ff7f0e", "#1f77b4", "#d4a017"
MB = ((4, 1), (3, 2))                                   # 書上的 2×2 例子（SM.MB）
NB = ((5, -1), (-3, 7))                                 # 與 MB 對易（SM.NB）
DEG4 = ((0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0))
JORDAN = ((2, 1, 0), (0, 2, 0), (0, 0, 3))
P122 = ((11, 7, -9), (7, 11, -9), (-9, -9, 27))         # 習題 1.2.2
P126_M = ((2, 1, 0), (1, 2, 0), (0, 0, 3))              # 習題 1.2.6
P126_N = ((3, -1, -1), (-1, 3, -1), (-1, -1, 3))
EPS = sp.Symbol("epsilon")
LAM = SM.LAM


# ---------------------------------------------------------------- 小工具
def _S(M):
    """tuple／list／sympy → sympy 矩陣（浮點用 nsimplify 化成精確數）。"""
    if isinstance(M, sp.MatrixBase):
        return sp.Matrix(M)
    return sp.Matrix([[sp.nsimplify(x) for x in row] for row in M])


def _N(M):
    """sympy／list → numpy complex 陣列。"""
    if isinstance(M, sp.MatrixBase):
        return np.asarray(SM.to_np(M), dtype=complex)
    return np.asarray(M, dtype=complex)


def _R(M):
    return _N(M).real


def _hs(mats):
    """幾個 sympy 矩陣橫排成一個（一次精確比對）。"""
    return sp.Matrix.hstack(*[sp.Matrix(m) for m in mats])


def _is(Ms, ref):
    return Ms.shape == _S(ref).shape and Ms == _S(ref)


def _cfmt(z, nd=3):
    z = complex(z)
    re, im = round(z.real, nd) + 0.0, round(z.imag, nd) + 0.0
    if abs(im) < 10 ** -nd:
        return f"{re:g}"
    if abs(re) < 10 ** -nd:
        return f"{im:g}i"
    return f"{re:g}{im:+g}i"


def _mat_ax(ax, A, title="", nd=3):
    """把矩陣畫成格子，每格寫上數字（實數用紅藍，複數用模長的紫色）。"""
    A = _N(A)
    n, m = A.shape
    real = np.allclose(A.imag, 0)
    show = A.real if real else np.abs(A)
    vmax = float(np.abs(show).max()) or 1.0
    if real:
        ax.imshow(show, cmap="RdBu_r", vmin=-1.7 * vmax, vmax=1.7 * vmax)
    else:
        ax.imshow(show, cmap="Purples", vmin=0, vmax=2.2 * vmax)
    fs = 10 if n <= 2 else (8 if n <= 3 else 7)
    for i in range(n):
        for j in range(m):
            ax.text(j, i, _cfmt(A[i, j], nd), ha="center", va="center", fontsize=fs)
    ax.set_xticks(range(m))
    ax.set_xticklabels([str(j + 1) for j in range(m)])
    ax.set_yticks(range(n))
    ax.set_yticklabels([str(i + 1) for i in range(n)])
    ax.tick_params(length=0)
    ax.grid(False)
    ax.set_title(title, fontsize=10)


def _arrow(ax, v, color, label=None, lw=2.0, origin=(0.0, 0.0), scale=1.13, fs=10):
    x0, y0 = origin
    ax.annotate("", xy=(x0 + v[0], y0 + v[1]), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0))
    if label:
        ax.text(x0 + v[0] * scale, y0 + v[1] * scale, label, color=color, ha="center", va="center", fontsize=fs)


def _modal(F, m, x0, v0, t):
    """簡正模解 (1.4.19)：q = Eᵀm x、p = Eᵀm v，每個模態以 ω_j 振盪。回傳 (x, v, ω, E, q, p)。"""
    F, m = np.asarray(F, float), np.asarray(m, float)
    w2, E = linalg.eigh(F, m)
    w = np.sqrt(w2)
    q0, p0 = E.T @ m @ np.asarray(x0, float), E.T @ m @ np.asarray(v0, float)
    t = np.atleast_1d(t)
    c, s = np.cos(np.outer(w, t)), np.sin(np.outer(w, t))
    q = q0[:, None] * c + (p0 / w)[:, None] * s
    p = -(q0 * w)[:, None] * s + p0[:, None] * c
    return E @ q, E @ p, w, E, q, p


def _ivp(F, m, x0, v0, t):
    """直接數值積分 χ̈ = −m⁻¹𝓕χ（solve_ivp）。"""
    a = np.linalg.solve(np.asarray(m, float), np.asarray(F, float))
    n = a.shape[0]
    sol = integrate.solve_ivp(lambda _t, y: np.concatenate([y[n:], -a @ y[:n]]), (t[0], t[-1]),
                              np.concatenate([np.asarray(x0, float), np.asarray(v0, float)]),
                              t_eval=t, rtol=1e-10, atol=1e-12)
    return sol.y[:n], sol.y[n:]


# ================================================================ §1.1A
@demo("1.1A", "分析器的轉換矩陣與通過率", pages="pp. 1–4")
def analyzer_transformation_matrix(d, theta=60, angles=(0, 30, 60, 90, 120, 150, 180)):
    Te = SM.U(theta)
    T = d.value("T(θ)", _N(Te))
    d.value("T(θ) 精確", Te)
    p1 = float(SM.pass_fraction(theta))
    d.value("|⟨1'|1⟩|²", p1)
    d.value("|⟨2'|1⟩|²", 1 - p1)
    table = np.array([float(SM.pass_fraction(a)) for a in angles])
    d.value("通過率角度（度）", np.array(angles, float))
    d.value("通過率表", table)
    th = d.value("曲線 θ（度）", np.linspace(0, 360, 121))
    d.value("曲線 cos²(θ/2)", np.cos(np.radians(th) / 2) ** 2)
    d.say(f"(1.1.2) 轉換矩陣的元素是振幅 ⟨i'|j⟩；(1.1.3) 分析器轉 θ = {theta}°：T = [[cos θ/2, −i sin θ/2], [−i sin θ/2, cos θ/2]]。")
    d.say(f"Axiom 1：機率 = |振幅|²：|⟨1'|1⟩|² = cos²(θ/2) = {p1:.4f}、|⟨2'|1⟩|² = sin²(θ/2) = {1 - p1:.4f}。")
    d.say("Axiom 2：⟨i'|j⟩* = ⟨j|i'⟩ ⇒ 反方向的轉換矩陣是轉置共軛：T(0←θ) = T(θ←0)†。")
    d.say("Axiom 3、(1.1.4)：已經在 |1'⟩ 的束再進同一個分析器：100% 走 1'、0% 走 2'（自己到自己的 T = 1）。")
    d.say("通過率表 " + "、".join(f"{a}°" for a in angles) + " → " + "、".join(f"{p:.4f}" for p in table) + "。")
    d.check("|T₁₁|² ＝ 模組的 cos²(θ/2)", abs(T[0, 0]) ** 2, p1)
    d.check("密度矩陣串 ρ → TρT†（analyzer_chain_num）給同樣的 (p1, p2)",
            SM.analyzer_chain_num([(float(theta), "count")], start=(0.0, 1)), (p1, 1 - p1))
    d.check("Axiom 2：T(0←θ) = T(θ←0)†", _N(SM.T(0, theta)), _N(SM.T(theta, 0)).conj().T)
    d.check("Axiom 3：同角度再分析 = (1, 0)", tuple(float(x) for x in SM.analyzer_chain([(theta, "count")], start=(theta, 1))), (1.0, 0.0))
    if tuple(angles) == tuple(SM.PASS_ANGLES):
        d.check("書上的通過率表（4 位小數）", np.round(table, 4), [1.0, 0.9330, 0.75, 0.5, 0.25, 0.0670, 0.0])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [2, 1]})
        r = np.radians(th)
        ax1.plot(th, np.cos(r / 2) ** 2, color=PALETTE[0], label=r"$|\langle 1'|1\rangle|^2=\cos^2(\theta/2)$")
        ax1.plot(th, np.sin(r / 2) ** 2, color=PALETTE[1], label=r"$|\langle 2'|1\rangle|^2=\sin^2(\theta/2)$")
        ax1.plot(angles, table, "ko", ms=4, label="通過率表")
        ax1.axvline(theta, color="gray", ls=":")
        ax1.set_xticks(range(0, 361, 60))
        ax1.set_xlabel("分析器角度 θ（度）")
        ax1.set_ylabel("機率")
        ax1.legend(loc="center right")
        ax2.bar(["1'", "2'"], [p1, 1 - p1], color=[PALETTE[0], PALETTE[1]])
        for k, p in enumerate([p1, 1 - p1]):
            ax2.text(k, p + 0.03, f"{p:.4f}", ha="center")
        ax2.set_ylim(0, 1.15)
        ax2.set_title(f"θ = {theta}° 的兩個出口")
        ax2.set_ylabel("機率")


@demo("1.1A", "Axiom 4：振幅相加與干涉", pages="pp. 5–8, 55")
def axiom4_interference(d, theta_mid=90, theta_out=180, theta_p111=60):
    cases = {
        "直接": [(theta_out, "count")],
        "相干合併": [(theta_mid, "coherent"), (theta_out, "count")],
        "量走哪條": [(theta_mid, "which"), (theta_out, "count")],
        "擋下束": [(theta_mid, 1), (theta_out, "count")],
    }
    exact = {k: tuple(SM.analyzer_chain(st, start=(0, 1))) for k, st in cases.items()}
    num = {k: SM.analyzer_chain_num([(float(a), m) for a, m in st], start=(0.0, 1)) for k, st in cases.items()}
    d.value("四種情形 (p1, p2)", exact)
    T_mid = SM.U_num(0.0 - theta_mid)                    # T(mid←0) = U(0 − mid)
    T_out = SM.U_num(float(theta_mid - theta_out))       # T(out←mid) = U(mid − out)
    amps = d.value("兩條路的振幅 ⟨1''|j⟩⟨j|1⟩", np.array([T_out[0, j] * T_mid[j, 0] for j in range(2)]))
    coh, inc = SM.axiom4(0, theta_mid, theta_out)
    d.value("相干 |Σ振幅|²", coh)
    d.value("不相干 Σ|振幅|²", inc)
    d.value("干涉項", sp.nsimplify(coh - inc))
    p111 = SM.problem_111(theta_p111)
    d.value("習題 1.1.1（無 stopper, 有 stopper）", p111)
    d.say(f"0° 的 |1⟩ → {theta_mid}° 分析器 → {theta_out}° 分析器；表列 {theta_out}° 兩個出口的機率 (p1, p2)。")
    d.say("直接：" + str(exact["直接"]) + "；分開再相干合併：" + str(exact["相干合併"]) + "——合併後像沒分開過。")
    d.say("量了走哪條（機率相加）：" + str(exact["量走哪條"]) + "；擋掉中間的下束：" + str(exact["擋下束"]) + "。")
    d.say(f"Axiom 4：⟨1''|1⟩ = Σ_j ⟨1''|j⟩⟨j|1⟩ = {_cfmt(amps[0], 4)} + ({_cfmt(amps[1], 4)}) = {_cfmt(amps.sum(), 4)}；干涉項 = 相干 − 不相干 = {sp.nsimplify(coh - inc)}。")
    d.say("(1.1.6b)：串聯的分析器 = 轉換矩陣相乘，T(out←0) = T(out←mid)T(mid←0)。")
    q = [float(x) for x in p111["1'"]]
    d.say(f"習題 1.1.1（θ = {theta_p111}°）：入射 |1'⟩ 的計數 cos²(θ/2) = {q[0]:.4f}、擋 2'' 後 (1 + sin θ)/4 = {q[1]:.4f}。")
    for k in cases:
        d.check(f"{k}：精確 ＝ 浮點密度矩陣", tuple(float(x) for x in exact[k]), num[k])
    d.check("|Σ振幅|² ＝ axiom4 相干值", abs(amps.sum()) ** 2, float(coh))
    d.check("Σ|振幅|² ＝ 量走哪條的 p1", float(np.sum(np.abs(amps) ** 2)), float(exact["量走哪條"][0]))
    d.check("(1.1.6b) T(out←mid)T(mid←0) = T(out←0)", T_out @ T_mid, SM.U_num(0.0 - theta_out))
    closed = SM.problem_111_closed(theta_p111)
    d.check("習題 1.1.1：模擬 ＝ 閉式", np.array([[float(x) for x in p111[k]] for k in closed]), np.array([closed[k] for k in closed]))
    if (theta_mid, theta_out) == (90, 180):
        d.check("與模組 series_table 相同", [exact[k] for k in cases], [SM.series_table()[k] for k in ("direct", "coherent", "which", "stop2")])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        names = list(cases)
        x = np.arange(len(names))
        p = np.array([[float(v) for v in exact[k]] for k in names])
        ax1.bar(x - 0.18, p[:, 0], 0.36, color=PALETTE[0], label="出口 1''")
        ax1.bar(x + 0.18, p[:, 1], 0.36, color=PALETTE[1], label="出口 2''")
        ax1.set_xticks(x)
        ax1.set_xticklabels(names)
        ax1.set_ylim(0, 1.15)
        ax1.set_ylabel("機率")
        ax1.set_title(f"0° → {theta_mid}° → {theta_out}°")
        ax1.legend()
        th = np.linspace(0, 360, 121)
        r = np.radians(th)
        ax2.plot(th, np.cos(r / 2) ** 2, color=PALETTE[0], label="無 stopper：" + r"$\cos^2(\theta/2)$")
        ax2.plot(th, (1 + np.sin(r)) / 4, color=PALETTE[3], label="擋 2''：" + r"$(1+\sin\theta)/4$")
        ax2.axvline(theta_p111, color="gray", ls=":")
        ax2.set_xticks(range(0, 361, 60))
        ax2.set_xlabel("入射態 |1'⟩ 的角度 θ（度）")
        ax2.set_ylabel("計數器 1 的比例")
        ax2.set_title("習題 1.1.1")
        ax2.legend(loc="upper center")


@demo("1.1A", "公理推出么正；逐步轉動（習題 1.1.2）", pages="pp. 8–9, 55")
def unitarity_and_zeno(d, theta=60, a=30, b=60, n_list=(1, 2, 3, 4, 10)):
    Te = SM.U(theta)
    TdT = d.value("T†T", sp.simplify(SM.dag(Te) * Te))
    d.value("T†", SM.dag(Te))
    Tr = SM.T_real(theta)
    d.value("T_real(θ)", Tr)
    zeno = d.value("逐步轉動的通過率", np.array([float(SM.zeno(n)) for n in n_list]))
    chain = np.array([SM.zeno_chain(n) for n in n_list])
    closed = np.array([math.cos(math.pi / (4 * n)) ** (2 * n) for n in n_list])
    d.value("n", np.array(n_list))
    d.say("(1.1.5a) 每個入射態的機率總和 = 1 ⇒ (1.1.8) Σ_i' ⟨k|i'⟩⟨i'|j⟩ = δ_kj ⇒ T†T = 1 = TT†（么正）。")
    d.say(f"θ = {theta}°：T†T 的 (1,1) 元 = cos² + sin² = 1、(1,2) 元兩項互相抵消 = 0。")
    d.say(f"(1.1.6b) 串聯 = 相乘：U({a}°)U({b}°) = U({a + b}°)（角度相加）。")
    d.say("(1.1.10) 實的特例是正交矩陣（TᵀT = 1）：向量轉了、長度不變——機率守恆就是長度守恆。")
    d.say("擋板 e₁₁ = [[1,0],[0,0]]：e₁₁² = e₁₁ 但 e₁₁†e₁₁ ≠ 1，機率流失（不是么正）。")
    d.say("習題 1.1.2：n 個分析器逐步轉到 90°、每個只留通道 1：cos^{2n}(π/4n) = " + "、".join(f"{z:.4f}" for z in zeno) + " → 1。")
    d.check("(1.1.8c) T†T = 1（sympy 精確）", TdT, sp.eye(2))
    d.check("(1.1.6b) U(a)U(b) = U(a+b)（精確）", sp.simplify(SM.U(a) * SM.U(b) - SM.U(a + b)), sp.zeros(2))
    d.check("(1.1.10) T_realᵀT_real = 1", sp.simplify(Tr.T * Tr), sp.eye(2))
    d.check("實的特例通過率相同", float(sp.Abs(Tr[0, 0]) ** 2), float(SM.pass_fraction(theta)))
    d.check_true("e₁₁ 不是么正", not SM.is_unitary(SM.E11))
    d.check("逐步轉動：閉式 ＝ 分析器串（密度矩陣）", zeno, chain)
    d.check("閉式 cos^{2n}(π/4n) 直接算", zeno, closed)
    if tuple(n_list) == (1, 2, 3, 4, 10):
        d.check("場景卡的數（4 位小數）", np.round(zeno, 4), [0.5, 0.7286, 0.8122, 0.8562, 0.9401])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        pos = np.arange(len(n_list))
        ax1.bar(pos, zeno, color=PALETTE[2], width=0.6, label="n 個分析器（每個只留通道 1）")
        ax1.plot(pos, chain, "k_", ms=18, mew=2, label="分析器串（密度矩陣）")
        for x_, z in zip(pos, zeno):
            ax1.text(x_, z + 0.03, f"{z:.4f}", ha="center", fontsize=8)
        ax1.set_xticks(pos)
        ax1.set_xticklabels([str(n) for n in n_list])
        ax1.set_xlabel("分析器個數 n")
        ax1.set_ylabel("最後走 right 的比例")
        ax1.set_ylim(0, 1.3)
        ax1.legend(loc="upper left", fontsize=7)
        ax1.set_title("習題 1.1.2：步子越小損失越少")
        t = np.linspace(0, 2 * np.pi, 100)
        circ = np.vstack([np.cos(t), np.sin(t)])
        R = _R(Tr)
        E = np.array([[1.0, 0], [0, 0]])
        ax2.plot(*circ, color="lightgray", lw=3, label="單位圓（入射）")
        ax2.plot(*(R @ circ), color=PALETTE[0], ls="--", label=r"$T_{real}$ 作用後：仍是單位圓")
        ax2.plot(*(E @ circ), color=PALETTE[1], lw=3, label=r"$e_{11}$ 作用後：壓成線段")
        v = np.array([0.6, 0.8])
        _arrow(ax2, v, "k", "v")
        _arrow(ax2, R @ v, PALETTE[0], "Tv")
        _arrow(ax2, E @ v, PALETTE[1], None)
        ax2.text((E @ v)[0], -0.22, r"$e_{11}v$", color=PALETTE[1], ha="center", va="top")
        ax2.set_aspect("equal")
        ax2.set_xlim(-1.4, 3.6)
        ax2.set_ylim(-1.3, 1.3)
        ax2.legend(loc="center right", fontsize=7, framealpha=1)
        ax2.set_title("么正 = 長度不變")


# ================================================================ §1.1B
@demo("1.1B", "狀態向量：ket 是行、bra 是列", pages="pp. 9–11")
def ket_in_rotated_basis(d, theta=60):
    k1, k2 = SM.ket_primed(theta, 1), SM.ket_primed(theta, 2)
    b1 = SM.dag(k1)
    d.value("|1⟩ 在 θ 基底（行）", k1)
    d.value("|2⟩ 在 θ 基底（行）", k2)
    d.value("⟨1| 在 θ 基底（列）", b1)
    n11 = d.value("⟨1|1⟩", sp.simplify((b1 * k1)[0]))
    n12 = d.value("⟨1|2⟩", sp.simplify((b1 * k2)[0]))
    back = _N(SM.dag(SM.U(theta))) @ _N(k1).ravel()
    th = d.value("曲線 θ（度）", np.linspace(0, 720, 181))
    d.value("曲線 ⟨1'|1⟩ = cos(θ/2)", np.cos(np.radians(th) / 2))
    d.value("曲線 Im⟨2'|1⟩ = −sin(θ/2)", -np.sin(np.radians(th) / 2))
    d.say("(1.1.11) ket |j⟩ ↔ n×1 行（分量 ⟨i'|j⟩），bra ⟨j| ↔ 1×n 列；(1.1.15) ⟨j| = |j⟩†。")
    d.say(f"(1.1.13) θ = {theta}°：|1⟩ ↔ ({_cfmt(_N(k1)[0, 0], 4)}, {_cfmt(_N(k1)[1, 0], 4)})ᵀ；在自己的基底是 (1, 0)ᵀ——抽象向量只有一個，表示跟著基底變。")
    d.say("(1.1.14) 內積在任一基底算：⟨1|1⟩ = 3/4 + 1/4 = " + str(n11) + "、⟨1|2⟩ = " + str(n12) + "（Axiom 3）。")
    d.say("(1.1.12a) |1⟩ = Σ_i' |i'⟩⟨i'|1⟩：用 T† 換回原基底就得 (1, 0)。")
    d.say("書上筆誤：p. 9 §1.1B 標題的 Row (n×1)、Column (1×n) 應為 Row (1×n)、Column (n×1)。")
    d.say("θ 轉 360° 時分量變號、轉 720° 才回原樣（自旋 ½ 的轉換矩陣用 θ/2）。")
    d.check_true("ket 是 2×1 行、bra 是 1×2 列", k1.shape == (2, 1) and b1.shape == (1, 2))
    d.check("(1.1.13) 模組 ＝ (cos θ/2, −i sin θ/2)", _N(k1).ravel(),
            [math.cos(math.radians(theta) / 2), -1j * math.sin(math.radians(theta) / 2)])
    d.check("(1.1.14) ⟨i|j⟩ = δ_ij（θ 基底裡算）", (n11, n12), (1, 0))
    d.check("(1.1.12a) T†·(θ 基底分量) = (1, 0)", back, [1, 0])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [2, 1]})
        r = np.radians(th)
        ax1.plot(th, np.cos(r / 2), color=KET_C, label=r"$\langle 1'|1\rangle=\cos(\theta/2)$")
        ax1.plot(th, -np.sin(r / 2), color=BRA_C, label=r"$\mathrm{Im}\,\langle 2'|1\rangle=-\sin(\theta/2)$")
        ax1.axvline(theta, color="gray", ls=":")
        ax1.axvline(360, color="k", lw=0.8)
        ax1.text(365, 0.75, "360°：變號", fontsize=8)
        ax1.set_xticks(range(0, 721, 120))
        ax1.set_xlabel("基底轉的角度 θ（度）")
        ax1.set_ylabel("分量")
        ax1.legend(loc="lower left")
        z = _N(k1).ravel()
        t = np.linspace(0, 2 * np.pi, 100)
        ax2.plot(np.cos(t), np.sin(t), color="lightgray")
        _arrow(ax2, (z[0].real, z[0].imag), KET_C, r"$\langle 1'|1\rangle$")
        _arrow(ax2, (z[1].real, z[1].imag), BRA_C, r"$\langle 2'|1\rangle$", scale=1.25)
        ax2.set_aspect("equal")
        ax2.set_xlim(-1.2, 1.4)
        ax2.set_ylim(-1.2, 1.2)
        ax2.set_xlabel("實部")
        ax2.set_ylabel("虛部")
        ax2.set_title(f"θ = {theta}° 的兩個分量")


@demo("1.1B", "Hamilton 矩陣與兩態拍頻", pages="pp. 12–16")
def schrodinger_two_state_beat(d, A=3.0, B=1.0, t_max=2 * math.pi, n=121):
    H = np.array([[A, B], [B, A]], float)
    eps, V = np.linalg.eigh(H)
    d.value("H", H)
    d.value("本徵值 ε", eps)
    d.value("本徵向量（行）", V)
    ts = d.value("t", np.linspace(0, t_max, n))
    P1 = d.value("P₁(t)", np.array([SM.populations(t, A, B)[0] for t in ts]))
    P2 = d.value("P₂(t)", np.array([SM.populations(t, A, B)[1] for t in ts]))
    tp = d.value("數值積分的時刻", np.array([0, math.pi / 4, 1, math.pi / 2, 2.5, math.pi]))
    n1, n2 = SM.populations_numeric(tp, A, B)
    d.value("數值積分 P₁", n1)
    ex = np.array([linalg.expm(-1j * H * t) @ [1, 0] for t in tp])
    proj = np.array([SM.psi_t(t, A, B) for t in tp])
    period = d.value("週期 π/B", math.pi / B)
    d.value("拍的角頻率 ε₊ − ε₋", eps[1] - eps[0])
    d.say("(1.1.17a) iħ ∂_t⟨i|Ψ⟩ = Σ_j H_ij⟨j|Ψ⟩：矩陣乘行向量。")
    d.say(f"H = [[{A:g}, {B:g}], [{B:g}, {A:g}]]：ε = {eps[1]:g}、{eps[0]:g}，本徵向量 (1, ±1)/√2。")
    d.say("(1.2.2) 本徵基底裡方程不耦合：⟨e_j|Ψ(t)⟩ = e^{−iε_j t}⟨e_j|Ψ(0)⟩，只轉相位。")
    d.say(f"|Ψ(0)⟩ = |1⟩ = (|e₊⟩ + |e₋⟩)/√2 ⇒ P₁ = cos²(Bt)、P₂ = sin²(Bt)：t = 1 → {SM.populations(1.0, A, B)[0]:.4f}、{SM.populations(1.0, A, B)[1]:.4f}。")
    d.say(f"兩個相位轉得不一樣快，差出拍頻 ε₊ − ε₋ = {eps[1] - eps[0]:g}；週期 π/B = {period:.4f}。")
    d.check("閉式 ＝ solve_ivp 數值積分", (np.array([SM.populations(t, A, B)[0] for t in tp]), np.array([SM.populations(t, A, B)[1] for t in tp])), (n1, n2), tol=1e-8)
    d.check("閉式 ＝ scipy expm(−iHt)", np.array([SM.populations(t, A, B)[0] for t in tp]), np.abs(ex[:, 0]) ** 2)
    d.check("投影算符法 psi_t ＝ expm", proj, ex)
    d.check("P₁ + P₂ = 1（機率守恆）", P1 + P2, np.ones_like(P1))
    if (A, B) == (3.0, 1.0):
        d.check("場景卡：t = 1 的 (P₁, P₂)", np.round(SM.populations(1.0), 4), [0.2919, 0.7081])

    @d.plot(size=(8, 3.8))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(ts, P1, color=PALETTE[0], label=r"$P_1=\cos^2(Bt)$")
        ax.plot(ts, P2, color=PALETTE[1], label=r"$P_2=\sin^2(Bt)$")
        ax.plot(tp, n1, "o", color=PALETTE[0], mfc="none", label="solve_ivp")
        ax.plot(tp, n2, "s", color=PALETTE[1], mfc="none", label="solve_ivp（P₂）")
        ax.axvline(period, color="gray", ls=":")
        ax.text(period, 1.03, "週期 π/B", ha="center", fontsize=8)
        ax.set_xlabel("時間 t（ħ = 1）")
        ax.set_ylabel("機率")
        ax.set_ylim(-0.05, 1.12)
        ax.legend(loc="center right", ncol=2)


# ================================================================ §1.1C
@demo("1.1C(a)", "基本算子 e_ij = |i⟩⟨j| 與外積", pages="pp. 12–14")
def elementary_operators(d, n=2, theta=60):
    e = {(i, j): SM.elementary(i, j, n) for i in range(1, n + 1) for j in range(1, n + 1)}
    b = {k: SM.basis(k, n) for k in range(1, n + 1)}
    e12 = e[(1, 2)]
    d.value("e₁₂", e12)
    acts = {"e₁₂|2⟩": e12 * b[2], "⟨1|e₁₂": b[1].T * e12, "e₁₂|1⟩": e12 * b[1], "⟨2|e₁₂": b[2].T * e12}
    d.value("e₁₂ 的作用", acts)
    good = sum(1 for (i, j) in e for (k, l) in e
               if e[(i, j)] * e[(k, l)] == (e[(i, l)] if j == k else sp.zeros(n)))
    d.value("乘法表 e_ij e_kl = δ_jk e_il 成立的格數", good)
    H = SM.H2()
    Hrec = sum((H[i - 1, j - 1] * e[(i, j)] for (i, j) in e), sp.zeros(n)) if n == 2 else H
    k1 = SM.ket_primed(theta, 1)
    outer = d.value("|1⟩⟨1|（θ 基底）", sp.simplify(SM.outer(k1, k1)))
    psi = sp.Matrix([sp.Rational(3, 5), 4 * sp.I / 5] + [0] * (n - 2))
    d.say("(1.1.18) H = Σ_ij |i⟩⟨i|H|j⟩⟨j| = Σ_ij H_ij e_ij，基本算子 e_ij = |i⟩⟨j| 是只有 (i, j) 元為 1 的矩陣 (1.1.21)。")
    d.say("(1.1.19)：e₁₂|2⟩ = |1⟩、⟨1|e₁₂ = ⟨2|、e₁₂|1⟩ = 0、⟨2|e₁₂ = 0。")
    d.say("書上筆誤 (1.1.19c)：⟨k|e_ij = 0 的條件應是 k ≠ i（書上 k ≠ j）；反例 ⟨1|e₁₂ = ⟨2| ≠ 0。")
    d.say(f"乘法規則 e_ij e_kl = δ_jk e_il：{n}⁴ = {n ** 4} 格全部成立；(1.1.20) e₁₁|Ψ⟩ = ψ₁|1⟩ 是投影。")
    d.say(f"(1.1.22) 外積 |Ψ⟩⟨Φ| 的矩陣元 = ⟨i|Ψ⟩⟨Φ|j⟩：θ = {theta}° 基底的 |1⟩⟨1| = [[3/4, √3i/4], [−√3i/4, 1/4]]（= 換基底後的 e₁₁，§1.3B 的純態 ρ）。")
    d.check_true("(1.1.19a–c) 四式", acts["e₁₂|2⟩"] == b[1] and acts["⟨1|e₁₂"] == b[2].T
                 and acts["e₁₂|1⟩"] == sp.zeros(n, 1) and acts["⟨2|e₁₂"] == sp.zeros(1, n))
    d.check_true("筆誤反例：⟨1|e₁₂ ≠ 0", acts["⟨1|e₁₂"] != sp.zeros(1, n))
    d.check("e_ij ＝ numpy 外積 outer(e_i, e_j)（全部）", np.array([_R(e[k]) for k in e]),
            np.array([np.outer(np.eye(n)[i - 1], np.eye(n)[j - 1]) for (i, j) in e]))
    d.check("乘法表全部成立", good, n ** 4)
    d.check("(1.1.18) Σ H_ij e_ij = H", Hrec, H)
    d.check("(1.1.20) e₁₁|Ψ⟩ = ψ₁|1⟩", e[(1, 1)] * psi, psi[0] * b[1])
    d.check("(1.1.22) 外積 ＝ 換基底 U e₁₁ U†", outer, SM.change_basis(SM.E11, SM.U(theta)))

    @d.plot(size=(9, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.4, 1]})
        keys = list(e)
        tab = np.zeros((len(keys), len(keys)))
        for r, (i, j) in enumerate(keys):
            for c, (k, l) in enumerate(keys):
                if j == k:
                    tab[r, c] = 1
                    ax1.text(c, r, f"e{i}{l}", ha="center", va="center", fontsize=9 if n == 2 else 6)
        ax1.imshow(tab, cmap="Greens", vmin=0, vmax=2.5)
        lab = [f"e{i}{j}" for i, j in keys]
        ax1.set_xticks(range(len(keys)))
        ax1.set_xticklabels(lab, fontsize=8)
        ax1.set_yticks(range(len(keys)))
        ax1.set_yticklabels(lab, fontsize=8)
        ax1.grid(False)
        ax1.set_xlabel("右因子 e_kl")
        ax1.set_ylabel("左因子 e_ij")
        ax1.set_title("乘法表（空格 = 0）")
        _mat_ax(ax2, outer, f"|1⟩⟨1| 在 {theta}° 基底", nd=3)


@demo("1.1C(b)", "換基底 H' = T H T† 的不變量", pages="pp. 14–15")
def change_of_basis_invariants(d, theta=60, H=((1, 0), (0, -1))):
    Hs = _S(H)
    Te = SM.U(theta)
    Hp = d.value("H'", sp.simplify(SM.change_basis(Hs, Te)))
    Hn, Hpn, Tn = _N(Hs), _N(Hp), _N(Te)
    loop = np.array([[sum(Tn[k, i] * Hn[i, j] * np.conj(Tn[l, j]) for i in range(2) for j in range(2))
                      for l in range(2)] for k in range(2)])
    ev = d.value("本徵值（前、後）", (np.linalg.eigvals(Hn), np.linalg.eigvals(Hpn)))
    d.value("跡、行列式", (complex(np.trace(Hpn)), complex(np.linalg.det(Hpn))))
    ths = d.value("曲線 θ（度）", np.linspace(0, 360, 121))
    curves = np.array([SM.U_num(t) @ Hn @ SM.U_num(t).conj().T for t in ths])
    d.value("曲線 H'(θ)", curves)
    d.say("(1.1.23a) H_{k'l'} = Σ_ij ⟨k'|i⟩H_ij⟨j|l'⟩，寫成矩陣就是 (1.1.23c) H' = T H T†。")
    d.say(f"θ = {theta}°：H' ≈ " + str([[_cfmt(z, 4) for z in row] for row in Hpn]).replace("'", "") + "。")
    if _is(Hs, ((1, 0), (0, -1))):
        d.say("σz → cos θ σz − sin θ σy：對角元變小、非對角元長出來，但它還是同一個算子。")
    d.say("不變量：本徵值、跡、行列式（久期多項式的係數）換基底不變——好的基底讓矩陣變簡單。")
    d.check("(1.1.23a) 逐元素三重求和 ＝ THT†", loop, Hpn)
    d.check("本徵值不變（numpy）", np.sort_complex(ev[0]), np.sort_complex(ev[1]))
    d.check("跡、行列式不變", (np.trace(Hpn), np.linalg.det(Hpn)), (np.trace(Hn), np.linalg.det(Hn)))
    d.check_true("H' 仍是 Hermitian", np.allclose(Hpn, Hpn.conj().T))
    if _is(Hs, ((1, 0), (0, -1))):
        c = sp.pi * sp.nsimplify(theta) / 180
        d.check("σz → cos θ σz − sin θ σy（sympy 精確）", Hp, sp.cos(c) * SM.SZ - sp.sin(c) * SM.SY)

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.6, 1]})
        ax1.plot(ths, curves[:, 0, 0].real, color=PALETTE[0], label=r"$H'_{11}$")
        ax1.plot(ths, curves[:, 1, 1].real, color=PALETTE[1], label=r"$H'_{22}$")
        ax1.plot(ths, curves[:, 0, 1].real, color=PALETTE[2], ls="--", label=r"$\mathrm{Re}\,H'_{12}$")
        ax1.plot(ths, curves[:, 0, 1].imag, color=PALETTE[3], label=r"$\mathrm{Im}\,H'_{12}$")
        ax1.axvline(theta, color="gray", ls=":")
        ax1.set_xticks(range(0, 361, 60))
        ax1.set_xlabel("基底轉的角度 θ（度）")
        ax1.set_ylabel("矩陣元")
        ax1.legend(loc="lower left", ncol=2)
        ax1.set_title("矩陣元隨基底變，本徵值不變")
        _mat_ax(ax2, Hp, f"θ = {theta}° 的 H'")


# ================================================================ §1.2A
@demo("1.2A", "久期方程 det(ε1 − M) = 0", pages="pp. 16–18")
def secular_equation_2x2(d, M=MB):
    Ms = _S(M)
    n = Ms.shape[0]
    S = SM.secular(Ms)
    coeffs = d.value("S(ε) 係數（首一）", [int(c) if c.is_integer else c for c in S.all_coeffs()])
    eigs = d.value("本徵值", SM.distinct_eigs(Ms))
    vecs = {}
    for e in eigs:
        v = (Ms - e * sp.eye(n)).nullspace()[0]
        vecs[e] = sp.simplify(v / v[0]) if v[0] != 0 else v
    d.value("右本徵向量（零空間）", vecs)
    M2 = d.value("M²", Ms ** 2)
    Mn = _R(Ms)
    es = d.value("曲線 ε", np.linspace(float(min(eigs)) - 2, float(max(eigs)) + 2, 161))
    Sv = d.value("曲線 S(ε)", np.polyval([float(c) for c in S.all_coeffs()], es))
    smin = d.value("曲線 σ_min(M − ε1)", np.array([np.linalg.svd(Mn - e * np.eye(n), compute_uv=False)[-1] for e in es]))
    d.say("(1.2.4b) (M − ε1)x = 0 有非零解 ⇔ det(M − ε1) = 0（久期方程）。")
    d.say(f"本系列取首一的 S(ε) = det(ε1 − M)（n 為奇數時與書上 (1.2.5) 差一個負號）：S(ε) = {S.as_expr()}。")
    d.say("ε = " + "、".join(str(e) for e in eigs) + "；零空間給右本徵向量 " + "、".join(str(tuple(vecs[e])) for e in eigs) + "。")
    d.say(f"(1.2.6) Hamilton–Cayley：S(M) = 0，例如 M² − 6M + 5·1 = {M2.tolist()} − {(6 * Ms).tolist()} + 5·1 = 0。")
    d.say("這個 M 不是 Hermitian（當不了 Hamiltonian），但本徵值一樣是實數，好算。")
    d.check("根 ＝ numpy.linalg.eigvals", np.sort(np.linalg.eigvals(Mn).real), [float(e) for e in eigs])
    if n == 2:
        d.check("2×2：S = ε² − (tr M)ε + det M", [float(c) for c in S.all_coeffs()], [1.0, -float(Ms.trace()), float(Ms.det())])
    d.check("(1.2.6) S(M) = 0（Hamilton–Cayley）", SM.poly_at(S, Ms), sp.zeros(n))
    d.check_true("M v = ε v（每個本徵值）", all(sp.simplify(Ms * v - e * v) == sp.zeros(n, 1) for e, v in vecs.items()))
    d.check("在本徵值上 M − ε1 的最小奇異值 = 0", [np.linalg.svd(Mn - float(e) * np.eye(n), compute_uv=False)[-1] for e in eigs], [0.0] * len(eigs), tol=1e-7)
    if _is(Ms, MB):
        d.check("書上的右本徵向量 (1, −3)、(1, 1)", [tuple(vecs[e]) for e in (1, 5)], [SM.RIGHT_VEC[1], SM.RIGHT_VEC[5]])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(es, Sv, color=PALETTE[0], label=r"$S(\varepsilon)=\det(\varepsilon\mathbf{1}-M)$")
        ax1.axhline(0, color="k", lw=0.8)
        ax1.plot([float(e) for e in eigs], [0] * len(eigs), "o", color=PALETTE[1], label="根 = 本徵值")
        for e in eigs:
            ax1.annotate(f"ε = {e}", (float(e), 0), xytext=(0, 12), textcoords="offset points", ha="center")
        ax1.set_xlabel("ε")
        ax1.set_ylabel("S(ε)")
        ax1.legend(loc="upper center")
        ax1.set_title("久期多項式")
        ax2.plot(es, smin, color=PALETTE[2])
        ax2.plot([float(e) for e in eigs], [0] * len(eigs), "o", color=PALETTE[1])
        ax2.set_xlabel("ε")
        ax2.set_ylabel(r"$\sigma_{min}(M-\varepsilon\mathbf{1})$")
        ax2.set_title("最小奇異值 = 0 ⇔ 有非零解")


@demo("1.2A", "久期係數的三種算法（習題 1.2.3）", pages="pp. 17, 56–57")
def secular_coefficients_three_ways(d, M=P122, seed=3):
    Ms = _S(M)
    n = Ms.shape[0]
    c_poly, c_elem, c_minor = SM.secular_coeffs(Ms)
    d.value("a_k：多項式係數", c_poly)
    d.value("a_k：(−1)^k e_k(本徵值)", c_elem)
    d.value("a_k：(−1)^k Σ k 階主子式", c_minor)
    eigs = d.value("本徵值", SM.distinct_eigs(Ms))
    Mn = _R(Ms)
    Q, _r = np.linalg.qr(np.random.default_rng(seed).normal(size=(n, n)))
    Mq = d.value("換基底後 QMQᵀ", Q @ Mn @ Q.T)
    d.say("(1.2.5) S(ε) = εⁿ + a₁εⁿ⁻¹ + … + a_n（習題 1.2.3 的常數項應記 a_n，書上寫 a₀ 是筆誤）。")
    d.say(f"三種算法：展開 det(ε1 − M)；a_k = (−1)^k e_k(ε₁…ε_n)；a_k = (−1)^k Σ（k 階主子式）——都得 {[int(c) for c in c_poly]}。")
    d.say(f"a₁ = −tr M = {-int(Ms.trace())}、a_n = (−1)ⁿ det M = {int((-1) ** n * Ms.det())}。")
    d.say("換基底 M → QMQᵀ 不改變 S(ε)：係數是相似變換的不變量。本徵值 " + "、".join(str(e) for e in eigs) + "。")
    d.check("三種算法一致", (c_poly, c_elem), (c_minor, c_minor))
    d.check("numpy.poly(M)（由數值本徵值）", np.poly(Mn)[1:], [float(c) for c in c_poly], tol=1e-8)
    d.check("換基底後係數不變", np.poly(Mq)[1:], [float(c) for c in c_poly], tol=1e-8)
    d.check("a₁ = −tr M、a_n = (−1)ⁿ det M", (c_poly[0], c_poly[-1]), (-Ms.trace(), (-1) ** n * Ms.det()))
    if _is(Ms, P122):
        d.check("習題 1.2.2 的數", (c_poly, eigs), ([-49, 504, -1296], [4, 9, 36]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        es = np.linspace(float(min(eigs)) - 3, float(max(eigs)) + 3, 200)
        ax1.plot(es, np.polyval([1.0] + [float(c) for c in c_poly], es) / 1000, color=PALETTE[0], label="S(ε)/1000")
        ax1.axhline(0, color="k", lw=0.8)
        ax1.plot([float(e) for e in eigs], [0] * len(eigs), "o", color=PALETTE[1], label="本徵值")
        ax1.set_xlabel("ε")
        ax1.set_ylabel("S(ε) / 1000")
        ax1.legend()
        ax1.set_title("久期多項式")
        k = np.arange(1, n + 1)
        w = 0.2
        for s, (lab, cs) in enumerate([("多項式", c_poly), ("本徵值", c_elem), ("主子式", c_minor), ("換基底", np.poly(Mq)[1:])]):
            ax2.bar(k + (s - 1.5) * w, np.abs(np.array(cs, float)), w, label=lab, color=PALETTE[s])
        ax2.set_yscale("log")
        ax2.set_xticks(k)
        ax2.set_xticklabels([f"|a{j}|" for j in k])
        ax2.set_ylabel("係數的絕對值")
        ax2.legend(fontsize=7)
        ax2.set_title("四種算法等高")


# ================================================================ §1.2B(a)
@demo("1.2B(a)", "Hamilton–Cayley 因子與本徵投影算符", pages="pp. 18–21")
def hamilton_cayley_projectors(d, M=MB):
    Ms = _S(M)
    n = Ms.shape[0]
    eigs = SM.distinct_eigs(Ms)
    hc = d.value("𝔭_j（未歸一化）", SM.hc_factors(Ms))
    P = d.value("P_j（冪等）", SM.projectors(Ms))
    norm = {e: sp.prod([e - f for f in eigs if f != e]) for e in eigs}
    d.value("Π(ε_j − ε_l)", norm)
    w, V = np.linalg.eig(_R(Ms))
    W = np.linalg.inv(V)
    Pnum = {e: np.outer(V[:, int(np.argmin(abs(w - float(e))))], W[int(np.argmin(abs(w - float(e)))), :]) for e in eigs}
    d.say("(1.2.8) (M − ε₁1)(M − ε₂1)… = 0：拿掉第 j 個因子得 (1.2.9) 𝔭_j = Π_{l≠j}(M − ε_l 1)。")
    d.say("(1.2.10) M𝔭_j = ε_j𝔭_j、𝔭_jM = ε_j𝔭_j：𝔭_j 的每一行是 ket、每一列是 bra 本徵向量。")
    if _is(Ms, MB):
        d.say("例：𝔭₁ = M − 5 = [[−1, 1], [3, −3]]、𝔭₅ = M − 1 = [[3, 1], [3, 1]]；(1.2.11) 𝔭₁² = −4𝔭₁、𝔭₅² = 4𝔭₅、𝔭₁𝔭₅ = 0。")
        d.say("(1.2.12) P₁ = 𝔭₁/(1 − 5) = ¼[[1, −1], [−3, 3]]、P₅ = 𝔭₅/(5 − 1) = ¼[[3, 1], [3, 1]]（書上叫 P₂，本系列依本徵值叫 P₅）。")
    else:
        d.say("(1.2.11) 𝔭_j² = Π(ε_j − ε_l)𝔭_j、𝔭_i𝔭_j = 0 ⇒ (1.2.12) P_j = 𝔭_j / Π(ε_j − ε_l)。")
    d.check_true("(1.2.10) M𝔭_j = ε_j𝔭_j = 𝔭_jM", all(Ms * hc[e] == e * hc[e] and hc[e] * Ms == e * hc[e] for e in eigs))
    d.check_true("(1.2.11) 𝔭_j² = Π(ε_j − ε_l)𝔭_j、𝔭_i𝔭_j = 0",
                 all(sp.simplify(hc[a] * hc[b] - (norm[a] * hc[a] if a == b else sp.zeros(n))) == sp.zeros(n) for a in eigs for b in eigs))
    d.check("(1.2.12) P_j = 𝔭_j / Π(ε_j − ε_l)", _hs([P[e] for e in eigs]), _hs([hc[e] / norm[e] for e in eigs]))
    d.check("P_j ＝ numpy 右本徵向量 ⊗ 左本徵向量（V·V⁻¹ 的一項）", np.array([_N(P[e]) for e in eigs]), np.array([Pnum[e] for e in eigs]))

    @d.plot(size=(9, 3.4))
    def _(fig):
        axs = fig.subplots(1, 3)
        e1, e2 = eigs[0], eigs[1]
        _mat_ax(axs[0], hc[e1], r"$p$" + f"（ε = {e1}）")
        _mat_ax(axs[1], hc[e2], r"$p$" + f"（ε = {e2}）")
        _mat_ax(axs[2], P[e2], f"P = p / ({e2} − {e1})" if n == 2 else f"P (ε = {e2})")


@demo("1.2B(a)", "Fig. 1.2.1：bra 與 ket 本徵向量互為對偶", pages="pp. 20–22")
def biorthogonal_eigenvectors(d, M=MB, v0=(1, 0), k=4):
    Ms = _S(M)
    eb = SM.eig_book(Ms)
    eigs = sorted(eb)
    bras = {e: eb[e][0] for e in eigs}
    kets = {e: eb[e][1] for e in eigs}
    d.value("bra ⟨e_j|（列）", bras)
    d.value("ket |e_j⟩（行）", kets)
    vecs = {f"⟨e{e}|": _R(bras[e]).ravel() for e in eigs} | {f"|e{e}⟩": _R(kets[e]).ravel() for e in eigs}
    ang = d.value("方向角（度）", {k_: SM.angle_of(v) for k_, v in vecs.items()})
    kk = [_R(kets[e]).ravel() for e in eigs]
    between = d.value("兩個 ket 的夾角", math.degrees(math.acos(np.dot(kk[0], kk[1]) / np.linalg.norm(kk[0]) / np.linalg.norm(kk[1]))))
    sv = d.value("奇異值（橢圓半軸）", np.array(SM.singular_values(Ms)))
    it = d.value("M^m v 的方向角", np.array(SM.iterate_angles(Ms, v0, k)))
    Mn = _R(Ms)
    direct = [math.degrees(math.atan2(*(np.linalg.matrix_power(Mn, m) @ np.array(v0, float))[::-1])) for m in range(k + 1)]
    d.value("橢圓", SM.ellipse_points(Ms, 60))
    d.say("(1.2.13) 從 P_j 取第一個非零對角元 N_j 所在的列與行，各除以 √N_j，得 bra ⟨e_j| 與 ket |e_j⟩。")
    d.say("方向角：" + "、".join(f"{k_} {a:.2f}°" for k_, a in ang.items()) + "。")
    d.say(f"兩個 ket 夾 {between:.2f}°（M 不是 Hermitian，所以不垂直），但 ⟨e₁|⊥|e₂⟩、⟨e₂|⊥|e₁⟩：⟨e_i|e_j⟩ = δ_ij（對偶）；(1.2.14) |e_j⟩⟨e_j| = P_j。")
    d.say(f"單位圓經 M 變成橢圓，半軸 = 奇異值 {sv[0]:.4f}、{sv[1]:.4f}（乘積 = |det M|）。")
    d.say("反覆作用 M^m(1, 0) 的方向 " + "、".join(f"{a:.2f}°" for a in it) + " → 最大本徵值的 ket 方向。")
    d.check_true("⟨e_i|e_j⟩ = δ_ij（sympy 精確）",
                 all(sp.simplify((bras[a] * kets[b])[0] - (1 if a == b else 0)) == 0 for a in eigs for b in eigs))
    d.check("(1.2.14) |e_j⟩⟨e_j| = P_j", _hs([kets[e] * bras[e] for e in eigs]), _hs([SM.projectors(Ms)[e] for e in eigs]))
    d.check("方向角：angle_of ＝ numpy arctan2", list(ang.values()), [math.degrees(math.atan2(v[1], v[0])) for v in vecs.values()])
    d.check("奇異值乘積 = |det M|", float(np.prod(sv)), abs(float(Ms.det())))
    d.check("反覆作用：模組 ＝ numpy matrix_power", it, direct)
    if _is(Ms, MB):
        d.check("Fig. 1.2.1 的四個角（2 位小數）", np.round(list(ang.values()), 2), [-45.0, 18.43, -71.57, 45.0])

    @d.plot(size=(9, 4.2))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        t = np.linspace(0, 2 * np.pi, 100)
        ax1.plot(np.cos(t), np.sin(t), color="lightgray")
        for e, c_ in zip(eigs, ("1", "2")):
            _arrow(ax1, _R(bras[e]).ravel(), BRA_C, r"$\langle e_" + c_ + r"|$")
            _arrow(ax1, _R(kets[e]).ravel(), KET_C, r"$|e_" + c_ + r"\rangle$")
        ax1.set_aspect("equal")
        ax1.set_xlim(-1.3, 1.5)
        ax1.set_ylim(-1.9, 1.3)
        ax1.set_title("bra（橘）與 ket（青）")
        ell = SM.ellipse_points(Ms, 120)
        ax2.plot(np.cos(t), np.sin(t), color="lightgray", label="單位圓")
        ax2.plot(*np.c_[ell, ell[:, :1]], color=PALETTE[0], label="M 作用後")
        lim = 1.15 * float(np.abs(ell).max())
        for e in eigs:
            u = _R(kets[e]).ravel()
            u = u / np.linalg.norm(u)
            ax2.plot([-lim * u[0], lim * u[0]], [-lim * u[1], lim * u[1]], ls="--", color=P1_C if e == eigs[0] else P5_C, label=f"本徵方向 ε = {e}")
        for m_, a in enumerate(it):
            r = 0.9 * lim
            _arrow(ax2, (r * math.cos(math.radians(a)), r * math.sin(math.radians(a))), PALETTE[3], None, lw=1.2)
        ax2.set_aspect("equal")
        ax2.set_xlim(-lim, lim)
        ax2.set_ylim(-lim, lim)
        ax2.legend(loc="lower right", fontsize=7)
        ax2.set_title("橢圓與反覆作用（紫箭頭）")


@demo("1.2B(a)", "重根：最小方程與 Jordan 塊", pages="pp. 21–23, 52–53")
def degenerate_minimal_equation(d, H=DEG4, J=JORDAN):
    Hs, Js = _S(H), _S(J)
    n = Hs.shape[0]
    S = SM.secular(Hs)
    MEq = SM.minimal_poly(Hs)
    d.value("久期 S(ε)", S.as_expr())
    d.value("最小方程", MEq.as_expr())
    P = d.value("P_ε", SM.projectors(Hs))
    ranks = d.value("秩", {e: int(P[e].rank()) for e in P})
    w, V = np.linalg.eigh(_R(Hs))
    Pnum = {e: V[:, np.isclose(w, float(e))] @ V[:, np.isclose(w, float(e))].T for e in P}
    MJ = SM.minimal_poly(Js)
    d.value("Jordan 的最小方程", sp.factor(MJ.as_expr()))
    red = sp.prod([(Js - r * sp.eye(Js.shape[0])) for r in SM.distinct_eigs(Js)])
    Nn = d.value("N = Π(J − ε)（拿掉重複因子）", red)
    wj, Vj = np.linalg.eig(_R(Js))
    d.say(f"(1.2.16) 反對角的 {n}×{n} H：S(ε) = {sp.factor(S.as_expr())}（{S.degree()} 次），但 H² = 1 ⇒ 最小方程 {MEq.as_expr()} = 0（{MEq.degree()} 次）。")
    d.say("(1.2.15) 投影算符只用相異本徵值：P_{±1} = (1 ± H)/2，各秩 " + "、".join(str(r) for r in ranks.values()) + "（重數 = 秩 = 跡）。")
    d.say("最小方程沒有重根 ⇔ 可對角化；Hermitian 與么正矩陣永遠如此（附錄 C）。")
    d.say(f"反例 Jordan 塊：最小方程 {sp.factor(MJ.as_expr())}；拿掉重複因子的 N = (J − 2)(J − 3) ≠ 0 但 N² = 0（冪零，(C.2)）。")
    d.say("Hermitian 時 (NN)_ii = Σ_j|N_ij|² = 0 ⇒ N = 0（(C.3)），所以這種塊只出現在非 Hermitian 矩陣。")
    d.check("(1.2.6) S(H) = 0 且最小方程 MEq(H) = 0", _hs([SM.poly_at(S, Hs), SM.poly_at(MEq, Hs)]), sp.zeros(n, 2 * n))
    if set(P) == {1, -1}:
        d.check("P_{±1} = (1 ± H)/2（精確）", _hs([P[1], P[-1]]), _hs([(sp.eye(n) + Hs) / 2, (sp.eye(n) - Hs) / 2]))
    d.check("P ＝ numpy eigh 本徵向量的 VVᵀ", np.array([_R(P[e]) for e in P]), np.array([Pnum[e] for e in P]))
    d.check_true("Jordan：N ≠ 0、N² = 0", Nn != sp.zeros(*Nn.shape) and Nn * Nn == sp.zeros(*Nn.shape))
    d.check("Jordan：numpy 本徵向量矩陣的秩 < 3（不可對角化）", int(np.linalg.matrix_rank(Vj, tol=1e-6)), Js.shape[0] - 1)

    @d.plot(size=(9, 3.4))
    def _(fig):
        axs = fig.subplots(1, 3)
        keys = sorted(P, reverse=True)
        _mat_ax(axs[0], P[keys[0]], f"P (ε = {keys[0]})", nd=2)
        _mat_ax(axs[1], P[keys[-1]], f"P (ε = {keys[-1]})", nd=2)
        _mat_ax(axs[2], Nn, "Jordan：N = (J−2)(J−3)", nd=2)


# ================================================================ §1.2B(b)
@demo("1.2B(b)", "投影算符的正交、完備與 Lagrange 內插", pages="pp. 23–25")
def projector_completeness_lagrange(d, M=MB, x=3, v=(1, 0)):
    Ms = _S(M)
    n = Ms.shape[0]
    P = d.value("P_j", SM.projectors(Ms))
    eigs = sorted(P)
    eb = SM.eig_book(Ms)
    ell = d.value(f"ℓ_j(x = {x})", SM.lagrange_basis(eigs, sp.nsimplify(x)))
    xs = d.value("曲線 x", np.linspace(float(min(eigs)) - 2, float(max(eigs)) + 2, 121))
    X = sp.Symbol("x")
    ell_sym = SM.lagrange_basis(eigs, X)
    curves = d.value("曲線 ℓ_j(x)", np.array([sp.lambdify(X, l_, "numpy")(xs) * np.ones_like(xs) for l_ in ell_sym]))
    vv = sp.Matrix(v)
    parts = d.value("v 的分解 P_j v", {e: P[e] * vv for e in eigs})
    w, V = np.linalg.eig(_R(Ms))
    Wl = np.linalg.inv(V)
    d.say("(1.2.17) P_i P_j = δ_ij P_i（冪等、互相正交）；(1.2.18) Σ_j P_j = 1（完備）。")
    if _is(Ms, MB):
        d.say("書上筆誤（p. 24 的例子）：第二列印成 (−3/4, 1/4)、(1/4, 1/4)，照印相加得 [[1, 0], [−1/2, 1/2]] ≠ 1；應為 (−3/4, 3/4)、(3/4, 1/4)。")
    d.say("(1.2.19a) 1 = Σ|e_j⟩⟨e_j|；(1.2.20) ⟨e_i|e_j⟩ = δ_ij。")
    d.say(f"Lagrange：ℓ_j(x) = Π_{{k≠j}}(x − x_k)/(x_j − x_k)，Σℓ_j = 1、Σx_jℓ_j = x；把 x 換成 M 就是 P_j（x = {x}：{ell}）。")
    d.say("v = (1, 0) = " + " + ".join(str(tuple(parts[e])) for e in eigs) + "；M 把各段乘上自己的本徵值。")
    d.check_true("(1.2.17) P_iP_j = δ_ij P_i（全部）",
                 all(sp.simplify(P[a] * P[b] - (P[a] if a == b else sp.zeros(n))) == sp.zeros(n) for a in eigs for b in eigs))
    d.check("(1.2.18) ΣP_j = 1", sum((P[e] for e in eigs), sp.zeros(n)), sp.eye(n))
    d.check("(1.2.19a) Σ|e_j⟩⟨e_j| = 1", sum((eb[e][1] * eb[e][0] for e in eigs), sp.zeros(n)), sp.eye(n))
    d.check("Lagrange：Σℓ_j = 1、Σx_jℓ_j = x", (sum(ell), sum(e * l_ for e, l_ in zip(eigs, ell))), (1, sp.nsimplify(x)))
    d.check("numpy：V⁻¹V = 1（左右本徵向量對偶）且 Σ V_j W_j = 1", (Wl @ V, sum(np.outer(V[:, j], Wl[j]) for j in range(n))), (np.eye(n), np.eye(n)))
    if _is(Ms, MB):
        book = sp.Matrix([[sp.Rational(1, 4), -sp.Rational(1, 4)], [-sp.Rational(3, 4), sp.Rational(1, 4)]]) + sp.Matrix([[sp.Rational(3, 4), sp.Rational(1, 4)], [sp.Rational(1, 4), sp.Rational(1, 4)]])
        d.check("筆誤：照書上印的相加", book, sp.Matrix([[1, 0], [-sp.Rational(1, 2), sp.Rational(1, 2)]]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for j, e in enumerate(eigs):
            ax1.plot(xs, curves[j], color=[P1_C, P5_C, PALETTE[2]][j % 3], label=f"ℓ (節點 {e})")
        ax1.plot(xs, curves.sum(axis=0), "k--", label="Σℓ = 1")
        ax1.plot([float(e) for e in eigs], [1] * len(eigs), "ko", ms=4)
        ax1.set_xlabel("x")
        ax1.set_ylabel("ℓ(x)")
        ax1.set_ylim(-1.5, 2.5)
        ax1.legend(loc="upper center", ncol=3, fontsize=7)
        ax1.set_title("Lagrange 基底")
        if n == 2:
            p = [_R(parts[e]).ravel() for e in eigs]
            Mv = _R(Ms) @ np.array(v, float)
            _arrow(ax2, np.array(v, float), "k", "v", scale=1.35)
            _arrow(ax2, p[0], P1_C, r"$P_1v$", scale=1.6)
            _arrow(ax2, p[1], P5_C, r"$P_5v$" if _is(Ms, MB) else r"$P_2v$", scale=1.45)
            ax2.plot([p[0][0], v[0], p[1][0]], [p[0][1], v[1], p[1][1]], color="gray", ls=":", lw=1)
            _arrow(ax2, float(eigs[1]) * p[1], P5_C, None, lw=1, origin=p[0])
            _arrow(ax2, Mv, PALETTE[3], "Mv")
            pts = np.array([[0, 0], v, p[0], p[1], Mv, p[0] + float(eigs[1]) * p[1]], float)
            lo, hi = pts.min(0) - 0.6, pts.max(0) + 0.9
            ax2.set_xlim(lo[0], hi[0])
            ax2.set_ylim(lo[1], hi[1])
            ax2.set_aspect("equal")
            ax2.set_title(r"$v=\sum_j P_jv$，$Mv=\sum_j\varepsilon_jP_jv$")


# ================================================================ §1.2B(c)
@demo("1.2B(c)", "譜分解 M = Σ ε_j P_j 與 M⁵⁰", pages="pp. 25–26")
def spectral_power_m50(d, M=MB, power=50):
    Ms = _S(M)
    n = Ms.shape[0]
    P = SM.projectors(Ms)
    eigs = sorted(P)
    spec = sum((e * P[e] for e in eigs), sp.zeros(n))
    Mp = d.value(f"M^{power}（譜分解）", SM.mat_func(Ms, lambda e: e ** power))
    direct = Ms ** power
    ks = d.value("k", np.arange(power + 1))
    Pf = {e: _R(P[e]) for e in eigs}
    powk = d.value("曲線 (M^k)_ij（浮點）", np.array([sum(float(e) ** int(kk) * Pf[e] for e in eigs) for kk in ks]))
    big = max(eigs, key=abs)
    d.value(f"{big}^{power}", int(big ** power) if big.is_integer else big ** power)
    d.say("(1.2.21) M = Σ ε_j P_j：" + " + ".join(f"{e}·P_{e}" for e in eigs) + "。")
    d.say(f"P_j 冪等、互相正交 ⇒ M^k = Σ ε_j^k P_j：(1.2.22) M^{power} = " + " + ".join(f"{e}^{power}·P_{e}" for e in eigs) + "。")
    if _is(Ms, MB) and power == 50:
        d.say(f"5⁵⁰ = {5 ** 50}（35 位）；M⁵⁰ = ¼[[1 + 3·5⁵⁰, 5⁵⁰ − 1], [3·5⁵⁰ − 3, 3 + 5⁵⁰]]，(1,1) 元 ≈ {float(Mp[0, 0]):.4e}。")
    d.say("k 大時最大本徵值那一項壓倒其他：log₁₀ 的斜率 = log₁₀ 5，比例 (1/5)^k 衰減。")
    d.check("(1.2.21) Σε_j P_j = M", spec, Ms)
    d.check(f"M^{power}：譜分解 ＝ 直接連乘（精確整數）", Mp, direct)
    d.check("numpy 浮點 matrix_power 的相對誤差", _R(Mp) / float(abs(big) ** power), np.linalg.matrix_power(_R(Ms) / float(abs(big)), power), tol=1e-10)
    if _is(Ms, MB) and power == 50:
        d.check("(1.2.22) 書上的閉式", Mp, sp.Matrix([[1 + 3 * 5 ** 50, 5 ** 50 - 1], [3 * 5 ** 50 - 3, 3 + 5 ** 50]]) / 4)
        d.check_true("(1,1) 元 = 66613381477509392425417900085449219（整數比對）", Mp[0, 0] == 66613381477509392425417900085449219)

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for i in range(n):
            for j in range(n):
                vals = np.abs(powk[:, i, j])
                ax1.plot(ks, np.log10(np.where(vals > 1e-12, vals, np.nan)), label=f"({i + 1},{j + 1})", lw=1.3)
        ax1.plot(ks, ks * math.log10(float(abs(big))), "k:", label=f"斜率 log10 {big}")
        ax1.set_xlabel("k")
        ax1.set_ylabel(r"$\log_{10}|(M^k)_{ij}|$")
        ax1.legend(fontsize=7, ncol=2)
        ax1.set_title("矩陣元的大小")
        small = [e for e in eigs if e != big]
        for e in small:
            ratio = [abs(float(e) / float(big)) ** int(kk) for kk in ks]
            ax2.semilogy(ks, np.maximum(ratio, 1e-300), color=P1_C, label=f"({e}/{big})^k")
        ax2.set_xlabel("k")
        ax2.set_ylabel("小本徵值項 / 大本徵值項")
        ax2.legend()
        ax2.set_title("大本徵值勝出")


@demo("1.2B(c)", "矩陣函數：平方根與指數", pages="p. 26")
def matrix_functions_sqrt_exp(d, M=MB, t=0.1):
    Ms = _S(M)
    n = Ms.shape[0]
    P = SM.projectors(Ms)
    eigs = sorted(P)
    roots = d.value("全部平方根 Σ±√ε_j P_j", SM.sqrt_all(Ms))
    princ = sum((sp.sqrt(e) * P[e] for e in eigs), sp.zeros(n))
    d.value("主平方根（數值）", _R(princ))
    E = d.value(f"e^({t}M)（譜分解）", _N(SM.mat_func(Ms, lambda e: sp.exp(sp.nsimplify(t) * e))))
    ss = d.value("曲線 s", np.linspace(0, 0.5, 51))
    curves = d.value("曲線 e^{sM} 的元素", np.array([sum(math.exp(s * float(e)) * _R(P[e]) for e in eigs) for s in ss]))
    d.say("f(M) = Σ f(ε_j)P_j：P_j 冪等又互相正交，所以矩陣的函數變成數的函數。")
    d.say(f"平方根：每個 √ε_j 可取 ±，共 2^{len(eigs)} = {len(roots)} 個，每個平方都等於 M。")
    d.say("主平方根 P₁ + √5P₅ ≈ " + str(np.round(_R(princ), 4).tolist()) + "。" if _is(Ms, MB) else "主平方根 ≈ " + str(np.round(_R(princ), 4).tolist()) + "。")
    d.say(f"指數：e^({t}M) = Σ e^({t}ε_j)P_j ≈ " + str(np.round(E.real, 4).tolist()) + "（時間演化 e^{−iHt} 同理，見 §1.1B）。")
    d.check_true("每個平方根 R² = M（sympy 精確）", all(sp.simplify(R * R - Ms) == sp.zeros(n) for R in roots))
    d.check("主平方根 ＝ scipy sqrtm", _R(princ), linalg.sqrtm(_R(Ms)).real)
    d.check("e^{tM} ＝ scipy expm", E, linalg.expm(t * _R(Ms)))
    d.check("曲線 ＝ expm（s = 0.5）", curves[-1], linalg.expm(0.5 * _R(Ms)))
    if _is(Ms, MB) and t == 0.1:
        d.check("場景卡的數（4 位小數）", (np.round(_R(princ), 4), np.round(E.real, 4)),
                ([[1.9271, 0.3090], [0.9271, 1.3090]], [[1.5128, 0.1359], [0.4077, 1.2411]]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ex = np.array([linalg.expm(s * _R(Ms)) for s in ss[::5]])
        for i in range(n):
            for j in range(n):
                c = PALETTE[i * n + j]
                ax1.plot(ss, curves[:, i, j], color=c, label=f"({i + 1},{j + 1})")
                ax1.plot(ss[::5], ex[:, i, j], "o", color=c, mfc="none", ms=4)
        ax1.set_xlabel("s")
        ax1.set_ylabel(r"$(e^{sM})_{ij}$")
        ax1.legend(fontsize=7, title="線：譜分解　圈：expm", title_fontsize=7)
        ax1.set_title("指數函數")
        R = np.array([_R(r).ravel() for r in roots])
        x = np.arange(R.shape[1])
        w = 0.8 / len(roots)
        for k_, r in enumerate(R):
            ax2.bar(x + (k_ - (len(roots) - 1) / 2) * w, r, w, label=f"第 {k_ + 1} 個", color=PALETTE[k_ % 10])
        ax2.axhline(0, color="k", lw=0.8)
        ax2.set_xticks(x)
        ax2.set_xticklabels([f"({i + 1},{j + 1})" for i in range(n) for j in range(n)])
        ax2.set_ylabel("矩陣元")
        ax2.legend(fontsize=7, ncol=2)
        ax2.set_title(f"{len(roots)} 個平方根")


# ================================================================ §1.2B(d)
@demo("1.2B(d)", "對易矩陣的聯合投影算符", pages="pp. 26–27, 57")
def commuting_joint_projectors(d, M=MB, N=NB, M3=P126_M, N3=P126_N, c=0.37):
    Ms, Ns, M3s, N3s = _S(M), _S(N), _S(M3), _S(N3)
    n = Ms.shape[0]
    MN = d.value("MN", Ms * Ns)
    J2 = d.value("聯合投影（2×2）", SM.joint_projectors(Ms, Ns))
    J3 = d.value("聯合投影（3×3，習題 1.2.6）", SM.joint_projectors(M3s, N3s))
    P = SM.projectors(Ms)
    nu = d.value("N 在 M 的投影算符上的值 ν_j", {e: sp.simplify((Ns * P[e]).trace() / P[e].trace()) for e in P})
    w, V = np.linalg.eig(_R(Ms) + c * _R(Ns))
    Vi = np.linalg.inv(V)
    w3, V3 = np.linalg.eigh(_R(M3s) + c * _R(N3s))
    d.say("(1.2.23) 對易的 M、N 共用本徵向量；(1.2.24) 聯合投影 P^{αβ} = P^α(M)P^β(N)，Σ P^{αβ} = 1。")
    d.say("2×2 例子：MN = NM = " + str(MN.tolist()) + "；N = " + " + ".join(f"{nu[e]}P_{e}" for e in sorted(P)) + "——N 的本徵值不必解久期方程。")
    d.say("非零的聯合投影 " + "、".join(str(k_) for k_ in J2) + "；其他組合為 0。")
    d.say("習題 1.2.6（3×3）：M 的本徵值 3 重根，N 把它分開：(μ, ν) = " + "、".join(str(k_) for k_ in J3) + "。")
    d.say(f"第二種算法：對角化一個一般的組合 M + {c}N，它的本徵向量同時對角化 M 與 N。")
    d.check("MN = NM", MN, Ns * Ms)
    d.check_true("2×2：ΣP^{αβ} = 1、MP = μP、NP = νP",
                 sum(J2.values(), sp.zeros(n)) == sp.eye(n)
                 and all(sp.simplify(Ms * Q - a * Q) == sp.zeros(n) and sp.simplify(Ns * Q - b * Q) == sp.zeros(n) for (a, b), Q in J2.items()))
    d.check("N = Σν_j P_j", sum((nu[e] * P[e] for e in P), sp.zeros(n)), Ns)
    off = lambda A: float(np.abs(A - np.diag(np.diag(A))).max())  # noqa: E731
    d.check("numpy：M + cN 的本徵向量同時對角化 M、N（2×2）", (off(Vi @ _R(Ms) @ V), off(Vi @ _R(Ns) @ V)), (0.0, 0.0), tol=1e-10)
    d.check("numpy：同上（3×3）", (off(V3.T @ _R(M3s) @ V3), off(V3.T @ _R(N3s) @ V3)), (0.0, 0.0), tol=1e-10)
    d.check("3×3：ΣP^{αβ} = 1", sum(J3.values(), sp.zeros(3)), sp.eye(3))
    if _is(Ms, MB) and _is(Ns, NB):
        d.check("書上的 N = 8P₁ + 4P₅", (nu[1], nu[5]), (8, 4))
        d.check("書上的 MN = [[17,3],[9,11]]", MN, sp.Matrix([[17, 3], [9, 11]]))
    if _is(M3s, P126_M) and _is(N3s, P126_N):
        d.check("習題 1.2.6 的三組 (μ, ν)", sorted(J3), [(1, 4), (3, 1), (3, 4)])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for ax, J, title in ((ax1, J2, "2×2：M、N"), (ax2, J3, "3×3（習題 1.2.6）")):
            for k_, ((a, b), Q) in enumerate(J.items()):
                ax.scatter([float(a)], [float(b)], s=120 * float(Q.trace()), color=PALETTE[k_], zorder=3)
                ax.annotate(f"({a}, {b})  秩 {Q.trace()}", (float(a), float(b)), xytext=(8, 6), textcoords="offset points")
            mu = sorted({float(a) for a, _ in J})
            nus = sorted({float(b) for _, b in J})
            ax.set_xlim(min(mu) - 1.5, max(mu) + 2.5)
            ax.set_ylim(min(nus) - 1.5, max(nus) + 1.5)
            ax.set_xlabel("M 的本徵值 μ")
            ax.set_ylabel("N 的本徵值 ν")
            ax.set_title(title)


# ================================================================ §1.2B(e)
@demo("1.2B(e)", "由伴隨矩陣求本徵向量", pages="pp. 27–28, 48–50")
def adjugate_eigenvectors(d, M=MB, M3=P122, e3=4):
    Ms, M3s = _S(M), _S(M3)
    n = Ms.shape[0]
    eigs = SM.distinct_eigs(Ms)
    A = (Ms - EPS * sp.eye(n)).adjugate()
    d.value("adj(M − ε1)", A)
    adjs = d.value("adj(M − ε_j 1)", {e: SM.adj_vectors(Ms, e) for e in eigs})
    hc = SM.hc_factors(Ms)
    A3 = d.value(f"3×3：adj(M − {e3}·1)", (M3s - e3 * sp.eye(3)).adjugate())
    w3, V3 = np.linalg.eigh(_R(M3s))
    v3 = V3[:, int(np.argmin(abs(w3 - e3)))]
    col = _R(A3)[:, int(np.argmax(np.abs(_R(A3)).sum(0)))]
    cosang = d.value("adj 的行與 numpy 本徵向量的 |cos 夾角|", abs(np.dot(col, v3)) / np.linalg.norm(col))
    inv = d.value("M⁻¹ = adj M / det M", SM.inverse2(Ms) if n == 2 else Ms.inv())
    d.say("(1.2.7) adj(M − ε1)·(M − ε1) = det(M − ε1)·1：在本徵值上右邊為 0 ⇒ (1.2.25a) adj 的行是 ket、列是 bra。")
    d.say("只要知道一個本徵值就夠，不必先求全部投影算符；一般 adj(ε_j1 − M) = 𝔭_j（相異本徵值）。")
    if _is(Ms, MB):
        d.say("例：ε = 1：adj[[3,1],[3,1]] = [[1,−1],[−3,3]] = 4P₁；ε = 5：adj[[−1,1],[3,−3]] = [[−3,−1],[−3,−1]] = −4P₅。")
        d.say("書上筆誤（p. 28）：引用的 Eq. (1.2.15b)ₓ、(1.2.15c)ₓ 應為 (1.2.25b)ₓ、(1.2.25c)ₓ。")
        d.say("(B.9) M⁻¹ = adj M/det M = (1/5)[[2,−1],[−3,4]]；p. 48 的 2×2 公式左下分母印錯（照印得 −3/2，應為 −3/5）。")
    d.say(f"3×3（習題 1.2.2）：adj(M − {e3}·1) 秩 1，每一行都平行於 ε = {e3} 的本徵向量。")
    d.check("(1.2.7) adj(M − ε)(M − ε) = det(M − ε)·1（符號 ε）", sp.simplify(A * (Ms - EPS * sp.eye(n))), (Ms - EPS * sp.eye(n)).det() * sp.eye(n))
    d.check("adj(ε_j1 − M) = 𝔭_j（伴隨法 ＝ Hamilton–Cayley 法）", _hs([(e * sp.eye(n) - Ms).adjugate() for e in eigs]), _hs([hc[e] for e in eigs]))
    d.check_true("M·adj = ε·adj（每個本徵值）", all(sp.simplify(Ms * adjs[e] - e * adjs[e]) == sp.zeros(n) for e in eigs))
    d.check("3×3：adj 的行 ∥ numpy 本徵向量", cosang, 1.0)
    d.check("M⁻¹ ＝ numpy inv", _R(inv), np.linalg.inv(_R(Ms)))
    if _is(Ms, MB):
        P = SM.projectors(Ms)
        d.check("adj 給 4P₁、−4P₅", _hs([adjs[1], adjs[5]]), _hs([4 * P[1], -4 * P[5]]))
        d.check("p. 48 筆誤：照書上的左下元 −3/2，應為 −3/5", (SM.inverse2(Ms, book=True)[1, 0], inv[1, 0]), (-sp.Rational(3, 2), -sp.Rational(3, 5)))

    @d.plot(size=(9, 3.4))
    def _(fig):
        axs = fig.subplots(1, 3)
        _mat_ax(axs[0], adjs[eigs[0]], f"adj(M − {eigs[0]}·1)")
        _mat_ax(axs[1], adjs[eigs[1]], f"adj(M − {eigs[1]}·1)")
        _mat_ax(axs[2], A3, f"3×3：adj(M − {e3}·1)")


# ================================================================ §1.3
@demo("1.3A", "散射矩陣：流量守恆 ⇒ S†S = 1", pages="pp. 28–29")
def scattering_matrix_flux(d, S=((0.6, 0.8j), (0.8j, 0.6)), n_random=200, seed=1):
    Ss = _S(S)
    n = Ss.shape[0]
    Sn = _N(Ss)
    R, Tt = d.value("反射 |S₁₁|²", sp.nsimplify(sp.Abs(Ss[0, 0]) ** 2)), d.value("穿透 |S₂₁|²", sp.nsimplify(sp.Abs(Ss[1, 0]) ** 2))
    ev = d.value("本徵值", np.linalg.eigvals(Sn))
    ph = d.value("本徵相位（度）", np.sort(np.degrees(np.angle(ev))))
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n_random, n)) + 1j * rng.normal(size=(n_random, n))
    flux = np.array([SM.flux_in_out(Ss, a) for a in A])
    d.value("隨機入射的 (流入, 流出)", flux)
    w, V = np.linalg.eig(Sn)
    d.say("(1.3.1) 每個通道 Ψ_l = A_l^o e^{ikr} + A_l^I e^{−ikr}，出射振幅 A^o = S A^I。")
    d.say("(1.3.2) 流量守恆 Σ|A^I|² = Σ|A^o|² 對每一個入射都成立 ⇒ (1.3.4) S†S = 1（么正）。")
    d.say(f"例（書外）S = (1/5)[[3, 4i], [4i, 3]]：從通道 1 進來，反射 {R} = {float(R):.2f}、穿透 {Tt} = {float(Tt):.2f}。" if _is(Ss, ((sp.Rational(3, 5), 4 * sp.I / 5), (4 * sp.I / 5, sp.Rational(3, 5)))) else f"反射 {float(R):.4f}、穿透 {float(Tt):.4f}。")
    d.say("么正 ⇒ 本徵值在單位圓上：相位 " + "、".join(f"{p:.2f}°" for p in ph) + "；本徵向量互相正交。")
    d.say("書上筆誤：(1.3.3) 的 A_K^{I*} 應為 A_k^{I*}（求和指標小寫）。")
    d.check("S†S = 1（sympy 精確）", sp.simplify(Ss.H * Ss), sp.eye(n))
    d.check(f"{n_random} 個隨機入射：流入 = 流出", flux[:, 1], flux[:, 0], tol=1e-12)
    d.check("|本徵值| = 1", np.abs(ev), np.ones(n))
    d.check("反射 + 穿透 = 1", float(R + Tt), 1.0)
    d.check_true("本徵向量互相正交（numpy）", abs(np.vdot(V[:, 0], V[:, 1])) < 1e-12)
    if _is(Ss, ((sp.Rational(3, 5), 4 * sp.I / 5), (4 * sp.I / 5, sp.Rational(3, 5)))):
        d.check("場景卡：9/25、16/25", (R, Tt), (sp.Rational(9, 25), sp.Rational(16, 25)))
        d.check("場景卡：本徵相位 ±53.13°", np.round(ph, 2), [-53.13, 53.13])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.bar(["反射 |S11|²", "穿透 |S21|²"], [float(R), float(Tt)], color=[PALETTE[1], PALETTE[0]])
        for k_, p in enumerate([float(R), float(Tt)]):
            ax1.text(k_, p + 0.02, f"{p:.2f}", ha="center")
        ax1.set_ylim(0, 1)
        ax1.set_ylabel("機率")
        ax1.set_title("從通道 1 入射")
        t = np.linspace(0, 2 * np.pi, 120)
        ax2.plot(np.cos(t), np.sin(t), color="lightgray")
        for z in ev:
            _arrow(ax2, (z.real, z.imag), PALETTE[3], f"{np.degrees(np.angle(z)):+.2f}°", scale=1.25)
        ax2.set_aspect("equal")
        ax2.set_xlim(-1.4, 1.4)
        ax2.set_ylim(-1.4, 1.4)
        ax2.set_xlabel("實部")
        ax2.set_ylabel("虛部")
        ax2.set_title("本徵值在單位圓上")


@demo("1.3B", "密度矩陣：純態與混合態", pages="pp. 29–30")
def density_matrix_purity(d, theta=60):
    psi = SM.ket_primed(theta, 1)
    rho = d.value("ρ 純態", SM.rho_pure(psi))
    mixed = d.value("ρ 量了走哪條", sp.diag(*[rho[i, i] for i in range(2)]))
    half = sp.eye(2) / 2
    pur = d.value("tr ρ²（純、混、½·1）", (SM.purity(rho), SM.purity(mixed), SM.purity(half)))
    lam = d.value("曲線 λ（相干的比例）", np.linspace(0, 1, 41))
    rn, mn = _N(rho), _N(mixed)
    curve = d.value("曲線 tr ρ(λ)²", np.array([np.trace((l_ * rn + (1 - l_) * mn) @ (l_ * rn + (1 - l_) * mn)).real for l_ in lam]))
    sig = [_N(SM.SX), _N(SM.SY), _N(SM.SZ)]
    bloch = lambda r: np.array([np.trace(r @ s).real for s in sig])  # noqa: E731
    bv = d.value("Bloch 向量（純、混）", (bloch(rn), bloch(mn)))
    d.say("(1.3.6) ρ = |Ψ⟩⟨Ψ|，ρ_ij = ⟨i|Ψ⟩⟨Ψ|j⟩，ρ_ij = ρ_ji*；tr ρ = 1。")
    d.say(f"θ = {theta}° 基底的 |1⟩：ρ = [[3/4, √3i/4], [−√3i/4, 1/4]]，tr ρ² = {pur[0]}（純態）。")
    d.say(f"量了走哪條（§1.1A 的 which）＝ 非對角元歸零：ρ = diag(3/4, 1/4)，tr ρ² = {pur[1]} = {float(pur[1]):.3f}；½·1：{pur[2]}。")
    d.say("對角線一樣（機率一樣），差在非對角元——那就是干涉；tr ρ² = 5/8 + 3/8·λ²（λ = 保留的相干比例）。")
    d.check("ρ = |Ψ⟩⟨Ψ| ＝ 換基底的 e₁₁（§1.1C(a)）", rho, SM.change_basis(SM.E11, SM.U(theta)))
    d.check("tr ρ² = Σp_k²（numpy 本徵值）", [float(sum(np.linalg.eigvalsh(x) ** 2)) for x in (rn, mn, _N(half))], [float(p) for p in pur])
    d.check("|Bloch 向量|² = 2 tr ρ² − 1", [float(np.dot(b, b)) for b in bv], [2 * float(pur[0]) - 1, 2 * float(pur[1]) - 1])
    d.check("純度曲線兩端", (curve[0], curve[-1]), (float(pur[1]), float(pur[0])))
    if theta == 60:
        d.check("場景卡：tr ρ² = 1、5/8、1/2", pur, (1, sp.Rational(5, 8), sp.Rational(1, 2)))
        d.check("純度曲線 = 5/8 + 3/8 λ²", curve, 5 / 8 + 3 / 8 * lam ** 2)

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        t = np.linspace(0, 2 * np.pi, 120)
        ax1.plot(np.cos(t), np.sin(t), color="lightgray", label="純態（|r| = 1）")
        path = np.array([bloch(l_ * rn + (1 - l_) * mn) for l_ in lam])
        ax1.plot(path[:, 1], path[:, 2], color=PALETTE[3], label="λ 由 0 到 1")
        ax1.plot(*bv[0][1:], "o", color=PALETTE[0], ms=8, label="純態 ρ")
        ax1.plot(*bv[1][1:], "s", color=PALETTE[1], ms=8, label="量了走哪條")
        ax1.plot(0, 0, "^", color="k", ms=8, label="½·1")
        ax1.set_aspect("equal")
        ax1.set_xlim(-1.2, 3.2)
        ax1.set_ylim(-1.2, 1.2)
        ax1.set_xlabel(r"$\mathrm{tr}\,\rho\sigma_y$")
        ax1.set_ylabel(r"$\mathrm{tr}\,\rho\sigma_z$")
        ax1.legend(fontsize=7, loc="center right")
        ax1.set_title("Bloch 向量")
        ax2.plot(lam, curve, color=PALETTE[3])
        ax2.axhline(1, color=PALETTE[0], ls=":")
        ax2.axhline(float(pur[1]), color=PALETTE[1], ls=":")
        ax2.axhline(0.5, color="k", ls=":")
        ax2.set_xlabel("保留的相干比例 λ")
        ax2.set_ylabel(r"$\mathrm{tr}\,\rho^2$")
        ax2.set_ylim(0.45, 1.05)
        ax2.set_title("純度")


# ================================================================ §1.4
@demo("1.4A", "力、質量、加速度矩陣與簡正模", pages="pp. 30–34")
def coupled_oscillator_modes(d, m1=1, m2=1, k1=1, k2=1, k12=1):
    m1, m2, k1, k2, k12 = (sp.nsimplify(x) for x in (m1, m2, k1, k2, k12))
    F = d.value("力矩陣 𝓕", SM.force_matrix(k1, k2, k12))
    m = d.value("質量矩陣 m", SM.mass_matrix(m1, m2))
    a = d.value("加速度矩陣 a = m⁻¹𝓕", SM.accel_matrix(m1, m2, k1, k2, k12))
    w2 = d.value("ω²（精確）", sorted(a.eigenvals(), key=lambda z: float(z)))
    wn = d.value("ω", np.sqrt([float(z) for z in w2]))
    wg, E = linalg.eigh(_R(F), _R(m))
    modes = d.value("模態（a 的右本徵向量，行）", E / E[0])
    x1, x2 = sp.symbols("chi_1 chi_2")
    V = (k1 * x1 ** 2 + k2 * x2 ** 2 + k12 * (x1 - x2) ** 2) / 2
    ks = d.value("曲線 k₁₂", np.linspace(0, 2, 41))
    branch = d.value("曲線 ω(k₁₂)", np.array([np.sqrt(np.sort(np.linalg.eigvals(_R(SM.accel_matrix(m1, m2, k1, k2, kk))).real)) for kk in ks]))
    d.say("(1.4.2) 彈簧力 F = −𝓕χ，𝓕 = [[k₁ + k₁₂, −k₁₂], [−k₁₂, k₂ + k₁₂]]；(1.4.3) F = mχ̈，m = diag(m₁, m₂)。")
    d.say("(1.4.4) χ̈ = −aχ，a = m⁻¹𝓕。書上筆誤（p. 32）：標題寫 a = −m⁻¹𝓕，照它算 ω² 會是負的。")
    d.say(f"本徵值 a_j = ω_j²：ω² = {w2}，ω = " + "、".join(f"{x:.4f}" for x in wn) + "。")
    d.say("模態向量：" + "、".join(str(tuple(np.round(modes[:, j], 4))) for j in range(2)) + "（等質量時 (1, 1) 同相、(1, −1) 反相）。")
    d.say("(1.4.18) 𝓕_ij = ∂²V/∂χ_i∂χ_j：力矩陣就是位能的 Hessian（對稱）。")
    d.check("a = m⁻¹𝓕", a, m.inv() * F)
    d.check("ω²：sympy 精確 ＝ scipy 廣義本徵值 eigh(𝓕, m)", [float(z) for z in w2], wg)
    d.check("(1.4.18) 𝓕 = V 的 Hessian（sympy）", sp.hessian(V, (x1, x2)), F)
    d.check_true("照書上的 −m⁻¹𝓕：本徵值全負（不可能是 ω²）", all(float(z) < 0 for z in (-a).eigenvals()))
    if (m1, m2, k1, k2, k12) == (1, 1, 1, 1, 1):
        d.check("場景卡：ω² = 1、3，ω = 1.0000、1.7321", (w2, np.round(wn, 4)), ([1, 3], [1.0, 1.7321]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        t = np.linspace(0, 4 * np.pi, 200)
        for j, (c, ls) in enumerate(((PALETTE[0], "-"), (PALETTE[1], "-"))):
            e = modes[:, j] / np.abs(modes[:, j]).max()
            ax1.plot(t, e[0] * np.cos(wn[j] * t) + 2.6 * (1 - j), color=c, ls="-", label=f"模態 {j + 1}：χ₁")
            ax1.plot(t, e[1] * np.cos(wn[j] * t) + 2.6 * (1 - j), color=c, ls="--", label=f"模態 {j + 1}：χ₂")
        ax1.set_yticks([0, 2.6])
        ax1.set_yticklabels(["模態 2", "模態 1"])
        ax1.set_xlabel("t")
        ax1.legend(fontsize=7, ncol=2, loc="upper right")
        ax1.set_ylim(-1.3, 4.6)
        ax1.set_title("兩個簡正模（實線 χ₁、虛線 χ₂）")
        ax2.plot(ks, branch[:, 0], color=PALETTE[0], label=r"$\omega_1$")
        ax2.plot(ks, branch[:, 1], color=PALETTE[1], label=r"$\omega_2$")
        ax2.plot([float(k12)] * 2, wn, "ko")
        ax2.set_xlabel("耦合彈簧 k₁₂")
        ax2.set_ylabel("頻率 ω")
        ax2.legend()
        ax2.set_title("頻率隨耦合分開")


@demo("1.4A", "不等質量：廣義本徵問題 Fe = ω²me", pages="pp. 33–35")
def unequal_mass_generalized(d, m1=1, m2=2, k1=1, k2=1, k12=1, x0=(1.0, 0.0), t_max=20.0, n=201):
    m1, m2, k1, k2, k12 = (sp.nsimplify(x) for x in (m1, m2, k1, k2, k12))
    F, m = SM.force_matrix(k1, k2, k12), SM.mass_matrix(m1, m2)
    a = d.value("a = m⁻¹𝓕（不對稱）", SM.accel_matrix(m1, m2, k1, k2, k12))
    w2 = d.value("ω²（精確）", sorted(a.eigenvals(), key=lambda z: float(z)))
    Fn, mn = _R(F), _R(m)
    wg, E = linalg.eigh(Fn, mn)
    d.value("E（行 = m-歸一化的模態）", E)
    left = d.value("左本徵向量 Eᵀm（列）", E.T @ mn)
    ts = d.value("t", np.linspace(0, t_max, n))
    x, v, w, _E, q, p = _modal(Fn, mn, x0, (0.0, 0.0), ts)
    d.value("χ(t) 簡正模解", x)
    xn, _v = _ivp(Fn, mn, x0, (0.0, 0.0), ts)
    d.say("質量不等時 a = m⁻¹𝓕 不對稱：左、右本徵向量不同（就像 Fig. 1.2.1 的 bra 與 ket）。")
    d.say(f"(1.4.8b) 改解廣義本徵問題 𝓕e = ω²me：ω² = {w2} = " + "、".join(f"{z:.4f}" for z in wg) + "，ω = " + "、".join(f"{z:.4f}" for z in np.sqrt(wg)) + "。")
    d.say("(1.4.13) ⟨e_j|m|e_k⟩ = δ_jk、⟨e_j|𝓕|e_k⟩ = ω_j²δ_jk；(1.4.14) 1 = Σ|e_i⟩⟨e_i|m（m 加權的完備）。")
    d.say("(1.4.19) q_j = ⟨e_j|m|χ⟩ 各自以 ω_j 振盪；疊回去就是 χ(t)。書上筆誤（p. 34）：(F − a_m m)^ADJ 應為 (F − a_j m)^ADJ。")
    d.check_true("a 不對稱", a != a.T)
    d.check("ω²：sympy 精確 ＝ scipy eigh(𝓕, m)", [float(z) for z in w2], wg)
    d.check("(1.4.13) EᵀmE = 1、Eᵀ𝓕E = diag(ω²)", (E.T @ mn @ E, E.T @ Fn @ E), (np.eye(2), np.diag(wg)))
    d.check("(1.4.14) E Eᵀ m = 1", E @ E.T @ mn, np.eye(2))
    d.check("左本徵向量：(Eᵀm)a = diag(ω²)(Eᵀm)", left @ _R(a), np.diag(wg) @ left)
    d.check("簡正模解 ＝ solve_ivp 數值積分", x, xn, tol=1e-7)
    if (m1, m2, k1, k2, k12) == (1, 2, 1, 1, 1):
        d.check("場景卡：ω² = 0.6340、2.3660，ω = 0.7962、1.5382", (np.round(wg, 4), np.round(np.sqrt(wg), 4)), ([0.634, 2.366], [0.7962, 1.5382]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1, 1.6]})
        for j, c in enumerate((P1_C, P5_C)):
            r_ = E[:, j] / np.linalg.norm(E[:, j])
            l_ = left[j] / np.linalg.norm(left[j])
            _arrow(ax1, r_, KET_C, r"$|e_" + str(j + 1) + r"\rangle$")
            _arrow(ax1, l_, BRA_C, r"$\langle e_" + str(j + 1) + r"|m$")
        t = np.linspace(0, 2 * np.pi, 100)
        ax1.plot(np.cos(t), np.sin(t), color="lightgray")
        ax1.set_aspect("equal")
        ax1.set_xlim(-1.4, 1.4)
        ax1.set_ylim(-1.4, 1.4)
        ax1.set_title("右（青）與左（橘）本徵向量")
        ax2.plot(ts, x[0], color=PALETTE[0], label="χ₁ 簡正模")
        ax2.plot(ts, x[1], color=PALETTE[1], label="χ₂ 簡正模")
        ax2.plot(ts[::10], xn[0][::10], "o", color=PALETTE[0], mfc="none", ms=4, label="solve_ivp")
        ax2.plot(ts[::10], xn[1][::10], "o", color=PALETTE[1], mfc="none", ms=4)
        ax2.set_xlabel("t")
        ax2.set_ylabel("位移")
        ax2.legend(fontsize=7, ncol=3, loc="lower left")
        ax2.set_ylim(-1.5, 1.4)
        ax2.set_title("從 χ = (1, 0) 放手")


@demo("1.4B", "Hamilton 函數與弱耦合的能量交換", pages="pp. 35–37")
def beat_energy_exchange(d, m1=1.0, m2=1.0, k1=1.0, k2=1.0, k12=0.25, x0=(1.0, 0.0), t_max=28.0, n=281):
    Fn = np.array([[k1 + k12, -k12], [-k12, k2 + k12]])
    mn = np.diag([m1, m2])
    ts = d.value("t", np.linspace(0, t_max, n))
    x, v, w, E, q, p = _modal(Fn, mn, x0, (0.0, 0.0), ts)
    d.value("χ(t)", x)
    d.value("ω", w)
    tT = d.value("能量全到 m₂ 的時間 π/(ω₂ − ω₁)", math.pi / (w[1] - w[0]))
    d.value("拍的週期 2π/(ω₂ − ω₁)", 2 * math.pi / (w[1] - w[0]))
    E1 = d.value("E₁(t) = ½m₁v₁² + ½k₁χ₁²", 0.5 * m1 * v[0] ** 2 + 0.5 * k1 * x[0] ** 2)
    E2 = d.value("E₂(t)", 0.5 * m2 * v[1] ** 2 + 0.5 * k2 * x[1] ** 2)
    E12 = 0.5 * k12 * (x[0] - x[1]) ** 2
    Hphys = d.value("H = ½⟨χ̇|m|χ̇⟩ + ½⟨χ|𝓕|χ⟩", 0.5 * np.einsum("it,ij,jt->t", v, mn, v) + 0.5 * np.einsum("it,ij,jt->t", x, Fn, x))
    Hmode = 0.5 * (p ** 2 + (w ** 2)[:, None] * q ** 2).sum(0)
    xn, vn = _ivp(Fn, mn, x0, (0.0, 0.0), ts)
    d.say("(1.4.16) 位能 V = ½⟨χ|𝓕|χ⟩、動能 ½⟨χ̇|m|χ̇⟩；(1.4.19) 換到簡正座標 q_j = ⟨e_j|m|χ⟩：H = ½Σ_j(p_j² + ω_j²q_j²)，互不耦合。")
    d.say(f"弱耦合 k₁₂ = {k12}：ω = {w[0]:.4f}、{w[1]:.4f}，很接近 ⇒ 兩個模態慢慢失相。")
    d.say(f"從 χ = {tuple(x0)} 放手：t = π/(ω₂ − ω₁) = {tT:.2f} 時 χ₁ 的包絡為 0，能量幾乎全在 m₂；{2 * tT:.2f} 回到 m₁。")
    d.say(f"總能量 H = {Hphys[0]:.4f} 守恆；E₁ 與 E₂ 來回交換，耦合彈簧只暫存一點點。")
    d.check("簡正模解 ＝ solve_ivp 數值積分", x, xn, tol=1e-7)
    d.check("物理 H ＝ 簡正模 H = ½Σ(p² + ω²q²)", Hphys, Hmode)
    d.check("H 守恆（數值解算）", 0.5 * np.einsum("it,ij,jt->t", vn, mn, vn) + 0.5 * np.einsum("it,ij,jt->t", xn, Fn, xn), np.full(n, Hphys[0]), tol=1e-8)
    d.check("E₁ + E₂ + 耦合能 = H", E1 + E2 + E12, Hphys)
    if (m1, m2, k1, k2, k12) == (1.0, 1.0, 1.0, 1.0, 0.25):
        d.check("與模組 beat_times 一致", tT, SM.beat_times("beat")[0])
        d.check("與模組 osc_analytic 一致", x, SM.osc_analytic(ts, "beat", x0))
        d.check("場景卡：13.98、27.96", (round(tT, 2), round(2 * tT, 2)), (13.98, 27.96))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(ts, x[0], color=PALETTE[0], lw=1, label="χ₁")
        ax1.plot(ts, x[1], color=PALETTE[1], lw=1, label="χ₂")
        ax1.axvline(tT, color="gray", ls=":")
        ax1.set_xlabel("t")
        ax1.set_ylabel("位移")
        ax1.legend(loc="upper right", ncol=2)
        ax1.set_title("拍：振動來回交換")
        ax2.plot(ts, E1, color=PALETTE[0], label="E₁（m₁ 這邊）")
        ax2.plot(ts, E2, color=PALETTE[1], label="E₂（m₂ 這邊）")
        ax2.plot(ts, Hphys, "k--", label="總能量 H")
        ax2.axvline(tT, color="gray", ls=":")
        ax2.text(tT, Hphys[0] * 1.06, f"t = {tT:.2f}", ha="center", fontsize=8)
        ax2.set_ylim(0, Hphys[0] * 1.45)
        ax2.set_xlabel("t")
        ax2.set_ylabel("能量")
        ax2.legend(loc="upper right", fontsize=7, ncol=3)
        ax2.set_title("能量交換、總和守恆")


@demo("1.4B", "Fig. 1.4.2：彈簧規則 = 位能的 Hessian", pages="pp. 35–36")
def spring_hessian_rule(d, ks=(1.0, 2.0, 1.5), phis=(0.0, 120.0, 225.0), k1=1.0, k2=1.0, k12=1.0):
    chain = [(k1, {0: 1}), (k2, {1: 1}), (k12, {0: 1, 1: -1})]
    Fc = d.value("一維鏈：規則給的 𝓕", SM.spring_force_matrix(chain, 2))
    springs = [(k, {0: math.cos(math.radians(ph)), 1: math.sin(math.radians(ph))}) for k, ph in zip(ks, phis)]
    F2 = d.value("平面：規則給的 𝓕", SM.spring_force_matrix(springs, 2))
    x1, x2 = sp.symbols("chi_1 chi_2")
    V = sum(sp.Float(k) * (sp.Float(c[0]) * x1 + sp.Float(c[1]) * x2) ** 2 for k, c in springs) / 2
    Hs = np.array(sp.hessian(V, (x1, x2)), dtype=float)
    w, U = np.linalg.eigh(F2)
    d.value("主剛度（本徵值）", w)
    d.value("主軸（行）", U)
    d.say("(1.4.18) 𝓕_ij = ∂²V/∂χ_i∂χ_j；Fig. 1.4.2 的目視規則：⟨i|𝓕|j⟩ = Σ_彈簧 k·c_i·c_j（c_i = 彈簧方向在第 i 軸上的投影）。")
    d.say(f"一維鏈：k₁ 只投影到 χ₁、k₂ 只到 χ₂、k₁₂ 的投影 (1, −1) ⇒ 𝓕 = {Fc.tolist()}，與 (1.4.2) 相同。")
    d.say("平面上一個質點、三根彈簧（角度 " + "、".join(f"{p:g}°" for p in phis) + "）：𝓕 = Σk·ĉĉᵀ，主軸方向的剛度 " + "、".join(f"{z:.4f}" for z in w) + "。")
    d.say("書上筆誤（p. 36）：Fig. 1.4.2 的 F₁ 應為 −F₁；χ₂ 係數的第二項應為 k₁′cos φ₂′cos φ₁′。")
    d.check("一維鏈：規則 ＝ (1.4.2) force_matrix", Fc, _R(SM.force_matrix(sp.nsimplify(k1), sp.nsimplify(k2), sp.nsimplify(k12))))
    d.check("平面：規則 ＝ sympy 位能的 Hessian", F2, Hs)
    d.check_true("𝓕 對稱且正定（穩定平衡）", np.allclose(F2, F2.T) and w.min() > 0)
    d.check("跡 = Σk（每根彈簧的 ĉ 長度 1）", float(np.trace(F2)), float(sum(ks)))

    @d.plot(size=(9, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for (k, c), col in zip(springs, PALETTE):
            ax1.plot([0, -1.6 * c[0]], [0, -1.6 * c[1]], color=col, lw=1 + 1.5 * k, label=f"k = {k:g}")
            ax1.plot(-1.6 * c[0], -1.6 * c[1], "s", color="k", ms=6)
        ax1.plot(0, 0, "o", color="k", ms=12)
        for j in range(2):
            _arrow(ax1, 1.0 * U[:, j], PALETTE[3], f"{w[j]:.2f}", lw=1.5)
        ax1.set_aspect("equal")
        ax1.set_xlim(-2, 2)
        ax1.set_ylim(-2, 2)
        ax1.legend(fontsize=7, loc="lower right")
        ax1.set_title("三根彈簧與主軸（紫）")
        g = np.linspace(-1.2, 1.2, 81)
        X, Y = np.meshgrid(g, g)
        Vg = 0.5 * (F2[0, 0] * X ** 2 + 2 * F2[0, 1] * X * Y + F2[1, 1] * Y ** 2)
        cs = ax2.contour(X, Y, Vg, levels=8, cmap="viridis")
        ax2.clabel(cs, fontsize=6)
        for j in range(2):
            ax2.plot([-U[0, j], U[0, j]], [-U[1, j], U[1, j]], color=PALETTE[3], ls="--")
        ax2.set_aspect("equal")
        ax2.set_xlabel("χ₁")
        ax2.set_ylabel("χ₂")
        ax2.set_title(r"位能 $V=\frac{1}{2}\langle\chi|F|\chi\rangle$ 的等高線")


# ================================================================ §1.5
@demo("1.5A", "δ 函數的高斯序列與篩選性質", pages="pp. 37–39")
def delta_sequence_integrals(d, sigmas=(1.0, 0.5, 0.1), x0=0.7):
    res = [SM.delta_integral(s) for s in sigmas]
    vals = d.value("∫δ_σ cos x dx", np.array([r[0] for r in res]))
    d.value("閉式 e^{−σ²/2}", np.array([r[1] for r in res]))
    xs = d.value("曲線 x", np.linspace(-3, 3, 601))
    d.value("曲線 δ_σ(x)", np.array([SM.delta_gauss(xs, s) for s in sigmas]))
    g = np.linspace(-12, 12, 24001)
    area = d.value("∫δ_σ dx（梯形法）", np.array([np.trapz(SM.delta_gauss(g, s), g) for s in sigmas]))
    sift = d.value(f"∫δ_σ(x − {x0}) cos x dx", np.array([integrate.quad(lambda x, s=s: SM.delta_gauss(x - x0, s) * math.cos(x), x0 - 12 * s, x0 + 12 * s)[0] for s in sigmas]))
    d.say("(1.5.2) 連續基底：⟨x|y⟩ = δ(x, y)，∫dy δ(x, y) = 1；(1.5.3b) ⟨x|Ψ⟩ = ∫dy δ(x, y)Ψ(y) = Ψ(x)。")
    d.say("δ 不是普通函數，用高斯序列 δ_σ(x) = e^{−x²/2σ²}/(√(2π)σ) 逼近：面積恆為 1、越來越窄越高。")
    d.say("σ = " + "、".join(f"{s:g}" for s in sigmas) + "：∫δ_σ cos x dx = e^{−σ²/2} = " + "、".join(f"{v:.4f}" for v in vals) + " → cos 0 = 1。")
    d.say(f"篩選：∫δ_σ(x − {x0}) cos x dx = cos({x0})·e^{{−σ²/2}} → cos({x0}) = {math.cos(x0):.4f}；(1.5.4b) 1 = ∫dy |y⟩⟨y|。")
    d.check("quad 數值積分 ＝ 閉式 e^{−σ²/2}", vals, [r[1] for r in res], tol=1e-9)
    d.check("面積 = 1（梯形法）", area, np.ones(len(sigmas)), tol=1e-6)
    d.check("篩選性質的閉式 cos(x₀)e^{−σ²/2}", sift, [math.cos(x0) * math.exp(-s * s / 2) for s in sigmas], tol=1e-9)
    if tuple(sigmas) == (1.0, 0.5, 0.1):
        d.check("場景卡：0.6065、0.8825、0.9950", np.round(vals, 4), [0.6065, 0.8825, 0.995])

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for s, c in zip(sigmas, PALETTE):
            ax1.plot(xs, SM.delta_gauss(xs, s), color=c, label=f"σ = {s:g}")
        ax1.plot(xs, np.cos(xs), "k--", lw=1, label="cos x")
        ax1.set_xlabel("x")
        ax1.set_ylabel(r"$\delta_\sigma(x)$")
        ax1.legend()
        ax1.set_title("越窄越高，面積恆為 1")
        sg = np.logspace(-2, 0.5, 80)
        ax2.semilogx(sg, np.exp(-sg ** 2 / 2), color=PALETTE[3], label=r"$e^{-\sigma^2/2}$")
        ax2.semilogx(sigmas, vals, "ko", label="quad 積分")
        ax2.axhline(1, color="gray", ls=":")
        ax2.set_xlabel("σ")
        ax2.set_ylabel(r"$\int\delta_\sigma(x)\cos x\,dx$")
        ax2.legend(loc="lower left")
        ax2.set_title("σ → 0 時趨於 cos 0 = 1")


@demo("1.5B", "平面波基底的正交與完備", pages="pp. 39–40")
def fourier_completeness(d, N=8, k=1, Ks=(2, 5, 12)):
    F = d.value("Fourier 矩陣 ⟨x_j|k⟩", SM.fourier_matrix(N))
    D1 = SM.d1_matrix(N)
    Dk = d.value("F†D₁F", F.conj().T @ D1 @ F)
    h = 2 * math.pi / N
    kk = np.arange(N)
    exact = 1j * np.sin(kk * h) / h
    d.value("D₁ 的本徵值 i sin(kh)/h", exact)
    lam = d.value(f"k = {k}：N = {N}、32 的本徵值", (SM.d1_eigen(N, k), SM.d1_eigen(32, k)))
    xs = d.value("曲線 x", np.linspace(-math.pi, math.pi, 801))
    dirich = d.value("Dirichlet 核 D_K(x)", np.array([sum(np.exp(1j * q * xs) for q in range(-K, K + 1)).real / (2 * math.pi) for K in Ks]))
    d.say("(1.5.6) 平面波 ⟨x|k⟩ = e^{ikx}/√(2π)；離散版 ⟨x_j|k⟩ = e^{2πijk/N}/√N 組成的 F 是么正矩陣：Fourier 就是換基底。")
    d.say("F†F = 1 是平面波的正交歸一，FF† = 1 是完備（(1.5.4b) 1 = Σ|k⟩⟨k| 的離散版）。")
    d.say(f"週期中央差分 D₁ 在平面波基底是對角的：F†D₁F = diag(i sin(kh)/h)；k = {k}：N = {N} 得 {lam[0].imag:.4f}i、N = 32 得 {lam[1].imag:.4f}i → i。")
    d.say("完備性截到 |k| ≤ K：Σ e^{ik(x−y)}/2π = Dirichlet 核，面積 1、峰高 (2K+1)/2π，K → ∞ 時趨於 δ(x − y)。")
    off = Dk - np.diag(np.diag(Dk))
    d.check("F†F = 1、FF† = 1", (F.conj().T @ F, F @ F.conj().T), (np.eye(N), np.eye(N)))
    d.check("F†D₁F 的非對角元 = 0", float(np.abs(off).max()), 0.0, tol=1e-12)
    d.check("對角元 ＝ 公式 i sin(kh)/h", np.diag(Dk), exact, tol=1e-12)
    d.check("本徵值集合 ＝ numpy eigvals(D₁)", np.sort(np.linalg.eigvals(D1).imag), np.sort(exact.imag), tol=1e-10)
    d.check("Dirichlet 核：面積 = 1、峰高 (2K+1)/2π", ([np.trapz(dk, xs) for dk in dirich], dirich[:, 400]), ([1.0] * len(Ks), [(2 * K + 1) / (2 * math.pi) for K in Ks]), tol=1e-6)
    if (N, k) == (8, 1):
        d.check("場景卡：0.9003i、0.9936i", (round(lam[0].imag, 4), round(lam[1].imag, 4)), (0.9003, 0.9936))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for K, dk, c in zip(Ks, dirich, PALETTE):
            ax1.plot(xs, dk, color=c, lw=1.2, label=f"K = {K}")
        ax1.set_xlabel("x − y")
        ax1.set_ylabel(r"$D_K$")
        ax1.legend()
        ax1.set_title("截斷的完備和 → δ")
        ks_ = np.arange(-(N // 2) + 1, N // 2 + 1)
        ax2.plot(ks_, np.sin(ks_ * h) / h, "o", color=PALETTE[0], label=f"差分 N = {N}")
        kf = np.linspace(-N / 2, N / 2, 200)
        ax2.plot(kf, kf, "k--", lw=1, label=r"連續 $d/dx$：$ik$")
        ax2.plot(kf, np.sin(kf * h) / h, color=PALETTE[0], lw=0.8)
        ax2.set_xlabel("波數 k")
        ax2.set_ylabel(r"$\mathrm{Im}$ 本徵值")
        ax2.legend()
        ax2.set_title(r"$D_1$ 的本徵值（純虛）")


@demo("1.5C", "微分算子的共軛與 δ′ 的符號", pages="p. 40")
def adjoint_differential_operator(d, N=64, sigma=0.1, seed=2):
    mu = lambda x: 1 + 0.3 * np.cos(x) + 0.2j * np.sin(x)  # noqa: E731
    nu = lambda x: 0.5 * np.sin(2 * x) + 0.1j  # noqa: E731
    lam = lambda x: np.cos(x) + 0j  # noqa: E731
    Mdag, formula = SM.adjoint_fd(mu, nu, lam, N)
    D1, D2 = SM.d1_matrix(N), SM.d2_matrix(N)
    x = np.arange(N) * 2 * math.pi / N
    M = np.diag(mu(x)) @ D2 + np.diag(nu(x)) @ D1 + np.diag(lam(x))
    rng = np.random.default_rng(seed)
    f, g = rng.normal(size=N) + 1j * rng.normal(size=N), rng.normal(size=N) + 1j * rng.normal(size=N)
    lhs, rhs = np.vdot(g, M @ f), np.vdot(formula @ g, f)
    d.value("⟨g|Mf⟩、⟨M†g|f⟩", (lhs, rhs))
    dy, dx = d.value("(∫f ∂_yδ, ∫f ∂_xδ)（f = sin、x = 0）", SM.delta_deriv_integrals(sigma))
    ev1 = d.value("D₁ 的本徵值", np.linalg.eigvals(D1))
    ev2 = d.value("D₂ 的本徵值", np.linalg.eigvalsh(D2))
    xs = d.value("曲線 x", np.linspace(-0.5, 0.5, 401))
    d.value("曲線 ∂_xδ_σ(x)", -xs / sigma ** 2 * SM.delta_gauss(xs, sigma))
    d.say("(1.5.7) M f = μf'' + νf' + λf；(1.5.9) ⟨x|M|y⟩ = μ(x)∂²_xδ(x,y) + ν(x)∂_xδ(x,y) + λ(x)δ(x,y)（導數對第一個變數）。")
    d.say("(1.5.11) ⟨x|M†|y⟩ = ⟨y|M|x⟩*，分部積分得 (1.5.12) M†f = (μ*f)'' − (ν*f)' + λ*f。")
    d.say(f"有限差分（N = {N}，週期邊界）：D₂ 對稱、D₁ 反對稱 ⇒ M† 正好是 D₂diag(μ*) − D₁diag(ν*) + diag(λ*)；(d/dx)† = −d/dx，−i d/dx 是 Hermitian。")
    d.say(f"書上筆誤 (1.5.10)：∫dy f(y)∂_yδ(x,y) = −f'(x)，對 x 微分才是 +f'(x)；σ = {sigma}、f = sin：{dy:.4f} 對 {dx:.4f}。")
    d.check("(1.5.12) 轉置共軛 ＝ 公式矩陣", Mdag, formula)
    d.check("⟨g|Mf⟩ = ⟨M†g|f⟩（隨機向量）", lhs, rhs, tol=1e-10)
    d.check_true("D₁ᵀ = −D₁、D₂ᵀ = D₂", np.allclose(D1.T, -D1) and np.allclose(D2.T, D2))
    d.check("D₁ 本徵值純虛（−iD₁ Hermitian）", float(np.abs(ev1.real).max()), 0.0, tol=1e-10)
    d.check("δ′ 積分 ＝ ∓e^{−σ²/2}·cos 0", (dy, dx), (-math.exp(-sigma ** 2 / 2), math.exp(-sigma ** 2 / 2)), tol=1e-9)
    if sigma == 0.1:
        d.check("場景卡：−0.9950、+0.9950", (round(dy, 4), round(dx, 4)), (-0.995, 0.995))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(xs, -xs / sigma ** 2 * SM.delta_gauss(xs, sigma) / 60, color=PALETTE[0], label=r"$\partial_x\delta_\sigma(x)$（縮小 60 倍）")
        ax1.plot(xs, np.sin(xs), color=PALETTE[1], label="f = sin x")
        ax1.set_xlabel("x")
        ax1.legend(fontsize=7, loc="upper left")
        ax1.set_title(f"σ = {sigma}：" + r"$\int f\partial_x\delta$" + f" = {dx:+.4f}，" + r"$\int f\partial_y\delta$" + f" = {dy:+.4f}", fontsize=9)
        ax2.plot(ev1.real, ev1.imag, "o", color=PALETTE[0], ms=4, label=r"$D_1$（反 Hermitian：純虛）")
        ax2.plot(ev2 / 100, np.zeros_like(ev2), "s", color=PALETTE[1], ms=3, label=r"$D_2$（Hermitian：實，÷100）")
        ax2.axhline(0, color="k", lw=0.6)
        ax2.axvline(0, color="k", lw=0.6)
        ax2.set_xlabel("實部")
        ax2.set_ylabel("虛部")
        ax2.legend(fontsize=7, loc="lower left")
        ax2.set_title(f"差分矩陣的本徵值（N = {N}）")


@demo("1.5D", "預解式的部分分式與幾何級數", pages="p. 41")
def resolvent_partial_fractions(d, M=MB, lam=3, lam_series=(8.0, 6.0), n_terms=80):
    Ms = _S(M)
    n = Ms.shape[0]
    adjL, S = SM.resolvent_adj(Ms)
    d.value("adj(λ1 − M)", adjL)
    d.value("S(λ)", S)
    P = SM.projectors(Ms)
    eigs = sorted(P)
    Q = adjL / S
    pf = sum((P[e] / (LAM - e) for e in eigs), sp.zeros(n))
    Q3 = d.value(f"Q_{lam}", SM.resolvent(Ms, lam))
    Mn = _R(Ms)
    errs = {}
    for ls in lam_series:
        exact = np.linalg.inv(ls * np.eye(n) - Mn)
        part, term, e_ = np.zeros((n, n)), np.eye(n) / ls, []
        for _k in range(n_terms):
            part = part + term
            term = term @ Mn / ls
            e_.append(np.abs(part - exact).max())
        errs[ls] = np.array(e_)
    d.value("幾何級數部分和的誤差", errs)
    rs = d.value("曲線 λ", np.linspace(float(min(eigs)) - 2, float(max(eigs)) + 2, 401))
    d.say("(1.5.13) 預解式 Q_λ(M) = (λ1 − M)⁻¹ = (1/λ)(1 + M/λ + M²/λ² + …)，|λ| 大於所有 |ε| 時收斂。")
    d.say(f"(1.5.16) Q_λ = adj(λ1 − M)/det(λ1 − M) = {adjL.tolist()} / ({S})。")
    d.say("部分分式：Q_λ = " + " + ".join(f"P_{e}/(λ − {e})" for e in eigs) + "——極點就是本徵值，留數就是投影算符。")
    d.say(f"λ = {lam}：Q = {Q3.tolist()}" + ("＝ P₁/2 − P₅/2。" if _is(Ms, MB) and lam == 3 else "。"))
    d.say("幾何級數的誤差按 (ε_max/λ)^n 遞減：λ = " + "、".join(f"{ls:g}" for ls in lam_series) + "。")
    d.check("(1.5.16) Q(λ1 − M) = 1（符號 λ）", sp.simplify(Q * (LAM * sp.eye(n) - Ms)), sp.eye(n))
    d.check("部分分式 ΣP_j/(λ − ε_j) = adj/S", sp.simplify(pf - Q), sp.zeros(n))
    d.check(f"Q_{lam} ＝ numpy inv", _R(Q3), np.linalg.inv(lam * np.eye(n) - Mn))
    d.check(f"幾何級數 {n_terms} 項收斂到 inv（λ = {lam_series[0]:g}）", errs[lam_series[0]][-1], 0.0, tol=1e-10)
    if _is(Ms, MB) and lam == 3:
        d.check("場景卡：Q₃ = −¼[[1,1],[3,−1]] = P₁/2 − P₅/2", _hs([Q3, Q3]), _hs([-sp.Matrix([[1, 1], [3, -1]]) / 4, P[1] / 2 - P[5] / 2]))

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        vals = np.array([np.linalg.inv(r * np.eye(n) - Mn) if min(abs(r - float(e)) for e in eigs) > 0.04 else np.full((n, n), np.nan) for r in rs])
        for i in range(n):
            for j in range(n):
                ax1.plot(rs, vals[:, i, j], lw=1.2, label=f"$Q_{{{i + 1}{j + 1}}}$")
        for e in eigs:
            ax1.axvline(float(e), color="gray", ls=":")
        ax1.set_ylim(-4, 4)
        ax1.set_xlabel("實的 λ")
        ax1.set_ylabel("矩陣元")
        ax1.legend(fontsize=7, ncol=2)
        ax1.set_title("極點 = 本徵值")
        nn = np.arange(1, n_terms + 1)
        big = max(abs(float(e)) for e in eigs)
        for ls, c in zip(lam_series, PALETTE):
            ax2.semilogy(nn, np.maximum(errs[ls], 1e-17), color=c, label=f"λ = {ls:g}")
            ax2.semilogy(nn, (big / ls) ** nn, color=c, ls=":", lw=1)
        ax2.set_xlabel("項數 n")
        ax2.set_ylabel("誤差")
        ax2.legend(title="點線：(5/λ)^n" if _is(Ms, MB) else None, fontsize=7, title_fontsize=7)
        ax2.set_title("(1.5.13) 幾何級數")


@demo("1.5D", "圍道積分取出投影算符；Jordan 的冪零", pages="pp. 41–42")
def contour_integral_projectors(d, M=MB, radius=1.0, n=64, J=JORDAN):
    Ms, Js = _S(M), _S(J)
    k = Ms.shape[0]
    P = SM.projectors(Ms)
    eigs = sorted(P)
    C = d.value("繞每個本徵值的 (1/2πi)∮dλ/(λ − M)", {e: SM.contour(Ms, float(e), radius, n=n) for e in eigs})
    cen = (float(eigs[0]) + float(eigs[-1])) / 2
    R = (float(eigs[-1]) - float(eigs[0])) / 2 + radius
    one = d.value("兩個都繞", SM.contour(Ms, cen, R, n=n))
    lamM = d.value("乘 λ：(1/2πi)∮λ dλ/(λ − M)", SM.contour(Ms, cen, R, f=lambda z: z, n=n))
    lam2 = SM.contour(Ms, cen, R, f=lambda z: z * z, n=n)
    book = d.value("書上 (1.5.20) 第一行：Σλ_a∮λ/(λ − M)", sum(float(e) * SM.contour(Ms, float(e), radius, f=lambda z: z, n=n) for e in eigs))
    PN = d.value("Jordan：(P, N) 繞每個本徵值", {e: SM.contour_PN(Js, float(e), 0.5, n=n) for e in SM.distinct_eigs(Js)})
    recon = sum(float(e) * PN[e][0] + PN[e][1] for e in PN)
    ns = d.value("點數 n", np.arange(4, 41, 2))
    errs = d.value("誤差 vs 點數", np.array([np.abs(SM.contour(Ms, float(eigs[0]), radius, n=int(m)) - _N(P[eigs[0]])).max() for m in ns]))
    d.say("(1.5.15) f(M) = (1/2πi)∮f(λ)(λ1 − M)⁻¹dλ；(1.5.18) 只繞一個本徵值的小圓 → 那個投影算符。")
    d.say(f"梯形法 {n} 點、半徑 {radius:g}：繞 " + "、".join(str(e) for e in eigs) + " 得 " + "、".join(f"P_{e}" for e in eigs) + "（誤差 < 1e−12）；兩個都繞 → 1 (1.5.17)；乘 λ → M (1.5.19)。")
    d.say("書上筆誤 (1.5.20) 第一行多乘了 λ_a：照印得 P₁ + 25P₅ = M²；末行 Σ(P + N) 應為 Σ(λ_aP_a + N_a)。" if _is(Ms, MB) else "書上 (1.5.20) 第一行多乘了 λ_a，得到 M² 而不是 M。")
    d.say("不可對角化的 J = [[2,1,0],[0,2,0],[0,0,3]]：繞 2 得 P = diag(1,1,0)、N = (1/2πi)∮(λ − 2)dλ/(λ − J) = e₁₂（N² = 0）；J = Σ(λ_aP_a + N_a)。")
    d.check("繞各本徵值 ＝ 代數的 P_j（Hamilton–Cayley 法）", np.array([C[e] for e in eigs]), np.array([_N(P[e]) for e in eigs]), tol=1e-12)
    d.check("(1.5.17) 兩個都繞 = 1、(1.5.19) 乘 λ = M、(1.5.14) 乘 λ² = M²", (one, lamM, lam2), (np.eye(k), _N(Ms), _N(Ms * Ms)), tol=1e-10)
    d.check("書上第一行照印 = M²（筆誤）", book, _N(Ms * Ms), tol=1e-10)
    d.check("Jordan：Σ(λ_aP_a + N_a) = J", recon, _N(Js), tol=1e-10)
    if _is(Js, JORDAN):
        d.check("Jordan：P₂ = diag(1,1,0)、N₂ = e₁₂、N₂² = 0", (PN[2][0], PN[2][1], PN[2][1] @ PN[2][1]),
                (np.diag([1.0, 1, 0]), np.array([[0, 1.0, 0], [0, 0, 0], [0, 0, 0]]), np.zeros((3, 3))), tol=1e-12)
        d.check("書上末行 Σ(P + N) = 1 + e₁₂ ≠ J", sum(PN[e][0] + PN[e][1] for e in PN), np.eye(3) + np.array([[0, 1.0, 0], [0, 0, 0], [0, 0, 0]]), tol=1e-10)

    @d.plot(size=(9, 3.8))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        t = np.linspace(0, 2 * np.pi, 120)
        for e, c in zip(eigs, (P1_C, P5_C)):
            ax1.plot(float(e) + radius * np.cos(t), radius * np.sin(t), color=c, label=f"繞 {e} → P")
            ax1.plot(float(e), 0, "x", color="k", ms=9, mew=2)
        ax1.plot(cen + R * np.cos(t), R * np.sin(t), "k--", lw=1, label="都繞 → 1")
        ax1.set_aspect("equal")
        ax1.set_xlabel(r"$\mathrm{Re}\,\lambda$")
        ax1.set_ylabel(r"$\mathrm{Im}\,\lambda$")
        ax1.legend(fontsize=7, loc="upper right")
        ax1.set_ylim(-R - 0.5, R + 1.8)
        ax1.set_title("圍道與極點（×）")
        ax2.semilogy(ns, np.maximum(errs, 1e-17), "o-", color=PALETTE[3])
        ax2.set_xlabel("梯形法點數 n")
        ax2.set_ylabel(f"誤差（繞 {eigs[0]}）")
        ax2.set_title("對解析函數指數收斂")
