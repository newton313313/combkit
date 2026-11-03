# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch5.py 複製；請改 harter_sym 那份再同步。
r"""
ch5.py —— 第 5 章 Representations of Continuous Rotation Groups and Applications 的演示（34 個）

（相對路徑以 C:\mypython\manim\projects\harter_sym\ 為基準；數學模組 codes\utils\sym_rot.py，式子與筆誤見 ref\md\ch05_formulas.md，
 場景卡見 notes\plan_ch05.md §6。角度一律用度（球諧的 θ, φ 代入時用弧度）；ħ = 1。）

orthogonal_groups_o3_o2           —— §5.1  —— O3：det = ±1、反演 I、i_z = 繞 z 180°；O2 的轉動與鏡射；O_n 的參數個數 n(n−1)/2
o2_dinfh_irreps                   —— §5.2  —— R2 的 e^{imφ}、駐波基底 (5.2.3)、O2 表與 D∞h 特徵標（向量、二次式的跡核對）
euler_angle_cranks                —— §5.3A —— Euler (50°,60°,70°)：實驗室 z、y、z 曲柄 ＝ 本體 z̄、ȳ、z̄ 曲柄（次序相反）、曲柄路徑
darboux_axis_angle                —— §5.3B —— (50,60,70) → [80°, 33.69°, 128.68°]（(5.3.8)）：閉式、本徵向量、Rodrigues、五個曲柄
darboux_720_sequence              —— §5.3B —— Fig. 5.3.5 的 12 張照片、γ − α = 20°、720° 才回原處、(5.3.9) 的雙值
hamilton_slide_rule               —— §5.3C —— 先 R_x(90°) 再 R_y(90°) ＝ 繞 (1,1,−1)/√3 轉 120°：半角弧 45° + 45° → 60°；(5.3.10)
generators_spectral_exp           —— §5.4A —— 𝒢x, 𝒢y, 𝒢z 的 Lie 代數、e^{ω𝒢z} ＝ 譜分解 (5.4.7) ＝ lim(1 + ω𝒢z/n)ⁿ
small_rotation_commutator         —— §5.4A —— 四個小轉動不閉合（Fig. 5.4.2）：精確 −6.31° vs 二階 −ε² = −6.37°
generator_differential_operators  —— §5.4B —— J_k = (1/i)(x∂y − y∂x)…：[J_x, J_y] = iJ_z（sympy）、J = i𝒢、轉一點點的函數
angular_momentum_matrices         —— §5.4C —— (5.4.25) 的 J_x, J_y, J_z（j = ½…2）、書上 j = 2 的筆誤、向量錐角（Fig. 5.4.4）
wigner_d_three_ways               —— §5.4D —— d^j(β)：Wigner 公式 ＝ e^{−iβJy} ＝ Schwinger 振子；更正的 (5.4.35) 與照印不正交
spinor_ray_sign                   —— §5.4D —— 𝒟^{1/2}(360°) = −1、射線表示、更正的 (5.4.46)、圓向量基底 T†RT = 𝒟¹、χ^j(ω) 到 720°
quaternion_spinor_product         —— §5.5A —— (5.5.1)–(5.5.2) Euler ↔ 軸角、q_k = iσ_k、Pauli 恆等式、(5.5.10) 乘積、四元數分量對 ω
spin_j_polarization               —— §5.5B —— Stern–Gerlach：j = 2 的通道機率對 β、j = 6 的振幅、j = 20 的 ⟨m'⟩ 與寬度、古典錐 (5.5.17)
rotor_level_ladders               —— §5.5C —— 球形、長形、扁形陀螺與 Zeeman、Stark 能階（Fig. 5.5.7）：公式 ＝ |J m n⟩ 數值對角化
asymmetric_rotor                  —— §5.5C —— 不對稱陀螺 (5.5.53)–(5.5.54)、習題 5.5.4(c) 的閉式、長形 ↔ 扁形相關圖
spherical_harmonics_from_D        —— §5.5D —— Y^ℓ_m ＝ 𝒟^{ℓ*}_{m0}（(5.5.65)）＝ scipy、正交歸一、轉過的球諧 (5.5.70a)
addition_theorem                  —— §5.5D —— 加法定理 (5.5.75)：ℓ = 3、(40°,30°)、(70°,100°) 兩邊都 −0.4457
euler_angle_velocities            —— §5.5E —— 角速度 ω = α̇ẑ + β̇ŷ' + γ̇z̄（(5.5.77)–(5.5.82)）＝ ṘRᵀ、本體分量、(5.5.85)
o3_to_oh_correlation              —— §5.6A —— 𝒟^ℓ ↓ O（(5.6.5)，ℓ = 0…12）：特徵標公式 ＝ 模組 ＝ 書上；每 12 重複 (5.6.6)
d_orbital_cubic_states            —— §5.6B —— d 軌域的 T2、E 態（陪集代表 ＝ 24 項投影 ＝ 書上）＝ yz, xz, xy, 2z²−x²−y², x²−y²
cubic_invariant_count             —— §5.6C —— 立方不變多項式個數 (5.6.20)：1,1,2,3,4,5,7,8,10 ＝ Molien 級數；第一個 A1u 在 ℓ = 9
octahedral_multipole_expansion    —— §5.6D —— 六個電荷的多極係數 6、7/2、√70/4（(5.6.26)–(5.6.28) 更正）、差 ∝ r⁶、(5.6.29)
sf6_cluster_levels                —— §5.6E —— SF6 離心扭曲 (5.6.30)：J = 2、3 的能階、J = 20 的 17 條與能階叢、助記輪次序
o3_to_d6_correlation              —— §5.6F —— 𝒟^ℓ ↓ D6（(5.6.37)）：m 規則、書上表、助記輪 J = 8、𝒟^N(0 180° 0) (5.6.40)
d6_spin_algebra                   —— §5.7A —— D6 的射線代數：(5.7.1)–(5.7.4) 帶號乘法表、類代數 (5.7.10)、冪等元 (5.7.11)、特徵標
d6_half_integer_correlation       —— §5.7A —— 𝒟^j ↓ D6（j 半整數，更正的 (5.7.14)）：特徵標 ＝ m 規則 ＝ 助記輪；週期 6
dn_ray_representations            —— §5.7B —— D2 的四元數代數 (5.7.17)–(5.7.19)、C_n 的自旋特徵標（−1 的 n 次方根）、D_n 的射線 irreps
octahedral_spin_algebra           —— §5.7C —— O 的射線代數 (5.7.21)–(5.7.25)：c_r² = 8 + 2c_r 等、E1, E2, G；𝒟^j ↓ O（(5.7.26) 更正）
kepler_runge_lenz                 —— §5.8A —— Kepler 軌道上 Runge–Lenz 向量守恆、ε² = 1 + 2HL²/k²m = 0.2809、(5.8.6)、(5.8.8) 更正
r4_coulomb_degeneracy             —— §5.8A —— R4 的 Lie 代數 (5.8.12)–(5.8.20)、M, N 兩個 R3、K·L = 0 ⇒ E_n = −1/2n²、簡併 n²
oscillator_u3_shells              —— §5.8B —— 三維振子：簡併 (N+1)(N+2)/2、ℓ = N, N−2, …、𝓔_ij 的交換子、殼層 2,8,20,40,70 vs 2,10,28,60
su3_roots_weights                 —— §5.8B —— SU(3) 的根 (5.8.41)–(5.8.43) 正六邊形、權圖 𝒟^{21}（15 維）＝ 半標準 Young 表
appendix_e_ladder                 —— App.E —— 由 [J3, J±] = ±J±、[J+, J−] = 2J3 推出 J± 的矩陣元 (E.17) 與 m 的範圍
"""
from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.spatial.transform import Rotation
from scipy.special import comb, eval_legendre, lpmv

from .core import PALETTE, demo, load

RT = load("sym_rot")

SECTIONS = [
    ("5.1", "Basic Theory of Orthogonal Groups O2 and O3"),
    ("5.2", "Representations of R2, O2, and Related Symmetry Groups"),
    ("5.3A", "Euler Angles"),
    ("5.3B", "Darboux or ω-Axis Angles"),
    ("5.3C", "Hamilton's Rules and the Rotational Slide Rule"),
    ("5.4A", "Generators and Infinitesimal Rotations"),
    ("5.4B", "Physical Interpretation of Generators"),
    ("5.4C", "Irreps of Angular-Momentum and Generator Operators"),
    ("5.4D", "Irreducible Representations of Rotation Operators"),
    ("5.5A", "D^1/2 Spinor Representations and Hamilton's Turns"),
    ("5.5B", "Spin-j Polarization Experiments"),
    ("5.5C", "Symmetry Analysis of Quantum Rotors"),
    ("5.5D", "Spherical Harmonics and Rotational Wave Functions"),
    ("5.5E", "Explicit Relations for Rotation Operators and Generators"),
    ("5.6A", "Cubic Symmetry Correlations O3 ⊃ Oh"),
    ("5.6B", "Cubic Eigenstates and Wave Functions"),
    ("5.6C", "Multipole Functions and Polynomials"),
    ("5.6D", "Multipole Expansions"),
    ("5.6E", "Level Splitting for Molecular Rotors"),
    ("5.6F", "R3 ⊃ D6 Correlations and Level Splitting"),
    ("5.7A", "Ray Representations of D6"),
    ("5.7B", "Ray Representations of Other Dn Groups"),
    ("5.7C", "Ray Representations of Octahedral Symmetry"),
    ("5.8A", "The Coulomb Symmetry (R4)"),
    ("5.8B", "The Harmonic Oscillator Symmetry (U3)"),
    ("App.E", "Derivation of Angular-Momentum Representations"),
]

# ---------------------------------------------------------------- 本章的小工具
DEG = math.pi / 180
SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)
PAULI3 = (SX, SY, SZ)
# O 的類：1、r（120°，8 個）、R²（180°，3 個）、R（90°，6 個）、i（180°，6 個）；特徵標（列 A1 A2 E T1 T2）
O_SIZES = np.array([1, 8, 3, 6, 6], float)
O_ANGLES = [0, 120, 180, 90, 180]
O_NAMES = ["A_1", "A_2", "E", "T_1", "T_2"]
O_CHARS = np.array([[1, 1, 1, 1, 1], [1, 1, 1, -1, -1], [2, -1, 2, 0, 0], [3, 0, -1, 1, -1], [3, 0, -1, -1, 1]], float)
IRC = {"A_1": PALETTE[0], "A_2": PALETTE[1], "E": PALETTE[2], "T_1": PALETTE[3], "T_2": PALETTE[4],
       "B_1": PALETTE[5], "B_2": PALETTE[6], "E_1": PALETTE[2], "E_2": PALETTE[4], "E_3": PALETTE[3], "G": PALETTE[1]}
BODY = ("#d62728", "#2ca02c", "#1f77b4")      # x̄ 紅、ȳ 綠、z̄ 藍


def _n(M, dtype=complex):
    """sympy 矩陣 → numpy。"""
    return np.array(M, dtype=dtype)


def _ms(j):
    jf = float(j)
    return np.arange(jf, -jf - 0.5, -1.0)


def _jm(j) -> dict:
    """自建 (5.4.21)–(5.4.25)：基底 m = j…−j，J+|m⟩ = √((j−m)(j+m+1))|m+1⟩。"""
    ms, jf = _ms(j), float(j)
    n = len(ms)
    Jp = np.zeros((n, n), complex)
    for k in range(1, n):
        Jp[k - 1, k] = math.sqrt((jf - ms[k]) * (jf + ms[k] + 1))
    Jm = Jp.conj().T
    return {"Jx": (Jp + Jm) / 2, "Jy": (Jp - Jm) / 2j, "Jz": np.diag(ms).astype(complex), "Jp": Jp, "Jm": Jm}


def _comm(A, B):
    return A @ B - B @ A


def _group(ev, tol=1e-7) -> list:
    """本徵值 → [(能量, 簡併)]（由低到高）。"""
    out = []
    for e in np.sort(np.real(np.asarray(ev))):
        if out and abs(e - out[-1][0]) < tol:
            out[-1][1] += 1
        else:
            out.append([float(e), 1])
    return [(e, k) for e, k in out]


def _chi(j, w) -> float:
    """Tr 𝒟^j(ω) = sin((j+½)ω)/sin(ω/2)（(5.6.4)；ω 度；sin(ω/2) = 0 時取極限）。"""
    jf, w = float(j), w * DEG
    s = math.sin(w / 2)
    if abs(s) < 1e-12:
        return (2 * jf + 1) * math.cos((jf + 0.5) * w) / math.cos(w / 2)
    return math.sin((jf + 0.5) * w) / s


def _ylm(l, m, th, ph):
    """自建球諧（scipy lpmv 含 Condon–Shortley 號）。"""
    am = abs(m)
    N = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - am) / math.factorial(l + am))
    y = N * lpmv(am, l, np.cos(th)) * np.exp(1j * am * np.asarray(ph))
    return y if m >= 0 else (-1) ** am * np.conj(y)


def _axis_angle(R):
    """3×3 轉動 → (軸, 角度)；角度在 [0, 180]。"""
    w = math.degrees(math.acos(np.clip((np.trace(R) - 1) / 2, -1, 1)))
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    return v / np.linalg.norm(v), w


def _rodrigues(n, w):
    n = np.asarray(n, float) / np.linalg.norm(n)
    K = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    w = w * DEG
    return np.eye(3) + math.sin(w) * K + (1 - math.cos(w)) * K @ K


def _quat(U):
    """SU(2) 矩陣 U = q0·1 − i q⃗·σ → (q0, qx, qy, qz)。"""
    return np.array([(np.trace(U) / 2).real] + [(0.5j * np.trace(U @ s)).real for s in PAULI3])


def _arc(u, v, n=40):
    u, v = np.asarray(u, float), np.asarray(v, float)
    u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
    a = math.acos(np.clip(u @ v, -1, 1))
    if a < 1e-9:
        return np.array([u] * n)
    t = np.linspace(0, 1, n)[:, None]
    return (np.sin((1 - t) * a) * u + np.sin(t * a) * v) / math.sin(a)


def _sphere(ax, lim=1.05):
    u, v = np.linspace(0, 2 * np.pi, 25), np.linspace(0, np.pi, 13)
    ax.plot_wireframe(np.outer(np.cos(u), np.sin(v)), np.outer(np.sin(u), np.sin(v)), np.outer(np.ones_like(u), np.cos(v)),
                      color="gray", lw=0.3, alpha=0.3)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")


def _o_freq(l) -> tuple:
    """自建：(5.6.1) 用 O 的特徵標表與 χ^ℓ(ω)。"""
    chis = np.array([_chi(l, w) for w in O_ANGLES])
    return tuple(int(round(x)) for x in O_CHARS @ (O_SIZES * chis) / 24)


def _regular(alg) -> dict:
    """射線代數的（帶號）左正則表示 L_g e_x = s e_{gx}。"""
    idx = {g: k for k, g in enumerate(alg.names)}
    L = {}
    for g in alg.names:
        M = np.zeros((alg.order, alg.order))
        for x in alg.names:
            s, y = alg.mul(g, x)
            M[idx[y], idx[x]] = s
        L[g] = M
    return L


def _op(L, coeffs: dict):
    return sum(float(c) * L[g] for g, c in coeffs.items())


def _d6tex(g: str) -> str:
    if g.startswith("p"):
        return r"\rho_" + g[1] + ("'" if g.endswith("'") else "")
    return g.replace("^", "^{") + ("}" if "^" in g else "")


def _stacked(ax, xs, table, names, dims=None, xlabel="ℓ"):
    bottom = np.zeros(len(xs))
    for k, nm in enumerate(names):
        h = np.array([row[k] * (dims[k] if dims else 1) for row in table], float)
        ax.bar(xs, h, bottom=bottom, color=IRC.get(nm, PALETTE[k % 10]), label=f"${nm}$", width=0.8)
        bottom += h
    ax.set_xlabel(xlabel)
    ax.legend(ncol=3, loc="upper left")


# ================================================================ §5.1–5.2
@demo("5.1", "正交群 O3 與 O2：det = ±1、反演、鏡射與參數個數", pages="pp. 315–321")
def orthogonal_groups_o3_o2(d, alpha=50.0, beta=60.0, gamma=70.0, phi=60.0, nmax=6):
    R = d.value("R(αβγ)", RT.euler_matrix(alpha, beta, gamma))
    ops = {"R": R, "I": RT.INV3, "IR": RT.INV3 @ R}
    det = d.value("det（R, I, IR）", np.array([np.linalg.det(M) for M in ops.values()]))
    triple = np.array([M[:, 0] @ np.cross(M[:, 1], M[:, 2]) for M in ops.values()])
    iz = d.value("i_z = σ_xy I", RT.SIGMA_XY @ RT.INV3)
    npar = []
    for n in range(1, nmax + 1):                     # 約束 A ↦ A + Aᵀ 的秩 ＝ n(n+1)/2
        A = np.zeros((n * n, n * n))
        for a in range(n):
            for b in range(n):
                E = np.zeros((n, n))
                E[a, b] = 1
                A[:, a * n + b] = (E + E.T).ravel()
        npar.append(int(n * n - np.linalg.matrix_rank(A)))
    d.value("O_1…O_n 的參數個數", npar)
    O = d.value("O(φ)（轉動）", RT.o2_rot(phi))
    Op = d.value("O'(φ)（鏡射）", RT.o2_refl(phi))
    u = np.array([math.cos(phi * DEG / 2), math.sin(phi * DEG / 2)])
    d.say("(5.1.6) OᵀO = 1：長度與夾角不變；(5.1.8) det O ＝ 三個新軸的三重積 x̂1'·x̂2'×x̂3' ＝ ±1。")
    d.say(f"Euler ({alpha:g}°,{beta:g}°,{gamma:g}°) 的 R：det = +1；反演 I = −1 與 IR：det = −1（右手三腳架變左手）。")
    d.say("i_z = σ_xy I = diag(−1, −1, 1) 的 det = +1，它就是繞 z 轉 180°；所以 O3 = R3 × C_i（Fig. 5.1.3）。")
    d.say("(5.1.12) O_n 的參數 n² − n(n+1)/2 = n(n−1)/2：O1…O6 → 0, 1, 3, 6, 10, 15（另用約束 A + Aᵀ 的秩核對）。")
    d.say(f"(5.1.10) O2：O(φ) 是轉動，O'(φ) = O(φ)diag(1, −1) 是對 φ/2 = {phi / 2:g}° 直線的鏡射；O2 不是 Abel 群。")
    d.say("書上筆誤：(5.1.9c) 應為 O11O12 + O21O22 = 0；(5.1.11) 和的上限 3 應為 n。")
    d.check("(5.1.8) 三重積 ＝ np.linalg.det", triple, det)
    d.check("det(R, I, IR) = (+1, −1, −1)", det, [1, -1, -1])
    d.check("RᵀR = 1（(5.1.6)）", R.T @ R, np.eye(3))
    d.check("i_z ＝ R_z(180°)", iz, RT.rz(180))
    d.check("n² − rank(A ↦ A+Aᵀ) ＝ n(n−1)/2", npar, [n * (n - 1) // 2 for n in range(1, nmax + 1)])
    d.check("＝ RT.N_PARAMS", list(RT.N_PARAMS[:nmax]), npar)
    d.check("O'(φ) ＝ O(φ)diag(1, −1) ＝ 2uuᵀ − 1（u 沿 φ/2）", [Op, Op], [O @ np.diag([1, -1]), 2 * np.outer(u, u) - np.eye(2)])
    if phi == 60.0:
        d.check("卡片：O'(60°) = [[0.5000, 0.8660], [0.8660, −0.5000]]", Op, [[0.5, 0.8660], [0.8660, -0.5]], tol=5e-5)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        t = np.array([-1.25, 1.25])
        ax.plot(t * u[0], t * u[1], "--", color="gray", label=f"鏡線（{phi / 2:g}°）")
        v = np.array([0.95, 0.15])
        for vec, lab, c in [(v, "u", PALETTE[0]), (Op @ v, "O'(φ)u 鏡射", PALETTE[1]), (O @ v, "O(φ)u 轉動", PALETTE[2])]:
            ax.annotate("", xy=vec, xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=c, lw=2))
            ax.plot([], [], color=c, lw=2, label=lab)
        ax.set_aspect("equal")
        ax.set_xlim(-1.3, 1.3)
        ax.set_ylim(-1.3, 1.3)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"$O_2$：φ = {phi:g}°")
        ax.legend(loc="lower left")
        ax2 = fig.add_subplot(1, 2, 2)
        ns = np.arange(1, nmax + 1)
        ax2.bar(ns, npar, color=PALETTE[3], label="n(n−1)/2")
        for n, p in zip(ns, npar):
            ax2.text(n, p + 0.2, str(p), ha="center")
        ax2.set_xlabel("n")
        ax2.set_ylabel("參數個數")
        ax2.set_title(r"$O_n$ 的參數個數")
        ax2.legend(loc="upper left")


@demo("5.2", "R2、O2 的駐波表示與 D∞h 特徵標表", pages="pp. 321–324")
def o2_dinfh_irreps(d, m=2, phi=40.0, gamma=40.0):
    T = np.array([[1, 1], [-1j, 1j]]) / math.sqrt(2)
    Dm = np.diag([np.exp(1j * m * phi * DEG), np.exp(-1j * m * phi * DEG)])
    Rst = d.value("T diag(e^{imφ}, e^{−imφ}) T†", T @ Dm @ T.conj().T)
    refl = d.value("鏡射（駐波基底）", T @ np.array([[0, 1], [1, 0]]) @ T.conj().T)
    symb = RT.o2_standing(m)
    sym_num = _n(symb.subs(list(symb.free_symbols)[0], phi * DEG), float)
    chars = d.value("D∞h 特徵標（γ）", RT.dinfh_chars(gamma))
    d.value("D∞h 的類", RT.DINFH_CLASSES)
    d.value("O2 標記", RT.O2_LABELS)
    C2 = RT.euler_matrix(-gamma, 180, gamma)                 # 橫向 π 轉 R(−γπγ)
    ops = [np.eye(3), RT.rz(gamma), C2, -np.eye(3), -RT.rz(gamma), -C2]
    tr_vec = [np.trace(M) for M in ops]
    tr_quad = [(np.trace(M) ** 2 + np.trace(M @ M)) / 2 for M in ops]
    want_vec = [a + b for a, b in zip(chars[r"\Sigma^+_u"], chars[r"\Pi_u"])]
    want_quad = [2 * a + b + c for a, b, c in zip(chars[r"\Sigma^+_g"], chars[r"\Pi_g"], chars[r"\Delta_g"])]
    d.say("(5.2.1) R2 的 irreps D^m(φ) = e^{imφ}（C_n 的 n → ∞）；O2 的鏡射把 +m 與 −m 配成一對。")
    d.say(f"(5.2.3) 駐波 |c_m⟩、|s_m⟩：T diag(e^{{imφ}}, e^{{−imφ}}) T† = 轉 mφ 的實矩陣（m = {m}、φ = {phi:g}°）；鏡射變成 diag(1, −1)。")
    d.say("(5.2.4) O2 表：A1 = Σ⁺、A2 = Σ⁻、E_k = Π, Δ, Φ（m = ±k，特徵標 2cos kφ）。")
    d.say("書上筆誤：(5.2.4) 行進波表的 D^{Σ⁻}(φ) 印成 −1，應為 +1。")
    d.say("(5.2.5) D∞h = C∞v × C_i；Fig. 5.2.2 的特徵標用向量 (x,y,z) = Σ⁺_u ⊕ Π_u 與二次式 = 2Σ⁺_g ⊕ Π_g ⊕ Δ_g 的跡核對。")
    d.say("書上筆誤：Fig. 5.2.2 最後一行表頭應為 IR(−γπγ)（鏡面是非正常操作）。")
    d.check("(5.2.3) 駐波基底 ＝ O(mφ)", Rst, RT.o2_rot(m * phi))
    d.check("sympy RT.o2_standing(m) 代入 φ", sym_num, RT.o2_rot(m * phi))
    d.check("鏡射 ＝ diag(1, −1)", refl, np.diag([1, -1]))
    d.check("向量的跡 ＝ χ(Σ⁺_u) + χ(Π_u)", tr_vec, want_vec)
    d.check("二次式的跡 ＝ 2χ(Σ⁺_g) + χ(Π_g) + χ(Δ_g)", tr_quad, want_quad)
    d.check_true("照印 D^{Σ⁻}(φ) = −1；更正 +1 ＝ χ(Σ⁻_g) 在轉動類", RT.O2_MOVING_SIGMA_MINUS_BOOK == -1 and chars[r"\Sigma^-_g"][1] == 1)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        p = np.linspace(0, 360, 361)
        ax.plot(p, np.cos(m * p * DEG), color=PALETTE[0], label=fr"$|c_{m}\rangle$：cos {m}φ")
        ax.plot(p, np.sin(m * p * DEG), color=PALETTE[1], label=fr"$|s_{m}\rangle$：sin {m}φ")
        ax.set_xlabel("φ（度）")
        ax.set_ylabel("駐波")
        ax.set_title(f"$R_2$ 的駐波（m = {m}）")
        ax.legend(loc="lower left")
        ax2 = fig.add_subplot(1, 2, 2)
        g = np.linspace(0, 180, 181)
        for k, nm in [(1, r"\Pi"), (2, r"\Delta"), (3, r"\Phi")]:
            ax2.plot(g, 2 * np.cos(k * g * DEG), color=PALETTE[k + 1], label=f"$\\chi^{{{nm}}}=2\\cos {k}\\gamma$")
            ax2.plot([gamma], [2 * math.cos(k * gamma * DEG)], "o", color=PALETTE[k + 1])
        ax2.set_xlabel("γ（度）")
        ax2.set_ylabel(r"$\chi(R(\gamma 00))$")
        ax2.set_title(r"$D_{\infty h}$ 的特徵標")
        ax2.legend(loc="lower left")


# ================================================================ §5.3
@demo("5.3A", "Euler 角：三支曲柄（實驗室 z、y、z ＝ 本體 z̄、ȳ、z̄）", pages="pp. 324–330")
def euler_angle_cranks(d, alpha=50.0, beta=60.0, gamma=70.0, n=20):
    R = d.value("R(αβγ)", RT.euler_matrix(alpha, beta, gamma))
    lab = RT.lab_frame_product([("z", gamma), ("y", beta), ("z", alpha)])
    body = RT.body_frame_product([("z", alpha), ("y", beta), ("z", gamma)])
    sc = Rotation.from_euler("ZYZ", [alpha, beta, gamma], degrees=True).as_matrix()
    a, b = alpha * DEG, beta * DEG
    zbar = np.array([math.cos(a) * math.sin(b), math.sin(a) * math.sin(b), math.cos(b)])
    t = np.linspace(0, 1, n)
    path = np.array([RT.rz(gamma * s) for s in t] + [RT.ry(beta * s) @ RT.rz(gamma) for s in t]
                    + [RT.rz(alpha * s) @ RT.ry(beta) @ RT.rz(gamma) for s in t])
    d.value("曲柄路徑（3n 個 3×3：z(γ)、y(β)、z(α)）", path)
    d.value("Euler 角反算", RT.euler_from_matrix(R))
    d.say("(5.3.3)–(5.3.4) |αβγ⟩ = R(αβγ)|000⟩，R(αβγ) = R(α00)R(0β0)R(00γ)：最右邊先做——先繞實驗室 z 轉 γ、再繞 y 轉 β、再繞 z 轉 α。")
    d.say("(5.3.5) 本體曲柄依序繞 z̄(α)、ȳ(β)、z̄(γ) 得到同一個 R：本體操作的次序與實驗室相反。")
    d.say("R 的第三行就是本體 z̄ 軸的方向，極座標正好是 (θ, φ) = (β, α)（(5.5.76) 的註）。")
    d.say("(5.3.6)–(5.3.7) 實驗室算子移動物體、本體算子反向移動宇宙，兩者對易。")
    d.say("書上筆誤：p. 329 的 R(α00) = R(00α) = R(α+γ, 0, α−γ) 應為 R(α+γ, 0, −γ)（β = 0 時只看 α + γ）。")
    d.check("scipy Rotation（內稟 ZYZ）＝ R", sc, R)
    d.check("實驗室曲柄 z(γ) → y(β) → z(α)", lab, R)
    d.check("本體曲柄 z̄(α) → ȳ(β) → z̄(γ)", body, R)
    d.check("第三行 ＝ z̄ 的極座標 (β, α)", R[:, 2], zbar)
    d.check("euler_from_matrix 反算", RT.euler_from_matrix(R), (alpha, beta, gamma))
    if (alpha, beta, gamma) == (50.0, 60.0, 70.0):
        d.check("卡片 R(50,60,70)（4 位小數）", R, [[-0.6099, -0.5640, 0.5567], [0.7350, -0.1401, 0.6634], [-0.2962, 0.8138, 0.5000]], tol=5e-5)

    @d.plot(size=(6.4, 5.0))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        _sphere(ax)
        for k, (c, nm) in enumerate(zip(BODY, [r"\bar x", r"\bar y", r"\bar z"])):
            tip = path[:, :, k]
            ax.plot(tip[:, 0], tip[:, 1], tip[:, 2], color=c, lw=1.5, label=f"${nm}$ 尖端軌跡")
            ax.quiver(0, 0, 0, *R[:, k], color=c, lw=2, arrow_length_ratio=0.12)
        for e in np.eye(3):
            ax.quiver(0, 0, 0, *e, color="gray", lw=0.8, arrow_length_ratio=0.08)
        ax.view_init(20, -50)
        ax.set_title(f"曲柄 z(γ)→y(β)→z(α)：({alpha:g}°, {beta:g}°, {gamma:g}°)")
        ax.legend(loc="upper left")


@demo("5.3B", "Darboux 軸角：Euler (50°,60°,70°) → [80°, 33.69°, 128.68°]", pages="pp. 330–332")
def darboux_axis_angle(d, alpha=50.0, beta=60.0, gamma=70.0, npts=40):
    R = RT.euler_matrix(alpha, beta, gamma)
    phi, theta, omega = d.value("[φ θ ω]（(5.5.2) 閉式）", RT.euler_to_darboux(alpha, beta, gamma))
    nhat = d.value("軸 n̂", RT.axis_vec(phi, theta))
    n_own, w_own = _axis_angle(R)
    th_own, ph_own = math.degrees(math.acos(n_own[2])), math.degrees(math.atan2(n_own[1], n_own[0]))
    c2 = d.value("cos(ω/2) = cos((α+γ)/2)cos(β/2)", math.cos((alpha + gamma) / 2 * DEG) * math.cos(beta / 2 * DEG))
    s = np.linspace(0, 1, npts)
    arcs = d.value("轉 ω 時 x̂、ŷ、ẑ 尖端的弧", np.array([[_rodrigues(nhat, omega * t) @ e for t in s] for e in np.eye(3)]))
    p533 = RT.problem_533()
    d.value("習題 5.3.3：Euler", p533["euler"])
    d.value("習題 5.3.3：軸角", p533["darboux"])
    d.say("Darboux 角 [φθω]：先把 ω 曲柄放在極角 θ、方位角 φ 的方向 n̂，再繞它轉 ω（(5.5.5c)）。")
    d.say(f"(5.3.8)：(α,β,γ) = ({alpha:g}°, {beta:g}°, {gamma:g}°) → [{phi:.2f}°, {theta:.2f}°, {omega:.2f}°]（書上取整 [80°, 34°, 129°]）。")
    d.say(f"由 (5.5.2)：cos(ω/2) = cos((α+γ)/2)cos(β/2) = {c2:.4f}；φ = 90° − (γ − α)/2。")
    d.say("第二種算法：R 的本徵值 1 的本徵向量就是軸，跡 1 + 2cos ω 給轉角；也可用五個曲柄 R(φ00)R(0θ0)R(ω00)R(0−θ0)R(−φ00)。")
    d.say("Euler 角是三個刻度盤的讀數（標記「態」），軸角是一支曲柄（標記「算子」）。")
    d.check("本徵向量＋跡的軸角 ＝ 閉式", (ph_own % 360, th_own, w_own), (phi % 360, theta, omega), tol=1e-7)
    d.check("Rodrigues 公式 ＝ R(αβγ)", _rodrigues(nhat, omega), R)
    d.check("五個曲柄 ＝ R(αβγ)", RT.darboux_matrix_cranks(phi, theta, omega), R)
    d.check("習題 5.3.3：矩陣軸角 ＝ (5.5.2) 閉式", p533["darboux"], p533["via552"])
    if (alpha, beta, gamma) == (50.0, 60.0, 70.0):
        d.check("卡片 [80.00, 33.69, 128.68]、cos(ω/2) = 0.4330", [phi, theta, omega, c2], [80.0, 33.69, 128.68, 0.4330], tol=5e-3)

    @d.plot(size=(6.4, 5.0))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        _sphere(ax, 1.15)
        ax.quiver(0, 0, 0, *(1.15 * nhat), color="k", lw=2, arrow_length_ratio=0.1)
        ax.text(*(1.2 * nhat), r"$\hat n$")
        for k, (c, nm) in enumerate(zip(BODY, ["x", "y", "z"])):
            ax.plot(*arcs[k].T, color=c, lw=1.5, label=f"$\\hat {nm}$ → 第 {k + 1} 行")
            ax.quiver(0, 0, 0, *R[:, k], color=c, lw=2, arrow_length_ratio=0.12)
            ax.quiver(0, 0, 0, *np.eye(3)[k], color=c, lw=0.8, alpha=0.4, arrow_length_ratio=0.08)
        ax.view_init(20, -50)
        ax.set_title(f"[φθω] = [{phi:.2f}°, {theta:.2f}°, {omega:.2f}°]")
        ax.legend(loc="upper left")


@demo("5.3B", "720° 序列（Fig. 5.3.5）：同一支曲柄轉兩圈 Euler 角才回原處", pages="pp. 331–333")
def darboux_720_sequence(d, phi=80.0, theta=33.69, omegas=(0, 60, 128.68, 180, 240, 300, 360, 420, 488.68, 540, 600, 660), npts=145):
    seq = np.array(RT.darboux_sequence(phi, theta, list(omegas)))
    d.value("ω（12 張照片）", np.array(omegas, float))
    d.value("Euler 角（照片，1 位小數）", np.round(seq, 1))
    ws = np.linspace(0, 720, npts)
    dense = d.value("α(ω), β(ω), γ(ω)（細格）", np.array(RT.darboux_sequence(phi, theta, list(ws))))
    d.value("ω 細格", ws)
    book = [RT.FIG535_BOOK.get(w) for w in omegas]
    ok = [k for k, b in enumerate(book) if b is not None]
    su_e = np.array([RT.su2_euler(*e) for e in seq])
    su_d = np.array([RT.su2_darboux(phi, theta, w) for w in omegas])
    d.say("Fig. 5.3.5：軸固定在 [φ, θ] = [80°, 33.69°]，ω 從 0 轉到 660°，每張照片記下 Euler 角（SU(2) 的連續分支）。")
    d.say("全程 γ − α = 180° − 2φ = 20° 不變；β 在 360° < ω < 720° 變成負的。")
    d.say("ω = 360° 時球的方位回到原狀（3×3 相同），Euler 角卻是 |170, 0, 190⟩，𝒟^{1/2} = −1：要轉 720° 才全回去。")
    d.say("(5.3.9)：ω = 488.68° 給 |230°, −60°, 250°⟩ ＝ |−130°, −60°, −110°⟩，與 |50°, 60°, 70°⟩ 同一個 3×3、𝒟^{1/2} 差一個號。")
    d.say("書上筆誤：Fig. 5.3.5 圖說的 |50° 50° 70°⟩ 應為 |50° 60° 70°⟩。")
    d.check("照片 ＝ FIG535_BOOK（1 位小數）", np.round(seq[ok], 1), np.array([book[k] for k in ok], float), tol=1e-6)
    d.check("γ − α = 180° − 2φ", seq[:, 2] - seq[:, 0], np.full(len(omegas), 180 - 2 * phi), tol=1e-6)
    d.check("每一張：𝒟^{1/2}(αβγ) ＝ 𝒟^{1/2}[φθω]（同一分支）", su_e, su_d, tol=1e-8)
    d.check("每一張：3×3 R(αβγ) ＝ R[φθω]", np.array([RT.euler_matrix(*e) for e in seq]),
            np.array([RT.darboux_matrix(phi, theta, w) for w in omegas]), tol=1e-8)
    if phi == 80.0:
        d.check("(5.3.9) |230,−60,250⟩ 與 |50,60,70⟩：3×3 相同", RT.euler_matrix(230, -60, 250), RT.euler_matrix(50, 60, 70))
        d.check("(5.3.9) 𝒟^{1/2} 差一個號", RT.su2_euler(230, -60, 250), -RT.su2_euler(50, 60, 70))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, (nm, c) in enumerate(zip(["α", "β", "γ"], [PALETTE[0], PALETTE[2], PALETTE[1]])):
            ax.plot(ws, dense[:, k], color=c, label=nm)
            ax.plot(omegas, seq[:, k], "o", ms=4, color=c)
        ax.axvline(360, color="gray", ls=":")
        ax.set_xlabel("ω（度）")
        ax.set_ylabel("Euler 角（度）")
        ax.set_title("12 張照片（點）與連續分支")
        ax.legend(loc="upper left")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(ws, np.cos(ws * DEG / 2), color=PALETTE[3], label=r"$\frac{1}{2}\mathrm{Tr}\,\mathcal{D}^{1/2}=\cos\frac{\omega}{2}$")
        ax2.plot(ws, (1 + 2 * np.cos(ws * DEG)) / 3, color=PALETTE[4], label=r"$\frac{1}{3}\mathrm{Tr}\,R=(1+2\cos\omega)/3$")
        ax2.axvline(360, color="gray", ls=":")
        ax2.set_xlabel("ω（度）")
        ax2.set_title("3×3 週期 360°，旋量週期 720°")
        ax2.legend(loc="lower left")


@demo("5.3C", "Hamilton 規則與計算尺：半角弧首尾相接", pages="pp. 333–338")
def hamilton_slide_rule(d, t1=(0.0, 90.0, 90.0), t2=(90.0, 90.0, 90.0), example=(80.0, 33.69, 128.68)):
    c, v = RT.su2_product(t1, t2)
    w12 = d.value("ω''（度）", 2 * math.degrees(math.acos(c)))
    ax12 = d.value("軸 ω̂''", v / np.linalg.norm(v))
    U = RT.su2_darboux(*t2) @ RT.su2_darboux(*t1)
    q = _quat(U)
    n3, w3 = _axis_angle(RT.darboux_matrix(*t2) @ RT.darboux_matrix(*t1))
    arcs = d.value("半角弧長 (12)、(23)、(13)", np.array([t1[2] / 2, t2[2] / 2, w12 / 2]))
    hx = RT.hamilton_example()
    hp = {k: hx["hp"][k] for k in ("N1", "P", "N2p")}
    d.value("弧的端點 N1、P、N2'", hp)
    ang = lambda a, b: math.degrees(math.acos(np.clip(a @ b, -1, 1)))
    Ua = RT.su2_darboux(*example)
    d.value("例的半角弧長 ω/2", example[2] / 2)
    d.say("Hamilton 規則：轉 ω 的轉動 ＝ 一支長 ω/2 的大圓弧，弧所在的大圓與轉軸垂直；第一支弧的頭接第二支弧的尾。")
    d.say(f"例：先 R_x(90°) 再 R_y(90°)：45° 弧接 45° 弧 ＝ {arcs[2]:.0f}° 弧，所以合成轉 ω'' = {w12:.2f}°，軸 (1, 1, −1)/√3。")
    d.say("第二種算法：SU(2) 矩陣相乘 𝒟^{1/2}[t2]𝒟^{1/2}[t1] 讀出四元數；第三種：3×3 相乘再取軸角。")
    d.say("(5.3.10)：ω > 180° 的轉動換成繞反向軸轉 360° − ω（弧長 < 90°），半整數自旋要乘 −1——計算尺只要半個球。")
    d.say(f"例 R[{example[0]:g}, {example[1]:g}, {example[2]:g}] 的半角弧長 {example[2] / 2:.2f}°；加 360° 後 𝒟^{{1/2}} 變號。")
    d.check("(5.5.10) 公式 ＝ SU(2) 乘積的四元數", np.r_[c, v], q)
    d.check("3×3 乘積的軸角 ＝ (ω'', ω̂'')", np.r_[w3, n3], np.r_[w12, ax12])
    d.check("(5.3.10) 𝒟^{1/2}[ω + 360°] = −𝒟^{1/2}[ω]", RT.su2_darboux(example[0], example[1], example[2] + 360), -Ua)
    d.check("反向軸轉 360° − ω ＝ −𝒟^{1/2}[ω]", RT.su2_darboux(example[0] + 180, 180 - example[1], 360 - example[2]), -Ua)
    if (tuple(t1), tuple(t2)) == ((0.0, 90.0, 90.0), (90.0, 90.0, 90.0)):
        d.check("弧長（端點內積）45°、45°、60° ＝ hamilton_example", [ang(hp["N1"], hp["P"]), ang(hp["P"], hp["N2p"]), ang(hp["N1"], hp["N2p"])],
                list(hx["arcs"]))
        d.check("每支弧所在大圓 ⊥ 各自的轉軸", [hp["N1"][0], hp["P"][0], hp["P"][1], hp["N2p"][1], hp["N1"] @ ax12, hp["N2p"] @ ax12], [0] * 6, tol=1e-12)

    @d.plot(size=(6.4, 5.0))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        _sphere(ax)
        segs = [(hp["N1"], hp["P"], PALETTE[0], f"第一支 {arcs[0]:g}°（⊥ x）"), (hp["P"], hp["N2p"], PALETTE[1], f"第二支 {arcs[1]:g}°（⊥ y）"),
                (hp["N1"], hp["N2p"], PALETTE[2], f"合成 {arcs[2]:.0f}°")]
        for a, b, col, lab in segs:
            ax.plot(*_arc(a, b).T, color=col, lw=3, label=lab)
        for p, nm in zip(hp.values(), ["N1", "P", "N2'"]):
            ax.scatter(*p, color="k", s=15)
            ax.text(*(1.08 * p), nm)
        for vec, col in [((1, 0, 0), PALETTE[0]), ((0, 1, 0), PALETTE[1]), (ax12, PALETTE[2])]:
            ax.quiver(0, 0, 0, *vec, color=col, lw=1.2, arrow_length_ratio=0.1)
        ax.view_init(25, 35)
        ax.set_title("Hamilton 弧：45° + 45° → 60°")
        ax.legend(loc="upper left")


# ================================================================ §5.4
@demo("5.4A", "生成元 Gx, Gy, Gz、e^{ωGz} 與譜分解 (5.4.7)", pages="pp. 338–340")
def generators_spectral_exp(d, omega=50.0, npow=10):
    Gx, Gy, Gz = (d.value(k, _n(M, float)) for k, M in [("𝒢x", RT.GX), ("𝒢y", RT.GY), ("𝒢z", RT.GZ)])
    w = omega * DEG
    P = {complex(k): _n(v) for k, v in RT.gz_projectors().items()}
    Pb = {complex(k): _n(v) for k, v in RT.GZ_PROJ_BOOK.items()}
    d.value("投影 P_λ（λ = i, −i, 0）", P)
    spec = sum(np.exp(lam * w) * Pm for lam, Pm in P.items())
    ns = 2 ** np.arange(npow + 1)
    errs = np.array([np.abs(np.linalg.matrix_power(np.eye(3) + w / n * Gz, int(n)) - RT.rz(omega)).max() for n in ns])
    d.value("n", ns)
    d.value("‖(1 + ω𝒢z/n)ⁿ − R_z(ω)‖", errs)
    d.say("(5.4.1)–(5.4.5) 轉一點點：R u = u + δω × u，𝓡 = 1 + δω_x𝒢x + δω_y𝒢y + δω_z𝒢z，三個 3×3 實反對稱生成元。")
    d.say("(5.4.10)–(5.4.11) Lie 代數：[𝒢x, 𝒢y] = 𝒢z、[𝒢y, 𝒢z] = 𝒢x、[𝒢z, 𝒢x] = 𝒢y。")
    d.say("(5.4.6) 𝓡[00ω] = lim(1 + ω𝒢z/n)ⁿ = e^{ω𝒢z}；誤差約與 1/n 成正比。")
    d.say("(5.4.7) 譜分解：𝒢z 的本徵值 i, −i, 0，e^{ω𝒢z} = e^{iω}P_i + e^{−iω}P_{−i} + P_0 ＝ 轉 ω 的矩陣（第 1 章的方法）。")
    d.say("書上筆誤：(5.4.7) 左邊 𝓡[000_z] 應為 𝓡[00ω_z]；同式第二項 (3,3) 元 i 應為 −i（結果不變）。")
    d.check("[𝒢x,𝒢y] = 𝒢z、[𝒢y,𝒢z] = 𝒢x、[𝒢z,𝒢x] = 𝒢y", [_comm(Gx, Gy), _comm(Gy, Gz), _comm(Gz, Gx)], [Gz, Gx, Gy])
    d.check("scipy expm(ω𝒢z) ＝ R_z(ω)", expm(w * Gz), RT.rz(omega))
    d.check("譜分解 Σe^{λω}P_λ ＝ R_z(ω)", spec, RT.rz(omega))
    d.check("ΣP = 1、𝒢zP_λ = λP_λ", [sum(P.values())] + [Gz @ Pm - lam * Pm for lam, Pm in P.items()], [np.eye(3)] + [np.zeros((3, 3))] * 3)
    d.check("投影 ＝ 書上 GZ_PROJ_BOOK", [P[k] for k in (1j, -1j, 0j)], [Pb[k] for k in (1j, -1j, 0j)])
    d.check_true("(1 + ω𝒢z/n)ⁿ 的誤差 ∝ 1/n（n 加倍，誤差約減半）", 1.8 < errs[-2] / errs[-1] < 2.2)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.loglog(ns, errs, "o-", color=PALETTE[0], label=r"$\|(1+\omega\mathcal{G}_z/n)^n-e^{\omega\mathcal{G}_z}\|$")
        ax.loglog(ns, errs[0] / ns, "--", color="gray", label="∝ 1/n")
        ax.set_xlabel("n")
        ax.set_ylabel("誤差")
        ax.set_title(f"(5.4.6) 的極限（ω = {omega:g}°）")
        ax.legend(loc="lower left")
        ax2 = fig.add_subplot(1, 2, 2)
        g = np.linspace(0, 360, 181)
        Ms = np.array([sum(np.exp(lam * x * DEG) * Pm for lam, Pm in P.items()) for x in g]).real
        ax2.plot(g, Ms[:, 0, 0], color=PALETTE[0], label=r"$R_{11}=R_{22}$")
        ax2.plot(g, Ms[:, 1, 0], color=PALETTE[1], label=r"$R_{21}=-R_{12}$")
        ax2.plot(g, Ms[:, 2, 2], color=PALETTE[2], label=r"$R_{33}$")
        ax2.axvline(omega, color="gray", ls=":")
        ax2.set_xlabel("ω（度）")
        ax2.set_title("譜分解給出的矩陣元")
        ax2.legend(loc="lower left")


@demo("5.4A", "四個小轉動不閉合：R ≈ 1 − ε²[Gx, Gy]（Fig. 5.4.2）", pages="pp. 340–341")
def small_rotation_commutator(d, eps=1 / 3, npts=25):
    sc = RT.small_commutator(eps)
    Gx, Gy, Gz = (_n(M, float) for M in (RT.GX, RT.GY, RT.GZ))
    rot = lambda e: expm(-e * Gy) @ expm(-e * Gx) @ expm(e * Gy) @ expm(e * Gx)
    R = d.value("R（精確）", rot(eps))
    n, w = _axis_angle(R)
    if n[2] < 0:
        n, w = -n, -w
    tilt = d.value("軸偏離 z（度）", math.degrees(math.acos(n[2])))
    d.value("轉角（度）", w)
    d.value("二階預測 −ε²（度）", -math.degrees(eps ** 2))
    path = d.value("ŷ 的路徑（5 點）", np.array(sc["path"]))
    e1, e2 = (np.abs(rot(e) - (np.eye(3) - e * e * Gz)).max() for e in (eps, eps / 2))
    es = d.value("ε 細格", np.linspace(0.02, 0.6, npts))
    exact = []
    for e in es:
        nn, ww = _axis_angle(rot(e))
        exact.append(ww if nn[2] > 0 else -ww)
    d.value("精確轉角（度）對 ε", np.array(exact))
    d.say("(5.4.8) 從 ŷ 出發依序繞 x 轉 ε、繞 y 轉 ε、繞 x 轉 −ε、繞 y 轉 −ε：路徑不閉合。")
    d.say("(5.4.9)：R = e^{−ε𝒢y}e^{−ε𝒢x}e^{ε𝒢y}e^{ε𝒢x} = 1 − ε²[𝒢x, 𝒢y] + … = 1 − ε²𝒢z + …，即繞 z 轉 −ε²（順時針）。")
    d.say(f"ε = {eps:.4f}：精確是繞（偏離 z {tilt:.2f}° 的軸）轉 {w:.2f}°，二階預測 {-math.degrees(eps ** 2):.2f}°。")
    d.say("ε 減半時 R 與 1 − ε²𝒢z 的差約 ÷8：誤差是 ε³ 階。交換子是 Lie 代數的「乘法表」。")
    d.check("四個 expm 相乘 ＝ RT.small_commutator 的 R", R, sc["R"])
    d.check("自算的軸角轉角 ＝ 模組", w, sc["angle"])
    d.check("二階預測 −ε² rad", sc["second"], -math.degrees(eps ** 2))
    d.check("路徑終點 ＝ R ŷ", path[-1], R @ np.array([0, 1, 0]))
    d.check_true("‖R − (1 − ε²𝒢z)‖ 是 O(ε³)：ε 減半，誤差 ÷ 6～10", 6 < e1 / e2 < 10)
    if abs(eps - 1 / 3) < 1e-12:
        d.check("卡片：−6.31°、偏離 13.38°", [w, tilt], [-6.31, 13.38], tol=5e-3)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(path[:, 0], path[:, 2], "o-", color=PALETTE[0])
        for k, p in enumerate(path):
            ax.annotate(str(k), p[[0, 2]], textcoords="offset points", xytext=(5, 4))
        ax.plot([path[-1, 0], path[0, 0]], [path[-1, 2], path[0, 2]], ":", color=PALETTE[1], label="缺口（不閉合）")
        ax.set_xlabel("x")
        ax.set_ylabel("z")
        ax.set_title(r"$\hat y$ 尖端的路徑（投影到 xz 平面）")
        ax.legend(loc="lower right")
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(es, exact, color=PALETTE[0], label="精確轉角")
        ax2.plot(es, -np.degrees(es ** 2), "--", color=PALETTE[1], label=r"$-\varepsilon^2$（二階）")
        ax2.axvline(eps, color="gray", ls=":")
        ax2.set_xlabel("ε（rad）")
        ax2.set_ylabel("繞近 z 軸的轉角（度）")
        ax2.set_title("(5.4.9) 的二階近似")
        ax2.legend(loc="lower left")


@demo("5.4B", "生成元的物理意義：J_z = (1/i)(x∂y − y∂x)、G = J/iħ", pages="pp. 341–345")
def generator_differential_operators(d, dalpha=0.02, point=(0.3, -0.4, 0.5), plot_angle=30.0):
    x, y, z = sp.symbols("x y z", real=True)
    J = {"x": lambda f: -sp.I * (y * sp.diff(f, z) - z * sp.diff(f, y)),
         "y": lambda f: -sp.I * (z * sp.diff(f, x) - x * sp.diff(f, z)),
         "z": lambda f: -sp.I * (x * sp.diff(f, y) - y * sp.diff(f, x))}
    f = x ** 2 * y + y * z ** 3 + x * z ** 2 + x ** 3
    c_xy = sp.expand(J["x"](J["y"](f)) - J["y"](J["x"](f)) - sp.I * J["z"](f))
    c_yz = sp.expand(J["y"](J["z"](f)) - J["z"](J["y"](f)) - sp.I * J["x"](f))
    d.value("J_z f（f = x²y + yz³ + xz² + x³）", sp.expand(J["z"](f)))
    basis = [x, y, z]
    Jmat = {}
    for k in "xyz":
        M = sp.zeros(3)
        for b, e in enumerate(basis):
            g = sp.expand(J[k](e))
            for a, e2 in enumerate(basis):
                M[a, b] = g.coeff(e2)
        Jmat[k] = M
    d.value("J_k 在 (x, y, z) 係數上的矩陣", Jmat)
    G = {"x": RT.GX, "y": RT.GY, "z": RT.GZ}
    fn = sp.lambdify((x, y, z), f)
    Jzf = sp.lambdify((x, y, z), J["z"](f))
    p = np.array(point, float)

    def err(da):
        Rinv = RT.rz(-math.degrees(da))
        return abs(fn(*(Rinv @ p)) - (fn(*p) - 1j * da * Jzf(*p)))
    e1, e2 = err(dalpha), err(dalpha / 2)
    d.value("ψ(R⁻¹r) − (1 − iδα J_z)ψ 的誤差（δα, δα/2）", (e1, e2))
    d.say("(5.4.12)：R(δα00)|xyz⟩ = |x − yδα, y + xδα, z⟩；函數跟著轉 ψ' = ψ(R⁻¹r) = ψ(x + yδα, y − xδα, z)（(5.4.14)）。")
    d.say("(5.4.15)–(5.4.17) 展開一階：ψ' = (1 − iδα J_z)ψ，J_z = (ħ/i)(x∂y − y∂x)——角動量是轉動的生成元。")
    d.say("(5.4.19)：在線性函數 (x, y, z) 上 J_k 的矩陣正好是 iħ𝒢_k，即 G_k = J_k/iħ。")
    d.say("(5.4.20)：[J_x, J_y] = iħJ_z（及循環），用 sympy 對一般多項式驗證。")
    d.say("沒有「塊」就沒有「撞」：H 對轉動不變 ⇒ [H, J] = 0 ⇒ 角動量守恆。")
    d.check("[J_x, J_y]f − iJ_z f = 0、[J_y, J_z]f − iJ_x f = 0（sympy）", [c_xy, c_yz], [0, 0])
    d.check("J_k 的係數矩陣 ＝ i𝒢_k（k = x, y, z）", sp.Matrix.hstack(*[Jmat[k] for k in "xyz"]),
            sp.Matrix.hstack(*[sp.I * G[k] for k in "xyz"]))
    d.check_true("ψ(R⁻¹r) ≈ (1 − iδαJ_z)ψ：誤差 O(δα²)（δα 減半誤差 ÷ 3～5）", 3 < e1 / e2 < 5)

    @d.plot(size=(6.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        g = np.linspace(-1.1, 1.1, 161)
        X, Y = np.meshgrid(g, g)
        blob = lambda u, v: np.exp(-((u - 0.6) ** 2 + (v - 0.15) ** 2) / 0.03)
        c = math.cos(plot_angle * DEG)
        s = math.sin(plot_angle * DEG)
        ax.contour(X, Y, blob(X, Y), levels=[0.2, 0.5, 0.8], colors=[PALETTE[0]])
        ax.contour(X, Y, blob(c * X + s * Y, -s * X + c * Y), levels=[0.2, 0.5, 0.8], colors=[PALETTE[1]], linestyles="--")
        q = np.linspace(-1, 1, 9)
        QX, QY = np.meshgrid(q, q)
        ax.quiver(QX, QY, -QY, QX, color="gray", alpha=0.6, scale=14)
        ax.plot([], [], color=PALETTE[0], label="ψ(r)")
        ax.plot([], [], "--", color=PALETTE[1], label=f"ψ(R⁻¹r)，轉 {plot_angle:g}°")
        ax.plot([], [], color="gray", label=r"$\mathcal{G}_z\mathbf{r}=(-y,\,x)$")
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title("函數的轉動：流場由生成元 $\\mathcal{G}_z$ 決定")
        ax.legend(loc="lower left")


@demo("5.4C", "角動量矩陣 J_x, J_y, J_z（(5.4.25)）與向量錐（Fig. 5.4.4）", pages="pp. 345–348")
def angular_momentum_matrices(d, j=2):
    js = [F(1, 2), F(1), F(3, 2), F(2)]
    dif = comm = cas = 0.0
    for jj in js:
        M = {k: np.asarray(v, complex) for k, v in RT.jmat(jj).items()}
        own = _jm(jj)
        dif = max(dif, *(np.abs(M[k] - own[k]).max() for k in ("Jx", "Jy", "Jz")))
        comm = max(comm, np.abs(_comm(M["Jx"], M["Jy"]) - 1j * M["Jz"]).max())
        J2 = M["Jx"] @ M["Jx"] + M["Jy"] @ M["Jy"] + M["Jz"] @ M["Jz"]
        cas = max(cas, np.abs(J2 - float(jj * (jj + 1)) * np.eye(len(J2))).max())
    Mj = {k: np.asarray(v, complex) for k, v in RT.jmat(F(j)).items()}
    for k in ("Jx", "Jy", "Jz", "Jp"):
        d.value(f"{k}（j = {j}）", Mj[k])
    ms = _ms(j)
    th = d.value("錐角 θ^j_m（度）", np.array([RT.cone_theta(j, m) for m in ms]))
    perp = np.diag(Mj["Jx"] @ Mj["Jx"] + Mj["Jy"] @ Mj["Jy"]).real
    th_own = np.degrees(np.arctan2(np.sqrt(perp), ms))
    slant = d.value("斜高 √(j(j+1))", math.sqrt(float(F(j) * (F(j) + 1))))
    Jxb = _n(RT.J2_JX_BOOK)
    Jy2 = np.asarray(RT.jmat(2)["Jy"], complex)
    J2b = Jxb @ Jxb + Jy2 @ Jy2 + np.diag(_ms(2) ** 2)
    d.say("(5.4.21)–(5.4.24)：J_z|j m⟩ = m|j m⟩、J²|j m⟩ = j(j+1)|j m⟩、J±|j m⟩ = √((j∓m)(j±m+1))|j m±1⟩；J_x = (J₊+J₋)/2、J_y = (J₊−J₋)/2i。")
    d.say("(5.4.25)ₓ：j = 1 的 J_x = (√2/2)[[0,1,0],[1,0,1],[0,1,0]]；j = 3/2 次對角 √3/2, 1, √3/2；j = 2 次對角 1, √6/2, √6/2, 1。")
    d.say("書上筆誤：j = 2 的 𝒟²(J_x)、𝒟²(J_y) 中間四格印 √3/2，應為 √6/2（照印的矩陣不滿足 J² = 6）；表頭 j = ½ 的第二個 ket 少了負號。")
    d.say(f"向量錐（Fig. 5.4.4）：斜高 √(j(j+1)) = {slant:.4f}、高 m；cos θ = m/√(j(j+1))：" + "、".join(f"{t:.2f}°" for t in th) + "。")
    d.say("第二種算法：由矩陣算 ⟨J_x² + J_y²⟩ = j(j+1) − m² 反求錐角；|m| 小的錐，J_x、J_y 最不確定。")
    d.check("RT.jmat ＝ 自建 (5.4.21)–(5.4.25)（j = ½…2，最大差）", dif, 0.0, tol=1e-12)
    d.check("[J_x, J_y] = iJ_z（j = ½…2）", comm, 0.0, tol=1e-12)
    d.check("J² = j(j+1)·1（j = ½…2）", cas, 0.0, tol=1e-12)
    d.check("sympy：j = 1 的 J_x = (√2/2)[[0,1,0],[1,0,1],[0,1,0]]", RT.jmat(1, exact=True)["Jx"],
            sp.sqrt(2) / 2 * sp.Matrix([[0, 1, 0], [1, 0, 1], [0, 1, 0]]))
    d.check_true("照印 j = 2 的 J_x 不滿足 J² = 6", np.abs(J2b - 6 * np.eye(5)).max() > 0.1)
    d.check("錐角：cos θ = m/√(j(j+1)) ＝ 由 ⟨J_x²+J_y²⟩ 反算", th, th_own)
    if j == 2:
        d.check("卡片 35.26, 65.91, 90.00, 114.09, 144.74", th, [35.26, 65.91, 90.0, 114.09, 144.74], tol=5e-3)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        tt = np.linspace(0, 2 * np.pi, 200)
        ax.plot(slant * np.sin(tt), slant * np.cos(tt), color="gray", lw=0.8)
        for k, m in enumerate(ms):
            r = math.sqrt(max(slant ** 2 - m * m, 0))
            col = PALETTE[k % 10]
            ax.plot([-r, 0, r], [m, 0, m], color=col, lw=1.5, label=f"m = {m:g}（{th[k]:.2f}°）")
            ax.plot([-r, r], [m, m], ":", color=col)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$J_\perp$")
        ax.set_ylabel(r"$J_z$")
        ax.set_title(f"向量錐（j = {j}）")
        ax.legend(loc="center left", fontsize=7, bbox_to_anchor=(1.0, 0.5))
        ax2 = fig.add_subplot(1, 2, 2)
        A = Mj["Jx"].real
        ax2.imshow(A, cmap="Blues")
        for a in range(A.shape[0]):
            for b in range(A.shape[1]):
                ax2.text(b, a, f"{A[a, b]:.3f}" if abs(A[a, b]) > 1e-12 else "0", ha="center", va="center", fontsize=8)
        ax2.set_xticks(range(len(ms)))
        ax2.set_xticklabels([f"{m:g}" for m in ms])
        ax2.set_yticks(range(len(ms)))
        ax2.set_yticklabels([f"{m:g}" for m in ms])
        ax2.set_xlabel("m")
        ax2.set_ylabel("m'")
        ax2.grid(False)
        ax2.set_title(f"$J_x$（j = {j}）")


@demo("5.4D", "D^j(0β0) 三種算法：Wigner 公式、e^{−iβJy}、Schwinger 振子", pages="pp. 348–353")
def wigner_d_three_ways(d, j=2, beta=60.0, m=1, npts=91):
    A = d.value(f"d^{j}(β)", RT.wigner_d(j, beta))
    B = expm(-1j * beta * DEG * _jm(j)["Jy"])
    C = RT.D_schwinger(j, beta)
    ds = RT.d_sym(j)
    Snum = _n(ds.subs(list(ds.free_symbols)[0], beta * DEG))
    D1 = d.value("d¹(60°)", RT.wigner_d(1, 60))
    Dh = d.value("d^{1/2}(60°)", RT.wigner_d(0.5, 60))
    bo = d.value("照印 (5.4.35) 的 (DDᵀ)₁₁（β = 0.7）", RT.d2_book_orthogonality(0.7))
    ms = _ms(j)
    col = list(ms).index(float(m))
    bs = d.value("β 細格", np.linspace(0, 180, npts))
    curves = d.value(f"d^j_{{m'm}}(β)，m = {m}", np.array([RT.wigner_d(j, b)[:, col].real for b in bs]))
    sym = RT.d_symmetry_checks(j)
    d.say("(5.4.26)–(5.4.28)：𝒟^j_{m'm}(αβγ) = ⟨j m'|R(αβγ)|j m⟩ = e^{−im'α} d^j_{m'm}(β) e^{−imγ}。")
    d.say("(5.4.30)、(5.4.33)：d^{1/2}(β) = [[cos β/2, −sin β/2], [sin β/2, cos β/2]]；d¹(60°) 的中間元 cos 60° = 0.5。")
    d.say("(5.4.36)–(5.4.45) Schwinger：|j m⟩ ∝ (a↑†)^{j+m}(a↓†)^{j−m}|00⟩，轉 a† 再二項式展開 ⇒ Wigner 公式；三種算法一致。")
    d.say("書上筆誤：(5.4.35) 印錯四格 (1,2)、(1,4)、(3,4)、(4,1)；照印的矩陣 β = 0.7 時 (DDᵀ)₁₁ = 1.3174，不正交。")
    d.say("書上筆誤：(5.4.43)–(5.4.44) 的前因子應為 [(j+n)!(j−n)!]^{1/2}，最後一個 a↑† 應為 a↓†。")
    d.check("Wigner 公式 ＝ expm(−iβJ_y)（自建 J_y）", A, B, tol=1e-10)
    d.check("Wigner 公式 ＝ Schwinger 多項式", A, C, tol=1e-10)
    d.check("sympy d_sym(j) 代入 β", Snum, A, tol=1e-10)
    if j == 2:
        d.check("更正的 (5.4.35) RT.D2_SYM ＝ 數值", _n(RT.D2_SYM.subs(list(RT.D2_SYM.free_symbols)[0], beta * DEG)), A, tol=1e-10)
    d.check("卡片 d¹(60°)", D1, [[0.75, -0.6124, 0.25], [0.6124, 0.5, -0.6124], [0.25, 0.6124, 0.75]], tol=5e-5)
    d.check("卡片 d^{1/2}(60°)", Dh, [[0.8660, -0.5], [0.5, 0.8660]], tol=5e-5)
    d.check("照印 (5.4.35)：(DDᵀ)₁₁ = 1.3174 ≠ 1", bo, 1.3174, tol=5e-5)
    d.check("習題 5.4.6 的四個對稱關係", list(sym.values()), [True] * len(sym))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, mp in enumerate(ms):
            ax.plot(bs, curves[:, k], color=PALETTE[k % 10], label=f"m' = {mp:g}")
        ax.axvline(beta, color="gray", ls=":")
        ax.set_xlabel("β（度）")
        ax.set_ylabel(f"$d^{{{j}}}_{{m'\\,{m}}}(\\beta)$")
        ax.set_title(f"j = {j}、m = {m} 的一行")
        ax.legend(loc="lower left", fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        Ar = A.real
        ax2.imshow(Ar, cmap="RdBu_r", vmin=-1, vmax=1)
        for a in range(Ar.shape[0]):
            for b in range(Ar.shape[1]):
                ax2.text(b, a, f"{Ar[a, b]:.3f}", ha="center", va="center", fontsize=7)
        ax2.set_xticks(range(len(ms)))
        ax2.set_xticklabels([f"{x:g}" for x in ms])
        ax2.set_yticks(range(len(ms)))
        ax2.set_yticklabels([f"{x:g}" for x in ms])
        ax2.set_xlabel("m")
        ax2.set_ylabel("m'")
        ax2.grid(False)
        ax2.set_title(f"$d^{{{j}}}$({beta:g}°)")


@demo("5.4D", "射線表示：D^{1/2}(360°) = −1、么正關係 (5.4.46) 與圓向量基底", pages="pp. 348–353")
def spinor_ray_sign(d, alpha=20.0, beta=50.0, gamma=70.0, other=(110.0, 140.0, -30.0), j=1.5, npts=241):
    D360 = {jj: RT.wigner_D(jj, 360, 0, 0) for jj in (0.5, 1, 1.5, 2)}
    d.value("𝒟^j(360°00) 的號（j = ½, 1, 3/2, 2）", [D360[jj][0, 0].real for jj in D360])
    Dpi = RT.wigner_D(0.5, 180, 0, 0)
    e12 = RT.euler_from_matrix(RT.euler_matrix(alpha, beta, gamma) @ RT.euler_matrix(*other))
    prod = RT.su2_euler(alpha, beta, gamma) @ RT.su2_euler(*other)
    U12 = RT.su2_euler(*e12)
    sign = d.value("射線號 ω_{RR'}", 1 if np.allclose(prod, U12) else (-1 if np.allclose(prod, -U12) else 0))
    Dj = RT.wigner_D(j, alpha, beta, gamma)
    good = RT.wigner_D(j, -gamma, -beta, -alpha).T
    bad = RT.wigner_D(j, -alpha, -beta, -gamma).T
    T = d.value("圓向量基底 T", RT.CIRC_T)
    ws = d.value("ω 細格", np.linspace(0, 720, npts))
    chis = d.value("χ^j(ω)（j = ½, 1, 3/2, 2）", np.array([[RT.chi(jj, w) for w in ws] for jj in (0.5, 1, 1.5, 2)]))
    axis = np.array([1.0, 2.0, 2.0]) / 3
    tr_axis = [np.trace(RT.D_axis(jj, axis, w)).real for jj in (0.5, 1.5) for w in (100, 300, 500)]
    d.say("(5.4.31)：𝒟^{1/2}(π00)² = −1；𝒟^{1/2}(360°00) = −1，整數 j 則 +1：半整數 j 轉一圈變號。")
    d.say(f"(5.4.32) 射線表示：𝒟(R)𝒟(R') = ω_{{RR'}}𝒟(RR')，ω = ±1（例：({alpha:g},{beta:g},{gamma:g})·{other} 的號 {sign:+d}）。")
    d.say("(5.4.46) O3：𝒟^{j±}(IR) = ±𝒟^j(R)；么正：𝒟^{j*}_{mn}(αβγ) = 𝒟^j_{nm}(−γ,−β,−α)（取 † 要把次序反過來）。")
    d.say("書上筆誤：p. 353 寫 𝒟^j_{nm}(−α,−β,−γ)，只在 α = γ 時成立。")
    d.say("(5.4.33) 的基底是圓向量 −(x+iy)/√2, z, (x−iy)/√2：T†R(αβγ)T = 𝒟¹(αβγ)（習題 5.4.2）。")
    d.say("特徵標只看轉角：χ^j(ω) = sin((j+½)ω)/sin(ω/2)（任何軸）；半整數 j 的週期是 720°。")
    d.check("𝒟^j(360°00) = (−1)^{2j}·1", [np.abs(D360[jj] - (-1) ** int(2 * jj) * np.eye(int(2 * jj + 1))).max() for jj in D360], [0] * 4, tol=1e-12)
    d.check("(5.4.31) 𝒟^{1/2}(π00)² = −1", Dpi @ Dpi, -np.eye(2))
    d.check_true("射線：𝒟^{1/2}(R)𝒟^{1/2}(R') = ±𝒟^{1/2}(RR')", sign in (1, -1))
    d.check("(5.4.46) 更正：𝒟^{j*}(αβγ) = 𝒟^j(−γ,−β,−α)ᵀ", Dj.conj(), good)
    d.check_true("照印 𝒟^j(−α,−β,−γ)ᵀ ≠ 𝒟^{j*}（α ≠ γ）", not np.allclose(Dj.conj(), bad))
    d.check("T†R(αβγ)T ＝ 𝒟¹(αβγ)", T.conj().T @ RT.euler_matrix(alpha, beta, gamma) @ T, RT.wigner_D(1, alpha, beta, gamma))
    d.check("Tr 𝒟^j(繞任意軸 ω) ＝ RT.chi(j, ω)", tr_axis, [RT.chi(jj, w) for jj in (0.5, 1.5) for w in (100, 300, 500)])
    d.check("RT.chi ＝ 自建極限公式 _chi", chis[:, ::40], np.array([[_chi(jj, w) for w in ws[::40]] for jj in (0.5, 1, 1.5, 2)]))

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        for k, jj in enumerate((0.5, 1, 1.5, 2)):
            lab = r"$j=\frac{1}{2}$" if jj == 0.5 else (r"$j=\frac{3}{2}$" if jj == 1.5 else f"j = {jj:g}")
            ax.plot(ws, chis[k], color=PALETTE[k], label=lab, ls="-" if jj % 1 else "--")
        ax.axvline(360, color="gray", ls=":")
        ax.set_xlabel("ω（度）")
        ax.set_ylabel(r"$\chi^j(\omega)=\mathrm{Tr}\,\mathcal{D}^j$")
        ax.set_title("半整數 j：轉 360° 特徵標變號，720° 才回來")
        ax.legend(loc="lower left", ncol=2)


# ================================================================ §5.5
@demo("5.5A", "D^{1/2} 旋量 ＝ 四元數：(5.5.1)–(5.5.10)", pages="pp. 353–357")
def quaternion_spinor_product(d, alpha=50.0, beta=60.0, gamma=70.0, second=(0.0, 90.0, 90.0), npts=145, seed=7):
    phi, theta, omega = RT.euler_to_darboux(alpha, beta, gamma)
    Ue = d.value("𝒟^{1/2}(αβγ)", RT.su2_euler(alpha, beta, gamma))
    Ud = RT.su2_darboux(phi, theta, omega)
    a, b, g, w, th, ph = (x * DEG for x in (alpha, beta, gamma, omega, theta, phi))
    lhs = [math.cos((a + g) / 2) * math.cos(b / 2), math.sin((a + g) / 2) * math.cos(b / 2),
           math.cos((g - a) / 2) * math.sin(b / 2), math.sin((g - a) / 2) * math.sin(b / 2)]
    rhs = [math.cos(w / 2), math.sin(w / 2) * math.cos(th), math.sin(w / 2) * math.sin(th) * math.sin(ph),
           math.sin(w / 2) * math.sin(th) * math.cos(ph)]
    d.value("(5.5.2) 四式的左邊", lhs)
    q = [1j * s for s in PAULI3]
    rng = np.random.default_rng(seed)
    A_, B_ = rng.normal(size=3), rng.normal(size=3)
    dot = lambda v: sum(c * s for c, s in zip(v, PAULI3))
    c, v = RT.su2_product((phi, theta, omega), second)
    U2 = RT.su2_darboux(*second) @ Ud
    ws = d.value("ω 細格", np.linspace(0, 720, npts))
    quats = d.value("四元數 (q0, qx, qy, qz) 對 ω", np.array([_quat(RT.su2_darboux(phi, theta, x)) for x in ws]))
    d.say("五個曲柄 R[φθω] = R(φ00)R(0θ0)R(ω00)R(0−θ0)R(−φ00) ⇒ (5.5.1)：𝒟^{1/2}[φθω] = cos(ω/2)·1 − i sin(ω/2) ω̂·σ。")
    d.say(f"比較 (5.4.30) 得 (5.5.2) 四式；({alpha:g},{beta:g},{gamma:g})：cos(ω/2) = {lhs[0]:.4f} ⇒ ω = {omega:.2f}°。")
    d.say("(5.5.3)：q_k = iσ_k = 2i𝒟^{1/2}(J_k)，q_k² = −1、q_xq_y = −q_z；Hamilton 的 ijk 對應 R_k = −q_k。")
    d.say("(5.5.7) Pauli 恆等式 (A·σ)(B·σ) = A·B + i(A×B)·σ ⇒ (5.5.10) 兩個轉動的合成公式。")
    d.say("(5.5.11)–(5.5.16) 球面三角形：cos(13) = cos(23)cos(12) − sin(23)sin(12) ω̂'·ω̂，與 (5.5.10) 同形——Hamilton 弧有了代數證明。")
    d.say("書上筆誤：(5.5.6) 第三項 (ω̂·σ)(ω̂·σ) 應為 (ω̂'·σ)(ω̂·σ)；p. 354 引的 (5.5.12) 應為 (5.4.25)。")
    d.check("(5.5.1) 𝒟^{1/2}[φθω] ＝ (5.4.30) 𝒟^{1/2}(αβγ)", Ud, Ue)
    d.check("(5.5.2) 四式兩邊相等", lhs, rhs)
    d.check("q_x² = −1、q_xq_y = −q_z、q_yq_z = −q_x", [q[0] @ q[0], q[0] @ q[1], q[1] @ q[2]], [-np.eye(2), -q[2], -q[0]])
    d.check("(5.5.7) Pauli 恆等式（隨機向量）", dot(A_) @ dot(B_), (A_ @ B_) * np.eye(2) + 1j * dot(np.cross(A_, B_)))
    d.check("(5.5.10) 公式 ＝ SU(2) 矩陣乘積", np.r_[c, v], _quat(U2))
    if (alpha, beta, gamma) == (50.0, 60.0, 70.0):
        d.check("卡片 𝒟^{1/2}(50,60,70)", Ue, [[0.4330 - 0.75j, -0.4924 - 0.0868j], [0.4924 - 0.0868j, 0.4330 + 0.75j]], tol=5e-5)

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        for k, nm in enumerate(["q_0", "q_x", "q_y", "q_z"]):
            ax.plot(ws, quats[:, k], color=PALETTE[k], label=f"${nm}$")
        for x in (omega, omega + 360):
            ax.axvline(x, color="gray", ls=":")
        ax.set_xlabel("ω（度）")
        ax.set_ylabel("四元數分量")
        ax.set_title(f"$\\mathcal{{D}}^{{1/2}}$[{phi:.0f}°, {theta:.2f}°, ω]：ω 與 ω+360° 只差一個號")
        ax.legend(loc="lower left", ncol=4)


@demo("5.5B", "自旋 j 的極化實驗：通道機率 |D^j_{m'm}(0β0)|²（Fig. 5.5.2–5.5.5）", pages="pp. 357–362")
def spin_j_polarization(d, j=2, m=1, beta=60.0, j6=6, jbig=20, npts=91):
    ms = _ms(j)
    P = d.value(f"P(m')（j = {j}、m = {m}、β = {beta:g}°）", RT.sg_probs(j, m, beta))
    col = list(ms).index(float(m))
    Pown = np.abs(expm(-1j * beta * DEG * _jm(j)["Jy"])[:, col]) ** 2
    mean = d.value("⟨m'⟩", float(ms @ P))
    amps = d.value(f"振幅 𝒟^{j6}_{{m'{j6}}}(0β0)", RT.sg_amps(j6, j6, beta))
    mp6 = _ms(j6)
    c2, s2 = math.cos(beta * DEG / 2), math.sin(beta * DEG / 2)
    amps_own = np.array([math.sqrt(comb(2 * j6, j6 + x, exact=True)) * c2 ** (j6 + x) * s2 ** (j6 - x) for x in mp6])
    mpb = _ms(jbig)
    Pb = d.value(f"P(m')（j = {jbig}）", RT.sg_probs(jbig, jbig, beta))
    mb = d.value("j 大：⟨m'⟩", float(mpb @ Pb))
    sb = d.value("j 大：σ", math.sqrt(float(mpb ** 2 @ Pb) - mb ** 2))
    d.value("j 大：最大機率", float(Pb.max()))
    cone = d.value("古典錐 j = 10⁴：（精確, 更正近似, 照印近似）", RT.cone_angle(10 ** 4))
    jj = 10 ** 4
    bs = d.value("β 細格", np.linspace(0, 180, npts))
    curves = d.value("P(m') 對 β", np.array([RT.sg_probs(j, m, x) for x in bs]))
    d.say("轉過的 |j m⟩ 進入未轉的分析器，落進 m' 通道的機率 = |𝒟^j_{m'm}(0β0)|²；j = ½：cos²(β/2)、sin²(β/2)。")
    d.say(f"Fig. 5.5.2：j = {j}、m = {m}、β = {beta:g}°：" + "、".join(f"{x:.4f}" for x in P) + "（β = 180° 時全到 m' = −1）。")
    d.say(f"(5.5.18)：⟨m'⟩ = Σm'P = m cos β = {mean:.4f}。")
    d.say(f"Fig. 5.5.3：j = {j6} 的 |{j6} {j6}⟩ 轉 {beta:g}°：振幅 √C(12, 6+m') cos^{{6+m'}}(β/2) sin^{{6−m'}}(β/2)，最大在 m' ≈ 6cos β。")
    d.say(f"j = {jbig}：⟨m'⟩ = {mb:.4f} = j cos β，寬度 σ = √(j/2) sin β = {sb:.4f}——j 越大越集中在古典錐的邊上。")
    d.say(f"(5.5.17) 古典錐 θ = 2cos⁻¹[j/√(j(j+1))] ≈ 2cos⁻¹[j/(j+½)]：j = 10⁴ 為 {cone[0]:.4f}°。書上筆誤：近似式少了因子 2（照印只有 {cone[2]:.3f}°）。")
    d.check("模組 ＝ |expm(−iβJ_y)| ²（自建 J_y）", P, Pown)
    d.check("ΣP = 1、⟨m'⟩ = m cos β ＝ RT.mean_jz", [P.sum(), mean], [1.0, RT.mean_jz(j, m, beta)])
    d.check("⟨m'⟩ = m cos β", mean, m * math.cos(beta * DEG))
    d.check(f"j = {j6} 振幅 ＝ 二項式閉式", amps, amps_own)
    d.check(f"j = {jbig}：⟨m'⟩ = j cos β、σ = √(j/2) sin β", [mb, sb], [jbig * math.cos(beta * DEG), math.sqrt(jbig / 2) * math.sin(beta * DEG)])
    d.check("古典錐：模組精確值 ＝ 2cos⁻¹[j/√(j(j+1))]", cone[0], 2 * math.degrees(math.acos(jj / math.sqrt(jj * (jj + 1)))))
    d.check_true("照印近似 ≈ 精確值的一半（少了因子 2）", abs(cone[2] - cone[0] / 2) < 1e-3)
    if (j, m, beta) == (2, 1, 60.0):
        d.check("卡片 0.4219, 0, 0.2813, 0.2500, 0.0469", P, [0.4219, 0, 0.2813, 0.25, 0.0469], tol=5e-5)

    @d.plot(size=(11, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 3, 1)
        for k, x in enumerate(ms):
            ax.plot(bs, curves[:, k], color=PALETTE[k % 10], label=f"m' = {x:g}")
        ax.axvline(beta, color="gray", ls=":")
        ax.set_xlabel("β（度）")
        ax.set_ylabel("機率")
        ax.set_title(f"j = {j}、m = {m}")
        ax.legend(loc="upper center", fontsize=7)
        ax2 = fig.add_subplot(1, 3, 2)
        ax2.bar(mp6, amps, color=[PALETTE[0] if a >= 0 else PALETTE[1] for a in amps])
        ax2.axvline(j6 * math.cos(beta * DEG), color="gray", ls=":", label=r"$j\cos\beta$")
        ax2.set_xlabel("m'")
        ax2.set_ylabel("振幅")
        ax2.set_title(f"j = {j6}，|{j6} {j6}⟩ 轉 {beta:g}°")
        ax2.legend(loc="upper left")
        ax3 = fig.add_subplot(1, 3, 3)
        ax3.bar(mpb, Pb, color=PALETTE[2])
        ax3.axvline(mb, color="k", ls=":", label=f"⟨m'⟩ = {mb:.1f}")
        ax3.set_xlabel("m'")
        ax3.set_ylabel("機率")
        ax3.set_title(f"j = {jbig}：σ = {sb:.3f}")
        ax3.legend(loc="upper left")


@demo("5.5C", "量子轉子的能階：球形、對稱陀螺、Zeeman 與 Stark（Fig. 5.5.7）", pages="pp. 362–373")
def rotor_level_ladders(d, B=1.0, C_prolate=2.0, C_oblate=0.5, g=0.2, mu=0.2, Jmax=3, J_zeeman=1, J_stark=2):
    def ops(J):
        own = _jm(J)
        I = np.eye(int(2 * J + 1))
        lab = {k: np.kron(own[k], I) for k in ("Jx", "Jy", "Jz")}
        body = {k: np.kron(I, own[k].conj()) for k in ("Jx", "Jy", "Jz")}
        return lab, body, sum(lab[k] @ lab[k] for k in lab)
    cols, bad = {}, 0.0
    for name, kind, kw, Js in [("sphere", "sphere", {}, range(Jmax + 1)), ("prolate", "symmetric", {"C": C_prolate}, range(Jmax + 1)),
                               ("oblate", "symmetric", {"C": C_oblate}, range(Jmax + 1)), ("zeeman", "zeeman", {"g": g}, [J_zeeman]),
                               ("stark", "stark", {"mu": mu}, [J_stark])]:
        lv = []
        for J in Js:
            lab, body, J2 = ops(J)
            H = B * J2
            if kind == "symmetric":
                H = H + (kw["C"] - B) * body["Jz"] @ body["Jz"]
            elif kind == "zeeman":
                H = H + g * lab["Jz"]
            elif kind == "stark":
                H = H + mu * lab["Jz"] @ lab["Jz"]
            num = _group(np.linalg.eigvalsh(H))
            form = sorted(RT.rotor_formula(kind, J, B=B, **kw))
            bad = max(bad, abs(len(num) - len(form)) + sum(abs(a[0] - b[0]) + abs(a[1] - b[1]) for a, b in zip(num, form)))
            lv += [(J, e, k) for e, k in num]
        cols[name] = d.value(f"{name}：(J, E, 簡併)", lv)
    lab, body, J2 = ops(Jmax)
    d.say("(5.5.23)–(5.5.25) 轉子波函數 r^j_{mn} = 𝒟^{j*}_{mn}√(2j+1)：m 是實驗室投影、n 是本體投影，每個 J 有 (2J+1)² 個態。")
    d.say("(5.5.43)–(5.5.46) 本體算子用 Jahn 的反轉算子：J_x̄ = J_x*，[J_x̄, J_ȳ] = −iJ_z̄，而且與實驗室的 J_k 全部對易。")
    d.say(f"(5.5.49) 球形 H = BJ²：E = BJ(J+1)，簡併 (2J+1)²；(5.5.52) 對稱陀螺 H = BJ² + (C−B)J_z̄²：長形 C = {C_prolate:g}、扁形 C = {C_oblate:g}。")
    d.say(f"(5.5.55)–(5.5.58) 實驗室微擾：Zeeman gJ_z（g = {g:g}）分開 m，Stark μJ_z²（μ = {mu:g}）只分 |m|。")
    d.say("(5.5.59) 對稱 G^{ROTOR} = M^{LAB} × N̄^{BODY}：球形 O3 × Ō3、對稱 O3 × Ō2、不對稱 O3 × D̄2。")
    d.say("書上筆誤：(5.5.25) 的 √(2l+1) 應為 √(2j+1)；(5.5.53) 第二項 /2I_x̄ 應為 /2I_ȳ；(5.5.57) 的 “+” 應為 “=”。")
    d.check("公式 ＝ |J m n⟩ 空間（自建 J ⊗ 1、1 ⊗ J*）數值對角化（全部欄）", bad, 0.0, tol=1e-6)
    d.check(f"[J_x̄, J_ȳ] = −iJ_z̄（J = {Jmax}）", _comm(body["Jx"], body["Jy"]), -1j * body["Jz"])
    d.check("本體與實驗室對易", max(np.abs(_comm(lab[a], body[b])).max() for a in lab for b in body), 0.0, tol=1e-12)
    d.check("自建本體算子 ＝ RT.rotor_ops", [body[k] for k in ("Jx", "Jy", "Jz")], [np.asarray(RT.rotor_ops(Jmax)["body"][k]) for k in ("Jx", "Jy", "Jz")])
    if (B, C_prolate, C_oblate, g, mu, Jmax) == (1.0, 2.0, 0.5, 0.2, 0.2, 3):
        d.check("卡片：球形 0,2,6,12（1,9,25,49）", [(e, k) for J, e, k in cols["sphere"]], [(0, 1), (2, 9), (6, 25), (12, 49)])
        d.check("卡片：長形 J=2：6,7,10；扁形 J=2：4,5.5,6", [[e for J, e, k in cols["prolate"] if J == 2], [e for J, e, k in cols["oblate"] if J == 2]],
                [[6, 7, 10], [4, 5.5, 6]])
        d.check("卡片：Zeeman 1.8, 2.0, 2.2；Stark 6.0, 6.2, 6.8", [[e for J, e, k in cols["zeeman"]], [e for J, e, k in cols["stark"]]],
                [[1.8, 2.0, 2.2], [6.0, 6.2, 6.8]])

    @d.plot(size=(9, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        names = [("sphere", "球形"), ("prolate", f"長形 C={C_prolate:g}"), ("oblate", f"扁形 C={C_oblate:g}"),
                 ("zeeman", f"Zeeman J={J_zeeman}"), ("stark", f"Stark J={J_stark}")]
        for x, (key, lab) in enumerate(names):
            for J, e, k in cols[key]:
                ax.hlines(e, x - 0.3, x + 0.3, color=PALETTE[J % 10], lw=2)
                if key == "sphere":
                    ax.text(x + 0.33, e, f"J={J}（{k}）", va="center", fontsize=7)
            if key in ("zeeman", "stark"):
                es_ = [e for J, e, k in cols[key]]
                ax.text(x, max(es_) + 0.8, "、".join(f"{e:.1f}" for e in es_), ha="center", fontsize=7)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([lab for _, lab in names])
        ax.set_xlim(-0.5, len(names) - 0.2)
        ax.set_ylabel("能量（B = 1）")
        ax.set_title("轉子能階（顏色 = J；括號 = 簡併 (2J+1)²）")
        ax.grid(axis="x", visible=False)


@demo("5.5C", "不對稱陀螺 H = AJ_x̄² + BJ_ȳ² + CJ_z̄²（(5.5.53)–(5.5.54)、習題 5.5.4）", pages="pp. 369–373")
def asymmetric_rotor(d, A=0.5, B=0.25, C=1 / 6, J=2, Jmax=3, npts=41):
    num = [e for e, k in RT.rotor_levels("asymmetric", J, A=A, B=B, C=C)]
    mat = np.linalg.eigvalsh(RT.asym_matrix_formula(J, A, B, C))
    ob = {k: v.conj() for k, v in _jm(J).items()}
    own = np.linalg.eigvalsh(A * ob["Jx"] @ ob["Jx"] + B * ob["Jy"] @ ob["Jy"] + C * ob["Jz"] @ ob["Jz"])
    d.value(f"J = {J} 能階", np.array(num))
    d.value("(5.5.54) 矩陣", RT.asym_matrix_formula(J, A, B, C))
    s = math.sqrt(A * A + B * B + C * C - A * B - B * C - C * A)
    closed2 = sorted([2 * (A + B + C) - 2 * s, A + B + 4 * C, A + 4 * B + C, 4 * A + B + C, 2 * (A + B + C) + 2 * s])
    e1 = np.linalg.eigvalsh(RT.asym_matrix_formula(1, A, B, C))
    Bs = np.linspace(C, A, npts)
    kappa = d.value("κ = (2B − A − C)/(A − C)", (2 * Bs - A - C) / (A - C))
    corr = d.value("相關圖：各 J 的能階對 κ", {JJ: np.array([np.linalg.eigvalsh(RT.asym_matrix_formula(JJ, A, b, C)) for b in Bs]) for JJ in range(Jmax + 1)})
    pro = sorted(C * Jmax * (Jmax + 1) + (A - C) * k * k for k in range(-Jmax, Jmax + 1))
    obl = sorted(A * Jmax * (Jmax + 1) + (C - A) * k * k for k in range(-Jmax, Jmax + 1))
    d.say("(5.5.53) 不對稱陀螺：A = 1/2I_x̄、B = 1/2I_ȳ、C = 1/2I_z̄；本體 |J n⟩ 基底裡只有 n → n、n ± 2 的矩陣元（(5.5.54)）。")
    d.say(f"習題 5.5.4(c)（A, B, C = {A:.4g}, {B:.4g}, {C:.4g}）：J = 1 為 B+C, A+C, A+B = " + "、".join(f"{x:.4f}" for x in e1) + "。")
    d.say("J = 2：2(A+B+C) ∓ 2√(A²+B²+C²−AB−BC−CA)、A+B+4C、A+4B+C、4A+B+C = " + "、".join(f"{x:.4f}" for x in closed2) + "。")
    d.say("相關圖：B 從 C（繞 x̄ 的長形）連續變到 A（繞 z̄ 的扁形），每條能階的 2J+1 重 m 簡併不變。")
    d.say("書上筆誤：(5.5.53) 第二項的 2I_x̄ 應為 2I_ȳ。")
    d.check("RT.rotor_levels ＝ (5.5.54) 矩陣本徵值", num, mat)
    d.check("(5.5.54) ＝ 自建本體算子 AJ_x̄² + BJ_ȳ² + CJ_z̄²", mat, own)
    if J == 2:
        d.check("J = 2 閉式", mat, closed2)
    d.check("J = 1：B+C, A+C, A+B", e1, sorted([B + C, A + C, A + B]))
    d.check("端點 B = C：長形（繞 x̄）CJ(J+1) + (A−C)k²", corr[Jmax][0], pro)
    d.check("端點 B = A：扁形（繞 z̄）AJ(J+1) + (C−A)k²", corr[Jmax][-1], obl)
    if (A, B, C, J) == (0.5, 0.25, 1 / 6, 2):
        d.check("卡片 1.2324, 1.4167, 1.6667, 2.4167, 2.4343", mat, [1.2324, 1.4167, 1.6667, 2.4167, 2.4343], tol=5e-5)

    @d.plot(size=(7, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        for JJ in range(Jmax + 1):
            for k in range(corr[JJ].shape[1]):
                ax.plot(kappa, corr[JJ][:, k], color=PALETTE[JJ], lw=1.4, label=f"J = {JJ}" if k == 0 else None)
        kb = (2 * B - A - C) / (A - C)
        ax.axvline(kb, color="gray", ls=":", label=f"B = {B:g}")
        ax.set_xlabel("κ（−1：長形，+1：扁形）")
        ax.set_ylabel("能量")
        ax.set_title(f"不對稱陀螺相關圖（A = {A:.3g}、C = {C:.3g}）")
        ax.legend(loc="upper left")


@demo("5.5D", "球諧 ＝ n = 0 的轉動矩陣：√(4π)Y^ℓ_m(β,α) = √(2ℓ+1)D^{ℓ*}_{m0}", pages="pp. 373–376")
def spherical_harmonics_from_D(d, l=2, theta=50.0, phi=30.0, tilt=40.0, nq=12, npts=241):
    th, ph = theta * DEG, phi * DEG
    ms = list(range(l, -l - 1, -1))
    Ym = d.value(f"Y^{l}_m(θ, φ)（m = {l}…−{l}）", np.array([RT.ylm(l, m, th, ph) for m in ms]))
    YD = np.array([RT.ylm_from_D(l, m, th, ph) for m in ms])
    Yo = np.array([_ylm(l, m, th, ph) for m in ms])
    D1 = np.conj(RT.wigner_D(1, phi, theta, 0)[:, 1])
    D1f = np.array([-np.exp(1j * ph) * math.sin(th) / math.sqrt(2), math.cos(th), np.exp(-1j * ph) * math.sin(th) / math.sqrt(2)])
    xg, wg = np.polynomial.legendre.leggauss(nq)
    pg = np.arange(2 * nq) * np.pi / nq
    TH, PH = np.meshgrid(np.arccos(xg), pg, indexing="ij")
    W = np.outer(wg, np.full(2 * nq, np.pi / nq))
    funcs = [_ylm(L, M, TH, PH) for L in range(3) for M in range(-L, L + 1)]
    gram = np.array([[np.sum(W * np.conj(f1) * f2) for f2 in funcs] for f1 in funcs])
    rot = RT.rotated_ylm(l, 0, (0.0, tilt, 0.0), th, ph)
    t = d.value("大圓參數 t（xz 平面）", np.linspace(0, 2 * np.pi, npts))
    tt, pp = np.arccos(np.cos(t)), np.where(np.sin(t) >= -1e-12, 0.0, np.pi)
    Dcol = RT.wigner_D(l, 0, tilt, 0)[:, l]
    Y0 = d.value(f"|Y^{l}_0| 沿大圓", np.abs(np.array([_ylm(l, 0, a, b) for a, b in zip(tt, pp)])))
    YR = d.value(f"|轉過的 Y^{l}_0|（β = {tilt:g}°）", np.abs(np.array([sum(Dcol[k] * _ylm(l, m, a, b) for k, m in enumerate(ms)) for a, b in zip(tt, pp)])))
    t2 = (t - tilt * DEG) % (2 * np.pi)
    Ysh = np.abs(np.array([_ylm(l, 0, a, b) for a, b in zip(np.arccos(np.cos(t2)), np.where(np.sin(t2) >= -1e-12, 0.0, np.pi))]))
    d.say("(5.5.61)–(5.5.63) 線性分子：R(00γ)|000⟩ = |000⟩ 的局部對稱 ⇒ 只剩本體投影 n = 0 的轉子態。")
    d.say("(5.5.65)：r^ℓ_{m0} = √(2ℓ+1)𝒟^{ℓ*}_{m0}(αβ·) = √(4π) Y^ℓ_m(β, α)；球諧就是 n = 0 的轉動矩陣（含 Condon–Shortley 號 (5.5.71)）。")
    d.say("(5.5.64a)：𝒟^{1*}_{m0} = (−e^{iα} sin β/√2, cos β, e^{−iα} sin β/√2)。")
    d.say("(5.5.70a) 轉過的球諧 Y^{R}_m = Σ_{m'} 𝒟^ℓ_{m'm} Y_{m'} ＝ 原函數在 R⁻¹r̂ 的值（Fig. 5.5.8–5.5.9）。")
    d.say(f"正交歸一：Gauss–Legendre（{nq} × {2 * nq} 點）對 ℓ ≤ 2 的 9 個球諧積分得單位矩陣。")
    d.check("RT.ylm ＝ RT.ylm_from_D", Ym, YD)
    d.check("RT.ylm ＝ 自建（scipy lpmv）", Ym, Yo)
    d.check("(5.5.64a) 𝒟^{1*}_{m0} 的閉式", D1, D1f)
    d.check("ℓ ≤ 2 的 9 個球諧正交歸一（數值積分）", gram, np.eye(9), tol=1e-10)
    d.check("(5.5.70a) RT.rotated_ylm：Σ𝒟Y ＝ Y(R⁻¹r̂)", rot[0], rot[1])
    d.check(f"大圓上 |Y^R| ＝ |Y|(t − {tilt:g}°)", YR, Ysh)

    @d.plot(size=(6.4, 4.8))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(Y0 * np.sin(t), Y0 * np.cos(t), color=PALETTE[0], label=f"$|Y^{l}_0|$")
        ax.plot(YR * np.sin(t), YR * np.cos(t), color=PALETTE[1], ls="--", label=f"轉 β = {tilt:g}° 後")
        r = 1.1 * Y0.max()
        ax.plot([0, r * math.sin(tilt * DEG)], [0, r * math.cos(tilt * DEG)], ":", color=PALETTE[1], label=r"$\bar z$")
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("z")
        ax.set_title("xz 平面上的極座標曲線（Fig. 5.5.9）")
        ax.legend(loc="lower left")


@demo("5.5D", "加法定理 (5.5.75)：P_ℓ(cos Θ) = (4π/(2ℓ+1)) Σ Y*_m(βα) Y_m(θφ)", pages="pp. 376–377")
def addition_theorem(d, l=3, beta=40.0, alpha=30.0, theta=70.0, phi=100.0, npts=73):
    lhs, rhs = RT.addition_theorem(l, beta, alpha, theta, phi)
    d.value("左邊 P_ℓ(cos Θ)", lhs)
    d.value("右邊 Σ", rhs)
    n1 = np.array([math.sin(beta * DEG) * math.cos(alpha * DEG), math.sin(beta * DEG) * math.sin(alpha * DEG), math.cos(beta * DEG)])
    sph = lambda t, p: np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
    cT = d.value("cos Θ", float(n1 @ sph(theta * DEG, phi * DEG)))
    own_r = sum(np.conj(_ylm(l, m, beta * DEG, alpha * DEG)) * _ylm(l, m, theta * DEG, phi * DEG) for m in range(-l, l + 1)) * 4 * np.pi / (2 * l + 1)
    ths = d.value("θ 細格（度）", np.linspace(0, 180, npts))
    left = d.value("P_ℓ(cos Θ) 對 θ", eval_legendre(l, n1 @ sph(ths * DEG, phi * DEG)))
    right = d.value("Σ 對 θ", np.array([(sum(np.conj(_ylm(l, m, beta * DEG, alpha * DEG)) * _ylm(l, m, x * DEG, phi * DEG)
                                              for m in range(-l, l + 1)) * 4 * np.pi / (2 * l + 1)).real for x in ths[::6]]))
    d.say("(5.5.67)：轉動群的乘法 R(αβ·)⁻¹R(φθ·) 寫成 𝒟 的乘積，取 n = 0 的元素就得到加法定理——更貼切的名字是「乘法定理」。")
    d.say(f"(5.5.75) 例：ℓ = {l}、(β, α) = ({beta:g}°, {alpha:g}°)、(θ, φ) = ({theta:g}°, {phi:g}°)：cos Θ = {cT:.4f}，兩邊都是 {lhs:.4f}。")
    d.say("第二種算法：scipy 的 Legendre 多項式 eval_legendre 與自建球諧（lpmv）直接求和。")
    d.say("圖：固定 φ 掃 θ，左邊的曲線與右邊的點重合。")
    d.check("模組兩邊相等", rhs, lhs)
    d.check("P_ℓ(cos Θ)（scipy）＝ 模組", eval_legendre(l, cT), lhs)
    d.check("RT.legendre ＝ scipy", RT.legendre(l, cT), eval_legendre(l, cT))
    d.check("自建球諧求和 ＝ 模組", own_r, lhs)
    d.check("整條曲線：左 ＝ 右", right, left[::6])
    if (l, beta, alpha, theta, phi) == (3, 40.0, 30.0, 70.0, 100.0):
        d.check("卡片 −0.4457", lhs, -0.4457, tol=5e-5)

    @d.plot(size=(7, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(ths, left, color=PALETTE[0], label=r"$P_\ell(\cos\Theta)$")
        ax.plot(ths[::6], right, "o", color=PALETTE[1], label=r"$\frac{4\pi}{2\ell+1}\sum_m Y^{*}_m Y_m$")
        ax.plot([theta], [lhs], "*", ms=12, color=PALETTE[2], label=f"例：{lhs:.4f}")
        ax.set_xlabel(f"θ（度；φ = {phi:g}°）")
        ax.set_ylabel("值")
        ax.set_title(f"加法定理（ℓ = {l}）")
        ax.legend(loc="lower left")


@demo("5.5E", "Euler 角裝置：角速度 ω = α̇ẑ + β̇ŷ' + γ̇z̄（(5.5.76)–(5.5.85)）", pages="pp. 377–382")
def euler_angle_velocities(d, alpha0=50.0, beta0=60.0, gamma0=70.0, rates=(0.7, 0.3, 1.1), tmax=4.0, npts=81, h=1e-5):
    ad, bd, gd = rates
    ang = lambda t: (alpha0 + math.degrees(ad * t), beta0 + math.degrees(bd * t), gamma0 + math.degrees(gd * t))

    def w_lab(t):
        a = ang(t)[0] * DEG
        return ad * np.array([0, 0, 1.0]) + bd * np.array([-math.sin(a), math.cos(a), 0]) + gd * RT.euler_matrix(*ang(t))[:, 2]
    ts = d.value("t", np.linspace(0, tmax, npts))
    WL = d.value("ω（實驗室分量）", np.array([w_lab(t) for t in ts]))
    WB = d.value("ω（本體分量）= Rᵀω", np.array([RT.euler_matrix(*ang(t)).T @ w_lab(t) for t in ts]))
    fd, anti = [], 0.0
    for t in ts[::10]:
        X = (RT.euler_matrix(*ang(t + h)) - RT.euler_matrix(*ang(t - h))) / (2 * h) @ RT.euler_matrix(*ang(t)).T
        anti = max(anti, np.abs(X + X.T).max())
        fd.append([X[2, 1], X[0, 2], X[1, 0]])
    betas = np.array([ang(t)[1] * DEG for t in ts])
    own = {k: _jm(1)[k].conj() for k in ("Jx", "Jy", "Jz")}
    d.say("(5.5.76) R(αβγ) 的 3×3 就是四層框架的方向餘弦；三個刻度盤 α、β、γ 是三個廣義座標。")
    d.say("(5.5.77)–(5.5.80) 角速度 ω = α̇ẑ + β̇ŷ'(α) + γ̇z̄，ŷ' = (−sin α, cos α, 0) 是第二支曲柄的軸。")
    d.say("第二種算法：數值微分 ṘRᵀ 是反對稱矩陣 [ω]×，讀出的 ω 與上式相同；本體分量 ω_body = Rᵀω。")
    d.say("(5.5.81)–(5.5.82)：ω_z = α̇ + γ̇cos β、ω_z̄ = γ̇ + α̇cos β；所以 J_z = J_α、J_z̄ = J_γ（(5.5.83)–(5.5.84)）。")
    d.say("(5.5.85)：[J_x, J_y] = iħJ_z，本體 [J_x̄, J_ȳ] = −iħJ_z̄。書上筆誤：p. 380 的 Figure 5.3.10 應為 Fig. 5.5.10。")
    d.check("ṘRᵀ 反對稱", anti, 0.0, tol=1e-6)
    d.check("ṘRᵀ 讀出的 ω ＝ α̇ẑ + β̇ŷ' + γ̇z̄", np.array(fd), WL[::10], tol=1e-6)
    d.check("ω_z = α̇ + γ̇cos β、ω_z̄ = γ̇ + α̇cos β", [WL[:, 2], WB[:, 2]], [ad + gd * np.cos(betas), gd + ad * np.cos(betas)])
    d.check("|ω| 在兩個座標系相同", np.linalg.norm(WL, axis=1), np.linalg.norm(WB, axis=1))
    d.check("(5.5.85) 本體 [J_x̄, J_ȳ] = −iJ_z̄（j = 1）", _comm(own["Jx"], own["Jy"]), -1j * own["Jz"])

    @d.plot(size=(9, 4))
    def _(fig):
        for k, (W, ttl, nm) in enumerate([(WL, "實驗室分量", ["x", "y", "z"]), (WB, "本體分量", [r"\bar x", r"\bar y", r"\bar z"])]):
            ax = fig.add_subplot(1, 2, k + 1)
            for c in range(3):
                ax.plot(ts, W[:, c], color=BODY[c], label=f"$\\omega_{{{nm[c]}}}$")
            if k == 0:
                ax.plot(ts[::10], np.array(fd)[:, 2], "o", color="k", ms=4, label=r"$\dot RR^T$")
            ax.set_xlabel("t")
            ax.set_ylabel("ω")
            ax.set_title(ttl)
            ax.legend(loc="lower left", ncol=2)


# ================================================================ §5.6
@demo("5.6A", "D^ℓ ↓ O：轉動能階在立方場中的分裂（(5.6.1)–(5.6.6)）", pages="pp. 382–386")
def o3_to_oh_correlation(d, lmax=12):
    ls = list(range(lmax + 1))
    tab = d.value("f^α（A1, A2, E, T1, T2）", [RT.o3_to_o(l) for l in ls])
    own = [_o_freq(l) for l in ls]
    labels = d.value("O_h 標記", [RT.o3_label(l) for l in range(min(lmax, 4) + 1)])
    chi2 = d.value("χ²（五類）", [RT.chi(2, w) for w in RT.O_CLASS_ANGLES])
    reg = (1, 1, 2, 3, 3)
    per = [tuple(a - b for a, b in zip(_o_freq(l + 12), _o_freq(l))) for l in range(9)]
    d.say("(5.6.1)：f^α = (1/24) Σ_類 χ^{α*} °c Tr𝒟^ℓ；(5.6.4) Tr𝒟^ℓ(ω) = sin((ℓ+½)ω)/sin(ω/2) 只看轉角。")
    d.say("O 的類 1, r, R², R, i 轉 0°, 120°, 180°, 90°, 180°（大小 1, 8, 3, 6, 6）：χ² = (5, −1, 1, −1, 1) ⇒ E ⊕ T2。")
    d.say("s, p, d, f, g：" + "；".join(labels) + "（宇稱 (−1)^ℓ）。")
    d.say("(5.6.6)：ℓ = 12 = 2A1 + A2 + 2E + 3T1 + 3T2 ＝ 正則表示 + A1，之後每 12 重複一次。")
    d.say("書上筆誤：(5.6.3) 的 R⁻¹(θφ0) 應為 R⁻¹(φθ0)。")
    d.check("模組 ＝ 自建特徵標公式", tab, own)
    d.check("＝ 書上 (5.6.5)（O3_O_BOOK）", tab, [RT.O3_O_BOOK[l] for l in ls])
    d.check("＝ 24 個 𝒟^ℓ 矩陣的跡", [RT.o3_to_o_matrices(l) for l in ls[:7]], tab[:7])
    d.check("維度 Σf^α dim α = 2ℓ+1", [sum(f * dm for f, dm in zip(row, (1, 1, 2, 3, 3))) for row in tab], [2 * l + 1 for l in ls])
    d.check("χ² = (5, −1, 1, −1, 1)", chi2, [5, -1, 1, -1, 1])
    d.check("(5.6.6) f(ℓ + 12) − f(ℓ) ＝ (1, 1, 2, 3, 3)", per, [reg] * 9)

    @d.plot(size=(8, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        _stacked(ax, ls, tab, O_NAMES)
        ax.set_ylabel("重數 f^α")
        ax.set_xticks(ls)
        ax.set_xticklabels([f"{l}\n{RT.SPEC_LABELS[l]}" for l in ls])
        ax.set_title(r"$\mathcal{D}^\ell\downarrow O$（(5.6.5)）")


@demo("5.6B", "立方本徵態：d 軌域分成 T2（yz, xz, xy）與 E（2z²−x²−y², x²−y²）", pages="pp. 386–392")
def d_orbital_cubic_states(d, seed=5, npts=361):
    st = RT.d_orbital_states()
    labs = ["T2_1", "T2_2", "T2_3", "E1", "E2"]
    vecs = d.value("五個態（基底 |2 m⟩，m = 2…−2）", {k: st[k] for k in labs})
    d.value("T2 的三個和（(5.6.11)）", st["sums"])
    over = []
    for k in labs:
        f = RT.d_orbital_projector_full(k)
        over.append(abs(np.vdot(f, vecs[k])) / np.linalg.norm(f))
    book = [np.asarray(RT.D_ORBITALS_BOOK[k], complex) / np.linalg.norm(np.asarray(RT.D_ORBITALS_BOOK[k], complex)) for k in labs]
    rng = np.random.default_rng(seed)
    pts = rng.normal(size=(5, 3))
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    n2 = math.sqrt(4 * math.pi / 5)
    ratios = []
    for x, y, z in pts:
        Y = np.array([_ylm(2, m, math.acos(z), math.atan2(y, x)) for m in (2, 1, 0, -1, -2)])
        polys = [math.sqrt(3) * y * z, math.sqrt(3) * x * z, math.sqrt(3) * x * y, (2 * z * z - x * x - y * y) / 2, math.sqrt(3) * (x * x - y * y) / 2]
        ratios.append([n2 * (vecs[k] @ Y) / p for k, p in zip(labs, polys)])
    syms = {s.name: s for s in RT.V4.free_symbols}
    V4 = lambda a, b, c: float(RT.V4.subs({syms["x"]: a, syms["y"]: b, syms["z"]: c}))
    v100, v111 = d.value("V⁽⁴⁾(100)", V4(1, 0, 0)), d.value("V⁽⁴⁾(111)", V4(*(np.ones(3) / math.sqrt(3))))
    d.say("(5.6.7)–(5.6.11)：用 O 的投影算子作用在 |2 2⟩，只要對六個陪集代表求和（Euler 角 RT.COSET_EULER）。")
    d.say("(5.6.12)–(5.6.13)：|T2_1⟩ = (−|2 1⟩ − |2 −1⟩)/√2、|T2_2⟩ = (−i|2 1⟩ + i|2 −1⟩)/√2、|T2_3⟩ = (|2 2⟩ − |2 −2⟩)/√2、|E_1⟩ = |2 0⟩、|E_2⟩ = (|2 2⟩ + |2 −2⟩)/√2。")
    d.say("(5.6.14)–(5.6.15)：n₂⟨θφ|T2⟩ = i√3(yz, xz, xy)/r²、n₂⟨θφ|E⟩ = (2z²−x²−y²)/2r²、√3(x²−y²)/2r²，n₂ = √(4π/5)。")
    d.say(f"(5.6.16) 八面體場 V⁽⁴⁾ = x⁴+y⁴+z⁴ − 3r⁴/5：(100) 方向 {v100:.4f}（最高）、(111) 方向 {v111:.4f}（最低）——T2 的瓣避開座標軸，所以 T2 低、E 高（Fig. 5.6.3）。")
    d.say("書上筆誤：p. 389 第三個和 (1,0,0,0,1) 應為 (1,0,0,0,−1)；p. 387 的 |T3_3⟩ 應為 |T2_2⟩。")
    d.check("陪集代表六項 ＝ 24 項投影（重疊 = 1）", over, [1.0] * 5)
    d.check("＝ 書上 D_ORBITALS_BOOK（歸一後）", [vecs[k] for k in labs], book)
    d.check("第三個和 ＝ (1, 0, 0, 0, −1)", st["sums"][3], [1, 0, 0, 0, -1])
    d.check_true("照印 T2_SUM_BOOK3 = (1,0,0,0,1) 不同", list(RT.T2_SUM_BOOK3) != [1, 0, 0, 0, -1])
    d.check("(5.6.14)–(5.6.15)：五個隨機方向上 n₂Σc_mY_m / 多項式 ＝ (i, i, i, 1, 1)", np.array(ratios), np.array([[1j, 1j, 1j, 1, 1]] * 5))
    d.check("V⁽⁴⁾：(100) 0.4、(111) −4/15", [v100, v111], [0.4, -4 / 15])

    @d.plot(size=(6.4, 4.8))
    def _(fig):
        ax = fig.add_subplot()
        p = np.linspace(0, 2 * np.pi, npts)
        r4 = (np.cos(p) ** 4 + np.sin(p) ** 4) ** -0.25
        ax.plot(r4 * np.cos(p), r4 * np.sin(p), color="gray", label=r"$x^4+y^4=1$")
        lob_t2 = 1.2 * np.abs(np.sin(2 * p))
        lob_e = 1.2 * np.abs(np.cos(2 * p))
        ax.plot(lob_t2 * np.cos(p), lob_t2 * np.sin(p), color=IRC["T_2"], lw=2, label=r"$T_2$：xy")
        ax.plot(lob_e * np.cos(p), lob_e * np.sin(p), color=IRC["E"], lw=2, ls="--", label=r"$E$：$x^2-y^2$")
        ax.plot([1.5, -1.5, 0, 0], [0, 0, 1.5, -1.5], "o", color="k", ms=8, label="配位電荷")
        ax.set_aspect("equal")
        ax.set_xlim(-1.8, 1.8)
        ax.set_ylim(-1.8, 1.8)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title("z = 0 截面：E 的瓣指向電荷（Fig. 5.6.3）")
        ax.legend(loc="lower left", fontsize=7)


@demo("5.6C", "立方不變多項式的個數 (5.6.20)：1, 1, 2, 3, 4, 5, 7, 8, 10", pages="pp. 392–394")
def cubic_invariant_count(d, kmax=8):
    ks = list(range(kmax + 1))
    three = d.value("(5.6.20)、Σf^{A1}、分割數", [RT.invariant_count(k) for k in ks])
    counts = [t[0] for t in three]
    brute = [sum(1 for a in range(k + 1) for b in range(a + 1) if 0 <= k - a - b <= b) for k in ks]
    ser = np.zeros(kmax + 1)
    ser[0] = 1
    for p in (1, 2, 3):                                    # 1/((1−t)(1−t²)(1−t³))：Molien 級數（t → t²）
        for n in range(p, kmax + 1):
            ser[n] += ser[n - p]
    d.value("Molien 級數 1/((1−t²)(1−t⁴)(1−t⁶)) 的係數", ser)
    first_a1u = d.value("第一個 A1u 的 ℓ", next(l for l in range(1, 30, 2) if _o_freq(l)[0] > 0))
    ids = RT.v4_identities()
    d.value("k = 6 的分割", ["6", "5+1", "4+2", "4+1+1", "3+3", "3+2+1", "2+2+2"])
    d.say("(5.6.17)：X^ℓ_m = √(4π/(2ℓ+1)) r^ℓ Y^ℓ_m 是 ℓ 次齊次多項式；四次的 A1g 有兩個：x⁴+y⁴+z⁴ 與 x²y²+y²z²+z²x²（(5.6.18)）。")
    d.say("(5.6.20)：2k 次 A1g 多項式個數 n = Σ_α f^α(f^α+1)/2（f = 𝒟^k ↓ O），k = 0…8：" + ", ".join(map(str, counts)) + "。")
    d.say("第二種算法：O_h 不變多項式的 Molien 級數 1/((1−t²)(1−t⁴)(1−t⁶))；第三種：把 k 分成至多三份（偶次單項式 x^{2a}y^{2b}z^{2c} 的軌道）。")
    d.say(f"第一個 A1u（奇宇稱的不變量）出現在 ℓ = {first_a1u}。")
    d.say("書上筆誤：(5.6.21) 的 k = 6 印成 1+1+1+3+1（次序不對，和 7 不變）；(5.6.22) 第二個多項式重複了一項。")
    d.check("模組的三種算法一致", [len(set(t)) for t in three], [1] * len(ks))
    d.check("＝ Molien 級數係數", counts, list(ser.astype(int)))
    d.check("＝ 自數 a ≥ b ≥ c、a+b+c = k", counts, brute)
    d.check("卡片 1,1,2,3,4,5,7,8,10", counts[:9], [1, 1, 2, 3, 4, 5, 7, 8, 10][:len(counts)])
    d.check("第一個 A1u 在 ℓ = 9", first_a1u, 9)
    d.check("(5.6.29) 等恆等式（sympy 化簡為 0）", list(ids), [0, 0])

    @d.plot(size=(7, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.bar([2 * k for k in ks], counts, width=1.2, color=PALETTE[0], label="(5.6.20)")
        ax.plot([2 * k for k in ks], ser, "o", color=PALETTE[1], label="Molien 級數")
        for k, c in zip(ks, counts):
            ax.text(2 * k, c + 0.2, str(c), ha="center")
        ax.set_xticks([2 * k for k in ks])
        ax.set_xlabel("次數 2k")
        ax.set_ylabel(r"$A_{1g}$ 多項式個數")
        ax.set_title("立方不變多項式")
        ax.legend(loc="upper left")


@demo("5.6D", "八面體電荷的多極展開（(5.6.23)–(5.6.29)）", pages="pp. 394–398")
def octahedral_multipole_expansion(d, Q=1.0, R=1.0, rmax=0.6, npts=61, seed=3):
    mc = d.value("多極係數 x^ℓ_m（模組）", RT.multipole_coeffs(Q, R))
    dirs = [(math.pi / 2, 0), (math.pi / 2, math.pi), (math.pi / 2, math.pi / 2), (math.pi / 2, -math.pi / 2), (0, 0), (math.pi, 0)]
    own = {(l, m): Q * R ** (-l - 1) * math.sqrt(4 * math.pi / (2 * l + 1)) * sum(np.conj(_ylm(l, m, t, p)) for t, p in dirs)
           for l in range(5) for m in range(-l, l + 1)}
    low = max(abs(own[(l, m)]) for l in (1, 2, 3) for m in range(-l, l + 1))
    u = np.array([0.3, 0.5, 0.8]) / np.linalg.norm([0.3, 0.5, 0.8])
    dif = [RT.oct_potential(r * u, Q, R) - RT.oct_multipole(r * u, Q, R) for r in (0.1, 0.05)]
    rng = np.random.default_rng(seed)
    v = rng.normal(size=3)
    v /= np.linalg.norm(v)
    c, s, ph = v[2], math.hypot(v[0], v[1]), math.atan2(v[1], v[0])
    lhs = v[0] ** 4 + v[1] ** 4 + v[2] ** 4 - 0.6
    rhs = (35 * c ** 4 - 30 * c ** 2 + 3 + 5 * s ** 4 * math.cos(4 * ph)) / 20
    rs = d.value("r 細格", np.linspace(0, rmax, npts))
    e100, e111 = np.array([1.0, 0, 0]), np.ones(3) / math.sqrt(3)
    curves = d.value("V(r)：(100) 精確、(100) 多極、(111) 精確、(111) 多極",
                     np.array([[RT.oct_potential(r * e, Q, R) for r in rs] for e in (e100,)] + [[RT.oct_multipole(r * e100, Q, R) for r in rs]]
                              + [[RT.oct_potential(r * e111, Q, R) for r in rs]] + [[RT.oct_multipole(r * e111, Q, R) for r in rs]]))
    d.say("(5.6.25)：V = Σ x^ℓ_m X^ℓ_m(r)，x^ℓ_m = Σ_j q_j X^{ℓ*}_m(r_j)/r_j^{2ℓ+1}；六個電荷 Q 在 ±Rx̂, ±Rŷ, ±Rẑ。")
    d.say("(5.6.26)–(5.6.27) 更正：x⁰₀ = 6Q/R、x⁴₀ = (7Q/2)R⁻⁵、x⁴_{±4} = (√70 Q/4)R⁻⁵（Q = R = 1：6.0000、3.5000、2.0917）；ℓ = 1, 2, 3 全為 0。")
    d.say("(5.6.28)：V = 6Q/R + (35Q/4R⁵)(x⁴+y⁴+z⁴ − 3r⁴/5) + …；與精確位能的差從 r⁶ 開始（r 減半差 ÷ 64）。")
    d.say("(5.6.29)：x⁴+y⁴+z⁴ − 3r⁴/5 = r⁴[35cos⁴θ − 30cos²θ + 3 + 5sin⁴θ cos 4φ]/20（Fig. 5.6.5 的「行星」）。")
    d.say("書上筆誤：(5.6.26) 多了 (4π)^{1/2}；(5.6.27) 兩式的 R⁴ 應為 R⁻⁵。")
    d.check("模組 ＝ 自建電荷和（ℓ = 0, 4）", [mc[k] for k in ((0, 0), (4, 0), (4, 4), (4, -4))], [own[k] for k in ((0, 0), (4, 0), (4, 4), (4, -4))])
    d.check("閉式 6Q/R、7Q/2R⁵、√70Q/4R⁵", [own[(0, 0)], own[(4, 0)], own[(4, 4)]], [6 * Q / R, 3.5 * Q / R ** 5, math.sqrt(70) * Q / (4 * R ** 5)])
    d.check("ℓ = 1, 2, 3 的係數為 0", low, 0.0, tol=1e-12)
    d.check_true("精確 − 多極 ∝ r⁶（r 減半，差 ÷ 55～75）", 55 < dif[0] / dif[1] < 75)
    d.check("(5.6.29) 恆等式（隨機方向）", lhs, rhs)
    if (Q, R) == (1.0, 1.0):
        d.check("卡片 6.0000、3.5000、2.0917", [own[(0, 0)].real, own[(4, 0)].real, own[(4, 4)].real], [6.0, 3.5, 2.0917], tol=5e-5)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, (lab, col, ls_) in enumerate([("(100) 精確", PALETTE[0], "-"), ("(100) 到 ℓ = 4", PALETTE[0], "--"),
                                             ("(111) 精確", PALETTE[1], "-"), ("(111) 到 ℓ = 4", PALETTE[1], "--")]):
            ax.plot(rs, curves[k], color=col, ls=ls_, label=lab)
        ax.set_xlabel("r / R")
        ax.set_ylabel("V（Q = R = 1）")
        ax.set_title("沿兩個方向的位能")
        ax.legend(loc="upper left")
        ax2 = fig.add_subplot(1, 2, 2)
        p = np.linspace(0, 2 * np.pi, 361)
        eq = 1 + 1.5 * (np.cos(p) ** 4 + np.sin(p) ** 4 - 0.6)
        me = 1 + 1.5 * (np.sin(p) ** 4 + np.cos(p) ** 4 - 0.6)
        ax2.plot(eq * np.cos(p), eq * np.sin(p), color=PALETTE[2], label="赤道（xy 平面）")
        md = 1 + 1.5 * (35 * np.cos(p) ** 4 - 30 * np.cos(p) ** 2 + 3 + 5 * np.sin(p) ** 4) / 20
        ax2.plot(md * np.sin(p), md * np.cos(p), color=PALETTE[3], ls="--", label="子午線（xz 平面）")
        ax2.set_aspect("equal")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y 或 z")
        ax2.set_title(r"$1+1.5\,V^{(4)}$ 的極座標曲線")
        ax2.legend(loc="lower left", fontsize=7)


@demo("5.6E", "SF6 的離心扭曲 t(J_x̄⁴ + J_ȳ⁴ + J_z̄⁴ − 3J⁴/5)：能階叢與助記輪", pages="pp. 398–404")
def sf6_cluster_levels(d, J=20, Jmax=14, t=1.0):
    lv2, lv3 = d.value("J = 2 能階", RT.sf6_levels(2, t)), d.value("J = 3 能階", RT.sf6_levels(3, t))
    lvJ = d.value(f"J = {J} 能階", RT.sf6_levels(J, t))
    d.value(f"J = {J} 的能階叢", RT.sf6_clusters(J))

    def own(JJ):
        o = _jm(JJ)
        H = t * (sum(np.linalg.matrix_power(o[k], 4) for k in ("Jx", "Jy", "Jz")) - 0.6 * (JJ * (JJ + 1)) ** 2 * np.eye(2 * JJ + 1))
        return _group(np.linalg.eigvalsh(H), 1e-6)
    wheel_ok = [RT.wheel_o(JJ) == [lab for e, lab, k in RT.sf6_levels(JJ, t)][::-1] for JJ in range(2, Jmax + 1)]
    scat = d.value("散點 (J, E/[J(J+1)]², 標記)", [(JJ, e / (JJ * (JJ + 1)) ** 2, lab) for JJ in range(2, Jmax + 1) for e, lab, k in RT.sf6_levels(JJ, t)])
    d.say("(5.6.30) 球形陀螺 SF6 的四次離心扭曲 t(J_x̄⁴ + J_ȳ⁴ + J_z̄⁴ − 3J⁴/5)（t > 0）在本體裡有八面體對稱。")
    d.say("J = 2：T2 " + f"{lv2[0][0]:.1f}t、E {lv2[1][0]:.1f}t；J = 3：" + "、".join(f"{lab} {e:.1f}t" for e, lab, k in lv3) + "（Fig. 5.6.7 左邊）。")
    d.say(f"J = {J}：{len(lvJ)} 條由高到低 " + " ".join(lab for e, lab, k in lvJ[::-1]) + "；最高 6 個態一叢（J 沿 C4 軸）、最低 8 個態一叢（沿 C3 軸）。")
    d.say("E/J⁴ 趨向古典的 V⁽⁴⁾：(100) 的 0.4 與 (111) 的 −0.2667——能階叢是轉動軸被「卡」在對稱軸附近。")
    d.say("Fig. 5.6.9 助記輪：J ≡ 0, 2, 1, 3 (mod 4) 從第 0, 5, 4, 9 格起讀，讀出的次序就是能階由高到低（J ≤ 25 全符）。")
    d.check("J = 2, 3 的能量 ＝ 自建 J 矩陣對角化", [[e for e, lab, k in lv] for lv in (lv2, lv3)], [[e for e, k in own(2)], [e for e, k in own(3)]], tol=1e-8)
    d.check(f"J = {J} 的能量與簡併 ＝ 自建", [(round(e, 6), k) for e, lab, k in lvJ], [(round(e, 6), k) for e, k in own(J)])
    d.check(f"助記輪 ＝ 能階由高到低（J = 2…{Jmax}）", wheel_ok, [True] * len(wheel_ok))
    if t == 1.0:
        d.check("卡片 J=2：T2 −3.6、E 2.4；J=3：A2 −38.4、T2 −8.4、T1 15.6", [(round(e, 6), lab) for e, lab, k in lv2 + lv3],
                [(-3.6, "T_2"), (2.4, "E"), (-38.4, "A_2"), (-8.4, "T_2"), (15.6, "T_1")])

    @d.plot(size=(10, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        seen = set()
        for JJ, y, lab in scat:
            ax.plot(JJ, y, "_", ms=12, mew=2, color=IRC[lab], label=f"${lab}$" if lab not in seen else None)
            seen.add(lab)
        ax.axhline(0.4, color="gray", ls=":")
        ax.axhline(-4 / 15, color="gray", ls=":")
        ax.set_xlabel("J")
        ax.set_ylabel(r"$E/[J(J+1)]^2$")
        ax.set_title("能階向古典 0.4、−0.267 聚集")
        ax.legend(loc="center right", ncol=1, fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        es = np.array([e for e, lab, k in lvJ])
        ys = np.linspace(es.min(), es.max(), len(es))
        for (e, lab, k), y in zip(lvJ, ys):
            ax2.hlines(e, 0, 1, color=IRC[lab], lw=2)
            ax2.plot([1, 1.5], [e, y], color="gray", lw=0.5)
            ax2.text(1.55, y, f"${lab}$", va="center", fontsize=8, color=IRC[lab])
        ax2.set_xlim(-0.1, 2.0)
        ax2.set_xticks([])
        ax2.set_ylabel("E / t")
        ax2.set_title(f"J = {J} 的 {len(lvJ)} 條")
        ax2.grid(axis="x", visible=False)


@demo("5.6F", "D^ℓ ↓ D6：六角分子的轉動能階（(5.6.37)–(5.6.41)）", pages="pp. 400–404")
def o3_to_d6_correlation(d, lmax=10, Jwheel=8, N=3):
    ls = list(range(lmax + 1))
    names, dims = RT.D6_IRREPS, (1, 1, 2, 1, 1, 2)
    tab = d.value("f^α（A1, A2, E2, B1, B2, E1）", [RT.o3_to_d6(l) for l in ls])
    own = []
    for l in ls:
        r = [m % 6 for m in range(-l, l + 1)]
        own.append((r.count(0), r.count(3), (r.count(1) + r.count(5)) // 2, (r.count(2) + r.count(4)) // 2))
    mod = [(f[0] + f[1], f[3] + f[4], f[5], f[2]) for f in tab]
    wheel = d.value(f"助記輪 J = {Jwheel}", RT.wheel_d6(Jwheel))
    cnt = Counter(wheel)
    D180 = d.value(f"𝒟^{N}(0 180° 0)", RT.d180(N))
    ms = _ms(N)
    form = np.array([[(-1) ** int(N + a) if b == -a else 0 for b in ms] for a in ms], float)
    d.say("(5.6.37)：𝒟^ℓ ↓ D6（欄 A1 A2 E2 B1 B2 E1）。例 ℓ = 3：A2 + E2 + B1 + B2 + E1。")
    d.say("m 規則：m = 0 → A1（ℓ 偶）或 A2（ℓ 奇）；±m 依 |m| mod 6：1, 5 → E1；2, 4 → E2；3 → B1 + B2；0 → A1 + A2。")
    d.say(f"助記輪（Fig. 5.6.8）：偶 J 的圈 A1 E1 E2 B1 B2 E2 E1 A2；J = {Jwheel} 讀出 " + " ".join(wheel) + "。")
    d.say(f"(5.6.40)：𝒟^N_{{mn}}(0 180° 0) = δ_{{n,−m}}(−1)^{{N+m}} ⇒ N = 3 的 n = 0 態屬 A2（(5.6.41)）。")
    d.say("書上筆誤：(5.6.39) 根號內的 (n−n)! 應為 (j−n)!。")
    d.check("模組 ＝ m 規則（RT.o3_to_d6_mrule）", tab, [RT.o3_to_d6_mrule(l) for l in ls])
    d.check("＝ 書上 (5.6.37)", [tab[l] for l in ls if l in RT.O3_D6_BOOK], [RT.O3_D6_BOOK[l] for l in ls if l in RT.O3_D6_BOOK])
    d.check("自數 m mod 6：(A1+A2, B1+B2, E1, E2)", mod, own)
    d.check("維度 = 2ℓ+1", [sum(f * dm for f, dm in zip(row, dims)) for row in tab], [2 * l + 1 for l in ls])
    d.check(f"助記輪 J = {Jwheel} 的計數 ＝ 相關表", tuple(cnt.get(nm, 0) for nm in names), tuple(RT.o3_to_d6(Jwheel)))
    d.check("(5.6.40) 𝒟^N(0 180° 0) ＝ δ_{n,−m}(−1)^{N+m} ＝ wigner_d", [D180, D180], [form, RT.wigner_d(N, 180).real], tol=1e-12)

    @d.plot(size=(8, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        _stacked(ax, ls, tab, names)
        ax.set_ylabel("重數 f^α")
        ax.set_xticks(ls)
        ax.set_title(r"$\mathcal{D}^\ell\downarrow D_6$（(5.6.37)）")


# ================================================================ §5.7
@demo("5.7A", "D6 的射線代數：帶號乘法表、類代數與特徵標（(5.7.1)–(5.7.13)）", pages="pp. 404–409")
def d6_spin_algebra(d):
    A = RT.D6S
    U = A.U
    r1, r2 = d.value("ρ3'ρ2、ρ2ρ3'", (A.mul("p3'", "p2"), A.mul("p2", "p3'")))
    rows, cols = RT.D6S_ROWS, RT.D6S_COLS
    sign = d.value("乘法表的號（列 × 行）", np.array([[A.mul(r, c)[0] for c in cols] for r in rows]))
    prodn = d.value("乘法表的元素", [[A.mul(r, c)[1] for c in cols] for r in rows])
    L = _regular(A)
    c2 = _op(L, {"h^2": 1, "h^4": -1})
    c3 = _op(L, {"h": 1, "h^5": -1})
    I = np.eye(A.order)
    ca = RT.d6s_class_algebra()
    Ps = [_op(L, P) for P in ca["P"]]
    chars = d.value("特徵標（類 1, h², h）", RT.D6S_CHARS)
    su2 = [np.trace(U[g]).real for g in ("1", "h^2", "h")]
    d.say("(5.7.1)：半整數 j 的 D6 要用 SU(2) 元素：𝒟^{1/2}(ρ3') = [[0, −1], [1, 0]]、𝒟^{1/2}(ρ2) = [[0, −ie^{−iπ/3}], [−ie^{iπ/3}, 0]]。")
    d.say(f"(5.7.3)：ρ3'ρ2 = {'−' if r1[0] < 0 else ''}h、ρ2ρ3' = h⁵；(5.7.4) 帶號乘法表 121 格全部 ＝ SU(2) 乘積。")
    d.say("(5.7.8)–(5.7.9) 全對易的類算子：c1 = 1、c2 = h² − h⁴、c3 = h − h⁵（ρ 與 h³ 的類和為 0）。")
    d.say("(5.7.10)：c2² = 2 − c2、c3² = 2 + c2、c2c3 = c3、c3³ = 3c3 ⇒ c3 的根 √3, −√3, 0；(5.7.11) 冪等元 P¹ = 1/3 + c2/6 + √3c3/6 等。")
    d.say("(5.7.13)：E1 (2, 1, √3)、E2 (2, 1, −√3)、E3 (2, −2, 0)（類 1, h², h）；(5.7.16) 12 = 2² + 2² + 2²。")
    d.say("書上筆誤：p. 404 的 θ = π 應為 π/2；(5.7.8) 的前因子應為 1/°N_h；(5.7.11) P³ 分子的 (c3 + 3·1) 應為 (c3 + √3·1)。")
    d.check("(5.7.3) ρ3'ρ2 = −h、ρ2ρ3' = h⁵", [r1, r2], [(-1, "h"), (1, "h^5")])
    d.check("(5.7.1) 兩個矩陣", [U["p3'"], U["p2"]], [[[0, -1], [1, 0]], [[0, -1j * np.exp(-1j * np.pi / 3)], [-1j * np.exp(1j * np.pi / 3), 0]]])
    d.check("(5.7.4) 121 格 ＝ 書上", RT.d6s_table_check(), 121)
    d.check("(5.7.10) 在正則表示裡：c2² = 2 − c2、c3² = 2 + c2、c2c3 = c3、c3³ = 3c3", [c2 @ c2, c3 @ c3, c2 @ c3, c3 @ c3 @ c3],
            [2 * I - c2, 2 * I + c2, c3, 3 * c3])
    d.check("冪等元 P² = P、P^αP^β = 0、ΣP = 1", [Ps[0] @ Ps[0] - Ps[0], Ps[1] @ Ps[1] - Ps[1], Ps[2] @ Ps[2] - Ps[2], Ps[0] @ Ps[1], sum(Ps) - I],
            [np.zeros_like(I)] * 5)
    d.check("χ^{E1} ＝ 𝒟^{1/2} 的跡 (2, 2cos60°, 2cos30°)", [float(x) for x in chars["E_1"]], su2)
    d.check("12 = Σ dim²", sum(float(c[0]) ** 2 for c in chars.values()), 12)

    @d.plot(size=(7, 6.2))
    def _(fig):
        ax = fig.add_subplot()
        ax.imshow(sign, cmap="coolwarm_r", vmin=-1.6, vmax=1.6)
        for a in range(len(rows)):
            for b in range(len(cols)):
                txt = ("-" if sign[a, b] < 0 else "") + _d6tex(prodn[a][b])
                ax.text(b, a, f"${txt}$", ha="center", va="center", fontsize=7)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([f"${_d6tex(c)}$" for c in cols], fontsize=8)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([f"${_d6tex(r)}$" for r in rows], fontsize=8)
        ax.grid(False)
        ax.set_title("(5.7.4) 帶號乘法表（藍 +、紅 −）")


@demo("5.7A", "D^j ↓ D6（j 半整數，更正的 (5.7.14)）", pages="pp. 409–411")
def d6_half_integer_correlation(d, jmax2=11):
    js = [F(k, 2) for k in range(1, jmax2 + 1, 2)]
    tab = d.value("f（E1, E2, E3）", [RT.half_correlation("D6", j) for j in js])
    ch = {k: [float(x) for x in v] for k, v in RT.D6S_CHARS.items()}
    own = []
    for j in js:
        cj = [_chi(j, 0), _chi(j, 120), _chi(j, 60)]
        own.append(tuple(int(round((ch[a][0] * cj[0] + 2 * ch[a][1] * cj[1] + 2 * ch[a][2] * cj[2]) / 12)) for a in ("E_1", "E_2", "E_3")))
    mrule = []
    for j in js:
        r = [int(2 * m) % 12 for m in _ms(j)]
        mrule.append(((r.count(1) + r.count(11)) // 2, (r.count(5) + r.count(7)) // 2, (r.count(3) + r.count(9)) // 2))
    wheel = [Counter(RT.wheel_d6_half(j)) for j in js]
    traces = d.value("跡（ω = 0, 120°, 60°）", [(_chi(j, 0), _chi(j, 120), _chi(j, 60)) for j in js])
    book = [RT.D6S_FREQ_BOOK[str(j)] for j in js if str(j) in RT.D6S_FREQ_BOOK]
    d.say("(5.7.14)：f^α = (1/12)[χ^α(1)(2j+1) + 2χ^α(h²)χ^j(120°) + 2χ^α(h)χ^j(60°)]（ρ 與 h³ 的特徵標為 0）。")
    d.say("j = ½…11/2：E1；E1+E3；E1+E2+E3；E1+2E2+E3；E1+2E2+2E3；2(E1+E2+E3)。")
    d.say("m 規則：±½ → E1、±3/2 → E3、±5/2 → E2（m mod 6）；週期是 6：𝒟^j ↓ D6 ～ 2(E1+E2+E3) ⊕ 𝒟^{j−6}。")
    d.say("書上筆誤：j = 7/2、9/2 的頻率印 (2,1,1)、(2,1,2)，應為 (1,2,1)、(1,2,2)；60° 的跡 √3 應 −√3；j = ½ 列漏了 1；Fig. 5.7.3 的 E2、E3 對調。")
    d.check("模組 ＝ 自建特徵標公式", tab, own)
    d.check("＝ 自數 2m mod 12（m 規則）", tab, mrule)
    d.check("＝ RT.half_d6_mrule", tab, [RT.half_d6_mrule(j) for j in js])
    d.check("＝ 半整數助記輪 RT.wheel_d6_half", tab, [tuple(w.get(a, 0) for a in ("E_1", "E_2", "E_3")) for w in wheel])
    d.check("維度 2(f1+f2+f3) = 2j+1", [2 * sum(f) for f in tab], [int(2 * j + 1) for j in js])
    d.check_true("照印 D6S_FREQ_BOOK 與更正版不同（j = ½, 7/2, 9/2）", book != list(tab[:len(book)]))

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        xs = [float(j) for j in js]
        _stacked(ax, xs, tab, ["E_1", "E_2", "E_3"], xlabel="j")
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{int(2 * j)}/2" for j in js])
        ax.set_ylabel("重數")
        ax.set_title(r"$\mathcal{D}^j\downarrow D_6$（半整數）")
        ax2 = fig.add_subplot(1, 2, 2)
        w = np.linspace(0, 360, 361)
        for k, j in enumerate(js[:4]):
            ax2.plot(w, [_chi(j, x) for x in w], color=PALETTE[k], label=f"j = {int(2 * j)}/2")
        for x in (60, 120):
            ax2.axvline(x, color="gray", ls=":")
        ax2.set_xlabel("ω（度）")
        ax2.set_ylabel(r"$\chi^j(\omega)$")
        ax2.set_title("60°、120° 的跡")
        ax2.legend(loc="lower left", ncol=2)


@demo("5.7B", "其他 D_n 的射線表示：D2 的四元數代數、C_n 的自旋特徵標", pages="pp. 411–413")
def dn_ray_representations(d, nmin=2, nmax=7):
    A = RT.D2S
    mults = d.value("D2 乘法（RxRy、RyRx、RxRx）", [A.mul("Rx", "Ry"), A.mul("Ry", "Rx"), A.mul("Rx", "Rx")])
    ns = list(range(nmin, nmax + 1))
    roots = d.value("C_n 的自旋特徵標 χ(h)", {n: np.array(RT.cn_spin_chars(n)) for n in ns})
    irr = d.value("D_n 射線 irreps：(類算子個數, 維度)", {n: RT.dn_ray_irreps(n) for n in ns})
    srt = lambda z: np.array(sorted(z, key=lambda c: np.angle(c) % (2 * np.pi)))
    own = {n: srt(np.exp(1j * np.pi * (2 * np.arange(n) + 1) / n)) for n in ns}
    d.say("(5.7.17)：D2 的射線代數 R_xR_y = R_z、R_yR_x = −R_z、R_k² = −1；只有 1 全對易 ⇒ 只有一個二維 irrep E。")
    d.say("(5.7.19)：𝒟^E(R_x) = [[0, −i], [−i, 0]]、𝒟^E(R_y) = [[0, −1], [1, 0]]、𝒟^E(R_z) = [[−i, 0], [0, i]] = −iσ_k ＝ 四元數（雙群 Q）。")
    d.say("書上筆誤：(5.7.20) 應為 R_z = q_xq_y = −q_z = −q_yq_x（q_k = iσ_k）。")
    d.say("C_n：h^n = −1 ⇒ χ(h) 是 −1 的 n 次方根 e^{iπ(2k+1)/n}；n 奇時才有 −1 本身（Fig. 5.7.5）。")
    d.say("D_n：n 偶有 n/2 個二維 irrep；n 奇有 (n−1)/2 個二維加一對一維；Σ dim² = 2n。")
    d.check("(5.7.17) R_xR_y = R_z、R_yR_x = −R_z、R_x² = −1", mults, [(1, "Rz"), (-1, "Rz"), (-1, "1")])
    d.check("(5.7.19) 𝒟^E(R_k) = −iσ_k", [A.U[k] for k in ("Rx", "Ry", "Rz")], [-1j * s for s in PAULI3])
    d.check("χ(h) ＝ e^{iπ(2k+1)/n}（自建，依幅角排序）", np.concatenate([srt(roots[n]) for n in ns]), np.concatenate([own[n] for n in ns]))
    d.check("χ(h)ⁿ = −1", [np.abs(roots[n] ** n + 1).max() for n in ns], [0] * len(ns), tol=1e-12)
    d.check("Σ dim² = 2n", [sum(x * x for x in irr[n][1]) for n in ns], [2 * n for n in ns])
    d.check("類算子個數 1, 3, 2, 4, 3, 5（n = 2…7）", [irr[n][0] for n in ns], [n // 2 if n % 2 == 0 else (n - 1) // 2 + 2 for n in ns])

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        tt = np.linspace(0, 2 * np.pi, 200)
        for k, n in enumerate(ns):
            r = 0.4 + 0.12 * k
            ax.plot(r * np.cos(tt), r * np.sin(tt), color=PALETTE[k], lw=0.5)
            z = roots[n] * r
            ax.plot(z.real, z.imag, "o", color=PALETTE[k], ms=5, label=f"n = {n}")
        ax.plot([-1.2, 1.2], [0, 0], color="gray", lw=0.5)
        ax.set_aspect("equal")
        ax.set_xlabel("Re χ")
        ax.set_ylabel("Im χ")
        ax.set_title(r"$C_n$：$\chi(h)^n=-1$（半徑只為分開）")
        ax.legend(loc="center left", fontsize=7, bbox_to_anchor=(1.0, 0.5))
        ax2 = fig.add_subplot(1, 2, 2)
        for n in ns:
            dims = irr[n][1]
            ax2.scatter([n] * len(dims), dims, s=[60 * dims.count(x) for x in dims], color=PALETTE[0])
            ax2.text(n, 2.25, f"{dims.count(2)}×2" + (f"+{dims.count(1)}×1" if 1 in dims else ""), ha="center", fontsize=8)
        ax2.set_ylim(0.5, 2.6)
        ax2.set_xlabel("n")
        ax2.set_ylabel("irrep 維度")
        ax2.set_title(r"$D_n$ 的射線 irreps")


@demo("5.7C", "八面體的射線表示：E1, E2, G 與 D^j ↓ O（(5.7.21)–(5.7.26)）", pages="pp. 413–415")
def octahedral_spin_algebra(d, jmax2=11, jlev2=21):
    A = RT.OS
    ca = RT.os_class_algebra()
    L = _regular(A)
    cr, cR = _op(L, ca["cr"]), _op(L, ca["cR"])
    I = np.eye(A.order)
    P = {"E_1": (2 * I + cr + math.sqrt(2) * cR) / 12, "E_2": (2 * I + cr - math.sqrt(2) * cR) / 12, "G": (4 * I - cr) / 6}
    chars = d.value("特徵標（類 1, r, R）", RT.OS_CHARS)
    su2 = [np.trace(A.U[g]).real for g in ("1", "r1", "R1")]
    js = [F(k, 2) for k in range(1, jmax2 + 1, 2)]
    tab = d.value("f（E1, E2, G）", [RT.half_correlation("O", j) for j in js])
    ch = {k: [float(x) for x in v] for k, v in RT.OS_CHARS.items()}
    own = [tuple(int(round((ch[a][0] * _chi(j, 0) + 8 * ch[a][1] * _chi(j, 120) + 6 * ch[a][2] * _chi(j, 90)) / 24)) for a in ("E_1", "E_2", "G")) for j in js]
    wheel = [tuple(Counter(RT.wheel_o_half(j)).get(a, 0) for a in ("E_1", "E_2", "G")) for j in js]
    jl = [F(k, 2) for k in range(1, jlev2 + 1, 2)]
    lev = d.value("半整數 J 的 SF6 能階", {str(j): RT.sf6_levels(j) for j in jl})
    order_ok = [RT.wheel_o_half(j) == [lab for e, lab, k in lev[str(j)]][::-1] for j in jl]
    d.say("(5.7.21)：c_r = Σr_k − Σr_k²、c_R = ΣR_k − ΣR_k³（180° 的類在射線代數裡消失）。")
    d.say("(5.7.23)：c_r² = 8 + 2c_r、c_rc_R = 4c_R、c_R² = 6 + 3c_r；c_R³ = 18c_R ⇒ 根 ±3√2, 0。")
    d.say("(5.7.24)–(5.7.25)：P^{E1} = (2 + c_r + √2c_R)/12、P^{E2} = (2 + c_r − √2c_R)/12、P^G = (4 − c_r)/6；E1 (2,1,√2)、E2 (2,1,−√2)、G (4,−1,0)；24 = 2² + 2² + 4²。")
    d.say("(5.7.26) 更正：j = ½：E1；3/2：G；5/2：E2+G；7/2：E1+E2+G；9/2：E1+2G；11/2：E1+E2+2G（E1, E2, G = Bethe 的 Γ6, Γ7, Γ8）。")
    d.say("半整數助記輪（Fig. 5.7.6，本系列重建）讀出的次序 ＝ 半整數 J 的 V⁽⁴⁾ 能階由高到低。")
    d.say("書上筆誤：(5.7.23) 列標 c_r = 1 應 c_1 = 1、第三行的 c_r 應 c_R；(5.7.26b) j = 5/2 列應為 (0, 1, 1)。")
    d.check("(5.7.22) 25 格 ＝ SU(2) 乘積", RT.os_table_check(), 25)
    d.check("(5.7.23) 正則表示：c_r² = 8+2c_r、c_rc_R = 4c_R、c_R² = 6+3c_r、c_R³ = 18c_R", [cr @ cr, cr @ cR, cR @ cR, cR @ cR @ cR],
            [8 * I + 2 * cr, 4 * cR, 6 * I + 3 * cr, 18 * cR])
    d.check("冪等元 P² = P、ΣP = 1", [P[k] @ P[k] - P[k] for k in P] + [sum(P.values()) - I], [np.zeros_like(I)] * 4)
    d.check("χ^{E1} ＝ 𝒟^{1/2} 的跡 (2, 2cos60°, 2cos45°)", [float(x) for x in chars["E_1"]], su2)
    d.check("模組 ＝ 自建特徵標公式", tab, own)
    d.check("＝ 半整數助記輪", tab, wheel)
    d.check(f"助記輪次序 ＝ SF6 能階由高到低（J ≤ {jlev2}/2）", order_ok, [True] * len(order_ok))
    d.check_true("照印 j = 5/2 列 (0,1,0) ≠ 更正 (0,1,1)", tuple(RT.OS_FREQ_BOOK["5/2"]) != tab[2])

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        xs = [float(j) for j in js]
        _stacked(ax, xs, tab, ["E_1", "E_2", "G"], xlabel="j")
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{int(2 * j)}/2" for j in js])
        ax.set_ylabel("重數")
        ax.set_title(r"$\mathcal{D}^j\downarrow O$（(5.7.26)）")
        ax2 = fig.add_subplot(1, 2, 2)
        seen = set()
        for j in jl:
            for e, lab, k in lev[str(j)]:
                y = e / (float(j) * (float(j) + 1)) ** 2
                ax2.plot(float(j), y, "_", ms=12, mew=2, color=IRC[lab], label=f"${lab}$" if lab not in seen else None)
                seen.add(lab)
        ax2.set_xlabel("J（半整數）")
        ax2.set_ylabel(r"$E/[J(J+1)]^2$")
        ax2.set_title("半整數 J 的 SF6 能階")
        ax2.legend(loc="center left", fontsize=7, bbox_to_anchor=(1.0, 0.5))


# ================================================================ §5.8
@demo("5.8A", "Kepler 問題的 Runge–Lenz 向量 ε = r/r − L×p/km（(5.8.1)–(5.8.10)）", pages="pp. 415–418")
def kepler_runge_lenz(d, r0=(1.0, 0.0, 0.0), v0=(0.0, 1.2, 0.3), k=-1.0, m=1.0, periods=1.2, npts=400):
    kc = RT.kepler_check(r0, v0, k, m)
    r0, v0 = np.array(r0, float), np.array(v0, float)
    H = 0.5 * m * v0 @ v0 + k / np.linalg.norm(r0)
    Lv = np.cross(r0, m * v0)
    e2f = d.value("ε² = 1 + 2HL²/k²m", 1 + 2 * H * (Lv @ Lv) / (k * k * m))
    a = -k / (2 * -H) if H < 0 else 1.0
    T = 2 * math.pi * math.sqrt(m * a ** 3 / abs(k))
    sol = solve_ivp(lambda t, s: np.r_[s[3:], k * s[:3] / (m * np.linalg.norm(s[:3]) ** 3)], (0, periods * T), np.r_[r0, v0],
                    method="DOP853", rtol=1e-11, atol=1e-12, t_eval=np.linspace(0, periods * T, npts))
    rs, vs = sol.y[:3].T, sol.y[3:].T
    eps = d.value("ε(t)", np.array([r / np.linalg.norm(r) - np.cross(np.cross(r, m * v), m * v) / (k * m) for r, v in zip(rs, vs)]))
    d.value("軌道 r(t)", rs)
    d.value("t", sol.t)
    pb = RT.runge_lenz_poisson()
    qd, qx = RT.quantum_eps_denominator(), RT.quantum_xr_p()
    e_hat = eps[0] / np.linalg.norm(eps[0])
    Lh = Lv / np.linalg.norm(Lv)
    e2h = np.cross(Lh, e_hat)
    d.say("(5.8.1)–(5.8.3)：H = p²/2m + k/r（k < 0 吸引）；Runge–Lenz 向量 ε = r/r − L×p/km 沿長軸，大小是偏心率（照這個號、k < 0 時指向遠日點）。")
    d.say(f"(5.8.5)：ε² = 1 + 2HL²/k²m = {e2f:.4f}（r₀ = {tuple(r0)}、v₀ = {tuple(v0)}）；軌道上 ε 守恆。")
    d.say("第二種算法：自己用 scipy DOP853 積分一次軌道，看 ε(t) 的最大變動；Poisson 括號 {ε, H} = 0、{ε1, ε2} = −(2H/k²m)L3。")
    d.say("(5.8.6) 量子版要對稱化：ε1 = x1/r − ([L2p3 − L3p2] − ip1)/km。書上筆誤：分母 2km 應為 km。")
    d.say("書上筆誤：(5.8.8) [x_i/r, p_j] = i(δ_ij − x_ix_j/r²)/r（照印 i(δ_ij + x_ix_j)/r）；(5.8.10) 第一行漏了 i——兩者都用試驗函數核對。")
    d.check("模組 kepler_check：ε 守恆、ε² 兩邊相等", [kc["spread"] < 1e-9] + [abs(x - y) < 1e-8 for x, y in kc["e2"]], [True] * (1 + len(kc["e2"])))
    d.check("自己積分：ε(t) 守恆", np.abs(eps - eps[0]).max(), 0.0, tol=1e-8)
    d.check("|ε|² ＝ 1 + 2HL²/k²m", eps[0] @ eps[0], e2f, tol=1e-10)
    d.check("ε ⊥ L", eps[0] @ Lv, 0.0, tol=1e-10)
    d.check("Poisson 括號全部為 0（RT.runge_lenz_poisson）", list(pb.values()), [0] * len(pb))
    d.check_true("(5.8.6)、(5.8.8) 更正版殘差 ≈ 0、照印版不為 0", abs(qd[0]) < 1e-12 and abs(qd[1]) > 1e-3 and abs(qx[0]) < 1e-12 and abs(qx[1]) > 1e-3)
    if tuple(r0) == (1.0, 0.0, 0.0) and tuple(v0) == (0.0, 1.2, 0.3) and (k, m) == (-1.0, 1.0):
        d.check("卡片 ε² = 0.2809", e2f, 0.2809, tol=5e-5)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        X, Y = rs @ e_hat, rs @ e2h
        ax.plot(X, Y, color=PALETTE[0], label="軌道（軌道平面）")
        ax.plot([0], [0], "*", color="orange", ms=12, label="力心")
        ex = np.linalg.norm(eps[0])
        ax.annotate("", xy=(0.8 * X.max(), 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=PALETTE[1], lw=2))
        ax.plot([], [], color=PALETTE[1], lw=2, label=f"ε 的方向（|ε| = {ex:.3f}）")
        ax.set_aspect("equal")
        ax.set_xlabel(r"沿 $\hat\varepsilon$")
        ax.set_ylabel(r"沿 $\hat L\times\hat\varepsilon$")
        ax.set_title("ε 沿長軸（指向遠日點）")
        ax.legend(loc="lower left", fontsize=7)
        ax2 = fig.add_subplot(1, 2, 2)
        for c in range(3):
            ax2.plot(sol.t, eps[:, c], color=BODY[c], label=f"$\\varepsilon_{'xyz'[c]}$")
        ax2.plot(sol.t, np.linalg.norm(rs, axis=1), color="gray", ls=":", label="r(t)")
        ax2.set_xlabel("t")
        ax2.set_title("ε 的分量不隨時間變")
        ax2.legend(loc="upper right", ncol=2)


@demo("5.8A", "R4 對稱與氫原子的簡併：K·L = 0 ⇒ E_n = −1/2n²（(5.8.11)–(5.8.34)）", pages="pp. 418–426")
def r4_coulomb_degeneracy(d, nmax=4, k=-1.0, m=1.0):
    g = {key: _n(v) for key, v in RT.r4_generators().items()}
    lad = {key: _n(v) for key, v in RT.r4_ladders().items()}
    d.value("4×4 生成元", g)
    shells = {}
    for n in range(1, nmax + 1):
        cs = RT.coulomb_shell(n)
        Lk = [cs["L"][a] for a in ("Jx", "Jy", "Jz")]
        Kk = [cs["K"][a] for a in ("Jx", "Jy", "Jz")]
        KL = sum(a @ b for a, b in zip(Kk, Lk))
        L2 = _group(np.linalg.eigvalsh(sum(a @ a for a in Lk)), 1e-6)
        Hn = -(k * k * m / 2) * np.linalg.inv(2 * cs["M2"] + 2 * cs["N2"] + np.eye(cs["dim"]))
        shells[n] = {"KL": np.abs(KL).max(), "M2-N2": np.abs(cs["M2"] - cs["N2"]).max(), "L2": L2, "E": _group(np.linalg.eigvalsh(Hn), 1e-9)}
    d.value("各殼層：L² 本徵值與簡併、能量", {n: (s["L2"], s["E"]) for n, s in shells.items()})
    E = d.value("E_n", [RT.coulomb_energy(n, k, m) for n in range(1, nmax + 1)])
    w = d.value("權 (L_z, K_z)：𝒟^{½½}、𝒟^{11}", {"half": RT.coulomb_weights(F(1, 2), F(1, 2)), "one": RT.coulomb_weights(1, 1)})
    own_w = lambda j: sorted((float(a + b), float(a - b)) for a in _ms(j) for b in _ms(j))
    d.say("(5.8.11)–(5.8.16)：K = √(−k²m/2H) ε 與 L 組成 R4 的 Lie 代數：[L_x, L_y] = iL_z、[L_x, K_y] = iK_z、[K_x, K_y] = iL_z。")
    d.say("(5.8.20) 升降算子 M± = L± + K±、N± = L± − K±：根 (L_z, K_z) = ±(1, 1)、±(1, −1)（Fig. 5.8.2）。書上筆誤：N₊ = L_x + iL_y − K_x − iK_y。")
    d.say("(5.8.21)–(5.8.23)：M = (L+K)/2、N = (L−K)/2 是兩個互相對易的 R3；權 (L_z, K_z) = (m+n, m−n)（Fig. 5.8.3）。")
    d.say("(5.8.31)–(5.8.34)：K·L = 0 ⇒ M² = N² ⇒ j_m = j_n；H = −(k²m/2)/(2M² + 2N² + 1) ⇒ E_n = −(k²m/2)/n²，n = 2j_m + 1。")
    d.say("每層 n² 重簡併 ＝ ℓ = 0…n−1 各 2ℓ+1（3s, 3p, 3d = 1 + 3 + 5）：氫原子的「意外」簡併就是 R4 對稱。書上筆誤：(5.8.32) 第二個等號漏了負號。")
    d.check("[L_x,L_y] = iL_z、[L_x,K_y] = iK_z、[K_x,K_y] = iL_z", [_comm(g["Lx"], g["Ly"]), _comm(g["Lx"], g["Ky"]), _comm(g["Kx"], g["Ky"])],
            [1j * g["Lz"], 1j * g["Kz"], 1j * g["Lz"]])
    d.check("[L_z, M₊] = M₊、[K_z, M₊] = M₊、[L_z, N₊] = N₊、[K_z, N₊] = −N₊",
            [_comm(g["Lz"], lad["Mp"]), _comm(g["Kz"], lad["Mp"]), _comm(g["Lz"], lad["Np"]), _comm(g["Kz"], lad["Np"])],
            [lad["Mp"], lad["Mp"], lad["Np"], -lad["Np"]])
    d.check("K·L = 0、M² = N²（n = 1…nmax）", [max(s["KL"], s["M2-N2"]) for s in shells.values()], [0] * nmax, tol=1e-10)
    d.check("L² 的本徵值 ℓ(ℓ+1)、簡併 2ℓ+1（ℓ = 0…n−1）", [[(round(e, 6), c) for e, c in s["L2"]] for s in shells.values()],
            [[(float(l * (l + 1)), 2 * l + 1) for l in range(n)] for n in range(1, nmax + 1)])
    d.check("矩陣 H 的本徵值 ＝ RT.coulomb_energy（簡併 n²）", [s["E"] for s in shells.values()], [[(E[n - 1], n * n)] for n in range(1, nmax + 1)], tol=1e-9)
    d.check("權 ＝ (m+n, m−n)", [sorted(w["half"]), sorted(w["one"])], [own_w(F(1, 2)), own_w(1)])
    if (k, m) == (-1.0, 1.0):
        d.check("卡片 −0.5000, −0.1250, −0.0556, −0.0312", E[:4], [-0.5, -0.125, -0.0556, -0.0312], tol=5e-5)

    @d.plot(size=(9, 4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        spec = "spdfgh"
        for n in range(1, nmax + 1):
            for l in range(n):
                ax.hlines(E[n - 1], l - 0.35, l + 0.35, color=PALETTE[l], lw=2)
            yl = E[0] if n == 1 else -0.22 + 0.2 * (n - 2) / max(nmax - 2, 1)
            ax.annotate(f"n = {n}（{n * n}）", xy=(n - 1 + 0.35, E[n - 1]), xytext=(nmax - 0.45, yl), fontsize=8, va="center",
                        arrowprops=dict(arrowstyle="-", color="gray", lw=0.5))
        ax.set_xticks(range(nmax))
        ax.set_xlim(-0.5, nmax + 0.6)
        ax.set_xticklabels([f"ℓ = {l}（{spec[l]}）" for l in range(nmax)], fontsize=8)
        ax.set_ylabel(r"$E_n=-1/2n^2$")
        ax.set_title("氫原子：同一 n 的 ℓ 全部簡併")
        ax.grid(axis="x", visible=False)
        ax2 = fig.add_subplot(1, 2, 2)
        for key, col, mk, lab in [("one", PALETTE[0], "o", r"$\mathcal{D}^{11}$（9）"), ("half", PALETTE[1], "s", r"$\mathcal{D}^{\frac{1}{2}\frac{1}{2}}$（4）")]:
            P = np.array(w[key], float)
            ax2.scatter(P[:, 0], P[:, 1], color=col, marker=mk, s=60 if key == "one" else 30, label=lab)
        for (x, y), nm in zip([(1, 1), (1, -1), (-1, 1), (-1, -1)], ["M_+", "N_+", "N_-", "M_-"]):
            ax2.annotate("", xy=(x, y), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="gray"))
            ax2.text(1.15 * x, 1.15 * y, f"${nm}$", ha="center", va="center", fontsize=8)
        ax2.set_aspect("equal")
        ax2.set_xlim(-2.6, 2.6)
        ax2.set_ylim(-2.6, 2.6)
        ax2.set_xlabel(r"$L_z$")
        ax2.set_ylabel(r"$K_z$")
        ax2.set_title("權圖與根（Fig. 5.8.2–5.8.3）")
        ax2.legend(loc="lower left", fontsize=7)


@demo("5.8B", "三維振子的 U3 對稱與殼層（(5.8.35)–(5.8.40)、Fig. 5.8.6）", pages="pp. 426–429")
def oscillator_u3_shells(d, nmax=3, Nmax=4):
    fock = d.value("Fock 能階 (E, 重數)", RT.osc_fock_levels(nmax))
    a = np.diag(np.sqrt(np.arange(1, nmax + 1)), 1)
    I1 = np.eye(nmax + 1)
    A3 = [np.kron(np.kron(a, I1), I1), np.kron(np.kron(I1, a), I1), np.kron(np.kron(I1, I1), a)]
    Hn = sum(x.T @ x for x in A3) + 1.5 * np.eye((nmax + 1) ** 3)
    own = [(e, c) for e, c in _group(np.linalg.eigvalsh(Hn)) if e <= nmax + 1.5 + 1e-9]
    sh = d.value("殼層 N：ℓ 的組成", {N: RT.osc_shell(N)["ls"] for N in range(Nmax + 1)})
    E = {(i, j): _n(RT.E3(i, j), float) for i in (1, 2, 3) for j in (1, 2, 3)}
    bad = max(np.abs(_comm(E[(i, j)], E[(k, l)]) - ((j == k) * E[(i, l)] - (l == i) * E[(k, j)])).max()
              for i, j, k, l in product((1, 2, 3), repeat=4))
    G = {key: _n(v, float) for key, v in RT.U3_G.items()}
    K = {key: _n(v, float) for key, v in RT.U3_K.items()}
    cou = d.value("Coulomb 殼層累計 Σ2n²", list(np.cumsum([2 * n * n for n in range(1, 5)])))
    osc = d.value("振子殼層累計 Σ(N+1)(N+2)", list(np.cumsum([(N + 1) * (N + 2) for N in range(5)])))
    d.say("(5.8.35) 更正：H = p²/2 + ω²r²/2 = ħω(Σa_j†a_j + 3/2)，a_j† = (√ω x_j − ip_j/√ω)/√2ħ；Σa†a 在 U3 下不變。")
    d.say(f"第 N 殼層 E = N + 3/2、簡併 (N+1)(N+2)/2：" + "、".join(f"{e:g}（{c}）" for e, c in fock) + "；ℓ = N, N−2, …（N = 2：d + s；N = 3：f + p）。")
    d.say("(5.8.37)–(5.8.40)：生成元 L_jk（反對稱，就是 𝒢）、K_jk（對稱）與 𝓔_ij（矩陣單位）：[𝓔_ij, 𝓔_kl] = δ_jk𝓔_il − δ_li𝓔_kj，例 𝓔₁₂ = (K₂₁ − G₂₁)/2。")
    d.say("殼層（含自旋 2 倍）：Coulomb 每層 2n² ⇒ 2, 10, 28, 60；振子每層 (N+1)(N+2) ⇒ 2, 8, 20, 40, 70（核幻數 2, 8, 20；28 以上要自旋–軌道）。")
    d.say("書上筆誤：(5.8.35b) 的 a† 應為 (√ω x − ip/√ω)/√2；(5.8.38) 的 𝒦₁₁ 應為 𝒦₂₁。")
    d.check("RT.osc_fock_levels ＝ 截斷 Fock 空間 kron 對角化", [(round(e, 9), c) for e, c in fock], [(round(e, 9), c) for e, c in own])
    d.check("重數 (N+1)(N+2)/2", [c for e, c in fock], [(N + 1) * (N + 2) // 2 for N in range(nmax + 1)])
    d.check("Σ(2ℓ+1) ＝ (N+1)(N+2)/2、ℓ = N, N−2, …", [[sum(2 * l + 1 for l in sh[N]), list(sh[N])] for N in sh],
            [[(N + 1) * (N + 2) // 2, list(range(N, -1, -2))] for N in sh])
    d.check("[𝓔_ij, 𝓔_kl] = δ_jk𝓔_il − δ_li𝓔_kj（81 組）", bad, 0.0)
    d.check("(5.8.40) 𝓔₁₂ = (K₂₁ − G₂₁)/2、𝓔₂₁ = (K₂₁ + G₂₁)/2；G ＝ 𝒢", [E[(1, 2)], E[(2, 1)], G["32"], G["13"], G["21"]],
            [(K["21"] - G["21"]) / 2, (K["21"] + G["21"]) / 2, _n(RT.GX, float), _n(RT.GY, float), _n(RT.GZ, float)])
    d.check("殼層累計 ＝ RT.COULOMB_CLOSURES、RT.OSC_CLOSURES", [cou, osc], [list(RT.COULOMB_CLOSURES), list(RT.OSC_CLOSURES)])

    @d.plot(size=(8, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        for k, (ttl, per, cum, x0, col) in enumerate([("Coulomb（2n²）", [2 * n * n for n in range(1, 5)], cou, 0, PALETTE[0]),
                                                      ("振子（(N+1)(N+2)）", [(N + 1) * (N + 2) for N in range(5)], osc, 1.4, PALETTE[1])]):
            for s, (p, c) in enumerate(zip(per, cum)):
                ax.hlines(s, x0, x0 + 0.8, color=col, lw=3)
                ax.text(x0 + 0.82, s, f"+{p} → {c}", va="center", fontsize=8)
            ax.text(x0 + 0.4, len(per) - 0.4, ttl, ha="center", fontsize=9)
        ax.set_xlim(-0.1, 2.8)
        ax.set_ylim(-0.6, 5.2)
        ax.set_xticks([])
        ax.set_ylabel("殼層（由下往上）")
        ax.set_title("兩種殼層：點電荷 R4 vs 均勻電荷雲 U3")
        ax.grid(False)


@demo("5.8B", "SU(3) 的根與權圖（(5.8.41)–(5.8.44)、Fig. 5.8.4–5.8.5）", pages="pp. 429–434")
def su3_roots_weights(d, n1=2, n2=1):
    cart = RT.su3_cartan()
    H = [_n(cart["H1"]), _n(cart["H2"])]
    Ea = {a: _n(M) for a, M in cart["E"].items()}
    roots = d.value("根 r(α)（α = ±1, ±2, ±3）", {a: tuple(float(x) for x in r) for a, r in cart["roots"].items()})
    own = {a: tuple(float((np.trace(Ea[a].conj().T @ _comm(Hj, Ea[a])) / np.trace(Ea[a].conj().T @ Ea[a])).real) for Hj in H) for a in Ea}
    comm_ok = max(np.abs(_comm(Ea[a], Ea[-a]) - (roots[a][0] * H[0] + roots[a][1] * H[1])).max() for a in (1, 2, 3))
    w = d.value(f"權 (𝒟^{{{n1}{n2}}})：位置 → 重數", RT.su3_weights(n1, n2))
    lam = (n1 + n2, n2)
    cells = [(0, c) for c in range(lam[0])] + [(1, c) for c in range(lam[1])]
    cnt = Counter()
    for fill in product((1, 2, 3), repeat=len(cells)):
        T = dict(zip(cells, fill))
        if all(T[(r, c)] <= T[(r, c + 1)] for (r, c) in cells if (r, c + 1) in T) and all(T[(0, c)] < T[(1, c)] for c in range(lam[1])):
            a1, a2, a3 = (fill.count(v) for v in (1, 2, 3))
            cnt[(a1 - a3, round((a1 - 2 * a2 + a3) / math.sqrt(3), 4) + 0.0)] += 1
    dims = d.value("維度 (00),(10),(20),(30),(11),(21)", [RT.su3_dim(*p) for p in ((0, 0), (1, 0), (2, 0), (3, 0), (1, 1), (2, 1))])
    d.say("(5.8.41)–(5.8.42)：Cartan 子代數 H1 = (𝓔11 − 𝓔33)/√(2N)、H2 = (𝓔11 − 2𝓔22 + 𝓔33)/√(6N)（N = 6）；E_{±1} = 𝓔12/√6 等。")
    d.say("根 r(1) = (0.2887, 0.5000)、r(2) = (0.2887, −0.5000)、r(3) = (0.5774, 0) 與反向：正六邊形；[E_α, E_{−α}] = Σ r_j(α) H_j。")
    d.say("書上筆誤：Fig. 5.8.4(c) 的 r(1)、r(2) 位置對調，r(2) 的第二分量少了負號（本系列照式子畫）。")
    d.say(f"權圖（Fig. 5.8.5）：權 = (a1 − a3, (a1 − 2a2 + a3)/√3)，a_k = 半標準 Young 表裡 k 的個數；𝒟^{{{n1}{n2}}} 有 {sum(w.values())} 個態。")
    d.say("維度 (n1+1)(n2+1)(n1+n2+2)/2：1, 3, 6, 10, 8, 15；振子第 N 殼層 ＝ 𝒟^{N0}。")
    d.check("根 ＝ 由 [H_j, E_α] = r_j E_α 自算", [own[a] for a in sorted(own)], [roots[a] for a in sorted(roots)])
    d.check("[E_α, E_{−α}] = Σ r_j H_j（α = 1, 2, 3）", comm_ok, 0.0, tol=1e-12)
    d.check(f"權 ＝ 自己列舉半標準 Young 表（形狀 {lam}）", sorted(cnt.items()), sorted((k, v) for k, v in w.items()))
    d.check("維度公式", dims, [1, 3, 6, 10, 8, 15])
    d.check(f"Σ 重數 ＝ su3_dim({n1}, {n2})", sum(w.values()), RT.su3_dim(n1, n2))
    if (n1, n2) == (2, 1):
        d.check("卡片 r(1), r(2), r(3)", [roots[1], roots[2], roots[3]], [(0.2887, 0.5), (0.2887, -0.5), (0.5774, 0)], tol=5e-5)

    @d.plot(size=(9, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for a, (x, y) in roots.items():
            ax.annotate("", xy=(x, y), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=PALETTE[0] if a > 0 else PALETTE[1], lw=1.5))
            ax.text(1.18 * x, 1.18 * y, f"r({a})", ha="center", va="center", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlim(-0.75, 0.75)
        ax.set_ylim(-0.7, 0.7)
        ax.set_xlabel(r"$H_1$")
        ax.set_ylabel(r"$H_2$")
        ax.set_title("SU(3) 的根（正六邊形）")
        ax2 = fig.add_subplot(1, 2, 2)
        for (x, y), c in w.items():
            ax2.scatter(x, y, s=50, color=PALETTE[2], zorder=3)
            if c > 1:
                ax2.scatter(x, y, s=180, facecolors="none", edgecolors=PALETTE[3], zorder=3)
        ax2.scatter([], [], s=180, facecolors="none", edgecolors=PALETTE[3], label="二重")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$a_1-a_3$")
        ax2.set_ylabel(r"$(a_1-2a_2+a_3)/\sqrt{3}$")
        ax2.set_title(f"$\\mathcal{{D}}^{{{n1}{n2}}}$ 的權圖（{sum(w.values())} 維）")
        ax2.legend(loc="lower left")


# ================================================================ 附錄 E
@demo("App.E", "附錄 E：由交換關係推出角動量表示 (E.1)–(E.17)", pages="pp. 434–436")
def appendix_e_ladder(d, j=F(5, 2), npts=201):
    o = _jm(j)
    jf = float(j)
    Jp, Jm, J3 = o["Jp"], o["Jm"], o["Jz"]
    I = np.eye(len(J3))
    ms = _ms(j)
    up = d.value("‖J₊|m⟩‖² = j(j+1) − m(m+1)", np.array([jf * (jf + 1) - m * (m + 1) for m in ms]))
    dn = d.value("‖J₋|m⟩‖² = j(j+1) − m(m−1)", np.array([jf * (jf + 1) - m * (m - 1) for m in ms]))
    norm_up = np.array([np.linalg.norm(Jp[:, k]) ** 2 for k in range(len(ms))])
    J32 = d.value("J₊（j = 3/2）", _jm(F(3, 2))["Jp"])
    d.say("(E.2)：[J3, J±] = ±J±、[J₊, J₋] = 2J3——只用這兩條交換關係。")
    d.say("(E.5)–(E.6)：J² = J₊J₋ + J3² − J3 = J₋J₊ + J3² + J3。")
    d.say("(E.11)–(E.12)：α ∓ m = ⟨J±†J± + J3†J3⟩ ≥ 0，所以 m 有上下界：升到 m = j 時 J₊|j⟩ = 0 ⇒ α = j(j+1)；降到 m = −j。")
    d.say("(E.13)–(E.15) 從 j 降整數步到 −j ⇒ 2j 是整數；(E.17) 𝒟^j_{m±1,m}(J±) = √(j(j+1) − m(m±1))（j = 3/2 的 J₊：√3, 2, √3）。")
    d.say("書上筆誤：(E.11)–(E.12) 下面最後一項應為 |⟨b|A|a⟩|²；(E.15) 的 ket 應為 |α j'⟩。")
    d.check("(E.2) [J3, J±] = ±J±、[J₊, J₋] = 2J3", [_comm(J3, Jp), _comm(J3, Jm), _comm(Jp, Jm)], [Jp, -Jm, 2 * J3])
    d.check("(E.5)–(E.6) J² 的兩種寫法 = j(j+1)·1", [Jp @ Jm + J3 @ J3 - J3, Jm @ Jp + J3 @ J3 + J3], [jf * (jf + 1) * I] * 2)
    d.check("‖J₊|m⟩‖² ＝ 矩陣的行範數", norm_up, up)
    d.check_true("允許的 m 上 ‖J±|m⟩‖² ≥ 0，只在 m = ±j 為 0", (up >= -1e-12).all() and (dn >= -1e-12).all() and abs(up[0]) < 1e-12 and abs(dn[-1]) < 1e-12)
    d.check("RT.appendix_e_check(j)", RT.appendix_e_check(j), True)
    d.check("(E.17) 自建 J₊ ＝ RT.jmat", Jp, np.asarray(RT.jmat(j)["Jp"], complex))
    d.check("卡片：j = 3/2 的 J₊ 次對角 √3, 2, √3", np.diag(J32, 1), [math.sqrt(3), 2, math.sqrt(3)])

    @d.plot(size=(7, 4))
    def _(fig):
        ax = fig.add_subplot()
        x = np.linspace(-jf - 1.5, jf + 1.5, npts)
        ax.plot(x, jf * (jf + 1) - x * (x + 1), color=PALETTE[0], label=r"$j(j+1)-m(m+1)$（$J_+$）")
        ax.plot(x, jf * (jf + 1) - x * (x - 1), color=PALETTE[1], ls="--", label=r"$j(j+1)-m(m-1)$（$J_-$）")
        ax.plot(ms, up, "o", color=PALETTE[0])
        ax.plot(ms, dn, "s", color=PALETTE[1], mfc="none")
        ax.axhline(0, color="k", lw=0.8)
        ax.fill_between(x, -6, 0, color="gray", alpha=0.12)
        ax.set_ylim(-6, jf * (jf + 1) + 1.5)
        ax.set_xlabel("m")
        ax.set_ylabel("範數平方")
        ax.set_title(f"j = {j}：範數 ≥ 0 迫使 −j ≤ m ≤ j")
        ax.legend(loc="lower center", fontsize=8)
