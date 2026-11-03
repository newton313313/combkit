# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch8.py 複製；請改 harter_sym 那份再同步。
r"""
ch8.py —— 第 8 章 Symmetry Analysis for Semiclassical and Quantum Mechanics: Dynamics with High Quanta 的演示（30 個）

（相對路徑以 C:\mypython\manim\projects\harter_sym\ 為基準。書頁 = PDF 頁 + 684。數學模組 codes\utils\sym_dyn.py（DY）；
 式子與筆誤見 ref\md\ch08_formulas.md，場景卡數字見 notes\plan_ch08.md §6。單位：諧振子 ħ = μ = ω = 1；拋射體用 SI、質量本系列取 1 kg。）

contact_legendre_envelopes —— §8.1A —— 圓族包絡（一般接觸轉換）、直線族包絡（Legendre）、L(q̇) 與 H(p) 的切線（Fig. 8.1.1–8.1.3）
action_stationarity_hj —— §8.1B —— S_P 對端點固定的變分一階不變（拋物線）、∂S_P/∂r1 = p1、∂S_P/∂T = −H、S_H = S_P + HT
projectile_action_card —— §8.1C —— 拋射體 v0 16、頂點 32、射程 64、45° 的 S_H 965.4365、S_P 241.3591；(8.1.27)、(8.1.30b) 筆誤
projectile_caustic_wavefronts —— §8.1C —— 軌跡族、焦散 y = 32 − x²/128、S_H 波前（Fig. 8.1.6）、頂點 S_H = 1024/3、波前 ⟂ 軌跡
semiclassical_wkb_limit —— §8.1D —— ψ = e^{iS/ħ} ⇒ (8.1.38) → HJ；WKB 條件 ħ|p'|/p² = 0.0316；WKB 波函數對 ⟨x|5⟩
huygens_wavelets —— §8.1E —— 同心波前 10、20、30；小波包絡；最佳路徑 20 與偏 75.52° 的折線 30；Feynman 駐相
displacement_boost_bch —— §8.2 —— D(x0)、B(p0)、Q 與 BCH：⟨0|Q|0⟩ = e^{−5/2} = 0.0821，照印的指數給 12.1825
coherent_state_poisson —— §8.2 —— |α|² = 5 的 Poisson 振幅 c_0…c_10、⟨n⟩ = 5、Δn = 2.2361；Fig. 8.3.1 的六列
coherent_packet_motion —— §8.2 —— 相干波包的快照、x_t、p_t、ΔxΔp = ½、E_c = 5、E_q = 5.5、S_H (8.2.31)；閉式 ＝ 級數 ＝ FFT
snapshot_eigenfunction_synthesis —— §8.3A —— 十張相位快照合成 c5⟨x|5⟩：誤差 0.0299（N = 12：0.0091），照印的號 1.4276
autocorrelation_ftac_ho —— §8.3A —— 諧振子 AC(t)、|AC(π)| = 4.54e−5；FTAC 峰在 n + ½、高 |c_n|²
maslov_index_ho —— §8.3A —— 半古典 AC 的峰 E_FT = 5、FT 態 E_SC = 5.5 ⇒ Maslov α = ½；(8.3.20)、(8.3.22) 筆誤
rotor_packet_quantization —— §8.3A —— J = 10 轉子（Fig. 8.3.3）：K = 8 叢 53.1461、53.1489；骨架法 E_SC = 53.135；係數 (8.3.31)、(8.3.32)；EBK 53.214
minimal_coupling_gauge —— §8.4A —— L → p = μv + qA → H；A·p 與 E·r 的規範推動（sympy）；平移 qE0/μω² = 1.758e−15 m；矩陣元比 ω_NB/ω
spectral_function_perturbation —— §8.4B —— |S(Δ,τ)|²：峰 τ²、零點 ±2π/τ、面積 2πτ、旁帶；弱驅動數值解 ＝ (8.4.37)；黃金律
oscillator_strengths_trk —— §8.4B —— 振子強度：諧振子 δ_{n1}；氫 1s → np 0.4162、0.0791、0.0290，束縛 0.5650 ＋ 連續 0.4350 ＝ 1（TRK）
two_level_lab_frame —— §8.5A —— 實驗室座標的兩能階：旋轉波 (8.5.5) 與實餘弦 (8.5.4a) 的布居、曲柄 (8.5.6)
crank_spin_precession —— §8.5B —— dS/dt = ω × S 的進動 ＝ Schrödinger 方程的 ⟨σ⟩/2；曲柄尖端繞圓
rotating_frame_crank —— §8.5C —— 轉動座標的靜止曲柄 (r, 0, Δ)；Fig. 8.5.1 三格（Δ ≫ r、Δ ~ r、Δ = 0）的圓錐與最大躍遷
rabi_power_broadening —— §8.5C —— Rabi 公式 (8.5.17)：π 脈衝 15.7080、Δ = r 最大 ½、FWHM 2r；大失諧回到一階微擾
bloch_siegert_shift —— §8.5D —— 全 Hamilton 量的 Floquet 共振位移 0.010025 ＝ r²/4ε + r⁴/64ε³；(8.5.21) 的號
bloch_equations_damping —— §8.5E —— Bloch 方程 (8.5.35) 的螺旋與穩態 S_z = −0.0556、上能階 0.4444；熱平衡 −0.3808
ac_stark_dressed —— §8.5F —— 穿衣態雙曲線（Fig. 8.5.3）：分裂 r、AC 位移 0.25、DC 位移 0.0590；Fig. 8.5.4 的 δ、δ'、θ
adiabatic_following —— §8.5F —— Δ 由 +20 掃到 −20：自旋跟著曲柄翻轉，反轉 0.98 ＝ Landau–Zener
photon_mode_operators —— §8.6A —— 一個光子的場振幅 √(ħ/2ε0ωV)、模能量 (8.6.3)；吸收 √n、放射 √(n+1)；數態與相干態的場起伏
einstein_A_hydrogen —— §8.6B —— 偏振與方向和 8π/3；氫 2p → 1s：|z|² = 0.5549 a0²、A = 6.2683e8 s⁻¹（三種單位 ＋ 黃金律數值）、壽命 1.595 ns
jc_hamiltonian_blocks —— §8.7A —— Jaynes–Cummings 矩陣：與激發數對易、分成 2×2 塊 (8.7.10)、書上的 i 相位不改本徵值
jc_eigen_ladder —— §8.7B —— JC 能階梯（Fig. 8.7.1，Δ = 0.3、0、−0.3）；共振分裂 g√N：0.1、0.2、0.3、0.4
mollow_triplet —— §8.7C —— Mollow 三重線 10.5、10、9.5；遠離共振 10.3、9.7；JC 本身（N = 100、g = 0.04）10.4992、9.5008
jc_collapse_revival —— §8.7C —— 相干場中的原子：反轉 W(t) = ΣP_n cos(g√(n+1)t) 的崩塌與復活（t_R ≈ 4π√n̄/g）＝ 完整矩陣演化
"""
import math

import numpy as np
from scipy.integrate import quad, simpson, solve_ivp
from scipy.optimize import brentq

from matplotlib import colormaps
from matplotlib.patches import Rectangle

from .core import PALETTE, demo, load

DY = load("sym_dyn")
SC = load("sym_coup")

PI = math.pi
SQ10 = math.sqrt(10.0)

SECTIONS = [
    ("8.1A", "Contact Transformations"),
    ("8.1B", "Action Functions"),
    ("8.1C", "Generators for Classical Trajectories and Wave Fronts"),
    ("8.1D", "Semiclassical Approximation for Schrödinger Equation"),
    ("8.1E", "Huygens's Principle and Semiclassical Mechanics"),
    ("8.2", "Coherent Harmonic Oscillator States"),
    ("8.3A", "Wave-Packet Propagation and Spectral Quantization"),
    ("8.4A", "Lagrangians and Hamiltonians for Electromagnetic Interactions"),
    ("8.4B", "Semiclassical Radiation Perturbation Theory"),
    ("8.5A", "Two-State Schrödinger Equations"),
    ("8.5B", "Spin and Crank Vector Visualization of Two-State Hamiltonian"),
    ("8.5C", "Rotating-Wave Solutions"),
    ("8.5D", "Bloch-Siegert Corrections"),
    ("8.5E", "Damping and the Bloch Equations"),
    ("8.5F", "Dressed Eigenstates"),
    ("8.6A", "Electromagnetic Fields and Operators"),
    ("8.6B", "Electromagnetic Quantum States and Transitions"),
    ("8.7A", "Jaynes-Cummings Hamiltonian"),
    ("8.7B", "Jaynes-Cummings Eigensolutions"),
    ("8.7C", "Transitions in the Jaynes-Cummings Model"),
]


# ======================================================================== 小工具
def _spin(psi) -> np.ndarray:
    """S = ⟨σ⟩/2（SC.spin_vector 的逐列版）：psi 是 (n, 2) → (n, 3)。"""
    return np.array([SC.spin_vector(p) for p in np.atleast_2d(psi)])


def _rotor_sc_fast(T: float = 40.0, nt: int = 801, rtol: float = 1e-9) -> dict:
    """DY.rotor_sc 的較快版本（同一個自旋相干態 TDVP 與作用量相位，積分容差 1e−9、狀態向量化建構）：
    ṅ = (1/J)∇E × n、E(n) = J(J−½)ΣA_i n_i² + (J/2)ΣA_i、S = ∫(J cos θ φ̇ − E)dt、|Ψ(t)⟩ = e^{iS}|n(t)⟩。"""
    J = DY.ROTOR["J"]
    Av = np.array([DY.ROTOR["A"], DY.ROTOR["B"], DY.ROTOR["C"]])
    H = DY.rotor_H()
    Jx, Jy, Jz = DY._jm(J)
    mval, U = np.linalg.eigh(Jy)
    Jzd = np.real(np.diag(Jz))
    c1, c0 = J * (J - 0.5), J / 2 * Av.sum()

    def rhs(t, y):
        n = y[:3]
        nd = np.cross(2 * c1 * Av * n, n) / J
        phid = (n[0] * nd[1] - n[1] * nd[0]) / (n[0] ** 2 + n[1] ** 2)
        E = c1 * np.sum(Av * n * n) + c0
        return np.concatenate([nd, [J * n[2] * phid - E, phid]])

    b = math.radians(DY.ROTOR["beta0"])
    n0 = np.array([math.sin(b), 0.0, math.cos(b)])
    y0 = np.concatenate([n0, [0.0, math.atan2(n0[1], n0[0])]])
    ts = np.linspace(0, T, nt)
    kw = dict(rtol=rtol, atol=rtol * 0.1, method="DOP853")
    fw = solve_ivp(rhs, (0, T), y0, t_eval=ts, **kw)
    bw = solve_ivp(rhs, (0, -T), y0, t_eval=-ts, **kw)
    W0 = U.conj().T[:, 0]                                         # U†|J J⟩

    def states(sol):
        nv = sol.y[:3]
        th = np.arccos(np.clip(nv[2] / np.linalg.norm(nv, axis=0), -1, 1))
        V = (np.exp(-1j * np.outer(th, mval)) * W0[None, :]) @ U.T     # e^{−iθJy}|J J⟩
        return np.exp(1j * sol.y[3])[:, None] * np.exp(-1j * np.outer(sol.y[4], Jzd)) * V
    psf, psb = states(fw), states(bw)
    psi0 = psf[0]
    ac = psf @ psi0.conj()
    fun = lambda e: float(DY.ftac(ts, ac, [e])[0])
    eft = DY._refine_peak(fun, 53.1, 0.6)[0]
    w = np.full(nt, ts[1] - ts[0])
    w[0] = w[-1] = w[0] / 2
    vec = (w * np.exp(1j * eft * ts)) @ psf + (w * np.exp(-1j * eft * ts)) @ psb - w[0] * psi0
    esc = float(np.real(vec.conj() @ H @ vec) / np.real(vec.conj() @ vec))
    vec = vec / np.linalg.norm(vec)
    ms = list(range(J, -J - 1, -1))
    vec = vec * np.exp(-1j * np.angle(vec[ms.index(8)]))
    coeffs = [float(np.real(vec[ms.index(k)])) for k in (10, 8, 6, 4, 2, 0)]
    return dict(E_FT=eft, E_SC=esc, coeffs=coeffs, ts=ts, ac=ac, n_path=fw.y[:3].T,
                E_cs=float(np.real(psi0.conj() @ H @ psi0)))


def _sweep(r: float, D0: float, T: float, nstep: int, keep: int = 201) -> tuple:
    """轉動座標 H = Δ(t)σ_z/2 + rσ_x/2、Δ 由 +D0 線性掃到 −D0：每步用中點 Δ 的 2×2 閉式指數（純 Python 複數，快）。
    從下穿衣態出發 → (時間, ψ1, ψ2) 的取樣列表。"""
    v = 2 * D0 / T
    dt = T / nstep
    th0 = math.atan2(r, D0)
    a, b = -math.sin(th0 / 2) + 0j, math.cos(th0 / 2) + 0j
    every = max(nstep // (keep - 1), 1)
    out = [(0.0, a, b)]
    hx = r / 2
    for k in range(nstep):
        hz = (D0 - v * (k + 0.5) * dt) / 2
        h = math.hypot(hz, hx)
        c, s = math.cos(h * dt), math.sin(h * dt) / h
        a, b = (c - 1j * s * hz) * a - 1j * s * hx * b, -1j * s * hx * a + (c + 1j * s * hz) * b
        if (k + 1) % every == 0:
            out.append(((k + 1) * dt, a, b))
    return out


def _weak_drive(ts, wnb=1.0, w=0.9, V0=0.002, phi=0.3):
    """弱驅動兩能階（E·r 的實餘弦，r_NB = 1）的交互作用表象數值解 c_N(t)，與 (8.4.37) 的一階振幅（含 i）。"""
    def rhs(t, y):
        c = y[:2] + 1j * y[2:]
        Hi = -V0 * math.cos(w * t - phi)
        dc = -1j * np.array([Hi * np.exp(-1j * wnb * t) * c[1], Hi * np.exp(1j * wnb * t) * c[0]])
        return np.concatenate([dc.real, dc.imag])
    sol = solve_ivp(rhs, (0, ts[-1]), [1, 0, 0, 0], t_eval=ts, rtol=1e-10, atol=1e-13)
    cN = sol.y[1] + 1j * sol.y[3]
    pert = 1j * V0 / 2 * (np.exp(1j * phi) * DY.S_amp(wnb - w, ts) + np.exp(-1j * phi) * DY.S_amp(wnb + w, ts))
    return cN, pert


def _h_continuum_dfdE(E):
    """氫 1s 的連續譜振子強度密度 df/dE（E = k²/2 hartree；ch08_formulas〔注 10〕）。"""
    k = np.sqrt(2 * np.asarray(E, float))
    return (2 ** 8 / 3) * np.exp(-4 / k * np.arctan(k)) / ((1 + k * k) ** 4 * (1 - np.exp(-2 * PI / k)))


# ======================================================================== §8.1A
@demo("8.1A", "接觸轉換：圓族與直線族的包絡、L↔H 的切線", pages="pp. 687–690")
def contact_legendre_envelopes(d, R=0.7, n_circles=9, n_lines=9, xj_card=(1.0, -1.5), m=2.0, qdot=1.0):
    f = lambda x: x ** 2 / 2
    fp = lambda x: x
    xs = np.linspace(-2.2, 2.2, 201)
    env_c = d.value("圓族包絡（平行曲線）", DY.circle_envelope(f, fp, R, xs))
    xc = np.linspace(-2, 2, n_circles)
    d.value("圓心 (x_j, y_j)", np.stack([xc, f(xc)], axis=1))
    lines = d.value("直線族（斜率 x_j, 截距 −y_j）", np.array(DY.line_family(f, np.linspace(-2, 2, n_lines))))
    tang = d.value("卡上切點 (X_j, Y_j)", DY.line_envelope(f, fp, xj_card))
    p1 = d.value("p1 = ∂L/∂q̇", m * qdot)
    H1 = d.value("H(p1) = p1 q̇ − L", p1 * qdot - m * qdot ** 2 / 2)
    d.value("切線截距 −H", -H1)
    d.say("(8.1.1)：曲線 y = x²/2 上每點生成一個圓 S = (X−x)² + (Y−y)² = R²（R = ", R, "）；∂S/∂x = 0 與 S = 常數挑出包絡＝平行曲線。")
    d.say("(8.1.2)：Legendre 是 S = y + Y − xX = 0 的特例：點 (x_j, y_j) 生成直線 Y = x_jX − y_j，直線族的包絡 Y = X²/2（y = x²/2 自對偶）。")
    d.say("切點 X = ∂y/∂x、Y = xX − y：x_j = 1 → (1, 0.5)、x_j = −1.5 → (−1.5, 1.125)。")
    d.say("(8.1.3)：L = (m/2)q̇²（本系列 m = 2）在 q̇ = 1 的切線斜率 p = ∂L/∂q̇ = 2、截距 −H = −1；反過來 H(p) = p²/2m 在 p = 2 的斜率 q̇ = 1。")
    d.say("核對：包絡到原曲線的距離用暴力最近點；Legendre 包絡用直線族逐點取極大 max_x[xX − y(x)]（(8.1.2c)）。")
    xg = np.linspace(-3.5, 3.5, 7001)
    cg = np.stack([xg, f(xg)], axis=1)
    dist = np.sqrt(((env_c[:, None, :] - cg[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
    d.check("圓族包絡到曲線的最近距離 ＝ R（暴力最近點）", float(np.max(abs(dist - R))), 0.0, tol=1e-5)
    Xs = np.linspace(-2, 2, 81)
    d.check("max_x[xX − y(x)] ＝ X²/2（直線族逐點取極大）", DY.legendre_numeric(f, Xs, np.linspace(-4, 4, 16001)), Xs ** 2 / 2, tol=1e-6)
    d.check("切點 (x_j, x_j²/2)", tang, [[x, x ** 2 / 2] for x in xj_card])
    Hn = float(DY.legendre_numeric(lambda v: m * v ** 2 / 2, [p1], np.linspace(-6, 6, 120001))[0])
    d.check("H(p1)：p q̇ − L ＝ 數值 max_q̇[p q̇ − L] ＝ p²/2m", [H1, Hn], [p1 ** 2 / (2 * m)] * 2, tol=1e-6)

    @d.plot(size=(12, 4))
    def _(fig):
        ax1, ax2, ax3 = fig.subplots(1, 3)
        xx = np.linspace(-2.6, 2.6, 200)
        th = np.linspace(0, 2 * PI, 100)
        for k, x0 in enumerate(xc):
            ax1.plot(x0 + R * np.cos(th), f(x0) + R * np.sin(th), color=PALETTE[0], lw=0.6, alpha=0.6,
                     label=r"圓 $S=R^2$" if k == 0 else None)
        ax1.plot(xx, f(xx), color="k", lw=1.5, label=r"$y=x^2/2$")
        ax1.plot(env_c[:, 0], env_c[:, 1], color=PALETTE[1], lw=2, label="包絡")
        ax1.set_aspect("equal")
        ax1.set_xlim(-3, 3)
        ax1.set_ylim(-1, 3.6)
        ax1.set_xlabel("X")
        ax1.set_ylabel("Y")
        ax1.set_title("一般接觸轉換（Fig. 8.1.1）")
        ax1.legend(loc="upper center")
        XX = np.linspace(-2.5, 2.5, 50)
        for k, (s, b) in enumerate(lines):
            ax2.plot(XX, s * XX + b, color="0.6", lw=0.7, label=r"$Y=x_jX-y_j$" if k == 0 else None)
        ax2.plot(XX, XX ** 2 / 2, color=PALETTE[1], lw=2, label=r"包絡 $Y=X^2/2$")
        ax2.plot(tang[:, 0], tang[:, 1], "o", color=PALETTE[2], label="卡上切點")
        ax2.set_ylim(-2.2, 3.2)
        ax2.set_xlabel("X")
        ax2.set_ylabel("Y")
        ax2.set_title("Legendre（Fig. 8.1.2）")
        ax2.legend(loc="upper center")
        qq = np.linspace(-0.4, 2.0, 100)
        ax3.plot(qq, m * qq ** 2 / 2, color="k", label=r"$L=(m/2)\dot q^2$")
        ax3.plot(qq, p1 * qq - H1, color=PALETTE[0], label=f"切線 斜率 p = {p1:g}")
        ax3.plot([qdot], [m * qdot ** 2 / 2], "o", color=PALETTE[1])
        ax3.plot([0], [-H1], "s", color=PALETTE[3], label=f"截距 −H = {-H1:g}")
        ax3.axhline(0, color="0.5", lw=0.6)
        ax3.axvline(0, color="0.5", lw=0.6)
        ax3.set_xlabel(r"$\dot q$")
        ax3.set_ylabel("L")
        ax3.set_title("L 與 H 的 Legendre（Fig. 8.1.3）")
        ax3.legend(loc="upper left")


# ======================================================================== §8.1B
@demo("8.1B", "作用量 S_P 的穩定性與 HJ 關係（拋射體）", pages="pp. 690–695")
def action_stationarity_hj(d, theta=37.0, T=3.3, amp=3.0):
    m, f, eps = DY.FALL["m"], DY.FALL["F"], DY.FALL["eps"]
    x1, y1, vx, vy1 = [float(u) for u in DY.fall_state(theta, T)]
    SP = d.value("S_P（(8.1.28)，J·s）", DY.SP_closed((0, 0), (x1, y1), T))
    SH = d.value("S_H（(8.1.24)，J·s）", DY.SH_closed(theta, T))
    d.value("終點 r1", (x1, y1))
    ts = np.linspace(0, T, 2001)
    x, y, vxa, vya = DY.fall_state(theta, ts)
    eta = amp * np.stack([np.sin(PI * ts / T), 0.5 * np.sin(2 * PI * ts / T)])
    etad = amp * np.stack([PI / T * np.cos(PI * ts / T), PI / T * np.cos(2 * PI * ts / T)])

    def S_of(lam):
        Y = y + lam * eta[1]
        VX, VY = vxa + lam * etad[0], vya + lam * etad[1]
        return simpson(m * (VX ** 2 + VY ** 2) / 2 + f * Y, x=ts)
    lams = np.linspace(-1, 1, 21)
    Ss = d.value("S_P(λ)（端點固定的變形路徑 r + λη）", np.array([S_of(lam) for lam in lams]))
    d.value("λ 格點", lams)
    c2, c1, c0 = np.polyfit(lams, Ss, 2)
    c2_exact = d.value("二次係數 (m/2)∫|η̇|²dt = (m/2)A²π²/T", m / 2 * amp ** 2 * PI ** 2 / T)
    h = 1e-5
    dSdx = (DY.SP_closed((0, 0), (x1 + h, y1), T) - DY.SP_closed((0, 0), (x1 - h, y1), T)) / (2 * h)
    dSdy = (DY.SP_closed((0, 0), (x1, y1 + h), T) - DY.SP_closed((0, 0), (x1, y1 - h), T)) / (2 * h)
    dSdT = (DY.SP_closed((0, 0), (x1, y1), T + h) - DY.SP_closed((0, 0), (x1, y1), T - h)) / (2 * h)
    d.value("∂S_P/∂r1（數值差分）", (dSdx, dSdy))
    d.value("∂S_P/∂T（數值差分）", dSdT)
    d.say("(8.1.4)–(8.1.6)：S_P = ∫L dt 在端點與時間固定的變分下一階不變；L 對速度二次、位能線性 ⇒ S_P(λ) = S_P + λ²(m/2)∫|η̇|²dt。")
    d.say("例：書上 ε = 128 J、F = −4 N（本系列 m = 1 kg），仰角 ", theta, "°、T = ", T, " s：S_P = ", f"{SP:.4f}", "、S_H = ", f"{SH:.4f}", " J·s。")
    d.say("(8.1.7)–(8.1.12)：固定能量比較時用 S_H = ∫p·dr = S_P + HT。")
    d.say("(8.1.15)：dS_P = p·dr1 − H dt1 ⇒ ∂S_P/∂r1 = p1 = m v1、∂S_P/∂T = −H = −ε（HJ (8.1.17)）；固定能量 H(∂S_H/∂r, r) = ε（(8.1.20)）。")
    d.say("書上筆誤：(8.1.5) 第二行分母 δr 應 ∂r；p. 695 的 TIME-DEPENDENT（指 (8.1.20)）應 TIME-INDEPENDENT。")
    d.check("S_P(λ) 的擬合：λ⁰ 項 ＝ (8.1.28)、λ¹ 項 ＝ 0（一階不變）、λ² 項 ＝ (m/2)∫|η̇|²", [c0, c1, c2], [SP, 0.0, c2_exact], tol=1e-7)
    d.check("∂S_P/∂r1 = m v1、∂S_P/∂T = −ε（有限差分）", [dSdx, dSdy, dSdT], [m * vx, m * vy1, -eps], tol=1e-5)
    d.check("S_H ＝ S_P + εT（(8.1.12)）", SH, SP + eps * T, tol=1e-9)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for lam, col in ((-1, PALETTE[3]), (-0.5, PALETTE[4]), (0.5, PALETTE[2]), (1, PALETTE[0])):
            ax1.plot(x + lam * eta[0], y + lam * eta[1], color=col, lw=1, label=f"λ = {lam:g}")
        ax1.plot(x, y, color="k", lw=2.2, label="自然路徑")
        ax1.plot([0, x1], [0, y1], "o", color=PALETTE[1])
        ax1.set_xlabel("x (m)")
        ax1.set_ylabel("y (m)")
        ax1.set_title("端點固定的變形路徑")
        ax1.legend()
        ll = np.linspace(-1.1, 1.1, 100)
        ax2.plot(ll, c0 + c2_exact * ll ** 2, color=PALETTE[0], label=r"$S_P+\lambda^2(m/2)\int|\dot\eta|^2dt$")
        ax2.plot(lams, Ss, "o", color=PALETTE[1], ms=4, label="數值 ∫L dt")
        ax2.set_xlabel(r"$\lambda$")
        ax2.set_ylabel(r"$S_P$ (J·s)")
        ax2.set_title("S_P 在自然路徑上取極值")
        ax2.legend()


# ======================================================================== §8.1C
@demo("8.1C", "拋射體的 S_P、S_H 與書上的數（ε = 128 J、F = −4 N）", pages="pp. 695–698")
def projectile_action_card(d, theta=45.0):
    m, f, eps = DY.FALL["m"], DY.FALL["F"], DY.FALL["eps"]
    fc = DY.fall_card()
    v0 = d.value("v0 = √(2ε/m)（m/s）", fc["v0"])
    d.value("垂直上拋頂點、時間", (fc["apex"], fc["T_apex"]))
    d.value("45° 射程", fc["range"])
    g = -f / m
    T = d.value("落地時間 T（s）", 2 * v0 * math.sin(math.radians(theta)) / g)
    x1, y1, vx, vy1 = [float(u) for u in DY.fall_state(theta, T)]
    vy0 = v0 * math.sin(math.radians(theta))
    d.value("射程（m）", x1)
    sp = [DY.SP_closed((0, 0), (x1, y1), T), DY.SP_initial((vx, vy0), 0.0, T), DY.SP_numeric(theta, T)]
    sh = [DY.SH_closed(theta, T), DY.SH_numeric(theta, T)]
    SP = d.value("S_P（J·s）", sp[0])
    SH = d.value("S_H（J·s）", sh[0])
    hh = 1e-4
    dSPdT = (DY.SP_numeric(theta, T + hh) - DY.SP_numeric(theta, T - hh)) / (2 * hh)
    Lval = m * (vx ** 2 + vy1 ** 2) / 2 + f * y1
    right = m * vx ** 2 / 2 + m * vy0 ** 2 / 2 + f * 0.0 + 2 * f * vy0 * T + f ** 2 * T ** 2 / m
    book = m * vx ** 2 / 2 + m * vy0 ** 2 / 2 + f * 0.0 + 2 * f * 0.0 * T + f ** 2 * T ** 2 / m
    d.value("落地時的 L、(8.1.30b) 更正式、照印式", (Lval, right, book))
    fchk = DY.fall_checks()
    d.say("(8.1.21)–(8.1.26)：H = p²/2m − fy、ε = 128 J、F = −4 N（本系列 m = 1 kg）⇒ v0 = 16 m/s、垂直頂點 32 m（T = 4 s）、45° 射程 64 m。")
    d.say("(8.1.24)：S_H = s_x + s_y，s_x = mẋ0(x1 − x0)、s_y = (m²/3f)(ẏ1³ − ẏ0³)；仰角 ", theta, "° 落地 T = ", f"{T:.4f}", " s、S_H = ", f"{SH:.4f}", " J·s。")
    d.say("(8.1.28)–(8.1.29)：S_P 用終點或初速表示，= S_H − εT = ", f"{SP:.4f}", " J·s。")
    d.say("(8.1.30)–(8.1.31)：∂S_P/∂T = −H、沿軌跡 dS_P/dT = L、∂S_H/∂ε = T。")
    d.say("書上筆誤：(8.1.27) 括號 (m/2)ẋ0 應 (m/2)ẋ0²；(8.1.30b)ₓ 的 2fy0T 應 2fẏ0T（照印的差 2fẏ0T = ", f"{right - book:.2f}", "）。")
    d.check("S_P：(8.1.28) ＝ (8.1.29) ＝ ∫L dt 數值", sp[:2], [sp[2], sp[2]], tol=1e-8)
    d.check("S_H：(8.1.24) ＝ ∫p·dr 數值 ＝ S_P + εT", [sh[0], sh[0]], [sh[1], sp[0] + eps * T], tol=1e-8)
    d.check("dS_P/dT（數值差分）＝ L ＝ (8.1.30b) 更正式", [dSPdT, right], [Lval, Lval], tol=1e-6)
    d.check_true("照印的 (8.1.30b)、(8.1.27) 不合；∂S_H/∂ε = T（DY.fall_checks）",
                 abs(book - Lval) > 1.0 and fchk["27_right"] and fchk["dSH_deps"] and fchk["dSP_dT_partial"])
    if abs(theta - 45.0) < 1e-12:
        d.check("卡上 45°：T、S_H、S_P", [round(T, 4), round(SH, 4), round(SP, 4)], [5.6569, 965.4365, 241.3591])

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        tt = np.linspace(0, T, 120)
        xa, ya, _, _ = DY.fall_state(theta, tt)
        ax1.plot(xa, ya, color=PALETTE[0], lw=2, label=f"仰角 {theta:g}°")
        tv = np.linspace(0, 2 * v0 / g, 60)
        xv, yv, _, _ = DY.fall_state(90.0, tv)
        ax1.plot(xv, yv, color=PALETTE[3], lw=2, label="垂直上拋")
        ax1.plot([0, x1], [fc["apex"], 0], "o", color=PALETTE[1])
        ax1.annotate(f"頂點 {fc['apex']:.0f} m", (0, fc["apex"]), xytext=(6, 28))
        ax1.annotate(f"射程 {x1:.0f} m", (x1, 0), xytext=(x1 - 22, 3))
        ax1.set_xlabel("x (m)")
        ax1.set_ylabel("y (m)")
        ax1.set_title("等能量的拋射體")
        ax1.legend(loc="center right")
        tt = np.linspace(0.02, T, 120)
        xa, ya, _, _ = DY.fall_state(theta, tt)
        spt = np.array([DY.SP_closed((0, 0), (a_, b_), t_) for a_, b_, t_ in zip(xa, ya, tt)])
        ax2.plot(tt, spt + eps * tt, color=PALETTE[0], label=r"$S_H=S_P+\varepsilon t$")
        ax2.plot(tt, spt, color=PALETTE[1], label=r"$S_P$")
        ax2.plot(tt, eps * tt, "--", color="0.5", label=r"$\varepsilon t$")
        ax2.set_xlabel("t (s)")
        ax2.set_ylabel("J·s")
        ax2.set_title("沿軌跡的作用量")
        ax2.legend()


@demo("8.1C", "軌跡族的焦散與 S_H 波前（Fig. 8.1.6）", pages="pp. 697–700")
def projectile_caustic_wavefronts(d, thetas=tuple(range(15, 166, 15)), levels=DY.FIG816_LEVELS, n=60, ymin=-8.0):
    m, f, eps = DY.FALL["m"], DY.FALL["F"], DY.FALL["eps"]
    v0 = DY.fall_v0()
    g = -f / m
    trajs = []
    for th in thetas:
        vy0 = v0 * math.sin(math.radians(th))
        trajs.append(DY.trajectory(th, 40, (vy0 + math.sqrt(vy0 ** 2 + 2 * g * 4.0)) / g))     # 到 y = −4 為止
    d.value("軌跡族（每條 (40, 2)）", trajs)
    xc = np.linspace(-64, 64, 129)
    d.value("焦散 y = 32 − x²/128", np.stack([xc, DY.caustic(xc)], axis=1))
    curves = d.value("波前 {S_H: [段]}", DY.fig816_curves(levels, n, ymin))
    apex = d.value("垂直上拋到頂點的 S_H（J·s）", DY.SH_closed(90.0, v0 / g))
    touch = np.array([[v0 ** 2 / (g * math.tan(math.radians(th))), 0.0] for th in thetas])
    touch[:, 1] = DY.caustic(touch[:, 0])
    d.value("各軌跡切焦散的點", touch)
    ortho = d.value("波前切線與 p 夾角餘弦的最大值（S_H = 200、450）",
                    max(DY.orthogonality(200.0, [20.0, 60.0, 100.0, 140.0]), DY.orthogonality(450.0, [30.0, 90.0, 150.0])))
    d.say("Fig. 8.1.6(a)：同能量 ε = 128 J、不同仰角的拋物線族；包絡（焦散）y = ε/|F| − |F|x²/4ε = 32 − x²/128。")
    d.say("仰角 θ 的軌跡切焦散於 x = v0²/(g tan θ)；焦散以外的點到不了。")
    d.say("Fig. 8.1.6(b)：S_H = 50, 100, …, 1000 的等作用量曲線（每條軌跡上解 S_H(t) = 常數），(8.1.17)–(8.1.20) 的 HJ 解。")
    d.say("垂直上拋到頂點 S_H = ∫₀³² √(2m(ε − |F|y)) dy = 1024/3 = ", f"{apex:.4f}", " J·s ⇒ S_H ≥ 350 的波前碰到焦散而反射成「蝙蝠頭」（這也支持 m = 1 kg）。")
    d.say("(8.1.19)：dS_H = p·dr ⇒ 波前與軌跡正交（數值夾角餘弦 ", f"{ortho:.1e}", "）。")
    u = np.sinh(np.linspace(-7, 7, 4001))
    xg = np.concatenate([-np.linspace(60, 1, 60), np.linspace(1, 60, 60)])
    Y = xg[None, :] * u[:, None] - g * xg[None, :] ** 2 * (1 + u[:, None] ** 2) / (2 * v0 ** 2)
    d.check("焦散 ＝ 軌跡族逐點最高（對 tan θ 暴力取極大）", Y.max(axis=0), DY.caustic(xg), tol=1e-3)
    ok_ = np.abs(np.cos(np.radians(np.array(thetas, float)))) > 1e-6          # 垂直那條（切在頂點）不用斜率式
    tn = np.tan(np.radians(np.array(thetas, float)[ok_]))
    xt_ = touch[ok_, 0]
    ytraj = xt_ * tn - g * xt_ ** 2 * (1 + tn ** 2) / (2 * v0 ** 2)
    slope = tn - g * xt_ * (1 + tn ** 2) / v0 ** 2
    d.check("切點上軌跡與焦散同高、同斜率（解析）", [ytraj, slope], [touch[ok_, 1], -xt_ / 64], tol=1e-9)
    apex_q = quad(lambda yy: math.sqrt(2 * m * (eps + f * yy)), 0, eps / abs(f))[0]
    d.check("頂點 S_H：(8.1.24) ＝ ∫p dy 數值 ＝ 1024/3", [apex, apex_q], [1024 / 3, 1024 / 3], tol=1e-8)
    d.check_true("波前 ⟂ 軌跡（餘弦 < 1e−6）", ortho < 1e-6)

    @d.plot(size=(11, 4.4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for k, tr in enumerate(trajs):
            ax1.plot(tr[:, 0], tr[:, 1], color=PALETTE[0], lw=0.9, label="軌跡" if k == 0 else None)
        ax1.plot(xc, DY.caustic(xc), "--", color=PALETTE[1], lw=1.8, label=r"焦散 $y=32-x^2/128$")
        ax1.plot(touch[:, 0], touch[:, 1], "o", color=PALETTE[1], ms=3)
        ax1.set_xlim(-70, 70)
        ax1.set_ylim(-6, 36)
        ax1.set_xlabel("x (m)")
        ax1.set_ylabel("y (m)")
        ax1.set_title("等能軌跡族與焦散")
        ax1.legend(loc="lower center")
        cmap = colormaps["viridis"]
        lv = list(curves.keys())
        for tr in trajs:
            ax2.plot(tr[:, 0], tr[:, 1], color="0.8", lw=0.6)
        for k, S_ in enumerate(lv):
            for seg in curves[S_]:
                ax2.plot(seg[:, 0], seg[:, 1], color=cmap(k / max(len(lv) - 1, 1)), lw=1.2)
            if S_ in (50, 350, 1000) and curves[S_]:
                seg = max(curves[S_], key=len)
                j = int(np.argmax(seg[:, 1]))
                ax2.annotate(f"{S_}", seg[j], fontsize=8, color=cmap(k / max(len(lv) - 1, 1)))
        ax2.plot(xc, DY.caustic(xc), "--", color=PALETTE[1], lw=1.2)
        ax2.set_xlim(-70, 70)
        ax2.set_ylim(-8, 36)
        ax2.set_xlabel("x (m)")
        ax2.set_title(r"$S_H$ = 50 … 1000 的波前")


# ======================================================================== §8.1D
@demo("8.1D", "半古典極限：ψ = e^{iS/ħ}、WKB 條件與 WKB 波函數", pages="pp. 700–701")
def semiclassical_wkb_limit(d, n=5, x_test=1.0):
    sc = DY.semiclassical_check()
    a = d.value("轉折點 a = √(2n+1)", math.sqrt(2 * n + 1))
    ratio = d.value("ħ|p'|/p²（x = x_test）", DY.wkb_ratio(n, x_test))
    xr = np.linspace(0, 0.97 * a, 60)
    curve = d.value("比值曲線 (x, ħ|p'|/p²)", np.stack([xr, [DY.wkb_ratio(n, x) for x in xr]], axis=1))
    pfun = lambda x: math.sqrt(2 * (n + 0.5) - x ** 2)
    h = 1e-5
    dp = (pfun(x_test + h) - pfun(x_test - h)) / (2 * h)
    BS = d.value("∮p dx（數值）", 2 * quad(lambda x: math.sqrt(max(a * a - x * x, 0.0)), -a, a, epsabs=1e-12)[0])
    xw = np.linspace(-0.8 * a, 0.8 * a, 161)
    pw = np.sqrt(a * a - xw ** 2)
    phase = (xw * pw + a * a * np.arcsin(xw / a)) / 2 + a * a * PI / 4                  # ∫_{−a}^{x} p dx'
    wkb = np.cos(phase - PI / 4) / np.sqrt(pw)
    ex = DY.ho_eigfun(n, xw)
    A = float(ex @ wkb / (wkb @ wkb))
    rel = d.value("WKB 對精確 ⟨x|n⟩ 的相對 L2 誤差（|x| ≤ 0.8a）", float(np.linalg.norm(ex - A * wkb) / np.linalg.norm(ex)))
    d.value("WKB 曲線 (x, ψ_WKB)", np.stack([xw, A * wkb], axis=1))
    d.say("(8.1.37)–(8.1.38)：ψ = ψ0e^{iS/ħ} 代入 Schrödinger 方程 ⇒ (iħ/2m)∇²S = ∂S/∂t + H(∂S/∂r, r)；ħ → 0 就是 HJ 方程 (8.1.17)（sympy 核對）。")
    d.say("(8.1.39)：半古典條件 ħ|dp/dx| ≪ p²（一個波長內動量變化很小）；諧振子 n = ", n, "：p = √(2n+1−x²)。")
    d.say("x = ", x_test, "：比值 ", f"{ratio:.4f}", "（滿足）；轉折點 x = √(2n+1) = ", f"{a:.4f}", " 處 p → 0、比值發散。")
    d.say("WKB 波函數 p^{−1/2}cos(∫p dx − π/4) 在轉折點內與精確 ⟨x|n⟩ 的相對誤差 ", f"{rel:.3f}", "；量子化 ∮p dx = 2π(n + ½)。")
    d.check_true("sympy：代入得 (8.1.38)、ħ → 0 得 HJ (8.1.17)", sc["ok"] and sc["hj_ok"])
    d.check("DY.wkb_ratio ＝ 數值差分 |dp/dx|/p²", ratio, abs(dp) / pfun(x_test) ** 2, tol=1e-8)
    d.check("Bohr–Sommerfeld：∮p dx ＝ πa² ＝ 2π(n + ½)", [BS, PI * a * a], [2 * PI * (n + 0.5)] * 2, tol=1e-7)
    d.check_true("WKB 與精確本徵函數在轉折點內差 < 5%", rel < 0.05)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.semilogy(curve[:, 0], curve[:, 1], color=PALETTE[0], label=r"$\hbar|p'|/p^2$")
        ax1.axvline(a, color=PALETTE[1], ls="--", label=f"轉折點 {a:.4f}")
        ax1.plot([x_test], [ratio], "o", color=PALETTE[2], label=f"x = {x_test:g}：{ratio:.4f}")
        ax1.set_xlabel("x")
        ax1.set_ylabel("比值")
        ax1.set_title(f"WKB 條件（n = {n}）")
        ax1.legend()
        xx = np.linspace(-a - 1.5, a + 1.5, 300)
        ax2.plot(xx, DY.ho_eigfun(n, xx), color="k", lw=1.5, label=r"精確 $\langle x|n\rangle$")
        ax2.plot(xw, A * wkb, "--", color=PALETTE[1], lw=1.5, label="WKB")
        for s in (-a, a):
            ax2.axvline(s, color="0.6", lw=0.8)
        ax2.set_xlabel("x")
        ax2.set_title(f"WKB 波函數對 n = {n}")
        ax2.legend()


# ======================================================================== §8.1E
@demo("8.1E", "Huygens 原理：小波的包絡與極值路徑", pages="pp. 701–703")
def huygens_wavelets(d, k=40.0, n_wavelets=12):
    hc = DY.huygens_card()
    th = d.value("偏離路徑經過的角度（度）", hc["theta"])
    d.value("最佳路徑 S_H", hc["optimal"])
    d.value("偏離路徑 S_H", hc["deviant"])
    cang = np.linspace(0, 2 * PI, 720, endpoint=False)
    P = 10 * np.exp(1j * cang)[:, None] + 10 * np.exp(1j * cang)[None, :]
    Rr, Aa = abs(P).ravel(), np.angle(P).ravel()
    bins = (np.floor((Aa + PI) / (2 * PI) * 360).astype(int)) % 360
    rmax = np.zeros(360)
    np.maximum.at(rmax, bins, Rr)
    tp = np.linspace(-PI, PI, 40001)[:-1]
    Lp = 10 + np.abs(20 - 10 * np.exp(1j * tp))
    d.value("中間點角度 θ' 與路徑長 L(θ')", np.stack([tp[::200], Lp[::200]], axis=1))
    I_num = complex(np.sum(np.exp(1j * k * Lp)) * (2 * PI / len(tp)))
    I_sp = math.sqrt(2 * PI / (k * 20)) * np.exp(1j * (20 * k + PI / 4)) + math.sqrt(2 * PI / (k * 20 / 3)) * np.exp(1j * (40 * k - PI / 4))
    d.value("∮e^{ikL(θ')}dθ'（數值, 駐相）", (I_num, complex(I_sp)))
    d.say("Fig. 8.1.7 的數字版：自由空間 S_H = p|r|（p = 1），以 r0 為源的波前 S_H = 10、20、30 是同心圓。")
    d.say("10 號波前上每點發出半徑 10 的小波，小波的包絡就是 20 號波前——波前是小波的包絡（又一次接觸轉換）。")
    d.say("最佳路徑 r0 → r20 長 20；經 10 號波前上偏 ", f"{th:.2f}", "° 的點的折線 10 + 20 = 30（cos θ = 1/4）。")
    d.say("Feynman：⟨r1|r0⟩ ≃ ∫e^{iS_H(r0:r') + iS_H(r':r1)} 對中間點積分，相位相消只留 S_H 取極值處（θ' = 0 極小、θ' = π 極大）的貢獻（駐相，L'' = 20、−20/3）。")
    d.say("書上筆誤（p. 703）：完備關係的指數 iS_H(r0:r') + S_H(r':r1) 應 i[S_H(r0:r') + S_H(r':r1)]。")
    d.check("cos θ = (10² + 20² − 20²)/(2·10·20) = ¼（餘弦定理）", th, math.degrees(math.acos(0.25)), tol=1e-12)
    d.check("小波的外包絡半徑（逐方向取極大）＝ 20", rmax, np.full(360, 20.0), tol=1e-9)
    d.check("路徑長：min L(θ') ＝ 20、經偏離點 ＝ 30（DY.huygens_card）", [Lp.min(), hc["optimal"], hc["deviant"]], [20.0, 20.0, 30.0], tol=1e-9)
    d.check_true("駐相近似 ≈ 數值路徑積分（相對差 < 1%）", abs(I_num - I_sp) / abs(I_sp) < 0.01)

    @d.plot(size=(10, 4.6))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ph = np.linspace(0, 2 * PI, 200)
        for rad, col in zip((10, 20, 30), (PALETTE[0], PALETTE[2], PALETTE[3])):
            ax1.plot(rad * np.cos(ph), rad * np.sin(ph), color=col, lw=1.5, label=f"$S_H$ = {rad}")
        for c in np.linspace(0, 2 * PI, n_wavelets, endpoint=False):
            ax1.plot(10 * math.cos(c) + 10 * np.cos(ph), 10 * math.sin(c) + 10 * np.sin(ph), color="0.75", lw=0.6)
        tr = math.radians(th)
        ax1.plot([0, 20], [0, 0], color="k", lw=2.2, label="最佳路徑 20")
        ax1.plot([0, 10 * math.cos(tr), 20], [0, 10 * math.sin(tr), 0], color=PALETTE[1], lw=1.8, label="偏離路徑 30")
        ax1.set_aspect("equal")
        ax1.set_xlim(-34, 34)
        ax1.set_ylim(-34, 34)
        ax1.set_title("小波與波前（Fig. 8.1.7）")
        ax1.legend(loc="lower left", fontsize=7)
        run = np.cumsum(np.exp(1j * k * Lp)) * (2 * PI / len(tp))
        sel = slice(None, None, 20)
        ax2.plot(np.degrees(tp[sel]), run.real[sel], color=PALETTE[0], lw=1.2, label=r"Re $\int_{-\pi}^{\theta'}e^{ikL}d\theta''$")
        ax2.plot(np.degrees(tp[sel]), abs(run[sel]), color=PALETTE[3], lw=1.2, label="|部分積分|")
        ax2.plot(np.degrees(tp[sel]), (Lp[sel] - 20) / 40 - 0.6, color=PALETTE[1], lw=1.5, label=r"路徑長 $(L-20)/40-0.6$")
        for a_ in (-180, 0, 180):
            ax2.axvline(a_, color="k", lw=0.6, ls=":")
        ax2.set_xlabel(r"中間點角度 $\theta'$（度）")
        ax2.set_title(f"部分積分只在極值點附近跳（k = {k:g}）")
        ax2.legend(loc="upper left", fontsize=7)


# ======================================================================== §8.2
@demo("8.2", "平移 D、推動 B 與 BCH：Q = e^{αa† − α*a}", pages="pp. 703–707")
def displacement_boost_bch(d, x0=SQ10, p0=0.0, N=90, x0_test=1.3, p0_test=-0.7):
    b = DY.bch_check(x0_test, p0_test, N)
    al = d.value("α = (x0 + ip0)/√2", DY.alpha_of(x0, p0))
    Q = DY.Q_op(x0, p0, N)
    col = d.value("⟨n|Q|0⟩（n = 0…20）", Q[:21, 0].copy())
    q00 = d.value("⟨0|Q|0⟩", complex(Q[0, 0]))
    a = DY.ladder(N)
    Hb = al * a.conj().T + np.conj(al) * a                         # 照印的指數（Hermite）
    w, V = np.linalg.eigh(Hb)
    book_col = (V * np.exp(w)[None, :]) @ V[0, :].conj()
    b00 = d.value("照印 ⟨0|e^{αa† + α*a}|0⟩", float(np.real(book_col[0])))
    xg = np.linspace(-6, 10, 161)
    psi = sum(Q[k, 0] * DY.ho_eigfun(k, xg) for k in range(60))
    want = np.exp(-1j * x0 * p0 / 2) * np.exp(1j * p0 * xg) * DY.ho_eigfun(0, xg - x0)
    d.value("x 空間 Q|0⟩", np.stack([xg, psi.real, psi.imag], axis=1))
    d.say("(8.2.8)–(8.2.11)：平移 D(x0) = e^{−ix0p}、推動 B(p0) = e^{ip0x}、Q = e^{i(p0x − x0p)} = e^{−ix0p0/2}BD = e^{ix0p0/2}DB（(8.2.12)–(8.2.14)）。")
    d.say("(8.2.9)：D 把波函數移成 χ(x − x0)（書上的 Taylor 展開應在 x 處）。")
    d.say("(8.2.15)：BCH ⇒ Q = e^{αa† − α*a} = e^{−|α|²/2}e^{αa†}e^{−α*a}，α = (x0 + ip0)/√2。")
    d.say("|α|² = ", f"{abs(al) ** 2:.4g}", "：⟨0|Q|0⟩ = e^{−|α|²/2} = ", f"{abs(q00):.4f}", "；書上筆誤 (8.2.15a)、(8.2.21) 印 +α*a，照印的 ⟨0|·|0⟩ = e^{+|α|²/2} = ", f"{b00:.4f}", "（不么正）。")
    d.check("⟨0|Q|0⟩ = e^{−|α|²/2}（90 維 expm）", abs(q00), math.exp(-abs(al) ** 2 / 2), tol=1e-9)
    d.check("照印的 e^{αa† + α*a} 給 e^{+|α|²/2}（譜分解）", b00, math.exp(abs(al) ** 2 / 2), tol=1e-7)
    d.check_true("(8.2.12)–(8.2.15) 四種分解相等（x0 = 1.3、p0 = −0.7）且照印的不么正（DY.bch_check）", b["ok"] and b["book_not_unitary"])
    d.check("Σ⟨n|Q|0⟩ψ_n(x) ＝ e^{−ix0p0/2}e^{ip0x}ψ0(x − x0)", psi, want, tol=1e-7)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(xg, DY.ho_eigfun(0, xg), color="0.5", lw=1.2, label=r"$\psi_0(x)$")
        ax1.plot(xg, psi.real, color=PALETTE[0], lw=2, label=r"Re $Q|0\rangle$")
        ax1.plot(xg, abs(want), "--", color=PALETTE[1], lw=1.2, label=r"$|\psi_0(x-x_0)|$")
        ax1.set_xlabel("x")
        ax1.set_title(f"平移 $x_0$ = {x0:.4f}")
        ax1.legend()
        nn = np.arange(21)
        ax2.semilogy(nn, np.maximum(abs(col), 1e-300), "o-", color=PALETTE[0], label="正確 Q|0⟩")
        ax2.semilogy(nn, abs(book_col[:21]), "s--", color=PALETTE[1], label="照印的指數")
        ax2.set_xlabel("n")
        ax2.set_ylabel(r"$|\langle n|\cdot|0\rangle|$")
        ax2.set_title("照印的指數不么正")
        ax2.legend()


@demo("8.2", "相干態的 Poisson 振幅（|α|² = 5）", pages="pp. 707–713")
def coherent_state_poisson(d, alpha2=5.0, nmax=10, N=90):
    al = math.sqrt(alpha2)
    c = d.value("c_n（n = 0…nmax）", np.real(DY.coherent_cn(al, nmax)))
    d.value("|c_n|²", c ** 2)
    v = DY.coherent_numeric(math.sqrt(2 * alpha2), 0.0, N)
    st = DY.coherent_stats(al)
    d.value("⟨n⟩", st["mean"])
    d.value("Δn", st["dn"])
    nop = DY.ladder(N).conj().T @ DY.ladder(N)
    mean_num = float(np.real(v.conj() @ nop @ v))
    var_num = float(np.real(v.conj() @ nop @ nop @ v)) - mean_num ** 2
    rows = d.value("Fig. 8.3.1 各列 c_n（|α|² = 0…5，n = 0…15）", np.array([np.real(DY.coherent_cn(math.sqrt(s), 15)) for s in range(6)]))
    d.say("(8.2.17)、(8.3.1b)：|α⟩ = e^{−|α|²/2}Σ αⁿ/√n! |n⟩ ＝ Q(x0, p0)|0⟩（x0 = √(2|α|²) = ", f"{math.sqrt(2 * alpha2):.4f}", "）。")
    d.say("|α|² = ", alpha2, "：c_0…c_", nmax, " = ", " ".join(f"{x:.4f}" for x in c), "。")
    d.say("(8.3.2)：Poisson 分布 ⟨n⟩ = |α|² = ", f"{st['mean']:.4f}", "、Δn = |α| = ", f"{st['dn']:.4f}", "；|α|² 為整數時 c_{|α|²−1} = c_{|α|²}。")
    d.say("Fig. 8.3.1：|α|² = 0…5 六列，峰隨 |α|² 右移、變寬；|α|² = 0 只剩 n = 0（真空）。")
    d.check("c_n 閉式 ＝ Q|0⟩ 的數值（90 維 expm）", c, np.real(v[:nmax + 1]), tol=1e-9)
    d.check("⟨n⟩ = |α|²、Δn = |α|：Poisson 公式與數值 ⟨a†a⟩", [st["mean"], st["dn"], mean_num, math.sqrt(var_num)], [alpha2, al, alpha2, al], tol=1e-8)
    if alpha2 == 5.0 and nmax >= 10:
        d.check("卡上 c_0…c_10（4 位）", np.round(c[:11], 4),
                [0.0821, 0.1835, 0.2902, 0.3747, 0.4189, 0.4189, 0.3824, 0.3232, 0.2555, 0.1904, 0.1347])

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        nn = np.arange(nmax + 1)
        ax1.bar(nn - 0.2, c, width=0.4, color=PALETTE[0], label=r"$c_n$")
        ax1.bar(nn + 0.2, c ** 2, width=0.4, color=PALETTE[4], label=r"$|c_n|^2$")
        ax1.axvline(alpha2, color=PALETTE[1], ls="--", lw=1, label=r"$\langle n\rangle=|\alpha|^2$")
        ax1.set_xlabel("n")
        ax1.set_title(f"|α|² = {alpha2:g} 的相干態")
        ax1.legend()
        n16 = np.arange(16)
        for s in range(6):
            ax2.bar(n16, rows[s] * 0.9, bottom=s, width=0.6, color=PALETTE[s % len(PALETTE)])
            ax2.text(15.6, s + 0.25, f"|α|² = {s}", fontsize=8, ha="right")
        ax2.set_xlabel("n")
        ax2.set_yticks([])
        ax2.set_title(r"Fig. 8.3.1：$c_n$ 隨 $|\alpha|^2$")


@demo("8.2", "相干波包的運動：x_t、p_t、ΔxΔp、E_c 與 E_q", pages="pp. 707–711")
def coherent_packet_motion(d, x0=SQ10, p0=0.0, t=PI / 2, n_snap=9):
    al = DY.alpha_of(x0, p0)
    mo = DY.packet_moments(t, x0, p0)
    xt = d.value("x_t", mo["x"])
    pt = d.value("p_t", mo["p"])
    xg = np.linspace(-8, 8, 401)
    chi = DY.packet_closed(xg, t, x0, p0)
    xs, psi_fft = DY.packet_split_operator(t, x0, p0)
    xx = np.linspace(-14, 14, 4096, endpoint=False)
    dx = xx[1] - xx[0]
    ps = DY.packet_closed(xx, t, x0, p0)
    rho = abs(ps) ** 2 * dx
    kk = 2 * PI * np.fft.fftfreq(len(xx), d=dx)
    pk = abs(np.fft.fft(ps)) ** 2
    pk /= pk.sum()
    Eq_num = 0.5 * (rho @ xx ** 2 + pk @ kk ** 2)
    en = DY.energies(al)
    d.value("E_c、E_q", (en["Ec"], en["Eq"]))
    unc = d.value("ΔxΔp", DY.packet_uncertainty(t, x0, p0))
    SH = d.value("S_H(t)（(8.2.31)）", DY.SH_ho(t, x0, p0))
    tsn = np.linspace(0, 2 * PI, n_snap)
    xp = np.linspace(-7, 7, 121)
    snaps = d.value("快照 Re χ（n_snap × 121，x ∈ [−7, 7]）", np.array([DY.packet_closed(xp, s, x0, p0).real for s in tsn]))
    d.value("快照 |χ|", np.array([abs(DY.packet_closed(xp, s, x0, p0)) for s in tsn]))
    d.value("相量 α_t = αe^{−it}", al * np.exp(-1j * tsn))
    d.say("(8.2.1)–(8.2.5)：H = ħω(a†a + ½)（書上 (8.2.1) 少 ω）；(8.2.20)：α_t = αe^{−iωt}（在 (Re α, Im α) 平面順時針）。")
    d.say("(8.2.22)：x_t = x0 cos t + p0 sin t、p_t = p0 cos t − x0 sin t；t = ", f"{t:.4f}", "：x_t = ", f"{xt:.4f}", "、p_t = ", f"{pt:.4f}", "。")
    d.say("(8.2.28)：χ = e^{ix_tp_t/2 − it/2}N0e^{−(x−x_t)²/2 + ip_t(x−x_t)}——Gauss 形狀不變，ΔxΔp = ½。")
    d.say("(8.2.25)–(8.2.26)：E_c = |α|² = ", f"{en['Ec']:.4f}", "、E_q = E_c + ½ = ", f"{en['Eq']:.4f}", "（書印 E_0 應 E_c；Fig. 8.2.2(b) 的 |a| = 5.0 應 |a|² = 5.0）。")
    d.say("(8.2.31)：S_H = ∫p_t dx_t = (x_tp_t − x0p0)/2 + E_ct = ", f"{SH:.4f}", "。")
    d.check("(8.2.28) 閉式 ＝ Σc_nψ_ne^{−i(n+½)t}（(8.3.1)）", chi, DY.packet_sum(xg, t, x0, p0), tol=1e-9)
    d.check("閉式 ＝ FFT 分裂算子數值演化", psi_fft, DY.packet_closed(xs, t, x0, p0), tol=1e-4)
    d.check("格點 ⟨x⟩、⟨p⟩（FFT）＝ x_t、p_t；⟨H⟩ ＝ E_q", [rho @ xx, pk @ kk, Eq_num], [xt, pt, en["Eq"]], tol=1e-6)
    d.check("ΔxΔp ＝ ½；S_H 閉式 ＝ ∫p dx 數值", [unc, SH], [0.5, DY.SH_ho_numeric(t, x0, p0)], tol=1e-6)

    @d.plot(size=(10, 4.6))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for k, s in enumerate(tsn):
            off = -2.2 * k
            env = abs(DY.packet_closed(xp, s, x0, p0))
            ax1.plot(xp, snaps[k] * 1.6 + off, color=PALETTE[0], lw=0.9)
            ax1.plot(xp, env * 1.6 + off, "--", color=PALETTE[1], lw=0.7)
        ax1.axvline(0, color="0.6", lw=0.7)
        ax1.set_yticks([])
        ax1.set_xlabel("x")
        ax1.set_title("一個週期的快照（實線 Re χ、虛線 |χ|）")
        ph = np.linspace(0, 2 * PI, 200)
        r_ = abs(al)
        ax2.plot(r_ * np.cos(ph), r_ * np.sin(ph), color="0.6", lw=1)
        at = al * np.exp(-1j * tsn[:-1])
        ax2.plot(at.real, at.imag, "o", color=PALETTE[0])
        for k, z in enumerate(at[:4]):
            ax2.annotate(f"t = {tsn[k]:.2f}", (z.real, z.imag), fontsize=7, xytext=(4, 4), textcoords="offset points")
        ax2.annotate("", xy=(0.0, -r_), xytext=(r_ * 0.75, -r_ * 0.66), arrowprops=dict(arrowstyle="->", color=PALETTE[1]))
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"Re $\alpha$")
        ax2.set_ylabel(r"Im $\alpha$")
        ax2.set_title(r"相量 $\alpha_t=\alpha e^{-it}$（順時針）")


# ======================================================================== §8.3（快照合成）與 §8.3A
@demo("8.3A", "十張快照合成本徵函數 ⟨x|5⟩（(8.3.3)–(8.3.9)）", pages="pp. 711–717")
def snapshot_eigenfunction_synthesis(d, x0=SQ10, m=5, N=10, N2=12):
    e1 = DY.snapshot_error(x0, m, N)
    e2 = DY.snapshot_error(x0, m, N2)
    eb = DY.snapshot_error(x0, m, N, sign=-1)
    d.value(f"L2 誤差（N = {N}）", e1["l2"])
    d.value(f"L2 誤差（N = {N2}）", e2["l2"])
    d.value("照印的 −ip_t 號的 L2 誤差", eb["l2"])
    al2 = x0 ** 2 / 2
    ratio_exact = math.sqrt(al2 ** N * math.factorial(m) / math.factorial(m + N))
    xg = np.linspace(-7, 7, 141)
    snaps = []
    for p in range(N):
        tp = 2 * PI * p / N
        snaps.append((DY.packet_closed(xg, tp, x0) * np.exp(1j * (m + 0.5) * tp)).real)
    d.value("相位快照 Re[χ(x, t_p)e^{i(m+½)t_p}]（N × 141）", np.array(snaps))
    sm = DY.snapshot_sum(xg, x0, m, N)
    c_m = float(np.real(DY.coherent_cn(DY.alpha_of(x0, 0.0), m)[m]))
    target = c_m * DY.ho_eigfun(m, xg)
    d.value("合成 (1/N)Σ（實部）", sm.real)
    d.value("c_m⟨x|m⟩", target)
    d.value("照印號的合成", DY.snapshot_sum(xg, x0, m, N, sign=-1).real)
    dl = 0.37
    gs = np.sum(np.exp(1j * np.arange(N) * dl))
    d.say("(8.3.1)：χ_α = Σc_n⟨x|n⟩e^{−i(n+½)t}；乘 e^{i(m+½)t_p} 後在 t_p = 2πp/N 取 N 張快照相加 (8.3.3)–(8.3.4)。")
    d.say("(8.3.6)：Σ_p e^{ipδ} = e^{i(N−1)δ/2}sin(Nδ/2)/sin(δ/2) 只在 n ≡ m (mod N) 不為零，殘餘 c_{m+N}⟨x|m+N⟩ + …。")
    d.say("|α|² = 5、m = 5、N = 10：L2 誤差 ", f"{e1['l2']:.4f}", " ＝ c15/c5 = ", f"{e1['ratio']:.4f}", "（(8.3.9)）；N = 12：", f"{e2['l2']:.4f}", "（書：小於 1%）。")
    d.say("書上筆誤：(8.3.3) 的 −ip_t(x − x_t) 應 +（照印合成的 L2 誤差 ", f"{eb['l2']:.4f}", "，完全不像本徵函數）；上限 t_{n−1} 應 t_{N−1}；(8.3.8) 指數少 i。")
    d.check("L2 誤差（格點積分）＝ (8.3.8) 的預測 √Σc²_{m+kN}/c_m", [e1["l2"], e2["l2"]], [e1["pred"], e2["pred"]], tol=1e-6)
    d.check("c_{m+N}/c_m = |α|^N √(m!/(m+N)!)", e1["ratio"], ratio_exact, tol=1e-12)
    d.check("幾何級數 (8.3.6)（δ = 0.37）", gs, np.exp(1j * (N - 1) * dl / 2) * math.sin(N * dl / 2) / math.sin(dl / 2), tol=1e-12)
    d.check_true("照印的號：誤差 > 1", eb["l2"] > 1.0)

    @d.plot(size=(10, 4.6))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for p, s in enumerate(snaps):
            ax1.plot(xg, s + -1.2 * p, color=PALETTE[0], lw=0.9)
        ax1.set_yticks([])
        ax1.set_xlabel("x")
        ax1.set_title(f"{N} 張相位快照（n = {m}）")
        ax2.plot(xg, sm.real, color=PALETTE[0], lw=2, label=f"{N} 張快照之和")
        ax2.plot(xg, target, "--", color="k", lw=1.2, label=r"$c_5\langle x|5\rangle$")
        ax2.plot(xg, DY.snapshot_sum(xg, x0, m, N, sign=-1).real, color=PALETTE[1], lw=0.8, alpha=0.7, label="照印的號")
        ax2.set_xlabel("x")
        ax2.set_title(f"誤差 {e1['l2']:.4f}（N = {N}）")
        ax2.legend(loc="lower left", fontsize=7)


@demo("8.3A", "諧振子的自相關與 FTAC：峰在 n + ½、高 |c_n|²", pages="pp. 717–718")
def autocorrelation_ftac_ho(d, alpha2=5.0, T=20 * PI, nts=8001):
    al = math.sqrt(alpha2)
    ts = np.linspace(0, T, nts)
    ac = DY.ac_ho(ts, al)
    acpi = d.value("|AC(π)|", float(abs(DY.ac_ho(PI, al))))
    ac2pi = d.value("|AC(2π)|", float(abs(DY.ac_ho(2 * PI, al))))
    En = np.arange(12) + 0.5
    F = DY.ftac(ts, ac, En)
    cn2 = abs(DY.coherent_cn(al, 11)) ** 2
    fun = lambda e: float(DY.ftac(ts, ac, [e])[0])
    peaks = d.value("FTAC 峰（位置, 高），n = 0…11", np.array([DY._refine_peak(fun, e, 0.015, 31) for e in En]))
    t4 = np.linspace(0, 4 * PI, 400)
    d.value("|AC(t)|，t ∈ [0, 4π]", abs(DY.ac_ho(t4, al)))
    Es = np.linspace(0, 12, 601)
    Fc = d.value("FTAC(E)，E ∈ [0, 12]", DY.ftac(ts[::4], ac[::4], Es))
    d.say("(8.3.14)：AC(t) = ⟨Ψ(0)|Ψ(t)⟩；相干態 AC = e^{−it/2}exp[|α|²(e^{−it} − 1)]，|AC| = e^{−|α|²(1 − cos t)}。")
    d.say("|α|² = ", alpha2, "：t = π 時 |AC| = e^{−2|α|²} = ", f"{acpi:.3e}", "（波包在對面），t = 2π 回到 1。")
    d.say("(8.3.15)：FTAC(E) = (1/2T)∫_{−T}^{T}e^{iEt}AC(t)dt；T = 2π 的整數倍時 FTAC(n + ½) 正好是 |c_n|²。")
    d.say("最高兩峰在 4.5、5.5，高 ", f"{cn2[4]:.4f}", "（|α|² = 5）；峰寬約 1/T。")
    d.check("|AC(π)| = e^{−2|α|²}、|AC(2π)| = 1", [acpi, ac2pi], [math.exp(-2 * alpha2), 1.0], tol=1e-12)
    d.check("AC 閉式 ＝ Σ|c_n|²e^{−i(n+½)t}", ac[::40], DY.ac_ho_sum(ts[::40], al), tol=1e-10)
    d.check("FTAC(n + ½)（梯形數值積分）＝ |c_n|²", F, cn2, tol=1e-9)
    d.check_true("主峰（n = 2…9）的位置在 n + ½ ± 0.01（鄰峰的尾巴使峰略偏）", float(np.max(abs(peaks[2:10, 0] - En[2:10]))) < 0.01)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(t4, abs(DY.ac_ho(t4, al)), color=PALETTE[0], label=r"$|\mathrm{AC}(t)|$")
        ax1.plot(t4, DY.ac_ho(t4, al).real, color=PALETTE[4], lw=0.7, label=r"Re AC")
        ax1.set_xlabel("t")
        ax1.set_title(f"自相關（|α|² = {alpha2:g}）")
        ax1.legend()
        ax2.plot(Es, Fc, color=PALETTE[0], lw=1, label="FTAC(E)")
        ax2.plot(En, cn2, "o", color=PALETTE[1], ms=4, label=r"$|c_n|^2$ 於 $n+\frac{1}{2}$")
        ax2.set_xlabel("E")
        ax2.set_title(f"FTAC（T = {T / PI:g}π）")
        ax2.legend()


@demo("8.3A", "半古典 AC 與 Maslov 指數：E_FT = E_SC − 2πα/τ", pages="pp. 718–719")
def maslov_index_ho(d, T=20 * PI):
    hm = DY.ho_maslov(T)
    eft = d.value("半古典 FTAC 峰 E_FT", hm["E_FT"])
    esc = d.value("FT 態的 E_SC = ⟨H⟩", hm["E_SC"])
    alpha_m = d.value("Maslov α = (E_SC − E_FT)τ/2π（τ = 2π）", hm["maslov"])
    al = math.sqrt(DY.COH_CARD["alpha2"])
    ts = np.linspace(0, T, 2001)
    ac_ex = DY.ac_ho(ts, al)
    Es = np.linspace(2, 9, 351)
    Fex = d.value("精確 FTAC（E ∈ [2, 9]）", DY.ftac(ts, ac_ex, Es))
    Fsc = d.value("半古典 FTAC（MU 波包 × e^{iS_p}）", DY.ftac(ts, ac_ex * np.exp(1j * ts / 2), Es))
    BS = d.value("∮p dx（E = 5.5）", 2 * quad(lambda x: math.sqrt(max(11.0 - x * x, 0.0)), -math.sqrt(11), math.sqrt(11), epsabs=1e-12)[0])
    d.say("(8.3.19)：∮p·dq = (n + α)2πħ；(8.3.21)：E_SCτ + S_p = (n + α)2πħ、E_FTτ + S_p = n2πħ ⇒ E_FT = E_SC − 2παħ/τ（(8.3.22)）。")
    d.say("MU 波包（(8.2.28) 的大括號）只帶古典作用量 S_p = ∫(pẋ − E_c)dt，少了零點相位 e^{−it/2}：AC_sc = AC·e^{it/2}。")
    d.say("|α|² = 5：半古典 FTAC 的峰 E_FT = ", f"{eft:.4f}", "（整數），FT 態的 E_SC = ", f"{esc:.4f}", " ⇒ α = ", f"{alpha_m:.4f}", "（諧振子 Maslov 指數 ½）。")
    d.say("書上筆誤：(8.3.20) 右邊印 (n)2πħ 應 (n + α)2πħ；(8.3.22) 的號印反（應 E_FT = E_SC − 2παħ/τ）。")
    d.check("E_FT ≈ 5、E_SC ＝ 5.5", [eft, esc], [5.0, 5.5], tol=2e-3)
    d.check("α = ½（τ = 2π）", alpha_m, 0.5, tol=2e-3)
    d.check_true("MU 波包重疊（格點數值）× e^{iS_p} ＝ 精確 AC × e^{it/2}", hm["ac_ratio_ok"])
    d.check("∮p dx（E = 5.5，數值）＝ (5 + ½)2π", BS, 2 * PI * 5.5, tol=1e-8)

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(Es, Fex, color=PALETTE[0], label=r"精確 AC：峰在 $n+\frac{1}{2}$")
        ax.plot(Es, Fsc, color=PALETTE[1], label="半古典 AC：峰在整數 n")
        ax.axvline(eft, color=PALETTE[1], ls=":", lw=1)
        ax.axvline(esc, color=PALETTE[0], ls=":", lw=1)
        ax.annotate(r"$E_{FT}=E_{SC}-2\pi\alpha/\tau$", (5.0, max(Fsc) * 1.02), fontsize=9)
        ax.set_xlabel("E")
        ax.set_ylabel("FTAC")
        ax.set_title("Maslov 指數 α = ½")
        ax.legend(loc="upper right")


@demo("8.3A", "J = 10 轉子波包：FTAC、骨架法 E_SC 與 EBK（Fig. 8.3.3）", pages="pp. 719–722")
def rotor_packet_quantization(d, T=40.0, nt=801, rtol=1e-9, K=8):
    ex = DY.rotor_exact()
    pair = d.value("K = 8 叢的精確能階", ex["pair"])
    d.value("初始波包 ⟨H⟩", ex["E_packet"])
    d.value("J² 約定的古典能量（書 E_classical）", ex["E_classical"])
    d.value("精確 AC 的 FTAC 峰（叢的加權中心）", ex["E_FT_exact"])
    loc = d.value("局域態係數 K' = 10, 8, 6, 4, 2, 0（(8.3.32) 更正）", DY.rotor_localized(K))
    sc = _rotor_sc_fast(T, nt, rtol)
    d.value("半古典 E_FT", sc["E_FT"])
    esc = d.value("骨架法 E_SC", sc["E_SC"])
    co = d.value("FT 態係數 ⟨K'|E_FT(8)⟩（(8.3.31)）", sc["coeffs"])
    ebk = d.value("EBK（|J| = J + ½）", DY.rotor_ebk(K))
    d.value("自旋相干態路徑 n(t)", sc["n_path"])
    lv, wt = np.array(ex["levels"]), np.array(ex["weights"])
    t42 = np.linspace(0, 4.2, 600)
    acx = (wt[None, :] * np.exp(-1j * np.outer(t42, lv))).sum(axis=1)
    d.value("|AC(t)| 精確，t ≤ 4.2", abs(acx))
    Es = np.linspace(46, 60, 561)
    Tex = 60.0
    with np.errstate(divide="ignore", invalid="ignore"):
        Fex = (wt[None, :] * np.sinc((Es[:, None] - lv[None, :]) * Tex / PI)).sum(axis=1)
    d.value("精確 FTAC（解析 sinc 和，T = 60）", Fex)
    Fsc = d.value("半古典 FTAC", DY.ftac(sc["ts"], sc["ac"], Es))
    tsx = np.linspace(0, Tex, 12001)
    acf = (wt[None, :] * np.exp(-1j * np.outer(tsx, lv))).sum(axis=1)
    Av = np.array([DY.ROTOR["A"], DY.ROTOR["B"], DY.ROTOR["C"]])
    b = math.radians(DY.ROTOR["beta0"])
    nvec = np.array([math.sin(b), 0, math.cos(b)])
    J = DY.ROTOR["J"]
    Ecs = J * (J - 0.5) * float(Av @ nvec ** 2) + J / 2 * Av.sum()
    d.say("Fig. 8.3.3：H = AJ_x² + BJ_y² + CJ_z²（J = 10、A, B, C = 0.2, 0.4, 0.6），初始波包 R(0, −30°, 0)|10 10⟩：⟨H⟩ = ", f"{ex['E_packet']:.4f}", "（書 E_classical = 50.000 是 J² 約定）。")
    d.say("精確 K = 8 叢：", f"{pair[0]:.4f}", "、", f"{pair[1]:.4f}", "（書 53.146、53.149）；精確 AC 的 FTAC 峰 ", f"{ex['E_FT_exact']:.3f}", "。")
    d.say("(8.3.25)–(8.3.30)：骨架法＝自旋相干態沿古典路徑走、帶相位 e^{iS}，S = ∫(J cos θ φ̇ − E)dt；T = ", T, "：E_FT = ", f"{sc['E_FT']:.3f}", "、E_SC = ", f"{esc:.3f}", "（書 (8.3.33) 53.134）。")
    d.say("(8.3.31)：⟨K'|E_FT(8)⟩ = ", " ".join(f"{x:.3f}" for x in co), "（書 0.118 0.929 −0.339 0.075 −0.012 0.001）；EBK ∮J_zdφ = 2πK：", f"{ebk:.3f}", "。")
    d.say("書上筆誤：(8.3.32) 局域態最後兩個 −0.062、0.018 應 ", f"{loc[4]:.3f}", "、", f"{loc[5]:.3f}", "（正好兩倍）；(8.3.25)–(8.3.30) 的 i/h 應 i/ħ；Fig. 8.3.3(b) 的橫軸不是能量。")
    d.check("K = 8 叢：DY.rotor_H 對角化 ＝ SC.rigid_levels", pair, ex["pair_sc"], tol=1e-9)
    d.check("初始波包 ⟨H⟩（矩陣）＝ 自旋相干態公式 J(J−½)ΣA_in_i² + (J/2)ΣA_i；半古典起點同值", [ex["E_packet"], sc["E_cs"]], [Ecs, Ecs], tol=1e-9)
    d.check("FTAC：梯形數值（DY.ftac）＝ 解析 sinc 和（E = 53.15）", float(DY.ftac(tsx, acf, [53.15])[0]),
            float((wt * np.sinc((53.15 - lv) * Tex / PI)).sum()), tol=1e-5)
    d.check_true("骨架法 E_SC ≈ 書 (8.3.33) 的 53.134（差 < 3e−3）", abs(esc - 53.134) < 3e-3)
    d.check("骨架法係數 ≈ 書 (8.3.31)（差 < 4e−3）", co, [0.118, 0.929, -0.339, 0.075, -0.012, 0.001], tol=4e-3)
    d.check("局域態（3 位）；書上的 −0.062、0.018 ＝ 更正值 × 2", np.round(loc + [2 * loc[4], 2 * loc[5]], 3),
            [0.129, 0.922, -0.347, 0.106, -0.031, 0.009, -0.062, 0.018])

    @d.plot(size=(13, 4))
    def _(fig):
        ax1, ax2, ax3 = fig.subplots(1, 3)
        ax1.plot(t42, abs(acx), color=PALETTE[0], label="精確")
        sel = sc["ts"] <= 4.2
        ax1.plot(sc["ts"][sel], abs(sc["ac"][sel]), "o", ms=2.5, color=PALETTE[1], label="骨架法")
        ax1.set_xlabel("t")
        ax1.set_ylabel(r"$|\mathrm{AC}(t)|$")
        ax1.set_title("自相關（三組拍）")
        ax1.legend()
        ax2.plot(Es, Fex, color=PALETTE[0], lw=1, label="精確（T = 60）")
        ax2.plot(Es, Fsc, color=PALETTE[1], lw=1, label=f"骨架法（T = {T:g}）")
        ax2.vlines(lv, 0, wt, color="0.5", lw=1, label="能階 × 權重")
        ax2.set_xlim(46, 60)
        ax2.set_xlabel("E")
        ax2.set_title("FTAC（能量軸）")
        ax2.legend(fontsize=7)
        kk = np.arange(6)
        ax3.bar(kk - 0.27, loc, width=0.27, color=PALETTE[0], label="局域態")
        ax3.bar(kk, co, width=0.27, color=PALETTE[1], label="FT 態（骨架法）")
        ax3.bar(kk + 0.27, [0.118, 0.929, -0.339, 0.075, -0.012, 0.001], width=0.27, color=PALETTE[2], label="書 (8.3.31)")
        ax3.set_xticks(kk, ["10", "8", "6", "4", "2", "0"])
        ax3.set_xlabel("K'")
        ax3.set_title("K = 8 的係數")
        ax3.legend(fontsize=7)


# ======================================================================== §8.4A
@demo("8.4A", "A·p 與 E·r：最小耦合、規範推動與「沒有平移的推動」", pages="pp. 722–730")
def minimal_coupling_gauge(d, E0=1e6, omega=1e16, q=1.6e-19, mu=9.1e-31, w_over_wnb=0.5):
    okH = DY.hamiltonian_check()
    gc = DY.gauge_check()
    R = d.value("平移振幅 qE0/μω²（m）", DY.boost_shift(E0, omega, q, mu))
    d.value("照印 q = 1.6e19 C 的平移（m）", DY.boost_shift(E0, omega, 1.6e19, mu))
    vA = d.value("推動速度振幅 qA0/μ = qE0/μω（m/s）", q * E0 / (mu * omega))
    sol = solve_ivp(lambda s, y: [y[1], math.cos(s)], (0, 4 * PI), [-1.0, 0.0], t_eval=np.linspace(0, 4 * PI, 401), rtol=1e-11, atol=1e-12)
    amp_num = R * float(np.max(abs(sol.y[0])))
    ratio = d.value("|A·p 矩陣元|/|E·r 矩陣元| = ω_NB/ω", DY.ap_er_ratio(1.0, w_over_wnb))
    xo, po = DY.xp_ops(12)
    d.say("(8.4.1)–(8.4.5)：Lorentz 力 ⇒ L = (μ/2)v² − qΦ + qv·A ⇒ p = μv + qA ⇒ H = (p − qA)²/2μ + qΦ（sympy 核對；(8.4.5a) 的 ∂l/∂v 應 ∂L/∂v）。")
    d.say("(8.4.12)–(8.4.15)：推動 B = e^{iqA·r/ħ} 把 ψ^α 換成 ψ^β，時間導數多出 −q(∂A/∂t)·r = qE·r ⇒ H^β = p²/2μ + V − qE·r。")
    d.say("書上筆誤：(8.4.14) 的指數 e^{∓iA·r/ħ} 少 q（少了就不成立）；(8.4.18a) 首項前的 m 應 −。")
    d.say("(8.4.22)：兩圖像的古典平移 R = qE0/μω²：E0 = 10⁶ V/m、ω = 10¹⁶ ⇒ ", f"{R:.3e}", " m，比核半徑還小——「沒有平移的推動」（書 p. 730 印 q = 1.6×10¹⁹ C）。")
    d.say("(8.4.18)、(8.4.50)：天真的 A·p 與 E·r 矩陣元大小比 = ω_NB/ω（ω = ω_NB/2 → ", f"{ratio:.1f}", "），只在共振時相等。")
    d.check_true("sympy：H = v·p − L ＝ (p − qA)²/2μ + qΦ ＝ (8.4.5c) 展開", okH)
    d.check_true("sympy：ψ^α = e^{iqA·r/ħ}ψ^β 把 (8.4.15) 變成 (8.4.9)；書上少 q 的版本不成立", gc["ok"] and gc["book_fails"])
    d.check("μẍ = qE0 cos ωt 的數值解振幅 ＝ qE0/μω²", amp_num, R, tol=1e-8)
    d.check("比值 ＝ (|p_10|/|x_10|)/ω（諧振子矩陣元 p_NB = iμω_NBx_NB）", ratio, abs(po[1, 0]) / abs(xo[1, 0]) / w_over_wnb, tol=1e-12)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        wt = np.linspace(0, 4 * PI, 300)
        ax1.plot(wt / PI, R * np.cos(wt) * 1e15, color=PALETTE[0], label=r"$R(t)=\frac{qE_0}{\mu\omega^2}\cos\omega t$")
        ax1.plot(sol.t / PI, -R * sol.y[0] * 1e15, "--", color=PALETTE[1], lw=1, label="數值 μẍ = qE")
        ax1.set_xlabel(r"$\omega t/\pi$")
        ax1.set_ylabel("平移（fm）")
        ax1.set_title("E·r 圖像相對 A·p 圖像的平移")
        ax1.legend(fontsize=7)
        ax2.plot(wt / PI, vA * np.sin(wt) / 1e3, color=PALETTE[2], label=r"$v=qA/\mu$")
        ax2.plot(wt / PI, np.cos(wt) * vA / 1e3, color=PALETTE[3], lw=0.8, label=r"$qE/\mu\omega$（同尺度）")
        ax2.set_xlabel(r"$\omega t/\pi$")
        ax2.set_ylabel("km/s")
        ax2.set_title("推動速度與電場（Fig. 8.4.1）")
        ax2.legend(fontsize=7)


# ======================================================================== §8.4B
@demo("8.4B", "譜函數 |S(Δ,τ)|² 與一階微擾、黃金律", pages="pp. 730–735")
def spectral_function_perturbation(d, tau=4.0, taus=(2.0, 4.0, 8.0)):
    sc = DY.spectral_card(tau)
    for k_ in ("peak", "zero", "area", "side_D", "side_h", "book_side_D", "book_side_h"):
        d.value(k_, sc[k_])
    fo = DY.first_order_check()
    gr = d.value("黃金律 P(t)/(2π|V|²ρt)", DY.golden_rule_check())
    ts = np.linspace(0, 30, 301)
    cN, pert = _weak_drive(ts)
    d.value("弱驅動：t、|c_N|² 數值、|(8.4.37)|²", np.stack([ts, abs(cN) ** 2, abs(pert) ** 2], axis=1))
    u1 = brentq(lambda u: math.tan(u) - u, PI + 0.1, 1.5 * PI - 1e-6)
    Dg = np.linspace(-6, 6, 241)
    d.value("|S|² 曲線（Δ ∈ [−6, 6]）", {tt: DY.S2(Dg, tt) for tt in taus})
    d.say("(8.4.29)–(8.4.36)：iħċ_N = Σc_MV_NM ⇒ 一階振幅 c_N^{(1)} = δ_NB + (iqr_NBE0/2ħ)[e^{iφ}S(Δ⁻,t) + e^{−iφ}S(Δ⁺,t)]（(8.4.37) 書上少 i）。")
    d.say("(8.4.38)：S(Δ,τ) = ∫₀^τ e^{iΔt}dt = (2/Δ)e^{iτΔ/2}sin(τΔ/2)；|S|² 峰 τ²、零點 ±2π/τ、面積 2πτ（(8.4.39)–(8.4.42)）。")
    d.say("τ = ", tau, "（本系列）：峰 ", f"{sc['peak']:.4f}", "、零點 ±", f"{sc['zero']:.4f}", "、面積 ", f"{sc['area']:.4f}", "；第一旁帶 Δ = ", f"{sc['side_D']:.4f}", "、高 ", f"{sc['side_h']:.4f}", "τ²（書的近似 3π/τ = ", f"{sc['book_side_D']:.4f}", "、", f"{sc['book_side_h']:.4f}", "τ²）。")
    d.say("面積隨 τ 線性成長 ⇒ 準連續帶的躍遷率是常數（黃金律 P/t = 2π|V|²ρ）；ħΔ·τ = h 是能量–時間測不準。")
    d.say("p. 735 古典振子 |x|² 的係數 |4(q/μ)E0|² 應 4|(q/μ)E0|²（|e^{−ia} − e^{−ib}|² = 4sin²((a−b)/2)）。")
    d.check("面積（數值積分）＝ 2πτ；零點 ＝ 2π/τ；峰 ＝ τ²", [sc["area"], sc["zero"], sc["peak"]], [2 * PI * tau, 2 * PI / tau, tau ** 2], tol=1e-4)
    d.check("第一旁帶：tan u = u 的根 u = 4.4934 ⇒ Δ = 2u/τ", sc["side_D"], 2 * u1 / tau, tol=1e-9)
    d.check_true("S 閉式 ＝ quad；弱驅動數值解 ＝ 含 i 的 (8.4.37)；(e^{iΔt} − 1)/Δ = iS（DY.first_order_check）", sc["closed_vs_quad"] and fo["ok"] and fo["iS"])
    d.check("弱驅動：|c_N(t) − c_N^{(1)}(t)| / max|c_N^{(1)}| ＝ 0（< 5e−3）", float(np.max(abs(cN - pert)) / np.max(abs(pert))), 0.0, tol=5e-3)
    d.check("黃金律比值 ＝ 1", gr, 1.0, tol=2e-3)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        for k_, tt in enumerate(taus):
            ax1.plot(Dg, DY.S2(Dg, tt), color=PALETTE[k_], label=f"τ = {tt:g}")
        ax1.axvline(sc["side_D"], color="0.6", ls=":", lw=1)
        ax1.set_xlabel(r"$\Delta$")
        ax1.set_ylabel(r"$|S(\Delta,\tau)|^2$")
        ax1.set_title("譜函數（Fig. 8.4.2）")
        ax1.legend()
        ax2.plot(ts, abs(cN) ** 2 * 1e6, color=PALETTE[0], lw=2, label="數值解")
        ax2.plot(ts, abs(pert) ** 2 * 1e6, "--", color=PALETTE[1], label="(8.4.37)")
        ax2.set_xlabel("t")
        ax2.set_ylabel(r"$|c_N|^2\times10^6$")
        ax2.set_title(r"弱驅動（$\omega_{NB}=1$、$\omega=0.9$）")
        ax2.legend()


@demo("8.4B", "振子強度與 TRK 求和規則（諧振子、氫 1s）", pages="pp. 735–738")
def oscillator_strengths_trk(d, nbox=2000, Rmax=80.0, nshow=9):
    ho = d.value("諧振子 f_{n0}（n = 1…7）", DY.ho_strengths())
    hs = DY.h_strengths()
    for k_ in ("f2", "f3", "f4", "bound", "cont", "total"):
        d.value(f"氫 {k_}", hs[k_])
    fn = d.value(f"氫 f_n（n = 2…{nshow}）", np.array([DY.h_fn(n) for n in range(2, nshow + 1)]))
    hb = DY.h_box_strengths(Rmax, nbox)
    d.value("盒中對角化 f2、f3、總和", (hb["f2"], hb["f3"], hb["total"]))
    En = np.array([-0.5 / n ** 2 + 0.5 for n in range(2, 21)])
    dens_b = np.array([DY.h_fn(n) * n ** 3 for n in range(2, 21)])
    Ec = np.linspace(0.5 + 1e-4, 3.0, 120)
    dens_c = _h_continuum_dfdE(Ec - 0.5)
    d.value("束縛態的 df/dE = f_n n³（以 1s 為零點的能量）", np.stack([En, dens_b], axis=1))
    d.value("連續譜 df/dE", np.stack([Ec, dens_c], axis=1))
    d.say("(8.4.47b)：f_FB = 2ω_FB|x_FB|²μ/ħ；(8.4.48) 諧振子 f_{n0} = δ_{n1}（只有一條線）。")
    d.say("(8.4.49)–(8.4.50)：p_NB = iμω_NBx_NB ⇒ TRK 求和規則 Σ_F f_FB = 1（書 p. 738 第一行 μħ 應 μ/ħ）。")
    d.say("氫 1s → np：f_n = 2⁸n⁵(n−1)^{2n−4}/3(n+1)^{2n+4}：f2 = ", f"{hs['f2']:.4f}", "、f3 = ", f"{hs['f3']:.4f}", "、f4 = ", f"{hs['f4']:.4f}", "。")
    d.say("束縛態和 ", f"{hs['bound']:.4f}", " ＋ 連續譜 ", f"{hs['cont']:.4f}", " ＝ ", f"{hs['total']:.4f}", "；束縛態的密度 f_n n³ 在電離限與連續譜 df/dE 相接。")
    d.say("盒中（R = ", Rmax, "、", nbox, " 格點）徑向方程數值對角化獨立給 f2、f3 與總和（格點加密可到 2e−4）。")
    d.check("諧振子 f_{n0} = δ_{n1}（截斷矩陣 x_{n0}）", ho, [1.0] + [0.0] * 6, tol=1e-12)
    d.check("氫：閉式＋連續譜積分總和 ＝ 1（TRK）", hs["total"], 1.0, tol=1e-4)
    d.check("盒中數值對角化 ＝ 閉式 f2、f3、總和 1", [hb["f2"], hb["f3"], hb["total"]], [hs["f2"], hs["f3"], 1.0], tol=1e-3)
    d.check("束縛密度 f_n n³ → 連續譜在閾值的 (2⁸/3)e^{−4}", [float(dens_b[-1]), float(_h_continuum_dfdE(1e-6))], [2 ** 8 / 3 * math.exp(-4)] * 2, tol=5e-3)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        nn = np.arange(2, nshow + 1)
        ax1.bar(nn, fn, color=PALETTE[0], label=r"$f_{1s\to np}$")
        ax1.bar([nshow + 1.5], [hs["cont"]], width=1.0, color=PALETTE[4], label="連續譜")
        ax1.bar([nshow + 3], [hs["total"]], width=1.0, color=PALETTE[2], label="總和 = 1")
        ax1.set_xticks(list(nn) + [nshow + 1.5, nshow + 3], [str(n) for n in nn] + ["連續", "和"])
        ax1.set_xlabel("n")
        ax1.set_title("氫 1s 的振子強度（TRK）")
        ax1.legend()
        ax2.plot(En, dens_b, "o", color=PALETTE[0], ms=4, label=r"束縛 $f_n n^3$")
        ax2.plot(Ec, dens_c, color=PALETTE[4], label="連續 df/dE")
        ax2.axvline(0.5, color="0.6", ls=":", lw=1)
        ax2.set_xlabel("激發能（hartree）")
        ax2.set_ylabel("df/dE")
        ax2.set_title("振子強度密度在電離限相接")
        ax2.legend()


# ======================================================================== §8.5A
@demo("8.5A", "實驗室座標的兩能階：旋轉波 (8.5.5) 與實餘弦 (8.5.4a)", pages="pp. 739–740")
def two_level_lab_frame(d, eps=1.0, r=0.2, Om=1.0, tmax=40.0, nt=401):
    ts = np.linspace(0, tmax, nt)
    pr = DY.evolve_lab(ts, r, Om, eps, rwa=True)
    pf = DY.evolve_lab(ts, r, Om, eps, rwa=False)
    P_rwa = d.value("|ψ2|²（旋轉波）", abs(pr[:, 1]) ** 2)
    P_full = d.value("|ψ2|²（實餘弦）", abs(pf[:, 1]) ** 2)
    d.value("t", ts)
    diff = d.value("max|兩者差|", float(np.max(abs(P_rwa - P_full))))
    t1 = 2.7
    w_rwa = SC.h_to_omega(DY.h_lab(t1, r, Om, eps))["omega_vec"]
    w_full = SC.h_to_omega(DY.h_lab(t1, r, Om, eps, rwa=False))["omega_vec"]
    d.say("(8.5.1)–(8.5.3)：NH₃ 的兩個基底（N 在上／下）＋ 電場：H 是 2×2，偶極矩陣元 p 把兩態接起來。")
    d.say("(8.5.4a)：−pE/ħ = r cos Ωt ⇒ H = [[ε/2, r cos Ωt], [r cos Ωt, −ε/2]]；實餘弦 = 兩個反向旋轉的分量。")
    d.say("(8.5.5)：只留跟著轉的那一個（旋轉波近似）H = [[ε/2, (r/2)e^{−iΩt}], [(r/2)e^{iΩt}, −ε/2]]；共振 Ω = ε 時 |ψ2|² = sin²(rt/2)。")
    d.say("ε = ", eps, "、r = ", r, "、Ω = ", Om, "：兩種 Hamilton 量的布居最多差 ", f"{diff:.4f}", "（反向旋轉項的小抖動，見 §8.5D）。")
    d.check("旋轉波的數值解 ＝ Rabi 公式 (8.5.17)", P_rwa, DY.rabi(eps - Om, r, ts), tol=1e-7)
    d.check("兩種演化都保範數", [float(np.max(abs(np.sum(abs(pr) ** 2, 1) - 1))), float(np.max(abs(np.sum(abs(pf) ** 2, 1) - 1)))], [0.0, 0.0], tol=1e-8)
    d.check("曲柄 (8.5.6)：SC.h_to_omega ＝ (r cos Ωt, r sin Ωt, ε)；實餘弦 ＝ (2r cos Ωt, 0, ε)",
            [w_rwa, w_full], [DY.crank(t1, r, Om, eps), [2 * r * math.cos(Om * t1), 0.0, eps]], tol=1e-12)
    d.check_true("反向旋轉項只造成小修正（< 0.1）", diff < 0.1)

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(ts, P_full, color=PALETTE[1], lw=1, label="實餘弦 (8.5.4a)")
        ax.plot(ts, P_rwa, color=PALETTE[0], lw=2, alpha=0.7, label="旋轉波 (8.5.5)")
        ax.plot(ts[::10], DY.rabi(eps - Om, r, ts[::10]), "o", ms=3, color="k", label="Rabi 公式")
        ax.set_xlabel("t")
        ax.set_ylabel(r"$|\psi_2|^2$")
        ax.set_title(f"共振驅動（ε = {eps:g}、r = {r:g}、Ω = {Om:g}）")
        ax.legend()


# ======================================================================== §8.5B
@demo("8.5B", "曲柄向量與自旋向量：dS/dt = ω × S", pages="pp. 740–743")
def crank_spin_precession(d, eps=1.0, r=0.3, Om=0.9, tmax=40.0, nt=401):
    ts = np.linspace(0, tmax, nt)
    S = d.value("S(t)（dS/dt = ω × S 數值）", DY.spin_precession(ts, r, Om, eps, S0=(0, 0, 0.5)))
    psi = DY.evolve_lab(ts, r, Om, eps, psi0=(1, 0))
    Sp = _spin(psi)
    crk = d.value("曲柄 ω(t)", np.array([DY.crank(t, r, Om, eps) for t in ts]))
    d.value("t", ts)
    d.say("(8.5.6)：H = ½ω·σ（加常數），曲柄 ω = (2Re H21, 2Im H21, H11 − H22) = (r cos Ωt, r sin Ωt, ε)：尖端以 Ω 繞一個倒立圓錐。")
    d.say("(8.5.7)–(8.5.9)：自旋向量 S = ⟨σ⟩/2 = (Re ψ1*ψ2, Im ψ1*ψ2, (|ψ1|² − |ψ2|²)/2)，Schrödinger 方程 ⇔ dS/dt = ω × S。")
    d.say("ε = ", eps, "、r = ", r, "、Ω = ", Om, "（本系列示意值）：S 從北極出發，繞著轉動的曲柄進動、畫出花瓣形的軌跡。")
    d.say("|S| = ½ 守恆：純態永遠在 Bloch 球面上。")
    d.check("dS/dt = ω × S 的數值解 ＝ Schrödinger 方程的 ⟨σ⟩/2", S, Sp, tol=1e-7)
    d.check("|S| = ½ 守恆", np.linalg.norm(S, axis=1), np.full(nt, 0.5), tol=1e-8)
    d.check("曲柄：SC.h_to_omega(H(t)) ＝ (r cos Ωt, r sin Ωt, ε)", SC.h_to_omega(DY.h_lab(5.0, r, Om, eps))["omega_vec"], DY.crank(5.0, r, Om, eps), tol=1e-12)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ph = np.linspace(0, 2 * PI, 200)
        ax1.plot(0.5 * np.cos(ph), 0.5 * np.sin(ph), color="0.7", lw=1)
        ax1.plot(S[:, 0], S[:, 1], color=PALETTE[0], lw=1, label=r"$\mathbf{S}$ 的投影")
        wn = crk / np.linalg.norm(crk, axis=1)[:, None] * 0.5
        ax1.plot(wn[:, 0], wn[:, 1], color=PALETTE[1], lw=1.5, label=r"曲柄方向 $\hat\omega/2$")
        ax1.set_aspect("equal")
        ax1.set_xlabel(r"$S_x$")
        ax1.set_ylabel(r"$S_y$")
        ax1.set_title("俯視（xy 平面）")
        ax1.legend(fontsize=7, loc="lower right")
        for k_, lab in enumerate(("x", "y", "z")):
            ax2.plot(ts, S[:, k_], color=PALETTE[k_], label=f"$S_{lab}$")
        ax2.set_xlabel("t")
        ax2.set_title("自旋向量的分量")
        ax2.legend()


# ======================================================================== §8.5C
@demo("8.5C", "轉動座標的靜止曲柄 (r, 0, Δ) 與 Fig. 8.5.1 三格", pages="pp. 743–745")
def rotating_frame_crank(d, eps=1.0, r=0.2, Om=0.9, t=7.3, deltas=(1.0, 0.2, 0.0)):
    rc = DY.rotating_check(r, Om, eps, t)
    cases = []
    conserved, pmax_err = 0.0, 0.0
    for Dl in deltas:
        om = math.hypot(Dl, r)
        ts = np.linspace(0, 2 * PI / om, 801)
        Om_k = eps - Dl
        S = DY.spin_precession(ts, r, Om_k, eps, S0=(0, 0, 0.5))
        c, s = np.cos(Om_k * ts), np.sin(Om_k * ts)
        SR = np.stack([S[:, 0] * c + S[:, 1] * s, -S[:, 0] * s + S[:, 1] * c, S[:, 2]], axis=1)
        wR = np.array([r, 0.0, Dl]) / om
        proj = SR @ wR
        conserved = max(conserved, float(np.max(abs(proj - proj[0]))))
        P2 = 0.5 - SR[:, 2]
        pmax_err = max(pmax_err, abs(float(P2.max()) - r ** 2 / om ** 2))
        cases.append(dict(Delta=Dl, omega=om, cone_deg=math.degrees(math.atan2(r, Dl)), Pmax=r ** 2 / om ** 2, ts=ts, SR=SR))
    d.value("各格：Δ、ω = √(Δ²+r²)、曲柄與 z 軸夾角（度）、最大躍遷", [(c_["Delta"], c_["omega"], c_["cone_deg"], c_["Pmax"]) for c_ in cases])
    d.value("各格轉動座標的 S^R(t)", [c_["SR"] for c_ in cases])
    d.say("(8.5.10)：|ψ^R⟩ = R†(0, 0, Ωt)|ψ⟩ = e^{iΩtJ_z}|ψ⟩（書上印 R†(0.0.−Ωt)）；(8.5.11)–(8.5.12)：轉動座標的 H 不含時。")
    d.say("(8.5.13)–(8.5.14)：減去 Ω J_z 後曲柄停在 ω^R = (r, 0, Δ)，Δ = ε − Ω；S^R 繞它以 ω = √(Δ² + r²) 進動。")
    d.say("Fig. 8.5.1：Δ ≫ r 曲柄近 z 軸、圓錐小而快；Δ ~ r 圓錐變大；Δ = 0 曲柄躺在 x 軸、S 翻到南極（最大躍遷 r²/ω² = 1）。")
    d.say("Δ = ", ", ".join(f"{c_['Delta']:g}" for c_ in cases), "：最大躍遷 ", ", ".join(f"{c_['Pmax']:.4f}" for c_ in cases), "；Fig. 8.5.1 圖說的 Δ = Ω − ε 應 ε − Ω。")
    d.check_true("轉動座標 H 常數、曲柄 (r, 0, Δ)、(8.5.15a) ＝ 數值（DY.rotating_check）", rc["ok"])
    d.check("轉到 Ω 座標後 S^R·ω̂^R 守恆（繞固定軸進動）", conserved, 0.0, tol=1e-7)
    d.check("一個進動週期內的最大躍遷 ＝ r²/(Δ² + r²)", pmax_err, 0.0, tol=1e-5)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ph = np.linspace(0, 2 * PI, 200)
        ax1.plot(0.5 * np.cos(ph), 0.5 * np.sin(ph), color="0.75", lw=1)
        for k_, c_ in enumerate(cases):
            wv = np.array([r, c_["Delta"]]) / c_["omega"] * 0.5
            ax1.annotate("", xy=(wv[0], wv[1]), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=PALETTE[k_], lw=2))
            ax1.plot(c_["SR"][:, 0], c_["SR"][:, 2], color=PALETTE[k_], lw=1.2, label=f"Δ = {c_['Delta']:g}")
        ax1.set_aspect("equal")
        ax1.set_xlabel(r"$S^R_x$")
        ax1.set_ylabel(r"$S^R_z$")
        ax1.set_title("轉動座標：曲柄與 S 的軌跡（xz 投影）")
        ax1.legend(fontsize=7)
        for k_, c_ in enumerate(cases):
            ax2.plot(c_["ts"], 0.5 - c_["SR"][:, 2], color=PALETTE[k_], label=f"Δ = {c_['Delta']:g}")
        ax2.set_xlabel("t")
        ax2.set_ylabel(r"$|\psi_2|^2=\frac{1}{2}-S_z$")
        ax2.set_title("一個進動週期")
        ax2.legend(fontsize=7)


@demo("8.5C", "Rabi 振盪與功率展寬（ε = 1、r = 0.2）", pages="pp. 745–748")
def rabi_power_broadening(d, eps=1.0, r=0.2, t_list=(10.0, 20.0, 40.0)):
    rc = DY.rabi_card() if (eps, r) == (DY.TL_CARD["eps"], DY.TL_CARD["r"]) else None
    t_pi = d.value("π 脈衝時間 π/r", PI / r)
    t_half = d.value("Δ = r 的最大時間 π/√2r", PI / math.hypot(r, r))
    d.value("Δ = r 的最大躍遷", float(DY.rabi(r, r, t_half)))
    fwhm = d.value("包絡 FWHM（數值求根）", 2 * brentq(lambda D_: r ** 2 / (D_ ** 2 + r ** 2) - 0.5, 0.0, 10 * r))
    ts = np.linspace(0, 30, 61)
    Dg = np.linspace(-1.2, 1.2, 241)
    d.value("P(Δ) 於各 t（Δ ∈ [−1.2, 1.2]）", {tt: DY.rabi(Dg, r, tt) for tt in t_list})
    rs, Dl_, tt_ = 0.002, 0.5, 10.0
    rab = float(DY.rabi(Dl_, rs, tt_))
    pert = rs ** 2 / 4 * float(DY.S2(Dl_, tt_))
    d.say("(8.5.15a)：轉動座標的解 ⇒ Rabi 公式 |c2|² = r²/(Δ² + r²) · sin²(√(Δ² + r²)t/2)（(8.5.17)）。")
    d.say("Δ = 0：t = π/r = ", f"{t_pi:.4f}", " 時完全反轉；Δ = r：最大 ½（t = π/√2r = ", f"{t_half:.4f}", "）。")
    d.say("(8.5.18)：包絡 P(Δ) = r²/(Δ² + r²) 的半高在 Δ = ±r ⇒ 功率展寬 FWHM = 2r = ", f"{fwhm:.4f}", "（正比於場振幅）。")
    d.say("大失諧或弱場時 Rabi 公式回到一階微擾 (r²/4)|S(Δ,t)|²（Fig. 8.4.2）；共振時一階會超過 1，Rabi 以 1 為界（Bloch 球是圓的）。")
    d.check("Rabi 公式 ＝ 數值解（Δ = r）", DY.rabi(r, r, ts), DY.rabi_numeric(r, r, ts, eps), tol=1e-7)
    d.check("π 脈衝 → 1、Δ = r 最大 → ½、FWHM ＝ 2r", [float(DY.rabi(0.0, r, t_pi)), float(DY.rabi(r, r, t_half)), fwhm], [1.0, 0.5, 2 * r], tol=1e-9)
    d.check("弱場（r = 0.002、Δ = 0.5、t = 10）：Rabi ≈ (r²/4)|S|²（相對差 < 1e−3）", rab, pert, tol=1e-3)
    if rc is not None:
        d.check("卡上 t_π、t_½、FWHM", [round(rc["t_pi"], 4), round(rc["t_half"], 4), rc["fwhm"]], [15.708, 11.1072, 0.4])

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        tt = np.linspace(0, 40, 400)
        for k_, (Dv, lab) in enumerate(((0.0, "Δ = 0"), (r, "Δ = r"), (2 * r, "Δ = 2r"))):
            ax1.plot(tt, DY.rabi(Dv, r, tt), color=PALETTE[k_], label=lab)
        ax1.axvline(t_pi, color="0.6", ls=":", lw=1)
        ax1.set_xlabel("t")
        ax1.set_ylabel(r"$|c_2|^2$")
        ax1.set_title("Rabi 振盪")
        ax1.legend(fontsize=7)
        for k_, tv in enumerate(t_list):
            ax2.plot(Dg, DY.rabi(Dg, r, tv), color=PALETTE[k_], lw=1.2, label=f"t = {tv:g}")
            ax2.plot(Dg, np.minimum(r ** 2 / 4 * DY.S2(Dg, tv), 1.3), ":", color=PALETTE[k_], lw=1)
        ax2.plot(Dg, r ** 2 / (Dg ** 2 + r ** 2), "--", color="k", lw=1, label=r"包絡 $r^2/(\Delta^2+r^2)$")
        ax2.set_ylim(0, 1.3)
        ax2.set_xlabel(r"$\Delta$")
        ax2.set_title("實線 Rabi、點線一階微擾")
        ax2.legend(fontsize=7)


# ======================================================================== §8.5D
@demo("8.5D", "Bloch–Siegert：反向旋轉項把共振推高 r²/4ε", pages="pp. 748–750")
def bloch_siegert_shift(d, eps=1.0, r=0.2, n_scan=31):
    bs = DY.bloch_siegert(eps, r)
    for k_ in ("shift", "formula", "next_order", "book_8525", "fraction", "book_example"):
        d.value(k_, bs[k_])
    sg = DY.bs_sign_check(r, 0.95, eps, 0.4)
    dO = np.linspace(-0.6 * r ** 2 / eps, 1.4 * r ** 2 / eps, n_scan)
    pops = d.value("Floquet 模 |1⟩ 時間平均布居（全 H）", np.array([DY.floquet_population(eps + x, eps, r) for x in dO]))
    om = np.hypot(-dO, r)
    rwa = d.value("同上（旋轉波解析 ½(1 + |Δ|/ω)）", 0.5 * (1 + abs(dO) / om))
    d.value("Ω − ε 掃描", dO)
    tt = np.linspace(0, PI / 0.95, 100)
    d.value("轉動座標全 H 的曲柄 (r + r cos 2Ωt, −r sin 2Ωt, Δ)", np.stack([r + r * np.cos(2 * 0.95 * tt), -r * np.sin(2 * 0.95 * tt), np.full_like(tt, eps - 0.95)], axis=1))
    d.say("(8.5.19)–(8.5.21)：轉動座標裡全 Hamilton 量 (8.5.4a) 多一根以 2Ω 轉的 r 向量：ω = (r + r cos 2Ωt, −r sin 2Ωt, ε − Ω)（書 (8.5.21) 的 ω_y 少負號）。")
    d.say("(8.5.26a)：共振移到 Ω₁ ≃ ε(1 + r²/4ε²)；數值判準：Floquet 模的時間平均布居 ＝ ½（|1⟩、|2⟩ 完全混合）。")
    d.say("ε = ", eps, "、r = ", r, "：Floquet 位移 ", f"{bs['shift']:.6f}", " ＝ r²/4ε + r⁴/64ε³ = ", f"{bs['next_order']:.6f}", "（卡上 r²/4ε = ", f"{bs['formula']:.4f}", "；書 (8.5.25) 的啟發式 ", f"{bs['book_8525']:.4f}", "）。")
    d.say("光學例 r = 10¹⁰、ε = 10¹⁶：r²/4ε² = ", f"{bs['book_example']:.2e}", "，幾乎看不到；目錄的 Block-Siegert 應 Bloch–Siegert。")
    d.check("Floquet 共振位移 ＝ r²/4ε + r⁴/64ε³", bs["shift"], bs["next_order"], tol=3e-6)
    d.check("共振時 Floquet 布居 ＝ ½（完全混合）", bs["pop_min"], 0.5, tol=1e-6)
    d.check_true("掃描曲線的最低點離位移不到一格", abs(float(dO[int(np.argmin(pops))]) - bs["shift"]) <= (dO[1] - dO[0]))
    d.check_true("(8.5.20)：轉動座標全 H 的 ω_y = 2Im H21 = −r sin 2Ωt（DY.bs_sign_check）", sg["ok"])
    d.check("旋轉波極限：最小布居 ½ 在 Ω = ε（解析）", float(rwa[int(np.argmin(abs(dO)))]), 0.5, tol=2e-2)

    @d.plot(size=(8, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(dO * 1e3, pops, "o-", ms=3, color=PALETTE[0], label="全 Hamilton 量（Floquet 數值）")
        ax.plot(dO * 1e3, rwa, "--", color=PALETTE[1], label="旋轉波近似")
        ax.axvline(0, color=PALETTE[1], ls=":", lw=1)
        ax.axvline(bs["shift"] * 1e3, color=PALETTE[0], ls=":", lw=1)
        ax.annotate(r"$r^2/4\varepsilon$", (bs["formula"] * 1e3, 0.52), xytext=(6, 0), textcoords="offset points")
        ax.set_xlabel(r"$(\Omega-\varepsilon)\times10^3$")
        ax.set_ylabel("Floquet 模的時間平均布居")
        ax.set_title(f"Bloch–Siegert 位移（ε = {eps:g}、r = {r:g}）")
        ax.legend(fontsize=8)


# ======================================================================== §8.5E
@demo("8.5E", "Bloch 方程：阻尼、穩態與熱平衡", pages="pp. 750–753")
def bloch_equations_damping(d, Delta=0.0, r=0.2, g1=0.05, g2=0.1, Sz0=-0.5, T=600.0, beta_eps=2.0):
    st = d.value("穩態 S（解析）", DY.bloch_steady(Delta, r, g1, g2, Sz0))
    num = DY.bloch_numeric(Delta, r, g1, g2, Sz0, T)
    A = np.array([[-g2, -Delta, 0.0], [Delta, -g2, -r], [0.0, r, -g1]])
    lin = -np.linalg.solve(A, np.array([0.0, 0.0, g1 * Sz0]))
    up = d.value("上能階布居 ½ + S_z", 0.5 + st[2])
    sat = d.value("飽和參數 r²/γ1γ2", r ** 2 / (g1 * g2))
    th = DY.thermal_sz(beta_eps)
    d.value("熱平衡 ⟨S_z⟩（βε）", th["formula"])
    ts = np.linspace(0, 200, 200)
    sol = solve_ivp(DY.bloch_rhs, (0, 200), [0, 0, Sz0], args=(Delta, r, g1, g2, Sz0), t_eval=ts, rtol=1e-10, atol=1e-12)
    d.value("S(t)，t ≤ 200（200 點）", sol.y.T)
    Dg = np.linspace(-1, 1, 201)
    szD = d.value("穩態 S_z 對 Δ", np.array([DY.bloch_steady(x, r, g1, g2, Sz0)[2] for x in Dg]))
    d.say("(8.5.28)–(8.5.34)：ρ = ½1 + S·σ、S_i = ½Tr(ρσ_i)；H = ω0 1 + ½ω·σ ⇒ dS/dt = ω × S（書 (8.5.32) 少 ½、p. 751 少 ½Tr）。")
    d.say("(8.5.35)：加阻尼 dS/dt = ω × S − [γ2S_x, γ2S_y, γ1(S_z − S_z⁰)]：γ2 = 1/T2 橫向、γ1 = 1/T1 縱向（書 p. 752 對應顛倒）。")
    d.say("本系列 Δ = ", Delta, "、r = ", r, "、γ1 = ", g1, "、γ2 = ", g2, "：S 螺旋縮向穩態 S_z = S_z⁰/[1 + r²γ2/γ1(γ2² + Δ²)] = ", f"{st[2]:.4f}", "，上能階 ", f"{up:.4f}", "（飽和參數 ", f"{sat:.1f}", "）。")
    d.say("穩態 S_z 對 Δ 是功率展寬的 Lorentz 線（半寬 γ2√(1 + r²/γ1γ2)）。")
    d.say("熱平衡 ρ ∝ e^{−βH}（|1⟩ 在上）：⟨S_z⟩ = −½tanh(βε/2)，βε = ", beta_eps, " → ", f"{th['formula']:.4f}", "（書把下能階叫 1，得 +½tanh，只差命名）。")
    d.check("穩態：解析 ＝ 長時間數值積分（T = 600）", st, num, tol=1e-8)
    d.check("穩態：解析 ＝ 線性方程 AS + b = 0 的解", st, lin, tol=1e-12)
    d.check("熱平衡：Tr(e^{−βH}σ_z)/2Z ＝ −½tanh(βε/2)", th["numeric"], th["formula"], tol=1e-12)
    if (Delta, r, g1, g2, Sz0) == (0.0, 0.2, 0.05, 0.1, -0.5):
        d.check("卡上 S_z、上能階、飽和參數", [round(st[2], 4), round(up, 4), sat], [-0.0556, 0.4444, 8.0], tol=1e-9)

    @d.plot(size=(12, 4))
    def _(fig):
        ax1, ax2, ax3 = fig.subplots(1, 3)
        for k_, lab in enumerate(("x", "y", "z")):
            ax1.plot(ts, sol.y[k_], color=PALETTE[k_], label=f"$S_{lab}$")
            ax1.axhline(st[k_], color=PALETTE[k_], ls=":", lw=0.8)
        ax1.set_xlabel("t")
        ax1.set_title("阻尼的自旋向量")
        ax1.legend()
        ax2.plot(sol.y[1], sol.y[2], color=PALETTE[0], lw=1)
        ax2.plot([st[1]], [st[2]], "o", color=PALETTE[1], label="穩態")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$S_y$")
        ax2.set_ylabel(r"$S_z$")
        ax2.set_title("yz 平面的螺旋")
        ax2.legend()
        ax3.plot(Dg, szD, color=PALETTE[0], label=r"穩態 $S_z(\Delta)$")
        ax3.axhline(Sz0, color="0.6", ls="--", lw=1, label=r"$S_z^0$（沒有驅動）")
        ax3.set_xlabel(r"$\Delta$")
        ax3.set_ylabel(r"$S_z$")
        ax3.set_title("穩態：功率展寬的 Lorentz 線")
        ax3.legend(fontsize=7)


# ======================================================================== §8.5F
@demo("8.5F", "穿衣態：AC Stark 雙曲線（Fig. 8.5.3）與圓的幾何（Fig. 8.5.4）", pages="pp. 753–758")
def ac_stark_dressed(d, eps=1.0, r=0.5, deltas=(1.2, 0.2, -0.1, -1.2)):
    Om = np.linspace(0, 2, 201)
    up, lo = DY.ac_stark(Om, eps, r)
    d.value("Ω 格點", Om)
    d.value("上雙曲線 ε + δ/2", up)
    d.value("下雙曲線 Ω − δ/2", lo)
    M = np.zeros((len(Om), 2, 2))
    M[:, 0, 0], M[:, 0, 1], M[:, 1, 0], M[:, 1, 1] = eps, r / 2, r / 2, Om
    ev = np.linalg.eigvalsh(M)
    u1, l1 = DY.ac_stark(eps, eps, r)
    u0, _ = DY.ac_stark(0.0, eps, r)
    split = d.value("共振分裂", float(u1 - l1))
    acs = d.value("AC 位移 δ/2", float(u1 - eps))
    dcs = d.value("DC 位移 δ(ε)/2", float(u0 - eps))
    geo = [DY.circle_geometry(x, r) for x in deltas]
    d.value("Fig. 8.5.4：Δ、δ、δ'、θ（度）", [(x, g_["delta"], g_["deltap"], g_["theta"]) for x, g_ in zip(deltas, geo)])
    vec_err, ok_geo = 0.0, True
    for x, g_ in zip(deltas, geo):
        Hp = np.array([[x / 2, r / 2], [r / 2, -x / 2]])
        w, v = np.linalg.eigh(Hp)
        vec_err = max(vec_err, float(np.max(abs(abs(v[:, 1]) - [g_["amp1"], g_["amp2"]]))))
        ok_geo &= g_["ok"] and DY.dressed(x, r)["ok"]
    d.say("(8.5.39)–(8.5.44)：R_D = e^{−iθJ_y}、tan θ = r/Δ 把轉動座標的 H 對角化成 ±ω/2；回到實驗室能量 (ε + Ω)/2 ± ω/2 = ε + δ/2、Ω − δ/2（δ = ω − Δ）。")
    d.say("Fig. 8.5.3（書上 ε = 1、r = 0.5）：Ω 由 0 到 2 兩條雙曲線，漸近線 ε 與 Ω；共振分裂 r = ", f"{split:.4f}", "（圖上印 2r）、AC 位移 δ/2 = ", f"{acs:.4f}", "、DC 位移 δ(ε)/2 = ", f"{dcs:.4f}", "。")
    d.say("(8.5.46)–(8.5.48)：δδ' = r²、δ² + r² = 2ωδ、tan(θ/2) = δ/r、|1⟩^D = (r, δ)/√(2δω)。")
    d.say("Fig. 8.5.4（本系列 r = ", r, "）：", "；".join(f"Δ = {x:g}：δ = {g_['delta']:.4f}、δ' = {g_['deltap']:.4f}、θ = {g_['theta']:.2f}°" for x, g_ in zip(deltas, geo)), "。")
    d.say("書上筆誤：Fig. 8.5.3、8.5.1 圖說 Δ = Ω − ε 應 ε − Ω；Fig. 8.5.4 圖說 (c) 的 Δ = 0.2 應 −0.1；p. 753 小節字母 E 應 F。")
    d.check("雙曲線 ＝ [[ε, r/2], [r/2, Ω]] 的數值本徵值（201 個 Ω）", np.sort(np.stack([lo, up], axis=1), axis=1), ev, tol=1e-12)
    d.check("共振分裂 ＝ r、AC 位移 ＝ r/2、DC 位移 ＝ (√(ε² + r²) − ε)/2", [split, acs, dcs], [r, r / 2, (math.hypot(eps, r) - eps) / 2], tol=1e-12)
    d.check_true("Fig. 8.5.4 的恆等式與 R_D 對角化（DY.circle_geometry、DY.dressed）", ok_geo)
    d.check("|1⟩^D 振幅 (r, δ)/√(2δω) ＝ 數值本徵向量（+ω/2）", vec_err, 0.0, tol=1e-12)
    if (eps, r) == (1.0, 0.5):
        d.check("卡上的分裂、AC、DC 位移", [round(split, 4), round(acs, 4), round(dcs, 4)], [0.5, 0.25, 0.059])

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(Om, up, color=PALETTE[0], lw=2, label=r"$\varepsilon+\delta/2$")
        ax1.plot(Om, lo, color=PALETTE[1], lw=2, label=r"$\Omega-\delta/2$")
        ax1.plot(Om, np.full_like(Om, eps), "--", color="0.6", lw=1)
        ax1.plot(Om, Om, "--", color="0.6", lw=1, label="裸能階")
        ax1.annotate("", xy=(eps, u1), xytext=(eps, l1), arrowprops=dict(arrowstyle="<->", color="k"))
        ax1.annotate(f"分裂 r = {split:g}", (eps, (u1 + l1) / 2), xytext=(8, -4), textcoords="offset points", fontsize=8)
        ax1.set_xlabel(r"$\Omega$")
        ax1.set_ylabel("穿衣能量")
        ax1.set_title(f"AC Stark（ε = {eps:g}、r = {r:g}）")
        ax1.legend(fontsize=7, loc="upper left")
        Dg = np.linspace(-1.5, 1.5, 200)
        omg = np.hypot(Dg, r)
        ax2.plot(Dg, omg - Dg, color=PALETTE[0], label=r"$\delta=\omega-\Delta$")
        ax2.plot(Dg, omg + Dg, color=PALETTE[1], label=r"$\delta'=\omega+\Delta$")
        ax2.plot(Dg, np.degrees(np.arctan2(r, Dg)) / 90, color=PALETTE[2], label=r"$\theta/90^\circ$")
        for x, g_ in zip(deltas, geo):
            ax2.plot([x, x], [g_["delta"], g_["deltap"]], "o", color="k", ms=3)
        ax2.set_xlabel(r"$\Delta$")
        ax2.set_title(f"Fig. 8.5.4 的 δ、δ'、θ（r = {r:g}）")
        ax2.legend(fontsize=7)


@demo("8.5F", "絕熱跟隨：Δ 由 +20 掃到 −20，自旋跟著曲柄翻轉", pages="pp. 758–761")
def adiabatic_following(d, r=0.5, D0=20.0, T=400.0, nstep=8000):
    out = _sweep(r, D0, T, nstep)
    out2 = _sweep(r, D0, T, 2 * nstep, keep=2)
    tt = np.array([o[0] for o in out])
    psi = np.array([[o[1], o[2]] for o in out])
    S = d.value("S(t)（201 點）", _spin(psi))
    inv = d.value("反轉 |ψ1|²（終點）", float(abs(psi[-1, 0]) ** 2))
    v = 2 * D0 / T
    lz = d.value("Landau–Zener 1 − e^{−πr²/2v}", 1 - math.exp(-PI * r ** 2 / (2 * v)))
    Dl = D0 - v * tt
    d.value("t、Δ(t)", np.stack([tt, Dl], axis=1))
    crank_dir = np.stack([np.full_like(Dl, r), np.zeros_like(Dl), Dl], axis=1) / np.hypot(r, Dl)[:, None]
    d.value("曲柄方向 ω̂(t)", crank_dir)
    adia = d.value("最大 θ̇/ω = v/r²（Δ = 0 處）", v / r ** 2)
    follow = d.value("max S·ω̂（完美跟隨 = −½）", float(np.max(np.einsum("ij,ij->i", S, crank_dir))))
    d.say("(8.5.50)：穿衣座標中 i∂_t|ψ⟩^D = (−θ̇J_y + ωJ_z)|ψ⟩^D；θ̇ ≪ ω 時 −θ̇J_y 可略 ⇒ 態留在同一個穿衣態（絕熱定理）。")
    d.say("Δ 由 +", D0, " 線性掃到 −", D0, "（T = ", T, "、v = ", v, "）：曲柄由 +z 翻到 −z，與它反平行的 S 由南極翻到北極（布居反轉）。")
    d.say("數值反轉 ", f"{inv:.4f}", " ＝ Landau–Zener 1 − e^{−πr²/2v} = ", f"{lz:.4f}", "（有限掃描範圍差約 1e−3）；最難跟隨處 θ̇/ω = v/r² = ", f"{adia:.2f}", "。")
    d.say("（DY.adiabatic 用 solve_ivp 算同一件事，約 3 秒；這裡每步用 2×2 閉式指數，", nstep, " 步。）")
    d.check("反轉 ≈ Landau–Zener", inv, lz, tol=3e-3)
    d.check("步長減半結果不變", float(abs(out2[-1][1]) ** 2), inv, tol=1e-6)
    d.check("|S| = ½ 守恆", np.linalg.norm(S, axis=1), np.full(len(S), 0.5), tol=1e-9)
    d.check_true("S 一直跟著曲柄（反平行）：最大滯後在 Δ ≈ 0，S·ω̂ 仍 < −0.4", follow < -0.4)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        ax1.plot(tt, S[:, 2], color=PALETTE[0], lw=2, label=r"$S_z$")
        ax1.plot(tt, -0.5 * crank_dir[:, 2], "--", color=PALETTE[1], label=r"$-\frac{1}{2}\hat\omega_z$（完美跟隨）")
        ax1.set_xlabel("t")
        ax1.set_title(f"反轉 {inv:.3f}（LZ {lz:.3f}）")
        ax1.legend(fontsize=7)
        ph = np.linspace(0, 2 * PI, 200)
        ax2.plot(0.5 * np.cos(ph), 0.5 * np.sin(ph), color="0.75", lw=1)
        ax2.plot(S[:, 0], S[:, 2], color=PALETTE[0], lw=1.5, label=r"$\mathbf{S}$（xz 投影）")
        ax2.plot(-0.5 * crank_dir[:, 0], -0.5 * crank_dir[:, 2], ":", color=PALETTE[1], lw=1.5, label=r"$-\hat\omega/2$")
        ax2.set_aspect("equal")
        ax2.set_xlabel(r"$S_x$")
        ax2.set_ylabel(r"$S_z$")
        ax2.set_title("自旋翻過去")
        ax2.legend(fontsize=7, loc="center right")


# ======================================================================== §8.6A
@demo("8.6A", "一個光子的場與光子算子：模能量、√n 與 √(n+1)", pages="pp. 762–767")
def photon_mode_operators(d, lam_nm=500.0, V_cm3=1.0, n=3, N=40):
    me = DY.mode_energy_check()
    om = d.value("ω = 2πc/λ（rad/s）", 2 * PI * DY.CLIGHT / (lam_nm * 1e-9))
    V = V_cm3 * 1e-6
    a1 = d.value("一個光子的 |a| = √(ħ/2ε0ωV)（V·s/m）", math.sqrt(DY.HBAR / (2 * DY.EPS0 * om * V)))
    E1 = d.value("一個光子的電場振幅 2ω|a|（V/m）", 2 * om * a1)
    U = 2 * DY.EPS0 * om ** 2 * a1 ** 2 * V
    pe = DY.photon_elements(n, N)
    d.value("吸收 √n、放射 √(n+1)", (pe["absorb"], pe["emit"]))
    aop = DY.ladder(N)
    comm = aop @ aop.conj().T - aop.conj().T @ aop
    Vs = np.logspace(-12, 0, 50)
    d.value("單光子場 E1 對模體積（m³, V/m）", np.stack([Vs, 2 * om * np.sqrt(DY.HBAR / (2 * DY.EPS0 * om * Vs))], axis=1))
    d.say("(8.6.1)–(8.6.3)：每個模是一個振子，E0 = 2|a|ω、B0 = 2|a|k ⇒ ⟨U⟩V = 2ε0ω²|a|²V（書 (8.6.3) 的磁場項少 k²）。")
    d.say("(8.6.4)：令 ⟨U⟩V = ħω ⇒ |a| = √(ħ/2ε0ωV)；λ = ", lam_nm, " nm、V = ", V_cm3, " cm³：單光子電場 ", f"{E1:.3e}", " V/m（∝ V^{−1/2}，小腔才大）。")
    d.say("(8.6.14)–(8.6.20)：A ∝ a + a†；a†|n⟩ = √(n+1)|n+1⟩、a|n⟩ = √n|n−1⟩：n = ", n, " → 吸收 ", f"{pe['absorb']:.4f}", "、放射 ", f"{pe['emit']:.4f}", "。")
    d.say("書上筆誤：(8.6.20d) 方括號 a + iωa† 應 a + a†；p. 767 左邊 a 應 a†；p. 763 的 u0 應 μ0。")
    d.check_true("sympy：⟨ε0E²/2 + B²/2μ0⟩ = 2ε0ω²|a|²（k² = ω²ε0μ0）", me["ok"])
    d.check("模能量 2ε0ω²|a|²V ＝ ħω（一個光子）", U, DY.HBAR * om, tol=1e-12)
    d.check("矩陣元 ＝ √n、√(n+1)", [pe["absorb"], pe["emit"]], [math.sqrt(n), math.sqrt(n + 1)], tol=1e-12)
    d.check("[a, a†] = 1（截斷矩陣，去掉最後一格）", np.real(np.diag(comm))[:-1], np.ones(N - 1), tol=1e-12)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        nn = np.arange(0, 7)
        ax1.bar(nn - 0.2, np.sqrt(nn), width=0.4, color=PALETTE[0], label=r"吸收 $\sqrt{n}$")
        ax1.bar(nn + 0.2, np.sqrt(nn + 1), width=0.4, color=PALETTE[1], label=r"放射 $\sqrt{n+1}$")
        ax1.set_xlabel("光子數 n")
        ax1.set_title("光子算子的矩陣元")
        ax1.legend()
        ax2.loglog(Vs * 1e6, 2 * om * np.sqrt(DY.HBAR / (2 * DY.EPS0 * om * Vs)), color=PALETTE[2])
        ax2.plot([V_cm3], [E1], "o", color=PALETTE[1])
        ax2.set_xlabel("模體積（cm³）")
        ax2.set_ylabel("單光子電場（V/m）")
        ax2.set_title(f"λ = {lam_nm:g} nm 的單光子場")


# ======================================================================== §8.6B
@demo("8.6B", "自發放射：8π/3、Einstein A 與氫 2p 的壽命", pages="pp. 767–777")
def einstein_A_hydrogen(d, t_au=4000.0):
    ang = d.value("Σ_α∫dΩ|e_α·r̂|²", DY.angular_sum())
    mc = d.value("同上（隨機方向直接相加）", DY.angular_sum_mc())
    h = DY.h2p_A()
    for k_ in ("r2", "A", "A_cgs", "A_au", "A_red", "tau_ns", "book_printed"):
        d.value(k_, h[k_])
    gA = d.value("(8.6.28) 對 ω 積分的 P/t（s⁻¹）", DY.golden_A_numeric(t_au))
    nc = DY.number_vs_coherent()
    d.value("⟨n|a|n⟩、⟨n|x²|n⟩（n = 5）、⟨α|a|α⟩（|α|² = 5）", (nc["num_a"], nc["num_x2"], nc["coh_a"]))
    d.say("(8.6.23)–(8.6.30)：P = |⟨F|H_I|S⟩|²sin²(tΔ/2)/ħ²(Δ/2)²；對所有模求和 Σ_k → V/(2π)³∫dΩk²dk、ρ = Vω²/(2π)³c³（書 (8.6.29) 印 Vω）。")
    d.say("兩個偏振對方向積分 Σ_α∫dΩ|e_α·r|² = (8π/3)|r|² = ", f"{ang:.4f}", "|r|²（偶極輻射的 sin²θ 分布）。")
    d.say("(8.6.31)–(8.6.32)：A = 4ω³q²|r|²/(3ħc³·4πε0)、吸收 B = nA、放射 (n+1)A——n = 0 也有自發放射。")
    d.say("氫 2p → 1s：|⟨1s|z|2p⟩|² = 2¹⁵/3¹⁰ = ", f"{h['r2']:.4f}", " a0²、ω = (3/8)E_h/ħ ⇒ A = ", f"{h['A']:.4e}", " s⁻¹（約化質量 ", f"{h['A_red']:.4e}", "），壽命 ", f"{h['tau_ns']:.3f}", " ns。")
    d.say("書上筆誤（p. 772）：吸收速率少 1/2π，照印得 ", f"{h['book_printed']:.4e}", " s⁻¹（2π 倍）；(8.6.35)：數態 ⟨n|a|n⟩ = 0（沒有確定相位），相干態 ⟨α|a|α⟩ = α。")
    d.check("8π/3：解析積分 ＝ 隨機方向 Monte Carlo（相對 5e−3）", [ang, mc], [8 * PI / 3] * 2, tol=5e-3)
    d.check("|z|²：閉式 2¹⁵/3¹⁰ ＝ 徑向數值積分 × 1/3", h["r2_num"], h["r2"], tol=1e-9)
    d.check("A：SI ＝ Gauss ＝ 原子單位", [h["A_cgs"], h["A_au"]], [h["A"], h["A"]], tol=1e-6)
    d.check("(8.6.28) 黃金律對 ω 的數值積分 ＝ A（t = 4000 a.u.）", gA / h["A"], 1.0, tol=3e-3)
    d.check("數態 ⟨n|a|n⟩ = 0、⟨n|x²|n⟩ = n + ½；相干態 ⟨α|a|α⟩ = α", [nc["num_a"], nc["num_x2"], nc["coh_a"]], [0.0, 5.5, math.sqrt(5)], tol=1e-9)

    @d.plot(size=(10, 4.2))
    def _(fig):
        ax1 = fig.add_subplot(1, 2, 1, projection="polar")
        th = np.linspace(0, 2 * PI, 300)
        ax1.plot(th, np.sin(th) ** 2, color=PALETTE[0], lw=2)
        ax1.set_theta_zero_location("N")
        ax1.set_title(r"偶極放射 $\propto\sin^2\theta$（z 為偶極軸）", fontsize=9)
        ax2 = fig.add_subplot(1, 2, 2)
        labs = ["SI", "Gauss", "原子單位", "約化質量", "照印式"]
        vals = [h["A"], h["A_cgs"], h["A_au"], h["A_red"], h["book_printed"]]
        ax2.bar(range(5), np.array(vals) / 1e8, color=[PALETTE[0], PALETTE[0], PALETTE[0], PALETTE[2], PALETTE[1]])
        ax2.set_xticks(range(5), labs)
        for k_, v_ in enumerate(vals):
            ax2.text(k_, v_ / 1e8 + 0.5, f"{v_ / 1e8:.4f}", ha="center", fontsize=8)
        ax2.set_ylabel(r"$A$（$10^8$ s$^{-1}$）")
        ax2.set_title("氫 2p → 1s 的 Einstein A")


# ======================================================================== §8.7A
@demo("8.7A", "Jaynes–Cummings 矩陣：激發數守恆與 2×2 塊", pages="pp. 777–781")
def jc_hamiltonian_blocks(d, Nmax=5, Om=1.0, Delta=0.3, g=0.1):
    eps = Om + Delta
    H = d.value("H'_JCM（基底 |n⟩|s⟩ 序號 2n + s）", DY.jc_matrix(Nmax, Om, eps, g))
    Nexc = np.diag([n + s for n in range(Nmax + 1) for s in (0, 1)]).astype(float)
    blocks = d.value("第 N 塊 {|N−1⟩|↑⟩, |N⟩|↓⟩}（(8.7.10)）", [DY.jc_block(N, Om, eps, g) for N in range(1, Nmax + 1)])
    sub = [H[np.ix_([2 * (N - 1) + 1, 2 * N], [2 * (N - 1) + 1, 2 * N])].real for N in range(1, Nmax + 1)]
    rN = d.value("r_N = g√N", [g * math.sqrt(N) for N in range(1, Nmax + 1)])
    w1 = np.linalg.eigvalsh(H)
    w2 = np.linalg.eigvalsh(DY.jc_matrix(Nmax, Om, eps, g, book_phase=True))
    d.say("(8.7.1)–(8.7.4)：原子（下 ↓ 能量 0、上 ↑ 能量 ε）＋ 一個腔模 Ω：H'_JCM = Ωa†a + (ε/2)(σ_z + 1) + (g/2)(a†σ₋ + aσ₊)。")
    d.say("a†σ₋、aσ₊ 都保持總激發數 N = n + s ⇒ H 與 N 對易，分成一串 2×2 塊（旋轉波近似丟掉的 a†σ₊ 會破壞它）。")
    d.say("(8.7.8)–(8.7.10)：第 N 塊在 {|N−1⟩|↑⟩, |N⟩|↓⟩} 上 = [[(N−1)Ω + ε, g√N/2], [g√N/2, NΩ]]，等效 Rabi 頻率 r = g√N（(8.7.5)）。")
    d.say("書上筆誤：(8.7.8)、(8.7.10) 的行列標籤 ↑↓ 對調；p. 781 的 |1⟩ = |↑⟩ 應 |↓⟩；(8.7.5) 的 i(g/2)(a†σ₋ − aσ₊) 只差基底相位。")
    d.check("[H, N_exc] = 0", float(np.max(abs(H @ Nexc - Nexc @ H))), 0.0, tol=1e-14)
    d.check("截斷矩陣的子塊 ＝ (8.7.10) 的 2×2 塊", np.array(sub), np.array(blocks), tol=1e-14)
    d.check("書上的 i 相位版本本徵值相同", w1, w2, tol=1e-12)

    @d.plot(size=(6.4, 5.4))
    def _(fig):
        ax = fig.add_subplot()
        Hr = np.real(H) - np.diag(np.real(np.diag(H)))
        im = ax.imshow(Hr, cmap="Reds", vmin=0.0, vmax=g * math.sqrt(Nmax) / 2)
        ax.grid(False)
        labs = [f"{n}{'↑' if s else '↓'}" for n in range(Nmax + 1) for s in (0, 1)]
        ax.set_xticks(range(len(labs)), labs, fontsize=7)
        ax.set_yticks(range(len(labs)), labs, fontsize=7)
        for N in range(1, Nmax + 1):
            i0 = 2 * (N - 1) + 1
            ax.add_patch(Rectangle((i0 - 0.5, i0 - 0.5), 2, 2, fill=False, ec=PALETTE[2], lw=1.5))
        fig.colorbar(im, ax=ax, shrink=0.8, label=r"非對角元 $g\sqrt{N}/2$")
        ax.set_title(f"JC 矩陣（綠框＝第 N 塊，g = {g:g}）")


# ======================================================================== §8.7B
@demo("8.7B", "JC 能階梯（Fig. 8.7.1）與共振分裂 g√N", pages="pp. 781–783")
def jc_eigen_ladder(d, g=0.1, Om=1.0, deltas=(0.3, 0.0, -0.3), Nmax=3, Ncheck=30, Ns=(1, 4, 9, 16)):
    lv = DY.jc_levels(Ncheck, Om, Om + deltas[0], g)
    splits = d.value("共振分裂 g√N（N = Ns）", [DY.jc_splitting(N, g, Om) for N in Ns])
    ladders = d.value("Fig. 8.7.1 三欄 [(N, 下穿衣, 上穿衣, 裸 |N⟩|↓⟩, 裸 |N−1⟩|↑⟩)]", {x: DY.jc_ladder(x, g, Nmax, Om) for x in deltas})
    w, v = np.linalg.eigh(DY.jc_block(4, Om, Om, g))
    mix = d.value("共振時第 4 塊本徵態的組成 |⟨·|·⟩|²", abs(v) ** 2)
    d.say("(8.7.10)：第 N 塊 = ((N−1)Ω + (ε+Ω)/2)1 + [[Δ/2, r/2], [r/2, −Δ/2]]，本徵值 (N−1)Ω + (ε+Ω)/2 ± ½√(Δ² + g²N)。")
    d.say("所以能階是一道「雙重態的梯子」：每一階相距 Ω，階內分裂 √(Δ² + g²N)（Fig. 8.7.1，Δ = 0.3、0、−0.3）。")
    d.say("共振（Δ = 0）分裂 g√N：g = ", g, "、N = ", ", ".join(str(N) for N in Ns), " → ", ", ".join(f"{s:.4f}" for s in splits), "；穿衣態是 |N−1⟩|↑⟩ 與 |N⟩|↓⟩ 各半。")
    d.say("Δ ≠ 0 時穿衣態偏向裸態，Δ 變號時上下兩個穿衣態交換主要成分（避免交叉）。")
    d.check_true("完整截斷矩陣（N ≤ 30）的本徵值 ＝ 各 2×2 塊公式（DY.jc_levels）", lv["ok"])
    d.check("共振分裂（數值 2×2 對角化）＝ g√N", splits, [g * math.sqrt(N) for N in Ns], tol=1e-12)
    d.check("共振時穿衣態各半", mix, np.full((2, 2), 0.5), tol=1e-12)

    @d.plot(size=(9, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        for col, x in enumerate(deltas):
            x0 = col * 3.0
            for (N, lo, hi, b_dn, b_up) in ladders[x]:
                if N == 0:
                    ax.plot([x0, x0 + 1.8], [0, 0], color="k", lw=1.5)
                    continue
                ax.plot([x0, x0 + 0.7], [b_dn, b_dn], "--", color=PALETTE[0], lw=1)
                ax.plot([x0, x0 + 0.7], [b_up, b_up], "--", color=PALETTE[1], lw=1)
                ax.plot([x0 + 1.1, x0 + 1.8], [lo, lo], color="k", lw=1.6)
                ax.plot([x0 + 1.1, x0 + 1.8], [hi, hi], color="k", lw=1.6)
                ax.text(x0 + 1.85, (lo + hi) / 2, f"N={N}", fontsize=7, va="center")
            ax.text(x0 + 0.9, Nmax * Om + 0.75, f"Δ = {x:g}", ha="center", fontsize=9)
        ax.plot([], [], "--", color=PALETTE[0], label="裸 |N⟩|↓⟩")
        ax.plot([], [], "--", color=PALETTE[1], label="裸 |N−1⟩|↑⟩")
        ax.plot([], [], color="k", label="穿衣能階")
        ax.set_xticks([])
        ax.set_ylabel("能量（Ω = 1）")
        ax.set_ylim(-0.3, Nmax * Om + 1.0)
        ax.set_title(f"JC 能階梯（g = {g:g}）")
        ax.legend(loc="upper left", fontsize=7)


# ======================================================================== §8.7C
@demo("8.7C", "Mollow 三重線：螢光、Rayleigh、CSRS", pages="pp. 783–786")
def mollow_triplet(d, Om=10.0, Delta=0.3, r=0.4, N=100, g=0.04, width=0.04):
    mo = DY.mollow(Om, Delta, r)
    d.value("Ω_F、Ω_L、Ω_3", (mo["F"], mo["L"], mo["three"]))
    d.value("遠離共振：ε、2Ω_L − ε", (mo["eps"], mo["three_far"]))
    d.value("共振時的兩條邊帶 Ω_L ∓ r", mo["res_lines"])
    d.value("照印 −δ/2 的 CSRS", mo["three_book"])
    mj = DY.mollow_jc(N, g)
    d.value("JC 本身（N, g）的螢光、CSRS", (mj["F"], mj["three"]))
    wN, wM = math.hypot(Delta, g * math.sqrt(N)), math.hypot(Delta, g * math.sqrt(N - 1))
    Dg = np.linspace(-2, 2, 201)
    d.value("線位置對 Δ：Ω_L ± √(Δ² + r²)", np.stack([Dg, Om + np.hypot(Dg, r), Om - np.hypot(Dg, r)], axis=1))
    d.say("(8.7.11)–(8.7.14)：穿衣能階 ε^D(2,N,N−1) = NΩ_L + Δ + δ/2、ε^D(1,N,N−1) = NΩ_L − δ/2（δ = ω − Δ、ω = √(Δ² + r²)）。")
    d.say("相鄰兩階之間三種躍遷：螢光 Ω_F = Ω_L + ω、Rayleigh Ω_L、CSRS Ω_3 = Ω_L − ω：本系列 Ω_L = ", Om, "、Δ = ", Delta, "、r = ", r, " → ",
          f"{mo['F']:.4f}", "、", f"{mo['L']:.4f}", "、", f"{mo['three']:.4f}", "。")
    d.say("遠離共振 Ω_F → ε = ", f"{mo['eps']:.1f}", "、Ω_3 → 2Ω_L − ε = ", f"{mo['three_far']:.1f}", "；共振時邊帶 Ω_L ∓ r = ", ", ".join(f"{x:.1f}" for x in mo["res_lines"]), "。")
    d.say("JC 本身（r = g√N 隨 N 變，N = ", N, "、g = ", g, "）：", f"{mj['F']:.4f}", "、", f"{mj['three']:.4f}", "（與固定 r 的 10.5、9.5 差 ~1e−3）。")
    d.say("書上筆誤（p. 784）：ε^D(2,N−1,N−2) 的 −δ/2 應 +δ/2（照印兩式相減得 Ω_L − Δ = ", f"{mo['three_book']:.1f}", "，不是 9.5）；Fig. 8.7.2 的 Δ = εΩ_L 少減號。")
    d.check("能階差 ＝ Ω_L ± √(Δ² + r²)", [mo["F_levels"], mo["three_levels"]], [mo["F"], mo["three"]], tol=1e-9)
    d.check("JC：數值 2×2 對角化 ＝ 閉式 Ω ± ½(ω_N + ω_{N−1})", [mj["F"], mj["three"]], [Om + (wN + wM) / 2, Om - (wN + wM) / 2], tol=1e-9)
    d.check("JC（N = 100、g = 0.04）≈ 固定 r = g√N 的三重線", [mj["F"], mj["three"]], [mo["F"], mo["three"]], tol=2e-3)
    d.check_true("照印的號給 Ω_L − Δ ≠ Ω_3", abs(mo["three_book"] - (Om - Delta)) < 1e-9 and abs(mo["three_book"] - mo["three"]) > 0.1)

    @d.plot(size=(10, 4))
    def _(fig):
        ax1, ax2 = fig.subplots(1, 2)
        E = np.linspace(Om - 1, Om + 1, 600)
        lor = lambda c, a_: a_ * width ** 2 / ((E - c) ** 2 + width ** 2)
        ax1.plot(E, lor(mo["three"], 0.5) + lor(mo["L"], 1.0) + lor(mo["F"], 0.5), color=PALETTE[0])
        for c, lab in ((mo["three"], "CSRS"), (mo["L"], "Rayleigh"), (mo["F"], "螢光")):
            ax1.annotate(f"{lab}\n{c:.2f}", (c, 0.55 if lab != "Rayleigh" else 1.02), ha="center", fontsize=8)
        ax1.set_ylim(0, 1.3)
        ax1.set_xlabel("光子頻率")
        ax1.set_yticks([])
        ax1.set_title("三重線位置（高度只是示意）")
        ax2.plot(Dg, Om + np.hypot(Dg, r), color=PALETTE[1], label=r"$\Omega_F$")
        ax2.plot(Dg, np.full_like(Dg, Om), color="k", label=r"$\Omega_L$")
        ax2.plot(Dg, Om - np.hypot(Dg, r), color=PALETTE[0], label=r"$\Omega_3$")
        ax2.plot(Dg, Om + Dg, "--", color="0.6", lw=1, label=r"$\varepsilon$、$2\Omega_L-\varepsilon$")
        ax2.plot(Dg, Om - Dg, "--", color="0.6", lw=1)
        ax2.axvline(Delta, color=PALETTE[2], ls=":", lw=1)
        ax2.set_xlabel(r"$\Delta=\varepsilon-\Omega_L$")
        ax2.set_title(f"線位置對失諧（r = {r:g}）")
        ax2.legend(fontsize=7)


@demo("8.7C", "相干場中的原子：Rabi 振盪的崩塌與復活", pages="pp. 783–786")
def jc_collapse_revival(d, nbar=10.0, g=1.0, tmax=100.0, nt=1001, Nmax=40):
    c = np.real(DY.coherent_cn(math.sqrt(nbar), Nmax))
    P = d.value("光子數分布 P_n", c ** 2)
    ts = d.value("t", np.linspace(0, tmax, nt))
    Wf = d.value("反轉 W(t) = ΣP_n cos(g√(n+1)t)", (P[:, None] * np.cos(g * np.sqrt(np.arange(Nmax + 1) + 1.0)[:, None] * ts[None, :])).sum(axis=0))
    H = DY.jc_matrix(Nmax, 1.0, 1.0, g)
    w, V = np.linalg.eigh(H)
    psi0 = np.zeros(2 * (Nmax + 1), complex)
    psi0[1::2] = c                                                   # |α⟩|↑⟩
    bco = V.conj().T @ psi0
    psit = V @ (np.exp(-1j * np.outer(w, ts)) * bco[:, None])
    Wm = (abs(psit[1::2]) ** 2).sum(axis=0) - (abs(psit[0::2]) ** 2).sum(axis=0)
    tR = d.value("復活時間 4π√n̄/g", 4 * PI * math.sqrt(nbar) / g)
    win = (ts > 0.6 * tR) & (ts < 1.4 * tR)
    t_peak = d.value("數值復活峰的位置", float(ts[win][np.argmax(Wf[win])]))
    tc = d.value("崩塌時間 ~ 2√2/g（Gauss 包絡 e^{−g²t²/8}）", 2 * math.sqrt(2) / g)
    quiet = (ts > 3 * tc) & (ts < 0.6 * tR)
    qmax = d.value("崩塌後到復活前 max|W|", float(np.max(abs(Wf[quiet]))))
    d.say("原子在 ↑、場在相干態 |α⟩（n̄ = |α|² = ", nbar, "）：|n⟩|↑⟩ 屬第 N = n+1 塊，自己以 g√(n+1) 做 Rabi 振盪（(8.7.10) 共振）。")
    d.say("反轉 W(t) = ΣP_n cos(g√(n+1)t)：各 n 的頻率不同 ⇒ 約 t_c ~ 2√2/g = ", f"{tc:.2f}", " 後相位散開、振盪崩塌。")
    d.say("頻率是 √n 而不是 n 的線性函數，但相鄰差 ≈ g/2√n̄ ⇒ t_R ≈ 4π√n̄/g = ", f"{tR:.2f}", " 時又大致同相——復活（數值峰在 ", f"{t_peak:.1f}", "）。")
    d.say("這是光場量子化（光子數離散）的直接證據；n̄ = 0 時只剩真空 Rabi 振盪 cos(gt)（分裂 g，見 §8.7B）。")
    d.check("ΣP_n cos(g√(n+1)t) ＝ 完整 JC 矩陣（N ≤ 40）的數值演化", Wf, Wm, tol=1e-8)
    d.check("W(0) = 1（全在上能階）", float(Wf[0]), 1.0, tol=1e-9)
    d.check_true("崩塌：3t_c 到 0.6t_R 之間 |W| < 0.1", qmax < 0.1)
    d.check_true("復活峰在 4π√n̄/g 的 ±10% 內", abs(t_peak - tR) < 0.1 * tR)

    @d.plot(size=(10, 4))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(ts, Wf, color=PALETTE[0], lw=0.8, label="W(t)")
        ax.plot(ts, np.exp(-g ** 2 * ts ** 2 / 8), "--", color=PALETTE[1], lw=1, label=r"崩塌包絡 $e^{-g^2t^2/8}$")
        ax.axvline(tR, color=PALETTE[2], ls=":", lw=1.2, label=r"$t_R=4\pi\sqrt{\bar n}/g$")
        ax.set_xlabel("t")
        ax.set_ylabel("反轉 W")
        ax.set_title(f"Jaynes–Cummings 崩塌與復活（n̄ = {nbar:g}、g = {g:g}）")
        ax.legend(loc="upper right", fontsize=8)
