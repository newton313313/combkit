# 由 combkit/tools/sync_from_atom_zen.py 從 atom_zen 專案的 codes/utils/nv_core.py 複製；請改 atom_zen 那份再同步。
"""
nv_core.py —— Saiphet & Braun, PRA 111, 022604 (2025) 的數學：自旋 1 NV 鏈的精確小系統計算（純 numpy／scipy）。

單位：角頻率 rad/μs（= 2π×MHz），時間 μs，距離 nm，ħ = 1。基底順序 |+1⟩, |0⟩, |−1⟩（式 (2)）。

模型（期刊式號）：
    單顆 NV（旋轉座標、RWA）(3)：H_i = (D−ω) S_z² + b S_z + c·Ω S_x，b = g μ_B B_z，ω = D − b → H_i = b (S_z² + S_z) + c·Ω S_x
        論文寫 c = 1/2；PRESETS["eq"] 照原式。
    偶極有效作用 (5)：C_ij (½(S_x S_x + S_y S_y) − S_z S_z)，C_ij = k · J_0 q / r_ij³，全對全（長程）
    去相位 (10)：L_i = S_z^{(i)}，速率 γ（1/μs）
    QFI：F_Q(t) 取 ρ(t) 對生成元 J_z = Σ S_z^{(i)} 的量子 Fisher 資訊（純態 = 4 Var J_z）；
        論文圖 9 的「r = 4 nm 接近 N」正是這個定義（每顆 |0⟩、|−1⟩ 等量疊加時 4 Var = 1）。

**論文圖的校準（整理者的數值觀察，不是論文寫的）：** 照 (3)(5) 原式（c = 1/2、k = 1）算，時間軸比圖 8、9 慢約一倍、
交互作用效應出現在較大的 r。改成 c = 1（Rabi 角頻率 √2 Ω）、k = 1/2（偶極強度減半）後，
無作用時 QFI 峰位 0.089 μs（圖 9：約 0.088）、N = 2 r = 1.5 nm 的峰 1.28 @ 0.078 μs（圖 9：1.35 @ 0.085）、
N = 4 的 opEE(0.2 μs)：r = 2.5／3.0 nm 為 1.25／0.61（圖 8a：約 1.2／0.53）。r = 2.0 nm 的 QFI 峰仍只有 2.65（圖：3.6）。
可能原因：(5) 的係數慣例（自旋 1 與自旋 1/2 算符差 2 倍）與驅動項的定義。這組參數是 PRESETS["paper"]。

主要函數：
    spin1()、site_op()、j0_mhz_nm3()、q_factor()、c_dip()、levels_lab()、odmr_lines()
    hamiltonian(N, r, preset, omega_mult)、psi0()、evolve_pure()、evolve_rho()（Strang 分裂，每步 1 ns 的精確么正＋精確去相位）
    rabi_curve()、lab_frame_check()（式 (1) 直接積分，驗證 (3) 是它的 RWA）
    mps_svals()、mpdo_svals()、opee()、ent_entropy()、truncate_chain()、truncation_error()（式 (11)）
    qfi()、qfi_pure()、sld()、qfi_variational()（式 (13)–(15)）、ghz_qfi()
    load_data()：讀 codes/data/nv_data.npz（由 codes/make_data.py 產生；場景只讀這個檔，不在渲染時模擬）
    summary()、check()（每個數字兩種獨立算法）、_sage_json()
"""
import json
import math
from functools import reduce
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

TWO_PI = 2 * math.pi
HERE = Path(__file__).resolve().parent
DATA = next((p for p in (HERE.parent / "data" / "nv_data.npz", HERE / "data" / "nv_data.npz") if p.exists()),
            HERE.parent / "data" / "nv_data.npz")      # atom_zen：codes/data/；combkit 複本：combkit/data/

# ---- 物理常數（CODATA 2018，SI）----
MU0 = 1.25663706212e-6
MU_B = 9.2740100783e-24
H_PLANCK = 6.62607015e-34
G_S = 2.0

# ---- 論文的參數 ----
D_ZFS = TWO_PI * 2870.0          # 零場分裂（rad/μs）
B_SPLIT = TWO_PI * 407.0         # 2 g μ_B B_z（Fig. 1c 最上面那條線）
B_Z = B_SPLIT / 2                # b = g μ_B B_z = 2π×203.5 MHz
OMEGA = TWO_PI * 2.0             # Rabi 頻率 Ω
J0_PAPER = 52.0                  # J_0 / 2π（MHz·nm³），論文給的值
DT = 1e-3                        # 時間步 1 ns
PRESETS = {"eq": dict(c=0.5, k=1.0), "paper": dict(c=1.0, k=0.5)}
R_LIST = (1.5, 2.0, 2.5, 3.0, 3.5, 4.0)


# ====================================================================== 自旋與單顆 NV
def spin1():
    s2 = math.sqrt(2)
    Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], complex) / s2
    Sy = 1j * np.array([[0, -1, 0], [1, 0, -1], [0, 1, 0]], complex) / s2
    Sz = np.diag([1.0, 0.0, -1.0]).astype(complex)
    return Sx, Sy, Sz


SX, SY, SZ = spin1()
I3 = np.eye(3, dtype=complex)


def site_op(op, i, N, d=3):
    eye = np.eye(d, dtype=complex)
    return reduce(np.kron, [op if k == i else eye for k in range(N)])


def j0_mhz_nm3(g=G_S):
    """J_0/2π = μ0 (g μ_B)² / (4π h)，單位 MHz·nm³（論文寫 2π×52）。"""
    return MU0 * (g * MU_B) ** 2 / (4 * math.pi * H_PLANCK) / 1e6 * 1e27


def q_factor(axis=(1, 1, 1), direction=(1, 1, 0)):
    """q = 3 (r̂·ẑ)² − 1（同一組 NV）。論文的鏈方向 (1,1,0)、主軸 [111] → q = 1。"""
    z = np.asarray(axis, float); z /= np.linalg.norm(z)
    r = np.asarray(direction, float); r /= np.linalg.norm(r)
    return 3 * float(r @ z) ** 2 - 1


def c_dip(r, q=1.0, j0=J0_PAPER):
    """最近鄰（或間距 r）偶極強度 C/2π（MHz）= J_0 q / r³。"""
    return j0 * q / r ** 3


def magic_angle():
    """q = 0 的角度 arccos(1/√3)（度）。"""
    return math.degrees(math.acos(1 / math.sqrt(3)))


def levels_lab(b):
    """實驗室座標單顆 NV 的能階（不加驅動）：D S_z² + b S_z → (|+1⟩, |0⟩, |−1⟩) 的能量（rad/μs）。"""
    return np.array([D_ZFS + b, 0.0, D_ZFS - b])


def nv_axes():
    """鑽石的 4 種 NV 主軸（單位向量）。"""
    a = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    return a / math.sqrt(3)


def odmr_lines(B_vec_mT):
    """弱場（長軸近似）下 4 組 NV 的 ODMR 共振頻率（MHz）：D/2π ± γ_e |B·ẑ|，γ_e = g μ_B / h。回傳 shape (4, 2)。"""
    ge = G_S * MU_B / H_PLANCK / 1e9          # GHz/T = MHz/mT
    B = np.asarray(B_vec_mT, float)
    out = []
    for z in nv_axes():
        bz = ge * abs(float(B @ z))
        out.append((2870.0 - bz, 2870.0 + bz))
    return np.array(out)


def b_field_mT():
    """2 g μ_B B_z = 2π×407 MHz 對應的 B_z（mT）。"""
    ge = G_S * MU_B / H_PLANCK / 1e9
    return 203.5 / ge


# ====================================================================== 多體哈密頓量與演化
def single_h(preset="eq", omega_mult=1.0):
    c = PRESETS[preset]["c"]
    return B_Z * (SZ @ SZ + SZ) + c * OMEGA * omega_mult * SX


def hamiltonian(N, r, preset="eq", omega_mult=1.0, full_dip=False):
    """N 顆 NV 的鏈（旋轉座標）：Σ 單顆 (3) ＋ 全對全偶極 (5)。間距 r（nm），鏈方向 (1,1,0)、主軸 [111]（q = 1）。
    full_dip=True 時改用完整偶極式 (4) 的自旋部分（只用來示範，不做 RWA）。"""
    k = PRESETS[preset]["k"]
    dim = 3 ** N
    H = np.zeros((dim, dim), complex)
    h1 = single_h(preset, omega_mult)
    for i in range(N):
        H += site_op(h1, i, N)
    rhat = np.array([1, 1, 0]) / math.sqrt(2)
    S = (SX, SY, SZ)
    for i in range(N):
        for j in range(i + 1, N):
            C = TWO_PI * k * c_dip(r * (j - i))
            if full_dip:
                for a in range(3):
                    for b in range(3):
                        w = (1.0 if a == b else 0.0) - 3 * rhat[a] * rhat[b]
                        if w:
                            H += C * w * pair_op(S[a], i, S[b], j, N)
            else:
                H += C * (0.5 * (pair_op(SX, i, SX, j, N) + pair_op(SY, i, SY, j, N)) - pair_op(SZ, i, SZ, j, N))
    return H


def pair_op(A, i, B, j, N):
    """A 作用在第 i 顆、B 作用在第 j 顆的算符（直接做 Kronecker 積，不做矩陣乘法）。"""
    return reduce(np.kron, [A if k == i else (B if k == j else I3) for k in range(N)])


def psi0(N):
    e0 = np.array([0, 1, 0], complex)
    return reduce(np.kron, [e0] * N)


def jz_total(N):
    return sum(site_op(SZ, i, N) for i in range(N))


def evolve_pure(H, psi, ts):
    """對角化 H，回傳 ts 各時刻的態（列）。"""
    w, V = eigh(H)
    c = V.conj().T @ psi
    return np.array([V @ (np.exp(-1j * w * t) * c) for t in ts])


def dephasing_matrix(N, gamma):
    """L_i = S_z^{(i)} 的去相位在計算基底是逐元素乘：dρ_ab/dt = −(γ/2) Σ_i (m_a^i − m_b^i)² ρ_ab。"""
    m = np.array([np.diag(site_op(SZ, i, N)).real for i in range(N)])
    dmat = np.zeros((3 ** N, 3 ** N))
    for row in m:
        dmat += (row[:, None] - row[None, :]) ** 2
    return -0.5 * gamma * dmat


def evolve_rho(H, N, gamma, ts, dt=DT, rho0=None):
    """主方程 (9)(10)，L_i = S_z：Strang 分裂（半步去相位 → 精確么正一步 → 半步去相位），每步 dt。
    回傳 ts 各時刻的 ρ。ts 必須是 dt 的整數倍。"""
    rho = np.outer(psi0(N), psi0(N).conj()) if rho0 is None else rho0.copy()
    U = expm(-1j * H * dt)
    Ud = U.conj().T
    half = np.exp(dephasing_matrix(N, gamma) * dt / 2)
    out = []
    step = 0
    for T in ts:
        n_target = int(round(T / dt))
        while step < n_target:
            rho = half * (U @ (half * rho) @ Ud)
            step += 1
        out.append(rho.copy())
    return out


def evolve_rho_rk4(H, N, gamma, T, h=1e-4):
    """第二法：直接 RK4 積分主方程（慢，只給 check 用）。"""
    rho = np.outer(psi0(N), psi0(N).conj())
    deph = dephasing_matrix(N, gamma)
    f = lambda r: -1j * (H @ r - r @ H) + deph * r
    for _ in range(int(round(T / h))):
        k1 = f(rho); k2 = f(rho + h / 2 * k1); k3 = f(rho + h / 2 * k2); k4 = f(rho + h * k3)
        rho = rho + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return rho


def rabi_curve(ts, preset="eq", omega_mult=1.0):
    """單顆 NV 從 |0⟩ 出發的 ⟨S_z⟩(t) 與三個布居。"""
    ps = evolve_pure(single_h(preset, omega_mult), psi0(1), ts)
    pops = np.abs(ps) ** 2
    return pops @ np.array([1.0, 0.0, -1.0]), pops


def rabi_transfer_time(preset="eq", omega_mult=1.0):
    """二能階近似下完全翻到 |−1⟩ 的時間 π/Ω_R，Ω_R = 2 · c Ω / √2 = √2 c Ω。"""
    c = PRESETS[preset]["c"]
    return math.pi / (math.sqrt(2) * c * OMEGA * omega_mult)


def lab_frame_check(T=0.5, h=4e-6):
    """式 (1)（實驗室座標，含 cos ωt 驅動）直接積分，比較 (3)（c = 1/2）的 |−1⟩ 布居。
    為了步長穩定，在 H0 = D S_z² + b S_z 的交互作用繪景裡用 RK4（H0 是對角的，精確處理）；布居與繪景無關。
    回傳 (|−1⟩ 布居的最大差, 末時刻差)。"""
    w = D_ZFS - B_Z
    e0 = np.real(np.diag(D_ZFS * SZ @ SZ + B_Z * SZ))
    dE = e0[:, None] - e0[None, :]

    def f(t, p):
        return -1j * ((OMEGA * math.cos(w * t) * np.exp(1j * dE * t) * SX) @ p)
    p = np.array([0, 1, 0], complex)
    t = 0.0
    n = int(round(T / h))
    ts = np.linspace(0, T, 11)
    rot = rabi_curve(ts, "eq")[1][:, 2]
    lab = []
    k = 0
    for i in range(n + 1):
        if k < len(ts) and abs(t - ts[k]) < h / 2:
            lab.append(abs(p[2]) ** 2); k += 1
        if i == n:
            break
        k1 = f(t, p); k2 = f(t + h / 2, p + h / 2 * k1); k3 = f(t + h / 2, p + h / 2 * k2); k4 = f(t + h, p + h * k3)
        p = p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    lab = np.array(lab)
    return float(np.max(np.abs(lab - rot))), float(abs(lab[-1] - rot[-1]))


# ====================================================================== 張量網路：SVD、MPS、MPDO、opEE、截斷
def _chain_matrix(x, N, d, cut):
    """把長度 d^N 的向量排成 (d^cut, d^(N−cut)) 的矩陣（左半 × 右半）。"""
    return x.reshape(d ** cut, d ** (N - cut))


def vectorize_rho(rho, N, d=3):
    """|ρ⟩⟩：每個位置的 (i, i') 合併成一個 d² 維指標（式 (8)），回傳長度 d^(2N) 的向量。"""
    R = rho.reshape([d] * N + [d] * N)
    perm = [k for p in range(N) for k in (p, N + p)]
    return R.transpose(perm).reshape(-1)


def unvectorize_rho(v, N, d=3):
    R = v.reshape([d] * (2 * N))
    perm = list(range(0, 2 * N, 2)) + list(range(1, 2 * N, 2))
    return R.transpose(perm).reshape(d ** N, d ** N)


def bond_svals(x, N, d, cut):
    return np.linalg.svd(_chain_matrix(x, N, d, cut), compute_uv=False)


def mps_svals(psi, N, d=3):
    """純態每條鍵的 Schmidt 係數（奇異值），list 長度 N−1。"""
    return [bond_svals(psi, N, d, c) for c in range(1, N)]


def mpdo_svals(rho, N, d=3):
    v = vectorize_rho(rho, N, d)
    return [bond_svals(v, N, d * d, c) for c in range(1, N)]


def opee(rho, N, d=3, cut=None, normalize=True):
    """式 (12)：S_op = −Σ λ² log₂ λ²，λ 是 |ρ⟩⟩ 在中間鍵的奇異值。normalize=True 時先除以 Σλ² = Tr ρ²（混態才有差）。"""
    cut = N // 2 if cut is None else cut
    s = bond_svals(vectorize_rho(rho, N, d), N, d * d, cut)
    p = s ** 2
    if normalize:
        p = p / p.sum()
    p = p[p > 1e-15]
    return float(-(p * np.log2(p)).sum())


def ent_entropy(psi, N, d=3, cut=None):
    """純態的糾纏熵（log₂），式 (A1)。"""
    cut = N // 2 if cut is None else cut
    s = bond_svals(psi, N, d, cut)
    p = s ** 2
    p = p[p > 1e-15]
    return float(-(p * np.log2(p)).sum())


def to_mps(x, N, d, chi=None):
    """左正交 MPS（逐步 SVD）；chi 給定時每條鍵只留 chi 個奇異值。回傳 (張量 list, 每條鍵被截掉的奇異值 list)。"""
    tensors, dropped = [], []
    rest = x.reshape(1, -1)
    left = 1
    for n in range(N - 1):
        M = rest.reshape(left * d, -1)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        keep = len(s) if chi is None else min(chi, len(s))
        dropped.append(s[keep:])
        tensors.append(U[:, :keep].reshape(left, d, keep))
        rest = (s[:keep, None] * Vh[:keep])
        left = keep
    tensors.append(rest.reshape(left, d, 1))
    return tensors, dropped


def from_mps(tensors):
    x = tensors[0]
    for A in tensors[1:]:
        x = np.tensordot(x, A, axes=([x.ndim - 1], [0]))
    return x.reshape(-1)


def truncate_chain(x, N, d, chi):
    """每條鍵只留 chi 個奇異值後重建的向量，與 (11) 的 ε = √(Σ 被截掉的 s²)（所有鍵合計）。"""
    T, dropped = to_mps(x, N, d, chi)
    eps = math.sqrt(sum(float((s ** 2).sum()) for s in dropped))
    return from_mps(T), eps


def truncation_error(rho, N, chi, d=3):
    """MPDO 每條鍵截到 chi：回傳 (相對 Frobenius 誤差 ‖ρ−ρ_χ‖/‖ρ‖, ⟨S_z⟩/N 的誤差, ε 式 (11) 除以 ‖ρ‖)。"""
    v = vectorize_rho(rho, N, d)
    vt, eps = truncate_chain(v, N, d * d, chi)
    rt = unvectorize_rho(vt, N, d)
    nrm = np.linalg.norm(rho)
    J = jz_total(N)
    sz = np.trace(rho @ J).real / N
    szt = (np.trace(rt @ J) / np.trace(rt)).real / N
    return float(np.linalg.norm(rho - rt) / nrm), float(abs(sz - szt)), eps / float(nrm)


def max_bond(N, d):
    """中間鍵的最大可能維度 d^(N//2)。"""
    return d ** (N // 2)


# ====================================================================== QFI
def qfi(rho, J):
    """式 (13)：F_Q = 2 Σ_{kl} (p_k − p_l)² / (p_k + p_l) |⟨k|J|l⟩|²（ρ 對生成元 J 的 QFI）。"""
    p, V = eigh(rho)
    Jt = V.conj().T @ J @ V
    P = p[:, None] + p[None, :]
    Dm = (p[:, None] - p[None, :]) ** 2
    mask = P > 1e-12
    return float(2 * np.sum(Dm[mask] / P[mask] * np.abs(Jt[mask]) ** 2))


def qfi_pure(psi, J):
    m1 = np.real(psi.conj() @ J @ psi)
    m2 = np.real(psi.conj() @ J @ J @ psi)
    return float(4 * (m2 - m1 ** 2))


def sld(rho, J):
    """式 (14) 的 SLD：∂ρ = −i[J, ρ]，在 ρ 的本徵基底 L_kl = 2 (∂ρ)_kl / (p_k + p_l)。"""
    p, V = eigh(rho)
    drho = -1j * (J @ rho - rho @ J)
    dt = V.conj().T @ drho @ V
    P = p[:, None] + p[None, :]
    Lt = np.where(P > 1e-12, 2 * dt / np.where(P > 1e-12, P, 1), 0)
    return V @ Lt @ V.conj().T, drho


def qfi_variational(rho, J, L):
    """式 (15) 方括號裡的量：2 Tr(ρ' L) − Tr(ρ L²)；L = SLD 時等於 F_Q，其他 L 都比較小。"""
    drho = -1j * (J @ rho - rho @ J)
    return float(np.real(2 * np.trace(drho @ L) - np.trace(rho @ L @ L)))


def ghz_qfi(N):
    """(|0…0⟩ + |−1…−1⟩)/√2 對 J_z 的 QFI（= N²，Heisenberg 極限）與每顆等量疊加的乘積態（= N，SQL）。"""
    e0 = np.array([0, 1, 0], complex); em = np.array([0, 0, 1], complex)
    ghz = (reduce(np.kron, [e0] * N) + reduce(np.kron, [em] * N)) / math.sqrt(2)
    prod = reduce(np.kron, [(e0 + em) / math.sqrt(2)] * N)
    J = jz_total(N)
    return qfi_pure(ghz, J), qfi_pure(prod, J)


# ====================================================================== 資料（make_data.py 產生，場景讀）
def compute_data(verbose=True):
    """產生場景要用的全部曲線（約 1–2 分鐘）。"""
    import time
    t0 = time.time()
    out = {}
    tR = np.linspace(0, 1.0, 401)
    for pre in ("eq", "paper"):
        sz, pops = rabi_curve(tR, pre)
        out[f"rabi_t"] = tR
        out[f"rabi_sz_{pre}"] = sz
        out[f"rabi_pops_{pre}"] = pops
    tQ = np.arange(0, 201) * DT                 # 0–0.2 μs，每 1 ns
    out["t"] = tQ
    out["r_list"] = np.array(R_LIST)
    # 純態（γ = 0）：QFI（N = 2,3,4，Ω 與 2Ω）、opEE（N = 4）、⟨S_z⟩/N、中間鍵奇異值
    for N in (2, 3, 4):
        J = jz_total(N)
        for om in (1, 2):
            F = []
            for r in R_LIST:
                ps = evolve_pure(hamiltonian(N, r, "paper", om), psi0(N), tQ)
                F.append([qfi_pure(p, J) for p in ps])
                if N == 4 and om == 1:
                    out.setdefault("opee4", []).append([2 * ent_entropy(p, N) for p in ps])
                    out.setdefault("sz4", []).append([np.real(p.conj() @ J @ p) / N for p in ps])
            out[f"qfi{N}_{om}"] = np.array(F)
    out["opee4"] = np.array(out["opee4"]); out["sz4"] = np.array(out["sz4"])
    # N = 7 純態：中間鍵 Schmidt 譜（r = 4.0 與 2.0，t = 0.15 μs）、opEE(t)
    N7 = 7
    t7 = np.arange(0, 201, 5) * DT
    for r in (4.0, 2.0, 1.5):
        ps = evolve_pure(hamiltonian(N7, r, "paper"), psi0(N7), t7)
        out[f"opee7_r{r}"] = np.array([2 * ent_entropy(p, N7) for p in ps])
        out[f"svals7_r{r}"] = bond_svals(ps[30], N7, 3, 3)      # t = 0.15 μs
    out["t7"] = t7
    # 耗散（N = 4，r = 2.0、1.5，γ = 0、1、5）：opEE（除以純度／不除）、純度、⟨S_z⟩/N、截斷誤差
    N = 4
    J = jz_total(N)
    chis = np.arange(1, 82)
    out["chis"] = chis
    tD = np.arange(0, 201, 2) * DT
    out["tD"] = tD
    for r in (2.0, 1.5):
        H = hamiltonian(N, r, "paper")
        for g in (0, 1, 5):
            rs = evolve_rho(H, N, g, tD)
            key = f"r{r}_g{g}"
            out[f"opeeD_{key}"] = np.array([opee(x, N) for x in rs])
            out[f"opeeDraw_{key}"] = np.array([opee(x, N, normalize=False) for x in rs])
            out[f"pur_{key}"] = np.array([np.trace(x @ x).real for x in rs])
            out[f"szD_{key}"] = np.array([np.trace(x @ J).real / N for x in rs])
            out[f"qfiD_{key}"] = np.array([qfi(x, J) for x in rs])
            last = rs[-1]
            errs = np.array([truncation_error(last, N, c)[0] for c in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 81)])
            out[f"trunc_{key}"] = errs
            out[f"svD_{key}"] = bond_svals(vectorize_rho(last, N), N, 9, 2)
    out["trunc_chis"] = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 81])
    out.update(compute_truncation())
    if verbose:
        print(f"compute_data：{time.time() - t0:.1f} s")
    return out


TRUNC_CHIS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 81)


def compute_truncation():
    """截斷誤差（t = 0.2 μs、N = 4 的 MPDO 每條鍵截到 χ）：
        truncA_r{r}_g{g}  絕對誤差 ‖ρ − ρ_χ‖_F（γ = 0、1、5；r = 2.0、1.5）
        truncSz_r{r}_g{g} ⟨S_z⟩/N 的誤差
        trunc4_g0         γ = 0、六個 r 的相對誤差，shape (6, 13)
    相對誤差除以 ‖ρ‖ = √Tr ρ²；混態的 ‖ρ‖ 比較小，所以耗散的好處要看絕對誤差。"""
    N = 4
    out = {}
    for r in (2.0, 1.5):
        H = hamiltonian(N, r, "paper")
        for g in (0, 1, 5):
            rho = evolve_rho(H, N, g, [0.2])[0]
            e = np.array([truncation_error(rho, N, c) for c in TRUNC_CHIS])
            nrm = float(np.linalg.norm(rho))
            out[f"truncA_r{r}_g{g}"] = e[:, 0] * nrm
            out[f"truncSz_r{r}_g{g}"] = e[:, 1]
    rows = []
    for r in R_LIST:
        p = evolve_pure(hamiltonian(N, r, "paper"), psi0(N), [0.2])[0]
        rho = np.outer(p, p.conj())
        rows.append([truncation_error(rho, N, c)[0] for c in TRUNC_CHIS])
    out["trunc4_g0"] = np.array(rows)
    return out


def update_data(path=DATA):
    """只重算 compute_truncation() 的部分，併進現有的 npz（不重跑 N = 7）。"""
    z = np.load(path)
    d = {k: z[k] for k in z.files}
    z.close()
    d.update(compute_truncation())
    np.savez_compressed(path, **d)
    _CACHE.clear()
    return path


def save_data(path=DATA):
    d = compute_data()
    path.parent.mkdir(exist_ok=True)
    np.savez_compressed(path, **d)
    return path


_CACHE = {}


def load_data(path=DATA):
    if "d" not in _CACHE:
        z = np.load(path)
        _CACHE["d"] = {k: z[k] for k in z.files}
    return _CACHE["d"]


# ====================================================================== 摘要與自我測試
def summary():
    S = {
        "J0": j0_mhz_nm3(), "q": q_factor(), "magic": magic_angle(),
        "C": {r: c_dip(r) for r in (0.5, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0)},
        "Bz_mT": b_field_mT(),
        "t_flip_eq": rabi_transfer_time("eq"), "t_flip_paper": rabi_transfer_time("paper"),
        "dim": {N: (3 ** N, 9 ** N) for N in (1, 2, 4, 7, 10, 20)},
        "ghz": {N: ghz_qfi(N) for N in (2, 3, 4)},
    }
    return S


def _sage_json():
    for p in (HERE.parent / "sage_check" / "nv_core_sage.json",
              HERE / "sage_check" / "nv_core_sage.json"):
        if p.exists():
            return json.loads(p.read_text(encoding="utf-8"))
    return None


def check(verbose=True):
    ok = []

    def A(cond, msg):
        ok.append(bool(cond))
        if verbose and not cond:
            print("FAIL:", msg)
        assert cond, msg

    # 自旋 1：對易關係、S² = 2
    A(np.allclose(SX @ SY - SY @ SX, 1j * SZ), "[Sx,Sy]=iSz")
    A(np.allclose(SX @ SX + SY @ SY + SZ @ SZ, 2 * I3), "S²=s(s+1)=2")
    # J0：常數算 vs 論文 52
    j0 = j0_mhz_nm3()
    A(abs(j0 - 51.92) < 0.01 and abs(j0 / J0_PAPER - 1) < 0.002, f"J0={j0}")
    # q：向量內積 vs 角度
    th = math.acos(2 / math.sqrt(6))
    A(abs(q_factor() - 1) < 1e-12 and abs(3 * math.cos(th) ** 2 - 1 - 1) < 1e-12, "q=1")
    A(abs(q_factor(direction=(1, 1, 1))) - 2 < 1e-12 and abs(q_factor(direction=(1, -1, 0)) + 1) < 1e-12, "q 端點")
    A(abs(magic_angle() - 54.7356) < 1e-3, "magic angle")
    # C_dip：論文 r = 1.5 → 15.41
    A(abs(c_dip(1.5) - 15.41) < 0.005 and abs(c_dip(2.0) - 6.5) < 1e-12, "C_dip")
    # B_z
    A(abs(b_field_mT() - 7.2698) < 1e-3, "Bz")
    # 能階：解析 vs 對角化
    ev = np.sort(np.linalg.eigvalsh(D_ZFS * SZ @ SZ + B_Z * SZ))
    A(np.allclose(ev, np.sort(levels_lab(B_Z))), "lab levels")
    # Rabi：模擬的翻轉時間 vs π/(√2 c Ω)
    for pre in ("eq", "paper"):
        ts = np.linspace(0, 1.5 * rabi_transfer_time(pre), 20001)     # 只看第一次翻轉
        sz, _ = rabi_curve(ts, pre)
        A(abs(ts[np.argmin(sz)] - rabi_transfer_time(pre)) < 2e-3, f"rabi {pre}")
    A(abs(rabi_transfer_time("eq") - 0.35355) < 1e-4 and abs(rabi_transfer_time("paper") - 0.17678) < 1e-4, "t_flip")
    # (3) 是 (1) 的 RWA
    dmax, _ = lab_frame_check()
    A(dmax < 0.01, f"RWA {dmax}")
    # 演化：對角化 vs expm
    H = hamiltonian(3, 2.0, "paper")
    p1 = evolve_pure(H, psi0(3), [0.137])[0]
    p2 = expm(-1j * H * 0.137) @ psi0(3)
    A(np.allclose(p1, p2, atol=1e-10), "evolve_pure")
    A(np.allclose(H, H.conj().T), "H hermitian")
    # 長程：N = 3 時第 1、3 顆的作用是最近鄰的 1/8
    H2 = hamiltonian(2, 2.0, "eq", 0) - sum(site_op(single_h("eq", 0), i, 2) for i in range(2))
    H3 = hamiltonian(3, 1.0, "eq", 0)
    A(abs(np.max(np.abs(H2)) - TWO_PI * c_dip(2.0)) < 1e-9, "pair C")
    # 分裂法 vs RK4（N = 2，γ = 5）
    H = hamiltonian(2, 1.5, "paper")
    ra = evolve_rho(H, 2, 5.0, [0.05])[0]
    rb = evolve_rho_rk4(H, 2, 5.0, 0.05)
    A(np.max(np.abs(ra - rb)) < 2e-3, f"split vs rk4 {np.max(np.abs(ra - rb))}")
    A(abs(np.trace(ra) - 1) < 1e-10 and np.allclose(ra, ra.conj().T), "trace/hermitian")
    # γ = 0 時分裂法 = 純態
    rr = evolve_rho(H, 2, 0.0, [0.05])[0]
    pp = evolve_pure(H, psi0(2), [0.05])[0]
    A(np.allclose(rr, np.outer(pp, pp.conj()), atol=1e-10), "rho vs pure")
    # opEE = 2S（隨機純態與演化後的態）
    rng = np.random.default_rng(3)
    psi = rng.normal(size=81) + 1j * rng.normal(size=81); psi /= np.linalg.norm(psi)
    A(abs(opee(np.outer(psi, psi.conj()), 4) - 2 * ent_entropy(psi, 4)) < 1e-9, "opEE=2S random")
    pe = evolve_pure(hamiltonian(4, 2.0, "paper"), psi0(4), [0.1])[0]
    A(abs(opee(np.outer(pe, pe.conj()), 4) - 2 * ent_entropy(pe, 4)) < 1e-9, "opEE=2S evolved")
    # MPS：不截斷時重建精確；截斷誤差 = ε（單一切口時 Eckart–Young）
    T, _ = to_mps(psi, 4, 3)
    A(np.allclose(from_mps(T), psi), "MPS exact")
    s = bond_svals(psi, 4, 3, 2)
    M = psi.reshape(9, 9); U, sv, Vh = np.linalg.svd(M)
    M2 = (U[:, :3] * sv[:3]) @ Vh[:3]
    A(abs(np.linalg.norm(M - M2) - math.sqrt((s[3:] ** 2).sum())) < 1e-12, "Eckart-Young")
    xt, eps = truncate_chain(psi, 4, 3, 2)
    A(np.linalg.norm(psi - xt) <= eps + 1e-12, "ε bounds the error")
    # QFI：特徵分解 vs 4 Var；SLD 滿足 (14)；變分 (15)
    J = jz_total(4)
    rho = np.outer(pe, pe.conj())
    A(abs(qfi(rho, J) - qfi_pure(pe, J)) < 1e-8, "QFI pure")
    rd = evolve_rho(hamiltonian(2, 2.0, "paper"), 2, 1.0, [0.1])[0]
    J2 = jz_total(2)
    L, drho = sld(rd, J2)
    A(np.allclose(0.5 * (L @ rd + rd @ L), drho, atol=1e-9), "SLD eq (14)")
    F = qfi(rd, J2)
    A(abs(np.trace(rd @ L @ L).real - F) < 1e-8, "F = Tr ρL² (13)")
    A(abs(qfi_variational(rd, J2, L) - F) < 1e-8, "variational max (15)")
    for _ in range(5):
        X = rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9)); X = (X + X.conj().T) / 2
        A(qfi_variational(rd, J2, L + 0.3 * X) < F, "variational upper")
    # GHZ = N²、乘積 = N
    for N in (2, 3, 4):
        g, pr = ghz_qfi(N)
        A(abs(g - N * N) < 1e-9 and abs(pr - N) < 1e-9, "GHZ/SQL")
    # 論文圖校準的數字（docstring 引用）
    tq = np.arange(0, 201) * DT
    for (N, r, val, tpk) in ((2, 4.0, 2.00, 0.089), (2, 1.5, 1.28, 0.078)):
        Jn = jz_total(N)
        Fs = np.array([qfi_pure(p, Jn) for p in evolve_pure(hamiltonian(N, r, "paper"), psi0(N), tq)])
        A(abs(Fs.max() - val) < 0.01 and abs(tq[Fs.argmax()] - tpk) < 0.0015, f"paper fig9 N{N} r{r}: {Fs.max()} {tq[Fs.argmax()]}")
    pe4 = evolve_pure(hamiltonian(4, 2.5, "paper"), psi0(4), [0.2])[0]
    A(abs(2 * ent_entropy(pe4, 4) - 1.25) < 0.01, "paper fig8 r2.5")
    # Sage
    sj = _sage_json()
    if sj is not None:
        A(abs(sj["J0_MHz_nm3"] - j0) < 1e-9, "sage J0")
        A(sj["q"] == 1 and abs(sj["magic_deg"] - magic_angle()) < 1e-9, "sage q, magic")
        for r, v in sj["C_dip"].items():
            A(abs(v - c_dip(float(r))) < 1e-12, f"sage C {r}")
        A(np.allclose(np.array(sj["lab_levels_over_2pi"]), levels_lab(B_Z) / TWO_PI), "sage levels")
        for N, v in sj["ghz"].items():
            A(abs(v[0] - ghz_qfi(int(N))[0]) < 1e-9 and abs(v[1] - ghz_qfi(int(N))[1]) < 1e-9, "sage ghz")
        A(abs(sj["opee_ratio"] - 2) < 1e-12, "sage opEE=2S")
        A(abs(sj["rabi_flip_eq"] - rabi_transfer_time("eq")) < 1e-12, "sage rabi")
        A(abs(sj["rabi_pop_eq_at_0.1"] - rabi_curve(np.array([0.1]), "eq")[1][0, 2]) < 2e-4, "sage rabi pop")
        A(abs(sj["qfi_single_max"] - 1) < 1e-12, "sage qfi single")
    if verbose:
        print(f"nv_core.check：{len(ok)} 項全部通過；Sage 對照 {'有' if sj else '沒有'}")
    return all(ok), sj is not None


if __name__ == "__main__":
    import sys
    if "--data" in sys.argv:
        print(save_data())
    elif "--update" in sys.argv:
        print(update_data())
    else:
        check()
        for k, v in summary().items():
            print(k, v)
