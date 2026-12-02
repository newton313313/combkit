# 由 combkit/tools/sync_from_etudiant_art.py 從 art/landauart 的 codes/landau_forms.py 複製；請改那份再同步。
"""
landau_forms.py —— landauart（磁場裡的量子，etudiant／landau_qhe 的 16 張桌布）的數學。

（相對路徑以 manim\\projects\\art\\landauart\\codes\\ 為基準。）
來源：Tong《Solid State Physics》第 1 章「Particle in a Magnetic Field」，研究生的導讀與 20 支演示；
子計畫的數學模組 combkit.landau（＝ etudiant\\topics\\landau_qhe\\codes\\utils\\landau.py，已和 SageMath 對照）。
本檔新增的計算：E×B 漂移的擺線族、Hofstadter 蝴蝶（Harper 矩陣的能帶、Diophantine 能隙標記、Streda 公式）、
最低能階的三角格點零點、任意方向磁場的自旋進動、n = 1..4 的 Zeeman 重數。新的計算和 SageMath 對照（sage_check\\landau_forms_sage.py
→ landau_forms_sage.json；check() 讀 json，平常不需要 Sage）。

單位：ħ = m = q = 1（ω_B = B、l_B = 1/√B、Φ₀ = 2π），GaAs 與 Zeeman 用 SI（meV、T）。

API
  L                                   combkit.landau（子計畫的模組，函式見它的 docstring）
  §1 古典
    FAN_SPEEDS、FAN_HEADINGS、FAN_TIMES   01：12 個速率 j/12、兩個出發方向 ±π/2、23 個時刻 2πk/24
    fan_orbit(v, heading, n)          從原點出發的迴旋圓（L.cyclotron，B = 1，一個週期）
    fan_points(t)                     時刻 t 所有粒子的位置 (2, 12, 2)；isochrone_angle(heading, t) = heading − t/2（同一時刻共線）
    TONG_XYR、momentum_arrows(n)      02：Tong (1.4) 的軌道 X = 0.8、Y = 0.3、R = 1 上 n 點的 (位置, mẋ, p_Landau, p_sym)
    EXB、exb_orbit(rho, y0, t)        03：E = E ŷ、B = B ẑ；相對漂移的速率比 ρ = |v₀ − v_d|/v_d 的擺線（解析）；exb_ode（數值，第二種算法）
    exb_guiding(rho, y0)              導引中心的高度 y₀ + ρ v_d/B；正則動量 p_x = ẋ − By 守恆
  §2 Landau 規範
    HERM_NS、HERM_KS                  04：n = 0..4、k_y = −3..3（13 個）
  §3 長條與蝴蝶
    STRIP_M、strip_field(m, x, y)     05：m = 1, 3, 9, 41 條長條的 |ψ|²（矩陣乘法版；L.strip_sum 是第二種算法）
    harper(p, q, kx, ky)              Harper 矩陣（跳躍 1，磁通 α = p/q 每格）；harper_bands(p, q)：q 個能帶 [lo, hi]
    gap_chern(p, q)                   能隙 r = 1..q−1 的 t_r（r = q s_r + p t_r，|t_r| ≤ q/2；TKNN）
    BUTTERFLY_Q、butterfly()          06：α = j/499（499 是質數）的能帶（data\\butterfly_Q499.npz 快取）
  §4 對稱規範
    RING_MMAX = 30                    07：M = 0..30 的圓環；ring_of(r) = ⌊r²/2⌋（|ψ_M|² 最大的那個 M）
    hex_zeros(shells)、sunflower_zeros(N)   08：37 個零點：三角格點（每格面積 2π l_B²，「晶體」）與向日葵螺旋 r_k = √(2k+1)（「液體」）
    lll_log_amp_phase(zeros, X, Y)    Π(w − a_j) e^{−|w|²/4} 的 (log|ψ|, arg ψ)
  §5 量子霍爾
    HALL_GAMMAS                       10：示意模型的六個展寬 γ（L.qhe_toy）；hall_curves()（lru_cache）
  §6 AB
    FLUX_LOOPS                        11：四種封閉曲線與它們的 s；AB_NS = −2..4
  §7 磁單極
    CONE_BS、cone_chi(b)              14：最近距離 b 的電荷（κ = −2√2、v = 1）在半頂角 χ 的圓錐上：cos χ = |κ|/√(b²v² + κ²)
    cone_turns(b) = √(b²+κ²)/(2b)     全程繞軸的圈數（π / sin χ 弧度）
    cone_traj(b)                      L.monopole_traj，積分到 r = CONE_RS·b（4.2 b；畫面以各自的 b 為長度單位）
  §8 自旋
    SPIN_BETAS、SPIN_THETAS           15：磁場傾角 β（在 xz 平面）與自旋的起始傾角
    precess_axis(nvec, s0, w, t)      Rodrigues：ds/dt = ω n × s；precess_axis_expm（2×2 矩陣指數，第二種算法）
    zeeman_mult_n(n)                  16：氫第 n 層（l < n、m_l、m_s）的 m_l + 2m_s 重數；zeeman_mult_poly（生成多項式，第二種算法）
  check()                             每個上畫面的數字兩種以上算法核對；讀 sage_check\\landau_forms_sage.json
"""
from __future__ import annotations

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, special

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
import combkit.landau as L  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "cache"
SAGE_JSON = HERE / "sage_check" / "landau_forms_sage.json"
TWO_PI = 2 * math.pi

# =================================================================== §1 古典
FAN_SPEEDS = tuple(j / 12 for j in range(1, 13))
FAN_HEADINGS = (math.pi / 2, -math.pi / 2)
FAN_TIMES = tuple(TWO_PI * k / 24 for k in range(1, 24))


def fan_orbit(v, heading, n=721):
    t = np.linspace(0, TWO_PI, n)
    x, y, _, _ = L.cyclotron(t, v, 1.0, (0.0, 0.0), heading)
    return np.column_stack([x, y])


def fan_points(t):
    out = np.zeros((len(FAN_HEADINGS), len(FAN_SPEEDS), 2))
    for i, h in enumerate(FAN_HEADINGS):
        for j, v in enumerate(FAN_SPEEDS):
            x, y, _, _ = L.cyclotron(np.array([t]), v, 1.0, (0.0, 0.0), h)
            out[i, j] = x[0], y[0]
    return out


def isochrone_angle(heading, t):
    """同一時刻、同一出發方向的粒子都在從原點出發、角度 heading − t/2 的射線上（圓周角定理）。"""
    return heading - t / 2


TONG_XYR = (0.8, 0.3, 1.0)


def momentum_arrows(n=24):
    """Tong (1.4) 的軌道上 n 個等時點：回傳 (P, mẋ, p_Landau, p_sym)，各 (n, 2)。"""
    X, Y, R = TONG_XYR
    t = np.arange(n) / n * TWO_PI
    x, y, vx, vy = L.tong_orbit(t, X, Y, R, 1.0)
    pl = np.column_stack(L.canonical_p(x, y, vx, vy, 1.0, "landau"))
    ps = np.column_stack(L.canonical_p(x, y, vx, vy, 1.0, "sym"))
    return np.column_stack([x, y]), np.column_stack([vx, vy]), pl, ps


EXB = dict(E=1.0, B=1.0, rhos=(0.0, 0.2, 0.45, 0.7, 1.0, 1.4, 1.9, 2.5), periods=6, gap=0.7)


def exb_orbit(rho, y0, t, E=EXB["E"], B=EXB["B"]):
    """ẍ = Bẏ、ÿ = E − Bẋ（E 沿 +y、B 出紙面），起點 (0, y0)、初速 (v_d(1 − ρ), 0)，v_d = E/B。
    相對漂移的速度 (−ρ v_d, 0) 以 ω = B 順時針轉：x = v_d t − ρ v_d sin(Bt)/B、y = y0 + ρ v_d (1 − cos Bt)/B。"""
    t = np.asarray(t, float)
    vd = E / B
    x = vd * t - rho * vd * np.sin(B * t) / B
    y = y0 + rho * vd * (1 - np.cos(B * t)) / B
    return x, y, vd - rho * vd * np.cos(B * t), rho * vd * np.sin(B * t)


def exb_ode(rho, y0, t, E=EXB["E"], B=EXB["B"]):
    t = np.asarray(t, float)
    vd = E / B
    sol = integrate.solve_ivp(lambda _, u: [u[2], u[3], B * u[3], E - B * u[2]], (t[0], t[-1]),
                              [0.0, y0, vd * (1 - rho), 0.0], t_eval=t, method="DOP853", rtol=1e-12, atol=1e-12)
    return sol.y


def exb_guiding(rho, y0, E=EXB["E"], B=EXB["B"]):
    return y0 + rho * (E / B) / B


def exb_rows():
    """03 的列：由下往上，每列 (ρ, y0)；列高 2ρ v_d/B，列間距 gap。"""
    rows, y = [], 0.0
    for rho in EXB["rhos"]:
        rows.append((rho, y))
        y += 2 * rho * EXB["E"] / EXB["B"] ** 2 + EXB["gap"]
    return rows


# =================================================================== §2 Landau 規範
HERM_NS = tuple(range(5))
HERM_KS = tuple(np.linspace(-3, 3, 13))


# =================================================================== §3 長條、Hofstadter 蝴蝶
STRIP_M = (1, 3, 9, 41)


def strip_field(m, x, y):
    """Σ_k w_k e^{iky} φ₀(x − k)：x (nx,)、y (ny,) → (nx, ny) 的 |ψ|²（外積＋矩陣乘法）。"""
    ks, w = L.strip_demo(m)
    Phi = np.stack([L.landau_psi(0, k, x) for k in ks], 1)                 # (nx, K)
    Ey = np.exp(1j * np.outer(ks, y)) * np.asarray(w)[:, None]              # (K, ny)
    return np.abs(Phi @ Ey) ** 2


def harper(p, q, kx=0.0, ky=0.0):
    """ψ_{m+1} + ψ_{m−1} + 2cos(2π α m + k_y) ψ_m = E ψ_m，α = p/q，ψ_{m+q} = e^{i q k_x} ψ_m（q×q）。"""
    m = np.arange(q)
    H = np.diag(2 * np.cos(TWO_PI * p * m / q + ky)).astype(complex)
    for j in range(q - 1):
        H[j + 1, j] += 1
        H[j, j + 1] += 1
    ph = np.exp(1j * q * kx)
    H[q - 1, 0] += ph
    H[0, q - 1] += np.conj(ph)
    return H


def harper_bands(p, q):
    """Chambers：det(E − H(k)) = P(E) − 2(cos q k_x + cos q k_y)（差一個號），所以能帶的兩端在 k = (0, 0) 與 (π/q, π/q)。"""
    e0 = linalg.eigvalsh(harper(p, q, 0.0, 0.0).real if q > 2 else harper(p, q, 0.0, 0.0))
    e1 = linalg.eigvalsh(harper(p, q, math.pi / q, math.pi / q).real if q > 2 else harper(p, q, math.pi / q, math.pi / q))
    return np.minimum(e0, e1), np.maximum(e0, e1)


def gap_chern(p, q):
    """能隙 r（下面有 r 個能帶）的 t_r：r ≡ p t (mod q)、|t| ≤ q/2（q 偶數、r = q/2 的能隙閉合，回傳 0）。"""
    inv = pow(p, -1, q) if q > 1 else 0
    out = np.zeros(q + 1, int)
    for r in range(1, q):
        t = (r * inv) % q
        if 2 * t > q:
            t -= q
        if q % 2 == 0 and r == q // 2:
            t = 0
        out[r] = t
    return out


BUTTERFLY_Q = 499


def _butterfly_compute(Q=BUTTERFLY_Q):
    lo = np.zeros((Q + 1, Q))
    hi = np.zeros((Q + 1, Q))
    half = (Q - 1) // 2
    for j in range(1, half + 1):
        lo[j], hi[j] = harper_bands(j, Q)
        lo[Q - j], hi[Q - j] = lo[j], hi[j]               # α ↔ 1 − α 的能譜相同
    return lo, hi


@lru_cache(maxsize=None)
def butterfly(Q=BUTTERFLY_Q):
    """回傳 (lo, hi, t)：(Q+1, Q) 的能帶兩端（列 j 是 α = j/Q；列 0、Q 不用）與 (Q+1, Q+1) 的能隙標記 t。"""
    f = DATA / f"butterfly_Q{Q}.npz"
    if f.exists():
        z = np.load(f)
        lo, hi = z["lo"], z["hi"]
    else:
        lo, hi = _butterfly_compute(Q)
        DATA.mkdir(exist_ok=True)
        np.savez_compressed(f, lo=lo, hi=hi)
    t = np.zeros((Q + 1, Q + 1), int)
    for j in range(1, Q):
        t[j] = gap_chern(j, Q)
    return lo, hi, t


def landau_fan_lattice(alpha, n):
    """α → 0 的 Landau 極限：E ≈ −4 + 4πα(n + ½)（ω_c = 4πα，有效質量 1/2）。"""
    return -4 + 4 * math.pi * alpha * (n + 0.5)


# =================================================================== §4 對稱規範
RING_MMAX = 30


def ring_of(r):
    """|ψ_M(r)|² ∝ u^M e^{−u}/M!（u = r²/2）在 u ∈ [M, M+1) 時以 M 最大：圓環 M 是 √(2M) ≤ r < √(2M+2)，面積 2π l_B²。"""
    return np.floor(np.asarray(r, float) ** 2 / 2).astype(int)


HEX_A = math.sqrt(4 * math.pi / math.sqrt(3))    # 三角格點每格面積 (√3/2)a² = 2π l_B²
ZERO_SHELLS = 3                                   # 1 + 6 + 12 + 18 = 37 個零點
GOLDEN = math.pi * (3 - math.sqrt(5))


def hex_zeros(shells=ZERO_SHELLS, a=HEX_A):
    """三角格點 i a₁ + j a₂（a₁ = (a, 0)、a₂ = (a/2, a√3/2)）裡六角距離 max(|i|, |j|, |i + j|) ≤ shells 的點（「晶體」）。"""
    pts = [complex(i * a + j * a / 2, j * a * math.sqrt(3) / 2)
           for i in range(-shells, shells + 1) for j in range(-shells, shells + 1) if max(abs(i), abs(j), abs(i + j)) <= shells]
    return np.array(pts)


def sunflower_zeros(N=37):
    """向日葵螺旋 r_k = √(2k + 1) l_B、θ_k = k × 黃金角（「液體」）：半徑 r 以內約 r²/2 個零點，密度也是 1/2π l_B²。"""
    k = np.arange(N)
    return np.sqrt(2 * k + 1) * np.exp(1j * GOLDEN * k)


def lll_log_amp_phase(zeros, X, Y, B=1.0):
    """f(w) = Π(w − a_j) e^{−|w|²/4l²}：回傳 (log|ψ|, arg ψ)。"""
    w = np.asarray(X) + 1j * np.asarray(Y)
    la = -np.abs(w) ** 2 * B / 4
    ph = np.zeros(w.shape)
    for a in zeros:
        d = w - a
        la = la + np.log(np.maximum(np.abs(d), 1e-300))
        ph = ph + np.angle(d)
    return la, np.mod(ph, TWO_PI)


# =================================================================== §5 量子霍爾（示意模型，L.qhe_toy）
HALL_GAMMAS = (0.06, 0.09, 0.12, 0.15, 0.18, 0.21)
HALL_B = (1.0, 14.0, 1301)


@lru_cache(maxsize=None)
def hall_curves():
    Bs = np.linspace(*HALL_B)
    return Bs, [L.qhe_toy(Bs, gamma=g) for g in HALL_GAMMAS]


@lru_cache(maxsize=None)
def hall_plateaus(gamma):
    return L.qhe_plateaus(gamma=gamma)


# =================================================================== §6 Aharonov–Bohm
FLUX_LOOPS = (("around", (0.0, 1 / 3, 2 / 3)), ("outside", (0.0, 1 / 3, 2 / 3)), ("double", (0.0,)), ("cut", (0.0,)))
AB_NS = tuple(range(-2, 5))


# =================================================================== §7 磁單極
KAPPA = -2 * math.sqrt(2)
CONE_BS = (0.5, 1.0, 1.5, 2.0, 3.0)
CONE_RS = 4.2                                     # 畫到 r = 4.2 b（每條軌道用自己的 b 當長度單位）


def cone_chi(b, v=1.0, kappa=KAPPA):
    return math.acos(abs(kappa) / math.sqrt(b * b * v * v + kappa * kappa))


def cone_turns(b, v=1.0, kappa=KAPPA):
    """t ∈ (−∞, ∞) 繞 Ĵ 轉過 π/sin χ 弧度 = √(b²v² + κ²)/(2bv) 圈。"""
    return math.sqrt(b * b * v * v + kappa * kappa) / (2 * b * v)


@lru_cache(maxsize=None)
def cone_traj(b):
    T = b * math.sqrt(CONE_RS ** 2 - 1)
    return L.monopole_traj(KAPPA, b, 1.0, T, 4001)


# =================================================================== §8 自旋
SPIN_BETAS = (0.0, 30.0, 60.0, 90.0)
SPIN_THETAS = (20.0, 50.0, 80.0, 110.0, 140.0, 170.0)


def axis(beta_deg):
    b = math.radians(beta_deg)
    return np.array([math.sin(b), 0.0, math.cos(b)])


def precess_axis(nvec, s0, w, t):
    """ds/dt = ω n × s 的解（Rodrigues）：s cos ωt + (n × s) sin ωt + n (n·s)(1 − cos ωt)。回傳 (len(t), 3)。"""
    n = np.asarray(nvec, float)
    s = np.asarray(s0, float)
    t = np.atleast_1d(np.asarray(t, float))[:, None]
    c, sn = np.cos(w * t), np.sin(w * t)
    return s * c + np.cross(n, s) * sn + n * (n @ s) * (1 - c)


def precess_axis_expm(nvec, s0, w, t):
    """H = (ω/2) n·σ，ψ(t) = e^{−iHt} ψ₀，Bloch 向量 ⟨σ⟩（第二種算法）。"""
    n = np.asarray(nvec, float)
    s = np.asarray(s0, float)
    th, ph = math.acos(np.clip(s[2], -1, 1)), math.atan2(s[1], s[0])
    psi0 = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
    Hn = n[0] * L.SX + n[1] * L.SY + n[2] * L.SZ
    out = []
    for tt in np.atleast_1d(t):
        p = linalg.expm(-1j * tt * w / 2 * Hn) @ psi0
        out.append([np.vdot(p, S @ p).real for S in (L.SX, L.SY, L.SZ)])
    return np.array(out)


def spin_start(theta_deg):
    th = math.radians(theta_deg)
    return np.array([math.sin(th), 0.0, math.cos(th)])


ZEEMAN_NS = (1, 2, 3, 4)
ZEEMAN_BMAX = 5.0


def zeeman_mult_n(n):
    d = {}
    for l in range(n):
        for ml in range(-l, l + 1):
            for ms2 in (-1, 1):
                k = ml + ms2                       # m_l + 2 m_s
                d[k] = d.get(k, 0) + 1
    return dict(sorted(d.items()))


def zeeman_mult_poly(n):
    """生成多項式 Σ_l (x^{−l} + … + x^{l})(x^{−1} + x)：係數 = 重數（numpy 卷積）。"""
    tot = np.zeros(2 * n + 1, int)
    for l in range(n):
        p = np.convolve(np.ones(2 * l + 1, int), np.array([1, 0, 1]))     # 次數 −l−1 .. l+1
        off = n - (l + 1)
        tot[off:off + len(p)] += p
    return {k - n: int(c) for k, c in enumerate(tot) if c}


# =================================================================== 核對
def _sage():
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else None


def check(verbose=True):
    import time
    t0 = time.time()
    # ---- 01 同週期的圓：解析 = 數值積分；同一時刻共線（射線角 heading − t/2）；t = 2π 全部回原點
    for h in FAN_HEADINGS:
        for v in (FAN_SPEEDS[0], FAN_SPEEDS[-1]):
            t = np.linspace(0, TWO_PI, 97)
            a = np.array(L.cyclotron(t, v, 1.0, (0, 0), h))
            b = np.array(L.lorentz_ode(t, v, 1.0, (0, 0), h))
            assert np.abs(a - b).max() < 1e-9
    for t in FAN_TIMES:
        P = fan_points(t)
        for i, h in enumerate(FAN_HEADINGS):
            ang = isochrone_angle(h, t)
            d = np.array([math.cos(ang), math.sin(ang)])
            assert np.abs(P[i] @ np.array([-d[1], d[0]])).max() < 1e-12          # 垂直於射線的分量為 0
            assert (P[i] @ d > 0).all()
            assert np.allclose(np.linalg.norm(P[i], axis=1) / np.array(FAN_SPEEDS), np.linalg.norm(P[i, -1]) / FAN_SPEEDS[-1])
        # 兩個方向的射線正好相反：所有 24 顆粒子在一條直線上
        assert abs(abs(isochrone_angle(FAN_HEADINGS[0], t) - isochrone_angle(FAN_HEADINGS[1], t)) - math.pi) < 1e-12
    assert np.abs(fan_points(TWO_PI)).max() < 1e-12
    # ---- 02 正則動量：Landau 規範 p_y 整圈 = BX = 0.80；p_sym − p_L = ∇α；|mẋ| = R
    P, V, pl, ps = momentum_arrows(24)
    X, Y, R = TONG_XYR
    assert np.abs(pl[:, 1] - X).max() < 1e-12 and round(float(pl[0, 1]), 2) == 0.80
    gx, gy = -P[:, 1] / 2, -P[:, 0] / 2                                          # ∇(−xy/2)
    assert np.abs(ps - pl - np.column_stack([gx, gy])).max() < 1e-12
    assert np.abs(np.linalg.norm(V, axis=1) - R).max() < 1e-12
    # 第二種算法：數值積分的軌道上 p_y = ẏ + Bx 不變
    xo, yo, vxo, vyo = L.lorentz_ode(np.linspace(0, TWO_PI, 50), R, 1.0, (X, Y + R), 0.0)
    assert np.ptp(vyo + xo) < 1e-9 and abs((vyo + xo)[0] - X) < 1e-9
    # ---- 03 E×B：解析 = 數值積分；p_x = ẋ − By 守恆；一週期平均速度 = (E/B, 0)；ρ = 1 有尖點（速度為 0）
    t = np.linspace(0, TWO_PI * EXB["periods"], 1201)
    for rho, y0 in exb_rows():
        a = np.array(exb_orbit(rho, y0, t))
        b = exb_ode(rho, y0, t)
        assert np.abs(a - b).max() < 1e-8, rho
        px = a[2] - EXB["B"] * a[1]
        assert np.ptp(px) < 1e-12
        assert abs((EXB["E"] / EXB["B"] - px[0]) / EXB["B"] - exb_guiding(rho, y0)) < 1e-12   # y_c = (v_d − p_x)/B
        tt = np.linspace(0, TWO_PI, 4001)
        xo, yo, _, _ = exb_orbit(rho, y0, tt)
        assert abs((xo[-1] - xo[0]) / TWO_PI - EXB["E"] / EXB["B"]) < 1e-12 and abs(yo[-1] - yo[0]) < 1e-12
        avx = integrate.quad(lambda s: exb_orbit(rho, y0, s)[2], 0, TWO_PI)[0] / TWO_PI
        assert abs(avx - 1.0) < 1e-12
    xo, yo, vx, vy = exb_orbit(1.0, 0.0, np.array([0.0, TWO_PI]))
    assert np.hypot(vx, vy).max() < 1e-12
    # ---- 04 Landau 規範的 Hermite 函數：歸一；本徵方程的殘差；有限差分的能量差 < 1e-3、重疊 > 0.9999
    x = np.linspace(-12, 12, 6001)
    hx = x[1] - x[0]
    for n in HERM_NS:
        for k in (HERM_KS[0], 0.0, HERM_KS[-1]):
            psi = L.landau_psi(n, k, x)
            assert abs(np.trapz(psi * psi, x) - 1) < 1e-10
            lap = (psi[2:] - 2 * psi[1:-1] + psi[:-2]) / hx ** 2
            res = -0.5 * lap + L.potential_k(x[1:-1], k) * psi[1:-1] - (n + 0.5) * psi[1:-1]
            assert np.abs(res).max() < 1e-4
        E, xf, Vf = L.fd_levels(0.0, 1.0, 5)
        assert abs(E[n] - (n + 0.5)) < 1e-3
        ov = abs(np.trapz(Vf[:, n] * L.landau_psi(n, 0.0, xf), xf))
        assert ov > 0.9999
    # ---- 05 長條：矩陣乘法版 = L.strip_sum；41 條 = 閉式高斯（圓斑）
    xs, ys = np.linspace(-3.8, 3.8, 41), np.linspace(-8, 8, 61)
    XX, YY = np.meshgrid(xs, ys, indexing="ij")
    for m in STRIP_M:
        ks, w = L.strip_demo(m)
        a = strip_field(m, xs, ys)
        b = np.abs(L.strip_sum(XX, YY, ks, w)) ** 2
        assert np.abs(a - b).max() < 1e-12 * max(1, b.max())
    g = np.abs(L.strip_gauss_closed(XX, YY, 1.0)) ** 2
    a = strip_field(41, xs, ys)
    assert np.abs(a - g).max() < 2e-4 * g.max()
    # 41 條的 |ψ|² ∝ e^{−r²/2}（圓的）
    assert np.abs(g / g.max() - np.exp(-(XX ** 2 + YY ** 2) / 2)).max() < 1e-10
    # ---- 06 Hofstadter：(a) 隨機 k 的特徵值都落在能帶裡；(b) 環面 L.torus_H 的能譜（另一份程式，已和 Sage 對照）落在能帶裡、每帶 L²/q 個；
    #      (c) α = 1/2 的邊 ±2√2；(d) Landau 極限；(e) Streda：相鄰的 α 數同一個能量以下的態，增加的比例 = t；(f) Sage 的精確特徵值
    rng = np.random.default_rng(1)
    for p, q in ((1, 3), (2, 5), (3, 7), (1, 4), (5, 11)):
        lo, hi = harper_bands(p, q)
        assert (lo[1:] > hi[:-1] - 1e-9).all()
        for _ in range(6):
            kx, ky = rng.uniform(0, TWO_PI / q, 2)
            e = linalg.eigvalsh(harper(p, q, kx, ky))
            assert ((e >= lo - 1e-9) & (e <= hi + 1e-9)).all(), (p, q)
    for (p, q, Lt) in ((1, 3, 6), (2, 5, 10), (3, 7, 14)):
        E = linalg.eigvalsh(L.torus_H(Lt, p * Lt * Lt // q))
        lo, hi = harper_bands(p, q)
        band = np.array([np.where((e >= lo - 1e-9) & (e <= hi + 1e-9))[0][0] for e in E])
        assert all((band == i).sum() == Lt * Lt // q for i in range(q)), (p, q)
    lo, hi = harper_bands(1, 2)
    assert abs(hi.max() - 2 * math.sqrt(2)) < 1e-12 and abs(lo.min() + 2 * math.sqrt(2)) < 1e-12
    lo, hi, tt = butterfly()
    Q = BUTTERFLY_Q
    for j in (1, 2, 3, 5):
        a = j / Q
        assert abs((lo[j, 0] + hi[j, 0]) / 2 - landau_fan_lattice(a, 0)) < 2 * (4 * math.pi * a) ** 2
    assert all(tt[1, r] == r for r in range(1, 10))            # α = 1/q：最下面的能隙 t = r（量子霍爾的 ν）
    assert all(tt[1, Q - r] == -r for r in range(1, 10))
    streda = 0
    for j in range(20, Q - 21, 7):
        for r in range(1, Q):
            gap = lo[j, r] - hi[j, r - 1]
            if gap < 0.15 or abs(tt[j, r]) > 6:
                continue
            Em = (lo[j, r] + hi[j, r - 1]) / 2
            rr = []
            for jj in (j - 1, j + 1):                          # α ∓ 1/Q 時 E_m 以下的能帶數（數特徵值）
                n_below = int((hi[jj] < Em).sum())
                if (lo[jj] > Em).sum() + n_below != Q:         # E_m 掉進能帶裡：跳過
                    break
                rr.append(n_below)
            if len(rr) < 2 or rr[1] - r != r - rr[0]:          # 三個 α 不是同一個能隙（能隙移走了）：跳過
                continue
            assert r - rr[0] == tt[j, r], (j, r)               # Streda：ΔN/Δα = t（數態）= Diophantine 的 t
            streda += 1
    assert streda > 150, streda
    # ---- 07 圓環：徑向機率歸一、峰在 √(2M+1)；|ψ_M|² = |ψ_{M+1}|² 在 r = √(2M+2)；每環面積 2π；R = 4 → 8 個態
    r = np.linspace(0, 14, 28001)
    for M in range(RING_MMAX + 1):
        pr = L.radial_prob(M, r)
        assert abs(np.trapz(pr, r) - 1) < 1e-7
        assert abs(r[np.argmax(pr)] - L.radial_peak(M)) < 1e-3
        r_b = math.sqrt(2 * M + 2)
        a, b = abs(L.lll_state(M, r_b, 0.0)) ** 2, abs(L.lll_state(M + 1, r_b, 0.0)) ** 2
        assert abs(a - b) < 1e-12 * a
        assert abs(math.pi * (2 * M + 2) - math.pi * 2 * M - TWO_PI) < 1e-12
        assert abs(abs(L.lll_state(M, r[7000], 0.0)) ** 2 * TWO_PI * r[7000] - pr[7000]) < 1e-12
    for Mm in (0, 5, 15, 30):
        assert np.abs(L.density_partial(Mm, r) - L.density_partial_sum(Mm, r)).max() < 1e-12
    assert L.states_in_disc(4.0) == 8 and sum(1 for M in range(100) if math.sqrt(2 * M) < 4) == 8
    assert [round(L.ring_radius(M), 2) for M in (10, 20, 30)] == [4.47, 6.32, 7.75]
    assert (ring_of([0.0, 1.41, 1.42, 7.74, 7.75]) == [0, 0, 1, 29, 30]).all()
    # ---- 08 零點：輻角原理（沿外圍的相位繞數）= 零點數；格點上 ⟨H⟩ = ħω_B/2（任意全純 f；Sage 已在子計畫證明）
    Zh, Zs = hex_zeros(), sunflower_zeros()
    assert abs(Zh.sum()) < 1e-9                                                # 對原點對稱
    cell = np.sort(np.abs(Zh))[1]                                               # 最近鄰距離 = a
    assert abs(cell - HEX_A) < 1e-12 and abs(math.sqrt(3) / 2 * HEX_A ** 2 - TWO_PI) < 1e-12
    for k in range(37):                                                         # 向日葵：半徑 √(2k+2) 以內正好 k+1 個
        assert (np.abs(Zs) < math.sqrt(2 * k + 2)).sum() == k + 1
    XX, YY = L._grid(321, 0.1)
    for Z in (Zh, Zs):
        assert len(Z) == 37
        Rz = math.sqrt(2 * len(Z))
        assert np.abs(Z).max() < Rz
        u = np.linspace(0, TWO_PI, 20001)
        _, ph = lll_log_amp_phase(Z, 1.3 * Rz * np.cos(u), 1.3 * Rz * np.sin(u))
        assert round(float(np.unwrap(ph)[-1] - np.unwrap(ph)[0]) / TWO_PI) == len(Z)       # 輻角原理
        la, ph = lll_log_amp_phase(Z, XX, YY)
        psi = np.exp(la - la.max() + 1j * ph)
        assert np.abs(psi[[0, -1], :]).max() < 1e-8 and np.abs(psi[:, [0, -1]]).max() < 1e-8
        Eg, res = L.lattice_energy(psi, 0.1, 1.0, "sym")
        assert abs(Eg - 0.5) < 2e-3, Eg
    # ---- 09 GaAs：解析鋸齒 = 展寬 DOS 二分法（離整數 ν 遠處）；畫面上的數字
    N = dict(hwc=float(L.hbar_wc_meV(1.0)), EF0=float(L.EF0_meV()), B1=L.B_at_nu(1), B2=L.B_at_nu(2), B3=L.B_at_nu(3))
    assert round(N["hwc"], 2) == 1.73 and round(N["EF0"], 1) == 21.4
    assert [round(N["B1"], 1), round(N["B2"], 2), round(N["B3"], 2)] == [12.4, 6.20, 4.14]
    assert abs(N["EF0"] / N["hwc"] - float(L.filling(1.0))) < 1e-9                    # ν = E_F0/ħω_c
    Bt = np.array([2.3, 3.6, 5.1, 7.7, 10.0, 13.5])
    assert np.abs((L.fermi_meV(Bt) - L.fermi_meV_numeric(Bt)) / L.hbar_wc_meV(Bt)).max() < 0.02
    for nu in range(1, 8):
        Bn = L.B_at_nu(nu)
        jump = float(L.fermi_meV(Bn * (1 - 1e-9)) - L.fermi_meV(Bn * (1 + 1e-9)))
        assert abs(jump - float(L.hbar_wc_meV(Bn))) < 1e-6                              # 跨過整數 ν 往下跳一個 ħω_c
    # ---- 10 平台：每條曲線在平台上 ρ_xy = h/νe²（精確）、ρ_xx = 0；平台寬度隨展寬 γ 增加；γ = 0.15 重現子計畫的範圍
    Bs, cur = hall_curves()
    RK = L.R_K
    assert [round(RK / k) for k in (1, 2, 3)] == [25813, 12906, 8604]
    widths = []
    for g, c in zip(HALL_GAMMAS, cur):
        pl = hall_plateaus(g)
        for k in (1, 2, 3):
            m = (c["rho_xx"] == 0) & (Bs > pl[k][0] - 1e-9) & (Bs < pl[k][1] + 1e-9)
            assert np.abs(c["rho_xy"][m] - RK / k).max() < 1e-6
        widths.append([pl[k][1] - pl[k][0] for k in (2, 3)])
        assert np.isfinite(c["rho_xy"]).all() and (c["rho_xy"] > 0).all()
        d = np.diff(c["rho_xy"])
        if g >= 0.09:
            assert (d > -1e-6).all()
        else:
            # γ = 0.06：ν = 1 平台在 13.65 T 結束，之後 E_F 進入最低能階的延展窗、σ_xx² > σ_xy(1 − σ_xy)，
            # ρ_xy 一路往下，到 14 T 共降 43.5 Ω（舊註解寫「2 Ω 的小回彎」，不對；2026-11-16 照模型重算）
            assert round(pl[1][1], 2) == 13.65
            assert (Bs[1:][d < -1e-6] > pl[1][1]).all() and (d[Bs[1:] > pl[1][1] + 0.01] < 0).all()
            assert round(float(-d[d < 0].sum()), 1) == 43.5
    widths = np.array(widths)
    assert (np.diff(widths, axis=0) > 0).all()
    assert hall_plateaus(0.15) == L.qhe_plateaus()                                     # γ = 0.15 就是子計畫的模型
    # ---- 11 通量管：線積分 = 圈數 × Φ = Green 定理的面積法
    vals = {}
    for kind, ss in FLUX_LOOPS:
        for s in ss:
            xs_, ys_ = L.loop_path(s, kind)
            I = L.loop_integral(xs_, ys_, 1.0, 0.3)
            if kind != "cut":
                assert abs(I - L.winding(xs_, ys_)) < 1e-4
            else:
                assert abs(I - L.enclosed_flux(xs_, ys_, 1.0, 0.3)) < 2e-3
            vals.setdefault(kind, []).append(I)
    assert [f"{abs(vals[k][0]):.2f}" for k in ("around", "outside", "double", "cut")] == ["1.00", "0.00", "2.00", "0.45"]
    assert all(abs(v - vals["around"][0]) < 1e-4 for v in vals["around"]) and all(abs(v) < 1e-4 for v in vals["outside"])
    # ---- 12 AB：拋物線的交點 Φ = Φ₀/2、E = 1/8；條紋（遠場式）＝兩條路徑的 ∫A 相位差；Φ₀/4 滑 1/4 個間距（往 −y）
    assert abs(L.ab_energy(0, math.pi) - L.ab_energy(1, math.pi)) < 1e-15 and abs(L.ab_energy(0, math.pi) - 0.125) < 1e-15
    for Phi in (0.0, math.pi / 2, math.pi, 1.3):
        dphi = L.two_path_phase(Phi)
        assert abs(dphi + Phi) < 1e-4
        yy = np.linspace(-1.5, 1.5, 301)
        assert np.abs(L.slit_intensity(yy, Phi) - np.cos(math.pi * yy - dphi / 2) ** 2).max() < 1e-4
    yy = np.linspace(-0.5, 0.5, 200001)
    shift = yy[np.argmax(L.slit_intensity(yy, math.pi / 2))]
    assert abs(shift + 0.25) < 1e-4
    # ---- 13 磁單極的補丁：兩個旋度都是 g/4πr²；A_N − A_S = (1/r sinθ) ∂_φ(gφ/2π)；赤道 ∮ = g；北半球通量 g/2
    for th in (0.4, 1.0, math.pi / 2, 2.2, 2.8):
        for Af in (L.A_north, L.A_south):
            assert abs(L.curl_r(lambda t_, r_: Af(t_, r_), th) - 1 / (4 * math.pi)) < 1e-8
        assert abs(L.A_north(th) - L.A_south(th) - 1 / (TWO_PI * math.sin(th))) < 1e-12
    assert abs(TWO_PI * (L.A_north(math.pi / 2) - L.A_south(math.pi / 2)) - 1) < 1e-12
    assert abs(L.cap_flux(math.pi / 2) - 0.5) < 1e-15 and abs(L.cap_flux_numeric(math.pi / 2) - 0.5) < 1e-10
    # ---- 14 圓錐：數值軌跡的 J 守恆、r̂·Ĵ = cos χ（解析）、有限 T 的繞角 = cone_sweep、全程圈數
    for b in CONE_BS:
        mt = cone_traj(b)
        assert mt["J_drift"] < 1e-8
        rh = mt["X"] / mt["r"][:, None]
        assert np.abs(rh[:, 2] - math.cos(cone_chi(b))).max() < 1e-8
        assert abs(mt["Jnorm"] - math.sqrt(b * b + KAPPA ** 2)) < 1e-9
        T = mt["t"][-1]
        assert abs(mt["sweep"] - L.cone_sweep(T, b, 1.0, mt["chi"])) < 1e-6
        assert abs(math.pi / math.sin(cone_chi(b)) / TWO_PI - cone_turns(b)) < 1e-12
        assert abs(mt["r"].max() - CONE_RS * b) < 1e-6 and abs(mt["r"].min() - b) < 1e-9
    assert [f"{math.degrees(cone_chi(b)):.1f}" for b in CONE_BS] == ["10.0", "19.5", "27.9", "35.3", "46.7"]
    assert round(cone_turns(1.0), 12) == 1.5
    # ---- 15 自旋：Rodrigues = 矩陣指數；和 n 的夾角不變；週期 2π/ω；β = 0 時 = L.precess
    tt = np.linspace(0, TWO_PI, 25)
    for be in SPIN_BETAS:
        n = axis(be)
        for th in SPIN_THETAS:
            s0 = spin_start(th)
            a = precess_axis(n, s0, 1.0, tt)
            b = precess_axis_expm(n, s0, 1.0, tt)
            assert np.abs(a - b).max() < 1e-12
            assert np.abs(a @ n - s0 @ n).max() < 1e-12 and np.abs(a[-1] - s0).max() < 1e-12
            if be == 0.0:
                assert np.abs(a - L.precess(math.radians(th), 0.0, 1.0, tt)).max() < 1e-12
    # ---- 16 Zeeman：列舉 = 生成多項式；總數 2n²；n = 2 = L.zeeman_mult；5 T 的最大能移 n μ_B B
    for n in ZEEMAN_NS:
        d = zeeman_mult_n(n)
        assert d == zeeman_mult_poly(n) and sum(d.values()) == 2 * n * n and max(d) == n
    assert zeeman_mult_n(2) == L.zeeman_mult()
    assert round(L.MU_B_EV * 1e3 * ZEEMAN_BMAX * 2, 3) == 0.579
    # ---- Sage（WSL SageMath 10.9）
    sg = _sage()
    assert sg is not None, "缺 sage_check/landau_forms_sage.json"
    for rec in sg["harper"]:
        p, q = rec["p"], rec["q"]
        e0 = np.sort(linalg.eigvalsh(harper(p, q, 0.0, 0.0)))
        e1 = np.sort(linalg.eigvalsh(harper(p, q, math.pi / q, math.pi / q)))
        assert np.abs(e0 - np.array(rec["E_k0"])).max() < 1e-12, (p, q)
        assert np.abs(e1 - np.array(rec["E_k1"])).max() < 1e-12, (p, q)
        assert rec["charpoly_diff_const"] and abs(abs(rec["charpoly_diff"]) - 8) < 1e-12      # Chambers：兩個特徵多項式只差常數 ±8
        if q > 2:
            assert gap_chern(p, q)[1:q].tolist() == rec["t_r"], (p, q)
    for n in ZEEMAN_NS:
        assert {int(k): v for k, v in sg["zeeman"][str(n)].items()} == zeeman_mult_n(n)
    assert sg["exb_ode_zero"] and sg["exb_px_const"] and sg["exb_mean_drift"] == "E/B"
    assert sg["precess_ok"]
    for b, chi in zip(CONE_BS, sg["cone_chi_deg"]):
        assert abs(math.degrees(cone_chi(b)) - chi) < 1e-12
    for b, tu in zip(CONE_BS, sg["cone_turns"]):
        assert abs(cone_turns(b) - tu) < 1e-12
    if verbose:
        print(f"landau_forms.check ok（{time.time() - t0:.1f} 秒；Sage {sg['sage']}）")


def sage_input():
    """Sage 腳本用的參數（寫進 sage_check/landau_forms_in.json）。"""
    return dict(harper=[[1, 2], [1, 3], [2, 5], [1, 4], [3, 7], [2, 7], [5, 11]], zeeman=list(ZEEMAN_NS), cone_b=[str(__import__("fractions").Fraction(b).limit_denominator()) for b in CONE_BS])


if __name__ == "__main__":
    if "--sage-input" in sys.argv:
        (HERE / "sage_check").mkdir(exist_ok=True)
        (HERE / "sage_check" / "landau_forms_in.json").write_text(json.dumps(sage_input(), indent=1), encoding="utf-8")
    else:
        check()
