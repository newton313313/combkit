# 由 combkit/tools/sync_from_etudiant_art.py 從 art/rpsart 的 codes/rps_forms.py 複製；請改那份再同步。
"""
rps_forms.py —— 猜拳的裁判（rpsart）的數學：16 張桌布用到的計算。

（相對路徑以 manim\\projects\\art\\rpsart\\codes\\ 為基準。）
模型與數值方法全部來自 combkit.rps（= etudiant/topics/rps_delay/codes/utils/rps.py，已和 SageMath 對照過）；
長模擬（T ≥ 2000）只用 R.load(...) 讀 combkit\\combkit\\data\\rps_*.npz，本檔不重跑。新的計算（本檔）都是短積分或閉式：

    R                                   combkit.rps（x_i' = x_i Σ_j P^w_ij x_j、w_i' = w_i Σ_j w_j (x_j − x_i)，P^w_ij = P_ij + μ(w_i − w_j)）
    V_UNIT、bary(X)、inv_bary(px, py)    三角形單體（頂點 1 上、2 右下、3 左下，邊長 1）與它的反變換
    polygon(n)、poly_proj(X)            n 元單體投影到正 n 邊形（頂點 i 在角度 90° − 360°(i−1)/n）
    tetra_proj(X)                       n = 4 單體（正四面體）斜投影到平面
    01 static_orbits()、static_period(x0)        μ = 0 的閉軌（x₁x₂x₃ 守恆）；週期兩種算法（轉角累積、第一次回返）
    02 fig_orbits()                     論文 Fig. 1、2：5 個起點、μ = 0.1、T = 200 的 (x, w)
    03 fence()、D_field(px, py)          T = 1000 的 x 軌道與 D(x) = Σ log(1/x_i)；圍欄 D(x) ≤ H₀ − μ n log n
    04 n4_orbit()、n4_family()           n = 4、μ = 0 的反例（T = 600）：x 閉軌、w 退到一條邊（X4 是邊 {2, 4}）；另 9 個起點
    clr_disc(lx, s)                     單體內部 → 單位圓盤（中心化對數比＋徑向壓縮 ρ/(s + ρ)），11 用
    05 eps_triangle(eps)                同心三角形 {x_i ≥ ε} 的邊界；Π：y_i = log(x_i/x_3)
    06 filament()                       (y₁, y₂) 平面一圈起點（半徑 0.3，z = 0）流到 T = 150（每 0.5 取樣）
    08 div5_orbits()                    n = 5、14 條軌道（起點 = npz 的 div5_x0），T = 300
    09 petal(mu)                        中心附近一條軌道走一個慢週期（μ = 0.02、0.1、0.3、1.0）
    10 mui_orbits()                     異質 μ_i 與同 μ 的 x 軌道（T = 600）
    11 delay_orbits()                   V0–V5、τ = 1、T = 300（和 npz 的 v11 同一個 dt，H(300) 必須相同）
    13 root_cloud()                     k = 1、2 模態的特徵根 λ = Λ/3，τ 從 0.1 到 40（400 個 τ）
    14 count_grid(taus, mus)            穿越計數公式（向量化）＝右半平面的根數；tau_c_curve(mus)
    15 fate_points()                    τ = 1、8 的 (x, w) 取樣（npz phase，每 10 時間單位）
    16 sqrt_fit()                       τ = 1 的 H² 對 t 最小平方（兩種算法）
    sage()、check()                     核對（sage_check\\rps_forms_sage.json，WSL SageMath 10.9）
"""
import functools
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit import rps as R  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "cache"
SAGE_JSON = HERE / "sage_check" / "rps_forms_sage.json"
SAGE_IN = HERE / "sage_check" / "rps_in.json"

MU = R.MU0
C3 = np.full(3, 1 / 3)
V_UNIT = np.array([[0.0, 1 / math.sqrt(3)], [0.5, -0.5 / math.sqrt(3)], [-0.5, -0.5 / math.sqrt(3)]])
_BINV = np.linalg.inv(np.vstack([V_UNIT.T, np.ones(3)]))


def bary(X):
    return np.asarray(X, float) @ V_UNIT


def inv_bary(px, py):
    """平面點 → 重心座標 (..., 3)（三角形外會有負的分量）。"""
    P = np.stack([px, py, np.ones_like(px)], -1)
    return P @ _BINV.T


def polygon(n, r=1.0):
    a = math.pi / 2 - 2 * math.pi * np.arange(n) / n
    return r * np.stack([np.cos(a), np.sin(a)], 1)


def poly_proj(X):
    X = np.asarray(X, float)
    return X @ polygon(X.shape[-1])


_TET = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)


def tetra_proj(X, yaw=0.62, pitch=0.42):
    """正四面體的頂點（立方體的四個角）繞 z 轉 yaw、再繞 x 傾 pitch，正交投影到 (x, z)。"""
    cy, sy, cp, sp = math.cos(yaw), math.sin(yaw), math.cos(pitch), math.sin(pitch)
    Rz = np.array([[cy, -sy, 0], [sy, cy, 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, cp, -sp], [0, sp, cp]])
    V = _TET @ Rz.T @ Rx.T
    P = np.asarray(X, float) @ V
    return P[..., [0, 2]], V[:, 1]          # 平面座標、各頂點的深度（給畫邊的前後）


# ---------------------------------------------------------------- 01 靜態猜拳
STATIC_A = np.linspace(0.04, 1.0, 15)        # 起點 (1 − a)·中心 + a·X_EDGE


def static_start(a):
    return (1 - a) * C3 + a * R.X_EDGE


def static_period(x0, T=80.0, num=80001):
    """兩種算法：(1) 單體平面上繞中心的轉角累積到 2π；(2) 第一次回到起點附近（距離的局部極小）。"""
    t, x = R.static_rps(np.asarray(x0, float), T=T, num=num)
    p = bary(x)
    th = np.unwrap(np.arctan2(p[:, 1], p[:, 0]))
    th = np.abs(th - th[0])
    j = int(np.argmax(th >= 2 * math.pi))
    t1 = t[j - 1] + (2 * math.pi - th[j - 1]) / (th[j] - th[j - 1]) * (t[j] - t[j - 1])
    d = np.linalg.norm(x - x[0], axis=1)
    lm = np.nonzero((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:]) & (t[1:-1] > 0.5 * t1))[0] + 1
    t2 = t[lm[0]]
    return t1, t2, d[lm[0]]


@functools.lru_cache(maxsize=None)
def static_orbits():
    out = []
    for a in STATIC_A:
        x0 = static_start(a)
        T1, _, _ = static_period(x0)
        t, x = R.static_rps(x0, T=T1, num=3000)
        out.append((float(a), T1, t, x))
    return out


T_LIN0 = 2 * math.pi * math.sqrt(3)          # μ = 0 的中心線性週期 2π√3 = 10.883


# ---------------------------------------------------------------- 02 論文 Fig. 1、2
FIG_STARTS = np.array([[0.38, 0.33, 0.29], [0.5, 0.3, 0.2], [0.6, 0.25, 0.15], [0.7, 0.2, 0.1], [0.3, 0.15, 0.55]])
T_FIG = 200.0


@functools.lru_cache(maxsize=None)
def fig_orbits():
    return [R.x_traj(x0, None, MU, T=T_FIG, num=6000) for x0 in FIG_STARTS]


# ---------------------------------------------------------------- 03 圍欄
T_FENCE = 1000.0


@functools.lru_cache(maxsize=None)
def fence():
    t, x, w = R.x_traj(R.X_MID, None, MU, T=T_FENCE, num=40001)
    return t, x, w


def D_field(px, py):
    X = inv_bary(px, py)
    inside = (X > 0).all(-1)
    with np.errstate(all="ignore"):
        Dv = -np.log(np.where(inside[..., None], X, 1.0)).sum(-1)
    return np.where(inside, Dv, np.nan)


def fence_numbers():
    H0 = R.H(R.X_MID, R.W_UNI, MU)
    Dmin = 3 * math.log(3)
    return dict(H0=H0, Dmin=Dmin, cap=H0 - MU * Dmin, Hc=(1 + MU) * Dmin)


@functools.lru_cache(maxsize=None)
def fence_curve():
    """圍欄 D(x) = cap：D 的等高線就是 μ = 0 的閉軌（x₁x₂x₃ 守恆），起點在中心到 X_EDGE 的線段上（brentq）。"""
    from scipy.optimize import brentq
    cap = fence_numbers()["cap"]
    a = brentq(lambda a: R.D(static_start(a)) - cap, 1e-6, 1.0, xtol=1e-14)
    T1, _, _ = static_period(static_start(a))
    t, x = R.static_rps(static_start(a), T=T1, num=3000)
    return x


# ---------------------------------------------------------------- 04 n = 4、μ = 0
T_N4 = 600.0


@functools.lru_cache(maxsize=None)
def n4_orbit():
    t, lx, lw = R.solve(R.X4, None, 0.0, T_N4, np.linspace(0, T_N4, 30001), rtol=1e-11, atol=1e-11)
    return t, lx, lw


N4_STARTS = np.array([R.X4, [0.15, 0.4, 0.15, 0.3], [0.32, 0.12, 0.26, 0.3], [0.2, 0.3, 0.25, 0.25], [0.35, 0.1, 0.35, 0.2],
                      [0.1, 0.35, 0.2, 0.35], [0.28, 0.22, 0.22, 0.28], [0.45, 0.2, 0.2, 0.15], [0.2, 0.2, 0.45, 0.15],
                      [0.12, 0.28, 0.3, 0.3]])


def first_return(t, x, t_min=3.0, tol=1.5e-2):
    """第一次回到起點附近（距離的局部極小且 < tol）的時間與索引。"""
    d = np.linalg.norm(x - x[0], axis=1)
    lm = np.nonzero((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:]) & (t[1:-1] > t_min) & (d[1:-1] < tol))[0] + 1
    return t[lm[0]], int(lm[0])


@functools.lru_cache(maxsize=None)
def n4_family():
    """10 個起點（第一個是 X4）、μ = 0、T = 600：回傳 [(t, lx, lw, 一個週期的索引)]。"""
    out = []
    for x0 in N4_STARTS:
        t, lx, lw = R.solve(x0, None, 0.0, T_N4, np.linspace(0, T_N4, 24001), rtol=1e-11, atol=1e-11)
        _, j = first_return(t, np.exp(lx))
        out.append((t, lx, lw, j))
    return out


def clr_disc(lx, s=2.0):
    """單體內部 → 單位圓盤：中心化對數比 u_i = log x_i − 平均，投影到 120° 的三個方向（頂點 1 朝上），
    再徑向壓縮 ρ → ρ/(s + ρ)。貼邊（log x → −∞）就靠近圓周。"""
    lx = np.asarray(lx, float)
    u = lx - lx.mean(-1, keepdims=True)
    p = u @ polygon(lx.shape[-1]) * math.sqrt(2 / 3)
    rho = np.linalg.norm(p, axis=-1, keepdims=True)
    return p / (s + rho)


# ---------------------------------------------------------------- 05 Π
EPS = (0.003, 0.008, 0.016, 0.028, 0.045, 0.07, 0.1, 0.14, 0.18, 0.22, 0.26, 0.295, 0.32)


def eps_triangle(eps, m=400):
    """{x_i ≥ ε} 的邊界（閉合，3m 點）。"""
    A = np.array([1 - 2 * eps, eps, eps]); B = np.array([eps, 1 - 2 * eps, eps]); Cc = np.array([eps, eps, 1 - 2 * eps])
    u = np.linspace(0, 1, m, endpoint=False)[:, None]
    return np.concatenate([A + u * (B - A), B + u * (Cc - B), Cc + u * (A - Cc)])


@functools.lru_cache(maxsize=None)
def flatten_orbit():
    return R.x_traj(R.X_MID, None, MU, T=60.0, num=3000)


# ---------------------------------------------------------------- 06 Liouville
FIL = dict(r=0.3, T=150.0, M=1800, dt=0.02, every=0.5, snaps=(0.0, 10.0, 25.0, 50.0, 90.0, 150.0))


@functools.lru_cache(maxsize=None)
def filament():
    y0 = R.Pi(R.X_MID)
    a = np.linspace(0, 2 * math.pi, FIL["M"], endpoint=False)
    Y = y0 + FIL["r"] * np.stack([np.cos(a), np.sin(a)], 1)
    X0 = R.Pi_inv(Y)
    r = R.simulate("V0", 3, MU, 0.0, X0, None, FIL["T"], FIL["dt"], every=FIL["every"])
    return r["t"], r["Y"][..., :2], r["H"]          # t (S,)、y (M, S, 2)、H (M, S)


@functools.lru_cache(maxsize=None)
def filament_guides(k=5):
    """圓盤徑向直徑上 k 個起點的軌道（各走 T = 12，約一圈），畫成底下的導引線。回傳 (y 的 list)。"""
    y0 = R.Pi(R.X_MID)
    d = y0 / np.linalg.norm(y0)
    out = []
    for s in np.linspace(-1, 1, k):
        t, x, w = R.x_traj(R.Pi_inv(y0 + FIL["r"] * s * d), None, MU, T=12.0, num=800)
        out.append(R.Pi(x))
    return out


# ---------------------------------------------------------------- 08 n = 5
T_DIV5 = 300.0


@functools.lru_cache(maxsize=None)
def div5_orbits():
    o = R.load("ode")
    r = R.simulate("V0", 5, MU, 0.0, o["div5_x0"], None, T_DIV5, 0.05, every=0.1)
    return np.exp(r["lx"]), r["H"]


def div5_H_at(level=1e-6, n=5, mu=MU):
    """下限 log(1/x) ≤ H − (n−1)log(n−1) − μ n log n 等於 log(1/level) 的 H（閉式）與 brentq（第二種算法）。"""
    from scipy.optimize import brentq
    closed = math.log(1 / level) + (n - 1) * math.log(n - 1) + mu * n * math.log(n)
    num = brentq(lambda h: float(R.diversity_bound(h, n, mu)) - level, 5.0, 60.0, xtol=1e-13)
    return closed, num


# ---------------------------------------------------------------- 09 兩個頻率
MUS9 = (0.02, 0.1, 0.3, 1.0)
X_C = np.array([0.345, 0.33, 0.325])


@functools.lru_cache(maxsize=None)
def petal(mu):
    pf, ps = R.periods(3, mu)
    num = int(ps / pf * 60) + 1
    t, x, w = R.x_traj(X_C, None, mu, T=ps, num=num)
    return pf, ps, t, x, w


# ---------------------------------------------------------------- 10 異質 μ_i
T_MUI = 600.0


@functools.lru_cache(maxsize=None)
def mui_orbits():
    mi = R.load("mui")
    r = R.simulate("V0", 3, mi["mus"][:2], 0.0, mi["x0"][:2], None, T_MUI, 0.05, every=0.1)
    return np.exp(r["lx"]), r["H"]


# ---------------------------------------------------------------- 11 五種延遲
T_V11 = 300.0


@functools.lru_cache(maxsize=None)
def delay_orbits():
    out = {}
    for V in R.VARIANTS:
        r = R.simulate(V, 3, MU, 1.0 if V != "V0" else 0.0, R.X_MID, None, T_V11, 0.02, every=0.1)
        out[V] = (r["t"], np.exp(r["lx"][0]), r["H"][0], r["lx"][0])
    return out


# ---------------------------------------------------------------- 13 根雲
CLOUD_TAUS = np.linspace(0.1, 40.0, 400)
CLOUD_BOX = dict(re=(-2.4, 0.75), im=(-4.2, 4.2), grid=(36, 85))


@functools.lru_cache(maxsize=None)
def root_cloud():
    """k = 1 模態的根 Λ（k = 2 是共軛），λ = Λ/3。回傳 (τ, λ) 兩欄的陣列（含共軛）。"""
    rows = []
    for tau in CLOUD_TAUS:
        r = R.char_roots(3, 1, MU, float(tau), "V1", **CLOUD_BOX)
        for z in r:
            rows.append((tau, z / 3))
            rows.append((tau, np.conj(z) / 3))
    t = np.array([a for a, _ in rows]); z = np.array([b for _, b in rows])
    return t, z


# ---------------------------------------------------------------- 14 根數的場
def count_grid(taus, mus, n=3):
    """R.rhp_count_formula 的向量化版本（V1/V2，模態 k = 1..n−1 加總）。"""
    T, M = np.broadcast_arrays(np.asarray(taus, float), np.asarray(mus, float))
    tot = np.zeros(T.shape, int)
    for k in range(1, n):
        s = abs(R.mode_s(n, k))
        if s < 1e-12:
            tot += 2 + 2 * np.floor(T * np.sqrt(M) / (2 * math.pi * n)).astype(int)
            continue
        Rr = np.sqrt(s * s + M)
        Nk = 2 + np.floor(T * (Rr + s) / (2 * math.pi * n)) + np.floor(T * (Rr - s) / (2 * math.pi * n))
        r = np.sqrt(np.clip(s * s - M, 0, None))
        odd = np.floor(T * (s - r) / (2 * math.pi * n) + 0.5) - np.floor(T * (s + r) / (2 * math.pi * n) + 0.5)
        tot += (Nk + np.where(M < s * s, odd, 0)).astype(int)
    return tot


def tau_c_curve(mus):
    s = R.mode_s(3, 1)
    mus = np.asarray(mus, float)
    return math.pi * 3 / (s + np.sqrt(s * s - mus))


# ---------------------------------------------------------------- 15、16 兩種命運、√t
def fate_points():
    ph = R.load("phase")
    return ph["t"], np.exp(ph["lx_tau1"]), np.exp(ph["lw_tau1"]), np.exp(ph["lx_tau8"]), np.exp(ph["lw_tau8"])


def fate_B_eqs(mu=MU):
    return [R.fate_B_equilibrium(3, mu, k) for k in range(3)]


def sqrt_fit():
    """H² = a + b t 的最小平方：(1) np.polyfit；(2) 閉式（共變異／變異）。回傳 b₁、b₂、R²₁（1 − SS_res/SS_tot）、R²₂（相關係數平方）。"""
    ph = R.load("phase")
    t, H = ph["t"], ph["H_tau1"]
    y = H ** 2
    b1, a1 = np.polyfit(t, y, 1)
    tm, ym = t.mean(), y.mean()
    b2 = ((t - tm) * (y - ym)).sum() / ((t - tm) ** 2).sum()
    r2a = 1 - ((y - (a1 + b1 * t)) ** 2).sum() / ((y - ym) ** 2).sum()
    r2b = np.corrcoef(t, y)[0, 1] ** 2
    return float(b1), float(b2), float(r2a), float(r2b), float(a1)


# ---------------------------------------------------------------- Sage 的輸入與對照
SAGE_TAUS = (2.0, 5.635982250333467, 12.0, 36.0)
SAGE_BOX = dict(re=(-2.4, 0.75), im=(-4.2, 4.2))


def sage_input():
    """寫 sage_check\\rps_in.json（只有參數，Sage 不 import 本專案）。"""
    d = dict(mus=["1/50", "1/10", "3/10", "1"], taus=list(SAGE_TAUS), box=SAGE_BOX, mu_cloud="1/10", n4_x0=R.X4.tolist())
    SAGE_IN.write_text(json.dumps(d, indent=1), encoding="utf-8")


@functools.lru_cache(maxsize=None)
def sage():
    if not SAGE_JSON.exists():
        return None
    return json.loads(SAGE_JSON.read_text(encoding="utf-8"))


def check():
    import time
    t0 = time.time()
    N = R.screen_numbers()
    # 01：靜態猜拳的週期（兩種算法）與 x₁x₂x₃ 守恆
    for a, T1, t, x in static_orbits():
        p = np.log(x).sum(1)
        assert np.ptp(p) < 1e-7, (a, np.ptp(p))
        t1, t2, d = static_period(static_start(a))
        assert abs(t1 - t2) < 0.01 * t1 and d < 1e-3, (a, t1, t2, d)
    tin = static_period((1 - 0.003) * C3 + 0.003 * R.X_EDGE)
    assert abs(tin[0] - T_LIN0) < 2e-3 and abs(tin[1] - T_LIN0) < 2e-3, tin
    assert abs(T_LIN0 - 10.883) < 5e-4
    # 02：H 守恆、軌道留在單體內部
    for (t, x, w), x0 in zip(fig_orbits(), FIG_STARTS):
        Hs = -np.log(x).sum(1) - MU * np.log(w).sum(1)
        assert np.ptp(Hs) < 1e-8 * Hs[0] and x.min() > 0.05 and w.min() > 0.05
    assert N["dim_state"] == 4
    # 03：圍欄（閉式＝screen_numbers）；軌道的 D(x) 不超過上限
    F = fence_numbers()
    assert abs(F["cap"] - N["Dx_cap_mid"]) < 1e-12 and abs(F["H0"] - N["H0_mid"]) < 1e-12 and abs(F["Dmin"] - N["D_min"]) < 1e-12
    assert f"{F['cap']:.3f}" == "3.507" and f"{F['H0']:.3f}" == "3.836" and f"{F['Dmin']:.3f}" == "3.296"
    t, x, w = fence()
    Dx = -np.log(x).sum(1)
    assert Dx.max() <= F["cap"] + 1e-9 and F["cap"] - Dx.max() < 1e-3, (Dx.max(), F["cap"])
    gx, gy = np.meshgrid(np.linspace(-0.4, 0.4, 801), np.linspace(-0.35, 0.6, 951))
    Dg = D_field(gx, gy)
    assert abs(np.nanmin(Dg) - F["Dmin"]) < 1e-5               # 第二種算法：格點最小值＝n log n
    # 04：n = 4、μ = 0
    t, lx, lw = n4_orbit()
    x = np.exp(lx)
    assert np.ptp(x[:, 0] * x[:, 2]) < 1e-8 and np.ptp(x[:, 1] * x[:, 3]) < 1e-8
    assert f"{N['n4_x1x3']:.2f}" == "0.12" and f"{N['n4_x2x4']:.4f}" == "0.0225"
    d = np.linalg.norm(x - x[0], axis=1)
    lm = np.nonzero((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:]) & (t[1:-1] > 5))[0] + 1
    assert abs(t[lm[0]] - N["n4_period"]) < 0.03 and f"{N['n4_period']:.2f}" == "13.72", (t[lm[0]], N["n4_period"])
    assert lw[-1, 0] < -100 and lw[-1, 2] < -100 and lw[-1, 1] > -2 and lw[-1, 3] > -2      # w 退到邊 {2, 4}
    for (t, lx, lw, j), x0 in zip(n4_family(), N4_STARTS):                                  # 另 9 個起點：同一個規則
        x = np.exp(lx)
        assert np.ptp(x[:, 0] * x[:, 2]) < 1e-8 and np.ptp(x[:, 1] * x[:, 3]) < 1e-8
        assert np.linalg.norm(x[j] - x[0]) < 2e-3 and abs(t[j] - first_return(t, x, tol=2e-3)[0]) < 1e-9
        dd = x0[0] * x0[2] - x0[1] * x0[3]
        e = lw[-1]
        if dd > 0.01:
            assert e[0] < -20 and e[2] < -20 and e[1] > -3 and e[3] > -3, (x0, e)
        elif dd < -0.01:
            assert e[1] < -20 and e[3] < -20 and e[0] > -3 and e[2] > -3, (x0, e)
        else:
            assert abs(dd) < 1e-12 and e.min() > -3, (x0, e)
    o = R.load("ode")
    sl = np.polyfit(o["n4_t"][o["n4_t"] > 1000], o["n4_minlogw"][o["n4_t"] > 1000], 1)[0]
    assert abs(-sl - N["n4_rate"]) < 0.002 and f"{N['n4_rate']:.3f}" == "0.196", (sl, N["n4_rate"])
    assert f"{N['n4_minlogw_T4000']:.1f}" == "-786.4" and abs(N["n4_minlogw_T4000"] - (-N["n4_rate"] * 4000 - math.log(4))) < 1.5
    # 05：Π 與反變換；邊界 min x = ε；越貼邊的像越遠
    reach = []
    for e in EPS:
        P = eps_triangle(e)
        Y = R.Pi(P)
        assert np.abs(R.Pi_inv(Y) - P).max() < 1e-12 and abs(P.min(1).max() - e) < 1e-12
        reach.append(np.abs(Y).max())
    assert all(a > b for a, b in zip(reach, reach[1:]))
    # 06：體積（變分方程 det = 1）；每個點的 H 守恆
    tf, Yf, Hf = filament()
    assert N["vol_detM_dev"] < 1e-9 and np.abs(Hf - Hf[:, :1]).max() < 1e-6
    # 07：回返紀錄（npz）一直刷新；畫面上的四個數字
    for key, a2000, af in (("near", "3.1", "4.1"), ("mid", "2.0", "2.6")):
        rec = o[f"rec_{key}"]
        assert (np.diff(rec[:, 1]) < 0).all() and (np.diff(rec[:, 0]) > 0).all()
        assert f"{N[f'rec_{key}_T2000']:.1e}".startswith(a2000) and f"{N[f'rec_{key}_final']:.1e}".startswith(af)
        assert abs(rec[rec[:, 0] <= 2000, 1][-1] - N[f"rec_{key}_T2000"]) < 1e-15
    # 08：n = 5 的 14 條軌道 H 和 npz（T = 2000 的同一個積分器）相同；下限
    X5, H5 = div5_orbits()
    assert np.abs(H5[:, -1] - o["div5_H"]).max() < 1e-6 and np.abs(H5 - H5[:, :1]).max() < 1e-5
    assert f"{N['div5_H'][0]:.2f}" == "9.32" and f"{N['div5_H'][-1]:.2f}" == "18.46"
    assert all(m > b for m, b in zip(N["div5_minlx"], N["div5_bound"]))
    assert all(np.log(X5[i]).min() >= N["div5_minlx"][i] - 1e-9 for i in range(14))
    hc, hn = div5_H_at()
    assert abs(hc - hn) < 1e-9 and abs(hc - N["div5_H_at_1e-6"]) < 1e-12 and f"{hc:.2f}" == "20.17"
    # 09：兩個週期：閉式、中心 Jacobian 的數值特徵值、Sage 的特徵多項式
    want = {0.02: ("10.81", "1643"), 0.1: ("10.54", "337.0"), 0.3: ("9.97", "118.8"), 1.0: ("8.61", "41.3")}
    ratios = {0.02: "152", 0.1: "32.0", 0.3: "11.9", 1.0: "4.8"}
    for m in MUS9:
        pf, ps = R.periods(3, m)
        ev = np.abs(np.linalg.eigvals(R.center_jacobian(3, m)).imag)
        assert abs(2 * math.pi / ev.max() - pf) < 1e-6 and abs(2 * math.pi / ev.min() - ps) < 1e-3 * ps, (m, ev)
        assert f"{pf:.2f}" == want[m][0] and (f"{ps:.0f}" if ps > 1000 else f"{ps:.1f}") == want[m][1], (m, pf, ps)
        rr = ps / pf
        assert (f"{rr:.0f}" if rr > 100 else f"{rr:.1f}") == ratios[m], (m, rr)
        _, _, t, x, w = petal(m)
        assert np.abs(x - C3).max() < 0.03
    # 10：異質 μ_i（npz 的紀錄）
    assert f"{N['mui_minlx_final'][0]:.2f}" == "-2.16" and f"{N['mui_minlx_T40000'][1]:.2f}" == "-7.09"
    assert f"{N['mui_minlx_final'][1]:.1f}" == "-125.7"
    Xm, Hm = mui_orbits()
    assert np.ptp(Hm[0]) < 1e-6 and np.ptp(Hm[1]) > 0.05          # 同 μ 有守恆量；異質沒有
    mi = R.load("mui")
    assert np.allclose(mi["mus"][1], [0.5, 0.5, 1.5]) and np.allclose(mi["x0"][0], [0.6, 0.25, 0.15])
    # 11：五種延遲（和 npz 同一個積分器 → H(300) 相同）
    want11 = dict(V0="3.84", V1="10.00", V2="10.01", V3="45.2", V4="20.7", V5="8.71")
    dl = R.load("delay")
    for V, (t, x, Hh, lx) in delay_orbits().items():
        assert abs(Hh[-1] - dl[f"v11_{V}_H"][-1]) < 1e-8, (V, Hh[-1], dl[f"v11_{V}_H"][-1])
        val = N["v11_H_T300"][V]
        assert (f"{val:.1f}" if val > 20 else f"{val:.2f}") == want11[V], (V, val)
    # 12：小延遲棘輪
    assert [f"{v:.4f}" for v in N["sd_ratio"]] == ["1.0003", "1.0010", "1.0041", "1.0088"]
    assert f"{N['sd_H_tau02_T1000']:.2f}" == "7.28" and N["sd_taus"] == [0.05, 0.1, 0.2, 0.4]
    hz = [round(v) for v in N["h_tauxtH1"]]
    assert hz == [100, 100, 100, 100], N["h_tauxtH1"]
    # 13：根雲；穿越點上 F(iν, τ) = 0；τc 閉式＝第一個穿越
    tc, zc = root_cloud()
    for z, tau in zip(zc[::7], tc[::7]):
        F, _ = R.char_F(3 * z, 3, 1, MU, tau, "V1")
        F2, _ = R.char_F(3 * np.conj(z), 3, 1, MU, tau, "V1")
        assert min(abs(F), abs(F2)) < 1e-9
    cr = R.crossings(3, 1, MU, 40.0)
    assert [f"{c['tau']:.2f}" for c in cr] == ["5.64", "10.54", "16.91", "21.08", "28.18", "31.63", "39.45"]
    for c in cr:
        F, _ = R.char_F(1j * c["nu"], 3, 1, MU, c["tau"], "V1")
        assert abs(F) < 1e-12
    assert abs(cr[0]["tau"] - R.tau_c(3, MU)) < 1e-12 and f"{R.tau_c(3, 0.5):.2f}" == "6.90"
    # 14：向量化計數＝R 的純量公式＝輻角原理（抽樣）
    rng = np.random.default_rng(14)
    for tau, mu in zip(rng.uniform(0.1, 40, 40), rng.uniform(0.005, 1.0, 40)):
        assert count_grid(tau, mu) == R.rhp_count_formula(3, mu, tau)
    for tau, mu in ((1.0, 0.1), (6.0, 0.1), (12.0, 0.1), (20.0, 0.5), (36.0, 0.1), (30.0, 0.9)):
        w = sum(R.rhp_count_winding(3, k, mu, tau) for k in (1, 2))
        assert w == count_grid(tau, mu), (tau, mu, w, count_grid(tau, mu))
    G = count_grid(*np.meshgrid(np.linspace(0.05, 40, 400), np.linspace(0.005, 1.0, 200)))
    assert G.min() == 2 and G.max() == 12
    assert abs(tau_c_curve(0.1) - N["tau_c"][0.1]) < 1e-12 and abs(tau_c_curve(0.5) - N["tau_c"][0.5]) < 1e-12
    assert N["jump_mu01"][0] < N["tau_c"][0.1] < N["jump_mu01"][1] and N["jump_mu05"][0] < N["tau_c"][0.5] < N["jump_mu05"][1]
    # 15：兩種命運
    t, x1, w1, x8, w8 = fate_points()
    assert f"{N['tau1_minlx_T20000']:.1f}" == "-103.9" and f"{N['tau1_minlw_T20000']:.1f}" == "-66.9"
    assert f"{N['tau8_minlx_T20000']:.2f}" == "-1.74" and f"{N['tau8_minlw_T20000']:.1f}" == "-30.8"
    eqs = fate_B_eqs()
    assert np.abs(eqs[0] - np.array([1, 1 + MU, 1 - MU]) / 3).max() < 1e-12
    late = x8[t > 1000]
    dist = np.min([np.linalg.norm(late - e, axis=1) for e in eqs], axis=0)
    assert np.median(dist) < 1e-3, np.median(dist)
    wl = w8[t > 1000]                                          # 環境大多停在某個頂點附近，而且三個頂點輪流
    assert np.median(wl.max(1)) > 0.99 and (wl.max(1) > 0.9).mean() > 0.7 and len(set(wl.argmax(1))) == 3
    # 16：√t
    b1, b2, r2a, r2b, a1 = sqrt_fit()
    assert abs(b1 - b2) < 1e-9 and abs(r2a - r2b) < 1e-9 and abs(b1 - N["H2_slope_tau1"]) < 1e-12
    assert f"{b1:.3f}" == "0.680" and f"{r2a:.5f}" == "0.99998" and f"{N['H_tau1_T20000']:.1f}" == "116.1"
    # Sage
    sg = sage()
    if sg is None:
        print("rps_forms：Sage 未對照（找不到 sage_check/rps_forms_sage.json）")
    else:
        for m, (pf, ps) in zip(MUS9, sg["periods"]):
            a, b = R.periods(3, m)
            assert abs(a - pf) < 1e-10 and abs(b - ps) < 1e-8 * b, (m, a, pf, b, ps)
        assert sg["n4_products_conserved"] and sg["static_product_conserved"]
        for tau, roots in zip(SAGE_TAUS, sg["roots"]):
            mine = R.char_roots(3, 1, MU, tau, "V1", **CLOUD_BOX)
            mine = mine[(mine.real >= SAGE_BOX["re"][0]) & (mine.real <= SAGE_BOX["re"][1]) & (np.abs(mine.imag) <= SAGE_BOX["im"][1])]
            sr = np.array([complex(a, b) for a, b in roots])
            assert len(sr) == len(mine), (tau, len(sr), len(mine))
            for z in mine:
                assert np.abs(sr - z).min() < 1e-9, (tau, z)
        assert abs(sg["tau_c"] - R.tau_c(3, MU)) < 1e-12
    print(f"rps_forms.check：全部通過（{time.time() - t0:.1f} 秒）")


if __name__ == "__main__":
    if "--sage-input" in sys.argv:
        sage_input()
    else:
        check()
