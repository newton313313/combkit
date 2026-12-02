# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_apps.py 複製；請改 lynch_ds 那份再同步。
"""
ds_apps.py —— Lynch《Dynamical Systems with Applications using Python》應用章（第 16、20、21 章共用；第 16 章的場景別名 D16）
（純 Python＋numpy／scipy／sympy／contourpy；不 import manim；numba 不需要（全章最慢的是一條 4 萬步的掃描，純 Python 約 0.1 秒）。
第 16 章的基礎代理人建立；後面的章往下加一節（標題照「第 16 章」這節寫），不要改前面的節；check() 分節 check16、check20…，card_values 的 part 加新名字。）

第 16 章：電磁波與光學共振腔（書 pp. 403–432；公式與書上錯誤見 ref\\md\\ch16_formulas.md，計畫見 notes\\plan_ch16.md；`from utils import ds_apps as D16`）

**號的約定（全章固定）**：映射一律寫成 (16.11) 的樣子 E_{n+1} = A + B E_n exp(i(|E_n|² − φ))（Program 16c、圖 16.16、習題 16.9 也是這個號）；
書上 (16.8)、(16.9) 寫 +φ_L，要用那個號就給 phi = −φ_L。I ＝ |E_S|²（環內穩態強度，書上圖的「Output」）；A² ＝ |A|²（書上圖的「Input」）。
A 是複數也可以：E ↦ e^{iα}E 把參數 A 變成 e^{iα}A，強度完全一樣（非書上），所以書上 (16.10) 取 A 實數、Program 16c 取 A = i√(1−κ)E_in 畫出同一張圖。
倍率＝線性化 2×2 矩陣（實的 Jacobian）的特徵值 μ（書上寫 e^{λt_R}）；這個映射不是全純的（轉角依 |E|²），所以不像第 15 章只有一個倍率 f′(z)。

物理（16.1–16.3）
    EPS0、MU0（CODATA 2018）、C_LIGHT = 1/√(ε0 μ0)；FIBER = dict(lam0, r2, Aeff, L)（p. 413）；KAPPA = 0.0225、B_BOOK = 0.15
    kerr_coef(r2, L, lam0, Aeff) = 2π r2 L/(λ0 Aeff)（p. 413 的 φ_NL 係數，0.345913，也是 Program 16c 的 C）
    round_trip(L, r0) = r0 L / c；loss_factor(db_per_km, L) 一圈剩下的功率比例
    maxwell_sympy() -> dict    sympy：curl curl = grad div − Laplacian、平面波滿足 ∇²E + ε0μ0ω²E = 0 ⇔ |k| = ω/c、時諧形式的號（全部 True）
    coupler(kappa) -> 2×2      (16.5)、(16.6) 的耦合器矩陣 [[√κ, i√(1−κ)], [i√(1−κ), √κ]]（么正：功率守恆，非書上）
映射（16.9）–（16.11）
    sfr(E, A, B, phi=0.0)                       一步（numpy 向量化）
    sfr_real(x, y, A, B)                        (16.10)（φ = 0，A 實數）
    orbit(A, B, E0, n, phi=0.0) -> (n+1,) complex      直接迭代（純 Python）
    round_trip_path(E, A, B, phi=0.0, n=60) -> complex  一圈的幾何（非書上）：從 E 沿對數螺線轉 |E|² − φ、縮成 B 倍，再直走加上 A；給 DD.track_dot
    inverse(E, A, B, phi=0.0)                   反映射（習題 16.3）
雙穩定與穩定性（16.12）–（16.19）
    steady_A2(I, B, phi=0.0) = I(1 + B² − 2B cos(I − φ))（式 16.12）
    slope_D(I, B, phi=0.0) = 1 + B² + 2B(I sin(I − φ) − cos(I − φ))（式 16.13，D = d|A|²/d|E_S|²）
    fix_of_I(I, A, B, phi=0.0) = A/(1 − B e^{i(I−φ)})（非書上：每個 I 根給一個不動點）
    fixed_points(A, B, phi=0.0, I_max=None) -> list[complex]   一維求根（依 I 排序）；fixed_points_2d(A, B, phi=0.0, seeds=40)：二維 fsolve（第二法；不動點都在定理 1 的圓盤裡）
    jac(E, B, phi=0.0) 解析 2×2；jac_fd(E, A, B, phi=0.0) 中心差分；wirtinger(E, B, phi) -> (a, b)：ξ′ = aξ + b ξ̄（非書上）
    mults(E, B, phi=0.0) -> (μ1, μ2)            λ² − 2Re(a)λ + |a|² − |b|² = 0；|a|² − |b|² = B²（非書上）；複數時 Im μ1 > 0，實數時 μ1 較大
    mults_of_I(I, B, phi=0.0)                    同上，只用 I：μ² − (1 + B² − D)μ + B² = 0（式 16.18）
    regions(B, phi=0.0, I_max=40.0) -> dict(bis=[(I0, I1, A2lo, A2hi)…], uns=[…])  D < 0 與 D > 2(1+B²) 的區間
    table_row(B) -> dict(bis1, uns1, bis2, uns2)（各 (lo, hi)，A² 的單位；表 16.1 的一列）
    B_UNSTABLE_LOW、B_BISTABLE_LOW   低強度的不穩定區（I ≈ 2）出現的門檻 B = 0.2201、第一個 D < 0 區出現的門檻 B = 0.0990（非書上）
掃描（第一、第二迭代法）
    ramp(B, a2_max, N, phi=0.0, E0=0j, shape="tri", width=None, coef=1.0, ascale=1.0, a_phase=0.0) -> dict(P_up, I_up, P_dn, I_dn)
        第二迭代法：輸入（A² 或功率 P）0 → a2_max 走 N 步、再走 N 步回來；每一步用上一步的 E。coef＝相位係數（Program 16c 是 C²），
        ascale＝A² 與輸入的比（Program 16c 是 1 − κ）；shape="gauss"：A² = a2_max·exp(−b x²)（習題 16.8，width = 1/√b 以步數計）
    jumps(P, I, thr=0.5) -> list[(P, I_before, I_after)]   相鄰兩步強度差 > thr 的地方
    first_method(B, a2s, burn=600, keep=48, phi=0.0, E0=0j) -> (A2 (m·keep,), I (m·keep,))   第一迭代法（numpy 對所有參數一起迭代）
    prog16c(phi, half_N=1999, kappa=0.0225, C=0.345913, Pmax=120.0, printed_down=False) -> (up (n,2), down (n,2))
        Program 16c 的照抄版（上升那一行補上括號；printed_down=True 照印的排版：下降那一行的 + √κE2 是單獨一行，回饋被丟掉）
    prog16a(A, B, n=100) -> (x, y, z1, z2)（照抄的格點）；fix_curves(A, B, n=400) -> (runs1, runs2)：兩條等高線 z1 = 0、z2 = 0 的折線（給 DD.poly_lines）
吸引子
    disc_radius(A, B) = |A|B/(1−B)（定理 16.1；非書上的一行證明：|E′ − A| = B|E| ≤ B(|A| + R) = R）
    attractor(A, B, n=5000, burn=500, E0=None, phi=0.0) -> complex 陣列；prog16b(A, B, n) 照 Program 16b（起點 (A, 0)、不丟暫態）
    lyap(A, B, n=60000, burn=1000, phi=0.0) -> (h1, h2)（切向量＋Gram–Schmidt）；lyap_fd(A, B, n, burn, d0) 兩條鄰近軌道（第二法）；h1 + h2 = 2 ln B
其他
    ikeda_C(E, A, B, C, phi)、ex4_lhs_rhs(E_S, A, B, C, phi)（習題 16.4）；ex5_residual(seed)（習題 16.5，亂數驗證）；ch12_link(A, B, theta)（第 12 章 Ikeda 時滯方程的非線性項）
畫面數字
    card16(part) -> dict（＝ card_values(part)[part]，算一次就記住）：wave、ring、fixed、mult、ramp、chaos；key 全表在 ref\\md\\ch16_formulas.md §8
    check16()   第 16 章全部驗證（check() 也跑它）；`python utils/ds_apps.py` 印「ds_apps 全部驗證通過」
"""
import cmath
import math
import sys
from pathlib import Path

import numpy as np

if __name__ == "__main__":                 # 直接執行時也能 import 同目錄的模組（照 ds_maps；之後的章若用 numba cache 也需要）
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# ====================================================================== 第 16 章：電磁波與光學共振腔
EPS0 = 8.8541878128e-12          # F/m（CODATA 2018）
MU0 = 1.25663706212e-6           # N/A²（CODATA 2018）
C_LIGHT = 1.0 / math.sqrt(EPS0 * MU0)
FIBER = dict(lam0=1.55e-6, r2=3.2e-20, Aeff=30e-12, L=80.0)
KAPPA = 0.0225
B_BOOK = 0.15


def kerr_coef(r2=FIBER["r2"], L=FIBER["L"], lam0=FIBER["lam0"], Aeff=FIBER["Aeff"]):
    """p. 413：φ_NL = 2π r2 L /(λ0 A_eff) · |E1|²（|E1|² 以瓦計）的係數。"""
    return 2 * math.pi * r2 * L / (lam0 * Aeff)


def round_trip(L=FIBER["L"], r0=1.45):
    """t_R = r0 L / c（p. 413）；r0 是纖芯的折射率（書上沒給數值）。"""
    return r0 * L / C_LIGHT


def loss_factor(db_per_km=0.2, L=FIBER["L"]):
    """一圈之後剩下的功率比例（p. 412 的 0.2 dB/km）。"""
    return 10 ** (-db_per_km * L / 1000 / 10)


def coupler(kappa=KAPPA):
    """(16.5)、(16.6)：(E1, Eout) = M (E2, Ein)。"""
    s, c = math.sqrt(kappa), math.sqrt(1 - kappa)
    return np.array([[s, 1j * c], [1j * c, s]])


def maxwell_sympy():
    """sympy 驗證 16.1 的推導 -> dict（每一項都應為 True）。"""
    import sympy as sp
    x, y, z, t = sp.symbols("x y z t", real=True)
    w, e0, m0 = sp.symbols("omega epsilon_0 mu_0", positive=True)
    kx, ky, kz = sp.symbols("k_x k_y k_z", real=True)
    X = (x, y, z)

    def curl(F):
        return sp.Matrix([sp.diff(F[2], y) - sp.diff(F[1], z), sp.diff(F[0], z) - sp.diff(F[2], x), sp.diff(F[1], x) - sp.diff(F[0], y)])

    def div(F):
        return sum(sp.diff(F[i], X[i]) for i in range(3))

    def lap(F):
        return sp.Matrix([sum(sp.diff(F[j], v, 2) for v in X) for j in range(3)])

    def grad(f):
        return sp.Matrix([sp.diff(f, v) for v in X])
    f1, f2, f3 = [sp.Function(n)(x, y, z) for n in ("F1", "F2", "F3")]
    F = sp.Matrix([f1, f2, f3])
    ident = sp.simplify(curl(curl(F)) - (grad(div(F)) - lap(F))) == sp.zeros(3, 1)
    # 平面波 E = E0 exp(i(ωt − k·r))，E0 ⟂ k：∇²E + ε0μ0ω²E = (ε0μ0ω² − |k|²)E
    a, b = sp.symbols("a b")
    k = sp.Matrix([kx, ky, kz])
    E0 = sp.Matrix([a, b, -(a * kx + b * ky) / kz])          # E0·k = 0
    ph = sp.exp(sp.I * (w * t - kx * x - ky * y - kz * z))
    E = E0 * ph
    resid = sp.simplify((lap(E) + e0 * m0 * w ** 2 * E) - (e0 * m0 * w ** 2 - (kx ** 2 + ky ** 2 + kz ** 2)) * E)
    wave = resid == sp.zeros(3, 1)
    divfree = sp.simplify(div(E)) == 0
    # 時諧的號：取 H = (k × E)/(ω μ0) 時 ∇×E + iωμ0 H = 0；又 ∇×H − iωε0 E = 0 ⇔ |k|² = ε0μ0ω²
    H = k.cross(E) / (w * m0)
    far = sp.simplify(curl(E) + sp.I * w * m0 * H) == sp.zeros(3, 1)
    amp = sp.simplify((curl(H) - sp.I * w * e0 * E) - sp.I * (kx ** 2 + ky ** 2 + kz ** 2 - e0 * m0 * w ** 2) / (w * m0) * E)
    amp_ok = amp == sp.zeros(3, 1)
    # 取兩次旋度：∇×(∇×E) = −iωμ0 ∇×H = ω²ε0μ0 E，且 ∇×∇×E = −∇²E（∇·E = 0）
    cc = sp.simplify(curl(curl(E)) + lap(E)) == sp.zeros(3, 1)
    return dict(identity=bool(ident), wave=bool(wave), divfree=bool(divfree), faraday=bool(far), ampere=bool(amp_ok), curlcurl=bool(cc))


def sfr(E, A, B, phi=0.0):
    """(16.11)：A + B E exp(i(|E|² − φ))；numpy 向量化。"""
    E = np.asarray(E, complex)
    return A + B * E * np.exp(1j * (np.abs(E) ** 2 - phi))


def sfr_real(x, y, A, B):
    """(16.10)（φ = 0，A 實數）-> (x′, y′)。"""
    r2 = x * x + y * y
    c, s = np.cos(r2), np.sin(r2)
    return A + B * (x * c - y * s), B * (x * s + y * c)


def orbit(A, B, E0, n, phi=0.0):
    """直接迭代 [E_0, …, E_n]（純 Python）。"""
    E = complex(E0)
    out = [E]
    for _ in range(n):
        E = A + B * E * cmath.exp(1j * (E.real * E.real + E.imag * E.imag - phi))
        out.append(E)
    return np.array(out)


def round_trip_path(E, A, B, phi=0.0, n=60):
    """一圈的幾何（非書上）：先沿對數螺線 E·B^s·e^{is(|E|²−φ)}（s: 0→1），再直線加上 A。-> complex (2n,)。"""
    E = complex(E)
    th = abs(E) ** 2 - phi
    s = np.linspace(0, 1, n)
    spiral = E * B ** s * np.exp(1j * s * th)
    line = spiral[-1] + np.linspace(0, 1, n) * A
    return np.concatenate([spiral, line])


def inverse(E, A, B, phi=0.0):
    """習題 16.3：E_n = ((E_{n+1} − A)/B) exp(−i(|E_{n+1} − A|²/B² − φ))。"""
    w = (np.asarray(E, complex) - A) / B
    return w * np.exp(-1j * (np.abs(w) ** 2 - phi))


def steady_A2(I, B, phi=0.0):
    """式 (16.12)：|A|² = I(1 + B² − 2B cos(I − φ))。"""
    I = np.asarray(I, float)
    return I * (1 + B * B - 2 * B * np.cos(I - phi))


def slope_D(I, B, phi=0.0):
    """式 (16.13)：D = d|A|²/dI = 1 + B² + 2B(I sin(I − φ) − cos(I − φ))。"""
    I = np.asarray(I, float)
    return 1 + B * B + 2 * B * (I * np.sin(I - phi) - np.cos(I - phi))


def fix_of_I(I, A, B, phi=0.0):
    """穩態強度 I 對應的不動點 E = A/(1 − B e^{i(I−φ)})（非書上）。"""
    return A / (1 - B * np.exp(1j * (np.asarray(I, float) - phi)))


def _roots(g, a, b, n=200001):
    from scipy.optimize import brentq
    x = np.linspace(a, b, n)
    y = g(x)
    idx = np.nonzero(np.sign(y[:-1]) != np.sign(y[1:]))[0]
    return [brentq(g, x[i], x[i + 1], xtol=1e-15, rtol=1e-15) for i in idx]


def fixed_points(A, B, phi=0.0, I_max=None):
    """一維求根：|A|² = steady_A2(I) 的每一個根 I > 0 給一個不動點（依 I 排序）。I ≤ |A|²/(1−B)²。"""
    a2 = abs(A) ** 2
    top = a2 / (1 - B) ** 2 * 1.0001 + 1e-9 if I_max is None else I_max
    n = int(max(20001, 4000 * top))
    I = _roots(lambda s: steady_A2(s, B, phi) - a2, 1e-14, top, n)
    return [complex(fix_of_I(s, A, B, phi)) for s in I]


def fixed_points_2d(A, B, phi=0.0, seeds=40):
    """二維 fsolve（第二法）：起點鋪滿定理 16.1 的圓盤 |E − A| ≤ |A|B/(1−B)，去重後依 |E|² 排序。"""
    from scipy.optimize import fsolve
    R = disc_radius(A, B) * 1.02 + 1e-6
    found = []

    def F(p):
        w = sfr(p[0] + 1j * p[1], A, B, phi) - (p[0] + 1j * p[1])
        return [w.real, w.imag]
    for u in np.linspace(-R, R, seeds):
        for v in np.linspace(-R, R, seeds):
            if u * u + v * v > R * R:
                continue
            z0 = A + u + 1j * v
            p, info, ier, _ = fsolve(F, [z0.real, z0.imag], full_output=True, xtol=1e-14)
            if ier != 1:
                continue
            z = p[0] + 1j * p[1]
            if abs(sfr(z, A, B, phi) - z) < 1e-10 and all(abs(z - q) > 1e-7 for q in found):
                found.append(z)
    return sorted(found, key=lambda z: abs(z) ** 2)


def jac(E, B, phi=0.0):
    """(16.10) 的解析 Jacobian（φ 一般化）。"""
    x, y = E.real, E.imag
    I = x * x + y * y
    c, s = math.cos(I - phi), math.sin(I - phi)
    u, v = x * c - y * s, x * s + y * c              # B·(u, v) 是 E′ − A
    return np.array([[B * (c - 2 * x * v), B * (-s - 2 * y * v)],
                     [B * (s + 2 * x * u), B * (c + 2 * y * u)]])


def jac_fd(E, A, B, phi=0.0, h=1e-6):
    """中心差分 Jacobian（第二法）。"""
    out = np.zeros((2, 2))
    for j, d in enumerate((h, 1j * h)):
        w = (sfr(E + d, A, B, phi) - sfr(E - d, A, B, phi)) / (2 * h)
        out[:, j] = [w.real, w.imag]
    return out


def wirtinger(E, B, phi=0.0):
    """ξ′ = aξ + b ξ̄（式 16.16 一般化）：a = B e^{iθ}(1 + iI)、b = iB E² e^{iθ}，θ = I − φ。"""
    I = abs(E) ** 2
    e = cmath.exp(1j * (I - phi))
    return B * e * (1 + 1j * I), 1j * B * E * E * e


def _pair(tr, det):
    d = cmath.sqrt(tr * tr - 4 * det)
    m1, m2 = (tr + d) / 2, (tr - d) / 2
    if abs(m1.imag) > 1e-13:
        return (m1, m2) if m1.imag > 0 else (m2, m1)
    m1, m2 = complex(m1.real, 0), complex(m2.real, 0)
    return (m1, m2) if m1.real >= m2.real else (m2, m1)


def mults(E, B, phi=0.0):
    """倍率（實 Jacobian 的特徵值）：μ² − 2Re(a)μ + |a|² − |b|² = 0。"""
    a, b = wirtinger(E, B, phi)
    return _pair(2 * a.real, abs(a) ** 2 - abs(b) ** 2)


def mults_of_I(I, B, phi=0.0):
    """式 (16.18)：μ² − (1 + B² − D)μ + B² = 0 -> (N,2) complex（給 MultiplierDisk.track）。"""
    I = np.atleast_1d(np.asarray(I, float))
    tr = 1 + B * B - slope_D(I, B, phi)
    return np.array([_pair(complex(t), B * B) for t in tr])


def regions(B, phi=0.0, I_max=40.0):
    """D < 0（雙穩定）與 D > 2(1+B²)（不穩定）的 I 區間與對應的 A² 範圍 -> dict(bis, uns)。"""
    n = int(8000 * I_max)
    r0 = _roots(lambda s: slope_D(s, B, phi), 1e-12, I_max, n)
    r1 = _roots(lambda s: slope_D(s, B, phi) - 2 * (1 + B * B), 1e-12, I_max, n)
    if slope_D(1e-12, B, phi) < 0:
        r0 = [0.0] + r0
    if slope_D(1e-12, B, phi) > 2 * (1 + B * B):
        r1 = [0.0] + r1

    def pack(r):
        out = []
        for a, b in zip(r[::2], r[1::2]):
            va, vb = float(steady_A2(a, B, phi)), float(steady_A2(b, B, phi))
            out.append((a, b, min(va, vb), max(va, vb)))
        return out
    return dict(bis=pack(r0), uns=pack(r1))


def table_row(B):
    """表 16.1 的一列（A² 的單位，前兩個雙穩定區、前兩個不穩定區）。"""
    R = regions(B)
    return dict(bis1=R["bis"][0][2:], uns1=R["uns"][0][2:], bis2=R["bis"][1][2:], uns2=R["uns"][1][2:])


def _thresholds():
    from scipy.optimize import minimize_scalar
    g = lambda s: s * math.sin(s) - math.cos(s)        # noqa: E731
    hi = -minimize_scalar(lambda s: -g(s), bounds=(1.0, 3.0), method="bounded", options=dict(xatol=1e-12)).fun
    lo = minimize_scalar(g, bounds=(4.0, 6.0), method="bounded", options=dict(xatol=1e-12)).fun
    return hi - math.sqrt(hi * hi - 1), -lo - math.sqrt(lo * lo - 1)


B_UNSTABLE_LOW, B_BISTABLE_LOW = _thresholds()


def ramp(B, a2_max, N, phi=0.0, E0=0j, shape="tri", width=None, coef=1.0, ascale=1.0, a_phase=0.0):
    """第二迭代法（見檔頭）。回傳的 P 是「輸入」（A² 或功率），I 是 |E|²。"""
    E = complex(E0)
    rot = cmath.exp(1j * a_phase)
    if shape == "tri":
        up = a2_max * np.arange(N) / N
        dn = a2_max * (N - np.arange(N)) / N
    else:                                           # 高斯脈衝：峰在第 N 步
        w = float(width if width is not None else N / 2.5)
        k = np.arange(2 * N) - N
        g = a2_max * np.exp(-(k / w) ** 2)
        up, dn = g[:N], g[N:]
    out = []
    for seq in (up, dn):
        I_ = np.empty(len(seq))
        for i, P in enumerate(seq):
            A = rot * math.sqrt(ascale * P)
            E = A + B * E * cmath.exp(1j * (coef * (E.real * E.real + E.imag * E.imag) - phi))
            I_[i] = E.real * E.real + E.imag * E.imag
        out.append(I_)
    return dict(P_up=up, I_up=out[0], P_dn=dn, I_dn=out[1])


def jumps(P, I, thr=0.5):
    """相鄰兩步 |ΔI| > thr 的地方 -> [(P, I_before, I_after)]。"""
    d = np.abs(np.diff(I))
    return [(float(P[i]), float(I[i]), float(I[i + 1])) for i in np.nonzero(d > thr)[0]]


def first_method(B, a2s, burn=600, keep=48, phi=0.0, E0=0j):
    """第一迭代法：每個 A² 從同一個起點走 burn 步，記下之後 keep 步的 |E|²。"""
    a2s = np.asarray(a2s, float)
    A = np.sqrt(a2s)
    E = np.full(len(a2s), complex(E0))
    for _ in range(burn):
        E = A + B * E * np.exp(1j * (E.real ** 2 + E.imag ** 2 - phi))
    rec = np.empty((keep, len(a2s)))
    for k in range(keep):
        E = A + B * E * np.exp(1j * (E.real ** 2 + E.imag ** 2 - phi))
        rec[k] = E.real ** 2 + E.imag ** 2
    return np.tile(a2s, keep), rec.ravel()


def prog16c(phi=math.pi, half_N=1999, kappa=0.0225, C=0.345913, Pmax=120.0, printed_down=False):
    """Program 16c 照抄（上升那行補括號）。printed_down=True：照印的排版，下降時 E1 沒有 + √κ E2。-> (up (n,2), down (n,2))。"""
    N = 2 * half_N + 1
    N1 = 1 + half_N
    E1 = 0j
    up, dn = [], []
    for n in range(half_N):
        E2 = E1 * cmath.exp(1j * (abs(C * E1) ** 2 - phi))
        E1 = 1j * math.sqrt(1 - kappa) * math.sqrt(n * Pmax / N1) + math.sqrt(kappa) * E2
        up.append((n, abs(E1) ** 2))
    for n in range(N1, N):
        E2 = E1 * cmath.exp(1j * (abs(C * E1) ** 2 - phi))
        E1 = 1j * math.sqrt(1 - kappa) * math.sqrt(2 * Pmax - n * Pmax / N1)
        if not printed_down:
            E1 = E1 + math.sqrt(kappa) * E2
        dn.append((N - n, abs(E1) ** 2))
    up, dn = np.array(up, float), np.array(dn, float)
    up[:, 0] *= Pmax / N1                            # 橫軸換成輸入功率（Program 16c 用刻度標籤做同一件事）
    dn[:, 0] *= Pmax / N1
    return up, dn


def line_break_syntax():
    """非書上的最小例子：行尾是二元運算子、沒有括號 -> SyntaxError；下一行以 + 開頭 -> 合法但是單獨的一句。-> (第一種是否 SyntaxError, 第二種的值)。"""
    try:
        compile("x = 1 +\n    2\n", "<t>", "exec")
        bad = False
    except SyntaxError:
        bad = True
    ns = {}
    exec("x = 1\n+ 2\n", ns)
    return bad, ns["x"]


def prog16a(A=2.2, B=0.15, n=100):
    """Program 16a 的格點：mgrid[0:4:n j, -4:4:n j]。"""
    x, y = np.mgrid[0:4:n * 1j, -4:4:n * 1j]
    z1 = A + B * x * np.cos(x ** 2 + y ** 2) - B * y * np.sin(x ** 2 + y ** 2) - x
    z2 = B * x * np.sin(x ** 2 + y ** 2) + B * y * np.cos(x ** 2 + y ** 2) - y
    return x, y, z1, z2


def fix_curves(A, B, n=400, xlim=(0.0, 4.0), ylim=(-4.0, 4.0)):
    """圖 16.10 的兩條曲線（z1 = 0、z2 = 0）-> (runs1, runs2)，每條是 (m,2) 折線串列。"""
    import contourpy
    xs, ys = np.linspace(*xlim, n), np.linspace(*ylim, int(n * (ylim[1] - ylim[0]) / (xlim[1] - xlim[0])))
    X, Y = np.meshgrid(xs, ys)
    R2 = X ** 2 + Y ** 2
    Z1 = A + B * X * np.cos(R2) - B * Y * np.sin(R2) - X
    Z2 = B * X * np.sin(R2) + B * Y * np.cos(R2) - Y
    out = []
    for Z in (Z1, Z2):
        gen = contourpy.contour_generator(xs, ys, Z)
        out.append([np.asarray(r) for r in gen.lines(0.0) if len(r) > 2])
    return out


def disc_radius(A, B):
    """定理 16.1：|A|B/(1−B)。"""
    return abs(A) * B / (1 - B)


def attractor(A, B, n=5000, burn=500, E0=None, phi=0.0):
    """丟掉 burn 步暫態之後的 n 點。"""
    z = orbit(A, B, A if E0 is None else E0, n + burn, phi)
    return z[burn + 1:]


def prog16b(A=10.0, B=0.15, n=10000):
    """Program 16b：起點 (A, 0)，記下全部 n 點（不丟暫態）。"""
    return orbit(A, B, complex(A), n)[1:]


def lyap(A, B, n=60000, burn=1000, phi=0.0):
    """兩個 Lyapunov 指數（切向量＋Gram–Schmidt）。"""
    E = complex(A)
    for _ in range(burn):
        E = A + B * E * cmath.exp(1j * (abs(E) ** 2 - phi))
    v1, v2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    s1 = s2 = 0.0
    for _ in range(n):
        J = jac(E, B, phi)
        v1, v2 = J @ v1, J @ v2
        n1 = math.hypot(*v1)
        v1 = v1 / n1
        v2 = v2 - (v2 @ v1) * v1
        n2 = math.hypot(*v2)
        v2 = v2 / n2
        s1 += math.log(n1)
        s2 += math.log(n2)
        E = A + B * E * cmath.exp(1j * (abs(E) ** 2 - phi))
    return s1 / n, s2 / n


def lyap_fd(A, B, n=60000, burn=1000, d0=1e-9, phi=0.0):
    """最大 Lyapunov 指數：兩條鄰近軌道每步拉回距離 d0（Benettin，第二法）。"""
    E = complex(A)
    for _ in range(burn):
        E = A + B * E * cmath.exp(1j * (abs(E) ** 2 - phi))
    F = E + d0
    s = 0.0
    for _ in range(n):
        E = A + B * E * cmath.exp(1j * (abs(E) ** 2 - phi))
        F = A + B * F * cmath.exp(1j * (abs(F) ** 2 - phi))
        d = abs(F - E)
        s += math.log(d / d0)
        F = E + (F - E) * (d0 / d)
    return s / n


def ikeda_C(E, A, B, C, phi):
    """習題 16.4、式 (14.8)：A + B E exp(i(φ − C/(1 + |E|²)))。"""
    E = np.asarray(E, complex)
    return A + B * E * np.exp(1j * (phi - C / (1 + np.abs(E) ** 2)))


def ex4_lhs_rhs(E_S, A, B, C, phi):
    """習題 16.4：(cos(C/(1+|E_S|²) − φ), (1 + B² − A²/|E_S|²)/(2B))。"""
    I = abs(E_S) ** 2
    return math.cos(C / (1 + I) - phi), (1 + B * B - abs(A) ** 2 / I) / (2 * B)


def ex5_residual(seed=5, trials=200):
    """習題 16.5（雙耦合器環）：照題目的關係一步一步算 E_T(t)，與要證的式子比 -> 最大誤差。"""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        k = rng.uniform(0.05, 0.95)
        s, c = math.sqrt(k), math.sqrt(1 - k)
        Ein1 = complex(*rng.normal(size=2))            # E_in(t − t_R)
        E3_2 = complex(*rng.normal(size=2))            # E_3(t − 2t_R) 由 E_2(t − 2t_R) 決定
        E2_2 = E3_2 / s
        ph2 = rng.uniform(0, 6.3)                      # φ2(t − 2t_R)
        E4_1 = E3_2 * cmath.exp(1j * ph2)              # E4(t − t_R)
        E1_1 = 1j * c * Ein1 + s * E4_1               # E1(t − t_R)
        ph1 = rng.uniform(0, 6.3)                      # φ1(t − t_R)
        E2_0 = E1_1 * cmath.exp(1j * ph1)
        ET_0 = 1j * c * E2_0
        ET_2 = 1j * c * E2_2                           # E_T(t − 2t_R)
        claim = -(1 - k) * Ein1 * cmath.exp(1j * ph1) + k * ET_2 * cmath.exp(1j * (ph1 + ph2))
        worst = max(worst, abs(ET_0 - claim))
    return worst


def ch12_link(A, B, theta):
    """|A + BAe^{iθ}|² 與 A²(1 + 2B cos θ)（第 12 章 Ikeda 時滯方程的非線性項）-> (精確, 一階)。"""
    return abs(A + B * A * cmath.exp(1j * theta)) ** 2, A * A * (1 + 2 * B * math.cos(theta))


# ---------------------------------------------------------------- 畫面數字
_CARD = {}


def _r(v, d=3):
    return round(float(v), d)


def _card_wave():
    lam = FIBER["lam0"]
    return dict(eps0=EPS0, mu0=MU0, c=C_LIGHT, lam=lam, k=2 * math.pi / lam, omega=2 * math.pi * C_LIGHT / lam,
                f=C_LIGHT / lam, sym=maxwell_sympy())


def _card_ring():
    C = kerr_coef()
    M = coupler(KAPPA)
    paths = {e: round_trip_path(e, 1.0, B_BOOK, 0.0, 60) for e in (1.0, 2.0)}
    E = 1.2 + 0.4j
    sym = max(abs(abs(orbit(1j * 2.0, B_BOOK, 1j * E, 200)) ** 2 - abs(orbit(2.0, B_BOOK, E, 200)) ** 2))
    return dict(kappa=KAPPA, B=B_BOOK, coef=C, loss=loss_factor(), tR=round_trip(r0=1.45), tR_rng=(round_trip(r0=1.0), round_trip(r0=2.0)),
                t10k_rng=(1e4 * round_trip(r0=1.0), 1e4 * round_trip(r0=2.0)), unitary=float(np.max(np.abs(M.conj().T @ M - np.eye(2)))),
                paths=paths, rot=(1.0, 4.0), sym=float(sym), scale=C * (1 - KAPPA), ex5=ex5_residual())


def _card_fixed():
    B = B_BOOK
    out = dict(B=B)
    for key, A in (("a", 1.0), ("b", 2.2)):
        F = fixed_points(A, B)
        out[key] = dict(A=A, E=F, I=[abs(z) ** 2 for z in F], mu=[mults(z, B) for z in F], curves=fix_curves(A, B))
    I = np.linspace(0, 8, 801)
    out["scurve"] = np.column_stack([I, steady_A2(I, B)])
    R = regions(B)
    out["bis"] = R["bis"][0][2:]
    out["bisI"] = R["bis"][0][:2]
    E1 = fixed_points(3.9, 0.4)
    out["ex1"] = dict(E=E1, n=len(E1), mu=[mults(z, 0.4) for z in E1], scurve=np.column_stack([np.linspace(0, 45, 1501), steady_A2(np.linspace(0, 45, 1501), 0.4)]))
    z = orbit(2.4, B, 2.4, 6000)
    p2 = [z[-2], z[-1]]
    J = jac(p2[1], B) @ jac(p2[0], B)
    out["p24"] = dict(pts=p2, mu=tuple(np.linalg.eigvals(J)), fixed=fixed_points(2.4, B), fixed_mu=[mults(q, B) for q in fixed_points(2.4, B)])
    return out


def _card_mult():
    B = B_BOOK
    I = np.linspace(0, 9.6, 961)
    R = regions(B)
    rows = {b: table_row(b) for b in (0.05, 0.15, 0.3, 0.6, 0.9)}
    ex6 = {b: (regions(b)["bis"][0], regions(b)["uns"][0]) for b in (0.1, 0.2, 0.25)}
    Id = np.linspace(0, 20, 1201)
    reg225 = regions(0.225)["uns"][0]
    I225 = np.linspace(reg225[0], reg225[1], 2001)
    lam225 = min(m.real for m in mults_of_I(I225, 0.225)[:, 1])
    return dict(B=B, I=I, mu=mults_of_I(I, B), D=np.column_stack([Id, slope_D(Id, B)]), D_edges=(0.0, 2 * (1 + B * B)),
                bisI=R["bis"][0][:2], unsI=R["uns"][0][:2], bisA=R["bis"][0][2:], unsA=R["uns"][0][2:],
                table=rows, ex6=ex6, sol6c=(1.903, float(steady_A2(ex6[0.25][1][0], 0.25))), Bc=B_UNSTABLE_LOW, Bb=B_BISTABLE_LOW,
                reg225=reg225, lam225=lam225, det=B * B)


def _card_ramp():
    B = B_BOOK
    r13 = ramp(B, 16.0, 2000)
    n = np.arange(4000)
    fig13 = dict(n=n, inp=np.concatenate([r13["P_up"], r13["P_dn"]]), out=np.concatenate([r13["I_up"], r13["I_dn"]]))
    gal = {}
    for b, top in ((0.05, 25.0), (0.15, 16.0), (0.3, 16.0), (0.6, 16.0)):
        r = ramp(b, top, 5000)
        gal[b] = dict(up=np.column_stack([r["P_up"], r["I_up"]]), dn=np.column_stack([r["P_dn"], r["I_dn"]]), top=top)
    jp = {}
    for N in (2000, 5000, 20000):
        r = ramp(B, 8.0, N)
        u = [j for j in jumps(r["P_up"], r["I_up"]) if 4.0 < j[0] < 5.5]
        d = [j for j in jumps(r["P_dn"], r["I_dn"]) if 3.5 < j[0] < 5.0]
        jp[N] = (u[0][0], d[0][0])
    reg = regions(B)
    a2s = np.linspace(0.02, 4.0, 400)
    f15 = first_method(0.225, a2s, burn=1500, keep=32)
    s15 = {N: ramp(0.225, 4.0, N) for N in (10000, 20000)}

    def amp(r):
        m = (r["P_up"] > 2.8) & (r["P_up"] < 3.35)
        return float(np.max(np.abs(np.diff(r["I_up"][m]))))
    a2b = np.linspace(0.02, 8.0, 500)
    fb = first_method(B, a2b, burn=800, keep=48)
    Is = np.linspace(0, 9.6, 961)
    st = slope_D(Is, B)
    return dict(fig13=fig13, gal=gal, jumps=jp, bisA=reg["bis"][0][2:], width=reg["bis"][0][3] - reg["bis"][0][2],
                unsA=reg["uns"][0][2:], fig15_first=f15, fig15_second={N: np.column_stack([s15[N]["P_up"], s15[N]["I_up"]]) for N in s15},
                amp15={N: amp(s15[N]) for N in s15}, reg225=regions(0.225)["uns"][0][2:], first=fb,
                branch=np.column_stack([steady_A2(Is, B), Is]), stable=(st > 0) & (st < 2 * (1 + B * B)))


def _card_chaos():
    B = B_BOOK
    out = dict(B=B, sum=2 * math.log(B))
    for A in (5.0, 10.0):
        P = attractor(A, B, 5000, 500)
        out[A] = dict(P=P, R=disc_radius(A, B), maxd=float(np.max(np.abs(P - A))), lyap=lyap(A, B, 40000), lyap_fd=lyap_fd(A, B, 40000))
    z = orbit(5.0, B, 5.0 + 3.0 + 2.0j, 8)
    out["approach"] = dict(z=z, d=np.abs(z - 5.0))
    w = np.array([5.3 + 0.2j, 4.6 - 0.5j, 5.1 + 0.7j])
    out["inv_err"] = float(np.max(np.abs(inverse(sfr(w, 5.0, B), 5.0, B) - w)))
    out["fig16"] = {k: prog16c(ph) for k, ph in (("0", 0.0), ("pi4", math.pi / 4), ("pi2", math.pi / 2), ("pi", math.pi))}
    out["printed_down"] = prog16c(math.pi, printed_down=True)[1]
    out["syntax"] = line_break_syntax()
    # Program 16c 的單位：A_s² = (1 − κ)C²P、I = C²·輸出；φ 的號：(16.11) −φ vs (16.9) +φ
    s = (1 - KAPPA) * 0.345913 ** 2
    sign = {}
    for k, ph in (("pi4", math.pi / 4), ("pi2", math.pi / 2)):
        sign[k] = {sg: regions(B, phi=-sg * ph, I_max=20.0) for sg in (-1, 1)}
    out["sign"] = {k: {sg: dict(bis=[(a / s, b / s) for (_, _, a, b) in v["bis"]], uns=[(a / s, b / s) for (_, _, a, b) in v["uns"]]) for sg, v in d.items()} for k, d in sign.items()}
    out["prog_scale"] = 1 / 0.345913
    out["ch12"] = ch12_link(2.0, 0.4, 1.0)
    out["ex2"] = {e: (0.345913 * (1 - KAPPA) * e * e, lyap_fd(math.sqrt(0.345913 * (1 - KAPPA)) * e, B, 20000)) for e in (4.5, 6.3, 11.0)}
    out["ex10"] = {k: tuple(v / ((1 - KAPPA) * 0.345913) for v in val) for k, val in (("bis", regions(B)["bis"][0][2:]), ("uns", regions(B)["uns"][0][2:]))}
    return out


_BUILD = dict(wave=_card_wave, ring=_card_ring, fixed=_card_fixed, mult=_card_mult, ramp=_card_ramp, chaos=_card_chaos)


def card_values(part=None):
    """畫面數字：part 是 wave、ring、fixed、mult、ramp、chaos 之一 -> {part: dict}；None -> 全部。"""
    parts = list(_BUILD) if part is None else [part]
    for p in parts:
        if p not in _CARD:
            _CARD[p] = _BUILD[p]()
    return {p: _CARD[p] for p in parts}


def card16(part):
    return card_values(part)[part]


# ---------------------------------------------------------------- 自我測試
def _near(a, b, tol):
    return abs(complex(a) - complex(b)) <= tol


def check16():
    import time
    t0 = time.time()
    # ---- 16.1：Maxwell → 波動方程
    V = card16("wave")
    assert all(V["sym"].values()), V["sym"]
    assert abs(V["c"] - 299792458.0) < 1.0
    assert _r(V["k"] / 1e6, 4) == 4.0537 and _r(V["omega"] / 1e15, 4) == 1.2153 and _r(V["f"] / 1e12, 1) == 193.4
    # ---- 16.3：耦合器、Kerr 係數、時間尺度
    R = card16("ring")
    assert _r(R["coef"], 6) == 0.345913                      # = Program 16c 的 C
    assert R["unitary"] < 1e-15                               # 耦合器么正：|E1|² + |Eout|² = |E2|² + |Ein|²
    assert _r(R["loss"], 5) == 0.99632
    lo, hi = R["t10k_rng"]
    assert 2.6e-3 < lo < 2.7e-3 and 5.3e-3 < hi < 5.4e-3      # 一萬圈是千分之幾秒（書上 p. 423：hundredths）
    assert _r(R["tR"] * 1e6, 3) == 0.387
    assert R["sym"] < 1e-9                                    # A 的相位不影響強度
    assert R["ex5"] < 1e-12                                   # 習題 16.5
    for e, P in R["paths"].items():                           # 一圈的幾何：終點 = 映射
        assert _near(P[-1], sfr(e, 1.0, B_BOOK), 1e-12)
    rng = np.random.default_rng(1)
    for _ in range(50):                                       # (16.9)、(16.10) 一致；(16.8) 換元成 (16.9)
        E = complex(*rng.normal(size=2))
        A = abs(rng.normal()) + 0.1
        x1, y1 = sfr_real(E.real, E.imag, A, 0.15)
        assert _near(x1 + 1j * y1, sfr(E, A, 0.15), 1e-12)
        Cc = R["coef"]
        Ein = rng.uniform(0, 8)
        A8 = 1j * math.sqrt(1 - KAPPA) * Ein
        E8 = A8 + math.sqrt(KAPPA) * E * cmath.exp(1j * (Cc * abs(E) ** 2 + 0.3))
        u = math.sqrt(Cc) * E
        assert _near(math.sqrt(Cc) * E8, sfr(u, math.sqrt(Cc) * A8, math.sqrt(KAPPA), -0.3), 1e-11)
        assert _near(inverse(sfr(E, A, 0.15, 0.4), A, 0.15, 0.4), E, 1e-10)   # 習題 16.3
    # 耦合器方程 (16.5)–(16.7) 代進去得到 p. 413 的遞迴
    k = KAPPA
    E1p = 0.7 - 0.2j
    Ein = 1.3
    ph = 0.9
    E2 = E1p * cmath.exp(1j * ph)
    assert _near(math.sqrt(k) * E2 + 1j * math.sqrt(1 - k) * Ein, 1j * math.sqrt(1 - k) * Ein + math.sqrt(k) * E1p * cmath.exp(1j * ph), 1e-15)
    # ---- 16.4：例 16.1、習題 16.1、例 16.2 的周邊
    F = card16("fixed")
    a, b = F["a"], F["b"]
    assert len(a["E"]) == 1 and _r(a["E"][0].real) == 1.048 and _r(a["E"][0].imag) == 0.151
    m = a["mu"][0]
    assert _r(m[0].real) == -0.086 and _r(m[0].imag) == 0.123
    assert len(b["E"]) == 3
    L_, M_, U_ = b["E"]                                       # 依 I 排序：L、M、U
    assert (_r(U_.real), _r(U_.imag)) == (2.562, 0.131) and (_r(M_.real), _r(M_.imag)) == (2.134, -0.317) and _r(L_.real) == 1.968
    assert _r(L_.imag, 5) == -0.18450                         # 書上 −0.185（三位應為 −0.184；差半個末位）
    mL, mM, mU = b["mu"]
    assert _r(mU[0].real) == -0.145 and _r(mU[0].imag) == 0.039
    assert _r(mM[0].real) == 1.360 and _r(mM[1].real) == 0.017
    assert _r(mL[0].real) == 0.555 and _r(mL[1].real) == 0.041
    assert [_r(s) for s in b["I"]] == [3.907, 4.655, 6.580]
    for A, Fs in ((1.0, a["E"]), (2.2, b["E"])):              # 第二法：二維 fsolve；倍率：特徵值 vs 公式
        G = fixed_points_2d(A, 0.15)
        assert len(G) == len(Fs) and all(_near(p, q, 1e-9) for p, q in zip(G, Fs))
        for z in Fs:
            ev = np.sort_complex(np.linalg.eigvals(jac(z, 0.15)))
            ev2 = np.sort_complex(np.array(mults(z, 0.15)))
            ev3 = np.sort_complex(np.linalg.eigvals(jac_fd(z, A, 0.15)))
            assert np.allclose(ev, ev2, atol=1e-10) and np.allclose(ev, ev3, atol=1e-6)
            assert abs(np.linalg.det(jac(z, 0.15)) - 0.0225) < 1e-12          # det = B²
    for key in ("a", "b"):                                    # 圖 16.10：每個不動點都在兩條等高線上（Program 16a 的格點照抄也跑得動）
        r1, r2 = F[key]["curves"]
        P1, P2 = np.vstack(r1), np.vstack(r2)
        for z in F[key]["E"]:
            assert np.min(np.hypot(P1[:, 0] - z.real, P1[:, 1] - z.imag)) < 0.02 and np.min(np.hypot(P2[:, 0] - z.real, P2[:, 1] - z.imag)) < 0.02
    x_, y_, z1_, z2_ = prog16a()
    assert z1_.shape == (100, 100) and np.isfinite(z1_).all()
    pb = prog16b()                                            # Program 16b：10000 點（圖 16.11 的圖說寫 5000）
    assert len(pb) == 10000 and np.max(np.abs(pb[50:] - 10.0)) < disc_radius(10.0, 0.15)
    assert F["ex1"]["n"] == 11                                # 解答 16.1
    G = fixed_points_2d(3.9, 0.4, seeds=70)
    assert len(G) == 11 and all(_near(p, q, 1e-8) for p, q in zip(G, F["ex1"]["E"]))
    assert all(max(abs(u) for u in mu) > 1 for mu in F["ex1"]["mu"])          # 11 個全都不穩定（非書上）
    p = F["p24"]                                              # A = 2.4：唯一的不動點不穩定、週期 2 穩定
    assert len(p["fixed"]) == 1 and min(u.real for u in p["fixed_mu"][0]) < -1
    assert _near(p["pts"][0], 2.4631 + 0.4110j, 1e-4) or _near(p["pts"][1], 2.4631 + 0.4110j, 1e-4)
    assert max(abs(u) for u in p["mu"]) < 1
    # 習題 16.4（式 14.8 的形式）：不動點滿足書上的關係
    for (A, Bq, Cq, phq) in ((1.0, 0.9, 6.0, 0.4), (2.0, 0.5, 3.0, 1.1)):
        from scipy.optimize import fsolve
        for z0 in (A + 0j, 0.5j, -0.5 + 0.3j):
            sol = fsolve(lambda q: [(ikeda_C(q[0] + 1j * q[1], A, Bq, Cq, phq) - q[0] - 1j * q[1]).real,
                                    (ikeda_C(q[0] + 1j * q[1], A, Bq, Cq, phq) - q[0] - 1j * q[1]).imag], [z0.real, z0.imag], xtol=1e-14)
            zs = sol[0] + 1j * sol[1]
            if abs(ikeda_C(zs, A, Bq, Cq, phq) - zs) < 1e-10:
                l_, r_ = ex4_lhs_rhs(zs, A, Bq, Cq, phq)
                assert abs(l_ - r_) < 1e-9
    # ---- 16.5：線性穩定性
    import sympy as sp
    Is, Bs = sp.symbols("I B", positive=True)
    A2s = Is * (1 + Bs ** 2 - 2 * Bs * sp.cos(Is))
    assert sp.simplify(sp.diff(A2s, Is) - (1 + Bs ** 2 + 2 * Bs * (Is * sp.sin(Is) - sp.cos(Is)))) == 0      # (16.13)
    Er, Ei, th = sp.symbols("x y theta", real=True)
    Ez = Er + sp.I * Ei
    lhs = sp.expand((Ez * (1 - Bs * sp.exp(sp.I * th))) * sp.conjugate(Ez * (1 - Bs * sp.exp(sp.I * th))))
    rhs = (Er ** 2 + Ei ** 2) * (1 + Bs ** 2 - 2 * Bs * sp.cos(th))
    assert sp.simplify(sp.expand_complex(lhs - rhs)) == 0                                                # (16.12)
    mu_, D_ = sp.symbols("mu D")
    a_ = Bs * sp.exp(sp.I * Is) * (1 + sp.I * Is)
    M2 = sp.Matrix([[a_, sp.I * Bs * sp.exp(sp.I * Is) * sp.Symbol("e2")], [-sp.I * Bs * sp.exp(-sp.I * Is) * sp.Symbol("e2c"), sp.conjugate(a_)]])
    detM = sp.simplify(sp.expand_complex(M2.det().subs(sp.Symbol("e2") * sp.Symbol("e2c"), Is ** 2)))
    assert sp.simplify(detM - Bs ** 2) == 0                                                              # 乘積 = B²
    assert sp.simplify(sp.expand_complex(M2.trace()) - 2 * Bs * (sp.cos(Is) - Is * sp.sin(Is))) == 0      # 和
    Dsym = 1 + Bs ** 2 + 2 * Bs * (Is * sp.sin(Is) - sp.cos(Is))
    m1, m2 = sp.symbols("m1 m2")
    assert sp.expand((1 - m1) * (1 - m2) - (1 - (m1 + m2) + m1 * m2)) == 0
    assert sp.simplify(1 - 2 * Bs * (sp.cos(Is) - Is * sp.sin(Is)) + Bs ** 2 - Dsym) == 0                 # D = (1 − μ1)(1 − μ2)
    assert sp.simplify(1 + 2 * Bs * (sp.cos(Is) - Is * sp.sin(Is)) + Bs ** 2 - (2 * (1 + Bs ** 2) - Dsym)) == 0   # 2(1+B²) − D = (1 + μ1)(1 + μ2)
    rng = np.random.default_rng(3)
    for _ in range(40):                                        # 線性化 (16.16) vs 有限差分（實部、虛部兩個方向）
        Bq = rng.uniform(0.05, 0.9)
        Es = complex(*rng.normal(size=2))
        A = Es - Bq * Es * cmath.exp(1j * abs(Es) ** 2)
        av, bv = wirtinger(Es, Bq)
        for d in (1e-7, 1e-7j):
            w = (sfr(Es + d, A, Bq) - sfr(Es - d, A, Bq)) / 2
            assert _near(w, av * d + bv * d.conjugate(), 1e-12)
        mu1, mu2 = mults(Es, Bq)
        assert abs(mu1 * mu2 - Bq * Bq) < 1e-12
        Dv = float(slope_D(abs(Es) ** 2, Bq))
        assert abs((1 - mu1) * (1 - mu2) - Dv) < 1e-10
    M = card16("mult")
    assert [_r(v) for v in M["bisI"]] == [4.264, 5.840] and [_r(v) for v in M["unsI"]] == [6.934, 9.154]
    assert [_r(v) for v in M["bisA"]] == [4.389, 4.914] and [_r(v) for v in M["unsA"]] == [5.436, 12.007]
    book = {0.05: ((10.970, 11.038), (12.683, 16.272), (16.785, 17.704), (17.878, 23.561)),
            0.15: ((4.389, 4.915), (5.436, 12.007), (9.009, 12.765), (9.554, 20.510)),
            0.3: ((3.046, 5.951), (1.987, 4.704), (6.142, 16.175), (3.633, 15.758)),
            0.6: ((1.004, 8.798), (1.523, 7.930), (2.010, 24.412), (1.461, 24.090)),
            0.9: ((0.063, 12.348), (1.759, 11.335), (0.126, 34.401), (0.603, 34.021))}
    for Bq, rows in book.items():                              # 表 16.1：末位差 ≤ 2
        T = M["table"][Bq]
        for key, pr in zip(("bis1", "uns1", "bis2", "uns2"), rows):
            assert all(abs(u - v) <= 0.0021 for u, v in zip(T[key], pr)), (Bq, key, T[key], pr)
    assert _r(M["table"][0.6]["uns1"][1]) == 7.928 and _r(M["table"][0.15]["bis1"][1]) == 4.914
    e6 = M["ex6"]                                              # 解答 16.6
    assert [_r(v) for v in e6[0.1][0][2:]] == [4.765, 4.766] and [_r(v) for v in e6[0.1][1][2:]] == [6.377, 10.612]
    assert [_r(v) for v in e6[0.2][0][2:]] == [3.936, 5.208] and [_r(v) for v in e6[0.2][1][2:]] == [4.740, 13.262]
    assert [_r(v) for v in e6[0.25][0][2:]] == [3.482, 5.561] and [_r(v) for v in e6[0.25][1][2:]] == [2.332, 3.995]
    assert _r(e6[0.25][1][0]) == 1.903                         # 書上的 1.903 是 |E_S|²，不是 |A|²
    assert _r(M["Bc"], 4) == 0.2201 and _r(M["Bb"], 4) == 0.0990
    assert all(len(regions(b)["uns"]) and regions(b)["uns"][0][0] > 5 for b in (0.2, 0.22)) and regions(0.2205)["uns"][0][0] < 3
    assert [_r(v) for v in M["reg225"][2:]] == [2.741, 3.416] and _r(M["lam225"]) == -1.022
    # 盤上的倍率：從 I = 0 的重根 B 出發；過 +1 的區間＝D < 0、過 −1 的區間＝D > 2(1+B²)
    mu = M["mu"]
    assert abs(mu[0, 0] - 0.15) < 1e-7 and abs(mu[0, 1] - 0.15) < 1e-7
    out_p = M["I"][np.abs(mu[:, 0]) > 1]
    out_p = out_p[mu[np.abs(mu[:, 0]) > 1, 0].real > 0]
    assert abs(out_p.min() - 4.264) < 0.02 and abs(out_p.max() - 5.840) < 0.02
    cplx = np.abs(mu[:, 0].imag) > 1e-9
    assert np.allclose(np.abs(mu[cplx, 0]), 0.15)              # 共軛的一對永遠在半徑 B 的圓上
    # ---- 16.6：掃描
    Rm = card16("ramp")
    u2000, d2000 = Rm["jumps"][2000]
    u2e4, d2e4 = Rm["jumps"][20000]
    assert 4.914 < u2e4 < u2000 and d2000 < d2e4 < 4.389       # 掃得越慢，跳點越接近 4.914、4.389
    assert abs(u2e4 - 4.914) < 0.03 and abs(d2e4 - 4.389) < 0.03
    assert _r(Rm["width"]) == 0.526
    assert Rm["amp15"][10000] < 1e-3 and Rm["amp15"][20000] > 0.3    # B = 0.225：一萬步漏掉、兩萬步看得到
    A2f, If = Rm["fig15_first"]
    sel = (A2f > 2.9) & (A2f < 3.3)
    assert np.ptp(If[sel]) > 0.3                                # 第一迭代法看得到週期 2
    g = Rm["gal"][0.15]
    hy = (g["up"][:, 0] > 4.5) & (g["up"][:, 0] < 4.85)
    hd = (g["dn"][:, 0] > 4.5) & (g["dn"][:, 0] < 4.85)
    assert g["up"][hy, 1].max() < 4.4 and g["dn"][hd, 1].min() > 5.8          # 上去在下支、下來在上支
    g3 = Rm["gal"][0.3]                                         # B = 0.3：上去、下來在 3–4、5–5.5 走同一片（沒有遲滯環）
    for lo, hi in ((3.0, 4.0), (5.0, 5.5)):
        mu_ = (g3["up"][:, 0] > lo) & (g3["up"][:, 0] < hi)
        md_ = (g3["dn"][:, 0] > lo) & (g3["dn"][:, 0] < hi)
        assert abs(g3["up"][mu_, 1].min() - g3["dn"][md_, 1].min()) < 0.05 and abs(g3["up"][mu_, 1].max() - g3["dn"][md_, 1].max()) < 0.05
    # ---- 吸引子、定理 16.1、Program 16c
    Ch = card16("chaos")
    for A, (rr, h1) in ((5.0, (0.882, 1.30)), (10.0, (1.765, 2.71))):
        d = Ch[A]
        assert _r(d["R"]) == rr and d["maxd"] < d["R"]
        assert abs(d["lyap"][0] + d["lyap"][1] - 2 * math.log(B_BOOK)) < 1e-6        # h1 + h2 = 2 ln B
        assert abs(d["lyap"][0] - h1) < 0.03 and abs(d["lyap"][0] - d["lyap_fd"]) < 0.03
    dd = Ch["approach"]["d"]
    Rr = disc_radius(5.0, B_BOOK)
    assert all(dd[i + 1] - Rr <= B_BOOK * (dd[i] - Rr) + 1e-12 or dd[i + 1] <= Rr for i in range(len(dd) - 1))
    assert Ch["inv_err"] < 1e-10
    rng = np.random.default_rng(7)                              # 圓盤正不變；圓本身不不變
    on_circle = []
    for _ in range(2000):
        w = 5.0 + Rr * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        on_circle.append(abs(sfr(w, 5.0, B_BOOK) - 5.0) - Rr)
        q = 5.0 + Rr * math.sqrt(rng.uniform()) * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        assert abs(sfr(q, 5.0, B_BOOK) - 5.0) <= Rr + 1e-12
    assert max(on_circle) <= 1e-12 and np.mean(np.array(on_circle) < -1e-3) > 0.9
    bad, val = Ch["syntax"]
    assert bad and val == 1
    pdn = Ch["printed_down"]
    assert np.allclose(pdn[:, 1], (1 - KAPPA) * (pdn[:, 0] + 120.0 / 2000), rtol=1e-9, atol=1e-9)    # 照印的下降：一條直線 (1−κ)P（橫軸 N−n 比實際功率少一步）
    up, dn = Ch["fig16"]["0"]
    sc = (1 - KAPPA) * 0.345913 ** 2                           # Program 16c ＝ (16.11) 換單位：A² = (1−κ)C²P、I = C²·輸出
    r0 = ramp(B_BOOK, 120.0 * sc * 1999 / 2000, 1999)
    assert np.allclose(up[:200, 1] * 0.345913 ** 2, r0["I_up"][:200], rtol=1e-6, atol=1e-9)
    sg = Ch["sign"]["pi4"]
    assert sg[-1]["bis"][0][0] > 42 and sg[1]["bis"][0][1] < 35   # −φ：右移、變大（書上的敘述）；+φ：左移
    assert abs(sg[-1]["bis"][0][1] - sg[-1]["bis"][0][0]) > 7 > abs(sg[1]["bis"][0][1] - sg[1]["bis"][0][0])
    u2 = Ch["sign"]["pi2"][-1]["uns"][0]
    assert 29 < u2[0] < 31 and 42 < u2[1] < 43                  # φ = π/2 的第一個不穩定區（Program 16c 的單位）
    ex, lin = Ch["ch12"]
    assert abs(ex - lin - 4.0 * 0.16) < 1e-12                    # 差的正好是 A²B²
    for e, (a2, h) in Ch["ex2"].items():
        assert h > 0                                            # 習題 16.2 的三個輸入都是混沌（非書上）
    assert [_r(v, 2) for v in Ch["ex10"]["bis"]] == [12.98, 14.53] and [_r(v, 2) for v in Ch["ex10"]["uns"]] == [16.08, 35.51]
    # ---- 畫面與公式檔上的其餘數字（逐一 assert）
    assert {N: (_r(u), _r(d)) for N, (u, d) in Rm["jumps"].items()} == {2000: (4.984, 4.320), 5000: (4.954, 4.350), 20000: (4.930, 4.374)}
    assert [_r(Ch[A]["lyap"][0]) for A in (5.0, 10.0)] == [1.296, 2.709] and [_r(Ch[A]["lyap"][1]) for A in (5.0, 10.0)] == [-5.090, -6.503]
    assert _r(Ch["sum"]) == -3.794 and [_r(Ch[A]["maxd"]) for A in (5.0, 10.0)] == [0.876, 1.758]
    assert [_r(v) for v in Ch["approach"]["d"][:3]] == [3.606, 1.237, 0.881]
    s4 = Ch["sign"]["pi4"]
    assert [_r(v, 1) for v in s4[-1]["bis"][0]] == [42.5, 49.9] and [_r(v, 1) for v in s4[1]["bis"][0]] == [32.4, 34.5]
    assert [_r(v, 1) for v in u2] == [30.1, 42.3] and [_r(v, 1) for v in Ch["sign"]["pi2"][-1]["bis"][0]] == [47.5, 58.0]
    assert [_r(v, 1) for v in regions(B_BOOK, phi=-math.pi / 4, I_max=20.0)["bis"][0][2:]] != [_r(v, 1) for v in regions(B_BOOK, phi=math.pi / 4, I_max=20.0)["bis"][0][2:]]
    assert [(_r(a2, 2), _r(h, 2)) for a2, h in Ch["ex2"].values()] == [(6.85, 0.37), (13.42, 0.82), (40.91, 1.79)]
    assert (_r(ex), _r(lin)) == (6.369, 5.729)
    assert sorted(_r(u.real) for u in F["p24"]["mu"]) == [-0.182, -0.003]
    big = [max(abs(u) for u in mu) for mu in F["ex1"]["mu"]]
    assert _r(min(big), 1) == 5.2 and _r(max(big), 1) == 15.0
    assert [_r(abs(z) ** 2) for z in F["ex1"]["E"]][::10] == [8.686, 38.017]
    assert _r(F["a"]["I"][0]) == 1.121 and _r(V["k"] / 1e6, 3) == 4.054
    return time.time() - t0


def check():
    t = check16()
    print(f"check16 {t:.1f} 秒")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("ds_apps 全部驗證通過")
