# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_control.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_control.py —— Lynch《Dynamical Systems with Applications using Python》第 19 章「Chaos Control and Synchronization」（場景別名 D19）
（純 Python＋numpy／scipy；numba 可有可無（沒有 numba 時長計算慢約 100 倍，靠 .npz 快取）；不 import manim。
第 19 章的基礎代理人建立；結構照 ds_image.py：檔頭 docstring 就是 API，card19(part) 是畫面數字，check19() 用第二法核對每個數字。）

第 19 章：混沌控制與同步（書 pp. 491–517、解答 pp. 639–640；公式與書上錯誤見 ref\\md\\ch19_formulas.md，計畫見 notes\\plan_ch19.md；`from utils import ds_control as D19`）
**數值結果（等待時間、條件 Lyapunov 指數、同步的比例）是數值佐證，不是證明**；設定（初值、步長、時間、樣本數、亂數種子）都寫在函式的預設值裡。

週期軌道（19.1；非書上的證明）
    f(x, mu=4.0) = μx(1−x)；fp(x, mu, p) -> (f^p(x), (f^p)′(x))（連鎖律，向量化）
    upo_mu4(p) -> 排序的 x：f^p(x) = x 的 2^p 個點（x = sin²(πθ)，θ = j/(2^p−1) 或 j/(2^p+1)；μ = 4 的 logistic 共軛到 θ ↦ 2θ）
    mult_mu4(x, p) = (f^p)′(x)：除了 x = 0（倍率 4^p），每個週期 p 的點 |倍率| = 2^p（**全部不穩定**）
19.2 logistic 的週期比例脈衝（Chau 的方法；Program 19a；圖 19.2、19.3；習題 19.2）
    Cp(x, mu, p) = x (f^p)′(x) / f^p(x)（式 (19.8) 的 C^p，x 就是 x_S）；Cp_mu4(x, p) = 2^p tan φ cot(2^p φ)、x = sin²φ（μ = 4 的閉式；第二法）
    ranges(mu, p, n=2000001) -> [(a, b), …]：|C^p| < 1 的連通區間（端點用 brentq 修到 1e-12）
    poles_mu4(p) -> C^p 的極點 x = sin²(jπ/2^p)（f^p = 0 的二重根；**圖 19.2 的垂直線有一部分是這些極點，不是可控制的範圍**）；zeros_mu4(p) -> C^p = 0 的點（2^{p−1} 個）
    k_of(xS, mu, p) = x_S / f^p(x_S)（式 (19.6)）；FIG193 = {p: (x_S, 書上的 k)}
    prog19a(mu=4, k=0.217, num=60, x0=0.6) -> dict(xs (2num, 2)（書上的 [n, x]）, x (2num+1,))   照抄（索引：xs 的第 n 列存的是 x[n+1]）
    pulse_series(p, k, mu=4, x0=0.6, n_free=60, n_total=150) -> (n, x)：Program 19a 推廣到週期 p（每 p 步在第一步乘 k）
    pulse_capture(p, xS, k, mu=4, n_ic=1000, seed=19, tol=1e-8) -> dict(steps, frac, target)：從 (0,1) 隨機起點一直開著控制，幾個脈衝週期之後離 target < tol
        （target＝k f^p 在 x_S 旁邊的穩定不動點；k 是三位小數時和 x_S 差 1e-4 的量級；全域，非書上）
19.3 Hénon 的 OGY（式 (19.9)–(19.13)；Program 19b；圖 19.4–19.6；習題 19.1、19.3、19.5）
    A0, BETA = 1.2, 0.4；BOOK_K = (−1.5, 0.5)（書上的正文）；PROG_K = (−1.8, 1.2)（Program 19b）；XSTAR_BOOK = 0.8358（程式裡四捨五入的 x*）
    hen(x, y, a, b) -> (a + b y − x², x)（式 (19.10)）；hen_orbit(a, b, x0, y0, n, skip=0) -> (n+1, 2)
    hen_from_X(alpha, beta, n, skip) -> (n+1, 2)：用 ds_maps 的式 (19.9)（X 形式）軌道換成 x = αX、y = αY/β（第二法；習題 19.1）
    hen_fixed(a, b) -> (x_A, x_B)：x² + (1−b)x − a = 0（(1−b)² + 4a > 0 時兩個）；hen_J(x, b) = [[−2x, b], [1, 0]]
    hen_eig(x, b) -> dict(lu, ls, vu, vs)：λ = −x ± √(x² + b)，特徵向量 ∝ (λ, 1)（vu 不穩定、vs 穩定）；hen_cycle2(a, b) -> (x1, x2)、cycle2_eig(a, b)
    closed_loop(K, a, b) = J − C K（C = (1, 0)ᵀ）；poles(K, a, b)；triangle(a, b) -> (3, 2) 頂點；in_triangle(K, a, b)（Jury 條件）
    K_ogy(a, b) = (λ_u, b)（下一步落在穩定方向上：極點 λ_s、0；OGY 原文的作法，非書上）；K_deadbeat(a, b) = (−2x*, b)（兩個極點都是 0，線性時兩步到；非書上）
    prog19b(k1=−1.8, k2=1.2, num=199, x0=.5, y0=.6, xstar=.8358) -> dict(rs (2num, 2)（書上的 [n, r]）, z_on（print 的那一點）)   照抄
    ogy_series(K, x0=.5, y0=.6, on=199, off=None, n=400, xstar=None, eps=None) -> dict(n, x, y, r, da, ctrl)：on 次迭代之後開控制（off 時關掉）；
        xstar=None 用精確的 x*；eps 給了就只在 |Z − A| < eps 時推（OGY 的控制區域；非書上）；da = α − α0
    switch_ok(K, start, xstar=XSTAR_BOOK) -> bool：迭代 start 次後開控制（不限推力）會不會收斂到 A
    attractor_pts(n=2000, seed_skip=97) -> (n, 2)：吸引子上的起點（(0.5, 0.6) 出發、丟 1000 步、每 97 步取一點）
    wait_run(K, eps, x0, y0, nmax) -> (第一次進入, 抓到的那一步, 最大推力)；wait_stats(K, eps, n_ic=2000) -> dict(mean, median, p10, p90, amax, frac, steps)
    wait_table(K=BOOK_K) -> dict：eps = 0.2, 0.1, 0.05, 0.02, 0.01 的表（快取 ch19_wait.npz）
19.4 同步（式 (19.14)–(19.21)；Program 19c、19d；圖 19.7、19.8）
    PC = (σ, b, r) = (16, 4, 45.92)；ROSS_MU = 5.7（Program 19d 的 μ）
    prog19c() -> dict(t, X (1000, 5))   照抄（odeint，rtol = 1e-6，t = 0…99.9 每 0.1）；pc_rk4(u0, T, h) -> (t, X) 自己的 RK4（第二法）
    pc_error(X) -> |(x2 − y2, x3 − y3)|；pc_bound(t, e0) = e0 e^{−t}（V′ ≤ −2V 的證明，b = 4 > 1）
    cle_pc(drive, T=1000, h=0.005) -> (λ1, λ2)：x1、x2、x3 驅動時回應子系統的條件 Lyapunov 指數（QR；快取 ch19_cle_pc.npz）
        理論：x1 驅動 λ1 + λ2 = −(1+b) = −5、每個 ≤ −1；x2 驅動恰好 (−b, −σ) = (−4, −16)；x3 驅動 λ1 ≥ 0（驅動的 (x1, x2) 本身就是變分方程的解，不會指數衰減；數值 −0.004 ≈ 0），所以不同步
    prog19d(g) -> dict(t, X (1000, 9))   照抄（含 x1 被 z1 蓋掉的那行，對畫圖沒影響）；gs_rk4(u0, g, T, h) -> 終點
    gs_cle(g, T=300, h=0.002, burn=100) -> dict(exps, b4, bq, y3min, y3max, y2max)：回應（被 Rössler 的 x1 拉）的條件 Lyapunov 指數；
        b4、bq：沿同步軌道 Lyapunov 條件右邊的最大值（b4：V = ½(4e1²+e2²+e3²) 的正確條件；bq：書上印的式子）
    lyap_bound(y2, y3, c) = (cσ + r − y3)²/(4c) + y2²/(4bc) − σ：V = ½(c e1² + e2² + e3²) 時 g 要**大於**它（c = 4 是書上的 V，c = 1/4 是書上印的式子）
    gs_sweep() -> dict(g, lam1, lam2)（快取 ch19_gs.npz）；gs_basins(g, trials=40, seed=5) -> 同步的比例（y、z 隨機起點；快取同一個檔）
習題（19.6、解答 pp. 639–640）
    ex1_sympy() -> True：x = u/a、y = b v/a 把 (19.9) 換成 (19.10)（sympy 化簡）
    ikeda_fixed(A, B=0.15) -> list[(E, |μ1|, |μ2|)]（用 ds_apps 的第 16 章 Ikeda 映射；習題 19.6–19.9）
畫面數字
    card19(part) -> dict（＝ card_values(part)[part]，算一次就記住）：upo（L1901）、pulse（L1902）、ogy（L1903）、wait（L1904）、pc（L1905）、gs（L1906）；key 全表在 ref\\md\\ch19_formulas.md §8
    check19()   第 19 章全部驗證（check() 也跑它）；`python utils/ds_control.py` 印「ds_control 全部驗證通過」
"""
import math
import sys
import time
import warnings
from pathlib import Path

import numpy as np

if __name__ == "__main__":                 # 直接執行時也能 import 同目錄的模組（第二法用到 ds_maps、ds_apps、ds_chaos）
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:                       # numba 可有可無
    HAS_NUMBA = False

    def njit(f=None, **kw):
        return f if f is not None else (lambda g: g)

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", message=".*faster on contiguous arrays.*")
CACHE = Path(__file__).resolve().parent / "cache"
_MEMO = {}


def _maps():
    try:
        from . import ds_maps as M
    except ImportError:
        import ds_maps as M  # type: ignore
    return M


def _apps():
    try:
        from . import ds_apps as M
    except ImportError:
        import ds_apps as M  # type: ignore
    return M


def _chaos():
    try:
        from . import ds_chaos as M
    except ImportError:
        import ds_chaos as M  # type: ignore
    return M


def _memo(key, build):
    if key not in _MEMO:
        _MEMO[key] = build()
    return _MEMO[key]


def _cached(name, version, build):
    """長計算的 .npz 快取：version 改了就重算。"""
    def load():
        path = CACHE / f"{name}.npz"
        if path.exists():
            d = np.load(path)
            if int(d["version"]) == version:
                return {k: d[k] for k in d.files if k != "version"}
        out = build()
        CACHE.mkdir(exist_ok=True)
        np.savez_compressed(path, version=version, **out)
        return out
    return _memo(name, load)


# ====================================================================== 週期軌道與 logistic 的脈衝控制
def f(x, mu=4.0):
    return mu * x * (1 - x)


def fp(x, mu, p):
    """(f^p(x), (f^p)'(x))。"""
    y = np.array(x, float)
    d = np.ones_like(y)
    for _ in range(int(p)):
        d = d * mu * (1 - 2 * y)
        y = mu * y * (1 - y)
    return y, d


def upo_mu4(p):
    """μ = 4：f^p(x) = x 的 2^p 個點（θ = j/(2^p − 1)、j/(2^p + 1)，x = sin²(πθ)）。"""
    n = 2 ** int(p)
    th = [j / (n - 1) for j in range(0, (n - 1) // 2 + 1)] + [j / (n + 1) for j in range(1, n // 2 + 1)]
    return np.array(sorted(math.sin(math.pi * t) ** 2 for t in th))


def mult_mu4(x, p):
    return fp(x, 4.0, p)[1]


def Cp(x, mu, p):
    y, d = fp(x, mu, p)
    with np.errstate(all="ignore"):
        return np.asarray(x, float) * d / y


def Cp_mu4(x, p):
    phi = np.arcsin(np.sqrt(np.asarray(x, float)))
    with np.errstate(all="ignore"):
        return 2.0 ** p * np.tan(phi) / np.tan(2.0 ** p * phi)


def ranges(mu, p, n=2000001):
    """|C^p(x)| < 1 的連通區間（0 < x < 1）。"""
    from scipy.optimize import brentq
    x = np.linspace(0.0, 1.0, n)[1:-1]
    C = Cp(x, mu, p)
    ok = np.abs(C) < 1
    out = []
    i = 0
    N = len(x)
    while i < N:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j + 1 < N and ok[j + 1]:
            j += 1

        def edge(k_in, k_out):
            if k_out < 0 or k_out >= N:
                return 0.0 if k_out < 0 else 1.0
            c = C[k_out]
            s = 1.0 if c >= 1 else -1.0
            if not np.isfinite(c) or abs(c) > 50:          # 極點旁邊：直接取格點
                return float(x[k_in])
            return brentq(lambda t: float(Cp(t, mu, p)) - s, x[min(k_in, k_out)], x[max(k_in, k_out)], xtol=1e-13)
        out.append((edge(i, i - 1), edge(j, j + 1)))
        i = j + 1
    return out


def cp_runs(p, mu=4.0, lim=1.0, n=40001):
    """畫圖 19.2 用：C^p 在 |C| ≤ lim 的各段 -> list[(m, 2)]（極點處斷開；每段含插到 ±lim 的端點）。"""
    x = np.linspace(1e-7, 1 - 1e-7, n)
    C = Cp(x, mu, p)
    ok = np.abs(C) <= lim
    runs, cur = [], []
    for i in range(n):
        if ok[i]:
            if not cur and i > 0 and np.isfinite(C[i - 1]) and abs(C[i - 1]) < 50:
                t = (np.sign(C[i - 1]) * lim - C[i - 1]) / (C[i] - C[i - 1])
                cur.append((x[i - 1] + t * (x[i] - x[i - 1]), np.sign(C[i - 1]) * lim))
            cur.append((x[i], C[i]))
        elif cur:
            if np.isfinite(C[i]) and abs(C[i]) < 50:
                t = (np.sign(C[i]) * lim - C[i - 1]) / (C[i] - C[i - 1])
                cur.append((x[i - 1] + t * (x[i] - x[i - 1]), np.sign(C[i]) * lim))
            runs.append(np.array(cur))
            cur = []
    if cur:
        runs.append(np.array(cur))
    return [r for r in runs if len(r) >= 2]


def poles_mu4(p):
    return np.array([math.sin(j * math.pi / 2 ** p) ** 2 for j in range(1, 2 ** (p - 1))])


def zeros_mu4(p):
    return np.array([math.sin((2 * j - 1) * math.pi / 2 ** (p + 1)) ** 2 for j in range(1, 2 ** (p - 1) + 1)])


def k_of(xS, mu, p):
    return float(xS / fp(xS, mu, p)[0])


FIG193 = {1: (0.4, 0.417), 2: (0.2, 0.217), 3: (0.3, 0.302), 4: (0.6, 0.601)}


def prog19a(mu=4, k=0.217, num=60, x0=0.6):
    """Program 19a 照抄。"""
    xs, x = [], [x0]
    ns = np.arange(0, num, 2)
    nsc = np.arange(num, 2 * num, 2)
    for n in ns:
        x1 = mu * x[n] * (1 - x[n])
        x.append(x1)
        xs.append([n, x1])
        x2 = mu * x1 * (1 - x1)
        x.append(x2)
        xs.append([n + 1, x2])
    for n in nsc:
        x1 = k * mu * x[n] * (1 - x[n])
        x.append(x1)
        xs.append([n, x1])
        x2 = mu * x1 * (1 - x1)
        x.append(x2)
        xs.append([n + 1, x2])
    return dict(xs=np.array(xs), x=np.array(x))


def pulse_series(p, k, mu=4.0, x0=0.6, n_free=60, n_total=150):
    """x[0] = x0；n < n_free 自由迭代；之後每 p 步的第一步乘 k（Program 19a 的作法）-> (n, x)。"""
    x = [float(x0)]
    n = 0
    while n < n_total:
        if n >= n_free and (n - n_free) % p == 0:
            x.append(k * f(x[-1], mu))
        else:
            x.append(f(x[-1], mu))
        n += 1
    return np.arange(len(x)), np.array(x)


def pulse_capture(p, xS, k, mu=4.0, n_ic=1000, seed=19, tol=1e-8, nmax=2000):
    """控制從第 0 步就開著：G(x) = k f^p(x)；幾次 G 之後 |x − x_S| < tol（非書上）。"""
    rng = np.random.default_rng(seed)
    x = rng.uniform(0.0, 1.0, n_ic)
    steps = np.full(n_ic, -1)
    xt = float(xS)
    for _ in range(2000):                        # k 是三位小數時，控制住的點不是恰好 x_S：先從 x_S 迭代找到它
        xt = float(k * fp(xt, mu, p)[0])
    for s in range(nmax):
        done = (np.abs(x - xt) < tol) & (steps < 0)
        steps[done] = s
        if (steps >= 0).all():
            break
        x = k * fp(x, mu, p)[0]
    return dict(steps=steps, frac=float((steps >= 0).mean()), target=xt)


# ====================================================================== Hénon 的 OGY
A0, BETA = 1.2, 0.4
BOOK_K = (-1.5, 0.5)
PROG_K = (-1.8, 1.2)
XSTAR_BOOK = 0.8358


def hen(x, y, a=A0, b=BETA):
    return a + b * y - x * x, x


@njit(cache=True)
def _hen_orbit(a, b, x, y, n, skip):
    for _ in range(skip):
        x, y = a + b * y - x * x, x
    out = np.empty((n + 1, 2))
    out[0, 0], out[0, 1] = x, y
    for i in range(n):
        x, y = a + b * y - x * x, x
        out[i + 1, 0], out[i + 1, 1] = x, y
    return out


def hen_orbit(a=A0, b=BETA, x0=0.5, y0=0.6, n=3000, skip=0):
    return _hen_orbit(float(a), float(b), float(x0), float(y0), int(n), int(skip))


def hen_from_X(alpha=A0, beta=BETA, n=3000, skip=0, X0=0.1, Y0=0.0):
    """式 (19.9) 的軌道（ds_maps.henon_orbit）換成式 (19.10)：x = αX、y = αY/β（習題 19.1）。"""
    P = _maps().henon_orbit(alpha, beta, X0, Y0, n, skip)
    return np.column_stack([alpha * P[:, 0], alpha * P[:, 1] / beta])


def hen_fixed(a=A0, b=BETA):
    r = math.sqrt((1 - b) ** 2 + 4 * a)
    return (-(1 - b) + r) / 2, (-(1 - b) - r) / 2


def hen_J(x, b=BETA):
    return np.array([[-2.0 * x, b], [1.0, 0.0]])


def hen_eig(x, b=BETA):
    r = math.sqrt(x * x + b)
    l1, l2 = -x - r, -x + r
    lu, ls = (l1, l2) if abs(l1) > abs(l2) else (l2, l1)
    vu = np.array([lu, 1.0]) / math.hypot(lu, 1.0)
    vs = np.array([ls, 1.0]) / math.hypot(ls, 1.0)
    return dict(lu=lu, ls=ls, vu=vu, vs=vs)


@njit(cache=True)
def _esc(a, b, x, y, n):
    for i in range(n):
        x, y = a + b * y - x * x, x
        if abs(x) > 100.0:
            return i
    return -1


@njit(cache=True)
def _esc_ctrl(a, b, x, y, n, k1, k2, eps, xs):
    """有 OGY（|Z − A| < eps 才推）時：-1 逃走、≥ 0 抓到的那一步、-2 n 步內都沒抓到也沒逃。"""
    on = -1
    for i in range(n):
        d = math.hypot(x - xs, y - xs)
        da = 0.0
        if d < eps:
            da = -(k1 * (x - xs) + k2 * (y - xs))
            if on < 0:
                on = i
        else:
            on = -1
        x, y = a + da + b * y - x * x, x
        if abs(x) > 100.0:
            return -1
        if on >= 0 and d < 1e-9:
            return on
    return -2


ESC_A = (1.2, 1.22, 1.24, 1.245, 1.25, 1.3, 1.4)


def escape_scan(b=BETA, n_ic=2000, n=10 ** 5, seed=0):
    """[−2, 2]² 的隨機起點：每個 a 有幾成 n 步內不逃（有界）、逃走步數的中位數（習題 19.4、19.5；快取 ch19_escape.npz）。"""
    def build():
        rng = np.random.default_rng(seed)
        P = rng.uniform(-2, 2, (n_ic, 2))
        bounded, med = [], []
        for a in ESC_A:
            T = np.array([_esc(a, b, p[0], p[1], n) for p in P])
            bounded.append((T < 0).mean())
            med.append(np.median(T[T >= 0]) if (T >= 0).any() else -1.0)
        xs = hen_fixed(1.4, b)[0]
        K = K_deadbeat(1.4, b)
        C = np.array([_esc_ctrl(1.4, b, p[0], p[1], 10 ** 4, K[0], K[1], 0.1, xs) for p in P])
        return dict(a=np.array(ESC_A), bounded=np.array(bounded), median=np.array(med), ctrl=C)
    return _cached("ch19_escape", 1, build)


def hen_cycle2(a=1.4, b=BETA):
    """週期 2：x1 + x2 = 1 − b、x² − (1−b)x + ((1−b)² − a) = 0（非書上的推導；解答 19.3 的數字）。"""
    s = 1 - b
    r = math.sqrt(s * s - 4 * (s * s - a))
    return (s - r) / 2, (s + r) / 2


def cycle2_eig(a=1.4, b=BETA):
    x1, x2 = hen_cycle2(a, b)
    return np.linalg.eigvals(hen_J(x2, b) @ hen_J(x1, b))


def closed_loop(K, a=A0, b=BETA):
    xs = hen_fixed(a, b)[0]
    return hen_J(xs, b) - np.outer([1.0, 0.0], K)


def poles(K, a=A0, b=BETA):
    return np.linalg.eigvals(closed_loop(K, a, b))


def triangle(a=A0, b=BETA):
    """Jury 條件：k2 < 1 + b、k2 > −k1 − (2x* + 1 − b)、k2 > k1 + (2x* − 1 + b) -> 三個頂點 (k1, k2)。"""
    s = 2 * hen_fixed(a, b)[0]
    top = 1 + b
    c1, c2 = s + 1 - b, s - 1 + b                  # k2 = −k1 − c1、k2 = k1 + c2
    return np.array([[-top - c1, top], [top - c2, top], [-(c1 + c2) / 2, (c2 - c1) / 2]])


def in_triangle(K, a=A0, b=BETA):
    k1, k2 = K
    s = 2 * hen_fixed(a, b)[0]
    return (k2 < 1 + b) and (k2 > -k1 - (s + 1 - b)) and (k2 > k1 + (s - 1 + b))


def K_ogy(a=A0, b=BETA):
    return (hen_eig(hen_fixed(a, b)[0], b)["lu"], b)


def K_deadbeat(a=A0, b=BETA):
    return (-2 * hen_fixed(a, b)[0], b)


def prog19b(k1=-1.8, k2=1.2, num=199, x0=0.5, y0=0.6, xstar=0.8358):
    """Program 19b 照抄（a, b = 1.2, 0.4）。"""
    a, b = 1.2, 0.4
    ystar = xstar
    rs = []
    x, y = x0, y0
    for n in np.arange(num):
        xn = a + b * y - x ** 2
        yn = x
        x, y = xn, yn
        r = np.sqrt(x ** 2 + y ** 2)
        rs.append([n, r])
    z_on = (x, y)
    for n in np.arange(num, 2 * num):
        xn = -k1 * (x - xstar) - k2 * (y - ystar) + a + b * y - x ** 2
        yn = x
        x, y = xn, yn
        r = np.sqrt(x ** 2 + y ** 2)
        rs.append([n, r])
    return dict(rs=np.array(rs), z_on=z_on)


def ogy_series(K, x0=0.5, y0=0.6, on=199, off=None, n=400, xstar=None, eps=None, a=A0, b=BETA):
    """Z_0 = (x0, y0)；Z_{j+1} 由 Z_j 算：j ≥ on（且 j < off）時 α = α0 − K(Z_j − Z*)（eps 給了只在 |Z_j − Z*| < eps 時推）。"""
    xs = hen_fixed(a, b)[0] if xstar is None else xstar
    X = np.empty(n + 1)
    Y = np.empty(n + 1)
    D = np.zeros(n + 1)
    on_ = np.zeros(n + 1, bool)
    X[0], Y[0] = x0, y0
    for j in range(n):
        x, y = X[j], Y[j]
        da = 0.0
        if j >= on and (off is None or j < off):
            if eps is None or math.hypot(x - xs, y - xs) < eps:
                da = -(K[0] * (x - xs) + K[1] * (y - xs))
                on_[j] = True
        D[j] = da
        X[j + 1], Y[j + 1] = a + da + b * y - x * x, x
        if abs(X[j + 1]) > 1e6:
            X[j + 1:], Y[j + 1:] = np.inf, np.inf
            break
    return dict(n=np.arange(n + 1), x=X, y=Y, r=np.hypot(X, Y), da=D, ctrl=on_)


def switch_ok(K, start, xstar=XSTAR_BOOK, x0=0.5, y0=0.6):
    s = ogy_series(K, x0, y0, on=start, n=start + 400, xstar=xstar)
    xs = hen_fixed()[0]
    return bool(np.isfinite(s["x"][-1]) and abs(s["x"][-1] - xs) < 1e-4)


def attractor_pts(n=2000, every=97, burn=1000):
    P = hen_orbit(A0, BETA, 0.5, 0.6, burn + every * n, 0)
    return P[burn + every::every][:n]


@njit(cache=True)
def _wait_run(x, y, k1, k2, eps, nmax, xs, a0, b):
    first = -1
    on_since = -1
    amax = 0.0
    for n in range(nmax):
        d = math.hypot(x - xs, y - xs)
        if d < eps:
            da = -(k1 * (x - xs) + k2 * (y - xs))
            if first < 0:
                first = n
            if on_since < 0:
                on_since = n
            if abs(da) > amax:
                amax = abs(da)
        else:
            da = 0.0
            on_since = -1
        x, y = a0 + da + b * y - x * x, x
        if abs(x) > 1e3:
            return -2, -2, amax
        if on_since >= 0 and n - on_since > 60 and d < 1e-9:
            return first, on_since, amax
    return first, -1, amax


def wait_run(K, eps, x0, y0, nmax=10 ** 7):
    return _wait_run(float(x0), float(y0), float(K[0]), float(K[1]), float(eps), int(nmax), hen_fixed()[0], A0, BETA)


def wait_stats(K, eps, n_ic=2000):
    P = attractor_pts(n_ic)
    R = np.array([wait_run(K, eps, p[0], p[1]) for p in P])
    cap = R[:, 1] >= 0
    T = R[cap, 1].astype(float)
    return dict(mean=float(T.mean()), median=float(np.median(T)), p10=float(np.percentile(T, 10)), p90=float(np.percentile(T, 90)),
                amax=float(R[cap, 2].max()), frac=float(cap.mean()), first_is_capture=float(np.mean(R[cap, 0] == R[cap, 1])), steps=R[:, 1])


WAIT_EPS = (0.2, 0.1, 0.05, 0.02, 0.01)


def wait_table(K=BOOK_K):
    def build():
        out = {}
        for e in WAIT_EPS:
            s = wait_stats(K, e)
            for k in ("mean", "median", "p10", "p90", "amax", "frac", "first_is_capture"):
                out[f"{k}_{e}"] = np.array(s[k])
            out[f"steps_{e}"] = s["steps"]
        return out
    return _cached(f"ch19_wait_{K[0]}_{K[1]}", 1, build)


# ====================================================================== 同步
PC = (16.0, 4.0, 45.92)
ROSS_MU = 5.7


def prog19c():
    """Program 19c 照抄。"""
    from scipy.integrate import odeint
    sigma, b, r = 16, 4, 45.92
    t = np.arange(0.0, 100, 0.1)

    def two_lorenz_odes(X, t):
        x1, x2, x3, y2, y3 = X
        dx1 = sigma * (x2 - x1)
        dx2 = -x1 * x3 + r * x1 - x2
        dx3 = x1 * x2 - b * x3
        dy2 = -x1 * y3 + r * x1 - y2
        dy3 = x1 * y2 - b * y3
        return (dx1, dx2, dx3, dy2, dy3)
    y0 = [15, 20, 30, 10, 20]
    X = odeint(two_lorenz_odes, y0, t, rtol=1e-6)
    return dict(t=t, X=X)


@njit(cache=True)
def _pc_f(u, s, b, r):
    x1, x2, x3, y2, y3 = u[0], u[1], u[2], u[3], u[4]
    return np.array([s * (x2 - x1), -x1 * x3 + r * x1 - x2, x1 * x2 - b * x3, -x1 * y3 + r * x1 - y2, x1 * y2 - b * y3])


@njit(cache=True)
def _pc_rk4(u, s, b, r, h, n, every):
    out = np.empty((n // every + 1, 5))
    out[0] = u
    for i in range(n):
        k1 = _pc_f(u, s, b, r)
        k2 = _pc_f(u + 0.5 * h * k1, s, b, r)
        k3 = _pc_f(u + 0.5 * h * k2, s, b, r)
        k4 = _pc_f(u + h * k3, s, b, r)
        u = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (i + 1) % every == 0:
            out[(i + 1) // every] = u
    return out


def pc_rk4(u0=(15, 20, 30, 10, 20), T=100.0, h=0.001, dt=0.1):
    every = int(round(dt / h))
    n = int(round(T / h))
    X = _pc_rk4(np.array(u0, float), *PC, h, n, every)
    return np.arange(len(X)) * dt, X


def pc_error(X):
    return np.hypot(X[:, 1] - X[:, 3], X[:, 2] - X[:, 4])


def pc_bound(t, e0):
    return e0 * np.exp(-np.asarray(t, float))


@njit(cache=True)
def _lor(x, s, b, r):
    return np.array([s * (x[1] - x[0]), r * x[0] - x[1] - x[0] * x[2], x[0] * x[1] - b * x[2]])


@njit(cache=True)
def _cle_pc(drive, T, h, burn, s, b, r):
    x = np.array([15.0, 20.0, 30.0])
    Q = np.eye(2)
    acc = np.zeros(2)
    n = int(T / h)
    nb = int(burn / h)
    for i in range(n + nb):
        if drive == 1:
            A = np.array([[-1.0, -x[0]], [x[0], -b]])
        elif drive == 2:
            A = np.array([[-s, 0.0], [x[1], -b]])
        else:
            A = np.array([[-s, s], [r - x[2], -1.0]])
        k1 = A @ Q
        k2 = A @ (Q + 0.5 * h * k1)
        k3 = A @ (Q + 0.5 * h * k2)
        k4 = A @ (Q + h * k3)
        Q = Q + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        a1 = _lor(x, s, b, r)
        a2 = _lor(x + 0.5 * h * a1, s, b, r)
        a3 = _lor(x + 0.5 * h * a2, s, b, r)
        a4 = _lor(x + h * a3, s, b, r)
        x = x + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        # Gram–Schmidt（2 欄）
        n1 = math.hypot(Q[0, 0], Q[1, 0])
        q1 = Q[:, 0] / n1
        p = Q[0, 1] * q1[0] + Q[1, 1] * q1[1]
        w = Q[:, 1] - p * q1
        n2 = math.hypot(w[0], w[1])
        Q = np.empty((2, 2))
        Q[:, 0] = q1
        Q[:, 1] = w / n2
        if i >= nb:
            acc[0] += math.log(n1)
            acc[1] += math.log(n2)
    return acc / (n * h)


def cle_pc(drive, T=1000.0, h=0.005, burn=50.0):
    def build():
        return {f"d{d}": _cle_pc(d, T, h, burn, *PC) for d in (1, 2, 3)}
    return _cached("ch19_cle_pc", 1, build)[f"d{drive}"]


def prog19d(g=8):
    """Program 19d 照抄（g = 8；g = 4 不同步）。"""
    from scipy.integrate import odeint
    mu, sigma, b, r = 5.7, 16, 4, 45.92
    t = np.arange(0.0, 100, 0.1)

    def rossler_lorenz_odes(X, t):
        x1, x2, x3, y1, y2, y3, z1, z2, z3 = X
        dx1 = -(x2 + x3)
        dx2 = x1 + 0.2 * x2
        dx3 = 0.2 + x3 * (x1 - mu)
        dy1 = sigma * (y2 - y1) - g * (y1 - x1)
        dy2 = -y1 * y3 + r * y1 - y2
        dy3 = y1 * y2 - b * y3
        dz1 = sigma * (z2 - z1) - g * (z1 - x1)
        dz2 = -z1 * z3 + r * z1 - z2
        dz3 = z1 * z2 - b * z3
        return (dx1, dx2, dx3, dy1, dy2, dy3, dz1, dz2, dz3)
    y0 = [2, -10, 44, 30, 10, 20, 31, 11, 22]
    X = odeint(rossler_lorenz_odes, y0, t, rtol=1e-6)
    x1, x2, x3, y1, y2, y3, x1, z2, z3 = X.T        # 書上這行把 z1 解到 x1（印錯，對圖沒影響）
    return dict(t=t, X=X)


@njit(cache=True)
def _gs_f(u, g, mu, s, b, r):
    out = np.empty(9)
    x1, x2, x3 = u[0], u[1], u[2]
    out[0] = -(x2 + x3)
    out[1] = x1 + 0.2 * x2
    out[2] = 0.2 + x3 * (x1 - mu)
    for o in (3, 6):
        y1, y2, y3 = u[o], u[o + 1], u[o + 2]
        out[o] = s * (y2 - y1) - g * (y1 - x1)
        out[o + 1] = -y1 * y3 + r * y1 - y2
        out[o + 2] = y1 * y2 - b * y3
    return out


@njit(cache=True)
def _gs_rk4(u, g, mu, s, b, r, h, n, every):
    out = np.empty((n // every + 1, 9))
    out[0] = u
    for i in range(n):
        k1 = _gs_f(u, g, mu, s, b, r)
        k2 = _gs_f(u + 0.5 * h * k1, g, mu, s, b, r)
        k3 = _gs_f(u + 0.5 * h * k2, g, mu, s, b, r)
        k4 = _gs_f(u + h * k3, g, mu, s, b, r)
        u = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (i + 1) % every == 0:
            out[(i + 1) // every] = u
    return out


def gs_rk4(u0=(2, -10, 44, 30, 10, 20, 31, 11, 22), g=8.0, T=100.0, h=0.002, dt=0.1):
    every = int(round(dt / h))
    X = _gs_rk4(np.array(u0, float), float(g), ROSS_MU, *PC, h, int(round(T / h)), every)
    return np.arange(len(X)) * dt, X


@njit(cache=True)
def _gs_cle(g, T, h, burn, mu, s, b, r):
    u = np.array([2.0, -10.0, 44.0, 30.0, 10.0, 20.0, 30.0, 10.0, 20.0])
    Q = np.eye(3)
    acc = np.zeros(3)
    n = int(T / h)
    nb = int(burn / h)
    b4 = -1e300
    bq = -1e300
    y3min, y3max, y2max = 1e300, -1e300, 0.0
    for i in range(n + nb):
        y1, y2, y3 = u[3], u[4], u[5]
        A = np.array([[-s - g, s, 0.0], [r - y3, -1.0, -y1], [y2, y1, -b]])
        k1 = A @ Q
        k2 = A @ (Q + 0.5 * h * k1)
        k3 = A @ (Q + 0.5 * h * k2)
        k4 = A @ (Q + h * k3)
        Q = Q + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        a1 = _gs_f(u, g, mu, s, b, r)
        a2 = _gs_f(u + 0.5 * h * a1, g, mu, s, b, r)
        a3 = _gs_f(u + 0.5 * h * a2, g, mu, s, b, r)
        a4 = _gs_f(u + h * a3, g, mu, s, b, r)
        u = u + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        nr = np.zeros(3)
        for j in range(3):                       # 修正 Gram–Schmidt
            v = Q[:, j].copy()
            for m in range(j):
                v = v - (Q[:, m] @ v) * Q[:, m]
            nr[j] = math.sqrt(v @ v)
            Q[:, j] = v / nr[j]
        if i >= nb:
            for j in range(3):
                acc[j] += math.log(nr[j])
            c4 = (s + (r - y3) / 4) ** 2 + y2 * y2 / (16 * b) - s
            cq = (s / 4 + r - y3) ** 2 + y2 * y2 / b - s
            b4 = max(b4, c4)
            bq = max(bq, cq)
            y3min = min(y3min, y3)
            y3max = max(y3max, y3)
            y2max = max(y2max, abs(y2))
    return acc / (n * h), b4, bq, y3min, y3max, y2max


def gs_cle(g, T=300.0, h=0.002, burn=100.0):
    e, b4, bq, y3a, y3b, y2m = _gs_cle(float(g), float(T), float(h), float(burn), ROSS_MU, *PC)
    return dict(exps=e, b4=float(b4), bq=float(bq), y3min=float(y3a), y3max=float(y3b), y2max=float(y2m))


def lyap_bound(y2, y3, c):
    s, b, r = PC
    return (c * s + r - y3) ** 2 / (4 * c) + y2 ** 2 / (4 * b * c) - s


GS_G = (0.0, 2.0, 4.0, 5.0, 5.25, 5.5, 5.75, 6.0, 7.0, 8.0, 10.0, 15.0, 20.0)
BASIN_G = (4.0, 6.0, 8.0, 10.0)


@njit(cache=True)
def _gs_end(u, g, mu, s, b, r, h, n):
    for i in range(n):
        k1 = _gs_f(u, g, mu, s, b, r)
        k2 = _gs_f(u + 0.5 * h * k1, g, mu, s, b, r)
        k3 = _gs_f(u + 0.5 * h * k2, g, mu, s, b, r)
        k4 = _gs_f(u + h * k3, g, mu, s, b, r)
        u = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return u


def _basin(g, trials=40, seed=5, T=300.0, h=0.004):
    rng = np.random.default_rng(seed)
    ok = []
    for _ in range(trials):
        y = [*rng.uniform(-30, 30, 2), rng.uniform(0, 60)]
        z = [*rng.uniform(-30, 30, 2), rng.uniform(0, 60)]
        u = _gs_end(np.array([2.0, -10.0, 44.0, *y, *z]), float(g), ROSS_MU, *PC, h, int(T / h))
        ok.append(np.linalg.norm(u[3:6] - u[6:9]) < 1e-6)
    return float(np.mean(ok))


def gs_sweep():
    def build():
        L = np.array([gs_cle(g)["exps"] for g in GS_G])
        F = np.array([_basin(g) for g in BASIN_G])
        R8 = gs_cle(8.0)
        return dict(g=np.array(GS_G), lam=L, basin_g=np.array(BASIN_G), basin=F, b4_8=np.array(R8["b4"]), bq_8=np.array(R8["bq"]),
                    y3_8=np.array([R8["y3min"], R8["y3max"]]), y2_8=np.array(R8["y2max"]))
    return _cached("ch19_gs", 1, build)


def gs_basins(g):
    S = gs_sweep()
    i = int(np.flatnonzero(np.isclose(S["basin_g"], g))[0])
    return float(S["basin"][i])


# ====================================================================== 習題
def ex1_sympy():
    import sympy as sp
    u, v, a, b = sp.symbols("u v a b", positive=True)
    X, Y = u / a, b * v / a                      # x = u/a、y = b v/a（解答 19.1）
    Xn = 1 + Y - a * X ** 2                       # (19.9) 的 X_{n+1}
    Yn = b * X
    un = sp.simplify(a * Xn)                      # u_{n+1} = a X_{n+1}
    vn = sp.simplify(a * Yn / b)
    return sp.simplify(un - (a + b * v - u ** 2)) == 0 and sp.simplify(vn - u) == 0


def ikeda_fixed(A, B=0.15):
    M = _apps()
    out = []
    for E in M.fixed_points(A, B):
        m = sorted(abs(z) for z in M.mults(E, B))
        out.append((complex(E), m[0], m[1]))
    return out


# ====================================================================== 畫面數字
_CARD = {}


def _r(v, d=3):
    return round(float(v), d)


def _card_upo():
    xA, xB = hen_fixed()
    E = hen_eig(xA)
    EB = hen_eig(xB)
    P = hen_orbit(A0, BETA, 0.5, 0.6, 3000)
    lam = _maps().henon_qr(A0, BETA, 0.1, 0.0, 200000, 1000)
    up = {p: upo_mu4(p) for p in (1, 2, 3, 4)}
    # 圖 19.1 的樣子（非書上）：線性化的迭代，(a) 沒控制、(b) OGY（下一步落在穩定方向上）
    d0 = 0.02 * E["vs"] + 0.004 * E["vu"]
    J = hen_J(xA)
    Ko = K_ogy()
    M = closed_loop(Ko)
    free, ctrl = [d0], [d0]
    for _ in range(6):
        free.append(J @ free[-1])
        ctrl.append(M @ ctrl[-1])
    # logistic μ = 4 的混沌軌道經過週期 1、2 的點附近
    x = [0.6]
    for _ in range(80):
        x.append(f(x[-1]))
    return dict(xA=xA, xB=xB, A=(xA, xA), B=(xB, xB), lu=E["lu"], ls=E["ls"], vu=E["vu"], vs=E["vs"], luB=EB["lu"], lsB=EB["ls"],
                J=hen_J(xA), trJ=-2 * xA, P=P, lyap=lam, upo=up, n_upo={p: 2 ** p for p in (1, 2, 3, 4)}, mult={p: 2 ** p for p in (1, 2, 3, 4)},
                fix34=0.75, cyc2=((5 - math.sqrt(5)) / 8, (5 + math.sqrt(5)) / 8), free=np.array(free), ctrl=np.array(ctrl), K_ogy=Ko,
                poles_ogy=tuple(sorted(np.real(np.linalg.eigvals(M)))), series=np.array(x), C=(1.0, 0.0))


def _card_pulse():
    R = {mu: {p: ranges(mu, p) for p in (1, 2, 3, 4)} for mu in (4.0, 3.9)}
    runs = {}
    for p in (1, 2, 3, 4):
        runs[p] = cp_runs(p)
    fig = {}
    for p, (xS, kb) in FIG193.items():
        k = k_of(xS, 4.0, p)
        orb = [xS]
        for _ in range(p - 1):
            orb.append(f(orb[-1]))
        n_free = {1: 60, 2: 60, 3: 78, 4: 88}[p]          # 控制開始的步數（p = 1、2 照 Program 19a；3、4 照圖 19.3 的樣子選，150 步內抓得到）
        n, xx = pulse_series(p, kb, 4.0, 0.6, n_free, 150)
        cap = pulse_capture(p, xS, kb)
        fig[p] = dict(xS=xS, k=k, k_book=kb, C=float(Cp(xS, 4.0, p)), orbit=tuple(orb), fp=float(fp(xS, 4.0, p)[0]), n=n, x=xx, n_free=n_free,
                      kick=float(fp(xS, 4.0, p)[0] - xS), cap_frac=cap["frac"], cap_max=int(cap["steps"].max()), cap_median=float(np.median(cap["steps"])), target=cap["target"])
    A = prog19a()
    return dict(ranges=R, n4={p: len(R[4.0][p]) for p in (1, 2, 3, 4)}, n39={p: len(R[3.9][p]) for p in (1, 2, 3, 4)}, book_n4=(1, 3, 7, 14), sol_n39=(1, 3, 7, 12),
                poles={p: poles_mu4(p) for p in (1, 2, 3, 4)}, zeros={p: zeros_mu4(p) for p in (1, 2, 3, 4)}, lines4={p: len(R[4.0][p]) + len(poles_mu4(p)) for p in (1, 2, 3, 4)},
                runs=runs, fig=fig, prog=A, x60=float(A["x"][60]), C1_end=2 / 3, widths4={p: min(b - a for a, b in R[4.0][p]) for p in (1, 2, 3, 4)})


def _card_ogy():
    xA, xB = hen_fixed()
    T = triangle()
    out = dict(xA=xA, xB=xB, J=hen_J(xA), cl_book=closed_loop(BOOK_K), poles_book=poles(BOOK_K), poles_prog=poles(PROG_K),
               mod_book=float(abs(poles(BOOK_K)[0])), mod_prog=float(abs(poles(PROG_K)[0])), tri=T, K_book=BOOK_K, K_prog=PROG_K,
               in_book=in_triangle(BOOK_K), in_prog=in_triangle(PROG_K), K_dead=K_deadbeat(), K_ogy=K_ogy(), lines=(1 + BETA, 2 * xA + 1 - BETA, 2 * xA - 1 + BETA))
    P = prog19b()
    out["rs"] = P["rs"]
    out["z_on"] = P["z_on"]
    out["r_star"] = math.hypot(xA, xA)
    out["r2_star"] = 2 * xA * xA
    for name, K in (("book", BOOK_K), ("prog", PROG_K)):
        s = ogy_series(K, on=199, n=400, xstar=XSTAR_BOOK)
        so = ogy_series(K, on=199, off=400, n=600, xstar=XSTAR_BOOK)
        d = np.abs(s["r"][200:] - s["r"][-1])
        leave = int(np.flatnonzero(np.abs(so["r"][401:] - so["r"][400]) > 0.05)[0]) + 1
        out[name] = dict(r=s["r"], da=s["da"], da_on=float(s["da"][199]), settle3=int(np.argmax(d < 1e-3)), r_off=so["r"], leave=leave,
                         ok={st: switch_ok(K, st) for st in (198, 199, 200, 201, 202)})
    out["dist_on"] = math.hypot(P["z_on"][0] - xA, P["z_on"][1] - xA)
    out["P"] = hen_orbit(A0, BETA, 0.5, 0.6, 3000)
    return out


def _card_wait():
    W = wait_table()
    tab = {e: {k: float(W[f"{k}_{e}"]) for k in ("mean", "median", "p10", "p90", "amax", "frac")} for e in WAIT_EPS}
    lm = np.log([tab[e]["mean"] for e in WAIT_EPS[2:]])
    slope = float(np.polyfit(np.log(WAIT_EPS[2:]), lm, 1)[0])
    steps = W["steps_0.05"]
    hist, edges = np.histogram(steps[steps >= 0], bins=np.arange(0, 801, 50))
    xs = hen_fixed()[0]
    ex = ogy_series(BOOK_K, 0.5, 0.6, on=0, n=120, eps=0.05)
    first = int(np.flatnonzero(ex["ctrl"])[0])
    a14 = hen_fixed(1.4)
    c2 = hen_cycle2(1.4)
    ik = {A: ikeda_fixed(A) for A in (2.7, 4.0, 7.0)}
    return dict(tab=tab, slope=slope, hist=hist, edges=edges, normK=math.hypot(*BOOK_K), ex=ex, first=first, xA=xs,
                ex3=dict(fixed=a14, eigA=hen_eig(a14[0]), eigB=hen_eig(a14[1]), cyc2=c2, cyc2_eig=np.sort(np.real(cycle2_eig(1.4)))),
                ex5=dict(tri=triangle(1.4), K_dead=K_deadbeat(1.4), esc=escape_scan()),
                ikeda={A: [(complex(E), m1, m2) for E, m1, m2 in v] for A, v in ik.items()}, n_ikeda={A: len(v) for A, v in ik.items()},
                umax_ikeda={A: max(m2 for _, _, m2 in v) for A, v in ik.items()})


def _card_pc():
    R = prog19c()
    X = R["X"]
    e = pc_error(X)
    t = R["t"]
    lam = {d: cle_pc(d) for d in (1, 2, 3)}
    i0, i1 = 20, 120
    rate = float(np.polyfit(t[i0:i1], np.log(e[i0:i1]), 1)[0])
    lor = _chaos().lyapunov(_chaos().lorenz(45.92, 16.0, 4.0))
    return dict(t=t, X=X, e=e, e0=float(e[0]), bound=pc_bound(t, e[0]), rate=rate, cle=lam, lorenz_exps=tuple(lor["exps"]),
                e_at={tt: float(e[int(round(tt * 10))]) for tt in (1, 2, 5, 10)}, x2r=(float(X[:, 1].min()), float(X[:, 1].max())), x3r=(float(X[:, 2].min()), float(X[:, 2].max())))


def _card_gs():
    S = gs_sweep()
    out = dict(g=S["g"], lam=S["lam"], basin_g=S["basin_g"], basin=S["basin"], b4_8=float(S["b4_8"]), bq_8=float(S["bq_8"]), y3_8=tuple(S["y3_8"]), y2_8=float(S["y2_8"]))
    for g in (8, 4):
        R = prog19d(g)
        X = R["X"]
        e = np.linalg.norm(X[:, 3:6] - X[:, 6:9], axis=1)
        out[f"run{g}"] = dict(t=R["t"], X=X, e=e, y2r=(float(X[500:, 4].min()), float(X[500:, 4].max())), e_end=float(e[-1]))
    i8 = int(np.flatnonzero(S["g"] == 8.0)[0])
    i4 = int(np.flatnonzero(S["g"] == 4.0)[0])
    out["lam8"] = float(S["lam"][i8, 0])
    out["lam4"] = float(S["lam"][i4, 0])
    e8 = out["run8"]["e"]
    out["rate8"] = float((math.log(e8[999]) - math.log(e8[500])) / (99.9 - 50.0))
    ross = _chaos().lyapunov(_chaos().rossler(5.7))
    out["rossler_exps"] = tuple(ross["exps"])
    return out


_PARTS = dict(upo=_card_upo, pulse=_card_pulse, ogy=_card_ogy, wait=_card_wait, pc=_card_pc, gs=_card_gs)


def card_values(part=None):
    parts = list(_PARTS) if part is None else [part]
    for p in parts:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in parts}


def card19(part):
    return card_values(part)[part]


# ====================================================================== 驗證
def _near(a, b, tol):
    return abs(a - b) <= tol


def check19():
    t0 = time.time()
    # ---------------------------------------------------------------- 週期軌道（19.1；μ = 4 的 logistic、Hénon 的 A、B）
    for p in (1, 2, 3, 4):
        U = upo_mu4(p)
        assert len(U) == 2 ** p and np.abs(fp(U, 4.0, p)[0] - U).max() < 1e-9            # 恰好 2^p 個週期 p 的點
        m = np.abs(mult_mu4(U, p))
        assert _near(m[0], 4.0 ** p, 1e-6) and np.abs(m[1:] - 2.0 ** p).max() < 1e-6 * 2 ** p   # 除了 0，|倍率| = 2^p：全部不穩定
        c = np.polynomial.polynomial.Polynomial([0.0, 1.0])
        g = c
        for _ in range(p):
            g = 4 * g * (1 - g)
        roots = np.sort(np.real((g - c).roots()))                                       # 第二法：f^p(x) − x 的多項式根
        assert np.abs(roots - U).max() < 1e-6
    assert _near(upo_mu4(1)[1], 0.75, 1e-15) and np.allclose(upo_mu4(2)[[1, 3]], [(5 - math.sqrt(5)) / 8, (5 + math.sqrt(5)) / 8])
    xA, xB = hen_fixed()
    assert _near(xA, 0.8357816691600546, 1e-15) and _near(xB, -1.4357816691600547, 1e-15)   # 書：(0.8358, 0.8358)、(−1.4358, −1.4358)
    assert _near(-2 * xA, -1.671563338, 1e-9)                                          # 書上 J − CK 的 −1.671563338
    for x in (xA, xB):
        assert _near(x * x + (1 - BETA) * x - A0, 0.0, 1e-14)
        X, Y = hen(x, x)
        assert _near(X, x, 1e-14) and _near(Y, x, 1e-14)
        E = hen_eig(x)
        w = np.sort(np.real(np.linalg.eigvals(hen_J(x))))
        assert np.allclose(w, sorted([E["lu"], E["ls"]]), atol=1e-13)                 # 解析 vs 數值
        assert np.allclose(hen_J(x) @ E["vu"], E["lu"] * E["vu"]) and np.allclose(hen_J(x) @ E["vs"], E["ls"] * E["vs"])
        assert abs(E["lu"]) > 1 > abs(E["ls"])                                         # 兩個都是鞍點（書：A 是鞍點）
    EA = hen_eig(xA)
    assert _near(EA["lu"], -1.88388996, 1e-8) and _near(EA["ls"], 0.21232663, 1e-8)     # A：翻轉的鞍點（不穩定的倍率是負的）
    assert _near(EA["lu"] * EA["ls"], -BETA, 1e-14)                                    # det J = −b
    assert (1 - BETA) ** 2 + 4 * A0 > 0
    h1, h2 = _maps().henon_qr(A0, BETA, 0.1, 0.0, 200000, 1000)
    assert _near(h1, 0.338, 3e-3) and _near(h1 + h2, math.log(BETA), 1e-9)            # α0 = 1.2 是混沌（數值佐證；第 18 章習題 18.7 同一個映射）
    P1 = hen_orbit(A0, BETA, 0.1 * A0, 0.0, 30)
    P2 = hen_from_X(A0, BETA, 30, 0, 0.1, 0.0)
    assert np.abs(P1 - P2).max() < 1e-9                                                 # 習題 19.1 的變換（直接迭代 vs ds_maps 的 X 形式）
    assert ex1_sympy()
    # OGY 圖 19.1 的樣子：OGY 增益 ⇒ 極點 {λ_s, 0}
    Ko = K_ogy()
    assert _near(Ko[0], EA["lu"], 1e-14) and np.allclose(sorted(np.real(poles(Ko))), sorted([0.0, EA["ls"]]), atol=1e-12)
    Mo = closed_loop(Ko)
    d = 0.01 * EA["vu"] + 0.02 * EA["vs"]
    lu_left = np.array([1.0, BETA / EA["lu"]])                                         # 左特徵向量 f_u
    assert _near(float(lu_left @ (Mo @ d)), 0.0, 1e-15)                                # 推一下之後：沿不穩定方向的分量是 0（落在穩定方向上）
    # ---------------------------------------------------------------- 19.2 logistic 的脈衝
    for p in (1, 2, 3, 4):
        x = np.linspace(0.01, 0.99, 997)
        assert np.nanmax(np.abs(Cp(x, 4.0, p) - Cp_mu4(x, p)) / (1 + np.abs(Cp_mu4(x, p)))) < 1e-8   # 閉式 vs 連鎖律
    V = card19("pulse")
    assert V["n4"] == {1: 1, 2: 2, 3: 4, 4: 8}                                          # μ = 4：真正的範圍 2^{p−1} 個（書：1、3、7、14）
    assert V["lines4"] == {1: 1, 2: 3, 3: 7, 4: 15}                                     # 範圍 + 極點（圖上看起來的垂直線）：1、3、7、15
    assert V["n39"] == {1: 1, 2: 3, 3: 7, 4: 15}                                        # μ = 3.9（習題 19.2）：1、3、7、15（解答：1、3、7、12）
    for p in (2, 3, 4):
        for c in poles_mu4(p):                                                          # 極點：f^p(c) = 0 且 (f^p)′(c) = 0（二重根），|C^p| → ∞
            y, dd = fp(c, 4.0, p)
            assert abs(y) < 1e-12 and abs(dd) < 1e-9
            assert all(not (a < c < b) for a, b in V["ranges"][4.0][p])
            for s in (1e-3, -1e-3):
                assert abs(Cp(c + s, 4.0, p)) > 1                                       # 極點兩側 |C| > 1：不是可控制的範圍
        for z in zeros_mu4(p):
            assert abs(Cp(z, 4.0, p)) < 1e-9 and sum(a < z < b for a, b in V["ranges"][4.0][p]) == 1   # 每個範圍恰好含一個 C = 0 的點
    assert _near(V["ranges"][4.0][1][0][1], 2 / 3, 1e-9)                                # 書：0 到約 0.67（= 2/3）
    # 第二法：μ = 4 用閉式在 φ 上數範圍
    for p in (2, 3, 4):
        phi = np.linspace(1e-7, math.pi / 2 - 1e-7, 4000001)
        ok = np.abs(2.0 ** p * np.tan(phi) / np.tan(2.0 ** p * phi)) < 1
        assert int(ok[0]) + int(np.sum(np.diff(ok.astype(int)) == 1)) == 2 ** (p - 1)
    for p, (xS, kb) in FIG193.items():
        F = V["fig"][p]
        assert round(F["k"], 3) == kb                                                   # 圖 19.3 的 k（三位小數）都對
        assert abs(F["C"]) < 1 and any(a < xS < b for a, b in V["ranges"][4.0][p])     # x_S 都在範圍裡
        assert _near(F["fp"], 1.0, 0.08)                                                # f^p(x_S) ≈ 1：k ≈ x_S（推力很大，不是小推）
        assert F["cap_frac"] == 1.0                                                     # 從 (0,1) 的 1000 個隨機起點都抓得到（數值佐證，非書上）
        x = F["x"]
        assert np.abs(x[-p:] - np.array([x[-p - p:-p]])).max() < 1e-3                   # 第 150 步時已是週期 p（p = 4 差 1.1e-4）
        assert np.min(np.abs(x[-2 * p:] - xS)) < 1e-3
    assert [round(V["fig"][p]["C"], 3) for p in (1, 2, 3, 4)] == [0.333, -0.583, 0.395, -0.786]
    A = V["prog"]
    assert A["xs"].shape == (120, 2) and np.allclose(A["xs"][:, 1], A["x"][1:])          # Program 19a：第 n 列是 x[n+1]
    assert _near(A["x"][-1], 0.64, 1e-4) and _near(A["x"][-2], 0.2, 1e-4)                # 控制到 {0.2, 0.64}（k 是三位小數，所以差 1e-5）
    n, x = pulse_series(2, 0.217, 4.0, 0.6, 60, 120)
    assert np.allclose(x, A["x"], atol=1e-12)                                           # 推廣的 pulse_series 在 p = 2 重現 Program 19a
    # 和 ds_maps 的 logistic 軌道一致（第二法）
    o = _maps().orbit1("logistic", 4.0, 0.6, 50)
    assert np.abs(o[:20] - A["x"][:20]).max() < 1e-9
    # ---------------------------------------------------------------- 19.3 Hénon 的 OGY
    W = card19("ogy")
    T = triangle()
    assert np.allclose(T, [[-3.6715633383201094, 1.4], [0.3284366616798908, 1.4], [-1.6715633383201092, -0.6]])   # 圖 19.5 的三角形
    assert _near(W["lines"][0], 1.4, 1e-15) and _near(W["lines"][1], 2.271563338, 1e-9) and _near(W["lines"][2], 1.071563338, 1e-9)
    rng = np.random.default_rng(1)
    for _ in range(4000):                                                               # Jury 條件 vs 特徵值的模（第二法）
        K = rng.uniform(-4.5, 1.5), rng.uniform(-1.0, 2.0)
        assert in_triangle(K) == bool(np.abs(poles(K)).max() < 1)
    cl = closed_loop((0.0, 0.0))
    assert np.allclose(np.poly(cl), [1, 1.671563338, -0.4], atol=1e-9)                  # λ² + λ(1.6716 + k1) + (k2 − 0.4)，k = 0
    k1, k2 = BOOK_K
    assert np.allclose(np.poly(closed_loop(BOOK_K)), [1, 1.6715633383 + k1, k2 - 0.4], atol=1e-9)
    assert W["in_book"] and W["in_prog"]
    assert _near(W["mod_book"], math.sqrt(0.1), 1e-12) and _near(W["mod_prog"], math.sqrt(0.8), 1e-12)   # 共軛極點 |λ| = √det
    assert np.allclose(sorted(np.abs(poles(K_deadbeat()))), [0, 0], atol=1e-7)          # 兩個極點都是 0（非書上）
    Mdb = closed_loop(K_deadbeat())
    assert np.abs(Mdb @ Mdb).max() < 1e-12                                              # 冪零：線性時兩步就回到 A
    # Program 19b
    P = W["rs"]
    assert P.shape == (398, 2) and np.allclose(W["z_on"], (1.376306895063647, 0.41076041951050035), atol=1e-12)
    assert _near(P[-1, 1], 1.18196447, 1e-6)                                            # 控制後 r → √2·x* = 1.182（不是 r² = 1.397）
    assert round(W["r_star"], 3) == 1.182 and round(W["r2_star"], 3) == 1.397 and _near(W["r_star"] ** 2, W["r2_star"], 1e-14)
    s = ogy_series(PROG_K, on=199, n=398, xstar=XSTAR_BOOK)
    assert np.allclose(s["r"][1:], P[:, 1], atol=1e-12)                                 # ogy_series（第二法）＝ Program 19b
    for name in ("book", "prog"):
        ok = W[name]["ok"]
        assert ok[199] and not ok[200]                                                  # 書：第 199 步開控制可以、第 200 步不行（兩組 K 都對）
    assert W["book"]["ok"][198] and W["prog"]["ok"][198] and W["book"]["ok"][201] and not W["prog"]["ok"][201]
    assert _near(W["prog"]["da_on"], 1.4830, 1e-3) and _near(W["book"]["da_on"], 1.0230, 1e-3)   # 開控制那一步 α 變 2.68、2.22：不是小推（非書上）
    assert _near(W["dist_on"], 0.6876, 1e-3)
    assert W["prog"]["settle3"] == 22 and W["book"]["settle3"] == 6                     # 圖 19.6(a) 振盪 ~50 步才平：是 Program 的 K（|λ| = 0.894），不是正文的 K（0.316）
    assert 10 <= W["prog"]["leave"] <= 20 and 10 <= W["book"]["leave"] <= 20           # 關掉後十幾步就離開（x* 四捨五入成 0.8358）
    # 線性化：x′ − x* = −2x*(dx) + b dy + δα − dx²（餘項恰好是 −dx²）
    dz = np.array([0.003, -0.002])
    da = -float(np.dot(BOOK_K, dz))
    xn, yn = hen(xA + dz[0], xA + dz[1], A0 + da)
    lin = closed_loop(BOOK_K) @ dz
    assert _near(xn - xA - lin[0], -dz[0] ** 2, 1e-15) and _near(yn - xA, lin[1], 1e-15)
    # 開控制後的非線性軌道 vs 線性預測
    s2 = ogy_series(BOOK_K, xA + 1e-4, xA - 1e-4, on=0, n=8)
    Z = np.array([1e-4, -1e-4])
    for j in range(1, 8):
        Z = closed_loop(BOOK_K) @ Z
        assert np.hypot(s2["x"][j] - xA - Z[0], s2["y"][j] - xA - Z[1]) < 3e-8
    # ---------------------------------------------------------------- 等待時間（非書上；數值佐證）
    Wt = card19("wait")
    tab = Wt["tab"]
    assert all(tab[e]["frac"] == 1.0 for e in WAIT_EPS)                                 # 2000 個起點都抓得到
    means = [tab[e]["mean"] for e in WAIT_EPS]
    assert means[1] < means[2] < means[3] < means[4]                                    # 控制區越小，等越久
    assert all(tab[e]["amax"] <= Wt["normK"] * e + 1e-12 for e in WAIT_EPS)            # 推力 ≤ |K| ε
    assert -1.8 < Wt["slope"] < -1.2                                                    # 平均等待約 ∝ ε^{−1.5}（ε = 0.05、0.02、0.01）
    assert tab[0.05]["p90"] / max(tab[0.05]["p10"], 1) > 10                             # 等多久很看起點
    assert Wt["first"] == 20                                                            # 書上的起點 (0.5, 0.6)：ε = 0.05 時第 20 步就進來
    Pa = attractor_pts(25)                                                              # 第二法：numba 的等待時間 ＝ 純 Python 的 ogy_series（同一規則）
    steps = wait_table()["steps_0.05"]
    for i in range(25):
        nn = int(steps[i])
        so = ogy_series(BOOK_K, Pa[i, 0], Pa[i, 1], on=0, n=nn + 150, eps=0.05)
        assert so["ctrl"][nn] and so["ctrl"][nn:nn + 100].all() and (nn == 0 or not so["ctrl"][nn - 1])
        assert abs(so["x"][-1] - xA) < 1e-9
    # 習題 19.3、19.5（a = 1.4）
    e3 = Wt["ex3"]
    assert [round(v, 3) for v in e3["fixed"]] == [0.921, -1.521]                        # 解答：(0.921, 0.921)、(−1.521, −1.521)
    assert [round(v, 3) for v in e3["cyc2"]] == [-0.763, 1.363]                         # 解答：(−0.763, 1.363)、(1.363, −0.763)
    x1, x2 = e3["cyc2"]
    X, Y = hen(x1, x2, 1.4)
    X2, Y2 = hen(X, Y, 1.4)
    assert _near(X2, x1, 1e-12) and _near(Y2, x2, 1e-12) and not _near(X, x1, 1e-3)
    ev = e3["cyc2_eig"]
    assert ev[0] < -1 < ev[1] < 1 and _near(ev[0] * ev[1], BETA ** 2, 1e-12)            # 週期 2 也是鞍點
    assert abs(e3["eigA"]["lu"]) > 1 > abs(e3["eigA"]["ls"]) and abs(e3["eigB"]["lu"]) > 1 > abs(e3["eigB"]["ls"])
    assert in_triangle(K_deadbeat(1.4), 1.4)
    Es = Wt["ex5"]["esc"]
    bd = dict(zip(np.round(Es["a"], 3).tolist(), Es["bounded"].tolist()))
    md = dict(zip(np.round(Es["a"], 3).tolist(), Es["median"].tolist()))
    assert bd[1.2] > 0.7 and bd[1.24] > 0.7 and bd[1.25] == 0.0 and bd[1.4] == 0.0     # 習題 19.4、19.5 照印的 (1.4, 0.4)：沒有吸引子，隨機起點全部逃走（數值佐證）
    assert 10 <= md[1.4] <= 30                                                          # 逃走步數的中位數約 19
    assert all(_esc(1.4, BETA, p[0], p[1], 10 ** 5) >= 0 for p in attractor_pts(200))   # a = 1.2 吸引子上的點，換成 a = 1.4 也全部逃走
    with np.errstate(all="ignore"):
        Ph = _maps().henon_orbit(1.4, BETA, 0.1, 0.0, 2000)                              # 第二法：ds_maps 的 X 形式（α = 1.4、β = 0.4，共軛的同一個映射）也逃走
    assert not np.isfinite(Ph[-1, 0])
    capf = float((Es["ctrl"] >= 0).mean())
    assert 0.0 < capf < 0.5                                                             # OGY（ε = 0.1）在逃走前抓到的只有少數（數值佐證）
    assert abs(_maps().henon_orbit(1.4, 0.3, 0.1, 0.0, 20000)[-1, 0]) < 2                # 經典的 β = 0.3 才有吸引子（推論：可能想用 0.3）
    # 習題 19.6、19.7（第 16 章的 Ikeda 映射）
    assert Wt["n_ikeda"] == {2.7: 1, 4.0: 3, 7.0: 9}                                    # 解答：1、3、9 個
    E0 = Wt["ikeda"][2.7][0][0]
    assert _near(E0.real, 2.731, 5e-4) and _near(E0.imag, 0.413, 5e-4)                  # 解答：(2.731, 0.413)
    F2 = _apps().fixed_points_2d(7.0, 0.15)
    assert len(F2) == 9                                                                 # 第二法：二維 fsolve
    # ---------------------------------------------------------------- 19.4 主從同步（Pecora–Carroll）
    C = card19("pc")
    t, X = C["t"], C["X"]
    tr, Xr = pc_rk4()
    assert np.abs(Xr[:21] - X[:21]).max() < 2e-3                                        # odeint（Program 19c，rtol 1e-6）vs 自己的 RK4，t ≤ 2（混沌：之後分開）
    e = C["e"]
    assert _near(C["e0"], math.sqrt(200), 1e-12)
    assert np.all(e[:150] <= C["bound"][:150] * (1 + 1e-6) + 1e-9)                      # |e(t)| ≤ |e(0)| e^{−t}（V′ = −e2² − 4e3² ≤ −2V 的證明）
    assert e[-1] < 1e-10                                                                # 同步
    l1, l2 = C["cle"][1]
    assert _near(l1 + l2, -5.0, 2e-3) and -2.5 - 1e-3 <= l1 <= -1 and l2 <= l1          # x1 驅動：和 = −(1+b) = −5，每個 ≤ −1 ⇒ λ1 ∈ [−2.5, −1]
    assert _near(C["rate"], l1, 0.3)                                                    # 誤差的衰減率（Program 19c 的資料）≈ 最大的條件指數
    assert np.allclose(sorted(C["cle"][2]), [-16.0, -4.0], atol=2e-3)                   # x2 驅動：下三角，恰好 −σ、−b
    a3, b3 = C["cle"][3]
    assert abs(a3) < 0.01 and _near(a3 + b3, -17.0, 2e-3)                               # x3 驅動：λ1 = 0（驅動的 (x1, x2) 本身是解）⇒ 不同步
    # x3 驅動的「回應可以是驅動的任意倍數」：y = c (x1, x2) 是回應方程的解（c = 0.5，同一個 RK4 一起走）
    s_, b_, r_ = PC

    def resp(y, x3):
        return np.array([s_ * (y[1] - y[0]), (r_ - x3) * y[0] - y[1]])
    u = np.array([15.0, 20.0, 30.0])
    yv = 0.5 * u[:2]
    h = 0.001
    for _ in range(5000):
        a1 = _lor(u, s_, b_, r_)                                                     # 驅動的 RK4 階段；回應用同一組階段的 x3
        a2 = _lor(u + 0.5 * h * a1, s_, b_, r_)
        a3_ = _lor(u + 0.5 * h * a2, s_, b_, r_)
        a4 = _lor(u + h * a3_, s_, b_, r_)
        c1 = resp(yv, u[2])
        c2 = resp(yv + 0.5 * h * c1, u[2] + 0.5 * h * a1[2])
        c3 = resp(yv + 0.5 * h * c2, u[2] + 0.5 * h * a2[2])
        c4 = resp(yv + h * c3, u[2] + h * a3_[2])
        yv = yv + h / 6 * (c1 + 2 * c2 + 2 * c3 + c4)
        u = u + h / 6 * (a1 + 2 * a2 + 2 * a3_ + a4)
    assert np.abs(yv - 0.5 * u[:2]).max() < 1e-8                                        # 回應 = 驅動的一半，一直保持（不會同步到驅動）
    assert C["lorenz_exps"][0] > 1.0                                                    # σ = 16、b = 4、r = 45.92 的驅動是混沌（數值佐證）
    # ---------------------------------------------------------------- 19.4 廣義同步（Abarbanel：Rössler 拉 Lorenz）
    G = card19("gs")
    lam = G["lam"]
    gg = G["g"]
    assert np.all(lam[gg <= 5.0, 0] > 0.5) and np.all(lam[gg >= 6.0, 0] < -0.1)         # 書上的起點：g ≤ 5 回應自己混沌、g ≥ 6 條件指數 < 0（數值佐證）
    assert _near(G["lam8"], -0.319, 0.02) and _near(G["lam4"], 1.244, 0.05)
    assert _near(G["rate8"], G["lam8"], 0.08)                                          # Program 19d 的 |y − z| 衰減率 ≈ 條件指數（第二法）
    assert G["run8"]["e_end"] < 1e-9 and G["run4"]["e"][-1] > 1.0                        # 圖 19.8：g = 8 同步、g = 4 不同步
    lo, hi = G["run8"]["y2r"]
    assert 13.5 < lo < 14.5 and 18.3 < hi < 19.0                                        # 圖 19.8(a) 的 y2 在 15–18 附近：回應被拉在 C+ 附近
    fr = dict(zip(G["basin_g"].tolist(), G["basin"].tolist()))
    assert fr[4.0] < 0.1 and 0.3 < fr[8.0] < 0.75                                       # 隨機起點：g = 8 也只有約一半同步（兩個盆地；書：要在同一個盆地）
    assert G["b4_8"] > 200 and G["bq_8"] > 90                                           # g = 8 的 Lyapunov 條件（兩種寫法）都不成立：條件是充分的、遠不必要
    # Lyapunov 條件的推導（非書上）：c(σ+g) > (cσ + r − z3)²/4 + z2²/(4b) 是 V′ < 0 的充要條件
    import sympy as sp
    e1, e2, e3, z2, z3 = sp.symbols("e1 e2 e3 z2 z3", real=True)
    cc, gs_, ss, rr, bb = sp.symbols("c g sigma r b", positive=True)
    y1 = sp.Symbol("y1")
    de1 = ss * (e2 - e1) - gs_ * e1
    de2 = rr * e1 - e2 - (y1 * e3 + z3 * e1)
    de3 = (y1 * e2 + z2 * e1) - bb * e3
    Vd = sp.expand(cc * e1 * de1 + e2 * de2 + e3 * de3)
    Mq = sp.Matrix([[-cc * (ss + gs_), (cc * ss + rr - z3) / 2, z2 / 2], [(cc * ss + rr - z3) / 2, -1, 0], [z2 / 2, 0, -bb]])
    ev_ = sp.Matrix([e1, e2, e3])
    assert sp.expand((ev_.T * Mq * ev_)[0] - Vd) == 0                                  # V′ = eᵀ M e（y1 的項消掉了）
    det = sp.expand(-Mq.det())                                                          # −M 正定 ⇔ 三個主子式 > 0；最後一個：
    target = sp.expand(bb * (cc * (ss + gs_) - (cc * ss + rr - z3) ** 2 / 4) - z2 ** 2 / 4)
    assert sp.simplify(det - target) == 0
    for c_, form in ((4, "正確"), (sp.Rational(1, 4), "書上")):
        gthr = sp.solve(sp.Eq(target.subs(cc, c_), 0), gs_)[0]
        if form == "正確":
            assert sp.simplify(gthr - ((ss + (rr - z3) / 4) ** 2 + z2 ** 2 / (16 * bb) - ss)) == 0
        else:
            assert sp.simplify(gthr - ((ss / 4 + rr - z3) ** 2 + z2 ** 2 / bb - ss)) == 0   # 書上的式子 = c = 1/4（V = ½(¼e1² + …)），而且要 g > 它
        assert sp.diff(target.subs(cc, c_), gs_) > 0                                   # g 越大越容易滿足 ⇒ 條件是 g > …（書上印 <）
    assert _near(lyap_bound(18.0, 44.0, 4.0), (16 + 1.92 / 4) ** 2 + 18.0 ** 2 / 64 - 16, 1e-9)
    assert G["rossler_exps"][0] > 0.03                                                  # Rössler μ = 5.7 的驅動是混沌（數值佐證）
    return time.time() - t0


def check():
    t = check19()
    print(f"check19 {t:.1f} 秒")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("ds_control 全部驗證通過")
