# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_species.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_species.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 4 章 Interacting Species 的數學
（純 Python＋numpy，不 import manim；分類用同資料夾的 ds_core.classify。scipy 只在 check() 裡當獨立的第二種算法）。
式子、頁碼、參數的來源與書上的錯誤見 ref\md\ch04_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。

模型物件 Model（每個例子一個）
    m.key "4.1a" 之類；m.zh 中文短名；m.page 書頁；m.tex 兩行 LaTeX（已避開 \! \; \:）；m.labels 軸名 ("x","y") 或 ("S","I")
    m.fs(x, y) -> (ẋ, ẏ)           純算術（x, y 可以是 float 或 numpy 陣列）；積分用這個（快）
    m.f(p) -> np.array([ẋ, ẏ])     p = (x, y)，可以是 (2, …) 的網格（給 PhasePlane.field／nullcline）
    m.jac(p) -> 2×2                 解析 Jacobian
    m.eqs  dict 名稱 -> (x, y)       第一象限（含軸）的平衡點；m.box 建議的畫面範圍 ((x0,x1),(y0,y1))；m.params 參數 dict
    m.kind(name) -> ds_core.classify 的 dict（kind、zh、eig、nice …）

積分（純 numpy／float 的固定步長 RK4）
    rk4(m, x0, t_end, dt=0.01, every=1, stop=None) -> (t, X)    X 是 (N,2)；stop(x, y) 為真就停（例：出框、滅絕）
    hausdorff(A, B)                                 兩組點的 Hausdorff 距離（極限環收斂的核對）
    section_times(t, X, x_star)                     x(t) 由下往上穿過 x = x_star 的時刻（線性內插）
    fft_period(t, X, col=0)                         主頻的週期（補零 FFT＋拋物線內插；和截面法是兩種獨立算法）

4.1 競爭物種（式 (4.1)：ẋ = x(β − δx − γy)、ẏ = y(b − dy − cx)）
    competing(beta, delta, gamma, b, d, c, key=…, box=…) -> Model，另有
        .C1 = γc − δd、.C2 = γb − βd、.C3 = βc − δb；.eqs = {"O","P","Q"} 再加 "R"（R 在第一象限時）
        .R = (C2/C1, C3/C1)（可能不在第一象限）；.null_x = (δ, γ, β)：ẋ=0 的直線 δx + γy = β；.null_y = (c, d, b)：cx + dy = b
    COMP_A   圖 4.1(a)：β=b=1、δ=d=2、γ=c=1（共存，R = (1/3, 1/3) 穩定節點）
    COMP_B   圖 4.1(b)：β=b=2、δ=d=1、γ=c=2（互相排斥，R = (2/3, 2/3) 鞍點，分界線 y = x）
    EXER1    習題 4.1：ẋ = 2x − x² − xy、ẏ = 3y − y² − 2xy（R = (1, 1) 鞍點 λ = −1 ± √2，分界線是曲線）
    XWIN、YWIN   零斜線不相交的兩種排列（x 必勝：ẏ 的直線 x + 2y = 1.5 整條在 x + y = 2 下方；y 必勝對稱）
    ARRANGE  {"coexist": COMP_A, "exclusion": COMP_B, "x wins": XWIN, "y wins": YWIN}（四種零斜線排列一覽）
    comp_k(k)    ẋ = x(1 − 2x − ky)、ẏ = y(1 − 2y − kx)（k = 1 是 COMP_A；k < 2 共存、k > 2 互相排斥；R = (1/(2+k), 1/(2+k))）
    comp_b(b)    ẋ = x(1 − 2x − y)、ẏ = y(b − 2y − x)（推 ẏ 那條直線的截距；1/2 < b < 2 共存、b > 2 y 必勝、b < 1/2 x 必勝；
                 R = ((2 − b)/3, (2b − 1)/3)）
    outcome(m) -> (key, zh)         用兩條零斜線在兩軸上的截距判斷：coexist 共存／exclusion 互相排斥／x wins／y wins
    outcome_numeric(m, n=5, t_end=150)  第二種算法：第一象限 n×n 個起點各積分到 t_end，看終點收斂到哪個平衡點 -> 同樣的 key
    separatrix(m, t_end=30, eps=1e-6) -> (N,2)   鞍點 R 的穩定流形（第一象限內的兩支接成一條，從一端經過 R 到另一端）

4.2 掠食者–獵物
    lotka_volterra(alpha, c, gamma, delta) -> Model（式 (4.2)：ẋ = x(α − cy)、ẏ = y(γx − δ)；O 鞍點、P = (δ/γ, α/c) 中心）
    LV       本系列定案 (α, c, γ, δ) = (1, 1, 1, 3)（從圖 4.2、4.3 反推，P = (3, 1)）
    LV_STARTS = ((1, 2), (1.6, 1), (2.7, 1))   圖 4.2 的三條閉軌（大＝書上 x(0)=1, y(0)=2；中；小）；LV_BOOK_EXTRA = (3, 5)
    lv_logK(x, y, m=LV)             ln K = δ ln x − γx + α ln y − cy（沿軌跡不變；畫等高線用這個）
    lv_K(x, y, m=LV)                K = x^δ y^α e^{−γx−cy}
    lv_extent(x0, m=LV) -> (xmin, xmax, ymin, ymax)   由守恆量解出閉軌的範圍（二分法）
    lv_period(x0, m=LV, method="event"|"quad")       事件法（RK4 積分、兩次穿過 x = δ/γ 的時間差）或守恆量積分法（∮dx/ẋ，Gauss–Legendre）
    lv_orbit(x0, m=LV, n_periods=1, dt=0.002) -> (t, X)   一整圈（或 n 圈）的軌跡
    lv_small_period(m=LV)           小振幅週期 2π/√(αδ)
    lv_perturbed(eps, m=LV) -> Model   ẋ = x(α − cy − εx)（加一點獵物的自我限制）：P 變成焦點，閉軌散掉（結構不穩定）
    holling_tanner(N) -> Model      式 (4.3)：ẋ = x(1 − x/7) − 6xy/(7 + 7x)、ẏ = 0.2y(1 − Ny/x)；eqs {"B": (7,0), "E": 內部平衡點}
    HT25、HT05                      N = 2.5（E = (5,2) 穩定焦點）、N = 0.5（E = (1,2) 不穩定焦點＋穩定極限環）
    ht_equilibrium(N) -> (x*, y*)   內部平衡點（x² − 6(1 − 1/N)x − 7 = 0 的正根，y* = x*/N）
    ht_nullclines(N, xs) -> dict    ẋ=0：y = (7 − x)(1 + x)/6（駝峰）；ẏ=0：y = x/N（兩條都是解析式，另有 x = 0、y = 0）
    ht_hopf_N() -> N_c              內部平衡點的跡 = 0 的 N（N < N_c 時不穩定、長出極限環；二分法）
    ht_orbit(N, x0=(7, 0.1), t_end=200, dt=0.01) -> (t, X)   Program 04a 的時間圖與相圖（起點 (7, 0.1)）
    ht_limit_cycle(N=0.5, x0=(7, 0.1)) -> dict(T, T_fft, xmin, xmax, ymin, ymax, cycle, eq)   （有快取）

4.3 宿主–寄生–掠食者（式 (4.4)，Hall 等人）
    host_parasite(b=0.4, c=0.05, theta=5, alpha=0.05, beta=0.05, d=0.05, P=1, gamma=1, hS=1) -> Model（軸 S、I）
        Ṡ = bS[1 − c(S + I)] − dS − βSI − f_S、İ = βSI − (d + α)I − f_I；f_S = PS/(h_S + S + θγI)、f_I = PθI/(h_S + S + θγI)
    HP_BOOK      書上的參數（θ = 5）：S–I 平面上的極限環共存
    HP_EXTINCT   同上但 θ = 1（掠食者不挑食）：宿主與寄生者都滅絕（本專案找的，check() 驗證）
    HP_NOPARA    同上但 θ = 10（非常挑感染者吃）：寄生者消失、宿主停在 S* = 14.21
    hp_cycle(m=HP_BOOK, x0=(10, 1), t_transient=2000) -> dict(T, T_fft, Smin, Smax, Imin, Imax, cycle)   （有快取）
    hp_extinction_time(m, x0=(10, 1), thresh=0.01) -> 第一次 S < thresh 的時刻（不滅絕就 None）
    hp_parasite_free(m) -> list[S*]  I = 0 時的平衡點（b(1 − cS) − d − P/(h_S + S) = 0 的根）；m.eqs 的 "S1"、"S2"
    hp_interior(m) -> (S*, I*) 或 None   內部平衡點（Newton）；m.eqs["E"]（θ = 1、5、10 都是不穩定焦點；只有 θ = 5 有極限環繞著它）

給場景的數字
    card_values() -> dict           每幕畫面上的數字；場景 check_math() 只 assert 自己用到的
    verify_book_text(md_dir=None)   書上錯誤的原文核對（讀 ref\md\4.1.md、4.2.md；找不到就回傳 None）
check()：plan_ch04.md §0 表的每個數字（解析 vs 數值兩種算法）、書上錯誤（例 4.3 的臨界點名稱對調、例 4.1 的 J_R 少負號、常數列 a 應為 d）、
守恆量 K 沿軌跡不變、極限環週期兩種算法（截面 vs FFT）、Holling–Tanner 不同起點收斂到同一條閉軌（Hausdorff < 0.01）、
宿主–寄生的極限環與滅絕；`python utils/ds_species.py` 印出「ds_species 全部驗證通過」。
"""
import math
import sys
from functools import lru_cache

import numpy as np

try:                                    # lynch_ds：codes/utils/ds_species.py；combkit：combkit/ds_species.py
    from . import ds_core as C
except ImportError:
    try:
        from .. import ds_core as C  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/ds_species.py
        import ds_core as C  # type: ignore


# ============================================================ 模型物件與積分
class Model:
    def __init__(self, key, zh, page, tex, fs, jac, eqs, box, params, labels=("x", "y")):
        self.key, self.zh, self.page, self.tex = key, zh, page, tex
        self.fs, self._jac, self.eqs, self.box, self.params, self.labels = fs, jac, eqs, box, params, labels

    def f(self, p):
        p = np.asarray(p, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.array(self.fs(p[0], p[1]))

    def jac(self, p):
        return np.array(self._jac(float(p[0]), float(p[1])), dtype=float)

    def kind(self, name):
        return C.classify(self.jac(self.eqs[name]))

    def __repr__(self):
        return f"Model({self.key}, {self.params})"


def rk4(m, x0, t_end, dt=0.01, every=1, stop=None):
    """固定步長 RK4（純 float）；回傳 (t, X)。stop(x, y) 為真時記下該點就停。every = 每幾步存一點。"""
    fs = m.fs if isinstance(m, Model) else m
    x, y = float(x0[0]), float(x0[1])
    n = max(1, int(math.ceil(abs(t_end) / dt - 1e-9)))
    h = t_end / n
    ts, out = [0.0], [(x, y)]
    for k in range(1, n + 1):
        a1, b1 = fs(x, y)
        a2, b2 = fs(x + 0.5 * h * a1, y + 0.5 * h * b1)
        a3, b3 = fs(x + 0.5 * h * a2, y + 0.5 * h * b2)
        a4, b4 = fs(x + h * a3, y + h * b3)
        x += h / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4)
        y += h / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4)
        hit = stop is not None and stop(x, y)
        if k % every == 0 or k == n or hit:
            ts.append(k * h)
            out.append((x, y))
        if hit:
            break
    return np.array(ts), np.array(out)


def hausdorff(A, B, chunk=2000):
    A, B = np.asarray(A, float), np.asarray(B, float)

    def one(P, Q):
        best = 0.0
        for i in range(0, len(P), chunk):
            d = np.sqrt(((P[i:i + chunk, None, :] - Q[None, :, :]) ** 2).sum(-1)).min(1)
            best = max(best, d.max())
        return best
    return max(one(A, B), one(B, A))


def section_times(t, X, x_star, col=0):
    """X[:, col] 由下往上穿過 x_star 的時刻（線性內插）。"""
    z = X[:, col] - x_star
    k = np.nonzero((z[:-1] < 0) & (z[1:] >= 0))[0]
    return t[k] + (t[k + 1] - t[k]) * (-z[k]) / (z[k + 1] - z[k])


def fft_period(t, X, col=0, pad=16):
    """等距取樣的 X[:, col] 的主頻週期：去平均、Hann 窗、補零 pad 倍、主峰拋物線內插。"""
    z = X[:, col] - X[:, col].mean()
    z = z * np.hanning(len(z))
    dt = t[1] - t[0]
    n = pad * len(z)
    F = np.abs(np.fft.rfft(z, n))
    k = int(np.argmax(F[1:])) + 1
    a, b, c = np.log(F[k - 1] + 1e-300), np.log(F[k]), np.log(F[k + 1] + 1e-300)
    dk = 0.5 * (a - c) / (a - 2 * b + c)
    return n * dt / (k + dk)


def _bisect(g, lo, hi, it=200):
    """向量化二分法：g(lo) 與 g(hi) 異號（lo、hi 可以是陣列）。"""
    lo, hi = np.asarray(lo, float).copy(), np.asarray(hi, float).copy()
    glo = g(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        gm = g(mid)
        same = np.sign(gm) == np.sign(glo)
        lo = np.where(same, mid, lo)
        glo = np.where(same, gm, glo)
        hi = np.where(same, hi, mid)
    return 0.5 * (lo + hi)


# ============================================================ 4.1 競爭物種
def competing(beta, delta, gamma, b, d, c, key="4.1", zh="競爭物種", box=None):
    def fs(x, y):
        return x * (beta - delta * x - gamma * y), y * (b - d * y - c * x)

    def jac(x, y):
        return [[beta - 2 * delta * x - gamma * y, -gamma * x], [-c * y, b - 2 * d * y - c * x]]

    C1, C2, C3 = gamma * c - delta * d, gamma * b - beta * d, beta * c - delta * b
    eqs = {"O": (0.0, 0.0), "P": (0.0, b / d), "Q": (beta / delta, 0.0)}
    R = (C2 / C1, C3 / C1) if C1 != 0 else None
    if R is not None and R[0] > 0 and R[1] > 0:
        eqs["R"] = R
    if box is None:
        s = 1.25 * max(b / d, beta / delta, beta / gamma, b / c)
        box = ((0.0, s), (0.0, s))
    tex = (rf"\dot x=x\Big({_n(beta)}-{_n(delta, True)}x-{_n(gamma, True)}y\Big)",
           rf"\dot y=y\Big({_n(b)}-{_n(d, True)}y-{_n(c, True)}x\Big)")
    m = Model(key, zh, 96, tex, fs, jac, eqs, box, dict(beta=beta, delta=delta, gamma=gamma, b=b, d=d, c=c))
    m.C1, m.C2, m.C3, m.R = C1, C2, C3, R
    m.null_x, m.null_y = (delta, gamma, beta), (c, d, b)
    return m


def _n(v, coef=False):
    """係數寫成 TeX：1 → ""（當係數時）、0.5 → \\tfrac12、整數 → 整數。"""
    if coef and v == 1:
        return ""
    if float(v).is_integer():
        return str(int(v))
    for q in (2, 3, 4, 5, 10):
        if abs(v * q - round(v * q)) < 1e-12:
            return rf"\tfrac{{{int(round(v * q))}}}{{{q}}}"
    return f"{v:g}"


COMP_A = competing(1, 2, 1, 1, 2, 1, key="4.1a", zh="共存（圖 4.1(a)）", box=((0.0, 1.0), (0.0, 1.0)))
COMP_B = competing(2, 1, 2, 2, 1, 2, key="4.1b", zh="互相排斥（圖 4.1(b)）", box=((0.0, 3.0), (0.0, 3.0)))
EXER1 = competing(2, 1, 1, 3, 1, 2, key="ex4.1", zh="習題 4.1", box=((0.0, 4.0), (0.0, 4.0)))
XWIN = competing(2, 1, 1, 1.5, 2, 1, key="xwin", zh="x 必勝", box=((0.0, 2.5), (0.0, 2.5)))
YWIN = competing(1.5, 2, 1, 2, 1, 1, key="ywin", zh="y 必勝", box=((0.0, 2.5), (0.0, 2.5)))
ARRANGE = {"coexist": COMP_A, "exclusion": COMP_B, "x wins": XWIN, "y wins": YWIN}
OUTCOME_ZH = {"coexist": "共存", "exclusion": "互相排斥", "x wins": "x 必勝", "y wins": "y 必勝", "borderline": "臨界"}


def comp_k(k):
    """ẋ = x(1 − 2x − ky)、ẏ = y(1 − 2y − kx)：別人對我的競爭 k vs 自己對自己的限制 2。"""
    return competing(1, 2, k, 1, 2, k, key=f"k={k:g}", zh="競爭強度 k", box=((0.0, 0.8), (0.0, 0.8)))


def comp_b(b):
    """ẋ = x(1 − 2x − y)、ẏ = y(b − 2y − x)：推 ẏ = 0 那條直線 x + 2y = b 的截距。"""
    return competing(1, 2, 1, b, 2, 1, key=f"b={b:g}", zh="推動 y 的零斜線", box=((0.0, 1.5), (0.0, 1.5)))


def outcome(m, tol=1e-12):
    """零斜線截距判斷：ẋ=0 的直線在 x 軸截距 β/δ、y 軸截距 β/γ；ẏ=0 的直線 b/c、b/d。"""
    p = m.params
    xx, xy = p["beta"] / p["delta"], p["beta"] / p["gamma"]      # ẋ = 0 直線的 x、y 截距
    yx, yy = p["b"] / p["c"], p["b"] / p["d"]                    # ẏ = 0 直線的 x、y 截距
    if abs(xx - yx) < tol or abs(xy - yy) < tol:
        key = "borderline"
    elif xx < yx and yy < xy:
        key = "coexist"
    elif xx > yx and yy > xy:
        key = "exclusion"
    elif xx > yx and xy > yy:
        key = "x wins"
    else:
        key = "y wins"
    return key, OUTCOME_ZH[key]


def outcome_numeric(m, n=5, t_end=150.0, dt=0.05):
    """第二種算法：第一象限 n×n 個起點（避開對角線）積分，終點落在哪些平衡點。"""
    (x0, x1), (y0, y1) = m.box
    ends = set()
    for i in range(n):
        for j in range(n):
            p = (x0 + (i + 0.37) * (x1 - x0) / n, y0 + (j + 0.71) * (y1 - y0) / n)
            _, X = rk4(m, p, t_end, dt, every=10 ** 6)
            q = X[-1]
            name = min(m.eqs, key=lambda k: np.hypot(*(q - np.array(m.eqs[k]))))
            assert np.hypot(*(q - np.array(m.eqs[name]))) < 1e-3, (m.key, p, q)
            ends.add(name)
    if ends == {"R"}:
        return "coexist"
    if ends == {"P", "Q"}:
        return "exclusion"
    if ends == {"Q"}:
        return "x wins"
    if ends == {"P"}:
        return "y wins"
    return "?" + ",".join(sorted(ends))


def separatrix(m, t_end=30.0, eps=1e-6, dt=0.005):
    """鞍點 R 的穩定流形：沿穩定特徵向量 ±eps 出發、反向積分，出第一象限的框就停；接成一條（第一點在 v 的負方向那端）。"""
    R = np.array(m.eqs["R"])
    info = C.classify(m.jac(R))
    assert info["kind"] == "saddle", info["kind"]
    v = info["vecs"][:, 0]                           # eig 依實部排序：第 0 個是負的（穩定）
    (x0, x1), (y0, y1) = m.box

    tiny = 1e-3 * (x1 - x0)

    def out(x, y):                                   # 出框，或已經貼到原點（O 是不穩定節點，反向積分會無限靠近）
        return x < x0 - 1e-9 or y < y0 - 1e-9 or x > x1 * 1.05 or y > y1 * 1.05 or abs(x) + abs(y) < tiny

    branches = []
    for s in (-1, 1):
        _, X = rk4(m, R + s * eps * v, -t_end, dt, stop=out)
        branches.append(X)
    return np.vstack([branches[0][::-1], R[None, :], branches[1]])


# ============================================================ 4.2 Lotka–Volterra
def lotka_volterra(alpha, c, gamma, delta, key="4.2", box=((0.0, 8.0), (0.0, 4.5))):
    def fs(x, y):
        return x * (alpha - c * y), y * (gamma * x - delta)

    def jac(x, y):
        return [[alpha - c * y, -c * x], [gamma * y, -delta + gamma * x]]

    eqs = {"O": (0.0, 0.0), "P": (delta / gamma, alpha / c)}
    tex = (rf"\dot x=x\Big({_n(alpha)}-{_n(c, True)}y\Big)", rf"\dot y=y\Big({_n(gamma, True)}x-{_n(delta)}\Big)")
    return Model(key, "Lotka–Volterra", 99, tex, fs, jac, eqs, box, dict(alpha=alpha, c=c, gamma=gamma, delta=delta))


LV = lotka_volterra(1, 1, 1, 3)
LV_STARTS = ((1.0, 2.0), (1.6, 1.0), (2.7, 1.0))
LV_BOOK_EXTRA = (3.0, 5.0)


def lv_logK(x, y, m=LV):
    p = m.params
    with np.errstate(divide="ignore", invalid="ignore"):
        return p["delta"] * np.log(x) - p["gamma"] * x + p["alpha"] * np.log(y) - p["c"] * y


def lv_K(x, y, m=LV):
    return np.exp(lv_logK(x, y, m))


def _lv_roots(m, level):
    """閉軌 ln K = level：回傳 (xmin, xmax, ymin, ymax)。"""
    p = m.params
    xs, ys = p["delta"] / p["gamma"], p["alpha"] / p["c"]
    gx = lambda x: p["delta"] * np.log(x) - p["gamma"] * x            # noqa: E731
    gy = lambda y: p["alpha"] * np.log(y) - p["c"] * y                # noqa: E731
    rx, ry = level - gy(ys), level - gx(xs)
    big = 1e3
    return (float(_bisect(lambda x: gx(x) - rx, 1e-12, xs)), float(_bisect(lambda x: gx(x) - rx, xs, big)),
            float(_bisect(lambda y: gy(y) - ry, 1e-12, ys)), float(_bisect(lambda y: gy(y) - ry, ys, big)))


def lv_extent(x0, m=LV):
    return _lv_roots(m, float(lv_logK(*x0, m)))


def lv_small_period(m=LV):
    return 2 * math.pi / math.sqrt(m.params["alpha"] * m.params["delta"])


def lv_period(x0, m=LV, method="event", dt=0.002, nodes=400):
    p = m.params
    xs, ys = p["delta"] / p["gamma"], p["alpha"] / p["c"]
    if method == "event":
        # 正向積分，記錄 y 由下往上穿過 y = α/c（在 x > δ/γ 那一側）的時刻，取前兩次的差
        t, X = rk4(m, x0, 40.0, dt)
        z = X[:, 1] - ys
        k = np.nonzero((z[:-1] < 0) & (z[1:] >= 0) & (X[:-1, 0] > xs))[0]
        tc = t[k] + (t[k + 1] - t[k]) * (-z[k]) / (z[k + 1] - z[k])
        return float(np.mean(np.diff(tc)))
    # method == "quad"：T = ∮ dx/ẋ，上下兩支 y(x) 由守恆量解出；x = 中點 − 半寬·cos θ 消去端點的平方根奇點
    xmin, xmax, _, _ = lv_extent(x0, m)
    level = float(lv_logK(*x0, m))
    th, w = np.polynomial.legendre.leggauss(nodes)
    th = 0.5 * math.pi * (th + 1)
    w = 0.5 * math.pi * w
    xm, xr = 0.5 * (xmin + xmax), 0.5 * (xmax - xmin)
    x = xm - xr * np.cos(th)
    dxdth = xr * np.sin(th)
    gy = lambda y: p["alpha"] * np.log(y) - p["c"] * y                     # noqa: E731
    rhs = level - (p["delta"] * np.log(x) - p["gamma"] * x)
    ylo = _bisect(lambda y: gy(y) - rhs, np.full_like(x, 1e-12), np.full_like(x, ys))
    yhi = _bisect(lambda y: gy(y) - rhs, np.full_like(x, ys), np.full_like(x, 1e3))
    lower = dxdth / (x * (p["alpha"] - p["c"] * ylo))      # 下支 ẋ > 0，x 由 xmin 走到 xmax
    upper = dxdth / (x * (p["c"] * yhi - p["alpha"]))      # 上支 ẋ < 0，x 由 xmax 走回 xmin
    return float(np.sum(w * (lower + upper)))


def lv_orbit(x0, m=LV, n_periods=1, dt=0.002):
    T = lv_period(x0, m, "quad")
    return rk4(m, x0, n_periods * T, dt)


def lv_perturbed(eps, m=LV):
    """ẋ = x(α − cy − εx)、ẏ = y(γx − δ)：P 移到 (δ/γ, (α − εδ/γ)/c)，ε > 0 變穩定焦點、ε < 0 變不穩定焦點。"""
    p = m.params
    al, c, ga, de = p["alpha"], p["c"], p["gamma"], p["delta"]

    def fs(x, y):
        return x * (al - c * y - eps * x), y * (ga * x - de)

    def jac(x, y):
        return [[al - c * y - 2 * eps * x, -c * x], [ga * y, -de + ga * x]]

    eqs = {"O": (0.0, 0.0), "P": (de / ga, (al - eps * de / ga) / c)}
    if eps > 0:
        eqs["Q"] = (al / eps, 0.0)
    sign = "-" if eps >= 0 else "+"
    tex = (rf"\dot x=x\Big({_n(al)}-{_n(c, True)}y{sign}{abs(eps):g}x\Big)", m.tex[1])
    return Model(f"LV eps={eps:g}", "擾動的 Lotka–Volterra", 101, tex, fs, jac, eqs, m.box, dict(p, eps=eps))


# ============================================================ 4.2 Holling–Tanner
def ht_equilibrium(N):
    a = 1 - 1 / N
    x = 3 * a + math.sqrt(9 * a * a + 7)
    return (x, x / N)


def holling_tanner(N, box=((0.0, 8.0), (0.0, 5.0))):
    def fs(x, y):
        return x * (1 - x / 7) - 6 * x * y / (7 + 7 * x), 0.2 * y * (1 - N * y / x)

    def jac(x, y):
        return [[1 - 2 * x / 7 - 6 * y / (7 * (1 + x) ** 2), -6 * x / (7 + 7 * x)],
                [0.2 * N * y * y / (x * x), 0.2 - 0.4 * N * y / x]]

    eqs = {"B": (7.0, 0.0), "E": ht_equilibrium(N)}
    tex = (r"\dot x=x\Big(1-\frac{x}{7}\Big)-\frac{6xy}{7+7x}", rf"\dot y=0.2y\Big(1-\frac{{{N:g}y}}{{x}}\Big)")
    return Model(f"4.3 N={N:g}", "Holling–Tanner", 101, tex, fs, jac, eqs, box, dict(N=N))


HT25 = holling_tanner(2.5)
HT05 = holling_tanner(0.5)


def ht_nullclines(N, xs):
    xs = np.asarray(xs, float)
    return {"xdot0": np.column_stack([xs, (7 - xs) * (1 + xs) / 6]), "ydot0": np.column_stack([xs, xs / N])}


def ht_trace(N):
    return float(np.trace(holling_tanner(N).jac(ht_equilibrium(N))))


def ht_hopf_N():
    return float(_bisect(lambda n: np.vectorize(ht_trace)(n), 0.5, 2.5))


@lru_cache(maxsize=32)
def _ht_orbit(N, x0, t_end, dt, every):
    return rk4(holling_tanner(N), x0, t_end, dt, every)


def ht_orbit(N, x0=(7.0, 0.1), t_end=200.0, dt=0.01, every=1):
    t, X = _ht_orbit(float(N), tuple(map(float, x0)), float(t_end), float(dt), int(every))
    return t.copy(), X.copy()


@lru_cache(maxsize=8)
def _ht_cycle(N, x0, t_transient, dt):
    m = holling_tanner(N)
    _, X = rk4(m, x0, t_transient, dt, every=10 ** 9)
    t, Y = rk4(m, X[-1], 25 * 19.1, dt)
    xe, ye = ht_equilibrium(N)
    tc = section_times(t, Y, xe)
    T = float(np.mean(np.diff(tc[-10:])))
    k0, k1 = np.searchsorted(t, tc[-2]), np.searchsorted(t, tc[-1])
    cyc = Y[k0:k1 + 1]
    return dict(T=T, T_fft=fft_period(t, Y), xmin=float(Y[:, 0].min()), xmax=float(Y[:, 0].max()),
                ymin=float(Y[:, 1].min()), ymax=float(Y[:, 1].max()), cycle=cyc, eq=(xe, ye))


def ht_limit_cycle(N=0.5, x0=(7.0, 0.1), t_transient=600.0, dt=0.01):
    out = _ht_cycle(float(N), tuple(map(float, x0)), float(t_transient), float(dt))
    return dict(out, cycle=out["cycle"].copy())


# ============================================================ 4.3 宿主–寄生–掠食者
def host_parasite(b=0.4, c=0.05, theta=5.0, alpha=0.05, beta=0.05, d=0.05, P=1.0, gamma=1.0, hS=1.0,
                  key="4.4", box=((0.0, 20.0), (0.0, 6.0))):
    def fs(S, I):
        den = hS + S + theta * gamma * I
        return (b * S * (1 - c * (S + I)) - d * S - beta * S * I - P * S / den,
                beta * S * I - (d + alpha) * I - P * theta * I / den)

    def jac(S, I):
        den = hS + S + theta * gamma * I
        dS = b * (1 - c * (S + I)) - b * c * S - d - beta * I - P * (den - S) / den ** 2
        dI = -b * c * S - beta * S + P * S * theta * gamma / den ** 2
        eS = beta * I + P * theta * I / den ** 2
        eI = beta * S - (d + alpha) - P * theta * (den - theta * gamma * I) / den ** 2
        return [[dS, dI], [eS, eI]]

    tex = (r"\dot S=bS\big[1-c(S+I)\big]-dS-\beta SI-f_S", r"\dot I=\beta SI-(d+\alpha)I-f_I")
    params = dict(b=b, c=c, theta=theta, alpha=alpha, beta=beta, d=d, P=P, gamma=gamma, hS=hS)
    m = Model(key, "宿主–寄生–掠食者", 105, tex, fs, jac, {"O": (0.0, 0.0)}, box, params, labels=("S", "I"))
    for k, S in enumerate(hp_parasite_free(m)):
        m.eqs[f"S{k + 1}"] = (S, 0.0)
    E = hp_interior(m)
    if E is not None:
        m.eqs["E"] = E
    return m


def hp_parasite_free(m):
    """I = 0：b(1 − cS) − d − P/(h_S + S) = 0 ⇔ bc S² − (b − d − bc h_S) S + (P − (b − d) h_S) = 0 的正根。"""
    p = m.params
    b, c, d, P, h = p["b"], p["c"], p["d"], p["P"], p["hS"]
    A, B, Cc = b * c, -(b - d - b * c * h), P - (b - d) * h
    disc = B * B - 4 * A * Cc
    if disc < 0:
        return []
    r = sorted(((-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)))
    return [s for s in r if s > 0]


@lru_cache(maxsize=8)
def _hp_cycle(params, x0, t_transient, dt):
    m = host_parasite(**dict(params))
    _, X = rk4(m, x0, t_transient, dt, every=10 ** 9)
    t, Y = rk4(m, X[-1], 1500.0, dt)
    Sm = 0.5 * (Y[:, 0].min() + Y[:, 0].max())
    tc = section_times(t, Y, Sm)
    T = float(np.mean(np.diff(tc[-5:])))
    k0, k1 = np.searchsorted(t, tc[-2]), np.searchsorted(t, tc[-1])
    return dict(T=T, T_fft=fft_period(t, Y), Smin=float(Y[:, 0].min()), Smax=float(Y[:, 0].max()),
                Imin=float(Y[:, 1].min()), Imax=float(Y[:, 1].max()), cycle=Y[k0:k1 + 1])


def hp_cycle(m=None, x0=(10.0, 1.0), t_transient=2000.0, dt=0.05):
    m = m or HP_BOOK
    out = _hp_cycle(tuple(sorted(m.params.items())), tuple(map(float, x0)), float(t_transient), float(dt))
    return dict(out, cycle=out["cycle"].copy())


def hp_interior(m, guess=None, it=50):
    """內部平衡點（S*, I* > 0）：Newton 法（解析 Jacobian），起點預設 (6, 2)；找不到回傳 None。"""
    z = np.array(guess or (6.0, 2.0), float)
    for _ in range(it):
        step = np.linalg.solve(m.jac(z), m.f(z))
        z = z - step
        if np.abs(step).max() < 1e-14:
            break
    ok = np.abs(m.f(z)).max() < 1e-12 and z[0] > 0 and z[1] > 0
    return (float(z[0]), float(z[1])) if ok else None


HP_BOOK = host_parasite()
HP_EXTINCT = host_parasite(theta=1.0, key="4.4 theta=1")
HP_NOPARA = host_parasite(theta=10.0, key="4.4 theta=10")


def hp_extinction_time(m, x0=(10.0, 1.0), thresh=0.01, t_end=1000.0, dt=0.02):
    t, X = rk4(m, x0, t_end, dt, stop=lambda S, I: S < thresh)
    return float(t[-1]) if X[-1, 0] < thresh else None


# ============================================================ 給場景的數字
def card_values():
    V = {}
    for name, m in (("A", COMP_A), ("B", COMP_B), ("E1", EXER1), ("XW", XWIN), ("YW", YWIN)):
        V[name] = dict(C=(m.C1, m.C2, m.C3), eqs=dict(m.eqs), outcome=outcome(m)[0],
                       kinds={k: m.kind(k)["kind"] for k in m.eqs},
                       eig={k: tuple(np.round(np.real_if_close(m.kind(k)["eig"]), 6)) for k in m.eqs})
    V["kc"] = 2.0                                                  # comp_k 的臨界值（兩條零斜線重合）
    V["b_range"] = (0.5, 2.0)                                      # comp_b 共存的 b 範圍
    lv = dict(P=LV.eqs["P"], eigP=(-math.sqrt(3) * 1j, math.sqrt(3) * 1j), eigO=(-3.0, 1.0),
              small_T=lv_small_period(), starts={})
    for s in LV_STARTS + (LV_BOOK_EXTRA,):
        xmn, xmx, ymn, ymx = lv_extent(s)
        lv["starts"][s] = dict(T=lv_period(s, method="quad"), xmin=xmn, xmax=xmx, ymin=ymn, ymax=ymx,
                               logK=float(lv_logK(*s)))
    pe = lv_perturbed(0.05)
    lv["pert"] = dict(eps=0.05, P=pe.eqs["P"], eig=tuple(pe.kind("P")["eig"]), kind=pe.kind("P")["kind"])
    V["LV"] = lv
    ht = {}
    for N, m in ((2.5, HT25), (0.5, HT05)):
        ht[N] = dict(E=m.eqs["E"], kindE=m.kind("E")["kind"], eigE=tuple(m.kind("E")["eig"]),
                     JE=m.jac(m.eqs["E"]), JB=m.jac(m.eqs["B"]), eigB=tuple(np.real(m.kind("B")["eig"])))
    ht["vecB"] = (-5 / 8, 1.0)
    ht["N_hopf"] = ht_hopf_N()
    lc = ht_limit_cycle()
    ht["cycle"] = {k: lc[k] for k in ("T", "T_fft", "xmin", "xmax", "ymin", "ymax")}
    V["HT"] = ht
    hc = hp_cycle()
    V["HP"] = dict(cycle={k: hc[k] for k in ("T", "T_fft", "Smin", "Smax", "Imin", "Imax")},
                   eig_O=tuple(np.real(HP_BOOK.kind("O")["eig"])), E=HP_BOOK.eqs["E"], eig_E=tuple(HP_BOOK.kind("E")["eig"]),
                   S_free=hp_parasite_free(HP_BOOK),
                   extinct_theta=HP_EXTINCT.params["theta"], extinct_time=hp_extinction_time(HP_EXTINCT),
                   nopara_theta=HP_NOPARA.params["theta"], nopara_S=hp_parasite_free(HP_NOPARA)[-1])
    return V


def verify_book_text(md_dir=None):
    """書上錯誤的原文核對（讀 ref\\md 的 4.1.md、4.2.md；md_dir 預設是本檔往上兩層的 ref\\md，combkit 裡沒有就回傳 None）。"""
    from pathlib import Path
    md = Path(md_dir) if md_dir else Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "4.1.md").exists():
        return None
    t1, t2 = (md / "4.1.md").read_text(encoding="utf-8"), (md / "4.2.md").read_text(encoding="utf-8")
    return {
        "ex1_lists_a": "β, δ, γ, a, b, and c" in t1 and "ẏ = y(b −dy −cx)" in t1,
        "ex1_JR_no_minus": "JR = 1\nC1\n▯\nδC2\nγC2" in t1,
        "ex3i_A_is_interior": "A = (5, 2) and\nB = (7, 0)" in t2,
        "ex3ii_A_is_interior": "A = (1, 2) and\nB = (7, 0)" in t2,
        "ex3_JA_is_saddle_matrix": t2.count("JA =\n▯\n−1\n−3/4\n0\n1/5") + t2.count("JA =\n▯ −1\n−3/4\n0\n1/5") == 2,
        "ex3_JB_i": "JB =\n▯ −10/21\n−5/7\n2/25\n−1/5" in t2,
        "lv_about_5": "the period of both cycles is about 5 years" in t2,
    }


# ============================================================ 自我測試
def check():
    from scipy.integrate import solve_ivp                       # 只在這裡用：獨立的第二種積分器
    import time
    t_start = time.time()

    def ivp(m, x0, T, n=4001, **kw):
        r = solve_ivp(lambda t, z: m.fs(z[0], z[1]), (0, T), x0, rtol=1e-11, atol=1e-13, method="DOP853",
                      t_eval=np.linspace(0, T, n), **kw)
        return r.t, r.y.T

    def close(a, b, tol=1e-9):
        return np.allclose(np.asarray(a, complex), np.asarray(b, complex), atol=tol)

    def jac_ok(m):
        for name, p in m.eqs.items():
            assert np.allclose(m.jac(p), C.jacobian(m.f, np.array(p, float)), atol=1e-6), (m.key, name)
            assert np.allclose(m.f(np.array(p, float)), 0, atol=1e-12), (m.key, name)

    # ---------- 4.1 一般式：O, P, Q, R 與 J_R
    for m in (COMP_A, COMP_B, EXER1, XWIN, YWIN, comp_k(1), comp_k(4), comp_b(1.5)):
        jac_ok(m)
        if m.R is not None:
            R = np.array(m.R)
            assert np.allclose(m.f(R), 0, atol=1e-12)
            p = m.params
            JR_true = -np.array([[p["delta"] * m.C2, p["gamma"] * m.C2], [p["c"] * m.C3, p["d"] * m.C3]]) / m.C1
            JR_book = -JR_true                                       # 書上 p. 97 的 J_R 少了負號
            assert np.allclose(m.jac(R), JR_true) and not np.allclose(m.jac(R), JR_book)
        # R 在第一象限 ⟺ C1, C2, C3 同號
        same = (m.C1 > 0 and m.C2 > 0 and m.C3 > 0) or (m.C1 < 0 and m.C2 < 0 and m.C3 < 0)
        assert same == ("R" in m.eqs), m.key
    # 圖 4.1(a)
    A = COMP_A
    assert (A.C1, A.C2, A.C3) == (-3, -1, -1) and close(A.eqs["R"], (1 / 3, 1 / 3)) and A.eqs["P"] == (0, 0.5) and A.eqs["Q"] == (0.5, 0)
    kO = A.kind("O")
    assert kO["kind"] == "unstable singular node" and close(kO["eig"], (1, 1))
    for nm in "PQ":
        k = A.kind(nm)
        assert k["kind"] == "saddle" and close(sorted(np.real(k["eig"])), (-1, 0.5))
    kR = A.kind("R")
    assert kR["kind"] == "stable node" and close(kR["eig"], (-1, -1 / 3)) and kR["nice"] == [(1, 1), (1, -1)]
    assert close(C.eig_charpoly(A.jac(A.eqs["R"])), sorted([-1, -1 / 3]))
    # 圖 4.1(b)
    B = COMP_B
    assert (B.C1, B.C2, B.C3) == (3, 2, 2) and close(B.eqs["R"], (2 / 3, 2 / 3)) and B.eqs["P"] == (0, 2) and B.eqs["Q"] == (2, 0)
    assert B.kind("O")["kind"] == "unstable singular node" and close(B.kind("O")["eig"], (2, 2))
    for nm in "PQ":
        k = B.kind(nm)
        assert k["kind"] == "stable degenerate node" and close(k["eig"], (-2, -2)) and k["n_indep"] == 1, k
    kR = B.kind("R")
    assert kR["kind"] == "saddle" and close(kR["eig"], (-2, 2 / 3)) and kR["nice"] == [(1, 1), (1, -1)]
    sep = separatrix(B)
    assert np.max(np.abs(sep[:, 0] - sep[:, 1])) < 1e-6 and sep[:, 0].min() < 0.01 and sep[:, 0].max() > 3.0
    # S_P = {y > x}、S_Q = {y < x}：分界線兩側各取點積分（RK4 vs solve_ivp）
    for p0, want in (((0.5, 0.52), "P"), ((0.52, 0.5), "Q"), ((2.5, 2.6), "P"), ((2.6, 2.5), "Q"), ((0.05, 0.06), "P")):
        _, X = rk4(B, p0, 40, 0.01)
        _, Y = ivp(B, p0, 40)
        assert np.hypot(*(X[-1] - B.eqs[want])) < 1e-4 and np.hypot(*(Y[-1] - B.eqs[want])) < 1e-4, (p0, X[-1])
    # 習題 4.1
    E = EXER1
    assert E.eqs["P"] == (0, 3) and E.eqs["Q"] == (2, 0) and close(E.eqs["R"], (1, 1))
    assert close(E.kind("P")["eig"], (-3, -1)) and close(E.kind("Q")["eig"], (-2, -1))
    kR = E.kind("R")
    assert kR["kind"] == "saddle" and close(kR["eig"], (-1 - math.sqrt(2), -1 + math.sqrt(2)))
    sepE = separatrix(E)
    assert np.max(np.abs(sepE[:, 1] - sepE[:, 0])) > 0.1                      # 不是直線 y = x
    # 分界線上下各偏一點：上方 → P、下方 → Q（兩種積分器）
    for xq in (0.5, 1.5, 2.5):
        q = sepE[np.argmin(np.abs(sepE[:, 0] - xq))]
        for dy, want in ((0.02, "P"), (-0.02, "Q")):
            _, X = rk4(E, (q[0], q[1] + dy), 60, 0.01)
            _, Y = ivp(E, (q[0], q[1] + dy), 60)
            assert np.hypot(*(X[-1] - E.eqs[want])) < 1e-4 and np.hypot(*(Y[-1] - E.eqs[want])) < 1e-4, (q, dy)
    # 四種排列：截距判斷 vs 積分
    for key, m in ARRANGE.items():
        assert outcome(m)[0] == key and outcome_numeric(m) == key, (key, outcome_numeric(m))
    for k, key in ((1, "coexist"), (1.5, "coexist"), (2.5, "exclusion"), (4, "exclusion")):
        m = comp_k(k)
        assert outcome(m)[0] == key and outcome_numeric(m) == key and close(m.R, (1 / (2 + k), 1 / (2 + k)))
    assert outcome(comp_k(2))[0] == "borderline"
    for b, key in ((0.3, "x wins"), (1.0, "coexist"), (1.8, "coexist"), (2.5, "y wins")):
        m = comp_b(b)
        assert outcome(m)[0] == key and outcome_numeric(m) == key and close(m.R, ((2 - b) / 3, (2 * b - 1) / 3))
    # 例 4.1 的常數列 a 應為 d：方程裡只有 d（文字核對在 ch04_formulas.md）
    assert set(COMP_A.params) == {"beta", "delta", "gamma", "b", "d", "c"}

    # ---------- 4.2 Lotka–Volterra
    jac_ok(LV)
    assert LV.eqs["P"] == (3, 1)
    kO, kP = LV.kind("O"), LV.kind("P")
    assert kO["kind"] == "saddle" and close(kO["eig"], (-3, 1)) and kO["nice"] == [(0, 1), (1, 0)]
    assert kP["kind"] == "center" and close(kP["eig"], (-math.sqrt(3) * 1j, math.sqrt(3) * 1j)) and not kP["hyperbolic"]
    # 守恆量：RK4 與 solve_ivp 兩條軌跡上 ln K 都不變
    s = (1.0, 2.0)
    _, X = rk4(LV, s, 20, 0.002)
    _, Y = ivp(LV, s, 20)
    for Z, tol in ((X, 1e-9), (Y, 1e-9)):
        L = lv_logK(Z[:, 0], Z[:, 1])
        assert np.ptp(L) < tol, np.ptp(L)
    # 週期：事件法 vs 守恆量積分 vs solve_ivp 事件
    T_ev, T_q = lv_period(s, method="event"), lv_period(s, method="quad")
    ev = lambda t, z: z[1] - 1.0                                                  # noqa: E731
    ev.direction = 1
    r = solve_ivp(lambda t, z: LV.fs(*z), (0, 20), s, rtol=1e-12, atol=1e-13, events=ev, method="DOP853")
    te = r.t_events[0]
    te = te[r.y_events[0][:, 0] > 3]
    assert abs(T_ev - T_q) < 1e-5 and abs(np.diff(te).mean() - T_q) < 1e-7 and abs(T_q - 4.296) < 5e-4, (T_ev, T_q)
    xmn, xmx, ymn, ymx = lv_extent(s)
    assert abs(xmx - 7.25) < 5e-3 and abs(ymx - 3.99) < 5e-3, (xmn, xmx, ymn, ymx)
    assert abs(Y[:, 0].max() - xmx) < 1e-3 and abs(Y[:, 0].min() - xmn) < 1e-3 and abs(Y[:, 1].max() - ymx) < 1e-3
    # 小振幅極限 2π/√(αδ) = 3.628；振幅越大週期越長
    assert abs(lv_small_period() - 3.6276) < 1e-4 and abs(lv_period((3.0, 1.01), method="quad") - lv_small_period()) < 1e-3
    Ts = [lv_period(q, method="quad") for q in ((2.7, 1.0), (1.6, 1.0), (1.0, 2.0), LV_BOOK_EXTRA)]
    assert all(np.diff(Ts) > 0), Ts
    # 書：「約 5 年」；參數 (2, 2, 1/3, 1) 週期 5.04 但 x 到 9.64（和圖 4.2 不符）
    alt = lotka_volterra(2, 2, 1 / 3, 1)
    assert abs(lv_period(s, alt, "quad") - 5.04) < 0.01 and abs(lv_extent(s, alt)[1] - 9.64) < 0.01
    # 擾動：ε = 0.05 → P 穩定焦點，軌跡向內螺旋（ln K 單調下降一圈後明顯改變）
    pe = lv_perturbed(0.05)
    jac_ok(pe)
    assert pe.kind("P")["kind"] == "stable focus"
    assert lv_perturbed(-0.05).kind("P")["kind"] == "unstable focus"
    _, Z = rk4(pe, s, 60, 0.005)
    assert np.hypot(*(Z[-1] - pe.eqs["P"])) < np.hypot(*(np.array(s) - pe.eqs["P"])) * 0.5

    # ---------- 4.2 Holling–Tanner（例 4.3）
    for m in (HT25, HT05):
        jac_ok(m)
    assert close(HT25.eqs["E"], (5, 2)) and close(HT05.eqs["E"], (1, 2))
    J_A_book = np.array([[-1, -3 / 4], [0, 1 / 5]])
    J_B_book_i = np.array([[-10 / 21, -5 / 7], [2 / 25, -1 / 5]])
    J_B_book_ii = np.array([[2 / 7, -3 / 7], [2 / 5, -1 / 5]])
    for m, JB in ((HT25, J_B_book_i), (HT05, J_B_book_ii)):
        # 書上錯誤：書寫 A = 內部點、B = (7, 0)，但 J_A 其實是 (7, 0) 的、J_B 是內部點的
        assert np.allclose(m.jac((7, 0)), J_A_book) and np.allclose(m.jac(m.eqs["E"]), JB)
        assert not np.allclose(m.jac(m.eqs["E"]), J_A_book) and not np.allclose(m.jac((7, 0)), JB)
        kB = m.kind("B")
        assert kB["kind"] == "saddle" and close(kB["eig"], (-1, 0.2)) and kB["nice"] == [(1, 0), (5, -8)]
    k25, k05 = HT25.kind("E"), HT05.kind("E")
    assert k25["kind"] == "stable focus" and abs(k25["eig"][0].real + 0.338) < 1e-3 and abs(abs(k25["eig"][0].imag) - 0.195) < 1e-3
    assert k05["kind"] == "unstable focus" and abs(k05["eig"][0].real - 0.043) < 1e-3 and abs(abs(k05["eig"][0].imag) - 0.335) < 1e-3
    assert close(C.eig_charpoly(HT05.jac(HT05.eqs["E"])), k05["eig"], 1e-9)
    # N = 2.5：收斂到 (5, 2)（兩種積分器）
    _, X = rk4(HT25, (7, 0.1), 300, 0.01)
    _, Y = ivp(HT25, (7, 0.1), 300)
    assert np.hypot(*(X[-1] - (5, 2))) < 1e-4 and np.hypot(*(Y[-1] - (5, 2))) < 1e-4
    # 零斜線：解析式上 ẋ = 0、ẏ = 0
    xs = np.linspace(0.2, 6.9, 50)
    nc = ht_nullclines(0.5, xs)
    assert np.allclose(HT05.f(nc["xdot0"].T)[0], 0, atol=1e-12) and np.allclose(HT05.f(nc["ydot0"].T)[1], 0, atol=1e-12)
    # Hopf：內部點的跡在 N_c 變號
    Nc = ht_hopf_N()
    assert ht_trace(Nc - 0.01) > 0 > ht_trace(Nc + 0.01) and 0.5 < Nc < 2.5
    # 極限環：截面法 vs FFT；書「約 19」
    lc = ht_limit_cycle()
    assert abs(lc["T"] - lc["T_fft"]) < 0.05 and abs(lc["T"] - 19.1) < 0.1, (lc["T"], lc["T_fft"])
    for k, v in (("xmin", 0.29), ("xmax", 3.84), ("ymin", 1.04), ("ymax", 3.81)):
        assert abs(lc[k] - v) < 0.01, (k, lc[k])
    # 同一條極限環：從外面 (7, 0.1)、從裡面（不穩定焦點旁 (1.05, 2)）、其他起點；solve_ivp 再做一次
    for x0 in ((1.05, 2.0), (3.0, 0.5), (0.5, 3.5)):
        other = ht_limit_cycle(0.5, x0)
        assert hausdorff(other["cycle"], lc["cycle"]) < 0.01 and abs(other["T"] - lc["T"]) < 0.01, x0
    t, Y = ivp(HT05, (7, 0.1), 600 + 4 * 19.1, n=60001)
    tail = Y[t > 600]
    assert hausdorff(tail, lc["cycle"]) < 0.01
    # Program 04a 的時間圖：t ∈ [0, 200]、起點 (7, 0.1)
    t, X = ht_orbit(0.5)
    assert len(t) == 20001 and X[0, 0] == 7 and abs(t[-1] - 200) < 1e-9

    # ---------- 4.3 宿主–寄生–掠食者
    for m in (HP_BOOK, HP_EXTINCT, HP_NOPARA):
        jac_ok(m)
    hc = hp_cycle()
    for k, v in (("Smin", 3.80), ("Smax", 12.65), ("Imin", 0.16), ("Imax", 4.76)):
        assert abs(hc[k] - v) < 0.01, (k, hc[k])
    assert abs(hc["T"] - hc["T_fft"]) < 0.3, (hc["T"], hc["T_fft"])
    t, Y = ivp(HP_BOOK, (10, 1), 2600, n=52001)
    tail = Y[t > 2000]
    assert abs(tail[:, 0].min() - hc["Smin"]) < 1e-3 and abs(tail[:, 1].max() - hc["Imax"]) < 1e-3
    # 原點：書上參數下也是局部穩定（λ = b − d − P/h_S = −0.65、−(d + α) − Pθ/h_S = −5.1）
    assert close(sorted(np.real(HP_BOOK.kind("O")["eig"])), (-5.1, -0.65)) and HP_BOOK.kind("O")["stable"]
    # 無寄生者的平衡點 S* = 2.29（鞍點）與 14.21
    Sf = hp_parasite_free(HP_BOOK)
    assert len(Sf) == 2 and abs(Sf[0] - 2.287) < 1e-3 and abs(Sf[1] - 14.213) < 1e-3
    # θ = 1：從 (10, 1) 與其他起點都滅絕（RK4 vs solve_ivp）
    te = hp_extinction_time(HP_EXTINCT)
    assert te is not None and 30 < te < 40, te
    for x0 in ((10, 1), (20, 0.5), (5, 5), (15, 3), (2, 0.1)):
        _, X = rk4(HP_EXTINCT, x0, 600, 0.05)
        _, Y = ivp(HP_EXTINCT, x0, 600)
        assert max(abs(X[-1]).max(), abs(Y[-1]).max()) < 1e-6, (x0, X[-1], Y[-1])
    # θ = 10：寄生者消失、宿主停在 S* = 14.21
    _, Y = ivp(HP_NOPARA, (10, 1), 3000)
    assert abs(Y[-1, 0] - hp_parasite_free(HP_NOPARA)[-1]) < 1e-4 and abs(Y[-1, 1]) < 1e-6
    assert hp_extinction_time(HP_BOOK) is None
    # 內部平衡點：三組都是不穩定焦點；θ = 5 有極限環圍著它，θ = 1 從它旁邊出發也螺旋向外、最後滅絕，θ = 10 最後到 (S*, 0)
    E = HP_BOOK.eqs["E"]
    assert HP_BOOK.kind("E")["kind"] == "unstable focus" and hc["Smin"] < E[0] < hc["Smax"] and hc["Imin"] < E[1] < hc["Imax"]
    assert HP_EXTINCT.kind("E")["kind"] == "unstable focus" and HP_NOPARA.kind("E")["kind"] == "unstable focus"
    E1 = HP_EXTINCT.eqs["E"]
    assert hp_extinction_time(HP_EXTINCT, (E1[0] + 0.01, E1[1])) is not None
    _, Y = ivp(HP_NOPARA, (HP_NOPARA.eqs["E"][0] + 0.01, HP_NOPARA.eqs["E"][1]), 4000)
    assert abs(Y[-1, 0] - HP_NOPARA.eqs["S2"][0]) < 1e-4 and abs(Y[-1, 1]) < 1e-6
    assert HP_NOPARA.kind("S2")["kind"] == "stable node" and HP_BOOK.kind("S2")["kind"] == "saddle"

    V = card_values()
    assert V["A"]["outcome"] == "coexist" and V["B"]["outcome"] == "exclusion"
    # 書上錯誤的原文（有 ref\md 時）
    bt = verify_book_text()
    if bt is not None:
        assert all(bt.values()), bt
    print(f"（{time.time() - t_start:.1f} 秒）")
    print("ds_species 全部驗證通過")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
