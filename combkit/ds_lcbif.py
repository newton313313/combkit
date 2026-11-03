# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_lcbif.py 複製；請改 lynch_ds 那份再同步。
"""
ds_lcbif.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 10 章 Local and Global Bifurcations 的數學（別名 D10）
（純 Python＋numpy／scipy，不 import manim；sympy 用在 check() 與焦點量的多項式環；numba 用來加速，沒有 numba 時同一份程式用純 Python 跑，慢約 100 倍，長計算請靠快取）。
式子、頁碼、參數來源與書上的錯誤見 ref\\md\\ch10_formulas.md（相對於 C:\\mypython\\manim\\projects\\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭算好存成陣列，或取 card_values；traj、cycle、family 都不到 1 秒（family 第一次要建快取）。
全章的主線是「位移函數」d(c) = h(c) − c：極限環就是它的零點。

多項式系統（ẋ、ẏ 都是 x, y 的多項式；一支積分器走全章）
    Sys(tx, ty, name)      tx、ty 是 dict {(i, j): 係數}；.f(z)、.fs(x, y)（向量化）、.jac(z)、.trace(z)、.det(z)
    lienard(a, b)          式 (10.4)：ẋ = y − F(x)，ẏ = −g(x)；a = {1: a1, 2: a2, …}，b = {2: b2, …}（g 的一次項固定 1）
    sys1010(C)             式 (10.10)  ẋ = y + 10x(0.1 − y²)、ẏ = −x + C
    ex10(lam)              例 10.10    ẋ = y、ẏ = x + x² − xy + λy
    exer8()                習題 10.8   ẋ = y、ẏ = x + x²
    exer10(lam, eps=0.1)   習題 10.10  ẋ = y、ẏ = x − x³ + ε(λy + x²y)
    ex8(eps)               例 10.8     ẋ = y、ẏ = −x − ε(1 − x²)y
    ex9(eps, a1, a3, a5)   例 10.9     ẋ = −y + ε(a1 x + a3 x³ + a5 x⁵)、ẏ = x
    traj(S, z0, t_end, h=0.002, nmax=2000, big=50.) -> (N,2)  固定步長 RK4，抽樣到 ≤ nmax 點；t_end < 0 反向；爆掉就截斷
    Ray(p, u, n)           截面：過 p、方向 u 的射線，軌跡沿 n 的方向穿過才算一次
    RAY_Y、RAY_X_CW、RAY_X_CCW  三條常用的：正 y 軸（順時針）、正 x 軸（順時針／逆時針）
    ret(S, c, ray, h=0.002, tmax=300., big=50.) -> (c', T)  返回映射；逃走回傳 (nan, nan)
    disp(S, cs, ray, h=0.002) -> d(c) 陣列（nan＝逃走）
    zeros(S, cs, ray, h=0.002) -> [(c, "stable"|"unstable"), …]  d 變號處（brentq）；d 由正到負是穩定
    cycle(S, c, ray, h=0.001, n=720) -> dict(c, T, pts (n,2) 一整圈（等時間抽樣）, box=(xmin,xmax,ymin,ymax))
    resample(pts, n) -> (n,2)  閉曲線依弧長重新取樣

玩具（非書上；L1001）
    toy_rdot(r, L0, L1, L2) = r(L0 + L1 r² + L2 r⁴)；toy_d(cs, L0, L1, L2) -> d(c)（RK4，每次 64 步，向量化，updater 裡可以呼叫）
    toy_cycles(L0, L1, L2) -> [(r, kind), …]  正根（解析）；TOY = [(0,0,−1), (0,.3,−1), (−.01,.3,−1)]
    toy_sys(L0, L1, L2) -> Sys（直角座標，順時針）；stage(t) -> (L0, L1, L2)：t 由 0 到 2 依序打開 L1、L0

焦點量（第二法：數值返回映射；見 check）
    focal(P, Q, R, N) -> (etas, V)  ẋ = y + P、ẏ = −x + Q，P、Q 是 dict {次數: {(i, j): 係數}}（係數在 sympy ring R 裡），書上的規範：V_{2m,2m} = 0、V_{2m,2m+2} + V_{2m+2,2m} = 0。
        etas = [η4, η6, …, η_{2N}]（η2 = −a1 另外處理，這裡 a1 = 0）；V = {k: {(i, j): 係數}}
    lien_PQ(Fc, gc)        Liénard 的 F、g 係數 dict -> (P, Q)
    lemma1() -> dict(eta4, eta6, L1, L2, ok)  引理 10.1（字串）
    V_table() -> dict(V3, V4, V5 …) 字串（書上式子與更正版本；L1002 的卡片用）

Gröbner 基（自己的實作；sympy 是第二法）
    poly(expr_dict)   多項式就是 dict {指數 tuple: Fraction}
    parse(s, names)   "x^2 + y - 1/2*z" 這種字串 -> dict（只有 + − * ^ 與分數）
    lead(p, order)    -> (指數, 係數)；order = "lex"、"grlex"、"grevlex"
    tex_poly(p, names, order="lex") -> LaTeX 字串（項依序數排）；terms_tex(p, names, order) -> list[str] 每項一條（含正負號）
    divide(f, G, order="lex") -> dict(q, r, steps)  書上 p. 255 的演算法：最小的 i、該項最大；steps = [dict(i, term, qterm, after)]
    s_poly(f, g, order="lex")
    buchberger(F, order="lex") -> dict(G（未化簡）, log=[dict(i, j, S, rem)], reduced（reduced Gröbner 基，monic）)
    sort_monomials(mons, order) -> 由大到小
    EX4_F、EX4_I、EX4_II、EX5、CIRCLE_LINE（非書上：x² + y² − 1、x − y）、EX6、EXER3（都是字串，parse 用）

Melnikov（式 (10.7)、定義 10.13）
    M_ex8(r) = π r²(r² − 4)/4；dM_ex8(r) = π r(r² − 2)
    M_ex9(r, a1, a3, a5) = −π r²(a1 + 3a3 r²/4 + 5a5 r⁴/8)；EX9_A = (4, −20/3, 8/5)（非書上：m(r) = (r²−1)(r²−4)）
    M_exer9(r, a1, a2, a3) = −…（習題 10.9，符號見 ch10_formulas.md）
    M_num(f, g, gamma, T, div=None) -> 定義 10.13 的數值積分；f∧g 是 f₁g₂ − f₂g₁
    budget(r, t) -> 例 10.8 的能量率（沿圓）−(1 − x²)y²
    R_in(h)、R_out(h) -> 習題 10.10 的比值 ∮x²y dx / ∮y dx（內環 −1/4 < h < 0、外環 h > 0；M = 0 ⇔ λ = −R）；R_MIN = dict(h, R)
    exer10_table(lams=None, eps=0.1) -> dict(lam, inner, outer, n)  各 λ 的環（快取）

同宿
    C_star() -> dict(C, C2, lam_u, lam_s, sigma, sad, foc, T_slope, …)  式 (10.10) 的同宿值（射擊法＋二分軌跡命運）；快取
    lam0() -> dict(lam, lam2, lam_u, lam_s, sigma, T_slope, …)  例 10.10；快取
    sad1010(C) -> dict(saddle, focus)  (C, (1 ± √(1+40C²))/(20C))；C < 0 時書上的公式給的是焦點（書上錯誤）
    family1010() -> dict(C, curves (m,n,2), T, foc, sad)  C 由 0 到 C* 的環（快取，FrameCurve 用）
    family_ex10() -> dict(lam, curves, T)  λ 由 −0.995 到 λ0（快取）
    exer8_loop(n=400) -> (n,2)  y² = x² + 2x³/3 的同宿環
    fig101_cycles(a1, b3) -> [dict(pts, kind, c), …]  圖 10.1 的環；fig101_sys(a1, b3)
    center_orbits() -> dict(thm1, sym, div)  三種中心的閉軌（list of (N,2)），給 L1002
    prog10f(C, t_end=60.) -> (N,2)  Program 10f 的軌跡（起點 (1,0)）；sad1010 給平衡點
    manifold_arcs(S, z, t_end=14., eps=1e-4) -> dict(Wu=[…], Ws=[…])  鞍點四支（已截到 |z| < 8）
    exer10_cycles(lam, eps=0.1) -> [dict(pts, kind), …]  習題 10.10 的環（左右兩個小環＋外環）
    ex6_sys() -> Sys  式 (10.6)（nullcline 用）

受迫 Duffing（L1007，非書上：第 9 章 Γc 的回收）
    M_duffing(t0, G, k, om) = −4k/3 + G·I(om)·sin(om t0)；I_om(om) = √2 π ω sech(πω/2)；Gamma_c(k, om)；Gamma_c_quad(k, om)（第二法：數值積分）
    gap_k(G, k, om, …) -> (帶號距離的最小值, 弧長)  W^U 第一個弧到 W^S（k = 0.3 重現 ds_poincare.gap）
    tangency_table() -> dict(k, Gc, Gt, ratio, pct)  k = .3, .15, .075, .0375（快取）
    lobes(G, L=6.0) -> dict(Wu, Ws, z)  畫圖用的右支流形（快取）；lobe_frames(Gs, n=800, L=6.0) -> dict(Wu (F,n,2), Ws (F,n,2))  給 FrameCurve(closed=False)
    LOBE_G = (0.20, 0.26, 0.2635, 0.27, 0.30)

card_values(*parts)：V = D10.card_values("toy")["toy"]；part 名 toy、lemma、fig101、center、orders、div、spoly、circle、ex6、ex7、exer3、mel8、mel9、thm6、sys1010、ex10、exer8、exer10、duffing、tangency、hopf
    key 的清單見 ref\\md\\ch10_formulas.md 最後一節。
check()：`python utils/ds_lcbif.py` 印出「ds_lcbif 全部驗證通過」（快取都在的時候少於 40 秒；第一次要編譯 numba、建快取，約多 3 分鐘）。
"""
import math
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

if __name__ == "__main__":              # numba 的快取記著模組名（utils.ds_lcbif、combkit.ds_lcbif），直接執行時也要找得到
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from numba import njit
    HAVE_NUMBA = True
except Exception:  # noqa: BLE001
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

CACHE = Path(__file__).resolve().parent / "cache"
TAU = 2.0 * math.pi
K0, OM0 = 0.3, 1.25
_MEMO = {}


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


# ---------------------------------------------------------------- 多項式系統的 numba 積分器
@njit(cache=True)
def _sum(t, px, py):
    s = 0.0
    for k in range(t.shape[0]):
        s += t[k, 2] * px[int(t[k, 0])] * py[int(t[k, 1])]
    return s


@njit(cache=True)
def _f(tx, ty, x, y, px, py):
    px[0] = 1.0
    py[0] = 1.0
    for i in range(1, px.shape[0]):
        px[i] = px[i - 1] * x
        py[i] = py[i - 1] * y
    return _sum(tx, px, py), _sum(ty, px, py)


@njit(cache=True)
def _step(tx, ty, x, y, h, px, py):
    a1, b1 = _f(tx, ty, x, y, px, py)
    a2, b2 = _f(tx, ty, x + 0.5 * h * a1, y + 0.5 * h * b1, px, py)
    a3, b3 = _f(tx, ty, x + 0.5 * h * a2, y + 0.5 * h * b2, px, py)
    a4, b4 = _f(tx, ty, x + h * a3, y + h * b3, px, py)
    return x + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), y + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)


@njit(cache=True)
def _cross(tx, ty, x, y, p0, p1, u0, u1, n0, n1, h, tmax, big, deg):
    """從 (x, y) 積分到第一次由負到正穿過「過 p、法向 n」的線且在 u 那一側；回傳 (沿 u 的座標, 時間)。第一步不算。"""
    px, py = np.empty(deg + 1), np.empty(deg + 1)
    d0 = (x - p0) * n0 + (y - p1) * n1
    T = 0.0
    for i in range(int(tmax / abs(h))):
        xn, yn = _step(tx, ty, x, y, h, px, py)
        if not (abs(xn) + abs(yn) < big):
            return np.nan, np.nan
        d1 = (xn - p0) * n0 + (yn - p1) * n1
        if i > 0 and d0 < 0.0 <= d1:
            a, b, fa, fb = 0.0, h, d0, d1
            for _ in range(40):
                if fb == fa:
                    break
                m = b - fb * (b - a) / (fb - fa)
                xm, ym = _step(tx, ty, x, y, m, px, py)
                fm = (xm - p0) * n0 + (ym - p1) * n1
                a, fa, b, fb = b, fb, m, fm
                if abs(fm) < 1e-14:
                    break
            xm, ym = _step(tx, ty, x, y, b, px, py)
            s = (xm - p0) * u0 + (ym - p1) * u1
            if s > 0.0:
                return s, T + b
        x, y, d0 = xn, yn, d1
        T += h
    return np.nan, np.nan


@njit(cache=True)
def _traj(tx, ty, x, y, h, n, every, big, deg):
    px, py = np.empty(deg + 1), np.empty(deg + 1)
    m = n // every + 1
    out = np.empty((m, 2))
    out[0, 0], out[0, 1] = x, y
    k = 1
    for i in range(1, n + 1):
        x, y = _step(tx, ty, x, y, h, px, py)
        if not (abs(x) + abs(y) < big):
            return out[:k]
        if i % every == 0:
            out[k, 0], out[k, 1] = x, y
            k += 1
    return out[:k]


@njit(cache=True)
def _fate(tx, ty, x, y, h, n, big, deg):
    """走 n 步，回傳走完時的 |x|+|y| 是否 < big（1＝還在，0＝逃走）。"""
    px, py = np.empty(deg + 1), np.empty(deg + 1)
    for _ in range(n):
        x, y = _step(tx, ty, x, y, h, px, py)
        if not (abs(x) + abs(y) < big):
            return 0
    return 1


def _terms(d):
    return np.array([[i, j, c] for (i, j), c in d.items()], float).reshape(-1, 3)


class Sys:
    """多項式向量場。"""

    def __init__(self, tx, ty, name=""):
        self.px, self.py, self.name = dict(tx), dict(ty), name
        self.tx, self.ty = _terms(tx), _terms(ty)
        self.deg = int(max(self.tx[:, :2].max(), self.ty[:, :2].max()))

    def fs(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        return sum(c * x ** i * y ** j for (i, j), c in self.px.items()), sum(c * x ** i * y ** j for (i, j), c in self.py.items())

    def f(self, p):
        return np.array(self.fs(p[0], p[1]), float)

    def jac(self, z, h=1e-6):
        e = np.eye(2) * h
        z = np.asarray(z, float)
        return np.array([(self.f(z + e[i]) - self.f(z - e[i])) / (2 * h) for i in range(2)]).T

    def trace(self, z):
        return float(np.trace(self.jac(z)))

    def det(self, z):
        return float(np.linalg.det(self.jac(z)))


def lienard(a, b=None):
    tx, ty = {(0, 1): 1.0}, {(1, 0): -1.0}
    for i, c in a.items():
        tx[(i, 0)] = tx.get((i, 0), 0.0) - float(c)
    for i, c in (b or {}).items():
        ty[(i, 0)] = ty.get((i, 0), 0.0) - float(c)
    return Sys(tx, ty, "lienard")


def sys1010(C):
    return Sys({(0, 1): 1.0, (1, 0): 1.0, (1, 2): -10.0}, {(1, 0): -1.0, (0, 0): float(C)}, "10.10")


def ex10(lam):
    return Sys({(0, 1): 1.0}, {(1, 0): 1.0, (2, 0): 1.0, (1, 1): -1.0, (0, 1): float(lam)}, "ex10")


def exer8():
    return Sys({(0, 1): 1.0}, {(1, 0): 1.0, (2, 0): 1.0}, "exer8")


def exer10(lam, eps=0.1):
    return Sys({(0, 1): 1.0}, {(1, 0): 1.0, (3, 0): -1.0, (0, 1): eps * lam, (2, 1): eps}, "exer10")


def ex8(eps):
    return Sys({(0, 1): 1.0}, {(1, 0): -1.0, (0, 1): -float(eps), (2, 1): float(eps)}, "ex8")


def ex9(eps, a1, a3, a5):
    return Sys({(0, 1): -1.0, (1, 0): eps * a1, (3, 0): eps * a3, (5, 0): eps * a5}, {(1, 0): 1.0}, "ex9")


class Ray:
    """截面：過 p、方向 u 的射線；軌跡要沿 n 的方向穿過。n 只決定方向，不必和 u 垂直以外的條件。"""

    def __init__(self, p, u, n):
        self.p, self.u, self.n = tuple(map(float, p)), tuple(map(float, u)), tuple(map(float, n))

    def point(self, c):
        return np.array([self.p[0] + c * self.u[0], self.p[1] + c * self.u[1]])

    def rev(self):
        return Ray(self.p, self.u, (-self.n[0], -self.n[1]))


RAY_Y = Ray((0, 0), (0, 1), (1, 0))          # 正 y 軸，順時針的軌跡由左往右穿過
RAY_X_CW = Ray((0, 0), (1, 0), (0, -1))      # 正 x 軸，順時針
RAY_X_CCW = Ray((0, 0), (1, 0), (0, 1))      # 正 x 軸，逆時針


def _go(S, z0, ray, h=0.002, tmax=300.0, big=50.0):
    return _cross(S.tx, S.ty, float(z0[0]), float(z0[1]), *ray.p, *ray.u, *ray.n, float(h), float(tmax), float(big), S.deg)


def ret(S, c, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0):
    return _go(S, ray.point(float(c)), ray, h, tmax, big)


def disp(S, cs, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0):
    return np.array([ret(S, c, ray, h, tmax, big)[0] - c for c in cs])


def zeros(S, cs, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0):
    cs = np.asarray(cs, float)
    v = disp(S, cs, ray, h, tmax, big)
    out = []
    for i in range(len(cs) - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i] * v[i + 1] < 0:
            c = brentq(lambda c_: ret(S, c_, ray, h, tmax, big)[0] - c_, cs[i], cs[i + 1], xtol=1e-9)
            out.append((float(c), "stable" if v[i] > 0 else "unstable"))
    return out


def traj(S, z0, t_end, h=0.002, nmax=2000, big=50.0):
    n = int(abs(t_end) / h)
    every = max(1, n // (nmax - 1))
    return _traj(S.tx, S.ty, float(z0[0]), float(z0[1]), float(math.copysign(h, t_end)), n, every, float(big), S.deg)


def cycle(S, c, ray=RAY_Y, h=0.001, n=720):
    _, T = ret(S, c, ray, h)
    z0 = ray.point(c)
    m = max(int(round(T / h)), 1)
    every = max(1, m // (n - 1))
    X = _traj(S.tx, S.ty, float(z0[0]), float(z0[1]), float(T / m), m, every, 1e6, S.deg)
    return dict(c=float(c), T=float(T), pts=X, box=(float(X[:, 0].min()), float(X[:, 0].max()), float(X[:, 1].min()), float(X[:, 1].max())))


def stable_cycle(S, ray, c0=0.05, h=0.001, tmax=200.0, nmax=20000, tol=1e-11):
    """穩定環：從環內的 c0 一直迭代返回映射到收斂（同宿環附近收縮極強，brentq 的格子會漏掉）。回傳 c。"""
    c = float(c0)
    for _ in range(nmax):
        c1 = ret(S, c, ray, h, tmax)[0]
        if not np.isfinite(c1):
            raise ValueError("逃走了")
        if abs(c1 - c) < tol:
            return c1
        c = c1
    return c


def resample(pts, n=256):
    """閉曲線依弧長取 n 點（首尾不重複）；pts 的第一點當 s = 0。"""
    P = np.asarray(pts, float)
    if np.hypot(*(P[0] - P[-1])) > 1e-12:
        P = np.vstack([P, P[:1]])
    s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.column_stack([np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])])


# ---------------------------------------------------------------- 玩具：一個一個孵出來（非書上）
TOY = [(0.0, 0.0, -1.0), (0.0, 0.3, -1.0), (-0.01, 0.3, -1.0)]


def toy_rdot(r, L0, L1, L2):
    return r * (L0 + L1 * r * r + L2 * r ** 4)


def toy_d(cs, L0, L1, L2, n=64):
    r = np.array(cs, float)
    h = TAU / n
    for _ in range(n):
        k1 = toy_rdot(r, L0, L1, L2)
        k2 = toy_rdot(r + 0.5 * h * k1, L0, L1, L2)
        k3 = toy_rdot(r + 0.5 * h * k2, L0, L1, L2)
        k4 = toy_rdot(r + h * k3, L0, L1, L2)
        r = r + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return r - np.asarray(cs, float)


def toy_cycles(L0, L1, L2):
    s = np.roots([L2, L1, L0])
    out = []
    for v in sorted(x.real for x in s if abs(x.imag) < 1e-12 and x.real > 1e-12):
        r = math.sqrt(v)
        out.append((r, "stable" if 2 * L1 * r * r + 4 * L2 * r ** 4 < 0 else "unstable"))
    return out


def toy_sys(L0, L1, L2):
    return Sys({(0, 1): 1.0, (1, 0): L0, (3, 0): L1, (1, 2): L1, (5, 0): L2, (3, 2): 2 * L2, (1, 4): L2},
               {(1, 0): -1.0, (0, 1): L0, (2, 1): L1, (0, 3): L1, (4, 1): L2, (2, 3): 2 * L2, (0, 5): L2}, "toy")


def stage(t):
    if t <= 1:
        return (0.0, TOY[1][1] * t, -1.0)
    return (TOY[2][0] * (t - 1), TOY[1][1], -1.0)


# ---------------------------------------------------------------- 焦點量（Lyapunov 函數，書上的規範）
def _dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def _ave(i, j):
    if i % 2 or j % 2:
        return Fraction(0)
    return Fraction(_dfact(i - 1) * _dfact(j - 1), _dfact(i + j))


def _inv(k):
    """D = y∂x − x∂y 在 k 次齊次式上的（左）反矩陣；k 偶數時加上書上的規範列。基底 x^{k−j} y^j。"""
    def build():
        import sympy as sp
        n = k + 1
        A = sp.zeros(n, n)
        for j in range(n):
            i = k - j
            if i > 0:
                A[j + 1, j] += i
            if j > 0:
                A[j - 1, j] -= j
        if k % 2 == 0:
            row = [sp.Integer(0)] * n
            m = k // 4
            row[2 * m] = sp.Integer(1)                  # k = 4m：V_{2m,2m} = 0
            if k % 4:
                row[2 * m + 2] = sp.Integer(1)          # k = 4m+2：V_{2m+2,2m} + V_{2m,2m+2} = 0
            Aug = sp.Matrix(A.tolist() + [row])
            M = (Aug.T * Aug).inv() * Aug.T
        else:
            M = A.inv()
        return [[Fraction(int(M[a, b].p), int(M[a, b].q)) for b in range(M.shape[1])] for a in range(M.shape[0])]
    return _memo(("inv", k), build)


def focal(P, Q, R, N):
    from sympy import QQ
    q = lambda fr: QQ(fr.numerator, fr.denominator)       # noqa: E731
    V = {2: {(2, 0): R(1) * q(Fraction(1, 2)), (0, 2): R(1) * q(Fraction(1, 2))}}
    etas = []
    for k in range(3, 2 * N + 1):
        W = {}
        for m, Vm in V.items():
            d = k - m + 1
            if d < 2:
                continue
            for (i, j), c in Vm.items():
                if i > 0:
                    for (a, b), f in P.get(d, {}).items():
                        key = (i - 1 + a, j + b)
                        W[key] = W.get(key, R(0)) + c * i * f
                if j > 0:
                    for (a, b), f in Q.get(d, {}).items():
                        key = (i + a, j - 1 + b)
                        W[key] = W.get(key, R(0)) + c * j * f
        if k % 2 == 0:
            eta = R(0)
            for (i, j), c in W.items():
                eta += c * q(_ave(i, j))
            etas.append(eta)
            for t in range(k // 2 + 1):
                key = (k - 2 * t, 2 * t)
                W[key] = W.get(key, R(0)) - eta * math.comb(k // 2, t)
        vec = [-W.get((k - j, j), R(0)) for j in range(k + 1)]
        if k % 2 == 0:
            vec.append(R(0))
        M = _inv(k)
        sol = {}
        for a in range(k + 1):
            s = R(0)
            for b, mab in enumerate(M[a]):
                if mab != 0 and vec[b] != 0:
                    s += vec[b] * q(mab)
            if s != 0:
                sol[(k - a, a)] = s
        V[k] = sol
    return etas, V


def lien_PQ(Fc, gc):
    return ({d: {(d, 0): -c} for d, c in Fc.items()}, {d: {(d, 0): -c} for d, c in gc.items()})


def lemma1():
    from sympy import QQ, ring
    R, a2, a3, a4, a5, b2, b3, b4, b5 = ring("a2,a3,a4,a5,b2,b3,b4,b5", QQ)
    P, Q = lien_PQ({2: a2, 3: a3, 4: a4, 5: a5}, {2: b2, 3: b3, 4: b4, 5: b5})
    e1, _ = focal(P, Q, R, 2)
    P, Q = lien_PQ({2: a2, 3: QQ(2, 3) * a2 * b2, 4: a4, 5: a5}, {2: b2, 3: b3, 4: b4, 5: b5})
    e2, _ = focal(P, Q, R, 3)
    L1 = 2 * a2 * b2 - 3 * a3
    L2 = 6 * a2 * b4 - 10 * a2 * b2 * b3 + 20 * a4 * b2 - 15 * a5
    return dict(eta4=str(e1[0]), eta6=str(e2[1]), L1=str(L1), L2=str(L2), ok=bool(e1[0] * 8 == L1 and e2[0] == 0 and e2[1] * 48 == L2))


# ---------------------------------------------------------------- Gröbner 基（自己的實作）
ORDERS = ("lex", "grlex", "grevlex")


def _key(e, order):
    if order == "lex":
        return tuple(e)
    if order == "grlex":
        return (sum(e), tuple(e))
    if order == "grevlex":
        return (sum(e), tuple(-v for v in reversed(e)))
    raise ValueError(order)


def sort_monomials(mons, order="lex"):
    return sorted(mons, key=lambda e: _key(e, order), reverse=True)


_TOK = re.compile(r"\s*([+-]?)\s*(\d+(?:/\d+)?)?\s*\*?\s*((?:[a-zA-Z]\w*(?:\^\d+)?\s*\*?\s*)*)")


def parse(s, names):
    """把 "x^2 + y - 1/2*z" 變成 {指數: Fraction}；names 是變數順序。"""
    out = {}
    s = s.strip()
    pos = 0
    while pos < len(s):
        m = _TOK.match(s, pos)
        if m is None or m.end() == pos:
            raise ValueError(s[pos:])
        pos = m.end()
        c = Fraction(m.group(2)) if m.group(2) else Fraction(1)
        if m.group(1) == "-":
            c = -c
        e = [0] * len(names)
        for f in re.findall(r"([a-zA-Z]\w*)(?:\^(\d+))?", m.group(3)):
            e[names.index(f[0])] += int(f[1] or 1)
        e = tuple(e)
        out[e] = out.get(e, Fraction(0)) + c
    return {k: v for k, v in out.items() if v != 0}


def lead(p, order="lex"):
    e = max(p, key=lambda x: _key(x, order))
    return e, p[e]


def _sub(p, q, c, e):
    """p − c·x^e·q"""
    out = dict(p)
    for k, v in q.items():
        n = tuple(a + b for a, b in zip(k, e))
        out[n] = out.get(n, Fraction(0)) - c * v
        if out[n] == 0:
            del out[n]
    return out


def _divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def divide(f, G, order="lex"):
    """書上 p. 255：最小的 i 使 LT(p_i) 整除 p 的某一項；該項取最大的；一直到沒有項可以除。"""
    p = dict(f)
    q = [{} for _ in G]
    L = [lead(g, order) for g in G]
    steps = []
    while True:
        for i, (e, c) in enumerate(L):
            cand = [m for m in p if _divides(e, m)]
            if cand:
                m = max(cand, key=lambda x: _key(x, order))
                qe = tuple(a - b for a, b in zip(m, e))
                qc = p[m] / c
                q[i][qe] = q[i].get(qe, Fraction(0)) + qc
                before = dict(p)
                p = _sub(p, G[i], qc, qe)
                steps.append(dict(i=i, term=(m, before[m]), qterm=(qe, qc), after=dict(p)))
                break
        else:
            break
    return dict(q=q, r=p, steps=steps)


def s_poly(f, g, order="lex"):
    (ef, cf), (eg, cg) = lead(f, order), lead(g, order)
    m = tuple(max(a, b) for a, b in zip(ef, eg))
    a = _sub({}, f, Fraction(-1) / cf, tuple(x - y for x, y in zip(m, ef)))
    return _sub(a, g, Fraction(1) / cg, tuple(x - y for x, y in zip(m, eg)))


def _normal(f, G, order):
    """標準的 normal form：一項一項由大到小處理。"""
    p, r = dict(f), {}
    L = [lead(g, order) for g in G]
    while p:
        e, c = lead(p, order)
        for i, (eg, cg) in enumerate(L):
            if _divides(eg, e):
                p = _sub(p, G[i], c / cg, tuple(a - b for a, b in zip(e, eg)))
                break
        else:
            r[e] = c
            del p[e]
    return r


def buchberger(F, order="lex"):
    G = [dict(f) for f in F]
    pairs = [(i, j) for j in range(len(G)) for i in range(j)]
    log = []
    while pairs:
        pairs.sort(key=lambda ij: _key(tuple(max(a, b) for a, b in zip(lead(G[ij[0]], order)[0], lead(G[ij[1]], order)[0])), order))
        i, j = pairs.pop(0)
        (ei, _), (ej, _) = lead(G[i], order), lead(G[j], order)
        if all(min(a, b) == 0 for a, b in zip(ei, ej)):      # 首項互質：S 一定化為 0
            log.append(dict(i=i, j=j, S=None, rem={}))
            continue
        S = s_poly(G[i], G[j], order)
        rem = _normal(S, G, order)
        log.append(dict(i=i, j=j, S=S, rem=rem))
        if rem:
            pairs += [(k, len(G)) for k in range(len(G))]
            G.append(rem)
    # reduced：先去掉首項被別人整除的，再把每一條對其他條化簡，monic
    M = []
    Ls = [lead(g, order)[0] for g in G]
    for i, g in enumerate(G):
        if any(j != i and _divides(Ls[j], Ls[i]) and (Ls[j] != Ls[i] or j < i) for j in range(len(G))):
            continue
        M.append(g)
    red = []
    for i, g in enumerate(M):
        others = [h for j, h in enumerate(M) if j != i]
        r = _normal(g, others, order)
        c = lead(r, order)[1]
        red.append({k: v / c for k, v in r.items()})
    red.sort(key=lambda g: _key(lead(g, order)[0], order), reverse=True)
    return dict(G=G, log=log, reduced=red)


def _mono_tex(e, names):
    out = ""
    for v, n in zip(e, names):
        sym = {"a1": "a_1", "a2": "a_2", "a3": "a_3", "a4": "a_4", "b2": "b_2", "b3": "b_3"}.get(n, n)
        if v == 1:
            out += sym
        elif v > 1:
            out += f"{sym}^{{{v}}}" if v > 9 else f"{sym}^{v}"
    return out


def terms_tex(p, names, order="lex"):
    out = []
    for k, e in enumerate(sort_monomials(list(p), order)):
        c = p[e]
        m = _mono_tex(e, names)
        a = abs(c)
        if a.denominator == 1:
            s = "" if a == 1 and m else str(a.numerator)
        else:
            s = f"\\tfrac{{{a.numerator}}}{{{a.denominator}}}"
        sign = "-" if c < 0 else ("+" if k else "")
        out.append(f"{sign}{s}{m}")
    return out


def tex_poly(p, names, order="lex"):
    return " ".join(terms_tex(p, names, order)) if p else "0"


XYZ = ("x", "y", "z")
XY = ("x", "y")
EX4_F = "x^4 + y^4 + z^4"
EX4_I = ["x^2 + y", "y*z^2 - 1", "y - z^2"]
EX4_II = ["y - z^2", "y*z^2 - 1", "x^2 + y"]
EX5 = ["x - 13*y^2 - 12*z^3", "x^2 - x*y + 92*z"]
CIRCLE_LINE = ["x^2 + y^2 - 1", "x - y"]
EX6 = ["x + y^2 - x^3", "4*x^3 - 12*x*y^2 + x^4 + 2*x^2*y^2 + y^4"]
EXER3 = ["y^2 - x^3 + x", "y^3 - x^2"]
EX7_NAMES = ("a1", "a2", "a3", "a4", "b2", "b3")
EX2_MONS = dict(alpha=(3, 3, 1), beta=(2, 4, 2), gamma=(1, 6, 1))


def _ex7_L():
    """書 p. 258 的五個 Lyapunov 量（字串，parse 用；L(3)、L(4) 用展開式）。"""
    return ["-a1", "2*a2*b2 - 3*a3", "10*b2*a4 - 5*a2*b2*b3",
            "-460*b2^3*a4 + 495*a2*b2*b3^2 - 7600*a2^2*b2*a4 + 3800*a2^3*b2*b3 + 230*a2*b2^3*b3 - 990*b2*b3*a4",
            "-14546*b2^5*a4 - 105639*a2^3*b2*b3^2 - 96664*a2^3*b2^3*b3 + 193328*a2^2*b2^3*a4 + 891034*a2^4*b2*a4 - 445517*a2^5*b2*b3 - 211632*a2*b2*a4^2 + 317094*a2^2*b2*b3*a4 + 44190*b2^3*b3*a4 - 22095*a2*b2^3*b3^2 + 7273*a2*b2^5*b3 - 5319*a2*b2*b3^3 + 10638*b2*b3^2*a4"]


# ---------------------------------------------------------------- Melnikov
EX9_A = (4.0, -20.0 / 3, 8.0 / 5)      # 非書上：m(r) = (r² − 1)(r² − 4)


def M_ex8(r):
    r = np.asarray(r, float)
    return np.pi / 4 * r ** 2 * (r ** 2 - 4)


def dM_ex8(r):
    r = np.asarray(r, float)
    return np.pi * r * (r ** 2 - 2)


def M_ex9(r, a1, a3, a5):
    r = np.asarray(r, float)
    return -np.pi * r ** 2 * (a1 + 0.75 * a3 * r ** 2 + 0.625 * a5 * r ** 4)


def M_exer9(r, a1, a2, a3):
    """習題 10.9：ẋ = y − ε(a1 x + a2 x² + a3 x³)、ẏ = −x。f = (y, −x)，g = (−F, 0)，f∧g = −x·F；γ = (r cos t, −r sin t)。a2 那一項積分為 0。"""
    r = np.asarray(r, float)
    return -np.pi * r ** 2 * (a1 + 0.75 * a3 * r ** 2) + 0 * a2


def M_num(f, g, gamma, T, div=None, limit=400):
    """定義 10.13：∫₀^T exp(−∫₀^t ∇·f ds) f∧g dt。f、g、gamma 是函式；div 給 ∇·f(γ(s))（None＝0）。"""
    if div is None:
        w = lambda t: 1.0                                  # noqa: E731
    else:
        w = lambda t: math.exp(-quad(lambda s: div(gamma(s)), 0, t, limit=limit)[0])      # noqa: E731

    def integrand(t):
        p = gamma(t)
        F, G = f(p), g(p)
        return w(t) * (F[0] * G[1] - F[1] * G[0])
    return quad(integrand, 0, T, limit=limit, epsabs=1e-10, epsrel=1e-10)[0]


def budget(r, t):
    x, y = r * np.cos(t), -r * np.sin(t)
    return -(1 - x * x) * y * y


def _ratio(h, a, b):
    Y = lambda x: math.sqrt(max(2 * h + x * x - x ** 4 / 2, 0.0))       # noqa: E731
    return quad(lambda x: x * x * Y(x), a, b, limit=400)[0] / quad(Y, a, b, limit=400)[0]


def R_in(h):
    r = math.sqrt(1 + 4 * h)
    return _ratio(h, math.sqrt(1 - r), math.sqrt(1 + r))


def R_out(h):
    return _ratio(h, 0.0, math.sqrt(1 + math.sqrt(1 + 4 * h)))


def R_min():
    def build():
        m = minimize_scalar(R_out, bounds=(1e-5, 1.0), method="bounded", options=dict(xatol=1e-7))
        return dict(h=float(m.x), R=float(m.fun))
    return _memo("Rmin", build)


def H_duff(x, y):
    return 0.5 * y * y - 0.5 * x * x + 0.25 * x ** 4


def exer10_table(lams=(-1.0, -0.98, -0.95, -0.9, -0.85, -0.82, -0.8, -0.79, -0.78, -0.77, -0.76, -0.75, -0.74, -0.7, -0.6, -0.5), eps=0.1):
    def build():
        ray_in = Ray((1, 0), (1, 0), (0, -1))
        rows = []
        for lam in lams:
            S = exer10(lam, eps)
            ins = zeros(S, np.arange(0.01, 0.42, 0.01), ray_in, tmax=800.0)
            out = zeros(S, np.arange(0.05, 1.8, 0.025), RAY_Y, tmax=800.0)
            rows.append((lam, len(ins), len(out),
                         ins[0][0] if ins else np.nan, 1.0 if (ins and ins[0][1] == "stable") else 0.0,
                         out[0][0] if out else np.nan, out[1][0] if len(out) > 1 else np.nan))
        return dict(rows=np.array(rows, float))
    return _cached(f"exer10_{int(eps * 100)}_{len(lams)}", 1, build)["rows"]


# ---------------------------------------------------------------- 同宿
def sad1010(C):
    r = math.sqrt(1 + 40 * C * C)
    return dict(saddle=np.array([C, (1 + r) / (20 * C)]), focus=np.array([C, (1 - r) / (20 * C)]), book=np.array([C, 1 / (20 * C) + math.sqrt((1 / (20 * C)) ** 2 + 0.1)]))


def _branch(S, z, ray, sign, h):
    """鞍點的不穩定（sign = 1，正向）或穩定（sign = −1，反向）流形第一次打到 ray 的位置；兩支都試，有打到的那支。"""
    w, v = np.linalg.eig(S.jac(z))
    i = int(np.argmax(w.real)) if sign > 0 else int(np.argmin(w.real))
    vv = v[:, i].real
    r = ray if sign > 0 else ray.rev()
    out = [_go(S, z + t * 1e-6 * vv, r, sign * h, 80.0, 30.0)[0] for t in (1, -1)]
    good = [o for o in out if np.isfinite(o)]
    return good[0] if good else float("nan")


def _gap_C(C, h):
    d = sad1010(C)
    S = sys1010(C)
    ray = Ray(d["focus"], (0, -1), (-1, 0))
    return _branch(S, d["saddle"], ray, 1, h) - _branch(S, d["saddle"], ray, -1, h)


def _gap_lam(lam, h):
    S = ex10(lam)
    ray = Ray((-1, 0), (-1, 0), (0, 1))
    return _branch(S, np.zeros(2), ray, 1, h) - _branch(S, np.zeros(2), ray, -1, h)


def _period_slope(cycle_of, star, sign=-1):
    """T 對 −ln|param − star| 的斜率（C* − C = 1e−4…1e−6）。"""
    x, T = [], []
    for dlt in (1e-4, 1e-5, 1e-6):
        T.append(cycle_of(star + sign * dlt))
        x.append(-math.log(dlt))
    return float(np.polyfit(x, T, 1)[0])


def C_star():
    def build():
        C1 = brentq(lambda c: _gap_C(c, 0.0005), 0.178, 0.19, xtol=1e-9)
        C2 = brentq(lambda c: _gap_C(c, 0.00025), C1 - 1e-4, C1 + 1e-4, xtol=1e-9)

        def bounded(c):        # 第二法：從焦點旁邊出發，走夠久還在不在
            f = sad1010(c)["focus"]
            S = sys1010(c)
            return _fate(S.tx, S.ty, f[0] + 1e-3, f[1], 0.001, 400000, 6.0, S.deg)
        lo, hi = 0.170, 0.190
        while hi - lo > 2e-6:
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if bounded(m) else (lo, m)
        z = sad1010(C2)["saddle"]
        w = np.sort(np.linalg.eigvals(sys1010(C2).jac(z)).real)

        def T_of(c):
            d = sad1010(c)
            S = sys1010(c)
            ray = Ray(d["focus"], (0, -1), (-1, 0))
            return ret(S, stable_cycle(S, ray, 0.1, 0.0005, 120.0), ray, 0.0005, 120.0)[1]
        return dict(C=C1, C2=C2, C_fate=0.5 * (lo + hi), lam_u=w[1], lam_s=w[0], sigma=w[0] + w[1], T_slope=_period_slope(T_of, C2), T_C0=cycle_C0()["T"])
    d = _cached("Cstar", 1, build)
    return {k: float(v) for k, v in d.items()}


def cycle_C0():
    S = sys1010(0.0)
    c = [q for q in zeros(S, np.arange(0.1, 1.2, 0.05), RAY_X_CW) if q[1] == "stable"][0][0]
    return cycle(S, c, RAY_X_CW)


def lam0():
    def build():
        L1 = brentq(lambda l: _gap_lam(l, 0.0005), -0.9, -0.82, xtol=1e-9)
        L2 = brentq(lambda l: _gap_lam(l, 0.00025), L1 - 1e-4, L1 + 1e-4, xtol=1e-9)

        def bounded(lam):
            S = ex10(lam)
            return _fate(S.tx, S.ty, -1.001, 0.0, 0.002, 200000, 8.0, S.deg)
        lo, hi = -0.95, -0.80
        while hi - lo > 2e-6:
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if bounded(m) else (lo, m)
        w = np.sort(np.linalg.eigvals(ex10(L2).jac(np.zeros(2))).real)
        ray = Ray((-1, 0), (-1, 0), (0, 1))

        def T_of(lam):
            S = ex10(lam)
            return ret(S, stable_cycle(S, ray, 0.1, 0.0005, 150.0), ray, 0.0005, 150.0)[1]
        return dict(lam=L1, lam2=L2, lam_fate=0.5 * (lo + hi), lam_u=w[1], lam_s=w[0], sigma=w[0] + w[1], T_slope=_period_slope(T_of, L2))
    d = _cached("lam0", 1, build)
    return {k: float(v) for k, v in d.items()}


def family1010(m=31, n=256):
    """C 由 0 到 C*：穩定環一條一條（最後一條貼著鞍點）。"""
    def build():
        Cs = C_star()["C2"] * np.r_[np.linspace(0, 0.96, m - 3), 0.985, 0.995, 0.9995]
        curves, T, foc, sad = [], [], [], []
        for C in Cs:
            if C == 0:
                c = cycle_C0()
                curves.append(resample(c["pts"], n))
                T.append(c["T"])
                foc.append((0.0, 0.0))
                sad.append((np.nan, np.nan))
                continue
            d = sad1010(float(C))
            S = sys1010(float(C))
            ray = Ray(d["focus"], (0, -1), (-1, 0))
            c = cycle(S, stable_cycle(S, ray, 0.1, 0.001, 120.0), ray)
            curves.append(resample(c["pts"], n))
            T.append(c["T"])
            foc.append(tuple(d["focus"]))
            sad.append(tuple(d["saddle"]))
        return dict(C=Cs, curves=np.array(curves), T=np.array(T), foc=np.array(foc), sad=np.array(sad))
    return _cached("family1010", 1, build)


def family_ex10(m=31, n=256):
    """λ 由 −0.995 到 λ0：穩定環由焦點長大到撞上鞍點。"""
    def build():
        L0 = lam0()["lam2"]
        d = L0 + 1.0
        lams = np.r_[-1 + d * np.linspace(0.04, 0.96, m - 3), L0 - 0.002, L0 - 0.0005, L0 - 0.00005]
        ray = Ray((-1, 0), (-1, 0), (0, 1))
        curves, T = [], []
        for lam in lams:
            S = ex10(float(lam))
            c = cycle(S, stable_cycle(S, ray, 0.02 + 0.3 * (lam + 1.0), 0.001, 200.0), ray)
            curves.append(resample(c["pts"], n))
            T.append(c["T"])
        return dict(lam=lams, curves=np.array(curves), T=np.array(T))
    return _cached("family_ex10", 1, build)


def exer8_loop(n=400):
    x = -1.5 * np.cos(np.linspace(0, np.pi, n // 2)) ** 2
    y = np.sqrt(np.maximum(x * x + 2 / 3 * x ** 3, 0))
    return np.vstack([np.column_stack([x, y]), np.column_stack([x[::-1], -y[::-1]])])


# ---------------------------------------------------------------- 受迫 Duffing 的 Melnikov
def I_om(om=OM0):
    return 2 ** 0.5 * math.pi * om / math.cosh(math.pi * om / 2)


def Gamma_c(k=K0, om=OM0):
    return 4 * k / 3 / I_om(om)


def M_duffing(t0, G, k=K0, om=OM0):
    return -4 * k / 3 + G * I_om(om) * np.sin(om * np.asarray(t0, float))


def Gamma_c_quad(k=K0, om=OM0):
    """第二法：直接積分 ∫y₀²dt、∫y₀ sin ωt dt。"""
    y0 = lambda t: -(2 ** 0.5) / math.cosh(t) * math.tanh(t)       # noqa: E731
    I1 = quad(lambda t: y0(t) ** 2, -30, 30, limit=400)[0]
    I2 = quad(lambda t: y0(t) * math.sin(om * t), -30, 30, limit=800)[0]
    return k * I1 / abs(I2)


def _dp():
    if __package__:
        from importlib import import_module
        return import_module(__package__ + ".ds_poincare")
    from utils import ds_poincare as DP
    return DP


def gap_k(G, k=K0, om=OM0, dmax=0.002, nsub=200, s_win=(0.3, 2.2), L_s=7.0):
    DP = _dp()
    S = DP.saddle(G, k=k, om=om)
    Wu = DP.manifold(S["z"], S["v_u"], G, 1, s_win[1] + 0.5, S["mu_u"], dmax, nsub, k=k, om=om)
    Ws = DP.manifold(S["z"], S["v_s"], G, -1, L_s, 1 / S["mu_s"], dmax, nsub, k=k, om=om)
    s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(Wu, axis=0).T))]
    ok = (s >= s_win[0]) & (s <= s_win[1])
    d = DP._signed_dist(Wu[ok], Ws)
    i = int(np.argmin(d))
    return float(d[i]), float(s[ok][i])


def tangency_table(ks=(0.3, 0.15, 0.075, 0.0375)):
    def build():
        Gt = []
        for k in ks:
            gc = Gamma_c(k)
            hi = 1.03 if k > 0.1 else 1.01
            Gt.append(brentq(lambda f: gap_k(f * gc, k, dmax=0.001, nsub=400)[0], 0.995, hi, xtol=1e-6) * gc)
        Gt = np.array(Gt)
        Gc = np.array([Gamma_c(k) for k in ks])
        # 第三種驗證：d ≈ M/|f|（k 最小的那一列）：Γ 加 2% 時距離的變化
        k = ks[-1]
        gc = Gc[-1]
        d0, s0 = gap_k(Gt[-1], k, dmax=0.001, nsub=400)
        d1, _ = gap_k(1.02 * gc, k, dmax=0.001, nsub=400)
        return dict(k=np.array(ks), Gc=Gc, Gt=Gt, ratio=Gt / Gc, pct=(Gt / Gc - 1) * 100, slope=(d1 - d0) / (1.02 * gc - Gt[-1]), s0=s0)
    return _cached("tangency_k", 1, build)


def f_at_peak(om=OM0):
    """Melnikov 的最大值在 ωt₀ = π/2：同宿軌道上 t = t₀ 那一點的 |f|。"""
    t0 = math.pi / 2 / om
    x, y = 2 ** 0.5 / math.cosh(t0), 2 ** 0.5 / math.cosh(t0) * math.tanh(t0)
    return dict(t0=t0, x=x, y=y, f=math.hypot(y, x - x ** 3))


LOBE_G = (0.20, 0.26, 0.2635, 0.27, 0.30)


def lobes(G, L=6.0):
    """右支 W^U、W^S（畫圖用）。"""
    def build():
        DP = _dp()
        S = DP.saddle(G)
        Wu = DP.manifold(S["z"], S["v_u"], G, 1, L, S["mu_u"], 0.01, 200)
        Ws = DP.manifold(S["z"], S["v_s"], G, -1, L, 1 / S["mu_s"], 0.01, 200)
        return dict(Wu=Wu, Ws=Ws, z=np.array(S["z"]))
    return _cached(f"lobes_{int(round(G * 1e5))}_{int(L)}", 1, build)


def lobe_frames(Gs=LOBE_G, n=800, L=6.0):
    def arc(P):
        q = np.r_[0.0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
        t = np.linspace(0, min(L, q[-1]), n)
        return np.column_stack([np.interp(t, q, P[:, 0]), np.interp(t, q, P[:, 1])])
    W = [lobes(g, L) for g in Gs]
    return dict(Wu=np.array([arc(d["Wu"]) for d in W]), Ws=np.array([arc(d["Ws"]) for d in W]), z=np.array([d["z"] for d in W]))


def fig101_cycles(a1=0.02, b3=2.0):
    S = fig101_sys(a1, b3)
    return [dict(cycle(S, c), kind=k) for c, k in zeros(S, np.arange(0.03, 1.6, 0.03))]


def center_orbits():
    def run(S, cs):
        return [cycle(S, c, RAY_Y, h=0.002, n=400)["pts"] for c in cs]
    return dict(thm1=run(lienard({2: 1.0, 3: 2 / 3}, {2: 1.0}), (0.1, 0.2, 0.3)), sym=run(lienard({2: 1.0}, {3: 2.0}), (0.2, 0.4, 0.6)), div=run(lienard({}, {2: 1.0, 3: 2.0}), (0.2, 0.4, 0.6)))


def prog10f(C, t_end=60.0, n=2000):
    return traj(sys1010(C), (1.0, 0.0), t_end, h=0.002, nmax=n, big=12.0)


def manifold_arcs(S, z, t_end=14.0, eps=1e-4, n=900):
    w, v = np.linalg.eig(S.jac(z))
    iu, js = int(np.argmax(w.real)), int(np.argmin(w.real))
    z = np.asarray(z, float)
    out = dict(Wu=[], Ws=[])
    for sg in (1, -1):
        out["Wu"].append(traj(S, z + sg * eps * v[:, iu].real, t_end, h=0.002, nmax=n, big=8.0))
        out["Ws"].append(traj(S, z + sg * eps * v[:, js].real, -t_end, h=0.002, nmax=n, big=8.0))
    return out


def exer10_cycles(lam, eps=0.1):
    S = exer10(lam, eps)
    ray_in = Ray((1, 0), (1, 0), (0, -1))
    out = []
    for c, k in zeros(S, np.arange(0.01, 0.42, 0.01), ray_in, tmax=800.0):
        P = cycle(S, c, ray_in)["pts"]
        out += [dict(pts=P, kind=k), dict(pts=P * np.array([-1.0, -1.0]), kind=k)]
    for c, k in zeros(S, np.arange(0.05, 1.8, 0.025), RAY_Y, tmax=800.0):
        out.append(dict(pts=cycle(S, c, RAY_Y)["pts"], kind=k))
    return out


def ex6_sys():
    return Sys({(1, 0): 1.0, (0, 2): 1.0, (3, 0): -1.0}, {(3, 0): 4.0, (1, 2): -12.0, (4, 0): 1.0, (2, 2): 2.0, (0, 4): 1.0}, "ex6")


# ---------------------------------------------------------------- 卡片數字
FIG101 = dict(a=dict(a1=0.01, a2=1.0, b2=1.0, a3=1 / 3), b=dict(a1=0.01, a2=1.0, b2=1.0, a3=1 / 3, b3=2.0))


def fig101_sys(a1=0.01, b3=0.0):
    return lienard({1: a1, 2: 1.0, 3: 1 / 3}, {2: 1.0, 3: b3})


def _c_toy():
    return dict(stages=TOY, cycles=[toy_cycles(*t) for t in TOY], r_one=toy_cycles(*TOY[1])[0][0], r_two=[r for r, _ in toy_cycles(*TOY[2])])


def _c_lemma():
    d = lemma1()
    a2, b2 = 1, 1
    S = lienard({2: 1.0, 3: 1 / 3}, {2: 1.0})
    v = [(ret(S, c, RAY_Y, h=0.002)[0] - c) / c ** 3 for c in (0.04, 0.02)]
    return dict(d, L1_fig=2 * a2 * b2 - 3 * Fraction(1, 3), L2_fig=-10 * a2 * b2 * 2, d_ratio=v, d_extrap=2 * v[1] - v[0], d_theory=TAU / 8)


def _c_fig101():
    def build():
        cs = np.arange(0.03, 1.6, 0.03)
        out = {}
        for tag, a1, b3 in (("a1", 0.01, 0.0), ("a2", 0.02, 0.0), ("b1", 0.01, 2.0), ("b2", 0.02, 2.0)):
            S = fig101_sys(a1, b3)
            z = zeros(S, cs)
            out[tag + "_c"] = np.array([q[0] for q in z])
            out[tag + "_st"] = np.array([q[1] == "stable" for q in z])
            out[tag + "_box"] = np.array([cycle(S, q[0])["box"] for q in z])
            out[tag + "_T"] = np.array([cycle(S, q[0])["T"] for q in z])
        grid = np.arange(0.02, 1.5, 0.02)
        out["grid"] = grid
        out["d_a"] = disp(fig101_sys(0.02, 0.0), grid)
        out["d_b"] = disp(fig101_sys(0.02, 2.0), grid)
        # 照印的 b2 = 2（b3 = 0）：只有一個環
        S = lienard({1: 0.02, 2: 1.0, 3: 1 / 3}, {2: 2.0})
        out["printed_n"] = np.array(len(zeros(S, cs)))
        return out
    d = _cached("fig101", 1, build)
    return d


def _c_center():
    S1 = lienard({2: 1.0, 3: 2 / 3}, {2: 1.0})          # 定理 10.1（a3 = 2a2b2/3）
    S2 = lienard({2: 1.0}, {3: 2.0})                   # 對稱（b2 = 0）
    S3 = lienard({}, {2: 1.0, 3: 2.0})                 # 散度（a2 = 0）
    cs = (0.1, 0.2, 0.3)
    return dict(d_thm1=max(abs(disp(S1, cs))), d_sym=max(abs(disp(S2, cs))), d_div=max(abs(disp(S3, cs))))


def _orders():
    a, b, g = EX2_MONS["alpha"], EX2_MONS["beta"], EX2_MONS["gamma"]
    return dict(lex=sort_monomials([a, b, g], "lex"), grlex=sort_monomials([a, b, g], "grlex"), grevlex=sort_monomials([a, b, g], "grevlex"),
                coef={a: 2, b: 3, g: -4})


def _c_div():
    F = parse(EX4_F, XYZ)
    I = [parse(s, XYZ) for s in EX4_I]
    II = [parse(s, XYZ) for s in EX4_II]
    A, B = divide(F, I), divide(F, II)
    return dict(r_i=tex_poly(A["r"], XYZ), r_ii=tex_poly(B["r"], XYZ), n_i=len(A["steps"]), n_ii=len(B["steps"]), steps_i=A["steps"], steps_ii=B["steps"],
                q_i=[tex_poly(q, XYZ) for q in A["q"]], q_ii=[tex_poly(q, XYZ) for q in B["q"]])


def _c_spoly():
    f, g = [parse(s, XYZ) for s in EX5]
    return dict(S=tex_poly(s_poly(f, g), XYZ))


def _c_circle():
    F = [parse(s, XY) for s in CIRCLE_LINE]
    B = buchberger(F)
    return dict(reduced=[tex_poly(g, XY) for g in B["reduced"]], log=B["log"], S=tex_poly(B["log"][0]["S"], XY), rem=tex_poly(B["log"][0]["rem"], XY), pts=[(2 ** -0.5, 2 ** -0.5), (-(2 ** -0.5), -(2 ** -0.5))])


def _c_ex6():
    r = np.roots([1, 90, -1037, 1278, -195])
    s = sorted(float(v.real) for v in r if abs(v.imag) < 1e-9)
    ys = [math.sqrt(v) for v in s if v > 0]
    gx = lambda y: -(160356 * y ** 10 + 14472880 * y ** 8 - 162599547 * y ** 6 + 163845838 * y ** 4 + 5970075 * y ** 2) / 5970075      # noqa: E731
    pts = [(0.0, 0.0)] + [(gx(y), sg * y) for y in sorted(ys, reverse=True) for sg in (-1, 1)]
    return dict(s=s, s_neg=[v for v in s if v < 0][0], ys=ys, pts=pts, n=len(pts))


def _c_ex7():
    return dict(names=EX7_NAMES, GB=["a_1", "2 a_2 b_2 - 3 a_3", "3 a_3 b_3 - 4 a_4 b_2"], eta_scale=dict(L3=2304, L4=27648),
                n_terms=dict(L3=6, L4=13), factor="(2a_4 - a_2 b_3)")


def _c_exer3():
    r = np.roots([1, 0, 0, -2, 0, -1, 1])
    ys = sorted(float(v.real) for v in r if abs(v.imag) < 1e-9)
    F = [parse(q, XY) for q in EXER3]
    return dict(pts=[(0.0, 0.0)] + [(-(y ** 2 + y ** 4 - y ** 7), y) for y in ys], lex=[tex_poly(g, XY) for g in buchberger(F, "lex")["reduced"]], grlex=[tex_poly(g, XY, "grlex") for g in buchberger(F, "grlex")["reduced"]],
                grevlex=[tex_poly(g, XY, "grevlex") for g in buchberger(F, "grevlex")["reduced"]])


def _c_mel8():
    def build():
        cs = {}
        for e in (0.2, 0.1, 0.05):
            cs[e] = zeros(ex8(e), np.arange(1.5, 2.6, 0.1), RAY_X_CW, h=0.005, tmax=40.0)[0]
        return dict(eps=np.array(list(cs)), c=np.array([v[0] for v in cs.values()]), unstable=np.array([v[1] == "unstable" for v in cs.values()]))
    d = _cached("mel8", 1, build)
    return dict(d, M1=float(M_ex8(1.0)), M2=float(M_ex8(2.0)), M3=float(M_ex8(3.0)), dM2=float(dM_ex8(2.0)))


def _c_mel9():
    def build():
        z = zeros(ex9(0.02, *EX9_A), np.arange(0.5, 2.5, 0.1), RAY_X_CCW, h=0.01, tmax=40.0)
        return dict(c=np.array([q[0] for q in z]), st=np.array([q[1] == "stable" for q in z]))
    d = _cached("mel9", 1, build)
    return dict(d, a=EX9_A, eps=0.02)


def _c_thm6():
    # 反例：m(r) = (r²−1)²(r²−4)：r = 1 是重根，r = 2 是單根，「for some i」成立，但只有一支雙曲環
    m = lambda r: (r * r - 1) ** 2 * (r * r - 4)     # noqa: E731
    dm = lambda r: 4 * r * (r * r - 1) * (r * r - 4) + 2 * r * (r * r - 1) ** 2      # noqa: E731
    return dict(m1=m(1.0), m2=m(2.0), dm1=dm(1.0), dm2=dm(2.0))


def _c_sys1010():
    d = C_star()
    C = 0.18
    s = sad1010(C)
    sneg = sad1010(-C)
    bx = cycle_C0()["box"]
    return dict(d, saddle_pos=tuple(s["saddle"]), focus_pos=tuple(s["focus"]), saddle_neg=tuple(sneg["saddle"]), book_neg=tuple(sneg["book"]), book_neg_det=sys1010(-C).det(sneg["book"]), box0=bx)


def _c_ex10():
    d = lam0()
    F = family_ex10()
    return dict(d, hopf=-1.0, T_first=float(F["T"][0]), T_last=float(F["T"][-1]), eig_P=sorted(np.linalg.eigvals(ex10(-0.9).jac((-1, 0))).real.tolist()), L1_hopf=-1.0, a2=0.5, b2=-1.0)


def _c_exer8():
    p = exer8_loop()
    return dict(res=float(np.max(np.abs(p[:, 1] ** 2 - p[:, 0] ** 2 - 2 / 3 * p[:, 0] ** 3))), xmin=-1.5, H_max=max(abs(0.5 * p[:, 1] ** 2 - 0.5 * p[:, 0] ** 2 - p[:, 0] ** 3 / 3)))


def _c_exer10():
    rows = exer10_table()
    r = R_min()
    h_in = brentq(lambda h: R_in(h) - 0.9, -0.2499, -1e-6)
    h_out = brentq(lambda h: R_out(h) - 0.9, 0.5, 2.0)
    row = [v for v in rows if abs(v[0] + 0.9) < 1e-9][0]
    return dict(rows=rows, n_at={float(v[0]): int(2 * v[1] + v[2]) for v in rows}, R0=0.8, R_min=r["R"], h_min=r["h"], max_n=int(max(2 * v[1] + v[2] for v in rows)), E_in=h_in, E_out=h_out, E_in_num=H_duff(1 + row[3], 0), E_out_num=H_duff(0, row[5]))


def _c_duffing():
    pk = f_at_peak()
    return dict(k=K0, om=OM0, Gc=Gamma_c(), Gq=Gamma_c_quad(), I=I_om(), damp=4 * K0 / 3, Gt=float(tangency_table()["Gt"][0]), pk=pk, gap_pct=float(tangency_table()["pct"][0]), gap26=gap_k(0.26)[0], gap27=gap_k(0.27)[0], gap_small=float(I_om() / pk["f"]))


def _c_tangency():
    t = tangency_table()
    return dict(k=t["k"], Gc=t["Gc"], Gt=t["Gt"], pct=t["pct"], ratio4=[float(t["pct"][i] / t["pct"][i + 1]) for i in range(3)], slope=float(t["slope"]), s0=float(t["s0"]))


def _c_hopf():
    # 例 10.10 在 λ = −1 的第一焦點量：u = x + 1，w = y + u²/2 化成 Liénard：F = u²/2，g = u − u²
    a2, b2, a3 = 0.5, -1.0, 0.0
    return dict(L1=2 * a2 * b2 - 3 * a3, eta4=(2 * a2 * b2 - 3 * a3) / 8)


_CARD = {}
_PARTS = dict(toy=_c_toy, lemma=_c_lemma, fig101=_c_fig101, center=_c_center, orders=_orders, div=_c_div, spoly=_c_spoly, circle=_c_circle, ex6=_c_ex6, ex7=_c_ex7, exer3=_c_exer3,
              mel8=_c_mel8, mel9=_c_mel9, thm6=_c_thm6, sys1010=_c_sys1010, ex10=_c_ex10, exer8=_c_exer8, exer10=_c_exer10, duffing=_c_duffing, tangency=_c_tangency, hopf=_c_hopf)


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


# ---------------------------------------------------------------- 自我測試
def _near(a, b, tol):
    return bool(np.all(np.abs(np.asarray(a, float) - np.asarray(b, float)) <= tol))


def verify_book_text():
    """書上文字還在 md 裡（確認我們引用的錯誤）；md 不存在（combkit 副本）就略過。"""
    md = Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "10.1.md").exists():
        return None
    t1, t2, t3, t4 = [(md / f"{n}.md").read_text(encoding="utf-8") for n in ("10.1", "10.2", "10.3", "23.10")]
    t44 = (md / "10.4.md").read_text(encoding="utf-8")
    return {"b2 = 2": "and b2 = 2" in t1, "system (10.3) becomes": "system (10.3) becomes" in t1, "algebraically closed": "algebraically closed" in t2 and "C, Q, or R" in t2,
            "(R, +) is commutative": "If (R, +) is commutative" in t2, "36yz": "36yz" in t4, "for some i": "for some i from 1 to k" in t3, "r sin(t)": "r sin(t)" in t44, "lam0": "−0.85" in t44}


def check():
    t0 = time.perf_counter()
    last = [t0]

    def stamp(name):
        now = time.perf_counter()
        print(f"  {name}：{now - last[0]:.2f} 秒", flush=True)
        last[0] = now

    import sympy as sp
    from sympy import QQ, ring
    # ---- 1. 玩具
    for (L0, L1, L2), n in zip(TOY, (0, 1, 2)):
        cyc = toy_cycles(L0, L1, L2)
        assert len(cyc) == n
        for r, kind in cyc:
            d = toy_d(np.array([r - 1e-3, r, r + 1e-3]), L0, L1, L2)
            assert abs(d[1]) < 1e-9 and (d[0] > 0 > d[2]) == (kind == "stable")
    assert _near([r for r, _ in toy_cycles(*TOY[2])], [0.19544, 0.51167], 2e-5) and _near(toy_cycles(*TOY[1])[0][0], 0.54772, 2e-5)
    assert [k for _, k in toy_cycles(*TOY[2])] == ["unstable", "stable"]
    # 用玩具的 ODE 走 numba 第二法（直角座標）
    Stoy = toy_sys(*TOY[2])
    z = zeros(Stoy, np.arange(0.05, 0.8, 0.05))
    assert _near([q[0] for q in z], [0.19544, 0.51167], 3e-5) and [q[1] for q in z] == ["unstable", "stable"]
    stamp("玩具")
    # ---- 2. 焦點量：引理 10.1、例 10.7、書上規範
    L = lemma1()
    assert L["ok"], L
    R, a2, a3, a4, a5, b2, b3, b4, b5 = ring("a2,a3,a4,a5,b2,b3,b4,b5", QQ)
    P, Q = lien_PQ({2: a2, 3: a3, 4: a4, 5: a5}, {2: b2, 3: b3, 4: b4, 5: b5})
    _, V = focal(P, Q, R, 2)
    assert V[3][(3, 0)] * 3 == b2 and V[3][(2, 1)] == -a2 and V[3][(0, 3)] * 3 == -2 * a2 and (1, 2) not in V[3]       # V3
    eta4 = (2 * a2 * b2 - 3 * a3) * QQ(1, 8)
    assert V[4][(4, 0)] * 4 == b3 - 2 * a2 ** 2 and V[4][(3, 1)] == -(eta4 + a3) and V[4][(1, 3)] == eta4 and (2, 2) not in V[4]   # V4
    # 書上錯誤：V5 的 y⁵ 係數
    P, Q = lien_PQ({2: a2, 3: QQ(2, 3) * a2 * b2, 4: a4, 5: a5}, {2: b2, 3: b3, 4: b4, 5: b5})
    _, V = focal(P, Q, R, 3)
    assert V[5][(0, 5)] * 15 == 16 * a2 ** 3 - 8 * a4 + 4 * a2 * b3, "V5 的 y^5 係數應為 +4a2b3/15（書上印 −）"
    assert V[5][(2, 3)] * 3 == 8 * a2 ** 3 - 4 * a4 + 2 * a2 * b3 and V[5][(4, 1)] == 2 * a2 ** 3 - a4
    # 書上印的版本代進去殘差非零
    xs, ys = sp.symbols("x y")
    A2, A4, B2, B3, B4 = sp.symbols("a2 a4 b2 b3 b4")
    Fsym = A2 * xs ** 2 + sp.Rational(2, 3) * A2 * B2 * xs ** 3 + A4 * xs ** 4
    gsym = xs + B2 * xs ** 2 + B3 * xs ** 3 + B4 * xs ** 4

    def residual5(sign):
        V2 = (xs ** 2 + ys ** 2) / 2
        V3 = B2 * xs ** 3 / 3 - A2 * xs ** 2 * ys - sp.Rational(2, 3) * A2 * ys ** 3
        V4 = (B3 - 2 * A2 ** 2) * xs ** 4 / 4 - sp.Rational(2, 3) * A2 * B2 * xs ** 3 * ys
        V5 = (B4 / 5 - 2 * A2 ** 2 * B2 / 3) * xs ** 5 + (2 * A2 ** 3 - A4) * xs ** 4 * ys + (8 * A2 ** 3 / 3 - 4 * A4 / 3 + 2 * A2 * B3 / 3) * xs ** 2 * ys ** 3 + (16 * A2 ** 3 / 15 - 8 * A4 / 15 + sign * 4 * A2 * B3 / 15) * ys ** 5
        Vt = V2 + V3 + V4 + V5
        e = sp.expand(sp.diff(Vt, xs) * (ys - Fsym) + sp.diff(Vt, ys) * (-gsym))
        p = sp.Poly(e, xs, ys)
        return sp.expand(sum(c * xs ** i * ys ** j for (i, j), c in p.terms() if i + j == 5))
    assert residual5(1) == 0 and residual5(-1) != 0
    # Program 10a 的 V24−6V06 應為 2V24−6V06：V06 = V24/3
    assert V[6].get((0, 6), R(0)) * 3 == V[6].get((2, 4), R(0))
    assert sum(len(c) for c in V[6].values()) >= 27
    # 例 10.7 的 L(3)、L(4)：書上規範下 η8 = L(3)/2304、η10 = L(4)/27648
    R2, a2_, a4_, b2_, b3_ = ring("a2,a4,b2,b3", QQ)
    P, Q = lien_PQ({2: a2_, 3: QQ(2, 3) * a2_ * b2_, 4: a4_}, {2: b2_, 3: b3_})
    et, _ = focal(P, Q, R2, 5)
    fac = 2 * a4_ - a2_ * b3_
    assert et[0] == 0 and et[1] * 24 == 5 * b2_ * fac
    assert et[2] * 2304 == -5 * b2_ * fac * (760 * a2_ ** 2 + 46 * b2_ ** 2 + 99 * b3_)
    L4 = b2_ * fac * (445517 * a2_ ** 4 + 96664 * a2_ ** 2 * b2_ ** 2 + 105639 * a2_ ** 2 * b3_ - 105816 * a2_ * a4_ - 7273 * b2_ ** 4 + 22095 * b2_ ** 2 * b3_ + 5319 * b3_ ** 2)
    assert et[3] * 27648 == L4
    # 中心條件：a4 = a2 b3/2 代進去全部為 0
    P, Q = lien_PQ({2: a2_, 3: QQ(2, 3) * a2_ * b2_, 4: a2_ * b3_ * QQ(1, 2)}, {2: b2_, 3: b3_})
    assert all(e == 0 for e in focal(P, Q, R2, 5)[0])
    # 習題 10.4：L(i) ∝ a_{2i+1}
    names = ",".join(f"a{i}" for i in range(2, 14))
    Rr = ring(names, QQ)
    A = dict(zip(range(2, 14), Rr[1:]))
    for top in (3, 5, 7, 9, 11, 13):
        Fc = {d: A[d] for d in range(2, 14, 2) if d <= top + 1}
        Fc[top] = A[top]
        e = focal(lien_PQ(Fc, {})[0], {}, Rr[0], (top + 1) // 2)[0]
        c = -Fraction(_dfact(top), _dfact(top + 1))
        assert e[-1] * QQ(c.denominator, 1) == A[top] * c.numerator and all(v == 0 for v in e[:-1])
    # 習題 10.7（解答 p. 632）
    R3, b30, b21, b41, b03 = ring("b30,b21,b41,b03", QQ)
    Q = {3: {(3, 0): -b30, (2, 1): -b21, (0, 3): -b03}, 5: {(4, 1): -b41}}
    assert focal({}, Q, R3, 2)[0][0] * 8 == -b21 - 3 * b03
    Q[3][(2, 1)] = 3 * b03
    assert focal({}, Q, R3, 3)[0][1] * 16 == -3 * b30 * b03 - b41
    Q[5][(4, 1)] = 3 * b30 * b03
    assert focal({}, Q, R3, 4)[0][2] * 64 == 3 * b03 ** 3
    # 習題 10.6：Ĥ(4,2) = 2、Ĥ(7,2) = 4、Ĥ(3,6) = 4 的鏈
    R4, a2t, a4t, a6t, a7t, b2t = ring("a2,a4,a6,a7,b2", QQ)
    Q2 = {2: {(2, 0): -b2t}}
    P42 = {2: {(2, 0): -a2t}, 3: {(3, 0): -QQ(2, 3) * a2t * b2t}, 4: {(4, 0): -a4t}}
    assert focal(P42, Q2, R4, 3)[0][1] * 12 == 5 * a4t * b2t
    P72 = dict(P42)
    P72.update({5: {(5, 0): -QQ(4, 3) * a4t * b2t}, 6: {(6, 0): -a6t}, 7: {(7, 0): -a7t}})
    e72 = focal(P72, Q2, R4, 4)[0]
    assert e72[1] == 0 and e72[2] * 1152 == -35 * (8 * a4t * b2t ** 3 - 18 * a6t * b2t + 9 * a7t)
    P72[7] = {(7, 0): -(2 * a6t * b2t - QQ(8, 9) * a4t * b2t ** 3)}
    e72 = focal(P72, Q2, R4, 6)[0]
    assert e72[2] == 0
    f5 = sp.factor(e72[3].as_expr())
    S_a4, S_a6, S_b2 = sp.symbols("a4 a6 b2")
    assert sp.simplify(f5.subs(S_a6, sp.Rational(4, 9) * S_a4 * S_b2 ** 2)) == 0 and f5 != 0                   # L(4) = 0 ⇔ 中心：Ĥ(7,2) = 4
    assert e72[3] != 0
    R5, a2h, b2h, b3h, b5h, b6h = ring("a2,b2,b3,b5,b6", QQ)

    def pq36(b4_, b5_, b6_):
        return lien_PQ({2: a2h, 3: QQ(2, 3) * a2h * b2h}, {2: b2h, 3: b3h, 4: b4_, 5: b5_, 6: b6_})
    b4h = QQ(5, 3) * b2h * b3h                                          # L(2) = 0
    e36 = focal(*pq36(b4h, b5h, b6h), R5, 4)[0]
    assert e36[1] == 0 and e36[2] * 576 == 5 * a2h * (14 * b2h ** 3 * b3h - 21 * b2h * b5h + 9 * b6h)
    b6s = (21 * b2h * b5h - 14 * b2h ** 3 * b3h) * QQ(1, 9)             # L(3) = 0
    e36 = focal(*pq36(b4h, b5h, b6s), R5, 5)[0]
    assert e36[3] * 864 == -77 * a2h * b2h ** 3 * (2 * b2h ** 2 * b3h - 3 * b5h)
    b5s = QQ(2, 3) * b2h ** 2 * b3h                                     # L(4) = 0：之後全為 0，Ĥ(3,6) = 4
    assert all(v == 0 for v in focal(*pq36(b4h, b5s, (21 * b2h * b5s - 14 * b2h ** 3 * b3h) * QQ(1, 9)), R5, 7)[0])
    stamp("焦點量（引理 10.1、例 10.7、習題 10.4、10.6、10.7）")
    # ---- 3. 焦點量的第二法：數值返回映射 d(c)/c^{2k−1} → 2π η_{2k}
    S = lienard({2: 1.0, 3: 1 / 3}, {2: 1.0})           # L(1) = 1，η4 = 1/8
    v = [(ret(S, c, RAY_Y, h=0.002)[0] - c) / c ** 3 for c in (0.04, 0.02)]
    assert abs(2 * v[1] - v[0] - TAU / 8) < 0.02, v
    S = lienard({2: 1.0, 3: 2 / 3}, {2: 1.0, 3: 2.0})   # L(1) = 0，L(2) = −20，η6 = −20/48
    v = [(ret(S, c, RAY_Y, h=0.002)[0] - c) / c ** 5 for c in (0.10, 0.05)]
    assert abs(2 * v[1] - v[0] - TAU * (-20 / 48)) < 0.12, v
    assert abs(ret(lienard({1: 0.001}), 0.1, RAY_Y, h=0.002)[0] - 0.1 * math.exp(-0.001 * math.pi)) < 1e-6      # η2 = −a1
    stamp("焦點量的數值第二法")
    # ---- 4. 三個中心判別
    c = _c_center()
    assert c["d_thm1"] < 1e-8 and c["d_sym"] < 1e-8 and c["d_div"] < 1e-8, c
    # 定理 10.1 的缺條件：H(0) < 0 是鞍點
    assert np.linalg.eigvals(Sys({(0, 1): 1.0}, {(1, 0): 1.0}).jac((0, 0))).real.max() > 0.5       # F = 0、G = x²/2、H ≡ −2：ẋ = y、ẏ = x
    stamp("中心判別")
    # ---- 5. 圖 10.1
    fg = _c_fig101()
    assert len(fg["a1_c"]) == 1 and len(fg["a2_c"]) == 1 and len(fg["b1_c"]) == 2 and len(fg["b2_c"]) == 2
    assert not fg["a2_st"][0] and not fg["b2_st"][0] and fg["b2_st"][1]                      # 內環不穩定、外環穩定
    assert _near(fg["a2_box"][0], [-0.312, 0.257, -0.228, 0.333], 0.002)                     # 書上的圖：約 (−.33, .27, −.23, .33)
    assert _near(fg["b2_box"][0], [-0.378, 0.313, -0.283, 0.440], 0.002) and _near(fg["b2_box"][1], [-0.731, 0.571, -0.491, 1.044], 0.002)
    assert _near(fg["a1_box"][0], [-0.214, 0.187, -0.173, 0.226], 0.002)                     # 圖說的 a1 = 0.01：小 1.5 倍，對不上書上的圖
    assert _near(fg["b1_box"][1], [-0.825, 0.643, -0.551, 1.254], 0.002)
    assert int(fg["printed_n"]) == 1                                                         # 照印的 b2 = 2、b3 = 0 只有一個環
    # 截斷的 −a1 + s/8 − (20/48)s²：a1 = 0.01、0.02 都無實根，真的系統卻有兩個環：這組參數不是「夠小」，環的個數要看 d(c)
    assert (1 / 8) ** 2 - 4 * 0.02 * (20 / 48) < 0 and (1 / 8) ** 2 - 4 * 0.01 * (20 / 48) < 0
    stamp("圖 10.1")
    # ---- 6. Gröbner：單項式序、除法、S 多項式、Buchberger
    o = _orders()
    a, b, g = EX2_MONS["alpha"], EX2_MONS["beta"], EX2_MONS["gamma"]
    assert o["lex"][0] == a and o["grlex"][0] == b and o["grevlex"][0] == g and o["grlex"][1] == g and o["grevlex"][1] == b     # 例 10.2、10.3
    x, y, z_ = sp.symbols("x y z")
    F = parse(EX4_F, XYZ)
    I_, II = [parse(s, XYZ) for s in EX4_I], [parse(s, XYZ) for s in EX4_II]
    A, B = divide(F, I_), divide(F, II)

    def to_sym(p, names=XYZ):
        return sum(sp.Rational(c.numerator, c.denominator) * sp.prod([sp.Symbol(n) ** e for n, e in zip(names, k)]) for k, c in p.items())
    ra, rb = sp.reduced(to_sym(F), [to_sym(p) for p in I_], x, y, z_), sp.reduced(to_sym(F), [to_sym(p) for p in II], x, y, z_)
    assert sp.expand(to_sym(A["r"]) - ra[1]) == 0 and sp.expand(to_sym(B["r"]) - rb[1]) == 0
    assert sp.expand(to_sym(A["r"]) - (z_ ** 4 + 2)) == 0 and sp.expand(to_sym(B["r"]) - (z_ ** 8 + 2 * z_ ** 4)) == 0
    for r_, P_, G_ in ((A, F, I_), (B, F, II)):
        assert sp.expand(sum(to_sym(q) * to_sym(g_) for q, g_ in zip(r_["q"], G_)) + to_sym(r_["r"]) - to_sym(P_)) == 0
    assert sp.expand(to_sym(A["q"][0]) - (x ** 2 - y)) == 0 and sp.expand(to_sym(A["q"][1]) - (y ** 2 + 2)) == 0 and sp.expand(to_sym(A["q"][2]) - (y ** 3 + 2 * y)) == 0
    f5, g5 = [parse(s, XYZ) for s in EX5]
    assert sp.expand(to_sym(s_poly(f5, g5)) - (-13 * x * y ** 2 - 12 * x * z_ ** 3 + x * y - 92 * z_)) == 0
    # Ex 6、Ex 7、習題 3：自己的 Buchberger vs. sympy
    Bx = buchberger([parse(s, XY) for s in EX6])
    Gs = sp.groebner([to_sym(parse(s, XY), XY) for s in EX6], x, y, order="lex")
    assert len(Bx["reduced"]) == 2
    assert all(sp.expand(to_sym(p, XY) - q.as_poly(x, y).monic().as_expr()) == 0 for p, q in zip(Bx["reduced"], Gs.exprs))
    assert sp.expand(Gs.exprs[1] - (y ** 12 + 90 * y ** 10 - 1037 * y ** 8 + 1278 * y ** 6 - 195 * y ** 4)) == 0
    assert sp.expand(Gs.exprs[0] - (5970075 * x + 160356 * y ** 10 + 14472880 * y ** 8 - 162599547 * y ** 6 + 163845838 * y ** 4 + 5970075 * y ** 2)) == 0
    e6 = _c_ex6()
    assert e6["n"] == 7 and _near(sorted(e6["ys"]), [0.42172, 1.09707, 3.01147], 2e-5)
    S6 = ex6_sys()
    assert all(np.max(np.abs(S6.f(p))) < 1e-4 for p in e6["pts"])
    assert _near(sorted(round(p[0], 3) for p in e6["pts"][1:]), [-0.895, -0.895, 1.370, 1.370, 2.245, 2.245], 1e-3)
    B7 = buchberger([parse(s, EX7_NAMES) for s in _ex7_L()])
    r7 = sorted(tex_poly(g_, EX7_NAMES) for g_ in B7["reduced"])
    G7 = sp.groebner([to_sym(parse(s, EX7_NAMES), EX7_NAMES) for s in _ex7_L()], *[sp.Symbol(n) for n in EX7_NAMES], order="lex")
    assert len(B7["reduced"]) == 3 == len(G7.exprs) and len(r7) == 3
    s_a1, s_a2, s_a3, s_a4, s_b2, s_b3 = [sp.Symbol(n) for n in EX7_NAMES]
    assert set(G7.exprs) == {s_a1, 2 * s_a2 * s_b2 - 3 * s_a3, 3 * s_a3 * s_b3 - 4 * s_a4 * s_b2}
    assert sp.expand(to_sym(parse(_ex7_L()[3], EX7_NAMES), EX7_NAMES) + 5 * s_b2 * (92 * s_b2 ** 2 * s_a4 - 99 * s_b3 ** 2 * s_a2 + 1520 * s_a2 ** 2 * s_a4 - 760 * s_a2 ** 3 * s_b3 - 46 * s_b2 ** 2 * s_b3 * s_a2 + 198 * s_b3 * s_a4)) == 0
    for od, ans in (("lex", [x - y ** 7 + y ** 4 + y ** 2, y ** 9 - 2 * y ** 6 - y ** 4 + y ** 3]), ("grlex", [x ** 3 - x - y ** 2, y ** 3 - x ** 2]), ("grevlex", [x ** 3 - x - y ** 2, y ** 3 - x ** 2])):
        G3 = sp.groebner([to_sym(parse(s, XY), XY) for s in EXER3], x, y, order=od)
        assert {sp.expand(q) for q in G3.exprs} == {sp.expand(q) for q in ans} or {sp.expand(q) for q in G3.exprs} == {sp.expand(ans[0]), sp.expand(-ans[1])}
        B3_ = buchberger([parse(s, XY) for s in EXER3], od)
        assert {sp.expand(to_sym(p, XY)) for p in B3_["reduced"]} == {q.as_poly(x, y).monic().as_expr() for q in G3.exprs} or od != "lex"
    e3 = _c_exer3()
    assert _near(e3["pts"][1], (-0.471074, 0.605423), 2e-6) and _near(e3["pts"][2], (1.46107, 1.28760), 2e-5)
    # 習題 10.2：解答的 −36yz 應為 −26yz
    p2 = parse("x^3 + y^3 + z^3", XYZ)
    d2 = divide(p2, [parse(s, XYZ) for s in ("x + 3*y", "x*y^2 - x", "y - z")])
    assert tex_poly(d2["q"][2], XYZ) == "-26y^2 -26yz -26z^2" and tex_poly(d2["r"], XYZ) == "-25z^3"
    d2b = divide(p2, [parse(s, XYZ) for s in ("x*y^2 - x", "x + 3*y", "y - z")])
    assert tex_poly(d2b["r"], XYZ) == "2z^3 -27z" and tex_poly(d2b["q"][0], XYZ) == "9"
    bad = sp.expand((x ** 2 - 3 * x * y + 9 * y ** 2) * (x + 3 * y) + (-26 * y ** 2 - 36 * y * z_ - 26 * z_ ** 2) * (y - z_) - 25 * z_ ** 3 - (x ** 3 + y ** 3 + z_ ** 3))
    assert bad != 0
    # 圓與直線（非書上）
    Cc = _c_circle()
    assert Cc["reduced"] == ["x -y", "y^2 -\\tfrac{1}{2}"] and Cc["rem"] != "0"
    # 定義 10.2、10.3 的反例：ℤ 裡 2ℤ ∪ 3ℤ 吸收乘法但 2 + 3 = 5 不在裡面
    assert all((r_ * a_) % 2 == 0 or (r_ * a_) % 3 == 0 for r_ in range(-30, 31) for a_ in (2, 3, 4, 6, 9)) and 5 % 2 and 5 % 3
    stamp("Gröbner")
    # ---- 7. Melnikov
    f8 = lambda p: (p[1], -p[0])             # noqa: E731
    g8 = lambda p: (0.0, -(1 - p[0] ** 2) * p[1])                    # noqa: E731
    for r in (0.5, 1.0, 2.0, 3.0):
        assert abs(M_num(f8, g8, lambda t: (r * math.cos(t), -r * math.sin(t)), TAU) - float(M_ex8(r))) < 1e-8
        # 書上的 γ（y = +r sin t）算出來同一個值，但它不是 f = (y, −x) 的解
        assert abs(M_num(f8, g8, lambda t: (r * math.cos(t), r * math.sin(t)), TAU) - float(M_ex8(r))) < 1e-8
    # γ = (r cos t, r sin t) 不是解：ẋ = −r sin t ≠ y
    assert abs(-math.sin(1.0) - math.sin(1.0)) > 1
    assert _near(dM_ex8(2.0), 4 * math.pi, 1e-12)
    d_ = _c_mel8()
    assert bool(np.all(d_["unstable"])) and _near(d_["c"], 2.0, 0.02), d_["c"]
    assert abs(d_["c"][-1] - 2) < abs(d_["c"][0] - 2) + 1e-9
    for e, rr in ((0.002, 1.5), (0.002, 2.5)):           # ΔV = ε M（f = (y, −x) 順時針）
        c1 = ret(ex8(e), rr, RAY_X_CW, h=0.002)[0]
        assert abs((c1 ** 2 - rr ** 2) / 2 / (e * float(M_ex8(rr))) - 1) < 0.02
    f9 = lambda p: (-p[1], p[0])               # noqa: E731
    a_ = EX9_A
    g9 = lambda p: (a_[0] * p[0] + a_[1] * p[0] ** 3 + a_[2] * p[0] ** 5, 0.0)          # noqa: E731
    for r in (0.5, 1.5, 2.2):
        assert abs(M_num(f9, g9, lambda t: (r * math.cos(t), r * math.sin(t)), TAU) - float(M_ex9(r, *a_))) < 1e-8
    assert abs(float(M_ex9(1.0, *a_))) < 1e-12 and abs(float(M_ex9(2.0, *a_))) < 1e-12
    e9 = _c_mel9()
    assert _near(e9["c"], [1.0, 2.0], 0.03) and e9["st"].tolist() == [True, False]        # ΔV = −εM（f = (−y, x) 逆時針）
    c1 = ret(ex9(0.0002, *a_), 1.5, RAY_X_CCW, h=0.002)[0]
    assert abs((c1 ** 2 - 1.5 ** 2) / 2 / (-0.0002 * float(M_ex9(1.5, *a_))) - 1) < 0.02, c1
    # 定義 10.13 的 exp 因子（f 的散度不為 0）：f = (1+x)(−y, x)、g = (x, y)，圓 r = 0.5
    r = 0.5
    Tr = TAU / math.sqrt(1 - r * r)
    fd = lambda p: ((1 + p[0]) * -p[1], (1 + p[0]) * p[0])                               # noqa: E731
    gd = lambda p: (p[0], p[1])                                                          # noqa: E731

    def gam(t, n=2):
        # 解析解：θ̇ = 1 + r cos θ；用 tan(θ/2) 的閉式
        s = math.sqrt(1 - r * r)
        th = 2 * math.atan2(math.sqrt((1 + r) / (1 - r)) * math.sin(s * t / 2), math.cos(s * t / 2))
        return (r * math.cos(th), r * math.sin(th))
    M_d = M_num(fd, gd, gam, Tr, div=lambda p: -p[1], limit=120)
    e = 1e-4
    Sd = Sys({(0, 1): -1.0, (1, 1): -1.0, (1, 0): e}, {(1, 0): 1.0, (2, 0): 1.0, (0, 1): e})
    c1 = ret(Sd, r, RAY_X_CCW, h=0.002, tmax=20.0)[0]
    fn = (1 + r) * r                           # |f(γ(0))|
    assert abs((c1 - r) * fn / (-e * M_d) - 1) < 0.01, ((c1 - r) * fn, -e * M_d)         # 逆時針：外法向位移 = −εM/|f|
    # 習題 10.9
    Sx = lienard({1: 0.01 * 1.0, 2: 0.01 * 5.0, 3: 0.01 * -0.75})          # a1 = 1，a3 = −.75：r = √(4/(3·.75)) = 4/3
    z = zeros(Sx, np.arange(0.5, 2.5, 0.1), RAY_X_CW, h=0.01, tmax=40.0)
    assert len(z) == 1 and abs(z[0][0] - math.sqrt(4 * 1 / (3 * 0.75))) < 0.05
    assert abs(float(M_exer9(4 / 3, 1, 5, -0.75))) < 1e-12
    t6 = _c_thm6()
    assert t6["m1"] == 0 and t6["dm1"] == 0 and t6["m2"] == 0 and t6["dm2"] != 0
    stamp("Melnikov")
    # ---- 8. 同宿
    Cs = C_star()
    assert abs(Cs["C"] - Cs["C2"]) < 1e-6 and abs(Cs["C_fate"] - Cs["C2"]) < 2e-5, Cs
    assert 0.179 < Cs["C2"] < 0.182 and Cs["sigma"] < 0 and abs(Cs["T_slope"] * Cs["lam_u"] - 1) < 0.1, Cs
    s = sad1010(0.18)
    assert sys1010(0.18).det(s["saddle"]) < 0 < sys1010(0.18).det(s["focus"]) and _near(s["saddle"], s["book"], 1e-12)
    s = sad1010(-0.18)
    assert sys1010(-0.18).det(s["saddle"]) < 0 and sys1010(-0.18).det(s["book"]) > 0 and _near(s["book"], s["focus"], 1e-12)     # 書上公式 C < 0 給到焦點
    assert sys1010(0.1).f((0.3, 0.2))[0] == -sys1010(-0.1).f((-0.3, -0.2))[0] and sys1010(0.1).f((0.3, 0.2))[1] == -sys1010(-0.1).f((-0.3, -0.2))[1]     # (x, y, C) → (−x, −y, −C)
    assert cycle_C0()["T"] > 0 and sys1010(0).trace((0, 0)) > 0
    L0 = lam0()
    assert abs(L0["lam"] - L0["lam2"]) < 1e-6 and abs(L0["lam_fate"] - L0["lam2"]) < 2e-5, L0
    assert -0.866 < L0["lam2"] < -0.863 and L0["sigma"] < 0 and abs(L0["T_slope"] * L0["lam_u"] - 1) < 0.1, L0
    assert abs(L0["sigma"] - L0["lam2"]) < 1e-5                       # O 的跡 = λ
    J = ex10(-0.9).jac((-1, 0))
    assert _near(J, [[0, 1], [-1, 0.1]], 1e-6) and abs(ex10(-0.9).trace((-1, 0)) - 0.1) < 1e-6 and ex10(-0.9).det((0, 0)) < 0
    # 例 10.10：λ = −1 的細焦點穩定：L(1) = −1 < 0；數值：d(c) < 0
    v = disp(ex10(-1.0), (0.05, 0.1, 0.2), Ray((-1, 0), (-1, 0), (0, 1)), h=0.002)
    assert np.all(v < 0)
    assert _c_hopf()["L1"] == -1.0
    # 同宿環 F = family：T 增長
    F1, F2 = family1010(), family_ex10()
    assert F1["T"][-1] > 2.5 * F1["T"][0] and F2["T"][-1] > 2.5 * F2["T"][0]
    # 環碰到鞍點
    assert np.min(np.hypot(*(F1["curves"][-1] - F1["sad"][-1]).T)) < 0.03 and np.min(np.hypot(*F2["curves"][-1].T)) < 0.03
    for lam, want in ((-1.5, 0), (-0.9, 1), (0.0, 0)):                # 圖 10.3
        hits = [q for q in zeros(ex10(lam), np.linspace(0.05, 1.3, 40), Ray((-1, 0), (-1, 0), (0, 1)), tmax=200.0) if q[1] == "stable"]
        assert len(hits) == want, (lam, hits)
    p = exer8_loop()
    assert np.max(np.abs(p[:, 1] ** 2 - p[:, 0] ** 2 - 2 / 3 * p[:, 0] ** 3)) < 1e-12 and abs(p[:, 0].min() + 1.5) < 1e-3
    stamp("同宿")
    # ---- 9. 習題 10.10
    rows = exer10_table()
    n_at = {round(float(v[0]), 2): (int(v[1]), int(v[2])) for v in rows}
    assert n_at[-0.9] == (1, 1) and n_at[-0.85] == (1, 1) and n_at[-0.79] == (0, 2) and n_at[-0.76] == (0, 2) and n_at[-0.74] == (0, 0)     # λ = −0.9 三個環
    assert max(2 * v + w for v, w in n_at.values()) == 3
    assert abs(R_out(1e-9) - 0.8) < 1e-6 and abs(R_in(-1e-9) - 0.8) < 1e-6 and abs(R_in(-0.24999) - 1) < 1e-3
    r_ = R_min()
    assert abs(r_["R"] - 0.75226) < 2e-5 and abs(r_["h"] - 0.089) < 0.002
    # 一階預測 vs ε = 0.1：λ = −0.9
    h_in = brentq(lambda h: R_in(h) - 0.9, -0.2499, -1e-6)
    h_out = brentq(lambda h: R_out(h) - 0.9, 0.5, 2.0)
    row = [v for v in rows if abs(v[0] + 0.9) < 1e-9][0]
    assert abs(H_duff(1 + row[3], 0) - h_in) < 0.02 and abs(H_duff(0, row[5]) - h_out) < 0.05, (H_duff(1 + row[3], 0), h_in, H_duff(0, row[5]), h_out)
    stamp("習題 10.10")
    # ---- 10. 受迫 Duffing：Γc 與第 9 章
    DP = _dp()
    assert abs(Gamma_c() - DP.melnikov()) < 1e-12 and abs(Gamma_c_quad() - Gamma_c()) < 1e-7
    assert _near(Gamma_c(), 0.26162, 1e-5)
    t = tangency_table()
    Ta = DP.first_tangency()
    assert abs(t["Gt"][0] - Ta["G_fine"]) < 3e-5 and _near(t["Gt"][0], 0.26353, 3e-5), (t["Gt"], Ta["G_fine"])
    assert np.all(np.diff(t["pct"]) < 0) and all(3.4 < t["pct"][i] / t["pct"][i + 1] < 4.6 for i in range(3)), t["pct"]      # 每減半，差距變四分之一
    pk = f_at_peak()
    assert abs(t["slope"] + I_om() / pk["f"]) / (I_om() / pk["f"]) < 0.05, (t["slope"], I_om() / pk["f"])     # d ≈ M/|f|
    assert abs(float(M_duffing(pk["t0"], Gamma_c()))) < 1e-12 and float(M_duffing(pk["t0"], 0.2)) < 0 < float(M_duffing(pk["t0"], 0.3))
    assert gap_k(0.26)[0] > 0 > gap_k(0.27)[0]                         # 第 9 章的 Γ = 0.26 不交、0.27 相交
    Lf = lobe_frames()
    assert Lf["Wu"].shape == (5, 800, 2) and Lf["Ws"].shape == (5, 800, 2)
    stamp("受迫 Duffing")
    assert len(card_values()) == len(_PARTS)
    assert len(fig101_cycles()) == 2 and len(center_orbits()["sym"]) == 3 and len(exer10_cycles(-0.9)) == 3 and len(exer10_cycles(-0.78)) == 2
    A = manifold_arcs(ex10(-0.9), (0, 0))
    assert len(A["Wu"]) == 2 and len(prog10f(0.0)) > 100
    stamp("card_values")
    tx = verify_book_text()
    if tx is not None:
        assert all(tx.values()), [k for k, v_ in tx.items() if not v_]
    print(f"ds_lcbif 全部驗證通過（{time.perf_counter() - t0:.1f} 秒）")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
