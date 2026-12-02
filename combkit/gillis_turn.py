"""
gillis_turn.py（由 gillis_walk 的 codes\\utils\\gillis.py 同步） —— Gillis (1960)〈A random walk problem〉的數學模組（純 Python：fractions、numpy、mpmath）。

（本檔的相對路徑以 manim\\projects\\gillis_walk\\codes 為基準。）
講義 notes/gillis_導讀.tex 與動畫 G01… 的每個數字都從這裡來；`python -X utf8 utils/gillis.py` 跑 check()
（每個數字至少兩種算法，並和 sage_check/gillis_sage.json 的 SageMath 結果對照），最後印「全部驗證通過」。

走法：方格上每步必須左轉或右轉（不可直走、不可回頭），右轉機率 p = (1+a)/2、左轉 q = (1-a)/2；
第 1 步的方向四個各 1/4。A_r = 第 r 步在原點的機率（A_0 = 1）。a 就是論文的 α。

方向的編號：DIRS = 東、北、西、南（逆時針，索引 0–3；右轉＝索引 −1）。論文的 C1–C4 是東、西、北、南（PAPER = [0, 2, 1, 3]）。

    exact_A(a, rmax)            暴力列舉（精確分數）的 A_0…A_rmax
    first_return(a, rmax)       第一次回到原點在第 r 步的機率 F_r（精確分數，暴力列舉）
    renewal_F(A)                由 U = 1/(1 − F) 從 A 反解 F（續生方程式）
    float_A(a, rmax)            浮點動態規劃（numpy 陣列）的 A_r 與 E|X_r|²（大 r 用）
    q_poly(n, a)                a^n P_n(β)（β = (a + 1/a)/2），a 的多項式；a = 0 也能算
    eq1(a, n)                   式 (1) 的 A_4n（精確分數；a = ±1 時取極限 1）
    A4(a)                       (1 + 3a²)/4：第 4 步回家＝走完一個單位正方形
    a0_formula(n)               a = 0：A_4n = (C(2n,n)/4^n)²（兩條獨立的一維走路）
    kappa(a)                    (1 − a²)/(1 + a²)：有記憶時擴散變慢的倍數
    signs_corr(a, kmax)         相鄰同軸步的符號相關 −a²：精確列舉 vs 公式
    G_solve(t1, t2, z, a)       解 4 元一次方程（矩陣）得 G_1…G_4（數值）
    G1_eq9(t1, t2, z, a)        式 (9) 的 G_1（補上原文漏印的 cos θ2；as_printed=True 照原文）
    H_eq10(t1, t2, z, a)        式 (10) 的 H
    R_quad(z, a, M)             式 (7)：H 在 M×M 格點上的平均（週期函數，梯形法指數收斂）
    R_lines(z, a)               式 (11) 的 7 行，逐行數值（應全相等）
    R_series(z, a, nmax)        Σ A_r z^r 用式 (1)
    R_ellipk(z, a)              閉式：[−a² + (1 − a⁴z⁴)/(1 − a²z⁴)·(2/π)K(k)]/(1 − a²)，k = (1 − a²)z²/(1 − a²z⁴)
    nicholson(n, nu)            (1/2π)∫P_n(1 + 2ν²cos²θ)dθ 與 [P_n(√(1+ν²))]²
    addition(n, th, ph)         Legendre 加法定理在兩角相等時：P_n(cos θ)² = (1/π)∫P_n(cos²θ + sin²θ cos φ)dφ
    darboux(n, a)               式 (12) 的比值 P_n(β) / 漸近式
    asym13(n, a)                式 (13) 兩個漸近式與 A_4n 的比值
    monte_carlo(a, nwalk, r, seed)   模擬路徑（動畫用）與 A_4、A_8 的估計
    dist(a, r)                  第 r 步的位置分布 {(x, y): 機率}（熱度格用）
    turn_path(a, r, seed, d0)   一條路徑：格點、每次左右轉、每步方向（走路者動畫用）
    return_paths(r, d0)         第 r 步剛好回原點的所有轉彎序列（r = 8 有 18 條）
    return_prob(a, r)           由 return_paths 加總的 A_r（第三種算法）
    summary()                   講義與動畫用的數字總表
    check()                     全部驗證

  G09–G12 補充（第二輪；檔案後段「G09–G12 補充」一節）：
    srw_dist(m)、srw_A(n)       二維醉漢 m 步的分布（精確）、第 2n 步在原點（多項式係數和）
    rot45(cell)                 (x, y) ↦ ((x+y)/2, (x−y)/2)：α=0 的轉彎走路 → 醉漢
    cos_moment(j)、geom_avg(A, B)   ⟨cos^{2j}θ⟩ = C(2j,j)/4^j；⟨1/(A − B cos θ)⟩ 的幾何級數證明
    U_series(a, N)、renewal4(U) A_4n 陣列與 4 的倍數的續生反解（由 notes/make_figs.py 搬來）
    survival(a, rs)、trunc_mean(a, R)   Pr(T > r)；E[min(T, R)]（T = 第一次回家）
    nbw_float / nbw_M2 / nbw_A / nbw_exact   不可回頭、可直走（三方向各 1/3）的走路
    turn3_exact / turn3_M2 / turn3_A   三維必須轉 90° 的走路 A_r（三種算法）、E|X_r|² = r
    turn3_U_grid / turn3_U_integral / turn3_return   U(z)、U(1)、回家機率（常數 TURN3_U、TURN3_C）
    srw3_return()               Pólya 三維醉漢回家機率 0.340537（Bessel 積分 vs Watson；常數 SRW3_U）
    crossover_limit(x)、crossover_table、eq1_mp、crossover_err   α → 1 的交叉曲線 𝒜(x)（本講義補充，原文沒有）
    slow_check()                三維常數的慢速核對（約 3 分鐘；`python -X utf8 utils/gillis.py --slow`）
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as F
from math import comb, pi
from pathlib import Path

import mpmath as mp
import numpy as np

DIRS = [(1, 0), (0, 1), (-1, 0), (0, -1)]          # 東、北、西、南
PAPER = [0, 2, 1, 3]                                # 論文 C1..C4 = 東、西、北、南
SAGE_JSON = Path(__file__).resolve().parent / "data" / "gillis_turn_sage.json"


# ---------------------------------------------------------------- 暴力列舉（精確）
def _step(st, pr, pl):
    new = {}
    for (x, y, k), p in st.items():
        for kk, w in (((k - 1) % 4, pr), ((k + 1) % 4, pl)):
            dx, dy = DIRS[kk]
            key = (x + dx, y + dy, kk)
            new[key] = new.get(key, 0) + p * w
    return new


def exact_A(a, rmax):
    a = F(a)
    pr, pl = (1 + a) / 2, (1 - a) / 2
    st = {(dx, dy, k): F(1, 4) for k, (dx, dy) in enumerate(DIRS)}
    A = [F(1), F(0)]
    for _ in range(2, rmax + 1):
        st = _step(st, pr, pl)
        A.append(sum((p for (x, y, _), p in st.items() if x == 0 and y == 0), F(0)))
    return A[: rmax + 1]


def first_return(a, rmax):
    """F_r：前 r−1 步都沒回原點、第 r 步回原點的機率（回到原點的那些狀態每一步都拿掉）。"""
    a = F(a)
    pr, pl = (1 + a) / 2, (1 - a) / 2
    st = {(dx, dy, k): F(1, 4) for k, (dx, dy) in enumerate(DIRS)}
    Fr = [F(0), F(0)]
    for _ in range(2, rmax + 1):
        st = _step(st, pr, pl)
        Fr.append(sum((p for (x, y, _), p in st.items() if x == 0 and y == 0), F(0)))
        st = {key: p for key, p in st.items() if key[:2] != (0, 0)}
    return Fr[: rmax + 1]


def renewal_F(A):
    """U = 1 + F U（U_r = A_r）⇒ F_r = A_r − Σ_{j<r} F_j A_{r−j}。"""
    Fr = [0 * A[0]] * len(A)
    for r in range(1, len(A)):
        Fr[r] = A[r] - sum((Fr[j] * A[r - j] for j in range(1, r)), 0 * A[0])
    return Fr


# ---------------------------------------------------------------- 浮點動態規劃（大 r）
def float_A(a, rmax):
    """回傳 (A, M2)：A[r] = 第 r 步在原點的機率，M2[r] = E[X_r² + Y_r²]。"""
    L = rmax + 1
    n = 2 * L + 1
    P = np.zeros((4, n, n))
    pr, pl = (1 + a) / 2, (1 - a) / 2
    for k, (dx, dy) in enumerate(DIRS):
        P[k, L + dx, L + dy] = 0.25
    xs = np.arange(n) - L
    R2 = xs[:, None] ** 2 + xs[None, :] ** 2
    A, M2 = [1.0, 0.0], [0.0, 1.0]
    for _ in range(2, rmax + 1):
        Q = np.zeros_like(P)
        for k in range(4):
            for kk, w in (((k - 1) % 4, pr), ((k + 1) % 4, pl)):
                dx, dy = DIRS[kk]
                Q[kk] += w * np.roll(np.roll(P[k], dx, axis=0), dy, axis=1)
        P = Q
        S = P.sum(axis=0)
        A.append(float(S[L, L]))
        M2.append(float((S * R2).sum()))
    return A, M2


# ---------------------------------------------------------------- 式 (1)
def legendre(n, x):
    p0, p1 = F(1) if isinstance(x, F) else 1.0, x
    if n == 0:
        return p0
    for k in range(1, n):
        p0, p1 = p1, ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
    return p1


def q_poly(n, a):
    """a^n P_n(β)，β = (a + 1/a)/2。遞迴：q_{k+1} = [(2k+1)(1+a²)/2 · q_k − k a² q_{k−1}]/(k+1)。"""
    a = F(a) if not isinstance(a, float) else a
    q0, q1 = a ** 0, (1 + a * a) / 2
    if n == 0:
        return q0
    for k in range(1, n):
        q0, q1 = q1, ((2 * k + 1) * (1 + a * a) / 2 * q1 - k * a * a * q0) / (k + 1)
    return q1


def eq1(a, n):
    if n == 0:
        return F(1)
    a = F(a)
    if a * a == 1:
        return F(1)
    return (q_poly(n, a) ** 2 - a ** 4 * q_poly(n - 1, a) ** 2) / (1 - a * a)


def eq1_float(a, n):
    """浮點版（用 a^n P_n 的比例避免溢位）。"""
    if n == 0:
        return 1.0
    return (q_poly(n, float(a)) ** 2 - a ** 4 * q_poly(n - 1, float(a)) ** 2) / (1 - a * a)


def A4(a):
    a = F(a)
    return (1 + 3 * a * a) / 4


def a0_formula(n):
    return F(comb(2 * n, n), 4 ** n) ** 2


def kappa(a):
    return (1 - a * a) / (1 + a * a)


def signs_corr(a, kmax=4):
    """第 j 步與第 j+2k 步（同軸）的符號乘積期望值：精確列舉（從第 1 步起）vs (−a²)^k。"""
    a = F(a)
    pr, pl = (1 + a) / 2, (1 - a) / 2
    # 狀態：(第 1 步方向, 目前方向) → 機率
    st = {(k, k): F(1, 4) for k in range(4)}
    out = []
    for step in range(2, 2 * kmax + 2):
        new = {}
        for (k0, k), p in st.items():
            for kk, w in (((k - 1) % 4, pr), ((k + 1) % 4, pl)):
                new[(k0, kk)] = new.get((k0, kk), 0) + p * w
        st = new
        if step % 2 == 1:
            # 第 1 步與第 step 步同軸：方向 k0 與 kk 相同 → +1、相反 → −1
            e = sum((p * (1 if k0 == k else -1) for (k0, k), p in st.items()), F(0))
            out.append((e, (-a * a) ** ((step - 1) // 2)))
    return out


# ---------------------------------------------------------------- 生成函數 (8)–(10)
def _T(a):
    """C_new = z·D·T·C_old 的 T（論文的順序 C1..C4 = 東、西、北、南）。"""
    p, q = (1 + a) / 2, (1 - a) / 2
    return np.array([[0, 0, p, q],
                     [0, 0, q, p],
                     [q, p, 0, 0],
                     [p, q, 0, 0]], dtype=complex)


def G_solve(t1, t2, z, a):
    D = np.diag([np.exp(1j * t1), np.exp(-1j * t1), np.exp(1j * t2), np.exp(-1j * t2)])
    M = np.eye(4) - z * D @ _T(a)
    return np.linalg.solve(M, 0.25 * np.ones(4))


def _den(t1, t2, z, a):
    return 1 - (1 - a * a) * z * z * np.cos(t1) * np.cos(t2) - a * a * z ** 4


def G1_eq9(t1, t2, z, a, as_printed=False):
    """式 (9) 的 G_1。原文 e^{-iθ1} 那一項少了因子 cos θ2（as_printed=True 照原文印的算，會和解出來的不同）。"""
    e = np.exp
    fix = 1.0 if as_printed else np.cos(t2)
    num = (1 + z * e(1j * t1)
           + z * z * (0.25 * (1 + a) ** 2 * e(1j * (t1 + t2)) - 0.5 * (1 - a * a) * e(-1j * t1) * fix
                      + 0.25 * (1 - a) ** 2 * e(1j * (t1 - t2)))
           + 0.5 * a * z ** 3 * ((1 + a) * e(1j * t2) - (1 - a) * e(-1j * t2)))
    return num / (4 * _den(t1, t2, z, a))


def H_eq10(t1, t2, z, a):
    c1, c2 = np.cos(t1), np.cos(t2)
    num = 1 + 0.5 * z * (c1 + c2) + a * a * z * z * c1 * c2 + 0.5 * a * a * z ** 3 * (c1 + c2)
    return num / _den(t1, t2, z, a)


def R_quad(z, a, M=256):
    t = 2 * pi * np.arange(M) / M
    T1, T2 = np.meshgrid(t, t, indexing="ij")
    return float(np.real(H_eq10(T1, T2, z, a)).mean())


def R_lines(z, a, M=512, nmax=400):
    """式 (11) 的 7 行（等號連起來的 7 個式子），逐行數值。"""
    t = 2 * pi * np.arange(M) / M
    T1, T2 = np.meshgrid(t, t, indexing="ij")
    c = np.cos(T1) * np.cos(T2)
    D = 1 - (1 - a * a) * z * z * c - a * a * z ** 4
    a2, a4 = a * a, a ** 4
    pre = -a2 / (1 - a2)
    fac = (1 - a4 * z ** 4) / (1 - a2)
    c1 = np.cos(t)
    L1 = float(((1 + a2 * z * z * c) / D).mean())
    L2 = float(((-a2 + (1 - a4 * z ** 4) / D) / (1 - a2)).mean())
    L3 = pre + fac * float((((1 - a2 * z ** 4) ** 2 - z ** 4 * (1 - a2) ** 2 * c1 ** 2) ** -0.5).mean())
    xarg = np.sin(t) ** 2 + 0.5 * (a2 + 1 / a2) * c1 ** 2
    L4 = pre + fac * float(((1 - 2 * a2 * z ** 4 * xarg + a4 * z ** 8) ** -0.5).mean())
    nu = 0.5 * (a - 1 / a)
    # 第 5、6 行：Σ (a²z⁴)^n · mean P_n(x(θ))；P_n(x) 在 x > 1 時會長大，所以把 (a²z⁴)^n 併進遞迴
    def legsum(x):
        # r_k = w^k P_k(x)（把 w^k 併進遞迴，P_k 本身在 x > 1 會溢位）
        w = a2 * z ** 4
        r0, r1 = np.ones_like(x), w * x
        s = r0.mean() + r1.mean()
        for k in range(1, nmax):
            r0, r1 = r1, ((2 * k + 1) * x * w * r1 - k * w * w * r0) / (k + 1)
            s += r1.mean()
        return float(s)
    L5 = pre + fac * legsum(xarg)
    L6 = pre + fac * legsum(1 + 2 * nu * nu * c1 ** 2)
    L7 = pre + fac * sum(q_poly(n, a) ** 2 * z ** (4 * n) for n in range(nmax))   # a^{2n}P_n(β)² = q_n²
    return [L1, L2, L3, L4, L5, L6, L7]


def R_series(z, a, nmax=400):
    return sum(eq1_float(a, n) * z ** (4 * n) for n in range(nmax))


def R_ellipk(z, a):
    k = (1 - a * a) * z * z / (1 - a * a * z ** 4)
    K = mp.ellipk(k * k)                               # mpmath 的參數 m = k²
    return float((-a * a + (1 - a ** 4 * z ** 4) / (1 - a * a * z ** 4) * 2 / mp.pi * K) / (1 - a * a))


# ---------------------------------------------------------------- Legendre 工具
def nicholson(n, nu):
    lhs = mp.quad(lambda th: legendre(n, 1 + 2 * nu * nu * mp.cos(th) ** 2), [0, 2 * mp.pi]) / (2 * mp.pi)
    rhs = legendre(n, mp.sqrt(1 + nu * nu)) ** 2
    return float(lhs), float(rhs)


def addition(n, th):
    c, s = mp.cos(th), mp.sin(th)
    lhs = legendre(n, c) ** 2
    rhs = mp.quad(lambda ph: legendre(n, c * c + s * s * mp.cos(ph)), [0, mp.pi]) / mp.pi
    return float(lhs), float(rhs)


def darboux(n, a):
    b = mp.mpf(a + 1 / a) / 2
    exact = legendre(n, b)
    asy = mp.binomial(2 * n, n) / mp.mpf(4) ** n * mp.mpf(a) ** (-n) / mp.sqrt(1 - mp.mpf(a) ** 2)
    xi = -mp.log(a)
    form1 = mp.exp((n + 0.5) * xi) * mp.gamma(n + 0.5) / (mp.factorial(n) * mp.sqrt(2 * mp.pi * mp.sinh(xi)))
    return float(exact / asy), float(form1 / asy)


def asym13(n, a):
    ex = eq1_float(a, n)
    mid = (1 + a * a) / (1 - a * a) * (comb(2 * n, n) / 4 ** n) ** 2
    last = (1 + a * a) / (1 - a * a) / (pi * n)
    return ex / mid, ex / last


# ---------------------------------------------------------------- 模擬（動畫用）
def monte_carlo(a, nwalk=200000, r=8, seed=1960):
    rng = np.random.default_rng(seed)
    d = rng.integers(0, 4, nwalk)
    dirs = np.array(DIRS)
    pos = dirs[d].copy()
    path = [np.zeros((nwalk, 2), int), pos.copy()]
    for _ in range(2, r + 1):
        right = rng.random(nwalk) < (1 + a) / 2
        d = np.where(right, (d - 1) % 4, (d + 1) % 4)
        pos = pos + dirs[d]
        path.append(pos.copy())
    path = np.stack(path, axis=1)                        # (nwalk, r+1, 2)
    home = np.all(path == 0, axis=2).mean(axis=0)        # 每一步在原點的比例
    return path, home


# ---------------------------------------------------------------- 動畫用：分布、單一路徑、回家路線
def dist(a, r, tol=1e-12):
    """第 r 步的位置分布 {(x, y): 機率}（浮點 DP；r ≤ 200；小於 tol 的格點不列）。"""
    pr, pl = (1 + a) / 2, (1 - a) / 2
    st = {(dx, dy, k): 0.25 for k, (dx, dy) in enumerate(DIRS)}
    if r == 0:
        return {(0, 0): 1.0}
    for _ in range(2, r + 1):
        st = _step(st, pr, pl)
    out = {}
    for (x, y, _), p in st.items():
        out[(x, y)] = out.get((x, y), 0.0) + p
    return {k: v for k, v in out.items() if v > tol}


def turn_path(a, r, seed=1960, d0=None):
    """一條 r 步的路徑：(points, turns, dirs)。points 有 r+1 個格點（從原點起），
    turns[j] = +1 右轉／−1 左轉（第 j+2 步前的轉彎，共 r−1 個），dirs[j] = 第 j+1 步的方向索引。"""
    rng = np.random.default_rng(seed)
    d = int(rng.integers(0, 4)) if d0 is None else d0
    pts, turns, dirs = [(0, 0), DIRS[d]], [], [d]
    for _ in range(r - 1):
        right = rng.random() < (1 + a) / 2
        turns.append(1 if right else -1)
        d = (d - 1) % 4 if right else (d + 1) % 4
        dirs.append(d)
        x, y = pts[-1]
        pts.append((x + DIRS[d][0], y + DIRS[d][1]))
    return pts, turns, dirs


def return_paths(r, d0=0):
    """第 1 步往 DIRS[d0]、第 r 步剛好在原點的所有轉彎序列：list of (turns, points)。
    機率 = ¼·Σ p^{#右} q^{#左}（四個起始方向旋轉後一樣）。"""
    out = []
    for m in range(2 ** (r - 1)):
        turns = [1 if (m >> j) & 1 else -1 for j in range(r - 1)]
        d, x, y = d0, DIRS[d0][0], DIRS[d0][1]
        pts = [(0, 0), (x, y)]
        for t in turns:
            d = (d - 1) % 4 if t == 1 else (d + 1) % 4
            x, y = x + DIRS[d][0], y + DIRS[d][1]
            pts.append((x, y))
        if (x, y) == (0, 0):
            out.append((turns, pts))
    return out


def return_prob(a, r):
    """由 return_paths 加總的 A_r（精確分數；第三種算法）。"""
    a = F(a)
    p, q = (1 + a) / 2, (1 - a) / 2
    return sum((p ** turns.count(1) * q ** turns.count(-1) for turns, _ in return_paths(r)), F(0))


# ================================================================ G09–G12 補充（2026-11-19 第二輪）
# 下面是第二輪四幕（G09–G12）要用的函數；每一個的關鍵數字都在 check() 的「G09–G12 補充」段落用第二種算法 assert。
# 三維的 U(1) 與回家機率算一次要十幾秒，存成常數 TURN3_U、SRW3_U，由 slow_check() 用兩種方法重算核對（check() 不跑）。

# ---------------------------------------------------------------- G09：α = 0 就是轉 45° 的醉漢
def srw_dist(m):
    """二維簡單隨機走路（四方向各 1/4）m 步的位置分布 {(x, y): 機率}（精確分數）。"""
    st = {(0, 0): F(1)}
    for _ in range(m):
        new = {}
        for (x, y), p in st.items():
            for dx, dy in DIRS:
                key = (x + dx, y + dy)
                new[key] = new.get(key, 0) + p / 4
        st = new
    return st


def srw_A(n):
    """醉漢第 2n 步在原點：Σ_k (2n)!/(k!² (n−k)!²) / 16^n（k = 往東的步數）。"""
    f = math.factorial
    return F(sum(f(2 * n) // (f(k) ** 2 * f(n - k) ** 2) for k in range(n + 1)), 16 ** n)


def rot45(cell):
    """(x, y) ↦ ((x+y)/2, (x−y)/2)：把 α=0 轉彎走路偶數步的格點（x+y 偶數）轉 45°、縮 1/√2，變成醉漢的格點。
    對角步 (1,1)→(1,0)、(1,−1)→(0,1)、(−1,1)→(0,−1)、(−1,−1)→(−1,0)。"""
    x, y = cell
    assert (x + y) % 2 == 0, cell
    return ((x + y) // 2, (x - y) // 2)


def cos_moment(j, M=64):
    """⟨cos^{2j} θ⟩（θ 在一圈上平均）：(梯形法數值, 精確 C(2j,j)/4^j)。M > 2j 時梯形法對三角多項式是精確的。"""
    t = 2 * pi * np.arange(M) / M
    return float((np.cos(t) ** (2 * j)).mean()), F(comb(2 * j, j), 4 ** j)


def geom_avg(A, B, jmax=400):
    """⟨1/(A − B cos θ)⟩ 三種算法：(幾何級數 Σ_j A^{-1}(B/A)^{2j}⟨cos^{2j}⟩, 閉式 1/√(A²−B²), 梯形法數值)。"""
    ser = sum(F(comb(2 * j, j), 4 ** j) * (B / A) ** (2 * j) for j in range(jmax)) / A
    t = 2 * pi * np.arange(256) / 256
    return float(ser), 1 / math.sqrt(A * A - B * B), float((1 / (A - B * np.cos(t))).mean())


# ---------------------------------------------------------------- G10：第一次回家、還沒回過家、截斷平均
def U_series(a, N):
    """A_4n（n=0..N）的 numpy 陣列：q_n = a^n P_n(β) 一路遞迴，不重算；a=0 也可以（原在 notes/make_figs.py）。"""
    q = [1.0, (1 + a * a) / 2]
    for k in range(1, N):
        q.append(((2 * k + 1) * (1 + a * a) / 2 * q[k] - k * a * a * q[k - 1]) / (k + 1))
    U = [1.0] + [(q[n] ** 2 - a ** 4 * q[n - 1] ** 2) / (1 - a * a) for n in range(1, N + 1)]
    return np.array(U)


def renewal4(U):
    """只看 4 的倍數的續生方程式：U_n = Σ_{j=1..n} F_j U_{n−j}（U_0 = 1）⇒ F_4j（原在 notes/make_figs.py）。"""
    N = len(U) - 1
    Fv = np.zeros(N + 1)
    for n in range(1, N + 1):
        Fv[n] = U[n] - np.dot(Fv[1:n], U[n - 1:0:-1])
    return Fv


def _surv4(a, N):
    """S[n] = Pr(T > 4n)，n = 0..N（T = 第一次回家的步數，只取 4 的倍數）。"""
    return 1 - np.cumsum(renewal4(U_series(a, N)))


def survival(a, rs):
    """Pr(T > r) = 1 − Σ_{r' ≤ r} F_{r'}，r 取 rs 裡每一個（浮點；式 (1) ＋ 續生反解，r ≤ 4·25000 約 1 秒）。"""
    S = _surv4(a, max(rs) // 4)
    return [float(S[r // 4]) for r in rs]


def trunc_mean(a, R):
    """E[min(T, R)] = Σ_{r<R} Pr(T > r)。R → ∞ 時約 R·π(1−a²)/((1+a²) log R)（續生＋Tauberian），所以 E T = ∞。"""
    S = _surv4(a, R // 4)
    return float(S[np.arange(R) // 4].sum())


# ---------------------------------------------------------------- G11：可直走的走路（不可回頭）
def nbw_float(rmax):
    """不可回頭、可直走（3 個方向各 1/3）的走路：(A, M2)，A[r] = 第 r 步在原點的機率、M2[r] = E|X_r|²（浮點 DP）。"""
    L = rmax + 1
    n = 2 * L + 1
    P = np.zeros((4, n, n))
    for k, (dx, dy) in enumerate(DIRS):
        P[k, L + dx, L + dy] = 0.25
    xs = np.arange(n) - L
    R2 = xs[:, None] ** 2 + xs[None, :] ** 2
    A, M2 = [1.0, 0.0], [0.0, 1.0]
    for _ in range(2, rmax + 1):
        Q = np.zeros_like(P)
        for k in range(4):
            for kk in ((k - 1) % 4, k, (k + 1) % 4):
                dx, dy = DIRS[kk]
                Q[kk] += np.roll(np.roll(P[k], dx, axis=0), dy, axis=1) / 3
        P = Q
        S = P.sum(axis=0)
        A.append(float(S[L, L]))
        M2.append(float((S * R2).sum()))
    return A, M2


def nbw_M2(rmax):
    """E|X_r|²（原在 notes/make_figs.py）；閉式 2r − 1.5(1 − 3^{−r})：斜率 (1+1/3)/(1−1/3) = 2。"""
    return nbw_float(rmax)[1]


def nbw_A(rmax):
    """第 r 步在原點的機率（r = 2 是 0：不能回頭；r ≥ 4 的偶數都 > 0）；πrA_r → 1（局部 CLT，醉漢是 2）。"""
    return nbw_float(rmax)[0]


def nbw_exact(rmax):
    """同一個走法的精確分數 A_r（狀態＝位置＋方向的字典 DP；第二種算法，r ≤ 16 用）。"""
    st = {(dx, dy, k): F(1, 4) for k, (dx, dy) in enumerate(DIRS)}
    A = [F(1), F(0)]
    for _ in range(2, rmax + 1):
        new = {}
        for (x, y, k), p in st.items():
            for kk in ((k - 1) % 4, k, (k + 1) % 4):
                key = (x + DIRS[kk][0], y + DIRS[kk][1], kk)
                new[key] = new.get(key, 0) + p / 3
        st = new
        A.append(sum((p for (x, y, _), p in st.items() if x == 0 and y == 0), F(0)))
    return A[: rmax + 1]


# ---------------------------------------------------------------- G11：三維必須轉 90°（四個垂直方向各 1/4）
DIRS3 = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]   # 軸 = 索引 // 2
TURN3_C = 2 * (3 / (2 * pi)) ** 1.5      # A_r ~ C r^{-3/2}（r 偶數）：每個座標變異數 r/3 的局部 CLT，×2 是奇偶
TURN3_U = 1.3287956025                    # U(1) = Σ A_r（±2e-11）；slow_check() 用兩種方法重算（turn3_return、turn3_U_integral）
SRW3_U = 1.5163860591519780               # Watson：三維醉漢的 U(1)；srw3_return() 兩種方法


def turn3_exact(rmax):
    """精確分數 A_r（狀態＝位置＋6 個方向的字典 DP；第一種算法，r ≤ 10 用）。"""
    st = {(*d, k): F(1, 6) for k, d in enumerate(DIRS3)}
    A = [F(1), F(0)]
    for _ in range(2, rmax + 1):
        new = {}
        for (x, y, z, k), p in st.items():
            for kk, d in enumerate(DIRS3):
                if kk // 2 != k // 2:
                    key = (x + d[0], y + d[1], z + d[2], kk)
                    new[key] = new.get(key, 0) + p / 4
        st = new
        A.append(sum((p for (x, y, z, _), p in st.items() if x == y == z == 0), F(0)))
    return A[: rmax + 1]


def turn3_M2(rmax):
    """三維格子上的浮點 DP（狀態＝位置＋6 個方向）：(A, M2)。M2[r] = E|X_r|² 應恰好 = r（相鄰步的方向不相關）。rmax ≤ 40。"""
    L = rmax + 1
    n = 2 * L + 1
    P = np.zeros((6, n, n, n))
    for k, d in enumerate(DIRS3):
        P[(k, L + d[0], L + d[1], L + d[2])] = 1 / 6
    xs = (np.arange(n) - L) ** 2
    R2 = xs[:, None, None] + xs[None, :, None] + xs[None, None, :]
    A, M2 = [1.0, 0.0], [0.0, 1.0]
    for _ in range(2, rmax + 1):
        Q = np.zeros_like(P)
        for k in range(6):
            for kk, d in enumerate(DIRS3):
                if kk // 2 != k // 2:
                    Q[kk] += 0.25 * np.roll(P[k], d, axis=(0, 1, 2))
        P = Q
        S = P.sum(axis=0)
        A.append(float(S[L, L, L]))
        M2.append(float((S * R2).sum()))
    return A, M2


def turn3_A(rmax):
    """A_r，r = 0..rmax（numpy 陣列）。下一步的軸在另外兩軸中任選、正負號各半，正負號和軸的序列無關 ⇒
    給定各軸步數 (n_x, n_y, n_z)，三個座標是三條獨立的一維擲硬幣走路：
    A_r = Σ Pr(n_x, n_y, n_z) · b(n_x) b(n_y) b(n_z)，b(m) = C(m, m/2)/2^m（m 偶數）。
    Pr(各軸步數, 最後一軸) 用 O(r²) 的 DP（rmax = 1000 約 5 秒）。"""
    lg = [math.lgamma(k + 1) for k in range(rmax + 1)]
    b = np.zeros(rmax + 1)
    for m in range(0, rmax + 1, 2):
        b[m] = math.exp(lg[m] - 2 * lg[m // 2] - m * math.log(2))
    S = rmax + 2
    P = np.zeros((3, S, S))                      # P[最後一軸, n_x, n_y]，n_z = r − n_x − n_y
    P[0, 1, 0] = P[1, 0, 1] = P[2, 0, 0] = 1 / 3
    A = np.zeros(rmax + 1)
    A[0] = 1.0
    for r in range(2, rmax + 1):
        m = r + 1
        Q0 = 0.5 * (P[1, : m - 1, :m] + P[2, : m - 1, :m])
        Q1 = 0.5 * (P[0, :m, : m - 1] + P[2, :m, : m - 1])
        Q2 = 0.5 * (P[0, :m, :m] + P[1, :m, :m])
        P[0, 1:m, :m] = Q0
        P[0, 0, :m] = 0
        P[1, :m, 1:m] = Q1
        P[1, :m, 0] = 0
        P[2, :m, :m] = Q2
        if r % 2 == 0:
            h = r // 2 + 1
            ev = 2 * np.arange(h)
            nz = r - ev[:, None] - ev[None, :]
            W = np.where(nz >= 0, b[ev][:, None] * b[ev][None, :] * b[np.clip(nz, 0, rmax)], 0.0)
            A[r] = float((P[:, 0:m:2, 0:m:2].sum(axis=0) * W).sum())
    return A


def turn3_U_integral(z=1.0, dps=20):
    """U(z) = Σ A_r z^r 用傅立葉（預解式）算。6×6 → 3×3：只看各軸的 cos θ_j，轉移 Q = (J − I)/2，
    Sherman–Morrison 得 U(z) = 1/3 + (2/3)⟨1/(1 − S)⟩，S = Σ_j z c_j/(2 + z c_j)，c_j = cos θ_j（θ 在 [0, π]³ 平均）。
    1/(1−S) = ∫_0^∞ e^{−t(1−S)} dt，而 e^{tS} 對三個 θ 分解 ⇒ U(z) = 1/3 + (2/3)∫_0^∞ e^{−t} h(t)³ dt，
    h(t) = (1/π)∫_0^π exp(t z cos θ/(2 + z cos θ)) dθ（同 Watson 對三維醉漢的作法）。回傳 mpmath 數。"""
    with mp.workdps(dps):
        z = mp.mpf(z)

        def h(t):
            return mp.quad(lambda th: mp.exp(t * z * mp.cos(th) / (2 + z * mp.cos(th))),
                           [0, mp.pi / 16, mp.pi / 4, mp.pi]) / mp.pi
        I = mp.quad(lambda t: mp.exp(-t) * h(t) ** 3, [0, 1, 10, 100, 1000, 10 ** 4, mp.inf])
        return mp.mpf(1) / 3 + 2 * I / 3


def turn3_U_grid(z, M=32, full=False):
    """U(z)（z < 1）在 M³ 個等距 θ 格點上平均（週期函數，梯形法指數收斂）。
    full=False：3×3 化簡後的 1/3 + (2/3)/(1 − S)；full=True：原始 6×6 預解式 1 + 1ᵀ(I − zDT)^{-1} zD 1/6。"""
    t = 2 * pi * np.arange(M) / M
    T1, T2, T3 = np.meshgrid(t, t, t, indexing="ij")
    if not full:
        S = sum(z * np.cos(T) / (2 + z * np.cos(T)) for T in (T1, T2, T3))
        return float((1 / 3 + 2 / 3 / (1 - S)).mean())
    th = np.stack([T1.ravel(), T2.ravel(), T3.ravel()], axis=1)
    D = np.exp(1j * th @ np.array(DIRS3, float).T)                   # (M³, 6)
    T = np.array([[0.25 if kk // 2 != k // 2 else 0.0 for k in range(6)] for kk in range(6)])
    Mt = np.eye(6)[None] - z * D[:, :, None] * T[None]
    sol = np.linalg.solve(Mt, (z * D / 6)[:, :, None])[:, :, 0]
    return float(np.real(1 + sol.sum(axis=1)).mean())


def turn3_return(rmax=1000, A=None):
    """回家機率 1 − 1/U(1)，U(1) = Σ_r A_r：部分和（turn3_A 到 rmax）＋ 尾巴。
    尾巴：在 r ∈ [rmax/2, rmax] 的偶數上最小平方擬合 r^{3/2}A_r = C + D/r + E/r²，
    Σ_{r>rmax, 偶數} 用 Hurwitz ζ 精確加總。回傳 dict（U、ret、C、tail，以及 C 固定為理論值時的 U_fixC 當誤差估計）。"""
    if A is None:
        A = turn3_A(rmax)
    r = np.arange(rmax // 2, rmax + 1, 2).astype(float)
    y = r ** 1.5 * A[rmax // 2: rmax + 1: 2]
    M = np.stack([np.ones_like(r), 1 / r, 1 / r ** 2], axis=1)
    C, D, E = np.linalg.lstsq(M, y, rcond=None)[0]
    Mf = np.stack([1 / r, 1 / r ** 2], axis=1)
    Df, Ef = np.linalg.lstsq(Mf, y - TURN3_C, rcond=None)[0]
    m0 = rmax // 2 + 1                                    # 尾巴：r = 2m，m ≥ m0

    def tail(c, d, e):
        return float(c * 2 ** -1.5 * mp.zeta(1.5, m0) + d * 2 ** -2.5 * mp.zeta(2.5, m0) + e * 2 ** -3.5 * mp.zeta(3.5, m0))
    part = float(A.sum())
    U = part + tail(C, D, E)
    Uf = part + tail(TURN3_C, Df, Ef)
    return dict(U=U, ret=1 - 1 / U, C=float(C), D=float(D), tail=U - part, U_fixC=Uf, partial=part)


def srw3_return(dps=20):
    """Pólya 三維醉漢的回家機率 1 − 1/U(1)，兩種算法：(Bessel 積分 ∫_0^∞ e^{−t} I_0(t/3)³ dt,
    Watson 閉式 √6/(32π³) Γ(1/24)Γ(5/24)Γ(7/24)Γ(11/24))，回傳 (U_bessel, U_watson, 回家機率)。"""
    with mp.workdps(dps):
        ub = mp.quad(lambda t: mp.exp(-t) * mp.besseli(0, t / 3) ** 3, [0, 10, 100, 1000, 10 ** 4, mp.inf])
        uw = (mp.sqrt(6) / (32 * mp.pi ** 3) * mp.gamma(mp.mpf(1) / 24) * mp.gamma(mp.mpf(5) / 24)
              * mp.gamma(mp.mpf(7) / 24) * mp.gamma(mp.mpf(11) / 24))
        return float(ub), float(uw), float(1 - 1 / uw)


# ---------------------------------------------------------------- G12：α → 1 的交叉曲線（本講義補充，原文沒有）
def crossover_limit(x):
    """𝒜(x) = e^{−x} I_0(x/2)[I_0(x/2) + I_1(x/2)] = lim A_4n，α → 1、n(1−α²) = x 固定。
    推導：Laplace 積分 α^n P_n(β) = (1/π)∫_0^π (1 − (1−α²)(1−cos φ)/2)^n dφ → e^{−x/2} I_0(x/2)；
    (1) = [q_n² − q_{n−1}²]/(1−α²) + (1+α²) q_{n−1}² → d/dx[e^{−x}I_0²] + 2e^{−x}I_0² = 𝒜(x)。"""
    x = mp.mpf(x)
    i0, i1 = mp.besseli(0, x / 2), mp.besseli(1, x / 2)
    return float(mp.exp(-x) * i0 * (i0 + i1))


def crossover_table(alphas, xs):
    """{(a, x): (n, A_4n)}，n = round(x/(1−a²))，A_4n 用 eq1_float（n 到幾萬都行）。"""
    out = {}
    for a in alphas:
        for x in xs:
            n = int(round(x / (1 - a * a)))
            out[(a, x)] = (n, eq1_float(a, n))
    return out


def eq1_mp(a, n, dps=40):
    """式 (1) 的 mpmath 高精度版（a 可為字串，例 "0.9999"）。"""
    with mp.workdps(dps):
        a = mp.mpf(a)
        q0, q1 = mp.mpf(1), (1 + a * a) / 2
        for k in range(1, n):
            q0, q1 = q1, ((2 * k + 1) * (1 + a * a) / 2 * q1 - k * a * a * q0) / (k + 1)
        return +((q1 ** 2 - a ** 4 * q0 ** 2) / (1 - a * a)) if n > 1 else +((q1 ** 2 - a ** 4) / (1 - a * a))


def crossover_err(a, x, dps=40):
    """α = a（字串）、n = round(x/(1−a²))：回傳 (n, x_實際 = n(1−a²), [A_4n − 𝒜(x_實際)]/(1−a²))。
    誤差 ≈ c(x)(1−α²)：c(0.5,1,2,5) ≈ −0.116、−0.148、−0.135、−0.066。"""
    with mp.workdps(dps):
        d = 1 - mp.mpf(a) ** 2
        n = int(mp.nint(x / d))
        xe = n * d
        i0, i1 = mp.besseli(0, xe / 2), mp.besseli(1, xe / 2)
        lim = mp.exp(-xe) * i0 * (i0 + i1)
        return n, float(xe), float((eq1_mp(a, n, dps) - lim) / d)


# ---------------------------------------------------------------- G09–G12 的驗證（check() 呼叫；約 15 秒）
def _check_g09_g12(ok, close):
    # ---- G09
    four = [F(1, 4), F(9, 64), F(25, 256), F(1225, 16384)]
    A0 = exact_A(0, 16)
    for n in range(1, 5):
        ok(srw_A(n) == a0_formula(n) == srw_dist(2 * n)[(0, 0)] == A0[4 * n] == four[n - 1],
           f"G09：A_{4 * n}(α=0)={four[n - 1]}＝醉漢多項式和＝醉漢分布原點＝[C(2n,n)/4^n]²＝暴力列舉")
    for m in (4, 8, 16):
        D, S = dist(0, 2 * m, tol=0), srw_dist(m)
        ok(len(D) == len(S) and all(abs(p - float(S[rot45(c)])) < 1e-15 for c, p in D.items()),
           f"G09：dist(0,{2 * m}) 轉 45° 後與醉漢 {m} 步的分布逐格相等（{len(S)} 格）")
    ok(sum(p * (x * x + y * y) for (x, y), p in srw_dist(8).items()) == 8, "G11：醉漢 E|X_r|²=r（斜率 1，r=8 精確）")
    for j, e in zip(range(1, 5), (F(1, 2), F(3, 8), F(5, 16), F(35, 128))):
        num, ex = cos_moment(j)
        ok(ex == e and abs(num - float(e)) < 1e-15, f"G09：⟨cos^{2 * j}θ⟩={e}（梯形法＝C(2j,j)/4^j）")
    g = geom_avg(1.0, 0.6)
    ok(all(abs(v - 1.25) < 1e-12 for v in g), "G09：⟨1/(1−0.6cosθ)⟩=1.25（幾何級數＝閉式＝數值）")
    # ---- G10
    third = F(1, 3)
    p, q = (1 + third) / 2, (1 - third) / 2
    rp = return_paths(8)
    early = [t for t, pts in rp if pts[4] == (0, 0)]
    late = [t for t, pts in rp if pts[4] != (0, 0)]

    def pr(ts):
        return sum((p ** t.count(1) * q ** t.count(-1) for t in ts), F(0))
    Fr = first_return(third, 16)
    ok(len(early) == 8 and len(late) == 10 and pr(early) == F(81, 729) == A4(third) ** 2 and pr(late) == F(52, 729) == Fr[8],
       "G10：A_8 的 18 條路線＝第 4 步在家的 8 條（81/729=A_4²）＋第一次回家的 10 條（52/729=F_8）")
    ok(Fr[4::4] == [third, F(52, 729), F(2372, 59049), F(42860, 1594323)] == renewal_F(exact_A(third, 16))[4::4],
       "G10：α=1/3 的 F_4、F_8、F_12、F_16（暴力列舉＝續生反解）")
    rs = [4, 16, 100, 1000, 100000]
    sv = survival(0.0, rs)
    ok([f"{v:.3f}" for v in sv] == ["0.750", "0.600", "0.456", "0.346", "0.231"], f"G10：α=0 還沒回過家 {[round(v, 3) for v in sv]}")
    sv5 = survival(0.5, rs)
    ok([f"{v:.3f}" for v in sv5] == ["0.562", "0.444", "0.324", "0.236", "0.151"], f"G10：α=0.5 還沒回過家 {[round(v, 3) for v in sv5]}")
    ok(round(trunc_mean(0.0, 10 ** 5)) == 25071 and round(trunc_mean(0.5, 10 ** 5)) == 16539, "G10：E[min(T,10^5)]≈25071（α=0）、16539（α=0.5）")
    for a in (F(0), F(1, 2)):
        Fe = first_return(a, 24)
        s24 = survival(float(a), list(range(25)))
        ok(all(abs(s24[r] - (1 - float(sum(Fe[: r + 1])))) < 1e-12 for r in range(25)), f"G10：a={a} survival＝1−Σ 暴力列舉 F（r≤24）")
    Ff = renewal_F(float_A(0.5, 160)[0])
    s160 = survival(0.5, list(range(161)))
    ok(all(abs(s160[r] - (1 - sum(Ff[: r + 1]))) < 1e-9 for r in range(161)), "G10：survival＝浮點 DP＋續生反解（r≤160）")
    R = 160
    alt = sum(r * Ff[r] for r in range(R)) + R * (1 - sum(Ff[:R]))          # E min(T,R) = Σ r F_r + R Pr(T ≥ R)
    ok(abs(trunc_mean(0.5, R) - alt) < 1e-9, "G10：trunc_mean＝Σ_{r<R} r F_r + R·Pr(T≥R)")
    for a, lo, hi in ((0.5, 1.87, 1.91), (0.0, 2.50, 2.90)):
        v = [trunc_mean(a, R) * math.log(R) / R for R in (100, 1000, 10000, 100000)]
        ok(all(lo < x < hi for x in v) and (a != 0 or all(v[i] < v[i + 1] < pi for i in range(3))),
           f"G10：a={a} trunc_mean·log R/R＝{[round(x, 3) for x in v]}（→ π(1−a²)/(1+a²)={pi * kappa(a):.3f}）")
    # ---- G11：可直走
    An, M2n = nbw_float(160)
    ok(all(abs(M2n[r] - (2 * r - 1.5 * (1 - 3.0 ** -r))) < 1e-9 for r in range(161)) and abs((M2n[160] - M2n[120]) / 40 - 2) < 1e-9,
       "G11：可直走 E|X_r|²=2r−1.5(1−3^{−r})，斜率 2")
    Ne = nbw_exact(12)
    ok(all(abs(float(Ne[r]) - An[r]) < 1e-15 for r in range(13)) and Ne[2] == 0 and Ne[4] == F(2, 27) and Ne[6] == F(10, 243)
       and Ne[8] == F(26, 729) and all(Ne[r] == 0 for r in range(1, 13, 2)), "G11：可直走 A_2=0、A_4=2/27、A_6=10/243、A_8=26/729（精確＝浮點）")
    pv = [pi * r * An[r] for r in (40, 80, 160)]
    ok(pv[0] < pv[1] < pv[2] < 1 and abs(pv[2] - 1) < 0.01, f"G11：可直走 πrA_r={[round(v, 4) for v in pv]} → 1（猜 1/(πr) 對）")
    # ---- G11：三維必須轉彎
    Ae = turn3_exact(10)
    Ag, M2g = turn3_M2(24)
    Ac = turn3_A(500)
    ok(all(abs(float(Ae[r]) - Ag[r]) < 1e-15 for r in range(11)) and all(abs(Ag[r] - Ac[r]) < 1e-15 for r in range(25)),
       "G11：三維 A_r 三種算法一致（精確字典 DP、三維格點 DP、軸計數 DP）")
    ok(Ae[2] == 0 and Ae[4] == F(1, 16) and Ae[6] == F(5, 128) and Ae[8] == F(81, 4096) and Ae[10] == F(621, 32768),
       "G11：三維 A_4=1/16、A_6=5/128、A_8=81/4096、A_10=621/32768")
    ok(all(abs(M2g[r] - r) < 1e-9 for r in range(25)), "G11：三維 E|X_r|²=r（步子兩兩不相關）")
    ok(f"{100 ** 1.5 * Ac[100]:.4f}" == "0.6484" and f"{500 ** 1.5 * Ac[500]:.4f}" == "0.6575" and Ac[100] > 0 and Ac[99] == 0,
       "G11：三維 r^{3/2}A_r：r=100 為 0.6484、r=500 為 0.6575（→ C）")
    res = turn3_return(500, Ac)
    ok(abs(res["C"] - TURN3_C) < 1e-6 and abs(res["U"] - TURN3_U) < 2e-9 and abs(res["U_fixC"] - TURN3_U) < 2e-9,
       f"G11：三維 C={TURN3_C:.4f}（擬合 {res['C']:.6f}），U(1)={res['U']:.9f}，回家機率 {res['ret']:.6f}")
    ok(f"{1 - 1 / TURN3_U:.4f}" == "0.2474" and f"{TURN3_C:.4f}" == "0.6598", "G11：三維回家機率 0.2474、C=0.6598")
    ser = sum(Ac[r] * 0.6 ** r for r in range(501))
    u3, u6 = turn3_U_grid(0.6), turn3_U_grid(0.6, full=True)
    ok(abs(u3 - ser) < 1e-12 and abs(u6 - ser) < 1e-12, "G11：U(0.6)：級數＝3×3 化簡的傅立葉積分＝6×6 預解式")
    with mp.workdps(30):
        uw = (mp.sqrt(6) / (32 * mp.pi ** 3) * mp.gamma(mp.mpf(1) / 24) * mp.gamma(mp.mpf(5) / 24)
              * mp.gamma(mp.mpf(7) / 24) * mp.gamma(mp.mpf(11) / 24))
    ok(abs(float(uw) - SRW3_U) < 1e-15 and f"{1 - 1 / SRW3_U:.6f}" == "0.340537", "G11：Pólya 三維醉漢回家機率 0.340537（Watson）")
    # ---- G12
    tab = crossover_table((0.9, 0.95, 0.99), (0.5, 1))
    want = {(0.9, 0.5): (3, "0.6460"), (0.95, 0.5): (5, "0.6974"), (0.99, 0.5): (25, "0.7022"),
            (0.9, 1): (5, "0.5018"), (0.95, 1): (10, "0.5095"), (0.99, 1): (50, "0.5155")}
    ok(all(tab[k][0] == n and f"{tab[k][1]:.4f}" == s and close(tab[k][1], float(eq1(F(str(k[0])), n)), 1e-10)
           for k, (n, s) in want.items()), "G12：塌縮表 6 個數（浮點＝精確分數）")
    lv = [crossover_limit(x) for x in (0.5, 1, 2, 5)]
    ok([f"{v:.4f}" for v in lv] == ["0.7033", "0.5170", "0.3138", "0.1287"] and close(crossover_limit(0), 1.0),
       "G12：𝒜(0.5,1,2,5)=0.7033、0.5170、0.3138、0.1287，𝒜(0)=1")
    with mp.workdps(30):                                   # 推導的關鍵一步：Laplace 積分
        for n, a in ((3, mp.mpf("0.7")), (10, mp.mpf("0.95"))):
            lap = mp.quad(lambda ph: ((1 + a * a) / 2 + (1 - a * a) / 2 * mp.cos(ph)) ** n, [0, mp.pi]) / mp.pi
            ok(abs(lap - q_poly(n, float(a))) < 1e-12, f"G12：Laplace 積分 α^nP_n(β)=(1/π)∫((1+α²)/2+(1−α²)/2·cosφ)^n dφ（n={n}）")
    ers = {a: [crossover_err(a, x) for x in (0.5, 1, 2, 5)] for a in ("0.999", "0.9999")}
    d3, d4 = 1 - 0.999 ** 2, 1 - 0.9999 ** 2
    ok(all(abs(e3[2] - e4[2]) < 0.01 * abs(e4[2]) for e3, e4 in zip(ers["0.999"], ers["0.9999"]))
       and max(abs(e[2]) * d3 for e in ers["0.999"]) < 3e-4 and max(abs(e[2]) * d4 for e in ers["0.9999"]) < 3e-5,
       f"G12：式 (1) − 𝒜 ≈ c(x)(1−α²)，c={[round(e[2], 3) for e in ers['0.9999']]}；α=0.999 差 <3e-4、0.9999 差 <3e-5")
    xs = np.linspace(3.0, 3.8, 801)
    fx = [pi * x / 2 * crossover_limit(x) for x in xs]
    i = int(np.argmax(fx))
    ok(f"{fx[i]:.4f}" == "1.0167" and f"{xs[i]:.2f}" == "3.40", f"G12：(πx/2)𝒜(x) 最大 {fx[i]:.5f}，在 x={xs[i]:.3f}")
    ok(abs(pi * 1000 / 2 * crossover_limit(1000) - 1) < 1e-6, "G12：x→∞ 時 𝒜(x) ~ 2/(πx)＝(13)")
    ok(all(abs((pi * x / 2 * crossover_limit(x) - 1) * 8 * x * x - 1) < 0.02 for x in (300, 1000)),
       "G12：衝過頭 (πx/2)𝒜(x) − 1 ≈ 1/(8x²)")
    U9 = U_series(0.9, 20000)
    rat = pi * np.arange(1, 20001) * U9[1:] / ((1 + 0.81) / (1 - 0.81))
    above = np.nonzero(rat > 1)[0] + 1
    ok(f"{rat[25]:.4f}" == "1.0080" and f"{rat.max():.4f}" == "1.0151" and int(np.argmax(rat)) + 1 == 16
       and above[0] == 11 and above[-1] == 122 and len(above) == 112,
       "G12：α=0.9 πnA_4n/(13)：n=26 為 1.0080，最大 1.0151（n=16），只在 11≤n≤122 大於 1")
    for a in (0.5, 0.9):
        Ua = U_series(a, 20000)
        rr = pi * 20000 * Ua[20000] / ((1 + a * a) / (1 - a * a))
        ok(abs(20000 * (1 - rr) / (kappa(a) / 4) - 1) < 0.02, f"G12：a={a} 有限 n 修正 ≈ −κ/(4n)（n=20000）")
    if SAGE_JSON.exists():
        sj = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        ok(all(sj.get(k) is True for k in ("crossover_laplace", "crossover_derivative", "crossover_numeric"))
           and abs(float(sj["crossover_value_x1"]) - crossover_limit(1)) < 1e-15,
           "G12：Sage（Laplace 積分、差分→導數、300 位數值、𝒜(1)=0.5169674352096352）")


def slow_check():
    """三維常數的慢速核對（約 3 分鐘；check() 不跑）：TURN3_U 用兩種方法、SRW3_U 用兩種方法。"""
    A = turn3_A(1000)
    res = turn3_return(1000, A)
    ui = float(turn3_U_integral(1.0, 20))
    print(f"turn3：部分和＋尾巴 U={res['U']:.13f}（C 固定 {res['U_fixC']:.13f}），積分 U={ui:.13f}")
    assert abs(res["U"] - ui) < 5e-11 and abs(res["U_fixC"] - ui) < 5e-11 and abs(ui - TURN3_U) < 1e-10
    ub, uw, ret = srw3_return()
    print(f"srw3：Bessel 積分 U={ub:.15f}，Watson U={uw:.15f}，回家 {ret:.10f}")
    assert abs(ub - uw) < 1e-11 and abs(uw - SRW3_U) < 1e-15
    print("三維常數核對通過")


# ---------------------------------------------------------------- 總表
def summary():
    third = F(1, 3)
    A = exact_A(third, 24)
    return dict(
        A4_third=A[4], A8_third=A[8], A12_third=A[12],
        A4_alpha0=a0_formula(1), A8_alpha0=a0_formula(2),
        kappa_half=kappa(0.5), kappa_third=kappa(1 / 3),
        R_half_09=R_ellipk(0.9, 0.5),
    )


# ---------------------------------------------------------------- 驗證
def check(verbose=True):
    msgs = []

    def ok(cond, msg):
        assert cond, msg
        msgs.append(msg)

    def close(x, y, tol=1e-10):
        return abs(x - y) <= tol * max(1.0, abs(y))

    alphas = [F(1, 3), F(-2, 5), F(3, 4), F(0), F(1, 2), F(-1, 7)]
    # 式 (1)：暴力列舉 vs 公式（精確）；r ≢ 0 (mod 4) 時 0
    for a in alphas:
        A = exact_A(a, 28)
        ok(all(A[r] == 0 for r in range(1, 29) if r % 4), f"a={a}：r≢0 (mod 4) 時 A_r=0")
        ok(all(A[4 * n] == eq1(a, n) for n in range(0, 8)), f"a={a}：式 (1) n=0..7 與暴力列舉的分數完全相同")
        ok(A[4] == A4(a), f"a={a}：A_4=(1+3a²)/4={A4(a)}")
    ok(exact_A(F(1, 3), 8)[8] == F(133, 729), "a=1/3：A_8=133/729")
    ok(all(eq1(0, n) == a0_formula(n) for n in range(8)), "a=0：式 (1) 的極限＝(C(2n,n)/4^n)²")
    ok(all(exact_A(1, 16)[4 * n] == 1 for n in range(5)) and eq1(1, 3) == 1, "a=1：每 4 步一定回家（繞單位正方形）")
    # a → 1 的極限
    ok(all(abs(float(eq1(F(999999, 1000000), n)) - 1) < 1e-4 * n * n for n in range(1, 6)), "a→1：式 (1) → 1")
    # 偶函數
    ok(all(eq1(F(2, 5), n) == eq1(F(-2, 5), n) for n in range(8)), "式 (1) 是 a 的偶函數")
    # 續生（有方向記憶也能用）：F 的暴力列舉 = 從 A 反解
    for a in (F(1, 3), F(0), F(-1, 2)):
        Fb, Fr = first_return(a, 24), renewal_F(exact_A(a, 24))
        ok(Fb == Fr, f"a={a}：第一次回家的機率 F_r，暴力列舉＝續生方程式反解（r≤24）")
    # 符號相關 −a²
    for a in (F(1, 3), F(-3, 5), F(0)):
        ok(all(e == f for e, f in signs_corr(a, 4)), f"a={a}：同軸第 k 個步子的符號相關＝(−a²)^k")
    # 浮點 DP vs 精確、式 (1) 浮點；擴散係數 κ
    for a in (0.5, -0.3):
        Af, M2 = float_A(a, 160)
        Ae = exact_A(F(a).limit_denominator(100), 20)
        ok(all(close(Af[r], float(Ae[r]), 1e-12) for r in range(21)), f"a={a}：浮點 DP 與精確分數一致（r≤20）")
        ok(all(close(Af[4 * n], eq1_float(a, n), 1e-9) for n in range(1, 41)), f"a={a}：浮點 DP 與式 (1) 一致（r≤160）")
        slope = (M2[160] - M2[120]) / 40
        ok(abs(slope - kappa(a)) < 1e-9, f"a={a}：E|X_r|² 的斜率＝κ=(1−a²)/(1+a²)={kappa(a):.6f}")
    # 4 元方程 → (9)、(10)
    rng = np.random.default_rng(7)
    for _ in range(12):
        t1, t2 = rng.uniform(0, 2 * pi, 2)
        z, a = rng.uniform(0.1, 0.9), rng.uniform(-0.9, 0.9)
        G = G_solve(t1, t2, z, a)
        ok(abs(G[0] - G1_eq9(t1, t2, z, a)) < 1e-12, "解 4 元方程的 G_1＝式 (9)（補上 cos θ2）")
        ok(abs(G[0] - G1_eq9(t1, t2, z, a, as_printed=True)) > 1e-6, "原文印的 (9) 少 cos θ2：和解出來的不同")
        ok(abs(G.sum() - H_eq10(t1, t2, z, a)) < 1e-12, "G_1+…+G_4＝式 (10) 的 H")
        G2 = G_solve(-t1, t2, z, -a)[0]
        ok(abs(G[1] - G2) < 1e-12, "對稱：G_2 = G_1 把 a、θ1 變號")
        Sm = G_solve(t2, t1, z, -a)
        ok(abs(G[2] - Sm[0]) < 1e-12 and abs(G[3] - Sm[1]) < 1e-12,
           "對稱（沿對角線照鏡子）：G_3、G_4 = G_1、G_2 對調 θ1、θ2 且 a 變號")
        Sp = G_solve(t2, t1, z, a)
        ok(abs(G[0] + G[1] + Sp[1] + Sp[0] - H_eq10(t1, t2, z, a)) > 1e-6,
           "原文字面的作法（G_3、G_4 = G_2、G_1 只對調 θ1、θ2）給的 H 不對")
    # (7)、(11)、閉式、級數
    for z, a in ((0.6, 0.5), (0.9, 0.5), (0.8, -0.3), (0.95, 0.2)):
        Rs = R_series(z, a)
        ok(close(R_quad(z, a), Rs, 1e-9), f"z={z}, a={a}：式 (7) 二重積分＝Σ A_r z^r")
        ok(close(R_ellipk(z, a), Rs, 1e-9), f"z={z}, a={a}：橢圓積分閉式＝Σ A_r z^r")
        L = R_lines(z, a)
        ok(all(close(v, Rs, 1e-8) for v in L), f"z={z}, a={a}：式 (11) 的 7 行數值全相等")
    # 奇數部分積分為 0
    ok(abs(R_quad(0.7, 0.4) - float(np.mean([(1 + 0.16 * 0.49 * np.cos(u) * np.cos(v)) / _den(u, v, 0.7, 0.4)
                                            for u in 2 * pi * np.arange(64) / 64 for v in 2 * pi * np.arange(64) / 64]))) < 1e-12,
       "H 的奇數部分積分為 0")
    # Nicholson、加法定理
    for n in range(0, 7):
        for nu in (0.3, 1.0, 2.5):
            l, r = nicholson(n, nu)
            ok(close(l, r, 1e-10), f"Nicholson n={n}, ν={nu}")
        l, r = addition(n, 0.7)
        ok(close(l, r, 1e-10), f"加法定理兩角相等 n={n}")
    ok(close(math.sqrt(1 + (0.5 * (0.4 - 2.5)) ** 2), 0.5 * (0.4 + 2.5)), "√(1+ν²)=β")
    # Darboux (12)、(13)
    for a in (0.5, 0.2):
        r1, r2 = darboux(400, a)
        ok(abs(r1 - 1) < 2e-3 and abs(r2 - 1) < 1e-12, f"a={a}：(12) Darboux 比值→1，兩種寫法相同")
    rat = [asym13(n, 0.5)[1] for n in (50, 200, 800)]
    ok([round(x, 5) for x in rat] == [0.99704, 0.99925, 0.99981], f"(13) a=0.5 比值 {rat}")
    # 常返：部分和 ~ (1+a²)/((1−a²)π) log N
    a = 0.5
    S = [sum(eq1_float(a, n) for n in range(1, N + 1)) for N in (1000, 2000)]
    ok(abs((S[1] - S[0]) / math.log(2) - (1 + a * a) / (1 - a * a) / pi) < 2e-3, "Σ A_4n 每加倍 N 多 (1+a²)/((1−a²)π)·log 2（發散）")
    ok(math.isinf(float(mp.ellipk(1))), "z=1：k=1，K 發散 ⇒ R(1)=∞ ⇒ 常返")
    # 模擬
    _, home = monte_carlo(1 / 3, 400000, 8)
    ok(abs(home[4] - 1 / 3) < 4e-3 and abs(home[8] - 133 / 729) < 4e-3, f"模擬 a=1/3：A_4≈{home[4]:.4f}、A_8≈{home[8]:.4f}")
    # 動畫用函數
    for a in (F(1, 3), F(1, 2)):
        ok(all(return_prob(a, r) == exact_A(a, r)[r] for r in (4, 8, 12)), f"a={a}：回家路線逐條加總＝暴力列舉（r=4,8,12）")
    ok(len(return_paths(4)) == 2 and len(return_paths(8)) == 18, "回家路線條數：r=4 有 2 條、r=8 有 18 條")
    ok(all(abs(sum(dist(0.5, r).values()) - 1) < 1e-9 and abs(dist(0.5, r).get((0, 0), 0) - eq1_float(0.5, r // 4)) < 1e-12
           for r in (4, 8, 40)), "dist：總和 1、原點＝式 (1)")
    pts, turns, dirs = turn_path(0.5, 60, seed=3)
    ok(len(pts) == 61 and len(turns) == 59 and all(abs(pts[j + 1][0] - pts[j][0]) + abs(pts[j + 1][1] - pts[j][1]) == 1 for j in range(60))
       and all((dirs[j] - dirs[j + 1]) % 2 == 1 for j in range(59)), "turn_path：每步一格、每步都轉 90°")
    # G09–G12 補充
    _check_g09_g12(ok, close)
    # SageMath
    if SAGE_JSON.exists():
        sj = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        bad = [k for k, v in sj.items() if v is False]
        ok(not bad, f"SageMath 對照 {sum(v is True for v in sj.values())} 項全真")
    else:
        msgs.append("（沒有 gillis_sage.json，跳過 Sage 對照）")
    if verbose:
        print(f"{len(msgs)} 項檢查")
        print("全部驗證通過")
    return msgs


if __name__ == "__main__":
    import sys
    check()
    if "--slow" in sys.argv:
        slow_check()
