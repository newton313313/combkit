r"""
clifford_torus.py —— Clifford 環面（math_proj/clifford_torus 專案，1.225.0）：S³ ⊂ ℝ⁴ 的平環面、四維旋轉、
球極投影、Willmore 能量、Hopf 纖維，以及環面上的測地線（S³ 的螺線、環面結、三距離、計數、等角螺線 vs Clairaut）。
純 numpy＋scipy。發光渲染另用 combkit.attractor3d.render。

— 環面 —
    X(θ1, θ2) = (cosθ1, sinθ1, cosθ2, sinθ2)/√2                 （η = π/4；一般 η：(cosη e^{iθ1}, sinη e^{iθ2})）
    stereo(X) = (x, y, z)/(1 − w)                              從北極 (0,0,0,1) 投影到 w = 0
    R4(α, β)  = (x,w) 平面轉 α、(y,z) 平面轉 β                  α = β：雙旋轉；α = β = π/2 把兩族座標圓互換（內外翻轉）
    fiber(c, η) = θ1 − θ2 = c 的大圓（Hopf 纖維）

check_torus()：
    [1] |X| = 1、內蘊度量 ½(dθ1² + dθ2²)（平的）、ΔX + 2X = 0（S³ 裡的極小曲面，Takahashi）
    [2] 投影是 R = √2、r = 1 的旋轉環面（√2 : 1）
    [3] Willmore 能量 ∫H² dA = 2π²、∫K dA = 0（頻譜微分 + 梯形，週期函數指數收斂）；四維旋轉後（Dupin 環面）不變
    [4] 旋轉環面 W(a) = π² a²/√(a² − 1)，a = R/r，最小值在 a = √2
    [5] Hopf 纖維投影成平面圓、半徑 √2（Villarceau 圓）、任兩條的環繞數 = 1
    [6] 旋轉 α 時，曲面在 α = π/4 恰好通過北極（投影跑到無窮遠）——內外翻轉一定要經過 ∞

— 測地線 —
度量 ½(dθ1² + dθ2²) 是平的，所以測地線就是 (θ1, θ2) 平面上的直線 θ(t) = θ0 + t(p, q)：
    geo(t, p, q, θ0)        t ∈ [0, 2π] 走完一圈（p, q 整數、互質時封閉）
    kappa_tau(p, q)         當作 S³ 裡的曲線：κ = |p² − q²|/(p² + q²)、τ = 2|pq|/(p² + q²)（κ² + τ² = 1）
    length(p, q)            封閉測地線長度 π√(2(p² + q²))
    windings(P)             投影後繞 z 軸、繞管子的圈數
三維的 √2 : 1 環面上用保角座標 (θ1, θ2)：度量 ρ²(dθ1² + dθ2²)，ρ = 1/(√2 − sin θ2)
    lox(ψ, S)               S³ 測地線的投影（和緯線夾角恆為 ψ 的等角螺線），三維弧長 S
    r3_geodesic(ψ, S)       三維環面自己的測地線（Clairaut：ρ cos ψ = 常數），從外赤道 θ2 = π/2 出發

check() = check_torus() + check_geodesics()（python -m combkit.clifford_torus）
"""
from math import gcd

import numpy as np
from scipy.integrate import solve_ivp

S2 = np.sqrt(2.0)


# ---------------------------------------------------------------- 幾何
def X4(t1, t2, eta=np.pi / 4):
    t1, t2 = np.broadcast_arrays(np.asarray(t1, float), np.asarray(t2, float))
    a, b = np.cos(eta), np.sin(eta)
    return np.stack([a * np.cos(t1), a * np.sin(t1), b * np.cos(t2), b * np.sin(t2)], -1)


def R4(alpha, beta=None):
    """(x, w) 平面轉 alpha，(y, z) 平面轉 beta（預設 = alpha）。作用在列向量：X @ R4(...).T。"""
    beta = alpha if beta is None else beta
    ca, sa, cb, sb = np.cos(alpha), np.sin(alpha), np.cos(beta), np.sin(beta)
    return np.array([[ca, 0, 0, -sa],
                     [0, cb, -sb, 0],
                     [0, sb, cb, 0],
                     [sa, 0, 0, ca]])


def stereo(X):
    X = np.asarray(X)
    return X[..., :3] / (1 - X[..., 3:4])


def fiber(c, t, eta=np.pi / 4):
    """Hopf 纖維 θ1 = t + c、θ2 = t（S³ 的大圓）。"""
    return X4(t + c, t, eta)


# ---------------------------------------------------------------- 頻譜微分與曲率
def _d(F, axis, order):
    N = F.shape[axis]
    k = np.fft.fftfreq(N, 1.0 / N)
    if order == 1 and N % 2 == 0:
        k[N // 2] = 0
    sh = [1] * F.ndim
    sh[axis] = N
    m = ((1j * k) ** order).reshape(sh)
    return np.real(np.fft.ifft(np.fft.fft(F, axis=axis) * m, axis=axis))


def curvatures(P):
    """P：(N, N, 3) 在 [0, 2π)² 等距格點上的週期曲面。回傳 (H, K, dA)（H = (k1 + k2)/2，dA 已含 (2π/N)²）。"""
    N = P.shape[0]
    Pu, Pv = _d(P, 0, 1), _d(P, 1, 1)
    Puu, Pvv, Puv = _d(P, 0, 2), _d(P, 1, 2), _d(Pu, 1, 1)
    E, F, G = (Pu * Pu).sum(-1), (Pu * Pv).sum(-1), (Pv * Pv).sum(-1)
    n = np.cross(Pu, Pv)
    J = np.linalg.norm(n, axis=-1)
    n /= J[..., None]
    L, M, Nn = (Puu * n).sum(-1), (Puv * n).sum(-1), (Pvv * n).sum(-1)
    g = E * G - F * F
    H = (E * Nn - 2 * F * M + G * L) / (2 * g)
    K = (L * Nn - M * M) / g
    return H, K, J * (2 * np.pi / N) ** 2


def willmore(P):
    H, K, dA = curvatures(P)
    return (H * H * dA).sum(), (K * dA).sum()


def grid(N):
    t = np.arange(N) * 2 * np.pi / N
    return np.meshgrid(t, t, indexing="ij")


def projected(alpha=0.0, beta=None, N=256, eta=np.pi / 4):
    T1, T2 = grid(N)
    return stereo(X4(T1, T2, eta) @ R4(alpha, beta).T)


# ---------------------------------------------------------------- 纖維
def circle_fit(P):
    """空間點 → (平面殘差, 圓殘差, 半徑, 圓心)。"""
    c = P.mean(0)
    _, _, Vt = np.linalg.svd(P - c)
    nrm = Vt[2]
    plane = np.abs((P - c) @ nrm).max()
    Q = (P - c) @ Vt[:2].T                         # 平面座標
    A = np.c_[2 * Q, np.ones(len(Q))]
    sol = np.linalg.lstsq(A, (Q ** 2).sum(1), rcond=None)[0]
    r = np.sqrt(sol[2] + sol[0] ** 2 + sol[1] ** 2)
    return plane, np.abs(np.hypot(Q[:, 0] - sol[0], Q[:, 1] - sol[1]) - r).max(), r, c + sol[:2] @ Vt[:2]


def linking(A, B):
    """兩條封閉曲線（(n, 3)，首尾相接）的 Gauss 環繞積分。"""
    dA = np.roll(A, -1, 0) - A
    dB = np.roll(B, -1, 0) - B
    mA = A + dA / 2
    mB = B + dB / 2
    r = mA[:, None] - mB[None]
    cr = np.cross(dA[:, None], dB[None])
    return (cr * r).sum(-1).__truediv__(np.linalg.norm(r, axis=-1) ** 3).sum() / (4 * np.pi)


# ---------------------------------------------------------------- 核對
def check_torus(out=None):
    lines = []
    say = lambda s: (print(s), lines.append(s))
    T1, T2 = grid(128)
    X = X4(T1, T2)
    # [1]
    e_sph = np.abs(np.linalg.norm(X, axis=-1) - 1).max()
    Xu, Xv = _d(X, 0, 1), _d(X, 1, 1)
    E, F, G = (Xu * Xu).sum(-1), (Xu * Xv).sum(-1), (Xv * Xv).sum(-1)
    e_met = max(np.abs(E - 0.5).max(), np.abs(F).max(), np.abs(G - 0.5).max())
    lap = 2 * (_d(X, 0, 2) + _d(X, 1, 2))          # Laplace–Beltrami（度量 ½I）
    e_min = np.abs(lap + 2 * X).max()
    say(f"[1] max||X| − 1| = {e_sph:.1e}；度量 − ½I 的最大誤差 = {e_met:.1e}（內蘊平坦，K = 0）；max|ΔX + 2X| = {e_min:.1e}（S³ 裡的極小曲面）")
    assert e_sph < 1e-14 and e_met < 1e-13 and e_min < 1e-11
    # [2]
    P = stereo(X)
    rho, z = np.hypot(P[..., 0], P[..., 1]), P[..., 2]
    e_tor = np.abs((rho - S2) ** 2 + z ** 2 - 1).max()
    say(f"[2] 投影：ρ ∈ [{rho.min():.12f}, {rho.max():.12f}] = [√2 − 1, √2 + 1]；max|(ρ − √2)² + z² − 1| = {e_tor:.1e} ⇒ R = √2、r = 1，R/r = √2")
    assert e_tor < 1e-13 and abs(rho.min() - (S2 - 1)) < 1e-12 and abs(rho.max() - (S2 + 1)) < 1e-12
    # [3]
    target = 2 * np.pi ** 2
    say(f"[3] 2π² = {target:.12f}")
    for a, b, N in ((0.0, 0.0, 128), (0.3, 0.0, 256), (0.5, 0.0, 512), (0.5, 0.5, 512), (1.2, 0.0, 512), (0.3, 1.0, 512)):
        W, KA = willmore(projected(a, b, N))
        Pm = projected(a, b, N)
        say(f"    α = {a:.1f}, β = {b:.1f}（N = {N}）：∫H² dA = {W:.12f}（差 {W - target:+.1e}），∫K dA = {KA:+.1e}，"
            f"max|P| = {np.linalg.norm(Pm, axis=-1).max():.2f}")
        assert abs(W - target) < 1e-8 and abs(KA) < 1e-8
    # [4]
    say("[4] 旋轉環面 W(a)（a = R/r）：數值 vs π²a²/√(a² − 1)")
    for a_ in (1.2, S2, 2.0, 3.0):
        u, v = grid(256)
        Pt = np.stack([(a_ + np.cos(v)) * np.cos(u), (a_ + np.cos(v)) * np.sin(u), np.sin(v)], -1)
        W, _ = willmore(Pt)
        th = np.pi ** 2 * a_ ** 2 / np.sqrt(a_ ** 2 - 1)
        say(f"    a = {a_:.6f}: {W:.10f}  公式 {th:.10f}  W/π² = {W / np.pi ** 2:.6f}")
        assert abs(W - th) < 1e-8
    aa = np.linspace(1.05, 4, 200001)
    amin = aa[np.argmin(aa ** 2 / np.sqrt(aa ** 2 - 1))]
    say(f"    W(a) 的最小值在 a = {amin:.5f}（√2 = {S2:.5f}），最小值 2π²")
    assert abs(amin - S2) < 1e-4
    # [5]
    t = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    rs = []
    for c in np.linspace(0, 2 * np.pi, 7, endpoint=False):
        Pf = stereo(fiber(c, t))
        pl, ci, r, cen = circle_fit(Pf)
        rs.append(r)
        assert pl < 1e-12 and ci < 1e-12 and abs((np.hypot(Pf[:, 0], Pf[:, 1]) - S2) ** 2 + Pf[:, 2] ** 2 - 1).max() < 1e-12
    say(f"[5] Hopf 纖維的投影：平面圓（殘差 < 1e-12）、在環面上、半徑 = {np.mean(rs):.12f}（= √2 = R，Villarceau 圓）")
    assert np.abs(np.array(rs) - S2).max() < 1e-12
    t = np.linspace(0, 2 * np.pi, 1500, endpoint=False)
    lk = [linking(stereo(fiber(0.0, t)), stereo(fiber(c, t, e))) for c, e in ((1.0, np.pi / 4), (2.5, np.pi / 4), (0.7, np.pi / 8), (2.0, 3 * np.pi / 8))]
    say(f"[5] 任兩條纖維的環繞數（Gauss 積分）：{', '.join(f'{v:+.6f}' for v in lk)}")
    assert all(abs(abs(v) - 1) < 1e-3 for v in lk)
    # [6]
    T1, T2 = grid(400)
    X = X4(T1, T2)
    pole = np.array([0, 0, 0, 1.0])
    for a in (0.0, np.pi / 8, np.pi / 4 - 0.05, np.pi / 4, np.pi / 4 + 0.05, np.pi / 2):
        d = np.linalg.norm(X @ R4(a).T - pole, axis=-1).min()
        say(f"[6] α = β = {a:.4f}：曲面到北極的最短距離 {d:.2e}")
    d0 = np.linalg.norm(X @ R4(np.pi / 4).T - pole, axis=-1).min()
    assert d0 < 1e-12
    Pq = stereo(X4(T1, T2) @ R4(np.pi / 2).T)
    e_sw = np.abs((np.hypot(Pq[..., 0], Pq[..., 1]) - S2) ** 2 + Pq[..., 2] ** 2 - 1).max()
    ex = np.abs(Pq - stereo(X4(-T2 - np.pi / 2, np.pi / 2 - T1))).max()      # R4(π/2)X(θ1, θ2) = X(−θ2 − π/2, π/2 − θ1)
    say(f"[6] α = β = π/2：還是同一個 √2 : 1 環面（誤差 {e_sw:.1e}），但 R4(π/2)X(θ1, θ2) = X(−θ2 − π/2, π/2 − θ1)"
        f"（誤差 {ex:.1e}）：θ1 圓與 θ2 圓互換（經線 ↔ 緯線），兩個實心環對調")
    assert e_sw < 1e-12 and ex < 1e-12
    say("\nclifford 全部驗證通過")
    if out:
        open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")


# ================================================================ 測地線
RHO_MIN, RHO_MAX = S2 - 1, S2 + 1
PSI_STAR = np.arccos(RHO_MIN / RHO_MAX)          # = arccos(3 − 2√2)：從外赤道出發、能穿過洞的最小角度


def geo(t, p, q, th0=(0.0, 0.0), eta=np.pi / 4):
    return X4(th0[0] + p * t, th0[1] + q * t, eta)


def kappa_tau(p, q):
    s = p * p + q * q
    return abs(p * p - q * q) / s, 2 * abs(p * q) / s


def length(p, q):
    return np.pi * np.sqrt(2 * (p * p + q * q))


def shift(p, q):
    """和 (p, q) 測地線平行、距離最遠（半個間距）的那條的起點。"""
    s = p * p + q * q
    return (-np.pi * q / s, np.pi * p / s)


def frenet_s3(p, q, n=512, th0=(0.3, 1.1)):
    """頻譜微分：速率 v、S³ 裡的曲率 κ、撓率 τ（κ = 0 時 τ 回傳 None）。"""
    t = np.arange(n) * 2 * np.pi / n
    g = geo(t, p, q, th0)
    g1, g2 = _d(g, 0, 1), _d(g, 0, 2)
    v = np.linalg.norm(g1, axis=1)
    A = g2 + (v ** 2)[:, None] * g                 # S³ 的共變加速度（g2·g = −v²）
    kap = np.linalg.norm(A, axis=1) / v ** 2
    if kap.max() < 1e-10:
        return v, kap, None
    N = A / np.linalg.norm(A, axis=1)[:, None]
    Np = _d(N, 0, 1)
    DN = (Np - (Np * g).sum(1)[:, None] * g) / v[:, None]
    tau = np.linalg.norm(DN + kap[:, None] * g1 / v[:, None], axis=1)
    return v, kap, tau


def windings(P):
    P = np.vstack([P, P[:1]])
    az = np.unwrap(np.arctan2(P[:, 1], P[:, 0]))
    tb = np.unwrap(np.arctan2(P[:, 2], np.hypot(P[:, 0], P[:, 1]) - S2))
    return (az[-1] - az[0]) / (2 * np.pi), (tb[0] - tb[-1]) / (2 * np.pi)   # 繞管子的方向取 θ2 增加的方向


# ---------------------------------------------------------------- 三維環面（保角座標）
def rho(th2):
    return 1 / (S2 - np.sin(th2))


def to3(th1, th2):
    return stereo(X4(th1, th2))


def lox(psi, S, th0=(0.0, np.pi / 2), n=6000):
    """S³ 測地線（平面上的直線，方向角 ψ）投影後走三維弧長 S 的那段 → (θ1, θ2)。"""
    t = np.linspace(0, S / RHO_MIN, 40001)
    s = np.r_[0, np.cumsum(np.diff(t) * rho(th0[1] + np.sin(psi) * (t[1:] + t[:-1]) / 2))]
    tt = np.interp(np.linspace(0, S, n), s, t)
    return th0[0] + np.cos(psi) * tt, th0[1] + np.sin(psi) * tt


def r3_geodesic(psi, S, th0=(0.0, np.pi / 2), n=6000, dense=False):
    """三維環面的測地線（三維弧長參數 s）。度量 e^{2f}(dx² + dy²)，f = ln ρ(y)：
       x'' = −2 f_y x' y'、y'' = f_y (x'² − y'²)。"""
    r0 = rho(th0[1])

    def f(s, Y):
        x, y, u, w = Y
        fy = np.cos(y) / (S2 - np.sin(y))
        return [u, w, -2 * fy * u * w, fy * (u * u - w * w)]

    sol = solve_ivp(f, (0, S), [th0[0], th0[1], np.cos(psi) / r0, np.sin(psi) / r0],
                    method="DOP853", rtol=1e-11, atol=1e-12, dense_output=True)
    if dense:
        return sol.sol
    Y = sol.sol(np.linspace(0, S, n))
    return Y[0], Y[1]


def tangential_accel(P_of_s, s, h=1e-3, d=1e-6):
    """曲線 P(s)（三維弧長參數）在環面切平面上的加速度分量（測地曲率）。P_of_s(s) → (θ1, θ2)。"""
    th1, th2 = P_of_s(s)
    Pm, P0, Pp = (to3(*P_of_s(s + k * h)) for k in (-1, 0, 1))
    acc = (Pp - 2 * P0 + Pm) / h ** 2
    vel = (Pp - Pm) / (2 * h)
    e1 = (to3(th1 + d, th2) - to3(th1 - d, th2)) / (2 * d)
    e2 = (to3(th1, th2 + d) - to3(th1, th2 - d)) / (2 * d)
    Q, _ = np.linalg.qr(np.stack([e1, e2], -1))    # 對每一點：切平面的正交基底
    sp = np.linalg.norm(vel, axis=-1)
    a = acc / sp[:, None] ** 2 - vel * ((acc * vel).sum(-1) / sp ** 4)[:, None]   # 換成弧長參數的加速度
    return np.linalg.norm(np.einsum("nij,ni->nj", Q, a), axis=-1)


# ---------------------------------------------------------------- 核對
TABLE = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (2, 3), (3, 5), (3, 4)]


def check_geodesics(out=None):
    lines = []
    say = lambda s: (print(s), lines.append(s))
    # [1] 直線 = 測地線
    t = np.linspace(-1, 1, 41)
    h = 1e-4
    a, b = np.sqrt(2) * np.cos(0.7317), np.sqrt(2) * np.sin(0.7317)          # 單位速率、無理方向
    th = lambda t: (0.4 + a * t, 2.1 + b * t)
    g = lambda t: X4(*th(t))
    acc = (g(t + h) - 2 * g(t) + g(t - h)) / h ** 2
    t1, t2 = th(t)
    e1 = np.stack([-np.sin(t1), np.cos(t1), 0 * t1, 0 * t1], -1) / S2
    e2 = np.stack([0 * t1, 0 * t1, -np.sin(t2), np.cos(t2)], -1) / S2
    tan_err = np.abs(np.c_[(acc * e1).sum(1), (acc * e2).sum(1)]).max()
    say(f"[1] 直線 θ0 + t(a, b)（無理方向）：γ'' 在環面切平面上的分量 max = {tan_err:.1e}（差分），"
        f"|γ'| = {np.linalg.norm((g(t + h) - g(t - h)) / (2 * h), axis=1).mean():.10f}：直線就是測地線")
    assert tan_err < 1e-6
    # [2] 表
    say("[2] 封閉測地線 (p, q)：長度、S³ 裡的曲率／撓率、投影的圈數、兩條平行測地線的環繞數")
    say("      (p, q)   長度（數值 / π√(2(p²+q²))）     κ（數值 / 公式）     τ（數值 / 公式）    繞 z、繞管子    環繞數 / pq")
    n = 6000
    tt = np.linspace(0, 2 * np.pi, n, endpoint=False)
    for p, q in TABLE:
        v, kap, tau = frenet_s3(p, q)
        L = v.mean() * 2 * np.pi
        k0, t0 = kappa_tau(p, q)
        A = stereo(geo(tt, p, q))
        B = stereo(geo(tt, p, q, shift(p, q)))
        wz, wt = windings(A)
        lk = linking(A, B)
        ts = "  —   " if tau is None else f"{tau.mean():.6f}"
        say(f"    ({p:2d},{q:2d})   {L:.10f} / {length(p, q):.10f}   {kap.mean():.6f} / {k0:.6f}   {ts} / {t0:.6f}   "
            f"{wz:+.3f}, {wt:+.3f}    {lk:+.4f} / {p * q:+d}")
        assert abs(L - length(p, q)) < 1e-10 and np.abs(kap - k0).max() < 1e-9
        assert tau is None or np.abs(tau - t0).max() < 1e-6
        assert abs(wz - p) < 1e-9 and abs(wt - q) < 1e-9 and abs(lk - p * q) < 2e-3
    say("    κ = 0 只發生在 (±1, ±1)：只有 Hopf 纖維（和反向的那族）是 S³ 的大圓；其餘是 S³ 的螺線，κ² + τ² = 1")
    # [3] R4(π/2) 交換 p、q
    for p, q in ((2, 3), (3, 5)):
        R = R4(np.pi / 2).T
        A = stereo(geo(tt, p, q) @ R)
        B = stereo(geo(tt, p, q, shift(p, q)) @ R)
        wz, wt = windings(A)
        lk = linking(A, B)
        say(f"[3] R(π/2) 之後 ({p}, {q}) 的投影：繞 z {wz:+.3f}、繞管子 {wt:+.3f}，環繞數 {lk:+.4f}：T({p},{q}) 與 T({q},{p}) 是同一個結")
        assert abs(abs(wz) - q) < 1e-9 and abs(abs(wt) - p) < 1e-9 and abs(lk - p * q) < 2e-3
    # [4] 直徑、最短封閉測地線
    T1, T2 = np.meshgrid(np.linspace(-np.pi, np.pi, 401), np.linspace(-np.pi, np.pi, 401))
    dint = np.hypot(T1, T2) / S2
    dS3 = np.arccos(np.clip(X4(T1, T2) @ X4(0.0, 0.0), -1, 1))
    i = np.unravel_index(dint.argmax(), dint.shape)
    say(f"[4] 最短封閉測地線長 π√2 = {length(1, 0):.10f}（單射半徑 π/√2）；離 X(0,0) 最遠的點 X(±π, ±π) = −X(0,0)，"
        f"內蘊距離 {dint[i]:.10f}、S³ 距離 {dS3[i]:.10f}（都 = π）；內蘊距離 ≥ S³ 距離：max(dS3 − dint) = {(dS3 - dint).max():.1e}")
    assert abs(dint[i] - np.pi) < 1e-12 and abs(dS3[i] - np.pi) < 1e-6 and (dS3 - dint).max() < 1e-12
    # [5] 無理斜率
    phi = (1 + np.sqrt(5)) / 2
    ng = []
    for N in range(2, 501):
        x = np.sort(np.r_[(np.arange(N) * phi) % 1, 1.0])
        ng.append(len(np.unique(np.round(np.diff(x), 9))))
    fib = [N for N in range(2, 501) if ng[N - 2] == 2]
    say(f"[5] 斜率 φ（黃金比）：前 N 次穿過 θ1 = 0 的交點，間隔長度的種類數 ≤ {max(ng)}（三距離定理，N = 2…500）；"
        f"恰好 2 種的 N = {fib[:9]}…（Fibonacci 數）")
    assert max(ng) == 3 and fib[:8] == [2, 3, 5, 8, 13, 21, 34, 55]
    for turns in (10, 100, 1000):
        s = np.linspace(0, 2 * np.pi * turns, 400 * turns, endpoint=False)
        H, _, _ = np.histogram2d(s % (2 * np.pi), (phi * s) % (2 * np.pi), bins=20)
        say(f"    θ1 走 {turns:4d} 圈：20×20 格的佔有率 max|n/平均 − 1| = {np.abs(H / H.mean() - 1).max():.4f}（Weyl 等分佈 → 0）")
    # [6] 封閉測地線的個數
    say("[6] 長度 ≤ L 的封閉測地線族（互質 (p, q)，不計正負）的個數 N(L) vs 3L²/(2π³)")
    for L in (50, 200, 800):
        Rm = L / (np.pi * S2)
        m = int(Rm) + 1
        cnt = sum(1 for p in range(-m, m + 1) for q in range(-m, m + 1)
                  if (p, q) != (0, 0) and p * p + q * q <= Rm * Rm and gcd(p, q) == 1) // 2
        say(f"    L = {L}: N = {cnt}，3L²/(2π³) = {3 * L * L / (2 * np.pi ** 3):.1f}，比值 {cnt / (3 * L * L / (2 * np.pi ** 3)):.4f}")
    # [7] 三維環面：保角座標、等角螺線、Clairaut
    N = 256
    u = np.arange(N) * 2 * np.pi / N
    U1, U2 = np.meshgrid(u, u, indexing="ij")
    P = to3(U1, U2)
    Pu, Pv = _d(P, 0, 1), _d(P, 1, 1)
    E, F, G = (Pu * Pu).sum(-1), (Pu * Pv).sum(-1), (Pv * Pv).sum(-1)
    e_conf = max(np.abs(E - rho(U2) ** 2).max(), np.abs(G - rho(U2) ** 2).max(), np.abs(F).max())
    say(f"[7] 三維環面的度量 = ρ²(dθ1² + dθ2²)，ρ = 1/(√2 − sin θ2)：誤差 {e_conf:.1e}（保角座標）")
    assert e_conf < 1e-12
    for psi in np.radians([20, 50, 75]):
        th1, th2 = lox(psi, 30.0)
        Q = to3(th1, th2)
        dQ = np.gradient(Q, axis=0)
        e1 = (to3(th1 + 1e-6, th2) - to3(th1 - 1e-6, th2))
        cosang = (dQ * e1).sum(1) / np.linalg.norm(dQ, axis=1) / np.linalg.norm(e1, axis=1)
        tl = np.linspace(0, 30 / RHO_MAX, 200)
        kg = tangential_accel(lambda s: (np.cos(psi) * s, np.pi / 2 + np.sin(psi) * s), tl)   # 平坦參數，測地曲率與參數無關
        say(f"    ψ = {np.degrees(psi):.0f}°：S³ 測地線的投影和緯線的夾角 ∈ [{np.degrees(np.arccos(cosang[2:-2].max())):.4f}°, "
            f"{np.degrees(np.arccos(cosang[2:-2].min())):.4f}°]（等角螺線）；但它在三維環面上的測地曲率 max = {kg.max():.3f} ≠ 0")
        assert np.degrees(np.abs(np.arccos(np.clip(cosang[2:-2], -1, 1)) - psi)).max() < 1e-2 and kg.max() > 0.05
    say(f"    三維測地線從外赤道（ρ = √2 + 1）出發、和緯線夾 ψ：Clairaut c = ρ cos ψ；能穿過中間的洞 ⇔ c ≤ √2 − 1 ⇔ ψ ≥ arccos(3 − 2√2) = {np.degrees(PSI_STAR):.4f}°")
    for deg in (40, 79.5, 80.5, 88):
        psi = np.radians(deg)
        sol = r3_geodesic(psi, 120.0, dense=True)
        s = np.linspace(0, 120, 20001)
        x, y, xd, yd = sol(s)
        c = rho(y) ** 2 * xd
        speed = rho(y) * np.hypot(xd, yd)
        kg = tangential_accel(lambda s: tuple(sol(s)[:2]), s[100:-100:400])
        say(f"    ψ = {deg:5.1f}°：|c − ρ cos ψ| ≤ {np.abs(c - RHO_MAX * np.cos(psi)).max():.1e}，|速率 − 1| ≤ {np.abs(speed - 1).max():.1e}，"
            f"測地曲率 ≤ {kg.max():.1e}；min ρ = {rho(y).min():.6f} → {'穿過洞' if rho(y).min() < RHO_MIN + 1e-3 else '被困在外側（ρ ≥ c）'}")
        assert np.abs(c - RHO_MAX * np.cos(psi)).max() < 1e-8 and kg.max() < 1e-4
        assert (rho(y).min() < RHO_MIN + 1e-3) == (psi > PSI_STAR)
    say("\ngeodesics 全部驗證通過")
    if out:
        open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")


def check():
    check_torus()
    print()
    check_geodesics()
    print()
    print("clifford_torus：全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
