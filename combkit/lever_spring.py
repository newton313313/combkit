"""
lever_spring.py —— 槓桿＋彈簧（彈簧端點走圓周）的精確非線性模型與它的理論（numpy + scipy，不需要 manim）。
整理自 C:\\MyFortran\\math_proj\\lever_spring\\（lever_model.py、novelty_check.py、lever_theory.py、lever_note.tex）。

模型：支點 O 為原點，θ = 槓桿與水平線夾角（逆時針為正）。
    掛點 P(θ) = (x cosθ, x sinθ)，彈簧固定端 Q = (x, −H)
    ℓ(θ)² = 2x²(1 − cosθ) + 2xH sinθ + H² = x² + R² − 2xR cos(θ − θ_b)，R = √(x² + H²)，θ_b = −atan(H/x)
    V(θ) = ½k(ℓ − ℓ0)² + τg sinθ，ℓ0 = H + τg/(kx)（讓 θ = 0 為平衡）
    I θ'' = −V'(θ) = −k(ℓ − ℓ0)·x(x sinθ + H cosθ)/ℓ − τg cosθ

    Lever(I, x, k, H, tau_g)            ell, dell, V, dV, E, rhs, tilt, torque_vector（r × F，獨立檢查）、
                                        simulate（DOP853）、turning_points、period（θ = c + r sin u 去端點奇異）、landmarks
    V_gen / dV_gen / d2ell              ℓ0、τg 可任意給的位能、導數與 ℓ''
    theta_min_closed(L, th0)            τg = 0：ℓ 空間的轉折點對稱 ℓ(θ_min) = 2ℓ0 − ℓ(θ0) ⇒ θ_min 的封閉式
    period_ell(L, th0)                  τg = 0：T = 2√(I/k)∮ ℓ dℓ / y，y² = (ℓ² − ℓmin²)(ℓmax² − ℓ²)(A² − (ℓ − ℓ0)²)（genus 2）
    genus2_roots(L, th0)                上面 6 次多項式的 6 個根 ±ℓmin、±ℓmax、ℓ0 ± A
    crit_amplitude(L)                   τg = 0：越過位壘（OQ 方向）的臨界振幅 θ_c
    saddle_rate(L)                      τg = 0：位壘的 λ_s = √(k(ℓ0 − ℓmin)xR/(I ℓmin))（週期 ≈ −ln ΔE / λ_s）
    bifurcation_set(L, n)               V' = V'' = 0 對 (ℓ0, τg) 是線性的 ⇒ 以 θ 為參數的封閉式 (θ, ℓ0(θ), τg(θ))
    cusps(L, n)                         分岔集合的尖點（H/x = 2：(ℓmin, 0)、(ℓmax, 0)、(1.25, −1.25)）
    n_equilibria(L, l0, tau, n)         平衡點個數（V' 在圓上變號的次數；可整批給 l0, tau）
    homoclinic(L, side)                 位壘鞍點的同宿軌道（半條，轉折點在 t = 0）與 K = ∫θ̇² dt
    melnikov_Fc(L, gam, Om, loop)       θ'' = −V'/I − γθ' + F cos Ωt 的 Melnikov 臨界 F_c = γK / |∫θ̇ sin Ωt dt|
    forced_lyap(L, Fs, Om, gam, ...)    一整批 F 同時 RK4＋變分方程 → λ1 與 Poincaré 截面
    check()                             全部斷言（python -m combkit.lever_spring，約 30 秒）

結論（x = k = I = 1）：線性頻率恆為 x√(k/I)（ℓ''(0) = 0）；ℓ = H + x sinθ + x²θ⁴/(8H) + …，所以 T/T_lin ≈ 1 + θ0²/4
與 H 無關，H → ∞ 時 T/T_lin = (2/π)K(sin²θ0)；擺幅不對稱 |θ_min| − θ0 ≈ x(1 − cosθ0)²/(H cosθ0)。
H/x = 1、γ = 0.05、Ω = 0.8：K = 1.177019、F_c = 0.02843；F < F_c 時 λ1 = −γ/2，混沌吸引子到 F ≈ 3.9F_c 才出現。
"""
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.signal import argrelmin


@dataclass(frozen=True)
class Lever:
    I: float = 1.0
    x: float = 1.0
    k: float = 1.0
    H: float = 2.0
    tau_g: float = 0.0

    @property
    def l0(self):                      # 讓 θ = 0 為平衡的自然長度
        return self.H + self.tau_g / (self.k * self.x)

    @property
    def omega_lin(self):               # 線性化角頻率（ℓ''(0) = 0 ⇒ 與 τg 無關）
        return self.x * np.sqrt(self.k / self.I)

    # ---- 幾何 ----
    def P(self, th):
        th = np.asarray(th, float)
        return np.stack([self.x * np.cos(th), self.x * np.sin(th)], -1)

    @property
    def Q(self):
        return np.array([self.x, -self.H])

    def ell(self, th):
        x, H = self.x, self.H
        return np.sqrt(2 * x * x * (1 - np.cos(th)) + 2 * x * H * np.sin(th) + H * H)

    def dell(self, th):
        return self.x * (self.x * np.sin(th) + self.H * np.cos(th)) / self.ell(th)

    def tilt(self, th):
        """彈簧偏離鉛直的角度 φ（P 在 Q 的右邊為正）。"""
        d = self.P(th) - self.Q
        return np.arctan2(d[..., 0], d[..., 1])

    # ---- 能量與運動方程 ----
    def V(self, th):
        return 0.5 * self.k * (self.ell(th) - self.l0) ** 2 + self.tau_g * np.sin(th)

    def dV(self, th):
        return self.k * (self.ell(th) - self.l0) * self.dell(th) + self.tau_g * np.cos(th)

    def E(self, th, w):
        return 0.5 * self.I * w * w + self.V(th)

    def rhs(self, t, y):
        th, w = y
        return [w, -self.dV(th) / self.I]

    def torque_vector(self, th):
        """由 r × F 直接算的力矩（彈簧力作用在 P，重力 −Mg 作用在質心）。"""
        P = self.P(th)
        d = P - self.Q
        l = np.linalg.norm(d)
        F = -self.k * (l - self.l0) * d / l
        return P[0] * F[1] - P[1] * F[0] - self.tau_g * np.cos(th)

    # ---- 積分 ----
    def simulate(self, th0, w0=0.0, t_end=40.0, n=4001, rtol=1e-12, atol=1e-12):
        t = np.linspace(0, t_end, n)
        s = solve_ivp(self.rhs, (0, t_end), [th0, w0], method="DOP853", t_eval=t,
                      rtol=rtol, atol=atol, dense_output=True)
        return s.t, s.y[0], s.y[1], s

    def linear(self, th0, t):
        return th0 * np.cos(self.omega_lin * t)

    # ---- 轉折點與精確週期 ----
    def turning_points(self, th0):
        """由靜止於 th0 釋放：回傳 (θ_min, θ_max)，其中 V(θ) = V(th0)。靠近分界線時步進會跳過窄縫，改用 period(tp=…)。"""
        V0 = self.V(th0)
        g = lambda th: self.V(th) - V0
        step = 1e-3
        if self.dV(th0) > 0:            # 往負方向運動
            lo = th0 - step
            while g(lo) < 0:
                lo -= step
                if lo < th0 - 2 * np.pi:
                    raise ValueError("沒有轉折點（越過最高點）")
            return brentq(g, lo, lo + step, xtol=1e-15), th0
        hi = th0 + step
        while g(hi) < 0:
            hi += step
            if hi > th0 + 2 * np.pi:
                raise ValueError("沒有轉折點（越過最高點）")
        return th0, brentq(g, hi - step, hi, xtol=1e-15)

    def period(self, th0, tp=None):
        """T = √(2I) ∫ dθ / √(V(θ0) − V(θ))，以 θ = c + r sin u 去掉端點奇異性。tp = (θ_min, θ_max) 可直接給定。"""
        a, b = self.turning_points(th0) if tp is None else tp
        c, r = (a + b) / 2, (b - a) / 2
        V0 = self.V(th0)

        def f(u):
            if np.cos(u) < 1e-4:          # 端點附近 V0 − V ≈ |V'(端點)|·r cos²u / 2，被捨入誤差吃掉，改用極限值
                return np.sqrt(2 * r / abs(self.dV(b if u > 0 else a)))
            th = c + r * np.sin(u)
            return r * np.cos(u) / np.sqrt(V0 - self.V(th))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            val, _ = quad(f, -np.pi / 2, np.pi / 2, limit=400, epsabs=1e-13, epsrel=1e-13)
        return np.sqrt(2 * self.I) * val

    # ---- ℓ 的臨界點（τg = 0 時就是 V 的臨界點）----
    def landmarks(self):
        a = np.arctan2(self.H, self.x)
        r = np.hypot(self.x, self.H)
        return dict(theta_star=-2 * a,          # 第二個 ℓ = H 的位置（τg = 0 時另一個極小）
                    theta_barrier=-a,           # ℓ 最短（OQ 方向）
                    theta_top=np.pi - a,        # ℓ 最長
                    l_min=r - self.x, l_max=r + self.x, R=r)


# ---------------------------------------------------------------- 任意 ℓ0、τg
def V_gen(L, th, l0, tau):
    return 0.5 * L.k * (L.ell(th) - l0) ** 2 + tau * np.sin(th)


def dV_gen(L, th, l0, tau):
    return L.k * (L.ell(th) - l0) * L.dell(th) + tau * np.cos(th)


def d2ell(L, th):
    l, lp = L.ell(th), L.dell(th)
    return (L.x * (L.x * np.cos(th) - L.H * np.sin(th)) - lp ** 2) / l


def _need_tau0(L):
    if L.tau_g != 0:
        raise ValueError("這個公式只對 τg = 0 成立")


# ---------------------------------------------------------------- ℓ 空間
def theta_min_closed(L, th0):
    """τg = 0、θ0 在 θ = 0 的井裡（θ0 > θ_b）：另一個轉折點。V = ½k(ℓ − ℓ0)² ⇒ ℓ(θ_min) = 2ℓ0 − ℓ(θ0)。"""
    _need_tau0(L)
    m = L.landmarks()
    l1 = 2 * L.l0 - L.ell(th0)
    c = (L.x ** 2 + m["R"] ** 2 - l1 ** 2) / (2 * L.x * m["R"])
    if not (m["l_min"] <= l1 <= m["l_max"]):
        raise ValueError("2ℓ0 − ℓ(θ0) 不在 [ℓmin, ℓmax] 裡：越過位壘了")
    return m["theta_barrier"] + np.arccos(np.clip(c, -1, 1))


def genus2_roots(L, th0):
    """y² = (ℓ² − ℓmin²)(ℓmax² − ℓ²)(A² − (ℓ − ℓ0)²) 的 6 個根（A = |ℓ(θ0) − ℓ0|）。"""
    _need_tau0(L)
    m = L.landmarks()
    A = abs(L.ell(th0) - L.l0)
    return np.array([-m["l_max"], -m["l_min"], m["l_min"], L.l0 - A, L.l0 + A, m["l_max"]])


def period_ell(L, th0):
    """τg = 0：週期寫成 genus-2 超橢圓曲線上全純微分 ℓ dℓ/y 的週期，用 ℓ = ℓ0 + A sin s 去端點奇異。"""
    _need_tau0(L)
    m = L.landmarks()
    A = abs(L.ell(th0) - L.l0)
    lmin, lmax = m["l_min"], m["l_max"]

    def f(s):
        l = L.l0 + A * np.sin(s)
        return 2 * l / np.sqrt((l * l - lmin ** 2) * (lmax ** 2 - l * l))
    val = quad(f, -np.pi / 2, np.pi / 2, epsabs=1e-13, epsrel=1e-13)[0]
    return 2 * np.sqrt(L.I / L.k) * val


# ---------------------------------------------------------------- 分界線
def crit_amplitude(L):
    """τg = 0：θ0 > θ_c 時由靜止釋放會越過位壘 θ_b（V(θ_c) = V(θ_b)）。"""
    _need_tau0(L)
    Vb = L.V(L.landmarks()["theta_barrier"])
    return brentq(lambda t: L.V(t) - Vb, 1e-6, L.landmarks()["theta_top"], xtol=1e-15)   # V 在 (0, θ_top) 遞增


def saddle_rate(L):
    """τg = 0：位壘 θ_b 的不穩定特徵值。V''(θ_b) = −k(ℓ0 − ℓmin)xR/ℓmin。"""
    _need_tau0(L)
    m = L.landmarks()
    return np.sqrt(L.k * (L.l0 - m["l_min"]) * L.x * m["R"] / (L.I * m["l_min"]))


# ---------------------------------------------------------------- 分岔集合
def bifurcation_set(L, n=20001):
    """V'(θ) = V''(θ) = 0 解出 (ℓ0, τg)。回傳 (θ, ℓ0(θ), τg(θ))；分母為 0 的地方是 nan。ℓ0、τg 用 L 的 x、k、H，不用 L.tau_g。"""
    th = np.linspace(-np.pi, np.pi, n)
    lp, lpp, l = L.dell(th), d2ell(L, th), L.ell(th)
    c, s = np.cos(th), np.sin(th)
    Dt = -L.k * lp * s - L.k * lpp * c
    Dt[np.abs(Dt) < 1e-12] = np.nan
    u = c * L.k * lp ** 2 / Dt
    return th, l - u, -L.k ** 2 * lp ** 3 / Dt


def cusps(L, n=20001):
    """分岔集合的尖點（參數速度 |d(ℓ0, τg)/dθ| 的局部極小且接近 0）。回傳 [(θ, ℓ0, τg), ...]。"""
    th, l0b, taub = bifurcation_set(L, n)
    sp = np.hypot(np.gradient(l0b, th), np.gradient(taub, th))
    out = []
    for i in argrelmin(np.nan_to_num(sp, nan=1e9), order=max(1, n // 40))[0]:
        if sp[i] < 1e-2:
            out.append((th[i], l0b[i], taub[i]))
    return out


def n_equilibria(L, l0, tau, n=1441):
    """V'(θ) = 0 在圓上的解數（l0、tau 可為同形狀陣列）。"""
    l0, tau = np.broadcast_arrays(np.asarray(l0, float), np.asarray(tau, float))
    th = (np.linspace(-np.pi, np.pi, n, endpoint=False) + 0.382 * 2 * np.pi / n).reshape((-1,) + (1,) * l0.ndim)   # 錯開 0.382 格：不踩到 θ = 0、θ_b 這種恰好的根
    sg = np.sign(dV_gen(L, th, l0[None], tau[None]))
    return (sg != np.roll(sg, 1, axis=0)).sum(0)


# ---------------------------------------------------------------- 同宿軌道與 Melnikov
def homoclinic(L, side=+1, eps=1e-8):
    """從位壘鞍點沿不穩定流形 (1, λ_s) 往 side 那一井出發，積到 θ' = 0。
    回傳 dict(t, w, K, theta_turn)：t ∈ [−t_e, 0]（轉折點在 t = 0），w = θ̇，K = ∫θ̇² dt（整條）。"""
    _need_tau0(L)
    tb = L.landmarks()["theta_barrier"]
    lam = saddle_rate(L)
    ev = lambda t, y: y[1]
    ev.terminal = True
    ev.direction = -side
    sol = solve_ivp(L.rhs, (0, 200), [tb + side * eps, side * lam * eps], method="DOP853",
                    rtol=1e-12, atol=1e-15, events=ev, dense_output=True)
    te = sol.t_events[0][0]
    tp = np.linspace(0, te, 60001)
    w = sol.sol(tp)[1]
    t = tp - te
    return dict(t=t, w=w, K=2 * np.trapz(w ** 2, t), theta_turn=sol.sol(te)[0])


def melnikov_Fc(L, gam, Om, loop=None, side=+1):
    """I = 1 的 θ'' = −V' − γθ' + F cos Ωt：Melnikov 函數有簡單零點 ⇔ F > F_c = γK / |2∫θ̇ sin Ωt dt|。"""
    loop = homoclinic(L, side) if loop is None else loop
    J = 2 * np.trapz(loop["w"] * np.sin(Om * loop["t"]), loop["t"])
    return gam * loop["K"] / abs(J)


def forced_lyap(L, Fs, Om, gam, n_per=400, n_trans=150, steps=200, th0=0.2):
    """θ'' = −V'(θ)/I − γθ' + F cos Ωt，一整批 F 同時走固定步長 RK4（每週期 steps 步）＋變分方程。
    回傳 (λ1, Poincaré 截面 (n_per, len(Fs), 2))。"""
    Fs = np.asarray(Fs, float)
    h = 2 * np.pi / Om / steps
    y = np.zeros((len(Fs), 4))
    y[:, 0] = th0
    y[:, 2] = 1.0

    def f(t, y):
        th, w, d, dw = y.T
        Vpp = (L.dV(th + 1e-6) - L.dV(th - 1e-6)) / 2e-6 / L.I
        return np.stack([w, -L.dV(th) / L.I - gam * w + Fs * np.cos(Om * t), dw, -Vpp * d - gam * dw], 1)

    t, acc, pts = 0.0, np.zeros(len(Fs)), []
    for p in range(n_trans + n_per):
        for _ in range(steps):
            k1 = f(t, y); k2 = f(t + h / 2, y + h / 2 * k1); k3 = f(t + h / 2, y + h / 2 * k2); k4 = f(t + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h
        nrm = np.hypot(y[:, 2], y[:, 3])
        y[:, 2:] /= nrm[:, None]
        if p >= n_trans:
            acc += np.log(nrm)
            pts.append(y[:, :2].copy())
    return acc / (n_per * 2 * np.pi / Om), np.array(pts)


# ---------------------------------------------------------------- 自我測試
def check(verbose=True):
    say = print if verbose else (lambda *a, **k: None)
    rng = np.random.default_rng(0)
    D = np.degrees

    # 1. 模型：ℓ = |PQ|、導數 = 差分、−V' = r × F、θ = 0 平衡、V''(0) = kx²、週期 = 數值積分
    for L in (Lever(), Lever(H=1.0), Lever(H=2.0, tau_g=0.3), Lever(I=2.5, x=0.7, k=3.0, H=1.3, tau_g=-0.4)):
        th = rng.uniform(-np.pi, np.pi, 200)
        h = 1e-6
        assert np.abs(L.ell(th) - np.linalg.norm(L.P(th) - L.Q, axis=-1)).max() < 1e-12
        assert np.abs(L.dell(th) - (L.ell(th + h) - L.ell(th - h)) / (2 * h)).max() < 1e-7
        assert np.abs(L.dV(th) - (L.V(th + h) - L.V(th - h)) / (2 * h)).max() < 1e-7
        assert np.abs(d2ell(L, th) - (L.dell(th + h) - L.dell(th - h)) / (2 * h)).max() < 1e-6
        assert max(abs(-L.dV(t) - L.torque_vector(t)) for t in th) < 1e-12
        assert abs(L.dV(0.0)) < 1e-12
        Vpp = (L.V(1e-4) - 2 * L.V(0) + L.V(-1e-4)) / 1e-8
        assert abs(Vpp / (L.k * L.x ** 2) - 1) < 1e-5
        th0 = np.radians(20.0)
        T = L.period(th0)
        ev = solve_ivp(L.rhs, (0, 4 * T), [th0, 0.0], method="DOP853", rtol=1e-12, atol=1e-12,
                       events=lambda t, y: y[1] if t > 1e-9 else 1.0)
        tz = ev.t_events[0]
        assert abs(np.diff(tz[::2]).mean() - T) < 1e-8, (L, T)
    say("[1] 模型：ℓ = |PQ|、ℓ'、ℓ''、V' 與差分一致，−V' = r × F，V''(0) = kx²，週期 = 數值積分")

    # 2. τg = 0 的隱藏結構
    for H in (1.0, 2.0, 5.0):
        L = Lever(H=H)
        m = L.landmarks()
        u = np.linspace(0, np.pi, 50)
        assert np.abs(L.V(m["theta_barrier"] + u) - L.V(m["theta_barrier"] - u)).max() < 1e-13   # OQ 是對稱軸
        assert abs(L.V(m["theta_star"])) < 1e-13 and abs(L.dV(m["theta_barrier"])) < 1e-12
        for d in (10, 20, 30):
            th0 = np.radians(d)
            if th0 >= crit_amplitude(L):
                continue
            a, _ = L.turning_points(th0)
            assert abs(theta_min_closed(L, th0) - a) < 1e-10, (H, d)
            assert abs(period_ell(L, th0) - L.period(th0)) < 1e-9, (H, d)
        r = genus2_roots(L, np.radians(20))
        assert len(np.unique(np.round(r, 12))) == 6
        # (T/T_lin − 1)/θ0² → 1/4，與 H 無關
        th0 = np.radians(2)
        assert abs((L.period(th0) / (2 * np.pi) - 1) / th0 ** 2 - 0.25) < 2e-3
    L = Lever(H=2.0)
    for t in (5e-2, 2.5e-2):
        assert abs((L.ell(t) - L.H - L.x * np.sin(t)) / t ** 4 / (L.x ** 2 / (8 * L.H)) - 1) < 0.6 * t   # 下一階是 O(θ⁵)
    from scipy.special import ellipk
    for d in (20, 60):
        th0 = np.radians(d)
        assert abs(Lever(H=1e5).period(th0) / (2 * np.pi) - 2 / np.pi * ellipk(np.sin(th0) ** 2)) < 1e-4
    a, _ = Lever(H=100.0).turning_points(np.radians(30))
    th0 = np.radians(30)
    assert abs((-a - th0) / ((1 - np.cos(th0)) ** 2 / (100 * np.cos(th0))) - 1) < 0.05
    say("[2] OQ 對稱軸、ℓ(θ_min) = 2ℓ0 − ℓ(θ0)、genus-2 的 ℓ 積分 = θ 積分、θ⁴ 係數 x²/(8H)、"
        "T/T_lin ≈ 1 + θ0²/4、H → ∞ 的 (2/π)K、不對稱 x(1−cosθ0)²/(H cosθ0) 都通過")

    # 3. 分界線：λ_s 公式 = 差分，週期對 −ln ΔE 的斜率 = 1/λ_s
    for H in (1.0, 2.0):
        L = Lever(H=H)
        tb = L.landmarks()["theta_barrier"]
        Vpp = (L.V(tb + 1e-4) - 2 * L.V(tb) + L.V(tb - 1e-4)) / 1e-8
        lam = saddle_rate(L)
        assert abs(np.sqrt(-Vpp / L.I) - lam) < 1e-6
        Vb, thc = L.V(tb), crit_amplitude(L)
        dE = np.array([1e-5, 1e-6, 1e-7, 1e-8])
        Ts = []
        for e in dE:
            r = brentq(lambda t: L.V(t) - (Vb - e), 1e-3, thc, xtol=1e-15)
            a_ = brentq(lambda t: L.V(t) - (Vb - e), tb, 0.0, xtol=1e-15)
            Ts.append(L.period(r, tp=(a_, r)))
        slope = -np.polyfit(np.log(dE), Ts, 1)[0]
        assert abs(slope * lam - 1) < 2e-3, (H, slope, 1 / lam)
        say(f"[3] H/x = {H:g}：θ_c = {D(thc):.4f}°，λ_s = {lam:.6f}，dT/d(−ln ΔE) = {slope:.5f}（1/λ_s = {1 / lam:.5f}）")

    # 4. 分岔集合
    L = Lever(H=2.0)
    th, l0b, taub = bifurcation_set(L)
    for i in (3777, 9000, 15000):
        if np.isfinite(l0b[i]):
            e2 = (dV_gen(L, th[i] + 1e-6, l0b[i], taub[i]) - dV_gen(L, th[i] - 1e-6, l0b[i], taub[i])) / 2e-6
            assert abs(dV_gen(L, th[i], l0b[i], taub[i])) < 1e-10 and abs(e2) < 1e-6
    m = L.landmarks()
    cs = cusps(L)
    for target in ((m["l_min"], 0.0), (m["l_max"], 0.0), (1.25, -1.25)):
        assert any(abs(c[1] - target[0]) < 1e-3 and abs(c[2] - target[1]) < 1e-3 for c in cs), (target, cs)
    assert list(n_equilibria(L, [0.1, 2.0, 4.4], 0.0)) == [2, 4, 2]
    say("[4] 分岔集合：參數式上 V' = V'' = 0；尖點 " + "、".join(f"({c[1]:.4f}, {c[2]:.4f})" for c in cs)
        + "；τg = 0 時 ℓ0 = 0.1 / 2 / 4.4 各有 2 / 4 / 2 個平衡點")

    # 5. Melnikov 與受迫混沌（H/x = 1、γ = 0.05、Ω = 0.8）
    L = Lever(H=1.0)
    loopR, loopL = homoclinic(L, +1), homoclinic(L, -1)
    Vb = L.V(L.landmarks()["theta_barrier"])
    g = np.linspace(L.landmarks()["theta_barrier"], loopR["theta_turn"], 200001)
    K2 = 2 * abs(np.trapz(np.sqrt(np.maximum(2 * (Vb - L.V(g)) / L.I, 0)), g))
    assert abs(loopR["K"] - 1.177019) < 1e-5 and abs(loopR["K"] - K2) < 1e-5 and abs(loopL["K"] - loopR["K"]) < 1e-6
    gam, Om = 0.05, 0.8
    Fc = melnikov_Fc(L, gam, Om, loopR)
    assert abs(Fc - 0.02843) < 2e-5 and abs(melnikov_Fc(L, gam, Om, loopL) - Fc) < 1e-6
    lam1, _ = forced_lyap(L, [0.5 * Fc, 0.13], Om, gam, n_per=300, n_trans=150, steps=160)
    assert abs(lam1[0] + gam / 2) < 2e-3 and lam1[1] > 0.04, lam1
    say(f"[5] K = {loopR['K']:.6f}（= ∮θ̇ dθ），F_c(γ = {gam}, Ω = {Om}) = {Fc:.5f}（左右同宿軌道相同）；"
        f"λ1(F = F_c/2) = {lam1[0]:+.4f} = −γ/2，λ1(F = 0.13) = {lam1[1]:+.4f}")
    print("lever_spring 全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
