r"""
cartpole.py —— 推車上的倒單擺（質點擺錘、無質量桿）：能不能用推車的運動讓擺不倒、甚至指定 θ(t)？
（1.229.0，整理自 math_proj/math_qa 的 cartpole_sim.py、cartpole_verify.py；numpy＋scipy）

模型（θ 從正上方量起，F 是推車受的水平力）
    (M + m) x'' + m l cos θ θ'' − m l θ'² sin θ = F
    l θ'' = g sin θ − x'' cos θ
第二式說：推車加速度 a = x'' 是真正的輸入；給定 a，所需的力 F 一定解得出來（force_for_accel）。

四個問題（cartpole_note_corrected.tex 第 6 節的數值）
    A. 穩定：線性化 (A, B) 的可控矩陣秩 4 ⇔ g ≠ 0；LQR 回授 F = −K s 把 θ 拉回 0、推車回原點。
    B. 指定 θ(t)：部分回授線性化 a = (g sin θ − l v)/cos θ，v = θ_ref'' + k_d e' + k_p e，
       誤差 e = θ_ref − θ 滿足 e'' + k_d e' + k_p e = 0（|θ| < π/2 都成立）；代價是推車會一路跑走。
    C. 維持固定傾角 θ0：需要 a = g tan θ0 等加速度，x = ½ a t²；開迴路不穩定，擾動以 √(g/(l cos θ0)) 指數長大。
    D. 從靜止搬到靜止：平坦輸出 y = x + l θ（線性模型），x = y − (l/g) y''、θ = y''/g、
       F = (M + m) y'' − (M l/g) y''''；y 取 9 次多項式（四階導數在兩端為 0）＋LQR 修正非線性。

    CartPole(M, m, l, g)              參數（預設 1, 0.2, 0.5, 9.81）；狀態 s = (x, x', θ, θ')
      .accel(s, F)                    → (x'', θ'')
      .force_for_accel(s, a)          推車加速度 a 所需的力
      .linear()                       在 s = 0 線性化 → (A, B)（解析式）
      .ctrb_rank()                    可控矩陣的秩（g = 0 時降為 2）
      .lqr(Q, R)                      → K（F = −K s）
      .simulate(ctrl, s0, T, dt, kicks)   RK4，控制在每個 RK4 子步都重算；kicks = [(t, Δθ')] 瞬間踢一下 → (t, S, F)
      .track(th, thd, thdd, kp, kd)   B 的控制器（θ_ref 及其一、二階導數）
      .hold_tilt(th0)                 C 的開迴路控制器
      .flat_plan(D, T)                D 的參考軌跡 → ref(t) = (s_ref, F_ref)
    check()                           python -m combkit.cartpole（約 14 秒）
"""
import numpy as np
from numpy.polynomial import polynomial as Pl
from scipy.linalg import solve_continuous_are

Q_DEFAULT = np.diag([10.0, 1.0, 100.0, 1.0])
R_DEFAULT = np.array([[0.1]])
H9 = np.array([0, 0, 0, 0, 0, 126, -420, 540, -315, 70], float)   # h(0)=0, h(1)=1，1–4 階導數兩端為 0


class CartPole:
    def __init__(self, M=1.0, m=0.2, l=0.5, g=9.81):
        self.M, self.m, self.l, self.g = M, m, l, g

    def accel(self, s, F):
        M, m, l, g = self.M, self.m, self.l, self.g
        th, thd = s[2], s[3]
        c, sn = np.cos(th), np.sin(th)
        return np.linalg.solve([[M + m, m * l * c], [c, l]], [F + m * l * thd**2 * sn, g * sn])

    def force_for_accel(self, s, a):
        M, m, l, g = self.M, self.m, self.l, self.g
        th, thd = s[2], s[3]
        thdd = (g * np.sin(th) - a * np.cos(th)) / l
        return (M + m) * a + m * l * np.cos(th) * thdd - m * l * thd**2 * np.sin(th)

    def linear(self):
        M, m, l, g = self.M, self.m, self.l, self.g
        A = np.array([[0, 1, 0, 0], [0, 0, -m * g / M, 0], [0, 0, 0, 1], [0, 0, (M + m) * g / (M * l), 0]], float)
        B = np.array([[0], [1 / M], [0], [-1 / (M * l)]])
        return A, B

    def ctrb_rank(self):
        A, B = self.linear()
        return np.linalg.matrix_rank(np.hstack([np.linalg.matrix_power(A, k) @ B for k in range(4)]))

    def lqr(self, Q=Q_DEFAULT, R=R_DEFAULT):
        A, B = self.linear()
        P = solve_continuous_are(A, B, Q, R)
        return (np.linalg.inv(R) @ B.T @ P).ravel()

    def simulate(self, ctrl, s0, T, dt=1e-3, kicks=()):
        n = int(round(T / dt))
        ts = np.arange(n + 1) * dt
        S = np.zeros((n + 1, 4)); Fs = np.zeros(n + 1); S[0] = s0
        kick = {int(round(tk / dt)): dv for tk, dv in kicks}

        def f(tau, z):
            xdd, thdd = self.accel(z, ctrl(tau, z))
            return np.array([z[1], xdd, z[3], thdd])

        for k in range(n):
            t, s = ts[k], S[k]
            Fs[k] = ctrl(t, s)
            k1 = f(t, s); k2 = f(t + dt / 2, s + dt / 2 * k1)
            k3 = f(t + dt / 2, s + dt / 2 * k2); k4 = f(t + dt, s + dt * k3)
            S[k + 1] = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if k + 1 in kick:
                S[k + 1, 3] += kick[k + 1]
        Fs[-1] = ctrl(ts[-1], S[-1])
        return ts, S, Fs

    def track(self, th, thd, thdd, kp=100.0, kd=20.0):
        g, l = self.g, self.l

        def ctrl(t, s):
            v = thdd(t) + kd * (thd(t) - s[3]) + kp * (th(t) - s[2])
            return self.force_for_accel(s, (g * np.sin(s[2]) - l * v) / np.cos(s[2]))
        return ctrl

    def hold_tilt(self, th0):
        a = self.g * np.tan(th0)
        return lambda t, s: self.force_for_accel(s, a)

    def flat_plan(self, D=1.0, T=2.0):
        M, m, l, g = self.M, self.m, self.l, self.g
        hd = [H9] + [Pl.polyder(H9, k) for k in range(1, 5)]

        def yk(t, k):
            if k > 0 and (t < 0 or t > T):
                return 0.0
            return D * Pl.polyval(np.clip(t / T, 0, 1), hd[k]) / T**k

        def ref(t):
            y, y1, y2, y3, y4 = (yk(t, k) for k in range(5))
            return np.array([y - l / g * y2, y1 - l / g * y3, y2 / g, y3 / g]), (M + m) * y2 - M * l / g * y4
        return ref


def check():
    cp = CartPole()
    # [1] 可控性
    r, r0 = cp.ctrb_rank(), CartPole(g=0.0).ctrb_rank()
    print(f"[1] 可控矩陣的秩：g = 9.81 → {r}，g = 0 → {r0}")
    assert r == 4 and r0 == 2
    # [2] 給定加速度所需的力，代回去得到同一個加速度
    rng = np.random.default_rng(0)
    e2 = 0.0
    for _ in range(200):
        s = rng.uniform(-1, 1, 4); a = rng.uniform(-5, 5)
        e2 = max(e2, abs(cp.accel(s, cp.force_for_accel(s, a))[0] - a))
    print(f"[2] accel(force_for_accel(a)) = a：誤差 {e2:.1e}")
    assert e2 < 1e-12
    # [3] LQR：閉迴路穩定，踢四下之後回到原點
    K = cp.lqr()
    A, B = cp.linear()
    ev = np.linalg.eigvals(A - B @ K.reshape(1, 4))
    kicks = [(3, 0.5), (5, -0.8), (7, 0.9), (9, -0.6)]
    t, S, F = cp.simulate(lambda t, s: -K @ s, [0, 0, 0.25, 0], 12, kicks=kicks)
    print(f"[3] LQR：max Re λ(A − BK) = {ev.real.max():.3f}；踢四下後 |s(12)| = {np.linalg.norm(S[-1]):.3f}，"
          f"max|θ| (t ≥ 3) = {np.abs(S[t >= 3, 2]).max():.3f} rad")
    assert ev.real.max() < 0 and np.linalg.norm(S[-1]) < 0.05
    # [4] 指定 θ(t) = 0.6 sin 2t：初值吻合時誤差是捨入等級，不吻合時按 e'' + 20e' + 100e = 0 消失
    amp, w = 0.6, 2.0
    ctrl = cp.track(lambda t: amp * np.sin(w * t), lambda t: amp * w * np.cos(w * t),
                    lambda t: -amp * w**2 * np.sin(w * t))
    t, S, F = cp.simulate(ctrl, [0, 0, 0, amp * w], 6)
    e1 = np.abs(amp * np.sin(w * t) - S[:, 2]).max()
    t, S, F = cp.simulate(ctrl, [0, 0, 0.1, amp * w], 6)                    # e(0) = −0.1, e'(0) = 0
    e = amp * np.sin(w * t) - S[:, 2]
    tt = t[t <= 1.5]; ee = -0.1 * (1 + 10 * tt) * np.exp(-10 * tt)           # 臨界阻尼的解析解
    e3 = np.abs(e[t <= 1.5] - ee).max()
    print(f"[4] 指定 θ(t)：吻合 max|e| = {e1:.1e}；不吻合 e(t) 與 −0.1(1+10t)e^(−10t) 差 {e3:.1e}，x(6) = {S[-1, 0]:.2f} m")
    assert e1 < 1e-9 and e3 < 1e-8
    # [5] 固定傾角：x(4) = ½ g tan θ0 · 16；擾動 1e-6 以 √(g/(l cos θ0)) 長大
    th0 = 0.3
    t, S, F = cp.simulate(cp.hold_tilt(th0), [0, 0, th0, 0], 4)
    x_th = 8 * cp.g * np.tan(th0)
    t, Sp, F = cp.simulate(cp.hold_tilt(th0), [0, 0, th0 + 1e-6, 0], 2)
    lam = np.sqrt(cp.g / (cp.l * np.cos(th0)))
    grow = np.log(abs(Sp[-1, 2] - th0) / abs(Sp[1000, 2] - th0))               # t = 1 → 2
    print(f"[5] 固定傾角 0.3：x(4) = {S[-1, 0]:.6f}（理論 {x_th:.6f}）；擾動成長率 {grow:.3f}（理論 {lam:.3f}）")
    assert abs(S[-1, 0] - x_th) < 1e-9 and abs(grow - lam) < 0.05 * lam
    # [6] 平坦輸出：參考軌跡從靜止到靜止；線性模型只用前饋就照著走；非線性＋LQR 誤差小
    ref = cp.flat_plan(1.0, 2.0)
    s0, F0 = ref(0.0); s1, F1 = ref(2.0)
    lin = cp.simulate(lambda t, s: ref(t)[1], np.zeros(4), 2.0)               # 用非線性模型只跑前饋
    t, S, F = cp.simulate(lambda t, s: ref(t)[1] - K @ (s - ref(t)[0]), np.zeros(4), 5.0)
    ex = max(abs(S[i, 0] - ref(ti)[0][0]) for i, ti in enumerate(t))
    # 線性模型 + 前饋
    def lin_err(dt=1e-3):
        s, err = np.zeros(4), 0.0
        for k in range(int(round(2.0 / dt))):
            tk = k * dt
            f = lambda tau, z: A @ z + B.ravel() * ref(tau)[1]
            k1 = f(tk, s); k2 = f(tk + dt / 2, s + dt / 2 * k1); k3 = f(tk + dt / 2, s + dt / 2 * k2); k4 = f(tk + dt, s + dt * k3)
            s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            err = max(err, np.abs(s - ref(tk + dt)[0]).max())
        return err
    el = lin_err()
    print(f"[6] 平坦輸出：s_ref(0) = 0、s_ref(T) = (1,0,0,0)、F 兩端 0；線性模型前饋誤差 {el:.1e}；"
          f"非線性只前饋 θ(T) 偏 {lin[1][-1, 2]:.2f} rad，加 LQR 後 max|x − x_ref| = {ex:.4f} m")
    assert np.abs(s0).max() < 1e-12 and np.abs(s1 - [1, 0, 0, 0]).max() < 1e-12 and abs(F0) + abs(F1) < 1e-12
    assert el < 1e-6 and ex < 0.03
    print("cartpole 全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
