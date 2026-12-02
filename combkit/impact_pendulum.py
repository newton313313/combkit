r"""
impact_pendulum.py —— 彈簧磚塊（質量 m）下面掛單擺 m2，被天花板上的另一個單擺 m1 撞擊：混合（hybrid）系統
（1.229.0，整理自 math_proj/pendulum_block/sim.py；numpy＋scipy）

座標 q = (x, θ, φ)：x 磚塊離彈簧自然長的位移、θ 是 m1 的擺角（懸點固定）、φ 是 m2 的擺角（懸點在磚塊上）。
兩次碰撞之間（Lagrangian；m2 的動能要用 ẋ²，不是 ẋ）
    L = ½(m + m2)ẋ² + ½ m1 L1² θ̇² + ½ m2 L2² φ̇² + m2 L2 cos φ ẋ φ̇ + m1 g L1 cos θ + m2 g L2 cos φ − ½ k x²
碰撞（m1 的擺錘碰到磚塊右側面）：間隙 d(q) = X_p + L1 sin θ − (x + w/2 + r)，G = ∂d/∂q = (−1, L1 cos θ, 0)
    q̇⁺ = q̇⁻ + λ M⁻¹Gᵀ，λ = −(1 + e)(G q̇⁻)/(G M⁻¹ Gᵀ)      （衝量形式的 Lagrange 方程，e 是恢復係數）
    能量損失 ΔE = −½(1 − e²)(G q̇⁻)²/(G M⁻¹ Gᵀ)；磚塊的等效質量 1/(M⁻¹)_xx = m + m2 sin²φ
    φ = 0 時 m2 的擺錘速度在碰撞瞬間不變（懸點被推走、擺角速度補回來），m2 不參與碰撞。
交叉驗證：把碰撞換成硬彈簧 V = ½ K d²（d < 0），K → ∞ 時收斂到碰撞模型，差距 ~ K^{−1/2}。

    PAR                         預設參數 dict（m, m1, m2, k, L1, L2, g, w, h, r, e, Xp）
    ImpactPendulum(**kw)        改參數：ImpactPendulum(e=0.8, k=20)
      .mass_matrix(q)、.forces(q, q̇)、.gap(q)、.gap_grad(q)、.energy(s)
      .rhs(t, s, K=0)           運動方程（K > 0 時加上罰函數接觸力）
      .impact(s)                碰撞映射 → (s⁺, 接近速度 G q̇⁻)
      .simulate(s0, T, dt_out)  DOP853＋事件偵測，碰到就套碰撞映射、重新起步 → (t, S, hits)
                                hits = [(t_c, G q̇⁻, E⁻, E⁺, φ)]
      .simulate_penalty(s0, T, K, dt_out)   Radau 解罰函數模型 → (t, S)
      .positions(s)             畫圖用：磚塊中心、m1 懸點與擺錘、m2 擺錘
    check()                     python -m combkit.impact_pendulum（約 3 秒）
"""
import numpy as np
from scipy.integrate import solve_ivp

PAR = dict(m=1.0, m1=0.6, m2=0.5, k=12.0, L1=1.0, L2=0.7, g=9.81, w=0.30, h=0.20, r=0.07, e=1.0)
S0 = [0.0, 0.7, 0.0, 0.0, 0.0, 0.0]          # m1 拉到 0.7 rad，其餘靜止


class ImpactPendulum:
    def __init__(self, **kw):
        self.p = dict(PAR, **kw)
        if "Xp" not in kw:
            self.p["Xp"] = self.p["w"] / 2 + self.p["r"]        # x = 0、θ = 0 時擺錘剛好碰到磚塊

    def mass_matrix(self, q):
        p = self.p
        c = p["m2"] * p["L2"] * np.cos(q[2])
        return np.array([[p["m"] + p["m2"], 0, c], [0, p["m1"] * p["L1"]**2, 0], [c, 0, p["m2"] * p["L2"]**2]])

    def forces(self, q, qd):
        p = self.p
        x, th, ph = q
        return np.array([p["m2"] * p["L2"] * np.sin(ph) * qd[2]**2 - p["k"] * x,
                         -p["m1"] * p["g"] * p["L1"] * np.sin(th),
                         -p["m2"] * p["g"] * p["L2"] * np.sin(ph)])

    def gap(self, q):
        p = self.p
        return p["Xp"] + p["L1"] * np.sin(q[1]) - (q[0] + p["w"] / 2 + p["r"])

    def gap_grad(self, q):
        return np.array([-1.0, self.p["L1"] * np.cos(q[1]), 0.0])

    def rhs(self, t, s, K=0.0):
        q, qd = s[:3], s[3:]
        f = self.forces(q, qd)
        if K > 0:
            d = self.gap(q)
            if d < 0:
                f = f - K * d * self.gap_grad(q)
        return np.r_[qd, np.linalg.solve(self.mass_matrix(q), f)]

    def energy(self, s):
        p = self.p
        q, qd = s[:3], s[3:]
        T = 0.5 * qd @ self.mass_matrix(q) @ qd
        V = (-p["m1"] * p["g"] * p["L1"] * np.cos(q[1]) - p["m2"] * p["g"] * p["L2"] * np.cos(q[2])
             + 0.5 * p["k"] * q[0]**2)
        return T + V

    def impact(self, s):
        q, qd = s[:3], np.array(s[3:], float)
        G = self.gap_grad(q)
        MG = np.linalg.solve(self.mass_matrix(q), G)
        vn = G @ qd
        lam = -(1 + self.p["e"]) * vn / (G @ MG)
        return np.r_[q, qd + lam * MG], vn

    def simulate(self, s0=S0, T=12.0, dt_out=0.01):
        ev = lambda t, s: self.gap(s[:3])
        ev.terminal, ev.direction = True, -1
        t0, s = 0.0, np.array(s0, float)
        ts, ss, hits = [], [], []
        while t0 < T - 1e-12:
            te = np.arange(np.ceil(t0 / dt_out) * dt_out, T + 1e-9, dt_out)
            te = te[(te >= t0) & (te <= T)]
            sol = solve_ivp(self.rhs, (t0, T), s, events=ev, t_eval=te, method="DOP853", rtol=1e-10, atol=1e-12)
            ts.extend(sol.t); ss.extend(sol.y.T)
            if sol.status != 1:
                break
            tc, sc = sol.t_events[0][0], sol.y_events[0][0]
            Eb = self.energy(sc)
            s, vn = self.impact(sc)
            hits.append((tc, vn, Eb, self.energy(s), sc[2]))
            t0 = tc + 1e-9
        return np.array(ts), np.array(ss), hits

    def simulate_penalty(self, s0=S0, T=4.0, K=2e5, dt_out=0.01):
        te = np.arange(0, T + 1e-9, dt_out)
        sol = solve_ivp(self.rhs, (0, T), s0, args=(K,), t_eval=te[te <= T], method="Radau", rtol=1e-9, atol=1e-11)
        return sol.t, sol.y.T

    def positions(self, s):
        p = self.p
        x, th, ph = s[:3]
        Y0 = p["L1"]
        return dict(block=(x, p["h"] / 2), pivot1=(p["Xp"], Y0),
                    bob1=(p["Xp"] + p["L1"] * np.sin(th), Y0 - p["L1"] * np.cos(th)),
                    pivot2=(x, 0.0), bob2=(x + p["L2"] * np.sin(ph), -p["L2"] * np.cos(ph)))


def check():
    sy = ImpactPendulum()
    # [1] 等效質量與 φ = 0 時 m2 不參與
    rng = np.random.default_rng(3)
    e1 = 0.0
    for _ in range(100):
        q = rng.uniform(-1, 1, 3)
        Mi = np.linalg.inv(sy.mass_matrix(q))
        e1 = max(e1, abs(1 / Mi[0, 0] - (sy.p["m"] + sy.p["m2"] * np.sin(q[2])**2)))
    s = np.array([0.0, 0.0, 0.0, 0.3, -2.0, 0.4])
    s2, _ = sy.impact(s)
    vb = lambda z: z[3] + sy.p["L2"] * np.cos(z[2]) * z[5]             # m2 擺錘的水平速度
    print(f"[1] 1/(M⁻¹)_xx = m + m2 sin²φ：誤差 {e1:.1e}；φ = 0 碰撞前後 m2 擺錘速度 {vb(s):.6f} → {vb(s2):.6f}")
    assert e1 < 1e-12 and abs(vb(s) - vb(s2)) < 1e-14
    # [2] 彈性碰撞：12 秒、11 次碰撞，能量守恆
    t, S, hits = sy.simulate(S0, 12.0)
    E = np.array([sy.energy(z) for z in S])
    dE = np.abs(E - E[0]).max()
    dEh = max(abs(Ea - Eb) for _, _, Eb, Ea, _ in hits)
    print(f"[2] e = 1：{len(hits)} 次碰撞，max|E(t) − E(0)| = {dE:.1e} J，碰撞前後能量差 ≤ {dEh:.1e}")
    assert len(hits) == 11 and dE < 1e-8 and dEh < 1e-12
    # [3] 非彈性碰撞：每次的能量損失 = ½(1 − e²) vn²/(G M⁻¹ Gᵀ)，碰撞後分離速度 = −e·接近速度
    sim = ImpactPendulum(e=0.6)
    t, S, hits = sim.simulate(S0, 6.0)
    ev = lambda t_, z: sim.gap(z[:3]); ev.terminal, ev.direction = True, -1
    sol = solve_ivp(sim.rhs, (0, 6), S0, events=ev, method="DOP853", rtol=1e-10, atol=1e-12)
    sc = sol.y_events[0][0]                    # 第一次碰撞前一刻的狀態
    sa, vn = sim.impact(sc)
    G = sim.gap_grad(sc[:3]); MG = np.linalg.solve(sim.mass_matrix(sc[:3]), G)
    loss = sim.energy(sc) - sim.energy(sa)
    loss_th = 0.5 * (1 - 0.6**2) * vn**2 / (G @ MG)
    vs = G @ sa[3:]
    print(f"[3] e = 0.6：第一次碰撞能量損失 {loss:.10f}（公式 {loss_th:.10f}），分離速度 {vs:.6f} = −e·{vn:.6f}；"
          f"6 秒內 {len(hits)} 次碰撞，能量單調下降")
    assert abs(loss - loss_th) < 1e-12 and abs(vs + 0.6 * vn) < 1e-12
    assert all(Ea <= Eb + 1e-12 for _, _, Eb, Ea, _ in hits)
    # [4] 罰函數模型收斂：K 乘 10，差距約除以 √10
    t, S, hits = sy.simulate(S0, 4.0)
    d = []
    for K in (2e4, 2e5):
        tp, Sp = sy.simulate_penalty(S0, 4.0, K)
        d.append(np.abs(Sp[:, 0] - np.interp(tp, t, S[:, 0])).max())
    ratio = d[0] / d[1]
    print(f"[4] 罰函數 vs 碰撞（t ≤ 4 s）：K = 2e4 → {d[0]:.2e} m，K = 2e5 → {d[1]:.2e} m，比值 {ratio:.2f}（√10 = 3.16）")
    assert 2.5 < ratio < 4.0
    print("impact_pendulum 全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
