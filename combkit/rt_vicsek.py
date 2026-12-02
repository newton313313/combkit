# 由 combkit/tools/sync_from_walk017.py 從 walk017 專案的 codes/utils/rt_vicsek.py 複製；請改 walk017 那份再同步。
"""跑-轉（run-and-tumble）＋ Vicsek 對齊的混合模型。

一個旋鈕 w ∈ [0, 1] 在兩個模型之間調配：
  w = 0：純跑-轉（各自游、偶爾翻滾換方向，彼此不理會）；
  w = 1：純 Vicsek（跟鄰居對齊，不翻滾）。

離散時間（Δt = 1），N 隻菌在 L×L 週期盒子裡，速度 v0。每一步，對「正在游」的菌 i：
  1. 鄰居：距離 < r 的其他正在游的菌（含自己）；m_i = 鄰居方向單位向量的平均。
  2. 對齊：θ_i ← Arg[(1−w)·e^{iθ_i} + w·m_i] + η·ξ，ξ ~ U(−1/2, 1/2)（Vicsek 的雜訊）。
  3. 翻滾：機率 (1−w)·p0 開始翻滾——原地停 tumble_steps 步，方向從舊的轉到一個均勻隨機的新方向；
     翻滾中不移動、不對齊，也不算別人的鄰居（tumble_steps = 0 表示瞬間換方向，照常移動）。
  4. 移動：x_i ← x_i + v0·e^{iθ_i}（週期邊界）。

統計：極序參數 φ = |平均 e^{iθ}|（全部朝同一方向 = 1，完全亂 ≈ 1/√N）、均方位移 MSD、
群集大小（距離 < r 連起來的連通分量）、翻滾中的比例。

check() 的核對（Vicsek 模型沒有 SageMath 對應函數，未做 Sage 對照）：
  * w = 0、瞬間翻滾：每步方向相關 q = (1−p0)·sinc(η/2)，MSD(n) = v0²[n + 2Σ_{m=1}^{n−1}(n−m)q^m]，
    與 2000 隻獨立菌的蒙地卡羅比較；
  * 均勻亂向時 E[φ²] = 1/N；
  * w = 1、η = 0、全部同向：φ 一直等於 1；
  * 週期最近映像距離與暴力法（3×3 複本）一致。
"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


class RTVicsek:
    def __init__(self, N=400, L=20.0, r=1.0, v0=0.15, eta=0.4, p0=0.1, w=0.5,
                 tumble_steps=4, seed=0, aligned=False):
        self.N, self.L, self.r, self.v0, self.eta, self.p0, self.w = N, L, r, v0, eta, p0, w
        self.ts = tumble_steps
        self.rng = np.random.default_rng(seed)
        self.pos = self.rng.uniform(0, L, (N, 2))
        self.unwrapped = self.pos.copy()
        self.th = np.zeros(N) if aligned else self.rng.uniform(-np.pi, np.pi, N)
        self.tum_left = np.zeros(N, int)          # 翻滾剩幾步（0 = 正在游）
        self.tum_from = np.zeros(N)
        self.tum_to = np.zeros(N)
        self.n_tumbles = 0
        self.t = 0

    # ------------------------------------------------------------ 鄰居
    def displacement(self):
        d = self.pos[None, :, :] - self.pos[:, None, :]
        d -= self.L * np.round(d / self.L)
        return d

    def adjacency(self, only_swimming=True):
        d = self.displacement()
        A = (d ** 2).sum(-1) < self.r ** 2
        if only_swimming:
            sw = self.tum_left == 0
            A &= sw[None, :] & sw[:, None]
        return A

    # ------------------------------------------------------------ 一步
    def step(self):
        N, w = self.N, self.w
        swim = self.tum_left == 0
        if w > 0:
            A = self.adjacency()
            m = (A @ np.exp(1j * self.th)) / np.maximum(A.sum(1), 1)
            z = (1 - w) * np.exp(1j * self.th) + w * m
        else:
            z = np.exp(1j * self.th)
        new = np.angle(z) + self.eta * (self.rng.random(N) - 0.5)
        self.th = np.where(swim, new, self.th)

        # 翻滾中的菌：轉向
        tum = ~swim
        if tum.any():
            k = self.tum_left[tum]
            frac = 1.0 - (k - 1) / self.ts
            dth = (self.tum_to[tum] - self.tum_from[tum] + np.pi) % (2 * np.pi) - np.pi
            self.th[tum] = self.tum_from[tum] + frac * dth
            self.tum_left[tum] -= 1

        # 開始翻滾
        start = swim & (self.rng.random(N) < (1 - w) * self.p0)
        ns = int(start.sum())
        self.n_tumbles += ns
        if ns:
            target = self.rng.uniform(-np.pi, np.pi, ns)
            if self.ts == 0:
                self.th[start] = target
            else:
                self.tum_from[start] = self.th[start]
                self.tum_to[start] = target
                self.tum_left[start] = self.ts

        moving = self.tum_left == 0
        dx = self.v0 * np.c_[np.cos(self.th), np.sin(self.th)] * moving[:, None]
        self.unwrapped += dx
        self.pos = (self.pos + dx) % self.L
        self.t += 1

    def run(self, n):
        for _ in range(n):
            self.step()
        return self

    # ------------------------------------------------------------ 統計
    def order(self):
        return float(np.abs(np.exp(1j * self.th).mean()))

    def tumbling_fraction(self):
        return float((self.tum_left > 0).mean())

    def clusters(self):
        """距離 < r 連起來的群集大小（大到小）。"""
        A = csr_matrix(self.adjacency(only_swimming=False))
        _, lab = connected_components(A, directed=False)
        return np.sort(np.bincount(lab))[::-1]


# ---------------------------------------------------------------- 理論
def msd_persistent(n, v0, p, eta):
    """w = 0、瞬間翻滾的離散持續隨機行走：MSD(n) 的精確式。"""
    q = (1 - p) * np.sinc(eta / (2 * np.pi))          # np.sinc(x) = sin(πx)/(πx) → sin(η/2)/(η/2)
    m = np.arange(1, n)
    return v0 ** 2 * (n + 2 * np.sum((n - m) * q ** m))


def simulate(w, n_steps=1500, n_avg=500, seed=0, **kw):
    """回傳 (φ 時間序列, 末段平均 φ, 平均翻滾比例, 最大群集比例的末段平均)。"""
    s = RTVicsek(w=w, seed=seed, **kw)
    phi, big, tf = [], [], []
    for k in range(n_steps):
        s.step()
        phi.append(s.order())
        if k >= n_steps - n_avg:
            tf.append(s.tumbling_fraction())
            if k % 25 == 0:
                big.append(s.clusters()[0] / s.N)
    phi = np.array(phi)
    return phi, phi[-n_avg:].mean(), float(np.mean(tf)), float(np.mean(big))


# ---------------------------------------------------------------- 自我測試
def check():
    # 週期距離
    s = RTVicsek(N=60, L=5.0, seed=1)
    d = np.sqrt((s.displacement() ** 2).sum(-1))
    shifts = np.array([[a, b] for a in (-1, 0, 1) for b in (-1, 0, 1)]) * s.L
    brute = np.min(np.linalg.norm(s.pos[None, :, None, :] + shifts[None, None] - s.pos[:, None, None, :], axis=-1), axis=-1)
    assert np.allclose(d, brute)

    # 均勻亂向 E[φ²] = 1/N
    rng = np.random.default_rng(2)
    N = 50
    ph2 = np.abs(np.exp(1j * rng.uniform(-np.pi, np.pi, (20000, N))).mean(1)) ** 2
    assert abs(ph2.mean() * N - 1) < 0.03, ph2.mean() * N

    # w = 1、η = 0、全部同向 → φ ≡ 1
    s = RTVicsek(N=100, L=8.0, eta=0.0, w=1.0, seed=3, aligned=True).run(50)
    assert abs(s.order() - 1) < 1e-12 and s.n_tumbles == 0

    # w = 0、瞬間翻滾：MSD 精確式
    v0, p, eta, n = 0.15, 0.05, 0.4, 200
    s = RTVicsek(N=3000, L=20.0, v0=v0, eta=eta, p0=p, w=0.0, tumble_steps=0, seed=4)
    x0 = s.unwrapped.copy()
    s.run(n)
    msd = ((s.unwrapped - x0) ** 2).sum(1)
    th = msd_persistent(n, v0, p, eta)
    se = msd.std() / np.sqrt(s.N)
    print(f"MSD({n}) 模擬 {msd.mean():.3f}  精確式 {th:.3f}  (±{se:.3f})")
    assert abs(msd.mean() - th) < 4 * se
    # 翻滾次數 ≈ N·n·p0
    exp_t = s.N * n * p
    assert abs(s.n_tumbles - exp_t) < 4 * np.sqrt(exp_t), (s.n_tumbles, exp_t)
    print("rt_vicsek check OK")


if __name__ == "__main__":
    check()
