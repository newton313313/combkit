# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_bump.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_bump.py —— Tong《Kinetic Theory》第 1 章 Things Bumping Into Other Things 的數學（純 Python，不 import manim）。

單位：SI（三維主例）；二維硬球模擬用無因次單位（盒長 L = 1、<v^2> = 1、質量 1）。
貫穿主例：室溫氮氣 T = 300 K、P = 1 atm、m = 28.0134 u、動力學直徑 d = 3.7e-10 m（`N2`、`summary()`）。

Maxwell–Boltzmann（三維，(1.1)）
    maxwell(v, T, m)                  速率分佈 4 pi v^2 (m/2pi kT)^{3/2} e^{-mv^2/2kT}
    mean_speed(T, m)                  <v> = sqrt(8kT/(pi m))
    rms_speed(T, m)                   sqrt(<v^2>) = sqrt(3kT/m)
    rel_speed_rms(T, m)               sqrt(<v_rel^2>) = sqrt(2<v^2>) = sqrt(6kT/m)            (1.3)
    mean_rel_speed(T, m)              <|v1 - v2|> = sqrt(2) <v>
    moment_quad(k, T, m)              <v^k>（數值積分，第二法）
    sample_speeds(n, T, m, rng)       抽 n 個速率（三個常態分量），蒙地卡羅第三法
平均自由路徑與鬆弛時間（§1.1–1.2）
    number_density(P, T)              n = P / kT
    mean_free_path(n, d, dim=3, moving=False)
                                      三維 1/(n pi d^2) (1.2)；二維 1/(2 n d)（掃過寬 2d 的帶子）；moving=True 再除以 sqrt 2
    relaxation_time(l, vrel)          tau = l / vrel（書 4 用方均根相對速率）
    survival(t, w)                    沒撞到的機率 e^{-wt}；tau = ∫P dt = 1/w
    tau_at_T(T, n, d, m)              固定 n 改溫度：l 不變、tau ∝ T^{-1/2}
隨機行走與擴散（§1.3.1）
    walk_exact(N, m)                  N 步 ±1 行走停在 m 的精確機率 C(N,(N+m)/2)/2^N（m 與 N 同奇偶，否則 0）
    walk_gauss(N, m)                  (1.4) 的高斯近似 sqrt(2/(pi N)) e^{-m^2/2N}（因子 2 來自奇偶性）
    diffusion_kernel(x, t, D, dim=1)  擴散方程 (1.5) 的高斯解 (4 pi D t)^{-dim/2} e^{-x^2/4Dt}
    D_random_walk(l, tau, dim=3)      l^2/(2 dim tau)
    rms_displacement(D, t, dim=3)     sqrt(2 dim D t)：氣味擴散 1 秒、1 小時、1 天走多遠（summary 的 r_1s、r_1h、r_1d）
輸運係數（§1.3.2–1.3.4）
    eta_kinetic(m, n, l, vbar)        eta = (1/3) m n l <v>                                       (1.11)
    eta_angle_quad(m, n, l, T)        第二法：對 v、theta 直接積分「從 l cos(theta) 處飛來的動量流」
    kappa_kinetic(cV, l, vbar)        kappa = (1/3) c_V l <v>，c_V = (3/2) n k_B                  (1.13)
    diffusion_estimates(...)          (1.14) 三個擴散常數 (1/3) l<v>、eta/(mn)、kappa/c_V
    COS2_INTEGRAL                     ∫_0^pi cos^2(theta) sin(theta) d theta = 2/3
    REAL                              常見表值（300 K、1 atm）：N2 與 Ar 的 eta、kappa、自擴散，給「陷阱」用
主例
    N2                                dict：T, P, m, d
    summary()                         dict：全部主例數字（場景卡與講義的數字都從這裡取）
二維硬球（事件驅動，週期邊界；Sage 未對照，第二法是理論公式與另一種估計）
    HardDisks(N=50, L=1.0, d=0.03, seed=1)
        .run(tmax, t_skip=0, dt_grid=0.05, record_events_until=None)
                                      跑到 tmax；記錄 t_skip 之後開始的自由路徑／自由時間、格點時間的未折疊位置與速度、
                                      t <= record_events_until 的事件快照（畫動畫用）
        .positions_at(t)              (N,2) 折疊回盒子的位置（只在 record_events_until 之內）
        .events                       [(t, i, j), ...] 碰撞事件
        .free_paths / .free_times     numpy 陣列
        .tagged_segments(i, t0, t1)   第 i 顆在 [t0,t1] 的折線（未折疊座標）＋碰撞點
        .msd(lags) / .vacf(lags)      依時間原點平均的 <|r(t)-r(0)|^2> 與 <v(0)·v(t)>（格點時間）
    disk_sim(name)                    lru_cache 的固定模擬：'anim'（給動畫，t <= 6）、'stats'（統計，t = 400）
    disk_theory(N, L, d)              二維理論：n、填充率 eta、Enskog 接觸因子 chi、
                                      l0 = 1/(2 sqrt2 n d)、l_E = l0/chi、<v>、tau_E、D_E（Chapman–Enskog）、D_kin = l<v>/2
    maxwell2d(v, v2=1)                二維速率分佈（<v^2> = v2）：(2v/v2) e^{-v^2/v2}

check()：每個數字至少兩種算法；讀 codes/sage_check/kin_bump_sage.json 與 SageMath 對照。
"""
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import integrate

KB = 1.380649e-23            # J/K（精確）
AMU = 1.66053906660e-27      # kg
ATM = 101325.0               # Pa

N2 = {"T": 300.0, "P": ATM, "m": 28.0134 * AMU, "d": 3.7e-10}
AR = {"m": 39.948 * AMU}
COS2_INTEGRAL = 2.0 / 3.0

# 常見表值（300 K、1 atm；CRC／NIST 約值，三位有效）——只當「真實世界對照」，不是程式算出來的
REAL = {
    "N2": {"eta": 1.79e-5, "kappa": 0.0260, "D_self": 2.0e-5},
    "Ar": {"eta": 2.27e-5, "kappa": 0.0177},
}


# ---------------------------------------------------------------- Maxwell–Boltzmann
def maxwell(v, T, m):
    a = m / (2 * KB * T)
    return 4 * math.pi * v ** 2 * (a / math.pi) ** 1.5 * np.exp(-a * v ** 2)


def mean_speed(T, m):
    return math.sqrt(8 * KB * T / (math.pi * m))


def rms_speed(T, m):
    return math.sqrt(3 * KB * T / m)


def rel_speed_rms(T, m):
    return math.sqrt(6 * KB * T / m)


def mean_rel_speed(T, m):
    return math.sqrt(2) * mean_speed(T, m)


def moment_quad(k, T, m):
    vs = math.sqrt(KB * T / m)
    val, _ = integrate.quad(lambda v: v ** k * maxwell(v, T, m), 0, 40 * vs, limit=200)
    return val


def sample_speeds(n, T, m, rng=None):
    rng = np.random.default_rng(rng)
    return np.linalg.norm(rng.normal(0, math.sqrt(KB * T / m), size=(n, 3)), axis=1)


# ---------------------------------------------------------------- 自由路徑、鬆弛時間
def number_density(P, T):
    return P / (KB * T)


def mean_free_path(n, d, dim=3, moving=False):
    l = 1 / (n * math.pi * d ** 2) if dim == 3 else 1 / (2 * n * d)
    return l / math.sqrt(2) if moving else l


def relaxation_time(l, vrel):
    return l / vrel


def survival(t, w):
    return np.exp(-w * np.asarray(t, dtype=float))


def tau_at_T(T, n=None, d=N2["d"], m=N2["m"]):
    n = number_density(N2["P"], N2["T"]) if n is None else n
    return relaxation_time(mean_free_path(n, d), rel_speed_rms(T, m))


# ---------------------------------------------------------------- 隨機行走
def walk_exact(N, m):
    if (N + m) % 2 or abs(m) > N:
        return 0.0
    return math.comb(N, (N + m) // 2) / 2 ** N


def walk_gauss(N, m):
    return math.sqrt(2 / (math.pi * N)) * math.exp(-m * m / (2 * N))


def diffusion_kernel(x, t, D, dim=1):
    x = np.asarray(x, dtype=float)
    return (4 * math.pi * D * t) ** (-dim / 2) * np.exp(-x ** 2 / (4 * D * t))


def D_random_walk(l, tau, dim=3):
    return l * l / (2 * dim * tau)


def rms_displacement(D, t, dim=3):
    return math.sqrt(2 * dim * D * t)


# ---------------------------------------------------------------- 輸運係數
def eta_kinetic(m, n, l, vbar):
    return m * n * l * vbar / 3


def eta_angle_quad(m, n, l, T):
    """第二法：動量流 = n ∫d^3v f(v) (v cos th) · m (l cos th)（每單位速度梯度），對 v 與 th 直接積分。"""
    vs = math.sqrt(KB * T / m)                                     # 用 u = v/vs 無因次化（SI 的刻度太小，quad 會失準）

    def integrand(th, u):
        fu = (2 * math.pi) ** -1.5 * math.exp(-u * u / 2)              # 每單位 d^3u 的分佈
        return 2 * math.pi * u * u * math.sin(th) * fu * (u * math.cos(th)) * math.cos(th)

    val, _ = integrate.dblquad(integrand, 0, 40, 0, math.pi, epsabs=1e-13, epsrel=1e-12)
    return n * m * l * vs * val


def kappa_kinetic(cV, l, vbar):
    return cV * l * vbar / 3


def diffusion_estimates(m, n, l, vbar):
    cV = 1.5 * n * KB
    return {"D_kin": l * vbar / 3, "eta_over_mn": eta_kinetic(m, n, l, vbar) / (m * n),
            "kappa_over_cV": kappa_kinetic(cV, l, vbar) / cV}


# ---------------------------------------------------------------- 主例
def summary():
    T, P, m, d = N2["T"], N2["P"], N2["m"], N2["d"]
    n = number_density(P, T)
    l = mean_free_path(n, d)
    vbar, vrms, vrel = mean_speed(T, m), rms_speed(T, m), rel_speed_rms(T, m)
    tau = relaxation_time(l, vrel)
    eta = eta_kinetic(m, n, l, vbar)
    cV = 1.5 * n * KB
    kappa = kappa_kinetic(cV, l, vbar)
    De = diffusion_estimates(m, n, l, vbar)
    mAr = AR["m"]
    return {
        "n": n, "l": l, "l_over_d": l / d, "l_moving": mean_free_path(n, d, moving=True),
        "vbar": vbar, "vrms": vrms, "vrel_rms": vrel, "vrel_mean": mean_rel_speed(T, m),
        "tau": tau, "coll_per_s": 1 / tau,
        "tau_150": tau_at_T(150.0), "tau_77": tau_at_T(77.0),
        "eta": eta, "eta_half_density": eta_kinetic(m, n / 2, 2 * l, vbar),
        "cV": cV, "kappa": kappa, "D": De["D_kin"],
        "D_rw_rms": D_random_walk(l, tau),                       # l^2/(6 tau)，tau 用方均根相對速率
        "D_rw_mean": D_random_walk(l, l / vbar),                  # l^2/(6 tau)，tau = l/<v>
        "spacing": n ** (-1 / 3),
        "r_1s": rms_displacement(De["D_kin"], 1.0), "r_1h": rms_displacement(De["D_kin"], 3600.0),
        "r_1d": rms_displacement(De["D_kin"], 86400.0), "steps_1s": 1 / tau,                                 # 平均分子間距
        "eta_real_ratio": REAL["N2"]["eta"] / eta,
        "kappa_real_ratio": REAL["N2"]["kappa"] / kappa,
        "eucken_Ar": REAL["Ar"]["kappa"] * mAr / (REAL["Ar"]["eta"] * 1.5 * KB),   # kappa/(eta c_v)，粗估理論 = 1
    }


# ---------------------------------------------------------------- 二維硬球
def maxwell2d(v, v2=1.0):
    v = np.asarray(v, dtype=float)
    return 2 * v / v2 * np.exp(-v * v / v2)


def disk_theory(N=50, L=1.0, d=0.03, v2=1.0):
    n = N / L ** 2
    eta = n * math.pi * d * d / 4
    chi = (1 - 7 * eta / 16) / (1 - eta) ** 2                    # Henderson 的接觸值 g(d)
    l0 = 1 / (2 * math.sqrt(2) * n * d)
    lE = l0 / chi
    vbar = math.sqrt(math.pi * v2) / 2                            # 二維 Maxwell：<v> = sqrt(pi <v^2>)/2
    kT_m = v2 / 2
    DE = math.sqrt(kT_m / math.pi) / (2 * n * d * chi)           # Chapman–Enskog 一階
    return {"n": n, "eta": eta, "chi": chi, "l0": l0, "lE": lE, "l_static": 1 / (2 * n * d),
            "vbar": vbar, "tauE": lE / vbar, "DE": DE, "D_kin": lE * vbar / 2,
            "D_rw": D_random_walk(lE, lE / vbar, dim=2)}


class HardDisks:
    """二維等質量硬球、週期邊界、事件驅動（每步全對算碰撞時間，設預測上限避免漏掉別的映像）。"""

    def __init__(self, N=50, L=1.0, d=0.03, seed=1, v2=1.0, equal_speed=True):
        rng = np.random.default_rng(seed)
        self.N, self.L, self.d = N, L, d
        pos = []
        while len(pos) < N:
            p = rng.uniform(0, L, 2)
            if all(np.linalg.norm(self._mi(p - q)) > 1.05 * d for q in pos):
                pos.append(p)
        self.x = np.array(pos)                                     # 折疊位置
        th = rng.uniform(0, 2 * math.pi, N)
        sp = np.ones(N) if equal_speed else np.linalg.norm(rng.normal(size=(N, 2)), axis=1)
        v = np.c_[sp * np.cos(th), sp * np.sin(th)]
        v -= v.mean(axis=0)
        v *= math.sqrt(v2 / np.mean(np.sum(v * v, axis=1)))
        self.v = v
        self.t = 0.0
        self.xu = self.x.copy()                                    # 未折疊位置
        self.iu, self.ju = np.triu_indices(N, 1)

    def _mi(self, r):
        return r - self.L * np.round(r / self.L)

    def _next_collision(self):
        dr = self._mi(self.x[self.ju] - self.x[self.iu])
        dv = self.v[self.ju] - self.v[self.iu]
        b = np.sum(dr * dv, axis=1)
        vv = np.sum(dv * dv, axis=1)
        rr = np.sum(dr * dr, axis=1)
        disc = b * b - vv * (rr - self.d ** 2)
        ok = (b < 0) & (disc > 0)
        tc = np.full(len(b), np.inf)
        tc[ok] = (-b[ok] - np.sqrt(disc[ok])) / vv[ok]
        k = int(np.argmin(tc))
        return max(tc[k], 0.0), self.iu[k], self.ju[k]

    def _advance(self, dt):
        self.x = (self.x + self.v * dt) % self.L
        self.xu = self.xu + self.v * dt
        self.t += dt

    def run(self, tmax, t_skip=0.0, dt_grid=0.05, record_events_until=None):
        N = self.N
        vmax_rel = lambda: 2 * float(np.max(np.linalg.norm(self.v, axis=1)))
        horizon = lambda: (self.L / 2 - self.d) / vmax_rel()
        t_last = np.zeros(N)
        paths, times, events = [], [], []
        snaps = [(0.0, self.x.copy(), self.v.copy())]
        tag_pts = [[(0.0, self.xu[i].copy())] for i in range(N)]
        grid_t = np.arange(0, tmax + 1e-12, dt_grid)
        gx, gv = [], []
        gk = 0
        rec = record_events_until if record_events_until is not None else -1
        while self.t < tmax:
            tc, i, j = self._next_collision()
            h = horizon()
            step = min(tc, h, tmax - self.t)
            collide = tc <= h and self.t + tc <= tmax
            t_end = self.t + step
            while gk < len(grid_t) and grid_t[gk] <= t_end + 1e-15:
                self._advance(grid_t[gk] - self.t)
                gx.append(self.xu.copy())
                gv.append(self.v.copy())
                gk += 1
            self._advance(t_end - self.t)
            if not collide:
                continue
            n_hat = self._mi(self.x[j] - self.x[i]) / self.d
            for k in (i, j):                                       # 結束一段自由飛行
                if t_last[k] >= t_skip:
                    ft = self.t - t_last[k]
                    times.append(ft)
                    paths.append(ft * float(np.linalg.norm(self.v[k])))
                t_last[k] = self.t
            dvn = np.dot(self.v[j] - self.v[i], n_hat)
            self.v[i] += dvn * n_hat
            self.v[j] -= dvn * n_hat
            events.append((self.t, int(i), int(j)))
            if self.t <= rec:
                snaps.append((self.t, self.x.copy(), self.v.copy()))
                tag_pts[i].append((self.t, self.xu[i].copy()))
                tag_pts[j].append((self.t, self.xu[j].copy()))
        self.free_paths, self.free_times = np.array(paths), np.array(times)
        self.events = events
        self.snaps = snaps
        self.tag_pts = tag_pts
        self.rec_until = rec
        self.grid_t = grid_t[:len(gx)]
        self.grid_x, self.grid_v = np.array(gx), np.array(gv)
        self.final_speeds = np.linalg.norm(self.v, axis=1)
        return self

    def positions_at(self, t):
        assert t <= self.rec_until + 1e-12, "超出記錄事件的時間範圍"
        ts = [s[0] for s in self.snaps]
        k = int(np.searchsorted(ts, t, side="right")) - 1
        t0, x0, v0 = self.snaps[k]
        return (x0 + v0 * (t - t0)) % self.L

    def tagged_segments(self, i, t0=0.0, t1=None):
        """第 i 顆的轉折點（未折疊座標，含起訖）：[(t, xy), ...]；只在 record_events_until 之內。"""
        t1 = self.rec_until if t1 is None else t1
        pts = [p for p in self.tag_pts[i] if t0 <= p[0] <= t1]
        ts = [s[0] for s in self.snaps]

        def unwrapped_at(t):
            # 從最後一個轉折點直線外插（轉折點之間是直線）
            prev = [p for p in self.tag_pts[i] if p[0] <= t][-1]
            kk = int(np.searchsorted(ts, prev[0], side="right")) - 1
            return prev[1] + self.snaps[kk][2][i] * (t - prev[0])

        out = [(t0, unwrapped_at(t0))] + [p for p in pts if p[0] > t0] + [(t1, unwrapped_at(t1))]
        return out

    def msd(self, lags):
        X = self.grid_x
        return np.array([np.mean(np.sum((X[k:] - X[:-k]) ** 2, axis=2)) if k else 0.0 for k in lags])

    def vacf(self, lags):
        V = self.grid_v
        return np.array([np.mean(np.sum(V[k:] * V[:len(V) - k], axis=2)) for k in lags])


@lru_cache(maxsize=None)
def disk_sim(name="anim"):
    if name == "anim":
        return HardDisks(N=50, L=1.0, d=0.03, seed=1).run(6.0, t_skip=0.0, dt_grid=0.05, record_events_until=6.0)
    if name == "stats":
        return HardDisks(N=50, L=1.0, d=0.03, seed=2).run(400.0, t_skip=20.0, dt_grid=0.05)
    raise ValueError(name)


@lru_cache(maxsize=None)
def disk_stats():
    """統計模擬的摘要（給場景與講義）：平均自由路徑、自由時間、速率二次動差、D 的兩種估計。"""
    S = disk_sim("stats")
    th = disk_theory()
    dtg = S.grid_t[1] - S.grid_t[0]
    k0 = int(round(20.0 / dtg))
    lags = np.arange(0, int(round(10.0 / dtg)) + 1)
    X = S.grid_x[k0:]
    V = S.grid_v[k0:]
    msd = np.array([np.mean(np.sum((X[k:] - X[:-k]) ** 2, axis=2)) if k else 0.0 for k in lags])
    vac = np.array([np.mean(np.sum(V[k:] * V[:len(V) - k], axis=2)) for k in lags])
    tl = lags * dtg
    fit = (tl >= 4.0)
    slope = np.polyfit(tl[fit], msd[fit], 1)[0]
    D_msd = slope / 4
    D_gk = integrate.trapezoid(vac, tl) / 2
    fp, ft = S.free_paths, S.free_times
    sp = np.linalg.norm(V, axis=2).ravel()
    return {"l_sim": float(fp.mean()), "l_se": float(fp.std() / math.sqrt(len(fp))), "n_paths": len(fp),
            "tau_sim": float(ft.mean()), "vbar_sim": float(sp.mean()), "v2_sim": float(np.mean(sp ** 2)),
            "D_msd": float(D_msd), "D_gk": float(D_gk), "lags": tl, "msd": msd, "vacf": vac,
            "free_times": ft, "free_paths": fp, "speeds": sp, "theory": th}


# ---------------------------------------------------------------- 自我測試
def _sage_json():
    import json
    here = Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kin_bump_sage.json",       # tong_kinetic：codes/sage_check/
               here / "sage_check" / "kin_bump_sage.json"):             # combkit：combkit/sage_check/
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check(fast=False):
    T, m, d = N2["T"], N2["m"], N2["d"]
    S = summary()
    # Maxwell：三種算法
    assert abs(moment_quad(0, T, m) - 1) < 1e-9
    assert abs(moment_quad(1, T, m) / S["vbar"] - 1) < 1e-9
    assert abs(math.sqrt(moment_quad(2, T, m)) / S["vrms"] - 1) < 1e-9
    sp = sample_speeds(400000, T, m, rng=7)
    assert abs(sp.mean() / S["vbar"] - 1) < 3e-3 and abs(math.sqrt(np.mean(sp ** 2)) / S["vrms"] - 1) < 3e-3
    rng = np.random.default_rng(8)
    s = math.sqrt(KB * T / m)
    rel = np.linalg.norm(rng.normal(0, s, (400000, 3)) - rng.normal(0, s, (400000, 3)), axis=1)
    assert abs(rel.mean() / S["vrel_mean"] - 1) < 3e-3 and abs(math.sqrt(np.mean(rel ** 2)) / S["vrel_rms"] - 1) < 3e-3
    # 主例數字（plan_ch01 的表）
    for key, target, fmt in [("n", "2.446e+25", ".3e"), ("l", "9.50e-08", ".2e"), ("vrel_mean", "673.4", ".1f"), ("l_moving", "6.72e-08", ".2e"), ("vbar", "476.2", ".1f"),
                             ("vrms", "516.8", ".1f"), ("vrel_rms", "730.9", ".1f"), ("tau", "1.30e-10", ".2e"),
                             ("eta", "1.72e-05", ".2e"), ("kappa", "7.64e-03", ".2e"), ("D", "1.51e-05", ".2e"),
                             ("tau_150", "1.84e-10", ".2e"), ("tau_77", "2.57e-10", ".2e"), ("coll_per_s", "7.69e+09", ".2e")]:
        assert format(S[key], fmt) == target, (key, format(S[key], fmt))
    assert round(S["l_over_d"]) == 257
    # 第二法：l 從「掃過的圓柱體積 = 1/n」；tau 從 T^{-1/2} 標度
    assert abs(S["n"] * math.pi * d * d * S["l"] - 1) < 1e-12
    assert abs(S["tau_77"] / S["tau"] - math.sqrt(300 / 77)) < 1e-12
    # 存活機率：tau = ∫ e^{-wt} dt = 1/w
    w = 1 / S["tau"]
    val, _ = integrate.quad(lambda u: float(survival(u * S["tau"], w)), 0, 60)      # t = u·tau（避免 1e-10 的刻度）
    assert abs(val - 1) < 1e-9
    # 隨機行走 (1.4)
    tab = [(10, 0, "0.2461", "0.2523"), (10, 2, "0.2051", "0.2066"), (10, 4, "0.1172", "0.1134"),
           (10, 6, "0.0439", "0.0417"), (100, 10, "0.0485", "0.0484")]
    for N, mm, ex, ga in tab:
        assert f"{walk_exact(N, mm):.4f}" == ex and f"{walk_gauss(N, mm):.4f}" == ga, (N, mm)
    assert abs(sum(walk_exact(10, k) for k in range(-10, 11)) - 1) < 1e-15
    # 擴散核滿足擴散方程（有限差分）
    D0, x0, t0, h = 0.7, 0.4, 1.3, 1e-4
    dt_ = (diffusion_kernel(x0, t0 + h, D0) - diffusion_kernel(x0, t0 - h, D0)) / (2 * h)
    dxx = (diffusion_kernel(x0 + h, t0, D0) - 2 * diffusion_kernel(x0, t0, D0) + diffusion_kernel(x0 - h, t0, D0)) / h ** 2
    assert abs(dt_ - D0 * dxx) < 1e-5
    # 黏滯：公式 vs 角度積分；密度減半不變
    n, l = S["n"], S["l"]
    assert abs(eta_angle_quad(m, n, l, T) / S["eta"] - 1) < 1e-6
    assert abs(S["eta_half_density"] / S["eta"] - 1) < 1e-12
    val, _ = integrate.quad(lambda th: math.cos(th) ** 2 * math.sin(th), 0, math.pi)
    assert abs(val - COS2_INTEGRAL) < 1e-14
    De = diffusion_estimates(m, n, l, S["vbar"])
    assert abs(De["eta_over_mn"] / De["D_kin"] - 1) < 1e-12 and abs(De["kappa_over_cV"] / De["D_kin"] - 1) < 1e-12
    assert f"{S['r_1s']*1e3:.2f}" == "9.51" and f"{S['r_1h']:.3f}" == "0.571" and f"{S['r_1d']:.2f}" == "2.80"
    assert abs(S["r_1d"] / S["r_1s"] - math.sqrt(86400)) < 1e-9
    assert f"{S['D_rw_rms']:.3e}" == "1.158e-05" and f"{S['D_rw_mean']:.3e}" == "7.543e-06"
    # Sage 對照
    sj = _sage_json()
    if sj:
        assert abs(sj["vbar_N2"] / S["vbar"] - 1) < 1e-12
        assert abs(sj["vrms_N2"] / S["vrms"] - 1) < 1e-12
        assert abs(sj["vrel_mean_over_vbar"] - math.sqrt(2)) < 1e-12
        assert sj["norm_ok"] and sj["vrel_rms_ok"] and sj["cos2"] == "2/3" and sj["kernel_ok"] and sj["stirling_ok"]
        assert abs(sj["walk_10_0"] - walk_exact(10, 0)) < 1e-15
        assert abs(sj["eta_N2"] / S["eta"] - 1) < 1e-10 and abs(sj["kappa_N2"] / S["kappa"] - 1) < 1e-10
        assert abs(sj["l_N2"] / S["l"] - 1) < 1e-12
        assert abs(sj["vbar2d"] - disk_theory()["vbar"]) < 1e-12
        assert sj["eta_angle"] == "1/3"
    if fast:
        return True, bool(sj)
    # 二維硬球：模擬 vs 理論（Sage 未對照）
    th = disk_theory()
    st = disk_stats()
    assert abs(st["v2_sim"] - 1) < 1e-9                               # 能量守恆
    assert abs(st["vbar_sim"] / th["vbar"] - 1) < 0.01                 # 二維 Maxwell
    assert abs(st["l_sim"] / th["lE"] - 1) < 0.04, (st["l_sim"], th["lE"])
    assert abs(st["D_msd"] / st["D_gk"] - 1) < 0.08, (st["D_msd"], st["D_gk"])
    assert abs(st["D_msd"] / th["DE"] - 1) < 0.12, (st["D_msd"], th["DE"])
    A = disk_sim("anim")
    assert len(A.events) <= 1200
    return True, bool(sj)


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    import time
    t0 = time.time()
    ok, sage = check()
    st = disk_stats()
    th = st["theory"]
    print(f"二維：l_sim={st['l_sim']:.4f}±{st['l_se']:.4f}  l_E={th['lE']:.4f}  l0={th['l0']:.4f}  chi={th['chi']:.4f}  "
          f"tau_sim={st['tau_sim']:.4f}  tauE={th['tauE']:.4f}  D_msd={st['D_msd']:.4f}  D_gk={st['D_gk']:.4f}  "
          f"DE={th['DE']:.4f}  D_kin={th['D_kin']:.4f}  events(anim)={len(disk_sim('anim').events)}  ({time.time()-t0:.1f}s)")
    print("kin_bump：第 1 章數學全部驗證通過" + ("（含 SageMath 對照）" if sage else "（Sage 未對照：找不到 kin_bump_sage.json）"))
