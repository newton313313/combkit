# 由 combkit/tools/sync_from_sugiyama_ring.py 從 sugiyama_ring 專案的 codes/utils/ring_ovm.py 複製；請改 sugiyama_ring 那份再同步。
r"""
ring_ovm.py —— sugiyama_ring 的數學模組（純 Python，不用 manim；檔尾 check() 是自我測試）

（相對路徑以 C:\mypython\manim\projects\sugiyama_ring\codes\ 為基準。）
來源：C:\MyFortran\workspall\traffic027\...\ring_traffic_sugiyama\traffic_model.py（2026-10-29 複製；traffic027 只讀不改），
加上場景與導讀要用的小函式（有限 N 門檻、c_lin、基本圖、負擴散、Rankine–Hugoniot、塞車團中心、最快模態）。

模型（理論筆記式 (1)、(2)、(20)）：
    dx_i/dt = v_i,   tau * dv_i/dt (t) = V(s_i(t - tau_r)) - v_i(t),
    V(s) = vmax * (tanh((g - d)/w) + tanh(d/w)) / (1 + tanh(d/w)),  g = max(s - car_length - standstill_gap, 0)
主設定 Config()：N = 22、L = 230 m、tau = 0.15 s、tau_r = 0.3 s（塞車波速約 -18.5 km/h、最小淨車距約 0.07 m）。
無延遲基準 BASELINE：tau = 0.46 s、tau_r = 0（波速約 -23.1 km/h、最小淨車距約 0.59 m）。
單位：距離 m、時間 s、速度 m/s、密度 輛/km（km/h 另外註明）。

    python utils/ring_ovm.py      （在 codes\ 裡）自我測試，最後一行印出「ring_ovm：全部驗證通過」
"""
from dataclasses import dataclass
from typing import Optional
import numpy as np


@dataclass(frozen=True)
class Config:
    n: int = 22
    length: float = 230.0
    car_length: float = 4.5          # vehicle length [m]
    standstill_gap: float = 2.5      # desired speed is 0 for net gap <= this [m]
    vmax: float = 10.756433653344303  # gives V(L/N) = 30 km/h exactly
    optimal_distance: float = 1.5    # measured beyond the standstill gap [m]
    transition_width: float = 2.5
    relaxation_time: float = 0.15
    reaction_time: float = 0.3       # driver delay tau_r [s]; 0 or >= dt (see simulate)
    t_end: float = 540.0
    dt: float = 0.15
    output_dt: float = 0.75
    perturbation: float = 0.05
    seed: int = 7
    random_jitter: float = 0.0


def _effective_gap(headway, cfg: Config):
    return np.asarray(headway) - cfg.car_length - cfg.standstill_gap


def optimal_velocity(headway, cfg: Config):
    """OV law of the front-to-front headway; V=0 for net gap <= standstill_gap."""
    g = np.maximum(_effective_gap(headway, cfg), 0.0)
    base = np.tanh(cfg.optimal_distance / cfg.transition_width)
    return cfg.vmax * (np.tanh((g - cfg.optimal_distance) / cfg.transition_width) + base) / (1.0 + base)


def optimal_velocity_derivative(headway, cfg: Config):
    g = _effective_gap(headway, cfg)
    z = (g - cfg.optimal_distance) / cfg.transition_width
    base = np.tanh(cfg.optimal_distance / cfg.transition_width)
    dv = cfg.vmax / cfg.transition_width * (1 - np.tanh(z) ** 2) / (1.0 + base)
    return np.where(g > 0, dv, 0.0)


def get_headway(x, length):
    h = np.roll(x, -1, axis=-1) - x
    h[..., -1] += length
    return h


@dataclass
class Simulation:
    time: np.ndarray
    x: np.ndarray  # unwrapped ordered positions, shape [time, cars]
    v: np.ndarray  # velocities
    cfg: Config

    @property
    def headway(self):
        return get_headway(self.x, self.cfg.length)

    @property
    def net_gap(self):
        """Bumper-to-bumper distance [m]; negative means a collision."""
        return self.headway - self.cfg.car_length

    @property
    def density(self):
        return 1000.0 * self.cfg.n / self.cfg.length


def simulate(cfg: Config, initial_x: Optional[np.ndarray] = None,
             initial_v: Optional[np.ndarray] = None) -> Simulation:
    """Fourth-order Runge-Kutta integration with periodic boundary conditions.

    With cfg.reaction_time = tau_r > 0 the model is the delay differential
    equation tau * dv_i/dt (t) = V(s_i(t - tau_r)) - v_i(t): drivers respond to
    the headway they saw tau_r seconds ago. Delayed positions are taken from the
    stored trajectory by cubic Hermite interpolation (exact derivative v is
    known), so the scheme keeps O(dt^4) accuracy. Before t = 0 every car is
    assumed to have moved uniformly with its initial speed. tau_r must be 0 or
    >= dt so that every delayed time lies in the already computed past.
    """
    if cfg.n < 3 or cfg.dt <= 0 or cfg.output_dt < cfg.dt:
        raise ValueError('Need n>=3 and 0<dt<=output_dt')
    stride = int(round(cfg.output_dt / cfg.dt))
    if not np.isclose(cfg.output_dt, stride * cfg.dt):
        raise ValueError('output_dt must be an integer multiple of dt')
    tau_r = cfg.reaction_time
    if tau_r < 0 or (0 < tau_r < cfg.dt - 1e-12):
        raise ValueError('reaction_time must be 0 or >= dt')
    if initial_x is None:
        x = np.arange(cfg.n, dtype=float) * (cfg.length / cfg.n)
        if cfg.random_jitter:
            rng = np.random.default_rng(cfg.seed)
            x += rng.normal(0, cfg.random_jitter, cfg.n)
        x[0] += cfg.perturbation  # introduce a small local displacement
    else:
        x = np.asarray(initial_x, dtype=float).copy()
        if x.shape != (cfg.n,):
            raise ValueError('initial_x must have shape (n,)')
    v = (np.full(cfg.n, float(optimal_velocity(cfg.length / cfg.n, cfg)))
         if initial_v is None else np.asarray(initial_v, dtype=float).copy())
    steps = round(cfg.t_end / cfg.dt)
    out_x, out_v, out_t = [], [], []
    dt = cfg.dt
    hist_x = np.empty((steps + 1, cfg.n))
    hist_v = np.empty((steps + 1, cfg.n))
    x0, v0 = x.copy(), v.copy()

    def delayed_x(td, step):
        """Positions at time td <= step*dt from the stored history."""
        if td <= 0:
            return x0 + v0 * td
        k = min(int(td // dt), step - 1)
        th = (td - k * dt) / dt
        h00, h10 = 2*th**3 - 3*th**2 + 1, th**3 - 2*th**2 + th
        h01, h11 = -2*th**3 + 3*th**2, th**3 - th**2
        return (h00 * hist_x[k] + h10 * dt * hist_v[k]
                + h01 * hist_x[k + 1] + h11 * dt * hist_v[k + 1])

    def rhs(xx, vv, t, step):
        seen = xx if tau_r == 0 else delayed_x(t - tau_r, step)
        h = get_headway(seen, cfg.length)
        return vv, (optimal_velocity(h, cfg) - vv) / cfg.relaxation_time

    for step in range(steps + 1):
        hist_x[step], hist_v[step] = x, v
        if step % stride == 0 or step == steps:
            out_x.append(x.copy())
            out_v.append(v.copy())
            out_t.append(step * dt)
        if step == steps:
            break
        t = step * dt
        k1x, k1v = rhs(x, v, t, step)
        k2x, k2v = rhs(x + dt * k1x / 2, v + dt * k1v / 2, t + dt / 2, step)
        k3x, k3v = rhs(x + dt * k2x / 2, v + dt * k2v / 2, t + dt / 2, step)
        k4x, k4v = rhs(x + dt * k3x, v + dt * k3v, t + dt, step)
        x = x + (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x)
        v = v + (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v)
    return Simulation(np.asarray(out_t), np.asarray(out_x), np.asarray(out_v), cfg)


def local_density(sim: Simulation, grid: np.ndarray, sigma=5.0,
                  time_stride=3):
    """Gaussian smoothed number density [vehicles/km] on a periodic ring."""
    xmod = np.mod(sim.x[::time_stride], sim.cfg.length)
    g = np.asarray(grid, dtype=float)
    dx = ((g[None, :, None] - xmod[:, None, :] + sim.cfg.length / 2)
          % sim.cfg.length) - sim.cfg.length / 2
    return (np.exp(-0.5*(dx/sigma)**2).sum(axis=-1)
            / (np.sqrt(2*np.pi)*sigma) * 1000)


def jam_wave_position(sim: Simulation, cutoff=5.0):
    """Circular weighted centroid of low-speed cars, unwrapped in space.

    Meaningful only after a clear localized jam has formed. Early-time phases
    can be noisy when vehicles are nearly uniform.
    """
    w = np.maximum(0, cutoff - sim.v)
    complex_amplitude = np.sum(w * np.exp(2j*np.pi*sim.x/sim.cfg.length), axis=1)
    phase = np.unwrap(np.angle(complex_amplitude))
    xjam = phase * sim.cfg.length / (2*np.pi)
    return xjam, np.abs(complex_amplitude)


def estimate_wave_speed(sim: Simulation, start=260.0, end=500.0):
    center, amp = jam_wave_position(sim)
    sel = (sim.time >= start) & (sim.time <= min(end,sim.time[-1])) & (amp > 2)
    if sel.sum() < 10:
        return float('nan'), center
    slope, _ = np.polyfit(sim.time[sel], center[sel], 1)
    return float(slope), center


def wave_diagnostics(sim: Simulation, tail=300.0):
    """Speed and shape of the saturated stop-and-go pattern over the last `tail` s.

    Use a fine output_dt (e.g. = dt) so departure times are resolved. Key idea:
    a steady pattern moves back by one car every `lag` seconds, i.e. car i at
    t + lag repeats what car i+1 did at t, shifted by c*lag. Averaging that
    over a cycle gives the exact identity c = <v> - <h>/lag, which works even
    with several jams. If jammed cars stop at headway h_jam, the jam front
    moves back h_jam per lag, so also c = -h_jam/lag (Newell's relation).
    """
    sel = sim.time >= sim.time[-1] - tail
    t, v, h = sim.time[sel], sim.v[sel], sim.headway[sel]
    n, L = sim.cfg.n, sim.cfg.length
    lo, hi = np.percentile(v, [5, 95])
    out = dict(v_mean=float(v.mean()), h_mean=L / n, v_low=float(lo), v_high=float(hi),
               min_net_gap=float(sim.net_gap[sel].min()), jammed=bool(hi - lo > .5))
    nan_keys = ('lag', 'c_identity', 'c_newell', 'h_jam', 'h_free', 'jam_cars', 'n_jams',
                'cycle', 'startup')
    if not out['jammed']:
        out.update(dict.fromkeys(nan_keys, float('nan')))
        return out
    vth = (lo + hi) / 2
    dep = []  # upward crossings of the mid speed = departures from a jam
    for j in range(n):
        k = np.nonzero((v[:-1, j] < vth) & (v[1:, j] >= vth))[0]
        dep.append(t[k] + (vth - v[k, j]) / (v[k + 1, j] - v[k, j]) * (t[k + 1] - t[k]))
    lags, cycles = [], []
    for j in range(n):
        lead = dep[(j + 1) % n]  # car j+1 is the one in front of car j
        for td in dep[j]:
            prior = lead[lead < td]
            if prior.size:
                lags.append(td - prior[-1])
        if dep[j].size > 1:
            cycles.extend(np.diff(dep[j]))
    lag = float(np.median(lags)) if lags else float('nan')
    slow = v < vth
    stopped = v < lo + .1 * (hi - lo)
    free = v > lo + .9 * (hi - lo)
    out.update(lag=lag,
               c_identity=out['v_mean'] - out['h_mean'] / lag,
               h_jam=float(np.median(h[stopped])), h_free=float(np.median(h[free])),
               jam_cars=float(slow.sum(axis=1).mean()),
               n_jams=float(np.median(np.sum(slow & ~np.roll(slow, 1, axis=1), axis=1))),
               cycle=float(np.median(cycles)) if cycles else float('nan'),
               startup=lag - sim.cfg.reaction_time)
    out['c_newell'] = -out['h_jam'] / lag
    return out


def linear_growth_rates(cfg: Config, k=None):
    """Exact linear eigenvalues about the uniformly moving OV state.

    lambda**2 + lambda / tau = V'(s0)/tau * exp(-lambda*tau_r) * (exp(ik)-1);
    closed form for tau_r = 0, Newton continuation in tau_r otherwise.
    """
    if k is None:
        k = 2*np.pi * np.arange(cfg.n)/cfg.n
    D = float(optimal_velocity_derivative(cfg.length/cfg.n,cfg))
    disc = (1/cfg.relaxation_time)**2 + (4*D/cfg.relaxation_time)*(np.exp(1j*k)-1)
    root = np.sqrt(disc)
    plus, minus = (-1/cfg.relaxation_time + root)/2, (-1/cfg.relaxation_time-root)/2
    if cfg.reaction_time > 0:
        plus, minus = (_continue_delay_root(cfg, D, k, r) for r in (plus, minus))
    return plus, minus


def _continue_delay_root(cfg: Config, D, k, sigma, newton=30, tol=1e-12):
    """Follow a root of tau*s^2 + s = D*exp(-s*tau_r)*(exp(ik)-1) from tau_r=0.

    The delay equation has infinitely many roots; the two followed here are the
    continuations of the undelayed pair, which carry the traffic instability.
    Small continuation steps keep Newton inside the basin of the followed root,
    so the step count is refined until the end residual is at round-off level.
    """
    tau, c = cfg.relaxation_time, D * (np.exp(1j * np.asarray(k)) - 1)
    for steps in (40, 160, 640):
        s = np.asarray(sigma, dtype=complex).copy()
        for r in np.linspace(0, cfg.reaction_time, steps + 1)[1:]:
            for _ in range(newton):
                e = c * np.exp(-s * r)
                step = (tau * s**2 + s - e) / (2 * tau * s + 1 + r * e)
                s = s - step
                if np.max(np.abs(step)) < tol:
                    break
        resid = np.abs(tau * s**2 + s - c * np.exp(-s * cfg.reaction_time))
        if np.max(resid) < 1e-9:
            return s
    raise RuntimeError(f'Delay root continuation did not converge (residual {np.max(resid):.1e})')


def stability_margin(cfg: Config):
    """Long-wavelength instability if 2*(tau + tau_r)*V'(s0) > 1."""
    return 2*(cfg.relaxation_time + cfg.reaction_time)*float(optimal_velocity_derivative(cfg.length/cfg.n,cfg))


def validate(sim: Simulation):
    min_headway = float(np.min(sim.headway))
    min_gap = float(np.min(sim.net_gap))
    min_v = float(np.min(sim.v))
    if min_gap < 0:
        raise RuntimeError(f'Collision: minimum net gap {min_gap:.3f}m '
                           f'(car length {sim.cfg.car_length}m). Try different parameters.')
    if min_v < -1.e-4:
        raise RuntimeError(f'Model produced reverse-moving cars: min speed {min_v:.4f}m/s')
    return {'min_headway_m': min_headway, 'min_net_gap_m': min_gap,
            'car_length_m': sim.cfg.car_length, 'min_speed_m_s': min_v,
            'max_speed_m_s': float(np.max(sim.v)),
            'speed_std_final_m_s': float(np.std(sim.v[-1])),
            'conservation_error_m': float(np.max(np.abs(sim.headway.sum(axis=-1)-sim.cfg.length)))}


# ============================================================================= 以下為 sugiyama_ring 新增（2026-10-29）
from dataclasses import replace  # noqa: E402
from functools import lru_cache  # noqa: E402

KMH = 3.6                                   # m/s → km/h
BASELINE = Config(relaxation_time=0.46, reaction_time=0.0)   # 無延遲基準（筆記 9.1）


def s0(cfg: Config = Config()):
    """均勻車頭距 L/N [m]。"""
    return cfg.length / cfg.n


def v0(cfg: Config = Config()):
    """均勻流車速 V(L/N) [m/s]。"""
    return float(optimal_velocity(s0(cfg), cfg))


def slope(cfg: Config = Config()):
    """A = V'(s0) [1/s]。"""
    return float(optimal_velocity_derivative(s0(cfg), cfg))


def finite_n_threshold(n=22):
    """無延遲時第 m = 1 模態的中性穩定門檻：tau*A > 1/(1 + cos(2 pi / N))（筆記式 (9)）。"""
    return 1.0 / (1.0 + np.cos(2 * np.pi / n))


def c_lin(cfg: Config = Config()):
    """長波線性相速度 v0 - s0 V'(s0) [m/s]（筆記式 (10)；與 tau、tau_r 無關）。"""
    return v0(cfg) - s0(cfg) * slope(cfg)


def growth_longwave(cfg: Config, q):
    """長波展開 sigma_+(q) ≈ i A q + A[(tau + tau_r) A - 1/2] q^2（筆記式 (6)、(22)）。"""
    A = slope(cfg)
    return 1j * A * q + A * ((cfg.relaxation_time + cfg.reaction_time) * A - 0.5) * q ** 2


def d_eff(cfg: Config = Config()):
    """長波有效擴散係數 s0^2 A (1/2 - (tau + tau_r) A) [m^2/s]（筆記式 (16)；負值 = 負擴散）。"""
    A = slope(cfg)
    return s0(cfg) ** 2 * A * (0.5 - (cfg.relaxation_time + cfg.reaction_time) * A)


def flow_uniform(rho_per_km, cfg: Config = Config()):
    """均勻流分支的流量 Q(rho) = rho V(1/rho) [輛/h]；rho 單位 輛/km。"""
    rho = np.asarray(rho_per_km, float)
    return rho * np.asarray(optimal_velocity(1000.0 / rho, cfg)) * KMH


def kinematic_speed(rho_per_km, cfg: Config = Config()):
    """dQ/drho = V(s) - s V'(s)，s = 1/rho [m/s]（筆記式 (14)）。"""
    s = 1000.0 / np.asarray(rho_per_km, float)
    return np.asarray(optimal_velocity(s, cfg)) - s * np.asarray(optimal_velocity_derivative(s, cfg))


def rankine_hugoniot(rho1, q1, rho2, q2):
    """c = (Q2 - Q1)/(rho2 - rho1)；rho 輛/km、Q 輛/h → km/h（筆記式 (18)）。"""
    return (q2 - q1) / (rho2 - rho1)


def fastest_mode(cfg: Config = Config()):
    """最快成長的線性模態 (m*, Re sigma, 實驗室相速度 m/s)，m 取 1..N/2。"""
    m = np.arange(1, cfg.n // 2 + 1)
    sig = linear_growth_rates(cfg, 2 * np.pi * m / cfg.n)[0]
    k = int(np.argmax(sig.real))
    c = v0(cfg) - s0(cfg) * sig[k].imag / (2 * np.pi * m[k] / cfg.n)
    return int(m[k]), float(sig[k].real), float(c)


def mode_table(cfg: Config = Config()):
    """各模態 m = 1..N/2：(m, Re sigma, Im sigma, 相速度 km/h)。"""
    m = np.arange(1, cfg.n // 2 + 1)
    q = 2 * np.pi * m / cfg.n
    sig = linear_growth_rates(cfg, q)[0]
    c = (v0(cfg) - s0(cfg) * sig.imag / q) * KMH
    return [(int(a), float(b.real), float(b.imag), float(d)) for a, b, d in zip(m, sig, c)]


@lru_cache(maxsize=8)
def run(cfg: Config = Config(), output_dt: float = 0.15, t_end: float = 540.0):
    """有快取的模擬（場景重複呼叫不重算）。output_dt 預設 = dt，畫動畫才順。"""
    return simulate(replace(cfg, output_dt=output_dt, t_end=t_end))


def jam_speed_threshold(sim: Simulation):
    lo, hi = np.percentile(sim.v, [5, 95])
    return (lo + hi) / 2


def jam_centers(sim: Simulation, i, vth=None):
    """第 i 個輸出時刻每個塞車團（連續的慢車）的中心位置 [m, mod L]。單一圓周重心在兩團時會落在中間，所以逐團算。"""
    vth = jam_speed_threshold(sim) if vth is None else vth
    slow = sim.v[i] < vth
    if slow.all() or not slow.any():
        return np.array([])
    L = sim.cfg.length
    start = int(np.nonzero(slow & ~np.roll(slow, 1))[0][0])
    order = np.roll(np.arange(sim.cfg.n), -start)
    centers, run_ = [], []
    for j in list(order) + [order[0]]:
        if slow[j] and len(run_) < sim.cfg.n:
            run_.append(j)
        elif run_:
            ang = np.angle(np.mean(np.exp(2j * np.pi * sim.x[i, run_] / L)))
            centers.append((ang * L / (2 * np.pi)) % L)
            run_ = []
    return np.array(centers)


def onset_time(sim: Simulation, threshold=1.0):
    """車速標準差第一次超過 threshold [m/s] 的時刻。"""
    sd = sim.v.std(axis=1)
    return float(sim.time[np.argmax(sd > threshold)]) if (sd > threshold).any() else float('nan')


@lru_cache(maxsize=1)
def screen_numbers():
    """場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。"""
    main, base = Config(), BASELINE
    sm, sb = run(main), run(base)
    dm, db = wave_diagnostics(sm), wave_diagnostics(sb)
    m_star, rate, c_fast = fastest_mode(main)
    mb, rb, cb = fastest_mode(base)
    return {
        "N": main.n, "L": main.length, "s0": s0(main), "rho0": 1000 * main.n / main.length,
        "v0_kmh": v0(main) * KMH, "A": slope(main), "vmax_kmh": main.vmax * KMH,
        "thr_N22": finite_n_threshold(22), "tauA_base": base.relaxation_time * slope(base),
        "tauA_main": (main.relaxation_time + main.reaction_time) * slope(main),
        "margin_main": stability_margin(main), "margin_base": stability_margin(base),
        "c_lin_kmh": c_lin(main) * KMH, "d_eff_main": d_eff(main), "d_eff_base": d_eff(base),
        "wave_main_kmh": dm["c_identity"] * KMH, "wave_base_kmh": db["c_identity"] * KMH,
        "newell_main_kmh": dm["c_newell"] * KMH,
        "gap_main": float(sm.net_gap.min()), "gap_base": float(sb.net_gap.min()),
        "lag_main": dm["lag"], "startup_main": dm["startup"], "h_jam_main": dm["h_jam"],
        "h_free_main": dm["h_free"], "vmean_main_kmh": dm["v_mean"] * KMH,
        "jams_main": dm["n_jams"], "jams_base": db["n_jams"],
        "onset_main": onset_time(sm), "onset_base": onset_time(sb),
        "m_star_main": m_star, "rate_main": rate, "c_fast_main_kmh": c_fast * KMH,
        "m_star_base": mb, "rate_base": rb, "c_fast_base_kmh": cb * KMH,
        "rh_example_kmh": rankine_hugoniot(40, 2200, 150, 0),
    }


def check():
    S = screen_numbers()
    assert abs(S["thr_N22"] - 0.51034) < 5e-6
    assert abs(S["v0_kmh"] - 30.0) < 1e-9 and abs(S["s0"] - 10.4545) < 1e-3 and abs(S["rho0"] - 95.652) < 1e-3
    assert abs(S["A"] - 1.6029) < 1e-3
    assert abs(S["tauA_base"] - 0.7373) < 1e-3 and abs(S["tauA_main"] - 0.7213) < 1e-3
    assert abs(S["margin_main"] - 1.4426) < 1e-3 and abs(S["margin_base"] - 1.4746) < 1e-3
    assert abs(S["c_lin_kmh"] + 30.33) < 0.01
    assert S["d_eff_main"] < 0 and S["d_eff_base"] < 0
    assert abs(S["wave_main_kmh"] + 18.5) < 0.1 and abs(S["wave_base_kmh"] + 23.1) < 0.1
    assert abs(S["newell_main_kmh"] - S["wave_main_kmh"]) < 0.1          # 式 (25) 與式 (24) 一致
    assert abs(S["gap_main"] - 0.069) < 0.005 and abs(S["gap_base"] - 0.587) < 0.005
    assert abs(S["lag_main"] - 0.890) < 0.005 and abs(S["h_jam_main"] - 4.58) < 0.01
    assert abs(S["lag_main"] - S["startup_main"] - 0.3) < 1e-9
    assert S["jams_main"] == 2 and S["jams_base"] == 1
    assert 20 < S["onset_main"] < 30 and 90 < S["onset_base"] < 105
    assert S["m_star_main"] == 5 and abs(S["rate_main"] - 0.193) < 1e-3 and abs(S["c_fast_main_kmh"] + 18.73) < 0.02
    assert S["m_star_base"] == 2 and abs(S["rate_base"] - 0.0563) < 1e-3
    assert abs(S["rh_example_kmh"] + 20.0) < 1e-9
    # 延遲特徵方程的根（式 (21)）：殘差在捨入誤差等級
    cfg = Config(); q = 2 * np.pi * np.arange(1, 12) / cfg.n
    sp = linear_growth_rates(cfg, q)[0]
    res = cfg.relaxation_time * sp ** 2 + sp - slope(cfg) * np.exp(-sp * cfg.reaction_time) * (np.exp(1j * q) - 1)
    assert np.abs(res).max() < 1e-9
    # 長波展開與完整根一致（小 q）
    qs = 2 * np.pi / 2000
    full = linear_growth_rates(replace(cfg, n=2000, length=2000 * s0(cfg)), np.array([qs]))[0][0]
    assert abs(full - growth_longwave(cfg, qs)) < 1e-6
    # 基本圖：kinematic 速度 = dQ/drho 的數值微分
    r = 95.652
    dq = (flow_uniform(r + 1e-3) - flow_uniform(r - 1e-3)) / 2e-3     # (輛/h)/(輛/km) = km/h
    assert abs(dq - kinematic_speed(r) * KMH) < 1e-3
    # 塞車團中心：主模擬 t = 400 s 有兩團
    sm = run(Config())
    assert len(jam_centers(sm, int(np.argmin(abs(sm.time - 400))))) == 2
    return S


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    S = check()
    for k, v in S.items():
        print(f"{k:18s} {v}")
    print("ring_ovm：全部驗證通過")
