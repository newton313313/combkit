r"""
ring_barcode.py —— 環形道路塞車的時空「條碼」（jamcode 專案的數學層；純 numpy，不用 manim）

（相對路徑以 manim\projects\combkit\ 為基準。）
模型與模擬全部來自 combkit/ring_ovm.py（Sugiyama 環形道路的最佳速度模型＋反應延遲）；這裡只把模擬結果整理成畫面要的陣列，
並集中列出 jamcode 每一張作品用的設定與畫面上的數字（PLATES、numbers()），check() 逐一核對。

    sim(cfg, t_end, output_dt)        有快取的模擬，順便 validate（撞車就丟 RuntimeError）
    speed_field(s, W, H, t0, t1, frame, times=None)   (H, W) 車速陣列 [m/s]：欄 = 時間 t0..t1，列 = 位置（列 0 在路上位置 L、最後一列在 0，
                                      畫成圖時位置往上增加）；frame = 參考系速度 [m/s]，位置量 q = x − frame·t
    deviation_field(...)              同上，但值是 v − v0（相對均勻流）
    world_lines(s, t0, t1, frame)     每輛車的世界線 [(車號, (k, 2) 陣列 (t, q))]，在 q 繞回 0 的地方切開
    phase_path(s, car, t0, t1)        某輛車的 (車頭距 h, 車速 v) 軌跡
    jam_count(s, times)               各時刻的塞車團數（ring_ovm.jam_centers）
    density_sweep(ns)                 L = 230 m 時 N 輛車的 (N, 穩定度指標 2(τ+τ_r)V'(s0), 是否塞車, 團數)
    morning(seed)                     88 輛車、隨機初始位置（seed）的一個「早晨」
    PLATES                            12 張作品的設定（Config、時間窗）
    numbers()                         畫面上出現的每一個數字（check() 核對）

    python -m combkit.ring_barcode     （在 manim\projects\combkit\ 裡）自我測試，最後一行印出「ring_barcode：全部驗證通過」
"""
from dataclasses import replace
from functools import lru_cache

import numpy as np

from combkit import ring_ovm as RO

KMH = RO.KMH
MAIN = RO.Config()                                             # N = 22、L = 230 m、τ = 0.15 s、τ_r = 0.3 s
BIG = replace(MAIN, n=220, length=2300.0)                      # 同密度、十倍長的環
COARSE = replace(RO.BASELINE, n=88, length=920.0, random_jitter=0.5, seed=1)   # 無延遲、隨機起點：塞車團慢慢合併
SWEEP_N = tuple(range(16, 31))                                 # 密度掃描：L = 230 m 放 16..30 輛車
MORNING_SEEDS = tuple(range(1, 13))


@lru_cache(maxsize=48)
def sim(cfg: RO.Config = MAIN, t_end: float = 540.0, output_dt: float = 0.15):
    s = RO.simulate(replace(cfg, output_dt=output_dt, t_end=t_end))
    RO.validate(s)
    return s


def _cols(s, W, t0, t1, times=None):
    t1 = s.time[-1] if t1 is None else t1
    tt = np.linspace(t0, t1, W) if times is None else np.asarray(times, float)
    idx = np.clip(np.searchsorted(s.time, tt), 0, len(s.time) - 1)
    return tt, idx


def speed_field(s, W, H, t0=0.0, t1=None, frame=0.0, value=None, times=None):
    """(H, W) 陣列；value(i) 回傳第 i 個輸出時刻每輛車的值（預設 = 車速）。車與車之間沿環線性內插。
    times 給定時，欄改用這些時刻（例如對數時間軸），W 被忽略。"""
    L = s.cfg.length
    q = (np.arange(H)[::-1] + 0.5) / H * L                    # 列 0 = 最上面 = 位置 L
    tt, idx = _cols(s, W, t0, t1, times)
    out = np.empty((H, len(tt)))
    for j, (t, i) in enumerate(zip(tt, idx)):
        xm = np.mod(s.x[i] - frame * s.time[i], L)
        o = np.argsort(xm)
        val = s.v[i] if value is None else value(i)
        out[:, j] = np.interp(q, xm[o], val[o], period=L)
    return out


def deviation_field(s, W, H, t0=0.0, t1=None, frame=0.0):
    v0 = RO.v0(s.cfg)
    return speed_field(s, W, H, t0, t1, frame, value=lambda i: s.v[i] - v0)


def world_lines(s, t0=0.0, t1=None, frame=0.0, every=1):
    L = s.cfg.length
    t1 = s.time[-1] if t1 is None else t1
    sel = np.nonzero((s.time >= t0) & (s.time <= t1))[0][::every]
    t = s.time[sel]
    out = []
    for c in range(s.cfg.n):
        q = np.mod(s.x[sel, c] - frame * t, L)
        cuts = np.nonzero(np.abs(np.diff(q)) > L / 2)[0] + 1
        for a, b in zip(np.split(t, cuts), np.split(q, cuts)):
            if len(a) > 1:
                out.append((c, np.c_[a, b]))
    return out


def phase_path(s, car=0, t0=0.0, t1=None):
    t1 = s.time[-1] if t1 is None else t1
    sel = (s.time >= t0) & (s.time <= t1)
    return s.headway[sel, car], s.v[sel, car]


def jam_count(s, times):
    return [len(RO.jam_centers(s, int(np.argmin(np.abs(s.time - t))))) for t in times]


@lru_cache(maxsize=1)
def density_sweep(ns=SWEEP_N, t_end=300.0):
    rows = []
    for n in ns:
        cfg = replace(MAIN, n=n)
        d = RO.wave_diagnostics(sim(cfg, t_end), tail=120.0)
        rows.append((n, RO.stability_margin(cfg), d["jammed"], 0 if not d["jammed"] else int(d["n_jams"])))
    return tuple(rows)


def morning(seed):
    return replace(MAIN, n=88, length=920.0, random_jitter=0.5, seed=seed)


# 12 張作品的模擬設定：(Config, t_end)；畫面的時間窗寫在 jamcode 的 plates.py
PLATES = {
    1: (MAIN, 540.0), 2: (MAIN, 540.0), 3: ("sweep", 300.0), 4: (MAIN, 540.0),
    5: (MAIN, 540.0), 6: (COARSE, 3000.0), 7: (BIG, 900.0), 8: (MAIN, 540.0),
    9: (MAIN, 540.0), 10: (morning(1), 600.0), 11: (morning(2), 600.0), 12: ("mornings", 600.0),
}


@lru_cache(maxsize=1)
def numbers():
    """畫面上用到的數字。c 都是實驗室座標的塞車波速（負 = 往後退），km/h。"""
    sm, sb, sc = sim(MAIN), sim(BIG, 900.0), sim(COARSE, 3000.0)
    dm, db = RO.wave_diagnostics(sm), RO.wave_diagnostics(sb)
    m_star, rate, _ = RO.fastest_mode(MAIN)
    sweep = density_sweep()
    dms = [RO.wave_diagnostics(sim(morning(k), 600.0), tail=200.0) for k in MORNING_SEEDS]
    dc = RO.wave_diagnostics(sc)
    return {
        "N": MAIN.n, "L": MAIN.length, "v0_kmh": RO.v0(MAIN) * KMH,
        "c_main_kmh": dm["c_identity"] * KMH, "jams_main": int(dm["n_jams"]),
        "margin_main": RO.stability_margin(MAIN), "onset_main": RO.onset_time(sm),
        "m_star": m_star, "rate": rate,
        "lag_main": dm["lag"], "h_jam_main": dm["h_jam"], "h_free_main": dm["h_free"],
        "c_big_kmh": db["c_identity"] * KMH, "jams_big": int(db["n_jams"]), "N_big": BIG.n, "L_big": BIG.length,
        "coarse_counts": tuple(jam_count(sc, (60, 300, 1000, 3000))), "c_coarse_kmh": dc["c_identity"] * KMH,
        "N_coarse": COARSE.n, "L_coarse": COARSE.length,
        "sweep": sweep, "sweep_first_jam": min(n for n, _, j, _ in sweep if j),
        "sweep_last_jam": max(n for n, _, j, _ in sweep if j),
        "mornings": tuple(int(d["n_jams"]) for d in dms), "mornings_c_kmh": tuple(d["c_identity"] * KMH for d in dms),
    }


def check():
    S = numbers()
    assert S["N"] == 22 and S["L"] == 230.0 and abs(S["v0_kmh"] - 30.0) < 1e-9
    assert f"{S['c_main_kmh']:.1f}" == "-18.5" and S["jams_main"] == 2
    assert f"{S['margin_main']:.2f}" == "1.44" and 20 < S["onset_main"] < 30
    assert S["m_star"] == 5
    assert f"{S['c_big_kmh']:.1f}" == "-18.5" and S["jams_big"] == 3
    assert S["coarse_counts"][0] > S["coarse_counts"][-1] == 3            # 塞車團合併：6 → … → 3
    # 密度掃描：穩定度指標 > 1 ⇔ 塞車（L = 230 m，16..30 輛）；34 輛時完全停住、不在掃描內
    for n, mg, jam, k in S["sweep"]:
        assert (mg > 1) == jam, (n, mg, jam)
        assert (k > 0) == jam
    assert S["sweep_first_jam"] == 21 and S["sweep_last_jam"] == 30
    # 同一條塞車波速：不論車數、起點，c 都是 −18.5 km/h（Newell：c = −h_jam / lag）
    assert abs(-S["h_jam_main"] / S["lag_main"] * KMH - S["c_main_kmh"]) < 0.1
    assert all(f"{c:.1f}" == "-18.5" for c in S["mornings_c_kmh"]), S["mornings_c_kmh"]
    assert -24 < S["c_coarse_kmh"] < -22                                   # 無延遲基準的波速約 −23.1 km/h
    assert all(8 <= j <= 16 for j in S["mornings"]), S["mornings"]
    # 陣列工具：開頭 5 秒幾乎是均勻流（起始擾動 0.05 m，速度差 ≲ V'(s0)·0.05 ≈ 0.08 m/s）；世界線在 t 上遞增、q 在 [0, L)
    s = sim(MAIN)
    F = speed_field(s, 40, 30, 0.0, 5.0)
    assert F.shape == (30, 40) and np.abs(F - RO.v0(MAIN)).max() < 1.5 * RO.slope(MAIN) * MAIN.perturbation
    for _, P in world_lines(s, 100.0, 140.0)[:30]:
        assert np.all(np.diff(P[:, 0]) > 0) and P[:, 1].min() >= 0 and P[:, 1].max() < MAIN.length
    assert len(phase_path(s, 0, 0.0, 10.0)[0]) == len(s.time[s.time <= 10.0])
    return S


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    S = check()
    for k, v in S.items():
        print(f"{k:16s} {v}")
    print("ring_barcode：全部驗證通過")
