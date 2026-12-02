r"""
lobe_forms.py —— 切削穩定葉的平面藝術（lobeart）用的格點、曲線與數字（numpy；計算都交給 milling_core、dde_core：milling_dde 專案）。

銑削（半離散化，Insperger & Stépán；k = 40 步）
    lobe_map(aD, mode, nO, nw, w_hi, Om=OM)   (w, Ω) 格的主導乘子：dict(Om, ws, absmu, argmu, kind)；kind 0 穩定、1 Hopf、2 flip、3 fold。快取
    ridge(aD, nO, nw, w_hi)                    每個 Ω 的臨界切深（absmu 由 < 1 變 > 1 的第一個 w，線性內插）
    RIDGE_AD                                   02 的浸入比 a/D
    turning_lobes(n_lobes)、k1_full()          車削的解析穩定瓣（MC.analytic_turning_lobes）與 k1 = 1e8
    chatter_freq(argmu, Omega)                 主導乘子的角 θ → 顫振頻率 (θ/2π) f_T（取 ℓ = 0 那支，0 ≤ f ≤ f_T/2）
    sims()                                     三個點的時域模擬（穩定、Hopf、flip）：dict(name → MC.simulate 的結果)
    mult_loci(Omega, ws, aD, mode)             w 掃過時全部乘子（(len(ws), k+2) complex）
Mathieu
    mathieu_grid(A, E)                         x'' + (a + ε cos t) x = 0 的 2π 單值矩陣的跡（a、ε 陣列一起積，RK4 3000 步）
    dmathieu_grid(eps, D, B)                   x'' + (δ + ε cos t) x = b x(t − 2π) 的不穩定乘子個數（MC.delayed_mathieu_count）。快取
時滯方程（dde_core）
    lambert_loci(taus, branches)               N' = −N(t − τ) 的特徵根 λ_k(τ) = W_k(−τ)/τ
    hutch_loop(rtau)                           Hutchinson N' = N(1 − N(t − τ)) 最後一個週期的 (N(t − τ), N(t))
numbers()                                      畫面上所有的數字（快取）；check() 逐一核對，含 SageMath 的對照值

SageMath 對照：manim\\projects\\art\\lobeart\\codes\\sage_check\\lobe_forms_sage.py → data/lobe_forms_sage.json。
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from combkit import dde_core as DE
from combkit import ds_lcbif as D10
from combkit import milling_core as MC

SAGE_JSON = Path(__file__).resolve().parent / "data" / "lobe_forms_sage.json"
OM = (5000.0, 25000.0)
K_SD = 40
RIDGE_AD = tuple(float(v) for v in np.round(np.geomspace(0.02, 1.0, 18), 4))
HOPF = (12100.0, 1.1)          # (Ω, w / w_crit)
FLIP = (18200.0, 1.1)
STABLE = (12100.0, 1.2e-3)


def _cached(name, build):
    return D10._cached(name, 1, build)


# ---------------------------------------------------------------- 銑削
def _map_build(aD, mode, nO, nw, w_hi, Om):
    Os = np.linspace(Om[0], Om[1], nO)
    ws = np.linspace(w_hi / nw, w_hi, nw)
    A = np.zeros((nw, nO))
    G = np.zeros((nw, nO))
    for j, O in enumerate(Os):
        hb = MC.hbar_of(O, aD, mode, K_SD)
        for i, w in enumerate(ws):
            mu = MC.max_mu_milling(O, w, hb)
            d = mu[np.argmax(np.abs(mu))]
            A[i, j], G[i, j] = abs(d), np.angle(d)
    kind = np.where(A <= 1, 0, np.where(np.abs(np.sin(G)) > 1e-6, 1, np.where(np.cos(G) < 0, 2, 3)))
    return dict(Om=Os, ws=ws, absmu=A, argmu=G, kind=kind.astype(np.int8))


def lobe_map(aD=0.05, mode="down", nO=480, nw=240, w_hi=6e-3, Om=OM):
    """第 0 列是 w 最小（w_hi/nw）。"""
    key = f"lobeart_map_{mode}_{aD:g}_{nO}x{nw}_{w_hi * 1e3:g}_{Om[0]:g}_{Om[1]:g}"
    return _cached(key, lambda: _map_build(aD, mode, nO, nw, w_hi, Om))


def _crit(ws, absmu):
    """每欄 absmu 第一次 > 1 的 w（線性內插）；整欄都穩定是 nan。"""
    out = np.full(absmu.shape[1], np.nan)
    for j in range(absmu.shape[1]):
        a = absmu[:, j]
        i = int(np.argmax(a > 1))
        if a[i] <= 1:
            continue
        if i == 0:
            out[j] = ws[0]
            continue
        out[j] = ws[i - 1] + (1 - a[i - 1]) / (a[i] - a[i - 1]) * (ws[i] - ws[i - 1])
    return out


def ridge_whi(aD):
    """02 每條稜線的切深上限：淺浸入的臨界切深深，上限跟著放大；至少 3 mm（深浸入時瓣之間的峰很高）。"""
    return max(6e-3 * (0.05 / aD) ** 0.75, 3e-3)


def ridge(aD, nO=360, nw=96):
    M = lobe_map(aD, "down", nO, nw, ridge_whi(aD))
    return M["Om"], _crit(M["ws"], M["absmu"])


def k1_full():
    return MC.mean_specific_force(1.0, "down")


def turning_lobes(n_lobes=12):
    return MC.analytic_turning_lobes(k1_full(), lobes=n_lobes, n=4000)


def chatter_freq(argmu, Omega):
    fT = 1.0 / MC.tooth_period(Omega)
    return np.abs(argmu) / (2 * np.pi) * fT


def _sims_build():
    S = MC.screen_numbers()
    out = {}
    pts = dict(stable=STABLE, hopf=(HOPF[0], HOPF[1] * S["wcrit_hopf_12100_mm"] * 1e-3),
               flip=(FLIP[0], FLIP[1] * S["wcrit_pd_18200_mm"] * 1e-3))
    for name, (O, w) in pts.items():
        r = MC.simulate(O, w, n_teeth=400, M=100)
        out[name + "_x"] = r["x"]
        out[name + "_xp"] = r["xp"]
        out[name + "_vp"] = r["vp"]
        out[name + "_t"] = r["t"]
        out[name + "_ow"] = np.array([O, w, r["contact"]])
    return out


def sims():
    """三個點的時域模擬（MC.simulate，400 齒、每齒 100 步）。快取。"""
    return _cached("lobeart_sims", _sims_build)


def mult_loci(Omega, ws, aD=0.05, mode="down"):
    hb = MC.hbar_of(Omega, aD, mode, K_SD)
    return np.array([MC.max_mu_milling(Omega, w, hb) for w in ws])


# ---------------------------------------------------------------- Mathieu
def mathieu_grid(A, E, steps=3000):
    """x'' + (a + ε cos t) x = 0 從 t = 0 到 2π，兩組初值一起積（RK4）：回傳 tr Φ（形狀同 A）。"""
    A, E = np.broadcast_arrays(np.asarray(A, float), np.asarray(E, float))
    h = 2 * np.pi / steps
    X = np.stack([np.ones(A.shape), np.zeros(A.shape)])       # 第一組：(x, x') = (1, 0)
    Y = np.stack([np.zeros(A.shape), np.ones(A.shape)])       # 第二組：(0, 1)

    def f(t, Z):
        return np.stack([Z[1], -(A + E * math.cos(t)) * Z[0]])
    t = 0.0
    for _ in range(steps):
        for Z in (X, Y):
            k1 = f(t, Z)
            k2 = f(t + h / 2, Z + h / 2 * k1)
            k3 = f(t + h / 2, Z + h / 2 * k2)
            k4 = f(t + h, Z + h * k3)
            Z += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += h
    return X[0] + Y[1]


def mathieu_map(na=640, ne=360, a_rng=(-1.0, 6.5), e_rng=(0.0, 6.0)):
    def build():
        a = np.linspace(*a_rng, na)
        e = np.linspace(e_rng[1], e_rng[0], ne)                  # 第 0 列是 ε 最大
        Aa, Ee = np.meshgrid(a, e)
        return dict(a=a, e=e, tr=mathieu_grid(Aa, Ee))
    return _cached(f"lobeart_mathieu_{na}x{ne}", build)


def dmathieu_map(eps, nd=480, nb=400, d_rng=(-1.0, 5.0), b_rng=(-1.5, 1.0)):
    def build():
        d = np.linspace(*d_rng, nd)
        b = np.linspace(b_rng[1], b_rng[0], nb)                  # 第 0 列是 b 最大
        C = np.array([[MC.delayed_mathieu_count(dd, bb, eps, k=K_SD) for dd in d] for bb in b], dtype=np.int8)
        return dict(d=d, b=b, count=C)
    return _cached(f"lobeart_dmathieu_{eps:g}_{nd}x{nb}", build)


# ---------------------------------------------------------------- 時滯方程
def lambert_loci(taus, branches=range(-6, 6)):
    return np.array([DE.malthus_roots(-1.0, float(t), branches=list(branches)) for t in taus])


def _hutch_build(rtau, M=200):
    t, N = DE.hutchinson(rtau, 400.0, M=M)
    per = DE.last_period(t, N, 1.0)
    sel = t >= t[-1] - per
    i0 = np.nonzero(sel)[0]
    Nd = np.interp(t[i0] - rtau, t, N)
    return np.c_[Nd, N[i0]], per


@lru_cache(maxsize=None)
def hutch_loop(rtau):
    return _hutch_build(rtau)


# ---------------------------------------------------------------- 數字
def _numbers_build():
    S = MC.screen_numbers()
    D = DE.screen_numbers()
    out = dict(
        k1_full=float(k1_full()),
        hbar_down=float(S["hbar_down_005"]), hbar_up=float(S["hbar_up_005"]),
        wmin_mm=float(S["wmin_formula_mm"]),
        whopf_mm=float(S["wcrit_hopf_12100_mm"]), wflip_mm=float(S["wcrit_pd_18200_mm"]),
        wflip_hill_mm=float(S["wpd_hill_18200_mm"]),
        fn=float(S["fn_hz"]),
        mathieu_a1=float(S["mathieu_eps1_a2pi_first"]),
        tau_crit=float(D["tau_crit_malthus"]),
        hutch_amp20=float(D["hutch_amp_20"]), hutch_per20=float(D["hutch_per_20"]),
    )
    O, w = HOPF[0], HOPF[1] * out["whopf_mm"] * 1e-3
    d = MC.dominant_multiplier(O, w)
    out["hopf_mu"] = [float(d.real), float(d.imag)]
    out["hopf_f"] = MC.chatter_frequencies(d, O)                    # (±θ/2π + ℓ) f_T，ℓ = −3…3 的正值
    O, w = FLIP[0], FLIP[1] * out["wflip_mm"] * 1e-3
    d = MC.dominant_multiplier(O, w)
    out["flip_mu"] = [float(d.real), float(d.imag)]
    pts = [(12100.0, 1.2e-3), (12100.0, 2.0e-3), (18200.0, 1.3e-3), (8000.0, 0.5e-3)]
    out["sd_pts"] = [[O, w, float(np.abs(MC.dominant_multiplier(O, w)))] for O, w in pts]
    out["dm_pts"] = [[d_, b_, e_, MC.delayed_mathieu_count(d_, b_, e_, k=K_SD)]
                     for d_, b_, e_ in ((1.0, -0.1, 1.0), (0.3, -0.5, 1.0), (2.0, 0.3, 1.0), (0.2, 0.0, 0.0), (3.0, -0.3, 2.0))]
    out["mathieu_tr"] = [[a_, e_, float(mathieu_grid(np.array(a_), np.array(e_)))] for a_, e_ in ((0.5, 1.0), (1.2, 2.0), (3.0, 4.0))]
    lam = DE.malthus_roots(-1.0, 1.0, branches=[0, -1, 1, -2])
    out["lambert_tau1"] = [[float(z.real), float(z.imag)] for z in lam]
    return out


@lru_cache(maxsize=None)
def numbers():
    return _numbers_build()


def check():
    N = numbers()
    ok = []

    def ck(name, cond):
        assert cond, name
        ok.append(name)
    # 01、05：主導乘子在 Hopf 點是複數、flip 點是 < −1 的實數
    ck("hopf_mu", math.hypot(*N["hopf_mu"]) > 1 and abs(N["hopf_mu"][1]) > 1e-3)
    ck("flip_mu", N["flip_mu"][0] < -1 and abs(N["flip_mu"][1]) < 1e-9)
    # 01 的第二法：lobe_map 的臨界切深與 MC.sd_wcrit（二分法）一致
    M = lobe_map()
    j = int(np.argmin(np.abs(M["Om"] - 12100.0)))
    O = M["Om"][j]
    wc = _crit(M["ws"], M["absmu"])[j]
    ws = MC.sd_wcrit(O, lambda t: MC.specific_force(t, O, 0.05, "down"), K_SD, 6e-3)
    ck("map_vs_bisect", abs(wc - ws) < 2 * (M["ws"][1] - M["ws"][0]))
    ck("map_kinds", set(np.unique(M["kind"]).tolist()) >= {0, 1, 2})
    # 02：浸入越深，最低的臨界切深越淺
    lows = [np.nanmin(ridge(a)[1]) for a in (RIDGE_AD[0], RIDGE_AD[len(RIDGE_AD) // 2], RIDGE_AD[-1])]
    ck("ridge_order", lows[0] > lows[1] > lows[2])
    # 03：解析瓣的下包絡最小值 = w_min 公式（D 分割的第二法）
    lob = turning_lobes(12)
    wlow = min(float(np.min(w)) for _, w in lob)
    ck("turning_wmin", abs(wlow * 1e3 - N["wmin_mm"]) / N["wmin_mm"] < 1e-3)
    # 05：Hopf 的顫振頻率（乘子的角）與時域模擬的頻譜峰一致（第二法）
    Sm = sims()
    x = Sm["hopf_x"]
    x = x[len(x) // 2:] - x[len(x) // 2:].mean()
    dt = Sm["hopf_t"][1] - Sm["hopf_t"][0]
    F = np.abs(np.fft.rfft(x * np.hanning(len(x))))
    fr = np.fft.rfftfreq(len(x), dt)
    fpk = fr[int(np.argmax(F))]
    ck("hopf_freq", min(abs(fpk - f) for f in N["hopf_f"]) < 3 * (fr[1] - fr[0]) + 5.0)
    # 08、09：穩定點的每齒取樣收斂；flip 點兩兩交錯
    xs = Sm["stable_xp"]
    ck("sim_stable", np.abs(np.diff(xs[-20:])).max() < 0.05 * np.abs(np.diff(xs[1:21])).max())
    xf = Sm["flip_xp"][-40:]
    ck("sim_flip", np.all(np.sign(np.diff(xf)[:-1]) != np.sign(np.diff(xf)[1:])))
    # 06：ε = 0 時過渡曲線在 a = n²/4；trace 的兩種算法（向量化 RK4、solve_ivp）一致
    tr0 = mathieu_grid(np.array([0.25, 1.0, 2.25]), np.zeros(3))
    ck("mathieu_n2", np.allclose(tr0, [-2, 2, -2], atol=1e-8))
    ck("mathieu_vs_ivp", all(abs(t - MC.mathieu_trace(a, e)) < 1e-6 for a, e, t in N["mathieu_tr"]))
    ck("mathieu_a1", abs(float(mathieu_grid(np.array(N["mathieu_a1"]), np.array(1.0))) - 2) < 1e-6)
    # 07：b = 0 時退化成 Mathieu（不穩定個數 0 ⇔ |tr| < 2）
    for a_, e_ in ((0.5, 1.0), (1.2, 2.0), (0.1, 1.0)):
        cnt = MC.delayed_mathieu_count(a_, 0.0, e_, k=K_SD)
        tr = float(mathieu_grid(np.array(a_), np.array(e_)))
        ck(f"dm_b0_{a_}", (cnt == 0) == (abs(tr) < 2 - 1e-3) or abs(abs(tr) - 2) < 1e-3)
    # 11：τ = π/2 時最右根在虛軸上（λ = ±i）
    lc = DE.malthus_roots(-1.0, math.pi / 2)
    ck("lambert_crit", abs(max(lc.real)) < 1e-12 and abs(abs(lc[np.argmax(lc.real)].imag) - 1) < 1e-12)
    # 12：Hutchinson 的環（兩個步長一致）
    P1, per1 = _hutch_build(2.0, M=200)
    P2, per2 = _hutch_build(2.0, M=100)
    ck("hutch", abs(per1 - per2) < 1e-3 and abs((P1[:, 1].max() - P1[:, 1].min()) - (P2[:, 1].max() - P2[:, 1].min())) < 1e-4)
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        ck("sage_hbar", abs(S["hbar_down"] - N["hbar_down"]) < 1e-3 and abs(S["hbar_up"] - N["hbar_up"]) < 1e-3
           and abs(S["k1_full"] - N["k1_full"]) < 1e-3)
        ck("sage_wmin", abs(S["wmin_mm"] - N["wmin_mm"]) < 1e-9 and abs(S["wmin_lobe_mm"] - N["wmin_mm"]) < 1e-6)
        ck("sage_sd", all(abs(a[2] - b[2]) < 1e-9 for a, b in zip(S["sd_pts"], N["sd_pts"])))
        ck("sage_wcrit", abs(S["whopf_mm"] - N["whopf_mm"]) < 2e-3 and abs(S["wflip_mm"] - N["wflip_mm"]) < 2e-3)
        ck("sage_hill", abs(S["wflip_hill_mm"] - N["wflip_hill_mm"]) < 1e-5)
        ck("sage_dm", [r[3] for r in S["dm_pts"]] == [r[3] for r in N["dm_pts"]])
        ck("sage_mathieu", all(abs(a[2] - b[2]) < 1e-7 for a, b in zip(S["mathieu_tr"], N["mathieu_tr"]))
           and abs(S["mathieu_a1"] - N["mathieu_a1"]) < 1e-8)
        ck("sage_lambert", np.allclose(np.array(S["lambert_tau1"]), np.array(N["lambert_tau1"]), atol=1e-12)
           and S["tau_crit"] == "1/2*pi")
        ck("sage_hutch_hopf", S["hutch_crit"] == "1/2*pi")
        sage = "已和 Sage 對照"
    print(f"lobe_forms：{len(ok)} 項 OK（{sage}）")
    return ok


if __name__ == "__main__":
    check()
