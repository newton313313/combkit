r"""
neuro_forms.py —— 神經的節拍（neuroart）用的格點、曲線與數字（numpy／scipy；計算都交給 ds_oscill、ds_neural：Lynch 第 20、21 章）。

Hodgkin–Huxley（01–03）
    HH_I                       01、02 的常數電流（0…40 μA/cm²）
    hh_runs(Is, T, dt)         每個電流從靜止態開始的 V(t)（odeint）與放電時刻；快取
    hh_loops(Is)               持續放電時最後一個週期的 (V, n)（給 03）；快取
FitzHugh–Nagumo（04、05）
    fhn_hopf()、fhn_field(C)   D21 的 Hopf 點 (C_H1, C_H2) 與向量場
    fhn_cycles(Cs)             C_H1 < C < C_H2 的極限環（最後一個週期的 (u, v)）；快取
振子邏輯（06、07）
    adder()、multiplier()      D21.full_sim()、mult_sim() 的 u(t) 與每段的位元，加上邏輯表（full_table、mult_table）
Josephson 結與憶阻器（08、09）
    jj_run(k, b, T)            φ' = Ω、Ω' = κ − βΩ − sin φ 的軌跡（從 (0, 0)）
    mem_loops(Ts, w0)          D21.mem_loop：v = sin(2πt/T) 的 (v, i)
Hopfield（10、11）
    recall_seed(key)、recall_frames(keys, n_frames)   每個數字找第一個回憶成功的種子，一次非同步回憶（D20.recall_demo）等距取 n_frames 張
    hop_landscape(g, n)        例 3（W = [[0, 1], [1, 0]]）的能量 V(a) 格點；hop_paths(g, starts) 沿軌道的 a(t)
神經模組（12）
    nm_bif(b_rng, nb, n, burn) 只改 b1 的分岔圖：每個 b1 留 n 個 x（NM_CHAOS 的 b1 = −2 在裡面）；快取
numbers()                      畫面上所有的數字（快取）；check() 逐一核對，含 SageMath 的對照值

SageMath 對照：manim\\projects\\art\\neuroart\\codes\\sage_check\\neuro_forms_sage.py → data/neuro_forms_sage.json。
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import odeint, solve_ivp

from combkit import ds_lcbif as D10
from combkit import ds_neural as D20
from combkit import ds_oscill as D21

SAGE_JSON = Path(__file__).resolve().parent / "data" / "neuro_forms_sage.json"
HH_I = tuple(float(v) for v in np.round(np.linspace(0.5, 40.0, 40), 4))
HH_T = 250.0
LOOP_I = (7.0, 9.0, 12.0, 16.0, 22.0, 30.0, 45.0, 70.0, 100.0, 130.0)
JJ = ((0.8, 0.6), (1.4, 1.2))
MEM_T = (2.5, 5.0, 10.0, 15.0, 20.0, 24.0)
HOP_G = 1.6


def _cached(name, build):
    return D10._cached(name, 1, build)


# ---------------------------------------------------------------- HH
def _hh_build(Is, T, dt):
    t = np.arange(0.0, T, dt)
    V = np.empty((len(Is), len(t)))
    S = []
    for k, I in enumerate(Is):
        X = odeint(D21.hh_rhs, list(D21.HH_Y0), t, args=(I,), rtol=1e-8, atol=1e-10)
        V[k] = X[:, 0]
        S.append(D21._upcross(t, X[:, 0]))
    m = max(1, max(len(s) for s in S))
    sp = np.full((len(Is), m), np.nan)
    for k, s in enumerate(S):
        sp[k, :len(s)] = s
    return dict(I=np.array(Is), t=t, V=V.astype(np.float32), spikes=sp)


def hh_runs(Is=HH_I, T=HH_T, dt=0.025):
    return _cached(f"neuroart_hh_{len(Is)}_{Is[0]:g}_{Is[-1]:g}_{T:g}_{dt:g}", lambda: _hh_build(Is, T, dt))


def _loops_build(Is):
    out = {}
    for I in Is:
        t = np.arange(0.0, 400.0, 0.01)
        X = odeint(D21.hh_rhs, list(D21.HH_Y0), t, args=(I,), rtol=1e-9, atol=1e-11)
        late = X[t > 200.0, 0]
        s = D21._upcross(t, X[:, 0], 0.5 * (late.max() + late.min()))   # 大電流時峰值不過 0 mV，改用後段的中點
        a, b = s[-2], s[-1]
        sel = (t >= a) & (t <= b)
        out[f"L{I:g}"] = X[sel][:, [0, 3]]
        out[f"T{I:g}"] = np.array([b - a])
    return out


def hh_loops(Is=LOOP_I):
    D = _cached(f"neuroart_hhloops_{len(Is)}_{Is[-1]:g}", lambda: _loops_build(Is))
    return [(I, D[f"L{I:g}"], float(D[f"T{I:g}"][0])) for I in Is]


# ---------------------------------------------------------------- FHN
def fhn_hopf():
    return D21.fhn_hopf()


def fhn_field(C):
    return D21.fhn_field(C)


def fhn_C():
    c1, c2 = fhn_hopf()[:2]
    return tuple(float(v) for v in np.round(c1 + (c2 - c1) * np.r_[0.004, 0.015, np.linspace(0.04, 0.96, 14), 0.985, 0.996], 6))


def _fhn_build(Cs):
    out = {}
    for C in Cs:
        u0 = D21.fhn_eq(C)
        s = solve_ivp(D21.fhn_rhs(C), (0, 6000.0), [u0[0] + 0.05, u0[1]], rtol=1e-9, atol=1e-11, max_step=0.5, dense_output=True)
        t = np.linspace(4000.0, 6000.0, 40001)
        Z = s.sol(t)
        up = D21._upcross(t, Z[0], float(Z[0].mean()))
        a, b = up[-2], up[-1]
        tt = np.linspace(a, b, 1200)
        out[f"C{C:g}"] = s.sol(tt).T
        out[f"T{C:g}"] = np.array([b - a])
    return out


def fhn_cycles(Cs=None):
    Cs = fhn_C() if Cs is None else Cs
    D = _cached(f"neuroart_fhn_{len(Cs)}", lambda: _fhn_build(Cs))
    return [(C, D[f"C{C:g}"], float(D[f"T{C:g}"][0])) for C in Cs]


# ---------------------------------------------------------------- 邏輯
def adder():
    S = D21.full_sim()
    return dict(t=S["t"], U=S["U"], bits=S["bits"])


def multiplier():
    S = D21.mult_sim()
    return dict(t=S["t"], U=S["U"], bits=S["bits"], table=D21.mult_table())


# ---------------------------------------------------------------- Josephson、憶阻器
def jj_run(k, b, T=200.0, z0=(0.0, 0.0), n=20001):
    s = solve_ivp(D21.jj_rhs(k, b), (0, T), list(z0), rtol=1e-10, atol=1e-12, max_step=0.05, dense_output=True)
    t = np.linspace(0, T, n)
    return t, s.sol(t).T


def mem_loops(Ts=MEM_T, w0=0.5):
    return [(T, D21.mem_loop(w0, T, 2 * T, dt=T / 2000)) for T in Ts]


# ---------------------------------------------------------------- Hopfield
def recall_seed(key, start=0):
    """從 start 往上找第一個「1/3 的格子翻面之後，非同步回憶回到原數字」的種子。"""
    sd = start
    while D20.recall_demo(key, seed=sd)["label"] != key:
        sd += 1
    return sd


def recall_frames(keys=D20.DIGIT_KEYS, n_frames=8):
    out = []
    for k in keys:
        sd = recall_seed(k)
        R = D20.recall_demo(k, seed=sd)
        S = R["states"]
        idx = np.unique(np.round(np.linspace(0, len(S) - 1, n_frames)).astype(int))
        out.append(dict(key=k, seed=sd, frames=S[idx], E=R["E"][idx], label=R["label"], nflip=R["nflip"], steps=len(S) - 1))
    return out


def hop_landscape(g=HOP_G, n=400, lim=0.985):
    a = np.linspace(-lim, lim, n)
    A1, A2 = np.meshgrid(a, a[::-1])
    V = -A1 * A2 + D20.hop_int(A1, g) + D20.hop_int(A2, g)            # −½ aᵀWa（W = [[0, 1], [1, 0]]）＋ Σ∫φ⁻¹
    return dict(a=a, V=V)


def hop_paths(g=HOP_G, starts=None, T=14.0):
    if starts is None:
        th = np.linspace(0, 2 * np.pi, 24, endpoint=False) + 0.13
        starts = np.c_[2.6 * np.cos(th), 2.6 * np.sin(th)]
    out = []
    for z0 in starts:
        _, Z, V = D20.hop_traj(D20.W_EX3, g, z0, T=T, n=700)
        out.append((D20.hop_a(Z, g), V))
    return out


# ---------------------------------------------------------------- 神經模組
def nm_bif(b_rng=(-6.0, 1.5), nb=1600, n=2000, burn=600):
    def build():
        bs = np.linspace(*b_rng, nb)
        X = np.empty((nb, n))
        p = dict(D20.NM_CHAOS)
        for k, b in enumerate(bs):
            p["b1"] = float(b)
            X[k] = D20.nm_orbit(p, 0.0, 2.0, n + burn)[burn:, 0]
        return dict(b=bs, X=X.astype(np.float32))
    return _cached(f"neuroart_nmbif_{nb}_{n}", build)


# ---------------------------------------------------------------- 數字
def _numbers_build():
    thr = D21.hh_thresholds()
    fI = D21.hh_fI()
    c1, c2, u1, u2 = fhn_hopf()
    out = dict(
        hh_rest=float(D21.hh_rest()[0]), hh_single=thr["single"], hh_rep=thr["repetitive"], hh_hopf=thr["hopf"],
        hh_f8=float(fI["f"][list(D21.HH_FI_I).index(8.0)]),
        fhn_C1=float(c1), fhn_C2=float(c2), fhn_u=[float(u1), float(u2)], fhn_T1=float(D21.fhn_period(1.0)),
        jj_range=[float(v) for v in D21.jj_omega_range(1.4, 1.2)],
        jj_retrap06=float(D21.jj_retrap(0.6)),
    )
    m = D21.mem_loop(0.5, 20.0, 40.0)
    out["mem_w"] = [float(m["w"][len(m["w"]) // 4]), float(m["w"][-1])]
    out["mem_t"] = [float(m["t"][len(m["t"]) // 4]), float(m["t"][-1])]
    D = D20.digits_X()
    Wn, Nn = D20.hebb(D)
    out["hebb_trace"] = int(np.trace(Wn))
    out["hebb_sum"] = int(np.sum(Wn))
    out["digit_E"] = [float(D20.energy(d, Wn, 81)) for d in D]
    out["digit_fixed"] = [bool(np.all(np.where(Wn @ d > 0, 1, np.where(Wn @ d < 0, -1, d)) == d)) for d in D]
    R = D20.recall81()
    out["recall_ok"] = [float(v) for v in R["ok"]]
    out["hop_c"] = float(D20.ex3_c(HOP_G))
    fx = D20.nm_fixed(D20.NM_CHAOS)
    out["nm_fixed"] = [[float(f["z"][0]), float(f["z"][1])] for f in fx]
    out["nm_lyap"] = [float(v) for v in D20.nm_lyap(D20.NM_CHAOS, n=100000)]
    out["mult_ok"] = bool(all(D21.mult_table()[k][1] == D21.BOOK_MULT[k][::-1] or D21.mult_table()[k][1] == D21.BOOK_MULT[k] for k in range(16)))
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
    # 01、02：門檻兩側的放電次數（第二法：直接數 hh_runs 的放電）
    H = hh_runs()
    cnt = np.sum(np.isfinite(H["spikes"]), axis=1)
    I = H["I"]
    ck("hh_none", np.all(cnt[I < N["hh_single"] - 0.05] == 0))
    ck("hh_one", np.all(cnt[(I > N["hh_single"] + 0.05) & (I < N["hh_rep"] - 0.05)] == 1))
    ck("hh_rep", np.all(cnt[I > N["hh_rep"] + 0.3] >= 3))
    ck("hh_rest", abs(N["hh_rest"] + 65.0) < 1e-3 and abs(H["V"][0, 0] + 65.0) < 1e-3)
    # 03：每個環的週期 = 1000 / f（f–I 曲線的第二法：平均放電間隔）
    L = hh_loops()
    ck("hh_loop_T8", abs(1000.0 / N["hh_f8"] - [T for I_, _, T in hh_loops((8.0,))][0]) < 0.2)
    ck("hh_loop_order", all(L[k][2] > L[k + 1][2] for k in range(len(L) - 1)))
    # 04、05：Hopf 點的 tr J = 0；中間的 C 有環、環外沒有
    ck("fhn_trace", all(abs(np.trace(D21.fhn_jac(u))) < 1e-12 for u in N["fhn_u"]))
    Cy = fhn_cycles()
    amps = [np.ptp(P[:, 0]) for _, P, _ in Cy]
    ck("fhn_cycles", len(Cy) == len(fhn_C()) and min(amps) > 0 and max(amps) > 0.8)
    ck("fhn_outside", D21.fhn_amp(N["fhn_C1"] - 0.05) < 1e-4 and D21.fhn_amp(N["fhn_C2"] + 0.2) < 1e-4)   # C_H1 附近衰減很慢
    # 06、07：模擬的位元與邏輯表一致（第二法：Fraction 的門邏輯）
    A = adder()
    ck("adder_bits", all(A["bits"][3, s] == sum(D21.FULL_SEQ[s]) % 2 and A["bits"][4, s] == int(sum(D21.FULL_SEQ[s]) >= 2) for s in range(8)))
    M = multiplier()
    ck("mult_bits", N["mult_ok"] and all("".join(str(M["bits"][k, s]) for k in (4, 8, 10, 11)) == M["table"][s][1] for s in range(16)))
    # 08：κ = 0.8、β = 0.6 時有穩定平衡點（sin φ = κ）也有跑動解（κ_r < κ < 1：雙穩）
    ck("jj_bistable", N["jj_retrap06"] < 0.8 < 1.0)
    t, Z = jj_run(1.4, 1.2)
    w = Z[t > 100, 1]
    ck("jj_range", abs(w.min() - N["jj_range"][0]) < 2e-3 and abs(w.max() - N["jj_range"][1]) < 2e-3)
    # 09：憶阻器的環都夾在原點（v = 0 ⇒ i = 0）
    for T, m in mem_loops():
        ck(f"mem_pinch_{T:g}", np.all(np.abs(m["i"][np.abs(m["v"]) < 1e-12]) < 1e-12) and np.allclose(m["i"] * (70 - 69 * m["w"]), m["v"]))
    # 10：五個數字都是不動點；回憶的最後一張就是原數字
    ck("digits_fixed", all(N["digit_fixed"]))
    ck("recall_frames", all(f["label"] == f["key"] for f in recall_frames()))
    # 11：c(γ) 是對稱平衡點；沿軌道 V 遞減
    c = N["hop_c"]
    ck("hop_c", abs(c - float(D20.hop_a(c, HOP_G))) < 1e-12)
    ck("hop_V_dec", all(np.all(np.diff(V) < 1e-9) for _, V in hop_paths()))
    # 12：Lyapunov 指數的兩種算法（QR、Benettin）
    lb = D20.nm_lyap_benettin(D20.NM_CHAOS, n=100000)
    ck("nm_lyap", N["nm_lyap"][0] > 0 and abs(lb - N["nm_lyap"][0]) < 0.02)
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        ck("sage_hh_rest", abs(S["hh_rest"] - N["hh_rest"]) < 1e-6)
        ck("sage_hh_hopf", abs(S["hh_hopf"] - N["hh_hopf"]) < 1e-3)
        ck("sage_hh_spikes", S["hh_spikes8"] == int(np.sum(np.isfinite(hh_runs((8.0,), 250.0, 0.025)["spikes"]))))
        ck("sage_hh_f8", abs(S["hh_f8"] - N["hh_f8"]) < 0.1)
        ck("sage_fhn_C", abs(S["fhn_C1"] - N["fhn_C1"]) < 1e-12 and abs(S["fhn_C2"] - N["fhn_C2"]) < 1e-12)
        ck("sage_fhn_T1", abs(S["fhn_T1"] - N["fhn_T1"]) < 0.05)
        ck("sage_jj", abs(S["jj_range"][0] - N["jj_range"][0]) < 2e-3 and abs(S["jj_range"][1] - N["jj_range"][1]) < 2e-3)
        ck("sage_mem", np.allclose(S["mem_w"], N["mem_w"], atol=1e-6))
        ck("sage_hebb", S["hebb_trace"] == N["hebb_trace"] and S["hebb_sum"] == N["hebb_sum"]
           and np.allclose(S["digit_E"], N["digit_E"], atol=1e-12) and S["digit_fixed"] == N["digit_fixed"])
        ck("sage_hop_c", abs(S["hop_c"] - N["hop_c"]) < 1e-12)
        ck("sage_nm_fixed", np.allclose(np.array(S["nm_fixed"]), np.array(N["nm_fixed"]), atol=1e-8))
        sage = "已和 Sage 對照"
    print(f"neuro_forms：{len(ok)} 項 OK（{sage}）")
    return ok


if __name__ == "__main__":
    check()
