r"""
cycle_forms.py —— 極限環套娃的平面藝術（cycleart）用的曲線、格點與數字（numpy＋numba；計算都交給 ds_lcbif、ds_hilbert：Lynch 第 10、11 章）。

套娃（01）
    nest_coeffs(radii) -> {k: a_k}   Liénard ẋ = y − F(x)、ẏ = −x 的 F（奇次），Melnikov 函數 ∝ Π (r² − r_j²)：一階近似下環在 r_j
    nest_eps(radii, scale)           ε = scale·R / max_{[0,R]} |F|（R 是最外圈；臨界點用 np.roots，精確）
    nest(scale, radii=NEST_R) -> dict(eps, a, cycles=[dict(c, kind, T, pts)…])   ẋ = y − εF(x) 的環（返回映射的零點，D10.zeros）
    polar_r(pts, th)                 星形閉曲線（繞原點）在角 th 的半徑（週期內插）
    ring_index(x, y, curves)         (x, y) 在幾個閉曲線裡面（星形；給「套娃」的色帶）
表（02）
    hilbert_cells(mmax=9, nmax=9)    表 11.1 的 Ĥ(m, n)（ds_hilbert.TABLE）；formula_ok() 對 p. 290 的公式
鬆弛振盪（03、04）
    relax()                          ds_hilbert.relax_family：μ = 1…100 的 25 條環（Liénard 平面）
    waves(mus=WAVE_MU, n=2400)       各 μ（0.2…20，等比）一週期的 x(t)，相位 t/T 等分 n 點（起點：x 由負變正）
Poincaré 圓盤與球面（05、06）：例 11.2
    ex2_fates(U, V, W, t=60, h=0.02) 球面上一批點往前流 t 之後在哪裡 -> 類別（0：原點、1：環 A、2：其他）
    ex2_disk(nside)、ex2_curves()    圓盤的類別格、環與分界線（圓盤座標與球面座標）
三個小環（07）
    quad3()、quad3_d(cs)             ds_hilbert.quad3：二次系統，環在 c = 0.1、0.2、0.3
同宿（08）
    homoclinic()                     ds_lcbif.family1010：C 由 0 到 C* 的 31 條環
環的摺疊（09）
    FOLD_L = (1, −1)：ṙ = r(L0 + L1 r² + L2 r⁴)；fold_rings(L0s) -> [(L0, [(r, kind)…])…]（D10.toy_cycles）；fold_point() -> (L0* = L1²/(4L2), r* = √(−L1/(2L2)))
兩隻眼睛（10）
    eyes(lams_in, lams_out)          ds_lcbif.exer10_cycles：ẍ = x − x³ + ε(λ + x²)ẋ 的內環（左右各一）與外環
散度（11）
    divergence()                     定理 11.4 的環（THM4_A）、div 的正負段、∮div dt
位移地圖（12）
    disp_map(W, H)                   ẋ = y − (x + a3 x³ + x⁵)、ẏ = −x 在 (a3, c) 平面的位移 d(c)（a3 ∈ DISP_A、c ∈ DISP_C）；快取
numbers()                            畫面上所有的數字（快取）；check() 逐一核對，含 SageMath 的對照值

SageMath 對照：manim\\projects\\art\\cycleart\\codes\\sage_check\\cycle_forms_sage.py → data/cycle_forms_sage.json。
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from combkit import ds_core as DC
from combkit import ds_hilbert as H
from combkit import ds_lcbif as D10

njit = D10.njit
SAGE_JSON = Path(__file__).resolve().parent / "data" / "cycle_forms_sage.json"
CACHE = D10.CACHE
TAU = 2.0 * math.pi

NEST_R = (1.0, 2.0, 3.0, 4.0, 5.0)
NEST_SCALES = (0.05, 0.2, 0.5)
FOLD_L = (1.0, -1.0)
EYES_IN = (-0.99, -0.97, -0.95, -0.93, -0.91, -0.89, -0.87, -0.85, -0.83, -0.81)
EYES_OUT = (-0.79, -0.785, -0.78, -0.775, -0.77, -0.765, -0.76, -0.755)
DISP_A = (-2.8, -1.7)
DISP_C = (0.05, 2.6)
DISP_EPS = 1.0
REL_MU = H.REL_MU
WAVE_MU = tuple(float(v) for v in np.round(np.geomspace(0.2, 20.0, 25), 4))


# ---------------------------------------------------------------- 01 套娃
def _ck(k):
    return 2.0 * D10._dfact(k) / D10._dfact(k + 1)


def nest_coeffs(radii=NEST_R):
    s = np.poly([r * r for r in radii])[::-1]           # Π (s − r_j²) 的係數，s⁰ … s^n
    return {2 * m + 1: float(v) / _ck(2 * m + 1) for m, v in enumerate(s)}


def _F(a, x):
    return sum(v * x ** k for k, v in a.items())


def nest_eps(radii=NEST_R, scale=0.2):
    a = nest_coeffs(radii)
    R = max(radii)
    top = max(a)
    d = np.zeros(top)                                    # F' 的係數，x⁰ … x^{top−1}
    for k, v in a.items():
        d[k - 1] += k * v
    xs = [R] + [z.real for z in np.roots(d[::-1]) if abs(z.imag) < 1e-9 and 0 < z.real < R]
    Fmax = max(abs(_F(a, x)) for x in xs)
    return scale * R / Fmax, Fmax


@lru_cache(maxsize=None)
def nest(scale, radii=NEST_R):
    eps, Fmax = nest_eps(radii, scale)
    a = {k: eps * v for k, v in nest_coeffs(radii).items()}
    S = D10.lienard(a)
    R = max(radii)
    cs = np.linspace(0.3 * min(radii), R * 1.25, 400)
    out = []
    for c, kind in D10.zeros(S, cs, D10.RAY_Y, 0.002, 400.0, 200.0):
        C = D10.cycle(S, c, D10.RAY_Y, 0.0005, 1440)
        out.append(dict(c=float(c), kind=kind, T=C["T"], pts=C["pts"]))
    return dict(eps=eps, Fmax=Fmax, a=a, S=S, cycles=out)


def polar_r(pts, th):
    P = np.asarray(pts, float)
    a = np.arctan2(P[:, 1], P[:, 0])
    r = np.hypot(P[:, 0], P[:, 1])
    o = np.argsort(a)
    a, r = a[o], r[o]
    a = np.r_[a[-1] - TAU, a, a[0] + TAU]
    r = np.r_[r[-1], r, r[0]]
    return np.interp(np.asarray(th, float), a, r)


def star_ok(pts):
    """閉曲線繞原點的角度單調（星形），polar_r 才有意義。"""
    P = np.asarray(pts, float)
    d = np.diff(np.unwrap(np.arctan2(P[:, 1], P[:, 0])))
    return bool(np.all(d > 0) or np.all(d < 0))


def ring_index(x, y, curves):
    th = np.arctan2(y, x)
    r = np.hypot(x, y)
    return sum((r < polar_r(P, th)).astype(int) for P in curves)


# ---------------------------------------------------------------- 02 表
def hilbert_cells(mmax=9, nmax=9):
    return H.hat_cells(mmax, nmax)


def formula_ok(mmax=9, nmax=9):
    bad = [(m, n, v) for (m, n), v in hilbert_cells(mmax, nmax).items()
           if H.Hhat_formula(m, n) is not None and H.Hhat_formula(m, n) != v]
    return bad


# ---------------------------------------------------------------- 03、04 鬆弛振盪
def relax():
    return H.relax_family()


def waves(mus=WAVE_MU, n=2400):
    out = []
    for m in mus:
        q = H.rel_cycle(m)
        ts, xs = np.asarray(q["ts"], float), np.asarray(q["xs"], float)
        T = q["T"]
        k = int(np.argmax((xs[:-1] < 0) & (xs[1:] >= 0)))           # x 由負變正
        t0 = ts[k] + (0 - xs[k]) / (xs[k + 1] - xs[k]) * (ts[k + 1] - ts[k])
        ph = np.linspace(0, 1, n, endpoint=False)
        tt = (t0 + ph * T - ts[0]) % (ts[-1] - ts[0]) + ts[0]
        out.append(np.interp(tt, ts, xs))
    return np.array(out)


# ---------------------------------------------------------------- 05、06 例 11.2 的 Poincaré 圓盤與球面
try:
    from numba import prange
except Exception:  # noqa: BLE001
    prange = range


@njit(cache=True, parallel=True)
def _fates(tx, ty, n, P, h, steps):
    out = np.empty_like(P)
    for q in prange(P.shape[0]):
        pu, pv, pw = np.empty(n + 1), np.empty(n + 1), np.empty(n + 1)
        u, v, w = P[q, 0], P[q, 1], P[q, 2]
        for _ in range(steps):
            a1, b1, c1 = H._sph(tx, ty, n, u, v, w, pu, pv, pw)
            a2, b2, c2 = H._sph(tx, ty, n, u + .5 * h * a1, v + .5 * h * b1, w + .5 * h * c1, pu, pv, pw)
            a3, b3, c3 = H._sph(tx, ty, n, u + .5 * h * a2, v + .5 * h * b2, w + .5 * h * c2, pu, pv, pw)
            a4, b4, c4 = H._sph(tx, ty, n, u + h * a3, v + h * b3, w + h * c3, pu, pv, pw)
            u += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            v += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            w += h / 6 * (c1 + 2 * c2 + 2 * c3 + c4)
            r = np.sqrt(u * u + v * v + w * w)
            u, v, w = u / r, v / r, w / r
        out[q, 0], out[q, 1], out[q, 2] = u, v, w
    return out


def sphere_flow(S, P, t=60.0, h=0.02):
    P = np.ascontiguousarray(np.asarray(P, float).reshape(-1, 3))
    steps = max(int(abs(t) / h), 1)
    return _fates(S.tx, S.ty, H.degree(S), P, float(math.copysign(h, t)), steps)


EX2_T = 60.0           # 05、06：球面上往前流的時間（球面的時間，已乘 w^{1−n}）
EX2_H = 0.02


def ex2_fate(Q):
    """流完之後的點 Q (m,3) -> (類別, 角度)：類別 0 是原點的穩定焦點（角度繞原點），1 是穩定環 A（角度繞 A 裡面的 (0, 1)）。"""
    x, y = H.undisk(Q[:, 0], Q[:, 1])
    near0 = np.hypot(x, y) < 0.5
    k = np.where(near0, 0, 1)
    ang = np.where(near0, np.arctan2(y, x), np.arctan2(y - 1.0, x))
    return k, ang


def _ex2_disk_build(n):
    u, v = np.meshgrid(np.linspace(-1, 1, n), np.linspace(1, -1, n))
    q = u * u + v * v
    m = q < 1.0
    P = np.stack([u[m], v[m], np.sqrt(np.maximum(1.0 - q[m], 0.0))], -1)
    k, ang = ex2_fate(sphere_flow(H.EX2(), P, EX2_T, EX2_H))
    K = np.full((n, n), -1, np.int8)
    A = np.zeros((n, n))
    K[m], A[m] = k, ang
    return dict(K=K, A=A)


def ex2_disk(n=1800):
    """圓盤 [-1, 1]² 的 n×n 格（第 0 列是 v = 1）：K 類別（圓外 −1）、A 角度。快取。"""
    return D10._cached(f"cycleart_ex2disk_{n}", 1, lambda: _ex2_disk_build(n))


def ex2_curves():
    """例 11.2：環 A、O（平面座標）、分界線與螺線（圓盤座標）、無窮遠的鞍點角 θ。"""
    C = H.ex2_cycles()
    Ar = H.ex2_arcs()
    return dict(A=C["A"], O=C["O"], saddle_out=Ar["saddle_out"], saddle_in=Ar["saddle_in"], spirals=Ar["spirals"],
                t1=Ar["t1"], t2=Ar["t2"], eq=[(0.0, 0.0), (0.0, 1.0)])


def ex2_extra(n=10, t=40.0):
    """圓盤上幾條補充的軌跡（從單位圓旁邊均勻取 n 點，往前流）：球面座標 (N,3) 的 list。"""
    S = H.EX2()
    out = []
    for th in np.linspace(0, TAU, n, endpoint=False) + 0.3:
        e = 0.02
        p = np.array([math.cos(th) * math.sqrt(1 - e * e), math.sin(th) * math.sqrt(1 - e * e), e])
        out.append(H.sphere_traj(S, p, t, h=0.005, nmax=3000, on_sphere=True))
    return out


# ---------------------------------------------------------------- 07 三個小環
def quad3():
    return H.quad3()


def quad3_cycles():
    return H.quad3_cycles()


def quad3_d(cs):
    return H.quad3_d(cs)


# ---------------------------------------------------------------- 08 同宿
def homoclinic():
    F = D10.family1010()
    return dict(F, Cstar=D10.C_star()["C2"])


# ---------------------------------------------------------------- 09 環的摺疊
def fold_point(L=FOLD_L):
    L1, L2 = L
    return L1 * L1 / (4 * L2), math.sqrt(-L1 / (2 * L2))


def fold_rings(L0s, L=FOLD_L):
    return [(float(L0), D10.toy_cycles(float(L0), L[0], L[1])) for L0 in L0s]


# ---------------------------------------------------------------- 10 兩隻眼睛
def _eyes_build():
    rows = []
    for lam in EYES_IN + EYES_OUT:
        for q in D10.exer10_cycles(lam):
            rows.append((lam, q["kind"], D10.resample(q["pts"], 720)))
    lam = np.array([r[0] for r in rows])
    kind = np.array([1 if r[1] == "stable" else 0 for r in rows])
    return dict(lam=lam, kind=kind, pts=np.array([r[2] for r in rows]))


def eyes():
    """dict(lam, kind (1 穩定), pts (m,720,2))：EYES_IN 的內環（左右眼）與外環、EYES_OUT 的外環對。快取。"""
    return D10._cached("cycleart_eyes", 1, _eyes_build)


def eyes_melnikov():
    """Hopf（焦點 (±1, 0) 的跡 ε(λ + 1) = 0）與同宿（λ = −R(0)，R = ∮x²y dx / ∮y dx 沿 8 字的一半）的 λ；R_MIN 是外環的鞍結點。"""
    m = D10.R_min()
    return dict(hopf=-1.0, hom=-D10.R_in(0.0), sn=-m["R"], sn_h=m["h"])


# ---------------------------------------------------------------- 11 散度
def divergence(a=H.THM4_A):
    C = H.thm4_cycle(*a)
    return dict(C, runs=H.div_runs(*a), a=a, mult=math.exp(C["I"]))


# ---------------------------------------------------------------- 12 位移地圖
def disp_sys(a3, eps=DISP_EPS):
    return H.lien5(1.0, a3, 1.0, eps)


def _disp_build(W, Hn):
    A = np.linspace(*DISP_A, W)
    Cs = np.linspace(DISP_C[1], DISP_C[0], Hn)              # 第 0 列是 c 最大
    D = np.empty((Hn, W))
    for j, a3 in enumerate(A):
        D[:, j] = D10.disp(disp_sys(float(a3)), Cs, D10.RAY_Y, 0.002, 200.0, 200.0)
    return dict(A=A, C=Cs, D=D)


def disp_map(W=240, Hn=180):
    return D10._cached(f"cycleart_disp_{W}x{Hn}", 1, lambda: _disp_build(W, Hn))


def disp_cycles(a3):
    S = disp_sys(a3)
    out = []
    for c, kind in D10.zeros(S, np.linspace(*DISP_C, 160), D10.RAY_Y, 0.002, 200.0, 200.0):
        out.append(dict(c=float(c), kind=kind))
    return out


def disp_thresh():
    return H.ex10_thresh(DISP_EPS)


# ---------------------------------------------------------------- 數字
def _numbers_build():
    out = {}
    out["nest_eps"] = [nest(sc)["eps"] for sc in NEST_SCALES]
    out["nest_c"] = [[q["c"] for q in nest(sc)["cycles"]] for sc in NEST_SCALES]
    out["nest_kinds"] = [[q["kind"] for q in nest(sc)["cycles"]] for sc in NEST_SCALES]
    out["nest_T"] = [[q["T"] for q in nest(sc)["cycles"]] for sc in NEST_SCALES]
    out["nest_mel"] = H.mel_roots(nest_coeffs())
    out["table_bad"] = len(formula_ok())
    out["T_lead"] = 3.0 - 2.0 * math.log(2.0)
    R = relax()
    out["T100"] = float(R["T"][-1])
    out["T1"] = float(R["T"][0])
    out["T10"] = float(H.rel_cycle(10.0)["T"])
    C = ex2_curves()
    out["ex2_kinds"] = [C["A"]["kind"], C["O"]["kind"]]
    out["ex2_c"] = [C["A"]["c"], C["O"]["c"]]
    out["ex2_T"] = [C["A"]["T"], C["O"]["T"]]
    out["ex2_I"] = [C["A"]["I"], C["O"]["I"]]
    out["ex2_theta"] = [C["t1"], C["t2"]]
    q = quad3()
    out["q3_cs"] = [round(c, 12) for c in q["cs"]]
    out["q3_l"] = [q[k] for k in ("l1", "l2", "l3", "l4", "l5", "l6")]
    out["q3_d"] = [float(v) for v in quad3_d(np.array(q["cs"]))]
    out["Cstar"] = float(homoclinic()["Cstar"])
    out["fold_L0"], out["fold_r"] = fold_point()
    e = eyes_melnikov()
    out["eyes_hopf"], out["eyes_hom"], out["eyes_sn"] = e["hopf"], e["hom"], e["sn"]
    Dv = divergence()
    out["div_I"], out["div_c"], out["div_T"], out["div_mult"] = float(Dv["I"]), float(Dv["c"]), float(Dv["T"]), float(Dv["mult"])
    out["disp_thresh"] = float(disp_thresh())
    out["disp_c25"] = [q["c"] for q in disp_cycles(-2.5)]
    out["disp_mel"] = -math.sqrt(40.0 / 9.0)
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
    # 01：Melnikov 的根就是 1…5；三個 ε 都找到 5 個、穩定與不穩定交錯、都是星形；ε 越小越貼近一階近似
    ck("nest_mel", np.allclose(N["nest_mel"], NEST_R, atol=1e-12))
    for i, sc in enumerate(NEST_SCALES):
        cyc = nest(sc)["cycles"]
        ck(f"nest_{sc}", len(cyc) == 5 and N["nest_kinds"][i] == ["stable", "unstable"] * 2 + ["stable"]
           and all(star_ok(q["pts"]) for q in cyc))
    dev = [max(abs(c - r) for c, r in zip(cs, NEST_R)) for cs in N["nest_c"]]
    ck("nest_order", dev[0] < dev[1] < dev[2] and dev[0] < 0.01)
    # 01 的第二法：ring_index 在圓心是 5、在最外圈外面是 0
    cyc = [q["pts"] for q in nest(0.5)["cycles"]]
    ck("ring_index", int(ring_index(np.array([0.01]), np.array([0.0]), cyc)[0]) == 5
       and int(ring_index(np.array([6.0]), np.array([0.0]), cyc)[0]) == 0)
    # 02：表 11.1 與 p. 290 的公式（第二法）
    ck("table", N["table_bad"] == 0 and hilbert_cells()[(1, 9)] == 4)
    # 03、04：T/μ → 3 − 2 ln 2（μ = 100 時差 1% 以內）
    ck("relax_lead", abs(N["T100"] / 100 - N["T_lead"]) / N["T_lead"] < 0.01)
    W = waves()
    ck("waves", W.shape == (len(WAVE_MU), 2400) and abs(W.max() - 2 / math.sqrt(3)) < 0.02)
    # 05、06：A 穩定（∮div < 0）、O 不穩定（∮div > 0）；無窮遠的 θ 是 g 的根、差 π
    ck("ex2_div", N["ex2_I"][0] < 0 < N["ex2_I"][1] and N["ex2_kinds"] == ["stable", "unstable"])
    ck("ex2_theta", abs(N["ex2_theta"][1] - N["ex2_theta"][0] - math.pi) < 1e-9
       and max(abs(float(H.g_theta(H.EX2(), th))) for th in N["ex2_theta"]) < 1e-9)
    D = ex2_disk()
    ck("ex2_fates", set(np.unique(D["K"]).tolist()) == {-1, 0, 1})
    # 第二法：不穩定環 O 就是兩塊去向的分界（O 往內縮 3% 的點流到原點、往外放 3% 的點流到環 A）
    O = ex2_curves()["O"]["pts"][::40]
    n = D["K"].shape[0]
    for f, want in ((0.97, 0), (1.03, 1)):
        u, v = H.disk(O[:, 0] * f, O[:, 1] * f)
        i = np.round((1 - v) / 2 * (n - 1)).astype(int)
        j = np.round((u + 1) / 2 * (n - 1)).astype(int)
        ck(f"ex2_O_{f}", bool(np.all(D["K"][i, j] == want)))
    # 07：三個零點，正負交錯
    q = quad3()
    ck("q3", max(abs(v) for v in N["q3_d"]) < 1e-12 and list(q["kinds"]) == ["stable", "unstable", "stable"])
    # 08：C* 的兩種求法（射擊法、二分軌跡命運）一致
    Cs = D10.C_star()
    ck("Cstar", abs(Cs["C"] - Cs["C2"]) < 1e-7 and abs(Cs["C_fate"] - Cs["C2"]) < 1e-6)
    # 09：摺疊點兩側環的個數 2 → 0
    L0, rf = N["fold_L0"], N["fold_r"]
    ck("fold", len(D10.toy_cycles(L0 + 1e-3, *FOLD_L)) == 2 and len(D10.toy_cycles(L0 - 1e-3, *FOLD_L)) == 0
       and abs(rf * rf - 0.5) < 1e-15)
    # 10：內環只在 λ < λ_hom 附近才有（ε = 0.1，一階近似）
    E = eyes()
    lam_in = sorted(set(E["lam"][E["kind"] == 1].tolist()))
    ck("eyes", abs(N["eyes_hom"] + 0.8) < 1e-9 and min(lam_in) <= -0.99 and N["eyes_sn"] > N["eyes_hom"])
    # 11：h'(c) = exp(∮div)（定理 11.3 的兩種算法）
    Dv = divergence()
    hp = H.hprime(H.thm4_sys(*Dv["a"]), Dv["c"])
    ck("div_hprime", abs(hp - Dv["mult"]) / Dv["mult"] < 1e-3)
    # 12：門檻兩側環的個數 2 → 0；ε = 1 的門檻比一階近似 −√(40/9) 低
    th = N["disp_thresh"]
    ck("disp", len(disp_cycles(th - 0.02)) == 2 and len(disp_cycles(th + 0.02)) == 0 and th < N["disp_mel"])
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        ck("sage_nest_mel", np.allclose(S["nest_mel_roots"], NEST_R, atol=1e-12))
        for i, n in enumerate(S["nest"]):
            ck(f"sage_nest_eps{i}", abs(n["eps"] - N["nest_eps"][i]) / N["nest_eps"][i] < 1e-10)
            ck(f"sage_nest_c{i}", [k for _, k in n["cycles"]] == N["nest_kinds"][i]
               and max(abs(c - d) for (c, _), d in zip(n["cycles"], N["nest_c"][i])) < 2e-5)
        ck("sage_T_lead", abs(S["T_lead"] - N["T_lead"]) < 1e-14)
        ck("sage_rel", abs(S["rel_mu1"][1] - N["T1"]) < 1e-6 and abs(S["rel_mu10"][1] - N["T10"]) < 1e-5)
        ck("sage_ex2_eq", [e["p"] for e in S["ex2_eq"]] == [[0.0, 0.0], [0.0, 1.0]])
        ck("sage_ex2_theta", np.allclose(S["ex2_theta"], N["ex2_theta"], atol=1e-12))
        ck("sage_ex2_A", abs(S["ex2_A"]["c"] - N["ex2_c"][0]) < 1e-6 and abs(S["ex2_A"]["T"] - N["ex2_T"][0]) < 1e-5
           and abs(S["ex2_A"]["I"] - N["ex2_I"][0]) < 1e-4)
        ck("sage_ex2_O", abs(S["ex2_O"]["c"] - N["ex2_c"][1]) < 1e-6 and abs(S["ex2_O"]["T"] - N["ex2_T"][1]) < 1e-5
           and abs(S["ex2_O"]["I"] - N["ex2_I"][1]) < 1e-4 and S["ex2_O"]["kind"] == "unstable")
        sg = [np.sign(v) for v in S["q3_d_between"]]
        ck("sage_q3", max(abs(v) for v in S["q3_d_at"]) < 1e-8 and sg == [1, -1, 1, -1])
        ck("sage_fold", S["fold_L0"] == "-1/4" and S["fold_r2"] == "1/2")
        ck("sage_eyes", S["eyes_hom_R"] == "4/5" and abs(S["eyes_sn"][0] - N["eyes_sn"]) < 1e-6
           and S["eyes_trace"].replace(" ", "") in ("(lam+1)*ep", "ep*(lam+1)"))
        ck("sage_div", abs(S["div"]["c"] - N["div_c"]) < 1e-6 and abs(S["div"]["T"] - N["div_T"]) < 1e-5
           and abs(S["div"]["I"] - N["div_I"]) < 1e-4)
        ck("sage_disp_mel", abs(min(S["disp_mel_thresh_f"]) - N["disp_mel"]) < 1e-12)
        ck("sage_disp_c25", [k for _, k in S["disp_c25"]] == ["unstable", "stable"]
           and max(abs(c - d) for (c, _), d in zip(S["disp_c25"], N["disp_c25"])) < 1e-6)
        sage = "已和 Sage 對照"
    print(f"cycle_forms：{len(ok)} 項 OK（{sage}）")
    return ok


if __name__ == "__main__":
    check()
