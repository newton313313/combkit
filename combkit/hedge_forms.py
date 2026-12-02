r"""
hedge_forms.py —— Chern–Simons 刺蝟（hedgeart）用的幾何與數字（numpy；不 import manim）。

慣例沿用 combkit/cs_core.py（freed_cs 專案）：SU(2) 元素 g = g0 + Σ g_a e_a，e_a = iσ_a；ℝ³ 定向 dx∧dy∧dz。
這裡把 g 存成 4 個實數 (g0, g1, g2, g3)（單位四元數），乘法照 e_a e_b = −δ_ab − ε_abc e_c：
    (a0, a)(b0, b) = (a0 b0 − a·b, a0 b + b0 a − a × b)
全部向量化（可以一次算一整張點陣）；和 cs_core 的 2×2 複數矩陣算法在 check() 裡逐點比對。

一、刺蝟與纏繞密度
    qmul、qconj、qmat(q)           四元數乘法、共軛（= 逆）、轉成 cs_core 的 2×2 矩陣
    hedge_q(X, n, c, R)            中心 c、半徑 R 的刺蝟 g = cos f + sin f x̂·e，f = nπ(1 − P(r/R))（r ≥ R 時 g = 1）；
                                   P = profile：預設 smooth = 3ρ² − 2ρ³，prof="lin" 是 cs_core 的 P = ρ
    field_q(X, spec)               spec = [(n, c, R), …] 依序相乘 g = g_1 g_2 …
    spines(X, n)                   刺：g 的虛部 sin f · x̂（ℝ³ 的向量場）
    density(X, spec, h)            纏繞密度 (1/24π²) Tr(g⁻¹dg)³ 的 dx∧dy∧dz 係數 = det(v_1, v_2, v_3)/(2π²)，v_i = Im(g⁻¹∂_i g)
    density_radial(r, n, prof)     單一刺蝟的解析式 f'(r) sin² f / (2π² r²)
    degree3d(spec, N, L)           在 [−L, L]³ 上用中點法積分密度（一層一層算）
二、Hopf 纖維（x ↦ Ad_{g(x)} e_3 ∈ S² 的原像）
    hopf(X, spec)                  x ↦ g e_3 g⁻¹
    fiber_base(p)                  一個 q0 使 q0 e_3 q0⁻¹ = p
    fiber_curves(p, n, m)          S² 上的點 p 在刺蝟 n 下的原像：n 條閉曲線（解析：沿纖維 q0 e^{t e_3} 反解 f 與 x̂）
    linking(C1, C2)                Gauss 積分的環繞數
三、Chern–Simons 的其他畫面
    lens_values(p)                 L(p, 1) 上可約平坦聯絡的 CS 值 {n²/p mod 1}（Fraction；號誌依定向約定）
    fricke(x, y, z)                x² + y² + z² − xyz − 2（= tr[A, B]，x = tr A、y = tr B、z = tr AB）
    pants_density(t1, t2, th)      h1、h2 的共軛角固定、u 依 Haar 亂數時，ϑ(h1 u h2 u⁻¹) 的機率密度 sin ϑ/(2 sin t1 sin t2)
    hol_path(lam, m)               A = λ a(s) ds，a = cos 2πs e_1 + sin 3s e_2 + s e_3：水平截面 g' = −A g（RK4）
    stereo(q)                      S³ → ℝ³ 的立體投影（從 −1）
numbers()、check()（讀 data/hedge_forms_sage.json：SageMath 對照）

SageMath 對照：manim\\projects\\art\\hedgeart\\codes\\sage_check\\hedge_forms_sage.py → data/hedge_forms_sage.json。
"""
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

from combkit import cs_core as CS

SAGE_JSON = Path(__file__).resolve().parent / "data" / "hedge_forms_sage.json"
PI = math.pi
SPEC_PAIR = [(1, (-0.55, 0.0, 0.0), 1.0), (-1, (0.55, 0.0, 0.0), 1.0)]                        # 03
SPEC_TRIAD = [(1, (0.0, 0.62, 0.0), 1.0), (1, (-0.54, -0.31, 0.0), 1.0), (-1, (0.54, -0.31, 0.0), 1.0)]   # 04
ADD_N = (-2, -1, 0, 1, 2)                                                                     # 12
ADD_C = 0.45
HOL_A = lambda s: np.array([np.cos(2 * PI * s), np.sin(3 * s), s])                            # 11


# ---------------------------------------------------------------- 一、四元數
def qmul(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a0, av = a[..., :1], a[..., 1:]
    b0, bv = b[..., :1], b[..., 1:]
    s = a0 * b0 - np.sum(av * bv, -1, keepdims=True)
    v = a0 * bv + b0 * av - np.cross(av, bv)
    return np.concatenate([s, v], -1)


def qconj(a):
    a = np.array(a, float)
    a[..., 1:] *= -1
    return a


def qmat(q):
    return q[0] * CS.I2 + q[1] * CS.E[0] + q[2] * CS.E[1] + q[3] * CS.E[2]


def profile(rho, prof="smooth"):
    """1 − f/(nπ) 的形狀：lin = ρ（cs_core 的 f = nπ(1 − ρ)）；smooth = 3ρ² − 2ρ³（兩端斜率為 0，乘積的密度才連續）。"""
    rho = np.clip(rho, 0.0, 1.0)
    return rho if prof == "lin" else 3 * rho ** 2 - 2 * rho ** 3


def profile_d(rho, prof="smooth"):
    rho = np.asarray(rho, float)
    return np.ones_like(rho) if prof == "lin" else 6 * rho * (1 - rho)


def profile_inv(u, prof="smooth"):
    """profile 的反函數（u ∈ [0, 1]）：smooth 用三次方程的三角解 ρ = ½ + cos((arccos(1 − 2u) − 2π)/3)。"""
    u = np.clip(np.asarray(u, float), 0.0, 1.0)
    if prof == "lin":
        return u
    return 0.5 + np.cos((np.arccos(1 - 2 * u) - 2 * PI) / 3)


def hedge_q(X, n, c=(0.0, 0.0, 0.0), R=1.0, prof="smooth"):
    D = np.asarray(X, float) - np.asarray(c, float)
    r = np.linalg.norm(D, axis=-1)
    f = np.where(r < R, n * PI * (1 - profile(r / R, prof)), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        u = np.where(r[..., None] > 1e-14, D / r[..., None], 0.0)
    return np.concatenate([np.cos(f)[..., None], np.sin(f)[..., None] * u], -1)


def field_q(X, spec, prof="smooth"):
    X = np.asarray(X, float)
    g = np.zeros(X.shape[:-1] + (4,))
    g[..., 0] = 1.0
    for n, c, R in spec:
        g = qmul(g, hedge_q(X, n, c, R, prof))
    return g


def spines(X, n, c=(0.0, 0.0, 0.0), R=1.0, prof="smooth"):
    return hedge_q(X, n, c, R, prof)[..., 1:]


def density(X, spec, h=1e-4, prof="smooth"):
    X = np.asarray(X, float)
    gi = qconj(field_q(X, spec, prof))
    V = []
    for i in range(3):
        d = np.zeros(3)
        d[i] = h
        dg = (field_q(X + d, spec, prof) - field_q(X - d, spec, prof)) / (2 * h)
        V.append(qmul(gi, dg)[..., 1:])
    return np.einsum("...i,...i->...", V[0], np.cross(V[1], V[2])) / (2 * PI ** 2)


def density_radial(r, n, R=1.0, prof="smooth"):
    """單一刺蝟：ρ(r) = f'(r) sin² f / (2π² r²)，f = nπ(1 − P(r/R))。"""
    r = np.asarray(r, float)
    rho = r / R
    f = n * PI * (1 - profile(rho, prof))
    fp = -n * PI * profile_d(rho, prof) / R
    with np.errstate(invalid="ignore", divide="ignore"):
        out = fp * np.sin(f) ** 2 / (2 * PI ** 2 * r ** 2)
    lim = -n ** 3 * PI / (2 * R ** 3) if prof == "lin" else 0.0       # r → 0 的極限
    out = np.where(r < 1e-9, lim, out)
    return np.where(r < R, out, 0.0)


def degree3d(spec, N=160, L=None, prof="smooth"):
    if L is None:
        L = max(np.max(np.abs(c)) + R for _, c, R in spec) * 1.02
    xs = -L + (np.arange(N) + 0.5) * (2 * L / N)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    tot = 0.0
    for z in xs:
        P = np.stack([X, Y, np.full_like(X, z)], -1)
        tot += float(density(P, spec, 1e-4, prof).sum())
    return tot * (2 * L / N) ** 3


# ---------------------------------------------------------------- 二、Hopf 纖維
E3 = np.array([0.0, 0.0, 0.0, 1.0])


def adj(q, v):
    q = np.asarray(q, float)
    w = np.concatenate([np.zeros(np.shape(v)[:-1] + (1,)), v], -1)
    return qmul(qmul(q, w), qconj(q))[..., 1:]


def hopf(X, spec, prof="smooth"):
    g = field_q(X, spec, prof)
    return adj(g, np.broadcast_to([0.0, 0.0, 1.0], g.shape[:-1] + (3,)))


def fiber_base(p):
    p = np.asarray(p, float) / np.linalg.norm(p)
    z = np.array([0.0, 0.0, 1.0])
    ax = np.cross(z, p)
    s = np.linalg.norm(ax)
    if s < 1e-12:
        if p[2] > 0:
            return np.array([1.0, 0, 0, 0])
        return np.array([0.0, 1.0, 0, 0])
    ax /= s
    b = math.atan2(s, float(z @ p))
    for a in (b / 2, -b / 2):
        q = np.r_[math.cos(a), math.sin(a) * ax]
        if np.allclose(adj(q, z), p, atol=1e-12):
            return q
    raise RuntimeError("fiber_base")


def fiber_curves(p, n, m=1200, R=1.0, prof="smooth"):
    q0 = fiber_base(p)
    t = np.linspace(0, 2 * PI, m, endpoint=False)
    Q = qmul(q0, np.c_[np.cos(t), np.zeros(m), np.zeros(m), np.sin(t)])
    phi = np.arccos(np.clip(Q[:, 0], -1, 1))
    u = Q[:, 1:] / np.linalg.norm(Q[:, 1:], axis=1, keepdims=True)
    out = []
    for k in range(0, n):                                # f = φ + 2πk（sin f > 0）
        if 2 * k + 1 <= n:
            f = phi + 2 * PI * k
            out.append(profile_inv(1 - f / (n * PI), prof)[:, None] * R * u)
    for k in range(1, n + 1):                            # f = 2πk − φ（sin f < 0）
        if 2 * k <= n:
            f = 2 * PI * k - phi
            out.append(-profile_inv(1 - f / (n * PI), prof)[:, None] * R * u)
    return out


def linking(C1, C2):
    """閉曲線 C1、C2（(m,3)）的 Gauss 環繞數 (1/4π)∮∮ (r1 − r2)·(dr1 × dr2)/|r1 − r2|³（中點法）。"""
    d1 = np.roll(C1, -1, 0) - C1
    d2 = np.roll(C2, -1, 0) - C2
    m1, m2 = C1 + d1 / 2, C2 + d2 / 2
    r = m1[:, None, :] - m2[None, :, :]
    num = np.einsum("ijk,ijk->ij", r, np.cross(d1[:, None, :], d2[None, :, :]))
    return float(np.sum(num / np.linalg.norm(r, axis=-1) ** 3) / (4 * PI))


def fiber_points(lat=(0.55, 1.15, 1.7, 2.35), nlon=8):
    """S² 上 len(lat) 圈緯度（極角，弧度）× nlon 個經度的點；回傳 [(極角編號, 經度編號, p)]。"""
    out = []
    for i, th in enumerate(lat):
        for j in range(nlon):
            ph = 2 * PI * (j + 0.5 * (i % 2)) / nlon
            out.append((i, j, np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])))
    return out


# ---------------------------------------------------------------- 三、其他
def lens_values(p):
    return sorted({Fraction(k * k, p) % 1 for k in range(p // 2 + 1)})


def fricke(x, y, z):
    return x * x + y * y + z * z - x * y * z - 2


def pants_density(t1, t2, th):
    th = np.asarray(th, float)
    lo, hi = CS.pants_range(t1, t2)
    return np.where((th >= lo) & (th <= hi), np.sin(th) / (2 * math.sin(t1) * math.sin(t2)), 0.0)


def hol_path(lam, m=2000):
    """回傳 (m + 1, 4) 的 g(s)，s = 0..1；g' = −λ a(s) g（四元數 RK4）。"""
    g = np.array([1.0, 0, 0, 0])
    h = 1.0 / m
    out = [g]

    def F(s, g):
        return -qmul(np.r_[0.0, lam * HOL_A(s)], g)
    for j in range(m):
        s = j * h
        k1 = F(s, g)
        k2 = F(s + h / 2, g + h / 2 * k1)
        k3 = F(s + h / 2, g + h / 2 * k2)
        k4 = F(s + h, g + h * k3)
        g = g + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(g)
    return np.array(out)


def stereo(q):
    q = np.asarray(q, float)
    return q[..., 1:] / (1 + q[..., :1])


HOL_LAM = tuple(round(0.5 + 0.25 * k, 2) for k in range(24))                                  # 11


# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def numbers():
    N = {}
    N["deg_single"] = [CS.hedgehog_degree(n) for n in (1, 2, 3, 4)]
    P = fiber_points()
    lk = {}
    for n in (1, 2, 3):
        A = fiber_curves(P[0][2], n, 900)
        B = fiber_curves(P[-1][2], n, 900)
        lk[n] = sum(linking(a, b) for a in A for b in B)
    N["link"] = lk
    N["lens"] = {p: [str(x) for x in lens_values(p)] for p in (5, 7, 12)}
    N["hol_angle"] = [CS.conj_angle(qmat(hol_path(l)[-1])) for l in HOL_LAM]
    return N


def check():
    N = numbers()
    ok = []

    def ck(name, cond):
        assert cond, name
        ok.append(name)
    rng = np.random.default_rng(5)
    # 四元數乘法 = cs_core 的矩陣乘法
    a, b = rng.normal(size=4), rng.normal(size=4)
    ck("qmul_matrix", np.allclose(qmat(qmul(a, b)), qmat(a) @ qmat(b)))
    # 刺蝟 = cs_core.hedgehog；密度 = cs_core.winding_density（矩陣、有限差分）；解析式
    for n in (1, 2, 3):
        gC = CS.hedgehog(CS.hedgehog_f(n))
        Xs = rng.uniform(-0.6, 0.6, size=(6, 3))
        ck(f"hedge_eq_{n}", all(np.allclose(qmat(hedge_q(x, n, prof="lin")), gC(x)) for x in Xs))
        ck(f"density_eq_{n}", all(abs(density(x, [(n, (0, 0, 0), 1.0)], prof="lin") - CS.winding_density(gC, x)) < 1e-6
                                  for x in Xs))
        rr = np.linalg.norm(Xs, axis=1)
        for pr in ("lin", "smooth"):
            ck(f"density_radial_{n}_{pr}", np.allclose(density(Xs, [(n, (0, 0, 0), 1.0)], prof=pr), density_radial(rr, n, prof=pr),
                                                     atol=1e-6))
        ck(f"deg_smooth_{n}", abs(CS.radial_integral(lambda x: float(density_radial(np.linalg.norm(x), n)), 1.0) + n) < 1e-9)
    u = np.linspace(0, 1, 101)
    ck("profile_inv", np.allclose(profile(profile_inv(u)), u, atol=1e-12) and np.allclose(profile_inv(profile(u)), u, atol=1e-9))
    ck("deg_single", np.allclose(N["deg_single"], [-1, -2, -3, -4], atol=1e-6))
    ck("deg_grid_1", abs(degree3d([(1, (0, 0, 0), 1.0)], 120, prof="lin") + 1) < 5e-3)
    ck("deg_grid_1s", abs(degree3d([(1, (0, 0, 0), 1.0)], 120) + 1) < 5e-3)
    ck("deg_pair", abs(degree3d(SPEC_PAIR)) < 5e-3)
    ck("deg_triad", abs(degree3d(SPEC_TRIAD) + 1) < 5e-3)
    ck("deg_add", all(abs(degree3d([(a, (-ADD_C, 0, 0), 1.0), (b, (ADD_C, 0, 0), 1.0)], 100) + a + b) < 2e-2
                      for a in ADD_N for b in ADD_N if a <= b))           # 12：映射度可加（a、b 對調只差乘法順序）
    # Hopf 纖維：原像真的映到 p；n 條；環繞數 = ±n（Gauss 積分，第二法：Hopf 不變量 = 映射度）
    for i, j, p in fiber_points()[::5]:
        for n in (1, 2, 3):
            for pr in ("lin", "smooth"):
                C = fiber_curves(p, n, 400, prof=pr)
                ck(f"fiber_{i}{j}_{n}_{pr}", len(C) == n and all(np.allclose(hopf(c, [(n, (0, 0, 0), 1.0)], pr), p, atol=1e-9)
                                                                 for c in C))
    ck("linking", all(abs(abs(N["link"][n]) - n) < 2e-2 for n in (1, 2, 3)))
    ck("linking_sign", len({np.sign(N["link"][n]) for n in (1, 2, 3)}) == 1)
    # 透鏡空間：和 cs_core.lens_cs_set（浮點）一致
    for p in range(1, 40):
        fl = sorted({round(x, 9) % 1.0 for x in CS.lens_cs_set(p)[0]})
        ck(f"lens_{p}", np.allclose([float(x) for x in lens_values(p)], fl))
    # Fricke：隨機的 SU(2)
    for _ in range(5):
        A, B = CS.random_su2(rng), CS.random_su2(rng)
        lhs, rhs = CS.fricke(A, B)
        ck("fricke", abs(lhs - rhs) < 1e-12 and abs(rhs - fricke(*(float(np.real(np.trace(M))) for M in (A, B, A @ B)))) < 1e-12)
    # 褲子：密度積分 = 1；範圍 = Monte Carlo（第二法）
    for t1, t2 in ((0.9, 2.0), (PI / 3, PI / 2), (2.5, 2.2)):
        th = np.linspace(0, PI, 200001)
        ck("pants_norm", abs(np.trapz(pants_density(t1, t2, th), th) - 1) < 1e-4)
        lo, hi = CS.pants_range(t1, t2)
        mlo, mhi = CS.pants_sample(t1, t2, 4000)
        ck("pants_mc", lo - 1e-9 <= mlo < lo + 0.05 and hi - 0.05 < mhi <= hi + 1e-9)
        rng2 = np.random.default_rng(11)
        sam = []
        h1 = CS.exp_su2([0, 0, t1])
        for _ in range(8000):
            u = CS.random_su2(rng2)
            sam.append(CS.conj_angle(h1 @ u @ CS.exp_su2([0, 0, t2]) @ np.linalg.inv(u)))
        mid = (lo + hi) / 2
        pm = np.mean(np.array(sam) < mid)
        th2 = np.linspace(lo, mid, 20001)
        ck("pants_hist", abs(pm - np.trapz(pants_density(t1, t2, th2), th2)) < 0.02)
    # 和樂路徑：四元數 RK4 = cs_core.holonomy（矩陣 RK4）
    for lam in (0.5, 2.0, 6.25):
        h = CS.holonomy(lambda s: lam * CS.su2(HOL_A(s)), 2000)
        ck(f"hol_{lam}", np.allclose(qmat(hol_path(lam)[-1]), h, atol=1e-10))
    G = hol_path(3.0)
    ck("hol_unit", np.allclose(np.linalg.norm(G, axis=1), 1, atol=1e-9))
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        ck("sage_deg", S["deg_single"] == [-1, -2, -3, -4] and S["deg_smooth"] == [-1, -2, -3, -4])
        pts = np.array(S["dens_pts"], float)
        for key, spec in (("dens_single2", [(2, (0, 0, 0), 1.0)]), ("dens_pair", SPEC_PAIR), ("dens_triad", SPEC_TRIAD)):
            ck(f"sage_{key}", np.allclose(density(pts, spec, 1e-5), S[key], atol=1e-7))
        ck("sage_lens", all(S["lens"][str(p)] == [str(x) for x in lens_values(p)] for p in range(1, 97)))
        ck("sage_fricke", S["fricke_identity"] is True)
        ck("sage_pants", S["pants_cos"] is True and S["pants_norm"] is True)
        ck("sage_hol", np.allclose(S["hol_end"], [list(hol_path(l)[-1]) for l in (0.5, 2.0, 6.25)], atol=1e-8))
        sage = "已和 Sage 對照"
    print(f"hedge_forms：{len(ok)} 項 OK（{sage}）")
    return ok


if __name__ == "__main__":
    check()
