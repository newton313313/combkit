"""
chaos_forms.py —— 混沌與碎形的平面藝術（chaosart）用的點集、格點與數字（numpy；計算都交給 ds_maps、ds_chaos）。

    hist2d(P, box, W, H)            點集 (n, 2) → 計數格 (H, W)；第 0 列是 box 的 y 上界
    bif_density(kind, (p0, p1), (x0, x1), W, H, per, skip, keep)   分岔圖的密度：每欄 per 個參數、各留 keep 點
    lyap_columns(kind, (p0, p1), W)  每一欄參數的 Lyapunov 指數（切線法）
    julia_c(q, r)                    心臟線內 μ = r·e^{2πi/q} 對應的 c = μ/2 − μ²/4
    bulb_centre(q, p)                心臟線上 p/q 泡泡的中心（週期 q 的超吸引參數；06 的 12 個兔子）
    julia_phase(c, q, Z)             內部的點最後落在週期 q 的第幾相（上色用）
    koch_island(k)、levy(k)          Koch 雪花（閉折線）、Lévy C 曲線（complex）
    attractor(name, n)               Lorenz、Rössler、Chua 的 n 個取樣點（投影前的 (n, 3)）
    henon_hist、henon_multi、ifs_hist   Hénon 映射、IFS 分批走上億點後的計數格（henon_multi 一條軌道數好幾個框）；henon_fix 是不動點
    numbers()                        畫面上所有的數字（快取）；check() 逐一核對，含 SageMath 的對照值

SageMath 對照：manim\\projects\\art\\chaosart\\codes\\sage_check\\chaos_forms_sage.py → data/chaos_forms_sage.json。
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from combkit import ds_chaos as C
from combkit import ds_maps as M

SAGE_JSON = Path(__file__).resolve().parent / "data" / "chaos_forms_sage.json"

LOGI = ((2.8, 4.0), (0.0, 1.0))                     # 01、02：logistic 的參數與 x 範圍
WINDOW = ((3.82, 3.86), (0.0, 1.0))                 # 03：週期 3 窗
JULIA_R = 0.98                                      # 06：μ 的半徑（心臟線內一點點，Julia 集連通、有 q 條旋臂）
CASCADE = "c"                                       # 11：圖 17.17(c) 的四個權重
SFR = dict(A=10.0, B=0.15)
ATTR = {"lorenz": (C.lorenz, dict(r=28.0), (1.0, 1.0, 1.0), (0, 2)),
        "rossler": (C.rossler, dict(c=5.7), (1.0, 1.0, 1.0), (0, 1)),
        "chua": (C.chua, {}, C.CHUA_FIG["z0"], (0, 2))}


def hist2d(P, box, W, H, weights=None):
    P = np.asarray(P, float)
    (x0, x1), (y0, y1) = box
    i = ((P[:, 0] - x0) / (x1 - x0) * W).astype(np.int64)
    j = ((y1 - P[:, 1]) / (y1 - y0) * H).astype(np.int64)
    ok = (i >= 0) & (i < W) & (j >= 0) & (j < H)
    w = None if weights is None else np.asarray(weights, float)[ok]
    return np.bincount(j[ok] * W + i[ok], w, W * H).reshape(H, W)


def bif_density(kind, prange, xrange, W, H, per=4, skip=2000, keep=600, x0=0.2):
    ps = np.linspace(prange[0], prange[1], W * per, endpoint=False) + (prange[1] - prange[0]) / (2 * W * per)
    P, X = M.bif_points(kind, ps, x0=x0, skip=skip, keep=keep)
    return hist2d(np.c_[P, X], (prange, xrange), W, H)


def lyap_columns(kind, prange, W, n=6000, skip=1000):
    ps = prange[0] + (np.arange(W) + 0.5) * (prange[1] - prange[0]) / W
    return np.asarray(M.lyap_curve(ps, x0=0.2, n=n, skip=skip, kind=kind), float)


def julia_c(q, r=JULIA_R):
    return complex(M.c_of_mu(r * np.exp(2j * np.pi / q)))


def bulb_centre(q, p=1, steps=60):
    """心臟線上 p/q 泡泡的中心（f_c^q(0) = 0 的根）：從附著點沿外法線走 sin(πp/q)/q² 當初值，再用 Newton（dz/dc 跟著迭代）。"""
    th = 2 * np.pi * p / q
    cb = M.c_of_mu(np.exp(1j * th))
    dc = 0.5j * np.exp(1j * th) - 0.5j * np.exp(2j * th)              # 附著點沿心臟線的切向
    c = complex(cb - 1j * dc / abs(dc) * np.sin(np.pi * p / q) / q ** 2)
    for _ in range(steps):
        z, dz = 0j, 0j
        for _ in range(q):
            z, dz = z * z + c, 2 * z * dz + 1
        step = z / dz
        c -= step
        if abs(step) < 1e-15:
            break
    return c


def julia_phase(c, q, Z, n=None):
    """Z（複數陣列，Julia 集內部的點）迭代 n 步（q 的倍數）後最靠近超吸引週期 0 → c → … 的第幾個點 → 0..q−1。
    內部依這個「相位」上色，q 隻耳朵（直接吸引盆）各是一種顏色。"""
    n = n or q * (400 // q + 1)
    assert n % q == 0
    z = np.asarray(Z, complex).copy()
    for _ in range(n):
        z = z * z + c
    w = [0j]
    for _ in range(q - 1):
        w.append(w[-1] ** 2 + c)
    return np.argmin(np.abs(z[..., None] - np.array(w)), axis=-1)


def koch_island(k):
    return M.island(k, "koch", 3)


def levy(k):
    return M.motif_curve(k, "levy")


def attractor(name, n=2_000_000, t_end=None):
    make, kw, z0, _ = ATTR[name]
    m = make(**kw)
    t_end = t_end or n * m.h * 2
    return C.trajectory(m, z0, t_end, n, skip=100.0)[1]


def plane(name):
    return ATTR[name][3]


def henon_fix(a=1.2, b=0.4):
    """例 17.3 的映射 x' = a + by − x²、y' = x 的不動點 x = y > 0。"""
    return (b - 1 + math.sqrt((1 - b) ** 2 + 4 * a)) / 2


def henon_hist(box, W, H, n, chunk=20_000_000):
    """例 17.3 的 Hénon 映射走 n 步（分批接著走，放大圖要上億點）→ box 裡的計數格。"""
    return henon_multi([(box, W, H)], n, chunk)[0]


def henon_multi(frames, n, chunk=20_000_000):
    """同一條軌道同時數好幾個框：frames = [(box, W, H), …] → [計數格, …]。"""
    out = [np.zeros((H, W)) for _, W, H in frames]
    x, y = 0.1, 0.1
    for k in range(0, n, chunk):
        P = M.henon17(min(chunk, n - k), 100 if k == 0 else 0, x, y)
        for o, (box, W, H) in zip(out, frames):
            o += hist2d(P, box, W, H)
        x, y = P[-1]
    return out


def ifs_hist(maps, probs, box, W, H, n, chunk=20_000_000, seed=17):
    """IFS 的混沌遊戲分批走 n 點（每批換種子、接著上一批的終點）→ 計數格。"""
    out = np.zeros((H, W))
    z = (0.0, 0.0)
    for i, k in enumerate(range(0, n, chunk)):
        P = M.ifs_points(maps, probs, min(chunk, n - k), seed + i, z, 20 if k == 0 else 0)
        out += hist2d(P, box, W, H)
        z = tuple(P[-1])
    return out


def sier_maps():
    return M.sier_maps()


@lru_cache(maxsize=None)
def numbers():
    sk = M.feig_sk(10)
    r = M.ratios(sk)
    mu3, _ = M.period3(1)
    pts, h1, h2 = M.sfr_attractor(n=400_000, **SFR)
    LY = C.lyapunov(C.lorenz(28.0))
    ly = LY["exps"]
    p4 = M.FIG1717[CASCADE]
    ends = M.spec_ends(tuple((v, 1) for v in p4), 0.5)
    D = M.card17("dim")["D"]
    return dict(
        delta=M.feig_limit(r), mu_inf=M.feig_limit([float(v) for v in sk]),          # 超穩定參數序列的 Aitken 外插
        lyap4=M.lyap1("logistic", 4.0, x0=0.2, n=2_000_000),
        mu3=float(mu3),
        julia=[julia_c(q) for q in range(2, 14)],
        bulbs=[bulb_centre(q) for q in range(2, 14)],
        roots=[complex(z) for z in M.newton_roots()],
        D_koch=D["koch"], D_sier=D["sier"], D_levy=D["levy"],
        fern_p=M.FERN_P,
        p4=p4, amin=ends["amin"], amax=ends["amax"],
        sfr_ky=M.ky_dim(h1, h2), lorenz_l1=float(ly[0]), lorenz_sum=float(sum(ly)),
        lorenz_eq=float(math.sqrt(8 / 3 * 27)),
        henon_fix=henon_fix(),
    )


def check():
    N = numbers()
    S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
    assert f"{N['delta']:.4f}" == "4.6692" and abs(N["delta"] - 4.669201609) < 2e-5          # Feigenbaum（Sage 沒有）
    assert S["lyap4_is_ln2"] and abs(N["lyap4"] - math.log(2)) < 1e-3 and f"{N['lyap4']:.3f}" == "0.693"   # Sage：不變密度的積分 = ln 2
    assert S["mu3_is_1p2sqrt2"] and abs(N["mu3"] - S["mu3"]) < 1e-12 and f"{N['mu3']:.4f}" == "3.8284"     # Sage：消去法，1 + 2√2
    for q, c in zip(range(2, 14), N["julia"]):
        assert abs(c - complex(*S["julia"][str(q)])) < 1e-12
    for q, c in zip(range(2, 14), N["bulbs"]):
        assert M.attract_period(c)[0] == q                                              # 第二法：從 0 迭代真的落在週期 q
        if str(q) in S["bulbs"]:
            assert abs(c - complex(*S["bulbs"][str(q)])) < 1e-9                           # Sage：f_c^q(0) 的根裡離它最近的
    for z in S["roots"]:
        assert min(abs(complex(*z) - w) for w in N["roots"]) < 1e-12
    for k in ("koch", "sier", "levy"):
        assert abs(N[f"D_{k}"] - S["D"][k]) < 1e-12
    assert abs(N["amin"] - S["amin"]) < 1e-12 and abs(N["amax"] - S["amax"]) < 1e-12
    assert abs(N["lorenz_eq"] - S["lorenz_eq"]) < 1e-12
    assert abs(N["henon_fix"] - S["henon_fix"]) < 1e-12 and f"{N['henon_fix']:.3f}" == "0.836"
    assert abs(N["lorenz_sum"] + (10 + 1 + 8 / 3)) < 1e-3                                 # 指數和 = 散度 −(σ + 1 + b)
    assert abs(N["mu_inf"] - 3.5699456718) < 1e-6 and f"{N['mu_inf']:.4f}" == "3.5699"      # 文獻值（Sage 沒有）
    assert f"{N['lorenz_l1']:.2f}" == "0.91" and f"{N['sfr_ky']:.2f}" == "1.42"               # 數值（Sage 沒有）
    # 點集本身
    c3 = N["bulbs"][1]
    ph = julia_phase(c3, 3, np.array([0j, c3, c3 * c3 + c3]))
    assert ph.tolist() == [0, 1, 2]                                                     # 週期上的點就是自己那一相
    assert abs(M.shoelace(koch_island(4)) - math.sqrt(3) / 4 * float(M.snow_area(4))) < 1e-12
    Z = levy(10)
    assert abs(Z[-1] - 1) < 1e-12 and len(Z) == 2 ** 10 + 1
    H = hist2d(np.array([[0.1, 0.9], [0.9, 0.1], [2.0, 0.5]]), ((0, 1), (0, 1)), 2, 2)
    assert H.tolist() == [[1, 0], [0, 1]]
    B = bif_density("logistic", (2.5, 2.8), (0, 1), 4, 50, per=1, skip=3000, keep=40)
    assert (B > 0).sum(axis=0).max() == 1                    # μ < 3：只有一個不動點
    return N


if __name__ == "__main__":
    print(check())
