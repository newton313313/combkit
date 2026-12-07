"""
galton_watson.py —— Galton–Watson 分支過程（純 Python＋numpy，不 import manim）

來源：manim 外部的筆記與動畫程式（D:\\manim_assets\\branching：branching_note.tex、branching_feynman.tex、make_gifs.py）。
講義裡出現的每一個數字，這裡都算得出來，check() 逐一核對。

記號  後代分布 p = (p_0, p_1, ...)；f(s) = Σ p_k s^k；Z_n 第 n 代人數；m 平均；σ² 變異數；q 滅絕機率；T 總後代數。

有限後代分布（係數可以是 Fraction，結果就是精確的）
    TOY = (1/4, 1/4, 1/2)                    貫穿全篇的玩具例子：m = 5/4、σ² = 11/16、q = 1/2
    mean(p)、var(p)、pgf(p, s)、dpgf(p, s, order)
    poly_compose(a, b)、pgf_iter(p, n)       f_n = f∘…∘f 的係數（Z_n 的整個分布）
    fn0(p, n)                                [q_0, …, q_n]，q_k = P(Z_k = 0) = f_k(0)
                                             （Fraction 的分母每步平方，n 超過 10 左右請先把 p 轉成 float）
    ext_prob(p)                              f(s) = s 在 [0,1] 的最小根（疊代到收斂，float）
    ext_prob_quadratic(p)                    p 只有 p_0, p_1, p_2 時的精確值 min(1, p_0/p_2)
    mean_zn(m, n)、var_zn(m, s2, n)          公式；moments_of(coeffs) 直接從分布算（獨立的第二條路）
    var_wn(m, s2, n)、var_w(m, s2)           W_n = Z_n/m^n 的變異數與極限 σ²/(m(m−1))
Poisson(m) 後代
    pois_f(m, s) = e^{m(s−1)}、pois_q(m)、pois_fn0(m, n)、near_critical(m, f2)（1−q ≈ 2(m−1)/f''(1)）
算得出封閉形式的兩個例子
    geo_f(s) = 1/(2−s)、geo_fn(n, s) = (n−(n−1)s)/((n+1)−ns)      臨界幾何 p_k = 2^{−(k+1)}，σ² = 2，P(Z_n>0) = 1/(n+1)
    sub_f(s) = 2/(3−s)、sub_fn(n, s) = 1 − R/(1−R)，R = 2^{−n}(1−s)/(2−s)   次臨界幾何 p_k = (2/3)(1/3)^k，m = 1/2
    phi(f, s) = 1/(1−f(s)) − 1/(1−s)         Kolmogorov 證明裡的「倒數的增量」
總後代數
    conv_power(p, k)、dwass_pmf(p, k)        P(T=k) = (1/k) P(ξ_1+…+ξ_k = k−1)
    progeny_series(p, K)                     h(s) = s f(h(s)) 疊代出來的係數（獨立的第二條路）
    borel_pmf(m, k)                          e^{−mk}(mk)^{k−1}/k!
    lukasiewicz(xi)                          探索過程的名單長度 S_0=1, S_j = S_{j−1} − 1 + ξ_j
    cycle_shifts(x)、good_shift(x)           循環引理：和為 −1 的整數列恰有一個「好」移位
    tree_from_counts(xi)                     照廣度優先的兒子數列出每一代每個人的父親
模擬（和 make_gifs.py 用同一個亂數種子 2026、同樣的抽樣順序，資料與那七支 GIF 完全相同）
    gif_data(cache=None)                     回傳 dict：tree、mart、crit、ext、borel；給 cache 路徑就存成 npz、下次直接讀

和 SageMath 10.9 對照的數字在 sage_check/galton_watson_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "galton_watson_sage.json"
TOY = (Fr(1, 4), Fr(1, 4), Fr(1, 2))


# ---------------------------------------------------------------- 有限後代分布
def mean(p):
    return sum(k * pk for k, pk in enumerate(p))


def var(p):
    m = mean(p)
    return sum(k * k * pk for k, pk in enumerate(p)) - m * m


def pgf(p, s):
    out = 0
    for pk in reversed(p):
        out = out * s + pk
    return out


def dpgf(p, s, order=1):
    """f 的第 order 階導數在 s 的值。"""
    out = 0
    for k, pk in enumerate(p):
        if k >= order:
            out += pk * math.perm(k, order) * s ** (k - order)
    return out


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def poly_compose(a, b):
    """a(b(s)) 的係數。"""
    out = [0]
    for c in reversed(a):
        out = poly_mul(out, b)
        out[0] += c
    return out


def pgf_iter(p, n):
    """f_n 的係數：第 k 項是 P(Z_n = k)。"""
    out = [0, 1]
    for _ in range(n):
        out = poly_compose(out, list(p))
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def fn0(p, n):
    q = [0 * p[0]]
    for _ in range(n):
        q.append(pgf(p, q[-1]))
    return q


def ext_prob(p, it=100000, tol=1e-15):
    q = 0.0
    pf = [float(x) for x in p]
    for _ in range(it):
        q2 = pgf(pf, q)
        if abs(q2 - q) < tol:
            return q2
        q = q2
    return q


def ext_prob_quadratic(p):
    assert len(p) == 3 and p[2] > 0
    return min(1, p[0] / p[2])                 # p2 s² + (p1−1) s + p0 = (s−1)(p2 s − p0)


def mean_zn(m, n):
    return m ** n


def var_zn(m, s2, n):
    return n * s2 if m == 1 else s2 * m ** (n - 1) * (m ** n - 1) / (m - 1)


def moments_of(coeffs):
    e = sum(k * c for k, c in enumerate(coeffs))
    return e, sum(k * k * c for k, c in enumerate(coeffs)) - e * e


def var_wn(m, s2, n):
    return var_zn(m, s2, n) / m ** (2 * n)


def var_w(m, s2):
    return s2 / (m * (m - 1))


# ---------------------------------------------------------------- Poisson
def pois_f(m, s):
    return math.exp(m * (s - 1))


def pois_q(m, it=4000):
    q = 0.0
    for _ in range(it):
        q = math.exp(m * (q - 1))
    return q


def pois_fn0(m, n):
    q = [0.0]
    for _ in range(n):
        q.append(math.exp(m * (q[-1] - 1)))
    return q


def near_critical(m, f2):
    return 2 * (m - 1) / f2


# ---------------------------------------------------------------- 兩個封閉形式的例子
def geo_f(s):
    return 1 / (2 - s)


def geo_fn(n, s):
    return (n - (n - 1) * s) / ((n + 1) - n * s)


def sub_f(s):
    return 2 / (3 - s)


def sub_fn(n, s):
    r = Fr(1, 2) ** n * (1 - s) / (2 - s)
    return 1 - r / (1 - r)


def phi(f, s):
    return 1 / (1 - f(s)) - 1 / (1 - s)


# ---------------------------------------------------------------- 總後代數
def conv_power(p, k):
    out = [1]
    for _ in range(k):
        out = poly_mul(out, list(p))
    return out


def dwass_pmf(p, k):
    c = conv_power(p, k)
    return c[k - 1] / k if k - 1 < len(c) else 0 * p[0]


def progeny_series(p, K):
    """h(s) = s f(h(s))：回傳 [P(T=0)=0, P(T=1), …, P(T=K)]。"""
    if isinstance(p[0], float):                                              # 浮點數：用 numpy 卷積
        h = np.zeros(K + 1)
        for _ in range(K):
            acc = np.zeros(K + 1)
            for c in reversed(p):
                acc = np.convolve(acc, h)[:K + 1]
                acc[0] += c
            h = np.r_[0.0, acc[:K]]
        return list(h)
    h = [0] * (K + 1)
    for _ in range(K):
        acc = [0] * (K + 1)
        for c in reversed(p):
            acc = poly_mul(acc, h)[:K + 1]
            acc[0] += c
        h = [0] + acc[:K]
    return h


def borel_pmf(m, k):
    return math.exp(-m * k + (k - 1) * math.log(m * k) - math.lgamma(k + 1))


def lukasiewicz(xi):
    s = [1]
    for x in xi:
        s.append(s[-1] - 1 + x)
    return s


def cycle_shifts(x):
    """每個循環移位（從第 r+1 個開始，r = 1..k；r = k 是不動）是不是「好的」：所有真部分和 ≥ 0。"""
    k = len(x)
    out = []
    for r in range(1, k + 1):
        y = list(x[r % k:]) + list(x[:r % k])
        part = np.cumsum(y)[:-1]
        out.append((r, y, bool((part >= 0).all())))
    return out


def good_shift(x):
    """循環引理的證明給的那一個 r：部分和第一次達到最小值的位置。"""
    part = np.cumsum(x)
    return int(np.argmin(part)) + 1


def tree_from_counts(xi):
    """廣度優先的兒子數 → 每一代的父親編號（同 make_gifs 的 par）。xi 要剛好描述一棵完整的樹。"""
    s = lukasiewicz(xi)
    assert s[-1] == 0 and all(v > 0 for v in s[:-1]), "不是一棵完整的樹"
    par, i = [np.array([-1])], 0
    while True:
        n = len(par[-1])
        c = np.array(xi[i:i + n], dtype=int)
        i += n
        nxt = np.repeat(np.arange(n), c)
        if len(nxt) == 0:
            return par
        par.append(nxt)


# ---------------------------------------------------------------- 模擬（照 make_gifs.py 的順序抽樣）
def gif_data(cache=None):
    if cache is not None and Path(cache).exists():
        z = np.load(cache, allow_pickle=True)
        return {k: z[k].item() for k in z.files}
    rng = np.random.default_rng(2026)
    out = {}
    # 1 tree：Poisson(1.6)，活過 7 代
    m, G = 1.6, 7
    while True:
        par = [np.array([-1])]
        for g in range(G):
            c = rng.poisson(m, len(par[-1]))
            par.append(np.repeat(np.arange(len(par[-1])), c))
            if len(par[-1]) == 0:
                break
        if len(par) == G + 1 and 30 <= len(par[G]) <= 110 and sum(map(len, par)) <= 330:
            break
    out["tree"] = dict(m=m, G=G, par=par, Z=[len(p) for p in par])
    # 3 martingale：Poisson(1.5)，45 條路徑，22 代
    m, P, N = 1.5, 45, 22
    Z = np.zeros((P, N + 1), dtype=np.int64)
    Z[:, 0] = 1
    for n in range(N):
        Z[:, n + 1] = rng.poisson(m * Z[:, n])
    out["mart"] = dict(m=m, Z=Z, W=Z / m ** np.arange(N + 1), ext=Z[:, -1] == 0)
    # 4 + 5 critical：Poisson(1)，30 萬次，80 代
    R, N = 300_000, 80
    Z = np.ones(R, dtype=np.int64)
    surv, bins, hists, cnt = [1.0], np.linspace(0, 4, 41), [], []
    for n in range(1, N + 1):
        alive = Z > 0
        Z[alive] = rng.poisson(Z[alive])
        surv.append((Z > 0).mean())
        x = Z[Z > 0] / n
        h, _ = np.histogram(x, bins=bins, density=False)
        hists.append(h / (len(x) * np.diff(bins)))
        cnt.append(len(x))
    out["crit"] = dict(R=R, N=N, surv=np.array(surv), bins=bins, hists=np.array(hists), cnt=np.array(cnt))
    # 6 extinction：每個 m 跑 4000 次
    sim_m, sim_q = np.linspace(0.4, 3.0, 14), []
    for m in sim_m:
        R = 4000
        Z = np.ones(R, dtype=np.int64)
        for _ in range(60):
            a = (Z > 0) & (Z < 2000)
            Z[a] = rng.poisson(m * Z[a])
        sim_q.append((Z == 0).mean())
    out["ext"] = dict(sim_m=sim_m, sim_q=np.array(sim_q))

    # 7 borel：總後代數，各 60000 棵樹
    def total_progeny(m, R, cap):
        Z = np.ones(R, dtype=np.int64)
        T = np.ones(R, dtype=np.int64)
        for _ in range(20000):
            a = (Z > 0) & (T < cap)
            if not a.any():
                break
            Z[a] = rng.poisson(m * Z[a])
            T[a] += Z[a]
        return T

    out["borel"] = dict(T1=total_progeny(0.8, 60000, 10 ** 6), T2=total_progeny(1.0, 60000, 10 ** 6))
    if cache is not None:
        Path(cache).parent.mkdir(parents=True, exist_ok=True)
        arr = {}
        for k, v in out.items():
            o = np.empty((), dtype=object)
            o[()] = v
            arr[k] = o
        np.savez_compressed(cache, **arr)
    return out


# ---------------------------------------------------------------- 自我測試
def check(sim=False):
    p = TOY
    # 玩具例子：m、σ²、f''(1)、硬算 P(Z_2=0)、f_2 的係數、P(Z_3=0)
    assert mean(p) == Fr(5, 4) and var(p) == Fr(11, 16) and dpgf(p, 1, 2) == 1 == var(p) + mean(p) ** 2 - mean(p)
    hard = Fr(1, 4) + Fr(1, 4) * Fr(1, 4) + Fr(1, 2) * Fr(1, 4) ** 2
    assert hard == Fr(11, 32) == fn0(p, 2)[2] == pgf_iter(p, 2)[0]
    assert pgf_iter(p, 2) == [Fr(11, 32), Fr(1, 8), Fr(9, 32), Fr(1, 8), Fr(1, 8)] and sum(pgf_iter(p, 2)) == 1
    assert fn0(p, 3)[3] == Fr(809, 2048) and abs(float(fn0(p, 3)[3]) - 0.395) < 5e-4
    # 平均與變異數：公式 vs 直接從 Z_n 的分布算
    m, s2 = mean(p), var(p)
    for n in range(1, 6):
        assert moments_of(pgf_iter(p, n)) == (mean_zn(m, n), var_zn(m, s2, n))
    assert var_zn(m, s2, 2) == Fr(495, 256) == s2 * m * (1 + m)
    crit = (Fr(1, 4), Fr(1, 2), Fr(1, 4))                                    # 臨界：m = 1、σ² = 1/2
    assert mean(crit) == 1 and all(moments_of(pgf_iter(crit, n)) == (1, n * var(crit)) for n in range(1, 6))
    # 滅絕機率：q = 1/2（最小根），誤差每步約乘 f'(q) = 3/4
    assert ext_prob_quadratic(p) == Fr(1, 2) and abs(ext_prob(p) - 0.5) < 1e-12 and pgf(p, Fr(1, 2)) == Fr(1, 2) and dpgf(p, Fr(1, 2)) == Fr(3, 4)
    q = fn0([float(x) for x in p], 30)
    assert abs((0.5 - q[30]) / (0.5 - q[29]) - 0.75) < 1e-3 and [round(x, 3) for x in q[1:4]] == [0.25, 0.344, 0.395]
    assert ext_prob(crit) > 0.999 and ext_prob((Fr(1, 2), Fr(1, 4), Fr(1, 4))) > 1 - 1e-9
    assert near_critical(m, dpgf(p, 1, 2)) == Fr(1, 2)                       # 二次的 f：近似是精確的
    # Poisson：講義上的 q、剛過臨界的近似、臨界時 n P(Z_n>0)
    assert [round(pois_q(x), 3) for x in (1.5, 1.6, 3.0)] == [0.417, 0.358, 0.060]
    assert round(1 - pois_q(1.1), 3) == 0.176 and round(near_critical(1.1, 1.1 ** 2), 3) == 0.165
    e = pois_fn0(1.0, 80)
    assert [round(n * (1 - e[n]), 2) for n in (10, 20, 40, 80)] == [1.58, 1.75, 1.86, 1.92]
    # 鞅：Var W_n → σ²/(m(m−1))，玩具例子 11/5；第一代就已經是極限的 1 − 1/m
    assert var_w(m, s2) == Fr(11, 5) and var_wn(m, s2, 1) == var_w(m, s2) * (1 - 1 / m)
    assert abs(float(var_wn(m, s2, 60) - var_w(m, s2))) < 1e-5
    # 臨界幾何：f_n 的封閉形式、倒數每步剛好加 1、P(Z_n>0) = 1/(n+1)
    for s in (Fr(0), Fr(1, 3), Fr(7, 10)):
        x = s
        for n in range(1, 9):
            x = geo_f(x)
            assert x == geo_fn(n, s) and 1 / (1 - x) == 1 / (1 - s) + n
        assert phi(geo_f, s) == 1
    assert all(1 - geo_fn(n, Fr(0)) == Fr(1, n + 1) for n in range(1, 20))
    assert geo_fn(2, Fr(1, 2)) == Fr(3, 4)                                   # f_2(s) = (2−s)/(3−2s)
    # 存活條件下是幾何分布：E[s^{Z_n} | Z_n>0] = s/((n+1) − ns)
    for n in (1, 4, 9):
        s = Fr(2, 5)
        assert (geo_fn(n, s) - geo_fn(n, Fr(0))) / (1 - geo_fn(n, Fr(0))) == s / ((n + 1) - n * s)
    # 次臨界幾何：交比每步乘 1/2、P(Z_n>0)/m^n 遞減到 1/2、條件分布 → 2^{−k}
    for s in (Fr(0), Fr(1, 4)):
        x = s
        for n in range(1, 9):
            x = sub_f(x)
            assert x == sub_fn(n, s) and (x - 1) / (x - 2) == Fr(1, 2) ** n * (s - 1) / (s - 2)
    r = [(1 - sub_fn(n, Fr(0))) * 2 ** n for n in range(1, 30)]
    assert all(a > b for a, b in zip(r, r[1:])) and abs(float(r[-1]) - 0.5) < 1e-8
    s = Fr(1, 3)
    assert abs(float(1 - (1 - sub_fn(40, s)) / (1 - sub_fn(40, Fr(0))) - s / (2 - s))) < 1e-10
    # Kolmogorov 的 φ：s → 1 時趨近 σ²/2
    assert abs(phi(lambda t: pgf([0.25, 0.5, 0.25], t), 1 - 1e-5) - 0.25) < 1e-4
    assert abs(phi(lambda t: pois_f(1.0, t), 1 - 1e-5) - 0.5) < 1e-4
    # 總後代數：Dwass 公式 vs h = s f(h) 的級數；小 k 的手算
    sub = (Fr(1, 2), Fr(1, 4), Fr(1, 4))                                      # m = 3/4
    for dist in (p, sub, crit):
        h = progeny_series(dist, 12)
        assert all(h[k] == dwass_pmf(dist, k) for k in range(1, 13))
    p0, p1, p2 = p
    assert dwass_pmf(p, 1) == p0 and dwass_pmf(p, 2) == p0 * p1 and dwass_pmf(p, 3) == p2 * p0 ** 2 + p1 ** 2 * p0
    assert abs(sum(k * float(x) for k, x in enumerate(progeny_series([float(v) for v in sub], 400))) - 4) < 1e-6          # E T = 1/(1−m)
    assert abs(sum(float(x) for x in progeny_series([float(v) for v in p], 400)) - 0.5) < 1e-6                           # m>1：P(T<∞) = q
    # Borel：加總為 1、平均 5、臨界尾巴 k^{-3/2}/√(2π)
    ks = range(1, 4000)
    assert abs(sum(borel_pmf(0.8, k) for k in ks) - 1) < 1e-9 and abs(sum(k * borel_pmf(0.8, k) for k in ks) - 5) < 1e-6
    assert abs(borel_pmf(1.0, 1000) * 1000 ** 1.5 * math.sqrt(2 * math.pi) - 1) < 1e-3
    assert abs(borel_pmf(0.8, 3) - math.exp(-2.4) * 2.4 ** 2 / 6) < 1e-15
    # 探索過程與循環引理：四個人的樹 (2,0,1,0)
    xi = (2, 0, 1, 0)
    assert lukasiewicz(xi) == [1, 2, 1, 1, 0] and [len(g) for g in tree_from_counts(xi)] == [1, 2, 1]
    x = [v - 1 for v in xi]
    sh = cycle_shifts(x)
    assert [g for _, _, g in sh] == [False, False, False, True] and good_shift(x) == 4
    assert [y for _, y, _ in sh] == [[-1, 0, -1, 1], [0, -1, 1, -1], [-1, 1, -1, 0], [1, -1, 0, -1]]
    rng = np.random.default_rng(0)
    for _ in range(300):
        k = int(rng.integers(1, 9))
        while True:
            x = rng.integers(-1, 3, k)
            if x.sum() == -1:
                break
        good = [r for r, _, g in cycle_shifts(list(x)) if g]
        assert good == [good_shift(list(x))]
    # 和 SageMath 對照
    n_sage = 0
    if SAGE_JSON.exists():
        sg = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        assert [str(c) for c in pgf_iter(p, 2)] == sg["toy_f2"] and str(fn0(p, 3)[3]) == sg["toy_f3_0"]
        assert [str(c) for c in pgf_iter(p, 3)] == sg["toy_f3"]
        assert str(var_zn(m, s2, 2)) == sg["toy_var_z2"] and str(var_zn(m, s2, 3)) == sg["toy_var_z3"]
        assert sg["toy_roots"] == ["1/2", "1"]
        for mm, qq in sg["pois_q"].items():
            assert abs(pois_q(float(mm)) - qq) < 1e-12, mm
        for nn, v in sg["pois1_fn0"].items():
            assert abs(pois_fn0(1.0, int(nn))[int(nn)] - v) < 1e-12
        assert sg["geo_fn_ok"] is True and sg["sub_fn_ok"] is True
        assert [str(dwass_pmf(p, k)) for k in range(1, 11)] == sg["toy_progeny"]
        assert [str(dwass_pmf(sub, k)) for k in range(1, 11)] == sg["sub_progeny"]
        for kk, v in sg["borel_08"].items():
            assert abs(borel_pmf(0.8, int(kk)) / v - 1) < 1e-12
        assert sg["borel_series_ok"] is True
        n_sage = len(sg)
    if sim:
        d = gif_data()
        assert d["tree"]["Z"][0] == 1 and len(d["tree"]["Z"]) == 8 and d["mart"]["Z"].shape == (45, 23)
        assert abs(d["crit"]["surv"][80] * 80 - 1.92) < 0.08 and abs(d["borel"]["T1"].mean() - 5) < 0.15
    print(f"galton_watson check: 玩具例子、f_n、平均與變異數、滅絕機率、Poisson、鞅、兩個封閉形式、Dwass、Borel、循環引理"
          f"{'、模擬' if sim else ''}{f'、Sage 對照 {n_sage} 項' if n_sage else '（Sage 未對照）'}  OK")
    return True


if __name__ == "__main__":
    import sys
    check("--sim" in sys.argv)
