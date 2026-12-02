r"""
gillis_bias.py（由 gillis_walk 的 codes\utils\gillis56.py 同步） —— Gillis (1956)〈Centrally biased discrete random walk〉的數學模組

（本檔的相對路徑以 manim\projects\gillis_walk 為基準；在 codes\ 執行 `python -X utf8 utils/gillis56.py` 跑 check()。）

模型（一維，定理 1）：在原點左右各 1/2；在 i≠0 往外一步 ½(1−ε/|i|)、往內一步 ½(1+ε/|i|)。
（原文寫 p_{i,i+1}=½(1−ε/i)：i<0 時 −ε/i>0，所以「往右」＝往內，與上面同義。）ε>0 被拉向中心。
γ_N＝第 2N 步在原點的機率（β_{2N}）；d 維（定理 3）：每步先等機率選一個軸，再照一維規則走。

函式
  gamma_exact(eps, N)        精確分數 DP（式 2.1）
  gamma_dp(eps, N)           浮點 DP（只存 m≥0，用對稱）
  gamma_hyper(eps, N)        式 (1.5) 兩個超幾何級數相除（精確分數）
  gamma_riccati(eps, N)      式 (4.6) 的遞迴（精確或浮點）
  B_integral(eps, z)         式 (2.20) 兩個積分相除
  B_series(eps, z, N)        Σ γ_n z^{2n}（截斷）
  c_const(eps)               本講義推的精確漸近 γ_N ~ c(ε) N^{ε−1/2}，c = 4^ε Γ(1−ε)/(Γ(1+ε)Γ(1/2−ε))（−1/2<ε<1/2）
  gamma_d(eps, d, N)         式 (4.23) 用逐軸二項分割算 d 維 γ^{(d)}_N（浮點，log 權重）
  gamma_d_exact(eps, d, N)   式 (4.23) 照字面多項式和（精確分數，小 N）
  gamma_d_brute(eps, d, N)   d 維格點上直接 DP（精確分數，小 N）
  Kd_const(eps, d)           γ^{(d)}_N ~ 2^{1−d} c^d (N/d)^{−d(1/2−ε)}
  eps_crit(d)                (d−2)/(2d)
  U_sum(eps, d, N)           Σ_{n≤N} γ^{(d)}_n 加上用漸近式補的尾巴；返回機率 1−1/U
  thm2_seq(lam, N)           u_n = (λ/n) Σ_{r<n} u_r，u_0=1（定理 2 的模型序列）
  simulate(eps, d, steps, walkers, seed)   蒙地卡羅：第 2N 步在原點的比例
  動畫用（2026-11-21，英文動畫 B01–B08）：path1d(eps, steps, seed) 一條路徑；dist_abs(eps, steps) |X| 的分布；
  bessel_abs_density(δ, t, r) Bessel 半徑密度；axis_split(2, N) 二維時第 1 軸分到 2n 步的條件機率
  check()                    兩種以上算法互相核對，並讀 codes\sage_check\gillis56_sage.json
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

SAGE_JSON = Path(__file__).resolve().parent / "data" / "gillis_bias_sage.json"


# ---------------------------------------------------------------- 一維
def _p_out(eps, m):
    """從 |m|=m≥1 往外的機率。"""
    return (1 - eps / m) / 2


def gamma_exact(eps, N):
    """γ_0..γ_N，精確分數（eps 給 Fraction）。對稱：只存 m≥0 的機率。"""
    eps = Fr(eps)
    # q[m] = P(位置 = ±m 的總和)，m≥0
    q = {0: Fr(1)}
    out = [Fr(1)]
    for step in range(1, 2 * N + 1):
        new = {}
        for m, p in q.items():
            if m == 0:
                new[1] = new.get(1, 0) + p                 # 去 ±1 合計
            else:
                po = (1 - eps / m) / 2
                new[m + 1] = new.get(m + 1, 0) + p * po
                new[m - 1] = new.get(m - 1, 0) + p * (1 - po)
        q = new
        if step % 2 == 0:
            out.append(q.get(0, Fr(0)))
    return out


def gamma_dp(eps, N):
    """浮點版 γ_0..γ_N（numpy，O(N^2)）。"""
    M = 2 * N + 2
    m = np.arange(M, dtype=float)
    po = np.zeros(M)
    po[1:] = (1 - eps / m[1:]) / 2
    po[0] = 1.0
    pi_ = 1 - po
    q = np.zeros(M)
    q[0] = 1.0
    out = [1.0]
    for step in range(1, 2 * N + 1):
        new = np.zeros(M)
        new[1:] += (q * po)[:-1]
        new[:-1] += (q * pi_)[1:]
        q = new
        if step % 2 == 0:
            out.append(q[0])
    return np.array(out)


def _hyp_coeffs(a, b, c, N):
    """F(a,b;c;u) 的係數 0..N（精確分數）。"""
    out, t = [], Fr(1)
    for k in range(N + 1):
        out.append(t)
        t = t * (a + k) * (b + k) / ((c + k) * (k + 1))
    return out


def _series_div(num, den):
    N = len(num) - 1
    q = []
    for n in range(N + 1):
        s = num[n] - sum(q[k] * den[n - k] for k in range(n))
        q.append(s / den[0])
    return q


def gamma_hyper(eps, N):
    """式 (1.5)：F(ε/2+1, ε/2+1/2; 1; u) / F(ε/2, ε/2+1/2; 1; u) 的 u^n 係數。"""
    e = Fr(eps)
    num = _hyp_coeffs(e / 2 + 1, e / 2 + Fr(1, 2), Fr(1), N)
    den = _hyp_coeffs(e / 2, e / 2 + Fr(1, 2), Fr(1), N)
    return _series_div(num, den)


def gamma_riccati(eps, N, exact=True):
    """式 (4.6)。γ_0=1 時兩邊的 2εγ_N 抵銷：2Nγ_N=(1+2ε)S_{N−1}−ε−εΣ_{i=1}^{N−1}γ_iγ_{N−i}。"""
    if not exact:
        e = float(eps)
        g = np.zeros(N + 1)
        g[0] = 1.0
        S = 1.0
        for n in range(1, N + 1):
            conv = float(np.dot(g[1:n], g[n - 1:0:-1])) if n > 1 else 0.0
            g[n] = ((1 + 2 * e) * S - e - e * conv) / (2 * n)
            S += g[n]
        return g
    e = Fr(eps)
    g = [Fr(1)]
    S = g[0]
    for n in range(1, N + 1):
        conv = sum(g[i] * g[n - i] for i in range(1, n))
        gn = ((1 + 2 * e) * S - e - e * conv) / (2 * n)
        g.append(gn)
        S += gn
    return g


def gamma_riccati_full(eps, N):
    """照印的 (4.6)（γ_N 兩邊都有）解出 γ_N，確認和簡化版相同。"""
    e = Fr(eps)
    g = [Fr(1)]
    for n in range(1, N + 1):
        conv = sum(g[i] * g[n - i] for i in range(1, n))
        S = sum(g)
        # 2nγ = −ε(2γ + conv) + 2εγ + (1+2ε)S − ε
        g.append(((1 + 2 * e) * S - e - e * conv) / (2 * n + 2 * e - 2 * e))
    return g


def B_integral(eps, z):
    """式 (2.20)。"""
    from scipy.integrate import quad
    num = quad(lambda t: (1 - z * math.cos(t)) ** (-1 - eps), 0, 2 * math.pi, limit=200)[0]
    den = quad(lambda t: (1 - z * math.cos(t)) ** (-eps), 0, 2 * math.pi, limit=200)[0]
    return num / den


def B_series(eps, z, N=400):
    g = gamma_riccati(eps, N, exact=False)
    return sum(gn * z ** (2 * n) for n, gn in enumerate(g))


def c_const(eps):
    """γ_N ~ c(ε) N^{ε−1/2}（−1/2<ε<1/2）。由 (1.5) 在 u→1 的奇點（Gauss 公式）推得。"""
    return 4 ** eps * math.gamma(1 - eps) / (math.gamma(1 + eps) * math.gamma(0.5 - eps))


def c2_coef(eps):
    """第二項：γ_N ≈ c N^{ε−1/2} [1 − κ N^{−(1/2−ε)}]，κ = (D1/D0) Γ(ε+1/2)/Γ(2ε)。
    D1/D0 來自分母 F(a,b;1;u) 在 u→1 的 (1−u)^{1/2−ε} 項：Γ(−σ)Γ(1−a)Γ(1−b)/(Γ(σ)Γ(a)Γ(b))，σ=1/2−ε。"""
    import mpmath as mp
    a, b, s = eps / 2, eps / 2 + 0.5, 0.5 - eps
    r = mp.gamma(-s) * mp.gamma(1 - a) * mp.gamma(1 - b) / mp.gamma(s) * mp.rgamma(a) * mp.rgamma(b)
    return float(r * mp.gamma(eps + 0.5) * mp.rgamma(2 * eps))


def gamma_asym(eps, N, terms=2):
    g = c_const(eps) * N ** (eps - 0.5)
    return g * (1 - c2_coef(eps) * N ** (eps - 0.5)) if terms == 2 else g


def c_const_raw(eps):
    """同上，未用倍元公式化簡的形式（第二種寫法）。"""
    G = math.gamma
    C = G(eps + 0.5) / (G(1 + eps / 2) * G(eps / 2 + 0.5)) * G(1 - eps / 2) * G(0.5 - eps / 2) / G(0.5 - eps)
    return C / G(eps + 0.5)


# ---------------------------------------------------------------- d 維
def eps_crit(d):
    return (d - 2) / (2 * d)


def _lbinom(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def gamma_d(eps, d, N, g1=None):
    """γ^{(d)}_0..N。把第 k 軸分出去：2N 步中有 2n 步落在第 k 軸（機率 C(2N,2n)(1/k)^{2n}((k−1)/k)^{2N−2n}）。"""
    from scipy.special import gammaln
    g1 = np.asarray(gamma_riccati(eps, N, exact=False) if g1 is None else g1[:N + 1], dtype=float)
    cur = g1.copy()
    lf = gammaln(np.arange(2 * N + 2) + 1.0)          # log k!
    for k in range(2, d + 1):
        new = np.zeros(N + 1)
        lk, lk1 = math.log(1 / k), math.log((k - 1) / k)
        for M in range(N + 1):
            n = np.arange(M + 1)
            lw = lf[2 * M] - lf[2 * n] - lf[2 * (M - n)] + 2 * n * lk + 2 * (M - n) * lk1
            new[M] = np.sum(np.exp(lw) * g1[n] * cur[M - n])
        cur = new
    return cur


def gamma_d_asym(eps, d, N, terms=2):
    """d 維漸近：各軸約 N/d 對步；terms=2 時每軸乘上一維的第二項修正 (1 − κ (N/d)^{ε−1/2})。"""
    K = Kd_const(eps, d) * N ** (-d * (0.5 - eps))
    if terms == 2:
        K *= (1 - c2_coef(eps) * (N / d) ** (eps - 0.5)) ** d
    return K


def gamma_d_exact(eps, d, N):
    """式 (4.23) 照字面：d^{−2N} Σ (2N)!/Π(2n_i)! Π γ_{n_i}（含 n_i=0）。"""
    g = gamma_exact(eps, N)

    def comps(n, k):
        if k == 1:
            yield (n,)
            return
        for i in range(n + 1):
            for rest in comps(n - i, k - 1):
                yield (i,) + rest

    out = []
    for M in range(N + 1):
        s = Fr(0)
        for c in comps(M, d):
            w = Fr(math.factorial(2 * M))
            p = Fr(1)
            for ni in c:
                w /= math.factorial(2 * ni)
                p *= g[ni]
            s += w * p
        out.append(s / Fr(d) ** (2 * M))
    return out


def gamma_d_brute(eps, d, N):
    """d 維格點上直接 DP（精確分數），用來核對 (4.23)。"""
    eps = Fr(eps)
    st = {(0,) * d: Fr(1)}
    out = [Fr(1)]
    for step in range(1, 2 * N + 1):
        new = {}
        for pos, p in st.items():
            for i in range(d):
                m = pos[i]
                if m == 0:
                    pp = pq = Fr(1, 2 * d)
                else:
                    pp = (1 - eps / m) / (2 * d)
                    pq = (1 + eps / m) / (2 * d)
                for dm, pr in ((1, pp), (-1, pq)):
                    q = list(pos)
                    q[i] += dm
                    q = tuple(q)
                    new[q] = new.get(q, 0) + p * pr
        st = new
        if step % 2 == 0:
            out.append(st.get((0,) * d, Fr(0)))
    return out


def Kd_const(eps, d):
    """γ^{(d)}_N ~ 2^{1−d} c(ε)^d (N/d)^{−d(1/2−ε)}：各軸分到約 N/d 對步，且 d 個步數都要是偶數（機率 2^{1−d}）。"""
    return 2 ** (1 - d) * c_const(eps) ** d * d ** (d * (0.5 - eps))


def U_sum(eps, d, N=4000, g=None):
    """U = Σ γ^{(d)}_n：前 N 項＋尾巴 Σ_{n>N} K n^{−s}（s = d(1/2−ε) > 1，用 Euler–Maclaurin 前兩項）。返回 (U, 返回機率 1−1/U)。"""
    g = gamma_d(eps, d, N) if g is None else g
    s = d * (0.5 - eps)
    K = Kd_const(eps, d)
    # 用最後一段的實際值修正 K（次階修正 ~ 1/N）
    K_eff = g[-1] * N ** s
    tail = K_eff * (N ** (1 - s) / (s - 1) - 0.5 * N ** (-s))
    U = float(np.sum(g)) + tail
    return U, 1 - 1 / U, K, K_eff


def thm2_seq(lam, N):
    u = [1.0]
    S = 1.0
    for n in range(1, N + 1):
        u.append(lam / n * S)
        S += u[-1]
    return np.array(u)


def simulate(eps, d, pairs, walkers=200000, seed=1):
    """蒙地卡羅：回傳第 2n 步（n=1..pairs）在原點的比例。"""
    rng = np.random.default_rng(seed)
    pos = np.zeros((walkers, d), dtype=np.int64)
    hits = []
    for step in range(1, 2 * pairs + 1):
        ax = rng.integers(0, d, walkers)
        m = pos[np.arange(walkers), ax]
        with np.errstate(divide="ignore", invalid="ignore"):
            pout = np.where(m == 0, 0.5, (1 - eps / np.abs(np.where(m == 0, 1, m))) / 2)
        out = rng.random(walkers) < pout
        sgn = np.where(m == 0, np.where(rng.random(walkers) < 0.5, 1, -1), np.sign(m))
        pos[np.arange(walkers), ax] += np.where(out, sgn, -sgn)
        if step % 2 == 0:
            hits.append(np.mean(np.all(pos == 0, axis=1)))
    return np.array(hits)


# ---------------------------------------------------------------- 動畫用（2026-11-21）
def path1d(eps, steps, seed=1):
    """一條一維 Gillis 路徑（位置 list，長 steps+1，從 0 出發），固定 seed。"""
    rng = np.random.default_rng(seed)
    x, out = 0, [0]
    for _ in range(steps):
        if x == 0:
            x += 1 if rng.random() < 0.5 else -1
        else:
            outward = rng.random() < (1 - eps / abs(x)) / 2
            x += int(np.sign(x)) * (1 if outward else -1)
        out.append(x)
    return out


def dist_abs(eps, steps):
    """第 steps 步 |X| 的分布 q[0..steps]（eps 給 Fraction 則精確，否則浮點 numpy）。"""
    if isinstance(eps, Fr):
        q = {0: Fr(1)}
        for _ in range(steps):
            new = {}
            for m, p in q.items():
                if m == 0:
                    new[1] = new.get(1, 0) + p
                else:
                    po = (1 - eps / m) / 2
                    new[m + 1] = new.get(m + 1, 0) + p * po
                    new[m - 1] = new.get(m - 1, 0) + p * (1 - po)
            q = new
        return [q.get(m, Fr(0)) for m in range(steps + 1)]
    e = float(eps)
    M = steps + 2
    m = np.arange(M, dtype=float)
    po = np.ones(M)
    po[1:] = (1 - e / m[1:]) / 2
    q = np.zeros(M)
    q[0] = 1.0
    for _ in range(steps):
        new = np.zeros(M)
        new[1:] += (q * po)[:-1]
        new[:-1] += (q * (1 - po))[1:]
        q = new
    return q[:steps + 1]


def bessel_abs_density(delta, t, r):
    """δ 維布朗運動半徑在時間 t 的密度 f(r) = 2 r^{δ−1} e^{−r²/2t} / ((2t)^{δ/2} Γ(δ/2))。"""
    return 2 * r ** (delta - 1) * math.exp(-r * r / (2 * t)) / ((2 * t) ** (delta / 2) * math.gamma(delta / 2))


def axis_split(d, N):
    """d=2：2N 步中第 1 軸分到 2n 步（且第 2 軸也是偶數）的條件機率 w[n] = C(2N,2n)/2^{2N−1}。d 只支援 2。"""
    assert d == 2
    return [math.comb(2 * N, 2 * n) / 2 ** (2 * N - 1) for n in range(N + 1)]


# ---------------------------------------------------------------- 自我測試
def check(verbose=True):
    n_ok = [0]

    def ok(cond, msg):
        assert cond, msg
        n_ok[0] += 1

    EPS = [Fr(1, 3), Fr(-1, 4), Fr(1, 5), Fr(0), Fr(-2, 5), Fr(9, 20)]
    for e in EPS:
        a = gamma_exact(e, 12)
        ok(a == gamma_hyper(e, 12), f"(1.5) ≠ DP at ε={e}")
        ok(a == gamma_riccati(e, 12), f"(4.6) ≠ DP at ε={e}")
        ok(a == gamma_riccati_full(e, 12), f"照印 (4.6) ≠ DP at ε={e}")
        ok(a[1] == (1 + e) / 2, "γ_1 = (1+ε)/2")
        f = gamma_dp(float(e), 12)
        ok(np.allclose(f, [float(x) for x in a], rtol=1e-12), "浮點 DP")
    # ε=0：γ_N = C(2N,N)/4^N
    ok(all(gamma_exact(0, 10)[n] == Fr(math.comb(2 * n, n), 4 ** n) for n in range(11)), "ε=0 簡單走路")
    # 奇數步為 0：exact DP 只取偶數步，另驗證奇數步原點機率 0（由二部圖性）——略。
    # (2.20) 積分比 = 級數
    for e in (0.3, -0.2, 0.0, 0.45):
        for z in (0.3, 0.6, 0.85):
            ok(abs(B_integral(e, z) - B_series(e, z, 600)) < 1e-9, f"(2.20) ε={e} z={z}")
    # (4.1)：B = 1 + (z/ε) d/dz log F(ε/2, ε/2+1/2; 1; z^2)，用 mpmath 數值微分
    import mpmath as mp
    for e in (0.3, -0.2, 0.45):
        for z in (0.4, 0.7):
            F = lambda t: mp.log(mp.hyp2f1(e / 2, e / 2 + 0.5, 1, t * t))
            ok(abs(1 + z / e * mp.diff(F, z) - B_series(e, z, 600)) < 1e-9, "(4.1)")
            # (4.2) 正確形式 F(a+1,b)−F(a,b) = (b u / c) F(a+1,b+1;c+1) = (u/a) F'(a,b)
            a_, b_, u = e / 2, e / 2 + 0.5, z * z
            lhs = mp.hyp2f1(a_ + 1, b_, 1, u) - mp.hyp2f1(a_, b_, 1, u)
            ok(abs(lhs - b_ * u * mp.hyp2f1(a_ + 1, b_ + 1, 2, u)) < 1e-12, "(4.2) 正確形式一")
            ok(abs(lhs - u / a_ * mp.diff(lambda t: mp.hyp2f1(a_, b_, 1, t), u)) < 1e-10, "(4.2) 正確形式二")
            ok(abs(lhs - a_ * mp.hyp2f1(a_ + 1, b_ + 1, 2, u)) > 1e-3, "(4.2) 照印的第一式不成立")
            ok(abs(lhs - u / b_ * mp.diff(lambda t: mp.hyp2f1(a_, b_, 1, t), u)) > 1e-3, "(4.2) 照印的第二式不成立")
    # Riccati (4.3) 在 z=0.5 數值成立
    for e in (0.3, -0.2):
        z, h = 0.5, 1e-5
        dB = (B_series(e, z + h, 800) - B_series(e, z - h, 800)) / (2 * h)
        B = B_series(e, z, 800)
        rhs = -e / z * B * B + (2 * e / z + (1 + 2 * e) * z / (1 - z * z)) * B - e / z - e * z / (1 - z * z)
        ok(abs(dB - rhs) < 1e-7, "(4.3)")
    # 漸近：c 的兩種寫法、γ_N N^{1/2−ε} → c
    for e in (0.3, -0.2, 0.0, 0.1, -0.4, 0.45):
        ok(abs(c_const(e) - c_const_raw(e)) < 1e-12, "c 兩種寫法")
        g = gamma_riccati(e, 20000, exact=False)
        r1 = g[1000] / gamma_asym(e, 1000, 1)
        r = g[20000] / gamma_asym(e, 20000, 1)
        ok(abs(r - 1) < abs(r1 - 1), f"一階漸近比往 1 靠近 ε={e}")
        if e < 0.4:     # ε 接近 1/2 時修正項 ~N^{−(1/2−ε)}，收斂極慢
            ok(abs(g[20000] / gamma_asym(e, 20000, 2) - 1) < 3e-3, f"兩項漸近 ε={e}")
            # Lemma 3：N γ_N / S_{N−1} → ε+1/2
            #（S_N 有常數項，ε 接近 −1/2 時收斂慢：只要求誤差隨 N 變小，並且 ε≥−0.2 時 < 0.02）
            l3 = [N * g[N] / float(np.sum(g[:N])) - (e + 0.5) for N in (1000, 20000)]
            ok(abs(l3[1]) <= abs(l3[0]) + 1e-12, f"Lemma 3 收斂 ε={e} {l3}")
            if e >= -0.2:
                ok(abs(l3[1]) < 2e-2, f"Lemma 3 ε={e} {l3}")
    # Riccati 浮點 = DP 浮點（N=300）
    ok(np.allclose(gamma_riccati(0.3, 300, exact=False), gamma_dp(0.3, 300), rtol=1e-9), "Riccati 浮點")
    # d 維：(4.23) 照字面 = 格點 DP = 二項分割
    for e, d in ((Fr(1, 3), 2), (Fr(-1, 4), 2), (Fr(1, 5), 3)):
        lit = gamma_d_exact(e, d, 4)
        ok(lit == gamma_d_brute(e, d, 4), f"(4.23) ≠ 格點 DP d={d} ε={e}")
        fast = gamma_d(float(e), d, 4, g1=[float(x) for x in gamma_exact(e, 4)])
        ok(np.allclose(fast, [float(x) for x in lit], rtol=1e-12), "二項分割")
    # d=3, ε=0 是簡單走路：Pólya 返回機率 0.3405373296
    U, R, K, Ke = U_sum(0.0, 3, 3000)
    ok(abs(R - 0.3405373296) < 2e-5, f"Pólya d=3 R={R}")
    # d 維漸近常數
    for e, d in ((0.0, 2), (0.0, 3), (0.2, 3), (1 / 6, 3), (0.25, 4)):
        g = gamma_d(e, d, 3000)
        r = g[3000] / gamma_d_asym(e, d, 3000, 2)
        ok(abs(r - 1) < 5e-3, f"K_d 兩項 ε={e} d={d} 比={r}")
        r1, r0 = g[3000] / gamma_d_asym(e, d, 3000, 1), g[300] / gamma_d_asym(e, d, 300, 1)
        ok(abs(r1 - 1) <= abs(r0 - 1) + 1e-9, f"K_d 一階比往 1 靠近 ε={e} d={d}")
    # 定理 2 的模型序列：u_n ~ n^{λ−1}/Γ(λ)
    for lam in (0.5, 1.3, 2.0):
        u = thm2_seq(lam, 200000)
        ok(abs(u[-1] * 200000 ** (1 - lam) * math.gamma(lam) - 1) < 1e-3, "定理 2 序列")
    # 模擬（小）
    sim = simulate(0.3, 1, 10, walkers=200000, seed=3)
    ex = gamma_dp(0.3, 10)[1:]
    ok(np.all(np.abs(sim - ex) < 5 * np.sqrt(ex * (1 - ex) / 200000) + 1e-4), "模擬 d=1")
    # Sage
    if SAGE_JSON.exists():
        J = json.loads(SAGE_JSON.read_text(encoding="utf8"))
        for k, v in J.items():
            if isinstance(v, bool):
                ok(v, f"Sage {k}")
        for key, (num, den) in J.get("gamma_frac", {}).items():
            e_s, n_s = key.split("|")
            e = Fr(e_s)
            ok(gamma_exact(e, int(n_s))[int(n_s)] == Fr(int(num), int(den)), f"Sage γ {key}")
        ok(abs(R - float(J["polya3_R"])) < 2e-5, "Sage Watson 積分 Pólya d=3")
        for key, val in J.get("c_const", {}).items():
            ok(abs(c_const(float(Fr(key))) - float(val)) < 1e-12, f"Sage c({key})")
    elif verbose:
        print("（找不到 Sage json，跳過 Sage 對照）")
    # 動畫用（2026-11-21）：path1d、dist_abs、bessel_abs_density、axis_split
    for e in (Fr(1, 3), Fr(0), Fr(-1, 2)):
        q = dist_abs(e, 8)
        ok(sum(q) == 1 and q[0] == gamma_exact(e, 4)[4], f"dist_abs ε={e}")
        ok(all(q[m] == 0 for m in range(1, 9, 2)), "dist_abs 奇偶")
    p = path1d(0.3, 500, seed=3)
    ok(len(p) == 501 and p[0] == 0 and all(abs(p[k + 1] - p[k]) == 1 for k in range(500)), "path1d 每步 ±1")
    from scipy.integrate import quad
    for dl in (1 / 3, 1.0, 1.8):
        ok(abs(quad(lambda r: bessel_abs_density(dl, 50.0, r), 0, 200)[0] - 1) < 1e-8, f"Bessel 密度積分 δ={dl}")
    # ε=0、δ=1：|半高斯|；格子上 P(|X|=m)≈2·f(m)（奇偶）
    qf = dist_abs(0.0, 400)
    ok(abs(qf[20] / (2 * bessel_abs_density(1.0, 400, 20)) - 1) < 0.01, "ε=0 格子＝半高斯")
    w = axis_split(2, 10)
    ok(abs(sum(w) - 1) < 1e-12, "axis_split 和為 1")
    ok(abs(w[5] - math.comb(20, 10) / 2 ** 19) < 1e-12, "axis_split d=2：C(2N,2n)/2^{2N-1}")
    if verbose:
        print(f"gillis56 check：{n_ok[0]} 項通過")
    return n_ok[0]


if __name__ == "__main__":
    check()
