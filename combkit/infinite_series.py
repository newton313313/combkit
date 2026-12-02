"""
infinite_series.py（由 apostol_ma 的 codes\\utils\\ma_series.py 同步）—— Apostol《Mathematical Analysis》第 8 章 Infinite Series and Infinite Products 的數學（場景記作 SE：from combkit import infinite_series as SE）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath；
check() 的第二法用 sympy、另一種求和方式或封閉式；每個數字兩種獨立算法；最後讀 sage_check\\ma_series_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    partial(terms)：部分和串列；H(n)：調和數（Fraction）；cesaro(sums)：算術平均 σ_n
    GAMMA（Euler 常數）、ZETA2 = π²/6、ZETA_HALF = ζ(1/2)、LOG2

一、數列、上極限與下極限（§8.1–8.4、習題 8.1、8.7、8.13、8.14，A801）
    R801：a_n = (−1)^n(1 + 1/n)：n = 1..12；尾端的 sup u_n、inf v_n（習題 8.1）；lim sup = 1、lim inf = −1
          n² sin²(nπ/2)：lim inf 0、lim sup ∞；習題 8.7(f) n/3 − [n/3]：2/3、0；習題 8.7(a) cos n 的紀錄高點（n ≤ 1000）
          習題 8.13：a_1 = 3、a_{n+1} = 3(1 + a_n)/(3 + a_n) 遞減到 √3（精確分數）；習題 8.14：費氏比 → φ，b_{n+2}b_n − b_{n+1}² = (−1)^{n+1}
二、級數與部分和、括號（§8.5–8.6、習題 8.17，A802）
    R802：伸縮 Σ1/(n(n+1))：s_n = n/(n+1)；調和級數的段和 Σ_{2^m<k≤2^{m+1}} 1/k ≥ 1/2，H_{2^m} ≥ 1 + m/2
          Grandi 1 − 1 + 1 − …：(1 − 1) + (1 − 1) + … = 0、1 + (−1 + 1) + … = 1；習題 8.17：Σ(n − 1)/n! = 1（s_n = 1 − 1/n!）
三、交錯級數、絕對與條件收斂（§8.7–8.9、習題 8.18(b)、8.19，A803）
    R803：交錯調和 s_1..s_10（精確）、log 2、誤差 0 < (−1)^n(s − s_n) < 1/(n + 1)；兩兩一組 b_n = 1/((2n − 1)2n)
          s_{2n} = x_n = Σ_{k=n+1}^{2n} 1/k；正部 Σp_n、負部 Σq_n（N = 10, 100, 1000）都發散；習題 8.19 的實部 −η(1/2)、虛部 π²/6
四、正項級數：比較、幾何、積分判別法、O 記號（§8.10–8.13、習題 8.8、8.16、8.20(b)，A804）
    R804：幾何 x = 1/2, −1/2；比較 1/n² < 1/(n(n − 1)) ⇒ ζ(2) < 2；極限比較 1/(2n − 1)² 與 1/n²（比 → 1/4）
          積分判別 f = 1/x：d_n = H_n − log n（n = 1, 2, 3, 5, 10, 100, 1000）↘ γ；(i)、(iv) 的不等式
          C(2) = ζ(2) − 1、C(1/2) = ζ(1/2) + 2、習題 8.8 的極限 p = −ζ(1/2) ∈ (1, 2)；Σ1/(k log k) − log log n → B
          習題 8.16（Kempner）：不含 0 的數 k 位數一段 ≤ 9(9/10)^{k−1}，總和 < 90；實際段和 k = 1, 2, 3
五、比值與根值判別法（§8.14、習題 8.4、8.5、8.15(a)，A805）
    R805：n!/n^n 的比 (n/(n + 1))^n → 1/e；習題 8.5：n/(n!)^{1/n} → e；1/n、1/n² 的比 → 1（無法判斷）
          比值失效、根值有效（非書上）a_n = 2^{(−1)^n − n}：r = 1/8、R = 2、根 → 1/2、和 = 1；習題 8.15(a) n³e^{−n}
六、分部求和、Dirichlet 與 Abel 判別法、單位圓上的幾何級數（§8.15–8.16、習題 8.26，A806）
    R806：(9) 的恆等式（a_k = (−1)^{k+1}、b_k = 1/k，n = 1..8 精確）；x = 1：Σ_{k≤n} e^{ik} 落在圓心 e^{i}/(1 − e^{i})、半徑 1/(2 sin ½) 的圓上，
          |S_n| ≤ 1/sin ½；Σ sin n/n = (π − 1)/2、Σ cos n/n = −log(2 sin ½)（非書上，第 11 章預告）；(10)、(12)、(13)、(15)、(16) 的數值核對
七、重排與子級數（§8.17–8.19、習題 8.18(c)，A807）
    R807：絕對收斂 Σ(−1)^{n+1}/n² = π²/12（重排不變）；奇數項 π²/8、偶數項 π²/24（定理 8.36）
          習題 8.18(c)：p 正 q 負 → log 2 + ½ log(p/q)（(1,1)、(2,1)、(1,2)、(4,1)）；Riemann 定理：貪婪重排追 1.5（每輪 (3,1)、(5,1)…）、在 0 與 1 之間擺盪（輪長 (2,8)、(14,56)、(104,216) 越來越長）
八、二重數列與二重級數（§8.20–8.23、習題 8.28、8.29(c)、8.31，A808）
    R808：pq/(p² + q²)：累次極限 0、對角 1/2、p = 2q 時 2/5；累次和的反例 −1 與 1；2^{−m}3^{−n}：正方形、對角線、列、行四種排法都 → 1/2
          習題 8.29(c) Σe^{−(m²+n²)} = (Σe^{−n²})²；習題 8.31 的 L 形殼 2n − 1 個點；習題 8.28 的答案表
九、級數相乘與 Cesàro 可和（§8.24–8.25、習題 8.32、8.33、8.35、8.36，A809）
    R809：(Σx^n)² = Σ(n + 1)x^n（x = 1/2 → 4）；e·e = e²；Mertens：Σ2^{−n} × Σ(−1)^n/(n + 1) = 2 log 2；
          習題 8.32(a) |c_n| ≥ 2(n + 1)/(n + 2)；8.32(b) 的 c_n = (−1)^n 2H_{n+1}/(n + 2)、和 (log 2)²；Dirichlet 乘積 ζ(2)² = Σd(n)/n² = π⁴/36
          Cesàro：Grandi σ_n → 1/2；z = i 時 (1 + i)/2；Σ(−1)^{n+1}n：lim sup σ = 1/2、lim inf σ = 0；習題 8.36(a) → 0；交錯調和的 σ_n → log 2
十、無窮乘積與 Euler 乘積（§8.26–8.27、習題 8.39、8.42、8.43(a)、8.46，A810）
    R810：Π(1 + 1/n)：p_n = n + 1；Π(1 − 1/n)：p_n = 1/n → 0；習題 8.39(a) 1/3、(b) 1/2、(c) 2/3、(d) z = 1/2 → 2（部分積精確）
          定理 8.52：s_n < p_n < e^{s_n}（a_n = 1/n）；習題 8.42 Π cos(x/2^n) = sin x / x（x = π/2 → 2/π）；習題 8.43(a) Π_{n≥2} 的部分積 → 0（a_1 = −1 使第一個因子為 0）
          Euler 乘積 s = 2：P_m（質數 2..13，精確分數）→ π²/6，ζ(2) − P_m ≤ Σ_{n>p_m} 1/n²；習題 8.46 的上下界（m = 1..5）

主線：「收斂嗎」記分板 SE_ROWS／SE_COLS／SE_BOARD／SE_STAGES（8 個級數 × 項 → 0、部分和有界、收斂、絕對收斂）
card_values(code) 回傳該幕要用的數字；check() 用第二法逐項核對，再和 Sage 的 json 比對。
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath

mpmath.mp.dps = 30
SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
GAMMA = float(mpmath.euler)
LOG2 = math.log(2)
ZETA2 = PI ** 2 / 6
ZETA_HALF = float(mpmath.zeta(0.5))
PHI = (1 + math.sqrt(5)) / 2


# =============================================================================
# 共用工具
# =============================================================================
def partial(terms):
    out, s = [], 0
    for a in terms:
        s = s + a
        out.append(s)
    return out


def H(n):
    return sum((Fr(1, k) for k in range(1, n + 1)), Fr(0))


def Hf(n):
    """調和數（浮點，大的 n 用 mpmath.harmonic）。"""
    return float(mpmath.harmonic(n))


def cesaro(sums):
    out, t = [], 0
    for k, s in enumerate(sums, 1):
        t = t + s
        out.append(t / k)
    return out


def floor_(x):
    return math.floor(x)


# =============================================================================
# 一、數列、上極限與下極限（A801）
# =============================================================================
R801_N = 12


def ex1(n):
    return (-1) ** n * (1 + Fr(1, n))


def tail_sup(f, n, horizon=400):
    return max(f(k) for k in range(n, n + horizon))


def tail_inf(f, n, horizon=400):
    return min(f(k) for k in range(n, n + horizon))


def ex4(n):
    """n² sin²(nπ/2)：奇數 n² 、偶數 0（精確）。"""
    return n * n if n % 2 else 0


def ex87f(n):
    return Fr(n, 3) - (n // 3)


def ex813(n_terms):
    a, out = Fr(3), [Fr(3)]
    for _ in range(n_terms - 1):
        a = 3 * (1 + a) / (3 + a)
        out.append(a)
    return out


def fib(n_terms):
    b = [1, 1]
    while len(b) < n_terms + 2:
        b.append(b[-1] + b[-2])
    return b


def _r801():
    ns = list(range(1, R801_N + 1))
    cos_rec, best = [], -2.0
    for n in range(1, 1001):
        c = math.cos(n)
        if c > best:
            best = c
            cos_rec.append((n, c))
    b = fib(14)
    return dict(
        n=ns, ex1=[ex1(n) for n in ns],
        ex1_sup=[Fr(1) + Fr(1, n if n % 2 == 0 else n + 1) for n in ns],
        ex1_inf=[-(Fr(1) + Fr(1, n if n % 2 == 1 else n + 1)) for n in ns],
        ex1_lims=(-1, 1),
        ex4=[ex4(n) for n in range(1, 9)],
        ex87f=[ex87f(n) for n in range(1, 10)], ex87f_lims=(Fr(0), Fr(2, 3)),
        cos_records=cos_rec,
        ex813=ex813(8), sqrt3=math.sqrt(3),
        fib=b, fib_ratio=[Fr(b[n], b[n - 1]) for n in range(1, 13)],
        fib_cassini=[b[n + 1] * b[n - 1] - b[n] ** 2 for n in range(1, 11)],
        phi=PHI,
    )


R801 = _r801()


# =============================================================================
# 二、級數與部分和（A802）
# =============================================================================
def _r802():
    tele = {n: sum((Fr(1, k * (k + 1)) for k in range(1, n + 1)), Fr(0)) for n in (1, 2, 3, 4, 5, 10, 100)}
    blocks = [sum((Fr(1, k) for k in range(2 ** m + 1, 2 ** (m + 1) + 1)), Fr(0)) for m in range(0, 4)]
    h2m = {m: Hf(2 ** m) for m in range(0, 11)}
    grandi = partial([(-1) ** (n + 1) for n in range(1, 11)])
    ex817 = {n: sum((Fr(k - 1, math.factorial(k)) for k in range(2, n + 1)), Fr(0)) for n in (2, 3, 4, 5, 6, 10)}
    sevenths = partial([Fr(d, 10 ** k) for k, d in enumerate([0, 1, 4, 2, 8, 5, 7, 1, 4], 0)])
    return dict(tele=tele, blocks=blocks, h2m=h2m, grandi=grandi, grandi_pairs=(0, 1), ex817=ex817,
                sevenths=sevenths, seventh=Fr(1, 7))


R802 = _r802()


# =============================================================================
# 三、交錯級數、絕對與條件收斂（A803）
# =============================================================================
def altharm_terms(n):
    return [Fr((-1) ** (k + 1), k) for k in range(1, n + 1)]


def _pos_neg(N):
    P = math.fsum(1 / k for k in range(1, N + 1, 2))
    Q = math.fsum(1 / k for k in range(2, N + 1, 2))
    return P, Q


def _r803():
    s = partial(altharm_terms(10))
    err = [float((-1) ** n) * (LOG2 - float(s[n - 1])) for n in range(1, 11)]
    pairs = [Fr(1, (2 * n - 1) * 2 * n) for n in range(1, 6)]
    s2n = {n: sum((Fr(1, k) for k in range(n + 1, 2 * n + 1)), Fr(0)) for n in range(1, 6)}
    pn = {N: _pos_neg(N) for N in (10, 100, 1000)}
    eta_half = float((1 - mpmath.sqrt(2)) * mpmath.zeta(0.5))         # Σ(−1)^{n−1}/√n
    return dict(s=s, log2=LOG2, err=err, pairs=pairs, pairs_partial=partial(pairs), s2n=s2n, pn=pn,
                ex819_re=-eta_half, ex819_im=ZETA2)


R803 = _r803()


# =============================================================================
# 四、正項級數判別法（A804）
# =============================================================================
D_N = [1, 2, 3, 5, 10, 100, 1000]


def d_n(n):
    return Hf(n) - math.log(n)


def kempner_block(k):
    lo, hi = 10 ** (k - 1), 10 ** k
    return math.fsum(1 / m for m in range(lo, hi) if "0" not in str(m))


def _nlogn_B():
    """B = lim(Σ_{k=2}^n 1/(k log k) − log log n)：Euler–Maclaurin 到 N = 10^5。"""
    N = 10 ** 5
    s = math.fsum(1 / (k * math.log(k)) for k in range(2, N + 1))
    f = 1 / (N * math.log(N))
    fp = -(math.log(N) + 1) / (N * math.log(N)) ** 2
    return s - math.log(math.log(N)) - f / 2 + fp / 12


def _r804():
    geo = {"half": (Fr(1, 2), [sum((Fr(1, 2 ** k) for k in range(0, n + 1)), Fr(0)) for n in range(0, 6)], Fr(2)),
           "mhalf": (Fr(-1, 2), [sum((Fr((-1) ** k, 2 ** k) for k in range(0, n + 1)), Fr(0)) for n in range(0, 6)], Fr(2, 3))}
    comp = {n: sum((Fr(1, k * k) for k in range(1, n + 1)), Fr(0)) for n in (1, 2, 3, 4, 5, 10)}
    comp_bound = {n: 1 + sum((Fr(1, k * (k - 1)) for k in range(2, n + 1)), Fr(0)) for n in (1, 2, 3, 4, 5, 10)}
    dn = {n: d_n(n) for n in D_N}
    nlogn = {n: (math.fsum(1 / (k * math.log(k)) for k in range(2, n + 1)), math.log(math.log(n))) for n in (10, 100, 10 ** 4)}
    kb = {k: kempner_block(k) for k in (1, 2, 3)}
    return dict(geo=geo, comp=comp, comp_bound=comp_bound, zeta2=ZETA2, odd_sq=PI ** 2 / 8,
                dn=dn, gamma=GAMMA, C2=ZETA2 - 1, C_half=ZETA_HALF + 2, ex88_p=-ZETA_HALF,
                ex88=[2 * math.sqrt(n) - math.fsum(1 / math.sqrt(k) for k in range(1, n + 1)) for n in (1, 10, 100, 1000)],
                nlogn=nlogn, B=_nlogn_B(),
                kempner_blocks=kb, kempner_bounds={k: 9 * Fr(9, 10) ** (k - 1) for k in (1, 2, 3)}, kempner_total=22.920676619264,
                H9=H(9))


R804 = _r804()


# =============================================================================
# 五、比值與根值判別法（A805）
# =============================================================================
def nfact_ratio(n):
    return Fr(n, n + 1) ** n


def odd2(n):
    """非書上：a_n = 2^{(−1)^n − n}。"""
    return Fr(2) ** ((-1) ** n - n)


def _r805():
    ratios = {n: nfact_ratio(n) for n in (1, 2, 3, 5, 10)}
    ratios_f = {n: float(nfact_ratio(n)) for n in (1, 2, 3, 5, 10, 100)}
    ex85 = {n: n / math.exp(math.lgamma(n + 1) / n) for n in (1, 2, 5, 10, 100, 1000)}
    o2 = [odd2(n) for n in range(1, 9)]
    o2_ratio = [o2[k + 1] / o2[k] for k in range(7)]
    o2_root = {n: 2 ** (((-1) ** n - n) / n) for n in (1, 2, 5, 10, 11, 100, 101)}
    x = 1 / math.e
    return dict(ratios=ratios, ratios_f=ratios_f, inv_e=1 / math.e, e=math.e, ex85=ex85,
                harm_ratio={n: Fr(n, n + 1) for n in (1, 10, 100)}, basel_ratio={n: Fr(n * n, (n + 1) ** 2) for n in (1, 10, 100)},
                odd2=o2, odd2_ratio=o2_ratio, odd2_r=(Fr(1, 8), Fr(2)), odd2_root=o2_root, odd2_sum=Fr(1),
                n3e=x * (1 + 4 * x + x * x) / (1 - x) ** 4, nfact_sum=math.fsum(math.exp(math.lgamma(n + 1) - n * math.log(n)) for n in range(1, 200)))


R805 = _r805()


# =============================================================================
# 六、Dirichlet、Abel 判別法與單位圓（A806）
# =============================================================================
def abel_identity(a, b, n):
    """(9)：Σ_{k≤n} a_k b_k 與 A_n b_{n+1} − Σ A_k(b_{k+1} − b_k)（a、b 是 1 起算的函數）。"""
    A = partial([a(k) for k in range(1, n + 1)])
    lhs = sum((a(k) * b(k) for k in range(1, n + 1)), Fr(0))
    rhs = A[-1] * b(n + 1) - sum((A[k - 1] * (b(k + 1) - b(k)) for k in range(1, n + 1)), Fr(0))
    return lhs, rhs


def unit_walk(x, n):
    return partial([complex(math.cos(k * x), math.sin(k * x)) for k in range(1, n + 1)])


def walk_circle(x):
    z = complex(math.cos(x), math.sin(x))
    c = z / (1 - z)
    return c, 1 / (2 * math.sin(x / 2))


def _r806():
    ab = {n: abel_identity(lambda k: Fr((-1) ** (k + 1)), lambda k: Fr(1, k), n) for n in range(1, 9)}
    S = unit_walk(1.0, 40)
    c, r = walk_circle(1.0)
    sin_sum = {N: math.fsum(math.sin(n) / n for n in range(1, N + 1)) for N in (10, 100, 1000)}
    cos_sum = {N: math.fsum(math.cos(n) / n for n in range(1, N + 1)) for N in (10, 100, 1000)}
    x, n = 0.7, 5
    ident = dict(
        e10=(sum(complex(math.cos(k * x), math.sin(k * x)) for k in range(1, n + 1)),
             math.sin(n * x / 2) / math.sin(x / 2) * complex(math.cos((n + 1) * x / 2), math.sin((n + 1) * x / 2))),
        e12=(math.fsum(math.cos(k * x) for k in range(1, n + 1)), -0.5 + 0.5 * math.sin((2 * n + 1) * x / 2) / math.sin(x / 2)),
        e13=(math.fsum(math.sin(k * x) for k in range(1, n + 1)), math.sin(n * x / 2) * math.sin((n + 1) * x / 2) / math.sin(x / 2)),
        e15=(math.fsum(math.cos((2 * k - 1) * x) for k in range(1, n + 1)), math.sin(2 * n * x) / (2 * math.sin(x))),
        e16=(math.fsum(math.sin((2 * k - 1) * x) for k in range(1, n + 1)), math.sin(n * x) ** 2 / math.sin(x)))
    hn_over_n = [float(H(n)) / n for n in range(1, 8)]
    return dict(abel=ab, walk=S, center=c, radius=r, bound=1 / math.sin(0.5), max_abs=max(abs(z) for z in unit_walk(1.0, 2000)),
                sin_sum=sin_sum, sin_lim=(PI - 1) / 2, cos_sum=cos_sum, cos_lim=-math.log(2 * math.sin(0.5)), ident=ident,
                hn_over_n=hn_over_n)


R806 = _r806()


# =============================================================================
# 七、重排與子級數（A807）
# =============================================================================
def alt_sq(n):
    return (-1) ** (n + 1) / n ** 2


def rearr_pq(p, q, blocks):
    """交錯調和：p 個正項接 q 個負項，重複 blocks 次的部分和。"""
    s, i, j = 0.0, 1, 2
    for _ in range(blocks):
        for _ in range(p):
            s += 1 / i
            i += 2
        for _ in range(q):
            s -= 1 / j
            j += 2
    return s


def riemann_greedy(lo, hi, n_terms):
    """Riemann 重排（交錯調和）：部分和超過 hi 就改加負項、低於 lo 就改加正項。回傳 (項的串列, 部分和, 每輪的 (正項數, 負項數))。"""
    s, i, j, terms, sums, rounds = 0.0, 1, 2, [], [], []
    k = r = 0
    while len(terms) < n_terms:
        while s <= hi and len(terms) < n_terms:
            s += 1 / i
            terms.append(1 / i)
            sums.append(s)
            i += 2
            k += 1
        while s >= lo and len(terms) < n_terms:
            s -= 1 / j
            terms.append(-1 / j)
            sums.append(s)
            j += 2
            r += 1
        rounds.append((k, r))
        k = r = 0
    return terms, sums, rounds


def _r807():
    N = 30000
    plain = math.fsum(alt_sq(n) for n in range(1, N + 1))
    s, i, j = 0.0, 1, 2                           # 兩正一負
    for _ in range(N // 3):
        s += 1 / i ** 2 + 1 / (i + 2) ** 2 - 1 / j ** 2
        i += 4
        j += 2
    pq = {(p, q): (rearr_pq(p, q, 200000 // (p + q)), LOG2 + 0.5 * math.log(p / q)) for p, q in ((1, 1), (2, 1), (1, 2), (4, 1))}
    _, g15, rounds15 = riemann_greedy(1.5, 1.5, 400)
    _, g01, rounds01 = riemann_greedy(0.0, 1.0, 400)
    return dict(alt_sq=PI ** 2 / 12, alt_sq_plain=plain, alt_sq_rearr=s, odd_sq=PI ** 2 / 8, even_sq=PI ** 2 / 24,
                pq=pq, greedy15=g15, rounds15=rounds15[:6], greedy01=g01, rounds01=rounds01[:6])


R807 = _r807()


# =============================================================================
# 八、二重數列與二重級數（A808）
# =============================================================================
def f_pq(p, q):
    return Fr(p * q, p * p + q * q)


def f_iter(m, n):
    return 1 if m == n + 1 else (-1 if m == n - 1 else 0)


def f_geo(m, n):
    return Fr(1, 2 ** m * 3 ** n)


def arrangement_sums(f, order, checkpoints):
    s, out = Fr(0), {}
    for k, (m, n) in enumerate(order, 1):
        s += f(m, n)
        if k in checkpoints:
            out[k] = s
    return out


def diag_order(K):
    return [(m, d - m) for d in range(2, K + 2) for m in range(1, d)]


def square_order(P):
    out = []
    for p in range(1, P + 1):
        out += [(p, n) for n in range(1, p + 1)] + [(m, p) for m in range(p - 1, 0, -1)]
    return out


EX828 = {"a": ("1/(p+q)", True, 2), "b": ("p/(p+q)", False, 2), "c": ("(-1)^p p/(p+q)", False, 1), "d": ("(-1)^{p+q}(1/p+1/q)", True, 0),
         "e": ("(-1)^p/q", True, 1), "f": ("(-1)^{p+q}", False, 0), "g": ("cos p/q", True, 1), "h": ("(p/q^2) Σ sin(n/p)", False, 2)}
"""習題 8.28 書上的答案：(式子, 二重極限存在, 存在的累次極限個數)。(g) 書上的答案只說二重極限存在；
其實只有一個累次極限存在（先 q → ∞ 得 0；先 p → ∞ 時 cos p 不收斂），書上「only one iterated limit」的清單漏了 (g)（逐式校對 D2）。"""


def _r808():
    rows = [sum(Fr(f_iter(m, n)) for n in range(1, m + 3)) for m in range(1, 8)]
    cols = [sum(Fr(f_iter(m, n)) for m in range(1, n + 3)) for n in range(1, 8)]
    sq = {p: sum((f_geo(m, n) for m in range(1, p + 1) for n in range(1, p + 1)), Fr(0)) for p in (1, 2, 3, 5, 10)}
    dg = arrangement_sums(f_geo, diag_order(12), {1, 3, 6, 10, 21, 45, 78})
    e1 = math.fsum(math.exp(-n * n) for n in range(1, 30))
    e2 = math.fsum(math.exp(-(m * m + n * n)) for m in range(1, 30) for n in range(1, 30))
    return dict(pq_diag=f_pq(5, 5), pq_2q=f_pq(10, 5), pq_row={p: [f_pq(p, q) for q in (1, 10, 100, 1000)] for p in (1, 2, 5)},
                iter_rows=rows, iter_cols=cols, iter_sums=(-1, 1),
                geo_A=Fr(1), geo_B=Fr(1, 2), geo_S=Fr(1, 2), geo_sq=sq, geo_diag=dg,
                gauss1=e1, gauss2=e2, shells=[2 * n - 1 for n in range(1, 7)], ex828=EX828)


R808 = _r808()


# =============================================================================
# 九、級數相乘與 Cesàro 可和（A809）
# =============================================================================
def cauchy(a, b, n):
    """Cauchy 乘積的 c_0..c_n（a、b 是 0 起算的串列或函數）。"""
    ga = a if callable(a) else (lambda k: a[k])
    gb = b if callable(b) else (lambda k: b[k])
    return [sum((ga(k) * gb(m - k) for k in range(0, m + 1)), Fr(0)) for m in range(0, n + 1)]


def d_div(n):
    return sum(1 for d in range(1, n + 1) if n % d == 0)


def _r809():
    geo_c = cauchy(lambda k: Fr(1), lambda k: Fr(1), 6)               # c_n = n + 1
    geo_sum = Fr(4)
    exp_c = cauchy(lambda k: Fr(1, math.factorial(k)), lambda k: Fr(1, math.factorial(k)), 6)   # 2^n/n!
    mert_c = cauchy(lambda k: Fr(1, 2 ** k), lambda k: Fr((-1) ** k, k + 1), 400)
    mert_C = partial([float(c) for c in mert_c])
    a32 = lambda k: (-1) ** (k + 1) / math.sqrt(k + 1)              # noqa: E731
    c32a = [sum(a32(k) * a32(m - k) for k in range(0, m + 1)) for m in range(0, 101)]
    c32b = cauchy(lambda k: Fr((-1) ** (k + 1), k + 1), lambda k: Fr((-1) ** (k + 1), k + 1), 6)
    dir_sums = {N: math.fsum(d_div(n) / n ** 2 for n in range(1, N + 1)) for N in (10, 100, 1000)}
    grandi_s = partial([(-1) ** (n + 1) for n in range(1, 13)])
    ex2_s = partial([(-1) ** (n + 1) * n for n in range(1, 13)])
    ex836 = [1, -1, -1, 1] * 6
    alt_s = partial([(-1) ** (n + 1) / n for n in range(1, 2001)])
    zi = [1j ** (n - 1) for n in range(1, 41)]
    return dict(geo_c=geo_c, geo_sum=geo_sum, exp_c=exp_c, e2=math.e ** 2,
                mert_A=Fr(2), mert_B=LOG2, mert_AB=2 * LOG2, mert_C={p: mert_C[p] for p in (5, 10, 50, 400)},
                c32a=c32a, c32a_bound=[2 * (n + 1) / (n + 2) for n in range(0, 101)],
                c32b=c32b, c32b_formula=[(-1) ** n * 2 * H(n + 1) / (n + 2) for n in range(0, 7)], log2sq=LOG2 ** 2,
                c6=("a_1b_6", "a_2b_3", "a_3b_2", "a_6b_1"), d=[d_div(n) for n in range(1, 13)], dir_sums=dir_sums, zeta2sq=PI ** 4 / 36,
                grandi_s=grandi_s, grandi_sigma=cesaro([Fr(s) for s in grandi_s]),
                ex2_s=ex2_s, ex2_sigma=cesaro([Fr(s) for s in ex2_s]), ex2_lims=(Fr(0), Fr(1, 2)),
                ex836_sigma=cesaro([Fr(s) for s in partial(ex836)])[-4:],
                zi_sigma=cesaro(partial(zi))[-1], zi_target=complex(0.5, 0.5),
                alt_sigma={n: cesaro(alt_s[:n])[-1] for n in (10, 100, 2000)})


R809 = _r809()


# =============================================================================
# 十、無窮乘積與 Euler 乘積（A810）
# =============================================================================
PRIMES = [2, 3, 5, 7, 11, 13]


def prod_partial(factors):
    out, p = [], Fr(1)
    for u in factors:
        p = p * u
        out.append(p)
    return out


def _r810():
    up = prod_partial([1 + Fr(1, n) for n in range(1, 9)])
    down = prod_partial([1 - Fr(1, n) for n in range(2, 10)])
    a = prod_partial([1 - Fr(2, n * (n + 1)) for n in range(2, 12)])
    b = prod_partial([1 - Fr(1, n * n) for n in range(2, 12)])
    c = prod_partial([Fr(n ** 3 - 1, n ** 3 + 1) for n in range(2, 12)])
    d = prod_partial([1 + Fr(1, 2) ** (2 ** n) for n in range(0, 5)])
    hs = {n: (float(H(n)), n + 1, math.exp(float(H(n)))) for n in (1, 2, 5, 10)}
    viete = {N: math.prod(math.cos(PI / 2 / 2 ** n) for n in range(1, N + 1)) for N in (1, 2, 3, 5, 10)}
    p43 = {}
    p = 1.0
    for n in range(2, 10 ** 5 + 1):                       # a_1 = −1 讓第一個因子是 0：照 Def 8.50(c) 從 n = 2 看
        p *= 1 + (-1) ** n / math.sqrt(n)
        if n in (10, 100, 1000, 10 ** 4, 10 ** 5):
            p43[n] = p
    euler = prod_partial([1 / (1 - Fr(1, q * q)) for q in PRIMES])
    tails = {q: ZETA2 - math.fsum(1 / n ** 2 for n in range(1, q + 1)) for q in PRIMES}
    ex846 = {m: (m * (2 * m - 1) * PI ** 2 / (3 * (2 * m + 1) ** 2), float(sum((Fr(1, k * k) for k in range(1, m + 1)), Fr(0))),
                 2 * m * (m + 1) * PI ** 2 / (3 * (2 * m + 1) ** 2)) for m in range(1, 6)}
    return dict(up=up, down=down, ex839a=a, ex839a_lim=Fr(1, 3), ex839b=b, ex839b_lim=Fr(1, 2), ex839c=c, ex839c_lim=Fr(2, 3),
                ex839d=d, ex839d_lim=Fr(2), thm852=hs, viete=viete, viete_lim=2 / PI, ex843=p43,
                primes=PRIMES, euler=euler, euler_tails=tails, zeta2=ZETA2, ex846=ex846)


R810 = _r810()


# =============================================================================
# 主線：「收斂嗎」記分板
# =============================================================================
SE_ROWS = [("harm", r"\sum\tfrac1n"), ("grandi", r"\sum(-1)^{n+1}"), ("altharm", r"\sum\tfrac{(-1)^{n+1}}{n}"),
           ("ex819", r"\sum\big(\tfrac{(-1)^n}{\sqrt n}+\tfrac{i}{n^2}\big)"), ("basel", r"\sum\tfrac1{n^2}"),
           ("nlogn", r"\sum\tfrac1{n\log n}"), ("nfact", r"\sum\tfrac{n!}{n^n}"), ("sinn", r"\sum\tfrac{\sin n}{n}")]
SE_COLS = [("tozero", (("項", r"$\to0$"),)), ("bounded", (("部分和",), ("有界",))), ("conv", (("收斂",),)), ("abs", (("絕對收斂",),))]
Y, N_ = "yes", "no"
SE_BOARD = {
    ("harm", "tozero"): (Y, r"\tfrac1n\to0"), ("harm", "bounded"): (N_, r"H_{2^m}\ge1+\tfrac m2"),
    ("harm", "conv"): (N_, r"\text{partial sums unbounded}"), ("harm", "abs"): (N_, r"\text{same series}"),
    ("grandi", "tozero"): (N_, r"\lvert a_n\rvert=1"), ("grandi", "bounded"): (Y, r"s_n\in\{0,1\}"),
    ("grandi", "conv"): (N_, r"a_n\not\to0"), ("grandi", "abs"): (N_, r"\sum1=\infty"),
    ("altharm", "tozero"): (Y, r"\tfrac1n\to0"), ("altharm", "bounded"): (Y, r"\tfrac12\le s_n\le1"),
    ("altharm", "conv"): (Y, r"\text{Thm 8.16: sum }\log2"), ("altharm", "abs"): (N_, r"\sum\tfrac1n=\infty"),
    ("ex819", "tozero"): (Y, r"\lvert c_n\rvert\to0"), ("ex819", "bounded"): (Y, r"\text{convergent}"),
    ("ex819", "conv"): (Y, r"\text{Re: Thm 8.16, Im: }\zeta(2)"), ("ex819", "abs"): (N_, r"\lvert c_n\rvert\ge\tfrac1{\sqrt n}"),
    ("basel", "tozero"): (Y, r"\tfrac1{n^2}\to0"), ("basel", "bounded"): (Y, r"s_n<2"),
    ("basel", "conv"): (Y, r"\text{sum }\tfrac{\pi^2}6"), ("basel", "abs"): (Y, r"\text{positive terms}"),
    ("nlogn", "tozero"): (Y, r"\tfrac1{n\log n}\to0"), ("nlogn", "bounded"): (N_, r"s_n\approx\log\log n"),
    ("nlogn", "conv"): (N_, r"\text{integral test}"), ("nlogn", "abs"): (N_, r"\text{positive terms}"),
    ("nfact", "tozero"): (Y, r"\tfrac{n!}{n^n}\le\tfrac1n"), ("nfact", "bounded"): (Y, r"\text{convergent}"),
    ("nfact", "conv"): (Y, r"\text{ratio}\to\tfrac1e<1"), ("nfact", "abs"): (Y, r"\text{ratio test}"),
    ("sinn", "tozero"): (Y, r"\lvert a_n\rvert\le\tfrac1n"), ("sinn", "bounded"): (Y, r"\text{convergent}"),
    ("sinn", "conv"): (Y, r"\text{Dirichlet: sum }\tfrac{\pi-1}2"), ("sinn", "abs"): (N_, r"\lvert\sin n\rvert\ge\sin^2n=\tfrac{1-\cos2n}2"),
}
SE_STAGES = {"A802": [(r, c) for r in ("harm", "grandi") for c, _ in SE_COLS],
             "A803": [(r, c) for r in ("altharm", "ex819") for c, _ in SE_COLS],
             "A804": [(r, c) for r in ("basel", "nlogn") for c, _ in SE_COLS],
             "A805": [(r, c) for r in ("nfact",) for c, _ in SE_COLS],
             "A806": [(r, c) for r in ("sinn",) for c, _ in SE_COLS]}
"""A807 用整張記分板收尾：只有「絕對收斂」一欄打勾的列，重排後和不變（col_box("abs")）。"""


def card_values(code):
    return {"A801": R801, "A802": R802, "A803": R803, "A804": R804, "A805": R805, "A806": R806, "A807": R807,
            "A808": R808, "A809": R809, "A810": R810}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    n, k, x = sp.symbols("n k x", positive=True, integer=True)
    # A801
    r = R801
    assert r["ex1"][:4] == [Fr(-2), Fr(3, 2), Fr(-4, 3), Fr(5, 4)]
    for i, m in enumerate(r["n"]):
        assert r["ex1_sup"][i] == tail_sup(ex1, m) and r["ex1_inf"][i] == tail_inf(ex1, m)
    assert r["ex1_sup"][-1] > 1 > r["ex1_sup"][-1] - Fr(1, 6) and r["ex1_inf"][-1] < -1
    assert r["ex4"] == [int(round((m * m * sp.sin(sp.pi * m / 2) ** 2))) for m in range(1, 9)]
    assert set(r["ex87f"]) == {Fr(0), Fr(1, 3), Fr(2, 3)}
    assert r["cos_records"][-1][1] > 0.9999 and r["cos_records"][-1][0] == 710       # 710 ≈ 113·2π
    seq = r["ex813"]
    assert seq[:6] == [Fr(3), Fr(2), Fr(9, 5), Fr(7, 4), Fr(33, 19), Fr(26, 15)]
    assert all(seq[i] > seq[i + 1] > r["sqrt3"] for i in range(len(seq) - 1))
    assert all((s - r["sqrt3"]) * 2 < (seq[0] - r["sqrt3"]) * 1 for s in seq[3:])
    assert r["fib_cassini"] == [(-1) ** (m + 1) for m in range(1, 11)]
    rat = r["fib_ratio"]
    assert all(abs(rat[i] - rat[i + 1]) < Fr(1, (i + 1) ** 2) for i in range(4, 11))
    assert abs(float(rat[-1]) - PHI) < 1e-4
    # A802
    r = R802
    assert all(v == Fr(m, m + 1) for m, v in r["tele"].items())
    assert r["blocks"] == [Fr(1, 2), Fr(7, 12), Fr(533, 840), sum((Fr(1, j) for j in range(9, 17)), Fr(0))] and all(b >= Fr(1, 2) for b in r["blocks"])
    assert all(r["h2m"][m] >= 1 + m / 2 for m in r["h2m"])
    assert r["grandi"][:4] == [1, 0, 1, 0]
    assert all(v == 1 - Fr(1, math.factorial(m)) for m, v in r["ex817"].items())
    assert sp.summation((n - 1) / sp.factorial(n), (n, 2, sp.oo)) == 1
    assert abs(float(r["sevenths"][-1]) - 1 / 7) < 1e-8
    # A803
    r = R803
    assert r["s"][9] == Fr(1627, 2520) and r["s"][1] == Fr(1, 2)
    assert all(0 < e < 1 / (m + 1) for m, e in enumerate(r["err"], 1))
    assert all(v == r["s"][2 * m - 1] for m, v in r["s2n"].items())
    assert all(p < 1 for p in r["pairs_partial"])
    for N_, (P, Q) in r["pn"].items():
        assert abs(Q - 0.5 * Hf(N_ // 2)) < 1e-12 and abs(P - Q - float(sum(altharm_terms(N_)))) < 1e-9
    assert r["pn"][1000][0] > 4 and r["pn"][1000][1] > 3.3
    eta = math.fsum((-1) ** (m - 1) / math.sqrt(m) for m in range(1, 200001))
    assert abs(-eta - r["ex819_re"]) < 2e-3
    assert abs(float(sp.zeta(sp.Rational(1, 2)).evalf(20)) - ZETA_HALF) < 1e-14
    # A804
    r = R804
    assert r["geo"]["half"][1][-1] == 2 - Fr(1, 32) and r["geo"]["mhalf"][2] == Fr(2, 3)
    assert all(r["comp"][m] < r["comp_bound"][m] or m == 1 for m in r["comp"]) and all(v == 2 - Fr(1, m) for m, v in r["comp_bound"].items())
    assert sp.summation(1 / (2 * n - 1) ** 2, (n, 1, sp.oo)) == sp.pi ** 2 / 8
    dn = [r["dn"][m] for m in D_N]
    assert all(dn[i] > dn[i + 1] for i in range(len(dn) - 1)) and abs(dn[0] - 1) < 1e-15
    for m in range(1, 60):
        assert 1 / (m + 1) <= d_n(m + 1) <= d_n(m) <= 1 and 0 <= d_n(m) - GAMMA <= 1 / m
    assert abs(r["gamma"] - float(sp.EulerGamma.evalf(20))) < 1e-15
    for m in (100, 1000):
        assert abs(math.fsum(1 / j ** 2 for j in range(1, m + 1)) - (1 - 1 / m) - r["C2"]) < 1 / m ** 2 + 1e-12
        assert abs(math.fsum(1 / math.sqrt(j) for j in range(1, m + 1)) - (2 * math.sqrt(m) - 2) - r["C_half"]) < 1 / math.sqrt(m)
    assert 1 < r["ex88_p"] < 2 and all(r["ex88"][i] < r["ex88"][i + 1] < r["ex88_p"] for i in range(3))
    for m, (s, ll) in r["nlogn"].items():
        assert abs(s - ll - r["B"]) < 1 / (m * math.log(m))
    assert abs(r["B"] - 0.7946786454) < 1e-8
    assert abs(r["kempner_blocks"][1] - float(r["H9"])) < 1e-12 and all(r["kempner_blocks"][j] < r["kempner_bounds"][j] for j in (1, 2, 3))
    assert sum(r["kempner_bounds"][j] for j in (1, 2, 3)) < 90 and abs(sum(9 * 0.9 ** j for j in range(0, 400)) - 90) < 1e-9
    # A805
    r = R805
    assert r["ratios"][1] == Fr(1, 2) and r["ratios"][2] == Fr(4, 9)
    assert abs(r["ratios_f"][100] - 1 / math.e) < 2e-3 and abs(r["ex85"][1000] - math.e) < 0.015 and all(r["ex85"][a] < r["ex85"][b] for a, b in ((1, 2), (2, 5), (5, 10), (10, 100), (100, 1000)))
    assert sp.limit((n / (n + 1)) ** n, n, sp.oo) == sp.exp(-1)
    assert r["odd2"][:4] == [Fr(1, 4), Fr(1, 2), Fr(1, 16), Fr(1, 8)]
    assert set(r["odd2_ratio"]) == {Fr(2), Fr(1, 8)}
    assert abs(r["odd2_root"][101] - 0.5) < 0.02 and sum(odd2(m) for m in range(1, 60)) > 1 - Fr(1, 2 ** 55)
    assert abs(math.fsum(m ** 3 * math.exp(-m) for m in range(1, 200)) - r["n3e"]) < 1e-12
    # A806
    r = R806
    assert all(l_ == r_ for l_, r_ in r["abel"].values())
    c, rad = r["center"], r["radius"]
    assert all(abs(abs(z - c) - rad) < 1e-12 for z in r["walk"]) and r["max_abs"] <= r["bound"] + 1e-12
    assert abs(abs(c) - rad) < 1e-12
    assert abs(r["sin_sum"][1000] - r["sin_lim"]) < 2e-3 and abs(r["cos_sum"][1000] - r["cos_lim"]) < 2e-3
    assert all(abs(complex(u) - complex(v)) < 1e-12 for u, v in r["ident"].values())
    assert all(r["hn_over_n"][i] > r["hn_over_n"][i + 1] for i in range(6))
    # A807
    r = R807
    assert abs(r["alt_sq_plain"] - r["alt_sq"]) < 1e-8 and abs(r["alt_sq_rearr"] - r["alt_sq"]) < 3e-5
    assert abs(r["odd_sq"] - r["even_sq"] - r["alt_sq"]) < 1e-15
    assert sp.summation(1 / (2 * n) ** 2, (n, 1, sp.oo)) == sp.pi ** 2 / 24
    for (p, q), (val, lim) in r["pq"].items():
        assert abs(val - lim) < 1e-4, (p, q, val, lim)
    assert r["rounds15"][0] == (3, 1) and abs(r["greedy15"][-1] - 1.5) < 0.02
    assert r["rounds01"][:3] == [(2, 8), (14, 56), (104, 216)] and H(7) < Fr(8, 3) < H(8)       # 第一輪：1 + 1/3 > 1，再減到 < 0 要 H_r > 8/3
    assert max(r["greedy01"]) <= 1 + 1 / 3 + 1e-12 and min(r["greedy01"]) > -1 / 2
    # A808
    r = R808
    assert r["pq_diag"] == Fr(1, 2) and r["pq_2q"] == Fr(2, 5) and r["pq_row"][1][-1] < Fr(1, 999)
    assert r["iter_rows"] == [-1, 0, 0, 0, 0, 0, 0] and r["iter_cols"] == [1, 0, 0, 0, 0, 0, 0]
    assert all(v == Fr(1, 2) * (1 - Fr(1, 2 ** p)) * (1 - Fr(1, 3 ** p)) for p, v in r["geo_sq"].items())
    assert abs(float(r["geo_diag"][78]) - 0.5) < 1e-3 and all(r["geo_diag"][a] < r["geo_diag"][b] for a, b in ((1, 3), (3, 6), (21, 45)))
    assert sum(1 for m in range(1, 7) for n in range(1, 7) if max(m, n) == 4) == r["shells"][3]
    assert abs(r["gauss2"] - r["gauss1"] ** 2) < 1e-14
    # A809
    r = R809
    assert r["geo_c"] == [Fr(m + 1) for m in range(7)] and sum(Fr(m + 1, 2 ** m) for m in range(0, 200)) > 4 - Fr(1, 10 ** 50)
    assert r["exp_c"] == [Fr(2 ** m, math.factorial(m)) for m in range(7)]
    assert abs(r["mert_C"][400] - r["mert_AB"]) < 5e-3
    assert all(abs(c_) >= bd - 1e-12 for c_, bd in zip(r["c32a"], r["c32a_bound"])) and abs(r["c32a"][100]) > 1.9
    assert r["c32b"] == r["c32b_formula"]
    assert r["d"] == [1, 2, 2, 3, 2, 4, 2, 4, 3, 4, 2, 6]
    assert abs(r["dir_sums"][1000] - r["zeta2sq"]) < 0.02 and r["dir_sums"][10] < r["dir_sums"][100] < r["dir_sums"][1000] < r["zeta2sq"]
    assert r["grandi_sigma"][:4] == [1, Fr(1, 2), Fr(2, 3), Fr(1, 2)]
    sig = r["ex2_sigma"]
    assert all(sig[m - 1] == 0 for m in range(2, 13, 2)) and all(sig[m - 1] == Fr(m + 1, 2 * m) for m in range(1, 13, 2))
    assert abs(r["zi_sigma"] - r["zi_target"]) < 0.05
    assert abs(r["alt_sigma"][2000] - LOG2) < 1e-3
    # A810
    r = R810
    assert r["up"] == [Fr(m + 1) for m in range(1, 9)] and r["down"] == [Fr(1, m) for m in range(2, 10)]
    assert r["ex839a"] == [Fr(N + 2, 3 * N) for N in range(2, 12)] and r["ex839b"] == [Fr(N + 1, 2 * N) for N in range(2, 12)]
    assert r["ex839c"] == [Fr(2 * (N * N + N + 1), 3 * N * (N + 1)) for N in range(2, 12)]
    assert r["ex839d"][-1] == 2 * (1 - Fr(1, 2 ** 32))
    assert all(s < p < e for s, p, e in r["thm852"].values())
    assert abs(r["viete"][10] - 2 / PI) < 1e-6
    assert r["ex843"][10 ** 5] < r["ex843"][10 ** 4] < r["ex843"][1000] < 0.1
    eu = r["euler"]
    assert eu[:3] == [Fr(4, 3), Fr(3, 2), Fr(25, 16)] and all(0 < ZETA2 - float(e) < r["euler_tails"][q] + 1e-15 for e, q in zip(eu, PRIMES))
    assert all(lo < mid < hi for lo, mid, hi in r["ex846"].values())
    # 記分板
    assert len(SE_BOARD) == len(SE_ROWS) * len(SE_COLS)
    for (row, _), _ in SE_BOARD.items():
        st = {c: SE_BOARD[(row, c)][0] for c, _ in SE_COLS}
        assert not (st["conv"] == Y and (st["tozero"] != Y or st["bounded"] != Y)) and not (st["abs"] == Y and st["conv"] != Y)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "infinite_series_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a801"]["ex813"] == [str(v) for v in R801["ex813"]] and S["a801"]["cassini"] == R801["fib_cassini"]
    assert S["a802"]["tele"] == "1" and S["a802"]["ex817"] == "1" and S["a802"]["blocks"] == [str(b) for b in R802["blocks"]]
    assert S["a803"]["s10"] == "1627/2520" and S["a803"]["altharm"] == "log(2)" and tol(S["a803"]["eta_half"], -R803["ex819_re"])
    assert tol(S["a804"]["gamma"], GAMMA, 1e-15) and S["a804"]["odd_sq"] == "1/8*pi^2" and tol(S["a804"]["zeta_half"], ZETA_HALF)
    assert all(tol(S["a804"]["dn"][str(m)], R804["dn"][m], 1e-12) for m in D_N)
    assert tol(S["a804"]["kempner2"], R804["kempner_blocks"][2], 1e-10)
    assert S["a805"]["ratio_lim"] == "e^(-1)" and S["a805"]["odd2_sum"] == "1" and tol(S["a805"]["n3e"], R805["n3e"])
    assert tol(S["a806"]["sin_lim"], R806["sin_lim"]) and tol(S["a806"]["cos_lim"], R806["cos_lim"]) and tol(S["a806"]["radius"], R806["radius"])
    assert S["a807"]["alt_sq"] == "1/12*pi^2" and S["a807"]["odd_sq"] == "1/8*pi^2" and S["a807"]["even_sq"] == "1/24*pi^2"
    assert all(tol(S["a807"]["pq"][f"{p},{q}"], lim, 1e-11) for (p, q), (_, lim) in R807["pq"].items())
    assert S["a806"]["sin_sum_sage"] == "1/2*pi - 1/2" and S["a809"]["mertens"] == "2*log(2)"
    assert S["a810"]["viete_lim"] == "x" and S["a810"]["ex839d_identity"] is True
    assert S["a808"]["geo_S"] == "1/2" and S["a808"]["iter"] == [-1, 1] and tol(S["a808"]["gauss1"], R808["gauss1"])
    assert S["a809"]["geo_sum"] == "4" and S["a809"]["zeta2sq"] == "1/36*pi^4" and S["a809"]["d"] == R809["d"]
    assert S["a809"]["c32b"] == [str(v) for v in R809["c32b"]]
    assert S["a810"]["ex839"] == ["1/3", "1/2", "2/3", "2"] and S["a810"]["euler"] == [str(v) for v in R810["euler"]]
    assert S["a810"]["viete"] == "2/pi"
    return True


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_series：上下極限、部分和與括號、交錯與絕對收斂、比較與積分判別法、比值與根值、Dirichlet 與 Abel、重排、二重級數、"
          "級數相乘與 Cesàro、無窮乘積與 Euler 乘積全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_series_sage.json）"))
