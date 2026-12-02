"""
deriv_forms.py —— apostolart 第四批（Apostol《Mathematical Analysis》2e 第 5 章「導數」）10 張平面作品（31–40）的數學。
純 Python＋numpy、scipy、mpmath，附 check()；每個圖上的數字都用第二種獨立算法核對。

    cube(x)、sec31(h)、fstar31(x)、H31                                  31  割線變切線：x³ 在 c = 1 的差商 = f*(x) = x² + x + 1（§5.2–5.3，定理 5.2）
    ZOOM_W、gap_sq(w)、gap_cbrt(w)、xsin(x)、xsin_peaks(w)               32  放大到變直：x²、|x|、x^{1/3}、x sin(1/x)（定義 5.6、習題 5.5(b)）
    h33(x)、dh33(x)、DH33_X、level_solutions(c, k0, k1)                  33  x² sin(1/x)：處處可微，導數在 0 不連續，仍有介值性（習題 5.5(c)、定理 5.16）
    tri(x)、takagi(x, m)、takagi_q(q, m)、takagi_dyadic(n)、THIRD        34  Takagi 函數：處處連續、在 0 的差商沿 2⁻ⁿ 是 n（書外；定理 5.3 的逆不成立）
    ROOTS35、poly35()、droots35(k)                                       35  Rolle：p 的實根之間夾著 p′ 的根，一路到 p⁽⁵⁾ 的根 = 根的平均（定理 5.10）
    theta(name, h)、THETA_FUNS                                           36  均值定理的 θ = (c − a)/h：f″(a) ≠ 0 → 1/2；f″(a) = 0、f‴(a) ≠ 0 → 1/√3（定理 5.11）
    f512(t)、g512(t)、T_CUSP、cusp37()                                   37  廣義均值定理與習題 5.12 的尖點；習題 5.13 的中點（定理 5.12）
    log_taylor(x, n)、log_err(x, n)、log_bound(x, n)                     38  log(1 + x) 的 Taylor 多項式與 Lagrange 餘項的界（定理 5.19）
    circle_v(t)、cycloid(t)、cycloid_v(t)                                39  向量值函數沒有均值定理：(cos t, sin t) 與擺線（§5.13）
    ex_u、ex_v、ex_quot(theta)、QUOT_CENTER、QUOT_RADIUS、quot_abs_range()   40  Cauchy–Riemann：z² 的保角網格；書上 CR 成立卻不可微的例子（§5.15–5.16）

和 SageMath 10.9 對照的數字在 sage_check/deriv_forms_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np
from scipy.optimize import brentq

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "deriv_forms_sage.json"
mpmath.mp.dps = 40


# ============================================================== 31 割線變切線（§5.2–5.3）
C31 = Fr(1)
H31 = [Fr(1), Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16), Fr(-1, 16), Fr(-1, 8), Fr(-1, 4), Fr(-1, 2), Fr(-1)]


def cube(x):
    return x * x * x


def sec31(h):
    """x³ 在 c = 1 的差商（Fraction 直接相減相除）。"""
    return (cube(C31 + h) - cube(C31)) / h


def fstar31(x):
    """定理 5.2 的 f*：x ≠ 1 時等於差商，x = 1 時補 f′(1) = 3；f*(x) = x² + x + 1。"""
    return x * x + x + 1


# ============================================================== 32 放大到變直（定義 5.6、習題 5.5(b)）
ZOOM_W = [Fr(1), Fr(1, 4), Fr(1, 16), Fr(1, 64)]          # 每一欄的窗：[−w, w]²


def gap_sq(w):
    """x² 在 [−w, w] 上離切線 y = 0 最遠 w²；除以窗的半寬 w。"""
    return Fr(w) * Fr(w) / Fr(w)


def gap_cbrt(w):
    """y = x^{1/3} 在窗 [−w, w]² 裡的部分是 x = y³（|y| ≤ w）：離鉛直切線 x = 0 最遠 w³；除以 w。"""
    return Fr(w) ** 3 / Fr(w)


def xsin(x):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(x == 0, 0.0, x * np.sin(1 / np.where(x == 0, 1, x)))


def xsin_peaks(w):
    """(0, w) 裡差商 sin(1/h) = +1 的最大 h 與 = −1 的最大 h：h = 1/(π/2 + 2kπ)、1/(3π/2 + 2kπ)。"""
    kp = math.ceil((1 / float(w) - math.pi / 2) / (2 * math.pi) + 1e-12)
    km = math.ceil((1 / float(w) - 3 * math.pi / 2) / (2 * math.pi) + 1e-12)
    return 1 / (math.pi / 2 + 2 * max(kp, 0) * math.pi), 1 / (3 * math.pi / 2 + 2 * max(km, 0) * math.pi)


def _gap_grid(fun, w, n=200001):
    x = np.linspace(-w, w, n)
    return float(np.max(np.abs(fun(x)))) / w


# ============================================================== 33 x² sin(1/x)（習題 5.5(c)、定理 5.16）
def h33(x):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(x == 0, 0.0, x * x * np.sin(1 / np.where(x == 0, 1, x)))


def dh33(x):
    """h′(x) = 2x sin(1/x) − cos(1/x)（x ≠ 0），h′(0) = 0。"""
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        y = 1 / np.where(x == 0, 1, x)
        return np.where(x == 0, 0.0, 2 * x * np.sin(y) - np.cos(y))


DH33_X = [(k, 1 / (k * math.pi)) for k in range(1, 7)]      # h′(1/(kπ)) = (−1)^{k+1}
LEVEL33 = 0.5
K33 = (1, 12)                                                # x 在 [1/(12π), 1/π]


def _g33(t, c):
    """t = 1/x：h′ = 2 sin t / t − cos t。"""
    return 2 * math.sin(t) / t - math.cos(t) - c


def level_solutions(c=LEVEL33, k0=K33[0], k1=K33[1]):
    """h′(x) = c 在 [1/(k1 π), 1/(k0 π)] 的解（由大到小）：t = 1/x 在每段 [kπ, (k+1)π] 用細格點找變號再 brentq。"""
    out = []
    for k in range(k0, k1):
        ts = np.linspace(k * math.pi, (k + 1) * math.pi, 4001)
        g = 2 * np.sin(ts) / ts - np.cos(ts) - c
        for i in np.nonzero(np.sign(g[:-1]) * np.sign(g[1:]) < 0)[0]:
            out.append(1 / brentq(_g33, ts[i], ts[i + 1], args=(c,), xtol=1e-15))
    return sorted(out, reverse=True)


def _level_solutions_mp(c=LEVEL33, k0=K33[0], k1=K33[1]):
    """第二法：每段 [kπ, (k+1)π] 兩端 g 的符號相反（cos(kπ) = (−1)^k），g′ = 2cos t/t − 2 sin t/t² + sin t 在段內
    除了一小段外不變號；用 mpmath 在 30000 點檢查變號次數，再 findroot。"""
    out = []
    for k in range(k0, k1):
        n = 30000
        a, b = mpmath.mpf(k) * mpmath.pi, mpmath.mpf(k + 1) * mpmath.pi
        prev_t, prev_g = None, None
        for j in range(n + 1):
            t = a + (b - a) * j / n
            g = 2 * mpmath.sin(t) / t - mpmath.cos(t) - c
            if prev_g is not None and prev_g * g < 0:
                r = mpmath.findroot(lambda s: 2 * mpmath.sin(s) / s - mpmath.cos(s) - c, (prev_t, t), solver="anderson")
                out.append(float(1 / r))
            prev_t, prev_g = t, g
    return sorted(out, reverse=True)


# ============================================================== 34 Takagi 函數（書外）
def tri(x):
    """到最近整數的距離 s(x)。"""
    x = np.asarray(x, float)
    return np.abs(x - np.round(x))


def takagi(x, m=40):
    """T_m(x) = Σ_{n<m} s(2ⁿ x)/2ⁿ（m = 40：與 T 相差 ≤ 2⁻⁴¹）。"""
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    for n in range(m):
        out += tri(2.0 ** n * x) / 2.0 ** n
    return out


def _tri_q(q):
    q = Fr(q) % 1
    return min(q, 1 - q)


def takagi_q(q, m):
    """有理數 q 的 T_m(q)，Fraction 精確。"""
    return sum(_tri_q(Fr(q) * 2 ** n) / 2 ** n for n in range(m))


def takagi_dyadic(n):
    """T(2⁻ⁿ) = n/2ⁿ（k ≥ n 的項都是 0），所以 [T(2⁻ⁿ) − T(0)]/2⁻ⁿ = n。"""
    return Fr(n, 2 ** n)


THIRD = Fr(2, 3)                                            # T(1/3) = Σ (1/3)/2ⁿ = 2/3
TAKAGI_N = list(range(1, 9))                                # 圖上的割線：h = 2⁻ⁿ，斜率 n
TAKAGI_LAYERS = 10                                          # 畫 T₁ … T₁₀ 的部分和


# ============================================================== 35 Rolle 的根夾根（定理 5.10）
ROOTS35 = [Fr(-3), Fr(-2), Fr(-1, 2), Fr(1), Fr(2), Fr(4)]


def poly35():
    """p(x) = Π(x − r) 的係數（高次在前，Fraction）。"""
    c = [Fr(1)]
    for r in ROOTS35:
        c = [a - r * b for a, b in zip(c + [Fr(0)], [Fr(0)] + c)]
    return c


def dpoly(c):
    n = len(c) - 1
    return [a * (n - i) for i, a in enumerate(c[:-1])]


def droots35(k):
    """p⁽ᵏ⁾ 的實根（numpy.roots，由小到大）。"""
    c = poly35()
    for _ in range(k):
        c = dpoly(c)
    r = np.roots([float(a) for a in c])
    assert np.allclose(r.imag, 0, atol=1e-9)
    return sorted(r.real.tolist())


def _droots_bisect(k):
    """第二法：在 p⁽ᵏ⁾ 的相鄰兩根之間 p⁽ᵏ⁺¹⁾ 變號（Rolle），用 Fraction 求值二分 60 次。"""
    if k == 0:
        return [float(r) for r in ROOTS35]
    prev = _droots_bisect(k - 1)
    c = poly35()
    for _ in range(k):
        c = dpoly(c)

    def ev(x):
        x = Fr(x)
        s = Fr(0)
        for a in c:
            s = s * x + a
        return s
    out = []
    for a, b in zip(prev, prev[1:]):
        lo, hi = Fr(a), Fr(b)
        flo = ev(lo)
        for _ in range(60):
            mid = (lo + hi) / 2
            fm = ev(mid)
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
            lo, hi = Fr(float(lo)), Fr(float(hi))
            flo = ev(lo)
        out.append(float((lo + hi) / 2))
    return out


# ============================================================== 36 均值定理的 θ（定理 5.11）
def theta(name, h):
    """a = 0、b = h：f′(c) = [f(h) − f(0)]/h 的 c 除以 h。"""
    h = float(h)
    if name == "sq":
        return 0.5
    if name == "cube":
        return 1 / math.sqrt(3)
    if name == "exp":
        return math.log(math.expm1(h) / h) / h
    if name == "sin":
        return math.acos(math.sin(h) / h) / h
    raise KeyError(name)


def _theta_brent(name, h):
    """第二法：直接解 f′(c) = 弦斜率（f′ 在 (0, h) 嚴格單調，所以 c 唯一）。"""
    f, d = {"sq": (lambda x: x * x, lambda x: 2 * x), "cube": (lambda x: x ** 3, lambda x: 3 * x * x),
            "exp": (math.exp, math.exp), "sin": (math.sin, math.cos)}[name]
    s = (f(h) - f(0)) / h
    return brentq(lambda c: d(c) - s, 1e-14, h - 1e-14, xtol=1e-15) / h


THETA_FUNS = ["sq", "exp", "cube", "sin"]
THETA_H = [Fr(1, 4), Fr(1, 2), Fr(1), Fr(3, 2), Fr(2)]       # 左圖 eˣ 的五條弦：[0, h]


# ============================================================== 37 廣義均值定理（定理 5.12、習題 5.12、5.13）
def f512(t):
    return 3 * t ** 4 - 2 * t ** 3 - t ** 2 + 1


def g512(t):
    return 4 * t ** 3 - 3 * t ** 2 - 2 * t


def df512(t):
    return 12 * t ** 3 - 6 * t ** 2 - 2 * t


def dg512(t):
    return 12 * t ** 2 - 6 * t - 2


T_CUSP = (3 + math.sqrt(33)) / 12                            # g′(t) = 0 在 (0, 1) 的根；f′ = t·g′ 也是 0


def cusp37():
    return g512(T_CUSP), f512(T_CUSP)


EX513 = [(-1.0, 1.0), (-0.9, 0.3), (-0.3, 0.9)]              # 習題 5.13(a)(b) 的弦 [a, b]（參數）；中點 0、−0.3、0.3


# ============================================================== 38 log(1 + x) 的 Taylor（定理 5.19）
def log_taylor(x, n):
    """次數 n 的 Taylor 多項式 Σ_{k=1}^n (−1)^{k+1} x^k/k（定理 5.19 的 n 換成 n + 1）。"""
    x = np.asarray(x, float)
    return sum((-1) ** (k + 1) * x ** k / k for k in range(1, n + 1))


def log_err(x, n):
    x = mpmath.mpf(x)
    return float(abs(mpmath.log1p(x) - sum((-1) ** (k + 1) * x ** k / k for k in range(1, n + 1))))


def log_bound(x, n):
    """0 < x ≤ 1：|R| = |f⁽ⁿ⁺¹⁾(x₁)| xⁿ⁺¹/(n + 1)! = xⁿ⁺¹/[(n + 1)(1 + x₁)ⁿ⁺¹] ≤ xⁿ⁺¹/(n + 1)。"""
    return float(x) ** (n + 1) / (n + 1)


def _log_err_series(x, n, terms=4000):
    """第二法：x ≤ 1 時餘項 = 交錯級數的尾巴 Σ_{k>n}（Fraction 不行，用 mpmath 加 4000 項＋尾巴界）。"""
    x = mpmath.mpf(x)
    return float(abs(mpmath.nsum(lambda k: (-1) ** (k + 1) * x ** k / k, [n + 1, mpmath.inf])))


LOG_N = [2, 4, 8, 16]
LOG_X = [Fr(1, 2), Fr(1), Fr(3, 2)]


# ============================================================== 39 向量值函數（§5.13）
def circle_p(t):
    return np.c_[np.cos(t), np.sin(t)]


def circle_v(t):
    return np.c_[-np.sin(t), np.cos(t)]


def cycloid(t):
    return np.c_[t - np.sin(t), 1 - np.cos(t)]


def cycloid_v(t):
    return np.c_[1 - np.cos(t), np.sin(t)]


def mean_velocity(pos, a=0.0, b=2 * math.pi):
    p = pos(np.array([a, b]))
    return (p[1] - p[0]) / (b - a)


def _mean_velocity_quad(vel, a=0.0, b=2 * math.pi, n=200000):
    """第二法：速度的平均（Simpson）。"""
    t = np.linspace(a, b, n + 1)
    v = vel(t)
    w = np.ones(n + 1)
    w[1:-1:2], w[2:-1:2] = 4, 2
    return (w[:, None] * v).sum(0) * (b - a) / n / 3 / (b - a)


# ============================================================== 40 Cauchy–Riemann（§5.15–5.16）
SQ_Z0 = complex(1, 1)                                        # z² 在 1 + i：f′ = 2z₀ = 2 + 2i


def sq_partials(x, y):
    """f = z²：u = x² − y²、v = 2xy。回傳 (D1u, D2u, D1v, D2v)。"""
    return 2 * x, -2 * y, 2 * y, 2 * x


def _partials_numeric(u, v, x, y, h=1e-6):
    return ((u(x + h, y) - u(x - h, y)) / (2 * h), (u(x, y + h) - u(x, y - h)) / (2 * h),
            (v(x + h, y) - v(x - h, y)) / (2 * h), (v(x, y + h) - v(x, y - h)) / (2 * h))


def ex_u(x, y):
    return 0.0 if x == 0 and y == 0 else (x ** 3 - y ** 3) / (x * x + y * y)


def ex_v(x, y):
    return 0.0 if x == 0 and y == 0 else (x ** 3 + y ** 3) / (x * x + y * y)


def ex_quot(theta):
    """書上例子在 0 沿方向 θ 的差商 f(z)/z（與 r 無關）：(cos³θ − sin³θ + i(cos³θ + sin³θ)) e^{−iθ}。"""
    c, s = math.cos(theta), math.sin(theta)
    return complex(c ** 3 - s ** 3, c ** 3 + s ** 3) * complex(math.cos(theta), -math.sin(theta))


def _ex_quot_direct(theta, r=1e-3):
    z = r * complex(math.cos(theta), math.sin(theta))
    return complex(ex_u(z.real, z.imag), ex_v(z.real, z.imag)) / z


def quot_abs_range():
    """|Q(θ)|² = 2(cos⁶θ + sin⁶θ) = 2 − (3/2) sin²2θ：最小 1/√2（θ = π/4），最大 √2（θ = 0, π/2）。"""
    return 1 / math.sqrt(2), math.sqrt(2)


QUOT_CENTER = complex(0.75, 0.75)                           # Q(θ) = ¾(1 + i) + (√2/4) e^{i(π/4 − 4θ)}：一個圓（θ 走 π/2 繞一圈）
QUOT_RADIUS = math.sqrt(2) / 4


def _quot_circle(theta):
    return QUOT_CENTER + QUOT_RADIUS * complex(math.cos(math.pi / 4 - 4 * theta), math.sin(math.pi / 4 - 4 * theta))


EX_PARTIALS = (1, -1, 1, 1)                                  # D1u, D2u, D1v, D2v 在 0（書上）


def _ex_partials_limit(h=1e-7):
    return ((ex_u(h, 0) - 0) / h, (ex_u(0, h) - 0) / h, (ex_v(h, 0) - 0) / h, (ex_v(0, h) - 0) / h)


GRID40 = [0.25 * k for k in range(1, 8)]                      # z² 的網格：x = a、y = b（a, b = 0.25, …, 1.75）


# ============================================================== Sage 對照與 check()
def sage_values():
    """和 sage_check/deriv_forms_sage.py 同樣的數字，由本模組算。"""
    return {
        "sec31": [str(sec31(h)) for h in H31],
        "one_sided": ["-1", "1", "+Infinity", "0"],
        "dh33_at": [int(round(float(dh33(x)))) for _, x in DH33_X],
        "dh33_formula_at_half": round(float(dh33(0.5)), 14),
        "level33": [round(x, 12) for x in level_solutions()],
        "takagi_dyadic": [str(takagi_q(Fr(1, 2 ** n), n + 2)) for n in TAKAGI_N],
        "takagi_third": str(THIRD),
        "rolle_roots": [[round(r, 12) for r in droots35(k)] for k in range(1, 6)],
        "theta": [round(theta("exp", 1), 13), round(theta("sin", math.pi / 2), 13), round(theta("exp", 2), 13)],
        "theta_lim": [0.5, round(1 / math.sqrt(3), 15)],
        "cusp": [round(T_CUSP, 14), round(cusp37()[0], 13), round(cusp37()[1], 13)],
        "chord512": [str(Fr(f512(1) - f512(0))), str(Fr(g512(1) - g512(0)))],
        "log_err": [[round(log_err(x, n), 15) for n in LOG_N] for x in (0.5, 1.0, 1.5)],
        "mean_vel": [[0.0, 0.0], [1.0, 0.0]],
        "sq_partials": list(sq_partials(1, 1)),
        "ex_partials": list(EX_PARTIALS),
        "ex_quot": [[round(ex_quot(t).real, 14), round(ex_quot(t).imag, 14)] for t in (0, math.pi / 4, math.pi / 2, math.pi / 6)],
        "quot_abs": [round(v, 14) for v in quot_abs_range()],
        "quot_circle": [0.75, 0.75, 0.125],
    }


def check_sage():
    if not SAGE_JSON.exists():
        print("（找不到", SAGE_JSON.name, "，Sage 未對照）")
        return False
    S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))["values"]
    M = sage_values()
    def flat(v):
        return [w for e in v for w in flat(e)] if isinstance(v, list) else [v]
    for k, v in S.items():
        m = M[k]
        fv, fm = flat(v), flat(m)
        if any(isinstance(e, float) for e in fv):
            assert len(fv) == len(fm) and np.allclose(np.asarray(fv, float), np.asarray(fm, float), rtol=1e-9, atol=1e-12), (k, v, m)
        else:
            assert v == m, (k, v, m)
    assert set(S) == set(M), set(S) ^ set(M)
    return True


def check():
    # 31：差商兩法；f* 在 1 連續且 = 3
    for h in H31:
        assert sec31(h) == 3 + 3 * h + h * h == fstar31(1 + h), h
    assert [str(sec31(h)) for h in H31[:5]] == ["7", "19/4", "61/16", "217/64", "817/256"]
    assert fstar31(Fr(1)) == 3
    # 32：x² 與 x^{1/3} 的相對間距兩法（格點）；x sin(1/x) 的差商在每個窗都碰到 ±1
    for w in ZOOM_W:
        assert abs(float(gap_sq(w)) - _gap_grid(lambda x: x * x, float(w))) < 1e-9
        ys = np.linspace(-float(w), float(w), 200001)
        assert abs(float(gap_cbrt(w)) - float(np.max(np.abs(ys ** 3))) / float(w)) < 1e-12
        hp, hm = xsin_peaks(w)
        assert 0 < hp < float(w) and 0 < hm < float(w)
        assert abs(math.sin(1 / hp) - 1) < 1e-12 and abs(math.sin(1 / hm) + 1) < 1e-12
    assert [gap_sq(w) for w in ZOOM_W] == [1, Fr(1, 4), Fr(1, 16), Fr(1, 64)]
    assert [gap_cbrt(w) for w in ZOOM_W] == [1, Fr(1, 16), Fr(1, 256), Fr(1, 4096)]
    # 33：h′ 公式 vs 中央差分；h′(1/(kπ)) = (−1)^{k+1}；h′(0) = 0（差商 x sin(1/x) → 0）；h′ = 1/2 的解兩法
    xs = np.array([0.31, 0.2, 0.05, -0.07, 0.013])
    num = (h33(xs + 1e-8) - h33(xs - 1e-8)) / 2e-8
    assert np.allclose(num, dh33(xs), atol=1e-5)
    for k, x in DH33_X:
        assert abs(float(dh33(x)) - (-1) ** (k + 1)) < 1e-12
    assert all(abs(float(h33(h)) / h) <= abs(h) for h in (1e-3, -1e-5, 1e-9))
    L1, L2 = level_solutions(), _level_solutions_mp()
    assert len(L1) == len(L2) and np.allclose(L1, L2, atol=1e-12), (len(L1), len(L2))
    assert len(L1) == 11, len(L1)
    for k in range(K33[0], K33[1]):                     # 每一段 [1/((k+1)π), 1/(kπ)] 恰一個解
        assert sum(1 / ((k + 1) * math.pi) < x < 1 / (k * math.pi) for x in L1) == 1, k
    # 34：Takagi：T(2⁻ⁿ) 兩法；T(1/3) 兩法；浮點 vs Fraction；自相似 T(x/2) = x/2 + T(x)/2
    for n in range(1, 30):
        assert takagi_q(Fr(1, 2 ** n), n + 5) == takagi_dyadic(n) == takagi_q(Fr(1, 2 ** n), n)
    assert abs(takagi_q(Fr(1, 3), 60) - THIRD) <= Fr(1, 2 ** 59)
    assert abs(float(takagi(np.array([1 / 3]))[0]) - 2 / 3) < 1e-12
    us = np.linspace(0, 1, 1001)
    assert np.allclose(takagi(us / 2, 45), us / 2 + takagi(us, 44) / 2, atol=1e-12)
    for q in (Fr(3, 8), Fr(5, 16), Fr(11, 32)):
        assert abs(float(takagi_q(q, 12)) - float(takagi(np.array([float(q)]))[0])) < 1e-12
    assert float(takagi(np.linspace(0, 1, 2 ** 16 + 1), 24).max()) <= 2 / 3 + 1e-12
    # 35：根兩法；交錯；最後一個根 = 平均
    for k in range(1, 6):
        assert np.allclose(droots35(k), _droots_bisect(k), atol=1e-12), k
        prev = droots35(k - 1) if k > 1 else [float(r) for r in ROOTS35]
        cur = droots35(k)
        assert len(cur) == len(prev) - 1 and all(a < c < b for a, c, b in zip(prev, cur, prev[1:])), k
    assert abs(droots35(5)[0] - float(sum(ROOTS35) / 6)) < 1e-14 and sum(ROOTS35) / 6 == Fr(1, 4)
    # 36：θ 兩法；極限
    for name in THETA_FUNS:
        for h in (0.05, 0.5, 1.0, 2.0, 3.0):
            assert abs(theta(name, h) - _theta_brent(name, h)) < 1e-9, (name, h)
    assert abs(theta("exp", 1e-4) - 0.5) < 1e-4 and abs(theta("sin", 1e-3) - 1 / math.sqrt(3)) < 1e-6
    assert f"{theta('exp', 1):.4f}" == "0.5413" and f"{theta('sin', math.pi / 2):.4f}" == "0.5607"
    # 37：f′ = t·g′；弦；尖點是 (0, 1) 裡 f′ = 0 的唯一點；f′/g′ = t ≠ 0 = 弦的「斜率」
    ts = np.linspace(-1, 2, 31)
    assert np.allclose(df512(ts), ts * dg512(ts))
    assert f512(1) - f512(0) == 0 and g512(1) - g512(0) == -1
    assert abs(dg512(T_CUSP)) < 1e-12 and abs(df512(T_CUSP)) < 1e-12
    tt = np.linspace(1e-6, 1, 1000001)
    z = df512(tt)
    assert np.sum(np.sign(z[:-1]) * np.sign(z[1:]) < 0) == 1
    for a, b in EX513:                                   # 習題 5.13：弦平行於中點的切線
        m = (a + b) / 2
        assert abs((math.sin(b) - math.sin(a)) * (-math.sin(m)) - (math.cos(b) - math.cos(a)) * math.cos(m)) < 1e-12
        assert abs((math.exp(b) - math.exp(a)) * (-math.exp(-m)) - (math.exp(-b) - math.exp(-a)) * math.exp(m)) < 1e-12
    # 38：誤差兩法；Lagrange 界 ≥ 誤差（x ≤ 1）；x = 3/2 發散
    for x in (0.5, 1.0):
        for n in LOG_N:
            assert abs(log_err(x, n) - _log_err_series(x, n)) < 1e-14 * max(1, log_err(x, n) * 1e10)
            assert log_err(x, n) <= log_bound(x, n)
    for n in LOG_N:
        assert abs(log_err(1.5, n) - abs(math.log(2.5) - float(log_taylor(1.5, n)))) < 1e-12
    assert log_err(1.5, 16) > log_err(1.5, 8) > log_err(1.5, 4)
    # 39：平均速度兩法；擺線速度從不等於 (1, 0)；圓的速度長 1
    assert np.allclose(mean_velocity(circle_p), _mean_velocity_quad(circle_v), atol=1e-10)
    assert np.allclose(mean_velocity(cycloid), _mean_velocity_quad(cycloid_v), atol=1e-10)
    assert np.allclose(mean_velocity(cycloid), [1, 0], atol=1e-15) and np.allclose(mean_velocity(circle_p), [0, 0], atol=1e-15)
    t = np.linspace(0, 2 * math.pi, 100001)
    assert np.min(np.hypot(*(cycloid_v(t) - [1, 0]).T)) > 1 - 1e-12        # 速度圓的半徑是 1，中心 (1, 0)
    assert np.allclose(np.hypot(*circle_v(t).T), 1)
    # 40：偏導數兩法；差商兩法；|Q| 的範圍
    u2, v2 = (lambda x, y: x * x - y * y), (lambda x, y: 2 * x * y)
    assert np.allclose(sq_partials(1, 1), _partials_numeric(u2, v2, 1, 1), atol=1e-6)
    assert np.allclose(_ex_partials_limit(), EX_PARTIALS, atol=1e-9)
    for th in np.linspace(0, math.pi, 37):
        assert abs(ex_quot(th) - _ex_quot_direct(th)) < 1e-12
    assert abs(ex_quot(0) - (1 + 1j)) < 1e-15 and abs(ex_quot(math.pi / 2) - (1 + 1j)) < 1e-15 and abs(ex_quot(math.pi / 4) - (0.5 + 0.5j)) < 1e-15
    for th in np.linspace(0, math.pi, 181):             # 圓：兩法（直接公式 vs 化簡後的圓）
        assert abs(ex_quot(th) - _quot_circle(th)) < 1e-14
    assert abs(ex_quot(math.pi / 2) - ex_quot(0)) < 1e-15 and abs(QUOT_RADIUS ** 2 - 0.125) < 1e-16
    A = np.abs([ex_quot(th) for th in np.linspace(0, math.pi, 100001)])
    lo, hi = quot_abs_range()
    assert abs(A.min() - lo) < 1e-9 and abs(A.max() - hi) < 1e-12
    sg = check_sage()
    if sg:
        S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        print("deriv_forms：Sage 對照", len(S["values"]), "項一致（" + S["sage"] + "）")
    else:
        print("deriv_forms：找不到 Sage 結果，只做了本機的兩法核對（Sage 未對照）")
    print("deriv_forms：全部驗證通過")


if __name__ == "__main__":
    check()
