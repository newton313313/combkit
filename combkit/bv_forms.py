"""
bv_forms.py —— apostolart 第五批（Apostol《Mathematical Analysis》2e 第 6 章「有界變差函數與可求長曲線」）10 張平面作品（41–50）的數學。
純 Python＋numpy、scipy；附 check()，每個圖上的數字都用第二種獨立算法核對。
43 張的 x cos(π/(2x))、x² cos(1/x) 借用 combkit 的 bounded_variation（= apostol_ma 的 codes/utils/ma_bv.py，已和 Sage 對照）。

    lev41(d)、jump41(d)、dyadics41(L)、J41(x)、f41(x)、f41_left(d)、S41_M、s41_count(m)     41  遞增函數的跳躍：x + J(x)，J 在 k/2ʲ（k 奇）跳 3⁻ʲ（定理 6.1、6.2；函數是書外）
    T6(x)、A42、B42、part42(k)、sigma42(k)、V42                                         42  細分只會變大：T₆ 在 [−9/10, 1] 的二分分割和 → V（定義 6.4、6.8、習題 6.3 的方法）
    xcos、HARM43、harm43(n)、x2cos、X2COS_V、x2cos_V_from(eps)                           43  連續但不是 BV：x cos(π/(2x)) 的分割和 = Hₙ；x² cos(1/x) 的 V ≈ 0.9312 ≤ 3（§6.3 例 1、2）
    f44、CRIT44、V44(x)、D44、p44、n44、V44_TOTAL                                        44  兩個遞增函數之差：sin x + ½ sin 3x = V − (V − f)（定理 6.12、6.13、習題 6.7）
    f45、f45_left、JUMPS45、V45(a, b)、V45_TOTAL、C45                                    45  可加性與跳躍：V(0, c) + V(c, 4) = 19/2；V 只在 f 跳的地方跳（定理 6.11、6.14）
    hypo46(t)、M46、poly46(m)、L46、VX46、VY46                                           46  內接折線爬到弧長：五尖點內擺線，L = 32（定義 6.16、定理 6.17；曲線是書外）
    koch47(k)、LEN47                                                                     47  Koch 雪花：內接折線長 3(4/3)ᵏ → ∞，不可求長（定義 6.16；Koch 是書外）
    card48(t)、s48(t)、s48_inv(s)、L48、N48                                               48  弧長參數：心臟線 s(t) = 4 sin(t/2)（t ≤ π），等分 t 與等分 s（定理 6.19、習題 6.9）
    f49、df49、A49、CRIT49、V49                                                          49  |f′| ≤ A ⇒ Σ|Δf| ≤ A(b − a)：sin x + ½ sin 2x + ⅓ sin 3x，V = 16√2/3 − √3 ≤ 6π（定理 6.6、習題 6.2(a)）
    W50、MIDS50、shape50(i)、perim50(i)、PERIM0                                          50  對稱化：同一個寬度 sin x 的四個區域，對稱化後都是同一個 S₀，周長只會變短（習題 6.10）

和 SageMath 10.9 對照的數字在 sage_check/bv_forms_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit import bounded_variation as BV  # noqa: E402   x cos(π/(2x))、x² cos(1/x)、Hₙ（apostol_ma 的 ma_bv）

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "bv_forms_sage.json"
PI = math.pi


def var_sum(f, P):
    return sum(abs(f(b) - f(a)) for a, b in zip(P, P[1:]))


def dense_var(f, a, b, n=200001):
    """細格點上的 Σ|Δf|（第二法；分段單調時隨 n 增加趨近 V）。"""
    x = np.linspace(a, b, n)
    try:
        y = np.asarray(f(x), float)
        assert y.shape == x.shape
    except (TypeError, ValueError, AssertionError):
        y = np.array([f(v) for v in x])
    return float(np.sum(np.abs(np.diff(y))))


# ============================================================== 41 遞增函數的跳躍（定理 6.1、6.2）
# f(x) = x + J(x)，J 在每個二進分數 d = k/2ʲ（k 奇、0 < d < 1）跳 3⁻ʲ（右連續）。第 j 層有 2^{j−1} 個點，跳躍總和 Σ 2^{j−1}/3ʲ = 1。
LEV41 = 5                                   # 圖上畫出橫帶的層數（31 個跳）
S41_M = [4, 10, 28, 82]                     # S_m = {跳 > 1/m}：1, 3, 7, 15 個


def lev41(d):
    d = Fr(d)
    q = d.denominator
    assert q & (q - 1) == 0 and 0 < d < 1, d
    return q.bit_length() - 1


def jump41(d):
    return Fr(1, 3 ** lev41(d))


def dyadics41(L):
    return sorted(Fr(k, 2 ** j) for j in range(1, L + 1) for k in range(1, 2 ** j, 2))


def J41(x, depth=90):
    """x 是二進分數（Fraction）時給精確值：前 L 層逐層數，第 L 層以後的尾巴 = x (2/3)^L；其他 x 給浮點（加到第 depth 層）。"""
    if isinstance(x, Fr) and (x.denominator & (x.denominator - 1)) == 0:
        if x <= 0:
            return Fr(0)
        if x >= 1:
            return Fr(1)
        L = x.denominator.bit_length() - 1
        s = sum(Fr(1, 3 ** j) * ((x * 2 ** j + 1) // 2) for j in range(1, L + 1))
        return s + x * Fr(2, 3) ** L
    x = float(x)
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    return sum(3.0 ** -j * math.floor((x * 2 ** j + 1) / 2) for j in range(1, depth + 1))


def f41(x):
    return x + J41(x)


def f41_left(d):
    return f41(Fr(d)) - jump41(d)


def s41_count(m):
    """|S_m|：3ʲ < m 的層的點數和（公式）。"""
    return sum(2 ** (j - 1) for j in range(1, 40) if 3 ** j < m)


def _s41_enum(m, L=10):
    return sum(1 for d in dyadics41(L) if jump41(d) > Fr(1, m))


def _J41_brute(x, depth=60):
    """逐點加：所有 ≤ x 的 k/2ʲ（j ≤ depth）的跳（只對小分母的 x 用；Fraction 精確到第 depth 層）。"""
    x = Fr(x)
    tot = Fr(0)
    for j in range(1, 16):
        tot += Fr(1, 3 ** j) * sum(1 for k in range(1, 2 ** j, 2) if Fr(k, 2 ** j) <= x)
    return tot, Fr(2, 3) ** 15          # 第 16 層以後最多 (2/3)^15


def graph41(L=10):
    """畫圖用：第 L 層的二進分數切成小段，每段 (a, f(a)) → (b, f(b−))（段內更細的跳都小於 3^{−L−1}）。"""
    pts = [Fr(0)] + dyadics41(L) + [Fr(1)]
    segs = []
    for a, b in zip(pts, pts[1:]):
        fb = f41(b) - (jump41(b) if b < 1 else 0)
        segs.append(((float(a), float(f41(a))), (float(b), float(fb))))
    return segs


# ============================================================== 42 細分只會變大（定義 6.4、6.8；習題 6.3）
A42, B42 = Fr(-9, 10), Fr(1)
K42 = list(range(8))                        # P_k：[A, B] 切成 2ᵏ 等分（P_k ⊂ P_{k+1}）


def T6(x):
    return 32 * x ** 6 - 48 * x ** 4 + 18 * x ** 2 - 1


def dT6(x):
    return 192 * x ** 5 - 192 * x ** 3 + 36 * x


def part42(k):
    return [A42 + (B42 - A42) * Fr(i, 2 ** k) for i in range(2 ** k + 1)]


def sigma42(k):
    return var_sum(T6, part42(k))


CRIT42 = [math.cos(j * PI / 6) for j in range(5, 0, -1)]   # T₆′ 在 (−9/10, 1) 的零點：cos(jπ/6)，T₆ = ±1
V42 = 1 + T6(A42) + 10                                    # 第一段從 T₆(−9/10) 降到 −1，之後五段各走 2（精確有理數）


def _V42_roots():
    r = sorted(z.real for z in np.roots([192, 0, -192, 0, 36, 0]) if abs(z.imag) < 1e-12 and float(A42) < z.real < 1)
    return var_sum(lambda x: T6(x), [float(A42)] + r + [1.0]), r


# ============================================================== 43 連續卻不是 BV（§6.3 例 1、例 2）
HARM43 = [1, 2, 3, 5, 10, 100, 1000]
xcos = BV.xcos
x2cos = BV.x2cos


def harm43(n):
    return BV.H(n)


X2COS_V = BV.x2cos_variation()[0]           # x² cos(1/x) 在 [0, 1] 的總變差 ≈ 0.9312（書外的數值；書上只說 ≤ 3）


def _x2cos_crit(U=1100.0):
    """f′(x) = sin(1/x) + 2x cos(1/x) 的零點，x = 1/u，1 < u < U（由大到小的 x）。"""
    g = lambda u: math.sin(u) + 2 / u * math.cos(u)
    us = np.arange(1.0, U, 0.05)
    gv = np.sin(us) + 2 / us * np.cos(us)
    return [1 / brentq(g, a, b) for a, b, fa, fb in zip(us, us[1:], gv, gv[1:]) if fa * fb < 0]


_X2C = _x2cos_crit()


def x2cos_V_from(eps):
    """x² cos(1/x) 在 [eps, 1] 的總變差（在 f′ 的零點切開）；eps ≥ 1/1100。"""
    assert eps >= 1 / 1099
    P = [eps] + sorted(c for c in _X2C if eps < c < 1) + [1.0]
    return var_sum(x2cos, P)


# ============================================================== 44 兩個遞增函數之差（定理 6.12、6.13、習題 6.7）
# f = sin x + ½ sin 3x = (5/2)s − 2s³（s = sin x）；f′ = cos x (6 cos²x − 7/2)：零點 cos x = 0、cos²x = 7/12。
M44 = 5 * math.sqrt(15) / 18                # 最大值 (5/3)√(5/12)
V44_TOTAL = 20 * math.sqrt(15) / 9 - 2      # = 8 M − 2


def f44(x):
    return np.sin(x) + 0.5 * np.sin(3 * x)


_c44 = math.acos(math.sqrt(7 / 12))
CRIT44 = sorted([_c44, PI / 2, PI - _c44, PI + _c44, 3 * PI / 2, 2 * PI - _c44])


def V44(x):
    x = float(x)
    return var_sum(lambda t: float(f44(t)), [0.0] + [c for c in CRIT44 if c < x] + [x]) if x > 0 else 0.0


def D44(x):
    return V44(x) - float(f44(x))


def p44(x):
    return (V44(x) + float(f44(x))) / 2


def n44(x):
    return (V44(x) - float(f44(x))) / 2


Q44 = [k * PI / 2 for k in range(5)]        # 表上的四分點


# ============================================================== 45 可加性與跳躍（定理 6.11、6.14）
# f(x) = cos πx + ½·[x ≥ 3/2] − [x ≥ 5/2]（右連續）在 [0, 4]；每個 [k, k + 1] 上單調。
JUMPS45 = [(Fr(3, 2), Fr(1, 2)), (Fr(5, 2), Fr(-1))]
C45 = [Fr(k, 4) for k in range(1, 16)]
V45_TOTAL = Fr(19, 2)


def f45(x):
    x = float(x)
    return math.cos(PI * x) + (0.5 if x >= 1.5 else 0.0) - (1.0 if x >= 2.5 else 0.0)


def f45_left(x):
    x = float(x)
    return math.cos(PI * x) + (0.5 if x > 1.5 else 0.0) - (1.0 if x > 2.5 else 0.0)


def V45(a, b):
    """f 在每個 [k, k+1] 上單調（跳躍的方向和 cos πx 一致），所以 V(a, b) = 在整數點切開的 Σ|Δf|。"""
    a, b = float(a), float(b)
    P = [a] + [float(k) for k in range(5) if a < k < b] + [b]
    return var_sum(f45, P) if b > a else 0.0


def V45_left(x):
    """V(x−)：左極限（在跳點等於 V(x) − |跳|）。"""
    x = float(x)
    return V45(0, x) - sum(abs(float(j)) for d, j in JUMPS45 if float(d) == x)


def _V45_dense(a, b, n=400001):
    """細格點（加進跳點的左側一點點）上的 Σ|Δf|。"""
    x = np.linspace(float(a), float(b), n)
    extra = [float(d) - 1e-12 for d, _ in JUMPS45 if float(a) < float(d) <= float(b)]
    x = np.sort(np.r_[x, extra])
    y = np.array([f45(v) for v in x])
    return float(np.sum(np.abs(np.diff(y))))


# ============================================================== 46 內接折線爬到弧長（定義 6.16、定理 6.17）
# 五尖點內擺線（R = 5、r = 1）：x = 4 cos t + cos 4t、y = 4 sin t − sin 4t，t ∈ [0, 2π]；‖f′‖ = 8|sin(5t/2)|，L = 32。
M46 = [5, 10, 20, 40, 80]
L46 = 32.0


def hypo46(t):
    t = np.asarray(t, float)
    return np.c_[4 * np.cos(t) + np.cos(4 * t), 4 * np.sin(t) - np.sin(4 * t)]


def poly46(m):
    P = hypo46(np.linspace(0, 2 * PI, m + 1))
    return float(np.sum(np.hypot(*np.diff(P, axis=0).T)))


_CX46 = sorted([2 * PI * j / 5 for j in range(6)] + [PI / 3, PI, 5 * PI / 3])     # x′ = −8 sin(5t/2) cos(3t/2)
_CY46 = sorted([2 * PI * j / 5 for j in range(6)] + [2 * PI / 3, 4 * PI / 3])     # y′ = 8 sin(5t/2) sin(3t/2)
VX46 = var_sum(lambda t: float(hypo46([t])[0, 0]), _CX46)
VY46 = var_sum(lambda t: float(hypo46([t])[0, 1]), _CY46)


# ============================================================== 47 Koch 雪花（定義 6.16：不可求長；Koch 是書外）
K47 = list(range(6))                        # 畫第 0–5 層
LEN47 = [3 * Fr(4, 3) ** k for k in range(8)]


def koch47(k):
    """第 k 層的頂點（複數，閉合：最後一點 = 第一點）。邊長 1 的正三角形、中心在原點、往外長。"""
    w = complex(math.cos(PI / 3), math.sin(PI / 3))       # 頂點順時針走，往外凸 = 往行進方向的左邊轉 60°
    r = 1 / math.sqrt(3)
    V = [r * complex(math.cos(PI / 2 - 2 * PI * i / 3), math.sin(PI / 2 - 2 * PI * i / 3)) for i in range(3)]
    V.append(V[0])
    for _ in range(k):
        out = []
        for a, b in zip(V, V[1:]):
            d = (b - a) / 3
            p, q = a + d, a + 2 * d
            out += [a, p, p + d * w, q]
        out.append(V[-1])
        V = out
    return np.array(V)


def _koch_len(k):
    V = koch47(k)
    return float(np.sum(np.abs(np.diff(V))))


# ============================================================== 48 弧長參數（定理 6.19、習題 6.9）
# 心臟線 r = 1 + cos t：c(t) = (1 + cos t)(cos t, sin t)，‖c′‖ = 2|cos(t/2)|；t = π 是尖點（速度 0，但只在一點）。
L48 = 8.0
N48 = 24


def card48(t):
    t = np.asarray(t, float)
    r = 1 + np.cos(t)
    return np.c_[r * np.cos(t), r * np.sin(t)]


def s48(t):
    t = float(t)
    return 4 * math.sin(t / 2) if t <= PI else 8 - 4 * math.sin(t / 2)


def s48_inv(s):
    s = float(s)
    return 2 * math.asin(min(1.0, s / 4)) if s <= 4 else 2 * PI - 2 * math.asin(min(1.0, (8 - s) / 4))


def _s48_quad(t):
    return quad(lambda u: 2 * abs(math.cos(u / 2)), 0, t, points=[PI] if t > PI else None, epsabs=1e-13, epsrel=1e-13)[0]


T_EQ48 = [2 * PI * j / N48 for j in range(N48)]
T_ARC48 = [s48_inv(L48 * j / N48) for j in range(N48)]


# ============================================================== 49 |f′| ≤ A ⇒ 有界變差（定理 6.6、習題 6.2(a)）
# f = sin x + ½ sin 2x + ⅓ sin 3x 在 [0, 2π]：f′ = cos x + cos 2x + cos 3x = cos 2x (1 + 2 cos x)，|f′| ≤ 3 = f′(0)。
A49 = 3.0
CRIT49 = sorted([PI / 4, 3 * PI / 4, 5 * PI / 4, 7 * PI / 4, 2 * PI / 3, 4 * PI / 3])
V49 = 16 * math.sqrt(2) / 3 - math.sqrt(3)
BOUND49 = A49 * 2 * PI
X49 = [PI * k / 4 for k in range(1, 8)]     # 圖上的「雙錐」放在 π/4, …, 7π/4


def f49(x):
    return np.sin(x) + np.sin(2 * x) / 2 + np.sin(3 * x) / 3


def df49(x):
    return np.cos(x) + np.cos(2 * x) + np.cos(3 * x)


def V49_crit():
    return var_sum(lambda t: float(f49(t)), [0.0] + CRIT49 + [2 * PI])


P49 = [2 * PI * k / 8 for k in range(9)]   # 八等分的分割（圖上的灰色折線）


def sigma49():
    return var_sum(lambda t: float(f49(t)), P49)


# ============================================================== 50 對稱化（習題 6.10）
# 寬度 w(x) = g − f = sin x 固定，中線 m(x) = (f + g)/2 不同：f = m − w/2、g = m + w/2。對稱化 S₀ 只看 w：|y| ≤ w/2。
MIDS50 = [
    ("1+\\tfrac12\\sin x", lambda x: 1 + 0.5 * np.sin(x), lambda x: 0.5 * np.cos(x)),                                   # f = 1、g = 1 + sin x
    ("1.1+\\tfrac12\\sin x+0.45\\sin 2x", lambda x: 1.1 + 0.5 * np.sin(x) + 0.45 * np.sin(2 * x), lambda x: 0.5 * np.cos(x) + 0.9 * np.cos(2 * x)),
    ("1.4+0.35\\sin 3x", lambda x: 1.4 + 0.35 * np.sin(3 * x), lambda x: 1.05 * np.cos(3 * x)),
    ("1.5-0.6\\sin x", lambda x: 1.5 - 0.6 * np.sin(x), lambda x: -0.6 * np.cos(x)),
]


def W50(x):
    return np.sin(x)


def shape50(i, n=400):
    """第 i 個區域的 (x, f, g)。"""
    _, m, _ = MIDS50[i]
    x = np.linspace(0, PI, n)
    return x, m(x) - W50(x) / 2, m(x) + W50(x) / 2


def perim50(i):
    """Γ 的長度 = ∫√(1 + f′²) + ∫√(1 + g′²)（f、g 光滑，習題 7.21 的公式）。"""
    _, _, dm = MIDS50[i]
    lf = quad(lambda x: math.sqrt(1 + (dm(x) - math.cos(x) / 2) ** 2), 0, PI, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    lg = quad(lambda x: math.sqrt(1 + (dm(x) + math.cos(x) / 2) ** 2), 0, PI, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    return lf + lg


PERIM0 = 2 * quad(lambda x: math.sqrt(1 + math.cos(x) ** 2 / 4), 0, PI, epsabs=1e-13, epsrel=1e-13)[0]


def _perim_poly(i, n=200001):
    x, f, g = shape50(i, n)
    return float(np.sum(np.hypot(np.diff(x), np.diff(f))) + np.sum(np.hypot(np.diff(x), np.diff(g))))


# ============================================================== Sage 對照與 check()
def sage_values():
    """和 sage_check/bv_forms_sage.py 同樣的數字，由本模組算。"""
    return {
        "jump_total41": "1",
        "f41_half": [str(f41(Fr(1, 2))), str(f41_left(Fr(1, 2)))],
        "s41_counts": [s41_count(m) for m in S41_M],
        "sigma42": [str(sigma42(k)) for k in K42],
        "V42": str(V42),
        "harm43": [str(harm43(n)) for n in HARM43[:5]] + [round(float(harm43(n)), 12) for n in HARM43[5:]],
        "x2cos_V": round(X2COS_V, 9),
        "V44": [round(V44(x), 12) for x in Q44[1:]],
        "V44_total": round(V44_TOTAL, 13),
        "V45_split": [[round(V45(0, c), 12), round(V45(c, 4), 12)] for c in C45],
        "V45_total": str(V45_TOTAL),
        "L46": 32.0,
        "poly46": [round(poly46(m), 12) for m in M46],
        "V46": [round(VX46, 12), round(VY46, 12)],
        "koch47": [str(LEN47[k]) for k in K47],
        "s48": [round(s48(t), 13) for t in (PI / 2, PI, 3 * PI / 2, 2 * PI)],
        "t_arc48": [round(s48_inv(L48 * j / 8), 13) for j in range(9)],
        "V49": round(V49, 13),
        "maxdf49": 3.0,
        "perim50": [round(perim50(i), 10) for i in range(len(MIDS50))] + [round(PERIM0, 10)],
    }


SAGE_TOL = {"x2cos_V": 1e-6,       # Sage 切到 u < 4000 再加尾巴 2/(πU)；本模組（BV）切到 20000
            "V45_split": 1e-8, "V46": 1e-8, "perim50": 1e-8}   # Sage 用 numerical_integral（分段）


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
        assert len(fv) == len(fm), (k, v, m)
        for a, b in zip(fv, fm):
            if isinstance(a, float) or isinstance(b, float):
                assert abs(float(a) - float(b)) <= SAGE_TOL.get(k, 1e-9) * max(1.0, abs(float(a))), (k, a, b)
            else:
                assert a == b, (k, a, b)
    assert set(S) == set(M), set(S) ^ set(M)
    return True


def check():
    # 41：J 兩法（公式 vs 逐點加）；跳躍總和；S_m 兩法；f(1) − f(0) = 2
    for x in (Fr(1, 2), Fr(1, 4), Fr(3, 8), Fr(5, 16), Fr(11, 16), Fr(1, 32)):
        b, err = _J41_brute(x)
        assert 0 <= J41(x) - b <= err, x
        assert abs(J41(float(x)) - float(J41(x))) < 1e-12
    assert f41(Fr(0)) == 0 and f41(Fr(1)) == 2
    assert sum(Fr(2 ** (j - 1), 3 ** j) for j in range(1, 60)) == 1 - Fr(2, 3) ** 59
    assert f41(Fr(1, 2)) == Fr(7, 6) and f41_left(Fr(1, 2)) == Fr(5, 6)
    assert [s41_count(m) for m in S41_M] == [_s41_enum(m) for m in S41_M] == [1, 3, 7, 15]
    assert all(s41_count(m) <= 2 * m for m in S41_M)                 # 定理 6.2 的證明：(n − 1)/m ≤ f(b) − f(a) = 2
    D = dyadics41(LEV41)
    assert len(D) == 31
    iv = sorted((f41_left(d), f41(d)) for d in D)                    # 定理 6.1：y 軸上的跳躍區間兩兩不相交
    assert all(b1 < a2 for (_, b1), (a2, _) in zip(iv, iv[1:]))
    assert sum(jump41(d) for d in D) == 1 - Fr(2, 3) ** LEV41 <= f41(Fr(1)) - f41(Fr(0))
    # 42：分割和只升不降（巢狀分割）；V 兩法（精確 vs numpy 的根 vs 細格點）
    s = [sigma42(k) for k in K42]
    assert all(a < b for a, b in zip(s, s[1:])) and s[-1] < V42
    assert all(set(part42(k)) <= set(part42(k + 1)) for k in K42[:-1])
    vr, r = _V42_roots()
    assert np.allclose(r, CRIT42, atol=1e-12) and abs(vr - float(V42)) < 1e-12
    assert abs(dense_var(lambda x: T6(x), float(A42), 1.0, 400001) - float(V42)) < 1e-8
    assert V42 == Fr(157708, 15625)
    # 43：Hₙ 兩法（BV.H vs 分割 {0, 1/(2n), …, 1} 上直接加）；x² cos(1/x) 的 V 兩法（BV 內部）；≤ 3
    for n in HARM43[:5]:
        assert harm43(n) == BV.harmonic_sum(n)[0]
    assert harm43(100) == sum(Fr(1, k) for k in range(1, 101))
    p, q = BV.x2cos_variation()
    assert abs(p - q) < 1e-9 and abs(X2COS_V - 0.9312025) < 1e-6 and X2COS_V <= 3
    for eps in (0.5, 0.1, 0.02):
        assert abs(x2cos_V_from(eps) - dense_var(x2cos, eps, 1.0, 400001)) < 1e-7, eps
    assert x2cos_V_from(1 / 1000) < X2COS_V < x2cos_V_from(1 / 1000) + 1e-3
    # 44：V 兩法（臨界點 vs 細格點）；V、D、p、n 遞增；V_total 公式
    assert abs(V44(2 * PI) - V44_TOTAL) < 1e-12 and abs(max(f44(np.linspace(0, PI, 200001))) - M44) < 1e-9
    for x in Q44[1:]:
        assert abs(V44(x) - dense_var(f44, 0, x, 400001)) < 1e-7, x
    xs = np.linspace(0, 2 * PI, 2001)
    for F in (V44, D44, p44, n44):
        v = np.array([F(x) for x in xs])
        assert np.all(np.diff(v) >= -1e-12), F.__name__
    assert abs(p44(2 * PI) - V44_TOTAL / 2) < 1e-12 and abs(n44(2 * PI) - V44_TOTAL / 2) < 1e-12
    # 45：可加性（每個 c 的兩段和 = 19/2）；V 兩法；V 在跳點跳 |跳|，別處連續
    for c in C45:
        assert abs(V45(0, c) + V45(c, 4) - 9.5) < 1e-12, c
    for a, b in ((0, 4), (0, 1.5), (1.25, 2.75), (2.5, 4), (0.3, 3.1)):
        assert abs(V45(a, b) - _V45_dense(a, b)) < 1e-6, (a, b)
    assert abs(V45(0, 4) - float(V45_TOTAL)) < 1e-12
    for d, j in JUMPS45:
        assert abs((V45(0, d) - V45(0, float(d) - 1e-9)) - abs(float(j))) < 1e-7
        assert abs((f45(d) - f45_left(d)) - float(j)) < 1e-15
    for x in (0.5, 1.0, 2.0, 3.3):
        assert abs(V45(0, x + 1e-9) - V45(0, x - 1e-9)) < 1e-7
    # 46：弧長兩法（∫‖f′‖ 公式 vs quad vs 細折線）；內接折線遞增 → L；定理 6.17 的不等式
    lq = quad(lambda t: 8 * abs(math.sin(2.5 * t)), 0, 2 * PI, points=[2 * PI * j / 5 for j in range(1, 5)], epsabs=1e-13)[0]
    assert abs(lq - L46) < 1e-10
    P = hypo46(np.linspace(0, 2 * PI, 400001))
    assert abs(float(np.sum(np.hypot(*np.diff(P, axis=0).T))) - L46) < 1e-6
    pl = [poly46(m) for m in M46]
    assert all(a < b for a, b in zip(pl, pl[1:])) and pl[-1] < L46
    assert abs(pl[0] - 50 * math.sin(PI / 5)) < 1e-12                 # 五個尖點連成正五邊形（半徑 5）
    assert abs(VX46 - float(np.sum(np.abs(np.diff(P[:, 0]))))) < 1e-6 and abs(VY46 - float(np.sum(np.abs(np.diff(P[:, 1]))))) < 1e-6
    assert max(VX46, VY46) <= L46 <= VX46 + VY46
    # 47：Koch 長度兩法（3(4/3)ᵏ vs 座標）；每層的頂點是下一層的頂點（內接）
    for k in K47:
        assert abs(_koch_len(k) - float(LEN47[k])) < 1e-9 * float(LEN47[k])
        if k < K47[-1]:
            assert np.allclose(koch47(k), koch47(k + 1)[::4], atol=1e-12)
    V5 = koch47(5)
    assert len(V5) == 3 * 4 ** 5 + 1 and abs(V5[0] - V5[-1]) < 1e-12
    # 48：s(t) 公式 vs quad；s⁻¹ 兩法（公式 vs brentq）；等分 s 的點在曲線上的弧長間距 = L/N（細折線）
    for t in (0.3, PI / 2, PI, 4.0, 2 * PI):
        assert abs(s48(t) - _s48_quad(t)) < 1e-10, t
    for j in range(N48 + 1):
        s = L48 * j / N48
        tb = brentq(lambda t: s48(t) - s, 0, 2 * PI) if 0 < s < L48 else (0.0 if s == 0 else 2 * PI)
        assert abs(s48_inv(s) - tb) < 1e-9, j
    t = np.linspace(0, 2 * PI, 400001)
    C = card48(t)
    cum = np.r_[0, np.cumsum(np.hypot(*np.diff(C, axis=0).T))]
    assert abs(cum[-1] - L48) < 1e-6
    for j in range(1, N48):
        assert abs(np.interp(T_ARC48[j], t, cum) - L48 * j / N48) < 1e-5
    # 49：|f′| ≤ 3（格點）；V 兩法（臨界點 vs 細格點）；V ≤ A(b − a)；f′ 的分解
    xx = np.linspace(0, 2 * PI, 400001)
    assert np.max(np.abs(df49(xx))) <= 3 + 1e-12 and abs(df49(0.0) - 3) < 1e-15
    assert np.allclose(df49(xx), np.cos(2 * xx) * (1 + 2 * np.cos(xx)), atol=1e-12)
    assert abs(V49_crit() - V49) < 1e-12 and abs(dense_var(f49, 0, 2 * PI, 400001) - V49) < 1e-8 and V49 <= BOUND49
    for c in CRIT49:
        assert abs(df49(c)) < 1e-12
    s8 = sigma49()
    assert s8 <= V49 and abs(s8 - (8 * math.sqrt(2) / 3 + 2)) < 1e-12        # 八等分：4 f(π/4) = 4(2√2/3 + 1/2)
    # 50：周長兩法（∫ vs 細折線）；Γ₀ ≤ 每個 Γ；f > 0、f(0) = g(0)、f(π) = g(π)
    for i in range(len(MIDS50)):
        assert abs(perim50(i) - _perim_poly(i)) < 1e-7, i
        x, f, g = shape50(i, 20001)
        assert f[1:-1].min() > 0 and np.all(g[1:-1] > f[1:-1]) and abs(g[0] - f[0]) < 1e-12 and abs(g[-1] - f[-1]) < 1e-12
        assert PERIM0 <= perim50(i)
    x = np.linspace(0, PI, 200001)
    assert abs(PERIM0 - 2 * float(np.sum(np.hypot(np.diff(x), np.diff(np.sin(x) / 2))))) < 1e-7
    assert abs(perim50(0) - (PI + quad(lambda x: math.sqrt(1 + math.cos(x) ** 2), 0, PI)[0])) < 1e-10   # f = 1、g = 1 + sin x
    sg = check_sage()
    if sg:
        S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        print("bv_forms：Sage 對照", len(S["values"]), "項一致（" + S["sage"] + "）")
    else:
        print("bv_forms：找不到 Sage 結果，只做了本機的兩法核對（Sage 未對照）")
    print("bv_forms：全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
