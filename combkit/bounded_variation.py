"""
bounded_variation.py（由 apostol_ma 的 codes\\utils\\ma_bv.py 同步）—— Apostol《Mathematical Analysis》第 6 章 Functions of Bounded Variation and Rectifiable Curves 的數學（場景記作 BV：from combkit import bounded_variation as BV）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、numpy、scipy；
check() 的第二法用 sympy、細分割或另一種算法；每個數字兩種獨立算法；最後讀 sage_check\\ma_bv_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    var_sum(f, P)：Σ|Δf_k|（分割 P 上的變差和；P 的元素是 Fraction 時 f 也要回傳 Fraction 才是精確值）
    poly_len(X, Y, ts)：內接折線長 Λ_f(P) = Σ‖f(t_k) − f(t_{k−1})‖
    var_by_crit(f, a, b, crit)：分段單調時的總變差 = 臨界點分段的 Σ|Δf|（習題 6.3 的方法）

一、單調函數的跳躍（§6.1–6.2，A601）
    jumpy(x) = x + J(x)，J 在 x_k = 1 − 2^{−k}（k = 1, 2, …）跳 2^{−k}（右連續；非書上）：f(0) = 0、f(1) = 2；跳躍總和 1 ≤ f(1) − f(0) = 2
    R601：定理 6.1 的例子 P = {0, 3/10, 1/2, 3/4, 7/8, 1}：內點的跳躍 0, 1/2, 1/4, 1/8，和 7/8 ≤ 2；y_k 取中點，f(y_{n−1}) − f(y_0) 夾在中間
          定理 6.2 的 S_m（跳躍 > 1/m 的點）：m = 3, 5, 9, 17 → 1, 2, 3, 4 個點；上界 (n − 1)/m ≤ 2 ⇒ 個數 ≤ 2m
          RATS：(0, 1) 的有理數照分母排（1/2, 1/3, 2/3, 1/4, 3/4, …），rat_stair(x, N) = Σ_{q_n ≤ x, n ≤ N} 2^{−n}：在每個有理數都不連續的遞增函數（非書上）
二、有界變差（§6.3，A602）
    R602：sin 在 [0, 2π]：分割 {0, 2π} → 0、{0, π, 2π} → 0、{0, π/2, 2π} → 2、{0, 2π/3, 4π/3, 2π} → 2√3、{0, π/2, π, 3π/2, 2π} → 4（細分只會變大）
          定理 6.5：x² 在 [0, 1] 任何分割都是 1；定理 6.6：|sin'| ≤ 1 ⇒ Σ ≤ 2π；定理 6.7：|f(x)| ≤ |f(a)| + M
          例 1：xcos(x) = x cos(π/(2x))：分割 {0, 1/(2n), …, 1/2, 1} 的和 = H_n = 1 + 1/2 + … + 1/n：n = 1, 2, 3, 5, 10, 100 → 1, 3/2, 11/6, 137/60, 2.9290, 5.1874
          例 2：x² cos(1/x)：f'(x) = sin(1/x) + 2x cos(1/x)，|f'| ≤ 3 ⇒ V ≤ 3（非書上的數值：V ≈ 0.9312）；例 3：x^{1/3} 單調但 f' → +∞
    BV_ROWS、BV_COLS、BV_BOARD[(row, col)] = (state, 理由 TeX)、BV_STAGES：「有界變差嗎」記分板（主線，非書上）
三、總變差與四則（§6.4–6.5，A603）
    R603：習題 6.3 的方法：x³ − 3x 在 [−2, 2]：臨界點 ±1，值 −2, 2, −2, 2 ⇒ V = 12；V(−2, 0) = 6、V(0, 2) = 6（定理 6.11）
          加點只會變大：P = {−2, −1/2, 2} → 4，加 c = 0 → 27/4
          定理 6.9：f = sin、g = cos 在 [0, 2π]：V_f = V_g = 4，V_{f+g} = V_{f−g} = 4√2 ≤ 8，V_{fg} = 4 ≤ A·V_f + B·V_g = 8
          定理 6.10：f = 2 + sin x，m = 1：V_f = 4，V_{1/f} = 4/3 ≤ V_f/m² = 4；反例 1/x 在 (0, 1] 無界（定理 6.7）
四、V(x)、遞增函數之差、連續性（§6.6–6.8，A604）
    sin_V(x)：sin 在 [0, x] 的總變差；R604：x = 0, π/2, π, 3π/2, 2π：V = 0, 1, 2, 3, 4；D = V − f = 0, 0, 2, 4, 4（遞增）
          習題 6.7：p = (V + f − f(a))/2 = 0, 1, 1, 1, 2；n = (V − f + f(a))/2 = 0, 0, 1, 2, 2；f = f(a) + p − n
          定理 6.14：jump_sin(x) = sin x（x < π）、sin x − 1（x ≥ π）：V(π−) = 2、V(π) = 3、V(2π) = 5；V 只在 π 跳，跳 1 = |f 的跳|
五、曲線與可求長（§6.9–6.10，A605）
    R605：單位圓 e^{2πit}：內接正 n 邊形長 2n sin(π/n)：n = 3, 4, 6, 12, 48 → 3√3, 4√2, 6, 6.2117, 6.2787 → 2π
          定理 6.17：cos 2πt、sin 2πt 在 [0, 1] 的變差都是 4：4 ≤ 2π ≤ 8
          LOOP：(t² − 1, t³ − t)，t ∈ [−3/2, 3/2]（自交於原點，t = ±1；仿圖 6.1，非書上）：L ≈ 7.2378；
                m 等分的折線 3, 6, 12, 24, 96 → 6.7708, 7.0854, 7.1978, 7.2278, 7.2372；V_x = 9/2、V_y = 15/4 + 8√3/9 ≈ 5.2896：5.29 ≤ 7.24 ≤ 9.79
          x cos(π/(2x)) 的圖形 (t, f(t))：Λ(P) ≥ Σ|Δf| = H_n → 不可求長
六、弧長的可加性、參數變換（§6.11–6.12，A606）
    R606：圓弧可加：Λ(0, 1/4) + Λ(1/4, 1) = π/2 + 3π/2 = 2π；停頓的路徑 pause_path：s(1) = π、s(2) = π、s(3) = 2π（s 在 [1, 2] 不嚴格遞增）
          習題 6.8：e^{2πit} 在 [0, 1] 與 [0, 2]：圖形相同、長度 2π 與 4π，不等價
          CUSP：(t², t³)，t ∈ [0, 1]：s(t) = ((4 + 9t²)^{3/2} − 8)/27，L = (13√13 − 8)/27 ≈ 1.4397；s⁻¹(kL/4)（k = 0..4）＝弧長參數的等分點
          習題 6.10（對稱化）：f = 1、g = 1 + sin x 在 [0, π]：Γ 長 π + ∫√(1 + cos²x) ≈ 6.9618；Γ₀ 長 2∫√(1 + cos²x/4) ≈ 6.6592 ≤ Γ
七、card_values(code)（A601–A606）、check()
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi


def var_sum(f, P):
    return sum(abs(f(b) - f(a)) for a, b in zip(P, P[1:]))


def poly_len(X, Y, ts):
    return sum(math.hypot(X(b) - X(a), Y(b) - Y(a)) for a, b in zip(ts, ts[1:]))


def var_by_crit(f, a, b, crit):
    return var_sum(f, [a] + sorted(c for c in crit if a < c < b) + [b])


# =============================================================================
# 一、單調函數的跳躍（A601）
# =============================================================================
def jump_points(K=12):
    return [(1 - Fr(1, 2 ** k), Fr(1, 2 ** k)) for k in range(1, K + 1)]


def jumpy(x):
    """f(x) = x + Σ_{1 − 2^{−k} ≤ x} 2^{−k}（右連續、遞增；x 是 Fraction 時回傳精確值）。"""
    if x >= 1:
        return Fr(2) if isinstance(x, Fr) else 2.0
    J, k = 0, 1
    while 1 - Fr(1, 2 ** k) <= x:
        J += Fr(1, 2 ** k)
        k += 1
    return x + J if isinstance(x, Fr) else float(x) + float(J)


def jumpy_left(x):
    """左極限 f(x−)。"""
    if x <= 0:
        return Fr(0)
    J, k = Fr(0), 1
    while 1 - Fr(1, 2 ** k) < x:
        J += Fr(1, 2 ** k)
        k += 1
    return x + J


def jump_at(x):
    return jumpy(x) - jumpy_left(x)


R601 = dict(P=[Fr(0), Fr(3, 10), Fr(1, 2), Fr(3, 4), Fr(7, 8), Fr(1)])
R601["jumps"] = [jump_at(x) for x in R601["P"][1:-1]]
R601["jump_sum"] = sum(R601["jumps"])
R601["total"] = jumpy(Fr(1)) - jumpy(Fr(0))
R601["y"] = [(a + b) / 2 for a, b in zip(R601["P"], R601["P"][1:])]
R601["fy"] = [jumpy(y) for y in R601["y"]]
R601["tele"] = R601["fy"][-1] - R601["fy"][0]
R601["S_m"] = {m: [x for x, s in jump_points(40) if s > Fr(1, m)] for m in (3, 5, 9, 17)}
R601["S_count"] = {m: len(v) for m, v in R601["S_m"].items()}


def _rats(N):
    out, q = [], 2
    while len(out) < N:
        out += [Fr(p, q) for p in range(1, q) if math.gcd(p, q) == 1]
        q += 1
    return out[:N]


RATS = _rats(9)


def rat_stair(x, N=9):
    return sum(Fr(1, 2 ** (n + 1)) for n, q in enumerate(RATS[:N]) if q <= x)


R601["rats"] = RATS
R601["rat_total"] = rat_stair(Fr(1))


# =============================================================================
# 二、有界變差（A602）
# =============================================================================
SIN_PARTS = [("0,2\\pi", [0, 2 * PI]), ("0,\\pi,2\\pi", [0, PI, 2 * PI]), ("0,\\tfrac\\pi2,2\\pi", [0, PI / 2, 2 * PI]),
             ("0,\\tfrac{2\\pi}3,\\tfrac{4\\pi}3,2\\pi", [0, 2 * PI / 3, 4 * PI / 3, 2 * PI]),
             ("0,\\tfrac\\pi2,\\pi,\\tfrac{3\\pi}2,2\\pi", [k * PI / 2 for k in range(5)])]
SIN_SUMS = [0.0, 0.0, 2.0, 2 * math.sqrt(3), 4.0]


def xcos(x):
    """書上例 1：x cos(π/(2x))、f(0) = 0（連續，但在 [0, 1] 不是有界變差）。"""
    return 0.0 if x == 0 else x * math.cos(PI / (2 * x))


def xcos_exact(k):
    """f(1/k) = (1/k)·cos(kπ/2) 的精確值（Fraction）。"""
    return Fr([1, 0, -1, 0][k % 4], k)


def harmonic_partition(n):
    return [Fr(0)] + [Fr(1, k) for k in range(2 * n, 0, -1)]


def harmonic_sum(n):
    """分割 {0, 1/(2n), …, 1/2, 1} 上的 Σ|Δf|（精確）。"""
    P = harmonic_partition(n)
    vals = [Fr(0)] + [xcos_exact(k) for k in range(2 * n, 0, -1)]
    return sum(abs(b - a) for a, b in zip(vals, vals[1:])), P


def H(n):
    return sum(Fr(1, k) for k in range(1, n + 1))


def x2cos(x):
    return 0.0 if x == 0 else x * x * math.cos(1 / x)


def x2cos_d(x):
    return 0.0 if x == 0 else math.sin(1 / x) + 2 * x * math.cos(1 / x)


def x2cos_variation(U=20000.0):
    """x² cos(1/x) 在 [0, 1] 的總變差（非書上的數值）。兩法：(1) 在 f' 的零點 x = 1/u（u ≤ U）分割的 Σ|Δf|；
    (2) x = 1/u 換元後逐段 ∫|f'|。兩者都補上尾巴 ∫_U^∞ |sin u|/u² du ≈ (2/π)/U。"""
    g = lambda u: math.sin(u) + 2 / u * math.cos(u)
    us = np.arange(1.0, U, 0.05)
    gv = np.sin(us) + 2 / us * np.cos(us)
    zs = [1.0] + [brentq(g, a, b) for a, b, fa, fb in zip(us, us[1:], gv, gv[1:]) if fa * fb < 0] + [U]
    tail = 2 / PI / U
    P = [0.0] + sorted(1 / z for z in zs) + [1.0]
    part = var_sum(x2cos, P) - abs(x2cos(1 / U)) + tail
    integ = sum(abs(quad(lambda u: g(u) / (u * u), a, b)[0]) for a, b in zip(zs, zs[1:])) + tail
    return part, integ


def sqrtsin(x):
    return 0.0 if x == 0 else math.sqrt(x) * math.sin(1 / x)


def sqrtsin_partition(n):
    """習題 6.1(b)：0, 1/(π/2 + (n−1)π), …, 1/(π/2), 1；值交替 ±√x。"""
    return [0.0] + sorted(1 / (PI / 2 + k * PI) for k in range(n)) + [1.0]


HARM_N = [1, 2, 3, 5, 10, 100]
R602 = dict(sin_parts=SIN_PARTS, sin_sums=SIN_SUMS, sin_V=4.0, sin_bound=2 * PI, sq_P=[Fr(0), Fr(3, 10), Fr(7, 10), Fr(1)], sq_sum=Fr(1),
            harm_n=HARM_N, harm=[H(n) for n in HARM_N], x2cos_bound=3, x2cos_V=0.9312,
            sqrtsin_n=[5, 10, 100, 1000], sqrtsin_sum=[var_sum(sqrtsin, sqrtsin_partition(n)) for n in (5, 10, 100, 1000)])

BV_ROWS = [("sq", r"x^2"), ("cbrt", r"x^{1/3}"), ("xcos", r"x\cos\tfrac{\pi}{2x}"), ("x2cos", r"x^2\cos\tfrac1x"),
           ("sqrtsin", r"\sqrt x\,\sin\tfrac1x"), ("step", r"\lfloor 2x\rfloor"), ("chiQ", r"\chi_{\mathbf Q}")]
BV_COLS = [("cont", ("在 ", "$[0,1]$", " 連續")), ("dbound", ("$f'$", " 有界")), ("bv", ("有界變差",))]
BV_BOARD = {   # (state, 理由 TeX)；state：yes／no／na（不適用）。x ≠ 0 的式子在 0 補 0；全部在 [0, 1] 上
    ("sq", "cont"): ("yes", r"\text{polynomial}"), ("sq", "dbound"): ("yes", r"\lvert f'\rvert=2x\le2"), ("sq", "bv"): ("yes", r"\text{increasing (Thm 6.5)}"),
    ("cbrt", "cont"): ("yes", r"x^{1/3}\to0"), ("cbrt", "dbound"): ("no", r"f'(x)=\tfrac13x^{-2/3}\to+\infty"), ("cbrt", "bv"): ("yes", r"\text{increasing (Thm 6.5)}"),
    ("xcos", "cont"): ("yes", r"\lvert f(x)\rvert\le x"), ("xcos", "dbound"): ("no", r"f'\ \text{unbounded near}\ 0"),
    ("xcos", "bv"): ("no", r"\Sigma(P)=1+\tfrac12+\cdots+\tfrac1n"),
    ("x2cos", "cont"): ("yes", r"\lvert f(x)\rvert\le x^2"), ("x2cos", "dbound"): ("yes", r"\lvert f'\rvert\le3"), ("x2cos", "bv"): ("yes", r"V_f\le3\ \text{(Thm 6.6)}"),
    ("sqrtsin", "cont"): ("yes", r"\lvert f(x)\rvert\le\sqrt x"), ("sqrtsin", "dbound"): ("no", r"f'\ \text{unbounded near}\ 0"),
    ("sqrtsin", "bv"): ("no", r"\Sigma(P)\approx\textstyle\sum 2/\sqrt{\pi k}"),
    ("step", "cont"): ("no", r"\text{jump at}\ \tfrac12"), ("step", "dbound"): ("na", r"f'(\tfrac12)\ \text{does not exist}"), ("step", "bv"): ("yes", r"\text{increasing (Thm 6.5)}"),
    ("chiQ", "cont"): ("no", r"\text{discontinuous everywhere}"), ("chiQ", "dbound"): ("na", r"f'\ \text{does not exist}"),
    ("chiQ", "bv"): ("no", r"\Sigma(P)=n\ \text{(alternate}\ \mathbf Q,\ \text{irrational)}"),
}
BV_STAGES = {"A602": [(r, c) for r in ("sq", "cbrt", "xcos", "x2cos") for c, _ in BV_COLS],
             "A604": [(r, c) for r in ("step", "chiQ") for c, _ in BV_COLS],
             "A606": [("sqrtsin", c) for c, _ in BV_COLS]}


# =============================================================================
# 三、總變差與四則（A603）
# =============================================================================
def p603(x):
    return x ** 3 - 3 * x


R603 = dict(poly_crit=[-1, 1], poly_vals=[-2, 2, -2, 2], poly_V=12, V_left=6, V_right=6,
            refine_P=[Fr(-2), Fr(-1, 2), Fr(2)], refine_c=Fr(0), refine=(Fr(4), Fr(27, 4)), f_half=Fr(11, 8),
            sin_V=4, cos_V=4, sum_V=4 * math.sqrt(2), diff_V=4 * math.sqrt(2), prod_V=4, prod_bound=8, sum_bound=8,
            recip=dict(m=1, Vf=4, Vg=Fr(4, 3), bound=4, vals=[Fr(1, 2), Fr(1, 3), Fr(1), Fr(1, 2)]))


def _var_dense(g, a, b, n=200001):
    xs = np.linspace(a, b, n)
    return float(np.abs(np.diff(g(xs))).sum())


# =============================================================================
# 四、V(x)、遞增函數之差（A604）
# =============================================================================
def sin_V(x):
    """sin 在 [0, x] 的總變差（0 ≤ x ≤ 2π）。"""
    if x <= PI / 2:
        return math.sin(x)
    if x <= 3 * PI / 2:
        return 2 - math.sin(x)
    return 4 + math.sin(x)


def sin_D(x):
    return sin_V(x) - math.sin(x)


def sin_p(x):
    return (sin_V(x) + math.sin(x)) / 2


def sin_n(x):
    return (sin_V(x) - math.sin(x)) / 2


def jump_sin(x):
    return math.sin(x) if x < PI else math.sin(x) - 1


def jump_sin_V(x):
    if x < PI:
        return sin_V(x)
    return 3 + (math.sin(x - PI) if x <= 3 * PI / 2 else 2 - math.sin(x - PI))   # 從 π 起：sin x − 1 = −1 − sin(x − π)


QUARTERS = [k * PI / 2 for k in range(5)]
R604 = dict(xs=QUARTERS, V=[0, 1, 2, 3, 4], D=[0, 0, 2, 4, 4], p=[0, 1, 1, 1, 2], n=[0, 0, 1, 2, 2],
            jump=dict(V_left=2, V_at=3, V_end=5, f_left=0, f_at=-1, size=1))


# =============================================================================
# 五、曲線與可求長（A605）
# =============================================================================
CIRCLE_N = [3, 4, 6, 12, 48]
R605 = dict(circle_n=CIRCLE_N, circle_len=[2 * n * math.sin(PI / n) for n in CIRCLE_N], two_pi=2 * PI, comp_V=4, comp_sum=8)


def loop_X(t):
    return t * t - 1


def loop_Y(t):
    return t * (t * t - 1)


def loop_speed(t):
    return math.hypot(2 * t, 3 * t * t - 1)


LOOP = dict(t0=-1.5, t1=1.5, L=quad(loop_speed, -1.5, 1.5, epsabs=1e-13, epsrel=1e-13)[0], m=[3, 6, 12, 24, 96])
LOOP["poly"] = [poly_len(loop_X, loop_Y, np.linspace(-1.5, 1.5, m + 1)) for m in LOOP["m"]]
LOOP["Vx"] = Fr(9, 2)
LOOP["Vy"] = 15 / 4 + 8 * math.sqrt(3) / 9
LOOP["P6"] = [-1.5 + k * 0.5 for k in range(7)]
R605["loop"] = LOOP
R605["xcos_graph"] = {n: (poly_len(lambda t: t, xcos, [float(p) for p in harmonic_partition(n)]), float(H(n))) for n in (2, 5, 10)}


# =============================================================================
# 六、弧長的可加性、參數變換（A606）
# =============================================================================
def pause_phase(t):
    """停頓的路徑 e^{iπ·φ(t)}，t ∈ [0, 3]：φ = t（[0, 1]）、1（[1, 2]）、t − 1（[2, 3]）。"""
    return t if t <= 1 else (1.0 if t <= 2 else t - 1)


def pause_s(t):
    return PI * pause_phase(t)


def cusp_s(t):
    return ((4 + 9 * t * t) ** 1.5 - 8) / 27


CUSP_L = (13 * math.sqrt(13) - 8) / 27


def cusp_s_inv(s):
    return 0.0 if s <= 0 else brentq(lambda t: cusp_s(t) - s, 0, 1, xtol=1e-15)


R606 = dict(arc=(PI / 2, 3 * PI / 2, 2 * PI), pause=dict(s1=PI, s2=PI, s3=2 * PI), ex68=(2 * PI, 4 * PI),
            cusp_L=CUSP_L, cusp_t=[cusp_s_inv(k * CUSP_L / 4) for k in range(5)],
            sym=dict(G=PI + quad(lambda x: math.sqrt(1 + math.cos(x) ** 2), 0, PI, epsabs=1e-13)[0],
                     G0=2 * quad(lambda x: math.sqrt(1 + math.cos(x) ** 2 / 4), 0, PI, epsabs=1e-13)[0]))


def card_values(code):
    table = {"A601": dict(R601), "A602": dict(R602, board=BV_STAGES["A602"]), "A603": dict(R603),
             "A604": dict(R604, board=BV_STAGES["A604"]), "A605": dict(R605), "A606": dict(R606, board=BV_STAGES["A606"])}
    return table[code]


def check():
    import sympy as sp

    X = sp.symbols("x", real=True)
    T = sp.symbols("t", real=True)
    # 一、跳躍（第二法：用浮點的 jumpy 從左右兩邊逼近）
    assert R601["jumps"] == [0, Fr(1, 2), Fr(1, 4), Fr(1, 8)] and R601["jump_sum"] == Fr(7, 8) and R601["total"] == 2
    for x, s in zip(R601["P"][1:-1], R601["jumps"]):
        assert abs((jumpy(float(x) + 1e-12) - jumpy(float(x) - 1e-12)) - float(s)) < 1e-9
    assert R601["jump_sum"] <= R601["tele"] <= R601["total"]
    for k, (x, y) in enumerate(zip(R601["P"][1:-1], R601["y"][1:]), 1):     # f(x_k+) ≤ f(y_k)、f(y_{k−1}) ≤ f(x_k−)
        assert jumpy(x) <= jumpy(y) and jumpy(R601["y"][k - 1]) <= jumpy_left(x)
    assert R601["S_count"] == {3: 1, 5: 2, 9: 3, 17: 4}
    for m, c in R601["S_count"].items():
        assert c <= m * R601["total"] and c == sum(1 for k in range(1, 60) if 2 ** k < m)
    assert sum(s for _, s in jump_points(50)) == 1 - Fr(1, 2 ** 50)
    assert RATS == [Fr(1, 2), Fr(1, 3), Fr(2, 3), Fr(1, 4), Fr(3, 4), Fr(1, 5), Fr(2, 5), Fr(3, 5), Fr(4, 5)]
    assert R601["rat_total"] == 1 - Fr(1, 2 ** 9)

    # 二、有界變差
    for (_, P), s in zip(SIN_PARTS, SIN_SUMS):
        assert abs(var_sum(math.sin, P) - s) < 1e-12
    assert all(a <= b + 1e-12 for a, b in zip(SIN_SUMS, SIN_SUMS[1:])) and abs(_var_dense(np.sin, 0, 2 * PI) - 4) < 1e-8
    assert var_sum(lambda x: x * x, R602["sq_P"]) == 1
    for n in HARM_N:
        hs, P = harmonic_sum(n)
        assert hs == H(n) and abs(var_sum(xcos, [float(p) for p in P]) - float(hs)) < 1e-9
    assert R602["harm"][:4] == [1, Fr(3, 2), Fr(11, 6), Fr(137, 60)] and abs(float(R602["harm"][5]) - 5.187377517639621) < 1e-12
    assert sp.simplify(sp.diff(X ** 2 * sp.cos(1 / X), X) - (sp.sin(1 / X) + 2 * X * sp.cos(1 / X))) == 0
    g = np.linspace(1e-9, 1, 2000001)
    assert np.max(np.abs(np.sin(1 / g) + 2 * g * np.cos(1 / g))) <= 3
    vp, vi = x2cos_variation()
    assert abs(vp - R602["x2cos_V"]) < 1e-4 and abs(vi - R602["x2cos_V"]) < 1e-4 and vp <= 3
    assert all(a < b for a, b in zip(R602["sqrtsin_sum"], R602["sqrtsin_sum"][1:])) and R602["sqrtsin_sum"][-1] > 60
    for n, s in zip(R602["sqrtsin_n"], R602["sqrtsin_sum"]):
        xs = sorted(1 / (PI / 2 + k * PI) for k in range(n))
        assert s > 2 * sum(math.sqrt(x) for x in xs[:-1])      # 相鄰兩點的值是 ±√x，差的絕對值 ≥ 兩個 √x 之和的較小者 ×2
    assert set(BV_BOARD) == {(r, c) for r, _ in BV_ROWS for c, _ in BV_COLS}
    assert sorted(sum(BV_STAGES.values(), [])) == sorted(BV_BOARD)
    assert all(s in ("yes", "no", "na") for s, _ in BV_BOARD.values())

    # 三、總變差與四則
    assert sorted(sp.solve(sp.diff(X ** 3 - 3 * X, X), X)) == R603["poly_crit"]
    assert [p603(x) for x in (-2, -1, 1, 2)] == R603["poly_vals"] and var_by_crit(p603, -2, 2, [-1, 1]) == 12
    assert abs(_var_dense(lambda x: x ** 3 - 3 * x, -2, 2) - 12) < 1e-8
    assert var_by_crit(p603, -2, 0, [-1, 1]) == 6 == var_by_crit(p603, 0, 2, [-1, 1])
    assert p603(Fr(-1, 2)) == R603["f_half"]
    a, b = var_sum(p603, R603["refine_P"]), var_sum(p603, sorted(R603["refine_P"] + [R603["refine_c"]]))
    assert (a, b) == R603["refine"] and a <= b
    assert abs(_var_dense(lambda x: np.sin(x) + np.cos(x), 0, 2 * PI) - R603["sum_V"]) < 1e-8
    assert abs(var_by_crit(lambda x: math.sin(x) + math.cos(x), 0, 2 * PI, [PI / 4, 5 * PI / 4]) - 4 * math.sqrt(2)) < 1e-12
    assert abs(var_by_crit(lambda x: math.sin(x) - math.cos(x), 0, 2 * PI, [3 * PI / 4, 7 * PI / 4]) - R603["diff_V"]) < 1e-12
    assert abs(var_by_crit(lambda x: math.sin(x) * math.cos(x), 0, 2 * PI, [k * PI / 4 for k in (1, 3, 5, 7)]) - 4) < 1e-12
    assert abs(_var_dense(lambda x: np.sin(x) * np.cos(x), 0, 2 * PI) - 4) < 1e-8 and R603["prod_V"] <= R603["prod_bound"] and R603["sum_V"] <= 8
    rv = R603["recip"]
    assert abs(var_by_crit(lambda x: 1 / (2 + math.sin(x)), 0, 2 * PI, [PI / 2, 3 * PI / 2]) - float(rv["Vg"])) < 1e-12
    assert rv["vals"] == [Fr(1, 2), Fr(1, 3), Fr(1, 1), Fr(1, 2)] and sum(abs(q - p) for p, q in zip(rv["vals"], rv["vals"][1:])) == rv["Vg"]
    assert abs(_var_dense(lambda x: 1 / (2 + np.sin(x)), 0, 2 * PI) - 4 / 3) < 1e-8 and rv["Vg"] <= Fr(rv["Vf"], rv["m"] ** 2)

    # 四、V(x)、D、p、n、跳躍
    for x, V, D, p, n in zip(R604["xs"], R604["V"], R604["D"], R604["p"], R604["n"]):
        assert abs(sin_V(x) - V) < 1e-12 and abs(sin_D(x) - D) < 1e-12 and abs(sin_p(x) - p) < 1e-12 and abs(sin_n(x) - n) < 1e-12
        if x > 0:
            assert abs(_var_dense(np.sin, 0, x) - V) < 1e-8
    xs = np.linspace(0, 2 * PI, 5001)
    for fn in (sin_V, sin_D, sin_p, sin_n):
        ys = [fn(x) for x in xs]
        assert all(b >= a - 1e-12 for a, b in zip(ys, ys[1:]))
    assert all(abs(math.sin(x) - (0 + sin_p(x) - sin_n(x))) < 1e-12 for x in xs)
    jv = R604["jump"]
    xx = np.concatenate([np.linspace(0, PI - 1e-9, 100001), np.linspace(PI, 2 * PI, 100001)])
    yy = np.array([jump_sin(x) for x in xx])
    assert abs(np.abs(np.diff(yy)).sum() - jv["V_end"]) < 1e-6 and abs(jump_sin_V(2 * PI) - 5) < 1e-12
    assert abs(jump_sin_V(PI - 1e-12) - jv["V_left"]) < 1e-9 and jump_sin_V(PI) == jv["V_at"] and jv["V_at"] - jv["V_left"] == jv["size"] and abs(abs(jump_sin(PI)) - jv["size"]) < 1e-12

    # 五、可求長
    for n, L in zip(CIRCLE_N, R605["circle_len"]):
        ts = np.linspace(0, 1, n + 1)
        assert abs(poly_len(lambda t: math.cos(2 * PI * t), lambda t: math.sin(2 * PI * t), ts) - L) < 1e-12
    assert abs(R605["circle_len"][0] - 3 * math.sqrt(3)) < 1e-12 and abs(R605["circle_len"][1] - 4 * math.sqrt(2)) < 1e-12 and abs(R605["circle_len"][2] - 6) < 1e-12
    assert sp.limit(2 * T * sp.sin(sp.pi / T), T, sp.oo) == 2 * sp.pi
    assert abs(_var_dense(lambda t: np.cos(2 * PI * t), 0, 1) - 4) < 1e-8 and R605["comp_V"] <= 2 * PI <= R605["comp_sum"]
    lp = R605["loop"]
    assert all(a < b for a, b in zip(lp["poly"], lp["poly"][1:])) and lp["poly"][-1] < lp["L"]
    assert abs(poly_len(loop_X, loop_Y, np.linspace(-1.5, 1.5, 200001)) - lp["L"]) < 1e-8
    assert abs(_var_dense(loop_X, -1.5, 1.5) - float(lp["Vx"])) < 1e-8 and abs(_var_dense(loop_Y, -1.5, 1.5) - lp["Vy"]) < 1e-8
    assert lp["Vy"] <= lp["L"] <= float(lp["Vx"]) + lp["Vy"] and loop_X(1) == loop_X(-1) == 0 == loop_Y(1) == loop_Y(-1)
    for n, (lam, h) in R605["xcos_graph"].items():
        assert lam >= h

    # 六、弧長與參數
    assert abs(sum(R606["arc"][:2]) - R606["arc"][2]) < 1e-12
    path = lambda t: (math.cos(PI * pause_phase(t)), math.sin(PI * pause_phase(t)))
    for t, s in ((1, PI), (2, PI), (3, 2 * PI)):
        ts = np.linspace(0, t, 30001)
        pts = [path(u) for u in ts]
        assert abs(sum(math.dist(p, q) for p, q in zip(pts, pts[1:])) - s) < 1e-6 and abs(pause_s(t) - s) < 1e-12
    assert abs(poly_len(lambda t: math.cos(2 * PI * t), lambda t: math.sin(2 * PI * t), np.linspace(0, 2, 40001)) - 4 * PI) < 1e-6
    assert abs(quad(lambda t: t * math.sqrt(4 + 9 * t * t), 0, 1)[0] - CUSP_L) < 1e-12
    assert sp.simplify(sp.integrate(T * sp.sqrt(4 + 9 * T ** 2), (T, 0, 1)) - (13 * sp.sqrt(13) - 8) / 27) == 0
    assert abs(poly_len(lambda t: t * t, lambda t: t ** 3, np.linspace(0, 1, 100001)) - CUSP_L) < 1e-9
    for k, t in enumerate(R606["cusp_t"]):
        assert abs(cusp_s(t) - k * CUSP_L / 4) < 1e-12
    sy = R606["sym"]
    xx = np.linspace(0, PI, 200001)
    G2 = PI + poly_len(lambda x: x, lambda x: 1 + math.sin(x), xx)
    G02 = 2 * poly_len(lambda x: x, lambda x: math.sin(x) / 2, xx)
    assert abs(G2 - sy["G"]) < 1e-8 and abs(G02 - sy["G0"]) < 1e-8 and sy["G0"] <= sy["G"]
    for code in ("A601", "A602", "A603", "A604", "A605", "A606"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "bounded_variation_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert S["jump_total"] == "1" and S["jump_sum"] == "7/8"
    assert S["harm"] == [str(h) for h in R602["harm"][:5]] + [str(R602["harm"][5])]
    assert S["harm_partition"] == S["harm"]
    assert S["sin_sums"] == ["0", "0", "2", "2*sqrt(3)", "4"]
    assert S["x2cos_d"] == "2*x*cos(1/x) + sin(1/x)"
    assert S["poly_crit"] == ["-1", "1"] and S["poly_V"] == "12" and S["poly_split"] == ["6", "6"] and S["refine"] == ["4", "27/4"]
    assert S["sum_V"] == "4*sqrt(2)" and S["prod_V"] == "4" and S["recip_V"] == "4/3"
    assert S["sinV"] == ["0", "1", "2", "3", "4"]
    assert S["circle"][:3] == ["3*sqrt(3)", "4*sqrt(2)", "6"] and S["circle_lim"] == "2*pi"
    assert abs(S["loop_L"] - LOOP["L"]) < 1e-9 and S["loop_Vy"] is True
    assert S["cusp_L"] == "13/27*sqrt(13) - 8/27" and all(abs(a - b) < 1e-10 for a, b in zip(S["cusp_t"], R606["cusp_t"]))
    assert abs(S["sym_G"] - R606["sym"]["G"]) < 1e-9 and abs(S["sym_G0"] - R606["sym"]["G0"]) < 1e-9
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_bv：單調函數的跳躍、有界變差、總變差與四則、V(x) 與遞增函數之差、可求長曲線、弧長與參數變換全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_bv_sage.json）"))
