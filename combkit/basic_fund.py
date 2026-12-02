"""
basic_fund.py（由 armstrong_bt 的 codes\\utils\\bt_fund.py 同步）—— Armstrong《Basic Topology》第 5 章 The fundamental group 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BF：from utils import basic_fund as BF。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。圓 S¹ 用複數 e^{2πiθ} 表示；「角度」一律以「圈」為單位（1 = 2π）。

一、同倫（§5.1）
    straight_line(f, g, t)、sphere_homotopy(f, g, t)（除以長度）；EX3_ALPHA / EX3_BETA / ex3_F(s, t)：書 p. 89 例 3 的 α、β 與同倫
    disc_twist(r, θ, t)：問題 3 的 h(r, θ) = (r, θ + 2πr)，F_t = (r, θ + 2πrt) 每個都是同胚
二、基本群（§5.2）
    loop_mul(a, b)、loop_inv(a)、const_loop(p)；REPARAM_ASSOC(s)：(α.β).γ = (α.(β.γ))∘f 的 f（圖 5.4）；REPARAM_E(s)、REPARAM_INV(s)
    thm517_H(s, t, …)：定理 5.17 的同倫 H（書 p. 105 的分段式；檢查四條邊）
三、圓（§5.3，定理 5.8–5.11）
    lift_uv(z)：書上的提升法（U = S¹ − {−1}、V = S¹ − {1}，一段一段拉回 ℝ）→ (提升, 段數)；lift_unwrap(z)：第二種算法（相位展開）
    degree(loop)：提升的終點 = 繞圈數；lift_homotopy(F, m)：同倫逐列提升（引理 5.11、問題 20）
    PROB21：問題 21 三個映射的度數 1、n、0
四、球面與軌道空間（定理 5.12–5.14）
    KLEIN_T、KLEIN_U：p. 101 的 t(x,y) = (x + 1, y)、u(x,y) = (−x + 1, y + 1)（仿射矩陣，Fraction）；klein_relations()：u⁻¹tu = t⁻¹、a² = b²（a = tu、b = u）、tu ≠ ut
    PI1_TABLE：p. 96 的表（凸集、圓、Sⁿ、Pⁿ、環面、Klein 瓶、透鏡空間）
    lens_free(p, q)：Z_p 在 S³ 上的作用沒有固定點（定理 5.13 的條件）
五、同倫型（§5.4）
    retract_G(x, t)：𝔼ⁿ − {0} 到 Sⁿ⁻¹ 的形變收縮 (1 − t)x + t x/|x|
    DUNCE：笨蛋帽的胞腔（1 點、1 邊 a、1 面 a a a⁻¹）→ 同調全為 0（自己的 Smith 標準形；Sage 的 DunceHat 對照）
    strip_boundary_components(N, M, twist)：圓柱的邊界 2 個圓、Möbius 帶的邊界 1 個圓（推論 5.26）
六、Brouwer 不動點（§5.5）
    cos_fixed()：[0,1] 上 cos 的不動點 0.739085…；BROUWER_F：圓盤上的 f(x) = A x + c 與不動點 (I − A)⁻¹c；retraction_point(f, x)：從 f(x) 經 x 射到圓上
七、平面的分割（§5.6）
    POLY：一個不凸的多邊形；crossings(poly, p, x)：線段 px 穿過多邊形的次數（問題 41 的奇偶）；winding_poly(poly, x)：第二種算法（角度和）
八、習題
    FTA_P：p(z) = z³ − 2z + 2；fta_winding(R)：p(R e^{iθ}) 繞原點的圈數 = |根| < R 的根數（問題 32）
    PROB26：圓放進曲面誘導的同態（Möbius 邊界 → 中心圓是乘 2、環面對角線 → (1, 1)、圓柱邊界 → 1）
    annulus_twist_loop()：問題 23 的 α⁻¹β 在環帶裡繞 1 圈（非平凡）
九、Sage 對照：check() 讀 sage_check/bt_fund_sage.json（在 sage_check\\ 裡 sage_run.bat bt_fund_sage.py 產生，不需要輸入檔）
"""
import cmath
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"
TAU = 2 * math.pi


def e(theta):
    """e^{2πiθ}（θ 以圈為單位）。"""
    return cmath.exp(2j * math.pi * theta)


# =============================================================================
# 一、同倫
# =============================================================================
def straight_line(fx, gx, t):
    return (1 - t) * np.asarray(fx, float) + t * np.asarray(gx, float)


def sphere_homotopy(fx, gx, t):
    v = straight_line(fx, gx, t)
    n = np.linalg.norm(v)
    assert n > 1e-12, "f(x) 與 g(x) 對蹠"
    return v / n


def EX3_ALPHA(s):
    """[0,1/2] 逆時針一圈、[1/2,3/4] 逆時針一圈、[3/4,1] 順時針一圈（p. 89）。"""
    if s <= 0.5:
        return e(2 * s)
    if s <= 0.75:
        return e(2 * (2 * s - 1))
    return e(4 * (1 - s))


def EX3_BETA(s):
    return e(s)


def ex3_F(s, t):
    """p. 89 的同倫（相對 {0,1}）：exp 4πis/(t+1)、exp 4πi(2s − 1 − t)、exp 8πi(1 − s)。"""
    if s <= (t + 1) / 2:
        return e(2 * s / (t + 1))
    if s <= (t + 3) / 4:
        return e(2 * (2 * s - 1 - t))
    return e(4 * (1 - s))


def disc_twist(r, theta, t=1.0):
    """問題 3：h(r, θ) = (r, θ + 2πr)；F_t = (r, θ + 2πrt)（θ 以弧度）。"""
    return r, theta + TAU * r * t


# =============================================================================
# 二、基本群：乘法、反向、重新參數化
# =============================================================================
def loop_mul(a, b):
    return lambda s: a(2 * s) if s <= 0.5 else b(2 * s - 1)


def loop_inv(a):
    return lambda s: a(1 - s)


def const_loop(p):
    return lambda s: p


def REPARAM_ASSOC(s):
    """(α.β).γ = (α.(β.γ))∘f（p. 92）：f = 2s、s + 1/4、(s + 1)/2。"""
    if s <= 0.25:
        return 2 * s
    if s <= 0.5:
        return s + 0.25
    return (s + 1) / 2


def REPARAM_E(s):
    """e.α = α∘f：f = 0（s ≤ 1/2）、2s − 1（p. 93）。"""
    return 0.0 if s <= 0.5 else 2 * s - 1


def REPARAM_INV(s):
    """α.α⁻¹ = α∘f：f = 2s、2 − 2s；f(0) = f(1) = 0 ⇒ 和常數 0 相對 {0,1} 同倫。"""
    return 2 * s if s <= 0.5 else 2 - 2 * s


def thm517_H(s, t, F, alpha, p):
    """定理 5.17 的 H：γ(1 − 4s)、G((4s + t − 1)/(3t + 1), t)、γ(2s − 1)，其中 γ(s) = F(p, s)、G(s, t) = F(α(s), t)。"""
    gam = lambda u: F(p, u)
    if s <= (1 - t) / 4:
        return gam(1 - 4 * s)
    if s <= (1 + t) / 2:
        return F(alpha((4 * s + t - 1) / (3 * t + 1)), t)
    return gam(2 * s - 1)


# =============================================================================
# 三、圓：提升與度數
# =============================================================================
def _arg(z, lo):
    """z 的角度（圈），落在 [lo, lo + 1)。"""
    a = cmath.phase(z) / TAU
    while a < lo:
        a += 1
    while a >= lo + 1:
        a -= 1
    return a


def lift_uv(zs, start=None, delta=0.05):
    """書上的做法：把樣本切成幾段，每段整個在 U（離 −1 至少 delta）或 V（離 1 至少 delta）裡，
    用 π 在該段所在的分支上的反函數拉回 ℝ。回傳 (提升的樣本, 段數)。"""
    zs = list(zs)
    if start is None:                                                # 預設：zs[0] 在 (−1/2, 1/2] 裡的那個提升（1 ↦ 0）
        start = _arg(zs[0], -0.5)
    out, pieces, i, cur = [start], 0, 0, start
    while i < len(zs) - 1:
        inU = lambda z: abs(z + 1) > delta
        inV = lambda z: abs(z - 1) > delta
        chart = "U" if inU(zs[i]) and inU(zs[i + 1]) else "V"         # 換段時選一個連下一個樣本都包含的開集
        test = inU if chart == "U" else inV
        j = i
        while j + 1 < len(zs) and test(zs[j + 1]):
            j += 1
        assert j > i, "取樣太粗"
        pieces += 1
        if chart == "U":                                             # 分支 (n − 1/2, n + 1/2)
            n = round(cur)
            for k in range(i + 1, j + 1):
                out.append(n + _arg(zs[k], -0.5))
        else:                                                        # 分支 (n, n + 1)
            n = math.floor(cur)
            for k in range(i + 1, j + 1):
                out.append(n + _arg(zs[k], 0.0))
        cur, i = out[-1], j
    return out, pieces


def lift_unwrap(zs, start=0.0):
    ph = np.unwrap(np.angle(np.asarray(zs))) / TAU
    return list(ph - ph[0] + start)


def degree(loop, n=4001):
    zs = [loop(s) for s in np.linspace(0, 1, n)]
    lift, _ = lift_uv(zs)
    d = lift[-1] - lift[0]
    assert abs(d - round(d)) < 1e-9
    return round(d)


def lift_homotopy(F, m=200):
    """問題 20：每個 t 把 s ↦ F(s, t) 從 0 提升；回傳右邊 F̃(1, t) 的值（應該是常數整數）。"""
    ends = []
    for t in np.linspace(0, 1, 41):
        zs = [F(s, t) for s in np.linspace(0, 1, m * 4 + 1)]
        ends.append(lift_uv(zs)[0][-1])
    return ends


def prob21(which, n=3):
    if which == "a":
        return lambda s: e(s + 0.5)                                    # f(e^{iθ}) = e^{i(θ + π)}，從 f(1) 出發
    if which == "b":
        return lambda s: e(n * s)
    return lambda s: e(s) if s <= 0.5 else e(1 - s)                   # 上半圓照走，下半圓折回


PROB21 = {"a": 1, "b": 3, "c": 0}                                     # f* = 乘以度數：1、n（n = 3）、0


# =============================================================================
# 四、球面、軌道空間、乘積
# =============================================================================
def aff(a, b, c, d, e_, f_):
    """(x, y) ↦ (a x + b y + e, c x + d y + f) 的 3 × 3 矩陣（Fraction）。"""
    return ((Fr(a), Fr(b), Fr(e_)), (Fr(c), Fr(d), Fr(f_)), (Fr(0), Fr(0), Fr(1)))


def amul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def ainv(A):
    a, b, e_ = A[0]
    c, d, f_ = A[1]
    det = a * d - b * c
    ia, ib, ic, id_ = d / det, -b / det, -c / det, a / det
    return ((ia, ib, -(ia * e_ + ib * f_)), (ic, id_, -(ic * e_ + id_ * f_)), (Fr(0), Fr(0), Fr(1)))


KLEIN_T = aff(1, 0, 0, 1, 1, 0)                                       # t(x, y) = (x + 1, y)
KLEIN_U = aff(-1, 0, 0, 1, 1, 1)                                      # u(x, y) = (−x + 1, y + 1)


def klein_relations():
    t, u = KLEIN_T, KLEIN_U
    a, b = amul(t, u), u
    return dict(conj=amul(amul(ainv(u), t), u) == ainv(t), a2b2=amul(a, a) == amul(b, b), nonabelian=amul(t, u) != amul(u, t),
                a2=amul(a, a))


PI1_TABLE = [("𝔼ⁿ 的凸子集", "trivial"), ("圓 S¹", "ℤ"), ("Sⁿ（n ≥ 2）", "trivial"), ("Pⁿ（n ≥ 2）", "ℤ₂"),
             ("環面", "ℤ × ℤ"), ("Klein 瓶", "{a, b | a² = b²}"), ("透鏡空間 L(p, q)", "ℤ_p")]


def lens_free(p, q, trials=200, seed=3):
    """g(z₀, z₁) = (ζ z₀, ζ^q z₁)，ζ = e^{2πi/p}；gᵏ（0 < k < p）沒有固定點 ⇒ 最小位移 > 0。"""
    rng = np.random.default_rng(seed)
    best = 9.0
    for _ in range(trials):
        v = rng.normal(size=4)
        v /= np.linalg.norm(v)
        z0, z1 = complex(v[0], v[1]), complex(v[2], v[3])
        for k in range(1, p):
            w0, w1 = e(k / p) * z0, e(k * q / p) * z1
            best = min(best, math.sqrt(abs(w0 - z0) ** 2 + abs(w1 - z1) ** 2))
    return best


def sphere_pieces(loop, n=2001):
    """定理 5.12：S² = U ∪ V（U = 去北極、V = 去南極），把迴圈切成每段落在 U 或 V 的段數（貪婪）。"""
    pts = [loop(s) for s in np.linspace(0, 1, n)]
    inU = lambda p: p[2] < 0.95
    inV = lambda p: p[2] > -0.95
    i, pieces = 0, 0
    while i < n - 1:
        test = inU if inU(pts[i]) and inU(pts[i + 1]) else inV
        j = i
        while j + 1 < n and test(pts[j + 1]):
            j += 1
        assert j > i
        pieces, i = pieces + 1, j
    return pieces


# =============================================================================
# 五、同倫型
# =============================================================================
def retract_G(x, t):
    x = np.asarray(x, float)
    return (1 - t) * x + t * x / np.linalg.norm(x)


def _smith_rank_tors(M):
    """小整數矩陣的秩與撓係數（逐步消去；只給這裡的小例子用）。"""
    A = [row[:] for row in M]
    m, n = len(A), (len(A[0]) if A else 0)
    diag, t = [], 0
    while t < min(m, n):
        piv = min(((i, j) for i in range(t, m) for j in range(t, n) if A[i][j]), key=lambda ij: abs(A[ij[0]][ij[1]]), default=None)
        if piv is None:
            break
        while True:
            i, j = piv
            A[t], A[i] = A[i], A[t]
            for row in A:
                row[t], row[j] = row[j], row[t]
            p = A[t][t]
            for i in range(t + 1, m):
                q = A[i][t] // p
                A[i] = [a - q * b for a, b in zip(A[i], A[t])]
            for j in range(t + 1, n):
                q = A[t][j] // p
                for row in A:
                    row[j] -= q * row[t]
            rest = [(i, t) for i in range(t + 1, m) if A[i][t]] + [(t, j) for j in range(t + 1, n) if A[t][j]]
            if not rest:
                break
            piv = min(rest, key=lambda ij: abs(A[ij[0]][ij[1]]))
        diag.append(abs(A[t][t]))
        t += 1
    return diag


DUNCE = dict(cells=[1, 1, 1], d1=[[0]], d2=[[1 + 1 - 1]])            # 1 點 v、1 邊 a（∂a = v − v）、1 面（∂ = a + a − a）


def dunce_homology():
    d1, d2 = _smith_rank_tors(DUNCE["d1"]), _smith_rank_tors(DUNCE["d2"])
    n0, n1, n2 = DUNCE["cells"]
    h = [n0 - len(d1), n1 - len(d1) - len(d2), n2 - len(d2)]
    tors1 = [d for d in d2 if d > 1]
    return h, tors1


def strip_boundary_components(N=6, M=2, twist=False):
    """[0, N] × [0, M] 的方格帶，x = N 粘回 x = 0（twist 時 y ↦ M − y）。邊界 = y = 0 與 y = M 的水平邊；回傳邊界的連通塊數。"""
    def vid(x, y):
        if x == N:
            return (0, M - y) if twist else (0, y)
        return (x, y)
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    verts = set()
    for y in (0, M):
        for x in range(N):
            a, b = vid(x, y), vid(x + 1, y)
            verts |= {a, b}
            parent[find(a)] = find(b)
    return len({find(v) for v in verts})


# =============================================================================
# 六、Brouwer
# =============================================================================
def cos_fixed(tol=1e-13):
    """[0,1] 上 f = cos 的不動點（二分 cos x − x）。"""
    a, b = 0.0, 1.0
    while b - a > tol:
        m = (a + b) / 2
        if math.cos(m) - m > 0:
            a = m
        else:
            b = m
    return (a + b) / 2


BROUWER_F = dict(A=0.6 * np.array([[math.cos(math.radians(70)), -math.sin(math.radians(70))],
                                   [math.sin(math.radians(70)), math.cos(math.radians(70))]]), c=np.array([0.2, 0.1]))


def brouwer_f(x):
    return BROUWER_F["A"] @ np.asarray(x, float) + BROUWER_F["c"]


def brouwer_fixed():
    return np.linalg.solve(np.eye(2) - BROUWER_F["A"], BROUWER_F["c"])


def retraction_point(fx, x):
    """從 f(x) 往 x 的方向延伸，碰到單位圓的點（x ≠ f(x)）：x + λ(x − f(x))，λ ≥ 0。"""
    x, fx = np.asarray(x, float), np.asarray(fx, float)
    d = x - fx
    a, b, c = d @ d, 2 * x @ d, x @ x - 1
    lam = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a)
    return x + lam * d


# =============================================================================
# 七、平面的分割
# =============================================================================
POLY = [(0, 0), (4, 0), (4, 3), (1, 3), (1, 2), (3, 2), (3, 1), (0, 1)]   # 反向的「C」（底、右、頂三條）：不凸
P_OUT = (-1.3, 3.71)                                                  # 外面一點，不在任何邊的延長線上


def _seg_cross(p, q, a, b):
    def orient(u, v, w):
        return (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])
    return orient(p, q, a) * orient(p, q, b) < 0 and orient(a, b, p) * orient(a, b, q) < 0


def crossings(poly, p, x):
    return sum(_seg_cross(p, x, poly[i], poly[(i + 1) % len(poly)]) for i in range(len(poly)))


def winding_poly(poly, x):
    tot = 0.0
    for i in range(len(poly)):
        a = complex(poly[i][0] - x[0], poly[i][1] - x[1])
        b = complex(poly[(i + 1) % len(poly)][0] - x[0], poly[(i + 1) % len(poly)][1] - x[1])
        tot += cmath.phase(b / a)
    return round(tot / TAU)


POLY_TESTS = [(0.5, 0.5), (2, 1.5), (3.5, 2.5), (2, 2.5), (5, 1), (-0.5, 2)]


# =============================================================================
# 八、習題
# =============================================================================
FTA_P = [1, 0, -2, 2]                                                 # z³ − 2z + 2（係數由高到低）


def fta_winding(R, n=4001):
    zs = [np.polyval(FTA_P, R * e(s)) for s in np.linspace(0, 1, n)]
    lift, _ = lift_uv([z / abs(z) for z in zs])
    return round(lift[-1] - lift[0])


FTA_RADII = [0.5, 1.0, 1.5, 2.5]

PROB26 = {"a": ("Möbius 帶的邊界圓 → Möbius 帶（≃ 中心圓）", "n ↦ 2n"),
          "b": ("環面的對角線圓 → 環面", "n ↦ (n, n)"),
          "c": ("圓柱的一個邊界圓 → 圓柱", "n ↦ n")}


def mobius_boundary_degree(n=4001):
    """Möbius 帶 = [0,1] × [−1,1] 粘 (0, y) ~ (1, −y)，形變收縮到中心圓 y = 0；邊界圓 y = ±1 繞中心圓 2 次。"""
    def strip_pt(s):                                                  # 邊界迴圈在長條上的座標：先走 y = 1，到 (1, 1) ~ (0, −1) 再走 y = −1
        return (2 * s, 1.0) if s <= 0.5 else (2 * s - 1, -1.0)

    def glue(p):                                                      # 粘合：(1, y) ~ (0, −y)
        return (0.0, -p[1]) if p[0] == 1 else p
    assert glue(strip_pt(0.5)) == (0.0, -1.0) and strip_pt(0.5 + 1e-12)[1] == -1.0   # 兩段在 (1, 1) ~ (0, −1) 接上
    assert glue(strip_pt(1.0)) == (0.0, 1.0) == strip_pt(0.0)         # 迴圈閉合
    r = lambda p: e(p[0])                                             # 形變收縮到中心圓 y = 0，再看成 S¹ = [0,1]/0~1
    return degree(lambda s: r(strip_pt(s)), n)


def annulus_twist_loop(n=4001):
    """問題 23：A = {1 ≤ r ≤ 2}，h(r, θ) = (r, θ + 2π(r − 1))；α(s) = (s + 1, 0)、β = hα；α⁻¹β 繞原點的圈數。"""
    alpha = lambda s: (1 + s) * e(0)
    beta = lambda s: (1 + s) * e(s)                                   # θ = 2π(r − 1) = 2πs
    lp = loop_mul(loop_inv(alpha), beta)
    return degree(lambda s: lp(s) / abs(lp(s)), n)


# =============================================================================
# 九、自我測試與 Sage 對照
# =============================================================================
def check():
    ss = np.linspace(0, 1, 401)
    # 一
    for s in ss:
        assert abs(ex3_F(s, 0) - EX3_ALPHA(s)) < 1e-12 and abs(ex3_F(s, 1) - EX3_BETA(s)) < 1e-12
    for t in np.linspace(0, 1, 41):
        assert abs(ex3_F(0, t) - 1) < 1e-12 and abs(ex3_F(1, t) - 1) < 1e-12
        for b in ((t + 1) / 2, (t + 3) / 4):                          # 分段處連續
            assert abs(ex3_F(b - 1e-9, t) - ex3_F(b + 1e-9, t)) < 1e-6
    assert abs(ex3_F(0.75, 0.5) - 1) < 1e-12                           # 一半時：先繞一圈，再「繞到 e^{2πi(1 − t)}」
    assert degree(EX3_ALPHA) == 1 == degree(EX3_BETA)
    v = sphere_homotopy((1, 0, 0), (0, 1, 0), 0.5)
    assert np.allclose(v, (math.sqrt(0.5), math.sqrt(0.5), 0))
    assert disc_twist(0, 1.0) == (0, 1.0) and abs(disc_twist(1, 0.3)[1] - 0.3 - TAU) < 1e-12
    # 二
    a = lambda s: e(s)
    b = lambda s: e(2 * s)
    c = lambda s: e(-s)
    L, R = loop_mul(loop_mul(a, b), c), loop_mul(a, loop_mul(b, c))
    for s in ss:
        assert abs(L(s) - R(REPARAM_ASSOC(s))) < 1e-12
        assert abs(loop_mul(const_loop(1), a)(s) - a(REPARAM_E(s))) < 1e-12
        assert abs(loop_mul(a, loop_inv(a))(s) - a(REPARAM_INV(s))) < 1e-12
    assert any(abs(L(s) - R(s)) > 0.1 for s in ss)                    # 不重新參數化就不相等（乘法不結合）
    rot = lambda z, t: z * e(0.3 * t)                                  # 定理 5.17：f = 恆等、g = 轉 0.3 圈、F = 逐步轉
    alpha = lambda s: e(2 * s)
    for s in ss:
        lhs = loop_mul(loop_mul(loop_inv(lambda u: rot(1, u)), alpha), lambda u: rot(1, u))(s)
        assert abs(thm517_H(s, 0, rot, alpha, 1) - lhs) < 1e-9
        assert abs(thm517_H(s, 1, rot, alpha, 1) - rot(alpha(s), 1)) < 1e-9
    for t in np.linspace(0, 1, 21):
        assert abs(thm517_H(0, t, rot, alpha, 1) - e(0.3)) < 1e-9 and abs(thm517_H(1, t, rot, alpha, 1) - e(0.3)) < 1e-9
    # 三
    zs = [e(2.5 * s) for s in np.linspace(0, 1, 801)]
    l1, pieces = lift_uv(zs)
    assert np.allclose(l1, lift_unwrap(zs)) and abs(l1[-1] - 2.5) < 1e-9 and pieces == 6       # 每段約半圈多：U、V 交替
    assert all(degree(lambda s, n=n: e(n * s)) == n for n in (-2, 0, 1, 4))
    ends = lift_homotopy(ex3_F)
    assert all(abs(x - 1) < 1e-9 for x in ends)                        # 同倫的每一列都在 1 結束 ⇒ α、β 同類
    assert {k: degree(prob21(k)) for k in "abc"} == PROB21
    # 四
    K = klein_relations()
    assert K["conj"] and K["a2b2"] and K["nonabelian"]
    assert K["a2"] == aff(1, 0, 0, 1, 0, 2)                            # a² = b² = 往上平移 2
    assert lens_free(5, 2) > 0.1 and lens_free(7, 3) > 0.05
    assert sphere_pieces(lambda s: (math.cos(TAU * s) * 0.3, math.sin(TAU * s) * 0.3, math.sqrt(1 - 0.09))) == 1
    assert sphere_pieces(lambda s: (math.sin(TAU * s), 0.0, math.cos(TAU * s))) == 3   # 經過兩極的大圓：三段
    # 五
    assert np.allclose(retract_G((3, 4), 1), (0.6, 0.8)) and np.allclose(retract_G((3, 4), 0), (3, 4))
    assert dunce_homology() == ([1, 0, 0], [])
    assert strip_boundary_components(twist=False) == 2 and strip_boundary_components(twist=True) == 1
    assert strip_boundary_components(N=5, M=3, twist=True) == 1
    # 六
    x0 = cos_fixed()
    assert abs(x0 - 0.7390851332151607) < 1e-12
    xf = brouwer_fixed()
    assert np.allclose(brouwer_f(xf), xf) and np.linalg.norm(xf) < 1
    for th in np.linspace(0, 1, 13)[:-1]:                              # f 把圓盤送進圓盤
        assert np.linalg.norm(brouwer_f((math.cos(TAU * th), math.sin(TAU * th)))) < 1
    q = retraction_point(brouwer_f((0.5, 0.0)), (0.5, 0.0))
    assert abs(np.linalg.norm(q) - 1) < 1e-12
    q2 = retraction_point(brouwer_f((1.0, 0.0)), (1.0, 0.0))
    assert np.allclose(q2, (1, 0))                                     # 圓上的點不動
    # 七
    for x in POLY_TESTS:
        assert crossings(POLY, P_OUT, x) % 2 == abs(winding_poly(POLY, x))
    assert [crossings(POLY, P_OUT, x) % 2 for x in POLY_TESTS] == [1, 0, 1, 1, 0, 0]
    # 八
    assert [fta_winding(R) for R in FTA_RADII] == [0, 0, 2, 3]
    assert mobius_boundary_degree() == 2
    assert annulus_twist_loop() == 1
    # 九、Sage
    sj = SAGE_DIR / "basic_fund_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        assert S["pi1"]["S2"]["order"] == 1 and S["pi1"]["P2"]["order"] == 2 and S["pi1"]["RP3"]["order"] == 2
        assert sorted(S["pi1"]["T2"]["abelian_invariants"]) == [0, 0] and S["pi1"]["T2"]["abelian"]
        assert sorted(S["pi1"]["K"]["abelian_invariants"]) == [0, 2] and not S["pi1"]["K"]["abelian"]
        assert S["pi1"]["DunceHat"]["order"] == 1 and S["dunce_homology_trivial"]
        assert sorted(S["klein_pres_ab"]["a2b2"]) == sorted(S["klein_pres_ab"]["tu"]) == [0, 2]
        assert S["klein_affine"] == [True, True, True]
        assert S["fta_counts"] == [fta_winding(R) for R in FTA_RADII]
        assert abs(S["cos_fixed"] - x0) < 1e-10
        assert S["degrees"] == [1, 1]
    return sj.exists()


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("bt_fund：同倫、基本群、提升與度數、軌道空間、同倫型、Brouwer、平面分割、習題全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_fund_sage.json）"))
