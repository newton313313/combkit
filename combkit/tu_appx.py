# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_appx.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_appx.py —— Tu《An Introduction to Manifolds》附錄 §A–§E 用到的數學（純 Python，不 import manim，也不 import 別的 tu_ 模組）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TX：from utils import tu_appx as TX
編號、例子 E347–E411 照讀本 ref\ai\tu_reader_appendix.md。慣例：
區間用 Tu 的 ]a, b[；四元數寫 Quat(a, b, c, d) = a + i b + j c + k d（單位在左）；ℍⁿ 是直行向量、純量在右、矩陣左乘；
q = u + j v，u = a + i b，v = c − i d（j 在左，負號不是筆誤）；ℓ_q 的矩陣 M_q = [[u, −v̄], [v, ū]]（讀本記作 ρ(q)，場景一律寫 M_q，
避開單位分解的 ρ_α）；E387 的鐘形 bump 書 §13 也寫 ρ，場景一律寫 β；Thm 13.7 的環帶從 i = 0 起（V₋₁ = V₀ = ∅），讀本 §5 第 7 條。

§A.1–A.3 拓撲、基
    subsets、is_topology(S, T)、all_topologies(n)、homeo_classes(n)、closed_sets、cl、interior、ac、hausdorff、connected、components、
    diag_closed、continuous(f, TX_, TY)        有限空間工具（普查）；CENSUS（n ↦ (拓撲數, 型數)）、OPEN_HIST3、NO_SEVEN
    BAD_UNION、BAD_INTER、GOOD_T、TYPES3、hasse3()   E349 的三個族；3 點 9 型（名字 "abc"）與 Hasse 圖的覆蓋關係
    ball_radius(p)、path347(s)、half_radius(p)、P347、R347   E347：橢圓內最大圓
    in_shrink(x, n)、shrink_stop(x)、enter_n(x)   E348
    cof_inter(F, G)、cof_union(F, G)            E350：開集用「挖掉的有限集」表示
    zset(fns, R)、fq_vanish(f, q)、fq_points(q, n)    E351（有限體反例）
    SIERP、SIERP_S、CHAIN、CHAIN_S、SEP_T、SEP_S、FOUR、FOUR_S    小空間的開集族（Sierpiński、E370 的鏈、E366、E368）
    A_seq(N)、isolate(n, e)                     E352
    cond2(B)、generated(B)、B353、B353b          E353
    cube_side(n)、P354、Q354、d354()、rat_grid(p, half, den)   E354；decreasing(Vs)、is_basis(B, S)、rat_balls(N)   E355
§A.5–A.7 分離、積、連續
    conv(seq, p, T)、two_origin_n(eps)、cof_tail(F)     E357
    rect_inter(U1, V1, U2, V2)、square_half(p)   E358
    floor_map、sierp_maps()、delta_x2(p, eps)、worst_x2(p, d)   E359；bend_pt(t, s)、circle_gap(n)   E360
§A.8–A.9 緊緻
    greedy_cover()、r361(x)、miss_361(N)、d_n(n)、sep_pair(x, p)、tube_bound(y)、cantor(k)、HB_TABLE、L_fun(x, cover)、fits(lo, hi, cover)、COVER2、COVER3
§A.10–A.13 連通、閉包、序列
    CONN3、CONN4、bisect(f, a, b, n)、cubic367、T367、g367、ANTIPODE、FOUR、FOUR_S
    sine_pts(x0, x1, per_osc)、x_plus(n)、x_minus(n)、extrema(eps)、COMP_TABLE      E369
    in_A370、in_cl370、in_ac370、in_int370、in_bd370、CL_TABLE、trunc_sqrt2(i)      E370、E372
§B 反函數
    iterates(T, x0, n)、cobweb(T, x0, n)、COS_STAR、COS_L、apriori_n(eps)、actual_n(eps)    E376
    f377、frozen377(y, n)、newton377(y, n)、ROOT377     E377；f378、J378、P378、Q378、A378_INV、frozen378(n)、SQRT378、JINV378    E378
    f379、slope379(x, y)、F379、g379、patch379(t, w, mode)、blend(s, p, q)    E379；h380(x)、h380p(y)      E380
    SPHERE381、C381、R381、circle381(t)、T381（(1,1,2) 的參數）、h381(x)、DEG381、J381(p)      E381
    f382、G382、Ginv382、fG382、F382、rank382(x, y)、g382、rank_g382(x, y)、minors(A, k)、rk(A)、M383、SV383、D1_B4、F_B4(x)    E382、E383
§C 單位分解
    compact_closure(a, b)、B385(i)、prop_c2(m)、in_K(x, i)、in_O(x, l)    E384–E386（i、ℓ 從 0 起）
    f_tu、g_tu、bump(t)、psi(x, n)、sum_psi(x)、phi(x, n)、psi_norm(x, n, s)、supp387     E387（畫面把 bump 寫 β）
    psi388(th, k)、rho388(th, k)、TH388、C388     E388；rho_A(x)、rho_B(x)    E389
    V390(i)、O390(x, l)、mult390(x)、count133(x, N)     E390
§D 線性代數
    c391(v)、comp_point(d, c)、A393、KER393、rowops394()、RREF394、NULL394、coords395(x)、mod395(p)、TIMES395、decomp397(v)、perp_decomp(v, w)、phi398(x)、witness398(v)
§E 四元數
    Quat（整數、Fraction 精確；.conj、.n2、.inv、.t、.close）、ONE、I_、J_、K_、UNITS、Q8、P400、Q400、R400、P401、Q401（Fraction 版）、uv(q)、from_uv(u, v)、mat_q(q)（M_q）、qmat_mul、qmat_conjT、qinner、left_mul_cycle(g, start)
    rot(q, v)、rot_matrix(q)、from_axis(n, θ)、axis_angle(q)、seq_rotation(s, steps)、shrink_loop(s, n)、slice_quat(p)     E404（T3403）
    stereo(q)、hopf_fiber(q0, n)、HOPF_BASES、SIDE_P、SIDE_RIGHT     E405（S³ 的球極投影、右乘）
    r_j(q)、inner_parts(x, y)、h_to_c(A)、J_n(n)、A409、W409、W409R2、random_sp2(seed)、dim_sp(n)、dim_u_cap(n)、A_JA_detJ(A)
檔尾自我測試：python utils/tu_appx.py（在 codes\ 裡）。
"""
import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr
from functools import lru_cache

import numpy as np
import sympy as sp
from scipy import optimize

PI = math.pi


def _near(a, b, tol=1e-9):
    return abs(a - b) < tol


# ============================================================================= §A 有限空間
def subsets(S):
    S = list(S)
    for r in range(len(S) + 1):
        for c in itertools.combinations(S, r):
            yield frozenset(c)


def is_topology(S, T):
    S = frozenset(S)
    T = set(map(frozenset, T))
    if frozenset() not in T or S not in T:
        return False
    return all(a | b in T and a & b in T for a in T for b in T)            # 有限：兩兩封閉就夠


@lru_cache(maxsize=None)
def all_topologies(n):
    """{0..n−1} 上的全部拓撲（n = 4 約 1 秒；場景用 CENSUS 就好）。"""
    S = frozenset(range(n))
    mids = [s for s in subsets(S) if s and s != S]
    out = []
    for mask in range(1 << len(mids)):
        T = {frozenset(), S} | {mids[i] for i in range(len(mids)) if mask >> i & 1}
        if is_topology(S, T):
            out.append(frozenset(T))
    return tuple(out)


def homeo_classes(n):
    """同胚型的代表（每型取最先遇到的）。"""
    seen, reps = set(), []
    for T in all_topologies(n):
        if T in seen:
            continue
        reps.append(T)
        for p in itertools.permutations(range(n)):
            seen.add(frozenset(frozenset(p[i] for i in U) for U in T))
    return reps


def closed_sets(S, T):
    S = frozenset(S)
    return [S - U for U in T]


def cl(S, T, A):
    r = frozenset(S)
    for F in closed_sets(S, T):
        if frozenset(A) <= F:
            r &= F
    return r


def interior(S, T, A):
    r = frozenset()
    for U in T:
        if U <= frozenset(A):
            r |= U
    return r


def ac(S, T, A):
    A = frozenset(A)
    return frozenset(p for p in S if all(((U & A) - {p}) for U in T if p in U))


def hausdorff(S, T):
    return all(any(x in U and y in V and not (U & V) for U in T for V in T) for x, y in itertools.combinations(S, 2))


def connected(S, T):
    S = frozenset(S)
    return not any(U and U != S and (S - U) in T for U in T)


def components(S, T):
    """分量（Prop A.44：含 x 的所有連通子集之並）。"""
    S = frozenset(S)
    comp = {}
    for x in S:
        C = frozenset({x})
        for A in subsets(S):
            if x in A and connected(A, {U & A for U in T}):
                C |= A
        comp[x] = C
    return set(comp.values())


def diag_closed(S, T):
    return all(any(x in U and y in V and not (U & V) for U in T for V in T) for x, y in itertools.product(S, S) if x != y)


def continuous(f, TX_, TY):
    """f：dict；開集的原像都開（Prop A.23）。"""
    return all(frozenset(x for x in f if f[x] in V) in set(TX_) for V in TY)


CENSUS = {1: (1, 1), 2: (4, 3), 3: (29, 9), 4: (355, 33)}                       # n ↦ (拓撲數, 同胚型數)
OPEN_HIST3 = {2: 1, 3: 6, 4: 9, 5: 6, 6: 6, 8: 1}                               # 開集數 ↦ 拓撲數；沒有 7
_f = lambda *sets: [frozenset(s) for s in sets]     # noqa: E731
BAD_UNION = _f("", "a", "b", "abc")                                             # 缺 {a}∪{b}
BAD_INTER = _f("", "ab", "bc", "abc")                                           # 缺 {b}
GOOD_T = _f("", "a", "ab", "abc")
SIERP_S = ("a", "b")
SIERP = _f("", "b", "ab")                                                       # Sierpiński：開集 ∅, {b}, {a,b}（書外的名稱）
CHAIN_S = "abc"
CHAIN = _f("", "a", "ab", "abc")                                                # E370 的鏈
FOUR_S = "abcd"
FOUR = sorted({frozenset().union(*c) if c else frozenset() for r in range(5) for c in itertools.combinations(_f("a", "ab", "c", "cd"), r)} | {frozenset("abcd")}, key=lambda s: (len(s), sorted(s)))
SEP_S = "abc"
SEP_T = _f("", "c", "ac", "bc", "abc")                                          # E366：分離的 U∩V ≠ ∅（交於 c ∉ A）


def _names(T):
    return frozenset(frozenset("abc"[i] for i in U) for U in T)


def _types3():
    out = []
    for T in homeo_classes(3):
        forms = []
        for p in itertools.permutations(range(3)):
            forms.append(frozenset(frozenset(p[i] for i in U) for U in T))
        key = lambda F: (sorted(sorted(U) for U in F))                         # noqa: E731
        out.append(_names(min(forms, key=key)))
    return sorted(out, key=lambda F: (len(F), sorted(sorted(U) for U in F)))


TYPES3 = _types3()


def hasse3():
    """(TYPES3, 覆蓋邊 [(i, j)])：i 型某個重排 ⊊ j 型，且中間沒有別的型；由粗到細。場景依開集數分層排。"""
    n = len(TYPES3)
    perms = [dict(zip("abc", p)) for p in itertools.permutations("abc")]

    def below(i, j):
        if i == j:
            return False
        return any(frozenset(frozenset(m[c] for c in U) for U in TYPES3[i]) < TYPES3[j] for m in perms)

    lt = [[below(i, j) for j in range(n)] for i in range(n)]
    edges = [(i, j) for i in range(n) for j in range(n) if lt[i][j] and not any(lt[i][k] and lt[k][j] for k in range(n))]
    return TYPES3, edges


# ----------------------------------------------------------------------------- E347
P347, R347 = (1.0, 0.25), 0.5852


def ball_radius(p):
    """橢圓 x²/4 + y² < 1 內的點 p 到邊界的距離（最大內切圓半徑）。"""
    px, py = float(p[0]), float(p[1])
    ts = np.linspace(0, 2 * PI, 721)
    d = np.hypot(2 * np.cos(ts) - px, np.sin(ts) - py)
    t0 = ts[int(np.argmin(d))]
    res = optimize.minimize_scalar(lambda t: math.hypot(2 * math.cos(t) - px, math.sin(t) - py), bounds=(t0 - 0.02, t0 + 0.02),
                                   method="bounded", options={"xatol": 1e-9})
    return float(res.fun)


def path347(s):
    """s = 0 在 (1, ¼)；走一圈並往外，s = 1 時離邊界很近（ball_radius → 小）。"""
    a0 = math.atan2(0.25, 0.5)
    r0 = math.hypot(0.5, 0.25)
    r = r0 + (0.985 - r0) * s * s
    a = a0 + 2 * PI * s
    return (2 * r * math.cos(a), r * math.sin(a))


def half_radius(p):
    return p[1]


# ----------------------------------------------------------------------------- E348、E350、E351
def in_shrink(x, n):
    return -Fr(1, n) < x < Fr(1, n)


def shrink_stop(x):
    """x ≠ 0 還在 ]−1/n, 1/n[ 裡的最大 n。"""
    return max(n for n in range(1, 100000) if in_shrink(x, n)) if abs(x) > Fr(1, 100000) else None


def enter_n(x):
    """x > 0 進入 [1/n, 1] 的最小 n。"""
    return math.ceil(Fr(1) / x)


def cof_inter(F, G):
    return set(F) | set(G)


def cof_union(F, G):
    return set(F) & set(G)


def zset(fns, R=3):
    """格點 [−R, R]² 上 fns 的公共零點。"""
    return {(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if all(f(a, b) == 0 for f in fns)}


def fq_vanish(f, q):
    """f 在 𝔽_q 上處處為 0？（E351：非零多項式也可能處處為 0，Example A.18 要 K 無窮）"""
    return all(f(a) % q == 0 for a in range(q))


def fq_points(q, n):
    return list(itertools.product(range(q), repeat=n))


# ----------------------------------------------------------------------------- E352–E355
def A_seq(N):
    return [Fr(0)] + [Fr(1, n) for n in range(1, N + 1)]


def isolate(n, e, N=400):
    """A = {0} ∪ {1/k} 落在 ]1/n − e, 1/n + e[ 裡的點。"""
    return [q for q in A_seq(N) if Fr(1, n) - e < q < Fr(1, n) + e]


B353 = _f("ab", "bc")
B353b = _f("ab", "bc", "b")


def cond2(B):
    """Prop A.8 (ii)。"""
    return all(any(p in W and W <= X & Y for W in B) for X, Y in itertools.product(B, B) for p in X & Y)


def generated(B):
    out = {frozenset()}
    for r in range(1, len(B) + 1):
        for c in itertools.combinations(B, r):
            out.add(frozenset().union(*c))
    return out


def cube_side(n):
    return math.sqrt(n)


P354 = (math.sqrt(2), PI)
Q354 = (1.41, 3.14)


def d354():
    return math.hypot(P354[0] - Q354[0], P354[1] - Q354[1])


def rat_grid(p, half, den):
    """p 周圍 half 內、座標為 k/den 的點（E354 的有理點）。"""
    xs = [k / den for k in range(math.ceil((p[0] - half) * den), math.floor((p[0] + half) * den) + 1)]
    ys = [k / den for k in range(math.ceil((p[1] - half) * den), math.floor((p[1] + half) * den) + 1)]
    return [(a, b) for a in xs for b in ys]


def decreasing(Vs):
    """U_i = V_1 ∩ … ∩ V_i（區間 (lo, hi)）。"""
    lo, hi = Fr(-10**9), Fr(10**9)
    out = []
    for a, b in Vs:
        lo, hi = max(lo, Fr(a)), min(hi, Fr(b))
        out.append((lo, hi))
    return out


def is_basis(B, S):
    """B 是離散空間 S 的基？（E355）"""
    T = set(subsets(S))
    return all(any(x in W and W <= U for W in B) for U in T for x in U)


def rat_balls(N):
    """ℝ¹ 上分子分母絕對值 ≤ N 的有理球數：有理心數 × 正有理徑數。"""
    def rats(pos):
        return {Fr(a, b) for b in range(1, N + 1) for a in range(-N, N + 1) if not pos or a > 0}
    return len(rats(False)) * len(rats(True))


# ============================================================================= §A.5–A.7
def conv(seq, p, T, tail=50):
    """尾巴落在 p 的每個鄰域裡（有限空間、週期序列用）。"""
    return all(all(s in U for s in seq[-tail:]) for U in T if p in U)


def two_origin_n(eps):
    """雙原點直線：1/n 進入 ε 鄰域的第一個 n。"""
    return math.floor(1 / Fr(eps)) + 1


def cof_tail(F):
    """余有限 ℝ：x_n = n 從這個 N 起避開有限集 F。"""
    return max(F) + 1


def rect_inter(U1, V1, U2, V2):
    """(U1×V1) ∩ (U2×V2) 與面積。"""
    u = (max(U1[0], U2[0]), min(U1[1], U2[1]))
    v = (max(V1[0], V2[0]), min(V1[1], V2[1]))
    return u, v, (u[1] - u[0]) * (v[1] - v[0])


def square_half(p):
    return (1 - math.hypot(p[0], p[1])) / 2


def floor_map(x):
    return math.floor(x)


def sierp_maps():
    """Sierpiński 到自身的 4 個映射：(f(a), f(b), 是否連續)。"""
    return [(fa, fb, continuous({"a": fa, "b": fb}, SIERP, SIERP)) for fa, fb in itertools.product(SIERP_S, SIERP_S)]


def delta_x2(p, eps):
    """x² 在 p > 0 的 δ = min(1, ε/(2p+1))：|x − p| < δ ⇒ |x² − p²| ≤ 2pδ + δ² < ε。"""
    return min(Fr(1), Fr(eps) / (2 * Fr(p) + 1))


def worst_x2(p, d):
    return 2 * Fr(p) * d + d * d


def bend_pt(t, s):
    """E360：t ∈ [0, 2π] 的線段（s = 0，水平，t 向右，中點在 (−1, 0)）彎成單位圓（s = 1，f(t) = (cos t, sin t)）。弧長保持。"""
    u = t - PI
    s = max(float(s), 1e-6)
    x, y = (1 - math.cos(u * s)) / s, -math.sin(u * s) / s          # 相對 (−1, 0)，切線朝下
    a = (1 - s) * PI / 2                                            # s 從 1 到 0 把切線轉到朝右
    return (-1 + x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a))


def circle_gap(n):
    t = 2 * PI - 1 / n
    return math.hypot(math.cos(t) - 1, math.sin(t))


# ============================================================================= §A.8–A.9 緊緻
def r361(c):
    return (1 + c) / 10


def greedy_cover():
    """E361：中心取 1/100 格點，r(x) = (1+x)/10，貪婪往右蓋 [0, 1]。回傳 [(中心, 左端, 右端)]。"""
    grid = [Fr(k, 100) for k in range(101)]
    chosen = [Fr(0)]
    cur = chosen[0] + r361(chosen[0])
    while cur <= 1:
        best = max((x for x in grid if x - r361(x) < cur), key=lambda x: x + r361(x))
        chosen.append(best)
        cur = best + r361(best)
    return [(c, c - r361(c), c + r361(c)) for c in chosen]


def miss_361(N):
    """]1/2,1[ ∪ … ∪ ]1/N,1[ = ]1/N, 1[ 漏掉的點。"""
    return Fr(1, 2 * N)


def d_n(n):
    """E362：1/n 的孤立區間半徑。"""
    return Fr(1, 2 * n * (n + 1))


def sep_pair(x, p=2):
    """E363：K 的點 x 與 p 的分離球：(U_x, V_x)，半徑 (p − x)/2。"""
    r = (Fr(p) - Fr(x)) / 2
    return (Fr(x) - r, Fr(x) + r), (Fr(p) - r, Fr(p) + r)


def tube_bound(y):
    return Fr(1, 1 + y * y) if isinstance(y, int) else 1 / (1 + y * y)


def cantor(k):
    """第 k 步的區間 [(a, b)]（Fraction）。"""
    out = [(Fr(0), Fr(1))]
    for _ in range(k):
        out = [q for a, b in out for q in ((a, a + (b - a) / 3), (b - (b - a) / 3, b))]
    return out


HB_TABLE = [("[0,1]", True, True, True), ("]0,1[", False, True, False), (r"\mathbb Z", True, False, False), (r"[0,\infty[", True, False, False),
            ("zh:Cantor 集", True, True, True), ("O(2)", True, True, True), (r"SL(2,\mathbb R)", True, False, False)]       # 集合、閉、有界、緊
COVER2 = [(Fr(-1, 10), Fr(3, 5)), (Fr(2, 5), Fr(11, 10))]
COVER3 = [(Fr(-1, 10), Fr(2, 5)), (Fr(3, 10), Fr(7, 10)), (Fr(3, 5), Fr(11, 10))]


def L_fun(x, cover):
    """L(x) = max_i dist(x, 補集)（E373，覆蓋成員是 (a, b)）。"""
    return max(min(x - a, b - x) for a, b in cover if a < x < b)


def fits(lo, hi, cover):
    """[lo, hi] 整段落在某一個成員裡？"""
    return any(a < lo and hi < b for a, b in cover)


# ============================================================================= §A.10–A.13
CONN3, CONN4 = (19, 29), (233, 355)


def bisect(f, a, b, n):
    """二分 n 步：回傳 [(a, b, 中點)]（Fraction）。"""
    a, b = Fr(a), Fr(b)
    out = []
    for _ in range(n):
        m = (a + b) / 2
        out.append((a, b, m))
        if f(m) < 0:
            a = m
        else:
            b = m
    return out, (a, b)


def cubic367(q):
    return q**3 - q - 1


ROOT367 = optimize.brentq(lambda q: q**3 - q - 1, 1, 2, xtol=1e-12)


def T367(th):
    return np.cos(th) + 0.5 * np.cos(2 * th) + 0.3 * np.sin(th)


def g367(th):
    """T(θ) − T(θ+π) = 2cos θ + 0.6 sin θ。"""
    return 2 * np.cos(th) + 0.6 * np.sin(th)


ANTIPODE = optimize.brentq(g367, 0, PI, xtol=1e-13)


def sine_pts(x0, x1, per_osc=14):
    """sin(1/x) 在 [x0, x1] 的取樣（1/x 等距，所以每個震盪點數相同）。點數 ≈ per_osc × (1/x0 − 1/x1)/2π；x 遞增。"""
    n = int((1 / x0 - 1 / x1) / (2 * PI) * per_osc) + 2
    u = np.linspace(1 / x1, 1 / x0, n)
    return (1 / u)[::-1], np.sin(u)[::-1]


def x_plus(n):
    return 1 / (PI / 2 + 2 * PI * n)


def x_minus(n):
    return 1 / (-PI / 2 + 2 * PI * n)


def extrema(eps):
    """[ε, 1] 上 sin(1/x) 的極值個數。"""
    k = 0
    while 1 / (PI / 2 + k * PI) >= eps:
        k += 1
    return k


COMP_TABLE = [(r"\mathbb R-\{0\}", 2, 2), ("S^1", 1, 1), (r"GL(2,\mathbb R)", 2, 2), (r"\Gamma", 1, 2)]     # 集合、分量數、路徑分量數（Γ 是 sine curve，讀本記作 T）


def in_A370(q):
    return 0 <= q < 1 or q == 2


def in_cl370(q):
    return 0 <= q <= 1 or q == 2


def in_ac370(q):
    return 0 <= q <= 1


def in_int370(q):
    return 0 < q < 1


def in_bd370(q):
    return q in (0, 1, 2)


CL_TABLE = [(r"[0,1[\,\cup\{2\}", r"[0,1]\cup\{2\}", "[0,1]", "]0,1[", r"\{0,1,2\}"), ("]0,1[", "[0,1]", "[0,1]", "]0,1[", r"\{0,1\}"),
            (r"\{\frac1n\}", r"\{\frac1n\}\cup\{0\}", r"\{0\}", r"\varnothing", r"\{\frac1n\}\cup\{0\}"),
            (r"\mathbb Z", r"\mathbb Z", r"\varnothing", r"\varnothing", r"\mathbb Z"), (r"\mathbb Q", r"\mathbb R", r"\mathbb R", r"\varnothing", r"\mathbb R")]


def trunc_sqrt2(i):
    """√2 截到小數 i 位（Fraction）：a₁ = 1.4、a₂ = 1.41、…"""
    return Fr(math.isqrt(2 * 10 ** (2 * i)), 10**i)


# ============================================================================= §B 反函數
def iterates(T, x0, n):
    out = [x0]
    for _ in range(n):
        out.append(T(out[-1]))
    return out


def cobweb(T, x0, n):
    """蛛網折線的頂點：(x0, 0)、(x0, T x0)、(T x0, T x0)、(T x0, T² x0)、…"""
    pts = [(x0, 0.0)]
    a = x0
    for _ in range(n):
        b = T(a)
        pts += [(a, b), (b, b)]
        a = b
    return pts


COS_STAR = optimize.brentq(lambda q: math.cos(q) - q, 0, 1, xtol=1e-14)
COS_L = math.sin(1)


def apriori_n(eps):
    """先驗界 Lⁿ/(1−L)·|x₁−x₀| < eps 的最小 n（x₀ = 1）。"""
    d = abs(math.cos(1) - 1)
    n = 0
    while COS_L**n / (1 - COS_L) * d >= eps:
        n += 1
    return n


def actual_n(eps):
    xs = iterates(math.cos, 1.0, 80)
    return next(k for k, a in enumerate(xs) if abs(a - COS_STAR) < eps)


def f377(q):
    return q * q + q


ROOT377 = (-1 + math.sqrt(11)) / 2


def frozen377(y, n, a=1.0, A=3.0):
    """x ↦ x + (y − f(x))/A：斜率固定 3 的割線台階。"""
    out = [a]
    for _ in range(n):
        out.append(out[-1] + (y - f377(out[-1])) / A)
    return out


def newton377(y, n, a=1.0):
    out = [a]
    for _ in range(n):
        q = out[-1]
        out.append(q - (f377(q) - y) / (2 * q + 1))
    return out


def f378(v):
    return np.array([v[0] * v[0] - v[1] * v[1], 2 * v[0] * v[1]])


def J378(v):
    return np.array([[2 * v[0], -2 * v[1]], [2 * v[1], 2 * v[0]]])


P378, Q378 = np.array([1.0, 1.0]), np.array([0.5, 2.5])
A378_INV = np.linalg.inv(J378(P378))


def frozen378(n):
    out = [P378.copy()]
    for _ in range(n):
        out.append(out[-1] + A378_INV @ (Q378 - f378(out[-1])))
    return out


_s378 = cmath.sqrt(complex(0.5, 2.5))
SQRT378 = np.array([_s378.real, _s378.imag])
JINV378 = np.linalg.inv(J378(SQRT378))


def f379(p):
    return p[0] * p[0] + p[1] * p[1] - 1


def slope379(px, py):
    """h′ = −f_x/f_y（f_y ≠ 0）。"""
    return -px / py


def F379(p):
    return (p[0], f379(p))


def g379(u, v):
    """上半部的 F⁻¹ = (u, g(u, v))。"""
    return math.sqrt(1 + v - u * u)


def blend(s, p, q):
    """畫 F 把圖形拉直時用的線性內插：(1−s)p + s q。"""
    return ((1 - s) * p[0] + s * q[0], (1 - s) * p[1] + s * q[1])


def patch379(t, w=0.35, mode="y"):
    """圓上 (cos t, sin t) 附近的局部圖形：mode "y"：y = h(x)（寬度被 |x| = 1 夾住，趨近 (±1,0) 時寬度 → 0）；mode "x"：x = h(y)，同理。回傳 n×2 陣列或 None。"""
    a, b = math.cos(t), math.sin(t)
    if mode == "y":
        hw = min(w, 0.9 * (1 - abs(a)))
        if hw < 1e-3 or abs(b) < 1e-9:
            return None
        xs = np.linspace(a - hw, a + hw, 41)
        return np.column_stack([xs, math.copysign(1, b) * np.sqrt(1 - xs * xs)])
    hw = min(w, 0.9 * (1 - abs(b)))
    if hw < 1e-3 or abs(a) < 1e-9:
        return None
    ys = np.linspace(b - hw, b + hw, 41)
    return np.column_stack([math.copysign(1, a) * np.sqrt(1 - ys * ys), ys])


def h380(q):
    """y³ + y = x 的實根（Cardano）。"""
    d = math.sqrt(q * q / 4 + 1 / 27)
    return np.cbrt(q / 2 + d) + np.cbrt(q / 2 - d)


h380p = lambda yy: 1 / (3 * yy * yy + 1)     # noqa: E731


SPHERE381 = math.sqrt(6)
C381 = np.array([4 / 3, 4 / 3, 4 / 3])
R381 = math.sqrt(6 - 16 / 3)
_e1 = np.array([1, -1, 0]) / math.sqrt(2)
_e2 = np.array([1, 1, -2]) / math.sqrt(6)


def circle381(t):
    """球面 x²+y²+z²=6 與平面 x+y+z=4 的交圓。t381 給出 (1, 1, 2) 的參數。"""
    return C381 + R381 * (math.cos(t) * _e1 + math.sin(t) * _e2)


T381 = math.atan2(float((np.array([1, 1, 2]) - C381) @ _e2), float((np.array([1, 1, 2]) - C381) @ _e1))


def h381(q):
    """含 (1, 1, 2) 的那支：(y, z) = h(x)，y < z。"""
    s, p = 4 - q, ((4 - q)**2 - (6 - q * q)) / 2
    d = math.sqrt(s * s - 4 * p)
    return (s - d) / 2, (s + d) / 2


DEG381 = [(2, 1, 1), (Fr(2, 3), Fr(5, 3), Fr(5, 3))]


def J381(p):
    """對 (y, z) 的 Jacobian 行列式 2y − 2z。"""
    return 2 * p[1] - 2 * p[2]


def f382(p):
    return (p[0] + p[1], (p[0] + p[1])**2)


def G382(p):
    return (p[0] + p[1], p[1])


def Ginv382(p):
    return (p[0] - p[1], p[1])


def fG382(p):
    return (p[0], p[0] * p[0])


def F382(p):
    return (p[0], p[1] - p[0] * p[0])


def rank382(px, py):
    s = px + py
    return int(np.linalg.matrix_rank(np.array([[1.0, 1.0], [2 * s, 2 * s]])))


def g382(p):
    return (p[0], p[0] * p[1])


def rank_g382(px, py):
    return int(np.linalg.matrix_rank(np.array([[1.0, 0.0], [py, px]])))


def minors(A, k):
    A = sp.Matrix(A)
    return [A[list(r), list(c)].det() for r in itertools.combinations(range(A.rows), k) for c in itertools.combinations(range(A.cols), k)]


def rk(A):
    return sp.Matrix(A).rank()


M383 = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
SV383 = np.linalg.svd(M383, compute_uv=False)
D1_B4 = (-1, 1)


def F_B4(q):
    return [[q, 1], [1, q]]


# ============================================================================= §C 單位分解
def compact_closure(a, b):
    """M = ]0, 1[：]a, b[ 在 M 中的閉包緊 ⇔ 0 < a 且 b < 1。"""
    return a > 0 and b < 1


def B385(i):
    """ℝ 的基：B₁ = ]−1,1[，B₂ₖ = ]k−1,k+1[，B₂ₖ₊₁ = ]−k−1,−k+1[。"""
    if i == 1:
        return (-1, 1)
    k = i // 2
    return (k - 1, k + 1) if i % 2 == 0 else (-k - 1, -k + 1)


def prop_c2(m):
    """Prop C.2 的演算法跑 m 步：回傳 (i_1..i_m, V_1..V_{m+1})。"""
    def covers(lo, hi, n):
        ks = [lo + Fr(j, 2) for j in range(int((hi - lo) * 2) + 1)]              # 端點是整數，半整數取樣就夠
        return all(any(B385(i)[0] < q < B385(i)[1] for i in range(1, n + 1)) for q in ks)

    V = [B385(1)]
    im = []
    for k in range(1, m + 1):
        i = max(k + 1, im[-1] if im else 2)
        while not covers(*V[-1], i):
            i += 1
        im.append(i)
        V.append((min(B385(j)[0] for j in range(1, i + 1)), max(B385(j)[1] for j in range(1, i + 1))))
    return im, V


def in_K(q, i):
    """M = ℝ，V_i = ]−i, i[：緊環帶 K_i = cl(V_{i+1}) − V_i（i = 0：cl V₁，修正版才有）。"""
    return abs(q) <= i + 1 and (i == 0 or abs(q) >= i)


def in_O(q, l):
    """開環帶 O_ℓ = V_{ℓ+2} − cl(V_{ℓ−1})，V₋₁ = V₀ = ∅。"""
    return abs(q) < l + 2 and (l - 1 <= 0 or abs(q) > l - 1)


def f_tu(u):
    u = np.asarray(u, dtype=float)
    out = np.zeros_like(u)
    m = u > 0
    out[m] = np.exp(-1 / u[m])
    return out


def g_tu(u):
    u = np.asarray(u, dtype=float)
    return f_tu(u) / (f_tu(u) + f_tu(1 - u))


def bump(u, a=0.5, b=0.9):
    """書 §13 的 ρ（畫面寫 β）：|u| ≤ a 為 1，|u| ≥ b 為 0。"""
    u = np.asarray(u, dtype=float)
    return 1 - g_tu((u * u - a * a) / (b * b - a * a))


supp387 = 0.9


def psi(q, n):
    return bump(np.asarray(q, dtype=float) - n)


def _ns(q):
    q = np.asarray(q, dtype=float)
    lo, hi = int(np.floor(q.min())) - 2, int(np.ceil(q.max())) + 2
    return range(lo, hi + 1)


def sum_psi(q):
    q = np.asarray(q, dtype=float)
    return sum(psi(q, n) for n in _ns(q))


def phi(q, n):
    return psi(q, n) / sum_psi(q)


def psi_norm(q, n, s):
    """由 ψ_n（s = 0）到 φ_n = ψ_n/Σψ（s = 1）的連續內插；分母 (1−s) + sΣψ 恆正。"""
    return psi(q, n) / ((1 - s) + s * sum_psi(q))


TH388 = (0.0, 2 * PI / 3, 4 * PI / 3)
C388 = math.cos(5 * PI / 12)


def psi388(th, k):
    return f_tu(np.cos(np.asarray(th, dtype=float) - TH388[k]) - C388)


def rho388(th, k):
    return psi388(th, k) / sum(psi388(th, j) for j in range(3))


def rho_A(q):
    q = np.asarray(q, dtype=float)
    return sum(phi(q, n) for n in _ns(q) if n <= 0)


def rho_B(q):
    q = np.asarray(q, dtype=float)
    return sum(phi(q, n) for n in _ns(q) if n >= 1)


def V390(i):
    """M = ]0, 1[：V_i = ]1/(i+2), 1 − 1/(i+2)[（i ≥ 1），否則空。回傳 (a, b) 或 None。"""
    return None if i <= 0 else (Fr(1, i + 2), 1 - Fr(1, i + 2))


def O390(q, l):
    """q ∈ O_ℓ = V_{ℓ+2} − cl(V_{ℓ−1})？"""
    v, w = V390(l + 2), V390(l - 1)
    return v[0] < q < v[1] and not (w is not None and w[0] <= q <= w[1])


def mult390(q, L=None):
    return sum(O390(q, l) for l in range(0, (L or 410)))


def count133(q, N):
    """Example 13.3 風味：r = a/n ∈ [0, 2]、n ≤ N 的 ]r − 1/n, r + 1/n[ 含 q 的個數。"""
    return sum(1 for n in range(1, N + 1) for a in range(0, 2 * n + 1) if abs(Fr(a, n) - q) < Fr(1, n))


# ============================================================================= §D 線性代數
def c391(v):
    """W = span(1, 2) 的不變量 c(x, y) = y − 2x。"""
    return v[1] - 2 * v[0]


def comp_point(d, c):
    """span(d) 與 coset c(x, y) = c 的交點：(點, 參數 t)。"""
    t = Fr(c) / (Fr(d[1]) - 2 * Fr(d[0]))
    return (t * d[0], t * d[1]), t


A393 = [[1, 2, 3], [4, 5, 6]]
KER393 = (1, -2, 1)


def mat_vec(A, v):
    return tuple(sum(a * b for a, b in zip(r, v)) for r in A)


A394 = [[1, 2, 0, 3, 1], [2, 4, 1, 8, 3], [1, 2, 1, 5, 2], [3, 6, 1, 11, 4]]


def rowops394():
    """[(說明, 矩陣)]：R₂−2R₁、R₃−R₁、R₄−3R₁，再 R₃−R₂、R₄−R₂。"""
    M = [r[:] for r in A394]
    out = [("A", [r[:] for r in M])]
    for lab, i, k, c in ((r"R_2-2R_1", 1, 0, 2), (r"R_3-R_1", 2, 0, 1), (r"R_4-3R_1", 3, 0, 3), (r"R_3-R_2", 2, 1, 1), (r"R_4-R_2", 3, 1, 1)):
        M[i] = [a - c * b for a, b in zip(M[i], M[k])]
        out.append((lab, [r[:] for r in M]))
    return out


RREF394 = [[1, 2, 0, 3, 1], [0, 0, 1, 2, 1], [0] * 5, [0] * 5]
PIVOT394 = (0, 2)
NULL394 = [(-2, 1, 0, 0, 0), (-3, 0, -2, 1, 0), (-1, 0, -1, 0, 1)]


def coords395(q):
    """ℝ⁴ 在基 w₁ = (1,1,0,0)、w₂ = (0,1,1,0)、v₁ = e₃、v₂ = e₄ 下的座標。"""
    B = sp.Matrix([[1, 0, 0, 0], [1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]])
    return tuple(B.LUsolve(sp.Matrix(q)))


_t = sp.symbols("t")


def mod395(p):
    """p(t) 除以 t²+1：(商, 餘)。"""
    return sp.div(p, _t**2 + 1, _t)


TIMES395 = (2 * _t + 1, 3 * _t - 4, -5 * _t - 10)


def decomp397(v):
    """ℝ³ = xy 平面 ⊕ span(1,1,1)：v = a + s(1,1,1)，回傳 (a, s)。"""
    s = v[2]
    return (v[0] - s, v[1] - s, 0), s


def perp_decomp(v, w):
    """v = t·w + (v − t·w)，正交分解（有限維）。"""
    t = Fr(v[0] * w[0] + v[1] * w[1], w[0] * w[0] + w[1] * w[1])
    return t, (v[0] - t * w[0], v[1] - t * w[1])


def phi398(q):
    """φ(x) = Σ xᵢ 2^{−i}（i 從 1 起）。"""
    return sum(Fr(c, 2 ** (i + 1)) for i, c in enumerate(q))


def witness398(v):
    """有限支撐 v ≠ 0：i 是最後非零位（0 起算），e_i − 2e_{i+1} ∈ W 且與 v 內積 = v_i ≠ 0。回傳 (w, 內積)。"""
    i = max(k for k, c in enumerate(v) if c)
    w = [0] * (i + 2)
    w[i], w[i + 1] = 1, -2
    return w, sum(a * b for a, b in zip(v, w))


# ============================================================================= §E 四元數
class Quat:
    """q = a + i b + j c + k d；係數可以是 int、Fraction、float、sympy。"""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = a, b, c, d

    def __add__(s, o):
        o = o if isinstance(o, Quat) else Quat(o)
        return Quat(s.a + o.a, s.b + o.b, s.c + o.c, s.d + o.d)

    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, Quat) else Quat(o)
        return Quat(s.a - o.a, s.b - o.b, s.c - o.c, s.d - o.d)

    def __neg__(s):
        return Quat(-s.a, -s.b, -s.c, -s.d)

    def __mul__(s, o):
        if not isinstance(o, Quat):
            return Quat(s.a * o, s.b * o, s.c * o, s.d * o)
        a, b, c, d = s.t()
        e, f, g, h = o.t()
        return Quat(a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g, a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)

    def __rmul__(s, o):
        return Quat(o * s.a, o * s.b, o * s.c, o * s.d)

    def conj(s):
        return Quat(s.a, -s.b, -s.c, -s.d)

    def n2(s):
        return s.a**2 + s.b**2 + s.c**2 + s.d**2

    def inv(s):
        n = s.n2()
        return Quat(s.a / n, -s.b / n, -s.c / n, -s.d / n)

    def t(s):
        return (s.a, s.b, s.c, s.d)

    def __eq__(s, o):
        o = o if isinstance(o, Quat) else Quat(o)
        return s.t() == o.t()

    def __hash__(s):
        return hash(s.t())

    def close(s, o, tol=1e-9):
        o = o if isinstance(o, Quat) else Quat(o)
        return all(abs(complex(x) - complex(y)) < tol for x, y in zip(s.t(), o.t()))

    def __repr__(s):
        return "Quat" + repr(s.t())


ONE, I_, J_, K_ = Quat(1), Quat(0, 1), Quat(0, 0, 1), Quat(0, 0, 0, 1)
UNITS = {"1": ONE, "i": I_, "j": J_, "k": K_}
Q8 = [Quat(*[s * q for q in u.t()]) for u in (ONE, I_, J_, K_) for s in (1, -1)]
P400, Q400, R400 = Quat(1, 2, 3, 4), Quat(5, 6, 7, 8), Quat(2, -1, 0, 3)
P401, Q401 = Quat(Fr(1), Fr(2), Fr(3), Fr(4)), Quat(Fr(5), Fr(6), Fr(7), Fr(8))
SIDE_RIGHT = Quat(Fr(3, 5), Fr(4, 5), 0, 0)                                     # E405 的 r
SIDE_P = Quat(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2))                           # E405 的 p


def left_mul_cycle(g, start=ONE):
    """start, g·start, g²·start, …（回到 start 為止）：Q₈ 上左乘 g 的循環。"""
    out, q = [start], g * start
    while q != start:
        out.append(q)
        q = g * q
    return out


def uv(q):
    """q = u + j v：u = a + i b，v = c − i d（p. 356）。"""
    return complex(q.a, q.b), complex(q.c, -q.d)


def from_uv(u, v):
    return Quat(complex(u).real, complex(u).imag, complex(v).real, -complex(v).imag)


def mat_q(q):
    """ℓ_q 在基 1、j 下的矩陣 M_q = [[u, −v̄], [v, ū]]（第一直行 (u, v)ᵀ）。"""
    u, v = uv(q)
    return np.array([[u, -np.conj(v)], [v, np.conj(u)]])


def qmat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), Quat(0)) for j in range(p)] for i in range(n)]


def qmat_conjT(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def qinner(x, y):
    """⟨x, y⟩ = Σ x̄ⁱ yⁱ：共軛第一變數（§E.3）。"""
    return sum((a.conj() * b for a, b in zip(x, y)), Quat(0))


def from_axis(n, theta):
    """cos(θ/2) + sin(θ/2)(n₁ i + n₂ j + n₃ k)，n 自動單位化。θ 是弧度。"""
    n = np.asarray(n, dtype=float)
    n = n / np.linalg.norm(n)
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return Quat(c, s * n[0], s * n[1], s * n[2])


def rot(q, v):
    """q v q⁻¹，v = (x, y, z) 當純四元數。"""
    w = q * Quat(0, *v) * q.inv()
    return (w.b, w.c, w.d)


def rot_matrix(q):
    """v ↦ q v q⁻¹ 的 3×3 矩陣（q 單位）。"""
    a, b, c, d = [float(u) for u in q.t()]
    return np.array([[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
                     [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
                     [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]])


def axis_angle(q):
    """單位 q 的 (軸, 角 θ)：q = cos(θ/2) + sin(θ/2)n，θ ∈ [0, 2π]。"""
    a, v = float(q.a), np.array([float(q.b), float(q.c), float(q.d)])
    th = 2 * math.acos(max(-1.0, min(1.0, a)))
    n = np.linalg.norm(v)
    return (v / n if n > 1e-12 else np.array([0.0, 0.0, 1.0])), th


def seq_rotation(s, steps):
    """依序做 steps = [(軸, 角), …]（空間固定軸）；s ∈ [0, 1] 均分給各步。回傳到 s 為止的 3×3 矩陣與當時的四元數。
    steps 的第一項先做：最後是 q_m … q₂ q₁（先 q₁，與 q v q⁻¹ 的合成次序一致）。"""
    m = len(steps)
    total = Quat(1.0, 0.0, 0.0, 0.0)
    for k, (n, th) in enumerate(steps):
        frac = min(1.0, max(0.0, s * m - k))
        total = from_axis(n, th * frac) * total
    return rot_matrix(total), total


def slice_quat(p):
    """S³ 的截面 S²：p = (x, y, z) ↦ z + i x + j y。北極 (0, 0, 1) 是 q = 1，南極是 q = −1。"""
    return Quat(float(p[2]), float(p[0]), float(p[1]), 0.0)


def shrink_loop(s, n=81):
    """T3403 第 5 段：截面 S² 上過北極的圈（n×3 陣列，由北極出發回到北極）。s = 0 是大圓 cos φ + j sin φ，也就是繞 j 轉 720°（經過 −1）；
    s → 1 縮成北極（不動）。整族都是旋轉的閉迴路，所以 720° 可以連續變成不轉（S³ 單連通，背景補充）。360° 的路徑只到南極，兩端不同，不是 S³ 的閉迴路。"""
    b = float(s) * PI / 2
    m = np.array([math.cos(b), 0.0, math.sin(b)])                      # 圈所在平面的法向
    N = np.array([0.0, 0.0, 1.0])
    e1 = np.array([0.0, 1.0, 0.0])
    cen = math.sin(b) * m
    if math.cos(b) < 1e-9:
        return np.tile(N, (n, 1))
    e2 = (N - cen) / math.cos(b)
    return np.array([cen + math.cos(b) * (math.cos(a) * e2 + math.sin(a) * e1) for a in np.linspace(0, 2 * PI, n)])


def stereo(q):
    """S³ − {−1} → ℝ³，由 −1 投影：(b, c, d)/(1 + a)；q = 1 ↦ 原點。"""
    a, b, c, d = [float(u) for u in q.t()]
    return np.array([b, c, d]) / (1 + a)


def hopf_fiber(q0, n=64):
    """{q₀ e^{it}} 的球極投影（n 個點；右乘 e^{it} 沿這些圓走）。q₀ 的圓不可過 −1。"""
    return np.array([stereo(q0 * Quat(math.cos(u), math.sin(u), 0.0, 0.0)) for u in np.linspace(0, 2 * PI, n)])


def _hopf_base(eta, psi_):
    """u = cos η，v = sin η·e^{iψ}（q = u + j v）的基點。"""
    return from_uv(math.cos(eta), math.sin(eta) * cmath.exp(1j * psi_))


HOPF_BASES = [_hopf_base(PI / 3, k * PI / 3) for k in range(6)] + [_hopf_base(PI / 2, 0.0)]


def r_j(q):
    """q ↦ q j：(u, v) ↦ (−v̄, ū)。"""
    return q * J_


def inner_parts(x1, x2, y1, y2):
    """E.5：⟨x, y⟩₁ = x̄₁ᵀy₁ + x̄₂ᵀy₂、⟨x, y⟩₂ = x₁ᵀy₂ − x₂ᵀy₁（複向量）。"""
    x1, x2, y1, y2 = map(lambda w: np.array(w, dtype=complex), (x1, x2, y1, y2))
    return complex(np.conj(x1) @ y1 + np.conj(x2) @ y2), complex(x1 @ y2 - x2 @ y1)


def h_to_c(A):
    """ℍ^{n×n} → ℂ^{2n×2n}：A = U + jV ↦ [[U, −V̄], [V, Ū]]（Problem E.2）。"""
    n = len(A)
    U = np.array([[complex(float(A[i][j].a), float(A[i][j].b)) for j in range(n)] for i in range(n)])
    V = np.array([[complex(float(A[i][j].c), -float(A[i][j].d)) for j in range(n)] for i in range(n)])
    return np.block([[U, -V.conj()], [V, U.conj()]])


def J_n(n):
    return np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])


_r2 = 1 / math.sqrt(2)
A409 = [[Quat(_r2), Quat(0, _r2)], [Quat(0, 0, _r2), Quat(0, 0, 0, _r2)]]
W409 = h_to_c(A409)
W409R2 = np.array([[1, 1j, 0, 0], [0, 0, -1, -1j], [0, 0, 1, -1j], [1, -1j, 0, 0]])      # √2·W


def random_sp2(seed=0):
    """Gram–Schmidt 造一個 Sp(2) 元素（Quat 的 2×2）。"""
    rng = np.random.default_rng(seed)
    rq = lambda: Quat(*rng.normal(size=4))       # noqa: E731
    c1, c2 = [rq(), rq()], [rq(), rq()]
    n = math.sqrt(float(qinner(c1, c1).a))
    c1 = [a * (1 / n) for a in c1]
    ip = qinner(c1, c2)
    c2 = [b - a * ip for a, b in zip(c1, c2)]
    n = math.sqrt(float(qinner(c2, c2).a))
    c2 = [a * (1 / n) for a in c2]
    return [[c1[0], c2[0]], [c1[1], c2[1]]]


def dim_sp(n):
    """{X ∈ ℍ^{n×n}：X̄ᵀ = −X} 的實維數（線性代數算的）。"""
    N = 4 * n * n
    rows = []
    for idx in range(N):
        e = np.zeros(N)
        e[idx] = 1
        X = e.reshape(n, n, 4)
        Y = np.zeros((n, n, 4))
        for i in range(n):
            for j in range(n):
                Y[i, j] = X[j, i] * np.array([1, -1, -1, -1]) + X[i, j]
        rows.append(Y.ravel())
    return N - int(np.linalg.matrix_rank(np.array(rows), tol=1e-9))


def dim_u_cap(n):
    """𝔲(2n) ∩ 𝔰𝔭(2n, ℂ) 的實維數（Thm E.3 的另一邊）。"""
    m, J = 2 * n, J_n(n)
    N = 2 * m * m
    rows = []
    for idx in range(N):
        e = np.zeros(N)
        e[idx] = 1
        W = (e[:m * m] + 1j * e[m * m:]).reshape(m, m)
        a, b = W.conj().T + W, W.T @ J + J @ W
        rows.append(np.concatenate([a.real.ravel(), a.imag.ravel(), b.real.ravel(), b.imag.ravel()]))
    return N - int(np.linalg.matrix_rank(np.array(rows), tol=1e-9))


def A_JA_detJ(A):
    """AᵀJA − (det A)J（2×2）；Problem E.3(a) 說它恆為 0。"""
    A = np.array(A, dtype=complex)
    return A.T @ J_n(1) @ A - np.linalg.det(A) * J_n(1)


# ============================================================================= 自我測試
def check():
    # E347–E351
    assert abs(ball_radius(P347) - R347) < 1e-4
    th_ = np.linspace(0, 2 * PI, 720)
    for rr in (0.25, 0.75, 0.999):
        assert np.all((P347[0] + rr * R347 * np.cos(th_))**2 / 4 + (P347[1] + rr * R347 * np.sin(th_))**2 < 1)
    assert np.allclose(path347(0), P347) and ball_radius(path347(1)) < 0.04
    assert all(path347(s)[0]**2 / 4 + path347(s)[1]**2 < 1 for s in np.linspace(0, 1, 41))
    assert shrink_stop(Fr(1, 7)) == 6 and enter_n(Fr(1, 1000)) == 1000 and all(in_shrink(Fr(0), n) for n in range(1, 500))
    for n, (c, k) in CENSUS.items():
        assert len(all_topologies(n)) == c and len(homeo_classes(n)) == k
    hist = sorted(len(T) for T in all_topologies(3))
    assert {k: hist.count(k) for k in set(hist)} == OPEN_HIST3 and 7 not in hist
    assert not is_topology("abc", BAD_UNION) and not is_topology("abc", BAD_INTER) and is_topology("abc", GOOD_T)
    ty, ed = hasse3()
    assert len(ty) == 9 and [len(T) for T in ty][0] == 2 and [len(T) for T in ty][-1] == 8 and all(is_topology("abc", T) for T in ty)
    T1, T3 = {frozenset(), frozenset("abc")}, set(subsets("abc"))
    assert T1 < set(GOOD_T) < T3
    Ta, Tb = set(_f("", "a", "abc")), set(_f("", "b", "abc"))
    assert not Ta <= Tb and not Tb <= Ta and not is_topology("abc", Ta | Tb)
    assert {frozenset(), frozenset(range(4))} | {frozenset(range(4)) - F for F in subsets(range(4))} == set(subsets(range(4)))
    assert cof_inter({0, 1}, {2}) == {0, 1, 2} and cof_union({0, 1}, {1, 5}) == {1}
    Zx, Zy = zset([lambda a, b: a]), zset([lambda a, b: b])
    assert Zx | Zy == zset([lambda a, b: a * b]) and len(Zx | Zy) == 13 and Zx & Zy == {(0, 0)}
    assert fq_vanish(lambda a: a * a + a, 2) and fq_vanish(lambda a: a**3 - a, 3) and not fq_vanish(lambda a: a * a + a, 3)
    F22 = fq_points(2, 2)
    assert len(F22) == 4 and hausdorff(F22, list(subsets(F22)))
    # E352–E355
    assert isolate(3, Fr(1, 12)) == [Fr(1, 3)] and all(any(0 < q < Fr(1, k) for q in A_seq(400)) for k in (2, 10, 100))
    assert not cond2(B353) and cond2(B353b) and len(generated(B353b)) == 5 and is_topology("abc", generated(B353b))
    assert [round(cube_side(n), 4) for n in (1, 2, 3, 4)] == [1, 1.4142, 1.7321, 2]
    assert round(d354(), 4) == 0.0045 and d354() < 0.05 and round(0.1 / math.sqrt(2), 4) == 0.0707
    assert Q354 in rat_grid(P354, 0.01, 100) and np.all(np.hypot(Q354[0] + 0.05 * np.cos(th_) - P354[0], Q354[1] + 0.05 * np.sin(th_) - P354[1]) < 0.1)
    assert decreasing([(-1, 2), (-2, 1), (Fr(-1, 2), 3)]) == [(Fr(-1), Fr(2)), (Fr(-1), Fr(1)), (Fr(-1, 2), Fr(1))]
    S4 = frozenset(range(4))
    assert not any(is_basis(list(B), S4) for B in itertools.combinations(sorted(subsets(S4), key=sorted), 3)) and is_basis([frozenset({q}) for q in S4], S4)
    assert [rat_balls(N) for N in (1, 2, 3, 4)] == [3, 21, 105, 253]
    # E356–E358
    assert hausdorff("ab", list(subsets("ab"))) and not hausdorff(SIERP_S, SIERP)
    assert sum(hausdorff(range(3), T) for T in all_topologies(3)) == 1
    assert frozenset("a") in closed_sets(SIERP_S, SIERP) and frozenset("b") not in closed_sets(SIERP_S, SIERP)
    sb, sa, alt = ["b"] * 100, ["a"] * 100, ["a", "b"] * 50
    assert conv(sb, "a", SIERP) and conv(sb, "b", SIERP) and conv(sa, "a", SIERP) and not conv(sa, "b", SIERP) and conv(alt, "a", SIERP) and not conv(alt, "b", SIERP)
    assert two_origin_n(Fr(1, 100)) == 101 and cof_tail({3, 10, 17}) == 18
    assert rect_inter((0, 3), (0, 2), (1, 4), (1, 3)) == ((1, 3), (1, 2), 2)
    for n in (2, 3, 4):
        assert all(hausdorff(range(n), T) == diag_closed(range(n), T) for T in all_topologies(n))
    # E359、E360
    assert math.floor(0) == 0 and math.floor(-1e-9) == -1 and floor_map(0.5) == 0
    sm = sierp_maps()
    assert sum(c for _, _, c in sm) == 3 and ("b", "a", False) in sm
    d2 = delta_x2(2, Fr(1, 10))
    assert d2 == Fr(1, 50) and worst_x2(2, d2) == Fr(201, 2500) and float(worst_x2(2, d2)) == 0.0804
    assert delta_x2(1000, Fr(1, 10)) == Fr(1, 10) / 2001 and worst_x2(1000, Fr(1, 10) / 2001) < Fr(1, 10) and not worst_x2(1000, Fr(1, 10) / 1999) < Fr(1, 10)
    assert abs(circle_gap(10) - 0.09996) < 1e-4 and abs(circle_gap(100) - 0.01) < 1e-4 and round(2 * PI - 0.1, 2) == 6.18
    assert np.allclose(bend_pt(1.3, 1.0), (math.cos(1.3), math.sin(1.3))) and np.allclose(bend_pt(PI, 0.4), (-1, 0))
    assert np.allclose(bend_pt(PI + 1, 0.0), (0, 0), atol=1e-5) and np.allclose(bend_pt(0.0, 0.0), (-1 - PI, 0), atol=1e-5)
    # E361–E365、E373
    gc = greedy_cover()
    assert [float(c) for c, _, _ in gc] == [0.0, 0.22, 0.49, 0.82] and [float(h) for _, _, h in gc] == [0.1, 0.342, 0.639, 1.002]
    assert not (Fr(1, 10) < Fr(1, 10)) and all((-Fr(1, 10) < Fr(k, 1000) < Fr(1, 10)) or (Fr(1, 11) < Fr(k, 1000) < 2) for k in range(1001))
    assert [miss_361(N) for N in (2, 5, 10, 1000)] == [Fr(1, 4), Fr(1, 10), Fr(1, 20), Fr(1, 2000)]
    assert len([n for n in range(1, 1000) if not Fr(1, n) < Fr(1, 100)]) == 100
    assert all([q for q in [Fr(1, k) for k in range(1, 400)] if Fr(1, n) - d_n(n) < q < Fr(1, n) + d_n(n)] == [Fr(1, n)] for n in range(1, 51))
    U0, V0 = sep_pair(0)
    U1, V1 = sep_pair(1)
    assert U0 == (-1, 1) and V0 == (1, 3) and U1 == (Fr(1, 2), Fr(3, 2)) and V1 == (Fr(3, 2), Fr(5, 2))
    assert (max(V0[0], V1[0]), min(V0[1], V1[1])) == (Fr(3, 2), Fr(5, 2)) and max(U0[1], U1[1]) == Fr(3, 2)
    assert tube_bound(1) == Fr(1, 2) and tube_bound(3) == Fr(1, 10)
    assert len(cantor(3)) == 8 and sum(b - a for a, b in cantor(10)) == Fr(1024, 59049)
    c2v = [(L_fun(Fr(k, 1000), COVER2), Fr(k, 1000)) for k in range(1001)]
    assert min(c2v)[0] == Fr(1, 10) and L_fun(Fr(1, 2), COVER2) == Fr(1, 10)
    assert not fits(Fr(2, 5), Fr(3, 5), COVER2) and all(fits(Fr(k, 1000), Fr(k + 199, 1000), COVER2) for k in range(802))
    assert not fits(Fr(3, 10), Fr(2, 5), COVER3) and not fits(Fr(3, 5), Fr(7, 10), COVER3) and all(fits(Fr(k, 1000), Fr(k + 99, 1000), COVER3) for k in range(902))
    # E366–E369
    tp3 = all_topologies(3)
    assert sum(connected(range(3), T) for T in tp3) == CONN3[0] and sum(connected(range(4), T) for T in all_topologies(4)) == CONN4[0]
    assert is_topology(SEP_S, SEP_T) and not connected("ab", {U & frozenset("ab") for U in SEP_T}) and all(X & Y for X in SEP_T if X for Y in SEP_T if Y)
    hist2, (a_, b_) = bisect(cubic367, 1, 2, 8)
    assert [float(m) for *_, m in hist2][:4] == [1.5, 1.25, 1.375, 1.3125] and [round(float(m), 4) for *_, m in hist2][-4:] == [1.3438, 1.3281, 1.3203, 1.3242]
    assert a_ < ROOT367 < b_ and float(b_ - a_) == 1 / 256 and abs(ROOT367 - 1.324718) < 1e-6
    assert abs(ANTIPODE - 1.8623) < 5e-5 and abs(T367(ANTIPODE) - T367(ANTIPODE + PI)) < 1e-9 and round(float(T367(ANTIPODE)), 4) == -0.4174
    assert is_topology(FOUR_S, FOUR) and len(FOUR) == 9 and components(FOUR_S, FOUR) == {frozenset("ab"), frozenset("cd")}
    for T in tp3:
        cs = components(range(3), T)
        assert sum(len(c) for c in cs) == 3
    assert [round(x_plus(n), 4) for n in (0, 1, 2, 3, 10)] == [0.6366, 0.1273, 0.0707, 0.049, 0.0155]
    assert [round(x_minus(n), 4) for n in (1, 2, 3, 10)] == [0.2122, 0.0909, 0.0579, 0.0163]
    assert [extrema(e) for e in (0.1, 0.01, 0.001)] == [3, 32, 318]
    xs_, ys_ = sine_pts(0.004, 0.1)
    assert len(xs_) <= 600 and xs_[0] < xs_[-1] and np.allclose(ys_, np.sin(1 / xs_))
    # E370–E372、E374
    assert in_cl370(1) and not in_A370(1) and in_ac370(1) and not in_ac370(2) and in_A370(2) and in_cl370(2) and in_int370(0.5) and not in_int370(0) and in_bd370(2)
    assert all(abs(Fr(1, n) - Fr(1, n + 1)) == Fr(1, n * (n + 1)) for n in (1, 2, 5, 10))
    tab = {q: ("".join(sorted(cl(CHAIN_S, CHAIN, q))), "".join(sorted(interior(CHAIN_S, CHAIN, q))), "".join(sorted(ac(CHAIN_S, CHAIN, q)))) for q in CHAIN_S}
    assert tab == {"a": ("abc", "a", "bc"), "b": ("bc", "", "c"), "c": ("c", "", "")}
    for T in tp3:
        for X in subsets(range(3)):
            c_ = cl(range(3), T, X)
            assert c_ == X | ac(range(3), T, X) and c_ == frozenset(p for p in range(3) if all(U & X for U in T if p in U))
            for Y in subsets(range(3)):
                assert cl(range(3), T, X | Y) == c_ | cl(range(3), T, Y) and cl(range(3), T, X & Y) <= c_ & cl(range(3), T, Y)
    assert [trunc_sqrt2(i) for i in (1, 2, 3)] == [Fr(14, 10), Fr(141, 100), Fr(1414, 1000)]
    assert all(0 < math.sqrt(2) - float(trunc_sqrt2(i)) < 1 / i for i in range(1, 7))
    F = fq_points(2, 2)
    U = frozenset(F) - {(0, 0)}
    assert cl(F, list(subsets(F)), U) == U and U != frozenset(F)
    # E375–E378
    assert abs((1e-6)**(1 / 3) / 1e-6 - 1e4) < 1e-6
    xs = iterates(math.cos, 1.0, 60)
    assert [round(a, 4) for a in xs[:7]] == [1.0, 0.5403, 0.8576, 0.6543, 0.7935, 0.7014, 0.764]
    assert abs(COS_STAR - 0.739085) < 1e-6 and abs(COS_L - 0.8415) < 5e-5 and abs(math.sin(COS_STAR) - 0.6736) < 5e-5
    assert [float("%.2e" % abs(xs[n] - COS_STAR)) for n in (10, 20, 40)] == [5.15e-3, 9.93e-5, 3.67e-8]
    assert apriori_n(1e-3) == 47 and actual_n(1e-3) == 15
    cw = cobweb(math.cos, 1.0, 3)
    assert cw[0] == (1.0, 0.0) and cw[1] == (1.0, math.cos(1.0)) and cw[2] == (math.cos(1.0), math.cos(1.0)) and len(cw) == 7
    fz = frozen377(2.5, 12)
    assert [round(a, 4) for a in fz[:5]] == [1, 1.1667, 1.1574, 1.1584, 1.1583] and abs(fz[-1] - ROOT377) < 1e-9
    assert [float("%.2e" % abs(a - ROOT377)) for a in fz[1:5]] == [8.35e-3, 9.05e-4, 9.52e-5, 1.01e-5] and all(abs(fz[i + 1] - ROOT377) < 0.13 * abs(fz[i] - ROOT377) for i in range(5))
    nw = newton377(2.5, 3)
    assert [round(a, 5) for a in nw] == [1, 1.16667, 1.15833, 1.15831] and abs(nw[3] - ROOT377) < 2e-10
    assert abs(1 / (2 * ROOT377 + 1) - 0.3015) < 5e-5 and f377(0.25) == 5 / 16 and f377(1.75) == 77 / 16
    assert abs(np.linalg.det(J378(P378)) - 8) < 1e-12 and np.allclose(A378_INV, [[0.25, 0.25], [-0.25, 0.25]])
    h378 = frozen378(25)
    assert np.allclose(h378[1], [1.25, 1.0]) and np.allclose(np.round(h378[2], 4), [1.2344, 1.0156]) and np.allclose(np.round(h378[3], 4), [1.2345, 1.0118])
    assert np.allclose(h378[-1], SQRT378, atol=1e-9) and np.allclose(np.round(JINV378, 4), [[0.2422, 0.1985], [-0.1985, 0.2422]])
    assert round(float(np.linalg.det(J378(SQRT378))), 4) == 10.198 and abs(np.linalg.det(J378(SQRT378)) - 4 * abs(complex(0.5, 2.5))) < 1e-9
    # E379–E383
    assert _near(slope379(0.6, 0.8), -0.75) and round(math.sqrt(0.51), 4) == 0.7141 and abs(0.8 - 0.75 * 0.1 - 0.725) < 1e-12
    assert _near(g379(0.6, 0), 0.8) and _near(f379((0.3, g379(0.3, 0.2))), 0.2) and _near(F379((0.6, 0.8))[1], 0)
    assert patch379(0.0, mode="y") is None and patch379(0.0, mode="x") is not None and patch379(PI / 2, mode="x") is None
    assert np.allclose(patch379(1.0)[:, 0]**2 + patch379(1.0)[:, 1]**2, 1)
    assert h380p(1.0) == 0.25 and _near(-6 * 1 * 0.25**2 / 4, -3 / 32)
    assert [round(float(h380(q)), 4) for q in (1.9, 2.1, 2.5)] == [0.9745, 1.0245, 1.1147] and _near(float(h380(10.0)), 2) and _near(float(h380(2.0)), 1)
    assert np.allclose(circle381(T381), (1, 1, 2)) and all(_near(sum(circle381(u)**2), 6) and _near(sum(circle381(u)), 4) for u in (0.3, 2.0, 5.0))
    assert [round(a, 4) for a in h381(1.01)] == [0.9901, 1.9999] and h381(1.0) == (1.0, 2.0) and abs((h381(1.01)[0] - 1) / 0.01 + 1) < 0.03
    assert J381((1, 1, 2)) == -2 and all(J381(p) == 0 and sum(q * q for q in p) == 6 and sum(p) == 4 for p in DEG381)
    assert all(rank382(a, b) == 1 for a, b in ((0, 0), (1, 2), (-3, 5))) and rank_g382(0, 3) == 1 and rank_g382(1, 3) == 2
    assert all(np.allclose(fG382(G382((a, b))), f382((a, b))) and np.allclose(G382(Ginv382((a, b))), (a, b)) and np.allclose(F382(fG382((a, b))), (a, 0)) for a, b in ((1, 2), (-1.5, 0.3)))
    assert minors([[1, 2, 3], [2, 4, 6]], 2) == [0, 0, 0] and rk([[1, 2, 3], [2, 4, 6]]) == 1 and rk([[1, 2, 3], [4, 5, 6], [7, 8, 9]]) == 2 and -3 in minors([[1, 2, 3], [4, 5, 6], [7, 8, 9]], 2)
    assert abs(SV383[-1] - 0.5143) < 5e-5 and abs(SV383[0] - 9.5255) < 5e-5
    rng = np.random.default_rng(5)
    for _ in range(300):
        E = rng.normal(size=(3, 2))
        E *= 0.99 * SV383[-1] / np.linalg.norm(E, 2)
        assert np.linalg.matrix_rank(M383 + E) == 2
    assert all(rk(F_B4(q)) == 1 for q in D1_B4) and rk(F_B4(0)) == 2
    assert rk(sp.Matrix([[1, 2], [2, 4]]) * sp.Matrix([[1, 0, 1], [0, 1, 1]])) == 1 and rk(sp.Matrix([[0, 1], [0, 1]]) * sp.diag(1, 0)) == 0
    # E384–E390
    assert not compact_closure(0, 0.5) and compact_closure(0.25, 0.5) and compact_closure(0.85, 0.95)
    assert [B385(i) for i in range(1, 6)] == [(-1, 1), (0, 2), (-2, 0), (1, 3), (-3, -1)]
    im, V = prop_c2(6)
    assert im == [3, 5, 7, 9, 11, 13] and all(v == (-(m + 1), m + 1) for m, v in enumerate(V))
    h_ = Fr(1, 2)
    assert not any(in_K(h_, i) for i in range(1, 50)) and in_K(h_, 0) and all(any(in_K(Fr(k, 37), i) for i in range(20)) for k in range(-400, 401))
    assert all(sum(in_O(Fr(k, 37), l) for l in range(0, 40)) <= 3 for k in range(-400, 401)) and in_O(Fr(0), 1)
    assert all(not in_O(Fr(k, 10), l) for i in range(1, 8) for l in range(i + 1, 30) for k in range(-i * 10, i * 10))
    assert float(bump(0.5)) == 1 and float(bump(0.9)) == 0 and float(bump(1.0)) == 0 and abs(float(bump(0.7)) - (1 - float(g_tu(3 / 7)))) < 1e-14
    want = {0.0: (1, 0, 1, 0), 0.3: (1, 0.6418, 0.6091, 0.3909), 0.5: (1, 1, 0.5, 0.5), 0.7: (0.6418, 1, 0.3909, 0.6091), 1.0: (0, 1, 0, 1)}
    for q, w in want.items():
        got = [float(psi(np.array([q]), 0)[0]), float(psi(np.array([q]), 1)[0]), float(phi(np.array([q]), 0)[0]), float(phi(np.array([q]), 1)[0])]
        assert [round(a, 4) for a in got] == list(w), (q, got)
    xg = np.linspace(-3, 3, 6001)
    assert np.max(np.abs(sum(phi(xg, n) for n in range(-6, 7)) - 1)) < 1e-12 and sum_psi(xg).min() > 0
    cnt = sum((psi(xg, n) > 0).astype(int) for n in range(-6, 7))
    assert cnt.max() == 2 and cnt.min() == 1
    assert np.allclose(psi_norm(xg, 0, 0), psi(xg, 0)) and np.allclose(psi_norm(xg, 0, 1), phi(xg, 0))
    assert abs(C388 - 0.2588) < 5e-5
    ts = np.linspace(0, 2 * PI, 7201)
    assert np.max(np.abs(sum(rho388(ts, j) for j in range(3)) - 1)) < 1e-12
    tab388 = {d: [round(float(rho388(np.array([math.radians(d)]), k)[0]), 4) for k in range(3)] for d in (0, 45, 50, 55, 60, 65, 70, 75, 120)}
    assert tab388[0] == [1, 0, 0] and tab388[45] == [1, 0, 0] and tab388[50] == [0.9999, 0.0001, 0] and tab388[55] == [0.9492, 0.0508, 0] and tab388[60] == [0.5, 0.5, 0]
    assert tab388[65] == [0.0508, 0.9492, 0] and tab388[70] == [0.0001, 0.9999, 0] and tab388[75] == [0, 1, 0] and tab388[120] == [0, 1, 0]
    xe = np.linspace(-4, 5, 9001)
    rA, rB = rho_A(xe), rho_B(xe)
    assert np.max(np.abs(rA + rB - 1)) < 1e-12 and np.all(rA[xe >= 0.9] == 0) and np.all(rB[xe <= 0.1] == 0) and np.allclose(rA[xe <= 0.1], 1, atol=1e-13)
    assert _near(float(rho_A(np.array([0.5]))[0]), 0.5, 1e-12)
    mm = [mult390(Fr(k, 400)) for k in range(1, 400)]
    assert min(mm) >= 1 and max(mm) <= 3 and count133(Fr(1, 2), 39) == 59
    # E391–E398
    assert c391((1, 0)) == c391((3, 4)) == -2 and c391((1, 5)) == c391((1, 0)) + c391((0, 5)) == 3 and c391((3, 0)) == -6
    assert comp_point((1, 0), 3)[0] == (Fr(-3, 2), 0) and comp_point((1, -1), 3) == ((-1, 1), -1) and comp_point((-2, 1), 3)[0] == (Fr(-6, 5), Fr(3, 5))
    assert comp_point((1, -1), -2)[1] == Fr(2, 3) and comp_point((1, -1), 1)[1] == Fr(-1, 3)
    kv = sp.Matrix(A393).nullspace()[0]
    assert tuple(kv) == KER393 and mat_vec(A393, (1, 0, 0)) == mat_vec(A393, (8, -14, 7)) == (1, 4) and rk(A393) == 2
    AT = sp.Matrix(A393).T
    assert rk(AT) == 2 and sp.Matrix([KER393]) * AT == sp.zeros(1, 2) and (sp.Matrix([KER393]) * sp.Matrix([1, 0, 0]))[0] == 1
    ops = rowops394()
    assert all(ops[3][1][i] == [0, 0, 1, 2, 1] for i in (1, 2, 3)) and ops[-1][1] == RREF394 and tuple(sp.Matrix(A394).rref()[1]) == PIVOT394
    assert all(mat_vec(A394, v) == (0, 0, 0, 0) for v in NULL394) and sp.Matrix(NULL394).rank() == 3
    assert coords395((3, 5, 7, 2)) == (3, 2, 5, 2)
    q_, r_ = mod395(_t**3 + 2 * _t**2 + _t + 5)
    assert q_ == _t + 2 and r_ == 3 and sp.rem(TIMES395[0] * TIMES395[1], _t**2 + 1, _t) == TIMES395[2] and (1 + 2j) * (-4 + 3j) == complex(-10, -5)
    assert decomp397((2, 3, 5)) == ((-3, -2, 0), 5)
    assert perp_decomp((5, 5), (1, 2)) == (3, (2, -1))
    assert phi398([1, -2]) == 0 and all(phi398(witness398(v)[0]) == 0 and witness398(v)[1] != 0 for v in ([1], [0, 1], [1, 1], [3, 0, 2], [0, 0, 0, 1]))
    # E399–E401
    assert I_ * J_ == K_ and J_ * K_ == I_ and K_ * I_ == J_ and J_ * I_ == -K_ and K_ * J_ == -I_ and I_ * K_ == -J_
    assert I_ * I_ == J_ * J_ == K_ * K_ == -ONE and I_ * J_ * K_ == -ONE
    B4 = (ONE, I_, J_, K_)
    assert all((a * b) * c == a * (b * c) for a, b, c in itertools.product(B4, B4, B4))
    assert len(set(Q8)) == 8 and all(a * b in Q8 for a in Q8 for b in Q8)
    assert left_mul_cycle(I_) == [ONE, I_, -ONE, -I_] and left_mul_cycle(I_, J_) == [J_, K_, -J_, -K_]
    p, q, r = P400, Q400, R400
    assert p * q == Quat(-60, 12, 30, 24) and q * p == Quat(-60, 20, 14, 32) and (p * q) * r == p * (q * r) == Quat(-180, 174, 0, -102)
    assert p * q - q * p == Quat(0, -8, 16, -8) and list(np.cross((2, 3, 4), (6, 7, 8))) == [-4, 8, -4]
    pf, qf = P401, Q401
    assert pf.n2() == 30 and qf.n2() == 174 and pf.inv() == Quat(Fr(1, 30), Fr(-1, 15), Fr(-1, 10), Fr(-2, 15)) and (p * q).n2() == 5220 == 30 * 174
    assert (p * q).conj() == q.conj() * p.conj() and (p * q).conj() != p.conj() * q.conj() and p.conj() * p == Quat(30)
    assert pf.inv() * qf == Quat(Fr(7, 3), 0, Fr(-8, 15), Fr(-4, 15)) and qf * pf.inv() == Quat(Fr(7, 3), Fr(-4, 15), 0, Fr(-8, 15))
    # E402、E403
    u, v = uv(p)
    assert (u, v) == (1 + 2j, 3 - 4j) and J_ * Quat(3, -4) == Quat(0, 0, 3, 4) and Quat(3, -4) * J_ == Quat(0, 0, 3, -4)
    assert Quat(1, -2) - J_ * Quat(3, -4) == p.conj() and J_ * Quat(1, 2) * J_.inv() == Quat(1, -2) and p * J_ == Quat(-3, -4, 1, 2)
    assert np.allclose(mat_q(p), [[1 + 2j, -3 - 4j], [3 - 4j, 1 - 2j]]) and _near(np.linalg.det(mat_q(p)).real, 30) and _near(np.linalg.det(mat_q(q)).real, 174)
    assert np.allclose(mat_q(p) @ mat_q(q), mat_q(p * q)) and np.allclose(mat_q(p.conj()), mat_q(p).conj().T)
    assert np.allclose(mat_q(ONE), np.eye(2)) and np.allclose(mat_q(I_), np.diag([1j, -1j])) and np.allclose(mat_q(J_), [[0, -1], [1, 0]]) and np.allclose(mat_q(K_), [[0, -1j], [-1j, 0]])
    assert np.allclose(mat_q(I_) @ mat_q(J_), mat_q(K_)) and np.allclose(mat_q(J_) @ mat_q(I_), -mat_q(K_))
    # E404
    h = 1 / math.sqrt(2)
    assert np.allclose(rot(Quat(h, 0, 0, h), (1, 0, 0)), (0, 1, 0)) and from_axis((0, 0, 1), PI / 2).close(Quat(h, 0, 0, h))
    q120 = Quat(0.5, 0.5, 0.5, 0.5)
    assert from_axis((1, 1, 1), 2 * PI / 3).close(q120) and np.allclose(rot_matrix(q120), [[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    assert _near(np.linalg.det(rot_matrix(q120)), 1) and _near(np.trace(rot_matrix(q120)), 0)
    q60 = from_axis((0, 0, 1), PI / 3)
    w60 = rot(q60, (1, 2, 3))
    assert np.allclose(w60, (0.5 - math.sqrt(3), math.sqrt(3) / 2 + 1, 3)) and [round(a, 4) for a in w60] == [-1.2321, 1.866, 3] and _near(sum(a * a for a in w60), 14)
    assert np.allclose(rot(-q60, (1, 2, 3)), w60) and from_axis((0, 0, 1), 2 * PI).close(-ONE)
    q1, q2 = Quat(h, h, 0, 0), Quat(h, 0, h, 0)
    assert (q1 * q2).close(q120) and (q2 * q1).close(Quat(0.5, 0.5, 0.5, -0.5))
    assert np.allclose(rot(q1, rot(q2, (1, 2, 3))), rot(q1 * q2, (1, 2, 3)))
    m1, t1 = seq_rotation(1.0, [((0, 1, 0), PI / 2), ((1, 0, 0), PI / 2)])
    assert np.allclose(m1, rot_matrix(q1 * q2)) and t1.close(q120)
    assert np.allclose(seq_rotation(0.5, [((0, 1, 0), PI / 2), ((1, 0, 0), PI / 2)])[0], rot_matrix(q2))
    n_, th = axis_angle(Quat(*[c / math.sqrt(30) for c in (1, 2, 3, 4)]))
    assert abs(math.degrees(th) - 158.96) < 0.01 and np.allclose(n_, np.array([2, 3, 4]) / math.sqrt(29))
    for s_ in (0.0, 0.3, 0.8):
        lp = shrink_loop(s_, 41)
        assert np.allclose(lp[0], (0, 0, 1)) and np.allclose(lp[-1], (0, 0, 1)) and np.allclose(np.linalg.norm(lp, axis=1), 1)
    assert np.allclose(shrink_loop(0.0, 41)[20], (0, 0, -1), atol=1e-9) and np.allclose(shrink_loop(1.0, 5), np.tile((0, 0, 1), (5, 1)))
    assert slice_quat(shrink_loop(0.0, 41)[10]).close(from_axis((0, 1, 0), PI), 1e-9) and slice_quat((0, 0, -1)).close(-ONE)
    # E405
    un = Quat(*[c / math.sqrt(30) for c in (1, 2, 3, 4)])
    M = mat_q(un)
    assert _near(np.linalg.det(M).real, 1) and np.allclose(M.conj().T @ M, np.eye(2)) and _near(abs(uv(un)[0])**2 + abs(uv(un)[1])**2, 1)
    assert SIDE_P * SIDE_RIGHT == Quat(Fr(-1, 10), Fr(7, 10), Fr(7, 10), Fr(-1, 10)) and (SIDE_P * SIDE_RIGHT).n2() == 1
    assert np.allclose(stereo(ONE), 0) and all(np.linalg.norm(hopf_fiber(b, 16), axis=1).max() < 1.75 for b in HOPF_BASES)
    alpha = math.atan2(0.8, 0.6)
    b0 = HOPF_BASES[0]
    assert (b0 * Quat(math.cos(alpha), math.sin(alpha), 0.0, 0.0)).close(b0 * Quat(0.6, 0.8, 0.0, 0.0))
    # E406
    A = [[I_, Quat(0)], [Quat(0), J_]]
    x_ = [[Quat(1, 1, 0, 0)], [J_]]
    qs = Quat(0, 0, 1, 1)
    Ax = qmat_mul(A, x_)
    assert Ax[0][0] == Quat(-1, 1, 0, 0) and Ax[1][0] == Quat(-1)
    assert all(qmat_mul(A, [[x_[i][0] * qs] for i in range(2)])[i][0] == Ax[i][0] * qs for i in range(2))
    assert qmat_mul(A, [[qs * x_[0][0]], [qs * x_[1][0]]])[0][0] == Quat(0, 0, 0, 2) and qs * Ax[0][0] == Quat(0, 0, 0, -2)
    A3 = [[Quat(1, 2, 0, 1), Quat(0, 1, 1, 0)], [J_, Quat(2, 0, 0, -1)]]
    B3 = [[Quat(0, 0, 1, 3), I_], [Quat(1, 1, 1, 1), K_]]
    assert qmat_conjT(qmat_mul(A3, B3)) == qmat_mul(qmat_conjT(B3), qmat_conjT(A3))
    # E407、E408
    xq_, yq_ = [Quat(1, 1, 0, 0), J_], [K_, Quat(2, 0, 1, 0)]
    ip = qinner(xq_, yq_)
    qq = Quat(1, 0, 2, 0)
    assert ip == Quat(1, 0, -1, 1) and qinner([a * qq for a in xq_], yq_) == qq.conj() * ip and qinner(xq_, [a * qq for a in yq_]) == ip * qq
    assert qinner(yq_, xq_) == ip.conj() and qinner(xq_, xq_) == Quat(3) and qinner(yq_, yq_) == Quat(6)
    bad = lambda a, b: sum((s * t_.conj() for s, t_ in zip(a, b)), Quat(0))      # noqa: E731
    xq2 = [a * qq for a in xq_]
    bb = bad(xq_, yq_)
    assert bad(xq2, yq_) != bb * qq and bad(xq2, yq_) != qq * bb and bad(xq2, yq_) != qq.conj() * bb
    h1, s1 = inner_parts((1 + 1j, 0), (0, 1), (0, 2), (-1j, 1))
    assert h1 == 1 and s1 == -1 - 1j and Quat(1) + J_ * Quat(-1, -1) == ip
    assert inner_parts((1 + 1j, 0), (0, 1), (1 + 1j, 0), (0, 1))[1] == 0
    uq, vq = uv(p)
    rj = r_j(p)
    assert uv(rj) == (-np.conj(vq), np.conj(uq)) and (p * I_) * J_ == -(p * J_ * I_) and p * (J_ * Quat(3, -4)) == (p * J_) * Quat(3, -4)
    cc = Quat(2, 5)
    assert (p * cc) * I_ == (p * I_) * cc and (p * J_) * I_ != (p * I_) * J_
    assert uv(p * I_) == (1j * uq, 1j * vq)
    # E409–E411
    W = W409
    assert np.allclose(W, W409R2 / math.sqrt(2)) and np.allclose(W.conj().T @ W, np.eye(4)) and np.allclose(W.T @ J_n(2) @ W, J_n(2)) and abs(np.linalg.det(W) - 1) < 1e-12
    Cc = qmat_mul(qmat_conjT(A409), A409)
    assert Cc[0][0].close(ONE) and Cc[1][1].close(ONE) and Cc[0][1].close(Quat(0))
    for sd in range(8):
        W2 = h_to_c(random_sp2(sd))
        assert np.allclose(W2.conj().T @ W2, np.eye(4)) and np.allclose(W2.T @ J_n(2) @ W2, J_n(2))
    D = np.diag([1j, 1])
    assert np.allclose(D.conj().T @ D, np.eye(2)) and not np.allclose(D.T @ J_n(1) @ D, J_n(1)) and abs(np.linalg.det(D) - 1j) < 1e-14
    E_ = np.diag([2, 0.5])
    assert np.allclose(E_.T @ J_n(1) @ E_, J_n(1)) and not np.allclose(E_.conj().T @ E_, np.eye(2))
    assert [dim_sp(n) for n in (1, 2, 3, 4)] == [3, 10, 21, 36] == [2 * n * n + n for n in (1, 2, 3, 4)] and [dim_u_cap(n) for n in (1, 2, 3)] == [3, 10, 21]
    assert np.allclose(A_JA_detJ([[1, 2], [3, 7]]), 0) and np.allclose(A_JA_detJ([[1 + 2j, 3], [0.5, 2j]]), 0)
    W3 = np.array([[0.6j, -0.8], [0.8, -0.6j]])
    assert abs(np.linalg.det(W3) - 1) < 1e-12 and np.allclose(W3.conj().T @ W3, np.eye(2))
    print("tu_appx：附錄 A–E 的數學全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
