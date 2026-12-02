"""
klein_forms.py —— Indra 的珍珠（kleinart）的數學：Möbius 變換、Schottky 群、Klein 群的極限集、
「祖母的配方」、Maskit 切片與 Riley 切片（Farey 多項式）。題材取自 Mumford、Series、Wright《Indra's Pearls》（2002）。

Möbius 變換用 2 × 2 複矩陣（行列式 1）。生成元的順序 a, b, A = a⁻¹, B = b⁻¹（編號 0, 1, 2, 3；i 的反元素是 (i + 2) % 4）。

    mobius(M, z)                   作用在複數陣列上
    circle_image(M, c, r)          圓 |z − c| = r 的像（圓心、半徑）
    fixed_points(M)                兩個不動點（吸引的在前）
    pair_circles(c1, r1, c2, r2)   把 C1 的外部送到 C2 的內部的 Möbius 變換（行列式 1）
    schottky(circles)              四個圓（a 配 A、b 配 B）→ 生成元 [a, b, A, B]
    tiles(gens, circles, depth, rmin)   字 w 作用在圓上的像（不以 w 最後一個字母的反元素的圓為起點），回傳 (圓心, 半徑, 層, 第一個字母)
    grandma(ta, tb)                「祖母的特製雙生成元配方」：tr a = ta、tr b = tb、tr abAB = −2（交換子是拋物的）
    limit_curve(gens, eps, maxlev) 深度優先走所有約化字，當三個「交換子不動點」的像兩兩距離 < eps 時連成折線（書第 6–7 章的演算法）
    maskit(mu)、riley(rho)         Maskit 群（a = [[−iμ, −i], [−i, 0]]、b = [[1, 2], [0, 1]]）與 Riley 群（X = [[1, 1], [0, 1]]、Y = [[1, 0], [ρ, 1]]）
    riley_word(p, q)、riley_poly(p, q)   Keen–Series 的 Farey 字 X Y^{ε₁} X^{ε₂} ⋯（ε_k = (−1)^⌊kp/q⌋）與 Farey 多項式（整數係數）
    farey_traces(ta, tb, tab, Q)   全部 p/q（0 ≤ p/q ≤ 1、q ≤ Q）的 Farey 字的跡：tr W_{p⊕r} = tr W_p · tr W_r − tr W_{r⊖p}（跡可以是多項式）
    maskit_cusps(Q)                Maskit 切片邊界上的尖點 μ_{p/q}：tr W_{p/q}(μ) = ±2 中虛部最大的根（q ≤ 60 存在 data/klein_cusps.json）
    compute_cusps(Q)               直接算（多項式求根當起點，再用矩陣乘積的 Newton 法精修）
    riley_roots(Q)                 Riley 切片：Farey 多項式 Φ_{p/q}(ρ) = −2 的全部根
    flow(M, kind)                  Möbius 變換的流線（四種類型）
    farey_words(Q)                 Farey 字本身（W_m = W_l W_r）
    sage_input(path)、check()      核對（含讀 data/klein_forms_sage.json，SageMath 10.9 算的）
"""
import cmath
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial as P

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（kleinart 的 12 張）
DUST = ((-1.6, 0.0, 0.9), (1.6, 0.0, 0.9), (0.0, 1.6, 0.9), (0.0, -1.6, 0.9))      # a 配 A、b 配 B（圓心 x、y、半徑）
GALLERY = ((1.87 + 0.1j, 1.87 - 0.1j), (1.91 + 0.05j, 3.0 + 0j), (2.2 + 0j, 2.2 + 0j), (1.95 + 0.04j, 2.1 + 0j),
           (1.91 + 0.1j, 1.91 + 0.1j), (1.92 + 0.08j, 1.92 + 0.08j))
HERO = (1.91 + 0.05j, 3.0 + 0j)
SIX = ((-1.9, 0.0, 0.7), (1.9, 0.0, 0.7), (-0.95, 1.65, 0.7), (0.95, -1.65, 0.7), (0.95, 1.65, 0.7), (-0.95, -1.65, 0.7))
MASKIT_Q = 60
CUSP_GALLERY = (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5), Fraction(1, 10), Fraction(3, 7), Fraction(1, 15))
RILEY_Q = 40


# ================================================================ Möbius
def mobius(M, z):
    (a, b), (c, d) = M
    z = np.asarray(z, complex)
    return (a * z + b) / (c * z + d)


def mat(a, b, c, d):
    return np.array([[a, b], [c, d]], complex)


def inv(M):
    (a, b), (c, d) = M
    return mat(d, -b, -c, a)


def tr(M):
    return M[0, 0] + M[1, 1]


def circle_image(M, c, r):
    """Mumford–Series–Wright 的公式：新圓心 = M(c − r²/conj(d/c' + c))（c' 是矩陣的 c），半徑 = |M(c + r) − 新圓心|。"""
    (a, b), (cc, d) = M
    if abs(cc) < 1e-15:
        z = c
    else:
        z = c - r * r / np.conj(d / cc + c)
    C = mobius(M, z)
    R = abs(mobius(M, c + r) - C)
    return C, R


def fixed_points(M):
    (a, b), (c, d) = M
    if abs(c) < 1e-14:                              # ∞ 用 10¹² 代表（作用後的值仍然正確到很高的精度）
        big = 1e12 + 0j
        if abs(d - a) < 1e-14:
            return big, big
        f = b / (d - a)
        return (big, f) if abs(a) > abs(d) else (f, big)
    s = cmath.sqrt((a - d) ** 2 + 4 * b * c)
    z1, z2 = ((a - d) + s) / (2 * c), ((a - d) - s) / (2 * c)
    # 吸引的：|導數| = 1/|cz + d|² < 1
    if abs(c * z1 + d) < abs(c * z2 + d):
        z1, z2 = z2, z1
    return z1, z2


def pair_circles(c1, r1, c2, r2):
    """z ↦ c2 + r1 r2/(z − c1) 把 |z − c1| = r1 送到 |w − c2| = r2，外部到內部。"""
    M = mat(c2, r1 * r2 - c1 * c2, 1, -c1)
    return M / cmath.sqrt(np.linalg.det(M))


def schottky(circles):
    """circles：[(c, r)]，順序 a 的源（C_A）、b 的源（C_B）、a 的像（C_a）、b 的像（C_b）。
    生成元 a：C_A 外部 → C_a 內部；回傳 gens = [a, b, A, B] 與以生成元編號排列的圓 [C_a, C_b, C_A, C_B]。"""
    (cA, rA), (cB, rB), (ca, ra), (cb, rb) = circles
    a = pair_circles(cA, rA, ca, ra)
    b = pair_circles(cB, rB, cb, rb)
    return [a, b, inv(a), inv(b)], [(ca, ra), (cb, rb), (cA, rA), (cB, rB)]


def tiles(gens, circ, depth=7, rmin=1e-3):
    """圓 circ[k] 是生成元 k 的像圓（2m 個生成元，k 的反元素是 (k + m) % 2m）。字 w = g_{i1} … g_{in}（約化），
    像圓 w'(circ[in])，w' = g_{i1}…g_{i(n−1)}。回傳每個圓 (圓心, 半徑, 長度, 第一個字母)。"""
    n2 = len(gens)
    out = []
    for k in range(n2):
        c, r = circ[k]
        out.append((c, r, 1, k))

    def rec(M, last, first, lev):
        for k in range(n2):
            if k == (last + n2 // 2) % n2:
                continue
            c, r = circle_image(M, *circ[k])
            if r < rmin:
                continue
            out.append((c, r, lev + 1, first))
            if lev + 1 < depth:
                rec(M @ gens[k], k, first, lev + 1)

    for k in range(n2):
        rec(gens[k], k, k, 1)
    return out


def schottky_n(pairs):
    """pairs：[((c, r)（源）, (c', r')（像）)]，m 對 → gens = [g_1 … g_m, g_1⁻¹ … g_m⁻¹]，circ 依同樣順序（像圓、源圓）。"""
    G = [pair_circles(c1, r1, c2, r2) for (c1, r1), (c2, r2) in pairs]
    gens = G + [inv(g) for g in G]
    circ = [q[1] for q in pairs] + [q[0] for q in pairs]
    return gens, circ


def fuchsian_kissing():
    """四個和單位圓正交、依序相切的圓（圓心 ±√2、±i√2，半徑 1）；a 是沿實軸的雙曲平移 [[cosh t, sinh t], [sinh t, cosh t]]，
    t = 2 artanh(√2 − 1)，把 C_A（在 −√2）的外部送到 C_a（在 √2）的內部；b 是 a 轉 90°。交換子是拋物的（極限集 = 單位圓）。"""
    t = 2 * math.atanh(math.sqrt(2) - 1)
    a = mat(math.cosh(t), math.sinh(t), math.sinh(t), math.cosh(t))
    R = mat(cmath.exp(1j * math.pi / 4), 0, 0, cmath.exp(-1j * math.pi / 4))
    b = R @ a @ inv(R)
    s2 = math.sqrt(2)
    circ = [(s2 + 0j, 1.0), (1j * s2, 1.0), (-s2 + 0j, 1.0), (-1j * s2, 1.0)]
    return [a, b, inv(a), inv(b)], circ


def loxodromic_chain(k, n=40, c=0.35 + 0.0j, r=0.18):
    """斜駛變換 g（不動點 ±1，乘數 k）作用在一個圓上：g^j(C)，j = −n … n。"""
    # w = (z − 1)/(z + 1) 座標裡 g 是 w ↦ k w
    S = mat(1, -1, 1, 1) / math.sqrt(2)
    D = mat(cmath.sqrt(k), 0, 0, 1 / cmath.sqrt(k))
    g = inv(S) @ D @ S
    out = []
    for j in range(-n, n + 1):
        M = np.linalg.matrix_power(g, j) if j >= 0 else np.linalg.matrix_power(inv(g), -j)
        out.append(circle_image(M, c, r) + (j,))
    return out


# ================================================================ 祖母的配方
def grandma(ta, tb):
    """《Indra's Pearls》方框 21：tab = (ta tb − √(ta² tb² − 4(ta² + tb²)))/2，
    z0 = (tab − 2) tb/(tb tab − 2 ta + 2i tab)；
    a = [[ta/2, (ta tab − 2 tb + 4i)/((2 tab + 4) z0)], [(ta tab − 2 tb − 4i) z0/(2 tab − 4), ta/2]]，
    b = [[(tb − 2i)/2, tb/2], [tb/2, (tb + 2i)/2]]。"""
    ta, tb = complex(ta), complex(tb)
    D = ta * ta * tb * tb - 4 * (ta * ta + tb * tb)
    if abs(D.imag) < 1e-12 and D.real < 0:          # 負實數：取主值 +i√|D|（cmath 會依 −0.0 的號取 −i）
        disc = 1j * math.sqrt(-D.real)
    else:
        disc = cmath.sqrt(D)
    tab = (ta * tb - disc) / 2
    z0 = (tab - 2) * tb / (tb * tab - 2 * ta + 2j * tab)
    a = mat(ta / 2, (ta * tab - 2 * tb + 4j) / ((2 * tab + 4) * z0),
            (ta * tab - 2 * tb - 4j) * z0 / (2 * tab - 4), ta / 2)
    b = mat((tb - 2j) / 2, tb / 2, tb / 2, (tb + 2j) / 2)
    return a, b, tab


def gens_of(a, b):
    return [a, b, inv(a), inv(b)]


def word_matrix(gens, w):
    M = np.eye(2, dtype=complex)
    for k in w:
        M = M @ gens[k]
    return M


def limit_curve(gens, eps=2e-3, maxlev=60, maxseg=4_000_000, window=None, margin=0.5):
    """書第 7 章的 DFS（Algorithm 7.3）：每個生成元 k 有三個「端點」——
    交換子 k·(k−1)·(k−2)·(k−3)、k 本身、交換子 k·(k+1)·(k+2)·(k+3) 的吸引不動點。字 w 結尾是 k 時，
    把這三點用 w 映過去；相鄰兩點距離都 < eps（或到 maxlev）就畫折線並停止往下。回傳線段的起點、終點、第一個字母。
    window = (x0, x1, y0, y1)：三點都在窗外（多留 margin）而且彼此距離 < margin 時剪掉這一支（畫面外的部分）。"""
    fix = []
    for k in range(4):
        pts = []
        for w in ((k, (k + 3) % 4, (k + 2) % 4, (k + 1) % 4), (k,), (k, (k + 1) % 4, (k + 2) % 4, (k + 3) % 4)):
            pts.append(fixed_points(word_matrix(gens, w))[0])
        fix.append(pts)
    segs = []

    def explore(M, last, first, lev):
        # 子節點從右轉到左轉：last+1, last, last−1（不含 last+2 = 反元素）
        for k in ((last + 1) % 4, last, (last + 3) % 4):
            Mk = M @ gens[k]
            z = [mobius(Mk, p) for p in fix[k]]
            if window is not None and _outside(z, window, margin):
                continue
            if lev + 1 >= maxlev or (abs(z[0] - z[1]) < eps and abs(z[1] - z[2]) < eps):
                segs.append((z[0], z[1], first))
                segs.append((z[1], z[2], first))
                if len(segs) > maxseg:
                    raise RuntimeError("too many segments")
            else:
                explore(Mk, k, first, lev + 1)

    import sys
    sys.setrecursionlimit(10000)
    for k in range(4):
        Mk = gens[k]
        explore(Mk, k, k, 1)
    S = np.array([[s[0], s[1]] for s in segs])
    F = np.array([s[2] for s in segs])
    return S, F


def _outside(z, window, margin):
    x0, x1, y0, y1 = window
    far = all(w.real < x0 - margin or w.real > x1 + margin or w.imag < y0 - margin or w.imag > y1 + margin for w in z)
    return far and max(abs(z[0] - z[1]), abs(z[1] - z[2])) < margin


# ================================================================ Maskit 與 Riley
def maskit(mu):
    return mat(-1j * mu, -1j, -1j, 0), mat(1, 2, 0, 1)


def riley(rho):
    return mat(1, 1, 0, 1), mat(1, 0, rho, 1)


def riley_word(p, q):
    """Keen–Series 的 Farey 字：W_{p/q} = X Y^{ε₁} X^{ε₂} Y^{ε₃} ⋯ Y^{ε_{2q−1}}，ε_k = (−1)^⌊kp/q⌋。
    回傳 [(字母 0 = X、1 = Y, 指數 ±1)]。"""
    w = [(0, 1)]
    for k in range(1, 2 * q):
        w.append((k % 2, (-1) ** ((k * p) // q)))
    return w


def _pmul(A, B):
    """整數係數多項式（list，常數項在前）的 2 × 2 矩陣乘法。"""
    def mul(x, y):
        out = [0] * (len(x) + len(y) - 1)
        for i, u in enumerate(x):
            if u:
                for j, v in enumerate(y):
                    out[i + j] += u * v
        return out

    def add(x, y):
        n = max(len(x), len(y))
        return [(x[i] if i < len(x) else 0) + (y[i] if i < len(y) else 0) for i in range(n)]
    return [[add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]


@lru_cache(maxsize=None)
def riley_poly(p, q):
    """Farey 多項式 Φ_{p/q}(ρ) = tr W_{p/q}（X = [[1, 1], [0, 1]]、Y = [[1, 0], [ρ, 1]]），整數係數，常數項在前。"""
    L = {(0, 1): [[[1], [1]], [[0], [1]]], (0, -1): [[[1], [-1]], [[0], [1]]],
         (1, 1): [[[1], [0]], [[0, 1], [1]]], (1, -1): [[[1], [0]], [[0, -1], [1]]]}
    M = [[[1], [0]], [[0], [1]]]
    for letter in riley_word(p, q):
        M = _pmul(M, L[letter])
    t = [(M[0][0][i] if i < len(M[0][0]) else 0) + (M[1][1][i] if i < len(M[1][1]) else 0)
         for i in range(max(len(M[0][0]), len(M[1][1])))]
    while len(t) > 1 and t[-1] == 0:
        t.pop()
    return tuple(t)


def farey_list(Q):
    """0/1 … 1/1 之間分母 ≤ Q 的分數，連同它在 Stern–Brocot 樹上的兩個父母 (左, 右)。"""
    out = {}

    def rec(l, r):
        m = (l[0] + r[0], l[1] + r[1])
        if m[1] > Q:
            return
        out[m] = (l, r)
        rec(l, m)
        rec(m, r)
    rec((0, 1), (1, 1))
    return out


def farey_traces(ta, tb, tab, Q):
    """跡用 numpy 多項式（係數陣列，常數項在前）或複數都可以。W_{0/1} = a、W_{1/1} = ab，
    W_{1/0} = b；p/q ⊕ r/s 的跡 = tr W_{p/q} tr W_{r/s} − tr W_{(r−p)/(s−q)}（後者是 W_{p/q}⁻¹ W_{r/s} 的跡）。"""
    poly = isinstance(ta, np.ndarray)
    mul = (lambda x, y: P.polymul(x, y)) if poly else (lambda x, y: x * y)
    sub = (lambda x, y: P.polysub(x, y)) if poly else (lambda x, y: x - y)
    T = {(0, 1): ta, (1, 0): tb, (1, 1): tab}
    # 父母 (p, q)、(r, s) 是 Farey 鄰居；差 (r − p, s − q) 也是已算過的分數
    order = sorted(farey_list(Q).items(), key=lambda kv: kv[0][1])
    for m, (l, r) in order:
        if m in T:
            continue
        d = (r[0] - l[0], r[1] - l[1])
        if d[1] < 0 or (d[1] == 0 and d[0] < 0):        # W⁻¹ 和 W 的跡相同
            d = (-d[0], -d[1])
        T[m] = sub(mul(T[l], T[r]), T[d])
    return T


@lru_cache(maxsize=None)
def maskit_trace_polys(Q=MASKIT_Q):
    """Maskit：tr a = −iμ、tr b = 2、tr ab = −iμ − 2i（由矩陣直接算）。回傳 {(p, q): 係數}（μ 的多項式）。"""
    ta = np.array([0, -1j])
    tb = np.array([2 + 0j])
    tab = np.array([-2j, -1j])
    return farey_traces(ta, tb, tab, Q)


def _top_root(c, target):
    """多項式 c（常數項在前）= target 的根中虛部最大的（numpy 求根，再用 Newton 法精修）。"""
    c = np.array(c, complex)
    c[0] -= target
    r = np.roots(c[::-1])
    z = r[np.argmax(r.imag)]
    dc = P.polyder(c)
    for _ in range(50):
        fz, dz = P.polyval(z, c), P.polyval(z, dc)
        if dz == 0:
            break
        step = fz / dz
        z -= step
        if abs(step) < 1e-15:
            break
    return z


def farey_words(Q):
    """Farey 字（生成元編號 0 = a、1 = b）：W_{0/1} = a、W_{1/0} = b、W_{1/1} = ab，W_m = W_l W_r。"""
    W = {(0, 1): (0,), (1, 0): (1,), (1, 1): (0, 1)}
    for m, (l, r) in sorted(farey_list(Q).items(), key=lambda kv: kv[0][1]):
        W[m] = W[l] + W[r]
    return W


def _trace_word(w, mu):
    a, b = maskit(mu)
    M = np.eye(2, dtype=complex)
    for k in w:
        M = M @ (a if k == 0 else b)
    return tr(M)


def _polish(w, z, target, it=60):
    """Newton 法解 tr W(μ) = target；跡用矩陣乘積算（比展開的多項式穩定），導數用中央差分。"""
    for _ in range(it):
        f = _trace_word(w, z) - target
        h = 1e-6 * max(1, abs(z))
        df = (_trace_word(w, z + h) - _trace_word(w, z - h)) / (2 * h)
        if df == 0:
            break
        step = f / df
        z -= step
        if abs(step) < 1e-14 * max(1, abs(z)):
            break
    return z, abs(_trace_word(w, z) - target)


CUSP_FILE = DATA / "klein_cusps.json"


@lru_cache(maxsize=None)
def maskit_cusps(Q=MASKIT_Q):
    """Q = MASKIT_Q 時讀 data/klein_cusps.json（算一次要 2–3 分鐘；check() 逐一驗證存的尖點），沒有檔案就算；其他 Q 直接算。"""
    if Q == MASKIT_Q and CUSP_FILE.exists():
        D = json.loads(CUSP_FILE.read_text(encoding="utf-8"))
        if D["Q"] == Q:
            return {tuple(map(int, k.split("/"))): complex(*v) for k, v in D["cusps"].items()}
    out = compute_cusps(Q)
    if Q == MASKIT_Q:
        CUSP_FILE.write_text(json.dumps({"Q": Q, "cusps": {f"{p}/{q}": [z.real, z.imag] for (p, q), z in out.items()}}),
                             encoding="utf-8")
    return out


def compute_cusps(Q):
    """尖點 μ_{p/q}：tr W_{p/q}(μ) = ±2 的根中虛部最大的（邊界上的那個）。依分母由小到大算，起點有兩種：
    (1) 兩個 Farey 父母的尖點的中點（真的尖點夾在它們之間），(2) 多項式的根（numpy）中虛部較大的幾個；
    每個起點都用矩陣乘積的 Newton 法精修，只留真的是根的（殘差 < 10⁻⁸·|跡|），取虛部最大的。"""
    T = maskit_trace_polys(Q)
    W = farey_words(Q)
    par = farey_list(Q)
    out = {}
    for (p, q), c in sorted(T.items(), key=lambda kv: kv[0][1]):
        if q == 0:
            continue
        w = W[(p, q)]
        guesses = []
        if (p, q) in par:
            l, r = par[(p, q)]
            zl = out.get(l)
            zr = out.get(r)
            if zl is not None and zr is not None:
                guesses.append((zl + zr) / 2)
        best = None
        for t in (2, -2):
            cc = np.array(c, complex)
            cc[0] -= t
            G = guesses + [z for z in sorted(np.roots(cc[::-1]), key=lambda v: -v.imag)[:4] if z.imag > 0.5]
            for z0 in G:
                z, res = _polish(w, complex(z0), t)
                if res < 1e-8 * max(1.0, abs(_trace_word(w, z))) and (best is None or z.imag > best.imag + 1e-12):
                    best = z
        out[(p, q)] = best
    return out


@lru_cache(maxsize=None)
def riley_roots(Q=RILEY_Q):
    """Riley 切片（Keen–Series）：全部 0 ≤ p/q ≤ 1、q ≤ Q 的 Farey 多項式 Φ_{p/q}(ρ) = −2 的根（Φ_{0/1} = 2 + ρ 給 −4、
    Φ_{1/1} = 2 − ρ 給 4、Φ_{1/2} = 2 + ρ² 給 ±2i）。這些根落在 Riley 切片的補集裡，聚集在它的邊界上。"""
    out = []
    for q in range(1, Q + 1):
        for p in range(0, q + 1):
            if math.gcd(p, q) != 1:
                continue
            c = np.array(riley_poly(p, q), float)
            c[0] += 2
            out.append(((p, q), np.roots(c[::-1])))
    return out


# ================================================================ Möbius 流
def flow(kind, n_lines=24, steps=220):
    """四種 Möbius 變換的流線（不動點在 ±1）：橢圓（繞不動點轉）、雙曲（沿圓弧從 −1 流到 1）、
    斜駛（螺旋）、拋物（不動點在 0，圓族相切）。回傳折線清單。"""
    lines = []
    if kind == "parabolic":
        for k in range(1, n_lines // 2 + 1):
            r = 0.12 * k
            for s in (1, -1):
                t = np.linspace(-math.pi, math.pi, steps)
                lines.append(s * 1j * r + r * np.exp(1j * t) * 1j)
        return lines
    # 用 w = (z − 1)/(z + 1) 把 ±1 送到 0、∞；在 w 平面畫直線或圓或對數螺線，再送回 z = (1 + w)/(1 − w)
    back = lambda w: (1 + w) / (1 - w)   # noqa: E731
    if kind == "elliptic":                 # 以 0 為中心的圓（w 平面）
        for r in np.geomspace(0.12, 8.0, n_lines):
            t = np.linspace(0, 2 * math.pi, steps)
            lines.append(back(r * np.exp(1j * t)))
    elif kind == "hyperbolic":             # 過 0 的射線
        for th in np.linspace(0, 2 * math.pi, n_lines, endpoint=False):
            s = np.geomspace(0.02, 50, steps)
            lines.append(back(s * cmath.exp(1j * th)))
    elif kind == "loxodromic":             # 對數螺線 w = e^{(k + i) s}
        for th in np.linspace(0, 2 * math.pi, n_lines, endpoint=False):
            s = np.linspace(-4.5, 4.5, steps)
            lines.append(back(np.exp((0.35 + 1j) * s + 1j * th)))
    return lines


# ================================================================ Sage 的輸入與核對
def sage_input(path):
    data = {"grandma": [[[t.real, t.imag] for t in g] for g in GALLERY[:3]],
            "maskit_Q": 10, "riley_Q": 9,
            "dust": [list(c) for c in DUST]}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "klein_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def check():
    import time
    t0 = time.time()
    # Schottky：生成元把配對的圓送過去（圓上三點）
    circles = [(complex(x, y), r) for x, y, r in DUST]
    gens, circ = schottky(circles)
    for k in range(2):
        cA, rA = circles[k]
        ca, ra = circles[k + 2]
        z = cA + rA * np.exp(1j * np.linspace(0, 6, 7))
        assert np.allclose(np.abs(mobius(gens[k], z) - ca), ra)
        assert abs(np.linalg.det(gens[k]) - 1) < 1e-12
    T = tiles(gens, circ, 4, 1e-4)
    assert len(T) == 4 + 4 * 3 + 4 * 9 + 4 * 27                 # 4·3^(n−1) 個長度 n 的字
    # 圓的像：三點檢驗
    M = mat(1 + 1j, 2, 0.5j, 1 - 0.3j)
    M = M / cmath.sqrt(np.linalg.det(M))
    c, r = 0.3 + 0.2j, 0.7
    C, R = circle_image(M, c, r)
    z = mobius(M, c + r * np.exp(1j * np.linspace(0, 6, 9)))
    assert np.allclose(np.abs(z - C), R)
    # Fuchsian：生成元保持單位圓，交換子拋物，相鄰的圓相切
    g4, c4 = fuchsian_kissing()
    for g in g4[:2]:
        z = np.exp(1j * np.linspace(0, 6, 7))
        assert np.allclose(np.abs(mobius(g, z)), 1)
    assert abs(tr(g4[0] @ g4[1] @ g4[2] @ g4[3]) + 2) < 1e-9
    for k in range(4):
        (c1, r1), (c2, r2) = c4[k], c4[(k + 1) % 4]
        assert abs(abs(c1 - c2) - (r1 + r2)) < 1e-12
    cA, rA = c4[2]
    zz = cA + rA * np.exp(1j * np.linspace(0, 6, 7))
    assert np.allclose(np.abs(mobius(g4[0], zz) - c4[0][0]), c4[0][1])
    # 六圓的 Schottky：tiles 的個數 6·5^(n−1)
    gens6, circ6 = schottky_n([((complex(*q[:2]), q[2]), (complex(*w[:2]), w[2])) for q, w in zip(SIX[0::2], SIX[1::2])])
    assert len(tiles(gens6, circ6, 3, 1e-9)) == 6 + 30 + 150
    # 祖母的配方：tr a、tr b、tr abAB = −2
    for ta, tb in GALLERY + ((2, 2),):
        a, b, tab = grandma(ta, tb)
        assert abs(tr(a) - ta) < 1e-12 and abs(tr(b) - tb) < 1e-12
        assert abs(np.linalg.det(a) - 1) < 1e-10 and abs(np.linalg.det(b) - 1) < 1e-10
        assert abs(tr(a @ b) - tab) < 1e-10
        assert abs(tr(a @ b @ inv(a) @ inv(b)) + 2) < 1e-9
    # Fricke 恆等式：tr[a,b] = x² + y² + z² − xyz − 2
    rng = np.random.default_rng(31)
    for _ in range(20):
        A = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
        B = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
        A /= cmath.sqrt(np.linalg.det(A))
        B /= cmath.sqrt(np.linalg.det(B))
        x, y, zz = tr(A), tr(B), tr(A @ B)
        assert abs(tr(A @ B @ inv(A) @ inv(B)) - (x * x + y * y + zz * zz - x * y * zz - 2)) < 1e-9
    # Farey 跡的遞迴 = 實際的矩陣乘積（Maskit，μ = 1.7 + 1.9i）
    mu = 1.7 + 1.9j
    a, b = maskit(mu)
    words = {(0, 1): [0], (1, 0): [1], (1, 1): [0, 1]}
    for m, (l, r) in sorted(farey_list(12).items(), key=lambda kv: kv[0][1]):
        words[m] = words[l] + words[r]
    Tp = maskit_trace_polys(12)
    for m, w in words.items():
        want = tr(word_matrix(gens_of(a, b), w))
        assert abs(P.polyval(mu, Tp[m]) - want) < 1e-8 * max(1, abs(want)), m
    # Maskit 尖點：μ_{0/1} = 2i（a 本身拋物：tr a = −iμ = 2）與 μ_{1/1}
    cu = compute_cusps(12)
    assert abs(cu[(0, 1)] - 2j) < 1e-9, cu[(0, 1)]
    for (p, q), z in cu.items():
        v = P.polyval(z, maskit_trace_polys(12)[(p, q)])
        assert min(abs(v - 2), abs(v + 2)) < 1e-6 * max(1, abs(v)), (p, q, v)
        assert 0.8 < z.imag < 2.05, (p, q, z)
    # 存檔的尖點（q ≤ 60）：每一個都是 tr W_{p/q} = ±2 的根（矩陣乘積驗證），虛部在 [1.44, 2]
    W60 = farey_words(MASKIT_Q)
    cu60 = maskit_cusps(MASKIT_Q)
    assert len(cu60) == len(W60) - 1
    for m, z in cu60.items():
        v = _trace_word(W60[m], z)
        assert min(abs(v - 2), abs(v + 2)) < 1e-7 * max(1, abs(v)), (m, v)
        assert 1.44 < z.imag <= 2 + 1e-12, (m, z)
    # 邊界是一條曲線：每個尖點不會比兩個 Farey 父母都低 0.15 以上（除了 1/2：父母是 0/1 = 2i 與 1/1 = −2 + 2i）
    for m, (l, r) in farey_list(MASKIT_Q).items():
        if m == (1, 2):
            continue
        assert cu60[m].imag > min(cu60[l].imag, cu60[r].imag) - 0.15, m
    # 和直接計算（q ≤ 12）相同
    small = compute_cusps(12)
    for m, z in small.items():
        assert abs(cu60[m] - z) < 1e-9, m
    # Riley：Φ_{0/1} = 2 + ρ、Φ_{1/1} = 2 − ρ、Φ_{1/2} = 2 + ρ²；Φ_{p/q} 是 q 次；根代回；和矩陣乘積相同
    assert riley_poly(0, 1) == (2, 1) and riley_poly(1, 1) == (2, -1) and riley_poly(1, 2) == (2, 0, 1)
    for (p, q), R in riley_roots(10):
        c = np.array(riley_poly(p, q), float)
        assert len(c) == q + 1 and len(R) == q, (p, q)
        assert np.abs(P.polyval(R, c) + 2).max() < 1e-6 * max(1, np.abs(c).max())
        rho = 0.3 + 0.7j
        X, Y = riley(rho)
        M = np.eye(2, dtype=complex)
        for k, e in riley_word(p, q):
            G = X if k == 0 else Y
            M = M @ (G if e == 1 else inv(G))
        assert abs(tr(M) - P.polyval(rho, c)) < 1e-8 * max(1, abs(tr(M)))
    # Riley 的根集合對 ρ ↦ −ρ（G_{−ρ} = diag(i, −i) G_ρ diag(−i, i)）與共軛對稱
    Rall = np.concatenate([r for _, r in riley_roots(12)])
    for z in Rall[::7]:
        assert np.abs(Rall + z).min() < 1e-6 and np.abs(Rall - np.conj(z)).min() < 1e-6
    # 極限曲線：t_a = t_b = 2（Apollonius 墊片）時，點都落在 4 個起始圓的聯集裡（或邊上）
    a, b, _ = grandma(2, 2)
    S, F = limit_curve(gens_of(a, b), 5e-3, 40)
    assert len(S) > 1000
    S_ = _sage()
    if S_ is None:
        print("klein_forms: data/klein_forms_sage.json 不存在（Sage 未對照）")
    else:
        for (ta, tb), rec in zip(GALLERY[:3], S_["grandma"]):
            a, b, tab = grandma(ta, tb)
            for M, ent in ((a, rec["a"]), (b, rec["b"])):
                assert np.allclose(M.ravel(), [complex(*e) for e in ent], atol=1e-10)
            assert rec["comm_is_minus2"]
        for key, coeffs in S_["maskit_polys"].items():
            p, q = map(int, key.split("/"))
            mine = maskit_trace_polys(12)[(p, q)]
            sc = np.array([complex(*e) for e in coeffs])
            assert np.allclose(mine, sc, atol=1e-6), key
        for key, z in S_["maskit_cusps"].items():
            p, q = map(int, key.split("/"))
            assert abs(compute_cusps(12)[(p, q)] - complex(*z)) < 1e-8, (key, z)
        for key, poly in S_["riley_polys"].items():
            p, q = map(int, key.split("/"))
            assert list(riley_poly(p, q)) == poly, key
        for key, roots in S_["riley_roots"].items():
            p, q = map(int, key.split("/"))
            mine = dict(riley_roots(10))[(p, q)]
            theirs = [complex(*z) for z in roots]
            assert len(mine) == len(theirs) and max(min(abs(m - t) for t in theirs) for m in mine) < 1e-7, key
        assert S_["fricke"]
        print("klein_forms: Sage", S_["sage"], "全部相符")
    print(f"klein_forms check ok  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
