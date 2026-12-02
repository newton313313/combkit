"""
group_art.py —— 小群的肖像（groupart）的畫法：純色底、無光暈。

    stress_layout(A)                 應力最小化（SMACOF，古典 MDS 起始）的圖版面
    table_colors(T, order, colors)   乘法表依 order 排列後每格的顏色（colors[積]）→ (n, n, 3) 陣列，給 cells 用
    radial_tree(parent, root)        有根樹的放射狀版面：深度是半徑，角度依葉子數分配
    cyclo_label(z)                   特徵標值的寫法：整數、±ω、±ω²、±i…
    GroupPlate                       沿用 GasketPlate；新增 donut（環形的分段）
    PAL 新增 CARMINE、SPRUCE、FLAX、CREAM

數學在 combkit/group_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import cmath
import math

import numpy as np

from combkit.draw.gasket_art import *  # noqa: F401,F403   （含 gasket_art 以前的調色盤與畫法）
from combkit.draw.gasket_art import GasketPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "CARMINE": _flat("#1A0E12", "#F5EBE6", ["#F5EBE6", "#E63946", "#F4A261", "#2A9D8F", "#E9C46A", "#8D99AE", "#A8DADC"], False),
    "SPRUCE":  _flat("#0E1A18", "#E9F1EC", ["#E9F1EC", "#F6AE2D", "#33A1FD", "#F26419", "#86BA90", "#C4A5E8", "#FBE7C6"], False),
    "FLAX":    _flat("#F6F1E4", "#2B2A26", ["#2B2A26", "#BF4342", "#3A7CA5", "#E4A11B", "#4A7C59", "#7E5A9B", "#D9824B"]),
    "CREAM":   _flat("#FAF6EE", "#1F2430", ["#1F2430", "#C0392B", "#2C7DA0", "#E67E22", "#27AE60", "#8E44AD", "#16A085"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def stress_layout(A, it=400, dim=2):
    """應力最小化（SMACOF）：讓距離接近圖上的最短路徑長；由古典 MDS 起始，對稱的圖會畫得對稱。dim = 3 時回傳空間座標。"""
    A = np.asarray(A) > 0
    n = len(A)
    D = np.where(A, 1.0, np.inf)
    np.fill_diagonal(D, 0)
    for k in range(n):
        D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    J = np.eye(n) - 1.0 / n
    Bc = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(Bc)
    X = V[:, -dim:] * np.sqrt(np.maximum(w[-dim:], 1e-9))
    W = np.where(D > 0, 1.0 / np.where(D > 0, D, 1) ** 2, 0)
    Lw = -W.copy()
    np.fill_diagonal(Lw, W.sum(1))
    Lp = np.linalg.pinv(Lw)
    for _ in range(it):
        dist = np.linalg.norm(X[:, None] - X[None], axis=2)
        np.fill_diagonal(dist, 1)
        Bm = -W * D / np.maximum(dist, 1e-9)
        np.fill_diagonal(Bm, 0)
        np.fill_diagonal(Bm, -Bm.sum(1))
        X = Lp @ Bm @ X
    X -= X.mean(0)
    return X / np.abs(X).max()


def best_projection(X3, tries=600, seed=0):
    """在隨機旋轉中挑一個投影到平面後，頂點兩兩最近距離最大的。"""
    rng = np.random.default_rng(seed)
    best, bx = -1, None
    for _ in range(tries):
        Q, _r = np.linalg.qr(rng.normal(size=(3, 3)))
        P = X3 @ Q[:, :2]
        d = np.linalg.norm(P[:, None] - P[None], axis=2)
        np.fill_diagonal(d, np.inf)
        m = d.min() / (np.abs(P).max() + 1e-12)
        if m > best:
            best, bx = m, P
    return bx / np.abs(bx).max()


def cycle_layout(T, cycles):
    """循環圖的版面。cycles：極大循環子群的序列（由單位元 0 開始）。
    幾個循環共有的元素生成一個循環子群 K（核心）：K 的元素放在中央的多邊形（|K| = 2 時是一條橫線），
    含 K 的循環畫成一層層的透鏡（每兩個相鄰的 K 元素之間是一段向外鼓的弧）；其他循環是從單位元長出的花瓣。"""
    T = np.asarray(T)
    sets = [set(c) for c in cycles]
    U = set()
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            U |= (sets[i] & sets[j]) - {0}
    K = {0}
    if U:
        frontier = [0]
        while frontier:
            new = []
            for x in frontier:
                for u in U:
                    y = int(T[x, u])
                    if y not in K:
                        K.add(y)
                        new.append(y)
            frontier = new
    core = [c for c in cycles if U and K <= set(c)]
    petals = [c for c in cycles if c not in core]
    pos = {}
    s = len(K)
    if core:
        h0 = next(x for x in K if x and len(_powers(T, x)) == s)
        Kseq = _powers(T, h0)
        if s == 2:
            Kpos = {Kseq[0]: np.array([-0.5, 0.0]), Kseq[1]: np.array([0.5, 0.0])}
            cen = np.array([0.0, 0.0])
        else:
            ang = math.pi + 2 * math.pi * np.arange(s) / s
            Kpos = {k: 0.45 * np.array([math.cos(a), math.sin(a)]) for k, a in zip(Kseq, ang)}
            cen = np.array([0.0, 0.0])
        pos.update(Kpos)
        nT = len(core)
        for t, seq in enumerate(sorted(core, key=len)):
            m = len(seq)
            step = m // s
            amp = 0.22 + 0.5 * (t + 1) / nT
            for j in range(s):
                A, B = seq[j * step], seq[((j + 1) * step) % m]
                pa, pb = Kpos[A], Kpos[B]
                mid = (pa + pb) / 2
                if s == 2:
                    nrm = np.array([0.0, 1.0 if j == 0 else -1.0])
                else:
                    nrm = (mid - cen) / (np.linalg.norm(mid - cen) + 1e-12)
                ctrl = mid + nrm * amp * 2
                for r in range(1, step):
                    u = r / step
                    pos[seq[j * step + r]] = (1 - u) ** 2 * pa + 2 * u * (1 - u) * ctrl + u ** 2 * pb
        e = Kpos[0]
        span = (math.radians(120), math.radians(240))
    else:
        e = np.array([0.0, 0.0])
        pos[0] = e
        span = (0.0, 2 * math.pi)
    n = len(petals)
    for i, seq in enumerate(sorted(petals, key=lambda c: -len(c))):
        if span[1] - span[0] >= 2 * math.pi - 1e-9:
            th = span[0] + (span[1] - span[0]) * i / max(n, 1) + (math.pi if n == 1 else 0)
        else:
            th = span[0] + (span[1] - span[0]) * (i + 0.5) / max(n, 1)
        m = len(seq)
        if m == 2:
            pos[seq[1]] = e + 0.75 * np.array([math.cos(th), math.sin(th)])
        elif n == 1:
            rho = 0.9
            c = e + rho * np.array([math.cos(th), math.sin(th)])
            for k in range(1, m):
                a = th + math.pi + 2 * math.pi * k / m
                pos[seq[k]] = c + rho * np.array([math.cos(a), math.sin(a)])
        else:
            L, Wd = 0.55 + 0.05 * m, 0.1 + 0.025 * m                # 淚滴形的花瓣：長 L、寬 ±Wd
            u = np.array([math.cos(th), math.sin(th)])
            v = np.array([-u[1], u[0]])
            for k in range(1, m):
                s_ = k / m
                pos[seq[k]] = e + L * math.sin(math.pi * s_) * u + Wd * math.sin(2 * math.pi * s_) * v
    P = np.array([pos[i] for i in range(len(T))])
    P -= (P.max(0) + P.min(0)) / 2
    return P / np.abs(P).max()


def _powers(T, g):
    out, x = [0], g
    while x != 0:
        out.append(x)
        x = int(T[x, g])
    return out


def table_colors(T, order, colors):
    order = list(order)
    C = np.array([[hexrgb(colors[int(T[a, b])]) for b in order] for a in order], float)
    return C


def radial_tree(parent, root):
    n = len(parent)
    kids = [[] for _ in range(n)]
    for v, p in enumerate(parent):
        if v != root and p is not None:
            kids[p].append(v)
    depth = [0] * n
    leaves = [0] * n

    def count(v, d):
        depth[v] = d
        if not kids[v]:
            leaves[v] = 1
        else:
            leaves[v] = sum(count(c, d + 1) for c in kids[v])
        return leaves[v]
    count(root, 0)
    ang = [0.0] * n

    def place(v, a0, a1):
        ang[v] = (a0 + a1) / 2
        a = a0
        for c in sorted(kids[v], key=lambda c: -leaves[c]):
            w = (a1 - a0) * leaves[c] / leaves[v]
            place(c, a, a + w)
            a += w
    place(root, 0.0, 2 * math.pi)
    return np.array(depth), np.array(ang)


def cyclo_label(z, tol=1e-7):
    z = complex(z)
    if abs(z.imag) < tol:
        return str(int(round(z.real))) if abs(z.real - round(z.real)) < tol else f"{z.real:.2f}"
    w = cmath.exp(2j * math.pi / 3)
    for s in (1, -1, 2, -2):
        for k, name in ((1, r"\omega"), (2, r"\omega^2")):
            if abs(z - s * w ** k) < tol:
                return ("" if s == 1 else "-" if s == -1 else f"{s}") + name
    for s in (1, -1, 2, -2):
        if abs(z - s * 1j) < tol:
            return ("" if s == 1 else "-" if s == -1 else f"{s}") + "i"
    return f"{z.real:.2f}{z.imag:+.2f}i"


class GroupPlate(GasketPlate):
    def donut(self, c, r0, r1, sizes, cols, gap=0.02):
        tot = float(sum(sizes))
        a = math.pi / 2
        for s, col in zip(sizes, cols):
            da = 2 * math.pi * s / tot
            self.add(AnnularSector(inner_radius=r0, outer_radius=r1, angle=-(da - gap), start_angle=a - gap / 2)
                     .set_fill(col, 1).set_stroke(width=0).shift([c[0], c[1], 0]))
            a -= da
