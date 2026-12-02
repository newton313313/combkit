"""
basic_topo.py（由 armstrong_bt 的 codes\\utils\\bt_intro.py 同步）—— Armstrong《Basic Topology》書前＋第 1 章（Introduction）的數學（純 Python，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BI：from utils import basic_topo as BI。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。

一、多面體（書 §1.1）：Poly(name, verts, faces)，verts 是 3D 座標、faces 是頂點編號的多邊形（外法向逆時針）
    POLYS：tetra、cube、octa、icosa、dodeca（正多面體）、house（立方體加屋頂）、lprism（L 形柱，非凸，圖 1.1 右的替身）、
           cube_in_cube（大立方體挖掉小立方體：兩片表面，圖 1.2）、frame（中間穿洞的方框，圖 1.3）、two_cubes（兩個立方體只在一點相接：不算多面體）
    p.v、p.e、p.f、p.euler()（v − e + f）、p.edges（排序過的 (i, j)）、p.edge_faces()（邊 → 兩個面）、
    p.components()（頂點與邊的連通塊數）、p.is_polyhedron()（每條邊恰在兩個面上、每個頂點周圍的面接成一圈；two_cubes 回 False）
    vef(name) → (v, e, f, v−e+f)
二、von Staudt 的證明（書 pp. 3–4）
    spanning_tree(p, root=0)：BFS 生成樹的邊（p.v − 1 條）；dual_graph(p, tree)：Γ 的頂點＝面、邊＝不在樹上的邊（連接它兩側的面）
    graph_components(n, edges)、cycle_rank(n, edges)（= e − v + 連通塊數；0 就是森林）、find_cycle(n, edges)（一個圈的頂點序列，沒有回 None）
    staudt(name) → dict(vT, eT, vG, eG, total, gamma_is_tree)：cube → 8, 7, 6, 5, 2, True；frame → 16, 15, 16, 17, 0, False
    CUBE_SCHLEGEL：立方體的 Schlegel 圖（2D）pos[i]、face_pt[k]（對偶頂點的位置；外面那個面放在右外側）
三、Legendre 的證明（書 p. 8）
    face_angles(p, k)：第 k 面徑向投影到單位球後的內角；sph_area_girard(p, k) = Σα − (n−2)π；sph_area_solid(p, k)（立體角公式，第二種算法）
    legendre(name) → (各面面積的和, 2πv − 2πe + 2πf)，兩者都等於 4π
四、拓撲等價（書 pp. 6–7）
    hom_f(x) = x/(1+|x|) + 2：ℝ → (1, 3)；hom_f_inv(y)；HOM_TABLE（x, f(x)）
    hyperboloid_to_annulus(r, θ, z) → (f(z), θ)
    stereo(x, y, z) = (x/(1−z), y/(1−z))、stereo_inv(X, Y)（問題 12）
    wrap(x) = e^{2πix}（例 3：[0,1) → C 一對一、映成、連續，反函數不連續）；WRAP_DELTA = 1/8：1 附近的小弧拉回去是 [0, δ) ∪ (1−δ, 1) 兩段
    sup_dist(f, g, n)：例 5 的距離 sup|f − g|（取樣）；SUP_EXAMPLE：f(x) = x、g(x) = x² 在 [0,1] 上 → 1/4（x = 1/2）
五、曲面（書 §1.3、§1.5）
    surface(handles, mobius) → dict(name, chi, orientable, normal)：正規形（有 Möbius 帶就換成 2·handles + mobius 個 Möbius 帶）
    SURFACE_LIST：球、環面、雙環面、射影平面、Klein 瓶、三個 Möbius 帶 …；chi = 2 − 2h − m（第 7 章才證明，這裡當預告）
    mobius_cut(k, c) → 各片 (繞幾圈, 半扭幾次)：k 個半扭的帶子沿離中心 c（0 = 正中央，0 < c < 1）剪開（問題 14–16）
    KLEIN = 兩個 Möbius 帶（問題 27）
六、拓撲不變量（書 §1.6）
    cut_components(graph, v)：拿掉一個點後剩幾塊；line_graph(n)、grid_graph(n)、circle_graph(n)、spike_graph(n, m)（問題 23）
    cut_points(graph)：拿掉後會斷開的點（圓：沒有；帶刺的圓：有）
    winding(loop, n)：繞原點幾圈（數值）；ANNULUS_LOOPS：代表 0、−1、+2 的三個環路（圖 1.22）
七、正多面體（問題 6、7）：regular_solutions() → [(p, q, e, v, f, 名稱)]，1/p + 1/q = 1/2 + 1/e 只有五組
八、書的地圖（前言）：CHAPTER_MAP = [(章, 中文標題, 書頁, 主線)]；主線 point（點集）、geom（幾何）、alg（代數）
九、Sage 對照：python utils/bt_intro.py --sage-input 寫出 sage_check/bt_intro_input.json；
    在 sage_check\\ 裡執行 ..\\..\\..\\..\\sage_check\\sage_run.bat bt_intro_sage.py 得到 bt_intro_sage.json；check() 讀它比對。
"""
import json
import math
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path

PHI = (1 + 5 ** 0.5) / 2
SAGE_DIR = Path(__file__).resolve().parent / "data"


# =============================================================================
# 一、多面體
# =============================================================================
class Poly:
    def __init__(self, name, verts, faces):
        self.name, self.verts, self.faces = name, [tuple(map(float, v)) for v in verts], [tuple(f) for f in faces]
        es = set()
        for f in self.faces:
            for a, b in zip(f, f[1:] + f[:1]):
                es.add((min(a, b), max(a, b)))
        self.edges = sorted(es)

    v = property(lambda s: len(s.verts))
    e = property(lambda s: len(s.edges))
    f = property(lambda s: len(s.faces))

    def euler(self):
        return self.v - self.e + self.f

    def edge_faces(self):
        d = defaultdict(list)
        for k, f in enumerate(self.faces):
            for a, b in zip(f, f[1:] + f[:1]):
                d[(min(a, b), max(a, b))].append(k)
        return dict(d)

    def components(self):
        return graph_components(self.v, self.edges)

    def is_polyhedron(self):
        """書 p. 2 的條件：兩個多邊形相交就交在一條公共邊、每條邊恰在兩個面上、每個頂點周圍的面接成一圈。"""
        if any(len(fs) != 2 for fs in self.edge_faces().values()):
            return False
        for x in range(self.v):
            around = [k for k, f in enumerate(self.faces) if x in f]
            adj = {k: set() for k in around}           # 兩面相鄰 ⇔ 共用一條以 x 為端點的邊
            for (a, b), fs in self.edge_faces().items():
                if x in (a, b) and all(k in adj for k in fs):
                    adj[fs[0]].add(fs[1])
                    adj[fs[1]].add(fs[0])
            seen, stack = {around[0]}, [around[0]]
            while stack:
                for y in adj[stack.pop()] - seen:
                    seen.add(y)
                    stack.append(y)
            if len(seen) != len(around) or any(len(a) != 2 for a in adj.values()):
                return False
        return True


def _prism(poly2d, z0=0.0, z1=1.0):
    """平面多邊形（逆時針）拉成柱：頂點 0..n−1 在底、n..2n−1 在頂。"""
    n = len(poly2d)
    verts = [(x, y, z0) for x, y in poly2d] + [(x, y, z1) for x, y in poly2d]
    faces = [tuple(range(n - 1, -1, -1)), tuple(range(n, 2 * n))]
    faces += [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)]
    return verts, faces


def _cube(c=(0, 0, 0), s=1.0, offset=0):
    cx, cy, cz = c
    verts = [(cx + s * x, cy + s * y, cz + s * z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
    q = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    return verts, [tuple(offset + i for i in f) for f in q]


def _icosa():
    vs = []
    for a in (-1, 1):
        for b in (-1, 1):
            vs += [(0, a, b * PHI), (a, b * PHI, 0), (b * PHI, 0, a)]
    n = len(vs)
    d = lambda i, j: sum((vs[i][k] - vs[j][k]) ** 2 for k in range(3))
    faces = []
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                if abs(d(i, j) - 4) < 1e-9 and abs(d(j, k) - 4) < 1e-9 and abs(d(i, k) - 4) < 1e-9:
                    faces.append(_orient(vs, (i, j, k)))
    return vs, faces


def _orient(vs, f):
    """讓面的頂點逆時針（從外面看）。中心在原點的凸體才用。"""
    a, b, c = (vs[i] for i in f[:3])
    u = [b[k] - a[k] for k in range(3)]
    w = [c[k] - a[k] for k in range(3)]
    nrm = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
    cen = [sum(vs[i][k] for i in f) / len(f) for k in range(3)]
    return tuple(f) if sum(nrm[k] * cen[k] for k in range(3)) > 0 else tuple(reversed(f))


def _dodeca():
    """正十二面體＝正二十面體的對偶：頂點是各三角形的中心，面是繞著二十面體每個頂點的五個三角形。"""
    iv, ifs = _icosa()
    cen = [tuple(sum(iv[i][k] for i in f) / 3 for k in range(3)) for f in ifs]
    faces = []
    for x in range(len(iv)):
        ring = [k for k, f in enumerate(ifs) if x in f]
        # 依繞頂點的角度排序
        ax = iv[x]
        ref = [cen[ring[0]][k] - ax[k] for k in range(3)]
        nn = math.sqrt(sum(a * a for a in ax))
        n_ = [a / nn for a in ax]
        e2 = (n_[1] * ref[2] - n_[2] * ref[1], n_[2] * ref[0] - n_[0] * ref[2], n_[0] * ref[1] - n_[1] * ref[0])
        ang = lambda k: math.atan2(sum((cen[k][i] - ax[i]) * e2[i] for i in range(3)), sum((cen[k][i] - ax[i]) * ref[i] for i in range(3)))
        faces.append(_orient(cen, tuple(sorted(ring, key=ang))))
    return cen, faces


def _build():
    P = {}
    P["tetra"] = Poly("tetra", [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], [])
    tv = P["tetra"].verts
    P["tetra"] = Poly("tetra", tv, [_orient(tv, f) for f in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]])
    P["cube"] = Poly("cube", *_cube())
    ov = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    P["octa"] = Poly("octa", ov, [_orient(ov, (a, b, c)) for a in (0, 1) for b in (2, 3) for c in (4, 5)])
    P["icosa"] = Poly("icosa", *_icosa())
    P["dodeca"] = Poly("dodeca", *_dodeca())
    hv, hf = _cube()
    hv = hv + [(0, 0, 2.0)]                                       # 屋頂：拿掉頂面 z = +1，換成四個三角形
    top = (1, 5, 7, 3)
    hf = [f for f in hf if f != top] + [(1, 5, 8), (5, 7, 8), (7, 3, 8), (3, 1, 8)]
    P["house"] = Poly("house", hv, hf)
    L = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
    P["lprism"] = Poly("lprism", *_prism(L))
    a, fa = _cube(s=2.0)
    b, fb = _cube(s=1.0, offset=8)
    fb = [tuple(reversed(f)) for f in fb]                         # 內側的表面法向朝內（朝空腔）
    P["cube_in_cube"] = Poly("cube_in_cube", a + b, fa + fb)
    outer = [(-2, -2), (2, -2), (2, 2), (-2, 2)]
    inner = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    fv = [(x, y, z) for z in (0, 1) for x, y in outer] + [(x, y, z) for z in (0, 1) for x, y in inner]
    # 編號：外底 0–3、外頂 4–7、內底 8–11、內頂 12–15
    ff = []
    for i in range(4):
        j = (i + 1) % 4
        ff.append((i, j, 4 + j, 4 + i))                          # 外側
        ff.append((8 + j, 8 + i, 12 + i, 12 + j))                # 內側（洞的牆）
        ff.append((4 + i, 4 + j, 12 + j, 12 + i))                # 頂面梯形
        ff.append((j, i, 8 + i, 8 + j))                          # 底面梯形
    P["frame"] = Poly("frame", fv, ff)
    a, fa = _cube(c=(1, 1, 1))
    b, fb = _cube(c=(-1, -1, -1), offset=8)
    va = a + [v for v in b if v != (0.0, 0.0, 0.0) and v != (0, 0, 0)]
    # 兩個立方體共用原點：第二個立方體的 (0,0,0) 是 b 的第 7 個頂點（+1,+1,+1 角）→ 對應到 a 的第 0 個頂點
    remap = {}
    k = 8
    for idx, v in enumerate(b):
        if tuple(map(float, v)) == (0.0, 0.0, 0.0):
            remap[8 + idx] = 0
        else:
            remap[8 + idx] = k
            k += 1
    fb = [tuple(remap[i] for i in f) for f in fb]
    P["two_cubes"] = Poly("two_cubes", va, fa + fb)
    return P


POLYS = _build()


def vef(name):
    p = POLYS[name]
    return p.v, p.e, p.f, p.euler()


# =============================================================================
# 二、von Staudt
# =============================================================================
def graph_components(n, edges):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        par[find(a)] = find(b)
    return len({find(x) for x in range(n)})


def cycle_rank(n, edges):
    return len(edges) - n + graph_components(n, edges)


def spanning_tree(p, root=0):
    adj = defaultdict(list)
    for a, b in p.edges:
        adj[a].append(b)
        adj[b].append(a)
    seen, tree, q = {root}, [], deque([root])
    while q:
        x = q.popleft()
        for y in sorted(adj[x]):
            if y not in seen:
                seen.add(y)
                tree.append((min(x, y), max(x, y)))
                q.append(y)
    return tree


def dual_graph(p, tree):
    ef = p.edge_faces()
    ts = set(tree)
    return [tuple(ef[e]) for e in p.edges if e not in ts]


def find_cycle(n, edges):
    """回傳一個圈（頂點序列，首尾不重複）；森林回 None。重邊算一個長度 2 的圈。"""
    adj = defaultdict(list)
    for k, (a, b) in enumerate(edges):
        adj[a].append((b, k))
        adj[b].append((a, k))
    parent = {}
    for s in range(n):
        if s in parent:
            continue
        parent[s] = (None, None)
        stack = [s]
        while stack:
            x = stack.pop()
            for y, k in adj[x]:
                if k == parent[x][1]:
                    continue
                if y in parent:
                    path_x, path_y = [x], [y]
                    while parent[path_x[-1]][0] is not None:
                        path_x.append(parent[path_x[-1]][0])
                    while parent[path_y[-1]][0] is not None:
                        path_y.append(parent[path_y[-1]][0])
                    common = next(v for v in path_x if v in path_y)
                    return path_x[:path_x.index(common) + 1] + list(reversed(path_y[:path_y.index(common)]))
                parent[y] = (x, k)
                stack.append(y)
    return None


def staudt(name):
    p = POLYS[name]
    t = spanning_tree(p)
    g = dual_graph(p, t)
    return dict(vT=p.v, eT=len(t), vG=p.f, eG=len(g), total=p.v - (len(t) + len(g)) + p.f,
                gamma_is_tree=cycle_rank(p.f, g) == 0 and graph_components(p.f, g) == 1, tree=t, gamma=g)


# 立方體的 Schlegel 圖：_cube() 的頂點 (x,y,z) ∈ {±1}³，編號 4x' + 2y' + z'（x' = (x+1)/2）。
# 從 z = +1 那一面往下看：z = +1 的四個頂點是外圈（邊長 4），z = −1 的四個是內圈（邊長 2）。
def _schlegel():
    cv = POLYS["cube"].verts
    pos = {i: (2.0 * x, 2.0 * y) if z > 0 else (1.0 * x, 1.0 * y) for i, (x, y, z) in enumerate(cv)}
    face_pt = {}
    for k, f in enumerate(POLYS["cube"].faces):
        zs = [cv[i][2] for i in f]
        if all(z > 0 for z in zs):
            face_pt[k] = (3.0, 0.0)                               # 外面那個面（z = +1）：放在右外側
        else:
            face_pt[k] = tuple(sum(pos[i][c] for i in f) / 4 for c in range(2))
    return pos, face_pt


CUBE_SCHLEGEL = dict(zip(("pos", "face_pt"), _schlegel()))


# =============================================================================
# 三、Legendre
# =============================================================================
def _unit(v):
    n = math.sqrt(sum(a * a for a in v))
    return tuple(a / n for a in v)


def _sub(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def face_angles(p, k):
    f = p.faces[k]
    pts = [_unit(p.verts[i]) for i in f]
    n = len(pts)
    out = []
    for i in range(n):
        a, b, c = pts[i - 1], pts[i], pts[(i + 1) % n]
        ta = _unit(_sub(a, tuple(_dot(a, b) * x for x in b)))     # b 點朝 a 的切向量
        tc = _unit(_sub(c, tuple(_dot(c, b) * x for x in b)))
        out.append(math.acos(max(-1.0, min(1.0, _dot(ta, tc)))))
    return out


def sph_area_girard(p, k):
    al = face_angles(p, k)
    return sum(al) - (len(al) - 2) * math.pi


def sph_area_solid(p, k):
    """第二種算法：從第一個頂點扇形三角化，各三角形用 Van Oosterom–Strackee 的立體角公式。"""
    pts = [_unit(p.verts[i]) for i in p.faces[k]]
    tot = 0.0
    for i in range(1, len(pts) - 1):
        a, b, c = pts[0], pts[i], pts[i + 1]
        num = abs(_dot(a, _cross(b, c)))
        den = 1 + _dot(a, b) + _dot(b, c) + _dot(c, a)
        tot += 2 * math.atan2(num, den)
    return tot


def legendre(name):
    p = POLYS[name]
    return sum(sph_area_girard(p, k) for k in range(p.f)), 2 * math.pi * (p.v - p.e + p.f)


# =============================================================================
# 四、拓撲等價
# =============================================================================
def hom_f(x):
    return x / (1 + abs(x)) + 2


def hom_f_inv(y):
    t = y - 2
    return t / (1 - abs(t))


HOM_TABLE = [(x, hom_f(x)) for x in (-3, -1, 0, 1, 3)]


def hyperboloid_to_annulus(r, theta, z):
    return hom_f(z), theta


def stereo(x, y, z):
    return x / (1 - z), y / (1 - z)


def stereo_inv(X, Y):
    s = X * X + Y * Y
    return 2 * X / (s + 1), 2 * Y / (s + 1), (s - 1) / (s + 1)


def wrap(x):
    return complex(math.cos(2 * math.pi * x), math.sin(2 * math.pi * x))


WRAP_DELTA = Fraction(1, 8)


def sup_dist(f, g, n=2001, a=0.0, b=1.0):
    return max(abs(f(a + (b - a) * i / (n - 1)) - g(a + (b - a) * i / (n - 1))) for i in range(n))


SUP_EXAMPLE = dict(f="x", g="x^2", d=Fraction(1, 4), at=Fraction(1, 2))


# =============================================================================
# 五、曲面
# =============================================================================
def surface(handles=0, mobius=0):
    chi = 2 - 2 * handles - mobius
    if mobius == 0:
        names = {0: "球面", 1: "環面", 2: "雙環面"}
        return dict(name=names.get(handles, f"{handles} 個把手的球面"), chi=chi, orientable=True, normal=(handles, 0))
    m = 2 * handles + mobius
    names = {1: "射影平面", 2: "Klein 瓶"}
    return dict(name=names.get(m, f"{m} 個 Möbius 帶的球面"), chi=chi, orientable=False, normal=(0, m))


SURFACE_LIST = [surface(h, 0) for h in range(3)] + [surface(0, m) for m in range(1, 4)]


def mobius_cut(k, c):
    """k 個半扭的帶子 [0,1)×[−1,1]，(1, t) ~ (0, (−1)^k t)；沿 |t| = c 剪開（c = 0：沿中線）。
    回傳各片 (繞幾圈, 半扭幾次)。繞的圈數由截面區間在黏合下的軌道算；半扭數用標準結論：
    繞一圈的片保持 k 個半扭；繞兩圈的片（k 奇數時外側合成一片）有 2k + 2 個半扭；k 偶數時每片各 k 個半扭（兩片互相套住 k/2 次）。"""
    ivs = [(-1.0, 0.0), (0.0, 1.0)] if c == 0 else [(-1.0, -c), (-c, c), (c, 1.0)]
    flip = (lambda iv: (-iv[1], -iv[0])) if k % 2 else (lambda iv: iv)
    seen, out = set(), []
    for iv in ivs:
        if iv in seen:
            continue
        orbit, x = [], iv
        while x not in orbit:
            orbit.append(x)
            x = flip(x)
        seen.update(orbit)
        laps = len(orbit)
        out.append((laps, k if laps == 1 else 2 * k + 2))
    return sorted(out)


KLEIN = dict(mobius=2, chi=0)


# =============================================================================
# 六、拓撲不變量
# =============================================================================
def line_graph(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def grid_graph(n):
    idx = lambda i, j: i * n + j
    es = [(idx(i, j), idx(i, j + 1)) for i in range(n) for j in range(n - 1)]
    es += [(idx(i, j), idx(i + 1, j)) for i in range(n - 1) for j in range(n)]
    return n * n, es


def circle_graph(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def spike_graph(n, m):
    """圓（n 個點）在頂點 0 接一根 m 段的刺。"""
    nv, es = circle_graph(n)
    prev = 0
    for k in range(m):
        es.append((prev, nv + k))
        prev = nv + k
    return nv + m, es


def cut_components(graph, v):
    n, es = graph
    keep = [x for x in range(n) if x != v]
    ren = {x: i for i, x in enumerate(keep)}
    return graph_components(len(keep), [(ren[a], ren[b]) for a, b in es if v not in (a, b)])


def cut_points(graph):
    n, es = graph
    base = graph_components(n, es)
    return [v for v in range(n) if cut_components(graph, v) > base]


def winding(loop, n=4000):
    tot, prev = 0.0, None
    for i in range(n + 1):
        z = loop(i / n)
        a = math.atan2(z.imag, z.real)
        if prev is not None:
            d = a - prev
            d -= 2 * math.pi * round(d / (2 * math.pi))
            tot += d
        prev = a
    return round(tot / (2 * math.pi))


def _loop(k, r=2.0, wob=0.3):
    """環狀區域 1 < |z| < 3 裡的環路：k = 0 是不繞洞的小圈，k ≠ 0 繞洞 k 圈（加一點起伏）。"""
    if k == 0:
        return lambda t: complex(2.0 + 0.6 * math.cos(2 * math.pi * t), 0.6 * math.sin(2 * math.pi * t))
    return lambda t: (r + wob * math.sin(6 * math.pi * t)) * complex(math.cos(2 * math.pi * k * t), math.sin(2 * math.pi * k * t))


ANNULUS_LOOPS = {k: _loop(k) for k in (0, -1, 2)}


# =============================================================================
# 七、正多面體
# =============================================================================
def regular_solutions():
    names = {(3, 3): "正四面體", (4, 3): "立方體", (3, 4): "正八面體", (5, 3): "正十二面體", (3, 5): "正二十面體"}
    out = []
    for p in range(3, 20):
        for q in range(3, 20):
            s = Fraction(1, p) + Fraction(1, q) - Fraction(1, 2)
            if s > 0:
                e = 1 / s
                assert e.denominator == 1
                e = int(e)
                out.append((p, q, e, 2 * e // q, 2 * e // p, names[(p, q)]))
    return out


# =============================================================================
# 八、書的地圖
# =============================================================================
CHAPTER_MAP = [
    (1, "導論", 1, "all"), (2, "連續", 27, "point"), (3, "緊緻與連通", 43, "point"), (4, "黏合空間", 65, "geom"),
    (5, "基本群", 87, "alg"), (6, "三角剖分", 119, "geom"), (7, "曲面", 149, "geom"), (8, "單純同調", 173, "alg"),
    (9, "度數與 Lefschetz 數", 195, "alg"), (10, "紐結與覆疊空間", 213, "alg"),
]


# =============================================================================
# 九、Sage 對照與自我測試
# =============================================================================
SAGE_POLYS = ["tetra", "cube", "octa", "icosa", "dodeca", "house", "lprism", "cube_in_cube", "frame", "two_cubes"]


def sage_input():
    d = {n: {"verts": len(POLYS[n].verts), "faces": [list(f) for f in POLYS[n].faces]} for n in SAGE_POLYS}
    d["_dual"] = {n: {"n": POLYS[n].f, "edges": [list(e) for e in staudt(n)["gamma"]]} for n in ("cube", "frame", "tetra", "icosa")}
    SAGE_DIR.mkdir(exist_ok=True)
    (SAGE_DIR / "basic_topo_input.json").write_text(json.dumps(d), encoding="utf-8")


def check():
    # 一、多面體
    want = {"tetra": (4, 6, 4, 2), "cube": (8, 12, 6, 2), "octa": (6, 12, 8, 2), "icosa": (12, 30, 20, 2), "dodeca": (20, 30, 12, 2),
            "house": (9, 16, 9, 2), "lprism": (12, 18, 8, 2), "cube_in_cube": (16, 24, 12, 4), "frame": (16, 32, 16, 0),
            "two_cubes": (15, 24, 12, 3)}
    for n, w in want.items():
        assert vef(n) == w, (n, vef(n))
    assert all(POLYS[n].is_polyhedron() for n in want if n != "two_cubes") and not POLYS["two_cubes"].is_polyhedron()
    assert POLYS["cube_in_cube"].components() == 2 and POLYS["frame"].components() == 1
    # 二、von Staudt
    s = staudt("cube")
    assert (s["vT"], s["eT"], s["vG"], s["eG"], s["total"], s["gamma_is_tree"]) == (8, 7, 6, 5, 2, True)
    s = staudt("frame")
    assert (s["vT"], s["eT"], s["vG"], s["eG"], s["total"], s["gamma_is_tree"]) == (16, 15, 16, 17, 0, False)
    assert cycle_rank(16, s["gamma"]) == 2 and find_cycle(16, s["gamma"]) is not None
    assert find_cycle(6, staudt("cube")["gamma"]) is None
    for n in ("tetra", "octa", "icosa", "dodeca", "house", "lprism"):
        assert staudt(n)["gamma_is_tree"] and staudt(n)["total"] == 2
    assert len(CUBE_SCHLEGEL["pos"]) == 8 and len(CUBE_SCHLEGEL["face_pt"]) == 6
    # 三、Legendre：兩種面積算法一致，總和 4π
    for n in ("tetra", "cube", "octa", "icosa", "dodeca"):
        p = POLYS[n]
        for k in range(p.f):
            assert abs(sph_area_girard(p, k) - sph_area_solid(p, k)) < 1e-9
        a, b = legendre(n)
        assert abs(a - 4 * math.pi) < 1e-9 and abs(b - 4 * math.pi) < 1e-9
    assert all(abs(x - 2 * math.pi / 3) < 1e-12 for x in face_angles(POLYS["cube"], 0))
    assert abs(sph_area_girard(POLYS["cube"], 0) - 2 * math.pi / 3) < 1e-12
    # 四、拓撲等價
    for x, y in HOM_TABLE:
        assert 1 < y < 3 and abs(hom_f_inv(y) - x) < 1e-12
    assert [round(y, 4) for _, y in HOM_TABLE] == [1.25, 1.5, 2.0, 2.5, 2.75]
    for x, y, z in [(0.6, 0.0, 0.8), (0.0, -0.6, -0.8), (0.48, 0.64, 0.6)]:
        X, Y = stereo(x, y, z)
        assert max(abs(a - b) for a, b in zip(stereo_inv(X, Y), (x, y, z))) < 1e-12
    d = float(WRAP_DELTA)
    assert abs(wrap(d) - wrap(1 - d)) > 0.1 and abs(wrap(1 - 1e-9) - 1) < 1e-6        # 1 的兩側都靠近 1，但 [0,1) 裡相距很遠
    assert abs(sup_dist(lambda x: x, lambda x: x * x) - 0.25) < 1e-9
    # 五、曲面
    assert [(s["name"], s["chi"], s["orientable"]) for s in SURFACE_LIST] == [
        ("球面", 2, True), ("環面", 0, True), ("雙環面", -2, True), ("射影平面", 1, False), ("Klein 瓶", 0, False),
        ("3 個 Möbius 帶的球面", -1, False)]
    t = surface(1, 1)                                             # 書 p. 18：一個把手＋一個 Möbius 帶 = 三個 Möbius 帶
    assert t["normal"] == (0, 3) and t["chi"] == -1 == surface(0, 3)["chi"]
    assert mobius_cut(1, 0) == [(2, 4)]                           # 問題 14：一片，繞兩圈，兩整扭
    assert mobius_cut(1, 1 / 3) == [(1, 1), (2, 4)]               # 問題 15：一條窄 Möbius 帶＋一條長帶（套在一起）
    assert mobius_cut(2, 0) == [(1, 2), (1, 2)]                   # 問題 16：兩條各一整扭的帶子（套在一起）
    assert mobius_cut(0, 0) == [(1, 0), (1, 0)]                   # 普通圓柱帶剪開：兩條
    # 六、不變量
    assert cut_components(line_graph(9), 4) == 2 and cut_components(grid_graph(5), 12) == 1
    assert cut_points(circle_graph(12)) == [] and 0 in cut_points(spike_graph(12, 4))
    assert {k: winding(f) for k, f in ANNULUS_LOOPS.items()} == {0: 0, -1: -1, 2: 2}
    for k, f in ANNULUS_LOOPS.items():
        assert all(1 < abs(f(i / 400)) < 3 for i in range(401))
    # 七、正多面體
    rs = regular_solutions()
    assert [(p, q, e, v, f) for p, q, e, v, f, _ in rs] == [(3, 3, 6, 4, 4), (3, 4, 12, 6, 8), (3, 5, 30, 12, 20),
                                                              (4, 3, 12, 8, 6), (5, 3, 30, 20, 12)]
    byname = {"正四面體": "tetra", "立方體": "cube", "正八面體": "octa", "正十二面體": "dodeca", "正二十面體": "icosa"}
    for p, q, e, v, f, nm in rs:
        assert vef(byname[nm])[:3] == (v, e, f)
    # 八、書的地圖
    assert [c[0] for c in CHAPTER_MAP] == list(range(1, 11))
    # 九、Sage
    sj = SAGE_DIR / "basic_topo_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        for n in SAGE_POLYS:
            assert S["chi"][n] == POLYS[n].euler(), n
        for n in ("tetra", "cube", "octa", "icosa", "dodeca"):
            assert S["fvec"][n] == list(vef(n)[:3]), n
        assert S["homology"]["frame"] == {"0": "0", "1": "Z x Z", "2": "Z"}
        assert S["homology"]["cube"] == {"0": "0", "1": "0", "2": "Z"}
        assert S["homology"]["cube_in_cube"]["0"] == "Z"
        assert S["dual_is_tree"] == {"cube": True, "frame": False, "tetra": True, "icosa": True}
        assert S["surf_chi"] == {"S2": 2, "T": 0, "T2": -2, "RP2": 1, "K": 0, "N3": -1}
        assert S["T_sharp_RP2_eq_N3"] is True
        assert [tuple(x) for x in S["regular"]] == [(p, q, e, v, f) for p, q, e, v, f, _ in rs]
        assert all(abs(S["legendre"][n] - 4 * math.pi) < 1e-12 for n in ("tetra", "cube", "octa", "icosa", "dodeca"))
    return sj.exists()


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_intro_input.json")
    sage = check()
    print("bt_intro：多面體、von Staudt、Legendre、同胚、曲面、不變量、正多面體全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_intro_sage.json）"))
