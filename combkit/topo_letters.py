"""
topo_letters.py —— 拓撲字體（topofont）：52 個字母的細骨架，以及粗字母到骨架的形變收縮（numpy＋scipy＋contourpy，不 import manim）。

粗字母 = 到細字母距離 ≤ w 的點。字母畫成平面圖：筆畫只在端點相接，所以每個字母都是一張嵌入平面的圖。
at_cells.retract 用最近點投影，在凹角的角平分線上不連續。這裡改用真正連續的版本：
沿粗字母的每條邊界走一圈，最近點跳動的地方（凹角）換成沿骨架走過交點的路徑，邊界 → 骨架因此是連續的；
每條纖維是從邊界點到它的目標點的直線段，粗字母就是這個映射的 mapping cylinder。

    STROKES[ch]            52 個字母的筆畫；A B C D O P Q R X 和 at_cells.LETTER_STROKES 是同一條曲線，只是取樣加密
    LETTERS                "A…Za…z"
    HOMOTOPY[ch]           同倫型的名字：pt（可縮）、S1（圓）、S1vS1（8 字）、2pt（兩個可縮分支，i 與 j）
    graph_betti(ch)        由圖算 (b0, b1)
    tube_betti(ch, w)      由粗字母的點陣獨立算 (b0, b1)
    degrees(ch)            骨架的頂點度數（度數 2 的點不算），由小到大；可分辨同胚類
    fibres(ch, w, ds, reach)   [(B, T)]：每條邊界一組，B 是邊界點、T 是骨架上的目標點，兩者依序對應
    best_fibres(ch, w, ds)     試幾個窗長，取纖維不交叉、跳動最小的一組；作品都用這個
    at_time(B, T, t)       f_t(B) = (1−t)B + tT
    check_fibres(ch, w)    量測值：目標跳動、纖維交叉數、離開粗字母的量
    extent(ch, w)          粗字母的外框 (x0, x1, y0, y1)
    word_layout(word, ...) 一個字的排版：[(ch, dx, dy)]，dx、dy 加在字母的局部座標上
    letters_dict(w)        寫成 JSON 用的 dict

局部座標：大寫的基線 y = −1、頂端 y = 1；小寫的 x-height 是 y = 0.25，下伸部到 y = −1.7。
"""
from __future__ import annotations

import heapq
import math

import numpy as np

from combkit import at_cells as AC

W = AC.LETTER_W
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
GRID = 0.005
_ONE = "ADOPQRabdegopq"
HOMOTOPY = {ch: "S1vS1" if ch == "B" else "2pt" if ch in "ij" else "S1" if ch in _ONE else "pt" for ch in LETTERS}
BETTI = {"pt": (1, 0), "S1": (1, 1), "S1vS1": (1, 2), "2pt": (2, 0)}


def _S(*pts) -> np.ndarray:
    return np.array(pts, float)


def _lerp(a, b, t) -> tuple:
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)


def _earc(c, rx, ry, a0, a1) -> np.ndarray:
    a = np.radians(np.linspace(a0, a1, max(9, int(abs(a1 - a0)) + 1)))
    return np.c_[c[0] + rx * np.cos(a), c[1] + ry * np.sin(a)]


def _ell(c, rx, ry, a0) -> np.ndarray:
    return _earc(c, rx, ry, a0, a0 + 360)


def _flip(strokes) -> list:
    return [s * [-1, 1] for s in strokes]


def _turn(strokes, cy) -> list:
    return [(s - [0, cy]) * [-1, -1] + [0, cy] for s in strokes]


def _scale(strokes, sx, sy, dy=0.0) -> list:
    return [s * [sx, sy] + [0, dy] for s in strokes]


def _upper() -> dict:
    L = {k: [np.asarray(s, float) for s in AC.LETTER_STROKES[k]] for k in "AX"}
    T, M, Bt, J = (-0.62, 1.0), (-0.62, 0.05), (-0.62, -1.0), (0.1, 0.05)          # 以下七個和 at_cells 是同一條曲線，只是取樣加密
    L["B"] = [_S(T, M), _S(M, Bt), _S(M, J), np.vstack([_S(T), _earc((0.1, 0.525), 0.475, 0.475, 90, -90)]),
              np.vstack([_earc((0.1, -0.475), 0.525, 0.525, 90, -90), _S(Bt)])]
    L["C"] = [_earc((0.12, 0.0), 0.9, 0.9, 52, 308)]
    T, Bt = (-0.6, 1.0), (-0.6, -1.0)
    L["D"] = [_S(T, Bt), np.vstack([_S(T), _earc((-0.05, 0.0), 1.0, 1.0, 90, -90), _S(Bt)])]
    L["O"] = [_ell((0, 0), 0.75, 1.0, 90)]
    T, M, Bt, J = (-0.6, 1.0), (-0.6, 0.0), (-0.6, -1.0), (0.05, 0.0)
    L["P"] = [_S(T, M), _S(M, Bt), np.vstack([_S(T), _earc((0.05, 0.5), 0.5, 0.5, 90, -90), _S(M)])]
    q = _ell((0, 0), 0.75, 1.0, -50)
    L["Q"] = [q, _S(q[0], q[0] + [0.35, -0.4])]
    L["R"] = [_S(T, M), _S(M, Bt), np.vstack([_S(T), _earc((0.05, 0.5), 0.5, 0.5, 90, -90)]), _S(J, M), _S(J, (0.62, -1.0))]
    L["E"] =[_S((0.55, 1), (-0.55, 1), (-0.55, 0)), _S((-0.55, 0), (-0.55, -1), (0.55, -1)), _S((-0.55, 0), (0.4, 0))]
    L["F"] = [_S((0.55, 1), (-0.55, 1), (-0.55, 0)), _S((-0.55, 0), (-0.55, -1)), _S((-0.55, 0), (0.4, 0))]
    L["G"] = [_earc((0.0, 0.0), 0.9, 1.0, 52, 360), _S((0.15, 0), (0.9, 0))]
    L["H"] = [_S((-0.6, 1), (-0.6, 0)), _S((-0.6, 0), (-0.6, -1)), _S((-0.6, 0), (0.6, 0)), _S((0.6, 1), (0.6, 0)), _S((0.6, 0), (0.6, -1))]
    L["I"] = [_S((0, 1), (0, -1))]
    L["J"] = [np.vstack([_S((0.4, 1)), _earc((-0.15, -0.45), 0.55, 0.55, 0, -180)])]
    k0 = (-0.55, -0.1)
    j = _lerp((0.55, 1), k0, 0.62)
    L["K"] = [_S((-0.55, 1), k0), _S(k0, (-0.55, -1)), _S((0.55, 1), j), _S(j, k0), _S(j, (0.6, -1))]
    L["L"] = [_S((-0.5, 1), (-0.5, -1), (0.55, -1))]
    L["M"] = [_S((-0.8, -1), (-0.8, 1), (0, -0.25), (0.8, 1), (0.8, -1))]
    L["N"] = [_S((-0.62, -1), (-0.62, 1), (0.62, -1), (0.62, 1))]
    L["S"] = [np.vstack([_earc((0, 0.5), 0.62, 0.5, 25, 270), _earc((0, -0.5), 0.62, 0.5, 90, -155)[1:]])]
    L["T"] = [_S((-0.7, 1), (0, 1)), _S((0, 1), (0.7, 1)), _S((0, 1), (0, -1))]
    L["U"] = [np.vstack([_S((-0.6, 1)), _earc((0, -0.4), 0.6, 0.6, 180, 360), _S((0.6, 1))])]
    L["V"] = [_S((-0.72, 1), (0, -1), (0.72, 1))]
    L["W"] = [_S((-1.05, 1), (-0.52, -1), (0, 0.5), (0.52, -1), (1.05, 1))]
    L["Y"] = [_S((-0.7, 1), (0, 0)), _S((0.7, 1), (0, 0)), _S((0, 0), (0, -1))]
    L["Z"] = [_S((-0.62, 1), (0.62, 1), (-0.62, -1), (0.62, -1))]
    return L


def _lower() -> dict:
    L = {}
    top, mid, base, desc = 0.25, -0.375, -1.0, -1.7
    n1, n2 = (-0.5, 0.1), (-0.5, -0.85)                            # 碗形水平接直幹，和大寫 D、P 同一個做法；斜接或相切時交點太尖，纖維擠不進去
    bowl = np.vstack([_S(n1), _earc((0.05, mid + 0.0), 0.55, 0.475, 90, -90), _S(n2)])
    L["b"] =[bowl, _S((-0.5, 1), n1), _S(n1, n2), _S(n2, (-0.5, base))]
    L["d"] = _flip(L["b"])
    L["p"] = [bowl, _S((-0.5, top), n1), _S(n1, n2), _S(n2, (-0.5, desc + 0.1))]
    L["q"] = _flip(L["p"])
    L["a"] = _flip([bowl, _S((-0.5, top), n1), _S(n1, n2), _S(n2, (-0.5, base))])
    L["c"] = [_earc((0.05, mid), 0.6, 0.625, 48, 312)]
    L["e"] = [_S((-0.55, mid), (0.55, mid)), _earc((0, mid), 0.55, 0.625, 0, 180), _earc((0, mid), 0.55, 0.625, 180, 298)]
    L["f"] = [np.vstack([_earc((0.2, 0.6), 0.4, 0.4, 30, 180), _S((-0.2, top))]), _S((-0.2, top), (-0.2, base)),
              _S((-0.6, top), (-0.2, top)), _S((-0.2, top), (0.3, top))]
    hook = np.vstack([_S(n2) * [-1, 1], _earc((0.0, -1.2), 0.5, 0.5, 0, -150)])
    L["g"] = _flip([bowl, _S((-0.5, top), n1), _S(n1, n2)]) + [hook]
    j = (-0.5, 0.1)
    arch = np.vstack([_S(j), _earc((0.05, -0.35), 0.45, 0.45, 90, 0), _S((0.5, base))])
    L["h"]= [_S((-0.5, 1), j), _S(j, (-0.5, base)), arch]
    L["n"] = [_S((-0.5, top), j), _S(j, (-0.5, base)), arch]
    L["u"] = _turn(L["n"], mid)
    dot = _S((0.0, 0.74), (0.0, 0.8))
    L["i"] = [_S((0, top), (0, base)), dot]
    L["j"] = [np.vstack([_S((0.2, top)), _earc((-0.25, -1.2), 0.45, 0.45, 0, -155)]), dot + [0.2, 0]]
    k0 = (-0.5, -0.45)
    j = _lerp((0.5, top), k0, 0.55)
    L["k"] = [_S((-0.5, 1), k0), _S(k0, (-0.5, base)), _S((0.5, top), j), _S(j, k0), _S(j, (0.55, base))]
    L["l"] = [_S((0, 1), (0, base))]
    j0, j1 = (-0.84, 0.1), (0.0, 0.1)
    L["m"] = [_S((-0.84, top), j0), _S(j0, (-0.84, base)), _S(j0, j1), _S(j1, (0, base)),
              np.vstack([_S(j1), _earc((0.44, -0.3), 0.4, 0.4, 90, 0), _S((0.84, base))])]
    L["o"] = [_ell((0, mid), 0.6, 0.625, 90)]
    jr = (-0.45, 0.1)
    arm = np.vstack([_S(jr), _earc((0.0, -0.2), 0.5, 0.3, 90, 15)])
    L["r"] = [_S((-0.45, top), jr), _S(jr, (-0.45, base)), arm]
    L["s"] = _scale(_upper()["S"], 0.72, 0.625, mid)            # 再寬的話內側曲率半徑 < w，邊界上會出現尖點
    L["t"] = [_S((-0.1, 0.8), (-0.1, top)), np.vstack([_S((-0.1, top)), _earc((0.25, -0.65), 0.35, 0.35, 180, 300)]),
              _S((-0.5, top), (-0.1, top)), _S((-0.1, top), (0.42, top))]
    L["v"] = [_S((-0.6, top), (0, base), (0.6, top))]
    L["w"] = [_S((-0.92, top), (-0.46, base), (0, 0.0), (0.46, base), (0.92, top))]
    L["x"] = [_S(e, (0, mid)) for e in ((-0.55, top), (0.55, top), (-0.55, base), (0.55, base))]
    j = _lerp((0.6, top), (-0.3, desc), 0.5)
    L["y"] = [_S((0.6, top), j), _S(j, (-0.3, desc)), _S((-0.6, top), j)]
    L["z"] = [_S((-0.55, top), (0.55, top), (-0.55, base), (0.55, base))]
    return L


STROKES = {**_upper(), **_lower()}


# ---------- 圖 ----------

def _key(p) -> tuple:
    return (round(float(p[0]), 6), round(float(p[1]), 6))


def _edges(ch) -> list:
    return [(_key(s[0]), _key(s[-1])) for s in STROKES[ch]]


def _components(edges, verts) -> int:
    par = {v: v for v in verts}

    def find(v):
        while par[v] != v:
            par[v] = par[par[v]]
            v = par[v]
        return v

    for a, b in edges:
        par[find(a)] = find(b)
    return len({find(v) for v in verts})


def graph_betti(ch) -> tuple:
    E = _edges(ch)
    V = {v for e in E for v in e}
    b0 = _components(E, V)
    return b0, len(E) - len(V) + b0


def degrees(ch) -> tuple:
    d = {}
    for a, b in _edges(ch):
        d[a] = d.get(a, 0) + 1
        d[b] = d.get(b, 0) + 1
    return tuple(sorted(x for x in d.values() if x != 2))


def crossings(ch) -> int:
    """不同筆畫在端點以外相交的次數；要是 0，字母才是嵌入平面的圖。"""
    segs = [(i, p, q) for i, s in enumerate(STROKES[ch]) for p, q in zip(s[:-1], s[1:])]
    out = 0
    for x in range(len(segs)):
        for y in range(x + 1, len(segs)):
            i, a, b = segs[x]
            j, c, d = segs[y]
            if i == j:
                continue
            o = [np.cross(b - a, c - a), np.cross(b - a, d - a), np.cross(d - c, a - c), np.cross(d - c, b - c)]
            out += o[0] * o[1] < -1e-12 and o[2] * o[3] < -1e-12
    return out


# ---------- 骨架與粗字母 ----------

def _dense(strokes, ds) -> tuple:
    """骨架取樣成 (點, 鄰接表)：相鄰樣本點相連，筆畫端點相同就是同一個點。"""
    pts, index, adj = [], {}, []

    def node(p, shared):
        k = _key(p)
        if shared and k in index:
            return index[k]
        pts.append((float(p[0]), float(p[1])))
        adj.append([])
        if shared:
            index[k] = len(pts) - 1
        return len(pts) - 1

    for s in strokes:
        prev = None
        c = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(s, axis=0), axis=1))]
        n = max(2, int(math.ceil(c[-1] / ds)) + 1)
        u = np.linspace(0, c[-1], n)
        Q = np.c_[np.interp(u, c, s[:, 0]), np.interp(u, c, s[:, 1])]
        Q[0], Q[-1] = s[0], s[-1]
        for i, q in enumerate(Q):
            cur = node(q, i in (0, n - 1))
            if prev is not None and prev != cur:
                L = math.dist(pts[prev], pts[cur])
                adj[prev].append((cur, L))
                adj[cur].append((prev, L))
            prev = cur
    return np.array(pts), adj


def _field(ch, w, h=GRID) -> tuple:
    from scipy.spatial import cKDTree
    P, _ = _dense(STROKES[ch], 0.0015)
    x = np.arange(P[:, 0].min() - w - 4 * h, P[:, 0].max() + w + 4 * h, h)
    y = np.arange(P[:, 1].min() - w - 4 * h, P[:, 1].max() + w + 4 * h, h)
    X, Y = np.meshgrid(x, y)
    d, _ = cKDTree(P).query(np.c_[X.ravel(), Y.ravel()], workers=-1)
    return x, y, d.reshape(X.shape)


def tube_betti(ch, w=W) -> tuple:
    """只看點陣：粗字母的連通分支數、補集的連通分支數減 1。"""
    from scipy.ndimage import label
    _, _, D = _field(ch, w, 0.008)
    b0 = label(D <= w, np.ones((3, 3)))[1]
    return b0, label(D > w)[1] - 1


def tube_rings(ch, w=W) -> list:
    """粗字母的邊界（封閉折線）；外框逆時針或順時針不拘，後面只用順序。"""
    import contourpy
    x, y, D = _field(ch, w)
    rings = contourpy.contour_generator(x, y, D).lines(w)
    return [np.asarray(r) for r in rings if len(r) > 8 and np.allclose(r[0], r[-1])]


def _resample(ring, ds) -> np.ndarray:
    c = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(ring, axis=0), axis=1))]
    n = max(16, int(c[-1] / ds))
    u = np.linspace(0, c[-1], n, endpoint=False)
    return np.c_[np.interp(u, c, ring[:, 0]), np.interp(u, c, ring[:, 1])]


def _path(adj, P, a, b) -> list:
    dist, prev, H = {a: 0.0}, {}, [(0.0, a)]
    while H:
        d, v = heapq.heappop(H)
        if v == b:
            break
        if d > dist[v]:
            continue
        for u, L in adj[v]:
            if d + L < dist.get(u, math.inf):
                dist[u], prev[u] = d + L, v
                heapq.heappush(H, (d + L, u))
    out = [b]
    while out[-1] != a:
        out.append(prev[out[-1]])
    return out[::-1]


def _along(P, nodes, m, to_end) -> np.ndarray:
    """沿節點序列等弧長取 m 個點：to_end 時含終點不含起點，否則含起點不含終點。"""
    Q = P[nodes]
    c = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]
    u = np.linspace(0, c[-1], m + 1)
    u = u[1:] if to_end else u[:-1]
    return np.c_[np.interp(u, c, Q[:, 0]), np.interp(u, c, Q[:, 1])]


def fibres(ch, w=W, ds=0.012, reach=0.9) -> list:
    """每條邊界回傳 (B, T)。最近點跳動的地方，往兩邊留一段窗，窗內的目標改沿骨架走過交點。"""
    from scipy.spatial import cKDTree
    P, adj = _dense(STROKES[ch], 0.002)
    tree = cKDTree(P)
    out = []
    for ring in tube_rings(ch, w):
        B = _resample(ring, ds)
        n = len(B)
        _, q = tree.query(B)
        step = np.linalg.norm(P[q] - P[np.roll(q, -1)], axis=1)
        J = [int(i) for i in np.flatnonzero(step > 0.03)]
        T = P[q].copy()
        for k, i in enumerate(J):
            L = float(np.linalg.norm(np.diff(P[_path(adj, P, int(q[i]), int(q[(i + 1) % n]))], axis=0), axis=1).sum())
            m = int(math.ceil((reach * L + 0.06) / ds))
            before, after = (i - J[k - 1]) % n or n, (J[(k + 1) % len(J)] - i) % n or n
            ml, mr = min(m, (before - 1) // 2), min(m, (after - 1) // 2)      # 窗不超過到下一個跳動點的一半，彼此不重疊
            a, b = (i - ml) % n, (i + 1 + mr) % n
            short = _path(adj, P, int(q[i]), int(q[(i + 1) % n]))
            c = (B[i] + B[(i + 1) % n]) / 2                                   # 凹角本身
            v = short[int(np.linalg.norm(P[short] - c, axis=1).argmax())]     # 兩個最近點之間，離凹角最遠的點就是交點
            T[(a + 1 + np.arange(ml)) % n] = _along(P, _path(adj, P, int(q[a]), v), ml, True)
            T[(i + 1 + np.arange(mr)) % n] = _along(P, _path(adj, P, v, int(q[b])), mr, False)
        out.append((B, T))
    return out


def best_fibres(ch, w=W, ds=0.012) -> list:
    """試幾個窗長，回傳纖維兩兩不交叉、跳動最小的那組。"""
    best = None
    for reach in (0.9, 0.6, 1.3, 0.4, 1.8):
        F = fibres(ch, w, ds, reach)
        m = check_fibres(ch, w, F)
        score = (m["crossings"], m["jump"])
        if best is None or score < best[0]:
            best = score, F
        if score[0] == 0 and score[1] < 0.05:
            break
    return best[1]


def at_time(B, T, t) -> np.ndarray:
    return (1 - t) * B + t * T


def check_fibres(ch, w=W, F=None) -> dict:
    """量測：T 相鄰兩點的最大距離、纖維兩兩交叉的數目、纖維離開粗字母的最大量、T 離骨架的最大距離。"""
    from scipy.spatial import cKDTree
    F = fibres(ch, w) if F is None else F
    Pd, _ = _dense(STROKES[ch], 0.002)
    tree = cKDTree(Pd)
    jump = max(float(np.linalg.norm(T - np.roll(T, -1, axis=0), axis=1).max()) for _, T in F)
    A = np.vstack([B for B, _ in F])
    C = np.vstack([T for _, T in F])
    s = np.linspace(0, 1, 9)[:, None, None]
    M = (1 - s) * A[None] + s * C[None]
    out = float(tree.query(M.reshape(-1, 2))[0].max()) - w
    off = float(tree.query(C)[0].max())
    D = C - A

    def cross(u, v):
        return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]

    bad = 0
    for i in range(0, len(A), 256):
        a, d = A[i:i + 256, None], D[i:i + 256, None]
        r = A[None] - a
        k = cross(d, D[None])
        with np.errstate(divide="ignore", invalid="ignore"):
            u, v = cross(r, D[None]) / k, cross(r, d) / k
        hit = (np.abs(k) > 1e-12) & (u > 1e-3) & (u < 1 - 1e-3) & (v > 1e-3) & (v < 1 - 1e-3)
        bad += int(hit.sum())
    return dict(jump=jump, crossings=bad // 2, outside=out, off=off, rings=len(F), points=len(A))


# ---------- 排版與存檔 ----------

def extent(ch, w=W) -> tuple:
    Q = np.vstack(STROKES[ch])
    return Q[:, 0].min() - w, Q[:, 0].max() + w, Q[:, 1].min() - w, Q[:, 1].max() + w


def word_layout(word, gap=0.34, space=1.0) -> tuple:
    """回傳 ([(ch, dx)], 總寬)：把字母局部座標加上 dx 就排成一行，左端在 0。"""
    x, out = 0.0, []
    for ch in word:
        if ch == " ":
            x += space
            continue
        x0, x1, _, _ = extent(ch)
        out.append((ch, x - x0))
        x += x1 - x0 + gap
    return out, x - gap


def letters_dict(w=W) -> dict:
    return {"w": w, "note": "strokes in local units; capitals span y = -1..1, x-height y = 0.25",
            "letters": {ch: {"strokes": [np.round(s, 6).tolist() for s in STROKES[ch]], "homotopy": HOMOTOPY[ch],
                             "betti": list(graph_betti(ch)), "degrees": list(degrees(ch))} for ch in LETTERS}}


def check() -> bool:
    assert list(LETTERS) == sorted(STROKES, key=LETTERS.index) and len(STROKES) == 52
    from scipy.spatial import cKDTree
    for c, old in AC.LETTER_STROKES.items():                     # at_cells 的折線頂點都在加密後的曲線上
        d = cKDTree(_dense(STROKES[c], 0.001)[0]).query(np.vstack(old))[0]
        assert d.max() < 0.002, (c, d.max())
    for ch in LETTERS:
        assert graph_betti(ch) == BETTI[HOMOTOPY[ch]], (ch, graph_betti(ch))
        assert crossings(ch) == 0, ch
        assert tube_betti(ch) == BETTI[HOMOTOPY[ch]], (ch, tube_betti(ch))
    assert degrees("O") == () and degrees("T") == (1, 1, 1, 3) and degrees("X") == (1, 1, 1, 1, 4)
    for ch in LETTERS:
        m = check_fibres(ch, F=best_fibres(ch))
        assert m["crossings"] == 0 and m["outside"] < 0.003 and m["off"] < 0.002 and m["jump"] < 0.08, (ch, m)
    return True


if __name__ == "__main__":
    assert check()
    print("topo_letters OK")
