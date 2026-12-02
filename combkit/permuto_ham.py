r"""
permuto_ham.py —— 排列多面體 P_n（S_n 對相鄰換位 s_1 … s_{n−1} 的 Cayley 圖）的 Hamilton 圈：全部列舉，按圖的自同構分類
（1.229.0，整理自 math_proj/math_qa/p4_hamilton.py；numpy＋networkx）

P_4（截角八面體）：24 個頂點、36 條邊、|Aut| = 48（= S_4 左乘 × 反轉 w ↦ w w0）。
Hamilton 圈（無向）共 44 個，分成 4 類，大小 24、12、4、4（穩定子 2、4、12、12）；SJT（plain changes）在
s_1、s_2、s_3 各用 9、6、9 次、大小 4 的那一類；大小 12 和另一個大小 4 的類是 doubly adjacent（相鄰兩步的
s_i、s_j 滿足 |i − j| = 1）。P_3 是六邊形：1 個圈、|Aut| = 12。

    permutohedron(n)          → (perms, G)：perms[v] 是 1..n 的排列，G 是 networkx 圖，邊屬性 gen = i（s_i）
    ham_cycles(G)             DFS 列舉，從頂點 0 出發、只留一個方向 → 頂點序列的串列
    edgeset(c)、word(G, c)    圈的邊集合；每一步用的生成元 s_i
    automorphisms(G)          全部自同構（GraphMatcher）
    classify(n)               → dict：perms, G, cycles, autos, orbits（每類的圈編號）, cls（每個圈的類別）, sjt_class
    canon_word(w)             生成元字在旋轉與反轉下字典序最小的代表
    doubly_adjacent(w)        字是否 doubly adjacent
    tutte_layout(perms, G)    平面畫法：外圈是 n 在最後一位的那個六邊形（n = 4），其餘頂點取鄰居平均（Tutte）
    draw(ax, perms, G, pos, c, title, labels)   matplotlib 畫一個圈
    check()                   python -m combkit.permuto_ham（約 1 秒）
"""
import itertools
from collections import Counter

import numpy as np

from .sjt import sjt


def _swap(p, i):
    q = list(p); q[i], q[i + 1] = q[i + 1], q[i]
    return tuple(q)


def permutohedron(n):
    import networkx as nx
    perms = list(itertools.permutations(range(1, n + 1)))
    idx = {p: i for i, p in enumerate(perms)}
    G = nx.Graph()
    for p in perms:
        for i in range(n - 1):
            G.add_edge(idx[p], idx[_swap(p, i)], gen=i + 1)
    return perms, G


def ham_cycles(G):
    N = G.number_of_nodes()
    adj = {v: sorted(G[v]) for v in G}
    out, path, used = [], [0], [False] * N
    used[0] = True

    def dfs(v):
        if len(path) == N:
            if 0 in adj[v] and path[1] < path[-1]:          # 兩個方向只留一個
                out.append(path.copy())
            return
        for w in adj[v]:
            if not used[w]:
                used[w] = True; path.append(w)
                dfs(w)
                path.pop(); used[w] = False
    dfs(0)
    return out


def edgeset(c):
    N = len(c)
    return frozenset(frozenset((c[k], c[(k + 1) % N])) for k in range(N))


def word(G, c):
    N = len(c)
    return [G[c[k]][c[(k + 1) % N]]["gen"] for k in range(N)]


def automorphisms(G):
    from networkx.algorithms.isomorphism import GraphMatcher
    return list(GraphMatcher(G, G).isomorphisms_iter())


def canon_word(w):
    w = list(w); N = len(w)
    return min(tuple(u[r:] + u[:r]) for u in (w, w[::-1]) for r in range(N))


def doubly_adjacent(w):
    N = len(w)
    return all(abs(w[k] - w[(k + 1) % N]) == 1 for k in range(N))


def classify(n=4):
    perms, G = permutohedron(n)
    cycles = ham_cycles(G)
    autos = automorphisms(G)
    es = [edgeset(c) for c in cycles]
    pos_of = {e: k for k, e in enumerate(es)}
    cls, orbits = [-1] * len(cycles), []
    for k, e in enumerate(es):
        if cls[k] >= 0:
            continue
        orb = {pos_of[frozenset(frozenset(a[u] for u in ed) for ed in e)] for a in autos}
        for j in orb:
            cls[j] = len(orbits)
        orbits.append(sorted(orb))
    idx = {p: i for i, p in enumerate(perms)}
    sjt_e = edgeset([idx[p] for p in sjt(n)])
    return dict(perms=perms, G=G, cycles=cycles, autos=autos, orbits=orbits, cls=cls,
                sjt_class=cls[pos_of[sjt_e]] if sjt_e in pos_of else None)


def tutte_layout(perms, G):
    n = len(perms[0]); N = len(perms)
    idx = {p: i for i, p in enumerate(perms)}
    face, cur, g = [0], 0, 0                     # 外圈：交替用 s_1、s_2（n 留在最後一位）
    while True:
        nxt = idx[_swap(perms[cur], g)]; g = 1 - g
        if nxt == 0:
            break
        face.append(nxt); cur = nxt
    m = len(face)
    pos = {v: np.array([np.cos(2 * np.pi * k / m), np.sin(2 * np.pi * k / m)]) for k, v in enumerate(face)}
    inner = [v for v in range(N) if v not in pos]
    ii = {v: k for k, v in enumerate(inner)}
    L = np.zeros((len(inner), len(inner))); b = np.zeros((len(inner), 2))
    for v in inner:
        L[ii[v], ii[v]] = G.degree(v)
        for w in G[v]:
            if w in ii:
                L[ii[v], ii[w]] -= 1
            else:
                b[ii[v]] += pos[w]
    if inner:
        sol = np.linalg.solve(L, b)
        for v in inner:
            pos[v] = sol[ii[v]]
    return pos


def draw(ax, perms, G, pos, c, title="", labels=False, color="crimson"):
    N = len(c)
    for u, v in G.edges():
        ax.plot(*zip(pos[u], pos[v]), c="0.85", lw=1, zorder=1)
    for k in range(N):
        u, v = c[k], c[(k + 1) % N]
        ax.plot(*zip(pos[u], pos[v]), c=color, lw=2.2, zorder=2)
    xy = np.array([pos[v] for v in range(len(perms))])
    ax.scatter(xy[:, 0], xy[:, 1], s=60 if labels else 14, c="k", zorder=3)
    if labels:
        for v in range(len(perms)):
            ax.text(pos[v][0] + 0.04, pos[v][1] + 0.04, "".join(map(str, perms[v])), fontsize=7)
    ax.set_title(title, fontsize=8); ax.set_aspect("equal"); ax.axis("off")


def check():
    # [1] P_3 是六邊形
    r3 = classify(3)
    print(f"[1] P_3：{len(r3['perms'])} 頂點、{r3['G'].number_of_edges()} 邊、|Aut| = {len(r3['autos'])}、"
          f"Hamilton 圈 {len(r3['cycles'])} 個")
    assert len(r3["cycles"]) == 1 and len(r3["autos"]) == 12
    # [2] P_4
    r = classify(4)
    G, cyc, orbits = r["G"], r["cycles"], r["orbits"]
    sizes = sorted((len(o) for o in orbits), reverse=True)
    print(f"[2] P_4：{G.number_of_nodes()} 頂點、{G.number_of_edges()} 邊、|Aut| = {len(r['autos'])}、"
          f"Hamilton 圈 {len(cyc)} 個、{len(orbits)} 類，大小 {sizes}")
    assert (G.number_of_nodes(), G.number_of_edges(), len(r["autos"]), len(cyc)) == (24, 36, 48, 44)
    assert sizes == [24, 12, 4, 4]
    # [3] 每個圈都真的是 Hamilton 圈、彼此不同；軌道–穩定子：|類| · |穩定子| = 48
    for c in cyc:
        assert sorted(c) == list(range(24)) and all(G.has_edge(c[k], c[(k + 1) % 24]) for k in range(24))
    assert len({edgeset(c) for c in cyc}) == 44
    stab = []
    for o in orbits:
        e = edgeset(cyc[o[0]])
        s = sum(1 for a in r["autos"] if frozenset(frozenset(a[u] for u in ed) for ed in e) == e)
        stab.append(s); assert s * len(o) == 48
    print(f"[3] 44 個圈都合法且相異；各類穩定子大小 {stab}（|類|·|穩定子| = 48）")
    # [4] SJT 與 doubly adjacent；同一類的字有相同的 s_i 使用次數（自同構可能把 s_i 換成 s_{n−i}）
    da = [doubly_adjacent(word(G, cyc[o[0]])) for o in orbits]
    use = []
    for o in orbits:
        cnts = set()
        for k in o:
            c = Counter(word(G, cyc[k])); u = (c[1], c[2], c[3])
            cnts.add(min(u, u[::-1]))
        assert len(cnts) == 1; use.append(next(iter(cnts)))
    sj = r["sjt_class"]
    print(f"[4] SJT 在大小 {len(orbits[sj])} 的那一類（s_1, s_2, s_3 次數 {use[sj]}）；doubly adjacent 的類：{sum(da)} 個")
    assert len(orbits[sj]) == 4 and sum(da) == 2 and use[sj] == (9, 6, 9)
    # [5] Tutte 畫法：外圈 6 個點，內點是鄰居的平均
    pos = tutte_layout(r["perms"], G)
    on = sum(1 for v in pos if abs(np.linalg.norm(pos[v]) - 1) < 1e-12)
    res = max(np.linalg.norm(pos[v] - np.mean([pos[w] for w in G[v]], axis=0))
              for v in pos if abs(np.linalg.norm(pos[v]) - 1) > 1e-12)
    print(f"[5] Tutte 畫法：外圈 {on} 點、內點平衡誤差 {res:.1e}")
    assert on == 6 and res < 1e-12
    print("permuto_ham 全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
