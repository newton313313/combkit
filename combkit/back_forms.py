"""
back_forms.py —— backroomart（後室桌布）的程序生成：純 Python＋numpy，不需要 manimlib。

設定出自 Backrooms Wiki 中文站（CC BY-SA）：Level 0「前廳」、Level 11「混凝土森林」、Level 37「崇高性」。

    divide(nx, ny, seed, ...)        遞迴切分：格子 → 房間（矩形）、牆、門；through_row 那一列的牆一律開門
    plan_chars(nx, ny, walls)        牆 → 方框字元的字元格（─│┌┐└┘├┤┬┴┼）
    cell_graph(nx, ny, walls, wrap)  格子圖（有門＝相連；wrap 時左右、上下接回來）
    components(n, edges)             連通塊個數（BFS）
    room_ids(rooms, seed)            每個房間一個不重複的四位數編號（「不存在兩個完全相同的房間」）
    skyline(n, seed)                 建築：(x, 寬, 高, 樣式多樣度)；越往右（離入口越遠）越不一致
    lens(P, masses)                  引力不均的位移場與放大率（Jacobian 行列式的倒數）
    ripples(X, Y, sources, k)        幾個點源的波紋疊加（Level 37 的水「總有微小但恆定的波瀾」）
    ink_order(chars, path, idx)      依字的墨量排序（用來當「字元灰階」）
    pipe_mask(rows, cols, n, seed)   隨機轉彎的管線（起點偏向上方＝北邊越密）；DBL：方向 → 雙線方框字元
    check()                          斷言；平面圖的連通與環數和 sage_check\\back_forms_sage.json（SageMath）對照
"""
import json
import math
from collections import deque
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SAGE_IN = HERE / "sage_check" / "back_graph.json"
SAGE_OUT = HERE / "sage_check" / "back_forms_sage.json"
PLAN = dict(nx=49, ny=22, seed=7, through_row=11)     # 第 2 張的平面圖

BR_PAL = {   # 後室的調色盤（back_art 登記進 art_kit.PAL；back_gif 直接用）
    #             底色（中心, 邊緣）            文字色      [文字, …]，light
    "BR_LOBBY":    dict(bg=("#4A401A", "#0C0A04"), ink="#F4EBC2",
                        c=["#F4EBC2", "#D8C25A", "#9C8A3C", "#6E5A2A", "#FFF8D6", "#4A3E1A", "#B9A65A"], light=False),
    "BR_PLAN":     dict(bg=("#EADDA6", "#D3C07A"), ink="#3B2F12",
                        c=["#3B2F12", "#A8372A", "#7A6A2C", "#6B5426", "#C2A14A", "#8A7B49", "#2F5F7A"], light=True),
    "BR_CONCRETE": dict(bg=("#40464B", "#121417"), ink="#E2DED6",
                        c=["#E2DED6", "#A3A7AA", "#757A7E", "#50555A", "#E0473C", "#ECB93A", "#4CB070"], light=False),
    "BR_ASPHALT":  dict(bg=("#24282B", "#08090A"), ink="#D8D4CC",
                        c=["#D8D4CC", "#8D9195", "#5B6064", "#B5B9BD", "#E0473C", "#ECB93A", "#4CB070"], light=False),
    "BR_POOL":     dict(bg=("#F9FBFB", "#DCE8E6"), ink="#1E4A4A",
                        c=["#1E4A4A", "#BFD0CD", "#8FD3CB", "#3FA9A0", "#1F7A78", "#0F4C4F", "#F2F6F5"], light=True),
    "BR_DEEP":     dict(bg=("#0F3A3C", "#020B0C"), ink="#E6FAF7",
                        c=["#E6FAF7", "#9BE3DA", "#53BDB2", "#2A8C86", "#16595B", "#0A3537", "#F6E7A8"], light=False),
    # 第二批（07–12）
    "BR_GARAGE":   dict(bg=("#2E3236", "#050607"), ink="#E8E6DF",
                        c=["#E8E6DF", "#9A9C9A", "#6B6E70", "#F2F5E8", "#5B8FB0", "#4FB070", "#E3C14B"], light=False),
    "BR_PIPE":     dict(bg=("#2A1C16", "#0A0605"), ink="#F0E2D2",
                        c=["#F0E2D2", "#9C6B48", "#6FB7E8", "#E8553A", "#C98B5A", "#5A3A28", "#FFFFFF"], light=False),
    "BR_OFFICE":   dict(bg=("#3A4044", "#16191B"), ink="#E4E8EA",
                        c=["#E4E8EA", "#9AA6AD", "#6F7C84", "#B9C7CF", "#4E5A61", "#D9CFA0", "#8FA9B8"], light=False),
    "BR_DARK":     dict(bg=("#0B0B0C", "#000000"), ink="#8A8A8A",
                        c=["#8A8A8A", "#2A2A2A", "#1C1C1C", "#3A3A3A", "#4A453D", "#202421", "#4A4A55"], light=False),
    "BR_ABYSS":    dict(bg=("#66747A", "#2A3236"), ink="#F0F4F4",
                        c=["#F0F4F4", "#A7B8BC", "#7D9095", "#4E6066", "#C9D3D4", "#30413F", "#C9935A"], light=False),
    "BR_WHEAT":    dict(bg=("#8E9192", "#55595B"), ink="#F6F3E8",
                        c=["#F6F3E8", "#E0C068", "#B8973F", "#3E5A36", "#6B4E33", "#D08A96", "#B4B8BA"], light=False),
    # 第三批（13–36，back_more.py）：Level 3、5、8、9、12–19
    "BR_ELECTRIC": dict(bg=("#2B2A22", "#0A0A07"), ink="#EDE6CF",
                        c=["#EDE6CF", "#8E8A70", "#5E5C48", "#F2B53A", "#6FD3E0", "#C0563A", "#E8F0C8"], light=False),
    "BR_HOTEL":    dict(bg=("#3A1418", "#0E0405"), ink="#F3E2C0",
                        c=["#F3E2C0", "#C9A24A", "#8A2F35", "#5E7F6E", "#E8C77A", "#2E1A12", "#B8B0A0"], light=False),
    "BR_CAVE":     dict(bg=("#1A2229", "#040608"), ink="#DCE6EC",
                        c=["#DCE6EC", "#56636C", "#3A444B", "#9FB4C0", "#1E5A5E", "#C9B48A", "#F6E7B0"], light=False),
    "BR_SUBURB":   dict(bg=("#121614", "#020303"), ink="#D9DED8",
                        c=["#D9DED8", "#6C7A70", "#3C4640", "#F0A23C", "#9AA39C", "#2A3A30", "#E8E0B0"], light=False),
    "BR_FLESH":    dict(bg=("#F2EFEA", "#D8D2CA"), ink="#3A1C1C",
                        c=["#3A1C1C", "#C9C3BB", "#B23A48", "#7A1E2C", "#E7A0A0", "#4A4A50", "#8C8C90"], light=True),
    "BR_GREEN":    dict(bg=("#DDE8DA", "#A9BFA6"), ink="#1F3A26",
                        c=["#1F3A26", "#5E8A5A", "#2F6A3A", "#D86A8A", "#E8B04A", "#6F9AB8", "#7A5AA0"], light=True),
    "BR_HOSPITAL": dict(bg=("#2E3530", "#0B0D0C"), ink="#E4EBE4",
                        c=["#E4EBE4", "#9AA89E", "#66726A", "#7FE05A", "#A0563A", "#8E2A2A", "#D8E4D0"], light=False),
    "BR_FUTURE":   dict(bg=("#F4F6F8", "#D5DCE2"), ink="#1C2A36",
                        c=["#1C2A36", "#B8C2CC", "#8794A0", "#18A8C8", "#3A4A58", "#E05A3A", "#5A6470"], light=True),
    "BR_ASYLUM":   dict(bg=("#E8EEF2", "#B9C7D2"), ink="#14304A",
                        c=["#14304A", "#3F6E9A", "#9DB6CC", "#2E9A5A", "#7A6A50", "#C8D4DC", "#A03A3A"], light=True),
    "BR_SHIP":     dict(bg=("#1C2C3A", "#060B10"), ink="#E8EEF2",
                        c=["#E8EEF2", "#3A6EA8", "#9AA8B4", "#F0E6C0", "#C86A3A", "#4E8A5A", "#3A6488"], light=False),
    "BR_MEMORY":   dict(bg=("#0C0B10", "#000000"), ink="#E8E2F0",
                        c=["#E8E2F0", "#F2B8C6", "#A8D8E8", "#F6E08A", "#B8E0A8", "#6A5A8A", "#D8F0F0"], light=False),
    "BR_INN":      dict(bg=("#241A1E", "#070506"), ink="#EAD8CC",
                        c=["#EAD8CC", "#7A3A4A", "#3A6A70", "#C8A050", "#5A4A6A", "#F0D8A0", "#4A3A30"], light=False),}


# ---------------------------------------------------------------- 平面圖
def divide(nx, ny, seed=0, max_w=9, max_h=6, through_row=None, doors=1):
    """遞迴切分 nx×ny 的格子。回傳 (rooms, walls)：
    rooms：[(x0, y0, x1, y1)]（含頭不含尾）；walls：{("v", x, y)：格 (x−1, y) 與 (x, y) 之間的牆；("h", x, y)：格 (x, y−1) 與 (x, y) 之間的牆}。
    外框不畫（平面圖左右、上下都接回來）。through_row 那一列碰到的直牆一律留門。"""
    rng = np.random.default_rng(seed)
    rooms, walls = [], set()

    def go(x0, y0, x1, y1):
        w, h = x1 - x0, y1 - y0
        if w <= max_w and h <= max_h and (rng.random() < 0.7 or w < 4 or h < 3):
            rooms.append((x0, y0, x1, y1))
            return
        vertical = w / max_w >= h / max_h if (w > max_w) == (h > max_h) else w > max_w
        if vertical and w >= 4:
            x = int(rng.integers(x0 + 2, x1 - 1))
            gaps = set(int(g) for g in rng.choice(np.arange(y0, y1), size=min(doors, h), replace=False))
            if through_row is not None and y0 <= through_row < y1:
                gaps.add(through_row)
            walls.update(("v", x, y) for y in range(y0, y1) if y not in gaps)
            go(x0, y0, x, y1)
            go(x, y0, x1, y1)
        elif h >= 3:
            y = int(rng.integers(y0 + 1, y1 - 1)) if h > 3 else y0 + 1
            gaps = set(int(g) for g in rng.choice(np.arange(x0, x1), size=min(doors, w), replace=False))
            walls.update(("h", x, y) for x in range(x0, x1) if x not in gaps)
            go(x0, y0, x1, y)
            go(x0, y, x1, y1)
        else:
            rooms.append((x0, y0, x1, y1))

    go(0, 0, nx, ny)
    return rooms, walls


BOX = {  # (上, 右, 下, 左) → 方框字元
    (0, 1, 0, 1): "─", (1, 0, 1, 0): "│", (0, 1, 1, 0): "┌", (0, 0, 1, 1): "┐", (1, 1, 0, 0): "└", (1, 0, 0, 1): "┘",
    (1, 1, 1, 0): "├", (1, 0, 1, 1): "┤", (0, 1, 1, 1): "┬", (1, 1, 0, 1): "┴", (1, 1, 1, 1): "┼",
    (0, 1, 0, 0): "╶", (0, 0, 0, 1): "╴", (1, 0, 0, 0): "╵", (0, 0, 1, 0): "╷",     # 牆的端點（門邊）只畫半段
}


def plan_chars(nx, ny, walls):
    """(2nx+1)×(2ny+1) 的字元格（列 r 由上往下、欄 c 由左往右；格 (x, y) 的中心在 (2x+1, 2y+1)，y 由上往下）。"""
    H, W = 2 * ny + 1, 2 * nx + 1
    G = [[" "] * W for _ in range(H)]
    hseg = lambda i, j: ("h", i, j) in walls          # 節點 (i, j) 到 (i+1, j) 的橫段  # noqa: E731
    vseg = lambda i, j: ("v", i, j) in walls          # 節點 (i, j) 到 (i, j+1) 的直段  # noqa: E731
    for j in range(ny + 1):
        for i in range(nx + 1):
            key = (int(vseg(i, j - 1)), int(hseg(i, j)), int(vseg(i, j)), int(hseg(i - 1, j)))
            if any(key):
                G[2 * j][2 * i] = BOX[key]
            if i < nx and hseg(i, j):
                G[2 * j][2 * i + 1] = "─"
            if j < ny and vseg(i, j):
                G[2 * j + 1][2 * i] = "│"
    return G


def cell_graph(nx, ny, walls, wrap=True):
    """格子 → 編號 x + nx·y；沒有牆就相連。wrap：最右接回最左、最下接回最上（外框沒有牆）。"""
    E = set()
    for y in range(ny):
        for x in range(nx):
            a = x + nx * y
            if x + 1 < nx:
                if ("v", x + 1, y) not in walls:
                    E.add((a, a + 1))
            elif wrap:                                   # 外框沒有牆：右緣接回左緣
                E.add(tuple(sorted((a, nx * y))))
            if y + 1 < ny:
                if ("h", x, y + 1) not in walls:
                    E.add((a, a + nx))
            elif wrap:
                E.add(tuple(sorted((a, x))))
    return sorted(E)


def components(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    seen, c = [False] * n, 0
    for s in range(n):
        if seen[s]:
            continue
        c += 1
        q = deque([s])
        seen[s] = True
        while q:
            u = q.popleft()
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
    return c


def room_ids(rooms, seed=0):
    rng = np.random.default_rng(seed)
    ids = rng.choice(np.arange(1000, 10000), size=len(rooms), replace=False)
    return [f"{int(v):04d}" for v in ids]


# ---------------------------------------------------------------- 管線（Level 2）
DBL = {   # (上, 右, 下, 左) → 雙線方框字元
       (0, 1, 0, 1): "═", (1, 0, 1, 0): "║", (0, 1, 1, 0): "╔", (0, 0, 1, 1): "╗", (1, 1, 0, 0): "╚", (1, 0, 0, 1): "╝",
       (1, 1, 1, 0): "╠", (1, 0, 1, 1): "╣", (0, 1, 1, 1): "╦", (1, 1, 0, 1): "╩", (1, 1, 1, 1): "╬",
       (0, 1, 0, 0): "═", (0, 0, 0, 1): "═", (1, 0, 0, 0): "║", (0, 0, 1, 0): "║"}

def pipe_mask(rows, cols, n, seed):
    """n 條管線（隨機轉彎的走線）。起點偏向上方（北邊）：北邊越走越密。回傳 mask[r, c]（上 1、右 2、下 4、左 8）。"""
    rng = np.random.default_rng(seed)
    M = np.zeros((rows, cols), int)
    bit = {(-1, 0): (1, 4), (0, 1): (2, 8), (1, 0): (4, 1), (0, -1): (8, 2)}
    w = (1 - np.arange(rows) / rows) ** 2.2
    w /= w.sum()
    for _ in range(n):
        r, c = int(rng.choice(rows, p=w)), int(rng.integers(cols))
        d = [(0, 1), (0, -1), (1, 0)][int(rng.integers(3))]
        for _ in range(int(rng.integers(12, 70))):
            if rng.random() < 0.12:
                d = (d[1], d[0]) if rng.random() < 0.5 else (-d[1], -d[0])
            r2, c2 = r + d[0], c + d[1]
            if not (0 <= r2 < rows and 0 <= c2 < cols):
                break
            a, b = bit[d]
            M[r, c] |= a
            M[r2, c2] |= b
            r, c = r2, c2
    return M


# ---------------------------------------------------------------- 城市
def skyline(n=34, seed=11, x0=-7.3, x1=7.3, cell=0.16):
    """(x 左緣, 寬（字數）, 高（字數）, 多樣度 0–1)。多樣度＝(x−x0)/(x1−x0)：越往右越亂。"""
    rng = np.random.default_rng(seed)
    out, x = [], x0
    while x < x1:
        v = (x - x0) / (x1 - x0)
        w = int(rng.integers(5, 10) if rng.random() > v else rng.integers(3, 14))
        h = int(26 + 6 * rng.standard_normal() * (0.3 + v)) if rng.random() > v * 0.6 else int(rng.integers(8, 42))
        out.append((x, w, max(6, min(h, 40)), v))
        x += (w + int(rng.integers(0, 2))) * cell     # 建築之間的空隙不到一格（「不到一米」）
    return out


def lens(P, masses, soft=0.35):
    """引力位移：p → p + Σ m (c − p)/(|c − p|² + soft²)。回傳 (新位置, 放大率 1/|det J|)。P：(n, 2)。"""
    P = np.asarray(P, float)
    Q = P.copy()
    J = np.zeros((len(P), 2, 2))
    J[:, 0, 0] = J[:, 1, 1] = 1.0
    for (cx, cy), m in masses:
        d = np.array([cx, cy]) - P
        r2 = (d ** 2).sum(1) + soft ** 2
        Q += m * d / r2[:, None]
        # ∂/∂p [m d / r2] = m(−I/r2 + 2 d dᵀ / r2²)
        J += m * (-np.eye(2)[None] / r2[:, None, None] + 2 * d[:, :, None] * d[:, None, :] / (r2 ** 2)[:, None, None])
    det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
    return Q, 1.0 / np.abs(det)


def ripples(X, Y, sources, k=7.0, decay=0.25):
    """Σ cos(k r_i − φ_i)/(1 + decay r_i)，再除以源數。"""
    F = np.zeros_like(np.asarray(X, float))
    for (cx, cy, ph) in sources:
        r = np.hypot(X - cx, Y - cy)
        F += np.cos(k * r - ph) / (1 + decay * r)
    return F / len(sources)


def ink_order(chars, path, idx=0, px=128):
    """依墨量由少到多排序（combkit.font_forms 的點陣）。回傳 [(字, 墨量)]。"""
    from combkit import font_forms as FF
    out = []
    for ch in chars:
        b = FF._bitmap(str(path), idx, ch, px)
        out.append((ch, float(b.sum() / px ** 2)))
    return sorted(out, key=lambda t: t[1])


# ---------------------------------------------------------------- check
def plan_graph():
    rooms, walls = divide(PLAN["nx"], PLAN["ny"], PLAN["seed"], through_row=PLAN["through_row"])
    E = cell_graph(PLAN["nx"], PLAN["ny"], walls, wrap=True)
    return rooms, walls, E


def write_sage_input():
    rooms, walls, E = plan_graph()
    SAGE_IN.write_text(json.dumps(dict(n=PLAN["nx"] * PLAN["ny"], edges=E)), encoding="utf-8")


def check():
    nx, ny = PLAN["nx"], PLAN["ny"]
    rooms, walls, E = plan_graph()
    # 房間剛好鋪滿格子、互不重疊
    cover = np.zeros((ny, nx), int)
    for x0, y0, x1, y1 in rooms:
        cover[y0:y1, x0:x1] += 1
    assert (cover == 1).all()
    # 穿越列沒有直牆：一直往右走會繞回起點
    assert not any(("v", x, PLAN["through_row"]) in walls for x in range(nx + 1))
    ids = room_ids(rooms, PLAN["seed"])
    assert len(set(ids)) == len(ids)
    # 連通、環數（E − V + C）和 Sage 對照
    n = nx * ny
    C = components(n, E)
    S = json.loads(SAGE_OUT.read_text(encoding="utf-8"))
    assert S["n"] == n and S["edges"] == len(E) and S["components"] == C == 1, (S, len(E), C)
    assert S["cyclomatic"] == len(E) - n + C
    # 方框字元：每個節點的字和四個方向的牆一致
    G = plan_chars(nx, ny, walls)
    inv = {v: k for k, v in BOX.items() if v not in "─│"} | {"─": (0, 1, 0, 1), "│": (1, 0, 1, 0)}
    for r in range(0, 2 * ny + 1, 2):
        for c in range(0, 2 * nx + 1, 2):
            ch = G[r][c]
            if ch in inv:
                up, rt, dn, lf = inv[ch]
                assert bool(up) == (r > 0 and G[r - 1][c] == "│") or r == 0
                assert bool(rt) == (c < 2 * nx and G[r][c + 1] == "─") or c == 2 * nx
    # 引力位移：解析 Jacobian 和數值微分一致
    P = np.array([[0.3, -0.2], [1.5, 0.7], [-2.0, 1.1]])
    M = [((0.0, 0.0), 0.4), ((1.0, 1.0), -0.2)]
    Q, mu = lens(P, M)
    h = 1e-6
    for i, p in enumerate(P):
        Jn = np.zeros((2, 2))
        for a in range(2):
            e = np.zeros(2)
            e[a] = h
            Jn[:, a] = (lens([p + e], M)[0][0] - lens([p - e], M)[0][0]) / (2 * h)
        assert abs(1 / abs(np.linalg.det(Jn)) - mu[i]) < 1e-5
    # 波紋：單一點源在 r = 2π/k 處等於 1/(1 + decay r)
    k = 7.0
    r = 2 * math.pi / k
    assert abs(ripples(np.array([r]), np.array([0.0]), [(0, 0, 0)], k)[0] - 1 / (1 + 0.25 * r)) < 1e-12
    M = pipe_mask(41, 91, 95, seed=2)                   # 管線：北邊（上面）比較密、每段兩端對得上
    assert (M[:10] > 0).mean() > (M[-10:] > 0).mean()
    for (r, cc), m in np.ndenumerate(M):
        for b, (dr, dc, opp) in {1: (-1, 0, 4), 2: (0, 1, 8), 4: (1, 0, 1), 8: (0, -1, 2)}.items():
            if m & b:
                assert M[r + dr, cc + dc] & opp
    assert set(DBL.values()) == set("═║╔╗╚╝╠╣╦╩╬")
    sk = skyline()
    assert all(6 <= h <= 40 for _, _, h, _ in sk) and sk[0][3] == 0
    return dict(rooms=len(rooms), edges=len(E), cyclomatic=len(E) - n + C)


if __name__ == "__main__":
    print(check())
    print("back_forms check ok")
