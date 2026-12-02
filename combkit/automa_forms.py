"""
automa_forms.py —— 細胞自動機（automaart）的數學：初等細胞自動機（256 條規則、Rule 30／90／110／184）、
Pascal 三角形 mod p、生命遊戲（振盪器、太空船、滑翔機槍、長命型）、Langton 螞蟻與多色螞蟻、循環細胞自動機。

    eca(rule, init, steps, periodic)   初等規則的時空圖（steps + 1, W）；鄰域值 4ℓ + 2c + r，邊界預設是 0（和 Sage 相同）
    eca_seed(rule, W, T)              中間一格 1 出發
    pascal_mod(n, p)                  Pascal 三角形前 n 列 mod p（加法遞迴）
    rule110_ether()                   Rule 110 背景（ether）的時空平移 (dx, dt)：從隨機初值找讓圖最不變的平移；shift_match 是成立的比例
    rule110_particles(S, dx, dt)      和 ether 平移後不同的格子（粒子）
    rule184_flux(rho, W, T, seed)     Rule 184（車流）的長時間平均流量（理論值 min(ρ, 1 − ρ)）
    parse(rows)                       '.O' 字串 → 活細胞座標；rle(s) 讀 RLE
    PATTERNS                          振盪器、太空船、滑翔機槍、長命型
    life_step(G)                      環面上的生命遊戲一步（numpy）；life_step_set(S) 是集合寫法（第二種算法）
    place(cells, shape, off)          把圖樣放進陣列
    oscillation(cells, maxp)          週期與每一代的位移（振盪器位移 0、太空船非 0）
    life_history(cells, n, pad)       每格「第一次活」與「最後一次活」的代數、各代族群數
    ant(rule, n, size)                多色 Langton 螞蟻（rule 如 'RL'、'LLRR'），回傳格子顏色、最後一次到訪的步數、路徑
    cyclic(N, H, W, steps, seed, r, thr)   循環細胞自動機（N 種狀態；半徑 r 的 Moore 鄰域裡至少 thr 個鄰居是下一個狀態就前進）
    sage_input(path)、check()         核對（含讀 data/automa_forms_sage.json，SageMath 10.9 算的）
"""
import json
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（automaart 的 12 張）
ATLAS = (63, 31)                 # 256 條規則總覽：寬、步數（中間一格出發）
R30 = (801, 400)
R90 = (513, 256)
PASCAL_P = (3, 5, 7)
R110 = (900, 560, 110)           # 寬、步數、亂數種子
R184 = (0.3, 0.5, 0.7)
ANTS = ("LLRR", "LRRRRRLLR", "RLR", "RRLLLRLLLRRR")
CYCLIC = (8, 610, 1280, 420, 11, 3, 5)     # 狀態數、高、寬、步數、種子、範圍（Moore）、門檻
SAGE_W, SAGE_T, SAGE_SEED = 64, 32, 33


def rle(s):
    """RLE（b = 死、o = 活、$ = 換列、! = 結束）→ 活細胞 (列, 行)。"""
    cells, r, c, n = [], 0, 0, ""
    for ch in s:
        if ch.isdigit():
            n += ch
            continue
        k = int(n) if n else 1
        n = ""
        if ch == "b":
            c += k
        elif ch == "o":
            cells += [(r, c + i) for i in range(k)]
            c += k
        elif ch == "$":
            r += k
            c = 0
        elif ch == "!":
            break
    return cells


def parse(rows):
    return [(r, c) for r, row in enumerate(rows) for c, ch in enumerate(row) if ch in "O#"]


PATTERNS = {
    # 振盪器（期望的週期）
    "blinker": (parse(["OOO"]), 2),
    "toad": (parse([".OOO", "OOO."]), 2),
    "beacon": (parse(["OO..", "OO..", "..OO", "..OO"]), 2),
    "clock": (parse(["..O.", "O.O.", ".O.O", ".O.."]), 2),
    "pulsar": (parse(["..OOO...OOO..", ".............", "O....O.O....O", "O....O.O....O", "O....O.O....O",
                      "..OOO...OOO..", ".............", "..OOO...OOO..", "O....O.O....O", "O....O.O....O",
                      "O....O.O....O", ".............", "..OOO...OOO.."]), 3),
    "figure8": (parse(["OOO...", "OOO...", "OOO...", "...OOO", "...OOO", "...OOO"]), 8),
    "galaxy": (parse(["OOOOOO.OO", "OOOOOO.OO", ".......OO", "OO.....OO", "OO.....OO", "OO.....OO", "OO.......",
                      "OO.OOOOOO", "OO.OOOOOO"]), 8),
    "pentadecathlon": (parse(["..O....O..", "OO.OOOO.OO", "..O....O.."]), 15),
    # 太空船（期望的週期、位移）
    "glider": (parse([".O.", "..O", "OOO"]), 4),
    "lwss": (parse([".O..O", "O....", "O...O", "OOOO."]), 4),
    "mwss": (parse(["...O..", ".O...O", "O.....", "O....O", "OOOOO."]), 4),
    "hwss": (parse(["...OO..", ".O....O", "O......", "O.....O", "OOOOOO."]), 4),
    # 槍與長命型
    "gosper": (rle("24bo$22bobo$12b2o6b2o12b2o$11bo3bo4b2o12b2o$2o8bo5bo3b2o$2o8bo3bob2o4bobo$10bo5bo7bo$11bo3bo$12b2o!"), 30),
    "rpentomino": (parse([".OO", "OO.", ".O."]), 1103),
    "diehard": (parse(["......O.", "OO......", ".O...OOO"]), 130),
    "acorn": (parse([".O.....", "...O...", "OO..OOO"]), 5206),
}
OSCILLATORS = ("blinker", "toad", "beacon", "clock", "pulsar", "figure8", "galaxy", "pentadecathlon")
SHIPS = ("glider", "lwss", "mwss", "hwss")


# ---------------------------------------------------------------- 初等細胞自動機
def eca(rule, init, steps, periodic=False):
    table = np.array([(rule >> k) & 1 for k in range(8)], np.uint8)
    S = np.zeros((steps + 1, len(init)), np.uint8)
    S[0] = init
    for t in range(steps):
        x = S[t]
        if periodic:
            l, r = np.roll(x, 1), np.roll(x, -1)
        else:
            l, r = np.r_[0, x[:-1]], np.r_[x[1:], 0]
        S[t + 1] = table[4 * l + 2 * x + r]
    return S


def eca_seed(rule, W, T, periodic=False):
    init = np.zeros(W, np.uint8)
    init[W // 2] = 1
    return eca(rule, init, T, periodic)


def pascal_mod(n, p):
    P = np.zeros((n, n), np.int64)
    P[0, 0] = 1
    for i in range(1, n):
        P[i, 0] = 1
        P[i, 1:i + 1] = (P[i - 1, :i] + P[i - 1, 1:i + 1]) % p
    return P


def rule110_random(W=R110[0], T=R110[1], seed=R110[2]):
    init = (np.random.default_rng(seed).random(W) < 0.5).astype(np.uint8)
    return eca(110, init, T, periodic=True)


def shift_match(A, dx, dt):
    """S(t, x) = S(t + dt, x + dx) 成立的比例。"""
    return float(np.mean(A[:-dt] == np.roll(A[dt:], -dx, axis=1)))


def rule110_ether(S=None, burn=400):
    """在 |dx| ≤ 16、1 ≤ dt ≤ 16 裡找讓 S(x, t) = S(x + dx, t + dt) 最常成立的平移（背景占多數時就是 ether 的對稱）。
    ether 的平移對稱是 (dx, dt) = (2, 3) 與 (−2, 4) 生成的格（行列式 14：每 7 步、每 14 格重複）。"""
    if S is None:
        S = rule110_random(R110[0], burn + 400, R110[2])
    A = S[burn:]
    best = None
    for dt in range(1, 17):
        for dx in range(-16, 17):
            m = shift_match(A, dx, dt)
            if best is None or m > best[0] + 1e-12:
                best = (m, dx, dt)
    return best


def rule110_particles(S, dx, dt):
    """格子 (t, x) 和 (t + dt, x + dx) 不同、而且和 (t − dt, x − dx) 也不同 → 不在 ether 裡。"""
    fwd = np.ones_like(S, bool)
    bwd = np.ones_like(S, bool)
    fwd[:-dt] = S[:-dt] != np.roll(S[dt:], -dx, axis=1)
    bwd[dt:] = S[dt:] != np.roll(S[:-dt], dx, axis=1)
    return fwd & bwd


def rule184_flux(rho, W=1000, T=2000, seed=0):
    rng = np.random.default_rng(seed)
    init = np.zeros(W, np.uint8)
    init[rng.choice(W, int(round(rho * W)), replace=False)] = 1
    S = eca(184, init, T, periodic=True)
    moving = S[:-1] & (1 - np.roll(S[:-1], -1, axis=1))          # 車在、前面空 → 下一步往右移
    return S, moving[T // 2:].mean()


# ---------------------------------------------------------------- 生命遊戲
def life_step(G):
    n = sum(np.roll(np.roll(G, a, 0), b, 1) for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0))
    return ((n == 3) | ((G == 1) & (n == 2))).astype(np.uint8)


def life_step_set(S):
    cnt = Counter((r + a, c + b) for r, c in S for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0))
    return {k for k, n in cnt.items() if n == 3 or (n == 2 and k in S)}


def place(cells, shape, off):
    G = np.zeros(shape, np.uint8)
    for r, c in cells:
        G[r + off[0], c + off[1]] = 1
    return G


def normal(S):
    S = list(S)
    r0, c0 = min(r for r, _ in S), min(c for _, c in S)
    return frozenset((r - r0, c - c0) for r, c in S), (r0, c0)


def oscillation(cells, maxp=60):
    """回傳 (週期, 位移)：第一個 p 使圖樣平移後回到自己（集合寫法，無邊界）。"""
    S0 = set(cells)
    n0, o0 = normal(S0)
    S = S0
    for p in range(1, maxp + 1):
        S = life_step_set(S)
        if not S:
            return None
        n, o = normal(S)
        if n == n0:
            return p, (o[0] - o0[0], o[1] - o0[1])
    return None


def life_history(cells, n, pad=300):
    """在 (h + 2pad) × (w + 2pad) 的環面上跑 n 代；回傳 first、last（第一次、最後一次活的代數，從沒活過是 −1）、族群數、最後的格子。"""
    h = max(r for r, _ in cells) + 1
    w = max(c for _, c in cells) + 1
    G = place(cells, (h + 2 * pad, w + 2 * pad), (pad, pad))
    first = np.where(G == 1, 0, -1).astype(np.int32)
    last = first.copy()
    pop = [int(G.sum())]
    for t in range(1, n + 1):
        G = life_step(G)
        on = G == 1
        first[on & (first < 0)] = t
        last[on] = t
        pop.append(int(G.sum()))
    return first, last, pop, G


# ---------------------------------------------------------------- 螞蟻
def ant(rule="RL", n=11000, size=256):
    """格子顏色 k 時依 rule[k] 轉（R 右轉、L 左轉），把格子改成 k + 1，再前進一格。起點朝上。"""
    m = len(rule)
    turn = [1 if ch == "R" else -1 for ch in rule]
    G = np.zeros((size, size), np.int16)
    last = np.full((size, size), -1, np.int64)
    r = c = size // 2
    d = 0                                           # 0 上、1 右、2 下、3 左
    dr, dc = (-1, 0, 1, 0), (0, 1, 0, -1)
    path = np.empty((n + 1, 2), np.int64)
    path[0] = r, c
    for t in range(n):
        k = G[r, c]
        d = (d + turn[k]) % 4
        G[r, c] = (k + 1) % m
        last[r, c] = t
        r, c = (r + dr[d]) % size, (c + dc[d]) % size
        path[t + 1] = r, c
    return G, last, path


def highway(path, start=10500, period=104):
    """從 start 起，path(t + period) − path(t) 是否都等於同一個對角位移；回傳那個位移（不是就回傳 None）。"""
    D = path[start + period:] - path[start:-period]
    if (D == D[0]).all() and abs(D[0][0]) == 2 and abs(D[0][1]) == 2:
        return tuple(int(v) for v in D[0])
    return None


# ---------------------------------------------------------------- 循環細胞自動機
def cyclic(N=CYCLIC[0], H=CYCLIC[1], W=CYCLIC[2], steps=CYCLIC[3], seed=CYCLIC[4], r=CYCLIC[5], thr=CYCLIC[6]):
    """Griffeath 的循環細胞自動機（環面）。預設 r = 3、thr = 5、N = 8 是會長出螺旋的「Cyclic Spirals」。"""
    X = np.random.default_rng(seed).integers(0, N, (H, W)).astype(np.int16)
    offs = [(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1) if (a, b) != (0, 0)]
    for _ in range(steps):
        nxt = (X + 1) % N
        cnt = np.zeros_like(X)
        for a, b in offs:
            cnt += np.roll(np.roll(X, a, 0), b, 1) == nxt
        X = np.where(cnt >= thr, nxt, X)
    return X


# ---------------------------------------------------------------- 核對
def sage_input(path):
    rng = np.random.default_rng(SAGE_SEED)
    init = [int(v) for v in (rng.random(SAGE_W) < 0.5)]
    data = {"W": SAGE_W, "T": SAGE_T, "init": init, "r30": list(R30), "pascal_n": 64, "pascal_p": [2] + list(PASCAL_P)}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "automa_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def hexrows(S):
    return ["".join(map(str, row)) for row in S]


def check():
    import time
    t0 = time.time()
    # Rule 90 = Pascal 三角形 mod 2（中間一格出發，偶數步的格子）
    T = 64
    S = eca_seed(90, 2 * T + 1, T - 1)
    P2 = pascal_mod(T, 2)
    for n in range(T):
        row = S[n, T - n:T + n + 1:2]
        assert (row == P2[n, :n + 1]).all(), n
    # Rule 184：流量 = min(ρ, 1 − ρ)
    for rho in R184:
        _, f = rule184_flux(rho, 1000, 1500, 1)
        assert abs(f - min(rho, 1 - rho)) < 0.01, (rho, f)
    # Rule 110：背景的時空平移
    m, dx, dt = rule110_ether()
    assert m > 0.85 and (dx, dt) in ((0, 7), (-2, 4), (2, 3)), (m, dx, dt)
    A = rule110_random()[400:]
    for dx_, dt_ in ((2, 3), (-2, 4), (0, 7)):
        assert shift_match(A, dx_, dt_) > 0.85, (dx_, dt_)
    assert shift_match(A, 1, 3) < 0.7 and shift_match(A, 7, 7) < 0.7
    # 生命遊戲：兩種寫法一致（環面 numpy vs 集合）
    for name in ("pulsar", "gosper", "rpentomino"):
        cells = PATTERNS[name][0]
        G = place(cells, (80, 80), (20, 20))
        S = {(r + 20, c + 20) for r, c in cells}
        for _ in range(40):
            G = life_step(G)
            S = life_step_set(S)
        assert {tuple(v) for v in np.argwhere(G == 1)} == S, name
    # 振盪器的週期、太空船的週期與速度
    for name in OSCILLATORS:
        p, d = oscillation(PATTERNS[name][0])
        assert p == PATTERNS[name][1] and d == (0, 0), (name, p, d)
    for name in SHIPS:
        p, d = oscillation(PATTERNS[name][0])
        assert p == 4, (name, p)
        assert (name == "glider" and abs(d[0]) == 1 and abs(d[1]) == 1) or (name != "glider" and sorted(map(abs, d)) == [0, 2]), (name, d)
    # Gosper 槍：週期 30（槍本體），每 30 代多 5 個細胞（一架滑翔機）
    cells = PATTERNS["gosper"][0]
    assert len(cells) == 36
    _, _, pop, _ = life_history(cells, 300, 120)
    assert pop[300] - pop[0] == 50 and pop[270] - pop[240] == 5, (pop[0], pop[300])
    # 長命型：R 五格在 1103 代穩定成 116 個細胞；diehard 在 130 代消失
    _, _, pop, G = life_history(PATTERNS["rpentomino"][0], 1110, 400)
    assert pop[1103] == 116 and pop[1104] == 116 and pop[1102] != 116, pop[1100:1106]
    _, _, pop, _ = life_history(PATTERNS["diehard"][0], 140, 40)
    assert pop[130] == 0 and pop[129] > 0
    # Langton 螞蟻：約一萬步後進入週期 104 的高速公路
    _, _, path = ant("RL", 12000, 512)
    assert highway(path, 10500) is not None
    X0 = np.random.default_rng(2).integers(0, 5, (9, 11)).astype(np.int16)
    X1 = cyclic(5, 9, 11, 1, 2, 1, 2)
    assert (X0 == np.random.default_rng(2).integers(0, 5, (9, 11))).all()
    for i in range(9):
        for j in range(11):
            nb = sum(X0[(i + a) % 9, (j + b) % 11] == (X0[i, j] + 1) % 5 for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0))
            assert X1[i, j] == ((X0[i, j] + 1) % 5 if nb >= 2 else X0[i, j])
    S_ = _sage()
    if S_ is not None:
        init = np.array(S_["init"], np.uint8)
        for rule in range(256):
            assert hexrows(eca(rule, init, S_["T"])) == S_["eca"][str(rule)], rule
        W30, T30 = R30
        S30 = eca_seed(30, W30, T30)
        assert "".join(map(str, S30[:, W30 // 2])) == S_["r30_center"]
        assert hexrows(S30[:60, W30 // 2 - 60:W30 // 2 + 61]) == S_["r30_top"]
        for p in S_["pascal_p"]:
            P = pascal_mod(S_["pascal_n"], p)
            assert ["".join(map(str, P[n, :n + 1])) for n in range(S_["pascal_n"])] == S_["pascal"][str(p)], p
    print(f"automa_forms check: ok ({'Sage json ' + S_['sage'] if S_ else 'no Sage json'})  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
