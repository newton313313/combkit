# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/ch0.py 複製；請改 hatcher_at 那份再同步。
"""
ch0.py —— 第 0 章 Some Underlying Geometric Notions 的演示（37 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_cells.py（AC），
  式子與書頁 ref\\md\\ch0_formulas.md，演示表 notes\\plan_ch00.md §10，中文術語 notes\\plan_ch00.md §0（「同胚」一律寫文字）。）

letter_retraction —— §0.1 —— 粗字母沿纖維形變收縮到細字母：d(f_t(x)) = (1−t)d(x)、纖維兩兩不相交
mobius_core —— §0.1 —— Möbius 帶縮到中心圓：(0, v) ~ (2π, −v)、邊字 b a c a 的 (V, E, F) = (2, 3, 1)、χ = 0 = χ(S¹)
two_hole_disk —— §0.1 —— 兩洞圓盤沿纖維縮到 θ 圖、8 字、眼鏡：終點在圖上、纖維不相交、面積、χ = −1
line_homotopy_rel_ends —— §0.1 —— 端點固定的直線同倫（相對 {0, 1}）：中點 y = 1 − 1.8t
letter_holes —— §0.1 —— 九個字母的洞數 E − V + 1 ＝ 壓掉生成樹後的圈數；有洞的是 ABDOPQR
house_euler —— §0.1 —— 兩房屋子 χ = 29 − 51 + 23 = 1 ＝ χ(D³)
polygon_word —— §0.2 —— 邊字 → 頂點類（聯集–查找 ＝ 半邊追蹤）、χ、可定向、名稱（S²、T²、ℝP²、K、Möbius 帶）
surface_Mg —— §0.2 —— 4g 邊形 → M_g：V = 1、χ = 2 − 2g、一點周圍的角度和 (4g − 2)π
projective_spaces —— §0.2 —— ℝPⁿ、ℂPⁿ 的胞腔與 χ；逐個黏胞腔；cp_normalize 對 v ↦ λv 不變、代表落在 D^{2n}_+
sphere_structures —— §0.2 —— Sⁿ 的兩種結構 χ 相等；每維兩胞腔的 Sⁿ ＝ 赤道的懸垂；S^∞ → ℝP^∞ 胞腔 2:1
disk_closing —— §0.2 —— D²/∂D² = S²：帽子在半徑 L/(sπ) 的球上、測地半徑 L、s = 1 時邊界收成一點
products_quotients —— §0.3 —— 積 (1 + t)²、χ(X × Y) = χX·χY、M_g/X¹ = S²、Dⁿ/Sⁿ⁻¹ = Sⁿ
suspension_cone —— §0.3 —— χ(SX) = 2 − χX、χ(CX) = 1、S(Sⁿ) = Sⁿ⁺¹、ΣX = X ∧ S¹
join_simplex —— §0.3 —— n 個 S⁰ 的聯：單形 C(n, k+1)·2^{k+1}；I * I = Δ³（立方體 8 頂點 → 4 點）；徑向投影每點恰在一面
wedge_smash —— §0.3 —— Sᵐ ∧ Sⁿ = Sᵐ⁺ⁿ、X ∧ Y = X × Y/X ∨ Y、χ(X ∧ Y) = (χX − 1)(χY − 1) + 1、T²/(S¹ ∨ S¹) = S²
collapse_tree —— §0.4 —— 壓掉生成樹（BFS ＝ Kruskal）→ ⋁ₘS¹，m = E − V + 1
example_0_8 —— §0.4 —— 例 0.8：S² ∪ 弧 (2, 2, 1) → X/A、X/B 都是 (1, 1, 1) = S¹ ∨ S²；S²/S⁰ 的 χ
example_0_9 —— §0.4 —— 例 0.9：X → Y ← Z → W 的壓縮（胞腔相等）、排容算 χ = n
attaching_degree —— §0.4 —— z ↦ zᵏ 的次數（展開角度 ＝ 數穿越）、黏貼映射的同倫不改次數、S¹ ∪ₖ e² 的 χ = 1
sn_mod_si —— §0.4 —— 例 0.14：Sⁿ/Sⁱ 與 Sⁿ ∨ Sⁱ⁺¹ 的 χ ＝ 1 + (−1)ⁿ − (−1)ⁱ
slide_beads —— §0.4 —— 例 0.12：n 個黏貼點從均分滑到同一點；χ(項鍊) = χ(S¹ ∨ ⋁ₙS²) = n
radial_projection —— §0.5 —— Prop 0.16 的徑向投影：浮點 ＝ Fraction ＝ 沿射線二分法；U 形上不動
skeleton_schedule —— §0.5 —— 逐骨架時間表 [1/2ⁿ⁺¹, 1/2ⁿ] 首尾相接、總長 1 − 2^{−(N+1)}
hep_counterexample —— §0.5 —— (I, {0, 1, 1/2, …}) 沒有收縮：頂邊的像經過底邊、頂邊中點 → (0, 1) 而像 → (0, 0)
ex01_torus_puncture —— §0.E —— 習題 1：環面去一點 → S¹ ∨ S¹（‖f₁‖∞ = 1、黏合的邊界點像仍黏合）
ex02_punctured_space —— §0.E —— 習題 2：ℝⁿ − {0} → Sⁿ⁻¹（|f₁| = 1、f_t ≠ 0、Sⁿ⁻¹ 不動）
ex13_family —— §0.E —— 習題 13：G^s = r⁰_t∘r¹_{st}、H^s = r⁰_{(1−s)t}∘r¹_t 把兩個形變收縮連成一族
ex14_sphere_vef —— §0.E —— 習題 14：路徑＋花瓣的 S² 胞腔結構，旋轉系統數出 f 個面、v − e + f = 2
ex15_subcomplexes —— §0.E —— 習題 15：S^N 的子複形共 3(N+1) + 1 個（暴力列舉 ＝ ∅、Dᵐ±、Sᵐ）
ex16_sinf_contractible —— §0.E —— 習題 16：S^∞ 可縮的兩段直線同倫永不為 0、終點 e₁
ex18_join_s1s1 —— §0.E —— 習題 18：S¹ * S¹ → S³ 往返、映成、範數 1、胞腔 (2, 3, 2, 1)
ex19_spheres —— §0.E —— 習題 19：S² 沿 n 個圓黏 n 個 2 胞腔，χ = n + 2 = χ(⋁ₙ₊₁S²)（兩種擺法）
ex21_sphere_union —— §0.E —— 習題 21：隨機的球–交點配置，χ（胞腔）＝ ⋁S² ∨ ⋁S¹ 的 χ（二部圖圈秩）
ex22_revolution —— §0.E —— 習題 22：圖繞邊線旋轉，胞腔 (V, V − k + E, E)、≃ ⋁ₘS¹ ∨ ⋁ₘ₊ₖ₋₁S²
ex24_join_smash —— §0.E —— 習題 24：X * Y 與 S(X ∧ Y) 壓掉可縮子複形後胞腔逐項相等、χ 相等
ex25_suspension_graph —— §0.E —— 習題 25：圖的懸垂 ≃ ⋁_{c−1}S¹ ∨ ⋁_{E−V+c}S²（逐分支算圈秩）
ex29_extension —— §0.E —— 習題 29：延拓的路徑先沿半徑往外、t = 2 − 2|x| 起在側面往上爬

本檔自己寫、AC 還沒有的小算法（之後收進 AC）：_crossings（線段真正相交的對數，Cramer 公式）、_shoelace（鞋帶公式）、
  _dense／_min_dist（折線密集取樣與點集距離）、_lin（胞腔數的整係數組合）、_strip_retract（HEP 反例每一格的徑向投影）、
  _ex13_r0／_ex13_r1／_ex13_family（習題 13）、_subcomplexes_by_structure（習題 15）、_sinf_path（習題 16）、_ex19_cells（習題 19）、
  _sphere_config／_sphere_union_cells／_incidence_graph（習題 21）、_revolution_cells（習題 22）、_rand_graph／_components（習題 25）、
  _ex29_maps（習題 29 的 f₀ 與 F）、_octa_faces_containing（八面體的面測試）。
"""
import itertools
import math
import random
from fractions import Fraction

import numpy as np

from .core import PALETTE, demo, load

AC = load("at_cells")

SECTIONS = [
    ("0.1", "Homotopy and Homotopy Type（pp. 1–4）"),
    ("0.2", "Cell Complexes（pp. 5–8）"),
    ("0.3", "Operations on Spaces（pp. 8–10）"),
    ("0.4", "Two Criteria for Homotopy Equivalence（pp. 10–14）"),
    ("0.5", "The Homotopy Extension Property（pp. 14–17）"),
    ("0.E", "Exercises（pp. 18–20）"),
]

TAU = 2 * math.pi
GRAPHS = {"THETA": AC.THETA, "EIGHT": AC.EIGHT, "GLASSES": AC.GLASSES, "PENTA": AC.PENTA, "K4": AC.K4}
# 五個標準邊字：(邊字, 中文名, χ, 可定向)
STANDARD_WORDS = (("a a^-1", "球面", 2, True), ("a b a^-1 b^-1", "環面", 0, True), ("a a", "射影平面", 1, False),
                  ("a b a b^-1", "Klein 瓶", 0, False), ("b a c a", "Möbius 帶", 0, False))
HOLES = dict(A=1, B=2, C=0, D=1, O=1, P=1, Q=1, R=1, X=0)          # 一般認知的洞數（B 兩個）


# ---------------------------------------------------------------- 小工具（計算）
def _graph(g):
    """"PENTA"、"K4"、"THETA"… → AC 的 Graph；Graph 物件原樣回傳。"""
    return GRAPHS[g.upper()] if isinstance(g, str) else g


def _lin(*terms):
    """Σ aᵢ·Xᵢ 的胞腔數（逐維整係數相加減；子複形的聯集 A ∪ B = A + B − A∩B 用它寫）。"""
    n = max(len(X.c) for _, X in terms)
    out = [0] * n
    for a, X in terms:
        for k, v in enumerate(X.c):
            out[k] += a * v
    return AC.Cells(*out)


def _rand_cells(rng, dmax=3, cmax=4):
    """隨機的胞腔數 (c0 ≥ 1, c1, …)：有 0 胞腔，楔和、粉碎積才有基點。"""
    return AC.Cells(rng.randint(1, cmax), *[rng.randint(0, cmax) for _ in range(rng.randint(0, dmax))])


def _crossings(A, B, eps=1e-9) -> int:
    """線段 A[i] → B[i] 兩兩之間「真正相交」（交點在兩條線段內部）的對數。解 A_i + λd_i = A_j + μd_j（Cramer 公式），
    0 < λ, μ < 1 才算；只碰到端點、平行（含共線相接）不算。與 AC 內部用的方向判別式是不同的算法。"""
    A, B = np.asarray(A, float), np.asarray(B, float)
    D = B - A
    den = D[:, None, 0] * D[None, :, 1] - D[:, None, 1] * D[None, :, 0]          # d_i × d_j
    W = A[None, :, :] - A[:, None, :]                                            # A_j − A_i
    num_l = W[..., 0] * D[None, :, 1] - W[..., 1] * D[None, :, 0]                  # W × d_j
    num_m = W[..., 0] * D[:, None, 1] - W[..., 1] * D[:, None, 0]                  # W × d_i
    ok = np.abs(den) > 1e-14
    with np.errstate(divide="ignore", invalid="ignore"):
        lam = np.where(ok, num_l / np.where(ok, den, 1.0), -1.0)
        mu = np.where(ok, num_m / np.where(ok, den, 1.0), -1.0)
    hit = ok & (lam > eps) & (lam < 1 - eps) & (mu > eps) & (mu < 1 - eps)
    return int(np.triu(hit, 1).sum())


def _shoelace(poly) -> float:
    """閉多邊形（不重複首點）的有號面積，逆時針為正（鞋帶公式）。"""
    x, y = np.asarray(poly, float).T
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _dense(strokes, h=0.002) -> np.ndarray:
    """折線（細字母的筆畫）每隔約 h 取一點。"""
    pts = []
    for s in strokes:
        s = np.asarray(s, float)
        for p, q in zip(s[:-1], s[1:]):
            n = max(2, int(math.ceil(float(np.linalg.norm(q - p)) / h)) + 1)
            pts.append(np.linspace(p, q, n))
    return np.vstack(pts)


def _min_dist(X, Y, chunk=128) -> np.ndarray:
    """X 每一點到點集 Y 的最小距離（分塊算）。"""
    X = np.atleast_2d(np.asarray(X, float))
    out = [np.linalg.norm(X[i:i + chunk, None, :] - Y[None, :, :], axis=-1).min(1) for i in range(0, len(X), chunk)]
    return np.concatenate(out)


def _rot(a) -> np.ndarray:
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s], [s, c]])


def _components(G) -> list:
    """圖的分支（頂點清單），自己做的廣度優先（與 AC 的聯集–查找不同）。"""
    adj = {v: set() for v in range(G.V)}
    for a, b in G.edges:
        adj[a].add(b)
        adj[b].add(a)
    seen, comps = set(), []
    for r in range(G.V):
        if r in seen:
            continue
        comp, queue = [], [r]
        seen.add(r)
        while queue:
            v = queue.pop(0)
            comp.append(v)
            for u in sorted(adj[v]):
                if u not in seen:
                    seen.add(u)
                    queue.append(u)
        comps.append(sorted(comp))
    return comps


def _strip_retract(x, t, a, b):
    """格子 [a, b] × I 上 Prop 0.16 的徑向投影（[a, b] 線性對到 [−1, 1] 再用 AC.radial_retract）：
    [a, b] × I → [a, b] × {0} ∪ {a, b} × I。"""
    c, h = (a + b) / 2, (b - a) / 2
    u, s = AC.radial_retract((x - c) / h, t)
    return c + h * float(u[0]), float(s)


def _ex13_r0(z, t):
    """習題 13 的第一個形變收縮（環 1 ≤ |z| ≤ 2 → 單位圓 A）：沿半徑直走。"""
    r = np.abs(z)
    return ((1 - t) * r + t) * z / r


def _ex13_r1(z, t, c=2.0):
    """第二個形變收縮：半徑照樣縮，同時轉 c·t·(|z| − 1) 弧度（單位圓上轉 0，所以 A 不動）。"""
    r = np.abs(z)
    return ((1 - t) * r + t) * np.exp(1j * (np.angle(z) + c * t * (r - 1)))


def _ex13_family(z, s, t, c=2.0):
    """把 r⁰ 連到 r¹ 的一族 r^s_t：s ∈ [0, ½] 走 G^σ_t = r⁰_t ∘ r¹_{σt}（σ = 2s；r⁰ → r⁰∘r¹），
    s ∈ [½, 1] 走 H^σ_t = r⁰_{(1−σ)t} ∘ r¹_t（σ = 2s − 1；r⁰∘r¹ → r¹）。"""
    if s <= 0.5:
        return _ex13_r0(_ex13_r1(z, 2 * s * t, c), t)
    return _ex13_r0(_ex13_r1(z, t, c), (2 - 2 * s) * t)


def _subcomplexes_by_structure(N) -> set:
    """習題 15 的答案照結構列：∅，以及每個 m ≤ N 的 Dᵐ₊ = Sᵐ⁻¹ ∪ eᵐ₊、Dᵐ₋ = Sᵐ⁻¹ ∪ eᵐ₋、Sᵐ（胞腔記成 (維, ±1)）。"""
    def S(m):
        return frozenset((k, sg) for k in range(m + 1) for sg in (1, -1))
    out = {frozenset()}
    for m in range(N + 1):
        out |= {S(m - 1) | {(m, 1)}, S(m - 1) | {(m, -1)}, S(m)}
    return out


def _sinf_path(x, t):
    """習題 16：S^∞ 縮成一點的兩段直線同倫（x 是有限的單位向量，最後一格是 0 好讓位移不丟座標）。
    t ∈ [0, ½]：y = (1−τ)x + τ·Sx（τ = 2t，Sx 是右移一格）；t ∈ [½, 1]：y = (1−τ)·Sx + τ·e₁（τ = 2t − 1）。回傳 (y, y/|y|)。"""
    x = np.asarray(x, float)
    Sx = np.r_[0.0, x[:-1]]
    if t <= 0.5:
        tau = 2 * t
        y = (1 - tau) * x + tau * Sx
    else:
        tau = 2 * t - 1
        e1 = np.zeros_like(x)
        e1[0] = 1.0
        y = (1 - tau) * Sx + tau * e1
    return y, y / np.linalg.norm(y)


def _ex19_cells(n, layout="latitude"):
    """習題 19：S² 上 n 個圓的胞腔（S² 部分），再加沿每個圓黏的 n 塊 2 胞腔。回傳 (S² 部分, 全部)。
    latitude：n 個互不相交的緯圓（各 1 點 1 邊）＋ n−1 個環帶各切一刀，面 = 兩頂帽 + n−1 環帶；
    meridian：n 個過兩極的大圓，2 點、2n 條半經線、2n 塊月牙。"""
    if n == 0:
        base = AC.Cells(1, 0, 1)
    elif layout == "latitude":
        base = AC.Cells(n, 2 * n - 1, n + 1)
    else:
        base = AC.Cells(2, 2 * n, 2 * n)
    return base, base + AC.Cells(0, 0, n)


def _sphere_config(k, extra, rng) -> list:
    """習題 21：k 顆球（0…k−1）的交點配置。每個交點是 ≥ 2 顆球的集合，任兩顆球至多共用一點。
    逐顆加入（接到某個舊交點、或與某顆舊球新開一個交點）保證連通；再隨機加 extra 個交點（不違反「至多一點」）造出圈。"""
    points: list = []
    for j in range(1, k):
        if points and rng.random() < 0.4:
            rng.choice(points).add(j)                    # j 是新的球，與誰都還沒有交點
        else:
            points.append({rng.randrange(j), j})
    tries = 0
    while extra > 0 and tries < 500 and k >= 2:
        tries += 1
        S = set(rng.sample(range(k), min(k, 2 if rng.random() < 0.7 else 3)))
        if all(len(S & P) <= 1 for P in points):
            points.append(S)
            extra -= 1
    return [frozenset(P) for P in points]


def _sphere_union_cells(k, points):
    """每顆球：p 個交點當 0 胞腔、連起它們的 p − 1 條弧（一棵樹）、其餘一塊 2 胞腔；交點由各球共用。"""
    if k == 1:
        return AC.Cells(1, 0, 1)
    p = [sum(i in P for P in points) for i in range(k)]
    return AC.Cells(len(points), sum(x - 1 for x in p), k)


def _incidence_graph(k, points):
    """球–交點的二部圖：頂點 0…k−1 是球、k… 是交點，球 i 經過交點 P 就連一條邊。"""
    edges = [(i, k + j) for j, P in enumerate(points) for i in sorted(P)]
    return AC.Graph(k + len(points), edges)


def _revolution_cells(G, axis):
    """習題 22：圖 G 繞邊線旋轉（axis 是在邊線上的頂點）。每個頂點 → 一個 0 胞腔；邊線外的頂點再加它掃出的圓（1 胞腔）；
    每條邊 → 角度 0 那一份（1 胞腔）＋掃出的曲面沿它切開（2 胞腔）。"""
    off = sum(1 for v in range(G.V) if v not in axis)
    return AC.Cells(G.V, off + G.E, G.E)


def _rand_graph(rng, nmax=8, cmax=3):
    """隨機的有限圖（可有圈、重邊）：c 個分支，各先連一棵隨機樹再加 0–3 條隨機邊。回傳 (Graph, c)；pos 供畫圖。"""
    n = rng.randint(2, nmax)
    c = rng.randint(1, min(cmax, n))
    comp = list(range(c)) + [rng.randrange(c) for _ in range(n - c)]
    rng.shuffle(comp)
    edges, pos = [], np.zeros((n, 2))
    for a in range(c):
        vs = [v for v in range(n) if comp[v] == a]
        for j, v in enumerate(vs):
            ang = TAU * j / len(vs) + 0.3
            pos[v] = (2.6 * a + (0.8 * math.cos(ang) if len(vs) > 1 else 0), 0.8 * math.sin(ang) if len(vs) > 1 else 0)
        for j in range(1, len(vs)):
            edges.append((vs[rng.randrange(j)], vs[j]))
        for _ in range(rng.randint(0, 3)):
            edges.append((rng.choice(vs), rng.choice(vs)))
    return AC.Graph(n, edges, pos=pos), c


def _ex29_maps(rot=math.pi / 3):
    """習題 29 的例子：f₀ = D² ↪ ℝ²（包含），F(y, s) = (1 + s)·R(rot·s)·y（∂D² 上一邊轉一邊放大），F(y, 0) = y = f₀(y)。"""
    def f0(y):
        return np.asarray(y, float)

    def F(y, s):
        return (1 + s) * (_rot(rot * s) @ np.asarray(y, float))
    return f0, F


def _octa_faces_containing(p) -> int:
    """點 p 落在 S⁰*S⁰*S⁰（八面體 AC.OCTA_FACES）的幾個面上：解 p = a·v_i + b·v_j + c·v_k，a, b, c ≥ 0 就算。"""
    cnt = 0
    for f in AC.OCTA_FACES:
        M = np.column_stack([AC.OCTA_VERTS[i] for i in f])
        bary = np.linalg.solve(M, p)
        cnt += bool(np.all(bary >= -1e-12))
    return cnt


# ---------------------------------------------------------------- 小工具（畫圖）
def _ax3d(fig, pos=111, elev=22, azim=-60):
    ax = fig.add_subplot(pos, projection="3d")
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    return ax


def _equal3d(ax, P):
    P = np.asarray(P, float).reshape(-1, 3)
    c, r = (P.max(0) + P.min(0)) / 2, float((P.max(0) - P.min(0)).max()) / 2
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1))


def _circle(ax, c, r, n=121, **kw):
    th = np.linspace(0, TAU, n)
    ax.plot(c[0] + r * np.cos(th), c[1] + r * np.sin(th), **kw)


def _clean(ax):
    ax.set_aspect("equal")
    ax.axis("off")


def _draw_graph(ax, G, pos=None, hl=(), hl_color=None, base="0.55", lw=1.6, loop_r=None):
    """畫圖（重邊畫成不同彎度的曲線、圈畫成小圓）；hl 裡的邊加粗上色。"""
    pos = np.asarray(G.pos if pos is None else pos, float)
    cen = pos.mean(0)
    ext = float(np.ptp(pos, axis=0).max()) if len(pos) > 1 else 0.0
    rl = loop_r if loop_r is not None else (0.22 * ext if ext > 0 else 0.5)
    nloop: dict = {}
    for a, b in G.edges:
        if a == b:
            nloop[a] = nloop.get(a, 0) + 1
    seen, hl = {}, set(hl)
    for i, (a, b) in enumerate(G.edges):
        key = (min(a, b), max(a, b))
        j = seen.get(key, 0)
        seen[key] = j + 1
        if a == b:
            dv = pos[a] - cen
            ang0 = math.atan2(dv[1], dv[0]) if np.linalg.norm(dv) > 1e-9 else 0.0
            L = nloop[a]
            spread = (TAU / L if ext == 0 else min(1.0, TAU / L)) if L > 1 else 0.0
            ang = ang0 + (j - (L - 1) / 2) * spread
            u = np.array([math.cos(ang), math.sin(ang)])
            v = np.array([-u[1], u[0]])
            s = np.linspace(0, TAU, 60)[:, None]
            P = pos[a] + rl * (1 - np.cos(s)) * (u + 0.4 * np.sin(s) * v)       # 花瓣：沿軸離開頂點（張角 ≤ atan 0.4），不互相重疊
        else:
            bend = (0.0, 0.35, -0.35, 0.7, -0.7)[j % 5]
            p, q = pos[a], pos[b]
            c = (p + q) / 2 + bend * np.array([-(q - p)[1], (q - p)[0]])
            s = np.linspace(0, 1, 40)[:, None]
            P = (1 - s) ** 2 * p + 2 * s * (1 - s) * c + s ** 2 * q
        on = i in hl
        ax.plot(*P.T, color=(hl_color or PALETTE[1]) if on else base, lw=3.2 if on else lw, zorder=2)
    ax.scatter(*pos.T, s=30, color="k", zorder=4)


def _poly_corners(k, r=1.0):
    """正 k 邊形的角（逆時針；第 0 條邊在底下、水平）。"""
    th = -math.pi / 2 - math.pi / k + TAU * np.arange(k) / k
    return np.c_[r * np.cos(th), r * np.sin(th)], th


def _draw_word(ax, word, classes=None):
    """邊字畫成多邊形：角 i 是第 i 條邊的起點（逆時針），箭頭是黏合方向，同字母同色，角的顏色是頂點類（k = 2 畫成兩條弧）。"""
    w = AC.parse_word(word)
    k = len(w)
    C, th = _poly_corners(k)
    lcol = {x: PALETTE[i % len(PALETTE)] for i, x in enumerate(sorted({x for x, _ in w}))}
    for i, (x, e) in enumerate(w):
        if k == 2:
            a = np.linspace(th[i], th[i] + math.pi, 41)
            P = np.c_[np.cos(a), np.sin(a)]
        else:
            P = np.linspace(C[i], C[(i + 1) % k], 41)
        ax.plot(*P.T, color=lcol[x], lw=2)
        m, dv = P[20], P[22] - P[18]
        dv = dv / np.linalg.norm(dv) * (1 if e > 0 else -1)
        ax.annotate("", xy=m + 0.07 * dv, xytext=m - 0.07 * dv, arrowprops=dict(arrowstyle="-|>", color=lcol[x], lw=1.4))
        out = m / max(float(np.linalg.norm(m)), 1e-9)
        ax.text(*(m + 0.2 * out), f"${AC.letter_tex(x)}$", ha="center", va="center", fontsize=10, color=lcol[x])
    for j, cl in enumerate(classes or []):
        for c in cl:
            ax.plot(*C[c], "o", ms=7, color=PALETTE[(j + 6) % len(PALETTE)], zorder=5)
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    _clean(ax)


# =============================================================================
# 0.1 Homotopy and Homotopy Type
# =============================================================================
@demo("0.1", "粗字母形變收縮到細字母", pages="pp. 1–2")
def letter_retraction(d, ch="A", t=0.5):
    strokes, w = AC.LETTER_STROKES[ch], AC.LETTER_W
    B, P = AC.letter_fibres(strokes, w)
    Ft = np.array([AC.retract(strokes, b, t) for b in B])
    d0 = np.array([AC.nearest_on_strokes(strokes, b)[1] for b in B])
    dt = np.array([AC.nearest_on_strokes(strokes, x)[1] for x in Ft])
    Dn = _dense(strokes)
    d_dense = _min_dist(B, Dn)
    fix = Dn[:: max(1, len(Dn) // 60)]
    fix_err = max(float(np.linalg.norm(AC.retract(strokes, p, t) - p)) for p in fix)
    d.value("纖維數", len(B))
    d.value("半寬 w", w)
    d.value("t 時的距離 (1−t)w", (1 - t) * w)
    d.value("外緣樣本點 B", B)
    d.value("終點 π(B)", P)
    d.value("f_t(B)", Ft)
    d.say(f"粗字母 {ch}＝到細字母（{len(strokes)} 筆）距離 ≤ w = {w} 的點；外緣取 {len(B)} 個最近點唯一的樣本點 x。")
    d.say("每個 x 沿線段等速滑到最近點 π(x)：f_t(x) = (1−t)x + tπ(x)；f₀ 是恆等、f₁ 落在細字母上、細字母上的點不動 —— 形變收縮。")
    d.say(f"t = {t}：f_t(x) 的最近點仍是 π(x)，距離從 w 變成 (1−t)w = {(1 - t) * w:.4f}；各點走各自的線段，纖維互不相交。")
    d.check("外緣樣本點到細字母的距離都是 w", float(np.max(np.abs(d0 - w))), 0.0)
    d.check(f"d(f_t(x)) = (1−t)·d(x)（{len(B)} 點，精確最近點）", float(np.max(np.abs(dt - (1 - t) * d0))), 0.0)
    d.check("細字母上的點不動（f_t(p) = p，60 點）", fix_err, 0.0)
    d.check(f"第二種算法：細字母密集取樣（{len(Dn)} 點）量的最小距離 ≈ w", float(np.max(np.abs(d_dense - w))), 0.0, tol=1e-4)
    d.check("第二種算法：纖維兩兩不相交（真正相交的對數，Cramer 公式）", _crossings(B, P), 0)
    if ch == "A":
        a = AC.A001_SAMPLE
        d.check("A001 的樣本點：距離 w，t = 1/2 時 w/2",
                (AC.nearest_on_strokes(strokes, a)[1], AC.nearest_on_strokes(strokes, AC.retract(strokes, a, 0.5))[1]), (w, w / 2))

    @d.plot(size=(5.6, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        for b, p in zip(B, P):
            ax.plot([b[0], p[0]], [b[1], p[1]], color=PALETTE[0], lw=0.7, alpha=0.6)
        for s in strokes:
            ax.plot(*np.asarray(s).T, color="k", lw=2.5, solid_capstyle="round")
        ax.scatter(*B.T, s=9, color=PALETTE[0], label="外緣 x（t = 0）", zorder=3)
        ax.scatter(*Ft.T, s=9, color=PALETTE[1], label=f"$f_t(x)$，t = {t}", zorder=3)
        ax.set_aspect("equal")
        ax.legend(loc="lower center", ncol=2)
        ax.set_title(f"粗 {ch} → 細 {ch}：{len(B)} 條纖維，距離 (1−t)w")


@demo("0.1", "Möbius 帶形變收縮到中心圓", pages="p. 2")
def mobius_core(d, w=0.5, t=0.6, R=1.6):
    vs, us = np.linspace(-w, w, 21), np.linspace(0, TAU, 73)
    gap = max(float(np.linalg.norm(AC.mobius_point(0.0, v, R) - AC.mobius_point(TAU, -v, R))) for v in vs)
    gap_t = max(float(np.linalg.norm(AC.mobius_point(0.0, (1 - t) * v, R) - AC.mobius_point(TAU, -(1 - t) * v, R))) for v in vs)
    width = max(abs(float(np.linalg.norm(AC.mobius_point(u, (1 - t) * w, R) - AC.mobius_point(u, 0.0, R))) - (1 - t) * w) for u in us)
    core = max(abs(float(np.linalg.norm(AC.mobius_point(u, 0.0, R))) - R) for u in us)
    S = AC.polygon_surface("b a c a")
    d.value("寬度 w → (1−t)w", (w, (1 - t) * w))
    d.value("(V, E, F)", (S["V"], S["E"], S["F"]))
    d.value("χ", S["chi"])
    d.say("Möbius 帶 = 長方形 [0, 2π] × [−w, w] 把左右兩邊反向黏起來：(0, v) ~ (2π, −v)。")
    d.say(f"形變收縮 f_t(u, v) = (u, (1−t)v)：與黏合相容；寬度 w = {w} → (1−t)w = {(1 - t) * w:.3f}，t = 1 落在中心圓 v = 0（半徑 R = {R}）。")
    d.say("胞腔：邊字 b a c a（a 黏兩次；b、c 只出現一次，是邊界）→ 2 個頂點、3 條邊、1 塊 2 胞腔，χ = 0 = χ(S¹)。")
    d.check("(0, v) 與 (2π, −v) 是同一點（21 個 v）", gap, 0.0)
    d.check("f_t 與黏合相容：(0, (1−t)v) ~ (2π, −(1−t)v)", gap_t, 0.0)
    d.check("寬度縮小：f_t(u, w) 到中心圓的距離 = (1−t)w（73 個 u）", width, 0.0)
    d.check("中心圓的半徑是 R", core, 0.0)
    d.check("第二種算法：邊字 b a c a 的 (V, E, F) = (2, 3, 1)", (S["V"], S["E"], S["F"]), (2, 3, 1))
    d.check("χ = 0 = χ(S¹)；名稱 Möbius 帶、1 條邊界", (S["chi"], S["zh"], S["boundary"]), (AC.sphere(1).chi, "Möbius 帶", 1))

    @d.plot(size=(6.4, 4.4))
    def _(fig):
        ax = _ax3d(fig, elev=35)
        U, V = np.meshgrid(np.linspace(0, TAU, 61), np.linspace(-1, 1, 7))
        allp = []
        for tt, al, col in ((0.0, 0.25, PALETTE[0]), (t, 0.8, PALETTE[2])):
            Pm = np.array([[AC.mobius_point(u, (1 - tt) * w * v, R) for u, v in zip(ru, rv)] for ru, rv in zip(U, V)])
            ax.plot_surface(Pm[..., 0], Pm[..., 1], Pm[..., 2], color=col, alpha=al, linewidth=0)
            allp.append(Pm.reshape(-1, 3))
        C = np.array([AC.mobius_point(u, 0.0, R) for u in np.linspace(0, TAU, 121)])
        ax.plot(*C.T, color="k", lw=2)
        _equal3d(ax, np.vstack(allp))
        ax.set_title(f"t = 0（淡）與 t = {t}：寬度 w → (1−t)w，收到中心圓（黑）")


@demo("0.1", "兩洞圓盤沿纖維縮到三種圖", pages="pp. 2–3")
def two_hole_disk(d, kind="all"):
    kinds = ("theta", "eight", "glasses") if kind == "all" else (kind,)
    graphs = dict(theta=AC.THETA, eight=AC.EIGHT, glasses=AC.GLASSES)
    zh = dict(theta="θ 圖", eight="8 字", glasses="眼鏡")
    a, R, h = (AC.TWO_HOLE[k] for k in ("a", "R", "h"))
    res = {}
    for k in kinds:
        F = AC.two_hole_fibres(k)
        A0 = np.vstack([F["outer"]] + F["holes"])
        A1 = np.vstack([F["outer_img"]] + F["holes_img"])
        res[k] = dict(F=F, A0=A0, A1=A1, dist=max(AC.nearest_on_strokes(F["graph"], p)[1] for p in A1), cross=_crossings(A0, A1))
    Fd = AC.two_hole_fibres(kinds[0], n_outer=1600, n_hole=800)
    area = _shoelace(Fd["outer"]) - sum(abs(_shoelace(q)) for q in Fd["holes"])
    exact = 4 * a * R + math.pi * R ** 2 - 2 * math.pi * h ** 2
    X = AC.two_hole_disk()
    nf = len(res[kinds[0]]["A0"])
    d.value("纖維數（每種圖）", nf)
    d.value("終點到圖的最大距離", {k: r["dist"] for k, r in res.items()})
    d.value("面積", area)
    d.say(f"同一個兩洞圓盤（跑道形外框 a = {a}、R = {R}，兩個半徑 h = {h} 的洞）沿直線纖維縮到三種圖：外框按弧長比例對到圖的外圍，洞沿射線投到包圍它的圈。")
    d.say("三種圖都是這個圓盤的形變收縮，所以彼此同倫等價（但沒有一個是另一個的形變收縮）。")
    d.say(f"胞腔：兩洞圓盤 (3, 5, 1)，χ = {X.chi}；三種圖的 V − E 都是 −1。")
    d.check(f"終點都在圖上（{nf} 條纖維的終點到圖的最大距離 < 10⁻³）", max(r["dist"] for r in res.values()), 0.0, tol=1e-3)
    d.check("纖維兩兩不相交（真正相交 0 對）", [r["cross"] for r in res.values()], [0] * len(kinds))
    d.check("第二種算法：面積（鞋帶公式，1600 ＋ 2×800 點）＝ 跑道公式 4aR + πR² − 2πh²", area, exact, tol=1e-3)
    d.check("χ：兩洞圓盤 (3, 5, 1) 的 χ ＝ 各圖的 V − E", [X.chi] * len(kinds), [graphs[k].chi for k in kinds])

    @d.plot(size=(4.0 * len(kinds), 3.2))
    def _(fig):
        for j, k in enumerate(kinds):
            ax = fig.add_subplot(1, len(kinds), j + 1)
            r, F = res[k], res[k]["F"]
            for p, q in zip(r["A0"], r["A1"]):
                ax.plot([p[0], q[0]], [p[1], q[1]], color=PALETTE[0], lw=0.6, alpha=0.7)
            for poly in [F["outer"]] + F["holes"]:
                ax.plot(*np.vstack([poly, poly[:1]]).T, color="0.45", lw=1)
            for g in F["graph"]:
                ax.plot(*np.asarray(g).T, color="k", lw=2.2)
            ax.scatter(*np.asarray(F["verts"]).T, color=PALETTE[1], s=25, zorder=4)
            _clean(ax)
            ax.set_title(f"{zh[k]}：V − E = {graphs[k].chi}")


@demo("0.1", "端點固定的直線同倫（相對 {0, 1}）", pages="p. 3")
def line_homotopy_rel_ends(d, nt=11):
    f0, f1 = AC.A002_F0, AC.A002_F1
    H = AC.line_homotopy(f0, f1)
    ts, ss = np.linspace(0, 1, nt), np.linspace(0, 1, 41)
    e0 = max(float(np.linalg.norm(H(0.0, t) - f0(0.0))) for t in ts)
    e1 = max(float(np.linalg.norm(H(1.0, t) - f0(1.0))) for t in ts)
    ends = max(float(np.linalg.norm(H(s, 0.0) - f0(s)) + np.linalg.norm(H(s, 1.0) - f1(s))) for s in ss)
    mid = np.array([H(0.5, t)[1] for t in ts])
    d.value("t", ts)
    d.value("中點的 y", mid)
    d.say("f₀(s) = (3s, sin πs)、f₁(s) = (3s, −0.8 sin πs)：兩條端點相同的路徑 I → ℝ²。")
    d.say("直線同倫 f_t = (1−t)f₀ + tf₁：每一點沿直線走；端點 s = 0、1 對所有 t 不動 —— 相對 {0, 1} 的同倫。")
    d.check(f"端點在 {nt} 個 t 都不動：f_t(0) = (0, 0)", e0, 0.0)
    d.check("f_t(1) = (3, 0)", e1, 0.0)
    d.check("t = 0 是 f₀、t = 1 是 f₁（41 個 s）", ends, 0.0)
    d.check("第二種算法：中點 y = 1 − 1.8t（閉式）", mid, 1 - 1.8 * ts)

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        import matplotlib.cm as cm
        for t in ts:
            P = np.array([H(s, t) for s in ss])
            ax.plot(*P.T, color=cm.viridis(t), lw=1.4)
        ax.plot([1.5] * nt, mid, "o", color="k", ms=3, label="中點 y = 1 − 1.8t")
        ax.plot([0, 3], [0, 0], "s", color=PALETTE[1], ms=7, label="端點（不動）")
        ax.legend(loc="upper right")
        ax.set_title(f"$f_t=(1-t)f_0+tf_1$，t = 0 … 1（{nt} 條）")


@demo("0.1", "九個字母的洞數（圖的圈秩）", pages="p. 3")
def letter_holes(d, letters="ABCDOPQRX"):
    rows = {}
    for ch in letters:
        G = AC.letter_graph(ch)
        nv, loops = G.collapse(G.spanning_tree("bfs"))
        rows[ch] = dict(V=G.V, E=G.E, comp=G.components(), formula=G.E - G.V + 1, nv=nv, loops=loops)
    holes = {ch: r["formula"] for ch, r in rows.items()}
    d.value("洞數", holes)
    d.say("細字母當成圖（筆畫端點是頂點、筆畫是邊）：連通圖 ≃ ⋁ₘS¹，m = E − V + 1（壓掉生成樹剩 m 個圈）。")
    d.say("、".join(f"{ch}：V = {r['V']}、E = {r['E']} → {r['formula']}" for ch, r in rows.items()))
    d.say("書上（p. 3）：有洞的字母 A、B、D、O、P、Q、R 不會形變收縮到一點（第 1 章用基本群證明）。")
    d.check("每個字母都連通", [r["comp"] for r in rows.values()], [1] * len(rows))
    d.check("E − V + 1 ＝ 一般認知的洞數（B 有 2 個）", [holes[c] for c in letters], [HOLES[c] for c in letters])
    d.check("第二種算法：壓掉 BFS 生成樹後剩 1 個頂點、圈數 = E − V + 1",
            [(r["nv"], r["loops"]) for r in rows.values()], [(1, r["formula"]) for r in rows.values()])
    d.check("有洞的字母 ＝ 書上的 ABDOPQR", "".join(c for c in letters if holes[c] > 0),
            "".join(c for c in letters if c in AC.LETTER_HOLES_BOOK))

    @d.plot(size=(6.0, 6.2))
    def _(fig):
        cols = 3
        for j, ch in enumerate(letters):
            ax = fig.add_subplot(math.ceil(len(letters) / cols), cols, j + 1)
            for s in AC.LETTER_STROKES[ch]:
                ax.plot(*np.asarray(s).T, color="k" if holes[ch] == 0 else PALETTE[0], lw=2.5)
            ax.scatter(*AC.letter_graph(ch).pos.T, s=14, color=PALETTE[1], zorder=3)
            ax.set_title(f"{ch}：E − V + 1 = {holes[ch]}", fontsize=9)
            ax.set_xlim(-1.2, 1.2)
            ax.set_ylim(-1.3, 1.3)
            _clean(ax)


@demo("0.1", "兩房屋子的歐拉示性數", pages="pp. 4, 6")
def house_euler(d):
    H, D3, pt = AC.house_two_rooms(), AC.disk(3), AC.point()
    d.value("胞腔", H.c)
    d.value("χ", H.chi)
    d.say("兩房屋子（三層有洞的板＋兩條隧道＋兩面支撐牆）：書上數的胞腔 29 個 0 維、51 個 1 維、23 個 2 維（例 0.2；程式不重算分法）。")
    d.say("它的 ε 鄰域同胚於 D³、又是邊界的映射柱 ⇒ 屋子 ≃ D³ ≃ 點；χ 是同倫不變量（Thm 2.44），所以必須是 1。")
    d.check("29 − 51 + 23 = 1", H.chi, 1)
    d.check("交錯和的字串", H.chi_tex(), "29-51+23")
    d.check("第二種算法：χ(D³) ＝ χ(1, 0, 1, 1) ＝ 1（D³ = S² ∪ e³）", (str(D3), D3.chi), ("(1, 0, 1, 1)", H.chi))
    d.check("χ(點) = 1", pt.chi, H.chi)

    @d.plot(size=(6.0, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        dims = np.arange(4)
        for j, (X, lab) in enumerate(((H, "兩房屋子"), (D3, "$D^3$"), (pt, "點"))):
            xs = dims + (j - 1) * 0.27
            ax.bar(xs, [X[k] for k in dims], width=0.27, color=PALETTE[j], label=f"{lab}：χ = {X.chi}")
            for x_, k in zip(xs, dims):
                if X[k]:
                    ax.text(x_, X[k] + 0.6, str(X[k]), ha="center", fontsize=8)
        ax.set_xticks(dims, [f"{k} 維" for k in dims])
        ax.set_ylabel("胞腔數")
        ax.legend()
        ax.set_title("29 − 51 + 23 = 1 = χ(D³) = χ(點)")


# =============================================================================
# 0.2 Cell Complexes
# =============================================================================
@demo("0.2", "多邊形的邊字 → 頂點類、χ、可定向、名稱", pages="p. 5")
def polygon_word(d, word="a b a^-1 b^-1"):
    S = AC.polygon_surface(word)
    uf, tr = AC.vertex_classes(word, "uf"), AC.vertex_classes(word, "trace")
    table = [(wd, AC.polygon_surface(wd)) for wd, *_ in STANDARD_WORDS]
    d.value("(V, E, F)", (S["V"], S["E"], S["F"]))
    d.value("χ", S["chi"])
    d.value("名稱", S["zh"])
    d.value("頂點類", uf)
    d.say(f"邊字 {AC.word_str(word)}：多邊形 {len(S['word'])} 條邊、{S['E']} 個字母；同字母的兩條邊照箭頭黏（尾黏尾、頭黏頭）。")
    d.say(f"角黏成 {S['V']} 類 {uf} ⇒ V = {S['V']}、E = {S['E']}、F = 1、χ = {S['chi']}；"
          f"{'可定向' if S['orientable'] else '不可定向'}、邊界 {S['boundary']} 條 ⇒ {S['zh']}。")
    d.say("頂點類兩種算：聯集–查找（每對同字母的邊把尾黏尾、頭黏頭）與半邊追蹤（交替走「同一角的另一條邊」與「黏到的對應端點」）。")
    d.check("聯集–查找：V − E + F = χ", S["V"] - S["E"] + S["F"], S["chi"])
    d.check("第二種算法：半邊追蹤的頂點類 ＝ 聯集–查找", str(tr), str(uf))
    d.check("五個標準邊字兩法也一致", [str(AC.vertex_classes(wd, "trace")) for wd, _ in table], [str(s["classes"]) for _, s in table])
    d.check("名稱與 χ 一致（S² 2、T² 0、ℝP² 1、K 0、Möbius 帶 0）", [(s["zh"], s["chi"]) for _, s in table],
            [(z, c) for _, z, c, _ in STANDARD_WORDS])
    d.check("可定向 ⟺ 每個字母以相反指數出現（邊界字母不算）", [s["orientable"] for _, s in table], [o for *_, o in STANDARD_WORDS])

    @d.plot(size=(7.6, 5.2))
    def _(fig):
        for j, (wd, s) in enumerate([(word, S)] + table):
            ax = fig.add_subplot(2, 3, j + 1)
            _draw_word(ax, wd, s["classes"])
            ax.set_title(f"{AC.word_str(wd)}\n{s['zh']}，V = {s['V']}，χ = {s['chi']}", fontsize=9)


@demo("0.2", "4g 邊形黏成虧格 g 的可定向曲面 M_g", pages="p. 5")
def surface_Mg(d, g=2):
    w = AC.surface_word(g)
    S = AC.polygon_surface(w)
    k = 4 * g
    C, _ = _poly_corners(k)
    ang = 0.0
    for i in range(k):
        u, v = C[i - 1] - C[i], C[(i + 1) % k] - C[i]
        ang += math.acos(float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))))
    d.value("邊字", AC.word_str(w))
    d.value("χ", S["chi"])
    d.value("一點周圍的角度和 / π", ang / math.pi)
    d.say(f"M_{g} = 4g = {k} 邊形，邊字 {AC.word_str(w)}；同字母的邊以相反方向黏（可定向）。")
    d.say(f"全部 {k} 個角黏成一點 ⇒ 胞腔 (1, 2g, 1) = (1, {2 * g}, 1)，χ = 2 − 2g = {2 - 2 * g}。")
    d.say(f"（本講義補充）那一點周圍是 {k} 個內角拼起來，角度和 (4g − 2)π = {4 * g - 2}π；g ≥ 2 時超過 2π，所以 M_g 不能用平直的正多邊形拼。")
    d.check("V = 1：4g 個角黏成同一點", S["V"], 1)
    d.check("那一類含全部 4g 個角（聯集–查找、半邊追蹤）", (str(S["classes"]), str(AC.vertex_classes(w, "trace"))),
            (str([list(range(k))]),) * 2)
    d.check("χ = 2 − 2g、可定向、虧格 g", (S["chi"], S["orientable"], S["genus"]), (2 - 2 * g, True, g))
    d.check("第二種算法：AC.surface(g) 的胞腔 (1, 2g, 1) 給同一個 χ", AC.surface(g).chi, S["chi"])
    d.check("（本講義補充）一點周圍的角度和 ＝ 正 4g 邊形內角和 (4g − 2)π（由頂點座標算）", ang, (4 * g - 2) * math.pi)

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        _draw_word(ax, w, S["classes"])
        ax.set_title(f"$M_{{{g}}}$：{k} 個角 → 1 點，χ = {S['chi']}，角度和 {4 * g - 2}π")


@demo("0.2", "實／複射影空間的胞腔與 χ", pages="p. 6")
def projective_spaces(d, n=5, seed=0, samples=50):
    ks = range(n + 1)
    RP, CP = AC.rp(n), AC.cp(n)
    X, Y = AC.point(), AC.point()
    for k in range(1, n + 1):
        X = X + AC.Cells(*([0] * k + [1]))              # ℝPᵏ = ℝPᵏ⁻¹ ∪ eᵏ
        Y = Y + AC.Cells(*([0] * (2 * k) + [1]))        # ℂPᵏ = ℂPᵏ⁻¹ ∪ e²ᵏ
    rng = np.random.default_rng(seed)
    inv = disk_err = 0.0
    for _ in range(samples):
        v = rng.normal(size=n + 1) + 1j * rng.normal(size=n + 1)
        lam = complex(rng.normal(), rng.normal())
        p, q = AC.cp_normalize(v), AC.cp_normalize(lam * v)
        inv = max(inv, float(np.abs(p - q).max()))
        z, wv = p[-1], p[:-1]
        disk_err = max(disk_err, abs(z.imag), abs(z.real - math.sqrt(max(0.0, 1 - float(np.vdot(wv, wv).real)))))
    d.value("ℝPⁿ 的胞腔", RP.c)
    d.value("ℂPⁿ 的胞腔", CP.c)
    d.value("χ(ℝPᵏ)", [AC.rp(k).chi for k in ks])
    d.value("χ(ℂPᵏ)", [AC.cp(k).chi for k in ks])
    d.say("ℝPⁿ = Sⁿ/(v ~ −v) = Dⁿ 把 ∂Dⁿ 的對蹠點黏起來 ⇒ ℝPⁿ = ℝPⁿ⁻¹ ∪ eⁿ = e⁰ ∪ e¹ ∪ … ∪ eⁿ（例 0.4）。")
    d.say("ℂPⁿ = S²ⁿ⁺¹/(v ~ λv, |λ| = 1)：每條軌道碰到 D^{2n}_+ = {(w, √(1 − |w|²))}，內部只碰一次 ⇒ ℂPⁿ = ℂPⁿ⁻¹ ∪ e²ⁿ（例 0.6）。")
    d.say(f"n = {n}：ℝPⁿ {RP}、χ = {RP.chi}；ℂPⁿ {CP}、χ = {CP.chi}。")
    d.check("χ(ℝPᵏ) = χ(Sᵏ)/2（k = 0…n）", [AC.rp(k).chi for k in ks], [AC.sphere(k).chi // 2 for k in ks])
    d.check("χ(ℂPᵏ) = k + 1", [AC.cp(k).chi for k in ks], [k + 1 for k in ks])
    d.check("第二種算法：逐個黏胞腔 ℝPᵏ = ℝPᵏ⁻¹ ∪ eᵏ、ℂPᵏ = ℂPᵏ⁻¹ ∪ e²ᵏ", (str(X), str(Y)), (str(RP), str(CP)))
    d.check(f"cp_normalize 對 v ↦ λv 不變（{samples} 個隨機 v ∈ ℂ^{n + 1}、λ ∈ ℂ*）", inv, 0.0)
    d.check("代表落在 D^{2n}_+：最後座標是實數 √(1 − |w|²)", disk_err, 0.0)

    @d.plot(size=(7.6, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        dims = np.arange(2 * n + 1)
        ax.bar(dims - 0.2, [RP[k] for k in dims], width=0.4, color=PALETTE[0], label=f"$\\mathbb{{R}}P^{{{n}}}$")
        ax.bar(dims + 0.2, [CP[k] for k in dims], width=0.4, color=PALETTE[1], label=f"$\\mathbb{{C}}P^{{{n}}}$")
        ax.set_xlabel("維數")
        ax.set_ylabel("胞腔數")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        ax2.plot(list(ks), [AC.rp(k).chi for k in ks], "o-", color=PALETTE[0], label=r"$\chi(\mathbb{R}P^k)$")
        ax2.plot(list(ks), [AC.cp(k).chi for k in ks], "s-", color=PALETTE[1], label=r"$\chi(\mathbb{C}P^k)=k+1$")
        ax2.set_xlabel("k")
        ax2.legend()


@demo("0.2", "Sⁿ 的兩種胞腔結構與 S^∞ → ℝP^∞", pages="pp. 6–7")
def sphere_structures(d, n=3):
    ks = range(1, n + 1)
    S1, S2 = AC.sphere(n), AC.sphere2(n)
    d.value("e⁰ ∪ eⁿ", S1.c)
    d.value("每維兩個", S2.c)
    d.say(f"Sⁿ = e⁰ ∪ eⁿ（Dⁿ/∂Dⁿ，例 0.3）：{S1}；另一種：Sᵏ 由赤道 Sᵏ⁻¹ 黏兩個半球 eᵏ₊、eᵏ₋（p. 7）：{S2}。")
    d.say("後者每個 Sᵏ 都是子複形，S^∞ = ⋃Sⁿ；對蹠映射對調 eᵏ₊、eᵏ₋，商是 ℝP^∞（每維一個胞腔），S^∞ → ℝP^∞ 是 2 對 1。")
    d.check("兩種結構的 χ 相等（k = 1…n）", [AC.sphere(k).chi for k in ks], [AC.sphere2(k).chi for k in ks])
    d.check("χ(Sⁿ) = 1 + (−1)ⁿ", S2.chi, 1 + (-1) ** n)
    d.check("第二種算法：每維兩胞腔的 Sᵏ ＝ 赤道 Sᵏ⁻¹ 的懸垂（k = 1…n）", [str(AC.sphere2(k - 1).suspension()) for k in ks],
            [str(AC.sphere2(k)) for k in ks])
    d.check("每維胞腔數 2 : 1（Sⁿ → ℝPⁿ 把 eᵏ± 都送到 eᵏ）", [S2[k] / AC.rp(n)[k] for k in range(n + 1)], [2] * (n + 1))

    @d.plot(size=(5.2, 4.8))
    def _(fig):
        ax = _ax3d(fig, elev=18)
        u = np.linspace(0, TAU, 49)
        for sgn, col in ((1, PALETTE[0]), (-1, PALETTE[1])):
            U, V = np.meshgrid(u, np.linspace(0, sgn * math.pi / 2, 13))
            ax.plot_surface(np.cos(V) * np.cos(U), np.cos(V) * np.sin(U), np.sin(V), color=col, alpha=0.3, linewidth=0)
        a = np.linspace(0, math.pi, 61)
        ax.plot(np.cos(a), np.sin(a), 0 * a, color=PALETTE[2], lw=3)
        ax.plot(np.cos(a + math.pi), np.sin(a + math.pi), 0 * a, color=PALETTE[3], lw=3)
        ax.scatter([1, -1], [0, 0], [0, 0], color="k", s=40)
        _equal3d(ax, [[-1, -1, -1], [1, 1, 1]])
        ax.set_title(f"$S^2$：$e^0_\\pm$（黑）、$e^1_\\pm$（綠、紫）、$e^2_\\pm$（藍、紅）\n$S^{{{n}}}$ 的胞腔 {S2}")


@demo("0.2", "D²/∂D² = S²：圓盤收口成球", pages="p. 6")
def disk_closing(d, s=0.6, L=1.0):
    Rs = L / (s * math.pi)
    c = np.array([0.0, 0.0, -Rs])
    pts = [AC.disk_to_sphere(r, p, s, L) for r in np.linspace(0, L, 9) for p in np.linspace(0, TAU, 13)]
    err = max(abs(float(np.linalg.norm(q - c)) - Rs) for q in pts)
    curve = np.array([AC.disk_to_sphere(r, 0.0, s, L) for r in np.linspace(0, L, 2001)])
    arclen = float(np.sum(np.linalg.norm(np.diff(curve, axis=0), axis=1)))
    bd = np.array([AC.disk_to_sphere(L, p, 1.0, L) for p in np.linspace(0, TAU, 25)])
    spread = float(np.max(np.linalg.norm(bd - bd[0], axis=1)))
    d.value("球半徑 L/(sπ)", Rs)
    d.value("s = 1 時邊界的像", bd[0])
    d.say(f"半徑 L = {L} 的圓盤往下包住一顆球：s ∈ (0, 1] 時是半徑 L/(sπ) 的球上、角半徑 sπ 的帽子（測地半徑保持 L）。")
    d.say("s = 1：角半徑 π，整條邊界 ρ = L 收到球的最低點 —— D²/∂D² = S²（例 0.3：Sⁿ = e⁰ ∪ eⁿ）。")
    d.check(f"s = {s}：點都在半徑 L/(sπ) = {Rs:.4f}、球心 (0, 0, −L/(sπ)) 的球上", err, 0.0)
    d.check("測地半徑保持 L（沿經線量弧長，2000 段）", arclen, L, tol=1e-5)
    d.check("第二種算法：s = 1 時整條邊界的像是同一點", spread, 0.0)
    d.check("那一點是最低點 (0, 0, −2L/π)", bd[0], [0.0, 0.0, -2 * L / math.pi])

    @d.plot(size=(8.4, 3.4))
    def _(fig):
        rr, pp = np.meshgrid(np.linspace(0, L, 13), np.linspace(0, TAU, 37))
        box = [[-L, -L, -2 * L / math.pi], [L, L, 0.0]]                  # 三格同一個比例尺
        for j, ss in enumerate((0.0, s, 1.0)):
            ax = _ax3d(fig, 131 + j, elev=18)
            P = np.array([[AC.disk_to_sphere(r_, p_, ss, L) for r_, p_ in zip(R1, P1)] for R1, P1 in zip(rr, pp)])
            ax.plot_surface(P[..., 0], P[..., 1], P[..., 2], color=PALETTE[j], alpha=0.55, linewidth=0.2, edgecolor="w")
            b = np.array([AC.disk_to_sphere(L, p_, ss, L) for p_ in np.linspace(0, TAU, 73)])
            ax.plot(*b.T, color="k", lw=2)
            _equal3d(ax, box)
            ax.set_title(f"s = {ss:g}" + ("：平圓盤" if ss == 0 else "：邊界收成一點" if ss == 1 else f"：半徑 L/(sπ) = {L / (ss * math.pi):.3f}"),
                         fontsize=9)


# =============================================================================
# 0.3 Operations on Spaces
# =============================================================================
@demo("0.3", "積與商的胞腔", pages="p. 8")
def products_quotients(d, g=2, seed=1, trials=20):
    T2 = AC.sphere(1) * AC.sphere(1)
    rng = random.Random(seed)
    pairs = [(_rand_cells(rng), _rand_cells(rng)) for _ in range(trials)]
    Mg, X1 = AC.surface(g), AC.bouquet(2 * g)
    d.value("S¹ × S¹", T2.c)
    d.value(f"M_{g}/X¹", AC.surface(g).quotient(X1).c)
    d.say("積：胞腔 eᵐ_α × eⁿ_β（維數相加）⇒ 胞腔數的多項式相乘 P_{X×Y}(t) = P_X(t)·P_Y(t)；S¹ × S¹：(1 + t)² = 1 + 2t + t²。")
    d.say("商：(X, A) 是 CW 對 ⇒ X/A 的胞腔 = X − A 的胞腔 ＋ 一個 0 胞腔；M_g 壓掉 1 維骨架 ⋁_{2g}S¹ 得 S²。")
    d.check("S¹ × S¹ 的胞腔 = (1 + t)² 的係數 (1, 2, 1)（二項式係數）", list(T2.c), [math.comb(2, k) for k in range(3)])
    d.check(f"第二種算法：χ(X × Y) = χ(X)·χ(Y)（{trials} 對隨機胞腔數）", [(X * Y).chi for X, Y in pairs], [X.chi * Y.chi for X, Y in pairs])
    d.check(f"M_{g}/X¹ = S²：(1, {2 * g}, 1) 壓掉 (1, {2 * g})", str(Mg.quotient(X1)), str(AC.sphere(2)))
    d.check("Dⁿ/Sⁿ⁻¹ = Sⁿ（n = 1…4）", [str(AC.disk(k).quotient(AC.sphere(k - 1))) for k in range(1, 5)],
            [str(AC.sphere(k)) for k in range(1, 5)])

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.fill([0, 1, 1, 0], [0, 0, 1, 1], color=PALETTE[0], alpha=0.2)
        for y_ in (0, 1):
            ax.plot([0, 1], [y_, y_], color=PALETTE[1], lw=3)
        for x_ in (0, 1):
            ax.plot([x_, x_], [0, 1], color=PALETTE[2], lw=3)
        ax.scatter([0, 1, 1, 0], [0, 0, 1, 1], color="k", s=40, zorder=4)
        ax.text(0.5, -0.13, r"$e^1\times e^0$", ha="center", color=PALETTE[1])
        ax.text(-0.08, 0.5, r"$e^0\times e^1$", ha="right", va="center", color=PALETTE[2])
        ax.text(0.5, 0.5, r"$e^1\times e^1$", ha="center", va="center")
        ax.text(-0.05, -0.1, r"$e^0\times e^0$", ha="right", fontsize=8)
        ax.set_xlim(-0.5, 1.2)
        ax.set_ylim(-0.3, 1.2)
        _clean(ax)
        ax.set_title(r"$S^1\times S^1$：(1, 2, 1) = $(1+t)^2$")
        ax2 = fig.add_subplot(1, 2, 2)
        xs, ys = [X.chi * Y.chi for X, Y in pairs], [(X * Y).chi for X, Y in pairs]
        ax2.scatter(xs, ys, color=PALETTE[3], zorder=3)
        lim = [min(xs + ys) - 1, max(xs + ys) + 1]
        ax2.plot(lim, lim, "k--", lw=0.8)
        ax2.set_xlabel("χ(X)·χ(Y)")
        ax2.set_ylabel("χ(X × Y)")
        ax2.set_title(f"{trials} 對隨機胞腔數")


@demo("0.3", "懸垂 SX、錐 CX、約化懸垂 ΣX", pages="pp. 8, 12")
def suspension_cone(d, nmax=4, seed=2, trials=20):
    rng = random.Random(seed)
    Xs = [_rand_cells(rng) for _ in range(trials)] + [AC.sphere(1), AC.surface(1), AC.rp(2), AC.point()]
    d.value("例：S(S¹)、C(S¹)、Σ(S¹)", (AC.sphere(1).suspension().c, AC.sphere(1).cone().c, AC.sphere(1).reduced_suspension().c))
    d.say("SX = X × I 兩端各壓成一點（雙錐）：胞腔 2 + t·P_X；CX = X × I/X × {0}：1 + P_X + t·P_X（可縮）。")
    d.say("ΣX = SX/({x₀} × I)（例 0.10）：1 + t·(P_X − 1)；壓掉的線段可縮，所以 ΣX ≃ SX；又 ΣX = X ∧ S¹。")
    d.check(f"χ(SX) = 2 − χ(X)（{len(Xs)} 個 X）", [X.suspension().chi for X in Xs], [2 - X.chi for X in Xs])
    d.check("χ(CX) = 1（錐可縮）", [X.cone().chi for X in Xs], [1] * len(Xs))
    d.check(f"第二種算法：S(Sⁿ) ＝ Sⁿ⁺¹（每維兩胞腔的結構，n < {nmax}）", [str(AC.sphere2(n).suspension()) for n in range(nmax)],
            [str(AC.sphere2(n + 1)) for n in range(nmax)])
    d.check("S(Sⁿ) 與 Sⁿ⁺¹（最少胞腔的結構）的 χ 相等", [AC.sphere(n).suspension().chi for n in range(nmax)],
            [AC.sphere(n + 1).chi for n in range(nmax)])
    d.check("ΣX ＝ X ∧ S¹（胞腔逐項相等）", [str(X.reduced_suspension()) for X in Xs], [str(X.smash(AC.sphere(1))) for X in Xs])
    d.check("χ(ΣX) = χ(SX)（壓掉可縮的 {x₀} × I）", [X.reduced_suspension().chi for X in Xs], [X.suspension().chi for X in Xs])

    @d.plot(size=(8.0, 3.4))
    def _(fig):
        th = np.linspace(0, TAU, 121)
        E = np.c_[np.cos(th), 0.25 * np.sin(th)]
        names = ("CX：χ = 1", "SX：χ = 2 − χ(X)", r"$\Sigma X=SX/(\{x_0\}\times I)$")
        for j, apexes in enumerate(([(0, 1.2)], [(0, 1.2), (0, -1.2)], [(0, 1.2), (0, -1.2)])):
            ax = fig.add_subplot(1, 3, j + 1)
            for ap in apexes:
                for p in E[::10]:
                    ax.plot([ap[0], p[0]], [ap[1], p[1]], color="0.65", lw=0.7)
                ax.plot(*ap, "o", color="k")
            ax.plot(*E.T, color=PALETTE[0], lw=2)
            if j == 2:
                ax.plot([0, E[0, 0], 0], [1.2, E[0, 1], -1.2], color=PALETTE[1], lw=3)
                ax.plot(*E[0], "o", color=PALETTE[1])
            ax.set_xlim(-1.3, 1.3)
            ax.set_ylim(-1.4, 1.4)
            _clean(ax)
            ax.set_title(names[j])


@demo("0.3", "聯：n 個 S⁰ 的聯 ≈ Sⁿ⁻¹、I * I = Δ³", pages="p. 9")
def join_simplex(d, n=3, seed=3, samples=300):
    J = AC.sphere(0)
    for _ in range(n - 1):
        J = J.join(AC.sphere(0))
    brute = [0] * n
    for c in itertools.product((-1, 0, 1), repeat=n):
        m = sum(x != 0 for x in c)
        if m:
            brute[m - 1] += 1
    II = AC.interval().join(AC.interval())
    img = np.array([AC.cube_to_tetra(*v, 1.0) for v in AC.CUBE_VERTS])
    distinct = np.unique(np.round(img, 9), axis=0)
    tetra = np.unique(np.round(np.array(AC.TETRA_VERTS), 9), axis=0)
    rng = np.random.default_rng(seed)
    U = rng.normal(size=(samples, 3))
    Pp = U / np.abs(U).sum(1, keepdims=True)                      # 徑向投影到 |x| + |y| + |z| = 1
    hits = [_octa_faces_containing(p) for p in Pp]
    d.value("n 個 S⁰ 的聯的胞腔", J.c)
    d.value("I * I", II.c)
    d.say("聯 X * Y：X × Y × I 在 t = 0 端壓掉 Y、t = 1 端壓掉 X；胞腔 P_X + P_Y + t·P_X·P_Y。")
    d.say(f"n = {n} 個 S⁰ 的聯：每條座標軸取 +、− 或不取 ⇒ k 維單形 C(n, k+1)·2^{{k+1}} 個，拼成 Sⁿ⁻¹（n = 3：八面體）。")
    d.say("I * I：立方體 I × I × I 把底面壓成線段 X、頂面壓成線段 Y ⇒ 四面體 Δ³（胞腔 (4, 6, 4, 1)）。")
    d.check("聯的多項式（Cells.join 疊 n − 1 次）＝ C(n, k+1)·2^{k+1}", list(J.c), AC.join_simplex_counts(n))
    d.check("第二種算法：暴力數單形（每軸取 +、−、或不取）", brute, list(J.c))
    d.check("χ(S⁰ * … * S⁰) = χ(Sⁿ⁻¹)", J.chi, AC.sphere(n - 1).chi)
    d.check("I * I 的胞腔 (4, 6, 4, 1) ＝ 四面體 Δ³", str(II), "(4, 6, 4, 1)")
    d.check("立方體 8 個頂點壓成 4 點 ＝ 四面體的頂點", (len(distinct), bool(np.array_equal(distinct, tetra))), (4, True))
    d.check(f"八面體：{samples} 個隨機方向徑向投影後，每點恰在一面", hits, [1] * samples)

    @d.plot(size=(8.0, 4.0))
    def _(fig):
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        ax = _ax3d(fig, 121, elev=20, azim=-55)
        allp = []
        for ss, col, lw in ((0.0, "0.7", 0.8), (0.5, PALETTE[0], 1.0), (1.0, PALETTE[1], 2.2)):
            V = np.array([AC.cube_to_tetra(*v, ss) for v in AC.CUBE_VERTS])
            for i, j in AC.CUBE_EDGES:
                ax.plot(*np.c_[V[i], V[j]], color=col, lw=lw)
            allp.append(V)
        _equal3d(ax, np.vstack(allp))
        ax.set_title("立方體 → $I*I$ = 四面體（s = 0、½、1）")
        ax2 = _ax3d(fig, 122, elev=20, azim=-55)
        faces = [[AC.OCTA_VERTS[i] for i in f] for f in AC.OCTA_FACES]
        cols = [PALETTE[0] if sum(f) % 2 else PALETTE[4] for f in AC.OCTA_FACES]
        ax2.add_collection3d(Poly3DCollection(faces, facecolors=cols, edgecolors="k", alpha=0.55))
        ax2.scatter(*Pp[:60].T, s=4, color="k")
        _equal3d(ax2, np.array(AC.OCTA_VERTS))
        ax2.set_title("$S^0*S^0*S^0$ = 八面體 ≈ $S^2$")


@demo("0.3", "楔和與粉碎積", pages="p. 10")
def wedge_smash(d, nmax=4, seed=4, trials=20):
    mn = [(m, n) for m in range(1, nmax + 1) for n in range(1, nmax + 1)]
    rng = random.Random(seed)
    pairs = [(_rand_cells(rng), _rand_cells(rng)) for _ in range(trials)]
    d.value("S² ∧ S³", AC.sphere(2).smash(AC.sphere(3)).c)
    d.value("T²/(S¹ ∨ S¹)", AC.surface(1).quotient(AC.bouquet(2)).c)
    d.say("楔和 X ∨ Y：兩個基點黏起來，胞腔 P_X + P_Y − 1；粉碎積 X ∧ Y = X × Y/X ∨ Y：P_X·P_Y − P_X − P_Y + 2。")
    d.say("Sᵐ ∧ Sⁿ = Sᵐ⁺ⁿ（eᵐ × eⁿ 是唯一沒被壓掉的高維胞腔）；環面壓掉經線∪緯線 = S²。")
    d.check(f"Sᵐ ∧ Sⁿ = Sᵐ⁺ⁿ（最少胞腔，1 ≤ m, n ≤ {nmax}）", [str(AC.sphere(m).smash(AC.sphere(n))) for m, n in mn],
            [str(AC.sphere(m + n)) for m, n in mn])
    d.check("X ∧ Y ＝ (X × Y)/(X ∨ Y)：胞腔逐項相等（隨機）", [str(X.smash(Y)) for X, Y in pairs],
            [str((X * Y).quotient(X.wedge(Y))) for X, Y in pairs])
    d.check(f"第二種算法：χ(X ∧ Y) = (χX − 1)(χY − 1) + 1（{trials} 對隨機）", [X.smash(Y).chi for X, Y in pairs],
            [(X.chi - 1) * (Y.chi - 1) + 1 for X, Y in pairs])
    d.check("χ(X ∨ Y) = χX + χY − 1", [X.wedge(Y).chi for X, Y in pairs], [X.chi + Y.chi - 1 for X, Y in pairs])
    d.check("T²/(S¹ ∨ S¹) = S²", str(AC.surface(1).quotient(AC.bouquet(2))), str(AC.sphere(2)))

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.fill([0, 1, 1, 0], [0, 0, 1, 1], color=PALETTE[0], alpha=0.2)
        ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=PALETTE[1], lw=3)
        ax.text(0.5, 0.5, r"$e^1\times e^1$", ha="center", va="center")
        ax.text(0.5, -0.15, r"邊界 = $S^1\vee S^1$ 壓成一點", ha="center", color=PALETTE[1])
        _circle(ax, (1.9, 0.5), 0.45, color=PALETTE[0], lw=2)
        ax.annotate("", xy=(1.4, 0.5), xytext=(1.08, 0.5), arrowprops=dict(arrowstyle="->"))
        ax.text(1.9, 0.5, "$S^2$", ha="center", va="center")
        ax.set_xlim(-0.2, 2.5)
        ax.set_ylim(-0.35, 1.15)
        _clean(ax)
        ax.set_title(r"$T^2/(S^1\vee S^1)=S^2$")
        ax2 = fig.add_subplot(1, 2, 2)
        xs = [(X.chi - 1) * (Y.chi - 1) + 1 for X, Y in pairs]
        ys = [X.smash(Y).chi for X, Y in pairs]
        ax2.scatter(xs, ys, color=PALETTE[3], zorder=3)
        lim = [min(xs + ys) - 1, max(xs + ys) + 1]
        ax2.plot(lim, lim, "k--", lw=0.8)
        ax2.set_xlabel("(χX − 1)(χY − 1) + 1")
        ax2.set_ylabel("χ(X ∧ Y)（胞腔）")
        ax2.set_title(f"{trials} 對隨機胞腔數")


# =============================================================================
# 0.4 Two Criteria for Homotopy Equivalence
# =============================================================================
@demo("0.4", "壓掉生成樹：連通圖 ≃ m 個圓的楔和", pages="p. 11")
def collapse_tree(d, graph="PENTA"):
    G = _graph(graph)
    Tb, Tk = G.spanning_tree("bfs"), G.spanning_tree("kruskal")
    vb, lb = G.collapse(Tb)
    vk, lk = G.collapse(Tk)
    m = G.E - G.V + 1
    d.value("BFS 樹的邊", Tb)
    d.value("Kruskal 樹的邊", Tk)
    d.value("m", m)
    d.say(f"圖 {G.name or graph}：V = {G.V}、E = {G.E}。生成樹可縮 ⇒ 壓掉它是同倫等價（Prop 0.17）。")
    d.say(f"壓完剩一個頂點與 E − (V − 1) = {m} 個圈 ⇒ 圖 ≃ ⋁_{m}S¹；m 不同的楔和不同倫（χ = 1 − m）。")
    d.check("連通", G.components(), 1)
    d.check("BFS 樹：壓完剩 1 個頂點、m 個圈", (vb, lb), (1, m))
    d.check("第二種算法：Kruskal 樹給同樣的（頂點, 圈）", (vk, lk), (vb, lb))
    d.check("兩棵樹各 V − 1 條邊；m = AC 的圈秩", (len(Tb), len(Tk), G.circles), (G.V - 1, G.V - 1, m))
    d.check("χ(圖) = χ(⋁ₘS¹) = 1 − m", G.chi, AC.bouquet(m).chi)

    @d.plot(size=(7.4, 3.6))
    def _(fig):
        for j, (T, name) in enumerate(((Tb, "BFS"), (Tk, "Kruskal"))):
            ax = fig.add_subplot(1, 2, j + 1)
            _draw_graph(ax, G, hl=T, hl_color=PALETTE[1 + j])
            _clean(ax)
            ax.set_title(f"{name} 生成樹（粗）→ 剩 {m} 個圈")


@demo("0.4", "例 0.8：S² ∪ 弧 A，壓掉 A 或 B 都得 S¹ ∨ S²", pages="p. 11")
def example_0_8(d):
    X = AC.bead_string(1)                    # S² ∪ 連接兩極的弧 A：0 胞腔＝兩極，1 胞腔＝A 與 S² 上的弧 B，2 胞腔＝S² − B
    A = B = AC.interval()
    XA, XB = X.quotient(A), X.quotient(B)
    d.value("X", X.c)
    d.value("X/A", XA.c)
    d.value("X/B", XB.c)
    d.say("X = S² ∪ 弧 A（連接兩極），B ⊂ S² 是兩極之間的弧；A、B 都是可縮的子複形。")
    d.say("S²/S⁰ = X/A ≃ X ≃ X/B = S¹ ∨ S²（Prop 0.17：壓掉可縮子複形是同倫等價）。")
    d.check("X 的胞腔 (2, 2, 1)", str(X), "(2, 2, 1)")
    d.check("X/A、X/B 的胞腔都是 (1, 1, 1)", (str(XA), str(XB)), ("(1, 1, 1)", "(1, 1, 1)"))
    d.check("X/B ＝ S¹ ∨ S² 的胞腔", str(XB), str(AC.bouquet(1, 1)))
    d.check("第二種算法：S²/S⁰（每維兩胞腔的 S²）與 S¹ ∨ S² 的 χ 相等", AC.sphere2(2).quotient(AC.sphere(0)).chi, AC.bouquet(1, 1).chi)
    d.check("壓掉可縮子複形不改 χ：χ(X) = χ(X/A) = χ(X/B)", (X.chi, XA.chi), (XB.chi, XB.chi))

    @d.plot(size=(8.4, 3.0))
    def _(fig):
        th = np.linspace(0, TAU, 121)
        phi = np.linspace(0, math.pi, 61)
        Aarc = np.c_[1.7 * np.sin(phi), np.cos(phi)]
        Barc = np.c_[np.cos(np.linspace(math.pi / 2, 1.5 * math.pi, 61)), np.sin(np.linspace(math.pi / 2, 1.5 * math.pi, 61))]
        ax = fig.add_subplot(1, 3, 1)
        ax.plot(np.cos(th), np.sin(th), color="0.5")
        ax.plot(*Aarc.T, color=PALETTE[1], lw=2.5)
        ax.plot(*Barc.T, color=PALETTE[0], lw=3)
        ax.scatter([0, 0], [1, -1], color="k", zorder=4)
        ax.text(1.75, 0, "A", color=PALETTE[1])
        ax.text(-1.25, 0, "B", color=PALETTE[0])
        ax.set_title("X = S² ∪ A，(2, 2, 1)")
        ax = fig.add_subplot(1, 3, 2)
        ax.plot(np.cos(th), np.sin(th), color="0.5")
        ax.plot(*Barc.T, color=PALETTE[0], lw=3)
        ax.plot([0, 0], [1, -1], ":", color=PALETTE[1], lw=2)
        ax.scatter([0, 0], [1, -1], color=PALETTE[1], zorder=4)
        ax.text(0.08, 0, "兩極黏成一點", color=PALETTE[1], fontsize=8)
        ax.set_title("X/A = S²/S⁰，(1, 1, 1)")
        ax = fig.add_subplot(1, 3, 3)
        ax.plot(np.cos(th), np.sin(th), color="0.5")
        _circle(ax, (1.6, 0), 0.6, color=PALETTE[1], lw=2.5)
        ax.scatter([1], [0], color="k", zorder=4)
        ax.set_title("X/B = S¹ ∨ S²，(1, 1, 1)")
        for ax in fig.axes:
            ax.set_xlim(-1.4, 2.4)
            ax.set_ylim(-1.3, 1.3)
            _clean(ax)


@demo("0.4", "例 0.9：環面 ∪ n 個經圓盤 ≃ 項鍊 ≃ 珠串 ≃ S¹ ∨ ⋁ₙS²", pages="p. 12")
def example_0_9(d, n=4):
    X, Y, Z, W = AC.torus_with_disks(n), AC.necklace(n), AC.bead_string(n), AC.bouquet(1, n)
    Yx = X
    for _ in range(n):
        Yx = Yx.quotient(AC.disk(2))              # 一次壓一個圓盤（每個圓盤各自變成一點）
    YZ = Z.quotient(AC.interval())                # 繩子：2 個端點、1 條邊
    WZ = Z.quotient(AC.Cells(n + 1, n))           # 前半赤道的弧：n + 1 點、n 邊的路徑（樹）
    chi_ie = [AC.surface(1).chi + n * AC.disk(2).chi - n * AC.sphere(1).chi,              # 環面 + n 圓盤 − n 圓
              n * AC.sphere(2).chi - n * AC.point().chi,                                    # n 球 − n 切點
              n * AC.sphere(2).chi + AC.interval().chi - (n - 1) - 2,                       # n 球 + 繩 − (n−1) 切點 − 2 繩端
              AC.sphere(1).chi + n * AC.sphere(2).chi - n * AC.point().chi]                 # S¹ + n 球 − n 個楔點
    d.value("X、Y、Z、W 的胞腔", (X.c, Y.c, Z.c, W.c))
    d.say(f"X = 環面 ∪ n = {n} 個經圓盤（0 胞腔：各圓盤與一條繞中心洞的圓的交點）{X}；壓掉每個圓盤 → 項鍊 Y（n 顆球首尾相切）{Y}。")
    d.say(f"Z = 一串 n 顆珠子＋一條繩子接兩端 {Z}：壓掉繩子 → Y；壓掉前半赤道的弧（n + 1 點 n 邊）→ W = S¹ ∨ ⋁ₙS² {W}。")
    d.say("每一步都是壓掉可縮的子複形（Prop 0.17）⇒ X ≃ Y ≃ Z ≃ W。")
    d.check("X 逐一壓掉 n 個圓盤 → 項鍊 Y（胞腔相等）", str(Yx), str(Y))
    d.check("Z 壓掉繩子 → Y", str(YZ), str(Y))
    d.check("Z 壓掉前半赤道的弧 → W = S¹ ∨ ⋁ₙS²", str(WZ), str(W))
    d.check("χ(X) = χ(Y) = χ(Z) = χ(W) = n（胞腔）", [X.chi, Y.chi, Z.chi, W.chi], [n] * 4)
    d.check("第二種算法：排容 χ(A ∪ B) = χA + χB − χ(A ∩ B) 給同樣的 χ", chi_ie, [X.chi, Y.chi, Z.chi, W.chi])

    @d.plot(size=(8.8, 2.8))
    def _(fig):
        axs = [fig.add_subplot(1, 4, j + 1) for j in range(4)]
        _circle(axs[0], (0, 0), 1.0, color=PALETTE[0])
        _circle(axs[0], (0, 0), 0.5, color=PALETTE[0])
        for k in range(n):
            a = TAU * k / n + math.pi / 2
            axs[0].plot([0.5 * math.cos(a), math.cos(a)], [0.5 * math.sin(a), math.sin(a)], color=PALETTE[1], lw=4)
        rr = math.sin(math.pi / n) if n > 1 else 0.6
        for k in range(n):
            a = TAU * k / n + math.pi / 2
            _circle(axs[1], (math.cos(a), math.sin(a)), rr, color=PALETTE[2], lw=1.8)
        for k in range(n):
            _circle(axs[2], (k, 0), 0.5, color=PALETTE[2], lw=1.8)
        ph = np.linspace(0, math.pi, 61)
        axs[2].plot((n - 1) / 2 - (n / 2) * np.cos(ph), 1.2 * np.sin(ph), color=PALETTE[4], lw=1.8)     # 繩子：接兩端
        axs[2].plot([-0.5, n - 0.5], [0, 0], color=PALETTE[1], lw=2.5)                                  # 前半赤道的弧
        _circle(axs[3], (0, 0), 0.6, color=PALETTE[0], lw=1.8)
        for k in range(n):
            a = math.pi / 2 + (k - (n - 1) / 2) * 0.5
            _circle(axs[3], (0.3 * math.cos(a), 0.6 + 0.3 * math.sin(a)), 0.3, color=PALETTE[2], lw=1.5)   # 都黏在 (0, 0.6)
        titles = ("X：環面 ∪ n 圓盤", "Y：項鍊", "Z：珠串＋繩（紅：壓掉的弧）", r"$W=S^1\vee\bigvee_n S^2$")
        for ax, tt in zip(axs, titles):
            _clean(ax)
            ax.set_title(tt, fontsize=9)


@demo("0.4", "黏貼映射 z ↦ zᵏ 的次數與黏出的空間", pages="pp. 13, 16")
def attaching_degree(d, k=3, slides=(0.0, 0.7, 2.0), krange=(-3, 4)):
    ks = list(range(krange[0], krange[1] + 1))
    du = [AC.degree_unwrap(k, s) for s in slides]
    dc = [AC.degree_count(k, s) for s in slides]
    allu, allc = [AC.degree_unwrap(kk) for kk in ks], [AC.degree_count(kk) for kk in ks]
    X = AC.sphere(1) + AC.Cells(0, 0, 1)            # S¹ ∪ e²：胞腔 (1, 1, 1)，與 k 無關
    d.value("次數（展開角度）", du)
    d.value("次數（數穿越）", dc)
    d.say(f"把 D² 沿 ∂D² → S¹、e^{{iθ}} ↦ e^{{i(kθ + slide)}} 黏到 S¹ 上；k = {k}。")
    d.say("slide 連續變動是黏貼映射的同倫 ⇒ 黏出的空間同倫等價（Prop 0.18）；次數也不變。")
    d.say("胞腔永遠是 (1, 1, 1)，χ = 1 與 k 無關；但 k = 0 是 S¹ ∨ S²、k = ±1 是 D²、k = ±2 是 ℝP²（χ 分不出來，要第 1 章的基本群）。")
    d.check(f"展開角度：deg = k（k = {k}，slide = {slides}）", du, [k] * len(slides))
    d.check("第二種算法：數像曲線穿過射線 arg = 0.731 的次數", dc, du)
    d.check(f"k = {ks[0]}…{ks[-1]} 兩法都給 k", (allu, allc), (ks, ks))
    d.check("χ(S¹ ∪_{zᵏ} e²) = 1，與 k 無關（胞腔 (1, 1, 1)）", (str(X), X.chi), ("(1, 1, 1)", 1))

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        th = np.linspace(0, TAU, 600)
        ax = fig.add_subplot(1, 2, 1)
        z = AC.attach_map(k, th, slides[0]) * (1 + 0.35 * th / TAU)
        ax.plot(np.cos(th), np.sin(th), color="0.75", lw=0.8)
        ax.plot(z.real, z.imag, color=PALETTE[0])
        ax.set_aspect("equal")
        ax.set_title(f"$z\\mapsto z^{{{k}}}$ 的像（半徑漸增，看出繞 {k} 圈）", fontsize=9)
        ax2 = fig.add_subplot(1, 2, 2)
        for kk in ks:
            a = np.unwrap(np.angle(AC.attach_map(kk, th)))
            ax2.plot(th, (a - a[0]) / TAU, label=f"k = {kk}")
        ax2.set_xlabel("θ")
        ax2.set_ylabel("展開的角度 / 2π")
        ax2.legend(ncol=2, fontsize=7)


@demo("0.4", "例 0.14：Sⁿ/Sⁱ ≃ Sⁿ ∨ Sⁱ⁺¹", pages="p. 14")
def sn_mod_si(d, nmax=6):
    pairs = [(n, i) for n in range(1, nmax + 1) for i in range(n)]
    q = {p: AC.sn_si(*p) for p in pairs}
    d.value("S²/S⁰ 與 S² ∨ S¹ 的胞腔", (q[(2, 0)][0].c, q[(2, 0)][1].c) if nmax >= 2 else None)
    d.say("Sⁱ ⊂ Sⁿ（每維兩胞腔的結構）是子複形，而且包含映射零倫 ⇒ Sⁿ/Sⁱ ≃ Sⁿ ∨ SSⁱ = Sⁿ ∨ Sⁱ⁺¹（例 0.14）。")
    d.say(f"0 ≤ i < n ≤ {nmax} 共 {len(pairs)} 對：商的胞腔與楔和的胞腔不同，χ 相同。")
    d.check("胞腔取商的 χ ＝ 楔和的 χ", [q[p][0].chi for p in pairs], [q[p][1].chi for p in pairs])
    d.check("第二種算法：公式 1 + (−1)ⁿ − (−1)ⁱ", [q[p][0].chi for p in pairs], [1 + (-1) ** n - (-1) ** i for n, i in pairs])
    if nmax >= 2:
        d.check("S²/S⁰ 的胞腔 (1, 2, 2)、S² ∨ S¹ 的 (1, 1, 1)", (str(q[(2, 0)][0]), str(q[(2, 0)][1])), ("(1, 2, 2)", "(1, 1, 1)"))

    @d.plot(size=(5.4, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        M = np.full((nmax, nmax), np.nan)
        for (n, i), (Q, _) in q.items():
            M[n - 1, i] = Q.chi
        ax.imshow(M, cmap="coolwarm", vmin=-1, vmax=3, origin="lower")
        for (n, i), (Q, _) in q.items():
            ax.text(i, n - 1, str(Q.chi), ha="center", va="center")
        ax.set_xticks(range(nmax), [str(i) for i in range(nmax)])
        ax.set_yticks(range(nmax), [str(k) for k in range(1, nmax + 1)])
        ax.set_xlabel("i")
        ax.set_ylabel("n")
        ax.grid(False)
        ax.set_title(r"$\chi(S^n/S^i)=\chi(S^n\vee S^{i+1})=1+(-1)^n-(-1)^i$", fontsize=10)


@demo("0.4", "例 0.12：項鍊的黏貼點滑到一起", pages="p. 13")
def slide_beads(d, n=4, target=math.pi / 2):
    a0, a1 = AC.slide_angles(n, 0.0, target), AC.slide_angles(n, 1.0, target)
    srt = np.sort(np.mod(a0, TAU))
    gaps = np.r_[np.diff(srt), TAU - (srt[-1] - srt[0])]
    d.value("t = 0 的角度", a0)
    d.value("t = 1 的角度", a1)
    d.say(f"項鍊：S¹ 上沿弧黏 n = {n} 顆球 ≃ 每顆球只在一點黏上（壓掉可縮的弧）；黏貼映射是「n 個點 → S¹」。")
    d.say("把 n 個黏貼點沿圓滑到同一點是黏貼映射的同倫 ⇒ 項鍊 ≃ S¹ ∨ ⋁ₙS²（Prop 0.18）。")
    d.check("t = 0：n 個點均分圓周（相鄰間隔 2π/n）", gaps, [TAU / n] * n)
    d.check("t = 1：全部滑到同一點", float(np.ptp(np.mod(a1, TAU))), 0.0)
    d.check("每個點走較短的方向（|位移| ≤ π）", bool(np.all(np.abs(a0 - target) <= math.pi + 1e-12)), True)
    d.check("第二種算法：χ(項鍊) = χ(S¹ ∨ ⋁ₙS²) = n（胞腔）", (AC.necklace(n).chi, AC.bouquet(1, n).chi), (n, n))
    d.check("排容：χ = χ(S¹) + n·χ(S²) − n·χ(點) = n", AC.sphere(1).chi + n * AC.sphere(2).chi - n, n)

    @d.plot(size=(8.4, 3.0))
    def _(fig):
        for j, t in enumerate((0.0, 0.5, 1.0)):
            ax = fig.add_subplot(1, 3, j + 1)
            _circle(ax, (0, 0), 1.0, color=PALETTE[0], lw=2)
            for b, a in enumerate(AC.slide_angles(n, t, target)):
                rb = 0.28 * (1 + 0.22 * b) if t == 1.0 else 0.28
                u = np.array([math.cos(a), math.sin(a)])
                _circle(ax, (1 + rb) * u, rb, color=PALETTE[2 + b % 3], lw=1.5)
                ax.plot(*u, "o", color="k", ms=4)
            ax.set_xlim(-1.9, 1.9)
            ax.set_ylim(-1.5, 2.2)
            _clean(ax)
            ax.set_title(f"t = {t}")


# =============================================================================
# 0.5 The Homotopy Extension Property
# =============================================================================
@demo("0.5", "Prop 0.16：從 (0, 2) 的徑向投影", pages="p. 15")
def radial_projection(d, x=0.3, s=0.6, seed=5, samples=200):
    xr, sr = AC.radial_retract(x, s)
    xe, se = AC.radial_retract_exact(Fraction(str(x)), Fraction(str(s)))
    rng = np.random.default_rng(seed)
    pts = np.c_[rng.uniform(-1, 1, samples), rng.uniform(0, 1, samples)]
    err_exact = err_bis = col = onU = 0.0
    for px, ps in pts:
        a, b = AC.radial_retract(px, ps)
        fe = AC.radial_retract_exact(Fraction(px), Fraction(ps))
        nb = AC.radial_retract_numeric(px, ps)
        err_exact = max(err_exact, abs(a[0] - float(fe[0])), abs(b - float(fe[1])))
        err_bis = max(err_bis, abs(a[0] - nb[0][0]), abs(b - nb[1]))
        col = max(col, abs(px * (b - 2) - (ps - 2) * a[0]))
        onU = max(onU, min(abs(b), abs(abs(a[0]) - 1)))
    Ushape = [(u, 0.0) for u in np.linspace(-1, 1, 11)] + [(sg, h) for sg in (-1.0, 1.0) for h in np.linspace(0, 1, 6)]
    fixed = 0.0
    for u, h in Ushape:
        a, b = AC.radial_retract(u, h)
        fixed = max(fixed, abs(a[0] - u), abs(b - h))
    d.value("r(x, s)", (float(xr[0]), sr))
    d.value("r(x, s)（精確）", (xe, se))
    d.say("Dⁿ × I → Dⁿ × {0} ∪ ∂Dⁿ × I：從 (0, 2) 出發、穿過 (x, s) 的射線打到的第一點（n = 1 的圖）。")
    d.say("|x| ≤ 1 − s/2 落在底面：(2x/(2 − s), 0)；否則落在側面：(x/|x|, 2 − (2 − s)/|x|)。r_t = t·r + (1 − t)·𝟙 是形變收縮。")
    d.say(f"r({x}, {s}) = ({xe}, {se})。")
    d.check(f"r({x}, {s})：浮點公式 ＝ Fraction 精確值", (float(xr[0]), sr), (float(xe), float(se)), tol=1e-12)
    d.check(f"{samples} 個隨機點：浮點 ＝ Fraction", err_exact, 0.0, tol=1e-12)
    d.check("第二種算法：沿射線二分法（radial_retract_numeric）給同一點", err_bis, 0.0, tol=1e-9)
    d.check("像在 (0, 2) 與 (x, s) 的連線上、且落在 U 形上", max(col, onU), 0.0, tol=1e-12)
    d.check("U 形（底面＋兩側）上的點不動", fixed, 0.0)

    @d.plot(size=(5.6, 4.8))
    def _(fig):
        ax = fig.add_subplot()
        ax.fill([-1, 1, 1, -1], [0, 0, 1, 1], color=PALETTE[0], alpha=0.12)
        ax.plot([-1, -1, 1, 1], [1, 0, 0, 1], color="k", lw=3)
        ax.plot(0, 2, "o", color=PALETTE[1])
        ax.text(0.06, 2.03, "(0, 2)")
        uu = np.linspace(0, 1, 50)
        ax.plot(1 - uu / 2, uu, ":", color=PALETTE[4])
        ax.plot(-(1 - uu / 2), uu, ":", color=PALETTE[4], label="|x| = 1 − s/2（底面／側面的分界）")
        for j, (px, ps) in enumerate([(x, s)] + [tuple(p) for p in pts[:14]]):
            a, b = AC.radial_retract(px, ps)
            ax.plot([0, a[0]], [2, b], color=PALETTE[1] if j == 0 else "0.6", lw=1.5 if j == 0 else 0.6, ls="-" if j == 0 else "--")
            ax.plot(px, ps, "o", ms=4, color=PALETTE[2])
            ax.plot(a[0], b, "s", ms=4, color=PALETTE[3])
        ax.set_aspect("equal")
        ax.set_xlim(-1.3, 1.3)
        ax.set_ylim(-0.15, 2.2)
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title(r"$D^1\times I\to D^1\times\{0\}\cup\partial D^1\times I$")


@demo("0.5", "逐骨架的時間表：n 維胞腔在 [1/2ⁿ⁺¹, 1/2ⁿ] 壓下去", pages="p. 15")
def skeleton_schedule(d, N=6):
    iv = [AC.skeleton_interval(n) for n in range(N + 1)]
    total = sum((b - a for a, b in iv), Fraction(0))
    d.value("區間", [(str(a), str(b)) for a, b in iv])
    d.value("總長", total)
    d.say("Prop 0.16 的證明：在 t ∈ [1/2ⁿ⁺¹, 1/2ⁿ] 這段時間，把 Xⁿ × I ∪ A × I 形變收縮到 Xⁿ⁻¹ × I ∪ A × I（每個 n 維胞腔用徑向投影）。")
    d.say("無窮維時 n → ∞ 的區間擠向 t = 0；弱拓樸保證拼起來的同倫連續。")
    d.check("區間首尾相接：第 n + 1 段的右端 ＝ 第 n 段的左端", [str(iv[n + 1][1]) for n in range(N)], [str(iv[n][0]) for n in range(N)])
    d.check("第 0 段是 [1/2, 1]；聯集是 [1/2^{N+1}, 1]", (str(iv[0][0]), str(iv[0][1]), str(iv[-1][0])), ("1/2", "1", f"1/{2 ** (N + 1)}"))
    d.check("第二種算法：總長 ＝ 幾何級數 1 − 2^{−(N+1)}", str(total), str(1 - Fraction(1, 2 ** (N + 1))))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        for n, (a, b) in enumerate(iv):
            ax.barh(n, float(b - a), left=float(a), color=PALETTE[n % len(PALETTE)], height=0.6)
            ax.text(float(b) * 1.04, n, f"[{a}, {b}]", va="center", fontsize=7)
        ax.set_xscale("log", base=2)
        ax.set_xlim(float(iv[-1][0]) / 1.5, 2.6)
        ax.set_yticks(range(N + 1), [f"n = {n}" for n in range(N + 1)])
        ax.invert_yaxis()
        ax.set_xlabel("t（對數刻度）")
        ax.set_title(f"n 維胞腔壓下去的時段；總長 1 − 1/{2 ** (N + 1)}")


@demo("0.5", "(I, {0, 1, 1/2, 1/3, …}) 沒有同倫延拓性質", pages="p. 14")
def hep_counterexample(d, n_max=12, samples=201):
    mins, ends, mids, imgs = [], [], [], []
    for k in range(1, n_max + 1):
        a, b = 1 / (k + 1), 1 / k
        img = [_strip_retract(x, 1.0, a, b) for x in np.linspace(a, b, samples)]
        mins.append(min(h for _, h in img))
        ends.append(max(abs(img[0][0] - a) + abs(img[0][1] - 1), abs(img[-1][0] - b) + abs(img[-1][1] - 1)))
        m = (a + b) / 2
        mids.append((m, 1.0))
        imgs.append(_strip_retract(m, 1.0, a, b))
    mids, imgs = np.array(mids), np.array(imgs)
    dist_mid = np.linalg.norm(mids - [0.0, 1.0], axis=1)
    dist_img = np.linalg.norm(imgs - [0.0, 1.0], axis=1)
    d.value("頂邊中點", mids)
    d.value("它們的像", imgs)
    d.say("HEP ⟺ X × {0} ∪ A × I 是 X × I 的收縮核。A = {0, 1, 1/2, 1/3, …} 時假設有收縮 r。")
    d.say("每一格 [1/(k+1), 1/k] 的頂邊連接兩根齒，像要從一根齒走到另一根就必須經過底邊（介值）。")
    d.say("頂邊上被送到底邊的點趨近 (0, 1)，它們的像在底邊上；但 r(0, 1) = (0, 1)（0 ∈ A）⇒ r 在 (0, 1) 不連續，矛盾。")
    d.say(f"下面用有限個齒（每格一個 Prop 0.16 徑向投影）的收縮看這件事，k = 1…{n_max}。")
    d.check("每格頂邊的像經過底邊（最低高度 0）", mins, [0.0] * n_max)
    d.check("頂邊兩端在齒 {1/k} × I 上、不動", max(ends), 0.0)
    d.check("第二種算法：頂邊中點的像 ＝ 閉式（中點的 x, 0）", imgs, np.c_[mids[:, 0], np.zeros(n_max)])
    d.check("頂邊中點趨近 (0, 1)：距離遞減、最後一個 < 1/n_max", (bool(np.all(np.diff(dist_mid) < 0)), bool(dist_mid[-1] < 1 / n_max)), (True, True))
    d.check("像到 r(0, 1) = (0, 1) 的距離都 ≥ 1（不收斂 ⇒ 不連續）", bool(dist_img.min() >= 1.0), True)

    @d.plot(size=(6.4, 3.8))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot([0, 1], [0, 0], color="k", lw=2.5)
        for k in range(1, n_max + 2):
            ax.plot([1 / k, 1 / k], [0, 1], color="k", lw=1.4)
        ax.plot([0, 0], [0, 1], color="k", lw=1.4)
        ax.scatter(mids[:, 0], mids[:, 1], facecolors="none", edgecolors=PALETTE[0], label="頂邊中點", zorder=4)
        ax.scatter(imgs[:, 0], imgs[:, 1], color=PALETTE[1], zorder=4, label="它們的像（在底邊）")
        for p, q in zip(mids, imgs):
            ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="->", color="0.5", lw=0.7))
        ax.plot(0, 1, "*", ms=13, color=PALETTE[2], label="(0, 1) = r(0, 1)")
        ax.set_xlabel("x")
        ax.set_ylabel("t")
        ax.legend(loc="upper right", fontsize=7)
        ax.set_title(r"$I\times\{0\}\cup A\times I$，$A=\{0,1,1/2,1/3,\ldots\}$")


# =============================================================================
# 0.E Exercises
# =============================================================================
@demo("0.E", "習題 1：環面去一點形變收縮到 S¹ ∨ S¹", pages="習題 1，p. 18")
def ex01_torus_puncture(d, t=0.5, seed=6, samples=300):
    rng = np.random.default_rng(seed)
    P = rng.uniform(-1, 1, size=(samples, 2))
    P = P[np.max(np.abs(P), axis=1) > 1e-6]
    F0 = np.array([AC.ex1_retract(p, 0.0) for p in P])
    F1 = np.array([AC.ex1_retract(p, 1.0) for p in P])
    Ft = np.array([AC.ex1_retract(p, t) for p in P])
    ys = np.linspace(-1, 1, 21)
    lr = max(float(np.abs(AC.ex1_retract((1.0, y), tt) - AC.ex1_retract((-1.0, y), tt) - (2.0, 0.0)).max()) for y in ys for tt in (0.3, 1.0))
    tb = max(float(np.abs(AC.ex1_retract((y, 1.0), tt) - AC.ex1_retract((y, -1.0), tt) - (0.0, 2.0)).max()) for y in ys for tt in (0.3, 1.0))
    ray = max(abs(p[0] * q[1] - p[1] * q[0]) for p, q in zip(P, Ft))
    outward = bool(np.all(np.max(np.abs(Ft), axis=1) >= np.max(np.abs(P), axis=1) - 1e-12))
    d.value("樣本點數", len(P))
    d.say("環面 = [−1, 1]² 對邊黏起來；正方形的邊黏起來正好是經線 ∨ 緯線 = S¹ ∨ S¹。")
    d.say("去掉中心一點後沿射線推到邊界：f_t(p) = (1 − t)p + t·p/‖p‖∞；邊界上的點不動，所以與黏合相容。")
    d.check("f₀ = 恆等", float(np.abs(F0 - P).max()), 0.0)
    d.check(f"f₁ 落在 ‖·‖∞ = 1（{len(P)} 點；正方形的邊 ＝ S¹ ∨ S¹）", float(np.abs(np.max(np.abs(F1), axis=1) - 1).max()), 0.0)
    d.check("f_t(p) 在 p 的射線上、往外推", (float(ray), outward), (0.0, True))
    d.check("第二種算法：左右黏合 (−1, y) ~ (1, y) 的像仍差 (2, 0)（仍黏合）", lr, 0.0)
    d.check("上下黏合 (x, −1) ~ (x, 1) 的像仍差 (0, 2)", tb, 0.0)

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        for p, q in zip(P[:80], F1[:80]):
            ax.plot([p[0], q[0]], [p[1], q[1]], color=PALETTE[0], lw=0.6, alpha=0.7)
        ax.scatter(*Ft[:80].T, s=6, color=PALETTE[4], zorder=3, label=f"$f_t$，t = {t}")
        ax.plot([-1, 1], [-1, -1], color=PALETTE[1], lw=3)
        ax.plot([-1, 1], [1, 1], color=PALETTE[1], lw=3, label="b（上下黏）")
        ax.plot([-1, -1], [-1, 1], color=PALETTE[2], lw=3)
        ax.plot([1, 1], [-1, 1], color=PALETTE[2], lw=3, label="a（左右黏）")
        ax.plot(0, 0, "o", mfc="w", mec="k", ms=8)
        ax.set_aspect("equal")
        ax.legend(loc="upper center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, 1.13))
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.2)


@demo("0.E", "習題 2：ℝⁿ − {0} 形變收縮到 Sⁿ⁻¹", pages="習題 2，p. 18")
def ex02_punctured_space(d, n=3, seed=7, samples=300, nt=11):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(samples, n))
    X *= (rng.uniform(0.05, 3.0, samples) / np.linalg.norm(X, axis=1))[:, None]
    ts = np.linspace(0, 1, nt)
    Nm = np.array([[np.linalg.norm(AC.ex2_retract(x, t)) for t in ts] for x in X])
    r = np.linalg.norm(X, axis=1)
    closed = (1 - ts)[None, :] * r[:, None] + ts[None, :]
    S = rng.normal(size=(50, n))
    S /= np.linalg.norm(S, axis=1, keepdims=True)
    fixed = max(float(np.abs(AC.ex2_retract(s, t) - s).max()) for s in S for t in ts)
    d.value("最小範數", float(Nm.min()))
    d.say("f_t(x) = (1 − t)x + t·x/|x|：x 與 x/|x| 同方向，加權和不會是 0，|f_t(x)| = (1 − t)|x| + t ≥ min(|x|, 1)。")
    d.say("f₀ 是恆等、f₁ 落在 Sⁿ⁻¹、Sⁿ⁻¹ 上的點不動 —— 形變收縮。")
    d.check("|f₁(x)| = 1", float(np.abs(Nm[:, -1] - 1).max()), 0.0)
    d.check("f₀ 是恆等：|f₀(x)| = |x|", float(np.abs(Nm[:, 0] - r).max()), 0.0)
    d.check(f"f_t(x) ≠ 0：{samples} 點 × {nt} 個 t 的最小範數 ≥ min(|x|, 1) > 0", bool(Nm.min() >= min(r.min(), 1.0) - 1e-12 > 0), True)
    d.check("第二種算法：|f_t(x)| = (1 − t)|x| + t（同方向的加權和，閉式）", Nm, closed)
    d.check("Sⁿ⁻¹ 上的點不動（50 點 × 11 個 t）", fixed, 0.0)

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        X2 = rng.normal(size=(40, 2)) * 0.9
        for x in X2:
            q = AC.ex2_retract(x, 1.0)
            ax.plot([x[0], q[0]], [x[1], q[1]], color=PALETTE[0], lw=0.8)
            ax.plot(*x, "o", ms=3, color=PALETTE[2])
        _circle(ax, (0, 0), 1.0, color="k", lw=2)
        ax.plot(0, 0, "o", mfc="w", mec="k", ms=7)
        ax.set_aspect("equal")
        ax.set_title("n = 2：沿半徑到 $S^1$")
        ax2 = fig.add_subplot(1, 2, 2)
        for row in Nm[:15]:
            ax2.plot(ts, row, color=PALETTE[3], lw=0.9)
        ax2.axhline(1, color="k", lw=0.8, ls="--")
        ax2.set_xlabel("t")
        ax2.set_ylabel("$|f_t(x)|$")
        ax2.set_title(f"n = {n}：$|f_t(x)|=(1-t)|x|+t$")


@demo("0.E", "習題 13：兩個形變收縮之間的一族形變收縮", pages="習題 13，pp. 18–20")
def ex13_family(d, c=2.0, ns=41, nt=21, seed=8, samples=80):
    rng = np.random.default_rng(seed)
    Z = np.sqrt(rng.uniform(1, 4, samples)) * np.exp(1j * rng.uniform(0, TAU, samples))      # 環 1 ≤ |z| ≤ 2
    Aa = np.exp(1j * np.linspace(0, TAU, 25))                                                 # A = 單位圓
    ss, ts = np.linspace(0, 1, ns), np.linspace(0, 1, nt)
    t0 = t1 = fixA = outX = 0.0
    for s in ss:
        t0 = max(t0, float(np.abs(_ex13_family(Z, s, 0.0, c) - Z).max()))
        t1 = max(t1, float(np.abs(np.abs(_ex13_family(Z, s, 1.0, c)) - 1).max()))
        for t in ts:
            fixA = max(fixA, float(np.abs(_ex13_family(Aa, s, t, c) - Aa).max()))
            m = np.abs(_ex13_family(Z, s, t, c))
            outX = max(outX, float(max(0.0, 1 - m.min(), m.max() - 2)))
    ends = max(float(np.abs(_ex13_family(Z, 0.0, t, c) - _ex13_r0(Z, t)).max()) + float(np.abs(_ex13_family(Z, 1.0, t, c) - _ex13_r1(Z, t, c)).max()) for t in ts)

    def jump(m):
        R = np.array([[_ex13_family(Z, s, t, c) for t in ts] for s in np.linspace(0, 1, m)])
        return float(np.abs(np.diff(R, axis=0)).max())

    j1, j2 = jump(ns), jump(2 * ns - 1)
    L1, L2 = j1 * (ns - 1), j2 * (2 * ns - 2)
    d.value("相鄰 s 的最大差", (j1, j2))
    d.value("Lipschitz 估計", (L1, L2))
    d.say("X = 環 1 ≤ |z| ≤ 2，A = 單位圓。r⁰_t 沿半徑直走；r¹_t 一邊縮半徑一邊轉 c·t·(|z| − 1) 弧度（A 上不轉）。")
    d.say("G^σ_t = r⁰_t ∘ r¹_{σt}：σ = 0 是 r⁰、σ = 1 是 r⁰_t∘r¹_t；t = 1 時 r⁰_1 已把一切送進 A，A 一直不動 ⇒ 每個 G^σ 都是形變收縮。")
    d.say("H^σ_t = r⁰_{(1−σ)t} ∘ r¹_t：σ = 0 接上 G¹、σ = 1 是 r¹；t = 1 時 r¹_1 已在 A 裡。兩段接成 r^s（s ∈ [0, ½] 用 G^{2s}、[½, 1] 用 H^{2s−1}）。")
    d.say(f"(x, s, t) ↦ r^s_t(x) 是連續映射的合成，所以連續；數值上相鄰 s 的最大差 ≈ L·Δs，L ≈ {L2:.3f}。")
    d.check(f"每個 r^s（{ns} 個 s）在 t = 0 是恆等", t0, 0.0)
    d.check("t = 1 落在 A（|z| = 1）", t1, 0.0)
    d.check("A 上的點對所有 s、t 不動；r^s_t 留在 X 裡", (fixA, outX), (0.0, 0.0))
    d.check("s = 0 是 r⁰、s = 1 是 r¹", ends, 0.0)
    d.check(f"第二種算法：s 方向連續 —— Δs 減半，相鄰 s 的最大差也減半（{j1:.4f} → {j2:.4f}；L 估計差 < 0.05）",
            (bool(0.45 < j2 / j1 < 0.55), bool(abs(L1 - L2) < 0.05)), (True, True))

    @d.plot(size=(5.4, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        _circle(ax, (0, 0), 1.0, color="k", lw=2.5)
        _circle(ax, (0, 0), 2.0, color="0.5", lw=1)
        z0 = 1.9 * np.exp(0.5j)
        tt = np.linspace(0, 1, 81)
        for j, s in enumerate((0.0, 0.25, 0.5, 0.75, 1.0)):
            pth = np.array([_ex13_family(np.array([z0]), s, t, c)[0] for t in tt])
            ax.plot(pth.real, pth.imag, color=PALETTE[j], lw=1.8, label=f"s = {s}")
            ax.plot(pth[-1].real, pth[-1].imag, "o", color=PALETTE[j])
        ax.plot(z0.real, z0.imag, "ko")
        ax.set_aspect("equal")
        ax.legend(loc="lower left", fontsize=7)
        ax.set_title("一點在 $r^s_t$ 下的路徑（t = 0 → 1）")


@demo("0.E", "習題 14：v − e + f = 2 的 S² 胞腔結構", pages="習題 14，pp. 18–20")
def ex14_sphere_vef(d, v=4, f=3, vmax=6, fmax=6):
    R = AC.sphere_vef(v, f)
    grid = [(a, b) for a in range(1, vmax + 1) for b in range(1, fmax + 1) if a + b >= 3]
    G = [AC.sphere_vef(a, b) for a, b in grid]
    d.value("(v, e, f)", (R["v"], R["e"], R["f"]))
    d.value("邊", R["edges"])
    d.say(f"v = {v}、f = {f} ⇒ e = v + f − 2 = {v + f - 2}。做法：v 個頂點連成一條路徑（樹，1 個面），在頂點 0 加 f − 1 個花瓣圈（每個多圍出 1 個面）。")
    d.say("面數用旋轉系統（每個頂點周圍半邊的逆時針順序）沿面追蹤數出來，不是用公式反推。")
    d.check("旋轉系統沿面追蹤數出 f 個面", R["f"], f)
    d.check("第二種算法：v − e + f = 2（e = v + f − 2），也就是 1 + (f − 1) 個面（樹 1 面＋每個圈 1 面）", (R["v"] - R["e"] + R["f"], R["e"]), (2, v + f - 2))
    d.check(f"網格 {len(grid)} 組 (v, f)（v ≤ {vmax}、f ≤ {fmax}）都數對面數", [r["f"] for r in G], [b for _, b in grid])
    d.check("網格上 χ 都是 2", [r["chi"] for r in G], [2] * len(grid))

    @d.plot(size=(6.0, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        Gr = AC.Graph(v, R["edges"], pos=np.c_[np.arange(v, dtype=float), np.zeros(v)])
        _draw_graph(ax, Gr, loop_r=0.45, base=PALETTE[0])
        ax.set_xlim(-1.6, v + 0.2)
        ax.set_ylim(-1.3, 1.3)
        _clean(ax)
        ax.set_title(f"v = {v}、e = {R['e']}、f = {R['f']}：路徑 ＋ {f - 1} 個花瓣（加上外面）")


@demo("0.E", "習題 15：S^∞ 的所有子複形", pages="習題 15，pp. 18–20")
def ex15_subcomplexes(d, N=3, Nmax=4):
    brute = set(AC.sinf_subcomplexes(N))
    struct = _subcomplexes_by_structure(N)
    d.value("個數", len(brute))
    d.say(f"S^N（每維兩個胞腔 eᵏ₊、eᵏ₋）的子複形 ⟺ 閉的胞腔集合：含 eᵏ± 就含整個 Sᵏ⁻¹。N = {N}：暴力列舉 2^{{2(N+1)}} 個子集。")
    d.say("答案：∅，以及每個 m ≤ N 的 Dᵐ₊ = Sᵐ⁻¹ ∪ eᵐ₊、Dᵐ₋、Sᵐ —— 共 3(N + 1) + 1 個；S^∞ 的子複形是這些（所有 N）再加上 S^∞ 自己。")
    d.check("暴力列舉的個數 = 3(N + 1) + 1", len(brute), 3 * (N + 1) + 1)
    d.check("第二種算法：照結構列出的 ∅、Dᵐ±、Sᵐ ＝ 暴力列舉", brute == struct, True)
    d.check(f"N = 0…{Nmax} 的個數都是 3(N + 1) + 1", [len(AC.sinf_subcomplexes(k)) for k in range(Nmax + 1)],
            [3 * (k + 1) + 1 for k in range(Nmax + 1)])

    @d.plot(size=(6.0, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        box = dict(boxstyle="round", fc="w", ec="0.5")
        ax.text(0, -1, "∅", ha="center", va="center", bbox=box)
        for m in range(N + 1):
            for xo in (-1.2, 1.2):
                ax.plot([xo, 0], [m, m], color="0.6", lw=0.8)
                ax.plot([0, xo], [m - 1, m], color="0.6", lw=0.8)
            for xo, lab in ((-1.2, f"$D^{m}_+$"), (0, f"$S^{m}$"), (1.2, f"$D^{m}_-$")):
                ax.text(xo, m, lab, ha="center", va="center", bbox=box)
        ax.set_xlim(-2, 2)
        ax.set_ylim(-1.6, N + 0.6)
        ax.axis("off")
        ax.set_title(f"$S^{N}$ 的子複形：3(N + 1) + 1 = {3 * (N + 1) + 1} 個（線：包含）")


@demo("0.E", "習題 16：S^∞ 可縮", pages="習題 16，pp. 18–20")
def ex16_sinf_contractible(d, dim=8, seed=9, samples=200, nt=41):
    rng = np.random.default_rng(seed)
    X = []
    for _ in range(samples):
        k = int(rng.integers(1, dim + 1))
        x = np.zeros(dim + 1)
        x[:k] = rng.normal(size=k)
        X.append(x / np.linalg.norm(x))
    ts = np.linspace(0, 1, nt)
    e1 = np.zeros(dim + 1)
    e1[0] = 1.0
    N1 = np.array([[np.linalg.norm(_sinf_path(x, t)[0]) for t in ts if t <= 0.5] for x in X])
    N2 = np.array([[np.linalg.norm(_sinf_path(x, t)[0]) for t in ts if t >= 0.5] for x in X])
    tau = np.array([2 * t for t in ts if t <= 0.5])
    ip = np.array([abs(float(np.dot(x, np.r_[0.0, x[:-1]]))) for x in X])
    lb = np.sqrt(((1 - tau) ** 2 + tau ** 2)[None, :] * (1 - ip)[:, None])
    start = max(float(np.abs(_sinf_path(x, 0.0)[1] - x).max()) for x in X)
    end = max(float(np.abs(_sinf_path(x, 1.0)[1] - e1).max()) for x in X)
    d.value("第一段最小範數", float(N1.min()))
    d.value("第二段最小範數", float(N2.min()))
    d.say("S^∞ = 有限多個座標非零的單位向量。第一段 (1 − τ)x + τ·Sx（Sx 右移一格）：Sx 的最後非零座標比 x 晚一格，兩者不平行 ⇒ 永不為 0。")
    d.say("第二段 (1 − τ)·Sx + τ·e₁：Sx ⊥ e₁ ⇒ 範數² = (1 − τ)² + τ² ≥ ½。兩段正規化後接起來，從恆等縮到常值 e₁。")
    d.check(f"第一段永不為 0（{samples} 個隨機有限向量 × {len(tau)} 個 τ）", bool(N1.min() > 0), True)
    d.check("第一段範數 ≥ √(((1 − τ)² + τ²)(1 − |⟨x, Sx⟩|)) > 0", bool(np.all(N1 >= lb - 1e-12) and lb.min() > 0), True)
    d.check("第二段的最小範數 = 1/√2（τ = ½）", float(N2.min()), 1 / math.sqrt(2))
    d.check("起點是 x", start, 0.0)
    d.check("第二種算法：終點是 e₁（與 x 無關 ⇒ 恆等零倫）", end, 0.0)

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        t1, t2 = [t for t in ts if t <= 0.5], [t for t in ts if t >= 0.5]
        for i in range(12):
            ax.plot(t1, N1[i], color=PALETTE[0], lw=0.9)
            ax.plot(t2, N2[i], color=PALETTE[1], lw=0.9)
        ax.axhline(1 / math.sqrt(2), color="k", ls="--", lw=0.8)
        ax.axvline(0.5, color="0.5", lw=0.6)
        ax.set_xlabel("t")
        ax.set_ylabel("正規化前的範數")
        ax.set_ylim(0, 1.05)
        ax.set_title("兩段直線同倫的範數（虛線 1/√2）；永不為 0")


@demo("0.E", "習題 18：S¹ * S¹ = S³", pages="習題 18，pp. 18–20")
def ex18_join_s1s1(d, seed=10, samples=200, mmax=3):
    rng = np.random.default_rng(seed)
    X = np.exp(1j * rng.uniform(0, TAU, samples))
    Y = np.exp(1j * rng.uniform(0, TAU, samples))
    T = rng.uniform(0.01, 0.99, samples)
    Zs = [AC.join_s1_s1(x, y, t) for x, y, t in zip(X, Y, T)]
    rt = max(max(abs(b[0] - x), abs(b[1] - y), abs(b[2] - t)) for b, x, y, t in zip((AC.join_s1_s1_inverse(z) for z in Zs), X, Y, T))
    nrm = max(abs(float(np.linalg.norm(z)) - 1) for z in Zs)
    Wv = rng.normal(size=(samples, 4))
    Wv /= np.linalg.norm(Wv, axis=1, keepdims=True)
    W2 = [np.array([w[0] + 1j * w[1], w[2] + 1j * w[3]]) for w in Wv]
    onto = max(float(np.abs(AC.join_s1_s1(*AC.join_s1_s1_inverse(z)) - z).max()) for z in W2)
    glue = max(float(np.abs(AC.join_s1_s1(x, Y[0], 0.0) - AC.join_s1_s1(x, Y[1], 0.0)).max())
               + float(np.abs(AC.join_s1_s1(X[0], y, 1.0) - AC.join_s1_s1(X[1], y, 1.0)).max()) for x, y in zip(X[:20], Y[:20]))
    J = AC.sphere(1).join(AC.sphere(1))
    mn = [(m, n) for m in range(mmax + 1) for n in range(mmax + 1)]
    d.value("S¹ * S¹ 的胞腔", J.c)
    d.say("S¹ * S¹ → S³ ⊂ ℂ²：(x, y, t) ↦ (cos(πt/2)·x, sin(πt/2)·y)；t = 0 端與 y 無關、t = 1 端與 x 無關，正好是聯的黏合。")
    d.say("反函數 z ↦ (z₁/|z₁|, z₂/|z₂|, (2/π)·atan2(|z₂|, |z₁|))；一般 Sᵐ * Sⁿ = Sᵐ⁺ⁿ⁺¹ 同理（ℝᵐ⁺¹ × ℝⁿ⁺¹ 的單位球）。")
    d.check("往返：反函數還原 (x, y, t)（200 個隨機點）", rt, 0.0, tol=1e-12)
    d.check("S³ 上的隨機點：正函數 ∘ 反函數 = 恆等（映成）", onto, 0.0, tol=1e-12)
    d.check("第二種算法：|z₁|² + |z₂|² = 1（像在 S³ 上）", nrm, 0.0, tol=1e-12)
    d.check("t = 0 與 y 無關、t = 1 與 x 無關（聯的黏合）", glue, 0.0)
    d.check("胞腔 (2, 3, 2, 1)：χ(S¹ * S¹) = 0 = χ(S³)", (str(J), J.chi), ("(2, 3, 2, 1)", AC.sphere(3).chi))
    d.check(f"Sᵐ * Sⁿ 與 Sᵐ⁺ⁿ⁺¹ 的 χ 相等（m, n ≤ {mmax}）", [AC.sphere(m).join(AC.sphere(n)).chi for m, n in mn],
            [AC.sphere(m + n + 1).chi for m, n in mn])

    @d.plot(size=(5.6, 5.2))
    def _(fig):
        ax = _ax3d(fig, elev=20)

        def stereo(z1, z2):
            return np.stack([z1.real, z1.imag, z2.real], -1) / (1 - z2.imag)[..., None]

        u = np.linspace(0, TAU, 41)
        U, V = np.meshgrid(u, u)
        for tt, col in ((0.3, PALETTE[0]), (0.5, PALETTE[2]), (0.7, PALETTE[1])):
            P = stereo(math.cos(math.pi * tt / 2) * np.exp(1j * U), math.sin(math.pi * tt / 2) * np.exp(1j * V))
            ax.plot_wireframe(P[..., 0], P[..., 1], P[..., 2], color=col, lw=0.4, rstride=2, cstride=2, alpha=0.7)
        c0 = stereo(np.exp(1j * u), 0 * u + 0j)
        ax.plot(*c0.T, color="k", lw=2)
        ax.plot([0, 0], [0, 0], [-3, 3], color="k", lw=2)
        _equal3d(ax, [[-3, -3, -3], [3, 3, 3]])
        ax.set_title("立體投影：t = 0.3、0.5、0.7 的環面；t = 0 的圓與 t = 1 的軸（黑）")


@demo("0.E", "習題 19：S² 沿 n 個圓黏 n 個 2 胞腔 ≃ ⋁ₙ₊₁S²", pages="習題 19，pp. 18–20")
def ex19_spheres(d, n=3, nmax=6):
    lat, mer = _ex19_cells(n, "latitude"), _ex19_cells(n, "meridian")
    ks = range(nmax + 1)
    d.value("緯圓：S² 部分、全部", (lat[0].c, lat[1].c))
    d.value("大圓：S² 部分、全部", (mer[0].c, mer[1].c))
    d.say(f"n = {n} 個圓：互不相交的緯圓 S² 部分 {lat[0]}；過兩極的大圓 {mer[0]}；再各黏 n 塊 2 胞腔。")
    d.say("沿圓黏的 2 胞腔：圓在 S² 裡零倫，黏貼映射同倫於常值 ⇒ 每塊變成一顆楔上的 S²（Prop 0.18），所以 ≃ ⋁ₙ₊₁S²。")
    d.check("S² 部分 V − E + F = 2（兩種擺法）", (lat[0].chi, mer[0].chi), (2, 2))
    d.check("緯圓的胞腔 → χ = n + 2", lat[1].chi, n + 2)
    d.check("過兩極的大圓 → 同一個 χ（與圓怎麼擺無關）", mer[1].chi, lat[1].chi)
    d.check(f"第二種算法：χ(⋁ₙ₊₁S²) = n + 2（n = 0…{nmax}，兩種擺法）",
            [(_ex19_cells(k, "latitude")[1].chi, _ex19_cells(k, "meridian")[1].chi) for k in ks], [(AC.bouquet(0, k + 1).chi,) * 2 for k in ks])

    @d.plot(size=(5.4, 5.0))
    def _(fig):
        ax = _ax3d(fig, elev=15)
        u = np.linspace(0, TAU, 49)
        U, V = np.meshgrid(u, np.linspace(-math.pi / 2, math.pi / 2, 25))
        ax.plot_wireframe(np.cos(V) * np.cos(U), np.cos(V) * np.sin(U), np.sin(V), color="0.75", lw=0.3)
        for j in range(n):
            z = -1 + 2 * (j + 1) / (n + 1)
            rr = math.sqrt(1 - z * z)
            col = PALETTE[j % len(PALETTE)]
            ax.plot(rr * np.cos(u), rr * np.sin(u), z + 0 * u, color=col, lw=2)
            Rg, Pg = np.meshgrid(np.linspace(0, rr, 6), u)
            ax.plot_surface(Rg * np.cos(Pg), Rg * np.sin(Pg), z + 0 * Rg, color=col, alpha=0.35, linewidth=0)
        _equal3d(ax, [[-1, -1, -1], [1, 1, 1]])
        ax.set_title(f"$S^2$ ∪ {n} 塊圓盤（沿緯圓）$\\simeq\\bigvee_{{{n + 1}}}S^2$")


@demo("0.E", "習題 21：兩兩至多交於一點的有限個球 ≃ ⋁S² ∨ ⋁S¹", pages="習題 21，pp. 18–20")
def ex21_sphere_union(d, k=6, extra=3, seed=11, trials=30):
    pts = _sphere_config(k, extra, random.Random(seed))
    X, G = _sphere_union_cells(k, pts), _incidence_graph(k, pts)
    m = G.circles
    rng = random.Random(seed + 1)
    rows = []
    for _ in range(trials):
        kk = rng.randint(1, 8)
        pp = _sphere_config(kk, rng.randint(0, 4), rng)
        GG = _incidence_graph(kk, pp)
        rows.append((kk, _sphere_union_cells(kk, pp), GG.circles, GG.components()))
    d.value("交點（各含哪些球）", [sorted(P) for P in pts])
    d.value("胞腔", X.c)
    d.value("圈秩 m", m)
    d.say(f"k = {k} 顆球、{len(pts)} 個交點（隨機，seed = {seed}）；每顆球上的 p 個交點用 p − 1 條弧連成樹 ⇒ 胞腔 {X}。")
    d.say("壓掉每顆球上的樹（可縮）⇒ 每顆球變成一顆楔上的 S²，剩下的是「球–交點」二部圖 ⇒ X ≃ ⋁ₖS² ∨ ⋁ₘS¹，m 是二部圖的圈秩。")
    d.check("配置合法：任兩顆球至多共用一點、聯集連通", (all(len(P & Q) <= 1 for P, Q in itertools.combinations(pts, 2)), G.components()), (True, 1))
    d.check("χ 由胞腔算 ＝ 排容 2k − Σ(交點的重數 − 1)", X.chi, 2 * k - sum(len(P) - 1 for P in pts))
    d.check(f"第二種算法：二部圖圈秩 m = {m}，χ(⋁ₖS² ∨ ⋁ₘS¹) ＝ χ(胞腔)", AC.bouquet(m, k).chi, X.chi)
    d.check("圈秩兩種算：E − V + 1 ＝ 壓掉生成樹後的圈數", G.collapse(G.spanning_tree())[1], m)
    d.check(f"{trials} 個隨機配置（1–8 顆球）都連通且 χ 一致", [(r[3], r[1].chi) for r in rows], [(1, AC.bouquet(r[2], r[0]).chi) for r in rows])

    @d.plot(size=(5.6, 5.2))
    def _(fig):
        from matplotlib.patches import Circle
        ax = fig.add_subplot()
        ang = TAU * np.arange(k) / k + math.pi / 2
        C = np.c_[np.cos(ang), np.sin(ang)] * 1.6
        for j, P in enumerate(pts):
            q = C[sorted(P)].mean(0) * (0.75 if len(P) == 2 else 0.5) + 0.06 * np.array([math.cos(j), math.sin(j)])
            for i in P:
                ax.plot([q[0], C[i, 0]], [q[1], C[i, 1]], color="0.55", lw=1)
            ax.plot(*q, "o", color="k", ms=5, zorder=4)
        for i in range(k):
            ax.add_patch(Circle(C[i], 0.32, fc=PALETTE[i % len(PALETTE)], ec="k", alpha=0.5, zorder=3))
            ax.text(*C[i], f"$S_{{{i}}}$", ha="center", va="center", zorder=5)
        ax.set_xlim(-2.3, 2.3)
        ax.set_ylim(-2.3, 2.3)
        _clean(ax)
        ax.set_title(f"球（圓）與交點（黑）：m = {m}，$X\\simeq\\bigvee_{{{k}}}S^2\\vee\\bigvee_{{{m}}}S^1$")


@demo("0.E", "習題 22：半平面上的圖繞邊線旋轉", pages="習題 22，pp. 18–20")
def ex22_revolution(d, graph="PENTA", k=2):
    G = _graph(graph)
    assert 1 <= k <= G.V and G.components() == 1, "要連通圖、且 1 ≤ k ≤ V（k = 0 時是 X × S¹，不是楔和）"
    axis = set(range(k))
    X = _revolution_cells(G, axis)
    m = G.collapse(G.spanning_tree("bfs"))[1]
    allk = [(_revolution_cells(G, set(range(kk))).chi, AC.bouquet(m, m + kk - 1).chi) for kk in range(1, G.V + 1)]
    d.value("胞腔", X.c)
    d.value("m", m)
    d.say(f"圖 {G.name or graph}（V = {G.V}、E = {G.E}）放在半平面，前 k = {k} 個頂點在邊線上；繞邊線轉一圈。")
    d.say("邊線外的頂點掃出圓、每條邊掃出圓柱面／圓盤／球面 ⇒ 胞腔 (V, V − k + E, E)，χ = k。")
    d.say("旋轉曲面 = X × S¹ 把 k 個圓 {aᵢ} × S¹ 各壓成一點：壓第一個 ≃ 黏一塊圓盤，得 (⋁ₘS¹) ⋊ S¹ ≃ ⋁ₘS¹ ∨ ⋁ₘS²；")
    d.say(f"其餘 k − 1 個圓這時已零倫，壓掉各多一顆 S² ⇒ ≃ ⋁ₘS¹ ∨ ⋁ₘ₊ₖ₋₁S²，m = E − V + 1 = {m}（k = 0 時是 X × S¹）。")
    d.check("胞腔 (V, V − k + E, E)", str(X), str(AC.Cells(G.V, G.V - k + G.E, G.E)))
    d.check("χ = k", X.chi, k)
    d.check(f"第二種算法：m = {m}（壓掉生成樹），χ(⋁ₘS¹ ∨ ⋁ₘ₊ₖ₋₁S²) ＝ χ(胞腔)", AC.bouquet(m, m + k - 1).chi, X.chi)
    d.check(f"k = 1…{G.V} 都一致", [a for a, _ in allk], [b for _, b in allk])

    @d.plot(size=(8.0, 4.0))
    def _(fig):
        P = np.array(G.pos, float)
        off = [v for v in range(G.V) if v not in axis]
        x0 = min(P[off, 0]) if off else 0.0
        Q = np.c_[np.where([v in axis for v in range(G.V)], 0.0, P[:, 0] - x0 + 0.4), P[:, 1]]
        paths = []
        for a, b in G.edges:
            if a in axis and b in axis:
                yc, rr = (Q[a, 1] + Q[b, 1]) / 2, abs(Q[a, 1] - Q[b, 1]) / 2
                ph = np.linspace(0, math.pi, 30)
                sgn = 1 if Q[a, 1] > Q[b, 1] else -1
                paths.append(np.c_[rr * np.sin(ph) + 0.15 * np.sin(ph), yc + sgn * rr * np.cos(ph)])
            else:
                paths.append(np.linspace(Q[a], Q[b], 30))
        ax = fig.add_subplot(1, 2, 1)
        ax.axvline(0, color="k", lw=1.5)
        ax.fill_between([0, Q[:, 0].max() + 0.5], Q[:, 1].min() - 0.4, Q[:, 1].max() + 0.4, color=PALETTE[0], alpha=0.08)
        for p in paths:
            ax.plot(*p.T, color=PALETTE[0], lw=2)
        ax.scatter(*Q.T, color=["k" if v not in axis else PALETTE[1] for v in range(G.V)], zorder=4)
        ax.set_aspect("equal")
        ax.set_title(f"半平面上的圖（紅：在邊線上，k = {k}）")
        ax2 = _ax3d(fig, 122, elev=15)
        phi = np.linspace(0, TAU, 37)
        for p in paths:
            Rg, Ph = np.meshgrid(p[:, 0], phi)
            Zg = np.tile(p[:, 1], (len(phi), 1))
            ax2.plot_surface(Rg * np.cos(Ph), Rg * np.sin(Ph), Zg, color=PALETTE[0], alpha=0.25, linewidth=0)
            ax2.plot(p[:, 0], 0 * p[:, 0], p[:, 1], color="k", lw=1.5)
        A = np.vstack(paths)
        rmax, z0, z1 = float(A[:, 0].max()), float(A[:, 1].min()), float(A[:, 1].max())
        ax2.plot([0, 0], [0, 0], [z0 - 0.2, z1 + 0.2], color=PALETTE[1], lw=2)
        _equal3d(ax2, [[-rmax, -rmax, z0], [rmax, rmax, z1]])
        ax2.set_title(f"旋轉曲面：χ = {k}")


@demo("0.E", "習題 24：X * Y ≃ S(X ∧ Y)", pages="習題 24，pp. 18–20")
def ex24_join_smash(d, seed=12, trials=20):
    rng = random.Random(seed)
    pairs = [(_rand_cells(rng), _rand_cells(rng)) for _ in range(trials)]
    rows = []
    for X, Y in pairs:
        J = X.join(Y)
        sub = _lin((1, X.cone()), (1, Y.cone()), (-1, AC.interval()))          # X*{y₀} ∪ {x₀}*Y：兩個錐交於線段 x₀*y₀
        S = X.smash(Y).suspension()
        rows.append((J, J.quotient(sub), S, S.quotient(AC.point().smash(AC.point()).suspension())))
    d.value("第一組：X、Y", (pairs[0][0].c, pairs[0][1].c))
    d.value("第一組：兩個商", (rows[0][1].c, rows[0][3].c))
    d.say("X * Y 壓掉 X * {y₀} ∪ {x₀} * Y（兩個錐交於一條線段，可縮）；S(X ∧ Y) 壓掉 S({x₀} ∧ {y₀})（一條線段，可縮）。")
    d.say("書上：兩個商同胚 ⇒ X * Y ≃ S(X ∧ Y)。這裡核對兩個商的胞腔逐項相等：1 + t·(P_X·P_Y − P_X − P_Y + 1)。")
    d.check(f"χ(X * Y) = χ(S(X ∧ Y))（{trials} 對隨機胞腔數）", [r[0].chi for r in rows], [r[2].chi for r in rows])
    d.check("第二種算法：兩個商的胞腔逐項相等（書上的同胚）", [str(r[1]) for r in rows], [str(r[3]) for r in rows])
    d.check("χ(X * Y) = χX + χY − χX·χY", [r[0].chi for r in rows], [X.chi + Y.chi - X.chi * Y.chi for X, Y in pairs])
    d.check("壓掉的子複形 χ = 1（可縮）", [_lin((1, X.cone()), (1, Y.cone()), (-1, AC.interval())).chi for X, Y in pairs], [1] * trials)

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        xs, ys = [r[0].chi for r in rows], [r[2].chi for r in rows]
        ax.scatter(xs, ys, color=PALETTE[3], zorder=3)
        lim = [min(xs + ys) - 1, max(xs + ys) + 1]
        ax.plot(lim, lim, "k--", lw=0.8)
        ax.set_xlabel("χ(X * Y)")
        ax.set_ylabel("χ(S(X ∧ Y))")
        ax.set_title(f"{trials} 對隨機胞腔數：兩個商的胞腔逐項相等")


@demo("0.E", "習題 25：圖的懸垂 ≃ ⋁S¹ ∨ ⋁S²", pages="習題 25，pp. 18–20")
def ex25_suspension_graph(d, seed=13, trials=20):
    rng = random.Random(seed)
    rows = []
    for _ in range(trials):
        G, c = _rand_graph(rng)
        comps = _components(G)
        msum = 0
        for vs in comps:
            idx = {v: i for i, v in enumerate(vs)}
            msum += AC.Graph(len(vs), [(idx[a], idx[b]) for a, b in G.edges if a in idx]).circles
        rows.append(dict(G=G, c=c, nc=len(comps), SX=AC.Cells(G.V, G.E).suspension(), msum=msum))
    r0 = rows[0]
    d.value("第一個圖 (V, E, c)", (r0["G"].V, r0["G"].E, r0["c"]))
    d.value("SX 的胞腔", r0["SX"].c)
    d.say("X 是有 c 個分支的圖：SX 的兩個錐點把各分支的懸垂 SX_α 串起來 ⇒ SX ≃ Y ∨ ⋁_α SX_α，Y 是 2 點 c 邊的圖 ≃ ⋁_{c−1}S¹。")
    d.say("連通圖 X_α ≃ ⋁_{m_α}S¹ ⇒ SX_α ≃ ⋁_{m_α}S²；所以 SX ≃ ⋁_{c−1}S¹ ∨ ⋁_{E−V+c}S²。")
    d.check(f"分支數：AC 的 components() ＝ 本檔的 BFS ＝ 生成時的 c（{trials} 個隨機圖）", [(r["G"].components(), r["nc"]) for r in rows],
            [(r["c"], r["c"]) for r in rows])
    d.check("χ(SX) = 2 − χ(X)（懸垂的胞腔 (2, V, E)）", [r["SX"].chi for r in rows], [2 - r["G"].chi for r in rows])
    d.check("第二種算法：χ(⋁_{c−1}S¹ ∨ ⋁_{Σm_α}S²)（逐分支算圈秩）＝ χ(SX)", [AC.bouquet(r["nc"] - 1, r["msum"]).chi for r in rows],
            [r["SX"].chi for r in rows])
    d.check("Σ 分支圈秩 ＝ E − V + c", [r["msum"] for r in rows], [r["G"].circles for r in rows])

    @d.plot(size=(7.0, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        G = r0["G"]
        _draw_graph(ax, G, base=PALETTE[0], loop_r=0.3)
        _clean(ax)
        ax.set_title(f"V = {G.V}、E = {G.E}、c = {r0['nc']}：$SX\\simeq\\bigvee_{{{r0['nc'] - 1}}}S^1\\vee\\bigvee_{{{r0['msum']}}}S^2$")


@demo("0.E", "習題 29：Prop 0.16 的延拓在一個胞腔上的路徑", pages="習題 29，pp. 18–20")
def ex29_extension(d, x=(0.6, 0.2), nt=201):
    f0, F = _ex29_maps()
    x = np.asarray(x, float)
    r = float(np.linalg.norm(x))
    ts = np.linspace(0, 1, nt)
    path = np.array([AC.ex29_path(x, t, f0, F) for t in ts])
    grid = [rho * np.array([math.cos(ph), math.sin(ph)]) for rho in np.linspace(0, 1, 6) for ph in np.linspace(0, TAU, 9)]
    e_t0 = max(float(np.abs(AC.ex29_path(y, 0.0, f0, F) - f0(y)).max()) for y in grid)
    bd = [np.array([math.cos(ph), math.sin(ph)]) for ph in np.linspace(0, TAU, 13)]
    e_bd = max(float(np.abs(AC.ex29_path(y, t, f0, F) - F(y, t)).max()) for y in bd for t in ts[::20])
    sw = []
    for rho in np.linspace(0.5, 1.0, 6):
        for ph in np.linspace(0, TAU, 7):
            y, tsw = rho * np.array([math.cos(ph), math.sin(ph)]), 2 - 2 * rho
            sw.append(float(np.abs(f0(2 * y / (2 - tsw)) - F(y / rho, 2 - (2 - tsw) / rho)).max()))
    jump = float(np.linalg.norm(np.diff(path, axis=0), axis=1).max())
    d.value("路徑", path)
    d.value("換段時刻 t* = 2 − 2|x|", 2 - 2 * r)
    d.say("X = Dⁿ、A = ∂Dⁿ（只黏一個胞腔）。延拓 f̃_t(x) = (f₀ ∪ F)(r(x, t))，r 是從 (0, 2) 的徑向投影（Prop 0.16）。")
    d.say("t ≤ 2 − 2|x|：f₀(2x/(2 − t))，在底面沿半徑往外走；之後 F(x/|x|, 2 − (2 − t)/|x|)，在側面往上爬（|x| < ½ 時整段都在底面）。")
    d.say(f"例子：f₀ = 包含 D² ↪ ℝ²、F(y, s) = (1 + s)·R(πs/3)·y；x = {tuple(x)}，|x| = {r:.4f}，換段在 t* = {2 - 2 * r:.4f}。")
    d.check("t = 0：延拓 = f₀（D² 上的網格）", e_t0, 0.0)
    d.check("∂D² 上 = 給的同倫 F", e_bd, 0.0)
    d.check("第二種算法：換段處 t = 2 − 2|x| 兩式相等（½ ≤ |x| ≤ 1 的網格）", max(sw), 0.0)
    d.check(f"x = {tuple(x)} 的路徑數值連續（相鄰 t 的最大跳動 {jump:.4f} < 0.05）", bool(jump < 0.05), True)

    @d.plot(size=(5.6, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        _circle(ax, (0, 0), 1.0, color="k", lw=1.5)
        u = x / r if r > 0 else np.array([1.0, 0.0])
        for j, rho in enumerate((0.25, 0.5, 0.75, 1.0)):
            pth = np.array([AC.ex29_path(rho * u, t, f0, F) for t in ts])
            ax.plot(*pth.T, color=PALETTE[j], lw=1.2, label=f"|x| = {rho}")
        ax.plot(*path.T, color=PALETTE[1], lw=2.5, label=f"x = {tuple(x)}")
        if 0 <= 2 - 2 * r <= 1:
            ax.plot(*AC.ex29_path(x, 2 - 2 * r, f0, F), "ko", ms=5)
        ax.plot(*x, "o", color=PALETTE[1])
        ax.set_aspect("equal")
        ax.legend(loc="lower left", fontsize=7)
        ax.set_title("$\\tilde f_t(x)$：沿半徑到 ∂D²，再跟著 F 轉出去")
