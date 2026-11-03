# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_cells.py 複製；請改 hatcher_at 那份再同步。
"""
at_cells.py —— Hatcher《Algebraic Topology》第 0 章的數學（純 Python＋numpy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_cells.py            自我測試 check()（約 1 秒），最後印出「at_cells：…全部驗證通過」
    python utils/at_cells.py --summary  另外印出 A001–A008 畫面上的每一個數字（screen_numbers()）
場景、講義（notes\\ch0\\make_figs.py）、演示庫（codes\\demos\\ch0.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
畫圖元件在 utils/at_draw.py（它用這裡的參數式）。式子與書頁、行號見 ref\\md\\ch0_formulas.md。

一、胞腔計數與歐拉示性數 χ（各維胞腔數 c0, c1, c2, … 看成多項式 P(t) = c0 + c1·t + c2·t² + …）
    Cells(1, 2, 1)、Cells.of(seq)     .c（tuple）、.chi、.dim、.total、X[k]、str(X) → "(1, 2, 1)"、X.chi_tex() → "1-2+1"
    X + Y          不交聯集
    X * Y          積（P_X·P_Y：胞腔 e^m × e^n）
    X.wedge(Y)     楔和（P_X + P_Y − 1；兩邊各有一個 0 胞腔當基點）
    X.quotient(A)  X/A（A 是子複形的胞腔數：P_X − P_A + 1）
    X.suspension() SX（2 + t·P_X）       X.cone() CX（1 + P_X + t·P_X）      X.reduced_suspension() ΣX（1 + t·(P_X − 1)）
    X.join(Y)      X*Y（P_X + P_Y + t·P_X·P_Y）     X.smash(Y)  X∧Y（P_X·P_Y − P_X − P_Y + 2）
    標準空間：point()、interval()、disk(n)、sphere(n)（e⁰∪eⁿ）、sphere2(n)（每維兩個；每個 Sᵏ 都是子複形）、rp(n)、cp(n)、
      surface(g)（M_g：1、2g、1）、nonorientable(h)（N_h：1、h、1）、bouquet(circles, spheres)（一點上的圓與球）、
      torus_with_disks(n)（例 0.9 的 X）、necklace(n)（Y）、bead_string(n)（Z；n = 1 就是例 0.8 的 X）、
      house_two_rooms()（書上數的 29、51、23）、two_hole_disk()（3、5、1）、mobius_band()、annulus()
二、多邊形的邊字（A003）
    parse_word("a b a^-1 b^-1") → [("a", 1), ("b", 1), ("a", -1), ("b", -1)]（也收 "a'"、"a^{-1}"）
    word_tex(w) → "ab a^{-1}…"、word_str(w)、surface_word(g)（a1 b1 a1⁻¹ b1⁻¹ …）、nonorientable_word(h)（c1 c1 c2 c2 …）
    vertex_classes(w, method="uf" 聯集–查找 | "trace" 半邊追蹤) → 頂點類（角的編號，角 i ＝ 第 i 條邊的起點，逆時針）
    polygon_surface(w) → dict(V, E, F, chi, orientable, boundary（邊界圓數）, genus, name（TeX）, zh（中文名）, classes)
    只出現一次的字母是邊界邊（例：Möbius 帶 "b a c a"、圓柱面 "b a c a^-1"）。
三、圖（A001、A002、A006）
    Graph(n, edges, pos=None, name="")：.V、.E、.chi、.components()、.spanning_tree("bfs" | "kruskal")（樹邊的編號）、
      .collapse(tree) → (剩下的頂點數, 變成圈的邊數)、.circles（E − V + 分支數 ＝ 壓掉生成樹後剩幾個圓）
    THETA、EIGHT、GLASSES（三種圖，例 0.7）、PENTA（5 頂點 6 邊）、K4、letter_graph(ch)（A B C D O P Q R X 的細字母）
四、幾何（numpy；at_draw 與場景都用這裡的式子）
    LETTER_STROKES[ch]（細字母的筆畫，局部座標 y ∈ [−1, 1]）、LETTER_W（粗字母的半寬）、
    nearest_on_strokes(strokes, x) → (π(x), 距離)、retract(strokes, x, t) = (1−t)x + tπ(x)、
    letter_fibres(strokes, w, spacing) → (B, P)：粗字母外緣的樣本點 B 與它在細字母上的終點 P = π(B)（只取 π 唯一的點）、
    A001_SAMPLE（粗 A 外緣上的一點：距離 w，t = 1/2 時 w/2）
    two_hole_fibres(kind)（kind = "theta" | "eight" | "glasses"）→ dict(graph, verts, outer, outer_img, holes, holes_img)：
      同一個兩洞圓盤（TWO_HOLE 的尺寸）沿纖維縮到三種圖；時刻 t 的外框 (1−t)·outer + t·outer_img、洞 (1−t)·hole + t·hole_img
    line_homotopy(f0, f1)(s, t)、A002_F0、A002_F1（端點固定的直線同倫）
    曲面：torus_point/torus_normal(u, v, R, r)、sphere_point(u, v, r)、mobius_point(u, v, R)（v ∈ [−w, w]，w → 0 縮到中心圓）、
      roll_point(u, v, s, R, r, L)（u, v ∈ [−π, π]；s ∈ [0, 1] 正方形捲成圓柱、[1, 2] 圓柱彎成環面）、surface_normal(f, u, v)、
      disk_to_sphere(rho, phi, s, L)（s = 1 時 ∂D² 收成一點：D²/∂D² = S²）、cp_normalize(v)（Cⁿ⁺¹ 的單位向量 → D^{2n}_+）、
      join_point(x, y, t)、cube_point(x, y, t)、cube_to_tetra(x, y, t, s)（立方體相對兩面壓成線段 → 四面體 I*I）、
      OCTA_VERTS、OCTA_FACES（S⁰*S⁰*S⁰）、join_simplex_counts(n)
    radial_retract(x, s)（Prop 0.16：從 (0, 2) 徑向投影 Dⁿ×I → Dⁿ×{0} ∪ ∂Dⁿ×I；x 可為純量或向量）、
      radial_retract_exact(x, s)（n = 1，Fraction）、skeleton_interval(n) = [1/2^{n+1}, 1/2^n]
    attach_map(k, theta, slide)（z ↦ e^{i·slide}·z^k）、degree_unwrap(k, slide)、degree_count(k, slide)、slide_angles(n, t)、
      sn_si(n, i) → (Sⁿ/Sⁱ, Sⁿ ∨ Sⁱ⁺¹) 的胞腔數（例 0.14）
五、習題的算法（導讀與演示庫用）
    ex1_retract(p, t)（環面去一點 → S¹∨S¹，正方形模型）、ex2_retract(x, t)、sphere_vef(v, f)（習題 14：旋轉系統數面）、
    sinf_subcomplexes(N)（習題 15）、join_s1_s1(x, y, t) / join_s1_s1_inverse(z)（習題 18）、ex29_path(x, t, f0, F)（習題 29）
六、screen_numbers() → {幕: {名稱: 值}}；check()
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction

import numpy as np

PI = math.pi
TAU = 2 * math.pi


# =============================================================================
# 一、胞腔計數與 χ
# =============================================================================
class Cells:
    """有限 CW 複形各維的胞腔數 (c0, c1, …)；運算照胞腔結構的多項式公式。"""
    __slots__ = ("c",)

    def __init__(self, *counts: int):
        c = [int(x) for x in counts] or [0]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        if any(x < 0 for x in c):
            raise ValueError(f"胞腔數不能是負的：{c}")
        self.c = tuple(c)

    @classmethod
    def of(cls, seq) -> "Cells":
        return cls(*seq)

    def __getitem__(self, k: int) -> int:
        return self.c[k] if 0 <= k < len(self.c) else 0

    @property
    def dim(self) -> int:
        return len(self.c) - 1

    @property
    def total(self) -> int:
        return sum(self.c)

    @property
    def chi(self) -> int:
        return sum((-1) ** k * x for k, x in enumerate(self.c))

    def chi_tex(self) -> str:
        """交錯和的字串（略去 0）：(29, 51, 23) → "29-51+23"；(1, 0, 1) → "1+1"。"""
        out = ""
        for k, x in enumerate(self.c):
            if x == 0:
                continue
            sign = "-" if k % 2 else ("+" if out else "")
            out += f"{sign}{x}"
        return out or "0"

    def __eq__(self, o) -> bool:
        return isinstance(o, Cells) and self.c == o.c

    def __hash__(self):
        return hash(self.c)

    def __repr__(self) -> str:
        return "Cells(" + ", ".join(map(str, self.c)) + ")"

    def __str__(self) -> str:
        return "(" + ", ".join(map(str, self.c)) + ")"

    @staticmethod
    def _lin(*terms) -> "Cells":
        n = max(len(x.c) for _, x in terms)
        out = [0] * n
        for a, x in terms:
            for k, v in enumerate(x.c):
                out[k] += a * v
        return Cells(*out)

    def __add__(self, o: "Cells") -> "Cells":
        return Cells._lin((1, self), (1, o))

    def __mul__(self, o: "Cells") -> "Cells":
        out = [0] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                out[i + j] += a * b
        return Cells(*out)

    def shift(self, k: int = 1) -> "Cells":
        """乘上 t^k（每個胞腔升 k 維）。"""
        return Cells(*([0] * k + list(self.c)))

    def wedge(self, o: "Cells") -> "Cells":
        assert self[0] >= 1 and o[0] >= 1, "楔和要兩邊都有 0 胞腔當基點"
        return Cells._lin((1, self), (1, o), (-1, point()))

    def quotient(self, A: "Cells") -> "Cells":
        return Cells._lin((1, self), (-1, A), (1, point()))

    def suspension(self) -> "Cells":
        return Cells(2) + self.shift()

    def cone(self) -> "Cells":
        return point() + self + self.shift()

    def reduced_suspension(self) -> "Cells":
        assert self[0] >= 1
        return point() + Cells._lin((1, self), (-1, point())).shift()

    def join(self, o: "Cells") -> "Cells":
        return self + o + (self * o).shift()

    def smash(self, o: "Cells") -> "Cells":
        assert self[0] >= 1 and o[0] >= 1
        return Cells._lin((1, self * o), (-1, self), (-1, o), (2, point()))


def point() -> Cells:
    return Cells(1)


def interval() -> Cells:
    return Cells(2, 1)


def sphere(n: int) -> Cells:
    """Sⁿ = e⁰ ∪ eⁿ（例 0.3）；S⁰ 是兩點。"""
    return Cells(2) if n == 0 else Cells(*([1] + [0] * (n - 1) + [1]))


def sphere2(n: int) -> Cells:
    """Sⁿ 的另一種結構：每維兩個胞腔（Sᵏ 由赤道 Sᵏ⁻¹ 黏兩個 k 維胞腔，p. 7）。"""
    return Cells(*([2] * (n + 1)))


def disk(n: int) -> Cells:
    """Dⁿ = Sⁿ⁻¹（最少胞腔）∪ eⁿ。"""
    if n == 0:
        return point()
    if n == 1:
        return interval()
    return sphere(n - 1) + Cells(*([0] * n + [1]))


def rp(n: int) -> Cells:
    return Cells(*([1] * (n + 1)))


def cp(n: int) -> Cells:
    return Cells(*[1 if k % 2 == 0 else 0 for k in range(2 * n + 1)])


def surface(g: int) -> Cells:
    return sphere(2) if g == 0 else Cells(1, 2 * g, 1)


def nonorientable(h: int) -> Cells:
    assert h >= 1
    return Cells(1, h, 1)


def bouquet(circles: int = 0, spheres: int = 0) -> Cells:
    return Cells(1, circles, spheres)


def torus_with_disks(n: int) -> Cells:
    """例 0.9 的 X：0 胞腔＝經線與 n 個經圓盤的交點；1 胞腔＝經線的 n 段＋n 個圓盤的邊界；2 胞腔＝環面的 n 塊＋n 個圓盤內部。"""
    return Cells(n, 2 * n, 2 * n)


def necklace(n: int) -> Cells:
    """例 0.9 的 Y：n 顆球，各與左右相切（n 個切點；每顆球一條連接兩切點的弧＋其餘一塊 2 胞腔）。"""
    return Cells(n, n, n)


def bead_string(n: int) -> Cells:
    """例 0.9 的 Z：一串 n 顆珠子（n−1 個切點）＋一條繩子連接兩端（繩子 2 個端點、1 條邊）；每顆球一條弧＋一塊 2 胞腔。"""
    return Cells(n + 1, n + 1, n)


def house_two_rooms() -> Cells:
    return Cells(29, 51, 23)          # 書上數的（例 0.2，p. 6）；程式不重算分法


def two_hole_disk() -> Cells:
    """兩洞圓盤：外圓、兩個洞的圓各 1 點 1 邊，兩條切口（外圓的點連到兩個洞），切開後剩一塊圓盤。"""
    return Cells(3, 5, 1)


def mobius_band() -> Cells:
    return Cells(2, 3, 1)


def annulus() -> Cells:
    return Cells(2, 3, 1)


# =============================================================================
# 二、多邊形的邊字
# =============================================================================
def parse_word(word) -> list[tuple[str, int]]:
    if not isinstance(word, str):
        return [(str(x), int(e)) for x, e in word]
    out = []
    for tok in word.replace(",", " ").split():
        e = 1
        for suf in ("^{-1}", "^-1", "'", "⁻¹"):
            if tok.endswith(suf):
                tok, e = tok[: -len(suf)], -1
                break
        if not tok:
            raise ValueError(f"邊字有空的字母：{word!r}")
        out.append((tok, e))
    return out


def letter_tex(x: str) -> str:
    """字母的 TeX：a → a、a1 → a_{1}、c12 → c_{12}。"""
    return x[0] + (f"_{{{x[1:]}}}" if len(x) > 1 else "")


def word_tex(word) -> str:
    return "".join(letter_tex(x) + ("^{-1}" if e < 0 else "") for x, e in parse_word(word))


def word_str(word) -> str:
    return " ".join(x + ("^-1" if e < 0 else "") for x, e in parse_word(word))


def surface_word(g: int) -> list[tuple[str, int]]:
    if g == 0:
        return [("a", 1), ("a", -1)]
    return [(f"{x}{i}", e) for i in range(1, g + 1) for x, e in (("a", 1), ("b", 1), ("a", -1), ("b", -1))]


def nonorientable_word(h: int) -> list[tuple[str, int]]:
    return [(f"c{i}", 1) for i in range(1, h + 1) for _ in range(2)]


def _occurrences(w) -> dict:
    occ = {}
    for i, (x, _) in enumerate(w):
        occ.setdefault(x, []).append(i)
    for x, idx in occ.items():
        if len(idx) > 2:
            raise ValueError(f"字母 {x} 出現 {len(idx)} 次（每個字母最多兩次）")
    return occ


def _tail_head(w, i: int) -> tuple[int, int]:
    """第 i 條邊（從角 i 到角 i+1）照黏合方向的（尾, 頭）角。"""
    k = len(w)
    s, t = i, (i + 1) % k
    return (s, t) if w[i][1] > 0 else (t, s)


def vertex_classes(word, method: str = "uf") -> list[list[int]]:
    """多邊形的角（頂點）黏合後的類。method="uf"：每對同字母的邊把尾黏尾、頭黏頭（聯集–查找）；
    method="trace"：在「半邊端點」上交替走 α（同一個角的另一條邊）與 β（黏到的那條邊的對應端點），每個軌道是一個頂點。"""
    w = parse_word(word)
    k = len(w)
    occ = _occurrences(w)
    if method == "uf":
        parent = list(range(k))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for idx in occ.values():
            if len(idx) == 2:
                (t1, h1), (t2, h2) = _tail_head(w, idx[0]), _tail_head(w, idx[1])
                for a, b in ((t1, t2), (h1, h2)):
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        parent[ra] = rb
        groups: dict[int, list[int]] = {}
        for c in range(k):
            groups.setdefault(find(c), []).append(c)
        classes = [sorted(g) for g in groups.values()]
    elif method == "trace":
        def alpha(h):                       # (i, 0) 是邊 i 的起點（角 i）；(i, 1) 是終點（角 i+1）
            i, end = h
            return ((i - 1) % k, 1) if end == 0 else ((i + 1) % k, 0)

        def beta(h):
            i, end = h
            idx = occ[w[i][0]]
            if len(idx) == 1:
                return None                 # 邊界邊：沒有黏
            j = idx[1] if idx[0] == i else idx[0]
            is_tail = (end == 0) == (w[i][1] > 0)
            j_tail_end = 0 if w[j][1] > 0 else 1
            return (j, j_tail_end if is_tail else 1 - j_tail_end)

        seen, classes = set(), []
        for i in range(k):
            if (i, 0) in seen:
                continue
            orbit, frontier = {(i, 0)}, [(i, 0)]
            while frontier:                 # 沿 α、β 走到底（邊界頂點的軌道是一條鏈，不是圈）
                h = frontier.pop()
                for nb in (alpha(h), beta(h)):
                    if nb is not None and nb not in orbit:
                        orbit.add(nb)
                        frontier.append(nb)
            seen |= orbit
            classes.append(sorted({c if e == 0 else (c + 1) % k for c, e in orbit}))
    else:
        raise ValueError(method)
    return sorted(classes)


def polygon_surface(word) -> dict:
    """把多邊形依邊字黏起來：V（頂點類數）、E（字母數）、F = 1、χ、可定向性、邊界圓數、虧格與名稱。"""
    w = parse_word(word)
    occ = _occurrences(w)
    classes = vertex_classes(w, "uf")
    V, E, F = len(classes), len(occ), 1
    chi = V - E + F
    orientable = all(w[idx[0]][1] == -w[idx[1]][1] for idx in occ.values() if len(idx) == 2)
    bletters = [x for x, idx in occ.items() if len(idx) == 1]
    b = 0
    if bletters:
        cls_of = {c: n for n, cl in enumerate(classes) for c in cl}
        bg = Graph(V, [tuple(cls_of[c] for c in _tail_head(w, occ[x][0])) for x in bletters])
        used = {v for e in bg.edges for v in e}
        b = len({bg._find_all()[v] for v in used})
    if orientable:
        genus = (2 - chi - b) // 2
        assert 2 - 2 * genus - b == chi
        name, zh_name = {(0, 0): ("S^2", "球面"), (1, 0): ("T^2", "環面"), (0, 1): ("D^2", "圓盤"),
                         (0, 2): ("S^1\\times I", "圓柱面")}.get((genus, b), (f"M_{{{genus}}}", f"虧格 {genus} 的可定向曲面"))
    else:
        genus = 2 - chi - b
        name, zh_name = {(1, 0): ("\\mathbb{R}P^2", "射影平面"), (2, 0): ("K", "Klein 瓶"),
                         (1, 1): ("\\text{M\\\"obius}", "Möbius 帶")}.get((genus, b), (f"N_{{{genus}}}", f"{genus} 個交叉帽的曲面"))
    return dict(word=w, tex=word_tex(w), V=V, E=E, F=F, chi=chi, orientable=orientable, boundary=b, genus=genus,
                name=name, zh=zh_name, classes=classes)


# =============================================================================
# 三、圖
# =============================================================================
class Graph:
    """有限圖（可有圈與重邊）：頂點 0..n−1、邊 (a, b)。pos 是畫圖用的座標（可省略）。"""

    def __init__(self, n: int, edges, pos=None, name: str = ""):
        self.n = int(n)
        self.edges = [tuple(int(v) for v in e) for e in edges]
        self.pos = None if pos is None else np.asarray(pos, dtype=float)
        self.name = name

    @property
    def V(self) -> int:
        return self.n

    @property
    def E(self) -> int:
        return len(self.edges)

    @property
    def chi(self) -> int:
        return self.V - self.E

    def _find_all(self) -> list[int]:
        parent = list(range(self.n))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for a, b in self.edges:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        return [find(v) for v in range(self.n)]

    def components(self) -> int:
        return len(set(self._find_all()))

    @property
    def circles(self) -> int:
        """E − V + 分支數（圈秩）：壓掉生成樹之後剩下的圓數。"""
        return self.E - self.V + self.components()

    def spanning_tree(self, method: str = "bfs") -> list[int]:
        """生成樹（不連通就是生成森林）的邊編號。bfs：從 0 號頂點廣度優先；kruskal：邊依長度（沒有座標就依編號倒序）加入。"""
        if method == "bfs":
            adj: dict[int, list[tuple[int, int]]] = {v: [] for v in range(self.n)}
            for i, (a, b) in enumerate(self.edges):
                if a != b:
                    adj[a].append((b, i))
                    adj[b].append((a, i))
            seen, tree = set(), []
            for root in range(self.n):
                if root in seen:
                    continue
                seen.add(root)
                queue = [root]
                while queue:
                    v = queue.pop(0)
                    for u, i in adj[v]:
                        if u not in seen:
                            seen.add(u)
                            tree.append(i)
                            queue.append(u)
            return sorted(tree)
        if method == "kruskal":
            if self.pos is not None:
                order = sorted(range(self.E), key=lambda i: (float(np.linalg.norm(self.pos[self.edges[i][0]] - self.pos[self.edges[i][1]])), i))
            else:
                order = list(range(self.E))[::-1]
            parent = list(range(self.n))

            def find(a):
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                return a

            tree = []
            for i in order:
                a, b = self.edges[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
                    tree.append(i)
            return sorted(tree)
        raise ValueError(method)

    def collapse(self, tree) -> tuple[int, int]:
        """把 tree 的邊壓成點（逐條收縮）：回傳（剩下的頂點數, 變成圈的邊數）。"""
        parent = list(range(self.n))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for i in tree:
            a, b = self.edges[i]
            ra, rb = find(a), find(b)
            assert ra != rb, "樹邊不能成圈"
            parent[ra] = rb
        rest = [e for i, e in enumerate(self.edges) if i not in set(tree)]
        loops = sum(find(a) == find(b) for a, b in rest)
        return len({find(v) for v in range(self.n)}), loops


TWO_HOLE = dict(a=1.0, R=0.9, h=0.25, rho=0.55, L8=1.75)     # 兩洞圓盤：洞心 (±a, 0)，外框是半徑 R 的跑道形，洞半徑 h
_r, _a = TWO_HOLE["rho"], TWO_HOLE["a"]
THETA = Graph(2, [(0, 1), (0, 1), (0, 1)], pos=[(0, _r), (0, -_r)], name="θ 圖")
EIGHT = Graph(1, [(0, 0), (0, 0)], pos=[(0, 0)], name="8 字")
GLASSES = Graph(2, [(0, 0), (1, 1), (0, 1)], pos=[(-(_a - _r), 0), (_a - _r, 0)], name="眼鏡")
PENTA = Graph(5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)],
              pos=[(math.cos(PI / 2 + TAU * k / 5), math.sin(PI / 2 + TAU * k / 5)) for k in range(5)], name="5 頂點 6 邊")
K4 = Graph(4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
           pos=[(0, 1), (-math.sqrt(3) / 2, -0.5), (math.sqrt(3) / 2, -0.5), (0, 0)], name="K_4")


# =============================================================================
# 四、幾何
# =============================================================================
def _arc(c, r, a0, a1, n) -> np.ndarray:
    a = np.radians(np.linspace(a0, a1, n))
    return np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)]


def _ellipse(ax, by, a0, n, c=(0.0, 0.0)) -> np.ndarray:
    a = np.radians(a0) + np.linspace(0, TAU, n)
    return np.c_[c[0] + ax * np.cos(a), c[1] + by * np.sin(a)]


def _letters() -> dict:
    L = {}
    fl, ap, fr, cl, cr = (-0.72, -1), (0, 1), (0.72, -1), (-0.45, -0.25), (0.45, -0.25)
    L["A"] = [np.array(s, float) for s in ([fl, cl], [cl, ap], [ap, cr], [cr, fr], [cl, cr])]
    T, M, Bt, J = (-0.62, 1.0), (-0.62, 0.05), (-0.62, -1.0), (0.1, 0.05)
    L["B"] = [np.array([T, M]), np.array([M, Bt]), np.array([M, J]),
              np.vstack([T, _arc((0.1, 0.525), 0.475, 90, -90, 13)]),
              np.vstack([_arc((0.1, -0.475), 0.525, 90, -90, 13), Bt])]
    L["C"] = [_arc((0.12, 0.0), 0.9, 52, 308, 25)]
    T, Bt = (-0.6, 1.0), (-0.6, -1.0)
    L["D"] = [np.array([T, Bt]), np.vstack([T, _arc((-0.05, 0.0), 1.0, 90, -90, 17), Bt])]
    L["O"] = [_ellipse(0.75, 1.0, 90, 41)]
    T, M, Bt, J = (-0.6, 1.0), (-0.6, 0.0), (-0.6, -1.0), (0.05, 0.0)
    L["P"] = [np.array([T, M]), np.array([M, Bt]), np.vstack([T, _arc((0.05, 0.5), 0.5, 90, -90, 13), M])]
    q = _ellipse(0.75, 1.0, -50, 41)
    L["Q"] = [q, np.array([q[0], q[0] + np.array([0.35, -0.4])])]
    L["R"] = [np.array([T, M]), np.array([M, Bt]), np.vstack([T, _arc((0.05, 0.5), 0.5, 90, -90, 13)]),
              np.array([J, M]), np.array([J, (0.62, -1.0)])]
    c = (0.0, 0.0)
    L["X"] = [np.array([e, c], float) for e in ((-0.7, 1), (0.7, 1), (-0.7, -1), (0.7, -1))]
    for k in L:
        L[k] = [np.asarray(s, dtype=float) for s in L[k]]
    return L


LETTER_STROKES = _letters()
LETTER_W = 0.18                       # 粗字母的半寬（局部單位；A 的三角形洞內切圓半徑 0.316，粗了洞還在）
LETTER_HOLES_BOOK = "ABDOPQR"          # 書上（p. 3）說「有洞」的字母


def letter_graph(ch: str) -> Graph:
    """細字母當成圖：筆畫的端點是頂點、筆畫是邊。"""
    strokes = LETTER_STROKES[ch]
    verts: list[tuple[float, float]] = []

    def vid(p):
        key = (round(float(p[0]), 6), round(float(p[1]), 6))
        if key not in verts:
            verts.append(key)
        return verts.index(key)

    edges = [(vid(s[0]), vid(s[-1])) for s in strokes]
    return Graph(len(verts), edges, pos=verts, name=ch)


def _segments(strokes) -> tuple[np.ndarray, np.ndarray]:
    P = np.vstack([np.asarray(s, float)[:-1] for s in strokes])
    Q = np.vstack([np.asarray(s, float)[1:] for s in strokes])
    return P, Q


def _nearest_many(P, Q, X):
    """X（m×2）中每一點到線段集合（P→Q）的最近點、距離、最近點是否唯一。"""
    X = np.atleast_2d(np.asarray(X, float))
    D = Q - P
    L2 = np.maximum((D * D).sum(1), 1e-18)
    t = np.clip(((X[:, None, :] - P[None]) * D[None]).sum(-1) / L2, 0.0, 1.0)
    F = P[None] + t[..., None] * D[None]                      # m×S×2
    dist = np.linalg.norm(F - X[:, None, :], axis=-1)
    i = dist.argmin(1)
    best = dist[np.arange(len(X)), i]
    Fb = F[np.arange(len(X)), i]
    far = np.linalg.norm(F - Fb[:, None, :], axis=-1) > 1e-6
    second = np.where(far, dist, np.inf).min(1)
    return Fb, best, second > best + 1e-6


def nearest_on_strokes(strokes, x) -> tuple[np.ndarray, float]:
    P, Q = _segments(strokes)
    F, d, _ = _nearest_many(P, Q, x)
    return F[0], float(d[0])


def retract(strokes, x, t: float) -> np.ndarray:
    """f_t(x) = (1−t)x + tπ(x)：沿到細字母的最近點線段等速滑進去。"""
    p, _ = nearest_on_strokes(strokes, x)
    return (1 - t) * np.asarray(x, float) + t * p


def letter_fibres(strokes, w: float = LETTER_W, spacing: float = 0.11) -> tuple[np.ndarray, np.ndarray]:
    """粗字母（到細字母距離 ≤ w 的點）外緣的樣本點 B 與終點 P = π(B)：只留在外緣上（距離 = w）且最近點唯一的點，
    再挑成彼此至少相距 spacing。凹角的角平分線上 π 不唯一（那一小塊由畫面上的粗筆畫填滿），見 ch0_formulas.md §4。"""
    P, Q = _segments(strokes)
    cand = []
    for s in strokes:
        s = np.asarray(s, float)
        for p, q in zip(s[:-1], s[1:]):
            d = q - p
            L = float(np.linalg.norm(d))
            u = d / L
            n = np.array([-u[1], u[0]])
            for a in np.linspace(0, 1, max(2, int(math.ceil(3 * L / spacing))) + 1):
                x = p + a * d
                cand += [x + w * n, x - w * n]
        for v in s:
            for th in np.linspace(0, TAU, 48, endpoint=False):
                cand.append(v + w * np.array([math.cos(th), math.sin(th)]))
    C = np.array(cand)
    F, dist, uniq = _nearest_many(P, Q, C)
    keep = (dist >= w - 1e-9) & uniq
    C, F = C[keep], F[keep]
    chosen: list[int] = []
    for i in range(len(C)):
        if not chosen or np.min(np.linalg.norm(C[chosen] - C[i], axis=1)) >= spacing:
            chosen.append(i)
    return C[chosen], F[chosen]


def _a001_sample():
    """粗 A 右腳外側、腿中點正外方的一點（到細 A 的距離 = w）。"""
    p, q = np.array([0.0, 1.0]), np.array([0.72, -1.0])
    m = (p + q) / 2
    u = (q - p) / np.linalg.norm(q - p)
    n = np.array([-u[1], u[0]])
    if n[0] < 0:
        n = -n
    return m + LETTER_W * n


A001_SAMPLE = _a001_sample()


# ---- 兩洞圓盤 → θ、8 字、眼鏡（例 0.7 的三種圖；p. 2 的圖）------------------------------
def _cum(poly) -> np.ndarray:
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(poly, axis=0), axis=1))]


def _at_fraction(poly, fr) -> np.ndarray:
    c = _cum(poly)
    s = np.asarray(fr, float) * c[-1]
    i = np.clip(np.searchsorted(c, s, side="right") - 1, 0, len(poly) - 2)
    seg = np.maximum(c[i + 1] - c[i], 1e-15)
    a = np.clip((s - c[i]) / seg, 0, 1)
    return poly[i] + a[:, None] * (poly[i + 1] - poly[i])


def _line(p, q, n=40) -> np.ndarray:
    return np.linspace(np.asarray(p, float), np.asarray(q, float), n)


def _lemniscate(s, L) -> np.ndarray:
    s = np.asarray(s, float)
    den = 1 + np.sin(s) ** 2
    return np.c_[L * np.cos(s) / den, L * np.sin(s) * np.cos(s) / den]


def _ray_hit(c, phi, poly) -> np.ndarray:
    """從 c 往角度 phi 的射線與閉折線 poly 的最近交點。"""
    c = np.asarray(c, float)
    d = np.array([math.cos(phi), math.sin(phi)])
    P, Q = poly[:-1], poly[1:]
    E = Q - P
    den = d[0] * E[:, 1] - d[1] * E[:, 0]
    W = P - c
    with np.errstate(divide="ignore", invalid="ignore"):
        lam = (W[:, 0] * E[:, 1] - W[:, 1] * E[:, 0]) / den
        mu = (W[:, 0] * d[1] - W[:, 1] * d[0]) / den
    ok = (np.abs(den) > 1e-14) & (lam > 1e-12) & (mu >= -1e-12) & (mu <= 1 + 1e-12)
    return c + lam[ok].min() * d


def _pieces_outer(a, R, n=60):
    """跑道形外框（逆時針）分八段，錨點：最右、右半圓頂 (a, R)、上邊中點、左半圓頂、最左、左半圓底、下邊中點、右半圓底。"""
    return [_arc((a, 0), R, 0, 90, n), _line((a, R), (0, R), n), _line((0, R), (-a, R), n), _arc((-a, 0), R, 90, 180, n),
            _arc((-a, 0), R, 180, 270, n), _line((-a, -R), (0, -R), n), _line((0, -R), (a, -R), n), _arc((a, 0), R, 270, 360, n)]


def two_hole_fibres(kind: str, n_outer: int = 96, n_hole: int = 32) -> dict:
    """同一個兩洞圓盤沿纖維（直線段）縮到 θ 圖、8 字或眼鏡（p. 2）。外框依八個錨點分段、各段按弧長比例對到圖的外圍路徑
    （θ 圖：平行的內跑道，直接垂直投影）；兩個洞從洞心沿射線投到包圍它的圈。回傳的 outer、holes 是閉多邊形的頂點（不重複首點）。"""
    a, R, h, rho, L8 = (TWO_HOLE[k] for k in ("a", "R", "h", "rho", "L8"))
    m = n_outer // 8
    fr = np.arange(m) / m
    outer = np.vstack([_at_fraction(q, fr) for q in _pieces_outer(a, R)])
    centers = [np.array([-a, 0.0]), np.array([a, 0.0])]
    phis = TAU * np.arange(n_hole) / n_hole
    holes = [np.array([c + h * np.array([math.cos(p), math.sin(p)]) for p in phis]) for c in centers]
    b = a - rho
    if kind == "theta":
        inner = np.vstack(_pieces_outer(a, rho))
        inner = np.vstack([inner, inner[:1]])
        outer_img = _nearest_many(inner[:-1], inner[1:], outer)[0]
        mid = _line((0, -rho), (0, rho))
        dl = np.vstack([_line((0, rho), (-a, rho)), _arc((-a, 0), rho, 90, 270, 60), _line((-a, -rho), (0, -rho)), mid])
        dr = np.vstack([_line((0, -rho), (a, -rho)), _arc((a, 0), rho, -90, 90, 60), _line((a, rho), (0, rho)), mid[::-1]])
        loops = [dl, dr]
        graph = [inner, mid]
        verts = np.array([(0, rho), (0, -rho)])
    elif kind == "glasses":
        cl, cr = centers
        paths = [_arc(cr, rho, 0, 90, 40), np.vstack([_arc(cr, rho, 90, 180, 40), _line((b, 0), (0, 0))[1:]]),
                 np.vstack([_line((0, 0), (-b, 0)), _arc(cl, rho, 0, 90, 40)[1:]]), _arc(cl, rho, 90, 180, 40),
                 _arc(cl, rho, 180, 270, 40), np.vstack([_arc(cl, rho, 270, 360, 40), _line((-b, 0), (0, 0))[1:]]),
                 np.vstack([_line((0, 0), (b, 0)), _arc(cr, rho, 180, 270, 40)[1:]]), _arc(cr, rho, 270, 360, 40)]
        outer_img = np.vstack([_at_fraction(p, fr) for p in paths])
        loops = [_arc(cl, rho, 0, 360, 121), _arc(cr, rho, 0, 360, 121)]
        graph = [loops[0], loops[1], _line((-b, 0), (b, 0), 2)]
        verts = np.array([(-b, 0), (b, 0)])
    elif kind == "eight":
        ss = np.linspace(0, PI / 2, 2001)
        s_top = float(ss[np.argmax(_lemniscate(ss, L8)[:, 1])])                 # 右瓣最高點（y = L/(2√2)）
        seg = [(0, s_top), (s_top, PI / 2), (1.5 * PI, PI + s_top), (PI + s_top, PI), (PI, PI - s_top), (PI - s_top, PI / 2),
               (-PI / 2, -s_top), (-s_top, 0)]
        paths = [_lemniscate(np.linspace(s0, s1, 80), L8) for s0, s1 in seg]
        outer_img = np.vstack([_at_fraction(p, fr) for p in paths])
        loops = [_lemniscate(np.linspace(PI / 2, 1.5 * PI, 241), L8), _lemniscate(np.linspace(-PI / 2, PI / 2, 241), L8)]
        graph = [_lemniscate(np.linspace(0, TAU, 241), L8)]
        verts = np.array([(0.0, 0.0)])
    else:
        raise ValueError(kind)
    holes_img = [np.array([_ray_hit(c, p, np.vstack([lp, lp[:1]])) for p in phis]) for c, lp in zip(centers, loops)]
    return dict(kind=kind, graph=graph, verts=verts, outer=outer, outer_img=outer_img, holes=holes, holes_img=holes_img,
                centers=centers)


def _poly_area(p) -> float:
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def _proper_crossings(A, B) -> int:
    """線段集合（A[i] → B[i]）中真正相交（不只碰到端點）的對數。"""
    def orient(p, q, r):
        return (q[..., 0] - p[..., 0]) * (r[..., 1] - p[..., 1]) - (q[..., 1] - p[..., 1]) * (r[..., 0] - p[..., 0])
    p1, q1 = A[:, None, :], B[:, None, :]
    p2, q2 = A[None, :, :], B[None, :, :]
    o1, o2 = orient(p1, q1, p2), orient(p1, q1, q2)
    o3, o4 = orient(p2, q2, p1), orient(p2, q2, q1)
    eps = 1e-12
    cross = (o1 * o2 < -eps) & (o3 * o4 < -eps)
    return int(np.triu(cross, 1).sum())


# ---- 直線同倫（A002）---------------------------------------------------------------
def A002_F0(s):
    return np.array([3.0 * s, math.sin(PI * s)])


def A002_F1(s):
    return np.array([3.0 * s, -0.8 * math.sin(PI * s)])


def line_homotopy(f0, f1):
    """f_t = (1−t)f_0 + t f_1；f_0、f_1 端點相同時是相對 {0, 1} 的同倫。"""
    return lambda s, t: (1 - t) * np.asarray(f0(s), float) + t * np.asarray(f1(s), float)


# ---- 曲面參數式 --------------------------------------------------------------------
def torus_point(u, v, R=1.6, r=0.6) -> np.ndarray:
    return np.array([(R + r * math.cos(v)) * math.cos(u), (R + r * math.cos(v)) * math.sin(u), r * math.sin(v)])


def torus_normal(u, v) -> np.ndarray:
    return np.array([math.cos(v) * math.cos(u), math.cos(v) * math.sin(u), math.sin(v)])


def sphere_point(u, v, r=1.0) -> np.ndarray:
    """u 經度、v 緯度（−π/2 … π/2）。外法向量就是 sphere_point(u, v, 1)。"""
    return np.array([r * math.cos(v) * math.cos(u), r * math.cos(v) * math.sin(u), r * math.sin(v)])


def mobius_point(u, v, R=1.6) -> np.ndarray:
    """Möbius 帶：u ∈ [0, 2π]，v ∈ [−w, w]；(0, v) 與 (2π, −v) 是同一點。中心圓 v = 0。"""
    return np.array([(R + v * math.cos(u / 2)) * math.cos(u), (R + v * math.cos(u / 2)) * math.sin(u), v * math.sin(u / 2)])


def cylinder_point(u, z, r=1.0) -> np.ndarray:
    return np.array([r * math.cos(u), r * math.sin(u), z])


def roll_point(u, v, s, R=1.4, r=0.55, L=4.0) -> np.ndarray:
    """正方形 → 圓柱 → 環面。u, v ∈ [−π, π]；s ∈ [0, 1]：邊長 L 的正方形沿 v 方向捲成半徑 r 的圓柱（v = ±π 的兩條邊 a 黏起來）；
    s ∈ [1, 2]：圓柱的軸彎成半徑 R 的圓（u = ±π 的兩條邊 b 黏起來）。s = 0 在 z = r 的平面上、中心在原點上方；
    s = 2 時等於 torus_point(π/2 − u, π/2 − v, R, r)。"""
    al, be = min(max(s, 0.0), 1.0), min(max(s - 1.0, 0.0), 1.0)
    Lv = (1 - al) * L + al * TAU * r
    Lu = (1 - be) * L + be * TAU * R
    if al < 1e-9:
        c1, c2 = Lv * v / TAU, r
    else:
        rv = Lv / (TAU * al)
        c1, c2 = rv * math.sin(al * v), r - rv * (1 - math.cos(al * v))
    if be < 1e-9:
        A = np.array([Lu * u / TAU, 0.0, 0.0])
        Nr = np.array([0.0, 1.0, 0.0])
    else:
        ru = Lu / (TAU * be)
        A = np.array([ru * math.sin(be * u), ru * math.cos(be * u) - ru + be * R, 0.0])
        Nr = np.array([math.sin(be * u), math.cos(be * u), 0.0])
    return A + c1 * Nr + c2 * np.array([0.0, 0.0, 1.0])


def surface_normal(f, u, v, eps=1e-4) -> np.ndarray:
    """參數曲面 f(u, v) 的單位法向量 ∂u f × ∂v f（中心差分）。"""
    fu = (np.asarray(f(u + eps, v)) - np.asarray(f(u - eps, v))) / (2 * eps)
    fv = (np.asarray(f(u, v + eps)) - np.asarray(f(u, v - eps))) / (2 * eps)
    n = np.cross(fu, fv)
    return n / max(np.linalg.norm(n), 1e-15)


def disk_to_sphere(rho, phi, s, L=1.0) -> np.ndarray:
    """D²（半徑 L）往下包住一顆球：s = 0 是 z = 0 的平圓盤；s ∈ (0, 1] 是半徑 L/(sπ) 的球上、角半徑 sπ 的帽子
    （測地半徑保持 L）；s = 1 時整條邊界 ρ = L 收到球的最低點 —— D²/∂D² = S²（例 0.3）。外法向量 (sinθ cosφ, sinθ sinφ, cosθ)。"""
    if s < 1e-9:
        return np.array([rho * math.cos(phi), rho * math.sin(phi), 0.0])
    Rs = L / (s * PI)
    th = rho / Rs
    return np.array([Rs * math.sin(th) * math.cos(phi), Rs * math.sin(th) * math.sin(phi), -Rs * (1 - math.cos(th))])


def disk_to_sphere_normal(rho, phi, s, L=1.0) -> np.ndarray:
    th = s * PI * rho / L
    return np.array([math.sin(th) * math.cos(phi), math.sin(th) * math.sin(phi), math.cos(th)])


def cp_normalize(v) -> np.ndarray:
    """Cⁿ⁺¹ − 0 的向量 → 同一條複直線上、在 D^{2n}_+ = {(w, √(1−|w|²))} 裡的代表（最後座標非零時唯一，例 0.6）。"""
    v = np.asarray(v, dtype=complex)
    v = v / np.linalg.norm(v)
    z = v[-1]
    if abs(z) < 1e-12:
        return v
    return v * (np.conj(z) / abs(z))


JOIN_X = (np.array([-1.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]))     # 線段 X（立方體底面壓成它）
JOIN_Y = (np.array([0.0, -1.0, 1.4]), np.array([0.0, 1.0, 1.4]))    # 線段 Y（頂面壓成它）


def join_point(x, y, t) -> np.ndarray:
    """X*Y 的點 (1−t)·X(x) + t·Y(y)：x, y, t ∈ [0, 1]（書上寫成 t₁x + t₂y）。"""
    p = (1 - x) * JOIN_X[0] + x * JOIN_X[1]
    q = (1 - y) * JOIN_Y[0] + y * JOIN_Y[1]
    return (1 - t) * p + t * q


def cube_point(x, y, t) -> np.ndarray:
    return np.array([2 * x - 1, 2 * y - 1, 1.4 * t])


def cube_to_tetra(x, y, t, s) -> np.ndarray:
    """s = 0 立方體 I×I×I，s = 1 四面體 I*I（底面 t = 0 壓成 X、頂面 t = 1 壓成 Y；p. 9 的圖）。"""
    return (1 - s) * cube_point(x, y, t) + s * join_point(x, y, t)


CUBE_VERTS = [(x, y, t) for t in (0, 1) for y in (0, 1) for x in (0, 1)]
CUBE_EDGES = [(i, j) for i in range(8) for j in range(i + 1, 8) if sum(a != b for a, b in zip(CUBE_VERTS[i], CUBE_VERTS[j])) == 1]
OCTA_VERTS = [np.array(v, float) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
OCTA_FACES = [(i, 2 + j, 4 + k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]     # S⁰*S⁰*S⁰ 的 2³ = 8 個三角形
TETRA_VERTS = [JOIN_X[0], JOIN_X[1], JOIN_Y[0], JOIN_Y[1]]
TETRA_FACES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]


def join_simplex_counts(n: int) -> list[int]:
    """n 個 S⁰ 的聯：k 維單形的個數 C(n, k+1)·2^{k+1}（每個座標軸最多選一端）。"""
    return [math.comb(n, k + 1) * 2 ** (k + 1) for k in range(n)]


# ---- Prop 0.16 的徑向投影 ------------------------------------------------------------
def radial_retract(x, s) -> tuple[np.ndarray, float]:
    """從 (0, 2) ∈ Dⁿ×R 徑向投影：Dⁿ×I → Dⁿ×{0} ∪ ∂Dⁿ×I。回傳 (x', s')。
    |x| ≤ 1 − s/2 落在底面：(2x/(2−s), 0)；否則落在側面：(x/|x|, 2 − (2−s)/|x|)。"""
    x = np.atleast_1d(np.asarray(x, float))
    nx = float(np.linalg.norm(x))
    if nx <= 1 - s / 2:
        return 2 * x / (2 - s), 0.0
    return x / nx, 2 - (2 - s) / nx


def radial_retract_exact(x: Fraction, s: Fraction) -> tuple[Fraction, Fraction]:
    """n = 1 的精確版（Fraction）。"""
    x, s = Fraction(x), Fraction(s)
    if abs(x) <= 1 - s / 2:
        return 2 * x / (2 - s), Fraction(0)
    return (Fraction(1) if x > 0 else Fraction(-1)), 2 - (2 - s) / abs(x)


def radial_retract_numeric(x, s, iters: int = 80) -> tuple[np.ndarray, float]:
    """第二種算法：沿射線 (0, 2) + λ((x, s) − (0, 2))（λ ≥ 1）二分法找第一次離開 {|y| < 1, h > 0} 的點。"""
    x = np.atleast_1d(np.asarray(x, float))
    O = np.r_[np.zeros_like(x), 2.0]
    p = np.r_[x, s]

    def inside(lam):
        q = O + lam * (p - O)
        return np.linalg.norm(q[:-1]) < 1 and q[-1] > 0

    lo, hi = 1.0, 1.0
    if not inside(1.0):
        return x, float(s)                  # 已經在 U 形（底面或側面）上
    while inside(hi):
        hi *= 2
    for _ in range(iters):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if inside(mid) else (lo, mid)
    q = O + hi * (p - O)
    return q[:-1], float(q[-1])


def skeleton_interval(n: int) -> tuple[Fraction, Fraction]:
    """Prop 0.16 的證明：n 維胞腔在 t ∈ [1/2^{n+1}, 1/2^n] 這段時間壓下去。"""
    return Fraction(1, 2 ** (n + 1)), Fraction(1, 2 ** n)


# ---- 黏貼映射 z ↦ z^k（A007）--------------------------------------------------------
def attach_map(k: int, theta, slide: float = 0.0):
    """∂D² = S¹ → S¹，e^{iθ} ↦ e^{i(kθ + slide)}；slide 連續變動就是黏貼映射的同倫（次數不變）。"""
    return np.exp(1j * (k * np.asarray(theta, float) + slide))


def degree_unwrap(k: int, slide: float = 0.0, n: int = 721) -> int:
    th = np.linspace(0, TAU, n)
    a = np.unwrap(np.angle(attach_map(k, th, slide)))
    return int(round((a[-1] - a[0]) / TAU))


def degree_count(k: int, slide: float = 0.0, target: float = 0.731, n: int = 2001) -> int:
    """第二種算法：數像曲線穿過射線 arg = target 的次數（逆時針 +1、順時針 −1），不用展開角度。"""
    z = attach_map(k, np.linspace(0, TAU, n), slide) * np.exp(-1j * target)
    deg = 0
    for a, b in zip(z[:-1], z[1:]):
        if a.imag < 0 <= b.imag and (a.real + b.real) > 0:
            deg += 1
        elif b.imag < 0 <= a.imag and (a.real + b.real) > 0:
            deg -= 1
    return deg


def slide_angles(n: int, t: float, target: float = PI / 2) -> np.ndarray:
    """例 0.12：n 個黏貼點從均分的位置沿圓滑到同一點 target（t = 0 → 1）。"""
    start = target + TAU * np.arange(n) / n
    start = np.where(start - target > PI, start - TAU, start)       # 走較短的方向
    return (1 - t) * start + t * target


# =============================================================================
# 五、習題的算法
# =============================================================================
def ex1_retract(p, t: float) -> np.ndarray:
    """習題 1：環面 = [−1, 1]² 對邊黏起來；去掉中心一點後沿射線推到邊界（‖·‖∞ = 1，即 S¹∨S¹）。"""
    p = np.asarray(p, float)
    return (1 - t) * p + t * p / np.max(np.abs(p))


def ex2_retract(x, t: float) -> np.ndarray:
    """習題 2：Rⁿ − {0} → Sⁿ⁻¹，f_t(x) = (1−t)x + t·x/|x|。"""
    x = np.asarray(x, float)
    return (1 - t) * x + t * x / np.linalg.norm(x)


def sphere_vef(v: int, f: int) -> dict:
    """習題 14：v 個 0 胞腔、e = v + f − 2 個 1 胞腔、f 個 2 胞腔的 S² 胞腔結構。
    做法：一條 v 個頂點的路徑（樹，1 個面）＋在頂點 0 加 f − 1 個「花瓣」圈（每個圈多圍出一個面）。
    用旋轉系統（每個頂點周圍半邊的逆時針順序）沿面追蹤數出面數。"""
    assert v >= 1 and f >= 1 and v + f >= 3, "e = v + f − 2 要是正整數"
    edges = [(i, i + 1) for i in range(v - 1)] + [(0, 0)] * (f - 1)
    rot: dict[int, list[int]] = {i: [] for i in range(v)}      # 半邊 2i：邊 i 從 a 出發；2i+1：從 b 出發
    for i, (a, b) in enumerate(edges):
        if a == b:
            rot[a] += [2 * i, 2 * i + 1]                        # 花瓣：兩個半邊在頂點 0 相鄰
        else:
            rot[a].append(2 * i)
            rot[b].append(2 * i + 1)
    tail = {}
    for vtx, ds in rot.items():
        for d in ds:
            tail[d] = vtx
    nxt = {}
    for vtx, ds in rot.items():
        for j, d in enumerate(ds):
            nxt[d] = ds[(j + 1) % len(ds)]
    seen, faces = set(), 0
    for d0 in tail:
        if d0 in seen:
            continue
        faces += 1
        d = d0
        while d not in seen:
            seen.add(d)
            d = nxt[d ^ 1]                  # 面的置換 φ = σ∘α：先換到反向半邊，再轉到它的下一個
    e = len(edges)
    return dict(v=v, e=e, f=faces, edges=edges, chi=v - e + faces)


def sinf_subcomplexes(N: int) -> list[frozenset]:
    """習題 15：S^N（每維兩個胞腔 e^k_±）的所有子複形（暴力列舉：閉 ⟺ 含 e^k 就含所有較低維的胞腔）。
    答案：∅、每個 m ≤ N 的 S^{m−1} ∪ e^m_+、S^{m−1} ∪ e^m_−、S^m —— 共 3(N+1) + 1 個（S^∞ 再加上它自己）。"""
    cells = [(k, sgn) for k in range(N + 1) for sgn in (1, -1)]
    out = []
    for mask in range(1 << len(cells)):
        S = frozenset(c for i, c in enumerate(cells) if mask >> i & 1)
        if all(all((j, sg) in S for j in range(k) for sg in (1, -1)) for k, _ in S):
            out.append(S)
    return out


def join_s1_s1(x, y, t) -> np.ndarray:
    """習題 18：S¹*S¹ → S³ ⊂ C²，(x, y, t) ↦ (cos(πt/2)·x, sin(πt/2)·y)（x, y 是單位複數）。"""
    return np.array([math.cos(PI * t / 2) * x, math.sin(PI * t / 2) * y], dtype=complex)


def join_s1_s1_inverse(z) -> tuple[complex, complex, float]:
    z1, z2 = complex(z[0]), complex(z[1])
    t = 2 / PI * math.atan2(abs(z2), abs(z1))
    return z1 / abs(z1), z2 / abs(z2), t


def ex29_path(x, t, f0, F):
    """習題 29：A = ∂Dⁿ、X = Dⁿ（只黏一個胞腔）時，Prop 0.16 給的延拓 F̃(x, t) = (f₀ ∪ F)(r(x, t))：
    t ≤ 2 − 2|x| 時是 f₀(2x/(2−t))（在底面沿半徑往外走），之後是 F(x/|x|, 2 − (2−t)/|x|)（在側面往上爬）。"""
    xr, sr = radial_retract(x, t)
    return f0(xr) if sr == 0.0 else F(xr, sr)


# =============================================================================
# 六、畫面上的數字
# =============================================================================
def sn_si(n: int, i: int) -> tuple[Cells, Cells]:
    """Sⁿ/Sⁱ（每維兩個胞腔的結構，Sⁱ 是子複形）與 Sⁿ ∨ Sⁱ⁺¹（最少胞腔）的胞腔數。"""
    return sphere2(n).quotient(sphere2(i)), sphere(n).wedge(sphere(i + 1))


def screen_numbers() -> dict:
    """A001–A008 畫面上的每一個數字（場景的 check_math() 只 assert 自己用到的那些）。"""
    S = {}
    lg = {ch: letter_graph(ch) for ch in "ABCDOPQRX"}
    _, d0 = nearest_on_strokes(LETTER_STROKES["A"], A001_SAMPLE)
    _, d_half = nearest_on_strokes(LETTER_STROKES["A"], retract(LETTER_STROKES["A"], A001_SAMPLE, 0.5))
    mob = polygon_surface("b a c a")
    S["A001"] = {
        "細字母 (V, E, χ)": {ch: (lg[ch].V, lg[ch].E, lg[ch].chi) for ch in "ABCX"},
        "粗 A 樣本點到細 A 的距離 t=0, 1/2": (round(d0, 2), round(d_half, 2)),
        "Möbius 帶 (V, E, F, χ)": (mob["V"], mob["E"], mob["F"], mob["chi"]),
        "中心圓 χ": sphere(1).chi,
        "兩洞圓盤 胞腔、χ": (two_hole_disk().c, two_hole_disk().chi),
        "三種圖 (V, E, χ)": {g.name: (g.V, g.E, g.chi) for g in (THETA, EIGHT, GLASSES)},
    }
    S["A002"] = {
        "直線同倫 f_t(0)、f_t(1)": tuple(tuple(float(round(c, 9)) + 0.0 for c in A002_F0(s)) for s in (0.0, 1.0)),
        "f_t(1/2) 在 t = 0, 1/2, 1 的 y": tuple(round(float(line_homotopy(A002_F0, A002_F1)(0.5, t)[1]), 2) for t in (0, 0.5, 1)),
        "字母的洞數 E−V+1": {ch: lg[ch].circles for ch in "ABCDOPQR"},
        "兩房屋子 胞腔、χ": (house_two_rooms().c, house_two_rooms().chi),
    }
    S["A003"] = {
        "環面 aba⁻¹b⁻¹ (V, E, F, χ)、一類的角數": (1, 2, 1, polygon_surface("a b a^-1 b^-1")["chi"], 4),
        "M_g (g, 邊數 4g, 圓數 2g, χ)": [(g, 4 * g, 2 * g, polygon_surface(surface_word(g))["chi"]) for g in (1, 2, 3)],
        "組出 M_2 的 χ：一點 → 四個圓 → 貼八邊形": (point().chi, bouquet(4).chi, surface(2).chi),
        "對照 aa⁻¹、aa、abab⁻¹ 的 (V, E, χ)": {w: (polygon_surface(w)["V"], polygon_surface(w)["E"], polygon_surface(w)["chi"])
                                             for w in ("a a^-1", "a a", "a b a b^-1")},
    }
    S["A004"] = {
        "S² 胞腔、χ": (sphere(2).c, sphere(2).chi),
        "RP² 胞腔、χ": (rp(2).c, rp(2).chi),
        "χ(RPⁿ) n = 0..5": [rp(n).chi for n in range(6)],
        "χ(CPⁿ) n = 0..3": [cp(n).chi for n in range(4)],
        "Sⁿ 兩種結構 (n, 最少胞腔, 每維兩個, χ)": [(n, sphere(n).total, sphere2(n).total, sphere(n).chi) for n in (1, 2, 3)],
    }
    S["A005"] = {
        "環面 (1+t)²": (sphere(1) * sphere(1)).c,
        "M_2 / 1-骨架": surface(2).quotient(bouquet(4)).c,
        "S(S¹) 胞腔、χ": (sphere(1).suspension().c, sphere(1).suspension().chi),
        "I*I 胞腔、χ": (interval().join(interval()).c, interval().join(interval()).chi),
        "S⁰*S⁰*S⁰ 胞腔、χ": (sphere(0).join(sphere(0)).join(sphere(0)).c, sphere(0).join(sphere(0)).join(sphere(0)).chi),
        "S¹*S¹ 胞腔、χ": (sphere(1).join(sphere(1)).c, sphere(1).join(sphere(1)).chi),
        "S¹∨S¹ χ": sphere(1).wedge(sphere(1)).chi,
        "T² 壓掉經緯線": (sphere(1) * sphere(1)).quotient(sphere(1).wedge(sphere(1))).c,
        "S¹∧S¹ 胞腔": sphere(1).smash(sphere(1)).c,
    }
    S["A006"] = {
        "θ/眼鏡 壓中間邊 → 8：(V, E)": ((2, 3), (1, 2)),
        "5 頂點 6 邊：樹邊、圓數": (len(PENTA.spanning_tree()), PENTA.circles),
        "K4：樹邊、圓數、χ": (len(K4.spanning_tree()), K4.circles, K4.chi),
        "例 0.8：X、X/A、X/B 的胞腔與 χ": (bead_string(1).c, bead_string(1).quotient(interval()).c,
                                         bouquet(1, 1).c, bead_string(1).chi),
        "例 0.9（n = 4）X、Y、Z、W": tuple((c.c, c.chi) for c in (torus_with_disks(4), necklace(4), bead_string(4), bouquet(1, 4))),
        "例 0.10：S(S¹∨S¹)、Σ(S¹∨S¹)": ((sphere(1).wedge(sphere(1))).suspension().c, (sphere(1).wedge(sphere(1))).reduced_suspension().c,
                                        (sphere(1).wedge(sphere(1))).suspension().chi),
    }
    S["A007"] = {
        "S²/S⁰ 與 S¹∨S² 的 χ": (sphere2(2).quotient(sphere(0)).chi, sphere(1).wedge(sphere(2)).chi),
        "項鍊 n = 4 的 χ": necklace(4).chi,
        "z^k 黏一個 2 胞腔 (k, 次數, χ)": [(k, degree_unwrap(k), Cells(1, 1, 1).chi) for k in (0, 1, 2)],
        "Sⁿ/Sⁱ 與 Sⁿ∨Sⁱ⁺¹ 的 χ（0 ≤ i < n ≤ 4）": {(n, i): sn_si(n, i)[0].chi for n in range(1, 5) for i in range(n)},
    }
    S["A008"] = {
        "徑向投影 (0.3, 0.5) ↦": tuple(map(str, radial_retract_exact(Fraction(3, 10), Fraction(1, 2)))),
        "徑向投影 (0.9, 0.6) ↦": tuple(map(str, radial_retract_exact(Fraction(9, 10), Fraction(3, 5)))),
        "逐骨架時間表 n = 0..3": [tuple(map(str, skeleton_interval(n))) for n in range(4)],
        "D¹×I、U 形 胞腔、χ": ((interval() * interval()).c, Cells(4, 3).c, Cells(4, 3).chi),
        "D²×I、D²×{0}∪∂D²×I 胞腔、χ": ((Cells(1, 1, 1) * interval()).c, Cells(2, 3, 2).c, Cells(2, 3, 2).chi),
    }
    return S


# =============================================================================
# 自我測試
# =============================================================================
def _close(a, b, tol=1e-9) -> bool:
    return bool(np.allclose(np.asarray(a, dtype=complex), np.asarray(b, dtype=complex), atol=tol))


def check() -> bool:
    rng = np.random.default_rng(20261027)
    S = screen_numbers()

    # ---------- 胞腔運算：多項式公式 vs χ 的公式 ----------
    for _ in range(200):
        X = Cells(*rng.integers(1, 4, 1).tolist(), *rng.integers(0, 4, rng.integers(0, 4)).tolist())
        Y = Cells(*rng.integers(1, 4, 1).tolist(), *rng.integers(0, 4, rng.integers(0, 4)).tolist())
        assert (X * Y).chi == X.chi * Y.chi
        assert (X + Y).chi == X.chi + Y.chi
        assert X.wedge(Y).chi == X.chi + Y.chi - 1
        assert X.suspension().chi == 2 - X.chi == X.reduced_suspension().chi
        assert X.cone().chi == 1
        assert X.join(Y).chi == X.chi + Y.chi - X.chi * Y.chi
        assert X.smash(Y).chi == (X.chi - 1) * (Y.chi - 1) + 1
        assert X.join(Y).chi == X.smash(Y).suspension().chi                  # 習題 24：X*Y ≃ S(X∧Y)
        assert X.smash(Cells(1, 1)) == X.reduced_suspension()                 # 例 0.10：ΣX = X∧S¹（胞腔也一樣）
        assert X.quotient(point()) == X
    for n in range(0, 8):
        assert sphere(n).chi == 1 + (-1) ** n == sphere2(n).chi                # 兩種結構，同一個 χ
        assert disk(n).chi == 1 and disk(n).cone().chi == 1
        if n >= 1:
            assert sphere(n) == disk(n).quotient(sphere(n - 1))               # Dⁿ/∂Dⁿ = Sⁿ（例 0.3）
            assert sphere2(n) == sphere2(n - 1).suspension()                  # 每維兩個 = 赤道的懸垂
            assert sphere(n).suspension().chi == sphere(n + 1).chi             # SSⁿ = Sⁿ⁺¹
            assert rp(n) == rp(n - 1) + Cells(*([0] * n + [1]))              # RPⁿ = RPⁿ⁻¹ ∪ eⁿ
            assert cp(n) == cp(n - 1) + Cells(*([0] * (2 * n) + [1]))        # CPⁿ = CPⁿ⁻¹ ∪ e²ⁿ
        assert 2 * rp(n).chi == sphere(n).chi                                  # Sⁿ → RPⁿ 二對一
        assert cp(n).chi == n + 1
        assert sphere2(n).total == 2 * rp(n).total                             # S^∞ → RP^∞：每維兩個 → 一個
        for m in range(0, 5):
            if n >= 1 and m >= 1:
                assert sphere(m).smash(sphere(n)) == sphere(m + n)             # Sᵐ∧Sⁿ = Sᵐ⁺ⁿ（兩個胞腔）
            assert sphere(m).join(sphere(n)).chi == sphere(m + n + 1).chi      # 習題 18：Sᵐ*Sⁿ = Sᵐ⁺ⁿ⁺¹
    assert sphere(1).join(sphere(1)) == Cells(2, 3, 2, 1)
    for n in range(1, 7):                                                     # (S⁰)^{*n}：聯的公式 vs 單形計數
        J = sphere(0)
        for _ in range(n - 1):
            J = J.join(sphere(0))
        assert list(J.c) == join_simplex_counts(n) and J.chi == sphere(n - 1).chi
    assert sphere(0).join(sphere(0)).join(sphere(0)) == Cells(6, 12, 8) and len(OCTA_FACES) == 8 == 2 ** 3
    pts = [point()] * 4                                                        # 四點的聯 = Δ³ = I*I
    D3 = pts[0].join(pts[1]).join(pts[2]).join(pts[3])
    assert D3 == interval().join(interval()) == Cells(4, 6, 4, 1) and D3.chi == 1
    for g in range(0, 7):                                                      # M_g：公式 vs 多邊形黏合
        ps = polygon_surface(surface_word(g))
        assert ps["chi"] == surface(g).chi == 2 - 2 * g and ps["orientable"] and ps["genus"] == g
        if g >= 1:
            assert (ps["V"], ps["E"], ps["F"]) == surface(g).c and len(ps["classes"][0]) == 4 * g
            assert surface(g).quotient(bouquet(2 * g)) == sphere(2)            # M_g / 1-骨架 = S²
    for h in range(1, 7):
        ps = polygon_surface(nonorientable_word(h))
        assert ps["chi"] == nonorientable(h).chi == 2 - h and not ps["orientable"] and ps["genus"] == h
    assert sphere(1) * sphere(1) == surface(1) == Cells(1, 2, 1)

    # ---------- 多邊形邊字：兩種頂點類 ----------
    words = ["a b a^-1 b^-1", "a a^-1", "a a", "a b a b^-1", "a b a b", "b a c a", "b a c a^-1", "a b c a^-1 b^-1 c^-1",
             word_str(surface_word(3)), word_str(nonorientable_word(4)), "a b c d a^-1 b^-1 c^-1 d^-1", "a b c b^-1 a^-1 c^-1"]
    for w in words:
        assert vertex_classes(w, "uf") == vertex_classes(w, "trace"), w
    for _ in range(300):                                                       # 隨機邊字（每個字母兩次、可帶邊界）
        n = int(rng.integers(1, 6))
        letters = [f"x{i}" for i in range(n) for _ in range(2)] + [f"y{i}" for i in range(int(rng.integers(0, 3)))]
        rng.shuffle(letters)
        w = [(x, int(rng.choice([-1, 1]))) for x in letters]
        assert vertex_classes(w, "uf") == vertex_classes(w, "trace")
        ps = polygon_surface(w)
        if ps["boundary"] == 0:
            assert ps["chi"] <= 2 and (ps["chi"] % 2 == 0 or not ps["orientable"])
    T = polygon_surface("a b a^-1 b^-1")
    assert (T["V"], T["E"], T["F"], T["chi"], len(T["classes"][0])) == (1, 2, 1, 0, 4) and T["name"] == "T^2"
    for w, want in (("a a^-1", (2, 1, 2, "S^2")), ("a a", (1, 1, 1, "\\mathbb{R}P^2")), ("a b a b^-1", (1, 2, 0, "K"))):
        ps = polygon_surface(w)
        assert (ps["V"], ps["E"], ps["chi"], ps["name"]) == want, (w, ps)
    mob, ann = polygon_surface("b a c a"), polygon_surface("b a c a^-1")
    assert (mob["V"], mob["E"], mob["chi"], mob["boundary"], mob["orientable"]) == (2, 3, 0, 1, False) and mob["zh"] == "Möbius 帶"
    assert (ann["V"], ann["E"], ann["chi"], ann["boundary"], ann["orientable"]) == (2, 3, 0, 2, True) and ann["zh"] == "圓柱面"
    assert mobius_band() == annulus() == Cells(mob["V"], mob["E"], mob["F"])
    assert word_tex("a1 b1 a1^-1 b1^-1") == "a_{1}b_{1}a_{1}^{-1}b_{1}^{-1}"
    assert parse_word("a b' c^{-1}") == [("a", 1), ("b", -1), ("c", -1)]

    # ---------- 圖：兩種生成樹 ----------
    graphs = [THETA, EIGHT, GLASSES, PENTA, K4] + [letter_graph(ch) for ch in LETTER_STROKES]
    for _ in range(60):
        n = int(rng.integers(1, 9))
        graphs.append(Graph(n, [tuple(rng.integers(0, n, 2)) for _ in range(int(rng.integers(0, 12)))]))
    for G in graphs:
        tb, tk = G.spanning_tree("bfs"), G.spanning_tree("kruskal")
        assert len(tb) == len(tk) == G.V - G.components()
        assert G.collapse(tb) == G.collapse(tk) == (G.components(), G.E - len(tb))
        assert G.circles == G.E - len(tb)
        if G.components() == 1:
            assert G.circles == 1 - G.chi                                       # ⋁_m S¹ 的 χ = 1 − m
    for G, want in ((THETA, (2, 3, -1)), (EIGHT, (1, 2, -1)), (GLASSES, (2, 3, -1))):
        assert (G.V, G.E, G.chi) == want and G.chi == two_hole_disk().chi       # 形變收縮核與兩洞圓盤同 χ
    assert THETA.collapse([2]) == (1, 2) and GLASSES.collapse([2]) == (1, 2)    # 例 0.7：壓中間邊 → 8 字
    assert (len(PENTA.spanning_tree()), PENTA.circles) == (4, 2) and (len(K4.spanning_tree()), K4.circles, K4.chi) == (3, 3, -2)
    holes = {ch: letter_graph(ch).circles for ch in "ABCDOPQRX"}
    assert holes == dict(A=1, B=2, C=0, D=1, O=1, P=1, Q=1, R=1, X=0)
    assert {ch for ch, k in holes.items() if k > 0} == set(LETTER_HOLES_BOOK)    # 書上的「有洞」字母
    assert S["A001"]["細字母 (V, E, χ)"] == {"A": (5, 5, 0), "B": (4, 5, -1), "C": (2, 1, 1), "X": (5, 4, 1)}

    # ---------- 粗 → 細字母：最近點（精確 vs 密集取樣）----------
    for ch in "ABCX":
        st = LETTER_STROKES[ch]
        dense = np.vstack([_at_fraction(np.asarray(s), np.linspace(0, 1, 4000)) for s in st])
        for x in rng.uniform(-1.2, 1.2, (40, 2)):
            p, d = nearest_on_strokes(st, x)
            dd = np.linalg.norm(dense - x, axis=1).min()
            assert abs(d - dd) < 2e-3
            for t in (0.25, 0.5, 0.75):                                        # 距離乘上 1 − t（π 不變）
                y = retract(st, x, t)
                assert abs(nearest_on_strokes(st, y)[1] - (1 - t) * d) < 1e-9 or d < 1e-12
        B, P = letter_fibres(st)
        assert 20 <= len(B) <= 160, (ch, len(B))
        _, dB, uq = _nearest_many(*_segments(st), B)
        assert np.allclose(dB, LETTER_W) and uq.all()
        assert np.allclose(_nearest_many(*_segments(st), P)[1], 0)              # 終點都在細字母上
        assert _proper_crossings(B, P) == 0                                     # 纖維兩兩不相交
    d0, d1 = S["A001"]["粗 A 樣本點到細 A 的距離 t=0, 1/2"]
    assert (d0, d1) == (0.18, 0.09) and abs(d0 - LETTER_W) < 1e-12

    # ---------- 兩洞圓盤 → 三種圖 ----------
    a, R, h = TWO_HOLE["a"], TWO_HOLE["R"], TWO_HOLE["h"]
    region = PI * R ** 2 + 4 * a * R - 2 * PI * h ** 2
    for kind, G in (("theta", THETA), ("eight", EIGHT), ("glasses", GLASSES)):
        D = two_hole_fibres(kind)
        gp = np.vstack(D["graph"])
        segs = (np.vstack([np.asarray(s)[:-1] for s in D["graph"]]), np.vstack([np.asarray(s)[1:] for s in D["graph"]]))
        img = np.vstack([D["outer_img"], *D["holes_img"]])
        assert _nearest_many(*segs, img)[1].max() < 2e-3, kind                 # 終點都在圖上
        A_ = np.vstack([D["outer"], *D["holes"]])
        assert _proper_crossings(A_, img) == 0, kind                            # 纖維不相交
        area0 = abs(_poly_area(D["outer"])) - sum(abs(_poly_area(hh)) for hh in D["holes"])
        assert abs(area0 - region) < 0.02 * region, (kind, area0, region)       # 鞋帶公式 vs 跑道面積公式
        area1 = abs(_poly_area(D["outer_img"])) - sum(abs(_poly_area(hh)) for hh in D["holes_img"])
        assert abs(area1) < 0.03 * region, (kind, area1)                        # t = 1：面積縮成 0（縮到圖上）
        for vtx in D["verts"]:
            assert np.min(np.linalg.norm(gp - vtx, axis=1)) < 1e-6
        assert len(D["verts"]) == G.V
    # ---------- 直線同倫 ----------
    H = line_homotopy(A002_F0, A002_F1)
    for t in np.linspace(0, 1, 11):
        assert _close(H(0.0, t), (0, 0)) and _close(H(1.0, t), (3, 0))
        assert abs(H(0.5, t)[1] - (1 - 1.8 * t)) < 1e-12
    assert S["A002"]["f_t(1/2) 在 t = 0, 1/2, 1 的 y"] == (1.0, 0.1, -0.8)
    assert house_two_rooms().chi == 1 == point().chi and house_two_rooms().chi_tex() == "29-51+23"

    # ---------- 曲面參數式 ----------
    for u, v in rng.uniform(-PI, PI, (50, 2)):
        assert _close(roll_point(u, v, 2.0), torus_point(PI / 2 - u, PI / 2 - v, 1.4, 0.55))       # 捲完就是環面
        p0 = roll_point(u, v, 0.0)
        assert abs(p0[2] - 0.55) < 1e-12 and abs(p0[0] - 4 * u / TAU) < 1e-12 and abs(p0[1] - 4 * v / TAU) < 1e-12
        c = roll_point(u, v, 1.0)                                                                  # 圓柱：到 x 軸距離 r
        assert abs(math.hypot(c[1], c[2]) - 0.55) < 1e-12
        n2 = surface_normal(lambda a_, b_: roll_point(a_, b_, 2.0), u, v)
        assert _close(n2, torus_normal(PI / 2 - u, PI / 2 - v), 1e-6)                              # 法向量朝外
        w = rng.uniform(-0.5, 0.5)
        assert _close(mobius_point(0.0, w), mobius_point(TAU, -w))                                 # Möbius 的黏法
        rho, phi = abs(u) / PI, v
        q = disk_to_sphere(rho, phi, 0.6)
        Rs = 1 / (0.6 * PI)
        assert abs(np.linalg.norm(q - np.array([0, 0, -Rs])) - Rs) < 1e-12                         # 在球上
        n3 = surface_normal(lambda r_, f_: disk_to_sphere(r_, f_, 0.6), rho + 0.01, phi)
        assert _close(n3, -disk_to_sphere_normal(rho + 0.01, phi, 0.6), 1e-6) or \
            _close(n3, disk_to_sphere_normal(rho + 0.01, phi, 0.6), 1e-6)
    ends = [disk_to_sphere(1.0, p, 1.0) for p in np.linspace(0, TAU, 9)]
    assert all(_close(e, ends[0]) for e in ends)                                                   # ∂D² 收成一點
    for v in rng.normal(size=(30, 6)) + 1j * rng.normal(size=(30, 6)):                             # CP²：D⁴_+ 唯一
        p = cp_normalize(v)
        lam = np.exp(1j * rng.uniform(0, TAU)) * rng.uniform(0.5, 2)
        assert _close(cp_normalize(lam * v), p) and abs(p[-1].imag) < 1e-12 and p[-1].real > 0
        assert abs(p[-1].real - math.sqrt(1 - np.linalg.norm(p[:-1]) ** 2)) < 1e-12
    for x, y in rng.uniform(0, 1, (20, 2)):                                                        # 立方體 → 四面體
        assert _close(cube_to_tetra(x, y, 0, 1), cube_to_tetra(x, 0.3, 0, 1)) and _close(cube_to_tetra(x, y, 1, 1), cube_to_tetra(0.7, y, 1, 1))
    assert len({tuple(np.round(cube_to_tetra(*CUBE_VERTS[i], 1), 9)) for i in range(8)}) == 4 and len(CUBE_EDGES) == 12
    for p in rng.normal(size=(200, 3)):                                                            # S⁰*S⁰*S⁰ 徑向投影到 S²
        f = tuple(0 if p[i] > 0 else 1 for i in range(3))
        V = [OCTA_VERTS[2 * i + f[i]] for i in range(3)]
        bary = np.linalg.solve(np.array(V).T, p / np.abs(p).sum())
        assert np.all(bary > -1e-12) and abs(bary.sum() - 1) < 1e-12                             # 恰在一個面上

    # ---------- Prop 0.16：徑向投影（公式、精確、二分法）----------
    for x, s in rng.uniform([-1, 0], [1, 1], (300, 2)):
        r1 = radial_retract(x, s)
        r2 = radial_retract_numeric(x, s)
        assert _close(r1[0], r2[0], 1e-9) and abs(r1[1] - r2[1]) < 1e-9
        assert (abs(r1[1]) < 1e-12 and abs(r1[0][0]) <= 1 + 1e-12) or abs(abs(r1[0][0]) - 1) < 1e-12   # 落在 U 形上
    for x in np.linspace(-1, 1, 21):
        assert _close(radial_retract(x, 0.0)[0], [x])                                              # 底面不動
    for s in np.linspace(0, 1, 11):
        for x in (-1.0, 1.0):
            r = radial_retract(x, s)
            assert _close(r[0], [x]) and abs(r[1] - s) < 1e-12                                     # 側面不動
    for xy in rng.uniform(-0.7, 0.7, (50, 2)):                                                     # n = 2（圓柱 D²×I）
        s = float(rng.uniform(0, 1))
        r1, r2 = radial_retract(xy, s), radial_retract_numeric(xy, s)
        assert _close(r1[0], r2[0], 1e-9) and abs(r1[1] - r2[1]) < 1e-9
    assert radial_retract_exact(Fraction(3, 10), Fraction(1, 2)) == (Fraction(2, 5), 0)
    assert radial_retract_exact(Fraction(9, 10), Fraction(3, 5)) == (1, Fraction(4, 9))
    for xs in ((0.3, 0.5), (0.9, 0.6)):
        e = radial_retract_exact(Fraction(xs[0]).limit_denominator(100), Fraction(xs[1]).limit_denominator(100))
        nn = radial_retract_numeric(xs[0], xs[1])
        assert abs(float(e[0]) - nn[0][0]) < 1e-9 and abs(float(e[1]) - nn[1]) < 1e-9
    iv = [skeleton_interval(n) for n in range(30)]
    assert iv[0] == (Fraction(1, 2), 1) and all(iv[n][0] == iv[n + 1][1] for n in range(29))
    assert sum(b - a for a, b in iv) == 1 - Fraction(1, 2 ** 30)
    assert interval() * interval() == Cells(4, 4, 1) and (interval() * interval()).chi == Cells(4, 3).chi == 1
    assert Cells(1, 1, 1) * interval() == Cells(2, 3, 3, 1)                                       # D²×I
    cup =Cells._lin((1, Cells(1, 1, 1)), (1, Cells(1, 1) * interval()), (-1, Cells(1, 1)))        # D²×{0} ∪ ∂D²×I（減去重疊的 ∂D²×{0}）
    assert cup == Cells(2, 3, 2) and cup.chi == 1

    # ---------- 黏貼映射 z^k ----------
    for k in range(-3, 4):
        for slide in (0.0, 1.1, 2.5):
            assert degree_unwrap(k, slide) == degree_count(k, slide) == k                         # 兩種算次數
    for k in (0, 1, 2):
        X = sphere(1) + Cells(0, 0, 1)
        assert X.chi == 1                                                                          # χ 看不出 k
    for n in (1, 3, 4, 6):
        a0 = slide_angles(n, 0.0)
        assert np.allclose(np.sort(np.mod(a0, TAU)), np.sort(np.mod(PI / 2 + TAU * np.arange(n) / n, TAU)))
        assert np.allclose(slide_angles(n, 1.0), PI / 2)
    for n in range(1, 8):                                                                          # Sⁿ/Sⁱ ≃ Sⁿ ∨ Sⁱ⁺¹（例 0.14）
        for i in range(n):
            q, wdg = sn_si(n, i)
            assert q.chi == wdg.chi == 1 + (-1) ** n - (-1) ** i
    assert sphere2(2).quotient(sphere(0)).chi == bead_string(1).quotient(interval()).chi == 1     # S²/S⁰ 兩種胞腔結構

    # ---------- 例 0.8、0.9、0.10 ----------
    X8 = bead_string(1)
    assert X8 == Cells(2, 2, 1) and X8.quotient(interval()) == Cells(1, 1, 1) == bouquet(1, 1)     # X/A = S²/S⁰、X/B = S¹∨S²
    assert sphere(1).wedge(sphere(2)) == bouquet(1, 1)
    for n in range(1, 9):
        X, Y, Z, W = torus_with_disks(n), necklace(n), bead_string(n), bouquet(1, n)
        assert X.chi == Y.chi == Z.chi == W.chi == n
        assert Cells._lin((1, X), (-n, Cells(1, 1, 1)), (n, point())) == Y                       # 每個經圓盤各壓成一點
        assert Z.quotient(interval()) == Y                                                         # 繩子壓成一點
        assert Z.quotient(Cells(n + 1, n)) == W                                                    # 前半赤道連成的弧壓成一點
        assert (surface(1).chi + n * 1 - n * 0) == X.chi                                           # 排容：T² ∪ n 個圓盤（交集是圓）
        assert 2 * n - n == Y.chi and 2 * n - (n - 1) + 1 - 2 == Z.chi                             # 球的不交聯集減去黏點
    V8 = sphere(1).wedge(sphere(1))
    assert V8.suspension() == Cells(2, 1, 2) and V8.reduced_suspension() == Cells(1, 0, 2) == sphere(2).wedge(sphere(2))

    # ---------- 習題 ----------
    for p in rng.uniform(-1, 1, (100, 2)):                                                         # 習題 1
        if np.max(np.abs(p)) < 1e-3:
            continue
        q = ex1_retract(p, 1.0)
        assert abs(np.max(np.abs(q)) - 1) < 1e-12
        pl, pr = np.array([-1 + 1e-9, p[1] * 0.999]), np.array([1 - 1e-9, p[1] * 0.999])           # 左右邊黏在一起的點
        ql, qr = ex1_retract(pl, 1.0), ex1_retract(pr, 1.0)
        assert abs(ql[1] - qr[1]) < 1e-6 and abs(abs(ql[0]) - 1) < 1e-12
    for x in rng.normal(size=(50, 4)):                                                             # 習題 2
        assert abs(np.linalg.norm(ex2_retract(x, 1.0)) - 1) < 1e-12 and np.linalg.norm(ex2_retract(x, 0.5)) > 0
        u = x / np.linalg.norm(x)
        assert _close(ex2_retract(u, 0.37), u)
    for v in range(1, 7):                                                                          # 習題 14
        for f in range(1, 7):
            if v + f >= 3:
                r = sphere_vef(v, f)
                assert r["f"] == f and r["e"] == v + f - 2 and r["chi"] == 2
    for N in range(0, 5):                                                                          # 習題 15
        assert len(sinf_subcomplexes(N)) == 3 * (N + 1) + 1
    for _ in range(50):                                                                            # 習題 18
        x, y = np.exp(1j * rng.uniform(0, TAU, 2))
        t = float(rng.uniform(0.01, 0.99))
        z = join_s1_s1(x, y, t)
        assert abs(np.linalg.norm(z) - 1) < 1e-12
        x2, y2, t2 = join_s1_s1_inverse(z)
        assert abs(x2 - x) < 1e-9 and abs(y2 - y) < 1e-9 and abs(t2 - t) < 1e-9
    for n in range(0, 8):                                                                          # 習題 19
        assert (sphere(2) + Cells(0, 0, n)).chi == bouquet(0, n + 1).chi == n + 2
    assert Cells(1, 2, 1).chi == surface(1).chi - sphere(1).chi == 0                               # 習題 20（自交 Klein 瓶）
    for G in graphs[:30]:                                                                          # 習題 25：SX ≃ ⋁S¹ ∨ ⋁S²
        if G.V == 0:
            continue
        SX = Cells(G.V, G.E).suspension()
        c = G.components()
        assert SX.chi == bouquet(c - 1, G.circles).chi
    f0 = lambda xr: xr * 0.0 + 1.0                                                                 # 習題 29：延拓在 t = 0 是 f₀
    F = lambda xr, sr: xr * 0.0 + 1.0 + sr
    for x in np.linspace(-1, 1, 9):
        assert _close(ex29_path(x, 0.0, f0, F), 1.0)
        if abs(x) == 1:
            for t in (0.2, 0.7):
                assert _close(ex29_path(x, t, f0, F), 1.0 + t)                                     # 在 A×I 上就是給的同倫
    return True


if __name__ == "__main__":
    import time

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    check()
    if "--summary" in sys.argv:
        for scene, items in screen_numbers().items():
            print(scene)
            for k, v in items.items():
                print(f"    {k}：{v}")
    print(f"at_cells：胞腔運算與 χ（積、楔和、商、懸垂、錐、聯、粉碎積）、標準空間（Sⁿ 兩種結構、RPⁿ、CPⁿ、M_g、N_h、例 0.8–0.10）、"
          f"多邊形邊字（聯集–查找＝半邊追蹤）、圖（BFS＝Kruskal 生成樹）、粗細字母與兩洞圓盤的纖維、曲面參數式、"
          f"Prop 0.16 徑向投影（公式＝精確＝二分法）、黏貼次數（展開＝穿越計數）、習題 1、2、14、15、18、19、20、24、25、29 "
          f"全部驗證通過（{time.time() - t0:.1f} 秒）")
