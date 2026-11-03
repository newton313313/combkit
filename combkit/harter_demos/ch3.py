# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/ch3.py 複製；請改 harter_sym 那份再同步。
"""
ch3.py —— 第 3 章 Non-Abelian Symmetry Groups（非 Abel 對稱群：C3v、D3、D4、D6、NH3）的演示（28 個）

（相對路徑以 C:\\mypython\\manim\\projects\\harter_sym\\codes\\ 為基準；數學模組 utils/sym_nonabel.py，式子與筆誤見 ref/md/ch03_formulas.md。）
約定：群乘積 ab ＝ 先 b 後 a；C_n 的不可約表示 D^{k_n}(r) = e^{+2πik/n}（書上 §3.6 的 C4 號相反）；運動方程 ẍ = −a x（本徵值 ω²）。

  c3v_multiplication_table      —— §3.1A —— 由 2×2 矩陣算出 (3.1.1) 乘法表、σ₁σ₂ = r ≠ σ₂σ₁、D3 ≅ C3v 與 (3.1.2) σⱼ = Iρⱼ
  c3v_bob_operations            —— §3.1A —— Fig. 3.1.2：三擺錘在六個操作下的位置、先後順序不同結果不同
  mirror_pair_rotation          —— §3.1B —— Fig. 3.1.4–3.1.5：兩次反射 ＝ 轉 2φ；Hamilton 半角弧 σ_{N2}σ_{N1} ＝ 轉動
  hamilton_turn_product         —— §3.1B —— Fig. 3.1.6–3.1.7：弧頭尾相接 ＝ 轉動相乘（含四元數號）、D3 的 ρ₁r = ρ₂
  body_frame_product            —— §3.1C —— Fig. 3.1.8：本體座標的乘法順序反過來（σ̲₂σ̲₁ = r̲，實驗室 σ₂σ₁ = r²）
  d4_c4v_groups                 —— §3.1D —— Fig. 3.1.9、(3.6.1a)：D4 乘法表、轉軸、C4v ≅ D4 ≅ D2d
  c3v_conjugacy_classes         —— §3.2A —— (3.2.2)–(3.2.7)：共軛、類、正規化子、陪集、°c = °G/°N；Fig. 3.2.1 共軛轉動換軸
  c3v_class_algebra             —— §3.2A —— (3.2.1)–(3.2.11)：類算子、類代數表、與一切對易、群平均
  c3v_class_idempotents         —— §3.2B —— (3.2.12)–(3.2.22)：最小方程 c³ − 9c、冪等元 ℙ^α、譜分解
  class_reduction_general       —— §3.2C —— (3.2.18)–(3.2.21)：C3v、D4、D6、Q 的類算子最小方程都無重根；冪零元的反例不在中心
  c3v_subgroup_split            —— §3.3  —— (3.3.1)–(3.3.3)：用 {1, σ₃} 拆 ℙ³ ⇒ P³₁、P³₂
  c3v_elementary_irreps         —— §3.3  —— (3.3.7)–(3.3.17)：基本算子 P_ij、保鑣規則、D³(g)、g = Σ D_ij(g) P_ij
  c3v_complex_split             —— §3.3  —— (3.3.18)、(3.4.24)：用 C3 拆 ℙ³（複數 ε）、D^{3°} = T†D³T
  c3v_regular_representation    —— §3.4A —— (3.4.1)–(3.4.6)：正則表示 𝓡(g)、跡 6,0,…、同態
  regular_rep_reduction         —— §3.4A —— (3.4.7)–(3.4.16)：|P̂^α_ij⟩ 基底把 𝓡(g) 化成 D¹ ⊕ D² ⊕ D³ ⊕ D³
  six_dof_normal_modes          —— §3.4B —— (3.4.19)–(3.4.23)：P_ij 的特徵公式、六自由度彈簧三角形 6×6 → 1+1+2×2、ω
  six_dof_standing_circular     —— §3.4B —— Fig. 3.4.4–3.4.5、(3.4.24)–(3.4.25)：E 模的駐波（更正 Fig. 3.4.4）與圓／橢圓運動
  c3v_characters_from_class_algebra —— §3.5A —— (3.5.3)–(3.5.8)：由類代數推特徵標表、Burnside 法核對、正交關係
  three_pendulum_characters     —— §3.5B —— (3.5.11)–(3.5.15)：三擺的頻率公式（徑向 A1⊕E、切向 A2⊕E）與跡公式求本徵值
  d4_class_algebra_characters   —— §3.6A —— (3.6.1b)–(3.6.3)：D4 類代數、兩個最小方程才分完、特徵標表
  d4_e_splitting                —— §3.6A —— (3.6.4)–(3.6.15)：ℙ^E 用 C2（駐波）或 C4（行波）拆、相關表、Zeeman 分裂
  d4_rotor_levels               —— §3.6A —— (3.6.11)–(3.6.13)、Fig. 3.6.2：D4 位能裡的轉子能階、能隙、B1／B2 波腹
  d6_outer_product_table        —— §3.6B —— (3.6.16)–(3.6.27)：D6 = D3 × C2、特徵標表 ＝ Kronecker 積、E1／E2、相關表
  d6_rotor_levels               —— §3.6B —— Fig. 3.6.5：D6 位能裡的轉子（弱 V = 2、強 V = 36）
  dnh_dnd_tables                —— §3.6C —— (3.6.28)–(3.6.36)：D3h、D3d、D2h、D4h 的表 ＝ 直積；D2d ≅ D4；p. 204 標記筆誤
  nh3_symmetry_reduction        —— §3.7  —— (3.7.1)–(3.7.29)：NH3 的 12 個座標 → 6 零頻 + 2 A1 + 2×2 E、兩個 2×2 久期方程
  nh3_spectrum_fit              —— §3.7  —— (3.7.30)–(3.7.31)、p. 216、Fig. 3.7.4：由紅外頻率反推 D、j、k；k/j 掃描
  pgp_proportionality           —— App.D —— P_i g P_j 對所有 g 都正比於 P_ij（C3v、D4），且有 g 使它不為零
"""
from __future__ import annotations

import math

import numpy as np
import sympy as sp

from .core import PALETTE, demo, load

SN = load("sym_nonabel")
SA = SN.SA
C3V, D4, D6 = SN.C3V, SN.D4, SN.D6
R_ = sp.Rational
EPS = SN.EPS3                                   # ε = e^{2πi/3}

SECTIONS = [
    ("3.1A", "Trigonal Symmetries C3v and D3"),
    ("3.1B", "Reflections and Hamilton's Turns"),
    ("3.1C", "Laboratory and Body Reference Frames"),
    ("3.1D", "Tetragonal Symmetries C4v and D4"),
    ("3.2A", "Class Operators"),
    ("3.2B", "Idempotent Analysis of Class Algebras"),
    ("3.2C", "Does the Class Algebra Reduction Work in General?"),
    ("3.3", "Second Stage of Non-Abelian Symmetry Analysis"),
    ("3.4A", "Group Space and the Regular Representation"),
    ("3.4B", "Deriving and Using P_ij and D_ij(g)"),
    ("3.5A", "Derivation of Irrep Characters"),
    ("3.5B", "Applications of Characters"),
    ("3.6A", "Tetragonal Symmetry"),
    ("3.6B", "Hexagonal Symmetry"),
    ("3.6C", "Higher Dn Symmetries: Dnh and Dnd"),
    ("3.7", "Ammonia (NH3) Vibrational Modes"),
    ("App.D", "Mathematical Properties of P g P"),
]

LABEL_COLORS = {"A_1": "#1f77b4", "A_2": "#2ca02c", "B_1": "#bcbd22", "B_2": "#ff7f0e",
                "E": "#17becf", "E_1": "#17becf", "E_2": "#9467bd"}
CLASS_FILL = ["#ffffff", "#dbe9f6", "#fde2c8", "#d9f0d3", "#e8dff5", "#fff2b3", "#f6d5e5", "#d5f5f2", "#eeeeee", "#f2e6d9"]
ROT_DEG = {"1": 0, "r": 120, "r^2": 240}
U = {"1": "1", "r": "r", "r^2": "r²", "s1": "σ₁", "s2": "σ₂", "s3": "σ₃"}      # 說明文字用的元素名


# ---------------------------------------------------------------- 小工具
def _fl(M) -> np.ndarray:
    return np.array(sp.Matrix(M).evalf(), dtype=float)


def _cx(M) -> np.ndarray:
    return np.array(sp.Matrix(M).evalf(), dtype=complex)


def _vec(G, x) -> np.ndarray:
    """群代數元素 → 依 G.names 的係數向量（複數）。"""
    return np.array([complex(sp.N(x.get(g, 0))) for g in G.names])


def _e3(deg) -> np.ndarray:
    t = math.radians(deg)
    return np.array([math.cos(t), math.sin(t), 0.0])


def _refl(deg) -> np.ndarray:
    t = math.radians(2 * deg)
    return np.array([[math.cos(t), math.sin(t)], [math.sin(t), -math.cos(t)]])


def _lab(G, g) -> str:
    return "$" + G.tex[g].replace(r"\mathbf 1", "1") + "$"


def _tex(x) -> str:
    return "$" + sp.latex(sp.nsimplify(x)) + "$"


def _pstr(p) -> str:
    """sympy 多項式 → 好讀的字串（c**3 - 9*c → c^3 - 9c）。"""
    return str(p.as_expr()).replace("**", "^").replace("*", "")


def _nstr(x) -> str:
    return str(int(round(x))) if abs(x - round(x)) < 1e-9 else f"{x:.3f}"


def _rotor_eigs(n, V, mmax=30, b=0.0) -> np.ndarray:
    """自己寫的平面波基底：H = (m − b)² δ − (V/2)(δ_{m', m±n})（第二種算法）。"""
    ms = np.arange(-mmax, mmax + 1)
    H = np.diag((ms - b) ** 2.0)
    for i in range(len(ms) - n):
        H[i, i + n] = H[i + n, i] = -V / 2
    return np.linalg.eigvalsh(H)


def _draw_table(ax, G, order=None, hi=(), fs=10):
    """乘法表（格子依類上色；hi 是要框紅的 (列, 行)）。"""
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Rectangle
    order = list(order or G.names)
    rows = G.table_rows(order)
    n, ncls = len(order), len(G.classes)
    cls = np.array([[G.class_of(x) for x in row] for row in rows], float)
    ax.imshow(cls, cmap=ListedColormap(CLASS_FILL[:ncls]), vmin=-0.5, vmax=ncls - 0.5)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, _lab(G, rows[i][j]), ha="center", va="center", fontsize=fs)
    for i, j in hi:
        ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="red", lw=2))
    ax.set_xticks(range(n))
    ax.set_xticklabels([_lab(G, g) for g in order], fontsize=fs)
    ax.set_yticks(range(n))
    ax.set_yticklabels([_lab(G, g) for g in order], fontsize=fs)
    ax.xaxis.tick_top()
    ax.grid(False)
    ax.set_xlabel("格子 ab：列 a（後作用）、行 b（先作用）；顏色＝類", fontsize=8)


def _grid(ax, A, rows, cols, labels=None, fs=9, vmax=None, title=None):
    """數字矩陣畫成有字的格子（紅正藍負）。"""
    A = np.real(np.asarray(A, dtype=complex)).astype(float)
    vmax = vmax or max(1.0, float(np.abs(A).max()))
    ax.imshow(A, cmap="RdBu_r", vmin=-1.6 * vmax, vmax=1.6 * vmax, aspect="auto")
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            ax.text(j, i, labels[i][j] if labels is not None else _nstr(A[i, j]), ha="center", va="center", fontsize=fs)
    ax.set_xticks(range(A.shape[1]))
    ax.set_xticklabels(cols, fontsize=fs)
    ax.set_yticks(range(A.shape[0]))
    ax.set_yticklabels(rows, fontsize=fs)
    ax.xaxis.tick_top()
    ax.grid(False)
    if title:
        ax.set_xlabel(title, fontsize=9)


def _mirrors(ax, angles=None, R=1.45, color="0.55"):
    angles = angles if angles is not None else SN.MIRROR_DEG
    for s, a in angles.items():
        u = SN.e2(a) * R
        ax.plot([-u[0], u[0]], [-u[1], u[1]], color=color, lw=1.0, ls="--")
        ax.text(*(u * 1.1), f"$\\sigma_{s[1:]}$", fontsize=9, ha="center", va="center", color=color)


def _bobs(ax, conf, color, ls="-", alpha=1.0, label=None, names=True):
    P = np.array([conf[k] for k in "abc"])
    ax.fill(P[:, 0], P[:, 1], color=color, alpha=0.12 * alpha)
    ax.plot(np.r_[P[:, 0], P[0, 0]], np.r_[P[:, 1], P[0, 1]], color=color, ls=ls, alpha=alpha, label=label, lw=1.6)
    ax.plot(P[:, 0], P[:, 1], "o", color=color, alpha=alpha, ms=5)
    if names:
        for k, p in zip("abc", P):
            ax.text(p[0] * 1.13, p[1] * 1.13, k, fontsize=10, color=color, ha="center", va="center")


def _ring_axes(ax, lim=1.6):
    from matplotlib.patches import Circle
    ax.add_patch(Circle((0, 0), 1, fill=False, ls=":", color="0.7"))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])


def _sphere(ax):
    u, v = np.linspace(0, 2 * np.pi, 25), np.linspace(0, np.pi, 13)
    ax.plot_wireframe(np.outer(np.cos(u), np.sin(v)), np.outer(np.sin(u), np.sin(v)), np.outer(np.ones_like(u), np.cos(v)),
                      color="0.85", lw=0.4)
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()


def _arc3(ax, N1, N2, **kw):
    P = SN.arc_points(N1, N2, 40)
    ax.plot(P[:, 0], P[:, 1], P[:, 2], **kw)


def _arrow(ax, v, color, lw=2.0, start=(0, 0)):
    ax.annotate("", xy=(start[0] + v[0], start[1] + v[1]), xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw))


# ================================================================ §3.1A
@demo("3.1A", "C3v 乘法表、非 Abel 與 D3 同構", pages="pp. 151–153，(3.1.1)–(3.1.2)")
def c3v_multiplication_table(d, a="s1", b="s2"):
    G = C3V
    rows = d.value("乘法表（列 a、行 b、格子 ab）", G.table_rows())
    ab, ba = d.value("ab", G.mul(a, b)), d.value("ba", G.mul(b, a))
    d.value("ab 的 2×2 矩陣", _fl(G.mats[a] * G.mats[b]))
    nc = d.value("ab ≠ ba 的有序對數", sum(G.table[x, y] != G.table[y, x] for x in G.names for y in G.names))
    d.value("元素的階", {g: G.order_of(g) for g in G.names})
    d.say("六個操作：1、r、r²（逆時針轉 0°、120°、240°）與鏡射 σ₁、σ₂、σ₃（鏡線在 120°、60°、0°，固定在紙上）；乘積 ab ＝ 先 b 後 a。")
    d.say("把六個 2×2 矩陣兩兩相乘、再查回名字，就得到 (3.1.1) 的乘法表，與書上的表逐格相同。")
    d.say(f"{U[a]}{U[b]} = {U[ab]}，而 {U[b]}{U[a]} = {U[ba]}：表對主對角線不對稱 ⇒ 非 Abel（{nc} 個有序對不對易）。")
    d.say("書上筆誤（p. 152 正文）：先 σ₂ 後 σ₁ 是 σ₁σ₂ = r（逆時針 120°），括號應為 (r)，不是 (r²)。")
    d.say("四個 3×3 區塊：轉動·轉動＝轉動、反射·反射＝轉動、轉動·反射＝反射。")
    d.say("D3：把 σⱼ 換成繞水平軸（210°、150°、90°）轉 180° 的 ρⱼ；(3.1.2) σⱼ = Iρⱼ，乘法表只換名字（同構）。")
    d.check_true("矩陣相乘得的表 ＝ 書上 (3.1.1)（照抄）", rows == SN.C3V_TABLE_BOOK)
    d.check("σ₁σ₂ = refl(120°)·refl(60°) = R(120°)（精確）", SN.refl2(120) * SN.refl2(60), SN.rot2(120))
    d.check_true(f"{a}{b} 的矩陣 ＝ 表上 {ab} 的矩陣", sp.simplify(G.mats[a] * G.mats[b] - G.mats[ab]) == sp.zeros(2))
    d.check_true("非 Abel：有不對易的對", nc > 0 and not G.is_abelian())
    d.check_true("D3 ≅ C3v（ρⱼ → σⱼ 保持乘法表）", SN.D3.iso_to(G, SN.D3_TO_C3V))
    d.check("(3.1.2) σⱼ = Iρⱼ：鉛直鏡面 ＝ 反演 × 水平軸 180° 轉（三個）",
            np.array([_fl(SN.block3(G.mats[s])) for s in ("s1", "s2", "s3")]),
            np.array([_fl(SN.INV3 * SN.D3.mats[p]) for p in ("p1", "p2", "p3")]))
    hi = [(G.idx[a], G.idx[b]), (G.idx[b], G.idx[a])]

    @d.plot(size=(5.6, 5.2))
    def _(fig):
        ax = fig.add_subplot()
        _draw_table(ax, G, hi=hi, fs=12)


@demo("3.1A", "三擺錘的六個操作與先後順序", pages="pp. 152–153，Fig. 3.1.2")
def c3v_bob_operations(d, start=None):
    pts = {k: np.asarray(v, float) for k, v in (start or SN.BOB_START).items()}
    conf = d.value("六個操作後的位置", {g: SN.config_after(g, pts) for g in C3V.names})
    mid1 = SN.config_after("s1", pts)
    fin21 = SN.config_after("s2", mid1)
    mid2 = SN.config_after("s2", pts)
    fin12 = SN.config_after("s1", mid2)
    d.value("先 σ₁ 再 σ₂：中間、最後", (mid1, fin21))
    d.value("先 σ₂ 再 σ₁：中間、最後", (mid2, fin12))
    ang = lambda p: math.degrees(math.atan2(p[1], p[0]))            # noqa: E731
    t21 = d.value("a 轉過的角（先 σ₁ 再 σ₂，度）", (ang(fin21["a"]) - ang(pts["a"])) % 360)
    t12 = d.value("a 轉過的角（先 σ₂ 再 σ₁，度）", (ang(fin12["a"]) - ang(pts["a"])) % 360)
    arr = lambda c: np.array([c[k] for k in "abc"])                  # noqa: E731
    dist = lambda c: np.array([np.linalg.norm(c["a"] - c["b"]), np.linalg.norm(c["b"] - c["c"]),   # noqa: E731
                               np.linalg.norm(c["c"] - c["a"])])
    d.say("三個擺錘 a、b、c（平衡點在 0°、120°、240°）凍結在同一個非平衡位置；鏡線固定在紙上（Fig. 3.1.2）。")
    d.say("六個操作逐一作用在同一個起點上，得到六個新位置（每次都回到起點再做）。")
    d.say(f"先 σ₁ 再 σ₂：a 的角度變了 {t21:.0f}°（＝順時針 120°），與直接做 r² 一樣 ⇒ σ₂σ₁ = r²。")
    d.say(f"先 σ₂ 再 σ₁：a 的角度變了 {t12:.0f}°（逆時針 120°）⇒ σ₁σ₂ = r；先後順序不同結果不同（非 Abel）。")
    d.say("每個操作都是正交變換，三角形的邊長不變（擺錘的相對位置只被搬動）。")
    d.check("先 σ₁ 再 σ₂ ＝ 直接作用 r²", arr(fin21), arr(conf["r^2"]))
    d.check("先 σ₂ 再 σ₁ ＝ 直接作用 r", arr(fin12), arr(conf["r"]))
    d.check("擺錘 a 的角度變化（atan2 量）：240° 與 120°", [t21, t12], [240.0, 120.0], tol=1e-7)
    d.check("六個操作都保持三角形的三邊長", np.array([dist(conf[g]) for g in C3V.names]), np.tile(dist(pts), (6, 1)))

    @d.plot(size=(11, 4.0))
    def _(fig):
        panels = [("起點與三面鏡子", None, None, None),
                  ("先 $\\sigma_1$ 再 $\\sigma_2$ ＝ $r^2$", mid1, fin21, PALETTE[1]),
                  ("先 $\\sigma_2$ 再 $\\sigma_1$ ＝ $r$", mid2, fin12, PALETTE[2])]
        for k, (title, mid, fin, col) in enumerate(panels):
            ax = fig.add_subplot(1, 3, k + 1)
            _ring_axes(ax)
            _mirrors(ax)
            _bobs(ax, pts, "0.35" if k else PALETTE[0], alpha=0.5 if k else 1.0, label="起點")
            if mid is not None:
                _bobs(ax, mid, col, ls=":", alpha=0.5, label="中間", names=False)
                _bobs(ax, fin, col, label="最後")
                ax.legend(loc="lower left", fontsize=7)
            ax.set_title(title, fontsize=10)


# ================================================================ §3.1B
@demo("3.1B", "兩次反射＝轉動（轉角加倍）、Hamilton 半角弧", pages="pp. 154–156，Fig. 3.1.4–3.1.5")
def mirror_pair_rotation(d, phi=60.0, axis=(1.0, 1.0, 1.0), omega=120.0):
    t = sp.Symbol("phi", real=True)
    M = d.value("⟨σ_φ σ_x⟩（2×2）", _fl(SN.refl2(phi) * SN.refl2(0)))
    v0 = SN.e2(25.0)
    v1 = _refl(0) @ v0
    v2 = _refl(phi) @ v1
    d.value("箭頭：起點、對 0° 線反射、再對 φ 線反射", np.array([v0, v1, v2]))
    turn = d.value("箭頭轉過的角（度）", (math.degrees(math.atan2(v2[1], v2[0]) - math.atan2(v0[1], v0[0]))) % 360)
    ax_ = np.asarray(axis, float) / np.linalg.norm(axis)
    start = np.cross(ax_, [0.0, 0.0, 1.0])
    start = start if np.linalg.norm(start) > 1e-6 else np.cross(ax_, [1.0, 0.0, 0.0])
    N1, N2 = SN.hamilton_arc(ax_, omega, start / np.linalg.norm(start))
    d.value("N1", N1)
    d.value("N2", N2)
    arc = d.value("弧長 ∠(N1, N2)（度）", math.degrees(math.acos(np.clip(N1 @ N2, -1, 1))))
    Rref = d.value("σ_{N2}σ_{N1}", SN.reflection3(N2) @ SN.reflection3(N1))
    d.say("Fig. 3.1.4：先對 x 軸（0°）的鏡線反射、再對 φ 線反射：矩陣 [[cos2φ, sin2φ], [sin2φ, −cos2φ]]·diag(1, −1) ＝ R[2φ]。")
    d.say(f"φ = {phi:g}°：箭頭轉了 {turn:.0f}°，是兩面鏡子夾角的兩倍；矩陣 {np.round(M, 4).tolist()}。")
    d.say("三維（Fig. 3.1.5）：繞 ω̂ 轉 ω ＝ 兩面含軸的鏡子 σ_{N2}σ_{N1}，法向量 N1 → N2 夾 ω/2：一段半角的大圓弧（Hamilton 轉向量）。")
    d.say(f"本例軸 {np.round(ax_, 4).tolist()}、ω = {omega:g}°：弧長 {arc:.1f}°；弧可沿大圓滑動（換 N1 不改變轉動）。")
    d.say("弧 N1 → N2 的四元數就是 (N1·N2, N1×N2)：半角正是第 1 章分析器、第 5 章自旋 ½ 的半角。")
    d.check("符號運算：σ_φσ_x − R[2φ] = 0（任意 φ）", sp.simplify(SN.refl2(t) * SN.refl2(0) - SN.rot2(2 * t)), sp.zeros(2))
    d.check(f"φ = {phi:g}°：箭頭轉了 2φ（atan2 量）", turn, (2 * phi) % 360, tol=1e-7)
    d.check("σ_{N2}σ_{N1}（兩次反射）＝ 四元數算的轉動", Rref, SN.quat_to_rot(SN.quat(ax_, omega)))
    d.check("弧的四元數 (N1·N2, N1×N2) ＝ q(軸, ω)（連號）", SN.arc_quat(N1, N2), SN.quat(ax_, omega))
    d.check("弧長 ＝ ω/2", arc, omega / 2, tol=1e-7)
    starts = [SN.rotate_vec(start / np.linalg.norm(start), ax_, s) for s in (0, 70, 150)]

    @d.plot(size=(9.6, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _ring_axes(ax, 1.3)
        for a_, nm in ((0, "$x$ 線"), (phi, "$\\phi$ 線")):
            u = SN.e2(a_) * 1.25
            ax.plot([-u[0], u[0]], [-u[1], u[1]], "--", color="0.5", lw=1)
            ax.text(u[0] * 1.02, u[1] * 1.02 + 0.06, nm, fontsize=9, color="0.3")
        for v, c, nm in ((v0, PALETTE[0], "起點"), (v1, PALETTE[4], "對 $x$ 線反射"), (v2, PALETTE[1], "再對 $\\phi$ 線反射")):
            _arrow(ax, v, c)
            ax.plot([], [], color=c, label=nm)
        ts = np.radians(np.linspace(25, 25 + 2 * phi, 60))
        ax.plot(0.45 * np.cos(ts), 0.45 * np.sin(ts), color=PALETTE[1], lw=1)
        ax.text(0.5 * math.cos(math.radians(25 + phi)), 0.5 * math.sin(math.radians(25 + phi)), "$2\\phi$", color=PALETTE[1])
        ax.legend(loc="lower left", fontsize=7)
        ax.set_title("兩次反射 ＝ 轉 $2\\phi$（Fig. 3.1.4）", fontsize=10)
        ax3 = fig.add_subplot(1, 2, 2, projection="3d")
        _sphere(ax3)
        ax3.plot(*np.array([-1.3 * ax_, 1.3 * ax_]).T, color="k", lw=1.2)
        for k, s in enumerate(starts):
            a1, a2 = SN.hamilton_arc(ax_, omega, s)
            _arc3(ax3, a1, a2, color=PALETTE[k], lw=3 if k == 0 else 1.8)
            ax3.scatter(*a1, color=PALETTE[k], s=12)
        circ = np.array([SN.rotate_vec(starts[0], ax_, t) for t in np.linspace(0, 360, 73)])
        ax3.plot(*circ.T, color="0.6", lw=0.8, ls=":")
        for lim in (ax3.set_xlim, ax3.set_ylim, ax3.set_zlim):
            lim(-0.85, 0.85)
        ax3.view_init(15, -20)
        ax3.set_title("半角弧 $N_1 \\to N_2$ 可沿大圓滑動", fontsize=10)


@demo("3.1B", "Hamilton 弧相接＝轉動相乘（含 D3 的 ρ₁r = ρ₂）", pages="pp. 156–158，Fig. 3.1.6–3.1.7")
def hamilton_turn_product(d, axis1=(0.0, 0.0, 1.0), deg1=90.0, axis2=(1.0, 0.0, 0.0), deg2=90.0):
    hp = SN.hamilton_product(axis1, deg1, axis2, deg2)
    rv = SN.hamilton_product(axis2, deg2, axis1, deg1)
    for k in ("N1", "P", "N2p", "axis", "deg", "q"):
        d.value(f"乘積 {k}", hp[k])
    d.value("反序的軸、角", (rv["axis"], rv["deg"]))
    Rm = _fl(SN.rot3(axis2, deg2) * SN.rot3(axis1, deg1))
    ax_m, ang_m = SN.axis_angle(Rm)
    ax1, ax2, ax_alt = _e3(SN.D3_AXIS_DEG["p1"]), _e3(SN.D3_AXIS_DEG["p2"]), _e3(SN.D3_AXIS_DEG["p1"] - 180)
    h3 = SN.hamilton_product((0, 0, 1), 120, ax1, 180)
    q_plus = d.value("q(ρ₁, 軸 210°)·q(r)", SN.qmul(SN.quat(ax1, 180), SN.quat((0, 0, 1), 120)))
    q_minus = d.value("q(ρ₁, 軸 30°)·q(r)", SN.qmul(SN.quat(ax_alt, 180), SN.quat((0, 0, 1), 120)))
    d.value("D3 的弧（Fig. 3.1.7）", SN.d3_arcs())
    d.say("Fig. 3.1.6：兩個轉動的半角弧各沿自己的大圓滑到兩圓的交點 P，頭尾相接（中間兩次反射抵消）；乘積的弧 N1 → N2'。")
    d.say(f"先轉 {deg1:g}° 繞 {list(axis1)}、再轉 {deg2:g}° 繞 {list(axis2)}：乘積 {hp['deg']:.1f}°、軸 {np.round(hp['axis'], 4).tolist()}。")
    d.say(f"順序反過來：軸 {np.round(rv['axis'], 4).tolist()}——轉動不可交換（書上例：兩段 45° 弧接成 60° 弧 ⇒ 轉 120°、軸 (1, ∓1, 1)/√3）。")
    d.say("弧 N1 → N2' 的四元數 (N1·N2', N1×N2') 恰為 q₂q₁，連正負號都對（第 5 章的雙群）。")
    d.say("Fig. 3.1.7（D3）：r 是赤道上 60° 的弧、ρⱼ 是過北極 90° 的弧；接起來讀出 ρ₁r = ρ₂（換成鏡子：σ₁r = σ₂）。")
    d.say("四元數的號看 ρ₁ 軸的取向：軸取 210° 得 +q(ρ₂)，取 30° 得 −q(ρ₂)（Fig. 3.1.7(b) 的 (−)）。圖說的 i₁、i₃ 是舊記號（應為 ρ₁、ρ₃）。")
    d.check("弧相接的軸 ＝ 3×3 精確矩陣乘積的軸", hp["axis"], ax_m, tol=1e-9)
    d.check("弧相接的轉角 ＝ 矩陣乘積的轉角", hp["deg"], ang_m, tol=1e-9)
    d.check("弧的四元數 ＝ q₂q₁（含號）", hp["q_arc"], hp["q"])
    d.check_true("順序反過來軸不同（不可交換）", not np.allclose(hp["axis"], rv["axis"]))
    if (tuple(axis1), deg1, tuple(axis2), deg2) == ((0.0, 0.0, 1.0), 90.0, (1.0, 0.0, 0.0), 90.0):
        d.check("書上的例：120°、軸 (1, −1, 1)/√3；反序 (1, 1, 1)/√3",
                np.r_[hp["deg"], hp["axis"], rv["axis"]], np.r_[120, np.array([1, -1, 1, 1, 1, 1]) / math.sqrt(3)], tol=1e-9)
    d.check("D3：ρ₁r ＝ 繞 150° 軸（ρ₂ 軸）轉 180°（|cos| 與角度）", [abs(h3["axis"] @ ax2), h3["deg"]], [1.0, 180.0], tol=1e-9)
    d.check("乘法表：ρ₁r = ρ₂、σ₁r = σ₂", (SN.D3.mul("p1", "r"), C3V.mul("s1", "r")), ("p2", "s2"))
    d.check("四元數的號：軸 210° 得 +q(ρ₂)、軸 30° 得 −q(ρ₂)", np.r_[q_plus, q_minus],
            np.r_[SN.quat(ax2, 180), -SN.quat(ax2, 180)], tol=1e-12)

    @d.plot(size=(9.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1, projection="3d")
        _sphere(ax)
        for a_, c in ((axis1, PALETTE[0]), (axis2, PALETTE[1])):
            n = np.asarray(a_, float) / np.linalg.norm(a_)
            ax.plot(*np.array([0 * n, 1.35 * n]).T, color=c, lw=1.2)
        _arc3(ax, hp["N1"], hp["P"], color=PALETTE[0], lw=3, label="第一段")
        _arc3(ax, hp["P"], hp["N2p"], color=PALETTE[1], lw=3, label="第二段")
        _arc3(ax, hp["N1"], hp["N2p"], color=PALETTE[2], lw=2.2, ls="--", label="乘積")
        for k, nm in (("N1", "$N_1$"), ("P", "$P$"), ("N2p", "$N_2'$")):
            ax.text(*(1.12 * hp[k]), nm, fontsize=10)
        ax.view_init(25, 30)
        ax.legend(loc="lower left", fontsize=7)
        ax.set_title("弧頭尾相接（Fig. 3.1.6）", fontsize=10)
        ax2_ = fig.add_subplot(1, 2, 2, projection="3d")
        _sphere(ax2_)
        arcs = SN.d3_arcs()
        cols = {"r": PALETTE[3], "p1": PALETTE[0], "p2": PALETTE[1], "p3": PALETTE[2]}
        for k, c in cols.items():
            _arc3(ax2_, *arcs[k], color=c, lw=2.6)
            tip = arcs[k][1]
            ax2_.text(*(1.15 * tip), {"r": "$r$", "p1": "$\\rho_1$", "p2": "$\\rho_2$", "p3": "$\\rho_3$"}[k], color=c, fontsize=10)
        ax2_.view_init(30, 60)
        ax2_.set_title("D3 的 Hamilton 弧（Fig. 3.1.7）", fontsize=10)


# ================================================================ §3.1C
def _line_after(T, phi):
    """鏡線（與 x 軸夾 phi 度）被 C3v 元素 T 搬動後的角度。"""
    return phi + ROT_DEG[T] if T in ROT_DEG else 2 * SN.MIRROR_DEG[T] - phi


@demo("3.1C", "實驗室與本體座標：乘法順序反過來", pages="pp. 158–159，Fig. 3.1.8")
def body_frame_product(d, first="s1", second="s2"):
    lab = d.value("實驗室：先 first 再 second", C3V.mul(second, first))
    body = d.value("本體：先 first 再（跟著走的）second", SN.body_product(C3V, first, second))
    pairs = [(a, b) for a in C3V.names for b in C3V.names]
    ok_alg = all(SN.body_product(C3V, a, b) == C3V.mul(a, b) for a, b in pairs)
    ok_geo, geo = True, {}
    for a in C3V.names:
        for b in ("s1", "s2", "s3"):
            M = _refl(_line_after(a, SN.MIRROR_DEG[b])) @ _fl(C3V.mats[a])
            geo[a, b] = next(g for g in C3V.names if np.allclose(_fl(C3V.mats[g]), M))
            ok_geo &= geo[a, b] == C3V.mul(a, b)
    d.value("鏡線跟著走的乘積（幾何）", geo)
    d.say("實驗室座標：鏡面固定在紙上，先 a 後 b 寫成 ba（(3.1.1)）。")
    d.say("本體座標（Fig. 3.1.8）：鏡面畫在物體上、跟著物體走；先做 a，之後的 b 是「被 a 搬過的」鏡面 aba⁻¹。")
    d.say(f"於是本體的先 a 後 b ＝ (aba⁻¹)a ＝ ab：順序反過來。例：先 σ₁ 後 σ₂，本體得 {U[body]}，實驗室得 {U[lab]}（σ̲₂σ̲₁ = r̲、σ₂σ₁ = r²）。")
    d.say("第 5 章：把本體算子當作實驗室算子的逆，乘法規則就恢復；D2 只有 180° 轉、彼此對易，兩種座標沒有差別。")
    d.check_true("36 對：本體的「先 a 後 b」＝ 實驗室的 ab（矩陣 TbT⁻¹T）", ok_alg)
    d.check_true("18 對：把鏡線角度搬過去再反射（純幾何）＝ 實驗室的 ab", ok_geo)
    d.check("先 σ₁ 後 σ₂：本體 r、實驗室 r²", (SN.body_product(C3V, "s1", "s2"), C3V.mul("s2", "s1")), ("r", "r^2"))
    d.check_true("D2：本體 ＝ 實驗室（全部對易）", all(SN.body_product(SN.D2, a, b) == SN.D2.mul(b, a)
                                                   for a in SN.D2.names for b in SN.D2.names))
    pts = {k: np.asarray(v, float) for k, v in SN.BOB_START.items()}
    carried = {s: _line_after(first, a) for s, a in SN.MIRROR_DEG.items()}

    @d.plot(size=(9.0, 4.4))
    def _(fig):
        for k, (title, angles, res, col) in enumerate((
                (f"實驗室：鏡面不動，結果 {lab}", None, lab, PALETTE[1]),
                (f"本體：鏡面跟著走，結果 {body}", carried, body, PALETTE[0]))):
            ax = fig.add_subplot(1, 2, k + 1)
            _ring_axes(ax)
            _mirrors(ax, angles, color="0.55" if k == 0 else PALETTE[3])
            _bobs(ax, pts, "0.4", alpha=0.5, label="起點")
            _bobs(ax, SN.config_after(first, pts), "0.4", ls=":", alpha=0.6, label="做完第一步", names=False)
            _bobs(ax, SN.config_after(res, pts), col, label="最後")
            ax.legend(loc="lower left", fontsize=7)
            ax.set_title(title.replace("r^2", "$r^2$"), fontsize=10)


# ================================================================ §3.1D
@demo("3.1D", "四方對稱：D4、C4v、D2d", pages="p. 159，Fig. 3.1.9；(3.6.1a)")
def d4_c4v_groups(d):
    rows = d.value("D4 乘法表", D4.table_rows())
    RR1, R1R = d.value("R·R₁²", D4.mul("R", "R1^2")), d.value("R₁²·R", D4.mul("R1^2", "R"))
    orders = d.value("元素的階", {g: D4.order_of(g) for g in D4.names})
    axes = {g: SN.axis_angle(_fl(D4.mats[g])) for g in ("R", "R1^2", "R2^2", "i3", "i4")}
    d.value("轉軸與轉角", axes)
    n2 = d.value("2 階元素個數", sum(1 for v in orders.values() if v == 2))
    d.say("D4（Fig. 3.1.9 的四葉扇）：R 繞 z 轉 90°，R₁²、R₂² 繞 x、y 轉 180°，i₃、i₄ 繞對角線 (1, 1, 0)、(1, −1, 0) 轉 180°。")
    d.say(f"乘法表 (3.6.1a) 由 3×3 矩陣算出，與書上逐格相同；R·R₁² = {RR1[0]}{chr(0x2080 + int(RR1[1]))}、R₁²·R = {R1R[0]}{chr(0x2080 + int(R1R[1]))}：不可交換。")
    d.say("C4v（方錐）：把四個水平 180° 轉換成鉛直鏡面 σ₁ = IR₁²、σ₂ = IR₂²、σ₃ = Ii₃、σ₄ = Ii₄；乘法表只換名字。")
    d.say(f"D2d = {{1, R², IR, IR³, IR₁², IR₂², i₃, i₄}} 也同構於 D4（(3.6.32)）；三者都有 {n2} 個 2 階元素、8 個元素。")
    d.check_true("矩陣算的表 ＝ 書上 (3.6.1a)", rows == SN.D4_TABLE_BOOK)
    d.check("R·R₁² = i₃、R₁²·R = i₄", (RR1, R1R), ("i3", "i4"))
    d.check("i₃、i₄ 的轉軸 ∥ (1, ±1, 0)/√2（由矩陣求軸）、轉 180°",
            [abs(axes["i3"][0] @ np.array([1, 1, 0])) / math.sqrt(2), abs(axes["i4"][0] @ np.array([1, -1, 0])) / math.sqrt(2),
             axes["i3"][1], axes["i4"][1]], [1, 1, 180, 180], tol=1e-9)
    d.check_true("C4v ≅ D4、D2d ≅ D4（保持乘法表）", D4.iso_to(SN.C4V, SN.D4_TO_C4V) and SN.D2D.iso_to(D4, SN.D2D_TO_D4))
    d.check("D4_2D 是表示：D(g)D(h) = D(gh)（64 對，數值）",
            max(np.abs(_fl(SN.D4_2D[a]) @ _fl(SN.D4_2D[b]) - _fl(SN.D4_2D[D4.mul(a, b)])).max()
                for a in D4.names for b in D4.names), 0.0)

    @d.plot(size=(10.5, 4.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        sq = np.array([[1, 1], [-1, 1], [-1, -1], [1, -1], [1, 1]])
        ax.fill(sq[:, 0], sq[:, 1], color=PALETTE[0], alpha=0.12)
        ax.plot(sq[:, 0], sq[:, 1], color=PALETTE[0])
        for (u, nm, c) in (((1.6, 0), "$R_1^2$", PALETTE[1]), ((0, 1.6), "$R_2^2$", PALETTE[2]),
                           ((1.3, 1.3), "$i_3$", PALETTE[3]), ((1.3, -1.3), "$i_4$", PALETTE[4])):
            ax.plot([-u[0], u[0]], [-u[1], u[1]], "--", color=c, lw=1.4)
            ax.text(u[0] * 1.06, u[1] * 1.06 + 0.05, nm, color=c, fontsize=11)
        ts = np.radians(np.linspace(10, 80, 40))
        ax.plot(0.5 * np.cos(ts), 0.5 * np.sin(ts), color="k")
        _arrow(ax, (0.5 * math.cos(math.radians(80)) - 0.5 * math.cos(math.radians(70)),
                    0.5 * math.sin(math.radians(80)) - 0.5 * math.sin(math.radians(70))), "k", 1.2,
               start=(0.5 * math.cos(math.radians(70)), 0.5 * math.sin(math.radians(70))))
        ax.text(0.45, 0.25, "$R$", fontsize=11)
        ax.set_xlim(-1.9, 1.9)
        ax.set_ylim(-1.9, 1.9)
        ax.set_aspect("equal")
        ax.set_title("D4 的轉軸（俯視）：C4v 的鏡面在同樣位置", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        _draw_table(ax2, D4, fs=8)


# ================================================================ §3.2A
@demo("3.2A", "共軛類、正規化子與 Lagrange 定理", pages="pp. 159–161，(3.2.2)–(3.2.7)，Fig. 3.2.1")
def c3v_conjugacy_classes(d, h="r", g="s3"):
    G = C3V
    hg = d.value("h g h⁻¹", G.conj(h, g))
    classes = d.value("類", G.classes)
    normal = d.value("正規化子 N_g", {x: G.normalizer(x) for x in G.names})
    cos = d.value("N_r、N_σ₁ 的左陪集", {"r": G.cosets(normal["r"]), "s1": G.cosets(normal["s1"])})
    sizes = d.value("°c = °G/°N", [G.order // len(normal[C[0]]) for C in classes])
    inv = {}
    for x in G.names:
        M = _fl(G.mats[x])
        inv.setdefault((round(np.trace(M), 6), round(np.linalg.det(M), 6)), []).append(x)
    ax_, ang, Tn = SN.conjugate_rotation(_e3(SN.D3_AXIS_DEG["p2"]), 180, _e3(SN.D3_AXIS_DEG["p1"]), 180)
    d.value("ρ₂ρ₁ρ₂⁻¹ 的軸、角、T n̂", (ax_, ang, Tn))
    d.say(f"共軛 (3.2.4)：{U[h]}{U[g]}{U[h]}⁻¹ = {U[hg]}；σ₂σ₁σ₂⁻¹ = σ₃（在乘法表上查兩次）。")
    d.say("Fig. 3.2.1：R' = TRT⁻¹ 是同一個轉角、軸換成 T n̂；ρ₂ρ₁ρ₂⁻¹ = ρ₃（180°，軸從 210° 換到 90°）。")
    d.say(f"三個類 {{1}}、{{r, r²}}、{{σ₁, σ₂, σ₃}}（(3.2.2)–(3.2.3)）：同類的元素「看起來一樣」。")
    d.say("正規化子 N_g ＝ 與 g 對易的元素：N_r = C3（3 個）、N_σ₁ = {1, σ₁}；陪集一個對一個地對應到類裡的元素。")
    d.say(f"Lagrange (3.2.7)：°c = °G/°N = 6/6, 6/3, 6/2 = {sizes}。")
    d.check("rσ₃r⁻¹ = σ₁、σ₂σ₁σ₂⁻¹ = σ₃", (G.conj("r", "s3"), G.conj("s2", "s1")), ("s1", "s3"))
    d.check("(3.2.7) 類的大小（共軛軌道）＝ °G/°N（正規化子）", G.class_sizes(), sizes)
    d.check_true("類 ＝ 依 (跡, 行列式) 分組的 2×2 矩陣（第二種分法）",
                 sorted(map(sorted, classes)) == sorted(map(sorted, inv.values())))
    d.check("陪集 σ₁C3 = {σ₁, σ₂, σ₃}、r{1, σ₁} = {r, σ₃}", (cos["r"][1], cos["s1"][1]), (["s1", "s2", "s3"], ["r", "s3"]))
    d.check("Fig. 3.2.1：ρ₂ρ₁ρ₂⁻¹ 轉 180°、軸 ∥ ρ₃ 軸 ∥ T n̂（四元數 vs 直接轉向量）",
            [ang, abs(ax_ @ _e3(90)), abs(Tn @ _e3(90))], [180.0, 1.0, 1.0], tol=1e-9)
    d.check("乘法表：ρ₂ρ₁ρ₂⁻¹ = ρ₃", SN.D3.conj("p2", "p1"), "p3")

    @d.plot(size=(10.0, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _draw_table(ax, G, fs=11)
        ax2 = fig.add_subplot(1, 2, 2)
        for p, a in SN.D3_AXIS_DEG.items():
            u = SN.e2(a) * 1.3
            c = {"p1": PALETTE[0], "p2": PALETTE[1], "p3": PALETTE[2]}[p]
            ax2.plot([-u[0], u[0]], [-u[1], u[1]], color=c, lw=2)
            ax2.text(u[0] * 1.1, u[1] * 1.1, f"$\\rho_{p[1]}$", color=c, fontsize=12, ha="center")
        u1, u3 = SN.e2(SN.D3_AXIS_DEG["p1"]) * 1.0, SN.e2(90) * 1.0
        ax2.annotate("", xy=u3, xytext=u1, arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2,
                                                           connectionstyle="arc3,rad=-0.4"))
        ax2.text(-1.35, 0.35, "$T=\\rho_2$ 把 $\\rho_1$ 軸\n搬到 $\\rho_3$ 軸", fontsize=9)
        _ring_axes(ax2, 1.6)
        ax2.set_title("$\\rho_2\\rho_1\\rho_2^{-1}=\\rho_3$（Fig. 3.2.1，俯視）", fontsize=10)


@demo("3.2A", "類算子與類代數 (3.2.1b)", pages="pp. 160–162，(3.2.1)–(3.2.11)")
def c3v_class_algebra(d, X=None):
    G = C3V
    X = G.ga(X or {"1": 1, "r": 2, "s1": 3})
    cs = sp.symbols("c1 c2 c3")
    rows = G.class_alg_rows(cs)
    book = [[sp.sympify(s, locals=dict(zip(("c1", "c2", "c3"), cs))) for s in row] for row in SN.C3V_CLASS_ALG_BOOK]
    d.value("類代數表", [[str(x) for x in row] for row in rows])
    struct = d.value("結構常數 γ^k_ij（[i, j, k]）", np.array([[G.struct[i, j] for j in range(3)] for i in range(3)]))
    avg = G.ga_scale(G.ga_add(*[G.ga_mul(G.ga_mul(G.el(h), X), G.el(G.inv(h))) for h in G.names]), R_(1, G.order))
    gam = [sum(X.get(x, 0) for x in C) for C in G.classes]
    want = G.from_class_vec([gam[k] / len(C) for k, C in enumerate(G.classes)])
    d.value("X 的群平均（係數）", _vec(G, avg).real)
    d.say("類算子 (3.2.1a)：c₁ = 1、c₂ = r + r²、c₃ = σ₁ + σ₂ + σ₃（同類元素的和）。")
    d.say("h⁻¹c_g h = c_g：共軛只把類裡的元素互換位置 ⇒ c_g h = h c_g，類算子與群的每個元素對易（(3.2.2)–(3.2.3)）。")
    d.say("類代數表 (3.2.1b)：數乘法表 (3.1.1) 各區塊裡的元素，c₂² = 2c₁ + c₂、c₂c₃ = 2c₃、c₃² = 3c₁ + 3c₂；係數就是結構常數 (3.2.11)。")
    d.say("任何全對易的算子都是 c_k 的組合：對群平均 ℂ = (1/°G)Σ h ℂ h⁻¹ = Σ (γ_g/°c_g) c_g（(3.2.9)–(3.2.10)）。")
    d.say("類算子彼此對易：非 Abel 群裡藏著一個 Abel 的代數（第一階段就在這裡做）。")
    d.check_true("類代數表 ＝ 書上 (3.2.1b)", all(sp.expand(rows[i][j] - book[i][j]) == 0 for i in range(3) for j in range(3)))
    d.check_true("第二種算法：群代數裡直接乘 c_i c_j（36 個乘積）＝ Σ γ^k_ij c_k",
                 all(G.ga_eq(G.ga_mul(G.class_op(i), G.class_op(j)), G.from_class_vec(G.struct[i, j]))
                     for i in range(3) for j in range(3)))
    d.check_true("c_k g = g c_k（每個 g、每個類）",
                 all(G.ga_eq(G.ga_mul(G.el(g), G.class_op(k)), G.ga_mul(G.class_op(k), G.el(g))) for g in G.names for k in range(3)))
    d.check_true("(3.2.9)–(3.2.10)：群平均 ＝ Σ(γ_g/°c_g)c_g", G.ga_eq(avg, want))
    d.check_true("類代數可交換：c_i c_j = c_j c_i", all(G.struct[i, j] == G.struct[j, i] for i in range(3) for j in range(3)))

    @d.plot(size=(5.6, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        A = np.array([[float(sum(struct[i, j])) for j in range(3)] for i in range(3)])
        labels = [["$" + sp.latex(rows[i][j]) + "$" for j in range(3)] for i in range(3)]
        _grid(ax, A, ["$c_1$", "$c_2$", "$c_3$"], ["$c_1$", "$c_2$", "$c_3$"], labels=labels, fs=13, vmax=6,
              title="$c_i c_j$（顏色深淺＝乘積裡元素的個數 ${}^\\circ c_i\\,{}^\\circ c_j$）")


# ================================================================ §3.2B
@demo("3.2B", "類代數的冪等分解 ℙ^α (3.2.12)–(3.2.17)", pages="pp. 162–163")
def c3v_class_idempotents(d, cls=2):
    G = C3V
    c = sp.Symbol("c")
    p = G.min_poly_class(cls)
    roots = d.value("最小方程的根", sorted(sp.roots(p).keys(), key=float, reverse=True))
    d.value("最小方程", _pstr(p))
    ids = G.class_idempotents
    d.value("ℙ^α 的類係數（列 α）", np.array([[float(x) for x in P] for P in ids]))
    d.value("ℙ^α 的群元素係數（列 α）", np.array([_vec(G, P).real for P in G.central_idempotents]))
    spec = d.value("譜分解係數 c_j^(α)（列 α、行 j）", SN.c3v_class_spectral())
    Mc = G.class_matrix(cls)
    e1 = sp.Matrix([1, 0, 0])
    hc = []
    for lam in roots:
        P = sp.eye(3)
        for mu in roots:
            if mu != lam:
                P = P * (Mc - mu * sp.eye(3)) / (lam - mu)
        hc.append((P * e1).applyfunc(sp.nsimplify))
    d.say(f"c₃² = 3c₁ + 3c₂、c₃³ = 9c₃ ⇒ 最小方程 {_pstr(p)} = (c − 3)(c + 3)c = 0（(3.2.12)–(3.2.13)），三個根 3、−3、0。")
    d.say("(3.2.14)（Hamilton–Cayley 再登場）：ℙ^λ = Π_{μ≠λ}(c₃ − μ)/(λ − μ)，例 ℙ¹ = (c₃ + 3)c₃/18 = (c₁ + c₂ + c₃)/6。")
    d.say("(3.2.15)：ℙ¹ = (c₁ + c₂ + c₃)/6、ℙ² = (c₁ + c₂ − c₃)/6、ℙ³ = (2c₁ − c₂)/3；寫成群元素 ℙ³ = (2·1 − r − r²)/3。")
    d.say("正交、完備：ℙ^αℙ^β = δ^{αβ}ℙ^α、ℙ¹ + ℙ² + ℙ³ = 1；又 ℙ^α† = ℙ^α（(3.2.22)）。")
    d.say("譜分解 (3.2.17)：c₁ = ℙ¹ + ℙ² + ℙ³、c₂ = 2ℙ¹ + 2ℙ² − ℙ³、c₃ = 3ℙ¹ − 3ℙ²；係數表就是特徵標表的雛形（§3.5）。")
    d.check("最小方程 c³ − 9c", p.as_expr(), c ** 3 - 9 * c)
    d.check("ℙ^α ＝ 書上 (3.2.15)", sp.Matrix([list(P) for P in ids]), sp.Matrix(SN.C3V_CLASS_IDEMP_BOOK))
    d.check_true("第二種算法：類代數的 3×3 正則矩陣代 Hamilton–Cayley 公式，得同一組 ℙ",
                 all(any(sp.simplify(v - P) == sp.zeros(3, 1) for P in ids) for v in hc))
    d.check_true("ℙ^αℙ^β = δ^{αβ}ℙ^α、Σℙ^α = 1",
                 all(G.class_mul(ids[a], ids[b]) == (ids[a] if a == b else sp.zeros(3, 1)) for a in range(3) for b in range(3))
                 and sum(ids, sp.zeros(3, 1)) == e1)
    d.check("譜分解 (3.2.17) 的係數", spec, sp.Matrix([[1, 2, 3], [1, 2, -3], [1, -1, 0]]))
    d.check_true("類矩陣 C_j 作用在 ℙ^α 上 ＝ c_j^(α)ℙ^α（同時本徵向量）",
                 all(G.class_matrix(j) * ids[a] == spec[a, j] * ids[a] for a in range(3) for j in range(3)))
    d.check_true("(3.2.22) ℙ^α† = ℙ^α", all(G.ga_eq(G.ga_dag(P), P) for P in G.central_idempotents))
    vals = [float(r) for r in roots]

    @d.plot(size=(10.0, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        xs = np.linspace(-4, 4, 200)
        ax.plot(xs, np.polyval([float(cf) for cf in p.all_coeffs()], xs), color=PALETTE[0], label="$c^3-9c$")
        ax.axhline(0, color="0.5", lw=0.8)
        for k, r in enumerate(vals):
            ax.plot(r, 0, "o", color=PALETTE[k + 1], ms=9)
            ax.text(r, 6, f"$P^{k + 1}$", color=PALETTE[k + 1], ha="center", fontsize=11)
        ax.set_xlabel("$c$（類算子 $c_3$ 的本徵值）")
        ax.set_ylabel("最小多項式")
        ax.legend()
        ax2 = fig.add_subplot(1, 2, 2)
        W = np.array([_vec(G, P).real for P in G.central_idempotents])
        x = np.arange(6)
        for a in range(3):
            ax2.bar(x + (a - 1) * 0.26, W[a], 0.26, color=PALETTE[a + 1], label=f"$P^{a + 1}$")
        ax2.set_xticks(x)
        ax2.set_xticklabels([_lab(G, g) for g in G.names])
        ax2.set_ylabel("群元素的係數")
        ax2.legend()
        ax2.set_title("類冪等元寫成群元素", fontsize=10)


# ================================================================ §3.2C
@demo("3.2C", "類代數一定能分解：最小方程無重根", pages="pp. 163–164，(3.2.18)–(3.2.22)")
def class_reduction_general(d):
    groups = [C3V, D4, D6, SN.QUAT]
    rows, ok_sqf, ok_num = [], True, True
    for G in groups:
        for i in range(1, len(G.classes)):
            p = G.min_poly_class(i)
            sqf = sp.gcd(p, p.diff()).degree() == 0
            rts = sorted(float(sp.re(r)) for r in sp.roots(p).keys())
            ev, V = np.linalg.eig(_cx(G.class_matrix(i)))
            distinct = len(set(np.round(ev.real, 6)))
            ok_sqf &= sqf
            ok_num &= distinct == p.degree() and np.linalg.matrix_rank(V, tol=1e-8) == len(G.classes)
            rows.append((G.label, i, _pstr(p), rts))
    d.value("各群各類的最小方程與根", rows)
    Pij = SN.c3v_elementary("cv")
    n = Pij[0, 1]
    d.value("P³₁₂（係數）", _vec(C3V, n))
    central = all(C3V.ga_eq(C3V.ga_mul(C3V.el(g), n), C3V.ga_mul(n, C3V.el(g))) for g in C3V.names)
    d.say("問題：類算子的最小方程若有重根，(3.2.14) 的冪等元公式就不能用。")
    d.say("(3.2.18)–(3.2.21)：若有重根，可造出 n ≠ 0 而 n² = 0；n 與一切對易 ⇒ n†n 也冪零又是 Hermitian ⇒ n†n = 0 ⇒ n = 0，矛盾。")
    d.say(f"逐一驗算 C3v、D4、D6、四元數群 Q 的每一個類算子（共 {len(rows)} 個）：最小方程與其導數互質（無重根）。")
    d.say("數值上：類代數的正則矩陣都可對角化，相異本徵值的個數 ＝ 最小方程的次數。")
    d.say("反例不違反定理：P³₁₂ 冪零（(P³₁₂)² = 0）卻不為零，因為它不與群元素對易（不在類代數裡）；它的 n†n = P³₂₂ ≠ 0。")
    d.check_true("所有最小方程無重根（gcd(p, p′) = 1，sympy）", ok_sqf)
    d.check_true("數值：類矩陣可對角化、相異本徵值數 ＝ 次數（numpy）", ok_num)
    d.check_true("P³₁₂ ≠ 0、(P³₁₂)² = 0、但它不在中心", bool(n) and not C3V.ga_mul(n, n) and not central)
    d.check_true("P³₁₂†P³₁₂ = P³₂₂ ≠ 0（非中心的冪零元不受定理限制）", C3V.ga_eq(C3V.ga_mul(C3V.ga_dag(n), n), Pij[1, 1]))
    d.check_true("(3.2.22) 四個群的 ℙ^α 都 Hermitian", all(G.ga_eq(G.ga_dag(P), P) for G in groups for P in G.central_idempotents))

    @d.plot(size=(7.0, 5.6))
    def _(fig):
        ax = fig.add_subplot()
        for k, (lab, i, _p, rts) in enumerate(rows):
            col = PALETTE[[G.label for G in groups].index(lab)]
            ax.plot(rts, [k] * len(rts), "o", color=col, ms=7)
            ax.plot([min(rts), max(rts)], [k, k], color=col, lw=0.6)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([f"{lab}  第 {i + 1} 類" for lab, i, _p, _r in rows], fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel("最小方程的根（都是單根、都是實數）")
        ax.set_title("每個類算子的最小方程都可分解成相異一次因式", fontsize=10)


# ================================================================ §3.3
@demo("3.3", "第二階段：用子群 {1, σ₃} 拆開 ℙ³", pages="pp. 164–166，(3.3.1)–(3.3.3)")
def c3v_subgroup_split(d, sub="s3"):
    G = C3V
    Pm = G.cyclic_projectors(sub)                                  # [P⁺, P⁻]
    PP = G.central_idempotents
    prods = {(s, a): G.ga_mul(Pm[s], PP[a]) for s in range(2) for a in range(3)}
    grid = d.value("P^± ℙ^α 的係數（列 +1 +2 +3 −1 −2 −3）", np.array([_vec(G, prods[s, a]).real for s in range(2) for a in range(3)]))
    P31, P32 = SN.c3v_split_cv()
    d.value("P³₁、P³₂（係數）", (_vec(G, P31).real, _vec(G, P32).real))
    book31 = G.ga({"1": R_(1, 3), "r": R_(-1, 6), "r^2": R_(-1, 6), "s1": R_(-1, 6), "s2": R_(-1, 6), "s3": R_(1, 3)})
    book32 = G.ga({"1": R_(1, 3), "r": R_(-1, 6), "r^2": R_(-1, 6), "s1": R_(1, 6), "s2": R_(1, 6), "s3": R_(-1, 3)})
    ranks = d.value("𝓡 的秩：ℙ¹、ℙ²、ℙ³、P³₁、P³₂", [int(np.linalg.matrix_rank(_cx(G.regular_of(x)))) for x in (*PP, P31, P32)])
    zero = [(s, a) for s in range(2) for a in range(3) if not prods[s, a]]
    d.say("ℙ³ 不能再用類拆；改用子群 C_v'' = {1, σ₃} 的投影 P^± = (1 ± σ₃)/2（(3.3.1)）。")
    d.say("(3.3.2)：1 = (P⁺ + P⁻)(ℙ¹ + ℙ² + ℙ³) 的六個乘積 → ℙ¹、0、0、ℙ²、P³₁、P³₂（ℙ¹ 對 σ₃ 偶、ℙ² 奇）。")
    d.say("(3.3.3)：P³₁ = (2·1 − r − r² − σ₁ − σ₂ + 2σ₃)/6、P³₂ = (2·1 − r − r² + σ₁ + σ₂ − 2σ₃)/6。")
    d.say(f"在正則表示裡看秩：ℙ¹、ℙ² 各 1，ℙ³ 是 4 ＝ (ℓ = 2)²，拆成兩個秩 2 的 P³₁、P³₂：{ranks}。")
    d.check_true("(3.3.3) P³₁、P³₂ ＝ 書上", G.ga_eq(P31, book31) and G.ga_eq(P32, book32))
    d.check_true("P³₁² = P³₁、P³₂² = P³₂、P³₁P³₂ = 0、P³₁ + P³₂ = ℙ³",
                 G.ga_eq(G.ga_mul(P31, P31), P31) and G.ga_eq(G.ga_mul(P32, P32), P32) and not G.ga_mul(P31, P32)
                 and G.ga_eq(G.ga_add(P31, P32), PP[2]))
    d.check_true(f"子群 {{1, {U[sub]}}}：兩個乘積為零、其餘四個不為零", len(zero) == 2)
    d.check("第二種看法（正則表示的秩）：1、1、4、2、2", ranks, [1, 1, 4, 2, 2])
    labels = [[_tex(sp.nsimplify(x)) if abs(x) > 1e-12 else "0" for x in row] for row in grid]

    @d.plot(size=(7.8, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        rn = [f"$P^{s}P^{a + 1}$" for s in ("+", "-") for a in range(3)]
        _grid(ax, grid, rn, [_lab(G, g) for g in G.names], labels=labels, fs=10, vmax=0.5,
              title="(3.3.2) 的六個乘積（係數）：兩列為零，其餘是 $P^1$、$P^2$、$P^3_1$、$P^3_2$")


@demo("3.3", "基本算子 P_ij 與不可約表示 D³(g)", pages="pp. 166–170，(3.3.7)–(3.3.17)")
def c3v_elementary_irreps(d):
    G = C3V
    P31, P32 = SN.c3v_split_cv()
    Pij = SN.c3v_elementary("cv")
    N = G.ga_mul(G.ga_mul(P31, G.el("s2")), P32)
    DE = G.irrep_from_elementary(Pij)
    d.value("P_ij（係數，鍵 (i, j) 0 起算）", {k: _vec(G, v).real for k, v in Pij.items()})
    d.value("D³(g)", {g: _fl(DE[g]) for g in G.names})
    book_N = G.ga({"r": R_(-1, 4), "r^2": R_(1, 4), "s1": R_(-1, 4), "s2": R_(1, 4)})
    irr = SN.c3v_irreps("cv")
    ok_bg = all(G.ga_eq(G.ga_mul(Pij[i, j], Pij[k, l]), Pij[i, l] if j == k else {})
                for i in range(2) for j in range(2) for k in range(2) for l in range(2))
    ok_rec = True
    for g in G.names:
        parts = [G.ga_scale(G.central_idempotents[0], irr[0][g][0, 0]), G.ga_scale(G.central_idempotents[1], irr[1][g][0, 0])]
        parts += [G.ga_scale(Pij[i, j], DE[g][i, j]) for i in range(2) for j in range(2)]
        ok_rec &= G.ga_eq(G.ga_add(*parts), G.el(g))
    ells = [D["1"].shape[0] for D in irr]
    d.say("冪零的 P³₁₂：P³₁σ₂P³₂ = (−r + r² − σ₁ + σ₂)/4 = (√3/2)P³₁₂（p. 173；參考元素 σ₂，D₁₂(σ₂) = √3/2）。")
    d.say("P³₂₁ = (P³₁₂)†、P³₂₂ = P³₂₁P³₁₂；保鑣規則 (3.3.12)：P^α_ij P^β_kl = δ^{αβ}δ_jk P^α_il（16 個乘積）。")
    d.say("(3.3.11)：P_i g P_j = D_ij(g) P_ij ⇒ D³(r) = R(120°)、D³(σⱼ) = 鏡射矩陣——正是平面上的幾何 2×2 矩陣 (3.3.7)。")
    d.say("(3.3.8)：每個群元素 g = Σ_α Σ_ij D^α_ij(g) P^α_ij（六個元素逐一核對）。")
    d.say(f"(3.3.17)：°G = Σ(ℓ^α)² = {' + '.join(str(l * l) for l in ells)} = 6。")
    d.check_true("P³₁σ₂P³₂ ＝ 書上 (−r + r² − σ₁ + σ₂)/4", G.ga_eq(N, book_N))
    d.check_true("… ＝ (√3/2)P³₁₂", G.ga_eq(N, G.ga_scale(Pij[0, 1], SN.SQ3 / 2)))
    d.check_true("保鑣規則 (3.3.12)（16 個乘積）", ok_bg)
    d.check("由 P_i g P_j 得的 D³ ＝ 平面上的幾何矩陣（第二種算法）", np.array([_fl(DE[g]) for g in G.names]),
            np.array([_fl(G.mats[g]) for g in G.names]))
    d.check_true("(3.3.8) g = Σ D_ij(g) P_ij（六個元素）", ok_rec)
    d.check("(3.3.17) Σℓ² = °G", sum(l * l for l in ells), G.order)

    @d.plot(size=(8.6, 6.8))
    def _(fig):
        gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1])
        ax = fig.add_subplot(gs[0])
        W = np.array([_vec(G, Pij[k]).real for k in ((0, 0), (0, 1), (1, 0), (1, 1))])
        labels = [[_tex(sp.nsimplify(round(x, 12), [sp.sqrt(3)])) if abs(x) > 1e-12 else "0" for x in row] for row in W]
        _grid(ax, W, ["$P_{11}$", "$P_{12}$", "$P_{21}$", "$P_{22}$"], [_lab(G, g) for g in G.names], labels=labels,
              fs=9, vmax=0.4, title="E 的基本算子（群元素的係數）")
        ax2 = fig.add_subplot(gs[1])
        for k, g in enumerate(G.names):
            o = (2.6 * k, 0)
            M = _fl(DE[g])
            ax2.plot(*(np.array(o)[:, None] + 1.0 * np.array([np.cos(np.linspace(0, 6.3, 50)), np.sin(np.linspace(0, 6.3, 50))])),
                     color="0.85", lw=0.8)
            _arrow(ax2, M[:, 0], PALETTE[0], 1.8, start=o)
            _arrow(ax2, M[:, 1], PALETTE[1], 1.8, start=o)
            ax2.text(o[0], -1.55, _lab(G, g), ha="center", fontsize=11)
        ax2.plot([], [], color=PALETTE[0], label="$D(g)$ 第一行")
        ax2.plot([], [], color=PALETTE[1], label="$D(g)$ 第二行")
        ax2.set_xlim(-1.3, 2.6 * 5 + 1.3)
        ax2.set_ylim(-1.9, 2.0)
        ax2.set_aspect("equal")
        ax2.set_xticks([])
        ax2.set_yticks([])
        ax2.legend(loc="upper right", fontsize=7, ncol=2)
        ax2.set_title("$D^3(g)$ 把 $\\hat x$、$\\hat y$ 送到哪裡", fontsize=10)


@demo("3.3", "用 C3 拆 ℙ³：複數的基本算子 (3.3.18)", pages="p. 170，(3.3.18)；p. 183，(3.4.24)")
def c3v_complex_split(d):
    G = C3V
    Pk = G.cyclic_projectors("r")
    P3 = G.central_idempotents[2]
    prods = [G.ga_mul(P3, p) for p in Pk]
    d.value("ε", complex(sp.N(EPS)))
    d.value("ℙ³P^{k₃}（係數，k = 0, 1, 2）", np.array([_vec(G, x) for x in prods]))
    b1 = G.ga({"1": R_(1, 3), "r": sp.conjugate(EPS) / 3, "r^2": EPS / 3})
    b2 = G.ga({"1": R_(1, 3), "r": EPS / 3, "r^2": sp.conjugate(EPS) / 3})
    irc = SN.c3v_irreps("c3")[2]
    Tc = _cx(SN.T_CIRC)
    d.value("D^{3°}(g)", {g: _cx(irc[g]) for g in G.names})
    d.value("T（(3.4.24b)）", Tc)
    eps = np.exp(2j * np.pi / 3)
    d.say("改用 C3 = {1, r, r²} 的投影 P^{k₃} = (1/3)Σ ε^{−kp} r^p（ε = e^{2πi/3}，r P^{k₃} = ε^k P^{k₃}）乘 ℙ³（(3.3.18)）。")
    d.say("P^{0₃}ℙ³ = 0（ℙ³ 裡沒有 C3 的不變部分）；P³₁ = (1 + ε*r + εr²)/3、P³₂ = (1 + εr + ε*r²)/3。")
    d.say("書上筆誤（p. 170，(3.3.18) 第三行）：印成 ℙ³(1 + εr + ε*r)/3，最後一項應為 ε*r²。")
    d.say("對應的表示是複數的：D^{3°}(r) = diag(ε, ε*)、D^{3°}(σ₃) = [[0, 1], [1, 0]]，與實數的 D³ 只差一個么正換基 T（(3.4.24)）。")
    d.say("書上筆誤（p. 183）：印 ε = e^{−2πi/3}；T 的第一行 (1, −i)/√2 是 D³(r) 本徵值 e^{+2πi/3} 的本徵向量。")
    d.check_true("P^{0₃}ℙ³ = 0", not prods[0])
    d.check_true("(3.3.18) 更正後：P^{1₃}ℙ³ = (1 + ε*r + εr²)/3、P^{2₃}ℙ³ = (1 + εr + ε*r²)/3",
                 G.ga_eq(prods[1], b1) and G.ga_eq(prods[2], b2))
    d.check_true("r P^{k₃}ℙ³ = ε^k P^{k₃}ℙ³", all(G.ga_eq(G.ga_mul(G.el("r"), prods[k]), G.ga_scale(prods[k], EPS ** k))
                                                for k in (1, 2)))
    d.check("由基本算子得的 D^{3°} ＝ T†D³T（第二種算法，六個元素）", np.array([_cx(irc[g]) for g in G.names]),
            np.array([Tc.conj().T @ _fl(G.mats[g]) @ Tc for g in G.names]))
    d.check("D³(r)·T 的第一行 ＝ e^{+2πi/3}·第一行", _fl(G.mats["r"]) @ Tc[:, 0], eps * Tc[:, 0])

    @d.plot(size=(9.6, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _ring_axes(ax, 1.4)
        for k, nm in enumerate(("$1$", "$\\varepsilon$", "$\\varepsilon^*$")):
            z = eps ** k
            ax.plot(z.real, z.imag, "o", color=PALETTE[k], ms=9)
            ax.text(z.real * 1.2, z.imag * 1.2, nm, fontsize=13, ha="center", va="center", color=PALETTE[k])
        ax.set_title("$\\varepsilon=e^{2\\pi i/3}$（單位圓上三點）", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        _ring_axes(ax2, 0.5)
        for k, (g, nm) in enumerate((("1", "$1$"), ("r", "$r$"), ("r^2", "$r^2$"))):
            for row, ls, base in ((1, "-", PALETTE[0]), (2, "--", PALETTE[1])):
                z = complex(sp.N(prods[row].get(g, 0)))
                ax2.annotate("", xy=(z.real, z.imag), xytext=(0, 0),
                             arrowprops=dict(arrowstyle="-|>", color=base, lw=1.6, ls=ls))
                ax2.text(z.real * 1.18, z.imag * 1.18 + (0.03 if row == 1 else -0.03), nm, color=base, fontsize=10, ha="center")
        ax2.plot([], [], color=PALETTE[0], label="$P^3_1$ 的係數")
        ax2.plot([], [], color=PALETTE[1], ls="--", label="$P^3_2$ 的係數")
        ax2.legend(loc="lower left", fontsize=7)
        ax2.set_title("$P^3_1=(1+\\varepsilon^* r+\\varepsilon r^2)/3$ 的係數（複平面）", fontsize=10)


# ================================================================ §3.4A
@demo("3.4A", "群空間與正則表示 R(g)", pages="pp. 170–172，(3.4.1)–(3.4.6)")
def c3v_regular_representation(d, x=None):
    G = C3V
    x = G.ga(x or {"1": 1, "r": 2, "s2": -1})
    Rs = {g: _fl(G.regular(g)) for g in G.names}
    d.value("𝓡(g)（6×6）", Rs)
    tr = d.value("跡 Tr 𝓡(g)", [int(round(np.trace(Rs[g]))) for g in G.names])
    book_r = np.array([[0, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0],
                       [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1], [0, 0, 0, 1, 0, 0]], float)
    hom = max(np.abs(Rs[a] @ Rs[b] - Rs[G.mul(a, b)]).max() for a in G.names for b in G.names)
    e1 = np.eye(6)[:, 0]
    d.value("|x⟩ = x|1⟩", _vec(G, x).real)
    d.say("群空間：六個群元素當六個正交的基底 |g⟩ = g|1⟩、⟨g|h⟩ = δ_{g,h}（(3.4.1)–(3.4.2)）。")
    d.say("正則表示 (3.4.3)：𝓡_{hf}(g) = ⟨h|g|f⟩ = δ_{g, hf⁻¹}；每個 𝓡(g) 是 6×6 置換矩陣，1 出現在乘法表上 g 的位置。")
    d.say(f"(3.4.5)：只有 𝓡(1) 有對角元，跡 = {tr}。")
    d.say("(3.4.6)：群代數元素 x 對應向量 |x⟩ = x|1⟩，⟨g|x⟩ 就是 x 裡 g 的係數；書上 (3.4.6b) 的 γ_g* g 應為 γ_g* g†（筆誤）。")
    d.check("𝓡(r) ＝ 書上 (3.4.4)", Rs["r"], book_r)
    d.check("(3.4.5) 跡 = °G δ_{g,1}", tr, [6, 0, 0, 0, 0, 0])
    d.check("同態 𝓡(g)𝓡(h) = 𝓡(gh)（36 對，數值）", hom, 0.0)
    d.check("(3.4.1) 𝓡(g)|1⟩ = |g⟩", np.array([Rs[g] @ e1 for g in G.names]), np.eye(6))
    d.check("(3.4.6) |x⟩ = 𝓡(x)|1⟩ ＝ x 的係數向量", _fl(G.regular_of(x)) @ e1, _vec(G, x).real)

    @d.plot(size=(9.6, 4.6))
    def _(fig):
        labs = [_lab(G, g) for g in G.names]
        for k, g in enumerate(("r", "s1")):
            ax = fig.add_subplot(1, 2, k + 1)
            ax.imshow(Rs[g], cmap="Blues", vmin=0, vmax=1.4)
            ax.set_xticks(range(6))
            ax.set_xticklabels(["$|" + l.strip("$") + "\\rangle$" for l in labs])
            ax.set_yticks(range(6))
            ax.set_yticklabels(["$\\langle " + l.strip("$") + "|$" for l in labs])
            ax.xaxis.tick_top()
            ax.grid(False)
            ax.set_xlabel(f"$R({G.tex[g]})$：把 $|f\\rangle$ 送到 $|{G.tex[g]}\\,f\\rangle$（藍＝1）", fontsize=9)


@demo("3.4A", "|P̂^α_ij⟩ 基底把 R(g) 化成塊對角", pages="pp. 173–178，(3.4.7)–(3.4.16)，Fig. 3.4.2–3.4.3")
def regular_rep_reduction(d, g="r"):
    G = C3V
    from scipy.linalg import block_diag
    T = SN.c3v_regular_T()
    Tf = _fl(T)
    keys = ["P1", "P2", "P11", "P21", "P12", "P22"]
    book = sp.Matrix.hstack(*[SN.GROUP_VECTORS_BOOK[k] for k in keys])
    irr = SN.c3v_irreps("cv")
    blocks = {h: Tf.T @ _fl(G.regular(h)) @ Tf for h in G.names}
    want = {h: block_diag(_fl(irr[0][h]), _fl(irr[1][h]), _fl(irr[2][h]), _fl(irr[2][h])) for h in G.names}
    d.value("T（行：|P̂¹⟩ |P̂²⟩ |P̂³₁₁⟩ |P̂³₂₁⟩ |P̂³₁₂⟩ |P̂³₂₂⟩）", Tf)
    d.value(f"T†𝓡({g})T", blocks[g])
    lhs = G.regular("r") * SN.GROUP_VECTORS_BOOK["P11"]
    rhs = -SN.GROUP_VECTORS_BOOK["P11"] / 2 + SN.SQ3 / 2 * SN.GROUP_VECTORS_BOOK["P21"]
    d.say("(3.4.7)–(3.4.8)：把冪等元與基本算子當成群空間的向量 |P̂^α_ij⟩ = P^α_ij|1⟩/√N^α（N^α = ℓ^α/°G）。")
    d.say("|P̂¹⟩ = (1,1,1,1,1,1)/√6 是膨脹、|P̂²⟩ = (1,1,1,−1,−1,−1)/√6 是轉動；E 的四個向量：左指標 ＝ 對 σ₃ 的整體宇稱，右指標 ＝ 每個質點的局部對稱。")
    d.say("(3.4.11)：⟨P̂^α_ij|g|P̂^β_kl⟩ = D^α_ik(g)δ^{αβ}δ_jl：g 只動左指標 ⇒ 右指標 j 相同的兩個向量各成一份 D³。")
    d.say("(3.4.16)：T†𝓡(g)T = D¹ ⊕ D² ⊕ D³ ⊕ D³（基底 P¹、P²、P³₁₁、P³₂₁、P³₁₂、P³₂₂）。")
    d.say("(3.4.12c)：r|P̂³₁₁⟩ = −½|P̂³₁₁⟩ + (√3/2)|P̂³₂₁⟩（Fig. 3.4.3；繞了一大圈的 cos 120° = −½）。")
    d.check("T ＝ 書上 (3.4.8) 的六個向量（精確）", T, book)
    d.check("T 是正交矩陣", Tf.T @ Tf, np.eye(6))
    d.check("(3.4.16) 六個 g：T†𝓡(g)T ＝ D¹ ⊕ D² ⊕ D³ ⊕ D³", np.array([blocks[h] for h in G.names]),
            np.array([want[h] for h in G.names]))
    d.check("(3.4.12c) r|P̂³₁₁⟩（精確）", lhs, rhs)

    @d.plot(size=(9.6, 4.6))
    def _(fig):
        names = ["$P^1$", "$P^2$", "$P^3_{11}$", "$P^3_{21}$", "$P^3_{12}$", "$P^3_{22}$"]
        for k, h in enumerate((g, "s1")):
            ax = fig.add_subplot(1, 2, k + 1)
            _grid(ax, blocks[h], names, names, fs=8, vmax=1.0, title=f"$T^\\dagger R({G.tex[h]})T$：塊對角 1+1+2+2")
            for b in (0.5, 1.5, 3.5):
                ax.axhline(b, color="k", lw=0.8)
                ax.axvline(b, color="k", lw=0.8)


# ================================================================ §3.4B
@demo("3.4B", "六自由度彈簧三角形：6×6 → 1 + 1 + 2×2", pages="pp. 178–182，(3.4.19)–(3.4.23)，Fig. 3.4.1")
def six_dof_normal_modes(d, k1=4, k2=8, alpha=15, m=1):
    G = C3V
    row = d.value("第一列 ⟨1|a|g⟩（(3.4.21b)）", [float(x) for x in SN.six_dof_first_row(k1, k2, alpha, m)])
    A = _fl(SN.six_dof_matrix(k1, k2, alpha, m))
    Ag = SN.six_dof_geometric(k1, k2, alpha, m)
    d.value("6×6 加速度矩陣", A)
    a1, a2, a3 = SN.six_dof_blocks(k1, k2, alpha, m)
    b1, b2, b3 = SN.six_dof_blocks_book(k1, k2, alpha, m)
    d.value("a^(1)、a^(2)、a^(3)", (float(a1), float(a2), _fl(a3)))
    w2 = SN.six_dof_omega2(k1, k2, alpha, m)
    om = d.value("ω：A1、A2、E₊、E₋", [math.sqrt(float(w2["A1"])), math.sqrt(float(w2["A2"])),
                                     math.sqrt(float(w2["E"][0])), math.sqrt(max(float(w2["E"][1]), 0))])
    num = d.value("6×6 數值 ω²（由小到大）", np.sort(np.linalg.eigvalsh(Ag)))
    irr = SN.c3v_irreps("cv")
    Pij = SN.c3v_elementary("cv")
    ok19 = all(G.ga_eq(G.ga({h: R_(2, 6) * sp.conjugate(irr[2][h][j, k]) for h in G.names}), Pij[j, k])
               for j in range(2) for k in range(2))
    Nal = [G.central_idempotents[0].get("1", 0), Pij[0, 0].get("1", 0), Pij[1, 1].get("1", 0)]
    d.say("(3.4.19)：P^α_jk = (ℓ^α/°G)Σ_g D^α*_jk(g) g——有了表示就直接寫出基本算子；N^α = ⟨1|P^α_jj|1⟩ = ℓ^α/°G（(3.4.20)）。")
    d.say(f"Fig. 3.4.1：三個質量 m 在正三角形頂點、三邊彈簧 k₁、每個質點兩根 k₂ 接牆（與座標夾 α）；本系列 k₁ = {k1}、k₂ = {k2}、m = {m}、α = {alpha}°。")
    d.say(f"a 與每個 g 對易 ⇒ 只要第一列 (3.4.21b)：{np.round(row, 4).tolist()}；⟨g|a|h⟩ = ⟨1|a|g⁻¹h⟩。")
    d.say("(3.4.22)：⟨P̂^α_ij|a|P̂^β_kl⟩ = (Σ_g D^α*_jl(g)⟨1|a|g⟩)δ_ik δ^{αβ} ⇒ 6×6 化成 a^(1)、a^(2) 與兩份相同的 2×2 a^(3)（(3.4.23b)）。")
    d.say(f"ω² = {float(a1):g}、{float(a2):g}、{float(w2['E'][0]):.4g}、{float(w2['E'][1]):.4g} ⇒ ω = {', '.join(f'{x:.4f}' for x in om)}（E 各二重）。")
    d.check("對稱算的 6×6（第一列）＝ 彈簧幾何直接算的 6×6", A, Ag)
    d.check_true("(3.4.19) P_jk = (2/6)Σ D*_jk(g) g ＝ 子群分裂得的基本算子", ok19)
    d.check("(3.4.20) N^α = ℓ^α/°G：1/6、1/3、1/3", Nal, [R_(1, 6), R_(1, 3), R_(1, 3)])
    d.check("(3.4.22) 投影 ＝ 書上 (3.4.23b)", np.r_[float(a1), float(a2), _fl(a3).ravel()], np.r_[float(b1), float(b2), _fl(b3).ravel()])
    d.check("ω²（1 + 1 + 2×2）＝ 6×6 數值本徵值", sorted([float(w2["A1"]), float(w2["A2"])] + [float(x) for x in w2["E"]] * 2), num)

    @d.plot(size=(10.0, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        pos = [SN.e2(120 * p) for p in range(3)]
        P = np.array(pos + [pos[0]])
        ax.plot(P[:, 0], P[:, 1], color="0.4", lw=2, zorder=1)
        beta = 45 - float(alpha)
        for p in range(3):
            for sg in (1, -1):
                u = SN.e2(120 * p + sg * beta)
                ax.plot([pos[p][0], pos[p][0] + 0.55 * u[0]], [pos[p][1], pos[p][1] + 0.55 * u[1]], color=PALETTE[6], lw=1.2)
            ax.plot(*pos[p], "o", color="k", ms=10, zorder=3)
        for g in G.names:
            o = pos[SN.SIX_MASS[g]]
            u = SN.e2(SN.SIX_ANGLES[g]) * 0.4
            _arrow(ax, u, PALETTE[0], 1.5, start=o)
            t = G.tex[g].replace(r"\mathbf 1", "1")
            ax.text(o[0] + 1.35 * u[0], o[1] + 1.35 * u[1], f"$|{t}\\rangle$", fontsize=9, ha="center", va="center")
        ax.text(-0.3, 0.05, "$k_1$", fontsize=10, color="0.3")
        ax.plot([], [], color=PALETTE[6], label="$k_2$（接牆）")
        ax.legend(loc="lower right", fontsize=7)
        ax.set_xlim(-1.4, 1.8)
        ax.set_ylim(-1.5, 1.5)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title("座標 $|g\\rangle=g|1\\rangle$（Fig. 3.4.1）", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        s = math.sin(math.radians(2 * float(alpha)))
        ks = np.linspace(0, 12, 61)
        lines = {"$A_1$": [], "$A_2$": [], "$E_+$": [], "$E_-$": []}
        for kk in ks:
            m3 = np.array([[0.75 * k1 + kk * (1 + s), 0.75 * k1], [0.75 * k1, 0.75 * k1 + kk * (1 - s)]]) / m
            e = np.sort(np.linalg.eigvalsh(m3))[::-1]
            for key, v in zip(lines, ((3 * k1 + kk * (1 + s)) / m, kk * (1 - s) / m, e[0], max(e[1], 0))):
                lines[key].append(math.sqrt(max(v, 0)))
        for (key, ys), c in zip(lines.items(), (PALETTE[0], PALETTE[2], PALETTE[5], PALETTE[3])):
            ax2.plot(ks, ys, color=c, label=key)
        ax2.axvline(k2, color="0.5", ls=":")
        ax2.plot([k2] * 4, om, "ko", ms=4)
        ax2.set_xlabel("$k_2$")
        ax2.set_ylabel("$\\omega$")
        ax2.legend(fontsize=8)
        ax2.set_title("由 (3.4.23b) 的四個頻率對 $k_2$", fontsize=10)


@demo("3.4B", "E 模：駐波（Fig. 3.4.4）與圓周運動 (3.4.24)–(3.4.25)", pages="pp. 182–184，Fig. 3.4.4–3.4.5")
def six_dof_standing_circular(d, k1=4, k2=8, alpha=15, m=1):
    A0 = SN.six_dof_geometric(k1, 0, alpha, m)
    fixed, book = SN.fig344_vectors("fixed"), SN.fig344_vectors("book")
    def resid(v):
        v = _fl(v)[:, 0]
        lam = v @ A0 @ v / (v @ v)
        return lam, float(np.linalg.norm(A0 @ v - lam * v))
    rf = d.value("更正的 Fig. 3.4.4：(Rayleigh 商, 殘差)", {k: resid(v) for k, v in fixed.items()})
    rb = d.value("照印的型 2：(Rayleigh 商, 殘差)", {k: resid(book[k]) for k in ("y+", "y-")})
    c0 = SN.six_dof_circular(k1, 0, alpha, m)
    c1 = SN.six_dof_circular(k1, k2, alpha, m)
    d.value("k₂ = 0 的圓：rmin、rmax、轉向", (c0["rmin"], c0["rmax"], c0["sense"]))
    ratio = d.value(f"k₂ = {k2} 的橢圓長短軸比", float(c1["rmax"][0] / c1["rmin"][0]))
    x, y, w = SN.six_dof_mode(k1, k2, alpha, m, 0)
    a3 = _fl(SN.six_dof_blocks(k1, k2, alpha, m)[2])
    ev, V = np.linalg.eigh(a3)
    cvec = V[:, np.argmax(ev)]
    z = x + 1j * y
    Rr = _fl(C3V.regular("r"))
    eps = np.exp(2j * np.pi / 3)
    trajs = {}
    for key, kk in (("0", 0), ("k2", k2)):
        xx, yy, ww = SN.six_dof_mode(k1, kk, alpha, m, 0)
        trajs[key] = np.array([SN.six_dof_displacements(math.cos(t) * xx + math.sin(t) * yy) for t in np.linspace(0, 2 * np.pi, 73)])
    d.value("三個質點的軌跡（k₂ = 0 與 k₂）", trajs)
    d.say("k₂ = 0（Fig. 3.4.4）：ω² = 3k₁/m = 12（A1）、3k₁/2m = 6（E）與 0（三重：x、y 平移與轉動），E 的兩個駐波夥伴各擺各的。")
    d.say("書上筆誤（p. 182）：型 2 的兩欄印錯；更正為 (|P̂³₂₁⟩ ± |P̂³₂₂⟩)/√2——照印的「+」欄不是本徵向量（Rayleigh 商 3k₁/4m）。")
    d.say("(3.4.24)–(3.4.25)：T = [[1, 1], [−i, i]]/√2 把 E 換成圓形基底；x(t) = Re[e^{−iωt}(|x⟩ + i|y⟩)] = cos ωt|x⟩ + sin ωt|y⟩。")
    d.say(f"k₂ = 0：三個質點各走半徑 {c0['rmin'][0]:.4f}（= 1/√3）的圓、都順時針（|x⟩ + i|y⟩ 屬於 2₃：r → ε*）。")
    d.say(f"k₂ = {k2}：每個質點走長短軸比 {ratio:.4f} 的橢圓（徑向、切向半軸 ∝ a^(3) 本徵向量的兩個分量），三個橢圓互轉 120°。")
    d.check("更正的四個 E 向量都是本徵向量（殘差 0）", [v[1] for v in rf.values()], [0.0] * 6, tol=1e-9)
    d.check("照印「+」欄：Rayleigh 商 3k₁/4m、殘差 ≠ 0", [rb["y+"][0], rb["y+"][1] > 0.1], [3 * k1 / (4 * m), True], tol=1e-9)
    d.check("k₂ = 0：半徑 1/√3 的圓、三個都順時針", np.r_[c0["rmin"], c0["rmax"], c0["sense"]],
            np.r_[[1 / math.sqrt(3)] * 6, [-1] * 3], tol=1e-9)
    d.check("橢圓長短軸比 ＝ a^(3) 本徵向量分量比（第二種算法）", ratio, max(abs(cvec)) / min(abs(cvec)), tol=1e-9)
    d.check("𝓡(r)(|x⟩ + i|y⟩) = ε*(|x⟩ + i|y⟩)（屬於 2₃）", Rr @ z, np.conj(eps) * z, tol=1e-9)
    d.check("T†D³(r)T = diag(ε, ε*)（ε = e^{+2πi/3}）", _cx(SN.T_CIRC).conj().T @ _fl(C3V.mats["r"]) @ _cx(SN.T_CIRC),
            np.diag([eps, np.conj(eps)]))

    @d.plot(size=(10.0, 4.6))
    def _(fig):
        pos = [SN.e2(120 * p) for p in range(3)]
        for k, (key, title) in enumerate((("0", "$k_2=0$：三個同大的圓（順時針）"), ("k2", f"$k_2={k2}$：長短軸比 {ratio:.2f} 的橢圓"))):
            ax = fig.add_subplot(1, 2, k + 1)
            P = np.array(pos + [pos[0]])
            ax.plot(P[:, 0], P[:, 1], color="0.75", lw=1.5)
            tr = trajs[key]
            sc = 0.45 / max(1e-9, np.abs(tr).max())
            for p in range(3):
                path = pos[p] + sc * tr[:, p, :]
                ax.plot(path[:, 0], path[:, 1], color=PALETTE[p], lw=1.8)
                ax.plot(*pos[p], "k.", ms=6)
                ax.annotate("", xy=path[4], xytext=path[0], arrowprops=dict(arrowstyle="-|>", color=PALETTE[p], lw=1.5))
            ax.set_aspect("equal")
            ax.set_xlim(-1.2, 1.6)
            ax.set_ylim(-1.4, 1.4)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(title, fontsize=10)


# ================================================================ §3.5A
@demo("3.5A", "由類代數推出特徵標表 (3.5.3)–(3.5.8)", pages="pp. 184–186")
def c3v_characters_from_class_algebra(d, weights=(1.0, 2.3, 0.7)):
    G = C3V
    ids = G.class_idempotents
    ells, T = G.char_table_class_algebra()
    d.value("ℓ^α", [int(l) for l in ells])
    d.value("特徵標表（列 A1 A2 E、行 1 (r,r²) (σ)）", _fl(T))
    Ttr = G.char_table_traces(SN.c3v_irreps("cv"))
    sz = G.class_sizes()
    built = [sp.Matrix([ells[a] * sp.conjugate(T[a, k]) / G.order for k in range(3)]) for a in range(3)]
    Cm = [_fl(G.class_matrix(j)) for j in range(3)]
    ev, V = np.linalg.eig(sum(w * C for w, C in zip(weights, Cm)))
    burn = []
    for k in range(3):
        v = V[:, k]
        lam = np.array([(Cm[j] @ v)[np.argmax(abs(v))] / v[np.argmax(abs(v))] for j in range(3)])
        ell = math.sqrt(G.order / np.sum(np.abs(lam) ** 2 / np.array(sz)))
        burn.append(np.real(ell * lam / np.array(sz)))
    burn = sorted(burn, key=lambda r: (r[0], -r[2]))
    d.value("Burnside 法（類矩陣同時本徵向量）得的表", np.array(burn))
    irr = SN.c3v_irreps("cv")
    great = 0.0
    for a, Da in enumerate(irr):
        for b, Db in enumerate(irr):
            la, lb = Da["1"].shape[0], Db["1"].shape[0]
            for i in range(la):
                for j in range(la):
                    for k in range(lb):
                        for l in range(lb):
                            s = sum(np.conj(complex(Da[g][i, j])) * complex(Db[g][k, l]) for g in G.names)
                            great = max(great, abs(s - (G.order / la if (a == b and i == k and j == l) else 0)))
    Tf = _fl(T)
    d.say("(3.5.1)–(3.5.2)：χ^α(g) = Tr D^α(g)，同類同值——特徵標與基底無關。")
    d.say("(3.5.3)：ℙ^α = (ℓ^α/°G)Σ_類 χ^α*_g c_g；反過來讀：ℙ^α = Σ p^α_g c_g ⇒ ℓ^α = (°G p^α₁)^{1/2}、χ^α*_g = p^α_g °G/ℓ^α（(3.5.4)–(3.5.7)）。")
    d.say("ℓ = (6·1/6)^{1/2}、(6·1/6)^{1/2}、(6·2/3)^{1/2} = 1、1、2 ⇒ (3.5.8)：A1 (1, 1, 1)、A2 (1, 1, −1)、E (2, −1, 0)。")
    d.say("第二種算法（Burnside，習題 3.5.1）：三個類矩陣有共同本徵向量，本徵值 λ_j = °c_j χ_j/ℓ，再用正交歸一定 ℓ。")
    d.say("正交關係（習題 3.5.2）：Σ_j °c_j χ^α*_j χ^β_j = °G δ^{αβ}、Σ_α χ^α*_j χ^α_k = (°G/°c_j)δ_jk、Σ_g D^α*_ij D^β_kl = (°G/ℓ)δδδ。")
    d.check("類代數得的表 ＝ 跡（由不可約表示）＝ 書上 (3.5.8)", [_fl(T), _fl(Ttr)], [np.array(SN.C3V_CHARS_BOOK, float)] * 2)
    d.check("ℓ^α = (°G p^α₁)^{1/2} = 1, 1, 2", [int(l) for l in ells], [1, 1, 2])
    d.check_true("(3.5.3) 由特徵標組回 ℙ^α", all(sp.simplify(built[a] - ids[a]) == sp.zeros(3, 1) for a in range(3)))
    d.check("Burnside 法（數值本徵向量）得同一張表", np.array(burn), Tf, tol=1e-9)
    d.check("列正交 Σ°c χ*χ = 6δ、行正交 Σ_α χ*χ = (6/°c)δ",
            [Tf @ np.diag(sz) @ Tf.T, Tf.T @ Tf], [6 * np.eye(3), np.diag([6 / s for s in sz])])
    d.check("大正交定理（36 個和，最大誤差）", great, 0.0, tol=1e-9)

    @d.plot(size=(9.6, 4.0))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _grid(ax, Tf, ["$A_1$", "$A_2$", "$E$"], ["$1$", "$(r,r^2)$", "$(\\sigma_1\\sigma_2\\sigma_3)$"], fs=12, vmax=2,
              title="(3.5.8) $C_{3v}$ 特徵標表")
        ax2 = fig.add_subplot(1, 2, 2)
        P = np.array([[float(x) for x in Pv] for Pv in ids])
        x = np.arange(3)
        for a in range(3):
            ax2.bar(x + (a - 1) * 0.26, P[a] * G.order / float(ells[a]), 0.26, color=PALETTE[a], label=f"$p^\\alpha\\,{{}}^\\circ G/\\ell$，第 {a + 1} 列")
        ax2.set_xticks(x)
        ax2.set_xticklabels(["$c_1$", "$c_2$", "$c_3$"])
        ax2.axhline(0, color="0.4", lw=0.8)
        ax2.legend(fontsize=7)
        ax2.set_title("$\\chi^*=p\\,{}^\\circ G/\\ell$（(3.5.7)）", fontsize=10)


# ================================================================ §3.5B
@demo("3.5B", "特徵標的應用：三擺的頻率公式與跡公式", pages="pp. 186–190，(3.5.11)–(3.5.15)")
def three_pendulum_characters(d, a=1, b=1):
    G = C3V
    ells, T = G.char_table_class_algebra()
    Rp = {g: _fl(SN.pendulum_rep(g)) for g in G.names}
    Rt = {g: np.sign(np.linalg.det(_fl(G.mats[g]))) * Rp[g] for g in G.names}
    tr = d.value("Tr 𝓡（徑向，類 1、r、σ）", [int(round(np.trace(Rp[C[0]]))) for C in G.classes])
    trt = d.value("Tr 𝓡（切向）", [int(round(np.trace(Rt[C[0]]))) for C in G.classes])
    f = d.value("f^α（徑向）", [int(x) for x in SN.pendulum_frequencies()])
    ft = d.value("f^α（切向）", [int(x) for x in G.frequencies(trt)])

    def ranks(R):
        out = []
        for al in range(3):
            P = sum(float(T[al, G.class_of(g)]) * R[g] for g in G.names) * float(ells[al]) / G.order
            out.append(int(np.linalg.matrix_rank(P, tol=1e-9)) // int(ells[al]))
        return out
    A = _fl(SA.ring_matrix(3, a, b))
    trag = d.value("Tr⟨a g⟩（類 1、r、σ）", [float(np.trace(A @ Rp[C[0]])) for C in G.classes])
    eig = SN.pendulum_trace_eigs(a, b)
    d.value("a^α（A1、A2、E）", eig)
    num = d.value("⟨a⟩ 的數值本徵值", np.sort(np.linalg.eigvalsh(A)))
    sz = G.class_sizes()
    wrong = sum(float(T[0, k]) * trag[k] for k in range(3)) / G.order
    d.value("照印 (3.5.13)（不乘類大小）的 A1", wrong)
    d.say("頻率公式 (3.5.11)：f^α = (1/°G)Σ_類 °c_g χ^α*_g Tr𝓡(g)——只要每個類的跡就知道每個不可約表示出現幾次。")
    d.say(f"三擺徑向擺動：Tr𝓡 = {tr}（每面鏡子上恰一個擺不動）⇒ f = {f}：A1 ⊕ E。")
    d.say(f"切向擺動（第 2 章的環）：鏡射把切向位移反號，Tr𝓡(σ) = −1 ⇒ f = {ft}：A2 ⊕ E（書外的補充）。")
    d.say(f"跡公式 (3.5.13)–(3.5.14)：不必對角化；⟨a⟩ 第一列 (2a + b, −a, −a)，Tr⟨a g⟩ = {trag} ⇒ a^{{A1}} = b、a^E = 3a + b。")
    d.say(f"a = {a}、b = {b}：本徵值 {eig[0]}、{eig[2]} ⇒ ω = {math.sqrt(float(eig[0])):.4f}、{math.sqrt(float(eig[2])):.4f}（＝ 第 2 章 H206）。")
    d.say(f"書上筆誤（p. 189，(3.5.13)）：c_g 應為類的大小 °c_g；照印 A1 會得 (3a + 4b)/6 = {wrong:.4f}。")
    d.check("(3.5.11) f（徑向）＝ 投影算子的秩/ℓ（數值）", f, ranks(Rp))
    d.check("切向：f = (0, 1, 1) ＝ 投影算子的秩/ℓ", [ft, ranks(Rt)], [[0, 1, 1], [0, 1, 1]])
    d.check("Tr⟨a g⟩ = 3(2a + b)、−3a、b", trag, [3 * (2 * a + b), -3 * a, b])
    d.check("跡公式的 a^{A1}、a^E ＝ 數值本徵值", [float(eig[0]), float(eig[2]), float(eig[2])], num)
    d.check("照印式子 A1 = (3a + 4b)/6", wrong, (3 * a + 4 * b) / 6)

    @d.plot(size=(10.0, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        pos = [SN.e2(90 + 120 * p) for p in range(3)]
        V = np.linalg.eigh(A)[1]
        modes = {"$A_1$": np.ones(3) / math.sqrt(3), "$E$": np.array([2, -1, -1]) / math.sqrt(6)}
        for k, (nm, v) in enumerate(modes.items()):
            off = np.array([-1.3 + 2.6 * k, 0])
            for p in range(3):
                o = off + 0.8 * pos[p]
                ax.plot([off[0], o[0]], [off[1], o[1]], color="0.75", lw=0.8)
                ax.plot(*o, "o", color="k", ms=6)
                _arrow(ax, 0.6 * v[p] * pos[p], PALETTE[k], 2.0, start=o)
            ax.text(off[0], -1.25, nm + "（徑向）", ha="center", fontsize=10)
        ax.set_xlim(-2.6, 2.6)
        ax.set_ylim(-1.5, 1.6)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"徑向擺動 ＝ $A_1\\oplus E$（頻率 {f}）", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        xs = np.linspace(0, 2, 41)
        ax2.plot(xs, [b] * len(xs), color=PALETTE[0], label="$a^{A_1}=b$")
        ax2.plot(xs, 3 * xs + b, color=PALETTE[5], label="$a^{E}=3a+b$（二重）")
        ax2.plot(xs, (3 * xs + 4 * b) / 6, color=PALETTE[1], ls=":", label="照印 (3.5.13) 的 $A_1$")
        ax2.plot([a] * 3, num, "ko", ms=5, label="數值對角化")
        ax2.set_xlabel("$a$")
        ax2.set_ylabel("$\\omega^2$")
        ax2.legend(fontsize=7)
        ax2.set_title("跡公式的本徵值（$b$ 固定）", fontsize=10)


# ================================================================ §3.6A
@demo("3.6A", "D4 的類代數、兩個最小方程與特徵標表", pages="pp. 190–191，(3.6.1b)–(3.6.3)")
def d4_class_algebra_characters(d):
    G = D4
    e, c2, cR, c1, c3 = cs = sp.symbols("e c2 cR c1 c3")
    rows = G.class_alg_rows(cs)
    d.value("類代數表（類 1、c₂、c_R、c₁、c₃）", [[str(x) for x in r] for r in rows])
    book = {(2, 2): 2 * e + 2 * c2, (2, 3): 2 * c3, (2, 4): 2 * c1, (3, 3): 2 * e + 2 * c2, (3, 4): 2 * cR, (4, 4): 2 * e + 2 * c2,
            (1, 1): e, (1, 2): cR, (1, 3): c1, (1, 4): c3}
    c = sp.Symbol("c")
    mp = d.value("最小方程（c₂、c_R、c₁、c₃）", [str(G.min_poly_class(i).as_expr()) for i in range(1, 5)])
    n_one = d.value("只用 c_R 的方程得到的冪等元個數", len(G.class_idempotents_of(2)))
    ells, T, perm = SN.book_order(G, SN.D4_CHARS_BOOK)
    Tf = d.value("特徵標表（列 A1 B1 A2 B2 E）", _fl(T))
    ids = [G.class_idempotents[a] for a in perm]
    sz = G.class_sizes()
    built = [sp.Matrix([ells[a] * T[a, k] / G.order for k in range(5)]) for a in range(5)]
    ok_hom = all(T[a, G.class_of(x)] * T[a, G.class_of(y)] == T[a, G.class_of(G.mul(x, y))]
                 for a in range(4) for x in G.names for y in G.names)
    trE = [int(sp.Matrix(SN.D4_2D[C[0]]).trace()) for C in G.classes]
    d.say("類：{1}、c₂ = {R²}、c_R = {R, R³}、c₁ = {R₁², R₂²}、c₃ = {i₃, i₄}；(3.6.1b)：c_R² = c₁² = c₃² = 2·1 + 2c₂、c_Rc₁ = 2c₃、c_Rc₃ = 2c₁、c₁c₃ = 2c_R。")
    d.say(f"c_R³ = 4c_R、c₁³ = 4c₁：一個最小方程 c³ − 4c 只有三個根，只分出 {n_one} 個冪等元；要兩個方程合起來才分出五個（(3.6.2)）。")
    d.say("(3.6.2)：ℙ^{A1, B1, A2, B2} = (1 + c₂ ± c_R ± c₁ ± c₃)/8、ℙ^E = (1 − c₂)/2。")
    d.say("(3.6.3) 特徵標表：A1、B1、A2、B2、E；Σℓ² = 1 + 1 + 1 + 1 + 4 = 8。E 列 (2, −2, 0, 0, 0) 就是平面上 2×2 作用的跡。")
    d.check_true("類代數表 ＝ 書上 (3.6.1b)（列出的 10 格）且可交換",
                 all(sp.expand(rows[i][j] - v) == 0 and sp.expand(rows[j][i] - v) == 0 for (i, j), v in book.items()))
    d.check("最小方程：c₂² = 1、其餘 c³ − 4c", [G.min_poly_class(i).as_expr() for i in range(1, 5)],
            [c ** 2 - 1, c ** 3 - 4 * c, c ** 3 - 4 * c, c ** 3 - 4 * c])
    d.check("一個方程 3 個、合起來 5 個冪等元", [n_one, len(G.class_idempotents)], [3, 5])
    d.check("類代數得的表 ＝ 書上 (3.6.3)", T, sp.Matrix(SN.D4_CHARS_BOOK))
    d.check_true("(3.6.2)／(3.5.3)：由特徵標組回 ℙ^α", all(sp.simplify(built[a] - ids[a]) == sp.zeros(5, 1) for a in range(5)))
    d.check_true("第二種核對：四個一維列都是同態 χ(g)χ(h) = χ(gh)（256 對）", ok_hom)
    d.check("E 列 ＝ 平面作用 D4_2D 的跡", list(T.row(4)), trE)

    @d.plot(size=(6.4, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        _grid(ax, Tf, ["$A_1$", "$B_1$", "$A_2$", "$B_2$", "$E$"],
              ["$1$", "$R^2$", "$(R,R^3)$", "$(R_1^2,R_2^2)$", "$(i_3,i_4)$"], fs=11, vmax=2,
              title="(3.6.3) $D_4$ 特徵標表：$A$ 在 $R$ 下不變、$B$ 變號")


@demo("3.6A", "拆 ℙ^E：駐波（C2）與行波（C4）、相關表與 Zeeman", pages="pp. 191–196，(3.6.4)–(3.6.15)，Fig. 3.6.3")
def d4_e_splitting(d, V=2, b=0.1):
    G = D4
    ells, T, perm = SN.book_order(G, SN.D4_CHARS_BOOK)
    PE = G.central_idempotents[perm[4]]
    sC2 = G.split(PE, G.cyclic_projectors("R1^2"))
    sC4 = G.split(PE, G.cyclic_projectors("R"))
    q = R_(1, 4)
    b_C2 = [G.ga({"1": q, "R^2": -q, "R1^2": q, "R2^2": -q}), G.ga({"1": q, "R^2": -q, "R1^2": -q, "R2^2": q})]
    b_C4 = [G.ga({"1": q, "R^2": -q, "R": -sp.I * q, "R^3": sp.I * q}), G.ga({"1": q, "R^2": -q, "R": sp.I * q, "R^3": -sp.I * q})]
    d.value("C2 分裂（係數）", [_vec(G, x).real for x in sC2])
    d.value("C4 分裂（係數）", [_vec(G, x) for x in sC4])
    Es = G.irreps("R1^2", "i3")[-1]
    Ec = G.irreps("R", "R1^2")[-1]
    d.value("駐波 D^E(g)", {g: _fl(Es[g]) for g in G.names})
    d.value("行波 D^{°E}(g)", {g: _cx(Ec[g]) for g in G.names})
    corr = d.value("相關表 D4 → C4（列 A1 B1 A2 B2 E、行 0₄ 1₄ 2₄ 3₄）", G.correlation(G.subgroup_of("R"), SN.cn_chars(4), T))
    eigR = np.linalg.eigvals(_fl(SN.D4_2D["R"]))
    ks = sorted(int(round(np.angle(z) / (np.pi / 2))) % 4 for z in eigR)
    zee = d.value(f"Zeeman 最低三個（V = {V}、b = {b}）：(能量, κ)", SN.dn_zeeman(4, V, b, 3))
    own = d.value("自己的平面波對角化（最低三個）", _rotor_eigs(4, V, 40, b)[:3])
    d.say("用 C2 = {1, R₁²} 拆 ℙ^E（實數、駐波）：(3.6.6b) P^E₁ = (1 − R² + R₁² − R₂²)/4、P^E₂ = (1 − R² − R₁² + R₂²)/4 ⇒ D^E ＝ (3.6.7) 平面上的作用。")
    d.say("用 C4 拆（複數、行波）：(1 − R² − iR + iR³)/4（R → +i，1₄）、(1 − R² + iR − iR³)/4（R → −i，3₄）；D^{°E}(R) = diag(i, −i)、D^{°E}(R₁²) = [[0, 1], [1, 0]]。")
    d.say("約定：書上 §3.6 用 D^{1₄}(R) = −i，所以書上的 P^E_{1₄} 是這裡的 P^E_{3₄}；p. 192 的 C4 = {1, R, R², R⁴} 應為 R³（筆誤）。")
    d.say("相關表 (3.6.15)：A1、A2 → 0₄；B1、B2 → 2₄；E → 1₄ + 3₄（D^E(R) 的本徵值 ±i）。p. 190 的「D_{4n}」、p. 195 的「D4 = {1, R, R², R³}」應為 D4、C4。")
    d.say(f"Zeeman（Fig. 3.6.3）：加磁場 H = (m − b)² − V cos 4φ，ρ 不再是對稱，E 分成 (1₄) 與 (3₄)：{', '.join(f'{x:.4f}' for x, _ in zee)}。")
    d.check_true("(3.6.6b) C2 分裂 ＝ 書上", len(sC2) == 2 and all(G.ga_eq(x, y) for x, y in zip(sC2, b_C2)))
    d.check_true("C4 分裂（本系列約定）：1₄、3₄ 兩個", len(sC4) == 2 and all(G.ga_eq(x, y) for x, y in zip(sC4, b_C4)))
    d.check("駐波 D^E（由基本算子）＝ 平面作用 D4_2D（(3.6.7)）", np.array([_fl(Es[g]) for g in G.names]),
            np.array([_fl(SN.D4_2D[g]) for g in G.names]))
    d.check("行波：D^{°E}(R) = diag(i, −i)、D^{°E}(R₁²) = [[0, 1], [1, 0]]", [_cx(Ec["R"]), _cx(Ec["R1^2"])],
            [np.diag([1j, -1j]), np.array([[0, 1], [1, 0]])])
    d.check("相關表 D4 → C4", corr, sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 1]]))
    d.check("E → 1₄ + 3₄：D^E(R) 的本徵值 ±i（第二種算法）", ks, [1, 3])
    d.check("Zeeman：C4 分塊對角化 ＝ 自己的全平面波對角化", [x for x, _ in zee], own, tol=1e-9)
    if (V, b) == (2, 0.1):
        d.check("本系列的數字 −0.1145、0.6552、1.0340", [round(x, 4) for x, _ in zee], [-0.1145, 0.6552, 1.0340])

    @d.plot(size=(6.6, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        bs = np.linspace(0, 0.5, 41)
        lev = {k: [] for k in range(4)}
        for bb in bs:
            for kap in range(4):
                msk = np.arange(-12, 13) * 4 + kap
                H = np.diag((msk - bb) ** 2.0)
                for i in range(len(msk) - 1):
                    H[i, i + 1] = H[i + 1, i] = -V / 2
                lev[kap].append(np.linalg.eigvalsh(H)[0])
        for kap, nm, c in ((0, "$0_4$（$A_1$）", PALETTE[0]), (1, "$1_4$", PALETTE[5]), (3, "$3_4$", PALETTE[3]), (2, "$2_4$（$B_1$）", PALETTE[9])):
            ax.plot(bs, lev[kap], color=c, label=nm)
        ax.axvline(b, color="0.5", ls=":")
        ax.set_xlabel("磁場參數 $b$")
        ax.set_ylabel("能量（$\\hbar^2/2\\mu r^2$）")
        ax.legend(fontsize=8)
        ax.set_title(f"$V={V}$：$E$ 能階的 Zeeman 分裂（Fig. 3.6.3）", fontsize=10)


def _rotor_demo(d, n, V_weak, V_strong, count, nV=8):
    """D_n 轉子：弱／強位能能階、標記、與自己的對角化比較；回傳畫圖要的資料。"""
    weak = d.value(f"V = {V_weak} 的能階 (能量, 標記)", SN.dn_levels(n, V_weak, count))
    strong = d.value(f"V = {V_strong} 的能階 (能量, 標記)", SN.dn_levels(n, V_strong, count))
    Vs = np.linspace(V_strong / nV, V_strong, nV)
    lev, labs = SN.dn_level_paths(n, Vs, count)
    free = SN.dn_free_levels(n, count)
    d.value("V 的取樣、能階路徑、標記", (Vs, lev, labs))
    d.value("自由轉子 (m², 標記)", free)
    own_w = _rotor_eigs(n, V_weak)[:count]
    own_s = _rotor_eigs(n, V_strong)[:count]
    d.check("弱、強位能的能階 ＝ 自己寫的平面波對角化", [[e for e, _ in weak], [e for e, _ in strong]], [own_w, own_s], tol=1e-8)
    d.check_true("標記沿每一條能階路徑不變（＝ 弱位能的標記）", all(row == [l for _, l in weak] for row in labs))
    return weak, strong, Vs, lev, labs, free


def _rotor_plot(fig, n, V_strong, Vs, lev, labs, free, extra=None):
    ax = fig.add_subplot(1, 2 if extra else 1, 1)
    xs = np.r_[0.0, Vs]
    for i in range(lev.shape[1]):
        ys = np.r_[free[i][0], lev[:, i]]
        ax.plot(xs, ys, color=LABEL_COLORS.get(labs[-1][i], "k"), lw=1.6)
        ax.text(xs[-1] * 1.01, ys[-1], f"${labs[-1][i]}$", fontsize=8, va="center", color=LABEL_COLORS.get(labs[-1][i], "k"))
    ax.set_xlim(0, V_strong * 1.12)
    ax.set_xlabel("位能深度 $V$（$V(\\phi)=-V\\cos n\\phi$）")
    ax.set_ylabel("能量")
    ax.set_title(f"$D_{n}$ 轉子：Bohr 能階 → Bloch 能帶", fontsize=10)
    if extra:
        extra(fig.add_subplot(1, 2, 2))


@demo("3.6A", "D4 位能裡的轉子：能隙、B1／B2 波腹", pages="pp. 193–196，(3.6.11)–(3.6.13)，Fig. 3.6.2")
def d4_rotor_levels(d, V_weak=2, V_strong=16, count=8):
    n = 4
    weak, strong, Vs, lev, labs, free = _rotor_demo(d, n, V_weak, V_strong, count)
    gap = d.value("2×2（m = ±2）：B1、B2", tuple(float(x) for x in SN.dn_gap_2x2(n, V_weak)))
    eB1 = next(e for e, l in weak if l == "B_1")
    eB2 = next(e for e, l in weak if l == "B_2")
    phis = np.linspace(0, 2 * np.pi, 361)
    rho1, rho2 = SN.dn_density(n, V_weak, "B_1", phis), SN.dn_density(n, V_weak, "B_2", phis)
    d.value("|ψ|²（B1、B2，φ 從 0 到 2π）", (phis, rho1, rho2))
    i45 = 45
    d.say("V(φ) = −V cos 4φ（谷在 0°、90°、180°、270°）；自由轉子 ε = m²，標記由 m mod 4：0 → A1、±1 → E、±2 → B1（cos 2φ）、B2（sin 2φ）、±4 → A1、A2。")
    d.say("規則 (3.6.11)–(3.6.13)：A 在 R（轉 90°）下不變、B 變號；下標 1、2 ＝ 對谷上的 180° 轉 ρ 偶、奇。")
    d.say(f"弱位能 V = {V_weak}：m = ±2 由 G(±4) = −V/2 耦合，2×2 給 B1 = {gap[0]:g}、B2 = {gap[1]:g}（能隙 {gap[1] - gap[0]:g}）；全基底數值能隙 {eB2 - eB1:.4f}。")
    d.say("B1 的 |ψ|² 波腹在谷（能量低），B2 在山頂；能階：" + "、".join(f"{l} {e:.4f}" for e, l in weak[:count]) + "。")
    d.say(f"強位能 V = {V_strong}：分成兩簇 (A1 E B1) 與 (B2 E A2)——井愈深簇愈窄（緊束縛，第 2 章）；標記沿每一條連續帶過去。")
    d.check("2×2 能隙 ≈ 數值能隙（弱位能）", eB2 - eB1, gap[1] - gap[0], tol=0.01)
    d.check_true("B1 波腹在谷（φ = 0）、B2 波腹在山頂（φ = 45°）",
                 rho1[0] > 50 * rho1[i45] and rho2[i45] > 50 * max(rho2[0], 1e-300))
    if (V_weak, V_strong, count) == (2, 16, 8):
        d.check("本系列的數字（V = 2；V = 16 的兩簇）",
                [[round(e, 4) for e, _ in weak], [round(e, 4) for e, _ in strong]],
                [[-0.1242, 0.8358, 0.8358, 2.9697, 4.9678, 9.0975, 9.0975, 15.9792],
                 [-6.0558, -5.8194, -5.8194, -5.5627, 9.5168, 11.4095, 11.4095, 14.6889]])

    @d.plot(size=(10.0, 4.4))
    def _(fig):
        def extra(ax):
            ax.plot(np.degrees(phis), rho1 / rho1.max(), color=LABEL_COLORS["B_1"], label="$B_1$")
            ax.plot(np.degrees(phis), rho2 / rho2.max(), color=LABEL_COLORS["B_2"], label="$B_2$")
            ax.plot(np.degrees(phis), 0.5 - 0.4 * np.cos(n * phis), color="0.6", ls=":", label="位能（示意）")
            ax.set_xticks(range(0, 361, 90))
            ax.set_xlabel("$\\phi$（度）")
            ax.set_ylabel("$|\\psi|^2$（歸一到最大 1）")
            ax.legend(fontsize=7, loc="upper right")
            ax.set_title(f"$V={V_weak}$：$B_1$ 波腹在谷、$B_2$ 在山頂", fontsize=10)
        _rotor_plot(fig, n, V_strong, Vs, lev, labs, free, extra)


# ================================================================ §3.6B
@demo("3.6B", "D6 = D3 × C2：特徵標表是 Kronecker 積", pages="pp. 196–201，(3.6.16)–(3.6.27)，Fig. 3.6.4")
def d6_outer_product_table(d):
    G = D6
    ells, T, perm = SN.book_order(G, SN.D6_CHARS_BOOK)
    K = SN.outer_table(SN.C2_CHARS, SN.D3_CHARS)
    d.value("特徵標表（列 A1 A2 E2 B1 B2 E1）", _fl(T))
    d3part = ["1", "h^2", "h^4", "p1", "p2", "p3"]
    blk = lambda g: _fl(G.mats[g])[:2, :2]                         # noqa: E731
    E1 = {g: blk(g) for g in G.names}
    E2 = {g: blk(g if g in d3part else G.mul("h^3", g)) for g in G.names}
    d.value("D^{E1}(g)、D^{E2}(g)", (E1, E2))
    rep_err = max(max(np.abs(D[a] @ D[b] - D[G.mul(a, b)]).max() for a in G.names for b in G.names) for D in (E1, E2))
    trE = [[float(np.trace(D[C[0]])) for C in G.classes] for D in (E2, E1)]
    T6 = G.correlation(G.subgroup_of("h"), SN.cn_chars(6), T)
    T2 = G.correlation(["1", "p3"], SN.C2_CHARS, T)
    d.value("相關表 D6 → C6、D6 → {1, ρ₃}", (T6, T2))
    ax_p = {p: SN.axis_angle(_fl(G.mats[p])) for p in ("p1", "p2", "p3", "p1'", "p2'", "p3'")}
    d.value("ρ、ρ' 的轉軸", ax_p)
    h3c = all(G.mul("h^3", g) == G.mul(g, "h^3") for g in G.names)
    s, c = math.sqrt(3) / 2, 0.5
    d.say("(3.6.16)：D6 = D3 × C2 = {1, h², h⁴, ρ₁, ρ₂, ρ₃} × {1, h³}；h³（轉 180°）與一切對易，ρⱼ' = ρⱼh³ 的軸與 ρⱼ 垂直（Fig. 3.6.4）。")
    d.say("(3.6.17)：特徵標表 ＝ C2 表 ⊗ D3 表（Kronecker 積），與 D6 自己的類代數算出的表逐格相同；列 A1、A2、E2、B1、B2、E1。")
    d.say("(3.6.18)–(3.6.19)：D^{E1} ＝ D^E(D3)·D^B(C2)：D^{E1}(h) = R(60°)——像向量一樣轉。")
    d.say("(3.6.20)–(3.6.21)：D^{E2} ＝ D^E(D3)·D^A(C2)：D^{E2}(h) = D^{E2}(h⁴) = R(240°)——轉 2ω_z，像二階張量。")
    d.say("相關表 (3.6.27)：D6 → C6：A1、A2 → 0₆；B1、B2 → 3₆；E1 → 1₆ + 5₆；E2 → 2₆ + 4₆。D6 → {1, ρ₃}：A1、B1 → 0₂；A2、B2 → 1₂；E → 0₂ + 1₂。")
    d.check("Kronecker 積 C2 ⊗ D3 ＝ D6 類代數的表 ＝ 書上 (3.6.17)", [_fl(K), _fl(T)], [np.array(SN.D6_CHARS_BOOK, float)] * 2)
    d.check_true("h³ 與每個元素對易（中心）", h3c)
    d.check("D^{E1}、D^{E2} 是表示（各 144 對，數值）", rep_err, 0.0)
    d.check("D^{E2}、D^{E1} 的跡 ＝ 表上 E2、E1 列", trE, [list(map(float, T.row(2))), list(map(float, T.row(5)))])
    d.check("(3.6.18)–(3.6.20) 書上的矩陣", [E1["h"], E1["h^4"], E2["h"], E2["h^4"]],
            [np.array([[c, -s], [s, c]]), np.array([[-c, s], [-s, -c]]), np.array([[-c, s], [-s, -c]]), np.array([[-c, s], [-s, -c]])])
    d.check("(3.6.27) 相關表 D6 → C6", T6, sp.Matrix([[1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 1, 0], [0, 0, 0, 1, 0, 0],
                                                 [0, 0, 0, 1, 0, 0], [0, 1, 0, 0, 0, 1]]))
    d.check("(3.6.27) 相關表 D6 → {1, ρ₃}", T2, sp.Matrix([[1, 0], [0, 1], [1, 1], [1, 0], [0, 1], [1, 1]]))
    d.check("ρⱼ' 的軸 ⊥ ρⱼ 的軸", [abs(ax_p[p][0] @ ax_p[p + "'"][0]) for p in ("p1", "p2", "p3")], [0.0] * 3, tol=1e-9)

    @d.plot(size=(10.4, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _grid(ax, _fl(T), ["$A_1$", "$A_2$", "$E_2$", "$B_1$", "$B_2$", "$E_1$"],
              ["$1$", "$(h^2h^4)$", "$(\\rho_i)$", "$h^3$", "$(hh^5)$", "$(\\rho_i')$"], fs=10, vmax=2,
              title="(3.6.17)：$C_2$ 表 $\\otimes$ $D_3$ 表")
        ax.axhline(2.5, color="k", lw=1.2)
        ax.axvline(2.5, color="k", lw=1.2)
        ax2 = fig.add_subplot(1, 2, 2)
        hexa = np.array([SN.e2(60 * k) for k in range(7)])
        ax2.fill(hexa[:, 0], hexa[:, 1], color=PALETTE[0], alpha=0.1)
        ax2.plot(hexa[:, 0], hexa[:, 1], color=PALETTE[0])
        for p, (axv, _a) in ax_p.items():
            u = axv[:2] / np.linalg.norm(axv[:2]) * 1.35
            prime = p.endswith("'")
            col = PALETTE[1] if prime else PALETTE[2]
            ax2.plot([-u[0], u[0]], [-u[1], u[1]], color=col, ls="--" if prime else "-", lw=1.4)
            ax2.text(u[0] * 1.12, u[1] * 1.12, f"$\\rho_{p[1]}" + ("'" if prime else "") + "$", color=col, fontsize=10, ha="center")
        _ring_axes(ax2, 1.7)
        ax2.set_title("$\\rho_j$（實線）與 $\\rho_j'=\\rho_j h^3$（虛線）的軸", fontsize=10)


@demo("3.6B", "D6 位能裡的轉子（弱 V = 2、強 V = 36）", pages="pp. 199–201，(3.6.22)–(3.6.26)，Fig. 3.6.5")
def d6_rotor_levels(d, V_weak=2, V_strong=36, count=12):
    n = 6
    weak, strong, Vs, lev, labs, free = _rotor_demo(d, n, V_weak, V_strong, count)
    gap = d.value("2×2（m = ±3）：B1、B2", tuple(float(x) for x in SN.dn_gap_2x2(n, V_weak)))
    lab_free = {m: (SN.dn_label_free(n, m, "c"), SN.dn_label_free(n, m, "s")) for m in range(0, 7)}
    d.value("自由轉子 m → (cos, sin) 的標記", lab_free)
    odd = {l for _, l in SN.dn_free_levels(3, 12)}
    d.say("V(φ) = −V cos 6φ；標記由 m mod 6：0 → A1／A2、±1 → E1、±2 → E2、±3 → B1（cos 3φ，波腹在谷）／B2。")
    d.say(f"弱位能 V = {V_weak}：m = ±3 的 2×2 給 B1 = {gap[0]:g}、B2 = {gap[1]:g}；E1、E2 各自二重。")
    d.say("能階：" + "、".join(f"{l} {e:.4f}" for e, l in weak) + "。")
    d.say(f"強位能 V = {V_strong}：兩簇 (A1 E1 E2 B1)、(B2 E2 E1 A2)，每簇 n = 6 個態（緊束縛：每個谷一個態）。")
    d.say("n 是奇數（例如 D3）時沒有 B 波：山頂正對著谷，m ≡ n/2 不存在。")
    d.check("標記：m = 1 → E1、m = 2 → E2、m = 3 → B1／B2、m = 6 → A1／A2",
            [lab_free[1][0], lab_free[2][0], lab_free[3], lab_free[6]], ["E_1", "E_2", ("B_1", "B_2"), ("A_1", "A_2")])
    d.check_true("n = 3 的自由轉子沒有 B 標記", not any(l.startswith("B") for l in odd))
    if (V_weak, V_strong, count) == (2, 36, 12):
        d.check("本系列的數字（V = 2、V = 36）", [[round(e, 4) for e, _ in weak], [round(e, 4) for e, _ in strong]],
                [[-0.0555, 0.9376, 0.9376, 3.9006, 3.9006, 7.9863, 9.9859, 16.0708, 16.0708, 25.0311, 25.0311, 35.9907],
                 [-13.6256, -13.3648, -13.3648, -12.8112, -12.8112, -12.5161, 21.4128, 23.3741, 23.3741, 28.5724, 28.5724, 33.0501]])

    @d.plot(size=(6.8, 4.8))
    def _(fig):
        _rotor_plot(fig, n, V_strong, Vs, lev, labs, free)


# ================================================================ §3.6C
@demo("3.6C", "D_nh、D_nd：直積的特徵標表", pages="pp. 201–205，(3.6.28)–(3.6.36)，Fig. 3.6.6")
def dnh_dnd_tables(d):
    def rowset(M):
        return sorted(tuple(int(x) for x in M.row(a)) for a in range(M.rows))
    cases = {"D3h": (SN.D3H, SN.D3.char_table_class_algebra()[1]), "D3d": (SN.D3D, SN.D3.char_table_class_algebra()[1]),
             "D2h": (SN.D2H, SN.D2.char_table_class_algebra()[1]), "D4h": (SN.D4H, D4.char_table_class_algebra()[1])}
    tabs = {k: G.char_table_class_algebra()[1] for k, (G, _s) in cases.items()}
    outs = {k: SN.outer_table(SN.C2_CHARS, s) for k, (_G, s) in cases.items()}
    d.value("各群的特徵標表（類代數）", {k: _fl(v) for k, v in tabs.items()})
    d.value("階數", {k: G.order for k, (G, _s) in cases.items()})
    sh = np.diag([1.0, 1.0, -1.0])
    d.value("D2 的標記：書上、更正", (SN.D2_LABELS_BOOK, SN.D2_LABELS))
    d.say("(3.6.28)：D_nh = D_n × {1, σ_h}；n 偶時 σ_h = I·R^{n/2}，所以 D_nh = D_n × C_i（(3.6.29)）；n 奇時 D_nd = D_n × C_i（(3.6.30)）。")
    d.say("直積的特徵標表 ＝ 小表的 Kronecker 積：D3h（A1′ A2′ E′ A1″ A2″ E″，(3.6.36)）與 D3d（A1g … Eu，(3.6.34)）是同一個 C2 ⊗ D3。")
    d.say("(3.6.31)–(3.6.32)：n 偶時 D_nd ～ D_2n 的結構；D2d = {1, R², IR, IR³, IR₁², IR₂², i₃, i₄} ≅ D4。")
    d.say("書上筆誤（p. 204）：D2 表第 2 列也標 B2，應為 B1（同頁 D2h 表就是 B1g、B1u）。")
    d.say("學會 C2、C3、C4、D3、D4 和直積，32 個晶體點群就會大半（Fig. 3.6.6：兩層正多邊形對齊 ＝ D_nh、錯開 ＝ D_nd）。")
    d.check_true("四個群：類代數的表 ＝ C2 ⊗ 小表（列的集合相同）", all(rowset(tabs[k]) == rowset(outs[k]) for k in cases))
    d.check("D3h 的 Kronecker 積 ＝ 書上 (3.6.36) 的列", SN.outer_table(SN.C2_CHARS, SN.D3_CHARS), sp.Matrix(SN.D3H_CHARS_BOOK))
    d.check_true("D2d ≅ D4", SN.D2D.iso_to(D4, SN.D2D_TO_D4))
    d.check_true("D4h 含 σ_h = I·R²（n 偶）", any(np.allclose(_fl(SN.D4H.mats[g]), sh) for g in SN.D4H.names))
    d.check_true("σ_h 與 D3 全部對易、I 與 D3 全部對易", all(SN.D3H.mul("sh", g) == SN.D3H.mul(g, "sh") for g in SN.D3H.names)
                 and all(SN.D3D.mul("I", g) == SN.D3D.mul(g, "I") for g in SN.D3D.names))
    d.check("D2 表的列 ＝ 書上（數字），標記更正後不重複",
            [rowset(SN.D2.char_table_class_algebra()[1]), len(set(SN.D2_LABELS)), len(set(SN.D2_LABELS_BOOK))],
            [rowset(sp.Matrix(SN.D2_CHARS_BOOK)), 4, 3])

    @d.plot(size=(11.0, 4.2))
    def _(fig):
        for k, (title, rot) in enumerate((("$D_{3h}$：上下兩層對齊", 0), ("$D_{3d}$：上下兩層錯開 60°", 60))):
            ax = fig.add_subplot(1, 3, k + 1)
            for lay, (dz, col, ls) in enumerate(((0.35, PALETTE[0], "-"), (-0.35, PALETTE[1], "--"))):
                P = np.array([SN.e2(90 + 120 * j + (rot if lay else 0)) for j in range(4)]) * np.array([1.0, 0.45]) + [0, dz]
                ax.plot(P[:, 0], P[:, 1], color=col, ls=ls, lw=1.8)
                ax.plot(P[:3, 0], P[:3, 1], "o", color=col)
            ax.plot([0, 0], [-1.0, 1.0], color="0.5", lw=0.8)
            ax.set_xlim(-1.3, 1.3)
            ax.set_ylim(-1.1, 1.1)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(title, fontsize=10)
        ax3 = fig.add_subplot(1, 3, 3)
        _grid(ax3, _fl(sp.Matrix(SN.D3H_CHARS_BOOK)), [f"${n}$" for n in SN.D3H_IRREP_NAMES],
              ["$1$", "$2C_3$", "$3C_2$", "$\\sigma_h$", "$2S_3$", "$3\\sigma_v$"], fs=9, vmax=2,
              title="(3.6.36) $D_{3h}$ ＝ $C_2\\otimes D_3$")


# ================================================================ §3.7
@demo("3.7", "NH3：12 個座標 → 6 個零頻 ＋ 2 A1 ＋ 2×2 E", pages="pp. 205–214，(3.7.1)–(3.7.29)，Fig. 3.7.1–3.7.2")
def nh3_symmetry_reduction(d, kj=0.3, D=20, m=1, M=14):
    G = C3V
    pos, coords = SN.nh3_geometry(D)
    d.value("原子位置（H1 H2 H3 N）", pos)
    u, v = pos[0] - pos[3], pos[1] - pos[3]
    hnh = d.value("H–N–H 角（度）", math.degrees(math.acos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
    reps = {g: SN.nh3_rep(g, D) for g in G.names}
    hom = max(np.abs(reps[a] @ reps[b] - reps[G.mul(a, b)]).max() for a in G.names for b in G.names)
    tr = d.value("Tr（類 1、r、σ）", [int(round(np.trace(reps[C[0]]))) for C in G.classes])
    f = d.value("12 個座標的 f^α（A1 A2 E）", [int(x) for x in G.frequencies(tr)])
    fv = d.value("扣掉平移（A1+E）與轉動（A2+E）", [f[0] - 1, f[1] - 1, f[2] - 2])
    w2 = d.value("12×12 數值 ω²（√(j/m) 單位）", SN.nh3_numeric(kj, 1.0, m, M, D))
    sec = d.value("久期方程 S、P 與 ω", SN.nh3_secular(kj, 1.0, m, M, D))
    want = np.sort(np.r_[[0.0] * 6, sec["w1p"] ** 2, sec["w1m"] ** 2, [sec["w3p"] ** 2] * 2, [sec["w3m"] ** 2] * 2])
    cv = SN.nh3_cvectors(m, M, D)
    cons = max(max(np.abs(x).max() for x in SN.nh3_constraints(vv, m, M, D)) for vv in cv.values())
    red, fml, bk = SN.nh3_reduced(kj, 1.0, m, M, D), SN.nh3_reduced_formulas(kj, 1.0, m, M, D), SN.nh3_reduced_formulas(kj, 1.0, m, M, D, book=True)
    a3, a3b = fml["E"][2], bk["E"][2]
    e = np.eye(12)
    p1 = SN.nh3_projector(2, 0, 0, D) @ e[0] * math.sqrt(1.5)
    p5 = SN.nh3_projector(2, 0, 1, D) @ e[3] * math.sqrt(1.5)
    d.say(f"模型（Fig. 3.7.1）：N（質量 M = {M}）在上、三個 H（m = {m}）在下；N–H 彈簧 j、H–H 彈簧 k；D = {D}° 是 N–H 鍵與 H₃ 平面的夾角（H–N–H = {hnh:.1f}°）。")
    d.say(f"12 個座標的表示：跡 {tr} ⇒ {f[0]}A1 + {f[1]}A2 + {f[2]}E；扣掉平移（A1 + E）與轉動（A2 + E）剩 {fv[0]}A1 + {fv[2]}E 個真振動。")
    d.say("對稱軌道 (3.7.1)、(3.7.5)：P³₁₁|H1⟩√(3/2) = (2|H1⟩ − |rH1⟩ − |r²H1⟩)/√6、P³₁₂|H2⟩√(3/2) = (−|rH2⟩ + |r²H2⟩)/√2（書上第二式印成 −|rH1⟩，筆誤）。")
    d.say("(3.7.8)–(3.7.12)：每種對稱各組兩個滿足 T = A = 0（不平移、不轉動）的向量 |c⟩，12×12 化成兩個 2×2。")
    d.say(f"(3.7.25)–(3.7.29)：S₃ = {sec['S3']:.4f}、P₃ = {sec['P3']:.4f}、S₁ = {sec['S1']:.4f}、P₁ = {sec['P1']:.4f} ⇒ ω₁± = {sec['w1p']:.4f}、{sec['w1m']:.4f}；ω₃± = {sec['w3p']:.4f}、{sec['w3m']:.4f}（k/j = {kj}）。")
    d.say("書上 (3.7.15)–(3.7.24) 中間的 2×2 有一串筆誤（例 (3.7.24) 的 ⟨a⟩³₁₁ 應為 3k/2m），最後的 S、P 是對的。")
    d.check("H–N–H = 2 arcsin(√3/2 cos D)", hnh, math.degrees(2 * math.asin(math.sqrt(3) / 2 * math.cos(math.radians(D)))), tol=1e-9)
    d.check("12×12 表示是同態（36 對）", hom, 0.0, tol=1e-12)
    d.check("f = 3A1 + A2 + 4E、真振動 2A1 + 2E", [f, fv], [[3, 1, 4], [2, 0, 2]])
    d.check("12×12 數值 ω² ＝ 兩個 2×2 久期方程的根（含 6 個 0）", w2, want, tol=1e-8)
    d.check("四個 |c⟩ 都滿足 (3.7.12) T = A = 0", cons, 0.0, tol=1e-9)
    d.check("更正的 2×2 公式 ＝ 由 12×12 直接投影", [fml["A1"][2], fml["E"][2]], [red["A1"][2], red["E"][2]], tol=1e-9)
    d.check("⟨a⟩³ 的跡 ＝ S₃、行列式 ＝ P₃；照印的跡不等於 S₃",
            [np.trace(a3), np.linalg.det(a3), abs(np.trace(a3b) - sec["S3"]) > 1e-3], [sec["S3"], sec["P3"], True], tol=1e-9)
    d.check("(3.7.1)、(3.7.5) 的投影（更正後）", [p1, p5], [(2 * e[0] - e[1] - e[2]) / math.sqrt(6), (-e[4] + e[5]) / math.sqrt(2)])
    modes = SN.nh3_modes(kj, D, m, M)
    d.value("四個簡正模 (名, ω, 12 維位移)", modes)

    @d.plot(size=(10.4, 4.8))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1, projection="3d")
        disp = np.zeros((4, 3))
        vec = dict((nm, vv) for nm, _w, vv in modes)["1-"]
        for x, (p, uu) in zip(vec, coords):
            disp[p] += x * uu
        for p in range(3):
            ax.plot(*np.array([pos[p], pos[3]]).T, color="0.5", lw=2)
            ax.plot(*np.array([pos[p], pos[(p + 1) % 3]]).T, color="0.75", lw=1, ls="--")
        ax.scatter(*pos[:3].T, s=90, color=PALETTE[0], depthshade=False)
        ax.scatter(*pos[3], s=200, color=PALETTE[3], depthshade=False)
        for p in range(4):
            ax.quiver(*pos[p], *(0.45 * disp[p]), color=PALETTE[1], lw=2)
        ax.set_box_aspect((1, 1, 0.6))
        ax.set_axis_off()
        ax.view_init(18, -60)
        ax.set_title("傘形模 $\\omega_{1-}$（H 藍、N 紫；紅箭頭＝位移）", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        ws = np.sqrt(np.clip(w2, 0, None))
        for nm, ww, col in (("$\\omega_{1+}$ ($A_1$)", sec["w1p"], PALETTE[0]), ("$\\omega_{1-}$ ($A_1$)", sec["w1m"], PALETTE[0]),
                            ("$\\omega_{3+}$ ($E$, 二重)", sec["w3p"], PALETTE[5]), ("$\\omega_{3-}$ ($E$, 二重)", sec["w3m"], PALETTE[5])):
            ax2.plot([ww, ww], [0, 1], color=col, lw=3)
            ax2.text(ww, 1.04, nm, rotation=60, fontsize=8, ha="left", va="bottom")
        ax2.plot(ws, np.full(12, 0.05), "k|", ms=14, label="12×12 數值（6 個在 0）")
        ax2.set_ylim(0, 1.7)
        ax2.set_yticks([])
        ax2.set_xlabel("$\\omega$（$\\sqrt{j/m}$ 單位）")
        ax2.legend(fontsize=7, loc="upper left")
        ax2.set_title(f"$k/j={kj}$、$D={D}^\\circ$ 的頻率", fontsize=10)


@demo("3.7", "NH3：由紅外頻率反推鍵角與彈簧常數", pages="pp. 214–216，(3.7.30)–(3.7.31)，Fig. 3.7.3–3.7.4")
def nh3_spectrum_fit(d, D=20, m=1, M=14):
    om = {k: v / 1e14 for k, v in SN.nh3_omega_obs().items()}
    d.value("ν（cm⁻¹）", SN.NH3_NU)
    d.value("ω = 2πcν（10¹⁴ rad/s）", om)
    fit = d.value("擬合 R、D、j、k、k/j", SN.nh3_fit(m, M, D))
    fitb = SN.nh3_fit(m, M, D, book_k=True)
    rf = d.value("比值擬合（用兩個低頻定尺度）", SN.nh3_ratio_fit(D))
    xc = d.value("偶然簡併 ω₁₊ = ω₃₊ 的 k/j", SN.nh3_crossing(D))
    q = 3 * m / M
    sd = math.sin(math.radians(fit["D"])) ** 2
    R_back = 2 * (1 + q) * sd / (1 + (1.5 * m / M - 0.5) * (1 - sd))
    S1 = (om["p1"] ** 2 + om["m1"] ** 2) * 1e28
    S3 = (om["p3"] ** 2 + om["m3"] ** 2) * 1e28
    sec = SN.nh3_secular(fit["k"] / SN.M_H_BOOK, fit["j"] / SN.M_H_BOOK, m, M, D)
    wc = np.sqrt(np.sort(SN.nh3_numeric(xc, 1.0, m, M, D))[-3:])
    wr = np.sqrt(np.sort(SN.nh3_numeric(rf["kj"], 1.0, m, M, D))[6:])
    xs = np.linspace(0.0, 0.35, 36)
    scan = d.value("Fig. 3.7.4 掃描（k/j、ω₁₊ ω₁₋ ω₃₊ ω₃₋）", (xs, np.array([SN.nh3_scan(x, D, m, M) for x in xs])))
    d.say("Herzberg 的四條紅外線 ν = 3337、908、3414、1628 cm⁻¹ ⇒ ω = 2πcν = " + "、".join(f"{om[k]:.4f}" for k in ("p1", "m1", "p3", "m3")) + "（10¹⁴ rad/s；書上用 c = 3×10¹⁰）。")
    d.say(f"(3.7.30)：R = (ω₁₊ω₁₋/ω₃₊ω₃₋)² = P₁/P₃ = {fit['R']:.4f}，只與 D、m/M 有關 ⇒ (3.7.31) D = {fit['D']:.2f}°（書上寫 17°，筆誤）。")
    d.say(f"p. 216（更正）：j/m = (2S₃ − S₁)/(1 + 3(m/M)cos 2D)、3k/2m = (S₁H − S₃K)/(同分母)；D = {D}° ⇒ j = {fit['j']:.1f} nt/m、k = {fit['k']:.1f} nt/m（書上漏了分母得 {fitb['k']:.1f}）。")
    d.say("k < 0：H–H 彈簧是負的，表示這個簡單模型不夠好（結論與書上相同）。")
    d.say(f"Fig. 3.7.4：ω₃₋/ω₁₋ ＝ 實測 {rf['ratio']:.4f} 在 k/j = {rf['kj']:.4f}；以兩個低頻定尺度，ω₁₊ 預測 {rf['w1p']:.3f}、ω₃₊ {rf['w3p']:.3f}（偏高）。")
    d.say(f"ω₁₊ = ω₃₊ 的偶然簡併在 k/j = {xc:.4f}（書 0.035）：兩個不同對稱的能階相交，與對稱無關。")
    d.check("書上的 ω（用 c = 3×10¹⁰）", [2 * math.pi * 3e10 * SN.NH3_NU[k] / 1e14 for k in ("p1", "m1", "p3", "m3")],
            [SN.NH3_OMEGA_BOOK[k] for k in ("p1", "m1", "p3", "m3")], tol=2e-3)
    d.check("把擬合的 D 代回 (3.7.30) 得回 R", R_back, fit["R"], tol=1e-9)
    d.check("擬合的 j、k 代回久期方程：S₁、S₃ ＝ 實測 ω² 之和", [sec["S1"], sec["S3"]], [S1, S3], tol=1e-9)
    d.check("本系列的數字 R、D、j、k；照印 k", [round(fit["R"], 4), round(fit["D"], 2), round(fit["j"], 1), round(fit["k"], 1), round(fitb["k"], 1)],
            [0.2972, 16.22, 847.5, -53.4, -62.1])
    d.check("12×12 數值：k/j 擬合點的 ω₃₋/ω₁₋ ＝ 實測比", wr[2] / wr[0], rf["ratio"], tol=1e-7)
    d.check("12×12 數值：交叉點最高三個 ω 相等（A1 + E 三重）", [wc[0], wc[1]], [wc[2], wc[2]], tol=1e-6)

    @d.plot(size=(10.4, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k, (nm, c) in enumerate((("$\\omega_{1+}$", PALETTE[0]), ("$\\omega_{1-}$", PALETTE[2]),
                                      ("$\\omega_{3+}$", PALETTE[5]), ("$\\omega_{3-}$", PALETTE[3]))):
            ax.plot(scan[0], scan[1][:, k], color=c, label=nm)
        ax.axvline(rf["kj"], color="0.5", ls=":")
        ax.axvline(xc, color="0.5", ls="--")
        ax.text(rf["kj"], 0.05, " 比值擬合", fontsize=8)
        ax.text(xc, 0.05, " 交叉", fontsize=8)
        ax.set_xlabel("$k/j$")
        ax.set_ylabel("$\\omega$（$\\sqrt{j/m}$ 單位）")
        ax.legend(fontsize=8)
        ax.set_title(f"Fig. 3.7.4：$D={D}^\\circ$", fontsize=10)
        ax2 = fig.add_subplot(1, 2, 2)
        for k, (key, nm) in enumerate((("p1", "$\\nu_{1+}$"), ("m1", "$\\nu_{1-}$"), ("p3", "$\\nu_{3+}$"), ("m3", "$\\nu_{3-}$"))):
            nu = SN.NH3_NU[key]
            ax2.plot([nu, nu], [0, 1], color=PALETTE[(0, 2, 5, 3)[k]], lw=2.5)
            ax2.text(nu, 1.03 + 0.07 * k, f"{nm} {nu}", ha="center", fontsize=8)
        ax2.set_xlim(600, 3800)
        ax2.set_ylim(0, 1.3)
        ax2.set_yticks([])
        ax2.set_xlabel("波數（cm$^{-1}$）")
        ax2.set_title("NH3 的四條基頻（Fig. 3.7.3 示意）", fontsize=10)


# ================================================================ App.D
@demo("App.D", "P_i g P_j 對所有 g 都正比於 P_ij", pages="pp. 217–218，(D.1)–(D.7)")
def pgp_proportionality(d):
    out, rank_ok, prop_ok, norm_ok, orth_ok = {}, True, True, True, True
    for G, Ps, ref in ((C3V, list(SN.c3v_split_cv()), "s2"),
                       (D4, D4.split(D4.central_idempotents[SN.book_order(D4, SN.D4_CHARS_BOOK)[2][4]], D4.cyclic_projectors("R1^2")), "i3")):
        Pij, ref = G.elementary(Ps, ref)
        coef = {}
        for (i, j) in ((0, 0), (0, 1), (1, 0), (1, 1)):
            h = next(iter(Pij[i, j]))
            cs, vecs = [], []
            for g in G.names:
                X = G.ga_mul(G.ga_mul(Ps[i], G.el(g)), Ps[j])
                c_ = sp.nsimplify(sp.simplify(X.get(h, 0) / Pij[i, j][h]))
                prop_ok &= G.ga_eq(X, G.ga_scale(Pij[i, j], c_))
                if i == 0 and j == 1:
                    norm_ok &= G.ga_eq(G.ga_mul(X, G.ga_dag(X)), G.ga_scale(Ps[0], c_ * sp.conjugate(c_)))
                cs.append(float(sp.re(c_)))
                vecs.append(_vec(G, X))
            rank_ok &= np.linalg.matrix_rank(np.array(vecs), tol=1e-9) == 1
            coef[i, j] = cs
        PA1 = G.central_idempotents[0]
        orth_ok &= all(not G.ga_mul(G.ga_mul(Ps[0], G.el(g)), PA1) for g in G.names)
        out[G.label] = (ref, coef)
    d.value("比例常數 D_ij(g)（C3v、D4）", out)
    d.say("附錄 D：P^α_i g P^α_j（i、j 是同一個不可約冪等元裡的兩個）對所有 g 都只差一個比例常數——那個常數就是 D^α_ij(g)。")
    d.say("理由：P_i g P_j 落在一維的「i 列 j 行」空間；有一個 g 使它不為零，就可以拿它定義 P_ij（(3.3.11)）。")
    d.say("(D.7) 的 N†N：(P_i g P_j)(P_i g P_j)† = |D_ij(g)|² P_i（書上 (D.7) 的 N† 裡 g 少了 †、P 少了上標 α，筆誤）。")
    d.say("不同的不可約表示之間：P^α_i g ℙ^β = 0（ℙ^β 在中心，可以移到左邊與 P^α_i 相乘）。")
    d.say("C3v（{1, σ₃} 分裂）與 D4（{1, R₁²} 分裂）逐一核對；兩者的 D_ij(g) 就是 §3.3、§3.6A 的不可約表示。")
    d.check_true("每個 g：P_i g P_j ＝ 常數 × P_ij（精確，兩個群、四個 (i, j)）", prop_ok)
    d.check_true("第二種算法：把 6／8 個 P_i g P_j 排成矩陣，秩都是 1（數值）", rank_ok)
    d.check_true("(P₁gP₂)(P₁gP₂)† = |D₁₂(g)|² P₁", norm_ok)
    d.check_true("不同不可約表示：P^E_1 g ℙ^{A1} = 0", orth_ok)
    d.check("C3v 的 D₁₂(g) ＝ 幾何矩陣的 (1, 2) 元", out["C3v"][1][0, 1], [float(_fl(C3V.mats[g])[0, 1]) for g in C3V.names], tol=1e-12)
    d.check_true("有 g 使 P₁gP₂ ≠ 0", any(abs(x) > 0 for x in out["C3v"][1][0, 1]) and any(abs(x) > 0 for x in out["D4"][1][0, 1]))

    @d.plot(size=(10.0, 4.2))
    def _(fig):
        for k, G in enumerate((C3V, D4)):
            ax = fig.add_subplot(1, 2, k + 1)
            coef = out[G.label][1]
            x = np.arange(G.order)
            for t, (ij, nm) in enumerate((((0, 0), "$D_{11}$"), ((0, 1), "$D_{12}$"), ((1, 0), "$D_{21}$"), ((1, 1), "$D_{22}$"))):
                ax.bar(x + (t - 1.5) * 0.2, coef[ij], 0.2, color=PALETTE[t], label=nm)
            ax.set_xticks(x)
            ax.set_xticklabels([_lab(G, g) for g in G.names], fontsize=8)
            ax.axhline(0, color="0.4", lw=0.8)
            ax.set_ylabel("$P_i\\,g\\,P_j=D_{ij}(g)\\,P_{ij}$ 的比例常數")
            ax.legend(fontsize=7, ncol=2)
            ax.set_title(f"{G.label}（$E$）", fontsize=10)
