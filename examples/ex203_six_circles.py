"""
範例 203：六圓定理（combkit.six_circles，1.225.0；整理自 math_proj/six_circles/make_fig.py）。
三格圖：六個圓的鏈（第 7 個 = 第 1 個）、Malfatti 圓（週期 3）、假鏈（「單調＋有界」不封閉）。

在 examples/ 資料夾裡執行：
    python ex203_six_circles.py   → renders/ex203_six_circles.png
"""
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.six_circles import (EXAMPLE, ORDER, alpha_range, chain_alpha, chain_geo, corner_circle,  # noqa: E402
                                 d_of_alpha, fake_chain, malfatti, triangle)

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
COL = ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#17becf"]

T = triangle(EXAMPLE)
lo, hi = alpha_range(T)
fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.6))


def tri(a):
    P = np.vstack([T["P"], T["P"][:1]])
    a.plot(P[:, 0], P[:, 1], "k", lw=1.3)
    for k, nm in enumerate("ABC"):
        off = np.array([[-0.25, -0.3], [0.12, -0.3], [0.0, 0.15]])[k]
        a.text(*(T["P"][k] + off), nm, fontsize=14)
    a.set_aspect("equal")
    a.axis("off")


def circ(a, O, r, c, lw=1.8, ls="-", label=None):
    t = np.linspace(0, 2 * np.pi, 300)
    a.plot(O[0] + r * np.cos(t), O[1] + r * np.sin(t), color=c, lw=lw, ls=ls, label=label)


# (a) 六個圓
a1 = lo + 0.3 * (hi - lo)
d = chain_geo(T, d_of_alpha(T, a1))
tri(ax[0])
for i in range(6):
    O, r = corner_circle(T, ORDER[i], d[i])
    circ(ax[0], O, r, COL[i], label=f"第 {i + 1} 個（{'ABC'[ORDER[i]]} 角）")
    ax[0].text(*O, str(i + 1), ha="center", va="center", fontsize=11, color=COL[i])
O7, r7 = corner_circle(T, 0, d[6])
circ(ax[0], O7, r7, "k", lw=1.0, ls=(0, (2, 3)), label="第 7 個 = 第 1 個")
ax[0].legend(loc="upper right", fontsize=9, frameon=False)
ax[0].set_title("(a) A→B→C→A→B→C：第 6 個切回第 1 個", fontsize=13, pad=22)

# (b) Malfatti 圓（3 步的不動點）
tri(ax[1])
dm = malfatti(T)
for k in range(3):
    O, r = corner_circle(T, k, dm[k])
    circ(ax[1], O, r, COL[k])
for f, c in [(0.08, "#bbbbbb"), (0.92, "#bbbbbb")]:
    dd = chain_geo(T, d_of_alpha(T, lo + f * (hi - lo)))
    for i in range(6):
        O, r = corner_circle(T, ORDER[i], dd[i])
        circ(ax[1], O, r, c, lw=0.8)
ax[1].set_title("(b) α_A = (β_b + β_c − β_a)/2：3 步就回來（Malfatti 圓）\n灰：α 區間兩端的六圓鏈", fontsize=12, pad=22)

# (c) 映射
al = np.linspace(lo, hi, 200)
d1 = d_of_alpha(T, al)
d4 = d_of_alpha(T, np.array([chain_alpha(T, x, 4)[3] for x in al]))
d7 = np.array([chain_geo(T, x, 7)[6] for x in d1])
f7 = np.array([fake_chain(T, x)[6] for x in d1])
b = ax[2]
b.plot(d1, d7, color="#2ca02c", lw=3.0, label="真的：d₁ ↦ d₇（恆等）")
b.plot(d1, d4, color="#1f77b4", lw=1.8, label="真的：d₁ ↦ d₄（遞減，不是恆等）")
b.plot(d1, f7, color="#d62728", lw=1.8, label="假鏈 L = d₁ + 1.5d₂ + 2√(r₁r₂)：d₁ ↦ d₇")
x = d1[0]
for _ in range(6):                                    # 蛛網：遞增＋有界 → 收斂到不動點
    y = fake_chain(T, x)[6]
    b.plot([x, x, y], [x, y, y], color="#d62728", lw=0.8, alpha=0.7)
    x = y
b.plot([d1[0], d1[-1]], [d1[0], d1[-1]], "k:", lw=0.8)
b.set_xlabel("d₁（A 到切點的距離）")
b.set_ylabel("d₄、d₇")
b.legend(fontsize=9, loc="upper left", frameon=False)
b.set_title("(c) 單調＋有界不夠：紅線也遞增、有界，迭代只是收斂", fontsize=12)

fig.tight_layout()
out = Path(__file__).resolve().parent / "renders" / "ex203_six_circles.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=130)
print(out)
