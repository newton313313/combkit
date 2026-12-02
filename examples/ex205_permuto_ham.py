"""
範例 205：排列多面體 P_4 的 44 個 Hamilton 圈、4 個對稱類（combkit.permuto_ham，1.229.0；整理自 math_proj/math_qa/p4_hamilton.py）。

在 examples/ 資料夾裡執行：
    python ex205_permuto_ham.py   → renders/ex205_permuto_ham.png（每類一個代表，標出 SJT）
                                    renders/ex205_permuto_ham_all.png（全部 44 個，按類別排）
"""
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.permuto_ham import canon_word, classify, doubly_adjacent, draw, tutte_layout, word  # noqa: E402

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False

r = classify(4)
perms, G, cyc, orbits, cls = r["perms"], r["G"], r["cycles"], r["orbits"], r["cls"]
pos = tutte_layout(perms, G)
outdir = Path(__file__).resolve().parent / "renders"
outdir.mkdir(exist_ok=True)

fig, axs = plt.subplots(1, len(orbits), figsize=(4.4 * len(orbits), 4.9))
for ci, orb in enumerate(orbits):
    w = word(G, cyc[orb[0]]); c = Counter(w)
    tag = "（SJT）" if ci == r["sjt_class"] else ""
    da = "，doubly adjacent" if doubly_adjacent(w) else ""
    draw(axs[ci], perms, G, pos, cyc[orb[0]], labels=True,
         title=f"第 {ci + 1} 類{tag}：{len(orb)} 個圈\ns₁,s₂,s₃ 用 {c[1]},{c[2]},{c[3]} 次{da}\n"
               + "".join(map(str, canon_word(w))))
fig.suptitle(f"P₄ 的 Hamilton 圈：共 {len(cyc)} 個，在 |Aut| = {len(r['autos'])} 下分 {len(orbits)} 類")
fig.tight_layout()
fig.savefig(outdir / "ex205_permuto_ham.png", dpi=120)

order = sorted(range(len(cyc)), key=lambda k: cls[k])
cols = 11; rows = -(-len(cyc) // cols)
fig, axs = plt.subplots(rows, cols, figsize=(1.6 * cols, 1.7 * rows), squeeze=False)
col = ["crimson", "tab:blue", "tab:green", "tab:orange"]
for j, k in enumerate(order):
    draw(axs[j // cols][j % cols], perms, G, pos, cyc[k], f"#{k + 1} 類{cls[k] + 1}", color=col[cls[k] % 4])
for j in range(len(cyc), rows * cols):
    axs[j // cols][j % cols].axis("off")
fig.tight_layout()
fig.savefig(outdir / "ex205_permuto_ham_all.png", dpi=90)
print(outdir / "ex205_permuto_ham.png")
