"""
範例 206：軟光子恆等式的數格子證明（combkit.soft_photon，1.229.0；整理自 math_proj/soft_photon/verify.py）。
S_8 裡循環型 (1, 3, 4) 的 3360 個置換，按「循環最大元素遞減」的長度順序分成 6 組：
實際個數 = N!/∏(尾端和)，而前綴和公式給的是倒過來的順序（手寫筆記的錯誤）。

在 examples/ 資料夾裡執行：
    python ex206_soft_photon.py   → renders/ex206_soft_photon.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.soft_photon import cycle_orders, prefix_formula, tail_formula  # noqa: E402

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False

a = (1, 3, 4)
cnt = cycle_orders(a)
keys = sorted(cnt)
x = np.arange(len(keys))
fig, ax = plt.subplots(figsize=(10, 5))
ax.bar(x - 0.27, [cnt[k] for k in keys], 0.27, label="暴力列舉 S₈", color="0.35")
ax.bar(x, [float(tail_formula(k)) for k in keys], 0.27, label="N!/∏ 尾端和 R_k（正確）", color="tab:blue")
ax.bar(x + 0.27, [float(prefix_formula(k)) for k in keys], 0.27, label="N!/∏ 前綴和 M_k（筆記原式）", color="tab:red")
ax.set_xticks(x, [str(k) for k in keys])
ax.set_xlabel("循環長度的順序 (l₁, l₂, l₃)（按最大元素遞減）"); ax.set_ylabel("置換個數")
ax.set_title(f"循環型 {a} 的置換共 {sum(cnt.values())} = 8!/(1·3·4) 個：加總就是 Σ_σ ∏ 1/(部分和) = 1/∏a")
ax.legend(); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
out = Path(__file__).resolve().parent / "renders" / "ex206_soft_photon.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=120)
print(out)
