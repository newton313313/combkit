"""
範例 82：拓撲字體的收縮動畫——粗字母沿纖維收縮回細骨架，停一下再長回來，存成無限循環的 GIF。
只用 numpy 和 PIL（combkit.draw.topo_gif），不需要 ManimGL。輸出 ex82_TopoRetract.gif（600×240、12 fps）。
完整版（讀存檔的字母、1200×480、25 fps）在 manim\\projects\\art\\topofont\\codes\\word_gif.py。

在 examples/ 資料夾裡執行：
    python ex82_topo_gif.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from combkit.draw.topo_gif import RetractFrames, loop_times, save_gif  # noqa: E402

if __name__ == "__main__":
    rf = RetractFrames("Topo", size=(600, 240), pad=35, ss=2)
    ts = loop_times(fps=12)
    cache = {t: rf.frame(t) for t in set(ts)}
    save_gif([cache[t] for t in ts], "ex82_TopoRetract.gif", fps=12)
    print("wrote ex82_TopoRetract.gif,", len(ts), "frames")
