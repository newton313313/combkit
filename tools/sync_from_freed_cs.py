"""
sync_from_freed_cs.py —— 把 freed_cs 專案（Freed 1992 古典 Chern–Simons 理論的動畫）的共用模組複製進 combkit

    python tools/sync_from_freed_cs.py        （在 combkit 資料夾執行）

freed_cs 的 codes/utils/ 是正本；這裡的複本給其他計畫用：
    codes/utils/cs_core.py（SU(2) Chern–Simons：su(2) 與 level 內積、矩陣值微分形式的有限差分、CS 密度、刺蝟映射度、
        路徑作用量、T³ 例子、柱面作用量、和樂與 (4.21)、截斷函數、模空間維數、枕頭、矩映射恆等式、褲子、Fricke）→ combkit/cs_core.py
    codes/utils/cdraw.py（畫圖：PhaseDial ℝ/ℤ 刻度盤、SurfaceSketch 曲面簡圖）→ combkit/draw/cdraw.py
（freed_cs 的 utils/mdraw.py 是 combkit/draw/mdraw.py 的複本，不再同步。）
兩個檔都沒有頂層的 `from utils …`，所以內容原樣複製，只在檔頭加一行來源註記。
最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "freed_cs" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_freed_cs.py 從 freed_cs 專案的 codes/{rel} 複製；請改 freed_cs 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)
FILES = [("cs_core.py", ROOT / "combkit" / "cs_core.py"),
         ("cdraw.py", ROOT / "combkit" / "draw" / "cdraw.py")]


def main():
    for name, dst in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{name} 有頂層的 from utils／import utils，不能直接複製"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
