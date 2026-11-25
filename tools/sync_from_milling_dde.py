"""
sync_from_milling_dde.py —— 把 milling_dde 專案（時滯微分方程與銑削顫振的動畫）的共用模組複製進 combkit

    python tools/sync_from_milling_dde.py        （在 combkit 資料夾執行）

milling_dde 的 codes/utils/ 是正本；這裡的複本給其他計畫用：
    codes/utils/dde_core.py（DDE：RK4＋Hermite、變動時滯、步進法、Lambert W、Freedman–Kuang、中立型、Hutchinson、SIRS／SI）→ combkit/dde_core.py
    codes/utils/milling_core.py（銑削：半離散化、時滯 Mathieu、比切削力、車削解析瓣、時域模擬、Hill 化簡）→ combkit/milling_core.py
    codes/utils/mdraw.py（畫圖：Plot、ComplexPlane、Cutter、workpiece）→ combkit/draw/mdraw.py
三個檔都沒有頂層的 `from utils …`（mdraw 只在自我測試 check() 裡用），所以內容原樣複製，只在檔頭加一行來源註記。
最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "milling_dde" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_milling_dde.py 從 milling_dde 專案的 codes/{rel} 複製；請改 milling_dde 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)
FILES = [("dde_core.py", ROOT / "combkit" / "dde_core.py"),
         ("milling_core.py", ROOT / "combkit" / "milling_core.py"),
         ("mdraw.py", ROOT / "combkit" / "draw" / "mdraw.py")]


def main():
    for name, dst in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{name} 有頂層的 from utils／import utils，不能直接複製"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
