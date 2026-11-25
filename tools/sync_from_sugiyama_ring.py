"""
sync_from_sugiyama_ring.py —— 把 sugiyama_ring 專案（Sugiyama 2008 環形道路塞車的動畫）的共用模組複製進 combkit

    python tools/sync_from_sugiyama_ring.py        （在 combkit 資料夾執行）

sugiyama_ring 的 codes/utils/ 是正本（場景 import 的是 utils.ring_ovm、utils.ring_draw）；這裡的複本給其他計畫用：
    codes/utils/ring_ovm.py（數學：OVM、延遲方程的 RK4、線性根的延續、行進波診斷；只依賴 numpy）→ combkit/ring_ovm.py
    codes/utils/ring_draw.py（畫圖：環形道路、車、播放時鐘、時空圖）→ combkit/draw/ring_draw.py
ring_draw 取數學模組用 `from . import ring_ovm`（sugiyama_ring 的 utils 套件）、失敗時退回 `from .. import ring_ovm`（combkit 套件），
所以內容原樣複製，只在檔頭加一行來源註記。style="doro" 需要 sugiyama_ring 的 codes/assets/doro_sprite.png（授權未確認，不複製進 combkit）。
最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "sugiyama_ring" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_sugiyama_ring.py 從 sugiyama_ring 專案的 codes/{rel} 複製；請改 sugiyama_ring 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)
FILES = [("ring_ovm.py", ROOT / "combkit" / "ring_ovm.py"), ("ring_draw.py", ROOT / "combkit" / "draw" / "ring_draw.py")]


def main():
    for name, dst in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{name} 有頂層的 from utils／import utils，不能直接複製"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
