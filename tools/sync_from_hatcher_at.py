"""
sync_from_hatcher_at.py —— 把 hatcher_at 專案（Hatcher《Algebraic Topology》導讀與動畫）的共用模組複製進 combkit

    python tools/sync_from_hatcher_at.py        （在 combkit 資料夾執行）

hatcher_at 的 codes/utils/ 是正本（場景 import 的是 utils.at_xxx）；這裡的複本給其他計畫用：
    codes/utils/at_*.py（數學模組：at_cells …，只依賴 numpy；之後各章的 at_pi1、at_homology … 也一樣）→ combkit/at_*.py
    codes/utils/at_draw.py（畫圖模組）→ combkit/draw/at_draw.py
at_draw 依賴 manimlib、combkit.draw.styles、combkit.draw.sym_draw（絕對 import），取數學模組用
`from . import at_cells`（hatcher_at 的 utils 套件）、失敗時退回 `from .. import at_cells`（combkit 套件），所以內容原樣複製，
只在檔頭加一行來源註記。檔案裡不能有頂層的 `from utils …`／`import utils …`（會依賴 hatcher_at 的 utils）。
hatcher_at 有 codes/demos/（全書演示庫）時，整包複製成 combkit/hatcher_demos/（core.load 在這裡會取 combkit.at_xxx）。
新加的 at_*.py 自動跟著同步，不用改這支程式。最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "hatcher_at" / "codes" / "utils"
DEMOS_SRC = SRC.parent / "demos"
DEMOS_DST = ROOT / "combkit" / "hatcher_demos"
NOTE = "# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/{rel} 複製；請改 hatcher_at 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)


def targets():
    """(hatcher_at 的檔案, combkit 裡的位置)：at_draw.py 進 combkit/draw/，其餘 at_*.py 進 combkit/。"""
    out = []
    for f in sorted(SRC.glob("at_*.py")):
        dst = ROOT / "combkit" / ("draw" if f.name == "at_draw.py" else "") / f.name
        out.append((f, dst))
    return out


def copy(src: Path, dst: Path, rel: str):
    text = src.read_text(encoding="utf-8")
    assert not TOP_LEVEL_UTILS.search(text), f"{rel} 有頂層的 from utils／import utils，依賴 hatcher_at 的 utils，不能直接複製"
    dst.write_text(NOTE.format(rel=rel) + text, encoding="utf-8", newline="\n")


def main():
    for src, dst in targets():
        copy(src, dst, f"utils/{src.name}")
        print(f"{src.name} → {dst.relative_to(ROOT)}")
    if DEMOS_SRC.exists():
        DEMOS_DST.mkdir(exist_ok=True)
        pys = sorted(DEMOS_SRC.glob("*.py"))
        for f in pys:
            copy(f, DEMOS_DST / f.name, f"demos/{f.name}")
        for f in sorted(DEMOS_SRC.glob("*.md")):
            (DEMOS_DST / f.name).write_text(f.read_text(encoding="utf-8"), encoding="utf-8", newline="\n")
        print(f"demos/ → {DEMOS_DST.relative_to(ROOT)}（{len(pys)} 個 .py）")
    else:
        print("hatcher_at 還沒有 codes/demos/（演示庫），略過 hatcher_demos")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
