"""
sync_from_sjt_perm.py —— 把 sjt_perm 專案（SJT 演算法＋第二輯：排列多面體、Heap、Fisher–Yates、Hamilton）的共用模組複製進 combkit

    python tools/sync_from_sjt_perm.py                      （在 combkit 資料夾執行）
    python tools/sync_from_sjt_perm.py <sjt_perm 的 codes/utils>   （sjt_perm 不在預設位置時）

sjt_perm 的 codes/utils/ 是正本（場景 import 的是 utils.X）；這裡的複本給其他計畫用（import combkit.X）。
開頭的 import 改成 combkit 的寫法（不讀 project_paths、utils.X → combkit.X、畫圖模組 → combkit.draw.X）；
第二輯的模組讀的 SageMath 對照檔（codes/sage_check/*_sage.json）一起複製到 combkit/data/，路徑也跟著改。最後重新產生 API.md。
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "sjt_perm" / "codes" / "utils"
SAGE = SRC.parent / "sage_check"
NOTE = "# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/{name} 複製；請改 sjt_perm 那份再同步。\n"
PURE = ["sjt", "perm_hedron", "heap_perm", "fy_shuffle", "hamilton"]
DRAW = ["sjt_draw", "perm2_draw"]
SAGE_JSONS = ["perm_hedron_sage.json", "heap_perm_sage.json", "fy_shuffle_sage.json", "hamilton_sage.json"]


def rewrite(text: str) -> str:
    text = re.sub(r"sys\.path\.insert\(0, str\(Path\(__file__\)\.resolve\(\)\.parents\[1\]\)\)[^\n]*\n", "", text)
    text = re.sub(r"import project_paths[^\n]*\n", "", text)
    for m in DRAW:
        text = text.replace(f"from utils import {m} as", f"from combkit.draw import {m} as")
        text = text.replace(f"from utils.{m} import", f"from combkit.draw.{m} import")
    for m in PURE:
        text = text.replace(f"from utils import {m} as", f"from combkit import {m} as")
        text = text.replace(f"from utils.{m} import", f"from combkit.{m} import")
    text = text.replace('Path(__file__).resolve().parents[1] / "sage_check" /', 'Path(__file__).resolve().parent / "data" /')
    assert "from utils" not in text and "import project_paths" not in text and '"sage_check"' not in text
    return text


def main():
    for m in PURE + DRAW:
        dst = ROOT / "combkit" / (f"draw/{m}.py" if m in DRAW else f"{m}.py")
        text = rewrite((SRC / f"{m}.py").read_text(encoding="utf-8"))
        dst.write_text(NOTE.format(name=f"{m}.py") + text, encoding="utf-8", newline="\n")
        print(f"{m}.py → {dst.relative_to(ROOT)}")
    for j in SAGE_JSONS:
        shutil.copy2(SAGE / j, ROOT / "combkit" / "data" / j)
        print(f"sage_check/{j} → combkit/data/{j}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
