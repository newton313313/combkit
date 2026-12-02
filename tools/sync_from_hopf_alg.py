"""
sync_from_hopf_alg.py —— 把 hopf_alg 專案（Hopf 代數）的共用模組複製進 combkit

    python tools/sync_from_hopf_alg.py                       （在 combkit 資料夾執行）
    python tools/sync_from_hopf_alg.py <hopf_alg 的 codes/utils>   （hopf_alg 不在預設位置時）

hopf_alg 的 codes/utils/ 是正本（場景 import 的是 utils.X）；這裡的複本給其他計畫用（import combkit.X）。
hopf.py 是純 Python（numpy、sympy），原樣複製；hopf_draw.py 的開頭 import 改成 combkit 的寫法（不讀 project_paths）。
最後重新產生 API.md。
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "hopf_alg" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_hopf_alg.py 從 hopf_alg 專案的 codes/utils/{name} 複製；請改 hopf_alg 那份再同步。\n"
DRAW_IMPORTS = (
    "sys.path.insert(0, str(Path(__file__).resolve().parents[1]))          # codes/\n"
    "import project_paths  # noqa: E402,F401\n",
    "",
    "from utils import hopf as HP  # noqa: E402\n",
    "from combkit import hopf as HP  # noqa: E402\n",
)


def main():
    text = (SRC / "hopf.py").read_text(encoding="utf-8")
    assert "from utils" not in text and "import utils" not in text
    (ROOT / "combkit" / "hopf.py").write_text(NOTE.format(name="hopf.py") + text, encoding="utf-8", newline="\n")
    text = (SRC / "hopf_draw.py").read_text(encoding="utf-8")
    for old, new in zip(DRAW_IMPORTS[::2], DRAW_IMPORTS[1::2]):
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    assert "from utils" not in text and "project_paths" not in text.split('"""', 2)[2]
    (ROOT / "combkit" / "draw" / "hopf_draw.py").write_text(NOTE.format(name="hopf_draw.py") + text,
                                                            encoding="utf-8", newline="\n")
    print("hopf.py → combkit/hopf.py；hopf_draw.py → combkit/draw/hopf_draw.py")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
