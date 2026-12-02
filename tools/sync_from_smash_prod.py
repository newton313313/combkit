"""
sync_from_smash_prod.py —— 把 smash_prod 專案（粉碎積 X∧Y）的共用模組複製進 combkit

    python tools/sync_from_smash_prod.py                      （在 combkit 資料夾執行）
    python tools/sync_from_smash_prod.py <smash_prod 的 codes/utils>   （smash_prod 不在預設位置時）

smash_prod 的 codes/utils/ 是正本（場景 import 的是 utils.X）；這裡的複本給其他計畫用（import combkit.X）。
兩個檔的開頭 import 改成 combkit 的寫法（不讀 project_paths；smash_draw 改 import combkit.smash）。最後重新產生 API.md。
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "smash_prod" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_smash_prod.py 從 smash_prod 專案的 codes/utils/{name} 複製；請改 smash_prod 那份再同步。\n"
HEAD = ("sys.path.insert(0, str(Path(__file__).resolve().parents[1]))          # codes/\n"
        "import project_paths  # noqa: E402,F401\n")
FILES = [                                   # (檔名, combkit 裡的位置, 其他要換的字串)
    ("smash.py", ROOT / "combkit" / "smash.py", []),
    ("smash_draw.py", ROOT / "combkit" / "draw" / "smash_draw.py",
     [("from utils import smash as SM  # noqa: E402\n", "from combkit import smash as SM  # noqa: E402\n")]),
]


def main():
    for name, dst, extra in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        for old, new in [(HEAD, "")] + extra:
            assert text.count(old) == 1, (name, old)
            text = text.replace(old, new)
        assert "from utils" not in text and "import project_paths" not in text
        dst.write_text(NOTE.format(name=name) + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
