"""
sync_from_kac_telegraph.py —— 把 etudiant\topics\kac_telegraph（Kac 1974 電報方程的動畫，研究生的計畫）的共用模組複製進 combkit

    python tools/sync_from_kac_telegraph.py        （在 combkit 資料夾執行）

正本在 manim\\projects\\etudiant\\topics\\kac_telegraph\\codes\\：
    utils/kac.py（數學：離散遞迴、電報乘數、點源解、Kac 公式蒙地卡羅、動差、Laplace、二維）→ combkit/kac.py
    utils/kac_draw.py（調色盤「電報黃銅」與時空圖、粒子等元件）→ combkit/draw/kac_draw.py
    sage_check/kac_sage.json（SageMath 對照結果）→ combkit/data/kac_sage.json（kac.check() 兩處都會找）
內容原樣複製，只在 .py 檔頭加一行來源註記。最後重新產生 API.md；版本號與 make_zip 由主控者另外處理。
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "etudiant" / "topics" / "kac_telegraph" / "codes"
NOTE = "# 由 combkit/tools/sync_from_kac_telegraph.py 從 etudiant/topics/kac_telegraph 的 codes/{rel} 複製；請改那份再同步。\n"
FILES = [("utils/kac.py", ROOT / "combkit" / "kac.py"), ("utils/kac_draw.py", ROOT / "combkit" / "draw" / "kac_draw.py"),
         ("sage_check/kac_sage.json", ROOT / "combkit" / "data" / "kac_sage.json")]


def main():
    for rel, dst in FILES:
        text = (SRC / rel).read_text(encoding="utf-8")
        assert "from utils" not in text and "import utils" not in text, rel
        dst.write_text((NOTE.format(rel=rel) if rel.endswith(".py") else "") + text, encoding="utf-8", newline="\n")
        print(f"{rel} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
