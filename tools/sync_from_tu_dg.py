"""
sync_from_tu_dg.py —— 把 tu_dg 專案（Tu《Differential Geometry》動畫）的共用模組複製進 combkit

    python tools/sync_from_tu_dg.py        （在 combkit 資料夾執行）

tu_dg 的 codes/utils/ 是正本；這裡的複本給其他計畫用：
    codes/utils/dg_core.py（第 1–2 章：參數曲線的 κ、τ 與 Frenet 標架；參數曲面的第一、第二基本形式、形狀算子、主曲率、K、H；
        環面、球、圓柱、馬鞍、猴鞍、雙曲面、橢球、偽球、懸鏈面↔螺旋面形變 X_alpha；Christoffel、聯絡、內蘊 K、截面曲率；
        1-形式的 d、楔積、由餘標架解 ω、K_coframe、曲率形式）→ combkit/dg_core.py
    codes/utils/tdraw.py（tu_manifolds 版的超集，多了 wire_surface、k_mesh、k_color、Frame3D.set_frame）→ combkit/draw/tdraw.py
從 tu_dg 起，draw/tdraw.py 由本工具同步，sync_from_tu_manifolds.py 不再同步它。
tdraw.py 開頭用 project_paths 把 combkit 加進 sys.path；複製時把那兩行拿掉（combkit 裡不需要）。
最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(r"C:\mypython\manim\projects\tu_dg\codes\utils")
NOTE = "# 由 combkit/tools/sync_from_tu_dg.py 從 tu_dg 專案的 codes/{rel} 複製；請改 tu_dg 那份再同步。\n"
PATH_LINES = ("sys.path.insert(0, str(Path(__file__).resolve().parents[1]))\n",
              "import project_paths  # noqa: E402,F401\n")
FILES = [("dg_core.py", ROOT / "combkit" / "dg_core.py"),
         ("tdraw.py", ROOT / "combkit" / "draw" / "tdraw.py")]


def main():
    for name, dst in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        for line in PATH_LINES:
            text = text.replace(line, "")
        assert "project_paths" not in text.split('"""', 2)[2], f"{name} 還有 project_paths"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
