"""
sync_from_tong_kinetic.py —— 把 tong_kinetic 專案（Tong《Kinetic Theory》導讀動畫）的共用模組複製進 combkit

    python tools/sync_from_tong_kinetic.py        （在 combkit 資料夾執行）

tong_kinetic 的 codes/utils/ 是正本（場景 import 的是 utils.kin_xxx）；這裡的複本給其他計畫用：
    codes/utils/kin_*.py（數學模組：kin_bump 第 1 章 Maxwell–Boltzmann、平均自由路徑、鬆弛時間、隨機行走、輸運係數、
                         二維事件驅動硬球 HardDisks；之後各章的 kin_*.py 也一樣）→ combkit/kin_*.py
    codes/utils/kin_draw*.py（畫圖模組；kin_draw5 是第 4 章：複平面、極點、圍道、Re／Im χ 雙面板、尖峰、全書地圖。kin_draw4 是第 3 章：被踢的小球、硬球盒重粒子、軌跡束與包絡、雜訊條碼、Wick 配對弧、一維界面、τ_v 標記。kin_draw3 是第 2 章後半：守恆律篩子、密度條紋、衰減波、四層階梯。kin_draw2 是第 2 章前半：相空間一團點、BBGKY 梯子、碰撞圖、Broadwell、散射幾何、Kac 環。kin_draw：硬球盒子與 updater、軌跡折回盒子、掃過的帶子與圓柱、兩板剪切流、飛來的分子、溫度色帶）→ combkit/draw/kin_draw*.py
    codes/sage_check/*_sage.json（SageMath 對照值；check() 讀它）→ combkit/sage_check/
檔案裡不能有頂層的 `from utils …`／`import utils …`。內容原樣複製，只在檔頭加一行來源註記。最後重新產生 API.md。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "tong_kinetic" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/{rel} 複製；請改 tong_kinetic 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)


def targets():
    out = []
    for f in sorted(SRC.glob("kin_*.py")):
        dst = ROOT / "combkit" / ("draw" if f.name.startswith("kin_draw") else "") / f.name
        out.append((f, dst))
    return out


def main():
    for src, dst in targets():
        text = src.read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{src.name} 有頂層的 from utils／import utils"
        dst.write_text(NOTE.format(rel=f"utils/{src.name}") + text, encoding="utf-8", newline="\n")
        print(f"{src.name} → {dst.relative_to(ROOT)}")
    sj = sorted((SRC.parent / "sage_check").glob("kin_*_sage.json"))
    (ROOT / "combkit" / "sage_check").mkdir(exist_ok=True)
    for f in sj:
        dst = ROOT / "combkit" / "sage_check" / f.name
        dst.write_bytes(f.read_bytes())
        print(f"sage_check/{f.name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
