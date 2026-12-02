"""
sync_from_etudiant.py —— 把 etudiant 專案（研究生的各主題計畫）2026-11-14 第二批三個主題的共用模組複製進 combkit

    python tools/sync_from_etudiant.py        （在 combkit 資料夾執行）

正本在 manim\\projects\\etudiant\\topics\\<主題>\\codes\\：
    landau_qhe   utils/landau.py（Tong《Solid State Physics》第 1 章：迴旋、Landau 能階、簡併、LLL、QHE、AB、磁單極、Zeeman）→ combkit/landau.py
                 utils/landau_draw.py（調色盤「極光迴旋」與元件）→ combkit/draw/landau_draw.py
                 sage_check/landau_sage.json → combkit/data/landau_sage.json（landau.check() 會找 data/）
    rps_delay    utils/rps.py（arXiv:1710.11249 猜拳＋環境回饋、守恆量 H、Π 座標、延遲 V1–V5、特徵根、τc）→ combkit/rps.py
                 utils/rps_draw.py（調色盤「赤陶裁判」與元件）→ combkit/draw/rps_draw.py
                 sage_check/rps_sage.json → combkit/sage_check/rps_sage.json
    hatcher_ch01 utils/hcore.py（研究生的 Hatcher 第 0–1 章演示：χ、多邊形曲面、阿貝爾化、F2 的子群計數、覆蓋＝置換對…）→ combkit/hcore.py
                 utils/hcore_draw.py（調色盤「黑板與粉筆」與元件）→ combkit/draw/hcore_draw.py
                 sage_check/hcore_sage.json → combkit/sage_check/hcore_sage.json
只做三種機械式的改寫（其餘原樣，檔頭加一行來源註記）：
    1. Sage json 的位置：正本在 codes/sage_check/（模組的上一層）；combkit 放在 combkit/sage_check/（模組的同一層）。
    2. hcore_draw 的相對 import `from . import hcore` → `from combkit import hcore`。
    3. 重的模擬快取：rps 的 data/rps_*.npz（約 0.9 MB，check() 與 screen_numbers() 都要讀）複製到 combkit/data/；
       landau 的 data/packet.npz、torus.npz（4.5 MB）不複製，landau 會自己重算（check 約 30 秒）。
最後重新產生 API.md；版本號與 make_zip 由主控者另外處理。
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ETU = Path(__file__).resolve().parents[2] / "etudiant" / "topics"
NOTE = "# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/{topic} 的 codes/{rel} 複製；請改那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)

PY = [  # (主題, 正本相對 codes/, 目的地)
    ("landau_qhe", "utils/landau.py", ROOT / "combkit" / "landau.py"),
    ("landau_qhe", "utils/landau_draw.py", ROOT / "combkit" / "draw" / "landau_draw.py"),
    ("rps_delay", "utils/rps.py", ROOT / "combkit" / "rps.py"),
    ("rps_delay", "utils/rps_draw.py", ROOT / "combkit" / "draw" / "rps_draw.py"),
    ("hatcher_ch01", "utils/hcore.py", ROOT / "combkit" / "hcore.py"),
    ("hatcher_ch01", "utils/hcore_draw.py", ROOT / "combkit" / "draw" / "hcore_draw.py"),
]
JSON = [
    ("landau_qhe", "sage_check/landau_sage.json", ROOT / "combkit" / "data" / "landau_sage.json"),
    ("rps_delay", "sage_check/rps_sage.json", ROOT / "combkit" / "sage_check" / "rps_sage.json"),
    ("hatcher_ch01", "sage_check/hcore_sage.json", ROOT / "combkit" / "sage_check" / "hcore_sage.json"),
]
REWRITES = [  # (舊, 新)；舊字串出現就換（出現 0 次也可以）
    ('.resolve().parent.parent / "sage_check" / "rps_sage.json"', '.resolve().parent / "sage_check" / "rps_sage.json"'),
    ('.resolve().parent.parent / "sage_check" / "hcore_sage.json"', '.resolve().parent / "sage_check" / "hcore_sage.json"'),
    ("from . import hcore as H", "from combkit import hcore as H"),
]


def main():
    for topic, rel, dst in PY:
        text = (ETU / topic / "codes" / rel).read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{topic}/{rel} 有頂層的 from utils"
        for a, b in REWRITES:
            text = text.replace(a, b)
        dst.write_text(NOTE.format(topic=topic, rel=rel) + text, encoding="utf-8", newline="\n")
        print(f"{topic}/{rel} → {dst.relative_to(ROOT)}")
    for topic, rel, dst in JSON:
        dst.parent.mkdir(exist_ok=True)
        shutil.copyfile(ETU / topic / "codes" / rel, dst)
        print(f"{topic}/{rel} → {dst.relative_to(ROOT)}")
    for f in sorted((ETU / "rps_delay" / "codes" / "utils" / "data").glob("rps_*.npz")):
        shutil.copyfile(f, ROOT / "combkit" / "data" / f.name)
        print(f"rps_delay/utils/data/{f.name} → combkit\data\{f.name}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
