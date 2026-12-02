"""
sync_from_atom_zen.py —— 把 atom_zen 專案（Saiphet & Braun, PRA 111, 022604 (2025)：強交互作用 NV 色心的張量網路模擬）
的共用模組複製進 combkit

    python tools/sync_from_atom_zen.py        （在 combkit 資料夾執行）

atom_zen 的 codes/ 是正本（場景 import 的是 utils.nv_core、utils.nv_draw）；這裡的複本給其他計畫用：
    codes/utils/nv_core.py   數學：自旋 1 NV 鏈（旋轉座標＋全對全偶極）、精確演化與去相位主方程、MPS／MPDO 的 SVD 與截斷、
                             算符糾纏熵、QFI（SLD、變分式）、論文圖校準 PRESETS → combkit/nv_core.py
    codes/utils/nv_draw.py   畫圖：能階、NV 示意、NV 鏈、張量圖（MPS／MPO／MPDO）、座標框、奇異值長條 → combkit/draw/nv_draw.py
    codes/data/nv_data.npz   場景用的曲線資料 → combkit/data/nv_data.npz
    codes/sage_check/nv_core_sage.json（SageMath 對照值）→ combkit/sage_check/
檔案裡不能有頂層的 `from utils …`／`import utils …`。內容原樣複製，只在檔頭加一行來源註記。最後重新產生 API.md。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "atom_zen" / "codes"
NOTE = "# 由 combkit/tools/sync_from_atom_zen.py 從 atom_zen 專案的 codes/{rel} 複製；請改 atom_zen 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)


def main():
    for name, dst in (("nv_core.py", ROOT / "combkit" / "nv_core.py"),
                      ("nv_draw.py", ROOT / "combkit" / "draw" / "nv_draw.py")):
        src = SRC / "utils" / name
        text = src.read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{name} 有頂層的 from utils／import utils"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    (ROOT / "combkit" / "data").mkdir(exist_ok=True)
    (ROOT / "combkit" / "sage_check").mkdir(exist_ok=True)
    for src, dst in ((SRC / "data" / "nv_data.npz", ROOT / "combkit" / "data" / "nv_data.npz"),
                     (SRC / "sage_check" / "nv_core_sage.json", ROOT / "combkit" / "sage_check" / "nv_core_sage.json")):
        dst.write_bytes(src.read_bytes())
        print(f"{src.relative_to(SRC)} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
