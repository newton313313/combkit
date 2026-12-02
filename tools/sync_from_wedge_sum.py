"""
sync_from_wedge_sum.py —— 把 wedge_sum 專案（楔和 X∨Y 的 10 幕動畫）的數學與畫圖模組同步進 combkit

（在 manim\\projects\\combkit\\ 裡執行：python tools/sync_from_wedge_sum.py）
    wedge_sum\\codes\\utils\\wedge.py                 → combkit\\wedge_sum.py（楔和：χ 與同調可加、字與 Cayley 樹、子群個數、方格圖的簡單迴圈、
                                                      捏赤道的度數、smash、夏威夷耳環、T∨T vs T#T）
    wedge_sum\\codes\\sage_check\\wedge_sage.json     → combkit\\data\\wedge_sum_sage.json（SageMath 10.9 的對照結果）
    wedge_sum\\codes\\utils\\wedge_draw.py            → combkit\\draw\\wedge_sum_draw.py（花瓣、Cayley 樹與提升、方格圖、捏赤道、耳環、環面正方形）
只改檔頭、sys.path／project_paths 那幾行、Sage json 的位置、`from utils import wedge as W`；其餘逐字相同。
wedge_sum 是正本；在那邊改完再執行本檔。theme.py（DONT_PANIC 轉色層）不同步。
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
CK = Path(__file__).resolve().parents[1]
SRC = CK.parent / "wedge_sum" / "codes"
HEAD = ("_CODES = Path(__file__).resolve().parents[1]\n"
        "if str(_CODES) not in sys.path:\n"
        "    sys.path.insert(0, str(_CODES))\n")
JOBS = [
    ("utils/wedge.py", "combkit/wedge_sum.py", "wedge", "wedge_sum", [
        (HEAD + "import project_paths  # noqa: E402,F401  （把 combkit 加進 sys.path）\n", ""),
        ('SAGE_JSON = _CODES / "sage_check" / "wedge_sage.json"',
         'SAGE_JSON = Path(__file__).resolve().parent / "data" / "wedge_sum_sage.json"')]),
    ("utils/wedge_draw.py", "combkit/draw/wedge_sum_draw.py", "wedge_draw", "wedge_sum_draw", [
        (HEAD + "import project_paths  # noqa: E402,F401\n", ""),
        ("from utils import wedge as W  # noqa: E402", "from combkit import wedge_sum as W  # noqa: E402")]),
]

for src, dst, old, new, reps in JOBS:
    s = (SRC / src).read_bytes().decode("utf-8")
    a = f"{old}.py —— "
    assert s.count(a) >= 1, a
    s = s.replace(a, f"{new}.py（由 wedge_sum 的 codes\\\\utils\\\\{old}.py 同步）—— ", 1)
    for x, y in reps:
        assert s.count(x) == 1, (src, x[:50])
        s = s.replace(x, y)
    assert "project_paths" not in s and "from utils" not in s, src
    (CK / dst).write_bytes(s.encode("utf-8"))
    print("同步", src, "→", dst)
(CK / "combkit" / "data" / "wedge_sum_sage.json").write_bytes((SRC / "sage_check" / "wedge_sage.json").read_bytes())
print("同步 sage_check/wedge_sage.json → combkit/data/wedge_sum_sage.json")
