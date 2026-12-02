"""
sync_from_gillis_walk.py —— 把 gillis_walk 專案（Gillis 1960 轉彎走路、Gillis 1956 向心偏置走路）的數學與畫圖模組同步進 combkit

（在 manim\\projects\\combkit\\ 裡執行：python tools/sync_from_gillis_walk.py）
    gillis_walk\\codes\\utils\\gillis.py               → combkit\\gillis_turn.py（1960：每步必轉彎的方格走路、式 (1)、R(z) 的橢圓積分閉式、擴散減慢 κ(a)）
    gillis_walk\\codes\\sage_check\\gillis_sage.json   → combkit\\data\\gillis_turn_sage.json（SageMath 10.9 的對照結果）
    gillis_walk\\codes\\utils\\gillis_draw.py          → combkit\\draw\\gillis_turn_draw.py（小車、足跡、轉角點、熱度雲、計量條、Legendre 曲線）
    gillis_walk\\codes\\utils\\gillis56.py             → combkit\\gillis_bias.py（1956：向心偏置 ε/|i| 的一維與 d 維走路、γ_N、臨界 ε=(d−2)/(2d)）
    gillis_walk\\codes\\sage_check\\gillis56_sage.json → combkit\\data\\gillis_bias_sage.json
    gillis_walk\\codes\\utils\\gillis56_draw.py        → combkit\\draw\\gillis_bias_draw.py（格點線、跳躍箭頭、對數座標、(d, ε) 相圖）
只改 Sage json 的位置與檔名、檔頭第一行、`from utils.gillis_draw import` → `from combkit.draw.gillis_turn_draw import`；其餘逐字相同。
gillis_walk 是正本；在那邊改完再執行本檔。theme_en.py（英文動畫的配色）不同步。
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
CK = Path(__file__).resolve().parents[1]
SRC = CK.parent / "gillis_walk" / "codes"
PAIRS = [("utils/gillis.py", "combkit/gillis_turn.py", "gillis", "gillis_turn"),
         ("utils/gillis56.py", "combkit/gillis_bias.py", "gillis56", "gillis_bias")]
DRAWS = [("utils/gillis_draw.py", "combkit/draw/gillis_turn_draw.py", "gillis_draw", "gillis_turn_draw"),
         ("utils/gillis56_draw.py", "combkit/draw/gillis_bias_draw.py", "gillis56_draw", "gillis_bias_draw")]
IMPORTS = [("from utils.gillis_draw import", "from combkit.draw.gillis_turn_draw import"),
           ("from utils.gillis import", "from combkit.gillis_turn import"),
           ("from utils.gillis56 import", "from combkit.gillis_bias import"),
           ("from utils import gillis as", "from combkit import gillis_turn as"),
           ("from utils import gillis56 as", "from combkit import gillis_bias as")]


def head_rep(s, old, new):
    """檔頭第一行「old.py —— 」（或英文的「old.py -- 」）加上來源註記；raw docstring 用單一反斜線。"""
    bs = "\\" if s.lstrip().startswith('r"""') else "\\\\"
    for sep in (" —— ", " -- "):
        a = f"{old}.py{sep}"
        if a in s:
            return s.replace(a, f"{new}.py（由 gillis_walk 的 codes{bs}utils{bs}{old}.py 同步）{sep}", 1)
    raise AssertionError(f"{old}.py 的檔頭找不到")


for src, dst, old, new in PAIRS:
    s = (SRC / src).read_bytes().decode("utf-8")
    a = f'SAGE_JSON = Path(__file__).resolve().parent.parent / "sage_check" / "{old}_sage.json"'
    b = f'SAGE_JSON = Path(__file__).resolve().parent / "data" / "{new}_sage.json"'
    assert s.count(a) == 1, a
    s = head_rep(s.replace(a, b), old, new)
    for a, b in IMPORTS:
        s = s.replace(a, b)
    assert not re.search(r"^\s*(from utils|import utils)", s, re.M), src
    (CK / dst).write_bytes(s.encode("utf-8"))
    j = SRC / "sage_check" / f"{old}_sage.json"
    (CK / "combkit" / "data" / f"{new}_sage.json").write_bytes(j.read_bytes())
    print("同步", src, "→", dst, "＋ data/" + f"{new}_sage.json")

for src, dst, old, new in DRAWS:
    s = head_rep((SRC / src).read_bytes().decode("utf-8"), old, new)
    for a, b in IMPORTS:
        s = s.replace(a, b)
    assert not re.search(r"^\s*(from utils|import utils)", s, re.M), src
    (CK / dst).write_bytes(s.encode("utf-8"))
    print("同步", src, "→", dst)
