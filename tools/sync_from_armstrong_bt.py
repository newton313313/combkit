"""
sync_from_armstrong_bt.py —— 把 armstrong_bt 專案（Armstrong《Basic Topology》）的數學模組同步進 combkit

（在 manim\\projects\\combkit\\ 裡執行：python tools/sync_from_armstrong_bt.py）
    armstrong_bt\\codes\\utils\\bt_intro.py              → combkit\\basic_topo.py（第 1 章：多面體、von Staudt、Legendre、曲面、不變量、正多面體）
    armstrong_bt\\codes\\sage_check\\bt_intro_sage.json  → combkit\\data\\basic_topo_sage.json（SageMath 10.9 的對照結果）
只改兩處：Sage json 的位置（combkit\\data\\）與檔名；其餘逐字相同。之後各章的模組照這個樣子加進 PAIRS。
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
CK = Path(__file__).resolve().parents[1]
SRC = CK.parent / "armstrong_bt" / "codes"
PAIRS = [("utils/bt_intro.py", "combkit/basic_topo.py", "bt_intro", "basic_topo"),
         ("utils/bt_cont.py", "combkit/basic_cont.py", "bt_cont", "basic_cont"),
         ("utils/bt_compact.py", "combkit/basic_compact.py", "bt_compact", "basic_compact"),
         ("utils/bt_ident.py", "combkit/basic_ident.py", "bt_ident", "basic_ident"),
         ("utils/bt_fund.py", "combkit/basic_fund.py", "bt_fund", "basic_fund"),
         ("utils/bt_tri.py", "combkit/basic_tri.py", "bt_tri", "basic_tri"),
         ("utils/bt_surf.py", "combkit/basic_surf.py", "bt_surf", "basic_surf"),
         ("utils/bt_homol.py", "combkit/basic_homol.py", "bt_homol", "basic_homol")]

for src, dst, old, new in PAIRS:
    s = (SRC / src).read_bytes().decode("utf-8")
    reps = [('SAGE_DIR = Path(__file__).resolve().parents[1] / "sage_check"', 'SAGE_DIR = Path(__file__).resolve().parent / "data"'),
            (f'"{old}_sage.json"', f'"{new}_sage.json"'), (f'"{old}_input.json"', f'"{new}_input.json"'),
            (f"{old}.py —— ", f"{new}.py（由 armstrong_bt 的 codes\\\\utils\\\\{old}.py 同步）—— ")]
    for a, b in reps:
        assert s.count(a) >= 1 or "_input.json" in a, a          # 沒有 Sage 輸入檔的模組略過這一項
        s = s.replace(a, b)
    for o2, n2 in [(q[2], q[3]) for q in PAIRS]:                 # 模組之間的 import（例：bt_surf 用 bt_tri）
        s = s.replace(f"import {o2} as", f"import {n2} as")
    (CK / dst).write_bytes(s.encode("utf-8"))
    j = SRC / "sage_check" / f"{old}_sage.json"
    (CK / "combkit" / "data" / f"{new}_sage.json").write_bytes(j.read_bytes())
    print("同步", src, "→", dst, "＋ data/" + f"{new}_sage.json")
