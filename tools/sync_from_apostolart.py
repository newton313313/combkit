"""
把 apostolart（manim\projects\art\apostolart\codes，Apostol 第 2 章的 10 張 4K 桌布）同步進 combkit：
    apostol_forms.py                       → combkit/apostol_forms.py（純 Python＋numpy、scipy；check() 讀 combkit/sage_check/apostol_forms_sage.json）
    apostol_art.py                         → combkit/draw/apostol_art.py（ApostolPlate，接在 orbit_art 之後）
    sage_check/apostol_forms_sage.json     → combkit/sage_check/apostol_forms_sage.json
    topo_forms.py                          → combkit/topo_forms.py（第二批，第 3 章 11–20；純 Python＋numpy、mpmath）
    sage_check/topo_forms_sage.json        → combkit/sage_check/topo_forms_sage.json
    limit_forms.py                         → combkit/limit_forms.py（第三批，第 4 章 21–30；純 Python＋numpy、mpmath）
    sage_check/limit_forms_sage.json       → combkit/sage_check/limit_forms_sage.json
    deriv_forms.py                         → combkit/deriv_forms.py（第四批，第 5 章 31–40；純 Python＋numpy、scipy、mpmath）
    sage_check/deriv_forms_sage.json       → combkit/sage_check/deriv_forms_sage.json
    bv_forms.py                            → combkit/bv_forms.py（第五批，第 6 章 41–50；純 Python＋numpy、scipy；借用 combkit.bounded_variation）
    sage_check/bv_forms_sage.json          → combkit/sage_check/bv_forms_sage.json
逐字複製（兩邊的 Sage json 都在模組旁邊的 sage_check/，路徑不用改）。在 combkit 根目錄執行：python tools/sync_from_apostolart.py
"""
import shutil
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "art" / "apostolart" / "codes"
PKG = Path(__file__).resolve().parents[1] / "combkit"

shutil.copyfile(SRC / "apostol_forms.py", PKG / "apostol_forms.py")
shutil.copyfile(SRC / "apostol_art.py", PKG / "draw" / "apostol_art.py")
(PKG / "sage_check").mkdir(exist_ok=True)
shutil.copyfile(SRC / "sage_check" / "apostol_forms_sage.json", PKG / "sage_check" / "apostol_forms_sage.json")
shutil.copyfile(SRC / "topo_forms.py", PKG / "topo_forms.py")
shutil.copyfile(SRC / "sage_check" / "topo_forms_sage.json", PKG / "sage_check" / "topo_forms_sage.json")
shutil.copyfile(SRC / "limit_forms.py", PKG / "limit_forms.py")
shutil.copyfile(SRC / "sage_check" / "limit_forms_sage.json", PKG / "sage_check" / "limit_forms_sage.json")
shutil.copyfile(SRC / "deriv_forms.py", PKG / "deriv_forms.py")
shutil.copyfile(SRC / "sage_check" / "deriv_forms_sage.json", PKG / "sage_check" / "deriv_forms_sage.json")
shutil.copyfile(SRC / "bv_forms.py", PKG / "bv_forms.py")
shutil.copyfile(SRC / "sage_check" / "bv_forms_sage.json", PKG / "sage_check" / "bv_forms_sage.json")
print("synced apostol_forms, topo_forms, limit_forms, deriv_forms, bv_forms, draw/apostol_art, sage_check/{apostol_forms,topo_forms,limit_forms,deriv_forms,bv_forms}_sage.json")
