# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/__init__.py 複製；請改 hatcher_at 那份再同步。
"""
demos —— Hatcher《Algebraic Topology》的演示庫（目前第 0 章；CHAPTERS 預留到第 4 章）

每章一個模組 ch0 …；每個演示函式回傳 Demo（說明、數字、核對、圖），以後做動畫、講課、出題都可以直接取用。
用法見 core.py 的說明與 codes/run_demos.py（`python run_demos.py --help`）。
"""
from .core import CHAPTERS, REGISTRY, Demo, coverage, demo, demos_of, gallery, import_chapters, load, selftest  # noqa: F401
