# 由 combkit/tools/sync_from_harter_sym.py 從 harter_sym 專案的 codes/demos/__init__.py 複製；請改 harter_sym 那份再同步。
"""
demos —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》全書（第 1–8 章）的演示庫

每章一個模組 ch1 … ch8；每個演示函式回傳 Demo（說明、數字、核對、圖），以後做動畫、講課、出題都可以直接取用。
用法見 core.py 的說明與 codes/run_demos.py（`python run_demos.py --help`）。
"""
from .core import CHAPTERS, REGISTRY, Demo, coverage, demo, demos_of, gallery, import_chapters, load, selftest  # noqa: F401
