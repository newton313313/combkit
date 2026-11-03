"""
harter_demos_selftest.py —— 跑 combkit.harter_demos（Harter《PSDS》全書演示庫，第 1–8 章）每一個演示的核對

    python -m combkit.harter_demos_selftest          （在 combkit 資料夾執行；tests/run_selftests.py 會自動找到本檔）

harter_demos 是 harter_sym 專案 codes/demos/ 的複本（tools/sync_from_harter_sym.py 同步）；演示函式的用法見 combkit/harter_demos/core.py。
"""
if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    from combkit.harter_demos import core

    ok = core.selftest()
    n = len(core.REGISTRY)
    print(f"harter_demos（Harter 全書演示庫，第 1–8 章）：{n} 個演示全部核對通過" if ok else "harter_demos：有演示核對失敗")
    sys.exit(0 if ok else 1)
