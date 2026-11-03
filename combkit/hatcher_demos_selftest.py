"""
hatcher_demos_selftest.py —— 跑 combkit.hatcher_demos（Hatcher《Algebraic Topology》演示庫）每一個演示的核對

    python -m combkit.hatcher_demos_selftest          （在 combkit 資料夾執行；tests/run_selftests.py 會自動找到本檔）

hatcher_demos 是 hatcher_at 專案 codes/demos/ 的複本（tools/sync_from_hatcher_at.py 同步）；演示函式的用法見 combkit/hatcher_demos/core.py。
只跑已經寫好的章（hatcher_demos/chN.py 存在的章；附錄是 app.py，core.CHAPTERS 的 9）；訊息和 hatcher_at 的 `python run_demos.py --selftest` 相同。
"""
if __name__ == "__main__":
    import sys
    from pathlib import Path

    sys.stdout.reconfigure(encoding="utf-8")
    from combkit.hatcher_demos import core

    here = Path(core.__file__).resolve().parent
    chapters = [c for c in core.CHAPTERS if (here / f"{core.modname(c)}.py").exists()]
    ok = core.selftest(chapters)
    n = sum(len(core.demos_of(c)) for c in chapters)
    main = [c for c in chapters if c != 9]
    span = (f"第 {main[0]} 章" if len(main) == 1 else f"第 {main[0]}–{main[-1]} 章") + ("＋附錄" if 9 in chapters else "")
    print(f"hatcher_demos（Hatcher 演示庫，{span}）：{n} 個演示全部核對通過" if ok else "hatcher_demos：有演示核對失敗")
    sys.exit(0 if ok else 1)
