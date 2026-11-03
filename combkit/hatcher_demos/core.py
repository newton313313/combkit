# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/core.py 複製；請改 hatcher_at 那份再同步。
"""
core.py —— Hatcher《Algebraic Topology》演示庫的共用骨架（登記、核對、出圖、跑全部）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。範本：C:\\mypython\\manim\\projects\\harter_sym\\codes\\demos\\core.py。）

每一個演示是一個「演示函式」：用 @demo 登記，第一個參數是 Demo 物件 d，其餘都是有預設值的關鍵字參數（以後要換數字直接傳）：

    from .core import demo, load
    AC = load("at_cells")

    @demo("0.2", "4g 邊形黏成 M_g", pages="p. 5")
    def surface_Mg(d, g=2):
        S = AC.polygon_surface(AC.surface_word(g))
        chi = d.value("χ", S["chi"])                                 # 存數字（以後動畫直接取用）
        d.say("4g 個角黏成一點：V = 1、E = 2g、F = 1")                 # 中文說明（一步一行）
        d.check("χ = 2 − 2g", chi, 2 - 2 * g)                         # 第二種算法核對（不合就算失敗）
        @d.plot
        def _(fig):                                                    # 圖（matplotlib，存檔時才畫）
            ax = fig.add_subplot(); ax.plot(...)

呼叫 `surface_Mg(g=3)` 回傳 Demo：`.values`（數字與陣列）、`.lines`（說明）、`.checks`、`.ok`、`.report()`、`.figure()`、`.save(path)`。
各章模組（demos/ch0.py … ch4.py；附錄是第 9 章 demos/app.py，見 modname／chapter_of／chapter_label）另有 SECTIONS（書上每一小節的代號與標題），`coverage()` 檢查每一小節至少有一個演示。

數學模組（at_cells …）用 `load("at_xxx")` 取：在 hatcher_at 裡取 codes/utils 的正本，在 combkit 裡取 combkit.at_xxx 的複本。
"""
from __future__ import annotations

import functools
import importlib
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
CODES = HERE.parent
if (CODES / "utils").is_dir() and str(CODES) not in sys.path:      # hatcher_at/codes：讓 utils.at_xxx 找得到
    sys.path.insert(0, str(CODES))

CHAPTERS = (0, 1, 2, 3, 4, 9)               # 9 = 附錄（book_toc 的 "App"；模組 demos/app.py）
REGISTRY: dict[str, "DemoFn"] = {}          # "ch0.surface_Mg" → 包好的演示函式（附錄是 "app.dowker_points"）
_MODS: dict[str, object] = {}


def modname(n: int) -> str:                    # 章號 → 演示模組名（附錄 = 第 9 章 = app.py）
    return "app" if n == 9 else f"ch{n}"


def chapter_of(mod: str) -> int:               # 演示模組名 → 章號
    return 9 if mod == "app" else (int(mod[2:]) if mod.startswith("ch") and mod[2:].isdigit() else 0)


def chapter_label(n: int) -> str:              # 報告用的名字
    return "附錄" if n == 9 else f"第 {n} 章"


# ---------------------------------------------------------------- 取數學模組
def load(name: str):
    """取 hatcher_at 的數學模組（utils.at_xxx，如 load("at_cells")），找不到就取 combkit 的複本 combkit.at_xxx。"""
    if name not in _MODS:
        try:
            _MODS[name] = importlib.import_module(f"utils.{name}")
        except ImportError:
            _MODS[name] = importlib.import_module(f"combkit.{name}")
    return _MODS[name]


# ---------------------------------------------------------------- 出圖風格
def style():
    """中文＋數學的 matplotlib 設定（微軟雅黑有 CJK 與減號 U+2212；正黑體沒有減號）。"""
    plt.rcParams.update({
        "font.family": ["Microsoft YaHei", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Microsoft YaHei",
        "mathtext.it": "DejaVu Sans:italic", "mathtext.bf": "DejaVu Sans:bold", "mathtext.fallback": "cm",
        "axes.unicode_minus": True, "figure.dpi": 100, "savefig.dpi": 110,
        "axes.grid": True, "grid.alpha": 0.25, "axes.titlesize": 11, "axes.labelsize": 10,
        "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    })


style()

PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22"]


# ---------------------------------------------------------------- 核對
@dataclass
class Check:
    label: str
    got: object
    want: object
    tol: float
    ok: bool

    def line(self) -> str:
        mark = "✓" if self.ok else "✗"
        return f"  {mark} {self.label}：{_short(self.got)}" + ("" if self.ok else f"（應為 {_short(self.want)}）")


def _short(x, n=70) -> str:
    if isinstance(x, np.ndarray):
        s = np.array2string(np.round(x, 6) if np.iscomplexobj(x) or x.dtype.kind == "f" else x,
                            max_line_width=200, threshold=12, separator=", ")
    else:
        s = str(x)
    s = " ".join(s.split())
    return s if len(s) <= n else s[: n - 1] + "…"


def same(got, want, tol=1e-9) -> bool:
    """數字、陣列（含複數）、sympy 式子、字串／tuple 都能比；list／tuple 裡放 sympy 矩陣（大小可不同）時逐項比。數值比較用相對＋絕對誤差 tol。"""
    if isinstance(got, (list, tuple)) and isinstance(want, (list, tuple)) and any(
            type(x).__module__.startswith("sympy") for x in (*got, *want)):
        return len(got) == len(want) and all(same(g, w, tol) for g, w in zip(got, want))
    try:
        import sympy as sp
        if isinstance(got, sp.Basic) or isinstance(want, sp.Basic) or isinstance(got, sp.MatrixBase):
            diff = sp.simplify(sp.sympify(got) - sp.sympify(want))
            return bool(diff == 0 or (hasattr(diff, "is_zero_matrix") and diff.is_zero_matrix))
    except Exception:                                   # noqa: BLE001  sympy 比不了就退回數值比較
        pass
    if isinstance(got, (str, bool)) or isinstance(want, (str, bool)):
        return got == want
    try:
        g = np.asarray(got, dtype=complex)
        w = np.asarray(want, dtype=complex)
    except (TypeError, ValueError):
        return got == want
    if g.shape != w.shape:
        return False
    return bool(np.allclose(g, w, rtol=tol, atol=tol))


# ---------------------------------------------------------------- Demo 物件
class Demo:
    """一次演示的結果：說明、數字、核對、圖。"""

    def __init__(self, name, section, title, pages="", chapter=0, params=None):
        self.name, self.section, self.title, self.pages, self.chapter = name, section, title, pages, chapter
        self.params = dict(params or {})
        self.lines: list[str] = []
        self.values: dict[str, object] = {}
        self.checks: list[Check] = []
        self._plot = None
        self.seconds = 0.0

    # 說明與數字
    def say(self, *parts) -> "Demo":
        self.lines.append("".join(str(p) for p in parts))
        return self

    def value(self, name: str, x):
        self.values[name] = x
        return x

    # 核對（第二種算法、書上的數、守恆量……）
    def check(self, label: str, got, want, tol: float = 1e-9) -> bool:
        ok = same(got, want, tol)
        self.checks.append(Check(label, got, want, tol, ok))
        return ok

    def check_true(self, label: str, cond: bool) -> bool:
        self.checks.append(Check(label, bool(cond), True, 0.0, bool(cond)))
        return bool(cond)

    @property
    def ok(self) -> bool:
        return all(c.ok for c in self.checks) and len(self.checks) > 0

    # 圖
    def plot(self, fn=None, size=(6.4, 4.0)):
        """登記畫圖函式 fn(fig)。可當裝飾器用：@d.plot 或 @d.plot(size=(8, 4))。"""
        if fn is None:
            return lambda f: self.plot(f, size)
        self._plot = (fn, size)
        return fn

    @property
    def has_plot(self) -> bool:
        return self._plot is not None

    def figure(self):
        if self._plot is None:
            return None
        fn, size = self._plot
        fig = plt.figure(figsize=size)
        fn(fig)
        fig.suptitle(f"§{self.section}  {self.title}", fontsize=11)
        fig.tight_layout()
        return fig

    def save(self, path) -> Path | None:
        fig = self.figure()
        if fig is None:
            return None
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path)
        plt.close(fig)
        return path

    # 文字報告
    def report(self, values=True) -> str:
        head = f"[{'OK' if self.ok else '失敗'}] {modname(self.chapter)}.{self.name}  §{self.section} {self.title}" + (f"（{self.pages}）" if self.pages else "")
        out = [head]
        if self.params:
            out.append("  參數：" + "、".join(f"{k}={v}" for k, v in self.params.items()))
        out += ["  " + s for s in self.lines]
        if values:
            out += [f"  · {k} = {_short(v)}" for k, v in self.values.items()]
        out += [c.line() for c in self.checks]
        return "\n".join(out)

    def __repr__(self):
        return f"<Demo {modname(self.chapter)}.{self.name} §{self.section} {'OK' if self.ok else 'FAIL'}>"


# ---------------------------------------------------------------- 登記
DemoFn = object


def demo(section: str, title: str, pages: str = ""):
    """登記一個演示函式。section 是書上小節代號（如 "0.2"、"0.E"），要和該章 SECTIONS 的代號一致。"""

    def deco(fn):
        mod = fn.__module__.rsplit(".", 1)[-1]                       # "ch0"
        chapter = chapter_of(mod)

        @functools.wraps(fn)
        def run(**kw):
            d = Demo(fn.__name__, section, title, pages, chapter, kw)
            t0 = time.perf_counter()
            fn(d, **kw)
            d.seconds = time.perf_counter() - t0
            return d

        run.meta = {"name": fn.__name__, "section": section, "title": title, "pages": pages, "chapter": chapter}
        REGISTRY[f"{mod}.{fn.__name__}"] = run
        return run

    return deco


def import_chapters(chapters=CHAPTERS):
    """載入各章演示模組（登記表因此填滿）。回傳 {章: 模組}。"""
    pkg = __package__ or "demos"
    return {n: importlib.import_module(f"{pkg}.{modname(n)}") for n in chapters}


def demos_of(chapter: int):
    import_chapters([chapter])
    return {k: f for k, f in REGISTRY.items() if f.meta["chapter"] == chapter}


# ---------------------------------------------------------------- 跑全部、圖庫、覆蓋表
def selftest(chapters=CHAPTERS, verbose=False) -> bool:
    """跑每一章的每一個演示（不出圖），全部核對通過才回 True。"""
    mods = import_chapters(chapters)
    ok_all = True
    for n in chapters:
        fns = demos_of(n)
        t0 = time.perf_counter()
        bad = []
        nchk = 0
        for key, fn in fns.items():
            try:
                d = fn()
                nchk += len(d.checks)
                if not d.ok:
                    bad.append(d.report(values=False))
            except Exception as e:                   # noqa: BLE001
                bad.append(f"[例外] {key}：{type(e).__name__}: {e}")
        miss = [k for k, _ in mods[n].SECTIONS if not any(f.meta["section"] == k for f in fns.values())]
        ok = not bad and not miss
        ok_all &= ok
        print(f"{chapter_label(n)}：{len(fns)} 個演示、{nchk} 項核對、{time.perf_counter() - t0:.1f} 秒 —— {'通過' if ok else '失敗'}"
              + (f"；缺小節 {miss}" if miss else ""))
        for b in bad:
            print(b)
        if verbose and not bad:
            for key, fn in fns.items():
                print("   ", key, fn.meta["section"], fn.meta["title"])
    return ok_all


def gallery(chapter: int, outdir, cols: int = 4, thumb=(480, 300)) -> Path:
    """把一章每個演示的圖存成 PNG（outdir/chN/名稱.png），再拼一張接觸表 outdir/chN_gallery.png。"""
    from PIL import Image, ImageDraw

    outdir = Path(outdir)
    files = []
    for key, fn in demos_of(chapter).items():
        d = fn()
        p = d.save(outdir / modname(chapter) / f"{d.name}.png")
        if p:
            files.append((key, p))
    rows = (len(files) + cols - 1) // cols
    sheet = Image.new("RGB", (cols * thumb[0], rows * (thumb[1] + 18)), "white")
    dr = ImageDraw.Draw(sheet)
    for k, (key, p) in enumerate(files):
        im = Image.open(p).convert("RGB")
        im.thumbnail(thumb)
        x, y = (k % cols) * thumb[0], (k // cols) * (thumb[1] + 18)
        sheet.paste(im, (x, y + 18))
        dr.text((x + 4, y + 2), key, fill="black")
    out = outdir / f"{modname(chapter)}_gallery.png"
    sheet.save(out)
    return out


def coverage(chapters=CHAPTERS) -> str:
    """書上每一小節對應哪些演示（markdown）。"""
    mods = import_chapters(chapters)
    out = ["# Hatcher《Algebraic Topology》演示庫：小節 ↔ 演示對照", "",
           "（由 `python run_demos.py --coverage` 產生；相對路徑以 `C:\\mypython\\manim\\projects\\hatcher_at\\codes\\` 為基準。）", ""]
    total = 0
    for n in chapters:
        fns = demos_of(n)
        total += len(fns)
        out += [f"## {chapter_label(n)}（`demos/{modname(n)}.py`，{len(fns)} 個演示）", "", "| 小節 | 書上標題 | 演示函式 |", "|---|---|---|"]
        for key, title in mods[n].SECTIONS:
            names = [f"`{f.meta['name']}`" for f in fns.values() if f.meta["section"] == key]
            out.append(f"| {key} | {title} | {'、'.join(names) if names else '（缺）'} |")
        out.append("")
    out.insert(4, f"共 {total} 個演示。")
    out.insert(5, "")
    return "\n".join(out)
