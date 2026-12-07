r"""
weird_beamer.py —— 把任何一份 beamer 投影片變成怪核（weirdcore）風格（1.241.0；純 Python＋LaTeX，不需要 ManimGL）

樣式本身是一個 beamer 主題檔 data/weird_beamer/beamerthemeweirdcore.sty：每頁自動換調色盤（combkit.draw.weird_fx 的九組）、
天空、透視的棋盤地板、雲、眼睛、兩句沒有上下文的話；frametitle 變成 Windows 95 的標題列；內容放在一個白色的大視窗裡；
block 變成有硬陰影的白紙。全部是向量圖，中文只嵌一套標楷體，粗體不另外嵌字，所以 PDF 很小。
選項與指令寫在那個 .sty 開頭的註解裡。

三種用法

  1. 手動：把 .sty 複製到 .tex 旁邊（python -m combkit.weird_beamer --install 資料夾），
     在 \begin{document} 前加一行 \usetheme{weirdcore}，用 xelatex 編兩次。

  2. 自動轉檔（不改原檔，另外寫一份 <檔名>_weird.tex 並編譯）：
         python -m combkit.weird_beamer 某份.tex
         python -m combkit.weird_beamer 某份.tex --pal random --seed 3
         python -m combkit.weird_beamer 某份.tex --pal night --opacity 1 --nodeco
     它把原來的 \usetheme、\usecolortheme、\usefonttheme、\useinnertheme、\useoutertheme 註解掉，
     在 \begin{document} 前插入 \usetheme[…]{weirdcore}。原檔自己設的顏色（\setbeamercolor）和背景不會動，
     轉完要把 PDF 打開看一遍；它會列出可能要手動拿掉的那幾行。

  3. 從頭寫一份「頁數越少越好」的緊湊版：\usetheme[compact]{weirdcore}，內容放進 B 環境（一段一張白紙）。
     範例：python -m combkit.weird_beamer --demo 資料夾；實際的例子是 amle_weird 計畫的 beamer/amle_weird_beamer.tex（12 頁，304 KB）。

在程式裡用
    from combkit import weird_beamer as WB
    WB.install(folder)                         # 複製主題檔
    WB.convert("deck.tex", pal="random")       # → dict(tex=…, pdf=…, pages=…, kb=…, overfull=…, missing=…, notes=[…])
    WB.convert_text(src, WB.theme_options(compact=True))   # 只做文字轉換，不碰檔案

PDF 為什麼小（做 amle_weird 的 beamer 版時量出來的；同一份 12 頁投影片）
    - 不放點陣圖，背景和小圖都用 TikZ。
    - 中文只嵌一套字型：微軟正黑體 449 KB、新細明體 348 KB、細明體 347 KB、標楷體 282 KB。
    - 粗體不用真的粗體，也不用 xeCJK 的 AutoFakeBold（各多嵌一套中文字，多 70–125 KB）：
      \fb 把同一段字錯開印兩次，\wcbold 把字描邊。
    - 英數用 Latin Modern、數學用 Computer Modern。beamer 的 serif 字型主題會把數學字母換成內文字型，
      所以要 \usefonttheme{professionalfonts} 加上 fontspec 的 no-math（主題已經做了）。

用法：python -m combkit.weird_beamer            只跑自我測試（不需要 LaTeX，不產生檔案）
      python -m combkit.weird_beamer --tex      自我測試再加一項：真的用 xelatex 編範例（在暫存資料夾）
"""
import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

THEME_NAME = "beamerthemeweirdcore.sty"
THEME = Path(__file__).resolve().parent / "data" / "weird_beamer" / THEME_NAME
PALS = ("vapor", "original", "night", "gameboy", "mint", "bloodmoon", "newsprint", "sepia", "acid")   # 主題內建的九組，cycle 的順序
MARK = "% 由 combkit.weird_beamer 產生；要改請改原檔再重轉"
JUNK = (".aux", ".log", ".nav", ".snm", ".toc", ".out", ".vrb")
_USE = re.compile(r"^(\s*)\\use(theme|colortheme|fonttheme|innertheme|outertheme)\b")
_OWN = re.compile(r"\\(setbeamercolor|setbeamertemplate\s*\{background|usebackgroundtemplate|setbeamerfont)\b")
_WEIRD = re.compile(r"^\s*\\usetheme(\[[^\]]*\])?\{weirdcore\}")


def install(folder):
    """把主題檔複製到 folder（已經有而且內容一樣就不動）。傳回它的路徑。"""
    dst = Path(folder) / THEME_NAME
    if not dst.is_file() or dst.read_bytes() != THEME.read_bytes():
        shutil.copyfile(THEME, dst)
    return dst


def theme_options(pal="cycle", seed=0, compact=False, eyes=None, clouds=None, opacity=None, cjkfont=None,
                  keepfonts=False, nodeco=False, nozh=False):
    """→ \\usetheme[…]{weirdcore} 方括號裡的字串（預設值不寫出來）。"""
    if pal not in PALS + ("cycle", "random") and not re.fullmatch(r"[A-Za-z]+", pal):
        raise ValueError(f"pal={pal!r}：要是 cycle、random 或調色盤名稱（{', '.join(PALS)}，或文件自己用 \\setpal 定義的）")
    out = ["compact"] if compact else []
    if pal != "cycle":
        out.append(f"pal={pal}")
    if seed:
        out.append(f"seed={int(seed)}")
    for key, val in (("eyes", eyes), ("clouds", clouds), ("opacity", opacity), ("cjkfont", cjkfont)):
        if val is not None:
            out.append(f"{key}={val}")
    out += [name for name, on in (("keepfonts", keepfonts), ("nodeco", nodeco), ("nozh", nozh)) if on]
    return ",".join(out)


def convert_text(src, options="", keepfonts=None):
    """beamer 原始碼 → (套上怪核主題的原始碼, 要人看的提醒)。只動 \\begin{document} 之前的部分。

    原來選主題的那幾行變成註解；原本就有 \\usetheme{weirdcore} 的話換成新的選項（所以轉兩次結果一樣）。"""
    if keepfonts is None:
        keepfonts = "keepfonts" in options.split(",")
    lines = src.split("\n")
    doc = next((i for i, s in enumerate(lines) if s.lstrip().startswith("\\begin{document}")), None)
    if doc is None:
        raise ValueError("找不到 \\begin{document}（要給的是主檔）")
    pre = "\n".join(s.split("%")[0] for s in lines[:doc])
    if not re.search(r"\\documentclass(\[[^\]]*\])?\{beamer\}", pre):
        raise ValueError("這不是 beamer 文件（\\documentclass{beamer}）")
    notes, out = [], []
    for i, s in enumerate(lines[:doc]):
        if _WEIRD.match(s) or s.strip() == MARK:
            continue
        m = _USE.match(s)
        if m and not (keepfonts and m.group(2) == "fonttheme"):
            out.append(m.group(1) + "% [weird_beamer] " + s.strip())
            if s.count("{") != s.count("}") or s.count("[") != s.count("]"):
                notes.append(f"第 {i + 1} 行的 \\use{m.group(2)} 跨了好幾行，後面幾行要自己註解掉")
            continue
        if _OWN.search(s.split("%")[0]):
            notes.append(f"第 {i + 1} 行自己設了顏色、字型或背景，可能和怪核樣式打架：{s.strip()[:60]}")
        out.append(s)
    line = "\\usetheme" + (f"[{options}]" if options else "") + "{weirdcore}"
    out += [MARK, line]
    return "\n".join(out + lines[doc:]), notes


def guess_engine(src):
    """看導言區用了什麼套件，猜該用哪個編譯器。"""
    pre = src.split("\\begin{document}")[0]
    pre = "\n".join(s.split("%")[0] for s in pre.split("\n"))
    if re.search(r"luatexja|luacode|\{luatex", pre):
        return "lualatex"
    if re.search(r"fontspec|xeCJK|ctex|polyglossia|unicode-math", pre):
        return "xelatex"
    if re.search(r"\{inputenc\}|\{CJKutf8\}|\{CJK\}|\{fontenc\}", pre):
        return "pdflatex"
    return "xelatex"


def compile_tex(tex, engine="xelatex", runs=2, clean=True):
    """在 tex 所在的資料夾編譯 runs 次。→ dict(pdf, pages, kb, overfull, missing)；失敗就丟 RuntimeError（.log 留著）。"""
    tex = Path(tex).resolve()
    log = tex.with_suffix(".log")
    for _ in range(runs):
        r = subprocess.run([engine, "-interaction=nonstopmode", "-halt-on-error", tex.name], cwd=tex.parent,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        text = log.read_text(encoding="utf-8", errors="replace") if log.is_file() else ""
        pages = re.search(r"Output written on .*\((\d+) pages?", text)
        if r.returncode or not pages:
            err = re.search(r"^! .*(?:\n.*){0,3}", text, re.M)
            raise RuntimeError(f"{engine} 失敗，看 {log}\n" + (err.group(0) if err else ""))
    pdf = tex.with_suffix(".pdf")
    got = dict(pdf=pdf, pages=int(pages.group(1)), kb=round(pdf.stat().st_size / 1024),
               overfull=len(re.findall(r"Overfull \\[hv]box", text)), missing=len(re.findall(r"Missing character", text)))
    if clean:
        for ext in JUNK:
            f = tex.with_suffix(ext)
            if f.is_file():
                f.unlink()
    return got


def convert(tex, out=None, compile=True, engine=None, runs=2, **opts):
    """把 tex（beamer 主檔）轉成怪核版：寫 <檔名>_weird.tex、把主題檔放到旁邊、編譯。原檔不動。

    opts 是 theme_options 的參數（pal、seed、compact、opacity、cjkfont、…）。傳回 dict，多了 tex、engine、notes。"""
    tex = Path(tex).resolve()
    src = tex.read_text(encoding="utf-8")
    new, notes = convert_text(src, theme_options(**opts))
    out = Path(out).resolve() if out else tex.with_name(tex.stem + "_weird.tex")
    if out == tex:
        raise ValueError("輸出不能蓋掉原檔")
    if out.is_file() and MARK not in out.read_text(encoding="utf-8", errors="replace"):
        raise ValueError(f"{out.name} 已經存在，而且不是這個程式產生的；換一個輸出檔名（out=）")
    out.write_text(new, encoding="utf-8", newline="\n")
    install(out.parent)
    got = dict(tex=out, engine=engine or guess_engine(src), notes=notes)
    if compile:
        got.update(compile_tex(out, got["engine"], runs))
    return got


DEMO = r"""\documentclass[aspectratio=169]{beamer}
\usetheme{weirdcore}
\title{怪核 beamer 主題 weirdcore}
\subtitle{一份普通的投影片，加一行就變這樣}
\author{combkit}
\date{\today}
\begin{document}
\begin{frame}
\titlepage
\end{frame}

\begin{frame}{普通的一頁}{右邊是 framesubtitle}
頁面內容放在一個白色的視窗裡，背景每頁換一組調色盤。
\begin{itemize}
  \item 清單的記號是重點色的小方塊；\alert{alert 是紅色}，\structure{structure 是藍色}。
  \item 數學維持 Computer Modern：$\displaystyle \int_{-\infty}^{\infty} e^{-x^2/2}\,dx=\sqrt{2\pi}$。
\end{itemize}
\begin{block}{block 是一張白紙}
\[ dX=\mu(X)\,dt+\sigma(X)\,dW \]
\end{block}
\begin{alertblock}{alertblock 是紅框}
\kb{\text{結論可以用 }\backslash\text{kb 框起來}}
\end{alertblock}
\end{frame}

\wcpal{night}\wcdeco{這一頁是指定的}{THIS ONE WAS CHOSEN}
\begin{frame}{指定調色盤和句子}
在 \texttt{\textbackslash begin\{frame\}} 前面寫 \texttt{\textbackslash wcpal\{night\}}、\texttt{\textbackslash wcdeco\{中文\}\{ENGLISH\}}。
\begin{columns}
\begin{column}{.47\textwidth}
\begin{exampleblock}{exampleblock}
便條色的底。
\end{exampleblock}
\end{column}
\begin{column}{.47\textwidth}
\begin{enumerate}
  \item 第一項
  \item 第二項
\end{enumerate}
\end{column}
\end{columns}
\end{frame}

\begin{frame}[t]{緊湊的寫法也能混用}
% col 是往下長的小頁，所以這一頁要用 [t]（靠上）
\begin{col}[68mm]
\begin{B}{1}{B 環境}
一段一張白紙，7pt 的字，前面有編號。\[ \kb{\partial_t p=-\partial_x(\mu p)+\tfrac12\partial_x^2(\sigma^2p)} \]
\end{B}
\begin{B}{2}{第二張}
\R{紅字}、\Bl{藍字}、\fb{不斷行的粗體}。
\end{B}
\end{col}\hfill
\begin{col}[68mm]
\begin{B}[sidebyside,righthand width=22mm]{3}{左字右圖}
右邊可以放 TikZ 小圖。
\tcblower
\begin{tikzpicture}[x=1mm,y=1mm]\draw[line width=.3mm] (0,0) -- (20,0);\draw[kred,line width=.3mm] plot[domain=0:20,samples=40] (\x,{4+3*sin(\x*36)});\end{tikzpicture}
\end{B}
\end{col}
\end{frame}
\end{document}
"""


def demo(folder, compile=True):
    """在 folder 寫一份最小的範例 weird_demo.tex（四頁，各種元件各一次）並編譯。"""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    tex = folder / "weird_demo.tex"
    tex.write_text(DEMO, encoding="utf-8", newline="\n")
    install(folder)
    got = dict(tex=tex, engine="xelatex", notes=[])
    if compile:
        got.update(compile_tex(tex, "xelatex", 2))
    return got


def check(with_tex=False):
    sty = THEME.read_text(encoding="utf-8")
    assert "\\ProvidesPackage{beamerthemeweirdcore}" in sty
    names = tuple(re.findall(r"^\\newcommand\\pal([a-z]+)\{\\setpal", sty, re.M))
    assert names == PALS, names                                              # 主題裡的調色盤和這裡列的一樣、順序也一樣
    assert all(len(h) == 6 for h in re.findall(r"\\setpal((?:\{[0-9A-F]+\}){9})", sty)[0].strip("{}").split("}{"))
    try:                                                                     # 名稱要和 weird_fx 的調色盤對得上（original＝原色）
        from combkit.draw.weird_fx import WEIRD_PALS
        assert set(PALS) == set(WEIRD_PALS) | {"original"}, set(PALS) ^ set(WEIRD_PALS)
    except ImportError:
        pass
    for bad in ("\t", "\x07", "\x08", "\x0b", "\x0c"):                        # 跳脫字元被吃掉的痕跡
        assert bad not in sty, repr(bad)

    assert theme_options() == "" and theme_options(compact=True, pal="random", seed=3) == "compact,pal=random,seed=3"
    assert theme_options(pal="night", opacity=1, nodeco=True) == "pal=night,opacity=1,nodeco"
    src = "\n".join([r"\documentclass[aspectratio=169]{beamer}", r"\usepackage{xeCJK}", r"  \usetheme{Madrid}", r"\usecolortheme[named=red]{structure}",
                     r"\usefonttheme{serif}", r"% \usetheme{Berlin}", r"\setbeamercolor{normal text}{fg=white}", r"\begin{document}",
                     r"\begin{frame}{T}\usetheme{x}\end{frame}", r"\end{document}"])
    new, notes = convert_text(src, "pal=random")
    L = new.split("\n")
    assert L[2] == r"  % [weird_beamer] \usetheme{Madrid}" and L[3].startswith("% [weird_beamer]") and L[4].startswith("% [weird_beamer]")
    assert L[5] == r"% \usetheme{Berlin}" and L[7] == MARK and L[8] == r"\usetheme[pal=random]{weirdcore}" and L[9] == r"\begin{document}"
    assert L[10] == r"\begin{frame}{T}\usetheme{x}\end{frame}"               # \begin{document} 之後不動
    assert len(notes) == 1 and "第 7 行" in notes[0]
    again, _ = convert_text(new, "compact")
    assert again.count("{weirdcore}") == 1 and r"\usetheme[compact]{weirdcore}" in again and again.count(MARK) == 1
    kept, _ = convert_text(src, "keepfonts")
    assert r"\usefonttheme{serif}" in kept.split("\n")
    for wrong in (r"\documentclass{article}" + "\n" + r"\begin{document}", r"\documentclass{beamer}"):
        try:
            convert_text(wrong)
            raise AssertionError(wrong)
        except ValueError:
            pass
    assert guess_engine(src) == "xelatex" and guess_engine(r"\usepackage[utf8]{inputenc}" + "\n" + r"\begin{document}") == "pdflatex"
    assert guess_engine(r"\usepackage{luatexja}") == "lualatex" and guess_engine(r"\documentclass{beamer}") == "xelatex"
    convert_text(DEMO)
    n = 9
    if with_tex:
        with tempfile.TemporaryDirectory() as tmp:
            got = demo(tmp)
            assert got["pages"] == 4 and got["overfull"] == 0 and got["missing"] == 0 and got["kb"] < 200, got
            plain = Path(tmp) / "plain.tex"
            plain.write_text(DEMO.replace("\\usetheme{weirdcore}", "\\usetheme{Madrid}"), encoding="utf-8")
            got2 = convert(plain, pal="random", seed=5)
            assert got2["pages"] == 4 and got2["tex"].name == "plain_weird.tex" and got2["missing"] == 0, got2
        n += 2
    print(f"weird_beamer：{n} 項檢查通過" + ("" if with_tex else "（沒有真的編譯；加 --tex 才編）"))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m combkit.weird_beamer", description="把 beamer 投影片變成怪核風格")
    ap.add_argument("tex", nargs="?", help="beamer 主檔；不給就只跑自我測試")
    ap.add_argument("--out", help="輸出的 .tex（預設 <檔名>_weird.tex）")
    ap.add_argument("--pal", default="cycle", help="cycle（預設）、random 或調色盤名稱：" + "、".join(PALS))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--compact", action="store_true", help="緊湊版：沒有大視窗")
    ap.add_argument("--eyes", type=int)
    ap.add_argument("--clouds", type=int)
    ap.add_argument("--opacity", type=float, help="大視窗白底的不透明度（預設 0.94）")
    ap.add_argument("--cjkfont", help="中文字型（預設標楷體 DFKai-SB）")
    ap.add_argument("--keepfonts", action="store_true", help="不動原來的字型")
    ap.add_argument("--nodeco", action="store_true", help="不要背景上的兩句話")
    ap.add_argument("--nozh", action="store_true", help="背景上只留英文那一句")
    ap.add_argument("--engine", help="xelatex（預設用猜的）、lualatex、pdflatex")
    ap.add_argument("--no-compile", action="store_true", help="只寫 .tex，不編譯")
    ap.add_argument("--install", metavar="資料夾", help="只把主題檔複製到這個資料夾")
    ap.add_argument("--demo", metavar="資料夾", help="在這個資料夾寫一份範例 weird_demo.tex 並編譯")
    ap.add_argument("--tex", dest="with_tex", action="store_true", help="自我測試時真的編譯範例")
    a = ap.parse_args(argv)
    if a.install:
        print(install(a.install))
        return
    if a.demo:
        got = demo(a.demo, compile=not a.no_compile)
    elif a.tex:
        got = convert(a.tex, out=a.out, compile=not a.no_compile, engine=a.engine, pal=a.pal, seed=a.seed, compact=a.compact, eyes=a.eyes,
                      clouds=a.clouds, opacity=a.opacity, cjkfont=a.cjkfont, keepfonts=a.keepfonts, nodeco=a.nodeco, nozh=a.nozh)
    else:
        check(a.with_tex)
        return
    print(f"寫好 {got['tex']}（{got['engine']}）")
    if "pdf" in got:
        print(f"{got['pdf'].name}：{got['pages']} 頁，{got['kb']} KB；超出邊界 {got['overfull']} 處；缺字 {got['missing']} 個")
    for s in got["notes"]:
        print("注意：" + s)
    if "pdf" in got:
        print("轉完請把 PDF 打開看一遍：字超出視窗、顏色不對的地方要回原檔改。")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
