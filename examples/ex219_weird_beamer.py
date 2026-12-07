r"""
範例 219：怪核（weirdcore）beamer 主題（combkit.weird_beamer，1.241.0）。不需要 ManimGL，需要 xelatex 和標楷體。

做兩件事，成品都在 ex219_weird_beamer/：
    1  weird_demo.tex → weird_demo.pdf   四頁的範例：標題頁、普通的一頁（itemize、block、alertblock）、
                                         指定調色盤和句子的一頁、用 B 方塊的緊湊寫法
    2  ordinary.tex   → ordinary_weird.tex → ordinary_weird.pdf
                                         一份套著 Madrid 主題的普通 beamer，用 convert() 自動轉成怪核版（隨機調色盤）；
                                         原檔不動，原來的 \usetheme 變成註解

自己的投影片：python -m combkit.weird_beamer 某份.tex（在 combkit 資料夾裡，或裝好 combkit 之後在任何地方）。
主題的選項和指令寫在 combkit/data/weird_beamer/beamerthemeweirdcore.sty 開頭的註解。

在 examples/ 資料夾裡執行：
    python ex219_weird_beamer.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from combkit import weird_beamer as WB                                       # noqa: E402

OUT = Path(__file__).resolve().parent / "ex219_weird_beamer"

ORDINARY = r"""\documentclass[aspectratio=169]{beamer}
\usetheme{Madrid}
\usecolortheme{beaver}
\title{Random walks and the heat equation}
\subtitle{一份普通的投影片}
\author{A. Lecturer}
\date{2026-12-04}
\begin{document}
\begin{frame}
\titlepage
\end{frame}

\begin{frame}{Simple random walk}{Section 1}
A walker on $\mathbb Z$ takes steps $\pm1$ with probability $\tfrac12$ each.
\begin{itemize}
  \item Position after $n$ steps: $S_n=X_1+\dots+X_n$; mean $0$, variance $n$.
  \item 走 $n$ 步之後，典型的距離是 $\sqrt n$，\alert{不是} $n$。
\end{itemize}
\[ P(S_n=k)=\binom{n}{\frac{n+k}{2}}2^{-n}\;\approx\;\frac{2}{\sqrt{2\pi n}}\,e^{-k^2/2n}. \]
\end{frame}

\begin{frame}{Diffusion limit}
\begin{block}{擴散極限}
With step $\Delta x$ and time step $\Delta t$ such that $\Delta x^2/\Delta t=2D$,
\[ \partial_t p = D\,\partial_x^2 p . \]
\end{block}
\begin{alertblock}{Warning}
The limit only exists if $\Delta x^2/\Delta t$ stays finite.
\end{alertblock}
\begin{theorem}[P\'olya]
The walk on $\mathbb Z^d$ is recurrent iff $d\le 2$.
\end{theorem}
\end{frame}
\end{document}
"""


def main():
    got = WB.demo(OUT)
    assert got["pages"] == 4 and got["overfull"] == 0 and got["missing"] == 0, got
    print(f"{got['pdf'].name}：{got['pages']} 頁，{got['kb']} KB")
    src = OUT / "ordinary.tex"
    src.write_text(ORDINARY, encoding="utf-8", newline="\n")
    got = WB.convert(src, pal="random", seed=4)
    assert got["pages"] == 3 and got["overfull"] == 0 and got["missing"] == 0, got
    assert "% [weird_beamer] \\usetheme{Madrid}" in got["tex"].read_text(encoding="utf-8")
    assert src.read_text(encoding="utf-8") == ORDINARY                       # 原檔不動
    print(f"{got['pdf'].name}：{got['pages']} 頁，{got['kb']} KB（{got['engine']}）")
    for s in got["notes"]:
        print("注意：" + s)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
