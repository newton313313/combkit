"""
sync_from_tu_manifolds.py —— 把 tu_manifolds 專案（Tu《An Introduction to Manifolds》動畫）的共用模組複製進 combkit

    python tools/sync_from_tu_manifolds.py        （在 combkit 資料夾執行）

tu_manifolds 的 codes/utils/ 是正本；這裡的複本給其他計畫用：
    codes/utils/tu_core.py（§1–§7：平坦函數 e^{-1/x} 與各階導數、光滑階梯／bump、Lemma 1.4 的 g_i、方向導數、向量場作用、
        置換號誌／逆序／循環、k-張量的 S、A、楔積（定義式與洗牌公式）、e^I 基底與座標、ℝ³ 微分形式（sympy）的 d 與
        grad/curl/div 對應、圓與球面的座標卡、立體投影、數值 Jacobian、ℝPⁿ 標準圖冊）→ combkit/tu_core.py
    codes/utils/tu_ch3.py（§8–§14：微分與曲線、極座標轉移、det 的微分、秩與浸入／淹沒、水平集、切叢與 Möbius 轉移、
        bump 的 g、h、ρ、σ、積分曲線與流、Lie 括號、Jacobi、流的交換子、推前）→ combkit/tu_ch3.py
    codes/utils/tu_ch4.py（§15–§16：矩陣指數與部分和、左乘、O(n) 的微分、環面的摺線、det 與跡、𝔤𝔩(n) 的括號、
        群交換子、叉積矩陣、𝔰𝔩(2)、Ad、SU(2) → SO(3)）→ combkit/tu_ch4.py
    codes/utils/tu_ch5.py（§17–§20：符號微分形式 wedge、d、ι、Lie 導數、拉回；繞數與線積分；流、pushback、(20.6) 的勘誤；
        單擺的流；全域公式；徑向同倫算子）→ combkit/tu_ch5.py
    codes/utils/tu_ch6.py（§21–§23：定向、換基、Möbius 帶、ℝPⁿ 的定向、內部與邊界的分類、邊界定向的號、Riemann 上下和、圖上積分、單位分解、參數積分、Stokes 的小山、Möbius 邊界的繞數）→ combkit/tu_ch6.py
    codes/utils/tu_ch7.py（§24–§29：線積分與週期、捲繞數、正合列與秩、單純 cochain 複形、圓的 Mayer–Vietoris 與鼓包形式、Euler 示性數、同倫與形變收縮、環面與曲面的 Betti 數、多邊形字、算子 K、Poincaré 算子）→ combkit/tu_ch7.py
    codes/utils/tu_appx.py（附錄 A–E：小集合上的拓撲、基與可數性、Hausdorff、緊緻與 Lebesgue 數、連通、閉包、壓縮迭代、隱函數、常秩、環帶窮竭與單位分解、商空間、四元數、Sp(n)）→ combkit/tu_appx.py
    codes/utils/tdraw.py（畫圖：球面／環面線框、網格與變形網格、置換繩子圖、平行四邊形、餘向量等值線、向量場箭頭、曲線、切平面、eq_tag）→ combkit/draw/tdraw.py
（tdraw.py 從 2026-11-03 起由 sync_from_tu_dg.py 同步，那份是這裡的超集。）
（tu_manifolds 的 utils/mdraw.py 是 combkit/draw/mdraw.py 的刪減版，不再同步。）
tdraw.py 開頭用 project_paths 把 combkit 加進 sys.path；複製時把那兩行拿掉（combkit 裡不需要）。
最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "tu_manifolds" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/{rel} 複製；請改 tu_manifolds 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)
PATH_LINES = ("sys.path.insert(0, str(Path(__file__).resolve().parents[1]))\n",
              "import project_paths  # noqa: E402,F401\n")
FILES = [("tu_core.py", ROOT / "combkit" / "tu_core.py"),
         ("tu_ch3.py", ROOT / "combkit" / "tu_ch3.py"),
         ("tu_ch4.py", ROOT / "combkit" / "tu_ch4.py"),
         ("tu_ch5.py", ROOT / "combkit" / "tu_ch5.py"),
         ("tu_ch6.py", ROOT / "combkit" / "tu_ch6.py"),
         ("tu_ch7.py", ROOT / "combkit" / "tu_ch7.py"),
         ("tu_appx.py", ROOT / "combkit" / "tu_appx.py")]
# tu_ch3.py 用 sys.path 找同資料夾的 tu_core；combkit 裡改成套件內 import
CH3_LINES = (("sys.path.insert(0, str(Path(__file__).resolve().parent))\n", ""),
             ("import tu_core as TU  # noqa: E402\n", "from combkit import tu_core as TU  # noqa: E402\n"))
# tu_ch6.py 同理，import 的是 tu_ch5
CH6_LINES = (("sys.path.insert(0, str(Path(__file__).resolve().parent))\n", ""),
             ("import tu_ch5 as TF  # noqa: E402\n", "from combkit import tu_ch5 as TF  # noqa: E402\n"))
# tu_ch7.py 同理，import 的是 tu_ch5、tu_ch6
CH7_LINES = CH6_LINES + (("import tu_ch6 as TI  # noqa: E402\n", "from combkit import tu_ch6 as TI  # noqa: E402\n"),)


def main():
    for name, dst in FILES:
        text = (SRC / name).read_text(encoding="utf-8")
        assert not TOP_LEVEL_UTILS.search(text), f"{name} 有頂層的 from utils／import utils，不能直接複製"
        for line in PATH_LINES:
            text = text.replace(line, "")
        if name == "tu_ch3.py":
            for a, b in CH3_LINES:
                assert a in text, a
                text = text.replace(a, b)
        if name == "tu_ch6.py":
            for a, b in CH6_LINES:
                assert a in text, a
                text = text.replace(a, b)
        if name == "tu_ch7.py":
            for a, b in CH7_LINES:
                assert a in text, a
                text = text.replace(a, b)
        assert "project_paths" not in text.split('"""', 2)[2], f"{name} 還有 project_paths"
        dst.write_text(NOTE.format(rel=f"utils/{name}") + text, encoding="utf-8", newline="\n")
        print(f"{name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
