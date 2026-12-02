"""
範例 78：循環 GIF 學習頁（hatcher_at 第 0 章 GIF 網頁的做法，兩幕）

`combkit.draw.gif_base.GifScene`：畫面是主時鐘 u 的函數，頭尾相接；`combkit.gifsite`：短片 → GIF → 離線 index.html。
完整的 41 幕在 manim\\projects\\hatcher_at\\codes\\gifsite\\。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex78_gif_site.py        輸出兩幕、轉 GIF、寫網頁 → ..\\runs\\ex78_site\\index.html（相對於 examples\\）
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))     # 讓 combkit 可以 import（已 pip install 就不需要）

if __name__ == "__main__":
    from combkit import gifsite as GS

    sys.stdout.reconfigure(encoding="utf-8")
    site = HERE.parent / "runs" / "ex78_site"
    (site / "gifs").mkdir(parents=True, exist_ok=True)
    items = []
    for sc, title, ask, look, aha, why in (
            ("MobiusLoop", "Möbius 帶縮成圓", "Möbius 帶和圓柱的同倫型一樣嗎？", "黃線是中心圓。", "一樣，都是一個圓。", "每條橫線縮到中點，就落到中心圓上。"),
            ("RoseLoop", "玫瑰線一筆畫完", "線畫完之後，循環接得起來嗎？", "看頭尾：先畫出來，再收回去。", "畫面是 u 的函數，u 回到 0 時畫面也回到起點。", "tent(u) 先升後降，所以 GIF 沒有接縫。")):
        subprocess.run(["manimgl", Path(__file__).name, sc, "-w", "-l", "--video_dir", str(site)], cwd=HERE, stdout=subprocess.DEVNULL, check=True)
        GS.make_gif(site / f"{sc}.mp4", site / "gifs" / f"{sc}.gif")
        items.append(dict(gif=f"{sc}.gif", title=title, src="範例", ask=ask, look=look, aha=aha, why=why))
    sec = [dict(id="s1", nav="範例", title="循環 GIF 學習頁", lead="先想、再看、再對答案。", items=items)]
    print("完成：", GS.page("GIF 學習頁範例", ["combkit.gifsite 產生的離線頁面。"], sec, site / "index.html"))
else:
    import numpy as np
    from manimlib import *  # noqa: F401,F403

    from combkit.draw import at_draw as AD
    from combkit.draw.gif_base import GifScene, tent
    from combkit.draw.sym_draw import View3D

    class MobiusLoop(GifScene):
        T = 6.0

        def build(self):
            view = View3D(-30, 62, 1.5)

            def f(u):
                view.theta = -30 + 360 * u
                return AD.mobius_wireframe(view, w=0.8 * (1 - tent(u)))
            self.draw(f)

    class RoseLoop(GifScene):
        T = 5.0

        def build(self):
            th = np.linspace(0, TAU, 361)

            def f(u):
                n = max(int(360 * tent(u)), 2)
                r = 3.0 * np.cos(5 * th[:n])
                return VMobject().set_points_as_corners(np.c_[r * np.cos(th[:n]), r * np.sin(th[:n]), 0 * r]).set_stroke(YELLOW, 4)
            self.draw(f)
            self.readout(tent, (5.2, -3.0))
