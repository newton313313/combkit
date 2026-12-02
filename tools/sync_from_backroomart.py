"""
把 backroomart（manim\\projects\\art\\backroomart\\codes）的後室桌布模組同步進 combkit：
    back_forms.py                       → combkit/back_forms.py
    back_art.py                         → combkit/draw/back_art.py
    back_gif.py                         → combkit/back_gif.py（Pillow 的循環 GIF，不需要 manimlib）
    back_more.py                        → combkit/back_more.py（第三批 Level 3、5、8、9、12–19：Pillow 畫 4K 與 GIF）
    back_film.py                        → combkit/back_film.py（Level 0–9 合成影片：轉場、對拍的時間表、音效混音；--4k）
    back_srt.py                         → combkit/back_srt.py（那支影片的 YouTube 字幕，時刻取自 back_film）
    sage_check/back_graph.json、back_forms_sage.json、back_more_sage.json → combkit/sage_check/
在 combkit 根目錄執行：python tools/sync_from_backroomart.py
"""
import shutil
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "art" / "backroomart" / "codes"
PKG = Path(__file__).resolve().parents[1] / "combkit"

shutil.copyfile(SRC / "back_forms.py", PKG / "back_forms.py")
shutil.copyfile(SRC / "back_art.py", PKG / "draw" / "back_art.py")
shutil.copyfile(SRC / "back_gif.py", PKG / "back_gif.py")
shutil.copyfile(SRC / "back_more.py", PKG / "back_more.py")
shutil.copyfile(SRC / "back_film.py", PKG / "back_film.py")
shutil.copyfile(SRC / "back_srt.py", PKG / "back_srt.py")
(PKG / "sage_check").mkdir(exist_ok=True)
for f in ("back_graph.json", "back_forms_sage.json", "back_more_sage.json"):
    shutil.copyfile(SRC / "sage_check" / f, PKG / "sage_check" / f)
print("synced back_forms, draw/back_art, back_gif, back_more, back_film, back_srt, sage_check/back_*.json")
