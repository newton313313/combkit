"""
把 fontart（manim\\projects\\art\\fontart\\codes）的字型桌布模組同步進 combkit：
    font_forms.py                     → combkit/font_forms.py
    font_art.py                       → combkit/draw/font_art.py（import 改成 from combkit import font_forms）
    sage_check/font_forms_sage.json   → combkit/sage_check/font_forms_sage.json
在 combkit 根目錄執行：python tools/sync_from_fontart.py
"""
import shutil
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "art" / "fontart" / "codes"
ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "combkit"

shutil.copyfile(SRC / "font_forms.py", PKG / "font_forms.py")
s = (SRC / "font_art.py").read_text(encoding="utf-8-sig")
for old, new in [("sys.path.insert(0, str(Path(__file__).resolve().parent))\n", ""),
                 ("import font_forms as FF                       # noqa: E402",
                  "from combkit import font_forms as FF          # noqa: E402")]:
    assert old in s, old
    s = s.replace(old, new)
(PKG / "draw" / "font_art.py").write_text(s, encoding="utf-8")
(PKG / "sage_check").mkdir(exist_ok=True)
shutil.copyfile(SRC / "sage_check" / "font_forms_sage.json", PKG / "sage_check" / "font_forms_sage.json")
print("synced font_forms, draw/font_art, sage_check/font_forms_sage.json")
