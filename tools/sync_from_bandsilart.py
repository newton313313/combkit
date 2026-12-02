"""
把 bandsilart（manim\\projects\\art\\bandsilart\\codes）的文字剪影模組同步進 combkit：
    sil_text.py        → combkit/sil_text.py（關鍵字檔改指 combkit/data/bandsil_keywords.json）
    sil_gif.py         → combkit/sil_gif.py（import 改成 from combkit import sil_text）
    keywords.json      → combkit/data/bandsil_keywords.json
剪影素材（manim\\..\\workspy813\\huma\\off\\立繪\\剪影）和字型不隨 combkit 散布；沒有時 check() 略過。
在 combkit 根目錄執行：python tools/sync_from_bandsilart.py
"""
import shutil
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "art" / "bandsilart" / "codes"
PKG = Path(__file__).resolve().parents[1] / "combkit"


def patched(name, pairs):
    s = (SRC / name).read_text(encoding="utf-8-sig")
    for old, new in pairs:
        assert old in s, (name, old)
        s = s.replace(old, new)
    return s


(PKG / "sil_text.py").write_text(patched("sil_text.py", [
    ('KEYWORDS = HERE / "keywords.json"', 'KEYWORDS = HERE / "data" / "bandsil_keywords.json"   # combkit 版：關鍵字在 combkit/data'),
]), encoding="utf-8")
(PKG / "sil_gif.py").write_text(patched("sil_gif.py", [
    ("import sil_text as S                    # noqa: E402", "from combkit import sil_text as S       # noqa: E402"),
]), encoding="utf-8")
(PKG / "sil_bare.py").write_text(patched("sil_bare.py", [
    ("import sil_text as S                    # noqa: E402", "from combkit import sil_text as S       # noqa: E402"),
    ("import sil_gif as G                     # noqa: E402", "from combkit import sil_gif as G        # noqa: E402"),
    ('KW2 = HERE / "keywords_x2.json"', 'KW2 = HERE / "data" / "bandsil_keywords_x2.json"   # combkit 版'),
]), encoding="utf-8")
shutil.copyfile(SRC / "keywords.json", PKG / "data" / "bandsil_keywords.json")
shutil.copyfile(SRC / "keywords_x2.json", PKG / "data" / "bandsil_keywords_x2.json")
print("synced sil_text, sil_gif, sil_bare, data/bandsil_keywords*.json")
