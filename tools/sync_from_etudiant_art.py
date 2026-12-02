"""
sync_from_etudiant_art.py —— 把 etudiant 五個子計畫的藝術桌布計畫（2026-11-16，各 16 張 4K）的數學與畫法複製進 combkit

    python tools/sync_from_etudiant_art.py        （在 combkit 資料夾執行）

正本在 manim\\projects\\art\\<計畫>\\codes\\：
    kacart      kac_forms.py → combkit/kac_forms.py        kac_art.py → combkit/draw/kac_art.py        （子計畫 kac_telegraph）
    delayart    delay_forms.py → combkit/delay_forms.py    delay_art.py → combkit/draw/delay_art.py    （dde_delay）
    hatcherart  hatcher_forms.py → combkit/hatcher_forms.py hatcher_art.py → combkit/draw/hatcher_art.py（hatcher_ch01）
    landauart   landau_forms.py → combkit/landau_forms.py  landau_art.py → combkit/draw/landau_art.py  （landau_qhe）
    rpsart      rps_forms.py → combkit/rps_forms.py        rps_art.py → combkit/draw/rps_art.py        （rps_delay）
    各計畫的 sage_check/<前綴>_forms_sage.json（與 *_in.json）→ combkit/combkit/sage_check/
共同基底 combkit/draw/etu_art.py（EtuPlate、BD Plakatbau 標題）與 combkit/draw/plakat.py 的正本就在 combkit。
機械式改寫：
    1. 快取 DATA = HERE / "data" → HERE / "cache"（combkit/combkit/cache/，make_zip 不打包；第一次 check 會自己重算）
    2. rps_art 函式裡的 `import rps_forms as F` → `from combkit import rps_forms as F`
其餘原樣，檔頭加一行來源註記。最後重新產生 API.md；版本號與 make_zip 由主控者另外處理。
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = Path(__file__).resolve().parents[2] / "art"
NOTE = "# 由 combkit/tools/sync_from_etudiant_art.py 從 art/{proj} 的 codes/{rel} 複製；請改那份再同步。\n"
PROJ = {"kacart": "kac", "delayart": "delay", "hatcherart": "hatcher", "landauart": "landau", "rpsart": "rps"}
REWRITES = [
    ('DATA = HERE / "data"', 'DATA = HERE / "cache"'),
    ("    import rps_forms as F\n", "    from combkit import rps_forms as F\n"),
]
TOP_LEVEL_LOCAL = re.compile(r"^(from|import) (kac|delay|hatcher|landau|rps)_(forms|art)\b", re.M)


def main():
    for proj, pre in PROJ.items():
        src = ART / proj / "codes"
        for rel, dst in ((f"{pre}_forms.py", ROOT / "combkit" / f"{pre}_forms.py"),
                         (f"{pre}_art.py", ROOT / "combkit" / "draw" / f"{pre}_art.py")):
            text = (src / rel).read_text(encoding="utf-8")
            assert not TOP_LEVEL_LOCAL.search(text), f"{proj}/{rel} 有頂層的本地 import"
            for a, b in REWRITES:
                text = text.replace(a, b)
            dst.write_text(NOTE.format(proj=proj, rel=rel) + text, encoding="utf-8", newline="\n")
            print(f"{proj}/{rel} → {dst.relative_to(ROOT)}")
        for j in sorted((src / "sage_check").glob("*.json")):
            shutil.copyfile(j, ROOT / "combkit" / "sage_check" / j.name)
            print(f"{proj}/sage_check/{j.name} → combkit\\sage_check\\{j.name}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    main()
