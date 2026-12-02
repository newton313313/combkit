"""
sync_from_pulsating_am.py —— 把 pulsating_am 專案（Zhang & Fodor, Pulsating Active Matter, PRL 2023）的模組同步進 combkit

（在 manim\\projects\\combkit\\ 裡執行：python tools/sync_from_pulsating_am.py）
    pulsating_am\\codes\\utils\\pam.py         → combkit\\pulsating.py（粒子模擬：numba、cell list、Euler–Maruyama；
                                                  φ、r、ν；Kuramoto 兩顆、Adler 週期；流體式 (7) 的均勻解分類與二維擬譜解；缺陷）
    pulsating_am\\codes\\utils\\pam_raster.py  → combkit\\pulsating_raster.py（Pillow 畫粒子、OKLab 6 錨點循環相位色環）
    pulsating_am\\codes\\utils\\pam_sound.py   → combkit\\pulsating_sound.py（taira-komori 音效：cue／beats／phase_hits／bed）
    pulsating_am\\codes\\utils\\pam_voice.py   → combkit\\pulsating_voice.py（edge-tts 配音：PV.say 念完才換字幕、數學轉念法）
    pulsating_am\\codes\\utils\\pam_subs.py    → combkit\\pulsating_subs.py（1.196.0；字幕檔 .srt：空跑場景記下每句 PV.say 的時間、
                                                  $...$ 轉 Unicode、配音互相關核對時間）
    pulsating_am\\codes\\utils\\pam_draw.py    → combkit\\draw\\pulsating_draw.py（調色盤、粒子／流體 mp4 片段＋VideoMobject、
                                                  色輪與指針、會呼吸的粒子）
只改：模組之間的 import、數據與快取的位置（改讀環境變數 PAM_DATA，預設 pulsating_am\\codes\\data）、
pulsating_draw 平行畫幀時另開行程的方式（python -m）。其餘逐字相同。
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
CK = Path(__file__).resolve().parents[1]
SRC = CK.parent / "pulsating_am" / "codes" / "utils"
DATA_EXPR = ('Path(os.environ.get("PAM_DATA", str(next((p for p in Path(__file__).resolve().parents '
             'if (p / "pulsating_am" / "codes").is_dir()), Path(".")) / "pulsating_am" / "codes" / "data")))')

PAIRS = [("pam.py", "combkit/pulsating.py", "pam", "pulsating"),
         ("pam_raster.py", "combkit/pulsating_raster.py", "pam_raster", "pulsating_raster"),
         ("pam_sound.py", "combkit/pulsating_sound.py", "pam_sound", "pulsating_sound"),
         ("pam_voice.py", "combkit/pulsating_voice.py", "pam_voice", "pulsating_voice"),
         ("pam_subs.py", "combkit/pulsating_subs.py", "pam_subs", "pulsating_subs")]
DRAWS = [("pam_draw.py", "combkit/draw/pulsating_draw.py", "pam_draw", "pulsating_draw")]

# 每個檔案必須出現（至少一次）並替換的字串
MUST = {
    "pam_sound.py": [('CACHE = Path(__file__).resolve().parents[1] / "data" / "sfx"', f'CACHE = {DATA_EXPR} / "sfx"')],
    "pam_voice.py": [('CACHE = Path(__file__).resolve().parents[1] / "data" / "voice"', f'CACHE = {DATA_EXPR} / "voice"')],
    "pam_subs.py": [("python -X utf8 -m utils.pam_subs       自我測試（在 codes\\\\ 執行）",
                     "python -X utf8 -m combkit.pulsating_subs   自我測試（在 combkit\\\\ 執行）"),
                    ("（見 codes\\\\subtitles.py）", "（見 pulsating_am 的 codes\\\\subtitles.py）")],
    "pam_draw.py": [
        ('HERE = Path(__file__).resolve().parents[1]\nif str(HERE) not in sys.path:\n    sys.path.insert(0, str(HERE))\n',
         "import os\n"),
        ('DATA = HERE / "data"', f"DATA = {DATA_EXPR}"),
        ('subprocess.run([sys.executable, str(Path(__file__)), "--build", args], check=True)',
         'subprocess.run([sys.executable, "-m", "combkit.draw.pulsating_draw", "--build", args], check=True,\n'
         '                   cwd=str(Path(__file__).resolve().parents[2]))'),
    ],
}


def import_reps():
    reps = [(f"from utils import {o} as", f"from combkit import {n} as") for _, _, o, n in PAIRS]
    reps += [(f"from utils import {o} as", f"from combkit.draw import {n} as") for _, _, o, n in DRAWS]
    return reps


for src, dst, old, new in PAIRS + DRAWS:
    s = (SRC / src).read_bytes().decode("utf-8")
    for a, b in MUST.get(src, []):
        assert s.count(a) >= 1, (src, a)
        s = s.replace(a, b)
    head = f"{old}.py —— "
    assert s.count(head) >= 1, (src, head)
    s = s.replace(head, f"{new}.py（由 pulsating_am 的 codes\\\\utils\\\\{old}.py 同步）—— ", 1)
    for a, b in import_reps():
        s = s.replace(a, b)
    assert "from utils import" not in s, src
    (CK / dst).write_bytes(s.encode("utf-8"))
    print("寫出", dst)
