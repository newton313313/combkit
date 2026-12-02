# combkit 的副本（2026-11-16）：正本在 manim\projects\etudiant\shared\plakat.py；只改了 FONT_PATH（絕對路徑）。
"""
plakat.py —— etudiant 共用：BD Plakatbau 標題字型（ManimGL 1.7.2）

字型：BD Plakatbau，Büro Destruct（typedifferent.com）的免費字型。授權（shared\\fonts\\typedifferent_EULA.rtf）：
個人、非商業可用；有列出製作名單的地方要寫出字型名與 Büro Destruct；**不可再散布**——所以 fonts\\*.otf 不進 git、
不放進要分享的壓縮檔。字型只有 A–Z、a–z、0–9、空白與 ÄÖÜßäöü，**沒有標點與中文**：只拿來寫場景代號（L01）、
英文系列名（LANDAU LEVELS）、大數字。中文標題照舊用 ChuScene.show_header（微軟正黑體）。

用法（場景檔）：
    sys.path.insert(0, r"manim\\projects\\etudiant\\shared")
    import plakat as PK
    badge = PK.code_badge("L01", color=...)      # 右上角的場景代號（已 fix_in_frame）
    self.play(FadeIn(badge))
    t = PK.plakat("Landau Levels", font_size=72, color=...)   # 一般的 Text
    PK.credit_line()                              # 片尾的字型出處（微軟正黑體小字）

xelatex（導讀封面）：
    \\newfontfamily\\plakat{BD_Plakatbau.otf}[Path=../../../etudiant/shared/fonts/]      （相對於 .tex 所在的資料夾；這是藝術計畫 notes 資料夾的寫法）
    {\\plakat LANDAU LEVELS}
"""
from __future__ import annotations

from pathlib import Path

FONT_PATH = next((p for p in Path(__file__).resolve().parents if (p / "etudiant" / "shared").is_dir()), Path(".")) / "etudiant" / "shared" / "fonts" / "BD_Plakatbau.otf"   # 字型不隨 combkit 散布；找不到就退回正黑體
FAMILY = "BD Plakatbau"
CREDIT = "標題字型：BD Plakatbau（Büro Destruct，typedifferent.com）"
CREDIT_EN = "Title font: BD Plakatbau by Buero Destruct (typedifferent.com)"
ALLOWED = set("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 ÄÖÜßäöü")

_registered = False


def register() -> bool:
    """把字型註冊給 Pango（只對本行程有效，不安裝到系統）。字型檔不在時回傳 False（呼叫端退回正黑體）。"""
    global _registered
    if _registered:
        return True
    if not FONT_PATH.exists():
        return False
    import manimpango
    _registered = bool(manimpango.register_font(str(FONT_PATH)))
    return _registered


def check_text(text: str) -> None:
    bad = sorted(set(text) - ALLOWED)
    assert not bad, f"BD Plakatbau 沒有這些字形：{bad!r}（只用英數字與空白）"


def fix_handles(mob, ratio: float = 1.5) -> int:
    """
    修正 ManimGL 1.7.2 把這款「粗糙質感」字型的三次曲線轉成二次曲線時算出的離群控制點
    （不修的話 'Landau Levels' 的高度會變成 29 單位、畫面出現一條長線）。
    控制點離線段中點超過 ratio × 線段長時，改放在中點（那一小段變直線，肉眼看不出來）。回傳修了幾個點。
    """
    import numpy as np
    n = 0
    for m in mob.family_members_with_points():
        p = m.get_points().copy()
        for i in range(1, len(p) - 1, 2):
            a, h, b = p[i - 1], p[i], p[i + 1]
            if np.linalg.norm(h - (a + b) / 2) > ratio * np.linalg.norm(b - a) + 0.01:
                p[i] = (a + b) / 2
                n += 1
        m.set_points(p)
    return n


def plakat(text: str, font_size: float = 48, color="#FFFFFF", height: float | None = None, **kw):
    """
    BD Plakatbau 的 Text（已修正離群控制點）；字型檔不在時自動退回微軟正黑體（畫面仍正確，只是字體不同）。
    這款字型在同樣的 font_size 下比正黑體小很多（font_size=90 的大寫約 0.5 單位高）：建議直接給 height=（大寫字高）。
    """
    from manimlib import Text
    check_text(text)
    font = FAMILY if register() else "Microsoft JhengHei"
    t = Text(text, font=font, font_size=font_size, **kw)
    if font == FAMILY:
        fix_handles(t)
        t.center()                      # 離群點修掉後，外框中心才回到原點
    if height is not None:
        t.set_height(height)
    t.set_color(color)
    return t


def code_badge(code: str, color="#F2A541", height: float = 0.36, corner=None, buff: float = 0.32):
    """右上角的場景代號（例如 'L01'），固定在畫面上。height＝字高（單位）。"""
    from manimlib import DL, DOWN, DR, UR, Line, VGroup
    corner = UR if corner is None else corner
    t = plakat(code, font_size=90, color=color, height=height)
    bar = Line(t.get_corner(DL) + 0.12 * DOWN, t.get_corner(DR) + 0.12 * DOWN,
               stroke_width=3).set_color(color)
    g = VGroup(t, bar)
    g.to_corner(corner, buff=buff)
    g.fix_in_frame()
    return g


def credit_line(font_size: float = 18, color="#8A93A3"):
    """片尾小字：字型出處（授權要求）。"""
    from combkit.draw.styles import zh
    t = zh(CREDIT, font_size=font_size, color=color)
    return t


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    print("字型檔：", FONT_PATH, FONT_PATH.exists())
    print("註冊：", register())
    check_text("L01 Landau Levels 1234")
    print("plakat：OK")
