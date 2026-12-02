"""
產生 combkit 全部調色盤的說明與資料（給其他計畫用）：
    PALETTES.md            每個調色盤的底色、字色、7（或 4–6）個主色、亮／暗、來自哪個模組、用在哪些作品
    PALETTES.png           色票總表（每格一個調色盤）
    data/palettes.json     同樣的資料，純 JSON（不需要 manim 也能讀）

在 manim\\projects\\combkit\\ 裡執行：
    python -X utf8 tools/make_palettes.py

作法：先 import art_kit，把它的 PAL 換成會記錄「是哪個模組寫進來的」的 dict，再 import combkit/draw 底下所有模組；
「用在哪些作品」是掃 manim\\projects\\art\\*\\codes 裡的 pal = "…"、Hachimen("…") 等寫法。
"""
import importlib
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = Path(__file__).resolve().parents[2] / "art"
os.chdir(ROOT / "examples")                      # 這裡有 custom_config.yml
sys.path.insert(0, str(ROOT))
sys.argv = ["manimgl", "-w"]

from combkit.draw import art_kit as AK           # noqa: E402

SRC = {}


class _Tracking(dict):
    @staticmethod
    def _who():
        f = sys._getframe(2)
        while f is not None:
            name = f.f_globals.get("__name__", "")
            if name.startswith("combkit.draw.") and name != "combkit.draw.art_kit":
                return name.split(".")[-1]
            f = f.f_back
        return "art_kit"

    def __setitem__(self, k, v):
        SRC.setdefault(k, self._who())
        super().__setitem__(k, v)

    def update(self, *a, **kw):
        who = self._who()
        for k in dict(*a, **kw):
            SRC.setdefault(k, who)
        super().update(*a, **kw)


for k in AK.PAL:
    SRC[k] = "art_kit"
AK.PAL = _Tracking(AK.PAL)

mods = sorted(p.stem for p in (ROOT / "combkit" / "draw").glob("*.py") if p.stem not in ("__init__", "art_kit"))
failed = []
for m in mods:
    try:
        importlib.import_module(f"combkit.draw.{m}")
    except Exception as e:                       # noqa: BLE001
        failed.append((m, repr(e)[:120]))
PAL = dict(AK.PAL)
# 有些模組自己保留一份舊的 PAL 參照（import 時就綁定），以防萬一一起收
for m in list(sys.modules):
    if m.startswith("combkit.draw."):
        d = getattr(sys.modules[m], "PAL", None)
        if isinstance(d, dict):
            for k, v in d.items():
                if k not in PAL:
                    PAL[k] = v
                    SRC.setdefault(k, m.split(".")[-1])

# 模組的先後（第一次出現的順序 ≈ 加入 combkit 的順序）
ORDER = []
for k in PAL:
    if SRC[k] not in ORDER:
        ORDER.append(SRC[k])
# import 的順序不完全等於加入的順序：harter_art（1.47.0）排在 art_kit 後面，orbit_art（1.143.0）排在 rain_pal（1.149.0）前面
for m, after in (("harter_art", "art_kit"), ("orbit_art", "amoe_art")):
    if m in ORDER and after in ORDER:
        ORDER.remove(m)
        ORDER.insert(ORDER.index(after) + 1, m)
PAL = {k: PAL[k] for m in ORDER for k in PAL if SRC[k] == m}

# ---------- 用在哪些作品 ----------
USED = defaultdict(set)
pat = re.compile(r'(?:pal\s*=\s*(?:\d+\s*,\s*)?|Hachimen\(\s*|"pal"\s*:\s*|pal=)"([A-Z][A-Z0-9_]+)"')
pat2 = re.compile(r'^\s*\d+\s*:\s*"([A-Z][A-Z0-9_]+)"', re.M)          # stills_rain.py 的 RAIN_PAL 對照表
for proj in sorted(p for p in ART.iterdir() if p.is_dir()):
    for f in (proj / "codes").rglob("*.py") if (proj / "codes").is_dir() else []:
        if any(part.startswith(("_", ".")) or part in ("cache", "latex_cache") for part in f.parts):
            continue
        try:
            s = f.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for name in pat.findall(s) + pat2.findall(s):
            if name in PAL:
                USED[name].add(proj.name)


def _lum(h):
    c = AK.hexrgb(h) / 255.0
    import numpy as np
    c = np.where(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return float(0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2])


def norm(h):
    return h.upper() if isinstance(h, str) and h.startswith("#") else str(h)


DESC = {
    "art_kit": "最早的 10 個（walkart，徑向漸層的底）",
    "catalan_art": "catart（卡塔蘭色塊）；從這裡起多是純色底（_flat）",
    "ring_art": "jamcode（塞車條碼）",
    "harter_art": "harterart（對稱的萬花筒）",
    "rain_pal": "雨世界（Rain World）區域地圖，顏色取自 wiki 地圖的像素統計；RAIN1、RAIN2 各 10 個",
    "punk_pal": "6 種龐克美學：cyberpunk 霓虹、steampunk 黃銅、atompunk 1950 年代（亮底）、dieselpunk Art Deco、taopunk 硃砂玉綠、bronzepunk 青銅鏽綠，適合 manim 演示；要另外 import combkit.draw.punk_pal",
    "flag_pal": "6 個亞洲國家國旗（日本、韓國、台灣、印度、泰國、蒙古）的配色，官方色調亮或降彩度並加傳統色當輔助色，適合 manim 演示；要另外 import combkit.draw.flag_pal",
    "bang_dream_pal": "BanG Dream!（MyGO!!!!!、Ave Mujica）10 位角色的便服與舞台服＋同樂團兩人混色，色碼取自使用者從官方立繪取的色（huma\\off\\立繪\\palette）；要另外 import combkit.draw.bang_dream_pal",
    "swatch_pal": "使用者給的 12 張配色卡（6 張 AWSMCOLOR 海報、6 張 color-hex 式配色頁，色碼照卡上的用）與 10 張圖（日本傳統色卡、書法帖、3 張遊戲截圖、3 張書封、明信片、插畫、套書書盒、風景、插畫、繪畫、照片、3 張古早教學錄影帶截圖，色碼是取樣的）；要另外 import combkit.draw.swatch_pal",
    "p2_pal": "Portal 2 八張風格不同的代表地圖，顏色取自 Valve 開發者 wiki 地圖截圖的像素統計（P2_CLEAN 是亮底）；要另外 import combkit.draw.p2_pal",
    "bm_pal": "黑山（Black Mesa）19 個主線章節，顏色取自 Steam 指南裡各章地圖截圖的像素統計；要另外 import combkit.draw.bm_pal",
    "hk_pal": "空洞騎士（Hollow Knight）19 個區域，顏色取自 wiki 各區域地圖的像素統計（Godhome、White Palace 取自截圖，亮底）；要另外 import combkit.draw.hk_pal",
}

# ---------- JSON ----------
data = {}
for k, v in PAL.items():
    data[k] = dict(module=SRC[k], bg=[norm(x) for x in v["bg"]], ink=norm(v["ink"]), light=bool(v.get("light", False)),
                   c=[norm(x) for x in v["c"]], used_in=sorted(USED.get(k, ())))
(ROOT / "data").mkdir(exist_ok=True)
(ROOT / "data" / "palettes.json").write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")

# ---------- 色票總表 ----------
from PIL import Image, ImageDraw, ImageFont   # noqa: E402


def font(sz):
    for f in ("corbel.ttf", "segoeui.ttf", "arial.ttf"):
        try:
            return ImageFont.truetype(f, sz)
        except OSError:
            pass
    return ImageFont.load_default()


names = list(PAL)
cols, cw, ch = 6, 400, 120
rows = (len(names) + cols - 1) // cols
img = Image.new("RGB", (cols * cw, rows * ch), (20, 20, 22))
dr = ImageDraw.Draw(img)
f1 = font(22)
for i, k in enumerate(names):
    x0, y0 = (i % cols) * cw, (i // cols) * ch
    v = PAL[k]
    b0, b1 = AK.hexrgb(norm(v["bg"][0])), AK.hexrgb(norm(v["bg"][1]))
    for x in range(cw - 6):
        t = x / (cw - 6)
        dr.line([(x0 + x, y0), (x0 + x, y0 + ch - 6)], fill=tuple(int(c) for c in (1 - t) * b0 + t * b1))
    dr.text((x0 + 12, y0 + 8), k, font=f1, fill=norm(v["ink"]))
    n = len(v["c"])
    sw = (cw - 30) / n
    for j, c in enumerate(v["c"]):
        dr.rectangle([x0 + 12 + j * sw, y0 + 46, x0 + 12 + (j + 1) * sw - 4, y0 + ch - 18], fill=norm(c))
img.save(ROOT / "PALETTES.png")

# ---------- Markdown ----------
L = []
w = L.append
w("# combkit 的調色盤（全部）")
w("")
w("**路徑的寫法：** 本文件的相對路徑一律相對於本文件所在的資料夾 `manim\\projects\\combkit`。")
w("")
w(f"本檔由 `tools/make_palettes.py` 從程式自動產生（combkit {__import__('combkit').__version__}），"
  "不要手改；加了新調色盤之後重跑一次即可。")
w("")
w(f"- **數量：** 共 {len(PAL)} 個調色盤，來自 {len(ORDER)} 個模組。")
w(f"  - 亮底 {sum(1 for v in PAL.values() if v.get('light'))} 個，深底 {sum(1 for v in PAL.values() if not v.get('light'))} 個。")
w("- **色票總表：** `PALETTES.png`（每格一個調色盤，依下面的順序）。")
w("- **資料：** `data/palettes.json`，內容和本檔相同，不需要 manim 也能讀。")
w("")
w("## 1. 格式")
w("")
w("每個調色盤是一個 dict：")
w("")
w("| 欄位 | 意思 |")
w("|---|---|")
w("| `bg` | 底色 `(中心, 邊緣)`：`art_kit.background()` 畫成徑向漸層；兩色相同就是純色底 |")
w("| `ink` | 文字、標題、細線的顏色 |")
w("| `light` | `True` 是亮底（深色字），`False` 是深底（淺色字） |")
w("| `c` | 主色，由強到弱（多數 7 個，最早的幾批 4–6 個）；`Plate.C(i)` 取 `c[i % len(c)]` |")
w("")
w("## 2. 在其他計畫裡怎麼用")
w("")
w("**ManimGL＋combkit（建議）：** import 任一個 `*_art` 模組，就會把它以前的調色盤都登記進 `art_kit.PAL`。")
w("鏈的最後一個是 `orbit_art`，雨世界調色盤也一起帶進來；吉祥物在 `hachimen`。")
w("")
w("```python")
w("import sys")
w('sys.path.insert(0, r"manim\\projects\\combkit")')
w('sys.argv = ["manimgl", "-w"]                 # 只在用 render_png 出圖時需要')
w("from combkit.draw.orbit_art import *          # PAL 裡就有全部的調色盤")
w("from combkit.draw import hachimen             # （可選）吉祥物八面君")
w("from combkit.draw import hk_pal               # （可選）空洞騎士的 19 個 HK_* 調色盤（orbit_art 不含）")
w("from combkit.draw import bm_pal               # （可選）黑山的 19 個 BM_* 調色盤（orbit_art 不含）")
w("from combkit.draw import p2_pal               # （可選）Portal 2 的 8 個 P2_* 調色盤（orbit_art 不含）")
w("from combkit.draw import punk_pal             # （可選）6 種龐克 PUNK_* 調色盤（orbit_art 不含）")
w("from combkit.draw import flag_pal             # （可選）6 個亞洲國旗 FLAG_* 調色盤（orbit_art 不含）")
w("from combkit.draw import bang_dream_pal       # （可選）BanG Dream 的 40 個 BD_* 調色盤（orbit_art 不含）")
w("from combkit.draw import swatch_pal           # （可選）30 個配色卡與圖片的調色盤 RUSTIC_EARTHLINE 等（orbit_art 不含）")
w("")
w("class MyPlate(OrbitPlate):")
w('    pal = "RW_CORAL"                          # 換這一行就換整張的配色')
w("    ...")
w('P = PAL["RW_CORAL"]; P["bg"][0], P["ink"], P["c"][0]')
w("```")
w("")
w("**不用 manim（matplotlib、PIL、網頁…）：** 讀 `data/palettes.json`。")
w("")
w("```python")
w("import json")
w('PAL = json.load(open(r"manim\\projects\\combkit\\data\\palettes.json", encoding="utf-8"))')
w('P = PAL["RW_CORAL"]')
w('fig.patch.set_facecolor(P["bg"][0]); ax.set_prop_cycle(color=P["c"]); ax.tick_params(colors=P["ink"])')
w("```")
w("")
w("**複製貼上：** 下面的表把每個顏色都寫成十六進位，可以直接抄進任何程式。")
w("")
w("**注意事項：**")
w("- **名字不能重複：** `art_kit.PAL` 是同一個 dict，後登記的同名調色盤會蓋掉前面的。新模組都有 assert 擋重名，新增時請沿用。")
w("- **亮底的配法：** 亮底調色盤的 `c[0]` 通常是很深的顏色（當線條用）；要拿它當大面積的填色時，改用 `c[1]` 以後的顏色。")
w("- **重出成品：** 要用不同調色盤重出既有作品，見 `manim\\projects\\art\\permart\\codes\\stills_rain.py` 的作法。")
w("  - 子類別名稱要帶調色盤名，因為點陣圖快取以類別名稱為鍵。")
w("")
w("## 3. 目錄（依加入 combkit 的順序）")
w("")
w("| 模組 | 調色盤 |")
w("|---|---|")
for m in ORDER:
    ks = [k for k in PAL if SRC[k] == m]
    w(f"| `{m}` | {'、'.join(f'`{k}`' for k in ks)} |")
w("")
w("## 4. 全部的調色盤")
w("")
for m in ORDER:
    ks = [k for k in PAL if SRC[k] == m]
    w(f"### `{m}`" + (f"：{DESC[m]}" if m in DESC else ""))
    w("")
    w("| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |")
    w("|---|---|---|---|---|---|")
    for k in ks:
        v = data[k]
        bg = f"`{v['bg'][0]}`" + ("" if v["bg"][0] == v["bg"][1] else f" → `{v['bg'][1]}`")
        cs = " ".join(f"`{c}`" for c in v["c"])
        used = "、".join(v["used_in"]) if v["used_in"] else "—"
        w(f"| `{k}` | {'亮' if v['light'] else '深'} | {bg} | `{v['ink']}` | {cs} | {used} |")
    w("")
if failed:
    w("## 附註：import 失敗而沒收進來的模組")
    w("")
    for m, e in failed:
        w(f"- `{m}`：{e}")
    w("")
(ROOT / "PALETTES.md").write_text("\n".join(L), encoding="utf-8")
print(f"PALETTES.md: {len(PAL)} palettes from {len(ORDER)} modules; used in art projects: {len(USED)}; failed imports: {failed}")
