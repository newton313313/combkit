"""
combkit.draw.weird_fx —— 怪核（weirdcore）／夢核風的模板：空中的眼睛、棋盤地板、紅門、長眼睛的蘑菇、通往天空的樓梯、
貼磁磚的水道、重影的字、雜訊（1.235.0）。
全部是程式畫的（numpy＋scipy＋Pillow），不用任何照片；進 ManimGL 用 kitsch_fx 的 Kitsch.mobs()（每個物件一張圖）。

樣式參考使用者 2026-12-03 給的六張怪核圖（粉紅小屋與眼睛、走廊裡星星頭的人、眼睛蘑菇與棋盤地、電視頭與飄著的門、
天空裡的椅子與樓梯、粉紅磁磚水道）。這裡只取做法（題材、構圖、配色、後製），圖案與字都是自己的。

    基本      fbm（分形雜訊）、sky（天空與雲）、floor_uv（地平面的透視座標）、plane_tex、checker_floor、grass_tex、path_layer、
              render_boxes（一堆長方體的透視圖：樓梯、椅子都用它）、stairs_boxes、chair_boxes、tunnel（拱形磁磚水道）、corridor（開窗的走廊）
    物件      eye、house、door、mushroom、figure_star、tv_figure、flower_eye、rainbow、mist（都回傳透明底的圖）
    字與後製  ghost_text（重影字）、grain_layer（雜訊層）、pillarbox（左右黑邊）、degrade（縮小＋JPEG 壓縮再放大）
    模板      tpl_watchers、tpl_corridor、tpl_mushroom、tpl_dream、tpl_stairs、tpl_pool、TEMPLATES；都回傳 Kitsch
    美術風格  lowres（低解析度背景）、rough_cutout（粗糙的去背）、paint_text（小畫家的字）、scribble（隨手畫的圈和箭頭）、
              WEIRD_TEXTS／pick_text（詭異的文本）、WEIRD_MUSIC_PROMPTS（五組配樂提示詞）、apply_look／LOOKS（整張圖的髒法）、roughen（把現成的 Kitsch 套上這套風格）
    混搭      SCENES（場景）× PROPS（物件）× 字：compose(scene, props, text, ...)、mix(seed)（隨機配一張）、place_ground
    調色盤    每個模板、compose、mix、roughen 都有 pal=（1.237.0）：tpl_watchers(pal="night")。寫法見 as_pal：內建名稱（WEIRD_PALS）、
              combkit 調色盤庫的名稱（"DONT_PANIC"…）、dict(sky=…, grass=…) 只換幾個角色、一串色碼（pal_from_colors 自動分配）。
              with use_palette(p): … 讓一段程式都用同一組；pcol(色碼) 是「原配色 → 目前調色盤」；palette_card(p) 出色票。不給 pal 就是原色。
    隨機擺放  六個模板的物件——眼睛、蘑菇、花、人、椅子——數量、大小、位置、角度都由 seed 決定（1.238.0，layout="random"，預設）：
              換一個 seed 就是另一張；seed=None 每次呼叫都不一樣（用到的 seed 記在 k.meta["seed"]，傳回去就能重現）。
              數量想自己定就給 n_eyes=、n_figures=、rows=、n_flowers=、n_chairs=（數字，或 (最少, 最多)）。layout="fixed" 是原來手排的構圖。
              scatter(rng, n, box, r, …) 是共用的「隨機擺、盡量不重疊」；compose 的個數也可以寫範圍：("eye", (3, 8))。

抽出來的美術風格（compose 預設就照這些做）：
  A. 背景是低解析度的：像一張小圖被硬放大，糊糊的（lowres，bg_res 約 0.3）。物件的解析度和背景不一樣，這個落差就是重點。
  B. 物件是粗糙去背的：沒有柔邊（透明度只有 0 和 1）；邊緣留一圈原來的白底或天空色；有的地方咬進去、有的角被一刀切掉；
     有的物件比背景還粗（先縮小再用最近點放大）。（rough_cutout）
  C. 字像小畫家打的：系統預設字型（新細明體、標楷體、Times、Arial、Comic Sans）、調色盤上的純色（紅、黑、黃、藍）、沒有反鋸齒、
     隨手拉長壓扁、位置隨便放、偶爾帶一塊不透明的白底；旁邊可以有滑鼠畫的紅圈或箭頭。（paint_text、scribble）
  D. 文本是詭異的：短、沒有上下文、語氣不對。七類（WEIRD_TEXTS）：
     system 壞掉的系統訊息／kind 太親切的招呼／ask 問你記不記得／order 沒有理由的指示／deny 否定眼前的東西／math 數學版／en 英文短句。
  E. 最後整張再髒一次（apply_look）：lowres、jpeg、gif、crt、photo 擇一。

怪核的規則（照著做就會像）：
  1. 場景是「沒有人的熟悉地方」：草地、藍天、走廊、樓梯、泳池。地平線要平、畫面要空。
  2. 放一兩樣不該在那裡的東西：飄在空中的眼睛、椅子、開著的門；大小和透視故意不對。
  3. 物件是硬貼上去的：邊緣銳利、打光和背景不一致、沒有影子。
  4. 字很少、很普通的字型（襯線體、打字機體、黑體），紅色或深色，內容像系統訊息或一句太親切的話；可以加重影。
  5. 最後一定要弄髒：雜訊、低解析度、JPEG 壓縮。乾淨的圖不像。

做的時候學到的：
  - 地板、走廊、水道都不建模型：每個像素當一條視線，算它打到哪一面（floor_uv、tunnel、corridor），再用打到的位置查花紋。
  - 水面的倒影＝把相機鏡射到水面下再算一次，視線方向加一點正弦擾動就有波紋。
  - 遠處的棋盤格會閃：一個像素涵蓋的地面超過半格時，往兩色的平均混。
  - 樓梯、椅子用長方體拼（render_boxes），面由遠到近畫；背對相機的面不畫。
  - 雜訊做成一層半透明的圖（grain_layer）放在最上面，這樣 flatten() 和 Kitsch.mobs() 的結果一樣。
  - ManimGL 的 add_updater：函數只能有一個參數，多一個（就算有預設值）會被當成 dt；要帶別的值就用閉包（見 ex213）。

用法：python -m combkit.draw.weird_fx   只跑自我測試（不產生檔案）
"""
import contextlib
import functools
import hashlib
import importlib
import inspect
import io
import math
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFilter
from scipy import ndimage

from .kitsch_fx import _SYS, Kitsch, _put_clip, rotate, style, word
from .kitsch_fx import rgb as _rgb0


# ---------------------------------------------------------------- 調色盤（1.237.0）
# 這個模組裡每一個顏色都寫成原來那套怪核配色的色碼，畫的時候經過 pcol() 換成目前調色盤的顏色：
# 先看這個色碼在原配色裡是哪個「角色」（藍＝天空、綠＝草、紅、粉紅、黃、橘、土色、紫、青；灰階另外算），
# 再把「它和那個角色的基準色差多少」（深一點、淡一點）搬到新調色盤的那個角色上。所以物件的明暗層次會留著，只有色系換掉。
ROLE_ANCHORS = {"dark": "#0A0A0A", "stone": "#969696", "light": "#FFFFFF",                       # 灰階：黑、水泥灰、白
                "sky": "#2F6FD0", "haze": "#A8CCF0", "grass": "#4CA82C", "red": "#D0242B", "pink": "#EC6FA6",
                "yellow": "#F0D850", "orange": "#F08A5A", "earth": "#9A7450", "violet": "#9A8FE0", "teal": "#63C9B0",
                "cloud": "#FFFFFF"}                                                                # cloud 只有 sky() 的雲用（要明講才會用到）
GREY_ROLES = ("dark", "stone", "light")
HUE_ROLES = ("sky", "haze", "grass", "red", "pink", "yellow", "orange", "earth", "violet", "teal")
ART_PAL_MODULES = ("swatch_pal", "hk_pal", "bm_pal", "p2_pal", "rain_pal", "bang_dream_pal", "flag_pal", "punk_pal")

_M1 = np.array([[0.4122214708, 0.5363325363, 0.0514459929], [0.2119034982, 0.6806995451, 0.1073969566], [0.0883024619, 0.2817188376, 0.6299787005]])
_M2 = np.array([[0.2104542553, 0.7936177850, -0.0040720468], [1.9779984951, -2.4285922050, 0.4505937099], [0.0259040371, 0.7827717662, -0.8086757660]])
_M1I, _M2I = np.linalg.inv(_M1), np.linalg.inv(_M2)


def lab(h):
    """色碼 → OKLab (L, a, b)。L 是明度（0 黑、1 白），(a, b) 的長度是彩度、角度是色相。"""
    c = _rgb0(h) / 255
    c = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return _M2 @ np.cbrt(_M1 @ c)


def unlab(v):
    """OKLab → 色碼。超出 sRGB 的顏色：明度與色相不動，彩度縮到剛好裝得下。"""
    L, a, b = float(min(max(v[0], 0.0), 1.0)), float(v[1]), float(v[2])

    def lin(k):
        return _M1I @ (_M2I @ np.array([L, a * k, b * k])) ** 3

    def ok(c):
        return c.min() >= -1e-4 and c.max() <= 1 + 1e-4

    c = lin(1.0)
    if not ok(c):
        lo, hi = 0.0, 1.0
        for _ in range(18):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if ok(lin(mid)) else (lo, mid)
        c = lin(lo)
    c = np.clip(c, 0, 1)
    c = np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)
    return "#%02X%02X%02X" % tuple(int(round(float(x) * 255)) for x in c)


def mix_hex(h1, h2, t):
    """兩個色碼在 OKLab 裡混（t = 0 是 h1，1 是 h2）。"""
    return unlab(lab(h1) * (1 - t) + lab(h2) * t)


def _hue_gap(p, q):
    return abs((math.atan2(p[2], p[1]) - math.atan2(q[2], q[1]) + math.pi) % (2 * math.pi) - math.pi)


_ANCHOR_LAB = {r: lab(h) for r, h in ROLE_ANCHORS.items()}


def role_of(h):
    """這個色碼在原來的怪核配色裡算哪個角色：HUE_ROLES 之一，或 "grey"（彩度很低的：黑、灰、白、米白）。"""
    v = lab(h)
    if math.hypot(v[1], v[2]) < 0.03:
        return "grey"
    c = math.hypot(v[1], v[2])
    r = min(HUE_ROLES, key=lambda r: _hue_gap(v, _ANCHOR_LAB[r]) / 0.7 + abs(v[0] - _ANCHOR_LAB[r][0]) / 0.6)
    if r in ("earth", "orange"):                                             # 土色和橘色色相一樣，用明度與彩度分：亮的、鮮的是橘，暗而濁的是土
        r = "orange" if v[0] >= 0.76 or (c >= 0.125 and v[0] >= 0.70) else "earth"
    return r


def _pw(x, a, t):
    """過 (0,0)、(a,t)、(1,1) 的折線：基準色的明度 a 對到新顏色的明度 t，黑還是黑、白還是白。"""
    return t * x / a if x <= a else t + (1 - t) * (x - a) / max(1 - a, 1e-9)


class WeirdPal(dict):
    """解析好的調色盤：角色 → 色碼（只放有換的角色；沒放的角色照原色）。.name 是名稱（也當快取的鍵）。"""

    def __init__(self, roles=(), name=None):
        super().__init__(roles)
        bad = set(self) - set(ROLE_ANCHORS)
        assert not bad, f"不認得的角色 {sorted(bad)}；可以用的是 {sorted(ROLE_ANCHORS)}"
        self.name = name or "pal_" + hashlib.md5(repr(sorted(self.items())).encode()).hexdigest()[:8]
        self._memo = {}

    def col(self, h, role=None):
        """原配色的色碼 h → 這個調色盤裡的色碼。role 明講角色（None：用 role_of 判斷）。"""
        key = (h, role)
        if key not in self._memo:
            self._memo[key] = self._col(h, role or role_of(h))
        return self._memo[key]

    def _col(self, h, role):
        v = lab(h)
        if role == "grey":
            if not any(r in self for r in GREY_ROLES):
                return h
            xs = [0.0] + [float(_ANCHOR_LAB[r][0]) for r in GREY_ROLES]
            ys = [np.zeros(3)] + [lab(self.get(r, ROLE_ANCHORS[r])) for r in GREY_ROLES]
            return unlab(np.array([np.interp(v[0], xs, [y[i] for y in ys]) for i in range(3)]))
        if role not in self:
            return h
        A, T = _ANCHOR_LAB[role], lab(self[role])
        ca, c = math.hypot(A[1], A[2]), math.hypot(v[1], v[2])
        k = min(c / ca, 1.5) if ca > 0.03 else 1.0                          # 比基準色淡多少、濃多少
        dh = float(np.clip((math.atan2(v[2], v[1]) - math.atan2(A[2], A[1]) + math.pi) % (2 * math.pi) - math.pi, -0.17, 0.17)) if ca > 0.03 and c > 0.03 else 0.0
        ct, ht = math.hypot(T[1], T[2]) * k, math.atan2(T[2], T[1]) + dh    # 色相跟新顏色走，最多偏 10 度
        return unlab((_pw(float(v[0]), float(A[0]), float(T[0])), ct * math.cos(ht), ct * math.sin(ht)))


def _derive(roles):
    """補上沒給、但應該跟著別的角色走的顏色：haze（天空下緣）跟 sky，cloud（雲）跟 haze 與 light，stone（水泥）跟 dark 與 light。"""
    r = dict(roles)
    if "sky" in r and "haze" not in r:
        r["haze"] = mix_hex(r["sky"], r.get("light", ROLE_ANCHORS["light"]), 0.45)
    if ("haze" in r or "light" in r) and "cloud" not in r:
        r["cloud"] = mix_hex(r.get("haze", ROLE_ANCHORS["haze"]), r.get("light", ROLE_ANCHORS["light"]), 0.6)
    if ("dark" in r or "light" in r) and "stone" not in r:
        r["stone"] = mix_hex(r.get("dark", ROLE_ANCHORS["dark"]), r.get("light", ROLE_ANCHORS["light"]), 0.56)
    return r


def pal_from_colors(colors, bg=None, ink=None, name=None):
    """
    隨便一組顏色 → 完整的怪核調色盤（每個角色都有顏色）。colors：色碼的串列（至少一個）。
    bg＝(中間, 邊緣) 兩個底色：天空就用它（上緣是邊緣色、下緣是中間色）；沒給就從 colors 裡挑。ink＝字色（也參加「最亮／最暗」的比較）。
    做法：全部顏色裡最暗的當 dark、最亮的當 light；其餘的角色照「色相最接近」分，同一個顏色被用第二次、第三次時各調亮、調暗一點，免得兩種東西同色。
    """
    cols = [c.upper() for c in colors]
    every = cols + [c.upper() for c in (bg or ())] + ([ink.upper()] if ink else [])
    by_l = sorted(every, key=lambda c: lab(c)[0])
    dark, light = by_l[0], by_l[-1]
    if lab(dark)[0] > 0.32:                                                  # 整組都很淡：自己補一個夠深的
        v = lab(dark)
        dark = unlab((0.20, v[1] * 0.6, v[2] * 0.6))
    if lab(light)[0] < 0.86:                                                 # 整組都很深：補一個夠亮的
        v = lab(light)
        light = unlab((0.94, v[1] * 0.35, v[2] * 0.35))
    roles = {"dark": dark, "light": light}
    pool = [c for c in dict.fromkeys(cols + ([ink.upper()] if ink else [])) if c not in (dark, light)] or cols
    used = {c: 0 for c in pool}
    order = list(HUE_ROLES)
    if bg:
        roles["sky"], roles["haze"] = bg[-1].upper(), bg[0].upper()
        order = [r for r in order if r not in ("sky", "haze")]
    else:
        order.remove("haze")
    for role in order:
        A = _ANCHOR_LAB[role]

        def cost(c):
            v = lab(c)
            return _hue_gap(v, A) / 1.05 + 1.2 * used[c] + (0.8 if math.hypot(v[1], v[2]) < 0.04 else 0.0)

        c = min(pool, key=cost)
        v, n = lab(c), used[c]
        used[c] += 1
        if n:                                                                # 第二次用：調亮；第三次：調暗；再來更亮、更暗
            step = 0.13 * ((n + 1) // 2) * (1 if n % 2 else -1)
            c = unlab((float(np.clip(v[0] + step, 0.12, 0.95)), v[1] * 0.85, v[2] * 0.85))
        roles[role] = c
    return WeirdPal(_derive(roles), name)


WEIRD_PALS = {                                                             # 專門替怪核配的幾組（每個角色都指定；名稱可以直接當 pal= 用）
    "sepia": dict(dark="#2A1E14", stone="#9C8A6E", light="#F2E6CA", sky="#B0905E", haze="#E4D2A6", cloud="#F2E8D0", grass="#7C6C3C", red="#8E3520",
                  pink="#C28E6E", yellow="#DDBB62", orange="#CC8A4E", earth="#6A4A2C", violet="#8C725E", teal="#8C9C76"),      # 泛黃的舊照片
    "night": dict(dark="#04050A", stone="#454C66", light="#D6DEF2", sky="#0A1034", haze="#27377A", cloud="#5A6AA8", grass="#113A33", red="#E22E48",
                  pink="#B25EC4", yellow="#F2E272", orange="#E27E4E", earth="#3C2C40", violet="#4A3A9E", teal="#28A2A2"),      # 半夜三點
    "bloodmoon": dict(dark="#0C0404", stone="#5A3A34", light="#F6E2C8", sky="#3E0808", haze="#C2452A", cloud="#E88A5A", grass="#1E1612", red="#FF2A1A",
                      pink="#E8866A", yellow="#F8D8A0", orange="#F06A2A", earth="#4A2A1E", violet="#7A1E3A", teal="#8A6A5A"),  # 紅色的天
    "acid": dict(dark="#12001E", stone="#7A5AA0", light="#F6FFE0", sky="#FF3EA5", haze="#FFC2E2", cloud="#FFF0A0", grass="#B8F000", red="#2A2AFF",
                 pink="#00E0D0", yellow="#FFFFFF", orange="#FF8A00", earth="#6A00A8", violet="#FFE600", teal="#00B0FF"),       # 顏色全部放錯位置
    "mint": dict(dark="#1E3A3A", stone="#9CC2BA", light="#FBFFF6", sky="#7ED8C8", haze="#DAF8EE", cloud="#FFFFFF", grass="#F4B6D6", red="#E85A7A",
                 pink="#FFD86A", yellow="#FFF2B0", orange="#F8A88A", earth="#B88AA0", violet="#A8B8F0", teal="#4AB8B0"),       # 薄荷色的泳池
    "gameboy": dict(dark="#0F380F", stone="#527F39", light="#D0E6A0", sky="#8BAC0F", haze="#B8D048", cloud="#D0E6A0", grass="#306230", red="#0F380F",
                    pink="#527F39", yellow="#D0E6A0", orange="#8BAC0F", earth="#306230", violet="#527F39", teal="#8BAC0F"),    # 四階綠
    "newsprint": dict(dark="#141210", stone="#8E8A82", light="#EEE8DA", sky="#B8B2A6", haze="#DDD6C8", cloud="#F2ECE0", grass="#6A665E", red="#D21E1E",
                      pink="#A8A29A", yellow="#E4DCC6", orange="#C6BEB0", earth="#4E4A44", violet="#7C7870", teal="#9A968C"),  # 報紙：灰階加一個紅
    "vapor": dict(dark="#1A0B3A", stone="#8A7AC0", light="#FFF6FF", sky="#6A3ADE", haze="#FF9AE0", cloud="#FFD0F4", grass="#22D8C8", red="#FF4E9A",
                  pink="#FF8AD8", yellow="#FFF07A", orange="#FFA06A", earth="#8A4AC0", violet="#B07AFF", teal="#3AF0E0"),      # 蒸氣波
}

_PAL = {"now": None}                                                       # 目前的調色盤（None＝原色）


def _art_pal(name):
    """combkit 的調色盤庫（art_kit.PAL：swatch_pal、hk_pal、rain_pal、… 登記的）裡的一組。會 import manimlib。"""
    old = sys.argv
    if "manimlib" not in sys.modules:
        sys.argv = ["manimgl", "-w"]                                         # manimlib 一 import 就讀命令列
    try:
        ak = importlib.import_module("combkit.draw.art_kit")
        for m in ART_PAL_MODULES:
            if name in ak.PAL:
                break
            importlib.import_module("combkit.draw." + m)
    finally:
        sys.argv = old
    if name not in ak.PAL:
        raise KeyError(f"沒有叫 {name} 的調色盤（WEIRD_PALS 有 {sorted(WEIRD_PALS)}；其餘到 combkit 的調色盤庫找）")
    return ak.PAL[name]


def as_pal(p):
    """
    各種寫法 → WeirdPal（None → None，表示「不換」）：
      "sepia" 之類           WEIRD_PALS 裡的名稱；"original"＝原來的配色
      "DONT_PANIC" 之類      combkit 調色盤庫的名稱（swatch_pal、hk_pal、bm_pal、p2_pal、rain_pal、bang_dream_pal、flag_pal、punk_pal）
      dict(bg=, c=, ink=)    調色盤庫那種格式的 dict
      dict(sky=, grass=, …)  只換幾個角色（鍵是 ROLE_ANCHORS 的角色名；沒寫的照原色）
      ["#112233", …]         一串色碼：自動分配角色（pal_from_colors）
    """
    if p is None or isinstance(p, WeirdPal):
        return p
    if isinstance(p, str):
        if p == "original":
            return WeirdPal({}, "original")
        if p in WEIRD_PALS:
            return WeirdPal(WEIRD_PALS[p], p)
        d = _art_pal(p)
        return pal_from_colors(d["c"], d["bg"], d["ink"], p)
    if isinstance(p, dict):
        if "bg" in p or "c" in p:
            return pal_from_colors(p["c"], p.get("bg"), p.get("ink"), p.get("name"))
        return WeirdPal(_derive(p))
    return pal_from_colors(list(p))


def set_palette(p):
    """把目前的調色盤設成 p（寫法見 as_pal；None 或 "original"＝原色）。回傳之前的那一個。"""
    old = _PAL["now"]
    p = as_pal(p)
    _PAL["now"] = None if p is not None and not p else p
    return old


@contextlib.contextmanager
def use_palette(p):
    """with use_palette("night"): ... —— 這段程式裡畫的東西都用這個調色盤。p＝None：不換（外面是什麼就是什麼）。"""
    if p is None:
        yield _PAL["now"]
        return
    old = set_palette(p)
    try:
        yield _PAL["now"]
    finally:
        _PAL["now"] = old


def current_palette():
    return _PAL["now"]


def pcol(h, role=None, pal=None):
    """原配色的色碼 → 目前調色盤（或指定的 pal）裡的色碼。沒有調色盤時原樣回傳。"""
    p = as_pal(pal) if pal is not None else _PAL["now"]
    return h if not p else p.col(h if h.startswith("#") else "#" + h, role)


def rgb(h, role=None):
    """色碼 →（經過目前的調色盤）→ RGB 陣列（0..255）。這個模組裡所有顏色都走這裡。"""
    return _rgb0(pcol(h, role))


def _paletted(f):
    """讓函數多一個 pal= 參數：有給就在那個調色盤底下執行。"""
    @functools.wraps(f)
    def g(*args, **kw):
        with use_palette(kw.get("pal")):
            return f(*args, **kw)
    return g


def palette_card(pal, w=1200, h=150):
    """一張色票：這個調色盤每個角色的顏色（由左到右照 ROLE_ANCHORS 的順序；沒換的角色顯示原色）。"""
    p = as_pal(pal) or WeirdPal({}, "original")
    roles = list(ROLE_ANCHORS)
    img = Image.new("RGB", (w, h), "#000000")
    d = ImageDraw.Draw(img)
    for i, r in enumerate(roles):
        d.rectangle([i * w // len(roles), 0, (i + 1) * w // len(roles) - 1, h], fill=p.get(r, ROLE_ANCHORS[r]))
    return img


def _c(h, a=255):
    return tuple(int(v) for v in rgb(h)) + (a,)


def _img(arr, alpha=None):
    """(H,W,3) 的浮點陣列（0..255）＋透明度（0..1 或 None）→ RGBA 圖。"""
    a = np.full(arr.shape[:2], 255.0) if alpha is None else alpha * 255
    return Image.fromarray(np.dstack([arr, a]).round().clip(0, 255).astype(np.uint8), "RGBA")


# ---------------------------------------------------------------- 雜訊、天空、地面
def fbm(shape, rng, octaves=5, base=(4, 4)):
    """分形雜訊（0..1）：幾層隨機格點各放大到 shape 再相加，每層頻率加倍、振幅減半。base＝第一層的格數（列, 行）。"""
    H, W = shape
    out, amp = np.zeros(shape), 1.0
    for o in range(octaves):
        g = rng.random((int(base[0] * 2 ** o) + 2, int(base[1] * 2 ** o) + 2))
        out += amp * np.asarray(Image.fromarray(g.astype(np.float32), "F").resize((W, H), Image.BICUBIC))
        amp *= 0.5
    return (out - out.min()) / max(out.max() - out.min(), 1e-9)


def sky(size, top="#2F6FD0", bottom="#A8CCF0", cover=0.42, cloud="#FFFFFF", seed=0, base=3, soft=0.10):
    """天空：上下漸層＋雜訊做的雲。cover＝雲佔的比例（0 沒有雲）。"""
    W, H = size
    t = np.linspace(0, 1, H)[:, None, None]
    img = (rgb(top) * (1 - t) + rgb(bottom) * t) * np.ones((1, W, 1))
    if cover > 0:
        n = fbm((H, W), np.random.default_rng(seed), 6, (base * 2, base * W / H))
        thr = np.quantile(n, 1 - cover)
        a = np.clip((n - thr) / soft, 0, 1)
        a = (a * a * (3 - 2 * a))[..., None]
        shade = (0.86 + 0.14 * np.clip((n - thr) / (3 * soft), 0, 1))[..., None]
        img = img * (1 - a) + rgb(cloud, "cloud" if cloud == "#FFFFFF" else None) * shade * a
    return _img(img)


def floor_uv(size, horizon=0.5, cam_h=1.0, f=1.0, vanish=0.5):
    """
    地平面的透視座標。相機高 cam_h、焦距 f（畫面高的倍數）、地平線在畫面高的 horizon 處、消失點的 x 在畫面寬的 vanish 處。
    回傳 (u, z, mask)：地平線以下的像素看到地面上的點（u 橫向、z 深度）；mask 是地平線以下。
    """
    W, H = size
    y, x = np.mgrid[0:H, 0:W] + 0.5
    ys = (y - horizon * H) / H
    mask = ys > 1e-6
    z = np.where(mask, cam_h * f / np.where(mask, ys, 1.0), np.inf)
    u = (x - vanish * W) / H * z / f
    return u, z, mask


def _tex(tex, u, v, scale=1.0):
    """用 (u, v) 查花紋（來回鏡射地鋪滿，所以沒有接縫）。"""
    n = tex.shape[0]
    iu = (np.abs(((u * scale) % 2) - 1) * (n - 1)).astype(int)
    iv = (np.abs(((v * scale) % 2) - 1) * (n - 1)).astype(int)
    return tex[iv, iu]


def grass_tex(n=512, seed=0, dark="#2A7A1C", light="#86CF3C"):
    """草地花紋（n×n×3）。"""
    rng = np.random.default_rng(seed)
    v = (0.55 * fbm((n, n), rng, 5, (10, 10)) + 0.45 * rng.random((n, n)))[..., None]
    return rgb(dark) * (1 - v) + rgb(light) * v


def concrete_tex(n=512, seed=0, grey=150.0):
    rng = np.random.default_rng(seed)
    v = grey + 46 * (fbm((n, n), rng, 6, (5, 5)) - 0.5) + 14 * (rng.random((n, n)) - 0.5)
    g = int(round(grey))
    tone = rgb("#%02X%02X%02X" % (g, g, g)) / max(g, 1)                     # 原色時是 (1, 1, 1)
    return v[..., None] * tone * np.array([1.0, 0.99, 0.96])


def plane_tex(size, tex, horizon=0.5, scale=0.5, cam_h=1.0, f=1.0, vanish=0.5, fade=None, fade_z=20.0):
    """把花紋鋪在地平面上（地平線以上透明）。fade＝遠處慢慢變成的顏色（None 就不變）。"""
    u, z, mask = floor_uv(size, horizon, cam_h, f, vanish)
    zz = np.where(mask, z, 0.0)
    col = _tex(tex, np.where(mask, u, 0.0), zz, scale)
    if fade:
        t = np.clip(zz / fade_z, 0, 1)[..., None]
        col = col * (1 - t) + rgb(fade) * t
    return _img(col, mask.astype(float))


def checker_floor(size, horizon=0.5, tile=0.6, c1="#F4F4F4", c2="#0A0A0A", cam_h=1.0, f=1.0, vanish=0.5, fade=None, fade_z=20.0):
    """棋盤地板（地平線以上透明）。tile＝一格的邊長（相機高是 cam_h）。遠處一個像素超過半格時往兩色的平均混，不會閃。"""
    W, H = size
    u, z, mask = floor_uv(size, horizon, cam_h, f, vanish)
    zz = np.where(mask, z, 0.0)
    k = ((np.floor(np.where(mask, u, 0.0) / tile) + np.floor(zz / tile)) % 2)[..., None]
    col = rgb(c1) * (1 - k) + rgb(c2) * k
    foot = zz * zz / (cam_h * f * H)                                # 一個像素在深度方向涵蓋多少地面
    t = np.clip(foot / (0.5 * tile), 0, 1)[..., None]
    col = col * (1 - t) + (rgb(c1) + rgb(c2)) / 2 * t
    if fade:
        t = np.clip(zz / fade_z, 0, 1)[..., None]
        col = col * (1 - t) + rgb(fade) * t
    return _img(col, mask.astype(float))


def path_layer(size, horizon=0.52, x_far=0.36, x_near=0.25, width=0.42, wiggle=0.10, seed=0, c1="#7E5C3C", c2="#B8956A"):
    """彎彎的泥土路：從地平線上的 x_far 走到畫面底的 x_near（畫面寬的倍數），越近越寬，邊緣不整齊。"""
    W, H = size
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:H, 0:W] + 0.5
    s = np.clip((y / H - horizon) / (1 - horizon), 0, 1)
    cx = x_far + (x_near - x_far) * s + wiggle * np.sin(2.4 * math.pi * s + 0.6) * (0.25 + s)
    w = width * s ** 1.2 + 0.004
    n = fbm((H, W), rng, 5, (12, 12 * W / H))
    dist = (w / 2 - np.abs(x / W - cx)) / (0.005 * (0.3 + s)) + (n - 0.5) * 9
    a = np.clip(dist, 0, 1) * (s > 0)
    v = (0.6 * fbm((H, W), rng, 4, (20, 20 * W / H)) + 0.4 * rng.random((H, W)))[..., None]
    col = rgb(c1) * (1 - v) + rgb(c2) * v
    e = np.clip(1 - dist / 7, 0, 1)[..., None] * 0.7
    return _img(col * (1 - e) + rgb("#33241A") * e, a)


# ---------------------------------------------------------------- 長方體的透視圖（樓梯、椅子）
def render_boxes(size, boxes, f=1.0, centre=(0.5, 0.5), light=(-0.4, 0.8, -0.45), ambient=0.5, ss=2):
    """
    一堆長方體的透視圖（透明底）。相機在原點、看 +z、y 向上；畫面座標 X = cx + f·H·x/z、Y = cy − f·H·y/z。
    boxes：[(中心 (x,y,z), 大小 (寬,高,深), 繞 y 軸轉的角度, 顏色), ...]。面由遠到近畫，背對相機的面不畫。
    """
    W, H = size
    L = np.array(light, float)
    L /= np.linalg.norm(L)
    faces = []
    for c, s, yaw, col in boxes:
        c, h = np.array(c, float), np.array(s, float) / 2
        R = np.array([[math.cos(yaw), 0, math.sin(yaw)], [0, 1, 0], [-math.sin(yaw), 0, math.cos(yaw)]])
        for ax in range(3):
            b, d = [k for k in range(3) if k != ax]
            for sg in (-1, 1):
                nrm = R[:, ax] * sg
                pts = []
                for sb, sd in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
                    v = np.zeros(3)
                    v[ax], v[b], v[d] = sg * h[ax], sb * h[b], sd * h[d]
                    pts.append(c + R @ v)
                cen = np.mean(pts, axis=0)
                if nrm @ cen >= 0 or min(p[2] for p in pts) <= 0.05:
                    continue
                shade = ambient + (1 - ambient) * max(0.0, float(nrm @ L))
                faces.append((float(np.linalg.norm(cen)),
                              [((centre[0] * W + f * H * p[0] / p[2]) * ss, (centre[1] * H - f * H * p[1] / p[2]) * ss) for p in pts],
                              tuple(int(v) for v in np.clip(rgb(col) * shade, 0, 255)) + (255,)))
    img = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    for _, poly, col in sorted(faces, key=lambda t: -t[0]):
        d.polygon(poly, fill=col)
    return img.resize((W, H), Image.LANCZOS)


def stairs_boxes(n=30, start=(0.9, -1.25, 3.0), width=2.0, run=0.62, rise=0.20, yaw0=0.0, turn=-0.05, color="#D8D8D8"):
    """往上走、慢慢轉彎的樓梯：n 階，每階是一塊板子。turn＝每階轉幾弧度（負的往左彎）。"""
    p, out = np.array(start, float), []
    for k in range(n):
        yaw = yaw0 + turn * k
        out.append((p.copy(), (width, rise, run * 1.05), yaw, color))
        p = p + np.array([run * math.sin(yaw), rise, run * math.cos(yaw)])
    return out


def chair_boxes(origin=(0.0, 0.0, 6.0), yaw=0.5, scale=1.0, wood="#A8672E"):
    """一張木椅（椅腳底部的中心在 origin）。"""
    parts = [((0, 0.46, 0), (0.48, 0.05, 0.46))]
    parts += [((sx * 0.21, 0.22, sz * 0.20), (0.05, 0.44, 0.05)) for sx in (-1, 1) for sz in (-1, 1)]
    parts += [((sx * 0.21, 0.80, -0.21), (0.05, 0.66, 0.05)) for sx in (-1, 1)]
    parts += [((0, 1.10, -0.21), (0.47, 0.10, 0.04))]
    parts += [((x, 0.78, -0.21), (0.04, 0.56, 0.03)) for x in (-0.12, -0.04, 0.04, 0.12)]
    R = np.array([[math.cos(yaw), 0, math.sin(yaw)], [0, 1, 0], [-math.sin(yaw), 0, math.cos(yaw)]])
    o = np.array(origin, float)
    return [(o + scale * (R @ np.array(c, float)), tuple(scale * v for v in s), yaw, wood) for c, s in parts]


# ---------------------------------------------------------------- 視線算出來的場景
def _rays(size, f, vanish):
    W, H = size
    y, x = np.mgrid[0:H, 0:W] + 0.5
    return (x - vanish[0] * W) / (f * H), (vanish[1] * H - y) / (f * H)


def tunnel_hit(dx, dy, oy=0.0, a=1.0, c=0.6):
    """
    拱形水道（兩面牆 x = ±a，牆高到 y = c，上面是半徑 a 的半圓拱）被視線 (dx, dy, 1) 打到的地方；視線從 (0, oy, 0) 出發。
    回傳 (t, s)：t 是深度，s 是沿著斷面輪廓量的長度（從 y = 0 往上，磁磚用）。
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        tw = a / np.maximum(np.abs(dx), 1e-9)
        yw = oy + tw * dy
        e = c - oy
        q = dx * dx + dy * dy
        disc = dy * dy * e * e - q * (e * e - a * a)
        tc = (dy * e + np.sqrt(np.maximum(disc, 0))) / np.maximum(q, 1e-12)
    arch = yw > c
    t = np.where(arch, tc, tw)
    ang = np.arctan2(np.maximum(oy + t * dy - c, 0), np.abs(t * dx))      # 拱上的角度（0 在牆頂）
    return t, np.where(arch, c + a * ang, yw)


def tunnel(size, f=0.85, vanish=(0.5, 0.56), a=1.0, c=0.55, water=0.75, tile=0.16, rib=2.6, z_end=17.0, seed=0,
           palette=("#F4B6D6", "#F7C3DC", "#F3E3A8", "#B9D7E8", "#3F5F8F", "#05070C"), water_tint="#63C9B0", ripple=0.006):
    """
    貼磁磚的拱形水道，往遠處一段一段變色，底下是水（水面在相機下方 water 處，會倒映）。回傳 RGB 陣列的圖（RGBA）。
    tile＝磁磚邊長；rib＝每隔多遠有一道比較暗的拱；palette＝由近到遠的顏色；ripple＝水波的大小。
    """
    dx, dy = _rays(size, f, vanish)
    with np.errstate(divide="ignore", invalid="ignore"):
        t0, _ = tunnel_hit(dx, dy, 0.0, a, c)
        tf = np.where(dy < 0, water / np.maximum(-dy, 1e-9), np.inf)
    wet = tf < t0
    rx = ripple * np.sin(dy * 70 + 2.5 * np.sin(dx * 9)) * wet
    ry = ripple * 0.5 * np.sin(dy * 110 + 2 * np.sin(dx * 6 + 1)) * wet
    t, s = tunnel_hit(dx + rx, np.where(wet, -dy, dy) + ry, np.where(wet, -2 * water, 0.0), a, c)
    cols = np.array([rgb(h) for h in palette])
    u = np.clip(t / z_end, 0, 1) ** 0.8 * (len(cols) - 1)
    i = np.minimum(u.astype(int), len(cols) - 2)
    col = cols[i] * (1 - (u - i))[..., None] + cols[i + 1] * (u - i)[..., None]
    band = np.floor(t / rib) % 2
    col = col * (1 - 0.14 * band)[..., None]
    side = np.where(dx + rx < 0, 1.0, 0.88)[..., None]                    # 光從左邊來：右牆暗一點
    col = col * side
    lw = 0.035 * tile * (1 + 0.5 * t)                                     # 遠處線粗一點，免得斷掉
    gz, gs = np.abs((t / tile + 0.5) % 1 - 0.5) * tile, np.abs((s / tile + 0.5) % 1 - 0.5) * tile
    line = np.clip(1 - np.minimum(gz, gs) / lw, 0, 1) * np.clip(1.25 - t / (0.7 * z_end), 0, 1)
    col = col * (1 - 0.55 * line[..., None])
    col = np.where(wet[..., None], 0.62 * col + 0.38 * rgb(water_tint) * (0.55 + 0.45 * np.clip(1 - t / z_end, 0, 1))[..., None], col)
    return _img(col)


def corridor(size, f=0.85, vanish=(0.62, 0.46), left=1.5, right=0.75, floor=1.0, ceil=1.05, z_end=16.0, bay=3.2, seed=0,
             sky_top="#6F9FD6", sky_bottom="#F7C9A2", fog="#E9E2D6"):
    """
    水泥走廊：左牆整排開窗（每隔 bay 一根柱子），看得到傍晚的天空和雲海；地上長草。回傳 RGBA 圖。
    left、right、floor、ceil＝相機到四面的距離。
    """
    W, H = size
    dx, dy = _rays(size, f, vanish)
    inf = np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        ts = np.stack([np.where(dx < 0, left / np.maximum(-dx, 1e-9), inf), np.where(dx > 0, right / np.maximum(dx, 1e-9), inf),
                       np.where(dy < 0, floor / np.maximum(-dy, 1e-9), inf), np.where(dy > 0, ceil / np.maximum(dy, 1e-9), inf),
                       np.full(dx.shape, z_end)])
    which = ts.argmin(axis=0)
    t = ts.min(axis=0)
    X, Y = t * dx, t * dy
    con = concrete_tex(512, seed)
    sk = np.asarray(sky(size, sky_top, sky_bottom, 0.55, "#FBE9DC", seed + 1, base=4), float)[..., :3]
    lit = np.clip(-X / left, 0, 1)[..., None]
    window = (which == 0) & (Y > -0.45 * floor) & (Y < 0.72 * ceil) & (((t / bay) % 1) > 0.10)
    col = np.where(window[..., None], sk, _tex(con, t, Y, 0.35) * 0.62)                       # 左牆
    col = np.where((which == 1)[..., None], _tex(con, t, Y, 0.35) * 0.80, col)
    col = np.where((which == 2)[..., None], _tex(grass_tex(512, seed), X, t, 0.6) * (0.62 + 0.55 * lit), col)
    col = np.where((which == 3)[..., None], _tex(con, X, t, 0.30) * (0.50 + 0.30 * lit), col)
    col = np.where((which == 4)[..., None], rgb(fog), col)
    k = (np.clip(t / z_end, 0, 1) ** 1.6 * 0.85)[..., None] * (~window)[..., None]
    return _img(col * (1 - k) + rgb(fog) * k)


# ---------------------------------------------------------------- 物件
def eye(d=400, iris="#5B8FB0", look=(0.0, 0.0), lid=1.0, seed=0, pupil=0.42):
    """
    一隻眼睛（透明底，寬 d、高 0.62·d）：杏仁形的眼白、有放射紋的虹膜、瞳孔、亮點。
    look＝往哪裡看（−1..1）；lid＝張開多少（1 全開，0.3 瞇著）；seed 換虹膜的紋路。
    """
    W, H = int(d), max(2, int(d * 0.62))
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:H, 0:W] + 0.5
    X, Y = (x - W / 2) / (W / 2), (y - H / 2) / (W / 2)
    Yt = Y - 0.05 * X
    core = np.clip(1 - X * X, 0, 1)
    m = np.minimum(Yt + 0.50 * lid * core ** 0.75, 0.36 * lid * core ** 0.9 - Yt) * (W / 2)   # 到眼瞼的距離（像素）
    alpha = np.clip(m + 0.5, 0, 1) * (np.abs(X) < 1)
    col = rgb("#F3EFE9") * (0.74 + 0.26 * np.clip(m / (0.07 * W), 0, 1))[..., None]
    pink = np.clip((np.abs(X) - 0.70) / 0.28, 0, 1)[..., None] * 0.8
    col = col * (1 - pink) + rgb("#D98C84") * pink
    lx, ly, ri = 0.25 * look[0], 0.10 * look[1] - 0.03, 0.40
    r, th = np.hypot(X - lx, Yt - ly), np.arctan2(Yt - ly, X - lx)
    fib = sum(a * np.cos(k * th + p) for a, k, p in zip(rng.uniform(0.3, 1, 14), rng.integers(7, 60, 14), rng.uniform(0, 6.3, 14)))
    fib = fib / np.abs(fib).max()
    rr = r / ri
    tone = (0.80 + 0.22 * fib) * np.where(rr > 0.84, 0.50, 1.0) * (1 + 0.35 * np.exp(-((rr - 0.55) / 0.12) ** 2))
    ic = np.clip(rgb(iris) * tone[..., None], 0, 255)
    ic = np.where((rr < pupil)[..., None], rgb("#08080A"), ic)
    ai = np.clip((ri - r) * (W / 2) + 0.5, 0, 1)[..., None]
    col = col * (1 - ai) + ic * ai
    hl = np.clip((0.065 - np.hypot(X - lx + 0.13, Yt - ly + 0.13)) * (W / 2) + 0.5, 0, 1)[..., None]
    col = col * (1 - hl) + 255 * hl
    e = np.clip(1 - m / (0.016 * W), 0, 1)[..., None] * 0.75
    col = col * (1 - e) + rgb("#4A2E2A") * e
    return _img(col, alpha)


def house(w=600, color="#EC6FA6", trim="#F3F1EA", dark="#0A0A0A"):
    """粉紅色的小木屋（透明底，寬 w、高約 1.02·w）：三角屋頂、扇貝邊、一扇門、兩扇黑窗、閣樓小窗。"""
    s = 3
    W, H = int(w) * s, int(w * 1.02) * s
    planks = Image.new("RGBA", (W, H), _c(color))
    d = ImageDraw.Draw(planks)
    for x in range(0, W, max(4, int(0.035 * W))):
        d.line([(x, 0), (x, H)], fill=_c("#D85C93"), width=max(1, s))
    mask = Image.new("L", (W, H), 0)
    ImageDraw.Draw(mask).polygon([(0.5 * W, 0.03 * H), (0.985 * W, 0.53 * H), (0.965 * W, H), (0.035 * W, H), (0.015 * W, 0.53 * H)], fill=255)
    img = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    img.paste(planks, (0, 0), mask)
    d = ImageDraw.Draw(img)
    t, tc = int(0.014 * W), _c(trim)
    for xa, xb in ((0.5, 0.0), (0.5, 1.0)):
        for k in range(15):                                              # 屋簷的扇貝邊
            u = (k + 0.5) / 15
            px, py = (xa + (xb - xa) * u) * W, (0.03 + 0.50 * u) * H
            d.ellipse([px - 0.022 * W, py + 0.004 * H, px + 0.022 * W, py + 0.048 * H], fill=tc)
        d.line([(xa * W, 0.02 * H), (xb * W, 0.53 * H)], fill=tc, width=int(1.6 * t))
    for x in (0.035, 0.965):
        d.line([(x * W, 0.53 * H), (x * W, H)], fill=tc, width=int(1.5 * t))
    d.rectangle([0.39 * W, 0.53 * H, 0.61 * W, H], fill=tc)              # 門
    d.rectangle([0.41 * W, 0.55 * H, 0.59 * W, H], fill=_c(color))
    for y0, y1 in ((0.58, 0.74), (0.78, 0.97)):
        d.rounded_rectangle([0.435 * W, y0 * H, 0.565 * W, y1 * H], radius=int(0.03 * W), outline=tc, width=t // 2 + 1)
    for x0 in (0.12, 0.70):                                              # 兩扇窗
        d.rectangle([x0 * W, 0.66 * H, (x0 + 0.18) * W, 0.83 * H], fill=tc)
        d.rectangle([(x0 + 0.025) * W, 0.685 * H, (x0 + 0.155) * W, 0.805 * H], fill=_c(dark))
    d.rectangle([0.43 * W, 0.31 * H, 0.57 * W, 0.42 * H], fill=tc)       # 閣樓窗
    d.pieslice([0.45 * W, 0.275 * H, 0.55 * W, 0.395 * H], 0, 180, fill=_c(dark))
    return img.resize((W // s, H // s), Image.LANCZOS)


def door(h=400, color="#C8141E", swing=0.0, inside=None, frame="#7A0C12"):
    """
    一扇門（透明底）。swing = 0：關著，寬 0.46·h；swing > 0（到 1）：開著，門板往左甩開，門框裡是 inside（PIL 圖；None 是全黑）。
    """
    s = 3
    hh, w = int(h) * s, int(0.46 * h) * s
    dk, lt = _c(frame), tuple(int(v) for v in np.clip(rgb(color) * 1.25, 0, 255)) + (255,)

    def panels(d, quad):                                                 # quad: 左上、右上、右下、左下
        (ax, ay), (bx, by), (cx, cy), (ex, ey) = quad
        for u0, u1 in ((0.12, 0.46), (0.54, 0.88)):
            for v0, v1 in ((0.07, 0.46), (0.54, 0.93)):
                pts = []
                for u, v in ((u0, v0), (u1, v0), (u1, v1), (u0, v1)):
                    tx, ty = ax + (bx - ax) * u, ay + (by - ay) * u
                    bxx, byy = ex + (cx - ex) * u, ey + (cy - ey) * u
                    pts.append((tx + (bxx - tx) * v, ty + (byy - ty) * v))
                d.polygon(pts, outline=dk)
                d.line(pts[:2] + [pts[1]], fill=lt, width=s)

    if swing <= 0:
        img = Image.new("RGBA", (w, hh), _c(color))
        d = ImageDraw.Draw(img)
        d.rectangle([0, 0, w - 1, hh - 1], outline=dk, width=2 * s)
        panels(d, ((0, 0), (w, 0), (w, hh), (0, hh)))
        d.ellipse([0.84 * w, 0.50 * hh, 0.93 * w, 0.50 * hh + 0.09 * w], fill=_c("#E8C050"))
        return img.resize((w // s, hh // s), Image.LANCZOS)
    lw, sk = int(w * 0.80 * min(1.0, swing)), int(0.06 * hh * min(1.0, swing))
    img = Image.new("RGBA", (lw + w, hh + 2 * sk), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    t = int(0.035 * hh)
    d.rectangle([lw, sk, lw + w - 1, sk + hh - 1], fill=dk)
    ins = (inside.convert("RGBA") if inside is not None else Image.new("RGBA", (8, 8), "#000000")).resize((w - 2 * t, hh - t), Image.LANCZOS)
    img.paste(ins, (lw + t, sk + t))
    quad = ((0, 0), (lw, sk), (lw, sk + hh), (0, hh + 2 * sk))
    d.polygon(quad, fill=_c(color), outline=dk)
    panels(d, quad)
    d.ellipse([0.10 * lw, 0.52 * hh, 0.10 * lw + 0.07 * w, 0.52 * hh + 0.08 * w], fill=_c("#E8C050"))
    return img.resize((img.width // s, img.height // s), Image.LANCZOS)


def mushroom(d=500, cap="#D8402E", n_eyes=6, seed=0, iris="#1A1410"):
    """長眼睛的紅蘑菇（透明底，寬 d、高 1.3·d）：白色的柄、打了光的圓傘、白色碎點、傘上 n_eyes 隻眼睛。"""
    d = int(d)
    H = int(1.3 * d)
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:H, 0:d] + 0.5
    xs = (x - 0.5 * d) / (0.17 * d)                                      # 柄
    sa = np.clip((1 - np.abs(xs)) * 0.17 * d + 0.5, 0, 1) * (y > 0.5 * d)
    n = fbm((H, d), rng, 4, (8, 6))
    col = (rgb("#E8E6E0") * (0.96 - 0.38 * np.clip(xs, -1, 1) ** 2 - 0.10 * n)[..., None])
    alpha = sa
    X, Y = (x - 0.5 * d) / (0.5 * d), (y - 0.60 * d) / (0.56 * d)        # 傘
    r = np.hypot(X, Y)
    ca = np.clip((1 - r) * 0.5 * d + 0.5, 0, 1) * np.clip((0.63 * d - y) / 2 + 0.5, 0, 1)
    z = np.sqrt(np.clip(1 - r * r, 0, 1))
    lam = np.clip(-0.30 * X - 0.50 * Y + 0.75 * z, 0, 1)
    cc = rgb(cap) * (0.38 + 0.80 * lam + 0.10 * (n - 0.5))[..., None]
    spk = (rng.random((H, d)) < 0.035 * np.clip((Y + 0.30) / 0.30, 0, 1) ** 3)                 # 傘緣的白色碎點
    spk = ndimage.maximum_filter(spk, size=max(2, d // 110))[..., None]
    cc = np.where(spk, rgb("#F1EEE8") * (0.7 + 0.3 * lam)[..., None], cc)
    col = col * (1 - ca[..., None]) + np.clip(cc, 0, 255) * ca[..., None]
    alpha = np.maximum(alpha, ca)
    img = _img(col, alpha)
    placed, tries = [], 0
    while len(placed) < n_eyes and tries < 400:
        tries += 1
        ex, ey = rng.uniform(-0.72, 0.72), rng.uniform(-0.78, -0.10)
        size = rng.uniform(0.22, 0.44)
        if math.hypot(ex, ey) > 0.86 - 0.5 * size or any(math.hypot(ex - px, ey - py) < 0.55 * (size + ps) for px, py, ps in placed):
            continue
        placed.append((ex, ey, size))
        e = rotate(eye(int(size * d), iris, look=(-ex, 0.3), lid=rng.uniform(0.75, 1.0), seed=int(rng.integers(1 << 30)), pupil=0.6), rng.uniform(-12, 12))
        _put_clip(img, e, 0.5 * d + ex * 0.5 * d - e.width / 2, 0.60 * d + ey * 0.56 * d - e.height / 2)
    return img


def figure_star(h=600, cloak="#0B0B0D", head="#F4F4F4", seed=0):
    """披黑斗篷的人，頭是一顆白色的尖星，中間一隻小眼睛（透明底，寬 0.62·h）。"""
    s = 3
    W, H = int(0.62 * h) * s, int(h) * s
    rng = np.random.default_rng(seed)
    img = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    d.polygon([(0.38 * W, 0.22 * H), (0.62 * W, 0.22 * H), (0.76 * W, 0.50 * H), (0.84 * W, H), (0.16 * W, H), (0.24 * W, 0.50 * H)], fill=_c(cloak))
    d.ellipse([0.36 * W, 0.17 * H, 0.64 * W, 0.30 * H], fill=_c(cloak))
    for x in (0.33, 0.45, 0.58, 0.69):
        d.line([((x + 0.02) * W, 0.34 * H), (x * W + (x - 0.5) * 0.3 * W, H)], fill=_c("#1D1D22"), width=s)
    cx, cy, n = 0.5 * W, 0.15 * H, 8
    pts = []
    for k in range(2 * n):
        R = rng.uniform(0.085, 0.15) * H if k % 2 == 0 else 0.042 * H
        a = k * math.pi / n + 0.2
        pts.append((cx + R * math.sin(a), cy - R * math.cos(a)))
    d.polygon(pts, fill=_c(head))
    d.ellipse([cx - 0.026 * H, cy - 0.012 * H, cx + 0.026 * H, cy + 0.012 * H], outline=_c("#101010"), width=s)
    d.ellipse([cx - 0.008 * H, cy - 0.010 * H, cx + 0.008 * H, cy + 0.006 * H], fill=_c("#101010"))
    return img.resize((W // s, H // s), Image.LANCZOS)


def tv_figure(h=800, seed=0, tv="#F3A6C4", iris="#6F7F3A"):
    """電視頭的小孩（透明底，寬 0.5·h）：粉紅色映像管電視（雜訊畫面裡一隻眼睛）、蝴蝶結、開襟毛衣、裙子、襪套。"""
    s = 2
    W, H = int(0.5 * h) * s, int(h) * s
    rng = np.random.default_rng(seed)
    img = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    skin, lilac, pink, white = _c("#F1D2C2"), _c("#B9A3DD"), _c("#E58FB0"), _c("#F7F3F4")
    for x in (0.36, 0.56):                                               # 腿、襪套、鞋
        d.rectangle([x * W, 0.66 * H, (x + 0.09) * W, 0.86 * H], fill=skin)
        d.rounded_rectangle([(x - 0.03) * W, 0.80 * H, (x + 0.12) * W, 0.93 * H], radius=int(0.03 * W), fill=_c("#E4DAF4"))
        d.ellipse([(x - 0.05) * W, 0.915 * H, (x + 0.14) * W, 0.985 * H], fill=_c("#D98AA6"))
    d.polygon([(0.30 * W, 0.58 * H), (0.70 * W, 0.58 * H), (0.78 * W, 0.70 * H), (0.22 * W, 0.70 * H)], fill=pink)       # 裙子
    d.polygon([(0.30 * W, 0.30 * H), (0.70 * W, 0.30 * H), (0.76 * W, 0.61 * H), (0.24 * W, 0.61 * H)], fill=lilac)      # 毛衣
    for x0, x1 in ((0.13, 0.30), (0.70, 0.87)):
        d.rounded_rectangle([x0 * W, 0.31 * H, x1 * W, 0.63 * H], radius=int(0.07 * W), fill=lilac)
    d.polygon([(0.43 * W, 0.30 * H), (0.57 * W, 0.30 * H), (0.60 * W, 0.61 * H), (0.40 * W, 0.61 * H)], fill=white)      # 洋裝
    for sg in (-1, 1):
        d.polygon([(0.5 * W, 0.325 * H), ((0.5 + sg * 0.10) * W, 0.305 * H), ((0.5 + sg * 0.10) * W, 0.35 * H)], fill=pink)
    d.rounded_rectangle([0.14 * W, 0.03 * H, 0.86 * W, 0.29 * H], radius=int(0.08 * W), fill=_c(tv), outline=_c("#D77FA6"), width=2 * s)
    sx0, sy0, sx1, sy1 = int(0.22 * W), int(0.06 * H), int(0.78 * W), int(0.26 * H)
    cell = max(2, W // 110)
    noise = (rng.random(((sy1 - sy0) // cell + 1, (sx1 - sx0) // cell + 1)) < 0.5) * 235
    scr = Image.fromarray(noise.astype(np.uint8), "L").resize((sx1 - sx0, sy1 - sy0), Image.NEAREST).convert("RGBA")
    m = Image.new("L", scr.size, 0)
    ImageDraw.Draw(m).rounded_rectangle([0, 0, scr.width - 1, scr.height - 1], radius=int(0.07 * W), fill=255)
    img.paste(scr, (sx0, sy0), m)
    e = eye(int(0.50 * W), iris, seed=seed + 3)
    img.alpha_composite(e, (W // 2 - e.width // 2, (sy0 + sy1) // 2 - e.height // 2))
    for sg in (-1, 1):                                                   # 蝴蝶結
        bx = (0.5 + sg * 0.40) * W
        for dy in (0.10, 0.20):
            d.polygon([(bx, dy * H), (bx - 0.07 * W, (dy - 0.03) * H), (bx - 0.07 * W, (dy + 0.03) * H)], fill=_c("#F08DB4"))
            d.polygon([(bx, dy * H), (bx + 0.07 * W, (dy - 0.03) * H), (bx + 0.07 * W, (dy + 0.03) * H)], fill=_c("#F08DB4"))
    return img.resize((W // s, H // s), Image.LANCZOS)


def flower_eye(d=300, petal="#E0607A", n=13, seed=0, iris="#4A5A2C", stem=1.1):
    """花心是眼睛的花（透明底，寬 d、高 (1+stem)·d）。"""
    s = 3
    W, H = int(d) * s, int((1 + stem) * d) * s
    img = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    dr = ImageDraw.Draw(img)
    c = W / 2
    dr.line([(c, c), (c + 0.03 * W, H)], fill=_c("#3E8A2A"), width=int(0.035 * W))
    dr.ellipse([c, c + 0.75 * W, c + 0.32 * W, c + 0.90 * W], fill=_c("#4C9A32"))
    rng = np.random.default_rng(seed)
    for k in range(n):
        a = 2 * math.pi * k / n + rng.uniform(-0.06, 0.06)
        L, wd = rng.uniform(0.44, 0.50) * W, 0.11 * W
        ca, sa = math.cos(a), math.sin(a)
        pts = [(c + ca * (0.14 * W + L * (0.5 + 0.5 * math.cos(t))) - sa * wd * math.sin(t) * 0.5 * 2,
                c + sa * (0.14 * W + L * (0.5 + 0.5 * math.cos(t))) + ca * wd * math.sin(t) * 0.5 * 2) for t in np.linspace(0, 2 * math.pi, 24)]
        pts = [(c + (px - c) * 0.80, c + (py - c) * 0.80) for px, py in pts]
        dr.polygon(pts, fill=_c(petal), outline=_c("#B8405C"))
    dr.ellipse([c - 0.21 * W, c - 0.21 * W, c + 0.21 * W, c + 0.21 * W], fill=_c("#C9506C"))
    out = img.resize((W // s, H // s), Image.LANCZOS)
    e = eye(int(0.46 * d), iris, seed=seed + 5)
    out.alpha_composite(e, (out.width // 2 - e.width // 2, out.width // 2 - e.height // 2))
    return out


def rainbow(size, centre=(0.18, 1.15), radius=0.95, width=0.13, alpha=0.5):
    """一道彩虹（透明底的整層）。centre、radius、width 都以畫面高為單位（centre 的 x 以畫面寬為單位）。"""
    W, H = size
    y, x = np.mgrid[0:H, 0:W] + 0.5
    t = np.clip((np.hypot(x - centre[0] * W, y - centre[1] * H) / H - radius) / width + 0.5, 0, 1)
    cols = np.array([rgb(h) for h in ("#8A5CF0", "#4A8CF0", "#5CD070", "#F5E050", "#F5A040", "#F05050")])
    u = t * (len(cols) - 1)
    i = np.minimum(u.astype(int), len(cols) - 2)
    col = cols[i] * (1 - (u - i))[..., None] + cols[i + 1] * (u - i)[..., None]
    return _img(col, alpha * np.sin(math.pi * t) ** 0.7)


def mist(size, seed=0, band=(0.72, 1.0), color="#D9D2C2", strength=0.85):
    """一團一團的霧（透明底的整層），集中在畫面高的 band 範圍裡。"""
    W, H = size
    n = fbm((H, W), np.random.default_rng(seed), 5, (5, 5 * W / H))
    yy = (np.arange(H)[:, None] + 0.5) / H
    env = np.clip((yy - band[0]) / max(1e-6, (band[1] - band[0]) * 0.5), 0, 1) * np.clip((band[1] + 0.12 - yy) / 0.12, 0, 1)
    a = np.clip((n * env - 0.38) * 3.2, 0, 1) * strength
    col = rgb(color) * (0.85 + 0.15 * n)[..., None]
    return _img(col * np.ones((1, 1, 3)), a)


# ---------------------------------------------------------------- 字與後製
def ghost_text(text, size=90, font_name="hei", color="#D0242B", n=3, dx=-0.05, dy=0.10, fade=0.55, sx=1.0, sy=1.0):
    """重影字：本尊加 n 個往 (dx, dy)·size 方向錯開的殘影，一個比一個淡。"""
    m = word(text, size, font_name, sx=sx, sy=sy)
    ox, oy = abs(dx) * size * n, abs(dy) * size * n
    out = Image.new("RGBA", (int(m.width + ox) + 2, int(m.height + oy) + 2), (0, 0, 0, 0))
    for k in range(n, -1, -1):
        lay = Image.new("RGBA", m.size, _c(color))
        lay.putalpha(m.point(lambda v, a=fade ** k: int(v * a)))
        out.alpha_composite(lay, (int((ox if dx < 0 else 0) + dx * size * k), int((oy if dy < 0 else 0) + dy * size * k)))
    return out


def grain_layer(size, amount=0.16, seed=0, cell=1):
    """雜訊層（透明底的整層）：每個點隨機偏白或偏黑，透明度平均約 0.8·amount。cell＝雜訊顆粒的邊長（像素）。"""
    W, H = size
    v = np.random.default_rng(seed).normal(0, 1, (H // cell + 1, W // cell + 1))
    v = np.kron(v, np.ones((cell, cell)))[:H, :W] if cell > 1 else v[:H, :W]
    col = np.where(v[..., None] > 0, 255.0, 0.0) * np.ones((1, 1, 3))
    return _img(col, np.clip(np.abs(v) * amount, 0, 1))


def pillarbox(size, bar=0.05, color="#000000"):
    """左右兩條黑邊（各佔畫面寬的 bar）。"""
    W, H = size
    img = Image.new("RGBA", size, (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    d.rectangle([0, 0, int(bar * W), H], fill=_c(color))
    d.rectangle([W - int(bar * W), 0, W, H], fill=_c(color))
    return img


def degrade(img, scale=0.5, quality=28, blur=0.0):
    """弄髒：縮小到 scale 倍、用低品質 JPEG 壓一次、再放大回原來的大小。"""
    W, H = img.size
    small = img.convert("RGB").resize((max(8, int(W * scale)), max(8, int(H * scale))), Image.BILINEAR)
    buf = io.BytesIO()
    small.save(buf, "JPEG", quality=int(quality))
    out = Image.open(io.BytesIO(buf.getvalue())).convert("RGB").resize((W, H), Image.BICUBIC)
    return out.filter(ImageFilter.GaussianBlur(blur)) if blur else out


# ---------------------------------------------------------------- 模板
IRISES = ("#5B8FB0", "#8A4A22", "#B07A2A", "#4A6A3A", "#2A1A14", "#3F86C8", "#7A8A80")
LAYOUTS = ("random", "fixed")                                 # random：數量、大小、位置由 seed 決定；fixed：原來手排的構圖


def fresh_seed():
    """一個新的 seed（模板的 seed=None 時用；記在 k.meta["seed"]，傳回去就能重現那一張）。"""
    return int(np.random.SeedSequence().generate_state(1)[0] >> 1)


def _lrng(seed):
    return np.random.default_rng((int(seed), 1238))            # 擺放專用的亂數：和畫紋理用的 seed 分開


def _count(n, rng, lo, hi):
    """個數：None → lo..hi 裡隨機一個（lo = hi 時不抽亂數）；(a, b) → a..b 裡隨機一個；數字 → 就是它。"""
    if n is None:
        return int(lo) if lo == hi else int(rng.integers(lo, hi + 1))
    return int(rng.integers(n[0], n[1] + 1)) if isinstance(n, (tuple, list)) else int(n)


def scatter(rng, n, box=(0.05, 0.05, 0.95, 0.50), r=(0.05, 0.12), aspect=1.0, gap=1.0, avoid=(), tries=60, power=1.0):
    """
    在 box＝(x0, y0, x1, y1)（畫面比例座標）裡隨機擺 n 個圓，盡量不重疊。回傳 [(cx, cy, r), ...]（照擺的順序）。
      r       半徑（畫面高的倍數）：一個數，或 (最小, 最大)；power > 1 時小的比較多（r = 最小 + (最大 − 最小)·u^power）
      aspect  畫面寬／高（算距離用）
      gap     兩個圓心至少隔 gap·(r1 + r2)
      avoid   [(cx, cy, r), ...]：已經有東西、要避開的地方
    擠不下時不會少擺：試 tries 次都會碰到別人，就用離別人最遠的那一次。
    """
    x0, y0, x1, y1 = box
    out = []
    for _ in range(int(n)):
        ri = float(r) if np.isscalar(r) else float(r[0] + (r[1] - r[0]) * rng.random() ** power)
        best = None
        for _try in range(int(tries)):
            cx, cy = float(rng.uniform(x0, x1)), float(rng.uniform(y0, y1))
            slack = min([math.hypot((cx - qx) * aspect, cy - qy) - gap * (ri + qr) for qx, qy, qr in list(avoid) + out], default=1.0)
            if best is None or slack > best[0]:
                best = (slack, cx, cy)
            if slack > 0:
                break
        out.append((best[1], best[2], ri))
    return out


def _template(f):
    """模板共用：seed=None → 換一個新的 seed；檢查 layout；把模板名稱、seed、layout 記在 k.meta。"""
    sig = inspect.signature(f)

    @functools.wraps(f)
    def g(*args, **kw):
        b = sig.bind(*args, **kw)
        b.apply_defaults()
        if b.arguments["seed"] is None:
            b.arguments["seed"] = fresh_seed()
        if b.arguments["layout"] not in LAYOUTS:
            raise ValueError(f"layout 要是 {LAYOUTS} 其中之一，不是 {b.arguments['layout']!r}")
        k = f(*b.args, **b.kwargs)
        k.meta = dict(getattr(k, "meta", None) or {}, template=f.__name__[4:], seed=b.arguments["seed"], layout=b.arguments["layout"])
        return k
    return g


@_paletted
@_template
def tpl_watchers(size=(1440, 1440), seed=1, n_eyes=None, text=None, horizon=0.53, pal=None, layout="random"):
    """
    藍天、草地、一條彎路、粉紅色小屋；天上飄著大大小小的眼睛。text：畫面下方的一行紅色重影字（None 不放）。
    layout="random"（預設）：眼睛的數量（n_eyes=None 時 3–11 隻）、大小、位置、角度、張開多少，小屋的位置與大小、路怎麼彎，都由 seed 決定。
    layout="fixed"：原來手排的構圖（n_eyes=None 時 7 隻）。seed=None：每次都換一張。
    """
    W, H = size
    fixed = layout == "fixed"
    rng = np.random.default_rng(seed) if fixed else _lrng(seed)
    S = min(W, H * 1.2)
    bg = sky(size, "#3478D8", "#A9CDF2", 0.40, seed=seed)
    bg.alpha_composite(plane_tex(size, grass_tex(512, seed), horizon, 0.9, fade="#6DB83A", fade_z=30))
    k = Kitsch(bg)
    if fixed:
        hx, hw = 0.36, int(0.36 * S)
        k.full("path", path_layer(size, horizon, seed=seed))
    else:
        hx, hw = float(rng.uniform(0.20, 0.80)), int(rng.uniform(0.22, 0.42) * S)
        k.full("path", path_layer(size, horizon, x_far=hx, x_near=float(np.clip(hx + rng.uniform(-0.35, 0.35), 0.15, 0.85)),
                                  width=float(rng.uniform(0.30, 0.50)), wiggle=float(rng.uniform(0.03, 0.14)), seed=seed))
    hs = house(hw)
    k.put("house", hs, hx, horizon + 0.012 - hs.height / 2 / H)
    if fixed:
        spots = [(0.25, 0.11), (0.62, 0.10), (0.92, 0.21), (0.02, 0.24), (0.67, 0.33), (0.05, 0.42), (0.87, 0.44)]
        for i in range(_count(n_eyes, rng, 7, 7)):
            cx, cy = spots[i] if i < len(spots) else (rng.uniform(0.05, 0.95), rng.uniform(0.05, 0.45))
            e = eye(int(rng.uniform(0.19, 0.27) * S), IRISES[i % len(IRISES)], look=(0.36 - cx, 0.5), seed=seed * 10 + i)
            if rng.random() < 0.5:
                e = e.transpose(Image.FLIP_LEFT_RIGHT)
            k.put(f"eye{i}", e, cx, cy, deg=float(rng.uniform(-12, 12)))
    else:
        hh = hs.height / H
        pts = scatter(rng, _count(n_eyes, rng, 3, 11), (0.04, 0.05, 0.96, max(0.20, horizon - 0.05)), (0.42 * 0.08 * S / H, 0.42 * 0.30 * S / H),
                      W / H, avoid=[(hx, horizon - hh / 2, 0.42 * hh)], power=1.5)
        for i, (cx, cy, r) in enumerate(pts):
            e = eye(max(8, int(r * H / 0.42)), IRISES[int(rng.integers(len(IRISES)))], look=(float(np.clip(2 * (hx - cx), -1, 1)), 0.5),
                    lid=float(rng.uniform(0.55, 1.0)), seed=_s(rng))
            if rng.random() < 0.5:
                e = e.transpose(Image.FLIP_LEFT_RIGHT)
            k.put(f"eye{i}", e, cx, cy, deg=float(rng.uniform(-18, 18)))
    if text:
        k.put("text", ghost_text(text, 0.055 * H, "ming"), 0.62, 0.90)
    k.full("grain", grain_layer(size, 0.10, seed))
    return k


@_paletted
@_template
def tpl_corridor(size=(960, 1440), seed=2, text=None, pal=None, layout="random", n_figures=None):
    """
    水泥走廊，左邊整排開窗看得到傍晚的雲海，地上長草；走廊裡站著披黑斗篷、星星頭的人，腳邊有霧。
    layout="random"（預設）：人的數量（n_figures=None 時 1–4 個）、站得多遠、靠左靠右、多高，都由 seed 決定；圖層叫 "figure0"、"figure1"…（遠的在前）。
    layout="fixed"：原來的構圖，中間一個人（圖層 "figure"）。
    """
    W, H = size
    k = Kitsch(corridor(size, seed=seed))
    if layout == "fixed":
        k.put("figure", figure_star(int(0.40 * H), seed=seed), 0.56, 0.60)
    else:
        rng = _lrng(seed)
        meta = dict(horizon=0.46, vanish=0.62, lane=(-0.55, 0.28))
        figs = []
        for _ in range(_count(n_figures, rng, 1, 4)):
            cx, yb, s = place_ground(meta, size, float(rng.uniform(0.05, 0.95)), float(rng.uniform(0.0, 0.80)))
            fg = figure_star(max(8, int(rng.uniform(0.50, 0.68) * H * s)), seed=_s(rng))
            figs.append((yb, float(np.clip(cx, 0.12, 0.88)), fg))
        for i, (yb, cx, fg) in enumerate(sorted(figs, key=lambda t: t[0])):
            k.put(f"figure{i}", fg, cx, yb - fg.height / 2 / H)
    k.full("mist", mist(size, seed, band=(0.74, 1.0)))
    if text:
        k.put("text", style(word(text, 0.034 * H, "ming"), fill=pcol("#F4F0E6")), 0.5, 0.93)
    k.full("grain", grain_layer(size, 0.08, seed))
    return k


@_paletted
@_template
def tpl_mushroom(lines=("沒有東西收斂", "醒醒", "全部都是反例", "你不是良定義的"), size=(1440, 1440), seed=3, rows=None, horizon=0.56, pal=None, layout="random"):
    """
    黑底、棋盤地板通到遠處一扇紅門，兩邊各一排長眼睛的紅蘑菇；幾行紅色重影字。
    layout="random"（預設）：排數（rows=None 時 2–5 排）、每朵的大小、離中線多遠、傘上幾隻眼睛（1–7）、遠處偶爾缺一朵、門的大小、字的位置與大小，都由 seed 決定。
    layout="fixed"：原來的構圖（rows=None 時 4 排，左右對稱）。圖層叫 "mush_L0"（左邊最近）、"mush_R2"…
    """
    W, H = size
    fixed = layout == "fixed"
    rng = np.random.default_rng(seed) if fixed else _lrng(seed)
    k = Kitsch(Image.new("RGBA", size, pcol("#0B0B0C")))
    k.full("floor", checker_floor(size, horizon, tile=0.42, fade="#0B0B0C", fade_z=16.0))
    if fixed:
        k.put("door", door(int(0.11 * H)), 0.5, horizon - 0.035)
        for j in range(_count(rows, rng, 4, 4) - 1, -1, -1):                 # 遠的先放
            sc = 0.50 ** j
            d = int(0.50 * min(W, H) * sc)
            for sg, nm in ((-1, "L"), (1, "R")):
                m = mushroom(d, n_eyes=6 if j < 2 else 3, seed=seed * 100 + j * 2 + (sg > 0))
                k.put(f"mush_{nm}{j}", m, 0.5 + sg * 0.415 * sc ** 0.8, horizon + 0.38 * sc - m.height / 2 / H)
        for i, (txt, cx, cy) in enumerate(zip(lines, (0.38, 0.66, 0.36, 0.70), (0.10, 0.29, 0.69, 0.84))):
            k.put(f"text{i}", ghost_text(txt, 0.046 * H, "hei", sx=0.95), cx + rng.uniform(-0.02, 0.02), cy)
    else:
        dr = door(int(rng.uniform(0.08, 0.15) * H))
        k.put("door", dr, 0.5, horizon + 0.02 - dr.height / 2 / H)
        for j in range(_count(rows, rng, 2, 5) - 1, -1, -1):
            for sg, nm in ((-1, "L"), (1, "R")):
                sc = 0.50 ** (j + rng.uniform(-0.25, 0.25))
                d = max(8, int(rng.uniform(0.38, 0.58) * min(W, H) * sc))
                ne, sd, off = int(rng.integers(1, 8)), _s(rng), rng.uniform(0.36, 0.47)
                if j > 0 and rng.random() < 0.15:                            # 遠處偶爾缺一朵（最近的一排一定有）
                    continue
                m = mushroom(d, n_eyes=ne, seed=sd)
                k.put(f"mush_{nm}{j}", m, 0.5 + sg * off * sc ** 0.8, horizon + 0.38 * sc - m.height / 2 / H)
        for i, txt in enumerate(lines):
            im = ghost_text(txt, rng.uniform(0.036, 0.056) * H, "hei", sx=float(rng.uniform(0.85, 1.15)))
            half = min(0.48, im.width / 2 / W + 0.02)
            k.put(f"text{i}", im, float(rng.uniform(half, 1 - half)), 0.07 + 0.84 * (i + rng.uniform(0.15, 0.85)) / len(lines))
    k.full("grain", grain_layer(size, 0.14, seed))
    return k


@_paletted
@_template
def tpl_dream(size=(1620, 1080), seed=4, text=None, horizon=0.60, pal=None, layout="random", n_eyes=None, n_flowers=None):
    """
    粉紫色的天空、彩虹、雲裡淡淡的眼睛；草地上一條小路，站著電視頭的小孩；旁邊飄著一扇開著的紅門（門裡是棋盤地），前景幾朵眼睛花。
    layout="random"（預設）：雲裡眼睛的數量（n_eyes=None 時 4–10 隻）、大小、位置，花的數量（n_flowers=None 時 2–6 朵）、大小、遠近，
    小孩站在哪裡、多高，門飄在哪裡、多大，彩虹與小路的走向，都由 seed 決定。layout="fixed"：原來的構圖（7 隻眼睛、3 朵花）。
    """
    W, H = size
    fixed = layout == "fixed"
    rng = np.random.default_rng(seed) if fixed else _lrng(seed)
    bg = sky(size, "#9A8FE0", "#F6B8D8", 0.55, "#FFD9EC", seed, base=3, soft=0.16)
    bg.alpha_composite(plane_tex(size, grass_tex(512, seed, "#3A8A2A", "#93D44A"), horizon, 0.9, fade="#7CC24A", fade_z=30))
    k = Kitsch(bg)
    if fixed:
        bow = ((0.14, 1.20), 1.00)
        spots = ((0.06, 0.09, 0.13), (0.60, 0.13, 0.09), (0.90, 0.10, 0.15), (0.05, 0.42, 0.11), (0.25, 0.47, 0.09), (0.91, 0.45, 0.12), (0.33, 0.27, 0.04))
        spots = [(cx, cy, d, seed + i) for i, (cx, cy, d) in enumerate(spots[:_count(n_eyes, rng, 7, 7)])]
        path = dict(x_far=0.70, x_near=0.42, width=0.34, wiggle=0.06)
        dh, dx, dy, ch, chx, chy = 0.36, 0.71, 0.30, 0.74, 0.49, 0.52
    else:
        bow = ((float(rng.uniform(0.05, 0.95)), 1.20), float(rng.uniform(0.85, 1.08)))
        pts = scatter(rng, _count(n_eyes, rng, 4, 10), (0.03, 0.05, 0.97, max(0.20, horizon - 0.10)), (0.42 * 0.035 * W / H, 0.42 * 0.17 * W / H),
                      W / H, power=1.6)
        spots = [(cx, cy, r * H / 0.42 / W, _s(rng)) for cx, cy, r in pts]
        ch, chx = float(rng.uniform(0.56, 0.78)), float(rng.uniform(0.26, 0.74))
        chy = float(rng.uniform(0.87, 0.95)) - ch / 2
        path = dict(x_far=float(rng.uniform(0.25, 0.80)), x_near=float(np.clip(chx - 0.07, 0.10, 0.80)), width=float(rng.uniform(0.28, 0.40)),
                    wiggle=float(rng.uniform(0.03, 0.10)))
        dh, dy = float(rng.uniform(0.24, 0.42)), float(rng.uniform(0.20, 0.36))
        dx = float(np.clip(chx + rng.choice([-1, 1]) * rng.uniform(0.20, 0.45), 0.10, 0.90))
        if abs(dx - chx) < 0.18:                                             # 夾到邊上太靠近小孩：放到另一邊
            dx = float(np.clip(2 * chx - dx, 0.10, 0.90))
    k.full("rainbow", rainbow(size, bow[0], bow[1], 0.12, 0.50))
    eyes = Image.new("RGBA", size, (0, 0, 0, 0))
    for cx, cy, d, sd in spots:
        e = eye(max(8, int(d * W)), "#6A4A4A", seed=sd, lid=float(rng.uniform(0.6, 1.0))).filter(ImageFilter.GaussianBlur(0.0012 * W))
        e.putalpha(e.getchannel("A").point(lambda v: int(v * 0.55)))
        _put_clip(eyes, e, cx * W - e.width / 2, cy * H - e.height / 2)
    k.full("sky_eyes", eyes)
    k.full("path", path_layer(size, horizon, seed=seed, c1="#9A7450", c2="#C9A77C", **path))
    inside = sky((300, 600), "#7A4A9A", "#F09AB0", 0.4, "#F8C0D0", seed)
    inside.alpha_composite(checker_floor((300, 600), 0.62, tile=0.5, c1="#F2E8EE", c2="#3A2A4A"))
    k.put("door", door(int(dh * H), swing=0.9, inside=inside), dx, dy)
    k.put("child", tv_figure(int(ch * H), seed), chx, chy)
    if fixed:
        for i, (cx, cy, d) in enumerate(((0.10, 0.74, 0.16), (0.23, 0.52, 0.06), (0.86, 0.80, 0.17))[:_count(n_flowers, rng, 3, 3)]):
            fl = flower_eye(int(d * W), seed=seed + i)
            k.put(f"flower{i}", fl, cx, cy - 0.25 * d * W / H + fl.height / 2 / H)
    else:
        fls = []
        for _ in range(_count(n_flowers, rng, 2, 6)):
            t = float(rng.random())                                          # 0 遠（小、靠近地平線）… 1 近（大、根部在畫面外）
            d = (0.045 + 0.13 * t) * float(rng.uniform(0.85, 1.15))
            for _try in range(20):
                cx = float(rng.uniform(0.04, 0.96))
                if abs(cx - chx) > 0.12 + 0.5 * d:                           # 不要擋在小孩前面
                    break
            fls.append((horizon + 0.07 + (1.20 - horizon - 0.07) * t ** 1.2, cx, d, _s(rng)))
        for i, (yb, cx, d, sd) in enumerate(sorted(fls)):                    # 遠的先放
            fl = flower_eye(max(8, int(d * W)), seed=sd)
            k.put(f"flower{i}", fl, cx, yb - fl.height / 2 / H)
    if text:
        k.put("text", ghost_text(text, 0.05 * H, "kai", "#C81E5A"), 0.5, 0.92)
    k.full("grain", grain_layer(size, 0.12, seed))
    return k


@_paletted
@_template
def tpl_stairs(text="要不要吃塊餅乾？ :)", size=(1440, 1080), seed=5, horizon=0.67, pal=None, layout="random", n_chairs=None):
    """
    藍天白雲、一片平平的草地；天上飄著木椅，一道樓梯彎彎地通到天上；一行紅色襯線字；雜訊很重，左右有黑邊。
    layout="random"（預設）：椅子的數量（n_chairs=None 時 1–3 張）、位置、遠近、大小、轉向，樓梯從哪裡起、往哪邊彎、幾階、多寬，字放在哪裡，都由 seed 決定；
    椅子的圖層叫 "chair0"、"chair1"…（遠的在前）。layout="fixed"：原來的構圖，一張椅子（圖層 "chair"）。
    """
    W, H = size
    bg = sky(size, "#2C62C8", "#7FA8E8", 0.50, seed=seed, base=2, soft=0.22)
    bg.alpha_composite(plane_tex(size, grass_tex(512, seed, "#1E6A1A", "#58B03A"), horizon, 0.7, fade="#3F9A2E", fade_z=14))
    k = Kitsch(bg)
    im = style(word(text, 0.045 * H, "ming"), fill=pcol("#E0101A"))
    if layout == "fixed":
        k.full("stairs", render_boxes(size, stairs_boxes(), f=1.0, centre=(0.5, 0.5)))
        k.full("chair", render_boxes(size, chair_boxes(origin=(-2.35, -0.75, 5.6), yaw=0.55, scale=1.25), f=1.0, centre=(0.5, 0.5)))
        k.put("text", im, 0.66, 0.225)
    else:
        rng = _lrng(seed)
        sx = float(rng.uniform(-1.5, 1.5))                                   # 樓梯從左邊或右邊起，往中間彎
        turn = (-1.0 if sx > 0 else 1.0) * float(rng.uniform(0.02, 0.07))
        k.full("stairs", render_boxes(size, stairs_boxes(n=int(rng.integers(22, 37)), start=(sx, -1.25, float(rng.uniform(2.6, 3.6))),
                                                         width=float(rng.uniform(1.5, 2.3)), run=float(rng.uniform(0.55, 0.70)),
                                                         rise=float(rng.uniform(0.17, 0.23)), yaw0=float(rng.uniform(-0.2, 0.2)), turn=turn)))
        chairs = []
        spots = scatter(rng, _count(n_chairs, rng, 1, 3), (0.14, 0.14, 0.86, max(0.25, horizon - 0.12)), 0.14, W / H) or [(0.5, 2.0, 0.0)]
        for cx, cy, _ in spots if spots[0][1] < 1.5 else []:
            z, sc = float(rng.uniform(4.5, 8.5)), float(rng.uniform(0.9, 1.6))
            chairs.append((z, chair_boxes(origin=((cx - 0.5) * W / H * z, (0.5 - cy) * z - 0.58 * sc, z), yaw=float(rng.uniform(-1.2, 1.2)), scale=sc)))
        for i, (z, boxes) in enumerate(sorted(chairs, key=lambda t: -t[0])):  # 遠的先放
            k.full(f"chair{i}", render_boxes(size, boxes))
        half = min(0.44, im.width / 2 / W + 0.06)                            # 左右各有 5% 的黑邊
        cands = [(float(rng.uniform(half, 1 - half)), float(rng.uniform(0.10, 0.45))) for _ in range(24)]
        tx, ty = max(cands, key=lambda c: min(math.hypot((c[0] - q[0]) * W / H, c[1] - q[1]) for q in spots))   # 字離椅子越遠越好
        k.put("text", im, tx, ty)
    k.full("grain", grain_layer(size, 0.30, seed))
    k.full("bars", pillarbox(size, 0.05))
    return k


@_paletted
@_template
def tpl_pool(lines=("我們會再見面的", "在某個可積的日子……"), size=(1200, 1440), seed=6, pal=None, layout="random"):
    """
    粉紅色磁磚的拱形水道，一段一段往深處變黃、變藍、變黑，底下的水倒映著牆；下方幾行打字機似的字。
    這張沒有物件。layout="random"（預設）：從哪裡看進去（消失點）、拱多高、水多深、磁磚多大、暗拱隔多遠、字放在哪裡，都由 seed 決定。
    layout="fixed"：原來的構圖。
    """
    W, H = size
    if layout == "fixed":
        k = Kitsch(tunnel(size, seed=seed))
        tx, ty = [0.60] * len(lines), 0.885
    else:
        rng = _lrng(seed)
        k = Kitsch(tunnel(size, vanish=(0.5 + float(rng.uniform(-0.09, 0.09)), 0.56 + float(rng.uniform(-0.06, 0.04))), c=float(rng.uniform(0.40, 0.72)),
                          water=float(rng.uniform(0.55, 0.95)), tile=float(rng.uniform(0.13, 0.21)), rib=float(rng.uniform(2.0, 3.4)), seed=seed))
        x0 = float(rng.uniform(0.40, 0.62))
        tx, ty = [x0 + float(rng.uniform(-0.04, 0.04)) for _ in lines], float(rng.uniform(0.78, 0.885))
    for i, txt in enumerate(lines):
        im = style(word(txt, 0.036 * H, "kai", gap=0.18), fill=pcol("#16202A"))
        k.put(f"line{i}", im, float(np.clip(tx[i], im.width / 2 / W + 0.02, 1 - im.width / 2 / W - 0.02)) if layout != "fixed" else tx[i], ty + 0.055 * i)
    k.full("grain", grain_layer(size, 0.07, seed))
    return k


TEMPLATES = {"watchers": tpl_watchers, "corridor": tpl_corridor, "mushroom": tpl_mushroom, "dream": tpl_dream, "stairs": tpl_stairs, "pool": tpl_pool}


# ---------------------------------------------------------------- 美術風格：低解析度背景、粗糙的去背、小畫家的字、詭異的文本
def lowres(img, factor=0.3, mode="blur", colors=0):
    """
    低解析度：縮到 factor 倍再放大回原來的大小。
    mode="blur"：糊的（像被放大的小照片）；"pixel"：一格一格的。colors > 0 時再減成那麼多種顏色（舊 GIF 的樣子）。
    """
    W, H = img.size
    small = img.convert("RGBA").resize((max(4, int(W * factor)), max(4, int(H * factor))), Image.BILINEAR)
    if colors:
        a = small.getchannel("A")
        small = small.convert("RGB").quantize(int(colors)).convert("RGBA")
        small.putalpha(a)
    return small.resize((W, H), Image.BILINEAR if mode == "blur" else Image.NEAREST)


def rough_pad(fringe):
    """rough_cutout 在四周多留的邊（像素）。"""
    return int(fringe * 2 + 4)


def rough_cutout(img, seed=0, fringe=4, fringe_color="#FFFFFF", jag=0.6, pixel=1.0, chop=0):
    """
    粗糙的去背：像用套索隨手圈出來的。回傳的圖四周比原圖多 rough_pad(fringe) 像素，透明度只有 0 和 255（沒有柔邊）。
      fringe        邊緣留下多寬的「原來的背景」（像素）；fringe_color 是那圈的顏色（None：不留，只把邊緣咬掉）
      jag           邊緣不整齊的程度（0 整齊，1 很亂：有的地方多留一塊，有的地方咬進物件裡）
      pixel         < 1 時先縮小再用最近點放大（物件比背景還粗）
      chop          切掉幾個角（直線一刀）
    """
    rng = np.random.default_rng(seed)
    pad = rough_pad(fringe)
    a = np.pad(np.asarray(img.convert("RGBA"), float), ((pad, pad), (pad, pad), (0, 0)))
    A = a[..., 3] > 127
    H, W = A.shape
    sd = ndimage.distance_transform_edt(~A) - ndimage.distance_transform_edt(A)      # 到邊緣的距離：外面正、裡面負
    cell = max(2, int(2.5 * max(fringe, 1)))
    n = np.kron(rng.uniform(-1, 1, (H // cell + 2, W // cell + 2)), np.ones((cell, cell)))[:H, :W]
    keep = sd < max(fringe, 1) * (0.5 + 1.6 * jag * n)
    if fringe_color is None:
        keep &= A
    for _ in range(int(chop)):                                           # 一刀切掉一個角
        cx, cy = rng.integers(0, 2, 2)
        ys, xs = np.where(A)                                             # 從物件外框的角落量
        x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
        lx, ly = rng.uniform(0.35, 0.6) * (x1 - x0 + 1), rng.uniform(0.35, 0.6) * (y1 - y0 + 1)
        y, x = np.mgrid[0:H, 0:W]
        keep &= (np.where(cx, x1 - x, x - x0) / lx + np.where(cy, y1 - y, y - y0) / ly) > 1
    col = np.where(A[..., None], a[..., :3], rgb(fringe_color or "#000000"))
    out = _img(col, keep.astype(float))
    if pixel < 1:
        out = out.resize((max(2, int(W * pixel)), max(2, int(H * pixel))), Image.NEAREST).resize((W, H), Image.NEAREST)
    return out


PAINT_COLORS = ("#FF0000", "#000000", "#FFFF00", "#0000FF", "#FFFFFF", "#00FF00", "#FF00FF")            # 小畫家調色盤上的純色
PAINT_FONTS = {"cjk": ("mingliu.ttc", "kaiu.ttf", "msjh.ttc", "simsun.ttc"),                        # 系統預設的那幾種字型
               "latin": ("times.ttf", "timesbd.ttf", "arial.ttf", "comic.ttf", "cour.ttf", "tahoma.ttf")}


def paint_font(text, rng=None):
    """替這段字挑一個「系統預設字型」：有中文就從 PAINT_FONTS["cjk"] 挑，否則從 "latin" 挑；只挑這台電腦有的。"""
    cjk = any(ord(ch) > 0x2E80 for ch in text)
    have = [f for f in PAINT_FONTS["cjk" if cjk else "latin"] if (_SYS / f).exists()]
    if not have:
        return "hei" if cjk else "black"
    return have[int(rng.integers(len(have)))] if rng is not None else have[0]


def paint_text(text, size=60, font_name=None, color="#FF0000", box=None, sx=1.0, sy=1.0, aa=False, seed=None):
    """
    小畫家的字：系統預設字型、純色、沒有反鋸齒（aa=False），拉長壓扁用最近點（字的邊緣變成階梯）。
    box：字後面一塊不透明的底色（小畫家的「不透明」文字方塊）；None 就沒有。font_name＝None 時用 paint_font 挑（seed 決定挑哪個）。
    """
    fn = font_name or paint_font(text, np.random.default_rng(seed) if seed is not None else None)
    m = word(text, size, fn)
    if not aa:
        m = m.point(lambda v: 255 if v >= 110 else 0)
    if sx != 1.0 or sy != 1.0:
        m = m.resize((max(1, round(m.width * sx)), max(1, round(m.height * sy))), Image.LANCZOS if aa else Image.NEAREST)
    pad = int(0.16 * size) if box else 0
    out = Image.new("RGBA", (m.width + 2 * pad, m.height + 2 * pad), _c(box) if box else (0, 0, 0, 0))
    lay = Image.new("RGBA", m.size, _c(color))
    lay.putalpha(m)
    out.alpha_composite(lay, (pad, pad))
    return out


def scribble(d=300, kind="circle", color="#FF0000", width=None, seed=0):
    """用滑鼠隨手畫的記號（d×d，沒有反鋸齒）。kind："circle" 沒對準的圈、"arrow" 箭頭、"cross" 叉、"line" 抖抖的底線。"""
    rng = np.random.default_rng(seed)
    d = int(d)
    w = int(width or max(2, d // 40))
    img = Image.new("RGBA", (d, d), (0, 0, 0, 0))
    dr = ImageDraw.Draw(img)
    dr.fontmode = "1"

    def stroke(p, q, n=24, wob=0.02):
        t = np.linspace(0, 1, n)
        off = ndimage.gaussian_filter1d(rng.normal(0, wob * d, n), 3)
        nx, ny = -(q[1] - p[1]), q[0] - p[0]
        L = max(1e-9, math.hypot(nx, ny))
        return [(p[0] + (q[0] - p[0]) * a + nx / L * o, p[1] + (q[1] - p[1]) * a + ny / L * o) for a, o in zip(t, off)]

    def draw(pts):
        dr.line(pts, fill=_c(color), width=w)
        for x, y in pts:
            dr.ellipse([x - w / 2, y - w / 2, x + w / 2, y + w / 2], fill=_c(color))

    if kind == "circle":
        th = np.linspace(0.3, 0.3 + 2 * math.pi * 1.10, 60)
        r = 0.40 * d * (1 + ndimage.gaussian_filter1d(rng.normal(0, 0.10, 60), 5)) * np.linspace(1.0, 0.90, 60)
        draw([(d / 2 + rr * math.cos(a) * 1.05, d / 2 + rr * math.sin(a) * 0.9) for rr, a in zip(r, th)])
    elif kind == "arrow":
        p, q = (0.12 * d, 0.20 * d), (0.84 * d, 0.80 * d)
        draw(stroke(p, q))
        draw(stroke(q, (0.58 * d, 0.76 * d), 6, 0.0))
        draw(stroke(q, (0.80 * d, 0.52 * d), 6, 0.0))
    elif kind == "cross":
        draw(stroke((0.15 * d, 0.15 * d), (0.85 * d, 0.85 * d)))
        draw(stroke((0.85 * d, 0.12 * d), (0.13 * d, 0.88 * d)))
    elif kind == "line":
        draw(stroke((0.05 * d, 0.5 * d), (0.95 * d, 0.55 * d), 30, 0.03))
    else:
        raise KeyError(kind)
    a = img.getchannel("A").point(lambda v: 255 if v > 0 else 0)
    img.putalpha(a)
    return img


WEIRD_TEXTS = {                                                          # 詭異的文本（都是自己寫的）；分類見 README
    "system": ("此頁面已不存在", "你的工作階段已過期", "連線中斷。你還在嗎？", "記憶體不足，無法載入昨天", "請勿關閉你的眼睛", "找不到 出口.exe", "儲存失敗：沒有你這個使用者"),
    "kind": ("要不要吃塊餅乾？ :)", "歡迎回家", "我們一直在等你", "別擔心，這裡很安全", "你看起來很累，坐一下吧", "門沒有鎖喔 :)"),
    "ask": ("你記得這裡嗎？", "你上次醒著是什麼時候？", "你確定你來過嗎", "現在幾點了？", "誰在幫你拍照？"),
    "order": ("不要回頭", "往前走", "請留在原地", "別看它們", "把門關上"),
    "deny": ("沒有東西是真的", "這不是你的房子", "這裡沒有人", "你不在這裡", "今天不是今天"),
    "math": ("沒有東西收斂", "全部都是反例", "你不是良定義的", "這個集合包含它自己", "極限不存在，但我們存在", "請選一個元素（你不能）", "在某個可積的日子再見"),
    "en": ("you have been here before", "it is always 3 pm here", "do you remember?", "nobody lives here", "EXIT ->"),
}


WEIRD_MUSIC_PROMPTS = {                                                  # 給音樂生成工具的提示詞（純音樂、無人聲）；當基本資產用，不一定要用
    "music_box": "Slow detuned music box melody in a major key, played back on a warped cassette, heavy tape wow and flutter, soft tape hiss, "
                 "long empty pauses between phrases, distant room reverb, nostalgic but slightly wrong, 60 BPM, lo-fi, no drums, no vocals, instrumental",
    "pool_hall": "Liminal space ambient, muffled mall muzak heard from another room, slowed 80s electric piano chords, huge wet reverb like an empty "
                 "indoor swimming pool, faint water drips, low fluorescent light hum, dreamy and hollow, vaporwave slowed 30 percent, no drums, no vocals, instrumental",
    "radio_3pm": "Old public-domain style easy listening waltz from a 1950s radio, small string section and vibraphone, played through a tiny AM radio "
                 "speaker, bandwidth-limited, crackle and static, pitch slowly drifting flat, cheerful melody that feels unsettling, 3/4 time, 72 BPM, no vocals, instrumental",
    "checker_void": "Dark ambient drone, deep sub-bass hum, slow pulsing heartbeat-like thump at 50 BPM, reversed piano notes, distant metallic scrapes, "
                    "whispering wind, tension that never resolves, analog horror soundtrack, VHS noise, no melody, no vocals, instrumental",
    "dream_lullaby": "Dreamcore lullaby, soft glockenspiel and toy piano, warm analog synth pad, children's TV show theme slowed down and pitched down, "
                     "gentle tape saturation, CRT television static bursts between phrases, sweet and eerie at the same time, 66 BPM, lo-fi, no vocals, instrumental",
}


def pick_text(rng, kind=None):
    """從 WEIRD_TEXTS 抽一句。kind＝分類名稱（None：隨機分類）。"""
    kinds = sorted(WEIRD_TEXTS)
    pool = WEIRD_TEXTS[kind or kinds[int(rng.integers(len(kinds)))]]
    return pool[int(rng.integers(len(pool)))]


LOOKS = ("clean", "lowres", "jpeg", "gif", "crt", "photo")


def apply_look(img, look="jpeg", seed=0):
    """
    整張圖最後的「髒法」（回傳 RGB 圖）：
      clean 不動；lowres 縮小放大；jpeg 很重的 JPEG 壓縮方塊；gif 40 色加大顆像素；crt 掃描線加紅藍錯位；photo 偏暖、暗角、微糊（翻拍的舊照片）
    """
    im = img.convert("RGB")
    if look == "clean":
        return im
    if look == "lowres":
        return degrade(im, 0.35, 55)
    if look == "jpeg":
        return degrade(im, 0.5, 10)
    if look == "gif":
        return lowres(im, 0.4, "pixel", colors=40).convert("RGB")
    a = np.asarray(degrade(im, 0.6, 50), float)
    H, W = a.shape[:2]
    if look == "crt":
        s = max(1, W // 400)
        a = np.dstack([np.roll(a[..., 0], -s, axis=1), a[..., 1], np.roll(a[..., 2], s, axis=1)])
        a[::3] *= 0.70
        return Image.fromarray(a.clip(0, 255).astype(np.uint8), "RGB")
    if look == "photo":
        y, x = np.mgrid[0:H, 0:W]
        vig = 1 - 0.55 * np.clip(np.hypot((x - W / 2) / W, (y - H / 2) / H) * 1.5 - 0.35, 0, 1) ** 1.5
        a = (a * np.array([1.04, 0.97, 0.88]) + np.array([14, 6, 10])) * vig[..., None]
        return Image.fromarray(a.clip(0, 255).astype(np.uint8), "RGB").filter(ImageFilter.GaussianBlur(max(0.6, W / 1600)))
    raise KeyError(look)


@_paletted
def roughen(k, seed=0, bg_res=0.35, rough=0.6, skip=("grain", "bars", "floor", "path", "rainbow", "mist", "stairs"), pal=None):
    """
    把一張現成的 Kitsch（例如六個模板）套上怪核的美術風格：背景變低解析度、每個物件變成粗糙的去背。回傳新的 Kitsch。
    skip：不處理的圖層名稱（開頭符合就算）；整張畫面大小的圖層也不處理。
    """
    rng = np.random.default_rng(seed)
    out = Kitsch(lowres(k.bg, bg_res) if bg_res < 1 else k.bg)
    for name, im, x, y in k.layers:
        if im.size == k.size or name.startswith(tuple(skip)) or name.startswith(("text", "line")):
            out.layers.append((name, im, x, y))
            continue
        fr = max(1, int(0.02 * min(im.size) * rough * 2))
        cut = rough_cutout(im, int(rng.integers(1 << 30)), fr, [None, "#FFFFFF", "#FFFFFF", "#BFD8F0"][int(rng.integers(4))], rough,
                           float(rng.choice([1.0, 0.6, 0.45])), int(rng.integers(0, 2)))
        out.layers.append((name, cut, x - rough_pad(fr), y - rough_pad(fr)))
    return out


# ---------------------------------------------------------------- 混搭：場景 × 物件 × 字 × 髒法
def _scene_meadow(size, seed):
    bg = sky(size, "#3478D8", "#A9CDF2", 0.40, seed=seed)
    bg.alpha_composite(plane_tex(size, grass_tex(512, seed), 0.58, 0.9, fade="#6DB83A", fade_z=30))
    return bg, dict(horizon=0.58, vanish=0.5, lane=None)


def _scene_pastel(size, seed):
    bg = sky(size, "#9A8FE0", "#F6B8D8", 0.55, "#FFD9EC", seed, base=3, soft=0.16)
    bg.alpha_composite(plane_tex(size, grass_tex(512, seed, "#3A8A2A", "#93D44A"), 0.60, 0.9, fade="#7CC24A", fade_z=30))
    return bg, dict(horizon=0.60, vanish=0.5, lane=None)


def _scene_dusk(size, seed):
    bg = sky(size, "#2A2658", "#F08A5A", 0.45, "#F7B8A0", seed, base=3, soft=0.2)
    bg.alpha_composite(checker_floor(size, 0.62, tile=0.5, c1="#E8C8B0", c2="#3A2A4A", fade="#B06A60", fade_z=22))
    return bg, dict(horizon=0.62, vanish=0.5, lane=None)


def _scene_void(size, seed):
    bg = Image.new("RGBA", size, pcol("#0B0B0C"))
    bg.alpha_composite(checker_floor(size, 0.56, tile=0.42, fade="#0B0B0C", fade_z=16.0))
    return bg, dict(horizon=0.56, vanish=0.5, lane=None)


def _scene_clouds(size, seed):
    return sky(size, "#2C62C8", "#9CC0F0", 0.55, seed=seed, base=2, soft=0.2), dict(horizon=None, vanish=0.5, lane=None)


def _scene_corridor(size, seed):
    return corridor(size, seed=seed), dict(horizon=0.46, vanish=0.62, lane=(-0.55, 0.28))


def _scene_pool(size, seed):
    return tunnel(size, seed=seed), dict(horizon=0.56, vanish=0.5, lane=(-0.42, 0.42))


SCENES = {"meadow": _scene_meadow, "pastel": _scene_pastel, "dusk": _scene_dusk, "void": _scene_void, "clouds": _scene_clouds,
          "corridor": _scene_corridor, "pool": _scene_pool}       # 名稱 → f(size, seed) → (背景圖, {horizon, vanish, lane})


def place_ground(meta, size, lat=0.5, depth=0.0):
    """
    物件站在地上的位置。lat：左右（0..1）；depth：遠近（0 最近，1 到地平線）。回傳 (中心 x, 腳底 y, 大小倍數)，x、y 是畫面寬高的倍數。
    meta 的 lane＝(左, 右)：最近處能站的範圍（離消失點多遠，畫面高的倍數）；None 表示整個畫面寬。
    """
    W, H = size
    s = 0.12 + 0.88 * (1 - depth) ** 1.6
    yb = meta["horizon"] + (0.98 - meta["horizon"]) * s
    if meta.get("lane"):
        lo, hi = meta["lane"]
        return meta["vanish"] + (lo + lat * (hi - lo)) * H * s / W, yb, s
    return 0.06 + 0.88 * lat, yb, s


def chair(h=300, yaw=0.55, wood="#A8672E"):
    """一張木椅（透明底，高 h）。"""
    S = int(h * 2)
    im = render_boxes((S, S), chair_boxes((0, -0.6, 3.4), yaw, 1.0, wood), f=1.0)
    im = im.crop(im.getbbox())
    return im.resize((max(1, int(im.width * h / im.height)), int(h)), Image.LANCZOS)


def window(h=300, seed=0, frame="#F3F1EA", top="#0A1030", bottom="#30407A"):
    """飄在空中的一扇窗（透明底，寬 0.8·h）：白窗框、十字窗格，窗裡是另一個時間的天空。"""
    h = int(h)
    w = int(0.8 * h)
    img = sky((w, h), top, bottom, 0.3, "#8090C0", seed, base=2).convert("RGBA")
    d = ImageDraw.Draw(img)
    t = max(2, h // 22)
    d.ellipse([0.62 * w, 0.12 * h, 0.62 * w + 0.16 * w, 0.12 * h + 0.16 * w], fill=_c("#F4F0D0"))
    d.rectangle([0, 0, w - 1, h - 1], outline=_c(frame), width=t)
    d.line([(w / 2, 0), (w / 2, h)], fill=_c(frame), width=t)
    d.line([(0, h / 2), (w, h / 2)], fill=_c(frame), width=t)
    return img


def exit_sign(h=120, text="出口"):
    """綠底白字的出口燈（透明底，高 h）。"""
    m = paint_text(text, int(0.62 * h), color="#FFFFFF")
    img = Image.new("RGBA", (m.width + int(0.5 * h), int(h)), _c("#0A8A3A"))
    ImageDraw.Draw(img).rectangle([0, 0, img.width - 1, img.height - 1], outline=_c("#D8F0D8"), width=max(2, int(h) // 16))
    img.alpha_composite(m, ((img.width - m.width) // 2, (img.height - m.height) // 2))
    return img


def tv(h=240, seed=0):
    """只有電視（tv_figure 的頭；透明底，高約 h）。"""
    f = tv_figure(int(h / 0.29), seed)
    return f.crop((0, 0, f.width, int(0.30 * f.height)))


def _door_inside(rng):
    ins = sky((300, 600), "#7A4A9A", "#F09AB0", 0.4, "#F8C0D0", int(rng.integers(1 << 30)))
    ins.alpha_composite(checker_floor((300, 600), 0.62, tile=0.5, c1="#F2E8EE", c2="#3A2A4A"))
    return ins


def _s(rng):
    return int(rng.integers(1 << 30))


PROPS = {                                                    # 名稱 → (f(高度像素, rng) → 圖, 預設放哪裡 "float"／"stand", 高度佔畫面高的比例)
    "eye": (lambda h, r: eye(int(h / 0.62), IRISES[int(r.integers(len(IRISES)))], (r.uniform(-1, 1), r.uniform(-1, 1)), r.uniform(0.6, 1.0), _s(r)), "float", 0.15),
    "house": (lambda h, r: house(int(h / 1.02)), "stand", 0.50),
    "door": (lambda h, r: door(int(h)), "stand", 0.36),
    "door_open": (lambda h, r: door(int(h / 1.12), swing=0.9, inside=_door_inside(r)), "float", 0.38),
    "mushroom": (lambda h, r: mushroom(int(h / 1.3), n_eyes=int(r.integers(3, 7)), seed=_s(r)), "stand", 0.50),
    "figure": (lambda h, r: figure_star(int(h), seed=_s(r)), "stand", 0.46),
    "child": (lambda h, r: tv_figure(int(h), _s(r)), "stand", 0.58),
    "flower": (lambda h, r: flower_eye(int(h / 2.1), seed=_s(r)), "stand", 0.30),
    "chair": (lambda h, r: chair(int(h), yaw=r.uniform(-0.8, 0.8)), "float", 0.28),
    "window": (lambda h, r: window(int(h), _s(r)), "float", 0.28),
    "exit_sign": (lambda h, r: exit_sign(int(h)), "float", 0.09),
    "tv": (lambda h, r: tv(int(h), _s(r)), "float", 0.22),
}


@_paletted
def compose(scene="meadow", props=(("eye", 5), ("house", 1)), text=None, size=(1440, 1080), seed=0, bg_res=0.35, rough=0.6,
            stairs=False, marks=0, grain=0.12, pal=None):
    """
    混搭：一個場景＋任意幾種物件＋幾行字，照怪核的美術風格拼起來。回傳 Kitsch（.meta 裡有場景資料與每個物件放在哪）。
      scene   SCENES 的名稱
      props   每一項是 "名稱"、("名稱", 個數)，或 dict(name=, n=, where="float"／"stand", x=, y=, depth=, scale=)。
              個數可以寫範圍 ("eye", (3, 8))：3 到 8 個裡由 seed 隨機決定（1.238.0）。沒給 x、y、depth 的物件，位置與大小本來就由 seed 隨機決定。
              "stand" 的物件站在地上（depth 遠近、x 左右，都是 0..1），遠的小、近的大，由遠到近疊；"float" 的飄在天上。
              沒有地面的場景（clouds）全部都用飄的。
      text    None 不放；整數 n：從 WEIRD_TEXTS 抽 n 句；字串或一串字串：就用那些。每行用 paint_text 隨機挑字型、顏色、拉伸，偶爾用重影字。
      bg_res  背景的解析度倍數（0.35：先縮到 35% 再放大；1 不處理）
      rough   去背粗糙的程度（0 不處理，1 很粗）
      stairs  加一道通到天上的樓梯；marks：加幾個隨手畫的紅圈／箭頭；grain：雜訊量（0 不加）
      pal     調色盤（寫法見 as_pal；None＝目前的，沒有就是原色）
    同一個 seed 每次結果相同。圖層名稱是 "eye0"、"house0"、"text0"、"mark0"、"stairs"、"grain"。
    """
    W, H = size
    rng = np.random.default_rng(seed)
    bg, meta = SCENES[scene](size, seed)
    k = Kitsch(lowres(bg, bg_res) if bg_res < 1 else bg)
    k.meta = dict(meta, scene=scene, placed={})
    if stairs:
        k.full("stairs", render_boxes(size, stairs_boxes()))
    floats, stands, count = [], [], {}
    for p in props:
        d = {"name": p} if isinstance(p, str) else ({"name": p[0], "n": p[1]} if isinstance(p, (tuple, list)) else dict(p))
        maker, where, rel = PROPS[d["name"]]
        where = "float" if meta["horizon"] is None else d.get("where", where)
        cnt = d.get("n", 1)
        for _ in range(int(rng.integers(cnt[0], cnt[1] + 1)) if isinstance(cnt, (tuple, list)) else int(cnt)):
            i = count.get(d["name"], 0)
            count[d["name"]] = i + 1
            name = f"{d['name']}{i}"
            if where == "stand":
                cx, yb, s = place_ground(meta, size, d.get("x", rng.uniform(0, 1)), d.get("depth", rng.uniform(0, 0.55)))
                im = maker(max(8, rel * H * s * d.get("scale", 1.0)), rng)
                stands.append((yb, name, im, cx, yb - im.height / 2 / H, 0.0))
            else:
                im = maker(max(8, rel * H * d.get("scale", 1.0) * rng.uniform(0.75, 1.15)), rng)
                ymax = max(0.25, (meta["horizon"] if meta["horizon"] is not None else 0.95) - 0.10)
                for _try in range(30):                                    # 盡量不要疊在別的飄浮物上
                    cx, cy = rng.uniform(0.06, 0.94), rng.uniform(0.07, ymax)
                    if all(math.hypot((cx - q[3]) * W / H, cy - q[4]) > 0.20 for q in floats):
                        break
                floats.append((0, name, im, d.get("x", cx), d.get("y", cy), float(rng.uniform(-10, 10))))
    for _, name, im, cx, cy, deg in floats + sorted(stands, key=lambda t: t[0]):
        if rough > 0:
            fr = max(1, int(0.02 * min(im.size) * rough * 2))
            im = rough_cutout(im, _s(rng), fr, [None, "#FFFFFF", "#FFFFFF", "#BFD8F0"][int(rng.integers(4))], rough,
                              float(rng.choice([1.0, 0.6, 0.45])), int(rng.integers(0, 2)))
        k.put(name, im, cx, cy, deg)
        k.meta["placed"][name] = (cx, cy)
    for i in range(int(marks)):
        kind = ("circle", "arrow", "cross", "line")[int(rng.integers(4))]
        k.put(f"mark{i}", scribble(int(rng.uniform(0.14, 0.26) * H), kind, PAINT_COLORS[int(rng.integers(2))], seed=_s(rng)), rng.uniform(0.15, 0.85), rng.uniform(0.15, 0.85))
    lines = [] if text is None else ([pick_text(rng) for _ in range(text)] if isinstance(text, int) else ([text] if isinstance(text, str) else list(text)))
    for i, txt in enumerate(lines):
        sz = rng.uniform(0.045, 0.080) * H
        if rng.random() < 0.2:
            im = ghost_text(txt, sz, "hei")
        else:
            col = PAINT_COLORS[int(rng.integers(len(PAINT_COLORS)))]
            box = (("#FFFFFF" if col != "#FFFFFF" else "#000000") if rng.random() < 0.3 else None)
            im = paint_text(txt, sz, None, col, box, float(rng.choice([1.0, 1.0, 1.5, 0.8])), float(rng.choice([1.0, 1.0, 1.6])), seed=_s(rng))
        cx = float(np.clip(rng.uniform(0.2, 0.8), im.width / 2 / W + 0.02, 1 - im.width / 2 / W - 0.02)) if im.width < 0.96 * W else 0.5
        k.put(f"text{i}", im, cx, 0.10 + 0.82 * (i + rng.uniform(0.15, 0.85)) / len(lines))
    if grain:
        k.full("grain", grain_layer(size, grain, seed))
    return k


def mix(seed=0, size=(1440, 1080), pal=None):
    """隨機混搭一張：場景、兩三種物件、一到三句話都由 seed 決定。回傳 Kitsch；配方在 .meta["recipe"]（可以直接丟回 compose）。"""
    rng = np.random.default_rng(seed)
    scene = sorted(SCENES)[int(rng.integers(len(SCENES)))]
    names = [str(n) for n in rng.choice(sorted(PROPS), size=int(rng.integers(2, 4)), replace=False)]
    many = {"eye": (3, 8), "mushroom": (2, 5), "flower": (2, 5), "chair": (1, 3), "door": (1, 3), "window": (1, 3)}
    props = [(n, int(rng.integers(*many[n])) if n in many else 1) for n in names]
    recipe = dict(scene=scene, props=props, text=int(rng.integers(1, 4)), size=size, seed=seed,
                  stairs=bool(scene in ("meadow", "pastel", "clouds", "dusk") and rng.random() < 0.25), marks=int(rng.integers(0, 2)))
    if pal is not None:
        recipe["pal"] = pal
    k = compose(**recipe)
    k.meta["recipe"] = recipe
    return k


# ---------------------------------------------------------------- 自我測試
def check():
    rng = np.random.default_rng(0)
    n = fbm((60, 90), rng)
    assert n.shape == (60, 90) and n.min() == 0.0 and abs(n.max() - 1.0) < 1e-12
    # 地平面：畫面最底下一列的深度 = cam_h·f/(1 − horizon)；消失點正下方 u = 0；地平線以上不是地面
    u, z, mask = floor_uv((200, 100), horizon=0.5, cam_h=1.0, f=1.0)
    assert abs(z[99, 0] - 1 / 0.495) < 1e-9 and abs(u[99, 99] + u[99, 100]) < 1e-12 and not mask[:50].any() and mask[50:].all()
    cf = np.asarray(checker_floor((200, 100), 0.5, tile=0.5))
    assert cf[10, 100, 3] == 0 and cf[99, 100, 3] == 255 and {int(cf[98, 60, 0]) > 128, int(cf[98, 85, 0]) > 128} == {True, False}
    assert 100 < cf[51, 100, 0] < 150                                      # 遠處混成兩色的平均
    assert np.asarray(plane_tex((80, 60), grass_tex(64)))[59, 40, 1] > 100 and sky((80, 60)).size == (80, 60)
    p = np.asarray(path_layer((200, 200)))[..., 3]
    assert p[:100].max() == 0 and (p[199] > 128).sum() > 2 * (p[130] > 128).sum() > 0     # 路越近越寬
    # 長方體：z = 5 處邊長 1 的正方體，正面寬 f·H/4.5 像素；面的明暗不同
    b = np.asarray(render_boxes((200, 200), [((0, 0, 5), (1, 1, 1), 0.0, "#FFFFFF")], f=1.0))
    xs = np.where(b[100, :, 3] > 127)[0]
    assert abs((xs.max() - xs.min() + 1) - 200 / 4.5) <= 1.5
    b2 = np.asarray(render_boxes((200, 200), [((1.5, -1.0, 5), (1, 1, 1), 0.4, "#FFFFFF")]))
    assert len({int(v) for v in b2[b2[..., 3] == 255][:, 0]}) >= 3
    st = stairs_boxes(n=10, rise=0.2)
    assert len(st) == 10 and abs(st[9][0][1] - st[0][0][1] - 1.8) < 1e-12 and len(chair_boxes()) == 12
    # 水道：正前方最遠（黑），兩側是牆（亮）；水面在下半；拱頂的點離拱心剛好是半徑
    t, s = tunnel_hit(np.array([0.5, 0.0, 0.3]), np.array([0.0, 2.0, 1.0]), 0.0, 1.0, 0.6)
    assert abs(t[0] - 2.0) < 1e-12 and abs(t[1] * 2.0 - 1.6) < 1e-12 and abs(math.hypot(0.3 * t[2], t[2] - 0.6) - 1.0) < 1e-9
    tn = np.asarray(tunnel((120, 144))).astype(int)
    assert tn[int(0.56 * 144), 60, :3].sum() < 120 and tn[40, 4, :3].sum() > 400 and tn[140, 60, 1] > tn[140, 60, 0] - 40
    co = np.asarray(corridor((96, 144))).astype(int)
    assert co.shape == (144, 96, 4) and co[140, 30, 1] > co[140, 30, 2]     # 地上是草（綠）
    # 眼睛：中心是瞳孔、角落透明、瞇眼比較矮、虹膜的顏色
    e = np.asarray(eye(200, "#3050C0")).astype(int)
    assert e.shape == (124, 200, 4) and e[0, 0, 3] == 0 and e[60, 100, :3].sum() < 60 and e[60, 100, 3] == 255
    assert e[62, 128, 2] > e[62, 128, 0] and e[62, 170, :3].sum() > 500
    assert (np.asarray(eye(200, lid=0.4))[..., 3] > 127).sum() < 0.6 * (e[..., 3] > 127).sum()
    # 其他物件：大小、透明底
    for im, sz in ((house(120), (120, 122)), (door(100), (46, 100)), (mushroom(100), (100, 130)), (figure_star(100), (62, 100)),
                   (tv_figure(120), (60, 120)), (flower_eye(60), (60, 126))):
        assert im.size == sz and np.asarray(im)[..., 3].max() == 255, (im.size, sz)
    assert np.asarray(house(120))[2, 2, 3] == 0 and door(100, swing=1.0).width > door(100).width
    assert np.asarray(rainbow((100, 80)))[..., 3].max() > 100 and np.asarray(mist((100, 80)))[:40, :, 3].max() == 0
    # 字與後製
    g0, g3 = ghost_text("AB", 60, "impact", n=0), ghost_text("AB", 60, "impact", n=3, dx=-0.05, dy=0.1)
    assert g3.width == g0.width + 9 and g3.height == g0.height + 18
    gr = np.asarray(grain_layer((200, 200), 0.16))[..., 3] / 255
    assert abs(gr.mean() - 0.16 * 0.798) < 0.01
    pb = np.asarray(pillarbox((100, 40), 0.1))[..., 3]
    assert pb[20, 5] == 255 and pb[20, 50] == 0 and pb[20, 95] == 255
    assert degrade(Image.new("RGB", (64, 48), "#808080")).size == (64, 48)
    # 美術風格：低解析度、粗糙去背（透明度只有 0／255、多留一圈底色、大小多 2·pad）、小畫家的字（沒有反鋸齒）、記號、文本、髒法
    src = Image.fromarray((rng.random((60, 80, 3)) * 255).astype(np.uint8), "RGB")
    lo = lowres(src, 0.25)
    assert lo.size == (80, 60) and np.asarray(lo.convert("RGB"), float).std() < 0.6 * np.asarray(src, float).std()
    assert len(lowres(src, 0.5, "pixel", colors=8).convert("RGB").getcolors(10000)) <= 8
    disc = Image.new("RGBA", (100, 100), (0, 0, 0, 0))
    ImageDraw.Draw(disc).ellipse([10, 10, 89, 89], fill=(200, 30, 30, 255))
    rc = np.asarray(rough_cutout(disc, 1, fringe=4, fringe_color="#FFFFFF", jag=0.6))
    assert rc.shape[:2] == (100 + 2 * rough_pad(4), 100 + 2 * rough_pad(4)) and set(np.unique(rc[..., 3])) == {0, 255}
    assert ((rc[..., :3].sum(axis=2) == 765) & (rc[..., 3] == 255)).sum() > 50 and tuple(rc[62, 62, :3]) == (200, 30, 30)
    rn = np.asarray(rough_cutout(disc, 1, fringe=4, fringe_color=None, jag=0.6))
    assert 0 < (rn[..., 3] == 255).sum() < (np.asarray(disc)[..., 3] == 255).sum()
    assert (np.asarray(rough_cutout(disc, 1, chop=1))[..., 3] == 255).sum() < (rc[..., 3] == 255).sum()
    pt = paint_text("EXIT", 60, "arial.ttf", "#FF0000")
    assert set(np.unique(np.asarray(pt)[..., 3])) == {0, 255}
    pb2 = paint_text("EXIT", 60, "arial.ttf", "#000000", box="#FFFFFF", sx=1.5)
    assert np.asarray(pb2)[0, 0, 3] == 255 and pb2.width > 1.4 * pt.width
    assert paint_font("abc") in PAINT_FONTS["latin"] + ("black",) and paint_font("中文") in PAINT_FONTS["cjk"] + ("hei",)
    for kind in ("circle", "arrow", "cross", "line"):
        sc = np.asarray(scribble(120, kind))
        assert sc.shape == (120, 120, 4) and set(np.unique(sc[..., 3])) == {0, 255}
    assert len(WEIRD_MUSIC_PROMPTS) == 5 and all("no vocals" in v for v in WEIRD_MUSIC_PROMPTS.values())
    assert pick_text(rng, "math") in WEIRD_TEXTS["math"] and pick_text(rng) in sum(WEIRD_TEXTS.values(), ()) and len(WEIRD_TEXTS) == 7
    for look in LOOKS:
        assert apply_look(src, look).size == (80, 60)
    assert np.asarray(apply_look(Image.new("RGB", (90, 60), "#808080"), "crt"))[0, 40, 0] < np.asarray(apply_look(Image.new("RGB", (90, 60), "#808080"), "crt"))[1, 40, 0]
    # 混搭：站在地上的物件越遠越小、越靠近地平線；同一個 seed 結果相同；沒有地面的場景全部用飄的
    meta = dict(horizon=0.5, vanish=0.5, lane=None)
    (x0, y0, s0), (x1, y1, s1) = place_ground(meta, (200, 100), 0.5, 0.0), place_ground(meta, (200, 100), 0.5, 1.0)
    assert abs(y0 - 0.98) < 1e-12 and abs(s0 - 1) < 1e-12 and abs(s1 - 0.12) < 1e-12 and 0.5 < y1 < y0
    xl, _, _ = place_ground(dict(horizon=0.5, vanish=0.6, lane=(-0.4, 0.2)), (200, 100), 0.0, 1.0)
    assert abs(xl - (0.6 - 0.4 * 100 * 0.12 / 200)) < 1e-12
    for nm, (mk, where, rel) in PROPS.items():
        im = mk(60, np.random.default_rng(1))
        assert where in ("float", "stand") and im.mode == "RGBA" and abs(im.height - 60) <= 8, (nm, im.size)
    c1 = compose("void", [("mushroom", 2), "door", ("eye", 3)], text=["不要回頭"], size=(240, 180), seed=3, marks=1)
    c2 = compose("void", [("mushroom", 2), "door", ("eye", 3)], text=["不要回頭"], size=(240, 180), seed=3, marks=1)
    assert c1.names() == ["eye0", "eye1", "eye2"] + [n for n in c1.names() if n[:3] in ("mus", "doo")] + ["mark0", "text0", "grain"]
    assert np.array_equal(np.asarray(c1.flatten()), np.asarray(c2.flatten())) and c1.meta["scene"] == "void" and len(c1.meta["placed"]) == 6
    cl = compose("clouds", [("house", 1)], size=(160, 120), seed=1, stairs=True)
    assert cl.names()[0] == "stairs" and cl.meta["placed"]["house0"][1] < 0.86
    assert set(SCENES) == {"meadow", "pastel", "dusk", "void", "clouds", "corridor", "pool"}
    for sd in range(4):
        m = mix(sd, (200, 150))
        assert m.flatten().size == (200, 150) and m.meta["recipe"]["scene"] in SCENES
        assert np.array_equal(np.asarray(compose(**m.meta["recipe"]).flatten()), np.asarray(m.flatten()))
    rk = roughen(tpl_watchers(size=(180, 180)), 1)
    assert rk.names() == tpl_watchers(size=(180, 180)).names() and rk.flatten().size == (180, 180)
    # 模板：小尺寸各跑一次
    small = {"watchers": (180, 180), "corridor": (120, 180), "mushroom": (180, 180), "dream": (240, 160), "stairs": (200, 150), "pool": (150, 180)}
    for name, tpl in TEMPLATES.items():
        k = tpl(size=small[name])
        assert k.size == small[name] and k.flatten().size == small[name] and "grain" in k.names(), name
    # 調色盤：OKLab 來回、角色判斷、沒有調色盤時原樣、只換幾個角色、基準色對到指定色、明暗順序留著、with 巢狀、各種寫法、六個模板與混搭都吃 pal
    for h in ("#2F6FD0", "#FFFFFF", "#000000", "#EC6FA6", "#86CF3C", "#0A0A0A"):
        assert unlab(lab(h)) == h, h
    for h, ref in (("#FF0000", (0.6280, 0.2249, 0.1258)), ("#00FF00", (0.8664, -0.2339, 0.1795)), ("#0000FF", (0.4520, -0.0324, -0.3115)), ("#FFFFFF", (1, 0, 0))):
        assert np.abs(lab(h) - ref).max() < 6e-4, (h, lab(h))                                                # Ottosson 公布的 OKLab 參考值
    assert unlab((0.7, 0.4, 0.0))[1:3] == "FF" and abs(lab(unlab((0.7, 0.4, 0.0)))[0] - 0.7) < 0.01          # 裝不下的顏色：明度不動、彩度縮小
    assert [role_of(h) for h in ("#3478D8", "#2A7A1C", "#C8141E", "#EC6FA6", "#F4F4F4", "#A8672E", "#F7C9A2", "#9A8FE0", "#63C9B0", "#F5E050")] == \
        ["sky", "grass", "red", "pink", "grey", "earth", "orange", "violet", "teal", "yellow"]
    assert current_palette() is None and pcol("#3478D8") == "#3478D8" and as_pal(None) is None
    p = as_pal(dict(sky="#200030"))
    assert set(p) == {"sky", "haze", "cloud"} and p.col("#2F6FD0") == "#200030" and p.col("#2A7A1C") == "#2A7A1C" and p.col("#FFFFFF") == "#FFFFFF"
    assert lab(p.col("#A9CDF2"))[0] > lab(p.col("#2F6FD0"))[0] + 0.2
    nt = as_pal("night")
    assert set(nt) == set(ROLE_ANCHORS) and all(nt.col(ROLE_ANCHORS[r]) == WEIRD_PALS["night"][r] for r in HUE_ROLES + GREY_ROLES)
    assert nt.col("#FFFFFF", "cloud") == WEIRD_PALS["night"]["cloud"] and nt.col("#000000") == "#000000"
    assert lab(nt.col("#2A7A1C"))[0] < lab(nt.col("#4CA82C"))[0] < lab(nt.col("#86CF3C"))[0]                  # 深草、草、淺草的順序不變
    with use_palette("night"):
        assert current_palette().name == "night" and pcol("#4CA82C") == WEIRD_PALS["night"]["grass"]
        with use_palette(None):
            assert current_palette().name == "night"
        with use_palette("original"):
            assert current_palette() is None and pcol("#4CA82C") == "#4CA82C"
        assert current_palette().name == "night"
    assert current_palette() is None
    ap = as_pal(dict(bg=("#111313", "#060707"), c=["#3D8E74", "#D78055", "#A882E0", "#5489BA"], ink="#ECE7DC", name="T"))
    assert set(ap) == set(ROLE_ANCHORS) and ap.name == "T" and (ap["sky"], ap["haze"], ap["dark"], ap["light"]) == ("#060707", "#111313", "#060707", "#ECE7DC")
    assert ap["grass"] == "#3D8E74" and ap["red"] == "#D78055" and len({ap[r] for r in HUE_ROLES}) == len(HUE_ROLES)     # 重複用的顏色有調亮調暗
    lp = as_pal(["#FF0000", "#00FF00", "#0000FF", "#FFFFFF", "#000000"])
    assert (lp["red"], lp["grass"], lp["sky"], lp["light"], lp["dark"]) == ("#FF0000", "#00FF00", "#0000FF", "#FFFFFF", "#000000")
    assert len(WEIRD_PALS) == 8 and all(set(v) == set(ROLE_ANCHORS) for v in WEIRD_PALS.values()) and palette_card("mint", 280, 20).size == (280, 20)
    small = {"watchers": (180, 180), "corridor": (120, 180), "mushroom": (180, 180), "dream": (240, 160), "stairs": (200, 150), "pool": (150, 180)}
    for name, tpl in TEMPLATES.items():
        a0 = np.asarray(tpl(size=small[name]).flatten()).astype(int)
        a1, a2 = (np.asarray(tpl(size=small[name], pal="sepia").flatten()).astype(int) for _ in range(2))
        assert np.array_equal(a1, a2) and np.abs(a1 - a0).mean() > 8 and np.array_equal(a0, np.asarray(tpl(size=small[name]).flatten())), name
        assert a1[..., 2].mean() < a1[..., 0].mean() - 10, name                                               # sepia：偏黃褐（藍比紅少）
    mv = mix(1, (200, 150), pal="vapor")
    assert mv.meta["recipe"]["pal"] == "vapor" and np.array_equal(np.asarray(compose(**mv.meta["recipe"]).flatten()), np.asarray(mv.flatten()))
    assert not np.array_equal(np.asarray(mv.flatten()), np.asarray(mix(1, (200, 150)).flatten())) and "pal" not in mix(1, (200, 150)).meta["recipe"]
    fw = tpl_watchers(size=(180, 180), layout="fixed")
    assert {"house", "path", "eye0", "eye6"} <= set(fw.names()) and "eye7" not in fw.names() and fw.meta == dict(template="watchers", seed=1, layout="fixed")
    assert {"door", "floor", "mush_L0", "mush_R3", "text3"} <= set(tpl_mushroom(size=(180, 180), layout="fixed").names())
    assert "figure" in tpl_corridor(size=(120, 180), layout="fixed").names() and "chair" in tpl_stairs(size=(200, 150), layout="fixed").names()
    # 隨機擺放：scatter（個數、在範圍裡、擠得下時不重疊、避開指定的地方、同一個亂數結果相同）；模板的數量、位置由 seed 決定
    pts = scatter(np.random.default_rng(5), 6, (0.1, 0.1, 0.9, 0.5), (0.03, 0.06), 1.5, avoid=[(0.5, 0.3, 0.1)])
    assert len(pts) == 6 and all(0.1 <= x <= 0.9 and 0.1 <= y <= 0.5 and 0.03 <= r <= 0.06 for x, y, r in pts)
    assert all(math.hypot((a[0] - b[0]) * 1.5, a[1] - b[1]) > a[2] + b[2] for i, a in enumerate(pts) for b in pts[:i] + [(0.5, 0.3, 0.1)])
    assert pts == scatter(np.random.default_rng(5), 6, (0.1, 0.1, 0.9, 0.5), (0.03, 0.06), 1.5, avoid=[(0.5, 0.3, 0.1)])
    assert len(scatter(np.random.default_rng(1), 40, (0.4, 0.4, 0.6, 0.6), 0.1)) == 40                        # 擠不下也不會少
    assert _count(None, rng, 4, 4) == 4 and _count(3, rng, 0, 9) == 3 and all(2 <= _count((2, 5), rng, 0, 9) <= 5 for _ in range(20))
    eyes_of = lambda kk: sum(nm.startswith("eye") for nm in kk.names())                                       # noqa: E731
    cnt = [eyes_of(tpl_watchers(size=(120, 120), seed=sd)) for sd in range(10)]
    assert all(3 <= c <= 11 for c in cnt) and len(set(cnt)) >= 4, cnt                                          # 數量隨 seed 變
    assert eyes_of(tpl_watchers(size=(120, 120), seed=3, n_eyes=5)) == 5 and 2 <= eyes_of(tpl_watchers(size=(120, 120), seed=3, n_eyes=(2, 4))) <= 4
    w1, w2, w3 = (tpl_watchers(size=(120, 120), seed=sd) for sd in (7, 7, 8))
    assert w1.layers[1][2:] == w2.layers[1][2:] and [l[2:] for l in w1.layers] != [l[2:] for l in w3.layers]   # 同 seed 位置相同，換 seed 不同
    for name, tpl in TEMPLATES.items():
        a, b, c = (np.asarray(tpl(size=small[name], seed=sd).flatten()) for sd in (11, 11, 12))
        assert np.array_equal(a, b) and not np.array_equal(a, c), name
        f1 = tpl(size=small[name], seed=None)                                                                  # seed=None：每次不同，記下來的 seed 可以重現
        assert f1.meta["layout"] == "random" and f1.meta["template"] == name and f1.meta["seed"] != tpl(size=small[name], seed=None).meta["seed"]
        assert np.array_equal(np.asarray(f1.flatten()), np.asarray(tpl(size=small[name], seed=f1.meta["seed"]).flatten())), name
    assert {len([nm for nm in tpl_corridor(size=(120, 180), seed=sd).names() if nm.startswith("figure")]) for sd in range(16)} == {1, 2, 3, 4}
    assert not [nm for nm in tpl_stairs(size=(200, 150), seed=1, n_chairs=0).names() if nm.startswith("chair")]
    assert len([nm for nm in tpl_stairs(size=(200, 150), seed=1, n_chairs=3).names() if nm.startswith("chair")]) == 3
    assert len([nm for nm in tpl_dream(size=(240, 160), seed=1, n_flowers=5).names() if nm.startswith("flower")]) == 5
    assert len({len(tpl_mushroom(size=(120, 120), seed=sd).names()) for sd in range(8)}) >= 3
    try:
        tpl_pool(size=(150, 180), layout="grid")
        raise AssertionError("layout 沒有檢查")
    except ValueError:
        pass
    cr = [sum(nm.startswith("eye") for nm in compose("void", [("eye", (2, 6))], size=(160, 120), seed=sd, grain=0).names()) for sd in range(8)]
    assert all(2 <= c <= 6 for c in cr) and len(set(cr)) >= 3, cr
    print("weird_fx check: fbm、floor_uv、checker_floor、path_layer、render_boxes、tunnel_hit、tunnel、corridor、eye、物件六種、ghost_text、grain_layer、六個模板、lowres、rough_cutout、paint_text、scribble、apply_look、compose、mix、roughen、調色盤（lab／role_of／as_pal／use_palette／pal=）、隨機擺放（scatter／layout／seed=None／個數範圍）  OK")


if __name__ == "__main__":
    check()
