"""
rain_pal.py —— 以《Rain World》（雨世界）各區域地圖為靈感的 10 個調色盤，登記進 art_kit.PAL。

第一批（1.149.0，原作 12 區裡的 10 區）：
    RW_OUTSKIRTS  RW_INDUSTRIAL  RW_DRAINAGE  RW_GARBAGE  RW_SHORELINE
    RW_CITADEL    RW_PEBBLES     RW_CHIMNEY   RW_SKY      RW_SUBTERRANEAN
第二批（1.150.0，原作剩下的 2 區＋Downpour 3 區＋Watcher 5 區）：
    RW_FARM       RW_EXTERIOR    RW_ROT       RW_RUBICON  RW_MOON
    RW_SIGNAL     RW_STORMY      RW_CORAL     RW_URBAN    RW_DECAY

顏色的來源：2026-11-10 在 https://rainworld.miraheze.org/wiki/Regions 的各區域地圖（300 px 縮圖）上
逐像素統計（每個色版 3 位元分箱，去掉透明底），取出現最多的顏色（見 RAIN_REGIONS 的 sampled）。
地圖本身是近黑的底、房間是該區域的主色，所以這裡的調色盤也是「深底＋區域主色由亮到暗」；
RW_SKY 與 RW_URBAN 例外，做成亮底（天空之島的地圖是淺桃色、古城的地圖是淡黃色）。每個調色盤最後一兩個點綴色是自訂的（地圖上沒有），
讓作品有對比色可用；RAIN_REGIONS 的 accents 列出哪些是自訂的。

    RAIN                   20 個調色盤名稱（RAIN1 第一批、RAIN2 第二批，各 10 個）
    RAIN_REGIONS[name]     dict(region, zh, game, sampled, accents)；game 是 base、Downpour 或 Watcher
    contrast(a, b)         WCAG 對比度
    check()                自我測試：名稱不撞、字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色都看得見（≥ 1.25:1）
    swatch_sheet(out, names)  不經 manimgl、直接用 PIL 畫色票表（1920×1080；names 預設全部 20 個）
    region_map(seed, ...)  程序產生的「區域地圖」：大小不一的房間（寬廳、直井）與短通道，給範例 ex141 畫（純 numpy）

用法：import combkit.draw.rain_pal（或 from combkit.draw.orbit_art import *，已經含這個模組）之後，
Plate 的 pal = "RW_OUTSKIRTS" 等就能用。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw import art_kit as _ak


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "RW_OUTSKIRTS":    _pal(("#0E221C", "#040A08"), "#DDF5EC",
                            ["#34C69D", "#8FE8CC", "#249274", "#F2D16B", "#186C55", "#C9F2E4", "#5FA8D3"]),
    "RW_INDUSTRIAL":   _pal(("#132527", "#05090A"), "#E6F7F8",
                            ["#74CDD4", "#B9ECEF", "#4E8D92", "#F28C5B", "#39696E", "#64B2B8", "#E8D9A0"]),
    "RW_DRAINAGE":     _pal(("#1E0B24", "#07030A"), "#F4E3F8",
                            ["#B531CB", "#E59AF2", "#9727A9", "#5FD3C6", "#7A2189", "#D46BE6", "#F6C35B"]),
    "RW_GARBAGE":      _pal(("#1A2010", "#060804"), "#EEF3DD",
                            ["#88B53C", "#C3E07E", "#6B902E", "#D9A441", "#7A7A72", "#567424", "#B8B8A8"]),
    "RW_SHORELINE":    _pal(("#1B231B", "#070A07"), "#EFE7CE",
                            ["#EFE7CE", "#507253", "#8FB592", "#72716B", "#C9B98A", "#466A49", "#6E9CB0"]),
    "RW_CITADEL":      _pal(("#1E1E21", "#08080A"), "#E4E4EC",
                            ["#6363D3", "#A3A3F0", "#6E6E6E", "#5252B1", "#B0B0B8", "#4A4A4A", "#D9C46A"]),
    "RW_PEBBLES":      _pal(("#26262A", "#0B0B0D"), "#F0F0F2",
                            ["#12E63D", "#FA00F9", "#8F8F8F", "#6E6E6E", "#B8FFC6", "#FF9CFE", "#5C5C5C"]),
    "RW_CHIMNEY":      _pal(("#2A0D04", "#0C0401"), "#FFE5D6",
                            ["#C63A06", "#F27A3D", "#912803", "#F5C26B", "#7A2002", "#E0A080", "#AF3305"]),
    "RW_SKY":          _pal(("#FBE3CC", "#EBC6A6"), "#2A1F18",
                            ["#362E28", "#B5603C", "#6A5645", "#4F7896", "#8E6E55", "#8E3B2E", "#A88568"], True),
    "RW_SUBTERRANEAN": _pal(("#3A1212", "#100505"), "#FFF6C7",
                            ["#FBEF00", "#FFF57A", "#E04E2E", "#B07A5E", "#6B392E", "#A8D8E0", "#C9A07A"]),
    # ---- 第二批 ----
    "RW_FARM":         _pal(("#14222A", "#05090B"), "#E4EEF2",
                            ["#6493A6", "#A9CAD7", "#486976", "#E3B26A", "#527887", "#C9DCE4", "#B07FA3"]),
    "RW_EXTERIOR":     _pal(("#2A140D", "#0C0604"), "#FFEBD0",
                            ["#FCB444", "#FFD58A", "#C8423A", "#8D1229", "#715846", "#E8C9A0", "#A88464"]),
    "RW_ROT":          _pal(("#1A1622", "#060508"), "#EDEAF5",
                            ["#B256EC", "#00D6FA", "#A3B7D5", "#942CD0", "#3C8FA8", "#E2E8F2", "#F0A35E"]),
    "RW_RUBICON":      _pal(("#3A0A02", "#120301"), "#FFE2CC",
                            ["#CE7000", "#FF9A3C", "#8E1A06", "#F4D06F", "#670F00", "#E8B48A", "#7FA7B8"]),
    "RW_MOON":         _pal(("#141A2E", "#05070D"), "#F4F4E2",
                            ["#E7EB46", "#9CBC85", "#7B78C8", "#F5F7A8", "#4F4C91", "#C6D9B8", "#E39A6B"]),
    "RW_SIGNAL":       _pal(("#22111D", "#080407"), "#FCE8F5",
                            ["#F483D3", "#FFC2EC", "#AB5B94", "#7FE0D0", "#CC6DB1", "#8D4B79", "#F2D27A"]),
    "RW_STORMY":       _pal(("#1A1430", "#07050E"), "#EEE8FF",
                            ["#8D62FF", "#C2AEFF", "#714ECF", "#F7B267", "#4E3690", "#E0D8FF", "#6FC3DF"]),
    "RW_CORAL":        _pal(("#0E1D2E", "#04080D"), "#E6F1FF",
                            ["#59A5F6", "#A9D0FB", "#4B8BCF", "#F28A7A", "#284B70", "#D4E7FD", "#F5C99B"]),
    "RW_URBAN":        _pal(("#FDF3B8", "#EBDA8A"), "#2A2615",
                            ["#2F2B19", "#766E46", "#514C2E", "#B5523B", "#948754", "#3E6A8A", "#B8A868"], True),
    "RW_DECAY":        _pal(("#1A141E", "#050406"), "#F1E8F5",
                            ["#946DA6", "#C8A8D6", "#694D76", "#E6C27A", "#785887", "#DCCFE3", "#7FB0A0"]),
}

RAIN = list(_NEW)
RAIN1, RAIN2 = RAIN[:10], RAIN[10:]

RAIN_REGIONS = {
    "RW_OUTSKIRTS":    dict(region="Outskirts", zh="郊區",
                            sampled=["#2DB08C", "#34C69D", "#0A3128", "#249274", "#186C55", "#0D4939"], accents=["#F2D16B", "#5FA8D3"]),
    "RW_INDUSTRIAL":   dict(region="Industrial Complex", zh="工業區",
                            sampled=["#74CDD4", "#152E30", "#294D50", "#4E8D92", "#39696E", "#64B2B8"], accents=["#F28C5B", "#E8D9A0"]),
    "RW_DRAINAGE":     dict(region="Drainage System", zh="排水系統",
                            sampled=["#2A0630", "#4A0E54", "#B531CB", "#100B2A", "#9727A9", "#681876"], accents=["#5FD3C6", "#F6C35B"]),
    "RW_GARBAGE":      dict(region="Garbage Wastes", zh="垃圾廢地",
                            sampled=["#6B902E", "#88B53C", "#364C14", "#567424", "#4F4F4F", "#27350C"], accents=["#D9A441"]),
    "RW_SHORELINE":    dict(region="Shoreline", zh="海岸線",
                            sampled=["#507253", "#2F332C", "#EFE7CE", "#51524B", "#72716B", "#344C36"], accents=["#C9B98A", "#6E9CB0"]),
    "RW_CITADEL":      dict(region="Shaded Citadel", zh="陰暗城堡",
                            sampled=["#2F2F2F", "#4A4A4A", "#6363D3", "#6E6E6E", "#5252B1", "#131333"], accents=["#D9C46A"]),
    "RW_PEBBLES":      dict(region="Five Pebbles", zh="五顆卵石",
                            sampled=["#6E6E6E", "#8F8F8F", "#2F2F2F", "#505050", "#12E63D", "#FA00F9"], accents=[]),
    "RW_CHIMNEY":      dict(region="Chimney Canopy", zh="煙囪樹冠",
                            sampled=["#C63A06", "#912803", "#AF3305", "#501201", "#6C1B01", "#2E0901"], accents=["#F5C26B"]),
    "RW_SKY":          dict(region="Sky Islands", zh="天空之島",
                            sampled=["#FBCFAA", "#D2AC8D", "#B09075", "#362E28", "#E5BB99", "#6A5645"], accents=["#B5603C", "#4F7896", "#8E3B2E"]),
    "RW_SUBTERRANEAN": dict(region="Subterranean", zh="地底",
                            sampled=["#2E0D0D", "#FBEF00", "#6B392E", "#552D26", "#4E0209", "#352D05"], accents=["#E04E2E", "#A8D8E0"]),
    # ---- 第二批 ----
    "RW_FARM":         dict(region="Farm Arrays", zh="農場陣列", game="base",
                            sampled=["#5C8798", "#486976", "#6493A6", "#314851", "#527887", "#1A272B"], accents=["#E3B26A", "#B07FA3"]),
    "RW_EXTERIOR":     dict(region="The Exterior", zh="外部", game="base",
                            sampled=["#FCB444", "#2A0E09", "#715846", "#34302B", "#8D1229", "#49382C"], accents=["#C8423A"]),
    "RW_ROT":          dict(region="The Rot", zh="腐爛", game="Downpour",
                            sampled=["#942CD0", "#292D31", "#161227", "#A3B7D5", "#12292B", "#00D6FA"], accents=["#F0A35E"]),
    "RW_RUBICON":      dict(region="Rubicon", zh="盧比孔", game="Downpour",
                            sampled=["#510B00", "#670F00", "#2F0801", "#180805", "#CE7000", "#6F2E05"], accents=["#F4D06F", "#7FA7B8"]),
    "RW_MOON":         dict(region="Looks to the Moon", zh="望月", game="Downpour",
                            sampled=["#E7EB46", "#4F4C91", "#10172B", "#9CBC85", "#2C2D11", "#2A2D50"], accents=["#E39A6B"]),
    "RW_SIGNAL":       dict(region="Signal Spires", zh="信號尖塔", game="Watcher",
                            sampled=["#F483D3", "#CC6DB1", "#EA7DCA", "#2F1928", "#AB5B94", "#8D4B79"], accents=["#7FE0D0", "#F2D27A"]),
    "RW_STORMY":       dict(region="Stormy Coast", zh="風暴海岸", game="Watcher",
                            sampled=["#8D62FF", "#875DF8", "#714ECF", "#4E3690", "#18122C", "#281B4A"], accents=["#F7B267", "#6FC3DF"]),
    "RW_CORAL":        dict(region="Coral Caves", zh="珊瑚洞穴", game="Watcher",
                            sampled=["#16314C", "#0C1A29", "#59A5F6", "#4B8BCF", "#284B70", "#549CE9"], accents=["#F28A7A", "#F5C99B"]),
    "RW_URBAN":        dict(region="Ancient Urban", zh="古城", game="Watcher",
                            sampled=["#FDEE93", "#514C2E", "#2F2B19", "#B8A868", "#766E46", "#948754"], accents=["#B5523B", "#3E6A8A"]),
    "RW_DECAY":        dict(region="Decaying Tunnels", zh="腐朽隧道", game="Watcher",
                            sampled=["#694D76", "#8A659A", "#4B3754", "#946DA6", "#785887", "#312835"], accents=["#E6C27A", "#7FB0A0"]),
}
for _k in RAIN1:
    RAIN_REGIONS[_k]["game"] = "base"


_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


# ---------- 對比度與自我測試 ----------

def _lum(h):
    c = _ak.hexrgb(h) / 255.0
    c = np.where(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return float(0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2])


def contrast(a, b):
    la, lb = sorted((_lum(a), _lum(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


def check(verbose=True):
    assert len(RAIN) == 20 and len(RAIN1) == len(RAIN2) == 10 and set(RAIN) == set(RAIN_REGIONS)
    for name in RAIN:
        P = _ak.PAL[name]
        bg0, bg1 = P["bg"]
        assert len(P["c"]) == 7, name
        assert P["light"] == (_lum(bg0) > 0.5), name
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            assert contrast(P["c"][0], bg) >= 3.0, (name, "c0", contrast(P["c"][0], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 1.25, (name, col, contrast(col, bg))
        # 主色就是地圖上統計到的顏色之一（或落在同一個 3 位元分箱裡）
        smp = RAIN_REGIONS[name]["sampled"]
        bins = {tuple((_ak.hexrgb(s).astype(int) >> 5)) for s in smp}
        main = [c for c in P["c"] if c not in RAIN_REGIONS[name]["accents"]]
        hit = sum(tuple(_ak.hexrgb(c).astype(int) >> 5) in bins for c in main)
        assert hit >= 2, (name, hit)
    m = region_map(0)
    assert len(m["rooms"]) >= 20 and len(m["links"]) == len(m["rooms"]) - 1 + m["extra"]
    if verbose:
        print("rain_pal check: 20 palettes OK (contrast, sampled colours, region_map)")
    return True


# ---------- 色票表（PIL，不經 manimgl） ----------

def _font(size, bold=False):
    from PIL import ImageFont
    for f in (("corbelb.ttf" if bold else "corbel.ttf"), "segoeui.ttf", "arial.ttf"):
        try:
            return ImageFont.truetype(f, size)
        except OSError:
            pass
    return ImageFont.load_default()


def swatch_sheet(out, names=None, w=1920, h=1080):
    """每個調色盤一列色票（names 預設全部 20 個）：左邊是底色漸層與名稱，右邊 7 個顏色方塊（下面是地圖上統計到的 6 個顏色，小格）。"""
    names = list(names) if names is not None else RAIN
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.30), True), _font(int(rh * 0.20))
    for i, name in enumerate(names):
        P, R = _ak.PAL[name], RAIN_REGIONS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.12), f"{R['region']}", font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.55), name, font=f2, fill=P["ink"])
        sx, sw = int(w * 0.36), int(w * 0.085)
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 4, y0 + 8, x + sw - 4, y0 + int(rh * 0.68)], fill=col)
        for j, col in enumerate(R["sampled"]):
            x = sx + j * (sw * 7 // 6)
            dr.rectangle([x + 4, y0 + int(rh * 0.74), x + sw * 7 // 6 - 4, y0 + rh - 8], fill=col)
    img.save(out)
    return out


# ---------- 程序產生的區域地圖 ----------

def region_map(seed, n=46, extra=5, W=26, H=12, pad=0.14):
    """程序產生的區域地圖（只用來展示調色盤，不是遊戲裡的地圖）。
    房間是格子上的矩形（寬 1–5、高 1–3 格：有寬廳、也有直井），從中央的房間開始，每次挑一個已有的房間、
    往四方之一隔 1–2 格的通道長出新房間（彼此至少隔 1 格、不出界），長到 n 間；再加 extra 條不穿過別的房間的回路。
    回傳 dict(rooms=[(x0, y0, x1, y1, kind)]（四周各縮 pad）、links=[((x, y), (x, y))]、extra、W、H)；
    kind：0 一般、1 大廳（面積 ≥ 4 格）、2 庇護所（死路的小房間）、3 閘門（最左、最右的死路）。座標落在 [0, W]×[0, H]。"""
    g = np.random.default_rng(seed)
    R = [(W // 2 - 1, H // 2 - 1, W // 2 + 1, H // 2 + 1)]          # 半開區間 [x0, x1)×[y0, y1)
    links = []

    def free(r, skip=()):
        x0, y0, x1, y1 = r
        if x0 < 0 or y0 < 0 or x1 > W or y1 > H:
            return False
        return all(i in skip or x1 + 1 <= a0 or a1 + 1 <= x0 or y1 + 1 <= b0 or b1 + 1 <= y0
                   for i, (a0, b0, a1, b1) in enumerate(R))

    def corridor(a, b, side):
        """a、b 兩個房間之間的通道（side：b 在 a 的 0 右、1 左、2 上、3 下），取兩邊重疊範圍裡的一格。"""
        if side in (0, 1):
            lo, hi = max(a[1], b[1]), min(a[3], b[3])
            y = g.integers(lo, hi) + 0.5
            xa, xb = (a[2] - pad, b[0] + pad) if side == 0 else (a[0] + pad, b[2] - pad)
            return (xa, y), (xb, y)
        lo, hi = max(a[0], b[0]), min(a[2], b[2])
        x = g.integers(lo, hi) + 0.5
        ya, yb = (a[3] - pad, b[1] + pad) if side == 2 else (a[1] + pad, b[3] - pad)
        return (x, ya), (x, yb)

    tries = 0
    while len(R) < n and tries < 40000:
        tries += 1
        i = int(g.integers(len(R)))
        a = R[i]
        side = int(g.integers(4))
        w = int(g.choice([1, 1, 2, 2, 3, 4, 5])) if side < 2 else int(g.choice([1, 1, 2, 3]))
        h = int(g.choice([1, 1, 1, 2, 3])) if side < 2 else int(g.choice([1, 2, 2, 3]))
        gap = int(g.integers(1, 3))
        if side == 0:
            x0 = a[2] + gap
            y0 = int(g.integers(a[1] - h + 1, a[3]))
        elif side == 1:
            x0 = a[0] - gap - w
            y0 = int(g.integers(a[1] - h + 1, a[3]))
        elif side == 2:
            y0 = a[3] + gap
            x0 = int(g.integers(a[0] - w + 1, a[2]))
        else:
            y0 = a[1] - gap - h
            x0 = int(g.integers(a[0] - w + 1, a[2]))
        b = (x0, y0, x0 + w, y0 + h)
        if not free(b):
            continue
        R.append(b)
        links.append((i, len(R) - 1, side))
    # 回路：兩個房間在同一行（列）上隔 1–2 格面對面、中間的通道不碰到別的房間
    have = {frozenset(l[:2]) for l in links}
    k = 0
    order = list(g.permutation(len(R)))
    for i in order:
        if k >= extra:
            break
        a = R[i]
        added = False
        for j, b in enumerate(R):
            if added:
                break
            if j == i or frozenset((i, j)) in have:
                continue
            for side in (0, 2):
                if side == 0 and 1 <= b[0] - a[2] <= 2 and min(a[3], b[3]) > max(a[1], b[1]):
                    lane = (a[2], max(a[1], b[1]), b[0], min(a[3], b[3]))
                elif side == 2 and 1 <= b[1] - a[3] <= 2 and min(a[2], b[2]) > max(a[0], b[0]):
                    lane = (max(a[0], b[0]), a[3], min(a[2], b[2]), b[1])
                else:
                    continue
                if all(m in (i, j) or lane[2] <= c[0] or c[2] <= lane[0] or lane[3] <= c[1] or c[3] <= lane[1]
                       for m, c in enumerate(R)):
                    links.append((i, j, side))
                    have.add(frozenset((i, j)))
                    k += 1
                    added = True
                    break
    deg = [0] * len(R)
    for i, j, _ in links:
        deg[i] += 1
        deg[j] += 1
    kinds = []
    for i, (x0, y0, x1, y1) in enumerate(R):
        area = (x1 - x0) * (y1 - y0)
        kinds.append(1 if area >= 4 else (2 if deg[i] == 1 and area == 1 and g.random() < 0.45 else 0))
    ends = [i for i in range(len(R)) if deg[i] == 1]
    if len(ends) >= 2:
        kinds[min(ends, key=lambda i: R[i][0])] = 3
        kinds[max(ends, key=lambda i: R[i][2])] = 3
    segs = [corridor(R[i], R[j], s) for i, j, s in links]
    rooms = [(x0 + pad, y0 + pad, x1 - pad, y1 - pad, kd) for (x0, y0, x1, y1), kd in zip(R, kinds)]
    return dict(rooms=rooms, links=[((float(p[0]), float(p[1])), (float(q[0]), float(q[1]))) for p, q in segs],
                extra=k, W=W, H=H)


if __name__ == "__main__":
    check()
