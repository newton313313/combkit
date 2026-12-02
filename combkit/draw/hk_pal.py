"""
hk_pal.py —— 以《Hollow Knight》（空洞騎士）各區域地圖為靈感的 19 個調色盤，登記進 art_kit.PAL。

    HK_ABYSS     HK_BASIN     HK_TEARS     HK_COLOSSEUM  HK_CRYSTAL   HK_DEEPNEST  HK_DIRTMOUTH
    HK_FOG       HK_CROSSROADS HK_FUNGAL   HK_GODHOME    HK_GREENPATH HK_HIVE      HK_CLIFFS
    HK_EDGE      HK_GARDENS   HK_RESTING   HK_WATERWAYS  HK_PALACE

（https://hollowknight.fandom.com/wiki/Category:Areas_(Hollow_Knight) 列出的 19 區，依字母序。）

顏色的來源：2026-11-10 在各區域 wiki 頁面的乾淨版地圖（「… Map Clean.png」，600 px 寬）上逐像素統計
（每個色版 3 位元分箱；地圖幾乎是純黑底，所以另外只統計「有色調」的像素：max − min ≥ 10 且不太暗），取出現最多的顏色，
記在 HK_AREAS 的 sampled。Godhome 與 White Palace 不在遊戲地圖上、沒有地圖，改用 wiki 的截圖
（Screenshot HK Godhome 01、Screenshot HK White Palace 01），所以這兩個是亮底；HK_AREAS 的 source 註明是 map 還是 screenshot。

遊戲地圖的區域色是很淡的灰調（十字路是灰藍、蒼綠之徑是灰綠、水晶山峰是灰紫……），所以這裡的主色也偏灰，和 Rain World 的鮮豔不同；
深淵、遠古盆地、嚎叫懸崖的地圖幾乎是純灰階。每個調色盤有一兩個地圖上沒有的點綴色（例如十字路的感染橘、蜂巢的蜜黃），
讓作品有對比色可用；HK_AREAS 的 accents 列出哪些是自訂的。

    HK                     19 個調色盤名稱
    HK_AREAS[name]         dict(area, zh, source, file, sampled, accents)
    check()                自我測試：名稱不撞、字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色看得見（≥ 1.25:1）、至少兩個主色落在統計到的色箱裡
    swatch_sheet(out, names)  不經 manimgl、直接用 PIL 畫色票表（1920×1080；names 預設全部 19 個）
    contrast、region_map   從 rain_pal 借來（WCAG 對比度、程序產生的區域地圖）

用法：import combkit.draw.hk_pal 之後，Plate 的 pal = "HK_CROSSROADS" 等就能用。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "HK_ABYSS":      _pal(("#141414", "#040404"), "#FAFAFA",
                          ["#FAFAFA", "#D1D1D1", "#6A6A6A", "#9C8FD0", "#505050", "#8E8E8E", "#3A3A3A"]),
    "HK_BASIN":      _pal(("#1A1A1A", "#010101"), "#FBFBFB",
                          ["#AAAAAA", "#FBFBFB", "#707070", "#D9B26A", "#505050", "#929292", "#6E8FA8"]),
    "HK_TEARS":      _pal(("#1C1E2B", "#010202"), "#E8EAF6",
                          ["#8F92AE", "#C9CBE0", "#71738D", "#51536E", "#6F9FD8", "#2F3249", "#E3C77A"]),
    "HK_COLOSSEUM":  _pal(("#24231F", "#050505"), "#FCFCFC",
                          ["#B2B0AD", "#FCFCFC", "#92908D", "#D9853B", "#4E4E4C", "#48443B", "#C24B3A"]),
    "HK_CRYSTAL":    _pal(("#251E26", "#020203"), "#FDFCFD",
                          ["#C7B6C9", "#B6A8B8", "#A898A9", "#685869", "#F08CC0", "#524C52", "#7FD6E8"]),
    "HK_DEEPNEST":   _pal(("#1A1E24", "#010102"), "#E6E8EE",
                          ["#868A94", "#B9BDC6", "#686C76", "#565A65", "#C9B27A", "#494D57", "#8E3B46"]),
    "HK_DIRTMOUTH":  _pal(("#1B2328", "#030303"), "#FCFCFC",
                          ["#B3B3B3", "#FCFCFC", "#707070", "#525D63", "#E8C26A", "#4A5357", "#8FB8C8"]),
    "HK_FOG":        _pal(("#2A2229", "#050505"), "#F8E3F4",
                          ["#EFD7EA", "#B69AB0", "#766773", "#6B5868", "#8FD3E0", "#483845", "#E7B85C"]),
    "HK_CROSSROADS": _pal(("#1F262C", "#020202"), "#F2F7FA",
                          ["#B4C9D4", "#95A9B4", "#748892", "#A7BBC7", "#E8A85A", "#374852", "#D9DDE0"]),
    "HK_FUNGAL":     _pal(("#26281F", "#040404"), "#FAFBF7",
                          ["#C8CCB2", "#EBEFD6", "#ADB095", "#696C54", "#E3A84B", "#484B36", "#7FB6A8"]),
    "HK_GODHOME":    _pal(("#FCEDB5", "#F2CB99"), "#2B1E1E",
                          ["#4A3636", "#6F4F4A", "#372A2B", "#B8864E", "#D3AC8C", "#8F6A5E", "#5B7FA6"], True),
    "HK_GREENPATH":  _pal(("#212A1F", "#020202"), "#F1F6EF",
                          ["#AAB9A6", "#97A892", "#778873", "#566752", "#B9D46A", "#374533", "#D98A6A"]),
    "HK_HIVE":       _pal(("#2A2519", "#030403"), "#FBF6E4",
                          ["#E5DBB2", "#CEC597", "#70694C", "#F2B632", "#554E31", "#A89B6A", "#D9822B"]),
    "HK_CLIFFS":     _pal(("#1E1F22", "#050505"), "#FCFCFC",
                          ["#D2D2D2", "#FCFCFC", "#8F8F8F", "#707070", "#8FB4D9", "#4E4E4E", "#C9B48A"]),
    "HK_EDGE":       _pal(("#26231F", "#030303"), "#F5F1EA",
                          ["#CAC4BB", "#B6B1A9", "#98928A", "#777269", "#E0A35A", "#50504C", "#7C9AB5"]),
    "HK_GARDENS":    _pal(("#1A231B", "#030303"), "#EEF5EF",
                          ["#97A899", "#88978A", "#788779", "#4B594D", "#C77BA8", "#68776A", "#E6D36B"]),
    "HK_RESTING":    _pal(("#2A211C", "#020202"), "#FBF3EE",
                          ["#CDB5A6", "#AF9889", "#C6AB9A", "#6D5649", "#9FB7E0", "#483529", "#E8C77A"]),
    "HK_WATERWAYS":  _pal(("#1A2A2A", "#030304"), "#EAF7F7",
                          ["#A7D0D1", "#8DB2B2", "#6D9292", "#4E6F70", "#B5C26A", "#2C4C4D", "#D98C6A"]),
    "HK_PALACE":     _pal(("#F2FBFD", "#D4E9F5"), "#1C2030",
                          ["#333848", "#4F566A", "#6C778D", "#C9A64A", "#8999AE", "#778AAA", "#9B5B7A"], True),
}
HK = list(_NEW)


def _a(area, zh, file, sampled, accents, source="map"):
    return dict(area=area, zh=zh, source=source, file=file, sampled=sampled, accents=accents)


HK_AREAS = {
    "HK_ABYSS":      _a("Abyss", "深淵", "The Abyss Map Clean.png",
                        ["#040404", "#282828", "#505050", "#6A6A6A", "#FAFAFA", "#D1D1D1"], ["#9C8FD0"]),
    "HK_BASIN":      _a("Ancient Basin", "遠古盆地", "Ancient Basin Map Clean.png",
                        ["#2E2E2E", "#929292", "#505050", "#FBFBFB", "#AAAAAA", "#707070"], ["#D9B26A", "#6E8FA8"]),
    "HK_TEARS":      _a("City of Tears", "淚水之城", "City of Tears Map Clean.png",
                        ["#282A37", "#2F3249", "#8F92AE", "#18192F", "#71738D", "#51536E"], ["#6F9FD8", "#E3C77A"]),
    "HK_COLOSSEUM":  _a("Colosseum of Fools", "愚人競技場", "Colosseum Of Fools Map Clean.png",
                        ["#32312E", "#4E4E4C", "#FCFCFC", "#92908D", "#B2B0AD", "#48443B"], ["#D9853B", "#C24B3A"]),
    "HK_CRYSTAL":    _a("Crystal Peak", "水晶山峰", "Crystal Peak Map Clean.png",
                        ["#362C37", "#524C52", "#B6A8B8", "#A898A9", "#C7B6C9", "#685869"], ["#F08CC0", "#7FD6E8"]),
    "HK_DEEPNEST":   _a("Deepnest", "深巢", "Deepnest Map Clean.png",
                        ["#272C33", "#868A94", "#686C76", "#494D57", "#565A65", "#757A85"], ["#C9B27A", "#8E3B46"]),
    "HK_DIRTMOUTH":  _a("Dirtmouth", "德特茅斯", "Dirtmouth Map Clean.png",
                        ["#2E2E2E", "#FCFCFC", "#707070", "#B3B3B3", "#525D63", "#4A5357"], ["#E8C26A", "#8FB8C8"]),
    "HK_FOG":        _a("Fog Canyon", "霧之峽谷", "Fog Canyon Map Clean.png",
                        ["#3C323A", "#EFD7EA", "#483845", "#F8E3F4", "#6B5868", "#766773"], ["#8FD3E0", "#E7B85C"]),
    "HK_CROSSROADS": _a("Forgotten Crossroads", "遺忘十字路", "Forgotten Crossroads Map Clean.png",
                        ["#2A3239", "#B4C9D4", "#1C2A32", "#374852", "#748892", "#95A9B4"], ["#E8A85A"]),
    "HK_FUNGAL":     _a("Fungal Wastes", "真菌荒地", "Fungal Wastes Map Clean.png",
                        ["#36382D", "#EBEFD6", "#ADB095", "#484B36", "#C8CCB2", "#696C54"], ["#E3A84B", "#7FB6A8"]),
    "HK_GODHOME":    _a("Godhome", "神居", "Screenshot HK Godhome 01.png",
                        ["#FCEDB5", "#D3AC8C", "#F4D5A8", "#4A3636", "#6F4F4A", "#372A2B"], ["#B8864E", "#5B7FA6"], "screenshot"),
    "HK_GREENPATH":  _a("Greenpath", "蒼綠之徑", "Greenpath Map Clean.png",
                        ["#313B2E", "#374533", "#97A892", "#AAB9A6", "#778873", "#566752"], ["#B9D46A", "#D98A6A"]),
    "HK_HIVE":       _a("Hive", "蜂巢", "The Hive Map Clean.png",
                        ["#3A3426", "#363019", "#E5DBB2", "#70694C", "#554E31", "#CEC597"], ["#F2B632", "#D9822B"]),
    "HK_CLIFFS":     _a("Howling Cliffs", "嚎叫懸崖", "Howling Cliffs Map Clean.png",
                        ["#2A2A29", "#FCFCFC", "#707070", "#4E4E4E", "#D2D2D2", "#8F8F8F"], ["#8FB4D9", "#C9B48A"]),
    "HK_EDGE":       _a("Kingdom's Edge", "王國邊緣", "Kingdom's Edge Map Clean.png",
                        ["#332F2B", "#50504C", "#B6B1A9", "#98928A", "#CAC4BB", "#777269"], ["#E0A35A", "#7C9AB5"]),
    "HK_GARDENS":    _a("Queen's Gardens", "王后花園", "Queens Gardens Map Clean.png",
                        ["#253026", "#88978A", "#1C281D", "#97A899", "#788779", "#4B594D"], ["#C77BA8", "#E6D36B"]),
    "HK_RESTING":    _a("Resting Grounds", "安息之地", "Resting Grounds Map Clean.png",
                        ["#392E28", "#36251B", "#CDB5A6", "#AF9889", "#6D5649", "#C6AB9A"], ["#9FB7E0", "#E8C77A"]),
    "HK_WATERWAYS":  _a("Royal Waterways", "皇家水道", "Royal Waterways Map Clean.png",
                        ["#263A3A", "#2C4C4D", "#8DB2B2", "#4E6F70", "#6D9292", "#A7D0D1"], ["#B5C26A", "#D98C6A"]),
    "HK_PALACE":     _a("White Palace", "白色宮殿", "Screenshot HK White Palace 01.png",
                        ["#EBFAFC", "#D4E9F5", "#6C778D", "#8999AE", "#4F566A", "#333848"], ["#C9A64A", "#9B5B7A"], "screenshot"),
}

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(HK) == 19 and set(HK) == set(HK_AREAS)
    for name in HK:
        P, A = _ak.PAL[name], HK_AREAS[name]
        bg0, bg1 = P["bg"]
        assert len(P["c"]) == 7 and len(A["sampled"]) == 6, name
        assert P["light"] == (_lum(bg0) > 0.5) == (A["source"] == "screenshot"), name
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            assert contrast(P["c"][0], bg) >= 3.0, (name, "c0", contrast(P["c"][0], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 1.25, (name, col, contrast(col, bg))
        assert all(a in P["c"] for a in A["accents"]), name
        bins = {tuple(_ak.hexrgb(s).astype(int) >> 5) for s in A["sampled"]}
        main = [c for c in P["c"] if c not in A["accents"]]
        hit = sum(tuple(_ak.hexrgb(c).astype(int) >> 5) in bins for c in main)
        assert hit >= 2, (name, hit)
    if verbose:
        print("hk_pal check: 19 palettes OK (contrast, sampled colours)")
    return True


def swatch_sheet(out, names=None, w=1920, h=1080):
    """每個調色盤一列色票（names 預設全部 19 個）：左邊是底色漸層與區域名稱，右邊 7 個顏色方塊（下面是地圖上統計到的 6 個顏色，小格）。"""
    names = list(names) if names is not None else HK
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.36), True), _font(int(rh * 0.24))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], HK_AREAS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.08), A["area"], font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.55), name + ("  (screenshot)" if A["source"] == "screenshot" else ""), font=f2, fill=P["ink"])
        sx, sw = int(w * 0.36), int(w * 0.085)
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 4, y0 + 6, x + sw - 4, y0 + int(rh * 0.66)], fill=col)
        for j, col in enumerate(A["sampled"]):
            x = sx + j * (sw * 7 // 6)
            dr.rectangle([x + 4, y0 + int(rh * 0.72), x + sw * 7 // 6 - 4, y0 + rh - 6], fill=col)
    img.save(out)
    return out


if __name__ == "__main__":
    check()
