"""
p2_pal.py —— 以《Portal 2》8 張風格各不相同的代表地圖為靈感的 8 個調色盤，登記進 art_kit.PAL。

    P2_VAULT     P2_OVERGROWN  P2_CLEAN     P2_FACTORY
    P2_SHAFT     P2_SEVENTIES  P2_WHEATLEY  P2_COOP

（依遊戲順序；最後一個是合作模式。）

顏色的來源：2026-11-10 在 Valve Developer Community 的〈List of Portal 2 Map Resources〉
（https://developer.valvesoftware.com/wiki/List_of_Portal_2_Map_Resources）上，每張地圖附的截圖（1920×1080，縮成 480 寬）
逐像素統計（每個色版 3 位元分箱；另外分別統計「有色調」的像素、「亮」的像素 max ≥ 110、和「鮮豔」的像素 max ≥ 100 且
max − min ≥ 45），取出現最多的顏色，記在 P2_MAPS 的 sampled。頁面上共 96 張地圖，這裡只挑 8 張風格最不一樣的：
休眠艙的旅館房間、長滿植物的廢墟測試間、修好的白色測試間、幕後的砲塔工廠、地底的舊設施豎井、1970 年代的舊測試間、
Wheatley 改建的測試間、合作模式的牽引光束測試間。

來源是 3D 場景的截圖（和 bm_pal 一樣），畫面以灰為主，雷射、傳送門、燈光這些鮮豔的顏色只佔不到 1%。所以底色取截圖裡的暗色
（P2_CLEAN 例外：白色測試間做成唯一的亮底），主色取亮像素裡最多的幾個；太暗、和底色分不開的就換成同色相較亮的顏色，
這些和截圖裡幾乎沒有的點綴色（例如推進凝膠的橘、傳送門的藍）一起列在 P2_MAPS 的 accents。

    P2                     8 個調色盤名稱
    P2_MAPS[name]          dict(map, chapter, chapter_title, zh, file, sampled, accents)；
                           chapter 是單人戰役的章（1–8），合作模式寫成 "coop 4"；zh 是自己取的中文風格名
    check()                自我測試：名稱不撞、字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色看得見（≥ 1.25:1）、至少兩個主色落在統計到的色箱裡
    swatch_sheet(out, names)  不經 manimgl、直接用 PIL 畫色票表（1920×1080；names 預設全部 8 個）
    contrast、region_map   從 rain_pal 借來（WCAG 對比度、程序產生的區域地圖）

用法：import combkit.draw.p2_pal 之後，Plate 的 pal = "P2_CLEAN" 等就能用（orbit_art 不含這個模組）。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "P2_VAULT":     _pal(("#2D2919", "#14110A"), "#FBF3DE",
                         ["#C4B895", "#A89672", "#948A6D", "#D9A441", "#877657", "#6E8B5A", "#736A53"]),
    "P2_OVERGROWN": _pal(("#2E302A", "#141512"), "#F4F6EA",
                         ["#AFAA90", "#6F9A3C", "#8F8A72", "#CDA777", "#706B53", "#4C4D2F", "#FEFEF9"]),
    "P2_CLEAN":     _pal(("#ECEAEF", "#D4D0D6"), "#141518",
                         ["#C8283A", "#514F4D", "#2FA9B4", "#72666A", "#6E5658", "#918B94", "#3E7FD6"], light=True),
    "P2_FACTORY":   _pal(("#1B2327", "#0B0E10"), "#EEF4F8",
                         ["#87B2D0", "#7093B1", "#94AAAF", "#FEFE73", "#6B7576", "#C8502E", "#4B5455"]),
    "P2_SHAFT":     _pal(("#1B232B", "#0A0C10"), "#E8EEF5",
                         ["#6E8FAE", "#CCAA75", "#53708B", "#4E6478", "#8B7452", "#465666", "#384653"]),
    "P2_SEVENTIES": _pal(("#323129", "#14120D"), "#FFF4DA",
                         ["#A98C58", "#F1D590", "#E8892A", "#8C764E", "#6E694D", "#4FA3D8", "#525346"]),
    "P2_WHEATLEY":  _pal(("#2D3A44", "#141A20"), "#F2F6FF",
                         ["#698EFA", "#AAB8D0", "#5FE0F0", "#8A94AA", "#7487A9", "#F28A3A", "#6F778A"]),
    "P2_COOP":      _pal(("#182732", "#0B1015"), "#EAF4FA",
                         ["#5A8CB8", "#FAFBF4", "#F2A03A", "#2B6A8E", "#8F916E", "#185688", "#34536D"]),
}
P2 = list(_NEW)


def _m(bsp, chapter, chapter_title, zh, sampled, accents):
    return dict(map=bsp, chapter=chapter, chapter_title=chapter_title, zh=zh,
                file=f"Portal2map_{bsp}.jpg", sampled=sampled, accents=accents)


P2_MAPS = {
    "P2_VAULT":     _m("sp_a1_intro1", 1, "The Courtesy Call", "休眠艙（旅館房間）",
                       ["#948A6D", "#736A53", "#A89672", "#B3AA8B", "#877657", "#C4B895"], ["#D9A441", "#6E8B5A"]),
    "P2_OVERGROWN": _m("sp_a1_intro3", 1, "The Courtesy Call", "長滿植物的廢墟測試間",
                       ["#2E302A", "#4A4A34", "#8F8A72", "#AFAA90", "#706B53", "#CDA777"], ["#6F9A3C", "#4C4D2F", "#FEFEF9"]),
    "P2_CLEAN":     _m("sp_a2_triple_laser", 4, "The Surprise", "修好的白色測試間（亮底）",
                       ["#918B94", "#72666A", "#514F4D", "#6E5658", "#A39BA5", "#101214"], ["#C8283A", "#2FA9B4", "#3E7FD6"]),
    "P2_FACTORY":   _m("sp_a2_bts4", 5, "The Escape", "幕後的砲塔工廠",
                       ["#87B2D0", "#7093B1", "#94AAAF", "#6B7576", "#4B5455", "#282C2E"], ["#FEFE73", "#C8502E"]),
    "P2_SHAFT":     _m("sp_a3_transition01", 6, "The Fall", "地底舊設施的豎井",
                       ["#53708B", "#4E6478", "#465666", "#384653", "#CCAA75", "#8B7452"], ["#6E8FAE"]),
    "P2_SEVENTIES": _m("sp_a3_speed_ramp", 7, "The Reunion", "1970 年代的舊測試間",
                       ["#8C764E", "#A98C58", "#6E694D", "#514B36", "#F1D590", "#525346"], ["#E8892A", "#4FA3D8"]),
    "P2_WHEATLEY":  _m("sp_a4_tb_intro", 8, "The Itch", "Wheatley 的測試間",
                       ["#6F778A", "#8A94AA", "#7487A9", "#AAB8D0", "#698EFA", "#28333B"], ["#5FE0F0", "#F28A3A"]),
    "P2_COOP":      _m("mp_coop_tbeam_drill", "coop 4", "Excursion Funnels", "合作模式的牽引光束測試間",
                       ["#34536D", "#365570", "#184B70", "#185688", "#2B6A8E", "#8F916E"], ["#5A8CB8", "#FAFBF4", "#F2A03A"]),
}

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(P2) == 8 and set(P2) == set(P2_MAPS)
    assert len({P2_MAPS[n]["map"] for n in P2}) == 8
    assert [P2_MAPS[n]["chapter"] for n in P2] == [1, 1, 4, 5, 6, 7, 8, "coop 4"]
    for name in P2:
        P, A = _ak.PAL[name], P2_MAPS[name]
        bg0, bg1 = P["bg"]
        assert len(P["c"]) == 7 and len(set(P["c"])) == 7 and len(A["sampled"]) == 6, name
        assert P["light"] == (name == "P2_CLEAN"), name
        assert (_lum(bg0) > 0.5) if P["light"] else (_lum(bg0) < 0.05), name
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
        print("p2_pal check: 8 palettes OK (contrast, sampled colours)")
    return True


def swatch_sheet(out, names=None, w=1920, h=1080):
    """每個調色盤一列色票（names 預設全部 8 個）：左邊是底色漸層與地圖名，右邊 7 個顏色方塊（下面是截圖統計到的 6 個顏色，小格）。"""
    names = list(names) if names is not None else P2
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.30), True), _font(int(rh * 0.20))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], P2_MAPS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        ch = A["chapter"]
        ch = f"ch {ch}" if isinstance(ch, int) else ch
        dr.text((28, y0 + rh * 0.10), A["map"], font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.56), f"{name}   {ch}  {A['chapter_title']}", font=f2, fill=P["ink"])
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
