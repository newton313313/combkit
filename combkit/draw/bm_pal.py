"""
bm_pal.py —— 以《Black Mesa》（黑山）19 個主線章節的地圖截圖為靈感的 19 個調色盤，登記進 art_kit.PAL。

    BM_INBOUND    BM_ANOMALOUS  BM_UNFORESEEN  BM_OFFICE     BM_HOSTILES   BM_BLASTPIT   BM_POWERUP
    BM_RAIL       BM_APPREHENSION BM_RESIDUE   BM_ETHICS     BM_SURFACE    BM_FORGET     BM_LAMBDA
    BM_XEN        BM_GONARCH    BM_INTERLOPER  BM_NIHILANTH  BM_ENDGAME

（第 01–19 章，依章節順序。）

顏色的來源：2026-11-10 在 Steam 指南〈Black Mesa Map List (With pictures)〉
（https://steamcommunity.com/sharedfiles/filedetails/?id=1920599249）每張地圖的遊戲截圖（1920×1080，縮成 480 寬）上
逐像素統計，同一章的截圖合在一起算（每個色版 3 位元分箱；另外分別統計「有色調」的像素與「亮」的像素：max ≥ 110），
取出現最多的顏色，記在 BM_CHAPTERS 的 sampled。指南裡另有第 8.5 章（On A Rail 的加長版，地圖和第 8 章重複）、
片尾（黑底字幕）與 12 張多人地圖，這三組沒有做成調色盤。

和雨世界、空洞騎士不同，這裡的來源是 3D 場景的截圖，不是俯視地圖：畫面多半是暗褐與暗灰，亮色只佔一小部分
（實驗室的燈、熔岩、Xen 的藍紫）。所以底色取截圖裡的暗色，主色取亮像素裡最多的幾個；太暗、和底色分不開的就換成同色相較亮的顏色，
這些和地圖上沒有的點綴色一起列在 BM_CHAPTERS 的 accents。

    BM                     19 個調色盤名稱
    BM_CHAPTERS[name]      dict(chapter, title, zh, maps, sampled, accents)；zh 是自譯的章名，maps 是該章的地圖檔名（bm_c…）
    check()                自我測試：名稱不撞、字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色看得見（≥ 1.25:1）、至少兩個主色落在統計到的色箱裡
    swatch_sheet(out, names)  不經 manimgl、直接用 PIL 畫色票表（1920×1440；names 預設全部 19 個）
    contrast、region_map   從 rain_pal 借來（WCAG 對比度、程序產生的區域地圖）

用法：import combkit.draw.bm_pal 之後，Plate 的 pal = "BM_XEN" 等就能用（orbit_art 不含這個模組）。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "BM_INBOUND":      _pal(("#1C2226", "#080A06"), "#FAF7FC",
                            ["#AFB2B0", "#74EF0F", "#755749", "#4E6876", "#D1CBCF", "#527625", "#F2B84B"]),
    "BM_ANOMALOUS":    _pal(("#162B35", "#0F100E"), "#EAF6FB",
                            ["#73CBEB", "#4F8FAC", "#68B4D3", "#396F88", "#E8A04A", "#30556A", "#F2E6C9"]),
    "BM_UNFORESEEN":   _pal(("#291808", "#0C0A07"), "#FBEBD6",
                            ["#F1700E", "#ABAF94", "#866934", "#775B31", "#FFD089", "#4A3111", "#763507"]),
    "BM_OFFICE":       _pal(("#1E2220", "#0D0907"), "#EEF4F0",
                            ["#B2C7B9", "#95A69A", "#89968D", "#6A756F", "#D0281A", "#2E4D4E", "#E8C35A"]),
    "BM_HOSTILES":     _pal(("#2A1510", "#120F0C"), "#FFF0E0",
                            ["#FBAD72", "#FFD089", "#D48654", "#B06F46", "#946445", "#6E8B5A", "#5E8FB8"]),
    "BM_BLASTPIT":     _pal(("#302C12", "#100C08"), "#F6F8E6",
                            ["#8DB629", "#70A414", "#8D6F4F", "#745433", "#E8D27A", "#78664E", "#C2522E"]),
    "BM_POWERUP":      _pal(("#2D130C", "#090805"), "#FFECE8",
                            ["#D02E12", "#FAFDF9", "#B02613", "#8B1B11", "#71756C", "#F2B43A", "#5E9FC8"]),
    "BM_RAIL":         _pal(("#15182F", "#0E0806"), "#F4EEE4",
                            ["#AC916A", "#8C6F4C", "#796746", "#906736", "#5E6FB8", "#76300B", "#F2C14E"]),
    "BM_APPREHENSION": _pal(("#29180A", "#0C0703"), "#FDFCF9",
                            ["#FDFCF9", "#AF6935", "#94896E", "#8E532A", "#756C51", "#5FA0B8", "#753B15"]),
    "BM_RESIDUE":      _pal(("#302A0D", "#150F04"), "#FFF2D8",
                            ["#EEAD4F", "#A9722E", "#96662A", "#895A25", "#774A18", "#6FA08A", "#C9D46A"]),
    "BM_ETHICS":       _pal(("#192827", "#0E0E0C"), "#F5F7FB",
                            ["#CFA877", "#75A6D6", "#B59069", "#906E4C", "#8E4E32", "#5FE08A", "#4A3828"]),
    "BM_SURFACE":      _pal(("#3A2820", "#120D0A"), "#FFF4E8",
                            ["#4FAEF2", "#AA7550", "#926C4B", "#D9B48A", "#715649", "#6D4C34", "#E8643A"]),
    "BM_FORGET":       _pal(("#332618", "#110C07"), "#FFF3E2",
                            ["#D4A86D", "#CA9254", "#B38853", "#907452", "#8C572D", "#6E8E5A", "#57452E"]),
    "BM_LAMBDA":       _pal(("#111A27", "#0E0F0F"), "#F7FDF9",
                            ["#8C928D", "#F7FDF9", "#2F4C75", "#17508D", "#289025", "#6D7470", "#F2A93B"]),
    "BM_XEN":          _pal(("#0D0F33", "#081014"), "#EAF2FF",
                            ["#50AFCE", "#3091AF", "#2E708F", "#31558A", "#C77BF0", "#2D3673", "#9BE86A"]),
    "BM_GONARCH":      _pal(("#341906", "#120A04"), "#FFEBD8",
                            ["#C9773F", "#8B4E2A", "#8D4812", "#784625", "#753813", "#E8D3A0", "#5C8A7A"]),
    "BM_INTERLOPER":   _pal(("#2E0C05", "#140B05"), "#FFE8E4",
                            ["#D9463A", "#923026", "#74518C", "#881717", "#703473", "#7FD0C0", "#E8B86A"]),
    "BM_NIHILANTH":    _pal(("#24170F", "#180D05"), "#FFF2DC",
                            ["#E7BF50", "#D9A059", "#B16F30", "#845623", "#6C7826", "#925D11", "#B07BE0"]),
    "BM_ENDGAME":      _pal(("#1C2328", "#07090A"), "#F4F4E2",
                            ["#D3D3AA", "#CDCB97", "#B4AE8E", "#727A87", "#726633", "#C0503A", "#5FA8D8"]),
}
BM = list(_NEW)


def _c(chapter, title, zh, maps, sampled, accents):
    pre = maps[0]
    return dict(chapter=chapter, title=title, zh=zh, maps=[pre] + [pre[:-len(m)] + m if len(m) < len(pre) else m for m in maps[1:]],
                sampled=sampled, accents=accents)


BM_CHAPTERS = {
    "BM_INBOUND":      _c(1, "Black Mesa Inbound", "黑山入站", ["bm_c0a0a", "b", "c"],
                          ["#AFB2B0", "#755749", "#74EF0F", "#4E6876", "#D1CBCF", "#527625"], ["#F2B84B"]),
    "BM_ANOMALOUS":    _c(2, "Anomalous Materials", "異常物質", ["bm_c1a0a", "b"],
                          ["#73CBEB", "#68B4D3", "#4F8FAC", "#396F88", "#30556A", "#2C4955"], ["#E8A04A", "#F2E6C9"]),
    "BM_UNFORESEEN":   _c(3, "Unforeseen Consequences", "意料之外的後果", ["bm_c1a1a", "b", "c", "d", "e"],
                          ["#F1700E", "#ABAF94", "#866934", "#775B31", "#4A3111", "#763507"], ["#FFD089"]),
    "BM_OFFICE":       _c(4, "Office Complex", "辦公大樓", ["bm_c1a2a", "b", "c"],
                          ["#B2C7B9", "#95A69A", "#89968D", "#6A756F", "#2E4D4E", "#730701"], ["#D0281A", "#E8C35A"]),
    "BM_HOSTILES":     _c(5, "\"We Got Hostiles!\"", "「有敵人！」", ["bm_c1a3a", "b", "c"],
                          ["#FBAD72", "#FFD089", "#D48654", "#B06F46", "#946445", "#6F5039"], ["#6E8B5A", "#5E8FB8"]),
    "BM_BLASTPIT":     _c(6, "Blast Pit", "爆破坑", ["bm_c1a4a", "b", "c", "d", "e"],
                          ["#8DB629", "#70A414", "#6A980F", "#8D6F4F", "#745433", "#78664E"], ["#E8D27A", "#C2522E"]),
    "BM_POWERUP":      _c(7, "Power Up", "恢復供電", ["bm_c2a1a", "b"],
                          ["#D02E12", "#B02613", "#8B1B11", "#741A13", "#FAFDF9", "#71756C"], ["#F2B43A", "#5E9FC8"]),
    "BM_RAIL":         _c(8, "On A Rail", "鐵軌之上", ["bm_c2a2a", "b", "c"],
                          ["#AC916A", "#8C6F4C", "#745634", "#796746", "#906736", "#76300B"], ["#5E6FB8", "#F2C14E"]),
    "BM_APPREHENSION": _c(9, "Apprehension", "逮捕", ["bm_c2a3a", "b", "c"],
                          ["#FDFCF9", "#AF6935", "#94896E", "#8E532A", "#756C51", "#753B15"], ["#5FA0B8"]),
    "BM_RESIDUE":      _c(10, "Residue Processing", "廢料處理", ["bm_c2a4a", "b", "c"],
                          ["#EEAD4F", "#A9722E", "#96662A", "#895A25", "#774A18", "#895419"], ["#6FA08A", "#C9D46A"]),
    "BM_ETHICS":       _c(11, "Questionable Ethics", "可疑的倫理", ["bm_c2a4e", "f", "g", "h"],
                          ["#CFA877", "#75A6D6", "#B59069", "#906E4C", "#8E4E32", "#F5F7FB"], ["#5FE08A", "#4A3828"]),
    "BM_SURFACE":      _c(12, "Surface Tension", "表面張力", ["bm_c2a5a", "b", "c", "d", "e", "f", "g", "h", "i"],
                          ["#4FAEF2", "#AA7550", "#926C4B", "#715649", "#6D4C34", "#50362B"], ["#D9B48A", "#E8643A"]),
    "BM_FORGET":       _c(13, "\"Forget About Freeman!\"", "「別管 Freeman 了！」", ["bm_c3a1a", "b"],
                          ["#D4A86D", "#CA9254", "#B38853", "#907452", "#8C572D", "#57452E"], ["#6E8E5A"]),
    "BM_LAMBDA":       _c(14, "Lambda Core", "Lambda 核心", ["bm_c3a2a", "b", "c", "d", "e", "f", "g", "h", "i"],
                          ["#8C928D", "#F7FDF9", "#6D7470", "#2F4C75", "#17508D", "#289025"], ["#F2A93B"]),
    "BM_XEN":          _c(15, "Xen", "Xen", ["bm_c4a1a", "bm_c4a1a1", "bm_c4a1b", "bm_c4a1b1", "bm_c4a1c", "bm_c4a1c1"],
                          ["#50AFCE", "#3091AF", "#2E708F", "#31558A", "#2D3673", "#112F2D"], ["#C77BF0", "#9BE86A"]),
    "BM_GONARCH":      _c(16, "Gonarch's Lair", "Gonarch 的巢穴", ["bm_c4a2a", "b", "c"],
                          ["#8B4E2A", "#784625", "#753813", "#8D4812", "#4F2910", "#6A3413"], ["#C9773F", "#E8D3A0", "#5C8A7A"]),
    "BM_INTERLOPER":   _c(17, "Interloper", "闖入者",
                          ["bm_c4a3a", "bm_c4a3a1", "bm_c4a3b", "bm_c4a3b1", "bm_c4a3b2", "bm_c4a3c", "bm_c4a3c1", "bm_c4a3c2",
                           "bm_c4a3d", "bm_c4a3d1"],
                          ["#751617", "#923026", "#74518C", "#703473", "#881717", "#4B100A"], ["#D9463A", "#7FD0C0", "#E8B86A"]),
    "BM_NIHILANTH":    _c(18, "Nihilanth", "Nihilanth", ["bm_c4a4a"],
                          ["#E7BF50", "#D9A059", "#B16F30", "#845623", "#6C7826", "#925D11"], ["#B07BE0"]),
    "BM_ENDGAME":      _c(19, "Endgame", "終局", ["bm_c5a1"],
                          ["#D3D3AA", "#CDCB97", "#B4AE8E", "#727A87", "#726633", "#6E7174"], ["#C0503A", "#5FA8D8"]),
}

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(BM) == 19 and set(BM) == set(BM_CHAPTERS)
    assert [BM_CHAPTERS[n]["chapter"] for n in BM] == list(range(1, 20))
    nmaps = [len(BM_CHAPTERS[n]["maps"]) for n in BM]
    assert nmaps == [3, 2, 5, 3, 3, 5, 2, 3, 3, 3, 4, 9, 2, 9, 6, 3, 10, 1, 1] and sum(nmaps) == 77, nmaps
    assert all(m.startswith("bm_c") for n in BM for m in BM_CHAPTERS[n]["maps"])
    for name in BM:
        P, A = _ak.PAL[name], BM_CHAPTERS[name]
        bg0, bg1 = P["bg"]
        assert len(P["c"]) == 7 and len(A["sampled"]) == 6, name
        assert not P["light"] and _lum(bg0) < 0.05, name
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
        print("bm_pal check: 19 palettes OK (contrast, sampled colours, 77 maps)")
    return True


def swatch_sheet(out, names=None, w=1920, h=1440):
    """每個調色盤一列色票（names 預設全部 19 個）：左邊是底色漸層與章名，右邊 7 個顏色方塊（下面是截圖統計到的 6 個顏色，小格）。"""
    names = list(names) if names is not None else BM
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.36), True), _font(int(rh * 0.24))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], BM_CHAPTERS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.08), f"{A['chapter']:02d}  {A['title']}", font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.55), f"{name}   {len(A['maps'])} map{'s' if len(A['maps']) > 1 else ''}", font=f2, fill=P["ink"])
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
