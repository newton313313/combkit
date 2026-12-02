"""
swatch_pal.py —— 使用者 2026-11-10 給的 12 張配色卡與 5 張圖、2026-11-22 與 11-23 各 5 張圖、11-23 的 3 張教學片截圖做成的 30 個調色盤，登記進 art_kit.PAL。

    RUSTIC_EARTHLINE  WASABI_PLUM  SUNBOUND_MAJESTY  RUSTIC_INDULGENCE  MAGMA_MIST  COSMIC_BLAZE  ROUGE_GLAM
    ROUGE_MAXIMUM     FAM          THOUROTTE         CALM_AUTUMN        FAIRY_KEI
    SABI_SEIJI        SEAL_SCROLL  PINK_HOT_SPRING   CORE_CHAMBER       VIOLET_LAKE（第三批：5 張圖，色碼是取樣的，名稱自己取）
    MIR_ORBITAL       GAUSS_MEASURE  PERSISTENT_BEADS  FLORA_CARD  SUNNY_YOLK（第四批 2026-11-22：3 張書封、明信片、插畫，取樣；不足 5 色的補到 5 色）
    DONT_PANIC        CITY_MEADOW    STAR_BUNNY        GLOW_FLOCK  DUSK_HIGHWAY（第五批 2026-11-23：套書書盒、風景、插畫、繪畫、照片，取樣）
    RETRO_GRID        CONGRUENT_SLIDE  CIRCUMCIRCLE（第六批 2026-11-23：古早教學錄影帶／字幕機畫面，取樣；風格見 draw/retro_slide.py）

來源：前 6 個是 AWSMCOLOR 的配色海報（Rustic Earthline、Wasabi Green / Soft Lemon / Plum Noir、Sunbound Majesty、
Rustic Indulgence、Magma Mist、Cosmic Violet and Solar Blaze），其餘 6 個是 color-hex.com 式的使用者配色頁：
roxystar〈Rouge Glam〉、nathtp〈Rouge maximum〉、fauxdirt〈FAM palette〉、nathtp〈Thourotte〉、asiira〈Calm autumn〉、
hibigyaruo〈fairy kei 2〉（第二批，同一天）。
配色卡上的色碼原封不動地用；每張卡只有 2–5 個顏色，不夠的部分才自己補（底色的暗邊、對比不夠時的字色），
補上的顏色記在 SW_CARDS 的 derived。RUSTIC_INDULGENCE、SABI_SEIJI、GAUSS_MEASURE、STAR_BUNNY 是亮底。
卡上和底色太接近、當不了主色的顏色（FAM 的四個深紫藍只用得上兩個當底）記在 tones，不放進調色盤。
ROUGE_MAXIMUM（五個紅）、CALM_AUTUMN、FAIRY_KEI（五個粉彩）卡上沒有夠深的顏色當底，底色是補的。

    SW                   27 個調色盤名稱
    SW_CARDS[name]       dict(title, source, given, derived, tones)；given 是配色卡上的色碼（照卡上的順序）
    check()              自我測試：卡上每個顏色都用到（或記在 tones）、字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色看得見（≥ 1.25:1）
    swatch_sheet(out)    不經 manimgl、直接用 PIL 畫色票表（1920×1700）

用法：import combkit.draw.swatch_pal 之後，Plate 的 pal = "MAGMA_MIST" 等就能用（orbit_art 不含這個模組）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "RUSTIC_EARTHLINE":  _pal(("#3E211E", "#1F100E"), "#F3E6D8", ["#B39070", "#783E30", "#6E6755"]),
    "WASABI_PLUM":       _pal(("#4A1F3D", "#240E1E"), "#FFFF66", ["#7FB800", "#FFFF66"]),
    "SUNBOUND_MAJESTY":  _pal(("#69326E", "#3A1A3E"), "#EEEDC0", ["#EED455", "#FF6D1F", "#EEEDC0"]),
    "RUSTIC_INDULGENCE": _pal(("#E7E6C2", "#DCDBB4"), "#4D2D1B", ["#B92216", "#4D2D1B", "#B7C688"], light=True),
    "MAGMA_MIST":        _pal(("#0A372F", "#041A16"), "#FFB342", ["#F06F0E", "#FFB342", "#077771"]),
    "COSMIC_BLAZE":      _pal(("#400086", "#20004A"), "#FFE3C7", ["#FF6E00", "#FFE3C7"]),
    "ROUGE_GLAM":        _pal(("#140406", "#000000"), "#F5D59A", ["#FFA2B2", "#C30C56", "#A90606", "#F5D59A"]),
    "ROUGE_MAXIMUM":     _pal(("#2A0806", "#120302"), "#FFE6E0", ["#DB281C", "#CB2023", "#C11D19", "#BA0012", "#A51612"]),
    "FAM":               _pal(("#280932", "#040839"), "#F2E4F0", ["#CB2A2A", "#F2E4F0"]),
    "THOUROTTE":         _pal(("#190F10", "#0A0606"), "#FAE362", ["#FAE362", "#39766C", "#213FB1", "#23645C"]),
    "CALM_AUTUMN":       _pal(("#26352E", "#121A16"), "#C0E5D3", ["#F3C663", "#E6CB39", "#B28862", "#629077", "#C0E5D3"]),
    "FAIRY_KEI":         _pal(("#5B4A72", "#3A2E4A"), "#FFFDFA", ["#FBFFD3", "#EED0FF", "#E7FFD8", "#DBF0FF", "#FFFDFA"]),
    "SABI_SEIJI":        _pal(("#FEF8EA", "#E2D8CF"), "#3A2A1E", ["#856244", "#83998D", "#CFA8A9"], light=True),
    "SEAL_SCROLL":       _pal(("#21120D", "#110906"), "#D9BA83", ["#C3592C", "#CA9E59", "#BD8142", "#886D51"]),
    "PINK_HOT_SPRING":   _pal(("#2A1830", "#160C1A"), "#F8B6DE", ["#EB9946", "#D99DCF", "#74B5CB", "#CAA6E6", "#B198DF", "#A075A7"]),
    "CORE_CHAMBER":      _pal(("#050935", "#03051D"), "#F4EBF4", ["#CF1C67", "#BC9BC7", "#764D99", "#113267"]),
    "VIOLET_LAKE":       _pal(("#240D61", "#14063A"), "#FEA3FC", ["#D396FC", "#B887FB", "#9773F2", "#7859D1", "#5743B9", "#382B92"]),
    "MIR_ORBITAL":       _pal(("#162836", "#0B141B"), "#F2E2B8", ["#DCA045", "#18758F", "#63764F", "#275F48"]),
    "GAUSS_MEASURE":     _pal(("#FEDC98", "#FAFBEF"), "#3A1208", ["#DC2626", "#DF6239", "#FCB713"], light=True),
    "PERSISTENT_BEADS":  _pal(("#21372B", "#101C15"), "#F3E6B0", ["#D3B650", "#A25232", "#B77C40", "#364A32"]),
    "FLORA_CARD":        _pal(("#3B4F81", "#1C2648"), "#FFFFFF", ["#D4AF33", "#E9E9EA", "#727C86"]),
    "SUNNY_YOLK":        _pal(("#563012", "#2A1608"), "#FAF2D4", ["#F8CA42", "#D5921B", "#CDA972", "#FAF2D4"]),
    "DONT_PANIC":        _pal(("#111313", "#060707"), "#ECE7DC", ["#3D8E74", "#D78055", "#A882E0", "#5489BA"]),
    "CITY_MEADOW":       _pal(("#1E2A48", "#10172A"), "#EAEDF0", ["#75992F", "#7C94C8", "#A0ACBC", "#EAEDF0"]),
    "STAR_BUNNY":        _pal(("#FEFCD3", "#F7F57B"), "#4E1590", ["#9536F2", "#6E24BA", "#F8CB1B"], light=True),
    "GLOW_FLOCK":        _pal(("#2F382B", "#171C15"), "#D9D6BC", ["#9DBAAC", "#D9D6BC", "#707941", "#ABA66D"]),
    "DUSK_HIGHWAY":      _pal(("#1A1D1E", "#0C0E0E"), "#92AF95", ["#C49A54", "#BE4C22", "#478467", "#92AF95"]),
    "RETRO_GRID":        _pal(("#210801", "#0D0402"), "#E3C7BC", ["#D8401A", "#C3A79D", "#9C7E74", "#5E1500", "#4E0E00"]),
    "CONGRUENT_SLIDE":   _pal(("#141D14", "#0D130C"), "#C7C6B5", ["#B8B97C", "#ADAFA0", "#6B6B5C", "#404133"]),
    "CIRCUMCIRCLE":      _pal(("#101913", "#0B120E"), "#A5A87F", ["#8C8F67", "#666A46", "#38472A"]),
}
SW = list(_NEW)

_AW = "AWSMCOLOR 配色海報"
SW_CARDS = {
    "RUSTIC_EARTHLINE":  dict(title="Rustic Earthline", source=_AW,
                              given=["#783E30", "#B39070", "#3E211E", "#6E6755"], derived=["#1F100E", "#F3E6D8"]),
    "WASABI_PLUM":       dict(title="Wasabi Green / Soft Lemon / Plum Noir", source=_AW,
                              given=["#7FB800", "#FFFF66", "#4A1F3D"], derived=["#240E1E"]),
    "SUNBOUND_MAJESTY":  dict(title="Sunbound Majesty", source=_AW,
                              given=["#69326E", "#EEEDC0", "#FF6D1F", "#EED455"], derived=["#3A1A3E"]),
    "RUSTIC_INDULGENCE": dict(title="Rustic Indulgence", source=_AW,
                              given=["#B92216", "#E7E6C2", "#4D2D1B", "#B7C688"], derived=["#DCDBB4"]),
    "MAGMA_MIST":        dict(title="Magma Mist", source=_AW,
                              given=["#F06F0E", "#FFB342", "#0A372F", "#077771"], derived=["#041A16"]),
    "COSMIC_BLAZE":      dict(title="Cosmic Violet and Solar Blaze", source=_AW,
                              given=["#400086", "#FF6E00"], derived=["#20004A", "#FFE3C7"]),
    "ROUGE_GLAM":        dict(title="Rouge Glam", source="roxystar〈Rouge Glam Color Palette〉",
                              given=["#C30C56", "#A90606", "#FFA2B2", "#F5D59A", "#000000"], derived=["#140406"]),
    "ROUGE_MAXIMUM":     dict(title="Rouge maximum", source="nathtp〈Rouge maximum Color Palette〉",
                              given=["#DB281C", "#A51612", "#CB2023", "#BA0012", "#C11D19"], derived=["#2A0806", "#120302", "#FFE6E0"]),
    "FAM":               dict(title="FAM palette", source="fauxdirt〈FAM palette Color Palette〉",
                              given=["#040839", "#0F0932", "#200439", "#280932", "#CB2A2A"], derived=["#F2E4F0"],
                              tones=["#0F0932", "#200439"]),
    "THOUROTTE":         dict(title="Thourotte", source="nathtp〈Thourotte Color Palette〉",
                              given=["#213FB1", "#39766C", "#FAE362", "#23645C", "#190F10"], derived=["#0A0606"]),
    "CALM_AUTUMN":       dict(title="Calm autumn", source="asiira〈Calm autumn Color Palette〉",
                              given=["#629077", "#C0E5D3", "#E6CB39", "#F3C663", "#B28862"], derived=["#26352E", "#121A16"]),
    "FAIRY_KEI":         dict(title="fairy kei 2", source="hibigyaruo〈fairy kei 2 Color Palette〉",
                              given=["#FFFDFA", "#E7FFD8", "#DBF0FF", "#FBFFD3", "#EED0FF"], derived=["#5B4A72", "#3A2E4A"]),
    # 第三批（2026-11-10）：使用者給的 5 張圖，色碼是我從圖上取樣（K-means 與依色相挑像素的中位數），名稱自己取
    "SABI_SEIJI":        dict(title="Sabi seiji (Japanese traditional)", source="日本の伝統色 色卡：鉄青磁 sabi seiji、薄柿 usugaki、灰桜 haizakura、白練 shiro neri、礪茶 tono cha（取樣）",
                              given=["#83998D", "#CFA8A9", "#E2D8CF", "#FEF8EA", "#856244"], derived=["#3A2A1E"]),
    "SEAL_SCROLL":       dict(title="Seal and scroll", source="書法帖（金黃紙、墨、朱印）取樣",
                              given=["#21120D", "#D9BA83", "#CA9E59", "#BD8142", "#886D51", "#C3592C"], derived=["#110906"]),
    "PINK_HOT_SPRING":   dict(title="Pink hot spring", source="遊戲截圖（粉紅溫泉、紫岩、橘袍、青花）取樣",
                              given=["#F8B6DE", "#D99DCF", "#CAA6E6", "#B198DF", "#A075A7", "#EB9946", "#74B5CB"], derived=["#2A1830", "#160C1A"]),
    "CORE_CHAMBER":      dict(title="Core chamber", source="遊戲截圖（深藍大廳、白紫光球、紅色符紋）取樣",
                              given=["#050935", "#03051D", "#03154D", "#113267", "#F4EBF4", "#BC9BC7", "#764D99", "#CF1C67"], derived=[],
                              tones=["#03154D"]),
    "VIOLET_LAKE":       dict(title="Violet lake", source="遊戲截圖（紫色湖岸、浮島、粉紅天空）取樣",
                              given=["#240D61", "#382B92", "#5743B9", "#7859D1", "#9773F2", "#B887FB", "#D396FC", "#FEA3FC"], derived=["#14063A"]),
    "MIR_ORBITAL":       dict(title="Mir orbital", source="書封取樣（Dmitriev, Symmetry in the World of Molecules, Mir：青藍底、綠立方、黃色軌域）",
                              given=["#162836", "#DCA045", "#18758F", "#275F48", "#63764F"], derived=["#0B141B", "#F2E2B8"]),
    "GAUSS_MEASURE":     dict(title="Gauss measure", source="書封取樣（Da Prato, An Introduction to Infinite-Dimensional Analysis：橘黃、奶油、紅字）",
                              given=["#FEDC98", "#FCB713", "#DC2626", "#DF6239", "#FAFBEF"], derived=["#3A1208"]),
    "PERSISTENT_BEADS":  dict(title="Persistent beads", source="書封取樣（Postol, Algebraic Topology for Data Scientists：芥末底、墨綠與鏽紅珠圈）",
                              given=["#D3B650", "#21372B", "#364A32", "#A25232", "#B77C40"], derived=["#101C15", "#F3E6B0"]),
    "FLORA_CARD":        dict(title="Flora card", source="花卉明信片取樣（芥黃底、深藍衣、白花、灰藍葉；只有 4 色，補白字與暗藍）",
                              given=["#D4AF33", "#3B4F81", "#E9E9EA", "#727C86"], derived=["#1C2648", "#FFFFFF"]),
    "SUNNY_YOLK":        dict(title="Sunny yolk", source="插畫取樣（荷包蛋女孩：蛋白、蛋黃、琥珀、焦糖、暖棕）",
                              given=["#FAF2D4", "#F8CA42", "#D5921B", "#CDA972", "#563012"], derived=["#2A1608"]),
    "DONT_PANIC":        dict(title="Don't panic", source="套書書盒取樣（《銀河便車指南》木馬版：黑底星空、青綠、橘、紫、藍行星、米白書腰）",
                              given=["#111313", "#3D8E74", "#D78055", "#A882E0", "#5489BA", "#ECE7DC"], derived=["#060707"]),
    "CITY_MEADOW":       dict(title="City meadow", source="風景圖取樣（藍天、草地、白雲、灰白大樓；只有 4 色，補深藍底）",
                              given=["#7C94C8", "#75992F", "#EAEDF0", "#A0ACBC"], derived=["#1E2A48", "#10172A"]),
    "STAR_BUNNY":        dict(title="Star bunny", source="插畫取樣（紫兔、深紫描邊、黃星、黃光圈、奶油底）",
                              given=["#FEFCD3", "#F7F57B", "#9536F2", "#6E24BA", "#F8CB1B", "#FDFBFC"], derived=["#4E1590"],
                              tones=["#FDFBFC"]),
    "GLOW_FLOCK":        dict(title="Glow flock", source="繪畫取樣（灰青天空、橄欖草地、墨綠樹、發光白羊、黑羊）",
                              given=["#9DBAAC", "#707941", "#2F382B", "#D9D6BC", "#ABA66D", "#352F28"], derived=["#171C15"],
                              tones=["#352F28"]),
    "DUSK_HIGHWAY":      dict(title="Dusk highway", source="底片風照片取樣（車窗暗角、青綠天空、橘色雲、紅尾燈、淡綠）",
                              given=["#1A1D1E", "#478467", "#C49A54", "#BE4C22", "#92AF95"], derived=["#0C0E0E"]),
    "RETRO_GRID":        dict(title="Retro grid", source="1980 年代教學錄影帶片頭截圖取樣（黑紅底、暗紅格線、地平線紅日、粉白倒數數字；照片偏暗，補一個 CRT 亮紅）",
                              given=["#210801", "#0D0402", "#5E1500", "#4E0E00", "#C3A79D", "#E3C7BC", "#9C7E74"], derived=["#D8401A"]),
    "CONGRUENT_SLIDE":   dict(title="Congruent slide", source="早期電腦字幕教學片截圖取樣（墨綠黑底、灰白等寬字、卡其實心三角形、灰白線框）",
                              given=["#141D14", "#0D130C", "#C7C6B5", "#B8B97C", "#ADAFA0", "#6B6B5C", "#404133"], derived=[]),
    "CIRCUMCIRCLE":      dict(title="Circumcircle", source="早期電腦字幕教學片截圖取樣（墨綠黑底、淡黃綠字、橄欖色三角形邊、暗綠填色）",
                              given=["#101913", "#0B120E", "#A5A87F", "#8C8F67", "#666A46", "#38472A", "#121D11"], derived=[],
                              tones=["#121D11"]),
}
for _v in SW_CARDS.values():
    _v.setdefault("tones", [])

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(SW) == 30 and set(SW) == set(SW_CARDS)
    for name in SW:
        P, A = _ak.PAL[name], SW_CARDS[name]
        bg0, bg1 = P["bg"]
        used = {bg0, bg1, P["ink"], *P["c"]}
        assert set(A["given"]) <= used | set(A["tones"]), (name, set(A["given"]) - used)   # 卡上每個顏色都用到
        assert not set(A["tones"]) & used and set(A["tones"]) <= set(A["given"]), name
        for t in A["tones"]:                                                   # 真的太接近底色才可以不用
            assert contrast(t, bg0) < 1.25, (name, t)
        assert used <= set(A["given"]) | set(A["derived"]), (name, used - set(A["given"]) - set(A["derived"]))
        assert 2 <= len(P["c"]) == len(set(P["c"])), name
        assert P["light"] == (name in ("RUSTIC_INDULGENCE", "SABI_SEIJI", "GAUSS_MEASURE", "STAR_BUNNY")) == (_lum(bg0) > 0.5), name
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            assert contrast(P["c"][0], bg) >= 3.0, (name, "c0", contrast(P["c"][0], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 1.25, (name, col, contrast(col, bg))
    if verbose:
        print("swatch_pal check: 30 palettes OK (contrast, every card colour used)")
    return True


def swatch_sheet(out, names=None, w=1920, h=1700):
    """每個調色盤一列：左邊是底色漸層與卡名，右邊是主色方塊（下面小格是配色卡上的原色，自己補的顏色不列）。"""
    names = list(names) if names is not None else SW
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.30), True), _font(int(rh * 0.20))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], SW_CARDS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.10), A["title"], font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.56), name, font=f2, fill=P["ink"])
        sx = int(w * 0.46)
        sw = min(int(w * 0.125), int(w * 0.5) // len(P["c"]))
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 4, y0 + 6, x + sw - 4, y0 + int(rh * 0.66)], fill=col)
        gw = int(w * 0.5) // len(A["given"])
        for j, col in enumerate(A["given"]):
            x = sx + j * gw
            dr.rectangle([x + 4, y0 + int(rh * 0.72), x + gw - 4, y0 + rh - 6], fill=col, outline=P["ink"], width=1)
    img.save(out)
    return out


if __name__ == "__main__":
    check()
