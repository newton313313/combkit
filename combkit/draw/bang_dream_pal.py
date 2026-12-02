"""
bang_dream_pal.py —— BanG Dream!（MyGO!!!!!、Ave Mujica）的 40 個調色盤，登記進 art_kit.PAL：
10 位角色的便服與舞台服 20 個（BD），加上同一個樂團裡兩人一組的便服混色 20 個（BD_MIX）。

    BD_<角色>_CASUAL / BD_<角色>_STAGE，角色依序：
    SAKIKO  UIKA  MUTSUMI  UMIRI  NYAMU（Ave Mujica）   TOMORI  ANON  RANA  SOYO  TAKI（MyGO!!!!!）

來源：使用者自己從官方立繪取的色碼（K-means），
manim\\..\\workspy813\\huma\\off\\立繪\\palette\\palette.md 與同資料夾的 bandori_palette.json（2026-11-10 抄進來）。
每套衣服有頭髮、眼睛和 2–4 個衣服的顏色，記在 BD_OUTFITS[name]["parts"]；色碼原封不動地用。

怎麼排成調色盤（gen 規則，每個都一樣）：
    底    卡上最暗的顏色若夠暗（相對亮度 < 0.03）就用它，否則用頭髮同色相的深色（補的）；底的暗邊是同色相更暗的（補的）
    字色  卡上最亮的顏色若和底的對比 ≥ 7:1 就用它，否則用頭髮同色相的淡色（補的）
    主色  其餘顏色依和底的對比排序；頭髮夠亮（≥ 3:1）就排第一
    tones 和底分不開（< 1.25:1）的顏色不放進調色盤，記在 tones（例如 Mutsumi、Umiri 舞台服的深紅）
補上的顏色記在 derived。全部是深底。

混色 BD_MIX_<A>_<B>：C(5,2) = 10 組 × 2 個樂團，取自同資料夾的 mix.md / bandori_mix.json（使用者自己挑的：兩人的頭髮在前，
再加最多 3 個對比大的眼睛或衣服顏色）。底與字色的規則同上（深底由第一個人的頭髮補），主色保留 mix.md 的順序；
只有第一個顏色和底的對比不到 3:1 時，才把對比最高的移到第一。原色與出處記在 BD_MIXES[name]["parts"]（[出處, 色碼]）。

    BD                    20 個調色盤名稱（角色依上面的順序，每位先 CASUAL 再 STAGE）
    BD_OUTFITS[name]      dict(character, band, part, outfit, parts, derived, tones)
    BD_MIX                20 個混色調色盤名稱（Ave Mujica 10 組，再 MyGO!!!!! 10 組，順序同 mix.md）
    BD_MIXES[name]        dict(pair, band, parts, derived, tones)
    check()               自我測試：每個色碼都用到（或在 tones 且真的和底分不開）、字色 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1
    swatch_sheet(out, names)  不經 manimgl、直接用 PIL 畫色票表（1920×1600；names 預設 BD，混色就傳 BD_MIX）

用法：import combkit.draw.bang_dream_pal 之後，Plate 的 pal = "BD_SAKIKO_STAGE" 等就能用（orbit_art 不含這個模組）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "BD_SAKIKO_CASUAL": _pal(("#121B21", "#06090C"), "#C4D3DE", ["#C4D3DE", "#B3B1B6", "#868DBC", "#7E7C82", "#876A42", "#5F5E61"]),
    "BD_SAKIKO_STAGE": _pal(("#080808", "#000000"), "#BBCBD6", ["#BBCBD6", "#7478AC", "#836C45", "#423F3B"]),
    "BD_UIKA_CASUAL": _pal(("#251F0E", "#0D0B05"), "#FCF4DD", ["#FCF4DD", "#DDD6C9", "#B9AEAC", "#765796"]),
    "BD_UIKA_STAGE": _pal(("#0A0908", "#000000"), "#FCF3DB", ["#FCF3DB", "#ACA097", "#81689F", "#424141", "#272727"]),
    "BD_MUTSUMI_CASUAL": _pal(("#1A2112", "#090C06"), "#E8EEE1", ["#E8EEE1", "#C9CBBA", "#D7C5A3", "#807D86", "#52536E", "#3A3A59"]),
    "BD_MUTSUMI_STAGE": _pal(("#222221", "#090909"), "#E5ECDD", ["#E5ECDD", "#78674E", "#5B5652", "#3D3B38"]),
    "BD_UMIRI_CASUAL": _pal(("#1A1919", "#090909"), "#91B5B8", ["#686767", "#91B5B8", "#989798", "#8D0808", "#373737"]),
    "BD_UMIRI_STAGE": _pal(("#222222", "#090909"), "#93B8BB", ["#93B8BB", "#A99988", "#676564", "#544640"]),
    "BD_NYAMU_CASUAL": _pal(("#19151E", "#09070B"), "#AEA0BE", ["#AEA0BE", "#949393", "#757378", "#9F5C70", "#3F3F40"]),
    "BD_NYAMU_STAGE": _pal(("#222222", "#090909"), "#C8B4D2", ["#C8B4D2", "#B7908D", "#856E6C", "#925179", "#584D4B"]),
    "BD_TOMORI_CASUAL": _pal(("#1A171C", "#09080A"), "#FBF9FA", ["#A194A8", "#FBF9FA", "#C8BDCA", "#546B4C", "#7D4B51", "#323E32"]),
    "BD_TOMORI_STAGE": _pal(("#171616", "#090909"), "#F2F1F0", ["#9F9698", "#F2F1F0", "#C7C6C5", "#64383D", "#313131"]),
    "BD_ANON_CASUAL": _pal(("#250E19", "#0D0509"), "#CEC3CE", ["#DE9DBC", "#CEC3CE", "#B8BCC4", "#8F799E", "#51644E", "#2C372D"]),
    "BD_ANON_STAGE": _pal(("#2C2B2B", "#090909"), "#ECECD9", ["#BF9294", "#ECECD9", "#90CFC1", "#B3AFB1", "#4C4B49"]),
    "BD_RANA_CASUAL": _pal(("#1A1A1A", "#090909"), "#EAEAEA", ["#EAEAEA", "#A9AAC0", "#B8A27C", "#434344"]),
    "BD_RANA_STAGE": _pal(("#1E0F0F", "#0C0606"), "#F0EFEE", ["#F0EFEE", "#C7C5C3", "#8A999D", "#8D714D", "#3D3D3D"]),
    "BD_SOYO_CASUAL": _pal(("#1F1414", "#0B0707"), "#F8F8F9", ["#AD7D7D", "#F8F8F9", "#98ACD0", "#AAA9B3", "#3A5266", "#33333F"]),
    "BD_SOYO_STAGE": _pal(("#252424", "#090909"), "#F2F1E7", ["#A47D6A", "#F2F1E7", "#9FAEC6", "#5F7B7F", "#405D64"]),
    "BD_TAKI_CASUAL": _pal(("#1C1719", "#0A0809"), "#F7F8FA", ["#F7F8FA", "#D199C6", "#C4A197", "#9F788B", "#705E64", "#2D2F44"]),
    "BD_TAKI_STAGE": _pal(("#201F1F", "#090909"), "#F2F1F0", ["#F2F1F0", "#C3C1BF", "#CE9CC4", "#655158", "#3D3C3C"]),
}
BD = list(_NEW)

_MIXP = {
    "BD_MIX_SAKIKO_UIKA": _pal(("#121B21", "#06090C"), "#FCF4DD", ["#C4D3DE", "#FCF4DD", "#765796", "#876A42", "#7E7C82"]),
    "BD_MIX_SAKIKO_MUTSUMI": _pal(("#121B21", "#06090C"), "#E8EEE1", ["#C4D3DE", "#E8EEE1", "#3A3A59", "#876A42", "#868DBC"]),
    "BD_MIX_SAKIKO_UMIRI": _pal(("#121B21", "#06090C"), "#C4D3DE", ["#C4D3DE", "#686767", "#8D0808", "#868DBC", "#876A42"]),
    "BD_MIX_SAKIKO_NYAMU": _pal(("#121B21", "#06090C"), "#C4D3DE", ["#C4D3DE", "#AEA0BE", "#876A42", "#3F3F40", "#9F5C70"]),
    "BD_MIX_UIKA_MUTSUMI": _pal(("#251F0E", "#0D0B05"), "#FCF4DD", ["#FCF4DD", "#E8EEE1", "#3A3A59", "#807D86", "#765796"]),
    "BD_MIX_UIKA_UMIRI": _pal(("#251F0E", "#0D0B05"), "#FCF4DD", ["#FCF4DD", "#686767", "#8D0808", "#765796", "#91B5B8"]),
    "BD_MIX_UIKA_NYAMU": _pal(("#251F0E", "#0D0B05"), "#FCF4DD", ["#FCF4DD", "#AEA0BE", "#3F3F40", "#765796", "#9F5C70"]),
    "BD_MIX_MUTSUMI_UMIRI": _pal(("#1A2112", "#090C06"), "#E8EEE1", ["#E8EEE1", "#686767", "#8D0808", "#3A3A59", "#91B5B8"]),
    "BD_MIX_MUTSUMI_NYAMU": _pal(("#1A2112", "#090C06"), "#E8EEE1", ["#E8EEE1", "#AEA0BE", "#3F3F40", "#9F5C70", "#757378"]),
    "BD_MIX_UMIRI_NYAMU": _pal(("#1A1919", "#090909"), "#91B5B8", ["#686767", "#AEA0BE", "#8D0808", "#9F5C70", "#91B5B8"]),
    "BD_MIX_TOMORI_ANON": _pal(("#1A171C", "#09080A"), "#FBF9FA", ["#A194A8", "#DE9DBC", "#2C372D", "#FBF9FA", "#7D4B51"]),
    "BD_MIX_TOMORI_RANA": _pal(("#1A171C", "#09080A"), "#EAEAEA", ["#A194A8", "#EAEAEA", "#323E32", "#B8A27C", "#7D4B51"]),
    "BD_MIX_TOMORI_SOYO": _pal(("#1A171C", "#09080A"), "#FBF9FA", ["#A194A8", "#AD7D7D", "#323E32", "#FBF9FA", "#3A5266"]),
    "BD_MIX_TOMORI_TAKI": _pal(("#1A171C", "#09080A"), "#FBF9FA", ["#A194A8", "#705E64", "#FBF9FA", "#546B4C", "#2D2F44"]),
    "BD_MIX_ANON_RANA": _pal(("#250E19", "#0D0509"), "#EAEAEA", ["#DE9DBC", "#EAEAEA", "#2C372D", "#B8A27C", "#A9AAC0"]),
    "BD_MIX_ANON_SOYO": _pal(("#250E19", "#0D0509"), "#F8F8F9", ["#DE9DBC", "#AD7D7D", "#2C372D", "#F8F8F9", "#98ACD0"]),
    "BD_MIX_ANON_TAKI": _pal(("#250E19", "#0D0509"), "#F7F8FA", ["#DE9DBC", "#705E64", "#F7F8FA", "#2C372D", "#C4A197"]),
    "BD_MIX_RANA_SOYO": _pal(("#1A1A1A", "#090909"), "#EAEAEA", ["#EAEAEA", "#AD7D7D", "#33333F", "#98ACD0", "#B8A27C"]),
    "BD_MIX_RANA_TAKI": _pal(("#1A1A1A", "#090909"), "#EAEAEA", ["#EAEAEA", "#705E64", "#D199C6", "#B8A27C", "#2D2F44"]),
    "BD_MIX_SOYO_TAKI": _pal(("#1F1414", "#0B0707"), "#F7F8FA", ["#AD7D7D", "#705E64", "#F7F8FA", "#98ACD0", "#D199C6"]),
}
BD_MIX = list(_MIXP)
_NEW.update(_MIXP)

_WHO = {
    "sakiko": ("Sakiko Togawa", "Ave Mujica", "Oblivionis"), "uika": ("Uika Misumi", "Ave Mujica", "Doloris"),
    "mutsumi": ("Mutsumi Wakaba", "Ave Mujica", "Mortis"), "umiri": ("Umiri Yahata", "Ave Mujica", "Timoris"),
    "nyamu": ("Nyamu Yutenji", "Ave Mujica", "Amoris"), "tomori": ("Tomori Takamatsu", "MyGO!!!!!", ""),
    "anon": ("Anon Chihaya", "MyGO!!!!!", ""), "rana": ("Rana Kaname", "MyGO!!!!!", ""),
    "soyo": ("Soyo Nagasaki", "MyGO!!!!!", ""), "taki": ("Taki Shiina", "MyGO!!!!!", ""),
}


def _card(ch, outfit, parts, derived, tones):
    who, band, part = _WHO[ch]
    return dict(character=who, band=band, part=part, outfit=outfit, parts=parts, derived=derived, tones=tones)


BD_OUTFITS = {
    "BD_SAKIKO_CASUAL": _card("sakiko", "casual", {"hair": "#C4D3DE", "eye": "#876A42", "cloth_1": "#B3B1B6", "cloth_2": "#868DBC", "cloth_3": "#7E7C82", "cloth_4": "#5F5E61"}, derived=["#121B21", "#06090C"], tones=[]),
    "BD_SAKIKO_STAGE": _card("sakiko", "stage", {"hair": "#BBCBD6", "eye": "#836C45", "cloth_1": "#202020", "cloth_2": "#423F3B", "cloth_3": "#7478AC", "cloth_4": "#080808"}, derived=["#000000"], tones=["#202020"]),
    "BD_UIKA_CASUAL": _card("uika", "casual", {"hair": "#FCF4DD", "eye": "#765796", "cloth_1": "#DDD6C9", "cloth_2": "#B9AEAC"}, derived=["#251F0E", "#0D0B05"], tones=[]),
    "BD_UIKA_STAGE": _card("uika", "stage", {"hair": "#FCF3DB", "eye": "#81689F", "cloth_1": "#272727", "cloth_2": "#ACA097", "cloth_3": "#424141", "cloth_4": "#0A0908"}, derived=["#000000"], tones=[]),
    "BD_MUTSUMI_CASUAL": _card("mutsumi", "casual", {"hair": "#E8EEE1", "eye": "#D7C5A3", "cloth_1": "#52536E", "cloth_2": "#3A3A59", "cloth_3": "#C9CBBA", "cloth_4": "#807D86"}, derived=["#1A2112", "#090C06"], tones=[]),
    "BD_MUTSUMI_STAGE": _card("mutsumi", "stage", {"hair": "#E5ECDD", "eye": "#78674E", "cloth_1": "#222221", "cloth_2": "#5B5652", "cloth_3": "#5E0605", "cloth_4": "#3D3B38"}, derived=["#090909"], tones=["#5E0605"]),
    "BD_UMIRI_CASUAL": _card("umiri", "casual", {"hair": "#686767", "eye": "#91B5B8", "cloth_1": "#373737", "cloth_2": "#989798", "cloth_3": "#8D0808"}, derived=["#1A1919", "#090909"], tones=[]),
    "BD_UMIRI_STAGE": _card("umiri", "stage", {"hair": "#676564", "eye": "#93B8BB", "cloth_1": "#222222", "cloth_2": "#650505", "cloth_3": "#544640", "cloth_4": "#A99988"}, derived=["#090909"], tones=["#650505"]),
    "BD_NYAMU_CASUAL": _card("nyamu", "casual", {"hair": "#AEA0BE", "eye": "#9F5C70", "cloth_1": "#3F3F40", "cloth_2": "#757378", "cloth_3": "#949393"}, derived=["#19151E", "#09070B"], tones=[]),
    "BD_NYAMU_STAGE": _card("nyamu", "stage", {"hair": "#C8B4D2", "eye": "#925179", "cloth_1": "#222222", "cloth_2": "#B7908D", "cloth_3": "#856E6C", "cloth_4": "#584D4B"}, derived=["#090909"], tones=[]),
    "BD_TOMORI_CASUAL": _card("tomori", "casual", {"hair": "#A194A8", "eye": "#7D4B51", "cloth_1": "#C8BDCA", "cloth_2": "#323E32", "cloth_3": "#546B4C", "cloth_4": "#FBF9FA"}, derived=["#1A171C", "#09080A"], tones=[]),
    "BD_TOMORI_STAGE": _card("tomori", "stage", {"hair": "#9F9698", "eye": "#64383D", "cloth_1": "#F2F1F0", "cloth_2": "#C7C6C5", "cloth_3": "#313131", "cloth_4": "#171616"}, derived=["#090909"], tones=[]),
    "BD_ANON_CASUAL": _card("anon", "casual", {"hair": "#DE9DBC", "eye": "#B8BCC4", "cloth_1": "#CEC3CE", "cloth_2": "#2C372D", "cloth_3": "#8F799E", "cloth_4": "#51644E"}, derived=["#250E19", "#0D0509"], tones=[]),
    "BD_ANON_STAGE": _card("anon", "stage", {"hair": "#BF9294", "eye": "#B3AFB1", "cloth_1": "#2C2B2B", "cloth_2": "#90CFC1", "cloth_3": "#4C4B49", "cloth_4": "#ECECD9"}, derived=["#090909"], tones=[]),
    "BD_RANA_CASUAL": _card("rana", "casual", {"hair": "#EAEAEA", "eye_left": "#B8A27C", "eye_right": "#A9AAC0", "cloth_1": "#434344"}, derived=["#1A1A1A", "#090909"], tones=[]),
    "BD_RANA_STAGE": _card("rana", "stage", {"hair": "#F0EFEE", "eye": "#8D714D", "cloth_1": "#1E0F0F", "cloth_2": "#3D3D3D", "cloth_3": "#C7C5C3", "cloth_4": "#8A999D"}, derived=["#0C0606"], tones=[]),
    "BD_SOYO_CASUAL": _card("soyo", "casual", {"hair": "#AD7D7D", "eye": "#98ACD0", "cloth_1": "#3A5266", "cloth_2": "#33333F", "cloth_3": "#F8F8F9", "cloth_4": "#AAA9B3"}, derived=["#1F1414", "#0B0707"], tones=[]),
    "BD_SOYO_STAGE": _card("soyo", "stage", {"hair": "#A47D6A", "eye": "#9FAEC6", "cloth_1": "#405D64", "cloth_2": "#252424", "cloth_3": "#5F7B7F", "cloth_4": "#F2F1E7"}, derived=["#090909"], tones=[]),
    "BD_TAKI_CASUAL": _card("taki", "casual", {"hair": "#705E64", "eye": "#D199C6", "cloth_1": "#C4A197", "cloth_2": "#2D2F44", "cloth_3": "#F7F8FA", "cloth_4": "#9F788B"}, derived=["#1C1719", "#0A0809"], tones=[]),
    "BD_TAKI_STAGE": _card("taki", "stage", {"hair": "#655158", "eye": "#CE9CC4", "cloth_1": "#3D3C3C", "cloth_2": "#F2F1F0", "cloth_3": "#C3C1BF", "cloth_4": "#201F1F"}, derived=["#090909"], tones=[]),
}

def _mix(a, b, parts, derived, tones):
    return dict(pair=(_WHO[a][0], _WHO[b][0]), band=_WHO[a][1], parts=parts, derived=derived, tones=tones)


BD_MIXES = {
    "BD_MIX_SAKIKO_UIKA": _mix("sakiko", "uika", [["sakiko.hair", "#C4D3DE"], ["uika.hair", "#FCF4DD"], ["uika.eye", "#765796"], ["sakiko.eye", "#876A42"], ["sakiko.cloth_3", "#7E7C82"]], derived=["#121B21", "#06090C"], tones=[]),
    "BD_MIX_SAKIKO_MUTSUMI": _mix("sakiko", "mutsumi", [["sakiko.hair", "#C4D3DE"], ["mutsumi.hair", "#E8EEE1"], ["mutsumi.cloth_2", "#3A3A59"], ["sakiko.eye", "#876A42"], ["sakiko.cloth_2", "#868DBC"]], derived=["#121B21", "#06090C"], tones=[]),
    "BD_MIX_SAKIKO_UMIRI": _mix("sakiko", "umiri", [["sakiko.hair", "#C4D3DE"], ["umiri.hair", "#686767"], ["umiri.cloth_3", "#8D0808"], ["sakiko.cloth_2", "#868DBC"], ["sakiko.eye", "#876A42"]], derived=["#121B21", "#06090C"], tones=[]),
    "BD_MIX_SAKIKO_NYAMU": _mix("sakiko", "nyamu", [["sakiko.hair", "#C4D3DE"], ["nyamu.hair", "#AEA0BE"], ["sakiko.eye", "#876A42"], ["nyamu.cloth_1", "#3F3F40"], ["nyamu.eye", "#9F5C70"]], derived=["#121B21", "#06090C"], tones=[]),
    "BD_MIX_UIKA_MUTSUMI": _mix("uika", "mutsumi", [["uika.hair", "#FCF4DD"], ["mutsumi.hair", "#E8EEE1"], ["mutsumi.cloth_2", "#3A3A59"], ["mutsumi.cloth_4", "#807D86"], ["uika.eye", "#765796"]], derived=["#251F0E", "#0D0B05"], tones=[]),
    "BD_MIX_UIKA_UMIRI": _mix("uika", "umiri", [["uika.hair", "#FCF4DD"], ["umiri.hair", "#686767"], ["umiri.cloth_3", "#8D0808"], ["uika.eye", "#765796"], ["umiri.eye", "#91B5B8"]], derived=["#251F0E", "#0D0B05"], tones=[]),
    "BD_MIX_UIKA_NYAMU": _mix("uika", "nyamu", [["uika.hair", "#FCF4DD"], ["nyamu.hair", "#AEA0BE"], ["nyamu.cloth_1", "#3F3F40"], ["uika.eye", "#765796"], ["nyamu.eye", "#9F5C70"]], derived=["#251F0E", "#0D0B05"], tones=[]),
    "BD_MIX_MUTSUMI_UMIRI": _mix("mutsumi", "umiri", [["mutsumi.hair", "#E8EEE1"], ["umiri.hair", "#686767"], ["umiri.cloth_3", "#8D0808"], ["mutsumi.cloth_2", "#3A3A59"], ["umiri.eye", "#91B5B8"]], derived=["#1A2112", "#090C06"], tones=[]),
    "BD_MIX_MUTSUMI_NYAMU": _mix("mutsumi", "nyamu", [["mutsumi.hair", "#E8EEE1"], ["nyamu.hair", "#AEA0BE"], ["nyamu.cloth_1", "#3F3F40"], ["nyamu.eye", "#9F5C70"], ["nyamu.cloth_2", "#757378"]], derived=["#1A2112", "#090C06"], tones=[]),
    "BD_MIX_UMIRI_NYAMU": _mix("umiri", "nyamu", [["umiri.hair", "#686767"], ["nyamu.hair", "#AEA0BE"], ["umiri.cloth_3", "#8D0808"], ["nyamu.eye", "#9F5C70"], ["umiri.eye", "#91B5B8"]], derived=["#1A1919", "#090909"], tones=[]),
    "BD_MIX_TOMORI_ANON": _mix("tomori", "anon", [["tomori.hair", "#A194A8"], ["anon.hair", "#DE9DBC"], ["anon.cloth_2", "#2C372D"], ["tomori.cloth_4", "#FBF9FA"], ["tomori.eye", "#7D4B51"]], derived=["#1A171C", "#09080A"], tones=[]),
    "BD_MIX_TOMORI_RANA": _mix("tomori", "rana", [["tomori.hair", "#A194A8"], ["rana.hair", "#EAEAEA"], ["tomori.cloth_2", "#323E32"], ["rana.eye_left", "#B8A27C"], ["tomori.eye", "#7D4B51"]], derived=["#1A171C", "#09080A"], tones=[]),
    "BD_MIX_TOMORI_SOYO": _mix("tomori", "soyo", [["tomori.hair", "#A194A8"], ["soyo.hair", "#AD7D7D"], ["tomori.cloth_2", "#323E32"], ["tomori.cloth_4", "#FBF9FA"], ["soyo.cloth_1", "#3A5266"]], derived=["#1A171C", "#09080A"], tones=[]),
    "BD_MIX_TOMORI_TAKI": _mix("tomori", "taki", [["tomori.hair", "#A194A8"], ["taki.hair", "#705E64"], ["tomori.cloth_4", "#FBF9FA"], ["tomori.cloth_3", "#546B4C"], ["taki.cloth_2", "#2D2F44"]], derived=["#1A171C", "#09080A"], tones=[]),
    "BD_MIX_ANON_RANA": _mix("anon", "rana", [["anon.hair", "#DE9DBC"], ["rana.hair", "#EAEAEA"], ["anon.cloth_2", "#2C372D"], ["rana.eye_left", "#B8A27C"], ["rana.eye_right", "#A9AAC0"]], derived=["#250E19", "#0D0509"], tones=[]),
    "BD_MIX_ANON_SOYO": _mix("anon", "soyo", [["anon.hair", "#DE9DBC"], ["soyo.hair", "#AD7D7D"], ["anon.cloth_2", "#2C372D"], ["soyo.cloth_3", "#F8F8F9"], ["soyo.eye", "#98ACD0"]], derived=["#250E19", "#0D0509"], tones=[]),
    "BD_MIX_ANON_TAKI": _mix("anon", "taki", [["anon.hair", "#DE9DBC"], ["taki.hair", "#705E64"], ["taki.cloth_3", "#F7F8FA"], ["anon.cloth_2", "#2C372D"], ["taki.cloth_1", "#C4A197"]], derived=["#250E19", "#0D0509"], tones=[]),
    "BD_MIX_RANA_SOYO": _mix("rana", "soyo", [["rana.hair", "#EAEAEA"], ["soyo.hair", "#AD7D7D"], ["soyo.cloth_2", "#33333F"], ["soyo.eye", "#98ACD0"], ["rana.eye_left", "#B8A27C"]], derived=["#1A1A1A", "#090909"], tones=[]),
    "BD_MIX_RANA_TAKI": _mix("rana", "taki", [["rana.hair", "#EAEAEA"], ["taki.hair", "#705E64"], ["taki.eye", "#D199C6"], ["rana.eye_left", "#B8A27C"], ["taki.cloth_2", "#2D2F44"]], derived=["#1A1A1A", "#090909"], tones=[]),
    "BD_MIX_SOYO_TAKI": _mix("soyo", "taki", [["soyo.hair", "#AD7D7D"], ["taki.hair", "#705E64"], ["taki.cloth_3", "#F7F8FA"], ["soyo.eye", "#98ACD0"], ["taki.eye", "#D199C6"]], derived=["#1F1414", "#0B0707"], tones=[]),
}

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(BD) == 20 and set(BD) == set(BD_OUTFITS)
    assert sum(BD_OUTFITS[n]["band"] == "Ave Mujica" for n in BD) == 10
    assert len(BD_MIX) == 20 and set(BD_MIX) == set(BD_MIXES) and not set(BD) & set(BD_MIX)
    assert sum(BD_MIXES[n]["band"] == "Ave Mujica" for n in BD_MIX) == 10
    for n in BD_MIX:                                                     # 兩人同一個樂團、頭髮排在最前面
        A = BD_MIXES[n]
        assert A["band"] == _WHO[n.split("_")[3].lower()][1], n
        assert [s.split(".")[1] for s, _ in A["parts"][:2]] == ["hair", "hair"], n
    for name in BD + BD_MIX:
        P = _ak.PAL[name]
        A = BD_OUTFITS[name] if name in BD_OUTFITS else BD_MIXES[name]
        bg0, bg1 = P["bg"]
        given = set(A["parts"].values()) if isinstance(A["parts"], dict) else {h for _, h in A["parts"]}
        used = {bg0, bg1, P["ink"], *P["c"]}
        assert given <= used | set(A["tones"]), (name, given - used)
        assert used <= given | set(A["derived"]), (name, used - given - set(A["derived"]))
        assert not set(A["tones"]) & used and set(A["tones"]) <= given, name
        assert 2 <= len(P["c"]) == len(set(P["c"])) and not P["light"] and _lum(bg0) < 0.05, name
        for t in A["tones"]:
            assert contrast(t, bg0) < 1.25, (name, t)
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            assert contrast(P["c"][0], bg) >= 3.0, (name, "c0", contrast(P["c"][0], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 1.25, (name, col, contrast(col, bg))
    if verbose:
        print("bang_dream_pal check: 40 palettes OK (20 outfits + 20 mixes; contrast, every sampled colour used)")
    return True


def swatch_sheet(out, names=None, w=1920, h=1600):
    """每個調色盤一列：左邊是底色漸層與角色、衣服，右邊是主色方塊（下面小格是立繪取到的原色，依 hair、eye、cloth 順序）。"""
    names = list(names) if names is not None else BD
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.40), True), _font(int(rh * 0.26))
    for i, name in enumerate(names):
        P = _ak.PAL[name]
        if name in BD_OUTFITS:
            A = BD_OUTFITS[name]
            t1 = f"{A['character']}  {A['outfit']}"
            t2 = f"{name}   {A['band']}" + (f" / {A['part']}" if A["part"] else "")
            g = list(A["parts"].values())
        else:
            A = BD_MIXES[name]
            t1, t2, g = "  ×  ".join(A["pair"]), f"{name}   {A['band']}", [h for _, h in A["parts"]]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((24, y0 + rh * 0.06), t1, font=f1, fill=P["ink"])
        dr.text((24, y0 + rh * 0.58), t2, font=f2, fill=P["ink"])
        sx = int(w * 0.46)
        sw = min(int(w * 0.125), int(w * 0.5) // len(P["c"]))
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 3, y0 + 4, x + sw - 3, y0 + int(rh * 0.64)], fill=col)
        gw = int(w * 0.5) // len(g)
        for j, col in enumerate(g):
            x = sx + j * gw
            dr.rectangle([x + 3, y0 + int(rh * 0.70), x + gw - 3, y0 + rh - 4], fill=col, outline=P["ink"], width=1)
    img.save(out)
    return out


if __name__ == "__main__":
    check()
