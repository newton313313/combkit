"""
flag_pal.py —— 6 個亞洲國家國旗配色做成的演示用調色盤，登記進 art_kit.PAL（2026-11-10）。

    FLAG_JAPAN  FLAG_KOREA  FLAG_TAIWAN  FLAG_INDIA  FLAG_THAILAND  FLAG_MONGOLIA

挑法：6 面旗的配色各不相同（日本兩色、韓國太極＋四卦、台灣青天白日滿地紅、印度三色＋法輪、泰國五條紋、蒙古三豎條＋索永布）。
國旗的官方色碼記在 FLAG_CARDS[name]["official"]（[部位, 色碼]）。為了在 manim 的深底上好看、彼此和諧，可以：
    adjusted  把官方色調亮或降彩度（{官方色: 調整後}），例如台灣旗的 #FE0000 太刺眼、#000095 在深底上看不見
    aux       加輔助色（[名稱, 色碼]，取自該國的傳統色，例如韓國五方色的黃、台灣的梅花粉）
    derived   底色的暗邊、字色等自己補的顏色
官方色若直接當底或字色就不必調整。FLAG_JAPAN 是唯一的亮底（和紙白底、墨字），其餘是深底（多半從旗上的藍或紅加深）。

    FLAG                 6 個調色盤名稱
    FLAG_CARDS[name]     dict(country, zh, official, adjusted, aux, derived)
    check()              自我測試：每個官方色都用到（直接用或調整後用）、調色盤只有官方/調整/輔助/補的顏色、
                         字色與底 ≥ 7:1、主色與底 ≥ 3:1、每個顏色 ≥ 3:1（演示用，比別的模組的 1.25 嚴）
    swatch_sheet(out)    不經 manimgl、直接用 PIL 畫色票表（1920×960；下面小格是官方色）

用法：import combkit.draw.flag_pal 之後，Plate 的 pal = "FLAG_KOREA" 等就能用（orbit_art 不含這個模組）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


_NEW = {
    "FLAG_JAPAN":    _pal(("#F6F1E7", "#E9E1D0"), "#1E1B1A", ["#BC002D", "#264F78", "#5B7A35", "#9A6B1F"], light=True),
    "FLAG_KOREA":    _pal(("#0B1A33", "#050C1A"), "#F7F7F2", ["#E8434F", "#4A8BE0", "#F2C14E", "#4FB89A"]),
    "FLAG_TAIWAN":   _pal(("#0A0F3D", "#04061F"), "#F5F5F0", ["#F0414A", "#7C8CF5", "#F29CB4", "#F5F5F0"]),
    "FLAG_INDIA":    _pal(("#0C1030", "#060818"), "#FAF7F0", ["#FF9933", "#3DB65A", "#6A84EA", "#1FB5B0"]),
    "FLAG_THAILAND": _pal(("#2D2A4A", "#17152A"), "#F4F5F8", ["#E5B73B", "#F0566C", "#A9A4E8", "#F4F5F8"]),
    "FLAG_MONGOLIA": _pal(("#0A2240", "#04111F"), "#FFF6E0", ["#F9CF02", "#EE4552", "#4F9BE0", "#8CC055"]),
}
FLAG = list(_NEW)

FLAG_CARDS = {
    "FLAG_JAPAN": dict(
        country="Japan", zh="日本（日章旗）",
        official=[["hinomaru", "#BC002D"], ["field", "#FFFFFF"]],
        adjusted={"#FFFFFF": "#F6F1E7"},                         # 純白改成和紙白當底
        aux=[["ai (indigo)", "#264F78"], ["matcha", "#5B7A35"], ["kincha (gold-brown)", "#9A6B1F"]],
        derived=["#E9E1D0", "#1E1B1A"]),
    "FLAG_KOREA": dict(
        country="South Korea", zh="韓國（太極旗）",
        official=[["taegeuk red", "#CD2E3A"], ["taegeuk blue", "#0047A0"], ["trigrams", "#000000"], ["field", "#FFFFFF"]],
        adjusted={"#CD2E3A": "#E8434F", "#0047A0": "#4A8BE0", "#000000": "#050C1A", "#FFFFFF": "#F7F7F2"},
        aux=[["obangsaek yellow", "#F2C14E"], ["celadon", "#4FB89A"]],
        derived=["#0B1A33"]),
    "FLAG_TAIWAN": dict(
        country="Taiwan", zh="台灣（青天白日滿地紅旗）",
        official=[["red earth", "#FE0000"], ["blue sky", "#000095"], ["white sun", "#FFFFFF"]],
        adjusted={"#FE0000": "#F0414A", "#000095": "#7C8CF5", "#FFFFFF": "#F5F5F0"},
        aux=[["plum blossom", "#F29CB4"]],
        derived=["#0A0F3D", "#04061F"]),
    "FLAG_INDIA": dict(
        country="India", zh="印度（三色旗）",
        official=[["saffron", "#FF9933"], ["white", "#FFFFFF"], ["green", "#138808"], ["chakra navy", "#000080"]],
        adjusted={"#FFFFFF": "#FAF7F0", "#138808": "#3DB65A", "#000080": "#6A84EA"},
        aux=[["peacock teal", "#1FB5B0"]],
        derived=["#0C1030", "#060818"]),
    "FLAG_THAILAND": dict(
        country="Thailand", zh="泰國（三色旗）",
        official=[["red", "#A51931"], ["white", "#F4F5F8"], ["blue", "#2D2A4A"]],
        adjusted={"#A51931": "#F0566C"},                          # 藍直接當底、白直接當字色
        aux=[["temple gold", "#E5B73B"], ["lavender", "#A9A4E8"]],
        derived=["#17152A"]),
    "FLAG_MONGOLIA": dict(
        country="Mongolia", zh="蒙古（索永布旗）",
        official=[["red", "#DA2032"], ["blue", "#015197"], ["soyombo yellow", "#F9CF02"]],
        adjusted={"#DA2032": "#EE4552", "#015197": "#4F9BE0"},
        aux=[["steppe green", "#8CC055"]],
        derived=["#0A2240", "#04111F", "#FFF6E0"]),
}

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(FLAG) == 6 and set(FLAG) == set(FLAG_CARDS)
    for name in FLAG:
        P, A = _ak.PAL[name], FLAG_CARDS[name]
        bg0, bg1 = P["bg"]
        used = {bg0, bg1, P["ink"], *P["c"]}
        off = {h for _, h in A["official"]}
        assert set(A["adjusted"]) <= off, name
        for h in off:                                                   # 每個官方色都用到（直接或調整後）
            assert h in used or A["adjusted"].get(h) in used, (name, h)
        allowed = off | set(A["adjusted"].values()) | {h for _, h in A["aux"]} | set(A["derived"])
        assert used <= allowed, (name, used - allowed)
        assert 3 <= len(P["c"]) == len(set(P["c"])), name
        assert P["light"] == (name == "FLAG_JAPAN") == (_lum(bg0) > 0.5), name
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 3.0, (name, col, contrast(col, bg))
    if verbose:
        print("flag_pal check: 6 palettes OK (contrast >= 3, every official colour used)")
    return True


def swatch_sheet(out, names=None, w=1920, h=960):
    """每個調色盤一列：左邊是底色漸層與國名（英文；PIL 字型沒有中文字），右邊是主色方塊（下面小格是官方色）。"""
    names = list(names) if names is not None else FLAG
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.28), True), _font(int(rh * 0.18))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], FLAG_CARDS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.10), A["country"], font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.56), name, font=f2, fill=P["ink"])
        sx = int(w * 0.46)
        sw = min(int(w * 0.125), int(w * 0.5) // len(P["c"]))
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 4, y0 + 6, x + sw - 4, y0 + int(rh * 0.66)], fill=col)
        g = [h for _, h in A["official"]]
        gw = int(w * 0.5) // len(g)
        for j, col in enumerate(g):
            x = sx + j * gw
            dr.rectangle([x + 4, y0 + int(rh * 0.72), x + gw - 4, y0 + rh - 6], fill=col, outline=P["ink"], width=1)
    img.save(out)
    return out


if __name__ == "__main__":
    check()
