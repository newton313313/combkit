"""
punk_pal.py —— 6 種「○○龐克」美學的演示用調色盤，登記進 art_kit.PAL（2026-11-10）。

    PUNK_CYBER  PUNK_STEAM  PUNK_ATOM  PUNK_DIESEL  PUNK_TAO  PUNK_BRONZE

    cyberpunk   霓虹：午夜紫黑底，霓虹粉、電光青、紫、警示黃
    steampunk   蒸汽：煤煙棕底，黃銅、紅銅、銅綠、羊皮紙
    atompunk    原子時代（1950 年代）：奶油紙亮底（唯一的亮底），番茄紅、藍綠、芥末黃、原子藍
    dieselpunk  柴油（兩次大戰之間、Art Deco）：槍鐵灰底，裝飾藝術金、軍綠、鏽紅、鋼藍灰
    taopunk     道家龐克：墨綠底、宣紙字，硃砂紅、玉綠、符金、天青
    bronzepunk  青銅時代：深褐底，青銅、鏽綠、金、陶土紅

沒有「官方色」，是我依各風格常見的材質與色調配的；每個顏色的名稱記在 PUNK_CARDS[name]["colors"]（[名稱, 色碼]，含底與字色）。

    PUNK                 6 個調色盤名稱
    PUNK_CARDS[name]     dict(genre, zh, colors)
    check()              自我測試：每個顏色都有名稱、字色與底 ≥ 7:1、每個主色與底 ≥ 3:1（演示用）
    swatch_sheet(out)    不經 manimgl、直接用 PIL 畫色票表（1920×960）

用法：import combkit.draw.punk_pal 之後，Plate 的 pal = "PUNK_CYBER" 等就能用（orbit_art 不含這個模組）。
"""
from combkit.draw import art_kit as _ak
from combkit.draw.rain_pal import _font, _lum, contrast, region_map  # noqa: F401


def _pal(bg, ink, c, light=False):
    return dict(bg=bg, c=c, ink=ink, light=light)


PUNK_CARDS = {
    "PUNK_CYBER": dict(genre="Cyberpunk", zh="賽博龐克", colors=[
        ["midnight", "#0D0221"], ["void", "#05010F"], ["ice white", "#E8F7FF"],
        ["neon pink", "#FF2A6D"], ["electric cyan", "#05D9E8"], ["ultraviolet", "#B967FF"], ["warning yellow", "#F5E663"]]),
    "PUNK_STEAM": dict(genre="Steampunk", zh="蒸汽龐克", colors=[
        ["soot brown", "#2B1B12"], ["coal", "#160D08"], ["parchment", "#F2E2C4"],
        ["brass", "#C9913D"], ["copper", "#C8743A"], ["verdigris", "#7FA39A"], ["aged paper", "#D9C7A0"]]),
    "PUNK_ATOM": dict(genre="Atompunk", zh="原子龐克", colors=[
        ["cream paper", "#F3EBD7"], ["cream shade", "#E6DCC2"], ["chrome ink", "#1F2A33"],
        ["tomato red", "#C8381F"], ["atomic teal", "#167A80"], ["mustard", "#9A6A08"], ["space blue", "#2E4B7A"]]),
    "PUNK_DIESEL": dict(genre="Dieselpunk", zh="柴油龐克", colors=[
        ["gunmetal", "#1E2021"], ["oil black", "#0E0F10"], ["ivory", "#E8E0CC"],
        ["deco gold", "#C8A24A"], ["olive drab", "#8A9A5B"], ["rust red", "#C2553A"], ["steel blue", "#8FA3AD"]]),
    "PUNK_TAO": dict(genre="Taopunk", zh="道家龐克", colors=[
        ["ink jade", "#10201C"], ["ink black", "#08100E"], ["rice paper", "#F0EAD6"],
        ["cinnabar", "#E0453A"], ["jade", "#4FB38A"], ["talisman gold", "#D4AF37"], ["azure (qing)", "#5B9BD5"]]),
    "PUNK_BRONZE": dict(genre="Bronzepunk", zh="青銅龐克", colors=[
        ["umber", "#1A1410"], ["tomb dark", "#0C0907"], ["bone", "#F1E3C8"],
        ["bronze", "#CD7F32"], ["patina", "#4A9A8A"], ["gold", "#D4A84B"], ["terracotta", "#C0603F"]]),
}


def _from_card(name, light=False):
    h = [x for _, x in PUNK_CARDS[name]["colors"]]
    return _pal((h[0], h[1]), h[2], h[3:], light)


_NEW = {n: _from_card(n, n == "PUNK_ATOM") for n in PUNK_CARDS}
PUNK = list(_NEW)

_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)


def check(verbose=True):
    assert len(PUNK) == 6 and set(PUNK) == set(PUNK_CARDS)
    for name in PUNK:
        P, A = _ak.PAL[name], PUNK_CARDS[name]
        bg0, bg1 = P["bg"]
        used = {bg0, bg1, P["ink"], *P["c"]}
        assert used == {h for _, h in A["colors"]}, name
        assert 3 <= len(P["c"]) == len(set(P["c"])), name
        assert P["light"] == (name == "PUNK_ATOM") == (_lum(bg0) > 0.5), name
        for bg in (bg0, bg1):
            assert contrast(P["ink"], bg) >= 7.0, (name, "ink", contrast(P["ink"], bg))
            for col in P["c"]:
                assert contrast(col, bg) >= 3.0, (name, col, contrast(col, bg))
    if verbose:
        print("punk_pal check: 6 palettes OK (contrast >= 3, every colour named)")
    return True


def swatch_sheet(out, names=None, w=1920, h=960):
    """每個調色盤一列：左邊是底色漸層與風格名（英文；PIL 字型沒有中文字），右邊是主色方塊（下面小格是每個顏色的出處表 colors，含底與字色）。"""
    names = list(names) if names is not None else PUNK
    from PIL import Image, ImageDraw
    img = Image.new("RGB", (w, h), (24, 24, 26))
    dr = ImageDraw.Draw(img)
    rh = h // len(names)
    f1, f2 = _font(int(rh * 0.28), True), _font(int(rh * 0.18))
    for i, name in enumerate(names):
        P, A = _ak.PAL[name], PUNK_CARDS[name]
        y0 = i * rh
        b0, b1 = _ak.hexrgb(P["bg"][0]), _ak.hexrgb(P["bg"][1])
        for x in range(w):
            t = min(1.0, x / (0.75 * w))
            dr.line([(x, y0), (x, y0 + rh)], fill=tuple(int(v) for v in (1 - t) * b0 + t * b1))
        dr.text((28, y0 + rh * 0.10), A["genre"], font=f1, fill=P["ink"])
        dr.text((28, y0 + rh * 0.56), name, font=f2, fill=P["ink"])
        sx = int(w * 0.46)
        sw = min(int(w * 0.125), int(w * 0.5) // len(P["c"]))
        for j, col in enumerate(P["c"]):
            x = sx + j * sw
            dr.rectangle([x + 4, y0 + 6, x + sw - 4, y0 + int(rh * 0.66)], fill=col)
        g = [h for _, h in A["colors"]]
        gw = int(w * 0.5) // len(g)
        for j, col in enumerate(g):
            x = sx + j * gw
            dr.rectangle([x + 4, y0 + int(rh * 0.72), x + gw - 4, y0 + rh - 6], fill=col, outline=P["ink"], width=1)
    img.save(out)
    return out


if __name__ == "__main__":
    check()
