"""
tiling_art.py —— 北極圈（tilingart）的畫法：骨牌鋪磚的方格點陣、菱形鋪磚（等角投影的立方體堆疊）；純色底、無光暈。

    pil_polys(fr, path, polys, cols, bg, outline, ss)   很多個多邊形（場景座標）用 Pillow 畫到 Frame 的點陣
    TilingPlate                                          沿用 PersPlate
    PAL 新增 AZULEJO、PARQUET、INLAY、TESSERA

數學在 combkit/tiling_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.pers_art import *  # noqa: F401,F403   （含 chladni_art 以前的調色盤與畫法）
from combkit.draw.pers_art import PersPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "AZULEJO": _flat("#F4F1EA", "#1F2A44", ["#1F2A44", "#2B5FA8", "#E2A33B", "#C7472E", "#4F8F6A", "#8C5FA8", "#7FA7D9"]),
    "PARQUET": _flat("#1B1612", "#F1E4D3", ["#F1E4D3", "#D98E3F", "#8C5A3C", "#E8C27A", "#5E7F6E", "#B86B4B", "#C9A68A"], False),
    "INLAY":   _flat("#10161F", "#E8EEF2", ["#E8EEF2", "#F2B134", "#3FA7D6", "#EE6352", "#59CD90", "#C08DE8", "#FAC05E"], False),
    "TESSERA": _flat("#EFEAE2", "#262019", ["#262019", "#B23A48", "#2F6690", "#E0A458", "#3A7D44", "#7D4E9E", "#C97B4A"]),
})


def pil_polys(fr, path, polys, cols, bg, outline=None, ss=2, width=1):
    img, dr, to_px = pil_canvas(fr, ss, hexrgb(bg))
    for P, col in zip(polys, cols):
        P = np.asarray(P, float)
        X, Y = to_px(P[:, 0], P[:, 1])
        dr.polygon(list(zip(X, Y)), fill=tuple(int(v) for v in hexrgb(col)),
                   outline=tuple(int(v) for v in hexrgb(outline)) if outline else None, width=width * ss if outline else 0)
    return pil_save(img, path, ss)


class TilingPlate(PersPlate):
    def polys(self, fr, name, polys, cols, outline=None, width=1):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            pil_polys(fr, path, polys, cols, self.P["bg"][0], outline, 2, width)
        self.add(self.image(path, fr.w, fr.h, fr.c))
