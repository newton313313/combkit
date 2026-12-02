"""
automa_art.py —— 細胞自動機（automaart）的畫法：純色底、無光暈，格子清楚。

    AutomaPlate                         沿用 BilliPlate；
        bitmap(fr, name, A, cols, gap)  整數陣列 A（列 = 時間或 y）→ 每格一色（cols[A]），放大成畫框的 4K 像素；
                                        gap > 0 時格子之間留底色的縫（占格寬的比例）
    cell_frame(c, shape, h)             依陣列形狀算一個格子是正方形的畫框（高 h）
    PAL 新增 PHOSPHOR、RISO、HEDDLE、CIRCUIT

數學在 combkit/automa_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit.draw.billi_art import *  # noqa: F401,F403   （含 billi_art 以前的調色盤與畫法）
from combkit.draw.billi_art import BilliPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "PHOSPHOR": _flat("#07140F", "#D8F5E4", ["#D8F5E4", "#39FF88", "#FFB000", "#00C2FF", "#FF5470", "#B98CFF", "#F4F45A"], False),
    "RISO":     _flat("#F3EEE4", "#1F1B24", ["#1F1B24", "#FF4F6E", "#0078BF", "#FFB511", "#00A95C", "#765BA7", "#F26B3A"]),
    "HEDDLE":   _flat("#EFE6D6", "#2A2320", ["#2A2320", "#A63D40", "#1E5F74", "#E9B44C", "#50723C", "#7E4E8C", "#D07C4B"]),
    "CIRCUIT":  _flat("#0E1222", "#E6E9F5", ["#E6E9F5", "#FF6B6B", "#4ECDC4", "#FFE66D", "#A06CD5", "#5DA9E9", "#F7A072"], False),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def cell_frame(c, shape, h, box=None):
    rows, cols = shape
    w = h * cols / rows
    return Frame(c, w, h, box or (0, cols, 0, rows))


class AutomaPlate(BilliPlate):
    def bitmap(self, fr, name, A, cols, gap=0.0):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            W, H = fr.pix()
            A = np.asarray(A)
            C = np.array([hexrgb(c) for c in cols], np.uint8)
            img = C[A]
            if gap > 0:
                k = int(np.ceil(max(W / A.shape[1], H / A.shape[0]))) * 2
                big = np.repeat(np.repeat(img, k, 0), k, 1)
                g = max(1, int(round(gap * k)))
                bg = np.array(hexrgb(self.P["bg"][0]), np.uint8)
                big[(np.arange(big.shape[0]) % k) >= k - g] = bg
                big[:, (np.arange(big.shape[1]) % k) >= k - g] = bg
                Image.fromarray(big).resize((W, H), Image.LANCZOS).save(path)
            else:
                Image.fromarray(img).resize((W, H), Image.NEAREST).save(path)
        self.add(self.image(path, fr.w, fr.h, fr.c))
