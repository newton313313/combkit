"""
範例 211：把一張頭像塞進四種數學物件（combkit.draw.plate_mix，1.233.0；整理自 wojak 計畫的 plates2.py）。
頭像用 storm_fx.demo_face 自己畫的示範頭（combkit 裡不放外來素材），染成三種顏色當三個角色。

    左上  Apollonius 墊片：每個圓放一張頭像（packed_discs）
    右上  三股辮：下股在交叉點切開，右邊的頭像照辮子的排列換位置（braid_mob）
    左下  4 階希臘拉丁方陣：一個方陣決定頭像、另一個決定底色（mosaic）
    右下  線稿取 160 個點，算 Vietoris–Rips 持續同調的條碼（lineart_points）

在 examples/ 資料夾裡執行：
    python ex211_plate_mix.py   → renders/ex211_plate_mix.png（1920×1080）
    有源樣明體與宙黑體時另存 renders/ex211_type.png（字填滿剪影、字沿輪廓、字重畫像）
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

from PIL import Image  # noqa: E402

from combkit import design_forms as DF  # noqa: E402
from combkit import gasket_forms as GF  # noqa: E402
from combkit import pers_forms as PF  # noqa: E402
from combkit.draw import pers_art as PSA  # noqa: E402
from combkit.draw.art_kit import render_png  # noqa: E402
from combkit.draw.plate_mix import *  # noqa: E402,F401,F403
from combkit.draw.storm_fx import demo_face  # noqa: E402

OUT = HERE / "renders"
OUT.mkdir(exist_ok=True)
FACE = demo_face(600)
TINTS = (("#1E2A44", "#F2E6C8"), ("#3A1630", "#F7C6D0"), ("#10332B", "#BFE8D0"), ("#3A2A10", "#F6D98A"))
FACES = [duotone(FACE, d, l) for d, l in TINTS]
COLS = ("#5B7DB1", "#C9577A", "#4FA38A", "#D9A441")
WORD = (1, -2, 1, -2, 1)
RMAX = 0.35

# ---- 先算、assert
C, GEN = GF.gasket(GF.root_config((-1, 2, 2, 3)), 200)
assert (C[:, 0] <= 200).all() and len(C) > 100
A, B = DF.graeco(4)
assert DF.is_latin(A) and DF.is_latin(B) and DF.orthogonal(A, B)
PIECES, TN, PERM = braid_pieces(WORD)
assert sorted(PERM) == [1, 2, 3] and len(PIECES) == 3 * TN + len(WORD)
PTS = lineart_points(FACE, 160, dark=120, seed=211)
BARS = PF.persistence(PTS, RMAX, 2)                              # maxdim = 2 才有 H1
assert set(BARS) >= {0, 1} and len(BARS[0]) == len(PTS)


class Mix(Plate):
    pal = "NOCTURNE"
    plate, chapter = 211, 1
    title = "One face, four structures"
    sub = "plate_mix: packed_discs, braid_mob, mosaic, lineart_points"

    def art(self):
        ink = self.P["ink"]
        kw = dict(folder=OUT, prefix="_ex211_")
        # 左上：墊片
        self.add(pil_mob("gasket", lambda: packed_discs(C, GEN, FACES, COLS, size=1400), 3.7, "v1", **kw).move_to([-4.9, 1.9, 0]))
        # 右上：辮子
        X = lambda x: -1.2 + 5.6 * x / TN      # noqa: E731
        Y = lambda y: 1.9 + (2 - y) * 1.15     # noqa: E731
        g, _, pm = braid_mob(WORD, X, Y, [COLS[0], COLS[1], COLS[3]], width=11.0)
        self.add(g)
        for k in range(3):
            f = lambda k=k: face_tile(FACES[(0, 1, 3)[k]], 200, COLS[(0, 1, 3)[k]])      # noqa: E731
            self.add(pil_mob(f"b{k}", f, 0.85, "v1", k, **kw).move_to([-1.85, Y(k + 1), 0]),
                     pil_mob(f"b{k}", f, 0.85, "v1", k, **kw).move_to([5.05, Y(pm[k]), 0]))
        # 左下：希臘拉丁方陣
        tile = lambda i, j: face_tile(FACES[int(A[i, j])], 200, COLS[int(B[i, j])])        # noqa: E731
        self.add(pil_mob("graeco", lambda: mosaic(tile, 4, 4, 200, gap=10), 3.5, "v1", **kw).move_to([-4.9, -2.0, 0]))
        # 右下：點雲與條碼
        self.add(PSA.cloud_mob(PTS, (-1.4, -1.75), 1.25, ink, r=0.03))
        top = lambda bars, n: sorted(bars, key=lambda b: b[0] - min(b[1], 9))[:n]      # noqa: E731
        bars = PSA.barcode_mob({0: top(BARS[0], 20), 1: top(BARS[1], 16)}, 0.6, 3.6, -2.75, -0.45, RMAX,
                               [self.C(1), self.C(2)], gap=0.3, minlen=0.004)
        if bars is not None:
            self.add(bars)
        self.add(Text("H0", font=SANS, font_size=18).set_fill(self.C(1), 1).move_to([0.3, -1.0, 0]),
                 Text("H1", font=SANS, font_size=18).set_fill(self.C(2), 1).move_to([0.3, -2.2, 0]))


render_png(Mix, (1920, 1080), OUT / "ex211_plate_mix.png")
print("ex211_plate_mix.png")

# ---- 字的三種畫法（要有字型；沒有就略過）
try:
    words = ("示範", "頭像", "FACE", "字填滿剪影", "字沿著輪廓")
    canvas = Image.new("RGB", (1920, 1080), "#F1ECE2")
    n1 = word_fill(canvas, FACE, words, (60, 60, 620, 1020), cell=24, dark="#1A1A1A", light="#B9AE9A", thresh=150)
    n2 = word_outline(canvas, FACE, words, (680, 60, 1240, 1020), step=26, size=24, color="#A01830")
    D, M = tone_grid(FACE, 104, 58, frac=0.9)
    wp = weight_portrait(D, M, "示範頭像", "#1A1A1A").resize((640, 360), Image.LANCZOS)
    canvas.paste(wp, (1260, 360), wp)
    canvas.save(OUT / "ex211_type.png")
    print(f"ex211_type.png（剪影 {n1} 字、輪廓 {n2} 字）")
except (OSError, ImportError, AssertionError) as e:
    print("略過 ex211_type.png（缺字型）：", type(e).__name__, e)
