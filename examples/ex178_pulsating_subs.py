"""
範例 178：從場景做字幕檔（.srt）——combkit.pulsating_subs（pulsating_am 專案，1.196.0）。

一個兩句字幕的小場景（字幕都經過 pulsating_voice.say，字幕出現時開始念）：
空跑一次（不畫圖、不寫檔；時間和真的 render 一樣一格 1/30 秒往前走）→ 每句的開始時間與配音長度 → SRT。
第二句是數學式：$\\dot\\theta=\\omega-K\\cos\\theta$ 轉成「θ̇ = ω − K cos θ」。
配音用 pulsating_am 的快取（PAM_DATA\\voice；這兩句是 pulsating_voice --demo 念過的，不用連網）。

執行（在 combkit\\ 裡）：
    python -X utf8 examples/ex178_pulsating_subs.py      → examples\\ex178_subs.srt
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.argv = [sys.argv[0], "-m"]                     # manimlib 一 import 就讀命令列：照 720p（-m）的設定空跑

from manimlib import *  # noqa: E402,F401,F403

from combkit import pulsating_subs as SB           # noqa: E402
from combkit import pulsating_voice as PV          # noqa: E402
from combkit.draw.scene_base import ChuScene       # noqa: E402

LINE1 = ("兩個會脹縮的鄰居碰在一起，會發生什麼？",)
LINE2 = (r"$\dot\theta=\omega-K\cos\theta$", "，", r"$K\ge\omega$", " 時卡住")


class TwoLines(ChuScene):
    def construct(self):
        PV.say(self, *LINE1)
        dot = Circle(radius=0.6, color=YELLOW)
        self.play(GrowFromCenter(dot), run_time=1.0)
        PV.say(self, *LINE2)
        self.wait(1.0)


def main():
    data = SB.dry_run(TwoLines)
    a, b = data["lines"]
    assert data["fps"] == 30 and len(data["lines"]) == 2
    assert a["t"] == 0                                                        # 第一句：字幕開始淡入的同時開始念
    assert abs(b["t"] - (a["d"] + PV.PAD + 1.0)) < 2 / 30, b                  # 第一句念完＋留白 0.35 秒＋圓 1 秒（差不到兩格）
    assert SB.caption_text(b["parts"]) == "θ̇ = ω − K cos θ，K ≥ ω 時卡住"
    text = SB.srt(data["lines"])
    out = Path(__file__).with_name("ex178_subs.srt")
    out.write_text(text, encoding="utf-8")
    print(text)
    print(f"場景長 {data['total']:.2f} 秒；寫出 {out}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
