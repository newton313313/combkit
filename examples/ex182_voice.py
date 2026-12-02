"""
範例 182：自動配音（combkit/voice.py）。旁白寫在程式裡，語音自動合成、快取，動畫長度配合語音，畫面底部有字幕，
渲染完在影片旁寫出同名 .srt。

在 examples\\ 資料夾裡執行（720p）：
    manimgl ex182_voice.py VoiceDemo -w -m
- 語音：edge-tts（要連網、第一次合成；之後用 voice_cache\\ 的快取）。沒網路時自動改用 Windows 內建語音。
- 只想排版試跑、不要聲音：先設環境變數 COMBKIT_VOICE=0。
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit.voice import VoiceMixin  # noqa: E402


class VoiceDemo(VoiceMixin, Scene):
    SUBTITLE = True

    def construct(self):
        circle = Circle(radius=2, color=BLUE)
        dot = Dot(circle.point_from_proportion(0), color=YELLOW)

        with self.voice("先畫一個半徑是二的圓。") as v:
            self.play(ShowCreation(circle), run_time=v.duration)        # 畫圓的時間＝這句的長度

        with self.voice("圓上的點，到圓心的距離都一樣。") as v:
            self.play(FadeIn(dot), run_time=0.5)
            self.play(MoveAlongPath(dot, circle), run_time=v.left())   # 剩下的時間讓點繞一圈

        eq = Tex(R"x^2+y^2=4").to_edge(UP)
        with self.voice("所以圓的方程式是 $x^2+y^2=4$。"):               # $...$ 自動轉成中文念法
            self.play(Write(eq))

        with self.voice("面積是 $\\pi r^2$，也就是四 pi。", speak="面積是 pi r 平方，也就是四 pi。"):
            self.play(circle.animate.set_fill(BLUE, 0.4))              # 念法和字幕不同時用 speak=

        self.say("這樣就完成了。")
        self.play(FadeOut(VGroup(circle, dot, eq)))
