"""
範例 47：短片當舞者（harterart《萬花筒之舞》的做法，combkit.sprite_dance；不需要 manim）

先用 numpy 畫兩段黑底發光的小短片（5 瓣與 7 瓣的玫瑰線，畫出來再轉一圈），
再讓四個舞者在 6 秒裡跑過畫面、放大縮小、變色、震動、旋轉、飛出畫面。

在 examples/ 資料夾裡執行：
    python ex47_sprite_dance.py         → runs/ex47_sprite_dance.mp4（相對於 examples/ 的上一層，640×360）
"""
import math
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np  # noqa: E402
from PIL import Image, ImageDraw  # noqa: E402

from combkit import sprite_dance as SD  # noqa: E402

RUNS = Path(__file__).resolve().parents[1] / "runs"


def rose_clip(path, petals, color, n_build=30, n_spin=40, R=360):
    """玫瑰線 r = cos(petals θ)：前 n_build 格畫出來，後 n_spin 格轉 2π/petals（轉完和開頭一樣，正好循環）。"""
    th = np.linspace(0, 2 * np.pi, 800)
    frames = []
    for f in range(n_build + n_spin):
        u = min(f / n_build, 1.0)
        rot = 0 if f < n_build else (f - n_build) / n_spin * 2 * np.pi / petals
        m = int(len(th) * u) + 1
        r = 0.45 * R * np.cos(petals * th[:m])
        xy = list(zip(R / 2 + r * np.cos(th[:m] + rot), R / 2 + r * np.sin(th[:m] + rot)))
        im = Image.new("RGB", (R, R))
        if len(xy) > 1:
            ImageDraw.Draw(im).line(xy, fill=color, width=3)
        frames.append(np.asarray(im))
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{R}x{R}", "-r", "30", "-i", "-",
                    "-c:v", "libx264", "-crf", "16", "-pix_fmt", "yuv420p", str(path)], input=np.stack(frames).tobytes(), check=True)
    return path, n_build / 30, (n_build + n_spin - 1) / 30


def main():
    RUNS.mkdir(exist_ok=True)
    meta = {1: rose_clip(RUNS / "ex47_rose5.mp4", 5, (125, 249, 255)), 2: rose_clip(RUNS / "ex47_rose7.mp4", 7, (255, 94, 219))}
    clips = SD.ClipCache(lambda i: meta[i], crop=None)
    S = [SD.Sprite(1, 0, 6, (640, 360), lambda t: 380 * (1 + 0.08 * math.sin(3 * t)), build=True, hue=lambda t: 40 * t),  # 中央長出、呼吸、換色
         SD.Sprite(2, 0.5, 6, lambda t: (-150 + 300 * t, 200 + 80 * math.sin(2 * t)), 220, ang=lambda t: 90 * t),       # 從左飄到右、飛出畫面
         SD.Sprite(2, 1.0, 6, (1000, 520), lambda t: 60 * math.exp(0.55 * t), hue=180, alpha=lambda t: 1 - SD.ease((t - 4) / 1)),  # 越長越大
         SD.Sprite(1, 2.0, 6, (300, 540), 160, shake=lambda t: 14 * math.exp(-(t % 0.6) / 0.12), hue=90)]               # 每 0.6 秒震一下
    out = SD.render_video(RUNS / "ex47_sprite_dance.mp4", S, total=6, clips=clips, k=0.5)
    print("完成：", out)


if __name__ == "__main__":
    main()
