"""
transition_sheet.py —— 轉場總覽圖：從 ex220 的影片與時刻表，每個轉場抽幾格拼成一張圖

在 combkit/ 裡執行：
    python tools/transition_sheet.py 影片.mp4 時刻表.json TRANSITIONS.png              （10×10，每個轉場自動挑一格）
    python tools/transition_sheet.py 影片.mp4 時刻表.json TRANSITIONS.png --phase 0.35 （改成固定抽 35% 那一格）
    python tools/transition_sheet.py 影片.mp4 時刻表.json out_dir --family             （每類一張：10 列 × 3 格，25%、50%、75%）
時刻表是 examples/renders/ex220_times_<類別>.json（ex220 播完會寫）。需要 ffmpeg 與 Pillow。
"""
import argparse
import numpy as np
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

FONT = Path(r"C:\Windows\Fonts\msjh.ttc")
FAMILIES = ["擦除", "遮板", "光圈", "推移", "縮放", "翻轉", "溶解", "粒子", "扭曲", "故障"]


def grab(video, t, out, width):
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-ss", f"{t:.3f}", "-i", str(video), "-frames:v", "1",
                    "-vf", f"scale={width}:-2", str(out)], check=True)
    return Image.open(out).convert("RGB")


def best_frame(video, e, tmp, width, phases=(0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85)):
    """在轉場中挑「最看得出在做什麼」的一格：和轉場前、轉場後兩頁都差最多（兩者取小），乘上對比。
    遮板全關上的那一格（一片底色）和頁面差不多，分數低，不會被挑到。"""
    def arr(im):
        return np.asarray(im, dtype=float) / 255
    a0 = arr(grab(video, max(e["start"] - 0.05, 0), tmp / f"{e['num']}_a.png", width))
    a1 = arr(grab(video, e["end"] + 0.05, tmp / f"{e['num']}_b.png", width))
    best, best_s = None, -1.0
    for ph in phases:
        im = grab(video, e["start"] + ph * (e["end"] - e["start"]), tmp / f"{e['num']}_{ph}.png", width)
        x = arr(im)
        sc = min(np.abs(x - a0).mean(), np.abs(x - a1).mean()) * (0.05 + x.mean(axis=2).std())   # 整片單色的一格對比是 0，不挑
        if sc > best_s:
            best, best_s = im, sc
    return best


def font(size):
    try:
        return ImageFont.truetype(str(FONT), size)
    except OSError:
        return ImageFont.load_default()


def label(img, text, size=20):
    d = ImageDraw.Draw(img)
    f = font(size)
    w = d.textlength(text, font=f)
    d.rectangle([0, 0, w + 12, size + 10], fill=(0, 0, 0))
    d.text((6, 3), text, fill=(255, 255, 255), font=f)
    return img


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("video")
    ap.add_argument("times")
    ap.add_argument("out")
    ap.add_argument("--family", action="store_true")
    ap.add_argument("--phase", type=float, default=None, help="固定抽這個比例的那一格；不給就每個轉場自動挑")
    ap.add_argument("--width", type=int, default=320)
    a = ap.parse_args()
    times = json.loads(Path(a.times).read_text(encoding="utf-8"))
    tmp = Path(tempfile.mkdtemp())
    if not a.family:
        tiles = []
        for e in times:
            if a.phase is None:
                im = best_frame(a.video, e, tmp, a.width)
            else:
                im = grab(a.video, e["start"] + a.phase * (e["end"] - e["start"]), tmp / f"{e['num']}.png", a.width)
            tiles.append(label(im, f"{e['num']:03d} {e['zh']}"))
        cols = 10
        rows = (len(tiles) + cols - 1) // cols
        w, h = tiles[0].size
        sheet = Image.new("RGB", (cols * w, rows * h), (20, 20, 20))
        for i, im in enumerate(tiles):
            sheet.paste(im, ((i % cols) * w, (i // cols) * h))
        sheet.save(a.out)
        print(a.out)
        return
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for fi, fam in enumerate(FAMILIES):
        group = [e for e in times if (e["num"] - 1) // 10 == fi]
        if not group:
            continue
        tiles = []
        for e in group:
            row = []
            for ph in (0.25, 0.5, 0.75):
                t = e["start"] + ph * (e["end"] - e["start"])
                im = grab(a.video, t, tmp / f"{e['num']}_{ph}.png", a.width)
                row.append(label(im, f"{e['num']:03d} {e['zh']} {int(ph * 100)}%", 16))
            tiles.append(row)
        w, h = tiles[0][0].size
        sheet = Image.new("RGB", (3 * w, len(tiles) * h), (20, 20, 20))
        for r, row in enumerate(tiles):
            for c, im in enumerate(row):
                sheet.paste(im, (c * w, r * h))
        p = out / f"family_{fi + 1:02d}_{fam}.png"
        sheet.save(p)
        print(p)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
