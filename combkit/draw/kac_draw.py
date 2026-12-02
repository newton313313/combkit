# 由 combkit/tools/sync_from_kac_telegraph.py 從 etudiant/topics/kac_telegraph 的 codes/utils/kac_draw.py 複製；請改那份再同步。
"""
kac_draw.py —— Kac 電報方程系列的調色盤與畫圖元件（ManimGL 1.7.2）

調色盤「電報黃銅」（背景 #14181F 寫在 custom_config.yml）：
  RIGHT   #F2A541 琥珀    正往右跑的粒子、F⁺
  LEFT    #3FB8AF 青綠    正往左跑的粒子、F⁻
  TELE    #EDE6D6 象牙    電報方程的解 F、主曲線
  HEAT    #B39DDB 淡紫    熱方程、擴散、墨水
  WAVE    #8FB8DE 霧藍    波動方程、琴弦、a = 0
  CONE    #E4572E 珊瑚    光錐 |x| = vt、Poisson 碰撞時刻、原子（沒撞過的粒子）、筆誤
  GRID    #5B6573 石板灰  軸、格線、次要文字
  GOOD    #9BC53D 草綠    「核對通過」、相等
規則：方向永遠用 RIGHT／LEFT 兩色；光錐永遠用 CONE 虛線；熱方程永遠 HEAT 虛線。

元件：
  cone_axes(x_max, t_max, width, height)：時空圖（x 橫、t 縱），回傳 Axes
  cone_lines(axes, t_max, v=1)：兩條光錐虛線 x = ±vt
  line_axes(x_range, y_range, width, height)：一般函數圖的座標軸（不畫刻度數字，自己加）
  curve(axes, xs, ys, color, width)：一條折線（≤ 400 點自動抽樣）
  particle(color, direction)：一顆粒子（圓點＋方向小箭頭）；direction = ±1
  walker_track(n, length)：一維格點軌道（刻度）
  clock_ticks(times, axes_or_line, y, color)：Poisson 碰撞時刻的短豎線
  label_box(*parts)：圓角框裡的混排文字（中文＋$數學$）
"""
from __future__ import annotations

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

RIGHT_C = "#F2A541"
LEFT_C = "#3FB8AF"
TELE = "#EDE6D6"
HEAT = "#B39DDB"
WAVE = "#8FB8DE"
CONE = "#E4572E"
GRID = "#5B6573"
GOOD = "#9BC53D"
PALETTE = dict(RIGHT=RIGHT_C, LEFT=LEFT_C, TELE=TELE, HEAT=HEAT, WAVE=WAVE, CONE=CONE, GRID=GRID, GOOD=GOOD)


def line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0):
    ax = Axes(x_range=list(x_range), y_range=list(y_range), width=width, height=height,
              axis_config={"include_tip": False, "stroke_width": 2, "stroke_color": GRID})
    return ax


def cone_axes(x_max=3.0, t_max=3.0, width=7.0, height=4.5):
    return line_axes((-x_max, x_max, 1), (0, t_max, 1), width, height)


def cone_lines(axes, t_max, v=1.0, color=CONE):
    return VGroup(*[DashedLine(axes.c2p(0, 0), axes.c2p(s * v * t_max, t_max), dash_length=0.08)
                    .set_stroke(color, 2.5) for s in (1, -1)])


def curve(axes, xs, ys, color=TELE, width=3.5):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    if len(xs) > 400:
        idx = np.linspace(0, len(xs) - 1, 400).astype(int)
        xs, ys = xs[idx], ys[idx]
    return VMobject().set_points_as_corners([axes.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, width)


def particle(color=RIGHT_C, direction=1, radius=0.11):
    dot = Dot(radius=radius).set_fill(color, 1).set_stroke(width=0)
    arr = Arrow(ORIGIN, 0.42 * RIGHT * direction, buff=0, stroke_width=4,
                max_tip_length_to_length_ratio=0.45).set_color(color)
    arr.next_to(dot, UP, buff=0.06)
    return VGroup(dot, arr)


def walker_track(n=10, length=10.0, color=GRID):
    line = Line(LEFT * length / 2, RIGHT * length / 2).set_stroke(color, 2)
    ticks = VGroup(*[Line(UP * 0.08, DOWN * 0.08).move_to(line.point_from_proportion(k / (2 * n))).set_stroke(color, 2)
                     for k in range(2 * n + 1)])
    return VGroup(line, ticks)


def clock_ticks(xs_scene, y=0.0, color=CONE, h=0.18):
    """在畫面座標 x（已換算好）處畫短豎線。"""
    return VGroup(*[Line(np.array([x, y - h, 0]), np.array([x, y + h, 0])).set_stroke(color, 3) for x in xs_scene])


def label_box(*parts, font_size=28, color=WHITE, frame=GRID):
    txt = mixed(*parts, font_size=font_size, color=color)
    box = SurroundingRectangle(txt, buff=0.18).set_stroke(frame, 1.5).set_fill("#1E2430", 0.9)
    return VGroup(box, txt)
