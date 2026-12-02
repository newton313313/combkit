"""
gillis_bias_draw.py（由 gillis_walk 的 codes\\utils\\gillis56_draw.py 同步） -- ManimGL drawing parts for the Gillis (1956) "Centrally biased discrete random walk" videos
(English only, B01-B08, codes/scenes56_en/). Numbers come from utils/gillis56.py; this file only draws.

(Relative paths in this file are relative to manim\\projects\\gillis_walk\\codes.)
Colours use the gillis_draw names, so theme_en (BLUEPRINT) recolours them: IN_C green = step toward the centre,
OUT_C orange = step away from it, HOME red = the origin, AX1 yellow / AX2 teal = first / second axis.

    site_line(M, unit=0.6)              sites -M..M on a line: VGroup(base, dots, labels); site_pt(sl, m) gives a point
    hop(sl, m, k, label_tex, color, up=True, font_size=22)
                                        curved arrow from site m to site k (above if up, else below) with a Tex label
    rule_arrows(sl, m, out_tex, in_tex) outward hop above, inward hop below, at site m (m != 0)
    zero_arrows(sl)                     the two grey 1/2 hops out of the origin
    log_axes(xd, yd, width, height, x_label, y_label)
                                        Axes in log10 units: xd = (a, b) decades, ticks labelled 10^k
    log_curve(ax, xs, ys, color)        polyline through (log10 x, log10 y)
    phase_axes(width, height)           (d, epsilon) plane, d = 1..8, epsilon in [-0.6, 0.6]
    phase_fill(ax)                      VGroup(recurrent region (green), transient region (orange), critical curve, dots)
"""
import math

import numpy as np
from manimlib import *

from combkit.draw import walk_draw as WD
from combkit.draw.gillis_turn_draw import HOME, LEFT_C, MUTED, RIGHT_C, V_STEP, WALKER

IN_C = WALKER
OUT_C = RIGHT_C
AX1 = YELLOW
AX2 = V_STEP
PUSH_C = LEFT_C


def site_line(M, unit=0.6, font_size=22, labels=True):
    base = Line((-M - 0.5) * unit * RIGHT, (M + 0.5) * unit * RIGHT).set_stroke(MUTED, 2)
    dots = VGroup(*[Dot(m * unit * RIGHT, radius=0.055).set_fill(GREY_A, 1) for m in range(-M, M + 1)])
    dots[M].set_fill(HOME, 1).scale(1.6)
    labs = VGroup()
    if labels:
        for m in range(-M, M + 1):
            labs.add(Tex(str(m), font_size=font_size).set_color(HOME if m == 0 else MUTED)
                     .next_to(m * unit * RIGHT, DOWN, buff=0.16))
    sl = VGroup(base, dots, labs)
    sl.M = M
    return sl


def site_pt(sl, m):
    dots = sl[1]
    M = sl.M
    step = dots[1].get_center() - dots[0].get_center()
    return dots[M].get_center() + m * step


def hop(sl, m, k, label_tex, color, up=True, font_size=22, buff=0.1):
    a, b = site_pt(sl, m), site_pt(sl, k)
    off = (0.12 if up else -0.42) * UP
    ang = (-1 if (k > m) == up else 1) * PI * 0.6
    arr = CurvedArrow(a + off, b + off, angle=ang).set_color(color).set_stroke(width=3)
    lab = Tex(label_tex, font_size=font_size).set_color(color)
    lab.next_to(arr, UP if up else DOWN, buff=buff)
    return VGroup(arr, lab)


def rule_arrows(sl, m, out_tex, in_tex, font_size=22):
    s = 1 if m > 0 else -1
    return VGroup(hop(sl, m, m + s, out_tex, OUT_C, True, font_size), hop(sl, m, m - s, in_tex, IN_C, False, font_size))


def zero_arrows(sl, font_size=22):
    return VGroup(hop(sl, 0, 1, r"\tfrac12", GREY_A, True, font_size), hop(sl, 0, -1, r"\tfrac12", GREY_A, True, font_size))


def log_axes(xd, yd, width=6.0, height=4.0, x_label=None, y_label=None, font_size=20):
    xt = list(range(xd[0], xd[1] + 1))
    yt = list(range(yd[0], yd[1] + 1))
    return WD.plot_axes((xd[0], xd[1] + 0.25, 1), (yd[0], yd[1] + 0.25, 1), width=width, height=height,
                        x_ticks=xt, y_ticks=yt, x_tick_labels=[f"10^{{{k}}}" for k in xt],
                        y_tick_labels=[f"10^{{{k}}}" for k in yt], font_size=font_size,
                        x_label=x_label, y_label=y_label)


def log_curve(ax, xs, ys, color, width=3):
    pts = [ax.c2p(math.log10(x), math.log10(y)) for x, y in zip(xs, ys)]
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


def phase_axes(width=6.0, height=4.0, font_size=20):
    return WD.plot_axes((0.5, 8.6, 1), (-0.6, 0.65, 0.2), width=width, height=height, x_ticks=range(1, 9),
                        y_ticks=(-0.5, 0, 0.5), y_tick_labels=[r"-\tfrac12", "0", r"\tfrac12"], font_size=font_size,
                        x_label="d", y_label=r"\epsilon")


def eps_c(d):
    return (d - 2) / (2 * d)


def phase_fill(ax, dmax=8):
    ds = np.linspace(1, dmax, 80)
    crit = [ax.c2p(d, eps_c(d)) for d in ds]
    top = Polygon(*crit, ax.c2p(dmax, 0.6), ax.c2p(1, 0.6)).set_stroke(width=0).set_fill(IN_C, 0.22)
    bot = Polygon(*crit, ax.c2p(dmax, -0.6), ax.c2p(1, -0.6)).set_stroke(width=0).set_fill(OUT_C, 0.22)
    curve = VMobject().set_points_smoothly(crit).set_stroke(HOME, 3)
    dots = VGroup(*[Dot(ax.c2p(d, eps_c(d)), radius=0.06).set_fill(HOME, 1) for d in range(1, dmax + 1)])
    return VGroup(top, bot, curve, dots)
