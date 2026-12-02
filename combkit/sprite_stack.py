"""
sprite_stack —— sprite stacking（疊切片的假 3D 像素圖）：四視圖 → 切片條 → 任意角度的轉盤圖（numpy＋Pillow，不需要 manim）

來源與授權：本檔前半（到「combkit 的補充」那一行為止）幾乎原封不動取自
Daniel White 的 sprite-stacking（https://github.com/danielwh2/sprite-stacking，commit 6fecdfd，MIT 授權，
全文見同資料夾的 sprite_stack_LICENSE.txt）的 scripts/views_to_slices.py；互動檢視器樣板是 sprite_stack_viewer.html。
改動只有三處：本說明、檢視器樣板的檔名、檔尾的 __main__（沒有參數時跑自我測試）。

做法：
  1. 四個正投影視圖排成一列：TOP（往下看，物件前方朝下）、SIDE（前方朝左）、FRONT、BACK，白底、1px 深色外框、同一比例。
  2. 雕刻（visual hull）：一個體素只有在四個視圖都蓋到它時才留下；--round（round_=True）把每層裁成橢圓（塔、瓶、球）。
  3. 切片：由地面往上切成一層層俯視圖，排成一條 PNG（地面在最左）。
  4. 渲染：每層轉同一個角度、垂直壓成 squash（0.75）、每層往上抬 spacing（1 px），由下往上疊。

用法（Python）：
    from combkit.sprite_stack import views_to_slices, make_sheet, turntable_frames, save_turntable_gif
    sheet = make_sheet([top, side, front, back])      # 四個 RGBA numpy 陣列（原生像素）→ 一張 4 視圖圖
    vol, views = views_to_slices(sheet, slices=side.shape[0] + 2, round_=True)
    save_turntable_gif(vol, "spin.gif", frames=48, scale=6)

用法（命令列，和原作相同）：
    python -m combkit.sprite_stack views.png slices.png --slices 36 --preview check.png --html viewer.html
    python -m combkit.sprite_stack                        # 不給參數：自我測試

畫四視圖的要點（原作 SKILL.md 的經驗）：視圖裡不要畫光影（轉起來會變成跟著轉的暗線，交給 shade）；
同一處的顏色在各視圖要一致；細部至少 2 px 寬，1 px 的柱子轉動時會閃；凹洞雕不出來。
ManimGL 的轉盤物件在 combkit.draw.sprite_stack_draw。
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import math
from collections import deque
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw


def remove_background(rgba: np.ndarray, tol: int = 28) -> np.ndarray:
    """Return RGBA array with transparent background.

    Keeps existing alpha when the sheet is already transparent; otherwise flood-fills
    from the outer border against the median corner color so interior highlights stay intact.
    """
    h, w = rgba.shape[:2]
    if (rgba[..., 3] < 128).mean() > 0.05:
        out = rgba.copy()
        out[..., 3] = np.where(out[..., 3] >= 128, 255, 0)
        return out

    rgb = rgba[..., :3].astype(np.int16)
    corners = np.array([rgb[0, 0], rgb[0, w - 1], rgb[h - 1, 0], rgb[h - 1, w - 1]])
    bg = np.median(corners, axis=0)
    close = np.abs(rgb - bg).max(axis=-1) <= tol

    bg_mask = np.zeros((h, w), dtype=bool)
    q: deque[tuple[int, int]] = deque()
    for x in range(w):
        if close[0, x] and not bg_mask[0, x]:
            bg_mask[0, x] = True
            q.append((0, x))
        if close[h - 1, x] and not bg_mask[h - 1, x]:
            bg_mask[h - 1, x] = True
            q.append((h - 1, x))
    for y in range(1, h - 1):
        if close[y, 0] and not bg_mask[y, 0]:
            bg_mask[y, 0] = True
            q.append((y, 0))
        if close[y, w - 1] and not bg_mask[y, w - 1]:
            bg_mask[y, w - 1] = True
            q.append((y, w - 1))

    while q:
        y, x = q.popleft()
        if y > 0 and close[y - 1, x] and not bg_mask[y - 1, x]:
            bg_mask[y - 1, x] = True
            q.append((y - 1, x))
        if y + 1 < h and close[y + 1, x] and not bg_mask[y + 1, x]:
            bg_mask[y + 1, x] = True
            q.append((y + 1, x))
        if x > 0 and close[y, x - 1] and not bg_mask[y, x - 1]:
            bg_mask[y, x - 1] = True
            q.append((y, x - 1))
        if x + 1 < w and close[y, x + 1] and not bg_mask[y, x + 1]:
            bg_mask[y, x + 1] = True
            q.append((y, x + 1))

    out = rgba.copy()
    out[bg_mask, 3] = 0
    out[~bg_mask, 3] = 255
    return out


def find_views(sheet: np.ndarray, order: str = "auto") -> list[np.ndarray]:
    """Locate the four views [top, side, front, back], dropping tiny specks and text labels."""
    solid = sheet[..., 3] >= 128
    h, w = solid.shape
    dilate_steps = max(2, min(6, round(min(h, w) / 260)))
    grown = solid.copy()
    for _ in range(dilate_steps):
        g = grown.copy()
        g[1:] |= grown[:-1]
        g[:-1] |= grown[1:]
        g[:, 1:] |= grown[:, :-1]
        g[:, :-1] |= grown[:, 1:]
        grown = g

    seen = np.zeros_like(solid)
    boxes: list[tuple[int, int, int, int, int]] = []
    for y0, x0 in zip(*np.nonzero(grown)):
        if seen[y0, x0]:
            continue
        stack = [(int(y0), int(x0))]
        seen[y0, x0] = True
        min_x = max_x = int(x0)
        min_y = max_y = int(y0)
        count = 0
        while stack:
            y, x = stack.pop()
            count += 1
            if x < min_x:
                min_x = x
            if x > max_x:
                max_x = x
            if y < min_y:
                min_y = y
            if y > max_y:
                max_y = y
            if y + 1 < h and grown[y + 1, x] and not seen[y + 1, x]:
                seen[y + 1, x] = True
                stack.append((y + 1, x))
            if y > 0 and grown[y - 1, x] and not seen[y - 1, x]:
                seen[y - 1, x] = True
                stack.append((y - 1, x))
            if x + 1 < w and grown[y, x + 1] and not seen[y, x + 1]:
                seen[y, x + 1] = True
                stack.append((y, x + 1))
            if x > 0 and grown[y, x - 1] and not seen[y, x - 1]:
                seen[y, x - 1] = True
                stack.append((y, x - 1))
        if count > 40:
            boxes.append((min_x, min_y, max_x + 1, max_y + 1, count))

    if not boxes:
        raise ValueError("No foreground drawings found. Check --bg-tol or image alpha.")

    big = max((b[2] - b[0]) * (b[3] - b[1]) for b in boxes)
    boxes = [b for b in boxes if (b[2] - b[0]) * (b[3] - b[1]) >= 0.14 * big]
    # Reading order: cluster into rows by vertical midpoint, then left to right
    row_band = max(1.0, h / 2.2)
    boxes.sort(key=lambda b: (round((b[1] + b[3]) / 2 / row_band), b[0]))

    if len(boxes) != 4:
        summary = [(b[0], b[1], b[2] - b[0], b[3] - b[1]) for b in boxes]
        raise ValueError(
            f"Found {len(boxes)} drawings {summary}, expected 4 (top, side, front, back). "
            "Check spacing between views or adjust --bg-tol."
        )

    views: list[np.ndarray] = []
    for x0, y0, x1, y1, _ in boxes:
        v = sheet[y0:y1, x0:x1].copy()
        ys, xs = np.nonzero(v[..., 3] >= 128)
        v = v[ys.min() : ys.max() + 1, xs.min() : xs.max() + 1]
        v[..., 3] = np.where(v[..., 3] >= 128, 255, 0)
        views.append(v)

    if order == "reading":
        return views

    # Pick the (top, side) pair whose sizes agree: top length = side length, top width = front
    # width, side height = front height. Aspect alone misreads tall props (trees, towers).
    def err(t: int, s: int) -> float:
        tv, sv = views[t], views[s]
        rest = [views[i] for i in range(4) if i not in (t, s)]
        e = abs(math.log(tv.shape[0] / sv.shape[1]))
        e += sum(abs(math.log(tv.shape[1] / f.shape[1])) + abs(math.log(sv.shape[0] / f.shape[0])) for f in rest) / 2
        return e

    pairs = [(t, s) for t in range(4) for s in range(4) if t != s]
    best = min(err(t, s) for t, s in pairs)
    # ponytail: 0.1 log-tolerance ~ 10% size slack; reading order wins any near-tie
    t, s = next(p for p in pairs if err(*p) <= best + 0.1)
    rest = [views[i] for i in range(4) if i not in (t, s)]
    return [views[t], views[s], rest[0], rest[1]]


def strip_outline(v: np.ndarray, dark: int = 70) -> np.ndarray:
    """Replace 1px dark outer contour pixels with their interior neighbor's color."""
    if dark <= 0:
        return v
    m = v[..., 3] > 0
    pad = np.pad(m, 1)
    # 8-neighbour: an outline pixel in a concave corner (stem under a cap) touches empty space only diagonally
    edge = m & ~(
        pad[:-2, 1:-1] & pad[2:, 1:-1] & pad[1:-1, :-2] & pad[1:-1, 2:]
        & pad[:-2, :-2] & pad[:-2, 2:] & pad[2:, :-2] & pad[2:, 2:]
    )
    line = edge & (v[..., :3].astype(int).sum(-1) / 3 < dark)
    out = v.copy()
    for y, x in zip(*np.nonzero(line)):
        for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            yy, xx = y + dy, x + dx
            if 0 <= yy < m.shape[0] and 0 <= xx < m.shape[1] and m[yy, xx] and not line[yy, xx]:
                out[y, x] = v[yy, xx]
                break
    return out


def one_palette(views: list[np.ndarray], n: int) -> list[np.ndarray]:
    """Quantize all four views onto one shared palette of n colors without dithering."""
    if n <= 0:
        return views
    px = np.concatenate([v[v[..., 3] > 0][:, :3] for v in views])
    px = np.unique(px // 6 * 6 + 3, axis=0).astype(np.uint8)
    pal_img = Image.fromarray(px.reshape(1, -1, 3)).quantize(
        min(n, len(px)), method=Image.MEDIANCUT, dither=Image.NONE
    )
    k = min(n, len(px))
    pal = np.array(pal_img.getpalette()[: k * 3]).reshape(-1, 3)
    out: list[np.ndarray] = []
    for v in views:
        q = v.copy()
        rgb = v[..., :3].astype(np.int32)
        dist = ((rgb[..., None, :] - pal[None, None, :, :]) ** 2).sum(-1)
        q[..., :3] = pal[dist.argmin(-1)]
        out.append(q)
    return out


def fit(v: np.ndarray, w: int, h: int) -> np.ndarray:
    return np.array(Image.fromarray(v).resize((max(1, w), max(1, h)), Image.NEAREST))


def edge_colour(view: np.ndarray, row: int, i: int):
    xs = np.nonzero(view[row, :, 3])[0]
    return None if len(xs) == 0 else view[row, min(max(i, int(xs[0])), int(xs[-1])), :3]


def match_top(top: np.ndarray, side: np.ndarray) -> str:
    """Return 'down' or 'up' so dark cabin/window pixels sit over the tallest span of the side view."""
    tall = (side[..., 3] > 0).sum(0)
    tall = np.interp(np.linspace(0, len(tall) - 1, top.shape[0]), np.arange(len(tall)), tall)
    tall_mask = tall >= 0.8 * tall.max()
    dark = ((top[..., :3].astype(int).sum(-1) < 240) & (top[..., 3] > 0)).mean(1)
    return "down" if (dark * tall_mask).sum() >= (dark[::-1] * tall_mask).sum() else "up"


def _edge_row(view: np.ndarray, row: int, length: int) -> np.ndarray | None:
    xs = np.nonzero(view[row, :, 3])[0]
    if len(xs) == 0:
        return None
    idx = np.clip(np.arange(length), int(xs[0]), int(xs[-1]))
    return view[row, idx, :3]


def carve(
    top: np.ndarray,
    side: np.ndarray,
    front: np.ndarray,
    back: np.ndarray,
    shade: float = 0.0,
    round_: bool = False,
) -> np.ndarray:
    """Visual-hull carve into slices [z, y, x, rgba], z=0 on the ground."""
    L, W = top.shape[:2]
    H = side.shape[0]
    top_mask = top[..., 3] > 0
    occ = np.zeros((H, L, W), dtype=bool)
    yy_grid = xx_grid = None
    for z in range(H):
        r = H - 1 - z
        along = side[r, :, 3] > 0
        across = (front[r, :, 3] > 0) | (back[r, :, 3] > 0)
        occ[z] = top_mask & along[:, None] & across[None, :]
        if round_ and along.any() and across.any():
            # Lathe: clip the row to the ellipse its side and front spans describe. The hull alone
            # gives (widest top disk) & (square), so a tower narrower than its base carves square.
            ys, xs = np.nonzero(along)[0], np.nonzero(across)[0]
            if not (along[ys[0] : ys[-1] + 1].all() and across[xs[0] : xs[-1] + 1].all()):
                continue  # a gap in the row means separate posts, ropes or legs: keep them square
            if yy_grid is None:
                yy_grid, xx_grid = np.mgrid[0:L, 0:W]
            ry, rx = (ys[-1] - ys[0]) / 2 + 0.5, (xs[-1] - xs[0]) / 2 + 0.5
            occ[z] &= ((yy_grid - (ys[0] + ys[-1]) / 2) / ry) ** 2 + ((xx_grid - (xs[0] + xs[-1]) / 2) / rx) ** 2 < 1

    vol = np.zeros((H, L, W, 4), dtype=np.uint8)
    covered = np.zeros((L, W), dtype=bool)
    ix = np.arange(W)[None, :].repeat(L, 0)
    iy = np.arange(L)[:, None].repeat(W, 1)
    top_rgb = top[..., :3]

    for z in range(H - 1, -1, -1):
        r = H - 1 - z
        above = covered.copy()
        o = occ[z]
        covered |= o
        if not o.any():
            continue
        d = np.stack(
            [
                ix - np.maximum.accumulate(np.where(~o, ix, -1), axis=1),
                np.minimum.accumulate(np.where(~o, ix, W)[:, ::-1], axis=1)[:, ::-1] - ix,
                iy - np.maximum.accumulate(np.where(~o, iy, -1), axis=0),
                np.minimum.accumulate(np.where(~o, iy, L)[::-1], axis=0)[::-1] - iy,
            ]
        )
        face, depth = d.argmin(0), d.min(0)
        # Higher slices within 2px, corners included: views disagree by 1-2px at colour boundaries.
        pad_a = np.pad(above, 2)
        near_above = np.zeros_like(above)
        for dy in range(5):
            for dx in range(5):
                near_above |= pad_a[dy : dy + L, dx : dx + W]

        # Vectorized per-voxel colouring (matches scalar carve logic exactly)
        is_steep_step = (~above) & (depth <= 2) & near_above
        use_top = (~above) & (~is_steep_step)
        if z + 1 < H:
            use_above = above & (depth > 2) & (vol[z + 1, :, :, 3] > 0)
        else:
            use_above = np.zeros((L, W), dtype=bool)

        side_row = _edge_row(side, r, L)
        back_row = _edge_row(back, r, W)
        front_row = _edge_row(front, r, W)

        edge_rgb = top_rgb.copy()
        if side_row is not None:
            m = face < 2
            edge_rgb[m] = np.broadcast_to(side_row[:, None, :], (L, W, 3))[m]
        if back_row is not None:
            m = face == 2
            edge_rgb[m] = np.broadcast_to(back_row[None, :, :], (L, W, 3))[m]
        if front_row is not None:
            m = face > 2
            edge_rgb[m] = np.broadcast_to(front_row[None, :, :], (L, W, 3))[m]

        slice_rgb = np.where(use_top[..., None], top_rgb, edge_rgb)
        if z + 1 < H:
            slice_rgb = np.where(use_above[..., None], vol[z + 1, :, :, :3], slice_rgb)

        if shade:
            shade_mask = (above | is_steep_step) & (depth <= 2) & o
            if shade_mask.any():
                factor = 1.0 - shade * (1.0 - z / max(H - 1, 1)) - shade * 0.4
                shaded = np.clip(slice_rgb[shade_mask].astype(float) * factor, 0, 255).astype(np.uint8)
                slice_rgb = slice_rgb.copy()
                slice_rgb[shade_mask] = shaded

        vol[z, o, :3] = slice_rgb[o]
        vol[z, o, 3] = 255
    return vol


def views_to_slices(
    sheet: np.ndarray,
    *,
    slices: int | None = None,
    top_nose: str = "auto",
    side_nose: str = "left",
    order: str = "auto",
    colours: int = 24,
    shade: float = 0.2,
    dark_thresh: int = 70,
    bg_tol: int = 28,
    round_: bool = False,
) -> tuple[np.ndarray, list[np.ndarray]]:
    clean = remove_background(sheet, tol=bg_tol)
    raw_views = find_views(clean, order=order)
    top, side, front, back = raw_views

    if side_nose == "left":
        side_aligned = side[:, ::-1]
    else:
        side_aligned = side

    # Determine target pixel grid (L, W, H)
    raw_h = side.shape[0]
    if slices is None:
        # Auto-downscale high-res AI sheets while leaving native pixel art untouched
        target_h = 36 if raw_h > 64 else raw_h
    elif slices == 0:
        target_h = raw_h
    else:
        target_h = slices

    if target_h != raw_h:
        L = max(4, round(target_h * side.shape[1] / side.shape[0]))
        W = max(4, round(L * top.shape[1] / top.shape[0]))
        H = target_h
        top = fit(top, W, L)
        side_aligned = fit(side_aligned, L, H)
        front = fit(front, W, H)
        back = fit(back, W, H)
    else:
        L, W = top.shape[:2]
        H = max(2, round(side.shape[0] * L / side.shape[1]))
        side_aligned = fit(side_aligned, L, H)
        front = fit(front, W, H)
        back = fit(back, W, H)

    # Back view is seen from behind (+y -> -y), mirror x to match top view's x axis
    back_aligned = back[:, ::-1]

    cleaned = [strip_outline(v, dark=dark_thresh) for v in (top, side_aligned, front, back_aligned)]
    top, side_aligned, front, back_aligned = one_palette(cleaned, colours)

    if top_nose == "auto":
        top_nose = match_top(top, side_aligned)
    if top_nose == "up":
        top = top[::-1]

    vol = carve(top, side_aligned, front, back_aligned, shade=shade, round_=round_)
    display_views = [
        top,
        side_aligned[:, ::-1] if side_nose == "left" else side_aligned,
        front,
        back_aligned[:, ::-1],
    ]
    return vol, display_views


def render_stack_image(
    vol: np.ndarray,
    angle_deg: float,
    squash: float = 0.75,
    spacing: float = 1.0,
    shadow: bool = True,
    outline: bool = True,
) -> Image.Image:
    """Render one crisp 1x art-pixel frame of the stacked volume for visual verification."""
    n, h, w = vol.shape[:3]
    diag = int(math.ceil(math.hypot(w, h))) + 8
    lift_max = int(math.ceil((n - 1) * spacing))
    cw = diag + 12
    ch = int(math.ceil(diag * squash)) + lift_max + 16
    cx = cw // 2
    base_y = ch - int(math.ceil(diag * squash / 2)) - 6

    rad = math.radians(angle_deg)
    ca, sa = math.cos(rad), math.sin(rad)

    canvas = np.zeros((ch, cw, 4), dtype=np.uint8)
    yy, xx = np.mgrid[0:ch, 0:cw]
    dx = xx - cx

    if shadow:
        # Union footprint of all slices projected flat on the ground, offset down-right
        footprint = (vol[..., 3] > 0).any(axis=0)
        foot_img = np.zeros((h, w, 4), dtype=np.uint8)
        foot_img[footprint] = (0, 0, 0, 255)
        dy_s = (yy - (base_y + 3)) / squash
        dx_s = (xx - (cx + 2))
        sx = np.floor(dx_s * ca + dy_s * sa + w / 2.0).astype(np.int32)
        sy = np.floor(-dx_s * sa + dy_s * ca + h / 2.0).astype(np.int32)
        valid = (sx >= 0) & (sx < w) & (sy >= 0) & (sy < h)
        vy, vx = np.nonzero(valid)
        hit = foot_img[sy[vy, vx], sx[vy, vx], 3] > 0
        canvas[vy[hit], vx[hit]] = (186, 198, 212, 255)

    body = np.zeros((ch, cw, 4), dtype=np.uint8)
    for z in range(n):
        lift_y = round(z * spacing)
        dy = (yy - (base_y - lift_y)) / squash
        sx = np.floor(dx * ca + dy * sa + w / 2.0).astype(np.int32)
        sy = np.floor(-dx * sa + dy * ca + h / 2.0).astype(np.int32)
        valid = (sx >= 0) & (sx < w) & (sy >= 0) & (sy < h)
        vy, vx = np.nonzero(valid)
        px = vol[z, sy[vy, vx], sx[vy, vx]]
        opaque = px[:, 3] > 0
        body[vy[opaque], vx[opaque]] = px[opaque]

    if outline:
        alpha = body[..., 3] > 0
        pad = np.pad(alpha, 1)
        ring = ~alpha & (pad[:-2, 1:-1] | pad[2:, 1:-1] | pad[1:-1, :-2] | pad[1:-1, 2:])
        canvas[ring] = (24, 28, 36, 255)

    solid = body[..., 3] > 0
    canvas[solid] = body[solid]
    return Image.fromarray(canvas)


def thin_runs(vol: np.ndarray, min_run: int = 3) -> list[tuple[int, int]]:
    """Slice ranges holding a part with no 2x2 block (a 1px post, rope, antenna or rail) for at
    least min_run slices in a row. Renderers sample each rotated slice per screen pixel, so such a
    part drops between pixels at some angles and blinks in and out as the stack turns."""
    thin = []
    for s in vol[..., 3] > 0:
        b = s[:-1, :-1] & s[1:, :-1] & s[:-1, 1:] & s[1:, 1:]
        block = np.zeros_like(s)
        for dy in (0, 1):
            for dx in (0, 1):
                block[dy : dy + b.shape[0], dx : dx + b.shape[1]] |= b
        seen, found = np.zeros_like(s), False
        for y0, x0 in zip(*np.nonzero(s)):
            if seen[y0, x0] or found:
                continue
            stack, seen[y0, x0], solid = [(y0, x0)], True, False
            while stack:
                y, x = stack.pop()
                solid |= bool(block[y, x])
                for yy, xx in ((y + 1, x), (y - 1, x), (y, x + 1), (y, x - 1)):
                    if 0 <= yy < s.shape[0] and 0 <= xx < s.shape[1] and s[yy, xx] and not seen[yy, xx]:
                        seen[yy, xx] = True
                        stack.append((yy, xx))
            found = not solid
        thin.append(found)
    runs, start = [], None
    for z, t in enumerate(thin + [False]):
        if t and start is None:
            start = z
        elif not t and start is not None:
            if z - start >= min_run:
                runs.append((start, z - 1))
            start = None
    return runs


def build_preview(vol: np.ndarray, views: list[np.ndarray], out_path: Path) -> None:
    """Save a crisp visual check sheet: 4 views + 4 turntable angles + exploded stack."""
    renders = [
        ("35 deg", render_stack_image(vol, 35, squash=0.75, spacing=1.0)),
        ("135 deg", render_stack_image(vol, 135, squash=0.75, spacing=1.0)),
        ("225 deg", render_stack_image(vol, 225, squash=0.75, spacing=1.0)),
        ("315 deg", render_stack_image(vol, 315, squash=0.75, spacing=1.0)),
        ("exploded", render_stack_image(vol, 35, squash=0.75, spacing=2.4)),
    ]
    scale = max(2, min(6, round(180 / max(renders[0][1].width, 1))))
    pad = 16
    cell_w = max(im.width * scale for _, im in renders) + pad
    cell_h = max(im.height * scale for _, im in renders) + pad + 20

    top_row_h = max(v.shape[0] for v in views) * scale + 36
    total_w = max(cell_w * len(renders) + pad, sum(v.shape[1] * scale + pad * 2 for v in views))
    total_h = top_row_h + cell_h + pad * 2

    bg = Image.new("RGBA", (total_w, total_h), (242, 245, 249, 255))
    draw = ImageDraw.Draw(bg)

    # Row 1: extracted views
    x = pad
    for label, v in zip(("TOP", "SIDE", "FRONT", "BACK"), views):
        im = Image.fromarray(v).resize((v.shape[1] * scale, v.shape[0] * scale), Image.NEAREST)
        bg.paste(im, (x, pad + 18), im)
        draw.text((x, pad), f"{label} ({v.shape[1]}x{v.shape[0]})", fill=(70, 80, 95, 255))
        x += im.width + pad * 2

    # Row 2: rendered stack angles + exploded
    y0 = top_row_h + pad
    for i, (label, im) in enumerate(renders):
        up = im.resize((im.width * scale, im.height * scale), Image.NEAREST)
        cx = pad + i * cell_w + (cell_w - up.width) // 2
        cy = y0 + 18 + (cell_h - 20 - up.height) // 2
        bg.paste(up, (cx, cy), up)
        draw.text((pad + i * cell_w + 4, y0), label, fill=(70, 80, 95, 255))

    bg.convert("RGB").save(out_path)


def compute_normals(vol: np.ndarray) -> np.ndarray:
    """Estimate outward 3D unit normals per occupied voxel, packed as RGBA uint8."""
    occ = (vol[..., 3] > 0).astype(np.float32)
    p = np.pad(occ, 1, mode="constant", constant_values=0.0)

    def smooth_x(a: np.ndarray) -> np.ndarray:
        return a[:, :, :-2] + 2.0 * a[:, :, 1:-1] + a[:, :, 2:]

    def smooth_y(a: np.ndarray) -> np.ndarray:
        return a[:, :-2, :] + 2.0 * a[:, 1:-1, :] + a[:, 2:, :]

    def smooth_z(a: np.ndarray) -> np.ndarray:
        return a[:-2, :, :] + 2.0 * a[1:-1, :, :] + a[2:, :, :]

    nz = smooth_x(smooth_y(p[:-2, :, :] - p[2:, :, :]))
    ny = smooth_x(smooth_z(p[:, :-2, :] - p[:, 2:, :]))
    nx = smooth_y(smooth_z(p[:, :, :-2] - p[:, :, 2:]))

    mag = np.sqrt(nx * nx + ny * ny + nz * nz)
    zero = mag < 1e-5
    nz = np.where(zero, 1.0, nz)
    mag = np.where(zero, 1.0, mag)
    nx /= mag
    ny /= mag
    nz /= mag

    out = np.zeros_like(vol)
    solid = vol[..., 3] > 0
    out[solid, 0] = np.clip(np.round((nx[solid] * 0.5 + 0.5) * 255.0), 0, 255).astype(np.uint8)
    out[solid, 1] = np.clip(np.round((ny[solid] * 0.5 + 0.5) * 255.0), 0, 255).astype(np.uint8)
    out[solid, 2] = np.clip(np.round((nz[solid] * 0.5 + 0.5) * 255.0), 0, 255).astype(np.uint8)
    out[solid, 3] = 255
    return out


def detect_emissive(vol: np.ndarray) -> np.ndarray:
    """Detect small bright/vivid surface accents (headlights, windows, neon) as an RGBA emissive volume."""
    solid = vol[..., 3] > 0
    out = np.zeros_like(vol)
    if not solid.any():
        return out

    p = np.pad(solid, 1, mode="constant", constant_values=False)
    surface = solid & ~(
        p[:-2, 1:-1, 1:-1]
        & p[2:, 1:-1, 1:-1]
        & p[1:-1, :-2, 1:-1]
        & p[1:-1, 2:, 1:-1]
        & p[1:-1, 1:-1, :-2]
        & p[1:-1, 1:-1, 2:]
    )
    surf_count = int(surface.sum())
    if surf_count == 0:
        return out

    rgb = vol[..., :3].astype(np.float32)
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    luma = 0.299 * r + 0.587 * g + 0.114 * b
    max_c = np.maximum(np.maximum(r, g), b)
    min_c = np.minimum(np.minimum(r, g), b)
    sat = (max_c - min_c) / np.maximum(max_c, 1.0)

    cand = surface & (
        ((luma >= 180.0) & ((sat >= 0.30) | (luma >= 232.0)))
        | ((max_c >= 215.0) & (sat >= 0.62) & (luma >= 110.0))
    )
    if not cand.any():
        return out

    # Exclude dominant body colors (> 14% of surface) so a bright red car or white wall doesn't glow.
    surf_rgb = vol[surface, :3]
    surf_keys = (
        (surf_rgb[:, 0].astype(np.uint32) << 16)
        | (surf_rgb[:, 1].astype(np.uint32) << 8)
        | surf_rgb[:, 2].astype(np.uint32)
    )
    uniq, counts = np.unique(surf_keys, return_counts=True)
    dominant = set(int(k) for k, c in zip(uniq, counts) if c / surf_count > 0.14)

    cz, cy, cx = np.nonzero(cand)
    cand_rgb = vol[cz, cy, cx, :3]
    cand_keys = (
        (cand_rgb[:, 0].astype(np.uint32) << 16)
        | (cand_rgb[:, 1].astype(np.uint32) << 8)
        | cand_rgb[:, 2].astype(np.uint32)
    )
    keep = np.array([int(k) not in dominant for k in cand_keys], dtype=bool)
    if keep.any():
        out[cz[keep], cy[keep], cx[keep]] = vol[cz[keep], cy[keep], cx[keep]]
    return out


def to_data_uri(arr: np.ndarray) -> str:
    buf = io.BytesIO()
    Image.fromarray(arr).save(buf, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def build_html_viewer(vol: np.ndarray, views: list[np.ndarray], out_path: Path, title: str) -> None:
    template_path = Path(__file__).with_name("sprite_stack_viewer.html")
    html = template_path.read_text(encoding="utf-8")
    strip = np.concatenate(list(vol), axis=1)
    payload = {
        "title": title,
        "slices": int(vol.shape[0]),
        "sliceWidth": int(vol.shape[2]),
        "sliceHeight": int(vol.shape[1]),
        "sheet": to_data_uri(strip),
        "top": to_data_uri(views[0]),
        "side": to_data_uri(views[1]),
        "front": to_data_uri(views[2]),
        "back": to_data_uri(views[3]),
    }
    marker = "/*__EMBEDDED_STACK__*/null"
    if marker not in html:
        raise RuntimeError(f"Template marker not found in {template_path}")
    out_path.write_text(html.replace(marker, json.dumps(payload), 1), encoding="utf-8")


def main() -> None:
    p = argparse.ArgumentParser(description="Carve 4 orthographic pixel-art views into a sprite-stacking slice strip.")
    p.add_argument("sheet", type=Path, help="Input 4-view PNG (transparent or solid background)")
    p.add_argument("out", type=Path, help="Output horizontal slice strip PNG (ground slice on left)")
    p.add_argument("--slices", type=int, default=None, help="Target slice count / height (default: auto, 0 = native)")
    p.add_argument("--top-nose", choices=["auto", "up", "down"], default="auto")
    p.add_argument("--side-nose", choices=["left", "right"], default="left")
    p.add_argument("--order", choices=["auto", "reading"], default="auto", help="auto = match views by proportion; reading = top,side,front,back")
    p.add_argument("--colours", type=int, default=24, help="Shared palette size (0 = keep original colors)")
    p.add_argument("--shade", type=float, default=0.2, help="Darken side faces near ground (0 = flat, 0.2-0.25 = subtle depth)")
    p.add_argument("--round", action="store_true", help="Lathe each slice to an ellipse: towers, balloons, pots, bottles")
    p.add_argument("--dark-thresh", type=int, default=70, help="Luminance cutoff for stripping 1px dark view outlines (0 = disable)")
    p.add_argument("--bg-tol", type=int, default=28, help="Color tolerance for flood-fill background removal on opaque sheets")
    p.add_argument("--preview", type=Path, default=None, help="Save a visual verification contact sheet PNG")
    p.add_argument("--html", type=Path, default=None, help="Save a self-contained interactive HTML turntable/scan viewer")
    p.add_argument("--normals", type=Path, default=None, help="Save a matching 3D normal-map slice strip PNG")
    p.add_argument("--emissive", type=Path, default=None, help="Save an auto-detected emissive mask slice strip PNG")
    a = p.parse_args()

    sheet = np.array(Image.open(a.sheet).convert("RGBA"))
    vol, views = views_to_slices(
        sheet,
        slices=a.slices,
        top_nose=a.top_nose,
        side_nose=a.side_nose,
        order=a.order,
        colours=a.colours,
        shade=a.shade,
        dark_thresh=a.dark_thresh,
        bg_tol=a.bg_tol,
        round_=a.round,
    )

    a.out.parent.mkdir(parents=True, exist_ok=True)
    strip = np.concatenate(list(vol), axis=1)
    Image.fromarray(strip).save(a.out)
    print(f"{vol.shape[0]} slices of {vol.shape[2]} x {vol.shape[1]} px -> {a.out}")
    for z0, z1 in thin_runs(vol):
        print(f"warning: slices {z0}-{z1} hold a 1px-thin part; it will blink as the stack turns. "
              "Draw posts, ropes and antennas at least 2px wide in the views.")

    if a.normals:
        a.normals.parent.mkdir(parents=True, exist_ok=True)
        norm_strip = np.concatenate(list(compute_normals(vol)), axis=1)
        Image.fromarray(norm_strip).save(a.normals)
        print(f"normals -> {a.normals}")

    if a.emissive:
        a.emissive.parent.mkdir(parents=True, exist_ok=True)
        emis_strip = np.concatenate(list(detect_emissive(vol)), axis=1)
        Image.fromarray(emis_strip).save(a.emissive)
        print(f"emissive -> {a.emissive}")

    if a.preview:
        a.preview.parent.mkdir(parents=True, exist_ok=True)
        build_preview(vol, views, a.preview)
        print(f"preview -> {a.preview}")

    if a.html:
        a.html.parent.mkdir(parents=True, exist_ok=True)
        build_html_viewer(vol, views, a.html, title=a.out.stem)
        print(f"viewer -> {a.html}")




# ════════════════════════════════════════════════════════════════════
# combkit 的補充（以下為 combkit 自己寫的）：畫四視圖、讀寫切片條、轉盤幀、GIF、兩個示範物件、自我測試
# ════════════════════════════════════════════════════════════════════

OUTLINE = (20, 18, 28, 255)


def outlined(v: np.ndarray, colour=OUTLINE) -> np.ndarray:
    """原生像素的 RGBA 視圖外面加 1px 深色外框（四周各多 1 px）。"""
    h, w = v.shape[:2]
    o = np.zeros((h + 2, w + 2, 4), np.uint8)
    o[1:-1, 1:-1] = v
    m = o[..., 3] > 0
    p = np.pad(m, 1)
    o[~m & (p[:-2, 1:-1] | p[2:, 1:-1] | p[1:-1, :-2] | p[1:-1, 2:])] = colour
    return o


def make_sheet(views, scale: int = 8, gap: int = 48, outline: bool = True) -> np.ndarray:
    """四個原生像素的 RGBA 視圖（TOP、SIDE、FRONT、BACK）→ 一列、白底、放大 scale 倍的 4 視圖圖（RGBA 陣列）。
    切片數取 SIDE 的高度＋2（含外框），切片就會落回原本的像素上。"""
    vs = [outlined(v) if outline else v for v in views]
    w = sum(v.shape[1] * scale for v in vs) + gap * (len(vs) + 1)
    h = max(v.shape[0] * scale for v in vs) + gap * 2
    out = Image.new("RGBA", (w, h), (255, 255, 255, 255))
    x = gap
    for v in vs:
        im = Image.fromarray(v).resize((v.shape[1] * scale, v.shape[0] * scale), Image.NEAREST)
        out.paste(im, (x, (h - im.height) // 2), im)
        x += im.width + gap
    return np.array(out.convert("RGB").convert("RGBA"))


def save_strip(vol: np.ndarray, path) -> None:
    """體積 [z, y, x, rgba] → 一條橫向切片 PNG（地面在最左）。"""
    Image.fromarray(np.concatenate(list(vol), axis=1)).save(path)


def load_strip(path, count: int) -> np.ndarray:
    """讀回切片條；寬度必須是 count 的整數倍（原作的提醒：換切片數時不會悄悄切錯）。"""
    a = np.array(Image.open(path).convert("RGBA"))
    if a.shape[1] % count:
        raise ValueError(f"{path}: 寬 {a.shape[1]} 不是切片數 {count} 的整數倍")
    w = a.shape[1] // count
    return np.stack([a[:, i * w:(i + 1) * w] for i in range(count)])


def turntable_frames(vol: np.ndarray, frames: int = 48, scale: int = 6, bg=None, start_deg: float = 0.0,
                     squash: float = 0.75, spacing: float = 1.0, shadow: bool = True, outline: bool = True):
    """轉一圈的 frames 張圖（PIL RGBA；bg 給 RGB 就鋪底色變 RGB）。每張同樣大小，放大用最近鄰，像素保持銳利。"""
    out = []
    for k in range(frames):
        im = render_stack_image(vol, start_deg + 360.0 * k / frames, squash=squash, spacing=spacing,
                                shadow=shadow, outline=outline)
        if bg is not None:
            canvas = Image.new("RGBA", im.size, tuple(bg) + (255,))
            canvas.alpha_composite(im)
            im = canvas.convert("RGB")
        out.append(im.resize((im.width * scale, im.height * scale), Image.NEAREST))
    return out


def save_turntable_gif(vol: np.ndarray, path, frames: int = 48, scale: int = 6, bg=(232, 238, 246),
                       ms: int = 70, small_limit: int = 5 * 2 ** 20, **render) -> list:
    """轉盤 GIF。超過 small_limit（5 MB）時另存 <名稱>_small.gif（降尺寸），照 combkit 的 GIF 慣例。回傳寫出的路徑。
    render 傳給 turntable_frames（squash、spacing、shadow、outline、start_deg）；深色底建議 shadow=False（陰影是淺灰藍）。"""
    path = Path(path)

    def write(fr, p):
        pal = [f.quantize(colors=64, method=Image.MEDIANCUT, dither=Image.NONE) for f in fr]
        pal[0].save(p, save_all=True, append_images=pal[1:], duration=ms, loop=0, optimize=True)

    write(turntable_frames(vol, frames=frames, scale=scale, bg=bg, **render), path)
    written = [path]
    if path.stat().st_size > small_limit:
        s = max(1, scale // 2)
        small = path.with_name(path.stem + "_small.gif")
        while True:
            write(turntable_frames(vol, frames=frames, scale=s, bg=bg, **render), small)
            if small.stat().st_size <= small_limit or s == 1:
                break
            s -= 1
        written.append(small)
    return written


# ---------------------------------------------------------------- 兩個示範物件（原生像素的四視圖）

def _grid(w, h):
    y, x = np.mgrid[0:h, 0:w]
    return x + 0.5, y + 0.5


def _put(a, mask, c):
    a[mask] = (*c, 255)


def lighthouse_views(d: int = 18, h: int = 44):
    """紅白條紋燈塔（圓的，雕刻時用 round_=True）。回傳 [top, side, front, back]，切片數用 h + 2。"""
    RED, WHITE, GLASS, GLASS_HI, ROOF, STONE = ((205, 50, 60), (240, 236, 226), (250, 210, 90),
                                                (255, 245, 190), (120, 30, 45), (110, 110, 125))
    e = np.zeros((h, d, 4), np.uint8)
    c = d / 2
    for r in range(h):
        if r <= 3:
            half, col = (1 if r == 0 else 1 + (r - 1) * 1.6), ROOF
        elif r <= 10:
            half, col = 4, GLASS
        elif r <= 12:
            half, col = d / 2 - 1, STONE
        elif r >= h - 3:
            half, col = d / 2, STONE
        else:
            t = (r - 13) / (h - 4 - 13)
            half, col = 5 + 3 * t, (RED if ((r - 13) // 5) % 2 == 0 else WHITE)
        for x in range(int(round(c - half)), int(round(c + half))):
            cc = col
            if col == GLASS:
                u = (x + 0.5 - c) / half
                cc = ROOF if r in (4, 10) else (GLASS_HI if -0.6 < u < -0.1 else
                                                (GLASS if abs(x + 0.5 - c) > 1 else (255, 255, 255)))
            e[r, x] = (*cc, 255)
    top = np.zeros((d, d, 4), np.uint8)
    x, y = _grid(d, d)
    rr = np.hypot(x - c, y - c)
    _put(top, rr <= d / 2, STONE)
    _put(top, rr <= 4.2, ROOF)
    _put(top, rr <= 2.2, (170, 50, 60))
    _put(top, rr <= 1, (230, 120, 110))
    return [top, e, e.copy(), e.copy()]


def dutch_rabbit_views(L: int = 32, W: int = 16, H: int = 24):
    """荷蘭兔（前半白、後半深色、白鼻樑、深色臉頰）。雕刻時用 round_=True。回傳 [top, side, front, back]，切片數 H + 2。"""
    WH, WH_S, DK, DK_S, PINK, EYE = ((244, 242, 236), (200, 198, 205), (70, 62, 72), (42, 36, 48),
                                     (235, 150, 160), (25, 20, 30))
    side = np.zeros((H, L, 4), np.uint8)
    x, y = _grid(L, H)
    body = ((x - 19) / 12.5) ** 2 + ((y - 16.5) / 7.3) ** 2 <= 1
    head = ((x - 7) / 6.2) ** 2 + ((y - 12) / 5.6) ** 2 <= 1
    ear = (x >= 8) & (x <= 11) & (y >= 0.5) & (y <= 8.5)
    tail = ((x - 31) / 1.8) ** 2 + ((y - 15) / 2.2) ** 2 <= 1
    leg = ((x - 10) / 3) ** 2 + ((y - 22.5) / 1.6) ** 2 <= 1
    shape = body | head | ear | tail | leg
    _put(side, shape, DK)
    _put(side, shape & (x < 17) & ~ear & ~(((x - 8.5) / 3.6) ** 2 + ((y - 10.5) / 3.3) ** 2 <= 1), WH)
    _put(side, ear & (x >= 9) & (x <= 10) & (y >= 2) & (y < 6), PINK)
    _put(side, tail, WH)
    _put(side, (x > 1) & (x < 3) & (y > 12) & (y < 14) & head, PINK)
    _put(side, (np.abs(x - 6.5) < 1) & (np.abs(y - 10.5) < 1), EYE)
    below = shape & (y > 20.5)
    side[below & (side[..., 0] == WH[0])] = (*WH_S, 255)
    side[below & (side[..., 0] == DK[0])] = (*DK_S, 255)

    top = np.zeros((L, W, 4), np.uint8)
    x, y = _grid(W, L)
    tb = ((x - 8) / 7.6) ** 2 + ((y - 13) / 12.5) ** 2 <= 1
    th = ((x - 8) / 5.2) ** 2 + ((y - 25) / 6.4) ** 2 <= 1
    _put(top, tb | th, DK)
    _put(top, (tb | th) & (y > 15), WH)
    _put(top, th & (np.abs(x - 8) > 2.2) & (y > 21) & (y < 27), DK)
    _put(top, (np.abs(x - 6) < 1.2) & (y > 19) & (y < 24), DK)
    _put(top, (np.abs(x - 10) < 1.2) & (y > 19) & (y < 24), DK)
    _put(top, ((x - 8) / 1.8) ** 2 + ((y - 1.5) / 1.8) ** 2 <= 1, WH)

    def elev(back):
        a = np.zeros((H, W, 4), np.uint8)
        x, y = _grid(W, H)
        fb = ((x - 8) / 7.6) ** 2 + ((y - 16.5) / 7.3) ** 2 <= 1
        fh = ((x - 8) / 5.2) ** 2 + ((y - 12) / 5.6) ** 2 <= 1
        ears = ((np.abs(x - 6) < 1.6) | (np.abs(x - 10) < 1.6)) & (y >= 0.5) & (y <= 8.5)
        sh = fb | fh | ears
        if back:
            _put(a, sh, DK)
            _put(a, ((x - 8) / 2.2) ** 2 + ((y - 15) / 2.2) ** 2 <= 1, WH)
            a[sh & (y > 20.5) & (a[..., 0] == DK[0])] = (*DK_S, 255)
            return a
        _put(a, sh, WH)
        _put(a, ears, DK)
        _put(a, ears & ((np.abs(x - 6) < 0.6) | (np.abs(x - 10) < 0.6)) & (y > 2) & (y < 6), PINK)
        _put(a, fh & (np.abs(x - 8) > 1.6) & (y < 13.5), DK)
        _put(a, (np.abs(x - 4.5) < 1) & (np.abs(y - 10.5) < 1), EYE)
        _put(a, (np.abs(x - 11.5) < 1) & (np.abs(y - 10.5) < 1), EYE)
        _put(a, (np.abs(x - 8) < 1) & (np.abs(y - 14) < 0.6), PINK)
        a[sh & (y > 20.5) & (a[..., 0] == WH[0])] = (*WH_S, 255)
        return a

    return [top, side, elev(False), elev(True)]


DEMOS = {"lighthouse": lighthouse_views, "dutch_rabbit": dutch_rabbit_views}


def demo_volume(name: str = "lighthouse") -> np.ndarray:
    """示範物件的體積（已雕好）：'lighthouse' 或 'dutch_rabbit'。"""
    views = DEMOS[name]()
    vol, _ = views_to_slices(make_sheet(views), slices=views[1].shape[0] + 2, top_nose="down",
                             shade=0.15, round_=True)
    return vol


# ---------------------------------------------------------------- 自我測試

def _selftest() -> None:
    import tempfile
    RED, DRK, TYR, BARK, LEAF = (210, 40, 50), (40, 50, 70), (30, 30, 34), (110, 70, 40), (60, 150, 70)

    def view(w, h, rects):
        a = np.zeros((h, w, 4), np.uint8)
        for x0, y0, x1, y1, c in rects:
            a[y0:y1, x0:x1] = (*c, 255)
        return a

    def box(v):
        ys, xs = np.nonzero(v[..., 3])
        return ((np.ptp(ys) + 3) * 8, (np.ptp(xs) + 3) * 8)

    def sheet(vs):
        return make_sheet(vs, scale=8, gap=40)

    # 1–5：原作 tests/check.py 的檢查（視圖辨識、座艙沒有車身紅、懸空下沒有黑體素、round、1px 柱子警告）
    L, W = 48, 24
    car_top = view(W, L, [(0, 0, W, L, RED), (4, 10, W - 4, 38, DRK)])
    car_side = view(L, 18, [(0, 7, L, 15, RED), (10, 1, 37, 7, DRK), (5, 13, 13, 18, TYR), (35, 13, 43, 18, TYR)])
    car_front = view(W, 18, [(0, 7, W, 15, RED), (4, 1, W - 4, 7, DRK), (1, 13, 4, 18, TYR),
                             (W - 4, 13, W - 1, 18, TYR)])
    car = [car_top, car_side, car_front, car_front.copy()]
    tree_top = view(20, 20, [(2, 2, 18, 18, LEAF)])
    tree_side = view(20, 40, [(2, 0, 18, 26, LEAF), (8, 26, 12, 40, BARK)])
    tree = [tree_top, tree_side, tree_side.copy(), tree_side.copy()]
    for name, views, order in (("car", car, [0, 1, 2, 3]), ("car shuffled", car, [1, 2, 0, 3]),
                               ("tree", tree, [0, 1, 2, 3])):
        found = find_views(remove_background(sheet([views[i] for i in order])))
        assert found[0].shape[:2] == box(views[0]), name
        assert found[1].shape[:2] == box(views[1]), name
    vol, _ = views_to_slices(sheet(car), slices=36)
    red = (vol[..., 0] > 150) & (vol[..., 1] < 80) & (vol[..., 3] > 0)
    assert red[25:36].sum() == 0
    cap_side = view(24, 24, [(0, 0, 24, 10, RED), (9, 10, 15, 20, BARK), (0, 20, 24, 24, LEAF)])
    mush = [view(24, 24, [(0, 0, 24, 24, RED)]), cap_side, cap_side.copy(), cap_side.copy()]
    vol, _ = views_to_slices(sheet(mush), slices=26, order="reading")
    assert ((vol[..., :3].astype(int).sum(-1) < 60) & (vol[..., 3] > 0)).sum() == 0
    yy, xx = np.mgrid[0:24, 0:24]
    disc = view(24, 24, [])
    disc[(yy - 11.5) ** 2 + (xx - 11.5) ** 2 < 144] = (*RED, 255)
    tower_side = view(24, 30, [(8, 0, 16, 26, RED), (0, 26, 24, 30, LEAF)])
    for round_, want_corner in ((False, True), (True, False)):
        vol, _ = views_to_slices(sheet([disc, tower_side, tower_side.copy(), tower_side.copy()]),
                                 slices=32, order="reading", round_=round_)
        mid = vol[16, ..., 3] > 0
        ys, xs = np.nonzero(mid)
        assert mid[ys.min(), xs.min()] == want_corner
    v = np.zeros((12, 12, 12, 4), np.uint8)
    v[:2, 2:10, 2:10] = (*BARK, 255)
    v[2:10, 2:3, 2:3] = (*BARK, 255)
    v[10:, 2:10, 2:10] = (*RED, 255)
    assert thin_runs(v) == [(2, 9)]
    print("原作的檢查（視圖辨識、座艙、懸空、round、1px 柱子）：通過")

    # 6：combkit 補充——示範物件、切片條來回、轉盤幀、GIF、HTML 檢視器
    for name in DEMOS:
        views = DEMOS[name]()
        vol = demo_volume(name)
        assert vol.shape[0] == views[1].shape[0] + 2, (name, vol.shape)
        occ = vol[..., 3] > 0
        assert occ[0].any() and occ[-3:].any(), f"{name}: 地面或頂端是空的"
        if name == "lighthouse":                     # 圓的雕刻：塔身中段切片的外接框四角是空的
            mid = occ[len(vol) // 2]
            ys, xs = np.nonzero(mid)
            assert not mid[ys.min(), xs.min()]
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / f"{name}.png"
            save_strip(vol, p)
            assert np.array_equal(load_strip(p, len(vol)), vol)
            try:
                load_strip(p, len(vol) + 1)
                raise AssertionError("切片數錯了應該報錯")
            except ValueError:
                pass
            fr = turntable_frames(vol, frames=8, scale=2, bg=(255, 255, 255))
            assert len({f.size for f in fr}) == 1, "每格大小要一樣"
            a0, a4 = np.asarray(fr[0]), np.asarray(fr[4])
            assert not np.array_equal(a0, a4), "轉了 180° 畫面應該不同"
            assert np.array_equal(a0[::2, ::2], a0[1::2, 1::2]), "放大後要保持像素銳利"
            g = save_turntable_gif(vol, Path(td) / f"{name}.gif", frames=8, scale=2)
            assert g[0].stat().st_size > 0
            h = Path(td) / f"{name}.html"
            build_html_viewer(vol, [vol[0]] * 4, h, name)
            assert 'data-mode="scene"' in h.read_text(encoding="utf-8")
    print("combkit 補充（燈塔、荷蘭兔、切片條來回、轉盤幀銳利、GIF、HTML 檢視器）：通過")
    print("sprite_stack 全部驗證通過")


if __name__ == "__main__":
    import sys as _sys
    if len(_sys.argv) > 1:
        main()
    else:
        _selftest()
