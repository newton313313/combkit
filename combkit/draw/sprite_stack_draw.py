"""
sprite_stack_draw —— 把 combkit.sprite_stack 雕好的假 3D 像素物件放進 ManimGL，可以轉、可以 animate。

做法：先用 combkit.sprite_stack.render_stack_image 把一圈 frames 個角度各畫一張（1 倍原生像素、透明底），
存成透明 GIF（放在 combkit/draw/cache/sprite_stack/，檔名是內容的雜湊，同樣的物件只算一次），
再交給 ManimGL 1.7.2 內建的 Sprite（VideoMobject 的最近鄰版，像素放多大都銳利）。
角度 → 第幾格：frame = angle / 360 × frames，loop=True，所以角度可以一直加上去。

用法：
    from combkit.sprite_stack import demo_volume
    from combkit.draw.sprite_stack_draw import StackSprite

    lh = StackSprite(demo_volume("lighthouse"), height=5)
    self.add(lh)
    self.play(lh.animate.set_angle(360), run_time=4, rate_func=linear)   # 轉一圈
    lh.spin(90)                                                          # 或：每秒轉 90°，一直轉

自己的物件：四視圖 → combkit.sprite_stack.views_to_slices → StackSprite(vol)；
或讀切片條：StackSprite(load_strip("car_slices.png", 36))。
"""
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image
from manimlib import Sprite

from combkit.sprite_stack import render_stack_image

CACHE = Path(__file__).resolve().parent / "cache" / "sprite_stack"


def turntable_gif(vol: np.ndarray, frames: int = 72, squash: float = 0.75, spacing: float = 1.0,
                  shadow: bool = True, outline: bool = True, fps: int = 24) -> Path:
    """體積 → 透明底、1 倍像素的轉盤 GIF 路徑（有快取）。第 k 格是 360·k/frames 度。"""
    key = hashlib.blake2b(vol.tobytes() + repr((vol.shape, frames, squash, spacing, shadow, outline, fps)).encode(),
                          digest_size=8).hexdigest()
    path = CACHE / f"stack_{key}.gif"
    if path.exists():
        return path
    CACHE.mkdir(parents=True, exist_ok=True)
    ims = [np.asarray(render_stack_image(vol, 360.0 * k / frames, squash=squash, spacing=spacing,
                                         shadow=shadow, outline=outline)) for k in range(frames)]
    # 全部幀共用一個調色盤；第 0 號留給透明
    allpix = np.concatenate([a[a[..., 3] > 0][:, :3] for a in ims]).reshape(1, -1, 3)
    pal_im = Image.fromarray(allpix.astype(np.uint8), "RGB").quantize(colors=255, method=Image.MEDIANCUT)
    pal = pal_im.getpalette()[:255 * 3]
    ref = Image.new("P", (1, 1))
    ref.putpalette([255, 0, 255] + pal)                   # 第 0 號（透明）用洋紅，不會被當成最近色
    out = []
    for a in ims:
        rgb = Image.fromarray(np.ascontiguousarray(a[..., :3]), "RGB")
        q = np.array(rgb.quantize(palette=ref, dither=Image.NONE))
        q[a[..., 3] == 0] = 0
        im = Image.fromarray(q.astype(np.uint8), "P")
        im.putpalette(ref.getpalette())
        out.append(im)
    out[0].save(path, save_all=True, append_images=out[1:], duration=round(1000 / fps), loop=0,
                transparency=0, disposal=2, optimize=False)
    return path


class StackSprite(Sprite):
    """假 3D 像素物件（sprite stacking）的 ManimGL 物件。set_angle(度) 換角度；可以 .animate.set_angle(…)。"""

    def __init__(self, vol: np.ndarray, height: float = 4.0, frames: int = 72, angle: float = 0.0,
                 squash: float = 0.75, spacing: float = 1.0, shadow: bool = True, outline: bool = True, **kwargs):
        self.n_angles = frames
        path = turntable_gif(vol, frames=frames, squash=squash, spacing=spacing, shadow=shadow, outline=outline)
        super().__init__(str(path), height=height, loop=True, preload=True, **kwargs)
        self.set_angle(angle)

    def set_angle(self, degrees: float):
        return self.set_frame(degrees / 360.0 * self.n_angles)

    def get_angle(self) -> float:
        return float(self.uniforms["frame"]) * 360.0 / self.n_angles

    def spin(self, degrees_per_second: float = 90.0):
        """一直轉（加一個 updater）；停止用 clear_updaters()。"""
        return self.add_updater(lambda m, dt: m.set_angle(m.get_angle() + degrees_per_second * dt))


def check() -> None:
    """不開視窗的檢查：GIF 有透明、格數對、解回來的第 k 格就是 render_stack_image 的第 k 個角度。"""
    import av
    from combkit.sprite_stack import demo_volume
    vol = demo_volume("lighthouse")
    p = turntable_gif(vol, frames=12)
    assert p.exists() and p == turntable_gif(vol, frames=12), "快取"
    with av.open(str(p)) as c:
        fr = [f.to_ndarray(format="rgba") for f in c.decode(c.streams.video[0])]
    assert len(fr) == 12, len(fr)
    for k in (0, 3, 7):
        want = np.asarray(render_stack_image(vol, 30.0 * k))
        got = fr[k]
        assert got.shape == want.shape, (got.shape, want.shape)
        assert np.array_equal(got[..., 3] > 0, want[..., 3] > 0), f"第 {k} 格的透明區不一致"
        err = np.abs(got[..., :3].astype(int) - want[..., :3].astype(int))[want[..., 3] > 0]
        assert err.mean() < 6, f"第 {k} 格顏色差太多：{err.mean():.1f}"
    print(f"sprite_stack_draw check: GIF {len(fr)} 格、透明區一致、顏色誤差小（{p.name}）")


if __name__ == "__main__":
    check()
