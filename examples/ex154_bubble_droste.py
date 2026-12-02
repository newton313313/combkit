"""
範例 154：兩張圖互相塞進對方的對話氣泡、無限嵌套（combkit/draw/bubble_droste.py）。
這裡用 demo_pics() 合成的兩張測試圖（圓臉＋透明橢圓氣泡）；換成自己的圖時，氣泡內部要是透明的（RGBA）。
真正的作品在 projects/art/bubbleloop（兩張使用者給的圖）。
輸出：
    ex154_still.png   靜止圖（800×800）
    ex154_loop.gif    無縫循環的放大 GIF（400×400，48 幀）

在 examples/ 資料夾裡執行：
    python ex154_bubble_droste.py
"""
from PIL import Image

from combkit.draw import bubble_droste as BD

if __name__ == "__main__":
    BD.check()
    A, B = (BD.Pic(im) for im in BD.demo_pics(800))
    D = BD.Droste([A, B], 0.38, (240.0, 300.0))
    Image.fromarray(D.render((0, 0, A.n), 800)).save("ex154_still.png")
    print("wrote ex154_still.png")
    W = D.loop_window(0)
    BD.save_gif([D.frame(i / 48, 400, window=W) for i in range(48)], "ex154_loop.gif", fps=24)
    print("wrote ex154_loop.gif")
