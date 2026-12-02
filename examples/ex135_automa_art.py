"""
範例 135：細胞自動機——Rule 30 從一格出發 200 步，以及 Gosper 滑翔機槍 180 代（顏色是格子第一次活的代數）。
輸出 ex135_Rule30.png 與 ex135_Gun.png（960×540）。兩張各約 2 秒。
完整的 12 張在 manim\\projects\\art\\automaart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex135_automa_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.automa_art import *                             # noqa: E402,F401,F403
from combkit import automa_forms as AF                            # noqa: E402


class Rule30(AutomaPlate):
    plate, pal = 1, "PHOSPHOR"
    title = "Rule 30"
    sub_tex = r"\text{one live cell, 200 steps}"
    KEY = "ex135"

    def art(self):
        S = AF.eca_seed(30, 400, 200)
        self.bitmap(cell_frame(at(0, 0), S.shape, 6.2), "r30", S, [self.P["bg"][0], self.C(1)])


class Gun(AutomaPlate):
    plate, pal = 2, "HEDDLE"
    title = "Gosper's Glider Gun"
    sub_tex = r"\text{180 generations: six gliders}"
    KEY = "ex135"

    def art(self):
        first, last, pop, G = AF.life_history(AF.PATTERNS["gosper"][0], 180, 60)
        A = np.where(first >= 0, 1 + (first * 5) // 181, 0)
        A[G == 1] = 6
        rr, cc = np.nonzero(first >= 0)
        A = A[rr.min() - 2:rr.max() + 3, cc.min() - 2:cc.max() + 3]
        bg = self.P["bg"][0]
        cols = [bg] + [lerp_hex(bg, self.C(2), 0.3 + 0.14 * k) for k in range(5)] + [self.C(1)]
        self.bitmap(cell_frame(at(0, 0), A.shape, 6.2), "gun", A, cols)


if __name__ == "__main__":
    for cls in (Rule30, Gun):
        out = f"ex135_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
