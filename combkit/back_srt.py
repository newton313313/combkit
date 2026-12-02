"""
back_srt.py —— 後室 Level 0–9 合成影片的字幕檔（SRT，繁體中文），給 YouTube 用。

時刻全部從 back_film 的時間表算出來（關卡起點、轉場、事件），所以和畫面、音效同步：
    每一關的介紹在畫面左下角標題出現的時候出現；短句落在斷電、閃電、淹水、斷訊這些事件上。
用法（在 codes\\ 裡）：python back_srt.py write → ..\\video\\<影片檔名>.zh-TW.srt（已存在就換下一個版本號，絕不覆寫）
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
try:
    import back_film as F   # noqa: E402
except ImportError:
    from combkit import back_film as F   # noqa: E402

STEM = "凌晨3點我不小心切出了現實，錄下後室Level 0–9的完整路線（最後那段千萬別開聲音）"


def cues():
    S = {lv: F.LV[lv]["start"] for lv in F.LV}
    TR = {name: (t0, t1) for name, a, b, t0, t1 in F.TRANS}
    cap = lambda lv: S[lv] + (2.25 if lv == 5 else 1.5)          # noqa: E731  和畫面上的標題同時
    ev = lambda lv, key, k=0: F.shown_events(lv, key)[k]          # noqa: E731
    return [
        (F.T_TITLE, F.T_TITLE_OFF, "凌晨三點，我在現實的縫隙裡踩空了。"),
        (cap(0), cap(0) + 5.0, "Level 0・前廳\n黃色的牆、潮濕的地毯，日光燈永遠在嗡嗡響。"),
        (cap(0) + 5.2, TR["noclip"][0] - 0.2, "每一段走廊都一樣。不要數，也不要回頭。"),
        (TR["noclip"][0], TR["noclip"][1], "……走廊的盡頭，好像沒有牆。"),
        (cap(1), cap(1) + 6.0, "Level 1・宜居區\n一層疊著一層的混凝土，看不到底。"),
        (cap(1) + 6.2, ev(1, "blackout") - 0.1, "這裡算安全——只要燈還亮著。"),
        (ev(1, "blackout"), F.event_times(1, "blackout")[0][1], "（斷電）"),
        (F.event_times(1, "blackout")[0][1] + 0.3, TR["descend"][0] - 0.2, "燈一閃，水窪就冒出霧來。"),
        (TR["descend"][0], TR["descend"][1], "往下走。"),
        (cap(2), ev(2, "quake") - 0.1, "Level 2・管道噩夢\n冷管和熱管纏在一起，有些地方還在下雪。"),
        (ev(2, "quake"), ev(2, "quake") + 6.0, "地面晃了一下。那不是地震，是管子在呼吸。"),
        (TR["glitch"][0], TR["glitch"][1], "訊號……不穩……"),
        (cap(3), cap(3) + 6.0, "Level 3・電氣室\n電流沒有起點，也沒有終點。"),
        (ev(3, "outage", 1), ev(3, "outage", 1) + 6.0, "停電的那一秒，電線外面還有別的聲音。"),
        (cap(4), cap(4) + 6.0, "Level 4・廢棄的辦公室\n窗外的雨，從來沒有停過。"),
        (ev(4, "flash"), ev(4, "flash") + 5.0, "閃電照亮的那一瞬間——雲，一動也不動。"),
        (TR["door"][0] + 1.0, TR["door"][1], "……門縫裡有光。"),
        (cap(5), cap(5) + 7.0, "Level 5・恐怖旅館\n1930 年代的大廳，爵士樂不知道從哪裡傳來。"),
        (cap(5) + 7.2, TR["lightsout"][0] - 0.3, "牆上的肖像在看你。別跟它們對到眼。"),
        (TR["lightsout"][0], S[6], "燈，要熄了。"),
        (cap(6), cap(6) + 7.0, "Level 6・熄燈\n完全的黑暗，只有一條光帶慢慢掃過。"),
        (cap(6) + 7.2, TR["flood"][0] - 0.3, "鳥叫、腳步聲、有人在叫你——全是幻聽。"),
        (TR["flood"][0], TR["flood"][1], "水，漲上來了。"),
        (cap(7), cap(7) + 7.0, "Level 7・深海恐懼症\n頭頂上，倒掛著一整片海。"),
        (cap(7) + 7.2, TR["sink"][0] - 0.3, "浪在動，代表下面有東西經過。"),
        (cap(8), cap(8) + 7.0, "Level 8・洞穴系統\n黑暗裡唯一的光，飛蛾全都繞著它轉。"),
        (cap(8) + 7.2, TR["iris"][0] - 0.3, "不要靠近那盞光。"),
        (cap(9), cap(9) + 7.0, "Level 9・黑暗郊區\n永遠的夜晚，一模一樣的房子。"),
        (ev(9, "lamp", 2), F.CUT - 0.3, "路燈又閃了。不要看窗戶裡面。"),
        (F.CUT, F.CUT + 2.5, "（訊號中斷）"),
    ]


def srt():
    return F.FK.srt(cues())                                        # 檢查不重疊、照時間順序（combkit.film_kit）


if __name__ == "__main__":
    if sys.argv[1:] != ["write"]:                                  # 不帶參數只檢查（combkit 的自我測試不能產生檔案）
        print("back_srt check", "ok" if srt().count("-->") == len(cues()) else "FAIL")
        sys.exit(0)
    out = F.FK.next_version(F.VIDEO, STEM, ".zh-TW.srt")
    out.write_text(srt(), encoding="utf-8-sig")
    print(out)
