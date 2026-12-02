# combkit 的調色盤（全部）

**路徑的寫法：** 本文件的相對路徑一律相對於本文件所在的資料夾 `manim\projects\combkit`。

本檔由 `tools/make_palettes.py` 從程式自動產生（combkit 1.218.0），不要手改；加了新調色盤之後重跑一次即可。

- **數量：** 共 357 個調色盤，來自 55 個模組。
  - 亮底 100 個，深底 257 個。
- **色票總表：** `PALETTES.png`（每格一個調色盤，依下面的順序）。
- **資料：** `data/palettes.json`，內容和本檔相同，不需要 manim 也能讀。

## 1. 格式

每個調色盤是一個 dict：

| 欄位 | 意思 |
|---|---|
| `bg` | 底色 `(中心, 邊緣)`：`art_kit.background()` 畫成徑向漸層；兩色相同就是純色底 |
| `ink` | 文字、標題、細線的顏色 |
| `light` | `True` 是亮底（深色字），`False` 是深底（淺色字） |
| `c` | 主色，由強到弱（多數 7 個，最早的幾批 4–6 個）；`Plate.C(i)` 取 `c[i % len(c)]` |

## 2. 在其他計畫裡怎麼用

**ManimGL＋combkit（建議）：** import 任一個 `*_art` 模組，就會把它以前的調色盤都登記進 `art_kit.PAL`。
鏈的最後一個是 `orbit_art`，雨世界調色盤也一起帶進來；吉祥物在 `hachimen`。

```python
import sys
sys.path.insert(0, r"manim\projects\combkit")
sys.argv = ["manimgl", "-w"]                 # 只在用 render_png 出圖時需要
from combkit.draw.orbit_art import *          # PAL 裡就有全部的調色盤
from combkit.draw import hachimen             # （可選）吉祥物八面君
from combkit.draw import hk_pal               # （可選）空洞騎士的 19 個 HK_* 調色盤（orbit_art 不含）
from combkit.draw import bm_pal               # （可選）黑山的 19 個 BM_* 調色盤（orbit_art 不含）
from combkit.draw import p2_pal               # （可選）Portal 2 的 8 個 P2_* 調色盤（orbit_art 不含）
from combkit.draw import punk_pal             # （可選）6 種龐克 PUNK_* 調色盤（orbit_art 不含）
from combkit.draw import flag_pal             # （可選）6 個亞洲國旗 FLAG_* 調色盤（orbit_art 不含）
from combkit.draw import bang_dream_pal       # （可選）BanG Dream 的 40 個 BD_* 調色盤（orbit_art 不含）
from combkit.draw import swatch_pal           # （可選）30 個配色卡與圖片的調色盤 RUSTIC_EARTHLINE 等（orbit_art 不含）

class MyPlate(OrbitPlate):
    pal = "RW_CORAL"                          # 換這一行就換整張的配色
    ...
P = PAL["RW_CORAL"]; P["bg"][0], P["ink"], P["c"][0]
```

**不用 manim（matplotlib、PIL、網頁…）：** 讀 `data/palettes.json`。

```python
import json
PAL = json.load(open(r"manim\projects\combkit\data\palettes.json", encoding="utf-8"))
P = PAL["RW_CORAL"]
fig.patch.set_facecolor(P["bg"][0]); ax.set_prop_cycle(color=P["c"]); ax.tick_params(colors=P["ink"])
```

**複製貼上：** 下面的表把每個顏色都寫成十六進位，可以直接抄進任何程式。

**注意事項：**
- **名字不能重複：** `art_kit.PAL` 是同一個 dict，後登記的同名調色盤會蓋掉前面的。新模組都有 assert 擋重名，新增時請沿用。
- **亮底的配法：** 亮底調色盤的 `c[0]` 通常是很深的顏色（當線條用）；要拿它當大面積的填色時，改用 `c[1]` 以後的顏色。
- **重出成品：** 要用不同調色盤重出既有作品，見 `manim\projects\art\permart\codes\stills_rain.py` 的作法。
  - 子類別名稱要帶調色盤名，因為點陣圖快取以類別名稱為鍵。

## 3. 目錄（依加入 combkit 的順序）

| 模組 | 調色盤 |
|---|---|
| `art_kit` | `NOCTURNE`、`AURORA`、`EMBER`、`PAPER`、`ORCHID`、`GLACIER`、`FOREST`、`MONO`、`SUNSET`、`OCEAN` |
| `harter_art` | `COSMOS` |
| `catalan_art` | `BAUHAUS`、`MARINE`、`TERRA`、`ROSE`、`NIGHT`、`MINT` |
| `ring_art` | `ASPHALT`、`SIGNAL`、`TAILLIGHT`、`CHALK`、`SODIUM`、`DUSK` |
| `chaos_art` | `ABYSS` |
| `perm_art` | `PLUM`、`SLATE`、`CORAL` |
| `geo_art` | `INDIGO`、`SAND`、`OLIVE` |
| `cycle_art` | `PEONY`、`TEAL`、`COPPER` |
| `lobe_art` | `STEEL`、`OCHRE`、`SLATEBLUE` |
| `neuro_art` | `NEURON`、`SYNAPSE`、`AXON` |
| `shuffle_art` | `FELT`、`CASINO` |
| `hedge_art` | `QUILL`、`VELLUM` |
| `sand_art` | `DUNE`、`BASALT` |
| `braid_art` | `LOOM`、`LINEN`、`TWILL`、`SILK` |
| `wigner_art` | `VELVET`、`IVORY`、`ENAMEL`、`PORCELAIN` |
| `spin_art` | `OBSIDIAN`、`QUARTZ`、`CINDER`、`MIST` |
| `cover_art` | `FRESCO`、`CRYPT`、`LEAD`、`VITRAIL` |
| `tree_art` | `MOSS`、`BIRCH`、`CANOPY`、`LICHEN` |
| `chladni_art` | `VIOLIN`、`ROSIN`、`MAPLE`、`HORN` |
| `pers_art` | `GRAPHITE`、`NEWSPRINT`、`NIGHTFALL`、`PUMICE` |
| `tiling_art` | `AZULEJO`、`PARQUET`、`INLAY`、`TESSERA` |
| `mod_art` | `LAPIS`、`OPAL`、`CINNABAR`、`IRIS` |
| `ell_art` | `GARNET`、`CELADON`、`MALACHITE`、`SAFFRON` |
| `prime_art` | `COMET`、`ZENITH`、`MAGNOLIA`、`CHAMOIS` |
| `root_art` | `SAPPHIRE`、`ONYX`、`TOPAZ`、`PEARL` |
| `gasket_art` | `LAGOON`、`HARBOR`、`DAWN`、`SHELL` |
| `group_art` | `CARMINE`、`SPRUCE`、`FLAX`、`CREAM` |
| `design_art` | `PRIMER`、`BLUEPRINT`、`SORBET`、`NAVY` |
| `ising_art` | `MAGNET`、`FROST`、`KILN`、`SLEET` |
| `quasi_art` | `GILT`、`PEACOCK`、`ALABASTER`、`TERRAZZO` |
| `poly_art` | `VERDIGRIS`、`SEPIA`、`CERAMIC`、`GOUACHE` |
| `graph_art` | `INKWELL`、`CHARCOAL`、`MARZIPAN`、`WHEAT` |
| `class_art` | `AMBER`、`COBALT`、`PARCHMENT`、`MULBERRY` |
| `little_art` | `NEBULA`、`SABLE`、`BONE`、`POLLEN` |
| `lattice_art` | `GRANITE`、`CORNFLOWER`、`TOFFEE`、`GLAZE` |
| `klein_art` | `MOONSTONE`、`LACQUER`、`INDRA`、`TWILIGHT` |
| `billi_art` | `BAIZE`、`CUESTICK`、`CUSHION`、`MAHOGANY` |
| `automa_art` | `PHOSPHOR`、`RISO`、`HEDDLE`、`CIRCUIT` |
| `amoe_art` | `MEMBRANE`、`AGAR`、`SPORE`、`PETRI` |
| `orbit_art` | `ORRERY`、`ALMAGEST`、`ZODIAC`、`PERIGEE` |
| `rain_pal` | `RW_OUTSKIRTS`、`RW_INDUSTRIAL`、`RW_DRAINAGE`、`RW_GARBAGE`、`RW_SHORELINE`、`RW_CITADEL`、`RW_PEBBLES`、`RW_CHIMNEY`、`RW_SKY`、`RW_SUBTERRANEAN`、`RW_FARM`、`RW_EXTERIOR`、`RW_ROT`、`RW_RUBICON`、`RW_MOON`、`RW_SIGNAL`、`RW_STORMY`、`RW_CORAL`、`RW_URBAN`、`RW_DECAY` |
| `apostol_art` | `SETS_NIGHT`、`SETS_PLUM`、`SETS_VELLUM`、`SETS_MIST`、`TOPO_TEAL`、`TOPO_LINEN`、`LIMIT_INK`、`LIMIT_PAPER`、`DERIV_DUSK`、`DERIV_CREAM`、`BV_SLATE`、`BV_SAND` |
| `hk_pal` | `HK_ABYSS`、`HK_BASIN`、`HK_TEARS`、`HK_COLOSSEUM`、`HK_CRYSTAL`、`HK_DEEPNEST`、`HK_DIRTMOUTH`、`HK_FOG`、`HK_CROSSROADS`、`HK_FUNGAL`、`HK_GODHOME`、`HK_GREENPATH`、`HK_HIVE`、`HK_CLIFFS`、`HK_EDGE`、`HK_GARDENS`、`HK_RESTING`、`HK_WATERWAYS`、`HK_PALACE` |
| `bm_pal` | `BM_INBOUND`、`BM_ANOMALOUS`、`BM_UNFORESEEN`、`BM_OFFICE`、`BM_HOSTILES`、`BM_BLASTPIT`、`BM_POWERUP`、`BM_RAIL`、`BM_APPREHENSION`、`BM_RESIDUE`、`BM_ETHICS`、`BM_SURFACE`、`BM_FORGET`、`BM_LAMBDA`、`BM_XEN`、`BM_GONARCH`、`BM_INTERLOPER`、`BM_NIHILANTH`、`BM_ENDGAME` |
| `p2_pal` | `P2_VAULT`、`P2_OVERGROWN`、`P2_CLEAN`、`P2_FACTORY`、`P2_SHAFT`、`P2_SEVENTIES`、`P2_WHEATLEY`、`P2_COOP` |
| `punk_pal` | `PUNK_CYBER`、`PUNK_STEAM`、`PUNK_ATOM`、`PUNK_DIESEL`、`PUNK_TAO`、`PUNK_BRONZE` |
| `swatch_pal` | `RUSTIC_EARTHLINE`、`WASABI_PLUM`、`SUNBOUND_MAJESTY`、`RUSTIC_INDULGENCE`、`MAGMA_MIST`、`COSMIC_BLAZE`、`ROUGE_GLAM`、`ROUGE_MAXIMUM`、`FAM`、`THOUROTTE`、`CALM_AUTUMN`、`FAIRY_KEI`、`SABI_SEIJI`、`SEAL_SCROLL`、`PINK_HOT_SPRING`、`CORE_CHAMBER`、`VIOLET_LAKE`、`MIR_ORBITAL`、`GAUSS_MEASURE`、`PERSISTENT_BEADS`、`FLORA_CARD`、`SUNNY_YOLK`、`DONT_PANIC`、`CITY_MEADOW`、`STAR_BUNNY`、`GLOW_FLOCK`、`DUSK_HIGHWAY`、`RETRO_GRID`、`CONGRUENT_SLIDE`、`CIRCUMCIRCLE` |
| `flag_pal` | `FLAG_JAPAN`、`FLAG_KOREA`、`FLAG_TAIWAN`、`FLAG_INDIA`、`FLAG_THAILAND`、`FLAG_MONGOLIA` |
| `back_art` | `BR_LOBBY`、`BR_PLAN`、`BR_CONCRETE`、`BR_ASPHALT`、`BR_POOL`、`BR_DEEP`、`BR_GARAGE`、`BR_PIPE`、`BR_OFFICE`、`BR_DARK`、`BR_ABYSS`、`BR_WHEAT`、`BR_ELECTRIC`、`BR_HOTEL`、`BR_CAVE`、`BR_SUBURB`、`BR_FLESH`、`BR_GREEN`、`BR_HOSPITAL`、`BR_FUTURE`、`BR_ASYLUM`、`BR_SHIP`、`BR_MEMORY`、`BR_INN` |
| `bang_dream_pal` | `BD_SAKIKO_CASUAL`、`BD_SAKIKO_STAGE`、`BD_UIKA_CASUAL`、`BD_UIKA_STAGE`、`BD_MUTSUMI_CASUAL`、`BD_MUTSUMI_STAGE`、`BD_UMIRI_CASUAL`、`BD_UMIRI_STAGE`、`BD_NYAMU_CASUAL`、`BD_NYAMU_STAGE`、`BD_TOMORI_CASUAL`、`BD_TOMORI_STAGE`、`BD_ANON_CASUAL`、`BD_ANON_STAGE`、`BD_RANA_CASUAL`、`BD_RANA_STAGE`、`BD_SOYO_CASUAL`、`BD_SOYO_STAGE`、`BD_TAKI_CASUAL`、`BD_TAKI_STAGE`、`BD_MIX_SAKIKO_UIKA`、`BD_MIX_SAKIKO_MUTSUMI`、`BD_MIX_SAKIKO_UMIRI`、`BD_MIX_SAKIKO_NYAMU`、`BD_MIX_UIKA_MUTSUMI`、`BD_MIX_UIKA_UMIRI`、`BD_MIX_UIKA_NYAMU`、`BD_MIX_MUTSUMI_UMIRI`、`BD_MIX_MUTSUMI_NYAMU`、`BD_MIX_UMIRI_NYAMU`、`BD_MIX_TOMORI_ANON`、`BD_MIX_TOMORI_RANA`、`BD_MIX_TOMORI_SOYO`、`BD_MIX_TOMORI_TAKI`、`BD_MIX_ANON_RANA`、`BD_MIX_ANON_SOYO`、`BD_MIX_ANON_TAKI`、`BD_MIX_RANA_SOYO`、`BD_MIX_RANA_TAKI`、`BD_MIX_SOYO_TAKI` |
| `delay_art` | `DLY_SLATE`、`DLY_INDIGO`、`DLY_PAPER`、`DLY_FROST` |
| `hatcher_art` | `HAT_SLATE`、`HAT_INDIGO`、`HAT_VELLUM`、`HAT_FROST` |
| `kac_art` | `KAC_BRASS`、`KAC_CABLE`、`KAC_TAPE`、`KAC_FOG` |
| `landau_art` | `LAN_AURORA`、`LAN_FLUX`、`LAN_VELLUM`、`LAN_FROST` |
| `rps_art` | `RPS_TERRA`、`RPS_DUSK`、`RPS_PAPER`、`RPS_LINEN` |

## 4. 全部的調色盤

### `art_kit`：最早的 10 個（walkart，徑向漸層的底）

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `NOCTURNE` | 深 | `#16204A` → `#04060F` | `#F4EDE0` | `#F2C14E` `#F4EDE0` `#4FB3BF` `#E07A5F` | walkart |
| `AURORA` | 深 | `#0C1424` | `#E6EEF5` | `#E6EEF5` `#7FDBDA` `#F79F79` `#B8F2A1` `#C792EA` `#F6D365` `#5DA9E9` | hedgeart |
| `EMBER` | 深 | `#3A1209` → `#070202` | `#FFE9D2` | `#FF8C42` `#E8463A` `#FFD07A` `#FFF1D6` | — |
| `PAPER` | 亮 | `#F4EFE6` | `#1B1B1B` | `#1B1B1B` `#B3001B` `#26547C` `#F49D37` `#3F88C5` `#E7C8A0` `#7A9E7E` | cycleart、geoart、permart、shuffleart |
| `ORCHID` | 深 | `#3A1452` → `#0B0312` | `#FFEFF8` | `#FF7AC8` `#C7A6FF` `#FFC2A1` `#FFF0F7` | — |
| `GLACIER` | 深 | `#0E1B26` | `#E8F1F2` | `#E8F1F2` `#9AD1D4` `#F4B860` `#C8553D` `#5B8E7D` `#BCA0DC` `#F2E8CF` | sandart |
| `FOREST` | 深 | `#0F1D16` | `#E8F0DA` | `#E8F0DA` `#9BC53D` `#3E8E41` `#F2C14E` `#5FB0B7` `#C8553D` | chaosart、cycleart、lobeart |
| `MONO` | 深 | `#1A1A1D` → `#030304` | `#ECECF0` | `#F2F2F5` `#A9A9B3` `#6B6B75` `#D4AF37` | — |
| `SUNSET` | 深 | `#6B2350` → `#140A26` | `#FFF2E6` | `#FF9E7A` `#FFD27D` `#FF6FA3` `#FFF4E0` | — |
| `OCEAN` | 深 | `#0A4A6E` → `#010C16` | `#E9FBFF` | `#6EE7F2` `#F5D6A1` `#3FA9F5` `#E9FBFF` | — |

### `harter_art`：harterart（對稱的萬花筒）

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `COSMOS` | 深 | `#1E0C40` → `#020108` | `#F3ECFF` | `#7DF9FF` `#FF5EDB` `#FFE66D` `#FFFFFF` | — |

### `catalan_art`：catart（卡塔蘭色塊）；從這裡起多是純色底（_flat）

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `BAUHAUS` | 亮 | `#F4EFE3` | `#1B1B1F` | `#E03E2D` `#2455A4` `#F2B91C` `#1B1B1F` `#7E9C83` `#E58F65` `#6C5B7B` | catart、chaosart、geoart、permart |
| `MARINE` | 深 | `#0E2A47` | `#F3EBDD` | `#F3EBDD` `#F2A541` `#E4572E` `#5FB0B7` `#A7C957` `#C8553D` `#8AB6D6` | chaosart、cycleart、geoart、permart |
| `TERRA` | 亮 | `#E9DCC9` | `#3A2A1F` | `#B5523B` `#C9A227` `#7E9C83` `#1F2A44` `#D98E73` `#5C7457` `#8C6A4F` | catart、chaosart、cycleart、lobeart、permart |
| `ROSE` | 亮 | `#F7D6CF` | `#2A1A3A` | `#2A1A3A` `#D1345B` `#F6AE2D` `#2E86AB` `#7B4B94` `#F26419` `#3BB273` | catart、chaosart、lobeart、permart |
| `NIGHT` | 深 | `#15151A` | `#ECECF0` | `#F2F2F5` `#5B8DEF` `#F2C14E` `#EF5B5B` `#6FCF97` `#BB6BD9` `#F2994A` | catart、chaosart、cycleart、geoart、lobeart、permart |
| `MINT` | 亮 | `#D7EBDD` | `#12372A` | `#12372A` `#E76F51` `#F4A261` `#2A9D8F` `#264653` `#E9C46A` `#8AB17D` | catart、chaosart、geoart、lobeart、permart |

### `ring_art`：jamcode（塞車條碼）

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `ASPHALT` | 深 | `#1E1F24` | `#ECE7DC` | `#E8463A` `#F2994A` `#F2C14E` `#ECE7DC` `#5B8DEF` `#6FCF97` | jamcode |
| `SIGNAL` | 亮 | `#F4EFE3` | `#1B1B1F` | `#1B1B1F` `#E03E2D` `#F2B91C` `#2E8B57` `#2455A4` `#E58F65` | chaosart、cycleart、jamcode、permart |
| `TAILLIGHT` | 深 | `#0B1026` | `#F3EBDD` | `#FF3B30` `#FF9F0A` `#FFD60A` `#F3EBDD` `#3A4A8C` `#64D2FF` | jamcode、permart |
| `CHALK` | 亮 | `#E6E4DF` | `#23262B` | `#23262B` `#C8553D` `#2E86AB` `#F6AE2D` `#6C5B7B` `#3BB273` | chaosart、cycleart、jamcode、lobeart、permart |
| `SODIUM` | 深 | `#1A120B` | `#F7E6C4` | `#FFB347` `#F7E6C4` `#C8553D` `#7A3B1E` `#5FB0B7` `#F2C14E` | chaosart、jamcode |
| `DUSK` | 深 | `#2A1A3A` | `#F7D6CF` | `#F7D6CF` `#F26419` `#F6AE2D` `#2E86AB` `#D1345B` `#86BBD8` | chaosart、cycleart、jamcode、lobeart、permart |

### `chaos_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `ABYSS` | 深 | `#06141B` | `#E6F1F2` | `#E6F1F2` `#4FB3BF` `#F4A259` `#E0607E` `#8D6CAB` `#253745` | chaosart、cycleart、geoart、lobeart、permart |

### `perm_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `PLUM` | 深 | `#2B1B2E` | `#F3E9DC` | `#F3E9DC` `#E9B44C` `#9B2335` `#50A2A7` `#E4D6A7` `#7A4E7E` `#D9825B` | geoart |
| `SLATE` | 亮 | `#DCE1E3` | `#1F2933` | `#1F2933` `#D64933` `#3E7CB1` `#F2B134` `#5C946E` `#8E6C8A` `#E8C1A0` | geoart |
| `CORAL` | 亮 | `#F7E8E1` | `#1F2A3A` | `#1F2A3A` `#E4572E` `#F3A712` `#29335C` `#669BBC` `#A8C686` `#C17767` | geoart、sandart |

### `geo_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `INDIGO` | 深 | `#141B3C` | `#F1E9DA` | `#F1E9DA` `#F2A65A` `#E85D75` `#56CBF9` `#A3D9B1` `#7D70BA` `#FFD166` | geoart |
| `SAND` | 亮 | `#EFE3C8` | `#2B2118` | `#2B2118` `#C2452D` `#2F6690` `#E0A100` `#5B8E7D` `#8E5572` `#D97D54` | geoart |
| `OLIVE` | 深 | `#23261A` | `#EEE8D5` | `#EEE8D5` `#D9A441` `#8FB339` `#E07A5F` `#6FA8DC` `#B5838D` `#F2CC8F` | geoart |

### `cycle_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `PEONY` | 亮 | `#F6E1DE` | `#2E1F27` | `#2E1F27` `#C9184A` `#FF8FA3` `#3A6EA5` `#F4A259` `#5E548E` `#7FB069` | cycleart |
| `TEAL` | 深 | `#0F2E33` | `#EAF4F0` | `#EAF4F0` `#F4A259` `#E76F51` `#59C3C3` `#8AB17D` `#B8A1D9` `#F6D365` | cycleart |
| `COPPER` | 深 | `#2A1810` | `#F3E3D3` | `#F3E3D3` `#E07A3F` `#F2C14E` `#4FB3BF` `#C8553D` `#8C6A9F` `#9BC53D` | cycleart |

### `lobe_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `STEEL` | 深 | `#1C2229` | `#E9ECEF` | `#E9ECEF` `#F28C28` `#5FA8D3` `#D64545` `#9BC1BC` `#F4D35E` `#7D6B91` | lobeart |
| `OCHRE` | 亮 | `#F1E4C3` | `#2B2118` | `#2B2118` `#C1666B` `#D4A017` `#48A9A6` `#4B3F72` `#E4DFDA` `#7A9E7E` | lobeart |
| `SLATEBLUE` | 深 | `#202542` | `#F2EFEA` | `#F2EFEA` `#FFB627` `#FF7F51` `#62B6CB` `#A5D6A7` `#CE6A85` `#BEE9E8` | lobeart |

### `neuro_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `NEURON` | 深 | `#0B1020` | `#E8ECF4` | `#E8ECF4` `#FFD23F` `#EE4266` `#3BCEAC` `#540D6E` `#5DA9E9` `#F7A072` | neuroart |
| `SYNAPSE` | 亮 | `#F3EEE7` | `#1E1B2E` | `#1E1B2E` `#E63946` `#457B9D` `#F4A261` `#2A9D8F` `#A8DADC` `#8E7DBE` | neuroart |
| `AXON` | 深 | `#16241F` | `#EDF2E9` | `#EDF2E9` `#B5E48C` `#F28F3B` `#52B69A` `#C8553D` `#D9ED92` `#76C893` | neuroart |

### `shuffle_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `FELT` | 深 | `#0F3B2C` | `#F1EBDD` | `#F1EBDD` `#E9B44C` `#D1495B` `#56A3A6` `#9BC53D` `#F28F3B` `#8E7DBE` | shuffleart |
| `CASINO` | 深 | `#141826` | `#ECE6D8` | `#ECE6D8` `#F2C14E` `#E4572E` `#4FB3BF` `#8AC926` `#B892FF` `#F7A072` | shuffleart |

### `hedge_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `QUILL` | 深 | `#1D1A16` | `#F0E6D6` | `#F0E6D6` `#E8A33D` `#C8553D` `#5FA8A0` `#8FB339` `#9C7CC1` `#E56B6F` | hedgeart |
| `VELLUM` | 亮 | `#F2EEE3` | `#20232A` | `#20232A` `#C0392B` `#2C6E91` `#E0A030` `#4F9D69` `#8E5C9E` `#D98673` | fontart、hedgeart |

### `sand_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `DUNE` | 亮 | `#EFE4D0` | `#2B2118` | `#2B2118` `#C1502E` `#E9B44C` `#3E6B7A` `#7C9A62` `#A0522D` `#D9C3A0` | sandart |
| `BASALT` | 深 | `#17181C` | `#ECE7DE` | `#ECE7DE` `#F2A65A` `#E05A47` `#4FA3A5` `#E9D985` `#8D6CAB` `#9FC490` | sandart |

### `braid_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `LOOM` | 深 | `#1B1714` | `#EFE6D8` | `#EFE6D8` `#C8473D` `#4A7BC4` `#E8A93B` `#7FA37A` `#A479B0` `#3E9C9A` | braidart |
| `LINEN` | 亮 | `#F3EEE4` | `#262321` | `#262321` `#B23A48` `#2F5D8C` `#E09F3E` `#4E8B6E` `#7B5EA7` `#C46E54` | braidart、fontart |
| `TWILL` | 深 | `#101828` | `#E9EEF4` | `#E9EEF4` `#F28F3B` `#56B4D3` `#F6D55C` `#ED553B` `#9BC59D` `#C49BBB` | braidart |
| `SILK` | 亮 | `#FAF3EC` | `#2A2433` | `#2A2433` `#D1495B` `#00798C` `#EDAE49` `#30638E` `#8E7DBE` `#66A182` | braidart |

### `wigner_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `VELVET` | 深 | `#1E1424` | `#F1E6EE` | `#F1E6EE` `#F2A541` `#5FB7B2` `#E4572E` `#B39CD0` `#F7D488` `#76B041` | wignerart |
| `IVORY` | 亮 | `#F6F1E7` | `#27221F` | `#27221F` `#B5446E` `#2A7F8E` `#D98E04` `#5B6C8F` `#8A9A5B` `#C25B3F` | fontart、wignerart |
| `ENAMEL` | 深 | `#0F2A2E` | `#EAF2EF` | `#EAF2EF` `#F4A259` `#7BD3EA` `#F25F5C` `#C3E88D` `#FFE066` `#B48EAD` | wignerart |
| `PORCELAIN` | 亮 | `#F2F5F8` | `#1B2A3A` | `#1B2A3A` `#2E5EAA` `#C8553D` `#2A9D8F` `#E9C46A` `#6D597A` `#8AB17D` | wignerart |

### `spin_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `OBSIDIAN` | 深 | `#111318` | `#E8E6E1` | `#E8E6E1` `#F2B134` `#4FB0C6` `#ED6A5A` `#9BC53D` `#C59BD8` `#5D7FD6` | spinart |
| `QUARTZ` | 亮 | `#F4F1EC` | `#22252B` | `#22252B` `#C2492F` `#3A7CA5` `#E3A23A` `#5E9E6E` `#8C6BB1` `#D0758B` | spinart |
| `CINDER` | 深 | `#1C1512` | `#F3E7DA` | `#F3E7DA` `#F28C28` `#E8C547` `#D1495B` `#66A5AD` `#B07BAC` `#8FB996` | spinart |
| `MIST` | 亮 | `#EEF2F3` | `#1E2A33` | `#1E2A33` `#3C6E91` `#D1603D` `#55A38E` `#E2B33C` `#7D5BA6` `#A3A9AF` | spinart |

### `cover_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `FRESCO` | 亮 | `#F3ECE2` | `#2B2622` | `#2B2622` `#B5462E` `#2D6A8E` `#D9A23A` `#5E8C61` `#8E5A9B` `#C97B63` | coverart |
| `CRYPT` | 深 | `#14121A` | `#ECE6F0` | `#ECE6F0` `#E8A33D` `#58A4B0` `#D1495B` `#A3C46C` `#B48CD9` `#F2D07A` | coverart |
| `LEAD` | 深 | `#1A1F24` | `#E9EEF0` | `#E9EEF0` `#F05D5E` `#2EC4B6` `#FFBF69` `#7B9EF0` `#C3E991` `#E7A6D1` | coverart |
| `VITRAIL` | 亮 | `#F4F2EE` | `#1D2433` | `#1D2433` `#C0392B` `#1F6FB2` `#E3A008` `#16A085` `#8E44AD` `#D35400` | coverart |

### `tree_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `MOSS` | 深 | `#162019` | `#E9EFE4` | `#E9EFE4` `#9BC53D` `#E8A33D` `#5DA9A6` `#D9644A` `#C3A6D8` `#F2D16B` | treeart |
| `BIRCH` | 亮 | `#F5F1E8` | `#26231F` | `#26231F` `#3E7C59` `#C8553D` `#2E6E9E` `#D9A441` `#8A5A9E` `#7FA34B` | treeart |
| `CANOPY` | 深 | `#0F1B1E` | `#E6F0EE` | `#E6F0EE` `#7BC67E` `#F2B134` `#4FA3C7` `#EF6F6C` `#B9A7E8` `#E9E07A` | treeart |
| `LICHEN` | 亮 | `#EEF0E6` | `#22281F` | `#22281F` `#5B8E3E` `#B5543A` `#3C7A9B` `#C9A227` `#7C5C9E` `#93A97B` | treeart |

### `chladni_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `VIOLIN` | 深 | `#1A1210` | `#F2E6D8` | `#F2E6D8` `#B5632E` `#E8C27A` `#6E8B74` `#C9503C` `#9C7FB0` `#5B8DB8` | chladniart |
| `ROSIN` | 亮 | `#F4EEE2` | `#2A231C` | `#2A231C` `#A84C2C` `#3D6E8C` `#C99A3B` `#5E7F52` `#8B5E96` `#C87A5A` | chladniart |
| `MAPLE` | 深 | `#121A22` | `#E9EEF2` | `#E9EEF2` `#E2A04A` `#5FB4C9` `#E86A58` `#A7C96B` `#C7A1E0` `#F0D58A` | chladniart |
| `HORN` | 亮 | `#EFECE6` | `#1F2329` | `#1F2329` `#2F6690` `#C2523C` `#3A8F6E` `#D19A2E` `#7254A3` `#9AA3AD` | chladniart |

### `pers_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `GRAPHITE` | 深 | `#17191C` | `#E8E8E4` | `#E8E8E4` `#F2A541` `#4FB3BF` `#E4572E` `#A1C181` `#B79FD6` `#F4D35E` | persart |
| `NEWSPRINT` | 亮 | `#F3F1EB` | `#23211E` | `#23211E` `#C1442E` `#2A6F97` `#D4A021` `#4E8D5E` `#7D5BA6` `#B86B4B` | persart |
| `NIGHTFALL` | 深 | `#0E1525` | `#E7ECF4` | `#E7ECF4` `#F7B267` `#62B6CB` `#F25C54` `#B8E1A1` `#C3A6E8` `#FFE66D` | persart |
| `PUMICE` | 亮 | `#EEEDEA` | `#1E2228` | `#1E2228` `#3D5A80` `#D1603D` `#3C8D7D` `#D9A441` `#7A5C9E` `#98A2AD` | persart |

### `tiling_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `AZULEJO` | 亮 | `#F4F1EA` | `#1F2A44` | `#1F2A44` `#2B5FA8` `#E2A33B` `#C7472E` `#4F8F6A` `#8C5FA8` `#7FA7D9` | tilingart |
| `PARQUET` | 深 | `#1B1612` | `#F1E4D3` | `#F1E4D3` `#D98E3F` `#8C5A3C` `#E8C27A` `#5E7F6E` `#B86B4B` `#C9A68A` | tilingart |
| `INLAY` | 深 | `#10161F` | `#E8EEF2` | `#E8EEF2` `#F2B134` `#3FA7D6` `#EE6352` `#59CD90` `#C08DE8` `#FAC05E` | tilingart |
| `TESSERA` | 亮 | `#EFEAE2` | `#262019` | `#262019` `#B23A48` `#2F6690` `#E0A458` `#3A7D44` `#7D4E9E` `#C97B4A` | tilingart |

### `mod_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `LAPIS` | 深 | `#0D1B2E` | `#E8EEF6` | `#E8EEF6` `#F2B134` `#3E8ED0` `#E2574C` `#5CC8A1` `#B48CE0` `#F7D774` | modart |
| `OPAL` | 亮 | `#F5F2EE` | `#22252C` | `#22252C` `#D1495B` `#00798C` `#EDAE49` `#30638E` `#8E7DBE` `#66A182` | modart |
| `CINNABAR` | 深 | `#1C1210` | `#F4E7DC` | `#F4E7DC` `#E34A33` `#F6A04D` `#4F9FA8` `#F2D492` `#8C6BB1` `#A3C585` | modart |
| `IRIS` | 亮 | `#F1F0F6` | `#1F1C2C` | `#1F1C2C` `#6A4C93` `#1982C4` `#8AC926` `#FFCA3A` `#FF595E` `#4D908E` | modart |

### `ell_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `GARNET` | 深 | `#170E13` | `#F3E9E2` | `#F3E9E2` `#E0475B` `#F4A259` `#5B9E8D` `#F4E285` `#9D7BC4` `#64B6E0` | ellipart |
| `CELADON` | 亮 | `#EEF2EA` | `#1E2A26` | `#1E2A26` `#C8553D` `#2D7DD2` `#E89B2C` `#3E8E7E` `#8963BA` `#D97B93` | ellipart |
| `MALACHITE` | 深 | `#0B1A17` | `#E6F0EA` | `#E6F0EA` `#F2C14E` `#4CB5AE` `#F78154` `#A7D676` `#B49FD8` `#5FA8D3` | ellipart |
| `SAFFRON` | 亮 | `#F7F1E3` | `#2A2118` | `#2A2118` `#D1495B` `#2E86AB` `#E09F3E` `#3B8B5A` `#7B5EA7` `#E07A5F` | ellipart |

### `prime_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `COMET` | 深 | `#0A0F1F` | `#E9ECF5` | `#E9ECF5` `#FFB347` `#5DA9E9` `#FF6F61` `#B8E986` `#C3A6FF` `#FFE066` | primeart |
| `ZENITH` | 深 | `#101418` | `#EFEDE6` | `#EFEDE6` `#F25F5C` `#70C1B3` `#FFE066` `#247BA0` `#B39CD0` `#F4A261` | primeart |
| `MAGNOLIA` | 亮 | `#F8F4EF` | `#24212B` | `#24212B` `#C44536` `#197278` `#E0A100` `#283D3B` `#8E6C8A` `#D88C6C` | primeart |
| `CHAMOIS` | 亮 | `#F3ECDC` | `#2B2620` | `#2B2620` `#B5452E` `#2F6F9F` `#D19A2A` `#4E8B57` `#7A5C9E` `#C9733E` | primeart |

### `root_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `SAPPHIRE` | 深 | `#0B1330` | `#E8ECF8` | `#E8ECF8` `#F5B841` `#4FB0C6` `#F07167` `#9ED36A` `#B79CED` `#FFD6A5` | rootart |
| `ONYX` | 深 | `#121212` | `#EDEAE4` | `#EDEAE4` `#E76F51` `#2A9D8F` `#E9C46A` `#8AB17D` `#9381FF` `#F4A261` | rootart |
| `TOPAZ` | 亮 | `#FBF5E9` | `#26231F` | `#26231F` `#C1440E` `#1D6A96` `#E3A008` `#3F7D20` `#7B3F8C` `#D96C3F` | rootart |
| `PEARL` | 亮 | `#F2F1EE` | `#1E2230` | `#1E2230` `#B83B5E` `#2B6CB0` `#F08A24` `#2F855A` `#6B46C1` `#C05621` | rootart |

### `gasket_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `LAGOON` | 深 | `#06202A` | `#E6F1F2` | `#E6F1F2` `#FFB86B` `#3FC1C9` `#FC5185` `#A8E6CF` `#B5A1E6` `#FFE57F` | gasketart |
| `HARBOR` | 深 | `#141821` | `#ECE8DF` | `#ECE8DF` `#E07A5F` `#81B29A` `#F2CC8F` `#3D85C6` `#C49BBB` `#F4A259` | gasketart |
| `DAWN` | 亮 | `#FBF3EC` | `#2C2433` | `#2C2433` `#D1495B` `#00798C` `#EDAE49` `#30638E` `#8E7DBE` `#E8875B` | gasketart |
| `SHELL` | 亮 | `#F4EFE9` | `#22303C` | `#22303C` `#C8553D` `#28666E` `#F2A541` `#5C9EAD` `#8F5E9E` `#B7AB98` | gasketart |

### `group_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `CARMINE` | 深 | `#1A0E12` | `#F5EBE6` | `#F5EBE6` `#E63946` `#F4A261` `#2A9D8F` `#E9C46A` `#8D99AE` `#A8DADC` | groupart |
| `SPRUCE` | 深 | `#0E1A18` | `#E9F1EC` | `#E9F1EC` `#F6AE2D` `#33A1FD` `#F26419` `#86BA90` `#C4A5E8` `#FBE7C6` | groupart |
| `FLAX` | 亮 | `#F6F1E4` | `#2B2A26` | `#2B2A26` `#BF4342` `#3A7CA5` `#E4A11B` `#4A7C59` `#7E5A9B` `#D9824B` | groupart |
| `CREAM` | 亮 | `#FAF6EE` | `#1F2430` | `#1F2430` `#C0392B` `#2C7DA0` `#E67E22` `#27AE60` `#8E44AD` `#16A085` | groupart |

### `design_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `PRIMER` | 亮 | `#F7F3EA` | `#1B1B1E` | `#1B1B1E` `#D62828` `#1D3557` `#F4A300` `#2A9D8F` `#7B2CBF` `#E76F51` | designart |
| `BLUEPRINT` | 深 | `#0E2A47` | `#E8F1F8` | `#E8F1F8` `#FFD166` `#7FDBFF` `#FF7F50` `#B8F2E6` `#C3B1E1` `#F7A1C4` | designart |
| `SORBET` | 亮 | `#FFF7F0` | `#2D2A32` | `#2D2A32` `#EF476F` `#118AB2` `#FFB703` `#06A77D` `#8338EC` `#FB8500` | designart |
| `NAVY` | 深 | `#101828` | `#F0EDE6` | `#F0EDE6` `#F94144` `#43AA8B` `#F9C74F` `#577590` `#F8961E` `#90BE6D` | designart |

### `ising_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `MAGNET` | 深 | `#0D1117` | `#EDEFF2` | `#EDEFF2` `#FF6B6B` `#4ECDC4` `#FFD93D` `#6C9BD2` `#C77DFF` `#F4A261` | isingart |
| `FROST` | 亮 | `#F3F6F9` | `#1C2430` | `#1C2430` `#E63946` `#457B9D` `#F4A261` `#2A9D8F` `#8338EC` `#E76F51` | isingart |
| `KILN` | 深 | `#160F0C` | `#F6EDE4` | `#F6EDE4` `#FF7A45` `#3FA7D6` `#FAD02C` `#7BC67E` `#B892FF` `#E85D75` | isingart |
| `SLEET` | 亮 | `#F1F1EE` | `#22252B` | `#22252B` `#C1121F` `#1D70A2` `#D98E04` `#2D6A4F` `#6A4C93` `#E07A5F` | isingart |

### `quasi_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `GILT` | 深 | `#14110B` | `#F4EDDD` | `#F4EDDD` `#E9B44C` `#9B2915` `#50A2A7` `#E4D6A7` `#1C4B5A` `#C86B3C` | quasiart |
| `PEACOCK` | 深 | `#071A1F` | `#E6F2EF` | `#E6F2EF` `#00A6A6` `#EFCA08` `#F49F0A` `#0D5C63` `#BC4B51` `#8CB369` | quasiart |
| `ALABASTER` | 亮 | `#F5F2EC` | `#272522` | `#272522` `#B5443B` `#2F6690` `#D9A441` `#3A7D44` `#6E4C9E` `#C76D3A` | quasiart |
| `TERRAZZO` | 亮 | `#F2EDE5` | `#2E2A27` | `#2E2A27` `#C65D3B` `#3E7CB1` `#E1A73A` `#5A8F5C` `#A0527D` `#7FA7B5` | quasiart |

### `poly_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `VERDIGRIS` | 深 | `#0D2421` | `#E8F1EC` | `#E8F1EC` `#3FB8AF` `#F2C14E` `#E36414` `#7BC67E` `#9A8FD9` `#F28482` | polyart |
| `SEPIA` | 深 | `#1C1510` | `#F1E6D6` | `#F1E6D6` `#D9A05B` `#B5523B` `#6C9A8B` `#E8C547` `#8C6A9F` `#C97B4A` | polyart |
| `CERAMIC` | 亮 | `#EEF1F3` | `#1F2A36` | `#1F2A36` `#2B59C3` `#E07A5F` `#F2CC8F` `#3D9970` `#8D5A97` `#D64933` | polyart |
| `GOUACHE` | 亮 | `#F3ECE0` | `#2A2420` | `#2A2420` `#D1495B` `#2E86AB` `#EDAE49` `#00798C` `#8E5572` `#66A182` | polyart |

### `graph_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `INKWELL` | 深 | `#0F1729` | `#E8ECF4` | `#E8ECF4` `#F6C445` `#FF6B6B` `#4ECDC4` `#A78BFA` `#F49D37` `#7BD389` | graphart |
| `CHARCOAL` | 深 | `#1C1C1E` | `#EDEDED` | `#EDEDED` `#FF8C42` `#5BC0EB` `#FDE74C` `#9BC53D` `#E55934` `#C3A6FF` | graphart |
| `MARZIPAN` | 亮 | `#F5EEE3` | `#2B2622` | `#2B2622` `#C8553D` `#2D7DD2` `#F2A541` `#3E885B` `#8E5572` `#4F6D7A` | graphart |
| `WHEAT` | 亮 | `#F4EFE6` | `#1F2933` | `#1F2933` `#D7263D` `#1B998B` `#F49D37` `#3F88C5` `#7B2D26` `#8E9AAF` | graphart |

### `class_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `AMBER` | 深 | `#1A1208` | `#F5E9D6` | `#F5E9D6` `#F2A93B` `#E2583E` `#5DB7B0` `#9A7FD1` `#F6D06F` `#7FB069` | classart |
| `COBALT` | 深 | `#0B1E3F` | `#EAF0FA` | `#EAF0FA` `#FFB547` `#FF6F59` `#43C6AC` `#B39DDB` `#FFE08A` `#7CC6FE` | classart |
| `PARCHMENT` | 亮 | `#F3ECDD` | `#2A2420` | `#2A2420` `#B33F40` `#2F6690` `#D99A2B` `#3A7D44` `#7A4E8C` `#6C8EAD` | classart、fontart |
| `MULBERRY` | 亮 | `#F6EEF2` | `#2B1A2A` | `#2B1A2A` `#8E3B6E` `#2A7F9E` `#E0A030` `#4E8D5B` `#C4573A` `#6B5CA5` | classart |

### `little_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `NEBULA` | 深 | `#0A0C1C` | `#ECEAF6` | `#ECEAF6` `#FFB86B` `#FF6E8A` `#7AD7F0` `#B79CFF` `#FFE18A` `#7CE0A8` | littleart |
| `SABLE` | 深 | `#121212` | `#F1ECE2` | `#F1ECE2` `#E9A23B` `#E05A47` `#4DB6AC` `#9C8ADE` `#F4D35E` `#88B04B` | littleart |
| `BONE` | 亮 | `#F2EFE8` | `#22201E` | `#22201E` `#C2452D` `#2C6E91` `#D69A2D` `#3F7F4C` `#7D4E8C` `#5F7C8A` | littleart |
| `POLLEN` | 亮 | `#F7F1DE` | `#2A2416` | `#2A2416` `#B5462E` `#2F6B8A` `#C99A1E` `#4E7F3A` `#8A4F7D` `#4F6E73` | littleart |

### `lattice_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `GRANITE` | 深 | `#1B1D22` | `#ECEDEF` | `#ECEDEF` `#F0A04B` `#E15554` `#4ABDAC` `#A28BD4` `#F6D55C` `#7BC67E` | latticeart |
| `CORNFLOWER` | 亮 | `#EEF2F8` | `#1C2333` | `#1C2333` `#3D5A98` `#E07A5F` `#81B29A` `#F2CC8F` `#9B5DE5` `#3D405B` | latticeart |
| `TOFFEE` | 亮 | `#F4ECE1` | `#2B1E16` | `#2B1E16` `#B5562F` `#3B7080` `#D4A03A` `#6B8F47` `#8C5383` `#59788E` | latticeart |
| `GLAZE` | 深 | `#0E2230` | `#E9F1F2` | `#E9F1F2` `#F7B267` `#F25F5C` `#70C1B3` `#B8A1E3` `#FFE066` `#9CD08F` | latticeart |

### `klein_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `MOONSTONE` | 深 | `#0C1020` | `#E8ECF6` | `#E8ECF6` `#8FB8FF` `#FFB4A2` `#B5E48C` `#CDB4DB` `#FFD166` `#72DDF7` | kleinart |
| `LACQUER` | 深 | `#1A0E0E` | `#F6E7D8` | `#F6E7D8` `#E63946` `#F4A261` `#2A9D8F` `#E9C46A` `#A8DADC` `#B5838D` | kleinart |
| `INDRA` | 亮 | `#F4F1EA` | `#1E1B2E` | `#1E1B2E` `#3A6EA5` `#C0392B` `#D4A017` `#2E8B57` `#7B3F99` `#5D737E` | kleinart |
| `TWILIGHT` | 深 | `#141022` | `#EEE8F6` | `#EEE8F6` `#F72585` `#4CC9F0` `#F9C74F` `#90BE6D` `#B388EB` `#F8961E` | kleinart |

### `billi_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `BAIZE` | 深 | `#0F3B2E` | `#EEF2E6` | `#EEF2E6` `#F2C14E` `#E76F51` `#8ECAE6` `#F7A6C0` `#B8E07A` `#C9B8F0` | billiart |
| `CUESTICK` | 亮 | `#F5F0E3` | `#24201A` | `#24201A` `#B8432F` `#2C6E8F` `#D19A2A` `#3E7D4F` `#7B4C8C` `#6B7F86` | billiart |
| `CUSHION` | 深 | `#1E2A38` | `#EAF0F6` | `#EAF0F6` `#7FC8F8` `#FFB35C` `#FF6F91` `#A7E07B` `#C3A6FF` `#FFE066` | billiart |
| `MAHOGANY` | 深 | `#2B1410` | `#F4E6D8` | `#F4E6D8` `#E9A23B` `#D1495B` `#66A5AD` `#EDD382` `#9C89B8` `#8FBC8F` | billiart |

### `automa_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `PHOSPHOR` | 深 | `#07140F` | `#D8F5E4` | `#D8F5E4` `#39FF88` `#FFB000` `#00C2FF` `#FF5470` `#B98CFF` `#F4F45A` | automaart |
| `RISO` | 亮 | `#F3EEE4` | `#1F1B24` | `#1F1B24` `#FF4F6E` `#0078BF` `#FFB511` `#00A95C` `#765BA7` `#F26B3A` | automaart |
| `HEDDLE` | 亮 | `#EFE6D6` | `#2A2320` | `#2A2320` `#A63D40` `#1E5F74` `#E9B44C` `#50723C` `#7E4E8C` `#D07C4B` | automaart |
| `CIRCUIT` | 深 | `#0E1222` | `#E6E9F5` | `#E6E9F5` `#FF6B6B` `#4ECDC4` `#FFE66D` `#A06CD5` `#5DA9E9` `#F7A072` | automaart |

### `amoe_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `MEMBRANE` | 深 | `#0B1F24` | `#E4F1EE` | `#E4F1EE` `#7FD6C2` `#F6B26B` `#E86A92` `#B4A7F5` `#F9E07F` `#5FB4E8` | amoeart |
| `AGAR` | 亮 | `#F4EFE2` | `#262118` | `#262118` `#C0504D` `#3B7EA1` `#D9A441` `#5B8C51` `#8D5A97` `#C77D4A` | amoeart |
| `SPORE` | 深 | `#1A1026` | `#EFE7F7` | `#EFE7F7` `#FF9F6E` `#7EE0C3` `#F2C14E` `#E55381` `#8FB8FF` `#C3F584` | amoeart |
| `PETRI` | 亮 | `#EAF1F2` | `#1D2830` | `#1D2830` `#D1495B` `#00798C` `#EDAE49` `#30638E` `#7A5C99` `#66A182` | amoeart |

### `orbit_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `ORRERY` | 深 | `#10141F` | `#F1E9D8` | `#F1E9D8` `#E8B04B` `#5CC8E0` `#E5606F` `#9BD46B` `#B79CED` `#F49D5A` | orbitart |
| `ALMAGEST` | 亮 | `#F3EDDF` | `#2A231B` | `#2A231B` `#B4442F` `#2F6E8E` `#C9922A` `#4C7F4A` `#7C4F8F` `#5E7C85` | orbitart |
| `ZODIAC` | 深 | `#160F24` | `#EDE6F7` | `#EDE6F7` `#FFB454` `#6EE7D2` `#FF6F91` `#A3E36B` `#9AA8FF` `#FFE08A` | orbitart |
| `PERIGEE` | 亮 | `#E9EFF4` | `#1B2430` | `#1B2430` `#C8553D` `#28666E` `#E2A33B` `#3E6FB0` `#7D5BA6` `#4F8A5B` | orbitart |

### `rain_pal`：雨世界（Rain World）區域地圖，顏色取自 wiki 地圖的像素統計；RAIN1、RAIN2 各 10 個

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `RW_OUTSKIRTS` | 深 | `#0E221C` → `#040A08` | `#DDF5EC` | `#34C69D` `#8FE8CC` `#249274` `#F2D16B` `#186C55` `#C9F2E4` `#5FA8D3` | permart |
| `RW_INDUSTRIAL` | 深 | `#132527` → `#05090A` | `#E6F7F8` | `#74CDD4` `#B9ECEF` `#4E8D92` `#F28C5B` `#39696E` `#64B2B8` `#E8D9A0` | permart |
| `RW_DRAINAGE` | 深 | `#1E0B24` → `#07030A` | `#F4E3F8` | `#B531CB` `#E59AF2` `#9727A9` `#5FD3C6` `#7A2189` `#D46BE6` `#F6C35B` | permart |
| `RW_GARBAGE` | 深 | `#1A2010` → `#060804` | `#EEF3DD` | `#88B53C` `#C3E07E` `#6B902E` `#D9A441` `#7A7A72` `#567424` `#B8B8A8` | — |
| `RW_SHORELINE` | 深 | `#1B231B` → `#070A07` | `#EFE7CE` | `#EFE7CE` `#507253` `#8FB592` `#72716B` `#C9B98A` `#466A49` `#6E9CB0` | fontart |
| `RW_CITADEL` | 深 | `#1E1E21` → `#08080A` | `#E4E4EC` | `#6363D3` `#A3A3F0` `#6E6E6E` `#5252B1` `#B0B0B8` `#4A4A4A` `#D9C46A` | — |
| `RW_PEBBLES` | 深 | `#26262A` → `#0B0B0D` | `#F0F0F2` | `#12E63D` `#FA00F9` `#8F8F8F` `#6E6E6E` `#B8FFC6` `#FF9CFE` `#5C5C5C` | permart |
| `RW_CHIMNEY` | 深 | `#2A0D04` → `#0C0401` | `#FFE5D6` | `#C63A06` `#F27A3D` `#912803` `#F5C26B` `#7A2002` `#E0A080` `#AF3305` | permart |
| `RW_SKY` | 亮 | `#FBE3CC` → `#EBC6A6` | `#2A1F18` | `#362E28` `#B5603C` `#6A5645` `#4F7896` `#8E6E55` `#8E3B2E` `#A88568` | hachimen、permart |
| `RW_SUBTERRANEAN` | 深 | `#3A1212` → `#100505` | `#FFF6C7` | `#FBEF00` `#FFF57A` `#E04E2E` `#B07A5E` `#6B392E` `#A8D8E0` `#C9A07A` | permart |
| `RW_FARM` | 深 | `#14222A` → `#05090B` | `#E4EEF2` | `#6493A6` `#A9CAD7` `#486976` `#E3B26A` `#527887` `#C9DCE4` `#B07FA3` | — |
| `RW_EXTERIOR` | 深 | `#2A140D` → `#0C0604` | `#FFEBD0` | `#FCB444` `#FFD58A` `#C8423A` `#8D1229` `#715846` `#E8C9A0` `#A88464` | — |
| `RW_ROT` | 深 | `#1A1622` → `#060508` | `#EDEAF5` | `#B256EC` `#00D6FA` `#A3B7D5` `#942CD0` `#3C8FA8` `#E2E8F2` `#F0A35E` | permart |
| `RW_RUBICON` | 深 | `#3A0A02` → `#120301` | `#FFE2CC` | `#CE7000` `#FF9A3C` `#8E1A06` `#F4D06F` `#670F00` `#E8B48A` `#7FA7B8` | — |
| `RW_MOON` | 深 | `#141A2E` → `#05070D` | `#F4F4E2` | `#E7EB46` `#9CBC85` `#7B78C8` `#F5F7A8` `#4F4C91` `#C6D9B8` `#E39A6B` | fontart、permart |
| `RW_SIGNAL` | 深 | `#22111D` → `#080407` | `#FCE8F5` | `#F483D3` `#FFC2EC` `#AB5B94` `#7FE0D0` `#CC6DB1` `#8D4B79` `#F2D27A` | hachimen、permart |
| `RW_STORMY` | 深 | `#1A1430` → `#07050E` | `#EEE8FF` | `#8D62FF` `#C2AEFF` `#714ECF` `#F7B267` `#4E3690` `#E0D8FF` `#6FC3DF` | — |
| `RW_CORAL` | 深 | `#0E1D2E` → `#04080D` | `#E6F1FF` | `#59A5F6` `#A9D0FB` `#4B8BCF` `#F28A7A` `#284B70` `#D4E7FD` `#F5C99B` | hachimen、permart |
| `RW_URBAN` | 亮 | `#FDF3B8` → `#EBDA8A` | `#2A2615` | `#2F2B19` `#766E46` `#514C2E` `#B5523B` `#948754` `#3E6A8A` `#B8A868` | permart |
| `RW_DECAY` | 深 | `#1A141E` → `#050406` | `#F1E8F5` | `#946DA6` `#C8A8D6` `#694D76` `#E6C27A` `#785887` `#DCCFE3` `#7FB0A0` | fontart |

### `apostol_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `SETS_NIGHT` | 深 | `#111827` | `#F2EBDD` | `#F2EBDD` `#F4B942` `#4FC3C9` `#E86A5C` `#9CD67A` `#B39DF0` `#F28F3B` | apostolart |
| `SETS_PLUM` | 深 | `#1E1326` | `#F3E9F2` | `#F3E9F2` `#FFB45A` `#67D5C8` `#FF7A8A` `#B3E37A` `#A9B4FF` `#FFE18C` | apostolart |
| `SETS_VELLUM` | 亮 | `#F4EEE1` | `#22201C` | `#22201C` `#B5432F` `#2C6E91` `#D19A2A` `#4D7F4E` `#7A4E8F` `#5D7A84` | apostolart |
| `SETS_MIST` | 亮 | `#E8EEF2` | `#1A2430` | `#1A2430` `#C9513A` `#2A6F77` `#DDA23A` `#3F6FB3` `#7E5BA8` `#4D8A5A` | apostolart |
| `TOPO_TEAL` | 深 | `#0E1D21` | `#EAF2EE` | `#EAF2EE` `#F2B84B` `#58C4D6` `#EF6F6C` `#A5D86E` `#B49CF2` `#F49A55` | apostolart |
| `TOPO_LINEN` | 亮 | `#F1ECE3` | `#1F2328` | `#1F2328` `#B8432F` `#2B6A8F` `#C9952C` `#4F7E4B` `#7B4F92` `#5F7883` | apostolart |
| `LIMIT_INK` | 深 | `#141A2E` | `#EEF0F7` | `#EEF0F7` `#F5C451` `#62C6F2` `#F2766B` `#9FDB8A` `#C3A6F5` `#F6A35E` | apostolart |
| `LIMIT_PAPER` | 亮 | `#EDF1EA` | `#1D2622` | `#1D2622` `#B3412E` `#28678A` `#C99229` `#3F7D4F` `#74508F` `#5B7680` | apostolart |
| `DERIV_DUSK` | 深 | `#17142A` | `#F1ECF6` | `#F1ECF6` `#F7C35F` `#5CC8E0` `#F27C84` `#A6DD86` `#B9A3F7` `#F7A46B` | apostolart |
| `DERIV_CREAM` | 亮 | `#F5F0E4` | `#211F2B` | `#211F2B` `#B6402F` `#2A6990` `#CF9426` `#467E4D` `#7A4D93` `#5E7782` | apostolart |
| `BV_SLATE` | 深 | `#131A22` | `#EDF0EA` | `#EDF0EA` `#F3B94D` `#5BC2D8` `#F07A70` `#A4D97F` `#B7A0F2` `#F59F5F` | apostolart |
| `BV_SAND` | 亮 | `#F3EEE2` | `#22211E` | `#22211E` `#B2442F` `#2C6B8E` `#CB9128` `#4A7D4C` `#78508F` `#5C7681` | apostolart |

### `hk_pal`：空洞騎士（Hollow Knight）19 個區域，顏色取自 wiki 各區域地圖的像素統計（Godhome、White Palace 取自截圖，亮底）；要另外 import combkit.draw.hk_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `HK_ABYSS` | 深 | `#141414` → `#040404` | `#FAFAFA` | `#FAFAFA` `#D1D1D1` `#6A6A6A` `#9C8FD0` `#505050` `#8E8E8E` `#3A3A3A` | — |
| `HK_BASIN` | 深 | `#1A1A1A` → `#010101` | `#FBFBFB` | `#AAAAAA` `#FBFBFB` `#707070` `#D9B26A` `#505050` `#929292` `#6E8FA8` | — |
| `HK_TEARS` | 深 | `#1C1E2B` → `#010202` | `#E8EAF6` | `#8F92AE` `#C9CBE0` `#71738D` `#51536E` `#6F9FD8` `#2F3249` `#E3C77A` | fontart |
| `HK_COLOSSEUM` | 深 | `#24231F` → `#050505` | `#FCFCFC` | `#B2B0AD` `#FCFCFC` `#92908D` `#D9853B` `#4E4E4C` `#48443B` `#C24B3A` | — |
| `HK_CRYSTAL` | 深 | `#251E26` → `#020203` | `#FDFCFD` | `#C7B6C9` `#B6A8B8` `#A898A9` `#685869` `#F08CC0` `#524C52` `#7FD6E8` | fontart |
| `HK_DEEPNEST` | 深 | `#1A1E24` → `#010102` | `#E6E8EE` | `#868A94` `#B9BDC6` `#686C76` `#565A65` `#C9B27A` `#494D57` `#8E3B46` | — |
| `HK_DIRTMOUTH` | 深 | `#1B2328` → `#030303` | `#FCFCFC` | `#B3B3B3` `#FCFCFC` `#707070` `#525D63` `#E8C26A` `#4A5357` `#8FB8C8` | — |
| `HK_FOG` | 深 | `#2A2229` → `#050505` | `#F8E3F4` | `#EFD7EA` `#B69AB0` `#766773` `#6B5868` `#8FD3E0` `#483845` `#E7B85C` | — |
| `HK_CROSSROADS` | 深 | `#1F262C` → `#020202` | `#F2F7FA` | `#B4C9D4` `#95A9B4` `#748892` `#A7BBC7` `#E8A85A` `#374852` `#D9DDE0` | — |
| `HK_FUNGAL` | 深 | `#26281F` → `#040404` | `#FAFBF7` | `#C8CCB2` `#EBEFD6` `#ADB095` `#696C54` `#E3A84B` `#484B36` `#7FB6A8` | — |
| `HK_GODHOME` | 亮 | `#FCEDB5` → `#F2CB99` | `#2B1E1E` | `#4A3636` `#6F4F4A` `#372A2B` `#B8864E` `#D3AC8C` `#8F6A5E` `#5B7FA6` | — |
| `HK_GREENPATH` | 深 | `#212A1F` → `#020202` | `#F1F6EF` | `#AAB9A6` `#97A892` `#778873` `#566752` `#B9D46A` `#374533` `#D98A6A` | fontart |
| `HK_HIVE` | 深 | `#2A2519` → `#030403` | `#FBF6E4` | `#E5DBB2` `#CEC597` `#70694C` `#F2B632` `#554E31` `#A89B6A` `#D9822B` | — |
| `HK_CLIFFS` | 深 | `#1E1F22` → `#050505` | `#FCFCFC` | `#D2D2D2` `#FCFCFC` `#8F8F8F` `#707070` `#8FB4D9` `#4E4E4E` `#C9B48A` | — |
| `HK_EDGE` | 深 | `#26231F` → `#030303` | `#F5F1EA` | `#CAC4BB` `#B6B1A9` `#98928A` `#777269` `#E0A35A` `#50504C` `#7C9AB5` | — |
| `HK_GARDENS` | 深 | `#1A231B` → `#030303` | `#EEF5EF` | `#97A899` `#88978A` `#788779` `#4B594D` `#C77BA8` `#68776A` `#E6D36B` | — |
| `HK_RESTING` | 深 | `#2A211C` → `#020202` | `#FBF3EE` | `#CDB5A6` `#AF9889` `#C6AB9A` `#6D5649` `#9FB7E0` `#483529` `#E8C77A` | — |
| `HK_WATERWAYS` | 深 | `#1A2A2A` → `#030304` | `#EAF7F7` | `#A7D0D1` `#8DB2B2` `#6D9292` `#4E6F70` `#B5C26A` `#2C4C4D` `#D98C6A` | — |
| `HK_PALACE` | 亮 | `#F2FBFD` → `#D4E9F5` | `#1C2030` | `#333848` `#4F566A` `#6C778D` `#C9A64A` `#8999AE` `#778AAA` `#9B5B7A` | — |

### `bm_pal`：黑山（Black Mesa）19 個主線章節，顏色取自 Steam 指南裡各章地圖截圖的像素統計；要另外 import combkit.draw.bm_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `BM_INBOUND` | 深 | `#1C2226` → `#080A06` | `#FAF7FC` | `#AFB2B0` `#74EF0F` `#755749` `#4E6876` `#D1CBCF` `#527625` `#F2B84B` | — |
| `BM_ANOMALOUS` | 深 | `#162B35` → `#0F100E` | `#EAF6FB` | `#73CBEB` `#4F8FAC` `#68B4D3` `#396F88` `#E8A04A` `#30556A` `#F2E6C9` | — |
| `BM_UNFORESEEN` | 深 | `#291808` → `#0C0A07` | `#FBEBD6` | `#F1700E` `#ABAF94` `#866934` `#775B31` `#FFD089` `#4A3111` `#763507` | — |
| `BM_OFFICE` | 深 | `#1E2220` → `#0D0907` | `#EEF4F0` | `#B2C7B9` `#95A69A` `#89968D` `#6A756F` `#D0281A` `#2E4D4E` `#E8C35A` | — |
| `BM_HOSTILES` | 深 | `#2A1510` → `#120F0C` | `#FFF0E0` | `#FBAD72` `#FFD089` `#D48654` `#B06F46` `#946445` `#6E8B5A` `#5E8FB8` | — |
| `BM_BLASTPIT` | 深 | `#302C12` → `#100C08` | `#F6F8E6` | `#8DB629` `#70A414` `#8D6F4F` `#745433` `#E8D27A` `#78664E` `#C2522E` | — |
| `BM_POWERUP` | 深 | `#2D130C` → `#090805` | `#FFECE8` | `#D02E12` `#FAFDF9` `#B02613` `#8B1B11` `#71756C` `#F2B43A` `#5E9FC8` | — |
| `BM_RAIL` | 深 | `#15182F` → `#0E0806` | `#F4EEE4` | `#AC916A` `#8C6F4C` `#796746` `#906736` `#5E6FB8` `#76300B` `#F2C14E` | — |
| `BM_APPREHENSION` | 深 | `#29180A` → `#0C0703` | `#FDFCF9` | `#FDFCF9` `#AF6935` `#94896E` `#8E532A` `#756C51` `#5FA0B8` `#753B15` | — |
| `BM_RESIDUE` | 深 | `#302A0D` → `#150F04` | `#FFF2D8` | `#EEAD4F` `#A9722E` `#96662A` `#895A25` `#774A18` `#6FA08A` `#C9D46A` | — |
| `BM_ETHICS` | 深 | `#192827` → `#0E0E0C` | `#F5F7FB` | `#CFA877` `#75A6D6` `#B59069` `#906E4C` `#8E4E32` `#5FE08A` `#4A3828` | — |
| `BM_SURFACE` | 深 | `#3A2820` → `#120D0A` | `#FFF4E8` | `#4FAEF2` `#AA7550` `#926C4B` `#D9B48A` `#715649` `#6D4C34` `#E8643A` | — |
| `BM_FORGET` | 深 | `#332618` → `#110C07` | `#FFF3E2` | `#D4A86D` `#CA9254` `#B38853` `#907452` `#8C572D` `#6E8E5A` `#57452E` | — |
| `BM_LAMBDA` | 深 | `#111A27` → `#0E0F0F` | `#F7FDF9` | `#8C928D` `#F7FDF9` `#2F4C75` `#17508D` `#289025` `#6D7470` `#F2A93B` | fontart |
| `BM_XEN` | 深 | `#0D0F33` → `#081014` | `#EAF2FF` | `#50AFCE` `#3091AF` `#2E708F` `#31558A` `#C77BF0` `#2D3673` `#9BE86A` | fontart |
| `BM_GONARCH` | 深 | `#341906` → `#120A04` | `#FFEBD8` | `#C9773F` `#8B4E2A` `#8D4812` `#784625` `#753813` `#E8D3A0` `#5C8A7A` | — |
| `BM_INTERLOPER` | 深 | `#2E0C05` → `#140B05` | `#FFE8E4` | `#D9463A` `#923026` `#74518C` `#881717` `#703473` `#7FD0C0` `#E8B86A` | — |
| `BM_NIHILANTH` | 深 | `#24170F` → `#180D05` | `#FFF2DC` | `#E7BF50` `#D9A059` `#B16F30` `#845623` `#6C7826` `#925D11` `#B07BE0` | — |
| `BM_ENDGAME` | 深 | `#1C2328` → `#07090A` | `#F4F4E2` | `#D3D3AA` `#CDCB97` `#B4AE8E` `#727A87` `#726633` `#C0503A` `#5FA8D8` | — |

### `p2_pal`：Portal 2 八張風格不同的代表地圖，顏色取自 Valve 開發者 wiki 地圖截圖的像素統計（P2_CLEAN 是亮底）；要另外 import combkit.draw.p2_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `P2_VAULT` | 深 | `#2D2919` → `#14110A` | `#FBF3DE` | `#C4B895` `#A89672` `#948A6D` `#D9A441` `#877657` `#6E8B5A` `#736A53` | — |
| `P2_OVERGROWN` | 深 | `#2E302A` → `#141512` | `#F4F6EA` | `#AFAA90` `#6F9A3C` `#8F8A72` `#CDA777` `#706B53` `#4C4D2F` `#FEFEF9` | — |
| `P2_CLEAN` | 亮 | `#ECEAEF` → `#D4D0D6` | `#141518` | `#C8283A` `#514F4D` `#2FA9B4` `#72666A` `#6E5658` `#918B94` `#3E7FD6` | — |
| `P2_FACTORY` | 深 | `#1B2327` → `#0B0E10` | `#EEF4F8` | `#87B2D0` `#7093B1` `#94AAAF` `#FEFE73` `#6B7576` `#C8502E` `#4B5455` | — |
| `P2_SHAFT` | 深 | `#1B232B` → `#0A0C10` | `#E8EEF5` | `#6E8FAE` `#CCAA75` `#53708B` `#4E6478` `#8B7452` `#465666` `#384653` | — |
| `P2_SEVENTIES` | 深 | `#323129` → `#14120D` | `#FFF4DA` | `#A98C58` `#F1D590` `#E8892A` `#8C764E` `#6E694D` `#4FA3D8` `#525346` | fontart |
| `P2_WHEATLEY` | 深 | `#2D3A44` → `#141A20` | `#F2F6FF` | `#698EFA` `#AAB8D0` `#5FE0F0` `#8A94AA` `#7487A9` `#F28A3A` `#6F778A` | — |
| `P2_COOP` | 深 | `#182732` → `#0B1015` | `#EAF4FA` | `#5A8CB8` `#FAFBF4` `#F2A03A` `#2B6A8E` `#8F916E` `#185688` `#34536D` | — |

### `punk_pal`：6 種龐克美學：cyberpunk 霓虹、steampunk 黃銅、atompunk 1950 年代（亮底）、dieselpunk Art Deco、taopunk 硃砂玉綠、bronzepunk 青銅鏽綠，適合 manim 演示；要另外 import combkit.draw.punk_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `PUNK_CYBER` | 深 | `#0D0221` → `#05010F` | `#E8F7FF` | `#FF2A6D` `#05D9E8` `#B967FF` `#F5E663` | — |
| `PUNK_STEAM` | 深 | `#2B1B12` → `#160D08` | `#F2E2C4` | `#C9913D` `#C8743A` `#7FA39A` `#D9C7A0` | — |
| `PUNK_ATOM` | 亮 | `#F3EBD7` → `#E6DCC2` | `#1F2A33` | `#C8381F` `#167A80` `#9A6A08` `#2E4B7A` | — |
| `PUNK_DIESEL` | 深 | `#1E2021` → `#0E0F10` | `#E8E0CC` | `#C8A24A` `#8A9A5B` `#C2553A` `#8FA3AD` | — |
| `PUNK_TAO` | 深 | `#10201C` → `#08100E` | `#F0EAD6` | `#E0453A` `#4FB38A` `#D4AF37` `#5B9BD5` | fontart |
| `PUNK_BRONZE` | 深 | `#1A1410` → `#0C0907` | `#F1E3C8` | `#CD7F32` `#4A9A8A` `#D4A84B` `#C0603F` | — |

### `swatch_pal`：使用者給的 12 張配色卡（6 張 AWSMCOLOR 海報、6 張 color-hex 式配色頁，色碼照卡上的用）與 10 張圖（日本傳統色卡、書法帖、3 張遊戲截圖、3 張書封、明信片、插畫、套書書盒、風景、插畫、繪畫、照片、3 張古早教學錄影帶截圖，色碼是取樣的）；要另外 import combkit.draw.swatch_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `RUSTIC_EARTHLINE` | 深 | `#3E211E` → `#1F100E` | `#F3E6D8` | `#B39070` `#783E30` `#6E6755` | — |
| `WASABI_PLUM` | 深 | `#4A1F3D` → `#240E1E` | `#FFFF66` | `#7FB800` `#FFFF66` | — |
| `SUNBOUND_MAJESTY` | 深 | `#69326E` → `#3A1A3E` | `#EEEDC0` | `#EED455` `#FF6D1F` `#EEEDC0` | — |
| `RUSTIC_INDULGENCE` | 亮 | `#E7E6C2` → `#DCDBB4` | `#4D2D1B` | `#B92216` `#4D2D1B` `#B7C688` | — |
| `MAGMA_MIST` | 深 | `#0A372F` → `#041A16` | `#FFB342` | `#F06F0E` `#FFB342` `#077771` | — |
| `COSMIC_BLAZE` | 深 | `#400086` → `#20004A` | `#FFE3C7` | `#FF6E00` `#FFE3C7` | — |
| `ROUGE_GLAM` | 深 | `#140406` → `#000000` | `#F5D59A` | `#FFA2B2` `#C30C56` `#A90606` `#F5D59A` | — |
| `ROUGE_MAXIMUM` | 深 | `#2A0806` → `#120302` | `#FFE6E0` | `#DB281C` `#CB2023` `#C11D19` `#BA0012` `#A51612` | — |
| `FAM` | 深 | `#280932` → `#040839` | `#F2E4F0` | `#CB2A2A` `#F2E4F0` | — |
| `THOUROTTE` | 深 | `#190F10` → `#0A0606` | `#FAE362` | `#FAE362` `#39766C` `#213FB1` `#23645C` | — |
| `CALM_AUTUMN` | 深 | `#26352E` → `#121A16` | `#C0E5D3` | `#F3C663` `#E6CB39` `#B28862` `#629077` `#C0E5D3` | — |
| `FAIRY_KEI` | 深 | `#5B4A72` → `#3A2E4A` | `#FFFDFA` | `#FBFFD3` `#EED0FF` `#E7FFD8` `#DBF0FF` `#FFFDFA` | — |
| `SABI_SEIJI` | 亮 | `#FEF8EA` → `#E2D8CF` | `#3A2A1E` | `#856244` `#83998D` `#CFA8A9` | fontart |
| `SEAL_SCROLL` | 深 | `#21120D` → `#110906` | `#D9BA83` | `#C3592C` `#CA9E59` `#BD8142` `#886D51` | fontart |
| `PINK_HOT_SPRING` | 深 | `#2A1830` → `#160C1A` | `#F8B6DE` | `#EB9946` `#D99DCF` `#74B5CB` `#CAA6E6` `#B198DF` `#A075A7` | — |
| `CORE_CHAMBER` | 深 | `#050935` → `#03051D` | `#F4EBF4` | `#CF1C67` `#BC9BC7` `#764D99` `#113267` | — |
| `VIOLET_LAKE` | 深 | `#240D61` → `#14063A` | `#FEA3FC` | `#D396FC` `#B887FB` `#9773F2` `#7859D1` `#5743B9` `#382B92` | — |
| `MIR_ORBITAL` | 深 | `#162836` → `#0B141B` | `#F2E2B8` | `#DCA045` `#18758F` `#63764F` `#275F48` | — |
| `GAUSS_MEASURE` | 亮 | `#FEDC98` → `#FAFBEF` | `#3A1208` | `#DC2626` `#DF6239` `#FCB713` | — |
| `PERSISTENT_BEADS` | 深 | `#21372B` → `#101C15` | `#F3E6B0` | `#D3B650` `#A25232` `#B77C40` `#364A32` | — |
| `FLORA_CARD` | 深 | `#3B4F81` → `#1C2648` | `#FFFFFF` | `#D4AF33` `#E9E9EA` `#727C86` | — |
| `SUNNY_YOLK` | 深 | `#563012` → `#2A1608` | `#FAF2D4` | `#F8CA42` `#D5921B` `#CDA972` `#FAF2D4` | — |
| `DONT_PANIC` | 深 | `#111313` → `#060707` | `#ECE7DC` | `#3D8E74` `#D78055` `#A882E0` `#5489BA` | — |
| `CITY_MEADOW` | 深 | `#1E2A48` → `#10172A` | `#EAEDF0` | `#75992F` `#7C94C8` `#A0ACBC` `#EAEDF0` | — |
| `STAR_BUNNY` | 亮 | `#FEFCD3` → `#F7F57B` | `#4E1590` | `#9536F2` `#6E24BA` `#F8CB1B` | — |
| `GLOW_FLOCK` | 深 | `#2F382B` → `#171C15` | `#D9D6BC` | `#9DBAAC` `#D9D6BC` `#707941` `#ABA66D` | — |
| `DUSK_HIGHWAY` | 深 | `#1A1D1E` → `#0C0E0E` | `#92AF95` | `#C49A54` `#BE4C22` `#478467` `#92AF95` | — |
| `RETRO_GRID` | 深 | `#210801` → `#0D0402` | `#E3C7BC` | `#D8401A` `#C3A79D` `#9C7E74` `#5E1500` `#4E0E00` | — |
| `CONGRUENT_SLIDE` | 深 | `#141D14` → `#0D130C` | `#C7C6B5` | `#B8B97C` `#ADAFA0` `#6B6B5C` `#404133` | — |
| `CIRCUMCIRCLE` | 深 | `#101913` → `#0B120E` | `#A5A87F` | `#8C8F67` `#666A46` `#38472A` | — |

### `flag_pal`：6 個亞洲國家國旗（日本、韓國、台灣、印度、泰國、蒙古）的配色，官方色調亮或降彩度並加傳統色當輔助色，適合 manim 演示；要另外 import combkit.draw.flag_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `FLAG_JAPAN` | 亮 | `#F6F1E7` → `#E9E1D0` | `#1E1B1A` | `#BC002D` `#264F78` `#5B7A35` `#9A6B1F` | — |
| `FLAG_KOREA` | 深 | `#0B1A33` → `#050C1A` | `#F7F7F2` | `#E8434F` `#4A8BE0` `#F2C14E` `#4FB89A` | — |
| `FLAG_TAIWAN` | 深 | `#0A0F3D` → `#04061F` | `#F5F5F0` | `#F0414A` `#7C8CF5` `#F29CB4` `#F5F5F0` | fontart |
| `FLAG_INDIA` | 深 | `#0C1030` → `#060818` | `#FAF7F0` | `#FF9933` `#3DB65A` `#6A84EA` `#1FB5B0` | — |
| `FLAG_THAILAND` | 深 | `#2D2A4A` → `#17152A` | `#F4F5F8` | `#E5B73B` `#F0566C` `#A9A4E8` `#F4F5F8` | — |
| `FLAG_MONGOLIA` | 深 | `#0A2240` → `#04111F` | `#FFF6E0` | `#F9CF02` `#EE4552` `#4F9BE0` `#8CC055` | — |

### `back_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `BR_LOBBY` | 深 | `#4A401A` → `#0C0A04` | `#F4EBC2` | `#F4EBC2` `#D8C25A` `#9C8A3C` `#6E5A2A` `#FFF8D6` `#4A3E1A` `#B9A65A` | — |
| `BR_PLAN` | 亮 | `#EADDA6` → `#D3C07A` | `#3B2F12` | `#3B2F12` `#A8372A` `#7A6A2C` `#6B5426` `#C2A14A` `#8A7B49` `#2F5F7A` | — |
| `BR_CONCRETE` | 深 | `#40464B` → `#121417` | `#E2DED6` | `#E2DED6` `#A3A7AA` `#757A7E` `#50555A` `#E0473C` `#ECB93A` `#4CB070` | — |
| `BR_ASPHALT` | 深 | `#24282B` → `#08090A` | `#D8D4CC` | `#D8D4CC` `#8D9195` `#5B6064` `#B5B9BD` `#E0473C` `#ECB93A` `#4CB070` | — |
| `BR_POOL` | 亮 | `#F9FBFB` → `#DCE8E6` | `#1E4A4A` | `#1E4A4A` `#BFD0CD` `#8FD3CB` `#3FA9A0` `#1F7A78` `#0F4C4F` `#F2F6F5` | — |
| `BR_DEEP` | 深 | `#0F3A3C` → `#020B0C` | `#E6FAF7` | `#E6FAF7` `#9BE3DA` `#53BDB2` `#2A8C86` `#16595B` `#0A3537` `#F6E7A8` | — |
| `BR_GARAGE` | 深 | `#2E3236` → `#050607` | `#E8E6DF` | `#E8E6DF` `#9A9C9A` `#6B6E70` `#F2F5E8` `#5B8FB0` `#4FB070` `#E3C14B` | — |
| `BR_PIPE` | 深 | `#2A1C16` → `#0A0605` | `#F0E2D2` | `#F0E2D2` `#9C6B48` `#6FB7E8` `#E8553A` `#C98B5A` `#5A3A28` `#FFFFFF` | — |
| `BR_OFFICE` | 深 | `#3A4044` → `#16191B` | `#E4E8EA` | `#E4E8EA` `#9AA6AD` `#6F7C84` `#B9C7CF` `#4E5A61` `#D9CFA0` `#8FA9B8` | — |
| `BR_DARK` | 深 | `#0B0B0C` → `#000000` | `#8A8A8A` | `#8A8A8A` `#2A2A2A` `#1C1C1C` `#3A3A3A` `#4A453D` `#202421` `#4A4A55` | — |
| `BR_ABYSS` | 深 | `#66747A` → `#2A3236` | `#F0F4F4` | `#F0F4F4` `#A7B8BC` `#7D9095` `#4E6066` `#C9D3D4` `#30413F` `#C9935A` | — |
| `BR_WHEAT` | 深 | `#8E9192` → `#55595B` | `#F6F3E8` | `#F6F3E8` `#E0C068` `#B8973F` `#3E5A36` `#6B4E33` `#D08A96` `#B4B8BA` | — |
| `BR_ELECTRIC` | 深 | `#2B2A22` → `#0A0A07` | `#EDE6CF` | `#EDE6CF` `#8E8A70` `#5E5C48` `#F2B53A` `#6FD3E0` `#C0563A` `#E8F0C8` | — |
| `BR_HOTEL` | 深 | `#3A1418` → `#0E0405` | `#F3E2C0` | `#F3E2C0` `#C9A24A` `#8A2F35` `#5E7F6E` `#E8C77A` `#2E1A12` `#B8B0A0` | — |
| `BR_CAVE` | 深 | `#1A2229` → `#040608` | `#DCE6EC` | `#DCE6EC` `#56636C` `#3A444B` `#9FB4C0` `#1E5A5E` `#C9B48A` `#F6E7B0` | — |
| `BR_SUBURB` | 深 | `#121614` → `#020303` | `#D9DED8` | `#D9DED8` `#6C7A70` `#3C4640` `#F0A23C` `#9AA39C` `#2A3A30` `#E8E0B0` | — |
| `BR_FLESH` | 亮 | `#F2EFEA` → `#D8D2CA` | `#3A1C1C` | `#3A1C1C` `#C9C3BB` `#B23A48` `#7A1E2C` `#E7A0A0` `#4A4A50` `#8C8C90` | — |
| `BR_GREEN` | 亮 | `#DDE8DA` → `#A9BFA6` | `#1F3A26` | `#1F3A26` `#5E8A5A` `#2F6A3A` `#D86A8A` `#E8B04A` `#6F9AB8` `#7A5AA0` | — |
| `BR_HOSPITAL` | 深 | `#2E3530` → `#0B0D0C` | `#E4EBE4` | `#E4EBE4` `#9AA89E` `#66726A` `#7FE05A` `#A0563A` `#8E2A2A` `#D8E4D0` | — |
| `BR_FUTURE` | 亮 | `#F4F6F8` → `#D5DCE2` | `#1C2A36` | `#1C2A36` `#B8C2CC` `#8794A0` `#18A8C8` `#3A4A58` `#E05A3A` `#5A6470` | — |
| `BR_ASYLUM` | 亮 | `#E8EEF2` → `#B9C7D2` | `#14304A` | `#14304A` `#3F6E9A` `#9DB6CC` `#2E9A5A` `#7A6A50` `#C8D4DC` `#A03A3A` | — |
| `BR_SHIP` | 深 | `#1C2C3A` → `#060B10` | `#E8EEF2` | `#E8EEF2` `#3A6EA8` `#9AA8B4` `#F0E6C0` `#C86A3A` `#4E8A5A` `#3A6488` | — |
| `BR_MEMORY` | 深 | `#0C0B10` → `#000000` | `#E8E2F0` | `#E8E2F0` `#F2B8C6` `#A8D8E8` `#F6E08A` `#B8E0A8` `#6A5A8A` `#D8F0F0` | — |
| `BR_INN` | 深 | `#241A1E` → `#070506` | `#EAD8CC` | `#EAD8CC` `#7A3A4A` `#3A6A70` `#C8A050` `#5A4A6A` `#F0D8A0` `#4A3A30` | — |

### `bang_dream_pal`：BanG Dream!（MyGO!!!!!、Ave Mujica）10 位角色的便服與舞台服＋同樂團兩人混色，色碼取自使用者從官方立繪取的色（huma\off\立繪\palette）；要另外 import combkit.draw.bang_dream_pal

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `BD_SAKIKO_CASUAL` | 深 | `#121B21` → `#06090C` | `#C4D3DE` | `#C4D3DE` `#B3B1B6` `#868DBC` `#7E7C82` `#876A42` `#5F5E61` | — |
| `BD_SAKIKO_STAGE` | 深 | `#080808` → `#000000` | `#BBCBD6` | `#BBCBD6` `#7478AC` `#836C45` `#423F3B` | — |
| `BD_UIKA_CASUAL` | 深 | `#251F0E` → `#0D0B05` | `#FCF4DD` | `#FCF4DD` `#DDD6C9` `#B9AEAC` `#765796` | — |
| `BD_UIKA_STAGE` | 深 | `#0A0908` → `#000000` | `#FCF3DB` | `#FCF3DB` `#ACA097` `#81689F` `#424141` `#272727` | — |
| `BD_MUTSUMI_CASUAL` | 深 | `#1A2112` → `#090C06` | `#E8EEE1` | `#E8EEE1` `#C9CBBA` `#D7C5A3` `#807D86` `#52536E` `#3A3A59` | — |
| `BD_MUTSUMI_STAGE` | 深 | `#222221` → `#090909` | `#E5ECDD` | `#E5ECDD` `#78674E` `#5B5652` `#3D3B38` | — |
| `BD_UMIRI_CASUAL` | 深 | `#1A1919` → `#090909` | `#91B5B8` | `#686767` `#91B5B8` `#989798` `#8D0808` `#373737` | — |
| `BD_UMIRI_STAGE` | 深 | `#222222` → `#090909` | `#93B8BB` | `#93B8BB` `#A99988` `#676564` `#544640` | — |
| `BD_NYAMU_CASUAL` | 深 | `#19151E` → `#09070B` | `#AEA0BE` | `#AEA0BE` `#949393` `#757378` `#9F5C70` `#3F3F40` | — |
| `BD_NYAMU_STAGE` | 深 | `#222222` → `#090909` | `#C8B4D2` | `#C8B4D2` `#B7908D` `#856E6C` `#925179` `#584D4B` | — |
| `BD_TOMORI_CASUAL` | 深 | `#1A171C` → `#09080A` | `#FBF9FA` | `#A194A8` `#FBF9FA` `#C8BDCA` `#546B4C` `#7D4B51` `#323E32` | — |
| `BD_TOMORI_STAGE` | 深 | `#171616` → `#090909` | `#F2F1F0` | `#9F9698` `#F2F1F0` `#C7C6C5` `#64383D` `#313131` | — |
| `BD_ANON_CASUAL` | 深 | `#250E19` → `#0D0509` | `#CEC3CE` | `#DE9DBC` `#CEC3CE` `#B8BCC4` `#8F799E` `#51644E` `#2C372D` | — |
| `BD_ANON_STAGE` | 深 | `#2C2B2B` → `#090909` | `#ECECD9` | `#BF9294` `#ECECD9` `#90CFC1` `#B3AFB1` `#4C4B49` | — |
| `BD_RANA_CASUAL` | 深 | `#1A1A1A` → `#090909` | `#EAEAEA` | `#EAEAEA` `#A9AAC0` `#B8A27C` `#434344` | — |
| `BD_RANA_STAGE` | 深 | `#1E0F0F` → `#0C0606` | `#F0EFEE` | `#F0EFEE` `#C7C5C3` `#8A999D` `#8D714D` `#3D3D3D` | — |
| `BD_SOYO_CASUAL` | 深 | `#1F1414` → `#0B0707` | `#F8F8F9` | `#AD7D7D` `#F8F8F9` `#98ACD0` `#AAA9B3` `#3A5266` `#33333F` | — |
| `BD_SOYO_STAGE` | 深 | `#252424` → `#090909` | `#F2F1E7` | `#A47D6A` `#F2F1E7` `#9FAEC6` `#5F7B7F` `#405D64` | — |
| `BD_TAKI_CASUAL` | 深 | `#1C1719` → `#0A0809` | `#F7F8FA` | `#F7F8FA` `#D199C6` `#C4A197` `#9F788B` `#705E64` `#2D2F44` | — |
| `BD_TAKI_STAGE` | 深 | `#201F1F` → `#090909` | `#F2F1F0` | `#F2F1F0` `#C3C1BF` `#CE9CC4` `#655158` `#3D3C3C` | — |
| `BD_MIX_SAKIKO_UIKA` | 深 | `#121B21` → `#06090C` | `#FCF4DD` | `#C4D3DE` `#FCF4DD` `#765796` `#876A42` `#7E7C82` | — |
| `BD_MIX_SAKIKO_MUTSUMI` | 深 | `#121B21` → `#06090C` | `#E8EEE1` | `#C4D3DE` `#E8EEE1` `#3A3A59` `#876A42` `#868DBC` | — |
| `BD_MIX_SAKIKO_UMIRI` | 深 | `#121B21` → `#06090C` | `#C4D3DE` | `#C4D3DE` `#686767` `#8D0808` `#868DBC` `#876A42` | — |
| `BD_MIX_SAKIKO_NYAMU` | 深 | `#121B21` → `#06090C` | `#C4D3DE` | `#C4D3DE` `#AEA0BE` `#876A42` `#3F3F40` `#9F5C70` | — |
| `BD_MIX_UIKA_MUTSUMI` | 深 | `#251F0E` → `#0D0B05` | `#FCF4DD` | `#FCF4DD` `#E8EEE1` `#3A3A59` `#807D86` `#765796` | — |
| `BD_MIX_UIKA_UMIRI` | 深 | `#251F0E` → `#0D0B05` | `#FCF4DD` | `#FCF4DD` `#686767` `#8D0808` `#765796` `#91B5B8` | — |
| `BD_MIX_UIKA_NYAMU` | 深 | `#251F0E` → `#0D0B05` | `#FCF4DD` | `#FCF4DD` `#AEA0BE` `#3F3F40` `#765796` `#9F5C70` | — |
| `BD_MIX_MUTSUMI_UMIRI` | 深 | `#1A2112` → `#090C06` | `#E8EEE1` | `#E8EEE1` `#686767` `#8D0808` `#3A3A59` `#91B5B8` | — |
| `BD_MIX_MUTSUMI_NYAMU` | 深 | `#1A2112` → `#090C06` | `#E8EEE1` | `#E8EEE1` `#AEA0BE` `#3F3F40` `#9F5C70` `#757378` | — |
| `BD_MIX_UMIRI_NYAMU` | 深 | `#1A1919` → `#090909` | `#91B5B8` | `#686767` `#AEA0BE` `#8D0808` `#9F5C70` `#91B5B8` | — |
| `BD_MIX_TOMORI_ANON` | 深 | `#1A171C` → `#09080A` | `#FBF9FA` | `#A194A8` `#DE9DBC` `#2C372D` `#FBF9FA` `#7D4B51` | — |
| `BD_MIX_TOMORI_RANA` | 深 | `#1A171C` → `#09080A` | `#EAEAEA` | `#A194A8` `#EAEAEA` `#323E32` `#B8A27C` `#7D4B51` | — |
| `BD_MIX_TOMORI_SOYO` | 深 | `#1A171C` → `#09080A` | `#FBF9FA` | `#A194A8` `#AD7D7D` `#323E32` `#FBF9FA` `#3A5266` | — |
| `BD_MIX_TOMORI_TAKI` | 深 | `#1A171C` → `#09080A` | `#FBF9FA` | `#A194A8` `#705E64` `#FBF9FA` `#546B4C` `#2D2F44` | — |
| `BD_MIX_ANON_RANA` | 深 | `#250E19` → `#0D0509` | `#EAEAEA` | `#DE9DBC` `#EAEAEA` `#2C372D` `#B8A27C` `#A9AAC0` | — |
| `BD_MIX_ANON_SOYO` | 深 | `#250E19` → `#0D0509` | `#F8F8F9` | `#DE9DBC` `#AD7D7D` `#2C372D` `#F8F8F9` `#98ACD0` | — |
| `BD_MIX_ANON_TAKI` | 深 | `#250E19` → `#0D0509` | `#F7F8FA` | `#DE9DBC` `#705E64` `#F7F8FA` `#2C372D` `#C4A197` | — |
| `BD_MIX_RANA_SOYO` | 深 | `#1A1A1A` → `#090909` | `#EAEAEA` | `#EAEAEA` `#AD7D7D` `#33333F` `#98ACD0` `#B8A27C` | — |
| `BD_MIX_RANA_TAKI` | 深 | `#1A1A1A` → `#090909` | `#EAEAEA` | `#EAEAEA` `#705E64` `#D199C6` `#B8A27C` `#2D2F44` | — |
| `BD_MIX_SOYO_TAKI` | 深 | `#1F1414` → `#0B0707` | `#F7F8FA` | `#AD7D7D` `#705E64` `#F7F8FA` `#98ACD0` `#D199C6` | — |

### `delay_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `DLY_SLATE` | 深 | `#17191E` | `#ECE8DF` | `#ECE8DF` `#58C4DD` `#FC6255` `#FFD166` `#83C167` `#B48EDB` `#5B6B7A` | delayart |
| `DLY_INDIGO` | 深 | `#121933` | `#EEF0FA` | `#EEF0FA` `#F2B880` `#7FA7D6` `#E8505B` `#9FD9B4` `#F7E07E` `#C59BE8` | delayart |
| `DLY_PAPER` | 亮 | `#F2ECDF` | `#2A2622` | `#2A2622` `#C2452D` `#2F6F8F` `#D89B2B` `#3E7D5A` `#7C4F8F` `#8A939E` | delayart |
| `DLY_FROST` | 亮 | `#E8EEF0` | `#1B2A3A` | `#1B2A3A` `#2F9E6B` `#E8505B` `#3B6FB6` `#E0A030` `#8E5BB5` `#5B6B7A` | delayart |

### `hatcher_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `HAT_SLATE` | 深 | `#12201B` | `#EEEBDD` | `#EEEBDD` `#F2665C` `#59A5D8` `#F4C152` `#A393EB` `#7DD181` `#E5739D` | hatcherart |
| `HAT_INDIGO` | 深 | `#151733` | `#ECE8F5` | `#ECE8F5` `#FFB04F` `#5FD3C6` `#FF6F8E` `#B9E36D` `#9EA8FF` `#F6DA72` | hatcherart |
| `HAT_VELLUM` | 亮 | `#F3EEE2` | `#24201B` | `#24201B` `#C0462F` `#2C6B91` `#D29A2B` `#4C7D46` `#7B4E8F` `#5F7E87` | hatcherart |
| `HAT_FROST` | 亮 | `#E8EEF1` | `#1A2733` | `#1A2733` `#CF563F` `#287F79` `#DFA035` `#3A63A6` `#8A5AA6` `#5E8A4F` | hatcherart |

### `kac_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `KAC_BRASS` | 深 | `#14181F` | `#EDE6D6` | `#EDE6D6` `#F2A541` `#3FB8AF` `#E4572E` `#B39DDB` `#8FB8DE` `#A7C957` | kacart |
| `KAC_CABLE` | 深 | `#1B1426` | `#F3EADF` | `#F3EADF` `#FFB454` `#5ED1C4` `#FF6B5E` `#C7A8FF` `#8EC5FC` `#B5E48C` | kacart |
| `KAC_TAPE` | 亮 | `#F3ECDC` | `#26211B` | `#26211B` `#C46A12` `#167A73` `#C2372B` `#6E54A3` `#2F6496` `#55833A` | kacart |
| `KAC_FOG` | 亮 | `#E5EBEE` | `#1B2531` | `#1B2531` `#C2700F` `#1C7F78` `#CC3B2E` `#7454A8` `#2E62A0` `#4F8540` | kacart |

### `landau_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `LAN_AURORA` | 深 | `#0B1220` | `#E9EEF6` | `#E9EEF6` `#F4C95D` `#5CE1C6` `#B99AF5` `#6CB8F6` `#FF5D8F` `#FF8A3D` | landauart |
| `LAN_FLUX` | 深 | `#1A0F1F` | `#F5EBF0` | `#F5EBF0` `#FF8A5B` `#FFD36E` `#56D6C9` `#9C8CFF` `#FF5D8F` `#B5E16B` | landauart |
| `LAN_VELLUM` | 亮 | `#F4EEE1` | `#221E19` | `#221E19` `#B6402E` `#2A6F92` `#C68F22` `#4F7F45` `#7A4C93` `#D06A3A` | landauart |
| `LAN_FROST` | 亮 | `#E7EEF1` | `#152430` | `#152430` `#C43D52` `#1E7F86` `#E39B2E` `#4A5FB4` `#7D4E9E` `#3F8F5A` | landauart |

### `rps_art`

| 名稱 | 底 | 底色（中心 → 邊緣） | 字色 ink | 主色 c[0] … | 用在 |
|---|---|---|---|---|---|
| `RPS_TERRA` | 深 | `#1B1A17` | `#F4F1DE` | `#F4F1DE` `#E07A5F` `#F2CC8F` `#81B29A` `#A48BE0` `#4EA8DE` `#F25F8B` `#B5E48C` | rpsart |
| `RPS_DUSK` | 深 | `#151A2D` | `#ECE9F6` | `#ECE9F6` `#FF8A65` `#FFD166` `#6FD6B8` `#B49CFF` `#62B6F0` `#FF6B9A` `#C5EE8A` | rpsart |
| `RPS_PAPER` | 亮 | `#F3ECDF` | `#2A2420` | `#2A2420` `#B4472F` `#B8861C` `#3F7F5E` `#6B52B5` `#2B6EA3` `#BE3B66` `#5F8A2A` | rpsart |
| `RPS_LINEN` | 亮 | `#E3E9E5` | `#1D2A2E` | `#1D2A2E` `#C0533A` `#B9861E` `#2F7A6A` `#5A4BA6` `#2A6A97` `#AE3762` `#55823A` | rpsart |
