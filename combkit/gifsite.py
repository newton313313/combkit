"""
combkit.gifsite —— 短片 → GIF → 離線網頁（純 Python＋ffmpeg，不需要 manim；場景的寫法見 combkit.draw.gif_base）。

    make_gif(mp4, gif, width=640, fps=15)     調色盤兩階段轉檔，無限循環
    contact_sheet(mp4s, png, tile="6x7")      每段取中間一格拼成總覽，檢查用
    page(title, intro, sections, out, ...)    依目錄資料產生單一 index.html（CSS／JS 內嵌，不連外，雙擊就能開）
    home(title, intro, chapters, out)         多章的總目錄
    lang="zh" | "en"                          介面文字（先想／Think first…）與字型；英文版可用 gif_dir 指回中文版的 gifs 資料夾，不必重轉

sections = [dict(id, nav, title, lead, items=[dict(gif, title, ask, look, aha, why, src), ...]), ...]
    ask：先想想的問題、look：看哪裡、aha：一句話的領悟、why：點開才看到的說明、src：書上的出處。
    derive（可省）：推導步驟的字串串列，放在 why 後面、編號列出。
文字直接嵌進 HTML；數學用 Unicode（ℝPⁿ、Sⁿ、≃、∨），不靠 CDN，斷網也能看。
"""
import html
import subprocess
from pathlib import Path

CSS = """
:root{--bg:#141417;--panel:#1E1E23;--line:#34343C;--ink:#ECECF1;--dim:#A4A4B2;--a1:#7DD3FC;--a2:#FBBF24;--a3:#F9A8D4}
:root[data-theme="light"]{--bg:#F6F5F1;--panel:#FFFFFF;--line:#DEDBD2;--ink:#1F1F24;--dim:#5F5F6B;--a1:#0369A1;--a2:#B45309;--a3:#BE185D}
*{box-sizing:border-box}html{scroll-behavior:smooth}
body{margin:0;background:var(--bg);color:var(--ink);font:17px/1.75 "Microsoft JhengHei","Noto Sans TC",sans-serif}
header{max-width:1120px;margin:0 auto;padding:56px 24px 12px}
h1{font-size:38px;line-height:1.25;margin:0 0 12px}header p{color:var(--dim);margin:6px 0;max-width:46em}
nav{position:sticky;top:0;z-index:5;background:var(--bg);border-bottom:1px solid var(--line)}
nav div{max-width:1120px;margin:0 auto;padding:10px 24px;display:flex;gap:8px;flex-wrap:wrap;align-items:center}
nav a,nav button{font:inherit;font-size:15px;color:var(--ink);background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:3px 12px;text-decoration:none;cursor:pointer}
nav a:hover,nav button:hover{border-color:var(--a1)}nav .sp{flex:1}nav .count{color:var(--dim);font-size:14px}
section{max-width:1120px;margin:0 auto;padding:36px 24px 8px;scroll-margin-top:56px}
h2{font-size:28px;margin:0 0 6px;color:var(--a1)}section>p{color:var(--dim);margin:0 0 22px;max-width:46em}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,500px),1fr));gap:22px}
article{background:var(--panel);border:1px solid var(--line);border-radius:12px;overflow:hidden;display:flex;flex-direction:column;scroll-margin-top:60px}
article.seen{border-color:var(--a1)}
.fig{background:#1C1C1E;cursor:zoom-in;display:block;width:100%;aspect-ratio:16/9;border:0;padding:0}
.fig img{width:100%;height:100%;display:block}
.body{padding:14px 18px 16px;display:flex;flex-direction:column;gap:7px;flex:1}
h3{margin:0;font-size:19px;line-height:1.4}.src{color:var(--dim);font-size:13px}
.ask{color:var(--a2)}.look{color:var(--ink)}.tag{font-size:13px;color:var(--dim);margin-right:6px}
details{margin-top:auto;border-top:1px dashed var(--line);padding-top:7px}summary{cursor:pointer;color:var(--a3)}
details .aha{font-weight:700;margin:8px 0 2px}details .why{color:var(--dim);margin:0}
details .dh{margin:10px 0 2px;font-size:14px;color:var(--a1)}details ol{margin:0;padding-left:1.4em;color:var(--ink)}details li{margin:3px 0}
:root[lang="en"] body{font-family:"Segoe UI","Helvetica Neue",Arial,"Microsoft JhengHei",sans-serif;line-height:1.65}
#box{position:fixed;inset:0;background:rgba(0,0,0,.9);display:none;align-items:center;justify-content:center;z-index:20;padding:16px;flex-direction:column;gap:10px}
#box.on{display:flex}#box img{max-width:100%;max-height:82vh}#box p{color:#ECECF1;margin:0;text-align:center}
footer{max-width:1120px;margin:36px auto 0;padding:18px 24px 48px;color:var(--dim);font-size:14px;border-top:1px solid var(--line)}
@media (max-width:640px){h1{font-size:30px}header{padding-top:32px}}
"""
JS = """
const K='gifsite-seen-'+document.title;let seen={};try{seen=JSON.parse(localStorage.getItem(K)||'{}')}catch(e){}
const all=[...document.querySelectorAll('article')],cnt=document.getElementById('count');
function paint(){all.forEach(a=>a.classList.toggle('seen',!!seen[a.id]));cnt.textContent=Object.keys(seen).length+' / '+all.length+' '+UI.read}
function save(){try{localStorage.setItem(K,JSON.stringify(seen))}catch(e){}paint()}
all.forEach(a=>{a.querySelector('details').addEventListener('toggle',e=>{if(e.target.open){seen[a.id]=1;save()}})});paint();
const box=document.getElementById('box'),bi=box.querySelector('img'),bp=box.querySelector('p');let cur=-1;
function open_(i){cur=(i+all.length)%all.length;const a=all[cur];bi.src=a.querySelector('img').src;bp.textContent=a.querySelector('h3').textContent;box.classList.add('on')}
all.forEach((a,i)=>a.querySelector('.fig').addEventListener('click',()=>open_(i)));
box.addEventListener('click',()=>box.classList.remove('on'));
document.addEventListener('keydown',e=>{if(!box.classList.contains('on'))return;if(e.key==='Escape')box.classList.remove('on');if(e.key==='ArrowRight')open_(cur+1);if(e.key==='ArrowLeft')open_(cur-1)});
document.getElementById('openall').addEventListener('click',e=>{const o=e.target.dataset.o!=='1';e.target.dataset.o=o?'1':'';e.target.textContent=o?UI.close:UI.open;document.querySelectorAll('details').forEach(d=>d.open=o)});
const th=document.getElementById('theme');th.addEventListener('click',()=>{const r=document.documentElement;const l=r.dataset.theme!=='light';r.dataset.theme=l?'light':'';try{localStorage.setItem('gifsite-theme',l?'light':'')}catch(e){}});
try{if(localStorage.getItem('gifsite-theme')==='light')document.documentElement.dataset.theme='light'}catch(e){}
"""
UI = {"zh": dict(html="zh-Hant", ask="先想", look="看哪裡", aha="領悟", derive="推導", zoom="放大：", read="已讀解說",
                 open="展開全部解說", close="收起全部解說", theme="明／暗"),
      "en": dict(html="en", ask="Think first", look="Watch", aha="Insight", derive="Derivation", zoom="Enlarge: ", read="explanations read",
                 open="Open all explanations", close="Close all explanations", theme="Light / dark")}


def _ui_js(u):
    import json
    return "const UI=" + json.dumps(dict(read=u["read"], open=u["open"], close=u["close"]), ensure_ascii=False) + ";"


def make_gif(mp4, gif, width=640, fps=15, colors=160):
    vf = (f"fps={fps},scale={width}:-2:flags=lanczos,split[a][b];[a]palettegen=max_colors={colors}:stats_mode=diff[p];"
          "[b][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle")
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", str(mp4), "-vf", vf, "-loop", "0", str(gif)], check=True)
    return Path(gif)


def contact_sheet(mp4s, png, frac=0.45, tile="6x7", cell=320):
    """每段短片取 frac 處的一格，拼成總覽圖。"""
    png = Path(png)
    tmp = png.parent / "_sheet"
    tmp.mkdir(parents=True, exist_ok=True)
    for f in tmp.glob("f*.png"):
        f.unlink()
    for i, m in enumerate(mp4s):
        d = float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(m)],
                                 capture_output=True, text=True).stdout)
        subprocess.run(["ffmpeg", "-y", "-v", "error", "-ss", str(d * frac), "-i", str(m), "-frames:v", "1", "-vf", f"scale={cell}:-2",
                        str(tmp / f"f{i:03d}.png")], check=True)
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-framerate", "1", "-i", str(tmp / "f%03d.png"), "-vf", f"tile={tile}:padding=4",
                    "-frames:v", "1", str(png)], check=True)
    return png


def page(title, intro, sections, out, foot="", gif_dir="gifs", links=(), lang="zh"):
    """links = [(文字, 網址), ...]：導覽列最前面的外部連結（例如其他章、另一種語言）。"""
    e = html.escape
    u = UI[lang]
    nav = "".join(f'<a href="{e(u)}">{e(t)}</a>' for t, u in links) + "".join(f'<a href="#{e(s["id"])}">{e(s["nav"])}</a>' for s in sections)
    body = []
    n = 0
    for s in sections:
        cards = []
        for it in s["items"]:
            n += 1
            der = ""
            if it.get("derive"):
                der = f'<p class="dh">{u["derive"]}</p><ol>' + "".join(f"<li>{e(d)}</li>" for d in it["derive"]) + "</ol>"
            cards.append(f"""<article id="{e(Path(it['gif']).stem)}">
<button class="fig" aria-label="{u['zoom']}{e(it['title'])}"><img src="{gif_dir}/{e(it['gif'])}" alt="{e(it['title'])}" loading="lazy"></button>
<div class="body"><h3>{n}. {e(it['title'])}</h3><div class="src">{e(it['src'])}</div>
<div class="ask"><span class="tag">{u['ask']}</span>{e(it['ask'])}</div>
<div class="look"><span class="tag">{u['look']}</span>{e(it['look'])}</div>
<details><summary>{u['aha']}</summary><p class="aha">{e(it['aha'])}</p><p class="why">{e(it['why'])}</p>{der}</details></div></article>""")
        body.append(f'<section id="{e(s["id"])}"><h2>{e(s["title"])}</h2><p>{e(s["lead"])}</p><div class="grid">{"".join(cards)}</div></section>')
    intro_html = "".join(f"<p>{e(p)}</p>" for p in intro)
    doc = f"""<!doctype html><html lang="{u['html']}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{e(title)}</title><style>{CSS}</style></head><body>
<header><h1>{e(title)}</h1>{intro_html}</header>
<nav><div>{nav}<span class="sp"></span><span class="count" id="count"></span><button id="openall">{u['open']}</button><button id="theme">{u['theme']}</button></div></nav>
<main>{"".join(body)}</main><footer>{e(foot)}</footer>
<div id="box"><img alt=""><p></p></div><script>{_ui_js(u)}{JS}</script></body></html>"""
    Path(out).write_text(doc, encoding="utf-8")
    return out


def home(title, intro, chapters, out, lang="zh"):
    """總目錄：chapters = [(標題, 相對網址, 一句話), ...]；intro 裡的字串可含 (文字, 網址) 變成連結。"""
    e = html.escape
    rows = "".join(f'<article><div class="body"><h3><a href="{e(u)}">{e(t)}</a></h3><p>{e(d)}</p></div></article>' for t, u, d in chapters)
    intro_html = "".join(f'<p><a href="{e(p[1])}">{e(p[0])}</a></p>' if isinstance(p, tuple) else f"<p>{e(p)}</p>" for p in intro)
    doc = f"""<!doctype html><html lang="{UI[lang]['html']}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{e(title)}</title><style>{CSS}h3 a{{color:var(--a1)}}</style></head><body><header><h1>{e(title)}</h1>{intro_html}</header>
<main><section><div class="grid">{rows}</div></section></main></body></html>"""
    Path(out).write_text(doc, encoding="utf-8")
    return out
