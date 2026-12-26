#!/usr/bin/env python3
"""Build an offline Chinese report from run-v1-matrix.py archives."""
import argparse
import csv
import json
import math
from pathlib import Path
import re

TITLES = {"counts": "23 万位点 · 计数", "stats": "23 万位点 · 五项统计",
          "whole": "11,230,392 位点 · 计数",
          "high-counts": "23 万位点 · 计数复测",
          "high-stats": "23 万位点 · 五项统计复测"}
VERSIONS = ("control", "candidate")


def read_archive(root):
    # Embed only measured values, thread counts and shortened binary hashes.
    views = []
    for key, title in TITLES.items():
        folder = root / key
        if key.startswith("high-") and not folder.exists():
            continue
        case = key.removeprefix("high-")
        meta = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        rounds = int(meta["rounds"])
        hashes = [meta["binaries"][v] for v in VERSIONS]
        groups = [str(n) for n in meta["threads"]]
        total = 11230392 if case == "whole" else 230000
        files = 5 if case == "stats" else 1
        if (meta["case"] != case or rounds < 1 or len(set(groups)) != len(groups)
                or "auto" not in groups or len(groups) < 2
                or any(not re.fullmatch(r"auto|[1-9]\d*", t) for t in groups)
                or any(not re.fullmatch(r"[a-f0-9]{64}", h) for h in hashes)):
            raise ValueError(f"Invalid {case} manifest")
        groups.sort(key=lambda g: 0 if g == "auto" else int(g))
        observations = {(n, j, r) for n in groups for j in (0, 1) for r in range(1, rounds + 1)}
        points = []
        with (folder / "raw.tsv").open(encoding="utf-8", newline="") as stream:
            for order, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
                n, j, r = row["threads"], VERSIONS.index(row["variant"]), int(row["round"])
                wall, eff = float(row["wall_s"]), int(row["effective"])
                ref, checks = order == 1, int(row["comparisons"])
                if (row["case"] != case or int(row["order"]) != order or (n, j, r) not in observations
                        or not math.isfinite(wall) or wall <= 0 or eff <= 0 or (n != "auto" and eff > int(n))
                        or int(row["samples"]) != 412 or int(row["total"]) != total or int(row["kept"]) != total
                        or int(row["files"]) != files or checks != (0 if ref else files) or (ref and j != 0)
                        or row["cmp"] != ("REFERENCE" if ref else "PASS")):
                    raise ValueError(f"Unexpected {case} measurement at row {order}")
                observations.remove((n, j, r))
                points.append(dict(n=n, j=j, r=r, wall=wall, eff=eff, checks=checks))
        if observations:
            raise ValueError(f"Incomplete {case} matrix")
        views.append(dict(case=case, title=title, groups=groups, total=total, rounds=rounds,
                          versions=[h[:8] for h in hashes], points=points))
    return views


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>VCFtools-ng · 默认与手动线程的性能对比</title>
<style>
:root{color-scheme:light dark;--paper:#fff;--bg:#f3f6fa;--ink:#182c41;--dim:#495f74;--line:#d9e2ea;
 --muted:#e9eff5;--a:#516da6;--b:#087c70;--c:#ab580a;--accent:#08695f}
@media(prefers-color-scheme:dark){:root{--paper:#182333;--bg:#101823;--ink:#f1f6fd;--dim:#b6c5d8;
 --line:#33485d;--muted:#293b4f;--a:#a4befa;--b:#59d8c8;--c:#ffb66d;--accent:#83e2d3}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,"Noto Sans CJK SC",sans-serif;
 font-variant-numeric:tabular-nums}
main{max-width:1100px;margin:auto;padding:clamp(18px,4vw,42px) clamp(10px,3vw,36px)}
h1,h2,h3,p,figure,fieldset{margin:0}
h1{font-size:clamp(23px,4vw,34px);margin:5px 0}
h2{font-size:clamp(18px,3vw,22px)}
h3{font-size:15px}
small,footer,.caption,#count,#scope,.intro,figcaption{font-size:13px;color:var(--dim);font-weight:400}
.brand{font-size:13px;letter-spacing:.07em;color:var(--accent);font-weight:700}
#count,.intro{font-size:14px}
#count{margin-top:6px}
code{font-size:.95em}

#legend code{font-size:13px}
.toolbar,fieldset,#legend,.heading,.choice{display:flex;flex-wrap:wrap;gap:12px;align-items:center}
.toolbar{justify-content:space-between;align-items:flex-end;margin:22px 0 16px}
select,.choice{background:var(--paper);border:1px solid var(--line);border-radius:8px;min-height:44px;
 color:var(--ink);padding:8px 12px;font-size:16px}
select{display:block;width:100%;min-width:0;margin-top:5px}
label{min-width:0}
fieldset{border:0;padding:0;gap:6px;min-width:0}
legend{padding:0 0 5px}
.choice{gap:6px;font-size:14px}
input{accent-color:var(--accent);margin:0;width:16px;height:16px}
.choice:has(:checked){border-color:var(--accent);color:var(--accent);font-weight:700}
article{padding:clamp(12px,3.3vw,32px);border-radius:14px;background:var(--paper);border:1px solid var(--line)}
#scope{margin:4px 0 10px}
#legend{font-size:14px;gap:16px}
.heading{justify-content:space-between;margin:18px 0 2px;border-top:1px solid var(--line);padding-top:14px}
.legend-item,#scope span{white-space:nowrap}
.legend-item::before{content:"";display:inline-block;width:11px;height:11px;background:var(--fill);
 margin-right:6px;border-radius:2px}
.s0{--fill:var(--a)}.s1{--fill:var(--b)}

#comparison{margin-top:14px}
#comparison>div{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin:5px 0}
.delta{padding:10px 14px;background:var(--bg);border-radius:9px;font-size:14px}
.delta strong{font-size:17px;display:inline-block;margin-left:8px}
.delta small{display:block;margin-top:3px}
#chart{margin-top:20px;display:grid;grid-template-columns:54px repeat(var(--count),minmax(0,1fr));
 position:relative;--height:225px}
.axis{position:relative;height:var(--height);font-size:12px;color:var(--dim)}
.tick{position:absolute;right:7px;transform:translateY(50%);white-space:nowrap}
.grid{position:absolute;left:54px;right:0;top:0;height:var(--height);pointer-events:none}
.grid i{position:absolute;width:100%;height:1px;background:var(--line)}
button{position:relative;font:inherit;font-size:13px;display:grid;grid-template-rows:var(--height) auto;
 border:0;background:transparent;color:inherit;padding:0;cursor:pointer}
button:first-of-type{border-right:1px dashed var(--dim);background:color-mix(in srgb,var(--muted) 48%,transparent)}
button:hover{background:color-mix(in srgb,var(--muted) 54%,transparent)}
button[aria-pressed=true] .label{background:var(--ink);color:var(--paper)}
.label{justify-self:center;border-radius:5px;min-width:38px;font-weight:bold;line-height:28px;margin-top:6px}
.bars{display:flex;gap:5%;justify-content:center}
.mark{position:relative;width:min(32%,33px)}
.bar{position:absolute;left:0;bottom:0;width:100%;height:var(--mid);background:var(--fill)}
.whisk{position:absolute;bottom:var(--low);height:var(--range);background:var(--ink);width:2px;left:calc(50% - 1px)}
.whisk::before,.whisk::after{position:absolute;content:"";width:10px;height:2px;left:-4px;background:inherit}
.whisk::before{top:-1px}.whisk::after{bottom:-1px}
#axisLabel{text-align:center;font-size:13px;margin:7px auto;color:var(--dim)}
#detail{border-block:1px solid var(--line);padding:10px 0;margin-top:12px}
#detail h3{margin-bottom:4px}
.reading{display:grid;grid-template-columns:60px 1fr 1.6fr 1.6fr;align-items:center;gap:4px 12px;font-size:14px}
.reading strong{text-align:right}
figcaption{margin-top:10px}
summary{padding:14px 0;min-height:44px;font-weight:600;cursor:pointer}
footer{margin-top:14px}
table{width:100%;border-collapse:collapse;font-size:13px;margin-top:10px}
td,th{padding:7px;text-align:right;border-bottom:1px solid var(--line);white-space:nowrap}
tr:hover{background:var(--muted)}
@media(max-width:760px){
 .toolbar>label,fieldset{width:100%}
 .choice{flex:1;justify-content:center}
 #comparison>div{grid-template-columns:1fr}
 .delta{padding:8px 10px}
 #legend{gap:5px 12px}
 .legend-item,#legend code{font-size:12px}
 #chart{display:block;padding-top:20px;margin-top:14px;--left:50px}
 .axis{position:absolute;top:0;left:var(--left);right:0;height:15px;font-size:11px}
 .tick{bottom:auto!important;left:var(--pos);right:auto;transform:translateX(-50%)}
 .tick:last-child{transform:translateX(-100%)}
 .grid{left:var(--left);top:20px;bottom:0;height:auto}
 .grid i{width:1px;height:100%;bottom:auto!important;left:var(--pos)}
 button{width:100%;grid-template-columns:var(--left) 1fr;grid-template-rows:44px}
 button:first-of-type{border:0;border-bottom:1px dashed var(--dim)}
 .label{grid-column:1;grid-row:1;justify-self:start;margin:0;align-self:center}
 .bars{grid-column:2;flex-direction:column;gap:4px}
 .mark{width:100%;height:12px}
 .bar{width:var(--mid);height:100%}
 .whisk{left:var(--low);width:var(--range);bottom:5px;height:2px}
 .whisk::before,.whisk::after{width:2px;height:8px;top:-3px;left:-1px}
 .whisk::after{right:-1px;left:auto}
 .reading{grid-template-columns:auto auto;gap:0 5px;padding-top:4px}
 .reading small:last-child{text-align:right}
 .reading small{font-size:12px}
 table,tbody{display:block}
 thead{display:none}
 tr{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));padding:7px 0;border-bottom:1px solid var(--line)}
 td{border:0;white-space:normal;padding:3px;text-align:left;overflow-wrap:anywhere}
 td::before{content:attr(data-label);display:block;color:var(--dim);font-size:12px}
}
@media(prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important;scroll-behavior:auto!important}}
</style>
</head>
<body>
<main>
<header>
<div class="brand">VCFtools-ng　/　性能基准</div>
<h1>默认与手动线程的性能对比</h1>
<p>默认档省略 <code>--threads</code>，手动档指定线程数。两版均继承进程环境与 CPU 亲和性。</p>
<p id="count"></p>
</header>
<div class="toolbar">
<label class="caption">测试任务<select id="task" aria-controls="result"></select></label>
<fieldset><legend class="caption">比较指标</legend>
<label class="choice"><input type="radio" name="metric" value="wall" checked>耗时</label>
<label class="choice"><input type="radio" name="metric" value="rate">吞吐量</label>
</fieldset></div>
<article id="result">
<div aria-live="polite"><h2 id="title"></h2><p id="scope"></p></div>
<p class="intro" id="intro"></p>
<div id="comparison" aria-live="polite"></div>
<figure>
<div class="heading"><strong id="metric" aria-live="polite"></strong><div id="legend"></div></div>
<figcaption>柱长表示中位数，短线标出各轮的最小值和最大值。选择任一档位查看数值与实际线程预算。</figcaption>
<div id="chart" role="group" aria-label="按线程档位比较两个版本"></div>
<p id="axisLabel">默认档单列，数字为手动指定的线程数，各档等距排列。</p>
<div id="detail" aria-live="polite"></div>
<figcaption id="verification"></figcaption>
</figure>
<details><summary>查看全部档位的中位数和波动</summary><table id="stats"></table></details>
<details><summary>查看逐次测量与运行顺序</summary>
<p class="caption">序号按本项测试的运行顺序排列。实际线程预算取自程序日志。</p>
<table id="runs"></table></details>
</article>
<footer>耗时从启动进程到进程退出，包含输出写入，文件比对另计。吞吐量按输入位点数除以单次耗时计算。加速比为上版耗时中位数除以新版耗时中位数，大于 1 表示新版更快。
默认耗时差以同一版本最快手动档的耗时中位数为分母。结果仅适用于本次实测的输入、机器和线程档位。</footer>
<noscript>请启用浏览器的 JavaScript 功能以查看报告。</noscript>
</main>
<script>
const views=@@DATA@@;
const get=id=>document.getElementById(id);
const labels=["上版","新版"], fmt=n=>n.toLocaleString("zh-CN");
const checks=ps=>ps.reduce((s,p)=>s+p.checks,0);
const nameOf=n=>n==="auto"?"默认":n+" 线程";
const median=xs=>(xs[Math.floor((xs.length-1)/2)]+xs[Math.floor(xs.length/2)])/2;
const text=x=>x.toFixed(4);
const badge=j=>'<span class="legend-item s'+j+'">'+labels[j]+'</span>';
function table(id,cols,rows){
 get(id).innerHTML="<thead><tr>"+cols.map(c=>'<th scope="col">'+c+"</th>").join("")+
   "</tr></thead><tbody>"+rows.map(row=>"<tr>"+row.map((cell,i)=>
   '<td data-label="'+cols[i]+'">'+cell+"</td>").join("")+"</tr>").join("")+"</tbody>";
}
const all=views.flatMap(v=>v.points);
get("count").textContent="412 个样本 · "+fmt(all.length)+" 次计时运行 · "+fmt(checks(all))+" 次文件逐字节比对通过";
views.forEach(v=>get("task").add(new Option(v.title)));
let picked="auto";
function render(){
 const v=views[get("task").selectedIndex], ps=v.points;
 const rate=document.querySelector('input[name="metric"]:checked').value==="rate";
 const value=p=>rate?v.total/p.wall:p.wall;
 const num=x=>rate?fmt(Math.round(x)):text(x);
 const unit=rate?"位点/秒":"秒";
 const groups=v.groups.map(n=>{
   const series=labels.map((_,j)=>{
     const rows=ps.filter(p=>p.n===n&&p.j===j);
     const sorted=fn=>rows.map(fn).sort((a,b)=>a-b);
     const xs=sorted(value), wall=median(sorted(p=>p.wall));
     const eff=Array.from(new Set(sorted(p=>p.eff))).join("、");
     return {mid:median(xs),low:xs[0],high:xs[xs.length-1],eff,wall};
   });
   return {n,series,ratio:(series[0].wall/series[1].wall).toFixed(3)+"×"};
 });
 get("title").textContent=v.title;
 get("scope").textContent=fmt(v.total)+" 个位点 · BGZF / TBI · 每档每版 "+v.rounds+" 轮 · "+ps.length+" 次运行";
 get("intro").textContent=v.case==="stats"?"同时计算等位基因频率和计数、位点总深度、平均深度及缺失率。":"执行 --counts，统计各位点的等位基因计数。";
 get("metric").textContent=rate?"吞吐量（位点/秒）· 越高越好":"耗时（秒）· 越低越好";
 get("legend").innerHTML=labels.map((_,j)=>'<span>'+badge(j)+' <code>'+v.versions[j]+'</code></span>').join("");
 get("comparison").innerHTML="<h3>默认耗时与本次实测最快手动档的差距</h3><div>"+labels.map((_,j)=>{
   const auto=groups[0].series[j].wall, manual=groups.slice(1);
   const best=Math.min(...manual.map(g=>g.series[j].wall));
   const winners=manual.filter(g=>g.series[j].wall===best).map(g=>g.n).join("、");
   const diff=(auto/best-1)*100;
   const gap=diff===0?"耗时相同":(diff>0?"多用时 ":"少用时 ")+(Math.abs(diff)<.05?"不足 0.05":Math.abs(diff).toFixed(1))+"%";
   return '<div class="delta">'+badge(j)+'<strong>'+gap+'</strong><small>默认 '+text(auto)+' 秒 · 手动 '+winners+' 线程 '+text(best)+' 秒</small></div>';
 }).join("")+"</div>";
 const peak=Math.max(...ps.map(value)),u=10**Math.floor(Math.log10(peak/4)),step=Math.ceil(peak/4/u)*u;
 const pos=x=>100*x/(4*step)+"%";
 const tick=x=>x>=10000?Number((x/10000).toPrecision(4))+"万":Number(x.toPrecision(5));
 const ticks=[0,1,2,3,4].map(i=>'style="--pos:'+i*25+'%;bottom:var(--pos)"');
 const chart=get("chart");
 chart.style.setProperty("--count",groups.length);
 chart.innerHTML='<div class="grid" aria-hidden="true">'+ticks.map(t=>'<i '+t+'></i>').join("")+
   '</div><div class="axis" aria-hidden="true">'+ticks.map((t,i)=>'<span class="tick" '+t+'>'+tick(i*step)+'</span>').join("")+
   '</div>'+groups.map(g=>'<button type="button" aria-label="'+nameOf(g.n)+'，上版 '+num(g.series[0].mid)+' '+unit+
   '，新版 '+num(g.series[1].mid)+' '+unit+'" aria-controls="detail"><span class="bars">'+
   g.series.map((s,j)=>'<span class="mark s'+j+'" style="--mid:'+pos(s.mid)+';--low:'+pos(s.low)+';--range:'+pos(s.high-s.low)+
   '"><span class="bar"></span><span class="whisk"></span></span>').join("")+
   '</span><span class="label">'+(g.n==="auto"?"默认":g.n)+'</span></button>').join("");
 const buttons=chart.querySelectorAll("button");
 function select(g){
   picked=g.n;
   buttons.forEach((b,i)=>b.setAttribute("aria-pressed",groups[i].n===picked));
   get("detail").innerHTML="<h3>"+nameOf(g.n)+" · 加速比 "+g.ratio+"</h3>"+
     g.series.map((s,j)=>'<div class="reading">'+badge(j)+'<strong>'+num(s.mid)+' '+unit+
     '</strong><small>范围 '+num(s.low)+' – '+num(s.high)+'</small><small>实际预算 '+s.eff+' 线程</small></div>').join("");
 }
 buttons.forEach((b,i)=>b.addEventListener("click",()=>select(groups[i])));
 select(groups.find(g=>g.n===picked)||groups[0]);
 get("verification").textContent="上版首个计时结果经 SHA-256 校验后作为参考，其余 "+(ps.length-1)+" 次运行共通过 "+
   fmt(checks(ps))+" 次文件逐字节比对。";
 table("stats",["档位","版本","实际预算","中位数（"+unit+"）","最小值","最大值","加速比"],
   groups.flatMap(g=>g.series.map((s,j)=>[nameOf(g.n),labels[j],s.eff,num(s.mid),num(s.low),num(s.high),j?g.ratio:"基准"])));
 table("runs",["序号","轮次","档位","版本","实际预算","耗时（秒）","位点/秒","比对文件"],
   ps.map((p,i)=>[i+1,p.r,nameOf(p.n),labels[p.j],p.eff,p.wall.toFixed(6),fmt(Math.round(v.total/p.wall)),p.checks||"参考"]));
}
get("task").addEventListener("change",()=>{picked="auto";render()});
document.querySelectorAll('input[name="metric"]').forEach(el=>el.addEventListener("change",render));
render();
</script></body></html>
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    root = parser.parse_args().directory
    data = json.dumps(read_archive(root), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    (root / "report.html").write_text(PAGE.replace("@@DATA@@", data.replace("<", r"\u003c")), encoding="utf-8")


if __name__ == "__main__":
    main()
