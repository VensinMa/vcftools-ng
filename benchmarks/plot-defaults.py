#!/usr/bin/env python3
"""Offline Chinese comparison of default CLI behavior on the locked 230k input."""
import argparse
import csv
import json
import math
import re
from pathlib import Path

TITLES = {"counts": "默认计数", "recode": "并发写出普通 VCF", "compressed": "默认压缩写出"}
VERSIONS = ("control", "candidate")


def versions(folder):
    manifest = folder / "manifest.json"
    if not manifest.is_file():
        return ["", ""]
    meta = json.loads(manifest.read_text(encoding="utf-8"))
    hashes = meta.get("binaries", meta.get("hashes", {}))
    return [h[:8] if isinstance(h, str) and re.fullmatch("[a-f0-9]{64}", h) else ""
            for h in (hashes.get(label, "") for label in VERSIONS)]


def read_archive(folder):
    # Numeric measurements and short build hashes suffice for the report.
    views = []
    for case, title in TITLES.items():
        compressed = case == "compressed"
        ps, seen, kept = [], set(), {}
        groups = (17, 206, 247, 309) if compressed else (1, 2, 4, 8)
        with (folder / case / "raw.tsv").open(encoding="utf-8", newline="") as stream:
            for order, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
                j, r = VERSIONS.index(row["variant"]), int(row["round"])
                wall = float(row["wall_s"])
                jobs = 1 if compressed else int(row["jobs"])
                group = int(row["samples"]) if compressed else jobs
                total, retained, checks = (int(row[k]) for k in ("total", "kept", "comparisons"))
                ref = compressed and j == 0 and r == 1
                gz = int(row["gz_same"]) if compressed else None
                low, high = ((int(row["threads"]),) * 2 if compressed else
                             (int(row["min_threads"]), int(row["max_threads"])))
                if (row.get("case", case) != case or not math.isfinite(wall) or wall <= 0
                        or not 0 < low <= high or total != jobs * 230000 or not 0 < retained <= total
                        or kept.setdefault(group, retained) != retained or gz not in (None, 0, 1)
                        or checks != (0 if ref else jobs * (1 if case == "counts" else 2))
                        or row["cmp"] != ("REFERENCE" if ref else "PASS")):
                    raise ValueError(f"Invalid {case} record at row {order}")
                key = group, j, r
                if key in seen:
                    raise ValueError(f"Duplicate {case} observation {key}")
                seen.add(key)
                ps.append(dict(group=group, order=order, r=r, j=j, jobs=jobs, wall=wall,
                               total=total, kept=retained, checks=checks, low=low, high=high, gz=gz))
        rounds = max((p["r"] for p in ps), default=0)
        expected = {(g, j, r) for g in groups for j in (0, 1) for r in range(1, rounds + 1)}
        if not rounds or seen != expected:
            raise ValueError(f"Incomplete {case} observations")
        views.append(dict(case=case, title=title, points=ps, groups=groups, rounds=rounds,
                          versions=versions(folder / case)))
    return views


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>VCFtools-ng · 默认线程下的性能对比</title>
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
.label small{display:block;font-size:12px}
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
figure{--first:118px;--rest:76px minmax(0,1fr) 92px 174px;--gap:10px}
.row,.group{display:grid;align-items:center;column-gap:var(--gap)}
.row{grid-template-columns:var(--rest)}
.axis{grid-template-columns:var(--first) var(--rest)}
.group{border-bottom:1px solid var(--line);padding:11px 0;grid-template-columns:var(--first) minmax(0,1fr)}
.group h3 small{display:block}
.series{display:grid;gap:9px}
.axis{color:var(--dim);font-size:12px;margin:15px 0 2px}
.scale{display:grid;grid-template-columns:repeat(4,1fr) 0}
.scale span{white-space:nowrap;justify-self:start;transform:translateX(-50%)}
.scale span:first-child{transform:none}
.scale span:last-child{transform:translateX(-100%)}
.num,.extent{text-align:right}
.num{font-weight:650}
.extent{font-size:13px;color:var(--dim)}
.track{position:relative;background:var(--muted);height:12px}
.bar{background:var(--fill);height:100%}
.span{position:absolute;top:5px;height:2px;background:var(--ink)}
.span::before,.span::after{position:absolute;content:"";width:2px;height:10px;top:-4px;background:inherit}
.span::after{right:0}
figcaption{margin-top:13px}
summary{padding:14px 0;min-height:44px;font-weight:600}
footer{margin-top:14px}
.table{overflow-x:auto}
table{width:100%;border-collapse:collapse;font-size:13px}
td,th{padding:7px;text-align:right;border-bottom:1px solid var(--line);white-space:nowrap}
tr:hover{background:var(--muted)}
@media(max-width:820px){
 figure{--first:112px;--rest:64px minmax(0,1fr) 74px 139px;--gap:7px}
 .row{font-size:14px}
 .axis,.extent{font-size:12px}}
@media(max-width:730px){
 .toolbar>label,fieldset{width:100%}
 .group{display:block}
 .group h3{margin-bottom:6px}
 .group h3 small{display:inline;margin-right:6px}
 #legend{display:grid;grid-template-columns:repeat(2,auto);gap:5px 16px}
 .row{grid-template-columns:1fr auto auto;gap:4px 6px}
 .axis{display:block}
 .axis>:not(.scale){display:none}
 .track{grid-column:1/-1;grid-row:2;height:12px;margin-bottom:5px}
 table,tbody{display:block}
 thead{display:none}
 tr{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));padding:7px 0;border-bottom:1px solid var(--line)}
 td{border:0;white-space:normal;padding:3px;text-align:left;overflow-wrap:anywhere}
 td::before{content:attr(data-label);display:block;color:var(--dim);font-size:12px}
 .extent{font-size:11px}
 .label small{font-size:11px}
 .heading{gap:4px}
 #legend{gap:5px 10px}
 .legend-item,#legend code{font-size:12px}
 .intro{font-size:13px}
 select{font-size:16px;padding:6px}
 .choice{flex:1;justify-content:center}}
@media(prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important;scroll-behavior:auto!important}}
</style>
</head>
<body>
<main>
<header>
<div class="brand">VCFtools-ng　/　性能基准</div>
<h1>默认线程下的性能对比</h1>
<p>两个版本都直接运行 <code>vcftools-ng</code>，省略 <code>--threads</code>，无需额外的 CPU 分配工具。</p>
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
<figure>
<div class="heading"><strong id="metric" aria-live="polite"></strong><div id="legend"></div></div>
<figcaption>横条表示中位数，短线标出各轮最小值和最大值。线程数为每个进程的预算。</figcaption>
<div id="chart"></div>
<figcaption id="verification"></figcaption>
</figure>
<details><summary>查看逐次测量与运行顺序</summary>
<p class="caption">序号按原始运行顺序排列。并发任务按整批统计耗时与位点数。</p>
<div class="table"><table><thead id="cols"></thead><tbody id="rows"></tbody></table></div></details>
</article>
<footer>单次耗时包含写入输出。并发耗时从同批进程开始运行到最后一个进程退出。吞吐量按每轮输入位点数除以耗时计算，再对各轮取中位数。
加速比为上版耗时中位数除以新版耗时中位数，大于 1 表示新版更快。文件比对和压缩结果解压均在计时结束后执行。</footer>
<noscript>请启用浏览器的 JavaScript 功能以查看报告。</noscript>
</main>
<script>
const views=@@DATA@@;
const get=id=>document.getElementById(id);
const descriptions={
 counts:"保留全部 412 个样本，仅执行 --counts。每批同时启动 1、2、4 或 8 个进程。",
 recode:"均匀选取 247 个样本，筛选位点和基因型，输出计数及保留 INFO 的普通 VCF（--recode-vcf）。",
 compressed:"单进程运行 --counts 和 --recode，按默认设置写出 BGZF 压缩 VCF。四组比例按保留样本数占 412 个样本的百分比计算。"
};
const fmt=n=>n.toLocaleString("zh-CN");
const sum=(arr,fn)=>arr.reduce((s,p)=>s+fn(p),0);
const all=views.flatMap(v=>v.points);
const labels=["上版","新版"];
get("count").textContent="每个进程读取 230,000 个位点 · "+fmt(sum(all,p=>p.jobs))+
 " 次计时运行 · "+fmt(sum(all,p=>p.checks))+" 次文件逐字节比对通过";
views.forEach(v=>get("task").add(new Option(v.title)));
const median=xs=>(xs[Math.floor((xs.length-1)/2)]+xs[Math.floor(xs.length/2)])/2;
const range=(a,b)=>a===b?String(a):a+"–"+b;
function render(){
 const v=views[get("task").selectedIndex], ps=v.points, compressed=v.case==="compressed";
 const rate=document.querySelector('input[name="metric"]:checked').value==="rate";
 const value=p=>rate?p.total/p.wall:p.wall;
 const num=x=>rate?fmt(Math.round(x)):x.toFixed(4);
 const unit=rate?"吞吐量（位点/秒）":compressed?"耗时（秒）":"整批耗时（秒）";
 get("title").textContent=v.title;
 get("scope").textContent="每组每版 "+v.rounds+" 轮 · "+(compressed?ps.length+" 次运行":
   ps.length+" 批 · "+sum(ps,p=>p.jobs)+" 个进程");
 get("intro").textContent=descriptions[v.case];
 get("metric").textContent=unit+(rate?" · 越高越好":" · 越低越好");
 get("legend").innerHTML=labels.map((label,j)=>'<span class="legend-item s'+j+'">'+label+' <code>'+v.versions[j]+'</code></span>').join("");
 const peak=Math.max(...ps.map(value));
 const u=10**Math.floor(Math.log10(peak/4)),step=Math.ceil(peak/4/u)*u;
 const pos=x=>100*x/(4*step)+"%";
 const tick=x=>x>=10000?Number((x/10000).toPrecision(4))+"万":Number(x.toPrecision(5));
 const ticks=[0,1,2,3,4].map(i=>"<span>"+tick(i*step)+"</span>").join("");
 let chart='<div class="axis row" aria-hidden="true"><span>配置</span><span>系列</span><div class="scale">'+ticks+'</div><span class="num">中位数</span><span class="extent">最小值 – 最大值</span></div>';
 for(const group of v.groups){
   const points=ps.filter(p=>p.group===group);
   const title=compressed?group+" 个样本":group+" 个进程";
   const sub=compressed?(100*group/412).toFixed(1)+"%":"";
   const wall=j=>median(points.filter(p=>p.j===j).map(p=>p.wall).sort((a,b)=>a-b));
   const ratio=(wall(0)/wall(1)).toFixed(3);
   chart+='<section class="group"><h3>'+title+' <small>'+sub+'</small><small>加速比 '+ratio+'×</small></h3><div class="series">';
   labels.forEach((label,j)=>{
     const rows=points.filter(p=>p.j===j);
     const threads=range(Math.min(...rows.map(p=>p.low)),Math.max(...rows.map(p=>p.high)));
     const xs=rows.map(value).sort((a,b)=>a-b);
     const low=xs[0], high=xs[xs.length-1], mid=median(xs);
     chart+='<div class="row s'+j+'"><span class="label">'+label+'<small>'+threads+' 线程</small></span>'+
       '<div class="track" aria-hidden="true"><div class="bar" style="width:'+pos(mid)+'"></div>'+
       '<div class="span" style="left:'+pos(low)+';width:'+pos(high-low)+'"></div></div>'+
       '<span class="num">'+num(mid)+'</span><span class="extent">'+num(low)+' – '+num(high)+'</span></div>';
   });
   chart+='</div></section>';
 }
 get("chart").innerHTML=chart;
 const compared=ps.filter(p=>p.checks);
 const note=compressed?"每组以上版首轮为参考，核对计数表和解压后的 VCF。另有 "+
   sum(compared,p=>p.gz)+" / "+compared.length+" 份压缩文件与参考文件的 SHA-256 一致。":
   "逐个进程与未计时的上版结果比对。";
 get("verification").textContent=fmt(sum(ps,p=>p.checks))+" 次文件比对通过。"+note;
 const cols=["序号","轮次",compressed?"样本数":"进程数","版本","线程/进程","耗时（秒）","位点/秒","保留位点","比对文件"];
 if(compressed)cols.push("压缩摘要");
 get("cols").innerHTML="<tr>"+cols.map(c=>'<th scope="col">'+c+"</th>").join("")+"</tr>";
 get("rows").innerHTML=ps.map(p=>"<tr>"+[p.order,p.r,p.group,labels[p.j],range(p.low,p.high),
   p.wall.toFixed(6),fmt(Math.round(p.total/p.wall)),fmt(p.kept),p.checks||"参考",
   ...(compressed?[p.checks?(p.gz?"一致":"不同"):"参考"]:[])]
   .map((x,i)=>'<td data-label="'+cols[i]+'">'+x+'</td>').join("")+"</tr>").join("");
}
get("task").addEventListener("change",render);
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
