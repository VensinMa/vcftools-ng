#!/usr/bin/env python3
"""Build a standalone Chinese report from paired/raw.tsv and concurrent/raw.tsv."""
import argparse
import csv
import json
import math
from pathlib import Path

TITLES = {
    "chrom": "按染色体筛选",
    "mid": "保留样本比例",
    "concurrent": "并发任务与 CPU 分配",
    "edge": "样本列位置",
    "full": "全文件筛选",
    "counts": "全文件计数",
}
LABELS = {("control", "shared"): "对照共享", ("candidate", "shared"): "候选共享",
          ("candidate", "local"): "候选本地", ("candidate", "spread"): "候选分散"}
VERSIONS = {"control": "对照版", "candidate": "候选版"}
EDGE = {"early": "开头连续", "late": "末尾连续"}


def read_archive(folder):
    # Do not expose original command lines, paths, identifiers or extra log fields.
    views = {case: dict(case=case, title=title, points=[],
                       legend=list((LABELS if case == "concurrent" else VERSIONS).values()))
             for case, title in TITLES.items()}
    for source in ("paired", "concurrent"):
        batch = source == "concurrent"
        with (folder / source / "raw.tsv").open(encoding="utf-8", newline="") as f:
            for i, row in enumerate(csv.DictReader(f, delimiter="\t"), 1):
                case = "concurrent" if batch else row["case"]
                view = views[case]
                total, kept, n, r = (int(row[k]) for k in ("total", "kept", "threads", "round"))
                wall = float(row["wall_s"])
                variant = row["variant"]
                ref = row["cmp"] == "REFERENCE"
                if batch:
                    series = LABELS[variant, row["policy"]]
                    jobs = int(row["jobs"])
                    samples = 247
                    group = f"{jobs} 个任务"
                    checks = int(row["comparisons"])
                    if ref or checks <= 0 or n * jobs != int(row["budget"]):
                        raise ValueError("Inconsistent concurrent batch")
                else:
                    jobs = 1
                    samples = int(row["samples"])
                    series = VERSIONS[variant]
                    if case == "chrom":
                        if row["chrom"] not in ("chr1", "chr3", "chr7", "chr23"):
                            raise ValueError("Unexpected chromosome")
                        group = f"{row['chrom']} · {n} 线程"
                    elif case == "edge":
                        group = EDGE[row["dist"]]
                    else:
                        group = f"{samples} 个样本"
                    checks = 0 if ref else int(row["files"])
                    if (ref and variant != "control") or (not ref and checks < 1):
                        raise ValueError("Invalid paired reference or file count")
                if (row["cmp"] not in ("REFERENCE", "PASS") or not math.isfinite(wall)
                        or wall <= 0 or samples > 412 or min(jobs, samples, total, n, r) < 1
                        or not 0 <= kept <= total):
                    raise ValueError(f"Unverified row {i} in {source}")
                view["points"].append(dict(group=group, order=i, r=r, n=n, k=samples, jobs=jobs,
                    j=view["legend"].index(series), wall=wall, total=total, kept=kept, checks=checks))

    for view in views.values():
        if not view["points"]:
            raise ValueError(f"No records for {view['case']}")
        groups = {}
        if view["case"] == "concurrent":
            budgets = {p["jobs"] * p["n"] for p in view["points"]}
            if len(budgets) != 1:
                raise ValueError("Mixed concurrency budgets")
        for p in view["points"]:
            seen = groups.setdefault(p["group"], {})
            key = p["r"], p["j"]
            if key in seen:
                raise ValueError(f"Duplicate row for {p['group']}")
            seen[key] = p
        for group, seen in groups.items():
            counters = {(p["total"], p["kept"], p["n"], p["k"]) for p in seen.values()}
            if len(counters) != 1 or len(seen) != max(r for r, _ in seen) * len(view["legend"]):
                raise ValueError(f"Inconsistent comparison for {group}")
    return list(views.values())


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>VCFtools-ng · 染色体筛选与并发性能</title>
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
.s0{--fill:var(--a)}.s1{--fill:var(--b)}.s2{--fill:var(--c)}.s3{--fill:#8764c2}
figure{--first:118px;--rest:76px minmax(0,1fr) 92px 174px;--gap:10px}
.row,.group{display:grid;align-items:center;column-gap:var(--gap)}
.row{grid-template-columns:var(--rest)}
.axis{grid-template-columns:var(--first) var(--rest)}
.group{border-bottom:1px solid var(--line);padding:11px 0;grid-template-columns:var(--first) minmax(0,1fr)}
.group h3 small{display:block}
.series{display:grid;gap:5px}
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
 .heading{gap:4px}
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
<h1>染色体筛选与并发性能</h1>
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
<figcaption>横条表示中位数，短线标出各轮的最小值和最大值。</figcaption>
<div id="chart"></div>
<figcaption id="verification"></figcaption>
</figure>
<details><summary>查看逐次测量与运行顺序</summary>
<p class="caption">序号保持各原始表中的运行顺序。切换任务后，序号可能不连续。并发任务按整批统计位点和耗时，线程数为单个进程的预算。</p>
<div class="table"><table><thead id="cols"></thead><tbody id="rows"></tbody></table></div></details>
</article>
<footer>单次耗时包含写入输出。并发耗时从同批进程开始运行到最后一个进程退出。吞吐量按每轮输入位点数除以耗时计算，再对各轮取中位数。
加速比为对照版耗时中位数除以候选版耗时中位数，大于 1 表示候选版更快。文件比对在计时结束后执行。</footer>
<noscript>请启用浏览器的 JavaScript 功能以查看报告。</noscript>
</main>
<script>
const views=@@DATA@@;
const get=id=>document.getElementById(id);
const descriptions={
 chrom:"同一染色体分别使用 48 和 96 线程，比较两个版本的筛选性能。",
 mid:"在输入表头中均匀选取不同数量的样本。百分比为保留样本占全部 412 个样本的比例。",
 edge:"保留相同数量的样本，分别选择表头开头和末尾的连续样本列。",
 full:"对完整输入执行筛选。逐次表列出各轮的输入和保留位点数。",
 counts:"对完整输入执行等位基因计数。",
 concurrent:"共享模式下，各进程继承全部可用 CPU。本地与分散模式为每个进程划分独立 CPU，分别优先在同一 NUMA 节点内分配或跨节点分配。"
};
const fmt=n=>n.toLocaleString("zh-CN");
const sum=(arr,fn)=>arr.reduce((s,p)=>s+fn(p),0);
const all=views.flatMap(v=>v.points);
const waves=views.find(v=>v.case==="concurrent").points;
get("count").textContent=fmt(all.length-waves.length)+" 次单独运行 · "+waves.length+" 批并发任务 · "+
 fmt(sum(all,p=>p.checks))+" 次文件逐字节比对通过";
views.forEach(v=>get("task").add(new Option(v.title)));
const median=xs=>(xs[Math.floor((xs.length-1)/2)]+xs[Math.floor(xs.length/2)])/2;
function render(){
 const v=views[get("task").selectedIndex], ps=v.points, batch=v.case==="concurrent";
 const rate=document.querySelector('input[name="metric"]:checked').value==="rate";
 const value=p=>rate?p.total/p.wall:p.wall;
 const num=x=>rate?fmt(Math.round(x)):x.toFixed(4);
 const unit=rate?"吞吐量（位点/秒）":"耗时（秒）";
 const stats=[ps.length+(batch?" 批":" 次运行")];
 if(batch)stats.push("总预算 "+ps[0].n*ps[0].jobs+" 线程",sum(ps,p=>p.jobs)+" 个进程");
 else if(ps.every(p=>p.n===ps[0].n))stats.push(ps[0].n+" 线程");
 if(ps.every(p=>p.k===ps[0].k))stats.push(ps[0].k+" 个样本");
 if(ps.every(p=>p.total/p.jobs===ps[0].total/ps[0].jobs))
   stats.push("每个进程读取 "+fmt(ps[0].total/ps[0].jobs)+" 个位点");
 get("title").textContent=v.title;
 get("scope").innerHTML=stats.map(text=>"<span>"+text+"</span>").join(" · ");
 get("intro").textContent=descriptions[v.case];
 get("metric").textContent=unit+(rate?" · 越高越好":" · 越低越好");
 get("legend").innerHTML=v.legend.map((label,j)=>'<span class="legend-item s'+j+'">'+label+'</span>').join("");
 const groups=[...new Set(ps.map(p=>p.group))];
 if(v.case!=="edge")groups.sort((a,b)=>a.localeCompare(b,"zh-CN",{numeric:true}));
 const peak=Math.max(...ps.map(value));
 const u=10**Math.floor(Math.log10(peak/4)),step=Math.ceil(peak/4/u)*u;
 const pos=x=>100*x/(4*step)+"%";
 const tick=x=>x>=10000?Number((x/10000).toPrecision(4))+"万":Number(x.toPrecision(5));
 const ticks=[0,1,2,3,4].map(i=>"<span>"+tick(i*step)+"</span>").join("");
 let chart='<div class="axis row" aria-hidden="true"><span>配置</span><span>系列</span><div class="scale">'+ticks+'</div><span class="num">中位数</span><span class="extent">最小值 – 最大值</span></div>';
 for(const group of groups){
   const points=ps.filter(p=>p.group===group);
   const repeat=points.length/v.legend.length;
   const sub=batch?points[0].n+" 线程/任务 · ":v.case==="mid"?(100*points[0].k/412).toFixed(1)+"% · ":"";
   const wall=j=>median(points.filter(p=>p.j===j).map(p=>p.wall).sort((a,b)=>a-b));
   const ratio=batch?"":'<small>加速比 '+(wall(0)/wall(1)).toFixed(3)+'×</small>';
   chart+='<section class="group"><h3>'+group+' <small>'+sub+repeat+' 轮</small>'+ratio+'</h3><div class="series">';
   v.legend.forEach((label,j)=>{
     const xs=points.filter(p=>p.j===j).map(value).sort((a,b)=>a-b);
     const low=xs[0], high=xs[xs.length-1], mid=median(xs);
     chart+='<div class="row s'+j+'"><span>'+label+'</span>'+
       '<div class="track" aria-hidden="true"><div class="bar" style="width:'+pos(mid)+'"></div>'+
       '<div class="span" style="left:'+pos(low)+';width:'+pos(high-low)+'"></div></div>'+
       '<span class="num">'+num(mid)+'</span><span class="extent">'+num(low)+' – '+num(high)+'</span></div>';
   });
   chart+='</div></section>';
 }
 get("chart").innerHTML=chart;
 const refs=ps.filter(p=>!p.checks).length;
 get("verification").textContent=fmt(sum(ps,p=>p.checks))+" 次文件比对通过。"+
   (batch?"各进程均与同一份未计时的对照版结果比对。":refs+" 次对照版运行用于生成参考文件。");
 const cols=["序号","轮次","配置","系列","线程","样本","耗时（秒）","位点/秒","输入位点","保留位点","比对文件"];
 get("cols").innerHTML="<tr>"+cols.map(c=>'<th scope="col">'+c+"</th>").join("")+"</tr>";
 get("rows").innerHTML=ps.map(p=>"<tr>"+[p.order,p.r,p.group,v.legend[p.j],p.n,p.k,
   p.wall.toFixed(6),fmt(Math.round(p.total/p.wall)),fmt(p.total),fmt(p.kept),p.checks||"参考"]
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
