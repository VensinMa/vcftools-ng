#!/usr/bin/env python3
"""Render the three archived scaling sweeps as an offline Chinese report."""
import argparse
import csv
import json
import math
from pathlib import Path

CASES = {
    "ratios": "保留样本比例 · 五项统计",
    "recode": "过滤、计数与 VCF 重写",
    "mask": "基因型过滤、计数与深度",
    "edge": "样本列位置与移除清单",
    "layouts": "CPU 布局",
    "large": "大文件 · 联合统计与重写",
}
DISTRIBUTIONS = {"early": "开头连续", "late": "末尾连续", "remove": "移除补集", "spread": "均匀分布"}
SERIES = {"control": "对照版", "candidate": "候选版",
          "auto": "自动", "compact": "紧凑", "balanced": "均衡"}


def read_archive(folder):
    # Only include known categories and numbers. Ignore extra columns such as paths.
    views = {}
    for source in ("ratios", "layouts", "large"):
        with (folder / source / "raw.tsv").open(encoding="utf-8", newline="") as stream:
            for order, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
                case = row["case"]
                if source == "large" and case == "samples" and row["format"] == "gzvcf":
                    case = "large"
                if case not in CASES or source != (case if case in ("large", "layouts") else "ratios"):
                    raise ValueError(f"Unexpected task at {source} row {order}")
                k, threads, r, total, kept, files = (int(row[name]) for name in
                    ("samples", "threads", "round", "total", "kept", "files"))
                wall = float(row["wall_s"])
                ref = row["cmp"] == "REFERENCE"
                projected = int(row.get("projected_samples", 0))
                checks = int(row.get("comparisons", files))
                if (not math.isfinite(wall) or wall <= 0 or min(k, threads, r, total, files) < 1
                        or k > 412 or not 0 <= kept <= total or not 0 <= projected <= total
                        or row["cmp"] not in ("REFERENCE", "PASS")
                        or checks != (0 if ref else files)):
                    raise ValueError(f"Unverified record at {source} row {order}")
                layout = case == "layouts"
                labels = ("auto", "compact", "balanced") if layout else ("control", "candidate")
                label = row["layout"] if layout else row["variant"]
                if label not in labels or (layout and row["variant"] != "candidate"):
                    raise ValueError(f"Unexpected variant at {source} row {order}")
                dist = row.get("distribution", "spread")
                group = (DISTRIBUTIONS[dist] if case == "edge" else f"{threads} 线程"
                         if case in ("layouts", "large") else f"{k} 个样本")
                title = CASES[case] + (f" · {k} 个样本" if layout else "")
                view = views.setdefault(title, dict(title=title, case=case, total=total,
                    legend=[SERIES[v] for v in labels], points=[], sizes=set(), threads=set()))
                if total != view["total"]:
                    raise ValueError(f"Mixed inputs for {title}")
                view["sizes"].add(k)
                view["threads"].add(threads)
                view["points"].append(dict(group=group, order=order, k=k, n=threads, r=r,
                    j=labels.index(label), wall=wall, kept=kept, checks=checks,
                    projected=projected, cpus=int(row.get("affinity_cpus", threads))))
    if {v["case"] for v in views.values()} != set(CASES):
        raise ValueError("Incomplete sweep archive")
    for view in views.values():
        by_group = {}
        for p in view["points"]:
            seen = by_group.setdefault(p["group"], {})
            key = p["r"], p["j"]
            if key in seen:
                raise ValueError(f"Duplicate run in {view['title']}")
            seen[key] = p
        if view["case"] not in ("layouts", "large") and len(view["threads"]) != 1:
            raise ValueError(f"Inconsistent thread counts for {view['title']}")
        for group, seen in by_group.items():
            rounds = max(r for r, j in seen)
            counters = {(p["kept"], p["k"], p["n"]) for p in seen.values()}
            if len(seen) != rounds * len(view["legend"]) or len(counters) != 1:
                raise ValueError(f"Incomplete or inconsistent comparison for {group}")
        refs = [p for p in view["points"] if not p["checks"]]
        origins = {"large": set(), "layouts": {view["points"][0]["group"]}}.get(view["case"], set(by_group))
        if {p["group"] for p in refs} != origins or any(p["j"] or p["r"] != 1 for p in refs):
            raise ValueError(f"Inconsistent reference rows for {view['title']}")
        for key in ("sizes", "threads"):
            view[key] = sorted(view[key])
    return list(views.values())


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>VCFtools-ng · 样本筛选与线程扩展性</title>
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
.s0{--fill:var(--a)}.s1{--fill:var(--b)}.s2{--fill:var(--c)}
figure{--first:118px;--rest:58px minmax(0,1fr) 92px 174px;--gap:10px}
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
 figure{--first:100px;--rest:44px minmax(0,1fr) 74px 139px;--gap:7px}
 .row{font-size:14px}
 .axis,.extent{font-size:12px}}
@media(max-width:670px){
 .toolbar>label,fieldset{width:100%}
 .group{display:block}
 .group h3{margin-bottom:6px}
 .group h3 small{display:inline}
 .row{grid-template-columns:1fr auto auto;gap:4px 8px}
 .axis{display:block}
 .axis>:not(.scale){display:none}
 .track{grid-column:1/-1;grid-row:2;height:12px;margin-bottom:5px}
 table,tbody{display:block}
 thead{display:none}
 tr{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));padding:7px 0;border-bottom:1px solid var(--line)}
 td{border:0;white-space:normal;padding:3px;text-align:left;overflow-wrap:anywhere}
 td::before{content:attr(data-label);display:block;color:var(--dim);font-size:12px}
 .extent{font-size:12px}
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
<h1>样本筛选与线程扩展性</h1>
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
<p class="caption">序号保持各原始表中的运行顺序。切换任务后，序号可能不连续。精简解码位点指在解析前按样本或所需 FORMAT 字段精简的记录数。线程数表示预算上限。</p>
<div class="table"><table><thead id="cols"></thead><tbody id="rows"></tbody></table></div></details>
</article>
<footer>耗时从启动进程到退出，包含写入输出。吞吐量按每轮输入位点数除以该轮耗时计算，再对各轮取中位数。
文件比对在计时结束后执行。同一输入、任务与样本集合内进行比较。</footer>
<noscript>请启用浏览器的 JavaScript 功能以查看报告。</noscript>
</main>
<script>
const views=@@DATA@@;
const get=id=>document.getElementById(id);
const descriptions={
 ratios:"按列顺序均匀选取样本，统计等位基因频率、计数、位点深度、平均深度和缺失情况。",
 recode:"选择双等位位点，应用基因型质量、深度、缺失率与频率筛选，输出计数和保留 INFO 的 VCF。",
 mask:"按质量和深度掩蔽基因型，筛选平均深度、缺失率和次要等位基因频率，再输出计数和位点深度。",
 edge:"分别保留开头或末尾的连续样本，或移除均匀选取样本的补集。每组输出五项统计。",
 layouts:"候选版运行五项统计。自动模式根据实际并发量选择物理核。紧凑模式取编号靠前的逻辑 CPU，均衡模式优先将物理核分布到两个节点。逐次表中列出各次运行可用的 CPU 数。",
 large:"在 230 万条记录中筛选样本和位点，输出五项统计以及保留 INFO 的 VCF。候选版在 128、192 线程预算下将执行范围收至 96 个物理核。"
};
const fmt=n=>n.toLocaleString("zh-CN");
const sum=(arr,fn)=>arr.reduce((s,p)=>s+fn(p),0);
const all=views.flatMap(v=>v.points);
get("count").textContent=fmt(all.length)+" 次运行 · "+fmt(sum(all,p=>p.checks))+" 次文件逐字节比对通过";
views.forEach(v=>get("task").add(new Option(v.title)));
const median=xs=>(xs[Math.floor((xs.length-1)/2)]+xs[Math.floor(xs.length/2)])/2;
function render(){
 const v=views[get("task").selectedIndex], ps=v.points;
 const rate=document.querySelector('input[name="metric"]:checked').value==="rate";
 const value=p=>rate?v.total/p.wall:p.wall;
 const num=x=>rate?fmt(Math.round(x)):x.toFixed(4);
 const config=(v.threads.length===1?v.threads[0]+" 线程 · ":"")+
   (v.sizes.length===1?"保留 "+v.sizes[0]+" / 412 个样本":"共 412 个样本");
 const unit=rate?"吞吐量（位点/秒）":"耗时（秒）";
 get("title").textContent=v.title;
 get("scope").innerHTML=["每次读取 "+fmt(v.total)+" 个位点",...config.split(" · "),ps.length+" 次运行"]
   .map(text=>"<span>"+text+"</span>").join(" · ");
 get("intro").textContent=descriptions[v.case];
 get("metric").textContent=unit+(rate?" · 越高越好":" · 越低越好");
 get("legend").innerHTML=v.legend.map((label,j)=>'<span class="legend-item s'+j+'">'+label+'</span>').join("");
 const groups=[...new Set(ps.map(p=>p.group))];
 const peak=Math.max(...ps.map(value));
 const u=10**Math.floor(Math.log10(peak/4)),step=Math.ceil(peak/4/u)*u;
 const pos=x=>100*x/(4*step)+"%";
 const tick=x=>x>=10000?Number((x/10000).toPrecision(4))+"万":Number(x.toPrecision(5));
 const ticks=[0,1,2,3,4].map(i=>"<span>"+tick(i*step)+"</span>").join("");
 let chart='<div class="axis row" aria-hidden="true"><span>配置</span><span>系列</span><div class="scale">'+ticks+'</div><span class="num">中位数</span><span class="extent">最小值 – 最大值</span></div>';
 for(const group of groups){
   const points=ps.filter(p=>p.group===group);
   const repeat=points.length/v.legend.length;
   const sub=v.sizes.length>1?(100*points[0].k/412).toFixed(1)+"% · ":"";
   chart+='<section class="group"><h3>'+group+' <small>'+sub+repeat+' 轮</small></h3><div class="series">';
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
 const note=v.case==="large"?"每个输出与已有参考文件比对。":
   "其中 "+refs+" 次运行提供参考文件，来自"+(v.case==="layouts"?"各样本数下首档自动布局的候选版。":"各组首轮对照版。");
 get("verification").textContent=fmt(sum(ps,p=>p.checks))+" 次文件比对通过。"+note;
 const cols=["序号","轮次","样本","线程","系列",v.case==="layouts"?"可用 CPU":"配置","耗时（秒）","位点/秒","精简解码位点","保留位点","比对文件"];
 get("cols").innerHTML="<tr>"+cols.map(c=>'<th scope="col">'+c+"</th>").join("")+"</tr>";
 get("rows").innerHTML=ps.map(p=>"<tr>"+[p.order,p.r,p.k,p.n,v.legend[p.j],v.case==="layouts"?p.cpus:p.group,
   p.wall.toFixed(6),fmt(Math.round(v.total/p.wall)),fmt(p.projected),fmt(p.kept),p.checks||"参考"].map((x,i)=>'<td data-label="'+cols[i]+'">'+x+'</td>').join("")+"</tr>").join("");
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
