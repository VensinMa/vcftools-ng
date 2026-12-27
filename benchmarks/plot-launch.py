#!/usr/bin/env python3
"""Render the EPYC v1 qualification tables as a self-contained HTML report."""
import argparse
import csv
import html
import json
from collections import defaultdict
from pathlib import Path
from statistics import median


def read(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def label(n):
    return "默认" if str(n) == "auto" else str(n) + " 线程"


def title(case):
    parts = case.split("-")
    if parts[0] == "stream":
        return "无索引 · " + label(parts[1])
    if parts[0] == "indexed":
        return "有 CSI · " + label(parts[1])
    kind = "BCF" if "bcf" in parts else "BGZF VCF"
    if parts[0] == "large" and parts[2] in ("manual", "auto"):
        return title(case.removeprefix("large-"))
    if parts[0] == "large":
        order = "手动先启动" if parts[-1] == "120" else "同时启动"
        return f"{kind} · {parts[-2]} + 默认 · {order}"
    if parts[0] == "reverse":
        return f"{kind} · 默认 + {parts[-1]} · 默认先启动"
    if len(parts) == 3:
        n = int(parts[-1])
        budget = "默认" if parts[1] == "auto" else f"手动 {96//n} 线程"
        return f"{kind} · {n} 个进程 · {budget}"
    return f"{kind} · {parts[-1]} + 默认"


def launch(root, suite):
    summary = read(root / suite / "summary.tsv")
    raw = read(root / suite / "batches.tsv")
    commands = read(root / suite / "raw.tsv")
    paired = defaultdict(dict)
    for r in summary:
        k, v = r["case"], r["variant"]
        batches = [b for b in raw if b["case"] == k and b["variant"] == v]
        if [int(row["round"]) for row in batches] != list(range(1, int(r["rounds"]) + 1)):
            raise ValueError(f"Unpaired rounds in {k} for {v}")
        jobs = [b for b in commands if b["case"] == k and b["variant"] == v]
        masks = []
        for n in range(1, 1 + int(r["processes"])):
            widths = sorted({int(j["effective"]) for j in jobs if int(j["job"]) == n})
            mask = "/".join(map(str, widths))
            local = {int(j.get("local_cpus", 0)) for j in jobs if int(j["job"]) == n} - {0}
            if local:
                mask += "（同一节点使用 " + "/".join(map(str, sorted(local))) + " 核）"
            masks.append(mask)
        if k.startswith("reverse-") and k.count("-") == 1:
            k += "-" + r["requests"].split(",")[-1]
        paired[k][v] = dict(m=float(r["median_ms"]), p=float(r["p90_ms"]),
                            c=float(r["cpu_ms"]), t=int(r["rows_per_s"]),
                            r=int(r["rounds"]), count=int(r["comparisons"]),
                            mad=float(r["mad_ms"]), settings=" + ".join(masks),
                            series=[float(b["batch_ms"]) for b in batches])
    for k, values in paired.items():
        grouping = "无索引" if k.startswith("stream-") else "有 CSI"
        if suite == "confirm":
            grouping = "无索引 BCF" if k.startswith("stream-") else "BGZF VCF"
        elif suite != "stream":
            grouping = "BCF" if "bcf" in k else "BGZF VCF"
        differences = [b - a for a, b in zip(values["control"]["series"],
                                             values["candidate"]["series"], strict=True)]
        yield dict(name=title(k), group=grouping, key=k, faster=sum(t < 0 for t in differences),
                   paired=median(differences), **values)


def timed_case(summary, times, setting):
    return dict(m=float(summary["median_s"])*1000, p=float(summary["p90_s"])*1000,
                c=float(summary["cpu_s"])*1000, t=int(summary["sites_per_s"]),
                r=len(times), count=len(times), mad=float(summary["mad_s"])*1000,
                settings=setting, series=times)


def upgrade(root):
    formats = {"gzvcf": "BGZF VCF", "bcf": "BCF", "vcf": "普通 VCF"}
    tasks = {"counts": "计数", "recode": "重编码"}

    def job(row):
        return row["format"], row["task"], row["requested"], row["variant"]

    series = defaultdict(list)
    for row in read(root / "upgrade/runs.tsv"):
        series[job(row)].append(round(1000*float(row["wall_s"]), 3))
    results = defaultdict(dict)
    for row in read(root / "upgrade/summary.tsv"):
        fmt, task, n, variant = job(row)
        results[fmt, task, n][variant] = timed_case(row, series[job(row)], row["effective"])
    for control, desc in (("shared", "旧共享命令"), ("direct", "旧程序直启")):
        for (fmt, task, n), objects in results.items():
            yield dict(name=tasks[task] + " · " + label(n), group=formats[fmt] + " · " + desc,
                       key=task + n, control=objects[control], candidate=objects["candidate"])


def text_scans(root):
    tasks = {"vcf-counts": "VCF 计数", "vcf-recode": "VCF 重编码", "gzvcf-recode": "BGZF 重编码"}
    sizes = {"230000": "23 万", "2300000": "230 万"}

    def job(row):
        return row["sites"], row["task"], row["requested"], row["variant"]

    series = defaultdict(list)
    for row in read(root / "text/runs.tsv"):
        series[job(row)].append(round(1000*float(row["wall_s"]), 3))
    results = defaultdict(dict)
    for row in read(root / "text/summary.tsv"):
        size, task, n, variant = job(row)
        results[size, task, n][variant] = timed_case(row, series[job(row)], row["readers"])
    for (size, task, n), objects in results.items():
        yield dict(name=label(n), group=sizes[size] + " · " + tasks[task], key=task + n, **objects)


def text_repeat(root):
    series = defaultdict(list)
    for row in read(root / "text-repeat/runs.tsv"):
        series[row["requested"], row["variant"]].append(round(1000*float(row["wall_s"]), 3))
    for row in read(root / "text-repeat/summary.tsv"):
        n = row["requested"]
        result = {}
        for label_key in ("control", "candidate"):
            times = series[n, label_key]
            seconds = float(row[label_key + "_s"])
            fields = dict(median_s=seconds, p90_s=row[label_key + "_p90_s"],
                          mad_s=row[label_key + "_mad_s"], cpu_s=row[label_key + "_cpu_s"],
                          sites_per_s=round(230000/seconds))
            readers = str(32 if label_key == "candidate" else 96) if n == "auto" else n
            result[label_key] = timed_case(fields, times, readers)
        yield dict(name=label(n), group="23 万 · BGZF 重编码", key="repeat" + n,
                   faster=int(row["faster"]), paired=float(row["paired_ms"]), **result)


def recode(root, suite="recode"):
    runs = read(root / suite / "runs.tsv")
    result = defaultdict(dict)
    for r in read(root / suite / "summary.tsv"):
        n, variant = r["requested"], r["variant"]
        k = r.get("samples", "412")
        ms = [round(1000*float(b["wall_s"]), 3) for b in runs
              if b["requested"] == n and b["variant"] == variant and b.get("samples", "412") == k]
        budget = r["effective"]
        if suite == "numa":
            budget += (" · 收窄至单节点 " + r["local_cpus"] + " 核"
                       if int(r["local_cpus"]) else " · 保留初始范围")
        result[k, n][variant] = timed_case(r, ms, budget)
    return [dict(name=label(n), group="BCF" if suite == "recode" else f"{k} / 412 个样本",
                 key=n, **variants) for (k, n), variants in result.items()]


SCENARIOS = {"bgzf_tbi": "BGZF + TBI", "bgzf_auto_csi": "BGZF 初始无索引",
             "plain_vcf": "普通 VCF", "bcf": "BCF"}


def qualification(root):
    raw = read(root / "qualification/runs.tsv")
    original = {r["source"]: float(r["wall_s"]) for r in read(root / "qualification/original.tsv")}
    sources = json.loads((root / "qualification/manifest.json").read_text())["scenarios"]
    for r in read(root / "qualification/summary.tsv"):
        case, n = r["scenario"], r["requested"]
        runs = [b for b in raw if b["scenario"] == case and b["requested"] == n]
        seconds = [float(b["wall_s"]) for b in runs]
        cpu = median(float(b["user_s"])+float(b["system_s"]) for b in runs)
        mid = float(r["median_s"])
        item = dict(m=mid, p=max(seconds), c=cpu, t=int(r["sites_per_s"]),
                    r=len(runs), count=len(runs), mad=median(abs(t-mid) for t in seconds),
                    settings=r["effective"], series=seconds)
        index_times = [float(b["index_s"]) for b in runs if b["index_s"] != "-"]
        yield dict(name=label(n), group=SCENARIOS[case], key=n, ref=original[sources[case]],
                   index_times=index_times, readers=runs[0]["input_threads"], shards=runs[0]["shards"],
                   candidate=item, backend=r["backend"], index=r["index"],
                   rss=int(r["peak_rss_kib"]), cpu=float(r["median_cpu_pct"]))


def dataset(root):
    tabs = []

    def add(key, name, note, rows):
        if rows:
            tabs.append(dict(id=key, name=name, note=note, rows=rows))

    if (root / "upgrade/summary.tsv").exists():
        add("upgrade", "共享程序升级", "23 万条记录，每组 6 轮。对照可选原共享命令（含 Conda 启动）"
            "或直接运行同一个旧版程序。候选版均通过便携包启动，两个视图共用同一组候选版测量。"
            "默认预算为旧版 128、新版 96。", list(upgrade(root)))
    if (root / "mixed/summary.tsv").exists():
        batches = list(launch(root, "mixed"))
        for large in (True, False):
            rows = [r for r in batches if r["key"].startswith(("reverse-", "large-")) == large]
            if large:
                rows.sort(key=lambda r: (r["group"], int(r["key"].split("-")[2]),
                                         r["key"].startswith("reverse-"), r["key"]))
                add("paired", "错峰与同时启动", "每个进程扫描 230 万条记录。"
                    "错峰间隔为 120 毫秒，计时从首条命令启动至最后一条退出。", rows)
            else:
                add("widths", "手动与默认混跑", "每个进程扫描 23 万条记录。"
                    "一条手动指定线程数，另一条省略线程选项。", rows)
    if (root / "burst/summary.tsv").exists():
        add("burst", "并发吞吐", "每个进程扫描 23 万条记录。手动组等分 96 核。"
            "吞吐量按所有任务的总记录数计算。", list(launch(root, "burst")))
    if (root / "stream/summary.tsv").exists():
        add("stream", "BCF 统计", "单进程读取同一份 23 万条 BCF。"
            "提供已有 CSI 时，低线程仍可选择顺序读取。", list(launch(root, "stream")))
    if (root / "boundary/summary.tsv").exists():
        groups = list(launch(root, "boundary"))
        for item in groups:
            label = "230 万条" if item["key"].startswith("large-") else "23 万条"
            item["group"] = label + " · " + item["group"]
        add("boundary", "接近物理核数", "同时启动两个进程，复测短任务退步和 96 核附近的手动档。"
            "每个组合 31 轮，对照与并发吞吐页相同。", groups)
    if (root / "confirm/summary.tsv").exists():
        add("confirm", "解析与调度复测", "每组交替测试 31 轮，每个进程扫描 23 万条记录。"
            "对照为本轮优化前的原生程序。BGZF VCF 复测深度统计，无索引 BCF 复测单节点调度。"
            "此处对照与其他性能页不同。", list(launch(root, "confirm")))
    if (root / "text/summary.tsv").exists():
        add("text", "文本读取与重编码", "同一便携包在文本优化前后的对比。23 万条各测 5 轮，230 万条各测 3 轮。"
            "表中的线程数为实际读取线程。未设置线程时，符合条件的任务可使用单节点的 32 个物理核。",
            list(text_scans(root)))
    if (root / "text-repeat/summary.tsv").exists():
        add("text-repeat", "高线程重编码复测", "同一份 23 万条 BGZF 输入，四档分别交错运行 31 轮。"
            "展开记录查看配对差和每轮用时。表中的线程数为读取线程。", list(text_repeat(root)))
    if (root / "recode/summary.tsv").exists():
        add("recode", "BCF 重编码", "23 万条 BCF 经七项过滤后输出 118,305 条普通 VCF。"
            "对照为改进重编码前的原生版本。", recode(root))
    if (root / "numa/summary.tsv").exists():
        add("numa", "样本比例与 NUMA", "同一份 23 万条 BCF，分别保留 17、103、206、309、412 个样本。"
            "两版都使用最多 24 个并行槽。候选版在初始 CPU 范围跨节点且条件允许时，"
            "把工作线程放在同一节点的独立物理核上。每组交错运行 5 轮。", recode(root, "numa"))
    if (root / "qualification/summary.tsv").exists():
        first = json.loads((root / "qualification/manifest.json").read_text())["gate_only"]
        stage = "首轮验收，每档仅一次，后续重复未计入。" if first else "每档按实测轮次的中位数比较。"
        add("full", "全量验收", stage + "便携版扫描 11,230,392 条，保留 5,425,725 条。"
            "每组与同一输入下最快的手动档比较。输出写入内存文件系统，计时包含按需建索引。展开可见分片和各轮建索引时间。",
            list(qualification(root)))
        tabs[-1]["first"] = first
        tabs.insert(0, tabs.pop())
    if not tabs:
        raise ValueError("No launch data")
    return tabs


def render(root):
    manifest = root / "qualification/manifest.json"
    version = json.loads(manifest.read_text())["version"] if manifest.exists() else "1.0.0"
    data = json.dumps(dataset(root), ensure_ascii=False, separators=(",", ":"))
    return HTML.replace("__VERSION__", html.escape(version)).replace("__DATA__", data.replace("<", "\\u003c"))


HTML = '''<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>vcftools-ng __VERSION__ · EPYC 性能与一致性</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#192e3d;background:#f5f7fa;font:15px/1.6 system-ui,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1190px;padding:35px 4vw 70px;margin:auto}header{display:flex;justify-content:space-between;align-items:center;gap:20px}
h1{font-size:clamp(24px,3.2vw,36px);letter-spacing:-.035em;margin:0;font-weight:710}
h2{font-size:19px;margin:0}small,.dim,p{color:#506579}p{margin:6px 0 18px}strong,b{font-weight:660}
.eyebrow{color:#156767;font-size:13px;letter-spacing:.11em;font-weight:720}
nav,.filters,.controls,.keys{display:flex;gap:8px;align-items:center;flex-wrap:wrap}nav{margin:24px 0 17px}
button,select{cursor:pointer;background:white;border:1px solid #d3dfe8;border-radius:7px;padding:8px 13px;color:#233b50;font:inherit}
button[aria-pressed=true]{color:white;background:#123f58;border-color:#123f58}
button:hover,select:hover{border-color:#007866}button:focus-visible,select:focus-visible,summary:focus-visible{outline:3px solid #e6a42f}
section{padding:24px 26px;background:white;border-radius:14px;border:1px solid #dbe4ea}
#highlights{display:flex;gap:14px;flex-wrap:wrap;margin-bottom:22px}
#highlights:empty{display:none}
.stat{flex:1 1 180px;border-left:3px solid #91b8c1;padding:0 12px;font-size:14px;color:#506579}
.stat b{display:block;color:#143f52;font-size:23px;line-height:1.35}.stat:nth-child(2){border-color:#087e76}
.filters{justify-content:space-between;margin:4px 0 18px}.controls{gap:12px}
label{font-size:14px;color:#506579}select{padding:6px;margin-left:5px}
.keys{gap:18px;font-size:13px;color:#3d5666}.keys span:before{content:"";display:inline-block;width:12px;height:9px;border-radius:2px;margin-right:5px}
.keys span:first-child:before,.old{background:#99adbf}.keys span:nth-child(2):before,.new{background:#087e76}
.grid{display:grid;grid-template-columns:minmax(255px,1.7fr) minmax(110px,1.5fr) 1fr 1fr .8fr;gap:12px;align-items:center}
.head{font-size:13px;color:#4c6575;background:#f2f6f9;padding:10px 12px;border-radius:7px}
details{border-bottom:1px solid #ecf0f3}summary{cursor:pointer;list-style:none;padding:12px}summary::-webkit-details-marker{display:none}
summary:hover,details[open] summary{background:#f5fafb}summary .name:before{display:inline-block;content:"+";width:20px;color:#087e76;font-weight:700}
details[open] summary .name:before{content:"−"}.num{text-align:right;white-space:nowrap}
.bar{width:100%;display:grid;gap:4px}.bar i{min-width:1px;height:7px;border-radius:0 3px 3px 0}
.good{color:#006a51}.slow{color:#a64526}.even{color:#556779}.extra{background:#f8fafb;padding:14px 20px;font-size:13px;overflow-wrap:anywhere}
#foot{margin-top:16px;font-size:13px;color:#53697a}.tiny{font-size:13px;color:#577080}
#tag{color:#006a51;border:1px solid #bfded4;background:#e6f5ef;border-radius:8px;padding:7px 12px;white-space:nowrap}
@media(max-width:820px){main{padding:20px 12px}header{flex-wrap:wrap;gap:6px}section{padding:17px 12px}.grid{grid-template-columns:1.15fr 1fr 1fr;gap:5px}
.grid .name,.grid .bar{grid-column:1/-1}.grid .bar{margin:5px 0}.head span:nth-child(-n+2){display:none}.grid span:nth-child(3){text-align:left}
summary{padding:13px 9px}button{font-size:14px;padding:6px 8px}.keys{display:none}.controls{gap:6px}.num{font-size:14px}}
</style>
<main><header><div><div class="eyebrow">VCFTOOLS-NG · __VERSION__</div><h1>服务器性能与结果验证</h1>
<div class="dim">双路 AMD EPYC 7A23 · 96 核 · 192 个逻辑 CPU</div></div><span id="tag"></span></header>
<nav id="tabs" aria-label="对比项目"></nav>
<section><h2 id="heading"></h2><p id="note"></p><div id="highlights"></div>
<div class="filters"><div class="controls"><label id="groupLabel">场景<select id="group"></select></label>
<label>指标<select id="metric"><option value="m">中位耗时</option><option value="p">P90 耗时</option>
<option value="t">每秒记录数</option><option value="c">CPU 总时间</option></select></label></div>
<div class="keys"><span id="old"></span><span id="new"></span></div></div>
<div id="chart" aria-live="polite"></div>
<div id="foot"></div></section>
<p class="tiny">选择行可查看实际 CPU 预算与每轮耗时。变化率按右列相对左列计算，绝对变化小于 5% 用灰色标出。
P90 采用最近秩，样本少于 10 次时等于最大值。速度差异不影响逐字节一致性标准。</p></main>
<script>
"use strict";
const tabs=__DATA__;
const el=id=>document.getElementById(id);
let tab=tabs[0];
const fmt=(v,n=2)=>Number(v).toLocaleString("zh-CN",{maximumFractionDigits:n,minimumFractionDigits:n});
function node(tag,cls,txt){const n=document.createElement(tag);n.className=cls||"";if(txt!==undefined)n.textContent=txt;return n}
function render(){
 const key=el("metric").value, full=tab.id==="full", throughput=key==="t";
 const group=el("group").value, rows=tab.rows.filter(r=>r.group===group);
 const single=full && tab.first;
 const options=el("metric").options;
 if(options && options.length>1){
   options[0].textContent=single?"单次耗时":"中位耗时";
   options[1].textContent=single?"单次耗时（仅一轮）":"P90 耗时";
 }
 const left=full?"最快手动":"对照版",right=full?"当前档位":"候选版";
 const unit=throughput?"条/秒":full?"秒":"毫秒", time=full?"秒":"毫秒";
 const best=full?rows.filter(r=>r.key!=="auto").sort((a,b)=>a.candidate.m-b.candidate.m)[0]:null;
 const top=el("highlights");top.replaceChildren();
 if(full){
  const auto=rows.find(r=>r.key==="auto"), v=auto.candidate.m, fast=best.candidate.m;
  const stats=[["原版 0.1.17 · 单次",fmt(auto.ref)+" 秒"],
               [single?"默认 · 单次":"默认 · 中位数",fmt(v)+" 秒"],
               ["默认相对原版加速",fmt(auto.ref/v)+" 倍"],
               ["最快手动 · "+best.name,fmt(fast)+" 秒"]];
  for(const [label,val] of stats){const col=node("div","stat",label);col.append(node("b","",val));top.append(col)}
 }
 const compare=r=>full?best.candidate:r.control;
 const max=Math.max(...rows.flatMap(r=>[compare(r)[key],r.candidate[key]]));
 const number=v=>fmt(v,throughput?0:2);
 el("old").textContent=left;el("new").textContent=right;
 const chart=el("chart");chart.replaceChildren();
 const head=node("div","grid head");head.append(node("span","","工作负载"),node("span","",unit),node("span","num",left),node("span","num",right),node("span","num","变化"));chart.append(head);
 let checks=0;
 for(const r of rows){
  const a=compare(r),b=r.candidate,delta=100*(b[key]/a[key]-1);
  checks+=b.count+(full?0:a.count);
  const box=node("details"),summary=node("summary","grid"),bar=node("span","bar");
  for(const [cls,v] of [["old",a[key]],["new",b[key]]]){const mark=node("i",cls);mark.style.width=(100*v/max)+"%";bar.append(mark)}
  const tone=Math.abs(delta)<5?"even":(throughput?delta>0:delta<0)?"good":"slow";
  summary.append(node("span","name",r.name),bar,node("span","num",number(a[key])),node("b","num",number(b[key])),node("b","num "+tone,(delta>0?"+":"")+fmt(delta,1)+"%"));
  const extra=node("div","extra");
  if(r.paired!==undefined) extra.append(node("div","","逐轮配对后，候选版快于对照的轮次 "+
     r.faster+" / "+b.r+" · 每轮耗时差的中位数 "+fmt(r.paired,2)+" 毫秒（候选减对照）"));
  if(full) extra.append(node("div","","输入后端 "+r.backend+" · 索引 "+r.index+(single?" · CPU 占用 ":" · CPU 中位占用 ")+
   fmt(r.cpu,1)+"% · 内存峰值 "+fmt(r.rss/1024,0)+" MiB · 相对原版加速 "+fmt(r.ref/b.m)+" 倍"));
  if(full){
   extra.append(node("div","","读取线程 "+r.readers+" · 分片 "+r.shards));
   if(r.index_times.length) extra.append(node("div","","建索引时间 "+r.index_times.map(t=>fmt(t,3)).join(" / ")+" 秒，已计入总耗时"));
  }
  for(const [name,x] of (full?[[right,b]]:[[left,a],[right,b]])){
   extra.append(node("div","",name+(tab.id==="text"||tab.id==="text-repeat"?" · 读取线程 ":" · 启动 CPU 预算 ")+x.settings+" · "+x.r+" 轮"+(single?"":" · 耗时中位绝对偏差 "+fmt(x.mad,3)+" "+time)));
   extra.append(node("div","dim",x.series.map(v=>fmt(v,3)).join("  /  ")+" "+time));
  }
  box.append(summary,extra);chart.append(box);
 }
 el("heading").textContent=tab.name+" · "+group;
 el("note").textContent=tab.note;
 el("tag").textContent=fmt(checks,0)+" 份输出核对通过";
 el("foot").textContent=(full?"基准为本场景耗时最短的手动档。":"启动预算按进程依次排列，斜线分隔不同轮次出现的预算。")+
  " 当前单位为"+unit+"。"+(throughput?"数值越大，吞吐越高。":"数值越小，耗时越短。");
}
function select(t){
 tab=t;
 for(const button of el("tabs").children)button.setAttribute("aria-pressed",String(button.dataset.key===t.id));
 const g=el("group");g.replaceChildren();
 for(const name of new Set(t.rows.map(r=>r.group)))g.add(new Option(name,name));
 el("groupLabel").hidden=g.length===1;render();
}
for(const t of tabs){
 const b=node("button","",t.name);b.dataset.key=t.id;b.onclick=()=>select(t);el("tabs").append(b);
}
el("metric").onchange=render;el("group").onchange=render;select(tab);
</script></html>
'''


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    (args.root / "report.html").write_text(render(args.root), encoding="utf-8")
