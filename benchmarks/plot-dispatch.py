#!/usr/bin/env python3
"""Generate a standalone Chinese comparison of indexed reads and process placement."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median
from collections import defaultdict

SUITES = ("concurrent", "sustained", "pressure", "reads", "stability", "confirm", "mixed", "placement", "stability-repeat", "arrivals", "siblings")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def per_process(root):
    """Summarize each job from its own launch, including variation in CPU budgets."""
    grouped = defaultdict(list)
    detail = {}
    for suite in ("concurrent", "sustained", "mixed", "pressure", "confirm", "arrivals", "siblings"):
        for row in read(root / suite / "raw.tsv"):
            key = suite + "/" + row["case"]
            grouped[key, row["job"], row["variant"]].append(row)
    for (key, job, label), rows in grouped.items():
        row = rows[0]
        entry = detail.setdefault(key, {}).setdefault(job, {
            "task": row.get("task", row.get("source")), "threads": row["threads"]})
        if any((r.get("task", r.get("source")), r["threads"]) !=
               (entry["task"], entry["threads"]) for r in rows):
            raise ValueError("Job order changed in " + key)
        times = sorted(int(r["wall_ns"]) / 1e6 for r in rows)
        widths = [int(r["effective"]) for r in rows]
        entry[label] = dict(low=min(widths), high=max(widths),
                            ms=round(median(times), 3), p90=round(times[(9*len(times) - 1)//10], 3),
                            cpu=round(median(float(r["cpu_ms"]) for r in rows), 3))
    return {key: jobs for key, jobs in detail.items() if len(jobs) > 1}


def archive(root):
    total, data = 0, {}
    for name in SUITES:
        for row in read(root / name / "summary.tsv"):
            total += int(row["comparisons"])
            key = name + "/" + row["case"]
            entry = data.setdefault(key, {})
            side = "now" if row["variant"] == "candidate" else "before"
            entry[side] = {field: float(row[field]) for field in (
                "median_ms", "p90_ms", "mad_ms", "slowest_ms", "rows_per_s", "cpu_ms",
                "rounds", "processes", "overlap_batches", "min_physical")}

    # Use the CPU sets and timings from the very same median batch.
    maps, parts = {}, {}
    for suite, before in (("concurrent", "integrated"), ("placement", "initial"), ("siblings", "preceding")):
        jobs = read(root / suite / "raw.tsv")
        batches = read(root / suite / "batches.tsv")
        cases = ({"bcf-88-fixed": 2} if suite == "siblings" else
                 {"bcf-solo": 1, "bcf-pair": 2} if suite == "placement" else
                 {f"bcf-{mode}-{n}": n for mode in ("manual", "auto") for n in (2, 4, 8)})
        for case, number in cases.items():
            maps[case] = []
            for variant in (before, "candidate"):
                group = [b for b in batches if b["case"] == case and b["variant"] == variant]
                mid = sorted(group, key=lambda x: float(x["batch_ms"]))[len(group) // 2]
                masks = [r["mask"] for r in jobs if r["case"] == case
                         and r["variant"] == variant and r["round"] == mid["round"]]
                if len(masks) != number:
                    raise ValueError(case)
                maps[case].append(dict(round=int(mid["round"]), ms=float(mid["batch_ms"]),
                                       cores=int(mid["startup_physical"]), slowest=float(mid["slowest_ms"]), masks=masks))
    for row in read(root / "placement/components.tsv"):
        key = "placement/" + row["case"]
        jobs = parts.setdefault(key, {})
        role = jobs.setdefault(row["job"], {})
        role[row["variant"]] = {k: float(row[k]) for k in ("median_ms", "p90_ms", "cpu_ms", "effective")}

    groups = []
    for key, label in (("bcf", "BCF"), ("bgzf", "压缩 VCF")):
        for mode, title in (("auto", "同时默认"), ("late", "错峰默认"), ("manual", "同时手动")):
            labels = {f"concurrent/{key}-{mode}-{n}":
                      f"{n} 进程" + (f" × {96 // n} 线程" if mode == "manual" else "")
                      for n in (1, 2, 4, 8) if mode != "late" or n > 1}
            groups.append(dict(name=f"{label} · {title}", labels=labels))
    groups.append(dict(name="混合与不等预算", labels={
        **{f"concurrent/{key}-{kind}": f"{title} · {label}"
           for key, title in (("bcf", "BCF"), ("bgzf", "压缩 VCF"))
           for kind, label in (("mixed-4", "2 默认 + 2 × 24"), ("different-5", "5 个不同预算"),
                               ("manual-late-4", "错峰 4 × 24"))},
        "concurrent/formats-mixed-4": "两种格式 · 混合预算",
        "concurrent/formats-manual-4": "两种格式 · 全手动"}))
    groups.append(dict(name="230 万条 · 持续并发", labels={
        **{f"sustained/large-{key}-{mode}": f"{label} · {title}"
           for key, label in (("bcf", "BCF"), ("bgzf", "压缩 VCF"))
           for mode, title in (("late-2", "错峰 2 进程"), ("late-4", "错峰 4 进程"),
                               ("auto-4", "同时 4 进程"))},
        "sustained/large-formats-4": "两种格式 · 混合预算"}))
    for key, title in (("bcf", "BCF"), ("bgzf", "压缩 VCF")):
        groups.append(dict(name=f"{title} · 手动与默认混跑", labels={
            **{f"pressure/{key}-fixed-{n}": f"手动 {n} + 默认" for n in (48, 64, 80, 88, 95, 96, 128)},
            f"pressure/{key}-fixed-80-two": "手动 80 + 2 默认"}))
    for key, label in (("bcf", "BCF · 23 万条"), ("large-bcf", "BCF · 230 万条"),
                       ("chr1", "压缩 VCF · chr1"), ("chr3", "压缩 VCF · chr3")):
        values = ["auto", 64, 96, 192] if key != "bcf" else ["auto", 1, 2, 4, 8, 16, 32, 48, 64, 96, 128, 192]
        groups.append(dict(name=f"读取 · {label}", labels={
            f"reads/{key}-{n}": "默认" if n == "auto" else f"手动 {n} 线程" for n in values}))
    groups.append(dict(name="独立复测 · 默认与错峰", labels={
        "confirm/bcf-auto-2": "BCF · 同时 2 进程", "confirm/bcf-late-2": "BCF · 错峰 2 进程",
        "confirm/bgzf-auto-2": "压缩 VCF · 同时 2 进程", "confirm/bgzf-late-2": "压缩 VCF · 错峰 2 进程",
        "confirm/bcf-late-4": "BCF · 错峰 4 进程", "confirm/bgzf-late-8": "压缩 VCF · 错峰 8 进程"}))
    groups.append(dict(name="独立复测 · 手动与默认混跑", labels={
        **{f"confirm/bcf-fixed-{n}": f"BCF · {n} + 默认" for n in (48, 64, 80, 88, 95, 96, 128)},
        **{f"confirm/bgzf-fixed-{n}": f"压缩 VCF · {n} + 默认" for n in (96, 128)}}))
    groups.append(dict(name="独立复测 · BCF 单进程", labels={
        f"confirm/bcf-{n}": "默认" if n == "auto" else f"手动 {n} 线程"
        for n in ("auto", 48, 64, 96, 128, 192)}))
    groups.append(dict(name="四种操作并发", labels={
        "mixed/auto": "全默认", "mixed/manual": "手动 48 / 24 / 12 / 12",
        "mixed/mixed": "默认 / 32 / 默认 / 16", "mixed/late": "全默认 · 错峰"}))
    for prefix, size in (("", "23 万条"), ("large-", "230 万条")):
        groups.append(dict(name=f"共享缓存分组 · {size}", labels={
            f"placement/{prefix}{key}-{mode}": f"{fmt} · {label}"
            for key, fmt in (("bcf", "BCF"), ("bgzf", "压缩 VCF"))
            for mode, label in (("auto", "默认"), ("solo", "手动 64"), ("pair", "手动 64 + 默认"))}))
    for key, label in (("bcf", "BCF"), ("bgzf", "压缩 VCF")):
        groups.append(dict(name=f"启动顺序 · {label}", labels={
            **{f"arrivals/{key}-{n}-{kind}": f"手动 {n} · {order}"
               for n in (64, 80, 88) for kind, order in
               (("together", "连续启动"), ("fixed", "手动在先"), ("auto", "默认在先"))},
            f"arrivals/{key}-80-two": "手动 80 + 2 默认"}))
    groups.append(dict(name="不同文件 · 长短任务并发", labels={
        f"arrivals/{key}-files-{kind}": f"{fmt} · {label}"
        for key, fmt in (("bcf", "BCF"), ("bgzf", "压缩 VCF"))
        for kind, label in (("auto", "默认在先"), ("fixed", "手动在先"))}))
    for prefix, size, threads in (("", "23 万条", [64, 80, 88]), ("large-", "230 万条", [64, 88])):
        groups.append(dict(name=f"混跑时的 SMT 分配 · {size}", labels={
            f"siblings/{prefix}{key}-{n}-fixed": f"{fmt} · 手动 {n} 在先"
            for key, fmt in (("bcf", "BCF"), ("bgzf", "压缩 VCF")) for n in threads}))
    named = [k for item in groups for k in item["labels"]]
    if len(named) != len(set(named)) or set(named) != {k for k in data if not k.startswith(("stability/", "stability-repeat/"))}:
        raise ValueError("Dashboard and dispatch cases disagree")
    phases = [{k: row[k] for k in ("source", "peer", "startup", "narrowed", "recovered", "initial_tids",
                                      "narrowed_tids", "resumed_tids", "cache_groups")} for row in read(root / "recovery.tsv")]
    budgets = {}
    for row in read(root / "defaults/summary.tsv"):
        total += int(row["comparisons"])
        budgets.setdefault(row["case"], {})[row["variant"]] = {
            k: float(row[k]) for k in ("median_ms", "p90_ms", "cpu_ms", "processes", "equal_batches", "rounds", "faster_in_pairs")}
    if len(budgets) != 10 or any(set(pair) != {"auto", "manual"} for pair in budgets.values()):
        raise ValueError("Incomplete default budget comparison")
    return dict(total=total, budgets=budgets, data=data, groups=groups, maps=maps, parts=parts, detail=per_process(root),
                phases=phases)


def render(root):
    data = json.dumps(archive(root), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return PAGE.replace("@@DATA@@", data.replace("<", r"\u003c"))


PAGE = r'''<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>vcftools-ng · 读取与并发实测</title>
<style>
:root{--ink:#182f37;--soft:#48616c;--rule:#d5e0df;--base:#91a6b6;--now:#04776f;--back:#f3f6f5;--slow:#a1501a}
*{box-sizing:border-box}
body{margin:0;background:var(--back);color:var(--ink);font:15px/1.6 system-ui,"Noto Sans CJK SC",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1130px;margin:auto;padding:34px 28px 40px}
header{display:flex;align-items:center;justify-content:space-between;gap:14px;font-size:13px;font-weight:650;color:var(--soft)}
header b{color:var(--ink);font-size:17px} header span{margin-left:10px;font-weight:500}
h1,h2,h3,p{margin:0} h1{font-size:clamp(28px,3.6vw,43px);margin:22px 0 4px;line-height:1.25;letter-spacing:-.03em}
h2{font-size:21px;line-height:1.3} h3{font-size:15px}
p,.note{color:var(--soft)}.note{font-size:13px}
header a,footer a{color:var(--now);text-decoration:underline;text-underline-offset:4px}
.stats{border-top:1px solid var(--rule);margin:24px 0;display:grid;grid-template-columns:1fr 1fr 1fr}
.stat{padding:16px 18px 0 0} .stat b{display:block;font-size:32px;color:var(--now);line-height:1.35;letter-spacing:-1px}
.stat span{display:block;color:var(--soft);font-size:13px}
section{border:1px solid var(--rule);border-radius:13px;background:white;padding:24px 26px;margin:18px 0}
.tools,.line,.legend,.pick{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
.tools{justify-content:space-between;gap:16px;margin-bottom:10px}
select,button{font:inherit;font-size:14px;cursor:pointer;color:var(--ink);background:#fff;border:1px solid #bdcfce;border-radius:7px;padding:7px 12px}
button[aria-pressed=true]{color:white;background:var(--now);border-color:var(--now)}
button:focus-visible,select:focus-visible{outline:3px solid #f4b53a;outline-offset:2px}
.pick{gap:5px} select{max-width:100%}
.legend{margin-top:18px;font-size:13px;color:var(--soft);gap:18px}
.legend i{display:inline-block;width:12px;height:9px;border-radius:2px;margin-right:6px;background:var(--base)}
.legend i.now{background:var(--now)}
.chart{margin:8px 0 13px}
.row{display:grid;grid-template-columns:181px 1fr 76px;gap:14px;align-items:center;padding:12px 0;border-top:1px solid #e5ebeb}
.row:last-child{border-bottom:1px solid #e5ebeb}
.row .label{font-size:14px;font-weight:550}
.metric{display:grid;grid-template-columns:minmax(0,1fr) 85px;align-items:center;text-align:right;font-size:13px;line-height:1.45}
.track{background:#eff3f3;height:10px;border-radius:2px}
.bar{height:100%;background:var(--base);min-width:1px;border-radius:2px}
.current .bar{background:var(--now)}
.current{font-weight:650}
.ratio{text-align:right;font-size:17px;font-weight:700;color:var(--now)}
.slow{color:var(--slow)}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:34px;margin:18px 0 10px}
.node{margin:8px 0 14px}
.cells{display:grid;grid-template-columns:repeat(24,1fr);gap:3px;margin-top:4px}
.cell{aspect-ratio:1;border-radius:3px;background:#e4ebec}
.cell.busy{background:repeating-linear-gradient(-45deg,#be631e,#be631e 4px,#f0b77d 4px,#f0b77d 7px)}
.grid .line{justify-content:space-between}
.grid b{font-size:19px}
.legend .swatch{border-radius:3px;width:11px;height:11px;display:inline-block;background:var(--now);margin-right:6px}
.tablewrap{overflow-x:auto} table{border-collapse:collapse;width:100%;margin:12px 0;white-space:nowrap}
th,td{text-align:right;padding:8px 9px 8px 4px;border-bottom:1px solid #e3ebea;font-size:14px}
th:first-child,td:first-child{text-align:left}th{font-weight:500;color:var(--soft)}
tr.best{background:#e3f4f0;color:#005c54;font-weight:650}
details{border-top:1px solid var(--rule);padding-top:10px}
summary{cursor:pointer;font-weight:650;color:var(--now);font-size:14px}
details[open] summary{margin-bottom:14px}
summary:focus-visible{outline:3px solid #f4b53a;outline-offset:2px}
.phases{display:grid;grid-template-columns:repeat(3,1fr);gap:21px;margin-top:16px}
.phase{border-top:1px solid var(--rule);padding:12px 0}
.phase .line{justify-content:space-between}.phase b{font-size:19px}
.bank{display:grid;grid-template-columns:repeat(6,1fr);gap:4px;margin:2px 0 7px}
.bank span{display:grid;grid-template-columns:repeat(8,1fr);gap:1px}
.bank i{background:#e3ebed;height:15px;border-radius:1px}
.bank .on{background:var(--now)}.bank.busy .on{background:#426b96}
@media(max-width:780px){.phases{grid-template-columns:1fr;gap:2px}.phase{padding:9px 0}}
footer{color:var(--soft);font-size:13px}
footer p{margin:7px 0}code{font-size:.94em}
@media(max-width:780px){main{padding:22px 15px}section{padding:19px 16px}.grid{grid-template-columns:1fr;gap:10px}.row{grid-template-columns:1fr 63px;gap:5px 8px}.row .label{grid-column:1/3}.stat b{font-size:25px}.stats{gap:7px}.stat{padding:12px 0 0}.stat span{font-size:12px}.stat strong{font-size:13px}header{flex-wrap:wrap;gap:4px}.metric{grid-template-columns:1fr 72px}.ratio{font-size:15px}.tools{gap:12px}button,select{font-size:13px;padding:7px 9px}.line{gap:8px}.cells{gap:2px}.cell{border-radius:2px}}
@media(max-width:480px){.stats{grid-template-columns:1fr 1fr}.stat:last-child{grid-column:1/3;display:flex;align-items:baseline;flex-wrap:wrap;gap:6px}.stat:last-child b{font-size:20px}.stat:last-child span{width:100%}.legend{gap:8px}.tools select{width:100%}.tools .line{width:100%}.pick{gap:4px}button{padding:7px 8px}}
</style></head>
<body><main>
<header><div><b>vcftools-ng</b><span>1.0.0-dev　/　2026-12-26 UTC</span></div><a href="README.zh-CN.md">测试方法与结果表</a></header>
<h1>读取与多进程调度</h1>
<p>双路 AMD EPYC 7A23 · 96 个物理核 · 192 个逻辑 CPU · 412 个样本</p>
<div class="stats" id="stats"></div>
<section>
<div class="tools"><h2>同机交替测试</h2><select aria-label="任务与启动方式" id="scenario"></select></div>
<div class="line"><div class="pick" id="buttons">
<button data-k="median_ms" aria-pressed="true">中位耗时</button>
<button data-k="p90_ms" aria-pressed="false">P90</button>
<button data-k="rows_per_s" aria-pressed="false">吞吐量</button>
<button data-k="cpu_ms" aria-pressed="false">CPU 时间</button></div></div>
<div class="legend"><span><i></i><span id="before"></span></span><span><i class="now"></i>本轮开发版</span><span id="units"></span></div>
<div id="bars" class="chart" aria-live="polite"></div><p id="context" class="note"></p><div id="parts" class="tablewrap"></div>
<details id="latency" hidden><summary>查看每个进程的耗时和预算</summary>
<label for="batch">选择组合　</label><select id="batch"></select>
<div id="jobs" class="tablewrap" aria-live="polite"></div>
<p class="note">按启动顺序排列，每一行从该进程启动计至退出。左右两列与上方图例一致。CPU 数是各轮启动预算的范围。每个进程的中位数独立计算，可能来自不同轮次。</p></details>
</section>
<section>
<div class="tools"><h2>默认并发与手动等分</h2><select id="split" aria-label="输入和进程数"></select></div>
<p id="splitGap" aria-live="polite"></p>
<div class="tablewrap"><table><thead><tr><th>线程设置</th><th>中位 ms</th><th>P90 ms</th><th>合计 CPU 秒</th><th>正好等分</th></tr></thead><tbody id="splitRows"></tbody></table></div>
<p class="note">两种方式均使用本轮程序，不额外安排启动间隔。每个进程的启动预算相同且合计覆盖 96 个不同物理核时判为正好等分。计时保留所有轮次。<a href="defaults/summary.tsv">复测汇总</a></p>
</section>
<section>
<div class="tools"><h2>各进程可用的物理核</h2><div class="line">
<select id="launch" aria-label="线程设置"><option value="manual">手动等分</option><option value="auto">同时默认</option><option value="solo">单独 64 线程</option><option value="pair">64 线程与默认混跑</option><option value="88-fixed">88 线程在先，默认随后</option></select>
<select id="count" aria-label="进程数"><option>8</option><option>4</option><option>2</option></select></div></div>
<p>23 万条 BCF · 每组取整批耗时居中的一轮。同色方格表示同一进程可用的物理核。</p>
<div id="map" class="grid"></div>
<div class="legend"><span><i style="background:#e4ebec"></i>未分配</span><span><i style="background:#bc661e"></i>多进程重叠</span><span>每个方格代表一个物理核</span></div>
<p class="note">图中显示主线程启动时可用的物理核。读取线程可以在这些核内按共享三级缓存分组。共用一个物理核的两个任务也可能分别使用它的两个逻辑 CPU。可用范围重叠不代表同一时刻都在使用该核。没有绑定内存。</p>
</section>
<section id="recovery">
<div class="tools"><h2>其他任务加入与退出</h2>
<select id="peer" aria-label="输入格式和第二条命令的预算"></select></div>
<p>230 万条，跟踪先启动的默认扫描。每根竖条表示一个 CPU，按三级缓存每 8 个一组。显示读取线程可以使用的范围。</p>
<div id="phases" class="phases" aria-live="polite"></div>
<p id="observed" class="note"></p>
<p class="note">第二条命令等待测试样本名单时强制终止。主线程始终保留 96 个 CPU，内存策略保持不变。<a href="recovery.tsv">查看 8 组恢复记录</a></p>
</section>
<section>
<div class="tools"><h2>默认与手动线程复测</h2>
<div class="line"><select id="sweep" aria-label="复测批次"><option value="stability">第一组</option><option value="stability-repeat">第二组</option></select>
<select aria-label="单进程工作负载" id="scan"><option value="bcf">BCF · 23 万条</option><option value="large-bcf">BCF · 230 万条</option><option value="chr1">压缩 VCF · chr1</option><option value="chr3">压缩 VCF · chr3</option></select></div></div>
<p id="gap"></p>
<div class="tablewrap"><table><thead><tr><th>线程</th><th>中位 ms</th><th>P90 ms</th><th>MAD ms</th><th>万条/秒</th></tr></thead><tbody id="table"></tbody></table></div>
<p class="note">每组每档单独运行 11 轮。两次测量独立保留。绿色为中位耗时最低的手动档。MAD 衡量每次耗时与中位数之差的绝对值的中位数。</p>
</section>
<footer>
<p>五项统计包含频率、等位基因计数、位点深度、平均深度和位点缺失。另测四种操作并发。整批耗时从第一个进程启动到最后一个退出，含错峰间隔。文件核对和清理在计时结束后进行。</p>
<p>逐轮数据　<a href="concurrent/batches.tsv">小文件并发</a>　<a href="sustained/batches.tsv">大文件并发</a>　<a href="pressure/batches.tsv">混合压力</a>　<a href="reads/batches.tsv">读取</a>　<a href="stability/batches.tsv">高线程第一组</a>　<a href="stability-repeat/batches.tsv">高线程第二组</a>　<a href="confirm/batches.tsv">短任务复测</a>　<a href="mixed/batches.tsv">四种操作</a>　<a href="placement/components.tsv">分进程耗时</a>　<a href="arrivals/batches.tsv">启动顺序</a>　<a href="siblings/raw.tsv">混跑时的 CPU 分配</a>　<a href="README.zh-CN.md">实测说明</a></p>
</footer></main>
<script>
const db=@@DATA@@;
const el=id=>document.getElementById(id), fmt=(n,d=1)=>n.toLocaleString("zh-CN",{maximumFractionDigits:d,minimumFractionDigits:d});
const metricLabels={median_ms:"整批中位耗时 · 毫秒",p90_ms:"整批 P90 · 毫秒",rows_per_s:"吞吐量 · 万条/秒",cpu_ms:"合计 CPU 时间 · 秒"};
const ratio=(item,k)=>k==="rows_per_s"?item.now[k]/item.before[k]:item.before[k]/item.now[k];
function card(title,value,note){return '<div class="stat"><strong>'+title+'</strong><b>'+value+'</b><span>'+note+'</span></div>'}
function stat(key,title,note){
 const r=db.data[key];
 return card(title,fmt(ratio(r,"median_ms"),2)+'×',note+' · '+fmt(r.before.median_ms,0)+' → '+fmt(r.now.median_ms,0)+'&nbsp;ms');
}
el("stats").innerHTML=stat("reads/large-bcf-auto","230 万条 BCF · 默认","对比上轮")+
 stat("concurrent/bcf-manual-8","23 万条 BCF · 8 × 12 线程","对比读取版")+
 card("输出核对",fmt(db.total,0)+" 份","十二组计时测试 · 全部匹配参考摘要");
let metric="median_ms";
el("scenario").innerHTML=db.groups.map((g,i)=>'<option value="'+i+'">'+g.name+'</option>').join("");
function draw(){
 const g=db.groups[+el("scenario").value], entries=Object.entries(g.labels);
 const max=Math.max(...entries.map(([k])=>Math.max(db.data[k].before[metric],db.data[k].now[metric])));
 const first=entries[0][0], reading=first.startsWith("reads/"), large=first.startsWith("sustained/"), pressure=first.startsWith("pressure/");
 const refinement=first.startsWith("placement/"), siblings=first.startsWith("siblings/");
 el("before").textContent=reading?"上轮开发版":siblings?"原混跑策略":refinement?"未按缓存分组":"仅合入读取优化";
 el("units").textContent=metricLabels[metric]+" · "+(metric==="rows_per_s"?"越高越好":"越低越好");
 function bar(n,current){
   const value=metric==="cpu_ms"?n/1000:metric==="rows_per_s"?n/10000:n;
   return '<div class="metric '+(current?"current":"")+'"><div class="track"><div class="bar" style="width:'+Math.min(100,n/max*100).toFixed(3)+'%"></div></div><span>'+fmt(value,metric==="cpu_ms"?2:1)+'</span></div>';
 }
 el("bars").innerHTML=entries.map(([key,label])=>{
   const r=db.data[key], factor=ratio(r,metric);
   const title="最慢进程耗时中位数 "+fmt(r.before.slowest_ms)+" → "+fmt(r.now.slowest_ms)+" ms";
   return '<div class="row" title="'+title+'"><div class="label">'+label+'</div><div>'+bar(r.before[metric],false)+bar(r.now[metric],true)+'</div><div class="ratio '+(factor<1?"slow":"")+'">'+fmt(factor,2)+'×</div></div>';
 }).join("");
 const count=db.data[first].now.rounds;
 let note=reading?"每组为单进程。对照尚未合入两项读取优化。":
   siblings?"手动任务先启动。"+(first.includes("large-")?"每个进程 230 万条，间隔 120 ms。":"每个进程 23 万条，间隔 28 ms。")+"两版的默认任务都是 48 个逻辑 CPU。本轮在每路分配 24 个，并按共享三级缓存分组。":
   refinement?"两版均支持多进程协调。单任务比较按共享三级缓存分组的效果，混跑时还包含对后加入的默认任务的选核调整。":
   first.startsWith("arrivals/")?(first.includes("-files-")?
     "先启动 230 万条文件，120 ms 后另开 23 万条同格式文件。两条命令之一为手动 64 线程，另一条为默认。":
     "每个进程读取同一份 23 万条文件。手动在先和默认在先两组间隔 28 ms，连续启动和三个任务的组无额外间隔。"):
   first.startsWith("confirm/")?"每个进程处理 23 万条。独立轮换顺序，错峰间隔 36 ms。保留首轮数据，分开呈现。":
   first.startsWith("mixed/")?"依次启动 230 万条 BCF 五项统计、23 万条压缩 VCF 重编码、压缩 VCF 计数和普通 VCF 五项统计。错峰组间隔 90 ms。":
   large?"每个进程处理 230 万条。错峰间隔 180 ms，混合预算组间隔 120 ms。":
   pressure?"先启动手动任务，再连续启动默认任务。每个进程处理 23 万条。":
   "每个进程处理 23 万条。默认错峰间隔 36 ms，手动错峰间隔 18 ms。";
 el("context").textContent=note+" 每组 "+count+" 轮。比值大于 1 表示本轮更好。P90 采用最近秩，3、5、7 轮时等于最慢一轮。";
 const choices=entries.filter(([key])=>db.detail[key]);
 const chosen=el("batch").value;
 el("latency").hidden=choices.length===0;
 el("batch").innerHTML=choices.map(([k,label])=>'<option value="'+k+'">'+label+'</option>').join("");
 if(choices.length){
   el("batch").value=choices.some(([k])=>k===chosen)?chosen:choices[choices.length-1][0];
 }
 drawJobs();
 el("parts").innerHTML="";
 if(refinement){
   let html="<table><thead><tr><th>同时运行</th><th>CPU 数</th><th>中位 ms</th><th>P90 ms</th><th>CPU 秒</th></tr></thead><tbody>";
   for(const [key,label] of entries.filter(([key])=>key.endsWith("-pair"))){
     for(const [job,p] of Object.entries(db.parts[key])){
       const pair=(k,scale=1,digits=1)=>fmt(p.initial[k]/scale,digits)+" → "+fmt(p.candidate[k]/scale,digits);
       const text=label.split(" · ")[0]+(job==="1"?" · 手动":" · 默认");
       html+="<tr><td>"+text+"</td><td>"+pair("effective",1,0)+"</td><td>"+pair("median_ms")+"</td><td>"+pair("p90_ms")+"</td><td>"+pair("cpu_ms",1000,2)+"</td></tr>";
     }
   }
   el("parts").innerHTML=html+'</tbody></table><p class="note">每行依次列出未分组和本轮的结果。两个进程各自计时，中位数可能来自不同轮次。</p>';
 }
}
function drawJobs(){
 const target=el("jobs");
 target.innerHTML="";
 if(el("latency").hidden)return;
 const names={bcf:"BCF",bgzf:"压缩 VCF","large-bcf":"大 BCF","large-bgzf":"大压缩 VCF",counts:"计数",recode:"重编码",plain:"普通 VCF"};
 const rows=Object.entries(db.detail[el("batch").value]);
 const body=rows.map(([num,p])=>{
   const [left,right]=[p.integrated??p.preceding,p.candidate];
   const cpus=o=>o.low===o.high?o.low:o.low+"–"+o.high;
   const pair=(key,scale=1,digits=1)=>fmt(left[key]/scale,digits)+" → "+fmt(right[key]/scale,digits);
   const label=num+" · "+names[p.task]+" · "+(p.threads==="auto"?"默认":p.threads+" 线程");
   const ratio=left.ms/right.ms;
   return '<tr><td>'+label+'</td><td>'+cpus(left)+' → '+cpus(right)+'</td><td>'+pair("ms")+'</td><td>'+pair("p90")+'</td><td>'+pair("cpu",1000,2)+'</td><td class="'+(ratio<1?"slow":"current")+'">'+fmt(ratio,2)+'×</td></tr>';
 }).join("");
 target.innerHTML="<table><thead><tr><th>任务</th><th>CPU 数</th><th>中位 ms</th><th>P90 ms</th><th>CPU 秒</th><th>中位加速比</th></tr></thead><tbody>"+body+"</tbody></table>";
}
function decode(text){
 const result=new Set();
 for(const part of text.split(",")){
   const v=part.split("-").map(Number);
   for(let n=v[0];n<=(v[1]??v[0]);n++)result.add(n%96);
 }
 return result;
}
function drawMap(){
 const mode=el("launch").value, mixed=mode==="88-fixed", refinement=mixed||mode==="solo"||mode==="pair";
 el("count").disabled=refinement;
 el("count").hidden=refinement;
 const entry=db.maps["bcf-"+mode+(refinement?"":"-"+el("count").value)];
 const palette=["#217778","#4365a3","#955782","#967124","#1f9070","#6a56af","#4785a5","#a34b52"];
 el("map").innerHTML=entry.map((d,i)=>{
    const owners=Array.from({length:96},()=>[]);
    d.masks.forEach((m,j)=>decode(m).forEach(c=>owners[c].push(j)));
    let html='<div><div class="line"><h3>'+(i?"本轮开发版":mixed?"原混跑策略":refinement?"未按缓存分组":"仅合入读取优化")+'</h3><b>'+d.cores+' / 96 核</b></div>';
    html+='<div class="note">第 '+d.round+' 轮 · 整批 '+fmt(d.ms)+' ms · 最慢进程 '+fmt(d.slowest)+' ms</div>';
    if(mixed){
      const cores=Array.from(decode(d.masks[1]));
      const n=cores.filter(c=>c<48).length;
      html+='<strong>后加入的默认任务　'+n+' + '+(cores.length-n)+' 个逻辑 CPU</strong>';
    }
    for(let node=0;node<2;node++){
      html+='<div class="node"><span class="note">NUMA '+node+'　物理核 '+48*node+'–'+(48*node+47)+'</span><div class="cells">';
      for(let c=48*node;c<48*node+48;c++){
         const jobs=owners[c], title="物理核 "+c+" · "+(jobs.length?"进程 "+jobs.map(j=>j+1).join(", "):"未分配");
         const style=jobs.length===1?' style="background:'+palette[jobs[0]]+'"':"";
         html+='<span class="cell '+(jobs.length>1?"busy":"")+'" title="'+title+'"'+style+'></span>';
      }
      html+='</div></div>';
    }
    return html+'</div>';
 }).join("");
}
el("peer").innerHTML=db.phases.map((r,i)=>{
 const kind=r.source==="large-bcf"?"BCF":"压缩 VCF";
 const peer=r.peer==="auto"?"另一默认任务":"手动 "+r.peer+" 线程";
 return '<option value="'+i+'">'+kind+" · "+peer+"</option>";
}).join("");
function drawRecovery(){
 const r=db.phases[+el("peer").value];
 const items=[["启动时",r.startup],["第二条命令加入",r.narrowed],["第二条命令退出",r.recovered]];
 el("phases").innerHTML=items.map(([label,ranges],i)=>{
    const cpus=decode(ranges);
    let html='<div class="phase"><div class="line"><strong>'+label+'</strong><b>'+cpus.size+' CPU</b></div>';
    for(let node=0;node<2;node++){
       html+='<span class="note">NUMA '+node+'</span><div class="bank'+(i===1?' busy':'')+'">';
       for(let g=node*6;g<node*6+6;g++){
         html+='<span title="CPU '+8*g+'–'+(8*g+7)+'">';
         for(let cpu=8*g;cpu<8*g+8;cpu++)html+='<i class="'+(cpus.has(cpu)?'on':'')+'"></i>';
         html+='</span>';
       }
       html+='</div>';
    }
    return html+'</div>';
 }).join("");
 el("observed").textContent="启动时采样到 "+r.initial_tids+" 个读取线程，覆盖 "+r.cache_groups+" 个缓存组。第二条命令加入后，观察到其中 "+r.narrowed_tids+" 个线程转入共同的 CPU 范围。它退出后，已确认至少 "+r.resumed_tids+" 个相同线程回到原组，所有缓存组恢复可用。";
}
el("split").innerHTML=Object.keys(db.budgets).sort((a,b)=>{
 const order=k=>(k.startsWith("large-")?100:0)+2*db.budgets[k].auto.processes+Number(k.includes("bgzf"));
 return order(a)-order(b);
}).map(k=>{
 const size=k.startsWith("large-")?"230 万条":"23 万条";
 const kind=k.includes("bgzf")?"压缩 VCF":"BCF";
 return '<option value="'+k+'">'+size+' · '+kind+' · '+db.budgets[k].auto.processes+' 进程</option>';
}).join("");
function drawSplit(){
 const {auto,manual}=db.budgets[el("split").value], width=96/manual.processes;
 const diff=(auto.median_ms/manual.median_ms-1)*100;
 const gap=Math.abs(diff)<.005?"相同":(diff<0?"快 ":"慢 ")+fmt(Math.abs(diff),2)+"%";
 el("splitGap").textContent="每种方式各测 "+auto.rounds+" 轮。整批中位耗时与每个进程手动指定 "+width+" 线程相比，默认设置"+gap+"。在同轮相邻两批中，默认设置有 "+auto.faster_in_pairs+" 轮更快。";
 el("splitRows").innerHTML=[["默认",auto],["手动 "+width,manual]].map(([label,r])=>
   '<tr'+(r.median_ms===Math.min(auto.median_ms,manual.median_ms)?' class="best"':"")+'><td>'+label+'</td><td>'+fmt(r.median_ms)+'</td><td>'+fmt(r.p90_ms)+'</td><td>'+fmt(r.cpu_ms/1000,2)+'</td><td>'+r.equal_batches+' / '+r.rounds+'</td></tr>').join("");
}
function stability(){
 const rows=["auto",48,64,96,128,192].map(n=>[n,db.data[el("sweep").value+"/"+el("scan").value+"-"+n].now]);
 const best=rows.slice(1).sort((a,b)=>a[1].median_ms-b[1].median_ms)[0], other=rows[0][1];
 const diff=(other.median_ms/best[1].median_ms-1)*100;
 el("gap").textContent="默认中位耗时 "+fmt(other.median_ms)+" ms，相对最快手动档 "+best[0]+" 线程"+(diff<0?"缩短 ":"增加 ")+fmt(Math.abs(diff))+"%。";
 el("table").innerHTML=rows.map(([n,r])=>'<tr'+(n===best[0]?' class="best"':"")+'><td>'+(n==="auto"?"默认":n)+'</td><td>'+fmt(r.median_ms)+'</td><td>'+fmt(r.p90_ms)+'</td><td>'+fmt(r.mad_ms)+'</td><td>'+fmt(r.rows_per_s/10000)+'</td></tr>').join("");
}
const buttons=document.querySelectorAll("button[data-k]");
for(const b of buttons)b.addEventListener("click",()=>{
 metric=b.dataset.k;
 for(const other of buttons)other.setAttribute("aria-pressed",other===b?"true":"false");
 draw();
});
el("scenario").addEventListener("change",draw);
el("batch").addEventListener("change",drawJobs);
for(const name of ["count","launch"])el(name).addEventListener("change",drawMap);
for(const id of ["sweep","scan"])el(id).addEventListener("change",stability);
el("peer").addEventListener("change",drawRecovery);
el("split").addEventListener("change",drawSplit);
draw();drawMap();drawRecovery();drawSplit();stability();
</script></body></html>
'''


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    (args.root / "report.html").write_text(render(args.root))
