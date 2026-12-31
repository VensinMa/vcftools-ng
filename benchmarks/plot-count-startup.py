#!/usr/bin/env python3
"""Create an offline HTML dashboard from the final EPYC validation."""
import argparse
import csv
from html import escape
import json
from pathlib import Path

TITLES = dict(plain="普通 VCF", indexed="BGZF 有索引", unindexed="BGZF 无索引", bcf="BCF")
BUDGETS = ("auto", "96", "128", "192")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(seconds):
    return f"{float(seconds):.3f}"


def change(row, base):
    delta = (float(row["median_s"]) / float(base["median_s"]) - 1) * 100
    return f'<td class="{"warn" if delta > 5 else "normal"}">{delta:+.2f}%</td>'


def matrix(folder):
    timed = read(folder / "summary.tsv")
    result = []
    for scenario, label in TITLES.items():
        group = {r["requested"]: r for r in timed if r["scenario"] == scenario and r["build"] == "dev"}
        auto = group["auto"]
        best = group[auto["best_manual"]]
        cells = "".join(f'<td>{number(group[t]["median_s"])}</td>' for t in BUDGETS)
        result.append(f'<tr><th scope="row">{label}</th><td>{auto["effective"]}</td>{cells}'
                      f'{change(auto, group["96"])}{change(auto, group[auto["effective"]])}'
                      f'<td>{best["requested"]}</td>{change(auto, best)}</tr>')
    return "".join(result)


def recodes(root):
    body = []
    for size, text in (("full", "1,123 万"), ("medium", "230 万")):
        folder = root / ("recode-" + size)
        if not folder.exists():
            continue
        summary = read(folder / "summary.tsv")
        for task, output in (("recode", "普通 VCF"), ("compressed", "压缩 VCF")):
            for scenario, name in TITLES.items():
                sample = {r["requested"]: r for r in summary if r["task"] == task and r["scenario"] == scenario}
                a, b = sample["auto"], sample["96"]
                body.append(f'<tr><th scope="row">{text} · {name}</th><td>{output}</td>'
                            f'<td>{a["runs"]}</td><td>{number(a["median_s"])}</td>'
                            f'<td>{number(b["median_s"])}</td>{change(a, b)}</tr>')
    return "".join(body)


def chart(root, scenario, budget):
    labels = {"previous": "改动前", "candidate": "当前版"}
    subset = [r for r in read(root / "startup-runs.tsv")
              if r["scenario"] == scenario and int(r["repeat"]) and
              (budget == "pooled" or r["requested"] == budget)]
    summary = [r for r in read(root / "startup-summary.tsv")
               if r["scenario"] == scenario and r["requested"] == budget]
    counts, dots = [], []
    limit = max(1.6, max(float(r["wall_s"]) for r in subset))
    low = min(1.05, min(float(r["wall_s"]) for r in subset))
    n = max(int(r["repeat"]) for r in subset)
    x = lambda i: 54 + 864 * (i - 1) / (n - 1)
    y = lambda t: 224 - (t - low) * 201 / (limit - low)
    for t, text in ((low, f"{low:.2f}"), (limit, f"{limit:.2f}"), (1.30, "1.30")):
        style = "mark" if t == 1.3 else "axis"
        dots.append(f'<path d="M48 {y(t):.2f}H928" class="{style}"/>'
                    f'<text x="1" y="{y(t)+5:.2f}">{text}</text>')
    for rep in (1, *range(8, n+1, 8)):
        dots.append(f'<text x="{x(rep):.2f}" y="247" text-anchor="middle">{rep}</text>')
    for r in subset:
        t, rep, name = float(r["wall_s"]), int(r["repeat"]), r["build"]
        dx = -3 if name == "previous" else 3
        thread = "默认" if r["requested"] == "auto" else "手动 192"
        detail = f'{labels[name]} · 第 {rep} 轮 · {thread} · {t:.4f} 秒'
        dots.append(f'<circle cx="{x(rep)+dx:.2f}" cy="{y(t):.2f}" class="{name}" r="3.7">'
                    f'<title>{detail}</title></circle>')
    for s in summary:
        name = s["build"]
        counts.append(f'<tr><th scope="row" class="{name}">● {labels[name]}</th><td>{s["n"]}</td>'
                      f'<td>{number(s["median_s"])}</td><td>{number(s["p90_s"])}</td>'
                      f'<td>{number(s["max_s"])}</td><td>{s["above_1300_ms"]}</td></tr>')
    return ('<div class="scroll"><svg viewBox="0 0 944 256" role="img" '
            'aria-label="横轴为轮次，纵轴为秒。橙灰色为改动前，青色为当前版。">'
            + "".join(dots) + '</svg></div><div class="scroll"><table><thead><tr>'
            '<th>程序</th><th>次数</th><th>中位</th><th>P90</th><th>最长</th><th>超过 1.30 秒</th>'
            '</tr></thead><tbody>' + "".join(counts) + '</tbody></table></div>')


def render(root):
    build = json.loads((root / "build.json").read_text())
    charts = []
    for scenario in ("indexed", "unindexed"):
        for key in ("pooled", "auto", "192"):
            state = "" if not charts else " hidden"
            charts.append(f'<div id="{scenario}-{key}" class="panel"{state}>{chart(root,scenario,key)}</div>')
    menus = []
    for key, label in (("counts-high-full", "1,123 万条 · 高线程复测"),
                       ("counts-full", "1,123 万条 · 全部档位"),
                       ("counts-medium", "230 万条"), ("counts-small", "23 万条")):
        menus.append(f'<option value="{key}">{label}</option>')
    tables = "".join(f'<tbody class="grid" id="{key}"{"" if i == 0 else " hidden"}>'
                     + matrix(root / key) + "</tbody>" for i, key in enumerate(
                         ("counts-high-full", "counts-full", "counts-medium", "counts-small")))
    names = {"OLD": build["previous"]["binary"][:8], "NEW": build["package"]["binary"][:8],
             "VERSION": escape(build["version"]), "CHARTS": "".join(charts),
             "MENUS": "".join(menus), "RECODE": recodes(root), "TABLES": tables}
    names["CHECKS"] = "".join(
        f'<tr><th scope="row">All.{escape(r["dataset"].upper())}.vcf.gz</th>'
        f'<td>{int(r["samples"])}</td><td>{int(r["records"]):,}</td><td>{int(r["threads"])}</td>'
        f'<td>{escape(r["cmp"])}</td></tr>' for r in read(root / "cultivar-counts.tsv"))
    html = TEMPLATE
    for key, value in names.items():
        html = html.replace("@" + key + "@", value)
    return html


TEMPLATE = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>vcftools-ng · 开发版计数复核</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#223548;background:#f3f6f8;font:16px/1.61 system-ui,sans-serif}
main{max-width:1160px;margin:auto;padding:28px 24px 64px}
header{font-size:14px;color:#236967;letter-spacing:.04em;font-weight:650}
h1,h2{font-weight:720;line-height:1.3;margin:12px 0 8px}
h1{font-size:clamp(26px,4vw,38px)}h2{font-size:22px}
p{max-width:950px;margin:9px 0;color:#506175}
section{border:1px solid #d7e1e6;border-radius:16px;background:white;margin-top:22px;padding:14px 24px 23px}
label{display:inline-block;margin:6px 16px 4px 0;font-weight:600}
select{color:#12444c;background:#f6faf9;border:1px solid #9bb8bd;border-radius:7px;font:inherit;
padding:6px;max-width:100%;font-weight:500}
select:focus{outline:3px solid #70c0ac}svg{display:block;min-width:650px;width:100%;margin:8px auto}
text{font-size:14px;fill:#5d6f7d}.axis{stroke:#cdd8df}.mark{stroke:#976023;stroke-dasharray:6 3}
.candidate,.normal{color:#007566;fill:#007566}.previous{color:#955636;fill:#ae6d48}
circle{opacity:.75}circle:hover{opacity:1;stroke:#25344c;stroke-width:1.2}
.scroll{overflow-x:auto;margin-top:10px}table{border-collapse:collapse;width:100%;font-size:15px;
font-variant-numeric:tabular-nums;white-space:nowrap}
th,td{padding:9px 11px;border-bottom:1px solid #ebeff1;text-align:right}
thead th{background:#edf3f6;font-size:14px}th:first-child{text-align:left}
.warn{color:#9b4417;background:#fff3e5}small{font-size:14px;color:#506175}
@media(max-width:620px){main{padding:18px 10px}section{padding:10px 12px}label{display:block}body{font-size:15px}}
</style>
<main>
<header>vcftools-ng　@VERSION@　/　双路 AMD EPYC 7A23　/　96 核 192 线程</header>
<h1>全量计数与高线程耗时复核</h1>
<p>412 个样本，完整数据含 11,230,392 条记录。计时包括启动和写入内存文件系统。
每次输出均在计时后与对应的 VCFtools 0.1.17 参考结果逐字节核对。以下耗时单位为秒。</p>
<section><h2>高线程下，哪些轮次变慢了</h2>
<p>改动前 @OLD@，当前版 @NEW@。完整 BGZF 文件的两种读取方式各跑 48 轮。
每轮按轮换顺序测试两个程序的默认模式和手动 192 线程，每点为一次完整命令。虚线标出 1.30 秒。</p>
<label>输入 <select id="scenario"><option value="indexed">BGZF 有索引</option><option value="unindexed">BGZF 无索引</option></select></label>
<label>命令 <select id="budget"><option value="pooled">两档合计</option><option value="auto">默认</option><option value="192">手动 192</option></select></label>
<div aria-live="polite">@CHARTS@</div>
<small>横轴为轮次。P90 表示 90% 的运行在该耗时内完成。1.30 秒只用于观察这份文件中的慢轮，分档比较仍以 5% 为观察线。</small></section>
<section><h2>默认与手动线程的计数耗时</h2>
<p>默认预算由程序决定。变化为正表示默认比所选对照耗时更长。超过 5% 的项目用橙色标出。最快档只从本批次实际测过的手动档中选取。</p>
<label>数据规模 <select id="batch">@MENUS@</select></label>
<div class="scroll"><table><thead><tr><th>输入</th><th>默认预算</th><th>默认</th><th>96</th><th>128</th><th>192</th>
<th>比 96</th><th>比同预算</th><th>最快档</th><th>比最快</th></tr></thead>@TABLES@</table></div>
<small>全量高线程复测每档 31 轮。表内均为中位耗时，预热轮不计。手动指定线程数时程序仍会根据数据量限制各阶段的工作线程。</small></section>
<section><h2>重编码输出复核</h2>
<p>当前版应用同一组过滤条件。普通 VCF 直接核对，压缩 VCF 解压后核对并比较两版的压缩文件摘要。
单轮只检验输出和调度，耗时差异仍需结合主测试版的多轮数据判断。</p>
<div class="scroll"><table><thead><tr><th>记录规模与输入</th><th>输出</th><th>每档轮数</th><th>默认</th><th>手动 96</th><th>比 96</th></tr></thead><tbody>@RECODE@</tbody></table></div></section>
<section><h2>额外数据一致性核对</h2>
<p>两个 157 样本文件各运行一次全文件计数，和已保存的 VCFtools 0.1.17 输出逐字节比较。只核对内容，排除在以上性能数据之外。</p>
<div class="scroll"><table><thead><tr><th>文件</th><th>样本数</th><th>位点数</th><th>线程上限</th><th>核对结果</th></tr></thead>
<tbody>@CHECKS@</tbody></table></div></section>
</main><script>
function sync(){
 const val = id => document.getElementById(id).value;
 for(const el of document.querySelectorAll(".panel")) el.hidden=el.id!==val("scenario")+"-"+val("budget");
 for(const el of document.querySelectorAll(".grid")) el.hidden=el.id!==val("batch");
}
for(const select of document.querySelectorAll("select")) select.addEventListener("change",sync);
sync();
</script></html>
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    path = parser.parse_args().folder
    (path / "report.html").write_text(render(path))
