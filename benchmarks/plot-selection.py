#!/usr/bin/env python3
"""Build a standalone Chinese report from run-selection.py's two TSV files."""
import argparse
import csv
import math
from pathlib import Path
from statistics import median

FORMATS = {"gzvcf": "BGZF 压缩 VCF", "vcf": "普通 VCF"}
CASES = {"position": "位点筛选", "samples": "样本筛选与位点统计", "hwe": "MAC 与 HWE 筛选"}
VERSIONS = {"control": "对照版", "candidate": "候选版"}


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            fmt, case, n = row["format"], row["case"], int(row["threads"])
            if fmt not in FORMATS or case not in CASES or n < 1 or row["cmp"] != "PASS":
                raise ValueError(f"Unrecognized or unverified row in {path.name}")
            yield (fmt, case, n), row


def load(directory):
    """Join every recorded pair exactly once. TSV times are rounded to 1 µs."""
    raw, groups = {}, {}
    for key, row in read_rows(directory / "raw.tsv"):
        runs = raw.setdefault(key, {})
        run = (row["variant"], int(row["round"]))
        wall = float(row["wall_s"])
        if run in runs or not math.isfinite(wall) or wall <= 0:
            raise ValueError(f"Invalid or duplicate timing for {key}")
        runs[run] = wall
        group = groups.setdefault(key[:2], {"rows": [], "counts": set(), "pairs": 0, "checks": 0})
        counts = tuple(int(row[k]) for k in ("total", "kept", "files"))
        if not 0 <= counts[1] <= counts[0] or counts[2] < 1:
            raise ValueError(f"Invalid counts for {key}")
        group["counts"].add(counts)
        group["checks"] += counts[2]

    for key, row in read_rows(directory / "summary.tsv"):
        runs = raw.pop(key, None)
        rounds = int(row["rounds"])
        if not runs or rounds < 1 or len(runs) != 2 * rounds:
            raise ValueError(f"Missing or duplicate measurements for {key}")
        values = []
        for variant in VERSIONS:
            samples = [runs[(variant, i)] for i in range(1, rounds + 1)]
            mid = float(row[variant + "_median_s"])
            if not math.isclose(median(samples), mid, abs_tol=1.1e-6) or mid <= 0:
                raise ValueError(f"Inconsistent median for {key}")
            values.append((mid, samples))
        a, b = (v[0] for v in values)
        speed = float(row["speedup"])
        # The runner uses full precision for the ratio and prints four decimals.
        if not math.isclose(a / b, speed, abs_tol=5.1e-5 + 1e-6 * (1 + a / b) / b):
            raise ValueError(f"Inconsistent speedup for {key}")
        group = groups[key[:2]]
        if len(group["counts"]) != 1:
            raise ValueError(f"Inconsistent site or file counts for {key}")
        group["pairs"] += rounds
        group["rows"].append((key[2], speed, values))
    if not groups or raw:
        raise ValueError("Empty or incomplete benchmark results")
    return groups


def seconds(s):
    return f"{s:.3f}" if s >= 0.01 else f"{s:.6f}"


def panel(group, title):
    rows = sorted(group["rows"])
    total, kept, _ = next(iter(group["counts"]))
    peak = max(max(samples) for _, _, values in rows for _, samples in values)
    unit = 10 ** math.floor(math.log10(peak / 4))
    step = math.ceil(peak / unit) * unit / 4
    scale = 4 * step
    ticks = "".join(f"<span>{i*step:g}</span>" for i in range(5))
    bars, detail = [], []
    for n, speed, values in rows:
        rounds = len(values[0][1])
        change = 100 * (values[1][0] / values[0][0] - 1)
        tone = "slow" if change > 0 else "fast"
        note = "耗时增加" if change > 0 else "耗时减少"
        note = f"{note} {abs(change):.1f}%" if abs(change) >= 0.05 else "耗时差异小于 0.1%"
        chart = []
        for (variant, name), (mid, samples) in zip(VERSIONS.items(), values):
            low, high = min(samples), max(samples)
            spread = f"{seconds(low)} – {seconds(high)}" if rounds > 1 else "单次测量"
            chart.append(f"""
              <div class="row {variant}">
                <span>{name}</span>
                <div class="track" aria-hidden="true">
                  <div class="bar" style="width:{100*mid/scale:.5f}%"></div>
                  <div class="range" style="left:{100*low/scale:.5f}%;width:{100*(high-low)/scale:.5f}%"></div>
                </div>
                <div class="time"><strong>{seconds(mid)} 秒</strong><small>{spread}</small></div>
              </div>""")
        bars.append(f"""
          <section>
            <div class="head"><h3>{n} 线程 <small>每版 {rounds} 轮</small></h3>
              <div class="delta {tone}"><span>{note}</span> <b>加速比 {speed:.2f}×</b></div>
            </div>
            {''.join(chart)}
          </section>""")
        for i, (a, b) in enumerate(zip(values[0][1], values[1][1]), 1):
            detail.append(f"<tr><th scope='row'>{n}</th><td>{i}</td><td>{a:.6f}</td><td>{b:.6f}</td></tr>")
    return f"""
      <article>
        <h2>{title}</h2>
        <p class="facts">读取 {total:,} 个位点，保留 {kept:,} 个<span> · </span>
          {group['pairs']:,} 对运行，{group['checks']:,} 次文件比对通过</p>
        <div class="annotation">横条表示耗时中位数（秒），短线表示各轮耗时范围。耗时越短越好。</div>
        <div class="row axis" aria-hidden="true"><span>秒</span><div>{ticks}</div><span>中位数 / 范围</span></div>
        {''.join(bars)}
        <details>
          <summary>查看每轮耗时（秒）</summary>
          <table><thead><tr><th>线程</th><th>轮次</th><th>对照版</th><th>候选版</th></tr></thead>
          <tbody>{''.join(detail)}</tbody></table>
        </details>
      </article>"""


PAGE = """<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>vcftools-ng · 筛选与重编码耗时</title>
<style>
:root {color-scheme:light dark; --bg:#f4f6f8; --paper:#fff; --ink:#162639; --muted:#516173;
  --rule:#d9e0e6; --track:#edf1f5; --control:#5c7399; --candidate:#01857c;
  --fast:#007064; --slow:#ac341f}
@media(prefers-color-scheme:dark){
  :root {--bg:#10171f; --paper:#18232f; --ink:#f1f5f9; --muted:#b7c5d5; --rule:#364655;
    --track:#2c3c4e; --control:#9bb9e9; --candidate:#55d4c3; --fast:#73ddc6; --slow:#ffaca0}}
* {box-sizing:border-box}
body {margin:0; color:var(--ink); background:var(--bg); font:15px/1.55 system-ui,"Noto Sans CJK SC",sans-serif;
  font-variant-numeric:tabular-nums}
main {max-width:980px; margin:auto; padding:clamp(18px,4vw,44px) clamp(10px,3vw,28px)}
h1,h2,h3,p {margin:0}
h1 {font-size:clamp(25px,4vw,34px); letter-spacing:.01em; margin:4px 0}
h2 {font-size:clamp(17px,3vw,22px)}
h3 {font-size:17px}
small,footer,.facts,.annotation,.axis,header p {color:var(--muted); font-weight:400; font-size:14px}
.brand {font-size:13px; font-weight:700; letter-spacing:.08em; color:var(--fast)}
header {display:flex; align-items:center; justify-content:space-between; gap:16px; flex-wrap:wrap}
label {color:var(--muted); font-size:13px; min-width:0}
select {display:block; font:inherit; font-size:16px; color:var(--ink); background:var(--paper);
  border:1px solid var(--muted); padding:8px; border-radius:7px; min-height:44px; margin-top:5px; max-width:100%}
article {margin:22px 0 15px; padding:clamp(12px,3.2vw,32px); background:var(--paper);
  border-radius:14px; border:1px solid var(--rule)}
.facts {margin:4px 0 18px}
.annotation {padding-top:15px; border-top:1px solid var(--rule)}
.row {display:grid; grid-template-columns:58px minmax(0,1fr) 144px; align-items:center; column-gap:16px}
.row>:last-child {text-align:right}
.axis {margin-top:9px; font-size:12px}
.axis div {display:grid; grid-template-columns:repeat(4,1fr) 0}
.axis div span {justify-self:start; transform:translateX(-50%)}
.axis div span:first-child {transform:none}
.axis div span:last-child {transform:translateX(-100%)}
section {padding:16px 0; border-bottom:1px solid var(--rule)}
.head,h3,.delta {display:flex; gap:10px; align-items:baseline; flex-wrap:wrap}
.head {justify-content:space-between; margin-bottom:6px}
.fast {color:var(--fast)}
.slow {color:var(--slow)}
.delta b {font-size:17px}
.control {--fill:var(--control)}
.candidate {--fill:var(--candidate); margin-top:6px}
.track {position:relative; background:var(--track); height:16px; margin-bottom:6px}
.bar {background:var(--fill); height:100%}
.range {position:absolute; top:calc(100% + 4px); height:2px; background:var(--ink)}
.range::before,.range::after {content:""; position:absolute; top:-2px; width:1px; height:6px; background:inherit}
.range::after {right:0}
.time {line-height:1.4}
.time small {display:block; font-size:12px}
summary {font-weight:600; padding-top:16px; min-height:44px}
table {width:100%; border-collapse:collapse; margin-top:10px; font-size:14px}
td,th {text-align:right; border-bottom:1px solid var(--rule); padding:6px 2px}
th:first-child {text-align:left}
footer {font-size:13px}
@media(max-width:730px){
  label,select {width:100%}
  .row {grid-template-columns:49px minmax(0,1fr) 120px; column-gap:10px; font-size:14px}
  .axis {font-size:12px}
  .facts,.annotation {font-size:13px}
  .delta span {font-size:13px}}
@media(max-width:520px){
  .row {grid-template-columns:1fr auto; row-gap:3px}
  .track {grid-row:2; grid-column:1/-1; height:13px; margin-bottom:10px}
  .time {display:flex; align-items:baseline; gap:7px}
  .time small {font-size:11px}
  .axis {display:block}
  .axis>span {display:none}
  h3,.delta b {font-size:15px}
  .head {gap:2px 8px}
  .delta {width:100%; justify-content:space-between}
  .facts span {display:block; font-size:0}
  table {font-size:12px}}
</style></head><body>
<main>
<header>
  <div><div class="brand">vcftools-ng　/　性能基准</div>
    <h1>筛选与重编码耗时</h1><p>@@TOTALS@@</p></div>
  <label hidden id="picker">输入格式与任务<select id="job" aria-controls="results">@@OPTIONS@@</select></label>
</header>
<div id="results" aria-live="polite">@@PANELS@@</div>
<footer>加速比为对照版耗时中位数除以候选版耗时中位数，大于 1 表示候选版更快。
每对运行使用相同的任务和线程数，对照版和候选版各执行一次。两个版本的所有输出文件都与对应的参考文件逐字节比对。</footer>
</main>
<script>
const picker = document.getElementById("job");
const panels = document.querySelectorAll("#results article");
function displayJob() {
  panels.forEach((panel, i) => {panel.hidden = i !== picker.selectedIndex;});
}
picker.addEventListener("change", displayJob);
displayJob();
document.getElementById("picker").hidden = panels.length < 2;
</script></body></html>
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path)
    directory = parser.parse_args().results_dir
    groups = load(directory)
    options, panels = [], []
    for (fmt, case), group in groups.items():
        title = f"{FORMATS[fmt]} · {CASES[case]}"
        short = title.replace("BGZF 压缩 VCF", "BGZF")
        options.append(f"<option>{short}</option>")
        panels.append(panel(group, title))
    pairs = sum(g["pairs"] for g in groups.values())
    checks = sum(g["checks"] for g in groups.values())
    totals = f"{len(groups)} 项任务 · {pairs:,} 对运行 · {checks:,} 次逐字节比对全部通过"
    html = PAGE.replace("@@TOTALS@@", totals).replace("@@OPTIONS@@", "".join(options))
    html = html.replace("@@PANELS@@", "".join(panels))
    output = "\n".join(line.rstrip() for line in html.splitlines()) + "\n"
    (directory / "report.html").write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
