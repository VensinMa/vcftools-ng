#!/usr/bin/env python3
"""Build an offline comparison of CPU budgets from verified EPYC thread sweeps."""
import argparse
import html
import runpy
from collections import defaultdict
from pathlib import Path
from statistics import median

BENCH = runpy.run_path(str(Path(__file__).with_name("run-thread-stability.py")))
SIZES = {"full": "1,123 万", "medium": "230 万", "small": "23 万"}
TASKS = {"recode": "过滤 → 普通 VCF", "counts": "等位基因计数", "compressed": "过滤 → BGZF"}
FORMATS = {"plain": "普通 VCF", "indexed": "BGZF + TBI", "unindexed": "BGZF 初始无索引",
           "bcf": "BCF"}
HISTORY = {"plain": "plain_vcf", "indexed": "bgzf_tbi", "unindexed": "bgzf_auto_csi", "bcf": "bcf"}
esc = html.escape


def key(row):
    return tuple(row[k] for k in ("size", "task", "scenario", "build"))


def read_groups(root):
    for manifest in sorted(root.glob("*/manifest.json")):
        directory = manifest.parent
        if directory.name == "multistat":
            continue
        BENCH["summarize"](directory)
        groups = defaultdict(dict)
        pairs = defaultdict(list)
        for row in BENCH["tsv"](directory / "summary.tsv"):
            groups[key(row)][row["requested"]] = row
        for row in BENCH["tsv"](directory / "runs.tsv"):
            if row["repeat"] == "0":
                continue
            entry = groups[key(row)][row["requested"]]
            entry.setdefault("min_readers", row["min_readers"])
            entry.setdefault("compressors", set()).add(f"{row['deflate']} / {row['writer']}")
            entry.setdefault("durations", []).append(float(row["wall_s"]))
        for pair in BENCH["tsv"](directory / "pairs.tsv"):
            pairs[key(pair)].append(pair)
        for k, data in groups.items():
            yield k, directory.name, data, pairs[k]


def label(k, name):
    size, task, scenario, build = k
    version = "开发版" if build == "dev" else build
    return f"{SIZES[size]} · {TASKS[task]} · {FORMATS[scenario]} · {version} · {name}"


def pct(n):
    return f"{float(n):+.2f}%"


def seconds(t):
    return f"{float(t):.4f}"


def matched_change(pair):
    return 100 * (float(pair["auto_s"]) / float(pair["matching_s"]) - 1)


def speed_curve(data):
    """Use actual CPU counts on the horizontal axis, including on dense sweeps."""
    manual = sorted((int(n), row) for n, row in data.items() if n != "auto")
    if len(manual) < 6:
        return ""
    lo, hi = manual[0][0], manual[-1][0]
    peak = max(int(row["sites_per_s"]) for row in data.values())

    def height(rate):
        return 217 - 187 * rate / peak

    grid, marks, line = [], [], []
    last_label = -100
    for frac in (0, .25, .50, .75, 1):
        y = height(frac * peak)
        grid.append(f'<path d="M96 {y:.1f} H1016" stroke="#dde6ec"/>'
                    f'<text x="86" y="{y+5:.1f}" text-anchor="end">{frac*peak:,.0f}</text>')
    for n, row in manual:
        x = 96 + 920 * (n - lo) / (hi - lo)
        speed = int(row["sites_per_s"])
        y = height(speed)
        if n == hi or (x - last_label >= 53 and x < 963):
            grid.append(f'<text x="{x:.1f}" y="240" text-anchor="middle">{n}</text>')
            last_label = x
        line.append(f"{x:.1f},{y:.1f}")
        note = f'{n} 线程 · {seconds(row["median_s"])} 秒 · 每秒 {speed:,} 条'
        warn = False
        if row["best_lower"] != "-":
            note += f' · 较 {row["best_lower"]} 线程耗时 {pct(row["vs_lower_pct"])}'
            warn = float(row["vs_lower_pct"]) > 5
        color = "#b74e0c" if warn else "#185f9b"
        marks.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{5 if warn else 4}" '
                     f'fill="{color}" stroke="white" data-note="{esc(note)}">'
                     f'<title>{esc(note)}</title></circle>')
    auto = height(int(data["auto"]["sites_per_s"]))
    return f"""<figure>
<figcaption>每秒输入记录数与手动线程数　<span>绿虚线为默认吞吐，橙点表示耗时比更低档最快值增加超过 5%。</span></figcaption>
<div class="scroll"><svg viewBox="0 0 1040 253" role="img" aria-label="吞吐随线程数的变化，详细数值见下表">
{''.join(grid)}<path d="M96 {auto:.1f} H1016" stroke="#117764" stroke-width="2" stroke-dasharray="7 5"/>
<polyline points="{' '.join(line)}" fill="none" stroke="#185f9b" stroke-width="2"/>
{''.join(marks)}</svg></div>
<output>移到或点按数据点查看耗时。连线仅连接实测档位。</output></figure>"""


def make_table(data):
    peak = max(int(r["sites_per_s"]) for r in data.values())
    result = []
    for n, r in data.items():
        speed = int(r["sites_per_s"])
        change = "—" if r["vs_lower_pct"] == "-" else pct(r["vs_lower_pct"])
        baseline = "—" if r["best_lower"] == "-" else r["best_lower"]
        bad = r["check"] == "review"
        group = "auto" if n == "auto" else "manual"
        readers = r["readers"] if r["min_readers"] == "-" else f'{r["min_readers"]} (≤{r["readers"]})'
        compressors = ", ".join(sorted(r["compressors"]))
        result.append(f"""<tr class="{group}">
<td>{"默认" if n == "auto" else n}</td><td>{r["effective"]}</td>
<td>{esc(readers)} / {esc(r["compute"])}</td><td>{esc(compressors)}</td><td>{esc(r["shards"])}</td>
<td class="meter"><div><i style="width:{speed*100/peak:.3f}%"></i></div>{speed:,}</td>
<td><strong>{seconds(r["median_s"])}</strong></td>
<td>{seconds(r["min_s"])} – {seconds(r["max_s"])}</td><td>{r["runs"]}</td>
<td>{baseline}</td><td class="{'review' if bad else ''}">{change}{' *' if bad else ''}</td>
</tr>""")
    return """<div class="scroll"><table>
<thead><tr><th>参数</th><th>预算</th><th>读取 / 计算</th><th>压缩 / 独立写入</th><th>分片</th>
<th>每秒输入记录数</th><th>中位秒数</th><th>最短 – 最长（秒）</th><th>轮数</th>
<th>对照档</th><th>耗时变化</th></tr></thead><tbody>""" + "".join(result) + "</tbody></table></div>"


def variability_table(data):
    cells = []
    for budget, row in data.items():
        values = sorted(row["durations"])
        n = len(values)
        if n < 2:
            continue
        mid = median(values)
        slow = sum(v > 1.05 * mid for v in values)
        p90 = seconds(values[(9 * n - 1) // 10]) if n >= 10 else "—"
        cells.append(f"""<tr><td>{'默认' if budget=='auto' else budget}</td><td>{n}</td>
<td>{seconds(mid)}</td><td>{p90}</td><td>{seconds(values[-1])}</td>
<td>{float(row["mad_pct"]):.2f}%</td><td>{slow}/{n}</td></tr>""")
    if not cells:
        return ""
    return """<details><summary>查看各档内部的波动与慢轮次</summary>
<p>时间单位为秒。至少 10 轮时列出 P90，取从小到大达到 90% 的首个实测值。
相对 MAD 为各轮耗时与本档中位数的绝对差的中位数除以本档中位数。
最后一列只统计本档的偏慢次数，跨档比较见上表。</p>
<div class="scroll"><table><thead><tr><th>线程</th><th>轮数</th><th>中位数</th><th>P90</th>
<th>最长</th><th>相对 MAD</th><th>超过本档中位耗时 5%</th></tr></thead>
<tbody>""" + "".join(cells) + "</tbody></table></div></details>"


def report(k, name, data, pairs, historical):
    size, task, scenario, build = k
    a = data["auto"]
    b = data["96"]
    change = 100 * (float(a["median_s"]) / float(b["median_s"]) - 1)
    matched = [p for p in pairs if p["same_plan"] != "-"]
    same = sum(p["same_plan"] == "1" for p in matched)
    plan = f'{same}/{len(matched)}' if matched else "未覆盖"
    slower = sum(float(p["auto_s"]) > float(p["t96_s"]) for p in pairs)
    faster = sum(float(p["auto_s"]) < float(p["t96_s"]) for p in pairs)
    compare = ""
    if size == "full" and task == "recode" and build == "dev":
        old = historical[HISTORY[scenario]]
        compare = f"""<p>同机 v1.0.1 发布记录中，默认用时 {old['auto']:.3f} 秒，
手动 96 线程 {old['96']:.3f} 秒，192 线程 {old['192']:.3f} 秒。该组为历史参考，两版分开计时。</p>"""
    plan_label = {"1": "一致", "0": "不同", "-": "未测"}
    details = "".join(
        f"""<tr><td>{p['repeat']}</td><td>{'默认' if p['first'] == 'auto' else '96'}</td>
<td>{seconds(p['auto_s'])}</td><td>{seconds(p['t96_s'])}</td><td>{pct(p['vs96_pct'])}</td>
<td>{p['auto_effective']}</td><td>{'—' if p['matching_s']=='-' else seconds(p['matching_s'])}</td>
<td>{'—' if p['matching_s']=='-' else pct(matched_change(p))}</td>
<td>{plan_label[p["same_plan"]]}</td></tr>"""
        for p in pairs)
    return f"""<h2>{esc(FORMATS[scenario])} · {esc(TASKS[task])}</h2>
<p>{BENCH['SITES'][size]:,} 条输入记录　{esc(a["backend"])}　{esc(name)}</p>
<div class="grid">
<div>默认耗时<strong>{seconds(a['median_s'])} s</strong>CPU 预算 {a['effective']}</div>
<div>相对手动 96 线程<strong>{pct(change)}</strong>手动 {seconds(b['median_s'])} s</div>
<div>相对最快手动档<strong>{pct(a['vs_best_pct'])}</strong>该档为 {a['best_manual']} 线程</div>
<div>相同预算下的计划一致性<strong>{plan}</strong>按轮比较记录的调度参数</div></div>
{speed_curve(data)}
{make_table(data)}
<p>条形越长，吞吐越高。耗时变化为正表示变慢。默认档对比最快手动档，其他档对比用时最短的较低线程档。
星号指中位耗时增加超过 5% 的复核项，192 线程放宽至 10%。每组单独取中位数。</p>
<p>预算指启动时允许使用的 CPU 数，阶段可以少用。fused 表示合并读取与计算。分片、读取与计算列取首轮记录。
读取列若带括号，前者为压缩期间的最低并发数，括号内为读取池上限。压缩列列出实际启动的压缩和独立 BGZF 写入线程数，短横线表示没有该项日志。</p>
{compare}
{variability_table(data)}
<details><summary>逐轮查看默认与 96 线程的配对结果</summary>
<p>与 96 线程相比，默认用时更短 {faster} 轮，更长 {slower} 轮，持平 {len(pairs)-faster-slower} 轮。
各轮默认相对 96 线程变化的中位数为 {pct(median(float(p['vs96_pct']) for p in pairs))}。
默认若启用了 192 线程，则用手动 192 档核对计划。相同计划只代表记录到的调度参数相同。</p>
<div class="scroll"><table><thead><tr><th>轮次</th><th>先运行</th><th>默认秒数</th><th>96 秒数</th>
<th>相对 96</th><th>默认预算</th><th>同预算手动秒数</th><th>相对同预算</th><th>计划</th></tr></thead>
<tbody>{details}</tbody></table></div></details>"""


def repeat_distribution(studies):
    # Pick once from the first study and show the same workload in the
    # independent follow-up, regardless of the direction of its result.
    focus = max(studies[0][2], key=lambda r: abs(float(r["vs_manual_pct"])))
    keys = ("size", "task", "scenario")
    series = []
    for name, folder, _ in studies:
        rows = [r for r in BENCH["tsv"](folder / "repeatability.tsv")
                if r["repeat"] != "0" and all(r[k] == focus[k] for k in keys)]
        for arg, color in (("auto", "#087767"), (focus["manual"], "#265cab")):
            label = "默认" if arg == "auto" else arg + " 线程"
            series.append((name + " · " + label, color, [r for r in rows if r["requested"] == arg]))
    times = [float(r["wall_s"]) for _, _, rows in series for r in rows]
    pad = max(0.0001, (max(times) - min(times)) / 30)
    lo, hi = min(times) - pad, max(times) + pad

    def x(seconds):
        return 161 + 628 * (seconds - lo) / (hi - lo)

    title = f"{SIZES[focus['size']]} · {FORMATS[focus['scenario']]} · {TASKS[focus['task']]}"
    bottom = 23 + 67 * len(series)
    chart = [f'<svg viewBox="0 0 908 {bottom+30}" role="img" aria-label="{title}的逐次耗时">',
             '<text x="12" y="16">命令</text><text x="896" y="16" text-anchor="end">中位秒数</text>']
    for i in range(6):
        t = lo + (hi - lo) * i / 5
        chart.append(f'<path d="M{x(t):.2f},23 V{bottom}" stroke="#dfe7ef"/>'
                     f'<text x="{x(t):.2f}" y="{bottom+18}" text-anchor="middle">{t:.3f}</text>')
    for i, (label, color, rows) in enumerate(series):
        cy = 56 + i * 67
        mid = median(float(r["wall_s"]) for r in rows)
        chart.append(f'<text x="12" y="{cy+5}" fill="{color}">{label}</text>'
                     f'<text x="896" y="{cy+5}" text-anchor="end">{seconds(mid)}</text>'
                     f'<path d="M{x(mid):.2f},{cy-29} v58" stroke="#152d42" stroke-dasharray="4 3"/>')
        # Separate overlapping marks vertically without changing elapsed times.
        lanes, points = [], []
        for row in sorted(rows, key=lambda r: float(r["wall_s"])):
            cx = x(float(row["wall_s"]))
            lane = next((k for k, prev in enumerate(lanes) if cx - prev > 8), len(lanes))
            if lane == len(lanes):
                lanes.append(cx)
            else:
                lanes[lane] = cx
            points.append((cx, lane, row))
        pitch = min(8, 57 / len(lanes))
        for cx, lane, row in points:
            y = cy + (lane - (len(lanes) - 1) / 2) * pitch
            note = (f"{label} · 第 {row['repeat']} 轮 · 耗时 {row['wall_s']} 秒 · "
                    f"累计用户 CPU {float(row['user_s']):.2f} 秒 · 系统 CPU {float(row['system_s']):.2f} 秒")
            chart.append(f'<circle cx="{cx:.2f}" cy="{y:.2f}" r="{pitch*.45:.2f}" fill="{color}" '
                         f'data-note="{esc(note)}"><title>{esc(note)}</title></circle>')
    chart.append("</svg>")
    return (f'<figure><figcaption>首批两档中位耗时相差最大的任务　<span>{title}</span></figcaption>'
            '<p>每个点是一次正式运行，横轴为秒，虚线为中位数。上下错开只为看清重叠的点。</p>'
            '<div class="scroll">' + "".join(chart) + '</div>'
            '<output>点选任一实测值查看耗时和各线程累计 CPU 时间</output></figure>')


def repeat_table(root):
    if not (root / "repeatability.json").is_file():
        return ""
    script = BENCH["HERE"] / "check-thread-repeatability.py"
    verify = runpy.run_path(str(script))["verify"]
    studies = []
    for label, folder in (("首批", root), ("复测", root / "repeat-confirm")):
        if (folder / "repeatability.json").is_file():
            verify(folder, BENCH["load"](root / "build.json")["package"])
            studies.append((label, folder, BENCH["tsv"](folder / "repeat-summary.tsv")))
    tables = []
    for label, _, rows in studies:
        tables.append(f"<h3>{label}</h3>" + repeat_summary(rows))
    return ("""<section id="repeat"><h2>重复同一命令时，耗时会差多少？</h2>
<p>相同命令组分别重复两次默认或两次手动，混合组分别用默认在前和手动在前。
手动预算与默认一致。两组各自计算相邻两次耗时之差的绝对值与平均耗时的比值，再取中位数。</p>"""
            + repeat_distribution(studies) + "".join(tables) + "</section>")


def repeat_summary(rows):
    cells = []
    for row in rows:
        scope = "全量计数" if row["size"] == "full" else "23 万条 " + TASKS[row["task"]]
        cells.append(f"""<tr><td>{scope} · {FORMATS[row['scenario']]}</td><td>{row['manual']}</td>
<td>{int(row['pairs_per_group'])}</td><td>{float(row['same_gap_pct']):.2f}%</td>
<td>{float(row['mixed_gap_pct']):.2f}%</td><td>{row['same_over_5']} / {row['mixed_over_5']}</td>
<td>{pct(row['paired_pct'])}</td>
<td>{pct(row['vs_manual_pct'])}</td></tr>""")
    return """<div class="scroll"><table><thead><tr><th>任务与输入</th><th>手动预算</th><th>每组配对数</th>
<th>相同命令差距</th><th>混合命令差距</th><th>超过 5% 的对数<br>相同 / 混合</th>
<th>默认相对手动 · 配对</th><th>两档中位数之比减一</th>
</tr></thead><tbody>""" + "".join(cells) + """</tbody></table></div>
<p>最后两列保留方向，正数代表默认耗时更长。配对列逐对计算默认相对手动的变化，再取中位数。
最右列先对默认和手动各自取中位数，包含相同命令组和混合组的全部正式轮次。</p>"""


def short_count_table(root):
    path = root / "short-summary.tsv"
    if not path.is_file():
        return ""
    cells = []
    for row in BENCH["tsv"](path):
        if row["requested"] == "auto":
            cells.append(f"""<tr><td>{int(row['size']):,}</td><td>{row['readers']}</td>
<td>{row['shards']}</td><td>{row['repeats']}</td><td>{row['median_ms']}</td>
<td>{pct(row['vs_96_pct'])}</td><td>{row['best_lower']}</td><td>{pct(row['vs_lower_pct'])}</td></tr>""")
    return """<section><details><summary>普通 VCF 短任务的启动成本</summary>
<p>截取同一份普通 VCF 的前若干条记录，计时从启动进程到计数输出完成。
默认、96、128 和 192 线程使用同一读取路径、线程数和分片数。正数表示默认耗时更长。</p>
<div class="scroll"><table><thead><tr><th>记录数</th><th>读取线程</th><th>分片数</th><th>每档轮数</th>
<th>默认中位数（毫秒）</th><th>相对 96</th><th>最快手动档</th><th>相对最快手动档</th></tr></thead>
<tbody>""" + "".join(cells) + """</tbody></table></div></details></section>"""


def locality_table(root):
    path = root / "locality-summary.tsv"
    if not path.is_file():
        return ""
    copies = defaultdict(dict)
    for row in BENCH["tsv"](path):
        copies[row["size"]][row["requested"]] = row
    labels = {"0": "第一路", "1": "第二路", "both": "各半", "mostly0": "第一路约七成", "mostly1": "第二路约七成"}
    cells = []
    for key, data in copies.items():
        n, writer = key.split("-")
        a = data["auto"]
        ratio = float(data["49"]["median_ms"]) / float(data["48"]["median_ms"])
        ms = "".join(f"<td>{float(data[t]['median_ms']):.2f}</td>" for t in ("48", "49", "64", "96", "192", "auto"))
        cells.append(f"""<tr><td>{int(n):,}</td><td>{labels[writer]}</td>
<td>{a['n0_before']} → {a['n0_after']}</td><td>{a['readers']}</td><td>{a['corrected']} / {a['repeats']}</td>
{ms}<td>{pct(100 * (ratio - 1))}</td><td>{pct(a['vs_96_pct'])}</td></tr>""")
    return """<section><details><summary>同一份 VCF 的缓存位置与跨节点调度</summary>
<p>每个规模有五份字节相同的副本。写入方式只控制复制程序的 CPU。每份副本在计时前后各抽查
129 页，第三列显示其中缓存在第一路的页数。计数时两路 CPU 都可以用，内存策略不变。</p>
<p>每档 31 轮，耗时单位为毫秒。第五列统计默认运行中有多少次读取线程启动过于集中，
程序将部分读取线程移到同一任务已预留的另一路。正百分比表示耗时增加。</p>
<div class="scroll"><table><thead><tr><th>记录数</th><th>写入方式</th><th>第一路页数</th>
<th>默认读取线程</th><th>调整次数 / 轮数</th><th>48</th><th>49</th><th>64</th><th>96</th><th>192</th>
<th>默认</th><th>49 相对 48</th><th>默认相对 96</th></tr></thead>
<tbody>""" + "".join(cells) + "</tbody></table></div></details></section>"


def count_pair_table(root):
    path = root / "count-pair-summary.tsv"
    if not path.is_file():
        return ""
    cells = []
    for row in BENCH["tsv"](path):
        label = "默认" if row["target"] == "auto" else esc(row["target"])
        changes = "".join(f"<td>{pct(row[k])}</td>" for k in (
            "original_pct", "change_pct", "paired_pct", "target_first_pct", "target_last_pct"))
        cells.append(f"""<tr><td>{esc(row["size"])}</td><td>{label}</td><td>{esc(row["baseline"])}</td>
<td>{row["same_layout"]} / {row["pairs"]}</td>{changes}</tr>""")
    return """<section><details><summary>短任务与缓存位置试验中，超过 5% 的差异能否重复？</summary>
<p>固定首批的两个线程档，两条命令相邻执行，各先运行 60 次。每份需要复核的文件都补测默认和 96 线程。
“相同配置”核对 CPU 范围、读取线程、分片数、缓存节点和处理顺序。</p>
<p>首批和复测分别比较两档中位耗时。后三列先计算每一对的耗时比，再取中位数。正值表示待测档耗时更长。</p>
<div class="scroll"><table><thead><tr><th>副本</th><th>待测档</th><th>对照档</th><th>相同配置 / 总对数</th>
<th>首批</th><th>复测</th><th>逐对中位数</th><th>待测先执行</th><th>对照先执行</th></tr></thead>
<tbody>""" + "".join(cells) + "</tbody></table></div></details></section>"


def text_placement_table(root):
    path = root / "text-placement-summary.tsv"
    if not path.is_file():
        return ""
    cells = []
    for row in BENCH["tsv"](path):
        n = int(row["requested"])
        even = f"{(n + 1) // 2} + {n // 2}"
        cells.append(f"""<tr><td>{FORMATS[row['scenario']]}</td><td>{n}</td>
<td>{even}</td><td>{float(row['even_s']):.3f}</td>
<td>32 + {n - 32}</td><td>{float(row['room_s']):.3f}</td>
<td>{pct(row['room_vs_even_pct'])}</td><td>{float(row['host_s']):.3f}</td></tr>""")
    return """<section><h2>两路 CPU 怎样分配会更快？</h2>
<p>过滤 23 万条记录并输出普通 VCF。固定线程上限，比较两个同样大小的可用 CPU 集合。
均分会让 32 个读取线程跨节点。让一侧有 32 核，程序就能把读取和顺序写出放在同一节点。
最后一列保留相同线程上限，由程序在整机范围内选择 CPU。表中耗时为 13 轮中位数。</p>
<div class="scroll"><table><thead><tr><th>输入</th><th>线程</th><th>均分</th><th>秒</th>
<th>单侧留足</th><th>秒</th><th>相对均分</th><th>整机可用（秒）</th>
</tr></thead><tbody>""" + "".join(cells) + "</tbody></table></div></section>"


def window_table(root):
    path = root / "windows-summary.tsv"
    if not path.is_file():
        return ""
    by_mode = {(r["requested"], r["access"]): r for r in BENCH["tsv"](path)}
    rows = []
    for arg in ("8", "16", "96", "auto"):
        a, b = (by_mode[arg, version] for version in ("mapped", "dev"))
        cells = "".join(f"<td>{seconds(row[key])}</td>"
                        for key in ("median_s", "p90_s", "max_s") for row in (a, b))
        rows.append(f"<tr><td>{'默认' if arg == 'auto' else arg}</td><td>{a['runs']}</td>{cells}</tr>")
    return """<section><h2>大文件计数的慢轮次</h2>
<p>对全量普通 VCF 做等位基因计数。每轮用同一程序交替运行强制映射与默认分块读取，
同预算的 CPU 集合、读取线程和分片数一致。下表为秒数，排除预热。</p>
<div class="scroll"><table><thead><tr><th>线程</th><th>轮数</th>
<th>映射中位数</th><th>分块中位数</th><th>映射 P90</th><th>分块 P90</th>
<th>映射最慢</th><th>分块最慢</th></tr></thead><tbody>""" + "".join(rows) + """</tbody></table></div>
<p>全文件计数超过 32 GiB 时，每个读取线程复用 1 MiB 缓冲区。跨块的记录留到下一次读取，
超长行按需扩展。测试未清除页缓存。</p></section>"""


def spread_table(root):
    path = root / "spread-summary.tsv"
    if not path.is_file():
        return ""
    results = {(r["scenario"], r["requested"], r["build"]): r for r in BENCH["tsv"](path)}
    rows = []
    for scenario in ("plain", "indexed", "unindexed"):
        for n in ("auto", "96"):
            a, b = (results[scenario, n, version] for version in ("inherited", "dev"))
            change = 100 * (float(b["median_s"]) / float(a["median_s"]) - 1)
            rows.append(f"""<tr><td>{FORMATS[scenario]}</td><td>{'默认' if n == 'auto' else n}</td>
<td>{seconds(a['median_s'])}</td><td>{seconds(b['median_s'])}</td><td>{pct(change)}</td>
<td>{seconds(a['p90_s'])}</td><td>{seconds(b['p90_s'])}</td>
<td>{float(a['imbalance_pct']):.1f}% → {float(b['imbalance_pct']):.1f}%</td></tr>""")
    return """<section><h2>压缩线程分散到两路后的耗时</h2>
<p>固定 96 个物理核，将 23 万条记录过滤后写入 BGZF。对照版让压缩线程继承任务的 CPU 集合。
开发版为压缩线程分配不同的目标核。每种设置测 24 轮。P90 表示约九成命令在该时间内完成。</p>
<div class="scroll"><table><thead><tr><th>输入</th><th>参数</th><th>原中位秒数</th><th>新中位秒数</th>
<th>中位变化</th><th>原 P90 秒数</th><th>新 P90 秒数</th><th>两路活动差</th></tr></thead><tbody>""" + \
        "".join(rows) + """</tbody></table></div>
<p>最后一列是两路 CPU 活动差的绝对值占总和的比例，按轮计算后取中位数。
它包括物理核上其他任务的活动。另有 26 组独立检查核对了存活线程的 CPU 集合。</p></section>"""


def multi_table(root):
    directory = root / "multistat"
    if not directory.is_dir():
        return ""
    script = BENCH["HERE"] / "run-dispatch.py"
    ref = BENCH["RESULTS"] / "dispatch-20261226/chromosomes"
    runpy.run_path(str(script))["verify"](directory, ref)
    table = defaultdict(dict)
    maximum = defaultdict(float)
    for row in BENCH["tsv"](directory / "batches.tsv"):
        case = row["case"]
        maximum[case] = max(maximum[case], float(row["batch_ms"]))
    for row in BENCH["tsv"](directory / "summary.tsv"):
        case, n = row["case"].rsplit("-", 1)
        row["max_ms"] = maximum[row["case"]]
        table[case][n] = row
    names = {"bcf": "23 万 BCF", "large-bcf": "230 万 BCF", "chr1": "整条 chr1", "chr3": "整条 chr3"}
    cells, tail = [], []
    for case, name in names.items():
        med = {n: float(r["median_ms"]) for n, r in table[case].items()}
        values = "".join(f"<td>{med[n]:.2f}</td>" for n in ("auto", "48", "64", "96", "128", "192"))
        change = pct(100 * (med["auto"] / med["96"] - 1))
        cells.append(f"<tr><td>{name}</td>{values}<td>{change}</td></tr>")
        for n in ("auto", "48", "64", "96", "128", "192"):
            row = table[case][n]
            values = "".join(f"<td>{float(row[field]):.2f}</td>" for field in
                             ("median_ms", "p90_ms", "max_ms", "mad_ms"))
            tail.append(f"<tr><td>{name}</td><td>{'默认' if n == 'auto' else n}</td>"
                        f"<td>{int(row['rounds'])}</td>{values}</tr>")
    return """<section class="extra"><h2>五项统计一起运行 · 毫秒</h2>
<p>独立测试同时计算频率、等位基因计数、位点深度、位点平均深度和位点缺失。沿用历史统计套件，
每轮正序、倒序交替，结果按输出摘要核对。此表使用所有轮次的耗时中位数。</p>
<div class="scroll"><table><thead><tr><th>输入</th><th>默认</th><th>48</th><th>64</th>
<th>96</th><th>128</th><th>192</th><th>默认相对 96</th></tr></thead><tbody>""" + "".join(cells) + """
</tbody></table></div><details><summary>查看较慢轮次和波动（毫秒）</summary>
<p>P90 为第 90 百分位耗时。MAD 为每轮耗时与中位数之差的绝对值的中位数。</p>
<div class="scroll"><table><thead><tr><th>输入</th><th>参数</th><th>轮数</th><th>中位数</th>
<th>P90</th><th>最长</th><th>MAD</th></tr></thead><tbody>""" + "".join(tail) + """
</tbody></table></div></details></section>"""


def scaling_table(groups):
    buckets = defaultdict(list)
    for i, ((size, task, source, build), _, data, _) in enumerate(groups):
        if build != "dev":
            continue
        for n, row in data.items():
            if n != "auto" and row["best_lower"] != "-":
                buckets[size, task].append((float(row["vs_lower_pct"]), i, source, n, row))
    cells = []
    for (size, task), points in buckets.items():
        worst, target, source, n, row = max(points, key=lambda item: item[0])
        over = sum(value > 5 for value, *_ in points)
        smt = [value for value, _, _, budget, _ in points if budget == "192"]
        cells.append(f"""<tr><td>{SIZES[size]} · {TASKS[task]}</td><td>{len(points)}</td>
<td>{over}</td><td><a href="#case{target}">{FORMATS[source]} · {row['best_lower']} → {n}</a></td>
<td>{pct(worst)}</td><td>{pct(max(smt)) if smt else '—'}</td></tr>""")
    if not cells:
        return ""
    return """<section><h2>手动增加线程后，哪一档耗时增加最多？</h2>
<p>每个手动档与同一批次、同一输入中耗时最短的较低线程档比较。各档使用中位数，单轮时使用实测值。
只统计开发版，包含独立复测，各批次分别计算。这里对 192 线程也使用 5% 作为观察线。</p>
<div class="scroll"><table><thead><tr><th>规模与任务</th><th>可比较档数</th><th>增加超过 5%</th>
<th>增幅最大的两档</th><th>最大增幅</th><th>192 最大增幅</th></tr></thead><tbody>""" + \
        "".join(cells) + "</tbody></table></div></section>"


def paired_table(groups):
    cells = []
    for i, ((size, task, source, build), name, _, pairs) in enumerate(groups):
        if build != "dev":
            continue
        by_budget = defaultdict(list)
        for p in pairs:
            if p["matching_s"] != "-":
                by_budget[p["auto_effective"]].append(p)
        for budget, chunk in by_budget.items():
            changes = [matched_change(p) for p in chunk]
            mid = 100 * (median(float(p["auto_s"]) for p in chunk) /
                         median(float(p["matching_s"]) for p in chunk) - 1)
            slow = sum(v > 5 for v in changes)
            fast = sum(v < -5 for v in changes)
            label_text = f"{SIZES[size]} · {FORMATS[source]} · {TASKS[task]}"
            cells.append(f"""<tr><td><a href="#case{i}">{esc(label_text)}</a></td>
<td>{esc(name)}</td><td>{budget}</td><td>{len(changes)}</td><td>{pct(mid)}</td>
<td>{pct(median(changes))}</td><td>{fast}</td><td>{len(changes)-fast-slow}</td><td>{slow}</td></tr>""")
    if not cells:
        return ""
    return """<section><details><summary>默认与同预算手动运行，差距有多少次超过 5%？</summary>
<p>仅列开发版。用同一轮的默认耗时除以相同预算的手动耗时，减一后换成百分比。正值表示默认更慢。
三列次数分别统计相对差低于 −5%、在 ±5% 内和高于 +5% 的配对。单轮波动与持续减速分开判断。</p>
<p>“中位耗时之比”先分别取两档的中位耗时再计算变化。“配对中位数”先对每轮计算相对差再取中位数。
手动 96 与默认相邻，手动 192 在同轮随机排序。各批次分别统计，不跨批次合并。</p>
<div class="scroll"><table><thead><tr><th>规模、输入与任务</th><th>批次</th><th>预算</th><th>轮数</th>
<th>中位耗时之比 − 1</th><th>配对中位数</th><th>更快 &gt;5%</th><th>±5% 内</th><th>更慢 &gt;5%</th>
</tr></thead><tbody>""" + "".join(cells) + "</tbody></table></div></details></section>"


def matched_rechecks(root, groups):
    """Keep both budgets fixed and show every later comparable sweep."""
    specs = {name: BENCH["load"](root / name / "manifest.json")
             for name in {g[1] for g in groups}}
    by_key = defaultdict(list)
    for (size, task, source, build), name, data, _ in groups:
        if build == "dev":
            spec = specs[name]
            signature = (size, task, source, spec["packages"][build]["binary"],
                         tuple(spec["commands"][task]))
            by_key[signature].append((spec["utc"], name, data))

    def change(data, target, base):
        # A ratio of precisely 1.05 is still inside the tolerance.
        return round(100 * (median(data[target]["durations"]) / median(data[base]["durations"]) - 1), 10)

    for (size, task, source, _, _), batches in by_key.items():
        batches.sort()
        for i, (utc, name, data) in enumerate(batches):
            comparisons = [(n, row["best_lower"]) for n, row in data.items()
                           if row["best_lower"] != "-" and change(data, n, row["best_lower"]) > 5]
            match = data["auto"]["effective"]
            if (match in data and ("auto", match) not in comparisons
                    and abs(change(data, "auto", match)) > 5):
                comparisons.append(("auto", match))
            for target, base in comparisons:
                series = [(name, data)]
                series.extend((key, sample) for stamp, key, sample in batches[i + 1:]
                              if stamp > utc and target in sample and base in sample
                              and sample[target]["effective"] == data[target]["effective"])
                for key, sample in series:
                    yield dict(size=size, task=task, scenario=source, flagged=name, target=target,
                               baseline=base, batch=key, target_runs=sample[target]["runs"],
                               baseline_runs=sample[base]["runs"],
                               change_pct=f"{change(sample, target, base):.4f}")


def review_table(root, groups):
    lookup = {(k[:3], name): i for i, (k, name, _, _) in enumerate(groups) if k[3] == "dev"}
    checks = defaultdict(list)
    for r in matched_rechecks(root, groups):
        k = r["size"], r["task"], r["scenario"]
        i = lookup[k, r["batch"]]
        sample = f'{r["target_runs"]}/{r["baseline_runs"]} 轮'
        checks[k, r["flagged"], r["target"], r["baseline"]].append(
            f'<a href="#case{i}">{esc(r["batch"])}</a> {pct(r["change_pct"])}（{sample}）')
    if not checks:
        return ""
    rows = []
    for ((size, task, source), _, target, base), values in checks.items():
        first, *later = values
        budget = "默认" if target == "auto" else target
        desc = f"{SIZES[size]} · {FORMATS[source]} · {TASKS[task]}"
        rows.append(f'<tr><td>{esc(desc)}</td><td>{esc(budget)} 对 {esc(base)}</td>'
                    f'<td>{first}</td><td>{"<br>".join(later) or "无后续同档对照"}</td></tr>')
    return f"""<details><summary>查看超过 5% 的 {len(rows)} 组对照及后续复测</summary>
<p>手动档与更低预算中的最快档相比，默认与最快手动档相比。默认与同预算耗时相差超过 5% 时也单独列出。
后续沿用原来的两档，按时间列出相同程序、输入及任务的所有可比批次。括号内依次为两档轮数。正值表示前一档耗时更长。</p>
<div class="scroll"><table><thead><tr><th>数据和任务</th><th>比较线程档</th><th>发现差距的批次</th>
<th>后续独立批次</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div></details>"""


def overview(root, groups):
    rows = []
    for i, (k, name, data, pairs) in enumerate(groups):
        size, task, source, build = k
        if build != "dev":
            continue
        desc = f"{esc(FORMATS[source])} · {esc(TASKS[task])}"
        if size == "full" and all(n in data for n in ("96", "128", "192")):
            times = [float(data[n]["median_s"]) for n in ("auto", "96", "128", "192")]
            diff = pct(100 * (times[0] / times[1] - 1))
            values = "".join(f"<td>{sec:.3f}</td>" for sec in times)
            rows.append(f'<tr><td><a href="#case{i}">{desc}</a></td>{values}'
                        f'<td>{diff}</td><td>{pct(data["192"]["vs_lower_pct"])}</td></tr>')
    note = review_table(root, groups)
    if not rows:
        return note
    return """<section><h2>全量 11,230,392 条记录 · 中位耗时（秒）</h2>
<p>点击任务查看各线程档和配对记录。变化为正表示耗时增加。最后一列用 192 线程与耗时最短的低线程档比较。</p>
<div class="scroll"><table><thead><tr><th>输入与任务</th><th>默认</th><th>96</th><th>128</th><th>192</th>
<th>默认相对 96</th><th>192 相对较低档最快值</th></tr></thead><tbody>""" + "".join(rows) + \
        "</tbody></table></div>" + note + "</section>"


def render(root, groups=None):
    history = defaultdict(dict)
    for r in BENCH["tsv"](BENCH["RELEASE"] / "qualification/summary.tsv"):
        history[r["scenario"]][r["requested"]] = float(r["median_s"])
    groups = sorted(read_groups(root) if groups is None else groups, key=lambda g:
                    (list(SIZES).index(g[0][0]), list(TASKS).index(g[0][1]),
                     list(FORMATS).index(g[0][2]), g[0][3], -len(g[2]), g[1]))
    BENCH["require"](groups, "No thread sweeps found")
    options, bodies = [], []
    for i, (k, name, data, pairs) in enumerate(groups):
        options.append(f'<option value="{i}">{esc(label(k, name))}</option>')
        bodies.append(f'<section id="case{i}">{report(k, name, data, pairs, history)}</section>')
    return (PAGE.replace("@OVERVIEW@", overview(root, groups))
            .replace("@PAIRED@", paired_table(groups))
            .replace("@OPTIONS@", "".join(options)).replace("@REPORTS@", "\n".join(bodies))
            .replace("@SCALING@", scaling_table(groups))
            .replace("@PLACEMENT@", window_table(root) + text_placement_table(root) + spread_table(root))
            .replace("@REPEAT@", repeat_table(root) + short_count_table(root) + locality_table(root)
                     + count_pair_table(root))
            .replace("@MULTI@", multi_table(root)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    args = ap.parse_args()
    (args.directory / "report.html").write_text(render(args.directory), encoding="utf-8")


PAGE = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>vcftools-ng · 线程与吞吐</title>
<style>
*{box-sizing:border-box}
body{max-width:1260px;margin:auto;padding:30px 20px;background:#f3f6fa;color:#152940;
font:15px/1.7 system-ui,sans-serif;font-variant-numeric:tabular-nums}
header{font-weight:700;letter-spacing:.025em;color:#126859}
a{color:#155e9f;text-underline-offset:3px}
label{display:block;margin-top:18px;margin-bottom:5px;font-weight:650}
h1{font-size:26px;margin:4px 0}h2{font-size:19px;margin:5px 0}p{color:#475b6e;margin:8px 0}
select{font:inherit;max-width:100%;width:700px;padding:10px;color:inherit;background:white;
border:1px solid #91acbd;border-radius:5px}
section{margin-top:16px;padding:20px;background:white;border:1px solid #dfE7ef;border-radius:9px}
main section{scroll-margin-top:68px}
.grid{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin:20px 0}
.grid div{background:#f2f7fb;padding:12px 16px;border-radius:5px;color:#465d73;font-size:13px}
.grid strong{display:block;font-size:24px;font-weight:650;color:#153452}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap}
figure{margin:12px 0 18px}figure svg{display:block;width:100%;min-width:680px;font-size:14px;fill:#475b6e}
figcaption{font-weight:650}figcaption span{font-weight:400;color:#475b6e;font-size:14px}
figure output{display:block;text-align:center;font-size:14px;color:#185f9b}
figure circle{cursor:crosshair}figure circle:hover{stroke:#132f49;stroke-width:2}
th,td{text-align:right;padding:8px;border-bottom:1px solid #dae3ec}
th{color:#3b5268;font-size:13px;font-weight:550}td:first-child,th:first-child{text-align:left}
.auto{background:#eaf8f4;color:#095649}tr:hover{background:#eef4fb}
.meter{min-width:178px}.meter div{display:inline-block;width:90px;background:#e5ebf3;margin-right:6px}
i,.meter div{height:10px;border-radius:2px}i{display:block;background:#4777aa}
.auto i{background:#117764}.review{background:#fff2d4;color:#8c4800;font-weight:700}
summary{cursor:pointer;font-weight:650;color:#165da2}details{margin-top:16px}
@media(max-width:850px){body{padding:14px 8px}section{padding:11px}.grid{grid-template-columns:repeat(2,1fr)}
.grid div{padding:10px}.grid strong{font-size:20px}}
@media print{body{padding:0;background:white}.scroll{overflow:visible}table{font-size:10px}th,td{padding:3px}}
</style>
<header>vcftools-ng　/　EPYC 7A23 × 2　/　96 核 192 线程</header>
<h1>默认调度与手动线程对比</h1>
<p>主测试版 <b>a90a394a</b>。后续修订仅调整大型 BGZF 计数的启动调度，结果另见开发包中的计数复核报告。</p>
<p>412 样本，同一组内使用相同数据和参数。每组先预热，再交替运行默认与手动 96 线程。
写入 tmpfs 的时间计入耗时，输出与各输入格式的参照文件在计时后逐字节比较。五项统计另用 SSD 测试。</p>
@OVERVIEW@
@PAIRED@
<label for="pick">按输入、任务和版本查看明细</label><select id="pick">@OPTIONS@</select>
<main>@REPORTS@</main>
@SCALING@
@PLACEMENT@
@REPEAT@
@MULTI@
<script>
const pick=document.getElementById("pick"), panels=Array.from(document.querySelectorAll("main section"));
function show(){panels.forEach((s,i)=>s.hidden=i!==pick.selectedIndex)}
function jump(){
    const i=panels.findIndex(s=>"#"+s.id===location.hash);
    pick.selectedIndex=i<0?0:i;
    show();
    if(i>=0)pick.scrollIntoView({block:"start"});
}
pick.addEventListener("change",()=>{show();location.hash=panels[pick.selectedIndex].id});
function inspectPoint(event){
    const mark=event.target.closest("circle[data-note]");
    if(mark)mark.closest("figure").querySelector("output").textContent=mark.dataset.note;
}
document.addEventListener("pointerover",inspectPoint);
document.addEventListener("click",inspectPoint);
window.addEventListener("hashchange",jump);jump();
</script></html>"""

if __name__ == "__main__":
    main()
