# vcftools-ng

[English](README.md) · [英文详细技术文档](TECHNICAL_REFERENCE.md) · [中文详细技术文档](TECHNICAL_REFERENCE.zh-CN.md)

vcftools-ng 是面向常用 VCF 过滤、统计、群体遗传分析和格式重编码任务的
高性能 VCFtools 0.1.17 兼容实现。

**[v1.0.1 — 保留 VCF 表头顺序](https://github.com/VensinMa/vcftools-ng/releases/tag/v1.0.1)**

使用 `--keep` 或 `--remove` 选择样本后，重编码的 VCF 会保留输入中的
`##FILTER` 声明顺序。回归测试中，v1.0.0 曾交换两行表头，变异记录和
等位基因计数与 VCFtools 0.1.17 一致。修复后整个文件逐字节一致。

省略 `--threads` 即可自动分配 CPU，使用 `--threads N` 可以限制整个进程树的 CPU 数。
[发布说明](docs/releases/v1.0.1.md) · [技术记录](docs/versions/v1.0.1.md) ·
[服务器实测](benchmarks/results/v101-20261227/README.zh-CN.md)

在 Linux 上，同一用户从不同终端启动的命令可以自动协调 CPU。每个命令使用
不同的输出前缀即可，无需批量启动工具或内存绑定。下面第一条自动调度，
第二条最多使用 8 个 CPU。

```bash
vcftools-ng --gzvcf input.vcf.gz --counts --out sites
vcftools-ng --bcf input.bcf --freq --threads 8 --out frequencies
```

程序保留 VCFtools 风格命令，并在声明兼容的范围内保证科学结果一致。
实际速度取决于参数、输入格式、存储设备、样本数和可用 CPU。

## v1.0.1 全量验收

双路 AMD EPYC 7A23，96 核、192 个逻辑 CPU。412 个样本、11,230,392 条记录，
七项过滤后输出含全部 INFO 的普通 VCF，保留 5,425,725 条。默认档和 11 个
手动线程档各测三轮，四种输入共 144 次，全部与同格式的 VCFtools 0.1.17
输出逐字节一致。表中原版每种格式重新测一次，v1.0.1 取三轮中位数。

| 输入 | 原版秒 | 默认秒 | 加速 | 最快手动线程 | 手动秒 | 默认差距 | 默认 CPU | 峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BGZF + TBI | 3551.19 | 28.81 | 123.26× | 32 | 28.35 | +1.6% | 1440% | 948 |
| BGZF 初始无索引 | 3551.19 | 142.04 | 25.00× | 48 | 136.33 | +4.2% | 478% | 945 |
| 普通 VCF | 3295.74 | 33.31 | 98.94× | 32 | 32.78 | +1.6% | 744% | 867 |
| BCF | 3192.17 | 33.60 | 95.00× | 96 | 33.38 | +0.7% | 1726% | 131 |

默认档省略 `--threads`。默认差距为默认耗时相对于最快手动档的变化。
CPU 列为默认档的中位占用率，100% 表示一个逻辑 CPU。内存列为该档的
最大峰值 RSS。计时包括写入 tmpfs 和按需建立 CSI，不含核对结果或持久化刷盘。
[完整线程表](benchmarks/results/v101-20261227/qualification/summary.tsv) · [交互图表](benchmarks/results/v101-20261227/report.html)

两个 157 样本文件分别完成全量 `--counts` 验证，共 83,955,466 条记录。
重编码及样本筛选使用每个文件的 23,000 条子集，
[12 组表头对照](benchmarks/results/v101-20261227/header-regression.tsv)均通过。

### 历史对照 · v0.14.3 与 v1.0.0

同一台双路 AMD EPYC 7A23，23 万条记录、412 个样本。计数使用 `--counts`，
重编码经过七项过滤后输出普通 VCF。每组都省略 `--threads`，表内为六轮中位耗时。

| 输入 | 旧版计数 | 新版计数 | 旧版重编码 | 新版重编码 |
| --- | ---: | ---: | ---: | ---: |
| BGZF + TBI | 1.298 s | 0.112 s | 2.536 s | 0.791 s |
| BCF + CSI | 1.622 s | 0.078 s | 2.200 s | 0.854 s |
| 普通 VCF | 0.478 s | 0.086 s | 1.259 s | 0.701 s |

旧版为激活 Conda 的 v0.14.3 共享命令，新版为 v1.0.0 便携包。
[分组明细](benchmarks/results/launch-20261227/upgrade/summary.tsv)另列跳过 Conda 启动的旧程序和手动线程结果。
每次退出后都与 VCFtools 0.1.17 的结果逐字节比较。
[服务器实测报告](benchmarks/results/launch-20261227/README.zh-CN.md)列出 1,123 万条记录的完整测试和默认参数与最快手动档的差距。

> **[开发性能基线](docs/server-baseline.zh-CN.md)**
>
> 开发版在同一台双路 AMD EPYC 7A23 服务器上使用相同输入和参数对比。
> 默认模式记录各版实际分配，手动模式对比相同的请求值。下方历史耗时和加速比
> 来自 Intel Core i9-14900KF 工作站。

## 原工作站历史实测

以下参数组均存在于 Original VCFtools 0.1.17，并且已经通过真实数据逐字节门禁
和性能测试。

| 工作负载 | 主要兼容参数 | 代表性实测结果 |
|---|---|---:|
| 一次扫描生成位点统计 | `--freq`、`--freq2`、`--counts`、`--missing-site`、`--site-depth`、`--site-mean-depth`、`--site-quality` | 六项同时输出：8/16 线程 **38.68x / 46.11x** |
| 个体与 HWE 统计 | `--depth`、`--missing-indv`、`--het`、`--hardy`、`--site-quality` | 单项在 8/16 线程为 **13.02x–21.17x**；五项一次扫描在 16 线程为 **39.33x** |
| 位点和样本选择 | `--positions`、`--exclude-positions`、`--keep`、`--remove`、`--indv`、`--remove-indv` | 固定 23 万位点矩阵在 32 线程为 **8.17x–27.93x** |
| π、Tajima 与 FST | `--site-pi`、`--window-pi`、`--window-pi-step`、`--TajimaD`、`--weir-fst-pop`、FST 窗口参数 | 代表性 23 万位点任务在 32 线程为 **20.15x–29.21x** |
| LD 与 PCA | `--geno-r2` 及其窗口参数、`--pca`、`--pca-no-norm` | 已有结果一致的专用内核；加速依赖数据，PCA 提升可能较小 |
| 过滤并重编码 | 常用位点、基因型、FILTER/INFO、区间和样本过滤与 `--recode` | v0.14.2 完整数据、等价普通 VCF 输出：索引 BGZF 输入在 1–32 线程为 **10.58x–80.28x** |
| 格式转换与差异比较 | `--recode-bcf` 和支持的 `--diff*` 输出 | BCF 转换在 16 线程为 **18.89x**；位点 discordance 为 **15.14x** |

群体/选择结果是三次运行中位数；v0.14.2 完整数据重编码是 11,230,392 位点的
单轮发布证据，v0.13.0/v0.14.1/v0.14.2 三版本共 81 行便携包 A/B 全部通过
完整文件一致性门禁。不同工作负载之间不要直接外推，详细条件见
[基准适用范围](docs/benchmark-workload-matrix.zh-CN.md)和
[v0.14.2 完整数据 A/B 证据](benchmarks/results/full-unified-v0142-ab/README.zh-CN.md)。

### 完整数据过滤并输出普通 VCF

固定 11,230,392 位点工作负载相对 Original VCFtools 0.1.17 的加速倍率：

| 输入 | 1 线程 | 8 线程 | 16 线程 | 28 线程 | 32 线程 |
|---|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 10.58x | 55.69x | 71.59x | 78.64x | 80.28x |
| Plain VCF | 9.77x | 64.38x | 65.30x | 63.96x | 65.98x |
| BCF 自适应流式路径 | 3.52x | 19.79x | 37.16x | 43.90x | 38.54x |

此表是 v0.14.2 的 `--recode-vcf` 结果，因此输出容器与 Original 的未压缩
VCF 等价。Original 没有重跑，倍率分母是相同输入和过滤命令下保留并经哈希
验证的 v0.12.1 基线。默认 BGZF 输出占用空间小得多，但压缩成本不同；相关结果见
[SSD/HDD 输出表](benchmarks/results/v0130-input-output-storage/README.md)。
性能差异在 5% 以内视为基本持平，但科学输出始终必须完全一致。

## 安装

Linux x86_64 便携包解压即用，要求 glibc 2.17 或更新版本，并已在干净的
CentOS 7 和 Ubuntu 20.04 容器中验证。`bin` 中只有 `vcftools-ng`，私有运行
工具位于 `libexec`，不会污染用户的 PATH。

```bash
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.1/vcftools-ng-v1.0.1-linux-x86_64.tar.gz
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.1/vcftools-ng-v1.0.1-linux-x86_64.tar.gz.sha256
sha256sum -c vcftools-ng-v1.0.1-linux-x86_64.tar.gz.sha256
tar -xzf vcftools-ng-v1.0.1-linux-x86_64.tar.gz
./vcftools-ng-v1.0.1-linux-x86_64/bin/vcftools-ng --help
```

SHA-256 · `f2f84b331d3be6aff3cdf310bd9b41e3ccdb2b2614d5181abe00e8bb5c6d58fd`

不需要编译器、CMake、Conda 环境、系统 HTSlib 或系统 bcftools。解压后的
`bin`、`lib`、`libexec` 目录需要放在一起。

## 快速使用

### 过滤并输出压缩 VCF（推荐）

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --min-alleles 2 --max-alleles 2 --remove-indels \
  --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 \
  --min-meanDP 10 --max-missing 0.9 --maf 0.1 \
  --recode --recode-INFO-all --out filtered
```

生成 `filtered.recode.vcf.gz` 和 `filtered.log`。压缩结果是 BGZF VCF；当前
版本不会自动给新输出建立索引，如有需要再执行：

```bash
bcftools index --tbi --threads 24 filtered.recode.vcf.gz
```

### 一次扫描生成多种统计结果

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 16 \
  --freq --counts --missing-site --site-depth --site-mean-depth \
  --site-quality --out cohort
```

推荐把兼容的输出放在一次命令中：Original 通常每个统计命令扫描一次输入，
vcftools-ng 可以共享解析和基因型解码。

### 个体统计

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 16 \
  --depth --missing-indv --het --hardy --out cohort
```

### 窗口 π、Tajima's D 和 FST

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 16 \
  --window-pi 100000 --window-pi-step 10000 --TajimaD 100000 \
  --weir-fst-pop population1.txt --weir-fst-pop population2.txt \
  --fst-window-size 100000 --fst-window-step 10000 --out diversity
```

窗口分析要求同一染色体内位置非递减，并且染色体区段连续。每个群体文件每行
放一个样本 ID。

## 与 Original VCFtools 的重要差异

| 行为 | vcftools-ng 默认值 | 如何修改 |
|---|---|---|
| 文件形式的 `--recode` | 确定性 BGZF VCF：`PREFIX.recode.vcf.gz` | 用 `--recode-vcf` 输出未压缩的 `PREFIX.recode.vcf` |
| 输入后端/索引 | 根据格式、工作负载、存储和有效线程自适应 | 高级诊断：`--input-backend stream\|plain\|indexed` |
| 线程数 | v1.0.1 优先使用物理核，自动上限通常为 128 | `--threads N` 或 `-t N` 设置整个进程树的 CPU 上限 |
| 运行日志 | 默认写入 `PREFIX.log`，终端信息继续保留 | `--log-file FILE` 或 `--no-log-file` |
| 多种输出 | 能兼容的分析共享同一次扫描 | 在一条命令中列出全部所需输出参数 |
| 运行失败 | 科学结果先暂存，全部成功后事务式发布 | 无需设置；失败时保留原有目标文件 |

`--recode-vcf-gz` 是显式生成压缩 VCF 的参数，Original 0.1.17 中不存在；
`--recode-vcf` 也是 vcftools-ng 新参数。使用 `--recode --stdout` 时仍输出普通
VCF 到 stdout，所有日志只进入 stderr 和日志文件，不会污染数据流。

自适应索引策略绝不覆盖已有的有效 TBI/CSI。全文件 BGZF 重编码通常在两个及
以上有效线程时选择索引并行；缺少输入索引时，只在预期有收益时构建。全文件
BCF 即使已有 CSI，通常仍选择更快的流式路径；限制染色体/坐标的 BCF 查询才
优先利用索引。日常使用建议保持 `--input-backend auto`。

## 已优化的 Original 兼容参数

下面只按功能组简要列出已有逐字节与性能证据的 Original 参数，不表示所有参数
笛卡尔组合都已经测试。

- 统计：`--freq`、`--freq2`、`--counts`、`--missing-site`、深度与质量统计、
  个体统计、HWE、π、Tajima、FST、LD 和 PCA。
- 位点过滤：等位数、SNP/indel、QUAL、平均深度、缺失率、MAF/MAC/HWE、
  non-reference、染色体/位置/BED、FILTER/INFO Flag 和 `--thin`。
- 基因型与样本过滤：`--minGQ`、`--minDP`、`--maxDP`、基因型 FT、
  `--keep`、`--remove`、`--indv`、`--remove-indv`。
- 输出与比较：`--recode`、`--recode-bcf`、`--recode-INFO-all`、`--stdout`
  和已支持的 `--diff*` 参数组。

精确参数名、验证证据、不支持的组合、多倍体边界和刻意继承的 Original 历史
行为见[参数兼容矩阵](docs/parameter-compatibility.md)。

## 常用 vcftools-ng 特有参数

| 参数 | 默认状态 | 用途 |
|---|---|---|
| `--threads N`、`-t N` | 自动 | 输入、计算和 BGZF 输出压缩共享 CPU 预算 |
| `--input FILE` | — | 自动识别 VCF、BGZF VCF 或 BCF |
| `--recode-vcf-gz` | 关闭 | 显式生成确定性 BGZF VCF |
| `--recode-vcf` | 关闭 | 显式生成未压缩 VCF |
| `--log-file FILE` | `PREFIX.log` | 自定义运行日志路径 |
| `--no-log-file` | 关闭 | 只关闭日志文件，不关闭 stderr |
| `--input-backend ...` | `auto` | 专家级后端覆盖/诊断 |
| `--corrected-depth-arithmetic` | 关闭 | 用检查溢出的 64 位深度求和替代 Original 的 32 位回绕行为 |

运行 `vcftools-ng --help` 可查看完整彩色终端手册、参数组合、输出后缀、默认值
和示例。

## 推荐设置

- 日常使用保持 `--input-backend auto`。
- 通常可省略 `--threads`。v1.0.1 在 Linux 上优先使用物理核，通常最多 128
  个逻辑 CPU。同一用户在相同 CPU 范围和资源限额下独立启动的命令会自动
  协调，优先选用空闲物理核，尽量让每个任务留在一个 NUMA 节点。单任务
  必须跨节点时，程序会根据各节点可用的核数尽量均分。多个命令
  各用不同输出前缀即可，无需额外启动器、环境变量或内存绑定。
  参见[服务器实测](benchmarks/results/dispatch-20261226/README.zh-CN.md)。
- 开发版仅在启动协调成功且同组只有当前进程时，才可能自动使用全部 64–192 个
  可见逻辑 CPU。实际限额须覆盖整个掩码，每个可见物理核须有两个可见硬件线程
  （SMT2，单插槽也适用）。输入须为非机械盘上已索引的 BGZF VCF，压缩大小
  每逻辑 CPU 至少 64 MiB。仅限自动后端、全样本、不限区间的单项 `--counts`，
  且无频率、基因型或深度过滤。最快档位因机器和任务而异。
- `--threads N` 或 `-t N` 取 N 与实际限额的较小值，可超过 128。
  同时运行其他任务会影响选用哪些 CPU，程序保留用户指定的有效预算。
  两种模式都遵守调度器、CPU 亲和性、cgroup 和硬件限制。Linux 下主进程和
  自动调用的 bcftools 子进程共享 CPU 上限，等待 I/O 的线程可重叠。
  资源规划不变量已验证到 65,536 个逻辑线程。
- 优先使用 `--recode` 输出 BGZF，避免产生超大的普通 VCF，机械硬盘上尤其
  重要。只有下游明确要求未压缩 VCF 时才使用 `--recode-vcf`。
- 需要保留全部 INFO 注释时添加 `--recode-INFO-all`。
- 默认保留日志以便复现，并把兼容的统计输出合并到同一次运行。

## 文档与证据入口

科学兼容指文档覆盖的工作负载输出与保留的 Original VCFtools 0.1.17 golden
逐字节一致。由于 Original 没有压缩 VCF 输出参数，BGZF 结果按解压后的 VCF
字节比较。不满足专用内核条件的输入会回退到通用精确路径或明确拒绝，不会
静默进入不兼容的快速内核。

| 想了解的内容 | 独立文档 |
|---|---|
| 原首页长版的全部内容 | [中文详细技术文档](TECHNICAL_REFERENCE.zh-CN.md) |
| 精确参数名、优化状态和兼容边界 | [参数兼容矩阵](docs/parameter-compatibility.md) |
| 发布历史与各版本变化 | [发布历史](docs/VERSION_HISTORY.md)和[逐版本记录](docs/versions/README.md) |
| 逐字节/哈希门禁和固定测试制度 | [基准与一致性流程](docs/benchmark-workflow.md) |
| 每项性能结论由哪个工作负载支持 | [代表性工作负载矩阵](docs/benchmark-workload-matrix.zh-CN.md) |
| 多版本完整结果和原始基准记录 | [基准档案](benchmarks/README.md) |
| v0.14.2 完整数据 A/B 与结果门禁 | [v0.14.2 证据](benchmarks/results/full-unified-v0142-ab/README.zh-CN.md) |
| v0.14.3 严格 CPU 预算设计和公平 23 万 A/B | [v0.14.3 记录](docs/versions/v0.14.3.md) |
| 从源码构建和验证命令 | [构建与验证](TECHNICAL_REFERENCE.zh-CN.md#从源码构建) |
| 输入/索引调度和 capability planner | [自适应输入后端](docs/architecture/adaptive-input-backends.md)和 [QueryPlan](docs/architecture/query-plan.md) |
| Release 如何测试、打包与发布 | [发布流程](docs/release-workflow.md) |
| Original 行为中哪些被保留、修正或拒绝 | [Original VCFtools 已知问题记录](docs/original-vcftools-0.1.17-known-issues.md) |

[文档总索引](docs/README.md)把这些入口集中在一个页面，并继续链接到原始 TSV
数据和复现脚本。

许可证：LGPL-3.0-or-later，见 [LICENSE](LICENSE)。
