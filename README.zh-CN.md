# vcftools-ng

[English](README.md) · [英文详细技术文档](TECHNICAL_REFERENCE.md) · [中文详细技术文档](TECHNICAL_REFERENCE.zh-CN.md)

vcftools-ng 是面向常用 VCF 过滤、统计、群体遗传分析和格式重编码任务的
高性能 VCFtools 0.1.17 兼容实现。

**[v1.0.2 — 自适应读取调度](https://github.com/VensinMa/vcftools-ng/releases/tag/v1.0.2)**

没有索引的本地 BGZF VCF 也能并行读取。符合条件的全文件扫描可以直接分块，
省去预先创建索引的时间。默认调度和手动指定相同 CPU 预算时，程序采用相同的
读取线程数和分片规划规则。

省略 `--threads` 即可自动分配 CPU，使用 `--threads N` 可以限制整个进程树的 CPU 数。
[发布说明](docs/releases/v1.0.2.md) · [技术记录](docs/versions/v1.0.2.md) ·
[服务器实测](benchmarks/results/v102-20261231/README.zh-CN.md)

在 Linux 上，同一用户从不同终端启动的命令可以自动协调 CPU。每个命令使用
不同的输出前缀即可，无需批量启动工具或内存绑定。下面第一条自动调度，
第二条最多使用 8 个 CPU。

```bash
vcftools-ng --gzvcf input.vcf.gz --counts --out sites
vcftools-ng --bcf input.bcf --freq --threads 8 --out frequencies
```

程序保留 VCFtools 风格命令，并在声明兼容的范围内保证科学结果一致。
实际速度取决于参数、输入格式、存储设备、样本数和可用 CPU。

## v1.0.2 全量验收

在双路 AMD EPYC 7A23（96 核、192 个逻辑 CPU）上，用 412 个样本的 11,230,392 条记录执行七项过滤，写出含全部 INFO 的普通 VCF，保留 5,425,725 条。四种输入分别测试默认和 11 个手动档。正式包的 48 次输出均与同格式的 VCFtools 0.1.17 参考逐字节一致。每档仅测一次，后续重复测量尚待完成。单次耗时不能用于判断稳定性或线程扩展趋势。

| 输入 | 原版秒 | 默认秒 | 加速 | 96 线程秒 | 最快手动线程 | 手动秒 | 默认差距 | CPU | 峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BGZF + TBI | 3551.19 | 32.51 | 109.22× | 29.59 | 128 | 29.24 | +11.2% | 1211% | 547 |
| BGZF 初始无索引 | 3551.19 | 29.95 | 118.59× | 30.38 | 16 | 28.68 | +4.4% | 956% | 641 |
| 普通 VCF | 3295.74 | 32.32 | 101.96× | 32.40 | 128 | 31.76 | +1.8% | 775% | 618 |
| BCF | 3192.17 | 34.79 | 91.74× | 34.40 | 48 | 33.89 | +2.7% | 1647% | 133 |

原版耗时和参考文件沿用同机、同输入、同参数的 v1.0.1 验收记录。默认档省略 `--threads`，本组获得 96 个 CPU。加速比以原版为基准，默认差距相对最快手动档计算。CPU 和峰值 RSS 取默认档，100% 代表一个逻辑 CPU，峰值取最大值。耗时含写入 tmpfs 和按需建索引，不含校验和持久化刷盘。

首轮带 TBI 的 BGZF 默认档比手动 96 线程耗时多 9.9%。两次均为 32 个读取线程和 17,670 个分片。

[完整线程表](benchmarks/results/v102-20261231/qualification/summary.tsv) · [交互图表](benchmarks/results/v102-20261231/report.html) · [一致性验证](benchmarks/results/v102-20261231/README.zh-CN.md)

## 安装

Linux x86_64 便携包解压即用，要求 glibc 2.17 或更新版本，并已在干净的
CentOS 7 和 Ubuntu 20.04 容器中验证。`bin` 中只有 `vcftools-ng`，私有运行
工具位于 `libexec`，不会污染用户的 PATH。

```bash
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
sha256sum -c vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
tar -xzf vcftools-ng-v1.0.2-linux-x86_64.tar.gz
./vcftools-ng-v1.0.2-linux-x86_64/bin/vcftools-ng --help
```

SHA-256 · `24d88b2c1ff43f5b59097f901101d59df279ec1c12a855b314db95bc8d046bb0`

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
| 线程数 | v1.0.2 优先使用物理核，自动上限通常为 128 | `--threads N` 或 `-t N` 设置整个进程树的 CPU 上限 |
| 运行日志 | 默认写入 `PREFIX.log`，终端信息继续保留 | `--log-file FILE` 或 `--no-log-file` |
| 多种输出 | 能兼容的分析共享同一次扫描 | 在一条命令中列出全部所需输出参数 |
| 运行失败 | 科学结果先暂存，全部成功后事务式发布 | 无需设置；失败时保留原有目标文件 |

`--recode-vcf-gz` 是显式生成压缩 VCF 的参数，Original 0.1.17 中不存在；
`--recode-vcf` 也是 vcftools-ng 新参数。使用 `--recode --stdout` 时仍输出普通
VCF 到 stdout，所有日志只进入 stderr 和日志文件，不会污染数据流。

自适应索引策略绝不覆盖已有的有效 TBI/CSI。全文件 BGZF 重编码可以复用现有索引，
缺少索引时可直接并行读取 BGZF 块。按区域查询时仍可自动建索引。全文件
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
- 通常可省略 `--threads`。v1.0.2 在 Linux 上优先使用物理核，通常最多 128
  个逻辑 CPU。同一用户在相同 CPU 范围和资源限额下独立启动的命令会自动
  协调，优先选用空闲物理核，尽量让每个任务留在一个 NUMA 节点。单任务
  必须跨节点时，程序会根据各节点可用的核数尽量均分。多个命令
  各用不同输出前缀即可，无需额外启动器、环境变量或内存绑定。
  参见[服务器实测](benchmarks/results/dispatch-20261226/README.zh-CN.md)。
- 仅在启动协调成功且同组只有当前进程时，才可能自动使用全部 64–192 个
  可见逻辑 CPU。实际限额须覆盖整个掩码，每个可见物理核须有两个可见硬件线程
  （SMT2，单插槽也适用）。输入须为非机械盘上的 BGZF VCF（有无索引均可），压缩大小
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
| 服务器配置、线程预算与性能回归测试 | [开发性能基线](docs/server-baseline.zh-CN.md) |
| 从源码构建和验证命令 | [构建与验证](TECHNICAL_REFERENCE.zh-CN.md#从源码构建) |
| 输入/索引调度和 capability planner | [自适应输入后端](docs/architecture/adaptive-input-backends.md)和 [QueryPlan](docs/architecture/query-plan.md) |
| Release 如何测试、打包与发布 | [发布流程](docs/release-workflow.md) |
| Original 行为中哪些被保留、修正或拒绝 | [Original VCFtools 已知问题记录](docs/original-vcftools-0.1.17-known-issues.md) |

[文档总索引](docs/README.md)把这些入口集中在一个页面，并继续链接到原始 TSV
数据和复现脚本。

许可证：LGPL-3.0-or-later，见 [LICENSE](LICENSE)。
