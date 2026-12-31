# vcftools-ng 服务器开发基线

从 2026-12-26 开始，日常性能回归使用 **Vensin-Server 双路 AMD EPYC 7A23 的同机实测值**。保留共享解码、顺序提交、事务输出和现有 CLI。旧 i9-14900KF 的原始表格、版本记录和脚本留作追溯，旧耗时不参与服务器加速比或回归判定。

[冻结基线与版本路线](../benchmarks/results/server-20261226/README.zh-CN.md) · [交互曲线](../benchmarks/results/server-20261226/report.html) · [三轮汇总](../benchmarks/results/server-20261226/summary.tsv) · [逐次数据](../benchmarks/results/server-20261226/runs.tsv) · [环境和参数](../benchmarks/results/server-20261226/baseline.json)

## v1.0.2 正式包

[实测与复核方法](../benchmarks/results/v102-20261231/README.zh-CN.md) · [四场景逐轮记录](../benchmarks/results/v102-20261231/qualification/runs.tsv) · [交互图表](../benchmarks/results/v102-20261231/report.html)

正式包重新执行 412 样本全量测试。输入、过滤条件和 VCFtools 0.1.17 的输出摘要沿用 v1.0.1 锁定值。每次在独立的无索引 BGZF 路径上测试自动策略，按日志记录实际后端。日常使用可省略 `--threads`，有调度限额时使用 `--threads N`。同预算采用相同的读入规则，运行时长仍受系统负载影响。5% 界线只用于解释性能，输出保持逐字节核对。

## 1.0.2-dev 的线程调度验证

完整矩阵对应主测试版 `a90a394a`。随后加入的启动调度只对符合条件的大型 BGZF 计数生效，单独记录[当前源码的全量计数和重编码复核](../benchmarks/results/count-startup-20261231/README.zh-CN.md)。这两版均使用 v1.0.1 的打包环境，运行程序各有独立的 SHA-256。

[实测结论](../benchmarks/results/threads-20261229/README.zh-CN.md) · [离线对照图](../benchmarks/results/threads-20261229/report.html) · [复现方法](../benchmarks/results/threads-20261229/method.zh-CN.md)

默认命令和手动 `--threads 96` 交替运行，保留逐轮耗时和执行计划。对每个手动档，检查它相对所有更低线程档中最快一档的变化。默认任务启用完整 SMT 时，另与手动 192 线程核对计划。线程预算是允许使用的 CPU 上限。顺序输出已经饱和时，继续增加读取线程会多做分片和同步工作。

双路服务器上，短时间的压缩输出可能在调度器完成线程迁移前就已结束。[独立检查](../benchmarks/results/threads-20261229/method.zh-CN.md#compression-spread)分别记录相同参数下的中位耗时、P90、两路 CPU 活动和实际线程分配。默认和手动预算使用同一规则。程序无需额外参数，也不改变内存策略。

本机单任务对 SSD 上超过 8 GiB 的普通 VCF 做全文件计数时，程序优先选择分属不同三级缓存的物理核，最多使用两路各 32 个读取线程。默认和手动指定更大的预算都沿用这条规则。读取线程按完成进度领取分片，结果仍按输入顺序写入。230 万条记录的文件在 8 线程及以上使用 256 KiB 读取缓冲区，完整文件使用 1 MiB。[读取方式对照](../benchmarks/results/threads-20261229/method.zh-CN.md#count-windows)使用同一个程序，固定各档 CPU 集合和分片数，交替测量默认读法和强制只读映射。较小文件和样本子集沿用原有策略。

## v1.0.1

[服务器实测与复核方法](../benchmarks/results/v101-20261227/README.zh-CN.md) · [四场景逐轮数据](../benchmarks/results/v101-20261227/qualification/runs.tsv) · [交互图表](../benchmarks/results/v101-20261227/report.html) · [技术记录](versions/v1.0.1.md)

正式包 `f2f84b33` 修复了 VCF 重编码的表头顺序。412 样本全量输入的三种格式重新运行原版，四个场景各测默认和 11 个手动档，三轮 144 次均逐字节匹配。新增两个 157 样本文件的全量计数和各 23,000 条记录的兼容性验证。后续按变异类型、基因型和任务覆盖组织验收，保留历史调用软件专项的原始记录。

## v1.0.0

[本轮说明](../benchmarks/results/launch-20261227/README.zh-CN.md) ·
[技术记录](versions/v1.0.0.md) · [发布流程](release-workflow.md)

本轮以开发版 `aef302cb` 为同机对照，原生候选程序为 `d005fec2`。对照覆盖低线程
BCF 顺序读取、单命令默认和手动档、2 至 8 个命令同时启动、默认与手动命令
按不同顺序到达。按一批任务中最后一个进程的退出时间比较，单独记录 CPU 时间。
BCF 重编码另用原生版 `8d019318` 作对照。单节点放置专项比较便携包
`fdfa2b71` 与 `fb83380f`，覆盖保留 17、103、206、309 和 412 个样本的情况。
深度统计和无索引 BCF 的单节点分配另与原生版 `d12b18d0` 交错复测 31 轮。
文本优化另用 `9c72bee0` 作为便携包对照，比较 23 万和 230 万条数据的计数与重编码。
正式大数据测试使用从便携包解压出的程序，保留独立的原版输出。
在仓库根目录运行 `python3 -B benchmarks/results/launch-20261227/verify.py` 复核。

每个组合测三轮，144 次全量运行全部通过。v1.0.0 耗时取中位数，原版每种格式测一次。 **本次未复测历史 GATK 数据。** 205 样本原始输入及两份参考文件缺失。验收使用现有的 412 样本真实数据。

## 上一轮开发版与复测入口

开发版 `1.0.0-dev`（`aef302cb`）已合入整条染色体 BGZF VCF 统计、BCF 索引分块和多进程自动调度。
[本轮数据与复测方法](../benchmarks/results/dispatch-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/dispatch-20261226/report.html) · [v1.0.0 路线图](roadmap-v1.0.0.zh-CN.md)

默认命令自动选择线程预算，独立任务使用不同输出前缀。手动任务保留外部限额
内的请求数并参与选核。普通使用无需批处理器，无需指定 NUMA 节点，不绑定内存。
同组的限制、回退规则和日志含义见[技术参考](../TECHNICAL_REFERENCE.zh-CN.md)。

从 v0.14.3 使用完整补丁 `dispatch-20261226.patch`。已应用上轮 v1 补丁时使用
`dispatch-delta.patch`，两者选一并核对 `dispatch-patches.sha256`。
可在源码目录运行 `python3 -B benchmarks/results/dispatch-20261226/verify.py`。
旧基线仍保留。读取对照为 `fe6d3650`，调度对照为仅合入两项读取优化的
`e4a4d5f2`。另用已能协调多进程的 `c8bf831f` 检验共享三级缓存分组的收益。
对照 `503af9a9` 复测一条手动命令和一条默认命令混跑时的 CPU 分布。
完整数据单项计数沿用原先锁定的 `16323be9` 对照。

## 上轮全样本读取与默认预算

开发版 `1.0.0-dev`（`fe6d3650`）以 v1.0.0 为下一阶段目标。
[路线与验收标准](roadmap-v1.0.0.zh-CN.md) · [全样本基准](../benchmarks/results/v1-20261226/README.zh-CN.md) · [默认与手动线程交互图](../benchmarks/results/v1-20261226/report.html)

默认命令按实际资源选择预算。大型全样本索引计数在符合条件时可使用完整
SMT2 线程。手动 `--threads N` 继续遵守指定上限及外部分配。普通分析无需
额外设置。完整补丁 `v1-20261226.patch` 从 v0.14.3 应用，增量补丁
`v1-delta.patch` 从上轮 defaults 快照应用。核对 `v1-patches.sha256`，
使用 `python3 -B benchmarks/results/v1-20261226/verify.py` 离线复核。

## 上轮默认线程与重编码

[默认参数、并发和压缩重编码](../benchmarks/results/defaults-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/defaults-20261226/report.html) · [计数](../benchmarks/results/defaults-20261226/counts/summary.tsv) · [并发重编码](../benchmarks/results/defaults-20261226/recode/summary.tsv) · [默认压缩](../benchmarks/results/defaults-20261226/compressed/summary.tsv)

开发版 `16323be9` 直接在主程序中协调同时启动的默认任务。测试命令不加
`--threads`，无需调用批处理脚本。同机 96 个物理核在 1、2、4、8 个并发任务间
分别按每个进程 96、48、24、12 核分配。独立进程错峰进入时参考已有分配，
不改变已运行进程。单用户、相同 CPU 范围和预算内生效。物理核不足或存在
未参与分配的工作负载时可能共享核心。默认压缩重编码也采用样本投影。

实验目录中 `defaults-20261226.patch` 从 v0.14.3 应用，已使用上轮完整补丁的
源码改用 `defaults-delta.patch`。核对 `defaults-patches.sha256`，离线复核使用
`python3 benchmarks/results/defaults-20261226/verify.py`。

### 完整染色体与手工批处理对照

[完整染色体、重编码与并发任务](../benchmarks/results/chromosomes-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/chromosomes-20261226/report.html) · [密度分片](../benchmarks/results/chromosomes-20261226/paired/balance.tsv) · [并发吞吐](../benchmarks/results/chromosomes-20261226/concurrent/summary.tsv)

上轮开发版 `fe363174` 与上版 `3e752cd0` 在同一台服务器交替测试。保留 17 个样本并重编码全部 11,230,392 条记录，96 线程预算的中位耗时从 7.732 降至 6.808 秒。23 万条记录上，保留 50%～75% 样本的七个均匀选列档位加速 1.22～1.39 倍。全样本单独计数未确认有收益，复测另列在报告内。

Linux 上的 [numa_batch.py](../tools/numa_batch.py) 可以把同一批任务分配到互不重叠的物理核。服务器实测同时执行 4 个 24 线程任务，每秒共处理约 97.9 万条记录。工具默认优先让单个进程留在一个节点，使用 `--plan` 查看分配，不能协调不同批次。

实验目录的 `chromosomes-20261226.patch` 适用于 v0.14.3，已有 `scaling-20261226.patch` 的源码使用 `chromosomes-delta.patch`。用 `chromosomes-patches.sha256` 核对补丁，用 `python3 benchmarks/results/chromosomes-20261226/verify.py` 核对结果和原版摘要。

### 样本比例、NUMA 调度与吞吐稳定性

[样本比例、NUMA 调度和高线程稳定性](../benchmarks/results/scaling-20261226/README.zh-CN.md) · [交互图](../benchmarks/results/scaling-20261226/report.html) · [比例测试](../benchmarks/results/scaling-20261226/ratios/summary.tsv) · [高线程波动](../benchmarks/results/scaling-20261226/large/stability.tsv)

上版 `3e752cd0` 与同机上版 `960bb95c` 交替测量。在带索引的 23 万条 BGZF VCF 上，保留 103 和 104 个样本做五项统计分别用 0.616 和 0.623 秒。在 230 万条的 17 样本联合任务上，96 线程预算的五轮中位数为 1.827 秒。自动模式按实际工作量选择读取和计算线程，在授权 CPU 内优先使用物理核。Linux 上用 `VCFTOOLS_NG_CPU_PLACEMENT=compact` 或 `balanced` 复测固定策略，不改变命令行参数。

实验目录的 `scaling-20261226.patch` 从 v0.14.3 开始应用，已有 `selection-20261226.patch` 的源码使用 `scaling-delta.patch`。校验 `scaling-patches.sha256`。用 `python3 benchmarks/results/scaling-20261226/verify.py` 离线检查结果。

### 位点与样本筛选

[位点与样本筛选](../benchmarks/results/selection-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/selection-20261226/report.html) · [三轮中位数](../benchmarks/results/selection-20261226/summary.tsv)

上轮开发版 `960bb95c` 与上版 `f91fda0b` 在同一台双路 EPYC 上交替测试。230 万条 BGZF 数据筛选 16 条时，32 线程从 40.662 秒降至 3.424 秒，128 线程从 9.800 秒降至 1.592 秒。小样本统计、普通 VCF 缓存条件与 LD 区间见本轮报告。同时修复了自动模式读取 gzip 位点清单的问题。

实验目录的 `selection-20261226.patch` 从 v0.14.3 开始应用。已应用 `adaptive-20261226.patch` 时只应用 `selection-delta.patch`。两份补丁的摘要见 `selection-patches.sha256`。运行 `benchmarks/run-selection.py` 时使用私有目录和已恢复的主夹具，运行 `benchmarks/check-selection-grid.py` 时另用 23 万条输入和锁定的原版 VCFtools 0.1.17。

### 自适应压缩、区间 LD 与服务器吞吐

[自适应压缩、区间 LD、并发和大文件验收](../benchmarks/results/adaptive-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/adaptive-20261226/report.html) · [数据恢复步骤](legacy-fixture-recovery.zh-CN.md)

此前的 `f91fda0b` 与上版 `805fa01d` 在同一台服务器交错复测。保留两版二进制、历史基线和旧机验收锁。工作区相邻的 `vcftools-ng-lab` 中，`adaptive-20261226.patch` 可直接用于 v0.14.3，`adaptive-delta.patch` 适用于已应用 `dense-20261226.patch` 的源码。两者选一。

- 单个真实区间的 LD 从 48 线程起试，普通 VCF 七项过滤写 BGZF 从 96 线程起试。只保留 1,606 条时，128 线程实启 18–20 个压缩线程，耗时比上版少 5.54%。常规写出在 192 线程的五轮中位耗时增加 2.67%，九轮复测减少 2.41%，两批方向不同。
- 如同时处理多个任务，在本次 96 个物理核和 SMT 全开条件下，8 个进程各给 24 个逻辑 CPU 的整机吞吐最高。进程分配不重叠，混合组的 LD 和写出各占一半。每批等待最慢任务退出，按整批完成量计。
- 230 万条主夹具的三格式、八档线程全部对齐原版文件。迁移时核实了 108/110 份历史标准输出。另两份属于已归档的 205 样本专项，不影响当前验收。PCA 须注明所用数值库。

## 基线之后的优化实验

[普通 VCF、BCF 和 LD 对照结果](../benchmarks/results/perf-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/perf-20261226/report.html)

继续沿用冻结的开发基线。日常任务以耗时、吞吐和输出一致性为主，常规 4–8 GiB 以内的峰值 RSS 保留在原始表里。异常增长或运行受到实际内存限制时再单独分析。

前两版以冻结开发版 `89f23496` 为对照。第一版 `52c910ba` 调整普通 VCF 分片唤醒、BCF 线程池和 LD 计数。第二版 `5b9d9dee` 另在 BCF 过滤重编码中复用已提交批次的 HTSlib 记录。在该条路径上，`--threads` 仍约束可用 CPU 范围，池大小在 16 线程预算时达到上限。压缩输出、联合统计与无基因型过滤的重编码保留原有调度。两轮的测量对象见[对照报告](../benchmarks/results/perf-20261226/README.zh-CN.md)，不能将第一版的全套用时当作第二版的实测值。

### LD 和普通 VCF 重编码

[本次测量](../benchmarks/results/ld-20261226/README.zh-CN.md) · [离线对照图](../benchmarks/results/ld-20261226/report.html)

本批以服务器第二版 `5b9d9dee` 为直接对照，候选为 `1e24f7e7`。仅计算基因型 LD 时，普通 VCF 先检查能否只保留 GT 供 HTSlib 转换。无法确认字段有效性的记录逐行回退。日志中的 `LD GT-only projected records` 是成功简化的输入行数，统计位置早于位点过滤。多任务及依赖基因型或频率筛选的查询继续使用完整解码。七项过滤重编码复用已有的 GT、DP 和 GQ 固定位置解析逻辑，并合并输出中未修改的连续原文。

复测 LD 可在下文开发环境中执行以下命令。两版和各档按奇偶轮交替顺序，默认普通 VCF 全 11 档三轮。每次新建输出目录，失败时留下日志和不匹配的文件。W13 校验使用保留的科学输出哈希。日常使用同一份输入和参数。

```bash
pair=$(mktemp -d "$lab/ld-check.XXXXXXXX")
./benchmarks/run-ld-matrix.py "$lab/perf-20261226/reuse-candidate" \
    "$lab/build-dev/vcftools-ng" "$pair/ld" --threads 1 8 16 48 --repeats 3
```

### 压缩 LD 与普通 VCF 重编码

[双版本比较](../benchmarks/results/bgzf-20261226/README.zh-CN.md) · [分布与线程交互图](../benchmarks/results/bgzf-20261226/report.html) · [原始数据](../benchmarks/results/bgzf-20261226/runs.tsv)

本批主测使用服务器开发版 `1e24f7e7` 和 `9c4ab02b`。在 BGZF 和普通 gzip 文本上沿用普通 VCF 的逐行 GT 检查。全字段读取和 BCF 仍按原上限预读，仅对允许简化的索引 LD 按实际缓冲容量估计队列占用，并提前归还已读完的空区间名额。

普通 VCF 七项过滤重编码对 DP、GQ 的一到两位十进制数直接求值。支持 SSE2 的构建可在指定 FORMAT 布局下同时查找前四个分隔符，条件不满足时沿用标量解析。写出在平均分片不超过 16 MiB 且同一工作线程有机会使用已提交的数据缓冲时启用回收。参数、线程预算与输出格式不变。

在这台服务器的 23 万条主测子集上，BGZF 基因型 LD 的最低中位耗时为 64 线程 0.981 秒，普通 VCF 七项过滤重编码为 48 线程 0.436 秒。如果要同时运行多个任务，建议分别从 32 和 16 线程试起，实测 1.012 和 0.455 秒，都在各自最低耗时的 5% 以内。保留现有程序默认设置。

注意区分三类输入。主测的 23 万条集中在各染色体起始区域。[均匀对照](../benchmarks/prepare-ld-spread.py)只改 POS，另有完整文件上提取的真实连续区间与整条 chr1 重编码。报告分别说明各批的候选程序版本和校验方式。复现时不要对改变过坐标或范围的文件套用主测 W13 输出摘要。

### 索引共享与压缩写出

[本轮测量与复测命令](../benchmarks/results/dense-20261226/README.zh-CN.md) · [离线交互图](../benchmarks/results/dense-20261226/report.html)

对照为上版 `9c4ab02b`，本次为 `805fa01d`。通用索引读取沿用规划分片时加载的 TBI 或 CSI，迭代器、文件和可写解析头仍为线程私有。普通 VCF 单独写 BGZF 时调大压缩池和待压缩块队列。多任务与其他格式的写出沿用先前的资源计划。新增 9 个线程池启动中断时的清理与故障注入检查。

- 查询真实 chr1 的 1,000,001–10,000,000 bp 区间，48 线程的基因型 LD 最快，中位耗时 0.554 秒。原始稀疏子集的 BGZF 及 BCF 对照没有明显变化。
- 23 万条普通 VCF 七项过滤后写出 BGZF，128 线程的中位耗时为 0.945 秒，192 线程为 0.943 秒。96 线程耗时 1.121 秒，消耗更少的 CPU 时间。这里只测单任务，未测并发吞吐。仅保留 1,606 条时，48 和 128 线程的追加复测分别慢 4.94% 和 4.79%。
- 线程数继续约束可用 CPU 范围。普通 VCF 单独写 BGZF 时，保留原有输入并行度，压缩池最多 64 个线程。各阶段可以在 CPU 范围内重叠。

## 继续开发

在服务器 SSD 的仓库根目录执行下列命令。默认数据路径取相邻的 `vcftools-ng-lab`。原始数据、群体清单、日志和标准输出仅保存在本地。

```bash
lab=$(realpath ../vcftools-ng-lab)
series="$lab/server-baseline-20261226"
export PATH=/opt/miniforge3/envs/variants/bin:/opt/miniforge3/envs/gwas/bin:$PATH
umask 077
./benchmarks/server-baseline.py verify
python3 tests/server_baseline.py
"$lab/build.sh" dev
ctest --test-dir "$lab/build-dev" --output-on-failure
```

`verify` 检查仓库内主基准的校验值、输入和对照身份、396 个唯一组合、输出判据和 66 组重新计算的中位数。在其他 Linux 系统也可运行，无需工作站原始数据。验证存档不会重跑科学计算。负向测试在临时副本上引入缺行、重复、失败、数据篡改和汇总错误。

### 快速检查和正式复测

```bash
binary="$lab/build-dev/vcftools-ng"
out=$(mktemp -d "$lab/compare.XXXXXXXX")
./benchmarks/server-baseline.py run "$binary" "$out/screen" \
    --formats gzvcf vcf bcf --threads 8 16 32 --repeats 1
./benchmarks/server-baseline.py run "$binary" "$out/paired-reference"
```

- 第一条测试命令只做单轮筛查。第二条按三格式、两任务、11 档各运行三轮，共 198 次候选执行。对照来自冻结的服务器开发版。需要即时 A/B 时再用下文双版本命令。
- 每次用新的输出目录。查看 `comparison.tsv` 的 `server_dev_s`、`candidate_s`、`delta_pct` 和 `trend`。正值表示候选更慢，负值表示更快。少于三轮标为 `screen`。三轮起以 5% 作为工程判断区间，接近阈值、离散度大或线程跨 NUMA 时复测。统计差异不适用于科学输出。
- `comparison.json` 标识对照与候选程序，`manifest.json` 记录本轮参数，`runs.tsv` 与 `details.tsv` 保存各次结果、执行路径、CPU、RSS 和阶段耗时。选用不同后端时单列，索引策略变化需另立实验。
- 工具核对主机、内核、CPU 分配、NUMA、调频和盘符，并检查输入、索引和全部原版标准文件。禁止测试专用环境变量干预。正式复测和扩展负载共用进程锁。运行时避免并行编译、其他重负载和改动二进制。计时覆盖进程启动到退出，不含校验或强制刷盘。预读校验会影响页缓存。
- 系统升级、依赖变动、磁盘标识变化或线程分配调整后，先审查差异。必要时新建同机对照批次，保留旧批次。实测环境与库版本见[首轮环境](../benchmarks/results/epyc-20261226/README.zh-CN.md)。自动校验不涵盖所有共享库、后台负载和 BIOS 设置。

### 双版本交替测试

```bash
ref="$series/frozen-binaries/dev"
pair=$(mktemp -d "$lab/interleaved.XXXXXXXX")
./benchmarks/run-workstation-matrix.py "$lab/data/real230k" "$lab/oracle230k" \
    "$binary" "$pair/ab" --control "$ref" --formats gzvcf vcf bcf --repeats 3
./benchmarks/summarize-workstation.py "$pair/ab" "$lab/oracle230k" > "$pair/ab/summary.tsv"
```

该低层脚本可指定 `--threads`、`--workloads`。运行前单独核对环境并串行执行。两版交替先后、奇偶轮反向遍历。这里的 `control` 是传入的程序，`frozen-binaries/dev` 是服务器开发基线，`frozen-binaries/control` 是同机 v0.14.3。汇总中的 `vs_original` 仅可配合同机原版单次计时作参考。

## 数据、锁与复现

- 23 条染色体各取开头 10,000 条，共 230,000 条、412 个样本。使用原始文本，另制 BGZF + TBI、BCF + CSI。与旧版加 FILTER、INFO、FT 的 230k 夹具分开管理。每种格式、每个任务有独立的原版 0.1.17 输出。计数保留 230,000 条，七项过滤重编码保留 118,305 条。完整参数见 `baseline.json`。BCF 的 Character 字段存在原版特有的输出字节，不能混用文本 VCF 对照。
- 线程档位为 1、2、4、8、16、32、48、64、96、128、192。TBI 从计数 4 线程、重编码 2 线程开始使用，BCF 计数从 4 线程使用 CSI，BCF 全文件重编码走流式读取。所有档位验证有效线程数。BLAS、OpenMP 启动上限均为 1。
- [环境搭建和首次生成标准](workstation-baseline.zh-CN.md)说明独立准备输入和对照的方法。`server-baseline.py freeze` 专用于导入这台机器 2026-12-26 的三批原始目录。它要求原始清单、两个二进制、逐次日志与首次记录吻合，并拒绝覆盖。平时复测只用 `run`。对照清单含原版单次计时文件，重建时即使科学输出相同，计时文件也会形成新的批次身份。
- 发行兼容性另按[历史夹具恢复清单](legacy-fixture-recovery.zh-CN.md)和[发布流程](release-workflow.md)核验。原有 `run-development-gate.sh` 继续做三格式字节验收，检查锁定参数、TBI、存在的 BCF CSI 和真实原版文件。旧机秒数和加速比两列统一输出 `NA`。

## 扩展负载

在现有服务器目录上复测，无需重新生成标准。每组每档一次，只做覆盖和正确性检查。

```bash
extra=$(mktemp -d "$lab/coverage.XXXXXXXX")
./benchmarks/server-workloads.py "$binary" "$series/selectors" \
    "$series/fixture-root" "$series/extra-oracles" "$extra/runs"
```

可选 `--cases W07_window_pi_overlap W14_pca_64 --threads 8 16`。首次准备时由 VCF 样本原序取前 103、206、412 个，群体清单取自实际研究样本分组，按字节序排序。首次执行会从普通 VCF 生成位点列表。共 15 个文件均需符合[历史清单](../benchmarks/results/workload-matrix-230k-v0130/fixtures/SHA256SUMS)。

只有重新准备独立对照时才调用 `benchmarks/lock-server-extras.sh`，依次传入普通 VCF、选择清单目录、原版 0.1.17 程序和新目录。对比[两份标准的锁](../benchmarks/results/server-20261226/extra-oracles.sha256)。其余任务的校验来源见结果报告。扩展测试校验不同来源的对照，不应合并称为全部经过原版逐字节比较。
