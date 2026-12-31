# vcftools-ng

[快速开始](README.zh-CN.md) | [English technical reference](TECHNICAL_REFERENCE.md) | [中文技术文档](TECHNICAL_REFERENCE.zh-CN.md)

vcftools-ng 是 VCFtools 0.1.17 的实验性高性能、输出兼容后继实现。

**[v1.0.2 — 统一线程预算与 BGZF 并行扫描](https://github.com/VensinMa/vcftools-ng/releases/tag/v1.0.2)**

省略 `--threads` 即可自动分配 CPU，使用 `--threads N` 可限制整个进程树的 CPU 数。
单个任务的可用预算相同时，默认和手动模式按同一规则决定读取线程数和分片数。
对符合条件的本地 BGZF VCF，即使没有索引，也能直接分块并行扫描整个文件。

[发布说明](docs/releases/v1.0.2.md) · [技术记录](docs/versions/v1.0.2.md) ·
[EPYC 正式版验收报告](benchmarks/results/v102-20261231/README.zh-CN.md)

正式版报告覆盖 412 个样本、11,230,392 条记录的四种输入重编码场景。
[线程扩展测试](benchmarks/results/threads-20261229/README.zh-CN.md)和
[计数启动调度复核](benchmarks/results/count-startup-20261231/README.zh-CN.md)
分别使用两个 `1.0.2-dev` 预发布程序，实测结果按各自的程序摘要归档。

## 上一版 v1.0.1 全量验收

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
从 v1.0.1 起，使用 `--keep` 或 `--remove` 筛选样本后，重编码的 VCF
会保留文本输入中的 `##FILTER` 声明顺序。

> **[开发性能基线](docs/server-baseline.zh-CN.md)**
>
> 开发版在同一台双路 AMD EPYC 7A23 服务器上使用相同输入和参数对比。
> 默认模式记录各版实际分配，手动模式对比相同的请求值。下方历史耗时和加速比
> 来自 Intel Core i9-14900KF 工作站。

v0.14.2 保留v0.14.1不可变能力规划器和精确科学结果契约，同时修复发布
构建中的I/O回退。便携包现在使用libdeflate 1.25与HTSlib 1.24；BCF采用
格式感知的严格解码/计算预算；Plain VCF只对不超过8 GiB、适合缓存的输入
使用mmap，更大文件自动使用有界、对齐的并行`pread`。同主机真实便携包
A/B在v0.13.0、v0.14.1和v0.14.2之间完成81/81精确输出门禁。相对v0.14.1，
完整数据实测BGZF最高提升1.67倍、Plain VCF最高1.35倍、BCF最高1.99倍。

v0.13.1 将精确兼容的直接文本内核扩展到位点保留/剔除、样本投影后的
counts/重编码、窗口 pi、Tajima's D 和逐位点/窗口 FST。Plain VCF 在
多线程以及 I/O 主导的单线程选择任务中采用自适应只读零拷贝范围。固定
230,000 位点矩阵完成 225/225 逐字节门禁，32线程 W03-W10 相对 Original
加速 8.17×–29.21×；完整 23,000 位点门禁完成 285/285，并包含独立 GATK
多等位 FST 工作负载。

v0.13.0 已加入科学输出事务式发布、日志与资源限制
加固，并默认输出更节省磁盘的 BGZF VCF。新的 ordered pipeline 会在运行
开始时一次编译不变的执行决策，将 DP/过滤样本扫描融合为一次，以 batch
连续块提交 VCF 文本，复用每个 BGZF worker 的压缩状态，并让 Plain VCF
worker 跨 shard 复用文件描述符。文本输入在严格总线程预算内采用偏向输入
阶段的自适应分配。便携构建已锁定 bcftools 1.24 与 HTSlib 1.24；完整数据
第一轮发布门禁已经 108/108 通过。v0.13.0 正式基准只采用这轮已验证的
单次时间；未完成的后续重复不会纳入任何公开计时结果。

全部科学结果先写入目标目录中的私有暂存文件，完成 flush、close 和写入
状态检查后才统一发布；运行失败会清理暂存文件并保留原有正式结果。日志
镜像写入失败只会关闭文件镜像，不会破坏 stderr 或科学输出。所有浮点参数
拒绝 NaN/Inf。自动与手动模式均遵守调度器、CPU 亲和性、cgroup 和硬件限制。
各阶段还受文件描述符上限约束。

v0.12.4 默认生成 `PREFIX.log`，记录完整命令、输入输出、过滤参数、线程
分配、资源使用、CSI/TBI 验证、自适应索引决定及原因、耗时、警告和最终
状态。`--log-file FILE` 可自定义路径，`--no-log-file` 只关闭日志文件；
科学数据 stdout 始终保持纯净。

v0.12.3 引入的完整彩色终端手册继续保留，可通过 `vcftools-ng --help`
查看全部支持参数、示例、输出后缀、组合限制和自适应后端策略。

完整 11,230,392 位点的四场景发布矩阵已经通过：
1/2/4/8/16/32 线程、每个配置五次重复，共 120/120 个 vcftools-ng
输出均与保留的 VCFtools 0.1.17 golden 逐字节一致。v0.12.2 复用了
v0.12.1 已锁定并重新校验哈希的 Original 时间与 golden，本轮没有重跑
Original。v0.12.4 不改变科学过滤、统计、输入调度或输出字节，因此继承
这组已锁定的正式发布矩阵，不将旧数据重新标成新跑基准。启用标准日志后
另外完成了 230 万位点三场景门禁，18 个场景/线程组合全部逐字节通过。

vcftools-ng 使用自适应、有序的输入分片和有界流水线：

- Plain VCF 在 1–2 线程时流式读取，3 线程及以上使用按完整记录边界
  对齐的并行字节范围；
- BGZF 完整重编码在 1 线程时流式读取。2 线程及以上时，符合条件的扫描可复用
  已验证的索引，或直接按本地 BGZF 块分片。通用流水线仍可按需构建索引。
- BCF 完整重编码即使存在 CSI 也使用流式路径，选择性区域查询才复用或
  构建索引；
- 输入、计算和有序输出可以重叠，结果顺序保持确定。
- 对带索引的 BGZF 输入，转写普通 VCF 时会用记录数和样本数估算输出量。
  每片目标约为 262,144 个基因型，折算为 256～8,192 行，另考虑线程数和染色体数。
  只有估算出的输出量需要增加分片时，才为每片预留最多 4 MiB 的初始空间。
  各片仍可按需增长。估算只影响调度，最后一个区间仍延伸到染色体末尾以外。
- 使用自动输入后端时，符合条件的全文件文本转普通 VCF 最多启用 32 个读取线程，
  优先使用同一节点的物理核。默认和手动预算遵循同一规则。样本和区间筛选、
  压缩输出不采用这项调整。普通 VCF 计数根据输入大小安排读取线程。日志分开记录启动预算
  `Effective threads`、收窄范围 `Text CPUs on one NUMA node` 和读取线程 `Input threads`。
- 压缩 BCF 流带基因型过滤、只输出普通 VCF 时，单线程顺序执行。
  2、3 线程时主线程读取一批记录，参与过滤与格式化，再按顺序写入。
  不超过 16 条的批次由主线程直接完成。4～7 线程时由读取线程解压，
  8 线程起增加并行解压。该路径在 24 个 CPU 时达到内部并发上限，
  包括读取和提交各 1 个、5 个解压线程、1 个 HTSlib 协调线程与 16 个计算线程。
  更大的请求仍按有效 CPU 预算记录在日志里。Linux 下若分配范围跨 NUMA 节点，
  在 HTSlib 启动线程前，进程会尝试从已分配的 CPU 中选出同一节点的 24 个独立
  物理核，并释放其余 CPU 的调度预留。若用户指定布局、拓扑不可用、协调不可用
  或单节点核数不足，则保留启动时的范围。日志会单独记录收窄后的 CPU 数。
  进程不修改内存策略。
- BCF 转写 VCF 时按顺序复制未修改的文本，依次保留原版字符串末字节、
  NUL 填充和缺失等位基因规则，避免每个样本都移动后续文本。
- 在符合条件的双等位二倍体位点统计中，如果前两个字段依次为 GT 和 DP，
  冒号前一两位十进制深度可直接读取，其他写法仍用严格解析器。
  深度和与平方和经整数溢出检查后可同时给出全宽和低 32 位结果。
  最多 2²² 个非负有符号 32 位深度之和可以精确转为双精度数，
  更多样本仍按原有顺序逐项累加。
- `--freq`、`--freq2`、`--counts`、`--missing-site`、
  `--site-depth`、`--site-mean-depth` 和 `--site-quality` 可以进入
  直接融合文本路径，避免构建中间 `bcf1_t`；
- v0.13.0 将同一个直接文本内核扩展到 Plain/BGZF VCF 重编码，
  七个常用过滤参数与统计、重编码可以共享一次扫描；v0.13.1 进一步加入
  位点/样本选择和紧凑的 pi、Tajima、FST 有序归约；v0.13.2 又加入完整
  十参数生产过滤、DeepVariant/GATK FORMAT缓存、FILTER/INFO/FT、pi整数
  范围累积、有界无索引BGZF批次、bitset LD、精确PCA SoA及有索引BCF diff；
  不支持的过滤、输入
  格式或分析会在发布任何输出前自动回退到通用兼容流水线；
- 乱序 shard 的待提交输出带有背压，内存不会随剩余文件无限增长。
- 不超过 8 GiB 的普通 VCF 可使用零拷贝只读映射。更大输入通常用有界、
  对齐的并行读取。Linux 单任务对非机械盘上的大文件做全量计数时，可将
  读取线程分散到使用不同三级缓存的物理核。本机每路 48 核，独占时该路径
  最多启用 64 个读取线程。读取线程按完成进度领取分片，
  对不超过 32 GiB 且至少有 8 个读取线程的计数任务复用 256 KiB 缓冲区，
  其余使用 1 MiB，单行超出容量时按需扩展。未采用该布局时，至少
  8 个读取线程可对当前用户拥有、缓存抽查全部命中且不超过 32 GiB 的文件
  使用只读映射。超过 32 GiB 的全文件计数采用分块读取。

GT 解析并不只支持常见的 `0/0`、`0/1`、`1/1`、`./.` 和对应相位形式。
真实 DeepVariant/GATK 子集还包含前置部分缺失、单倍体 `.`、相位调用和
等位编号 2–4 的多等位二倍体；Original 锁定的合成门禁另行覆盖反向杂合、
后置及相位部分缺失、有调用的单倍体和多位数字等位编号。三倍体及更高
倍体仍不进入统计兼容层：需要GT语义的命令会明确拒绝；只做位点过滤并
原样重编码VCF时，sample字段作为不透明文本保留，不会无意义解析倍性。

默认的 `--site-depth` 和 `--site-mean-depth` 精确保留 Original
VCFtools 0.1.17 的无符号32位回绕及退化 `-nan` 格式（OVI-013）。显式的
vcftools-ng 扩展 `--corrected-depth-arithmetic` 改用带溢出检查的64位累加，
并且必须与一个或两个位点深度输出同时使用。窗口 pi、Tajima's D、窗口
FST 和 LD 会拒绝位置倒退或染色体片段再次出现的输入；位点局部过滤和统计
仍按物理输入顺序处理。

### 性能结论的适用范围

加速比只对实际测试的工作负载成立。v0.13.1 已为位点/样本选择、窗口 pi、
Tajima's D 和 FST 增加单独的锁定矩阵；v0.13.2 另行记录LD、精确PCA、
有索引BCF diff、无索引BGZF及融合过滤A/B。PCA只观察到小幅提升，不会被
包装成普遍加速。v0.14.1新增同源码PGO A/B和完整数据单次精确重编码矩阵，
这些数值不是多次均值。严格预算下的低线程BCF仍受记录解码限制，只作为兼容
路径记录，不外推为普遍扩展结论。任何结果都不能外推到所有输入格式或存储
系统。固定的开发、候选版本和完整数据证据规则见
[代表性工作负载基准矩阵](docs/benchmark-workload-matrix.zh-CN.md)。

## 推荐安装方式

Linux x86_64 便携包解压后即可运行。`bin` 中只放 `vcftools-ng`；用于
自动构建 CSI 的私有 bcftools 放在 `libexec`。v1.0.2 便携构建同时
打包 bcftools 1.24、HTSlib 1.24 和所需的非 glibc 运行库。

```bash
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz
curl -LO https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
sha256sum -c vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256
tar -xzf vcftools-ng-v1.0.2-linux-x86_64.tar.gz
./vcftools-ng-v1.0.2-linux-x86_64/bin/vcftools-ng --version
```

解压前请用 [v1.0.2 校验文件](https://github.com/VensinMa/vcftools-ng/releases/download/v1.0.2/vcftools-ng-v1.0.2-linux-x86_64.tar.gz.sha256)
核对压缩包的 SHA-256。

便携包面向 glibc 2.17 或更高版本，在 CentOS 7 兼容的
manylinux2014 基线上构建。无需安装 CMake、编译器、Conda、系统
HTSlib 或系统 bcftools。解压后请保持 `bin`、`lib` 和 `libexec`
目录的相对位置不变。

## 正式版本演进与推荐使用方式

下表只列GitHub正式发布版本。开发中间版本继续保留在技术档案中，不与当前
使用说明混排。

| 版本 | 解决的问题 | 关键参数或行为 | 推荐方式 |
|---|---|---|---|
| [v0.9.0](docs/versions/v0.9.0.md) | 建立首个共享高性能扫描路径 | 核心位点过滤和统计 | 历史里程碑 |
| [v0.11.2](docs/releases/v0.11.2.md) | 扩展兼容范围与并行输入 | 个体/群体统计、LD/PCA、转换、diff、自动CSI | 历史兼容里程碑 |
| [v0.11.3](docs/releases/v0.11.3.md) | 修复低核心 `--counts` 回归 | 直接文本计数融合、自适应输入 | v0.13.0已经继承 |
| [v0.12.1](docs/releases/v0.12.1.md) | 减少重复位点解析并扩展精确重编码 | 融合位点输出、`--recode-vcf-gz` | 可兼容统计应在一次运行中组合 |
| [v0.12.2](docs/releases/v0.12.2.md) | 将按格式建索引改为按工作负载决策 | 默认自适应；高级 `--input-backend`；移除 `--no-auto-index` | 保持默认自动后端 |
| [v0.12.3](docs/releases/v0.12.3.md) | 改进过于简略的终端帮助 | `--help`、`NO_COLOR`、`CLICOLOR_FORCE` | 用 `--help` 查询组合和后缀 |
| [v0.12.4](docs/releases/v0.12.4.md) | 补齐标准运行日志 | 默认 `PREFIX.log`、`--log-file`、`--no-log-file` | 建议保留默认日志 |
| [v0.13.0](docs/releases/v0.13.0.md) | 避免大体积普通VCF的I/O压力和部分结果发布 | 事务式输出；`--recode`默认BGZF；`--recode-vcf`；严格线程预算 | 已由后续版本继承 |
| [v0.13.1](docs/releases/v0.13.1.md) | 消除常用选择和群体统计的通用流水线开销 | 直接位点/样本投影；pi/Tajima/FST归约；Plain VCF自适应零拷贝 | 历史性能里程碑 |
| [v0.14.1](docs/releases/v0.14.1.md) | 统一精确能力决策并减少无用解码与后处理 | 不可变 QueryPlan；按需 FORMAT；连续 LD；sample-major PCA；边界加固 | 已由v0.14.2继承 |
| [v0.14.2](docs/releases/v0.14.2.md) | 恢复便携版BGZF/BCF及超大Plain VCF性能 | libdeflate 1.25；BCF感知预算；8 GiB以内mmap、更大输入pread | 历史性能记录 |
| [v0.14.3](docs/releases/v0.14.3.md) | 修复输入和压缩线程合计超出 CPU 预算的问题 | Linux 下整个进程树共享 CPU 上限 | 历史版本 |
| [v1.0.0](docs/releases/v1.0.0.md) | 自动共享 CPU，优化 VCF 与 BCF 读取 | 同机全量核对，覆盖默认和手动预算 | 历史版本 |
| [v1.0.1](docs/releases/v1.0.1.md) | 选择样本时保留 VCF 头部顺序 | 四场景全量验收和 SNP、INDEL 对照 | 历史版本 |
| [v1.0.2](docs/releases/v1.0.2.md) | 统一读取线程分配规则，支持 BGZF 并行扫描 | 默认自动共享 CPU，手动可指定上限 | 推荐正式版 |

### CPU 预算

> **v1.0.2** 中，单个任务在相同可用预算下按同一规则分配读取线程和分片。
> 符合条件的全文件文本转普通 VCF 最多启用 32 个读取线程。小于 256 MiB 的普通 VCF
> 映射计数每 2 MiB 预留一个读取线程，先将上限限制在 8～48 之间，再按实际 CPU 和分片数
> 缩小。在双路服务器上，单进程计数会优先使用缓存集中的节点，前后两段分属
> 不同节点时可交错读取。较大输入可用全部物理核。默认计数在分片完成后还会
> 检查新加入的进程。若前 8 个读取线程都集中在同一路，后续线程可在分配范围内
> 分担到另一侧。日志可查看 `Count cache node`、`Count shard bands`、
> `Count readers redirected` 和 `Input threads`。程序不绑定内存。
> 全文件 BGZF VCF 扫描可按块切分，省去新建 CSI 的时间。大型 BGZF 计数满足条件时，
> 有无索引均可使用全部 SMT 线程。分片充足时，读取线程在不同的逻辑 CPU 上
> 启动，各自读完前三片后恢复到任务可用的 CPU 范围。日志可查看
> `BGZF count startup CPUs` 和 `Reader affinity skips`。
> 文本输入只写 BGZF VCF 时，如果任务跨两个
> NUMA 节点且压缩池足够大，程序会在已分配的物理核中按比例安排压缩和写出线程。
> `BGZF text output CPU targets` 记录可用目标数，实际启动数随输出量变化。
> [调度细节](docs/architecture/adaptive-input-backends.md#reader-budgets-and-placement)
> · [预发布版线程实测](benchmarks/results/threads-20261229/README.zh-CN.md)
> · [预发布版 BGZF 计数启动阶段复测](benchmarks/results/count-startup-20261231/README.zh-CN.md)

`--threads N` 或 `-t N` 以 N 为上限，同时遵守调度器、CPU 亲和性、cgroup
和硬件限额。Linux 在常见的 v2 和 v1 CPU 挂载点检查本进程所属目录及可见
上级目录的配额，非整数 CPU 配额向上取整。显式请求可以超过 128。主进程、
压缩线程和自动启动的 bcftools 子进程共用这一上限。等待 I/O 的线程可以重叠。

省略 `--threads` 时，v1.0.2 在 Linux 上优先使用物理核，通常最多
分配 128 个逻辑 CPU。只要有效用户、
继承的 CPU 掩码和应用 `-t` 之前的可用预算一致，独立命令就会自动协调。
不同终端启动的命令也可以相互识别，无需额外启动器或内存绑定。

- 手动任务登记实际可用的请求数，并发调度保留这一预算。优先选择空闲物理核，
  尽量放在同一 NUMA 节点，再选空闲的 SMT 线程，最后复用负载较低的逻辑
  CPU。资源紧张时允许范围重叠。默认任务分享可用资源，每个至少分到一个 CPU。
- 启动分配时若同组只有一条命令，且单个节点放不下所需的物理核，优先使用
  尽可能少的节点，在这些节点间均分。可用核较少的节点按实际容量分配。
  例如双路各 48 核的空闲服务器上，手动 64 线程通常分到每路 32 核。
  符合条件的文本输入转普通 VCF 任务会尽量在同一节点留出 32 个核供读取线程使用。
  发现其他任务后，优先把同一任务的 CPU 集中在同一节点，给后续任务留出空间。
- 默认任务先分享手动任务预留后剩余的物理核。若每个默认任务能分到的物理核
  不超过所有任务均分物理核时的三分之二，且还有空闲逻辑 CPU，可用 SMT
  补到均分值。在资源已被全部预留时，任务仍可共享 CPU 时间。
- BCF 索引分块统计和 BGZF 索引快速统计跨 NUMA 节点、且有至少 32 个读取
  线程时，程序可以按共享三级缓存分组。读取线程数按组内可用 CPU 数分配，
  每个线程可以在本组的可用 CPU 内调度。主线程仍保留进程启动时的分配范围。
  只使用一个节点、请求超过可用物理核数或缺少有效缓存拓扑时，沿用进程范围。
- 同组只有一条默认和一条手动命令，且手动请求少于可用物理核数时，
  两种命令都可以按缓存分组。默认索引扫描分到至少 32 个 CPU，需要用空闲
  SMT 线程补足时，若剩余物理核已跨多个节点，就在同等负载下优先补给
  本任务分到 CPU 较少的节点。在具有两个等宽节点、至少 64 个物理核且
  SMT2 完整可用的机器上，若一条手动命令占用至少三分之二且少于全部物理核，
  同时启动或后加入的默认索引统计可以使用与手动请求相同数量的逻辑 CPU。
  若可动态调整的大文件扫描先单独启动，新的手动任务加入时，原任务的读取线程
  也会按这一规则缩小 CPU 范围，等手动任务退出后恢复。
  例如在双路各 48 核的服务器上，手动 88 线程先启动，每路各拿到 44 核。
  默认任务可用每路余下的 4 个物理核和 40 个空闲 SMT 线程。两个命令可以共用
  物理核，分别在不同的硬件线程上执行。
- 其他情况下，加入已有任务的默认命令使用进程范围。手动预算总和仍小于
  可用物理核数时，跨节点的手动任务也能按缓存分组。只有默认任务会在
  分片间暂停或唤醒部分读取线程。其他任务加入后，长扫描可以让活动的读取线程共用
  更小的 CPU 范围，恢复完整分配时回到原缓存组。错峰加入的长任务可在启动
  范围内留出恢复并行度的余量。输出顺序与内存策略保持不变。
- 默认任务通常从开始分配起留出 3 ms 发现同批启动的命令，其中包括输入检查。
  支持映射的普通 VCF 计数采用 2 ms。若预计最多用一半物理核，可以跳过剩余等待。
  符合条件的无索引 BGZF 短计数采用 1 ms，并在分片完成后再次核对并发任务。
  发现同组任务后约每 0.5 ms 复查。若有新任务加入，再观察约 8 ms。
  已有任务预留 CPU 时缩至 4.5 ms。从开始分配起的总等待上限设为
  18 ms。纯默认任务同时启动时，首个任务完成选核后，其他任务可提前结束
  等待。手动任务跳过这一步。两种模式在竞争选核锁时都有
  12 ms 的重试时限。长任务在提交输出块时复查读取并发，间隔至少 4 ms。
  这些间隔不保证实际调度延迟，在百毫秒级短任务中也会影响相对耗时。
- 协调通过 Linux 的打开文件描述锁（OFD 锁）实现。用户运行目录或共享内存
  中的个人锁文件大小为零，不保存样本名、输入路径或进程号。进程退出或被
  强制终止后由内核释放锁。每组有 256 个登记位置。锁不可用或登记位置
  已满时，新增任务按本地资源规划，仍遵守自身的 CPU 限额。
  已有的 `compact` 和 `balanced` 放置策略会跳过协调。程序只修改自己的亲和性。
- 日志中的 `CPU group jobs` 和 `CPU group explicit` 分别记录启动时的总任务数
  和手动任务数。`Auto peers` 包含当前默认任务，`CPU allocation` 表示启动时
  的 CPU 范围。分组时 `Reader cache groups` 记录三级缓存组数。
  `Adaptive readers min` 是最低读取并发上限，不能用作利用率。
  `Reader CPU changes` 统计预留范围的调整次数。`Reader affinity skips` 记录
  调整失败或因外部限制而跳过的次数。

BCF 顺序读取时，独立位点统计在 1 至 7 个 CPU 下合并计算与格式化。
普通文件在 2、5、6、7 个 CPU 下可额外预读一批。8 个 CPU 起使用并行计算，
顺序读取统计阶段最多使用 20 个 CPU。该上限不改变用户预算或索引分块路径。
读取普通文件时，如果分到的 CPU 跨 NUMA 节点且一个节点容得下 20 个独立物理核，
并行统计会尝试在启动工作线程前收窄到该节点，退还多余预留，不会扩大已有的 CPU 范围。
样本过滤、复杂基因型和依赖全局状态的统计仍执行相应的通用计算。日志中的
`compute fused` 表示计算已经合并执行。

v1.0.2 仅在以下条件全部满足时才可自动使用全部可见逻辑 CPU，最多 192 个。

- Linux 启动协调可用，且启动时同组只有当前进程。
- 实际分配覆盖整个可见掩码，共 64–192 个逻辑 CPU。每个可见物理核都有
  两个可见的硬件线程（SMT2），单插槽也适用。
- 输入是非机械盘上可直接读取的 BGZF VCF 文件，有无索引均可。压缩文件大小除以可见逻辑 CPU
  数至少为 64 MiB。
- 自动输入后端可使用融合解析路径。仅运行 `--counts`，使用全部样本，不限定
  区间，不做频率、基因型或深度过滤。

触发例外时，日志会记录 `Automatic SMT: large BGZF counts`。最快档位随机器
和任务而变，比较时请同时查看 `Effective threads`。

### 推荐参数

- 保持默认 `--input-backend auto`。使用 `--chr` 选择整条染色体时，符合条件
  的位点统计可沿用 BGZF 快速解析。对于已有索引的 BCF，至少 4 线程时可并行
  解码、计算和格式化独立位点统计，再按序提交。流式读取、坐标筛选和依赖
  跨位点状态的分析按需保留通用路径。
- 默认 `--recode` 和 `--recode-vcf-gz` 共用索引文本 VCF 的样本筛选优化。
  支持的 FORMAT 布局在保留 50%～80% 样本时直接复制所选列，其他情况按计划
  选择严格投影或完整解析。压缩线程仍从总预算中预留。
- 使用 `--recode` 默认生成确定性 `.vcf.gz`；只有确实需要未压缩文件时才
  使用 `--recode-vcf`。
- 需要保留全部输入INFO时添加 `--recode-INFO-all`。除非明确不需要，建议
  保留默认的 `PREFIX.log`。

> **按存储介质选择输出方式**
>
> - 在空间充足的 SSD/NVMe 服务器上，如果下游要求普通 VCF，可使用
>   `--recode-vcf`。它省去压缩步骤，写入的数据量更大。哪种输出更快取决于
>   存储吞吐和可用 CPU。
> - 使用常规或低速HDD服务器时，推荐使用默认 `--recode`（或等价的显式参数
>   `--recode-vcf-gz`）生成BGZF `.vcf.gz`。输入也建议使用带有效TBI/CSI索引
>   的BGZF VCF，从输入和输出两端同时减少读写字节，避免超大Plain VCF成为
>   HDD吞吐瓶颈。
>
> 发布工作负载的同一科学结果，Plain VCF为59.43 GB，BGZF VCF为10.20 GB。
> 以上是硬件感知的推荐策略，不是对所有环境的绝对保证；共享存储、文件系统
> 缓存、压缩率和下游访问方式都可能改变两种模式的性能分界点。

过滤阈值取决于具体生物学项目，不是通用默认值。下面是发布基准实际测试的
七参数组合：

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 \
  --min-meanDP 7 --max-missing 0.9 --maf 0.1 \
  --recode --recode-INFO-all --out filtered
```

结果为 `filtered.recode.vcf.gz`，复现日志为 `filtered.log`。可以兼容的统计
应组合在一次扫描中：

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --freq --missing-site --site-mean-depth --out cohort
```

## 兼容性原则

VCFtools 0.1.17 是兼容性 oracle。只有通过完整文件 `cmp` 的工作负载
才称为“精确兼容”；数值接近或行数相同不能替代逐字节验证。

“精确兼容”和“性能更快”是两个独立结论：

- 精确兼容表示记录的真实工作负载与 Original golden 完全一致；
- 性能提升表示该参数所在的真实工作负载在基准主机上实测更快；
- 这不等于承诺所有硬件、文件系统、异常输入和任意参数组合都更快。

详细参数状态、证据等级、输入覆盖和兼容边界见
[参数兼容性与优化状态](docs/parameter-compatibility.md)。

## 已兼容并有真实性能证据的 Original 参数

主要参数组包括：

- 位点统计：`--freq`、`--freq2`、`--counts`、`--missing-site`、
  `--site-depth`、`--site-mean-depth`、`--site-quality`；
- 个体/HWE：`--depth`、`--missing-indv`、`--het`、`--hardy`；
- 群体统计：`--site-pi`、`--window-pi`、`--TajimaD`、
  `--weir-fst-pop` 及其窗口参数；
- LD/PCA：`--geno-r2`、LD 窗口参数、`--pca`、`--pca-no-norm`；
- 转换：`--recode`、`--recode-bcf`、`--recode-INFO-all`、
  `--stdout`；
- 常用位点、深度、缺失、MAF/MAC/HWE、染色体、位置、BED、
  thinning、非参考等位基因、FILTER/INFO Flag、基因型和样本过滤。

四种双文件 diff 输出都通过了完整文件门禁，其中
`--diff-site-discordance` 有独立真实性能基准；另外三种 diff 输出尚
未单独声明性能加速比。

## vcftools-ng 新增参数

下列参数在 Original VCFtools 0.1.17 中不存在：

| 参数 | 作用 |
|---|---|
| `--threads N`、`-t N` | 设置整个进程树的 CPU 上限，实际预算为 N 与可用限额中的较小值 |
| `--batch-size N` | 调整通用有界流水线批大小 |
| `--input FILE` | 自动识别 VCF/BGZF VCF/BCF 的输入别名 |
| `--compat exact` | 显式选择当前唯一的精确兼容模式 |
| `--input-backend auto\|stream\|plain\|indexed` | 自动选择或强制输入后端 |
| `--bcftools FILE` | 指定自适应策略判定值得构建 CSI 时使用的 bcftools |
| `--recode-vcf-gz` | 并行生成确定性的 BGZF 压缩 VCF |
| `--recode-vcf` | 在默认 `--recode` 改为 BGZF 后，显式生成未压缩 VCF |
| `--log-file FILE` | 自定义运行日志路径并覆盖写入 |
| `--no-log-file` | 关闭日志文件，但保留终端 stderr 信息 |

特别说明：Original 0.1.17 **没有** `--recode-vcf-gz`。该扩展通过将
解压后的内容与 Original `--recode` 逐字节比较来验证；不存在可供比较的
Original 压缩输出。

一次扫描同时生成多个统计输出也是 vcftools-ng 扩展；Original 通常需要
多次独立运行。

## Original 已知缺陷与有意边界

README 不会把 Original 的错误隐藏在“兼容”表述中：

- Original 的 BCF→VCF 路径会错误重写带引号逗号/等号的结构化 header，
  并具有特殊的缺失 GT（`-1/-1`）和 Character/String FORMAT
  尾字节/NUL 行为；`--compat exact` 为了逐字节一致会重现这些输出；
- Original 在 BCF 输入、基因型 masking 和 `--recode-bcf` 同时使用时
  会损坏基因型，vcftools-ng 会拒绝该组合；
- Original PCA 在存在缺失基因型时存在未定义/错位行为，精确 PCA 要求
  完整基因型（使用 `--max-missing 1`）；
- Original 的 `--non-ref-af-any` 单独使用时不生效，以及 diff 对部分
  缺失二倍体的行为，在精确模式中作为可观察兼容语义保留；
- 当前快速路径不支持多倍体 GT。

未来如果增加标准修正版行为，必须使用明确的新模式，不能静默改变
`--compat exact`。

独立的 [Original VCFtools 0.1.17 已知问题档案](docs/original-vcftools-0.1.17-known-issues.md)
持续记录每项问题的触发条件、Original 实际输出、vcftools-ng 处理策略和
回归证据。

## 命令行帮助

运行 `vcftools-ng -h` 或 `vcftools-ng --help` 可以查看完整终端手册，
其中包含基础示例、所有已支持参数的用途、输出文件后缀、参数组合限制和
自适应输入/索引策略。

交互式终端会为分组标题、参数、示例和重要提示自动着色；通过管道或重定向
保存时仍输出无 ANSI 转义码的纯文本：

```bash
vcftools-ng --help
vcftools-ng --help > vcftools-ng-help.txt
NO_COLOR=1 vcftools-ng --help
CLICOLOR_FORCE=1 vcftools-ng --help
```

## 标准运行日志

普通运行默认生成 `PREFIX.log`，延续 Original VCFtools 的输出前缀习惯，
并增加完整的复现元数据：

| 调用方式 | 日志行为 |
|---|---|
| `--out subset` | 覆盖写入 `subset.log` |
| `--out results/sample` | 覆盖写入 `results/sample.log` |
| 未指定 `--out` | 覆盖写入 `out.log` |
| `--log-file FILE` | 覆盖写入用户指定路径 |
| `--no-log-file` | 不生成日志文件，但终端信息仍写入 stderr |

终端与日志文件由同一个中心 logger 输出完全相同的诊断信息。使用
`--recode --stdout` 时，VCF 字节只进入 stdout；日志始终只进入 stderr
和日志文件，不会污染 VCF。

日志记录完整命令、工作目录、开始/结束时间、输入格式/大小/存储类型、
已有 TBI/CSI 及验证结果、自适应索引决定和原因、建索引线程数与耗时、
实际输入 backend、各阶段线程分配、执行内核/组件、高层阶段耗时、全部输出
和过滤参数、样本/位点数、输出大小、wall/CPU 时间、峰值 RSS、警告、错误
和最终退出状态。已有有效
索引即使本次策略决定不使用，也会被明确记录并保留，绝不删除或覆盖。

```bash
vcftools-ng --gzvcf input.vcf.gz --threads 24 \
  --recode --out subset
# 数据：subset.recode.vcf.gz
# 日志：subset.log

vcftools-ng --gzvcf input.vcf.gz --counts \
  --log-file logs/counts-run.log --out counts
```

## 使用示例

```bash
./bin/vcftools-ng \
  --bcf input.bcf \
  --threads 16 \
  --min-alleles 2 --max-alleles 2 \
  --minGQ 10 --minQ 30 --min-meanDP 7 \
  --max-missing 0.9 --maf 0.1 \
  --recode --recode-INFO-all \
  --out results/filtered
```

### VCF 重编码输出

从 v0.13.0 源码候选版开始，`--recode` 默认直接写出 BGZF VCF；
`--recode-vcf-gz` 是同一输出的显式别名，两者都不会生成未压缩中间
文件。只有明确需要普通 VCF 文件时才使用新增的 `--recode-vcf`。

| 项目 | 行为 |
|---|---|
| 支持的输入 | `--vcf`、`--gzvcf`、`--bcf` 或自动识别的 `--input` |
| 默认压缩输出 | `--recode` 或 `--recode-vcf-gz` |
| 显式普通 VCF | `--recode-vcf` |
| 输出文件名 | `PREFIX.recode.vcf.gz`，`PREFIX` 来自 `--out` |
| INFO 字段 | 添加 `--recode-INFO-all` 以保留输入中的全部 INFO |
| 压缩方式 | 使用有效 `--threads` 预算的确定性 BGZF 压缩 |
| 输出索引 | 不会自动创建 |
| 兼容性 | 解压内容与 Original `--recode` 做逐字节比较 |

```bash
vcftools-ng \
  --gzvcf input.vcf.gz \
  --threads 24 \
  --min-alleles 2 --max-alleles 2 \
  --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 \
  --min-meanDP 10 --max-missing 0.9 --maf 0.1 \
  --recode-vcf-gz --recode-INFO-all \
  --out subset
```

该命令生成：

```text
subset.recode.vcf.gz
```

如果确实同时需要未压缩和 BGZF 两种文件，可同时指定
`--recode-vcf` 与 `--recode-vcf-gz`：

```bash
vcftools-ng \
  --gzvcf input.vcf.gz \
  --threads 24 \
  --recode-vcf --recode-vcf-gz --recode-INFO-all \
  --out subset
```

第二条命令只执行一次过滤、解码和 VCF 格式化，同时写出：

```text
subset.recode.vcf
subset.recode.vcf.gz
```

同时写两种格式会增加输出 I/O 和压缩工作。为保持兼容，
`--recode --stdout` 仍输出普通 VCF stdout，不能再组合文件型 BGZF 输出。

在已经测试的线程数下，压缩输出字节保持确定性；解压后的 VCF 已经与
Original VCFtools 0.1.17 的 `--recode` 输出通过完整文件逐字节比较。
Original 本身没有 `--recode-vcf-gz` 参数。目前尚未记录严格同条件的
`--recode` 与 `--recode-vcf-gz` 性能对照。

如果下游需要索引访问，可在过滤完成后创建 TBI：

```bash
bcftools index --tbi --threads 24 subset.recode.vcf.gz
```

Plain VCF 不能建立 CSI/TBI，因为索引使用 BGZF 虚拟偏移。已有有效
`.csi`/`.tbi` 会被独立验证并保留；vcftools-ng 不覆盖用户已有索引。
使用自动输入后端时，从 2 线程起，符合条件的全文件重编码和位点统计
可直接对无索引的本地 BGZF VCF 分块。BCF 完整重编码即使存在 CSI
也使用流式读取。BGZF 和 BCF 区域查询可复用或构建索引。通用流水线中
的紧凑型全文件统计从 4 线程起可复用有效索引。`--no-auto-index` 已移除。
`--input-backend stream|indexed` 仍可用于高级诊断和显式覆盖。

**以下为原 Intel Core i9-14900KF 工作站的历史基准结果**

## v0.14.2 统一便携包 A/B

同主机、同输出对比使用真实v0.13.0、v0.14.1和v0.14.2便携包，首轮81/81
项全部通过精确门禁。下表是最终v0.14.2程序wall time（秒）；每行运行一次，
5%以内视为基本持平。`sync -f`后的durable时间、CPU、RSS和哈希见
[完整记录](benchmarks/results/full-unified-v0142-ab/README.zh-CN.md)。

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 214.43 | 151.02 | 77.44 | 40.72 | 34.21 | 31.68 | 26.07 | 28.84 | 28.25 |
| Plain VCF | 214.12 | 97.63 | 53.83 | 32.51 | 27.42 | 32.05 | 29.65 | 32.72 | 31.72 |
| BCF自适应stream | 551.39 | 470.46 | 237.79 | 98.22 | 67.59 | 52.30 | 45.45 | 44.27 | 50.43 |

相对v0.14.1，BGZF最高提升1.67倍、Plain VCF最高1.35倍、BCF最高1.99倍。
v0.13.0在请求BCF 1/2线程时超出声明线程预算，因此这两行不作为严格预算
基线。

## v0.14.1 完整数据发布结果

完整11,230,392位点的36个首轮配置全部通过完整文件比较。Original 0.1.17
没有重跑；运行前先重新验证v0.12.1锁定golden和单次时间对应输入的大小与
SHA-256。下表为wall time（秒），不是多次均值。

| 输入 | Original | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 2267.88 | 203.72 | 146.86 | 75.48 | 44.36 | 33.47 | 34.06 | 32.43 | 30.93 | 32.84 |
| BGZF + automatic CSI | 2267.88 | 206.13 | 248.91 | 132.26 | 98.61 | 89.97 | 89.53 | 89.16 | 87.79 | 86.22 |
| Plain VCF | 2092.91 | 204.35 | 97.04 | 58.69 | 44.39 | 42.13 | 43.62 | 41.89 | 42.52 | 41.69 |
| BCF自适应stream | 1943.47 | 549.11 | 466.67 | 466.99 | 120.01 | 62.82 | 50.46 | 44.36 | 43.67 | 45.00 |

相对VCFtools 0.1.17的加速倍率：

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF + TBI | 11.13× | 15.44× | 30.05× | 51.12× | 67.76× | 66.58× | 69.93× | 73.32× | 69.06× |
| BGZF + automatic CSI | 11.00× | 9.11× | 17.15× | 23.00× | 25.21× | 25.33× | 25.44× | 25.83× | 26.30× |
| Plain VCF | 10.24× | 21.57× | 35.66× | 47.15× | 49.68× | 47.98× | 49.96× | 49.22× | 50.20× |
| BCF自适应stream | 3.54× | 4.16× | 4.16× | 16.19× | 30.94× | 38.52× | 43.81× | 44.50× | 43.19× |

automatic CSI时间包含bcftools 1.24建索引。CPU、RSS、backend、哈希和固定
runner见[完整数据记录](benchmarks/results/final-full-v0141/README.zh-CN.md)。

## 已合并进 v0.14.1 的 v0.13.2 开发证据

未正式发布的v0.13.2开发阶段使用固定23k真实子集做精确门禁，使用固定
230k SSD子集与v0.13.1做稳定A/B。v0.14.1保留这些证据，并在技术记录中
加入后续230万和完整1123万发布门禁。

| 工作负载 | 线程 | v0.13.1 | v0.13.2 | 提升 |
|---|---:|---:|---:|---:|
| 生产十参数counts | 1 | 6.73秒 | 3.21秒 | 2.10× |
| 生产十参数counts | 8 | 1.22秒 | 0.43秒 | 2.84× |
| 生产十参数counts | 16 | 0.92秒 | 0.33秒 | 2.79× |
| 生产十参数counts | 32 | 0.57秒 | 0.20秒 | 2.85× |
| 位点FILTER counts | 1 | 6.70秒 | 1.13秒 | 5.93× |
| 位点FILTER counts | 32 | 0.54秒 | 0.11秒 | 4.91× |
| 无索引BGZF十参数 | 8 | 6.63秒 | 0.72秒 | 9.21× |
| 无索引BGZF十参数 | 32 | 6.66秒 | 0.79秒 | 8.43× |

pair-dense 23k LD在1线程由2.52秒降到1.13秒，32线程由0.18秒降到
0.11秒。100k有索引BCF site discordance在2线程由30.12秒降到15.83秒，
32线程由8.94秒降到2.00秒。精确PCA在有效的低缺失数据上只提升约2%–4%，
高线程基本持平。

[v0.13.2固定门禁与证据](benchmarks/results/v0132-development-gate/README.md)
保存oracle哈希、环境、安全测试、PGO结果和固定runner。

## v0.13.1 选择与群体统计性能

固定 SSD/NVMe 矩阵使用 230,000 个真实位点和 412 个样本。Original
VCFtools 0.1.17 只运行一次并永久保留逐字节 oracle；vcftools-ng 在
1/4/8/16/32线程各运行三次，下表为 wall time 中位数（秒）。225/225 个
结果全部通过完整逐字节比较。

| 工作负载 | Original | 1 | 4 | 8 | 16 | 32 | 32线程加速 |
|---|---:|---:|---:|---:|---:|---:|---:|
| W03 保留1%排序位点 | 1.00 | 0.26 | 0.15 | 0.14 | 0.13 | 0.12 | 8.33× |
| W05 保留50%样本并counts | 3.94 | 1.61 | 0.45 | 0.27 | 0.22 | 0.15 | 26.27× |
| W07 重叠窗口pi | 4.16 | 2.68 | 0.66 | 0.38 | 0.32 | 0.20 | 20.80× |
| W09 大群体对site FST | 4.55 | 2.58 | 0.70 | 0.39 | 0.33 | 0.22 | 20.68× |
| W10 二等位window FST | 4.55 | 2.60 | 0.71 | 0.41 | 0.33 | 0.21 | 21.67× |

完整15个工作负载、输入/oracle哈希、CPU/RSS记录和固定runner见
[v0.13.1 230k报告](benchmarks/results/workload-matrix-230k-v0130/RESULTS.zh-CN.md)。
映射的Plain VCF页面属于可回收文件页，但Linux峰值RSS可能接近已访问的
输入大小，因此仍需结合存储介质和内存压力解释。

## v0.13.0 完整数据第一轮性能

全量发布工作负载使用七个真实项目过滤参数并保留全部 INFO。下表是32 CPU
主机上通过门禁的第一轮 application wall time（秒），属于单次实测而非
多轮均值。Original 继续使用 v0.12.1 已锁定并校验哈希的基线，本轮没有
重跑。4种输入、3种输出/存储方式和9个线程档位共108/108项完整内容验证
全部通过。

### SSD 输出未压缩 VCF（`--recode-vcf`）

| 输入 | Original | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 2267.88 | 243.46 | 166.44 | 85.78 | 44.09 | 34.27 | 28.50 | 27.69 | 29.28 | 28.50 |
| BGZF VCF + 自动 CSI | 2267.88 | 241.42 | 264.60 | 140.10 | 100.80 | 91.84 | 85.66 | 82.55 | 87.44 | 85.75 |
| Plain VCF | 2092.91 | 241.25 | 126.93 | 69.34 | 42.25 | 41.53 | 41.99 | 40.01 | 40.39 | 40.70 |
| BCF 自适应 | 1943.47 | 317.31 | 159.73 | 160.44 | 82.43 | 48.10 | 43.13 | 35.91 | 35.65 | 37.02 |

生成等价格式未压缩 VCF 时，相对 VCFtools 0.1.17 的加速倍率：

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 9.32× | 13.63× | 26.44× | 51.44× | 66.18× | 79.57× | 81.90× | 77.45× | 79.57× |
| BGZF VCF + 自动 CSI | 9.39× | 8.57× | 16.19× | 22.50× | 24.69× | 26.48× | 27.47× | 25.94× | 26.45× |
| Plain VCF | 8.68× | 16.49× | 30.18× | 49.54× | 50.39× | 49.84× | 52.30× | 51.81× | 51.42× |
| BCF 自适应 | 6.12× | 12.17× | 12.11× | 23.58× | 40.40× | 45.06× | 54.12× | 54.52× | 52.50× |

### SSD 输出 BGZF VCF（`--recode` 或 `--recode-vcf-gz`）

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1229.88 | 528.12 | 270.56 | 150.06 | 114.85 | 91.27 | 72.80 | 72.04 | 71.30 |
| BGZF VCF + 自动 CSI | 1221.37 | 622.72 | 324.19 | 205.69 | 171.43 | 149.57 | 128.60 | 127.71 | 128.74 |
| Plain VCF | 1018.63 | 509.09 | 257.79 | 134.33 | 104.59 | 87.78 | 66.65 | 67.24 | 67.14 |
| BCF 自适应 | 1019.48 | 511.56 | 265.43 | 160.21 | 123.11 | 98.45 | 83.54 | 80.16 | 81.39 |

相对 Original VCFtools 0.1.17 普通 VCF 工作流的端到端加速倍率：

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1.84× | 4.29× | 8.38× | 15.11× | 19.75× | 24.85× | 31.15× | 31.48× | 31.81× |
| BGZF VCF + 自动 CSI | 1.86× | 3.64× | 7.00× | 11.03× | 13.23× | 15.16× | 17.64× | 17.76× | 17.62× |
| Plain VCF | 2.05× | 4.11× | 8.12× | 15.58× | 20.01× | 23.84× | 31.40× | 31.13× | 31.17× |
| BCF 自适应 | 1.91× | 3.80× | 7.32× | 12.13× | 15.79× | 19.74× | 23.26× | 24.24× | 23.88× |

### HDD 同一物理磁盘输入并输出 BGZF VCF

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1322.12 | 524.01 | 270.81 | 152.87 | 115.65 | 95.05 | 73.03 | 72.35 | 71.47 |
| BGZF VCF + 自动 CSI | 1225.84 | 626.17 | 326.51 | 209.94 | 174.60 | 150.75 | 129.77 | 130.50 | 128.87 |
| Plain VCF | 1076.97 | 823.98 | 826.74 | 869.95 | 883.69 | 909.75 | 997.62 | 1029.14 | 1059.79 |
| BCF 自适应 | 1065.09 | 514.18 | 265.73 | 160.99 | 123.46 | 98.92 | 84.01 | 80.37 | 81.93 |

相对锁定Original普通VCF工作流的参考加速倍率：

| 输入 | 1 | 2 | 4 | 8 | 12 | 16 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BGZF VCF + TBI | 1.72× | 4.33× | 8.37× | 14.84× | 19.61× | 23.86× | 31.05× | 31.35× | 31.73× |
| BGZF VCF + 自动 CSI | 1.85× | 3.62× | 6.95× | 10.80× | 12.99× | 15.04× | 17.48× | 17.38× | 17.60× |
| Plain VCF | 1.94× | 2.54× | 2.53× | 2.41× | 2.37× | 2.30× | 2.10× | 2.03× | 1.97× |
| BCF 自适应 | 1.82× | 3.78× | 7.31× | 12.07× | 15.74× | 19.65× | 23.13× | 24.18× | 23.72× |

SSD BGZF 倍率比较的是同一过滤任务的完成时间，但输出编码不同：Original
写普通 VCF，vcftools-ng 写 BGZF；解压后的科学内容等价。59.43 GB 普通
VCF 压缩后为10.20 GB，减少82.8%。自动 CSI 行包含新建索引耗时。HDD
表按你的要求继续使用SSD上的Original基线，因此倍率同时包含输出编码和
存储设备差异，不属于受控的同盘比较。Plain VCF 在机械硬盘同盘读写时受到
I/O 上限约束，高线程反而变慢；该结果被如实保留。

## 从源码构建

源码构建需要 CMake、C++20 编译器、HTSlib、LAPACK、zlib 和 POSIX
threads：

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DHTSLIB_ROOT=/path/to/htslib
cmake --build build -j
cmake --install build --prefix /path/to/install-prefix
ctest --test-dir build --output-on-failure
```

## 测试与复现

- 固定开发测试流程：
  [docs/benchmark-workflow.md](docs/benchmark-workflow.md)
- 固定发布流程：
  [docs/release-workflow.md](docs/release-workflow.md)
- 三场景开发门禁：
  [benchmarks/run-development-gate.sh](benchmarks/run-development-gate.sh)
  （BGZF VCF + TBI、Plain VCF、BCF 自适应流式全扫描路径）
- v0.12.2 完整四场景发布驱动：
  [benchmarks/run-v0122-full-release-matrix.sh](benchmarks/run-v0122-full-release-matrix.sh)
- v0.12.4 技术记录：
  [docs/versions/v0.12.4.md](docs/versions/v0.12.4.md)
- v0.12.4 启用日志后的三场景门禁：
  [benchmarks/results/development-v0124-logging-final/README.md](benchmarks/results/development-v0124-logging-final/README.md)
- v0.13.0 输入/输出/存储完整数据发布门禁：
  [benchmarks/results/v0130-input-output-storage/README.md](benchmarks/results/v0130-input-output-storage/README.md)
- v0.13.1 技术记录：
  [docs/versions/v0.13.1.md](docs/versions/v0.13.1.md)
- v0.13.1 选择/群体统计矩阵：
  [benchmarks/results/workload-matrix-230k-v0130/RESULTS.zh-CN.md](benchmarks/results/workload-matrix-230k-v0130/RESULTS.zh-CN.md)
- v0.13.2 技术记录：
  [docs/versions/v0.13.2.md](docs/versions/v0.13.2.md)
- v0.13.2 固定开发门禁：
  [benchmarks/results/v0132-development-gate/README.md](benchmarks/results/v0132-development-gate/README.md)
- v0.14.1 技术记录：
  [docs/versions/v0.14.1.md](docs/versions/v0.14.1.md)
- v0.14.1 完整数据发布驱动：
  [benchmarks/run-v0141-full-release-matrix.sh](benchmarks/run-v0141-full-release-matrix.sh)
- v0.14.2 技术记录：
  [docs/versions/v0.14.2.md](docs/versions/v0.14.2.md)
- v0.14.2 统一便携包 A/B：
  [benchmarks/results/full-unified-v0142-ab/README.zh-CN.md](benchmarks/results/full-unified-v0142-ab/README.zh-CN.md)
- 参数兼容矩阵：
  [docs/parameter-compatibility.md](docs/parameter-compatibility.md)
- 版本历史：
  [docs/VERSION_HISTORY.md](docs/VERSION_HISTORY.md)

大体积真实输入和 Original golden 保留在基准主机本地；其大小、SHA-256、
命令、环境、时间、CPU、RSS 和精简结果表会随版本记录提交到 master。
