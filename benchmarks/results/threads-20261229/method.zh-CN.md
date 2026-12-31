# 线程实验的复现方法

主测试版的便携可执行文件 SHA-256 以 `a90a394a` 开头。当前源码已包含[大型 BGZF 计数的启动调度](../count-startup-20261231/README.zh-CN.md)。要重建主测试版及以下派生对照，请在独立副本的仓库根目录先执行 `git apply --reverse --unidiff-zero benchmarks/results/count-startup-20261231/startup.patch`，并用 `sha256sum -c benchmarks/results/threads-20261229/source.sha256` 核验。启动补丁只涉及三个运行文件和一项测试。

为复核首批出现的差异，额外对同一主测试版做了两组检查。[BCF 中间档复查](bcf-mid-followup/manifest.json)覆盖 46、47、48、49、72、76、96 线程及默认档。[全量计数复查](high-recheck/manifest.json)覆盖带索引 BGZF 和 BCF 的默认、96、192 线程。均按原先测量规则每档 31 次。 后一批出现默认与 96 线程的 BCF 中位耗时差超过 5%，因此再固定这两档，分别在[主测试版](bcf-budget/manifest.json)和[当前版](../count-startup-20261231/bcf-budget/manifest.json)各做 63 对顺序交替测试。

这组测试使用双路 AMD EPYC 7A23 的完整 CPU 集合。每颗 CPU 有 48 个物理核，每核有两个硬件线程。程序可以使用 0–191 号逻辑 CPU。保留既有 NUMA 内存策略，测试脚本不做内存绑定或系统级缓存清理。每个命令单独启动，继承 BLAS 和 OpenMP 的单线程设置。

## 输入和参照

三组数据均含 412 个样本。23 万、230 万和 11,230,392 条记录分别对应 `small`、`medium`、`full`。每组的索引与无索引 BGZF 场景共享相同的 VCF 内容。无索引场景为每次命令新建一个临时入口，使相邻目录中没有同名索引。命令退出后还会检查该路径是否产生了 CSI。

每组使用下列 11 个本地文件。真实数据、样本名、包含本地路径的日志和校验回执不随报告分发。

```text
data.vcf       data.vcf.gz       data.vcf.gz.tbi    data.bcf    data.bcf.csi
vcf-counts.tsv    gzvcf-counts.tsv    bcf-counts.tsv
vcf-recode.vcf    gzvcf-recode.vcf    bcf-recode.vcf
```

[测试脚本](../../run-thread-stability.py) 从历史结果中读取摘要锁。23 万条记录沿用服务器基线，230 万条记录使用子集验收与计数存档，全量过滤使用 v1.0.1 发布时按输入格式独立生成的 VCFtools 0.1.17 输出。全量计数使用已核对的一致性存档。运行前逐个计算 SHA-256，每组扫描前后检查文件身份、大小和时间戳。

## 测量

- `counts` 使用 `--counts`。另两个任务共同使用 `--min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 --min-meanDP 7 --max-missing 0.9 --maf 0.1 --recode-INFO-all`。普通 VCF 用 `--recode-vcf`，压缩 VCF 用 `--recode`。统一关闭文件日志。
- 同一输入、任务和版本先用 96 线程预热一次。每轮让默认与手动 96 线程相邻运行，奇数轮先默认，偶数轮先手动。其余线程档使用固定种子打乱。版本交错的组在相邻批次交换先后。按输入格式分组，减少不同文件互相挤出缓存的影响。
- 使用单调时钟从启动进程前量到 `wait4` 返回，包含启动、输入、解析、计算和写入 tmpfs，未测持久化刷盘。计时后对普通输出分段执行 `cmp`。对 BGZF 输出先解压再比较，同时检查同组内压缩文件的 SHA-256 是否稳定。预热轮也核对内容。
- `runs.tsv` 保存逐次结果。编号 0 的重复为预热轮。中位数、极值和相对中位绝对偏差仅使用正式轮次。`summary.tsv` 的 `vs_lower_pct` 用当前耗时中位数除以所有已测更低档中最短的中位数再减一，正值表示变慢。默认档与全部手动档中耗时最短的档位比较。
- 偶发且耗时差不超过 5% 时，按正常波动处理。某一档中位耗时增加超过 5% 时，查看逐轮变化、实际执行计划和独立复测。192 线程是这台机器的逻辑 CPU 总数，实际读取和计算仍可使用较小的线程池。测试脚本为该档另设 10% 的告警线，5%～10% 的差距也单列复核。阈值只用于筛查，不能替代统计检验。所有轮次均保留。
- [三种文本输入写普通 VCF](recode-crossover/manifest.json)的 42 个设置各测 13 轮，包含 9～15 线程。无索引 BGZF [同档复测](recode-range-check/manifest.json)保留全部设置，各测 25 轮。两批分别计算，以免某个低线程档的单次波动影响所有更高档的比较。
- [带索引 BGZF 重编码复测](recode-index-check/manifest.json)在原计划的 49、52、57、72 线程等档位之外，加入首轮超过 5% 的比较及其对照档，包含 17、21、22、25、31、65、88 和 95 线程。每档独立测 31 轮。复测时仍用首轮确定的那对线程数比较，避免改换基准。
- [同档复测](rechecks.tsv)保留主测试中超过 5% 的原始对照，默认相对同预算手动档快或慢超过 5% 也会列入。固定原来的两个线程档，按各批次的 UTC 时间列出后续使用同一开发版、输入、任务参数及目标预算的全部可比结果。“后续”指另一次完整测试中也包含这两档，各批轮数可以不同。不会因为某次复测出现更快的档位而改换分母。没有复测时只保留原行。表中每一行都能用对应批次的逐次结果重算。
- `pairs.tsv` 按轮给出默认相对 96 线程的耗时差和相同预算下的计划对比。程序启用全 SMT 时，用手动 192 线程核对相同预算。普通 VCF 计数按缓存位置选择单路 48 核时，与手动 48 线程核对。计划包含启动时的 CPU 集合、有效预算、输入与计算线程、HTSlib、压缩池、独立写入线程、读取路径、分片、索引、读取阶段及压缩阶段的 CPU 组。单个阶段可能进一步缩小掩码。以相同预算的手动耗时为分母，离线报告分开统计快于 5%、±5% 内和慢于 5% 的次数。
- [BCF 切换点](bcf-crossover/manifest.json)逐一测试 1～16 线程，并覆盖压缩任务大小、写入方式、CPU 分配的切换点及其相邻档位。[VCF 切换点](text-crossover/manifest.json)另测普通 VCF 和两种 BGZF 输入。预先指定的切换点测试和常规线程矩阵分别计时。
- 为了避免常见的倍增序列漏掉中间的减速，另对 23 万条 BCF 逐档测试[普通 VCF 输出的 1～32 线程](bcf-plain-mid/manifest.json)和[压缩 VCF 输出的 16～96 线程](bcf-mid/manifest.json)。这两组均包含默认和手动 96。两组与前一项的重叠档位各自保留。无索引 BGZF 转压缩 VCF 另做 [25 轮独立复测](confirm-unindexed/manifest.json)，覆盖默认、64、95、96、97、128 和 192 线程。
- 开发过程中曾观察到 84 线程相对 83 线程超过 5% 的波动。为检查同一程序在这段区间的表现，对 80～88 线程[重测 31 轮](confirm-84/manifest.json)，同时包含默认和 96 线程。用 230 万条输入[补测 7 轮](confirm-84-medium/manifest.json)，重点看 83 和 84 线程。不同规模、不同轮数分别汇总。
- 对 23 万条数据另测[四种输入的计数](counts-crossover/manifest.json)和[三种文本输入写普通 VCF](recode-crossover/manifest.json)。覆盖物理核占满前后、单节点转双节点、并行读取上限附近的档位。每个任务都以同批测试中更低线程档的最佳中位耗时为对照。
- [计数复测](counts-confirm/manifest.json)对高线程档重复 41 轮。[普通重编码复测](recode-local/manifest.json)对三种文本输入逐档覆盖 48～64 线程，并复查 24、32、96、128、192 和默认预算。
- [普通和 BGZF 两种 VCF 的 NUMA 对照](../../check-text-placement.py)在 49、50、56、59、60、62 线程分别测三种 CPU 分配。host 让程序在整机允许范围内选择，even 和 room 通过子进程继承的可用 CPU 集合控制布局。两者分别尽量平分到两路、保留 32 个同节点核，允许的物理核总数相等。每种布局各预热一次，每轮随机调整顺序，随后 13 轮计入中位耗时。全程不改变内存策略。
- [CPU 分配测试](../../check-bcf-placement.py)为独立子进程设置完整、单节点、非连续或仅含同核第二个硬件线程的可用集合。整机覆盖 48、49、50、56、63、64、96、128、192 线程和默认值。另在预先限制的双节点集合上检查 43 到 44 线程时是否按计划开始分组。程序启动后每隔约 5 毫秒读取各线程的实际 CPU 亲和性。需要分组时，每个压缩和独立写出线程只能使用一个单独的物理核，并与读取计算组互斥。扩容期间也检查重叠，只有完整观察到全部 CPU 的采样计入 samples 列。所有 CPU 必须位于进程初始预算内。测试核对原始压缩字节和解压结果。普通计时任务不运行这项采样。
- [多进程测试](../../check-thread-sharing.py)用管道同时放行 2、4 或 8 个默认计数进程。混合测试先启动手动 96 线程的普通 VCF 重编码，再启动默认计数。另将两个命令都限制在 96 个物理核上，先启动手动 64 线程的 BCF 压缩，再启动默认计数，验证读取和压缩使用的两组 CPU 都保留给第一个任务。按实际机器的核编号验证分配是否重叠，并对每个输出进行字节比较。超过登记窗口才到达的进程会按当时的剩余资源处理。

<a id="count-windows"></a>

## 大文件全量计数的读取方式

[读取对照脚本](../../check-count-windows.py)使用同一个开发版程序、同一份 11,230,392 条记录的普通 VCF 和同一个计数标准文件。每档先各预热一次，此后每轮交换两条命令的先后顺序。8 线程做 6 轮，16 线程做 12 轮，手动 96 线程和默认各做 24 轮。一条命令沿用默认读取方式，另一条命令只给子进程设置 `VCFTOOLS_NG_TEST_PLAIN_ACCESS=mmap`。正常使用和主测试均不设置该变量。

脚本核对实际读取方式、CPU 集合、读取线程的目标核集合、分片数与输出内容。两种读法在本机的默认和 96 线程档均使用 64 个读取线程。默认分块读取时，空闲线程领取下一片并复用 1 MiB 读取缓冲区。等待提交的计数结果上限为读取线程数的三倍。强制映射时，线程轮流承担固定的分片，沿用映射方式的队列。这项实验比较两套完整读法，无法把差异全部归因于单次系统调用。[逐次计时](windows-runs.tsv)包含预热，[汇总](windows-summary.tsv)剔除预热，在排序后的 N 项中用向上取整的第 0.9N 项计算 P90。测试不清空系统缓存，不能外推冷盘读速。

[全文件低线程复测](counts-low-full/summary.tsv)增加普通 VCF 在 4、8 线程下各 7 轮独立测量。[高线程复测](counts-high-full/summary.tsv)为四种输入的默认、96、128 和 192 线程分别补测 31 轮。另对[230 万条](plain-medium/summary.tsv)和[全量普通 VCF](plain-full/summary.tsv)检查物理核数与跨节点附近的更多档位。各批次单独汇总。

<a id="compression-spread"></a>

## 双路压缩调度对照

[独立检查](../../check-compression-spread.py)使用同一台服务器、同一套依赖和 23 万条数据。对照版保留压缩线程继承的 CPU 集合。开发版在已分配的物理核内为压缩和写出线程选择各自的 CPU，读取线程仍可使用整个集合。每次启动按当前预算决定是否启用，内存策略不变。

- [计时](spread-runs.tsv)覆盖普通 VCF、有索引和无索引 BGZF 三种输入。每个程序、每种输入预热一次。之后每轮分别交错测试默认和手动 96 各一对，每四轮平衡线程参数和程序的先后顺序。每种组合有 24 次正式测量。每次解压后对照原版输出，所有压缩文件同时核对 SHA-256。
- [汇总](spread-summary.tsv)的 P90 取耗时从小到大排列后第 ⌈0.9N⌉ 个值。在计时区间两端读取 `/proc/stat`，分别加总 CPU 0～47、48～95 上的普通用户态、内核态及软硬中断计数增量。两路差异为两者差的绝对值除以两者之和。它包含同核上的其他程序活动，仅用于判断整机负载分布。非自愿切换次数来自子进程资源统计。采样和内容检查均在计时之外。
- [实际亲和性](spread-placement.tsv)单独运行。普通 VCF 与有索引 BGZF 各检查 13 组，包含单节点、不连续 CPU、只开放同核的第二个逻辑 CPU 和压缩池启用独立写入线程的临界点。每约 5 毫秒读取存活线程的 CPU 集合，检查目标不重复、始终位于任务预算内，并验证读取线程可以使用完整的物理核集合。此组耗时不计入性能结果。

仅在独立源码副本应用[对照补丁](compression-control.patch)，使用与开发版相同的便携包工具链构建。补丁还原压缩线程分布改动和对应单元测试。[两个程序摘要](spread.json)用于核对具体构建。下面的 `CONTROL` 和 `DEV` 指向各自包内的启动程序，`receipt.json` 来自下文的输入校验步骤。

```bash
git -C "$CONTROL_SOURCE" apply --unidiff-zero --whitespace=error \
  "$PWD/benchmarks/results/threads-20261229/compression-control.patch"
# Build the control in the isolated tree before running the comparison.
python3 -IB benchmarks/check-compression-spread.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" --control "$CONTROL" \
  --rounds 24 --output "$WORK/spread"
```

## 短任务

[短任务脚本](../../check-short-counts.py)从锁定的 23 万条普通 VCF 和计数参照中分别取前 1,000、5,000、10,000、23,000、25,000、50,000、100,000 和 150,000 条记录。保留头部，按原有顺序逐行截取，记录[文件摘要](short-counts.json)。各规模先预热一次，再测 71 轮。默认与手动 96 总是相邻，交替改变先后顺序，其余档位随机排序。50,000 条起从 8 线程开始，其余从 1 线程开始。这组单独核对读取路径、实际读取线程与分片数。在小文件上，两种模式在启动时直接预留需要的 CPU。手动模式仍记录用户指定且受到外部限额约束的上限。

[短任务并发测试](short-bursts.tsv)对 1,000、10,000、23,000、25,000、50,000 和 150,000 条记录分别同时放行 2、4 和 8 个进程。每批记录各进程看到的同组任务数和初始 CPU 集合。这些命令可能在其他进程开始之前就已结束，初始集合有交集只代表分配过相同的核。另用分配锁保护下的快照核对当时仍有预留的物理核数，写入 shared 列。同核的两个硬件线程按一个物理核计算。每个输出都在计时结束后单独核对。

## 无索引 BGZF 的启动与并发

23 万条 BGZF VCF 无索引计数使用块边界分片。默认分配可以在扫描块边界时发现后到的命令。分片完成后，启动读取线程之前，再检查一次是否需要减少本次占用的 CPU。[独立复测](range-startup/manifest.json)分别对默认、48、64、96、128、192 线程各测 101 轮。

[并发试验](range-bursts.tsv)每轮通过管道同时启动 2、4、8 个无索引计数命令，重复 41 轮。`initial` 记录第一次预留的 CPU，`charged` 记录分片完成后用于读取的 CPU。`late` 为数字时表示程序发现在此期间有新任务注册，随后减少了预留。用此服务器的同核线程编号关系，对 CPU 编号取模 96，核对物理核。初始预留有交集不一定表示同时读取时也有交集。

## 缓存位置与分片顺序

[缓存位置测试](../../check-count-locality.py)分别取 25,000、150,000 和 230,000 条记录，每个规模准备五份内容相同的副本。复制时限制写入进程的 CPU 范围，分别由两路单独写入，或让第一路写入约 50%、70%、30% 的前缀，再交给另一路写完。每次复制完立即恢复完整 CPU 集合。所有计数都使用相同的整机授权范围，不设置内存策略，不清理系统缓存。

文件名中的后缀只标识复制方式。写入进程在哪个节点运行，不能保证内核把文件缓存放在哪里。每个副本先核对摘要，在测量前后分别用 `get_mempolicy` 读取 129 个等距位置的[实际节点](locality.json)。`n0_before` 和 `n0_after` 分别是前后两次位于节点 0 的页数。程序本身独立抽查 16 个位置，判定只用于安排 CPU 或决定处理顺序。

每份副本预热一次，之后进行 31 轮。每轮对照默认和手动 32、40、47、48、49、56、64、80、96、128、192 线程，逐次核验输出。[逐次记录](locality-runs.tsv)保留启动范围、读取线程、分片数，以及是否命中单节点或四段交错策略。[汇总](locality-summary.tsv)分别比较同一副本各档的中位耗时。不同副本不共用最低耗时。

## 短文件超过 5% 的固定配对复测

[复测脚本](../../check-count-pairs.py)从短任务和缓存位置的首批汇总中选择耗时比更低档最快值多 5% 以上的组合，默认档也与最快手动档比较。每个有复核项的副本都补测默认和手动 96 线程。若默认与 96 线程的差距绝对值超过 5%，无论快慢同样纳入。两档都固定，复测时不重新选择最快档。

另在 23 万条记录、由两路各写入一半的副本上固定复测默认与手动 96 的差异。从相同的输入重新截取前缀并比对首批摘要。缓存位置试验沿用对应的写入方法。短任务若在首批所有正式的 96 线程运行中都检测到同一缓存节点，就从该节点复制文件。复测另外记录[前后各 129 个位置](count-pairs.json)。这些测试只改变复制文件时的 CPU 范围。

每份文件先用 96 线程预热一次，然后做 120 轮配对。每轮随机打乱各组对照，组内两条命令相邻运行，每个方向各先执行 60 次。[逐次结果](count-pairs.tsv)与首批独立保存。[汇总](count-pair-summary.tsv)同时列出两档中位耗时之比、各对耗时比的中位数和两种先后顺序各自的中位数。相同配置只检查实际 CPU 集合、读取线程数、分片数、缓存节点和分片顺序。每个线程实际首次在哪个核上获得执行时间由内核决定。

## 同命令重复对照

首批的全量带索引 BGZF 计数出现两组耗时，各自取中位数时默认与手动相差超过 5%。因此将全部 15 个场景按同一参数、二进制和随机顺序再独立执行一遍。保留[首批数据](repeatability.tsv)、[复测数据](repeat-confirm/repeatability.tsv)和[复测汇总](repeat-confirm/repeat-summary.tsv)，两批分别统计。离线图用首批两档中位耗时相对差的绝对值选出差距最大的场景，复测展示同一个场景。图中横坐标为单次耗时，点选后另显示子进程累计用户态与内核态 CPU 时间。

[独立对照脚本](../../check-thread-repeatability.py)使用与主测试相同的执行、计时和内容比较过程。全量计数、23 万条记录过滤输出普通 VCF 和压缩 VCF 各覆盖四种输入。另测 23 万条记录的有索引和无索引 BGZF 计数及 BCF 计数。每组用匹配的手动预算预热一次，再运行 12 轮。每轮随机排列四对相邻命令。A 表示省略线程参数，M 表示手动指定与 A 相同的 CPU 预算。全量 BGZF 计数的 M 为 192，其他场景为 96。

- AA 和 MM 各自重复相同的命令，用来观察参数完全相同时的波动。AM 和 MA 交替谁先运行，观察改变参数写法是否让差距扩大。每种场景有 24 对相同命令和 24 对混合命令。每次单独启动进程并使用独立输出路径。
- 对每对命令取对称差距 `200 × |t1 − t2| / (t1 + t2)`，两组各自取中位数，单位为百分比。该指标不区分快慢方向。两组各自记录对称差距超过 5% 的次数。另对 AM 和 MA 的每一对计算 `100 × (默认耗时 / 手动耗时 − 1)`，报告有方向的配对中位数和两个顺序各自的中位数。
- [汇总](repeat-summary.tsv)另列默认、手动各 48 次耗时的中位数，以及两个中位数的相对差。所有数据均来自[逐次计时](repeatability.tsv)，可单独复算。各次计时共享机器和文件缓存，不能假定完全独立。

## 不同时段的服务器负载

[各组起止时间](timing-windows.tsv)来自第一条和最后一条命令的本地日志，时区为 UTC+8。区间内包含命令之间的文件比对，单次耗时不包含比对。[系统采样](background-intervals.tsv)取自服务器的 `sar -u`。用低优先级进程的 CPU 时间占比 `%nice` 乘以 192 再除以 100，估计这部分工作平均占用多少个逻辑 CPU。测试进程本身以普通优先级运行。

从 12 月 30 日 20:35 起每两秒读取一次 `/proc/stat`。用相邻两次全机 nice 计数器之差，除以 `SC_CLK_TCK` 和实际间隔秒数，按分钟汇总[均值和范围](background-minutes.tsv)。采样进程在 12 月 31 日 18:06:57 结束。此后只列出已有的系统区间记录，没有插值或补记分钟数据。此指标不能反映所有后台工作，也无法说明某一慢轮的具体原因。测试没有调整其他进程。

开发过程中观察到负载随时间变化，因此对压缩输出安排了独立复测。使用[四种输入各 25 轮](confirm-budgets/manifest.json)复查高线程档，并按原预算、种子和轮数分别重做 [BCF 扫描](bcf-rescan/manifest.json)、[三种文本扫描](text-rescan/manifest.json)和[无索引 BGZF 扫描](unindexed-rescan/manifest.json)。复查使用同一开发版二进制，不合并两批数据。

## 离线核对

在仓库根目录运行 `python3 -IB benchmarks/results/threads-20261229/verify.py --check-source`，可以核对本次源码和归档文件的 SHA-256、重算逐档汇总，并检查输出比较记录、配对计划和 CPU 分配。无需原始样本数据。对其他源码版本复算这份历史报告时，去掉 `--check-source`。

额外传入 `--strict` 会把单批中超过 5% 的项目作为失败返回，192 线程同样适用。默认档比同预算的手动档快得超过 5% 也会列入复核。独立复测不覆盖原始批次，因此原批次的复核记录仍会显示。逐字节重新验证输出需要按下一节准备原始数据。

## 用私有数据重跑

在仓库根目录执行。需要将三个输入目录放在 `DATA` 下。程序路径指向便携包内的 `bin/vcftools-ng`。输出使用新的空目录，避免覆盖已记录的计时。

```bash
runner=benchmarks/run-thread-stability.py
python3 -IB "$runner" prepare --data "$DATA" --receipt "$WORK/receipt.json"
python3 -IB "$runner" run --data "$DATA" --receipt "$WORK/receipt.json" \
  --candidate "$DEV" --size small --tasks counts --rounds 15 --low-rounds 3 \
  --output "$WORK/counts-small"
python3 -IB benchmarks/check-count-windows.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/windows"
python3 -IB benchmarks/check-thread-sharing.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/sharing.tsv" --rounds 14
python3 -IB benchmarks/check-thread-sharing.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" --unindexed-only \
  --output "$WORK/range-bursts.tsv" --rounds 41
python3 -IB benchmarks/check-short-counts.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/short-counts" --rounds 71
python3 -IB benchmarks/check-count-locality.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/locality" --rounds 31
python3 -IB benchmarks/check-count-pairs.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --short "$WORK/short-counts" --locality "$WORK/locality" \
  --output "$WORK/count-pairs" --rounds 120
python3 -IB benchmarks/check-bcf-placement.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/bcf-placement.tsv"
python3 -IB benchmarks/check-text-placement.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/text-placement" --rounds 13
python3 -IB benchmarks/check-thread-repeatability.py --data "$DATA" \
  --receipt "$WORK/receipt.json" --candidate "$DEV" \
  --output "$WORK/repeatability" --rounds 12
```

每个测试目录的 `manifest.json` 列出对应的 `size`、`tasks`、`scenarios`、`budgets`、`rounds`、`low_rounds`、命令与程序摘要。重跑其他组时按清单设置相应参数。多个值以逗号分隔。包含 v1.0.1 的同场对照组另加 `--control "$RELEASE"`。发布历史数据与本次实测分开保存。

## 整条染色体与多项统计

单独使用[既有服务器调度脚本](../../run-dispatch.py)的 `stability` 套件，覆盖 23 万和 230 万条 BCF，以及全量 BGZF 的 chr1、chr3。每个命令计算 `--freq --counts --site-depth --site-mean-depth --missing-site` 五项结果，逐文件核对 SHA-256。21 轮交替正序和倒序，每轮都计入。该套件的输出目录在本机 SSD 上，时间单位为毫秒。结果与上面的 tmpfs 测试分别汇总。

```bash
python3 -IB benchmarks/run-dispatch.py --suite stability --rounds 21 \
  --candidate "$DEV" --subset "$SUBSET" --recovered "$RECOVERED" \
  --whole "$WHOLE" --reference benchmarks/results/dispatch-20261226/chromosomes \
  --output "$WORK/multistat"
```

`SUBSET` 提供 23 万条的 `subset.bcf` 和 CSI，`RECOVERED` 是已归档的 230 万条验收目录，`WHOLE` 是带 TBI 的全量 BGZF 输入。套件沿用最初记录的启动器摘要，主实验另核对包内的主程序和 bcftools 辅助程序。两套工作使用相同的便携包。
