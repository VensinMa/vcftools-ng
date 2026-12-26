# 复现读取与并发调度测试

日常运行直接使用 vcftools-ng。下文是开发验收流程，计时脚本不参与实际命令的 CPU 分配。

## 离线复核

在开发源码根目录运行。复核汇总表、顺序、程序摘要、输入锁、原版参考、一致性检查和离线图表，无需取得真实输入文件。

~~~bash
python3 -B benchmarks/results/dispatch-20261226/verify.py
sha256sum --strict -c benchmarks/results/dispatch-20261226/source.sha256
(cd benchmarks/results/dispatch-20261226 && sha256sum --strict -c SHA256SUMS)
~~~

基础测试使用同一台双路 EPYC 7A23，2 × 48 物理核、192 逻辑 CPU。NUMA 0 允许 0–47、96–143，NUMA 1 允许 48–95、144–191。CPU i 和 i+96 共享物理核。这个编号关系只用于本机测量和绘图，生产调度读取当前 Linux 拓扑。测试时 CPU 调频策略为 performance，工作目录和输出均位于固态盘。系统为 Ubuntu 26.04.1 LTS，GCC 15.2.0、CMake 4.2.3、HTSlib 1.24、bcftools 1.25。测试复用文件缓存，无全局清缓存或进程外绑核。

## 构建和数据

全部脚本从仓库根目录运行。将以下变量指向本机已有的私有测试文件和冻结程序。工作路径须为仓库外的新目录。普通使用无需这些变量。

| 变量 | 用途 |
| --- | --- |
| BASE | v1 上轮开发构建，读取对照 |
| READING | v1 仅加入两项读取优化，调度对照 |
| INITIAL | 未按三级缓存分组的调度程序，用于独立比较读取线程放置策略 |
| PRECEDING | 已支持缓存分组，尚未均分混跑时补入的 SMT 线程 |
| CANDIDATE | 本轮完整开发构建 |
| COUNTS_BASE | defaults 的冻结程序，沿用旧的全文件计数对照 |
| ORIGINAL | 原始 VCFtools 0.1.17 |
| SUBSET | 23 万条锁定输入目录，含普通 VCF、BGZF VCF + TBI、BCF + CSI |
| RECOVERED | 从历史测试恢复的 230 万条目录，含三种输入、索引及五份标准结果 |
| WHOLE | 11,230,392 条输入的 BGZF VCF，旁边有 TBI |
| WORK | 本次独立测试输出目录 |

完整补丁从 v0.14.3 开始。若已应用 v1 上轮开发补丁，使用本轮增量补丁。也可从 v1 快照先应用读取补丁，按 reading-source.sha256 验证，再依次构建读取对照和应用调度补丁后的候选。要复现未按三级缓存分组的调度构建，从读取对照另开一份源码，应用 `dispatch-initial.patch` 并按 `initial-source.sha256` 校验。要重建上一种混跑策略，从同一个读取对照应用 `dispatch-preceding.patch` 并按 `preceding-source.sha256` 校验。完整调度补丁 `dispatch-scheduling.patch` 直接从读取对照应用。各版使用独立构建目录，保持编译器、依赖路径和构建选项一致。PREFIX 指向 HTSlib 和 zlib 所在前缀。

~~~bash
cmake -S . -B "$BUILD" -DCMAKE_BUILD_TYPE=Release \
  -DHTSLIB_ROOT="$PREFIX" -DCMAKE_PREFIX_PATH="$PREFIX" \
  -DZLIB_LIBRARY="$PREFIX/lib/libz.so.1" -DCMAKE_INSTALL_RPATH="$PREFIX/lib"
cmake --build "$BUILD" --parallel 10
ctest --test-dir "$BUILD" --output-on-failure -j4
~~~

在相同环境中对比二进制摘要。编译器或依赖不同可能生成另一份二进制，仍须完整通过输出核对。ASan/UBSan 使用单独 Debug 目录，编译选项为 `-fsanitize=address,undefined -fno-omit-frame-pointer`，链接选项为 `-fsanitize=address,undefined`。两个构建的测试分开运行。

## 同机交替计时

保留整个服务器分配。不要设置线程测试覆盖、CPU 放置覆盖或调度器模拟变量。脚本检查可用范围和输入摘要，遇到输出不符时停止。下面使用 Bash 数组。

~~~bash
mkdir -m 700 "$WORK"
python3 -B benchmarks/check-dispatch-chromosomes.py \
  --input "$WHOLE" --bcftools "$(command -v bcftools)" \
  --original "$ORIGINAL" --output "$WORK/chromosomes"

pair=(--integrated "$READING" --candidate "$CANDIDATE" --subset "$SUBSET")
dispatch_suite() {
  python3 -B benchmarks/run-dispatch.py "${pair[@]}" --suite "$1" \
    --rounds "$2" --recovered "$RECOVERED" --whole "$WHOLE" \
    --v1 "$BASE" --output "$WORK/$1"
}
dispatch_suite pressure 5
python3 -B benchmarks/confirm-dispatch.py "${pair[@]}" \
  --rounds 15 --output "$WORK/confirm"
dispatch_suite sustained 5
dispatch_suite concurrent 5
python3 -B benchmarks/run-dispatch-mixed.py "${pair[@]}" \
  --rounds 5 --recovered "$RECOVERED" --output "$WORK/mixed"
dispatch_suite reads 3
dispatch_suite stability 11
python3 -B benchmarks/run-v1-matrix.py --case whole --input "$WHOLE" \
  --control "$COUNTS_BASE" --candidate "$CANDIDATE" \
  --threads auto,64,96,128,192 --rounds 3 --output "$WORK/whole"
python3 -B benchmarks/compare-dispatch-placement.py \
  --initial "$INITIAL" --candidate "$CANDIDATE" --subset "$SUBSET" \
  --recovered "$RECOVERED" --output "$WORK/placement"
python3 -B benchmarks/run-dispatch.py "${pair[@]}" --suite stability --rounds 11 \
  --recovered "$RECOVERED" --whole "$WHOLE" --v1 "$BASE" \
  --output "$WORK/stability-repeat"
python3 -B benchmarks/compare-dispatch-defaults.py --candidate "$CANDIDATE" \
  --subset "$SUBSET" --recovered "$RECOVERED" --output "$WORK/defaults"
python3 -B benchmarks/compare-dispatch-arrivals.py "${pair[@]}" \
  --recovered "$RECOVERED" --output "$WORK/arrivals"
python3 -B benchmarks/compare-dispatch-arrivals.py --preceding "$PRECEDING" \
  --candidate "$CANDIDATE" --subset "$SUBSET" --recovered "$RECOVERED" \
  --output "$WORK/siblings"
~~~

- 先核对二进制、输入、索引摘要，再用单调时钟从第一条命令的启动计至最后一个进程结束。工作目录临时文件名彼此独立。父进程只观察主线程 CPU 掩码。启动间隔包含在整批耗时内，输出摘要与清理在计时后完成。CPU 时间为各进程用户态与内核态时间之和。
- 23 万条输入和完整 chr1、chr3 的五项统计由原始 VCFtools 独立验证。完整染色体先用 bcftools 从锁定的大文件中按名称提取，核对记录数，再分五次运行原版。230 万条使用已有的独立标准结果。混合任务的重编码核对等位计数与解压后 VCF，另记压缩文件是否相同。
- 默认档完全省略线程参数。手动档显式传入线程数。一般并发使用 1、2、4、8 个进程，等分手动预算合计 96。错峰默认间隔 36 毫秒，手动错峰间隔 18 毫秒。230 万条错峰间隔 180 毫秒，混合格式间隔 120 毫秒。不同操作混跑的错峰间隔 90 毫秒。清单中保存逐组请求和输入顺序。
- 中位数按整批计算。P90 取升序第 ⌈0.9 × 轮数⌉ 项。3、5、7 轮的 P90 就是最大值。MAD 为各轮耗时与中位数差值绝对值的中位数。吞吐为本组总记录数除以整批中位耗时。不把独立复测与首轮合并。
- 分配策略的独立对照使用 23 万条各 15 轮、230 万条各 11 轮，分别比较单任务默认、单任务 64 线程、手动 64 与默认命令同时运行。components.tsv 按每条命令自己的启动时刻统计耗时。整批中位数和各任务中位数可能来自不同轮次。
- 默认与手动等分对照使用同一开发版，交替启动两种方式，两轮之间轮换输入顺序。23 万条的 2、4、8 进程各测 15 轮，230 万条的 2、4 进程各测 7 轮。同一批进程连续启动，不额外等待。equal_batches 要求每个进程的预算都等于 96 除以进程数，并且物理核互不重叠。
- 启动先后对照在同一份 23 万条文件上分别测连续启动、手动先启动 28 ms 和默认先启动 28 ms，每种组合各测 11 轮。另在 230 万条文件扫描启动 120 ms 后加入一份 23 万条的同格式文件，各测 7 轮。取两条命令各自的用时及整批用时。
- SMT 分配对照只改变手动与默认混跑时的选核和读取线程分组。每种格式分别执行 23 万条手动 64、80、88 线程先启动 28 ms（各 11 轮）与 230 万条手动 64、88 线程先启动 120 ms（各 7 轮）。每批检查可用逻辑 CPU 不重叠、96 个物理核都能用、默认任务在两路各分 24 个逻辑 CPU，并验证读取线程的缓存分组数。
- 全文件的单项计数沿用历史脚本及其不同的计时起点，只作原来基线的回归检查。不要将这个表的比值解读为新调度器本身的效果。

## 限额与一致性

~~~bash
python3 -B benchmarks/check-v1-budgets.py --candidate "$CANDIDATE" \
  --whole "$WORK/whole" --input "$WHOLE" --output "$WORK/budgets.tsv"
python3 -B benchmarks/check-v1-recode.py --candidate "$CANDIDATE" \
  --input "$SUBSET/subset.vcf.gz" --output "$WORK/recode.tsv"
python3 -B benchmarks/check-v1-subset.py --candidate "$CANDIDATE" \
  --fixtures "$RECOVERED" --output "$WORK/subset.tsv"
python3 -B benchmarks/check-dispatch-limits.py --candidate "$CANDIDATE" \
  --input "$SUBSET/subset.bcf" --output "$WORK/limits.tsv"
python3 -B benchmarks/check-dispatch-recovery.py --candidate "$CANDIDATE" \
  --recovered "$RECOVERED" --output "$WORK/recovery.tsv"
python3 -B benchmarks/check-dispatch-stress.py --candidate "$CANDIDATE" \
  --integrated "$READING" --v1 "$BASE" --output "$WORK/stress"
python3 -B benchmarks/plot-dispatch.py "$WORK"
~~~

恢复测试用 230 万条输入启动默认任务，记录 Linux 实际读取线程的可用 CPU 范围。
再启动另一条默认命令或显式 48、60、64 线程的命令，让它等在本次私有样本管道上。
程序先验证主线程的 96 个 CPU 和 12 组三级缓存。至少 48 个读取线程已在各组内运行后，
观察新的并发任务是否让至少 8 个已记录的读取线程转到共同的 36 或 48 个 CPU 上。
随后只强制结束管道上的测试子进程，检查相同线程是否回到原组、是否重新覆盖全部 12 组、
主线程范围是否不变，并核对完整结果。此项不计时。

压力检查只用生成的输入。用固定种子构造 2、9、37、129 个样本的 VCF，包含重复坐标、
稀疏区间、缺失、单倍体、多等位基因和染色体末端。每个输入分别生成 BCF + CSI、
BGZF VCF + TBI 和 BGZF VCF + CSI。15 种查询各测两个线程档位，逐字节核对上轮
开发版单线程流式结果。上轮程序即使在单线程流式读取时也可能选择融合文本解析。
对于没有限定染色体的 BGZF 查询，参考命令显式列出全部三条染色体（含空染色体），
逐次确认其日志为通用 HTSlib 流式后端。被测命令保留原查询。另分 5 组启动 8、16、32、96 个等预算进程和 11 个不等
预算进程，依次终止并替换奇数位置的测试子进程。对比存活者的 CPU 分配、两次
物理核覆盖及每份计数输出。运行时不要同时启动同一资源范围的其他开发版命令。

限额测试只限制自己的子进程。生产版通过 CPU 亲和性、调度器和 cgroup 获取预算。嵌套配额的单元测试在临时目录模拟 v1、v2 层级。服务器真实层级上的配额为无限制，本轮没有修改系统配额。原始数据、样本名单和逐样本输出均不随证据目录分发。
