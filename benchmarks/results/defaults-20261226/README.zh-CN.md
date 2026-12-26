# 默认直接运行的性能与一致性

[交互图](report.html) · [计数](counts/summary.tsv) · [普通 VCF](recode/summary.tsv) · [压缩 VCF](compressed/summary.tsv) · [全量计数](whole/raw.tsv) · [原版结果](original/checks.tsv)

本轮开发版 `16323be9` 把 CPU 分配放到主程序中。直接运行原来的分析命令即可，省略 `--threads`。下例假设使用本轮构建的程序。

```bash
vcftools-ng --gzvcf input.vcf.gz --counts --out counts
vcftools-ng --gzvcf input.vcf.gz --keep samples.txt --recode --out subset
```

同一用户可以从不同终端启动多个命令，每个任务使用独立输出前缀。无需额外的批处理工具、绑核命令、环境变量或后台服务。原有 `--threads N` 仍是显式控制整个进程树 CPU 上限的方式。

## 默认压缩写出

同一台双路 EPYC 7A23 上，对照程序为上轮开发版 `fe363174`，两版都没有设置线程参数。23 万条 BGZF 记录，412 个样本，使用原 TBI。按表头顺序等距选列，执行双等位限制、GQ、DP、平均深度、缺失率、MAF 过滤与计数，使用 `--recode` 默认写出 BGZF，采用默认 INFO 处理。

| 保留样本 | 保留位点 | 上版中位秒 | 新版中位秒 | 加速比 |
| ---: | ---: | ---: | ---: | ---: |
| 17，约 4% | 29,969 | 4.599 | 0.400 | 11.50× |
| 206，50% | 16,242 | 4.682 | 0.587 | 7.97× |
| 247，约 60% | 17,229 | 4.700 | 0.642 | 7.32× |
| 309，75% | 16,611 | 4.690 | 0.719 | 6.53× |

之前的压缩文件输出未进入普通 VCF 使用的样本投影路径。现在两种文本输出共用密度分片、按保留比例解析样本和有序提交逻辑。常见 FORMAT 在保留 50%～80% 时，所选列按原文交给 HTSlib 解析，其余列仍检查格式。不支持的布局保留完整解析。CPU 规划还计入预留的压缩工作线程。这组加速主要反映启用了整套样本筛选优化，不能外推至所有压缩任务。

三轮交替测试，每档以第一次上版输出作为基准。20 次计数和 20 次解压后的 VCF 比较都逐字节相同，20 个压缩文件自身的 SHA-256 也相同。[逐次表](compressed/raw.tsv)列出实际投影行数、线程预算、输出摘要与耗时。

## 独立启动多个任务

每个命令单独启动子进程，计时从同步放行到最后一个退出。两版均继承同一 CPU 掩码和环境，全程没有 `taskset`、`--threads` 或 `numa_batch.py`。计数组对全部 412 个样本执行 `--counts`。普通 VCF 组保留 247 个样本，在相同筛选后写出计数及保留全部 INFO 的普通 VCF。三轮耗时中位数如下。

| 进程数 | 新版每进程预算 | 单独计数，上版 → 新版 | 计数加速 | 普通 VCF，上版 → 新版 | 普通 VCF 加速 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 96 | 0.622 → 0.153 s | 4.07× | 0.612 → 0.642 s | 0.95× |
| 2 | 48 | 0.670 → 0.220 s | 3.04× | 0.813 → 0.603 s | 1.35× |
| 4 | 24 | 0.767 → 0.356 s | 2.15× | 1.392 → 0.966 s | 1.44× |
| 8 | 12 | 0.969 → 0.646 s | 1.50× | 2.591 → 2.096 s | 1.24× |

单进程普通 VCF 在主表慢 4.9%。单独追加[八轮交替测试](single/summary.tsv)后，上版中位数为 0.590 秒，新版为 0.583 秒。未观察到稳定的速度差异，两组数据均保留。

对 11,230,392 条记录执行全文件单独计数，上版中位耗时 3.831 秒，新版 3.859 秒，慢 0.7%。用户 CPU 时间中位数从 414.31 降到 322.09 秒，减少 22.3%。全量耗时基本持平，不能按 23 万条记录上的加速倍数推算。六次输出均与上轮全量参照和历史原版的 SHA-256 相同。

新版两个主测试合计 24 批，含单进程。每批启动掩码均覆盖 96 个不同的物理核，批内无重叠，所有多进程任务的各自掩码均位于一个 NUMA 节点。上版各进程独立选择 128 个逻辑 CPU。详见[计数逐进程表](counts/tasks.tsv)和[普通 VCF 逐进程表](recode/tasks.tsv)。运行时已有的分阶段规划可以进一步缩减实际工作线程与使用范围。相同输入可共享文件缓存，异盘、多文件、其他用户占用 CPU 或冷缓存下的耗时可能不同。

## 适用条件与开销

- Linux 自动模式读取当前 CPU 掩码、调度器与 cgroup 等限制。识别可见物理核及 SMT 同胞关系，在自动上限 128 以内优先用物理核。日志 `Auto peers` 包括当前进程，`CPU allocation` 记录启动掩码。
- 程序以相同用户、相同继承掩码和自动预算识别同组任务。用 Linux 打开文件描述锁记录启动槽位与 CPU 使用意向，不保存 PID 或样本信息。在用户私有的 `/run/user/UID` 或 `/dev/shm` 下使用一个空的 `vcftools-ng-UID.cpu-lock` 文件。进程退出或被强制终止时内核释放锁。零字节文件可保留供下一次启动复用。
- 首次登记预留 3 毫秒，含拓扑读取。检测到其他进程时最多追加三次 6 毫秒的稳定性检查。选择与登记核心的临界区等待上限约 12 毫秒。较早的试验版在 8 个进程同时启动时曾读到不完整的任务数，故加入短暂等待和串行登记，再重新测量。小文件的启动成本可能占较大比例。
- 只在启动时分配。错峰到来的进程优先利用空出的核心，运行中的线程池保持原计划。很晚加入的新任务、超过可用核心数的并发任务或外部进程可能共享核心。不会重绑其他进程或强制内存归属。手工指定 `--threads`、显式使用 compact 或 balanced 布局时跳过自动协调。拓扑或锁不可用时按可用条件回退。
- 实测机器有两路各 48 个物理核、192 个逻辑 CPU。选择物理核和同节点优先是本机实测支持的默认策略，其他硬件及负载没有统一最优值。原工作站历史性能数据仍单独保留。

## 一致性与复测

运行前后核对输入、TBI、程序及测试脚本。各项基准依次执行，缓存经输入摘要检查预热，不清缓存，不计核对时间。主图的 310 次文件比较来自两组并发测试和默认压缩测试。另有单进程补测 32 次、全量计数 5 次，合计 **347 次逐字节比较**。另由锁定的 VCFtools 0.1.17 分别生成四档样本的计数和默认 INFO 处理的 VCF，[8 份独立输出](original/checks.tsv)与两版的内容摘要均相同。

开发版和干净补丁重建各 22 项 CTest，ASan 与 UBSan 版本 21 项。新增回归覆盖稀疏 CPU 掩码、任务数超过核心数、不对称节点、错峰启动、强制终止与补位、显式预算以及压缩写出样本选择。未取得独立 GATK 原始数据，本轮不含该项。

在仓库根目录执行离线核查，脚本会重算统计并验证输出摘要和每个进程的启动分配。重新执行逐字节比较需要原始输入文件。

```bash
res=benchmarks/results/defaults-20261226
(cd "$res" && sha256sum -c --strict --quiet SHA256SUMS)
sha256sum -c --strict --quiet "$res/source.sha256"
python3 "$res/verify.py"
```

同机复测使用下列命令。每次新建输出目录。

```bash
lab=/data/ssd2t/vensin/workspace/vcftools-ng-lab
old=$lab/chromosomes-20261226/final/candidate
new=$lab/defaults-20261226/final/candidate
small=$lab/data/real230k/subset.vcf.gz
large=$lab/data/osmanthus412.snps.vcf.gz
out=$(mktemp -d "$lab/check-auto.XXXXXXXX")
bins=(--control "$old" --candidate "$new")
for task in counts recode; do
  python3 benchmarks/run-defaults.py "${bins[@]}" --input "$small" --case "$task" --output "$out/$task"
done
python3 benchmarks/check-default-recode.py "${bins[@]}" --input "$small" --output "$out/compressed"
python3 benchmarks/plot-defaults.py "$out"
python3 "$res/whole.py" "${bins[@]}" --input "$large" --output "$out/whole"
python3 benchmarks/run-defaults.py "${bins[@]}" --input "$small" --jobs 1 --case recode --rounds 8 --output "$out/single"
python3 "$res/original.py" --input "$small" --original /opt/miniforge3/envs/gwas/bin/vcftools \
  --compressed "$out/compressed" --output "$out/original"
```
