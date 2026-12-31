# vcftools-ng v1.0.2 正式包验收

[离线交互图](report.html) · [逐轮运行](qualification/runs.tsv) · [线程汇总](qualification/summary.tsv) · [参考结果](qualification/original.tsv) · [硬件与软件](host.tsv)

在双路 AMD EPYC 7A23（96 核、192 个逻辑 CPU）上，用 412 个样本的 11,230,392 条记录执行七项过滤，写出含全部 INFO 的普通 VCF，保留 5,425,725 条。四种输入分别测试默认和 11 个手动档。正式包的 48 次输出均与同格式的 VCFtools 0.1.17 参考逐字节一致。每档仅测一次，后续重复测量尚待完成。单次耗时不能用于判断稳定性或线程扩展趋势。

| 输入 | 原版秒 | 默认秒 | 加速 | 96 线程秒 | 最快手动线程 | 手动秒 | 默认差距 | CPU | 峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BGZF + TBI | 3551.19 | 32.51 | 109.22× | 29.59 | 128 | 29.24 | +11.2% | 1211% | 547 |
| BGZF 初始无索引 | 3551.19 | 29.95 | 118.59× | 30.38 | 16 | 28.68 | +4.4% | 956% | 641 |
| 普通 VCF | 3295.74 | 32.32 | 101.96× | 32.40 | 128 | 31.76 | +1.8% | 775% | 618 |
| BCF | 3192.17 | 34.79 | 91.74× | 34.40 | 48 | 33.89 | +2.7% | 1647% | 133 |

原版耗时和参考文件沿用同机、同输入、同参数的 v1.0.1 验收记录。默认档省略 `--threads`，本组获得 96 个 CPU。加速比以原版为基准，默认差距相对最快手动档计算。CPU 和峰值 RSS 取默认档，100% 代表一个逻辑 CPU，峰值取最大值。耗时含写入 tmpfs 和按需建索引，不含校验和持久化刷盘。

首轮带 TBI 的 BGZF 默认档比手动 96 线程耗时多 9.9%。两次均为 32 个读取线程和 17,670 个分片。

## 工作负载与计时

- 服务器按单任务串行运行，沿用操作系统的 CPU 亲和性范围。后台负载、缓存和存储条件会影响耗时。5% 只用作性能波动的参考，结果校验没有容差。
- 自动档不加线程参数。手动档分别为 1、2、4、8、16、32、48、64、96、128、192。日志分别记录 CPU 预算、实际读取线程、分片数和索引行为。全量测试中每份输出都先用 `cmp` 对照，再计算 SHA-256。
- BGZF 两组共用同一份原版参考。初始无索引组每轮使用独立文件路径。符合条件的多线程全扫直接并行读取 BGZF 块，无需提前建索引。按区域查询时的自动 CSI 功能由便携包测试另行覆盖。
- VCFtools 0.1.17 的三份完整输出和计时取自[上版同机验收](../v101-20261227/qualification/original.tsv)。启动时重新核验程序、输入文件、索引、参考输出与[正式包的锁定摘要](qualification-inputs.tsv)。本版程序全部重新运行。

正式包的默认 BGZF 命令如下。手动档追加 `--threads N`，另外两种格式分别用 `--vcf` 与 `--bcf` 指定输入。原版使用同样的七项过滤和 `--recode --recode-INFO-all --stdout`，标准输出重定向至参考文件。

```bash
vcftools-ng --gzvcf input.vcf.gz \
  --min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 \
  --min-meanDP 7 --max-missing 0.9 --maf 0.1 \
  --recode-vcf --recode-INFO-all --no-log-file --out /dev/shm/out
```

## 其他验证

- [构建记录](build.json)对应[冻结提交](https://github.com/VensinMa/vcftools-ng/commit/dc3cb2a47ba2d2d33af7f6f03aa24af9b0baad17)。独立干净源码重建的 Release 可执行文件与本地构建一致。[常规测试 31 项和 ASan/UBSan 30 项](tests.tsv)全部通过。CentOS 7 与 Ubuntu 20.04 容器验证了解压、依赖、版本、无索引并行全扫、区域 CSI 和输出。
- 便携包通过 [230 万条的 18 个开发配置](development/all-runs.tsv) 和 [69 项差异测试](differential/comparisons.tsv)，后者含 64 项直接对照与 5 项跨线程比较。
- [最后一个开发版](../count-startup-20261231/README.zh-CN.md)与正式版的构建源码清单仅 VERSION 不同。两份 157 样本文件在该开发版上[各做一次全量计数](../count-startup-20261231/cultivar-counts.tsv)，SNP 为 192 线程、INDEL 为 96 线程，共 83,955,466 条，均与原版一致。未重复计时或用作性能排名。历史 205 样本数据不再单列。
- [线程调度研究](../threads-20261229/README.zh-CN.md)和[计数启动复核](../count-startup-20261231/README.zh-CN.md)使用各自的开发版程序。其计数、压缩输出与并发结果独立于本页的正式包重编码耗时。

## 离线复核

在 v1.0.2 的仓库根目录运行下方命令。没有下载包时可省略 `--archive` 和路径。脚本核对摘要、矩阵完整性、参考记录、逐轮数据、汇总与交互图。重新生成原始结果需要本地保存的输入和对照文件，命令参数见[发布驱动](../../run-release-v102.py)与[验收流程](../../../docs/release-workflow.md)。

```bash
python3 -IB benchmarks/results/v102-20261231/verify.py --check-source \
  --archive vcftools-ng-v1.0.2-linux-x86_64.tar.gz
```

Linux x86_64 包 SHA-256 为 `24d88b2c1ff43f5b59097f901101d59df279ec1c12a855b314db95bc8d046bb0`。
