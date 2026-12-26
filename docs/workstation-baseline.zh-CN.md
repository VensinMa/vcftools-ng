# 双路 EPYC 首轮测试和环境搭建

当前开发请使用[三格式服务器基线](server-baseline.zh-CN.md)。下文保存首次构建、准备数据和单独复现首轮实验的方法。

这份记录对应从 v0.14.3（8cfd133）开始的开发分支。旧 i9-14900 数据保留在原目录。换机后，输入和科学结果仍按原校验值验收，计时、线程建议和资源使用量重新测量。

## 数据层次

| 用途 | 输入与判据 |
|---|---|
| 日常回归 | Git 自带的小文件、程序生成的边界用例、CPU 预算采样 |
| 工作站快速对照 | 桂花 412 个样本，每条染色体前 10,000 条，共 230,000 条。保留原始 VCF 文本，另生成 BGZF + TBI、BCF + CSI。每种格式分别运行 VCFtools 0.1.17，保留完整输出 |
| 完整文件抽查 | 历史 BGZF 和 TBI。检查输入与完整输出文件大小、SHA-256、记录数。无需重新执行数十亿次样本级格式化即可发现结果漂移 |
| 历史开发验收 | 原有 2,300,000 条固定数据、三种格式和对应的大型标准输出。仍按 [原开发规范](benchmark-workflow.md) 执行 |
| 发布验收 | 按 [发布流程](release-workflow.md) 单独执行，包含自动建索引、便携包和安装验证 |

当前快速对照仅以原始坐标顺序选取每条染色体开头的记录。它没有旧 230k 任务附加的 FILTER、INFO 和 FT 标注，原始文件哈希和负载不同。短子集能暴露大量空坐标分片的调度成本。真实分布、存储吞吐和其他任务需要独立测量。

## 重现

在 Linux 上准备 CMake、C++20、HTSlib、zlib、LAPACK、bcftools、bgzip、tabix、GNU time、Python 3.9+、VCFtools 0.1.17 和常规 GNU 工具。下列命令从仓库根目录执行。使用独立临时目录，避免覆盖旧输入、对照和结果。计时一律直接调用可执行文件，避免 Conda 启动器开销。

```bash
set -euo pipefail
set -C
umask 077
lab=$(mktemp -d /data/ssd2t/vensin/workspace/ng-run.XXXXXXXX)
prefix=/opt/miniforge3/envs/variants
export PATH="$prefix/bin:/opt/miniforge3/envs/gwas/bin:$PATH"
source_vcf=/data/ssd2t/vensin/workspace/vcftools-ng-lab/data/osmanthus412.snps.vcf.gz
git worktree add --detach "$lab/v0.14.3" v0.14.3
for version in control dev; do
    src=$PWD
    if [[ $version == control ]]; then src=$lab/v0.14.3; fi
    cmake -S "$src" -B "$lab/build-$version" -DCMAKE_BUILD_TYPE=Release \
        -DHTSLIB_ROOT="$prefix" -DCMAKE_PREFIX_PATH="$prefix" \
        -DZLIB_LIBRARY="$prefix/lib/libz.so.1" -DCMAKE_INSTALL_RPATH="$prefix/lib"
    cmake --build "$lab/build-$version" --parallel 10
done
ctest --test-dir "$lab/build-dev" --output-on-failure
```

首次建立新数据集时，显式生成对照。脚本仅接受新目录，源文件与 TBI 必须匹配 [历史锁](../benchmarks/results/full-unified-v0142-ab/asset-validation.tsv)。同一数据集继续开发时，直接指向已验证过的 data 和 oracle 目录，跳过下面两条生成命令。

```bash
data=$lab/data
oracle=$lab/oracle
benchmarks/prepare-workstation-subset.sh "$source_vcf" "$data" 10000
benchmarks/lock-workstation-oracles.sh "$data" "$oracle" /opt/miniforge3/envs/gwas/bin/vcftools
```

每组命令依次运行。默认对 BGZF 输入跑 1、2、4、8、16、32、48、64、96、128、192 线程，每档重复三次，轮换程序顺序与遍历方向。可用 `--threads 8 16` 等选择小范围测试。机器实际可用 CPU 少于所选档位时停止。

```bash
dev=$lab/build-dev/vcftools-ng
control=$lab/build-control/vcftools-ng
benchmarks/run-workstation-matrix.py "$data" "$oracle" "$dev" "$lab/ab" --control "$control"
benchmarks/summarize-workstation.py "$lab/ab" "$oracle" > "$lab/ab/summary.tsv"
benchmarks/run-workstation-matrix.py "$data" "$oracle" "$dev" "$lab/formats" \
    --formats vcf bcf --threads 8 16 --repeats 1
benchmarks/summarize-workstation.py "$lab/formats" "$oracle" > "$lab/formats/summary.tsv"
```

完整文件抽查每次需额外约 60 GB 输出空间。成功后只清理本次产生且已验证的候选输出。失败保留现场。

```bash
benchmarks/check-workstation-full.sh "$control" "$source_vcf" "$lab/full-control" 96
benchmarks/check-workstation-full.sh "$dev" "$source_vcf" "$lab/full-dev" 96
```

## 如何解读

- counts 只执行 `--counts`。recode 执行 `--min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 --min-meanDP 7 --max-missing 0.9 --maf 0.1`，保留 INFO，输出未压缩 VCF。原版使用 `--recode`，开发版及对照使用 `--recode-vcf`。
- 每条记录的比较对象由输入格式和任务共同决定。BCF 的某些 Character 字段在原版输出时有独特处理，不能混用 BGZF 的标准输出。每轮完成后执行完整 cmp。失败立即停止并保留文件。
- 时长从程序启动计至进程退出，包含输出写入，不包含后续 cmp、哈希或强制刷盘。校验先读取输入，未清空系统页缓存。CPU 利用率 100% 表示占用约一个逻辑 CPU。RSS 取单个程序的进程峰值，按 KiB 记录。由 Python 直接启动的程序会继承启动阶段的内存峰值，约 21 MiB 以下的差异不宜从本轮 RSS 推断。
- 所有正式 A/B 在启动前把 BLAS 相关环境变量设为 1，避免将旧版的启动异常算入调度收益。使用程序现有的 CPU 亲和性策略，无额外 NUMA 绑核或内存策略。96 线程覆盖两路物理核，128 开始包含同核的第二个逻辑 CPU，192 覆盖全部逻辑 CPU。32 到 48 仍在第一路，64 已经跨路。
- `delta_pct` 是开发版中位耗时相对同机 v0.14.3 的变化，负数更快。绝对值不超过 5% 视作持平。原版每种格式每个任务测一次，只作为兼容性和速度参考。统计误差不适用于科学输出。
- 对普通共享 Linux LAPACK/OpenBLAS，CMake 尝试获得实际 SONAME，首次 PCA 求解时再加载。分发包必须携带或声明该运行库，并在安装后真正运行 PCA。`VCFTOOLS_NG_DEFER_LAPACK=OFF` 保留直接链接，便携包通过启动器在 exec 前设置串行 BLAS。静态、特殊厂商库或缺少 readelf 时也要检查直接链接路径的启动行为。

## 首轮结果

[2026-12-26 实测报告与版本计划](../benchmarks/results/epyc-20261226/README.zh-CN.md) 包含新旧版本的 11 档 A/B、额外格式、96 线程全量抽查和测试边界。
