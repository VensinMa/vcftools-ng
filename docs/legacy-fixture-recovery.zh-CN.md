# 恢复历史测试夹具和原版输出

> **归档说明**　v1.0.1 起，205 样本的专项复测已从常规开发和发布流程移除。下文按迁移时的原始清单保留历史摘要与恢复方法。新验收按变异类型、基因型和输出任务组织。

## EPYC 工作站复核结果（2026-12-26）

本次按历史 SHA-256 恢复了主夹具的五份文件、Flags 的两份文件和三格式七滤的三份完整原版输出。110 项标准文件中已核实 108 项，包含仓库原有 59 项、旧 Git 存档找回 31 项、独立原版重新生成 18 项。仍缺 GATK 的两份标准输出及对应输入。下文原始缺件表记录迁移时的状态。[新验收报告](../benchmarks/results/adaptive-20261226/README.zh-CN.md)和[逐项状态](../benchmarks/results/adaptive-20261226/recovery/golden-status.tsv)记录当前进展。

- [主夹具脚本](../benchmarks/rebuild-legacy-fixtures.sh)从锁定全量 BGZF 和 TBI 提取各条染色体前 100,000 条。恢复历史头部元数据顺序，复现 BCF 重写头部的内部 IDX 排列。保留 HTSlib 分块后，使用 zlib 6 级重新压缩，重建索引并核对历史 SHA。本次在独立目录按 `JOBS=32` 从全量文件[重建复测](../benchmarks/results/adaptive-20261226/recovery/rebuild.tsv)，与首次恢复的十个文件分别比较均一致。可用 `verify` 模式检查恢复目录。Flags 的 VCF 和 BCF 有历史哈希，其他三份派生文件另记新身份。
- [Git 对象提取](../benchmarks/recover-archive.py)仅接受与缺失文件的锁定摘要相同的完整 blob。针对本次残留的松散对象和未写完的非差分 pack。常规完整仓库请先用 Git 原生工具恢复。
- [18 份原版生成记录及命令](../benchmarks/results/adaptive-20261226/recovery/original/README.zh-CN.md)包含单独的 PCA 数值库验证。用于单独运行全套脚本的测试根目录应复制仓库已有的 tests 内容后再补入已验证的夹具和标准。默认 OpenBLAS 请用同版本数值库的独立原版 PCA 参考。精确复现旧锁需在隔离目录使用历史 LAPACK，不覆盖旧锁。
- [三格式七滤原版生成](../benchmarks/rebuild-legacy-oracles.py)分别调用锁定的 VCFtools 0.1.17，仅在每份输出符合旧锁时生成可用的 `golden/`。当前服务器的性能对照仍按同机测量。
- [GATK 恢复器](../benchmarks/recover-gatk.py)只接受真实的 205 样本来源或历史备份。归档副本按原字节验证。源文件模式还会在完整源哈希匹配后尝试恢复历史压缩格式及索引，所有历史摘要仍必须匹配。失败退出为非零，详见新目录的 `status.json`。提取时等待完整源文件哈希计算结束，并检查进程退出码。本机已验证缺件时拒绝执行、小文件重压缩、延迟提交哈希和哈希进程失败等情况，真实 GATK 端到端验收待补。

在仓库根目录按[服务器说明](server-baseline.zh-CN.md)设置 PATH。下列路径变量指向现有校验目录或新建实验的父目录。各生成命令都使用新目标目录。

```bash
lab=$(realpath ../vcftools-ng-lab)
a="$lab/adaptive-20261226"
bin="$a/final/candidate"
./benchmarks/rebuild-legacy-fixtures.sh verify "$PWD" "$a/fixtures/recovered"

# 以下为从零复建的入口，工作空间需要容纳中间产物和完整原版输出。
fresh=$(mktemp -d "$lab/restore.XXXXXXXX")
./benchmarks/rebuild-legacy-fixtures.sh build "$PWD" "$fresh/input" "$lab/data/osmanthus412.snps.vcf.gz"
./benchmarks/rebuild-legacy-oracles.py "$fresh/input" "$fresh/reference"
prefix="$fresh/input/tests/fixtures/osmanthus412.23chr_100k"
NG="$bin" BASELINE_ROOT="$fresh/reference" INPUT_BGZF="$prefix.vcf.gz" \
  INPUT_BCF="$prefix.bcf" INPUT_PLAIN="$fresh/input/data/osmanthus412.subset.vcf" \
  THREAD_LIST="1 2 4 8 16 32 64 128" ./benchmarks/run-development-gate.sh "$fresh/check"

# 仅在拥有对应原件时选择其中一种。
./benchmarks/recover-gatk.py "$bin" "$fresh/gatk-source" --source "${gatk_source:?}"
./benchmarks/recover-gatk.py "$bin" "$fresh/gatk-backup" --backup "${gatk_archive:?}"
```

同机后续复测可以直接将 `$fresh/input` 和 `$fresh/reference` 分别换成 `$a/fixtures/recovered` 和 `$a/reference`。下面使用 32 线程复核三格式。保留旧机的原始锁，脚本不计算跨主机速度比。

```bash
root="$a/fixtures/recovered"
prefix="$root/tests/fixtures/osmanthus412.23chr_100k"
run=$(mktemp -d "$lab/legacy-check.XXXXXXXX")
NG="$bin" BASELINE_ROOT="$a/reference" INPUT_BGZF="$prefix.vcf.gz" \
  INPUT_BCF="$prefix.bcf" INPUT_PLAIN="$root/data/osmanthus412.subset.vcf" \
  THREAD_LIST=32 ./benchmarks/run-development-gate.sh "$run/check"
```

## 迁移时的缺件记录

以 v0.14.3（`8cfd133`）为准。2026-12-26 检查工作站源码时，[校验清单](../tests/golden/SHA256SUMS) 共 110 项，59 项存在且 SHA-256 一致，余下 51 项均被 `.gitignore` 排除。清单还包含日志和扩展行为用例，110 是文件数。重新克隆仓库不能取回这 51 份文件。

**优先从旧机或备份取回原文件。** 在独立目录中核对字节数、SHA-256 和来源。只有历史副本或由对应版本的原版 VCFtools 独立重建并匹配旧锁的输出，才可用于恢复原版标准。候选程序、自身的单线程版本、旧版 vcftools-ng 的输出，即使哈希吻合也只能作为对照结果。不得改写校验清单使差异消失。

## 1. 盘点缺件

从仓库根目录执行。脚本逐项报告缺失或损坏，仍有缺件时返回非零。初始检查和恢复后复核均可使用。

```bash
python3 - <<'PY'
import hashlib
from pathlib import Path
from collections import Counter
counts = Counter()
for line in Path("tests/golden/SHA256SUMS").read_text().splitlines():
    digest, name = line.split(maxsplit=1)
    path = Path(name)
    status = "MISSING"
    if path.is_file():
        h = hashlib.sha256()
        with path.open("rb") as f:
            for chunk in iter(lambda: f.read(8 << 20), b""):
                h.update(chunk)
        status = "OK" if h.hexdigest() == digest else "MISMATCH"
    counts[status] += 1
    if status != "OK":
        print(status, name)
print(dict(counts))
raise SystemExit(int(bool(counts["MISSING"] or counts["MISMATCH"])))
PY
```

| 需恢复的文件组 | 数量 | 输入、参数和证据 |
|---|---:|---|
| `subset-*` | 28 | 412 样本、230 万条。未过滤统计 6，过滤统计及 VCF 重编码 7，BCF 输入重编码 2，样本选择 6，位点与区间重编码 2，BED 3，MAC/HWE 1，non-ref 1 |
| `v010-*` | 15 | 同一 230 万条。个体、HWE 和质量 5，π、Tajima 和 FST 5，LD 1，PCA 2，diff 1，chr1 的 BCF 重编码 1 |
| `flags-ft-*`、`flags-site-*` | 6 | 412 样本、23,000 条加标注记录。FT 过滤 4，位点 FILTER 和 INFO 过滤 2。已有的 `flags-v010-*` 要保留 |
| `gatk205-seven-filter.*` | 2 | 独立 GATK 数据，205 样本、23,000 条。计数和保留 INFO 的重编码各 1 |

另有 **3 份** 七项过滤的完整 VCF 输出保存在旧机 `benchmarks/results/v0114-real-filter-subset/golden/`，文件名为 `gzvcf.vcf`、`vcf.vcf`、`bcf.vcf`。它们受[独立的基线锁](../benchmarks/results/v0114-real-filter-subset/baseline.lock.tsv)约束，未计入这 51 项。旧机计时只能用于追溯，EPYC 性能请按[工作站方案](workstation-baseline.zh-CN.md)重新测量。

## 2. 先恢复输入

### 412 样本的主夹具

- [ ] 优先取回 `tests/fixtures/osmanthus412.23chr_100k` 的 `.vcf.gz`、`.vcf.gz.tbi`、`.bcf`、`.bcf.csi` 和 `data/osmanthus412.subset.vcf`。普通 VCF 可以从已核验的 BGZF 直接解压，再对照 `plain_sha256`。5 份输入与上述 3 份七滤输出合计约 70 GB，另需预留其他标准文件和临时输出空间。
- [ ] 两种索引都应报告 chr1 至 chr23，每条 100,000 条、合计 2,300,000 条。核对 412 个样本及其顺序，比较去除工具新增命令行后的头部。旧夹具已清理自动添加的 `bcftools_viewCommand`。参见[夹具说明](../tests/fixtures/README.md)。
- [ ] 只有全量数据时，先按[全量锁](../benchmarks/results/full-unified-v0142-ab/asset-validation.tsv)检查 BGZF 及 TBI。可用 `benchmarks/prepare-workstation-subset.sh "$source_vcf" "$new_dir" 100000` 在全新目录试建每条染色体前 100,000 条的子集。旧记录显示曾从 BCF 导出并规范化 VCF，现有工具直接提取原文本。仅凭形状一致无法判定恢复成功。旧环境记录 bcftools 1.23-1-g638bee2d，当前压缩器、头部或重新编码可能改变字节。未匹配的文件另建数据集，保留新旧两套身份。

本次在用户主目录、SSD 工作区和 HDD 工作区部分目录按名称检索，尚未定位旧机的 230 万条主夹具或 205 样本 GATK 原件。未穷举深层目录或检查压缩包内部。

以下检查可在归档副本上运行。将 `archive` 设为保留旧相对路径的副本根目录，锁始终读自当前仓库。脚本也检查旧开发脚本未强制验证的 BCF CSI。

```bash
python3 - "${archive:?set archive to the recovery root}" <<'PY'
import csv, hashlib, sys
from pathlib import Path
root = Path(sys.argv[1])
base = Path("benchmarks/results/v0114-real-filter-subset")
with (base / "baseline.lock.tsv").open() as f:
    lock = dict(csv.reader(f, delimiter="\t"))
prefix = "tests/fixtures/osmanthus412.23chr_100k"
paths = dict(bgzf=prefix+".vcf.gz", bgzf_index=prefix+".vcf.gz.tbi",
             bcf=prefix+".bcf", bcf_index=prefix+".bcf.csi",
             plain="data/osmanthus412.subset.vcf")
for key, name in (("bgzf", "gzvcf"), ("plain", "vcf"), ("bcf", "bcf")):
    paths["golden_"+key] = base / "golden" / (name+".vcf")
failed = False
for key, rel in paths.items():
    path = root / rel
    ok = path.is_file() and path.stat().st_size == int(lock[key+"_bytes"])
    if ok:
        h = hashlib.sha256()
        with path.open("rb") as f:
            for chunk in iter(lambda: f.read(8 << 20), b""):
                h.update(chunk)
        ok = h.hexdigest() == lock[key+"_sha256"]
    print("OK" if ok else "CHECK", rel)
    failed |= not ok
raise SystemExit(int(failed))
PY
```

### 两套独立的 23,000 条夹具

以下命令仅供缺少归档副本时分组执行。设置 `main_bcf` 为已核验且带 CSI 的主夹具路径，`gatk_source` 为已核验的 205 样本源文件。使用空目录，避免脚本覆盖旧标注文件或与已跟踪的来源说明冲突。

```bash
set -euo pipefail
umask 077
stage=$(mktemp -d "${TMPDIR:-/tmp}/ng-recovery.XXXXXXXX")
export BCFTOOLS="$(command -v bcftools)" BGZIP="$(command -v bgzip)" TABIX="$(command -v tabix)"
export RECORDS_PER_CONTIG=1000 WRITE_PLAIN_VCF=1
tests/create-flagged-fixture.sh "$main_bcf" "$stage/osmanthus412.flags.23chr_1k"
tests/create-gatk-fixture.sh "$gatk_source" "$stage/osmanthus205.gatk.23chr_1k" 16
```

- [ ] **Flags** 用 [v0.13.2 环境记录](../benchmarks/results/v0132-development-gate/environment.txt)核对普通 VCF 和 BCF 的哈希。另查 TBI、CSI 计数及压缩文本解压结果。这里未找到两个索引的独立历史哈希。保留 `PASS;LowDP` 和 `LowDP;PASS` 的次序。用于其他矩阵的 `normalized.23k.bcf` 不可替代该文件。
- **历史归档**　GATK 对照[原始来源说明](../tests/fixtures/osmanthus205.gatk.23chr_1k.provenance.txt)中的源文件大小和 SHA、四份压缩文件与索引 SHA。Chr01 至 Chr23 各 1,000 条，七滤后应保留 1,059 条。普通 VCF 哈希见上述 v0.13.2 记录。412 样本数据无法重建这组文件。

## 3. 仅对缺件重建原版输出

- [ ] 每项先查备份，再决定是否重建。单独记录原版二进制 SHA、库版本、命令、输入和输出哈希、退出码及日志。工作站[原版二进制记录](../benchmarks/results/epyc-20261226/original.sha256)与 GATK 来源记录一致，PCA 另行核对。先用全新目录和独立输出前缀，避免覆盖已锁定的六份 `subset-samples-*.log`。原版每次执行一个输出，原版 `--recode` 输出普通 VCF。
- [ ] 查 `benchmarks/original-subset-*.time.txt`、`benchmarks/results/v010-original-*.time.txt` 的首行取得历史命令。按当前路径替换输入和输出前缀。对于只有[差异测试](../tests/differential.sh)可参考的任务，取其筛选参数，按原版输入与输出语义逐项试建。脚本中的候选程序命令不能直接用作原版命令。
- [ ] **区分过滤方案。** `subset-filtered-*` 包含 `--remove-indels --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 --min-meanDP 10` 等条件。七滤基线使用锁内的独立 `workload`，分别以 `--gzvcf`、`--vcf`、`--bcf` 运行原版，并将 `--stdout` 单独写入对应文件。禁止从一个格式的结果推定另外两个。
- [ ] **区分输入格式。** 常规文本标准使用 BGZF VCF。两个 `subset-filtered-bcf-recode*` 用 BCF 输入，原版 Character 字段或头部可能带有特殊字节，原样保存。另一个 `v010-chr1-1m.recode.bcf` 只取 BCF 的 chr1 至 1,000,000，保留 INFO，比较整个压缩容器。历史 `v010-original-recode-bcf.sha256` 对应整份文件，不能用于此区间。BGZF VCF 兼容测试则比较解压后的文本。
- [ ] **PCA 和 LD。** [v0.10.0 记录](versions/v0.10.0.md)明确 PCA 使用另编的带 LAPACK 的 VCFtools 0.1.17。保留 `population-a.txt`、`--max-missing 1 --thin 100000` 与两种归一化选项，记录 LAPACK 实现。LD 按历史参数独立运行。退出异常时即使文件存在也要隔离。详见[原版已知问题](original-vcftools-0.1.17-known-issues.md)。
- [ ] 每份重建结果与清单对应哈希逐一核对。哈希不符时先查输入字节、样本顺序、头部、筛选参数、工具与库版本。保留差异和实际输出，列为待核对。完整文件缺失时只能报告历史哈希比对，不能声称完成了 `cmp`。

## 4. 恢复验收

1. 将已核验的输入和标准文件按历史相对路径放入独立验证工作树，保留原档。执行 `sha256sum --check --strict tests/golden/SHA256SUMS`，再执行第 2 节的独立锁检查。只验现有文件会漏报缺件。
2. 重新运行 CMake 配置，使用 `ctest --test-dir "$build" -N` 核对 `input_backend_differential`、`differential_compatibility`、`adaptive_counts`、`adaptive_index_policy` 后再运行测试。v0.14.3 以主 BCF 的存在决定是否注册这四项，其中多项实际读取 Flags 夹具。缺件时其余测试通过不代表历史回归通过。
3. [开发验收](benchmark-workflow.md)另需三格式七滤任务在 1、2、4、8、16、32 线程逐文件比较。历史版本脚本会读取旧机计时，当前开发门禁的原版秒数和速度比已改为 NA。用独立结果目录保存 EPYC 同机对照，单列未跑、失败、哈希匹配和完整文件匹配。
