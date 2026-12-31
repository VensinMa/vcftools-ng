# BCF 压缩写入的额外检查

这组检查专门覆盖顺序生成记录、并行压缩和写入失败回滚。它使用 23,000 条记录，未计入线程性能表的输出比较数。

## 两组输入

在每条染色体取前 1,000 条记录，共 23 条染色体、412 个样本。第一组按这些位置直接从 230 万条记录的 BCF 提取，第二组由[既有测试脚本](../../../tests/create-flagged-fixture.sh)加入人工 FILTER、INFO 标志和样本过滤标签。以下摘要对应本次输入和解压后的 VCF。

| 文件 | SHA-256 |
|---|---|
| 原始位点子集 BCF | `94739dc4c1b3590c42d4258991959f063419c2f83cf9bf827e0a154966d9bf53` |
| 该子集的 VCFtools 0.1.17 与开发版输出 | `22caf97a714bd07e722260621230881ecb5d2721a5cef3987f128a2f1b7a6569` |
| 加标记的 BCF | `704d5ddf232e3c541a5c532bfff9926d4d8d49961ff40acd1c66de5e392422a0` |
| 加标记的 VCFtools 0.1.17 输出 | `fee6233b8a70087948dbe926c8ce0301234847b24a8c8066e7747a4b8cb4978a` |
| 加标记的 v1.0.1 和开发版输出 | `e0662fabd75cd5a832ac0159abe26a08cdb43b0f10355961774431c613577afc` |

两组使用相同参数。原版使用 `--stdout`，开发版使用文件输出并用 bgzip 解压比较。下例中 `INPUT`、`ORIGINAL` 和 `DEV` 分别为 BCF 输入、VCFtools 0.1.17 和便携开发程序的路径。

```bash
set -euo pipefail
args=(--bcf "$INPUT" --minGQ 10 --recode --recode-INFO-all)
"$ORIGINAL" "${args[@]}" --stdout >reference.vcf
"$DEV" "${args[@]}" --no-log-file --out default
bgzip -dc default.recode.vcf.gz >default.vcf
bcftools query -f '[%FT\t]\n' "$INPUT" >input.ft  # 仅加标记组
```

- 原始位点子集的便携版默认、原生 1 线程、ASan 和 UBSan 构建 64 与 96 线程，解压后均与原版逐字节一致。
- 加标记组中，v1.0.1 手动 96 线程、开发便携版默认、1 及 96 线程的压缩文件完全一致。原生 1 线程及带检查的 64、96 线程均得到相同内容。这组与 VCFtools 0.1.17 **存在差异**，详见下文。
- 两组都在已存在输出的路径注入压缩写入失败，使用测试开关 `VCFTOOLS_NG_TEST_FAIL_WRITER_AFTER_BLOCKS=1250`。96 线程进程按预期报错退出，原有压缩文件逐字节保持不变，检查构建日志未报告内存或未定义行为错误。

## 加标记组与 VCFtools 0.1.17 的差异

逐行对齐比较了 47 行头部、23,000 条记录及全部 9,476,000 个样本值。

- 17,250 条记录含有 `Hotspot` 或 `Artifact` 标志。vcftools-ng 按 Flag 类型写出键，原版在键名后加 `=1`。去掉这两个标志的 `=1` 后，全部 INFO 字段一致。
- 9,476,000 个 `FORMAT/FT` 值都与原版不同。开发版逐个保留与 bcftools 1.25 从输入读取的相同字符串，原版逐个给出该记录等宽填充后字符串的最后一个字节，其中包括 NUL。
- 其余字段逐字节一致，含该输入的 `RNC` 字符字段。两者都保留旧有的 RNC 末字节行为，文本可含 NUL。需要标准文本时参考[已知兼容性限制](../../../docs/parameter-compatibility.md#deliberate-boundaries-and-original-defects)。这些行为在此次线程调整之前已存在。

目录中有上述三个本地文件时，可用下面的检查逐字段复现加标记组的结论。只在确认 INFO 和 FT 差异范围时拆分字段，正式线程测试始终比较完整文件。

```python
from itertools import zip_longest

sites = info = samples = header = 0
with open("reference.vcf", "rb") as old, open("default.vcf", "rb") as new, open("input.ft", "rb") as source:
    for before, after in zip_longest(old, new):
        if before.startswith(b"#"):
            assert before == after
            header += 1
            continue
        a, b = (row.rstrip(b"\n").split(b"\t") for row in (before, after))
        ft = next(source).rstrip(b"\n").split(b"\t")[:-1]
        assert len(a) == len(b) == 421 and len(ft) == 412
        assert a[:7] == b[:7] and a[8] == b[8] and a[8].endswith(b":FT")
        info += a[7] != b[7]
        assert a[7].replace(b"Hotspot=1", b"Hotspot").replace(b"Artifact=1", b"Artifact") == b[7]
        width = max(map(len, ft))
        for x, y, value in zip(a[9:], b[9:], ft):
            left, _, last = x.rpartition(b":")
            right, _, full = y.rpartition(b":")
            assert left == right and last != full == value
            assert last == (value[-1:] if len(value) == width else b"\0")
            samples += 1
        sites += 1
    assert not source.read()
assert (header, sites, info, samples) == (47, 23000, 17250, 9476000)
```
