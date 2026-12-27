# vcftools-ng @VERSION@ Linux x86_64 便携版

[English](README.md)

解压后即可运行。需要 Linux x86_64 和 glibc 2.17 或更新版本。
发布测试覆盖 CentOS 7 和 Ubuntu 20.04。

在解压目录中运行以下命令。前两条分别查看版本、用默认线程策略统计等位基因。
最后一条把 BCF 统计任务限制在 8 个线程以内。

```bash
./bin/vcftools-ng --version
./bin/vcftools-ng --vcf input.vcf --counts --out result
./bin/vcftools-ng --bcf input.bcf --threads 8 --counts --out bounded
```

移动目录时请保留 `bin`、`lib`、`libexec` 的相对位置。
`bin/vcftools-ng` 是用户入口。程序在需要自动创建 CSI 时调用内置的
bcftools 1.24。包内还提供 HTSlib 1.24、libdeflate 1.25、参考 BLAS 和
LAPACK 3.12.0 等运行库。

在 Linux 上，同一用户在相同 CPU 分配范围内并发运行的命令可以自动协调
CPU 使用，无需额外启动器或内存绑定。显式指定 `--threads` 仍受已有的
CPU 资源限制。

[对应版本的源码、说明与许可证](https://github.com/VensinMa/vcftools-ng/tree/v@VERSION@)
