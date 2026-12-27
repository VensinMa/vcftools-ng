# vcftools-ng @VERSION@ portable Linux x86_64

[简体中文](README.zh-CN.md)

This archive is ready to run after extraction. `bin` contains only the public
`vcftools-ng` launcher. Private bcftools 1.24 support for automatic CSI
construction is stored under `libexec`. HTSlib 1.24 and the required non-glibc
runtime libraries, including libdeflate 1.25 and reference BLAS and LAPACK
3.12.0 for PCA, are bundled.

Minimum platform

- Linux x86_64
- glibc 2.17 or newer
- tested on CentOS 7 and Ubuntu

Run a scan with automatic CPU allocation or choose an explicit budget.

```bash
./bin/vcftools-ng --version
./bin/vcftools-ng --vcf input.vcf --counts --out result
./bin/vcftools-ng --bcf input.bcf --threads 8 --counts --out bounded
```

Keep `bin`, `lib`, and `libexec` together. The launcher finds bundled files
relative to its own location, so the extracted directory can be moved.

The Linux scheduler considers simultaneously running commands with the same
user and CPU allocation. It needs no launcher or memory binding. Explicit
budgets still obey inherited CPU limits.

[Source, documentation and licenses](https://github.com/VensinMa/vcftools-ng/tree/v@VERSION@)
