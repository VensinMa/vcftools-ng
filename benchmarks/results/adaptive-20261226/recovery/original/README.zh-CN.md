# 重建 18 份历史原版输出

在私有的空工作目录内运行。脚本从给定仓库读取校验清单和两个群体文件，输入目录需提供已恢复的 `subset.vcf.gz` 和 `subset.bcf`。设 `scripts` 为本目录，`repo` 为项目根目录，`input` 为压缩输入目录，`original` 为 VCFtools 0.1.17 可执行文件本体。默认使用 Linux 逻辑 CPU 168–181，每个原版进程绑定一核。若迁移到其他主机，请将脚本里的 CPU 编号改为实际可用编号。

```bash
set -euo pipefail
umask 077
bash "$scripts/reproduce.sh" "$repo" "$input" "$original"
python3 "$scripts/verify.py" "$repo" > independent.tsv
cmp verified.tsv independent.tsv
```

## 原版证据

- 16 份输出使用与 `benchmarks/results/epyc-20261226/original.sha256` 对应的原版二进制。PCA 在此二进制中不可用，另两份使用 Bioconda 配方 `vcftools-0.1.17-pl5321h077b44d_0` 锁定的上游源码，核对源码包哈希后原样编译 C/C++ 文件，启用 `HAVE_LIBLAPACK`。本次使用 GCC 15.2 和 Ubuntu 24.04 的参考 BLAS、LAPACK 3.12.0-3build1。脚本验证该系统发行版本的签名、包索引、软件包和库文件，仅在工作目录私有解包。
- 常规统计、LD、PCA 和 diff 的参数对应 `benchmarks/results/v010-original-*.time.txt`，频率对应 `benchmarks/original-subset-freq2.time.txt`。两份 BCF 输入转 VCF 的十个过滤参数及 chr1 的 BCF 区间对应 `tests/differential.sh`，转换使用原版命令。每份输出由独立的原版进程生成。
- `verified.tsv` 逐行列出原版退出码、字节数、历史锁、实测 SHA-256 和二进制哈希。必须退出码为零且 SHA-256 符合历史清单，结果才会链接到 `tests/golden`。异常输出留在 `work`。18 份均命中历史 SHA-256，共 3,291,648,965 字节。历史原件缺失，未直接与旧机原件比较。
- `inputs.sha256` 记录两个群体文件和两份输入的锁，`toolchain.tsv` 记录原版二进制、源码包和动态库的内容身份。所有原始输入、输出、程序、临时文件和日志留在本机。

## PCA 数值库

`pca-comparison.tsv` 以匹配历史锁的 Ubuntu 24.04 参考库为基准，比较同一原版二进制调用不同数值库所得的两类 PCA 输出。每个数值库下均用同一 BGZF 输入和原版参数。系统参考库 3.12.1、OpenBLAS 0.3.34 的 Zen 和 Haswell 内核及 Ubuntu 24.04 的 OpenBLAS 0.3.26 Haswell 内核均未精确匹配。将每一列特征向量的正负号对齐后，前 8 列在输出精度下完全一致，末两列对应接近零的特征值，方向仍有差异。原始文件未作数值变换。原版对照只说明本数据和版本的实测结果。

`candidate-pca.tsv` 是单独的验收记录。复核冻结候选需额外提供 `subset.bcf.csi`。在上述重建目录执行以下命令。脚本在私有临时目录中使用单进程的 `LD_LIBRARY_PATH`，使候选加载对应的 LAPACK 3.12.0，并通过动态加载器日志检查 `dgeev_` 的实际来源。两个候选输出均通过历史 SHA-256 和独立原版文件的 `cmp`。这项检查仅适用于已核验的候选与库组合，没有更改系统或默认运行环境。

```bash
bash "$scripts/verify-candidate-pca.sh" "$repo" "$input" "$candidate"
```
