# IsoFlora

**0.1.2** · 单样本 C4 长读长转录组定量 · Python 3.10+

IsoFlora 从 IsoPrep 的条码 BAM 或同一文库的原始 FASTQ 分片出发，按细胞条码、基因和 UMI 汇总分子，输出基因与转录本表达矩阵、逐读段归属、带标签的 BAM 和离线质控报告。

IsoFlora quantifies genes and transcript isoforms in single-library C4 long-read data. The bundled synthetic BAM works with the standard Python installation and requires no external aligner.

[使用与算法手册](docs/guide.md) · [WDL 工作流](wdl/README.md) · [更新记录](CHANGELOG.md) · [测试与贡献](CONTRIBUTING.md) · [合成样例](examples/c4/)

[下载 IsoPrep perf.6 和 IsoFlora WDL 工具包](https://github.com/dawangran/IsoPrep/releases/download/v0.2.0rc3-perf.6/IsoPrep-perf6-IsoFlora-WDL.zip)，内含配套 wheel、预处理与定量工作流、输入模板和合成样例。[版本说明和校验文件](https://github.com/dawangran/IsoPrep/releases/tag/v0.2.0rc3-perf.6)

## 快速开始 · Quick start

在 Linux 环境中从仓库安装，运行 8 条合成读段的小样例。只需 Python 和 pip 安装的依赖。

```bash
git clone https://github.com/dawangran/IsoFlora.git
cd IsoFlora
python -m venv .venv
source .venv/bin/activate
python -m pip install .
isoflora --version

isoflora run --sample demo \
  --bam examples/c4/demo.bam --gtf examples/c4/genes.gtf \
  --isoform-mode consensus --end-audit \
  --min-genes 1 --min-cells 1 --threads 2 \
  --out-dir results/demo
```

打开 `results/demo/report.html`。预期看到 8 条主记录、2 个条码、6 个基因 UMI 和 6 个共识转录本 UMI。样例使用低阈值来保留小数据集中的两个条码。每次运行请指定新的输出目录。

## 选择输入

| 已有数据 | 入口 | 使用条件 |
| --- | --- | --- |
| 单文库 BAM | `isoflora run --bam` | 按坐标排序，保留原始读段，在 QNAME 或 Z 类型标签中提供 CB 和 UR |
| 同一文库的多个 FASTQ | `isoflora run --fastqs` | 另装 [IsoPrep](https://github.com/dawangran/IsoPrep) 及其依赖，提供参考、GTF 和条码白名单 |
| 未过滤的基因 UMI 矩阵 | `isoflora call-cells` | 使用 MEX 目录，可附加转录本矩阵 |
| 完整的 balanced 结果 | `isoflora discover` | 使用原参考和包含 tagged.bam 的完整运行目录 |

**0.1.2 命令行一次只接收一个 BAM。** 重复指定 `--bam` 只会保留最后一个路径。同一文库若有多个已排序的技术分片，先确认参考序列和顺序一致、主读段 ID 全局唯一，再合并并统一去重。[WDL 工作流](wdl/IsoFloraAnalysis.wdl) 会自动合并 `BamFile` 数组中的分片。独立文库请分别运行。

```bash
samtools merge -@ 6 -o S1.bam S1.part1.bam S1.part2.bam
```

CB 是 20 个碱基的细胞条码，UR 是 10 个碱基的原始 UMI，均只允许 A、C、G、T。默认 `--umi-method exact` 按相同 UMI 合并。需要按丰度和序列邻近关系校正时使用 `--umi-method directional`。

## 分析实际样本

基础安装包含 NumPy、SciPy 和 pysam。默认 `strict` 适合保守的注释链匹配，`consensus` 汇总同一分子的多条读段。下例使用 `balanced` 扩展转录本归属，并单独导出候选剪接链。请先在 PATH 中准备 minimap2，为同一版本的参考 FASTA 建好 `.fai` 索引，并提供匹配的 GTF。

```bash
isoflora run --sample S1 --bam S1.bam \
  --ref genome.fa --gtf genes.gtf.gz \
  --isoform-mode balanced --infer-peaks --infer-nested --discover \
  --umi-method exact --cell-calling auto --threads 6 \
  --index-cache reference-cache --out-dir results/S1
```

- 已预选条码的文库可用 `--cell-calling off`。重复处理同一参考时可复用可信的 `--index-cache` 目录。单次运行可省略缓存。
- `sensitive`、`comprehensive` 和 `balanced` 使用额外的比对证据。`assembled` 需要 StringTie 和 minimap2。
- `python -m pip install '.[excel]'` 后可用 `--xlsx`。安装 `'.[cluster]'` 后可用 `--cluster`。
- 查看 `isoflora run --help` 或[完整手册](docs/guide.md)获取其他模式、阈值和过滤规则。

## 阅读结果

| 路径 | 用途 |
| --- | --- |
| `report.html`、`qc/summary.json` | 离线报告和机器可读的质控指标 |
| `tagged.bam`、`assignments.tsv.gz` | 按读段追溯主层归属 |
| `matrix/raw/`、`matrix/filtered/` | 原始条码和通过质控的条码，均按 MEX 格式存储 |
| `matrix/filtered/transcript/` | 与 BAM 转录本标签对应的主层 |
| `matrix/filtered/transcript_balanced/` | 扩展整数计数，可结合 `balanced_additions.tsv.gz` 核验新增分子 |
| `matrix/filtered/transcript_expected/` | 含歧义分子分摊的实数估计 |
| `discovery/` | 启用候选发现后生成的 GTF、支持证据和独立矩阵 |
| `manifest.json` | 参数、版本、阶段耗时和完成状态 |

各转录本层共享分子，不能相加。候选剪接链仍需独立验证。`tools/select_balance.py` 可按证据类型排除扩展估计，`tools/without_prefix.py` 可移除 C4 前缀估计。`tools/explore.py` 可对照同一样本的 strict、assembled 和 consensus 结果。

## 验证安装

```bash
python -m unittest discover -s tests -v
```

缺少外部程序或可选依赖时，相关集成测试会跳过。使用 `python examples/demo.py demo-input` 可在新目录生成对应的两份合成 FASTQ、参考序列、注释和条码文件。[测试说明](CONTRIBUTING.md)列出了完整验证环境。
