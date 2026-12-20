# IsoFlora 0.1.2 工作流

[IsoFloraAnalysis.wdl](IsoFloraAnalysis.wdl) 使用 WDL 1.0，默认镜像为 `dawang02/isoflora:0.1.2`，运行平台为 Linux AMD64。每次提交一个文库，选择 BAM 或 FASTQ 一种输入。不同样本或独立建库的数据请分别提交，以免相同条码和 UMI 被合并。

## FASTQ 加速版

新版 [FASTQ 模板](IsoFloraAnalysis.fastq.example.json) 通过 `IsoFloraAnalysis.IsoPrepWheel` 加载[随包提供的 IsoPrep perf.6](isoprep-0.2.0rc3%2Bperf.6-py3-none-any.whl)。平台上请把这个输入指向上传的 wheel。任务会校验 SHA-256，再离线安装到当前任务目录。旧 JSON 可以继续指定原配的 perf.5 wheel。省略这一项时，公开的 0.1.2 镜像仍运行 perf.4。可以从 `manifest.json` 的 `versions.isoprep` 核对版本。已有 BAM 的流程跳过 IsoPrep。

在 8 核和至少两个分片时，默认并行处理两个 FASTQ，每个用 4 线程。条码判定仍按原始分片取独立证据。全部 cDNA 共用一次 minimap2 比对和一次坐标排序，无需手动拼接原始 FASTQ。perf.6 利用镜像已有的 ISA-L 加速条码阶段的 gzip 读写。默认开启 `StreamOrientation`，每片至少两个线程时将 cutadapt 输出直接传给 TSOclip，减少中间文件。如果自定义镜像中的 TSOclip 不支持标准输入，请设为 `false`。

## 多个样本共用同一参考

若只运行一次且没有现成索引，可直接使用普通 FASTQ 模板。多次使用相同 FASTA 时，可以把建索引的工作单独执行一次。

1. 复制[建索引模板](BuildIsoPrepIndex.inputs.example.json)为 `reference.json`，指定 `BuildIsoPrepIndex.Ref` 和 perf.6 的 `BuildIsoPrepIndex.IsoPrepWheel`。用[建索引工作流](BuildIsoPrepIndex.wdl)运行，保留两个输出文件。
2. 按[复用索引的 FASTQ 模板](IsoFloraAnalysis.indexed.example.json)填写每个样本。将建索引输出的 `MapIndex` 和 `MapManifest` 分别填入同名输入，保留原始 FASTA、GTF 和 wheel。BAM 模式无需这两个文件。
3. 建索引和运行样本应使用同一镜像。只加载可信来源的索引。任务核对 FASTA 和索引的大小、SHA-256、minimap2 版本和 `-x splice -k14 -w5` 参数。参考文件重新换行也需要重建索引。核对通过后，`manifest.json` 会记录 `isoprep_map_index`。

在项目根目录可以用 [with_index.py](with_index.py) 将 miniwdl 的输出自动填到已配置的 FASTQ 输入。每个样本只需执行后两条命令。保留建索引的输出目录，直到所有样本结束。

```bash
miniwdl run wdl/BuildIsoPrepIndex.wdl -i reference.json -o reference.outputs.json
python3 wdl/with_index.py inputs.json reference.outputs.json > indexed.inputs.json
miniwdl run wdl/IsoFloraAnalysis.wdl -i indexed.inputs.json -o outputs.json
```

小鼠 GRCm39 的该索引约 9.5 GB。若平台需要为每个任务从远端复制索引，请将传输时间计入总耗时，优先使用平台的共享文件或本地缓存。

## 先跑合成样例

在项目或解压目录的根目录运行，当前目录下应有 `wdl/` 和 `examples/`。以下命令需要已配置好 Docker 后端的 miniwdl。

```bash
miniwdl check wdl/IsoFloraAnalysis.wdl
miniwdl run wdl/IsoFloraAnalysis.wdl -i wdl/IsoFloraAnalysis.demo.json -o demo.outputs.json
```

在 `demo.outputs.json` 中找到 `IsoFloraAnalysis.summary` 指向的文件。样例应有 8 条主读段、2 个条码、6 个基因 UMI 和 6 个主层转录本 UMI。合成样例为保留小数据集设置了低阈值，实际样本请使用下表中的模板。

要验证 FASTQ 入口，在首次运行时生成 `demo-input/`，然后提交同样的工作流。

```bash
python3 examples/demo.py demo-input
miniwdl run wdl/IsoFloraAnalysis.wdl -i wdl/IsoFloraAnalysis.fastq.demo.json -o fastq.outputs.json
```

用同一组合成 FASTQ 验证复用索引时，在生成 `demo-input/` 后运行以下命令。两次输出的表达矩阵应当一致。

```bash
miniwdl run wdl/BuildIsoPrepIndex.wdl -i wdl/BuildIsoPrepIndex.demo.json -o demo.index.json
python3 wdl/with_index.py wdl/IsoFloraAnalysis.fastq.demo.json demo.index.json > demo.indexed.json
miniwdl run wdl/IsoFloraAnalysis.wdl -i demo.indexed.json -o demo.indexed.outputs.json
```

## 换成自己的数据

复制下表中相应的 JSON 为 `inputs.json`，改成平台可访问的文件路径。保留输入名的 `IsoFloraAnalysis.` 前缀。

| 数据 | 输入模板 | 要点 |
| --- | --- | --- |
| 单个 IsoPrep BAM | [单 BAM](IsoFloraAnalysis.inputs.example.json) | `BamFile` 是一项数组，无需 BAI。可加 `IsoPrepQC` 引用与 `SampleID` 一致的单样本 QC TSV |
| 同一文库的多个 BAM | [多 BAM](IsoFloraAnalysis.multibam.example.json) | 每个分片声明 `SO:coordinate`，参考序列名称、顺序和长度一致，主读段 ID 全局唯一。先用 samtools 合并，再统一去重 |
| 同一文库的原始长读长 FASTQ | [FASTQ 和两份 CSV](IsoFloraAnalysis.fastq.example.json) | `FastqFile` 支持一个或多个分片。容器内执行 IsoPrep，然后定量 |
| 已为相同参考建好索引的 FASTQ | [FASTQ 和索引](IsoFloraAnalysis.indexed.example.json) | perf.6 wheel、`MapIndex`、`MapManifest` 及建索引时的 FASTA |

共同输入为 `SampleID`、未压缩的基因组 FASTA `Ref` 和同一参考版本的 `Gtf`（可用 `.gtf.gz`）。`RefFai` 可省略，任务会在工作目录建立索引。已有索引须与 FASTA 匹配。BAM 须按坐标排序，保留原始的 CB（20 bp）和 UR（10 bp），不能使用已去重的 BAM 或定量输出的 `tagged.bam`。

FASTQ 模板沿用 IsoPrep 的 `Fulllength=all` 和 `ResolveSupportedTies=true`。镜像内置 C4 的 10 bp 条码白名单，其他条码设计请通过 `Whitelist` 提供匹配的 10 bp 列表，每行一条。细胞映射可按以下方式配置。

- 已有 IsoPrep 的 CSV 时，`WhiteFile` 带表头，第一列是细胞名，最后一列是用分号分隔的 20 bp 条码。`ValidFile` 第一列列出保留的细胞名。
- 已有两列 TSV 时，用 `ValidList` 替换上面两项。每行是 20 bp 条码和细胞名，不带表头。
- 没有细胞映射时，去掉这三项，使用 `CellKey=CB` 和 `CellCalling=auto`。按 `DB` 汇总时，FASTQ 模式要求提供映射，生成的列名为 `样本名_细胞名`。BAM 模式要求每条主读段都有 DB 标签。

```bash
miniwdl run wdl/IsoFloraAnalysis.wdl -i inputs.json -o outputs.json
```

使用 Cromwell 时可在已配置容器的后端运行 `java -jar cromwell.jar run wdl/IsoFloraAnalysis.wdl -i inputs.json`。StereoNote 如需内部镜像，可将 `DockerImage` 设为同一 0.1.2 镜像的内部地址。工作流同时声明了标准资源项和 StereoNote 的 `docker_url`、`req_cpu`、`req_memory`，miniwdl 会忽略后者和 `disks`。请按后端配置和数据量预留空间，尤其是多 BAM 合并和导出结果期间。

## 默认值和结果

| 输入 | 默认值 | 说明 |
| --- | --- | --- |
| `IsoformMode` | `balanced` | 支持 strict、assembled、consensus、sensitive、comprehensive、balanced |
| `InferPeaks`、`InferNested` | `true` | 在 sensitive、comprehensive 和 balanced 中启用探索性末端推断 |
| `Discover` | `true` | 仅在 balanced 中输出候选剪接链。没有候选时 GTF 可能为空 |
| `UmiMethod` | `exact` | 按相同 UMI 合并。需要按丰度和序列邻近关系校正时设为 `directional` |
| `CellKey`、`CellCalling` | `CB`、`auto` | 已预选细胞可设为 `off`，仍会执行表达质控。FASTQ 的 CSV 模板使用 `DB` 和 `off` |
| `MinMapq`、`MinGenes`、`MaxMito`、`MinCells` | 20、200、0.20、3 | 最低比对质量、最低基因数、最高线粒体比例和归一化矩阵的最低细胞支持数 |
| `Cpu`、`Mem`、`DiskGB` | 8、64、200 | CPU 核数、内存 GiB 和支持 `disks` 的后端申请的磁盘 GB |

先看 `report`、`summary` 和 `workbook`，再查看 `manifest` 中的版本、参数和完成状态。`resultFile` 是 `<SampleID>.isoflora.tar`。在空目录解包后从 `results/report.html` 打开报告，保留相对链接。原始和过滤后矩阵分别位于 `results/matrix/raw/`、`results/matrix/filtered/`。转录本主层、balanced 整数层和 expected 分摊层共享分子，不能相加。

为减少磁盘占用，BAM 和索引单独输出。恢复完整分析目录时，将 `taggedBam` 和 `taggedBai` 放回 `results/tagged.bam` 和 `results/tagged.bam.bai`。FASTQ 另有 `isoPrepBam` 和 `isoPrepBai`，原位置为 `results/isoprep/<SampleID>/01.data/`。启用候选发现时，`candidateGtf` 也可直接下载。
