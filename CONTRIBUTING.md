# 开发和验证

在 Python 3.10 或更新版本的独立环境中，从仓库根目录执行以下命令。

```bash
python -m pip install -e '.[excel]' build
python -m unittest discover -s tests -v
python -m build
```

测试使用标准库 unittest。缺少可选软件时请检查日志中的跳过原因。

| 范围 | 额外要求 |
| --- | --- |
| Excel 和聚类 | `python -m pip install -e '.[excel,cluster]'` |
| 比对与组装 | PATH 中提供 minimap2 和 StringTie |
| FASTQ 全流程 | IsoPrep perf.4、cutadapt、tsoclip、pigz、minimap2 及支持 `merge -o` 的 samtools |

从 [README](README.md) 运行合成 BAM 示例可以验证基本功能。`examples/demo.py` 使用固定随机种子生成同一文库的两个 FASTQ 分片，跨分片有重复分子。保留这些重复可以检查 UMI 去重是否正确。更多示例见[使用与算法手册](docs/guide.md)。

提交修改时请附带最小合成复现和预期结果。调整定量规则时说明影响哪些输出层，并检查同一分子是否被重复计数。性能对照请记录输入规模、线程数、索引缓存状态、耗时及峰值内存。

请勿提交真实样本、个人标识符、原始运行清单、访问凭据、参考基因组或大型索引。报告问题时请附上软件版本、可复现命令和脱敏后的报错。
