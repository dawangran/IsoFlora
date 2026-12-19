"""Optional Excel summary of a single IsoFlora run."""

import argparse
import csv
from heapq import nsmallest
from itertools import count
from pathlib import Path

from . import __version__
from .report import (AUTO_LIMIT, CONSENSUS_FILES, CONSENSUS_NOTE, ENRICHMENT_LIMIT, MODEL_FILES,
                     PERCENTAGES, ambient_rows, call_details, consensus_rows, matrix_context,
                     realignment_sections)


def workbook(root: Path, stats: dict, args: argparse.Namespace) -> None:
    try:
        from openpyxl import Workbook
        from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError as exc:
        raise RuntimeError("Excel output requires pip install 'isoflora[excel]'") from exc

    qc = root / "qc"
    book = Workbook()
    book.remove(book.active)
    heading = PatternFill("solid", fgColor="007970")
    stripe = PatternFill("solid", fgColor="EFF7F6")
    white = Font(color="FFFFFF", bold=True)
    wrap = Alignment(vertical="center", wrap_text=True)

    def sheet(title, note, headers, widths):
        ws = book.create_sheet(title)
        ws.freeze_panes = "B3"
        ws.sheet_view.showGridLines = False
        ws.merge_cells(start_row=1, end_row=1, start_column=1, end_column=len(headers))
        ws["A1"] = note
        ws["A1"].font = Font(color="173642", bold=True, size=12)
        ws["A1"].alignment = wrap
        ws.row_dimensions[1].height = 40
        ws.row_dimensions[2].height = 24
        for i, (label, width) in enumerate(zip(headers, widths, strict=True), 1):
            ws.column_dimensions[get_column_letter(i)].width = width
            header = ws.cell(2, i, label)
            header.font, header.fill = white, heading

        numbers = count(3)

        def add(*values, percent=()):
            row = next(numbers)
            if any(isinstance(v, str) and len(v) > 36 for v in values):
                ws.row_dimensions[row].height = 36
            for col, value in enumerate(values, 1):
                cell = ws.cell(row, col)
                if isinstance(value, (str, Path)):
                    # Even strings beginning with '=' must be stored as literal text.
                    cell.value = ILLEGAL_CHARACTERS_RE.sub("�", str(value))
                    cell.data_type = "s"
                    cell.alignment = wrap
                else:
                    cell.value = value
                    if col in percent:
                        cell.number_format = "0.00%"
                    elif type(value) is int:
                        cell.number_format = "#,##0"
                if row % 2 == 0:
                    cell.fill = stripe
            return row

        return add

    def file_links(title, add, files):
        for path, label in files:
            if (root / path).is_file():
                row = add("文件", label, path)
                link = book[title].cell(row, 3)
                link.hyperlink = "../" + path
                link.font = Font(color="00655E", underline="single")

    add = sheet("样本概览", f"IsoFlora {__version__}　单样本质控　·　比例的分母为零时留空",
                ["指标", "数值", "统计口径"], [26, 28, 80])
    matrix_only = getattr(args, "command", "run") == "call-cells"
    assembled = "realignment" in stats and not matrix_only
    consensus = "consensus" in stats and not matrix_only
    calls = stats.get("cell_calling")
    active = calls and calls["method"] != "off"
    source = (matrix_context(args) if matrix_only
              else f"按 {args.cell_key} 分组，UMI 方法为 {args.umi_method}")
    add("样本", args.sample, source)
    if consensus:
        add("转录本归属", "分子共识 (consensus)", "全部条码和最终入选条码的证据分类见分子共识页。")
        tx_label, tx_note = "共识转录本分子", "原始矩阵中单读段可确定或多读段联合确定的基因分子数"
    elif assembled:
        add("转录本归属", "组装回贴 (assembled)", "组装模型与参考转录本的关联及逐读段判定见组装回贴页。")
        tx_label, tx_note = "回贴转录本分子", "按参考转录本 ID 汇总同基因、唯一归属的回贴结果，排除冲突分子"
    elif matrix_only:
        tx_label, tx_note = "转录本分子", "原始转录本矩阵计数总和"
    else:
        tx_label, tx_note = "严格转录本分子", "按严格转录本归属独立计数，排除冲突分子"
    for key, label, meaning in (
        ("primary_reads", "主记录", "含未比对记录，排除次级和补充比对"),
        ("excluded_nonprimary", "排除的比对记录", "次级与补充比对记录数"),
        ("mapped_reads", "已比对", "已定位的主记录，含低 MAPQ"),
        ("gene_reads", "基因归属读段", "唯一满足基因归属条件的主记录"),
        ("gene_umis", "基因分子", "原始基因矩阵计数总和，含未通过条码质控的分子"),
        ("transcript_umis", tx_label, tx_note),
        ("corrected_reads", "UMI 校正读段", "UB 与原始 UR 不同的主记录"),
        ("conflicting_molecules", "转录本冲突分子", "同组、同基因、同 UB 的路径证据互不相容"
         if consensus else "同组、同基因、同 UB 支持多个转录本"),
        ("observed_barcodes", "观察到的分组", "原始基因矩阵的列数，细胞身份需另行核实"),
        ("mitochondrial_genes", "线粒体基因", "纳入线粒体占比计算的基因行数。为零时请核对参考注释或名称匹配规则。"),
    ):
        if stats.get(key) is not None:
            add(label, stats[key], meaning)
    qc_pass = stats["passing_barcodes"]
    if calls:
        details = call_details(calls)
        add("判定方法", details["判定方法"],
            AUTO_LIMIT if calls["method"] == "auto" else "关闭判定时只按质控筛选，候选数留空")
        add("判定状态", details["判定状态"], "逐条码原因见条码质控页和 qc/per_barcode.tsv")
        add("基因 UMI 阈值", calls["threshold_umis"], "未设定或未检出分界时留空")
        add("非零条码组", calls["positive_barcodes"], "原始基因分子数大于零")
        ambient = ambient_rows(calls)
        if ambient:
            for row in ambient:
                add(*row)
            add("富集证据", "qc/ambient_evidence.tsv", ENRICHMENT_LIMIT)
        elif calls["method"] == "auto":
            add("背景检验模式", "off", "未检验相对背景的基因富集。")
        add("细胞候选", calls["called_barcodes"], "通过细胞判定的组数，未叠加质控")
        add("候选基因 UMI", calls["called_umis"], "候选组中的基因分子总数")
        qc_pass = calls["qc_pass_barcodes"]
    add("质控通过分组", qc_pass, "基因分子数大于零，检出基因数与线粒体分子占比均达标")
    add("最终入选", stats["passing_barcodes"], "细胞候选与通过质控的交集" if active else "仅按质控筛选")
    for label, numerator, denominator, meaning in (
        ("比对率", "mapped_reads", "primary_reads", "已比对主记录 ÷ 全部主记录"),
        ("基因归属率", "gene_reads", "mapped_reads", "基因归属读段 ÷ 已比对主记录"),
        ("最终入选率", "passing_barcodes", "observed_barcodes", "最终入选分组 ÷ 观察到的分组"),
    ):
        if stats.get(numerator) is None or stats.get(denominator) is None:
            continue
        n = stats[denominator]
        add(label, stats[numerator] / n if n else None, meaning, percent=(2,))
    n = stats["observed_barcodes"]
    add("质控通过率", qc_pass / n if n else None, "质控通过分组 ÷ 观察到的分组", percent=(2,))
    if not matrix_only:
        add("基因测序饱和度", stats["gene_saturation"], "1 − 基因分子数 ÷ 基因归属读段数", percent=(2,))
    if "barnyard" in stats:
        add("跨物种混合率", stats["barnyard"]["mixed_rate"],
            "剔除低信号后，混合组数 ÷（人源单一组数 + 鼠源单一组数 + 混合组数）", percent=(2,))
        add("总体纯度", stats["barnyard"]["overall_purity"],
            "剔除低信号后，单一物种组的主物种分子总数 ÷ 这些组的全部分子总数", percent=(2,))

    if consensus:
        add = sheet("分子共识", CONSENSUS_NOTE, ["指标", "全部条码", "最终入选"], [40, 32, 45])
        for label, raw, selected, percent in consensus_rows(stats):
            add(label, raw, selected, percent=(2, 3) if percent else ())
        file_links("分子共识", add, CONSENSUS_FILES)

    if assembled:
        add = sheet("组装回贴", "按参考转录本 ID 定量。模型数、读段数、去重后分子数分别统计。明细链接相对于本工作簿。",
                    ["环节", "指标", "数值或说明"], [22, 47, 78])
        for title, values, note in realignment_sections(stats):
            for label, value in values.items():
                add(title, label, value, percent=(3,) if label in PERCENTAGES else ())
            row = add(title, "判定说明", note)
            book["组装回贴"].row_dimensions[row].height = 90
        file_links("组装回贴", add, MODEL_FILES)

    headers = "分组 主记录 已比对 基因归属读段 基因分子 检出基因 线粒体分子 线粒体占比 转录本分子 通过质控".split()
    widths = [30, 13, 13, 18, 14, 13, 15, 15, 15, 14]
    if calls:
        headers += ["排名", "细胞候选", "判定原因", "质控原因", "最终入选"]
        widths += [13, 14, 35, 26, 14]
    note = "按基因分子数降序列出前 1,000 组。完整数据见 qc/per_barcode.tsv。线粒体占比按基因分子数计算。"
    if matrix_only:
        note += "未提供的读段和转录本数据留空。"
    add = sheet("条码质控", note, headers, widths)
    with (qc / "per_barcode.tsv").open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        top = nsmallest(1000, rows, key=lambda r: (-int(r["gene_umis"]), r["barcode"]))
        fields = ("primary_reads", "mapped_reads", "gene_reads", "gene_umis", "genes", "mito_umis")
        for row in top:
            mito = float(row["mito_fraction"]) if row.get("mito_fraction") else None
            tx = int(row["transcript_umis"]) if row.get("transcript_umis") else None
            values = [int(row[k]) if row.get(k) else None for k in fields]
            flags = [row.get("qc_pass", row["passed"]) == "1"]
            if calls:
                flags += [float(row["rank"]) if row.get("rank") else None,
                          row["called"] == "1" if row.get("called") else None,
                          row.get("call_reason"), row.get("qc_reason"), row["passed"] == "1"]
            add(row["barcode"], *values, mito, tx, *flags, percent=(8,))

    if not matrix_only:
        add = sheet("饱和度", "对基因归属读段做无放回抽样。期望饱和度 = 1 − 期望分子数 ÷ 抽样读段数。",
                    ["计划抽样比例", "抽样读段数", "期望分子数", "期望饱和度"], [20, 20, 26, 20])
        with (qc / "saturation.tsv").open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sat = row["expected_saturation"]
                add(float(row["fraction"]), int(row["gene_reads"]), float(row["expected_molecules"]),
                    float(sat) if sat else None, percent=(1, 4))

    add = sheet("分项统计", "字段对应 qc/summary.json。缺失或不适用的指标留空。",
                ["模块", "字段", "数值"], [24, 45, 30])
    def add_section(section, values):
        for key, value in values.items():
            if isinstance(value, dict):
                add_section(f"{section}.{key}", value)
            else:
                add(section, key, value, percent=(3,) if key in PERCENTAGES else ())

    for section, values in stats.items():
        if isinstance(values, dict):
            add_section(section, values)

    add = sheet("运行参数", "本次命令参数。多文件输入逐行列出，完整环境信息见 manifest.json。",
                ["参数", "取值"], [30, 95])
    for key, value in vars(args).items():
        for item in value if isinstance(value, list) else [value]:
            add(key, item)
    for ws in book:
        ws.auto_filter.ref = f"A2:{get_column_letter(ws.max_column)}{ws.max_row}"
    book.save(qc / "metrics_summary.xlsx")
