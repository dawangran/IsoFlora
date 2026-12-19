"""Self-contained QC report, usable offline without a plotting stack."""
import csv
from html import escape
import math

from . import __version__


AUTO_LIMIT = "背景条码的分子数也可能呈双峰分布，单凭丰度分界可能高估细胞数。"
ENRICHMENT_LIMIT = "该检验偏向标记基因信号强的条码，富集证据无法单独确认细胞身份。"
MODEL_NOTE = ("同链模型的两端偏差各须 ≤50 bp。多外显子要求内含子链一致，单外显子要求双向覆盖均 ≥90%。"
              "仅对唯一关联的参考转录本定量。转录本矩阵和 BAM 的 TX 标签均使用参考转录本 ID。")
REALIGN_NOTE = ("按比对得分 AS 和读段比对长度比较候选。并列最优指向不同转录本、基因不一致、"
                "方向不符或缺少唯一参考转录本时，保留基因组归属结果，跳过转录本计数。"
                "多外显子模型还要求基因组比对至少跨过一个剪接点，观察到的内含子链须与模型的连续部分完全相符，每段锚定至少 8 bp。单外显子模型只接受未剪接比对。")
MODEL_FILES = (
    ("transcriptome/models.gtf", "组装 GTF"), ("transcriptome/models.fa", "组装 FASTA"),
    ("transcriptome/model_links.tsv", "模型关联明细"),
    ("transcriptome/realignments.tsv.gz", "逐读段回贴判定"),
)
CONSENSUS_FILES = (
    ("matrix/filtered/transcript_balanced/matrix.mtx.gz", "C4 扩展整数矩阵"),
    ("matrix/filtered/transcript_expected/matrix.mtx.gz", "探索性期望计数矩阵"),
    ("balanced_additions.tsv.gz", "C4 扩展整数归属"),
    ("unassigned_chains.tsv.gz", "跨组重复的未归属剪接链"),
    ("matrix/filtered/unassigned_chain/matrix.mtx.gz", "未归属剪接链矩阵"),
    ("balanced_checks.tsv.gz", "C4 逐副本复核"),
    ("allocation.tsv.gz", "歧义分子分配权重"),
    ("ambiguous_chains.tsv.gz", "歧义分子的实测剪接链和双端支持"),
    ("sensitivity_additions.tsv.gz", "高召回新增分子与层级"),
    ("sensitivity_checks.tsv.gz", "高召回逐副本检查明细"),
    ("matrix/filtered/transcript_concordant/matrix.mtx.gz", "筛选后局部证据一致矩阵"),
    ("matrix/filtered/transcript_sensitive/matrix.mtx.gz", "筛选后高召回矩阵"),
    ("molecules.tsv.gz", "逐分子归属"),
    ("paths.tsv.gz", "逐读段候选路径"),
    ("boundary_exclusions.tsv.gz", "内部剪接边界排除明细"),
    ("path_checks.tsv.gz", "剪接与末端偏差复核明细"),
    ("chain_checks.tsv.gz", "完整剪接链复核与未通过原因"),
    ("rescues.tsv.gz", "补充归属候选与采纳记录"),
    ("recall_alignments.tsv.gz", "全参考转录本竞争比对"),
    ("recall_minimap2.log", "召回比对日志"),
    ("recall_genome.tsv.gz", "未剪接候选的全基因组复核"),
    ("recall_genome.log", "基因组复核日志"),
    ("splice_alignments.tsv.gz", "多外显子候选竞争比对"),
    ("splice_minimap2.log", "多外显子复核日志"),
    ("splice_genome.tsv.gz", "多外显子候选基因组复核"),
    ("splice_genome.log", "多外显子基因组复核日志"),
    ("gene_overlaps.tsv.gz", "重叠基因逐读段判定"),
    ("end_evidence.tsv.gz", "逐分子 3′ 端证据"),
    ("end_resolution.tsv.gz", "歧义分子原始候选与末端判定"),
    ("qc/end_clusters.tsv.gz", "跨组重复出现的远端位置"),
    ("qc/path_support.tsv.gz", "转录本路径支持度"),
)
CONSENSUS_NOTE = ("在基因的全部参考转录本中核对路径，同组、同基因、同 UB 的读段候选取交集。"
                  "仅 unique 和 joint 计入转录本矩阵，每个分子计一次。计入比例以本列基因 UMI 总数为分母。")
_CONSENSUS_STATUS = (
    ("unique", "单读段可确定"),
    ("joint", "多读段联合确定"),
    ("ambiguous", "归属未定"),
    ("conflict", "路径冲突"),
    ("unsupported", "无可用路径"),
)
_MODEL_STATUS = {
    "exact": "多外显子坐标完全一致",
    "chain_match": "内含子链一致且端点达标",
    "single_exon": "单外显子匹配",
    "ambiguous_transcript": "同基因转录本并列",
    "ambiguous_gene": "多基因歧义",
    "unknown_strand": "链方向未知",
    "ends_outside": "内含子链一致但端点超限",
    "gene_only": "仅关联参考基因",
    "unmatched": "无可用参考关联",
}
PERCENTAGES = {"mixed_rate", "overall_purity", "threshold", "最低读段覆盖率", "最低模型覆盖率",
               "min_query_coverage", "min_model_coverage"}


def consensus_rows(stats):
    """Compare molecule evidence before and after barcode selection."""
    raw, selected = (stats["consensus"][k] for k in ("raw", "filtered"))
    for key, label in _CONSENSUS_STATUS:
        yield f"{label} ({key})", raw[key], selected[key], False
    totals = [sum(layer[k] for k, _ in _CONSENSUS_STATUS) for layer in (raw, selected)]
    assigned = [layer["unique"] + layer["joint"] for layer in (raw, selected)]
    rates = [n / total if total else None for n, total in zip(assigned, totals)]
    yield "基因 UMI 总数", totals[0], totals[1], False
    yield "计入转录本矩阵", assigned[0], assigned[1], False
    yield "计入比例", rates[0], rates[1], True
    if "sensitivity" in stats:
        info = stats["sensitivity"]
        for key, label in (("concordant", "局部证据一致矩阵总量"), ("sensitive", "高召回矩阵总量"),
                           ("observed_chains", "主矩阵歧义分子中匹配整链的 UMI"),
                           ("nested_peak", "高召回新增双端支持的嵌套模型"),
                           ("added", "高召回比主矩阵新增"), ("near", "新增近邻接点"),
                           ("boundary", "新增外端越界"), ("anchor", "新增短锚点"),
                           ("clipped", "新增软剪切区间复核"), ("intact", "新增完整链锚点复核"),
                           ("edge", "新增竞争外显子边界复核"),
                           ("single_span", "新增单外显子区间复核"), ("full_span", "新增整链范围复核"),
                           ("refit", "新增接点序列复核"), ("c4_prefix", "新增 C4 条码端主片段"),
                           ("outer", "新增完整链外端复核"), ("context", "新增接点组合复核"),
                           ("paired", "新增同位点分段"), ("mono", "新增单外显子"),
                           ("exon", "新增唯一外显子片段"), ("raw_better", "其中原始接点局部更优")):
            if key in info["raw"]:
                yield label, info["raw"][key], info["filtered"][key], False
    if "balance" in stats:
        info = stats["balance"]
        for key, label in (("balanced", "扩展整数矩阵总量"), ("added", "扩展整数新增"),
                           ("edge_span", "其中外显子边界"), ("short_anchor", "其中短锚点"),
                           ("terminal_span", "其中模型末端越界"), ("local_shift", "其中局部接点偏移"),
                           ("c4_segment", "其中 C4 主片段"), ("single_model", "其中单模型单外显子"),
                           ("paired_chain", "其中同位点双段同链"), ("c4_full", "其中 C4 完整主链"),
                           ("c4_supported", "其中跨组支持的 C4 主链"),
                           ("single_supported", "其中跨组支持的单外显子"),
                           ("paired_junction", "其中双段共同接点核验"),
                           ("c4_one_junction", "其中跨组支持的单接点主链"),
                           ("path_tip", "其中短端越界的精确链"), ("path_refit", "其中双窗口接点复核"),
                           ("chain_umis", "未归属重复剪接链 UMI"), ("chain_ids", "未归属重复剪接链种数"),
                           ("fractional", "分配权重的歧义分子"), ("expected", "期望矩阵总量")):
            if key in info["raw"]:
                yield label, info["raw"][key], info["filtered"][key], False
    if "end_resolution" in stats:
        info = stats["end_resolution"]
        for key, label in (("examined", "复核前归属未定"), ("total", "其中由末端证据确定"),
                           ("tail", "逐副本尾信号"), ("peak", "探索性跨组末端推断"),
                           ("nested", "探索性推断 5′ 嵌套")):
            if key in info["raw"]:
                yield label, info["raw"][key], info["filtered"][key], False
    if "rescues" in stats:
        for key, label in (("total", "其中补充归属"), ("terminal", "完整链外端延伸"),
                           ("mono_exon", "单外显子部分覆盖"), ("junction", "单接点序列复核"),
                           ("mixed", "多类补充证据")):
            counts = stats["rescues"]
            yield label, counts["raw"][key], counts["filtered"][key], False
        if "supported_terminal" in counts["raw"]:
            for key, label in (("supported_terminal", "跨组支持的外端延伸"),
                               ("supported_junction", "跨组支持的单接点校正")):
                yield label, counts["raw"][key], counts["filtered"][key], False
        if "fragment_mono" in counts["raw"]:
            for key, label in (("fragment_mono", "单外显子 3′ 片段"),
                               ("fragment_terminal", "多外显子模型的 3′ 片段"),
                               ("fragment_anchor", "排除弱锚点后的唯一链"),
                               ("fragment_partial", "5′ 端序列支持的部分链")):
                yield label, counts["raw"][key], counts["filtered"][key], False
        if "recall_mono" in counts["raw"]:
            for key, label in (("recall_mono", "回贴确认的单外显子片段"),
                               ("recall_exon", "回贴确认的多外显子模型片段"),
                               ("recall_chain", "回贴确认的精确链越界"),
                               ("recall_shift", "回贴确认的单接点偏移")):
                yield label, counts["raw"][key], counts["filtered"][key], False
        if "path_shift" in counts["raw"]:
            for key, label in (("path_shift", "单接点偏移复核"),
                               ("path_prefix", "上游外显子序列复核"),
                               ("path_outer", "单侧外端复核")):
                yield label, counts["raw"][key], counts["filtered"][key], False
        if "chain_anchor" in counts["raw"]:
            for key, label in (("chain_anchor", "弱接点以外的独立剪接证据"),
                               ("chain_pair", "同位点反向分段复核")):
                yield label, counts["raw"][key], counts["filtered"][key], False
        if "splice_chain" in counts["raw"]:
            for key, label in (("splice_chain", "精确链边界复核"),
                               ("splice_anchor", "单弱接点复核"),
                               ("splice_shift", "接点局部序列校正"),
                               ("splice_micro", "小外显子序列支持")):
                yield label, counts["raw"][key], counts["filtered"][key], False
    if "end_audit" in stats:
        audit = stats["end_audit"]
        for key, label in (("near", "尾信号距注释 3′ 端 ≤25 bp"),
                           ("intermediate", "尾信号处于过渡范围"),
                           ("distant", "尾信号距注释 3′ 端 >50 bp"),
                           ("full_distant", "其中完整精确链与远端同读段"),
                           ("discordant", "同分子尾位置分歧"),
                           ("priming_risk", "仅有下游富 A/T 风险信号"),
                           ("no_signal", "无可用软剪切尾信号"),
                           ("unknown_strand", "无法确定注释方向"),
                           ("clusters", "跨组重复远端位置数")):
            yield label, audit["raw"][key], audit["filtered"][key], False

    if "discovery" in stats:
        info = stats["discovery"]
        for key, label in (("detected", "双端复现候选数"), ("umis", "候选结构支持 UMI")):
            yield label, info["raw"][key], info["filtered"][key], False
        yield "候选中有跨组尾信号支持的结构数", info["decisions"].get("tail_supported", 0), None, False


def _consensus_table(stats):
    rows = []
    for label, raw, selected, percent in consensus_rows(stats):
        fmt = ".2%" if percent else ","
        cells = "".join(f"<td>{format(n, fmt) if n is not None else '—'}</td>" for n in (raw, selected))
        rows.append(f"<tr><th>{label}</th>{cells}</tr>")
    overlap = ""
    if "overlap_resolution" in stats:
        counts = stats["overlap_resolution"]
        overlap = (f"<p>全部条码中，{sum(counts.values()):,} 条读段与多个基因重叠，"
                   f"其中 {counts.get('resolved', 0):,} 条通过剪接链确定了基因。"
                   "读段仍需按 UMI 去重并单独判定转录本。</p>")
    note = ("<p>3′ 端复核单独报告已计入的转录本 UMI。软剪切尾可能来自未剪净的引物，"
            "缺少信号也可能由前处理造成。重复位置不直接计为新转录本。</p>"
            if "end_audit" in stats else "")
    if "end_resolution" in stats:
        note += ("<p>末端复核仅处理原本未定的剪接分子。跨组支持排除本条码或本组，"
                 "推断结果不会反向支持其他分子。重复截短可能模拟真实末端。</p>")
        if "nested" in stats["end_resolution"]["raw"]:
            note += ("<p>已启用探索性 5′ 嵌套推断。两个候选的 3′ 端相同，"
                     "即使其他条码重复观察到短链，也不能排除来自长模型的截短片段。</p>")
    if "fragment_mono" in stats.get("rescues", {}).get("raw", {}):
        note += ("<p>3′ 片段未直接观测剪接接点。多外显子片段须由另两个分组的完整链支持。"
                 "路径支持度表单列无接点分子，弱锚点和推断的接点不计入直接支持。</p>")
    if "recall_mono" in stats.get("rescues", {}).get("raw", {}):
        note += ("<p>召回模式将候选读段与全部注释转录本竞争比对。比对通过后仍需按分子核对。"
                 "无剪接片段仅支持模型归属，不能证实完整转录本。汇总时请同时检查高丰度基因。</p>")
    if "sensitivity" in stats:
        note += ("<p>三份转录本矩阵逐层包含，不可相加。主矩阵与 BAM 保持一致。"
                 "高召回层估计与注释相容的表达，可能包含真实新接点和截短片段。"
                 "新增分子、原始接点更优标记和拒绝原因见高召回明细。</p>")
    if "balance" in stats:
        note += ("<p>扩展整数矩阵包含高召回层。单外显子估计可能受同源基因影响，分段估计可能受嵌合影响。"
                 "期望矩阵另将有多个直接支持模型的歧义 UMI 按其他分组支持数加一后分摊。"
                 "权重未校准，不代表已确定 ID。各矩阵不可相加。BAM 仅记录主层。</p>")
    if "chain_umis" in stats.get("balance", {}).get("raw", {}):
        note += ("<p>未归属剪接链矩阵保留其他条码与不同 UMI 也观测到的原始接点组合。"
                 "这些读段未获转录本 ID，可能是部分链或重复出现的比对误差，不计入表达矩阵。</p>")
    if "observed_chains" in stats.get("sensitivity", {}).get("raw", {}):
        note += ("<p>歧义链矩阵只统计主矩阵未定、所有副本均匹配同一完整注释接点链的分子。"
                 "该链可能是长转录本的局部片段。它与高召回层可有重叠，请勿相加。"
                 "双端聚集支持的嵌套模型仍有系统性 5′ 截短风险。</p>")
    if stats.get("sensitivity", {}).get("raw", {}).get("c4_prefix"):
        note += ("<p>C4 条码端主片段只在高召回层估计一次。补充片段不计数。"
                 "跨位点比对可能涉及技术嵌合或其他来源，请检查原始记录。</p>")
    if "path_shift" in stats.get("rescues", {}).get("raw", {}):
        note += ("<p>路径复核仅补充未获支持的分子。核对基因组、转录本和至少两个完整接点的局部序列。"
                 "偏移位点和推断的上游接点均不计入实测支持。请核对路径复核明细。</p>")
    if "chain_anchor" in stats.get("rescues", {}).get("raw", {}):
        note += ("<p>完整链复核要求主比对含两个序列核实的接点。弱接点不计直接支持，"
                 "反向补充比对不单独计数。分段复核仍可能受技术性嵌合影响。</p>")
    if "splice_chain" in stats.get("rescues", {}).get("raw", {}):
        note += ("<p>多外显子复核只补未归属分子。弱接点、校正接点和推断的小外显子两侧接点均不计入直接支持。"
                 "请用补充归属表核对实际采纳的副本。</p>")
    if "discovery" in stats:
        note += ('<p>候选结构来自未归属链的子集，未加入已注释表达量。双端复现仍可能来自共同截短。'
                 '全部条码确定候选和尾信号等级，筛选后仅保留入选条码的计数。'
                 '<a href="discovery/chains.tsv">查看证据等级</a> · '
                 '<a href="discovery/candidates.gtf">下载候选 GTF</a></p>')
    return ("<section><h2>分子共识判定</h2><table>"
            "<tr><th>指标</th><td>全部条码</td><td>最终入选</td></tr>"
            f"{''.join(rows)}</table><p>{CONSENSUS_NOTE}</p>{overlap}{note}</section>")


def realignment_sections(stats):
    """The same counts and interpretation in the offline report and workbook."""
    d = stats["realignment"]
    models = {
        "组装模型数": d["models"], "唯一关联转录本的模型数": d["linked_models"],
        "关联参考基因数": d["linked_genes"], "关联参考转录本数": d["linked_transcripts"],
    }
    for key, n in stats.get("model_status", {}).items():
        label = f"{_MODEL_STATUS[key]} ({key})" if key in _MODEL_STATUS else key
        models[label] = n
    reads = {
        "minimap2 版本": d["minimap2_version"], "最低基因组 MAPQ": d["min_genome_mapq"],
        "最低读段覆盖率": d["min_query_coverage"], "最低模型覆盖率": d["min_model_coverage"],
        "送入回贴的读段": d["queries"], "回贴有比对的读段": d["mapped_queries"],
        "确定转录本的读段（去重前）": d["assigned_reads"],
        "排除的冲突分子": d["conflicts"], "回贴转录本分子": d["transcript_umis"],
    }
    note = MODEL_NOTE
    if not d["linked_models"]:
        note += "本次没有模型能唯一关联到参考转录本，无法据此判断样本中是否表达这些转录本。"
    return (("模型与参考注释", models, note), ("组装回贴定量", reads, REALIGN_NOTE))


def ambient_rows(calls):
    """Summary rows shared by the report and workbook."""
    mode = calls.get("ambient_check", "off")
    if mode == "off":
        return []
    status = calls["ambient_status"]
    description = {"ok": "检验完成", "insufficient_background": "背景证据不足",
                   "no_candidates": "无初筛条码"}.get(status, "见检验明细")
    action = ("仅展示证据，保留全部初筛条码。" if mode == "audit"
              else "仅将有显著富集证据的初筛条码列为细胞候选。")
    return [
        ("背景检验模式", mode, action),
        ("背景检验状态", f"{description} ({status})", "至少需要 100 个背景条码和 1,000 个背景 UMI。未能检验时，显著富集数留空。"),
        ("丰度初筛条码", calls["abundance_candidates"], "初筛按自动判定的基因 UMI 阈值进行。"),
        ("背景条码", calls["background_barcodes"], "选取初筛之外含 1–5 个基因 UMI 的条码作为背景。"),
        ("背景基因 UMI", calls["background_umis"], "逐个初筛条码与合并背景比较，做单基因单侧 Fisher 精确检验。"),
        ("显著富集条码", calls["enriched_barcodes"], "对初筛条码和基因做 Bonferroni 校正。至少一个基因有 ≥2 个 UMI 且校正 P 值 ≤ 0.05 即记为显著富集。"),
        ("富集且通过质控", calls.get("enriched_qc_pass"), "同时通过富集检验和表达质控的条码可用于评估收紧条件的影响。"),
        ("常见富集基因", calls.get("enriched_top_genes"), "每个显著富集条码仅计最强的一个基因，按条码数列出前四项。"),
    ]


def matrix_context(args):
    rule = ("按 --mito-genes 提供的基因 ID 识别线粒体基因" if getattr(args, "mito_genes", None)
            else "按 gene_name 的 MT- 前缀识别线粒体基因，忽略大小写及 hs_、mm_ 前缀")
    return "原始 MEX 矩阵　·　" + rule


def call_details(calls):
    """Shared labels for HTML and Excel. Keep the machine-readable status visible."""
    methods = {"off": "关闭", "auto": "自动判定", "fixed": "固定阈值", "list": "外部名单"}
    statuses = {
        "off": "仅按质控筛选", "called": "已完成判定", "insufficient_depth": "分子深度不足",
        "insufficient_barcodes": "条码数不足", "no_separation": "未找到清晰的分界",
        "no_positive_counts": "没有非零基因计数",
        "no_positive_matches": "匹配名单的条码均为零计数", "below_threshold": "所有条码均低于阈值",
        "insufficient_background": "背景证据不足", "no_enriched_candidates": "未发现显著富集的候选",
    }
    method, status = calls["method"], calls["status"]
    details = {
        "判定方法": f"{methods.get(method, '其他')} ({method})",
        "判定状态": f"{statuses.get(status, '见判定明细')} ({status})",
        "基因 UMI 阈值": calls["threshold_umis"],
        "非零条码组": calls["positive_barcodes"],
        "细胞候选": calls["called_barcodes"],
        "候选基因 UMI": calls["called_umis"],
        "通过质控": calls["qc_pass_barcodes"],
        "最终入选": calls["selected_barcodes"],
    }
    if method == "auto" and calls.get("ambient_check", "off") == "off":
        details["背景检验模式"] = "关闭 (off)"
    if "boundary" in calls:
        details["分界依据"] = {"gap": "相邻深度落差", "rank_window": "排名窗口落差"}.get(
            calls["boundary"], calls["boundary"])
    for key, label in (("transition_rank", "分界排名"), ("drop_fold", "下降倍数"),
                       ("listed_ids", "名单条目数"), ("unobserved_ids", "未匹配名单条目数")):
        if key in calls:
            details[label] = calls[key]
    return details


def _table(title, values, note=""):
    rows = []
    for k, v in values.items():
        text = "—" if v is None else f"{v:,}" if isinstance(v, int) else str(v)
        if isinstance(v, (int, float)) and k in PERCENTAGES:
            text = f"{v:.2%}"
        elif isinstance(v, float):
            text = f"{v:.4g}"
        rows.append(f"<tr><th>{escape(k)}</th><td>{escape(text)}</td></tr>")
    caption = f"<p>{escape(note)}</p>" if note else ""
    return f"<section><h2>{title}</h2><table>{''.join(rows)}</table>{caption}</section>"


def _curve(title, points, xlabel, ylabel, *, candidates=None, threshold=None):
    if not points:
        return f"<section><h2>{title}</h2><p>无可用计数</p></section>"
    xmax = max(x for x, _ in points) or 1
    cutoff = math.log10(1 + threshold) if threshold is not None else 0
    ymax = max(cutoff, max(y for _, y in points)) or 1
    top = f"{ymax:,.0f}" if ymax >= 10 else f"{ymax:.2f}"
    if len(top) > 8:
        top = f"{ymax:.1e}"
    coords, hits = {}, {}
    for i, (x, y) in enumerate(points):
        px, py = round(x * 347 / xmax) + 68, 160 - 132 * y / ymax
        coords[px] = py
        if candidates is not None and candidates[i]:
            hits[px] = py
    color = "#007970" if candidates is None else "#879ea5"
    line = " ".join(f"{x},{y:.2f}" for x, y in coords.items())
    marks = ""
    legend = ""
    if len(coords) == 1:
        marks = f'<circle cx="68" cy="{next(iter(coords.values()))}" r="3" fill="{color}"/>'
    if candidates is not None:
        # Mark actual calls, including non-contiguous external lists. Never
        # interpolate between two calls across an uncalled range of ranks.
        marks += "".join(f'<circle cx="{x}" cy="{y:.2f}" r="2.4" fill="#007970"/>'
                         for x, y in hits.items())
        legend = '<small>● 细胞候选　<span style="color:#506a73">━ 全部条码组</span></small>'
    if threshold is not None:
        y = 160 - 132 * cutoff / ymax
        marks += f'<path d="M68 {y:.2f}H415" stroke="#b75600" stroke-dasharray="5 3"/>'
        legend += f'<small style="color:#9c4900">　┄ 阈值 {threshold:,} UMI</small>'
    return f"""<section><h2>{title}</h2><svg viewBox="0 0 430 200" role="img" aria-label="{title}">
    <path d="M68 28H415M68 94H415" fill="none" stroke="#e1edeb"/>
    <path d="M68 28V160H415" fill="none" stroke="#9bb5b5"/>
    <polyline points="{line}" stroke="{color}" stroke-width="2.5" fill="none"/>{marks}
    <g font-size="12" fill="#395761"><text x="60" y="32" text-anchor="end">{top}</text>
    <text x="68" y="14">{ylabel}</text><text x="49" y="174">0</text>
    <text x="415" y="177" text-anchor="end">{xmax:.3g}</text>
    <text x="220" y="195" text-anchor="middle">{xlabel}</text></g></svg>{legend}</section>"""


def report(root, stats, args):
    matrix_only = getattr(args, "command", "run") == "call-cells"
    assembled = "realignment" in stats and not matrix_only
    consensus = "consensus" in stats and not matrix_only
    calls = stats.get("cell_calling")
    active = calls and calls["method"] != "off"
    with (root / "qc/per_barcode.tsv").open(encoding="utf-8") as f:
        ranks = sorted(((int(r["gene_umis"]), r.get("called") == "1") for r in csv.DictReader(f, delimiter="\t")),
                       key=lambda item: -item[0])
    charts = _curve("条码排序", [(math.log10(i + 1), math.log10(n + 1)) for i, (n, _) in enumerate(ranks)],
                    "log₁₀ 排名", "log₁₀ (1 + 基因 UMI)",
                    candidates=[called for _, called in ranks] if active else None,
                    threshold=calls["threshold_umis"] if active else None)
    panels = []
    if assembled:
        panels.extend(_table(*section) for section in realignment_sections(stats))
    if consensus:
        panels.append(_consensus_table(stats))
    panels.append(charts)
    if calls:
        panels.append(_table("细胞判定", call_details(calls), AUTO_LIMIT if calls["method"] == "auto" else ""))
        ambient = ambient_rows(calls)
        if ambient:
            note = "".join(meaning for _, _, meaning in ambient)
            panels.append(_table("相对背景的基因富集", {k: v for k, v, _ in ambient}, note + ENRICHMENT_LIMIT))
    if not matrix_only:
        with (root / "qc/saturation.tsv").open(encoding="utf-8") as f:
            curve = [(float(r["fraction"]) * 100, float(r["expected_molecules"]))
                     for r in csv.DictReader(f, delimiter="\t") if int(r["gene_reads"])]
        panels.append(_curve("降采样期望", [(0, 0)] + curve if curve else [], "基因归属 reads 抽样比例 (%)", "期望分子数"))
    for title, key in (("IsoPrep 预处理", "isoprep"), ("基因判定", "gene_status"),
                       ("转录本判定", "transcript_status"), ("基因矩阵", "gene_matrix"),
                       ("转录本矩阵", "transcript_matrix"), ("人鼠混样", "barnyard"),
                       ("聚类", "clustering"), ("样本组装", "assembly")):
        if stats.get(key):
            if consensus and key == "transcript_status":
                title = "转录本判定（读段）"
            panels.append(_table(title, stats[key]))
    if matrix_only:
        context = matrix_context(args)
        tx_label = "转录本 UMI"
        details = ""
    else:
        context = f"按 {escape(args.cell_key)} 分组　·　UMI {escape(args.umi_method)}　·　MAPQ ≥ {args.min_mapq}"
        if consensus:
            mode, tx_label = "分子共识 (consensus)", "共识转录本 UMI"
        elif assembled:
            mode, tx_label = "组装回贴 (assembled)", "回贴转录本 UMI"
        else:
            mode, tx_label = "严格注释 (strict)", "严格转录本 UMI"
        context += "　·　" + mode
        sat = stats["gene_saturation"]
        details = f"""<p>基因测序饱和度 {"—" if sat is None else f"{sat:.2%}"}，按已归属基因的 reads 计算。
校正 UMI 的 reads 共 {stats["corrected_reads"]:,} 条，转录本计数排除冲突分子 {stats["conflicting_molecules"]:,} 个。</p>"""
    metrics = [("主记录", stats.get("primary_reads")), ("已比对", stats.get("mapped_reads")),
               ("基因 UMI", stats["gene_umis"]),
               (tx_label, stats.get("transcript_umis")),
               ("观察到的条码组", stats["observed_barcodes"]), ("最终入选", stats["passing_barcodes"])]
    badges = "".join(f"<div>{k}<b>{v:,}</b></div>" for k, v in metrics if v is not None)
    links = "　".join(f'<a href="{p}">{label}</a>' for p, label in (
        ("qc/summary.json", "汇总 JSON"), ("qc/metrics_summary.xlsx", "Excel 汇总"),
        ("qc/per_barcode.tsv", "逐条码 QC"), ("qc/saturation.tsv", "降采样"),
        ("qc/transcript_counts.tsv.gz", "逐转录本定量"),
        ("qc/cell_calls.tsv", "判定明细"), ("qc/called_barcodes.txt", "候选条码"),
        ("qc/ambient_evidence.tsv", "背景检验明细"), ("qc/enriched_barcodes.txt", "显著富集条码"),
        ("qc/selected_barcodes.txt", "入选条码"), ("qc/mitochondrial_genes.txt", "线粒体基因"),
        ("qc/rna_cluster.tsv", "聚类坐标"), ("qc/barnyard_per_cell.tsv", "混样判定"),
        *MODEL_FILES, *CONSENSUS_FILES, ("manifest.json", "运行参数")
    ) if (root / p).is_file())
    warning = "" if stats["passing_barcodes"] else "<aside>没有条码入选。请先核对测序深度、判定状态与质控条件。</aside>"
    if matrix_only and stats.get("mitochondrial_genes") == 0:
        warning += "<aside>没有匹配到线粒体基因。请检查矩阵中的基因名称或用 --mito-genes 指定基因 ID。</aside>"
    selection = "最终入选的条码需同时属于细胞候选并通过质控。" if active else "关闭细胞判定，仅按质控筛选。"
    page = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{escape(args.sample)} · IsoFlora QC</title>
<style>
body{{max-width:1050px;margin:4vw auto;padding:0 4%;font:15px/1.65 system-ui,sans-serif;color:#173642;background:#f4f8f7}}
header{{border-top:5px solid #007970;padding-top:16px}}h1{{font-size:32px;margin:6px 0;overflow-wrap:anywhere}}
h2{{font-size:18px;margin:0 0 12px}}b{{font-size:25px;display:block}}small,a{{color:#00655e}}
main,article{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px;margin:18px 0}}
article{{grid-template-columns:repeat(auto-fit,minmax(155px,1fr))}}div,section{{background:white;padding:16px;border:1px solid #dce7e6;border-radius:8px;break-inside:avoid;overflow-wrap:anywhere}}
table,svg{{width:100%}}th{{text-align:left;font-weight:400;overflow-wrap:anywhere}}td{{text-align:right;font-variant-numeric:tabular-nums}}
td,th{{border-bottom:1px solid #e5eeec;padding:4px}}aside{{background:#fff1d9;padding:12px}}
@media(max-width:650px){{main{{display:block}}section{{margin:12px 0}}article{{grid-template-columns:repeat(2,minmax(0,1fr))}}}}
</style><header><small>IsoFlora {__version__}　/　单样本长读长 RNA</small><h1>{escape(args.sample)}</h1>
{context}</header>
<article>{badges}</article>{warning}
<p>质控要求基因计数大于零，检出至少 {args.min_genes} 个基因，线粒体分子占比 ≤ {args.max_mito:.1%}。
{selection}细胞身份仍需结合样本信息核实。</p>{details}
<main>{''.join(panels)}</main>
<footer>{links}</footer></html>"""
    (root / "report.html").write_text(page, encoding="utf-8")
