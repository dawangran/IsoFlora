"""Conservative second look at incompatible C4 paths and recurrent raw splice chains."""
from collections import Counter
import csv
import gzip
from itertools import groupby

from . import chains, splice
from .ends import model_end, observe_end
from .features import _alignment
from .sensitivity import _local


def _tip(read, gene, evidence, ann, genome, matches, clean):
    from .balance import Call, _crosses

    if len(evidence.possible) != 1 or len(clean) < 2:
        return None
    tx, = evidence.possible
    size = evidence.size
    gap = None
    extension = None
    for t, i in matches:
        xs = ann.transcript_exons[t]
        left = xs[i][0]-read.reference_start
        right = read.reference_end-xs[i+size][1]
        if t == tx:
            # The aligned end can run a few bases past the edge of an internal exon.
            # Never absorb a substantial intronic run, or trim both ends.
            if (extension is not None or min(left, right) > 0 or max(left, right) <= 0
                    or left > (4 if i else 8) or right > (4 if i+size+1 < len(xs) else 8)):
                return None
            extension = max(left, right)
        elif max(left, right) <= 150:
            if ann.transcript_genes[t] != gene:
                return None
            # A longer competing end is plausible unless the actual sequence
            # crosses its boundary. Small differences in overhang are not votes.
            if not ((left > 20 and _crosses(read, genome, xs[i][0], True))
                    or (right > 20 and _crosses(read, genome, xs[i+size][1], False))):
                return None
            over = max(left, 0)+max(right, 0)
            gap = min(gap, over) if gap is not None else over
    if extension is None or ann.transcript_genes[tx] != gene:
        return None
    return Call(tx, "path_tip", len(clean), extension, gap)


def _refit(read, gene, ann, genome, chain, strand, clean, j):
    """A single unknown junction must lose on both short and longer flanks."""
    from .balance import Call
    chrom = read.reference_name
    raw = chain[j]
    if len(chain) < 3 or len(clean-{j}) < 2 or j in clean:
        return None
    options = []
    for micro in (False, True):
        for tx, i in splice._placements(ann, chrom, chain, j, micro):
            xs = ann.transcript_exons[tx]
            a, b = xs[i+j][1], xs[i+j+1+int(micro)][0]
            if (abs(a-raw[0]) > 20 or abs(b-raw[1]) > 20 or
                    xs[i][0]-read.reference_start > 20 or
                    read.reference_end-xs[i+len(chain)+int(micro)][1] > 20):
                continue
            if micro or options:
                return None
            options.append((tx, i, a, b))
    if not options:
        return None
    tx, i, a, b = options[0]
    xs = ann.transcript_exons[tx]
    shift = abs(raw[0]-a)+abs(raw[1]-b)
    if (ann.transcript_genes[tx] != gene or not 1 <= shift <= 12
            or read.reference_start < xs[i][0] or read.reference_end > xs[i+len(chain)][1]):
        return None
    short = _local(read, genome, strand, raw, (a, b))
    if not short or short[0] <= short[1]:
        return None
    long = splice._improvement(read, genome, strand, raw, (a, b), None)
    if not long:
        return None
    return Call(tx, "path_refit", len(clean-{j}), 0, None, shift, *long)


def inspect(read, gene, e, ann, genome, target=None):
    """Return at most one annotation proposal or an exact raw chain, never both."""
    strand = ann.gene_strands[gene]
    if (e.reason != "incompatible_path" or e.exact or e.excluded or e.size < 2
            or strand not in splice._MOTIFS or read.is_reverse != (strand == "+")
            or read.is_secondary or read.is_supplementary or read.has_tag("SA")
            or not read.cigartuples or (target and ann.transcript_genes.get(target) != gene)):
        return None, None
    aln = _alignment(read)
    chrom, chain = read.reference_name, aln.introns
    if (len(chain) != e.size or not chains._quality(read, aln, 30)
            or sum(b-a for a, b in aln.blocks)*100 < 85*read.query_length
            or ann.eligible_genes(chrom, aln.blocks) != [gene]):
        return None, None
    end = observe_end(read, strand, genome)
    if end.signal and end.context != "clear":
        return None, None
    clean = set(chains._matching_sites(read, genome))
    if len(clean) < 2:
        return None, None
    matches = list(ann.chain_matches(chrom, chain))
    if matches:
        call = _tip(read, gene, e, ann, genome, matches, clean)
    else:
        novel = []
        for j, site in enumerate(chain):
            hits = {ann.transcript_genes[t] for t, _ in ann.chain_matches(chrom, [site])}
            if hits and gene not in hits:
                return None, None
            if not hits:
                novel.append(j)
        call = (_refit(read, gene, ann, genome, chain, strand, clean, novel[0])
                if len(novel) == 1 else None)
        if not call:
            # Structural observations retain all raw N operations. At least one
            # clean annotated anchor and every new junction must be supported.
            if (not clean.difference(novel) or not clean.issuperset(novel)
                    or any(b-a < 20 for a, b in chain)):
                return None, None
            for j in novel:
                a, b = chain[j]
                motif = (genome.fetch(chrom, a, a+2)+genome.fetch(chrom, b-2, b)).upper()
                if motif not in splice._MOTIFS[strand]:
                    return None, None
            return None, (",".join(f"{a}-{b}" for a, b in chain), len(novel))
    if (not call or (e.rescue and e.rescue.candidate_tx != call.tx)
            or (e.splice and e.splice.rescue.candidate_tx != call.tx)
            or (end.signal and abs(end.position-model_end(ann, call.tx)) > 50)):
        return None, None
    return call, None


def collect(root, db, ann, counted):
    """Only all-copy, unsupported, uncounted UBs may contribute. Freeze before filtering."""
    query = """SELECT gene,introns,novel,cell,ub,COUNT(*) FROM reads
               JOIN missing USING(cell,gene,ub) JOIN balanced USING(id)
               WHERE state='unsupported' GROUP BY gene,cell,ub
               HAVING COUNT(introns)=COUNT(*) AND MIN(introns)=MAX(introns)
               AND MIN(novel)=MAX(novel) AND COUNT(proposal)=0
               ORDER BY gene,introns,cell,ub"""
    with gzip.open(root/"unassigned_chains.tsv.gz", "wt", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("cell gene_id UB chain_id chrom strand introns novel_junctions reads groups".split())
        for (gene, introns), group in groupby(db.execute(query), lambda r: r[:2]):
            records = [r for r in group if (r[3], gene, r[4]) not in counted]
            per_group = Counter(r[3] for r in records)
            per_umi = Counter(r[4] for r in records)
            if len(per_group) < 2 or len(per_umi) < 2:
                continue
            chrom, strand = ann.gene_contigs[gene], ann.gene_strands[gene]
            label = f"{gene}|{chrom}|{strand}|{introns}"
            for _, _, novel, cell, ub, copies in records:
                # At least one other molecule must differ in BOTH group and UMI.
                if len(records)-per_group[cell]-per_umi[ub]+1 > 0:
                    w.writerow([cell, gene, ub, label, chrom, strand, introns, novel, copies, len(per_group)])


def matrices(root, ann, columns, cells, selected, summary):
    from .balance import _rows
    from .matrix import _mex, _sparse

    counts = Counter()
    labels = {}
    for r in _rows(root/"unassigned_chains.tsv.gz"):
        feature = r["chain_id"]
        labels[feature] = ann.gene_names[r["gene_id"]]
        counts[feature, r["cell"]] += 1
    ids = sorted(labels)
    mat = _sparse(counts, ids, columns)
    features = [(i, labels[i]) for i in ids]
    for layer, order in (("raw", cells), ("filtered", selected)):
        data = mat if layer == "raw" else mat[:, [columns[c] for c in order]]
        _mex(root/"matrix"/layer/"unassigned_chain", data, features, order, "Intron Chain")
        summary[layer]["chain_umis"] = int(data.sum())
        summary[layer]["chain_ids"] = int((data.getnnz(axis=1) > 0).sum())
