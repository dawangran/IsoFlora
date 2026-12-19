"""Optional full-annotation competition for otherwise unassigned consensus molecules."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
import csv
from functools import lru_cache
import gzip
import json
import os
from typing import NamedTuple
import shutil

import pysam

from . import splice
from .ends import End, model_end, observe_end
from .features import _alignment
from .realign import _LIMIT, _mapping
from .rescue import Rescue


KINDS = ("recall_mono", "recall_exon", "recall_chain", "recall_shift")


class Placement(NamedTuple):
    rescue: Rescue
    start: int
    stop: int


class Hit(NamedTuple):
    tx: str
    score: int
    primary: bool
    strand: str
    qspan: int
    start: int
    stop: int
    matches: int
    length: int
    mapq: int


def _place(read, gene, ann, genome, tx, i, chain):
    """Align the observed chain to a contiguous exon interval, before scoring."""
    exons = ann.transcript_exons[tx]
    last = i+len(chain)
    if last >= len(exons):
        return None
    lo, hi = exons[i][0], exons[last][1]
    start, stop = read.reference_start, read.reference_end
    left, right = max(0, lo-start), max(0, stop-hi)
    if max(left, right)>20:
        return None
    if not chain:
        # Do not infer any splice from a terminal or internal fragment.
        if len(exons)>1 and (left or right):
            return None
        kind = "recall_mono" if len(exons)==1 else "recall_exon"
        rescue = Rescue(kind, tx, i, left, right)
    else:
        if (i and left>3) or (last+1<len(exons) and right>3):
            return None
        changed = []
        for j, (x,y) in enumerate(chain):
            a,b = exons[i+j][1],exons[i+j+1][0]
            if (x,y)!=(a,b):
                if changed or max(abs(a-x),abs(b-y))>6 or min(y-x,b-a)<20:
                    return None
                changed.append((j,x,y,a,b))
        if changed:
            j,x,y,a,b = changed[0]
            chrom = read.reference_name
            if left or right or next(ann.chain_matches(chrom,chain),None) is not None:
                return None
            motif = (genome.fetch(chrom,a,a+2)+genome.fetch(chrom,b-2,b)).upper()
            if motif not in {"+":("GTAG","GCAG","ATAC"), "-":("CTAC","CTGC","GTAT")}[ann.gene_strands[gene]]:
                return None
            # Never credit a shifted junction as observed, even after successful realignment.
            rescue = Rescue("recall_shift",tx,i,0,0,j,x,y,a,b)
        else:
            if not (left or right):
                return None
            rescue = Rescue("recall_chain",tx,i,left,right)
    begin = sum(b-a for a,b in exons[:i])
    finish = begin+sum(b-a for a,b in exons[i:last+1])
    return Placement(rescue, begin+max(0,start-lo), finish-max(0,hi-stop))


def candidates(read, gene, evidence, paths, aln=None):
    """Emit a small set of genomic hypotheses, never a list of preferred PAF hits."""
    if (evidence.exact or evidence.rescue or evidence.reason not in ("uninformative_exon","incompatible_path")
            or not 20 <= read.mapping_quality < 255 or not read.query_sequence or not read.has_tag("NM")):
        return None
    ann, genome = paths.ann, paths.genome
    tail = evidence.end or observe_end(read,ann.gene_strands[gene],genome)
    if not tail or (tail.signal and tail.context!="clear"):
        return None
    aln = aln or _alignment(read)
    matched = sum(b-a for a,b in aln.blocks)
    nm = read.get_tag("NM")
    min_edits = sum(n for op,n in read.cigartuples if op in (pysam.CINS,pysam.CDEL,pysam.CDIFF))
    if not isinstance(nm,int) or nm<min_edits or nm*100>15*matched:
        return None
    if not aln.introns:
        # Shared exons cannot become unique solely because a competitor was
        # omitted or truncated in a heuristic alignment search.
        if len(evidence.possible)!=1:
            return None
        tx, = evidence.possible
        sources = [tx]
    else:
        sources = paths.by_gene[gene]
    proposals = []
    for tx in sources:
        if tail.signal and abs(tail.position-model_end(ann,tx))>50:
            continue
        for i in range(len(ann.transcript_exons[tx])-len(aln.introns)):
            proposal = _place(read,gene,ann,genome,tx,i,aln.introns)
            if proposal:
                proposals.append(proposal)
    return (tail, proposals) if proposals else None


def _catalog(ann, genome, path):
    """Use genomic orientation on both strands, as in BAM SEQ. Avoid unsafe FASTA IDs."""
    targets = {}
    bases = 0
    fetch = lru_cache(maxsize=8192)(genome.fetch)
    with path.open("w",encoding="ascii") as out:
        for index,(tx,exons) in enumerate(ann.transcript_exons.items()):
            chrom = ann.gene_contigs[ann.transcript_genes[tx]]
            seq = "".join(fetch(chrom,a,b) for a,b in exons)
            if len(seq)!=sum(b-a for a,b in exons):
                raise ValueError(f"Truncated reference sequence for {tx}")
            key = f"t{index}"
            targets[key] = tx,len(seq)
            out.write(f">{key}\n{seq}\n")
            bases += len(seq)
    return targets,bases


def _hits(rows, targets, size):
    hits = []
    missing = False
    for r in rows:
        if len(r)<12 or int(r[1])!=size:
            raise ValueError("Unexpected query length or malformed recall PAF")
        if r[5]=="*":
            if missing:
                raise ValueError("Repeated unmapped query in recall PAF")
            missing = True
            continue
        tags = {v[:5]:v[5:] for v in r[12:] if len(v)>5}
        if (r[5] not in targets or int(r[6])!=targets[r[5]][1]
                or r[4] not in ("+","-") or tags.get("tp:A:") not in ("P","S","I","i")
                or "AS:i:" not in tags or not 0<=int(r[2])<int(r[3])<=size
                or not 0<=int(r[7])<int(r[8])<=int(r[6])
                or not 0<=int(r[9])<=int(r[10]) or int(r[10])<=0 or not 0<=int(r[11])<=255):
            raise ValueError("Invalid target, coordinates or tags in recall PAF")
        hits.append(Hit(targets[r[5]][0],int(tags["AS:i:"]),tags["tp:A:"]=="P",r[4],
                        int(r[3])-int(r[2]),int(r[7]),int(r[8]),int(r[9]),int(r[10]),int(r[11])))
    if missing==bool(hits):
        raise ValueError("Expected either one unmapped record or mapped recall hits")
    return sorted(hits,key=lambda h:-h.score)


def _rank(hits, size, *, limit=_LIMIT, margin=20):
    if not hits:
        return "no_hit"
    best = hits[0]
    if len(hits)>limit:
        return "hit_limit"
    if sum(h.primary for h in hits)!=1:
        return "split"
    if len(hits)>1 and best.score-hits[1].score<margin:
        return "close_rival"
    if not best.primary or best.score<=0 or best.strand!="+":
        return "orientation_or_rank"
    if best.qspan*100<85*size or best.matches*100<88*best.length:
        return "low_coverage_or_identity"
    return "passed"


def compete(hits, placements, size):
    """Rank against the entire transcriptome before testing locus and orientation."""
    status = _rank(hits,size)
    if status!="passed":
        return status,None
    best = hits[0]
    choices = [p for p in placements if p.rescue.candidate_tx==best.tx]
    if len(choices)!=1:
        return "other_model",None
    p, = choices
    if max(abs(p.start-best.start),abs(p.stop-best.stop))>25:
        return "other_interval",None
    return "passed",p.rescue


def _genome_check(executable, folder, out, genome, threads, total, cache=None):
    """Check unspliced hypotheses against genomic competitors absent from the GTF."""
    targets = {chrom:(chrom,n) for chrom,n in zip(genome.references,genome.lengths)}
    rejected = set()
    seen = 0
    with ((folder/"genome.jsonl").open(encoding="utf-8") as records,
          gzip.open(out/"recall_genome.tsv.gz","wt",encoding="utf-8",newline="", compresslevel=3) as ledger,
          _mapping(executable,folder,folder/"genome.fa",total,threads,sum(genome.lengths),
                   competitive=True,log=out/"recall_genome.log",
                   reference=os.fsdecode(genome.filename), cache=cache) as groups):
        writer = csv.writer(ledger,delimiter="\t",lineterminator="\n")
        writer.writerow(("read_id hits best_contig start stop AS second_AS query_bp aligned_bp "
                         "matches alignment_bp status").split())
        for seen,(line,(query_id,rows)) in enumerate(zip(records,groups,strict=True),1):
            ordinal,name,size,chrom,lo,hi = json.loads(line)
            if query_id!=f"q{ordinal}":
                raise ValueError("Missing or reordered recall genome alignment")
            hits = _hits(rows,targets,size)
            status = _rank(hits,size)
            top = hits[0] if hits else None
            if status=="passed" and (top.tx!=chrom or max(abs(top.start-lo),abs(top.stop-hi))>25):
                status = "other_locus"
            if status!="passed":
                rejected.add(ordinal)
            writer.writerow([name,len(hits),
                             *([top.tx,top.start,top.stop,top.score] if top else [None]*4),
                             hits[1].score if len(hits)>1 else None,size,
                             *([top.qspan,top.matches,top.length] if top else [None]*3),status])
    if seen!=total:
        raise ValueError("Incomplete recall genome output")
    return rejected


def supported(ann, tx, evidence, other):
    """Junction-free multi-exon assignments always need independent witnesses."""
    if evidence.rescue.kind=="recall_mono":
        return True
    if evidence.rescue.kind=="recall_exon" or evidence.size<2:
        return other>=2
    return other>=2 or abs(evidence.end.position-model_end(ann,tx))<=50


@contextmanager
def stage(folder, out, paths, db, threads, *, check_genome=False, splice_rescue=False, projector=None, cache=None):
    """Spool eligible sequences once. Keep only passing proposals in the disk ledger."""
    from .consensus import Evidence

    executable = shutil.which("minimap2")
    if not executable:
        raise ValueError("Recall rescue requires minimap2 on PATH")
    query = folder/"queries.fa"
    meta = folder/"proposals.jsonl"
    total = unspliced = 0
    context = splice.collect(folder, paths, projector) if splice_rescue else nullcontext()
    precheck = (cache.precheck_genome(executable, os.fsdecode(paths.genome.filename),
                                       sum(paths.genome.lengths))
                if cache and threads > 1 and (check_genome or splice_rescue) else nullcontext())
    with (precheck as request, context as batch, query.open("w",encoding="ascii") as f, meta.open("w",encoding="utf-8") as records,
          (folder/"genome.fa").open("w",encoding="ascii") as g,
          (folder/"genome.jsonl").open("w",encoding="utf-8") as genomic):
        def queue(read, gene, evidence, rid, aln=None):
            nonlocal total, unspliced
            if batch is not None:
                batch.add(read, gene, evidence, rid, aln=aln)
                if request and batch.total == 1:
                    request("splice")
            result = candidates(read,gene,evidence,paths, aln=aln)
            if result is None:
                return
            total += 1
            f.write(f">q{total}\n{read.query_sequence}\n")
            records.write(json.dumps([rid,read.query_length,*result],separators=(",",":"))+"\n")
            if check_genome and evidence.size==0:
                unspliced += 1
                if request and unspliced == 1:
                    request("map-ont")
                g.write(f">q{total}\n{read.query_sequence}\n")
                genomic.write(json.dumps([total,read.query_name.partition("|||")[0],read.query_length,
                                          read.reference_name,read.reference_start,read.reference_end])+"\n")
        yield queue

    def build_catalog():
        # Do not share HTS file handles or seek positions with the main thread.
        with pysam.FastaFile(os.fsdecode(paths.genome.filename)) as genome:
            return _catalog(paths.ann, genome, folder/"models.fa")

    build = total or (batch and batch.total)
    # Genome index loading is serial. Prepare the independent transcript FASTA
    # during that step, without changing either mapping preset or query order.
    executor = (ThreadPoolExecutor(max_workers=1, thread_name_prefix="isoflora-models")
                if threads > 1 and unspliced else nullcontext())
    with executor as pool:
        pending = pool.submit(build_catalog) if pool else None
        rejected = (_genome_check(executable, folder, out, paths.genome, threads, unspliced, cache)
                    if check_genome else set())
        if pending:
            targets, bases = pending.result()
        elif build:
            targets, bases = _catalog(paths.ann, paths.genome, folder/"models.fa")
        else:
            targets, bases = {}, 0
    log = out/"recall_minimap2.log"
    seen = 0
    with (meta.open(encoding="utf-8") as records,
          gzip.open(out/"recall_alignments.tsv.gz","wt",encoding="utf-8",newline="", compresslevel=3) as ledger,
          _mapping(executable,folder,query,total,threads,bases,competitive=True,log=log,cache=cache) as groups):
        w = csv.writer(ledger,delimiter="\t",lineterminator="\n")
        w.writerow(("read_id genomic_candidates hits best_tx AS second_AS query_bp aligned_bp "
                    "matches alignment_bp mapq target_start target_stop status").split())
        for seen,(line,(query_id,rows)) in enumerate(zip(records,groups,strict=True),1):
            if query_id!=f"q{seen}":
                raise ValueError("Missing or reordered recall alignment")
            rid,size,tail,raw = json.loads(line)
            options = [Placement(Rescue(*r),a,b) for r,a,b in raw]
            name,payload = db.execute("SELECT name,path FROM reads WHERE id=?",(rid,)).fetchone()
            hits = _hits(rows,targets,size)
            status,chosen = compete(hits,options,size)
            if chosen and seen in rejected:
                status,chosen = "genome_check_failed",None
            best = hits[0] if hits else None
            w.writerow([name,json.dumps([p.rescue.candidate_tx for p in options]),len(hits),
                        best.tx if best else None,best.score if best else None,
                        hits[1].score if len(hits)>1 else None,size,
                        *([best.qspan,best.matches,best.length,best.mapq,best.start,best.stop]
                          if best else [None]*6),status])
            if chosen:
                e = Evidence.decode(payload)
                e.rescue = chosen
                e.end = End(*tail)
                db.execute("UPDATE reads SET path=? WHERE id=?",(e.encode(),rid))
    if seen!=total:
        raise ValueError("Incomplete recall alignment output")
    if batch is not None:
        splice.evaluate(executable, folder, out, threads, db, targets, bases, batch.total, paths.genome, projector,
                        getattr(paths, "sensitivity", None), cache=cache)
