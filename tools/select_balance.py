"""Omit selected estimates from a completed balanced run without changing the input."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory

from isoflora.matrix import _mex
from isoflora.mex import read_mex
from isoflora.balance import KINDS


def export(run, output, layer, exclude):
    if output.exists():
        raise FileExistsError(output)
    mat, labels, cells = read_mex(run/"matrix"/layer/"transcript_balanced","Transcript")
    tx = {t:i for i,(t,_) in enumerate(labels)}
    cb = {c:i for i,c in enumerate(cells)}
    changes = Counter()
    for name in ("sensitivity", "balanced"):
        with gzip.open(run/(name+"_additions.tsv.gz"),"rt",encoding="utf-8") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                drop = r["kind"] in exclude or ("raw_better" in exclude and r.get("raw_better")=="1")
                if drop and r["cell"] in cb:
                    changes[tx[r["transcript_id"]],cb[r["cell"]]] += 1
    for (i,j),n in changes.items():
        if mat[i,j] < n:
            raise ValueError("Ledger and balanced matrix disagree")
        mat[i,j] -= n
    mat.eliminate_zeros()
    passing = mat.getnnz(axis=1)>0
    output.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        folder=Path(tmp)/"mex"
        _mex(folder,mat[passing],[x for x,p in zip(labels,passing) if p],cells,"Transcript")
        folder.rename(output)
    print(f"{layer}: omitted {changes.total()} UMIs, retained {mat.sum()}")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--layer",choices=("filtered","raw"),default="filtered")
    parser.add_argument("--exclude",choices=(*KINDS,"c4_prefix","nested_peak","raw_better"),nargs="+",
                        default=["single_model","single_supported","c4_segment","c4_prefix","c4_full","paired_chain","c4_supported",
                                 "paired_junction","c4_one_junction"])
    args=parser.parse_args()
    export(args.run,args.output,args.layer,args.exclude)
