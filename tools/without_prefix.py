"""Export a high-recall MEX without C4 prefix estimates, keeping the original feature order."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory


def export(run, output, layer):
    if output.exists():
        raise ValueError(f"Choose a new output path: {output}")
    src = run / "matrix" / layer / "transcript_sensitive"
    def index(name):
        with gzip.open(src / (name+".tsv.gz"), "rt") as f:
            return {line.rstrip("\n").split("\t")[0]:i for i,line in enumerate(f,1)}
    features, cells = index("features"), index("barcodes")
    subtract = Counter()
    with gzip.open(run / "sensitivity_additions.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["kind"] == "c4_prefix" and r["cell"] in cells:
                subtract[features[r["transcript_id"]],cells[r["cell"]]] += 1
    removed = subtract.total()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "mex"
        stage.mkdir()
        with gzip.open(src/"matrix.mtx.gz","rt") as inp, (Path(temp)/"body").open("w") as body:
            header = next(inp)
            if header.strip() != "%%MatrixMarket matrix coordinate integer general":
                raise ValueError("Expected integer coordinate MEX")
            m,n,entries = map(int,next(inp).split())
            if (m,n) != (len(features),len(cells)):
                raise ValueError("MEX dimensions do not match feature and barcode files")
            count = nnz = total = 0
            for line in inp:
                i,j,value = map(int,line.split())
                if not (1<=i<=m and 1<=j<=n and value>0):
                    raise ValueError("Invalid matrix entry")
                count += 1
                value -= subtract.pop((i,j),0)
                if value < 0:
                    raise ValueError("More prefix estimates than observed counts")
                if value:
                    body.write(f"{i} {j} {value}\n")
                    nnz += 1
                    total += value
            if count != entries or subtract:
                raise ValueError("The molecule ledger and input matrix disagree")
        with gzip.open(stage/"matrix.mtx.gz","wt") as mtx, (Path(temp)/"body").open() as body:
            mtx.write(header+f"{m} {n} {nnz}\n")
            shutil.copyfileobj(body,mtx)
        for name in ("features.tsv.gz","barcodes.tsv.gz"):
            shutil.copyfile(src/name,stage/name)
        stage.rename(output)
    print(f"{layer}: removed {removed} C4 prefix estimates, retained {total} transcript UMIs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Completed IsoFlora comprehensive run")
    parser.add_argument("output", type=Path, help="New MEX directory")
    parser.add_argument("--layer", choices=["filtered","raw"], default="filtered")
    args = parser.parse_args()
    export(args.run,args.output,args.layer)
