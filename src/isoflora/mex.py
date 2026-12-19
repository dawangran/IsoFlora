"""Read count matrices without allocating dense or header-sized arrays."""
from array import array
from decimal import Decimal, InvalidOperation
import gzip
from pathlib import Path
import re

import numpy as np
from scipy.sparse import csr_matrix


_MAX = (1 << 63) - 1
_UINT = re.compile(r"\+?[0-9]+")
_REAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")


def _file(folder, *names):
    paths = [folder / (name + suffix) for name in names for suffix in ("", ".gz")]
    found = [p for p in paths if p.is_file()]
    if len(found) != 1:
        raise ValueError(f"{folder}: expected exactly one {names[0]} file, found {len(found)}")
    return found[0]


def _lines(path):
    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8") as f:
            for line in iter(lambda: f.readline(1 << 20), ""):
                if len(line) == 1 << 20 or "\0" in line:
                    raise ValueError(f"{path}: invalid or excessively long line")
                yield line.rstrip("\r\n")
    except EOFError as exc:
        raise ValueError(f"{path}: truncated gzip file") from exc


def _labels(path, kind=None):
    seen = set()
    for i, line in enumerate(_lines(path), 1):
        fields = line.split("\t")
        key = fields[0]
        if not key or key.strip() != key or key in seen or len(fields) > (3 if kind else 1):
            raise ValueError(f"{path}:{i}: invalid or duplicate ID, or unexpected columns")
        seen.add(key)
        if len(fields) == 3 and fields[2] != f"{kind} Expression":
            raise ValueError(f"{path}:{i}: expected {kind} Expression")
        yield (key, fields[1] if len(fields) > 1 and fields[1] else key) if kind else key


def _count(token, real):
    if len(token) <= 24 and _UINT.fullmatch(token):
        return int(token)
    if real and len(token) <= 128 and _REAL.fullmatch(token):
        # Avoid rounding fractional values to integers through a float conversion.
        try:
            d = Decimal(token)
            if 0 <= d <= _MAX and d == d.to_integral_value():
                return int(d)
        except InvalidOperation:
            pass
    raise ValueError("MEX counts must be nonnegative integers")


def _read_matrix(path, shape, *, fractional=False):
    lines = _lines(path)
    header = next(lines, "").lower().split()
    if (len(header) != 5 or header[:3] != ["%%matrixmarket", "matrix", "coordinate"]
            or header[3] not in {"integer", "real"} or header[4] != "general"):
        raise ValueError(f"{path}: expected a general coordinate count matrix")
    records = (s.split() for s in lines if s.strip() and not s.lstrip().startswith("%"))
    size = next(records, [])
    if len(size) != 3 or not all(len(t) <= 19 and _UINT.fullmatch(t) for t in size):
        raise ValueError(f"{path}: invalid dimensions")
    m, n, nnz = map(int, size)
    if (m, n) != shape:
        raise ValueError(f"{path}: dimensions {(m, n)} disagree with labels {shape}")

    rows, cols, data = array("q"), array("q"), array("d" if fractional else "q")
    total = entries = 0
    for entries, fields in enumerate(records, 1):
        if (entries > nnz or len(fields) != 3
                or not all(len(t) <= 19 and _UINT.fullmatch(t) for t in fields[:2])):
            raise ValueError(f"{path}: invalid matrix entry {entries}")
        i, j = int(fields[0]), int(fields[1])
        if not (1 <= i <= m and 1 <= j <= n):
            raise ValueError(f"{path}: index out of bounds at entry {entries}")
        if fractional and header[3] == "real":
            if len(fields[2]) > 128 or not _REAL.fullmatch(fields[2]):
                raise ValueError("Invalid matrix weight")
            value = float(fields[2])
            if not 0 <= value <= _MAX:
                raise ValueError("Matrix weights must be finite and nonnegative")
        else:
            value = _count(fields[2], header[3] == "real")
        if value:
            total += value
            if total > _MAX:
                raise ValueError(f"{path}: counts exceed signed 64-bit capacity")
            rows.append(i - 1)
            cols.append(j - 1)
            data.append(value)
    if entries != nnz:
        raise ValueError(f"{path}: expected {nnz} entries, got {entries}")
    # COO-to-CSR conversion sums any repeated coordinates. All stored values are positive.
    return csr_matrix((np.asarray(data), (np.asarray(rows), np.asarray(cols))), shape=shape)


def read_mex(folder: Path, kind: str = "Gene") -> tuple[csr_matrix, list[tuple[str, str]], list[str]]:
    """Load a single feature type in input order, with optional gzip per file."""
    if kind not in ("Gene", "Transcript", "Intron Chain", "Candidate"):
        raise ValueError("kind must be Gene, Transcript, Intron Chain or Candidate")
    names = ("features.tsv", "genes.tsv") if kind == "Gene" else ("features.tsv",)
    features = list(_labels(_file(folder, *names), kind))
    cells = list(_labels(_file(folder, "barcodes.tsv")))
    matrix = _read_matrix(_file(folder, "matrix.mtx"), (len(features), len(cells)))
    return matrix, features, cells


def read_expected_mex(folder: Path) -> tuple[csr_matrix, list[tuple[str, str]], list[str]]:
    """Read real-valued transcript estimates without relaxing integer count inputs."""
    features = list(_labels(_file(folder, "features.tsv"), "Transcript"))
    cells = list(_labels(_file(folder, "barcodes.tsv")))
    matrix = _read_matrix(_file(folder, "matrix.mtx"), (len(features), len(cells)), fractional=True)
    return matrix, features, cells
