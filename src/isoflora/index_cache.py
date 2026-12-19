"""Opt-in cache for parsed annotations and single-part minimap2 reference indexes."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _digest(path):
    result = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            result.update(block)
    return result.hexdigest()


class IndexCache:
    """Entries are immutable. Publish a complete directory after successful use.

    Never deserialize Python objects from disk. The cache must be trusted, just
    like the original reference and the minimap2 executable.
    """

    def __init__(self, root):
        self.root = Path(root).resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.events = []
        self._hashes = {}

    def _fingerprint(self, path):
        stamp = _stamp(path)
        previous = self._hashes.get(path)
        if previous:
            if previous[0] != stamp:
                raise ValueError(f"File changed during analysis: {path}")
            return previous[1]
        digest = _digest(path)
        if _stamp(path) != stamp:
            raise ValueError(f"File changed while hashing: {path}")
        self._hashes[path] = stamp, digest
        return digest

    def _verify(self, entry, filename, key):
        data = entry / filename
        try:
            meta = json.loads((entry / "index.json").read_text(encoding="utf-8"))
            if (meta["key"] == key and meta["bytes"] == data.stat().st_size > 0
                    and meta["sha256"] == self._fingerprint(data)):
                return data
        except (OSError, ValueError, KeyError, TypeError):
            pass
        raise ValueError(f"Invalid index cache entry {entry}. Use a new cache directory or omit --index-cache")

    def _identity(self, kind, paths, settings):
        sources = [Path(p).resolve() for p in paths]
        signature = [self._fingerprint(path) for path in sources]
        spec = json.dumps([kind, signature, settings], separators=(",", ":"), sort_keys=True)
        key = hashlib.sha256(spec.encode("utf-8")).hexdigest()
        return sources, key, self.root / f"{kind}-{key}"

    @contextmanager
    def _entry(self, kind, filename, paths, settings):
        begin = time.monotonic()
        sources, key, entry = self._identity(kind, paths, settings)
        hit = entry.exists()
        if hit:
            data = self._verify(entry, filename, key)
            yield data, True
        else:
            with TemporaryDirectory(dir=self.root, prefix=".building-") as tmp:
                staging = Path(tmp)
                data = staging / filename
                yield data, False
                if not data.is_file() or not data.stat().st_size:
                    raise RuntimeError(f"Index creation returned no data for {kind}")
                for path in sources:
                    self._fingerprint(path)
                meta = dict(key=key, bytes=data.stat().st_size, sha256=self._fingerprint(data))
                (staging / "index.json").write_text(json.dumps(meta) + "\n", encoding="utf-8")
                try:
                    staging.rename(entry)
                except OSError:
                    # A concurrent builder can publish first. Never overwrite its files.
                    if not entry.is_dir():
                        raise
                    data = self._verify(entry, filename, key)
                else:
                    saved = entry / filename
                    self._hashes[saved] = _stamp(saved), meta["sha256"]
                    data = saved
        self.events.append(dict(kind=kind, key=key, hit=hit, bytes=data.stat().st_size,
                                stage_seconds=round(time.monotonic()-begin, 3)))

    @contextmanager
    def precheck_genome(self, executable, reference, bases):
        """Verify requested indexes while reading the BAM. No builds or publication.

        Only the one worker touches the digest cache until this context exits.
        Normal lookup still checks the file stamps and manifest before mapping.
        """
        pending = {}

        def verify(preset):
            kind = f"genome-{preset}-v1"
            _, key, entry = self._identity(kind, [executable, reference],
                                           [preset, max(1000000, bases + 1)])
            if entry.exists():
                self._verify(entry, "reference.mmi", key)

        with ThreadPoolExecutor(max_workers=1, thread_name_prefix="isoflora-index") as pool:
            def request(preset):
                if preset not in pending:
                    pending[preset] = pool.submit(verify, preset)
            yield request
            for future in pending.values():
                future.result()

    def annotation(self, gtf, contigs):
        return self._entry("annotation-v1", "models.jsonl", [gtf],
                           [gtf.suffix == ".gz", sorted(contigs.items())])

    @contextmanager
    def mapping(self, executable, reference, preset, batch, genomic):
        # Query filters, -N and thread count are mapping-only options and remain
        # on each command. Include the actual ordered FASTA bytes and executable.
        role = "genome" if genomic else "transcripts"
        kind = f"{role}-{preset}-v1"
        with self._entry(kind, "reference.mmi", [executable, reference], [preset, batch]) as (path, hit):
            yield [str(path)] if hit else ["-d", str(path), str(reference)]
