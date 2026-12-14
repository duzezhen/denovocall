"""Track the inputs of reusable outputs in one manifest per run directory."""
from contextlib import contextmanager
from contextvars import ContextVar
import fcntl
import json
import os
from pathlib import Path
import re
from stat import S_ISREG
import sys
from tempfile import NamedTemporaryFile
import uuid

active_cache = ContextVar("active_cache", default=None)


def file_stamp(path):
    """Identify even large inputs without reading their contents."""
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    return [str(path), stat.st_size, stat.st_mtime_ns, stat.st_ino, stat.st_ctime_ns]


class RunCache:
    def __init__(self, out, inputs):
        self.out = out
        self.path = out / "cache.json"
        self.inputs = set()
        self.input_ids = set()
        for source in map(Path, inputs):
            self.inputs.update((source.parent.resolve() / source.name, source.resolve()))
            stat = source.stat()
            self.input_ids.add((stat.st_dev, stat.st_ino))
        if self.path in self.inputs or self.path.resolve() in self.inputs:
            raise ValueError(f"{self.path} was supplied as an input. Use a new --out.")
        self.entries = {}
        self.deferred = False
        self.dirty = False
        if self.path.exists():
            data = json.loads(self.path.read_text())
            if not isinstance(data, dict) or data.get("format") != 1 or not isinstance(data.get("entries"), dict):
                raise ValueError(f"Unrecognized {self.path}; use a new --out")
            self.entries = data["entries"]
        elif any(p.is_dir() and any(p.iterdir()) for p in (out / d for d in ("01-placement", "02-reads", "03-evidence"))):
            raise ValueError(f"{out} contains cached trio data without cache.json. Use a new --out; "
                             "supply existing BAMs with the BAM options to reuse those alignments.")

    def note(self, key, value):
        if self.entries.get(str(key)) == value:
            return
        self.entries[str(key)] = value
        self.dirty = True
        if not self.deferred:
            self.save()

    def save(self):
        if self.dirty:
            with NamedTemporaryFile(mode="w", dir=self.out, prefix=".cache-", delete=False) as handle:
                tmp = Path(handle.name)
                try:
                    json.dump({"format": 1, "entries": self.entries}, handle, indent=2, sort_keys=True)
                    handle.write("\n")
                    handle.flush()
                    tmp.replace(self.path)
                finally:
                    tmp.unlink(missing_ok=True)
            self.dirty = False

    @contextmanager
    def batch(self):
        """Group invalidations while planning jobs. Publish new outputs only after this block."""
        self.deferred = True
        try:
            yield
            self.save()
        finally:
            self.deferred = False

    def check_writes(self, paths):
        for path in map(Path, paths):
            target = path.resolve()
            if (not target.is_relative_to(self.out) or target in self.inputs
                    or path.parent.resolve() / path.name in self.inputs):
                raise ValueError(f"Cannot replace {path}: outside --out or supplied as an input. Use a new --out.")
            if target.exists():
                stat = target.stat()
                if (stat.st_dev, stat.st_ino) in self.input_ids:
                    raise ValueError(f"Cannot overwrite {path}: hard link to an input. Use a new --out.")

    def remove(self, paths, *, keep_inputs=False):
        paths = [p.parent.resolve() / p.name for p in map(Path, paths)]
        if keep_inputs:
            paths = [p for p in paths if p not in self.inputs]
        for path in paths:
            if not path.is_relative_to(self.out) or path in self.inputs:
                raise ValueError(f"Cannot remove {path}: outside --out or supplied as an input. Use a new --out.")
        for path in paths:
            path.unlink(missing_ok=True)

    def bind(self, key, inputs, outputs):
        """Invalidate old products before allowing any worker to publish new ones."""
        if self.entries.get(str(key)) == inputs:
            return False
        self.remove(outputs)
        self.note(key, inputs)
        return True


@contextmanager
def lock_file(out, *, create=False):
    flags = os.O_RDWR | os.O_CREAT if create else os.O_RDONLY
    fd = os.open(out / ".run.lock", flags | os.O_NOFOLLOW | os.O_NONBLOCK, 0o666)
    try:
        stat = os.fstat(fd)
        if not S_ISREG(stat.st_mode) or stat.st_nlink != 1:
            raise ValueError(f"{out}/.run.lock must be a regular file without other links")
        yield fd
    finally:
        os.close(fd)


@contextmanager
def open_cache(out, inputs):
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    exclusive = fcntl.LOCK_EX | fcntl.LOCK_NB
    if active_cache.get() and active_cache.get().out == out:
        raise ValueError(f"Another denovocall run is using {out}")
    with lock_file(out, create=True) as fd:
        try:
            fcntl.lockf(fd, exclusive, 2)  # byte 0 owns the run, byte 1 protects its workers
        except BlockingIOError:
            raise ValueError(f"Another denovocall run is using {out}; retry when its jobs finish") from None
        cache = RunCache(out, inputs)
        lock = out / ".run.lock"
        cache.check_writes([lock])
        previous = os.pread(fd, 33, 0)
        if previous and not re.fullmatch(b"[0-9a-f]{32}", previous):
            raise ValueError(f"{lock} already contains other data. Use a new --out.")
        cache.inputs.add(lock)
        stat = os.fstat(fd)
        cache.input_ids.add((stat.st_dev, stat.st_ino))
        run_id = uuid.uuid4().hex
        os.pwrite(fd, run_id.encode(), 0)
        os.fsync(fd)
        fcntl.lockf(fd, fcntl.LOCK_UN, 1, 1)
        cache.worker_command = (sys.executable, str(Path(__file__).resolve()), str(out), run_id)
        token = active_cache.set(cache)
        try:
            yield cache
        finally:
            active_cache.reset(token)


if __name__ == "__main__":
    out, run_id, script = sys.argv[1:]
    with lock_file(Path(out)) as fd:
        fcntl.lockf(fd, fcntl.LOCK_SH, 1, 1)
        if os.pread(fd, len(run_id), 0) != run_id.encode():
            sys.exit("Skipping a queued job from a previous denovocall run")
        os.set_inheritable(fd, True)
        os.execlp("bash", "bash", script)
