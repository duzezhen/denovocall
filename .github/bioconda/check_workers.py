"""Exercise the batch script when its driver and scheduler client disappear."""
import os
from pathlib import Path
import select
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch

from denovocall.cache import open_cache
from denovocall.submit import SCHEDULERS, start_worker


class WorkerTest(TestCase):
    def test_lock_path_conflicts(self):
        with TemporaryDirectory() as folder:
            out = Path(folder)
            lock = out / ".run.lock"
            source = out / "source"
            source.write_text("keep")
            lock.symlink_to(source)
            with self.assertRaises(OSError), open_cache(out, []):
                pass
            lock.unlink()
            lock.hardlink_to(source)
            with self.assertRaisesRegex(ValueError, "without other links"), open_cache(out, []):
                pass
            self.assertEqual(source.read_text(), "keep")
            lock.unlink()
            lock.write_text("explicit input")
            with self.assertRaisesRegex(ValueError, "input"), open_cache(out, [lock]):
                pass
            with self.assertRaisesRegex(ValueError, "other data"), open_cache(out, []):
                pass
            self.assertEqual(lock.read_text(), "explicit input")
            lock.unlink()
            os.mkfifo(lock)
            with self.assertRaisesRegex(ValueError, "regular file"), open_cache(out, []):
                pass
            lock.unlink()
            with open_cache(out, []) as cache:
                alias = out / "result.tmp"
                alias.symlink_to(lock)
                with self.assertRaisesRegex(ValueError, "input"):
                    cache.check_writes([alias])

    def test_interrupted_submission(self):
        with TemporaryDirectory() as folder:
            out = Path(folder)
            job, submitted, result = (out / f for f in ("job.sh", "submitted.sh", "result"))
            job.write_text('set -e\necho ready\nread -r next\necho old > "$(dirname "$0")/result"\n')
            with open_cache(out, []) as cache:
                cache.note("job", "old")
                other = subprocess.run([sys.executable, "-c",
                                        "from denovocall.cache import open_cache\nwith open_cache('.', []): pass"],
                                       cwd=out, capture_output=True, text=True, timeout=10)
                self.assertNotEqual(other.returncode, 0)
                self.assertIn("run is using", other.stderr)
                with patch.dict(SCHEDULERS, slurm=("tee {log}", "", "", "")):
                    client = start_worker(job, submitted, "slurm", "", 1, "test")
                    self.assertEqual(client.wait(timeout=10), 0)

            with subprocess.Popen(["bash", submitted], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as old:
                try:
                    self.assertTrue(select.select([old.stdout], [], [], 10)[0])
                    self.assertEqual(old.stdout.readline().strip(), "ready")
                    with self.assertRaisesRegex(ValueError, "run is using"):
                        with open_cache(out, []):
                            self.fail("A worker still holds the output directory")
                    old.communicate("finish\n", timeout=10)
                    self.assertEqual(result.read_text(), "old\n")
                finally:
                    if old.poll() is None:
                        old.kill()

            with open_cache(out, []) as cache:
                cache.bind("job", "new", [result])
                result.write_text("new\n")
                queued = subprocess.run(["bash", submitted], input="finish\n", capture_output=True, text=True, timeout=10)
                self.assertNotEqual(queued.returncode, 0)
                self.assertIn("previous denovocall run", queued.stderr)
                self.assertEqual(result.read_text(), "new\n")


if __name__ == "__main__":
    main()
