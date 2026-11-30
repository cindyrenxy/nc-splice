"""shell/fetch_verified.sh: MD5 verification, resume, corrupt/partial files, atomicity.
Uses file:// URLs, so no network access is needed."""
import gzip
import hashlib
import os
import subprocess
import unittest

from _fixtures import REPO, tmpdir

SCRIPT = os.path.join(REPO, "shell", "fetch_verified.sh")


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def head(path, n):
    with open(path, "rb") as fh:
        return fh.read(n)


class TestFetchVerified(unittest.TestCase):
    def setUp(self):
        self.d = tmpdir()
        self.src = os.path.join(self.d, "src.bin")
        with open(self.src, "wb") as fh:
            fh.write(os.urandom(2_000_000))
        self.url = "file://" + self.src
        self.md5 = md5(self.src)

    def fetch(self, out, md5=None, *extra, url=None):
        return subprocess.run(["bash", SCRIPT, url or self.url, md5 or self.md5, out, *extra],
                              capture_output=True, text=True)

    def test_fresh_download(self):
        out = os.path.join(self.d, "o", "a.bin")
        self.assertEqual(self.fetch(out).returncode, 0)
        self.assertEqual(md5(out), self.md5)
        self.assertFalse(os.path.exists(out + ".part"))

    def test_checksum_mismatch_fails_and_leaves_nothing(self):
        out = os.path.join(self.d, "b.bin")
        r = self.fetch(out, "0" * 32)
        self.assertNotEqual(r.returncode, 0)
        self.assertFalse(os.path.exists(out))
        self.assertFalse(os.path.exists(out + ".part"))

    def test_resumes_partial_download(self):
        out = os.path.join(self.d, "c.bin")
        with open(out + ".part", "wb") as fh:
            fh.write(head(self.src, 700_000))
        r = self.fetch(out)
        self.assertEqual(r.returncode, 0)
        self.assertIn("resuming", r.stdout)
        self.assertEqual(md5(out), self.md5)

    def test_corrupt_partial_is_restarted(self):
        out = os.path.join(self.d, "d.bin")
        with open(out + ".part", "wb") as fh:
            fh.write(os.urandom(700_000))
        r = self.fetch(out)
        self.assertEqual(r.returncode, 0)
        self.assertIn("MISMATCH", r.stdout)
        self.assertEqual(md5(out), self.md5)

    def test_gunzip_after_verification(self):
        gz = os.path.join(self.d, "src.bin.gz")
        with open(gz, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as fh:
            fh.write(head(self.src, -1))
        out = os.path.join(self.d, "e.bin")
        r = self.fetch(out, md5(gz), "--gunzip", url="file://" + gz)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(md5(out), self.md5)
        self.assertFalse(os.path.exists(out + ".gz.part"))

    def test_missing_source_fails(self):
        out = os.path.join(self.d, "f.bin")
        r = self.fetch(out, url="file://" + os.path.join(self.d, "nope"))
        self.assertNotEqual(r.returncode, 0)
        self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main()
