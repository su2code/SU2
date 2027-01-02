#!/usr/bin/env python3

import os
import sys
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

from SU2.io.tools import next_folder  # noqa: E402


class NextFolderTests(unittest.TestCase):
    def test_index_grows_beyond_padding(self):
        with tempfile.TemporaryDirectory() as root:
            base = Path(root)
            pattern = str(base / "DSN_*")
            self.assertEqual(Path(next_folder(pattern)), base / "DSN_001")
            for name in ("DSN_999", "DSN_1000"):
                (base / name).mkdir()
            self.assertEqual(Path(next_folder(pattern)), base / "DSN_1001")

    def test_project_folder_with_suffix(self):
        with tempfile.TemporaryDirectory() as root:
            base = Path(root)
            for name in ("run_9_opt", "run_10_opt", "run_backup_opt"):
                (base / name).mkdir()
            pattern = str(base / "run_*_opt") + os.sep
            self.assertEqual(
                next_folder(pattern, "%02d"), str(base / "run_11_opt") + os.sep
            )


if __name__ == "__main__":
    unittest.main()
