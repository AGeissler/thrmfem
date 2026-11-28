# SPDX-FileCopyrightText: 2026 Achim Geissler <achim.geissler@acatalepsy.ch>
#
# SPDX-License-Identifier: GPL-3.0-or-later

from pathlib import Path
import importlib.util
import os
import sys


REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = REPO_ROOT / "src"

if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

os.chdir(REPO_ROOT)

spec = importlib.util.spec_from_file_location(
    "thrmfem.load_data",
    SRC_ROOT / "thrmfem" / "load_data.py",
)
load_data = importlib.util.module_from_spec(spec)
spec.loader.exec_module(load_data)


DATA_DIR = load_data.DATA_DIR
the_db = load_data.the_db


def test_data_dir_is_package_relative():
    assert DATA_DIR.exists(), f"Expected data directory at {DATA_DIR}"
    assert DATA_DIR.is_dir()
    assert the_db is not None
