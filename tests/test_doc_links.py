"""Keep local Markdown links and anchors in the project docs resolvable."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_documentation_links_and_anchors_resolve() -> None:
    result = subprocess.run(
        [sys.executable, str(ROOT / "tools" / "check_doc_links.py")],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr or result.stdout
