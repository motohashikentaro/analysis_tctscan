"""Embed the Git state of the source used to build the feature writer."""
import json
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]


def git(*args):
    result = subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)
    return result.stdout.strip() if result.returncode == 0 else None


status = git("status", "--porcelain", "--untracked-files=normal")
info = {"git_commit": git("rev-parse", "HEAD"), "git_dirty": bool(status) if status is not None else None}
content = "#define TCTSCAN_FEATURE_BUILD_JSON " + json.dumps(json.dumps(info, sort_keys=True)) + "\n"
target = Path(sys.argv[1])
target.parent.mkdir(parents=True, exist_ok=True)
if not target.exists() or target.read_text() != content:
    target.write_text(content)
