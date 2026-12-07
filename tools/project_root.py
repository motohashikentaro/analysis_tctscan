"""Refresh the compiled output root after moving the project directory."""

import json
from pathlib import Path
import sys


root = Path(__file__).resolve().parent.parent
target = Path(sys.argv[1])
content = "#define TCTSCAN_PROJECT_ROOT " + json.dumps(str(root)) + "\n"
target.parent.mkdir(parents=True, exist_ok=True)
if not target.exists() or target.read_text() != content:
    target.write_text(content)
