"""Display feature-batch progress; never read event payloads or modify results."""
import argparse
from collections import Counter
import json
from pathlib import Path
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    parser.add_argument("--once", action="store_true")
    args = parser.parse_args()
    while True:
        state = json.loads((args.batch/".internal/status.json").read_text())
        print(dict(Counter(t["status"] for t in state["tasks"])), flush=True)
        if args.once or state.get("status") in ("complete", "failed"):
            return int(state.get("status") == "failed")
        time.sleep(30)
