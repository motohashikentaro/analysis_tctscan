#!/usr/bin/env python3
"""Read-only progress display for standalone-app batches."""
import argparse
from collections import Counter
import json
from pathlib import Path
import time


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('batch',type=Path);p.add_argument('--once',action='store_true');args=p.parse_args()
    while True:
        state=json.loads((args.batch/'.internal/status.json').read_text())
        print(state['status'],dict(Counter(t['status'] for t in state['tasks'])),flush=True)
        if args.once or state['status'] in ('complete','complete_with_omissions','failed'):return int(state['status']=='failed')
        time.sleep(30)


if __name__=='__main__':raise SystemExit(main())
