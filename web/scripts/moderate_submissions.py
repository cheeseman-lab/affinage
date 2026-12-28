#!/usr/bin/env python3
"""Operator CLI to review/hide missed-literature submissions on the volume."""

import argparse
import sqlite3

from affinage_web import submissions as S


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pl = sub.add_parser("list")
    pl.add_argument("--gene")
    ph = sub.add_parser("hide")
    ph.add_argument("id", type=int)
    args = ap.parse_args()

    if args.cmd == "list":
        if args.gene:
            rows = S.list_for_gene(args.gene)
        else:
            with sqlite3.connect(str(S.db_path())) as c:
                c.row_factory = sqlite3.Row
                rows = [
                    dict(r)
                    for r in c.execute(
                        "SELECT * FROM missed_literature WHERE hidden=0 ORDER BY id DESC"
                    )
                ]
        for r in rows:
            print(f"[{r['id']}] {r['gene']}  {r['doi']}  {r['citation']}  — {r['submitter']}")
    elif args.cmd == "hide":
        print("hidden" if S.hide(args.id) else "not found")


if __name__ == "__main__":
    main()
