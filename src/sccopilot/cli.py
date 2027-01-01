"""Command line: `sc-copilot review FILE`, `sc-copilot check FILE` and `sc-copilot replay FILE LOG`."""

from __future__ import annotations

import argparse
import sys
import warnings
import webbrowser
from pathlib import Path


def _session(args):
    from .load import load
    from .session import Session

    return Session(load(args.file, args.clusters, args.labels, args.tissue, args.resolution))


def _out(args, path: Path) -> Path:
    from .export import _stem

    return Path(args.out) if args.out else path.resolve().parent / f"{_stem(path)}_sc-copilot"


def review(args) -> None:
    from .server import serve

    print(f"Reading {Path(args.file).name}…", flush=True)
    session = _session(args)
    try:
        httpd = serve(session, _out(args, Path(args.file)), args.port)
    except OSError as e:
        sys.exit(f"sc-copilot: Could not open port {args.port}: {e.strerror}. Leave out --port to pick a free one.")
    url = f"http://127.0.0.1:{httpd.server_address[1]}/"
    print(f"Review open at {url}\nPress Ctrl+C to stop.", flush=True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")


def check(args) -> None:
    from .export import STATUS

    s = _session(args)
    rows = [("cluster", "cells", "label", "check", "why")]
    for c in s.state()["clusters"]:
        rows.append((c["name"], f"{c['cells']:,}", c["decision"]["name"] or "-", STATUS[c["status"]], c["why"]))
    width = [min(max(len(r[i]) for r in rows), 36) for i in range(4)]
    for r in rows:
        print("  ".join(v[:w].ljust(w) for v, w in zip(r, width, strict=False)), "", r[4])
    n = sum(v["status"] != "supported" for v in s.verdicts)
    print(f"\n{n} of {len(s.clusters)} clusters need a person.")
    if args.strict and n:
        sys.exit(1)


def replay(args) -> None:
    from . import export

    path, log = Path(args.file), Path(args.log)
    files = export.export(export.replay(path, log), Path(args.out) if args.out else log.parent / "replay")
    for f in files.values():
        print(f)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="sc-copilot", description="Check cell type labels against the cells.")
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name: str, func, text: str) -> argparse.ArgumentParser:
        p = sub.add_parser(name, help=text)
        p.add_argument("file", help=".h5ad file, 10x .h5 file, or 10x matrix folder")
        p.set_defaults(func=func)
        return p

    for name, func, text in (
        ("review", review, "open the review screen in your browser"),
        ("check", check, "print the check for every cluster, without a browser"),
    ):
        p = add(name, func, text)
        p.add_argument("--labels", help="obs column with the cell type labels to check")
        p.add_argument("--clusters", help="obs column with the clusters (default: found from the usual names)")
        p.add_argument("--tissue", help="propose only cell types of this tissue, for example blood, lung or brain")
        p.add_argument("--resolution", type=float, default=1.0, help="Leiden resolution when the file has no clusters")
        if name == "review":
            p.add_argument("--out", help="output folder (default: NAME_sc-copilot beside the file)")
            p.add_argument("--port", type=int, default=0, help="port on 127.0.0.1 (default: any free port)")
            p.add_argument("--no-browser", action="store_true", help="print the address and do not open a browser")
        else:
            p.add_argument("--strict", action="store_true", help="exit with code 1 when a cluster needs a person")

    p = add("replay", replay, "rebuild the outputs of an earlier review from its log")
    p.add_argument("log", help="the *_log.json of the review, with its *_cells.csv beside it")
    p.add_argument("--out", help="output folder (default: replay/ beside the log)")

    args = parser.parse_args(argv)
    warnings.filterwarnings("ignore")
    try:
        args.func(args)
    except (FileNotFoundError, ValueError) as e:
        sys.exit(f"sc-copilot: {e}")


if __name__ == "__main__":
    main()
