"""Vendor the pipeline's SYSTEM_PROMPT* strings AND the key Stage 0 source
functions into the web package.

The Affinage web image deliberately doesn't depend on the affinage core
package (no anthropic SDK, no torch, etc.), so it can't `import` the
pipeline modules at runtime. Instead, this script parses the pipeline
source and writes:

  - LLM SYSTEM_PROMPT strings as plain .txt files (rendered as About-page
    collapsible dropdowns)
  - The deterministic Stage 0 corpus-assembly functions
    (search_pubmed, search_biorxiv, fetch_citation_counts) as readable
    Python snippets so users can see the actual code that builds the
    paper corpus, not just a one-line summary.

Run after editing pipeline source:
    python web/scripts/sync_prompts.py

Outputs:
    web/src/affinage_web/prompts/reading-pass.txt
    web/src/affinage_web/prompts/synthesis-pass.txt
    web/src/affinage_web/prompts/stage0-search-pubmed.py
    web/src/affinage_web/prompts/stage0-search-biorxiv.py
    web/src/affinage_web/prompts/stage0-fetch-citations.py
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC_DIR = REPO / "affinage"
OUT_DIR = REPO / "web" / "src" / "affinage_web" / "prompts"


def _module_constants(path: Path) -> dict[str, str]:
    """Resolve top-level string-typed assignments in a Python module.

    Supports the two shapes the pipeline uses for prompts:
      NAME = "..."                   (single string literal)
      NAME = ("..." + OTHER_NAME)    (literal + previous module-level name)
    Returns a dict of name → fully-evaluated string.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    consts: dict[str, str] = {}

    def _eval(node: ast.AST) -> str | None:
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            return node.value
        if isinstance(node, ast.Name):
            return consts.get(node.id)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            lv, rv = _eval(node.left), _eval(node.right)
            if lv is None or rv is None:
                return None
            return lv + rv
        return None

    for stmt in tree.body:
        if not isinstance(stmt, ast.Assign):
            continue
        v = _eval(stmt.value)
        if v is None:
            continue
        for tgt in stmt.targets:
            if isinstance(tgt, ast.Name):
                consts[tgt.id] = v
    return consts


def _extract_function_source(path: Path, func_name: str) -> str:
    """Extract a top-level function's source from a Python file using AST.

    Walks the module body, finds a FunctionDef with the given name, and
    returns the original source lines (so docstrings and comments are
    preserved verbatim) including any decorators.
    """
    src = path.read_text(encoding="utf-8")
    src_lines = src.splitlines()
    tree = ast.parse(src)
    for stmt in tree.body:
        if isinstance(stmt, ast.FunctionDef) and stmt.name == func_name:
            start = (stmt.decorator_list[0].lineno if stmt.decorator_list else stmt.lineno) - 1
            end = stmt.end_lineno  # inclusive 1-based
            return "\n".join(src_lines[start:end])
    return ""


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    annotate_consts = _module_constants(SRC_DIR / "annotate.py")
    synth_consts = _module_constants(SRC_DIR / "synthesize.py")

    text_plan = [
        ("reading-pass.txt", annotate_consts.get("SYSTEM_PROMPT", "")),
        ("synthesis-pass.txt", synth_consts.get("SYSTEM_PROMPT", "")),
    ]

    for fname, body in text_plan:
        if not body:
            print(f"WARN: empty prompt for {fname}", file=sys.stderr)
        out = OUT_DIR / fname
        out.write_text(body.rstrip() + "\n", encoding="utf-8")
        print(f"wrote {out.relative_to(REPO)} ({len(body)} chars)")

    code_plan = [
        ("stage0-search-pubmed.py", SRC_DIR / "pubmed.py", "search_pubmed"),
        ("stage0-search-biorxiv.py", SRC_DIR / "pubmed.py", "search_biorxiv"),
        ("stage0-fetch-citations.py", SRC_DIR / "citations.py", "fetch_citation_counts"),
    ]

    for fname, path, func in code_plan:
        body = _extract_function_source(path, func)
        if not body:
            print(f"WARN: function {func} not found in {path}", file=sys.stderr)
        out = OUT_DIR / fname
        out.write_text(body.rstrip() + "\n", encoding="utf-8")
        print(f"wrote {out.relative_to(REPO)} ({len(body)} chars)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
