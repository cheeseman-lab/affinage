"""Vendor the pipeline's SYSTEM_PROMPT* strings into the web package.

The Affinage web image deliberately doesn't depend on the affinage core
package (no anthropic SDK, no torch, etc.), so it can't `import` the
pipeline modules to read prompt constants at runtime. Instead, this
script parses the source of `affinage/annotate.py` and
`affinage/synthesize.py`, extracts the prompt strings (and, for the
Round 2 variants, the augmentation preamble only — the part that gets
prepended to the Round 1 prompt), and writes them as plain text files
under `web/src/affinage_web/prompts/`.

The web service then reads those text files and renders them in the
About page's collapsible dropdowns.

Run after editing pipeline prompts:
    python web/scripts/sync_prompts.py

Outputs:
    web/src/affinage_web/prompts/reading-pass.txt
    web/src/affinage_web/prompts/reading-pass-round2-aug.txt
    web/src/affinage_web/prompts/synthesis-pass.txt
    web/src/affinage_web/prompts/synthesis-pass-round2-aug.txt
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
            l, r = _eval(node.left), _eval(node.right)
            if l is None or r is None:
                return None
            return l + r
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


def _augmentation_only(path: Path, name: str) -> str | None:
    """Return only the literal-string operand of a BinOp Add at module level.

    For `SYSTEM_PROMPT_ROUND2 = ("...preamble..." + SYSTEM_PROMPT)`, returns
    just the preamble — the bit that's actually new in Round 2 — so the
    About page doesn't re-show the full Round 1 text under "Round 2".
    """
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for stmt in tree.body:
        if not isinstance(stmt, ast.Assign):
            continue
        if not any(isinstance(t, ast.Name) and t.id == name for t in stmt.targets):
            continue
        if not (isinstance(stmt.value, ast.BinOp) and isinstance(stmt.value.op, ast.Add)):
            return None
        # Walk the BinOp tree and concatenate only the literal-string parts.
        # Anything that resolves through a Name reference gets dropped.
        out: list[str] = []

        def walk(node: ast.AST) -> None:
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
                walk(node.left)
                walk(node.right)
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                out.append(node.value)
            # Name references (e.g. SYSTEM_PROMPT) are intentionally skipped.

        walk(stmt.value)
        return "".join(out).strip("\n")
    return None


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    annotate_consts = _module_constants(SRC_DIR / "annotate.py")
    synth_consts = _module_constants(SRC_DIR / "synthesize.py")

    plan = [
        ("reading-pass.txt", annotate_consts.get("SYSTEM_PROMPT", "")),
        (
            "reading-pass-round2-aug.txt",
            _augmentation_only(SRC_DIR / "annotate.py", "SYSTEM_PROMPT_ROUND2") or "",
        ),
        ("synthesis-pass.txt", synth_consts.get("SYSTEM_PROMPT", "")),
        (
            "synthesis-pass-round2-aug.txt",
            _augmentation_only(SRC_DIR / "synthesize.py", "SYSTEM_PROMPT_ROUND2") or "",
        ),
    ]

    for fname, body in plan:
        if not body:
            print(f"WARN: empty prompt for {fname}", file=sys.stderr)
        out = OUT_DIR / fname
        out.write_text(body.rstrip() + "\n", encoding="utf-8")
        print(f"wrote {out.relative_to(REPO)} ({len(body)} chars)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
