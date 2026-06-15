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
  - The two Prometheus judge rubrics (faithfulness + pairwise) as the
    judge actually sees them, so the About page shows the exact eval
    criteria, not a paraphrase.

Run after editing pipeline source:
    python web/scripts/sync_prompts.py

Outputs:
    web/src/affinage_web/prompts/reading-pass.txt
    web/src/affinage_web/prompts/synthesis-pass.txt
    web/src/affinage_web/prompts/stage0-search-pubmed.py
    web/src/affinage_web/prompts/stage0-search-biorxiv.py
    web/src/affinage_web/prompts/stage0-fetch-citations.py
    web/src/affinage_web/prompts/prometheus-faithfulness.txt
    web/src/affinage_web/prompts/prometheus-pairwise.txt
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC_DIR = REPO / "affinage"
SCRIPTS_DIR = REPO / "scripts"
OUT_DIR = REPO / "web" / "src" / "affinage_web" / "prompts"

# prometheus-eval's SCORE_RUBRIC_TEMPLATE, reproduced verbatim so the
# faithfulness rubric resolves identically to scripts/run_faithfulness_eval.py's
# _build_score_rubric() without importing prometheus_eval (which lives only in the
# affinage_eval env, not the affinage env this script runs in).
SCORE_RUBRIC_TEMPLATE = (
    "[{criteria}]\n"
    "Score 1: {score1_description}\n"
    "Score 2: {score2_description}\n"
    "Score 3: {score3_description}\n"
    "Score 4: {score4_description}\n"
    "Score 5: {score5_description}"
)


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


def _faithfulness_rubric() -> str:
    """Resolve the faithfulness SCORE_RUBRIC exactly as the judge sees it.

    Mirrors scripts/run_faithfulness_eval.py::_build_score_rubric() — reads
    that module's _CRITERIA (a string concat) and _SCORE_DESCS (a 1-5 dict of
    string concats) by AST so we never paraphrase, then fills the same
    SCORE_RUBRIC_TEMPLATE. AST-parsing (rather than importing) keeps this
    runnable in the affinage env, where prometheus_eval isn't installed.
    """
    path = SCRIPTS_DIR / "run_faithfulness_eval.py"
    consts = _module_constants(path)
    criteria = consts.get("_CRITERIA", "")

    tree = ast.parse(path.read_text(encoding="utf-8"))
    descs: dict[int, str] = {}

    def _eval_str(node: ast.AST) -> str | None:
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            return node.value
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            lv, rv = _eval_str(node.left), _eval_str(node.right)
            return None if lv is None or rv is None else lv + rv
        return None

    for stmt in tree.body:
        if isinstance(stmt, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "_SCORE_DESCS" for t in stmt.targets
        ):
            if isinstance(stmt.value, ast.Dict):
                for k, v in zip(stmt.value.keys, stmt.value.values):
                    if isinstance(k, ast.Constant) and isinstance(k.value, int):
                        s = _eval_str(v)
                        if s is not None:
                            descs[k.value] = s

    if not criteria or set(descs) != {1, 2, 3, 4, 5}:
        return ""
    return SCORE_RUBRIC_TEMPLATE.format(
        criteria=criteria,
        score1_description=descs[1],
        score2_description=descs[2],
        score3_description=descs[3],
        score4_description=descs[4],
        score5_description=descs[5],
    )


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
    pairwise_consts = _module_constants(SRC_DIR / "eval_pairwise.py")

    text_plan = [
        ("reading-pass.txt", annotate_consts.get("SYSTEM_PROMPT", "")),
        ("synthesis-pass.txt", synth_consts.get("SYSTEM_PROMPT", "")),
        ("prometheus-faithfulness.txt", _faithfulness_rubric()),
        ("prometheus-pairwise.txt", pairwise_consts.get("PAIRWISE_RUBRIC", "")),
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
