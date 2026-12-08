"""Calibrated local Qwen3 judge for Affinage pairwise and mechanistic evaluation.

Replaces the uncalibrated Mixtral-based Prometheus-8x7b judge (κ = -0.034 vs.
blinded human biologists; 100W/10T/0L) with an open-weight, cross-family Qwen3
judge (default: Qwen/Qwen3-14B in bfloat16 via vLLM with prefix caching) running
on a single 48 GB GPU.

Implements the exact `.relative_grade(...)` interface expected by
`scripts/run_pairwise_eval.py`, plus:
  - `trim_to_word_budget`: sentence-boundary length-matched control
  - `QwenVLLMJudge.audit_mechanistic_claims`: mechanism-only factual claim
    decomposition excluding clinical/disease filler
  - Optional PEFT LoRA adapter loading via vLLM (`lora_path`)
"""

from __future__ import annotations

import json
import re
from typing import Any

from affinage.eval_pairwise import TIE

DEFAULT_QWEN_MODEL = "Qwen/Qwen3-14B"

PAIRWISE_SYSTEM = (
    "You are an expert molecular and cell biologist acting as a strict, unbiased "
    "evaluator comparing two anonymous functional annotations of a human gene. "
    "Follow the rubric literally. Judge MECHANISM ONLY (molecular, biochemical, "
    "structural, and cellular function); ignore clinical/disease associations, "
    "style, and length. Output ONLY a single valid JSON object with keys "
    '`"winner"` (one of `"A"`, `"B"`, or `"tie"`) and `"rationale"` (1-2 concise sentences).'
)

PAIRWISE_USER_TMPL = """\
{instruction}

### Evaluation Rubric
{rubric}

### Response A
{response_a}

### Response B
{response_b}

Return ONLY JSON:
{{"winner": "A" | "B" | "tie", "rationale": "brief mechanistic justification"}}"""

MECH_AUDIT_SYSTEM = (
    "You are a strict molecular biologist auditing two functional gene annotations "
    "for MECHANISM-ONLY factual content. Count ONLY concrete molecular/cellular "
    "mechanism claims (biochemical/enzymatic activity, substrates/products, protein "
    "complexes/direct binding partners, subcellular localization tied to function, "
    "defined cellular pathway/process roles). EXCLUDE disease associations, clinical "
    "prognosis, GWAS/expression correlations, vague filler, and generic family boilerplate. "
    "Return ONLY valid JSON."
)

MECH_AUDIT_USER_TMPL = """\
Gene: {gene}

### Annotation 1 (Affinage)
{affinage_text}

### Annotation 2 (UniProt)
{uniprot_text}

Decompose ONLY concrete molecular/cellular mechanism claims (exclude clinical/disease/prognosis mentions and vague filler). Return ONE JSON object:
{{
  "n_mech_affinage": <int>,
  "n_mech_uniprot": <int>,
  "n_affinage_beyond_uniprot": <int>,
  "n_uniprot_beyond_affinage": <int>,
  "primary_function_agrees": <bool>,
  "affinage_unique_mechanisms": ["short phrase 1", "..."],
  "uniprot_unique_mechanisms": ["short phrase 1", "..."],
  "notes": "1 sentence summary"
}}"""


def parse_json_object(text: str) -> dict[str, Any]:
    """Extract the first JSON object from a model response (handles markdown fences and <think>)."""
    cleaned = re.sub(r"<think>.*?</think>", "", text or "", flags=re.S).strip()
    m = re.search(r"```json\s*(\{.*?\})\s*```", cleaned, flags=re.S)
    if m:
        return json.loads(m.group(1))
    dec = json.JSONDecoder()
    for match in re.finditer(r"\{", cleaned):
        try:
            obj, _ = dec.raw_decode(cleaned[match.start() :])
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            continue
    raise ValueError(f"No valid JSON object found in judge response: {cleaned[:160]!r}")


def normalize_winner(raw: Any) -> str:
    """Normalize a judge winner field to 'A', 'B', or 'tie'."""
    s = str(raw or "").strip().upper()
    if s in {"A", "RESPONSE A", "ASSISTANT A"}:
        return "A"
    if s in {"B", "RESPONSE B", "ASSISTANT B"}:
        return "B"
    return TIE


def trim_to_word_budget(text: str, target_words: int) -> str:
    """Trim text cleanly at sentence boundaries to match a target word budget."""
    words = text.split()
    if len(words) <= max(25, int(target_words * 1.15)):
        return text
    sents = re.split(r"(?<=[.!?])\s+", text.strip())
    kept: list[str] = []
    count = 0
    for s in sents:
        w = len(s.split())
        if kept and count + w > int(target_words * 1.2):
            break
        kept.append(s)
        count += w
        if count >= target_words:
            break
    out = " ".join(kept).strip()
    if len(out.split()) > int(target_words * 1.35):
        out = " ".join(out.split()[: max(25, target_words)]) + "..."
    return out


def length_match_pair(aff: str, opp: str) -> tuple[str, str]:
    """Trim the longer of two descriptions at sentence boundaries to match word count."""
    return (
        trim_to_word_budget(aff, len(opp.split())),
        trim_to_word_budget(opp, len(aff.split())),
    )


class QwenVLLMJudge:
    """Drop-in vLLM Qwen3 judge implementing `.relative_grade` and mechanistic claim audits."""

    def __init__(
        self,
        model: str = DEFAULT_QWEN_MODEL,
        tensor_parallel_size: int = 1,
        max_model_len: int = 8192,
        gpu_memory_utilization: float = 0.90,
        lora_path: str | None = None,
        enable_thinking: bool = False,
        max_chars_per_text: int = 10000,
    ) -> None:
        from transformers import AutoTokenizer
        from vllm import LLM

        self.model_id = model
        self.lora_path = lora_path
        self.enable_thinking = enable_thinking
        self.max_chars_per_text = max_chars_per_text
        self.tokenizer = AutoTokenizer.from_pretrained(model)
        self.llm = LLM(
            model=model,
            dtype="auto" if "fp8" in model.lower() else "bfloat16",
            tensor_parallel_size=tensor_parallel_size,
            max_model_len=max_model_len,
            gpu_memory_utilization=gpu_memory_utilization,
            enable_prefix_caching=True,
            enforce_eager=True,
            enable_lora=bool(lora_path),
            max_lora_rank=16 if lora_path else 8,
            trust_remote_code=True,
        )

    def _format_prompts(self, system: str, users: list[str]) -> list[str]:
        prompts = []
        for u in users:
            msgs = [{"role": "system", "content": system}, {"role": "user", "content": u}]
            try:
                p = self.tokenizer.apply_chat_template(
                    msgs, tokenize=False, add_generation_prompt=True, enable_thinking=self.enable_thinking
                )
            except TypeError:
                p = self.tokenizer.apply_chat_template(msgs, tokenize=False, add_generation_prompt=True)
            prompts.append(p)
        return prompts

    def _generate(self, system: str, users: list[str], max_tokens: int, use_lora: bool = False) -> list[str]:
        from vllm import SamplingParams

        prompts = self._format_prompts(system, users)
        sp = SamplingParams(temperature=0.0, max_tokens=max_tokens)
        kwargs: dict[str, Any] = {"use_tqdm": False}
        if use_lora and self.lora_path:
            from vllm.lora.request import LoRARequest

            kwargs["lora_request"] = LoRARequest("author_aligned", 1, self.lora_path)
        outputs = self.llm.generate(prompts, sp, **kwargs)
        return [o.outputs[0].text.strip() for o in outputs]

    def relative_grade(
        self,
        *,
        instructions: list[str],
        responses_A: list[str],
        responses_B: list[str],
        rubric: str,
        reference_answers: Any = None,
    ) -> tuple[list[str], list[str]]:
        """Grade paired (A, B) responses; returns (feedbacks, scores) matching PrometheusEval."""
        del reference_answers  # unused; kept for drop-in signature parity
        cap = self.max_chars_per_text
        users = [
            PAIRWISE_USER_TMPL.format(
                instruction=instr,
                rubric=rubric,
                response_a=ra[:cap],
                response_b=rb[:cap],
            )
            for instr, ra, rb in zip(instructions, responses_A, responses_B)
        ]
        max_tok = 1024 if self.enable_thinking else 320
        raw_texts = self._generate(PAIRWISE_SYSTEM, users, max_tokens=max_tok, use_lora=bool(self.lora_path))
        feedbacks: list[str] = []
        scores: list[str] = []
        for raw in raw_texts:
            try:
                obj = parse_json_object(raw)
                scores.append(normalize_winner(obj.get("winner")))
                feedbacks.append(str(obj.get("rationale", "")).strip())
            except Exception as exc:
                scores.append(TIE)
                feedbacks.append(f"parse_error: {exc}")
        return feedbacks, scores

    def audit_mechanistic_claims(
        self,
        cohort: list[tuple[str, str, str]],
        max_tokens: int = 640,
    ) -> list[dict[str, Any]]:
        """Decompose mechanism-only factual claims (excluding disease/clinical filler) per gene."""
        cap = self.max_chars_per_text
        users = [
            MECH_AUDIT_USER_TMPL.format(
                gene=gene,
                affinage_text=aff[:cap] if aff else "(empty)",
                uniprot_text=opp[:cap] if opp else "(empty)",
            )
            for gene, aff, opp in cohort
        ]
        # Keep base model weights (use_lora=False) for structured claim decomposition.
        raw_texts = self._generate(MECH_AUDIT_SYSTEM, users, max_tokens=max_tokens, use_lora=False)
        rows: list[dict[str, Any]] = []
        for (gene, _, _), raw in zip(cohort, raw_texts):
            try:
                rows.append({"gene": gene, **parse_json_object(raw)})
            except Exception as exc:
                rows.append({"gene": gene, "error": str(exc), "raw": raw[:180]})
        return rows
