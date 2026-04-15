# Affinage

LLM-powered gene annotator. Paperclip fetches papers (free), Claude extracts mechanistic findings and synthesizes narrative.

## Setup

```bash
conda create -n affinage -c conda-forge python=3.11 uv pip -y
eval "$(conda shell.bash hook)" && conda activate affinage
cd /lab/barcheese01/mdiberna/annotator
uv pip install -e ".[dev]"
pip install click requests  # for paperclip CLI
cp .env.example .env  # add ANTHROPIC_API_KEY
```

Paperclip CLI (one-time):
```bash
curl -fsSL https://paperclip.gxl.ai/install.sh | bash
paperclip login  # opens browser for OAuth
```

DepMap gene summary (one-time, ~5 min download):
```bash
python scripts/build_depmap_summary.py  # downloads 412MB, saves ~500KB summary to .cache/
```

## Run

```bash
eval "$(conda shell.bash hook)" && conda activate affinage
python examples/run_batch.py CDCA3 CKAP2L                 # default: batch API (50% cheaper)
python examples/run_batch.py                              # re-annotate all in results/
python examples/run_batch.py --file genes.txt             # from file
python examples/annotate_gene.py CDCA3                    # single gene (sequential, for debugging)
python examples/run.py CDCA3 CKAP2L                       # sequential multi-gene (slower, full price)
```

## Architecture

```
annotator/
├── affinage/
│   ├── fetch.py      # Stage 0: Paperclip CLI → paper corpus + citation ranking (free)
│   ├── citations.py  # PubMed citation count fetching via E-utilities (free)
│   ├── annotate.py   # Stage 1: Claude reads corpus → Timeline JSON (standard messages API)
│   ├── synthesize.py # Stage 2: Opus reads Timeline → Narrative (open_model + teleology)
│   ├── prefetch.py   # Disk-cached: DepMap, OpenCell, HPA, OMIM, HGNC aliases, UniProt
│   ├── batch.py      # Batch API wrapper (50% cheaper, async)
│   └── schemas.py    # Pydantic: Discovery, Timeline, Narrative, GeneRecord
├── examples/
│   ├── annotate_gene.py  # CLI — single gene, no viewer rebuild
│   ├── run.py      # CLI — multi-gene sequential + viewer build
│   ├── run_batch.py # CLI — batch API (50% cheaper)
│   └── build_viewer.py   # Build HTML viewer from results/
├── scripts/
│   └── build_depmap_summary.py  # One-time: download 412MB DepMap → ~500KB summary
├── .cache/               # Disk cache for downloaded data (gitignored)
├── results/              # Auto-saved annotation JSONs (gitignored)
└── docs/
    └── paperclip.md      # Paperclip CLI reference
```

**Pipeline**: fetch papers (Paperclip) → rank by citations (PubMed elink) → prefetch metadata (DepMap/OpenCell/OMIM) → Stage 1 (Sonnet reads corpus) → Stage 2 (Opus synthesizes)

## Cost

- Stage 0 (Paperclip): free
- Stage 1 (Sonnet 4.6): ~$0.04/gene (~10K tokens)
- Stage 2 (Opus 4.6): ~$0.50/gene (~4K input, ~2K output)
- **Total: ~$0.55/gene** (was ~$2-3/gene with MCP approach)
- 18 genes: ~$10

## Key Design Decisions

- **No MCP in API calls**: Paperclip fetches papers outside Claude loop (free, fast, no 504s)
- **Standard messages API**: No beta features, no tool calls in Stage 1 — just reading
- **Mechanistic + functional filter**: Biochemical/structural/genetic proof AND clean KD/KO phenotypes count
- **Two-axis confidence**: Method quality (Tier 1-4) × Preponderance of evidence (Strong/Moderate/Weak)
- **Citation-ranked corpus**: Papers sorted peer-reviewed-first, then by citation count (foundational papers surface)
- **Positive narrative tone**: open_model states what IS known; weak claims omitted, not dismissed
- **Disk-cached external data**: DepMap, OpenCell, HPA cached in `.cache/` — download once, reuse
- **HGNC aliases**: Pre-fetched from HGNC REST API so older papers indexed under previous gene names are found
- **Short gene names**: Genes ≤4 chars get additional disambiguated search terms (e.g., "PML protein")
- **Zero-discovery retry**: Automatic retry with relaxed prompt if Stage 1 finds 0 discoveries from non-empty corpus
