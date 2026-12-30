---
name: af3-msa-curation
description: >
  Improve AlphaFold 3 structure predictions on difficult proteins by diagnosing
  and curating multiple sequence alignments instead of changing model weights.
  Use when baseline AF3 is low-confidence on an orphan, rapidly evolving,
  viral, metagenomic, or otherwise poorly sampled protein, or when the user
  asks for agentic MSA generation, native homolog mining from public
  genomes/transcriptomes, Foldseek-based homolog enrichment, or custom-MSA AF3
  runs. Covers baseline measurement, controlled MSA edits, custom AF3 JSON,
  scoring, and honest reporting.
license: MIT
compatibility: "Python 3.10+, HMMER 3.3+, shell; optional Biopython and tmtools for structure scoring"
metadata:
  version: "1.0.0"
---

# AlphaFold 3 MSA Curation

Use the **same AlphaFold 3 weights** and change only the protein multiple
sequence alignment. This is a targeted, test-time-compute workflow for targets
where a standard MSA is shallow, fragmentary, paralog-confused, or too narrowly
sampled. It is based on the [Google Antigravity CASP17 report](https://antigravity.google/blog/gemini-extends-protein-structure-prediction/)
and an independently reproduced T1331 workflow in [examples/t1331](examples/t1331/README.md).

Load these details only when needed:

- [references/workflow.md](references/workflow.md): strategy selection, mining recipes, and the T1331 case study.
- [references/af3-input.md](references/af3-input.md): exact custom-MSA JSON semantics and AF3 runner details.
- [references/validation.md](references/validation.md): metrics, leakage checks, and reporting standards.
- [references/troubleshooting.md](references/troubleshooting.md): common download, HMMER, Foldseek, and AF3 failures.

## Guardrails

Read these before running anything:

1. **Never use experimental coordinates to build, rank, or select an MSA.**
   Use structures only after prediction for scoring. If using Foldseek, query
   with the *predicted AF3 model*, not the experimental structure.
2. **Hold AF3 constant.** Keep model weights, seeds, diffusion samples, recycles,
   and template policy identical between baseline and curated runs.
3. **Run and save a baseline first.** A typical baseline uses AF3's full MSA
   search. If it is already high-confidence or near-experimental, curation may
   add little; say so rather than inventing an improvement.
4. **Use the official custom-MSA semantics.** For one protein chain, set
   `unpairedMsa` to the A3M and `pairedMsa` to `""`. Both fields must be set
   together. Use `templates: []` only when deliberately disabling templates;
   omit `templates` to let AF3 search templates with the supplied MSA.
5. **Do not send confidential sequences to public services.** NCBI, Phaeoexplorer,
   Foldseek, and other public databases receive your query sequence. Use local
   resources for private or proprietary proteins.
6. **Report scope honestly.** A result on one target does not establish a
   benchmark-wide gain. Report per-target controls, seeds, MSA changes, and
   failures. Do not claim a new fold or binding result that the confidence and
   validation do not support.

## Inputs and prerequisites

You need:

- the target protein sequence and a baseline AF3 prediction;
- an AF3 runner that accepts custom `unpairedMsa`/`pairedMsa` input (the
  official `run_alphafold.py --json_path`, or a service that preserves those
  fields);
- Python 3.10+, `requests`, and HMMER (`jackhmmer`); `Biopython` is needed for
  translation and structure parsing; `tmtools` is needed for TM-align scoring;
- network access only if mining public databases or using the public Foldseek API.

Recommended working layout:

```text
work/<target>/
  query.faa
  baseline/                 # input JSON, logs, model, confidence
  mining/                   # proteomes, ORFs, HMMER Stockholm/A3M files
  curated/                  # curated A3Ms, AF3 JSON, outputs
```

## Workflow

### 1. Measure the baseline

Run AF3 with the normal MSA search. Save everything and record:

- mean C-alpha pLDDT, pTM, and (for complexes) ipTM;
- model seed(s), diffusion samples, recycles, and template policy;
- optional TM-align/RMSD against a held-out experimental structure;
- the actual MSA if your runner can export it.

If the baseline is already near-experimental, stop or use a lower-cost check.

### 2. Diagnose the likely MSA bottleneck

Use [scripts/a3m_stats.py](scripts/a3m_stats.py) on any exported A3M, or inspect
the search results/logs. Look for:

- low coverage and mostly short fragments;
- very low alignment depth for a difficult taxon;
- mismatched alignment depths between interaction partners;
- many paralogs or single-domain homologs that blur a multi-domain interface.

Choose one route:

| Diagnosis | Route |
|---|---|
| Orphan / shallow coverage | Mine public genomes and transcriptomes for native full-length homologs. |
| Mostly short fragments | Prune by coverage and/or rebalance the alignment. |
| Reasonable native seeds but more signal needed | Search the predicted model with Foldseek and add distant sequence hits. |
| Different partner depths or single-gene precursors | Curate paired MSAs explicitly; do not blindly concatenate unpaired alignments. |
| Large symmetric assembly | Use the blog's subcomplex-plus-symmetry approach; this skill's scripts do not automate it. |

### 3. Mine native homologs

For a public genome/proteome:

```bash
python scripts/fetch_ncbi_protein.py \
  --accession GCA_964200555.2 --out work/t1331/mining/dictyota.faa

bash scripts/search_proteome.sh \
  work/t1331/query.faa work/t1331/mining/dictyota.faa \
  work/t1331/mining/dictyota.sto --evalue 1e-3 --cpu 8

python scripts/stockholm_to_a3m.py \
  work/t1331/mining/dictyota.sto work/t1331/mining/dictyota.a3m

python scripts/a3m_stats.py work/t1331/mining/dictyota.a3m
```

For a transcriptome shotgun assembly (TSA), [scripts/ncbi_tsa_to_orfs.py](scripts/ncbi_tsa_to_orfs.py)
fetches the public TSA contigs and six-frame translates them. Warning: a TSA can
contain tens of thousands of contigs and take several minutes. Search the
resulting ORF FASTA with `search_proteome.sh`.

Merge selected native hits with a query/base MSA:

```bash
python scripts/merge_a3m.py \
  --base work/t1331/mining/base.a3m \
  --hits work/t1331/mining/dictyota.a3m \
  --hits work/t1331/mining/dundulata.a3m \
  --min-coverage 0.30 --sort-by-coverage --max-hits 9 \
  --out work/t1331/curated/native9.a3m
```

`--min-coverage` is coverage of the query length by uppercase match columns.
Use a conservative threshold for full-length orthologs (for example, 0.75) or
include curated partials deliberately.

### 4. Run AF3 with the curated MSA

```bash
python scripts/make_af3_input.py \
  --fasta work/t1331/query.faa \
  --a3m work/t1331/curated/native9.a3m \
  --name t1331-native9 \
  --seed 1 \
  --out work/t1331/curated/af3-input.json
```

For a single chain this emits `unpairedMsa` plus `pairedMsa: ""` and lets AF3's
normal template search run. Add `--no-template-search` to emit `templates: []`.
Keep that choice identical on the baseline if template effects are of interest.

Run it with your normal AF3 command, for example:

```bash
python /path/to/alphafold3/run_alphafold.py \
  --json_path work/t1331/curated/af3-input.json \
  --output_dir work/t1331/curated/out \
  --model_dir "$AF3_MODEL_DIR" \
  --db_dir "$AF3_DB_DIR" \
  --num_recycles=10 --num_diffusion_samples=5 \
  --run_data_pipeline=true --run_inference=true
```

For multi-chain complexes, supply a separate MSA per protein chain and preserve
true pairing where needed. See [references/af3-input.md](references/af3-input.md).

### 5. Score and iterate

With a held-out experimental structure:

```bash
python scripts/score_tm.py \
  --reference work/t1331/experimental.pdb \
  --model work/t1331/curated/out/model.cif \
  --out-json work/t1331/curated/tm.json
```

If confidence is still low but the predicted fold is plausible, use the
**predicted model** for a Foldseek search:

```bash
python scripts/foldseek_search_api.py \
  --query work/t1331/curated/out/model.cif \
  --out work/t1331/curated/foldseek.json

python scripts/foldseek_hits_to_a3m.py \
  --base-a3m work/t1331/curated/native9.a3m \
  --hits work/t1331/curated/foldseek.json \
  --max-hits 500 \
  --out work/t1331/curated/native9-plus500.a3m
```

Rerun AF3 with the expanded MSA and compare under the same inputs. More homologs
can raise confidence without improving structural accuracy; stop when TM and
confidence plateau, and report which metric improved.

### 6. Report

Report at least:

- baseline and curated TM-align (or other held-out metric) and confidence;
- number of native/structure-search homologs added and their sources;
- exact commands or job IDs, seeds/samples/recycles, and template policy;
- whether the experimental structure was used only for scoring;
- failures and the fact that one target is not a benchmark-wide claim.

## Script map

| Script | Purpose |
|---|---|
| [fetch_ncbi_protein.py](scripts/fetch_ncbi_protein.py) | Download an NCBI assembly protein FASTA by accession. |
| [ncbi_tsa_to_orfs.py](scripts/ncbi_tsa_to_orfs.py) | Fetch a TSA and translate contigs into ORFs. |
| [search_proteome.sh](scripts/search_proteome.sh) | Run `jackhmmer` against local protein/ORF FASTA files. |
| [stockholm_to_a3m.py](scripts/stockholm_to_a3m.py) | Convert HMMER Stockholm output to A3M. |
| [a3m_stats.py](scripts/a3m_stats.py) | Summarize depth, fragment fraction, and coverage. |
| [merge_a3m.py](scripts/merge_a3m.py) | Merge and filter native homologs into an A3M. |
| [make_af3_input.py](scripts/make_af3_input.py) | Build custom-MSA AlphaFold 3 JSON. |
| [foldseek_search_api.py](scripts/foldseek_search_api.py) | Query the public Foldseek API with a predicted model. |
| [foldseek_hits_to_a3m.py](scripts/foldseek_hits_to_a3m.py) | Convert Foldseek sequence hits into A3M rows. |
| [score_tm.py](scripts/score_tm.py) | TM-align and model confidence scoring. |

The repository includes unit tests for the format conversions:

```bash
python -m unittest discover -s tests -v
```

## Worked example

For T1331, adding three full-length *Dictyota* homologs changed mean C-alpha
pLDDT from 39.3 to 90.5 and TM-align from 0.467 to 0.957; adding a Foldseek-500
expansion raised pLDDT to 95.3 and pTM to 0.92, while TM-align stayed at about
0.95. See [examples/t1331](examples/t1331/README.md) for the MSA and command
pattern. This is one target, not a guarantee for every protein.
