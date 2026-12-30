# AF3 MSA Curation Skill

An open, harness-agnostic Agent Skill for improving AlphaFold 3 predictions on
difficult proteins **without changing AF3 weights**. The harness mines native
homologs from genomes/transcriptomes, uses Foldseek to add distant sequence
relatives, builds a custom A3M, runs unmodified AF3, and scores the result.

The skill follows the Agent Skills convention: the directory contains a
[`SKILL.md`](SKILL.md) with YAML frontmatter and supporting scripts/references.
It does not require VirtualBioLab-specific paths.

## What it solves

Standard AF3 can fail on orphan proteins, rapidly evolving viral proteins,
metagenomic proteins, fragment-heavy MSAs, and complexes whose partners have
very different alignment depths. On these targets, a small number of
full-length native homologs can outperform a much larger noisy alignment.
`af3-msa-curation` gives an agent a controlled procedure to:

1. measure a baseline;
2. diagnose the MSA bottleneck;
3. mine native homologs from public sequences;
4. run unmodified AF3 with a curated MSA;
5. expand with Foldseek from the predicted model if needed;
6. compare and report accuracy honestly.

## Install

Clone the repository into the skills directory scanned by your harness, so the
path ends with `.../af3-msa-curation/SKILL.md`. Examples:

```bash
# Claude Code (user-level)
git clone https://github.com/Chunde/af3-msa-curation.git \
  ~/.claude/skills/af3-msa-curation

# Generic agent-skills directory
git clone https://github.com/Chunde/af3-msa-curation.git \
  ~/.agents/skills/af3-msa-curation
```

Check your harness's documentation for its exact skill directory. Once
installed, ask the harness to use the skill, for example:

> Use `af3-msa-curation` to improve this AF3 prediction. Start with a baseline
> and show me the MSA diagnosis before changing anything.

The [SKILL.md](SKILL.md) is the agent-facing entry point; the README is for
humans and repository publishing.

## Requirements

- Python 3.10+
- HMMER 3.3+ (`jackhmmer`)
- AlphaFold 3 checkout/runner with custom `unpairedMsa` support
- `requests`
- `biopython` for TSA translation and structure parsing
- optional `tmtools` for TM-align scoring
- optional network access for public NCBI/Phaeoexplorer/Foldseek resources

Install optional Python packages:

```bash
python -m pip install -r requirements.txt
```

## Quick start

```bash
python scripts/a3m_stats.py work/target/baseline.a3m
python scripts/fetch_ncbi_protein.py --accession GCA_... --out work/target/proteome.faa
bash scripts/search_proteome.sh work/target/query.faa work/target/proteome.faa work/target/hits.sto --cpu 8
python scripts/stockholm_to_a3m.py work/target/hits.sto work/target/hits.a3m
python scripts/merge_a3m.py --base work/target/base.a3m --hits work/target/hits.a3m --out work/target/curated.a3m
python scripts/make_af3_input.py --fasta work/target/query.faa --a3m work/target/curated.a3m --out work/target/af3-input.json
```

Then run AF3 with the produced JSON. See [SKILL.md](SKILL.md) and
[references/workflow.md](references/workflow.md) for the full protocol.

## Worked T1331 result

From the reproduced case in [examples/t1331](examples/t1331/README.md):

| T1331 run | Mean pLDDT | pTM | TM-align vs experimental chain A |
|---|---:|---:|---:|
| Standard AF3 baseline | 39.3 | 0.21 | 0.467 |
| Query + 3 *Dictyota* homologs | 90.5 | 0.89 | 0.957 |
| Query + 9 native brown-algal homologs | 91.4 | 0.90 | 0.956 |
| Query + 9 native + 500 Foldseek hits | 95.3 | 0.92 | 0.946 |

The large gain came from MSA curation alone. More homologs raised confidence but
did not improve TM-align beyond the native-only alignment on this target.

## What value when there is no known ground truth?

Without an experimental or otherwise independent reference, you **cannot measure
accuracy** or claim that a curated MSA produced a more correct structure. The
skill is still useful, but its role changes from accuracy validation to
hypothesis generation and experimental triage.

### What you can legitimately measure

- **Confidence:** pLDDT, pTM, ipTM, PAE/contact maps, and ranking scores.
- **Geometry and stereochemistry:** clashes, bond geometry, Ramachandran
  outliers, and physically plausible interfaces.
- **Self-consistency:** whether AF3 diffusion samples and seeds converge to the
  same fold and interface.
- **Sensitivity to the MSA edit:** TM-align between the baseline and curated
  predicted models; this measures how much the prediction changed, not which
  model is right.
- **Cross-model agreement:** comparison with an independent predictor such as
  Boltz2, OpenFold3, or ESMFold2. Agreement is supporting evidence, not proof;
  predictors can share biases.
- **Orthogonal experimental constraints when available:** SAXS, crosslinks,
  FRET, mutagenesis, binding assays, or low-resolution cryo-EM density.

These are all proxies. **A confidence increase is not an accuracy increase.** In
T1331, the 500-hit Foldseek expansion raised pLDDT to 95.3 and pTM to 0.92, but
held-out TM-align stayed slightly below the native-only MSA (0.946 vs 0.957).
Report confidence and accuracy separately.

### Where the skill is genuinely useful

- **Prioritizing difficult targets:** orphan, viral, metagenomic, or
  non-model-organism proteins where a standard MSA may be shallow or noisy and
  experimental follow-up is expensive.
- **Testing a concrete MSA hypothesis:** full-length orthologs, coverage
  filtering, or Foldseek expansion can be compared under fixed AF3 settings
  instead of hand-waving about the alignment.
- **Producing controlled candidates for validation:** carry two or three MSA
  variants into cryo-EM, X-ray, crosslinking, or functional assays rather than
  treating one confidence score as truth.
- **Making the reasoning auditable:** the skill records baseline controls,
  sequence provenance, template policy, seeds/samples, and failures, which is
  useful even when the final structure remains a hypothesis.

### Where it is not enough

- **Well-sampled proteins where baseline AF3 is already high-confidence.** The
  agentic workflow usually adds little there.
- **Synthetic or de novo sequences with no natural evolutionary signal.** The
  skill cannot mine homologs that do not exist; Foldseek hits may add noise
  rather than useful coevolution.
- **Proving correctness.** Without an independent reference, report a
  hypothesis-generating result, not a validated structure or a benchmark-wide
  accuracy gain.
- **Large multi-chain assemblies without extra paired-MSA work.** Partner
  balancing, true paired alignments, and symmetric assembly remain additional
  curation steps beyond the basic single-chain workflow.

Without ground truth, say **"higher confidence," "more consistent across seeds
and independent predictors,"** or **"candidate for experimental validation"** —
not "more accurate" or "near-experimental." The bottom line: this skill offers
better triage, controlled hypotheses, and reproducible MSA engineering for
targets where standard AF3 struggles, not a blanket guarantee of improved
accuracy. See [references/validation.md](references/validation.md) for the full
validation and reporting protocol.

## Repository layout

```text
af3-msa-curation/
  SKILL.md                  # agent-facing instructions
  README.md                 # human documentation / publishing
  scripts/                  # portable MSA and AF3 helpers
  references/               # deeper workflow, input, validation, troubleshooting
  examples/t1331/           # public worked example and native-9 A3M
  tests/                    # offline unit tests for format conversions
  LICENSE
```

## Safety, leakage, and scope

- Experimental structures are for scoring only; never use them to construct or
  select the MSA.
- Foldseek searches use the predicted model, not the experimental structure.
- Public databases and the public Foldseek API receive the query; do not send
  confidential sequences to them.
- The workflow tests one target at a time. A single-target gain is not a
  benchmark-wide claim. Always report baseline, controls, seeds, template
  policy, and failures.
- No AlphaFold 3 weights are included. Users must obtain AF3 and comply with
  its separate license/terms. The example A3M is derived from public sequences;
  see [examples/t1331/README.md](examples/t1331/README.md) for sources.

## Publishing

Suggested GitHub repository name: **`af3-msa-curation`**.

Suggested description:

> Agent Skill for improving AlphaFold 3 predictions by mining and curating MSAs.

Suggested topics:

`alphafold3`, `protein-structure-prediction`, `msa`, `agent-skills`,
`bioinformatics`, `foldseek`, `structural-biology`

Before publishing:

```bash
git init
git add .
git commit -m "Add AF3 MSA curation Agent Skill"
python -m unittest discover -s tests -v
```

Then create the GitHub repository, push, and add the topics above. The
repository contains no secrets, model weights, or private sequences.

## License

MIT for the skill instructions and scripts. AlphaFold 3, public sequence
databases, and Foldseek retain their own licenses and terms.
