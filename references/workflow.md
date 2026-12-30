# Workflow notes and strategy selection

This skill follows the workflow described in the
[Google Antigravity CASP17 report](https://antigravity.google/blog/gemini-extends-protein-structure-prediction/)
and a scoped, reproducible T1331 run. It changes only the sequence MSA; AF3
weights stay fixed.

## 1. Baseline first

Record at minimum:

- target sequence and any expression tags or construct boundaries;
- AF3 version/commit, model/database snapshot, seeds, diffusion samples,
  recycles, and template/search settings;
- baseline mean CA pLDDT, pTM (/ipTM for complexes), and held-out TM-align if a
  structure is available;
- output paths for the model, confidence JSON, logs, and baseline MSA if your
  runner can export it.

If the baseline is already high-confidence, curation is usually low-value. A
well-sampled protein is not the target population for this skill.

## 2. Diagnose the MSA

`scripts/a3m_stats.py` reports depth, unique homologs, coverage, and fragment
burden. Typical failure signatures:

- **Shallow orphan**: very few homologs, most covering a small fraction of the
  query. Mine genomes/transcriptomes.
- **Fragment-heavy MSA**: many short sequences dilute full-length coevolution.
  Prune by coverage or rebalance the alignment.
- **Paralog/partner imbalance**: one subunit is deep while its partner is
  shallow, or look-alike paralogs blur the interface. Pair orthologs explicitly
  before AF3.
- **Reasonable fold, uncertain interface/overall confidence**: add distant
  homologs with a predicted-model Foldseek search.

The list is a diagnosis tool, not a universal rule. More sequences can hurt; a
large MSA is not automatically a better MSA.

## 3. Mining native homologs

### Public genome/proteome

`scripts/fetch_ncbi_protein.py` resolves an NCBI assembly accession to its
protein FASTA. For example:

```bash
python scripts/fetch_ncbi_protein.py \
  --accession GCA_964200555.2 --out work/t1331/mining/dictyota.faa
```

Then search with the target sequence:

```bash
bash scripts/search_proteome.sh \
  work/t1331/query.faa work/t1331/mining/dictyota.faa \
  work/t1331/mining/dictyota.sto --evalue 1e-3 --cpu 8

python scripts/stockholm_to_a3m.py \
  work/t1331/mining/dictyota.sto work/t1331/mining/dictyota.a3m
```

If no hits appear, run a sensitivity check at `1e-2`, `1e-1`, and `1.0` before
assuming the genome lacks homologs. In the T1331 case, the same three hits came
back up to E-value 1.0, so the high-confidence set was kept. Inspect hit
coverage and taxonomy rather than accepting every permissive hit.

Other public resources:

- [Phaeoexplorer](https://phaeoexplorer.sb-roscoff.fr/) distributes brown-algal
  genome archives via its download page.
- NCBI Datasets/E-utilities provide assemblies and sequence records; respect
  NCBI rate limits and use `NCBI_API_KEY` if you have one.

### Public transcriptome shotgun assembly

Genome annotations may omit tissues, isoforms, or divergent lineages. A TSA can
recover additional native homologs. `scripts/ncbi_tsa_to_orfs.py`:

1. resolves the master TSA accession's contig range;
2. fetches contigs in batches from NCBI E-utilities;
3. six-frame translates them;
4. writes ORFs of at least `--min-orf` residues.

```bash
python scripts/ncbi_tsa_to_orfs.py \
  --accession GFKK00000000 \
  --out work/t1331/mining/dundulata_orfs.faa \
  --min-orf 80
```

TSAs can contain tens of thousands of contigs. This is normal; use
`--metadata-only` to inspect the range and `--max-contigs 3` for a smoke test.
Keep the longest ORF per contig or use coverage filtering when six-frame
translation produces overlapping duplicates.

### Selecting native hits

`scripts/merge_a3m.py` keeps the query and base rows, adds hits from one or more
A3Ms, removes duplicate ungapped sequences, and filters by query coverage:

```bash
python scripts/merge_a3m.py \
  --query-fasta work/t1331/query.faa \
  --hits work/t1331/mining/dictyota.a3m \
  --hits work/t1331/mining/dundulata.a3m \
  --min-coverage 0.30 --sort-by-coverage --max-hits 9 \
  --out work/t1331/curated/native9.a3m
```

- `--base` keeps existing base rows; `--query-fasta` starts with a query-only
  A3M.
- A coverage of 0.75 is conservative for full-length orthologs. Lower values
  admit partial domains; keep them only when they add real signal.
- `--max-hits` controls final size and prevents accidental MSA bloat.
- The first row must be the query. The script errors if the A3M was built for a
  different sequence.

In T1331, 3 *Dictyota* proteome hits covered 95-100% of the query. A
*Dictyopteris undulata* TSA search recovered 10 ORF hits; the 6 highest-coverage
unique hits were added for a 9-native-homolog MSA.

## 4. Foldseek expansion

Use the **predicted AF3 model** from a curated seed run. Never use the
experimental structure as the search query.

```bash
python scripts/foldseek_search_api.py \
  --query work/t1331/curated/out/model.cif \
  --out work/t1331/curated/foldseek.json

python scripts/foldseek_hits_to_a3m.py \
  --base-a3m work/t1331/curated/native9.a3m \
  --hits work/t1331/curated/foldseek.json \
  --max-hits 500 --min-score 50 --min-coverage 0.4 \
  --out work/t1331/curated/native9-plus500.a3m
```

The public Foldseek server's `afdb50` and `mgnify_esm30` databases are the
defaults. The helper uses `3diaa` mode, takes the returned pairwise
`qAln`/`dbAln` alignment, and projects target residues onto query coordinates.
Target insertions are omitted. Only sequences are added to the A3M; Foldseek
structures are not supplied as AF3 templates.

The top Foldseek hit from the T1331 predicted model was annotated "Terpene
synthase [viral metagenome]" (score 162, E-value 0.0098), which is a useful
sanity check. An annotation alone is not proof of homology; inspect coverage,
score, and whether added hits improve held-out accuracy.

In T1331:

- 3 native homologs: pLDDT 90.5, pTM 0.89, TM-align 0.957/0.939.
- 9 native homologs: pLDDT 91.4, pTM 0.90, TM-align 0.956/0.947.
- 9 native + 500 Foldseek hits: pLDDT 95.3, pTM 0.92, TM-align 0.946/0.948.

The structural expansion raised confidence but not TM-align. Report both and
do not treat a confidence increase as an accuracy increase.

## 5. Multi-chain notes

For a homomer, each chain can receive the same per-chain MSA if the sequence is
identical. For a heteromer, keep per-chain MSAs separate unless you are
deliberately constructing a paired alignment. Pairing matters when partners
coevolve; do not just fill `pairedMsa` with an unpaired alignment.

If the complex has very different partner alignment depths or a single-gene
precursor that yields interacting pieces, inspect the alignments before
choosing which sequences to keep. This skill's helper scripts operate on one
query/base A3M at a time; a full paired-ortholog workflow needs an additional
curation step.

Large symmetric complexes such as the blog's 17-chain ring use a separate
subcomplex/symmetry-assembly strategy that is outside the basic single-chain
scripts here.

## 6. Stop rules

- Stop after 2-3 controlled MSA variants unless a new hypothesis is clearly
  supported by the diagnosis.
- Do not tune a chain cutoff, score threshold, or hit count to a single
  experimental test set; use held-out targets or report the selection as post
  hoc.
- If adding hits raises pLDDT/pTM but lowers held-out TM, keep the accuracy
  result, not the confidence story.
- If no variant improves the baseline, report the negative result and the
  limits of the search.
