# Worked example: T1331 brown-algal terpene synthase

T1331 is the flagship difficult target in the
[Antigravity blog](https://antigravity.google/blog/gemini-extends-protein-structure-prediction/):
a 281-residue brown-algal terpene synthase 5AT whose standard AF3 prediction is
low-confidence.

This directory contains:

- [query.faa](query.faa): target sequence from the
  [CASP17 T1331 target page](https://predictioncenter.org/casp17/target.cgi?id=60&view=regular).
- [native9.a3m](native9.a3m): a curated A3M with the query and 9 native
  brown-algal homologs.
- [results.csv](results.csv): the measured fold/confidence comparison.

The experimental structure was used **only for scoring** after prediction. It
was not used to construct, filter, or rank the MSA. The reference structure is
the public [CASP17 T1331 structure](https://predictioncenter.org/casp17/TARGETS_PDB/T1331.pdb).

## How the MSA was built

1. **Native *Dictyota* proteins**: downloaded the protein annotation for NCBI
   assembly `GCA_964200555.2` (`PHAEDdicM_V1.2`, 20,595 proteins) and searched
   with `jackhmmer` at E-value `1e-3`. Three unique full-length homologs
   covered 95-100% of the query.
2. **Native *Dictyopteris* ORFs**: downloaded the public TSA
   `GFKK00000000` (57,917 contigs), six-frame translated them, kept ORFs of at
   least 80 amino acids, and searched with `jackhmmer`. Six highest-coverage
   unique hits from six contigs were added.
3. The final A3M has 10 rows: query + 9 native homologs. Partial and noisy
   fragments were deliberately not included in the 9-homolog seed MSA.
4. Using the improved predicted AF3 model, a Foldseek search against `afdb50`
   and `mgnify_esm30` was also run. The top 500 unique sequence hits were added
   for a 510-row A3M. Foldseek structures were not supplied as AF3 templates.

## Measured result

The table uses C-alpha TM-align against the two experimental chains
(`tmtools`, same method for every row). CASP's own scorer can give different
absolute values; use one scorer consistently.

| Run | MSA rows | Mean CA pLDDT | pTM | TM-align vs exp. A | TM-align vs exp. B |
|---|---:|---:|---:|---:|---:|
| Standard AF3 baseline | full search | 39.3 | 0.21 | 0.467 | 0.449 |
| Query + 3 *Dictyota* homologs | 4 | 90.5 | 0.89 | 0.957 | 0.939 |
| Query + 9 native homologs | 10 | 91.4 | 0.90 | 0.956 | 0.947 |
| Query + 9 native + 500 Foldseek hits | 510 | 95.3 | 0.92 | 0.946 | 0.948 |

The native-only MSA produced the best TM-align; the Foldseek expansion raised
confidence further but did not improve TM-align. This illustrates why the skill
asks for both confidence and held-out accuracy.

The 9-native-homolog run was also reproduced with the official single-chain
custom-MSA convention (`unpairedMsa` = A3M, `pairedMsa: ""`): pLDDT 91.4, pTM
0.90, TM-align 0.956/0.947.

## Run it with the skill helpers

```bash
python scripts/make_af3_input.py \
  --fasta examples/t1331/query.faa \
  --a3m examples/t1331/native9.a3m \
  --name t1331-native9 \
  --seed 1 \
  --out work/t1331-native9.json
```

Then run the generated JSON with your local AlphaFold 3 checkout. The output
should use the same seeds, diffusion samples, recycles, and template policy as
your baseline comparison.

## Sources and caveats

- [NCBI assembly GCA_964200555.2](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/964/200/555/GCA_964200555.2_PHAEDdicM_V1.2/)
- [NCBI TSA GFKK00000000](https://www.ncbi.nlm.nih.gov/nuccore/GFKK00000000)
- [CASP17 T1331](https://predictioncenter.org/casp17/target.cgi?id=60&view=regular)
- [Google Antigravity CASP17 report](https://antigravity.google/blog/gemini-extends-protein-structure-prediction/)
- [Foldseek public API](https://search.foldseek.com/)

This is one target and one reproduced pipeline. It is not a benchmark-wide
claim, and the A3M is provided for reproducibility under the repository's MIT
license; public sequences and AlphaFold 3 outputs retain any upstream terms.
