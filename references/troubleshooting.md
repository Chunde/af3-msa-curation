# Troubleshooting

## Python dependencies

```text
ModuleNotFoundError: No module named 'requests'
ModuleNotFoundError: No module named 'Bio'
ModuleNotFoundError: No module named 'tmtools'
```

Install:

```bash
python -m pip install requests biopython tmtools
```

`fetch_ncbi_protein.py`, `foldseek_search_api.py`, and `ncbi_tsa_to_orfs.py`
need `requests`; TSA translation and structure reading need Biopython; only
`score_tm.py` needs `tmtools`/NumPy.

## `jackhmmer: command not found`

Install HMMER 3.3 or newer and ensure `jackhmmer` is on `PATH`. Check with:

```bash
jackhmmer -h | head
```

`search_proteome.sh` runs one query against one FASTA database. For multiple
proteomes, search each and merge the resulting A3Ms.

## NCBI protein download fails

- Verify the assembly accession with a version (for example
  `GCA_964200555.2`, not just `GCA_964200555`).
- Some assemblies are not annotated. The script falls back from
  `*_protein.faa.gz` to `*_translated_cds.faa.gz`; if neither exists, use an
  annotated version, a GenBank/Phaeoexplorer archive, or a transcriptome.
- Check NCBI access from your network; do not loop aggressively after HTTP
  errors. Use `--list-only` to inspect the resolved URL.

## TSA is slow or huge

TSAs can contain tens of thousands of contigs. Try:

```bash
python scripts/ncbi_tsa_to_orfs.py --accession GFKK00000000 --metadata-only
python scripts/ncbi_tsa_to_orfs.py --accession GFKK00000000 \
  --out temp_orfs.faa --max-contigs 3
```

For the full run, use `--delay 0.34` or slower and optionally set
`NCBI_API_KEY`. Six-frame translation produces overlapping ORFs; keep the
longest ORF per contig or deduplicate by sequence before merging.

## No homologs found

1. Check the query FASTA and search database are nonempty.
2. Run `--evalue 0.01`, then `0.1`, then `1.0` to see if the signal is weak
   rather than absent.
3. Try more genomes or transcriptomes for the same taxon; add a TSA.
4. Inspect hits rather than accepting every permissive hit.
5. If seeded homologs still do not help, report the negative result.

## "The first A3M record does not match the query sequence"

This means an A3M was built against a different query, a different construct,
or has the query row gapped/renumbered. Fix the source alignment; do not force
merge files from different query lengths. The first A3M row must be the exact
gapless query sequence.

## AF3 validation or MSA errors

- Ensure `unpairedMsa` and `pairedMsa` are both set or both unset. For a
  single-chain custom MSA, use a non-empty `unpairedMsa` and `pairedMsa: ""`.
- Do not duplicate the unpaired MSA into both fields as a shortcut.
- If templates should be absent, explicitly set `templates: []`; if you omit
  templates, AF3 may search for templates using the supplied MSA.
- Confirm your runner preserves `unpairedMsa`/`pairedMsa`. Some wrappers only
  forward sequence strings and silently trigger MSA search.
- A3M rows must not contain `*`, whitespace in the sequence, or nonstandard
  characters unsupported by the target runner.

## Foldseek API failures

- Use a predicted model PDB/mmCIF; the helper converts mmCIF to PDB with
  Biopython.
- Public Foldseek has queue limits and can time out; retry once with a longer
  `--timeout`, or run Foldseek locally if permitted.
- Never send confidential sequences or structures to the public API.
- If the JSON schema changes, inspect it and update `foldseek_utils.py`; the
  current parser handles Foldseek's nested `results -> alignments -> [hits]`.

## Accuracy did not improve

This is a legitimate outcome. Check:

- Was the baseline already good?
- Are the added homologs full-length and truly homologous, or noisy fragments?
- Did you compare the same scoring convention and template policy?
- Did pLDDT/pTM rise while held-out TM fell? Report that honestly.
- Did you overfill the MSA or include mis-paired partner sequences?

Do not tune on the experimental target's score and then claim prospective
accuracy. A negative result, with the baseline and failed variants recorded, is
more useful than an unsupported claim.
