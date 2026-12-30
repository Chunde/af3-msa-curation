# AlphaFold 3 custom-MSA input

The official AlphaFold 3 input format is documented in the
[AlphaFold 3 input guide](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md).
This page collects the details relevant to MSA curation.

## Top-level JSON

```json
{
  "name": "target_native9",
  "dialect": "alphafold3",
  "version": 4,
  "modelSeeds": [1],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "M...",
        "unpairedMsa": ">query\\nM...\\n>hit\\nM...\\n",
        "pairedMsa": ""
      }
    }
  ]
}
```

`version: 4` is the current format with textual descriptions; `version: 1-3`
also exist. Use the version supported by your AF3 checkout.

## Protein MSA fields

For protein chains, both `unpairedMsa`/`unpairedMsaPath` and
`pairedMsa`/`pairedMsaPath` are optional pairs:

1. **Both unset/null**: AF3 builds the MSA automatically (recommended default).
2. **`unpairedMsa` non-empty, `pairedMsa` is `""`**: use the custom unpaired
   MSA and no paired MSA. This is the recommended form for a single-chain
   custom MSA.
3. **`pairedMsa` non-empty, `unpairedMsa` is `""`**: not recommended.
4. **Both empty strings `""`**: MSA-free, an empty MSA plus query.
5. **Both custom non-empty A3Ms**: expert use; AF3 consumes the supplied
   alignment(s) rather than building them.

Both fields must be either both set or both unset. Supplying only one raises a
validation error in AF3's data pipeline.

`scripts/make_af3_input.py` emits case 2 by default: `unpairedMsa` is the
curated A3M and `pairedMsa` is `""`. If you have a genuine paired alignment,
pass `--paired-a3m`.

Do not copy the same unpaired A3M into `pairedMsa` just to fill the second
field; use an empty string for a single-chain/unpaired run.

## Templates

- Leave `templates` **omitted** when you want AF3 to search templates using the
  supplied MSA. This is the normal standard-AF3 behavior.
- Set `"templates": []` when you deliberately want no template search.
- The helper exposes `--no-template-search` to emit `templates: []`.

Keep the template policy identical between baseline and curated runs if you
are attributing a change to the MSA. If the target has no usable templates,
consider reporting template-free runs to make the MSA effect cleaner.

If both MSAs and templates are supplied, AF3 skips both MSA and template
searches.

## A3M requirements

An A3M file is FASTA-like:

- first record is the exact target query sequence, gapless and uppercase;
- aligned match columns use uppercase residue letters or `-` for deletions;
- insertions relative to the query use lowercase letters;
- no `*`, spaces, or lower-case-only query rows;
- all rows in one A3M must use the same query coordinates/sequence.

`scripts/make_af3_input.py` checks that the first A3M record matches the query
sequence before writing JSON. `scripts/merge_a3m.py` performs the same check
for each merged file.

## Homomers and heteromers

Every protein chain entry gets its own sequence/MSA fields. For an identical
homomer, the same per-chain MSA can be reused across copies. For a heteromer,
construct each chain's MSA deliberately; if pairing is important, use a true
paired MSA rather than copying unpaired data into `pairedMsa`.

Complexes with very different MSA depths may need pruning/rebalancing of one
chain, or a single-gene precursor strategy, before AF3 sees the complex.

## Running AF3

Standard checkout:

```bash
python /path/to/alphafold3/run_alphafold.py \
  --json_path work/target/af3-input.json \
  --output_dir work/target/out \
  --model_dir /path/to/models \
  --db_dir /path/to/public_databases \
  --num_recycles=10 \
  --num_diffusion_samples=5 \
  --run_data_pipeline=true \
  --run_inference=true
```

If the input already supplies both custom MSAs, the data pipeline skips MSA
search for that chain. Templates may still be searched unless `templates: []`
is set. Some AF3 forks/services drop unknown protein fields; verify the custom
MSA survives your harness's request path.

## Lab/service wrappers

This skill does not require a particular API. If you use an HTTP AF3 service,
inspect its request schema and confirm that `unpairedMsa` and `pairedMsa` are
preserved in the JSON it writes. In the VirtualBioLab AF3 service used during
development, jobs are submitted through its documented local API and the input
JSON's `sequences` objects are passed through; other services may differ.
