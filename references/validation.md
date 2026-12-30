# Validation and reporting

## Separate confidence from accuracy

- **pLDDT**: per-residue model confidence (0-100). Mean CA pLDDT is useful for
  screening but is not a ground-truth accuracy measure.
- **pTM**: predicted TM-score for the whole model. It is not an experimental
  TM-score.
- **ipTM**: interface confidence for complexes; compare only under the same
  complex composition and settings.
- **Held-out TM-align/RMSD**: compare the predicted coordinates with an
  experimental or otherwise independent reference that was not used for MSA
  construction or model selection.

Report both confidence and held-out accuracy when available. In the T1331 case,
the Foldseek expansion raised pLDDT to 95.3 and pTM to 0.92 while TM-align
stayed around 0.95; the confidence gain was not an accuracy gain.

## TM-align protocol

`scripts/score_tm.py`:

- reads PDB or mmCIF with Biopython;
- extracts C-alpha coordinates and residue letters;
- runs `tmtools.tm_align`;
- reports `tm_model` (normalized by model length), `tm_reference`
  (normalized by reference length), aligned RMSD, and mean CA pLDDT.

TM-score implementations and residue matching can differ. For example, our
TM-align gave 0.443 for the official T1331 CASP baseline while CASP's own table
reported 0.4012. Use one consistent scorer for all comparisons in a report and
state it explicitly.

For multimers, inspect the per-chain-pair table. A single "best chain" number
does not validate quaternary geometry. For a homomer with experimental monomer
coordinates, a per-chain comparison is a fold check, not a whole-assembly
validation.

## Leakage checks

Before reporting a gain, verify:

1. the experimental structure was not used in the MSA, Foldseek query,
   template selection, or hyperparameter selection;
2. Foldseek was queried with the *predicted* model, not the reference;
3. template database dates precede the target's experimental release if using
   templates;
4. baseline and curated runs use the same seeds, samples, recycles, hardware
   precision, and template policy;
5. if you tried many variants, report the number of variants and avoid
   presenting a post-hoc best-only result as pre-registered.

The T1331 reproduction used the released CASP structure only after prediction
for scoring. The 9 native homologs came from public *Dictyota* proteins and
*Dictyopteris* TSA ORFs; the Foldseek search queried the predicted AF3 model.

## Look at sample spread

Five diffusion samples can vary, especially at the N/C termini or in flexible
loops. Report the top/ranking sample and, where useful, the range over samples.
In T1331, the 3-native-homolog MSA gave TM-align 0.942-0.960 against chain A
over five samples, while the Foldseek-500 variant gave 0.949-0.951. The
baseline-to-curated jump was much larger than sample-to-sample variation.

## Minimum report template

```text
Target:
Sequence / construct:
AF3 version + database/model snapshot:
Baseline:
  MSA source:
  pLDDT / pTM / ipTM:
  held-out TM-align / RMSD:
  seeds, samples, recycles, template policy:
Curated:
  native hits (source, count, coverage filter):
  Foldseek hits (predicted model, database, score/coverage filters):
  final MSA rows:
  pLDDT / pTM / ipTM:
  held-out TM-align / RMSD:
  same seeds/samples/recycles/template policy: yes/no
Leakage check:
Limitations:
Artifacts (MSA, input JSON, model, logs):
```

## Claims

One target is a case study, not a benchmark result. Do not write "the method
improves AF3 accuracy by X" from a single target. A defensible statement is:
"On target T, curation changed held-out TM-align from A to B and mean pLDDT from
C to D under these fixed settings; this is a single-target result."
