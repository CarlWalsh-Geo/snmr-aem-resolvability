# Handover, 2 December 2026

Neil Symington's last day on this project was 2 December 2026. The working
knowledge that is **not recoverable from this repository or its git history**
was written out on that day to a single document in the field archive.

It is not in the repository because several of its sections quote
field-derived numbers — site conductances, bore control, per-sounding results —
and the standing rule for this repository is that no field data and nothing
derived from it goes in. The rule was not relaxed for the handover; the
document went where the field data already lives.

## Where it is

```
field_archive/HANDOVER_20261202.md
```

`field_archive/` is a sibling of the repository checkout on the project machine,
not a path in this repository and not a path anyone else has. Until 6 Dec 2026
this file quoted the maintainer's absolute home path here; it should never have.

`207,722 bytes`, `32,616` words, 38 findings in 7 sections plus a dated
addendum of 4–6 December 2026 at the top, which supersedes the sections it contradicts.
SHA-256 `f4d83ce38aaa0a9dd227fce98a1da5fcb2f001cd8e20e7cbcfff21d3eb6e7490`.

Alongside it in the same folder:

| path | what it is |
|---|---|
| `field_archive/synth_2P_uniform_singlepass_20261204/` | the 4 Dec 2P run: gate artefact, parts, logs, verdict table, page, `SHA256SUMS` |
| `field_archive/UD42/` | the UD42 field input set |
| `field_archive/udf_example/` | the two-site UDF example, with its own `PROVENANCE.md` |

## What is in it

1. **Traps** (10) — defects that produced a wrong answer that looked right.
   None is visible by reading the code. The air-layer trap, the SkyTEM ramp
   on-time, the inert AEM noise seed, the unseeded trans-D chains, one-rung
   gate nodes, `--col` not selecting the inputs, the fieldrun smoke-mode
   verdict flip, field pages misdescribing their sources, the swapped test
   labels, the duplicated parameter surface.
2. **Results that need their caveat** (7) — DOI, integrals-not-thresholds,
   the Stage 4 coverage audit, the SMR kernel's conductivity sensitivity, the
   noiseless records, what the dead time lets SNMR see, and the measured
   Stage 2 run-to-run spread.
3. **The method** (5) — the Section 3 workflow, the Stage-4 gate, why Occam
   alone cannot do detection, the two solvers, the field uniform gate.
4. **Results of record** (2) — the M-tier headline numbers, and what has and
   has not been run.
5. **Field campaigns** (5) — East Kimberley, the Upper Darling Floodplain,
   OK18_42, the paired report, the bores with public control.
6. **Repository and process** (6) — field data in the public history, the
   carl/multisystem merge, the October review, git identity, the MCMC limits
   of the workstation.
7. **Conventions** (3) — propagate posterior samples and never percentiles,
   key documents, project context.

Retractions were left in place rather than tidied away. The paragraphs where a
claim was walked back are the most useful ones in the document, and a reader
who does not see them will make the same claim again.

## Read the first page before touching a band edge

The document opens with a finding from 1–2 December 2026 that post-dates the
figures: nine gate nodes were priced on one λ² rung of four, eight of them
flip from REJECT to admissible when re-solved on the full ladder, and the
paper's upper band edges are consequently **too low on all four columns**. The
code fix is in this repository; the figures and the draft are not updated.
