# Legacy YR reference files

These files were used by `starfish annotate` and by the HMM-based family
classification step of the step-by-step tutorial up to v1.2.0.

| File | What it was |
| --- | --- |
| YRsuperfams.p1-512.hmm | 14 profile HMMs of YR superfamilies, used to validate metaeuk gene predictions and to call element families from the best hit |
| YRsuperfamRefs.faa | 1222 YR amino acid sequences used as metaeuk queries |

They were replaced in v2.0 by `db/captainRefs/`, built from a reference set of
1028 captains and a phylogeny of captain diversity. `starfish annotate` now uses
`db/captainRefs/captainRefs_1028.hmm` and `db/captainRefs/captainRefs_1028.fasta`,
and families are called by phylogenetic placement with `starfish family` rather than by the
best HMM hit.

They are kept here for reproducing older analyses and are not scheduled for
removal.
