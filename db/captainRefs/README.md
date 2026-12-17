# Captain reference set

Built with aux/buildFamilyRefs.pl on Thu Dec 17 21:16:02 2026.

| File | Contents |
| --- | --- |
| captainRefs_1028.fasta | 1028 full length reference captains (starfish annotate -P) |
| captainRefs_1028.hmm | one profile HMM built from all 1028 reference captains (starfish annotate -p) |
| captainRefs.afa | reference alignment, 1029 sequences x 692 columns, outgroup included |
| captainRefs.newick | reference tree, branch lengths re-optimized with raxml-ng --evaluate |
| captainRefs.model | substitution model for epa-ng, parameters spelled out |
| captainRefs.align.hmm | HMM of the whole alignment, every column a match state; used only to align queries to the reference |
| captainRefs.taxonomy.tsv | gappa taxon file: one familyID per reference, 'no_family' for references in no family |
| captainRefs.outgroup.txt | outgroup sequence(s) |

Inputs: aln1029.afa, tree1029.nwk, fams.tsv, refs1028.faa.
Model: Q.PFAM+FC+I+R10. Final LogLikelihood: -871917.169432
Tools: RAxML-NG v. 2.0.4 released on 28.10.2026 by The Exelixis Lab.; HMMER 3.3.2 (Nov 2020); http://hmmer.org/.
