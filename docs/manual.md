# Introduction

This manual describes important details and considerations for each command in the ```starfish``` workflow. Additional utility scripts in the ```aux/``` directory are not explained here but rather have in-built manuals. 

TIP: If you set up ```starfish```'s command auto-completion, you can use the tab key to auto-complete commands and quickly access the ```-h``` option, which brings up a concise help menu.

## Some useful definitions 

| Term | Description |
|:---|:---|
|captain| a tyrosine recombinase (tyr/YR) belonging to the *Starship* superfamily of fungal DNA transposons|
|unaffiliated captain| a captain not associated with a cargo-carrying mobile element|
|cargo| all sequence within a *Starship* excluding the captain|
|*Starship*| a mobile genetic element that consists of a captain YR at the 5' end and some length of cargo sequence downstream from the captain. Typically bounded by direct repeats and occasionally by terminal inverted repeats| 
|neighbourhood| a group of 1 or more genes located within some arbitrary distance of each other in a genome. Output by ```starfish sketch```|
|empty/insertion site| a site that is missing an element in one genome but contains an element in at least 1 other genome. Can either be 'clean', in the case where the site consists of the known target site of the element, or messy, where no target site is identifiable. Messy sites are typically much longer than clean sites|
|homologous genomic region| a region within one genome that is homologous with at least 1 other region in another genome. In the case of ```starfish dereplicate```, homology between regions is determined through a user-defined threshold of conserved gene orthogroups|
|fragment| a gene neighbourhood containing some number of *Starship* associated genes|

```starfish``` predicts the beginning and end coordinates of elements using three types of boundaries, listed here in decreasing order of confidence:

| Boundary | Description |
|:---|:---|
|flank| Determined by aligning the flanking sequence of an element with the flanking sequence of an empty target site. Indicates that candidate direct repeats corresponding to the target site could be found at the 5' and 3' ends of the element. Typically indicative of a clean insertion site. Output by ```starfish flank```, which was retired in v1.2.0 because its boundary calls were unreliable. Elements annotated with earlier versions may still carry this boundary type, and ```starfish summarize --flank``` still reads its output|
|insert| Determined by aligning the flanking sequence of an element with the flanking sequence of an empty target site. Indicates that while an empty site was found, no direct repeats could be annotated. Typically indicative of a messy insertion site. Output by ```starfish insert```|
|extend| Determined by aligning a known element to the sequence downstream of an unaffiliated captain. Output by ```starfish extend```, which was retired in v2.0.1. Elements annotated with earlier versions may still carry this boundary type|

## *Starship* classification framework

*Starships* are currently classified into phylogenetic families that are named after the first element in that family to be described [Gluck-Thaler and Vogan 2024](https://academic.oup.com/nar/article/52/10/5496/7660083). Membership to a family is determined by placing a captain on the reference captain phylogeny (see ```starfish family```). Family IDs in the reference set end in "Family" (e.g., ```CephalusFamily```, or ```UndescribedFamily12``` for families without a described type element), so that they read unambiguously at the start of combined IDs such as ```CephalusFamily-sf0001```. The labels ```unassigned``` and ```no_family``` are statuses, not families, and carry no suffix. Each family is further subdivided into "subfamilies": lineages of elements within a family that share at least 80% nucleotide identity over at least 80% of the longer sequence of either the first 1000 bp downstream of the 5' terminus, the first 1000 bp of the captain nucleotide sequence or the sequence between the 5' terminus and the captain start codon (see ```starfish subfamily```). Subfamilies replace the element "naves" ("navis", singular) used in starfish v1, which were based on orthology relationships between captain YRs. Elements from the same subfamily typically have the same target site, although may carry different cargo. It is therefore useful to further group *Starships* into cargotypes based on pairwise similarities between their cargo sequences (see ```starfish cargotype``` and ```starfish group```). This lets you distinguish between elements piloted by closely related captains but that carry different cargo.

The families of the reference captains are listed in ```db/captainRefs/captainRefs.taxonomy.tsv```.

## Formatting requirements

All genomes in your analysis must have a unique genomeID. All headers in assembly and protein FASTA files, as well as gene names in GFF3 files MUST be formatted as follows: 
```
<genomeID><separator><uniqueIdentifier>
```
This is generically referred to as a featureID or gene name. Gene names in GFF3 files must be stored in the attributes column as:
```
<nameField><geneName>
```
Most commands have options to specify a character for ```separator``` as well as a string for the ```nameField```. Do not use ```:```, ```;```, or ```|``` as the separator character, and make sure it is not present in either genomeID or featureID, with the exception of files output by ```starfish annotate```. If providing GFF3 files, only features whose type matches ```--targetFeat``` (```mRNA``` by default) will be parsed and all others will be ignored. Although not recommended, it is possible for ```separator``` to appear in the ```uniqueIdentifier``` field (e.g., aspfla1_scaffold_1)

## BED file format

```starfish``` makes extensive use of BED files, which are formatted as follows:

| Column | Content |
|:---|:---|
|1|contigID|
|2|start coordinate|
|3|end coordinate|
|4|featureID|
|5|tagID|
|6|strand|
|7|neighbourhoodID/elementID|
|8|attributes with ```;``` delimited fields|

# Running the whole workflow

## ```launch```
```
usage: starfish launch [args]

run the whole starfish workflow with one command.
every step can also be run on its own with the other starfish commands.

Required:
-a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA.
-x, --prefix      STR    prefix for naming all output files.
-o, --outdir      DIR    output directory. made if it does not exist. to continue
                         an interrupted run, use the same directory again.

Required, with defaults:
-T, --threads     INT    number of threads, and max number of genomes, gene sets
                         and figures to process at the same time.
                         (default: 2)
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)

Optional:
-g, --gff         FILE   2 column tsv: genomeID, path to GFF.
                         (genomes can be missing; they are still searched for
                         elements, but are left out of region finding)
-O, --orthologs   FILE   MCL-formatted group file of all genes in all genomes.
                         (if missing, no regions are searched for)
-r, --repeats     FILE   2 column tsv: genomeID, path to repeat GFF.
                         (genomes can be missing)
-A, --ann         FILE   3 column tsv: geneID, fieldID, annotation.
                         (genomes can be missing)
-c, --control     FILE   control file with the gene sets to annotate and the
                         parameters of each step.
                         (default: use the values printed by --template)
--restart         STR    restart from this step, and remove the output of this
                         step and all steps after it. either
                         'metaeuk', 'prepare', 'annotate', 'sketch', 'insert',
                         'summarize', 'family', 'subfamily', 'cargotype',
                         'dereplicate', 'pair-viz', 'genome-viz' or 'locus-viz'.
--template               print a control file with all default values and exit.
-h, --help               print more details and exit.
```

This command executes all commands of the main workflow in order, using the same commands that are described in the rest of this manual. It is optional: every step can also be run on its own, as shown in the [step-by-step tutorial](tutorial.md), with the same results. Running the steps yourself is the better choice if you want to inspect or edit intermediate results, use a command in a way that is not part of the main workflow, or spread the work over several computers. All commands executed by ```starfish launch``` are printed to ```starfish.commands.sh``` in the output directory, so you can also use it as a starting point for your own script.

```
starfish launch -a ome2assembly.txt -g ome2gff.txt -O gene2og.mcl -x myPrefix -o launchOut/ -T 12
```

### Input

```--assembly``` is the only required input file. Make sure all files follow the [formatting requirements](#formatting-requirements). ```starfish launch``` checks all input files and the control file before it starts any work, and prints a warning about anything that is incomplete:

| Input | What happens if it is not provided | What happens if some genomes are missing from it |
|:---|:---|:---|
|```--gff```| elements are found using newly predicted genes only, and no regions are searched for | these genomes are searched for captains and elements, but are left out of region finding |
|```--orthologs```| ```starfish dereplicate``` is skipped, so no regions are found | these genomes are left out of region finding |
|```--repeats```| repeats are not masked by ```starfish cargotype``` or considered by ```starfish dereplicate``` | repeats of these genomes are not masked or considered |
|```--ann```| genes in elements are not labelled with functional annotations | genes of these genomes are not labelled |

### Control file

All parameters are set in a control file. Print one with all default values, and a comment that explains each of them, with:

```
starfish launch --template > starfish.control.txt
```

The file has one ```[section]``` per command, and uses the same names as the switches of that command. Switches that are removed from the file keep their default value, so this is a complete control file:

```
[insert]
pid = 80            # everything after a # is ignored
hsp = 750

[dereplicate]
flanking = 3

[genome-viz]
run = yes
```

Typos in section names, switch names and values are all reported at once, before any work starts. Input files, output files and threads are not part of the control file, because ```starfish launch``` sets them for each command. The following optional input files of individual commands are therefore not available, and you will have to run these commands yourself if you need them: ```--taxonomy``` and ```--scaffolds``` of ```starfish insert```, and another reference set for ```starfish family```.

The ```[genes]``` section lists the gene sets to annotate, with a tag, a profile HMM file and a FASTA file of protein sequences on each line. All gene sets shipped with ```starfish``` are used by default. Only genes of the ```tyr``` gene set are used to find captains and elements; genes of all other sets are labels in the output. A gene that is found with more than one gene set is labelled with the one that is listed first. Remove lines to save time, for example to search for tyrs only:

```
[genes]
tyr   db/captainRefs/captainRefs_1028.hmm   db/captainRefs/captainRefs_1028.fasta
```

The ```[filterOG]``` section sets which orthogroups are given to ```starfish dereplicate```. By default, orthogroups found in a single genome (```absent = n-2```, where n is the number of genomes in ```--orthologs```) or with more than 8 copies in any genome (```copies = 8```) are removed.

Alignments between elements and their insertion sites (```[pair-viz]```) and alignments of all genotypes in each region (```[locus-viz]```) are drawn by default, and can be turned off with ```run = no```. Figures of each genome (```[genome-viz]```) are not, but can be turned on with ```run = yes```. ```[locus-viz]``` needs ```R``` with the ```gggenomes``` and ```svglite``` packages. It takes about 2 minutes for the 6 regions in the example data with 4 threads, so consider turning it off if you expect many regions.

### Threads and memory

```--threads``` is the total number of threads to use. ```metaeuk``` searches of all genomes and gene sets share one queue, and up to ```--threads``` of them are executed at the same time with one thread each. Figures are drawn side by side in the same way, and all other commands are given ```--threads``` if they have that option. Each ```metaeuk``` search needs ~1 GB of memory with the gene sets shipped with ```starfish```, so make sure that at least ~1 GB is available per thread. ```starfish family``` needs ~4 GB.

### Continuing and repeating a run

If a run is interrupted, execute the same command again and it will continue from the step where it stopped. Finished steps, and finished searches and figures within a step, are skipped. If the input or a parameter of a finished step has changed, ```starfish launch``` stops, tells you what has changed and which step to restart from, and leaves all existing results as they are. To repeat that step and all steps after it with the new parameters, add for example:

```
--restart insert
```

This removes the previous output of these steps. Use another ```--outdir``` if you want to keep it.

If a command fails, the run stops and the name of the log file is printed. Finding nothing is not an error: if, for example, no elements are found, the run finishes with the results obtained so far. A figure that can't be drawn does not stop the run either, but is reported at the end.

### Output

| Output | Content |
|:---|:---|
|```starfish.control.used.txt```| all parameters that were used, including default values. Can be used as a control file |
|```starfish.commands.sh```| all commands that were executed, in order |
|```<prefix>.consolidated.gff```| all existing and newly predicted genes |
|```geneFinder/```| newly predicted genes of each gene set, and tyr neighbourhoods |
|```elementFinder/```| element boundaries, sequences and classifications. ```<prefix>.elements.ann.feat``` has the metadata of all elements |
|```regionFinder/```| genomic regions and their genotypes |
|```pairViz/```, ```genomeViz/```, ```locusViz/```| figures |
|```logs/```| everything that was printed by each step |

# Gene Finder module

## ```annotate```
```
usage: starfish annotate [args]

de novo HMM-validated gene annotation with metaeuk.

Required:
-a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA.
-p, --profile     FILE   profile HMM file.
                         (can contain multiple)
-P, --proteins    FILE   FASTA file of query amino acid sequences.
-x, --prefix      STR    prefix for naming all output files.
-i, --idtag       STR    string used as prefix for predicted gene featureIDs.
-o, --outdir      DIR    output directory.

Required, with defaults:
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)
-t, --tempdir     DIR    directory for writing temporary files.
                         (default: --outdir)
-T, --threads     INT    number of threads to use for parallel processes.
                         (default: 6)
--metaeukopts     STR    options to pass to metaeuk easy-predict.
                         (default: see manual)
--hmmsearchopts   STR    options to pass to hmmsearch.
                         (default: '--max -E 0.001')
--minOverlap      FLT    minimum fraction of the shorter gene that must overlap
                         to use the name of an existing gene.
                         (default: 0.5)

Optional:
-g, --gff         FILE   2 column tsv: genome code, path to GFF.
--noCheck                skip format checking.
-f, --force              force all steps, instead of skipping if output already exists.
-h, --help               print more details and exit.
```

This command facilitates de novo annotating assemblies for genes of interest using the ```metaeuk easy-predict``` workflow. It will first annotate assemblies for protein coding sequences with similarity to the provided amino acid sequences. Then, it will validate the newly predicted sequences using the provided profile HMMs using ```hmmsearch```, and will retain only those sequences with a match. HMM validation is recommended to decrease the probability of false positives.

The default ```--metaeukopts``` are ```-v 3 -s 7.5 -e 0.0001 --max-intron 2000 --max-seqs 300 --metaeuk-eval 0.001 --exhaustive-search 1 --metaeuk-tcov 0.25 --allow-deletion 1 --protein 1 --disk-space-limit 100G --compressed 1```. Any value given to this switch replaces all of them.

NB: do NOT run this command for different genes using the same output directory. Unique output directories should be used for each gene if annotating multiple genes! Failure to do so will result in unexpected errors. 

If a GFF3 file is provided, the coordinates of all the new sequences will be compared against existing gene annotations using ```bedtools```. A new gene overlaps with an existing gene if both are on the same strand and the overlap covers at least ```--minOverlap``` of the shorter gene. If overlap is found, the existing gene name will be lifted over and will replace the metaeuk-assigned name. If multiple existing genes overlap with a newly predicted gene, the name of the existing gene with the largest overlap is used. If multiple newly predicted genes are assigned to the same existing gene, only the longest predicted sequence is kept, and a warning lists the ones that were left out.

The coordinates and sequences output by this command are always the newly predicted ones, even if the name comes from an existing gene. Use ```starfish consolidate``` to combine them with the existing annotations.

Otherwise, all newly predicted genes will be named as follows:
```
<genomeID><separator><idtag><count>
```
where 'idtag' is specified by -i and 'count' is an analysis specific on-the-fly assignment. 

The results from multiple ```annotate``` analyses are often combined with each other. Make sure that each analysis was run with a unique 'idtag' to avoid duplicated gene names.

## ```consolidate```
```
usage: starfish consolidate [args]

combine new and existing gene annotations.
genes in both files keep their existing coordinates and sequences.

Required:
-o, --outdir      DIR    output directory.

Required, with defaults:
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)

At least one pair of old and new files:
-g, --oldGff      FILE   GFF file of existing feature coordinates.
-G, --newGff      FILE   GFF file of new coordinates output by starfish annotate.
-p, --oldProtein  FILE   FASTA file of existing AA sequences.
                         (matching -g)
-P, --newProtein  FILE   FASTA file of new AA sequences output by starfish annotate.
                         (matching -G)
-a, --oldAnn      FILE   3 column tsv: sequenceID (matching -g), fieldID, ann.
-A, --newAnn      FILE   3 column tsv: sequenceID (matching -G), fieldID, ann.

Optional:
--noCheck                skip format checking.
-h, --help               print more details and exit.
```

This command integrates newly predicted gene annotations and amino acid sequences into existing GFF3, FASTA, and annotation tsv files. Genes are matched by name, so the new files should come from a ```starfish annotate``` analysis where the existing GFF3 files were provided to ```--gff```, which gives new genes the name of the existing gene that they overlap with. Old genes that overlap with new genes will keep their original names, sequences and coordinates. If consolidating annotation tsv files, the new annotations will be added to the old annotations instead of replacing them. 

Old genes that don't overlap with any new genes will retain their information, as will new genes that don't overlap with any old genes. Consolidated GFF3, FASTA, and annotation tsv files will be printed to a new file with the prefix of the new file and the additional suffix ```.consolidated.``` The consolidated GFF3 file will only contain features of the type specified by ```--targetFeat```.

Annotation tsv files can have multiple entries per gene. Genes with multiple entries will have all annotations concatenated into a single string with ```,``` as a separator in the consolidated output file.

## ```sketch```
```
usage: starfish sketch [args]

identify genomic neighborhoods containing genes of interest.

Required:
-q, --queries     FILE   2 column tsv: geneID of interest, tag.
-g, --gff         FILE   2 column tsv: genomeID, path to GFF.
-m, --merge       INT    max distance to merge query genes, in bp.
-i, --idtag       STR    prefix for naming neighborhoods.
-x, --prefix      STR    prefix for naming output files.
-o, --outdir      DIR    output directory.

Required, with defaults:
-f, --flanking    INT    size of flanking region to extract, ≤ -m, in bp.
                         (default: 0)
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF3 attribute field where gene features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)

Optional:
-r, --rules       FILE   tag-based rules for identifying regions of interest.
-a, --annotation  FILE   3 column tsv: sequenceID, fieldID, annotation.
--noCheck                skip format checking.
-h, --help               print more details and exit.
```

This command identifies genomic neighbourhoods containing query genes of interest. Query genes within ```--merge``` distance are first grouped into the same neighbourhood. Singleton genes are assigned to their own neighbourhood. Then, the up- and downstream ```--flanking``` regions of each neighbourhood are extracted, and neighbourhoods within ```--merge``` distance of each other are combined. 

Outputs a list of mutually exclusive genomic neighbourhoods that contain the query genes of interest separated by at least ```--merge``` distance from each other. Genes flanking a neighbourhood will sometimes be printed even if ```--flanking == 0``` when their coordinates overlap with a query gene at the neighbourhood boundary.

To help identify neighbourhoods of interest, tags specified in the ```--rules``` file are used to print out a list of neighbourhoodIDs that contain genes annotated with the specified tags. Tags correspond to those in the tag column of the output BED file. Each rule should consist of a string of comma-separated tags, and each line in ```--rules``` should contain 1 rule.

# Element Finder and Classifier module

## ```insert```
```
usage: starfish insert [args]

predict element boundaries and insertion sites. 
 
Required:
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.
-d, --database      PATH   BLAST database containing all assemblies in --assembly.
-b, --bed           FILE   BED file with coordinates of candidate captains.
                           (output by starfish sketch)
-i, --idtag         STR    string used for candidate captains in tag col of --bed.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
-s, --separator     STR    character separating genomeID from featureID.
                           (default: '_')
-T, --threads       INT    number of genomes to process at the same time, with 1
                           thread each. extra threads are split among genomes.
                           (default: 2)
--upstream          I-I    bp range to search upstream of candidate captains.
                           (default: 0-8000)
--downstream        I-I    bp range to search downstream of hits to upstreams.
                           (default: 0-5000)
--length            I-I    min-max insertion length.
                           (default: 6000-800000)
--pid               INT    min perc identity of alignments in blastn and nucmer.
                           (default: 90)
--hsp               INT    min alignment length for blastn and nucmer.
                           (in bp; default: 1000)
--insertcov         FLT    max perc coverage of an insert in an empty contig.
                           (default: 0.25)
--updowncov         FLT   max perc coverage of an up- to a downstream region.
                           (default: 0.25)
--blastopts         STR    options to pass to blastn.
                           (default: '-task dc-megablast -evalue 0.0001
                           -max_target_seqs 1000000')
--nucmeropts        STR    options to pass to nucmer.
                           (default: '--mum')
--deltafilteropts   STR    options to pass to delta-filter.
                           (default: '-m -l <--hsp> -i <--pid>')
Optional:  
--scaffolds         FILE   2 column tsv: ref contigID, query contigID. 
                           limits alignments between contigs that are known to be 
                           homologous. useful for decreasing false positive rate 
                           if contigs have been previously mapped to each other 
                           e.g. with RagTag. WARNING: only the contigs listed in 
                           this file will be considered valid comparisons for a 
                           given ref-query
-t, --taxonomy      FILE   3 column tsv: genome code, taxID to include in 
                           alignments, taxID to exclude from alignments.
                           (or '.' instead of taxID if not required)
-h, --help                 print more details and exit.
```

This command predicts the boundaries of mobile elements based on pairwise alignments between the flanking regions of the element and candidate empty sites. First, the upstream region of each candidate captain is used to query each provided assembly using ```blastn```. Then, the downstream region of each resulting hit is extracted and used to query the sequence downstream of the original candidate captain. Boundaries are then determined for each set of alignments that pass the filters. As input, it is highly recommended to provide a file to ```--bed``` that contains only the coordinates of candidate captain genes (e.g., tyrs). 

For each possible alignment between two different genomes for a given element, the single longest ```blastn``` alignment is chosen and all others ignored. This may not always be the best way to identify a homologous pairwise alignment, especially between more divergent genomes. This feature may be improved in future releases, e.g., by chaining together alignments within a certain distance of each other and identifying the longest of such alignment neighborhoods. 

To reduce the risk of false positives, several filtering steps are implemented:
1. Any pair of boundaries whose length falls outside the range of ```--length``` is removed
2. Any alignment with less than ```--pid``` percent identity and ```--hsp``` alignment length is ignored
3. Any pair of boundaries whose upstream and downstream flanking sequences align over at least ```--updowncov``` of their length is removed. Helps avoid false boundaries identified when the same TE flanking a captain. 
4. Any pair of boundaries whose sequence aligns over at least ```--insertcov``` of its length to the contig containing a candidate insertion site is removed. Helps avoid recovering element fragments instead of actual elements. 

Several hardcoded values within the command script are used to flag possible false positives in the outputted .stats file based on the expected minimum and maximum length of the direct repeats, the maximum length of an empty site, the minimum and maximum lengths of predicted elements, and the maximum distance between the captain start codon and the 5' end of the element (a warning is printed when the captain lies more than 3000 bp from the 5' end). You should never have to edit these, but if you want to, they are located at the top of the command script. 

Genomes are processed at the same time, starting with the genomes that have the most candidate captains, e.g., ```-T 12``` works on the captains of 12 genomes at once. All genomes share a single copy of the assemblies in memory. The output of each genome is printed when it is done; until then, it can be followed in ```checkpoints/<prefix>.<genomeID>.insert.log```. If the searches for a genome fail, the other genomes are still completed, and the command then stops with an error and lists the genomes that failed. With ```-T 1```, the captains of all genomes are processed together. The number of threads does not change the results.

To process many genomes, run a single command with more threads instead of splitting the BED file into one run per genome. A run that is only given the captains of one genome can't ignore the regions upstream of captains in other genomes, and may report them as false secondary insertion sites.

Checkpoint files are periodically printed out to help restart interrupted analyses. Each genome has its own checkpoint files, so to continue an interrupted analysis, run the same command again. Analyses that were started with ```-T 1``` or with starfish v2.0.1 or earlier continue with all genomes processed together. If you change ANY filtering parameters, you should remove any existing checkpoint files and restart the analysis. 

The outputted BED file may contain multiple candidate 'insert' boundary features for a given element that will be compared against each other in ```summarize```. Boundaries associated with putatively 'clean' target sites will have the sequence of the target site printed in their attributes column. 

## ```summarize```
```
usage: starfish summarize [args]

pick element boundaries, identify overlaps, and name sites.

Required:
-a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA.
-b, --bed         FILE   BED file with feature coordinates of mobile elements.
-x, --prefix      STR    prefix for naming all output files.
-o, --outdir      DIR    output directory.

Required, with defaults:
-s, --separator   STR    the character separating genomeID from featureID.
                         (default: '_')

Optional:
-S, --stats       FILE   insert.stats file.
                         (output by starfish insert)
-f, --flank       FILE   singleDR.stats file.
                         (output by starfish flank)
-g, --gff         FILE   2 column tsv: genome code, path to GFF.
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)
-A, --ann         FILE   3 column tsv: sequenceID, fieldID, annotation.
                         (for ann field in --bed)
-t, --tag         FILE   2 column tsv: sequenceID, tag.
                         (for tag field in --bed)
-h, --help               print more details and exit.
```

This command summarizes and consolidates the output of the Element Finder and Classifier module. It identifies all candidate Starship elements from ```--bed``` that have predicted boundary features, will choose the boundary feature that is closest to the captain \(if multiple boundary features are present\), will identify any elements that are nested or overlap each other by at least 1 bp, will print all elements to a new BED file, and will then print out their nucleic acid sequence. Relevant metadata, such as DRs and TIRs associated with each named element will be printed out to a summary file. Any features that are not assigned to an element \(e.g., unaffiliated candidate captains\) will not be printed out. Genes part of nested or overlapping elements will be assigned multiple elementIDs. Element regions are populated with gene features parsed from ```--gff```. For reproducibility, this command will also assign names to all insertion sites as follows ```<genomeID><SEP><count>``` and will print out a new ```.named.stats``` file with these names.

## ```family```
```
usage: starfish family [args]

assign captains to families by phylogenetic placement on a reference tree.

Required:
-q, --query       FILE   FASTA file of captain amino acid sequences.
                         (not needed with --reclassify)
-x, --prefix      STR    prefix for naming all output files.
-o, --outdir      DIR    output directory.

Required, with defaults:
-r, --refdir      DIR    directory with the captain reference set.
                         (default: <starfish>/db/captainRefs)
-t, --taxonomy    FILE   2 column tsv: reference captainID, familyID. Overrides
                         the reference set's own taxonomy file, so that captains
                         can be re-called under updated family names without
                         editing the reference set.
-l, --minLWR      FLT    minimum likelihood weight needed to call a family.
                         (default: 0.9)
-c, --minCov      FLT    minimum fraction of reference alignment columns a
                         query must cover to be placed. (default: 0.2)
-s, --support     INT    bootstrap replicates used to score each assignment.
                         0 turns the bootstrap off. (default: 100)
-T, --threads     INT    number of threads to use for parallel processes.
                         (default: 6)

Required, if --reclassify:
-j, --jplace      FILE   <prefix>.jplace file of a previous run.
-p, --placementData FILE
                         <prefix>.placementData.tsv file of that same run.
                         Carries over each query's alignment coverage and
                         bootstrap replicates. If omitted, neither is reported.

Optional:
--noFamilyLabel   STR    label the reference set uses for captains in no family.
                         (default: no_family)
--reclassify             skip alignment and placement and re-call families from
                         the placements in --jplace, using the taxonomy in
                         --taxonomy or --refdir. Does not need --query.
--graft                  also write <prefix>.placed.newick, the reference tree
                         with queries grafted onto their best placements.
--graftEach              also write <prefix>.placedTrees/, one tree per query,
                         each holding the reference tree and that query alone.
                         Writes one file of roughly the reference tree's size
                         per query, so expect several hundred MB for thousands
                         of queries.
-f, --force              force all steps, instead of skipping if output already exists.
-h, --help               print more details and exit.
```

This command assigns each query captain to a *Starship* family by placing it on the reference captain phylogeny shipped with starfish, rather than by similarity to a profile HMM. Queries are added to the reference alignment with ```mafft```, placed on the reference tree with ```epa-ng```, and each placement is assigned a family with ```gappa examine assign```.

A family is called when the likelihood weight of the placements within that family reaches ```--minLWR```, and the query's status is then 'assigned'. Otherwise the status records why no family was called: 'no_family' if the query instead places among reference captains that belong to no family, 'outgroup' if it places on the outgroup, 'fragment' if it covers less than ```--minCov``` of the reference alignment and so was never placed, 'ambiguous' if its weight is spread across more than one family, and 'failed' if the query passed the coverage floor but no placement came back for it. A placement is made against the reference tree and does not depend on the family labels, so family names can be changed without placing anything again: ```--reclassify``` re-calls every captain from a previous run's placements under the taxonomy given to ```--taxonomy```, in seconds rather than minutes. It is a switch rather than a file, and expects that run's two output files under their own options: ```--jplace``` for the placements, and ```--placementData``` for ```<prefix>.placementData.tsv```, which holds the alignment coverage and the bootstrap replicates' edges so that both columns survive; the bootstrap is re-scored under the new labels rather than re-run. ```--jplace``` is required, ```--placementData``` is not: without it a reclassify run still works, but reports no coverage and no bootstrap.

Every query that is not assigned is written as ```unassigned``` in the .family.txt file, the same label ```starfish subfamily``` uses for an element with no family; the status and the evidence behind each call, including the two best families and their weights, are in the accompanying .family.tsv file.

By default each assignment is also scored with 100 bootstrap replicates of the reference alignment columns. This is the slowest part of the command and scales with the number of replicates rather than the number of queries, so ```--support 0``` turns it off. Branch support values from the reference tree are reported as well, but are better read as context than used as a filter.

## ```subfamily```
```
usage: starfish subfamily [args]

group elements into subfamilies by similarity between their 5' terminal regions.

Required:
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
                           (output by starfish summarize)
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.
-f, --family        FILE   2 column tsv: elementID or captainID, familyID.
                           (e.g., the .family.txt file output by starfish family)
-r, --region        STR    part of the 5' terminal region to compare,
                           either 'downstream', 'captain' or 'spacer'.
                           'downstream': the first --length bp downstream of
                           the 5' terminus, i.e., the first --length bp inside
                           the element.
                           'captain': the first --length bp of the captain
                           coding region, starting at its start codon. genomic
                           DNA is used, so introns are included. the only
                           option for captains with no element boundaries.
                           'spacer': all sequence between the 5' terminus and
                           the captain start codon.
                           all regions are oriented 5' to 3' with respect to
                           the captain, so that elements on either strand are
                           directly comparable. one region per run.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
--length            INT    length in bp of the region to compare.
                           (default: 1000; ignored if --region spacer)
--minlength         INT    min length in bp of a 'spacer' region to compare.
                           (default: 100)
--minid             FLT    min identity of an individual alignment for it to
                           count towards the coverage of a pair. alignments
                           below this identity are ignored entirely.
                           (default: 0.8)
-T, --threads       INT    number of threads.
                           (default: 1)

Required, with defaults, for grouping elements:
-i, --idtag         STR    string used as a prefix to name subfamilies.
                           (default: sf)
-m, --method        STR    clustering method, either 'average' or 'mcl'.
                           (default: average)
--linkpid           INT    min percent identity for a pair to be linked. has
                           no effect if below --minid.
                           (default: 80)
--linkcov           FLT    min coverage of the longer sequence of a pair for
                           the pair to be linked [0-1].
                           (default: 0.8)
-S, --support       FLT    min fraction of linked pairs between two groups for
                           them to be merged, if --method average (0-1].
                           (default: 0.5)
-I, --infl          FLT    inflation parameter, if --method mcl.
                           (default: 1.5)

Optional:
--feat              FILE   .feat file.
                           (output by starfish summarize; adds element length
                           and boundary type to the nodes file)
-t, --tempdir       DIR    directory for writing temporary files.
                           (default: --outdir)
-h, --help                 print more details and exit.
```

Subfamilies are lineages of elements within a family that share at least 80% nucleotide identity over at least 80% of the longer sequence of either the first 1000 bp downstream of the 5' terminus, the first 1000 bp of the captain nucleotide sequence or the sequence between the 5' terminus and the captain start codon. This command measures pairwise nucleotide identity and coverage between elements of the same family, and then groups elements into subfamilies by running [```starfish group```](#group) on those measurements. Subfamilies delimited this way are groups that satisfy the 80:80 criterion; they are not constrained to be monophyletic on the captain phylogeny, and should not be described as such.

The ```--region``` options are three homologous stretches of the 5' terminal region, any of which may be used to delimit subfamilies:

- ```downstream```: the first ```--length``` bp downstream of the 5' terminus, i.e., the first ```--length``` bp inside the element, starting at the element boundary that lies upstream of the captain. Elements shorter than ```--length``` bp are not compared.
- ```captain```: the first ```--length``` bp of the captain coding region, starting at its start codon. Genomic DNA is used, so any introns are included. Captains shorter than ```--length``` bp are not compared. This is the only option available for captains that have no element boundaries.
- ```spacer```: all DNA between the 5' terminus and the base before the captain start codon. Its length varies per element; spacers shorter than ```--minlength``` bp are not compared.

All regions are oriented 5' to 3' with respect to the captain, so elements on either strand are directly comparable. One region is compared per run.

Elements are only ever compared with other elements of the same family. All elements with a captain are reported in the ```.elements.tsv``` file, including those that were not compared, so that no element is silently dropped: elements with no entry in ```--family``` are labeled 'unassigned'; elements whose region could not be retrieved are labeled 'failed', with the reason.

Alignments are calculated with ```blastn```. Any individual alignment below ```--minid``` is discarded, so that divergent stretches cannot be stitched together into an apparently well covered pair. For each pair, the highest scoring set of non-overlapping alignments on a single strand is retained from those that remain, and identity and coverage are calculated across that set. Pairwise measurements are written to a ```.pairs.tsv``` file, which reports the identity and the coverage of both sequences for every pair of elements in the same family, including pairs with no alignment. By default, a pair is linked if at least 80% of the longer of the two sequences is covered (```--linkcov```) at 80% identity (```--linkpid```), i.e., the 80:80 criterion. Alignments below ```--minid``` were already discarded by then, so to link more diverged pairs, lower both ```--minid``` and ```--linkpid```. Every element is also compared with itself, so an element with no similarity to any other element is still grouped, as a subfamily of its own.

The subfamily of each element is written to a 2 column .tsv file named after the grouping options, e.g., ```macpha6.subfamily.downstream.S0.5.tsv```, with the family and subfamily combined into a single ID such as ```CephalusFamily-sf0001```. This file can be used directly as the ```--group``` file of ```starfish cargotype```. Elements that could not be compared are listed as ```unassigned```, and are ignored by ```starfish cargotype```. See [```starfish group```](#group) for how elements are grouped and for the other files this command writes.

## ```cargotype```
```
usage: starfish cargotype [args]

group full length elements into cargotypes by similarity between their cargo.

Required:
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
                           (output by starfish summarize)
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.
-g, --group         FILE   2 column tsv: elementID or captainID, groupID.
                           (e.g., the .tsv file output by starfish subfamily)
                           only elements in the same group are compared, and
                           'unassigned' elements are ignored.
                           use subfamilyIDs to compare elements within
                           subfamilies (recommended), or familyIDs to compare
                           elements within families.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
--minlength         INT    min length in bp of an element to compare.
                           (default: 6000)
--minid             FLT    min identity of a local alignment for it to count
                           towards identity and coverage.
                           (default: 0.8)
--hsp               INT    min length in bp of a local alignment for it to
                           count towards identity and coverage.
                           (default: 100)
--minrepeat         INT    min length of repeats to parse from --repeats.
                           (default: 250)
--minunmasked       FLT    min fraction of a cargo that must be left unmasked
                           for that element to be compared.
                           (default: 0.5)
--nucmeropts        STR    options to pass to nucmer.
                           (default: '--maxmatch --minmatch 15 --mincluster 40
                           --breaklen 500')
-T, --threads       INT    number of threads.
                           (default: 1)

Required, with defaults, for grouping elements:
-i, --idtag         STR    string used as a prefix to name cargotypes.
                           (default: ct)
-m, --method        STR    clustering method, either 'average' or 'mcl'.
                           (default: average)
--linkpid           INT    min percent identity for a pair to be linked. has
                           no effect if below --minid.
                           (default: 80)
--linkcov           FLT    min coverage of the longer sequence of a pair for
                           the pair to be linked [0-1].
                           (default: 0.8)
-S, --support       FLT    min fraction of linked pairs between two groups for
                           them to be merged, if --method average (0-1].
                           (default: 0.5)
-I, --infl          FLT    inflation parameter, if --method mcl.
                           (default: 1.5)
--happid            INT    min percent identity for two elements to be
                           haplotypes of each other.
                           (default: 98)
--hapcov            FLT    min coverage of both sequences for two elements to
                           be haplotypes of each other [0-1].
                           (default: 0.98)

Optional:
--nohap                    do not collapse haplotypes before grouping.
--feat              FILE   .feat file.
                           (output by starfish summarize; adds element length
                           and boundary type to the nodes file)
-r, --repeats       FILE   2 column tsv: genome code, path to repeat GFF.
                           (repeats will be masked before aligning cargo)
-t, --tempdir       DIR    directory for writing temporary files.
                           (default: --outdir)
-h, --help                 print more details and exit.
```

Cargotypes are groups of full length elements within a subfamily that share extensive and meaningful similarity across their entire cargo region: elements of the same cargotype share >= 80% nucleotide identity across local alignments totalling >= 80% coverage of the longer of their two cargos. Cargotypes replace the k-mer based element haplotypes of starfish v1 (```starfish sim --mode element```); the term haplotype now only describes near identical copies of the same element, which are collapsed before grouping. This command measures pairwise nucleotide identity and coverage between the cargo of elements in the same group, and then groups elements into cargotypes by running [```starfish group```](#group) on those measurements.

The cargo of an element is all DNA between the captain stop codon and the 3' terminus of the element, oriented 5' to 3' with respect to the captain so that elements on either strand are directly comparable. The 3' terminus is not trimmed. Only full length elements, i.e., elements with boundaries beyond their captain and at least ```--minlength``` bp long, are compared.

Elements are only ever compared with other elements of the same group, as given by ```--group```, e.g., the .tsv file output by ```starfish subfamily```. Elements labeled ```unassigned``` in that file are ignored. Providing subfamilyIDs (recommended) compares elements within subfamilies; providing familyIDs compares elements within families. All elements with a captain are reported in the ```.elements.tsv``` file, including those that were not compared, so that no element is silently dropped: elements whose cargo could not be compared are labeled 'failed', with the reason (e.g., 'no_group', 'no_element_boundaries', 'element_shorter_than_minlength', 'cargo_mostly_masked').

**Nested elements.** Any element whose coordinates lie entirely within the cargo of another element is masked with Ns in that element's cargo, and masked bases are excluded from both its cargo length and its coverage. An element that carries a nested element is therefore compared on its own cargo only, and will be placed in the same cargotype as an otherwise identical element that lacks the nested element. Nested elements are compared separately, as elements in their own right. The IDs of the nested elements in each element's cargo and the number of masked bases are reported in the ```.elements.tsv``` file, so that elements of the same cargotype that differ by a nested insertion can still be told apart.

**Repeats and transposable elements.** Smaller repeats and transposable elements inflate the similarity between the cargo of two elements that otherwise have nothing in common, and an element that has picked up extra repeat copies looks less similar to its twin than it is. Supply ```--repeats```, a 2 column tsv of genome code and path to a repeat GFF (the same file ```starfish dereplicate``` takes), and every annotated repeat of at least ```--minrepeat``` bp that overlaps a cargo is masked with Ns exactly as a nested element is, and is likewise excluded from both cargo length and coverage. Every feature line of the GFF is used regardless of its type, and only contigs that carry an element are read. The ```.elements.tsv``` file reports ```maskedLength``` alongside ```nestedMaskedLength``` and ```repeatMaskedLength```, so the two causes can be told apart; ```maskedLength``` counts every N in the cargo, so it also includes assembly gaps and can exceed the other two added together.

Masking is per element, so the repeat annotation should be as complete for one genome as for another. If a repeat is annotated in one element and missed in its partner, the masked copy cannot align, and the partner loses that stretch from its coverage even though its own sequence is intact. Symmetric annotation costs nothing: when both copies are masked, both numerator and denominator shrink together and the pair's coverage is unchanged.

Masking too hard is its own hazard: coverage measured on the small unmasked remainder of a cargo that is mostly repeat is unreliable, and can place two elements in the same cargotype on the strength of a few shared genes. An element whose unmasked cargo falls below ```--minunmasked``` (default 0.5) of its cargo length is therefore not compared, and is reported as 'failed' with reason 'cargo_mostly_masked'. Use ```--minunmasked 0``` to compare them anyway. ```starfish subfamily``` deliberately has no equivalent option: its regions are the termini, which are themselves repeat-like and are frequently annotated as repeats, so masking them would remove the very signal that subfamilies are defined on.

All cargo sequences of a group are aligned against each other with ```nucmer``` (by default ```--maxmatch --minmatch 15 --mincluster 40 --breaklen 500```, so that identical or repeated cargo is not missed and diverged stretches are still seeded), keeping local alignments of at least ```--minid``` identity and ```--hsp``` bp. Coverage is the fraction of each cargo's unmasked bases covered by the union of those alignments, so a stretch of cargo that matches more than one place in the other element counts once, and only once. Identity is taken per base: each covered base takes the identity of the best alignment covering it, and the mean is weighted across the covered bases of both elements. Alignments on both strands are considered, so an inverted stretch of cargo still counts. Pairwise measurements are written to a ```.pairs.tsv``` file, for every pair of elements in the same group, including pairs with no alignment. A pair is linked only if at least 80% of the longer of the two cargos is covered (```--linkcov```) at 80% identity (```--linkpid```), so that a short cargo contained within a long one does not link to it. Every element is also compared with itself, so an element with no similarity to any other element is still grouped, as a cargotype of its own.

The cargotype of each element is written to a 2 column .tsv file named after the grouping options, e.g., ```macpha6.cargotype.S0.5.tsv```, with an ID such as ```CephalusFamily-sf0001-ct0001```. Elements that could not be compared are listed with the ID they have in ```--group```, e.g., ```CephalusFamily-sf0001```. This file can be used directly as input to ```starfish dereplicate --element``` and ```starfish cargo --group```.

# Region Finder module

## ```dereplicate```
```
usage: starfish dereplicate [args]

situate element, site, and frag region genotypes in genomic regions using flanking orthologs.

Required:
-e, --element       FILE   2 column tsv: elementID, groupID.
                           (e.g., the .tsv file output by starfish cargotype)
-t, --tagged        FILE   BED or GFF file of genes commonly found in elements
                           but not currently associated with any elements.
                           (e.g., non-captain tyrs)
-F, --feat          FILE   elements.feat file.
                           (output by starfish summarize)
-S, --stats         FILE   named.stats file.
                           (output by starfish summarize)
-O, --orthologs     FILE   MCL-formatted group file of all genes in all genomes.
-g, --gff           FILE   2 column tsv: genomeID, path to GFF.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
-s, --separator     STR    character separating genomeID from featureID.
                           (default: '_')
-n, --nameField     STR    GFF attribute field where features are named.
                           (default: 'Name=')
--targetFeat        STR    feature to parse from GFF file
                           (default: mRNA)
-f, --flanking      INT    number of flanking OGs up- and downstream of
                           neighborhoods for determining region homology.
                           (default: 6)
-M, --mismatching   INT    max number of OG mismatches when grouping into regions.
                           (default: 1)
-d, --distance      INT    max length of up- and downstream sequence to search for
                           flanking OGs.
                           (in bp; default: 600000)
--emptyconstant     FLT    multiplier controlling max length of empty region genotypes
                           at a region with respect to ref element.
                           (default: 2.0)
--fragconstant      FLT    multiplier controlling max length of fragmented
                           region genotypes at a region with respect to ref element.
                           (default: 2.0)
--minrepeat         INT    min length of repeats to parse from --repeats.
                           (default: 250)
--mergecount        FLT    min fraction of region genotypes that must overlap between
                           2 regions to merge them.
                           (default: 0.5)
--mergelength       FLT    min fraction of bp overlap between two region genotypes to
                           consider them overlapping.
                           (default: 0.25)

Optional:
--repeats           FILE   2 column tsv: genome code, path to repeat GFF.
                           (repeats will be ignored when comparing flanks)
--maxfrag                  consider any empty region genotype with at least 
                           1 element-associated OG as fragmented.
--reverse                  parse flanking OGs starting from the ends of the up
                           and downstream regions instead of from the element
                           boundaries.
--restrict                 do not use element-associated OGs for determining
                           region homology.
-h, --help                 print more details and exit.
```

This command enables the comparative analysis of elements, fragmented elements, and insertion sites across multiple individuals by grouping region genotypes into homologous genomic regions. 

First, the nearest ```--flanking``` gene ortholog groups within ```--distance``` bp of each element's upstream and downstream boundaries are retrieved and sequentially compared against each other. Ortholog groups present in a greater number of individuals will be prioritized. Similar sets of upstream and downstream orthologs are then grouped into homologous genomic regions, allowing for up to ```--mismatching``` missing or mismatching ortholog groups. The set of examined genes and ortholog groups can be further filtered by providing a ```--repeats``` file \(in which case any gene that overlaps with a repeat will be ignored\) and\/or by using the --restrict option \(ignores any ortholog group that is present at least once in an element\). 

Each region is then used to search for other regions containing similar sets of gene ortholog groups. These new regions are labeled as either empty region genotypes, if the ortholog groups are all adjacent to each other, or fragmented region genotypes, if exactly one gap no longer than \(```--fragconstant``` * the longest element length\) separates the sets of upstream and downstream ortholog groups. Note that because only genes assigned to ortholog groups in the ```--orthologs``` file are examined, two ortholog groups may be considered adjacent even though intervening genes may exists between them. As a sanity check, the maximum allowed adjacency distance between two ortholog groups for a given region is \(```--emptyconstant``` * the longest element length\). To try and ensure that empty region genotypes do not represent fragmented elements, any empty region genotype containing at least 1 gene present in --tagged will be considered a fragmented region genotype. Using the ```--maxfrag``` option will add any ortholog group present at least once in an element to ```--tagged```. 

To ensure some level of mutual exclusivity between regions, all region genotypes from all regions are compared against each other to identify overlapping region genotypes, where region genotypes are considered overlapping if at least ```--mergelength``` fraction of at least one region genotype's bp coordinates overlap with the other. Regions are then merged together if at least ```--mergecount``` fraction of region genotypes within at least 1 region are overlapping. 

Predicted insertion sites from the ```--stats``` file are cross-referenced against the list of empty and fragmented region genotypes and labeled as 'validated' if they overlap. A single reference element per homologous region will be chosen for each element family present in that region, prioritizing elements with flank boundaries and validated insertion sites. If a BED file with unaffiliated captain genes tagged as 'tyr' in the 5th field is provided, the coordinates of these genes will specifically be linked to particular fragmented region genotypes because these region genotypes may represent an unannotated or fragmented element. 

Note that only genomes with genes present in ```--orthologs``` can be analyzed with this command. For best practices, ```--orthologs``` should be a file of low-copy number orthologs and it is recommended that users experiment with different ```--orthologs``` files and different ```--flanking``` and ```--mismatching``` values to ensure consistency across different parameter settings. 

# Auxiliary commands

## ```sim```
```
usage: starfish sim [args]

calculate k-mer similarity between captains.
 
Required:
-m, --mode          STR    what features to compare. only 'cap' is supported:
                           'element' was removed in v2.0, compare element
                           cargo with starfish cargotype instead.
-t, --type          STR    sequence type to compare, either 'nucl' or 'prot'.
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, if --type nucl:
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.

Required, if --type prot:
-p, --protein       FILE   2 column tsv: genomeID, path to protein FASTA.

Required, with defaults:
--kmer              STR    k-mer size for sourmash.
                           (default: 510 if 'nucl', 17 if 'prot')
--scaled            STR    scaled parameter for sourmash.
                           (default: 100 if 'nucl', 20 if 'prot')

Optional:
-d, --dereplicated  FILE   dereplicated.txt file.
                           (output by starfish dereplicate)
-g, --group         FILE   MCL-formatted group file with elementIDs.
-r, --restrict      FILE   file where each row contains tab-separated regionIDs.
-h, --help                 print more details and exit.
```

As of v2.0, ```sim``` is no longer listed in ```starfish```'s usage, because captains are now classified with ```starfish family``` and ```starfish subfamily```; it still runs when called directly. This command facilitates pairwise k-mer comparisons between captain sequences using ```sourmash noabund```. Comparisons can either be based on nucleotide or predicted amino acid sequences. ```--mode element```, which compared whole elements by k-mers to define haplotypes, was removed in v2.0: use ```starfish cargotype``` to compare the cargo of elements instead. All possible comparisons will be printed out, even those with 0% similarity. Providing a ```--restrict``` file will restrict comparisons to only those regionIDs listed together on the same line

## ```structurefilter```
```
usage: starfish structurefilter [args]

filter candidate proteins by structural similarity to a reference structure.

Required:
-q, --query         FILE   FASTA file of candidate amino acid sequences.
-r, --reference     FILE   reference protein structure, in .cif or .pdb format.
-d, --database      DIR    directory with the ProstT5 model weights.
                           (see --download for how to get them)
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
-e, --maxevalue     FLT    max e-value of the alignment to the reference for a
                           query to pass.
                           (default: 1e-13)
-b, --minbits       INT    min bitscore of that alignment for a query to pass.
                           (default: 650)
--minlength         INT    min length in aa of a query to screen. shorter
                           queries are skipped, not failed.
                           (default: 100)
--alntype           INT    alignment alphabet: 0 for 3Di alone, 2 for 3Di and
                           amino acid combined.
                           (default: 0)
-T, --threads       INT    number of threads.
                           (default: 1)

Optional:
--download                 print instructions for downloading the ProstT5
                           model weights and exit.
--noselfcheck              skip the positive control (see -h).
-t, --tempdir       DIR    directory for writing temporary files.
                           (default: --outdir)
-h, --help                 print more details and exit.
```

This command filters a set of candidate proteins by how closely they resemble the fold of a reference protein structure, without predicting a structure for any of them. The [ProstT5](https://github.com/mheinzinger/ProstT5) protein language model translates each query amino acid sequence directly into the 3Di structural alphabet, and ```foldseek``` aligns those predicted 3Di sequences against the 3Di sequence of the structure provided to ```--reference```. Queries that align well enough are written to a FASTA file that can be passed straight to another command, e.g., ```starfish family -q <prefix>.structurefilter.faa```.

Nothing about this command is specific to captains or to *Starships*: any reference structure and any set of candidate proteins will do. Only the default thresholds are *Starship* flavoured, and they are options.

A database built from predicted 3Di sequences holds no coordinates, so TM-score, LDDT and foldseek's ```--alignment-type 1``` are not available, and the scores reported are the bitscore and e-value of the 3Di alignment. ```--alntype 2``` scores the amino acid alphabet alongside the structural one, which is useful when the reference is a close homolog of the queries, but on a distant reference that part of the score is the first to disappear.

```foldseek``` is not installed with starfish, because its dependencies conflict with those of other tools starfish uses. Install it in a conda environment of its own and add that environment to the end of your PATH:
```
conda create -n foldseek -c conda-forge -c bioconda foldseek=10.941cd33
export PATH=$PATH:$(conda info --base)/envs/foldseek/bin
```

The ProstT5 model weights are 2.25 GiB and are not shipped with starfish. They are downloaded once, with foldseek itself, and the directory holding them is passed to ```--database```:
```
foldseek databases ProstT5 /path/to/prostt5 /path/to/tmp
```
```starfish structurefilter --download``` prints the same instructions.

Prediction is the expensive step, at about 0.03 seconds per residue on 4 cores, so a 900 aa protein takes roughly 25 seconds and 1,000 of them take about 7 hours. Peak memory is 3 GB no matter how many sequences are predicted at once, and no GPU is needed. The predicted 3Di database is kept as ```<prefix>.structurefilter.3didb*``` so that re-running at different thresholds costs seconds instead of hours. Queries are predicted in full at any length: although ProstT5 was trained on sequences truncated to 512 aa, no truncation was observed up to 1,444 aa, and the length of each predicted 3Di sequence is checked against the length of its query anyway.

Several checks are run before the expensive step, because a run that is wrong is otherwise only discovered hours later: foldseek must be in ```PATH```; ```--database``` must hold a model file of plausible size, which catches an interrupted download; ```--reference``` must yield at least one chain with a 3Di sequence; and ```--query``` must hold amino acid sequences with unique IDs. Unless ```--noselfcheck``` is given, the amino acid sequence of the reference itself is predicted from scratch and searched against the reference structure, and must clear both thresholds. That positive control costs one prediction and catches a corrupt model file, which would otherwise return a page of plausible looking failures.

The defaults were calibrated against the AlphaFold model of the Hephaestus captain of *Paecilomyces variotii* MT022027.1, with 137 reference captains as positives (one representative per named family, plus all 41 captains in no family) and 101 non-captains as negatives, using 3Di alone:

| query group | n | bitscore, median (range) | best e-value |
| --- | --- | --- | --- |
| family representative captains | 96 | 1198 (822 - 1898) | 5.3e-39 |
| captains in no family | 41 | 1115 (773 - 1453) | 1.8e-32 |
| CryptonF-1_RhMu outgroup | 1 | 579 | 1.1e-11 |
| other tyrosine recombinases (Pfam PF00589) | 60 | 192 (13 - 321) | 9.9e-07 |
| non-recombinase fungal proteins | 40 | 54 (-232 - 175) | 1.5e-03 |

The lowest scoring captain reached 773 bits at an e-value of 3.1e-15 and the highest scoring non-captain 579 bits at 1.1e-11, with nothing in between, so the defaults of ```--minbits 650``` and ```--maxevalue 1e-13``` sit in an empty gap. A query must clear both. Note that a bitscore grows with the length of the alignable region, so a bitscore floor calibrated against this 896 residue reference does not transfer to a much shorter one; the e-value floor travels better. An equivalent search of the same queries in amino acid space found a hit for only 55 of the 137 captains, at scores within the range of the negatives, so it is the predicted structure, and not the sequence, that separates them.

Every query is reported in the ```.tsv``` file with its status ('passed', 'failed' or 'skipped'), the reason it did not pass, and the scores of its best alignment, whether it passed or not. A run in which the best failure sits just below the threshold is therefore easy to spot, and is worth a look by hand.

## ```group```
```
usage: starfish group [args]

regroup elements into subfamilies or cargotypes.

Required:
-s, --sim         FILE   pairwise tsv with a groupID column.
                         (.pairs.tsv output by starfish subfamily or cargotype)
-i, --idtag       STR    string used as a prefix to name groups.
-o, --outdir      DIR    output directory.

Required, with defaults:
-m, --method      STR    clustering method, either 'average' or 'mcl'.
                         (default: average)
-p, --linkpid     INT    min percent identity for a pair to be linked.
                         (default: 80)
-c, --linkcov     FLT    min coverage of the longer sequence of a pair for
                         the pair to be linked [0-1].
                         (default: 0.8)
-S, --support     FLT    min fraction of linked pairs between two groups for
                         them to be merged, if --method average (0-1].
                         (default: 0.5)

Required, with defaults, if --method mcl:
-I, --infl        FLT    inflation parameter.
                         (default: 1.5)
-T, --threads     INT    number of threads.
                         (default: 1)

Required, with defaults, if --sim is output by starfish cargotype:
--happid          INT    min percent identity for two elements to be
                         haplotypes of each other.
                         (default: 98)
--hapcov          FLT    min coverage of both sequences for two elements to
                         be haplotypes of each other [0-1].
                         (default: 0.98)

Optional:
--nohap                  do not collapse haplotypes before grouping.
-e, --elements    FILE   .elements.tsv file.
                         (output by starfish subfamily or cargotype; adds
                         elements that could not be compared to the .tsv file)
-f, --feat        FILE   .feat file.
                         (output by starfish summarize; adds element length
                         and boundary type to the nodes file)
-h, --help               print more details and exit.
```

```starfish subfamily``` and ```starfish cargotype``` run this command automatically. Run it yourself to group elements again with other thresholds, without repeating any alignments, e.g.:

```
starfish group -s elementFinder/macpha6.cargotype.pairs.tsv -e elementFinder/macpha6.cargotype.elements.tsv -i ct -S 0.75 -o elementFinder/
```

Elements are grouped into subfamilies or cargotypes using the ```.pairs.tsv``` file written by either command. A pair of elements is linked if its identity is at least ```--linkpid``` and at least ```--linkcov``` of the longer of its two sequences is covered; the defaults are the 80:80 criterion for both subfamilies and cargotypes. Every pair of elements within a groupID must be present in the ```.pairs.tsv``` file, including pairs with no alignment, so that a missing pair is never mistaken for a pair that failed; the run stops with an error if any pair is missing.

Elements are only ever grouped with elements of the same groupID, so subfamilies are formed within families, and cargotypes within subfamilies. Group numbering restarts within each groupID, so the .tsv file combines the groupID and the group name into a single unique ID, e.g., ```CephalusFamily-sf0001-ct0001```. If ```--elements``` is provided, elements that could not be compared are listed in the same file, under the groupID they were given for cargotypes, or as ```unassigned``` for subfamilies.

Groups are numbered from largest to smallest within each groupID, counting elements rather than haplotypes. Groups of the same size are ordered by their first element ID, so names are reproducible across runs on the same input. Numbering describes one run over one set of elements: adding or removing elements can change group sizes, and so can change which group gets which number.

By default, groups are formed by average linkage: each element starts in a group of its own, and the two groups with the highest fraction of linked pairs between them are merged, as long as that fraction is at least ```--support```. Ties are broken by mean similarity, then by group size, then by element name, so the same input always gives the same groups. Average linkage tolerates the odd pair that fails to link inside an otherwise well connected group, while two groups joined by a single element that links to both are kept apart. ```--support 1``` requires every pair of elements in a group to be linked. Alternatively, ```--method mcl``` clusters linked pairs with ```mcl```, weighted by identity x coverage.

Haplotypes are near identical copies of the same element. When grouping cargotypes, elements that share at least ```--happid``` identity across at least ```--hapcov``` of both sequences are first collapsed into a single haplotype, represented by its longest element, so that lineages sampled many times over do not outweigh lineages sampled once. All members of a haplotype are placed in the same cargotype, and haplotypes are listed in the ```.haplotypes.txt``` file. Use ```--nohap``` to turn this off. Haplotypes are not collapsed when grouping subfamilies.

Each run writes quality control files that make edge cases visible. The ```.group_qc.tsv``` file reports, for each group, the fraction of its pairs that are linked, the min and median identity and coverage of its pairs, the number of non-transitive triplets (A linked to B and B linked to C, but A not linked to C), and the number of bridge elements, whose removal would split the group's links into pieces. The ```.element_qc.tsv``` file reports, for each element, the fraction of its own group it is linked to, the other group it is most linked to, and flags elements that are 'weak' (linked to less than ```--support``` of its own group), 'ambiguous' (linked to another group almost as well as to its own), 'bridge' elements, and 'singleton's. Output files are named after ```--sim``` (without .pairs.tsv), followed by ```S<support>``` for average linkage or ```I<infl>``` for mcl, e.g., ```macpha6.cargotype.S0.5.tsv```.

## ```extend```

This command was retired in v2.0.1. Element boundaries are predicted with ```starfish insert```. ```main/extend``` is kept in the repository in case it is brought back.

## ```coverage```
```
usage: starfish coverage [args]

map short reads to a reference element library.

Required:
-m, --mode        STR    read library type, either 'paired' or 'single'.
-r, --reads       FILE   2 or 3-column tsv: sampleID, read fastq1, read fastq2 if
                         --mode paired
-l, --lib         FILE   nucleotide fasta file of full length reference element(s).
                         Reads are mapped to each element separately, so a read
                         similar to several elements counts towards each of them.
-x, --prefix      STR    prefix for naming all output files.
-o, --outdir      DIR    output directory.

Required, with defaults:
-d, --mindepth    INT    minimum read depth to consider a position as covered
                         (default: 5)
-a, --aligner     STR    alignment software to use, 'minimap2' or 'strobealign'
                         (default: strobealign)
-B, --batch_size  INT    number of elements to map to in parallel.
                         (default: 10)
-T, --threads     INT    number of threads to use for alignment and samtools jobs,
                         split evenly across the --batch_size processes.
                         (default: 1)
--minimapopts     STR    options to pass to minimap2
                         (default: '-ax sr')
--strobeopts      STR    options to pass to strobealign
                         (default: '-N 0 -U')
--filter          FLAG   filter BAM files before coverage calculation
                         (default: off)
--mapq            INT    minimum mapping quality for filtered reads
                         (default: 10)
--flags           STR    SAM flags to filter with --filter, comma-separated:
                         F<INT> excludes and f<INT> requires reads with that flag
                         (default: 'F4,F256')

Optional:
-c, --clean              remove all intermediate mapping files
-h, --help               print more details and exit.
```

This command calculates how much of each element in a reference library is covered by short reads, which is useful for finding elements in genomes that have reads but no assembly. Reads from each sample in ```--reads``` are mapped to each element in ```--lib``` with either ```strobealign``` or ```minimap2```, and read depth is calculated at each position with ```bedtools genomecov```.

Reads are mapped to each element separately, so a read similar to several elements counts towards each of them, and run time grows with the number of elements. Mappings can be filtered by mapping quality and SAM flags before coverage is calculated by providing ```--filter```, along with ```--mapq``` and ```--flags```.

One ```.cov``` file is written per sample, formatted as follows:

| Column | Content |
|:---|:---|
|1|sampleID|
|2|elementID|
|3|element length|
|4|fraction of the element covered by at least ```--mindepth``` reads|
|5|average depth: the summed depth of positions covered by at least ```--mindepth``` reads, divided by element length|

If the ```.cov``` file of a sample already exists, that sample is skipped, so remove it before running the command again with different parameters.

## ```augment```
```
usage: starfish augment [args]

de novo gene annotation with metaeuk and a profile database.

Required:
-m, --mode        STR    either 'region' or 'contig'
-d, --db          FILE   mmseqs2 profile database of interest.
-a, --assembly    FILE   2 column tsv with: genomeID, path to assembly FASTA.
-x, --prefix      STR    prefix for naming all output files.
-i, --idtag       STR    string used as prefix for predicted gene featureIDs.
-o, --outdir      DIR    output directory.

Required, if --mode region:
-F, --annField    STR    fieldID in --bed ann column to add new ann to.
-b, --bed         FILE   BED file with neighborhoods or mobile elements.
                         (output by starfish sketch or summarize)

Required, with defaults:
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA)
-T, --threads     INT    number of threads to use for parallel processes.
                         (default: 6)                         
--metaeukopts     STR    options to pass to metaeuk easy-predict.
                         (default: see manual)

Optional, if --mode contig:
--bygenome               annotate all contigs from the same genome at once
--allcontigs             annotate all contigs at once

Optional:
--mappings        FILE   2 column tsv: database entry, annotation.
                         (entries must be found in --db)
--noCheck                skip format checking.
-f, --force              force all steps even if output already exists.
-h, --help               print more details and exit.
```

This command facilitates annotating genomic regions of interest \(e.g., elements, neighbourhoods) with the ```metaeuk easy-predict``` workflow and a ```mmseqs2``` profile database of interest. The coordinates of all new sequences will be compared against existing gene annotations in the ```--bed``` tile using bedtools, such that existing annotationIDs will be given priority and any new overlapping annotations will be ignored. Otherwise, if a new gene does not overlap at all with an old gene, the new genes will be assigned a *de novo* identifier on the fly: ```<genomeID><separator><idtag><count>```.

The default ```--metaeukopts``` are ```-v 3 --start-sens 1 --sens-steps 3 -s 7 -e 1 --max-intron 1000 --max-seqs 300 --metaeuk-eval 0.0001 --exhaustive-search 1 --metaeuk-tcov 0.50 --allow-deletion 1 --protein 1 --disk-space-limit 100G --remove-tmp-files 1 --compressed 1```. Any value given to this switch replaces all of them.

## ```cargo```
```
usage: starfish cargo [args]

define element pangenomes and calculate cargo-based similarities between elements.

Required:
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
-x, --prefix        STR    prefix for naming all output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
-t, --thresh        LIST   thresholds for determining core, common,
                           and rare annotations.
                           (default: 0.2,0.9)

One of the following, for grouping genes together by annotations:
-f, --field         STR    annotation field in --bed for parsing gene annotations.
-a, --ann           FILE   2 column tsv: geneID, annotation.

One or more of the following, for defining sets of elements to compare:
-g, --group         FILE   2 column tsv: elementID, groupID.
                           (e.g., the .tsv file output by starfish cargotype)
-d, --dereplicated  FILE   dereplicated.txt file with all elements per region.
                           (output by starfish dereplicate)
-l, --list          STR    1 column list of elementIDs.

Optional:
-i, --idtag         STR    prefix of members of interest in --group.
                           (only members with this prefix will be parsed)
-h, --help                 print more details and exit.
```

This command identifies cargo genes of interest in various user-defined sets of mobile elements. Users first define which attributes should be used to identify cargo genes as part of the same anotation group \(e.g., by an annotation field in the ```*.elements.bed``` file, or by a two column ```--ann``` file\). Users then provide a list of two thresholds used to determine unique, rare, common and core cargo (e.g., a value of 0.2,0.9 means that core cargo is defined as being present in >= 0.9, common cargo >=0.2 and <0.9, rare cargo >1\/N and <0.2, and unique cargo will always =1\/N.

Sets of elements from which the pangenomes are derived may be defined multiple ways. If a ```--group``` file is provided, a file listing the cargo pangenome per element group will be printed. If a ```--dereplicated``` file is provided, a file listing the cargo pangenome per homologous genomic region will be printed. Finally, if a ```--list``` of elementIDs is provided, a file listing the cargo pangenome across all elements in the list will be printed. All cargo summaries are based on an annotation's presence\/absence, and will not take copy number into account. For each set, a reference element representing the element with the most annotation will be printed to the summary file, along with a count of the total number of elements in the set.

Only cargo with annotations will be considered. If a gene has multiple annotations \(e.g.,  in the case of a multi-domain protein\), then all annotations will be considered individualy. However, each unique annotation will only be considered once for each gene. A Jaccard index is then calculated for all pairwise combinations of elements within each set based on overlap in their cargo gene annotations, and the results are printed to a similarity file for further analysis. All genes are used for the calculation.

## ```format```
```
usage: starfish format [args]

format fasta and gff files and databases (assumes genomeIDs assigned).

At least one of the following:
-a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA.
-p, --protein     FILE   2 column tsv: genomeID, path to protein FASTA.
-g, --gff         FILE   2 column tsv: genomeID, path to GFF.

Required, with defaults:
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-n, --nameField   STR    GFF attribute field where features are named.
                         (default: 'Name=')
--targetFeat      STR    feature to parse from GFF file
                         (default: mRNA; 'all' for all features)

Optional:
--check                  check file formatting and skip reformatting
--truncate               truncate sequence headers to max 50 chars
--gffdb           FILE   print concatenated gffs to FILE
--assemblydb      STR    create a blastn database with prefix STR
--proteindb       STR    create a blastp database with prefix STR
-h, --help               print more details and exit.
```

This command will format all sequence names in the supplied fasta and GFF3 files to conform to the formatting expectations of ```starfish```: ```<genomeID><separator><featureID>```. It will optionally truncate any sequence header to 50chars or less, because headers longer than this may lead to downstream errors in some of the dependencies. Headers in fasta files, and contigIDs and gene names in GFF3 files are first checked if they already conform to expectations, and are then formatted as necessary. If <separator> characters are already present in a sequence name, they will be removed. Only features whose type matches ```--targetFeat``` (```mRNA``` by default; ```all``` keeps every feature) will be printed out to the formatted gff. As a sanity check, the format of new files are validated after printing, so they need not be checked for proper formatting again. Reformatted files have the prefix of their parent files and are printed to their the parent file's directory, with the suffix:  ```starfish_format.<file_suffix>```

Each genomeID can only be present once per file provided to ```--fasta``` file, and multiple fasta path files may be provided \(e.g., in the case where both protein fastas and assembly fastas need to be re-formatted\).

Finally, this script will also remove any ```:```, ```;``` or ```|``` present in the sequence name, because ```:``` is a special character reserved for ```starfish annotate``` and ```;``` and ```|``` will mess up gff parsing and system calls. If a fasta and gff files are provided, this script will check that each sequence in fasta has an entry in the gff, and vice versa and will print out warnings for sequences that are uniquely present in one file.

## ```format-ncbi```
```
usage: starfish format-ncbi [args]

format ncbi assemblies and assign genomeIDs. it's recommended to run the 
more comprehensive 'starfish format' after this step.
 
Required:
-r, --report      FILE   an ncbi genome report file.
-a, --assemblies  FILE   1 column tsv: paths to assemblies.

Required, with defaults:
-s, --separator   STR    the character separating genomeID from featureID.
                         (default: '_')

Optional:
-c, --codes       FILE   1 column file listing existing genome codes.
-h, --help               print more details and exit.
```

This command will format assemblies downloaded directly from ncbi to conform to the formatting expectations of ```starfish```: ```<genomeID><separator><featureID>```. New genomeIDs are derived from the --report file and are formatted: ```<first three letters of genus><first three letters of species><count>```. A --codes file with existing genome codes may be provided: any newly generated genome codes will not overlap with  these, and for a given species with multiple codes, the command will attempt to continue counting from the genome code with the highest numberical count suffix. 

Formatted files are printed to the directory where their unformatted parent file is located. This command will print each assemblies new genome code to STDOUT for record keeping. As a sanity check, the format of new files are validated after printing, so they need not be checked for proper formatting again. 

an example of an ncbi genome report file can be found here: ```ftp:\/\/ftp.ncbi.nlm.nih.gov\/genomes\/GENOME_REPORTS```

## ```dereplicate-hood```

This command was retired in v2.0.0 because it duplicated ```starfish dereplicate```. Use ```starfish dereplicate``` instead. ```main/dereplicate-hood``` is kept in the repository in case it is brought back.

## ```pair-viz```
```
usage: starfish pair-viz [args]

execute element- element/site/region alignments, with optional circos visualization.

Required:
-m, --mode          STR    either 'all', 'regions', or 'pairwise'.
-t, --type          STR    subject sequence type, either 'element' or 'empty'.
                           (queries are always elements)
-A, --aligner       STR    alignment software to use, either 'mafft' or 'nucmer'.
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
                           (output by starfish summarize)
-o, --outdir        DIR    output directory.

Required, with defaults:
-T, --threads       INT    max number of figures to process at the same time.
                           (default: 1)
-u, --upstream      INT    bp to align and visualize upstream.
                           (default: 100000)
-d, --downstream    INT    bp to align and visualize downstream.
                           (default: 100000)

Required, if --mode all/pairwise and --type empty:
-S, --stats         FILE   named.stats file.
                           (output by starfish summarize)

Required, if --mode pairwise:
--que               STR    query elementID.
--sub               STR    subject elementID or empty site contigID.

Required, if --mode regions:
-r, --regions       FILE   regions.txt file.
                           (output by starfish dereplicate)

Required if --aligner mafft, with defaults:
--mafftopts         STR    options to pass to mafft.
                           (default: '--auto')

Required if --aligner nucmer, with defaults:
--nucmeropts        STR    options to pass to nucmer.
                           (default: '--mum')
--deltafilteropts   STR    options to pass to delta-filter.
                           (default: '-m -l 1000 -i 90')
--color1            HEX    hexcode of query element contig.
                           (without leading '#'; default: b3b1b2)
--color2            HEX    hexcode of subject element/empty site contig.
                           (without leading '#'; default: b3b1b2)
--color3            HEX    hexcode of links between subject and query.
                           (without leading '#'; default: b3b1b2)
--color4            HEX    hexcode of elements.
                           (without leading '#'; default: ff264e)

Required, if --mode all/pairwise, --type empty and flank boundaries present:
-f, --flank         FILE   singleDR.stats file.
                           (output by starfish flank)

Optional:
--tags                     print gene tags in the BED file as gene labels.
--force                    force all steps even if output already exists.
--noali                    skip alignment step and keep unaligned fastas.
-h, --help                 print more details and exit.
```

This command facilitates alignment generation and visualization for assessing element annotation quality and fuelling exploratory analyses. It makes extensive use of the ```mafft``` and ```nucmer``` alignment softwares, as well as ```circos``` visualization package. 

```--threads``` sets how many figures are aligned and drawn at the same time with ```--mode all``` and ```--mode regions```. If there are more threads than figures, the remaining threads are used by ```mafft```. All figures share the assemblies in memory, but each ```mafft``` or ```nucmer``` alignment needs its own memory.

If a sequence can't be aligned, the remaining figures are still completed before the command stops with an error that lists the ones that failed. Figures that ```circos``` could not draw are listed in a warning. Repeat the same command to only process the missing figures.

```--mode all``` comparisons of ```--type empty``` visualize the alignment of an element against its reference empty insertion site (as annotated in ```--flank``` or ```--stats```). 

```--mode all``` comparisons of ```--type element``` visualize a target element with extend boundaries against its query element

```--mode regions``` visualize comparisons between element and empty region genotypes, for all element genotypes in homologous genomic regions that also have at least 1 empty genotype. For each homologous region group, the empty region on the longest contig will be selected to serve as the visualization subject (prioritizing those with validated insertion sites). 

Any element may be aligned to any insertion site present in ```--stats``` using ```--mode pairwise```. If you want to align multiple specific queries and subjects, subset ```--bed``` to contain only the query elements of interest and use ```--mode all```

```circos``` visualizations will only be conducted for ```nucmer``` alignments. Default mafft options correspond to einsi alignment method, which is recommended for sequences containing large unalignable regions

## ```locus-viz```
```
usage: starfish locus-viz [args]

execute alignments and generate synteny schematics with gggenomes.

Required:
-m, --mode          STR    either 'region', 'element' or 'schematic'.
-a, --assembly      FILE   2 column tsv: genomeID, path to assembly FASTA.
-b, --bed           FILE   BED file with feature coordinates of mobile elements.
-x, --prefix        STR    prefix for naming output files.
-o, --outdir        DIR    output directory.

Required, with defaults:
-T, --threads       INT    number of threads for alignment software, and max number of
                           regions to process at the same time if --mode region.
                           (default: 1)
-U, --upstream      INT    bp to align and visualize upstream.
                           (default: 0)
-D, --downstream    INT    bp to align and visualize downstream.
                           (default: 0)
--units             STR    units of .png, either 'cm' or 'in'.
                           (default: in)

Required, if --mode region or element:
-A, --aligner       STR    aligner to use, either 'nucmer' or 'minimap2'.
--nucmeropts        STR    options to pass to nucmer.
                           (default: '--mum')
--deltafilteropts   STR    options to pass to delta-filter.
                           (default: '-m -l 1000 -i 90')
--minimapopts       STR    options to pass to minimap2.
                           (default: '-x asm20 -N 0 -c')

Required, if --mode region (all output by starfish dereplicate):
-r, --regions       FILE   regions.txt file.
-d, --dereplicated  FILE   dereplicated.txt file.
-j, --jaccard       FILE   region_genotype_jaccard.sim file.

Required, if --mode element or schematic
-l, --list          FILE   1 column of elementID(s) to visualize.
                           (order will reflect figure if --mode element)

Required, if --mode schematic
-t, --ticks         INT    length in bp between tick marks scale.
                           (default: 25000)

Optional:
-g, --gff           FILE   2 column tsv: genome code, path to GFF.
-n, --nameField     STR    GFF attribute field where features are named.
                           (required if --gff; default: 'Name=')
--targetFeat        STR    feature to parse from GFF file
                           (required if --gff; default: mRNA)
--gc                FILE   BED file with GC content per contig.
                           (e.g., output by aux/seq-gc.sh)
--tags              FILE   2 column tsv: geneID, gene tag.
                           (tags in --bed have priority)
--dedup                    only visualize non-redundant empty region genotypes.
                           (useful if visualizing many genomes)
--featureID                label all gene models with their featureID.
--regionOrder              arrange region genotypes as they appear in the regions file.
                           (for --mode region only)
--nocap                    parse all elements, even if they do not have a captain
--force                    force all steps even if output already exists.
-h, --help                 print more details and exit.
```

This command facilitates the generation of synteny plots using either ```nucmer``` or ```minimap2``` and ```gggenomes```. It accepts three different types of input data: ```--mode region``` for homologous genomic regions, ```--mode element``` for a custom list of elements, and ```--mode schematic``` for individual elements. A 'best guess' dimension for the .svg and .png output files will be determined based on the number of elements and element length. If this best guess results in a wonky figure, or if you want to change any aspect of the generated synteny plot *post hoc*, edit the .R script that is printed out and execute it directly from the commandline rather than running this command again.

With ```--mode region```, up to ```--threads``` regions are aligned and drawn at the same time. The number of threads does not change the figures.

Note: ```R``` with the ```gggenomes``` and ```svglite``` packages must be accessible from commandline. They are installed with starfish from v2.1.0 onwards. Extensive benchmarking of ```minimap2``` has revealed known issues regarding its chaining algorithm, which frequenctly results in missing alignments. We recommend using ```--aligner nucmer``` for this reason. 

## ```genome-viz```
```
usage: starfish genome-viz [args]

visualize elements and sites in a genome with circos.

Required:
-m, --mode        STR    genomes to visualize, either 'all' or 'single'.
-a, --assembly    FILE   2 column tsv: genomeID, path to assembly FASTA.
-b, --bed         FILE   BED file with feature coordinates of mobile elements. 
-o, --outdir      DIR    output directory.

At most one of the following:
-S, --stats       FILE   named.stats file.
                         (output by starfish summarize)
-r, --regions     FILE   regions.txt file.
                         (output by starfish dereplicate)

Required, if --mode single:
-q, --que         STR    query genomeID.

Required, with defaults:
-T, --threads     INT    max number of genomes to draw at the same time.
                         (default: 1)
-s, --separator   STR    character separating genomeID from featureID.
                         (default: '_')
-l, --length      INT    min length of contigs to visualize, in bp.
                         (default: 50000)
-e, --empty       INT    max number of elementIDs to show a given insertion site.
                         (default: 3)
--color1          HEX    hexcode of genome contigs.
                         (without leading '#'; default: b3b1b2)
--color2          HEX    hexcode of insert and flank elements.
                         (without leading '#'; default: ff264e)
--color3          HEX    hexcode of extend elements.
                         (without leading '#'; default: fc869c)

Optional:
--force                  force all steps even if output already exists.
-h, --help               print more details and exit.
```
This script visualizes genome-wide elements and insertion sites or regions on a genome-by-genome basis using ```circos```. ```--mode all``` will visualize each genome in the --bed file, while ```--mode single``` will visualize a single query genome in the --bed file. Elements present in the focal genome are colored red. All genomic regions with at least one element in at least one genome or all insertion sites are labeled around the perimeter of the plot. 

```--threads``` sets how many genomes are drawn at the same time with ```--mode all```. Genomes without any contigs of at least ```--length``` bp that have elements or insertion sites are skipped with a warning. If ```circos``` fails for a genome, the remaining genomes are still drawn before the command stops with an error that lists the ones that failed.
