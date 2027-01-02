#!/bin/bash

# Runs every step of the starfish Step-by-step tutorial
# (docs/tutorial.md)
# on the example data in this directory, then checks that the results match
# the expected output. Exits non-zero if any step fails or any check fails.
# It then runs the same analysis with the single command starfish launch, and checks
# that the results are the same.
# It also runs the sanity checks of starfish structurefilter, which is not part
# of the tutorial: a real screen needs a 2.25 GB model download and hours of CPU,
# but its input checks run in a second and are worth catching here. They are
# skipped if foldseek is not installed.

## subs
usage(){
cat <<EOF
Usage:
  run_tutorial.sh [options]

Run the starfish step-by-step tutorial on the example data and check the output.
starfish must be in your PATH (e.g. 'conda activate starfish'). The checks of
starfish structurefilter also need foldseek, which is installed separately (see
docs/installation.md), and are skipped if foldseek is not in your PATH.

  -T, --threads INT   number of threads to use. Default: 2
  -o, --outdir DIR    directory to run the tutorial in. Must not exist yet,
                      unless --check-only is given. Default: test/
      --skip-viz      skip the pair-viz, genome-viz and locus-viz visualization steps
      --check-only    do not run anything; only check the output of an
                      existing run in --outdir
  -h, --help          print this message and exit
EOF
exit 0;
}

die(){
    echo "[$(date)] error: $*" >&2
    exit 1
}

check_bin(){
    hash "$1" 2>/dev/null || die "$1 is required in PATH"
}

# run a starfish command, keeping a copy of its output in logs/<name>.log
# so that printed results can be checked at the end
sf(){
    local name=$1
    shift
    echo "[$(date)] running: starfish $*"
    starfish "$@" 2>&1 | tee "logs/$name.log"
}

section(){
    echo
    echo "[$(date)] ##### $* #####"
}

#### EXPECTED OUTPUT ####
# Edit these values when a change to starfish is meant to change the results.
# Printed lines are matched anywhere in the named log; counts must match exactly.

EXPECT_ANNOTATE="found 1 new tyr genes and 11 tyr genes that overlap with 13 existing genes"
EXPECT_CONSOLIDATE_NEW="mp247_tyr12"               # genes in the consolidated gff that are not in the original gffs
EXPECT_SPLIT_CAPTAIN="mp040_03078"                 # existing gene with the largest overlap with a tyr that spans 2 existing genes
EXPECT_CONSOLIDATE_PROTEINS=">g_tyr1 MNEW >g_1 MOLD >g_2 MOLD"
EXPECT_CONSOLIDATE_ANNOTATIONS="g_tyr1:FAM:newF g_1:EMAP:old1,new1 g_1:FAM:newF g_1:PFAM:oldP g_2:EMAP:old2"
EXPECT_CONSOLIDATE_UNPAIRED="please provide a file to --oldProtein"
EXPECT_SKETCH="found 12 neighborhoods containing input query genes"
EXPECT_INSERT="found element boundaries and insertion sites for 7 tyr captains out of 12 input captains"
EXPECT_INSERT_ROUND2="found 0 tyr captains with candidate insertion site boundaries"
EXPECT_COVERAGE_ELEMENTS=2                        # elements in each coverage test
EXPECT_COVERAGE_MIN=0.95                          # minimum fracCov for each element
EXPECT_FLANK="starfish flank was retired in v1.2.0"
EXPECT_EXTEND="starfish extend was retired in v2.0.1"
EXPECT_BLASTOPTS="-task dc-megablast -evalue 0.00001 -max_target_seqs 1000000"   # given to insert round 2; must arrive whole
EXPECT_UNKNOWN_SWITCH="Unknown option: notaswitch"
EXPECT_DEREPLICATE="found 5 regions with at least 1 cross-referenced element-insertion site pair"
EXPECT_ELEMENTS=7
EXPECT_TICKS=16                                  # 5 kb tick marks on element mp040_s00001 (84,120 bp)
EXPECT_FAMILIES="AnankeFamily:1 CephalusFamily:6"        # familyID:count, sorted by familyID
EXPECT_SUBFAMILY_ELEMENTS="compared:7"            # 'status:count' in the subfamily .elements.tsv, sorted by status
EXPECT_CARGOTYPE_ELEMENTS="compared:7"            # 'status:count' in the cargotype .elements.tsv, sorted by status
EXPECT_CARGOTYPE_REGIONS="2 CephalusFamily-sf0001-ct0001
1 AnankeFamily-sf0001-ct0001
1 CephalusFamily-sf0001-ct0002
1 CephalusFamily-sf0001-ct0003
1 CephalusFamily-sf0001-ct0004"                   # 'count famSubfamCargotypeID' lines; empty = report only

## parse options
THREADS=2
OUTDIR=test
SKIPVIZ=0
CHECKONLY=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        -T|--threads) THREADS="$2"; shift 2 ;;
        -o|--outdir) OUTDIR="$2"; shift 2 ;;
        --skip-viz) SKIPVIZ=1; shift ;;
        --check-only) CHECKONLY=1; shift ;;
        -h|--help) usage ;;
        *) echo "unknown option: $1" >&2; echo "use -h for more details" >&2; exit 1 ;;
    esac
done

set -euo pipefail

# the example data lives next to this script
EXAMPLEDIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

main(){
    if [[ $CHECKONLY -eq 0 ]]; then
        [[ -e "$OUTDIR" ]] && die "$OUTDIR already exists. Remove it, choose another --outdir, or use --check-only"
        check_bin starfish
        check_bin makeblastdb
        check_bin hmmsearch
        check_bin epa-ng
        check_bin gappa
        check_bin mafft
        check_bin strobealign
        check_bin samtools
        check_bin bedtools
        STARFISHDIR=$(dirname -- "$(command -v -- starfish)")/../
        echo "[$(date)] using starfish in $STARFISHDIR"

        prepare_workspace
        gene_finder
        element_finder
        region_finder
        coverage_test
        consolidate_test
        switches_test
        launch_test
        if hash foldseek 2>/dev/null; then
            structurefilter_test
        else
            section "Structure filter sanity checks"
            echo "[$(date)] skipping: foldseek is not in PATH (see docs/installation.md)"
        fi
    else
        [[ -d "$OUTDIR" ]] || die "$OUTDIR does not exist, nothing to check"
        cd "$OUTDIR"
    fi

    check_output
}

## Prepare workspace
prepare_workspace(){
    section "Prepare workspace"

    # copy the example data into a fresh test directory
    mkdir -p "$OUTDIR"
    cp -r "$EXAMPLEDIR/ann" "$EXAMPLEDIR/assembly" "$EXAMPLEDIR/gff3" "$OUTDIR/"
    cd "$OUTDIR"
    mkdir -p logs

    # create ome2*.txt files detailing the absolute path to each genome's gff3 and assembly
    realpath assembly/* | perl -pe 's/^(.+?([^\/]+?).fasta)$/\2\t\1/' > ome2assembly.txt
    realpath gff3/* | perl -pe 's/^(.+?([^\/]+?).final.gff3)$/\2\t\1/' > ome2gff.txt

    # concatenate all gff3 files into a single file
    cat gff3/*.gff3 > macpha6.gff3

    # concatenate all assembly files and make a blastn database
    mkdir blastdb
    cut -f2 ome2assembly.txt | xargs cat > blastdb/macpha6.assemblies.fna
    makeblastdb -in blastdb/macpha6.assemblies.fna -out blastdb/macpha6.assemblies -parse_seqids -dbtype nucl

    # calculate %GC content across all genomes
    "$STARFISHDIR/aux/seq-gc.sh" -Nbw 1000 blastdb/macpha6.assemblies.fna > macpha6.assemblies.gcContent_w1000.bed
    rm blastdb/macpha6.assemblies.fna

    # parse the provided (old format) eggnog mapper annotations
    cut -f1,12 ann/*emapper.annotations | grep -v '#' | grep -v -P '\t-' | perl -pe 's/\t/\tEMAP\t/' | grep -vP '\tNA' > ann/macph6.gene2emap.txt

    # retrieve the narrowest eggnog ortholog group per sequence and convert to mcl format
    cut -f1,10 ann/*emapper.annotations | grep -v '#' | perl -pe 's/^([^\s]+?)\t([^\|]+).+$/\1\t\2/' > ann/macph6.gene2og.txt
    "$STARFISHDIR/aux/geneOG2mclFormat.pl" -i ann/macph6.gene2og.txt -o ann/
}

## Gene finder module
gene_finder(){
    section "Gene finder module"
    mkdir geneFinder

    # de novo annotate tyrs with the provided YR HMM and amino acid queries
    sf annotate annotate -T "$THREADS" -x macpha6_tyr -a ome2assembly.txt -g ome2gff.txt -p "$STARFISHDIR/db/captainRefs/captainRefs_1028.hmm" -P "$STARFISHDIR/db/captainRefs/captainRefs_1028.fasta" -i tyr -o geneFinder/

    # consolidate the newly predicted gene coordinates with the existing gff3
    sf consolidate consolidate -o ./ -g macpha6.gff3 -G geneFinder/macpha6_tyr.filt_intersect.gff
    realpath macpha6_tyr.filt_intersect.consolidated.gff | perl -pe 's/^/macpha6\t/' > ome2consolidatedGFF.txt

    # organize tyrs into mutually exclusive neighborhoods separated by at least 10kb
    sf sketch sketch -m 10000 -q geneFinder/macpha6_tyr.filt_intersect.ids -g ome2consolidatedGFF.txt -i s -x macpha6 -o geneFinder/

    # pull out the coordinates of candidate captains only
    grep -P '\ttyr\t' geneFinder/macpha6.bed > geneFinder/macpha6.tyr.bed
}

## Element finder and classifier module
element_finder(){
    section "Element finder and classifier module"
    mkdir elementFinder

    # search for elements using the predicted tyrs as starting points
    sf insert insert -T "$THREADS" -a ome2assembly.txt -d blastdb/macpha6.assemblies -b geneFinder/macpha6.tyr.bed -i tyr -x macpha6 -o elementFinder/

    # the same search with a different number of threads (not part of the tutorial), which must give
    # the same output whether or not genomes are processed at the same time (compared at the end)
    mkdir elementFinder/threads
    local otherThreads=1
    if [[ $THREADS -eq 1 ]]; then otherThreads=4; fi
    sf insert_threads insert -T "$otherThreads" -a ome2assembly.txt -d blastdb/macpha6.assemblies -b geneFinder/macpha6.tyr.bed -i tyr -x macpha6 -o elementFinder/threads/

    # insert must stop if blastn fails, instead of recording that there were no hits (not part of the tutorial)
    mkdir elementFinder/noblast
    printf '#!/bin/bash\nexit 1\n' > elementFinder/noblast/blastn
    chmod +x elementFinder/noblast/blastn
    PATH="$PWD/elementFinder/noblast:$PATH" starfish insert -T "$THREADS" -a ome2assembly.txt -d blastdb/macpha6.assemblies -b geneFinder/macpha6.tyr.bed -i tyr -x macpha6 -o elementFinder/noblast/ > logs/insert_noblast.log 2>&1 \
        && die "insert did not stop when blastn failed"

    # second round of insert with different parameters (output is not used downstream).
    # On the example data this round finds no new boundaries, and insert stops with an
    # error status when it finds nothing, so that one outcome is allowed here
    # (the printed line is checked at the end)
    sf insert_round2 insert -T "$THREADS" -a ome2assembly.txt -d blastdb/macpha6.assemblies -b elementFinder/macpha6.insert.bed -i tyr -x macpha6_round2 -o elementFinder/ --pid 80 --hsp 750 --blastopts "$EXPECT_BLASTOPTS" \
        || grep -qF -- "$EXPECT_INSERT_ROUND2" logs/insert_round2.log \
        || die "insert round 2 failed"

    # pick reference boundaries, identify overlaps, name sites, find captain and cargo genes
    sf summarize summarize -a ome2assembly.txt -b elementFinder/macpha6.insert.bed -x macpha6 -o elementFinder/ -S elementFinder/macpha6.insert.stats -g ome2consolidatedGFF.txt -A ann/macph6.gene2emap.txt -t geneFinder/macpha6_tyr.filt_intersect.ids

    # starfish flank was retired in v1.2.0: it must stop with an error status and say so
    # (the printed line is checked at the end)
    starfish flank > logs/flank.log 2>&1 && die "starfish flank should exit with an error status since it was retired" || true

    # as above, for starfish extend, which was retired in v2.0.1
    starfish extend > logs/extend.log 2>&1 && die "starfish extend should exit with an error status since it was retired" || true

    # add colors to features of interest for genome browsers
    awk '{
        if ($4 ~ /DR/) print $0 "\t255,255,0";
        else if ($4 ~ /TIR/) print $0 "\t255,165,0";
        else if ($5 ~ /tyr|cap/) print $0 "\t255,0,0";
        else if ($5 != ".") print $0 "\t128,0,128";
        else print $0 "\t169,169,169";
    }' elementFinder/macpha6.elements.bed > elementFinder/macpha6.elements.color.bed

    # assign captains to families by placing them on the reference captain tree.
    # -s 0 turns the placement bootstrap off: it is on by default, but 100 replicates
    # dominate this job's runtime and the family calls here do not depend on it
    sf family family -T "$THREADS" -s 0 -q geneFinder/macpha6_tyr.filt_intersect.fas -x macpha6_tyr -o elementFinder/

    # replace captain IDs with starship IDs
    grep -P '\tcap\t' elementFinder/macpha6.elements.bed | cut -f4,7 > elementFinder/macpha6.cap2ship.txt
    "$STARFISHDIR/aux/searchReplace.pl" --strict -i elementFinder/macpha6_tyr.family.txt -r elementFinder/macpha6.cap2ship.txt > elementFinder/macpha6_elements.family.txt

    # group elements into subfamilies within each family: >= 80% identity across >= 80% of the longer 5' terminal
    # region, by average linkage. elements with no similarity to any other element each become a subfamily of their own.
    # --region downstream compares the first 1kb downstream of the 5' terminus; --region captain
    # (the only option for captains with no element boundaries) and --region spacer are alternatives
    sf subfamily subfamily -T "$THREADS" -b elementFinder/macpha6.elements.bed -a ome2assembly.txt -f elementFinder/macpha6_elements.family.txt -r downstream -x macpha6 -o elementFinder/

    # group elements into cargotypes within each subfamily: >= 80% identity across local alignments covering
    # >= 80% of the longer cargo, by average linkage. nested elements are masked in the cargo of the element
    # that contains them, and near identical copies (haplotypes) are collapsed first
    sf cargotype cargotype -T "$THREADS" -b elementFinder/macpha6.elements.bed -a ome2assembly.txt -g elementFinder/macpha6.subfamily.downstream.S0.5.tsv -x macpha6 -o elementFinder/

    # add family and family-subfamily-cargotype to the element metadata
    join -t$'\t' -1 1 -2 2 <(sort -t$'\t' -k1,1 elementFinder/macpha6.cargotype.S0.5.tsv | grep -P '_e|_s') <(sort -t$'\t' -k2,2 elementFinder/macpha6.elements.feat) | awk -F'\t' '{print}' > elementFinder/macpha6.elements.temp.feat
    echo -e "#elementID\tfamilyID\tfamSubfamCargotypeID\tcontigID\tcaptainID\telementBegin\telementEnd\telementLength\tstrand\tboundaryType\temptySiteID\temptyContig\temptyBegin\temptyEnd\temptySeq\tupDR\tdownDR\tDRedit\tupTIR\tdownTIR\tTIRedit\tnestedInside\tcontainNested" > elementFinder/macpha6.elements.ann.feat
    join -t$'\t' -1 1 -2 1 <(sort -t$'\t' -k1,1 elementFinder/macpha6_elements.family.txt | grep -P '_e|_s' | cut -f1,2) <(sort -t$'\t' -k1,1 elementFinder/macpha6.elements.temp.feat) | awk -F'\t' '{print}' >> elementFinder/macpha6.elements.ann.feat

    # visualize nucmer alignments of elements against their empty sites with circos
    if [[ $SKIPVIZ -eq 0 ]]; then
        mkdir pairViz
        sf pair-viz pair-viz -m all -t empty -T "$THREADS" -A nucmer -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o pairViz/

        # the same figures with a different number of threads (not part of the tutorial), which must be
        # the same whether or not they are drawn at the same time (compared at the end). Two elements
        # have the same empty contig, so this also tests that figures don't share temporary files
        mkdir pairViz_threads pairAli pairAli_threads
        sf pair-viz_threads pair-viz -m all -t empty -T "$otherThreads" -A nucmer -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o pairViz_threads/
        sf pair-viz_mafft pair-viz -m all -t empty -T "$THREADS" -A mafft -u 1000 -d 1000 -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o pairAli/
        sf pair-viz_mafft_threads pair-viz -m all -t empty -T "$otherThreads" -A mafft -u 1000 -d 1000 -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o pairAli_threads/

        # visualize all elements and insertion sites in each genome (not part of the tutorial).
        # the second run starts with an empty circos color cache file, which circos must not use:
        # it finds one if another circos process has only just started to write it, and then fails
        mkdir genomeViz genomeViz_threads logs/tmp
        sf genome-viz genome-viz -m all -T "$THREADS" -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o genomeViz/
        touch "logs/tmp/circos.colorlist.$(perl -MSys::Hostname -e 'print hostname').dat"
        (unset USERNAME; export TMPDIR="$PWD/logs/tmp"; sf genome-viz_threads genome-viz -m all -T "$otherThreads" -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -S elementFinder/macpha6.elements.named.stats -o genomeViz_threads/)
        rm -r logs/tmp
    fi
}

## Region finder module
region_finder(){
    section "Region finder module"
    mkdir regionFinder

    # tyrs not found in any element (grep exits 1 if there are none, which is not an error)
    grep -f <(comm -23 <(cut -f1 geneFinder/macpha6_tyr.filt_intersect.ids | sort) <(grep -P '\tcap\t|\ttyr\t' elementFinder/macpha6.elements.bed | cut -f4 | sort)) geneFinder/macpha6.tyr.bed > regionFinder/unaffiliated_tyrs.bed || [[ $? -eq 1 ]]

    # keep low copy number orthogroups missing from few genomes
    "$STARFISHDIR/aux/filterOG.pl" -O ann/macph6.gene2og.mcl -a 1 -c 5 -o ann/

    # dereplicate to identify independently segregating element insertions
    sf dereplicate dereplicate -e elementFinder/macpha6.cargotype.S0.5.tsv -t regionFinder/unaffiliated_tyrs.bed -F elementFinder/macpha6.elements.feat -S elementFinder/macpha6.elements.named.stats -O ann/macph6.gene2og.a1.c5.txt -g ome2gff.txt -x macpha6 -o regionFinder/ --flanking 3 --mismatching 1

    # count the number of regions each family-subfamily-cargotype is found in
    grep -v '#' regionFinder/macpha6.fog3.d600000.m1.dereplicated.txt | cut -f2 | sort | uniq -c | perl -pe 's/ +//' | sort -k1,1nr > regionFinder/macpha6.famSubfamCargotype.region_counts.txt
    cat regionFinder/macpha6.famSubfamCargotype.region_counts.txt

    # visualize region genotype alignments within each region with gggenomes
    if [[ $SKIPVIZ -eq 0 ]]; then
        mkdir locusViz
        sf locus-viz locus-viz -T "$THREADS" -m region -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -x macpha6 -o locusViz/ -A nucmer -r regionFinder/macpha6.fog3.d600000.m1.regions.txt -d regionFinder/macpha6.fog3.d600000.m1.dereplicated.txt -j regionFinder/macpha6.fog3.d600000.m1.region_genotype_jaccard.sim -g ome2consolidatedGFF.txt --tags geneFinder/macpha6_tyr.filt_intersect.ids --gc macpha6.assemblies.gcContent_w1000.bed

        # not part of the tutorial: draw a schematic of a single element, with a tick mark every 5 kb
        mkdir schematicViz
        echo "mp040_s00001" > schematicViz/list.txt
        sf schematic locus-viz -m schematic --ticks 5000 -l schematicViz/list.txt -a ome2assembly.txt -b elementFinder/macpha6.elements.bed -x macpha6 -o schematicViz/
    fi
}

## Coverage (not part of the tutorial)
# Simulates error-free reads from 2 of the predicted elements and maps them back with
# starfish coverage. One element is renamed so its fasta header contains a space,
# which used to give 0 coverage (https://github.com/egluckthaler/starfish/issues/28).
coverage_test(){
    section "Coverage"
    mkdir coverage

    # the first 2 elements; the second gets a header with a space in it
    perl -ne 'if (/^>/) { $n++; last if ($n > 2); s/^>(\S+)/>$1 with a space/ if ($n == 2); } print;' elementFinder/macpha6.elements.fna > coverage/elements.fna

    # tile 150 bp reads every 20 bp along both strands (single), and 400 bp
    # fragments every 20 bp as read pairs (paired), giving ~15x depth
    perl -e '
        my ($fa, $prefix) = @ARGV;
        open(my $IN, "<", $fa) or die; my (%seq, $id);
        while (<$IN>) { chomp; if (/^>(\S+)/) { $id = $1; } else { $seq{$id} .= $_; } }
        open(my $S, ">", "$prefix.single.fq") or die;
        open(my $R1, ">", "$prefix.R1.fq") or die; open(my $R2, ">", "$prefix.R2.fq") or die;
        my $n = 0; my $q150 = "I" x 150;
        foreach my $id (sort keys %seq) {
            my $s = uc($seq{$id}); my $len = length($s);
            for (my $i = 0; $i + 150 <= $len; $i += 20) {
                $n++; my $r = substr($s, $i, 150);
                print $S "\@r$n\n$r\n+\n$q150\n";
                (my $rc = reverse($r)) =~ tr/ACGT/TGCA/;
                print $S "\@r${n}rc\n$rc\n+\n$q150\n";
            }
            for (my $i = 0; $i + 400 <= $len; $i += 20) {
                $n++; my $f = substr($s, $i, 150);
                (my $b = reverse(substr($s, $i + 250, 150))) =~ tr/ACGT/TGCA/;
                print $R1 "\@p$n/1\n$f\n+\n$q150\n"; print $R2 "\@p$n/2\n$b\n+\n$q150\n";
            }
        }' coverage/elements.fna coverage/sim

    printf "simreads\t%s\n" "$PWD/coverage/sim.single.fq" > coverage/single.txt
    printf "simreads\t%s\t%s\n" "$PWD/coverage/sim.R1.fq" "$PWD/coverage/sim.R2.fq" > coverage/paired.txt
    mkdir coverage/single coverage/paired coverage/filtered
    sf coverage_single coverage -m single -r coverage/single.txt -l coverage/elements.fna -x single -o coverage/single/ -T "$THREADS" -B 2 --clean
    sf coverage_paired coverage -m paired -r coverage/paired.txt -l coverage/elements.fna -x paired -o coverage/paired/ -T "$THREADS" -B 2 --clean
    sf coverage_filtered coverage -m paired -r coverage/paired.txt -l coverage/elements.fna -x filtered -o coverage/filtered/ -T "$THREADS" -B 2 --clean --filter
    rm -f coverage/sim.*.fq
}

## starfish consolidate
# The tutorial only consolidates gffs, so test proteins and annotations on a small example:
# gene 1 is in both files, gene 2 only in the old files, and tyr1 only in the new files
consolidate_test(){
    section "Consolidate test"
    mkdir consolidate
    printf '>g_1\nMOLD\n>g_2\nMOLD\n' > consolidate/old.faa
    printf '>g_1\nMNEW\n>g_tyr1\nMNEW\n' > consolidate/new.faa
    printf 'g_1\tEMAP\told1\ng_1\tPFAM\toldP\ng_2\tEMAP\told2\n' > consolidate/old.txt
    printf 'g_1\tEMAP\tnew1\ng_1\tEMAP\told1\ng_1\tFAM\tnewF\ng_tyr1\tFAM\tnewF\n' > consolidate/new.txt
    sf consolidate_test consolidate -o consolidate/ -p consolidate/old.faa -P consolidate/new.faa -a consolidate/old.txt -A consolidate/new.txt

    # a new file without its matching old file must stop with an error status
    starfish consolidate -o consolidate/ -P consolidate/new.faa > logs/consolidate_unpaired.log 2>&1 && die "starfish consolidate should exit with an error status when --oldProtein is missing" || true
}

## command line switches
# Every switch below is described in the usage of its command, but used to be rejected.
# Adding -h prints the usage without running anything, which only happens if all
# switches were read (the printed lines are checked at the end)
switches_test(){
    section "Command line switches"
    starfish insert --scaffolds scaffolds.txt -h > logs/switch_insert.log 2>&1 || true
    starfish pair-viz --mafftopts '--auto --reorder' -h > logs/switch_pair-viz.log 2>&1 || true
    starfish genome-viz --threads 2 -h > logs/switch_genome-viz.log 2>&1 || true
    starfish locus-viz --ticks 10000 -h > logs/switch_locus-viz.log 2>&1 || true
    starfish cargo --thresh 0.2,0.9 -h > logs/switch_cargo.log 2>&1 || true
    starfish augment --bygenome --allcontigs -h > logs/switch_augment.log 2>&1 || true

    # a switch that doesn't exist must stop the command with an error status
    starfish sketch -m 10000 -q geneFinder/macpha6_tyr.filt_intersect.ids -g ome2consolidatedGFF.txt -i s -x notaswitch -o geneFinder/ --notaswitch > logs/unknown_switch.log 2>&1 && die "starfish sketch should exit with an error status when given a switch that doesn't exist" || true
}

## starfish launch
# Runs the whole workflow with one command and the same parameters as the steps above.
# Only the tyr gene set is used, to save time
launch_test(){
    section "Launch"
    mkdir launch

    # everything that differs from the default values in starfish launch --template
    local viz=yes
    [[ $SKIPVIZ -eq 1 ]] && viz=no
    cat > launch/control.txt <<EOF
[genes]
tyr   db/captainRefs/captainRefs_1028.hmm   db/captainRefs/captainRefs_1028.fasta

[family]
support = 0       # as above, to save time

[filterOG]
absent = 1
copies = 5

[dereplicate]
flanking = 3

[pair-viz]
run = $viz

[locus-viz]
run = $viz
EOF

    # the template must be accepted as a control file, and a control file with a typo
    # must stop launch with an error status before any work starts
    # (the printed lines are checked at the end)
    # (figures are turned off in the template so that it can be read without R)
    starfish launch --template | sed 's/^run = yes/run = no /' > launch/template.txt
    sed 's/^flanking = 3/flankin = 3/' launch/control.txt > launch/typo.txt
    starfish launch -a ome2assembly.txt -x macpha6 -o launch/typo -c launch/typo.txt > logs/launch_typo.log 2>&1 && die "starfish launch should exit with an error status when the control file has a switch that doesn't exist" || true

    sf launch launch -T "$THREADS" -a ome2assembly.txt -g ome2gff.txt -O ann/macph6.gene2og.mcl -A ann/macph6.gene2emap.txt -x macpha6 -o launch/out -c launch/control.txt

    # the same command again must skip everything, and a changed parameter must stop launch
    sf launch_again launch -T "$THREADS" -a ome2assembly.txt -g ome2gff.txt -O ann/macph6.gene2og.mcl -A ann/macph6.gene2emap.txt -x macpha6 -o launch/out -c launch/control.txt
    starfish launch -T "$THREADS" -a ome2assembly.txt -g ome2gff.txt -O ann/macph6.gene2og.mcl -A ann/macph6.gene2emap.txt -x macpha6 -o launch/out -c launch/template.txt > logs/launch_changed.log 2>&1 && die "starfish launch should exit with an error status when a parameter of a finished step has changed" || true
}

## starfish structurefilter
# Only the sanity checks are run here: a real screen needs the 2.25 GB ProstT5
# model weights and hours of CPU, so it is run by hand rather than in CI.
# Each case below must fail, with its own message, before anything expensive starts.
structurefilter_test(){
    section "Structure filter sanity checks"
    mkdir structureFilter structureFilter/emptydb structureFilter/truncdb structureFilter/fakedb structureFilter/out

    # a model file that is too small is an interrupted download. the sparse file in
    # fakedb stands in for the real weights, which are never read because every case
    # below fails before any prediction is run
    head -c 1000 /dev/zero > structureFilter/truncdb/prostt5-f16.gguf
    truncate -s 2400000000 structureFilter/fakedb/prostt5-f16.gguf

    # amino acid queries, nucleotide queries, a fasta with a duplicated ID, and a
    # file that is not a structure
    perl -ne 'if (/^>/) { $n++; last if ($n > 3); } print;' "$STARFISHDIR/db/captainRefs/captainRefs_1028.fasta" > structureFilter/queries.faa
    perl -ne 'if (/^>/) { $n++; last if ($n > 1); } print;' "$EXAMPLEDIR/assembly/mp040.fasta" > structureFilter/nucleotide.faa
    perl -pe 's/^>.+$/>duplicated/;' structureFilter/queries.faa > structureFilter/duplicated.faa
    echo "not a structure" > structureFilter/notastructure.cif

    sf_check_fails "no model file" structureFilter/queries.faa structureFilter/emptydb \
        "download them once with"
    sf_check_fails "truncated model file" structureFilter/queries.faa structureFilter/truncdb \
        "so the download did not finish"
    sf_check_fails "nucleotide query" structureFilter/nucleotide.faa structureFilter/fakedb \
        "looks like nucleotide sequence"
    sf_check_fails "duplicated query ID" structureFilter/duplicated.faa structureFilter/fakedb \
        "appears more than once"
    sf_check_fails "reference is not a structure" structureFilter/queries.faa structureFilter/fakedb \
        "foldseek createdb failed on structureFilter/notastructure.cif"
}

# run starfish structurefilter on input that is meant to be rejected, and check that
# it exits non-zero with the expected message
sf_check_fails(){
    local label=$1 query=$2 database=$3 expected=$4
    local out status
    set +e
    out=$(starfish structurefilter -q "$query" -r structureFilter/notastructure.cif -d "$database" \
        -x sf -o structureFilter/out -T "$THREADS" 2>&1)
    status=$?
    set -e
    if [[ $status -eq 0 ]]; then
        fail "structurefilter, $label: exited 0 but should have failed"
    elif grep -qF -- "$expected" <<<"$out"; then
        pass "structurefilter, $label"
    else
        fail "structurefilter, $label: expected '$expected', got:"
        tail -3 <<<"$out" | sed 's/^/        /'
    fi
}

#### CHECKS ####

FAILED=0

pass(){ echo "PASS  $*"; }
fail(){ echo "FAIL  $*"; FAILED=$((FAILED + 1)); }

check_line(){
    local log=$1 expected=$2
    if [[ ! -f "logs/$log.log" ]]; then
        fail "$log: logs/$log.log not found"
    elif grep -qF -- "$expected" "logs/$log.log"; then
        pass "$log: '$expected'"
    else
        fail "$log: expected '$expected' in logs/$log.log; nearest lines found:"
        grep -F "found" "logs/$log.log" | sed 's/^/        /' | tail -5 || true
    fi
}

check_value(){
    local name=$1 expected=$2 actual=$3
    if [[ "$expected" == "$actual" ]]; then
        pass "$name: $actual"
    else
        fail "$name: expected '$expected', got '$actual'"
    fi
}

check_file(){
    local file
    for file in "$@"; do
        if [[ -s "$file" ]]; then
            pass "file exists and is not empty: $file"
        else
            fail "missing or empty file: $file"
        fi
    done
}

# compare two files, without taking the order of their lines into account
check_same(){
    if [[ ! -s "$1" || ! -s "$2" ]]; then
        fail "missing or empty file: $1 or $2"
    elif cmp -s <(sort "$1") <(sort "$2"); then
        pass "same content: $1 and $2"
    else
        fail "different content: $1 and $2; first differences:"
        diff <(sort "$1") <(sort "$2") | head -5 | cut -c1-200 | sed 's/^/        /' || true
    fi
}

# all files with the same extension in two directories must be identical
check_same_files(){
    local dir=$1 other=$2 extension=$3 file n=0 different=""
    for file in "$dir"/*."$extension"; do
        [[ -s $file ]] || continue
        n=$((n + 1))
        cmp -s "$file" "$other/$(basename "$file")" || different="$different $(basename "$file")"
    done
    if [[ $n -eq 0 ]]; then
        fail "$dir contains no .$extension files"
    elif [[ -n $different ]]; then
        fail "different .$extension files in $dir and $other:$different"
    else
        pass "same $n .$extension file(s) in $dir and $other"
    fi
}

check_png(){
    local dir=$1 n
    n=$(find "$dir" -name '*.png' -size +0 2>/dev/null | wc -l)
    if [[ $n -gt 0 ]]; then
        pass "$dir contains $n .png figure(s)"
    else
        fail "$dir contains no .png figures"
    fi
}

# labels on the left end at position x; they are cut off if they are longer than that
check_labels(){
    local dir=$1 labels
    labels=$(cat "$dir"/*.svg 2>/dev/null | perl -ne 'while (m/<text x=.([-\d.]+).[^>]*text-anchor=.end.[^>]*textLength=.([\d.]+)px/g) { $total++; $cut++ if ($1 < $2); } END { print $cut + 0, " of ", $total + 0; }')
    if [[ "$labels" == "0 of 0" ]]; then
        fail "could not find any labels in the .svg figures in $dir"
    elif [[ "$labels" == "0 of "* ]]; then
        pass "labels cut off in $dir: $labels"
    else
        fail "labels cut off in $dir: $labels"
    fi
}

check_output(){
    section "Checking output against expected results"

    # printed results
    check_line annotate "$EXPECT_ANNOTATE"
    check_line sketch "$EXPECT_SKETCH"
    check_line consolidate_unpaired "$EXPECT_CONSOLIDATE_UNPAIRED"
    check_line insert "$EXPECT_INSERT"
    check_value "lines of insert output that depend on --threads" 0 "$(cat <(diff elementFinder/macpha6.insert.bed elementFinder/threads/macpha6.insert.bed) <(diff elementFinder/macpha6.insert.stats elementFinder/threads/macpha6.insert.stats) | wc -l)"
    check_line insert_noblast "error: could not execute blastn"
    check_value "searches saved after blastn failed" 0 "$(ls elementFinder/noblast/checkpoints | wc -l)"
    check_line insert_round2 "$EXPECT_INSERT_ROUND2"
    check_line insert_round2 "blastn                 $EXPECT_BLASTOPTS"
    check_line flank "$EXPECT_FLANK"
    check_line extend "$EXPECT_EXTEND"
    check_line unknown_switch "$EXPECT_UNKNOWN_SWITCH"
    local command
    for command in insert pair-viz genome-viz locus-viz cargo augment; do
        check_line "switch_$command" "usage: starfish $command [args]"
    done
    check_line dereplicate "$EXPECT_DEREPLICATE"

    # consolidate must keep every existing gene as it is, and only add new genes that don't overlap with them
    local congff=macpha6_tyr.filt_intersect.consolidated.gff
    if [[ -s $congff ]]; then
        check_value "existing genes missing or changed in $congff" 0 "$(comm -23 <(awk -F'\t' '$3 == "mRNA"' macpha6.gff3 | sort -u) <(sort -u "$congff") | wc -l)"
        check_value "new genes in $congff" "$EXPECT_CONSOLIDATE_NEW" "$(comm -13 <(sort -u macpha6.gff3) <(sort -u "$congff") | sed -E 's/.*Name=//' | paste -sd' ')"
    else
        fail "missing or empty file: $congff"
    fi
    check_value "mp040 candidate captain" "$EXPECT_SPLIT_CAPTAIN" "$(grep '^mp040_' geneFinder/macpha6.tyr.bed | cut -f4 | paste -sd' ')"
    check_value "consolidated proteins" "$EXPECT_CONSOLIDATE_PROTEINS" "$(paste -sd' ' consolidate/new.consolidated.faa)"
    check_value "consolidated annotations" "$EXPECT_CONSOLIDATE_ANNOTATIONS" "$(tr '\t' ':' < consolidate/new.consolidated.txt | paste -sd' ')"

    # number of elements and their families
    local feat=elementFinder/macpha6.elements.ann.feat
    if [[ -s $feat ]]; then
        check_value "elements in $feat" "$EXPECT_ELEMENTS" "$(grep -vc '^#' "$feat" || true)"
        check_value "elements per family" "$EXPECT_FAMILIES" "$(grep -v '^#' "$feat" | cut -f2 | sort | uniq -c | sed -E 's/^ *([0-9]+) (.*)$/\2:\1/' | paste -sd' ')"
    else
        fail "missing or empty file: $feat"
    fi

    # per-element subfamily results: every element with a captain must be accounted for
    local sfel=elementFinder/macpha6.subfamily.downstream.elements.tsv
    if [[ -s $sfel ]]; then
        check_value "elements in $sfel" "$EXPECT_ELEMENTS" "$(grep -vc '^#' "$sfel" || true)"
        if [[ -n "$EXPECT_SUBFAMILY_ELEMENTS" ]]; then
            check_value "elements per subfamily status" "$EXPECT_SUBFAMILY_ELEMENTS" "$(grep -v '^#' "$sfel" | cut -f4 | sort | uniq -c | sed -E 's/^ *([0-9]+) (.*)$/\2:\1/' | paste -sd' ')"
        else
            echo "INFO  elements per subfamily status (no expected value set):"
            grep -v '^#' "$sfel" | cut -f4 | sort | uniq -c | sed 's/^/        /'
        fi
    else
        fail "missing or empty file: $sfel"
    fi

    # per-element cargotype results: every element with a captain must be accounted for
    local ctel=elementFinder/macpha6.cargotype.elements.tsv
    if [[ -s $ctel ]]; then
        check_value "elements in $ctel" "$EXPECT_ELEMENTS" "$(grep -vc '^#' "$ctel" || true)"
        if [[ -n "$EXPECT_CARGOTYPE_ELEMENTS" ]]; then
            check_value "elements per cargotype status" "$EXPECT_CARGOTYPE_ELEMENTS" "$(grep -v '^#' "$ctel" | cut -f4 | sort | uniq -c | sed -E 's/^ *([0-9]+) (.*)$/\2:\1/' | paste -sd' ')"
        else
            echo "INFO  elements per cargotype status (no expected value set):"
            grep -v '^#' "$ctel" | cut -f4 | sort | uniq -c | sed 's/^/        /'
        fi
    else
        fail "missing or empty file: $ctel"
    fi

    # regions per family-subfamily-cargotype
    local counts=regionFinder/macpha6.famSubfamCargotype.region_counts.txt
    if [[ -n "$EXPECT_CARGOTYPE_REGIONS" ]]; then
        check_value "regions per family-subfamily-cargotype" "$EXPECT_CARGOTYPE_REGIONS" "$(cat "$counts" 2>/dev/null)"
    elif [[ -s $counts ]]; then
        echo "INFO  regions per family-subfamily-cargotype (no expected value set):"
        sed 's/^/        /' "$counts"
    fi

    # coverage: every element, including the one with a space in its header,
    # must be almost fully covered
    local run cov
    for run in single paired filtered; do
        cov=coverage/$run/$run.simreads.cov
        if [[ ! -s $cov ]]; then
            fail "missing or empty file: $cov"
        else
            check_value "elements in $cov" "$EXPECT_COVERAGE_ELEMENTS" "$(grep -vc '^#' "$cov" || true)"
            check_value "elements in $cov with fracCov >= $EXPECT_COVERAGE_MIN" "$EXPECT_COVERAGE_ELEMENTS" "$(awk -F'\t' -v m="$EXPECT_COVERAGE_MIN" '!/^#/ && $4 >= m' "$cov" | wc -l)"
            check_value "element with a space in its header in $cov" 1 "$(grep -c ' with a space' "$cov" || true)"
        fi
    done

    # starfish launch must find the same elements, classifications and regions as the separate commands
    check_line launch_typo "flankin"
    check_line launch_changed "add --restart"
    check_value "steps repeated by a second starfish launch" 0 "$(grep -c 'starting step' logs/launch_again.log || true)"
    local file
    for file in \
        geneFinder/macpha6.tyr.bed \
        elementFinder/macpha6.elements.bed \
        elementFinder/macpha6.elements.feat \
        elementFinder/macpha6.elements.fna \
        elementFinder/macpha6.elements.named.stats \
        elementFinder/macpha6.elements.ann.feat \
        elementFinder/macpha6.subfamily.downstream.S0.5.tsv \
        elementFinder/macpha6.cargotype.S0.5.tsv \
        regionFinder/macpha6.fog3.d600000.m1.regions.txt \
        regionFinder/macpha6.fog3.d600000.m1.dereplicated.txt \
        regionFinder/macpha6.famSubfamCargotype.region_counts.txt; do
        check_same "$file" "launch/out/$file"
    done

    # key output files
    check_file \
        geneFinder/macpha6_tyr.filt_intersect.gff \
        geneFinder/macpha6_tyr.filt_intersect.fas \
        geneFinder/macpha6_tyr.filt_intersect.ids \
        geneFinder/macpha6.bed \
        geneFinder/macpha6.tyr.bed \
        elementFinder/macpha6.insert.bed \
        elementFinder/macpha6.insert.stats \
        elementFinder/macpha6.elements.bed \
        elementFinder/macpha6.elements.feat \
        elementFinder/macpha6.elements.fna \
        elementFinder/macpha6.elements.named.stats \
        elementFinder/macpha6.elements.ann.feat \
        elementFinder/macpha6.cargotype.pairs.tsv \
        elementFinder/macpha6.subfamily.downstream.S0.5.tsv \
        elementFinder/macpha6.cargotype.S0.5.tsv \
        elementFinder/macpha6.cargotype.S0.5.element_qc.tsv \
        regionFinder/macpha6.fog3.d600000.m1.dereplicated.txt \
        regionFinder/macpha6.fog3.d600000.m1.regions.txt \
        regionFinder/macpha6.fog3.d600000.m1.region_genotype_jaccard.sim
    local mat
    for mat in regionFinder/*.mat; do check_file "$mat"; done

    # figures
    local dir
    for dir in pairViz genomeViz; do
        [[ -d $dir ]] && check_png "$dir" && check_same_files "$dir" "${dir}_threads" png
    done
    [[ -d pairViz ]] && check_same_files pairViz pairViz_threads links.tsv
    [[ -d pairAli ]] && check_same_files pairAli pairAli_threads mafft
    [[ -d locusViz ]] && check_png locusViz && check_labels locusViz
    [[ -d launch/out/pairViz ]] && check_value "figures in launch/out/pairViz" "$EXPECT_ELEMENTS" "$(find launch/out/pairViz -name '*.png' -size +0 | wc -l)"
    [[ -d launch/out/locusViz ]] && check_value "figures in launch/out/locusViz" "$(find locusViz -name '*.png' -size +0 | wc -l)" "$(find launch/out/locusViz -name '*.png' -size +0 | wc -l)"
    if [[ -d schematicViz ]]; then
        check_png schematicViz
        check_labels schematicViz
        check_file schematicViz/macpha6.mp040_s00001.svg
        check_value "tick marks in schematicViz" "$EXPECT_TICKS" "$(grep -c 'tick$' schematicViz/macpha6.mp040_s00001.ticks.config || true)"
    fi

    echo
    if [[ $FAILED -gt 0 ]]; then
        echo "[$(date)] $FAILED check(s) FAILED"
        exit 1
    fi
    echo "[$(date)] all checks passed"
}

main
