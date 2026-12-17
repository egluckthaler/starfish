#!/usr/bin/env perl
use warnings;
use strict;
use Data::Dumper;
use File::Basename;
use Getopt::Long qw(:config auto_abbrev no_ignore_case);
use FindBin;
use lib "$FindBin::RealBin/../lib";
use Sort::Naturally;
use FileHandle;
use Cwd 'abs_path';
$|=1;

sub usage {
	my $message = shift;
	my $usage = qq/
usage: buildFamilyRefs.pl [args]

build the captain reference set used by starfish family (and starfish annotate)
from a reference alignment, tree and family table. Run this whenever the
reference captains, tree or family designations change.

Required:
-m, --msa         FILE   aligned FASTA of reference captains, outgroup included.
                         (the alignment the tree was inferred from)
-t, --tree        FILE   newick tree inferred from --msa, rooted on the outgroup.
-f, --families    FILE   2 column tsv: sequenceID, familyID. A header line is
                         allowed. Sequences missing from this file are kept in
                         the tree but belong to no family.
-g, --outgroup    STR    sequenceID(s) of the outgroup, comma separated.
-s, --subModel    STR    substitution model the tree was inferred with, in
                         raxml-ng syntax (e.g. Q.PFAM+FC+I+R10). An IQ-TREE
                         '+F' is translated to '+FC'.
-p, --proteins    FILE   FASTA of the full length reference captains (no
                         outgroup), written out for starfish annotate.
-o, --outdir      DIR    output directory (e.g. <starfish>\/db\/captainRefs).

Required, with defaults:
-T, --threads     INT    number of threads to use for parallel processes.
                         (default: 4)
--noFamilyLabel   STR    label for reference captains that are in no family.
                         (default: no_family)
--outgroupLabel   STR    label for the outgroup.
                         (default: outgroup)

Optional:
-h, --help               print more details and exit.

Requires raxml-ng and hmmbuild in your PATH. raxml-ng is only needed here,
not by starfish family.

/;
	if (not defined $message) {
		$message = $usage;
	} else {
		$message = "$message\nuse -h for more details\n\n" ;
	}
	die($message);
}

main: {

	# parse and check options
	my %opts;
	GetOptions(\%opts,
		'msa|m=s',
		'tree|t=s',
		'families|f=s',
		'outgroup|g=s',
		'subModel|submodel|s=s',
		'proteins|p=s',
		'outdir|o=s',
		'threads|T=i',
		'noFamilyLabel=s',
		'outgroupLabel=s',
		'h|help');
	Opts_check(\%opts);

	# check dependencies
	foreach my $exe ("raxml-ng", "hmmbuild") {
		my $found = `which $exe 2>&1`;
		die("error: can't exec $exe on commandline (are you sure its in your PATH?), exiting..\n") if ($found !~ m/\S/ || $found =~ m/no $exe/);
	}

	my $OUTDIR = $opts{'outdir'};
	my $datestring = localtime();

	#########################
	#### CHECK THE NAMES ####
	#########################

	$datestring = localtime();
	print "[$datestring] checking that sequence names match across files..\n";
	my ($msa, $msaOrder) = Read_fasta($opts{'msa'});
	my ($proteins, $proteinOrder) = Read_fasta($opts{'proteins'});
	my ($tips) = Read_tips($opts{'tree'});
	my ($families) = Read_families($opts{'families'}, $msa);
	my @outgroups = split/,/, $opts{'outgroup'};

	my @problems;
	push @problems, Compare_sets("alignment", $msa, "tree", $tips);
	push @problems, Compare_sets("tree", $tips, "alignment", $msa);
	push @problems, Compare_sets("family table", $families, "alignment", $msa);
	push @problems, Compare_sets("protein FASTA", $proteins, "alignment", $msa);
	foreach my $outgroup (@outgroups) {
		push @problems, "outgroup $outgroup is not in the alignment" if (not exists $msa->{$outgroup});
		push @problems, "outgroup $outgroup is also in the family table" if (exists $families->{$outgroup});
	}
	foreach my $seqID (@{$msaOrder}) {
		push @problems, "sequence name '$seqID' contains a character that breaks newick or jplace files" if ($seqID =~ m/[\s:;,\(\)\[\]'"]/);
	}
	my %lengths = map { length($msa->{$_}) => 1 } keys %{$msa};
	push @problems, "sequences in the alignment have different lengths: ".join(", ", sort { $a <=> $b } keys %lengths) if (scalar(keys %lengths) > 1);
	foreach my $familyID (values %{$families}) {
		push @problems, "family name '$familyID' contains ';', which gappa reads as a taxonomy level" if ($familyID =~ m/;/);
		push @problems, "family name '$familyID' collides with --noFamilyLabel or --outgroupLabel" if ($familyID eq $opts{'noFamilyLabel'} || $familyID eq $opts{'outgroupLabel'});
	}
	if (scalar(@problems) > 0) {
		print STDERR "[$datestring] error: the input files do not agree:\n";
		print STDERR "  $_\n" foreach (@problems);
		die("[$datestring] fix these and run again, exiting..\n");
	}
	my %familyCount;
	$familyCount{$_}++ foreach (values %{$families});
	print "[$datestring] ".scalar(@{$msaOrder})." aligned sequences, ".scalar(keys %{$families})." in ".scalar(keys %familyCount)." families, ".scalar(@outgroups)." outgroup\n";

	####################################
	#### OPTIMIZE MODEL WITH RAXML-NG ####
	####################################

	# branch lengths and model parameters are re-optimized on the fixed topology, so that
	# epa-ng places queries under the same model the tree was built with
	my $model = $opts{'subModel'};
	$model =~ s/\+F(?=\+|$)/+FC/;
	$datestring = localtime();
	print "[$datestring] optimizing branch lengths and $model parameters with raxml-ng --evaluate..\n";
	my $evalDir = "$OUTDIR/raxml";
	system("mkdir -p $evalDir");
	my ($cleanAfa) = Print_fasta("$evalDir/input.afa", $msa, $msaOrder);
	my ($failCheck) = system("raxml-ng --evaluate --redo --msa $evalDir/input.afa --tree $opts{tree} --model $model --threads $opts{threads} --prefix $evalDir/captainRefs > $evalDir/raxml-ng.out 2>&1");
	$datestring = localtime();
	if ($failCheck != 0) { die "\n\n[$datestring] error: could not execute raxml-ng on commandline, see $evalDir/raxml-ng.out, exiting..\n$!\n";}
	system("cp $evalDir/captainRefs.raxml.bestTree $OUTDIR/captainRefs.newick");

	# epa-ng does not know every named matrix that raxml-ng does (e.g. Q.PFAM), so write the
	# optimized model out with its exchangeabilities and frequencies spelled out
	my ($explicitModel) = Explicit_model("$evalDir/captainRefs.raxml.log", "$evalDir/captainRefs.raxml.bestModel");
	my ($modelOUT) = Open_FH("$OUTDIR/captainRefs.model");
	print $modelOUT "$explicitModel\n";
	close($modelOUT);
	my ($logLikelihood) = `grep 'Final LogLikelihood' $evalDir/captainRefs.raxml.log`;
	$logLikelihood = '' if (not defined $logLikelihood);
	chomp $logLikelihood;

	#######################################
	#### ALIGNMENT AND PLACEMENT HMM ####
	#######################################

	$datestring = localtime();
	print "[$datestring] writing the reference alignment and building the placement HMM..\n";
	system("cp $evalDir/input.afa $OUTDIR/captainRefs.afa");
	# --hand with an all-'x' RF line makes every alignment column a match state, so hmmalign
	# returns queries in the reference alignment's columns
	Print_stockholm("$evalDir/captainRefs.sto", $msa, $msaOrder, 1);
	($failCheck) = system("hmmbuild --hand --amino -n captainRefsAlign $OUTDIR/captainRefs.align.hmm $evalDir/captainRefs.sto > $evalDir/hmmbuild.log 2>&1");
	$datestring = localtime();
	if ($failCheck != 0) { die "\n\n[$datestring] error: could not execute hmmbuild on commandline, see $evalDir/hmmbuild.log, exiting..\n$!\n";}

	#######################
	#### TAXONOMY FILES ####
	#######################

	my %isOutgroup = map { $_ => 1 } @outgroups;
	my ($taxOUT) = Open_FH("$OUTDIR/captainRefs.taxonomy.tsv");
	foreach my $seqID (@{$msaOrder}) {
		if (exists $isOutgroup{$seqID}) {
			print $taxOUT "$seqID\t$opts{outgroupLabel}\n";
		} elsif (exists $families->{$seqID}) {
			print $taxOUT "$seqID\t$families->{$seqID}\n";
		} else {
			print $taxOUT "$seqID\t$opts{noFamilyLabel}\n";
		}
	}
	close($taxOUT);
	my ($outOUT) = Open_FH("$OUTDIR/captainRefs.outgroup.txt");
	print $outOUT "$_\n" foreach (@outgroups);
	close($outOUT);

	###############################
	#### ANNOTATION HMM ####
	###############################

	# one profile built from every reference captain, for validating YR hits in starfish annotate.
	# built without --hand so that hmmbuild picks consensus columns, as it would for any alignment
	$datestring = localtime();
	print "[$datestring] building the captain HMM for starfish annotate..\n";
	Print_stockholm("$evalDir/captainAnnotate.sto", $msa, [grep { !exists $isOutgroup{$_} } @{$msaOrder}], 0);
	($failCheck) = system("hmmbuild --amino -n captainRefs $OUTDIR/captainRefs_1028.hmm $evalDir/captainAnnotate.sto >> $evalDir/hmmbuild.log 2>&1");
	$datestring = localtime();
	if ($failCheck != 0) { die "\n\n[$datestring] error: could not execute hmmbuild for the annotation HMM, see $evalDir/hmmbuild.log, exiting..\n$!\n";}

	# full length captains for metaeuk in starfish annotate
	Print_fasta("$OUTDIR/captainRefs_1028.fasta", $proteins, $proteinOrder);

	################
	#### README ####
	################

	my $raxmlVersion = `raxml-ng --version 2>&1 | grep -m1 RAxML-NG`;
	my $hmmerVersion = `hmmbuild -h 2>&1 | grep -m1 HMMER`;
	chomp($raxmlVersion, $hmmerVersion);
	$raxmlVersion =~ s/^\s+//;
	$hmmerVersion =~ s/^#\s*//;
	$datestring = localtime();
	my ($readOUT) = Open_FH("$OUTDIR/README.md");
	print $readOUT "# Captain reference set

Built with aux/buildFamilyRefs.pl on $datestring.

| File | Contents |
| --- | --- |
| captainRefs_1028.fasta | ".scalar(@{$proteinOrder})." full length reference captains (starfish annotate -P) |
| captainRefs_1028.hmm | one profile HMM built from all ".(scalar(@{$msaOrder}) - scalar(@outgroups))." reference captains (starfish annotate -p) |
| captainRefs.afa | reference alignment, ".scalar(@{$msaOrder})." sequences x ".(keys %lengths)[0]." columns, outgroup included |
| captainRefs.newick | reference tree, branch lengths re-optimized with raxml-ng --evaluate |
| captainRefs.model | substitution model for epa-ng, parameters spelled out |
| captainRefs.align.hmm | HMM of the whole alignment, every column a match state; used only to align queries to the reference |
| captainRefs.taxonomy.tsv | gappa taxon file: one familyID per reference, '$opts{noFamilyLabel}' for references in no family |
| captainRefs.outgroup.txt | outgroup sequence(s) |

Inputs: ".join(", ", map { basename($_) } ($opts{msa}, $opts{tree}, $opts{families}, $opts{proteins})).".
Model: $model. $logLikelihood
Tools: $raxmlVersion; $hmmerVersion.
";
	close($readOUT);

	$datestring = localtime();
	print "[$datestring] reference set written to $OUTDIR (intermediate files in $evalDir)\n";
	print "[$datestring] done\n";
}

sub Explicit_model {
	my ($log, $bestModel) = @_;
	open(my $IN, '<', $log) or usage("\nError: can't open $log for reading\n");
	my ($rates, $freqs);
	while (my $line = <$IN>) {
		$rates = $1 if ($line =~ m/Substitution rates \([^\)]+\): ([\d\.\s]+)$/);
		$freqs = $1 if ($line =~ m/Base frequencies \([^\)]+\): ([\d\.\s]+)$/);
	}
	close($IN);
	usage("\nError: could not find substitution rates and frequencies in $log\n") if (!defined($rates) || !defined($freqs));
	my @rates = split/\s+/, $rates;
	my @freqs = split/\s+/, $freqs;
	@rates = grep { m/\S/ } @rates;
	@freqs = grep { m/\S/ } @freqs;
	usage("\nError: expected 190 amino acid exchangeabilities and 20 frequencies in $log, found ".scalar(@rates)." and ".scalar(@freqs)."\n") if (scalar(@rates) != 190 || scalar(@freqs) != 20);

	open(my $BEST, '<', $bestModel) or usage("\nError: can't open $bestModel for reading\n");
	my $best = <$BEST>;
	close($BEST);
	chomp $best;
	$best =~ s/,.*$//; # drop partition name
	# keep everything after the matrix and frequency components (invariant sites, rate heterogeneity)
	my @components = split/\+(?![^\{]*\})/, $best;
	shift @components; # the matrix
	my @rest = grep { $_ !~ m/^F/ } @components;
	return(join("+", "PROTGTR{".join("/", @rates)."}", "FU{".join("/", @freqs)."}", @rest));
}

sub Print_stockholm {
	my ($file, $msa, $order, $addRF) = @_;
	my $width = 0;
	foreach my $seqID (@{$order}, '#=GC RF') {
		$width = length($seqID) if (length($seqID) > $width);
	}
	$width += 2;
	my ($OUT) = Open_FH($file);
	print $OUT "# STOCKHOLM 1.0\n\n";
	foreach my $seqID (@{$order}) {
		printf $OUT "%-${width}s%s\n", $seqID, $msa->{$seqID};
	}
	printf $OUT "%-${width}s%s\n", '#=GC RF', 'x' x length($msa->{$order->[0]}) if ($addRF == 1);
	print $OUT "//\n";
	close($OUT);
}

sub Print_fasta {
	my ($file, $seqs, $order) = @_;
	my ($OUT) = Open_FH($file);
	print $OUT ">$_\n$seqs->{$_}\n" foreach (@{$order});
	close($OUT);
	return($file);
}

sub Compare_sets {
	my ($nameA, $setA, $nameB, $setB) = @_;
	my @missing = nsort grep { not exists $setB->{$_} } keys %{$setA};
	return() if (scalar(@missing) == 0);
	my $shown = join(", ", @missing[0 .. ($#missing < 9 ? $#missing : 9)]);
	$shown .= ", ..." if (scalar(@missing) > 10);
	return(scalar(@missing)." name(s) in the $nameA are not in the $nameB: $shown");
}

sub Read_families {
	my ($file, $msa) = @_;
	my %families;
	open(my $IN, '<', $file) or usage("\nError: can't open $file for reading\n");
	my $lineCount = 0;
	while (my $line = <$IN>) {
		chomp $line;
		$line =~ s/\r$//;
		$lineCount++;
		next if ($line =~ m/^#/ || $line =~ m/^\s*$/);
		my ($seqID, $familyID) = split("\t", $line);
		next if ($lineCount == 1 && not exists $msa->{$seqID}); # header line
		next if (!defined($familyID) || $familyID !~ m/\S/);
		$familyID =~ s/^\s+|\s+$//g;
		$families{$seqID} = $familyID;
	}
	return(\%families);
}

sub Read_tips {
	my ($file) = @_;
	open(my $IN, '<', $file) or usage("\nError: can't open $file for reading\n");
	my $newick = join("", <$IN>);
	close($IN);
	$newick =~ s/\[[^\]]*\]//g; # drop comments
	my %tips;
	while ($newick =~ m/[\(,]\s*([^\(\),:;]+?)\s*(?=[:,\)])/g) {
		$tips{$1} = 1;
	}
	return(\%tips);
}

sub Read_fasta {
	my ($file) = @_;
	my (%seqs, @order, $header);
	open(my $IN, '<', $file) or usage("\nError: can't open $file for reading\n");
	while (my $line = <$IN>) {
		chomp $line;
		$line =~ s/\r$//;
		next if ($line =~ m/^\s*$/);
		if ($line =~ m/^>(\S+)/) {
			$header = $1;
			die("Error: $header appears more than once in $file, exiting..\n") if (exists $seqs{$header});
			push @order, $header;
			$seqs{$header} = "";
		} else {
			$line =~ s/\s//g;
			$seqs{$header} .= uc($line);
		}
	}
	return(\%seqs, \@order);
}

sub Open_FH {
	my ($file, $header) = @_;
	open(my $fileout, '>', $file) or die("Error: cannot open $file for writing\n");
	$fileout->autoflush(1);
	print $fileout "$header" if (defined $header);
	return($fileout);
}

sub Opts_check {
	my ($opts) = @_;
	usage() if (exists $opts->{'h'});
	usage("\nError: no arguments provided\n") if (scalar keys %{$opts} == 0);
	foreach my $file ('msa', 'tree', 'families', 'proteins') {
		usage("\nError: please provide a file to --$file\n") if (not defined $opts->{$file});
		usage("\nError: the file provided to --$file does not exist\n") if (! -f $opts->{$file});
	}
	usage("\nError: please provide sequenceID(s) to --outgroup\n") if (not defined $opts->{'outgroup'});
	usage("\nError: please provide a model to --subModel\n") if (not defined $opts->{'subModel'});
	usage("\nError: please provide a directory to --outdir\n") if (not defined $opts->{'outdir'});
	system("mkdir -p $opts->{outdir}") if (! -d $opts->{'outdir'});
	$opts->{'outdir'} = abs_path($opts->{'outdir'});
	if (not defined $opts->{'threads'}) {
		$opts->{'threads'} = 4;
	} elsif ($opts->{'threads'} !~ m/^\d+$/) {
		usage("\nError: the argument for --threads must be an integer\n");
	}
	$opts->{'noFamilyLabel'} = 'no_family' if (not defined $opts->{'noFamilyLabel'});
	$opts->{'outgroupLabel'} = 'outgroup' if (not defined $opts->{'outgroupLabel'});
	usage("\nError: --noFamilyLabel and --outgroupLabel must differ\n") if ($opts->{'noFamilyLabel'} eq $opts->{'outgroupLabel'});
}
