#!/usr/bin/env perl
use warnings;
use strict;
use Data::Dumper;
use File::Basename;
use File::Find;
use Getopt::Std;
use FileHandle;
use Sort::Naturally;
$|=1;

sub usage {
	my $message = shift;
	my $usage = qq/
usage: $0 [OPTIONS]

Required:
-i    DIR     directory containing the output of all per-genome starfish insert runs
              (searched recursively for *.insert.bed and *.insert.stats files)
-b    FILE    the complete BED file that was split by genome to create the input
              for each per-genome starfish insert run (e.g. output by starfish sketch)
-x    STR     prefix for naming the merged output files
-o    DIR     output directory

Required, with defaults:
-s    STR     character separating genomeID from contigID (default: '_')\n/;

	if (not defined $message) {
		$message = qq/
This script merges the output of starfish insert runs that were parallelized by genome
(i.e., each run used a BED file containing the candidate captains of a single genome, and
a BLAST database containing all genomes) into a single <prefix>.insert.bed and
<prefix>.insert.stats file that can be used as input for downstream starfish commands.

starfish insert does not print a .insert.bed file for genomes where no new boundaries were
found. For these genomes, the features from the -b BED file are carried over to the merged
.insert.bed file unchanged, so that the merged file contains all features from -b. These
genomes are listed at the end of the run so that failed jobs can be identified.

WARNING: a starfish insert run that is only given the captains of a single genome can't
ignore the regions upstream of captains in other genomes, and may report them as false
secondary insertion sites. If possible, use a single starfish insert command with the
complete BED file instead, and set --threads to the number of genomes to process at the
same time.\n\n/;
	} else {
		$message = "\n$message\nuse -h for more details\n" ;
	}
	die($usage, $message);
}

main: {
	my %opts;
	getopt('i:b:x:o:s:h', \%opts);
	Opts_check(\%opts);

	# find all per-genome insert output files
	my (@bedFiles, @statsFiles);
	find(sub {
		return if (! -f $_);
		push @bedFiles, $File::Find::name if ($_ =~ m/\.insert\.bed$/);
		push @statsFiles, $File::Find::name if ($_ =~ m/\.insert\.stats$/);
	}, $opts{'i'});
	@bedFiles = nsort(@bedFiles);
	@statsFiles = nsort(@statsFiles);

	my $datestring = localtime();
	print "[$datestring] found ".scalar(@bedFiles)." .insert.bed files and ".scalar(@statsFiles)." .insert.stats files in $opts{'i'}\n";
	if (scalar(@bedFiles) == 0) { die "\n\n[$datestring] error: could not find any .insert.bed files in $opts{'i'}, exiting..\n";}

	# don't let the merged files overwrite or include themselves, in case -o is located within -i
	my $bedOutfile = "$opts{'o'}/$opts{'x'}.insert.bed";
	my $statsOutfile = "$opts{'o'}/$opts{'x'}.insert.stats";
	@bedFiles = grep { Same_file($_, $bedOutfile) == 0 } @bedFiles;
	@statsFiles = grep { Same_file($_, $statsOutfile) == 0 } @statsFiles;

	# read in all features from the per-genome .insert.bed files
	# keep track of which file each genome came from, so that genomes found in multiple files can be flagged
	my ($insertFeatures, $genome2bedFile) = Parse_insert_beds(\@bedFiles, $opts{'s'});

	# read in all features from the original BED file, and carry over any genomes not present in the per-genome .insert.bed files
	my ($originalFeatures, $originalGenomes) = Parse_bed_by_genome($opts{'b'}, $opts{'s'});
	my @missingGenomes;
	foreach my $genome (nsort keys %{$originalGenomes}) {
		next if (exists $genome2bedFile->{$genome});
		push @missingGenomes, $genome;
		push @{$insertFeatures}, @{$originalFeatures->{$genome}};
	}

	# warn about genomes in the .insert.bed files that are not in the original BED file
	foreach my $genome (nsort keys %{$genome2bedFile}) {
		next if (exists $originalGenomes->{$genome});
		$datestring = localtime();
		print "[$datestring] warning: genome $genome is present in $genome2bedFile->{$genome} but not in $opts{'b'}\n";
	}

	# print merged bed file, sorted in the same way as starfish insert sorts its output
	Print_sorted_bed($insertFeatures, $bedOutfile);

	# concatenate stats files, keeping only the first header
	my $statsLines = Print_merged_stats(\@statsFiles, $statsOutfile);

	$datestring = localtime();
	print "[$datestring] printed ".scalar(@{$insertFeatures})." features to $bedOutfile and $statsLines insertions to $statsOutfile\n";
	if (scalar(@missingGenomes) > 0) {
		print "[$datestring] ".scalar(@missingGenomes)." genomes in $opts{'b'} had no .insert.bed file in $opts{'i'}, so their features were carried over from $opts{'b'} unchanged.\n";
		print "[$datestring] this is expected if starfish insert found no new boundaries in these genomes, but check their logs in case a job failed:\n";
		print join("\n", @missingGenomes)."\n";
	}
	$datestring = localtime();
	print "[$datestring] done\n";
}

sub Parse_insert_beds {
	my ($bedFiles, $SEP) = @_;
	my (@features, %genome2bedFile);
	foreach my $bedFile (@{$bedFiles}) {
		my %genomesInFile;
		my $datestring = localtime();
		open(my $IN, '<', $bedFile) or die("\n\n[$datestring] error: cannot open $bedFile for reading, exiting..\n");
		while (my $line = <$IN>) {
			chomp $line;
			next if ($line =~ m/^\s*$/);
			next if ($line =~ m/^#/);
			my ($contigID) = split/\t/, $line;
			my ($genome) = split/$SEP/, $contigID;
			$genomesInFile{$genome} = 1;
			push @features, $line;
		}
		close($IN);

		# the same genome should never be present in more than one .insert.bed file
		foreach my $genome (keys %genomesInFile) {
			if (exists $genome2bedFile{$genome}) {
				$datestring = localtime();
				die("\n\n[$datestring] error: genome $genome is present in both $genome2bedFile{$genome} and $bedFile. Each genome should be present in only one .insert.bed file (if you ran multiple rounds of starfish insert, merge each round separately), exiting..\n");
			}
			$genome2bedFile{$genome} = $bedFile;
		}
	}
	return(\@features, \%genome2bedFile);
}

sub Parse_bed_by_genome {
	my ($bedFile, $SEP) = @_;
	my (%features, %genomes);
	my $datestring = localtime();
	open(my $IN, '<', $bedFile) or die("\n\n[$datestring] error: cannot open $bedFile for reading, exiting..\n");
	while (my $line = <$IN>) {
		chomp $line;
		next if ($line =~ m/^\s*$/);
		next if ($line =~ m/^#/);
		my ($contigID) = split/\t/, $line;
		my ($genome) = split/$SEP/, $contigID;
		push @{$features{$genome}}, $line;
		$genomes{$genome} = 1;
	}
	close($IN);
	return(\%features, \%genomes);
}

sub Print_sorted_bed {
	my ($features, $outfile) = @_;

	# sort by contigID, regionID, position, featureID, the same as Print_bed in starfish insert
	my %sorted;
	foreach my $line (@{$features}) {
		my ($contigID, $begin, $end, $featureID, $idtag, $strand, $regionID) = split/\t/, $line;
		push @{$sorted{$contigID}{$regionID}{$begin}{$featureID}}, $line;
	}
	my ($OUT) = Open_FH($outfile);
	foreach my $contigID (nsort keys %sorted) {
		foreach my $regionID (nsort keys %{$sorted{$contigID}}) {
			foreach my $position (sort {$a <=> $b} keys %{$sorted{$contigID}{$regionID}}) {
				foreach my $featureID (nsort keys %{$sorted{$contigID}{$regionID}{$position}}) {
					print $OUT join("\n", @{$sorted{$contigID}{$regionID}{$position}{$featureID}})."\n";
				}
			}
		}
	}
}

sub Print_merged_stats {
	my ($statsFiles, $outfile) = @_;
	my ($OUT) = Open_FH($outfile);
	my $headerPrinted = 0;
	my $lineCount = 0;
	foreach my $statsFile (@{$statsFiles}) {
		my $datestring = localtime();
		open(my $IN, '<', $statsFile) or die("\n\n[$datestring] error: cannot open $statsFile for reading, exiting..\n");
		while (my $line = <$IN>) {
			next if ($line =~ m/^\s*$/);
			if ($line =~ m/^#/) {
				print $OUT $line if ($headerPrinted == 0);
				$headerPrinted = 1;
				next;
			}
			print $OUT $line;
			$lineCount++;
		}
		close($IN);
	}
	return($lineCount);
}

sub Same_file {
	my ($fileA, $fileB) = @_;
	return(0) if (! -e $fileA || ! -e $fileB);
	my ($devA, $inodeA) = stat($fileA);
	my ($devB, $inodeB) = stat($fileB);
	return(1) if (($devA == $devB) && ($inodeA == $inodeB));
	return(0);
}

sub Open_FH {
	my ($file) = @_;
	my $datestring = localtime();
	open(my $OUT, '>', $file) or die("\n\n[$datestring] error: cannot open $file for writing, exiting..\n");
	return($OUT);
}

sub Opts_check {
	my ($opts) = @_;
	usage() if (exists $opts->{'h'});
	usage(" ") if (scalar keys %{$opts} == 0);
	usage("\nError: please provide a directory to -i\n") if (not defined $opts->{'i'});
	usage("\nError: the directory provided to -i does not exist\n") if (! -d $opts->{'i'});
	usage("\nError: please provide a file to -b\n") if (not defined $opts->{'b'});
	usage("\nError: the file provided to -b does not exist\n") if (! -f $opts->{'b'});
	usage("\nError: please provide a string to -x\n") if (not defined $opts->{'x'});
	usage("\nError: please provide a directory to -o\n") if (not defined $opts->{'o'});
	usage("\nError: the directory provided to -o does not exist\n") if (! -d $opts->{'o'});
	if (not defined $opts->{'s'}) {
		$opts->{'s'} = '_';
	}
}
