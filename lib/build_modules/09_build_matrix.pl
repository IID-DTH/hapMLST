#!/usr/bin/perl
use strict;
use warnings;
use autodie;
use Getopt::Long;
use File::Basename;
use File::Spec;

my $mlst_file     = '';
my $snp_dir       = './snps';
my $blast_dir     = './blast_results';
my $out_file      = './final_matrix.raw.tsv';
my $keep_pos_map  = 0;
my $help          = 0;

GetOptions(
    'mlst|m=s'       => \$mlst_file,
    'snp-dir=s'      => \$snp_dir,
    'blast-dir=s'    => \$blast_dir,
    'out|o=s'        => \$out_file,
    'keep-pos-map!'  => \$keep_pos_map,
    'help|h'         => \$help,
) or die usage();

die usage() if $help;
die usage() unless $mlst_file;

sub usage {
    return <<"EOF";
Usage:
  perl 09_build_matrix.pl --mlst mlst_matrix.tsv [--snp-dir ./snps] [--blast-dir ./blast_results] [--out final_matrix.raw.tsv] [--keep-pos-map]

Options:
  --mlst, -m        MLST matrix file (required)
  --snp-dir         Directory containing final_*.vcf [default: ./snps]
  --blast-dir       Directory containing *.blast    [default: ./blast_results]
  --out, -o         Output matrix file              [default: ./final_matrix.raw.tsv]
  --keep-pos-map    Keep intermediate *_pos_map.tsv for debugging
  --help, -h        Show this help
EOF
}

sub log_info {
    my ($msg) = @_;
    my $time = localtime();
    print STDERR "[$time] [INFO] $msg\n";
}

sub log_warn {
    my ($msg) = @_;
    my $time = localtime();
    print STDERR "[$time] [WARN] $msg\n";
}

sub log_die {
    my ($msg) = @_;
    my $time = localtime();
    die "[$time] [ERROR] $msg\n";
}

sub parse_blast_info {
    my ($blast_file) = @_;
    open my $bfh, '<', $blast_file;
    my $line;
    while (<$bfh>) {
        chomp;
        next if /^\s*$/;
        $line = $_;
        last;
    }
    close $bfh;

    log_die("Empty BLAST file: $blast_file") unless defined $line;

    my @f = split /\t/, $line;
    log_die("Invalid BLAST format in $blast_file") unless @f >= 10;

    my $contig = $f[1];
    my $sstart = $f[8];
    my $send   = $f[9];

    my ($ref_start, $ref_end, $direction);
    if ($sstart <= $send) {
        ($ref_start, $ref_end, $direction) = ($sstart, $send, 'forward');
    } else {
        ($ref_start, $ref_end, $direction) = ($send, $sstart, 'reverse');
    }

    return ($contig, $ref_start, $ref_end, $direction);
}

sub site_sort {
    my ($a1, $a2) = @_;

    my ($chr1, $pos1, $alt1) = $a1 =~ /^(.+)_([0-9]+)_([^_]+)$/;
    my ($chr2, $pos2, $alt2) = $a2 =~ /^(.+)_([0-9]+)_([^_]+)$/;

    if (defined $chr1 && defined $chr2) {
        return $chr1 cmp $chr2
            || $pos1 <=> $pos2
            || $alt1 cmp $alt2;
    }

    return $a1 cmp $a2;
}

sub st_sort {
    my ($x, $y) = @_;
    if ($x =~ /^\d+$/ && $y =~ /^\d+$/) {
        return $x <=> $y;
    }
    return $x cmp $y;
}

# ------------------------------------------------------------
# 0. check input
# ------------------------------------------------------------
-f $mlst_file or log_die("MLST file not found: $mlst_file");
-d $snp_dir   or log_die("SNP directory not found: $snp_dir");
-d $blast_dir or log_die("BLAST directory not found: $blast_dir");

log_info("MLST matrix: $mlst_file");
log_info("SNP dir: $snp_dir");
log_info("BLAST dir: $blast_dir");
log_info("Output file: $out_file");
log_info("Keep pos_map: " . ($keep_pos_map ? "YES" : "NO"));

# ------------------------------------------------------------
# 1. read final_*.vcf and build in-memory gene_data
#    gene_data{gene}{allele_name}{site_id} = value
# ------------------------------------------------------------
my %gene_data;
my %all_sites;

opendir(my $dh, $snp_dir);
my @vcf_files = sort grep { /^final_(.+)\.vcf$/ && -f File::Spec->catfile($snp_dir, $_) } readdir($dh);
closedir $dh;

@vcf_files or log_die("No final_*.vcf found in $snp_dir");

log_info("Found " . scalar(@vcf_files) . " final VCF files");

for my $file (@vcf_files) {
    my ($gene) = $file =~ /^final_(.+)\.vcf$/;
    my $vcf_path   = File::Spec->catfile($snp_dir, $file);
    my $blast_file = File::Spec->catfile($blast_dir, "$gene.blast");

    unless (-f $blast_file) {
        log_warn("Missing BLAST file for $gene: $blast_file, skip");
        next;
    }

    my ($contig, $ref_start, $ref_end, $direction) = parse_blast_info($blast_file);

    log_info("Processing gene: $gene");
    log_info("  BLAST mapping: contig=$contig start=$ref_start end=$ref_end direction=$direction");

    open my $vfh, '<', $vcf_path;

    my @samples;
    my $header_found = 0;
    my $record_count = 0;

    my $pos_map_fh;
    if ($keep_pos_map) {
        my $pos_map_file = File::Spec->catfile($snp_dir, "${gene}_pos_map.tsv");
        open $pos_map_fh, '>', $pos_map_file;
        log_info("  Writing intermediate file: $pos_map_file");
    }

    while (<$vfh>) {
        chomp;
        next if /^\s*$/;

        if (/^#CHROM/) {
            my @cols = split /\t/;
            @samples = @cols[9 .. $#cols];
            $header_found = 1;

            log_info("  Sample columns in VCF: " . scalar(@samples));

            if ($keep_pos_map) {
                print $pos_map_fh "pos\t", join("\t", @samples), "\n";
            }
            next;
        }

        next if /^#/;
        next unless $header_found;

        my @f = split /\t/;
        next unless @f >= 10;

        my $vcf_pos = $f[1];
        my $alt     = $f[4];

        my $ref_pos;
        if ($direction eq 'forward') {
            $ref_pos = $ref_start + $vcf_pos - 1;
        } else {
            $ref_pos = $ref_end - $vcf_pos + 1;
        }

        my $site_id = $contig . "_" . $ref_pos . "_" . $alt;
        $all_sites{$site_id} = 1;

        my @vals;
        for my $i (0 .. $#samples) {
            my $sample_name = $samples[$i];
            my $value = defined $f[9 + $i] && $f[9 + $i] ne '' ? $f[9 + $i] : 0;
            $gene_data{$gene}{$sample_name}{$site_id} = $value;
            push @vals, $value;
        }

        if ($keep_pos_map) {
            print $pos_map_fh $site_id, "\t", join("\t", @vals), "\n";
        }

        $record_count++;
    }

    close $vfh;
    close $pos_map_fh if $keep_pos_map;

    unless ($header_found) {
        log_warn("  No #CHROM header found in $vcf_path");
        next;
    }

    log_info("  Variant records processed: $record_count");
}

# ------------------------------------------------------------
# 2. collect all sites
# ------------------------------------------------------------
my @sites = sort { site_sort($a, $b) } keys %all_sites;
@sites or log_die("No SNP sites collected from VCF files");
log_info("Total unique sites: " . scalar(@sites));

# ------------------------------------------------------------
# 3. read MLST matrix
# ------------------------------------------------------------
my %st_data;
open my $mlst_fh, '<', $mlst_file;

my $header = <$mlst_fh>;
defined $header or log_die("Empty MLST matrix file: $mlst_file");
chomp $header;

my @genes = split /\t/, $header;
shift @genes;

@genes or log_die("No gene columns found in MLST matrix header");
log_info("Genes in MLST matrix: " . join(", ", @genes));

my $st_count = 0;
while (<$mlst_fh>) {
    chomp;
    next if /^\s*$/;

    my ($st, @alleles) = split /\t/;
    next unless defined $st && $st ne '';

    $st_data{$st} = {};
    for my $i (0 .. $#genes) {
        my $gene   = $genes[$i];
        my $allele = defined $alleles[$i] ? $alleles[$i] : 0;
        $st_data{$st}{$gene} = $allele;
    }
    $st_count++;
}
close $mlst_fh;

$st_count or log_die("No ST records found in MLST matrix");
log_info("Total ST records: $st_count");

# ------------------------------------------------------------
# 4. write final matrix
# ------------------------------------------------------------
open my $out_fh, '>', $out_file;

print $out_fh "ST\t", join("\t", @sites), "\n";

my $written_st = 0;
my $missing_allele_warn = 0;

for my $st (sort { st_sort($a, $b) } keys %st_data) {
    print $out_fh "ST_$st";

    my %site_values;

    for my $gene (@genes) {
        my $allele = $st_data{$st}{$gene};
        $allele = 0 unless defined $allele && $allele ne '';

        my $allele_key = "${gene}_$allele";

        if (exists $gene_data{$gene} && exists $gene_data{$gene}{$allele_key}) {
            for my $pos (keys %{ $gene_data{$gene}{$allele_key} }) {
                $site_values{$pos} = $gene_data{$gene}{$allele_key}{$pos};
            }
        } else {
            $missing_allele_warn++;
            log_warn("Missing allele profile: ST=$st gene=$gene allele=$allele_key") if $missing_allele_warn <= 20;
        }
    }

    for my $site (@sites) {
        my $value = exists $site_values{$site} ? $site_values{$site} : 0;
        print $out_fh "\t$value";
    }
    print $out_fh "\n";
    $written_st++;
}

close $out_fh;

log_info("Final matrix written: $out_file");
log_info("Total ST written: $written_st");
log_info("Done");