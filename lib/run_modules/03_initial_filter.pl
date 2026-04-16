#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

# ================================
# Parameters
# ================================
my ($sample_pos_freq, $mlst_mat_file, $candi_pos_freq, $candi_mat_file);
my ($gene_file, $rank_file, $report_file);

my $min_dep = 10;
my $low_f = 0.05;
my $high_f = 0.95;
my $min_count = 2;

my $min_support = 0;
my $max_against = 999999;
my $min_score = -999999;
my $top_n = 0;

$rank_file   = "st.rank.txt";
$report_file = "site_debug_report.txt";

GetOptions(
    'sample_pos_freq=s' => \$sample_pos_freq,
    'mlst_mat_file=s'   => \$mlst_mat_file,
    'candi_pos_freq=s'  => \$candi_pos_freq,
    'candi_mat_file=s'  => \$candi_mat_file,
    'gene_file=s'       => \$gene_file,
    'rank_file=s'       => \$rank_file,
    'report_file=s'     => \$report_file,

    'min_dep=i'      => \$min_dep,
    'low_f=f'        => \$low_f,
    'high_f=f'       => \$high_f,
    'min_count=i'    => \$min_count,
    'min_support=i'  => \$min_support,
    'max_against=i'  => \$max_against,
    'min_score=i'    => \$min_score,
    'top_n=i'        => \$top_n,
) or die "Error in parameters\n";

die "Missing required input\n" unless
    $sample_pos_freq && $mlst_mat_file &&
    $candi_pos_freq && $candi_mat_file &&
    $gene_file;

# ================================
# Load gene annotation
# ================================
my %genes;

open(my $FG, '<', $gene_file) or die $!;
while (<$FG>) {
    chomp;
    my ($gene, $chr, $start, $end) = split();
    next unless $chr;

    if ($start > $end) {
        ($start, $end) = ($end, $start);
    }

    push @{ $genes{$chr} }, [$start, $end, $gene];
}
close $FG;

sub find_gene {
    my ($chr, $pos) = @_;
    return "NA" unless exists $genes{$chr};

    for my $g (@{ $genes{$chr} }) {
        my ($s, $e, $name) = @$g;
        return $name if $pos >= $s && $pos <= $e;
    }
    return "intergenic";
}


sub parse_site {
    my ($s) = @_;
    my @parts = split(/_/, $s);

    my $alt = pop @parts;
    my $pos = pop @parts;
    my $chr = join("_", @parts);

    return ($chr, $pos);
}

# ================================
# Step1: site filtering
# ================================
open(my $F1, '<', $sample_pos_freq) or die $!;

my %freq;
my %anno;
my @candi_pos;

while (<$F1>) {
    chomp;
    my @f = split();
    next if /^#/;
    next unless @f >= 7;

    my $id = "$f[0]_$f[1]_$f[3]";

    if ($f[4] > $min_dep) {
        if ($f[6] < $low_f or $f[5] < $min_count) {
            $freq{$id} = 0;
        }
        elsif ($f[6] > $high_f or ($f[4]-$f[5]) < $min_count) {
            $freq{$id} = 1;
        }
        else {
            $freq{$id} = $f[6];
            push @candi_pos, $id;
            $anno{$id} = join("\t", @f);
        }
    }
}
close $F1;

print "Candidate sites before ST: ", scalar(@candi_pos), "\n";

# ================================
# Step2: read matrix
# ================================
open(my $F2, '<', $mlst_mat_file) or die $!;

my @sites;
my %geno;
my @st_scores;

my $line = 0;

while (<$F2>) {
    chomp;

    if ($line == 0) {
        @sites = split();
    } else {
        my @a = split();
        my $st = $a[0];

        my ($support, $against) = (0,0);

        for my $i (1..$#a) {
            next unless exists $freq{$sites[$i]};

            if (($a[$i]==0 and $freq{$sites[$i]}==1) or
                ($a[$i]==1 and $freq{$sites[$i]}==0)) {
                $against++;
            } else {
                $support++;
            }

            $geno{$sites[$i]}{$st} = $a[$i];
        }

        push @st_scores, {
            st=>$st,
            support=>$support,
            against=>$against,
            score=>$support-$against
        };
    }
    $line++;
}
close $F2;

# ================================
# ST filtering
# ================================
@st_scores = grep {
    $_->{support} >= $min_support &&
    $_->{against} <= $max_against &&
    $_->{score} >= $min_score
} @st_scores;

@st_scores = sort {
    $b->{score} <=> $a->{score}
} @st_scores;

@st_scores = @st_scores[0..$top_n-1] if $top_n>0 && @st_scores>$top_n;

my @candi_st = map {$_->{st}} @st_scores;

print "Candidate ST count: ", scalar(@candi_st), "\n";

# ================================
# DEBUG ANALYSIS
# ================================
open(my $DBG, '>', $report_file) or die $!;
print $DBG "Site\tGene\tStatus\n";

my (%stat, %gene_stat_pre, %gene_stat_post);

for my $site (@candi_pos) {
    my ($chr,$pos)=parse_site($site);
    my $gene=find_gene($chr,$pos);
    $gene_stat_pre{$gene}++;

    my $sum=0;
    my $seen=0;

    for my $st (@candi_st) {
        if (exists $geno{$site}{$st}) {
            $sum += $geno{$site}{$st};
            $seen++;
        }
    }

    my $status;

    if ($seen==0) {
        $status="missing_geno";
    }
    elsif ($sum==0) {
        $status="all_zero";
    }
    elsif ($sum==@candi_st) {
        $status="all_one";
    }
    else {
        $status="retained";
        $gene_stat_post{$gene}++;
    }

    $stat{$status}++;
    print $DBG "$site\t$gene\t$status\n";
}
close $DBG;

# ================================
# Summary
# ================================
print "\n===== DEBUG SUMMARY =====\n";

print "Site status:\n";
for my $k (qw(retained all_zero all_one missing_geno)) {
    print "  $k : ", ($stat{$k}||0), "\n";
}

print "\nGene distribution (pre-filter):\n";
for my $g (sort keys %gene_stat_pre) {
    print "  $g\t$gene_stat_pre{$g}\n";
}

print "\nGene distribution (final retained):\n";
for my $g (sort keys %gene_stat_post) {
    print "  $g\t$gene_stat_post{$g}\n";
}

print "\nDebug file: $report_file\n";
print "==========================\n";