#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

# ------------------
# defaults
# ------------------
my $sample_pos_freq   = "";
my $mlst_mat_file     = "";
my $candi_pos_freq    = "";
my $candi_mat_file    = "";

my $min_pos_qual      = 2;      
my $min_allele_count = 2;      
my $low_freq_cut      = 0.05;   
my $high_freq_cut     = 0.95;   
my $min_alt_sites     = 2;      
my $max_line_for_candi = 1;    
my $min_sum_geno_pos  = 0;      
my $max_sum_geno_pos  = undef;  

my $stats_file = "";
my $help = 0;

GetOptions(
  "sample_pos_freq=s" => \$sample_pos_freq,
  "mlst_mat_file=s"   => \$mlst_mat_file,
  "candi_pos_freq=s"  => \$candi_pos_freq,
  "candi_mat_file=s"  => \$candi_mat_file,

  "min_qual=i"         => \$min_pos_qual,
  "min_diff=i"         => \$min_allele_count,
  "low_freq=f"         => \$low_freq_cut,
  "high_freq=f"        => \$high_freq_cut,
  "min_sites=i"        => \$min_alt_sites,
  "max_against=i"      => \$max_line_for_candi,

  "stats=s"            => \$stats_file,
  "help|h"             => \$help,
) or die "Error in command line arguments\n";

if ($help) {
  print STDERR <<"EOF";
Usage:
  perl 03_filter_candidate_parameters.pl [options] \
    --sample_pos_freq POS_FREQ --mlst_mat_file final_matrix.tsv \
    --candi_pos_freq PREFIX.candi_pos --candi_mat_file PREFIX.candi_mat \
    [--min_sites N] [--min_qual N] [--min_diff N] [--low_freq F] [--high_freq F] [--max_against N] \
    [--stats stats.tsv]

EOF
  exit 0;
}

# 兼容原“4个位置参数”调用方式
if ($sample_pos_freq eq "" && @ARGV >= 4) {
  ($sample_pos_freq, $mlst_mat_file, $candi_pos_freq, $candi_mat_file) = @ARGV[0..3];
}

die "Missing required args: sample_pos_freq mlst_mat_file candi_pos_freq candi_mat_file\n"
  if $sample_pos_freq eq "" || $mlst_mat_file eq "" || $candi_pos_freq eq "" || $candi_mat_file eq "";

# ---------- stats accumulators ----------
my %S = (
  input_lines_pos_freq => 0,
  kept_alt_sites => 0,
  freq0 => 0,
  freq1 => 0,
  freq_numeric => 0,
  candidate_sites_written => 0,
  mlst_rows => 0,
  first_filter_output_lines => 0,
  unique_first_filter_ST => 0,
);

# ----------------------------
# 1) read sample pos freq
# ----------------------------
open(my $F1, '<', $sample_pos_freq) or die "Cannot open $sample_pos_freq: $!";

my @candi_pos;
my %freq;
my %anno_freq;

while(<$F1>) {
  chomp;
  next if /^\s*$/;

  $S{input_lines_pos_freq}++;

  my @pos_freq = split /\t/;
  if(@pos_freq < 6){
    warn "Bad format line: $_\n";
    next;
  }

  my $pos = join("_", @pos_freq[0..2]);

  if($pos_freq[3] > $min_alt_sites){
    $S{kept_alt_sites}++;

    if($pos_freq[5] < $low_freq_cut || $pos_freq[4] < $min_pos_qual){
      $freq{$pos} = 0;
      $S{freq0}++;
    } elsif($pos_freq[5] > $high_freq_cut || (($pos_freq[3] - $pos_freq[4]) < $min_allele_count)){
      $freq{$pos} = 1;
      $S{freq1}++;
    } else {
      $freq{$pos} = $pos_freq[5];
      push @candi_pos, $pos;
      $anno_freq{$pos} = join("\t", @pos_freq);
      $S{freq_numeric}++;
    }
  }
}
close $F1;

# ----------------------------
# 2) read MLST matrix & filter
# ----------------------------
open(my $F2, '<', $mlst_mat_file) or die "Cannot open $mlst_mat_file: $!";

my $line = 0;
my %geno;
my @candi_st;
my @sites;

while(<$F2>) {
  chomp;
  next if /^\s*$/;

  $S{mlst_rows}++;

  if($line == 0){
    @sites = split /\t/;
  } else {
    my @items = split /\t/;
    my ($against, $support) = (0, 0);

    for my $i (1..$#items){
      if(exists $freq{$sites[$i]}){
        my $gi = $items[$i];

        if( ($gi==0 && $freq{$sites[$i]}==1) ||
            ($gi==1 && $freq{$sites[$i]}==0) ){
          $against++;
        } else {
          $support++;
        }
        $geno{$sites[$i]}{$items[0]} = $items[$i];
      }
    }

    if($against <= $max_line_for_candi){
      print "$items[0]\t$support\t$against\n";   # 原stdout行为
      $S{first_filter_output_lines}++;
      push @candi_st, $items[0];
    }
  }
  $line++;
}
close $F2;

# 去重
my %seen_st;
@candi_st = grep { !$seen_st{$_}++ } @candi_st;
$S{unique_first_filter_ST} = scalar(@candi_st);

# ----------------------------
# 3) write outputs
# ----------------------------
open(my $FO1, '>', $candi_pos_freq) or die "Cannot write $candi_pos_freq: $!";
open(my $FO2, '>', $candi_mat_file) or die "Cannot write $candi_mat_file: $!";

print $FO2 "Sites\t".join("\t", @candi_st)."\n";

for my $candi_site (@candi_pos){
  my $sum_geno = 0;
  for my $st (@candi_st){
    $sum_geno += $geno{$candi_site}{$st} if exists $geno{$candi_site}{$st};
  }

  if($sum_geno > 0 && $sum_geno <= $#candi_st){
    print $FO1 $candi_site."\t".$anno_freq{$candi_site}."\n";
    $S{candidate_sites_written}++;

    print $FO2 $candi_site;
    for my $st (@candi_st){
      print $FO2 "\t".($geno{$candi_site}{$st} // "NA");
    }
    print $FO2 "\n";
  }
}

close $FO1;
close $FO2;

# ----------------------------
# write stats
# ----------------------------
if ($stats_file ne "") {
  open(my $FS, '>', $stats_file) or die "Cannot write stats to $stats_file: $!";
  print $FS "metric\tvalue\n";
  for my $k (sort keys %S) {
    print $FS "$k\t$S{$k}\n";
  }
  close $FS;
}

exit 0;