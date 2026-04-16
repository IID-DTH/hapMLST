#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

my ($alle_count, $mat, $anno_ST, $against_ST);

my $min_support_count = 10;   # 原代码: $count_site{$site} > 10
my $out_st_support = "";      # 可选：输出 ST 被多少 linked region 支持
my $help = 0;

GetOptions(
  "alle_count=s" => \$alle_count,
  "mat=s"         => \$mat,
  "anno_ST=s"     => \$anno_ST,
  "against_ST=s" => \$against_ST,
  "min-support-count=i" => \$min_support_count,
  "out-st-support=s"    => \$out_st_support,
  "help|h" => \$help,
) or die "Error in command line arguments\n";

if ($help) {
  print STDERR <<"EOF";
Usage:
  perl script.pl --alle_count FILE --mat FILE --anno_ST FILE --against_ST FILE
                  [--min-support-count N] [--out-st-support FILE]

Notes:
  - min-support-count corresponds to original filter:
      if (count_site > 10) { ... }
    i.e. keep sites whose count > N.

Output:
  - against_ST: original against list (unchanged)
  - anno_ST: original allele->ST annotation (unchanged)
  - --out-st-support: optional. A table:
      ST <tab> linked_region_supported_count
EOF
  exit 0;
}

# 兼容你原来“直接 shift”的调用方式：如果没用 -- 参数，就按位置参数读
if (!defined $alle_count && @ARGV >= 4) {
  ($alle_count, $mat, $anno_ST, $against_ST) = @ARGV[0..3];
  @ARGV = @ARGV[4..$#ARGV];
}

die "Missing required arguments: alle_count mat anno_ST against_ST\n"
  unless defined $alle_count && defined $mat && defined $anno_ST && defined $against_ST;

# ---------- load mat ----------
my %hap = ();  # $hap{$pos}{$ST} = base/allele

open(my $F1b, "<", $mat) or die "Cannot open $mat: $!";
my @STs_header;
my $line = 0;
while (<$F1b>) {
  chomp;
  if ($line == 0) {
    $line = 1;
    @STs_header = split;
  } else {
    my @items = split;
    for my $i (1 .. $#items) {
      $hap{$items[0]}{$STs_header[$i]} = $items[$i];
    }
  }
}
close $F1b;

my @STs = @STs_header;

# ---------- load allele_count and build support/dep_geno ----------
my %support_site = ();   # $support_site{$site}{$ST} = $items[3]
my %count_site   = ();  # $count_site{$site} = $items[1]
my %support_ST   = ();  # $support_ST{$site."\t".$items[2]} = [ST...]
my %dep_geno     = ();  # $dep_geno{$site."\t".$items[2]} = $items[3]

open(my $F2, "<", $alle_count) or die "Cannot open $alle_count: $!";
while (my $row = <$F2>) {
  chomp($row);
  my @items = split("\t", $row);
  my @pos = split(",", $items[0]);

  # 组装每个 ST 的 haplotype
  my %haplotype = ();
  for my $ST (@STs[1 .. $#STs]) {
    for my $p (@pos) {
      $haplotype{$ST} .= ($hap{$p}{$ST} // '');
    }
    # 如果匹配该 allele/genotype
    if ($haplotype{$ST} eq $items[2]) {
      push @{ $support_ST{$items[0]."\t".$items[2]} }, $ST;
      $support_site{$items[0]}{$ST} = $items[3];
    }
  }

  $count_site{$items[0]} = $items[1];
  $dep_geno{$items[0]."\t".$items[2]} = $items[3];
}
close $F2;

# ---------- 统计：每个 ST 被多少 linked region 支持 ----------
# linked region 支持：出现过 support_site{$site}{$ST}
my %st_linked_support;
for my $site (keys %support_site) {
  for my $ST (keys %{ $support_site{$site} }) {
    $st_linked_support{$ST}++;
  }
}

# ---------- build against list ----------
my %against_site = ();   # $against_site{$ST} = count (only when $count_site{$site} > min_support_count)
my %against_site_count = (); # alias if you want clarity
my %against_site_unused = (); # placeholder

open(my $FO2, ">", $against_ST) or die "Cannot write $against_ST: $!";

for my $site (keys %count_site) {
  my @against = ();
  for my $ST (@STs[1 .. $#STs]) {
    if (!exists $support_site{$site}{$ST}) {
      push @against, $ST;
      if ($count_site{$site} > $min_support_count) {
        $against_site{$ST}++;
      }
    }
  }

  if ($#against > 1) {
    print $FO2 "$site\t$count_site{$site}\t";
    print $FO2 join(",", @against);
    print $FO2 "\n";
  }
}
close $FO2;

# ---------- write anno_ST ----------
open(my $FO1, ">", $anno_ST) or die "Cannot write $anno_ST: $!";

my %seen_dep;
for my $hap_site (keys %dep_geno) {
  my @support = ();
  # 原代码：@{ $support_ST{$hap_site} } 但可能不存在，需保护
  if (exists $support_ST{$hap_site}) {
    for my $ST (@{ $support_ST{$hap_site} }) {
      if (!exists $against_site{$ST}) {
        push @support, $ST;
      }
    }
  }

  if (@support) {
    print $FO1 "$hap_site\t$dep_geno{$hap_site}\t".($#support+1)."\t";
    print $FO1 join(",", @support);
    print $FO1 "\n";
  }
}
close $FO1;

# ---------- optional: output st linked support count ----------
if (defined $out_st_support && $out_st_support ne "") {
  open(my $FO3, ">", $out_st_support) or die "Cannot write $out_st_support: $!";
  # 输出：ST \t count
  for my $ST (sort { $st_linked_support{$b} <=> $st_linked_support{$a} } keys %st_linked_support) {
    print $FO3 $ST, "\t", ($st_linked_support{$ST} // 0), "\n";
  }
  close $FO3;
}