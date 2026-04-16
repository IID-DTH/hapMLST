#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

# --------------------- CLI options ---------------------
my $opt_count_site_min_for_against = 10;   # 原: if($count_site{$site} >10)
my $opt_against_min_sites = 2;             # 原: if($#against >1) => against数量 >=2
my $opt_debug = 0;

my ($alle_count, $mat, $anno_ST, $against_ST);

GetOptions(
  "count_site_min_for_against=i" => \$opt_count_site_min_for_against,
  "against_min_sites=i"          => \$opt_against_min_sites,
  "debug!"                        => \$opt_debug,
  "help|h" => sub {
    print <<"EOF";
Usage:
  06_allele_to_ST.pl [options] <alle_count> <mat> <anno_ST> <against_ST>

Options:
  --count_site_min_for_against INT   default: $opt_count_site_min_for_against
  --against_min_sites INT            default: $opt_against_min_sites

Outputs:
  -- <anno_ST>      (你的最终注释文件)
  -- <against_ST>  (每个site的对立ST列表文件)

EOF
    exit 0;
  },
) or die "Error: failed to parse options\n";

$alle_count = shift or die "Usage error: missing <alle_count>\n";
$mat        = shift or die "Usage error: missing <mat>\n";
$anno_ST    = shift or die "Usage error: missing <anno_ST>\n";
$against_ST = shift or die "Usage error: missing <against_ST>\n";

# --------------------- Validate files ---------------------
-f $alle_count or die "Error: alle_count not found: $alle_count\n";
-f $mat        or die "Error: mat not found: $mat\n";

# --------------------- Load mat: haplotype mapping ---------------------
# Original logic:
# First line has STs column headers (split whitespace)
# Then each line: items[0]=site? and items[1..]=ST genotype values
my $line = 0;
my %hap; # $hap{$pos}{$ST} = value

open(my $F1, "<", $mat) or die "Error: cannot open mat '$mat': $!\n";
while (my $row = <$F1>) {
  chomp $row;
  $line++;
  next if $row =~ /^\s*$/;

  my @items = split(/\s+/, $row);
  if ($line == 1) {
    # header line
    @STs = @items;                 # original uses @STs=split; then STs[1..]
    die "Error: mat header has fewer than 2 columns: $row\n" if @STs < 2;
  } else {
    die "Error: malformed mat line (need >= $#STs cols): $row\n"
      if @items < 2;

    # original: for $i(1 .. $#items){ $hap{$items[0]}{$STs[$i]}=$items[$i]; }
    for my $i (1 .. $#items) {
      # $STs[$i] should exist; if not, keep robust
      next unless defined $STs[$i];
      $hap{$items[0]}{$STs[$i]} = $items[$i];
    }
  }
}
close $F1 or die "Error: close mat failed: $!\n";

# --------------------- Read allele count and build supports ---------------------
my %support_site;  # {site}{ST} = items[3]
my %count_site;    # {site} = items[1]
my %support_ST;    # key "site\tallele" => [ST...]
my %dep_geno;      # key "site\tallele" => items[3]

open(my $F2, "<", $alle_count) or die "Error: cannot open alle_count '$alle_count': $!\n";

# Support against: computed using %count_site and %support_site
my %against_site; # {ST} = count

# NOTE: Your original script contained:
#   print FO1 "$line\t"; ... but FO1 was not opened until later.
#   That would crash at runtime. We remove those debug prints
#   to keep the program functional and output correct final files.

while (my $row = <$F2>) {
  chomp $row;
  next if $row =~ /^\s*$/;

  my @items = split(/\t/, $row);
  # original expects: $items[0]=site:pos1,pos2? ; $items[1]=count ; $items[2]=allele ; $items[3]=something
  die "Error: malformed alle_count line (need >=4 cols): $row\n" if @items < 4;

  my $site_key = $items[0];
  my @pos = split(",", $site_key);  # original: @pos=split(",",$items[0]);

  my $all_count = $items[1]; # count_site
  my $allele_val = $items[2];

  # keep as original: for each ST compute haplotype string by concatenating hap{$pos}{$ST}
  # and compare with $items[2] (allele_val)
  for my $ST (@STs[1 .. $#STs]) {
    my $haplotype = "";
    for my $p (@pos) {
      # robustness: if hap missing, treat as empty (will likely not match)
      $haplotype .= (exists $hap{$p}{$ST} ? $hap{$p}{$ST} : "");
    }

    if ($haplotype eq $allele_val) {
      push @{$support_ST{$site_key . "\t" . $allele_val}}, $ST;
      $support_site{$site_key}{$ST} = $items[3];
    }
  }

  $count_site{$site_key} = $all_count;
  $dep_geno{$site_key . "\t" . $allele_val} = $items[3];
}
close $F2 or die "Error: close alle_count failed: $!\n";

# --------------------- Build against_ST ---------------------
open(my $FO2, ">", $against_ST) or die "Error: cannot write against_ST '$against_ST': $!\n";

for my $site (sort keys %count_site) {
  my @against = ();

  for my $ST (@STs[1 .. $#STs]) {
    if (!exists $support_site{$site}{$ST}) {
      push @against, $ST;

      # 原: if($count_site{$site} >10){ $against_site{$ST}++; }
      if ($count_site{$site} > $opt_count_site_min_for_against) {
        $against_site{$ST}++;
      }
    }
  }

  # 原: if($#against >1) { print ... }
  # $#against > 1  等价于 对应数量 >= 3? 让我们严格换算：
  # - $#against is last index (len-1). Condition $#against > 1 => len-1 > 1 => len > 2 => len >=3
  # 但你原注释说 <=1? 这里只是原代码行为。
  # 为了“保持逻辑一致”，我们严格采用等价条件：
  # against_len >= ($opt_against_min_sites + 1) 可能会与直觉不同。
  #
  # 为了不改变逻辑：默认 $opt_against_min_sites=2 代表 len >= 3（等价 $#against>1）
  my $against_len = scalar(@against);
  if ($against_len >= ($opt_against_min_sites + 1)) {
    print $FO2 $site, "\t", $count_site{$site}, "\t";
    print $FO2 join(",", @against), "\n";
  }
}

close $FO2 or die "Error: close against_ST failed: $!\n";

# --------------------- Write anno_ST ---------------------
open(my $FO1, ">", $anno_ST) or die "Error: cannot write anno_ST '$anno_ST': $!\n'";

for my $hap_site (sort keys %dep_geno) {
  my @support = ();

  # original: for $ST (@{$support_ST{$hap_site}}){ if(not exists $against_site{$ST}) push ... }
  my $arr_ref = $support_ST{$hap_site};
  next unless $arr_ref && ref($arr_ref) eq 'ARRAY';

  for my $ST (@$arr_ref) {
    if (!exists $against_site{$ST}) {
      push @support, $ST;
    }
  }

  if (@support) {
    # original:
    # print FO1 "$hap_site\t$dep_geno{$hap_site}\t".($#support+1)."\t";
    # print FO1 join (",",@support);
    print $FO1 $hap_site, "\t", $dep_geno{$hap_site}, "\t", (scalar(@support)), "\t";
    print $FO1 join(",", @support), "\n";
  }
}

close $FO1 or die "Error: close anno_ST failed: $!\n";

exit 0;