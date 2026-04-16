#!/usr/bin/perl
use strict;
use warnings;

# =========================================================
# merge_step_56.pl
#
# 合并原始两个脚本：
#   Step 5: 从 reads 构建 fragment haplotype
#   Step 6: 用 haplotype 支持/反对候选 ST，并输出给后续 EM 的 anno_hap
#
# 输出 anno_hap 格式（与后续 EM 兼容）:
#   site_combo    hap_string    hap_depth    support_st_num    ST1,ST2,...
# =========================================================

my (
    $reads_allele,   # 输入：reads allele 文件
    $pos_anno,       # 输入：位点/allele 注释
    $candi_mat,      # 输入：候选 ST 矩阵
    $frag_anno,      # 输出：每个 fragment 的 hap 注释
    $haplo_count,    # 输出：hap 统计
    $anno_hap,       # 输出：给 EM 用
    $against_st,     # 输出：against ST
    $filtered_st,    # 输出：过滤后保留 ST
    $st_summary,     # 输出：ST support/against 汇总
    $min_site_depth_for_against, # 可调：高深度 site_combo 阈值，默认 10
    $max_against_allowed,        # 可调：允许的 against 次数，默认 0
    $min_hap_depth               # 可调：最小 hap 深度，默认 1
) = @ARGV;

$min_site_depth_for_against = 10 unless defined $min_site_depth_for_against;
$max_against_allowed        = 0  unless defined $max_against_allowed;
$min_hap_depth              = 1  unless defined $min_hap_depth;

print STDERR ">>> [INFO] merge_step_56.pl start\n";
print STDERR ">>> [INFO] min_site_depth_for_against = $min_site_depth_for_against\n";
print STDERR ">>> [INFO] max_against_allowed        = $max_against_allowed\n";
print STDERR ">>> [INFO] min_hap_depth              = $min_hap_depth\n";

# =========================================================
# 1. 读取 pos_anno
# 原逻辑：
#   allele_pos{chr_pos} -> allele ids
#   allele_name{allele_id} -> base name
# =========================================================
my (%allele_pos, %allele_name);

open(my $F_POS, '<', $pos_anno) or die "Cannot open $pos_anno: $!";
while (<$F_POS>) {
    chomp;
    next if /^\s*$/;
    next if /^#/;
    my @items = split(/\s+/);
    next unless @items >= 5;

    my $allele_id = $items[0];
    my $pos_key   = $items[1] . "_" . $items[2];
    my $base_name = $items[4];

    push @{ $allele_pos{$pos_key} }, $allele_id;
    $allele_name{$allele_id} = $base_name;
}
close $F_POS;

# =========================================================
# 2. 从 reads 构建 fragment haplotype
# 保持原始逻辑
# =========================================================
my %haplotype;

open(my $F_READ, '<', $reads_allele) or die "Cannot open $reads_allele: $!";
while (<$F_READ>) {
    chomp;
    next if /^\s*$/;
    next if /^#/;

    my @items = split(/\s+/);
    next unless @items >= 5;

    my $frag_id = $items[0];
    my $pos_key = $items[1] . "_" . $items[3];
    my $obs_base = $items[4];

    next unless exists $allele_pos{$pos_key};

    for my $allele (@{ $allele_pos{$pos_key} }) {
        my $hap = ($allele_name{$allele} eq $obs_base) ? 1 : 0;

        if (!exists $haplotype{$frag_id}{$allele}) {
            $haplotype{$frag_id}{$allele} = $hap;
        }
        elsif ($haplotype{$frag_id}{$allele} ne $hap) {
            delete $haplotype{$frag_id}{$allele};
        }
    }
}
close $F_READ;

# =========================================================
# 3. 输出 frag_anno 与 haplo_count
# frag_anno:
#   frag_id    site_combo    hap_string
#
# haplo_count:
#   site_combo    total_combo_depth    hap_string    hap_depth
# =========================================================
my (%count_all, %count_hap);

open(my $OUT_FRAG, '>', $frag_anno) or die "Cannot write $frag_anno: $!";
for my $frag (sort keys %haplotype) {
    my @alleles = sort { $a cmp $b } keys %{ $haplotype{$frag} };
    next unless @alleles;

    my $site_combo = join(",", @alleles);
    my $hap_string = join("", map { $haplotype{$frag}{$_} } @alleles);

    $count_all{$site_combo}++;
    $count_hap{$site_combo}{$hap_string}++;

    print $OUT_FRAG "$frag\t$site_combo\t$hap_string\n";
}
close $OUT_FRAG;

open(my $OUT_COUNT, '>', $haplo_count) or die "Cannot write $haplo_count: $!";
for my $site_combo (sort keys %count_all) {
    for my $hap_string (sort keys %{ $count_hap{$site_combo} }) {
        my $hap_depth = $count_hap{$site_combo}{$hap_string};
        next if $hap_depth < $min_hap_depth;

        print $OUT_COUNT join("\t",
            $site_combo,
            $count_all{$site_combo},
            $hap_string,
            $hap_depth
        ), "\n";
    }
}
close $OUT_COUNT;

# =========================================================
# 4. 读取候选 ST 矩阵
# 矩阵格式：
#   Site ST1 ST2 ST3 ...
#   pos1  0   1   1  ...
# =========================================================
my (%geno, @STs);
my $line = 0;

open(my $F_MAT, '<', $candi_mat) or die "Cannot open $candi_mat: $!";
while (<$F_MAT>) {
    chomp;
    next if /^\s*$/;

    my @items = split(/\s+/);

    if ($line == 0) {
        @STs = @items;
    } else {
        next unless @items >= 2;
        my $site = $items[0];
        for my $i (1 .. $#items) {
            $geno{$site}{$STs[$i]} = $items[$i];
        }
    }
    $line++;
}
close $F_MAT;

die "Invalid candi_mat header in $candi_mat\n" unless @STs > 1;

# =========================================================
# 5. 根据 haplo_count 匹配支持 ST
# =========================================================
my (%support_site, %count_site, %support_st_by_hap, %dep_geno);
my (%raw_support_hap_count_per_st);

open(my $F_COUNT, '<', $haplo_count) or die "Cannot open $haplo_count: $!";
while (<$F_COUNT>) {
    chomp;
    next if /^\s*$/;

    my @items = split(/\t/);
    next unless @items >= 4;

    my $site_combo = $items[0];
    my $site_depth = $items[1];
    my $hap_string = $items[2];
    my $hap_depth  = $items[3];

    my @pos = split(/,/, $site_combo);

    for my $ST (@STs[1 .. $#STs]) {
        my $st_hap = "";
        my $ok = 1;

        for my $pos (@pos) {
            if (exists $geno{$pos}{$ST}) {
                $st_hap .= $geno{$pos}{$ST};
            } else {
                $ok = 0;
                last;
            }
        }
        next unless $ok;

        if ($st_hap eq $hap_string) {
            push @{ $support_st_by_hap{"$site_combo\t$hap_string"} }, $ST;
            $support_site{$site_combo}{$ST} = 1;
            $raw_support_hap_count_per_st{$ST}++;
        }
    }

    $count_site{$site_combo} = $site_depth;
    $dep_geno{"$site_combo\t$hap_string"} = $hap_depth;
}
close $F_COUNT;

# =========================================================
# 6. 统计 against ST
# against 定义：
#   在某个 site_combo 上完全没有支持
# 只有当该 site_combo 总深度 >= 阈值时，才记入 against 次数
# =========================================================
my %against_site_count_per_st;

open(my $OUT_AG, '>', $against_st) or die "Cannot write $against_st: $!";
print $OUT_AG "#SiteCombo\tTotalDepth\tAgainstSTs\n";

for my $site_combo (sort keys %count_site) {
    my @against;

    for my $ST (@STs[1 .. $#STs]) {
        if (!exists $support_site{$site_combo}{$ST}) {
            push @against, $ST;
            if ($count_site{$site_combo} >= $min_site_depth_for_against) {
                $against_site_count_per_st{$ST}++;
            }
        }
    }

    if (@against) {
        print $OUT_AG "$site_combo\t$count_site{$site_combo}\t", join(",", @against), "\n";
    }
}
close $OUT_AG;

# =========================================================
# 7. 根据 against 次数过滤 ST
# =========================================================
my %kept_st;

open(my $OUT_FIL, '>', $filtered_st) or die "Cannot write $filtered_st: $!";
print $OUT_FIL "#ST\tAgainstCount\n";

for my $ST (@STs[1 .. $#STs]) {
    my $against_n = $against_site_count_per_st{$ST} || 0;
    if ($against_n <= $max_against_allowed) {
        $kept_st{$ST} = 1;
        print $OUT_FIL "$ST\t$against_n\n";
    }
}
close $OUT_FIL;

# =========================================================
# 8. 输出 anno_hap（给后续 EM）
# 格式：
#   site_combo    hap_string    hap_depth    support_st_num    ST1,ST2,...
# =========================================================
my %final_support_hap_count_per_st;

open(my $OUT_ANNO, '>', $anno_hap) or die "Cannot write $anno_hap: $!";
print $OUT_ANNO "#SiteCombo\tHapString\tHapDepth\tSupportSTNum\tSupportSTs\n";

for my $hap_key (sort keys %dep_geno) {
    my @support;

    for my $ST (@{ $support_st_by_hap{$hap_key} || [] }) {
        if (exists $kept_st{$ST}) {
            push @support, $ST;
            $final_support_hap_count_per_st{$ST}++;
        }
    }

    next unless @support;

    my ($site_combo, $hap_string) = split(/\t/, $hap_key);
    my $hap_depth = $dep_geno{$hap_key};
    my $support_n = scalar(@support);

    print $OUT_ANNO join("\t",
        $site_combo,
        $hap_string,
        $hap_depth,
        $support_n,
        join(",", @support)
    ), "\n";
}
close $OUT_ANNO;

# =========================================================
# 9. 输出 ST summary
# =========================================================
open(my $OUT_SUM, '>', $st_summary) or die "Cannot write $st_summary: $!";
print $OUT_SUM "#ST\tRawSupportHapN\tAgainstSiteN\tFinalSupportHapN\tKept\n";

for my $ST (@STs[1 .. $#STs]) {
    my $raw_sup   = $raw_support_hap_count_per_st{$ST}   || 0;
    my $against_n = $against_site_count_per_st{$ST}      || 0;
    my $final_sup = $final_support_hap_count_per_st{$ST} || 0;
    my $kept      = exists $kept_st{$ST} ? 1 : 0;

    print $OUT_SUM "$ST\t$raw_sup\t$against_n\t$final_sup\t$kept\n";
}
close $OUT_SUM;

my $total_st = scalar(@STs) - 1;
my $kept_st_n = scalar(keys %kept_st);

print STDERR ">>> [INFO] total STs = $total_st\n";
print STDERR ">>> [INFO] kept STs  = $kept_st_n\n";
print STDERR ">>> [INFO] anno_hap  = $anno_hap\n";
print STDERR ">>> [INFO] done\n";