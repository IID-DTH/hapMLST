#!/usr/bin/perl
use strict;
use warnings;
use List::Util qw(sum);

# =========================================================
# em_denovo_select_best_fit.pl
#
# 输入：
#   anno_hap              merge_step_56.pl 输出
#   candi_mat             候选 ST 基因型矩阵
#   candi_pos             真实位点频率
#   final_result          最优 restart 的最终结果
#   all_restart_result    所有 restart 的结果
#   best_residual_detail  最优 restart 的位点残差详情
#
# 可选参数：
#   num_restarts          默认 50
#   max_iter              默认 2000
#   min_abundance         默认 0.005
#   tolerance             默认 1e-8
#   site_col_1based       candi_pos 中 site key 列，默认 1
#   freq_col_1based       candi_pos 中 freq 列，默认最后一列
# =========================================================

my (
    $anno_hap,
    $candi_mat,
    $candi_pos,
    $final_result,
    $all_restart_result,
    $best_residual_detail,
    $num_restarts,
    $max_iter,
    $min_abundance,
    $tolerance,
    $site_col_1based,
    $freq_col_1based
) = @ARGV;

$num_restarts    = 50    unless defined $num_restarts;
$max_iter        = 2000  unless defined $max_iter;
$min_abundance   = 0.005 unless defined $min_abundance;
$tolerance       = 1e-8  unless defined $tolerance;
$site_col_1based = 1     unless defined $site_col_1based;

print STDERR ">>> [INFO] em_denovo_select_best_fit.pl start\n";
print STDERR ">>> [INFO] num_restarts  = $num_restarts\n";
print STDERR ">>> [INFO] max_iter      = $max_iter\n";
print STDERR ">>> [INFO] min_abundance = $min_abundance\n";
print STDERR ">>> [INFO] tolerance     = $tolerance\n";

# =========================================================
# 1. 读 ST 矩阵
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

die "Invalid matrix header in $candi_mat\n" unless @STs > 1;

# =========================================================
# 2. 读真实位点频率
# 默认：
#   site 列 = 第1列
#   freq 列 = 最后一列
# =========================================================
my %obs_freq;
my $site_idx = $site_col_1based - 1;
my $freq_idx = defined $freq_col_1based ? ($freq_col_1based - 1) : undef;

open(my $F_POS, '<', $candi_pos) or die "Cannot open $candi_pos: $!";
while (<$F_POS>) {
    chomp;
    next if /^\s*$/;
    next if /^#/;

    my @items = split(/\s+/);
    next unless @items;

    my $site = $items[$site_idx];
    next unless defined $site;

    my $use_freq_idx = defined $freq_idx ? $freq_idx : $#items;
    next unless defined $items[$use_freq_idx];

    my $freq = $items[$use_freq_idx];
    next unless $freq =~ /^-?\d*\.?\d+(?:[eE][-+]?\d+)?$/;

    $obs_freq{$site} = $freq;
}
close $F_POS;

# =========================================================
# 3. 读 anno_hap
# 格式：
#   site_combo    hap_string    hap_depth    support_st_num    ST1,ST2,...
# =========================================================
my (%hap_depth, %hap_support_sts, %candidate_sts);
my $total_hap_depth = 0;

open(my $F_HAP, '<', $anno_hap) or die "Cannot open $anno_hap: $!";
while (<$F_HAP>) {
    chomp;
    next if /^\s*$/;
    next if /^#/;

    my @items = split(/\t/);
    @items = split(/\s+/) if @items < 5;
    next unless @items >= 5;

    my $site_combo = $items[0];
    my $hap_string = $items[1];
    my $depth      = $items[2];
    my $st_list    = $items[4];

    my @sts = grep { $_ ne '' } split(/,/, $st_list);
    next unless @sts;

    my $hap_key = $site_combo . "\t" . $hap_string;
    $hap_depth{$hap_key} = $depth;
    $hap_support_sts{$hap_key} = \@sts;
    $total_hap_depth += $depth;

    for my $st (@sts) {
        $candidate_sts{$st} = 1;
    }
}
close $F_HAP;

my @candidate_sts = sort keys %candidate_sts;
if (!@candidate_sts) {
    @candidate_sts = @STs[1 .. $#STs];
}

die "No haplotypes loaded from $anno_hap\n" unless keys %hap_depth;

# =========================================================
# 4. 可用于 SSE 的位点集合
# 只对既在 obs_freq 中，又在矩阵中存在的位点计算
# =========================================================
my @obs_sites = grep { exists $geno{$_} } sort keys %obs_freq;
die "No overlapping sites between $candi_pos and $candi_mat\n" unless @obs_sites;

# =========================================================
# 子函数：随机初始化
# =========================================================
sub random_init_freq {
    my ($st_ref) = @_;
    my %freq;
    my $sumv = 0;

    for my $st (@$st_ref) {
        my $v = rand() + 1e-6;
        $freq{$st} = $v;
        $sumv += $v;
    }
    $sumv ||= 1;

    for my $st (@$st_ref) {
        $freq{$st} /= $sumv;
    }
    return %freq;
}

# =========================================================
# 子函数：单次 EM
# 使用连续分配，避免 int 截断误差
# =========================================================
sub run_em_once {
    my ($st_ref, $hap_depth_ref, $hap_support_ref, $total_depth, $max_iter, $tol) = @_;

    my %freq = random_init_freq($st_ref);
    my %count;
    my $iter = 0;
    my $delta = 1;
    my $converged = 0;

    while ($iter < $max_iter) {
        $iter++;
        %count = map { $_ => 0 } @$st_ref;

        for my $hap_key (keys %$hap_depth_ref) {
            my $dep = $hap_depth_ref->{$hap_key};
            my @sts = @{ $hap_support_ref->{$hap_key} || [] };
            next unless @sts;

            my $local_sum = 0;
            for my $st (@sts) {
                $local_sum += ($freq{$st} || 0);
            }

            if ($local_sum > 0) {
                for my $st (@sts) {
                    my $w = ($freq{$st} || 0) / $local_sum;
                    $count{$st} += $dep * $w;
                }
            } else {
                my $w = 1 / @sts;
                for my $st (@sts) {
                    $count{$st} += $dep * $w;
                }
            }
        }

        my $new_total = sum(values %count) || 1;
        $delta = 0;

        for my $st (@$st_ref) {
            my $new_f = $count{$st} / $new_total;
            $delta += ($freq{$st} - $new_f) ** 2;
            $freq{$st} = $new_f;
        }

        if ($delta < $tol) {
            $converged = 1;
            last;
        }
    }

    return (\%freq, \%count, $iter, $converged, $delta);
}

# =========================================================
# 子函数：计算 SSE
# exp_freq(site) = sum(geno(site,ST) * freq(ST))
# =========================================================
sub calc_sse {
    my ($freq_ref, $geno_ref, $obs_freq_ref, $sites_ref, $st_ref) = @_;
    my $sse = 0;
    my %exp_freq;

    for my $site (@$sites_ref) {
        my $exp = 0;
        for my $st (@$st_ref) {
            next unless exists $freq_ref->{$st};
            next unless exists $geno_ref->{$site}{$st};
            $exp += $geno_ref->{$site}{$st} * $freq_ref->{$st};
        }
        $exp_freq{$site} = $exp;
        $sse += ($obs_freq_ref->{$site} - $exp) ** 2;
    }

    return ($sse, \%exp_freq);
}

# =========================================================
# 5. 多次 restart，自动选最优 SSE
# =========================================================
my $best_restart = -1;
my $best_sse = undef;
my %best_freq;
my %best_count;
my %best_exp_freq;
my $best_iter = 0;
my $best_converged = 0;

open(my $OUT_ALL, '>', $all_restart_result) or die "Cannot write $all_restart_result: $!";
print $OUT_ALL "#Restart\tST\tRel_Abundance\tEst_Reads\tOther_Reads\tSSE\tIter\tConverged\n";

for my $restart (1 .. $num_restarts) {
    my ($freq_ref, $count_ref, $iter, $converged, $delta) =
        run_em_once(\@candidate_sts, \%hap_depth, \%hap_support_sts, $total_hap_depth, $max_iter, $tolerance);

    my ($sse, $exp_ref) =
        calc_sse($freq_ref, \%geno, \%obs_freq, \@obs_sites, \@candidate_sts);

    for my $st (sort @candidate_sts) {
        my $freq  = $freq_ref->{$st}  || 0;
        my $count = $count_ref->{$st} || 0;
        my $other = $total_hap_depth - $count;
        print $OUT_ALL join("\t",
            $restart,
            $st,
            sprintf("%.10f", $freq),
            sprintf("%.6f",  $count),
            sprintf("%.6f",  $other),
            sprintf("%.10f", $sse),
            $iter,
            $converged
        ), "\n";
    }

    if (!defined $best_sse || $sse < $best_sse) {
        $best_sse = $sse;
        $best_restart = $restart;
        %best_freq = %$freq_ref;
        %best_count = %$count_ref;
        %best_exp_freq = %$exp_ref;
        $best_iter = $iter;
        $best_converged = $converged;
    }
}
close $OUT_ALL;

# =========================================================
# 6. 输出最佳 restart 的位点残差
# =========================================================
open(my $OUT_RES, '>', $best_residual_detail) or die "Cannot write $best_residual_detail: $!";
print $OUT_RES "#BestRestart\tSite\tObsFreq\tExpFreq\tResidual2\n";

for my $site (@obs_sites) {
    my $obs = $obs_freq{$site};
    my $exp = $best_exp_freq{$site};
    my $res = ($obs - $exp) ** 2;

    print $OUT_RES join("\t",
        $best_restart,
        $site,
        sprintf("%.10f", $obs),
        sprintf("%.10f", $exp),
        sprintf("%.10f", $res)
    ), "\n";
}
close $OUT_RES;

# =========================================================
# 7. 输出最终最优结果
# =========================================================
open(my $OUT_FIN, '>', $final_result) or die "Cannot write $final_result: $!";
print $OUT_FIN "#BestRestart\t$best_restart\n";
print $OUT_FIN "#BestSSE\t", sprintf("%.10f", $best_sse), "\n";
print $OUT_FIN "#Iter\t$best_iter\n";
print $OUT_FIN "#Converged\t$best_converged\n";
print $OUT_FIN "#ST\tRel_Abundance\tEst_Reads\tOther_Reads\n";

my @sorted_sts = sort { ($best_freq{$b} || 0) <=> ($best_freq{$a} || 0) } keys %best_freq;
my $reported = 0;

for my $st (@sorted_sts) {
    my $freq  = $best_freq{$st}  || 0;
    my $count = $best_count{$st} || 0;
    my $other = $total_hap_depth - $count;

    next if $freq < $min_abundance;

    print $OUT_FIN join("\t",
        $st,
        sprintf("%.10f", $freq),
        sprintf("%.6f",  $count),
        sprintf("%.6f",  $other)
    ), "\n";
    $reported++;
}

# 如果阈值过高导致一个都没输出，至少输出 top1
if ($reported == 0 && @sorted_sts) {
    my $st = $sorted_sts[0];
    my $freq  = $best_freq{$st}  || 0;
    my $count = $best_count{$st} || 0;
    my $other = $total_hap_depth - $count;

    print $OUT_FIN join("\t",
        $st,
        sprintf("%.10f", $freq),
        sprintf("%.6f",  $count),
        sprintf("%.6f",  $other)
    ), "\n";
}
close $OUT_FIN;

print STDERR ">>> [INFO] best restart = $best_restart\n";
print STDERR ">>> [INFO] best SSE     = $best_sse\n";
print STDERR ">>> [INFO] final result = $final_result\n";
print STDERR ">>> [INFO] done\n";