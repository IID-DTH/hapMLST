#!/usr/bin/perl
use strict;
use warnings;

# 输入参数处理
my $sample_pos_freq = shift or die "缺少样本位点频率文件参数";
my $mlst_mat_file = shift or die "缺少MLST矩阵文件参数";
my $candi_pos_freq = shift or die "缺少候选位点频率输出文件参数"; 
my $candi_mat_file = shift or die "缺少候选矩阵输出文件参数";

# 1. 读取样本位点频率数据
open(my $F1, '<', $sample_pos_freq) or die "无法打开 $sample_pos_freq: $!";
my @candi_pos;
my %freq;
my %anno_freq;

while(<$F1>){
    chomp;
    next if /^\s*$/;
    
    my @pos_freq = split /\t/;
    if(@pos_freq < 6){
        warn "跳过格式不正确的行: $_\n";
        next;
    }
    
    my $pos = join("_", @pos_freq[0..2]);
    
    if($pos_freq[3] > 2){
        if($pos_freq[5] < 0.05 or $pos_freq[4] < 2){
            $freq{$pos} = 0;
        } elsif($pos_freq[5] > 0.95 or ($pos_freq[3] - $pos_freq[4]) < 2){
            $freq{$pos} = 1;
        } else {
            $freq{$pos} = $pos_freq[5];
            push @candi_pos, $pos;
            $anno_freq{$pos} = join("\t", @pos_freq);
        }
    }
}
close $F1;

# 2. 处理MLST矩阵
open(my $F2, '<', $mlst_mat_file) or die "无法打开 $mlst_mat_file: $!";
my $line = 0;
my %geno;
my @candi_st;
my @sites;

while(<$F2>){
    chomp;
    if($line == 0){
        @sites = split /\t/;
    } else {
        my @items = split /\t/;
        my ($against, $support) = (0, 0);
        
        for my $i (1..$#items){
            if(exists $freq{$sites[$i]}){
                if(($items[$i]==0 && $freq{$sites[$i]}==1) || 
                   ($items[$i]==1 && $freq{$sites[$i]}==0)){
                    $against++;
                } else {
                    $support++;
                }
                $geno{$sites[$i]}{$items[0]} = $items[$i];
            }
        }
        
        if($against <= 0){  # 可根据需要调整为 <=1
            print "$items[0]\t$support\t$against\n";
            push @candi_st, $items[0];
        }
    }
    $line++;
}
close $F2;

# 3. 生成输出文件
open(my $FO1, '>', $candi_pos_freq) or die "无法创建 $candi_pos_freq: $!";
open(my $FO2, '>', $candi_mat_file) or die "无法创建 $candi_mat_file: $!";

# 写入矩阵文件表头
print $FO2 "Sites\t".join("\t", @candi_st)."\n";

# 遍历所有候选位点
for my $candi_site (@candi_pos){
    my $sum_geno = 0;
    for my $candi_st (@candi_st){
        $sum_geno += $geno{$candi_site}{$candi_st} if exists $geno{$candi_site}{$candi_st};
    }
    
    if($sum_geno > 0 && $sum_geno <= $#candi_st){
        print $FO1 $candi_site."\t".$anno_freq{$candi_site}."\n";
        
        print $FO2 $candi_site;
        for my $candi_st (@candi_st){
            print $FO2 "\t".($geno{$candi_site}{$candi_st} // "NA");
        }
        print $FO2 "\n";
    }
}

close $FO1;
close $FO2;