#!/usr/bin/perl
use strict;
use warnings;

my $input_raw_pos = shift; 
my $input_mpileup = shift; 

# ==========================================
# 步骤 1: 读取目标 ST 候选位点文件 (ALL_ST_POS)
# ==========================================
my @target_order;
my %target_alleles;

open(my $F_RAW, '<', $input_raw_pos) or die "Cannot open $input_raw_pos: $!";
while (<$F_RAW>) {
    s/\r?\n$//; # 去除换行符
    next if /^\s*$/; # 跳过空行
    next if /^#/;    # 跳过注释
    
    my ($chr, $pos, $alt);

    # 【核心修复】精准匹配你的单列下划线格式：NC_016845.1_229010_C
    # $1 匹配染色体(如 NC_016845.1), $2 匹配位置(229010), $3 匹配突变(C 或 +1G)
    if ($_ =~ /^(.+)_(\d+)_([A-Za-z0-9+*-]+)$/) {
        $chr = $1;
        $pos = $2;
        $alt = $3;
    } 
    # 为了兼容性：如果以后有按 Tab 隔开的多列文件，也能自动兼容
    else {
        my @items = split(/\s+/);
        next if scalar(@items) < 2; 
        next unless $items[1] =~ /^\d+$/; 
        $chr = $items[0];
        $pos = $items[1];
        $alt = scalar(@items) >= 7 ? $items[6] : "N";
    }

    # 记录该位点的信息
    push @target_order, { chr => $chr, pos => $pos, alt => $alt };
    my $key = "${chr}_${pos}";
    push @{$target_alleles{$key}}, $alt; 
}
close $F_RAW;

# ==========================================
# 步骤 2: 解析 mpileup，只统计目标位点的频率
# ==========================================
my %site_depth;
my %allele_counts;

open(my $F_MPILEUP, '<', $input_mpileup) or die "Cannot open $input_mpileup: $!";
while (<$F_MPILEUP>) {
    chomp;
    my @items = split(/\t/);
    my $chr      = $items[0];
    my $pos      = $items[1];
    my $ref_base = uc($items[2]);
    my $depth    = $items[3];
    my $bases    = $items[4];

    my $key = "${chr}_${pos}";
    
    # 过滤非目标位点，大幅提速
    next unless exists $target_alleles{$key};

    $site_depth{$key} = $depth;

    # 数据清洗：去除质量值和开头结尾占位符
    $bases =~ s/\^.//g;
    $bases =~ s/\$//g;

    # 正则"吞噬法"精准解析
    while (length($bases) > 0) {
        if ($bases =~ s/^([.,])//) {
            $allele_counts{"${key}_${ref_base}"}++;
        } 
        elsif ($bases =~ s/^([ACGTNacgtn])//) {
            $allele_counts{"${key}_".uc($1)}++;
        } 
        elsif ($bases =~ s/^([+-])(\d+)//) {
            my $sign = $1;
            my $len  = $2;
            my $seq = substr($bases, 0, $len, ""); 
            my $indel_allele = $sign . $len . uc($seq); 
            $allele_counts{"${key}_${indel_allele}"}++;
        } 
        elsif ($bases =~ s/^\*//) {
            $allele_counts{"${key}_*"}++;
        } 
        else {
            $bases =~ s/^.//; 
        }
    }
}
close $F_MPILEUP;

# ==========================================
# 步骤 3: 按照原 raw_pos 顺序合并输出结果
# ==========================================
foreach my $info (@target_order) {
    my $chr = $info->{chr};
    my $pos = $info->{pos};
    my $alt = $info->{alt};

    my $key = "${chr}_${pos}";
    my $allele_key = "${key}_${alt}";

    # 输出标准的 4 列前缀 (chr, pos, ref暂设为N, alt)
    my $out_prefix = join("\t", $chr, $pos, "N", $alt);
    
    if (!exists $site_depth{$key} || $site_depth{$key} == 0) {
        # 找不到深度的位点，补齐 0
        print "$out_prefix\t0\t0\t0\n"; 
    } else {
        my $depth = $site_depth{$key};
        my $count = $allele_counts{$allele_key} || 0;
        my $freq  = $count / $depth;
        
        # 找到深度的位点，输出计算结果
        print "$out_prefix\t$depth\t$count\t$freq\n";
    }
}