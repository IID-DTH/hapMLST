#!/usr/bin/perl
use strict;
use warnings;

# 读取命令行参数
my ($region, $direction_file) = @ARGV;
die "Usage: $0 <region> <gene_directions.tsv>\n" unless defined $direction_file;

# 加载基因方向信息
my %regions;
open(my $DIR, '<', $direction_file) or die "无法打开方向文件 $direction_file: $!";
while (<$DIR>) {
    next if /^#/;
    chomp;
    my ($chr, $start, $end, $dir) = split /\t/;
    push @{$regions{$chr}}, { 
        start    => $start, 
        end      => $end, 
        direction => $dir 
    };
}
close $DIR;

# 反向互补函数
sub reverse_complement {
    my $dna = shift;
    $dna =~ tr/ACGTacgt/TGCAtgca/;
    return scalar reverse $dna;
}

# 判断是否需要反向互补
sub need_reverse {
    my ($chr, $pos) = @_;
    return 0 unless exists $regions{$chr};
    
    foreach my $region (@{$regions{$chr}}) {
        if ($pos >= $region->{start} && $pos <= $region->{end}) {
            return $region->{direction} eq 'reverse' ? 1 : 0;
        }
    }
    return 0;
}

# 主处理逻辑
my $file_in = $region . ".mpileup";
my $file_pos = $region . ".pos";

open(my $F1, '<', $file_in) or die "无法打开输入文件 $file_in: $!";
open(my $F2, '>', $file_pos) or die "无法打开输出文件 $file_pos: $!";

print $F2 "#chr\tpos\tAlt_No\tAll\tRef\tCount_ref\tAlt\tCount_Alt\tperc_alt\tgene\n";

while (<$F1>) {
    chomp;
    my @items = split("\t", $_);
    my $chr = $items[0];
    my $pos = $items[1];
    
    # 动态反向互补处理
    my @seq = split("", $items[4]);
    if (need_reverse($chr, $pos)) {
        @seq = map { reverse_complement($_) } @seq;
    }

    my $count_ref = 0;
    my %count_alt;
    my $i = 0;
    my @seq_alt;
    my %alt_allele;
    my $allele_no = 0;
    my $j = 0;

    while ($i <= $#seq) {
        if ($seq[$i] eq '+') {
            # ========== 修复插入处理（声明变量） ==========
            my ($length_indel, $alt_indel);
            if ($seq[$i+2] =~ /[0-9]/) {
                $length_indel = $seq[$i+1] * 10 + $seq[$i+2];
                $alt_indel = join("", @seq[$i .. ($i+2+$length_indel)]);
                $i += 3 + $length_indel;
            } else {
                $length_indel = $seq[$i+1];
                $alt_indel = join("", @seq[$i .. ($i+1+$length_indel)]);
                $i += 2 + $length_indel;
            }
            my $alt = uc($alt_indel);
            # ==============================================
            if (exists $count_alt{$alt}) {
                $count_alt{$alt}++;
            } else {
                $count_alt{$alt} = 1;
                $allele_no++;
                $alt_allele{$alt} = $allele_no;
            }
            $seq_alt[$j-1] = $alt_allele{$alt};
        } elsif ($seq[$i] eq '-') {
            # ========== 修复删除处理（声明变量） ==========
            my $length_indel;
            if ($seq[$i+2] =~ /[0-9]/) {
                $length_indel = $seq[$i+1] * 10 + $seq[$i+2];
                $i += 3 + $length_indel;
            } else {
                $length_indel = $seq[$i+1];
                $i += 2 + $length_indel;
            }
            # ==============================================
        } elsif ($seq[$i] =~ /[atcgATCG*]/) {
            my $alt = uc($seq[$i]);
            $i++;
            if (exists $count_alt{$alt}) {
                $count_alt{$alt}++;
            } else {
                $count_alt{$alt} = 1;
                $allele_no++;
                $alt_allele{$alt} = $allele_no;
            }
            $seq_alt[$j] = $alt_allele{$alt};
            $j++;
        } else {
            $i++;
        }
    }

    # 输出结果
    foreach my $alt (sort { $count_alt{$b} <=> $count_alt{$a} } keys %count_alt) {
        printf $F2 "%s\t%s\t%d\t%d\t%s\t%d\t%s\t%d\t%.4f\t%s\n",
            $items[0], $items[1], $alt_allele{$alt},
            $items[3], $items[2], $count_ref,
            $alt, $count_alt{$alt}, ($count_alt{$alt}/$items[3]), $region;
    }
}

close $F1;
close $F2;