#!/usr/bin/perl
use strict;
use warnings;

my $bam_in    = shift;
my $reads_pos = shift;

my %allele_position = ();

# ==========================================
# 第一步: 读取目标 read 和需要提取的位点
# ==========================================
open(my $F1, '<', $reads_pos) or die "Cannot open $reads_pos: $!";
while (my $line = <$F1>) {
    chomp($line);
    my @items = split(/\t/, $line);
    # 构建 Read 的唯一识别键：read_name + '_' + (pos+1)
    my $frag = (split("/", $items[3]))[0];
    my $reads = $frag . "_" . ($items[1] + 1);
    push @{$allele_position{$reads}}, $items[8];
}
close $F1;

# ==========================================
# 第二步: 解析 BAM 并精准还原碱基
# ==========================================
# 修复硬编码路径，直接使用环境变量中的 samtools
open(my $F2, "samtools view $bam_in |") or die "Cannot open BAM stream: $!";
while (my $line = <$F2>) {
    chomp($line);
    my @items = split(/\t/, $line);
    my $qname = $items[0];
    my $chr   = $items[2];
    my $start = $items[3];
    my $cigar = $items[5];
    my $seq   = $items[9];

    my $reads = $qname . "_" . $start;

    # 只处理在列表里的 reads
    if (exists $allele_position{$reads} && $cigar ne "*") {
        my %allele_pos = ();
        my @seq_arr = split("", $seq);

        my $ref_pos = $start; # 基因组参考坐标
        my $seq_pos = 0;      # Read 本身的碱基数组索引

        # 【核心修复】：标准的正则遍历 CIGAR 算法，绝不会错位
        while ($cigar =~ /(\d+)([MIDNSHPX=])/g) {
            my $len = $1;
            my $op  = $2;

            if ($op eq 'M' || $op eq '=' || $op eq 'X') {
                # 匹配或错配：参考坐标和 Read 坐标同时增加
                for (my $i = 0; $i < $len; $i++) {
                    $allele_pos{$ref_pos} = $seq_arr[$seq_pos];
                    $ref_pos++;
                    $seq_pos++;
                }
            } 
            elsif ($op eq 'I') {
                # 插入 (Insert)：序列存在于 Read 中，但参考基因组没有。跳过 Read 坐标。
                $seq_pos += $len;
            } 
            elsif ($op eq 'D' || $op eq 'N') {
                # 缺失 (Delete/Skip)：序列存在于参考基因组，但 Read 没有。跳过参考坐标，并标记为缺失 '*'。
                for (my $i = 0; $i < $len; $i++) {
                    $allele_pos{$ref_pos} = "*";
                    $ref_pos++;
                }
            } 
            elsif ($op eq 'S') {
                # 软剪切 (Soft clip)：碱基存在于 Read 序列中，但不参与比对。必须跳过 Read 坐标！
                $seq_pos += $len;
            }
            # 'H' 和 'P' 不消耗 Read 中的序列，直接忽略
        }

        # 输出目标位点的提取结果
        foreach my $pos (@{$allele_position{$reads}}) {
            my $base = $allele_pos{$pos} || "N"; # 兜底机制，如果没有覆盖到，输出 N
            print "$qname\t$chr\t$reads\t$pos\t$base\n";
        }
    }
}
close $F2;