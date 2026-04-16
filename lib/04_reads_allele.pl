#!/usr/bin/perl
use strict;
use warnings;

# 获取参数
my ($bam_in, $reads_pos, $direction_file) = @ARGV;
die "Usage: $0 <input.bam> <reads.pos> [gene_directions.tsv]\n" unless defined $reads_pos;

# ========== 加载基因方向信息 ==========
my %gene_directions;
if (defined $direction_file && -e $direction_file) {
    open(my $DIR, '<', $direction_file) or die "无法打开方向文件 $direction_file: $!";
    while(<$DIR>) {
        next if /^Ref_contig/;
        chomp;
        my ($contig, $start, $end, $dir) = split /\t/;
        push @{$gene_directions{$contig}}, {
            start => $start,
            end => $end,
            direction => $dir
        };
    }
    close $DIR;
}

# ========== 反向互补函数 ==========
sub reverse_complement {
    my ($seq) = @_;
    $seq = scalar reverse $seq;
    $seq =~ tr/ACGTacgt/TGCAtgca/;
    return $seq;
}

# ========== 判断位置是否在反向区域内 ==========
sub in_reverse_region {
    my ($contig, $pos) = @_;
    return 0 unless exists $gene_directions{$contig};
    
    foreach my $region (@{$gene_directions{$contig}}) {
        if ($pos >= $region->{start} && $pos <= $region->{end}) {
            return $region->{direction} eq 'reverse' ? 1 : 0;
        }
    }
    return 0;
}

# ========== 主处理逻辑 ==========
my %allele_position;

# 读取reads位置文件
open(my $F1, '<', $reads_pos) or die "无法打开reads位置文件 $reads_pos: $!";
while(my $line = <$F1>) {
    chomp($line);
    my @items = split("\t", $line);
    my $frag = (split("/", $items[3]))[0];
    my $reads = $frag."_".($items[1]+1);
    push @{$allele_position{$reads}}, $items[8];
}
close $F1;

# 处理BAM文件
open(my $F2, "/datapool/software/anaconda3/bin/samtools view $bam_in |") or die "无法打开BAM文件 $bam_in: $!";
while(my $line = <$F2>) {
    chomp($line);
    my @items = split("\t", $line);
    my $reads = $items[0]."_".$items[3];
    
    if(exists $allele_position{$reads}) {
        my $cigar = $items[5];
        my $start = $items[3];
        my $position = 0;
        my %allele_pos;
        my @seq = split("", $items[9]);
        
        # 计算read长度
        my $read_length = 0;
        my $cigar_copy = $cigar;
        while ($cigar_copy =~ /(\d+)[MISH]/g) {
            $read_length += $1;
        }
        my $end_pos = $start + $read_length - 1;
        
        if($cigar ne "*") {
            my $current_pos = $start;
            my $seq_index = 0;
            
            while ($cigar !~ /^$/) {
                if($cigar =~ /^([0-9]+[MIDSH])/) {
                    my $cigar_part = $1;
                    
                    if($cigar_part =~ /([0-9]+)M/) {
                        my $length = $1;
                        my $segment_end = $current_pos + $length - 1;
                        
                        # 处理匹配部分
                        for (my $i = 0; $i < $length; $i++) {
                            my $pos = $current_pos + $i;
                            my $in_reverse = in_reverse_region($items[2], $pos);
                            
                            if ($in_reverse) {
                                # 对反向区域的部分进行反向互补
                                my $revcomp_seq = reverse_complement(substr($items[9], $seq_index, 1));
                                $allele_pos{$pos} = $revcomp_seq;
                            } else {
                                # 正向区域保持原样
                                $allele_pos{$pos} = $seq[$seq_index];
                            }
                            $seq_index++;
                        }
                        $current_pos += $length;
                        
                    } elsif($cigar_part =~ /([0-9]+)I/) {
                        my $length = $1;
                        my $in_reverse = in_reverse_region($items[2], $current_pos);
                        
                        if ($in_reverse) {
                            # 反向区域的插入需要反向互补
                            my $insert_seq = substr($items[9], $seq_index, $length);
                            $allele_pos{$current_pos} = reverse_complement($insert_seq);
                        } else {
                            # 正向区域的插入保持原样
                            $allele_pos{$current_pos} = substr($items[9], $seq_index, $length);
                        }
                        $seq_index += $length;
                        $current_pos++;
                        
                    } elsif($cigar_part =~ /([0-9]+)D/) {
                        my $length = $1;
                        for (my $i = 0; $i < $length; $i++) {
                            $allele_pos{$current_pos + $i} = "*";
                        }
                        $current_pos += $length;
                    }
                    
                    $cigar =~ s/$cigar_part//;
                }
            }
            
            # 输出结果
            for my $pos (@{$allele_position{$reads}}) {
                print "$items[0]\t$items[2]\t$reads\t$pos\t$allele_pos{$pos}\n";
            }
        }
    }
}
close $F2;