#!/usr/bin/perl
$raw_pos=shift;    # 参考位点文件(新格式: contig position allele)
$input_pos=shift;  # 样本变异文件(原格式)
%depth=();
%depth_allele=();

# 读取样本变异数据(保持原处理方式)
open (F1,$input_pos);
while(<F1>){
    chomp;
    unless(/chr/){
        @items=split;
        $depth{$items[0]."_".$items[1]}=$items[3];         # 存储位点总深度
        $allele=$items[0]."_".$items[1]."_".$items[6];    # 格式: contig_position_allele
        $depth_allele{$allele}=$items[7];                 # 存储等位基因深度
    }
}
close F1;

# 处理新格式的参考位点文件
open (F2,$raw_pos);
while(<F2>){
    chomp;
    @items=split;
    # 输出前三列: contig, position, allele (对应原0,1,6列)
    print join("\t",@items[0,1,2]);
    
    # 检查该位点是否在样本数据中存在
    if(!exists $depth{$items[0]."_".$items[1]}){
        print "\t0\t0\n";  # 不存在则输出0
    }else{
        # 存在则输出总深度
        print "\t".$depth{$items[0]."_".$items[1]};
        
        # 检查特定等位基因是否存在
        $allele_r=$items[0]."_".$items[1]."_".$items[2];  # 新格式使用第2列作为allele
        if(exists $depth_allele{$allele_r}){
            # 存在则输出等位基因深度和频率
            print "\t".$depth_allele{$allele_r}."\t".($depth_allele{$allele_r}/$depth{$items[0]."_".$items[1]})."\n";
        }else{
            print "\t0\t0\n";  # 不存在则输出0
        }
    }
}
close F2;
