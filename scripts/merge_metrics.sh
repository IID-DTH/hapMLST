#!/bin/bash

output=$1
tmpdir=$(mktemp -d)

# 第一步：提取所有文件的指标，保持原顺序
for file in */*.ecoli.statistics.tsv; do
    sample=$(grep "^Sample" "$file" | awk '{print $2}')
    # 提取Metric（去掉分隔符和Value列）
    awk '!/^=====/ && NF==2 && $1!="Sample" {print $1"\t"$2}' "$file" > "$tmpdir/${sample}.txt"
done

# 第二步：从第一个文件获取指标顺序
first_file=$(ls $tmpdir/*.txt | head -1)
metrics=$(cut -f1 "$first_file")

# 第三步：创建matrix
{
    # header：Sample + 各指标
    echo -n "Sample"
    echo "$metrics" | while read metric; do
        echo -n -e "\t$metric"
    done
    echo ""
    
    # 数据行
    for sample_file in "$tmpdir"/*.txt; do
        sample=$(basename "$sample_file" .txt)
        echo -n "$sample"
        
        echo "$metrics" | while read metric; do
            value=$(awk -v m="$metric" '$1==m {print $2}' "$sample_file")
            echo -n -e "\t${value:-NA}"
        done
        echo ""
    done
} > $output

rm -rf "$tmpdir"

echo "合并完成！"
head -5 $output