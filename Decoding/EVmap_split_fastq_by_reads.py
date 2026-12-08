import gzip
import random
import sys


def split_fastq_by_reads(input_file, output_file, target_reads=1000000):
    """
    从fastq文件中随机抽取指定数量的reads
    target_reads: 目标reads数
    """
    print(f"目标: 抽取 {target_reads:,} 个reads")

    # 首先统计总记录数
    print("正在统计文件信息...")
    with gzip.open(input_file, 'rb') as f:
        total_records = 0
        lines = []

        for line in f:
            lines.append(line)
            if len(lines) == 4:  # 一个完整的fastq记录
                total_records += 1
                lines = []

    print(f"文件信息: {total_records:,} 个reads")

    # 计算抽样比例
    sampling_ratio = min(1.0, target_reads / total_records)
    actual_target_reads = min(target_reads, total_records)

    print(f"需要抽取 {actual_target_reads:,} 个reads (抽样比例: {sampling_ratio:.2%})")

    # 随机抽样
    current_reads = 0
    with gzip.open(input_file, 'rb') as f_in, gzip.open(output_file, 'wb') as f_out:
        lines = []
        processed_records = 0

        for line in f_in:
            lines.append(line)

            if len(lines) == 4:  # 一个完整的fastq记录
                processed_records += 1

                # 随机决定是否选择这个read
                if random.random() < sampling_ratio and current_reads < actual_target_reads:
                    # 写入这个read的所有4行
                    for l in lines:
                        f_out.write(l)
                    current_reads += 1

                lines = []

                # 进度显示
                if processed_records % 1000000 == 0:
                    progress = min(1.0, current_reads / actual_target_reads)
                    print(f"进度: {processed_records:,}/{total_records:,} 记录, "
                          f"已选择: {current_reads:,} 记录 ({progress:.1%})")

                # 如果达到目标reads数，提前退出
                if current_reads >= actual_target_reads:
                    break

    # 最终统计
    print(f"\n完成!")
    print(f"实际抽取: {current_reads:,} 个reads")
    print(f"输出文件: {output_file}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("用法: python split_fastq_by_reads.py 输入文件.fastq.gz 输出文件.fastq.gz [目标reads数]")
        print("默认抽取100万reads")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]

    # 从命令行参数读取目标reads数，如果没有则使用默认值
    if len(sys.argv) >= 4:
        target_reads = int(sys.argv[3])
    else:
        target_reads = 1000000  # 默认值

    split_fastq_by_reads(input_file, output_file, target_reads)