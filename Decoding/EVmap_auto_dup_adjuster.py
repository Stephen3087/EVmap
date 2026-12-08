import subprocess
import sys
import os
import re
import time


def run_pipeline_and_get_duplication_rate(input_file, sample_size, temp_output="temp_sampled.fastq.gz"):
    """
    运行抽样和pipeline，返回duplication rate
    """
    print(f"\n正在抽样 {sample_size:,} reads...")

    # 1. 运行抽样（使用命令行参数）
    try:
        subprocess.run([
            "python", "split_fastq_by_reads.py",
            input_file,
            temp_output,
            str(sample_size)
        ], check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"抽样过程出错: {e}")
        return None

    # 2. 运行pipeline获取duplication rate
    print("运行pipeline分析...")
    try:
        result = subprocess.run([
            "python", "wupipeline3+backgroudoff2.py", "plot_heatmap",
            "-in", temp_output,
            "-l", "0",
            "-z", "z_9",
            "-ab", "mCD81",
            "-s", "temp_CD81.pdf",
            "-xy", "XY_barcode1206.txt",
            "-f",
            "-json", "brain_Z9_1.json",
            "-bs", "True"
        ], capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"Pipeline运行出错: {e}")
        return None

    # 3. 从输出中提取duplication rate
    output_text = result.stderr + result.stdout
    print("Pipeline输出片段:", output_text[-500:])  # 打印最后500字符用于调试

    dup_match = re.search(r"Duplication rate:\s*([\d.]+)", output_text)

    if dup_match:
        duplication_rate = float(dup_match.group(1))
        print(f"当前Duplication rate: {duplication_rate}%")
        return duplication_rate
    else:
        # 尝试其他可能的匹配模式
        dup_match2 = re.search(r"duplication rate:\s*([\d.]+)", output_text, re.IGNORECASE)
        if dup_match2:
            duplication_rate = float(dup_match2.group(1))
            print(f"当前Duplication rate: {duplication_rate}%")
            return duplication_rate
        else:
            print("无法提取Duplication rate，输出中未找到匹配的模式")
            return None


def auto_adjust_duplication_rate(input_file, target_dup_rate=0.84165, initial_sample_size=1000000):
    """
    自动调整抽样数量以达到目标duplication rate
    """
    current_sample_size = initial_sample_size
    max_iterations = 15
    tolerance = 0.002

    history = []

    for iteration in range(max_iterations):
        print(f"\n{'=' * 50}")
        print(f"第 {iteration + 1} 次迭代")
        print(f"{'=' * 50}")

        current_dup_rate = run_pipeline_and_get_duplication_rate(input_file, current_sample_size)

        if current_dup_rate is None:
            break

        history.append((current_sample_size, current_dup_rate))

        diff = abs(current_dup_rate - target_dup_rate)
        print(f"当前: {current_dup_rate}%, 目标: {target_dup_rate}%, 差值: {diff}%")

        if diff <= tolerance:
            print(f"\n🎯 达到目标Duplication rate!")
            return current_sample_size, current_dup_rate, history

        # 修正的公式：Dup率与抽样数量成正比
        adjustment_factor = target_dup_rate / current_dup_rate  # 这里修正了！
        new_sample_size = int(current_sample_size * adjustment_factor)

        # 限制抽样数量范围
        new_sample_size = max(100000, min(new_sample_size, 50000000))

        print(f"调整因子: {adjustment_factor:.3f}")
        print(f"调整抽样数量: {current_sample_size:,} -> {new_sample_size:,}")

        current_sample_size = new_sample_size

        # 清理临时文件
        for temp_file in ["temp_sampled.fastq.gz", "temp_CD81.pdf"]:
            if os.path.exists(temp_file):
                os.remove(temp_file)

        time.sleep(1)

    # 找到历史中最接近目标的结果
    best_diff = float('inf')
    best_size = current_sample_size
    best_dup_rate = current_dup_rate

    for size, dup_rate in history:
        diff = abs(dup_rate - target_dup_rate)
        if diff < best_diff:
            best_diff = diff
            best_size = size
            best_dup_rate = dup_rate

    print(f"\n⚠️ 达到最大迭代次数，使用最佳结果")
    print(f"最佳Duplication rate: {best_dup_rate}% (目标: {target_dup_rate}%)")
    print(f"最佳抽样数量: {best_size:,} reads")

    return best_size, best_dup_rate, history


def print_history(history, target_dup_rate):
    """打印调整历史"""
    print(f"\n{'=' * 60}")
    print("调整历史:")
    print(f"{'=' * 60}")
    print(f"{'迭代':<8} {'抽样数量':<15} {'Duplication Rate':<18} {'与目标差值':<12}")
    print(f"{'-' * 60}")

    for i, (size, dup_rate) in enumerate(history):
        diff = abs(dup_rate - target_dup_rate)
        print(f"{i + 1:<8} {size:<15,} {dup_rate:<18.5f}% {diff:<12.5f}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("用法: python auto_dup_adjuster.py 输入文件.fastq.gz")
        print("示例: python auto_dup_adjuster.py JZ25216194-RJ-20251025-FQ-K-K_combined_R1.fastq.gz")
        sys.exit(1)

    input_file = sys.argv[1]
    target_dup_rate = 0.84165  # 目标值为0.84165%

    if not os.path.exists(input_file):
        print(f"错误: 输入文件 {input_file} 不存在")
        sys.exit(1)

    print("=== Duplication Rate 自动调整工具 ===")
    print(f"输入文件: {input_file}")
    print(f"目标Duplication rate: {target_dup_rate}%")
    print(f"开始自动调整...")

    final_sample_size, final_dup_rate, history = auto_adjust_duplication_rate(
        input_file, target_dup_rate
    )

    # 打印历史
    print_history(history, target_dup_rate)

    # 生成最终结果
    print(f"\n生成最终结果文件...")
    final_output = f"final_output_{final_sample_size}.fastq.gz"
    final_plot = f"CD81_final_{final_sample_size}.pdf"

    try:
        # 生成最终抽样文件
        subprocess.run([
            "python", "split_fastq_by_reads.py",
            input_file,
            final_output,
            str(final_sample_size)
        ], check=True)

        # 生成最终图表
        subprocess.run([
            "python", "wupipeline3+backgroudoff2.py", "plot_heatmap",
            "-in", final_output,
            "-l", "0",
            "-z", "z_9",
            "-ab", "mCD81",
            "-s", final_plot,
            "-xy", "XY_barcode1206.txt",
            "-f",
            "-json", "brain_Z9_1.json",
            "-bs", "True"
        ], check=True)

        print(f"\n✅ 完成!")
        print(f"最终抽样数量: {final_sample_size:,} reads")
        print(f"最终Duplication rate: {final_dup_rate}%")
        print(f"最终输出文件: {final_output}")
        print(f"最终图表文件: {final_plot}")

    except subprocess.CalledProcessError as e:
        print(f"生成最终文件时出错: {e}")

    # 清理临时文件
    for temp_file in ["temp_sampled.fastq.gz", "temp_CD81.pdf"]:
        if os.path.exists(temp_file):
            os.remove(temp_file)