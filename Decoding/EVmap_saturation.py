import subprocess
import sys
import os
import re
import time
import argparse

# Runtime configuration (set by command-line arguments in main()).
CONFIG = {
    "pipeline": "EVmap_decoding.py",
    "splitter": "EVmap_subsampling.py",
    "xy": "EVmap_XY_barcode.txt",
    "json": "",
    "z": "z_2",
    "ab": "IgG",
}


def run_pipeline_and_get_duplication_rate(input_file, sample_size, temp_output="temp_sampled.fastq.gz",
                                          is_final_verification=False):
    if not is_final_verification:
        print("正在抽样 {:,} reads...".format(sample_size))
    else:
        print("最终验证: 抽样 {:,} reads...".format(sample_size))

    try:
        subprocess.run([
            sys.executable, CONFIG["splitter"],
            input_file,
            temp_output,
            str(sample_size)
        ], check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print("抽样过程出错: {}".format(e))
        return None, None

    if not is_final_verification:
        print("运行pipeline分析...")

    try:
        cmd = [
            sys.executable, CONFIG["pipeline"], "plot_heatmap",
            "-in", temp_output,
            "-l", "0",
            "-z", CONFIG["z"],
            "-ab", CONFIG["ab"],
            "-s", "temp_{}_{}.pdf".format(CONFIG["ab"], sample_size),
            "-xy", CONFIG["xy"],
            "-f",
            "-bs", "True"
        ]
        if CONFIG["json"]:
            cmd += ["-json", CONFIG["json"]]
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print("Pipeline运行出错: {}".format(e))
        if e.stdout:
            print(e.stdout)
        if e.stderr:
            print(e.stderr)
        return None, None

    output_text = result.stderr + result.stdout

    actual_reads = None
    reads_match = re.search(r">>> Read (\d+) lines", output_text)
    if reads_match:
        actual_reads = int(reads_match.group(1))

    dup_match = re.search(r"Duplication rate:\s*([\d.]+)", output_text)
    if dup_match:
        duplication_rate = float(dup_match.group(1))
    else:
        dup_match2 = re.search(r"duplication rate:\s*([\d.]+)", output_text, re.IGNORECASE)
        if dup_match2:
            duplication_rate = float(dup_match2.group(1))
        else:
            print("无法提取Duplication rate")
            return None, actual_reads

    reads_text = "{:,}".format(actual_reads) if actual_reads is not None else "N/A"
    if not is_final_verification:
        print("当前Duplication rate: {}% (读取行数: {})".format(duplication_rate, reads_text))
    else:
        print("验证结果: Duplication rate: {}% (读取行数: {})".format(duplication_rate, reads_text))

    return duplication_rate, actual_reads


def intelligent_adjust_duplication_rate(input_file, target_dup_rate=9.0, initial_sample_size=30000):
    current_sample_size = initial_sample_size
    max_iterations = 15
    tolerance = 0.05

    history = []
    best_result = None
    best_diff = float('inf')
    consecutive_same_size = 0
    last_sample_size = None

    min_sample_size = 10000
    max_sample_size = 30000000

    best_temp_file = "best_sampled.fastq.gz"
    best_plot_file = "best_{}.pdf".format(CONFIG["ab"])

    for iteration in range(max_iterations):
        print("" + "=" * 50)
        print("第 {} 次迭代".format(iteration + 1))
        print("=" * 50)

        temp_output = "temp_sampled_iter{}.fastq.gz".format(iteration)
        current_dup_rate, actual_reads = run_pipeline_and_get_duplication_rate(
            input_file, current_sample_size, temp_output
        )

        if current_dup_rate is None:
            break

        history.append((current_sample_size, current_dup_rate, actual_reads))

        diff = abs(current_dup_rate - target_dup_rate)
        print("当前: {}%, 目标: {}%, 差值: {}%".format(current_dup_rate, target_dup_rate, diff))

        improvement_threshold = 0.05
        if diff < best_diff * (1 - improvement_threshold):
            best_diff = diff
            best_result = {
                'sample_size': current_sample_size,
                'dup_rate': current_dup_rate,
                'actual_reads': actual_reads,
                'iteration': iteration + 1,
                'temp_file': temp_output,
                'plot_file': "temp_{}_{}.pdf".format(CONFIG["ab"], current_sample_size)
            }
            print("发现明显改善的最佳结果！(迭代 {})".format(iteration + 1))

            if os.path.exists(best_temp_file):
                os.remove(best_temp_file)
            if os.path.exists(temp_output):
                os.rename(temp_output, best_temp_file)

            if os.path.exists(best_plot_file):
                os.remove(best_plot_file)
            plot_file = "temp_{}_{}.pdf".format(CONFIG["ab"], current_sample_size)
            if os.path.exists(plot_file):
                os.rename(plot_file, best_plot_file)

        # 先判断是否达标，达标直接退出
        if diff <= tolerance:
            print("达到目标Duplication rate! (差值 {:.5f}% <= 容差 {}%)".format(diff, tolerance))
            return current_sample_size, current_dup_rate, history, best_result

        # 计算调整因子；零重复率时增加抽样量，避免除零。
        adjustment_factor = (target_dup_rate / current_dup_rate
                             if current_dup_rate > 0 else 2.0)

        if last_sample_size == current_sample_size:
            consecutive_same_size += 1
            if consecutive_same_size >= 2:
                print("连续 {} 次抽样数相同，加大调整幅度".format(consecutive_same_size))
                if current_dup_rate > target_dup_rate:
                    adjustment_factor = adjustment_factor * 0.8
                else:
                    adjustment_factor = adjustment_factor * 1.2
        else:
            consecutive_same_size = 0

        last_sample_size = current_sample_size

        new_sample_size = int(current_sample_size * adjustment_factor)
        new_sample_size = max(min_sample_size, min(new_sample_size, max_sample_size))

        print("调整因子: {:.3f}".format(adjustment_factor))
        print("调整抽样数量: {:,} -> {:,}".format(current_sample_size, new_sample_size))

        if abs(new_sample_size - current_sample_size) < current_sample_size * 0.05:
            if diff > tolerance * 5:
                print("调整幅度太小且差值仍大，强制调整")
                if current_dup_rate > target_dup_rate:
                    new_sample_size = int(current_sample_size * 0.75)
                else:
                    new_sample_size = int(current_sample_size * 1.25)
                new_sample_size = max(min_sample_size, min(new_sample_size, max_sample_size))
                print("强制调整抽样数量: {:,} -> {:,}".format(current_sample_size, new_sample_size))
            else:
                print("差值较小，使用正常计算的微调结果: {:,} -> {:,}".format(current_sample_size, new_sample_size))

        current_sample_size = new_sample_size

        time.sleep(1)

    if best_result:
        print("" + "=" * 60)
        print("使用历史最佳结果 (迭代 {})".format(best_result['iteration']))
        print("=" * 60)
        print("最佳抽样数量: {:,} reads".format(best_result['sample_size']))
        print("最佳Duplication rate: {}%".format(best_result['dup_rate']))
        print("实际读取行数: {:,}".format(best_result['actual_reads']))
        print("与目标差值: {:.5f}%".format(best_diff))
        return best_result['sample_size'], best_result['dup_rate'], history, best_result
    else:
        best_size = None
        best_dup = None
        best_iter = None
        best_diff = float('inf')
        for i, (size, dup_rate, _) in enumerate(history):
            diff = abs(dup_rate - target_dup_rate)
            if best_size is None or diff < best_diff:
                best_diff = diff
                best_size = size
                best_dup = dup_rate
                best_iter = i + 1

        if best_size:
            print("使用历史中最佳结果 (迭代 {})".format(best_iter))
            print("抽样数量: {:,} reads".format(best_size))
            print("Duplication rate: {}%".format(best_dup))
            return best_size, best_dup, history, None

        print("错误: 未找到有效结果")
        return None, None, history, None


def print_history(history, target_dup_rate, best_iteration=None):
    print("" + "=" * 80)
    print("调整历史:")
    print("=" * 80)
    print("{:<6} {:<14} {:<14} {:<20} {:<14} {:<10}".format(
        "迭代", "目标抽样数", "实际读取数", "Duplication Rate", "与目标差值", "状态"))
    print("-" * 80)

    best_diff = float('inf')
    if best_iteration is None:
        for i, (_, dup_rate, _) in enumerate(history):
            diff = abs(dup_rate - target_dup_rate)
            if diff < best_diff:
                best_diff = diff
                best_iteration = i + 1

    for i, (target_size, dup_rate, actual_reads) in enumerate(history):
        diff = abs(dup_rate - target_dup_rate)
        actual_reads_str = "{:,}".format(actual_reads) if actual_reads else "N/A"

        status = ""
        if (i + 1) == best_iteration:
            status = "最佳"
        elif diff <= 0.05:
            status = "达标"

        print("{:<6} {:<14,} {:<14} {:<20.5f}% {:<14.5f} {:<10}".format(
            i + 1, target_size, actual_reads_str, dup_rate, diff, status))


def main():
    parser = argparse.ArgumentParser(
        description="Subsample reads until the UMI duplication rate approaches a target value.")
    parser.add_argument("input_file", help="Input gzipped FASTQ file")
    parser.add_argument("--target", type=float, default=9.0,
                        help="Target duplication rate in percent (default: 9.0)")
    parser.add_argument("--initial", type=int, default=30000,
                        help="Initial number of reads to sample (default: 30000)")
    parser.add_argument("--pipeline", default="EVmap_decoding.py",
                        help="Path to EVmap_decoding.py")
    parser.add_argument("--splitter", default="EVmap_subsampling.py",
                        help="Path to EVmap_subsampling.py")
    parser.add_argument("-z", default="z_2", help="Z-axis barcode name passed to the pipeline")
    parser.add_argument("-ab", default="IgG", help="Antibody barcode name passed to the pipeline")
    parser.add_argument("-xy", default="EVmap_XY_barcode.txt",
                        help="X/Y barcode table passed to the pipeline")
    parser.add_argument("-json", default="",
                        help="Optional tissue-selection JSON passed to the pipeline")
    args = parser.parse_args()

    CONFIG.update({
        "pipeline": args.pipeline,
        "splitter": args.splitter,
        "xy": args.xy,
        "json": args.json,
        "z": args.z,
        "ab": args.ab,
    })

    input_file = args.input_file
    target_dup_rate = args.target

    if not os.path.exists(input_file):
        print("错误: 输入文件 {} 不存在".format(input_file))
        sys.exit(1)

    print("=== Duplication Rate 智能调整工具 ===")
    print("输入文件: {}".format(input_file))
    print("目标Duplication rate: {}%".format(target_dup_rate))
    print("开始智能调整...")

    final_sample_size, final_dup_rate, history, best_result = intelligent_adjust_duplication_rate(
        input_file, target_dup_rate, initial_sample_size=args.initial
    )

    if final_sample_size is None:
        print("错误: 调整失败")
        sys.exit(1)

    best_iter = best_result['iteration'] if best_result else None
    print_history(history, target_dup_rate, best_iter)

    print("使用已保存的最佳结果...")

    best_output = "final_output_{}.fastq.gz".format(final_sample_size)
    best_plot = "{}_final_{}.pdf".format(CONFIG["ab"], final_sample_size)

    if best_result and os.path.exists("best_sampled.fastq.gz"):
        os.rename("best_sampled.fastq.gz", best_output)
        print("已重命名最佳抽样文件: {}".format(best_output))

        best_saved_plot = "best_{}.pdf".format(CONFIG["ab"])
        if os.path.exists(best_saved_plot):
            os.rename(best_saved_plot, best_plot)
            print("已重命名最佳图表文件: {}".format(best_plot))
    else:
        print("生成最终文件: {}".format(best_output))
        subprocess.run([
            sys.executable, CONFIG["splitter"],
            input_file,
            best_output,
            str(final_sample_size)
        ], check=True, capture_output=True, text=True)

    print("运行最终验证...")
    try:
        cmd = [
            sys.executable, CONFIG["pipeline"], "plot_heatmap",
            "-in", best_output,
            "-l", "0",
            "-z", CONFIG["z"],
            "-ab", CONFIG["ab"],
            "-s", best_plot,
            "-xy", CONFIG["xy"],
            "-f",
            "-bs", "True"
        ]
        if CONFIG["json"]:
            cmd += ["-json", CONFIG["json"]]
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)

        output_text = result.stderr + result.stdout
        dup_match = re.search(r"Duplication rate:\s*([\d.]+)", output_text)

        if dup_match:
            actual_final_dup_rate = float(dup_match.group(1))
            print("最终完成!")
            print("最终抽样数量: {:,} reads".format(final_sample_size))
            print("最终Duplication rate: {}%".format(actual_final_dup_rate))
            print("历史记录Dup率: {}%".format(final_dup_rate))
            print("与目标差值: {:.5f}%".format(abs(actual_final_dup_rate - target_dup_rate)))
        else:
            print("无法提取最终Dup率")
            print("最终抽样数量: {:,} reads".format(final_sample_size))
            print("历史记录Dup率: {}%".format(final_dup_rate))
    except Exception as e:
        print("最终验证出错: {}".format(e))
        print("最终抽样数量: {:,} reads".format(final_sample_size))
        print("历史记录Dup率: {}%".format(final_dup_rate))

    print("最终输出文件: {}".format(best_output))
    print("最终图表文件: {}".format(best_plot))

    print("清理临时文件...")
    for temp_file in os.listdir("."):
        if (temp_file.startswith("temp_sampled_iter") or
                temp_file.startswith("temp_{}_".format(CONFIG["ab"]))):
            try:
                os.remove(temp_file)
            except Exception:
                pass


if __name__ == "__main__":
    main()
