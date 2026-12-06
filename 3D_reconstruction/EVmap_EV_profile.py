"""
SlicePlot.py — Z轴切片可视化工具

从一组 PNG 图像中提取指定行/列，按 Z 轴顺序竖向拼接，
生成类似"剖面图"的效果，用于三维数据可视化。

用法：在 if __name__ == "__main__" 中修改调试参数后直接运行。
"""

import os
import cv2
import numpy as np
import matplotlib.pyplot as plt
from multiprocessing import Pool
from scipy.spatial import cKDTree


def parse_sort_key(filename: str) -> float:
    """从文件名中提取排序用的 float 值。

    移除 "3D-" 前缀和 "spot.png" 后缀，将剩余部分转为 float。
    例如: "3D-2.00000000spot.png" -> 2.0
          "3D-10spot.png"        -> 10.0
    """
    name = filename
    if name.startswith("3D-"):
        name = name[3:]
    if name.endswith("spot.png"):
        name = name[:-8]
    return float(name)


def extract_slice(args: tuple) -> np.ndarray:
    """从单张图像中提取指定行或列。

    Args:
        args: (filepath, direction, position) 元组
            filepath:  图像文件路径
            direction: "row" 提取行 / "col" 提取列
            position:  0-indexed 行号或列号

    Returns:
        提取的切片数据，灰度图为 1D 数组，彩色图为 2D 数组 (W,C) 或 (H,C)
    """
    filepath, direction, position = args
    img = cv2.imread(filepath, cv2.IMREAD_UNCHANGED)
    if img is None:
        raise ValueError(f"无法读取图像: {filepath}")

    if direction == "row":
        return img[position, ...]
    elif direction == "col":
        return img[:, position, ...]
    else:
        raise ValueError(f"未知的 direction: {direction}，请使用 'row' 或 'col'")


def reverse_jet_all(img_bgr: np.ndarray, value_min: float = 0.0, value_max: float = 1.0) -> np.ndarray:
    """Reverse COLORMAP_JET: map BGR colors back to scalar values in [value_min, value_max].

    对所有像素进行反向映射，但将接近纯白 (255,255,255) 或纯黑 (0,0,0)
    的背景像素设为 NaN。
    """
    h, w = img_bgr.shape[:2]
    pixels = img_bgr.reshape(-1, 3).astype(np.float32)

    # 背景检测：与纯白或纯黑的绝对差之和 < 6 视为背景
    diff_white = np.sum(np.abs(pixels - 255.0), axis=1)
    diff_black = np.sum(np.abs(pixels - 0.0), axis=1)
    is_bg = (diff_white < 6.0) | (diff_black < 6.0)

    values = np.full(h * w, np.nan, dtype=np.float32)
    fg_mask = ~is_bg
    if np.any(fg_mask):
        _, indices = jet_tree.query(pixels[fg_mask])
        values[fg_mask] = indices.astype(np.float32) / 255.0  # [0, 1]
        # 映射到 [value_min, value_max]
        values[fg_mask] = values[fg_mask] * (value_max - value_min) + value_min
    return values.reshape(h, w)


# 预计算 JET LUT，供 reverse_jet_all 使用
jet_lut = cv2.applyColorMap(
    np.arange(256, dtype=np.uint8).reshape(1, -1), cv2.COLORMAP_JET
)[0]  # shape (256, 3), BGR, uint8
jet_tree = cKDTree(jet_lut.astype(np.float32))


if __name__ == "__main__":
    # ==============================
    #  调试参数（根据需要修改）
    # ==============================
    # path = r"d:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Reconstructed"
    path = r"d:\Develop\SpacialAlignment\spaimgalign\ManualAlign\\Overlay_V3_LogScale_Transformed"
    direction = "col"   # "row" 提取行 / "col" 提取列
    position = 3932      # 0-indexed，第几行/列
    threads = 4         # 并行线程数
    SliceCount = 11     # 右上切片图 Y 轴显示的切片总数（1 到 SliceCount）
    ValueMin = -3.177301365979694     # 热图原始值的最小值（用于 reverse_jet_all 映射）
    ValueMax = 4.310136746949021      # 热图原始值的最大值（用于 reverse_jet_all 映射）
    # ==============================

    # 1. 遍历文件夹，记录所有 .png 文件
    png_files = [f for f in os.listdir(path) if f.lower().endswith(".png")]
    if not png_files:
        raise FileNotFoundError(f"在 {path} 中未找到任何 .png 文件")

    # 2. 按文件名中的 float 值从小到大排序
    png_files.sort(key=parse_sort_key)
    print(f"找到 {len(png_files)} 个 PNG 文件")
    print(f"排序后前 5 个: {png_files[:5]}")
    print(f"排序后后 5 个: {png_files[-5:]}")

    # 3. 多进程并行提取切片
    args_list = [(os.path.join(path, f), direction, position) for f in png_files]

    with Pool(processes=threads) as pool:
        slices = pool.map(extract_slice, args_list)

    print(f"成功提取 {len(slices)} 个切片")

    # 4. 将每个切片视为一行，从上到下（Z轴）竖向拼接
    #    灰度图切片为 1D -> reshape 为 (1, N)
    #    彩色图切片为 2D -> reshape 为 (1, N, C)
    if slices[0].ndim == 1:
        slices_2d = [s.reshape(1, -1) for s in slices]
    else:
        slices_2d = [s.reshape(1, s.shape[0], s.shape[1]) for s in slices]

    result = np.vstack(slices_2d)
    print(f"拼接结果尺寸: {result.shape}")

    # 读取第一张原图，在其上画出切片位置的红线
    first_img = cv2.imread(os.path.join(path, png_files[0]), cv2.IMREAD_UNCHANGED)
    first_img_rgb = cv2.cvtColor(first_img, cv2.COLOR_BGR2RGB)

    # 在第一张图上画红线标记切片位置
    annotated = first_img_rgb.copy()
    if direction == "row":
        y = position
        line_width = max(1, round(first_img.shape[0] / 200))  # 原图宽度的 1/200
        cv2.line(annotated, (0, y), (annotated.shape[1] - 1, y),
                 (255, 0, 0), thickness=line_width)
    else:
        x = position
        line_width = max(1, round(first_img.shape[1] / 200))  # 原图宽度的 1/200
        cv2.line(annotated, (x, 0), (x, annotated.shape[0] - 1),
                 (255, 0, 0), thickness=line_width)

    # 并排展示：左侧 = 带红线的第一张原图，右侧 = Z轴切片拼接结果
    # 使用 GridSpec 实现左侧占两行、右侧上下各一行的布局
    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.6], hspace=0.35, wspace=0.05)

    ax_left = fig.add_subplot(gs[:, 0])      # 左侧占满两行
    ax_right_top = fig.add_subplot(gs[0, 1])  # 右上
    ax_right_bot = fig.add_subplot(gs[1, 1])  # 右下

    # --- 左侧：第一张原图 + 红线 ---
    ax_left.imshow(annotated)
    ax_left.set_title(f"First Image ({png_files[0]})\n"
                      f"{direction}={position} (red line, width={line_width}px)")
    ax_left.axis("off")

    # --- 右上：Z轴切片拼接 ---
    if result.ndim == 2:
        result_rgb = cv2.cvtColor(result, cv2.COLOR_GRAY2RGB)
    else:
        result_rgb = cv2.cvtColor(result, cv2.COLOR_BGR2RGB)

    ax_right_top.imshow(result_rgb, aspect="auto")
    ax_right_top.set_title(f"Z-axis Slice (direction={direction}, position={position})")
    ax_right_top.set_xlabel("X (pixel)" if direction == "row" else "Y (pixel)")
    # Y 轴显示 1 到 SliceCount，不影响实际渲染
    z_pixels = result_rgb.shape[0]
    y_ticks = np.linspace(0, z_pixels - 1, min(SliceCount, z_pixels))
    y_labels = [f"{i + 1}" for i in range(len(y_ticks))]
    ax_right_top.set_yticks(y_ticks)
    ax_right_top.set_yticklabels(y_labels)
    ax_right_top.set_ylabel("Z (slice index)")

    # --- 右下：将切片逆向映射为原始值，绘制均值折线图 + 95% 置信区间 ---
    # result shape: (Z, W, 3) — BGR 图像切片拼接
    # 对每一列（沿 Z 轴）的像素，先逆向 JET 映射得到原始值，再计算统计量
    val_result = reverse_jet_all(result, ValueMin, ValueMax)  # shape (Z, W)，值域 [ValueMin, ValueMax]

    # 计算每列 NaN 比例，找出有效区域（NaN 占比 < 50%）
    nan_ratio = np.mean(np.isnan(val_result), axis=0)  # shape (W,)
    valid_cols = np.where(nan_ratio < 0.5)[0]
    if len(valid_cols) == 0:
        raise ValueError("没有找到任何有效列（NaN 占比 < 50%）")
    left_bound = valid_cols[0]
    right_bound = valid_cols[-1]
    print(f"有效区域边界: left={left_bound}, right={right_bound}")

    # 在热图上画红色虚线边界
    ax_right_top.axvline(x=left_bound, color="red", linestyle="--", linewidth=1.0)
    ax_right_top.axvline(x=right_bound, color="red", linestyle="--", linewidth=1.0)

    # 裁剪到有效区域
    val_valid = val_result[:, left_bound:right_bound + 1]  # shape (Z, W_valid)

    # 沿 Z 轴（axis=0）计算每列的均值和 95% 置信区间
    n_z = val_valid.shape[0]
    mean_vals = np.nanmean(val_valid, axis=0)  # shape (W_valid,)
    std_vals = np.nanstd(val_valid, axis=0)    # shape (W_valid,)

    # 95% 置信区间：使用 t 分布（当 n 较大时近似正态）
    from scipy import stats as sp_stats
    t_crit = sp_stats.t.ppf(0.975, df=n_z - 1)  # 双尾 95% CI
    ci_half = t_crit * std_vals / np.sqrt(n_z)
    lower_ci = mean_vals - ci_half
    upper_ci = mean_vals + ci_half

    x_axis = np.arange(left_bound, right_bound + 1)
    ax_right_bot.plot(x_axis, mean_vals, color="steelblue", linewidth=1.0, label="Mean")
    ax_right_bot.fill_between(x_axis, lower_ci, upper_ci,
                              color="steelblue", alpha=0.25, label="95% CI")
    ax_right_bot.axvline(x=left_bound, color="red", linestyle="--", linewidth=1.0)
    ax_right_bot.axvline(x=right_bound, color="red", linestyle="--", linewidth=1.0)
    ax_right_bot.set_title("Mean Expression Value with 95% CI")
    ax_right_bot.set_xlabel("X (pixel)" if direction == "row" else "Y (pixel)")
    ax_right_bot.set_ylabel("Expression Fold Change (Comparing to mean, log2 scale)")
    ax_right_bot.set_ylim(ValueMin, ValueMax)
    ax_right_bot.set_xlim(-0.5, val_result.shape[1] - 0.5)
    ax_right_bot.legend(fontsize=8)

    plt.tight_layout()
    plt.show()