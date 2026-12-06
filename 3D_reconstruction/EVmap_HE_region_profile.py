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


if __name__ == "__main__":
    # ==============================
    #  调试参数（根据需要修改）
    # ==============================
    path = r"d:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Reconstructed"
    # path = r"d:\Develop\SpacialAlignment\spaimgalign\ManualAlign\\Overlay_V2_LogScale_Transformed"
    direction = "row"   # "row" 提取行 / "col" 提取列
    position = 3108      # 0-indexed，第几行/列
    threads = 4         # 并行线程数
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
    ax_right_top.set_ylabel("Z (slice index)")

    # --- 右下：分类占比堆叠面积图 ---
    if result.ndim != 3 or result.shape[2] != 3:
        print("警告: 图像不是3通道彩色图，无法进行颜色分类")
        ax_right_bot.text(0.5, 0.5, "Need 3-channel color image",
                          transform=ax_right_bot.transAxes, ha='center', va='center')
    else:
        # 定义目标颜色 (BGR格式，cv2.imread返回BGR)
        TARGET_BGR = {
            'cat1': np.array([233, 160, 0]),   # RGB(0,160,233) -> BGR
            'cat2': np.array([68, 153, 0]),    # RGB(0,153,68)  -> BGR
            'cat3': np.array([21, 24, 35]),    # RGB(35,24,21)  -> BGR
            'bg':   np.array([0, 0, 0]),       # RGB(0,0,0)    -> BGR
        }

        # 对每个像素按颜色分类
        is_cat1 = np.all(result == TARGET_BGR['cat1'], axis=2)  # (Z, W)
        is_cat2 = np.all(result == TARGET_BGR['cat2'], axis=2)
        is_cat3 = np.all(result == TARGET_BGR['cat3'], axis=2)
        is_bg   = np.all(result == TARGET_BGR['bg'],   axis=2)

        # 每列各类别像素计数
        n_cat1 = np.sum(is_cat1, axis=0).astype(float)
        n_cat2 = np.sum(is_cat2, axis=0).astype(float)
        n_cat3 = np.sum(is_cat3, axis=0).astype(float)
        n_bg   = np.sum(is_bg,   axis=0).astype(float)
        n_total = n_cat1 + n_cat2 + n_cat3 + n_bg
        n_cat_total = n_cat1 + n_cat2 + n_cat3

        # 计算占比（避免除零）
        prop_bg   = np.divide(n_bg,   n_total, out=np.zeros_like(n_bg),   where=n_total > 0)
        prop_cat1 = np.divide(n_cat1, n_cat_total, out=np.zeros_like(n_cat1), where=n_cat_total > 0)
        prop_cat2 = np.divide(n_cat2, n_cat_total, out=np.zeros_like(n_cat2), where=n_cat_total > 0)
        prop_cat3 = np.divide(n_cat3, n_cat_total, out=np.zeros_like(n_cat3), where=n_cat_total > 0)

        # 使用 np.where / np.min / np.max 找到背景占比 <50% 的首尾位置
        effective_area = prop_bg < 0.5
        if np.any(effective_area):
            first_pos = np.min(np.where(effective_area)[0])
            last_pos  = np.max(np.where(effective_area)[0])
        else:
            first_pos = 0
            last_pos  = len(prop_bg) - 1

        print(f"背景占比>50%的范围: [{first_pos}, {last_pos}]")

        # 裁剪到虚线范围内
        x_range = np.arange(first_pos, last_pos + 1)
        prop_cat1_crop = prop_cat1[first_pos:last_pos + 1]
        prop_cat2_crop = prop_cat2[first_pos:last_pos + 1]
        prop_cat3_crop = prop_cat3[first_pos:last_pos + 1]

        # 堆叠面积图（不绘制背景占比）
        ax_right_bot.stackplot(x_range,
                               prop_cat1_crop, prop_cat2_crop, prop_cat3_crop,
                               colors=['#00A0E9', '#009944', '#231815'],
                               labels=['Cat1 (0,160,233)', 'Cat2 (0,153,68)', 'Cat3 (35,24,21)'])
        ax_right_bot.set_title("Category Proportion per Column")
        ax_right_bot.set_xlabel("X (pixel)" if direction == "row" else "Y (pixel)")
        ax_right_bot.set_ylabel("Proportion")
        ax_right_bot.set_ylim(0, 1)
        ax_right_bot.legend(loc='upper right', fontsize=8)

        # 在比例图上画红色虚线垂线（边界处）
        ax_right_bot.axvline(x=first_pos, color='red', linestyle='--', linewidth=1)
        ax_right_bot.axvline(x=last_pos,  color='red', linestyle='--', linewidth=1)

        # 在切面图上画红色虚线垂线
        ax_right_top.axvline(x=first_pos, color='red', linestyle='--', linewidth=1)
        ax_right_top.axvline(x=last_pos,  color='red', linestyle='--', linewidth=1)

        # Align right_top and right_bot x-axis limits
        ax_right_top.set_xlim(-0.5, result_rgb.shape[1] - 0.5)
        ax_right_bot.set_xlim(-0.5, result_rgb.shape[1] - 0.5)

    plt.tight_layout()
    plt.show()