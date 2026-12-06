import os
import cv2
import numpy as np
from skimage.morphology import disk
from skimage.measure import regionprops_table, label
from scipy.interpolate import CloughTocher2DInterpolator

def ParseLabelImage(ImagePath:str):
    # Marker is on red channel, CV2 BGR
    LabelImage_BGR = cv2.imread(ImagePath, cv2.IMREAD_UNCHANGED).astype(float) / 255
    LabelImage_R_Diff = np.clip(LabelImage_BGR[:,:,2] - LabelImage_BGR[:,:,0] - LabelImage_BGR[:,:,1], 0, 1)
    LabelImage_G_Diff = np.clip(LabelImage_BGR[:,:,1] - LabelImage_BGR[:,:,0] - LabelImage_BGR[:,:,2], 0, 1)

    RedLabelMarkers = regionprops_table(label(LabelImage_R_Diff > 0.75), properties=('label', 'centroid', 'area'))
    GreenLabelMarkers = regionprops_table(label(LabelImage_G_Diff > 0.75), properties=('label', 'centroid', 'area'))
    
    if len(RedLabelMarkers['label']) != 3:
        raise ValueError(f"The number of red markers is [{len(RedLabelMarkers['label'])}] not 3!")
    if len(GreenLabelMarkers['label']) != 1:
        raise ValueError(f"The number of green markers is [{len(GreenLabelMarkers['label'])}] not 1!")
    if np.any(RedLabelMarkers['area'] > 1600) or np.any(RedLabelMarkers['area'] < 100):
        raise ValueError(f"One of the markers is larger than 1600 pixel or smaller than 100 pixel!")
    
    MarkerPos = np.array([(Centroid_R, Centroid_C) for Centroid_R, Centroid_C in zip(RedLabelMarkers['centroid-0'], RedLabelMarkers['centroid-1'])])
    MarkerPos = np.concatenate([MarkerPos, np.array([[GreenLabelMarkers['centroid-0'][0], GreenLabelMarkers['centroid-1'][0]]])], axis = 0)
    MarkerTopLeft = 3

    MarkerPosCenter = np.mean(MarkerPos, axis=0)
    MarkerRelativeAngel = np.arctan2(MarkerPos[:, 0] - MarkerPosCenter[0], MarkerPos[:, 1] - MarkerPosCenter[1])
    MarkerAngelSequence = np.argsort(MarkerRelativeAngel)
    MarkerAngelSequence = np.roll(MarkerAngelSequence, np.where(MarkerAngelSequence == MarkerTopLeft)[0][0])
    return MarkerPos[MarkerAngelSequence]

def ParseMatrixFile(InputPath):
    with open(InputPath) as inputMatrix:
        return np.array([[float(ValueStr.strip()) for ValueStr in line.strip().split("\t")]for line in inputMatrix.read().split("\n") if line.strip()])

def FillBadPoints(MatrixArr, BadRows, BadCols):
    """
    将指定的"检测失败"行与列标记为 NaN，然后用邻域8个检测成功点的均值填充。
    MatrixArr 应为已完成归一化处理、无效点已置为 NaN 的矩阵。
    原本为 NaN 的点（如组织外区域）在填充后仍保持 NaN。
    若某个坏点的所有8邻域均无有效值，则该点保持 NaN。
    """
    FilledMatrix = MatrixArr.copy()

    # 记录原始 NaN 位置，填充完成后需恢复
    OriginalNanMask = np.isnan(FilledMatrix)

    # 收集所有坏点坐标（行与列的并集）
    BadPositions = set()
    for r in BadRows:
        for c in range(FilledMatrix.shape[1]):
            BadPositions.add((int(r), int(c)))
    for c in BadCols:
        for r in range(FilledMatrix.shape[0]):
            BadPositions.add((int(r), int(c)))

    # 先将所有坏点置为 NaN，避免坏点互相干扰
    for (r, c) in BadPositions:
        FilledMatrix[r, c] = np.nan

    # 用8邻域中已有效点的均值填充每个坏点
    for (r, c) in BadPositions:
        NeighborValues = []
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr == 0 and dc == 0:
                    continue
                nr, nc = r + dr, c + dc
                if 0 <= nr < FilledMatrix.shape[0] and 0 <= nc < FilledMatrix.shape[1]:
                    val = FilledMatrix[nr, nc]
                    if not np.isnan(val):
                        NeighborValues.append(val)
        if NeighborValues:
            FilledMatrix[r, c] = float(np.mean(NeighborValues))
        # 若无有效邻域，保持 NaN（视为无信号点）

    # 恢复原始 NaN 位置，确保组织外等本就无效的点不被错误填充
    FilledMatrix[OriginalNanMask] = np.nan

    return FilledMatrix

# -----------------------------------------------------------------------
# 检测失败行列列表
# 每个元素为字典，字段说明：
#   MatrixFileName : str   - 矩阵文件名（仅文件名，不含目录）
#   BadRows        : list  - 检测失败的行索引（0-based）
#   BadCols        : list  - 检测失败的列索引（0-based）
# -----------------------------------------------------------------------
BadDetectionList = [
    {
        "MatrixFileName": "matrix-2.txt",
        "BadCols": [2,19,20,24,43],
        "BadRows": [1,22,27,44,47]
    },
    {
        "MatrixFileName": "matrix-3.txt",
        "BadCols": [2,19,22]
    },
    {
        "MatrixFileName": "matrix-4.txt",
        "BadCols": [2,19,20,24],
        "BadRows": [19,45]
    },
    {
        "MatrixFileName": "matrix-5.txt",
        "BadCols": [1,22,41,42,43,47],
        "BadRows": [19,27]
    },
    {
        "MatrixFileName": "matrix-6.txt",
        "BadCols": [5,6,20],
        "BadRows": [19,22,23,27,44,47]
    },
    {
        "MatrixFileName": "matrix-7.txt",
        "BadRows": [1,26,44]
    },
    {
        "MatrixFileName": "matrix-8.txt",
        "BadCols": [4,41,43]
    },
    {
        "MatrixFileName": "matrix-9.txt",
        "BadCols": [7,8,20,46]
    },
    {
        "MatrixFileName": "matrix-10.txt",
        "BadCols": [3,4,5,7,8]
    },
    {
        "MatrixFileName": "matrix11.txt",
        "BadRows": [1,8]
    },
    {
        "MatrixFileName": "matrix12.txt",
        "BadCols": [19,46],
        "BadRows": [24]
    },
]

# 以文件名为键构建快速查找字典
BadDetectionDict = {entry["MatrixFileName"]: entry for entry in BadDetectionList}

# -----------------------------------------------------------------------

InputMatrixDir = r"D:\Develop\SpacialAlignment\spaimgalign\FQ-三维测序及成像数据\FQ-三维-测序结果\测序结果-matrix（其中15、16、18、19四组结果有问题剔除掉了）"
LabelImageDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Padded"
OutputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Overlay_V3_LogScale"

MatrixDict = dict()
for i in range(2,13):
    MatrixFileName = rf"matrix-{i}.txt"
    MatrixFile = os.path.join(InputMatrixDir, MatrixFileName)
    MatrixArr = ParseMatrixFile(MatrixFile)
    MatrixMask = MatrixArr >= 100
    MatrixArr[np.logical_not(MatrixMask)] = np.nan

    # 若当前矩阵文件存在检测失败行列，则进行填充
    if MatrixFileName in BadDetectionDict:
        entry = BadDetectionDict[MatrixFileName]
        if "BadRows" not in entry:
            entry["BadRows"] = []
        if "BadCols" not in entry:
            entry["BadCols"] = []
        MatrixArr = FillBadPoints(MatrixArr, entry["BadRows"], entry["BadCols"])
        print(f"[FillBadPoints] {MatrixFileName}: BadRows={entry['BadRows']}, BadCols={entry['BadCols']}")

    MatrixDict[i] = MatrixArr

# Standardize the matrix values across all matrices
AllValues = np.stack(list(MatrixDict.values())).ravel()
AllValues = AllValues[np.logical_not(np.isnan(AllValues))]
Matrix_Mean = np.mean(AllValues)
MatrixDict = {i: np.log2(MatrixArr / Matrix_Mean) for i, MatrixArr in MatrixDict.items()}

# Clip the matrix values to the 1st and 99th percentiles to reduce the influence of outliers
AllValues = np.stack(list(MatrixDict.values())).ravel()
AllValues = AllValues[np.logical_not(np.isnan(AllValues))]
Matrix_Min, Matrix_Max = np.sort(AllValues)[[(len(AllValues) // 100), (-len(AllValues) // 100)]]
print(f"Matrix value range before clipping: min={AllValues.min()}, max={AllValues.max()}")
MatrixDict = {i: np.clip((MatrixArr - Matrix_Min) / (Matrix_Max - Matrix_Min), 0, 1) for i, MatrixArr in MatrixDict.items()}

for i in range(2,13): 
    CurrentMatrix = MatrixDict[i]
    # CurrentMatrix -= Min
    # CurrentMatrix /= (Max - Min)
    # CurrentMatrix *= 255
    # CurrentMatrixHeatmapColor = cv2.applyColorMap(CurrentMatrix.astype(np.uint8), cv2.COLORMAP_JET)

    ImageFile = os.path.join(LabelImageDir, rf"3D-{i}spot.png")
    MarkerPositions = ParseLabelImage(ImageFile)

    PlotImage = cv2.imread(ImageFile)

    StartPos = MarkerPositions[0]
    X_Vector = MarkerPositions[3] - MarkerPositions[0]
    Y_Vector = MarkerPositions[1] - MarkerPositions[0]

    ValidMask = np.where(np.logical_not(np.isnan(CurrentMatrix)))
    PositionRC = list()
    ValueList = list()
    MaskRadius = int(np.ceil((np.linalg.norm(np.array(X_Vector) + np.array(Y_Vector)) / (MatrixArr.shape[0] - 1)) / 2))

    # Fill Nan values for better interp
    FilledMatrix = CurrentMatrix.copy()
    MaxIter = FilledMatrix.size
    IterCount = 0
    while np.any(np.isnan(FilledMatrix)):
        NanMask = np.isnan(FilledMatrix)
        Padded = np.pad(FilledMatrix, 1, mode='constant', constant_values=np.nan)
        # 收集每个位置的 8 邻域 (axis=0: 8 个邻居方向)
        Neighbors = np.stack([
            Padded[0:-2, 0:-2], Padded[0:-2, 1:-1], Padded[0:-2, 2:],
            Padded[1:-1, 0:-2],                       Padded[1:-1, 2:],
            Padded[2:,  0:-2], Padded[2:,  1:-1], Padded[2:,  2:],
        ], axis=0)
        NonNanCount = np.sum(~np.isnan(Neighbors), axis=0)
        NeighborMean = np.nanmean(Neighbors, axis=0)
        FillMask = NanMask & (NonNanCount > 0)
        if not np.any(FillMask):
            break  # 剩余 NaN 完全孤立，无法填充
        FilledMatrix[FillMask] = NeighborMean[FillMask]
        IterCount += 1
        if IterCount > MaxIter:
            raise RuntimeError("NaN filling exceeded maximum iterations — possible disconnected region.")

    # Interp
    FilledMask = np.where(np.logical_not(np.isnan(FilledMatrix)))
    for Point_R, Point_C in zip(FilledMask[0], FilledMask[1]):
        Position = StartPos + (X_Vector * (Point_R / (MatrixArr.shape[0] - 1))) + (Y_Vector * (Point_C / (MatrixArr.shape[1] - 1)))
        PositionRC.append((Position[0], Position[1]))
        ValueList.append(FilledMatrix[Point_R, Point_C])

    MaskImage = np.zeros((PlotImage.shape[0], PlotImage.shape[1]), dtype=np.uint8)
    for Point_R, Point_C in zip(ValidMask[0], ValidMask[1]):
        Position = StartPos + (X_Vector * (Point_R / (MatrixArr.shape[0] - 1))) + (Y_Vector * (Point_C / (MatrixArr.shape[1] - 1)))
        cv2.circle(MaskImage, (int(Position[1]), int(Position[0])), MaskRadius, 255, -1)
    
    MaskImage = cv2.dilate(MaskImage, disk(MaskRadius // 2))
    MaskImage = cv2.erode(MaskImage, disk(MaskRadius // 2))
    MaskImage = cv2.dilate(MaskImage, disk(MaskRadius // 2))
    MaskImage = cv2.erode(MaskImage, disk(MaskRadius // 2))

    MaskImage = cv2.dilate(MaskImage, disk(MaskRadius // 2))

    AlphaMask_Label = label(cv2.GaussianBlur(MaskImage, (None, None), (MaskRadius / 2)) > 127)
    AlphaMask_Props = regionprops_table(AlphaMask_Label, properties=('label', 'area'))
    AlphaMask = (AlphaMask_Label == AlphaMask_Props['label'][np.argmax(AlphaMask_Props['area'])])

    Interp = CloughTocher2DInterpolator(np.array(PositionRC), np.array(ValueList), fill_value=np.nan)
    cols = np.arange(MaskImage.shape[1])
    rows = np.arange(MaskImage.shape[0])
    grid_cols, grid_rows = np.meshgrid(cols, rows)
    InterpMatrix = Interp(grid_cols, grid_rows).T
    RawInterpMatrixMask = np.isnan(InterpMatrix)
    InterpMatrix[RawInterpMatrixMask] = 0

    InterpMatrix *= 255
    InterpMatrix = np.clip(InterpMatrix, 0, 255).astype(np.uint8)
    AlphaMask[RawInterpMatrixMask] = False
    # InpaintArea = np.logical_or(np.logical_and(AlphaMask <255, AlphaMask > 0), np.logical_and(RawInterpMatrixMask, AlphaMask > 0)).astype(np.uint8) * 255
    # InterpMatrix = cv2.inpaint(InterpMatrix, InpaintArea, inpaintRadius=(MaskRadius // 2), flags=cv2.INPAINT_NS)
    # InterpMatrix = cv2.GaussianBlur(InterpMatrix, (None, None), (MaskRadius / 4))

    # InterpMatrix = ((InterpMatrix.astype(float) * (AlphaMask).astype(float)) / 255).astype(np.uint8)

    HeatmapColor = cv2.applyColorMap(InterpMatrix, cv2.COLORMAP_JET)
    Background = np.ones_like(HeatmapColor) * 255

    OutputImage = np.ones_like(HeatmapColor) * 255
    OutputImage[AlphaMask] = HeatmapColor[AlphaMask]
    OutputImage = np.clip(OutputImage, 0, 255).astype(np.uint8)
    
    # cv2.imshow("", cv2.resize(OutputImage, (1000,1000)))
    # cv2.waitKey(0)


        # if (MatrixArr[Point_R, Point_C]) != np.nan:
        #     cv2.circle(OverLayImage, (int(Position[1]), int(Position[0])), 55, CurrentMatrixHeatmapColor[Point_R, Point_C].tolist(), 32)

    cv2.imwrite(os.path.join(OutputDir, rf"3D-{i}spot.png"), OutputImage)




a= 0
