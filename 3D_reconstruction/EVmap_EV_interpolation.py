import os
import cv2
import numpy as np
from skimage.measure import label
from skimage.morphology import disk, binary_opening
from skimage.segmentation import watershed
from multiprocessing import Pool

from skimage.transform import warp
from skimage.registration import optical_flow_tvl1
from scipy.spatial import cKDTree

def InterpImage(InputPathA, InputPathB, OutputPath):
    ImageA = cv2.imread(InputPathA, cv2.IMREAD_COLOR)
    ImageB = cv2.imread(InputPathB, cv2.IMREAD_COLOR)

    # Start from here
    # ---- 1. Build background mask: pixels close to white (sum of abs diff < 6) ----
    def build_mask(img_bgr):
        """Return boolean mask: True = background (near white), False = foreground."""
        diff = np.abs(img_bgr.astype(np.float32) - 255.0)
        return np.sum(diff, axis=2) > 6.0

    maskA = build_mask(ImageA)
    maskB = build_mask(ImageB)

    # ---- 2. Reverse COLORMAP_JET: foreground pixels → original scalar value, background → NaN ----
    # Precompute the JET LUT: 256 BGR entries for values in [0, 1]
    jet_lut = cv2.applyColorMap(
        np.arange(256, dtype=np.uint8).reshape(1, -1), cv2.COLORMAP_JET
    )[0]  # shape (256, 3), BGR, uint8

    # Build KDTree for fast nearest-neighbor lookup in BGR space
    jet_tree = cKDTree(jet_lut.astype(np.float32))

    def reverse_jet(img_bgr, mask):
        """Reverse COLORMAP_JET: map BGR colors back to scalar values in [0, 1].
        Mask=True (background) pixels → NaN."""
        h, w = img_bgr.shape[:2]
        values = np.full((h, w), np.nan, dtype=np.float32)
        if np.any(mask):
            pixels = img_bgr[mask].astype(np.float32)  # (N, 3)
            _, indices = jet_tree.query(pixels)
            values[mask] = indices.astype(np.float32) / 255.0
        return values

    valA = reverse_jet(ImageA, maskA)
    valB = reverse_jet(ImageB, maskB)

    # ---- 3. Nan-mean of the two value arrays, then convert back to heatmap ----
    val_interp = np.nanmean(np.stack([valA, valB], axis=0), axis=0)

    # Convert interpolated values back to JET heatmap
    val_clipped = np.nan_to_num(val_interp, nan=0.0)
    val_uint8 = np.clip(val_clipped * 255.0, 0, 255).astype(np.uint8)
    heatmap_interp = cv2.applyColorMap(val_uint8, cv2.COLORMAP_JET)

    # ---- 4. Watershed interpolation of the two masks ----
    # Intersection = region 1 (sure foreground)
    # Complement of union = region 2 (sure background)
    # Symmetric difference = unknown (filled by watershed)

    LogicalAndArr = np.logical_and(maskA, maskB)
    LogicalOrArr = np.logical_or(maskA, maskB)

    MarkerArray = np.zeros_like(maskA, dtype=np.uint8)
    MarkerArray[LogicalAndArr] = 1
    MarkerArray[np.logical_not(LogicalOrArr)] = 2

    # Interpolated mask: region 1 after watershed
    mask_interp = (watershed(np.ones_like(maskA, dtype=np.uint8) * 255, markers=MarkerArray) == 1)

    # ---- 5. Set non-mask (background) regions to white, output ----
    ImageInterp = heatmap_interp.copy()
    ImageInterp[~mask_interp] = (255, 255, 255)

    # Ends here

    cv2.imwrite(OutputPath, ImageInterp)

if __name__ == "__main__":
    InputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Overlay_V3_LogScale_Transformed"

    WorkerThread = 4
    FileList = list()
    for fileName in os.listdir(InputDir):
        if fileName.endswith(".png") and fileName.startswith("3D-"):
            FileList.append(fileName)
    FileList = [os.path.join(InputDir, fileName) for fileName in sorted(FileList, key= lambda x: float(x.split('-')[1][:-8]))]

    AllTaskList = list()
    for ImgA, ImgB in zip(FileList[:-1], FileList[1:]):
        ImgAID = float(os.path.basename(ImgA).split('-')[1][:-8])
        ImgBID = float(os.path.basename(ImgB).split('-')[1][:-8])
        InterpImgID = "{:.8f}".format((ImgAID + ImgBID) / 2.0)
        InterpImgName = f"3D-{InterpImgID}spot.png"
        InterpImgPath = os.path.join(InputDir, InterpImgName)

        AllTaskList.append([ImgA, ImgB, InterpImgPath])

    [InterpImage(*Task) for Task in AllTaskList]
    # WorkerPool = Pool(WorkerThread)
    # WorkerPool.starmap(InterpImage, AllTaskList)