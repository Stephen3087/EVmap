Matrix = {
    "3D-1spot.png": 
    [
        [[0,0], [0,0]],
        [[6000,0], [6000,0]],
        [[0,6000], [0,6000]],
        [[6000,6000], [6000,6000]],
    ],
    "3D-2spot.png": 
    [
        [[0,0], [317.5,-30.5]],
        [[6000,0], [5946.2,107.3]],
        [[0,6000], [-135.4, 5868.1]],
        [[6000,6000], [5765,6156]],
    ],
    "3D-3spot.png": 
    [
        [[0,0], [223,184]],
        [[6000,0], [5980,60]],
        [[0,6000], [-64, 6158]],
        [[6000,6000], [6114,6315]],
    ],
    "3D-4spot.png": 
    [
        [[0,0], [292,82]],
        [[6000,0], [6009,260]],
        [[0,6000], [-286, 5986]],
        [[6000,6000], [5523,6475]],
    ],
    "3D-5spot.png": 
    [
        [[0,0], [350,296]],
        [[6000,0], [5946,222]],
        [[0,6000], [-59, 6135]],
        [[6000,6000], [5926,6501]],
    ],
    "3D-6spot.png": 
    [
        [[0,0], [434,153]],
        [[6000,0], [5973,155]],
        [[0,6000], [-358, 5953]],
        [[6000,6000], [5883,6347]],
    ],
    "3D-7spot.png": 
    [
        [[0,0], [317,172]],
        [[6000,0], [6053,89]],
        [[0,6000], [-175, 5811]],
        [[6000,6000], [5814,6057]],
    ],
    "3D-8spot.png": 
    [
        [[0,0], [442,283]],
        [[6000,0], [6165,284]],
        [[0,6000], [-283, 5777]],
        [[6000,6000], [5697,6294]],
    ],
    "3D-9spot.png": 
    [
        [[0,0], [202,391]],
        [[6000,0], [6013,-195]],
        [[0,6000], [-156, 6023]],
        [[6000,6000], [6199,5899]],
    ],
    "3D-10spot.png": 
    [
        [[0,0], [340,294]],
        [[6000,0], [6209,540]],
        [[0,6000], [-806, 5880]],
        [[6000,6000], [5214,6752]],
    ],
    "3D-11spot.png": 
    [
        [[0,0], [-173,537]],
        [[6000,0], [5659,-20]],
        [[0,6000], [-29, 5962]],
        [[6000,6000], [6357,5096]],
    ],
    "3D-12spot.png": 
    [
        [[0,0], [-13,776]],
        [[6000,0], [6099,233]],
        [[0,6000], [-195, 6320]],
        [[6000,6000], [6613,5892]],
    ],
}

import numpy as np
import cv2
import os

inputdir = r"./spaimgalign/ManualAlign/Overlay_V3_LogScale"
outputdir = r"./spaimgalign/ManualAlign/Overlay_V3_LogScale_Transformed"
# Interp = cv2.INTER_CUBIC
Interp = cv2.INTER_NEAREST

for filename in os.listdir(inputdir):
    if filename.endswith('png') and filename in Matrix.keys():
        InputImage = cv2.imread(os.path.join(inputdir, filename), cv2.IMREAD_UNCHANGED)
        TransformPoints = np.array(Matrix[filename], dtype=np.float32).transpose(1,0,2)
        TransformMatrix = cv2.getPerspectiveTransform(TransformPoints[0].copy(), TransformPoints[1].copy())
        InputImage = np.clip(InputImage.astype(float) * 1.25, 0, 255).astype(np.uint8)
        OutputImage = cv2.warpPerspective(InputImage, TransformMatrix, (InputImage.shape[1],InputImage.shape[0]), borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255), flags=Interp)
        cv2.imwrite(os.path.join(outputdir, filename), OutputImage)
