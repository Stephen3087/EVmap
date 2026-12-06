import os
import cv2
import numpy as np
from skimage.measure import label
from skimage.morphology import disk, binary_opening, binary_erosion
from skimage.segmentation import watershed
from multiprocessing import Pool

def ReconstructImage(InputPath, OutputDir):
    ColorDict = {
        "Color1": (21, 24, 35), 
        "Color2": (233, 160, 0), 
        "Color3": (68, 153, 0), 
    }
    MaskList = list()
    ColorList = list()

    for ColorName, ColorValue in ColorDict.items():
        CurrentColorMaskPath = InputPath.replace("Color1", ColorName)
        CurrentColorMask = cv2.imread(CurrentColorMaskPath, cv2.IMREAD_GRAYSCALE) > 127
        MaskList.append(CurrentColorMask)
        ColorList.append(ColorValue)
    
    MaskArr = np.zeros_like(MaskList[0], dtype=int)

    for ColorID, Mask in enumerate(MaskList):
        RemovingMask = np.logical_and(MaskArr != 0, Mask)
        MaskArr[Mask] = ColorID + 1 # Use 0 as background
        MaskArr[RemovingMask] = 0

    del MaskList

    OutputImage = np.zeros((MaskArr.shape[0], MaskArr.shape[1], 3), dtype=np.uint8) * 255
    for ColorID, ColorValue in enumerate(ColorList):
        CurrentColorMask = binary_erosion((MaskArr == (ColorID + 1)), disk(5)) 
        OutputImage[np.where(CurrentColorMask)] = ColorValue
    
    InputFileName = os.path.basename(InputPath)
    InputFileID = float(os.path.basename(InputFileName.split('_',maxsplit=1)[1]).split('-')[1][:-8])
    OutputFileID = "{:.8f}".format(InputFileID)
    OutputFileName = f"3D-{OutputFileID}spot.png"
    OutputPath = os.path.join(OutputDir, OutputFileName)
    cv2.imwrite(OutputPath, OutputImage)



if __name__ == "__main__":
    InputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Polished"
    OutputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Reconstructed"

    AllTaskList = list()
    for fileName in os.listdir(InputDir):
        if fileName.startswith("Color1"):
            InputFilePath = os.path.join(InputDir, fileName)
            AllTaskList.append([InputFilePath, OutputDir])

    WorkerThread = 8
    WorkerPool = Pool(WorkerThread)
    WorkerPool.starmap(ReconstructImage, AllTaskList)