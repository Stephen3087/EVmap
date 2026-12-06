import os
import cv2
import numpy as np
from skimage.morphology import disk, binary_opening
from multiprocessing import Pool

def ReadSector(InputPath, OutputDir):
    ColorDict = {
        "Color1": (21, 24, 35), 
        "Color2": (233, 160, 0), 
        "Color3": (68, 153, 0), 
    }

    InputFileName = os.path.basename(InputPath)
    CurrentImage = cv2.imread(InputPath, cv2.IMREAD_COLOR)

    for ColorName, ColorValue in ColorDict.items():
        CurrentMask = np.sum(np.abs(CurrentImage.astype(float) - ColorValue), axis=-1) < 24
        CurrentMask = binary_opening(CurrentMask, disk(5))
        cv2.imwrite(os.path.join(OutputDir, ColorName + "_" + InputFileName), CurrentMask.astype(np.uint8) * 255)

if __name__ == "__main__":
    InputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Transformed"
    OutputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Polished"
    WorkerThread = 8

    TaskList = list()
    for fileName in os.listdir(InputDir):
        TaskList.append([os.path.join(InputDir, fileName), OutputDir])

    WorkerPool = Pool(WorkerThread)
    WorkerPool.starmap(ReadSector, TaskList)

    # for Task in TaskList:
    #     ReadSector(*Task)