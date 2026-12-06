import os
import cv2
import numpy as np
from skimage.measure import label
from skimage.morphology import disk, binary_opening
from skimage.segmentation import watershed
from multiprocessing import Pool

def FindCenter(InputMask):
    AllPoints = np.array(np.where(InputMask)).T
    ExpectedCenter = np.mean(AllPoints, axis=0)
    CenterPoint = AllPoints[np.argmin(np.linalg.norm(np.abs(AllPoints - ExpectedCenter), axis=-1))]
    return CenterPoint

def InterpMask(InputArrA, InputArrB):
    LogAndArr = np.logical_and(InputArrA, InputArrB)
    LogOrArr = np.logical_or(InputArrA, InputArrB)

    MarkerArray = np.zeros_like(InputArrA, dtype=np.uint8)
    MarkerArray[LogAndArr] = 1
    MarkerArray[np.logical_not(LogOrArr)] = 2

    return (watershed(np.ones_like(InputArrA, dtype=np.uint8) * 255, markers=MarkerArray) == 1)

def InterpImage(InputPathA, InputPathB, OutputPath):
    MaskA = cv2.imread(InputPathA, cv2.IMREAD_GRAYSCALE) > 127
    MaskB = cv2.imread(InputPathB, cv2.IMREAD_GRAYSCALE) > 127

    MaskALabel = label(MaskA)
    MaskBLabel = label(MaskB)

    for LabelID in np.unique(MaskALabel):
        CurrentLabelMask = (MaskALabel == LabelID)
        if np.max(MaskB[CurrentLabelMask]) == 0:
            AddingCenter = FindCenter(CurrentLabelMask)
            MaskB[AddingCenter[0], AddingCenter[1]] = True

    for LabelID in np.unique(MaskBLabel):
        CurrentLabelMask = (MaskBLabel == LabelID)
        if np.max(MaskA[CurrentLabelMask]) == 0:
            AddingCenter = FindCenter(CurrentLabelMask)
            MaskA[AddingCenter[0], AddingCenter[1]] = True
    
    cv2.imwrite(OutputPath, InterpMask(MaskA, MaskB).astype(np.uint8) * 255)

if __name__ == "__main__":
    InputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Polished"

    WorkerThread = 3
    ColorDict = dict()
    for fileName in os.listdir(InputDir):
        fileColor = fileName.split("_")[0]
        if fileColor not in ColorDict.keys():
            ColorDict[fileColor] = list()
        ColorDict[fileColor].append(fileName)
    
    
    for fileColor in ColorDict.keys():
        ColorDict[fileColor] = [os.path.join(InputDir, fileName) for fileName in sorted(ColorDict[fileColor], key= lambda x: float(x.split('-')[1][:-8]))]

    AllTaskList = list()
    for fileColor, SortedFileList in ColorDict.items():
        for ImgA, ImgB in zip(SortedFileList[:-1], SortedFileList[1:]):
            ImgAID = float(os.path.basename(ImgA).split('-')[1][:-8])
            ImgBID = float(os.path.basename(ImgB).split('-')[1][:-8])
            InterpImgID = "{:.8f}".format((ImgAID + ImgBID) / 2.0)
            InterpImgName = f"{fileColor}_3D-{InterpImgID}spot.png"
            InterpImgPath = os.path.join(InputDir, InterpImgName)

            AllTaskList.append([ImgA, ImgB, InterpImgPath])

    WorkerPool = Pool(WorkerThread)
    WorkerPool.starmap(InterpImage, AllTaskList)
    # [InterpImage(*Task) for Task in AllTaskList]
    
    # OutputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Marked_Polished"
    # WorkerThread = 8

    # TaskList = list()
    # for fileName in os.listdir(InputDir):
    #     TaskList.append([os.path.join(InputDir, fileName), OutputDir])

    # WorkerPool = Pool(WorkerThread)
    # WorkerPool.starmap(ReadSector, TaskList)

    # # for Task in TaskList:
    # #     ReadSector(*Task)