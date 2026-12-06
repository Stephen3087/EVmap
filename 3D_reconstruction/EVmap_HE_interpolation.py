import os
import cv2
import numpy as np
from skimage.measure import label
from skimage.morphology import disk, binary_opening
from skimage.segmentation import watershed
from multiprocessing import Pool

from skimage.transform import warp
from skimage.registration import optical_flow_tvl1

def InterpImage(InputPathA, InputPathB, OutputPath):
    ImageA = cv2.imread(InputPathA, cv2.IMREAD_COLOR)
    ImageB = cv2.imread(InputPathB, cv2.IMREAD_COLOR)

    GrayA = cv2.cvtColor(ImageA, cv2.COLOR_BGR2GRAY)
    GrayB = cv2.cvtColor(ImageB, cv2.COLOR_BGR2GRAY)
    
    nr, nc = ImageA.shape[0], ImageA.shape[1]
    row_coords, col_coords = np.meshgrid(np.arange(nr), np.arange(nc), indexing='ij')

    A2B_v, A2B_u = optical_flow_tvl1(GrayA, GrayB)
    B2A_v, B2A_u = optical_flow_tvl1(GrayB, GrayA)
    
    ImageA_warp = warp(ImageA, np.array([row_coords + (A2B_v / 2), col_coords + (A2B_u / 2)]), mode='edge')
    ImageB_warp = warp(ImageB, np.array([row_coords + (B2A_v / 2), col_coords + (B2A_u / 2)]), mode='edge')

    cv2.imwrite(OutputPath, np.clip((ImageA_warp.astype(float) / 2) + (ImageB_warp.astype(float) / 2), 0, 255).astype(np.uint8))

if __name__ == "__main__":
    InputDir = r"D:\Develop\SpacialAlignment\spaimgalign\ManualAlign\Transformed_Interploted"

    WorkerThread = 4
    FileList = list()
    for fileName in os.listdir(InputDir):
        FileList.append(fileName)
    FileList = [os.path.join(InputDir, fileName) for fileName in  sorted(FileList, key= lambda x: float(x.split('-')[1][:-8]))]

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