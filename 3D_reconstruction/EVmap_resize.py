import os
import cv2
from multiprocessing import Pool


def resize_image(src_path, dst_path, target_size=(2000, 2000), interpolation=cv2.INTER_NEAREST):
    try:
        img = cv2.imread(src_path)
        if img is None:
            print(f"Image reading failed for {src_path}")
            return
        resized = cv2.resize(img, target_size, interpolation=interpolation)
        cv2.imwrite(dst_path, resized)
        print(f"Image processed: {os.path.basename(src_path)}")
    except Exception as e:
        print(f"Error occurred while processing {src_path}: {e}")

if __name__ == "__main__":
    input_dir = "./spaimgalign/ManualAlign/Overlay_V3_LogScale_Transformed"
    output_dir = "./spaimgalign/ManualAlign/Overlay_V3_LogScale_Transformed/Resize_2K"

    os.makedirs(output_dir, exist_ok=True)

    tasks = [
        (os.path.join(input_dir, file_name), os.path.join(output_dir, file_name))
        for file_name in os.listdir(input_dir) if file_name.lower().endswith(".png")
    ]


    if not tasks:
        print(f"No .png file found in {input_dir}")

    with Pool() as pool:
        pool.starmap(resize_image, tasks)
