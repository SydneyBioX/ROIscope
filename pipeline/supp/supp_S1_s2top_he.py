"""Whole-section H&E for Supplementary Fig. S1 (BCxenium S2_Top), resampled into the Xenium micron frame (5 um/px).

10x alignment (he_imagealignment.csv) maps original H&E pixels to Xenium pixels (0.2125 um). he.jpg is that H&E
resampled to 0.5 um per pixel, so the alignment is rescaled by 0.5 / (0.2125 * |scale|). Checked by cross-correlating
H&E darkness with cell density at 25-um resolution (best rescale 1.825, shift 0 um, r = 0.73).
Writes data/S1_s2top_he/overview.png covering x 0-10300 um, y 0-8000 um.
"""
import os
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
ROOT = os.path.abspath(os.environ.get("ROISCOPE_DATA", os.path.join(os.path.dirname(__file__), "..", "..", "..")))
SRC = os.path.join(ROOT, "xenium/xenium_processed/S2_Top")
OUT = os.path.join(ROOT, "results_1_to_5/supp_figures/data/S1_s2top_he")
PX_UM, UM_PER_PX, W_UM, H_UM = 0.2125, 5.0, 10300, 8000
A = np.loadtxt(os.path.join(SRC, "source/he_imagealignment.csv"), delimiter=",")
down = 0.5 / (PX_UM * np.hypot(A[0, 0], A[0, 1]))
M = np.diag([1 / down, 1 / down, 1]) @ np.linalg.inv(A) @ np.diag([1 / PX_UM, 1 / PX_UM, 1])   # micron -> he.jpg pixel
T = M @ np.diag([UM_PER_PX, UM_PER_PX, 1])
he = Image.open(os.path.join(SRC, "he.jpg"))
img = he.transform((round(W_UM / UM_PER_PX), round(H_UM / UM_PER_PX)), Image.AFFINE, tuple(T[:2].ravel()),
                   resample=Image.BILINEAR, fillcolor=(255, 255, 255))
os.makedirs(OUT, exist_ok=True)
img.save(os.path.join(OUT, "overview.png"))
print("saved", img.size)
