"""
build_s2omics_rotated_rois.py - S2omics ROIs as returned (rotated squares) in the cell coordinates of BCxenium and IMPRESS.

Input: the first (best) ROI in each S2omics best_roi.pickle (../s2omics_best_roi/<dataset>/<sample>/...), read with a
restricted unpickler (arrays and lists only). S2omics gives each ROI as 4 corners (row, col) on its grid of blocks
(16 px x down_samp_step of its he.jpg) and a boolean mask of the blocks inside. The pickle holds one solution per
number of ROIs tried (o[0][k] = the (k+1)-ROI solution); the last is S2omics' final solution, the one drawn in
main_output/best_roi_on_he.jpg. The first ROI of the final solution is used.

BCxenium (down_samp_step 3; he.jpg at a true 0.500 um/px, so 24 um per block): the ROI is kept as returned,
  41 blocks = 984 um a side. Centre: the registered S2omics centre already used in the analyses
  (xenium/xenium_all_rois.csv); for S2_Top it agrees with the 10x H&E alignment to 40 um. Orientation: the H&E is
  rotated 90 degrees relative to the Xenium cell frame (10x alignment of S2_Top): X increases with the H&E row and
  Y decreases with the H&E column, so a (row, col) edge vector maps to (+row, -col). The registered centres in
  xenium_all_rois.csv belong to S2omics' 1-ROI solution, so each section's translation is fitted from that pair
  (X = tx + 24 row, Y = ty - 24 col, corner means in blocks) and applied to the first ROI of the final solution.
IMPRESS (down_samp_step 10; he.jpg resized to 2.0 um/px, so 320 um per block). GHIST+ cells are in the H&E pixel
  frame, so x = col * 320 um and y = row * 320 um (checked: median 540 cells in the 1-mm window, against 1.5 with x and y
  swapped). The ROI keeps S2omics' centre (centroid of its mask blocks) and angle and is resized to 1 x 1 mm
  (as returned it is 12 blocks = 3.84 mm). This first S2omics run was superseded: update_impress_hires.py then
  replaces the IMPRESS rows with the re-run on the 0.5 um/px H&E (12 blocks of 80 um = 0.96 mm, also resized
  to 1 x 1 mm about S2omics' centre and angle). Run it after this script.
Writes s2omics_rotated_rois.csv: dataset, sample_id, cx_um, cy_um, side_um, tilt_deg, corners x0..x3 / y0..y3,
n_roi_returned. Usage: <venv>/bin/python -I build_s2omics_rotated_rois.py
"""
import csv, glob, os, pickle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.environ.get("ROISCOPE_DATA", os.path.join(os.path.dirname(__file__), "..", "..", "..")))
PICK = os.path.join(ROOT, "results_1_to_5", "s2omics_best_roi")
ALLOWED = {("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct"), ("numpy", "ndarray"),
           ("numpy", "dtype"), ("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"),
           ("builtins", "list"), ("builtins", "tuple")}


class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in ALLOWED: return super().find_class(module, name)
        raise pickle.UnpicklingError(f"blocked {module}.{name}")


def first_roi(path):
    """First ROI of S2omics' final solution (as drawn in best_roi_on_he.jpg), plus the 1-ROI solution's corners."""
    o = SafeUnpickler(open(path, "rb")).load()
    corners = np.array(o[0][-1][0], float)                # 4 x (row, col), blocks
    r, c = np.nonzero(np.asarray(o[2][-1][0], bool))      # blocks inside it
    one = np.array(o[0][0][0], float)                     # 1-ROI solution (the old registered centres)
    return corners, (r.mean() + 0.5, c.mean() + 0.5), len(o[0][-1]), one


xen_centres = {}
with open(os.path.join(ROOT, "xenium", "xenium_all_rois.csv")) as fh:
    for r in csv.DictReader(fh):
        if r["method"].lower() == "s2omics": xen_centres[r["sample_id"]] = (float(r["X_Coord"]), float(r["Y_Coord"]))

rows = []
for path in sorted(glob.glob(os.path.join(PICK, "*", "*", "roi_selection_detailed_output", "*", "*", "best_roi.pickle"))):
    parts = path.split(os.sep); ds, sid = parts[-6], parts[-5]
    corners, (cr, cc), n_roi, one = first_roi(path)
    d1 = corners[1] - corners[0]; d2 = corners[3] - corners[0]        # edge vectors (row, col)
    if ds == "xenium":
        side = 41 * 24.0
        X1, Y1 = xen_centres[sid]; r1, c1 = one.mean(0)                     # registered 1-ROI centre -> translation
        tx, ty = X1 - 24.0 * r1, Y1 + 24.0 * c1
        rf, cf = corners.mean(0); cx, cy = tx + 24.0 * rf, ty - 24.0 * cf
        vec = lambda d: np.array([d[0], -d[1]], float)
    else:
        side = 1000.0
        cx, cy = cc * 320.0, cr * 320.0
        vec = lambda d: np.array([d[1], d[0]], float)
    e1 = vec(d1); e1 /= np.linalg.norm(e1)
    e2 = vec(d2); e2 -= e1 * (e1 @ e2); e2 /= np.linalg.norm(e2)
    h = side / 2
    pts = [(cx + a * e1[0] + b * e2[0], cy + a * e1[1] + b * e2[1]) for a, b in [(-h, -h), (h, -h), (h, h), (-h, h)]]
    tilt = np.degrees(np.arctan2(e1[1], e1[0])) % 90
    rows.append(dict(dataset=ds, sample_id=sid, cx_um=round(cx, 1), cy_um=round(cy, 1), side_um=side,
                     tilt_deg=round(tilt, 1), n_roi_returned=n_roi,
                     **{f"x{i}": round(p[0], 1) for i, p in enumerate(pts)}, **{f"y{i}": round(p[1], 1) for i, p in enumerate(pts)}))

with open(os.path.join(HERE, "s2omics_rotated_rois.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print("wrote", len(rows), "ROIs:", sum(r["dataset"] == "xenium" for r in rows), "BCxenium,", sum(r["dataset"] == "impress" for r in rows), "IMPRESS")
