"""Replace the IMPRESS rows of s2omics_rotated_rois.csv with the high-resolution S2omics re-run (0.5 um/px H&E,
4 Dec 2026; impress/s2omics_hires/impress_s2omics_hires/impress_s2omics_hires_roi.csv, first ROI per slide).
The re-run corners are in native H&E px, the frame of the GHIST+ cell centroids (no registration needed). They are
converted to the cell um frame used everywhere else (x_centroid * 1.253) and, as before, the square is resized to
1 x 1 mm about S2omics' centre at S2omics' angle. BCxenium rows are unchanged.
The previous table is kept as s2omics_rotated_rois_before_impress_hires.csv."""
import csv, os, shutil
import numpy as np

ROOT = os.path.abspath(os.environ.get("ROISCOPE_DATA", os.path.join(os.path.dirname(__file__), "..", "..", "..")))
HERE = os.path.join(ROOT, "results_1_to_5", "s2omics_rotated")
SRC = os.path.join(ROOT, "impress", "s2omics_hires", "impress_s2omics_hires", "impress_s2omics_hires_roi.csv")
OUT = os.path.join(HERE, "s2omics_rotated_rois.csv")
BAK = os.path.join(HERE, "s2omics_rotated_rois_before_impress_hires.csv")
UM_PER_PX, SIDE = 1.253, 1000.0

if not os.path.exists(BAK):
    shutil.copy(OUT, BAK)
old = list(csv.DictReader(open(BAK)))
fields = list(old[0].keys())
rows = [r for r in old if r["dataset"] != "impress"]
for r in csv.DictReader(open(SRC)):
    c = np.array([[float(r[f"x{i}_native_px"]), float(r[f"y{i}_native_px"])] for i in range(4)]) * UM_PER_PX
    cx, cy = c.mean(0)
    e1 = c[1] - c[0]; e1 /= np.linalg.norm(e1)
    e2 = c[3] - c[0]; e2 -= e1 * (e1 @ e2); e2 /= np.linalg.norm(e2)
    h = SIDE / 2
    pts = [(cx + a * e1[0] + b * e2[0], cy + a * e1[1] + b * e2[1]) for a, b in [(-h, -h), (h, -h), (h, h), (-h, h)]]
    rows.append(dict(dataset="impress", sample_id=r["sample_id"], cx_um=round(cx, 1), cy_um=round(cy, 1),
                     side_um=SIDE, tilt_deg=round(np.degrees(np.arctan2(e1[1], e1[0])) % 90, 1),
                     n_roi_returned=r["n_roi_auto"],
                     **{f"x{i}": round(p[0], 1) for i, p in enumerate(pts)},
                     **{f"y{i}": round(p[1], 1) for i, p in enumerate(pts)}))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)
print("wrote", len(rows), "ROIs:", sum(r["dataset"] == "xenium" for r in rows), "BCxenium,",
      sum(r["dataset"] == "impress" for r in rows), "IMPRESS")
