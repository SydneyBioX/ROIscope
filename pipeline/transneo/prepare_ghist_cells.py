# Convert GHIST+ output (results_1_to_5/Eugenie/<donor>_<slide>/cells.npz) into ROIscope inputs for the
# 78 HER2+ TransNEO slides. Reads the copied folder only; never touches the shared drive.
# Per slide, writes transneo/ghist/cells/<slide_id>/:
#   cells.csv.gz  cell_id, x_um, y_um (aligned 0.2125 um/px frame), x_l0, y_l0 (level-0 SVS px), cell_type, ct_conf
#   expr_p.bin / expr_i.bin / expr_x.bin + genes.txt: the 397 IMPRESS-panel genes x cells as a CSC matrix
#     (float64 col pointers, uint16 0-based gene indices, float32 GHIST+ scaled expression)
# Usage: python3 prepare_ghist_cells.py [slide_id ...]
import csv, gzip, json, os, sys
import numpy as np

ROOT = os.path.abspath(os.environ.get('ROISCOPE_DATA', os.path.join(os.path.dirname(__file__), '..', '..', '..')))
SRC = os.path.join(ROOT, 'results_1_to_5', 'Eugenie')
OUT = os.path.join(ROOT, 'transneo', 'ghist', 'cells')
panel = [l.strip() for l in open(os.path.join(ROOT, 'transneo', 'for_andrew', 'impress_gene_panel_397.txt')) if l.strip()]
her2 = {r['Slide.ID'] for r in csv.DictReader(open(os.path.join(ROOT, 'transneo', 'clinical', 'her2pos_slides_with_pcr.csv')))}
folders = {d.split('_')[1]: d for d in os.listdir(SRC) if '_' in d}
ids = sorted(set(folders) & her2) if len(sys.argv) < 2 else sys.argv[1:]

for sid in ids:
    src = os.path.join(SRC, folders[sid]); out = os.path.join(OUT, sid)
    if os.path.exists(os.path.join(out, 'done')):
        print(sid, 'already prepared'); continue
    os.makedirs(out, exist_ok=True)
    summ = json.load(open(os.path.join(src, 'SUMMARY.json')))
    prep = json.load(open(os.path.join(src, 'prep.json')))
    target_mpp = prep['target_mpp']
    assert abs(prep['mpp_xy'][0] / summ['scale_xy'][0] - target_mpp) < 1e-4
    z = np.load(os.path.join(src, 'cells.npz'))
    genes = z['genes'].tolist(); classes = z['ct_classes'].tolist()
    x = z['x_px'].astype(np.float64); y = z['y_px'].astype(np.float64)
    l, t = summ['crop_level0_ltwh'][:2]; sx, sy = summ['scale_xy']
    ct = np.array(classes)[z['ct_pred_idx']]
    with gzip.open(os.path.join(out, 'cells.csv.gz'), 'wt', newline='') as f:
        w = csv.writer(f); w.writerow(['cell_id', 'x_um', 'y_um', 'x_l0', 'y_l0', 'cell_type', 'ct_conf'])
        for row in zip(z['cell_ids'], np.round(x * target_mpp, 2), np.round(y * target_mpp, 2),
                       np.round(l + x / sx, 1), np.round(t + y / sy, 1), ct, np.round(z['ct_conf'].astype(np.float32), 3)):
            w.writerow(row)
    # CSR cells x genes == CSC genes x cells; keep the 397 panel genes, in panel order
    gidx = np.array([genes.index(g) for g in panel])
    remap = np.full(len(genes), -1, np.int32); remap[gidx] = np.arange(len(panel), dtype=np.int32)
    ind = remap[z['expr_scaled_indices'].astype(np.int64)]; keep = ind >= 0
    indptr = z['expr_scaled_indptr']
    cum = np.concatenate([[0], np.cumsum(keep)])
    p = cum[indptr].astype(np.int64)
    i = ind[keep].astype(np.uint16); xv = z['expr_scaled_data'][keep].astype(np.float32)
    # within each cell, indices must be sorted for a valid CSC matrix
    order = np.lexsort((i, np.repeat(np.arange(len(indptr) - 1), np.diff(p))))
    i, xv = i[order], xv[order]
    p.astype(np.float64).tofile(os.path.join(out, 'expr_p.bin')); i.tofile(os.path.join(out, 'expr_i.bin')); xv.tofile(os.path.join(out, 'expr_x.bin'))
    open(os.path.join(out, 'genes.txt'), 'w').write('\n'.join(panel) + '\n')
    json.dump({'slide_id': sid, 'folder': folders[sid], 'n_cells': int(len(x)), 'n_genes': len(panel),
               'um_per_px': target_mpp, 'svs_mpp': prep['mpp_xy'][0], 'classes': classes},
              open(os.path.join(out, 'meta.json'), 'w'), indent=1)
    open(os.path.join(out, 'done'), 'w').write('ok\n')
    print(sid, len(x), 'cells', int(keep.sum()), 'nonzeros (397 genes)', flush=True)
