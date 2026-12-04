"""Stage 1: extract tissue patches from TCGA SVS whole-slide images.

Output layout:
    {patch_dir}/{slide_id}/{x}_{y}.jpg
    {patch_dir}/metadata.csv   (slide, x, y, mpp, tissue_frac)
"""
import argparse
import csv
import os
from multiprocessing import Pool

import cv2
import numpy as np
import openslide
from skimage.filters import threshold_otsu


def tissue_mask(slide, thumb_max=2048):
    """Otsu-based tissue mask on a downsampled thumbnail."""
    level = slide.level_count - 1
    for lv in range(slide.level_count):
        if slide.level_dimensions[lv][0] <= thumb_max:
            level = lv
            break
    thumb = np.array(slide.read_region((0, 0), level, slide.level_dimensions[lv]).convert("RGB"))
    gray = cv2.cvtColor(thumb, cv2.COLOR_RGB2GRAY)
    # background of SVS is white; tissue is darker / saturated
    thr = threshold_otsu(gray)
    mask = (gray < thr).astype(np.uint8)
    mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((5, 5), np.uint8))
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, np.ones((15, 15), np.uint8))
    scale = slide.dimensions[0] / mask.shape[1]
    return mask, scale


def patch_quality(rgb):
    """Reject blurry / pen-mark / low-contrast patches. Returns tissue-ish score."""
    hsv = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)
    sat = hsv[..., 1].astype(np.float32) / 255.0
    val = hsv[..., 2].astype(np.float32) / 255.0
    tissue = ((sat > 0.12) & (val < 0.92)).mean()
    if cv2.Laplacian(cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY), cv2.CV_32F).var() < 20:
        return 0.0  # blurry
    return float(tissue)


def find_level_for_mpp(slide, target_mpp):
    try:
        mpp0 = float(slide.properties.get(openslide.PROPERTY_NAME_MPP_X, 0.25))
    except (TypeError, ValueError):
        mpp0 = 0.25
    best_lv, best_diff = 0, 1e9
    for lv in range(slide.level_count):
        mpp_lv = mpp0 * slide.level_downsamples[lv]
        if abs(mpp_lv - target_mpp) < best_diff:
            best_diff, best_lv = abs(mpp_lv - target_mpp), lv
    return best_lv, mpp0 * slide.level_downsamples[best_lv]


def process_slide(args):
    svs_path, out_root, cfg = args
    slide_id = os.path.splitext(os.path.basename(svs_path))[0]
    out_dir = os.path.join(out_root, slide_id)
    if os.path.isdir(out_dir) and len(os.listdir(out_dir)) >= cfg["max_patches_per_slide"]:
        return []  # already done
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    try:
        slide = openslide.OpenSlide(svs_path)
    except Exception as e:
        print(f"[skip] {slide_id}: {e}", flush=True)
        return rows
    mask, scale = tissue_mask(slide)
    lv, mpp = find_level_for_mpp(slide, cfg["target_mpp"])
    ps = cfg["patch_size"]
    ds = slide.level_downsamples[lv]
    step0 = int(ps * ds)  # step in level-0 coords (non-overlapping)

    rng = np.random.default_rng(abs(hash(slide_id)) % (2**32))
    cand = []
    H0, W0 = slide.dimensions[1], slide.dimensions[0]
    for y in range(0, H0 - step0, step0):
        for x in range(0, W0 - step0, step0):
            mx, my = int(x / scale), int(y / scale)
            mw = max(1, int(step0 / scale))
            if my + mw > mask.shape[0] or mx + mw > mask.shape[1]:
                continue
            if mask[my:my + mw, mx:mx + mw].mean() > cfg["tissue_thresh"]:
                cand.append((x, y))
    rng.shuffle(cand)

    kept = 0
    for x, y in cand:
        if kept >= cfg["max_patches_per_slide"]:
            break
        region = slide.read_region((x, y), lv, (ps, ps)).convert("RGB")
        rgb = np.array(region)
        q = patch_quality(rgb)
        if q < cfg["tissue_thresh"] * 0.8:
            continue
        cv2.imwrite(os.path.join(out_dir, f"{x}_{y}.jpg"),
                    cv2.cvtColor(rgb, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 92])
        rows.append((slide_id, x, y, round(mpp, 4), round(q, 3)))
        kept += 1
    slide.close()
    print(f"[done] {slide_id}: {kept} patches", flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    from morphgen.utils import load_cfg
    cfg = load_cfg(args.config)["data"]

    svs = []
    for root, _, files in os.walk(cfg["svs_dir"]):
        svs += [os.path.join(root, f) for f in files if f.lower().endswith((".svs", ".tif", ".tiff"))]
    svs.sort()
    print(f"found {len(svs)} slides", flush=True)

    os.makedirs(cfg["patch_dir"], exist_ok=True)
    meta_path = os.path.join(cfg["patch_dir"], "metadata.csv")
    with Pool(cfg["workers"]) as pool, open(meta_path, "a", newline="") as f:
        writer = csv.writer(f)
        if os.path.getsize(meta_path) == 0 if os.path.exists(meta_path) else True:
            writer.writerow(["slide", "x", "y", "mpp", "tissue_frac"])
        for rows in pool.imap_unordered(process_slide, [(p, cfg["patch_dir"], cfg) for p in svs]):
            writer.writerows(rows)
            f.flush()
    print("EXTRACTION_DONE", flush=True)


if __name__ == "__main__":
    main()
