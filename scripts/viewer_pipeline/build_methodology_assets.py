# -*- coding: utf-8 -*-
"""Build auditable figures, tables and paper-source assets for methodology.html.
All data processing, plotting and downloads run on the authorized server.
"""
from pathlib import Path
import csv, gzip, hashlib, io, json, shutil, datetime

import numpy as np
import pandas as pd
import requests
import tifffile
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy import ndimage as ndi
import scipy.io as sio
import anndata as ad
import scanpy as sc
import h5py

ROOT = Path('/mnt/storage/bzhang/morphgen')
OUT = ROOT / 'runs/drug_demo_preview/methodology'
OUT.mkdir(parents=True, exist_ok=True)
LOG = []
def log(msg):
    print(msg, flush=True)
    LOG.append(str(msg))
def savefig(fig, name):
    fig.savefig(OUT / name, dpi=170, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    log(f'figure {name}')
def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))
def copy_asset(src, dst):
    src = Path(src)
    if not src.exists():
        raise FileNotFoundError(src)
    shutil.copy2(src, OUT / dst)
    log(f'copy {src} -> {dst}')

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 12,
    'axes.labelsize': 10, 'axes.edgecolor': '#7a8b89', 'axes.linewidth': .7,
    'xtick.color': '#40524f', 'ytick.color': '#40524f',
    'axes.titlecolor': '#163d38', 'text.color': '#233936',
    'figure.facecolor': 'white', 'axes.facecolor': '#fbfdfc'
})
stats = {'schema': 'morphgen-methodology-assets-1.0',
         'generated_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'processing_host': 'bzhang@10.13.8.200', 'assets': {}}

# ── 01/02 LeGO raw volumes and project segmentation ─────────────────────────
lego_dir = ROOT / 'data/lego'
channels = []
for c in range(4):
    a = np.load(lego_dir / f'mda_lung2_L3_c{c}.npy').copy()
    sat = int(np.sum(a == 65535))
    a[a == 65535] = 0
    channels.append(a)
    stats['assets'][f'lego_c{c}'] = {
        'source_file': str(lego_dir / f'mda_lung2_L3_c{c}.npy'),
        'shape_zyx': list(a.shape), 'dtype': str(a.dtype),
        'voxel_um_zyx': [2.92, 32.93, 32.93],
        'saturated_voxels_zeroed_for_display': sat,
        'saturated_fraction': float(sat / a.size),
        'positive_percentiles': {str(q): float(v) for q, v in zip(
            [50, 90, 99, 99.5], np.percentile(a[a > 0], [50, 90, 99, 99.5]))}
    }
channel_meta = [
    ('c0 · tissue / autofluorescence', 'gray'),
    ('c1 · 488 nm metastases', 'YlGn'),
    ('c2 · 561 nm metastases', 'magma'),
    ('c3 · 638 nm vessel cast', 'cividis')
]
fig, axes = plt.subplots(2, 2, figsize=(11, 9))
for ax, a, (title, cmap) in zip(axes.flat, channels, channel_meta):
    mip = np.max(a, axis=0).T
    pos = mip[mip > 0]
    vmax = float(np.percentile(pos, 99.5)) if len(pos) else 1
    ax.imshow(mip, cmap=cmap, vmin=0, vmax=max(vmax, 1), origin='lower')
    ax.set_title(title)
    ax.set_xlabel('x (L3 voxel)'); ax.set_ylabel('y (L3 voxel)')
fig.suptitle('MDA_lung2 raw light-sheet channels · maximum-intensity projection', fontsize=15, y=1.01)
fig.text(.5, -.015, 'Only display preprocessing: uint16=65535 saturation set to 0; independent 99.5th-percentile intensity stretch. No denoising or registration.', ha='center', fontsize=9)
fig.tight_layout()
savefig(fig, 'lego_raw_channels_mip.png')

z = channels[0].shape[0] // 2
thr_lung = float(np.percentile(channels[0][channels[0] > 0], 42))
lung2d = channels[0][z] > thr_lung
lung2d = ndi.binary_closing(lung2d, structure=np.ones((5, 5)))
lung2d = ndi.binary_fill_holes(lung2d)
ves2d = channels[3][z] > 5970
fig, axes = plt.subplots(2, 2, figsize=(11, 10))
for row, (a, mask, title, cmap) in enumerate([
    (channels[0], lung2d, f'c0 tissue · z={z}', 'gray'),
    (channels[3], ves2d, f'c3 vessel cast · z={z}', 'cividis')
]):
    raw = a[z].T
    pos = raw[raw > 0]
    vmax = float(np.percentile(pos, 99.5)) if len(pos) else 1
    axes[row, 0].imshow(raw, cmap=cmap, vmin=0, vmax=max(vmax, 1), origin='lower')
    axes[row, 0].set_title(title + ' · raw optical section')
    axes[row, 1].imshow(raw, cmap='gray', vmin=0, vmax=max(vmax, 1), origin='lower')
    axes[row, 1].contour(mask.T.astype(float), levels=[.5], colors=['#e76f51'], linewidths=.7, origin='lower')
    axes[row, 1].set_title('Project segmentation threshold · orange contour')
    for ax in axes[row]:
        ax.set_xlabel('x'); ax.set_ylabel('y')
fig.suptitle('Raw optical sections → segmented structures (2D illustration of the 3D pipeline)', fontsize=14)
fig.tight_layout()
savefig(fig, 'lego_slice_segmentation.png')
stats['lego_segmentation'] = {'display_z_index': z, 'c0_positive_percentile_threshold': 42,
    'c0_threshold': thr_lung, 'c3_threshold': 5970,
    'note': '2D illustration only. Production lung mask uses 3D closing/filling/largest component; vessels use 3D marching cubes.'}
del channels

# ── 03 CODA raw H&E, registered semantic volume and holdout QC ──────────────
coda_dir = Path('/home/bzhang/Kludt/coda3d_run')
vol = sio.loadmat(coda_dir / 'lung_data/volume.mat', squeeze_me=True)['vol']
z = 74
he = tifffile.imread(coda_dir / f'1x/lungs_{z+1:03d}.tif')
labels = vol[:, :, z]
class_names = {1:'bronchioles', 2:'alveoli', 3:'vasculature', 4:'cancer', 5:'nonexpanded', 6:'background', 7:'stroma'}
colors = ['#000000', '#2a9d8f', '#e9c46a', '#e63946', '#9b5de5', '#adb5bd', '#f8f9fa', '#457b9d']
cmap = ListedColormap(colors)
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
axes[0].imshow(he)
axes[0].set_title(f'Original H&E · lungs_{z+1:03d}.tif · 1× export')
axes[1].imshow(labels, cmap=cmap, vmin=0, vmax=7, interpolation='nearest')
axes[1].set_title(f'Registered semantic volume · z={z} (z={z*10} µm)')
for ax in axes:
    ax.set_xticks([]); ax.set_yticks([])
handles = [plt.Rectangle((0,0),1,1,color=colors[k]) for k in range(1,8)]
fig.legend(handles, [f'{k}: {class_names[k]}' for k in range(1,8)], loc='lower center', ncol=7, frameon=False, fontsize=8)
fig.suptitle('CODA serial sections → registered class volume', fontsize=15)
fig.text(.5, .035, 'H&E and semantic volume are different exports of the same section; side-by-side, not a pixel-level overlay.', ha='center', fontsize=9)
fig.tight_layout(rect=[0,.07,1,.96])
savefig(fig, 'coda_raw_he_and_registered_labels.png')
class_stats = list(csv.DictReader((coda_dir / 'lung_data/class_stats.csv').open()))
for r in class_stats:
    r['class'] = int(r['class']); r['voxels'] = int(r['voxels']); r['volume_mm3'] = float(r['volume_mm3'])
tissue_stats = [r for r in class_stats if r['name'] != 'background']
fig, ax = plt.subplots(figsize=(9, 4.8))
ax.bar([r['name'] for r in tissue_stats], [r['volume_mm3'] for r in tissue_stats], color=[colors[r['class']] for r in tissue_stats])
ax.set_ylabel('Volume (mm³)'); ax.set_title('CODA registered 150-section volume · measured class statistics')
ax.tick_params(axis='x', rotation=25)
ax.spines[['top','right']].set_visible(False)
for i, r in enumerate(tissue_stats):
    ax.text(i, r['volume_mm3'], f"{r['volume_mm3']:.4f}", ha='center', va='bottom', fontsize=8)
fig.tight_layout()
savefig(fig, 'coda_class_volume_stats.png')
stats['coda'] = {'source_directory': str(coda_dir), 'n_sections': int(vol.shape[2]),
    'registered_volume_shape_yxz': list(vol.shape), 'voxel_um_yxz': [4,4,10],
    'example_slice_zero_based': z, 'class_statistics': tissue_stats}
del vol

coda_qc = read_json(coda_dir / 'web_export/coda_stats.json')
results = coda_qc['interpolation_validation']['results']
spacings = sorted({r['spacing_um'] for r in results})
qc_classes = ['bronchioles','alveoli','vasculature','cancer','nonexpanded','stroma']
fig, ax = plt.subplots(figsize=(9.5, 5.3))
for name in qc_classes:
    means = [np.mean([r['dice'][name] for r in results if r['spacing_um']==s]) for s in spacings]
    stds = [np.std([r['dice'][name] for r in results if r['spacing_um']==s]) for s in spacings]
    ax.errorbar(spacings, means, yerr=stds, marker='o', capsize=3, label=name)
ax.set_xlabel('Held-out spacing (µm)'); ax.set_ylabel('Dice (mean ± SD across z=40/80/120)')
ax.set_title('CODA held-out slice interpolation · failure boundary, not ground-truth replacement')
ax.set_xticks(spacings); ax.set_ylim(-.03, .88); ax.grid(alpha=.2)
ax.legend(ncol=3, fontsize=8); ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
savefig(fig, 'coda_holdout_dice.png')
stats['coda']['interpolation_validation'] = coda_qc['interpolation_validation']
stats['coda']['architecture_stats'] = {k:v for k,v in coda_qc['architecture_stats'].items() if k != 'alveoli_density'}
stats['coda']['alveoli_density'] = {k:v for k,v in coda_qc['architecture_stats']['alveoli_density'].items() if k != 'z_profile'}

# ── 04 Route A: real 2D patch, learned conditions, synthetic outputs ─────────
slide = 'TCGA-05-4244-01Z-00-DX1.d4ff32cd-38cf-40ea-8213-45c2b100ac01'
patch_path = ROOT / 'data/patches' / slide / '10240_12800.jpg'
condition_path = ROOT / 'data/conditions_hn' / f'{slide}__10240_12800.npz'
patch = Image.open(patch_path).convert('RGB')
with np.load(condition_path) as cond:
    density = cond['density'].copy(); types = cond['types'].copy()
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4))
axes[0].imshow(patch); axes[0].set_title('Measured 2D TCGA-LUAD patch\n(condition input, not a 3D seed)')
im = axes[1].imshow(density, cmap='viridis'); axes[1].set_title('HoverNet nuclear density · 64×64')
fig.colorbar(im, ax=axes[1], fraction=.046)
axes[2].bar(['tumor','epithelial','inflammatory','connective','necrotic'], types, color=['#dc2626','#2563eb','#16a34a','#eab308','#9333ea'])
axes[2].set_title('Five-type probability fractions'); axes[2].tick_params(axis='x', rotation=45)
for ax in axes[:2]: ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout()
savefig(fig, 'routeA_real_patch_and_conditions.png')
for src_name, dst in [('zstack_xy.png','routeA_generated_he.png'), ('volume3d_cells_qc_z64.png','routeA_synthetic_cells.png'),
                      ('mesh_qc.png','routeA_ducts.png'), ('mesh_tree_qc.png','routeA_procedural_vessels.png'),
                      ('val_xy.png','routeA_val_xy.png'), ('val_xz.png','routeA_val_xz.png'), ('val_yz.png','routeA_val_yz.png')]:
    copy_asset(ROOT / 'docs/figures' / src_name, dst)
validation = read_json(ROOT / 'runs/zstack_hn/validate_hn.json/report.json')
cells = read_json(ROOT / 'docs/data/cells3d.json')
cells_lobe = read_json(ROOT / 'docs/data/cells3d_lobe.json')
stats['routeA'] = {
    'real_patch_source': str(patch_path), 'condition_source': str(condition_path),
    'n_condition_patches_from_training_log': 12808,
    'generated_zstack': {'n_slices':128, 'xy_pixels':[256,256], 'nominal_xy_um_per_pixel':1, 'nominal_z_um':2, 'label':'synthetic'},
    'validation_report': validation,
    'synthetic_objects_before_clipping': {'n':cells['n'], 'labels':cells['labels'], 'counts':cells['counts']},
    'synthetic_objects_after_lobe_clipping': {'n':cells_lobe['n'], 'labels':cells_lobe['labels'], 'counts':cells_lobe['counts'],
        'z_final_loss':cells_lobe['z_final_loss'], 'registration_validated':False},
    'honesty': 'The 128-section H&E, cells, ducts and procedural vessel tree are synthetic. The real TCGA patch supplies 2D conditions; PanNuke supplies HoverNet training, not a real 3D seed.'
}

# ── 05 Visium raw H&E and measured spot-level expression ────────────────────
spatial_dir = Path('/home/bzhang/Kludt/spatial_dyn')
visium_meta = {}
for tag, prefix, h5name in [
    ('S5','GSM9065344_S5','GSM9065344_processed_spatial_1_GEO.h5ad'),
    ('S7','GSM9065345_S7','GSM9065345_processed_spatial_2_GEO.h5ad')]:
    a = ad.read_h5ad(spatial_dir / h5name)
    with gzip.open(spatial_dir / f'{prefix}_tissue_hires_image_{tag}.png.gz', 'rb') as f:
        image = Image.open(io.BytesIO(f.read())).convert('RGB')
    with gzip.open(spatial_dir / f'{prefix}_scalefactors_{tag}_json.json.gz', 'rt') as f:
        scale_meta = json.load(f)
    scale = scale_meta['tissue_hires_scalef']
    spatial_key = 'spatial' if 'spatial' in a.obsm else 'X_spatial'
    xy = np.asarray(a.obsm[spatial_key], dtype=float)
    raw10x_path = spatial_dir / f'{prefix}_filtered_feature_bc_matrix_{tag}.h5'
    raw10x = sc.read_10x_h5(raw10x_path)
    raw10x.var_names_make_unique()
    raw10x = raw10x[a.obs_names, :]
    gene_name = 'GRCh38_MKI67' if 'GRCh38_MKI67' in raw10x.var_names else 'MKI67'
    gene_idx = list(raw10x.var_names).index(gene_name)
    col = raw10x.X[:, gene_idx]
    if hasattr(col, 'toarray'): col = col.toarray()
    raw_gene = np.asarray(col).reshape(-1)
    totals = np.asarray(raw10x.X.sum(axis=1)).reshape(-1)
    totals[totals == 0] = 1
    gene_score = np.log1p(raw_gene / totals * 1e4)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.8))
    axes[0].imshow(image); axes[0].set_title(f'{tag} · original Visium H&E (hires export)')
    axes[1].imshow(image, alpha=.36)
    spot_plot = axes[1].scatter(xy[:,0]*scale, xy[:,1]*scale, c=gene_score, s=12, cmap='viridis', edgecolors='none')
    axes[1].set_title(f'{tag} · measured MKI67 spots · log1p(CPM10k)')
    fig.colorbar(spot_plot, ax=axes[1], fraction=.035, pad=.02)
    for ax in axes: ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f'GSE300613 {tag}: {a.n_obs} spots × {a.n_vars} genes', fontsize=14)
    fig.tight_layout()
    savefig(fig, f'visium_{tag}_raw_and_MKI67.png')
    visium_meta[tag] = {'source_h5ad':str(spatial_dir/h5name), 'source_raw_10x_h5':str(raw10x_path),
        'n_spots':int(a.n_obs), 'n_genes':int(a.n_vars), 'MKI67_raw_UMI_sum':float(raw_gene.sum()),
        'hires_scale_factor':float(scale), 'MKI67_log1p_CPM10k':{k:float(v) for k,v in zip(
            ['min','median','p90','max'], [gene_score.min(),np.median(gene_score),np.percentile(gene_score,90),gene_score.max()])},
        'coordinate_note':'Raw Visium section coordinates only. It is not registered to MDA_lung2.'}
    del a
stats['visium'] = visium_meta
stats['visium_module_summary'] = read_json(ROOT / 'runs/hybrid_web/dynamics/molecular_summary.json')
copy_asset(ROOT / 'runs/drug_demo_preview/acceptance_atlas_spatial/spatial_S5_MKI67.png', 'viewer_spatial_overlay.png')

# ── 06 scRNA UMAP and original sparse matrix excerpt ────────────────────────
scrna_dir = ROOT / 'runs/hybrid_web/dynamics/scrna'
scdata = read_json(scrna_dir / 'scrna_cells.json')
scsummary = read_json(scrna_dir / 'scrna_summary.json')
umap = np.asarray(scdata['umap'], dtype=float)
rng = np.random.default_rng(20261211)
sel = np.sort(rng.choice(len(umap), min(24000,len(umap)), replace=False))
fig, axes = plt.subplots(1, 2, figsize=(13, 5.8))
tissues = scdata['tissues']; tissue_colors = ['#2a9d8f','#e76f51','#6c5ce7','#e9c46a']
for i, t in enumerate(tissues):
    ids = sel[np.asarray(scdata['tissue_id'])[sel] == i]
    axes[0].scatter(umap[ids,0], umap[ids,1], s=1.4, alpha=.48, color=tissue_colors[i%len(tissue_colors)], label=t, rasterized=True)
axes[0].set_title('UMAP · tissue of origin')
states = scdata['states']; state_colors = ['#287271','#e63946','#8e6c8a','#e9c46a','#457b9d','#f4a261','#6c5ce7']
for i, s in enumerate(states):
    ids = sel[np.asarray(scdata['state_id'])[sel] == i]
    axes[1].scatter(umap[ids,0], umap[ids,1], s=1.4, alpha=.48, color=state_colors[i%len(state_colors)], label=s, rasterized=True)
axes[1].set_title('UMAP · dominant module in Leiden cluster')
for ax in axes:
    ax.set_xlabel('UMAP 1'); ax.set_ylabel('UMAP 2'); ax.set_xticks([]); ax.set_yticks([])
    ax.legend(markerscale=5, fontsize=7, frameon=False, loc='best')
fig.suptitle(f'GSE299393 · 60,000-cell stratified viewer export from {scsummary["n_cells"]:,} cells', fontsize=14)
fig.tight_layout()
savefig(fig, 'scrna_umap_tissue_and_state.png')
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
tcount = scsummary['tissue_counts']
axes[0].bar(tcount.keys(), tcount.values(), color=tissue_colors[:len(tcount)])
axes[0].set_title('Full matrix · cells by tissue'); axes[0].set_ylabel('Cells')
clusters = scsummary['tumor_state_counts_subsample']
axes[1].barh(list(clusters.keys())[::-1], list(clusters.values())[::-1], color='#2a6f6a')
axes[1].set_title('60k export · 13 Leiden clusters'); axes[1].set_xlabel('Cells')
for ax in axes: ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
savefig(fig, 'scrna_cell_and_cluster_counts.png')

h5path = spatial_dir / 'GSE299393_processed_scRNA_GEO.h5ad'
with h5py.File(h5path, 'r') as h5:
    var = h5['var']
    key = '_index' if '_index' in var else ('index' if 'index' in var else list(var.keys())[0])
    genes_raw = [x.decode() if isinstance(x,bytes) else str(x) for x in var[key][:12]]
    X = h5['X']
    mat = np.zeros((6,12), dtype=float)
    if isinstance(X, h5py.Group):
        indptr = X['indptr'][:7]
        for r in range(6):
            lo, hi = int(indptr[r]), int(indptr[r+1])
            idx = X['indices'][lo:hi]; vals = X['data'][lo:hi]
            for j,v in zip(idx,vals):
                if j < 12: mat[r,j] = float(v)
    else:
        mat = np.asarray(X[:6,:12], dtype=float)
stats['scrna'] = {'source_h5ad':str(h5path), 'n_cells':scsummary['n_cells'], 'n_genes':scsummary['n_genes'],
    'tissue_counts':tcount, 'n_leiden_clusters':len(clusters), 'n_viewer_cells':scdata['n_cells_exported'],
    'n_gene_panel':len(scdata['genes']), 'raw_sparse_excerpt':{'columns':genes_raw,
    'rows':[f'cell_{i}' for i in range(6)], 'values':mat.tolist(), 'unit':'source matrix stored values'},
    'alignment_note':scsummary['alignment_note'], 'data_gaps':scsummary['data_gaps']}
copy_asset(ROOT / 'runs/drug_demo_preview/acceptance_atlas_spatial/lung_overview.png', 'viewer_lung_overview.png')
copy_asset(ROOT / 'runs/drug_demo_preview/acceptance_atlas_spatial/airway.png', 'viewer_airway.png')

# ── 07 Exploratory PK curves and accepted viewer keyframes ──────────────────
drug_model = read_json(ROOT / 'runs/hybrid_web/dynamics/drug_model2.json')
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharex=True)
for ax, (drug_key, label) in zip(axes, [('doxorubicin','Doxorubicin'),('paclitaxel','Paclitaxel')]):
    drug = drug_model['drugs'][drug_key]; pk = drug['pk']
    dt=.25; ts=np.arange(0,168+dt,dt); cts=[]
    ka=pk['ka_per_h']; k10=np.log(2)/pk['t_half_beta_h']; kalpha=np.log(2)/pk['t_half_alpha_h']
    for t in ts:
        cp = pk['cmax_um_plasma']*(1-np.exp(-ka*t))*(pk['alpha_fraction']*np.exp(-kalpha*t)+(1-pk['alpha_fraction'])*np.exp(-k10*t))
        prev = cts[-1] if cts else 0
        cts.append(max(0, prev+dt*(pk['tumor_uptake']['k_in_per_h']*cp-pk['tumor_uptake']['k_out_per_h']*prev)))
        if t == 0: cps=[cp]
        else: cps.append(cp)
    ax.plot(ts,cps,label='plasma Cp',color='#e76f51'); ax.plot(ts,cts,label='tumor Ct (exploratory)',color='#287271')
    ax.set_title(f'{label} · reference dose {drug["dose_mgkg"]} mg/kg')
    ax.set_xlabel('Time (h)'); ax.set_ylabel('Concentration (µM)'); ax.grid(alpha=.2); ax.legend(frameon=False)
    ax.spines[['top','right']].set_visible(False)
fig.suptitle('Literature-parameter PK · not measured in MDA_lung2; not a treatment recommendation', fontsize=13)
fig.tight_layout()
savefig(fig, 'drug_exploratory_pk_curves.png')
stats['drug_model'] = {'source':'runs/hybrid_web/dynamics/drug_model2.json',
    'honesty':drug_model['meta']['honesty'], 'data_gaps_for_real_calibration':drug_model['data_gaps_for_real_calibration'],
    'reference_doses':{k:v['dose_mgkg'] for k,v in drug_model['drugs'].items()}}
for src,dst in [('frame_0s.png','drug_frame_0s.png'),('frame_2s.png','drug_frame_2s.png'),
                ('frame_4s.png','drug_frame_4s.png'),('frame_6s.png','drug_frame_6s.png'),
                ('response_panel_10s.png','drug_response_panel.png'),('data_mode_4s.png','drug_data_mode.png')]:
    copy_asset(ROOT / 'runs/drug_demo_preview/acceptance' / src, dst)

# ── 08 LINCS raw signatures, coefficient distribution and heatmap ────────────
vc = read_json(ROOT / 'runs/hybrid_web/dynamics/virtual_cell_signatures.json')
raw_dir = ROOT / 'data/virtual_cell/raw'
series = {}
for key in ['doxorubicin','paclitaxel','gemcitabine']:
    frame = pd.read_csv(raw_dir / f'{key}_MDAMB231_24h_0.74uM.tsv', sep='\t')
    series[key] = frame.set_index('symbol')['CD-coefficient'].astype(float)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
for key, color in [('doxorubicin','#e76f51'),('paclitaxel','#287271'),('gemcitabine','#6c5ce7')]:
    vals = series[key].to_numpy()
    axes[0].hist(vals, bins=100, range=(-.12,.12), histtype='step', linewidth=1.5, density=True, label=key, color=color)
    absvals = np.sort(np.abs(vals)); ecdf = np.arange(1,len(absvals)+1)/len(absvals)
    axes[1].plot(absvals,ecdf,label=key,color=color)
axes[0].set_xlim(-.12,.12); axes[0].set_xlabel('CD-coefficient (display range only)')
axes[0].set_ylabel('Density'); axes[0].set_title('Full 12,327-gene signatures · histogram')
axes[1].set_xscale('log'); axes[1].set_xlabel('|CD-coefficient|'); axes[1].set_ylabel('Empirical CDF')
axes[1].set_title('Absolute coefficient distribution · no clipping')
for ax in axes: ax.grid(alpha=.18); ax.legend(frameon=False); ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
savefig(fig, 'lincs_cd_coefficient_distributions.png')
heat = np.array([[g['normalized_effect'] for g in s['genes']] for s in vc['signatures']]).T
gene_labels = [g['gene'] for g in vc['signatures'][0]['genes']]
fig, ax = plt.subplots(figsize=(7.2, 10.5))
im = ax.imshow(heat, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
ax.set_xticks(range(3), ['Doxorubicin','Paclitaxel','Gemcitabine'])
ax.set_yticks(range(len(gene_labels)), gene_labels, fontsize=8)
ax.set_title('Displayed 33 functional genes · clipped CD / common scale')
fig.colorbar(im, ax=ax, fraction=.035, label='Normalized effect (not log₂FC)')
fig.tight_layout()
savefig(fig, 'lincs_33_gene_heatmap.png')
stats['virtual_cell'] = {'meta':vc['meta'], 'signatures':[{k:s[k] for k in [
    'id','drug_key','drug_name','cell_line','treatment_hours','concentration','concentration_unit','plate','pkpd_linked','response','source']} for s in vc['signatures']],
    'raw_excerpt_doxorubicin':pd.read_csv(raw_dir/'doxorubicin_MDAMB231_24h_0.74uM.tsv',sep='\t').head(8).to_dict('records')}
copy_asset(ROOT / 'runs/drug_demo_preview/acceptance_virtual_cell/virtual_cell_doxorubicin.png', 'viewer_virtual_cell.png')

# ── 09 Geometry/warp manifest and references/unchanged paper figures ─────────
stats['hybrid_manifest'] = read_json(ROOT / 'runs/hybrid_web/manifest.json')
stats['warp_affine'] = read_json(ROOT / 'runs/hybrid_web/warp_affine.json')
inspection = read_json(ROOT / 'runs/methodology_source_inspection.json')
selection = {
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC12595114/': {
        'short':'LeGO-3D', 'license':'CC BY 4.0', 'figures':{'Fig1':'lego_paper_fig1.jpg','Fig2':'lego_paper_fig2.jpg'},
        'citation':'Lewis et al. LeGO-3D: 3D imaging of lung metastases and vascularisation using light sheet fluorescence microscopy (2025). DOI: 10.1038/s44303-025-00111-0.'},
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC10500590/': {
        'short':'CODA', 'license':'PMC author manuscript; original figure rights remain with authors/publisher; unchanged scholarly source display, not CC0',
        'figures':{'F1':'coda_paper_fig1.jpg','F3':'coda_paper_fig3.jpg'},
        'citation':'Kiemen et al. CODA: quantitative 3D reconstruction of large tissues at cellular resolution. Nature Methods (2022). DOI: 10.1038/s41592-022-01650-9.'},
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC12498099/': {
        'short':'AAnet', 'license':'CC BY-NC-ND 4.0; unchanged, attributed, noncommercial display',
        'figures':{'fig1':'aanet_paper_fig1.jpg','fig4':'aanet_paper_fig4.jpg','fig5':'aanet_paper_fig5.jpg'},
        'citation':'Venkat et al. AAnet Resolves a Continuum of Spatially Localized Cell States to Unveil Intratumoral Heterogeneity. Cancer Discovery (2025). DOI: 10.1158/2159-8290.CD-24-0684.'},
    'https://pmc.ncbi.nlm.nih.gov/articles/PMC9252724/': {
        'short':'SigCom LINCS', 'license':'CC BY-NC 4.0; attributed, noncommercial display',
        'figures':{'F3':'sigcom_paper_fig3.jpg'},
        'citation':'Evangelista et al. SigCom LINCS: data and metadata search engine for a million gene expression signatures. Nucleic Acids Research (2022). DOI: 10.1093/nar/gkac328.'}
}
credits = []
for article in inspection['articles']:
    if article['url'] not in selection: continue
    selmeta = selection[article['url']]
    byid = {f['id']:f for f in article['figures']}
    for fid, filename in selmeta['figures'].items():
        figmeta = byid[fid]
        url = figmeta['image_src']
        r = requests.get(url, timeout=90, headers={'User-Agent':'MorphGen-methodology/1.0 research documentation'})
        r.raise_for_status()
        path = OUT / filename
        path.write_bytes(r.content)
        with Image.open(path) as im: size = list(im.size)
        caption = figmeta['caption'].replace('Open in a new tab','').strip()
        credits.append({'file':filename,'article':selmeta['short'],'citation':selmeta['citation'],
            'article_url':article['url'],'figure_id':fid,'image_url':url,'caption':caption,
            'license':selmeta['license'],'display':'unchanged original figure; browser scaling only',
            'pixel_size':size,'sha256':hashlib.sha256(r.content).hexdigest()})
        log(f'paper figure {filename} {size}')
(OUT/'credits.json').write_text(json.dumps(credits,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'methodology_stats.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'build_log.json').write_text(json.dumps({'host':'bzhang@10.13.8.200','log':LOG,'n_assets':len(list(OUT.iterdir()))},ensure_ascii=False,indent=2),encoding='utf-8')
log(f'DONE {OUT} assets={len(list(OUT.iterdir()))}')
print(json.dumps({'output':str(OUT),'asset_count':len(list(OUT.iterdir())),'stats_file':str(OUT/'methodology_stats.json'),'credits_file':str(OUT/'credits.json')},indent=2))
