from __future__ import annotations

import hashlib
import json
import os
import platform
import zipfile
from pathlib import Path

os.environ.setdefault("HF_ENDPOINT", "https://hf-mirror.com")
os.environ.setdefault("HF_HOME", "/mnt/storage/bzhang/data/brain/huggingface")
os.environ.setdefault("MNE_DATA_DIR", "/mnt/storage/bzhang/data/brain/mne")
os.environ.setdefault("MNE_DATASETS_FSAVERAGE_PATH", "/mnt/storage/bzhang/data/brain/MNE-fsaverage-data")
os.environ.setdefault("MNE_DONTWRITE_HOME", "true")

import fast_simplification
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mne
import mne_bids
import nemar
import nibabel as nib
import numpy as np
import pandas as pd
import requests
import torch
from scipy.spatial import cKDTree
from sklearn.decomposition import PCA
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import LeaveOneGroupOut, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from universal_brain import load_encoder, load_processor

ROOT = Path("/mnt/storage/bzhang/data/brain/merk2022")
DATA_ROOT = Path("/mnt/storage/bzhang/data/brain")
SUBJECTS_DIR = DATA_ROOT / "MNE-fsaverage-data"
OUT = Path("/mnt/storage/bzhang/morphgen-brain/docs/viewer/data/brain")
LOG_DIR = Path("/mnt/storage/bzhang/morphgen-brain/logs")
OUT.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)
SIZE = "tiny"
MODEL_ID = "facebook/universal-brain-tiny"
MODEL_REVISION = "ac2d45b0aa5da5dd93c96b5ae90b2204d1b9a769"
FSAVERAGE_URL = "https://github.com/mne-tools/mne-data/releases/download/fsaverage-1.1/fsaverage-root.zip"
FSAVERAGE_SHA256 = "17b579e5102c75ce1b8b6a1194abdee9ee75aea5bcac33ad77acf3d77b232c16"
BANDS = {
    "theta": (4, 8),
    "alpha": (8, 12),
    "low_beta": (13, 20),
    "high_beta": (20, 35),
    "low_gamma": (60, 80),
    "high_gamma": (90, 200),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def write_array(path: Path, array: np.ndarray, append: bool = False) -> None:
    with path.open("ab" if append else "wb") as f:
        f.write(np.ascontiguousarray(array).tobytes())


def prepare_fsaverage() -> Path:
    """Install the verified MNE root archive without the unused 238 MB BEM add-on."""
    fs_dir = SUBJECTS_DIR / "fsaverage"
    required = [
        fs_dir / "mri/aparc+aseg.mgz",
        fs_dir / "surf/lh.pial", fs_dir / "surf/rh.pial",
        fs_dir / "label/lh.aparc.annot", fs_dir / "label/rh.aparc.annot",
    ]
    if not all(path.exists() for path in required):
        SUBJECTS_DIR.mkdir(parents=True, exist_ok=True)
        archive = DATA_ROOT / "fsaverage-root.zip"
        if not archive.exists() or sha256(archive) != FSAVERAGE_SHA256:
            temporary = archive.with_suffix(".zip.part")
            temporary.unlink(missing_ok=True)
            print(f"Downloading verified MNE fsaverage root archive from {FSAVERAGE_URL}", flush=True)
            with requests.get(FSAVERAGE_URL, stream=True, timeout=(30, 120)) as response:
                response.raise_for_status()
                downloaded = 0
                with temporary.open("wb") as f:
                    for chunk in response.iter_content(1024 * 1024):
                        if chunk:
                            f.write(chunk)
                            downloaded += len(chunk)
                            if downloaded % (16 * 1024 * 1024) < 1024 * 1024:
                                print(f"fsaverage {downloaded / 1024**2:.0f} MiB", flush=True)
            if sha256(temporary) != FSAVERAGE_SHA256:
                raise RuntimeError("Downloaded fsaverage root archive failed the release SHA-256 check")
            temporary.replace(archive)
        with zipfile.ZipFile(archive) as zf:
            zf.extractall(SUBJECTS_DIR)
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise RuntimeError(f"Verified fsaverage archive is missing required files: {missing}")

    # The encoder needs only aparc+aseg.mgz. Return this verified local root rather
    # than letting MNE fetch its separate BEM package from the unreachable OSF mirror.
    def local_fetch_fsaverage(subjects_dir=None, *, verbose=None):
        if subjects_dir is not None and Path(subjects_dir).resolve() != SUBJECTS_DIR.resolve():
            raise ValueError("This pinned build only provides the verified SUBJECTS_DIR")
        return fs_dir

    mne.datasets.fetch_fsaverage = local_fetch_fsaverage
    return fs_dir


def score_summary(scores: np.ndarray) -> dict:
    return {
        "mean": float(scores.mean()),
        "std_population": float(scores.std()),
        "per_run": [float(x) for x in scores],
        "protocol": "Leave-one-run-out; StandardScaler + RidgeCV; Pearson r within each held-out run",
    }


print("STEP 1/7 download CC0 Merk ECoG data", flush=True)
if not (ROOT / "sub-000").exists():
    nemar.download(dataset="nm000405", subject="000", target_dir=str(ROOT))

print("STEP 2/7 read four measured runs", flush=True)
recordings, starts, force, runs = [], [], [], []
bids_paths = []
for run in range(4):
    path = mne_bids.BIDSPath(
        root=ROOT,
        subject="000",
        session="right",
        task="force",
        run=run,
        description="1kHz",
        datatype="ieeg",
        suffix="ieeg",
        extension=".vhdr",
    )
    bids_paths.append(path)
    raw = mne_bids.read_raw_bids(path, verbose=False)
    run_starts = np.arange(0, raw.times[-1] - 1, 1.0)
    grip = raw.get_data(picks="MOV_LEFT_CLEAN")[0]
    sfreq = int(raw.info["sfreq"])
    force += [grip[int(s * sfreq): int(s * sfreq) + sfreq].mean() for s in run_starts]
    recordings.append(raw.pick("ecog"))
    starts.append(run_starts)
    runs += [run] * len(run_starts)
force = np.asarray(force)
runs = np.asarray(runs)
force_mean = float(force.mean())
force_std = float(force.std())
force_z = (force - force_mean) / force_std
channel_names = list(recordings[0].ch_names)
print(f"Measured windows: {len(force_z)}; contacts: {channel_names}", flush=True)

print("STEP 3/7 compute tutorial band-power baseline", flush=True)
band_power = []
for raw, run_starts in zip(recordings, starts):
    sfreq = int(raw.info["sfreq"])
    ecog = raw.copy().load_data(verbose=False)
    run_power = []
    for low, high in BANDS.values():
        band = ecog.copy().filter(low, high, verbose=False)
        envelope = band.apply_hilbert(envelope=True, verbose=False).get_data()
        windows = [envelope[:, int(s * sfreq): int(s * sfreq) + sfreq] for s in run_starts]
        run_power.append(np.log(np.square(windows).mean(-1)))
    band_power.append(np.stack(run_power, -1))
band_power = np.concatenate(band_power)

print("STEP 4/7 preprocess and run pinned Universal Brain Model Tiny", flush=True)
fs_dir = prepare_fsaverage()
processor = load_processor(SIZE, device="ieeg", revision=MODEL_REVISION)
inputs = [processor(raw, starts=s, duration=1.0) for raw, s in zip(recordings, starts)]
x = torch.cat([i["x"] for i in inputs])
channel_positions = torch.cat([i["channel_positions"] for i in inputs])
torch_device = "cuda" if torch.cuda.is_available() else "cpu"
encoder = load_encoder(SIZE, device="ieeg", revision=MODEL_REVISION).to(torch_device)
encoder.eval()
parameter_count = int(sum(p.numel() for p in encoder.parameters()))
token_batches = []
with torch.no_grad():
    for begin in range(0, len(x), 64):
        end = min(begin + 64, len(x))
        token_batches.append(encoder(x[begin:end].to(torch_device), channel_positions=channel_positions[begin:end].to(torch_device)).cpu())
        print(f"UBM windows {end}/{len(x)} on {torch_device}", flush=True)
tokens = torch.cat(token_batches).numpy().astype(np.float32)
assert tokens.shape == (len(force_z), len(channel_names) * 2, 192), tokens.shape
assert np.isfinite(tokens).all()

print("STEP 5/7 reproduce official leave-one-run-out decoding", flush=True)
features = {
    "signal": x.flatten(1).numpy(),
    "band_power": band_power.reshape(len(band_power), -1),
    "ubm_tiny": tokens.reshape(len(tokens), -1),
}
predictions, scores = {}, {}
for name, values in features.items():
    predictions[name] = cross_val_predict(
        make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(0, 7, 8))),
        values,
        force_z,
        groups=runs,
        cv=LeaveOneGroupOut(),
    )
    scores[name] = np.array([
        np.corrcoef(predictions[name][runs == r], force_z[runs == r])[0, 1]
        for r in range(4)
    ])
    print(name, score_summary(scores[name]), flush=True)

print("STEP 6/7 build measured-template surface and activity assets", flush=True)
fs_dir = mne.datasets.fetch_fsaverage(subjects_dir=SUBJECTS_DIR, verbose=True)
fs_dir = Path(fs_dir)
all_vertices, all_faces, all_regions = [], [], []
region_names = ["unlabeled"]
region_lookup = {"unlabeled": 0}
surface_parts = []
vertex_offset = 0
for hemi in ("lh", "rh"):
    vertices, faces, volume_info = mne.read_surface(fs_dir / "surf" / f"{hemi}.pial", read_metadata=True)
    source_unit = "metres" if np.max(np.abs(vertices)) < 2 else "millimetres"
    vertices_mm = vertices.astype(np.float32) * (1000.0 if source_unit == "metres" else 1.0)
    simple_v, simple_f = fast_simplification.simplify(vertices_mm, faces.astype(np.int32), target_reduction=0.78)
    labels, _, names = nib.freesurfer.io.read_annot(str(fs_dir / "label" / f"{hemi}.aparc.annot"))
    names = [n.decode("utf-8") if isinstance(n, bytes) else str(n) for n in names]
    local_to_global = np.zeros(len(names), dtype=np.int32)
    for i, name in enumerate(names):
        key = f"ctx-{hemi}-{name}"
        if key not in region_lookup:
            region_lookup[key] = len(region_names)
            region_names.append(key)
        local_to_global[i] = region_lookup[key]
    safe_labels = np.clip(labels, 0, len(names) - 1)
    original_regions = local_to_global[safe_labels]
    original_regions[labels < 0] = 0
    nearest_original = cKDTree(vertices_mm).query(simple_v, k=1)[1]
    simple_regions = original_regions[nearest_original].astype(np.uint16)
    all_vertices.append(simple_v.astype(np.float32))
    all_faces.append((simple_f.astype(np.uint32) + vertex_offset))
    all_regions.append(simple_regions)
    surface_parts.append({
        "hemisphere": hemi,
        "vertex_start": vertex_offset,
        "vertex_count": int(len(simple_v)),
        "source_vertex_count": int(len(vertices)),
        "face_count": int(len(simple_f)),
        "source_unit": source_unit,
        "volume_info": {k: (v.tolist() if isinstance(v, np.ndarray) else str(v)) for k, v in volume_info.items()},
    })
    vertex_offset += len(simple_v)
vertices_out = np.concatenate(all_vertices).astype(np.float32)
faces_out = np.concatenate(all_faces).astype(np.uint32)
regions_out = np.concatenate(all_regions).astype(np.uint16)
assert faces_out.max() < len(vertices_out)
write_array(OUT / "brain_surface.bin", vertices_out)
write_array(OUT / "brain_surface.bin", faces_out, append=True)
write_array(OUT / "brain_surface.bin", regions_out, append=True)

# BIDS electrode coordinates are preserved separately from any model preprocessing.
electrode_files = sorted((ROOT / "sub-000" / "ses-right" / "ieeg").glob("*electrodes.tsv"))
if len(electrode_files) != 1:
    raise RuntimeError(f"Expected one shared electrodes.tsv, got {electrode_files}")
electrode_path = electrode_files[0]
coordsystem_path = electrode_path.with_name(electrode_path.name.replace("electrodes.tsv", "coordsystem.json"))
coordsystem = json.loads(coordsystem_path.read_text(encoding="utf-8"))
electrodes = pd.read_csv(electrode_path, sep="\t").set_index("name")
coordinate_unit = coordsystem.get("iEEGCoordinateUnits", "unknown")
scale_to_mm = {"m": 1000.0, "mm": 1.0, "cm": 10.0}.get(coordinate_unit)
if scale_to_mm is None:
    raise RuntimeError(f"Unsupported iEEG coordinate unit: {coordinate_unit}")
channels = []
for index, name in enumerate(channel_names):
    row = electrodes.loc[name]
    xyz = np.array([row["x"], row["y"], row["z"]], dtype=float) * scale_to_mm
    channels.append({
        "index": index,
        "name": name,
        "mni_xyz_mm": xyz.tolist(),
        "region": str(row.get("atlas_label_AAL3v1", "not provided")),
        "region_source_column": "atlas_label_AAL3v1",
        "type": str(row.get("type", "ECoG")),
    })
write_json(OUT / "channels.json", {
    "coordinate_system": coordsystem,
    "coordinate_unit_in_source": coordinate_unit,
    "display_unit": "mm",
    "source_electrodes": electrode_path.name,
    "source_electrodes_sha256": sha256(electrode_path),
    "source_coordsystem_sha256": sha256(coordsystem_path),
    "channels": channels,
})

# Store one second of preprocessed signal per window for the first run only; all windows retain outputs.
first_run_count = int(np.sum(runs == 0))
x_run0 = x[:first_run_count].numpy().astype(np.float32)
write_array(OUT / "ieeg_signals_run0.bin", x_run0)
token_norms = np.linalg.norm(tokens, axis=-1).astype(np.float32)
token_grouped = tokens.reshape(len(tokens), 12, 24, 8).mean(axis=-1)
group_max = float(np.max(np.abs(token_grouped)))
token_grouped_q = np.clip(np.rint(token_grouped / group_max * 127), -127, 127).astype(np.int8)
embedding = tokens.mean(axis=1)
pca = PCA(n_components=8, random_state=0)
embedding_pca = pca.fit_transform(embedding).astype(np.float32)
write_array(OUT / "ieeg_tokens.bin", token_norms)
write_array(OUT / "ieeg_tokens.bin", token_grouped_q, append=True)
write_array(OUT / "ieeg_tokens.bin", embedding_pca, append=True)

window_rows = []
global_index = 0
for run in range(4):
    for local_index, start in enumerate(starts[run]):
        row = {
            "window_index": int(global_index),
            "run": run,
            "local_window": local_index,
            "start_s": float(start),
            "grip_left_raw_mean": float(force[global_index]),
            "grip_left_z": float(force_z[global_index]),
        }
        for name in features:
            row[f"prediction_{name}_z"] = float(predictions[name][global_index])
        window_rows.append(row)
        global_index += 1
pd.DataFrame(window_rows).to_csv(OUT / "ieeg_windows.csv", index=False)

# Original 1-kHz ECoG and grip signal for an eight-second interval in run 0.
example_start = 20
example_duration = 8
raw0 = recordings[0]
raw_sfreq = int(raw0.info["sfreq"])
raw_ecog = raw0.copy().load_data(verbose=False)
example = raw_ecog.get_data(start=example_start * raw_sfreq, stop=(example_start + example_duration) * raw_sfreq)
raw_full = mne_bids.read_raw_bids(bids_paths[0], verbose=False)
grip_full = raw_full.get_data(picks="MOV_LEFT_CLEAN", start=example_start * raw_sfreq, stop=(example_start + example_duration) * raw_sfreq).astype(np.float32)
write_array(OUT / "ieeg_raw_example.bin", example.astype(np.float32))
write_array(OUT / "ieeg_raw_example.bin", grip_full, append=True)

# A publication-style, static trace image is also available to the methods page.
fig, axes = plt.subplots(7, 1, figsize=(11, 7), sharex=True, gridspec_kw={"height_ratios": [1] * 6 + [1.4]})
t = np.arange(example.shape[1]) / raw_sfreq + example_start
for i, ax in enumerate(axes[:6]):
    ax.plot(t, example[i], lw=0.55, color="#5db5c5")
    ax.set_ylabel(channel_names[i], rotation=0, ha="right", va="center", fontsize=8)
    ax.grid(alpha=0.15)
axes[6].plot(t, grip_full[0], color="#dcaa78", lw=1.0)
axes[6].set_ylabel("Left grip", rotation=0, ha="right", va="center", fontsize=8)
axes[6].set_xlabel("Time in run 0 (s)")
axes[6].grid(alpha=0.15)
fig.suptitle("Merk et al. 2022 · sub-000 · measured ECoG and grip force\nECoG source numeric amplitude; absolute physical units unverified")
fig.tight_layout()
fig.savefig(OUT / "merk_sub000_raw_example.png", dpi=150)
plt.close(fig)

print("STEP 7/7 write auditable manifest", flush=True)
input_hashes = []
for path in bids_paths:
    for ext in (".vhdr", ".vmrk", ".eeg"):
        p = Path(str(path.fpath).replace(".vhdr", ext))
        if p.exists():
            input_hashes.append({"file": str(p.relative_to(ROOT)), "bytes": p.stat().st_size, "sha256": sha256(p)})
input_hashes += [
    {"file": str(electrode_path.relative_to(ROOT)), "bytes": electrode_path.stat().st_size, "sha256": sha256(electrode_path)},
    {"file": str(coordsystem_path.relative_to(ROOT)), "bytes": coordsystem_path.stat().st_size, "sha256": sha256(coordsystem_path)},
]
asset_names = ["brain_surface.bin", "channels.json", "ieeg_signals_run0.bin", "ieeg_tokens.bin", "ieeg_windows.csv", "ieeg_raw_example.bin", "merk_sub000_raw_example.png"]
asset_hashes = {name: {"bytes": (OUT / name).stat().st_size, "sha256": sha256(OUT / name)} for name in asset_names}
manifest = {
    "schema": "morphgen.brain.v1",
    "generated_utc": pd.Timestamp.utcnow().isoformat(),
    "server": {"hostname": platform.node(), "platform": platform.platform(), "python": platform.python_version(), "torch": torch.__version__, "inference_device": torch_device, "cuda_device": torch.cuda.get_device_name(0) if torch_device == "cuda" else None},
    "anatomy": {
        "kind": "population_template",
        "name": "MNE fsaverage pial surface + Desikan-Killiany aparc",
        "source": FSAVERAGE_URL,
        "root_archive_sha256": FSAVERAGE_SHA256,
        "download_adapter": "Verified fsaverage-root.zip from the MNE GitHub release; unused BEM add-on not downloaded; encoder aparc+aseg lookup pinned to this local root",
        "not_individual_anatomy": True,
        "surface_parts": surface_parts,
        "region_names": region_names,
        "source_coordinate_frame": "FreeSurfer surface RAS, millimetres; fsaverage template geometry",
        "threejs_display_transform": "(x, y, z) -> (x, z, -y), applied identically to source surface vertices and BIDS contact coordinates; no rescaling or registration",
        "registration_to_subject": "Nominal template placement only; no independent landmark registration or TRE claimed",
        "simplification": "fast_simplification target_reduction=0.78 per hemisphere; parcellation copied from nearest original vertex",
        "surface_file_layout": [
            {"name": "vertices_mm", "dtype": "float32", "shape": [int(len(vertices_out)), 3], "offset_bytes": 0},
            {"name": "faces", "dtype": "uint32", "shape": [int(len(faces_out)), 3], "offset_bytes": int(vertices_out.nbytes)},
            {"name": "region_ids", "dtype": "uint16", "shape": [int(len(regions_out))], "offset_bytes": int(vertices_out.nbytes + faces_out.nbytes)},
        ],
    },
    "recording": {
        "evidence": "measured",
        "dataset": "NEMAR nm000405 v1.0.3",
        "citation": "Merk et al. (2022), eLife 11:e75126",
        "doi": "https://doi.org/10.7554/eLife.75126",
        "license": "CC0",
        "subject": "sub-000",
        "session": "ses-right",
        "runs": [0, 1, 2, 3],
        "channels": channel_names,
        "source_sampling_hz": int(raw0.info["sfreq"]),
        "preprocessed_sampling_hz": 500,
        "window_duration_s": 1.0,
        "window_count": int(len(force_z)),
        "run_window_counts": {str(r): int(np.sum(runs == r)) for r in range(4)},
        "grip_force_raw_mean": force_mean,
        "grip_force_raw_std": force_std,
        "signal_units_from_mne": "BIDS channels.tsv declares ECOG units=n/a. MNE applies BrainVision resolution and tags FIFF_UNIT_V, but absolute physical calibration is not independently verified; the raw example preserves MNE-read values without an additional µV conversion.",
        "input_hashes": input_hashes,
        "raw_example": {"run": 0, "start_s": example_start, "duration_s": example_duration, "sample_count": int(example.shape[1]), "channel_count": len(channel_names), "amplitude_units": "unverified", "layout": "float32 ECoG [channels,samples] MNE-read source numeric values, then float32 left grip [1,samples]"},
        "run0_signal_layout": {"dtype": "float32", "shape": [first_run_count, len(channel_names), 500], "order": "C", "description": "Official processor robust-scaled ECoG, 500 Hz, one-second windows"},
    },
    "model": {
        "id": MODEL_ID,
        "size": SIZE,
        "revision": MODEL_REVISION,
        "hub_endpoint_used": os.environ["HF_ENDPOINT"],
        "release": "v0.1 public checkpoint; trained on allowed subset; not paper-main-table Large",
        "encoder_parameter_count_observed": parameter_count,
        "token_shape": list(tokens.shape),
        "token_width": 192,
        "tokens_per_contact": 2,
        "frozen_inference": True,
        "file_layout": [
            {"name": "token_l2_norms", "dtype": "float32", "shape": list(token_norms.shape), "offset_bytes": 0},
            {"name": "token_group_means_int8", "dtype": "int8", "shape": list(token_grouped_q.shape), "offset_bytes": int(token_norms.nbytes), "quantization_max_abs": group_max, "description": "24 groups, each mean of 8 consecutive real token dimensions"},
            {"name": "embedding_pca", "dtype": "float32", "shape": list(embedding_pca.shape), "offset_bytes": int(token_norms.nbytes + token_grouped_q.nbytes), "explained_variance_ratio": pca.explained_variance_ratio_.tolist()},
        ],
    },
    "decoder": {
        "target": "Mean left-hand grip force per one-second window; z-scored over all four runs",
        "scores": {name: score_summary(values) for name, values in scores.items()},
        "note": "This page's actual rerun of the official tutorial, not the paper's main NeuralBench result and not a clinical inference.",
    },
    "devices": {
        "ieeg": {"status": "real_inference_complete", "sampling_hz": 500, "window_s": 8, "token_patch_s": 0.5, "page_example_window_s": 1.0},
        "eeg": {"status": "not_run", "sampling_hz": 200, "window_s": 8, "token_patch_s": 0.5},
        "meg": {"status": "not_run", "sampling_hz": 200, "window_s": 8, "token_patch_s": 0.5},
        "fmri": {"status": "not_run", "sampling_hz": 1, "window_s": 16, "token_patch_s": 2},
        "fnirs": {"status": "not_run", "sampling_hz": 5, "window_s": 16, "token_patch_s": 2},
    },
    "paper_context": {
        "title": "Universal Brain Model: A unified architecture to scale with human brain activity",
        "source": "https://github.com/facebookresearch/universal-brain",
        "source_commit": "8bb91c7dfe6336eb3839436aee4568d4b9bad0ed",
        "pretraining_hours_full_corpus": 113100,
        "studies": 526,
        "participant_study_counts": 38100,
        "neuralbench_tasks": 74,
        "task_device_combinations": 132,
        "public_datasets": 99,
        "baseline_models": 60,
        "large_status": "not_released",
        "released_checkpoint_training_steps": 90000,
        "paper_large_training_steps": 396000,
    },
    "limitations": [
        "Research visualization only; no diagnosis, monitoring, treatment decision or inference about an individual's traits or health.",
        "The fsaverage surface is a population template, not this participant's reconstructed cortical anatomy.",
        "MNI contact coordinates and template surface share a nominal frame but independent geometric registration error is not validated.",
        "Only iEEG has measured data and actual model inference in this release; other device tabs are specification views.",
        "Tiny v0.1 outputs must not be attributed to the unreleased Large model or its main benchmark table.",
    ],
    "assets": asset_hashes,
}
write_json(OUT / "manifest.json", manifest)
print(json.dumps({"status": "complete", "tokens": list(tokens.shape), "scores": manifest["decoder"]["scores"], "assets": asset_hashes}, indent=2), flush=True)
