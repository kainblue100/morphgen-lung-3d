# -*- coding: utf-8 -*-
"""Drug simulation model parameters for MDA-MB-231 xenograft hybrid organ.
All values cite published sources; state-sensitivity weights are qualitative
literature-consistent assumptions and labeled as such.
Output: /mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/drug_model.json
"""
import json, os, math

OUT = "/mnt/storage/bzhang/morphgen/runs/hybrid_web/dynamics/drug_model.json"

model = {
 "meta": {
   "description": "PK/PD simulation parameters for MDA-MB-231 xenograft (NSG host). Concentrations in uM, time in hours.",
   "host_note": "NSG host: no T/B/NK cells; immune clearance limited to myeloid (weak). No adaptive immune dynamics simulated.",
   "honesty": "PK params are literature-typical for mouse doxorubicin/paclitaxel, NOT measured in this specific model. State-sensitivity multipliers are qualitative assumptions consistent with hypoxia/EMT chemoresistance literature."
 },
 "growth": {
   "doubling_time_days": 5.7,
   "source": "motesanib vehicle arm: ~7-fold volume increase day15->31 (Clin Cancer Res 2009;15:110) -> doubling ln7/16d",
   "growth_rate_per_hour": round(math.log(2) / (5.7 * 24), 6),
   "carrying_capacity_rel": 8.0,
   "carrying_capacity_note": "relative to starting tumor volume; humane endpoint convention"
 },
 "drugs": {
   "doxorubicin": {
     "dose_mgkg": 2.5, "route": "i.p.",
     "dose_source": "PMC11683345 (MDA-MB-231 nude mouse, 2.5 mg/kg i.p.)",
     "ic50_um_48h": 0.42,
     "ic50_source": "PMC11683345 CCK-8 48h IC50 0.42 uM",
     "pk": {
       "model": "two-compartment, first-order absorption (i.p.)",
       "ka_per_h": 1.5,
       "cmax_um_plasma": 1.8,
       "t_half_alpha_h": 0.25,
       "t_half_beta_h": 12.0,
       "alpha_fraction": 0.75,
       "pk_source": "literature-typical mouse doxorubicin PK (biphasic; terminal t1/2 8-20h); not model-measured",
       "tumor_uptake": {"k_in_per_h": 0.25, "k_out_per_h": 0.12, "note": "tumor:plasma AUC ratio ~0.3-0.5 typical for free DOX"}
     },
     "pd": {
       "emax_kill_per_h": 0.06,
       "hill": 1.5,
       "ec50_um": 0.42,
       "apoptosis_delay_h": 8.0,
       "apoptosis_delay_source": "hyperpolarized 13C NMR study: cell death detectable hours after 1 ug/mL DOX in vitro (ISMRM 568/363); 10 mg/kg i.p. in vivo",
       "state_sensitivity": {
         "proliferation": 1.3, "metabolism": 1.0, "angiogenesis": 1.0,
         "hypoxia": 0.55, "emt": 0.6, "stress_apoptosis": 0.9, "immune_signal": 1.0,
         "_note": "qualitative: hypoxic and EMT-state cells are chemoresistant (literature-consistent assumption, not fitted)"
       }
     }
   },
   "paclitaxel": {
     "dose_mgkg": 15.0, "route": "i.p.",
     "dose_source": "class-typical MDA-MB-231 xenograft regimen 10-20 mg/kg i.p.",
     "ic50_um_48h": 0.008,
     "ic50_source": "class-typical MDA-MB-231 paclitaxel IC50 ~5-10 nM",
     "pk": {
       "model": "two-compartment, first-order absorption (i.p.)",
       "ka_per_h": 1.0,
       "cmax_um_plasma": 4.0,
       "t_half_alpha_h": 0.3,
       "t_half_beta_h": 6.0,
       "alpha_fraction": 0.7,
       "pk_source": "literature-typical mouse paclitaxel PK; not model-measured",
       "tumor_uptake": {"k_in_per_h": 0.15, "k_out_per_h": 0.05, "note": "high tissue binding, slow efflux"}
     },
     "pd": {
       "emax_kill_per_h": 0.045,
       "hill": 1.8,
       "ec50_um": 0.02,
       "apoptosis_delay_h": 12.0,
       "state_sensitivity": {
         "proliferation": 1.5, "metabolism": 0.9, "angiogenesis": 0.9,
         "hypoxia": 0.5, "emt": 0.55, "stress_apoptosis": 0.9, "immune_signal": 1.0,
         "_note": "taxanes target mitosis -> highest sensitivity in proliferating state"
       }
     }
   }
 },
 "diffusion": {
   "vessel_diffusion_length_um": 150.0,
   "note": "drug delivery falls off with distance from nearest vessel; ~100-200 um typical oxygen/drug diffusion limit in solid tumors",
   "delivery_model": "exp(-d / L), d = distance to nearest vessel, L = 150 um"
 },
 "myeloid_clearance": {
   "max_clearance_per_h": 0.004,
   "note": "weak macrophage clearance of apoptotic cells in NSG host; qualitative"
 },
 "data_gaps_for_real_calibration": [
   "measured plasma & tumor doxorubicin concentration time series in THIS model (LC-MS at 0.5/2/6/24/48h post dose)",
   "treated-arm tumor growth curves for this xenograft line (caliper or IVIS, 3x/week, >= 3 weeks)",
   "spatial drug distribution (MALDI imaging or fluorescence microscopy of DOX autofluorescence on sections)",
   "post-treatment scRNA/Visium time series (e.g. 24h/72h/7d) to calibrate state-shift dynamics",
   "mouse host cell census: re-align GSE299393 FASTQ to GRCh38+mm10 mixed reference to recover myeloid compartment",
   "microvascular flow/pressure measurements in the tumor region (intravital microscopy or Doppler)"
 ]
}

with open(OUT, "w") as f:
    json.dump(model, f, indent=1, ensure_ascii=False)
print("wrote", OUT)
