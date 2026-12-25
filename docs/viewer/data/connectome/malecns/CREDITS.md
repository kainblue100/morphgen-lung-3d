# MaleCNS visual–motor connectome validation

## Data attribution

MaleCNS v1.0, adult male *Drosophila melanogaster*. Source data: FlyEM / HHMI Janelia, University of Cambridge, MRC Laboratory of Molecular Biology, Google Research, and the MaleCNS contributors. The official download page labels the dataset **CC-BY**.

- Project: https://male-cns.janelia.org/
- Official downloads: https://male-cns.janelia.org/download/
- Paper: Berg et al., *Cell* (2026), “Sexual dimorphism in the complete Drosophila male central nervous system connectome.” https://doi.org/10.1016/j.cell.2026.08.015
- Official SWC files: FlyEM / NeuTu skeleton export, MaleCNS v1.0.

This directory contains a small derived type-level R1–R6 → DNg13 graph and representative SWC segment pairs, not the full MaleCNS release. Original file URLs, byte counts, SHA-256 values, processing parameters and representative body IDs are in `source_manifest.json` and `visual_motor_graph.json`.

## Interpretation

Connections are derived from EM reconstruction and synapse detection. Paths are deterministic structural queries, not functional or causal routes. Predicted neurotransmitters and confidence values are retained as source-table predictions. This independent fly specimen is not registered to a human brain. Playback is not neural firing or behavior prediction.

## Implementation

Graph construction was recomputed from the three official public Feather tables with pandas and NetworkX. No third-party derived edge JSON or random edges were substituted. The reusable browser reader implements `morphgen.connectome-graph.v1`.
