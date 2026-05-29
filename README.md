# Jet Kinematics — Paper Replication

Computational replication of figures from:

> **Fender, R. & Motta, S. (2025).** Relativistic jets in X-ray binaries: kinematics, precession, and black hole spin.

## Overview

This repository reproduces three key figures from the paper, analyzing the relationship between relativistic jet velocities and black hole spin measurements across ~20 X-ray binary systems.

## Figures Reproduced

| Figure | Content | Type |
|--------|---------|------|
| FIG 1 | βγ distribution by precession class (precessing / fixed axis / single) | Stacked histogram |
| FIG 2 | Black hole spin vs. βγ — three independent spin measurement methods (reflection / continuum / QPO) | Scatter plot panel |
| FIG 3 | βγ distribution by compact object type (BH / NS / unknown) | Stacked histogram |

## Methodology

Intrinsic jet velocity (β = v/c), Lorentz factor (γ), and βγ are derived from observed proper motion and inclination angle using the relativistic Doppler formula:

```
β = μ_app / (sin θ + μ_app · cos θ)
γ = 1 / √(1 − β²)
```

Jets are classified by βγ magnitude:

| Class | βγ range |
|-------|----------|
| **>F** | βγ > 2.0 |
| **F** | βγ > 1.0 |
| **S** | βγ ≤ 1.0 |

## Requirements

Python 3.8+ with:

```bash
pip install pandas numpy matplotlib scipy
```

## Usage

```bash
cd jet-kinematics-replication
python main.py
```

Output images are saved to the project root directory:
- `FIG1.png` — Precession class histogram
- `FIG2.png` — Spin–speed correlation
- `FIG3.png` — Compact object type histogram

## Data

`data/jet_data_basic.csv` contains observational measurements for X-ray binary systems:

| Column | Description |
|--------|-------------|
| `name` | Source name |
| `proper_motion` | Proper motion (mas) |
| `distance` | Distance (kpc) |
| `inclination` | Inclination angle (degrees) |
| `accretor_type` | BH / NS / ? |
| `precession_class` | P (precessing) / L (fixed axis) / ? |
| `spin_reflection` | BH spin from reflection method |
| `spin_continuum` | BH spin from continuum method |
| `spin_qpo` | BH spin from QPO method |

Data sourced from the original paper's supplementary material.

## Pre-generated Output

See `output/` for pre-generated figures.

## Disclaimer

This is an independent replication exercise for skill demonstration. I am not affiliated with the original authors, and this repository does not constitute original research.
