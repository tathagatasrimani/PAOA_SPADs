# Probabilistic approximate optimization using single-photon avalanche diode arrays

MATLAB scripts + data to reproduce the key plots and hardware measurements from the paper:

**“Probabilistic approximate optimization using single-photon avalanche diode arrays”**

This repository is organized around **four main MATLAB scripts**:
- **Three plotting scripts** (Figure **3(a–b)**, Figure **3(c–d)**, and Figure **4**)
- **One hardware measurement / inference script** (runs PAOA-style inference on PgSPAD hardware and saves measurement results)

> Tip: Most scripts expect you to run them from the **repo root** (so relative paths like `data/figure_3/...` resolve correctly).

---

## Repository layout

- `plot_tanh_inference.m` — reproduces **Figure 3(a–b)** (PAOA tanh-Gompertz benchmarking)
- `plot_hardware_inference.m` — reproduces **Figure 3(c–d)** (hardware PgSPAD vs CPU simulation)
- `plot_extrapolated_paoa.m` — reproduces **Figure 4** (schedule extrapolation)
- `measurements_inference_on_pgspad.m` — runs **hardware inference/measurements** and stores results in `data/device_measurements/`

Data folders (already included):
- `data/figure_3/` — precomputed energies / ground states / schedules for Fig. 3 plots
- `data/figure_4/` — precomputed energies / ground states / extrapolated schedules for Fig. 4
- `data/device_measurements/` — `.mat` files containing measured energies from pgSPAD hardware runs (used by `plot_hardware_inference.m`)
- `data/test_instances/`, `data/avg_schedule.mat`, `data/selected_devices.mat` — inputs used by the hardware script

---

## Requirements

### For plotting (Figures 3 & 4)
- MATLAB (recent version recommended)
- Statistics and Machine Learning Toolbox (for `bootci`, used to compute bootstrap confidence intervals)

### For hardware measurements
In addition to MATLAB:
- A compatible NI DAQ / acquisition setup (sampling is configured around `Freq = 10e5`)
- Instrument control for a Keithley 2230G (or equivalent), as the script calls a helper like `keithley_2230G_tripSupl(...)`
- pgSPAD hardware connected and configured

> The measurement script depends on lab/hardware functions that may not be included in this repo; it’s primarily provided for reproducibility of the experimental procedure.

---

## Quick start (reproduce figures)

1. Clone the repo:
   ```bash
   git clone https://github.com/tathagatasrimani/PAOA_SPADs.git
   cd PAOA_SPADs
