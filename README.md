# Performance of Downlink and Uplink ISAC Systems

## Introduction

This repository contains MATLAB simulations for the final project **"Integrated Sensing and Communication for Six-th Generation Communication Network"** by Weijia Hu.

 The scripts evaluate communication and sensing performance in downlink and uplink ISAC settings using Monte Carlo simulation and high-SNR asymptotic expressions.

The project is intended for reproducing and extending core performance curves, including ergodic communication rate, outage probability, and sensing rate. 

## Contextual Overview

The simulations compare ISAC, where communication and sensing share the same resources, with FDSAC-style baselines, where the spectrum is split between communication and sensing.

```mermaid
flowchart LR
    A[System Parameters] --> B[Channel / Target Response Generation]
    B --> C[Power Allocation]
    C --> D1[Downlink Communication Rate]
    C --> D2[Downlink Outage Probability]
    C --> D3[Downlink Sensing Rate]
    C --> D4[Uplink Communication Rate]
    C --> D5[Uplink Sensing Rate]
    D1 --> E[Figures and MAT Results]
    D2 --> E
    D3 --> E
    D4 --> E
    D5 --> E
```

Main simulation files:

| File | Purpose |
| --- | --- |
| `Downlink_ECR_final.m` | Downlink ergodic communication rate simulation. |
| `Downlink_OP_final.m` | Downlink outage probability simulation. |
| `Downlink_Sensing_Rate_final.m` | Downlink sensing rate simulation with communication interference. |
| `Uplink_ECR_final.m` | Uplink ergodic communication rate simulation with sensing interference. |
| `Uplink_Sensing_Rate_final.m` | Uplink sensing rate simulation. |

## Installation Instructions

1. Install MATLAB.

   Recommended version: MATLAB R2020b or newer.

2. Install required MATLAB toolboxes.

   Required for the main scripts:

   - MATLAB base functions for matrix operations, random number generation, plotting, and `.mat` file output.
   - A `waterfill` function available on the MATLAB path. Some MATLAB installations provide this through toolboxes.

   Optional but useful:

   - Parallel Computing Toolbox, required by `Downlink_OP_final.m` because it uses `parfor`.

3. Clone or download the repository.

   ```bash
   git clone <repository-url>
   cd Performance_of_Downlink_and_Uplink_Integrated_Sensing_and_Communications_ISAC_Systems
   ```

4. Open MATLAB in the repository root and add the project folders to the path.

   ```matlab
   addpath(genpath(pwd));
   ```

   If `waterfill` is not available in your MATLAB environment, use a compatible water-filling implementation.

## How to Run the Software

Run a script from the MATLAB command window after setting the repository root as the current folder.

Examples:

```matlab
run("Downlink_ECR_final.m")
run("Downlink_OP_final.m")
run("Downlink_Sensing_Rate_final.m")
run("Uplink_ECR_final.m")
run("Uplink_Sensing_Rate_final.m")
```

Some simulations use large Monte Carlo loop counts and may take a long time. For quick debugging, reduce `Monte_Carlo` and `Outer_Monte_Carlo` inside the relevant script.

## Technical Details

### Algorithms

The simulations use:

- Monte Carlo averaging over Rayleigh fading channels.
- Correlated MIMO channel generation using transmit-side correlation matrices.
- Iterative water filling for DPC-style power allocation.
- High-SNR asymptotic expressions for comparison with simulated curves.
- Semilog plotting for outage probability.

### Main Equations

Downlink ergodic communication rate with equal power:

```text
R_d,c = log2 det(I_K + (p_c / K) H H^H)
```

Downlink DPC communication rate:

```text
R_d,c^DPC = log2 det(I_M + H^H diag(p) H)
```

Outage probability:

```text
P_out = Pr(R_d < R_target)
```

Downlink sensing rate with communication interference:

```text
R_d,s = (N / L) sum_m log2(1 + lambda_m s_m / sigma^2)
sigma^2 = 1 + tr(R_T Sigma)
```

Uplink communication rate with sensing interference:

```text
R_u,c = (1 / L) sum_i log2 det(I_K + (p_c / (1 + Radar_I(i))) H H^H)
```

Uplink sensing rate:

```text
R_u,s = (N / L) sum_m log2(1 + lambda_m s_m)
```

### Design Assumptions

- Communication channels are modeled as Rayleigh fading channels.
- Downlink scripts use a transmit-side correlation matrix with exponential correlation.
- Target-response correlation is modeled separately from the communication channel correlation.
- The default user count is `K = 2` in the final scripts.
- The FDSAC split factor is usually set to `alpha = 0.5`.
- Noise power is normalized to 1.
- Large Monte Carlo sample counts are used to obtain smooth performance curves.


## Known Issues and Future Improvements

- `Downlink_OP_final.m` uses `parfor`; users without Parallel Computing Toolbox should convert it to a regular `for` loop.
- The Monte Carlo counts are large and can make the scripts slow on laptops.
- There is no automated test suite; validation is currently based on reproducing expected trends and high-SNR asymptotes.
- Future work could standardize all scripts on one water-filling helper, add configurable parameters, and provide a single driver script for reproducing all figures.

