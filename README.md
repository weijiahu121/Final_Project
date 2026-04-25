# Performance of Downlink and Uplink ISAC Systems

## Introduction

This repository contains MATLAB simulations for the paper **"Performance of Downlink and Uplink Integrated Sensing and Communications (ISAC) Systems"** by Chongjun Ouyang, Yuanwei Liu, and Hongwen Yang. The scripts evaluate communication and sensing performance in downlink and uplink ISAC settings using Monte Carlo simulation and high-SNR asymptotic expressions.

The project is intended for reproducing and extending core performance curves, including ergodic communication rate, outage probability, and sensing rate. The repository also contains generated `.mat`, `.fig`, `.png`, and PDF reference files that document intermediate results and formula comparisons.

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
| `Others/` | Earlier versions, extended experiments, rate-region scripts, multi-parameter scripts, and helper functions. |

## Installation Instructions

1. Install MATLAB.

   Recommended version: MATLAB R2020b or newer.

2. Install required MATLAB toolboxes.

   Required for the main scripts:

   - MATLAB base functions for matrix operations, random number generation, plotting, and `.mat` file output.
   - A `waterfill` function available on the MATLAB path. Some MATLAB installations provide this through toolboxes; the repository also includes a custom helper in `Others/waterfill_power_allocation.m` for scripts that call that helper directly.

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

5. Check that the water-filling function used by the script is available.

   ```matlab
   which waterfill
   which waterfill_power_allocation
   ```

   If `waterfill` is not available in your MATLAB environment, use a compatible water-filling implementation or adapt the scripts to call `Others/waterfill_power_allocation.m`.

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

Each script generates MATLAB figures and, where enabled, saves simulation results to `.mat` files. Existing result files in the repository include:

- `Downlink_ISAC_ECR.mat`
- `Downlink_ISAC_OP.mat`
- `Downlink_Sensing_Rate.mat`
- `Downlink_ECR_MultiK_Results.mat`
- `Downlink_Rate_Region.mat`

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

## Repository Outputs

The repository includes several generated figures and result files, such as:

- `Ergodic_M=2_3_4.png`
- `Ergodic_N=2_3_4_uplink.png`
- `Outage_R=2_5_7.png`
- `Sensing_rate_M=N=2_3_4.png`
- `Sensing_rate_Pc=3_5_7.png`

The PDF files in the repository are supporting notes and formula-reference documents for the simulation scripts.

## Known Issues and Future Improvements

- Some scripts call `waterfill`, while the custom helper is named `waterfill_power_allocation`. MATLAB users without a compatible `waterfill` function may need to adapt the scripts or add an alias.
- `Downlink_OP_final.m` uses `parfor`; users without Parallel Computing Toolbox should convert it to a regular `for` loop.
- The Monte Carlo counts are large and can make the scripts slow on laptops.
- There is no automated test suite; validation is currently based on reproducing expected trends and high-SNR asymptotes.
- Future work could standardize all scripts on one water-filling helper, add configurable parameters, and provide a single driver script for reproducing all figures.

## Reference

Chongjun Ouyang, Yuanwei Liu, and Hongwen Yang, **"Performance of Downlink and Uplink Integrated Sensing and Communications (ISAC) Systems."**

- IEEE Xplore: <https://ieeexplore.ieee.org/document/9800940>
- arXiv: <https://arxiv.org/pdf/2202.06207v2.pdf>
