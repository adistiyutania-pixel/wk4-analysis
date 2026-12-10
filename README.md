# wk4-analysis

MATLAB model and Proteus/SPICE circuit for the **four-element Windkessel (WK4) RLC analog**.
It supports the paper *"Input Impedance Characteristics of a Four-Element Windkessel RLC Analog under Varying Arterial Compliance: Circuit Simulation and Mathematical Model Validation"* (Rangkaian Listrik, ITS).

## What this does
- Computes the WK4 input impedance Z_in(ω) analytically for four compliance values and compares WK4 with WK3/WK2.
- Simulates the same circuit in Proteus (AC sweep) and checks that the |Z_in| results agree with the MATLAB model.

Z_in(ω) = jωL·Rc / (Rc + jωL) + Rp / (1 + jωRpC)

## Parameters
| Rc | Rp | L | C (swept) |
|---|---|---|---|
| 0.67 | 0.29 | 0.037 | 0.019, 0.014, 0.010, 0.006 |

These are **normalized, dimensionless fitting parameters** taken from Hafid & Abdullah (2023) and mapped 1:1 to Ω/H/F.
Results describe *trends* of the analog, not absolute physiological impedance.

## Files
| File | Purpose |
|---|---|
| `windkessel_analysis.m` | Analytical WK4 model, series-RLC benchmark, WK4/WK3/WK2 ablation. Writes `matlab_wk4_reference.csv` and figures `fig1`–`fig4`. |
| `compare_proteus_matlab.m` | Reads the Proteus exports and computes RMSE/NRMSE of |Z_in| against the analytical model. |
| `wk4_windkessel.cir` | SPICE netlist of the same circuit (1 A AC current source, so V(in) = Z_in). |
| `New Projectttttt.pdsprj` | Proteus project (schematic and frequency-response graph). |
| `proteus_data/` | Proteus graph exports (`proteus_C019.dat`, `proteus_C014.dat`, `proteus_C010.dat`, `proteus_C006.dat`). |

## How to run
1. **MATLAB model:** run `windkessel_analysis.m` (tested with MATLAB R2024b).
   Note: the script writes figures and `matlab_wk4_reference.csv` one folder *above* the script folder.
2. **Proteus:** open the project, set C = 19m / 14m / 10m / 6m, run the frequency-response graph (0.1–100 Hz, 100 points/decade = 301 samples), and export the graph data.
3. **Comparison:** put the four exports in `proteus_data/` and run `compare_proteus_matlab.m`.

## Result of the cross-verification
Over 301 points, |Z_in| from Proteus vs MATLAB: RMSE = 2.80–3.03 × 10⁻⁷ Ω, NRMSE ≤ 0.00005 %.

## Limitations
- Only the **magnitude** is compared. The Proteus phase trace was not measured, so phase results come from MATLAB only.
- Proteus and MATLAB solve the same linear circuit, so this verifies the implementation; it is not an experimental validation.

## Reference
Hafid & Abdullah (2023), the source of the WK4 topology and parameter values (see the paper's ref. [6]).
