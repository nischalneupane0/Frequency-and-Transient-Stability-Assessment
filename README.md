# Frequency and Transient Stability Assessment

MATLAB research code for assessing frequency response and transient stability in a reduced-order IEEE 9-bus power system with synchronous generators (SGs), grid-forming converters (GFMs), and grid-following converters (GFLs).

The study compares generation mixes and source placement using fault-clearing searches, frequency metrics, rotor-angle separation, PLL recovery, modal analysis, and post-fault damping screens.

## Repository contents

| File | Purpose |
| --- | --- |
| `Main.m` | Main study entry point, network initialization, disturbance simulation, case sweeps, classification, and result tables. |
| `SG.m` | Six-state synchronous-generator model with a modified GAST governor and isolated-device benchmark. |
| `GFM.m` | Virtual synchronous machine, Q-V droop, adaptive damping, virtual impedance, and current saturation. |
| `GFL.m` | PLL-based grid-following model, P/Q control, current limiting, voltage support, and tracking diagnostics. |
| `Sensitivity_D.m` | Extended study variant with SG damping sensitivity; see the usage note below. |

## Requirements

- MATLAB R2020a or newer, as specified by the source code.
- MATPOWER installed and configured on the MATLAB path for network studies. The code checks for `runpf`, `makeYbus`, `loadcase`, `mpoption`, and `case9`.
- Keep `Main.m`, `SG.m`, `GFM.m`, and `GFL.m` together in the MATLAB current folder or on the MATLAB path.

The project uses MATLAB functions and classes; no Simulink model or external input dataset is included. Network data are loaded from MATPOWER's `case9`.

## Quick start

Clone or download this repository, configure MATPOWER, and change MATLAB's current folder to the repository directory.

```matlab
% Run the built-in synthetic controller/numerical/classification checks.
% This mode returns before MATPOWER network initialization.
checks = Main('selftest');
assert(strcmp(checks.Checks, 'PASS'));

% Run the benchmark and reference-fault cases (100 ms clearing).
R = Main('reference');

% Inspect example result tables.
R.Penetration.Reference_Frequency
R.Penetration.Pass_at_reference
```

Full fault-clearing sweeps can take substantially longer than reference-only studies. Calling `Main` with no arguments starts the full `all` study.

## Study modes

| Call | Study |
| --- | --- |
| `Main('selftest')` | Built-in synthetic checks. |
| `Main('benchmark')` | Device/network benchmark comparisons identified in the source as Kenyon Tables II and VI. |
| `Main('reference')` | Benchmark, penetration and placement reference cases, and the C23 diagnostic. |
| `Main('penetration')` | 25 uniform capacity/dispatch compositions. |
| `Main('placement')` | 18 source assignments across generator buses, plus the C23 diagnostic. |
| `Main('c23')` | Separate C23 local verification. |
| `Main('all')` | Benchmark and full penetration/placement studies. |

### Options

Pass an options structure as the second argument:

```matlab
% Evaluate one original penetration case at the reference clearing time.
R = Main('penetration', struct('CaseIDs', 19, 'ReferenceOnly', true));

% Run a full study and save results to a new MAT file.
R = Main('all', struct('SaveFile', 'StudyResults.mat'));
```

| Option | Default | Meaning |
| --- | --- | --- |
| `SaveFile` | `''` | Optional `.mat` output path. Its parent directory must exist, and the file must not already exist when the run starts. |
| `KeepReferenceTraces` | `true` | Retain reference trajectories for subsequent analysis or plotting. |
| `CaseIDs` | `[]` | Select original case IDs; supported only for penetration and placement modes. |
| `ReferenceOnly` | `false` | Run reference cases without the full clearing-time search. |
| `RunC23` | `true` | Include the C23 diagnostic in applicable studies. Explicit `c23` mode always runs it. |
| `RunChecks` | `true` | Run built-in checks before a study. Explicit `selftest` mode always runs them. |

### Damping sensitivity variant

`Sensitivity_D.m` is supplied with the primary function declaration `function results = Main(study, options)`. To use it with a matching filename without replacing the baseline in this repository, create a separate working folder, copy `SG.m`, `GFM.m`, and `GFL.m` into it, and copy `Sensitivity_D.m` there under the name `Main.m`. Change MATLAB's current folder to that working folder and run `clear Main` before using the variant.

```matlab
% These calls apply to the sensitivity variant in the separate folder.
R = Main('damping', struct('ReferenceOnly', true));

R = Main('damping', struct( ...
    'DampingValues', [3 5 7], ...
    'DampingPenetrationIDs', [1 7 12 14 18], ...
    'DampingPlacementIDs', [13 17 18]));
```

An empty damping case list disables that group. The variant keeps the ordinary baseline and benchmark settings separate from the damping sweep. Use a new `SaveFile` for each run.

## Model and disturbance settings

The default configuration uses a 60 Hz, 100 MVA system base and 200 MVA source ratings at the original three generator positions. Parameters are defined in `study_parameters` inside the entry-point file and in the device classes.

- **SG:** inertia constant of 4 s, 5% governor droop, and provisional damping `D = 5`.
- **GFM:** virtual inertia of 0.25 s, 5% frequency droop, and a 1.25 pu current limit.
- **GFL:** PLL and P/Q control with back-calculation anti-windup, voltage-dependent support, and a 1.10 pu current limit.
- **Fault:** a nearly bolted fault at bus 8, starting at 5 s; clearing trips line 8-9. The reference fault duration is 100 ms.
- **Load treatment:** constant PQ before the fault, then impedance loads during and after the fault (`PRE_PQ/FAULT_Z/POST_Z`).
- **Clearing search:** up to 1 s, with 10 ms coarse sampling and 1 ms boundary refinement. Sampled re-entry windows are retained.

Placement studies keep bus dispatch fixed; aggregate dispatch by source type can therefore change between placements.

## Results

Each call returns a structure containing the study name, options, parameters, and applicable study outputs. Penetration and placement outputs include:

- `Cases` and `Pass_at_reference`: case definitions and reference-case decisions.
- `Reference_Frequency`: RoCoF, nadir, peak, late frequency, and angle separation.
- `Reference_PLL_by_bus`: GFL tracking and recovery diagnostics.
- `Modal_All` and `Eigenvalues`: local modal analysis and reliability information.
- `CCT_Final_ms`, `CCT_Bounds`, and `Pass_Windows`: clearing-time summaries, sampled boundaries, and passing windows.
- `Trial_Audit`, `Trial_Metrics`, and `Trial_Termination`: classification reasons, metrics, and numerical termination details.

The code prints tables to the MATLAB Command Window. It does not automatically generate plots, CSV files, spreadsheets, logs, or output directories. Optional `SaveFile` output stores a variable named `results` in a MAT file as studies complete. There are no per-trial checkpoints or resume support.

## Interpretation and limitations

This is a reduced-order research model with study-specific, finite-horizon screening criteria. The frequency thresholds are assumptions documented in the code, not a certification of grid-code compliance. The models are not independently EMT-validated, and several controller and damping parameters are provisional.

Treat `UNKNOWN` results as unresolved assessments, including numerical failures, rather than physical instability. Clearing margins describe sampled initial passing windows and do not establish global monotonicity. Pairwise-angle criteria also require care when only one forming source is present; inspect the placement applicability table.

The built-in checks test controller, numerical, and classification behavior. They do not substitute for physical validation or convergence studies for a specific application.
