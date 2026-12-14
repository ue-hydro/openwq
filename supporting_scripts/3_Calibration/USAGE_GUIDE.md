# OpenWQ Calibration Framework - Step-by-Step Usage Guide

This guide provides detailed instructions for setting up and running model calibration using the OpenWQ Calibration Framework.

## Table of Contents

1. [Prerequisites](#1-prerequisites)
2. [Installation Verification](#2-installation-verification)
3. [Directory Structure Setup](#3-directory-structure-setup)
4. [Preparing Observation Data](#4-preparing-observation-data)
5. [Creating Your Calibration Configuration](#5-creating-your-calibration-configuration)
6. [Running Calibration (Docker - Local)](#6-running-calibration-docker---local)
7. [Running Calibration (Apptainer - HPC)](#7-running-calibration-apptainer---hpc)
8. [Monitoring Progress](#8-monitoring-progress)
9. [Analyzing Results](#9-analyzing-results)
10. [Troubleshooting](#10-troubleshooting)

---

## 1. Prerequisites

### Required Software

```bash
# Python 3.8+ with required packages
pip install numpy pandas h5py matplotlib

# Optional but recommended for sensitivity analysis
pip install SALib
```

### Required Files

1. **Working OpenWQ model setup** - A test case that runs successfully
2. **Observation data** - CSV file with measured concentrations
3. **Either:**
   - **Docker** (for local runs) - Container `docker_openwq` running
   - **Apptainer** (for HPC runs) - `.sif` image file available

### Verify Docker Setup (Local)

```bash
# Check Docker container is running
docker ps | grep openwq

# If not running, start it:
cd /path/to/openwq/containers
docker-compose up -d
```

### Verify Apptainer Setup (HPC)

```bash
# Check Apptainer/Singularity is available
apptainer --version
# or
singularity --version

# Verify your .sif file exists
ls -la /path/to/openwq.sif
```

---

## 2. Installation Verification

Run the test suite to verify the framework is working:

```bash
cd openwq/supporting_scripts/Calibration
python test_calibration_framework.py
```

**Expected output:**
```
============================================================
 Test Summary
============================================================
  [PASS] Module Imports
  [PASS] DDS Optimizer
  [PASS] Morris Screening
  [PASS] Checkpoint Manager
  [PASS] Parameter Handler
  [PASS] Model Runner
  [PASS] Results Analyzer

  Total: 7/7 tests passed

  All tests PASSED!
  The calibration framework is ready to use.
```

If any tests fail, check the error messages and verify your Python environment.

---

## 3. Directory Structure Setup

Create a calibration workspace with this structure:

```
calibration_workspace/
├── my_calibration.py          # Your calibration config (from template)
├── observations.csv           # Your observation data
├── evaluations/               # Created automatically - model runs
├── results/                   # Created automatically - output files
└── checkpoints/               # Created automatically - restart files
```

**Commands:**
```bash
# Create workspace
mkdir -p /path/to/calibration_workspace
cd /path/to/calibration_workspace

# Copy configuration template
cp /path/to/openwq/supporting_scripts/Calibration/calibration_config_template.py my_calibration.py
```

---

## 4. Preparing Observation Data

You have two options for preparing observation data:

### Option A: Manual CSV File

Create a CSV file with your observation data. Required columns:

| Column | Description | Example |
|--------|-------------|---------|
| `datetime` | Timestamp (ISO format) | `2010-06-01 00:00:00` |
| `reach_id` | River reach ID (must match model) | `1200014181` |
| `species` | Chemical species name | `NO3-N` |
| `value` | Measured concentration | `2.50` |
| `units` | Concentration units | `mg/l` |

**Example `observations.csv`:**
```csv
datetime,reach_id,species,value,units,source,uncertainty,quality_flag
2010-06-01 00:00:00,1200014181,NO3-N,2.50,mg/l,USGS_station_A,0.25,GOOD
2010-06-01 00:00:00,1200014181,NH4-N,0.15,mg/l,USGS_station_A,0.02,GOOD
2010-06-15 00:00:00,1200014181,NO3-N,2.80,mg/l,USGS_station_A,0.28,GOOD
2010-07-01 00:00:00,1200014181,NO3-N,3.20,mg/l,USGS_station_A,0.32,GOOD
```

**Important:**
- `reach_id` must match the reach IDs in your model output HDF5 files
- `species` must match exactly the species names in your BGC configuration
- Use consistent units throughout (typically `mg/l` or `MG/L`)

### Option B: GRQA Database Extraction (Recommended for Large-Scale Calibration)

The framework can automatically download and process data from the **Global River Water Quality Archive (GRQA)** database. This is ideal for large-scale calibrations.

**Step 4B.1: Enable GRQA in your configuration**

```python
# Enable automatic GRQA extraction
use_grqa = True
```

**Step 4B.2: Configure GRQA settings**

```python
grqa_config = {
    # River network shapefile for spatial matching
    # (bounding box is automatically derived from shapefile extent)
    "river_network_shapefile": "/path/to/river_network.shp",

    # Column in shapefile containing reach IDs
    "reach_id_column": "seg_id",

    # Time period
    "start_date": "2000-01-01",
    "end_date": "2020-12-31",

    # Maximum distance to match stations to reaches
    "max_station_distance_m": 500,

    # Map GRQA parameters to model species
    "species_mapping": {
        "NO3": "NO3-N",
        "NH4": "NH4-N",
        "TN": "TN",
        "PO4": "PO4-P",
        "TP": "TP",
    },
}
```

**Step 4B.3: Run GRQA extraction**

```bash
# Extract only (without calibration)
python my_calibration.py --extract-grqa-only

# Or run calibration (extraction happens automatically)
python my_calibration.py
```

**GRQA Species Mapping Reference:**

| GRQA Parameter | Description | Typical Model Species |
|----------------|-------------|----------------------|
| NO3 | Nitrate | NO3-N |
| NH4 | Ammonium | NH4-N |
| TN | Total Nitrogen | TN |
| NO2 | Nitrite | NO2-N |
| PO4 | Orthophosphate | PO4-P |
| TP | Total Phosphorus | TP |
| DO | Dissolved Oxygen | DO |
| BOD | Biochemical Oxygen Demand | BOD |
| DOC | Dissolved Organic Carbon | DOC |
| TSS | Total Suspended Solids | TSS |

**GRQA Dependencies:**

```bash
pip install geopandas requests shapely
```

### Calibration Stations Shapefile

For both CSV and GRQA observation sources, a **calibration stations shapefile** is automatically generated containing:

- Station name/ID
- Corresponding spatial ID (reach_id for mizuRoute, hruId for SUMMA)
- Parameters available at each station
- Number of observations per parameter
- Total observations per station

**Output files:**
```
observation_data/
├── calibration_observations.csv              # Formatted observation data
├── calibration_observations_stations.shp     # Shapefile for GIS visualization
├── calibration_observations_stations.geojson # GeoJSON (easier to inspect)
└── calibration_observations_summary.txt      # Statistics summary
```

**Note for CSV observations:**
When using your own CSV, also configure the river network shapefile for geometry:
```python
csv_river_network_shapefile = "/path/to/river_network.shp"
csv_reach_id_column = "seg_id"
```

---

## 5. Creating Your Calibration Configuration

Edit `my_calibration.py` with your specific settings:

### Step 5.1: Set Paths

```python
# =============================================================================
# PATH CONFIGURATION
# =============================================================================
base_model_config_dir = "/path/to/openwq/supporting_scripts/Model_Config"
test_case_dir = "/path/to/your/test_case"  # Contains openwq_in, mizuroute_in, etc.
calibration_work_dir = "/path/to/calibration_workspace"
observation_data_path = "/path/to/calibration_workspace/observations.csv"
```

### Step 5.2: Configure Container Runtime

**For Docker (local):**
```python
container_runtime = "docker"
docker_container_name = "docker_openwq"
docker_compose_path = "/path/to/openwq/containers/docker-compose.yml"

# Executable settings
executable_name = "mizuroute_lakes_openwq_Release"
executable_args = ""  # No flags - file manager is positional argument
executable_full_path = "/code/openwq_code/.../bin/mizuroute_lakes_openwq_Release"
file_manager_path = "/code/openwq_code/.../mizuroute_in/settings/mizuroute.control"

# Command template (mpirun -np 2 required for mizuRoute domain decomposition)
command_template = (
    "cd {eval_dir} && mpirun --allow-run-as-root -np 2 "
    "-x master_json {exec_path} {file_manager}"
)
```

**For Apptainer (HPC):**
```python
container_runtime = "apptainer"
apptainer_sif_path = "/path/to/openwq.sif"
apptainer_bind_path = "/scratch/user/openwq_code:/code"

# Same executable/command settings as Docker
executable_full_path = "/code/openwq_code/.../bin/mizuroute_lakes_openwq_Release"
file_manager_path = "/code/openwq_code/.../mizuroute_in/settings/mizuroute.control"
command_template = (
    "cd {eval_dir} && mpirun --allow-run-as-root -np 2 "
    "-x master_json {exec_path} {file_manager}"
)
```

**Run Control:**
```python
# Set to False to only validate/prepare files without running calibration
run_calibration_flag = True
```

### Step 5.3: Define Parameters to Calibrate

```python
calibration_parameters = [
    # BGC rate constant (example: nitrification rate in Full N Cycle)
    # IMPORTANT: Check YOUR openWQ_MODULE_NATIVE_BGC_FLEX.json for exact
    # framework name, reaction number, key case, and parameter name!
    {
        "name": "k_nitrification",
        "file_type": "bgc_json",
        "path": ["CYCLING_FRAMEWORKS", "FULL_N_CYCLE", "3", "PARAMETER_VALUES", "k_nitrif1"],
        "initial": 0.15,
        "bounds": (0.01, 2.0),
        "transform": "log"  # Use log-space for rate constants
    },

    # Source/sink scaling factor
    {
        "name": "fertilizer_scale",
        "file_type": "ss_csv_scale",
        "path": {"species": "all"},
        "initial": 1.0,
        "bounds": (0.1, 5.0),
        "transform": "linear"
    },

    # Add more parameters as needed...
]
```

**Finding the correct `path` for BGC parameters:**
1. Open your `openWQ_MODULE_NATIVE_BGC_FLEX.json`
2. Navigate to the parameter you want to calibrate
3. The path is the sequence of JSON keys: `["CYCLING_FRAMEWORKS", "cycle_name", "reaction_number", "parameter_values_key", "param_name"]`
4. Note: the parameter values key is typically `"PARAMETER_VALUES"` (uppercase) — check your specific JSON file!

### Step 5.4: Configure Optimization Settings

```python
# Algorithm settings
algorithm = "DDS"           # Recommended for expensive models
max_evaluations = 300       # Start with 200-500

# Objective function
objective_function = "KGE"  # Kling-Gupta Efficiency (recommended)

# Target species and locations
calibration_targets = {
    "species": ["NO3-N", "NH4-N"],      # Species to calibrate against
    "reach_ids": "all",                  # Or list specific: [1200014181, 200014181]
    "compartments": ["RIVER_NETWORK_REACHES"]
}

# Random seed for reproducibility
random_seed = 42
```

### Step 5.5: (Optional) Configure Sensitivity Analysis

For calibrations with many parameters (10+), run sensitivity analysis first:

```python
run_sensitivity_first = True
sensitivity_method = "morris"
sensitivity_morris_trajectories = 10
sensitivity_morris_levels = 4
sensitivity_threshold = 0.1  # Parameters with mu_star < 10% of max are non-influential
```

---

## 6. Running Calibration (Docker - Local)

### Step 6.1: Verify Docker is Running

```bash
docker ps | grep openwq
# Should show: docker_openwq   Up ...
```

### Step 6.2: Run Calibration

```bash
cd /path/to/calibration_workspace

# Normal run
python my_calibration.py

# Dry run (validate configuration without running model)
python my_calibration.py --dry-run

# Sensitivity analysis only
python my_calibration.py --sensitivity-only
```

### Step 6.3: Resume Interrupted Calibration

If calibration is interrupted, resume from the last checkpoint:

```bash
python my_calibration.py --resume
```

---

## 7. Running Calibration (Apptainer - HPC)

### Step 7.1: Update Configuration for HPC

```python
# Container runtime
container_runtime = "apptainer"
apptainer_sif_path = "/scratch/user/openwq/openwq.sif"
apptainer_bind_path = "/scratch/user/openwq_code:/code"

# HPC settings
hpc_enabled = True
hpc_scheduler = "slurm"       # or "pbs"
hpc_partition = "standard"    # Your cluster partition
hpc_walltime = "24:00:00"     # Per evaluation
hpc_nodes = 1
hpc_tasks_per_node = 4
hpc_memory = "8G"
hpc_max_concurrent_jobs = 50  # Limit concurrent jobs
```

### Step 7.2: Transfer Files to HPC

```bash
# Copy calibration workspace to HPC
rsync -avz /local/calibration_workspace/ user@hpc:/scratch/user/calibration/

# Copy observations
scp observations.csv user@hpc:/scratch/user/calibration/
```

### Step 7.3: Submit Job

**Option A: Interactive mode (for testing)**
```bash
# SSH to HPC
ssh user@hpc

# Load modules
module load python/3.9
module load apptainer  # or singularity

# Run calibration
cd /scratch/user/calibration
python my_calibration.py
```

**Option B: Batch submission**

Create a wrapper script `run_calibration.sh`:
```bash
#!/bin/bash
#SBATCH --job-name=openwq_calib
#SBATCH --partition=standard
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --output=calibration_%j.out
#SBATCH --error=calibration_%j.err

module load python/3.9
module load apptainer

cd /scratch/user/calibration
python my_calibration.py
```

Submit:
```bash
sbatch run_calibration.sh
```

### Step 7.4: Monitor HPC Jobs

```bash
# Check job status
squeue -u $USER

# View SLURM logs
tail -f calibration_*.out

# Check evaluation progress
ls -la evaluations/ | wc -l
```

---

## 8. Monitoring Progress

### Console Output

During calibration, you'll see progress updates:

```
[INFO] Starting calibration with DDS algorithm
[INFO] Max evaluations: 300
[INFO] Number of parameters: 5

[INFO] Eval 1/300: objective = 0.4523
[INFO] Eval 2/300: objective = 0.3891 (new best!)
[INFO] Eval 3/300: objective = 0.4102
...
[INFO] Eval 50/300: objective = 0.1234 (new best!)
```

### Checkpoint Files

The framework automatically saves checkpoints after each evaluation:

```
calibration_workspace/
├── calibration_state.json     # Current state (can view with text editor)
├── calibration_history.pkl    # Full history (Python pickle)
└── rng_state.pkl              # Random state (for exact reproducibility)
```

View current best parameters:
```bash
cat calibration_state.json | python -m json.tool
```

---

## 9. Analyzing Results

### Output Files

After calibration completes, results are in the `results/` directory:

```
results/
├── best_parameters.json         # Optimal parameter values
├── calibration_history.json     # All evaluations
├── parameter_definitions.json   # Parameter metadata & bounds
├── matched_data.csv             # Observation-model matched pairs (+ discharge_m3s, m3/s, with save_discharge)
├── calibration_report.html      # Interactive HTML report (per-variant)
├── sensitivity_results.json     # Sensitivity analysis (if run)
└── performance_plots/           # Time series & scatter plots
```

If multiple variants are calibrated for the same basin, a consolidated report is also generated:

```
basin_reports/
└── basin_report_{basin_id}.html  # Multi-variant comparison report
```

### Interactive HTML Reports

Calibration automatically generates **self-contained HTML reports** with interactive diagnostics. No extra steps needed — reports appear when calibration completes.

**Per-Variant Report** (`calibration_report.html`):
- **6 Interactive Plotly.js Charts**: Convergence, parameter evolution, time series (obs vs sim), scatter plot, residuals, sensitivity ranking
- **Best Parameters Table**: Optimal values with initial, bounds, transform, type, and position-in-range bar
- **Per-Species Metrics**: KGE, NSE, RMSE, PBIAS per target species
- **Dark/Light Theme Toggle**: Switch between visual themes
- **Sidebar Navigation**: Jump to sections with scroll-spy

**Per-Basin Report** (`basin_report.html`):
- **Variant Comparison Table**: Side-by-side KGE badges per species, color-coded by performance
- **Per-Variant Detail Cards**: Full parameter tables for each variant
- **Auto-Discovery**: Scans sibling `workspace_{basin_id}_{variant}` directories

### Interactive Basin Maps

Reports include embedded **Leaflet.js** maps with:
- **HRU polygons** colored by area (click for attributes)
- **River network** styled by Strahler order
- **Observation station markers** with popup info
- **3 basemaps**: CARTO Light, OpenTopoMap, Esri Satellite
- **Basin info grid**: HRUs, reaches, area, network length, max order, stations

Maps require GeoPackage files (`*_basinHru.gpkg`, `*_riverNetwork.gpkg`) in a `shapefiles/` directory. The `fiona` package must be installed (`pip install fiona`).

### View Best Parameters

```bash
cat results/best_parameters.json
```

```json
{
  "k_nitrification": 0.0234,
  "fertilizer_scale": 1.45,
  "best_objective": 0.1234
}
```

### Generate Additional Plots

```python
from calibration_lib.postprocessing import ResultsAnalyzer

analyzer = ResultsAnalyzer(results_dir="results/")

# Convergence plot
analyzer.plot_convergence(output_path="convergence.png", show=True)

# Parameter evolution
analyzer.plot_parameter_evolution(output_path="param_evolution.png", show=True)

# Full HTML report
analyzer.generate_html_report(output_dir="results/")
```

### Generate Basin Report Manually

```python
from calibration_lib.postprocessing import generate_basin_report

# Provide results from each completed variant
basin_report_path = generate_basin_report(
    basin_id="CAN_01AM001_meso",
    variant_results={
        "A": {"results_dir": "/path/to/workspace_A/results", "calibration_parameters": [...]},
        "B": {"results_dir": "/path/to/workspace_B/results", "calibration_parameters": [...]},
    },
    output_dir="/path/to/basin_reports",
    shapefile_dir="/path/to/shapefiles",        # Optional: for basin map
    observation_data_path="/path/to/obs.csv",    # Optional: for station markers
)
```

### Apply Best Parameters to Model

Copy the best parameters to your model configuration:

1. Open `results/best_parameters.json`
2. Manually update your BGC/sorption/sediment JSON files with the optimal values
3. Or use the parameter handler to apply them programmatically

---

## 10. Troubleshooting

### Common Issues

#### "Container not found" error

**Docker:**
```bash
# Start the container
cd /path/to/openwq/containers
docker-compose up -d

# Verify it's running
docker ps
```

**Apptainer:**
```bash
# Verify SIF file exists
ls -la /path/to/openwq.sif

# Test it runs
apptainer exec /path/to/openwq.sif echo "Container works!"
```

#### "No observations loaded" error

- Check `observation_data_path` is correct
- Verify CSV format matches expected columns
- Ensure `species` names match exactly (case-sensitive)
- Verify `reach_id` values exist in model output

#### Model runs but objective is NaN or Inf

- Check model output HDF5 files are being created
- Verify observation datetime range overlaps with model output
- Check units match between observations and model

#### HPC jobs fail immediately

```bash
# Check SLURM logs
cat slurm_logs/array_*.err

# Common issues:
# - Module not loaded (add module load commands)
# - Path not found (check bind paths)
# - Memory exceeded (increase hpc_memory)
```

#### Calibration stuck at same objective

- Increase `max_evaluations`
- Widen parameter `bounds`
- Try different `initial` values
- Increase perturbation factor `r` in DDS (default 0.2)

### Getting Help

1. Check the test script: `python test_calibration_framework.py`
2. Enable verbose logging in your config: `logging_level = "DEBUG"`
3. Review the RST documentation in `wikipage/source/4_2_2_Calibration.rst`

---

## Quick Reference

### Command Line Options

```bash
python my_calibration.py                          # Normal calibration run
python my_calibration.py --resume                 # Resume from checkpoint
python my_calibration.py --dry-run                # Validate config only
python my_calibration.py --sensitivity-only       # Run sensitivity analysis only
python my_calibration.py --prepare-obs-only       # Prepare observation data only (Section 1B)
```

### Recommended Workflow

1. **Start small**: 50-100 evaluations with 2-3 parameters
2. **Verify setup**: Check outputs are created correctly
3. **Run sensitivity**: Identify influential parameters
4. **Full calibration**: 300-500 evaluations on influential parameters
5. **Validate**: Run model with optimized parameters, compare to observations

### Typical Runtime Estimates

| Model Runtime | Evaluations | Total Time |
|--------------|-------------|------------|
| 5 min | 300 | ~25 hours |
| 15 min | 300 | ~75 hours |
| 30 min | 300 | ~150 hours |

For long calibrations, use HPC with job arrays to run evaluations in parallel.

## 11. Sub-basin cascade calibration (upstream to downstream)

Available for models with a routed river network (mizuRoute alone, a SUMMA to
mizuRoute chain, or SUMMA with internally coupled mizuRoute, whose network is read
from the TOML named by `mizuroute_config_path`). The option is switched on in the
configuration report, **Targets tab, card "Sub-basin cascade calibration"**:

1. The card lists the stations found in the observations, the zone each one
   defines (the reaches above the station and below the stations further upstream,
   with the land units draining to them), its area, and the calibration order
   (level). Stations with few observations are proposed as validation points; the
   role can be changed per station.
2. Tick *Calibrate sub-basins in cascade*, choose the zone-specific parameters (the
   others keep one global value), the evaluations per stage and what the ungauged
   zone inherits, then download the script as usual. Every eligible parameter is
   ticked by default, so each zone is calibrated with its own values. Eligible are
   the reaction-network rates, the load scale and the within-year shape of the
   loads (the 12 monthly multipliers of `lulc_loads_dynamic_shape = "monthly"`, or
   the harmonic amplitude and phase). Climate response, sediment and lateral
   exchange parameters have one value per domain in openWQ and stay global. A
   parameter searched on a log scale keeps it for its zone values.
   The monthly load multipliers of each zone start from the observed seasonal
   cycle at its station (smoothed, scaled by the station's bias in the global
   stage); set `load_shape_start: "global"` to start from the global-stage values.
3. `python <run>.py --clean` runs the stages inside the work directory:
   `stage_00_global/` (one value per parameter, all target stations), then one
   `stage_NN_levelL/` per level (zone values free, upstream zones frozen, scored at
   the stations of the level), and optionally `stage_NN_polish/`. `--resume` continues
   the interrupted stage; `--report` adds a *Sub-basins* section with the fit of every
   station after each stage and the calibrated value per zone.

Zone values are Layer-1 `per_class` values on the `wq_zone` attribute (tables in
`<work_dir>/wq_zones/`), so they combine with the Machine Learning tab; in the
internally coupled SUMMA + mizuRoute model the HRU table drives the land
compartments and the reach table the river compartment (their cell indices
overlap, so the rows carry explicit compartment indices read from
`openwq_out/openwq_compartments.json`); a parameter
already regionalized there is left to the ML mapping. Layer-2 closures keep one set
of weights for the domain. The within-year load shape varies in time, so its zone
values multiply the load rows of the zone's own cells instead of a per-cell map
(cells outside the zones keep the global shape). A frozen zone keeps its values in
every land unit (all land compartments) and every reach that drains to its station.
The objective of a stage is pooled over the stations of
that level; `wq_zones/cascade_summary.json` holds the per-station values.

**Zone search** (`cascade["zone_search"]`, report: *Search of a level's zones*).
`"pooled"` (the default of older scripts) runs one search over every zone value of
the level, scored on the level's stations pooled. `"separable"` (the report's
default) uses that the zones of a level drain to different stations and none is
upstream of another: every run carries a candidate for EVERY zone of the level, and
each zone keeps its values when its OWN station's objective improves
(`SeparableParallelDDS`). One run therefore advances all zones of the level, and a
low-concentration station counts as much as a high one. The combined best (blocks
taken from different runs) is run once at the end of the stage, so its series and
fit are on disk. Each evaluation writes `station_objectives.json` (the per-station
objective), which also lets `--resume` rebuild every zone's best. A zone whose
parameters reach no load row (e.g. smaller than the land units that carry the
loads) cannot change anything: make its station a *validation* station.

**Zones only** (`cascade["zone_only"]`, report: tick *zones only* next to a zone
parameter): the parameter is held at its initial value in the global stage and is
free per zone in the level stages - e.g. the annual load scale when per-class load
coefficients set the global magnitudes (otherwise the scale could undo bounds put
on the class coefficients).

For LISFLOOD, whose HDF5 output holds only the river cells it was asked to write,
the zone values of the load scale also multiply the zone's load rows (a per-cell map
built from the output's cell ids would not reach the land cells holding the loads).

## 12. Parallel DDS with a shared best (PDDS), convergence stop, batch-job time limit

`algorithm = "PDDS"` (report: *DDS parallel, shared best*) runs `n_parallel` model
runs at once; every run, as soon as it is scored, perturbs the CURRENT BEST of the
whole search (the parallel DDS of OSTRICH), with the DDS perturbation schedule over
the whole budget. The first wave is the initial point plus random starts. Compare
`DDS_PARALLEL`, whose chains never share (each gets `max_evaluations / n_parallel`
steps): with long model runs and few rounds PDDS converges much further for the
same cost. Runs finish in any order, so a PDDS search is reproducible in
distribution, not bit for bit.

* **Convergence stop** (`convergence_tol`, `convergence_window`; report:
  *Convergence stop*): the search ends when the best objective (each zone's own, in
  a separable stage) improved by less than `convergence_tol` over the last
  `convergence_window` evaluations (default 2 x `n_parallel`). The evaluation
  budget is then only a cap. A converged search is complete: `--resume` does not
  top it up.
* **Batch-job time limit** (`stop_before_job_end`, on by default): on SLURM no run
  is started that, judging by the runs so far (their 90th percentile), would not
  finish before the job's end (`SLURM_JOB_END_TIME`, else `squeue`; or
  `OWQ_JOB_END_EPOCH`) minus `OWQ_JOB_END_RESERVE_MIN` (45) minutes for the
  end-of-stage work. The search then stops cleanly, writes
  `results/STOPPED_FOR_TIME.txt`, the cascade stops after that stage, and the run
  script exits with code 75. `--resume` continues it (and removes the marker); the
  perturbation schedule continues where it stopped.
* **Follow-up jobs** (report, Execution tab: *Automatic follow-up jobs*): the
  `.sbatch` submits ONE follow-up job with `--resume` when it ends before the
  calibration is finished (exit 75, or 30 min before the wall limit through
  `#SBATCH --signal=B:USR1@1800`), at most N in all; a calibration that failed is
  never resubmitted. A finished run script writes `CALIBRATION_COMPLETE.txt` next to
  itself; a later `--resume` then stops at once.
* **Continuing a run that is already on the cluster** (report, HPC steps: *3.6 -
  Continue a run that is already on the cluster*): after changing a setting that a
  continuation can take (more evaluations, a final polish added to a finished
  sub-basin cascade, a longer wall time), save the run script and the `.sbatch`
  again and use step 3.6 instead of 3.3-3.5. It copies ONLY those two files (the
  evaluations, results and logs on the cluster stay as they are; the two files it
  replaces are kept as `*.before_<date>`), re-points their paths as step 3.4 does,
  moves `CALIBRATION_COMPLETE.txt` aside when the run had finished, and submits with
  `OWQ_RUN_MODE=--resume`. Steps 3.3 and 3.5 are for a first submission: 3.3 copies
  the whole local folder over the cluster's, and 3.5 starts a fresh run (`--clean`).
  Use 3.6 only when no job of that calibration is running or queued.
* **Pack jobs**: each line of *Run scripts of the other calibrations* may end with
  `WORKERS MAX` - its parallel runs while the whole pack runs, and the most it may
  use (memory) once others have finished. Every job gives the cores of the finished
  calibrations to the ones still running (`OWQ_N_PARALLEL` overrides `n_parallel`
  of a run script).
