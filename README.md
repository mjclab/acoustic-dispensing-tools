# visualise_dispense_map.R

Generates 384-well plate visualisations from EDC Biosystems ATS100 
acoustic dispense map `.txt` files.  
Dispensed wells are coloured blue scaled to volume (nl);
empty wells are white; every well is separated by a thin black grid line.

## Input format

Tab-delimited `.txt` with at minimum these columns:

| Column | Type | Description |
|---|---|---|
| `T_Row` | integer 1–16 | Target plate row |
| `T_Column` | integer 1–24 | Target plate column |
| `Volume (nl)` | numeric | Volume dispensed |

Additional columns (`Source ID`, `S_Row`, `S_Column`) are read but ignored.

## Output

| File | When created |
|---|---|
| `<filename>.png` | One per `.txt` file, saved in the same folder |
| `<foldername>_sum_map.png` | One per folder that contains **more than one non-control** `.txt` file |

## Volume handling

Multiple dispense events targeting the **same well are summed** — both
within a single file and across files in the sum map.  No values are
silently replaced.

## Control files

Files whose names contain the word **control** (case-insensitive) receive
their own individual PNG but are **excluded from the sum map**.

## Usage

```r
source("visualise_dispense_map.R")

# Batch — all sub-folders under a root path
batch_visualise_dispense_maps("C:/data")            # skip existing PNGs
batch_visualise_dispense_maps("C:/data", force=TRUE) # regenerate all

# Single file
visualise_dispense_map("C:/data/AP1629/AP001629_B1001_edited.txt")
```

## Functions

| Function | Purpose |
|---|---|
| `read_dispense_map(path)` | Read + validate one `.txt` file |
| `build_plate_grid(df)` | Aggregate events to a full 16 × 24 grid |
| `plot_dispense_map(plate_df, out_path, title)` | Render and save PNG |
| `visualise_dispense_map(txt_path)` | Single-file pipeline |
| `build_combined_plate_grid(paths)` | Merge + sum grids from multiple files |
| `save_sum_map(folder, txt_paths, force)` | Build and save folder sum-map |
| `batch_visualise_dispense_maps(base_path, force)` | Recursive batch runner |

## Dependencies

- `ggplot2` ≥ 3.4 (use `size =` instead of `linewidth =` for older versions)
- `tools` (base R, no install needed)

## Output size

10 × 6 inches at 150 dpi.  Edit `ggsave()` arguments in
`plot_dispense_map()` to change.