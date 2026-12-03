# Cardiac DMI

MATLAB reconstruction and viewer for cardiac deuterium metabolic imaging (²H DMI) with multi-echo bSSFP on Siemens scanners.
The pipeline separates water, fat/lactate and glucose by fitting the species model to the echoes. It can also correct B0 with a ¹H field map and overlay the metabolite maps on ¹H anatomy.

Jie Xiang, Yale MRRC

## Requirements

- MATLAB R2019b or newer
- Image Processing Toolbox (for DICOM)
- The `Reconstruction` folder next to the main files (it contains mapVBVD, the fat–water toolbox, GRAPPA tools and our own utilities)

## Quick start

```matlab
cd <this folder>
DMI_GUI
```

1. Choose the DMI raw data (`.dat`, required). Optionally add the ¹H field-map raw data (`.dat`) and a ¹H anatomical DICOM series.
2. Adjust the reconstruction parameters. The flip angle defaults to 60°, from our own coil calibration; the protocol value is not used.
3. Click **Run** to open the results viewer.

**Compare scans...** puts the overlays of several runs side by side, sorted by scan time. You can draw one ROI and get a time course of each species, which can be exported to CSV.

## Main files

| File | Purpose |
|---|---|
| `DMI_GUI.m` | Front end: data selection, parameters, run, compare |
| `DMI_runRecon.m` | Reconstruction: k-space → echo images → B0 map → species fit → overlay on ¹H |
| `DMI_viewer.m` | Results window with five tabs: raw echoes, field map, species maps, ¹H overlay, signal model / NSA |
| `DMI_compare.m` | Compares overlays across scans and plots an ROI time course |
| `DMI_signalModel.m` | bSSFP profiles and NSA, plotted against echo spacing and flip angle, with GRE and classic NSA references |
| `DMI_scanInfo.m` | Reads the scan date/time, duration and centre frequency from a twix file |
| `DMI_pipeline.m` | Original script version of the pipeline |
| `Reconstruction/utils/jie_xiang/bssfp_signal.m` | Multi-echo bSSFP signal model, including the spread of B0 within a voxel |

## Data

`Exams/<date>_<subject>_<study>/` holds `raw/` (Siemens twix `.dat`) and `dcm/` (¹H DICOM). Raw files over 100 MB are not in this repository (see `.gitignore`). `AHAdata.xlsx` lists the scans used.
