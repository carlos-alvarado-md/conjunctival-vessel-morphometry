# Bulbar conjunctival vessel morphometry (Fiji/ImageJ macros)

Fiji macros used to quantify vessel density (VD), vessel length density (VLD) and fractal dimension (FD) of the inferior bulbar conjunctiva on slit-lamp photographs, as described in:

> [Authors]. Bulbar Conjunctival Vessel Density on Slit-Lamp Photographs and Its Association With Systemic and Ocular Characteristics. *Transl Vis Sci Technol*. [year; volume; article]. doi: [pending]

## Requirements

- Fiji (tested with ImageJ 1.54p) on Windows.
- Tubeness plugin (included in Fiji; if missing: Help > Update... > Manage update sites > enable "Fiji").
- Enhance Local Contrast (CLAHE) and Fractal Box Count are included in Fiji.

## Files

| File | Use |
|---|---|
| `macro1_save_image_roi.ijm` | Saves the open image as `.tif` and the active ROI as `.roi` with the same base name. |
| `macro2_batch_vessel_morphometry.ijm` | Batch segmentation and morphometry of all `.tif` + `.roi` pairs in a folder. |

## Workflow

### Step 1. Calibration and ROI (one image at a time)

1. Open the primary gaze photograph and set the scale with the white-to-white diameter of that eye (Analyze > Set Scale, "Global").
2. Open the inferior gaze photograph of the same eye.
3. With the polygon tool, trace the superior border along the inferior limbus, draw a 4 mm side from each end and join their lower ends. Extend the limbal curve as far as possible while the ROI contains only bulbar conjunctiva (no cornea, eyelid margin or lashes).
4. Run `macro1_save_image_roi.ijm` and select the output folder.

### Step 2. Batch analysis

1. Run `macro2_batch_vessel_morphometry.ijm`.
2. Select the input folder (`.tif` + `.roi` pairs) and an output folder.
3. Images without a matching `.roi` are skipped and listed in the Log window.

All parameters are defined at the top of Macro 2. They were adjusted during development on several images from different eyes and then kept fixed for every image in the study. Eyes with poor image quality were excluded by visual inspection, not by the macro.

Messages in the Log window and output column names are in Spanish (e.g., *Imagen* = image, *AVISO* = warning, *SIN ROI - omitido* = no ROI, skipped).

## Outputs (per image)

| Output | Content |
|---|---|
| `Resultados_Vasculares.csv` | Image, ROI area (px²), VD (%), VLD (%), FD |
| `Parametros_QC.csv` | Parameters and internal values used, % dark (<60) and saturated (≥250) pixels inside the ROI, % of mask removed outside the ROI |
| `<name>_binary.tif` | Vessel mask cleared outside the ROI |
| `<name>_skeleton.tif` | Skeletonized mask |
| `<name>_pre.tif` | Illumination-corrected log-ratio image |
| `<name>_overlay.jpg` | Vessel contours (cyan) and ROI (green) over the original photograph |

Images with VD > 30% are flagged in the Log window for visual review.

## Processing summary (Macro 2)

1. Green channel; CLAHE (block 127, 256 bins, slope 2.0); Gaussian blur (σ = 1 px).
2. Rolling-ball background (radius 50 px, light background); image expressed as ln(background/pixel).
3. Local noise map (high-pass σ = 2 px, window σ = 30 px); weight W = min[1, (N₀/N)^0.75].
4. Tubeness at σ = 1.0, 1.5, 2.5 and 4.0 px, each normalized by its 75th percentile inside the ROI; maximum across scales × W.
5. Hysteresis inside the ROI: seeds ≥ 3.5, growth ≥ 2.0, log-ratio contrast ≥ 0.04.
6. Object filter: ≥ 300 px, or ≥ 60 px with circularity ≤ 0.35.
7. Caliber recovery: growth up to 4 px per side into pixels ≥ 50% of the local vessel maximum (radius 6 px).
8. VD = vessel px / ROI px × 100; VLD = skeleton px / ROI px × 100; FD by box counting (2–64 px).

## License

MIT License. See `LICENSE`.

## Citation

If you use these macros, please cite the article above.
