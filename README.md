# SPACE: Spatial Pattern Analysis using Closest Events

**Are two things in your microscopy image closer together, or farther apart, than you'd expect by chance?** SPACE answers that question with one number per image. It also gives you plots that show *at what distances* the relationship holds, and a statistical test for whether the arrangement differs from random.

SPACE works on binary masks: one mask for each of two labeled structures, such as two proteins, an organelle and a protein, or two cell types. It works in 2D or 3D, on one image or on hundreds. You only need to be able to load images into MATLAB and call a function. No knowledge of spatial statistics is needed.

SPACE is described in detail in [Soltisz, Craigmile & Veeraraghavan, *Microscopy and Microanalysis*, 2024](https://doi.org/10.1093/mam/ozae022). Please [cite it](#citation) if SPACE contributes to your work.

![Example images: dispersed, independent and aggregated patterns](https://raw.githubusercontent.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events/main/docs/images/example_masks.png)
*Three synthetic images of patterns X (red) and Y (green). Left: Y avoids X (dispersed). Middle: Y ignores X (independent). Right: Y clusters around X (aggregated). Yellow pixels contain both patterns.*

---

## Contents
- [What's in this repository](#whats-in-this-repository)
- [Requirements and installation](#requirements-and-installation)
- [Quick start](#quick-start)
- [How SPACE works](#how-space-works)
- [Reading the results](#reading-the-results)
- [Many images and group comparisons](#many-images-and-group-comparisons)
- [Preparing your images](#preparing-your-images)
- [Common questions and pitfalls](#common-questions-and-pitfalls)
- [Citation](#citation)
- [Authorship and license](#authorship-and-license)

---

## What's in this repository

| Folder | What it does |
|---|---|
| [`SPACE/`](SPACE) | **The main tool.** `SPACE` analyzes one image. `SPACE_batch` summarizes many. `plot_SPACE` and `plot_phase_diagram` draw the results. `ttest2w` compares groups. Three example scripts (`example_single`, `example_batch`, `example_compare_groups`) run on built-in synthetic data. See the [SPACE README](SPACE/README.md) for every output field. |
| [`Isotropic Replacement/`](Isotropic%20Replacement) | Fixes 3D images whose z-steps are larger than their x/y pixels, a common case in confocal stacks, so that distances are measured correctly. See [its README](Isotropic%20Replacement/README.md). |
| [`Synthetic Image Generation/`](Synthetic%20Image%20Generation) | Makes synthetic two-pattern images with a tunable relationship. Useful for learning SPACE and for testing an analysis pipeline. See [its README](Synthetic%20Image%20Generation/README.md). |
| [`tests/`](tests) | Automated tests. Run `runtests("tests/test_SPACE.m")` to check your installation. |

---

## Requirements and installation

**Requirements**
- MATLAB **R2021b or later**. `SPACE.m` on its own runs on R2019b or later. File Exchange can't list this requirement, so it is stated here.
- [Image Processing Toolbox](https://www.mathworks.com/products/image.html)
- [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html)
- Windows, macOS, or Linux

**Installation**
1. Get the code. Use one of these:
   - In MATLAB, open **Add-Ons → Get Add-Ons**, search for "SPACE Spatial Pattern Analysis", and click **Add**.
   - Or, on this page, click **Code → Download ZIP** and unzip it anywhere.
2. If you downloaded the ZIP, add the folders to the MATLAB path by running this in the Command Window:
   ```matlab
   addpath(genpath("C:\path\to\SPACE---Spatial-Pattern-Analysis-using-Closest-Events"))
   savepath  % optional: remember the path for future sessions
   ```
3. Optional check: `runtests("tests/test_SPACE.m")`, run from the repository folder, should report all tests passed.

---

## Quick start

**Try it on built-in data.** In MATLAB, go to the `SPACE` folder and run:
```matlab
example_single
```
The first run generates synthetic example data, analyzes one image, prints a summary table, and draws the figures shown [below](#reading-the-results).

**Analyze your own image.** You need one binary mask per structure: a logical matrix where `true` marks pixels belonging to that structure (see [Preparing your images](#preparing-your-images)).
```matlab
% 1. Load or create your masks (here: simple thresholding of two channels)
img = imread("my_cell.tif");            % e.g. a 2-channel image
X_mask = imbinarize(img(:, :, 1));       % structure X, e.g. protein A
Y_mask = imbinarize(img(:, :, 2));       % structure Y, e.g. protein B
pixelSize = 0.1;                         % real-world pixel size, e.g. micrometers

% 2. Run SPACE in both directions
Results_XY = SPACE(X_mask, Y_mask, [], pixelSize);   % how X is arranged relative to Y
Results_YX = SPACE(Y_mask, X_mask, [], pixelSize);   % how Y is arranged relative to X

% 3. Look at the key numbers and the plots
Results_XY.Spatial_Association_Index      % between -1 and 1
Results_XY.Spatial_Association_pValue
plot_SPACE(Results_XY, Results_YX, Names=["A", "B"]);
```
To restrict the analysis to part of the image, such as one cell, pass a region-of-interest (ROI) mask as the third input in place of `[]`.

---

## How SPACE works

Think of every `true` pixel of mask X as an *event*. SPACE asks how far each X-event is from the **closest** Y-event, then compares those distances with what you'd see if X were scattered completely at random.

1. **Observed distances.** For every X pixel, SPACE measures the distance to the nearest Y pixel. The cumulative distribution of these distances is the *observed* curve. At each distance r, it gives the fraction of X that lies within r of Y.
2. **Random distances.** For every pixel in the image or region of interest, SPACE measures the distance to the nearest Y pixel. That's where X *could* have been, so this curve shows what X would look like if it were placed at random. Statisticians call this **complete spatial randomness**.
3. **Compare.** SPACE subtracts the random curve from the observed curve to get the **delta curve (ΔCDF)**. The value of the delta curve with the largest magnitude is the **spatial association index**. A two-sided Kolmogorov-Smirnov test of the two curves gives a **p-value**.

**Direction matters.** `SPACE(X, Y)` asks whether X sits near Y. `SPACE(Y, X)` asks whether Y sits near X. These can differ. For example, a few X spots that all touch a large Y structure give X→Y strongly positive, while most of Y is far from any X, so Y→X is weaker. Always run both directions.

---

## Reading the results

### Single image

`SPACE` returns a one-row table. The three numbers most people need:

| Field | Meaning |
|---|---|
| `Spatial_Association_Index` | Between **−1 and 1**. **Positive**: X is closer to Y than chance (aggregation or colocalization). **Near 0**: no relationship (random). **Negative**: X avoids Y (dispersion). The magnitude is the largest difference, at any distance, between the fraction of X observed within that distance of Y and the fraction expected by chance. |
| `Spatial_Association_pValue` | p-value of the test against complete spatial randomness. |
| `Spatial_Association_Verdict` | `true` if the p-value is at or below the significance level (`alpha`, default 0.05). |

The other fields hold the curves behind these numbers. [SPACE/README.md](SPACE/README.md) defines every field.

![Single-image SPACE results](https://raw.githubusercontent.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events/main/docs/images/example_single.png)
*Output of `plot_SPACE` for one image with aggregated patterns. **Top:** observed curve (solid) against random expectation (dashed). The observed curve rises faster, so X lies closer to Y than chance. **Bottom:** the delta curve (observed minus random). Its peak is the spatial association index, and the distance where it peaks is the scale at which the association is strongest. Here the X→Y index is 0.41 at about 0.5 µm: within 0.5 µm of Y there is 41 percentage points more of X than chance predicts.*

How to read the plots:
- **Observed curve above random curve:** more of X lies close to Y than chance predicts, which means aggregation.
- **Observed curve below random curve:** X is kept away from Y, which means dispersion.
- **Delta curve:** where it's positive or negative, and how far it extends, shows the *distance range* of the relationship. That is often more informative than the index alone.
- **Value at distance 0:** the observed curve's value at 0 is the fraction of X pixels that overlap Y.

### Phase diagram: both directions at once

Plotting the X→Y index against the Y→X index for each image puts every image in a quadrant:

| Quadrant | Interpretation |
|---|---|
| Upper right (+, +) | Mutual aggregation: each pattern sits near the other |
| Lower left (−, −) | Mutual dispersion: the patterns avoid each other |
| Upper left or lower right | Asymmetric: one pattern clusters near the other, but not the reverse |
| Near the center | No detectable relationship |

![Spatial association index phase diagram](https://raw.githubusercontent.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events/main/docs/images/example_phase_diagram.png)
*Output of `plot_phase_diagram` for three groups of 50 synthetic images. Each dot is one image. The groups separate cleanly into the dispersed, independent and aggregated regions.*

---

## Many images and group comparisons

Real experiments have many images per condition. The workflow is to run `SPACE` on each image, stack the rows into one table, and summarize the table with `SPACE_batch`:

```matlab
Results = table;
for i = 1:numel(X_masks)
    Results = [Results; SPACE(X_masks{i}, Y_masks{i}, ROI_masks{i}, pixelSize)];
end
Batch = SPACE_batch(Results);
Batch.Global_Spatial_Association_Index
Batch.Global_CSR_Verdict
```

`SPACE_batch` combines the per-image curves into a **weighted median curve with a 90% envelope**. Images with more events count more. If the envelope of the median delta curve sits entirely above or entirely below zero at some distance, the batch as a whole deviates from randomness (`Global_CSR_Verdict = true`). Blank images, or images where a structure is missing, are reported as `NaN` and skipped automatically, so one bad image never stops a batch.

![Batch SPACE results](https://raw.githubusercontent.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events/main/docs/images/example_batch_dis.png)
*Output of `plot_SPACE` for a batch of 50 images with dispersed patterns. Lines are weighted medians and shaded bands are envelopes. The delta curve's envelope stays below zero over a range of distances, so the batch shows significant dispersion.*

To **compare conditions** (e.g. control vs. treatment), compare the per-image indices with `ttest2w`, a t-test that weights each image by its event count. `example_compare_groups` runs the whole workflow on three groups and prints a table of p-values.

---

## Preparing your images

SPACE analyzes **masks**, not raw intensities, so results are only as good as your segmentation.

- **Masks.** Each mask is a `logical` matrix, 2D or 3D, with `true` for pixels of that structure. Create them however you normally segment: a threshold (`imbinarize`), a machine-learning segmenter, or a tool like Fiji/ImageJ or ilastik followed by `imread`. Both masks must have the same size. Numeric 0/1 images must be converted with `logical(...)`.
- **Region of interest (ROI).** If only part of the image is meaningful, such as the inside of a cell, pass an ROI mask. SPACE then ignores everything outside it, both for the observed distances and for the random expectation. This matters: counting empty background as places where X *could* have been makes patterns look more aggregated than they really are.
- **Pixel size.** Pass the real-world pixel size, e.g. `0.1` for 0.1 µm pixels, so that distances on the plots are in physical units. The index and the p-value do not depend on it.
- **3D stacks with thick z-steps.** If your z-step is larger than your x/y pixel size, distances are distorted. Run [`isotropic_replacement`](Isotropic%20Replacement) first, then pass its outputs to SPACE: the resampled masks, the resampled **ROI** (required), and the new pixel size. The [Isotropic Replacement example](Isotropic%20Replacement/example_script.m) shows the full pipeline.

---

## Common questions and pitfalls

**Why do I get `NaN`?** The analysis can't run when either mask is empty inside the ROI, or when a mask fills the entire ROI. SPACE returns `NaN` in those cases, rather than an error, so batch loops keep running.

**My p-values are tiny, like 1e-30. Is that real?** With thousands of pixels, even a small departure from randomness is statistically detectable. Neighboring pixels of the same object are also not independent, which makes pixel-level p-values optimistic. Treat the **index** (how strong the effect is) and the **distance range** on the delta curve (where it happens) as the main results. For conclusions about a condition, rely on the batch envelope or the group comparison across many images, not on a single image's p-value.

**Should X be the small structure or the big one?** Run both directions. They answer different questions (see [How SPACE works](#how-space-works)), and the [phase diagram](#phase-diagram-both-directions-at-once) shows them together.

**What's a "good" index?** There's no universal threshold. Compare against a control condition, or against synthetic data with a known relationship from `Synthetic Image Generation`.

**Does the order of optional inputs matter?** Yes: `SPACE(X, Y, ROI, pixelSize, alpha)`. Use `[]` to skip one, as in `SPACE(X, Y, [], 0.1)`.

---

## Citation

If SPACE contributes to your work, please cite:

> Andrew M. Soltisz, Peter F. Craigmile, Rengasayee Veeraraghavan. Spatial Pattern Analysis using Closest Events (SPACE)—A Nearest Neighbor Point Pattern Analysis Framework for Assessing Spatial Relationships from Digital Images. *Microscopy and Microanalysis*, 2024, ozae022. https://doi.org/10.1093/mam/ozae022

SPACE builds on the nearest-neighbor distribution functions of point pattern analysis (the G- and F-functions). Background: https://doi.org/10.1002/9780470057339.van007.

---

## Authorship and license

**Author**: Andrew M. Soltisz ([Google Scholar](https://scholar.google.com/citations?user=9WRwVjQAAAAJ&hl=en), [LinkedIn](https://www.linkedin.com/in/andrew-soltisz/))  
**Contact**: andysoltisz@gmail.com  
**Acknowledgements**: [Rengasayee Veeraraghavan](https://scholar.google.com/citations?user=Cplzy0sAAAAJ&hl=en), [Seth H. Weinberg](https://scholar.google.com/citations?user=ZIEaW3wAAAAJ&hl=en), [Peter F. Craigmile](https://scholar.google.com/citations?user=nFsOwZEAAAAJ&hl=en)  
**File Exchange**: https://www.mathworks.com/matlabcentral/fileexchange/129464-space-spatial-pattern-analysis-using-closest-events  
**Version history**: see [SPACE/README.md](SPACE/README.md#version-history).

Copyright (C) 2024–2026, Andrew Michael Soltisz. All rights reserved.  
Licensed under the BSD-3-Clause License found in [LICENSE.txt](LICENSE.txt).
