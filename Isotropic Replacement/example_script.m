% EXAMPLE_SCRIPT Use isotropic_replacement to correct the spatial
% anisotropy of a 3-dimensional (3D) image stack (coarser sampling along z
% than along x and y), then analyze the corrected masks with SPACE.
%
% Requires the SPACE folder of this repository, which is added to the
% MATLAB path below.
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Isotropic Replacement
% Author: Andrew M. Soltisz
% Contact: andysoltisz@gmail.com
% GitHub: https://github.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events
% Publication: https://doi.org/10.1093/mam/ozae022
% Last Updated: December 2026
%
% Copyright 2026, Andrew Michael Soltisz. All rights reserved.
% This source code is licensed under the BSD-3-Clause License found in the
% LICENSE.txt file in the root directory of this source tree.
%
%
% -------------------------------------------------------------------------

%% Set up paths

thisFolder = fileparts(mfilename("fullpath"));
addpath(fullfile(thisFolder, "..", "SPACE"));

%% Load example data

% original pixel size in matrix dimension order (rows, columns, frames),
% i.e. (y, x, z), in micrometers
calibration_original = [0.024, 0.024, 0.15];

mask_channel1 = tiffreadVolume(fullfile(thisFolder, "example_image_channel1.tif"));
mask_channel2 = tiffreadVolume(fullfile(thisFolder, "example_image_channel2.tif"));
ROI_mask = true(size(mask_channel1)); % analyze the entire image

% show the original masks (channel 1 red, channel 2 green)
figure;
sliceViewer(overlay3D(mask_channel1, mask_channel2));
title("Original Anisotropic Masks");

%% Correct spatial anisotropy (both channels in one call)

[masks_isotropic, ROI_mask_isotropic, pixelSize_isotropic] = isotropic_replacement( ...
    {mask_channel1; mask_channel2}, ROI_mask, calibration_original);
mask_channel1_isotropic = masks_isotropic{1};
mask_channel2_isotropic = masks_isotropic{2};

fprintf("Image size: [%s] -> [%s] pixels; isotropic pixel size: %.4f micrometers\n", ...
    num2str(size(mask_channel1)), num2str(size(mask_channel1_isotropic)), pixelSize_isotropic);

figure;
sliceViewer(overlay3D(mask_channel1_isotropic, mask_channel2_isotropic));
title("Corrected Isotropic Masks");

%% Analyze the corrected masks with SPACE

% WARNING: the resampled ROI mask MUST be passed to SPACE. It marks which
% isotropic pixels correspond to pixels of the original image; without it,
% the empty pixels added by resampling are counted as random locations and
% the results are invalid.
Results_1 = SPACE(mask_channel1_isotropic, mask_channel2_isotropic, ROI_mask_isotropic, pixelSize_isotropic);
Results_2 = SPACE(mask_channel2_isotropic, mask_channel1_isotropic, ROI_mask_isotropic, pixelSize_isotropic);

plot_SPACE(Results_1, Results_2, Names=["Ch1", "Ch2"], Title="Isotropic Image SPACE Results");



%% Local Functions

function [rgb] = overlay3D(mask1, mask2)
% Combine two 3D masks into an M-by-N-by-P-by-3 uint8 RGB volume for
% sliceViewer, with MASK1 in red and MASK2 in green.

    rgb = zeros([size(mask1), 3], "uint8");
    rgb(:, :, :, 1) = uint8(mask1) * 255;
    rgb(:, :, :, 2) = uint8(mask2) * 255;

end
