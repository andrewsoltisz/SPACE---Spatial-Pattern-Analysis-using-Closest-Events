% EXAMPLE_BATCH Use SPACE to characterize the spatial association between
% point patterns X and Y across a batch of images, then summarize the
% batch with SPACE_batch (weighted median functions, quantile envelopes,
% and a global test for complete spatial randomness, CSR).
%
% To analyze your own images, pack each pattern's masks (logical
% matrices) into a cell array with one cell per image, along with a cell
% array of region-of-interest (ROI) masks, and set the real-world pixel
% size. See the README for the definition of every field of the results
% tables.
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Spatial Pattern Analysis using Closest Events (SPACE)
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

%% Load example data (one group of images with dispersed patterns)

% generate the example data if it doesn't exist
dataFolder = "Example Data";
if ~isfolder(dataFolder)
    generate_example_data(dataFolder);
end

load(fullfile(dataFolder, "X_mask_list.mat"), "X_mask_list");
load(fullfile(dataFolder, "Y_mask_list.mat"), "Y_mask_list");
load(fullfile(dataFolder, "ROI_mask_list.mat"), "ROI_mask_list");
nImages = numel(X_mask_list);
pixelSize = 0.2; % micrometers

%% Analyze each image from both perspectives

% Each call returns a 1-by-13 table; collect them in cell arrays and
% concatenate once at the end. Rows from failed analyses (e.g. a blank
% image) contain NaN, so the column of verdicts becomes double.
Results_X = cell(nImages, 1);
Results_Y = cell(nImages, 1);
for iImage = 1:nImages
    Results_X{iImage} = SPACE(X_mask_list{iImage}, Y_mask_list{iImage}, ROI_mask_list{iImage}, pixelSize);
    Results_Y{iImage} = SPACE(Y_mask_list{iImage}, X_mask_list{iImage}, ROI_mask_list{iImage}, pixelSize);
end
Results_X = vertcat(Results_X{:});
Results_Y = vertcat(Results_Y{:});

%% Summarize the batch

Batch_Results_X = SPACE_batch(Results_X); % X relative to Y
Batch_Results_Y = SPACE_batch(Results_Y); % Y relative to X

fprintf("X%sY: global spatial association index = %.3f, rejects CSR = %d\n", ...
    char(8594), Batch_Results_X.Global_Spatial_Association_Index, Batch_Results_X.Global_CSR_Verdict);
fprintf("Y%sX: global spatial association index = %.3f, rejects CSR = %d\n", ...
    char(8594), Batch_Results_Y.Global_Spatial_Association_Index, Batch_Results_Y.Global_CSR_Verdict);

%% Plot representative images

fig = figure("Position", [680, 582, 865, 296]);
layout = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");
title(layout, "Representative Images with Dispersed Patterns");
for iImage = 1:3
    imshow(imresize(gen_overlay(X_mask_list{iImage}, Y_mask_list{iImage}), 4, "nearest"), "Parent", nexttile(layout));
end

%% Plot results

plot_SPACE(Batch_Results_X, Batch_Results_Y, Title="Batch SPACE Results");
plot_phase_diagram(Batch_Results_X.Sample_Spatial_Association_Index{1}, ...
    Batch_Results_Y.Sample_Spatial_Association_Index{1});
