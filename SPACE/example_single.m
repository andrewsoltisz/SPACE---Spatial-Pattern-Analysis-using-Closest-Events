% EXAMPLE_SINGLE Use SPACE to characterize the spatial association
% between point patterns X and Y in a single image, where each pattern's
% events are the 'true' pixels of its binary image mask.
%
% To analyze your own image, load its masks (logical matrices) in place
% of the example data, set the region-of-interest (ROI) mask and the
% real-world pixel size, and run SPACE from both perspectives (X relative
% to Y, and Y relative to X). See the README for the definition of every
% field of the results tables.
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

%% Load example data

% generate the example data if it doesn't exist
dataFolder = "Example Data";
if ~isfolder(dataFolder)
    generate_example_data(dataFolder);
end

X_mask = imread(fullfile(dataFolder, "X_mask.tif"));
Y_mask = imread(fullfile(dataFolder, "Y_mask.tif"));
ROI_mask = imread(fullfile(dataFolder, "ROI_mask.tif"));
pixelSize = 0.2; % micrometers

%% Analyze from both perspectives

Results_X = SPACE(X_mask, Y_mask, ROI_mask, pixelSize); % X relative to Y
Results_Y = SPACE(Y_mask, X_mask, ROI_mask, pixelSize); % Y relative to X

% summarize the key results
Summary = table(["X" + char(8594) + "Y"; "Y" + char(8594) + "X"], ...
    [Results_X.Spatial_Association_Index; Results_Y.Spatial_Association_Index], ...
    [Results_X.Spatial_Association_pValue; Results_Y.Spatial_Association_pValue], ...
    [Results_X.Spatial_Association_Verdict; Results_Y.Spatial_Association_Verdict], ...
    'VariableNames', ["Perspective", "Spatial_Association_Index", "pValue", "Rejects_CSR"]);
disp(Summary);

%% Plot masks

fig = figure("Position", [680, 582, 865, 296]);
layout = tiledlayout(fig, 1, 3, "TileSpacing", "compact", "Padding", "compact");
title(layout, "Image with Aggregated Patterns");
imshow(imresize(gen_overlay(X_mask, false(size(X_mask))), 4, "nearest"), "Parent", nexttile(layout));
title("X Mask");
imshow(imresize(gen_overlay(false(size(Y_mask)), Y_mask), 4, "nearest"), "Parent", nexttile(layout));
title("Y Mask");
imshow(imresize(gen_overlay(X_mask, Y_mask), 4, "nearest"), "Parent", nexttile(layout));
title("Combined Masks");

%% Plot results

plot_SPACE(Results_X, Results_Y, Title="Single Image SPACE Results");
plot_phase_diagram(Results_X.Spatial_Association_Index, Results_Y.Spatial_Association_Index);
