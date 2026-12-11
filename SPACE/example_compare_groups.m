% EXAMPLE_COMPARE_GROUPS Use SPACE to characterize and compare the spatial
% association of point patterns X and Y between experimental groups. In
% this example there are 3 groups of images whose patterns are dispersed,
% independent, or aggregated. Each group is batch analyzed with SPACE and
% SPACE_batch, spatial association indices are compared between every
% pair of groups with an event-count-weighted, 2-sided t-test (ttest2w),
% and the median functions and spatial association index phase diagram
% are plotted from both perspectives (X relative to Y, and Y relative to
% X).
%
% To analyze your own groups, pack each group's masks (logical matrices)
% into cell arrays with one cell per image, as in example_batch. See the
% README for the definition of every field of the results tables.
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

% each group's data files end with its short name
groupNames = ["Dispersed", "Independent", "Aggregated"];
groupSuffixes = ["dis", "ind", "agg"];
nGroups = numel(groupNames);

X_masks = cell(1, nGroups);
Y_masks = cell(1, nGroups);
for iGroup = 1:nGroups
    suffix = groupSuffixes(iGroup);
    X_masks{iGroup} = getfield(load(fullfile(dataFolder, "X_mask_list_" + suffix + ".mat")), "X_mask_list_" + suffix);
    Y_masks{iGroup} = getfield(load(fullfile(dataFolder, "Y_mask_list_" + suffix + ".mat")), "Y_mask_list_" + suffix);
end

%% Analyze every image of every group from both perspectives

% No ROI or pixel size is given here, so the whole image is analyzed and
% distances are in pixels.
Batch_X = cell(1, nGroups);
Batch_Y = cell(1, nGroups);
for iGroup = 1:nGroups
    nImages = numel(X_masks{iGroup});
    Results_X = cell(nImages, 1);
    Results_Y = cell(nImages, 1);
    for iImage = 1:nImages
        Results_X{iImage} = SPACE(X_masks{iGroup}{iImage}, Y_masks{iGroup}{iImage});
        Results_Y{iImage} = SPACE(Y_masks{iGroup}{iImage}, X_masks{iGroup}{iImage});
    end
    Batch_X{iGroup} = SPACE_batch(vertcat(Results_X{:}));
    Batch_Y{iGroup} = SPACE_batch(vertcat(Results_Y{:}));
end

%% Compare spatial association indices between groups

% Weighted, 2-sided t-test (ttest2w) on the per-image indices, weighted
% by each image's event count, for every pair of groups.
pairs = nchoosek(1:nGroups, 2);
nPairs = size(pairs, 1);
pValue_X = nan(nPairs, 1);
pValue_Y = nan(nPairs, 1);
for iPair = 1:nPairs
    a = pairs(iPair, 1);
    b = pairs(iPair, 2);
    pValue_X(iPair) = ttest2w(Batch_X{a}.Sample_Spatial_Association_Index{1}, Batch_X{b}.Sample_Spatial_Association_Index{1}, ...
        Batch_X{a}.Sample_Event_Count{1}, Batch_X{b}.Sample_Event_Count{1});
    pValue_Y(iPair) = ttest2w(Batch_Y{a}.Sample_Spatial_Association_Index{1}, Batch_Y{b}.Sample_Spatial_Association_Index{1}, ...
        Batch_Y{a}.Sample_Event_Count{1}, Batch_Y{b}.Sample_Event_Count{1});
end
Comparison = table(groupNames(pairs(:, 1))' + " vs " + groupNames(pairs(:, 2))', pValue_X, pValue_Y, ...
    'VariableNames', ["Comparison", "pValue_X" + char(8594) + "Y", "pValue_Y" + char(8594) + "X"]);
disp(Comparison);

%% Plot representative images

fig = figure("Position", [680, 582, 865, 296]);
layout = tiledlayout(fig, 1, nGroups, "TileSpacing", "compact", "Padding", "compact");
for iGroup = 1:nGroups
    imshow(imresize(gen_overlay(X_masks{iGroup}{1}, Y_masks{iGroup}{1}), 4, "nearest"), "Parent", nexttile(layout));
    title(groupNames(iGroup) + " Patterns");
end

%% Plot results

for iGroup = 1:nGroups
    plot_SPACE(Batch_X{iGroup}, Batch_Y{iGroup}, Title=groupNames(iGroup) + " Group: Batch SPACE Results");
end
plot_phase_diagram(cellfun(@(B) B.Sample_Spatial_Association_Index{1}, Batch_X, "UniformOutput", false), ...
    cellfun(@(B) B.Sample_Spatial_Association_Index{1}, Batch_Y, "UniformOutput", false), ...
    GroupNames=groupNames);
