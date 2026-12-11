function [fig, ax] = plot_phase_diagram(index_XY, index_YX, Options)
%PLOT_PHASE_DIAGRAM Plot the spatial association index phase diagram: the
% X-relative-to-Y index against the Y-relative-to-X index for each image,
% optionally for several groups of images. Each quadrant corresponds to a
% different kind of two-way relationship (e.g. upper right: each pattern
% is aggregated relative to the other).
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   plot_phase_diagram(index_XY, index_YX)
%   plot_phase_diagram(___, Name=Value)
%   [fig, ax] = plot_phase_diagram(___)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. INDEX_XY - Spatial association indices of X relative to Y, specified
%               as a numeric vector with one element per image, or as a
%               cell array of such vectors with one cell per group (e.g.
%               the 'Sample_Spatial_Association_Index' field of
%               SPACE_batch results).
%
% 2. INDEX_YX - Spatial association indices of Y relative to X, specified
%               the same way as INDEX_XY, with the same number of groups
%               and images.
%
%
% -------------------------------------------------------------------------
% NAME-VALUE ARGUMENTS:
%
% Names      - pattern names used in axis labels, specified as a 1-by-2
%              string array. Default is ["X", "Y"].
%
% GroupNames - legend entry for each group, specified as a string array
%              with one element per group. Default is no legend.
%
% Parent     - axes in which to plot, specified as an axes object. Default
%              is new axes in a new figure.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. FIG - Figure containing the phase diagram, formatted as a Figure
%          object.
%
% 2. AX - Axes containing the phase diagram, formatted as an Axes object.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   One group of images
%   plot_phase_diagram(Batch_X.Sample_Spatial_Association_Index{1}, ...
%       Batch_Y.Sample_Spatial_Association_Index{1});
%
%   Two groups with a legend
%   plot_phase_diagram({A_X, B_X}, {A_Y, B_Y}, GroupNames=["Control", "Drug"]);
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



    % --------------- INPUT VALIDATION ---------------

    arguments
        index_XY {mustBeIndexList}
        index_YX {mustBeIndexList, mustMatchIndexList(index_YX, index_XY)}
        Options.Names      (1,2) string = ["X", "Y"]
        Options.GroupNames (1,:) string = string.empty
        Options.Parent = missing
    end

    % wrap a single group in a cell array
    if ~iscell(index_XY)
        index_XY = {index_XY};
        index_YX = {index_YX};
    end
    nGroups = numel(index_XY);
    if ~isempty(Options.GroupNames) && numel(Options.GroupNames) ~= nGroups
        error("plot_phase_diagram:groupNameMismatch", ...
            "GroupNames must have one element per group (%d). It has %d elements.", ...
            nGroups, numel(Options.GroupNames));
    end



    % --------------- PLOT ---------------

    if isa(Options.Parent, "missing")
        fig = figure;
        ax = axes(fig);
    else
        ax = Options.Parent;
        fig = ancestor(ax, "figure");
    end
    hold(ax, "on");

    % highlight the axes through the origin
    xline(ax, 0, "k");
    yline(ax, 0, "k");

    % one scatter series per group
    s = gobjects(1, nGroups);
    for iGroup = 1:nGroups
        s(iGroup) = scatter(ax, index_XY{iGroup}, index_YX{iGroup}, "filled", "MarkerEdgeColor", "k");
    end
    if ~isempty(Options.GroupNames)
        legend(ax, s, Options.GroupNames, "Location", "northeastoutside");
    end

    names = Options.Names;
    title(ax, "Spatial Association Index Phase Diagram");
    xlabel(ax, names(1) + "\rightarrow" + names(2) + " Spatial Association");
    ylabel(ax, names(2) + "\rightarrow" + names(1) + " Spatial Association");
    xlim(ax, [-1, 1]);
    ylim(ax, [-1, 1]);
    xticks(ax, -1:0.25:1);
    yticks(ax, -1:0.25:1);
    grid(ax, "on");
    axis(ax, "square");
    hold(ax, "off");

end



%% Input Validation Functions

function mustBeIndexList(index)
% Validate INDEX as a numeric vector or a cell array of numeric vectors.
% Used in the arguments block of PLOT_PHASE_DIAGRAM.
%
%
% -------------------------------------------------------------------------

    if ~iscell(index)
        index = {index};
    end
    if isempty(index) || ~all(cellfun(@(v) isnumeric(v) && isreal(v) && (isvector(v) || isempty(v)), index))
        error("plot_phase_diagram:invalidIndex", ...
            "Spatial association indices must be a numeric vector or a cell array of numeric vectors.");
    end

end

function mustMatchIndexList(index_YX, index_XY)
% Validate that INDEX_YX has the same number of groups as INDEX_XY, and
% the same number of images in each group. Used in the arguments block of
% PLOT_PHASE_DIAGRAM.
%
%
% -------------------------------------------------------------------------

    if iscell(index_YX) ~= iscell(index_XY)
        error("plot_phase_diagram:sizeMismatch", ...
            "INDEX_XY and INDEX_YX must both be numeric vectors or both be cell arrays.");
    end
    if ~iscell(index_XY)
        index_XY = {index_XY};
        index_YX = {index_YX};
    end
    if ~isequal(size(index_XY), size(index_YX)) || ~isequal(cellfun(@numel, index_XY), cellfun(@numel, index_YX))
        error("plot_phase_diagram:sizeMismatch", ...
            "INDEX_XY and INDEX_YX must have the same number of groups and of images in each group.");
    end

end
