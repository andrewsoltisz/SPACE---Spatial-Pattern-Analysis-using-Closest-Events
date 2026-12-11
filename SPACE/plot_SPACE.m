function [fig] = plot_SPACE(Results_XY, Results_YX, Options)
%PLOT_SPACE Plot the observed and random cumulative distribution
% functions (CDFs) and the delta CDF from both perspectives of a SPACE
% analysis (X relative to Y, and Y relative to X), for either a single
% image (outputs of SPACE) or a batch of images (outputs of SPACE_batch,
% shown as weighted medians with shaded quantile envelopes).
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   plot_SPACE(Results_XY, Results_YX)
%   plot_SPACE(___, Name=Value)
%   fig = plot_SPACE(___)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. RESULTS_XY - Results describing X relative to Y, specified as the
%                 1-by-13 output of SPACE(X_mask, Y_mask, ...) or the
%                 1-by-21 output of SPACE_batch for a set of such results.
%
% 2. RESULTS_YX - Results describing Y relative to X, specified the same
%                 way as RESULTS_XY (both single-image or both batch).
%
%
% -------------------------------------------------------------------------
% NAME-VALUE ARGUMENTS:
%
% Names  - pattern names used in titles and axis labels, specified as a
%          1-by-2 string array. Default is ["X", "Y"].
%
% Colors - line colors for the two perspectives, specified as a 1-by-2
%          string array of color names or codes. Default is ["r", "g"].
%
% Title  - figure title, specified as a string scalar. Default is
%          "SPACE Results".
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. FIG - Figure containing a 2-by-2 grid of axes: observed and random
%          CDFs (top) and delta CDFs (bottom) for each perspective (left:
%          X relative to Y, right: Y relative to X), formatted as a Figure
%          object.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Single image
%   plot_SPACE(SPACE(X, Y, ROI, 0.2), SPACE(Y, X, ROI, 0.2));
%
%   Batch of images, with custom names
%   plot_SPACE(SPACE_batch(Results_X), SPACE_batch(Results_Y), ...
%       Names=["RyR", "Cav1.2"], Title="Batch SPACE Results");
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
        Results_XY table {mustBeOneRow}
        Results_YX table {mustBeOneRow, mustMatchType(Results_YX, Results_XY)}
        Options.Names  (1,2) string = ["X", "Y"]
        Options.Colors (1,2) string = ["r", "g"]
        Options.Title  (1,1) string = "SPACE Results"
    end



    % --------------- PLOT ---------------

    Results = {Results_XY, Results_YX};
    names = Options.Names;
    labels = [names(1) + "\rightarrow" + names(2), names(2) + "\rightarrow" + names(1)];
    landmarks = names([2, 1]);

    % common x-limit for all plots
    xmax = max(cellfun(@(R) maxDistance(R), Results));

    fig = figure;
    layout = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
    title(layout, Options.Title);

    for iPerspective = 1:2
        R = Results{iPerspective};
        color = Options.Colors(iPerspective);

        % observed and random CDFs
        ax = nexttile(layout, iPerspective);
        hold(ax, "on");
        if isBatch(R)
            [l1, e1] = plot_error(R.Observed_CDF_x{1}, R.Observed_CDF_y_Median{1}, ...
                R.Observed_CDF_y_Lower{1}, R.Observed_CDF_y_Upper{1}, Parent=ax);
            [l2, e2] = plot_error(R.Random_CDF_x{1}, R.Random_CDF_y_Median{1}, ...
                R.Random_CDF_y_Lower{1}, R.Random_CDF_y_Upper{1}, Parent=ax);
            e1.FaceColor = color;
            e2.FaceColor = "k";
            title(ax, labels(iPerspective) + " Median CDFs");
        else
            l1 = plot(ax, R.Observed_x{1}, R.Observed_CDF_y{1});
            l2 = plot(ax, R.Random_x{1}, R.Random_CDF_y{1});
            title(ax, labels(iPerspective) + " CDFs");
        end
        l1.Color = color;
        l2.Color = "k";
        l2.LineStyle = "--";
        legend(ax, [l1, l2], ["Observed", "Random"], "Location", "southeast");
        xlabel(ax, "Distance from " + landmarks(iPerspective));
        ylabel(ax, "P");
        xlim(ax, [0, xmax]);
        ylim(ax, [0, 1]);
        yticks(ax, 0:0.2:1);
        grid(ax, "on");
        hold(ax, "off");

        % delta CDF
        ax = nexttile(layout, iPerspective + 2);
        hold(ax, "on");
        yline(ax, 0, "k");
        if isBatch(R)
            [l, e] = plot_error(R.Delta_CDF_x{1}, R.Delta_CDF_y_Median{1}, ...
                R.Delta_CDF_y_Lower{1}, R.Delta_CDF_y_Upper{1}, Parent=ax);
            e.FaceColor = color;
            title(ax, labels(iPerspective) + " Median \DeltaCDF");
        else
            l = plot(ax, R.Delta_CDF_x{1}, R.Delta_CDF_y{1});
            title(ax, labels(iPerspective) + " \DeltaCDF");
        end
        l.Color = color;
        xlabel(ax, "Distance from " + landmarks(iPerspective));
        ylabel(ax, "\DeltaP");
        xlim(ax, [0, xmax]);
        ylim(ax, [-1, 1]);
        yticks(ax, -1:0.25:1);
        grid(ax, "on");
        hold(ax, "off");
    end

end



%% Input Validation Functions

function mustBeOneRow(Results)
% Validate that RESULTS is a single-row output of SPACE or SPACE_batch.
% Used in the arguments block of PLOT_SPACE.
%
%
% -------------------------------------------------------------------------

    names = string(Results.Properties.VariableNames);
    isSPACE = all(ismember(["Observed_x", "Observed_CDF_y", "Delta_CDF_x"], names));
    isSPACEbatch = all(ismember(["Observed_CDF_x", "Observed_CDF_y_Median", "Delta_CDF_y_Median"], names));
    if height(Results) ~= 1 || ~(isSPACE || isSPACEbatch)
        error("plot_SPACE:invalidResults", ...
            "Results must be a single row output by SPACE or SPACE_batch. To plot one row of a " + ...
            "multi-row table, index it, e.g. Results(1,:).");
    end

end

function mustMatchType(Results_YX, Results_XY)
% Validate that both results come from the same function (both SPACE or
% both SPACE_batch). Used in the arguments block of PLOT_SPACE.
%
%
% -------------------------------------------------------------------------

    if isBatch(Results_YX) ~= isBatch(Results_XY)
        error("plot_SPACE:typeMismatch", ...
            "RESULTS_XY and RESULTS_YX must both be outputs of SPACE or both be outputs of SPACE_batch.");
    end

end



%% Helper Functions

function [tf] = isBatch(Results)
% Return 'true' if RESULTS is an output of SPACE_batch rather than SPACE.
%
%
% -------------------------------------------------------------------------

    tf = ismember("Delta_CDF_y_Median", Results.Properties.VariableNames);

end

function [xmax] = maxDistance(Results)
% Return the largest distance plotted for RESULTS, or 1 if the analysis
% failed (all-NaN functions), so axis limits stay valid.
%
%
% -------------------------------------------------------------------------

    if isBatch(Results)
        x = Results.Global_x{1};
    else
        x = Results.Delta_CDF_x{1};
    end
    xmax = max(x);
    if isempty(xmax) || isnan(xmax) || xmax <= 0
        xmax = 1;
    end

end
