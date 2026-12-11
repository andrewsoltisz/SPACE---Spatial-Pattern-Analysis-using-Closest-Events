function [line_plot, shaded_error] = plot_error(x, y, error_lower, error_upper, Options)
%PLOT_ERROR Plot a line with a shaded error region, e.g. a median function
% with its quantile envelope.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   plot_error(x, y, error_lower, error_upper)
%   plot_error(___, Name=Value)
%   [line_plot, shaded_error] = plot_error(___)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. X - x-coordinates of the line, specified as a numeric vector.
%
% 2. Y - y-coordinates of the line, specified as a numeric vector with the
%        same number of elements as X.
%
% 3. ERROR_LOWER - Lower bound of the shaded region at each x-coordinate,
%                  specified as a numeric vector with the same number of
%                  elements as X. Bounds are absolute values, not offsets
%                  from Y: for a point (1,1) with error of +/-1, the
%                  bounds are 0 and 2, not -1 and +1.
%
% 4. ERROR_UPPER - Upper bound of the shaded region at each x-coordinate,
%                  specified the same as ERROR_LOWER.
%
%
% -------------------------------------------------------------------------
% NAME-VALUE ARGUMENTS:
%
% Parent - axes in which to plot, specified as an axes object. Default is
%          the current axes (gca).
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. LINE_PLOT - Plotted line, formatted as a Line object.
%
% 2. SHADED_ERROR - Shaded error region, formatted as a Patch object.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Plot a batch median delta function with its quantile envelope
%   ax = axes(figure);
%   [l, e] = plot_error(B.Delta_CDF_x{1}, B.Delta_CDF_y_Median{1}, ...
%       B.Delta_CDF_y_Lower{1}, B.Delta_CDF_y_Upper{1}, Parent=ax);
%   l.Color = "r";
%   e.FaceColor = "r";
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
        x           {mustBeNumeric, mustBeReal}
        y           {mustBeNumeric, mustBeReal, mustMatchNumel(y, x, "Y")}
        error_lower {mustBeNumeric, mustBeReal, mustMatchNumel(error_lower, x, "ERROR_LOWER")}
        error_upper {mustBeNumeric, mustBeReal, mustMatchNumel(error_upper, x, "ERROR_UPPER")}
        Options.Parent (1,1) matlab.graphics.axis.Axes = gca
    end

    % force columns so the patch outline can be built by concatenation
    x = x(:);
    y = y(:);
    error_lower = error_lower(:);
    error_upper = error_upper(:);



    % --------------- PLOT ---------------

    % Add to the axes without changing the caller's hold state.
    ax = Options.Parent;
    wasHeld = ishold(ax);
    hold(ax, "on");
    shaded_error = patch(ax, "XData", [x; flip(x)], "YData", [error_lower; flip(error_upper)], ...
        "FaceAlpha", 0.2, "EdgeColor", "none");
    line_plot = plot(ax, x, y);
    if ~wasHeld
        hold(ax, "off");
    end

end



%% Input Validation Functions

function mustMatchNumel(v, x, name)
% Validate that V has the same number of elements as X. NAME is the
% argument name used in the error message. Used in the arguments block of
% PLOT_ERROR.
%
%
% -------------------------------------------------------------------------

    if numel(v) ~= numel(x)
        error("plot_error:sizeMismatch", ...
            "%s must have the same number of elements as X (%d). %s has %d elements.", ...
            name, numel(x), name, numel(v));
    end

end
