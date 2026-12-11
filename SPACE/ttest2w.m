function [p, h] = ttest2w(x, y, w_x, w_y, alpha)
%TTEST2W Compare the means of samples X and Y using a 2-sided,
% two-sample Student's t-test in which each measurement is weighted, e.g.
% by the number of events behind each spatial association index.
%
% The test follows MATLAB's built-in ttest2 function (equal variances),
% but the weighted mean and weighted variance (var(x, w)) are used in
% place of their unweighted counterparts. Degrees of freedom are computed
% from the unweighted sample sizes. Recommended for comparing spatial
% association indices across groups of images to account for differences
% in signal volume between images.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   p = ttest2w(x, y, w_x, w_y)
%   p = ttest2w(x, y, w_x, w_y, alpha)
%   [p, h] = ttest2w(___)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. X - First sample, specified as a numeric vector.
%
% 2. Y - Second sample, specified as a numeric vector.
%
% 3. W_X - Weight of each measurement in X, specified as a numeric vector
%          of non-negative values with the same number of elements as X.
%
% 4. W_Y - Weight of each measurement in Y, specified as a numeric vector
%          of non-negative values with the same number of elements as Y.
%
% 5. ALPHA - (optional) Significance level, specified as a numeric scalar
%            in [0,1]. Default is 0.05.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. P - p-value of the 2-sided test of the null hypothesis that X and Y
%        have equal weighted means, formatted as a numeric scalar [0,1].
%
% 2. H - Test decision, formatted as a numeric scalar: 1 if P is less than
%        or equal to ALPHA (the null hypothesis is rejected), 0 otherwise,
%        and NaN if P is NaN.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Compare spatial association indices of two groups, weighted by event
%   count
%   p = ttest2w(Batch_A.Sample_Spatial_Association_Index{1}, ...
%       Batch_B.Sample_Spatial_Association_Index{1}, ...
%       Batch_A.Sample_Event_Count{1}, Batch_B.Sample_Event_Count{1});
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
% Requirements: Statistics and Machine Learning Toolbox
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
        x     {mustBeNumeric, mustBeReal, mustBeVector}
        y     {mustBeNumeric, mustBeReal, mustBeVector}
        w_x   {mustBeNumeric, mustBeReal, mustBeNonnegative, mustBeVector, mustMatchNumel(w_x, x, "W_X", "X")}
        w_y   {mustBeNumeric, mustBeReal, mustBeNonnegative, mustBeVector, mustMatchNumel(w_y, y, "W_Y", "Y")}
        alpha (1,1) {mustBeNumeric, mustBeReal, mustBeGreaterThanOrEqual(alpha, 0), mustBeLessThanOrEqual(alpha, 1)} = 0.05
    end

    % convert to double column vectors
    x = double(x(:));
    y = double(y(:));
    w_x = double(w_x(:));
    w_y = double(w_y(:));



    % --------------- PERFORM TEST ---------------

    % degrees of freedom
    n_x = numel(x);
    n_y = numel(y);
    dfe = n_x + n_y - 2;

    % weighted variances and means
    [var_w_x, mu_w_x] = var(x, w_x);
    [var_w_y, mu_w_y] = var(y, w_y);
    mu_difference = mu_w_x - mu_w_y;

    % p-value (adapted from MATLAB's ttest2 function)
    sPooled = sqrt(((n_x - 1) .* var_w_x + (n_y - 1) .* var_w_y) ./ dfe);
    se = sPooled .* sqrt((1 ./ n_x) + (1 ./ n_y));
    ratio = mu_difference ./ se;
    p = 2 * tcdf(-abs(ratio), dfe);
    h = cast(p <= alpha, 'like', p);
    h(isnan(p)) = NaN;

end



%% Input Validation Functions

function mustMatchNumel(w, x, wName, xName)
% Validate that weight vector W has the same number of elements as sample
% X. WNAME and XNAME are the argument names used in the error message.
% Used in the arguments block of TTEST2W.
%
%
% -------------------------------------------------------------------------

    if numel(w) ~= numel(x)
        error("ttest2w:sizeMismatch", ...
            "%s must have the same number of elements as %s (%d). %s has %d elements.", ...
            wName, xName, numel(x), wName, numel(w));
    end

end
