function [Results_Batch] = SPACE_batch(SPACE_Results)
%SPACE_BATCH Summarize the global statistical behavior of a set of SPACE
% results, e.g. from many images of the same experimental group.
% Individual functions are placed onto a shared (global) set of distances
% without loss or modulation of their original y-coordinates, then
% combined into weighted median functions with quantile envelopes, which
% are used to test the set for complete spatial randomness (CSR).
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   Results_Batch = SPACE_batch(SPACE_Results)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. SPACE_RESULTS - Results of individual SPACE analyses, specified as an
%                    N-by-13 table formed by vertically concatenating the
%                    1-by-13 outputs of SPACE, where N is the number of
%                    individual analyses (e.g. images). Rows from failed
%                    analyses (all-NaN functions) are permitted; they are
%                    excluded from the global functions and their weights.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. RESULTS_BATCH - Results summarizing the global statistical behavior
%                    of all individual SPACE analyses, formatted as a
%                    1-by-21 table. See the README at the GitHub link below
%                    for the definition of each table field. Median and
%                    quantile functions are weighted by each analysis's
%                    event count. If every individual analysis failed, the
%                    batch analysis is undefined and all fields other than
%                    'Sample_Size' are assigned a value of 'NaN'.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Analyze a set of images, then summarize the set
%   for i = 1:nImages
%       Results(i,:) = SPACE(X_masks{i}, Y_masks{i}, ROI_masks{i}, 0.2);
%   end
%   Results_Batch = SPACE_batch(Results);
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Spatial Pattern Analysis using Closest Events (SPACE)
% Citation: Andrew M Soltisz, Peter F Craigmile, Rengasayee
%           Veeraraghavan. Spatial Pattern Analysis using Closest Events
%           (SPACE)—A Nearest Neighbor Point Pattern Analysis Framework
%           for Assessing Spatial Relationships from Digital Images.
%           Microscopy and Microanalysis, 2024, ozae022,
%           https://doi.org/10.1093/mam/ozae022.
% Author: Andrew M. Soltisz
% Contact: andysoltisz@gmail.com
% GitHub: https://github.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events
% Requirements: MATLAB R2019b or later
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
        SPACE_Results table {mustBeSPACEResults}
    end



    % --------------- PERFORM BATCH ANALYSIS ---------------

    % Identify failed analyses (NaN PDFs). cdf_global drops their
    % functions, so their event counts must also be dropped from the
    % weights passed to median_fun, otherwise weights are misaligned with
    % the functions they are meant to weight.
    isGoodRow = ~cellfun(@(x) all(isnan(x)), SPACE_Results.Observed_x);

    Results_Batch = table;
    Results_Batch.Sample_Size = height(SPACE_Results);

    if any(isGoodRow)
        % place all functions onto global x-coordinates
        Results_Batch.Global_x{1} = globalize_x(SPACE_Results.Observed_x, SPACE_Results.Random_x);
        [Results_Batch.Observed_CDF_x{1}, Results_Batch.Observed_CDF_y_Matrix{1}] = ...
            cdf_global(SPACE_Results.Observed_x, SPACE_Results.Observed_PDF_y, Results_Batch.Global_x{1});
        [Results_Batch.Random_CDF_x{1}, Results_Batch.Random_CDF_y_Matrix{1}] = ...
            cdf_global(SPACE_Results.Random_x, SPACE_Results.Random_PDF_y, Results_Batch.Global_x{1});
        [Results_Batch.Delta_CDF_x{1}, Results_Batch.Delta_CDF_y_Matrix{1}] = ...
            delta_cdf_global(Results_Batch.Observed_CDF_y_Matrix{1}, Results_Batch.Random_CDF_y_Matrix{1}, Results_Batch.Global_x{1});

        % calculate weighted median functions and their quantile envelopes
        [Results_Batch.Observed_CDF_y_Median{1}, Results_Batch.Observed_CDF_y_Lower{1}, Results_Batch.Observed_CDF_y_Upper{1}] = ...
            median_fun(Results_Batch.Observed_CDF_y_Matrix{1}, Results_Batch.Observed_CDF_x{1}, SPACE_Results.Observed_Event_Count(isGoodRow));
        [Results_Batch.Random_CDF_y_Median{1}, Results_Batch.Random_CDF_y_Lower{1}, Results_Batch.Random_CDF_y_Upper{1}] = ...
            median_fun(Results_Batch.Random_CDF_y_Matrix{1}, Results_Batch.Random_CDF_x{1}, SPACE_Results.Random_Event_Count(isGoodRow));
        [Results_Batch.Delta_CDF_y_Median{1}, Results_Batch.Delta_CDF_y_Lower{1}, Results_Batch.Delta_CDF_y_Upper{1}] = ...
            median_fun(Results_Batch.Delta_CDF_y_Matrix{1}, Results_Batch.Delta_CDF_x{1}, SPACE_Results.Observed_Event_Count(isGoodRow));

        % test point patterns for global CSR
        Results_Batch.Sample_Event_Count{1} = SPACE_Results.Observed_Event_Count;
        Results_Batch.Sample_Spatial_Association_Index{1} = SPACE_Results.Spatial_Association_Index;
        [Results_Batch.Global_Spatial_Association_Index, Results_Batch.Global_CSR_Verdict] = ...
            CSRtest_batch(Results_Batch.Delta_CDF_y_Median{1}, Results_Batch.Delta_CDF_y_Lower{1}, Results_Batch.Delta_CDF_y_Upper{1});
    else
        % Every analysis failed, so batch results are undefined. Return
        % placeholders so batch tables can still be concatenated.
        Results_Batch.Global_x{1} = nan;
        Results_Batch.Observed_CDF_x{1} = nan;
        Results_Batch.Observed_CDF_y_Matrix{1} = nan;
        Results_Batch.Random_CDF_x{1} = nan;
        Results_Batch.Random_CDF_y_Matrix{1} = nan;
        Results_Batch.Delta_CDF_x{1} = nan;
        Results_Batch.Delta_CDF_y_Matrix{1} = nan;
        Results_Batch.Observed_CDF_y_Median{1} = nan;
        Results_Batch.Observed_CDF_y_Lower{1} = nan;
        Results_Batch.Observed_CDF_y_Upper{1} = nan;
        Results_Batch.Random_CDF_y_Median{1} = nan;
        Results_Batch.Random_CDF_y_Lower{1} = nan;
        Results_Batch.Random_CDF_y_Upper{1} = nan;
        Results_Batch.Delta_CDF_y_Median{1} = nan;
        Results_Batch.Delta_CDF_y_Lower{1} = nan;
        Results_Batch.Delta_CDF_y_Upper{1} = nan;
        Results_Batch.Sample_Event_Count{1} = nan;
        Results_Batch.Sample_Spatial_Association_Index{1} = nan;
        Results_Batch.Global_Spatial_Association_Index = nan;
        Results_Batch.Global_CSR_Verdict = nan;
    end

end



%% Input Validation Functions

function mustBeSPACEResults(SPACE_Results)
% Validate SPACE_RESULTS as a non-empty table whose variables are exactly
% the 13 output fields of SPACE, in order. Used in the arguments block of
% SPACE_BATCH.
%
%
% -------------------------------------------------------------------------

    expectedNames = ["Observed_Event_Count", "Random_Event_Count", ...
        "Observed_x", "Observed_PDF_y", "Random_x", "Random_PDF_y", ...
        "Observed_CDF_y", "Random_CDF_y", "Delta_CDF_x", "Delta_CDF_y", ...
        "Spatial_Association_Index", "Spatial_Association_pValue", ...
        "Spatial_Association_Verdict"];

    if height(SPACE_Results) < 1
        error("SPACE_batch:emptyInput", "SPACE_RESULTS must have at least one row.");
    end

    actualNames = string(SPACE_Results.Properties.VariableNames);
    if ~isequal(actualNames, expectedNames)
        error("SPACE_batch:invalidFields", ...
            "SPACE_RESULTS must have exactly the 13 variables output by SPACE, in order: %s. " + ...
            "Input has %d variables: %s.", ...
            strjoin(expectedNames, ", "), numel(actualNames), strjoin(actualNames, ", "));
    end

end



%% Batch Analysis Functions

function [x_global] = globalize_x(varargin)
% Find the unique x-coordinates (distances), sorted in ascending order,
% across any number of lists of empirical function x-coordinates. Each
% input is a cell array of numeric vectors. NaN placeholders from failed
% analyses are ignored.
%
%
% -------------------------------------------------------------------------

    varargin = varargin(:);
    x_global = cell2mat(cellfun(@(x) cell2mat(x), varargin, 'UniformOutput', false));
    x_global(isnan(x_global)) = [];
    x_global = unique(x_global);

end

function [cdf_x, cdf_y_mat] = cdf_global(pdf_x_list, pdf_y_list, x_global)
% Convert a list of individual ePDFs into eCDFs which are all defined over
% the same global x-coordinates. Failed analyses (all-NaN ePDFs) are
% excluded.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. PDF_X_LIST - x-coordinates (distances) of each individual ePDF,
%                 specified as a cell array of numeric vectors.
%
% 2. PDF_Y_LIST - y-coordinates (event counts) of each individual ePDF,
%                 specified as a cell array of numeric vectors with the
%                 same sizes as the vectors in PDF_X_LIST.
%
% 3. X_GLOBAL - (optional) Global x-coordinates shared by all functions,
%               specified as a sorted numeric vector which contains every
%               value in PDF_X_LIST. If omitted or empty, the unique values
%               of PDF_X_LIST are used.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. CDF_X - Global x-coordinates of the eCDFs, formatted as a numeric
%            column vector: the values of X_GLOBAL up to the largest
%            distance in PDF_X_LIST.
%
% 2. CDF_Y_MAT - y-coordinates of every eCDF, formatted as a numeric
%                matrix with one row per element of CDF_X and one column
%                per non-failed ePDF, so eCDF i is (CDF_X, CDF_Y_MAT(:,i)).
%
%
% -------------------------------------------------------------------------

    % convert to column vectors to ensure consistent output format
    pdf_x_list = pdf_x_list(:);
    pdf_y_list = pdf_y_list(:);
    x_global = x_global(:);
    pdf_x_list = cellfun(@(x) x(:), pdf_x_list, 'UniformOutput', false);
    pdf_y_list = cellfun(@(y) y(:), pdf_y_list, 'UniformOutput', false);

    % remove NaN placeholders from failed analyses
    isBadPDF = cellfun(@(pdf_x) all(isnan(pdf_x)), pdf_x_list);
    pdf_x_list(isBadPDF) = [];
    pdf_y_list(isBadPDF) = [];
    nSamples = numel(pdf_x_list);

    % get common x-coordinates
    cdf_x = unique(cell2mat(pdf_x_list));
    if nargin > 2 && ~isempty(x_global)
        % use only the relevant subset of the global x-coordinates
        x_max = cdf_x(end);
        cdf_x = x_global(x_global <= x_max);
    end
    nX = numel(cdf_x);

    % put each ePDF on the common x-coordinates and convert to an eCDF
    pdf_y_blank = zeros(nX, 1);
    cdf_y_mat = nan(nX, nSamples);
    for iSample = 1:nSamples
        [~, x_idx] = ismember(pdf_x_list{iSample}, cdf_x);
        pdf_y_common = pdf_y_blank;
        pdf_y_common(x_idx) = pdf_y_list{iSample};
        cdf_y_mat(:, iSample) = pdf2cdf(pdf_y_common);
    end

end

function [delta_cdf_x, delta_cdf_y_mat] = delta_cdf_global(obs_cdf_mat, ran_cdf_mat, x_global)
% Calculate the delta function (random eCDF subtracted from observed eCDF)
% for each pair of observed and random eCDFs, after padding the shorter
% set with 1's (an eCDF equals 1 beyond its largest distance) so both
% cover the same global x-coordinates.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. OBS_CDF_MAT - Observed eCDF y-coordinates, specified as a numeric
%                  matrix with one column per function, defined over the
%                  first rows of X_GLOBAL.
%
% 2. RAN_CDF_MAT - Random eCDF y-coordinates, specified as a numeric
%                  matrix with the same number of columns as OBS_CDF_MAT,
%                  defined over the first rows of X_GLOBAL.
%
% 3. X_GLOBAL - Global x-coordinates, specified as a sorted numeric
%               vector.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. DELTA_CDF_X - x-coordinates of the delta functions, formatted as a
%                  numeric column vector.
%
% 2. DELTA_CDF_Y_MAT - y-coordinates of the delta functions, formatted as
%                      a numeric matrix with one column per function.
%
%
% -------------------------------------------------------------------------

    x_global = x_global(:);

    [nX_obs, nSamples_obs] = size(obs_cdf_mat);
    [nX_ran, nSamples_ran] = size(ran_cdf_mat);
    if nSamples_obs ~= nSamples_ran
        error("SPACE_batch:sampleSizeMismatch", ...
            "Observed (%d) and random (%d) function counts do not match.", nSamples_obs, nSamples_ran);
    end

    % pad the shorter set of eCDFs so both cover the same x-range
    y_padding = ones(abs(nX_ran - nX_obs), nSamples_obs);
    if nX_obs > nX_ran
        ran_cdf_mat = [ran_cdf_mat; y_padding];
        delta_cdf_x = x_global(1:nX_obs);
    elseif nX_obs < nX_ran
        obs_cdf_mat = [obs_cdf_mat; y_padding];
        delta_cdf_x = x_global(1:nX_ran);
    else
        delta_cdf_x = x_global(1:nX_obs);
    end

    delta_cdf_y_mat = obs_cdf_mat - ran_cdf_mat;

end

function [fun_y_median, fun_y_lower, fun_y_upper] = median_fun(fun_y_mat, fun_x, fun_n, alpha)
% Calculate the weighted median and weighted quantile envelope of a set of
% empirical functions defined over the same x-coordinates. Each function
% is weighted by its sample size divided by the total sample size, i.e.
% weight(i) = FUN_N(i) / sum(FUN_N). At each x-coordinate, the weighted
% quantile q is the first sorted function value whose cumulative weight
% meets or exceeds q (https://en.wikipedia.org/wiki/Weighted_median).
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. FUN_Y_MAT - Function y-coordinates, specified as a numeric matrix
%                with one row per x-coordinate and one column per
%                function.
%
% 2. FUN_X - Shared function x-coordinates, specified as a numeric vector
%            with one element per row of FUN_Y_MAT.
%
% 3. FUN_N - Sample size (event count) of each function, specified as a
%            numeric vector with one element per column of FUN_Y_MAT, or a
%            scalar to weight all functions equally.
%
% 4. ALPHA - (optional) Total probability outside the quantile envelope,
%            split equally between the lower and upper tails, specified as
%            a numeric scalar in [0,1], or NaN to use the minimum and
%            maximum functions as the envelope. Default is 0.1 (5% per
%            tail).
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. FUN_Y_MEDIAN - Weighted median function, formatted as a numeric
%                   column vector with one element per row of FUN_Y_MAT.
%
% 2. FUN_Y_LOWER - Weighted ALPHA/2 quantile function, formatted the same
%                  as FUN_Y_MEDIAN.
%
% 3. FUN_Y_UPPER - Weighted 1-ALPHA/2 quantile function, formatted the
%                  same as FUN_Y_MEDIAN.
%
%
% -------------------------------------------------------------------------

    if nargin < 4
        alpha = 0.1;
    end

    nX = numel(fun_x);
    nFunctions = size(fun_y_mat, 2);

    % give functions equal weight if only one weight is supplied
    if (nFunctions ~= numel(fun_n)) && isscalar(fun_n)
        fun_n = repelem(fun_n, nFunctions, 1);
    end

    % Sort function y-values at each x-coordinate. The intermediate
    % matrices below are transposed relative to the inputs: rows are
    % functions and columns are x-coordinates, so the weighting is
    % vectorized down each column.
    [fun_y_sort_vals, fun_y_sort_idx] = sort(fun_y_mat, 2);
    fun_y_sort_vals = fun_y_sort_vals';
    fun_y_sort_idx = fun_y_sort_idx';
    rowNum2LinearIdx = (0:(nX - 1)) * nFunctions;
    fun_y_sort_idx = fun_y_sort_idx + repmat(rowNum2LinearIdx, nFunctions, 1);

    % order each function's sample size by the sorted y-values
    fun_n = fun_n(:);
    n_mat = repmat(fun_n, 1, nX);
    n_mat = n_mat(fun_y_sort_idx);

    % cumulative normalized weight down each column
    weights_sum = cumsum(n_mat, 1);
    weights_sum = weights_sum ./ sum(fun_n);

    % median is the first sorted value whose cumulative weight reaches 0.5
    [~, median_row] = max(weights_sum >= 0.5, [], 1);
    fun_y_median = fun_y_sort_vals(median_row + rowNum2LinearIdx)';

    % NaN alpha: use the minimum and maximum functions as the envelope
    if isnan(alpha)
        fun_y_lower = min(fun_y_mat, [], 2);
        fun_y_upper = max(fun_y_mat, [], 2);
        return;
    end

    % weighted quantiles, with alpha split between the lower and upper tails
    lower_thresh = alpha / 2;
    upper_thresh = 1 - lower_thresh;
    [~, lower_row] = max(weights_sum >= lower_thresh, [], 1);
    fun_y_lower = fun_y_sort_vals(lower_row + rowNum2LinearIdx)';
    [~, upper_row] = max(weights_sum >= upper_thresh, [], 1);
    fun_y_upper = fun_y_sort_vals(upper_row + rowNum2LinearIdx)';

end

function [spatial_association_index, verdict] = CSRtest_batch(delta_cdf_median, delta_cdf_lower, delta_cdf_upper)
% Test for complete spatial randomness (CSR) between two point patterns
% captured by multiple images by evaluating whether the quantile envelope
% of the median delta function overlaps 0. If the envelope lies entirely
% above 0 at any distance, the patterns are aggregated there; if it lies
% entirely below 0 at any distance, they are dispersed there. If the
% envelope overlaps 0 at every distance, there is not sufficient evidence
% to differentiate the patterns' relationship from CSR.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. DELTA_CDF_MEDIAN - Weighted median delta function, specified as a
%                       numeric vector.
%
% 2. DELTA_CDF_LOWER - Lower quantile of the delta functions, specified as
%                      a numeric vector the same size as DELTA_CDF_MEDIAN.
%
% 3. DELTA_CDF_UPPER - Upper quantile of the delta functions, specified as
%                      a numeric vector the same size as DELTA_CDF_MEDIAN.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. SPATIAL_ASSOCIATION_INDEX - Global spatial association index,
%                                formatted as a numeric scalar [-1,1]. If
%                                the envelope deviates from 0, this is the
%                                value of DELTA_CDF_MEDIAN at the distance
%                                of the envelope's largest deviation from
%                                0. Otherwise, it is the largest magnitude
%                                value of DELTA_CDF_MEDIAN.
%
% 2. VERDICT - Logical scalar which is 'true' if the envelope deviates
%              from 0 at any distance (CSR is rejected), and 'false'
%              otherwise.
%
%
% -------------------------------------------------------------------------

    lower_deviation = delta_cdf_lower > 0;
    upper_deviation = delta_cdf_upper < 0;

    if any(lower_deviation) || any(upper_deviation)
        verdict = true;

        % Find the largest deviation of each envelope bound from 0. max
        % returns a position within the deviating subset, so it is mapped
        % back to a position in the full function before indexing the
        % median. An empty result means that bound never deviates.
        lower_deviation_idx = find(lower_deviation);
        upper_deviation_idx = find(upper_deviation);
        [lower_deviation_maxVal, lower_maxPos] = max(abs(delta_cdf_lower(lower_deviation_idx)));
        [upper_deviation_maxVal, upper_maxPos] = max(abs(delta_cdf_upper(upper_deviation_idx)));
        if isempty(lower_deviation_maxVal)
            lower_deviation_maxVal = 0;
        end
        if isempty(upper_deviation_maxVal)
            upper_deviation_maxVal = 0;
        end
        if lower_deviation_maxVal > upper_deviation_maxVal
            spatial_association_index = delta_cdf_median(lower_deviation_idx(lower_maxPos));
        else
            spatial_association_index = delta_cdf_median(upper_deviation_idx(upper_maxPos));
        end
    else
        verdict = false;
        spatial_association_index = max(delta_cdf_median, [], 'ComparisonMethod', 'abs');
    end

end

function [cdf_y] = pdf2cdf(pdf_y)
% Compute an empirical cumulative distribution function (eCDF) from the
% y-coordinates (counts or probabilities) of an empirical probability
% density function (ePDF). The last eCDF value is exactly 1.
%
%
% -------------------------------------------------------------------------

    cdf_y = cumsum(pdf_y);
    cdf_y = cdf_y ./ cdf_y(end);

end
