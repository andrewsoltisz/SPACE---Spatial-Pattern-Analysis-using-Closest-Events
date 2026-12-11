function [Results] = SPACE(mask_subject, mask_landmark, mask_ROI, pixelSize, alpha)
%SPACE Perform 'Spatial Pattern Analysis using Closest Events' (SPACE), a
% discrete, bivariate, nearest neighbor (NN)-based point pattern analysis
% which characterizes the spatial association between two different
% patterns within a digital image. Analysis results describe the
% association of the first (subject) pattern's events relative to the
% second (landmark) pattern's events.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   Results = SPACE(mask_subject, mask_landmark)
%   Results = SPACE(mask_subject, mask_landmark, mask_ROI)
%   Results = SPACE(mask_subject, mask_landmark, mask_ROI, pixelSize)
%   Results = SPACE(mask_subject, mask_landmark, mask_ROI, pixelSize, alpha)
%
%   Any of MASK_ROI and PIXELSIZE can be specified as an empty matrix ([])
%   to use its default value while still providing later inputs.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. MASK_SUBJECT - Discrete events which compose an imaged pattern whose
%                   spatial distribution relative to the landmark pattern
%                   will be described by the analysis results, specified
%                   as a non-empty logical matrix (binary image mask) of
%                   any dimension with events represented by 'true'
%                   elements. The matrix size must match the sizes of
%                   MASK_LANDMARK and MASK_ROI. Sparse matrices are not
%                   accepted; convert them with full().
%
% 2. MASK_LANDMARK - Discrete events which compose an imaged pattern that
%                    will serve as the landmark by which the subject
%                    pattern's spatial distribution will be derived,
%                    specified as a non-empty logical matrix (binary image
%                    mask) of any dimension with events represented by
%                    'true' elements. The matrix size must match the sizes
%                    of MASK_SUBJECT and MASK_ROI. Sparse matrices are not
%                    accepted; convert them with full().
%
% 3. MASK_ROI - (optional) Region-of-interest (ROI) within the full study
%               area where the analysis will be exclusively performed,
%               specified as a matrix with the same size as MASK_SUBJECT
%               and MASK_LANDMARK, where 'true' (or nonzero) elements mark
%               the region(s) to include and 'false' (or zero) elements
%               mark the region(s) to omit. Numeric matrices are converted
%               to logical. Event pixels which fall outside of this region
%               contribute no information to the analysis. If omitted or
%               specified as [], the entire study area is used. This input
%               is MANDATORY if MASK_SUBJECT and MASK_LANDMARK were first
%               processed using the Isotropic Replacement method,
%               otherwise this analysis will produce garbage results.
%
% 4. PIXELSIZE - (optional) Real-world size (side length) of the pixels
%                composing the digital image(s) being analyzed, specified
%                as a positive, finite numeric scalar. Used to scale SPACE
%                results so they have the same real-world units as the
%                input digital image(s). If omitted or specified as [],
%                distance-derived outputs have units of pixels (PIXELSIZE
%                = 1). For the analysis to be valid, image pixels must be
%                isotropic (every side of the pixel has the same length).
%                If the x/y-resolution of your image differs from its
%                z-resolution, first resample the masks with the Isotropic
%                Replacement method found at the GitHub link below, then
%                use its 'isotropic_ROI' (2nd) output as MASK_ROI.
%
% 5. ALPHA - (optional) Significance level for testing complete spatial
%            randomness (CSR) of the subject pattern relative to the
%            landmark pattern, specified as a numeric scalar between 0 and
%            1, exclusive. Default is 0.05.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. RESULTS - SPACE analysis results formatted as a 1-by-13 table which
%              describe the spatial distribution of the subject pattern's
%              events relative to the landmark pattern's events. See the
%              README at the GitHub link below for the definition of each
%              table field. All distances have the same units as
%              PIXELSIZE. If either mask has no events within the ROI, or
%              either mask fills the entire ROI, then the analysis cannot
%              be performed. Rather than throwing an error which would
%              halt a batch analysis, 'Observed_Event_Count' is set to the
%              number of subject events within the ROI and all other
%              fields are assigned a value of 'NaN'. NOTE: To fully
%              describe the spatial association between two different
%              patterns, this analysis must be performed twice, such that
%              each pattern has been treated as the subject and landmark
%              pattern.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Analyze the entire image with pixel units and alpha = 0.05
%   Results = SPACE(X_mask, Y_mask);
%
%   Analyze within an ROI with 0.2 micrometer pixels
%   Results = SPACE(X_mask, Y_mask, ROI_mask, 0.2);
%
%   Analyze the entire image with 0.2 micrometer pixels and alpha = 0.01
%   Results = SPACE(X_mask, Y_mask, [], 0.2, 0.01);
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
% Requirements: MATLAB R2019b or later, Image Processing Toolbox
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
        mask_subject  {mustBeMask}
        mask_landmark {mustBeMask, isequalImageSize(mask_landmark, mask_subject, "MASK_LANDMARK")}
        mask_ROI      logical {isequalImageSize(mask_ROI, mask_subject, "MASK_ROI")} = true(size(mask_subject))
        pixelSize     {mustBePixelSize} = 1
        alpha         (1,1) {mustBeNumeric, mustBeReal, mustBeGreaterThan(alpha, 0), mustBeLessThan(alpha, 1)} = 0.05
    end

    % Substitute defaults for empty placeholders. This cannot happen in the
    % arguments block because a default value only applies when the input
    % is omitted, not when it is specified as [].
    if isempty(mask_ROI)
        mask_ROI = true(size(mask_subject));
    end
    if isempty(pixelSize)
        pixelSize = 1;
    end

    % Convert numeric inputs to double so integer-class values don't trigger
    % mixed-class arithmetic errors below. This is done here rather than
    % with a 'double' class declaration because that declaration converts
    % text before validation, silently turning e.g. '5' into 53.
    pixelSize = double(pixelSize);
    alpha = double(alpha);



    % --------------- PERFORM ANALYSIS ---------------

    % remove out-of-bounds pixels
    mask_subject = mask_subject & mask_ROI;
    mask_landmark = mask_landmark & mask_ROI;

    % Check that both masks have events within the ROI and that neither
    % fills the entire ROI. A mask which fills the ROI makes the observed
    % and random distributions identical (subject) or all-zero (landmark),
    % which carries no information about spatial association.
    inputsAreGood = any(mask_subject, "all") && any(mask_landmark, "all");
    if inputsAreGood
        inputsAreGood = ~(all(mask_subject(mask_ROI)) || all(mask_landmark(mask_ROI)));
    end

    Results = table;
    if inputsAreGood
        % measure nearest neighbor (NN) distances
        distanceTransform_landmark = bwdist(mask_landmark) .* pixelSize;
        observedDistances = distanceTransform_landmark(mask_subject);
        randomDistances = distanceTransform_landmark(mask_ROI);

        % count events
        Results.Observed_Event_Count = numel(observedDistances);
        Results.Random_Event_Count = numel(randomDistances);

        % compute empirical probability density functions (ePDFs)
        [Results.Observed_x{1}, Results.Observed_PDF_y{1}] = ePDF(observedDistances);
        [Results.Random_x{1}, Results.Random_PDF_y{1}] = ePDF(randomDistances);

        % compute cumulative distribution functions (CDFs)
        Results.Observed_CDF_y{1} = PDF2CDF(Results.Observed_PDF_y{1});
        Results.Random_CDF_y{1} = PDF2CDF(Results.Random_PDF_y{1});

        % test for complete spatial randomness (CSR) by comparing observed
        % and random CDFs
        [Results.Delta_CDF_x{1}, Results.Delta_CDF_y{1}, ...
            Results.Spatial_Association_Index, ...
            Results.Spatial_Association_pValue, ...
            Results.Spatial_Association_Verdict] = testCSR_pixel( ...
            Results.Observed_x{1}, Results.Observed_PDF_y{1}, Results.Observed_Event_Count, ...
            Results.Random_x{1}, Results.Random_PDF_y{1}, Results.Random_Event_Count, alpha);
    else
        % Analysis cannot be performed on these patterns. Return
        % null-result placeholders for all other table fields. This
        % provides an output to prevent errors from halting batch analyses
        % while facilitating concatenation of results table rows.
        Results.Observed_Event_Count = sum(mask_subject, "all");
        Results.Random_Event_Count = nan;
        Results.Observed_x{1} = nan;
        Results.Observed_PDF_y{1} = nan;
        Results.Random_x{1} = nan;
        Results.Random_PDF_y{1} = nan;
        Results.Observed_CDF_y{1} = nan;
        Results.Random_CDF_y{1} = nan;
        Results.Delta_CDF_x{1} = nan;
        Results.Delta_CDF_y{1} = nan;
        Results.Spatial_Association_Index = nan;
        Results.Spatial_Association_pValue = nan;
        Results.Spatial_Association_Verdict = nan;
    end

end



%% Input Validation Functions

function mustBeMask(mask)
% Validate MASK as a non-empty, non-sparse logical matrix (binary image
% mask). Masks with no events (all 'false') are valid so that 'blank'
% images do not halt batch analyses. Used in the arguments block of SPACE.
% Sparse matrices are rejected because the analysis builds a full-size
% distance map (bwdist does not accept sparse input), so converting
% internally would hide a large memory cost from the user.
%
%
% -------------------------------------------------------------------------

    if issparse(mask)
        error("SPACE:invalidMask", ...
            "Sparse matrices are not supported. Convert the mask with full() " + ...
            "(note that SPACE builds a full-size distance map, so very large images require proportional memory).");
    end
    if ~islogical(mask) || isempty(mask)
        error("SPACE:invalidMask", ...
            "Value must be a non-empty logical matrix (binary image mask). Input has class '%s' and size [%s].", ...
            class(mask), num2str(size(mask)));
    end

end

function isequalImageSize(mask, mask_subject, name)
% Validate that MASK has the same size as MASK_SUBJECT and is not sparse.
% An empty MASK is accepted so that [] can be used as a placeholder for
% the default MASK_ROI. NAME is the argument name used in the error
% message. Used in the arguments block of SPACE.
%
%
% -------------------------------------------------------------------------

    if isempty(mask)
        return;
    end
    if issparse(mask)
        error("SPACE:invalidMask", "Sparse matrices are not supported. Convert %s with full().", name);
    end
    if ~isequal(size(mask), size(mask_subject))
        error("SPACE:imageSizeMismatch", ...
            "Size of %s ([%s]) does not match the size of MASK_SUBJECT ([%s]).", ...
            name, num2str(size(mask)), num2str(size(mask_subject)));
    end

end

function mustBePixelSize(pixelSize)
% Validate PIXELSIZE as either empty (placeholder for the default value)
% or a positive, finite, real numeric scalar. Used in the arguments block
% of SPACE.
%
%
% -------------------------------------------------------------------------

    if isempty(pixelSize) && isnumeric(pixelSize)
        return;
    end
    if ~(isnumeric(pixelSize) && isscalar(pixelSize) && isreal(pixelSize) && ...
            isfinite(pixelSize) && pixelSize > 0)
        error("SPACE:invalidPixelSize", ...
            "PIXELSIZE must be a positive, finite, real numeric scalar, or [] to use the default value of 1.");
    end

end



%% Analysis Functions

function [delta_CDF_x, delta_CDF_y, testStatistic, pValue, verdict] = testCSR_pixel(observed_PDF_x, observed_PDF_y, observed_nEvents, random_PDF_x, random_PDF_y, random_nEvents, alpha)
% Test for complete spatial randomness (CSR) between two point patterns
% captured within a single image using a 2-sided Kolmogorov-Smirnov test
% which evaluates equality of the cumulative distribution functions (CDFs)
% of observed and random distances. The p-value is calculated using event
% sample sizes. The function describing the difference between these
% CDFs, called the delta CDF, is calculated as the random CDF subtracted
% from the observed CDF after they both are placed over a global
% x-coordinate scheme.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. OBSERVED_PDF_X - Distances defining the x-coordinates of the observed
%                     ePDF, specified as a numeric column vector of
%                     monotonically increasing values with the same number
%                     of elements as OBSERVED_PDF_Y.
%
% 2. OBSERVED_PDF_Y - Event counts defining the y-coordinates of the
%                     observed ePDF, specified as a numeric column vector
%                     with the same number of elements as OBSERVED_PDF_X.
%
% 3. OBSERVED_NEVENTS - Sample size of subject events, specified as a
%                       positive integer scalar.
%
% 4. RANDOM_PDF_X - Distances defining the x-coordinates of the random
%                   ePDF, specified as a numeric column vector of
%                   monotonically increasing values with the same number
%                   of elements as RANDOM_PDF_Y.
%
% 5. RANDOM_PDF_Y - Event counts defining the y-coordinates of the random
%                   ePDF, specified as a numeric column vector with the
%                   same number of elements as RANDOM_PDF_X.
%
% 6. RANDOM_NEVENTS - Sample size of random events, specified as a
%                     positive integer scalar.
%
% 7. ALPHA - Significance level for testing CSR, specified as a numeric
%            scalar between 0 and 1, exclusive.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. DELTA_CDF_X - Distances defining the x-coordinates of the delta CDF,
%                  formatted as a numeric column vector of the unique
%                  values of OBSERVED_PDF_X and RANDOM_PDF_X in ascending
%                  order.
%
% 2. DELTA_CDF_Y - Random CDF subtracted from the observed CDF at each
%                  distance in DELTA_CDF_X, formatted as a numeric column
%                  vector with values between -1 and 1.
%
% 3. TESTSTATISTIC - Signed value of the largest magnitude element of
%                    DELTA_CDF_Y, formatted as a numeric scalar, which
%                    summarizes the magnitude and direction of deviation
%                    from CSR.
%
% 4. PVALUE - Asymptotic p-value of the 2-sided Kolmogorov-Smirnov test
%             comparing the observed and random CDFs, formatted as a
%             numeric scalar between 0 and 1.
%
% 5. VERDICT - Logical scalar which is 'true' if PVALUE is less than or
%              equal to ALPHA (the null hypothesis of CSR is rejected),
%              and 'false' otherwise.
%
%
% -------------------------------------------------------------------------

    % convert to column vectors to ensure consistent output format
    observed_PDF_x = observed_PDF_x(:);
    observed_PDF_y = observed_PDF_y(:);
    random_PDF_x = random_PDF_x(:);
    random_PDF_y = random_PDF_y(:);

    % regenerate input distributions over a global x-coordinate scheme
    delta_CDF_x = unique([observed_PDF_x; random_PDF_x]);
    [~, observedIndices] = ismember(observed_PDF_x, delta_CDF_x);
    [~, randomIndices] = ismember(random_PDF_x, delta_CDF_x);
    observed_PDF_y_global = zeros(size(delta_CDF_x));
    random_PDF_y_global = observed_PDF_y_global;
    observed_PDF_y_global(observedIndices) = observed_PDF_y;
    random_PDF_y_global(randomIndices) = random_PDF_y;

    % compute eCDFs from ePDFs
    observed_CDF_y = PDF2CDF(observed_PDF_y_global);
    random_CDF_y = PDF2CDF(random_PDF_y_global);

    % compute the test statistic
    delta_CDF_y = observed_CDF_y - random_CDF_y;
    [ks_p, ks_idx] = max(abs(delta_CDF_y));
    testStatistic = delta_CDF_y(ks_idx);

    % Approximate asymptotic p-value and evaluate null hypothesis (adapted
    % from MATLAB's kstest2 function).
    n = observed_nEvents * random_nEvents / (observed_nEvents + random_nEvents);
    lambda = max((sqrt(n) + 0.12 + 0.11 / sqrt(n)) * ks_p, 0);
    pValue = exp(-2 * lambda * lambda);
    verdict = (alpha >= pValue);

end

function [PDF_x, PDF_y] = ePDF(distances)
% Calculate the empirical probability density function (ePDF) of a set of
% distance measurements.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. DISTANCES - Nearest neighbor distances, specified as a 1D numeric
%                array. Missing values (e.g. NaN) are ignored.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. PDF_X - Distances defining the x-coordinates of the ePDF, formatted as
%            a numeric column vector of the unique values of DISTANCES in
%            ascending order. A distance of 0 is always included as the
%            first element so the ePDF is defined over the full distance
%            range. If DISTANCES contains no valid values, PDF_X is
%            returned as NaN.
%
% 2. PDF_Y - Event counts defining the y-coordinates of the ePDF,
%            formatted as a numeric column vector with the same size as
%            PDF_X, where each element is the number of times the
%            corresponding PDF_X distance occurs in DISTANCES. Counts are
%            not normalized to probabilities. If DISTANCES contains no
%            valid values, PDF_Y is returned as NaN.
%
%
% -------------------------------------------------------------------------

    distances(ismissing(distances)) = [];
    if isempty(distances)
        PDF_x = nan;
        PDF_y = nan;
    else
        % Force a column, because a 1-by-N input would make groupcounts
        % return cells.
        distances = distances(:);
        [PDF_y, PDF_x] = groupcounts(distances);
        PDF_x = double(PDF_x);

        % make sure PDF is defined for full distance range [0, maxDistance]
        if PDF_x(1) ~= 0
            PDF_x = [0; PDF_x];
            PDF_y = [0; PDF_y];
        end
    end

end

function [CDF_y] = PDF2CDF(PDF_y)
% Compute an empirical cumulative distribution function (eCDF) based on an
% input empirical probability density function (ePDF). This implementation
% guarantees that the last CDF y-coordinate will be exactly equal to 1.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. PDF_Y - Event counts (or probabilities) defining the y-coordinates of
%            an ePDF, specified as a 1D numeric array of non-negative
%            values with a positive sum.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. CDF_Y - Probabilities [0,1] defining the y-coordinates of the eCDF,
%            formatted as a numeric array with the same size as PDF_Y.
%            Computed as the cumulative sum of PDF_Y normalized by its
%            total, so the last element is exactly 1.
%
%
% -------------------------------------------------------------------------

    CDF_y = cumsum(PDF_y);
    CDF_y = CDF_y ./ CDF_y(end);

end
