function [Y_im, X_im, Y_n, X_n] = gen_synthetic_masks(im_sz, X_conc, Y_conc, S, X_im)
%GEN_SYNTHETIC_MASKS Generate synthetic binary image masks of two point
% patterns, X and Y, where the spatial proximity of Y-events to X-events
% is tuned by a single parameter, S.
%
% X-events are placed at random pixels, without replacement. Each Y-event
% is then assigned a distance-to-X with the inverse-CDF method, from the
% distribution of distances between every pixel and its nearest X-event
% (the distribution expected under complete spatial randomness, CSR)
% after biasing it with an S-dependent transfer function, and is placed,
% with replacement, at a random pixel with that distance.
%   S = 0      - Y is independent of X (CSR).
%   S > 0      - Y is aggregated around X; S = 1 places every Y-event on
%                an X-event (100% overlap).
%   S < 0      - Y is dispersed away from X; S = -1 places every Y-event
%                at the pixel(s) farthest from X.
% Intermediate values of S produce intermediate spatial relationships.
%
% Warning: Y-events are assigned with a memory-intensive vectorized
% algorithm, so images with more than about 1e6 pixels may exhaust memory,
% depending on the system.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   [Y_im, X_im] = gen_synthetic_masks(im_sz, X_conc, Y_conc, S)
%   [Y_im, X_im] = gen_synthetic_masks(im_sz, X_conc, Y_conc, S, X_im)
%   [Y_im, X_im, Y_n, X_n] = gen_synthetic_masks(___)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. IM_SZ - Image size, specified as a row vector of positive integers.
%
% 2. X_CONC - Fraction of image pixels occupied by X-events, specified as
%             a numeric scalar in [0,1]. Ignored if X_IM is provided.
%
% 3. Y_CONC - Number of Y-events as a fraction of the image pixel count,
%             specified as a numeric scalar in [0,1]. Because Y-events are
%             placed with replacement, the number of 'true' pixels in Y_IM
%             (Y_N) can be smaller.
%
% 4. S - Y-to-X spatial proximity, specified as a numeric scalar in
%        [-1,1]. See above.
%
% 5. X_IM - (optional) Existing X-mask, specified as a logical matrix of
%           size IM_SZ, e.g. to generate several Y-masks for the same X.
%           If omitted, a new X-mask is generated.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. Y_IM - Y-mask, formatted as a logical matrix of size IM_SZ.
%
% 2. X_IM - X-mask, formatted as a logical matrix of size IM_SZ.
%
% 3. Y_N - Number of 'true' pixels in Y_IM, formatted as a numeric scalar.
%
% 4. X_N - Number of 'true' pixels in X_IM, formatted as a numeric scalar.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   1000-by-1000 image, 10% of pixels per pattern, Y aggregated around X
%   [Y_im, X_im] = gen_synthetic_masks([1000, 1000], 0.1, 0.1, 0.8);
%
%   New dispersed Y-mask for the same X-mask
%   Y_im2 = gen_synthetic_masks([1000, 1000], 0.1, 0.1, -0.5, X_im);
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Synthetic Image Generation
% Citation: Andrew M Soltisz, Peter F Craigmile, Rengasayee
%           Veeraraghavan. Spatial Pattern Analysis using Closest Events
%           (SPACE)—A Nearest Neighbor Point Pattern Analysis Framework
%           for Assessing Spatial Relationships from Digital Images.
%           Microscopy and Microanalysis, 2024, ozae022,
%           https://doi.org/10.1093/mam/ozae022.
% Author: Andrew M. Soltisz
% Contact: andysoltisz@gmail.com
% GitHub: https://github.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events
% Requirements: Image Processing Toolbox, Statistics and Machine Learning
%               Toolbox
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
        im_sz  (1,:) {mustBeNumeric, mustBeNonempty, mustBeInteger, mustBePositive}
        X_conc (1,1) {mustBeNumeric, mustBeReal, mustBeGreaterThanOrEqual(X_conc, 0), mustBeLessThanOrEqual(X_conc, 1)}
        Y_conc (1,1) {mustBeNumeric, mustBeReal, mustBeGreaterThanOrEqual(Y_conc, 0), mustBeLessThanOrEqual(Y_conc, 1)}
        S      (1,1) {mustBeNumeric, mustBeReal, mustBeGreaterThanOrEqual(S, -1), mustBeLessThanOrEqual(S, 1)}
        X_im   {mustBeXImage(X_im, im_sz)} = missing
    end

    im_sz = double(im_sz);
    im_n_pixels = prod(im_sz);



    % --------------- CREATE X-MASK ---------------

    % place X-events at random pixels, without replacement, unless an
    % X-mask was provided
    if isa(X_im, "missing")
        X_n_points = round(X_conc * im_n_pixels);
        X_idx = randperm(im_n_pixels, X_n_points);
        X_im = false(im_sz);
        X_im(X_idx) = true;
    end
    X_n = sum(X_im, "all");



    % --------------- ASSIGNMENT DISTRIBUTION ---------------

    % Distances from every pixel to the nearest X-event form the
    % distribution of Y-to-X distances expected under complete spatial
    % randomness (CSR). Filtering its ePDF with the S-dependent transfer
    % function biases it toward smaller (S > 0) or larger (S < 0)
    % distances.
    X_dt = bwdist(X_im);
    [X_pdf_x, X_pdf_y] = epdf(X_dt(:));
    filter_y = pdf_filter(S, X_pdf_x);
    X_pdf_y_filt = filter_y .* X_pdf_y';
    X_cdf_y_filt = cumsum(X_pdf_y_filt);
    X_cdf_y_filt = X_cdf_y_filt ./ X_cdf_y_filt(end);



    % --------------- CREATE Y-MASK ---------------

    Y_n_points = round(Y_conc * im_n_pixels);

    % interp1 (used below) requires unique sample values. Adjacent
    % uniques are used to avoid skipping over the curved transition
    % between 0 and 1 for CDFs with sudden changes (when S is close to
    % +/-1). This transition is on the right ('last') when S < 0 and on the
    % left ('first') when S > 0.
    if S < 0
        [X_cdf_y_uniq, idxUnique] = unique(X_cdf_y_filt', "last");
    else
        [X_cdf_y_uniq, idxUnique] = unique(X_cdf_y_filt', "first");
    end

    % inverse-CDF method: give each Y-event a random CDF value within the
    % CDF's range, then the distance at that CDF value
    X_cdf_x_iF = X_pdf_x(idxUnique);
    Y_cdf_y = (X_cdf_y_uniq(end) - X_cdf_y_uniq(1)) .* rand([1, Y_n_points]) + X_cdf_y_uniq(1);
    if isscalar(X_cdf_y_uniq)
        Y_cdf_x = repelem(X_cdf_x_iF, Y_n_points);
    else
        Y_cdf_x = interp1(X_cdf_y_uniq, X_cdf_x_iF, Y_cdf_y);
    end

    % Assign each Y-event, with replacement, to a random pixel whose
    % distance from X is closest to its assigned distance. Pixels are
    % sorted by distance so each unique distance spans a contiguous range
    % of sorted indices [idxLow, idxHigh]. Events in the last range have no
    % following range start, so their upper bound is the last pixel.
    [X_dt_sorted_vals, X_dt_sorted_idx] = sort(X_dt(:));
    [distUnique, distIdx] = unique(X_dt_sorted_vals);
    [~, Y_distIdx] = min(abs(Y_cdf_x - distUnique), [], 1);
    idxLow = distIdx(Y_distIdx);
    isLastRange = Y_distIdx == numel(distIdx);
    idxHigh = zeros(Y_n_points, 1);
    idxHigh(isLastRange) = im_n_pixels;
    idxHigh(~isLastRange) = distIdx(Y_distIdx(~isLastRange) + 1) - 1;
    Y_idx = X_dt_sorted_idx(round((idxHigh - idxLow) .* rand([Y_n_points, 1]) + idxLow));

    Y_im = false(im_sz);
    Y_im(Y_idx) = true;
    Y_n = sum(Y_im, "all");

end



%% Input Validation and Helper Functions

function mustBeXImage(X_im, im_sz)
% Validate X_IM as either 'missing' (generate a new X-mask) or a logical
% matrix with size IM_SZ. Used in the arguments block of
% GEN_SYNTHETIC_MASKS.
%
%
% -------------------------------------------------------------------------

    if isa(X_im, "missing")
        return;
    end
    if ~islogical(X_im) || ~isequal(size(X_im), double(im_sz))
        error("gen_synthetic_masks:invalidXImage", ...
            "X_IM must be a logical matrix with size IM_SZ ([%s]). Input has class '%s' and size [%s].", ...
            num2str(im_sz), class(X_im), num2str(size(X_im)));
    end

end

function [filter_y] = pdf_filter(S, x_range)
% Build the transfer function which filters the ePDF of Y-to-X distances.
% |S| is mapped to the standard deviation (sigma) of a half-normal
% distribution through an empirical, logarithmically spaced function
% (sigma from about 4 at S = 0 down to about 0.026 at |S| = 1). The
% half-normal, defined over the normalized distance range [0,1] and scaled
% to a maximum of 1, favors small distances; for S < 0 it is mirrored to
% favor large distances. S = 0 leaves the ePDF unchanged and |S| = 1
% keeps only the smallest (S = 1) or largest (S = -1) distance.
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. S - Y-to-X spatial proximity, specified as a numeric scalar in
%        [-1,1].
%
% 2. X_RANGE - Distances (x-coordinates) of the ePDF to be filtered,
%              specified as a numeric vector.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. FILTER_Y - Filter value at each element of X_RANGE, formatted as a
%               numeric row vector with a maximum of 1.
%
%
% -------------------------------------------------------------------------

    % map |S| to the half-normal standard deviation
    res = 100;
    transfer_y = logspace(-1.585, 0.60206, res);
    transfer_x = linspace(1, 0, res);
    S_abs = abs(S);
    sigma = interp1(transfer_x, transfer_y, S_abs, "pchip");

    % build the filter over the normalized distance range [0,1]
    n_x = numel(x_range);
    filter_y = zeros(1, n_x);
    filter_x = linspace(0, 1, n_x);
    if S_abs == 1
        % degenerate cases: S = +1 or S = -1
        filter_y(1) = 1;
    elseif S == 0
        % complete spatial randomness
        filter_y(:) = 1;
    else
        filter_y = pdf(makedist("HalfNormal", "mu", 0, "sigma", sigma), filter_x);
    end
    filter_y = filter_y ./ max(filter_y);

    % filters for negative S mirror those for positive S
    if S < 0
        filter_y = flip(filter_y);
    end

end

function [pdf_x, pdf_y] = epdf(distances)
% Calculate the empirical probability density function (ePDF) of a set of
% distances: the unique distances in ascending order (PDF_X, with 0 always
% first) and the number of times each occurs (PDF_Y), both formatted as
% numeric column vectors.
%
%
% -------------------------------------------------------------------------

    [pdf_y, pdf_x] = groupcounts(distances(:));

    % make sure the ePDF is defined over the full range [0, maxDistance]
    if pdf_x(1) ~= 0
        pdf_x = [0; pdf_x];
        pdf_y = [0; pdf_y];
    end

end
