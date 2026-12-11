function generate_example_data(folder)
%GENERATE_EXAMPLE_DATA Generate the synthetic image masks used by the
% SPACE example scripts. Three groups of 50 images (100-by-100 pixels) are
% generated, each with a distinct Y-to-X spatial relationship: dispersed
% (dis), independent (ind), and aggregated (agg). The global random number
% generator is seeded so the data are identical on every run, and its
% previous state is restored afterwards.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   generate_example_data
%   generate_example_data(folder)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. FOLDER - (optional) Folder in which to save the data, specified as a
%             string scalar or character vector. It is created if it
%             does not exist. Default is "Example Data".
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
%   None. The following files are written to FOLDER:
%       X_mask.tif, Y_mask.tif, ROI_mask.tif     - one aggregated image,
%                                                  for example_single
%       X_mask_list.mat, Y_mask_list.mat,
%       ROI_mask_list.mat                        - dispersed group, for
%                                                  example_batch
%       {X,Y,ROI}_mask_list_{dis,ind,agg}.mat    - all three groups, for
%                                                  example_compare_groups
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
        folder (1,1) string = "Example Data"
    end



    % --------------- IMAGE PARAMETERS ---------------

    % seed the generator for reproducible data; restore it when done
    previousRNG = rng;
    restoreRNG = onCleanup(@() rng(previousRNG));
    rng(0, "twister");

    nImages = 50;
    mask_size = [100, 100];
    ROI_mask = true(mask_size);

    % vary each pattern's event concentration between images
    X_conc = abs(normrnd(0.02, 0.001, nImages, 1));
    Y_conc = abs(normrnd(0.02, 0.001, nImages, 1));

    % Y-to-X spatial proximity (S) of each group
    S_dis = normrnd(-0.55, 0.01, nImages, 1);
    S_ind = normrnd(0, 0.01, nImages, 1);
    S_agg = normrnd(0.8, 0.01, nImages, 1);



    % --------------- GENERATE IMAGES ---------------

    X_mask_list_dis = cell(nImages, 1);
    Y_mask_list_dis = cell(nImages, 1);
    X_mask_list_ind = cell(nImages, 1);
    Y_mask_list_ind = cell(nImages, 1);
    X_mask_list_agg = cell(nImages, 1);
    Y_mask_list_agg = cell(nImages, 1);
    for iImage = 1:nImages
        [Y_mask_list_dis{iImage}, X_mask_list_dis{iImage}] = gen_synthetic_masks(mask_size, X_conc(iImage), Y_conc(iImage), S_dis(iImage));
        [Y_mask_list_ind{iImage}, X_mask_list_ind{iImage}] = gen_synthetic_masks(mask_size, X_conc(iImage), Y_conc(iImage), S_ind(iImage));
        [Y_mask_list_agg{iImage}, X_mask_list_agg{iImage}] = gen_synthetic_masks(mask_size, X_conc(iImage), Y_conc(iImage), S_agg(iImage));
    end
    ROI_mask_list_dis = repmat({ROI_mask}, nImages, 1);
    ROI_mask_list_ind = ROI_mask_list_dis;
    ROI_mask_list_agg = ROI_mask_list_dis;



    % --------------- SAVE DATA ---------------

    if ~isfolder(folder)
        mkdir(folder);
    end

    % one aggregated image for example_single
    imwrite(X_mask_list_agg{1}, fullfile(folder, "X_mask.tif"));
    imwrite(Y_mask_list_agg{1}, fullfile(folder, "Y_mask.tif"));
    imwrite(ROI_mask_list_agg{1}, fullfile(folder, "ROI_mask.tif"));

    % dispersed group for example_batch
    X_mask_list = X_mask_list_dis;
    Y_mask_list = Y_mask_list_dis;
    ROI_mask_list = ROI_mask_list_dis;
    save(fullfile(folder, "X_mask_list.mat"), "X_mask_list");
    save(fullfile(folder, "Y_mask_list.mat"), "Y_mask_list");
    save(fullfile(folder, "ROI_mask_list.mat"), "ROI_mask_list");

    % all groups for example_compare_groups
    save(fullfile(folder, "X_mask_list_dis.mat"), "X_mask_list_dis");
    save(fullfile(folder, "Y_mask_list_dis.mat"), "Y_mask_list_dis");
    save(fullfile(folder, "ROI_mask_list_dis.mat"), "ROI_mask_list_dis");
    save(fullfile(folder, "X_mask_list_ind.mat"), "X_mask_list_ind");
    save(fullfile(folder, "Y_mask_list_ind.mat"), "Y_mask_list_ind");
    save(fullfile(folder, "ROI_mask_list_ind.mat"), "ROI_mask_list_ind");
    save(fullfile(folder, "X_mask_list_agg.mat"), "X_mask_list_agg");
    save(fullfile(folder, "Y_mask_list_agg.mat"), "Y_mask_list_agg");
    save(fullfile(folder, "ROI_mask_list_agg.mat"), "ROI_mask_list_agg");

end



%% Synthetic Image Generation Functions
% Local copies of gen_synthetic_masks and its helpers from the 'Synthetic
% Image Generation' folder of this repository, so the SPACE folder runs on
% its own. Keep them identical to that file.

function [Y_im, X_im, Y_n, X_n] = gen_synthetic_masks(im_sz, X_conc, Y_conc, S, X_im)
% Generate synthetic masks of point patterns X and Y whose Y-to-X spatial
% proximity is tuned by S in [-1,1]. See gen_synthetic_masks.m in the
% Synthetic Image Generation folder for full documentation.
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
