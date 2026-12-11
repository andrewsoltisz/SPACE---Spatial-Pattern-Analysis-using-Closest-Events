function [isotropic_mask, isotropic_ROI, calibration_new] = isotropic_replacement(anisotropic_mask, anisotropic_ROI, calibration_old, calibration_new)
%ISOTROPIC_REPLACEMENT Correct the spatial anisotropy of binary image
% masks (e.g. coarser sampling along z than along x and y) without
% interpolation, so signal morphology and pixel counts are preserved. A
% blank template with the same real-world extent but isotropic (cubic)
% pixels is created, and each signal ('true') pixel of the original mask
% is placed into the template pixel closest to its original real-world
% position.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   [isotropic_mask, isotropic_ROI, calibration_new] = ...
%       isotropic_replacement(anisotropic_mask, anisotropic_ROI, calibration_old)
%   [___] = isotropic_replacement(___, calibration_new)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. ANISOTROPIC_MASK - Signal positions in the original (anisotropic)
%                       image, specified as a logical matrix of any
%                       dimension with signal represented by 'true'
%                       elements, or as a cell array of such matrices (all
%                       the same size) to resample several masks with one
%                       call. Matrix size must match ANISOTROPIC_ROI.
%
% 2. ANISOTROPIC_ROI - Region-of-interest (ROI) of the original image,
%                      specified as a logical matrix with the same size as
%                      the matrices of ANISOTROPIC_MASK. If you have no
%                      ROI, use true(size(mask)). The resampled ROI must
%                      be passed to SPACE as its MASK_ROI input, because it
%                      marks which isotropic pixels correspond to pixels of
%                      the original image.
%
% 3. CALIBRATION_OLD - Real-world side length of the original pixels along
%                      each dimension, specified as a row vector of
%                      positive numbers in matrix dimension order (rows,
%                      columns, frames), i.e. (y, x, z). It must have one
%                      element per dimension of ANISOTROPIC_MASK.
%
% 4. CALIBRATION_NEW - (optional) Real-world side length of the isotropic
%                      output pixels, specified as a positive numeric
%                      scalar no larger than the smallest element of
%                      CALIBRATION_OLD. If omitted, it is the smallest
%                      element of CALIBRATION_OLD, unless that is larger
%                      than the largest element divided by sqrt(3), in
%                      which case it is the smallest element divided by
%                      sqrt(3). Subdividing to at most the largest element
%                      divided by sqrt(3) keeps the rounding error on any
%                      pairwise pixel distance below the coarsest original
%                      resolution.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. ISOTROPIC_MASK - Resampled ANISOTROPIC_MASK with isotropic pixels,
%                     formatted the same as ANISOTROPIC_MASK (a logical
%                     matrix, or a column cell array of logical matrices).
%
% 2. ISOTROPIC_ROI - Resampled ANISOTROPIC_ROI with isotropic pixels,
%                    formatted as a logical matrix.
%
% 3. CALIBRATION_NEW - Real-world side length of the isotropic pixels,
%                      formatted as a positive numeric scalar. Pass this
%                      to SPACE as its PIXELSIZE input.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Resample two channels of a confocal stack and analyze them with SPACE
%   [masks, ROI, pixelSize] = isotropic_replacement({ch1, ch2}, ...
%       true(size(ch1)), [0.024, 0.024, 0.15]);
%   Results = SPACE(masks{1}, masks{2}, ROI, pixelSize);
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Isotropic Replacement
% Citation: Andrew M Soltisz, Peter F Craigmile, Rengasayee
%           Veeraraghavan. Spatial Pattern Analysis using Closest Events
%           (SPACE)—A Nearest Neighbor Point Pattern Analysis Framework
%           for Assessing Spatial Relationships from Digital Images.
%           Microscopy and Microanalysis, 2024, ozae022,
%           https://doi.org/10.1093/mam/ozae022.
% Author: Andrew M. Soltisz
% Contact: andysoltisz@gmail.com
% GitHub: https://github.com/andrewsoltisz/SPACE---Spatial-Pattern-Analysis-using-Closest-Events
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
        anisotropic_mask {mustBeMaskOrMaskList}
        anisotropic_ROI  logical {mustMatchMaskSize(anisotropic_ROI, anisotropic_mask)}
        calibration_old  (1,:) {mustBeNumeric, mustBeReal, mustBeFinite, mustBePositive, ...
                                mustMatchDimensionality(calibration_old, anisotropic_ROI)}
        calibration_new  {mustBeCalibrationNew(calibration_new, calibration_old)} = missing
    end

    % accept a single mask by wrapping it in a cell array
    isSingleMask = ~iscell(anisotropic_mask);
    if isSingleMask
        anisotropic_mask = {anisotropic_mask};
    end
    anisotropic_mask = anisotropic_mask(:);
    calibration_old = double(calibration_old);



    % --------------- NEW PIXEL SIZE ---------------

    % Default: the smallest original pixel size, unless it exceeds the
    % largest original pixel size divided by sqrt(3), in which case the
    % smallest original pixel size divided by sqrt(3).
    if isa(calibration_new, "missing")
        [min_cal, min_idx] = min(calibration_old);
        [~, max_idx] = max(calibration_old);
        sqrt3_cal = calibration_old / sqrt(3);
        if min_cal <= sqrt3_cal(max_idx)
            calibration_new = min_cal;
        else
            calibration_new = sqrt3_cal(min_idx);
        end
    end
    calibration_new = double(calibration_new);



    % --------------- RESAMPLE ---------------

    % Pad the image size with trailing singleton dimensions so it has one
    % element per calibration value (e.g. a 2D mask with a 3-element
    % calibration is treated as a single frame).
    nDims = numel(calibration_old);
    im_sz_old = size(anisotropic_ROI, 1:nDims);
    scale_factors = calibration_old ./ calibration_new;
    im_sz_new = round(im_sz_old .* scale_factors);

    % map every original pixel to the isotropic pixel nearest its
    % real-world position
    nPixels = prod(im_sz_old);
    old_subscripts = cell(1, nDims);
    [old_subscripts{:}] = ind2sub(im_sz_old, (1:nPixels)');
    new_subscripts = round(cell2mat(old_subscripts) .* scale_factors);
    new_subscripts = num2cell(new_subscripts, 1);
    replacement_indices = sub2ind(im_sz_new, new_subscripts{:});

    % place each mask's signal pixels into a blank isotropic template
    isotropic_template = false(im_sz_new);
    isotropic_mask = cellfun(@(mask) replace_pixels(replacement_indices, isotropic_template, mask), ...
        anisotropic_mask, "UniformOutput", false);
    isotropic_ROI = replace_pixels(replacement_indices, isotropic_template, anisotropic_ROI);

    % return a matrix if a single matrix was input
    if isSingleMask
        isotropic_mask = isotropic_mask{1};
    end

end



%% Input Validation Functions

function mustBeMaskOrMaskList(masks)
% Validate MASKS as a non-empty logical matrix, or a non-empty cell array
% of non-empty logical matrices which all have the same size. Used in the
% arguments block of ISOTROPIC_REPLACEMENT.
%
%
% -------------------------------------------------------------------------

    if ~iscell(masks)
        masks = {masks};
    end
    isValidMask = cellfun(@(m) islogical(m) && ~isempty(m) && ~issparse(m), masks);
    if isempty(masks) || ~all(isValidMask)
        error("isotropic_replacement:invalidMask", ...
            "ANISOTROPIC_MASK must be a non-empty, non-sparse logical matrix or a cell array of them.");
    end
    sizes = cellfun(@size, masks, "UniformOutput", false);
    if ~all(cellfun(@(sz) isequal(sz, sizes{1}), sizes))
        error("isotropic_replacement:sizeMismatch", "All masks in ANISOTROPIC_MASK must have the same size.");
    end

end

function mustMatchMaskSize(ROI, masks)
% Validate that ROI has the same size as the mask(s). Used in the
% arguments block of ISOTROPIC_REPLACEMENT.
%
%
% -------------------------------------------------------------------------

    if iscell(masks)
        masks = masks{1};
    end
    if ~isequal(size(ROI), size(masks))
        error("isotropic_replacement:sizeMismatch", ...
            "Size of ANISOTROPIC_ROI ([%s]) does not match the size of ANISOTROPIC_MASK ([%s]).", ...
            num2str(size(ROI)), num2str(size(masks)));
    end

end

function mustMatchDimensionality(calibration_old, ROI)
% Validate that CALIBRATION_OLD has at least one element per
% non-singleton trailing dimension of the image, i.e. no fewer elements
% than ndims(ROI). Used in the arguments block of ISOTROPIC_REPLACEMENT.
%
%
% -------------------------------------------------------------------------

    if numel(calibration_old) < ndims(ROI)
        error("isotropic_replacement:dimensionMismatch", ...
            "CALIBRATION_OLD must have one element per image dimension (%d). It has %d elements.", ...
            ndims(ROI), numel(calibration_old));
    end

end

function mustBeCalibrationNew(calibration_new, calibration_old)
% Validate CALIBRATION_NEW as either 'missing' (use the default) or a
% positive, finite numeric scalar no larger than the smallest element of
% CALIBRATION_OLD. Used in the arguments block of ISOTROPIC_REPLACEMENT.
%
%
% -------------------------------------------------------------------------

    if isa(calibration_new, "missing")
        return;
    end
    if ~(isnumeric(calibration_new) && isscalar(calibration_new) && isreal(calibration_new) && ...
            isfinite(calibration_new) && calibration_new > 0)
        error("isotropic_replacement:invalidCalibration", ...
            "CALIBRATION_NEW must be a positive, finite numeric scalar.");
    end
    if calibration_new > min(calibration_old)
        error("isotropic_replacement:invalidCalibration", ...
            "CALIBRATION_NEW (%g) must not exceed the smallest element of CALIBRATION_OLD (%g).", ...
            calibration_new, min(calibration_old));
    end

end



%% Helper Functions

function [isotropic_mask] = replace_pixels(replacement_indices, isotropic_mask, anisotropic_mask)
% Place the 'true' pixels of ANISOTROPIC_MASK into ISOTROPIC_MASK at the
% isotropic pixels given by REPLACEMENT_INDICES, which lists the isotropic
% linear index of every original pixel.
%
%
% -------------------------------------------------------------------------

    isotropic_mask(replacement_indices(anisotropic_mask(:))) = true;

end
