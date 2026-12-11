function [im] = gen_overlay(X_mask, Y_mask)
%GEN_OVERLAY Combine two 2-dimensional (2D) binary image masks into one
% RGB image, with the first mask in the red channel and the second in the
% green channel, so overlapping events appear yellow.
%
%
% -------------------------------------------------------------------------
% SYNTAX:
%
%   im = gen_overlay(X_mask, Y_mask)
%
%
% -------------------------------------------------------------------------
% INPUTS:
%
% 1. X_MASK - Events of pattern X, specified as a 2D logical or numeric
%             matrix with values in [0,1]. Shown in red.
%
% 2. Y_MASK - Events of pattern Y, specified the same as X_MASK and with
%             the same size. Shown in green.
%
%
% -------------------------------------------------------------------------
% OUTPUTS:
%
% 1. IM - Overlay image, formatted as an M-by-N-by-3 double RGB image,
%         where M-by-N is the size of X_MASK.
%
%
% -------------------------------------------------------------------------
% EXAMPLES:
%
%   Show two masks overlaid, enlarged 4x
%   imshow(imresize(gen_overlay(X_mask, Y_mask), 4, "nearest"));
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
        X_mask (:,:) {mustBeNumericOrLogical, mustBeReal}
        Y_mask (:,:) {mustBeNumericOrLogical, mustBeReal, mustMatchSize(Y_mask, X_mask)}
    end



    % --------------- CREATE OVERLAY ---------------

    im = zeros([size(X_mask), 3]);
    im(:, :, 1) = X_mask;
    im(:, :, 2) = Y_mask;

end



%% Input Validation Functions

function mustMatchSize(Y_mask, X_mask)
% Validate that Y_MASK has the same size as X_MASK. Used in the arguments
% block of GEN_OVERLAY.
%
%
% -------------------------------------------------------------------------

    if ~isequal(size(Y_mask), size(X_mask))
        error("gen_overlay:sizeMismatch", ...
            "Size of Y_MASK ([%s]) does not match the size of X_MASK ([%s]).", ...
            num2str(size(Y_mask)), num2str(size(X_mask)));
    end

end
