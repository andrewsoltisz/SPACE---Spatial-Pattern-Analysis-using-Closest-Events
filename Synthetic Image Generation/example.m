% EXAMPLE Use gen_synthetic_masks to generate synthetic images of two
% point patterns, X and Y, whose Y-to-X spatial proximity is tuned by a
% single parameter, S, in [-1,1]: negative values disperse Y away from X,
% 0 makes Y independent of X, and positive values aggregate Y around X.
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
% Title: Synthetic Image Generation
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

%% Image parameters (change as needed)

im_sz = [500, 500]; % pixels
X_conc = 0.05;      % fraction of image pixels occupied by X, in [0,1]
Y_conc = 0.05;      % number of Y-events as a fraction of image pixels, in [0,1]
rng(0, "twister");  % reproducible images; remove for new images each run

%% Same X-pattern, Y-patterns ranging from dispersed to aggregated

S_values = [-0.8, -0.4, 0, 0.4, 0.8];
nImages = numel(S_values);

[Y_im, X_im] = gen_synthetic_masks(im_sz, X_conc, Y_conc, S_values(1));
Y_ims = cell(1, nImages);
Y_ims{1} = Y_im;
for iImage = 2:nImages
    Y_ims{iImage} = gen_synthetic_masks(im_sz, X_conc, Y_conc, S_values(iImage), X_im);
end

%% View results (X red, Y green, overlap yellow)

fig = figure("Position", [100, 300, 1400, 320]);
layout = tiledlayout(fig, 1, nImages, "TileSpacing", "compact", "Padding", "compact");
title(layout, "Synthetic Images: Y-to-X Spatial Proximity S");
for iImage = 1:nImages
    imshow(gen_overlay(X_im, Y_ims{iImage}), "Parent", nexttile(layout));
    title(sprintf("S = %.1f", S_values(iImage)));
end
