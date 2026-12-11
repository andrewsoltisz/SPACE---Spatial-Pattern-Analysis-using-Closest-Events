function tests = test_SPACE
%TEST_SPACE Unit tests for the SPACE repository: SPACE, SPACE_batch, the
% plotting and statistics helpers, isotropic_replacement, and
% gen_synthetic_masks.
%
% Run from the repository root or the tests folder:
%   results = runtests("tests/test_SPACE.m");
%   table(results)
%
%
% -------------------------------------------------------------------------
% AUTHORSHIP:
%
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

    tests = functiontests(localfunctions);

end



%% Fixtures

function setupOnce(testCase)
    root = fileparts(fileparts(mfilename("fullpath")));
    testCase.TestData.OriginalPath = addpath( ...
        fullfile(root, "SPACE"), ...
        fullfile(root, "Isotropic Replacement"), ...
        fullfile(root, "Synthetic Image Generation"));
    testCase.TestData.OriginalVisibility = get(groot, "DefaultFigureVisible");
    set(groot, "DefaultFigureVisible", "off");
end

function teardownOnce(testCase)
    path(testCase.TestData.OriginalPath);
    set(groot, "DefaultFigureVisible", testCase.TestData.OriginalVisibility);
    close all;
end



%% SPACE

function testKnownAnswer(testCase)
    % 1-by-5 image: landmark at pixel 1, subject at pixel 2. Distances to
    % the landmark are 0:4, so the observed CDF steps to 1 at distance 1
    % and the random CDF rises 0.2 per pixel.
    subject = logical([0 1 0 0 0]);
    landmark = logical([1 0 0 0 0]);
    R = SPACE(subject, landmark);

    verifyEqual(testCase, R.Observed_Event_Count, 1);
    verifyEqual(testCase, R.Random_Event_Count, 5);
    verifyEqual(testCase, R.Delta_CDF_x{1}, (0:4)');
    verifyEqual(testCase, R.Delta_CDF_y{1}, [-0.2; 0.6; 0.4; 0.2; 0], "AbsTol", 1e-12);
    verifyEqual(testCase, R.Spatial_Association_Index, 0.6, "AbsTol", 1e-12);

    % asymptotic Kolmogorov-Smirnov p-value, as in kstest2
    n = 1 * 5 / (1 + 5);
    lambda = (sqrt(n) + 0.12 + 0.11 / sqrt(n)) * 0.6;
    verifyEqual(testCase, R.Spatial_Association_pValue, exp(-2 * lambda^2), "RelTol", 1e-12);
    verifyFalse(testCase, R.Spatial_Association_Verdict);
end

function testOutputShape(testCase)
    R = SPACE(rand(30) < 0.1, rand(30) < 0.1);
    verifySize(testCase, R, [1, 13]);
end

function testPixelSizeScalesDistancesOnly(testCase)
    rng(1);
    x = rand(40) < 0.05;
    y = rand(40) < 0.05;
    R1 = SPACE(x, y);
    R2 = SPACE(x, y, [], 0.5);
    verifyEqual(testCase, R2.Observed_x{1}, R1.Observed_x{1} * 0.5, "RelTol", 1e-6);
    verifyEqual(testCase, R2.Spatial_Association_Index, R1.Spatial_Association_Index);
    verifyEqual(testCase, R2.Spatial_Association_pValue, R1.Spatial_Association_pValue);
end

function testEmptyPlaceholdersMatchDefaults(testCase)
    rng(2);
    x = rand(40) < 0.05;
    y = rand(40) < 0.05;
    verifyEqual(testCase, SPACE(x, y, [], [], 0.05), SPACE(x, y));
    verifyEqual(testCase, SPACE(x, y, true(40), 1), SPACE(x, y));
end

function testROIExcludesOutsideEvents(testCase)
    x = false(20); x(5, 5) = true; x(15, 15) = true;
    y = false(20); y(5, 6) = true;
    roi = false(20); roi(1:10, 1:10) = true;
    R = SPACE(x, y, roi);
    verifyEqual(testCase, R.Observed_Event_Count, 1);
    verifyEqual(testCase, R.Random_Event_Count, 100);
end

function testNumericROIMatchesLogical(testCase)
    rng(3);
    x = rand(30) < 0.1;
    y = rand(30) < 0.1;
    roi = rand(30) < 0.8;
    verifyEqual(testCase, SPACE(x, y, double(roi)), SPACE(x, y, roi));
end

function testFailStates(testCase)
    rng(4);
    x = rand(30) < 0.1;
    y = rand(30) < 0.1;
    cases = {{false(30), y}, {x, false(30)}, {true(30), y}, {x, true(30)}, {x, y, ~x & ~y}};
    for iCase = 1:numel(cases)
        R = SPACE(cases{iCase}{:});
        verifySize(testCase, R, [1, 13]);
        verifyTrue(testCase, isnan(R.Spatial_Association_Index));
        verifyTrue(testCase, isnan(R.Random_Event_Count));
    end
    verifyEqual(testCase, SPACE(x, false(30)).Observed_Event_Count, sum(x, "all"));
end

function testInvalidInputs(testCase)
    x = rand(20) < 0.1;
    y = rand(20) < 0.1;
    verifyError(testCase, @() SPACE(x, y, [], -1), "SPACE:invalidPixelSize");
    verifyError(testCase, @() SPACE(x, y, [], Inf), "SPACE:invalidPixelSize");
    verifyError(testCase, @() SPACE(x, y, [], '5'), "SPACE:invalidPixelSize");
    verifyError(testCase, @() SPACE(sparse(x), y), "SPACE:invalidMask");
    verifyError(testCase, @() SPACE(double(x), y), "SPACE:invalidMask");
    verifyError(testCase, @() SPACE(false(0), false(0)), "SPACE:invalidMask");
    verifyError(testCase, @() SPACE(x, y(1:10, :)), "SPACE:imageSizeMismatch");
    verifyError(testCase, @() SPACE(x, y, true(10)), "SPACE:imageSizeMismatch");
    verifyError(testCase, @() SPACE(x, y, [], 1, 1), "MATLAB:validators:mustBeLessThan");
    verifyError(testCase, @() SPACE(x, y, [], 1, NaN), "MATLAB:validators:mustBeGreaterThan");
end

function test3D(testCase)
    rng(5);
    R = SPACE(rand(20, 20, 10) < 0.05, rand(20, 20, 10) < 0.05);
    verifyFalse(testCase, isnan(R.Spatial_Association_Index));
end



%% SPACE_batch

function testBatchIgnoresFailedRows(testCase)
    % adding failed analyses must not change any batch function or the
    % global result
    [X, Y] = syntheticGroup(10, 0.6);
    Good = analyzeGroup(X, Y);
    Failed = [SPACE(false(size(X{1})), Y{1}); SPACE(X{1}, true(size(X{1})))];
    Bgood = SPACE_batch(Good);
    Bmixed = SPACE_batch([Good; Failed]);
    fields = ["Observed_CDF_y_Median", "Observed_CDF_y_Lower", "Observed_CDF_y_Upper", ...
        "Random_CDF_y_Median", "Delta_CDF_y_Median", "Delta_CDF_y_Lower", "Delta_CDF_y_Upper", ...
        "Global_Spatial_Association_Index", "Global_CSR_Verdict"];
    for f = fields
        verifyEqual(testCase, Bmixed.(f), Bgood.(f), f);
    end
    verifyEqual(testCase, Bmixed.Sample_Size, height(Good) + 2);
end

function testBatchGlobalIndexLocation(testCase)
    % When CSR is rejected, the global index must be the median delta
    % function at the distance where the envelope deviates most from 0.
    [X, Y] = syntheticGroup(15, 0.8);
    B = SPACE_batch(analyzeGroup(X, Y));
    verifyTrue(testCase, logical(B.Global_CSR_Verdict));
    lower = B.Delta_CDF_y_Lower{1};
    upper = B.Delta_CDF_y_Upper{1};
    deviation = max(lower, 0) + max(-upper, 0);
    [~, iMax] = max(deviation);
    verifyEqual(testCase, B.Global_Spatial_Association_Index, B.Delta_CDF_y_Median{1}(iMax));
end

function testBatchAllFailed(testCase)
    R = [SPACE(false(10), rand(10) < 0.2); SPACE(false(10), rand(10) < 0.2)];
    B = SPACE_batch(R);
    verifySize(testCase, B, [1, 21]);
    verifyTrue(testCase, isnan(B.Global_Spatial_Association_Index));
end

function testBatchInvalidInput(testCase)
    R = SPACE(rand(10) < 0.2, rand(10) < 0.2);
    verifyError(testCase, @() SPACE_batch(R(:, 1:12)), "SPACE_batch:invalidFields");
    verifyError(testCase, @() SPACE_batch(R([], :)), "SPACE_batch:emptyInput");
end



%% Helpers: ttest2w, plotting

function testTtest2w(testCase)
    x = [0.1; 0.2; 0.3];
    verifyEqual(testCase, ttest2w(x, x, [1; 2; 3], [1; 2; 3]), 1, "AbsTol", 1e-12);
    [p, h] = ttest2w(zeros(5, 1) + (1:5)' / 100, ones(5, 1) + (1:5)' / 100, ones(5, 1), ones(5, 1));
    verifyLessThan(testCase, p, 1e-6);
    verifyEqual(testCase, h, 1);
    verifyError(testCase, @() ttest2w(x, x, [1; 2], [1; 2; 3]), "ttest2w:sizeMismatch");
end

function testPlotting(testCase)
    [X, Y] = syntheticGroup(5, 0.5);
    RX = analyzeGroup(X, Y);
    RY = analyzeGroup(Y, X);
    f1 = plot_SPACE(RX(1, :), RY(1, :));
    f2 = plot_SPACE(SPACE_batch(RX), SPACE_batch(RY), Names=["A", "B"]);
    f3 = plot_phase_diagram({RX.Spatial_Association_Index}, {RY.Spatial_Association_Index}, GroupNames="G");
    verifyClass(testCase, f1, "matlab.ui.Figure");
    verifyClass(testCase, f2, "matlab.ui.Figure");
    verifyClass(testCase, f3, "matlab.ui.Figure");
    verifyError(testCase, @() plot_SPACE(RX, RY), "plot_SPACE:invalidResults");
    close([f1, f2, f3]);

    % plot_error must not change the caller's hold state
    ax = axes(figure);
    plot_error((1:3)', (1:3)', (0:2)', (2:4)', Parent=ax);
    verifyFalse(testCase, ishold(ax));
    hold(ax, "on");
    plot_error((1:3)', (1:3)', (0:2)', (2:4)', Parent=ax);
    verifyTrue(testCase, ishold(ax));
    close(ancestor(ax, "figure"));
end



%% Isotropic Replacement

function testIsotropic3DPreservesPixels(testCase)
    rng(6);
    mask = rand(30, 30, 5) < 0.05;
    [iso, isoROI, cal] = isotropic_replacement(mask, true(size(mask)), [0.024, 0.024, 0.15]);
    verifyEqual(testCase, nnz(iso), nnz(mask));
    verifyEqual(testCase, nnz(isoROI), numel(mask));
    verifyEqual(testCase, cal, 0.024, "RelTol", 1e-12); % smallest calibration, since 0.024 <= 0.15/sqrt(3)
    verifyEqual(testCase, size(iso), round([30, 30, 5] .* [0.024, 0.024, 0.15] / cal));
end

function testIsotropic2DAndCell(testCase)
    rng(7);
    m1 = rand(40, 20) < 0.1;
    m2 = rand(40, 20) < 0.1;
    [iso, isoROI] = isotropic_replacement({m1; m2}, true(40, 20), [0.1, 0.3]);
    verifySize(testCase, iso, [2, 1]);
    verifyEqual(testCase, nnz(iso{1}), nnz(m1));
    verifyEqual(testCase, size(iso{2}), size(isoROI));
    verifyError(testCase, @() isotropic_replacement(m1, true(40, 20), [0.1, 0.3], 0.5), ...
        "isotropic_replacement:invalidCalibration");
end



%% Synthetic Image Generation

function testSyntheticExtremes(testCase)
    rng(8);
    [Y, X] = gen_synthetic_masks([60, 60], 0.05, 0.05, 1);
    verifyTrue(testCase, all(X(Y)), "S = 1 must place every Y-event on an X-event");
    rng(9);
    [Y1, X1] = gen_synthetic_masks([60, 60], 0.05, 0.05, 0.5);
    rng(9);
    [Y2, X2] = gen_synthetic_masks([60, 60], 0.05, 0.05, 0.5);
    verifyEqual(testCase, {Y1, X1}, {Y2, X2});
    Y3 = gen_synthetic_masks([60, 60], 0.05, 0.05, -0.5, X1);
    verifySize(testCase, Y3, [60, 60]);
end



%% Local Helper Functions

function [X, Y] = syntheticGroup(nImages, S)
% generate a reproducible group of synthetic image pairs
    rng(10);
    X = cell(nImages, 1);
    Y = cell(nImages, 1);
    for iImage = 1:nImages
        [Y{iImage}, X{iImage}] = gen_synthetic_masks([80, 80], 0.02, 0.02, S);
    end
end

function [Results] = analyzeGroup(X, Y)
% analyze every image pair of a group and concatenate the results
    Results = cellfun(@(x, y) SPACE(x, y), X, Y, "UniformOutput", false);
    Results = vertcat(Results{:});
end
