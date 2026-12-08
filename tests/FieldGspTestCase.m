classdef FieldGspTestCase < matlab.unittest.TestCase
%FIELDGSPTESTCASE Common base class of the tests: puts only the new code code/ on the path and reads the golden data tests/golden/
%   The golden data is the output of the legacy code (code_legacy/), saved once by tools/make_golden.m.
%   The tests do not call the legacy code, so they run even if code_legacy/ is deleted.
%   What is checked: "new ≈ golden data (within a tolerance)" and "numerical properties (detailed balance etc.)".
    properties (Constant)
        RelTol = 1e-10
        AbsTol = 1e-12
    end
    methods (TestClassSetup)
        function addPaths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'code')));
        end
    end
    methods
        function G = golden(tc) %#ok<MANU>
            %GOLDEN Golden data for each component (setup of the paper: rng(7), N = 100, k = 10, T = 0.07, chanSlope = 0.3)
            persistent cache
            if isempty(cache)
                cache = load(fullfile(fileparts(mfilename('fullpath')),'golden','legacy_parts.mat'));
            end
            G = cache;
        end
        function E = goldenExperiments(tc) %#ok<MANU>
            %GOLDENEXPERIMENTS Summary of the saved results of the legacy scripts (estimation and prediction)
            persistent cache
            if isempty(cache)
                cache = load(fullfile(fileparts(mfilename('fullpath')),'golden','legacy_experiments.mat'));
            end
            E = cache;
        end
        function assertClose(tc,actual,expected,msg)
            %ASSERTCLOSE Equality within a tolerance (sparse matrices are compared after full)
            if issparse(actual), actual = full(actual); end
            if issparse(expected), expected = full(expected); end
            tc.verifyEqual(actual,expected,'RelTol',tc.RelTol,'AbsTol',tc.AbsTol,msg);
        end
        function Y = closedFormTrajectory(~,g,f0,tList,idxS)
            %CLOSEDFORMTRAJECTORY Compute f(t) = V e^{-Λt} V' Π f0 directly (g has basis, eigVal, gibbsPi)
            c0 = g.basis.'*(g.gibbsPi(:).*f0);
            Y = g.basis(idxS,:)*(exp(-g.eigVal(:)*tList).*c0);
        end
    end
end
