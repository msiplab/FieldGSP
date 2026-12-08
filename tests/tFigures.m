classdef tFigures < FieldGspTestCase
%TFIGURES The functions for Figs. 2-4 of the paper run and write a PDF and a PNG of the same size as the legacy scripts (the picture itself is checked by eye)
%   Sizes are the exportgraphics output (before Ghostscript and pdfcrop): Fig. 2 ≈ 241×87 pt, Fig. 3 ≈ 237×156 pt, Fig. 4 ≈ 239×102 pt
    methods (TestMethodSetup)
        function quietExpectedWarnings(tc)
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                {'fieldgsp:lsq:atBound','fieldgsp:lsq:notConverged','fieldgsp:lsq:extreme','MATLAB:print:ContentTypeImageSuggested'}));
        end
    end
    methods
        function c = builtCase(~)
            persistent cache
            if isempty(cache), cache = fieldgsp.experiment.MobilitySetup().build(); end
            c = cache;
        end
        function sz = pageSize(~,pdfFile)
            [st,out] = system(sprintf('pdfinfo "%s" 2>/dev/null | grep "Page size"',pdfFile));
            if st ~= 0, sz = [NaN NaN]; return, end
            sz = sscanf(out,'Page size: %f x %f');
        end
        function checkOutputs(tc,pdfFile,expectedSize)
            tc.verifyTrue(isfile(pdfFile),'the PDF is written');
            tc.verifyTrue(isfile(strrep(pdfFile,'.pdf','.png')),'the PNG is written');
            sz = tc.pageSize(pdfFile);
            if all(isfinite(sz)), tc.verifyEqual(sz(:).',expectedSize,'AbsTol',3,'page size (pt)'); end
        end
    end
    methods (Test)
        function fieldGftFigureWrites(tc)
            c = tc.builtCase(); tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            f = fieldgsp.figures.fieldGftFigure(c,tmp);
            tc.checkOutputs(f,[241 87]);
            f2 = fieldgsp.figures.fieldGftFigure(c,tmp,'print',true);
            tc.verifyTrue(endsWith(f2,'_print.pdf')); tc.checkOutputs(f2,[241 87]);
        end
        function errorsFigureWrites(tc)
            c = tc.builtCase(); E = tc.goldenExperiments(); tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            est = struct('sensByBasin',E.estimation.sensByBasin); if isfield(E.estimation,'sensByBasinDt'), est.sensByBasinDt = E.estimation.sensByBasinDt; end
            pred = E.prediction_noise0p01;
            f = fieldgsp.figures.errorsFigure(c,est,pred,tmp);
            tc.verifyTrue(endsWith(f,'_noise0.01.pdf')); tc.checkOutputs(f,[239 102]);
            f2 = fieldgsp.figures.errorsFigure(c,est,pred,tmp,'sensDt',0.05,'lines',true,'print',true);
            tc.verifyTrue(endsWith(f2,'_noise0.01_sens0.05_lines_print.pdf')); tc.checkOutputs(f2,[232 103]);   % the print version shifts (a) to the right and the version with lines shifts (b) to the left, so the page is narrower (same as the legacy script)
        end
        function mobilityFigureWrites(tc)
            c = tc.builtCase(); E = tc.goldenExperiments(); tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            est = struct('results',E.estimation.results);
            pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = 0.05; pe.noiseRel = 0.01; pe.sets = "greedy";
            pe.predictors = ["field+kappa_b","field+kappa","field kappa=1","field modes K=10"];
            pred = pe.run(c);
            f = fieldgsp.figures.mobilityFigure(c,est,pred,tmp);
            tc.checkOutputs(f,[237 156]);
        end
    end
end
