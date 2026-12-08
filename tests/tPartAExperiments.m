classdef tPartAExperiments < FieldGspTestCase
%TPARTAEXPERIMENTS The 10-realization check (RealizationExperiment) and the tables of the supplement, Part A (SupplementTablesA) match the legacy scripts
    methods (TestMethodSetup)
        function quietExpectedWarnings(tc)
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                {'fieldgsp:lsq:atBound','fieldgsp:lsq:notConverged','fieldgsp:lsq:extreme'}));
        end
    end
    methods (Test)
        function realizationMatchesLegacyFirstSeeds(tc)
            % The golden data is the legacy script run with the current legacy code for seeds 1..3 only (legacyRealization in tools/make_golden.m)
            E = tc.goldenExperiments(); tc.assumeTrue(isfield(E,'realizationFresh'),'no golden data for realization');
            Q = E.realizationFresh;
            re = fieldgsp.experiment.RealizationExperiment(); re.numSeed = Q.numSeed; re.dt = Q.dt; re.noiseRel = Q.noiseRel;
            out = re.run(fieldgsp.experiment.MobilitySetup());
            tc.verifyEqual(out.ruleList,string(Q.ruleList));
            tc.verifyEqual(out.meetsAll,Q.meetsAll);
            tc.verifyEqual(out.sigMin,Q.sigMin,'RelTol',1e-6,'sigMin');
            % For identifiable sets (the field rules and greedy) the estimates and prediction errors match to 1e-6. Random sets are weakly identifiable, and
            % a difference in the last bit moves the point reached, so they are compared to 1e-2
            ok = out.ruleList ~= "random";
            for f = ["errNewF","errNewP","errFcF","errFcP","relErr"]
                tc.verifyEqual(out.(f)(:,ok),Q.(f)(:,ok),'RelTol',1e-6,char(f));
                tc.verifyEqual(out.(f)(:,~ok),Q.(f)(:,~ok),'RelTol',1e-2,[char(f) ' (random)']);
            end
        end
        function supplementTablesMatchLegacyWriter(tc)
            % Writing the tables from the same golden data matches, byte for byte, the .tex written by the legacy script (stored as strings in the golden data).
            % (The supplement tables (not included in this repository) were made from the R2026a results of 2026-09-21; their weakly identifiable rows differ from the current results, so they are not compared)
            E = tc.goldenExperiments();
            tc.assumeTrue(isfield(E,'tablesA'),'no golden data for the tables');
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            pred = struct(); real = struct();
            for tag = ["dt0.5_noise0","dt0.5_noise0.01","dt0.05_noise0","dt0.05_noise0.01"]
                k = strrep(tag,'.','p'); pred.(k) = E.predictionByTag.(k); real.(k) = E.realizationByTag.(k);   % struct field names cannot contain '.'
            end
            fieldgsp.report.SupplementTablesA.write(tmp,E.estimation,pred,real);
            files = dir(fullfile(tmp,'tab_mob_*.tex'));
            tc.verifyEqual(numel(files),11);
            for f = files.'
                tc.verifyEqual(fileread(fullfile(tmp,f.name)),E.tablesA.(regexprep(f.name,'\.tex$','')),f.name);
            end
        end
        function fromCaseProducesTableInputs(tc)
            c = fieldgsp.experiment.MobilitySetup().build();
            est.sensByBasin = zeros(5,6); est.results = struct('set',{},'f0',{},'dt',{},'kappaHat',{},'relErr',{},'relErrB',{},'sv',{},'sens',{});
            S = fieldgsp.report.SupplementTablesA.fromCase(c,est);
            tc.verifyEqual(S.P,5); tc.verifyEqual(numel(S.paramName),6); tc.verifyEqual(S.paramName{6},'banks (river boundary)');
        end
    end
end
