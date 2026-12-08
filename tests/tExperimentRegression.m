classdef tExperimentRegression < FieldGspTestCase
%TEXPERIMENTREGRESSION The experiment layer (MobilityCase, EstimationExperiment, PredictionExperiment) matches the saved results of the legacy scripts
%   The golden data is tests/golden/legacy_experiments.mat (summary of the results of legacy main_mobility_estimation, main_mobility_prediction).
    methods (TestMethodSetup)
        function quietExpectedWarnings(tc)
            % On weakly identifiable rows (random sets etc.), warnings about hitting the bound or stopping early are issued as in the legacy code. They are suppressed in the regression tests
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                {'fieldgsp:lsq:atBound','fieldgsp:lsq:notConverged','fieldgsp:lsq:extreme'}));
        end
    end
    methods
        function c = builtCase(~)
            persistent cache
            if isempty(cache), cache = fieldgsp.experiment.MobilitySetup().build(); end
            c = cache;
        end
    end
    methods (Test)
        function caseMatchesLegacyScript(tc)
            E = tc.goldenExperiments(); tc.assumeTrue(isfield(E,'estimation'),'no golden data for estimation');
            S = E.estimation; c = tc.builtCase();
            tc.assertClose(c.pts,S.pts,'pts'); tc.assertClose(c.uval,S.uval,'uval');
            tc.verifyEqual(c.lab,S.lab); tc.verifyEqual([c.mi c.mj],[S.mi S.mj]);
            tc.assertClose(c.MedgeTrue,S.MedgeTrue,'MedgeTrue'); tc.assertClose(c.kappaRef,S.kappaRef,'kappaRef');
            tc.verifyEqual(c.numRegion(),S.P); tc.verifyEqual(c.numParam(),S.numParam);
            for is = 1:numel(S.sets), tc.verifyEqual(c.sets(is).idx,S.sets(is).idx,S.sets(is).name); end
            tc.assertClose(c.f0{1},S.f0{1},'f0 uniform'); tc.assertClose(c.f0{2},S.f0{2},'f0 bump');
        end
        function estimationMatchesLegacyScript(tc)
            E = tc.goldenExperiments(); tc.assumeTrue(isfield(E,'estimation'),'no golden data for estimation');
            S = E.estimation; c = tc.builtCase();
            out = fieldgsp.experiment.EstimationExperiment().run(c);
            tc.verifyEqual(numel(out.results),numel(S.results));
            for k = 1:numel(S.results)
                r0 = S.results(k); r1 = out.results(k);
                tc.verifyEqual(r1.dt,r0.dt); tc.verifyEqual(r1.f0,r0.f0);
                tc.verifyEqual(r1.kappaHat,r0.kappaHat,'RelTol',1e-6,sprintf('kappaHat %s %s dt=%g',r0.set,r0.f0,r0.dt));
                tc.verifyEqual(r1.sv,r0.sv,'RelTol',1e-6,sprintf('sv %s %s dt=%g',r0.set,r0.f0,r0.dt));
            end
            tc.verifyEqual(out.sensByBasin,S.sensByBasin,'RelTol',1e-8,'sensByBasin');
            if isfield(S,'sensByBasinDt'), tc.verifyEqual(out.sensByBasinDt,S.sensByBasinDt,'RelTol',1e-8,'sensByBasinDt'); end
        end
        function predictionMatchesLegacyScript(tc)
            E = tc.goldenExperiments(); c = tc.builtCase();
            for noise = [0 0.01]
                fld = sprintf('prediction_noise%s',strrep(num2str(noise),'.','p'));
                tc.assumeTrue(isfield(E,fld),sprintf('no golden data for %s',fld));
                Pr = E.(fld);
                pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = 0.05; pe.noiseRel = noise;
                out = pe.run(c);
                tc.verifyEqual(out.methods,Pr.methods);
                mask = ~isnan(Pr.E);
                tc.verifyEqual(out.E(mask),Pr.E(mask),'RelTol',1e-6,sprintf('E noise=%g',noise));
                for is = 1:numel(Pr.kappaHat), tc.verifyEqual(out.kappaHat{is},Pr.kappaHat{is},'RelTol',1e-6,sprintf('kappaHat set %d',is)); end
            end
        end
        function manuscriptNumbersHold(tc)
            % Values of Sec. 5.3 of the paper: with greedy and 1% noise, ε_p = 0.08%, ε_f = 1.1%, κ_b = 0.56 (reference values of the paper)
            c = tc.builtCase();
            pe = fieldgsp.experiment.PredictionExperiment(); pe.dt = 0.05; pe.noiseRel = 0.01; pe.predictors = "field+kappa_b"; pe.sets = "greedy";
            out = pe.run(c);
            tc.verifyEqual(out.E(1,1,5),7.73e-4,'RelTol',0.02,'eps_p');
            tc.verifyEqual(out.E(1,1,3),0.0106,'RelTol',0.02,'eps_f');
            tc.verifyEqual(out.kappaHat{1}(6),0.566,'AbsTol',0.005,'kappa_b');
        end
        function ablationSweepRuns(tc)
            % The ablation table can be built and its baseline row matches the values of the paper (light variants only)
            base = fieldgsp.experiment.MobilitySetup();
            tbl = fieldgsp.experiment.Ablation.sweep(base,{"k=8",{'numNeighbors',8}},'dt',0.05,'noiseRel',0.01,'predictors',"field+kappa_b",'sets',"greedy");
            tc.verifyEqual(height(tbl),2); tc.verifyEqual(tbl.eps_p(1),7.73e-4,'RelTol',0.02);
            tc.verifyTrue(isfinite(tbl.eps_p(2)));
        end
    end
end
