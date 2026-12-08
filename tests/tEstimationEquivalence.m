classdef tEstimationEquivalence < FieldGspTestCase
%TESTIMATIONEQUIVALENCE The estimation components match the golden data (same procedure as Sec. 5 of legacy main_mobility_estimation) and recover the true value without noise
    methods (Test)
        function fitRecoversTruthAndMatchesGolden(tc)
            G = tc.golden(); est = tc.makeEstimator(G); f = G.fit;
            Y = est.simulate(G.kappaTrue,f.f0,f.tList,f.idx);
            tc.assertClose(Y,f.Y,'simulate');
            [thetaHat,resNorm] = est.fit(Y,f.f0,f.tList,f.idx);
            % Without noise the solver stops in a flat valley with residual ~1e-9, so a difference in the last bit of the observations moves the point reached by about 1e-8.
            % That both point to the same minimizer is checked by the match with the true value (below); the golden data is compared to 1e-6
            tc.verifyEqual(thetaHat,f.theta,'RelTol',1e-6,'theta vs golden');
            tc.verifyEqual(resNorm,f.resNorm,'RelTol',1e-2,'AbsTol',1e-12,'resNorm vs golden');
            tc.verifyLessThan(norm(thetaHat-G.kappaTrue)/norm(G.kappaTrue),1e-6,'truth recovered');
        end
        function sensitivityMatchesGolden(tc)
            G = tc.golden(); est = tc.makeEstimator(G); f = G.fit;
            J = est.sensitivity(G.kappaTrue,f.f0,f.tList,f.idx);
            tc.assertClose(J,f.J,'sensitivity');
            sv = svd(J); tc.verifyGreaterThan(sv(end),1e-4);   % with greedy and uniform excitation all parameters are identifiable (smallest singular value 1.5e-3)
        end
        function checkedLsqWarnsOnExtremeSolution(tc)
            opts = fieldgsp.estimation.MultiStartLsq.defaultOptions();
            fun = @(x) [x - 25; 0*x];   % solution x = 25 > logBound = 20
            tc.verifyWarning(@() fieldgsp.estimation.MultiStartLsq.checked(fun,0,opts,"test"),'fieldgsp:lsq:extreme');
        end
    end
    methods
        function est = makeEstimator(~,G)
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(G.numNeighbors));
            model = fieldgsp.mobility.RegionConstantModel(G.lab,G.ifacePairs);
            est = fieldgsp.estimation.MobilityEstimator(G.pts,G.uval,G.T,gen,model);
        end
    end
end
