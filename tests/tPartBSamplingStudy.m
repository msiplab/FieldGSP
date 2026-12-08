classdef tPartBSamplingStudy < FieldGspTestCase
%TPARTBSAMPLINGSTUDY Secs. 1-4 of the main experiment of the previous version (SamplingStudy) match legacy sampling_study.mat (Sec. 5 takes long and is omitted)
    methods (Test)
        function sectionsOneToFourMatchLegacy(tc)
            E = tc.goldenExperiments(); tc.assumeTrue(isfield(E,'samplingStudy'),'no golden data for samplingStudy');
            Q = E.samplingStudy;
            st = fieldgsp.experiment.SamplingStudy(); st.includePlacementStudy = false;
            out = st.run();
            tc.verifyEqual(out.numBand,Q.numBand);
            tc.assertClose(out.pts,Q.pts,'pts');
            tc.verifyEqual(out.labelPts,Q.labelPts);
            tc.verifyEqual(out.gft.eigVal,Q.eigVal,'RelTol',1e-8,'AbsTol',1e-12,'eigVal');   % λ_0 is rounding of about 1e-17
            tc.verifyEqual(out.modeEnergy,Q.modeEnergy,'RelTol',1e-8,'AbsTol',1e-12,'modeEnergy');
            tc.verifyEqual(out.ampErr,Q.ampErr,'RelTol',1e-8,'ampErr');
            tc.verifyEqual(out.sigMin,Q.sigMin,'RelTol',1e-8,'sigMin');
            tc.verifyEqual(out.randStat,Q.randStat,'RelTol',1e-8,'randStat');
            tc.verifyEqual(out.setStore,Q.setStore,'setStore');
            tc.verifyEqual(out.errRel,Q.errRel,'RelTol',1e-8,'errRel');
            tc.verifyEqual(out.errDemo,Q.errDemo,'RelTol',1e-8,'errDemo');
            tc.verifyEqual(out.idxDemo,Q.idxDemo); tc.verifyEqual(out.idxRandFail,Q.idxRandFail);
        end
        function manuscriptClaimsOfPartB(tc)
            % Key points of the previous version: K = 5, λ_5/λ_4 ≈ 3.85, amplification at M = K is field ≈ greedy ≈ 0.43, median of random ≈ 4.45
            E = tc.goldenExperiments(); tc.assumeTrue(isfield(E,'samplingStudy'));
            Q = E.samplingStudy;
            tc.verifyEqual(Q.numBand,5);
            tc.verifyEqual(Q.eigVal(6)/Q.eigVal(5),3.85,'RelTol',0.01);
            tc.verifyEqual(Q.ampErr(1,Q.ruleList=="field"),0.439,'RelTol',0.01);
            tc.verifyEqual(Q.ampErr(1,Q.ruleList=="greedy"),0.431,'RelTol',0.01);
            tc.verifyEqual(Q.randStat(1,1),4.45,'RelTol',0.01);
        end
        function setQualityByHand(tc)
            % Choosing 2 orthogonal rows gives amplification sqrt(2/2) = 1; choosing the same row twice is not a uniqueness set and gives inf
            V = [1 0; 0 1; 1 0];
            [sg,ap] = fieldgsp.experiment.SamplingStudy.setQuality(V,[1 2]); tc.verifyEqual([sg ap],[1 1],'AbsTol',1e-12);
            [sg,ap] = fieldgsp.experiment.SamplingStudy.setQuality(V,[1 3]); tc.verifyEqual(sg,0); tc.verifyEqual(ap,inf);
        end
    end
end
