classdef tMobilityEquivalence < FieldGspTestCase
%TMOBILITYEQUIVALENCE The true mobility and the mobility of the estimation model match the golden data and are symmetric on edges
    methods (Test)
        function leveeTruthMatchesGolden(tc)
            G = tc.golden();
            m = fieldgsp.mobility.LeveeTruth(G.leveeMob,G.lab==1);
            [medge,info] = m.edgeMobility(G.pts,G.mi,G.mj);
            tc.assertClose(medge,G.MedgeTrue,'medge');
            tc.verifyEqual(info.numCross,G.trueInfo.numCross); tc.verifyEqual(info.numRiver,G.trueInfo.numRiver);
            tc.assertClose(info.mobNode,G.trueInfo.mobNode,'mobNode');
            m1 = fieldgsp.mobility.LeveeTruth(G.leveeMob).edgeMobility(G.pts,G.mi,G.mj);   % legacy-compatible: decided by the channel centerline
            tc.assertClose(m1,G.MedgeDefaultRiver,'default river');
        end
        function regionModelMatchesGolden(tc)
            G = tc.golden();
            model = fieldgsp.mobility.RegionConstantModel(G.lab,G.ifacePairs);
            tc.assertClose(model.at(G.thetaModel).edgeMobility(G.pts,G.mi,G.mj),G.medgeModel,'no trend');
            tc.assertClose(model.at(G.thetaModelTrend).edgeMobility(G.pts,G.mi,G.mj),G.medgeModelTrend,'with trend');
            tc.verifyEqual(model.numRegion(),5); tc.verifyEqual(model.numInterface(),1);
        end
        function truthLiesInModelClass(tc)
            % The true value (river 4, levee 0.2, outside the channel 0.8) is represented exactly by the estimation model with θ = (4,0.8,0.8,0.8,0.8,0.2)
            G = tc.golden();
            model = fieldgsp.mobility.RegionConstantModel(G.lab,G.ifacePairs);
            tc.assertClose(model.at(G.kappaTrue).edgeMobility(G.pts,G.mi,G.mj),G.MedgeTrue,'truth in class');
        end
        function edgeMobilityIsSymmetric(tc)
            G = tc.golden();
            model = fieldgsp.mobility.RegionConstantModel(G.lab,G.ifacePairs);
            M = model.at(G.kappaTrue).edgeMobility(G.pts,G.mi,G.mj);
            tc.verifyEqual(full(M),full(M.'));
        end
        function uniformMobilityEqualsDefault(tc)
            G = tc.golden();
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(G.numNeighbors));
            L1 = gen.build(G.pts,G.uval,G.T,fieldgsp.mobility.UniformMobility(1));
            L0 = gen.build(G.pts,G.uval,G.T);
            tc.assertClose(L1,L0,'uniform 1 == default');
        end
    end
end
