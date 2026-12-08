classdef tGraphEquivalence < FieldGspTestCase
%TGRAPHEQUIVALENCE The kernel, the generator and the GFT match the golden data and satisfy detailed balance and orthonormality
    methods (Test)
        function kernelAndGeneratorMatchGolden(tc)
            G = tc.golden();
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(G.numNeighbors));
            for q = 1:numel(G.generator)
                e = G.generator(q);
                [L1,W1,p1,e1] = gen.build(G.pts,G.uval,G.T,e.mobility);
                tc.assertClose(L1,e.genL,'genL'); tc.assertClose(W1,e.kernelW,'kernelW'); tc.assertClose(p1,e.gibbsPi,'pi'); tc.assertClose(e1,e.epsScale,'eps');
            end
            [mi,mj] = gen.kernel.edges(G.pts);
            tc.verifyEqual([mi mj],[G.mi G.mj]);
        end
        function generatorAcceptsMobilityModel(tc)
            G = tc.golden();
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(G.numNeighbors));
            truth = fieldgsp.mobility.LeveeTruth(G.leveeMob,G.lab==1);
            L1 = gen.build(G.pts,G.uval,G.T,truth);
            tc.assertClose(L1,G.generator(3).genL,'genL via model');
        end
        function detailedBalanceAndConservation(tc)
            % π_m q_mn = π_n q_nm (W = ΠQ is symmetric), row sums are 0, π sums to 1
            G = tc.golden(); N = G.numNodes;
            gen = fieldgsp.graph.LangevinGenerator(fieldgsp.graph.KnnKernel(G.numNeighbors));
            [genL,~,gibbsPi] = gen.build(G.pts,G.uval,G.T,G.MedgeTrue);
            Q = genL - spdiags(diag(genL),0,N,N);
            W = spdiags(gibbsPi,0,N,N)*Q;
            tc.verifyLessThan(max(abs(W-W.'),[],'all')/max(abs(W),[],'all'),1e-12);
            tc.verifyLessThan(max(abs(sum(genL,2))),1e-12);
            tc.verifyEqual(sum(gibbsPi),1,'AbsTol',1e-12);
        end
        function gftMatchesGolden(tc)
            G = tc.golden();
            g1 = fieldgsp.graph.FieldGFT.build(G.pts,G.uval,G.T,G.numNeighbors,[],G.MedgeTrue);
            tc.assertClose(g1.basis,G.gftTrue.basis,'basis'); tc.assertClose(g1.eigVal,G.gftTrue.eigVal,'eigVal');
            tc.assertClose(g1.gibbsPi,G.gftTrue.gibbsPi,'pi'); tc.assertClose(g1.epsScale,G.gftTrue.epsScale,'eps');
            g0 = fieldgsp.graph.FieldGFT.build(G.pts,G.uval,G.T,G.numNeighbors);
            tc.assertClose(g0.basis,G.gftNom.basis,'nominal basis');
        end
        function gftIsOrthonormalInPiAndStartsAtZero(tc)
            G = tc.golden();
            g = fieldgsp.graph.FieldGFT.build(G.pts,G.uval,G.T,G.numNeighbors,[],G.MedgeTrue);
            M = g.basis.'*(g.gibbsPi.*g.basis);
            tc.verifyLessThan(max(abs(M-eye(G.numNodes)),[],'all'),1e-9);
            tc.verifyEqual(g.eigVal(1),0,'AbsTol',1e-12);   % only negative rounding errors are clipped to 0
            tc.verifyTrue(issorted(g.eigVal));
            tc.verifyGreaterThan(g.eigVal(2),0);
        end
        function trajectoryMatchesClosedForm(tc)
            G = tc.golden();
            g = fieldgsp.graph.FieldGFT.build(G.pts,G.uval,G.T,G.numNeighbors,[],G.MedgeTrue);
            tList = 0.05*(1:10); f0 = G.f0{1}; idx = G.idxGreedy;
            tc.assertClose(g.trajectory(f0,tList,idx),tc.closedFormTrajectory(g,f0,tList,idx),'trajectory');
            F = g.trajectory(f0,tList);                       % the total water mass sum(π f) is conserved
            tc.verifyLessThan(max(abs(sum(g.gibbsPi.*F,1) - sum(g.gibbsPi.*f0))),1e-12);
        end
    end
end
