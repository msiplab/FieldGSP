classdef tPartBEquivalence < FieldGspTestCase
%TPARTBEQUIVALENCE Components of the previous version (the supplement, Part B): random terrains and field-only time scales match the golden data
    methods (Test)
        function randomTerrainMatchesGolden(tc)
            G = tc.golden();
            for q = 1:numel(G.randomTerrain)
                e = G.randomTerrain(q);
                f = fieldgsp.field.RandomTerrain(e.seed,e.family);
                tc.verifyEqual(f.par.wells,e.par.wells,'AbsTol',1e-15,sprintf('%s seed %d wells',e.family,e.seed));
                tc.verifyEqual(f.par.hasChannel,e.par.hasChannel);
                tc.assertClose(f.value(G.terrain.gx25,G.terrain.gy25),e.u,sprintf('%s seed %d',e.family,e.seed));
            end
        end
        function randomTerrainIsReproducibleAndFamiliesDiffer(tc)
            f1 = fieldgsp.field.RandomTerrain(3,"many"); f2 = fieldgsp.field.RandomTerrain(3,"many");
            tc.verifyEqual(f1.par,f2.par);
            tc.verifyGreaterThanOrEqual(size(f1.par.wells,1),7);          % many has 7 to 9 wells
            tc.verifyFalse(fieldgsp.field.RandomTerrain(3,"nochannel").par.hasChannel);
            tc.verifyEqual(size(fieldgsp.field.RandomTerrain(3,"few").par.wells,1),1);
        end
        function timescalesMatchGolden(tc)
            G = tc.golden(); e = G.timescales;
            cf = fieldgsp.field.ChebyshevField(G.chebCoef);
            bp = fieldgsp.partition.BasinPartition(cf,G.T,240,G.T);
            ts = fieldgsp.partition.FieldTimescales(cf,G.T,bp,120);
            % includes eigs (iterative, tol 1e-8), so the tolerance is 1e-6
            tc.verifyEqual(ts.lamRel,e.lamRel,'RelTol',1e-6,'lamRel');
            tc.verifyEqual(ts.lamEscD,e.lamEscD,'RelTol',1e-6,'lamEscD');
            tc.verifyEqual(ts.lamEscC,e.lamEscC,'RelTol',1e-8,'lamEscC');
            tc.verifyEqual(ts.inBand,e.inBand); tc.verifyEqual(ts.K,e.K); tc.verifyEqual(ts.deepest,e.deepest);
            tc.verifyEqual(ts.gapPred,e.gapPred,'RelTol',1e-6);
        end
        function escapeIsSlowerThanRelaxationInMetastableBasins(tc)
            % In a metastable basin the escape rate ≪ the relaxation rate (ratioR ≫ 1). The deepest basin (the channel) has a high escape target, so the ratio is especially large
            G = tc.golden();
            cf = fieldgsp.field.ChebyshevField(G.chebCoef);
            bp = fieldgsp.partition.BasinPartition(cf,G.T,240,G.T);
            ts = fieldgsp.partition.FieldTimescales(cf,G.T,bp,120);
            tc.verifyGreaterThan(ts.ratioR(ts.deepest),10);
            tc.verifyTrue(all(ts.lamEscC(isfinite(ts.lamEscC)) > 0));
        end
    end
end
