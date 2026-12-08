classdef tPartitionEquivalence < FieldGspTestCase
%TPARTITIONEQUIVALENCE The partition of the field (BasinPartition, RegionLabels) matches the golden data
    methods (Test)
        function basinsMatchGolden(tc)
            G = tc.golden();
            bp = fieldgsp.partition.BasinPartition(fieldgsp.field.ChebyshevField(G.chebCoef),G.T,240,G.T);
            s = bp.toStruct(); e = G.basinInfo;
            tc.verifyEqual(s.numBasin,e.numBasin);
            tc.verifyEqual(s.label,e.label);
            for f = ["gridX","gridY","minPos","minVal","barrier","gibbsMass","areaFrac"]
                tc.assertClose(s.(f),e.(f),char(f));
            end
        end
        function basinsAreOrderedByDepthAndMassSumsToOne(tc)
            G = tc.golden();
            bp = fieldgsp.partition.BasinPartition(fieldgsp.field.ChebyshevField(G.chebCoef),G.T,240,G.T);
            tc.verifyTrue(issorted(bp.minVal));
            tc.verifyEqual(sum(bp.gibbsMass),1,'AbsTol',1e-12);
            tc.verifyGreaterThanOrEqual(bp.barrier,bp.barrierMin-1e-12);   % after merging, every barrier is at least the threshold
            tc.verifyEqual(bp.numBasin,4);                                   % Table 1 (b) of the paper
        end
        function regionLabelsMatchGolden(tc)
            G = tc.golden();
            cf = fieldgsp.field.ChebyshevField(G.chebCoef);
            bp = fieldgsp.partition.BasinPartition(cf,G.T,240,G.T);
            rl = fieldgsp.partition.RegionLabels(bp,cf,G.depthDelta);
            tc.verifyEqual(rl.label(G.pts),G.lab);
            s = rl.toStruct(); e = G.regionInfo;
            tc.verifyEqual(s.name,e.name); tc.verifyEqual(s.numRegion,e.numRegion); tc.verifyEqual(s.chanBasin,e.chanBasin);
            tc.verifyEqual(s.bedGrid,e.bedGrid); tc.verifyEqual(s.regionGrid,e.regionGrid); tc.verifyEqual(s.basinOf,e.basinOf);
            tc.assertClose(s.floorU,e.floorU,'floorU'); tc.assertClose(s.minPos,e.minPos,'minPos');
            tc.verifyEqual(rl.numRegion,5);                                  % bed, slp, w2, w3, w4
        end
    end
end
