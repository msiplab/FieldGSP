classdef tSamplingEquivalence < FieldGspTestCase
%TSAMPLINGEQUIVALENCE The six observation-set rules match the golden data
    methods (Test)
        function allRulesMatchGolden(tc)
            G = tc.golden();
            V = G.gftNom.basis(:,1:G.P);
            for name = fieldgsp.sampling.SamplingRuleFactory.names()
                for M = [G.P 2*G.P]
                    rng(3); new = fieldgsp.sampling.SamplingRuleFactory.select(name,G.pts,M,'basinInfo',G.basinInfo,'basis',V,'uval',G.uval);
                    tc.verifyEqual(new,G.sampling.(name).(sprintf('M%d',M)),sprintf('%s M=%d',name,M));
                end
            end
        end
        function greedyIsDeterministicAndMatchesGolden(tc)
            G = tc.golden();
            rule = fieldgsp.sampling.SamplingRuleFactory.create("greedy");
            idx = rule.select(G.pts,G.P,fieldgsp.sampling.SamplingRule.context('basis',G.gftNom.basis(:,1:G.P)));
            tc.verifyEqual(idx,G.idxGreedy);
            tc.verifyEqual(numel(unique(idx)),G.P);
        end
        function fieldRuleNeedsNoGraph(tc)
            % The field rules are determined by basinInfo alone (they work without passing basis)
            G = tc.golden();
            rule = fieldgsp.sampling.SamplingRuleFactory.create("field");
            idx = rule.select(G.pts,G.P,fieldgsp.sampling.SamplingRule.context('basinInfo',G.basinInfo));
            tc.verifyEqual(numel(idx),G.P);
            tc.verifyError(@() fieldgsp.sampling.SamplingRuleFactory.create("nosuch"),'fieldgsp:sampling:unknownRule');
        end
    end
end
