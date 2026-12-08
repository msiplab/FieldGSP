classdef SamplingRuleFactory
%SAMPLINGRULEFACTORY Create a SamplingRule from a rule name (same names as the rule argument of legacy fcn_samplingset)
%   Example: rule = fieldgsp.sampling.SamplingRuleFactory.create("greedy");
%       idx  = rule.select(pts,M,fieldgsp.sampling.SamplingRule.context('basis',V));
%   To add a new rule, create a class that inherits from SamplingRule and add one line each to names and create.
    methods (Static)
        function names = names()
            names = ["random","spread","field","fieldcover","greedy","fieldgreedy"];
        end
        function rule = create(name)
            arguments
                name (1,1) string
            end
            switch name
                case "random",      rule = fieldgsp.sampling.RandomRule();
                case "spread",      rule = fieldgsp.sampling.SpreadRule();
                case "field",       rule = fieldgsp.sampling.FieldRule();
                case "fieldcover",  rule = fieldgsp.sampling.FieldCoverRule();
                case "greedy",      rule = fieldgsp.sampling.GreedyRule();
                case "fieldgreedy", rule = fieldgsp.sampling.FieldGreedyRule();
                otherwise, error('fieldgsp:sampling:unknownRule','unknown rule "%s" (%s)',name,strjoin(fieldgsp.sampling.SamplingRuleFactory.names(),', '));
            end
        end
        function idxS = select(name,pts,numSample,varargin)
            %SELECT Shortcut with the same call form as legacy fcn_samplingset(pts,M,rule,basinInfo=...,basis=...,uval=...)
            rule = fieldgsp.sampling.SamplingRuleFactory.create(name);
            idxS = rule.select(pts,numSample,fieldgsp.sampling.SamplingRule.context(varargin{:}));
        end
    end
end
