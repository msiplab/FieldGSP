classdef FieldGreedyRule < fieldgsp.sampling.GreedyRule
%FIELDGREEDYRULE Choose the first K points by the field rule and add the rest by greedy
    methods
        function obj = FieldGreedyRule()
            obj.initialByField = true;
        end
    end
end
