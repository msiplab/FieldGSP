classdef RandomRule < fieldgsp.sampling.SamplingRule
%RANDOMRULE Choose vertices uniformly at random (without replacement). The caller sets the random state with rng
    methods
        function idxS = select(~,pts,numSample,~)
            numNodes = size(pts,1);
            idxS = randperm(numNodes,numSample).';
            idxS = sort(idxS(:));
        end
    end
end
