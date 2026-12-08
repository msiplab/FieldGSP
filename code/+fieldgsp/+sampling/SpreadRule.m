classdef SpreadRule < fieldgsp.sampling.SamplingRule
%SPREADRULE Spread using coordinates only (start from the point nearest the origin and add farthest points in turn)
    methods
        function idxS = select(~,pts,numSample,~)
            numNodes = size(pts,1);
            idxS = fieldgsp.sampling.SamplingRule.farthestPoint(pts,(1:numNodes).',numSample,[0 0]);
            idxS = sort(idxS(:));
        end
    end
end
