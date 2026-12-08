classdef GreedyRule < fieldgsp.sampling.SamplingRule
%GREEDYRULE Greedily maximize σ_min from the GFT basis (requires ctx.basis; "greedy" in the paper)
%   The first K points (K = number of basis columns) follow the order of column-pivoted QR; after that, the vertex that maximizes σ_min(V_K(S,:)) is added.
%   When M = K only the QR stage runs (Sec. 5.1 of the paper). With initialByField = true (FieldGreedyRule)
%   the first K points are chosen by the field rule.
    properties
        initialByField (1,1) logical = false
    end
    methods
        function idxS = select(obj,pts,numSample,ctx)
            basisK = ctx.basis;
            assert(~isempty(basisK),"the greedy rule requires basis")
            numNodes = size(pts,1);
            numBand = size(basisK,2);
            if obj.initialByField
                fr = fieldgsp.sampling.FieldRule();
                idxS = fr.select(pts,min(numSample,numBand),ctx);
            else
                [~,~,piv] = qr(basisK.',"vector");
                idxS = piv(1:min(numSample,numBand)).';
            end
            for it = numBand+1:numSample
                rest = setdiff((1:numNodes).',idxS);
                score = zeros(numel(rest),1);
                for ir = 1:numel(rest)
                    score(ir) = min(svd(basisK([idxS;rest(ir)],:)));
                end
                [~,ibest] = max(score);
                idxS = [idxS; rest(ibest)]; %#ok<AGROW>
            end
            idxS = sort(idxS(:));
        end
    end
end
