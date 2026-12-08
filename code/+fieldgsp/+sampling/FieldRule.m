classdef FieldRule < fieldgsp.sampling.SamplingRule
%FIELDRULE Field rule: take the deepest point of each basin, one each, and add the rest to the basin with the largest Gibbs mass π(b)/(n_b(n_b+1))
%   Requires ctx.basinInfo. If ctx.uval is given, depth is measured by the value of U; otherwise by the distance from the well bottom.
%   With cover = true (FieldCoverRule), the rest are spread by farthest points.
    properties
        cover (1,1) logical = false
    end
    methods
        function idxS = select(obj,pts,numSample,ctx)
            basinInfo = ctx.basinInfo;
            assert(~isempty(fieldnames(basinInfo)),"the field rule requires basinInfo")
            labelPts = fieldgsp.partition.BasinPartition.labelOnGrid(basinInfo.gridX,basinInfo.label,pts);
            numBasin = basinInfo.numBasin;
            candByBasin = cell(numBasin,1);
            for ib = 1:numBasin
                cand = find(labelPts == ib);
                if isempty(ctx.uval)
                    depth = vecnorm(pts(cand,:)-basinInfo.minPos(ib,:),2,2);
                else
                    depth = ctx.uval(cand);
                end
                [~,ord] = sort(depth,'ascend');
                candByBasin{ib} = cand(ord);
            end
            idxS = zeros(0,1);
            numTaken = zeros(numBasin,1);
            for ib = 1:min(numSample,numBasin)
                if isempty(candByBasin{ib}), continue, end
                idxS(end+1,1) = candByBasin{ib}(1); %#ok<AGROW>
                numTaken(ib) = 1;
            end
            if ~obj.cover
                gibbsMass = basinInfo.gibbsMass(:);
                while numel(idxS) < numSample
                    gain = gibbsMass./(max(numTaken,1).*(numTaken+1));
                    for ib = 1:numBasin
                        if numTaken(ib) >= numel(candByBasin{ib}), gain(ib) = -inf; end
                    end
                    [~,ib] = max(gain);
                    if isinf(gain(ib)), break, end
                    numTaken(ib) = numTaken(ib) + 1;
                    idxS(end+1,1) = candByBasin{ib}(numTaken(ib)); %#ok<AGROW>
                end
            else
                if numel(idxS) < numSample
                    distMin = min(pdist2(pts,pts(idxS,:)),[],2).^2;
                    while numel(idxS) < numSample
                        [~,iNext] = max(distMin);
                        idxS(end+1,1) = iNext; %#ok<AGROW>
                        distMin = min(distMin,sum((pts-pts(iNext,:)).^2,2));
                    end
                end
            end
            idxS = sort(idxS(:));
        end
    end
end
