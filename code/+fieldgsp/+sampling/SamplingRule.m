classdef (Abstract) SamplingRule
%SAMPLINGRULE Abstract class of rules that choose the observation set (sampling set) (the 6 rules of legacy fcn_samplingset)
%   Role of this component: chooses M points out of N. The information required depends on the rule:
%     RandomRule     nothing (random numbers)
%     SpreadRule     coordinates only
%     FieldRule / FieldCoverRule   the partition of the field, basinInfo (no graph needed)
%     GreedyRule / FieldGreedyRule the GFT basis (requires a graph)
%   In select(pts,numSample,ctx), ctx is a struct that holds basinInfo, basis and uval as needed.
%   Returns the vertex indices in ascending order (column vector). To create a rule from its name, use SamplingRuleFactory.create(name).
    methods (Abstract)
        idxS = select(obj,pts,numSample,ctx)
    end
    methods
        function ctx = defaultContext(~)
            ctx = struct('basinInfo',struct([]),'basis',[],'uval',[]);
        end
    end
    methods (Static)
        function ctx = context(varargin)
            %CONTEXT Build the ctx struct from name-value pairs (basinInfo=..., basis=..., uval=...)
            ctx = struct('basinInfo',struct([]),'basis',[],'uval',[]);
            for q = 1:2:numel(varargin), ctx.(varargin{q}) = varargin{q+1}; end
        end
        function idxSel = farthestPoint(pts,cand,numTake,seedPos)
            %FARTHESTPOINT Start from the point nearest seedPos and add farthest points in turn (shared by spread and fieldcover)
            numTake = min(numTake,numel(cand));
            posC = pts(cand,:);
            [~,iSeed] = min(sum((posC-seedPos).^2,2));
            idxSel = cand(iSeed);
            dmin = sum((posC-posC(iSeed,:)).^2,2);
            for it = 2:numTake
                [~,inext] = max(dmin);
                idxSel = [idxSel; cand(inext)]; %#ok<AGROW>
                dmin = min(dmin,sum((posC-posC(inext,:)).^2,2));
            end
        end
    end
end
