classdef RegionConstantModel < fieldgsp.mobility.MobilityModel
%REGIONCONSTANTMODEL Edge mobility of the estimation model: a constant per region + a constant per specified boundary (+ an optional linear trend)
%   Legacy fcn_mobilityedges_model; Eq. (5) of the paper. Order of the parameters theta:
%     theta(1:P)        constants κ_rr of the regions 1..P
%     theta(P+(1:Q))    constants of the boundaries ifacePairs(q,:) (ifacePairs = [1 0] means "the boundary between region 1 and all other regions" = bank κ_b)
%     theta(P+Q+(1:2))  trend a = (a1,a2) (optional; pts*a is added to mnode in the regions trendRegions)
%   An edge inside a region takes the mean of its two ends (equal if constant), an edge between regions the harmonic mean, and a specified boundary is overwritten by its constant.
%   at(theta) returns a copy with theta replaced (used in the residual function of the estimation).
    properties
        lab (:,1) double
        ifacePairs (:,2) double = zeros(0,2)
        trendRegions (1,:) double = []
        theta (:,1) double = []
    end
    methods
        function obj = RegionConstantModel(lab,ifacePairs,theta,trendRegions)
            obj.lab = lab(:);
            if nargin >= 2, obj.ifacePairs = ifacePairs; end
            if nargin >= 3, obj.theta = theta(:); end
            if nargin >= 4, obj.trendRegions = trendRegions; end
        end
        function obj = at(obj,theta)
            obj.theta = theta(:);
        end
        function P = numRegion(obj), P = max(obj.lab); end
        function Q = numInterface(obj), Q = size(obj.ifacePairs,1); end
        function medge = edgeMobility(obj,pts,mi,mj)
            theta = obj.theta; lab = obj.lab; ifacePairs = obj.ifacePairs; trendRegions = obj.trendRegions;
            N = numel(lab); Q = size(ifacePairs,1);
            P = numel(theta) - Q; hasTrend = false;
            if ~isempty(pts) && numel(theta) >= Q + 3 && numel(theta) - Q - 2 == max(lab)
                P = numel(theta) - Q - 2; hasTrend = true;
            end
            mustBePositive(theta(1:P+Q))
            mnode = theta(lab);
            if hasTrend
                if isempty(trendRegions), trendRegions = setdiff(1:P,1); end
                a = theta(P+Q+(1:2)); inTrend = ismember(lab,trendRegions);
                mnode(inTrend) = mnode(inTrend) + pts(inTrend,:)*a;
                mnode = max(mnode,1e-3);
            end
            li = lab(mi); lj = lab(mj);
            vals = (mnode(mi)+mnode(mj))/2;
            cross = li ~= lj;
            vals(cross) = 2*mnode(mi(cross)).*mnode(mj(cross))./(mnode(mi(cross))+mnode(mj(cross)));
            for q = 1:Q
                a1 = ifacePairs(q,1); b1 = ifacePairs(q,2);
                if b1 == 0, m = xor(li==a1,lj==a1); else, m = (li==a1 & lj==b1) | (li==b1 & lj==a1); end
                vals(m) = theta(P+q);
            end
            medge = sparse(mi,mj,vals,N,N);
        end
    end
end
