classdef LeveeTruth < fieldgsp.mobility.MobilityModel
%LEVEETRUTH True edge mobility (legacy fcn_mobilityedges_true; Table 1 (c) and Fig. 3(b) of the paper). Given by hand, independently of U
%   Edges inside the river: riverValue (4); edges crossing the river boundary: leveeMob (levee, 0.2);
%   edges outside the river: harmonic mean of the node mobility outsideValue + trendCoef·x (default: uniform 0.8).
%   If nodeOutside (N×1) is given, per-node values are used instead of outsideValue (experiments that vary the true value by region; default is empty, the previous behavior).
%   If riverMask is empty, the river is defined by distance < 0.09 from the channel centerline (compatibility with the legacy version). The paper passes the channel-bed region lab == 1.
    properties
        leveeMob (1,1) double {mustBePositive} = 0.2
        riverMask logical = false(0,1)
        trendCoef (2,1) double = [0; 0]
        riverValue (1,1) double = 4.0
        outsideValue (1,1) double = 0.8
        nodeOutside (:,1) double = []      % if nonempty, node mobility outside the river (N×1; to vary it by region). Replaces outsideValue
    end
    methods
        function obj = LeveeTruth(leveeMob,riverMask,trendCoef)
            if nargin >= 1, obj.leveeMob = leveeMob; end
            if nargin >= 2, obj.riverMask = riverMask; end
            if nargin >= 3, obj.trendCoef = trendCoef; end
        end
        function [medge,info] = edgeMobility(obj,pts,mi,mj)
            N = size(pts,1);
            if isempty(obj.riverMask)
                yc = -0.64 + 0.12*sin(3.0*pts(:,1)); inCh = abs(pts(:,2)-yc) < 0.09;
            else
                inCh = obj.riverMask(:);
            end
            if isempty(obj.nodeOutside), mnode = obj.outsideValue + pts*obj.trendCoef;
            else, mnode = obj.nodeOutside(:) + pts*obj.trendCoef; end
            mnode(inCh) = obj.riverValue;
            vals = 2*mnode(mi).*mnode(mj)./(mnode(mi)+mnode(mj));   % harmonic mean (series conductance)
            both = inCh(mi) & inCh(mj); vals(both) = obj.riverValue;
            cross = xor(inCh(mi),inCh(mj)); vals(cross) = obj.leveeMob;
            medge = sparse(mi,mj,vals,N,N);
            info.inChannel = inCh; info.leveeMob = obj.leveeMob; info.numCross = nnz(cross)/2;
            info.numRiver = nnz(both)/2; info.mobNode = mnode;
        end
    end
end
