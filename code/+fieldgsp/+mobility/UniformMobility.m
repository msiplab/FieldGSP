classdef UniformMobility < fieldgsp.mobility.MobilityModel
%UNIFORMMOBILITY Mobility κ uniform over the whole domain (nominal κ = 1, baseline "uniform κ"). Returned as a node vector
    properties
        kappa (1,1) double {mustBePositive} = 1
    end
    methods
        function obj = UniformMobility(kappa)
            if nargin >= 1, obj.kappa = kappa; end
        end
        function medge = edgeMobility(obj,pts,~,~)
            medge = obj.kappa*ones(size(pts,1),1);
        end
    end
end
