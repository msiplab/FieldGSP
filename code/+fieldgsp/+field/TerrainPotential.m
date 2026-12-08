classdef TerrainPotential < fieldgsp.field.Field
%TERRAINPOTENTIAL Terrain potential U(x,y): slope + meandering channel + 3 wells (same formula as legacy fcn_terrainpotential)
%   chanSlope multiplies the channel depth by (1 + chanSlope*x), which lowers the channel bottom toward larger x (0.3 in the paper).
%   Separation into components: the slope (slope), the channel (channel) and the wells (pits) are separate methods, so each contribution can be checked individually.
%   value = slope + channel + pits, added in the same order as in the legacy function, bit for bit.
    properties
        chanSlope (1,1) double = 0
        pits (:,4) double = [-0.44  0.24  0.110  0.85      % [cx cy sigma amp]
                             0.24  0.50  0.100  0.75
                             0.60 -0.10  0.090  0.65]
    end
    methods
        function obj = TerrainPotential(chanSlope)
            if nargin >= 1, obj.chanSlope = chanSlope; end
        end
        function u = value(obj,x,y)
            u = obj.slope(x,y);
            u = u - obj.channelDepth(x,y);
            for ipit = 1:size(obj.pits,1)
                u = u - obj.pitDepth(x,y,ipit);
            end
        end
        function u = slope(~,x,y)
            %SLOPE Uniform slope 0.8*y (higher for larger y)
            u = 0.8*y;
        end
        function yc = channelCenter(~,x)
            %CHANNELCENTER Centerline y_c(x) of the meandering channel
            yc = -0.64 + 0.12*sin(3.0*x);
        end
        function d = channelDepth(obj,x,y)
            %CHANNELDEPTH Depth of the channel groove (Gaussian, width 0.06, depth 1.1*(1 + chanSlope*x))
            yc = obj.channelCenter(x);
            d = 1.1*(1 + obj.chanSlope*x).*exp(-((y-yc).^2)/(2*0.060^2));
        end
        function d = pitDepth(obj,x,y,ipit)
            %PITDEPTH Depth of the ipit-th well (isotropic Gaussian)
            cx = obj.pits(ipit,1); cy = obj.pits(ipit,2);
            sg = obj.pits(ipit,3); am = obj.pits(ipit,4);
            d = am*exp(-(((x-cx).^2 + (y-cy).^2)/(2*sg^2)));
        end
    end
end
