classdef RandomTerrain < fieldgsp.field.Field
%RANDOMTERRAIN Terrain potential synthesized from a seed (legacy fcn_randomterrain; for the robustness check of the previous version)
%   Role of this component: the parameters of the same building blocks as fcn_terrainpotential (slope, meandering channel, tributary, Gaussian wells)
%   are drawn at random, with tendencies that differ by terrain family.
%     random     channel present 80%, 2 to 5 wells
%     confluence the tributary joins (dir = -1), branch the tributary splits off (dir = +1)
%     few        1 well, many 7 to 9 wells (channel present 50%), nochannel no channel
%   Random numbers are consumed in the same order as in the legacy function (rng(seed) → slope → chan → family-specific decisions → wells).
%   par holds the parameters, and value is slope − channel (the tributary is combined by the maximum) − wells.
    properties (SetAccess = private)
        seed (1,1) double
        family (1,1) string
        par struct
    end
    methods
        function obj = RandomTerrain(seed,family)
            arguments
                seed (1,1) double {mustBeInteger}
                family (1,1) string {mustBeMember(family,["random","confluence","branch","few","many","nochannel"])} = "random"
            end
            rng(seed)
            par.seed = seed; par.family = family;
            par.slope = 0.4 + 0.6*rand;
            par.chan = struct('c0',-0.75+0.3*rand,'amp',0.05+0.15*rand,'freq',2+2*rand, ...
                'phase',2*pi*rand,'depth',0.8+0.5*rand,'width',0.05+0.03*rand);
            par.hasChannel = true; par.trib = [];
            switch family
                case "random",     par.hasChannel = rand < 0.8; wellRange = [2 5]; wRange = [0.08 0.14]; sep = 0.3;
                case "confluence", wellRange = [2 4]; wRange = [0.08 0.14]; sep = 0.3;
                    par.trib = struct('xj',-0.3+0.6*rand,'yStart',0.2+0.5*rand,'depth',0.6+0.4*rand,'width',0.04+0.03*rand,'dir',-1);
                case "branch",     wellRange = [2 4]; wRange = [0.08 0.14]; sep = 0.3;
                    par.trib = struct('xj',-0.3+0.6*rand,'yStart',0.2+0.5*rand,'depth',0.6+0.4*rand,'width',0.04+0.03*rand,'dir',+1);
                case "few",        wellRange = [1 1]; wRange = [0.10 0.14]; sep = 0.3;
                case "many",       par.hasChannel = rand < 0.5; wellRange = [7 9]; wRange = [0.06 0.10]; sep = 0.22;
                case "nochannel",  par.hasChannel = false; wellRange = [3 5]; wRange = [0.08 0.14]; sep = 0.3;
            end
            numWell = randi(wellRange);
            centers = zeros(0,2); widths = zeros(0,1); depths = zeros(0,1);
            tries = 0;
            while size(centers,1) < numWell && tries < 2000
                tries = tries + 1;
                c = -0.8 + 1.6*rand(1,2);
                if par.hasChannel && fieldgsp.field.RandomTerrain.channelDist(c(1),c(2),par) < 0.25, continue, end
                if ~isempty(centers) && min(vecnorm(centers-c,2,2)) < sep, continue, end
                centers(end+1,:) = c; %#ok<AGROW>
                widths(end+1,1) = wRange(1) + diff(wRange)*rand; %#ok<AGROW>
                depths(end+1,1) = 0.5 + 0.5*rand; %#ok<AGROW>
            end
            par.wells = [centers widths depths];
            obj.seed = seed; obj.family = family; obj.par = par;
        end
        function u = value(obj,x,y)
            par = obj.par;
            u = par.slope*y;
            if par.hasChannel
                yc = fieldgsp.field.RandomTerrain.mainChannel(x,par);
                g = exp(-((y-yc).^2)/(2*par.chan.width^2));
                if ~isempty(par.trib)
                    [yt,active] = fieldgsp.field.RandomTerrain.tribChannel(x,par);
                    gt = exp(-((y-yt).^2)/(2*par.trib.width^2)).*active;
                    u = u - max(par.chan.depth*g, par.trib.depth*gt);   % combined by the maximum so that the depth is not doubled where they cross
                else
                    u = u - par.chan.depth*g;
                end
            end
            for iw = 1:size(par.wells,1)
                cx = par.wells(iw,1); cy = par.wells(iw,2); sg = par.wells(iw,3); am = par.wells(iw,4);
                u = u - am*exp(-((x-cx).^2 + (y-cy).^2)/(2*sg^2));
            end
        end
    end
    methods (Static)
        function yc = mainChannel(x,par)
            yc = par.chan.c0 + par.chan.amp*sin(par.chan.freq*x + par.chan.phase);
        end
        function [yt,active] = tribChannel(x,par)
            tr = par.trib; yj = fieldgsp.field.RandomTerrain.mainChannel(tr.xj,par);
            if tr.dir < 0, xe = -1; active = x <= tr.xj; else, xe = 1; active = x >= tr.xj; end
            yt = yj + (tr.yStart - yj).*(x - tr.xj)/(xe - tr.xj);
        end
        function d = channelDist(x,y,par)
            d = abs(y - fieldgsp.field.RandomTerrain.mainChannel(x,par));
            if ~isempty(par.trib)
                [yt,active] = fieldgsp.field.RandomTerrain.tribChannel(x,par);
                dt = abs(y - yt); dt(~active) = inf;
                d = min(d,dt);
            end
        end
    end
end
