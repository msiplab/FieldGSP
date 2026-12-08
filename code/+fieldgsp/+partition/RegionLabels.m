classdef RegionLabels
%REGIONLABELS Partition for the estimation model: based on the basins, with the deepest basin (the channel) split into channel bed and slopes (legacy fcn_regionlabels)
%   Role of this component: determines the regions R_1..R_P that carry the mobility parameters from the field alone.
%   Numbering: 1 = channel bed, bed (within depthDelta of the channel floor), 2 = slopes, slp (rest of the channel basin), 3.. = the other basins (wells).
%   The partition on the grid (regionGrid) is fixed at construction; the labels of points are obtained with label(pts).
    properties (SetAccess = private)
        partition fieldgsp.partition.BasinPartition
        depthDelta (1,1) double
        chanBasin (1,1) double      % basin index of the channel (deepest)
        numRegion (1,1) double
        name cell                   % region names {'channel bed','channel slopes','well k',...}
        basinOf (1,:) double        % basin each region belongs to
        floorU (1,:) double         % height of the channel floor for each column x1
        bedGrid logical
        regionGrid double
        minPos (:,2) double
    end
    properties (Access = private)
        field
    end
    methods
        function obj = RegionLabels(partition,field,depthDelta)
            arguments
                partition fieldgsp.partition.BasinPartition
                field
                depthDelta (1,1) double {mustBePositive} = 0.5
            end
            obj.partition = partition; obj.field = field; obj.depthDelta = depthDelta;
            gridU = field.value(partition.gridX,partition.gridY);
            [~,chanBasin] = min(partition.minVal);
            B = partition.numBasin;
            inChan = partition.label == chanBasin;
            uChan = gridU; uChan(~inChan) = inf;
            floorU = min(uChan,[],1);                        % 1×numGrid: channel floor for each column x1
            bedGrid = inChan & (gridU < floorU + depthDelta);
            others = setdiff(1:B,chanBasin);
            obj.chanBasin = chanBasin; obj.floorU = floorU; obj.bedGrid = bedGrid;
            obj.name = [{'channel bed','channel slopes'}, arrayfun(@(b) sprintf('well %d',b),others,'UniformOutput',false)];
            obj.numRegion = 2+numel(others);
            obj.basinOf = [chanBasin chanBasin others];
            labGrid = partition.label; regGrid = zeros(size(labGrid));
            regGrid(bedGrid) = 1; regGrid(inChan & ~bedGrid) = 2;
            for k = 1:numel(others), regGrid(labGrid == others(k)) = 2+k; end
            obj.regionGrid = regGrid;
            obj.minPos = zeros(obj.numRegion,2);
            for r = 1:obj.numRegion
                uR = gridU; uR(regGrid ~= r) = inf; [~,im] = min(uR(:));
                obj.minPos(r,:) = [partition.gridX(im) partition.gridY(im)];
            end
        end
        function lab = label(obj,pts)
            %LABEL Region index of the points pts (basin from the nearest grid point; channel bed decided by the difference between U at the point and the channel floor)
            p = obj.partition;
            axisVec = p.gridX(1,:); numGrid = numel(axisVec);
            ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
            iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
            linIdx = sub2ind([numGrid numGrid],iy,ix);
            basinPts = p.label(linIdx); basinPts = basinPts(:);
            uPts = obj.field.value(pts(:,1),pts(:,2));
            isBed = (basinPts == obj.chanBasin) & (uPts < obj.floorU(ix).' + obj.depthDelta);
            others = setdiff(1:p.numBasin,obj.chanBasin);
            lab = zeros(size(pts,1),1);
            lab(isBed) = 1; lab(basinPts == obj.chanBasin & ~isBed) = 2;
            for k = 1:numel(others), lab(basinPts == others(k)) = 2+k; end
        end
        function s = toStruct(obj)
            %TOSTRUCT Struct identical to regionInfo of the legacy code
            s = struct('name',{obj.name},'bedGrid',obj.bedGrid,'numRegion',obj.numRegion,'depthDelta',obj.depthDelta, ...
                'chanBasin',obj.chanBasin,'basinOf',obj.basinOf,'floorU',obj.floorU,'minPos',obj.minPos,'regionGrid',obj.regionGrid);
        end
    end
end
