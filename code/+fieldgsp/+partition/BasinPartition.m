classdef BasinPartition
%BASINPARTITION Partition by the gradient flow of the field U (basins of the wells). Uses neither points nor a graph (legacy fcn_fieldbasins)
%   Role of this component: determines the number and shape of the metastable basins from the field alone, given in Chebyshev representation.
%   Steps (each is a static method and can be checked on its own):
%     1. descend      steepest descent on the grid finds the local minimum each point flows to, giving a naive partition into basins
%     2. saddleHeights height of the saddle between adjacent basins (minimum, over grid points touching at the boundary, of the higher of the two)
%     3. mergeByPersistence merges wells whose persistence (saddle − well bottom) is below barrierMin into a neighbor
%     4. gibbsMassOf  Gibbs mass of each region π(R) ∝ ∫_R e^{-U/T}
%   Regions are renumbered in ascending order of the well-bottom height (1 is the deepest = the channel).
%   toStruct() returns a struct identical to the legacy basinInfo.
    properties (SetAccess = private)
        gridX double
        gridY double
        label double          % gridSize×gridSize region indices
        minPos (:,2) double   % position of the well bottom of each region
        minVal (:,1) double   % height of the well bottom (ascending)
        barrier (:,1) double  % barrier height (lowest saddle − well bottom)
        gibbsMass (:,1) double
        areaFrac (:,1) double
        numBasin (1,1) double
        temperature (1,1) double
        barrierMin (1,1) double
        gridSize (1,1) double
    end
    methods
        function obj = BasinPartition(field,temperature,gridSize,barrierMin)
            arguments
                field                                  % fieldgsp.field.Field (Chebyshev representation assumed)
                temperature (1,1) double {mustBePositive}
                gridSize (1,1) double {mustBePositive,mustBeInteger} = 240
                barrierMin (1,1) double {mustBeNonnegative} = 2*temperature
            end
            obj.temperature = temperature; obj.gridSize = gridSize; obj.barrierMin = barrierMin;
            axisVec = linspace(-1,1,gridSize);
            [obj.gridX,obj.gridY] = meshgrid(axisVec,axisVec);
            gridU = field.value(obj.gridX,obj.gridY);
            [labelRaw,uniqueRoot] = fieldgsp.partition.BasinPartition.descend(gridU);
            numRaw = numel(uniqueRoot);
            minPosRaw = [obj.gridX(uniqueRoot) obj.gridY(uniqueRoot)];
            minValRaw = gridU(uniqueRoot);
            saddle = fieldgsp.partition.BasinPartition.saddleHeights(gridU,labelRaw,numRaw);
            [mergeTo,saddle] = fieldgsp.partition.BasinPartition.mergeByPersistence(saddle,minValRaw,barrierMin);
            [aliveIdx,~,newLabel] = unique(mergeTo);
            numBasin = numel(aliveIdx);
            label = reshape(newLabel(labelRaw),gridSize,gridSize);
            minPos = minPosRaw(aliveIdx,:);
            minVal = minValRaw(aliveIdx);
            barrierVal = min(saddle(aliveIdx,aliveIdx),[],2) - minVal;
            gibbsMass = fieldgsp.partition.BasinPartition.gibbsMassOf(gridU,label,numBasin,temperature);
            areaFrac = accumarray(label(:),1,[numBasin 1])/numel(label);
            % Renumber in ascending order of the well-bottom height
            [minVal,order] = sort(minVal,'ascend');
            minPos = minPos(order,:); barrierVal = barrierVal(order);
            gibbsMass = gibbsMass(order); areaFrac = areaFrac(order);
            relabel = zeros(numBasin,1); relabel(order) = 1:numBasin;
            obj.label = relabel(label);
            obj.minPos = minPos; obj.minVal = minVal; obj.barrier = barrierVal;
            obj.gibbsMass = gibbsMass; obj.areaFrac = areaFrac; obj.numBasin = numBasin;
        end
        function s = toStruct(obj)
            %TOSTRUCT Struct identical to basinInfo of the legacy code
            s = struct('gridX',obj.gridX,'gridY',obj.gridY,'label',obj.label, ...
                'minPos',obj.minPos,'minVal',obj.minVal,'barrier',obj.barrier, ...
                'gibbsMass',obj.gibbsMass,'areaFrac',obj.areaFrac,'numBasin',obj.numBasin);
        end
        function labelPts = labelAt(obj,pts)
            %LABELAT Region index of the points pts (the index of the nearest grid point; same as legacy fcn_labelat)
            labelPts = fieldgsp.partition.BasinPartition.labelOnGrid(obj.gridX,obj.label,pts);
        end
    end
    methods (Static)
        function [label,uniqueRoot] = descend(gridU)
            %DESCEND Assign each grid point to the local minimum it reaches by 8-neighbor steepest descent
            gridSize = size(gridU,1); numGrid = gridSize^2;
            nextIdx = (1:numGrid).';
            [rowIdx,colIdx] = ndgrid(1:gridSize,1:gridSize);
            rowIdx = rowIdx(:); colIdx = colIdx(:);
            bestVal = gridU(:);
            for dr = -1:1
                for dc = -1:1
                    if dr == 0 && dc == 0, continue, end
                    rr = min(max(rowIdx+dr,1),gridSize);
                    cc = min(max(colIdx+dc,1),gridSize);
                    nb = rr + (cc-1)*gridSize;
                    isLower = gridU(nb) < bestVal;
                    bestVal(isLower) = gridU(nb(isLower));
                    nextIdx(isLower) = nb(isLower);
                end
            end
            rootIdx = nextIdx;
            while true
                newRoot = nextIdx(rootIdx);
                if isequal(newRoot,rootIdx), break, end
                rootIdx = newRoot;
            end
            [uniqueRoot,~,label] = unique(rootIdx);
        end
        function saddle = saddleHeights(gridU,label,numRaw)
            %SADDLEHEIGHTS Saddle height for each pair of basins (inf if they do not touch)
            gridSize = size(gridU,1);
            [rowIdx,colIdx] = ndgrid(1:gridSize,1:gridSize);
            rowIdx = rowIdx(:); colIdx = colIdx(:);
            saddle = inf(numRaw);
            for dim = 1:2
                if dim == 1
                    ia = sub2ind([gridSize gridSize],rowIdx(rowIdx<gridSize),colIdx(rowIdx<gridSize));
                    ib = ia + 1;
                else
                    ia = sub2ind([gridSize gridSize],rowIdx(colIdx<gridSize),colIdx(colIdx<gridSize));
                    ib = ia + gridSize;
                end
                la = label(ia); lb = label(ib);
                isCut = la ~= lb;
                hgt = max(gridU(ia(isCut)),gridU(ib(isCut)));
                pairA = la(isCut); pairB = lb(isCut);
                pairIdx = sub2ind([numRaw numRaw],[pairA;pairB],[pairB;pairA]);
                saddle(:) = min(saddle(:),accumarray(pairIdx,[hgt;hgt],[numRaw^2 1],@min,inf));
            end
        end
        function [mergeTo,saddle] = mergeByPersistence(saddle,minVal,barrierMin)
            %MERGEBYPERSISTENCE Merge wells with persistence < barrierMin into the neighbor connected through the lowest saddle
            numRaw = numel(minVal);
            mergeTo = (1:numRaw).';
            isAlive = true(numRaw,1);
            while sum(isAlive) > 1
                [barrierVal,nbrIdx] = min(saddle,[],2);
                persist = barrierVal - minVal;
                persist(~isAlive) = inf;
                [worst,ib] = min(persist);
                if worst >= barrierMin, break, end
                ja = nbrIdx(ib);
                mergeTo(mergeTo == ib) = ja;
                isAlive(ib) = false;
                saddle(ja,:) = min(saddle(ja,:),saddle(ib,:));
                saddle(:,ja) = min(saddle(:,ja),saddle(:,ib));
                saddle(ja,ja) = inf;
                saddle(ib,:) = inf; saddle(:,ib) = inf;
            end
        end
        function gibbsMass = gibbsMassOf(gridU,label,numBasin,temperature)
            %GIBBSMASSOF Gibbs mass of each region (normalized sum of e^{-U/T} on the grid)
            logW = -gridU(:)/temperature;
            logW = logW - max(logW);
            weight = exp(logW);
            gibbsMass = accumarray(label(:),weight,[numBasin 1]);
            gibbsMass = gibbsMass/sum(gibbsMass);
        end
        function labelPts = labelOnGrid(gridX,label,pts)
            axisVec = gridX(1,:);
            numGrid = numel(axisVec);
            ix = min(max(round((pts(:,1)+1)/2*(numGrid-1))+1,1),numGrid);
            iy = min(max(round((pts(:,2)+1)/2*(numGrid-1))+1,1),numGrid);
            labelPts = label(sub2ind([numGrid numGrid],iy,ix));
        end
    end
end
