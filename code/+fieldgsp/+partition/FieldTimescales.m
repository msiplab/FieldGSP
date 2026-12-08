classdef FieldTimescales
%FIELDTIMESCALES Predict the time scale of each basin and the band from the field alone (legacy fcn_fieldtimescales; no point process or graph needed; the theory of the previous version)
%   Discretizes the continuous generator T∇² − ∇U·∇ on a gridSize² grid (exponential-type transition rates that preserve detailed balance), giving
%     lamRel(b)  second eigenvalue of the operator restricted to basin b (reflecting boundary) = relaxation rate at which the water level evens out within the basin
%     lamEscD(b) smallest eigenvalue with an absorbing boundary for leaving basin b (discrete escape rate)
%     lamEscC(b) escape rate from the capacity cap(A,B)/π(b) (A = bottom of basin b, B = bottoms of the other basins)
%     ratioR     lamRel./lamEscC (metastable if ≫ 1); inBand / K / gapPred  basins that fall in the band and the predicted gap
%   The default gridSize is 120 (the legacy function). The tables of the supplement use 240 (same as the grid of the main experiment).
    properties (SetAccess = private)
        lamRel (:,1) double
        lamEscD (:,1) double
        lamEscC (:,1) double
        ratioR (:,1) double
        deepest (1,1) double
        inBand (1,:) double
        K (1,1) double
        gapPred (1,1) double
        gridSize (1,1) double
    end
    methods
        function obj = FieldTimescales(field,temperature,partition,gridSize)
            arguments
                field
                temperature (1,1) double {mustBePositive}
                partition                                        % BasinPartition or a legacy basinInfo struct
                gridSize (1,1) double {mustBePositive,mustBeInteger} = 120
            end
            if isa(partition,'fieldgsp.partition.BasinPartition'), basinInfo = partition.toStruct(); else, basinInfo = partition; end
            T = temperature; n = gridSize;
            [gx,gy] = meshgrid(linspace(-1,1,n)); U = field.value(gx,gy); U = U(:); h = gx(1,2)-gx(1,1);
            m = size(basinInfo.gridX,1);
            ix = min(max(round((gx(:)+1)/2*(m-1))+1,1),m); iy = min(max(round((gy(:)+1)/2*(m-1))+1,1),m);
            label = basinInfo.label(sub2ind([m m],iy,ix)); label = label(:); B = basinInfo.numBasin;
            N = n*n; idx = reshape(1:N,n,n);
            I = [reshape(idx(1:end-1,:),[],1); reshape(idx(:,1:end-1),[],1)]; J = [reshape(idx(2:end,:),[],1); reshape(idx(:,2:end),[],1)];
            logPi = -U/T; logPi = logPi - max(logPi); piC = exp(logPi); piC = piC/sum(piC); sq = sqrt(piC);
            cond = (T/h^2)*sq(I).*sq(J);
            Cmat = sparse([I;J],[J;I],[cond;cond],N,N);
            rate = @(i,j) (T/h^2)*exp(-(U(j)-U(i))/(2*T));
            Q = sparse([I;J],[J;I],[rate(I,J);rate(J,I)],N,N); rowOut = full(sum(Q,2));
            opts.tol = 1e-8; opts.maxit = 500;
            lamRel = nan(B,1); lamEscD = nan(B,1); lamEscC = nan(B,1);
            Gall = graph(Cmat);
            for b = 1:B
                cells = find(label==b); if numel(cells) < 10, continue, end
                comp = conncomp(subgraph(Gall,cells)); [~,cmax] = max(accumarray(comp(:),1)); cells = cells(comp==cmax); nc = numel(cells);
                keep = label(I)==b & label(J)==b & ismember(I,cells) & ismember(J,cells); Ib = I(keep); Jb = J(keep);
                map = zeros(N,1); map(cells) = 1:nc;
                Qb = sparse([map(Ib);map(Jb)],[map(Jb);map(Ib)],[rate(Ib,Jb);rate(Jb,Ib)],nc,nc);
                Db = spdiags(sq(cells),0,nc,nc); Dbi = spdiags(1./sq(cells),0,nc,nc);
                SN = Db*(Qb - spdiags(full(sum(Qb,2)),0,nc,nc))*Dbi; SN = (SN+SN.')/2;
                SD = Db*(Qb - spdiags(rowOut(cells),0,nc,nc))*Dbi; SD = (SD+SD.')/2;
                ev = sort(abs(eigs(-SN,2,1e-9,opts))); lamRel(b) = ev(2);
                lamEscD(b) = min(abs(eigs(-SD,1,1e-9,opts)));
            end
            Lc = spdiags(full(sum(Cmat,2)),0,N,N) - Cmat;
            live = find(piC > 1e-30*max(piC));
            bottom = cell(B,1);
            for b = 1:B, bottom{b} = find(label==b & U <= basinInfo.minVal(b) + T); end
            for b = 1:B
                A = bottom{b}; Bset = vertcat(bottom{setdiff(1:B,b)});
                if isempty(A) || isempty(Bset), continue, end
                bnd = [A; Bset]; int = setdiff(live,bnd);
                hh = zeros(N,1); hh(A) = 1;
                hh(int) = -Lc(int,int)\(Lc(int,bnd)*hh(bnd));
                cap = hh.'*Lc*hh;
                lamEscC(b) = cap/sum(piC(label==b));
            end
            [~,deepest] = min(basinInfo.minVal); others = setdiff(1:B,deepest);
            minRel = min(lamRel); sel = others(lamEscC(others) < minRel);
            if isempty(sel), gapPred = NaN; else, gapPred = minRel/max(lamEscC(sel)); end
            obj.lamRel = lamRel; obj.lamEscD = lamEscD; obj.lamEscC = lamEscC; obj.ratioR = lamRel./lamEscC;
            obj.deepest = deepest; obj.inBand = [deepest sel]; obj.K = 1+numel(sel); obj.gapPred = gapPred; obj.gridSize = n;
        end
        function s = toStruct(obj)
            s = struct('lamRel',obj.lamRel,'lamEscD',obj.lamEscD,'lamEscC',obj.lamEscC,'ratioR',obj.ratioR, ...
                'deepest',obj.deepest,'inBand',obj.inBand,'K',obj.K,'gapPred',obj.gapPred,'gridSize',obj.gridSize);
        end
    end
end
