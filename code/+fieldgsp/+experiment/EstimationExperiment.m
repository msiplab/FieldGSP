classdef EstimationExperiment
%ESTIMATIONEXPERIMENT Estimation and identifiability experiment (legacy main_mobility_estimation, Sections 5-6)
%   run(c) estimates θ̂ from noise-free observations for each observation set × excitation × Δt of the MobilityCase c,
%   and records the error against the reference values and the singular values of the sensitivity matrix. sensitivityByRegion is the source of Fig. 4(a) (median per region).
%   The results are the struct array results (same fields as results in the legacy script) and the per-region sensitivity sensByBasinDt.
    properties
        verbose (1,1) logical = false
    end
    methods
        function out = run(obj,c)
            est = c.estimator(); s = c.setup; kappaTrue = c.kappaRef;
            results = struct('set',{},'f0',{},'dt',{},'kappaHat',{},'relErr',{},'relErrB',{},'sv',{},'sens',{});
            for idt = 1:numel(s.dtList)
                tList = s.dtList(idt)*(1:s.numTime);
                for is = 1:numel(c.sets)
                    idxS = c.sets(is).idx;
                    for ic = 1:numel(c.f0)
                        Y = c.gftTrue.trajectory(c.f0{ic},tList,idxS);
                        kHat = est.fit(Y,c.f0{ic},tList,idxS);
                        relErrB = abs(kHat-kappaTrue)./max(abs(kappaTrue),1e-6); relErr = norm(kHat-kappaTrue)/norm(kappaTrue);
                        J = est.sensitivity(kappaTrue,c.f0{ic},tList,idxS);
                        sv = svd(J); sens = sqrt(sum(J.^2,1)).';
                        if obj.verbose
                            fprintf('%-14s %-16s dt=%-5g %-34s rel.err %.3f  sv %s\n',c.sets(is).name,c.f0name{ic},s.dtList(idt),mat2str(round(kHat.',3)),relErr,mat2str(sv.',2));
                        end
                        results(end+1) = struct('set',c.sets(is).name,'f0',c.f0name{ic},'dt',s.dtList(idt),'kappaHat',kHat, ...
                            'relErr',relErr,'relErrB',relErrB,'sv',sv,'sens',sens); %#ok<AGROW>
                    end
                end
            end
            out.results = results;
            [out.sensAllDt,out.sensByBasinDt] = obj.sensitivityByRegion(c);
            out.sensAll = out.sensAllDt(:,:,end); out.sensByBasin = out.sensByBasinDt(:,:,end);
            out.piBasin = accumarray(c.lab,c.gftTrue.gibbsPi(:),[c.numRegion() 1]);
        end
        function [sensAllDt,sensByBasinDt] = sensitivityByRegion(~,c)
            %SENSITIVITYBYREGION max_t |∂f(t)(x)/∂log θ_i| at all points, and its median over x in each region (for each record of dtList)
            est = c.estimator(); s = c.setup; P = c.numRegion(); nP = c.numParam();
            sensAllDt = zeros(size(c.pts,1),nP,numel(s.dtList)); sensByBasinDt = zeros(P,nP,numel(s.dtList));
            for idt = 1:numel(s.dtList)
                tList = s.dtList(idt)*(1:s.numTime);
                sensAllDt(:,:,idt) = est.pointSensitivity(c.kappaRef,c.f0{1},tList);
                for bx = 1:P, sensByBasinDt(bx,:,idt) = median(sensAllDt(c.lab==bx,:,idt),1); end
            end
        end
    end
end
