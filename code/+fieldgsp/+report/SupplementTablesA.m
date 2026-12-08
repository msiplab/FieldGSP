classdef SupplementTablesA
%SUPPLEMENTTABLESA Write the LaTeX tables of Part A of the supplement (legacy main_mobility_supplement_tables)
%   write(docDir,S,pred,real):
%     S     struct of the estimation experiment output plus information on the assembled case (built by fromCase(c,estOut); same names as the legacy mobility_estimation.mat)
%     pred  struct mapping a tag ('dt0.5_noise0' etc.) to the output of PredictionExperiment (E, methods, useSets, kappaHat)
%     real  struct mapping a tag to the output of RealizationExperiment (ruleList, numSeed, meetsAll, errNewF, errNewP, errFcF, sigMin)
%   The format is the same as in the legacy script, so the output matches the supplement files tab_mob_*.tex (not included in this repository).
    methods (Static)
        function S = fromCase(c,estOut)
            %FROMCASE Collect the information needed for the tables from the assembled case c and the output of EstimationExperiment, under the same names as the legacy mat file
            S = struct('P',c.numRegion(),'numParam',c.numParam(),'lab',c.lab,'pts',c.pts,'uval',c.uval,'T',c.setup.temperature, ...
                'numNeighbors',c.setup.numNeighbors,'MedgeTrue',c.MedgeTrue,'mobTrue',c.mobNodeTrue,'kappaRef',c.kappaRef, ...
                'paramName',{[c.regions.name, {'banks (river boundary)'}]},'sensByBasin',estOut.sensByBasin,'results',estOut.results);
        end
        function write(docDir,S,pred,real)
            fmt = @(x) strrep(sprintf('%.3g',x),'e-0','e-');
            tex = @(x) regexprep(fmt(x),'(\d)e([-+]?\d+)','$1\\times10^{$2}');
            short = @(nm) regexprep(regexprep(regexprep(nm,'^channel bed$','bed'),'^channel slopes$','slp'),'^well (\d+)$','w$1');
            P = S.P; numParam = S.numParam; nR = accumarray(S.lab,1,[P 1]);
            gT = fieldgsp.graph.FieldGFT.build(S.pts,S.uval,S.T,S.numNeighbors,[],S.MedgeTrue); gN = fieldgsp.graph.FieldGFT.build(S.pts,S.uval,S.T,S.numNeighbors);
            piR = accumarray(S.lab,gT.gibbsPi(:),[P 1]); mobT = S.mobTrue;
            %% Specifications
            fid = fopen(fullfile(docDir,'tab_mob_setup.tex'),'w');
            fprintf(fid,'\\begin{tabular}{@{}lllrrrrr@{}}\\toprule\n$i$ & region $r$ & parameter & $\\pi(\\mathcal{R}_r)$ & points & true mean & true min & true max\\\\\\midrule\n');
            for r = 1:P
                fprintf(fid,'%d & %s (%s) & $\\kappa_{rr}$ & $%s$ & %d & $%.3g$ & $%.3g$ & $%.3g$\\\\\n',r,short(S.paramName{r}),S.paramName{r},tex(piR(r)),nR(r),S.kappaRef(r),min(mobT(S.lab==r)),max(mobT(S.lab==r)));
            end
            for q = P+1:numParam
                fprintf(fid,'%s & banks (bed vs.\\ others) & $\\kappa_b$ & -- & -- & $%.3g$ & -- & --\\\\\n',char('b'+(q-P-1)),S.kappaRef(q));
            end
            fprintf(fid,'\\midrule\n\\multicolumn{8}{@{}l}{$\\lambda_1,\\dots,\\lambda_8$ nominal ($\\kappa\\equiv1$): $%s$}\\\\\n',strjoin(arrayfun(@(x) sprintf('%.3g',x),gN.eigVal(2:9).','UniformOutput',false),', '));
            fprintf(fid,'\\multicolumn{8}{@{}l}{$\\lambda_1,\\dots,\\lambda_8$ true: $%s$}\\\\\n',strjoin(arrayfun(@(x) sprintf('%.3g',x),gT.eigVal(2:9).','UniformOutput',false),', '));
            fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
            %% Sensitivity
            fid = fopen(fullfile(docDir,'tab_mob_sens.tex'),'w');
            fprintf(fid,'\\begin{tabular}{@{}l%s@{}}\\toprule\n$\\mathbf{x}\\in$',repmat('r',1,numParam));
            for c = 1:numParam
                if c <= P, fprintf(fid,' & %s',short(S.paramName{c})); else, fprintf(fid,' & b ($\\kappa_b$)'); end
            end
            fprintf(fid,'\\\\\\midrule\n');
            for r = 1:P, fprintf(fid,'%s',short(S.paramName{r})); for c = 1:numParam, fprintf(fid,' & $%s$',tex(S.sensByBasin(r,c))); end; fprintf(fid,'\\\\\n'); end
            fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
            %% Estimation
            R = S.results;
            fid = fopen(fullfile(docDir,'tab_mob_estimate.tex'),'w');
            fprintf(fid,'\\begin{tabular}{@{}llrlrl@{}}\\toprule\nset & excitation & $\\Delta t$ & $\\hat{\\boldsymbol\\kappa}$ & rel.\\ err. & singular values of the Jacobian\\\\\\midrule\n');
            for i = 1:numel(R)
                fprintf(fid,'%s & %s & $%g$ & $(%s)$ & $%s$ & $%s$\\\\\n',strrep(R(i).set,'  ',' '),R(i).f0,R(i).dt, ...
                    strjoin(arrayfun(@(x) sprintf('%.3g',x),R(i).kappaHat.','UniformOutput',false),', '),tex(R(i).relErr), ...
                    strjoin(arrayfun(@(x) tex(x),R(i).sv.','UniformOutput',false),', '));
            end
            fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
            %% Prediction error
            colHead = ' & fc. $f$ on $\mathcal S$ & fc. $f$ & new $f$ & fc. $p$ & new $p$';
            tags = fieldnames(pred);
            for it = 1:numel(tags)
                Pr = pred.(tags{it}); nS = numel(Pr.useSets);
                fid = fopen(fullfile(docDir,['tab_mob_pred_' strrep(tags{it},'.','p') '.tex']),'w');
                fprintf(fid,'\\begin{tabular}{@{}ll%s@{}}\\toprule\nset & method%s\\\\\\midrule\n',repmat('r',1,5),colHead);
                for is = 1:nS
                    setName = strrep(Pr.useSets(is),'  ',' ');
                    for im = 1:numel(Pr.methods)
                        if im == 1, fprintf(fid,'%s',setName); else, fprintf(fid,' '); end
                        fprintf(fid,' & %s',strrep(Pr.methods{im},'_','\_'));
                        for q = 1:5, v = Pr.E(is,im,q); if isnan(v), fprintf(fid,' & --'); else, fprintf(fid,' & $%s$',tex(v)); end; end
                        fprintf(fid,'\\\\\n');
                    end
                    fprintf(fid,' & $\\hat{\\boldsymbol\\kappa}$ (prop.) & \\multicolumn{5}{l}{$(%s)$}\\\\\n', ...
                        strjoin(arrayfun(@(x) sprintf('%.3g',x),Pr.kappaHat{is}.','UniformOutput',false),', '));
                    if is < nS, fprintf(fid,'\\midrule\n'); end
                end
                fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
            end
            %% 10 realizations
            tags = fieldnames(real);
            for it = 1:numel(tags)
                Q = real.(tags{it});
                fid = fopen(fullfile(docDir,['tab_mob_real_' strrep(tags{it},'.','p') '.tex']),'w');
                nr = numel(Q.ruleList);
                fprintf(fid,'\\begin{tabular}{@{}lrrrrrr@{}}\\toprule\nrule & seed & meets & new $f$ & new $p$ & fc. $f$ & $\\sigma_{\\min}$\\\\\\midrule\n');
                for ir = 1:nr
                    for sd = 1:Q.numSeed
                        if sd == 1, fprintf(fid,'%s',Q.ruleList(ir)); else, fprintf(fid,' '); end
                        fprintf(fid,' & %d & %d & $%s$ & $%s$ & $%s$ & $%s$\\\\\n',sd,Q.meetsAll(sd,ir), ...
                            tex(Q.errNewF(sd,ir)),tex(Q.errNewP(sd,ir)),tex(Q.errFcF(sd,ir)),tex(Q.sigMin(sd,ir)));
                    end
                    fprintf(fid,' & median & & $%s$ & $%s$ & &\\\\\n',tex(median(Q.errNewF(:,ir),'omitnan')),tex(median(Q.errNewP(:,ir),'omitnan')));
                    if ir < nr, fprintf(fid,'\\midrule\n'); end
                end
                fprintf(fid,'\\bottomrule\\end{tabular}\n'); fclose(fid);
            end
        end
    end
end
