%MAKE_GOLDEN Save the output of the legacy code (code_legacy/) as the golden data in tests/golden/ (the tests do not call the legacy code)
%
%   Run: from the repository root,  run('tools/make_golden.m')
%   Outputs
%     tests/golden/legacy_parts.mat       output of the legacy functions for each component (setup of the paper: rng(7), N = 100, k = 10, T = 0.07, chanSlope = 0.3)
%     tests/golden/legacy_experiments.mat summary of the saved results of the legacy scripts (from results/mobility_estimation.mat and
%                                         mobility_prediction_dt0.05_noise{0,0.01}.mat; a part is omitted if its file is missing)
%   The legacy code is frozen for bitwise reproduction, so rerunning this script gives the same golden data.
%   When the golden data is regenerated, write the reason in the commit message.

clear
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'code_legacy'));
goldenDir = fullfile(root,'tests','golden');

%% Setup of the paper (random numbers are consumed in the same order as Secs. 1-4 of main_mobility_estimation)
G = struct();
rng(7)
G.chanSlope = 0.3; G.T = 0.07; G.numNodes = 100; G.numNeighbors = 10; G.chebDegree = 64;
G.depthDelta = 0.75; G.leveeMob = 0.2; G.ifacePairs = [1 0];
fieldFun = @(x,y) fcn_terrainpotential(x,y,G.chanSlope);
G.chebCoef = fcn_chebcoef2d(fieldFun,G.chebDegree);
G.basinInfo = fcn_fieldbasins(G.chebCoef,G.T,240,G.T);
G.pts = 2*rand(G.numNodes,2)-1;
G.uval = fcn_chebval2d(G.chebCoef,G.pts(:,1),G.pts(:,2));
[G.lab,G.regionInfo] = fcn_regionlabels(G.basinInfo,G.chebCoef,G.pts,G.depthDelta);
[G.mi,G.mj] = fcn_edgelist(G.pts,G.uval,G.T,G.numNeighbors);
[G.MedgeTrue,G.trueInfo] = fcn_mobilityedges_true(G.pts,G.mi,G.mj,G.leveeMob,G.lab==1);
G.P = G.regionInfo.numRegion;
G.kappaTrue = [4 0.8 0.8 0.8 0.8 0.2].';
G.gftNom = fcn_fieldgft(G.pts,G.uval,G.T,G.numNeighbors,[]);
G.gftTrue = fcn_fieldgft(G.pts,G.uval,G.T,G.numNeighbors,[],G.MedgeTrue);
rng(3); G.idxRandom = fcn_samplingset(G.pts,G.P,"random");
G.idxGreedy = fcn_samplingset(G.pts,G.P,"greedy",basis=G.gftNom.basis(:,1:G.P));
yc = -0.64 + 0.12*sin(3.0*(-0.6));
G.f0 = {rand(G.numNodes,1), exp(-((G.pts(:,1)+0.6).^2 + (G.pts(:,2)-yc).^2)/(2*0.15^2))};

%% Field: terrain on a grid (chanSlope 0 and 0.3)
[G.terrain.x,G.terrain.y] = meshgrid(linspace(-1,1,37),linspace(-1,1,41));
G.terrain.u0 = fcn_terrainpotential(G.terrain.x,G.terrain.y,0);
G.terrain.u03 = fcn_terrainpotential(G.terrain.x,G.terrain.y,0.3);

%% Graph: generator (three mobilities)
mobs = {[], 2*ones(G.numNodes,1), G.MedgeTrue}; G.generator = struct('mobility',{},'genL',{},'kernelW',{},'gibbsPi',{},'epsScale',{});
for q = 1:3
    if isempty(mobs{q}), [L,W,p,e] = fcn_langevingenerator(G.pts,G.uval,G.T,G.numNeighbors);
    else, [L,W,p,e] = fcn_langevingenerator(G.pts,G.uval,G.T,G.numNeighbors,mobs{q}); end
    G.generator(q) = struct('mobility',mobs{q},'genL',L,'kernelW',W,'gibbsPi',p,'epsScale',e);
end

%% Mobility: legacy-compatible river test, estimation model (without / with slope)
G.MedgeDefaultRiver = fcn_mobilityedges_true(G.pts,G.mi,G.mj,G.leveeMob);
G.thetaModel = [3.9 0.77 0.74 0.81 0.80 0.57].';
G.medgeModel = fcn_mobilityedges_model(G.thetaModel,G.lab,G.mi,G.mj,G.ifacePairs,G.pts);
G.thetaModelTrend = [G.thetaModel; 0.3; -0.2];
G.medgeModelTrend = fcn_mobilityedges_model(G.thetaModelTrend,G.lab,G.mi,G.mj,G.ifacePairs,G.pts);

%% Observation sets: 6 rules × M ∈ {P, 2P} (random is right after rng(3))
V = G.gftNom.basis(:,1:G.P); G.sampling = struct();
for name = ["random","spread","field","fieldcover","greedy","fieldgreedy"]
    for M = [G.P 2*G.P]
        rng(3); G.sampling.(name).(sprintf('M%d',M)) = fcn_samplingset(G.pts,M,name,basinInfo=G.basinInfo,basis=V,uval=G.uval);
    end
end

%% Estimation: estimate and sensitivity for greedy, uniform excitation, dt = 0.05 (same procedure as Sec. 5 of main_mobility_estimation)
opts = optimoptions('lsqnonlin','Display','off','FunctionTolerance',1e-14,'StepTolerance',1e-12, ...
    'OptimalityTolerance',1e-12,'MaxFunctionEvaluations',5000,'FiniteDifferenceType','central');
traj = @(g,f0,tL,idx) g.basis(idx,:)*(exp(-g.eigVal(:)*tL).*(g.basis.'*(g.gibbsPi(:).*f0)));
gftModel = @(theta) fcn_fieldgft(G.pts,G.uval,G.T,G.numNeighbors,[],fcn_mobilityedges_model(theta,G.lab,G.mi,G.mj,G.ifacePairs,G.pts));
unpack = @(z) [exp(min(max(z(1:6),-20),20)); z(7:end)];
G.fit.dt = 0.05; G.fit.tList = G.fit.dt*(1:72); G.fit.idx = G.idxGreedy; G.fit.f0 = G.f0{1};
G.fit.Y = traj(G.gftTrue,G.fit.f0,G.fit.tList,G.fit.idx);
resid = @(z) G.fit.Y(:) - reshape(traj(gftModel(unpack(z)),G.fit.f0,G.fit.tList,G.fit.idx),[],1);
[z0,G.fit.resNorm] = fcn_fitmobility(resid,6,6,2,opts); G.fit.theta = unpack(z0);
h = 1e-4; zt = log(G.kappaTrue); Jm = zeros(numel(G.fit.idx)*numel(G.fit.tList),6);
for b = 1:6
    lp = zt; lm = zt; lp(b) = lp(b)+h; lm(b) = lm(b)-h;
    Jm(:,b) = reshape(traj(gftModel(exp(lp)),G.fit.f0,G.fit.tList,G.fit.idx) - traj(gftModel(exp(lm)),G.fit.f0,G.fit.tList,G.fit.idx),[],1)/(2*h);
end
G.fit.J = Jm;

%% Components of the previous version (Part B): random terrains (family × seed) and the time scales of the terrain of the paper
[gx,gy] = meshgrid(linspace(-1,1,25));
G.randomTerrain = struct('seed',{},'family',{},'par',{},'u',{});
for family = ["random","confluence","branch","few","many","nochannel"]
    for seed = [1 7]
        [fieldFun,par] = fcn_randomterrain(seed,family);
        G.randomTerrain(end+1) = struct('seed',seed,'family',family,'par',par,'u',fieldFun(gx,gy)); %#ok<SAGROW>
    end
end
G.randomTerrain = G.randomTerrain(:);
G.terrain.gx25 = gx; G.terrain.gy25 = gy;
G.timescales = fcn_fieldtimescales(G.chebCoef,G.T,G.basinInfo,120);

G.generatedOn = string(datetime('now')); G.matlabVersion = version;
save(fullfile(goldenDir,'legacy_parts.mat'),'-struct','G','-v7');
fprintf('Saved: %s\n',fullfile(goldenDir,'legacy_parts.mat'));

%% Summary of the saved results of the legacy scripts
E = struct(); resultDir = fullfile(root,'results');
f = fullfile(resultDir,'mobility_estimation.mat');
if isfile(f)
    S = load(f);
    E.estimation = struct('pts',S.pts,'uval',S.uval,'lab',S.lab,'mi',S.mi,'mj',S.mj,'MedgeTrue',S.MedgeTrue,'kappaRef',S.kappaRef, ...
        'P',S.P,'numParam',S.numParam,'sets',S.sets,'f0',{S.f0},'results',S.results,'sensByBasin',S.sensByBasin,'dtList',S.dtList);
    if isfield(S,'sensByBasinDt'), E.estimation.sensByBasinDt = S.sensByBasinDt; end
else
    warning('%s is missing; the golden data for estimation is not created',f);
end
for noise = [0 0.01]
    f = fullfile(resultDir,sprintf('mobility_prediction_dt0.05_noise%g.mat',noise));
    if isfile(f)
        Pr = load(f,'E','methods','useSets','kappaHat','dt','noiseRel');
        E.(sprintf('prediction_noise%s',strrep(num2str(noise),'.','p'))) = Pr;
    else
        warning('%s is missing; the golden data for prediction is not created',f);
    end
end
%% What the tables of the supplement, Part A need (predictions for 4 tags and 10 realizations, auxiliary information of the estimation)
if isfield(E,'estimation')
    E.estimation.paramName = S.paramName; E.estimation.mobTrue = S.mobTrue; E.estimation.T = S.T; E.estimation.numNeighbors = S.numNeighbors;
end
for tag = ["dt0.5_noise0","dt0.5_noise0.01","dt0.05_noise0","dt0.05_noise0.01"]
    f = fullfile(resultDir,"mobility_prediction_" + tag + ".mat");
    if isfile(f), E.predictionByTag.(strrep(tag,'.','p')) = load(f,'E','methods','useSets','kappaHat'); end
    f = fullfile(resultDir,"mobility_realization_check_" + tag + ".mat");
    if isfile(f), E.realizationByTag.(strrep(tag,'.','p')) = load(f); end
end
%% Tables of the supplement, Part A: strings of the .tex that the legacy script writes from the same results/ (for the equivalence test of the table writer)
if isfield(E,'predictionByTag') && isfield(E,'realizationByTag') && isfield(E,'estimation')
    E.tablesA = legacyTablesA(root,resultDir);   % the legacy script starts with clear, so it is run inside a function to protect the workspace
end

%% 10-realization check: golden data from rerunning the legacy script with the current legacy code (the mat files in results/ are from an old version of 2026-09-21, so they are not compared)
E.realizationFresh = legacyRealization(root,0.05,0.01,3);   % dt = 0.05, noise 1%, seeds 1..3 (to save time)

%% Summary of the main experiment of the previous version (sampling_study.mat)
f = fullfile(resultDir,'sampling_study.mat');
if isfile(f)
    Q = load(f);
    E.samplingStudy = struct('numBand',Q.numBand,'eigVal',Q.gft.eigVal,'modeEnergy',Q.modeEnergy,'sampleList',Q.sampleList,'ruleList',Q.ruleList, ...
        'ampErr',Q.ampErr,'sigMin',Q.sigMin,'randStat',Q.randStat,'setStore',{Q.setStore},'errRel',Q.errRel,'errDemo',Q.errDemo,'idxDemo',Q.idxDemo, ...
        'coefTrue',Q.coefTrue,'labelPts',Q.labelPts,'pts',Q.pts,'nodeList',Q.nodeList,'specField',Q.specField,'specRand',Q.specRand, ...
        'ampFieldN',Q.ampFieldN,'ampRandN',Q.ampRandN,'idxRandFail',Q.idxRandFail,'ampRandFail',Q.ampRandFail);
else
    warning('%s is missing; the golden data for samplingStudy is not created',f);
end
E.generatedOn = string(datetime('now'));
save(fullfile(goldenDir,'legacy_experiments.mat'),'-struct','E','-v7');
fprintf('Saved: %s\n',fullfile(goldenDir,'legacy_experiments.mat'));

function tables = legacyTablesA(root,resultDir)
%LEGACYTABLESA Run legacy main_mobility_supplement_tables in a temporary folder and return the written .tex as strings
tmpDoc = tempname; mkdir(tmpDoc);
tmpCode = fullfile(tmpDoc,'code'); mkdir(tmpCode); mkdir(fullfile(tmpDoc,'docs')); mkdir(fullfile(tmpDoc,'results'));
for tag = ["dt0.5_noise0","dt0.5_noise0.01","dt0.05_noise0","dt0.05_noise0.01"]
    copyfile(fullfile(resultDir,"mobility_prediction_" + tag + ".mat"),fullfile(tmpDoc,'results'));
    copyfile(fullfile(resultDir,"mobility_realization_check_" + tag + ".mat"),fullfile(tmpDoc,'results'));
end
copyfile(fullfile(resultDir,'mobility_estimation.mat'),fullfile(tmpDoc,'results'));
copyfile(fullfile(root,'code_legacy','fcn_*.m'),tmpCode);
src = fileread(fullfile(root,'code_legacy','main_mobility_supplement_tables.m'));
src = regexprep(src,'^clear\s*$','','lineanchors','once');          % remove the leading clear (run in the function workspace)
fid = fopen(fullfile(tmpCode,'main_mobility_supplement_tables.m'),'w'); fwrite(fid,src); fclose(fid);
here = pwd; cleanup = onCleanup(@() cd(here)); cd(tmpCode);
run(fullfile(tmpCode,'main_mobility_supplement_tables.m'));
cd(here);
files = dir(fullfile(tmpDoc,'docs','tab_mob_*.tex')); tables = struct();
for f = files.', tables.(regexprep(f.name,'\.tex$','')) = fileread(fullfile(tmpDoc,'docs',f.name)); end
rmdir(tmpDoc,'s');
end

function Q = legacyRealization(root,dt,noiseRel,numSeed)
%LEGACYREALIZATION Run legacy main_mobility_realization_check in a temporary folder for numSeed seeds only and return the saved results
tmp = tempname; mkdir(tmp); tmpCode = fullfile(tmp,'code'); mkdir(tmpCode); mkdir(fullfile(tmp,'results'));
copyfile(fullfile(root,'code_legacy','fcn_*.m'),tmpCode);
src = fileread(fullfile(root,'code_legacy','main_mobility_realization_check.m'));
src = regexprep(src,'^clear\s*$','','lineanchors','once');
src = regexprep(src,'numSeed = 10;',sprintf('numSeed = %d;',numSeed),'once');
fid = fopen(fullfile(tmpCode,'main_mobility_realization_check.m'),'w'); fwrite(fid,src); fclose(fid);
setenv('FIELDGSP_DT',num2str(dt)); setenv('FIELDGSP_NOISE',num2str(noiseRel));
here = pwd; cleanup = onCleanup(@() cd(here)); cd(tmpCode);
evalc("run(fullfile(tmpCode,'main_mobility_realization_check.m'))");
cd(here); setenv('FIELDGSP_DT',''); setenv('FIELDGSP_NOISE','');
Q = load(fullfile(tmp,'results',sprintf('mobility_realization_check_dt%g_noise%g.mat',dt,noiseRel)));
rmdir(tmp,'s');
end
