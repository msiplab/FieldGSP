%MAIN_REALIZATION_CHECK 原稿の地形で，点過程の実現と点数 N に対する主結果の頑健性
%
%   N = 900（旧原稿），3600，7200（新原稿）について，点過程の乱数種を 10 通り変え，
%     - 低次モードが流域指示関数に近いか（delta_k，モードごとの支配流域）
%     - 場の規則 vs 貪欲法の gamma 比（K = B = 5 と，場が予測する K'' = 4）
%   を出す．N = 900 では k 近傍グラフが幅 0.06 の河道を解像できず（平均点間隔 0.067），
%   実現によって河道の縦モードが帯域に入り込む．N = 3600 では場の予測と一致するはず．
%
%   参考: main_sampling_study, main_kramers_check, main_terrain_ensemble

clear
thisDir = fileparts(mfilename('fullpath'));
resultDir = fullfile(thisDir,'..','results');
S = load(fullfile(resultDir,'sampling_study.mat'),'chebCoef','temperature','numNeighbors','basinInfo');
T = S.temperature; bi = S.basinInfo; B = bi.numBasin; ax = bi.gridX(1,:); m = numel(ax);
seedList = 1:10; nodeList = [900 3600 7200];
res = nan(numel(nodeList),numel(seedList),6);   % [ratio K=5, ratio K''=4, max delta(1..5), delta_4, #dominant-basin distinct, gap]
fprintf(' N     seed  ratio(K=5)  ratio(K''''=4)  delta_k(1..4)              dominant basins   gap5/4\n');
for in = 1:numel(nodeList)
    N = nodeList(in);
    for is = 1:numel(seedList)
        rng(seedList(is)); pts = 2*rand(N,2)-1; u = fcn_chebval2d(S.chebCoef,pts(:,1),pts(:,2));
        g = fcn_fieldgft(pts,u,T,S.numNeighbors,B+2); piN = g.gibbsPi(:);
        ix = min(max(round((pts(:,1)+1)/2*(m-1))+1,1),m); iy = min(max(round((pts(:,2)+1)/2*(m-1))+1,1),m);
        lab = bi.label(sub2ind([m m],iy,ix)); lab = lab(:);
        piB = accumarray(lab,piN,[B 1]); indPC = zeros(N,B); for b = 1:B, indPC(lab==b,b) = 1; end
        dl = zeros(B,1); dom = zeros(1,B);
        for k = 1:B
            al = (accumarray(lab,piN.*g.basis(:,k),[B 1])./max(piB,realmin)).';
            dl(k) = sqrt(sum(piN.*(g.basis(:,k)-indPC*al.').^2));
            e = accumarray(lab,piN.*g.basis(:,k).^2,[B 1]); [~,dom(k)] = max(e);
        end
        rat = nan(1,2);
        for j = 1:2
            if j == 1, Kt = B; useB = 1:B; else, Kt = 4; useB = [1 3 4 5]; end
            V = g.basis(:,1:Kt); gam = @(idx) sqrt(trace(inv(V(idx,:)'*V(idx,:)))/Kt);
            idxF = zeros(Kt,1); for q = 1:Kt, cb = find(lab==useB(q)); [~,im] = min(u(cb)); idxF(q) = cb(im); end
            [~,~,piv] = qr(V.',"vector"); idxG = piv(1:Kt).';
            rat(j) = gam(idxF)/gam(idxG);
        end
        res(in,is,:) = [rat max(dl(1:4)) dl(5) numel(unique(dom)) g.eigVal(B+1)/g.eigVal(B)];
        fprintf('%5d  %3d   %8.3f    %8.3f     %-26s %-16s %5.2f\n',N,seedList(is),rat(1),rat(2),mat2str(round(dl(2:5).',2)),mat2str(dom),g.eigVal(B+1)/g.eigVal(B));
    end
    r5 = squeeze(res(in,:,1)); r4 = squeeze(res(in,:,2));
    fprintf('  N=%d まとめ: ratio(K=5) 中央値 %.3f 最大 %.1f，1.05 以下 %d/%d | ratio(K''''=4) 中央値 %.3f 最大 %.2f，1.05 以下 %d/%d\n\n', ...
        N,median(r5),max(r5),sum(r5<=1.05),numel(r5),median(r4),max(r4),sum(r4<=1.05),numel(r4));
end
save(fullfile(resultDir,'realization_check.mat'),'nodeList','seedList','res');
fprintf('保存: realization_check.mat\n');
