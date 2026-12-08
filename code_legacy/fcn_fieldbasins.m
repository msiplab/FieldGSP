function basinInfo = fcn_fieldbasins(chebCoef,temperature,gridSize,barrierMin)
%FCN_FIELDBASINS 場 U の勾配流による領域分割（窪地の集水域）を求める
%
%   basinInfo = FCN_FIELDBASINS(chebCoef,temperature,gridSize,barrierMin)
%
%   ポテンシャル U のチェビシェフ係数表現のみから，勾配流 dx/dt = -grad U の
%   集水域（basin of attraction）で定義域 [-1,1]^2 を分割する．
%   グラフも点過程も用いない．すなわちこれは「場だけから決まる領域」であり，
%   標本化の設計変数が頂点部分集合ではなく場の領域であることを実装で表す．
%
%   障壁の低い集水域は併合する．窪地 b と隣接窪地の間の鞍点高さを s とすると
%   持続度（persistence）は s - U(窪地底) で与えられ，これが barrierMin 未満の
%   窪地は準安定な状態を成さないため隣へ併合する．すなわち残る領域は
%   「窪地の配置と障壁の高さ」で決まり，理論が要求する幾何そのものになる．
%
%   実装について．Image Processing Toolbox の watershed 関数は用いず，
%   格子上の最急降下ポインタ追跡（8 近傍）で集水域を求め，隣接する集水域の
%   境界で max(U_i,U_j) の最小値を鞍点高さとして自前で計算している．
%   watershed 関数は分水界画素をラベル 0 で返すだけで鞍点高さも併合も
%   提供しないため，本関数の目的（persistence による併合）には合わない．
%   ここで用いる persistence は Edelsbrunner–Letscher–Zomorodian (2002) の
%   0 次パーシステンスであり，画像処理の階層的 watershed における
%   Grimaud (1992) の dynamics，Najman–Schmitt (IEEE TPAMI, 1996) の顕著度と
%   同じ量である．
%
%   入力
%     chebCoef     : チェビシェフ係数行列（fcn_chebcoef2d の出力）
%     temperature  : 温度 T（Gibbs 質量の計算に用いる）
%     gridSize     : 格子分割数（既定 240）
%     barrierMin   : 併合しない障壁高さの下限（既定 2*temperature）
%
%   出力 basinInfo（struct）
%     gridX,gridY  : gridSize×gridSize の格子座標
%     label        : 各格子点が属する集水域の番号
%     minPos       : 各集水域の極小点座標（numBasin×2）
%     minVal       : 各集水域の極小点でのポテンシャル値
%     barrier      : 各集水域の障壁高さ（persistence，最深の窪地は Inf）
%     gibbsMass    : 各集水域の Gibbs 質量（総和1に正規化）
%     areaFrac     : 各集水域の面積比
%     numBasin     : 集水域の個数
%
%   参考: fcn_chebval2d, fcn_terrainpotential, main_sampling_study, main_watershed_check
%
%   原稿（ICASSP 2027, Field GSP）との対応
%     3.6 節 手順(b) 勾配流の集水域 b_1..b_B に分割し，障壁 < T の集水域を併合，K = B
%     4.1 節 (b)     T = 0.07 で B = 5（main_sampling_study は barrierMin = T を渡す）
%     4.3 節         persistence 基準 [Edelsbrunner 2002]（階層的 watershed の dynamics
%                    [Najman–Schmitt 1996]）で B = 5，障壁 0.08–0.60，図 3(a) の境界線
%     4.4 節         gibbsMass = pi(b) が場の規則の配分 pi(b)/(n_b(n_b+1)) と近似式
%                    gamma^2 ≈ (1/K) sum_b pi(b)/n_b に入る（fcn_samplingset "field"）
%
%   persistence を採用する理由（原稿 4.3 節・3.4 節の立場）
%     (1) 場だけで計算できる．PCCA+ やスペクトルギャップは生成作用素（グラフ）を
%         先に要するが，persistence は U の極小点と鞍点のみで決まる．
%     (2) 測る量が準安定性の物理量そのもの．Bovier ら (2004) の脱出時間は
%         exp(Delta U/T) のオーダーで，Delta U（より深い井戸へ抜ける最低の峠 − 底）は
%         極小点の persistence の定義に一致する．閾値 T は既存のモデルパラメータ．
%     (3) 安定性定理（Cohen-Steiner, Edelsbrunner & Harer 2007, Discrete Comput. Geom. 37）：
%         U を delta U だけ一様に動かしても各障壁は delta U 以内でしか動かない．
%         Chebyshev 打ち切り誤差 2.6e-5 に対し，最小障壁 0.082 と T = 0.07 の余裕は 0.012．
%     (4) 相対量（鞍点 − 極小）なので，絶対深さや面積の閾値と異なり基準面に依らない．
%     Najman–Schmitt の dynamics は同じ量だが，離散画像上の数理形態学として定義され，
%     安定性定理も準安定性理論への接続も持たないため，定式化は persistence で行い，
%     dynamics は「同じ量の画像処理での実績」として併記する（原稿 4.3 節）．
%
%   watershed との照合（main_watershed_check，Image Processing Toolbox）
%     imhmin(U,T) → watershed（dynamics を T で切る標準形）と比べると，領域数 5，
%     5→4 に変わる閾値 h = 0.082（本関数の最小障壁と一致），最終分割の画素一致率 97%．
%     残る 3% は河道床（ほぼ平坦）の帰属で，帰属アルゴリズムの違い（本関数は 8 近傍
%     最急降下，watershed は浸水）による．その Gibbs 質量は 7e-4（窪地 2 の質量の 1%）で，
%     field 規則（最深頂点と Gibbs 質量のみ使用）と表 1 には影響しない．
%     併合前の生の分割（26 領域）は 62% しか一致しないが，平坦部の微小極小の帰属は
%     どちらの方法でも任意であり，T で併合すると消える．
%     注意：降下は 8 近傍，鞍点高さは 4 近傍の境界対で計算している（結果には影響しない）．
%
%   引用先の原著との対応
%     Edelsbrunner, Letscher & Zomorodian (2002) Discrete Comput. Geom. 28
%       極小点と鞍点を対にし，高さの差（persistence）で特徴を単純化する枠組み．
%       本関数の persist = saddle - minVal と barrierMin による併合はその 0 次版．
%     Najman & Schmitt (1996) IEEE Trans. Pattern Anal. Mach. Intell. 18 / Grimaud (1992)
%       同じ量を dynamics と呼び，watershed の過分割を階層的に併合する．本関数の
%       流域分割＋併合は「dynamics を閾値 T で切った階層的 watershed」に等しい．
%     Bovier, Eckhoff, Gayrard & Klein (2004) J. Eur. Math. Soc. 6
%       可逆拡散の準安定性：障壁 Delta U の井戸間の遷移時間は exp(Delta U/T) の
%       オーダーで，低次固有値はその逆数．障壁 >= T の井戸だけを準安定と数える
%       閾値の根拠（原稿 4.3 節「the correspondence is classical」）．
%     Deuflhard & Weber (2005) Linear Algebra Appl. 398（PCCA+）
%       準安定状態の個数と 0 近傍の固有値の個数の一致．numBasin = K の根拠．

arguments
    chebCoef double
    temperature (1,1) double {mustBePositive}
    gridSize (1,1) double {mustBePositive,mustBeInteger} = 240
    barrierMin (1,1) double {mustBeNonnegative} = 2*temperature
end

% --- 格子とポテンシャル ---
axisVec = linspace(-1,1,gridSize);
[gridX,gridY] = meshgrid(axisVec,axisVec);
gridU = fcn_chebval2d(chebCoef,gridX,gridY);

% --- 勾配流を格子上で追跡する（各格子点から最急降下）---
%   隣接9点のうち最も低い点へ移る．自分自身が最小なら極小点である．
numGrid = gridSize^2;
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

% --- ポインタ追跡（path compression）で各格子点を極小点へ結びつける ---
rootIdx = nextIdx;
while true
    newRoot = nextIdx(rootIdx);
    if isequal(newRoot,rootIdx), break, end
    rootIdx = newRoot;
end

[uniqueRoot,~,label] = unique(rootIdx);
numRaw = numel(uniqueRoot);
minPos = [gridX(uniqueRoot) gridY(uniqueRoot)];
minVal = gridU(uniqueRoot);

% --- 隣接する集水域の間の鞍点高さ（境界上で max(U_i,U_j) の最小値）---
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

% --- 障壁の低い窪地を隣へ併合する（persistence によるマージ）---
mergeTo = (1:numRaw).';
isAlive = true(numRaw,1);
while sum(isAlive) > 1
    [barrierVal,nbrIdx] = min(saddle,[],2);
    persist = barrierVal - minVal;
    persist(~isAlive) = inf;
    [worst,ib] = min(persist);
    if worst >= barrierMin, break, end
    ja = nbrIdx(ib);                       % 最も低い鞍点でつながる隣の窪地
    mergeTo(mergeTo == ib) = ja;
    isAlive(ib) = false;
    saddle(ja,:) = min(saddle(ja,:),saddle(ib,:));
    saddle(:,ja) = min(saddle(:,ja),saddle(:,ib));
    saddle(ja,ja) = inf;
    saddle(ib,:) = inf; saddle(:,ib) = inf;
end
[aliveIdx,~,newLabel] = unique(mergeTo);
numBasin = numel(aliveIdx);
label = reshape(newLabel(label),gridSize,gridSize);
minPos = minPos(aliveIdx,:);
minVal = minVal(aliveIdx);
barrierVal = min(saddle(aliveIdx,aliveIdx),[],2) - minVal;

% --- Gibbs 質量と面積比 ---
logW = -gridU(:)/temperature;
logW = logW - max(logW);
weight = exp(logW);
gibbsMass = accumarray(label(:),weight,[numBasin 1]);
gibbsMass = gibbsMass/sum(gibbsMass);
areaFrac = accumarray(label(:),1,[numBasin 1])/numel(label);

% --- 深い順に並べ替える（窪地1が最深）---
[minVal,order] = sort(minVal,'ascend');
minPos = minPos(order,:);
barrierVal = barrierVal(order);
gibbsMass = gibbsMass(order);
areaFrac = areaFrac(order);
relabel = zeros(numBasin,1);
relabel(order) = 1:numBasin;
label = relabel(label);

basinInfo = struct('gridX',gridX,'gridY',gridY,'label',label, ...
    'minPos',minPos,'minVal',minVal,'barrier',barrierVal, ...
    'gibbsMass',gibbsMass,'areaFrac',areaFrac,'numBasin',numBasin);

end
