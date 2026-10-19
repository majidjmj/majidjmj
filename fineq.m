function [FinalPFq,FinalPForCalcNeigh,Rmat,APxyData,TargetL,Neighmat] = fineq(xyData,dims)

% ================================================================
% CNNDPEG - Elliptical Natural Neighborhood Clustering
%
% Main idea:
%   1. Find Natural Neighbors
%   2. Find dense/target points
%   3. Select two dense points L1 and L2 such that:
%          L2 is a Natural Neighbor of L1
%   4. Use L1 and L2 as the two foci of an ellipse
%   5. Determine the ellipse size using point M
%   6. Assign points satisfying:
%
%          d(P,L1) + d(P,L2) <= 2*a
%
%      to the same neighborhood/cluster.
%
% Required external functions:
%       UNaNfine.m
%       fineTPs.m
%
% Input:
%       xyData : N x dims data matrix
%       dims   : dimensionality of the data
%
% Output:
%       FinalPFq
%       FinalPForCalcNeigh
%       Rmat
%       APxyData
%       TargetL
%       Neighmat
%
% NOTE:
% The geometric ellipse is defined using the first two dimensions.
% Therefore xyData must contain at least two dimensions.
% ================================================================


%% ===============================================================
%  STEP 0 - Check input
% ================================================================

calculatedNum = size(xyData,1);

if calculatedNum == 0
    FinalPFq = [];
    FinalPForCalcNeigh = {};
    Rmat = {};
    APxyData = [];
    TargetL = [];
    Neighmat = {};
    return;
end

if size(xyData,2) < 2
    error('CNNDPEG Ellipse requires at least two dimensions.');
end


%% ===============================================================
%  STEP 1 - Natural Neighbor Search
% ===============================================================

NaN = UNaNfine(xyData);

% Full pairwise distance matrix
Dist = pdist2(xyData,xyData);


%% ===============================================================
%  STEP 2 - Prepare all point indices
% ===============================================================

indescesData = (1:calculatedNum)';


%% ===============================================================
%  STEP 3 - Find dense / target points
% ===============================================================

% fineTPs returns:
%
% MainfinalList : target/dense points
% NaN           : Natural Neighbor information
% THforL22f     : threshold
%
[MainfinalList,NaN,THforL22f] = fineTPs(xyData);

indecesforL1 = MainfinalList(:);

% Make sure all indices are valid
indecesforL1 = indecesforL1( ...
    indecesforL1 >= 1 & indecesforL1 <= calculatedNum);

% Remove duplicates
indecesforL1 = unique(indecesforL1,'stable');

% Original list of dense/target points
indecesNan = indecesforL1;

Thnew = THforL22f;


%% ===============================================================
%  STEP 4 - Initialize output variables
% ===============================================================

% Final neighborhood for every data point
FinalNeighAmount = cell(1,calculatedNum);

% Elliptical bandwidth
FinalKxSigma = cell(calculatedNum,1);

% Temporary neighborhood containers
NeighAmount = {};
NeighIndeces = {};

NeighAmount1 = [];
NeighIndeces1 = [];

% Rmat:
%
% [a L1 L2 M]
%
% a = semi-major axis of ellipse
% L1 = first focus
% L2 = second focus
% M  = point used for ellipse construction
%
Rmat = {};

rindex = 1;
neighindex = 1;

Neighmat = {};

TargetL = [];
il = 1;

RemainIndes = [];


%% ===============================================================
%  STEP 5 - Main CNNDPEG loop
% ===============================================================

while ~isempty(indecesforL1)

    % ------------------------------------------------------------
    % Select first dense point
    % ------------------------------------------------------------

    L1 = indecesforL1(1);

    % Natural neighbors of L1
    NaturalL1 = NaN{1,L1};

    NaturalL1 = NaturalL1(:);

    % Remove invalid indices
    NaturalL1 = NaturalL1( ...
        NaturalL1 >= 1 & NaturalL1 <= calculatedNum);

    % ------------------------------------------------------------
    % If L1 has no Natural Neighbor
    % ------------------------------------------------------------

    if isempty(NaturalL1)

        M = L1;
        L2 = L1;

        FinalKxSigma{L1,1} = eps;

        FinalNeighAmount{1,L1} = xyData(L1,:);

        Neighmat{1,neighindex} = L1;
        neighindex = neighindex + 1;

        Rmat{rindex,1} = [0,L1,L2,M];
        rindex = rindex + 1;

        indecesforL1(indecesforL1 == L1) = [];

        continue;

    end


    %% ============================================================
    % STEP 6 - Select L2
    %
    % IMPORTANT:
    %
    % L2 must satisfy:
    %
    %       L2 is Dense
    %       AND
    %       L2 is Natural Neighbor of L1
    %
    % This is the main difference from the original Apollonius
    % implementation.
    % =============================================================

    CandidateL2 = intersect( ...
        indecesforL1, ...
        NaturalL1, ...
        'stable');


    % Remove L1 itself
    CandidateL2(CandidateL2 == L1) = [];


    %% ------------------------------------------------------------
    % If there is no dense Natural Neighbor
    % ------------------------------------------------------------

    if isempty(CandidateL2)

        M = L1;
        L2 = L1;

        FinalKxSigma{L1,1} = eps;

        FinalNeighAmount{1,L1} = xyData(L1,:);

        Neighmat{1,neighindex} = L1;
        neighindex = neighindex + 1;

        Rmat{rindex,1} = [0,L1,L2,M];
        rindex = rindex + 1;

        indecesforL1(indecesforL1 == L1) = [];

        continue;

    end


    %% ============================================================
    % STEP 7 - Select the nearest dense Natural Neighbor L2
    % =============================================================

    CandidateDistances = Dist(L1,CandidateL2);

    [~,idxL2] = min(CandidateDistances);

    L2 = CandidateL2(idxL2);


    % Distance between the two foci
    FocalDistance = Dist(L1,L2);


    %% ============================================================
    % STEP 8 - Select M
    %
    % M is used to determine the size of the ellipse.
    %
    % We select M from the Natural Neighbors of L1/L2.
    %
    % M should not be L1 or L2.
    % =============================================================

    NaturalL2 = NaN{1,L2};
    NaturalL2 = NaturalL2(:);

    NaturalL2 = NaturalL2( ...
        NaturalL2 >= 1 & NaturalL2 <= calculatedNum);


    % Union of Natural Neighbors of L1 and L2
    CandidateM = unique( ...
        [NaturalL1;NaturalL2], ...
        'stable');


    % Remove the two foci
    CandidateM(CandidateM == L1) = [];
    CandidateM(CandidateM == L2) = [];


    %% ------------------------------------------------------------
    % If no M exists
    % ------------------------------------------------------------

    if isempty(CandidateM)

        % Use midpoint-related construction.
        % In this case a slightly expanded ellipse is used.

        M = [];

        c = FocalDistance/2;

        a = c + eps;

        b = sqrt(max(a^2-c^2,eps));

    else

        %% ========================================================
        % STEP 9 - Select M
        %
        % We choose the Natural Neighbor that has the largest
        % sum of distances to the two foci.
        %
        % This gives an ellipse that covers the local Natural
        % Neighborhood around L1 and L2.
        % ========================================================

        SumDistance = zeros(length(CandidateM),1);

        for mIndex = 1:length(CandidateM)

            currentM = CandidateM(mIndex);

            SumDistance(mIndex) = ...
                Dist(L1,currentM) + ...
                Dist(currentM,L2);

        end


        [~,idxM] = max(SumDistance);

        M = CandidateM(idxM);


        %% ========================================================
        % STEP 10 - Calculate ellipse parameters
        %
        % For an ellipse:
        %
        %   d(L1,M) + d(M,L2) = 2a
        %
        % Therefore:
        %
        %   a = (d(L1,M)+d(M,L2))/2
        %
        % and:
        %
        %   c = d(L1,L2)/2
        %
        %   b = sqrt(a^2-c^2)
        % ========================================================

        dL1M = Dist(L1,M);
        dML2 = Dist(M,L2);

        a = (dL1M + dML2)/2;

        c = FocalDistance/2;


        % Numerical protection
        if a < c
            a = c + eps;
        end

        b = sqrt(max(a^2-c^2,eps));

    end


    %% ============================================================
    % STEP 11 - Ellipse center
    % =============================================================

    P1 = xyData(L1,1:2);
    P2 = xyData(L2,1:2);

    Cx = (P1(1) + P2(1))/2;
    Cy = (P1(2) + P2(2))/2;

    C = [Cx,Cy];


    %% ============================================================
    % STEP 12 - Ellipse orientation
    % =============================================================

    theta = atan2( ...
        P2(2)-P1(2), ...
        P2(1)-P1(1));


    %% ============================================================
    % STEP 13 - Generate ellipse coordinates
    %
    % This is only for visualization.
    % The actual membership test is performed using the
    % two-focus ellipse equation.
    % =============================================================

    t = linspace(0,2*pi,200);

    Xe = a*cos(t);
    Ye = b*sin(t);

    % Rotate ellipse
    Xrot = Xe*cos(theta) - Ye*sin(theta);
    Yrot = Xe*sin(theta) + Ye*cos(theta);

    % Translate ellipse
    X = Xrot + Cx;
    Y = Yrot + Cy;


    %% ============================================================
    % STEP 14 - Find points inside the ellipse
    %
    % Ellipse membership criterion:
    %
    %       d(P,L1) + d(P,L2) <= 2a
    %
    % =============================================================

    NeighAmount = {};
    NeighIndeces = {};

    for pIndex = 1:length(indescesData)

        pointIndex = indescesData(pIndex);


        % Do not include L1 and L2 twice
        if pointIndex == L1 || pointIndex == L2
            continue;
        end


        % --------------------------------------------------------
        % Distance from P to first focus
        % --------------------------------------------------------

        d1 = Dist(pointIndex,L1);


        % --------------------------------------------------------
        % Distance from P to second focus
        % --------------------------------------------------------

        d2 = Dist(pointIndex,L2);


        % --------------------------------------------------------
        % Ellipse condition
        % --------------------------------------------------------

        EllipseValue = d1 + d2;


        if EllipseValue <= (2*a + eps)

            NeighAmount{end+1,1} = xyData(pointIndex,:);
            NeighIndeces{end+1,1} = pointIndex;

        end

    end


    %% ============================================================
    % STEP 15 - Add L1 and L2 to the neighborhood
    % =============================================================

    if isempty(NeighIndeces)

        % Only the two dense focal points
        NeighIndeces1 = [L1;L2];

        NeighAmount1 = [
            xyData(L1,:);
            xyData(L2,:)
        ];

    else

        NeighIndeces1 = zeros(length(NeighIndeces),1);

        for n = 1:length(NeighIndeces)
            NeighIndeces1(n) = NeighIndeces{n};
        end

        NeighAmount1 = zeros(length(NeighAmount),size(xyData,2));

        for n = 1:length(NeighAmount)
            NeighAmount1(n,:) = NeighAmount{n};
        end

        % Add L1 and L2
        NeighIndeces1 = [L1;L2;NeighIndeces1];

        NeighAmount1 = [
            xyData(L1,:);
            xyData(L2,:);
            NeighAmount1
        ];

    end


    %% ============================================================
    % STEP 16 - Remove duplicate indices
    % =============================================================

    [NeighIndeces1,uniqueIdx] = unique( ...
        NeighIndeces1, ...
        'stable');

    NeighAmount1 = NeighAmount1(uniqueIdx,:);


    %% ============================================================
    % STEP 17 - Check whether ellipse contains useful points
    % =============================================================

    if length(NeighIndeces1) <= 1

        % No meaningful cluster
        FinalKxSigma{L1,1} = eps;

        FinalNeighAmount{1,L1} = xyData(L1,:);

        Neighmat{1,neighindex} = L1;
        neighindex = neighindex + 1;

        Rmat{rindex,1} = [0,L1,L2,M];
        rindex = rindex + 1;

        indecesforL1(indecesforL1 == L1) = [];

        continue;

    end


    %% ============================================================
    % STEP 18 - Store ellipse information
    % =============================================================

    Rmat{rindex,1} = [a,L1,L2,M];
    rindex = rindex + 1;


    %% ============================================================
    % STEP 19 - Store L1 as target point
    % =============================================================

    TargetL(il,1) = L1;
    il = il + 1;


    %% ============================================================
    % STEP 20 - Construct final neighborhood
    % =============================================================

    FinalNeighAmount{1,L1} = NeighAmount1;


    % Assign the same neighborhood to all points in this ellipse
    for n = 1:length(NeighIndeces1)

        currentIndex = NeighIndeces1(n);

        FinalNeighAmount{1,currentIndex} = NeighAmount1;

    end


    %% ============================================================
    % STEP 21 - Store neighborhood indices
    % =============================================================

    Neighmat{1,neighindex} = NeighIndeces1;
    neighindex = neighindex + 1;


    %% ============================================================
    % STEP 22 - Elliptical bandwidth
    %
    % Instead of the Apollonius radius rr, we use a.
    %
    % a = semi-major axis of ellipse
    %
    % This is used later for q = 1/sigma.
    % =============================================================

    for n = 1:length(NeighIndeces1)

        currentIndex = NeighIndeces1(n);

        FinalKxSigma{currentIndex,1} = max(a,eps);

    end


    %% ============================================================
    % STEP 23 - Remove clustered points from remaining data
    % =============================================================

    for n = 1:length(NeighIndeces1)

        currentIndex = NeighIndeces1(n);

        indescesData(indescesData == currentIndex) = [];

        indecesforL1(indecesforL1 == currentIndex) = [];

    end


    %% ============================================================
    % STEP 24 - Remove clustered points from Natural Neighbor
    % lists
    % =============================================================

    for point = 1:calculatedNum

        if isempty(NaN{1,point})
            continue;
        end

        NaN1 = NaN{1,point};

        for n = 1:length(NeighIndeces1)

            currentIndex = NeighIndeces1(n);

            NaN1(NaN1 == currentIndex) = [];

        end

        NaN{1,point} = NaN1(:);

    end


    %% ============================================================
    % STEP 25 - Clear temporary variables
    % =============================================================

    NeighAmount = {};
    NeighIndeces = {};

    NeighAmount1 = [];
    NeighIndeces1 = [];

    L1 = [];
    L2 = [];
    M = [];

    Cx = [];
    Cy = [];

    C = [];

    X = [];
    Y = [];

    a = [];
    b = [];

end


%% ===============================================================
% STEP 26 - Find remaining/unassigned points
% ===============================================================

RemainIndes = [];

for point = 1:calculatedNum

    if isempty(FinalKxSigma{point,1})

        RemainIndes(end+1,1) = point;

    end

end


%% ===============================================================
% STEP 27 - Assign remaining points to nearest target cluster
% ===============================================================

Rsize = length(RemainIndes);

CTarget = length(TargetL);


if Rsize >= 1 && CTarget >= 1

    DRemainIndes = zeros(Rsize,CTarget);

    for i = 1:Rsize

        for j = 1:CTarget

            DRemainIndes(i,j) = ...
                Dist(RemainIndes(i),TargetL(j));

        end

    end


    % Find nearest target
    [~,minIndes] = min(DRemainIndes,[],2);


    %% ------------------------------------------------------------
    % Assign bandwidth
    % ------------------------------------------------------------

    for n = 1:Rsize

        nearestTarget = TargetL(minIndes(n));

        FinalKxSigma{RemainIndes(n),1} = ...
            max(FinalKxSigma{nearestTarget,1},eps);

    end


    %% ------------------------------------------------------------
    % Assign neighborhood
    % ------------------------------------------------------------

    for n = 1:Rsize

        nearestTarget = TargetL(minIndes(n));

        FinalNeighAmount{1,RemainIndes(n)} = ...
            FinalNeighAmount{1,nearestTarget};

    end

end


%% ===============================================================
% STEP 28 - Safety: assign bandwidth to any still-unassigned point
% ===============================================================

for point = 1:calculatedNum

    if isempty(FinalKxSigma{point,1})

        FinalKxSigma{point,1} = eps;

    end

end


%% ===============================================================
% STEP 29 - Calculate q
%
% q = 1 / elliptical bandwidth
% ===============================================================

q = zeros(calculatedNum,1);

for point = 1:calculatedNum

    sigmaValue = FinalKxSigma{point,1};

    if isempty(sigmaValue) || sigmaValue <= 0
        sigmaValue = eps;
    end

    q(point,1) = 1/sigmaValue;

end


%% ===============================================================
% STEP 30 - Prepare FinalPForCalcNeigh
% ===============================================================

CTarget = length(TargetL);

FinalPForCalcNeigh = cell(1,CTarget);

for FP = 1:CTarget

    currentTarget = TargetL(FP);

    if isempty(FinalNeighAmount{1,currentTarget})

        FinalPForCalcNeigh{1,FP} = ...
            xyData(currentTarget,:);

    else

        FinalPForCalcNeigh{1,FP} = ...
            FinalNeighAmount{1,currentTarget};

    end

end


%% ===============================================================
% STEP 31 - Prepare FinalPFq
% ===============================================================

FinalPFq = zeros(CTarget,1);

for FP = 1:CTarget

    currentTarget = TargetL(FP);

    FinalPFq(FP,1) = q(currentTarget);

end


%% ===============================================================
% STEP 32 - Prepare APxyData
% ===============================================================

APxyData = zeros(CTarget,dims);

for FP = 1:CTarget

    currentTarget = TargetL(FP);

    APxyData(FP,:) = xyData(currentTarget,:);

end


%% ===============================================================
% END OF CNNDPEG ELLIPTICAL FUNCTION
% ===============================================================

end