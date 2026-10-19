function [MainfinalList, NaN, THforL22f, Ellipses] = fineTPs_CNNDPEG(xyData)

% ================================================================
% fineTPs_CNNDPEG
%
% CNNDPEG:
% Natural Neighbor + Density Points + Elliptical Geometry
%
% Input:
%   xyData : n x 2 data matrix
%
% Output:
%   MainfinalList : selected high-density target points
%   NaN           : Natural Neighbor lists
%   THforL22f     : threshold
%   Ellipses      : information of constructed ellipses
%
% Ellipse definition:
%   Two selected dense points are considered as the two foci.
%
% ================================================================

%% ---------------------------------------------------------------
% 1. Initial calculations
% ---------------------------------------------------------------

dat = xyData;
[n,nCol] = size(dat);

if nCol ~= 2
    error('CNNDPEG ellipse implementation requires 2-D data.');
end

Dist = pdist2(dat,dat);

% Natural Neighbors
nan = UNaNfine(dat);
NaN = nan;

found = cell(1,n);

%% ---------------------------------------------------------------
% 2. Number of Natural Neighbors
% ---------------------------------------------------------------

CountNaNeigh = zeros(n,1);

for point = 1:n
    CountNaNeigh(point,1) = numel(nan{point});
end

[MountNanbase, indecesNanbase] = ...
    sort(CountNaNeigh,'descend');

TTH     = sum(MountNanbase)/n;
TTHmin  = min(MountNanbase);
TTHmax  = max(MountNanbase);
stdTTH  = std(MountNanbase);

%% ---------------------------------------------------------------
% 3. Find dense points using Natural Neighbor information
% ---------------------------------------------------------------

for i = 1:n

    tmp = numel(nan{i});

    if tmp > TTH
        found{i} = nan{i};
    end

end

%% ---------------------------------------------------------------
% 4. Remove overlapping Natural Neighbor groups
% ---------------------------------------------------------------

for i = 1:(n-1)

    for j = (i+1):n

        if ~isempty(found{i})

            C = intersect(found{i},found{j},'stable');

            if ~isempty(C)

                tmp_i = numel(found{i});
                tmp_j = numel(found{j});

                if tmp_i >= tmp_j
                    found{j} = [];
                else
                    found{i} = [];
                end

            end
        end
    end
end

foundIndex = find(~cellfun(@isempty,found));

%% ---------------------------------------------------------------
% 5. Density and score calculation
% ---------------------------------------------------------------

rho   = zeros(1,n);
del   = zeros(1,n);
score = zeros(1,n);

nf = numel(foundIndex);

indices = zeros(1,nf);
r2      = zeros(1,nf);
s2      = zeros(1,nf);
delta   = zeros(1,nf);

FoundedMin  = zeros(nf,1);
FoundedMax  = zeros(nf,1);

FoundedMin1 = cell(nf,1);
FoundedMax1 = cell(nf,1);

for i = 1:nf

    index = foundIndex(i);

    tmpFound = found{index};

    tmpDist = Dist(index,tmpFound(:));

    tmpSum = sum(tmpDist(:));

    k = numel(tmpFound);

    if k == 0
        continue;
    end

    del(index) = k;
    delta(i)   = k;

    % Local density
    rho(index) = exp(-(tmpSum/k));

    r2(i) = rho(index);

    % Density score
    score(index) = rho(index)*k;

    s2(i) = score(index);

    indices(i) = index;

    Forfind = Dist(index,foundIndex(:));
    Forfind(Forfind == 0) = [];

    if ~isempty(Forfind)

        FoundedMin(i,1) = min(Forfind);
        FoundedMax(i,1) = max(Forfind);

        FoundedMin1{i,1} = ...
            [min(Forfind),index];

        FoundedMax1{i,1} = ...
            [max(Forfind),index];

    end

end

%% ---------------------------------------------------------------
% 6. Threshold for ellipse construction
% ---------------------------------------------------------------

if isempty(FoundedMin)
    THforL2 = 0;
else

    FinalMaxMin = max(FoundedMin);
    FinalMinMax = min(FoundedMax);

    THforL2 = ...
        (FinalMaxMin + FinalMinMax)/2;

end

%% ---------------------------------------------------------------
% 7. Sort dense points according to score
% ---------------------------------------------------------------

[ScoreMount,ScoreIndes] = ...
    sort(score,'descend');

indecesforL = ScoreIndes;

indecesNan = indecesforL';

indecesforL1 = indecesNan;

Countindese = numel(indices);

Finalindecesl1 = zeros(Countindese,1);

for i = 1:Countindese
    Finalindecesl1(i,1) = indecesforL1(i);
end

%% ===============================================================
% 8. CNNDPEG ELLIPTICAL GEOMETRY
% ===============================================================
%
% Instead of Apollonius circle:
%
%      Circle center + radius
%
% we construct:
%
%      Ellipse + two dense foci
%
% ===============================================================

CountCTPs = size(Finalindecesl1,1);

if CountCTPs == 0

    MainfinalList = [];
    THforL22f = 0;
    Ellipses = [];

    return;

end

%% ---------------------------------------------------------------
% 9. Create candidate pairs
% ---------------------------------------------------------------

PairCount = 0;

EllipseID = 0;

Ellipses = struct( ...
    'Focus1',{}, ...
    'Focus2',{}, ...
    'Center',{}, ...
    'a',{}, ...
    'b',{}, ...
    'c',{}, ...
    'Eccentricity',{}, ...
    'Orientation',{}, ...
    'FociDistance',{}, ...
    'Points',{});

CandidatePairs = [];

%% ---------------------------------------------------------------
% 10. Construct ellipse between dense points
% ---------------------------------------------------------------

for i = 1:(CountCTPs-1)

    PiIndex = Finalindecesl1(i);

    Pi = dat(PiIndex,:);

    for j = (i+1):CountCTPs

        PjIndex = Finalindecesl1(j);

        Pj = dat(PjIndex,:);

        %% Distance between two dense points

        focalDistance = norm(Pi-Pj);

        if focalDistance == 0
            continue;
        end

        %% -------------------------------------------------------
        % Common Natural Neighbor
        % --------------------------------------------------------

        Ni = nan{PiIndex};
        Nj = nan{PjIndex};

        commonNN = intersect(Ni,Nj,'stable');

        if isempty(commonNN)
            continue;
        end

        %% -------------------------------------------------------
        % Ellipse center
        % --------------------------------------------------------

        Center = (Pi + Pj)/2;

        %% -------------------------------------------------------
        % Semi-major axis
        %
        % The major axis must be greater than half of the
        % focal distance:
        %
        %               a > c
        % --------------------------------------------------------

        c = focalDistance/2;

        % Distances from foci to common natural neighbors
        commonDist1 = Dist(PiIndex,commonNN);
        commonDist2 = Dist(PjIndex,commonNN);

        SumDist = commonDist1 + commonDist2;

        if isempty(SumDist)
            continue;
        end

        % Estimate a from common-neighbor geometry
        a = max(SumDist)/2;

        %% -------------------------------------------------------
        % Guarantee valid ellipse
        % --------------------------------------------------------

        if a <= c

            % Minimum valid value
            a = c + eps(max(c,1));

        end

        %% -------------------------------------------------------
        % Semi-minor axis
        % --------------------------------------------------------

        b = sqrt(max(a^2-c^2,0));

        %% -------------------------------------------------------
        % Eccentricity
        % --------------------------------------------------------

        eccentricity = c/a;

        %% -------------------------------------------------------
        % Orientation
        % --------------------------------------------------------

        orientation = atan2(Pj(2)-Pi(2), ...
                           Pj(1)-Pi(1));

        %% -------------------------------------------------------
        % Store candidate pair
        % --------------------------------------------------------

        PairCount = PairCount + 1;

        CandidatePairs(PairCount,:) = ...
            [PiIndex PjIndex];

        %% -------------------------------------------------------
        % Generate ellipse boundary
        % --------------------------------------------------------

        theta = linspace(0,2*pi,200);

        xEllipse = ...
            a*cos(theta);

        yEllipse = ...
            b*sin(theta);

        % Rotation matrix

        R = [cos(orientation) -sin(orientation);
             sin(orientation)  cos(orientation)];

        rotatedEllipse = ...
            R*[xEllipse;yEllipse];

        ellipseX = ...
            rotatedEllipse(1,:) + Center(1);

        ellipseY = ...
            rotatedEllipse(2,:) + Center(2);

        ellipsePoints = ...
            [ellipseX' ellipseY'];

        %% -------------------------------------------------------
        % Store ellipse information
        % --------------------------------------------------------

        EllipseID = EllipseID + 1;

        Ellipses(EllipseID).Focus1 = PiIndex;

        Ellipses(EllipseID).Focus2 = PjIndex;

        Ellipses(EllipseID).Center = Center;

        Ellipses(EllipseID).a = a;

        Ellipses(EllipseID).b = b;

        Ellipses(EllipseID).c = c;

        Ellipses(EllipseID).Eccentricity = eccentricity;

        Ellipses(EllipseID).Orientation = orientation;

        Ellipses(EllipseID).FociDistance = focalDistance;

        Ellipses(EllipseID).Points = ellipsePoints;

    end
end

%% ===============================================================
% 11. Select final target points
% ===============================================================

FoundedTPs = [];

CoTP = 1;

NewCTPs = Finalindecesl1;

while ~isempty(NewCTPs)

    %% -----------------------------------------------------------
    % Select highest-score remaining point
    % -----------------------------------------------------------

    TPtarget = NewCTPs(1);

    FoundedTPs(CoTP,1) = TPtarget;

    CoTP = CoTP + 1;

    %% Remove selected point

    NewCTPs(NewCTPs == TPtarget) = [];

    if isempty(NewCTPs)
        break;
    end

    %% -----------------------------------------------------------
    % Find ellipses associated with selected TP
    % -----------------------------------------------------------

    relatedEllipses = [];

    if ~isempty(Ellipses)

        for eID = 1:length(Ellipses)

            f1 = Ellipses(eID).Focus1;
            f2 = Ellipses(eID).Focus2;

            if f1 == TPtarget || f2 == TPtarget

                relatedEllipses(end+1) = eID;

            end

        end

    end

    %% -----------------------------------------------------------
    % Remove points located inside selected ellipse
    % -----------------------------------------------------------

    if ~isempty(relatedEllipses)

        for e = 1:length(relatedEllipses)

            eID = relatedEllipses(e);

            E = Ellipses(eID);

            Focus1 = dat(E.Focus1,:);
            Focus2 = dat(E.Focus2,:);

            a = E.a;

            RemainingPoints = NewCTPs;

            for q = 1:length(RemainingPoints)

                pointIndex = RemainingPoints(q);

                X = dat(pointIndex,:);

                %% Distance to two foci

                d1 = norm(X-Focus1);

                d2 = norm(X-Focus2);

                %% Ellipse membership condition
                %
                %       d1 + d2 <= 2a
                %

                if (d1+d2) <= (2*a)

                    NewCTPs( ...
                        NewCTPs == pointIndex) = [];

                end

            end

        end

    end

end

%% ===============================================================
% 12. Final list
% ===============================================================

FoundedList = FoundedTPs;

if isempty(FoundedList)

    MainfinalList = [];
    THforL22f = 0;

    return;

end

%% ---------------------------------------------------------------
% Sort final target points based on distance from first target
% ---------------------------------------------------------------

L1 = FoundedList(1);

CountFoundedList = length(FoundedList);

DisL1fromOther = zeros(1,CountFoundedList);

DisL1fromOther1 = cell(1,CountFoundedList);

for i = 1:CountFoundedList

    d = Dist(L1,FoundedList(i));

    DisL1fromOther(i) = d;

    DisL1fromOther1{i} = ...
        [d FoundedList(i)];

end

DisL1fromOther = unique(DisL1fromOther);

DisL1 = sort(DisL1fromOther);

CountDisL1 = length(DisL1);

NL1Sorted = zeros(1,CountDisL1);

for cc = 1:CountDisL1

    for ccc = 1:CountFoundedList

        CComp = DisL1fromOther1{ccc};

        if DisL1(cc) == CComp(1)

            NL1Sorted(cc) = CComp(2);

            break;

        end

    end

end

MainfinalList = NL1Sorted';

%% ===============================================================
% 13. Final threshold
% ===============================================================

CMainfinalList = length(MainfinalList);

if CMainfinalList <= 1

    THforL22f = 0;

else

    FoundedMax2 = zeros(CMainfinalList,1);

    for i = 1:CMainfinalList

        index1 = MainfinalList(i);

        Forfindnew = ...
            Dist(index1,MainfinalList);

        Forfindnew(Forfindnew == 0) = [];

        if ~isempty(Forfindnew)

            FoundedMax2(i) = max(Forfindnew);

        end

    end

    FinalMaxMax2 = max(FoundedMax2);

    THforL22f = FinalMaxMax2/2;

end

%% ================================================================
% END OF CNNDPEG
% ================================================================

end