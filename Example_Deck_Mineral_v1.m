%% EBSD Mineral Analysis Workflow (MTEX)
% This script walks through a standard EBSD analysis of a pattern-matched
% mineral map: load the data, build grains, map the phases, quantify phase
% fractions, calculate textures, and examine grain boundary misorientations.
%
% How to use: edit the settings in the "User settings" section, then step
% through the script with "Run and Advance". Each section is self-contained
% and builds on the variables created before it.
%
% Sections
%   1. Set up MTEX
%   2. User settings
%   3. Load the EBSD data
%   4. Plotting preferences
%   5. Calculate grains
%   6. Classify boundaries
%   7. Plot phase map with boundaries
%   8. Phase area fractions (table)
%   9. Phase area fractions (bar chart)
%  10. List the indexed phases
%  11. Grain-area-weighted ODFs
%  12. Pole figures of the ODFs
%  13. Texture strength
%  14. Misorientation axis and angle distributions
%
%  Uses Mineral Data Collected by Olivia Rolfe (UBC-O)
%  Data collected on the UBC-V, AMBER-X equipped with Oxford Instruments
%  Software
%
%  Analysis deck
%  Ben Britton (2026)
%
%  Department of Materials Engineering, University of British Columbia
%
%  W: expmicromech.com
%  W: emlab.mtrl.ubc.ca
%  E: ben.britton@ubc.ca
%
%
%  Code can be adapted for your own use for other data sets
%
%  Use at your own risk, etc. etc.

%% 1. Set up MTEX
% Goal: clear the workspace, then start MTEX if it is not already running.
clear; home; close all;

mtex_location = 'C:\Users\benja\OneDrive\Documents\MATLAB\mtex-7.2.0';   % <-- update this

try
    EBSD;                                        % works only if MTEX is already loaded
catch
    run(fullfile(mtex_location, 'startup.m'));
end

%% 2. User settings
% Goal: keep every setting you might want to change in one place.

% --- File to load ---
file1_folder = 'C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data';   % <-- update this
file1_name   = 'UBCO_Mineral_Example';   % file name without the .h5oina extension
warningOn    = 0;                                % 1 = show loader warnings

% --- Map plotting ---
mb_length    = 10;      % scale bar length (um)

% --- Grains ---
grain_angle  = 10;       % misorientation threshold that defines a grain boundary (degrees)
smooth_iter  = 5;        % boundary smoothing iterations (plotting only)

% --- Texture (ODF) ---
odf_halfwidth = 5*degree;  % ODF kernel halfwidth; report this with your results
min_grain_pts = 3;         % ignore grains with fewer map points than this
use_interior  = false;     % true = exclude grains that touch the map edge

% --- Misorientation angle histograms ---
bin_deg = 5;             % histogram bin width (degrees)

%% 3. Load the EBSD data
% Goal: read the .h5oina file and convert it to a regular grid.
% load_OI_h5oina is a custom loader from the workshop, not part of MTEX,
% so it must be on the MATLAB path.

[ebsd_original, dataset_header, ebsd_patternmatched] = ...
    load_OI_h5oina(file1_name, file1_folder, warningOn);

ebsd = ebsd_patternmatched;    % falls back to the original data if not pattern-matched
ebsd = ebsd.gridify;           % place the points on a regular grid

ebsd                           % display a summary of the data set

%% 4. Plotting preferences
% Goal: set the map orientation and font size. Check these for your instrument.
% These values are consistent for the UBC-V, AMBER X/OI System
setMTEXpref('xAxisDirection', 'east');
setMTEXpref('zAxisDirection', 'outofPlane');
setMTEXpref('FontSize', 12)

%% 5. Calculate grains
% Goal: group neighbouring points into grains. A new grain starts wherever
% the misorientation between neighbours exceeds grain_angle.
% Only indexed points are used, so non-indexed points do not form grains.
% Note: the second output replaces 'ebsd' with the indexed-only data that
% carries each point's grain ID.

[grains, ebsd] = calcGrains(ebsd('indexed'), 'angle', grain_angle*degree);

% Smoothed copy of the grains, for plotting only. Smoothing moves boundary
% vertices, so use the unsmoothed 'grains' for measurements.
grains_smooth = smoothBoundary(grains, smooth_iter);

fprintf('Total Number of grains = %d\n', numel(grains))

%% 10. List the indexed phases
% Goal: build the list of phase names used by all the per-phase sections below.

phaseNames = ebsd.mineralList(unique(ebsd.phaseId(ebsd.isIndexed)));
phaseNames = phaseNames(~strcmp(phaseNames, 'notIndexed'));

disp('This data set contains the following phases:')
disp(phaseNames)

%% Now calculate the GROD - Grain Rotation Orientation Deviation
%
% This metric calculates the orientation deviation from the average grain
% orientation - it has a longer range description about the lattice
% curvature than the KAM (which considers only local neighbors/high
% spatial frequencies)


grod       = calcGROD(ebsd, grains);       % rotation from grain mean to each point
grod_angle = grod.angle ./ degree;         % degrees

grod_max = 10;                             % colour limit (degrees); adjust to your data

figure;
plot(ebsd, grod_angle, 'micronbar', 'off');
mtexColorMap parula
mtexColorbar('title', 'GROD (°)')
setColorRange([0 grod_max])
hold on
plot(grains.boundary, 'linewidth', 0.5, 'lineColor', 'k');
hold off
title('Grain reference orientation deviation (GROD)')

% Summary per phase: mean and 95th percentile GROD
for k = 1:numel(phaseNames)
    sel = ebsd.mineralList(ebsd.phaseId) == string(phaseNames{k});
    fprintf('%s: mean GROD = %.2f°, 95th percentile = %.2f°\n', ...
        phaseNames{k}, mean(grod_angle(sel)), prctile(grod_angle(sel), 95));
end

% Distribution of GROD for each phase (grouped bars, one bar per phase in each bin)
edges   = 0:0.5:grod_max;
centres = edges(1:end-1) + diff(edges)/2;
nPh     = numel(phaseNames);

freq = zeros(numel(centres), nPh);
for k = 1:nPh
    sel = ebsd.mineralList(ebsd.phaseId) == string(phaseNames{k});
    freq(:,k) = histcounts(grod_angle(sel), edges, 'Normalization', 'probability')';
end

figure;
hb = bar(centres, 100*freq, 'grouped', 'EdgeColor', 'k');
for k = 1:nPh
    hb(k).FaceColor  = ebsd.CSList(find(strcmp(ebsd.mineralList, phaseNames{k}), 1)).color;
    hb(k).DisplayName = phaseNames{k};
end
xlabel('GROD (°)'); ylabel('Fraction of points (%)')
legend('show'); grid on; box on
title('GROD distribution by phase')

%% 16. KAM: kernel average misorientation
% Goal: map the local misorientation between each point and its neighbours.
% It highlights low-angle boundaries and local strain, and does not need
% grains. Misorientations above the threshold are ignored, so real grain
% boundaries do not count as strain.

kam_order     = 1;          % 1 = nearest neighbours, 2 = next ring, and so on
kam_threshold = 5;          % ignore misorientations above this angle (degrees)
kam_max       = 2;          % colour limit (degrees)

ebsdG = ebsd.gridify;       % KAM needs a regular grid
kam   = ebsdG.KAM('threshold', kam_threshold*degree, 'order', kam_order);
kam_deg = kam ./ degree;

figure;
plot(ebsdG, kam_deg, 'micronbar', 'off');
mtexColorMap parula
mtexColorbar('title', 'KAM (°)')
setColorRange([0 kam_max])
hold on
plot(grains.boundary, 'linewidth', 0.5, 'lineColor', 'k');
hold off
title(sprintf('KAM (order %d, threshold %g°)', kam_order, kam_threshold))


edges   = 0:0.1:kam_threshold;
centres = edges(1:end-1) + diff(edges)/2;
nPh     = numel(phaseNames);

freq = zeros(numel(centres), nPh);
for k = 1:nPh
    sel = ebsdG.mineralList(ebsdG.phaseId) == string(phaseNames{k});
    freq(:,k) = histcounts(kam_deg(sel), edges, 'Normalization', 'probability')';
end

figure;
hb = bar(centres, 100*freq, 'grouped', 'EdgeColor', 'k');
for k = 1:nPh
    hb(k).FaceColor   = ebsdG.CSList(find(strcmp(ebsdG.mineralList, phaseNames{k}), 1)).color;
    hb(k).DisplayName = phaseNames{k};
end
xlabel('KAM (°)'); ylabel('Fraction of points (%)')
legend('show'); grid on; box on
title('KAM distribution by phase')

%% 6. Classify boundaries
% Goal: split the boundary segments into two types:
%   - phase boundaries: the two sides are different phases
%   - grain boundaries: the two sides are the same phase, different grains

gB = grains_smooth.boundary;       % all boundary segments
pid = gB.phaseId;                  % phase ID on each side of every segment

isIndexedBoth = all(pid > 0, 2);                 % both sides indexed
isPhaseB      = isIndexedBoth & pid(:,1) ~= pid(:,2);

gB_phase = gB(isPhaseB);                         % phase boundaries
gB_grain = gB(isIndexedBoth & ~isPhaseB);        % same-phase grain boundaries

fprintf('Boundary segments: %d (phase: %d, same-phase grain: %d)\n', ...
    numel(gB), numel(gB_phase), numel(gB_grain))

%% 7. Plot phase map with boundaries
% Goal: show the phase map and overlay the boundaries.
%   Black = grain boundaries, white = phase boundaries.

figure;
plot(ebsd('indexed'), 'micronbar', 'off');          % phase map
hold on
plot(gB_grain, 'linewidth', 0.5, 'lineColor', 'k');
plot(gB_phase, 'linewidth', 1.5, 'lineColor', 'w');
hold off

% Add a scale bar
mP = getappdata(gca, 'mapPlot');
scaleBar(mP, 'um', 'Length', mb_length, 'SBBackgroundColor', 'k', ...
    'SBLineColor', 'w', 'SBBackgroundAlpha', 0.6, 'Location', 'sw', 'refFrame', 'off');

lgd = legend; lgd.Location = 'southeast';
title(sprintf('Phase map with grain boundaries (>%g°)', grain_angle))

%% 8. Phase area fractions (table)
% Goal: calculate how much of the map each phase covers, using both the
% number of map points and the summed grain areas.

mList = ebsd.mineralList;        % index = phase ID
pIDs  = unique(ebsd.phaseId);    % phases present in the map

% Area of one map point (um^2), from the grid spacing
try
    ebsd_dy=(ebsd(2,1).y-ebsd(1,1).y);
    ebsd_dx=(ebsd(1,2).x-ebsd(1,1).x);
    pixArea = ebsd_dx * ebsd_dy;
catch
    pixArea = NaN;               % fractions are still valid without areas
end

nTotal   = numel(ebsd);          % all map points
nIndexed = nnz(ebsd.isIndexed);  % indexed points

rows = cell(numel(pIDs), 7);
for k = 1:numel(pIDs)
    id   = pIDs(k);
    nPix = nnz(ebsd.phaseId == id);
    if id == 0, nm = 'notIndexed'; else, nm = mList{id}; end

    % Grain-based area (indexed phases only)
    gSel = grains.phaseId == id;
    aGr  = sum(grains(gSel).area);

    rows(k,:) = {nm, nPix, 100*nPix/nTotal, ...
        100*nPix/nIndexed*(id>0), nPix*pixArea, aGr, nnz(gSel)};
end

phaseT = cell2table(rows, 'VariableNames', ...
    {'Phase','Points','PctOfMap','PctOfIndexed','Area_um2','GrainArea_um2','nGrains'});
phaseT.PctOfIndexed(strcmp(phaseT.Phase,'notIndexed')) = NaN;

disp(phaseT)

%% 9. Phase area fractions (bar chart)
% Goal: plot the phase fractions as bars, coloured to match the phase map,
% and labelled with the percentage and number of grains.
% The title gives the map area and step size.

idx    = find(~strcmp(phaseT.Phase, 'notIndexed'));   % indexed phases only
phIDs  = pIDs(pIDs > 0);
pctVal = phaseT.PctOfIndexed(idx);
nGr    = phaseT.nGrains(idx);

% Map area and step size (um assumed)
try
    stepX = round(ebsd.x(1,2) - ebsd.x(1,1), 3);
    stepY = round(ebsd.y(2,1) - ebsd.y(1,1), 3);
    mapArea_um2 = nTotal * stepX * stepY;
    stepStr = sprintf('step %.3g \\mum', stepX);
    if abs(stepX - stepY) > 1e-9*max(stepX, stepY)
        stepStr = sprintf('step %.3g x %.3g \\mum', stepX, stepY);
    end
    areaStr = sprintf('map area %.3g mm^2', mapArea_um2/1e6);
catch
    stepStr = 'step n/a';  areaStr = 'map area n/a';
end

figure;
b = bar(categorical(phaseT.Phase(idx), phaseT.Phase(idx)), pctVal, 0.6);
b.FaceColor = 'flat';
for k = 1:numel(idx)
    b.CData(k,:) = ebsd.CSList(phIDs(k)).color;       % same colour as the phase map
end

ylabel('Area fraction of indexed map (%)');
labels = compose('%.1f%% (%d grains)', [pctVal, nGr]);
text(1:numel(idx), pctVal, labels, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
ylim([0 100]); grid on; box on
title({'Phase fractions', [areaStr ', ' stepStr]})



%% 11. Grain-area-weighted ODFs
% Goal: calculate an orientation distribution function (ODF) for each phase
% from grain mean orientations.
%   odfW: each grain weighted by its area (large grains count more)
%   odfU: every grain counts equally, for comparison

odfW = struct();     % one field per phase
odfU = struct();

for k = 1:numel(phaseNames)
    nm = phaseNames{k};
    g  = grains(nm);
    g  = g(g.numPixel >= min_grain_pts);       % drop very small grains

    if use_interior
        g = g(~g.isBoundary);                  % drop grains touching the map edge
    end

    ori = g.meanOrientation;
    w   = g.area;

    fn = matlab.lang.makeValidName(nm);
    odfW.(fn) = calcDensity(ori, 'weights', w, 'halfwidth', odf_halfwidth);
    odfU.(fn) = calcDensity(ori, 'halfwidth', odf_halfwidth);

    fprintf('%s: %d grains, total area %.3g um^2\n', nm, numel(g), sum(w));
end

%% 12. Pole figures of the ODFs
% Goal: plot the area-weighted ODF of each phase as pole figures.
% The planes below are placeholders; choose planes that suit each phase.

for k = 1:numel(phaseNames)
    nm = phaseNames{k};
    fn = matlab.lang.makeValidName(nm);
    cs = ebsd(nm).CS;

    figure;
    plotPDF(odfW.(fn), [Miller(0,0,1,cs), Miller(1,0,0,cs), Miller(1,1,1,cs)], ...
        'antipodal');
    mtexColorbar('location', 'southoutside', 'title', 'mrd')
    mtexColorMap blue2red
    sgtitle(sprintf('%s: grain-area-weighted ODF (halfwidth %g°)', nm, odf_halfwidth/degree))
end

%% 13. Texture strength
% Goal: compare the texture strength of the weighted and unweighted ODFs.
%   J   = texture index (1 = random, larger = stronger texture)
%   max = peak ODF intensity in multiples of a uniform distribution (mrd)

for k = 1:numel(phaseNames)
    fn = matlab.lang.makeValidName(phaseNames{k});
    fprintf('%s | weighted: J = %.2f, max = %.2f mrd | per-grain: J = %.2f, max = %.2f mrd\n', ...
        phaseNames{k}, norm(odfW.(fn)).^2, max(odfW.(fn)), ...
        norm(odfU.(fn)).^2, max(odfU.(fn)));
end

%% 14. Misorientation axis and angle distributions
% Goal: for each phase, look at the grain boundaries between grains of that
% phase. Two figures per phase:
%   (a) the misorientation axis distribution in the crystal frame
%   (b) the misorientation angle distribution against a uniform-ODF reference
% Both are weighted by boundary segment length.

for k = 1:numel(phaseNames)
    nm = phaseNames{k};
    cs = ebsd(nm).CS;
    gB = grains.boundary(nm, nm);                 % same-phase grain boundaries
    if isempty(gB), fprintf('%s: no boundaries\n', nm); continue, end

    mori   = gB.misorientation;
    angDeg = mori.angle / degree;
    try
        segL = gB.segLength;
    catch
        segL = gB.length;                         % older MTEX releases
    end
    angDeg = angDeg(:);  segL = segL(:);

    % (a) Axis distribution
    figure;
    try
        plotAxisDistribution(mori, 'smooth', 'weights', segL);
    catch
        plot(mori.axis, 'fundamentalRegion', 'smooth', 'weights', segL);
    end
    mtexColorbar('location', 'southoutside', 'title', 'mrd'); mtexColorMap blue2red
    title(sprintf('%s: misorientation axis distribution (n = %d segments)', nm, length(mori)))

    % (b) Angle distribution: sum the segment length in each angle bin
    edges = 0:bin_deg:ceil(max(angDeg)/bin_deg)*bin_deg;
    if edges(end) <= max(angDeg), edges(end+1) = edges(end) + bin_deg; end
    centres = edges(1:end-1) + bin_deg/2;

    bin  = discretize(angDeg, edges);             % bin index of each segment
    ok   = ~isnan(bin);
    len  = accumarray(bin(ok), segL(ok), [numel(centres) 1]);
    freq = len / sum(len);                        % fraction of boundary length per bin

    figure;
    hb = bar(centres, 100*freq, 1, 'FaceColor', cs.color, 'EdgeColor', 'k', ...
        'DisplayName', 'data');
    hold on
    try
        [dens, omega] = calcAngleDistribution(cs, cs);      % uniform-ODF reference
        rnd = interp1(omega/degree, dens(:), centres(:), 'linear', 0);
        hr  = plot(centres, 100*rnd/sum(rnd), 'r-', 'LineWidth', 2, ...
            'DisplayName', 'uniform ODF');
        legend([hb hr], 'Location', 'best')
    catch ME
        warning('Reference curve failed: %s', ME.message)
        legend(hb, 'Location', 'best')
    end
    hold off

    xlabel('Misorientation angle (°)'); ylabel('Boundary length fraction (%)')
    title(sprintf('%s: grain boundary angle distribution', nm))
    grid on; box on
end
