%% EBSD Mineral Analysis Workflow (MTEX)
% This script walks through a standard EBSD analysis of a pattern-matched
% mineral map. It is written to be run one section at a time using
% "Run and Advance", so you can stop after each step, look at the result,
% and think about what it tells you.
%
% How to use
%   1. Edit the paths and values in section 2 ("User settings").
%   2. Run each section in order. Each section builds on the previous ones.
%   3. Every section starts with a "Goal" (what it does) and a list of
%      "Things to explore" (what you could change to look at the data
%      differently). Most of those changes are settings in section 2.
%   4. The script can also be published to a report with:
%         publish('Example_Deck_Mineral_v2.m', 'html')
%
% Sections
%    1. Set up MTEX
%    2. User settings
%    3. Load the EBSD data
%    4. Plotting preferences
%    5. Calculate grains
%    6. List the indexed phases
%    7. Classify boundaries
%    8. Phase map with boundaries
%    9. Phase area fractions (table)
%   10. Phase area fractions (bar chart)
%   11. GROD map
%   12. GROD distribution by phase
%   13. KAM map
%   14. KAM distribution by phase
%   15. Grain-area-weighted ODFs
%   16. Pole figures of the ODFs
%   17. Texture strength
%   18. Grain boundary misorientation axes and angles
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
%  Code can be adapted for your own use for other data sets
%
%  Use at your own risk, etc. etc.

%% 1. Set up MTEX
% Goal: clear the workspace and start MTEX if it is not already running.
%
% Things to explore:
%   - Change mtex_location to the folder where MTEX is installed on your
%     computer. If MTEX is already running, this section does nothing but
%     clear your variables and figures.

clear; home; close all;

mtex_location = 'C:\Users\benja\OneDrive\Documents\MATLAB\mtex-7.2.0';   % <-- update this

try
    EBSD;                                   % works only if MTEX is already loaded
catch
    run(fullfile(mtex_location, 'startup.m'));
end

%% 2. User settings
% Goal: keep every setting you might want to change in one place, so you can
% re-run the later sections with different choices without editing the code.
%
% Things to explore (each setting is described next to its value):
%   - grain_angle: a small value splits the map into many subgrains; a large
%     value merges them into fewer, bigger grains.
%   - kam_threshold and kam_order: change how local the strain measure is.
%   - odf_halfwidth: smaller values show finer texture detail but are noisier.

% --- File to load ---
file1_folder = 'C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data';   % <-- update this
file1_name   = 'UBCO_Mineral_Example';   % file name without the .h5oina extension
warningOn    = 0;                        % 1 = show loader warnings

% --- Map plotting ---
mb_length    = 10;       % scale bar length (um)

% --- Grains ---
grain_angle  = 10;       % misorientation that defines a grain boundary (degrees)
smooth_iter  = 5;        % boundary smoothing iterations (plotting only)

% --- GROD (grain reference orientation deviation) ---
grod_max     = 10;       % upper colour limit and histogram limit (degrees)
grod_bin     = 0.5;      % histogram bin width (degrees)

% --- KAM (kernel average misorientation) ---
kam_order     = 1;       % 1 = nearest neighbours, 2 = next ring, and so on
kam_threshold = 5;       % ignore misorientations above this angle (degrees)
kam_max       = 2;       % upper colour limit (degrees)
kam_bin       = 0.1;     % histogram bin width (degrees)

% --- Texture (ODF) ---
odf_halfwidth = 5*degree;  % ODF kernel halfwidth; report this with your results
min_grain_pts = 3;         % ignore grains with fewer map points than this
use_interior  = false;     % true = exclude grains that touch the map edge

% --- Misorientation angle histograms ---
bin_deg = 5;             % histogram bin width (degrees)

%% 3. Load the EBSD data
% Goal: read the .h5oina file, put the points on a regular grid, and record
% the step size (the spacing between map points).
%
% load_OI_h5oina is a custom loader from the workshop, not part of MTEX, so
% it must be on the MATLAB path.
%
% Things to explore:
%   - ebsd_original holds the standard Oxford indexing and ebsd_patternmatched
%     holds the pattern-matched indexing. Swap the variable on the 'ebsd ='
%     line to compare the two.

[ebsd_original, dataset_header, ebsd_patternmatched] = ...
    load_OI_h5oina(file1_name, file1_folder, warningOn);

ebsd = ebsd_patternmatched;    % falls back to the original data if not pattern-matched
ebsd = ebsd.gridify;           % place the points on a regular grid

% Step size (um), measured now while the map is still a full grid
try
    stepX = round(ebsd.x(1,2) - ebsd.x(1,1), 3);
    stepY = round(ebsd.y(2,1) - ebsd.y(1,1), 3);
catch
    stepX = NaN;  stepY = NaN;
end
nTotalMap = numel(ebsd);       % all map points, including non-indexed ones

ebsd                           % display a summary of the data set

%% 4. Plotting preferences
% Goal: set the map orientation and the font size for all later figures.
%
% These values are consistent for the UBC-V, AMBER X / OI system. Check them
% for your own instrument, since they decide how the map is oriented relative
% to the sample.
%
% Things to explore:
%   - Change 'FontSize' to make figures easier to read in a report or talk.

setMTEXpref('xAxisDirection', 'east');
setMTEXpref('zAxisDirection', 'outofPlane');
setMTEXpref('FontSize', 12)

%% 5. Calculate grains
% Goal: group neighbouring points into grains. A new grain starts wherever
% the misorientation between neighbours exceeds grain_angle. Only indexed
% points are used, so non-indexed points do not form grains.
%
% Note: the second output replaces 'ebsd' with the indexed-only data, which
% also carries each point's grain ID.
%
% Things to explore:
%   - Change grain_angle in section 2 and re-run from here. Check how the
%     number of grains changes.
%   - Add 'boundary','tight' to calcGrains if the grains at the map edge look
%     odd.
%   - Smoothing moves boundary vertices, so grains_smooth is only for
%     plotting. Use the unsmoothed 'grains' for any measurement.

[grains, ebsd] = calcGrains(ebsd('indexed'), 'angle', grain_angle*degree);

grains_smooth = smoothBoundary(grains, smooth_iter);

fprintf('Total number of grains = %d\n', numel(grains))

%% 6. List the indexed phases
% Goal: build the list of phase names, and their map colours, used by all
% the per-phase sections below.
%
% Things to explore:
%   - Remove a name from phaseNames (for example a minor phase) to leave it
%     out of the per-phase figures that follow.

phaseNames = ebsd.mineralList(unique(ebsd.phaseId(ebsd.isIndexed)));
phaseNames = phaseNames(~strcmp(phaseNames, 'notIndexed'));
nPh        = numel(phaseNames);

% Phase colours, in the same order as phaseNames (matches the phase map)
phaseColors = zeros(nPh, 3);
for k = 1:nPh
    phaseColors(k,:) = ebsd.CSList(find(strcmp(ebsd.mineralList, phaseNames{k}), 1)).color;
end

disp('This data set contains the following phases:')
disp(phaseNames)

%% 7. Classify boundaries
% Goal: split the boundary segments into two types:
%   - phase boundaries: the two sides are different phases
%   - grain boundaries: the two sides are the same phase, different grains
%
% Things to explore:
%   - Use grains.boundary instead of grains_smooth.boundary to work with the
%     unsmoothed boundaries.

gB  = grains_smooth.boundary;      % all boundary segments
pid = gB.phaseId;                  % phase ID on each side of every segment

isIndexedBoth = all(pid > 0, 2);                 % both sides indexed
isPhaseB      = isIndexedBoth & pid(:,1) ~= pid(:,2);

gB_phase = gB(isPhaseB);                         % phase boundaries
gB_grain = gB(isIndexedBoth & ~isPhaseB);        % same-phase grain boundaries

fprintf('Boundary segments: %d (phase: %d, same-phase grain: %d)\n', ...
    numel(gB), numel(gB_phase), numel(gB_grain))

%% 8. Phase map with boundaries
% Goal: show the phase map and overlay the boundaries.
%   Black = grain boundaries, white = phase boundaries.
%
% Things to explore:
%   - Change the line widths or colours in the two plot calls.
%   - Delete the plot(gB_grain ...) line to show only the phase boundaries.
%   - Change mb_length in section 2 to resize the scale bar.

figure;
plot(ebsd('indexed'), 'micronbar', 'off');          % phase map
hold on
plot(gB_grain, 'linewidth', 0.5, 'lineColor', 'k');
plot(gB_phase, 'linewidth', 1.5, 'lineColor', 'b');
hold off

mP = getappdata(gca, 'mapPlot');
scaleBar(mP, 'um', 'Length', mb_length, 'SBBackgroundColor', 'k', ...
    'SBLineColor', 'w', 'SBBackgroundAlpha', 0.6, 'Location', 'sw', 'refFrame', 'off');

lgd = legend; lgd.Location = 'southeast';
title(sprintf('Phase map with grain boundaries (>%g°)', grain_angle))

%% 9. Phase area fractions (table)
% Goal: calculate how much of the map each phase covers, in two ways:
%   - from the number of map points
%   - from the summed grain areas
%
% Things to explore:
%   - PctOfIndexed is the usual phase fraction to report.
%   - Compare Area_um2 with GrainArea_um2. A large difference points to
%     holes in the map or to very small grains.
%   - A 2D area fraction only approximates a volume fraction if the section
%     is representative of the sample.

mList = ebsd.mineralList;        % index = phase ID
pIDs  = unique(ebsd.phaseId);    % phases present in the map

pixArea = stepX * stepY;         % area of one map point (um^2); NaN if unknown

nTotal   = numel(ebsd);          % points in the current data set
nIndexed = nnz(ebsd.isIndexed);  % indexed points

rows = cell(numel(pIDs), 7);
for k = 1:numel(pIDs)
    id   = pIDs(k);
    nPix = nnz(ebsd.phaseId == id);
    if id == 0, nm = 'notIndexed'; else, nm = mList{id}; end

    gSel = grains.phaseId == id;           % grain-based area (indexed phases only)
    aGr  = sum(grains(gSel).area);

    rows(k,:) = {nm, nPix, 100*nPix/nTotal, ...
        100*nPix/nIndexed*(id>0), nPix*pixArea, aGr, nnz(gSel)};
end

phaseT = cell2table(rows, 'VariableNames', ...
    {'Phase','Points','PctOfMap','PctOfIndexed','Area_um2','GrainArea_um2','nGrains'});
phaseT.PctOfIndexed(strcmp(phaseT.Phase,'notIndexed')) = NaN;

disp(phaseT)

%% 10. Phase area fractions (bar chart)
%
% Goal: plot the phase fractions as bars, coloured to match the phase map,
% and labelled with the percentage and number of grains. The title gives the
% map area and the step size.
%
% Things to explore:
%   - Change 'ylim' to zoom in on minor phases.
%   - Plot phaseT.PctOfMap instead of PctOfIndexed to see the share of the
%     whole map.
%   - Plot phaseT.nGrains to compare phases by grain count.

idx    = find(~strcmp(phaseT.Phase, 'notIndexed'));   % indexed phases only
pctVal = phaseT.PctOfIndexed(idx);
nGr    = phaseT.nGrains(idx);

% Title text: map area and step size
if isnan(stepX)
    stepStr = 'step n/a';  areaStr = 'map area n/a';
else
    stepStr = sprintf('step %.3g \\mum', stepX);
    if abs(stepX - stepY) > 1e-9*max(stepX, stepY)
        stepStr = sprintf('step %.3g x %.3g \\mum', stepX, stepY);
    end
    areaStr = sprintf('map area %.3g mm^2', nTotalMap*stepX*stepY/1e6);
end

figure;
b = bar(categorical(phaseT.Phase(idx), phaseT.Phase(idx)), pctVal, 0.6);
b.FaceColor = 'flat';
for k = 1:numel(idx)
    b.CData(k,:) = phaseColors(strcmp(phaseNames, phaseT.Phase{idx(k)}), :);   % same colour as the phase map
end

ylabel('Area fraction of indexed map (%)');
labels = compose('%.1f%% (%d grains)', [pctVal, nGr]);
text(1:numel(idx), pctVal, labels, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
ylim([0 100]); grid on; box on
title({'Phase fractions', [areaStr ', ' stepStr]})

%% 11. Microstructure Map - Grain Rotation Orientation Deviation (GROD)
%
% Goal: map the GROD, the grain reference orientation deviation. This is the
% angle between each point and the average orientation of its own grain.
% It describes long-range lattice curvature inside a grain, whereas the KAM
% (section 13) only sees local, point-to-point changes.
%
% The GROD is described here: https://mtex-toolbox.github.io/EBSDGROD.html
%
% In brief: 
%
% The KAM looks at a local gradient within the size of the Kernel. 
% The GROD looks at the rotation gradients within each grain.
% 
% If you change the size of the grains (e.g. change the threshold of what
% is considered a grain boundary) then this can change how the GROD looks.
%
% Things to explore:
%   - Change grod_max in section 2 to change the colour scale.
%   - Change mtexColorMap parula to another map, for example mtexColorMap jet.
%   - GROD depends on the grain definition, so change grain_angle and re-run
%     from section 5 to see how it responds.
%
% You should also consider how the GROD and KAM vary/convey similar and yet
% different information, depending on the type of material and the
% microstructure (including local dislocation structures & lattice rotation
% gradients).

grod       = calcGROD(ebsd, grains);       % rotation from grain mean to each point
grod_angle = grod.angle ./ degree;         % degrees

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
for k = 1:nPh
    sel = ebsd.mineralList(ebsd.phaseId) == string(phaseNames{k});
    fprintf('%s: mean GROD = %.2f°, 95th percentile = %.2f°\n', ...
        phaseNames{k}, mean(grod_angle(sel)), prctile(grod_angle(sel), 95));
end

%% 12. GROD distribution by phase
% Goal: compare the GROD of each phase in one chart. Each bin has one bar per
% phase, side by side. Each phase is normalised to its own number of points,
% so a small phase can be compared with a large one.
%
% Things to explore:
%   - Change grod_bin in section 2 for coarser or finer bins.
%   - Remove 'Normalization','probability' to compare raw point counts.
%   - Replace bar with plot(centres, 100*freq) for a line plot, which is
%     easier to read with many phases.

edges   = 0:grod_bin:grod_max;
centres = edges(1:end-1) + diff(edges)/2;

freq = zeros(numel(centres), nPh);
for k = 1:nPh
    sel = ebsd.mineralList(ebsd.phaseId) == string(phaseNames{k});
    freq(:,k) = histcounts(grod_angle(sel), edges, 'Normalization', 'probability')';
end

figure;
hb = bar(centres, 100*freq, 'grouped', 'EdgeColor', 'k');
for k = 1:nPh
    hb(k).FaceColor   = phaseColors(k,:);
    hb(k).DisplayName = phaseNames{k};
end
xlabel('GROD (°)'); ylabel('Fraction of points (%)')
legend('show'); grid on; box on
title('GROD distribution by phase')

%% 13. Kernel Average Misorientation
% Goal: map the KAM, the kernel average misorientation. This is the average
% misorientation between each point and its neighbours, and it highlights
% low-angle boundaries and local strain. Misorientations above the threshold
% are ignored, so real grain boundaries do not count as strain.
%
%
% More information here: https://mtex-toolbox.github.io/EBSDKAM.html
%
% In brief: 
%
% The KAM looks at a local gradient within the size of the Kernel. 
% The GROD looks at the rotation gradients within each grain.
% 
% If you change the kernel size of the KAM, 
% then this will change how smooth the map looks, 
% and also the magnitude of the KAM values you observe.
%
% Note that if you are interested in dislocation density, then this is
% related to the KAM/step size of your map. Furthermore, you should read
% the literature on the difference between statistically stored
% dislocations (SSDs) and geometrically necessary dislocations (GNDs).
%
%
%
% The KAM algorithm will reject points in the Kernel that are in a neighbor
% grain.
%
% Things to explore:
%   - Increase kam_order to 2 or 3 to average over a larger neighbourhood.
%     This lowers the noise but blurs fine features.
%   - Change kam_threshold to decide which boundaries are left out.
%   - KAM depends on the step size, so only compare maps with the same step.
%   - KAM from EBSD has a noise floor of a few tenths of a degree. Compare
%     regions with each other and not with an absolute value.
% The GROD is described here: https://mtex-toolbox.github.io/EBSDGROD.html
%
% 
%
%
% You should also consider how the GROD and KAM vary/convey similar and yet
% different information, depending on the type of material and the
% microstructure (including local dislocation structures & lattice rotation
% gradients).

ebsdG   = ebsd.gridify;       % KAM needs a regular grid
kam     = ebsdG.KAM('threshold', kam_threshold*degree, 'order', kam_order);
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

%% 14. KAM distribution by phase
% Goal: compare the KAM of each phase in one grouped bar chart, normalised
% per phase.
%
% Things to explore:
%   - Change kam_bin in section 2 for coarser or finer bins. With a 5 degree
%     threshold and 0.1 degree bins there are 50 groups, so try 0.25.
%   - Add xlim([0 kam_max]) to zoom in on the low range.

edges   = 0:kam_bin:kam_threshold;
centres = edges(1:end-1) + diff(edges)/2;

freq = zeros(numel(centres), nPh);
for k = 1:nPh
    sel = ebsdG.mineralList(ebsdG.phaseId) == string(phaseNames{k});
    freq(:,k) = histcounts(kam_deg(sel), edges, 'Normalization', 'probability')';
end

figure;
hb = bar(centres, 100*freq, 'grouped', 'EdgeColor', 'k');
for k = 1:nPh
    hb(k).FaceColor   = phaseColors(k,:);
    hb(k).DisplayName = phaseNames{k};
end
xlabel('KAM (°)'); ylabel('Fraction of points (%)')
legend('show'); grid on; box on
title('KAM distribution by phase')

%% 15. Grain-area-weighted ODFs
% Goal: calculate an orientation distribution function (ODF) for each phase
% from the grain mean orientations.
%   odfW: each grain weighted by its area (large grains count more)
%   odfU: every grain counts equally, for comparison
%
% Things to explore:
%   - Change odf_halfwidth. A smaller value shows finer detail but is
%     noisier, and a larger one smooths the texture.
%   - Raise min_grain_pts to leave out small grains.
%   - Set use_interior = true to leave out grains cut by the map edge.
%   - A phase with only tens of grains gives a noisy ODF, so check the grain
%     counts printed below.

odfW = struct();     % one field per phase
odfU = struct();

for k = 1:nPh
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

%% 16. Pole figures of the ODFs
% Goal: plot the area-weighted ODF of each phase as pole figures. The colour
% shows intensity in multiples of a uniform distribution (mrd), so 1 means
% random.
%
% On MRD: If you have a uniform distribution, then the probability of
% finding a grain with a specific orientation has a MRD of 1.
% If you have an increase in the proportion of grains with that
% orientation, then the MRD > 1. Similarly, if you have a reduced
% likelihood of finding that grain orientation, the the MRD will be < 1.
% 
% Note the size of the peaks and troughs in the construction of the
% orientation distribution function (ODF) will depend on the number of
% grains and how representative you have sampled the texture, as well as the
% half width used to create the continuous (spherical harmonic series) 
% representation of the ODF from discrete measurements of crystal orientation 
% (i.e. EBSD measurement points).
%
% Things to explore:
%   - The planes in the Miller(...) list are placeholders. Choose planes that
%     suit each phase. For hexagonal minerals such as quartz, use
%     Miller-Bravais indices, for example Miller(0,0,0,1,cs,'hkl').
%   - Add 'complete' to the plotPDF call to show the full pole figure.
%   - Replace odfW with odfU to plot the unweighted version.
%   - Add setColorRange([0 5]) to use the same scale on every figure.

for k = 1:nPh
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

%% 17. Texture strength
% Goal: compare the texture strength of the weighted and unweighted ODFs.
%   J   = texture index (1 = random, larger = stronger texture)
%   max = peak ODF intensity in multiples of a uniform distribution (mrd)
%
% Things to explore:
%   - A big difference between weighted and per-grain values means a few
%     large grains dominate the texture.
%   - Re-run sections 15 to 17 with a different odf_halfwidth. The strength
%     values depend on the smoothing, so always report the halfwidth.

for k = 1:nPh
    fn = matlab.lang.makeValidName(phaseNames{k});
    fprintf('%s | weighted: J = %.2f, max = %.2f mrd | per-grain: J = %.2f, max = %.2f mrd\n', ...
        phaseNames{k}, norm(odfW.(fn)).^2, max(odfW.(fn)), ...
        norm(odfU.(fn)).^2, max(odfU.(fn)));
end

%% 18. Grain boundary misorientation axes and angles
% Goal: for each phase, look at the boundaries between grains of that phase.
% Two figures are made per phase:
%   (a) the misorientation axis distribution in the crystal frame
%   (b) the misorientation angle distribution, with a uniform-ODF reference
% Both are weighted by boundary segment length.
%
% Things to explore:
%   - Change bin_deg in section 2 for coarser or finer angle bins.
%   - The grains were built with a grain_angle threshold, so boundaries below
%     that angle are not included. Lower grain_angle and re-run from
%     section 5 to see subgrain boundaries.
%   - Add 'halfwidth', 5*degree to plotAxisDistribution to change the
%     smoothing of the axis distribution.
%   - A phase with few boundary segments gives a noisy result, so check the
%     segment count in each title.

for k = 1:nPh
    nm = phaseNames{k};
    cs = ebsd(nm).CS;
    gBp = grains.boundary(nm, nm);                % same-phase grain boundaries
    if isempty(gBp), fprintf('%s: no boundaries\n', nm); continue, end

    mori   = gBp.misorientation;
    angDeg = mori.angle / degree;
    try
        segL = gBp.segLength;
    catch
        segL = gBp.length;                        % older MTEX releases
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
