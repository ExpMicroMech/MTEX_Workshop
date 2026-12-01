%% Deformed Nickel EBSD: band contrast, IPF, boundaries and KAM (MTEX)
% This script loads a deformed Ni EBSD map and works through:
%   - band contrast and IPF-X/Y/Z maps
%   - grains with a 2 degree threshold, and the boundary angle distribution
%   - low angle (2-15 deg) and high angle (>15 deg) boundaries on the map
%   - the kernel average misorientation (KAM) and the mean KAM per grain
%
% Run it with "Run and Advance". Edit the settings in section 2 first.
%
% Sections
%   1. Set up MTEX
%   2. User settings
%   3. Load the EBSD data
%   4. Plotting preferences
%   5. Band contrast map
%   6. IPF maps and colour key
%   7. Calculate grains (2 degree threshold)
%   8. Boundary angle distribution
%   9. Band contrast map with boundaries
%  10. Kernel average misorientation (KAM)
%  11. KAM map with boundaries
%  12. Mean KAM per grain (15 degree grains)
%
%  Uses Ni Deformed Data Collected by Ruth Birch
%  Sample provided by Grzegorz Cios
%
%  Data collected on the UBC-V, AMBER-X equipped 
%  with Oxford Instruments Software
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
% Things to explore: change mtex_location to your MTEX folder.

clear; home; close all;

mtex_location = 'C:\Users\benja\OneDrive\Documents\MATLAB\mtex-7.2.0';   % <-- update this

try
    EBSD;                                   % works only if MTEX is already loaded
catch
    run(fullfile(mtex_location, 'startup.m'));
end

%% 2. User settings
% Goal: keep every setting in one place.
% Things to explore: change any value and re-run from the section that uses it.

% --- File ---
file1_folder = 'C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data';
file1_name   = 'Example_Deformed_Ni2';   % file name without the .h5oina extension
warningOn    = 0;                        % 1 = show loader warnings

% --- Grains and boundaries ---
low_angle    = 2;     % grain threshold and lower limit of low angle boundaries (degrees)
high_angle   = 15;    % boundary between low angle and high angle (degrees)
bin_deg      = 1;     % bin width of the boundary angle histogram (degrees)

% --- KAM ---
kam_order     = 1;    % 1 = nearest neighbours, 2 = next ring, and so on
kam_threshold = 5;    % ignore misorientations above this angle (degrees)
kam_max       = 2;    % upper colour limit of the KAM map (degrees)

% --- Mean KAM per grain ---
min_grain_pts = 3;    % ignore grains with fewer map points than this
kam_grain_bin = 0.05; % histogram bin width (degrees)

% --- Boundary colours ---
col_lagb = 'b';       % low angle boundaries
col_hagb = 'r';       % high angle boundaries

%% 3. Load the EBSD data
% Goal: read the .h5oina file and place the points on a regular grid.
% load_OI_h5oina is the custom workshop loader and must be on the MATLAB path.
% Things to explore: use ebsd_original instead of ebsd_patternmatched to
% compare standard and pattern-matched indexing.

[ebsd_original, dataset_header, ebsd_patternmatched] = ...
    load_OI_h5oina(file1_name, file1_folder, warningOn);

ebsd_all = ebsd_patternmatched;   % full map, kept for all the map plots below
ebsd_all = ebsd_all.gridify;

ebsd_all                          % display a summary of the data set

%% 4. Plotting preferences
% Goal: set the map orientation and font size. Check these for your instrument.

setMTEXpref('xAxisDirection', 'east');
setMTEXpref('zAxisDirection', 'outofPlane');
setMTEXpref('FontSize', 12)

%% 5. Band contrast map
% Goal: show the pattern quality of each point. Boundaries and deformed
% regions often look darker because the patterns are blurred.
% Things to explore: change colormap gray to another map, or use
% setColorRange([lo hi]) to stretch the contrast.

figure;
plot(ebsd_all, ebsd_all.prop.Band_Contrast);
colormap gray
mtexColorbar('title', 'Band contrast')
title('Band contrast')

%% 6. IPF maps and colour key
% Goal: colour each point by the crystal direction that lies along the
% specimen X, Y and Z axes, and show the colour key.
% This assumes one indexed phase (Ni). With several phases, select one with
% ebsd_all('Nickel') first.
% Things to explore: add other directions, for example vector3d(1,1,0).

ebsdI  = ebsd_all('indexed');
ipfKey = ipfColorKey(ebsdI);

dirs      = {xvector, yvector, zvector};
dirNames  = {'IPF-X', 'IPF-Y', 'IPF-Z'};

for k = 1:3
    ipfKey.inversePoleFigureDirection = dirs{k};
    colors = ipfKey.orientation2color(ebsdI.orientations);
    figure;
    plot(ebsdI, colors);
    title(dirNames{k})
end

figure;
plot(ipfKey)
title('IPF colour key')

%% 7. Calculate grains (2 degree threshold)
% Goal: group neighbouring points into grains. A new grain starts where the
% misorientation between neighbours exceeds low_angle (2 degrees), so
% subgrains are resolved.
% Things to explore: change low_angle in section 2, or add 'minPixel' to
% calcGrains to discard very small grains.

[grains, ebsd] = calcGrains(ebsd_all('indexed'), 'angle', low_angle*degree);

fprintf('Number of grains at %g deg: %d\n', low_angle, numel(grains))

%% 8. Boundary angle distribution
% Goal: plot the fraction of boundary length at each misorientation angle (%).
% Only boundaries between indexed points are used. The 2 degree threshold
% means nothing below 2 degrees appears.
% Things to explore: change bin_deg, or replace segL with ones(size(segL)) to
% count segments instead of weighting by length.

gB = grains.boundary;
gB = gB(all(gB.phaseId > 0, 2));          % boundaries with indexed points on both sides

mori   = gB.misorientation;
angDeg = mori.angle(:) / degree;
try
    segL = gB.segLength(:);
catch
    segL = gB.length(:);                  % older MTEX releases
end

edges = 0:bin_deg:ceil(max(angDeg)/bin_deg)*bin_deg;
if edges(end) <= max(angDeg), edges(end+1) = edges(end) + bin_deg; end
centres = edges(1:end-1) + bin_deg/2;

bin  = discretize(angDeg, edges);
ok   = ~isnan(bin);
len  = accumarray(bin(ok), segL(ok), [numel(centres) 1]);
freq = 100 * len / sum(len);

figure;
bar(centres, freq, 1, 'FaceColor', [0.3 0.5 0.8], 'EdgeColor', 'k');
xlabel('Misorientation angle (°)'); ylabel('Boundary length fraction (%)')
title(sprintf('Grain boundary angle distribution (n = %d segments)', length(gB)))
grid on; box on

fprintf('Low angle (%g-%g deg): %.1f %% of boundary length\n', low_angle, high_angle, ...
    100*sum(segL(angDeg > low_angle & angDeg <= high_angle))/sum(segL));
fprintf('High angle (>%g deg):  %.1f %% of boundary length\n', high_angle, ...
    100*sum(segL(angDeg > high_angle))/sum(segL));

%% 9. Band contrast map with boundaries
% Goal: overlay the boundaries on the band contrast map.
%   Low angle (2-15 degrees) in blue, high angle (>15 degrees) in red.
% Things to explore: change the colours or line widths, or the limits in
% section 2.

isLow  = angDeg > low_angle & angDeg <= high_angle;
isHigh = angDeg > high_angle;
gB_low  = gB(isLow);
gB_high = gB(isHigh);

figure;
plot(ebsd_all, ebsd_all.prop.Band_Contrast);
colormap gray
hold on
plot(gB_low,  'linewidth', 1, 'lineColor', col_lagb, 'DisplayName', sprintf('%g-%g°', low_angle, high_angle));
plot(gB_high, 'linewidth', 1, 'lineColor', col_hagb, 'DisplayName', sprintf('>%g°', high_angle));
hold off
legend('show', 'Location', 'eastoutside')
title('Band contrast with grain boundaries (LAGB and HAGB colored differently)')

%% 10. Kernel average misorientation (KAM)
% Goal: calculate the average misorientation between each point and its
% neighbours. It highlights local lattice rotation and strain. Misorientations
% above kam_threshold are ignored so grain boundaries do not count as strain.
% The result is stored with the map so it follows the points into grains.
% Things to explore: increase kam_order to average over a larger
% neighbourhood (less noise, less detail), change kam_threshold, or change
% the number of histogram bins.

kam = ebsd_all.KAM('threshold', kam_threshold*degree, 'order', kam_order);
ebsd_all.prop.kam = kam;                   % radians

kam_deg = kam(:) ./ degree;                % degrees, as a column vector
kam_deg = kam_deg(isfinite(kam_deg));      % drop non-indexed points (NaN)

fprintf('Mean KAM = %.3f deg (n = %d points)\n', mean(kam_deg), numel(kam_deg))

figure;
histogram(kam_deg, 100, 'Normalization', 'percentage', ...
    'FaceColor', [0.3 0.5 0.8], 'EdgeColor', 'none');
xlabel('KAM (°)');
ylabel('Frequency (%)');
title(sprintf('KAM distribution (order %d, threshold %g°)', kam_order, kam_threshold))
grid on; box on

% 10b. Is the KAM distribution log-normal?
% Goal: test whether the KAM values follow a log-normal distribution, and
% find the tails where the data stop following it.
%
% How it works: if KAM is log-normal, then ln(KAM) is normal, so on a
% log-normal probability plot the data fall on a straight line. The line is
% fitted to the middle of the distribution only (fit_range), so the tails do
% not pull it. Points are flagged as tail points where ln(KAM) departs from
% that line by more than tail_tol (a fractional deviation in KAM).
%
% Reading the tails:
%   - Low tail: very small KAM values. These are usually set by the angular
%     resolution of the data and the step quantisation (noise floor), so
%     they are not real lattice rotation.
%   - High tail: large KAM values, with few points. These come from
%     remaining boundaries, deformation bands and misindexing, and the
%     statistics are poor, so the tail is noisy.
%
% Things to explore: widen or narrow fit_range, tighten tail_tol, or raise
% min_pts so that sparse regions are flagged as low statistics.

fit_range = [10 90];      % percentiles used to fit the log-normal line
tail_tol  = 0.2;          % flag where KAM departs from the fit by more than 20 %
min_pts   = 50;           % bins with fewer points than this count as low statistics

x = kam_deg(kam_deg > 0);             % log-normal needs positive values
n = numel(x);
fprintf('%d of %d points have KAM > 0 and are used\n', n, numel(kam_deg))

% --- Probability plot (straight line = log-normal) ---
figure;
probplot('lognormal', x);
xlabel('KAM (°)');
title('Log-normal probability plot of KAM')
grid on

% --- Fit the line to the central part of the data ---
xs  = sort(x);
p   = ((1:n)' - 0.5) / n;             % plotting positions
z   = norminv(p);                     % expected normal scores
mid = p >= fit_range(1)/100 & p <= fit_range(2)/100;
c   = polyfit(z(mid), log(xs(mid)), 1);     % ln(x) = mu + sigma*z
sigma = c(1);   mu = c(2);
fprintf('Log-normal fit: median = %.3f deg, sigma (of ln KAM) = %.3f\n', exp(mu), sigma)

% --- Deviation from the fit, in fractional KAM ---
dev     = log(xs) - (mu + sigma*z);         % ln-units, approx. fractional deviation
offFit  = abs(dev) > tail_tol;

% Walk in from each end until the data return to the line
iLow  = find(~offFit(1:round(n/2)), 1, 'first');          % first on-line point from the low end
iHigh = n + 1 - find(~offFit(end:-1:round(n/2)), 1, 'first');   % first on-line point from the high end
lowCut  = xs(max(iLow  - 1, 1));
highCut = xs(min(iHigh + 1, n));

fprintf('Low tail:  KAM < %.3f deg (%.2f %% of points) departs from log-normal\n', ...
    lowCut, 100*mean(xs <= lowCut))
fprintf('High tail: KAM > %.3f deg (%.2f %% of points) departs from log-normal\n', ...
    highCut, 100*mean(xs >= highCut))

% --- Low-statistics region: histogram bins with fewer than min_pts points ---
edges   = linspace(0, max(xs), 101);
counts  = histcounts(xs, edges);
centres = edges(1:end-1) + diff(edges)/2;
lowStat = counts < min_pts & centres > median(xs);
statCut = min(centres(lowStat));
if isempty(statCut), statCut = NaN; end
fprintf('Low statistics: bins above KAM = %.3f deg hold fewer than %d points\n', ...
    statCut, min_pts)

% --- Histogram, fitted log-normal and tail limits ---
binW = diff(edges(1:2));
pdfLN = exp(-(log(centres) - mu).^2 ./ (2*sigma^2)) ./ (centres*sigma*sqrt(2*pi));

figure; hold on
histogram(xs, edges, 'Normalization', 'percentage', ...
    'FaceColor', [0.3 0.5 0.8], 'EdgeColor', 'none', 'DisplayName', 'data');
plot(centres, 100*pdfLN*binW*(n/numel(kam_deg))*0 + 100*pdfLN*binW, 'r-', ...
    'LineWidth', 2, 'DisplayName', 'log-normal fit');
xline(lowCut,  'k--', 'DisplayName', 'low tail limit');
xline(highCut, 'm--', 'DisplayName', 'high tail limit');
if ~isnan(statCut), xline(statCut, 'g--', 'DisplayName', 'low statistics'); end
hold off
xlabel('KAM (°)'); ylabel('Frequency (%)')
legend('show'); grid on; box on
title('KAM histogram with log-normal fit and tails')

% --- Deviation from the fit along the distribution ---
figure;
semilogx(xs, dev, 'b.'); hold on
yline(tail_tol, 'r--'); yline(-tail_tol, 'r--'); yline(0, 'k-');
hold off
xlabel('KAM (°)'); ylabel('ln(data) - ln(fit)')
title('Departure from log-normal (outside the red lines = tail)')
grid on; box on

%% 11. KAM map with boundaries
% Goal: plot the KAM map with the same boundaries as section 9.
% Things to explore: change kam_max in section 2 for a different colour
% scale, or plot only the high angle boundaries by deleting the first
% boundary plot call.

figure;
plot(ebsd_all, ebsd_all.prop.kam ./ degree);
mtexColorMap parula
mtexColorbar('title', 'KAM (°)')
setColorRange([0 kam_max])
hold on
% plot(gB_low,  'linewidth', 1, 'lineColor', col_lagb);
plot(gB_high, 'linewidth', 1, 'lineColor', col_hagb);
hold off
title(sprintf('KAM (order %d, threshold %g°) with boundaries', kam_order, kam_threshold))

%% 12. Mean KAM per grain (15 degree grains)
% Goal: calculate the average KAM inside each grain and plot a histogram.
% Here a grain is bounded by high angle boundaries only (> high_angle), so
% subgrains are merged into their parent grain. This gives one KAM value per
% grain, which describes how strained each grain is.
% Things to explore: change high_angle in section 2, raise min_grain_pts to
% remove small grains, or weight the histogram by grain area.

[grains15, ebsd15] = calcGrains(ebsd_all('indexed'), 'angle', high_angle*degree);

kam_pts   = ebsd15.prop.kam ./ degree;                     % KAM at each indexed point
kam_grain = accumarray(ebsd15.grainId, kam_pts, [numel(grains15) 1], ...
    @(x) mean(x, 'omitnan'));

keep = grains15.numPixel >= min_grain_pts & ~isnan(kam_grain);
kg   = kam_grain(keep);

figure;
histogram(kg, 0:kam_grain_bin:ceil(max(kg)/kam_grain_bin)*kam_grain_bin, ...
    'FaceColor', [0.3 0.5 0.8], 'EdgeColor', 'k');
xlabel('Mean KAM per grain (°)'); ylabel('Number of grains')
title(sprintf('Mean KAM per grain (%d grains, >%g° boundaries)', numel(kg), high_angle))
grid on; box on

fprintf('Grains: %d | median mean-KAM = %.3f deg | mean = %.3f deg\n', ...
    numel(kg), median(kg), mean(kg))
