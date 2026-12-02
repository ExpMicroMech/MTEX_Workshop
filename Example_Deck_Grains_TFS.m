%% Grain Size Analysis & Basic Texture
% Ben Britton (2026)
% Department of Materials Engineering, University of British Columbia
%
% Code uses a simple polycrystalline Ni-data set, captured on a
% ThermoFisher Apreo with the xTalView/TruePix camera
% 
% The goal of this code is for the following:
% (1) Load TFS data from HDF5 (Apreo/TruePix)
% (2) Plot an IPF and PQ map
% (3) Grain Interior Filter + Grain Size Analysis
% (4) Grain Boundary Analysis
% (5) Basic ODF and MDF plotting
%
% Code can be adapted for your own use for other data sets
%
% Use at your own risk, etc. etc.
%
% Note that this works in 2024a, and may not work in earlier versions.

clear; home; close all;

%% Toolbox Load
% The code has been optimized for MTEX 7.2.0
% the code was tested and works using Matlab 2026b, 
% (earlier matlab versions may also work)

%Toolboxes - folder locations
mtex_location='C:\Users\benja\OneDrive\Documents\MATLAB\mtex-7.2.0'; % update this

%start mtex if needed
try EBSD;
catch
    run(fullfile(mtex_location,"startup.m"));
end

% Note this code does not 'install' MTEX, 
% as we often use different versions of MTEX due to legacy code issues/and
% common computer environments

%% EBSD Data location
% Now we want to know where the input EBSD data is located

file1_name='Ni_TFS';
file1_folder='C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data';

[ebsd_original,dataset_header]=load_TFS_hdf5(file1_name,file1_folder);

% Preferences
setMTEXpref('xAxisDirection','east');      %TFS
setMTEXpref('zAxisDirection','outofplane'); %TFS

%Some extra settings that you wish to use
mb_length = 200; %micro bar length for plots - this will be discussed later

disp('EBSD data has been loaded');

ebsd=ebsd_original;

ebsd=gridify(ebsd); %make this into gridded data, speeds up calcs

%% Create a Results folder
% 
% make a results folder if needed
% this code is set up to save results to a folder for you, 
% and to copy the final script so you can re-run this analysis for your data set when you want 

%create a results folder
file1_name_us=file1_name;
file1_name_us(strfind(file1_name_us,' '))='_';

resultsdir=fullfile(cd,'results',file1_name_us);
if isdir(resultsdir) == 0; mkdir(resultsdir); end


%% Setup phase details

% phase 1 details 
mineral_name=ebsd.mineralList{2};   % phase name - use the 2nd, as the 1st is the not indexed phase
cs=ebsd(mineral_name).CS;           % crystal symmetry
ipfKey=ipfTSLKey(cs);               % color key - alternative: ipfHSVKey(cs_1)

%% Plot - Example map from the properties: PQ

% plot one the pattern quality map map
f1=figure;
f1.Color=[1 1 1];
plot(ebsd,ebsd.prop.PatternQuality,'micronbar','on');
colormap('gray'); %grayscale 
%clim([0.5 0.95]) % control the colorscale limits (optional)

%% Microstructure Plotting - Crystal Orientation Maps (IPF)
%
% These maps are provide the EBSD-based orientation data, plotted usign
% coloring from an 'inverse pole figure' key

% choose IPF direction to plot (z is default if not defined)
ipfKey.inversePoleFigureDirection=zvector;

% plot one IPF map
f1=figure;
f1.Color=[1 1 1];
plot(ebsd,ipfKey.orientation2color(ebsd.orientations),'micronbar','on');

% % This code does the full IPF set, which is what should be usually done
% % ipfKey = ipfHSVKey(ebsd(mineral_name)); %we can use the HSV key, if we like
% ipfKey = ipfTSLKey(ebsd(mineral_name)); %use the TSL key
% 
% %now we repeat this for Y and Z
% ipfKey.inversePoleFigureDirection = vector3d.X; colors_X = ipfKey.orientation2color(ebsd(mineral_name).orientations); 
% ipfKey.inversePoleFigureDirection = vector3d.Y; colors_Y = ipfKey.orientation2color(ebsd(mineral_name).orientations);
% ipfKey.inversePoleFigureDirection = vector3d.Z; colors_Z = ipfKey.orientation2color(ebsd(mineral_name).orientations);
% 
% %now plot the three IPF coloured maps
% f1=figure;
% 
% plot(ipfKey)
% nextAxis; plot(ebsd(mineral_name),colors_X,'micronbar','off'); title('IPF-X');
% nextAxis; plot(ebsd(mineral_name),colors_Y,'micronbar','off'); title('IPF-Y');
% nextAxis; plot(ebsd(mineral_name),colors_Z,'micronbar','off'); title('IPF-Z');
% 
% %add in the micronbar & axis key
% mP = getappdata(gca,'mapPlot');
% sB = scaleBar(mP, 'um','Length',mb_length, 'SBBackgroundColor', 'k', 'SBLineColor', 'w', ...
%     'SBBackgroundAlpha', 0.6, 'Location', 'sw','refFrame','on');

%% Grain Analysis

% Grains and boundaries, excluding edge grains
segAngle  = 15*degree;         % grain segmentation threshold
minPix    = 3;                 % discard tiny grains

[grains, ebsd] = calcGrains(ebsd('indexed'), 'angle', segAngle, 'minPixel', minPix);
grains = smoothBoundary(grains, 5);

%Plot a microstructural map, pattern quality, and overlay the grain
%boundaries (boundaries higher than segAngle)
figure
% plot(ebsd, 'faceAlpha', 0.3); hold on
plot(ebsd, ebsd.prop.PatternQuality); hold on;
colormap('gray'); caxis([0.6 0.9]);
mtexColorbar
plot(grains.boundary, 'lineWidth', 1.5, 'lineColor', 'r'); hold off
title('PQ/Phase + gbs')

%Plot the IPF-Z plot with the grain boundaries overlaid
f1=figure;
f1.Color=[1 1 1];
plot(ebsd,ipfKey.orientation2color(ebsd.orientations),'micronbar','on');
hold on;
plot(grains.boundary, 'lineWidth', 1.5, 'lineColor', 'k'); hold off

%% Grains - Interior/Complete Grains Only

gBall   = grains.boundary; %extract the boundaries
onEdge  = any(gBall.grainId == 0, 2);            % segments on the map edge
edgeIds = unique(gBall(onEdge).grainId(:)); % calculate the unique edges
edgeIds(edgeIds == 0) = [];                      % ids of grains touching the edge

grainsIn = grains(~ismember(grains.id, edgeIds)); % interior grains only

% keep only segments with interior grains on both sides
gB = gBall(cs, cs.mineral);
gB = gB(all(ismember(gB.grainId, grainsIn.id), 2));

% Plot the map with pattern quality & the grain boundary overlay
%
% This will include only those grains that are towards the interior of the map
%
% This can be useful if you worry about the statistics associated with 
% "Did I see the whole grain boundary?"

figure
plot(grainsIn, 'faceAlpha', 0.3); hold on
plot(ebsd, ebsd.prop.PatternQuality); hold on
colormap('gray');
mtexColorbar

plot(gB, 'lineWidth', 1.5, 'lineColor', 'r'); hold off
title('IPF with interior grains + gbs')

% Plot the IPF-Z plot with the grain boundaries overlaid
f1=figure;
f1.Color=[1 1 1];
grainsIn_art = smoothBoundary(grainsIn, 10);
plot(grainsIn_art,ipfKey.orientation2color(grainsIn_art.meanOrientation),'micronbar','off');
hold on;
plot(grainsIn_art.boundary, 'lineWidth', 1.5, 'lineColor', 'k'); hold off
%% Grain Size Analysis - Test if the Equivalent Grain Diameter is Log-Normal
%
% NOTE: This analysis requires the stats and machine learning toolbox

%Tell people something useful
disp('Doing some grain analysis: ')

% Grain size data (equivalent circle diameter)
d  = 2*sqrt(grainsIn.area/pi); %do the equivalent
d  = d(d > 0 & isfinite(d)); %clean up the list
ld = log(d); %log diameter
n  = numel(d); %number of grains

% Fit log-normal: ln(d) ~ Normal(mu, sigma)
mu    = mean(ld);
sigma = std(ld);
fprintf('number of grains = %d | median = %.3g | geometric std = %.3g | mean = %.3g\n', ...
    n, exp(mu), exp(sigma), mean(d));

% Plot 1: histogram + fitted pdf
x = linspace(min(d), max(d), 500);
pdfLN = exp(-(log(x)-mu).^2 ./ (2*sigma^2)) ./ (x*sigma*sqrt(2*pi));

figure
subplot(1,3,1)
histogram(d, 'Normalization', 'pdf'); hold on
plot(x, pdfLN, 'r', 'LineWidth', 2); hold off
xlabel('Grain diameter (d, \mum)'); ylabel('Probability density')
title('Data vs log-normal fit')

% Plot 2: histogram of ln(d) vs normal
subplot(1,3,2)
histogram(ld, 'Normalization', 'pdf'); hold on
y = linspace(min(ld), max(ld), 500);
plot(y, normpdf(y, mu, sigma), 'r', 'LineWidth', 2); hold off
xlabel('ln(d, \mum)'); title('ln(d, \mum) vs normal')

% Plot 3: Q-Q plot of ln(d)
subplot(1,3,3)
qqplot(ld); title('Q-Q plot of ln(d, \mum)')

% Plot 4: CDF comparison
figure
[f, xs] = ecdf(d);
plot(xs, f, 'b', 'LineWidth', 1.5); hold on
plot(x, logncdf(x, mu, sigma), 'r--', 'LineWidth', 1.5); hold off
xlabel('Grain diameter (d, \mum)'); ylabel('Cumulative probability')
legend('Empirical', 'Log-normal fit', 'Location', 'southeast')

% Formal tests on ln(d)
[h_lf, p_lf] = lillietest(ld);       % normality with estimated parameters
[h_ad, p_ad] = adtest(ld);           % Anderson-Darling, more sensitive in tails
fprintf('Lilliefors:       h = %d, p = %.4f\n', h_lf, p_lf);
fprintf('Anderson-Darling: h = %d, p = %.4f\n', h_ad, p_ad);

% Effect size: skewness / kurtosis of ln(d)
fprintf('Skewness(ln d) = %.2f (0 for normal)\n', skewness(ld));
fprintf('Kurtosis(ln d) = %.2f (3 for normal)\n', kurtosis(ld));

% Compare against a normal fit on d itself
ll_LN   = sum(log(lognpdf(d, mu, sigma)));
ll_N    = sum(log(normpdf(d, mean(d), std(d))));
fprintf('Log-likelihood: log-normal = %.1f | normal = %.1f\n', ll_LN, ll_N);
disp('If the log-normal number is higher (less negative) than the normal, then the log-normal is probably a better descriptor')

%{ 
Improved writing up/guidance on how to read the output:

Q–Q plot of lnd: 
     Points on the straight line support log-normality.
     A curve at the ends means heavy or light tails, and an S-shape means skew remains.

Lilliefors and Anderson–Darling:
     h = 0 means normality of lnd is not rejected at the 5% level. 
     If lnd is normal, d is log-normal. 
     A plain kstest with fitted parameters gives optimistic p-values, so use these tests instead.

Large samples: 
     With thousands of grains, a small departure gives p<0.05.
     Judge the plots and the skewness and kurtosis values alongside the p-values.

Likelihood comparison: 
     A higher log-likelihood for the log-normal than for the normal fit supports it as the better of the two.
     It doesn't prove the fit is good in absolute terms.
%}

%% Grain Boundary Analysis

%Calculate the grains/grain boundary data - uses a 2 degree threshold angle here
[grains_more, ebsd] = calcGrains(ebsd('indexed'), 'angle', 2*degree, 'minPixel', minPix);
%smooth the boundaries
grains_more = smoothBoundary(grains_more, 5);

%extract the boundary segments
gB_more=grains_more.boundary;
%extract the misorientation of these segments
mori_more = gB_more.misorientation;

%Plot the frequency histogram of the misorientation angle vs degree
figure
histogram(mori_more.angle./degree, 0:.5:65, 'Normalization', 'percentage')
xlim([0 65]);
xlabel('Misorientation angle (°)'); ylabel('Relative frequency (%)')

%plot the uncorrelated reference - this gives you a reference if none of
%the boundaries are special / or if you have a propensity of having a
%higher frequency of some boundaries that would be expected from a random
%Mackenzie like distribution

% Plot the angle distribution
figure   
plotAngleDistribution(calcMisorientation(ebsd(cs.mineral)),'resolution',0.5*degree); hold off

%plot the axis distribution - this can be useful to see if there are
%special grain boundary lattice rotation axes present

figure
plotAxisDistribution(mori_more, 'smooth')
mtexColorbar; mtexTitle('Boundary axis distribution')
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([0 30]) %this range has 1 = white
mtexColorbar

%% Analyze the twins - Sigma3, Sigma9, Sigma27
%
% This section will look to see if the grain boundaries belong to a special
% boundary set, using the coincident site lattice (CSL) information
%
% There are other boundary plots that you can explore:
% https://mtex-toolbox.github.io/BoundaryPlots.html

csl3 = CSL(3, cs);
csl9 = CSL(9, cs);
csl27 = CSL(27, cs);

%criteria for belonging to a twin - use Brandon criteria

thresh_HAGB=15*degree; %from dislocation model (cubic)
bran3=thresh_HAGB/sqrt(3);
bran9=thresh_HAGB/sqrt(9);
bran27=thresh_HAGB/sqrt(27);

%find those boundaries which belong to these criteria
isSig3 = angle(mori_more, csl3) < bran3;
isSig9 = angle(mori_more, csl9) < bran9;
isSig27 = angle(mori_more, csl27) < bran27;

gB_HAGB = gB_more(mori_more.angle > thresh_HAGB);
gB_LAGB = gB_more(mori_more.angle <= thresh_HAGB);
gB_all  = gB_more(mori_more.angle > 0);

gBtwin3 = gB_more(isSig3);
gBtwin9 = gB_more(isSig9);
gBtwin27 = gB_more(isSig27);

%Now plot a figure with these boundary types
colorset = [0.93 0.69 0.13;    % LAGB
    0.00 0.45 0.74;    % HAGB
    0.85 0.33 0.10;    % Sigma3
    0.49 0.18 0.56;    % Sigma9
    0.47 0.67 0.19];   % Sigma27

%plot the grain boundary map overlaid with the quality map
figure
plot(ebsd, ebsd.prop.PatternQuality); hold on; colormap('gray');
caxis([0.5 0.9])
% plot(gB_more, 'lineColor', 'k', 'lineWidth', 0.1) %add a light black line for all the boundaries

plot(gB_LAGB, 'lineColor', colorset(1,:), 'lineWidth', 2, 'DisplayName', 'LAGB')
plot(gB_HAGB, 'lineColor', colorset(2,:), 'lineWidth', 2, 'DisplayName', 'HAGB')
plot(gBtwin3, 'lineColor', colorset(3,:), 'lineWidth', 2, 'DisplayName', '\Sigma3')
plot(gBtwin9, 'lineColor', colorset(4,:), 'lineWidth', 2, 'DisplayName', '\Sigma9')
plot(gBtwin27, 'lineColor', colorset(5,:), 'lineWidth', 2, 'DisplayName', '\Sigma27')

lgd=legend;
lgd.Location="southeast";
hold off


%calculate the grain boundary lengths and plot a graph
tot_length=sum(gB_all.length);

fraction_HAGB=100*sum(gB_HAGB.length)./tot_length;
fraction_LAGB=100*sum(gB_LAGB.length)./tot_length;
fraction_sig3=100*sum(gBtwin3.length)./tot_length;
fraction_sig9=100*sum(gBtwin9.length)./tot_length;
fraction_sig27=100*sum(gBtwin27.length)./tot_length;

labels = {'LAGB (<=15°)','HAGB (>15°)', '\Sigma3', '\Sigma9', '\Sigma27'};
values = [fraction_LAGB, fraction_HAGB, fraction_sig3, fraction_sig9, fraction_sig27];

figure
bar1 = bar(categorical(labels, labels), values, 0.6);   % keeps the label order
bar1.FaceColor = 'flat';
bar1.CData=colorset;

ylabel('Fraction of total boundary length (%)')
title('Grain boundary fractions')
ylim([0, max(values)*1.15])
grid on; box on

% value labels above the bars
text(1:numel(values), values, compose('%.1f%%', values), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom')

%% Plot - Polefigure (ODF)

% compute the ODF
% odf = calcDensity(ebsd(mineral_name).orientations);
% You could also change/fix the half width - compare this different ODF
odf = calcDensity(ebsd('indexed').orientations,'halfwidth',5*degree);

% specify direction or plane - specify direction or plane 
h1=Miller(0,0,1,cs,'hkl'); % e.g. {001} 
h2=Miller(0,1,1,cs,'hkl'); % e.g. {011} 
% h3=Miller(1,1,1,cs_1,'uvw'); % e.g. <001> 
% you can plot UVW, instead of HKL - where UVW = direction information, and
% HKL = pla
h3=Miller(1,1,1,cs,'hkl'); % e.g. {001}

% plot 
figure;
% plot the pole figure representation of the ODF (eangle = equal angle)
plotPDF(odf,h1,'projection','eangle');

% plot multiple - use a blue-red figure, and select the same range for each
% (this may not be the best practice, due to symmetry issues - but it can
% be helpful)

figure;
plotPDF(odf,[h1,h2,h3],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white

%% Repeat this PF and add lines over the top to indicate the regions

figure;
plotPDF(odf,[h1,h2,h3],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
plotPDF(odf, [h1,h2,h3], 'contour', -1:0.5:3, 'lineColor', 'black', ...
    'lineWidth', 2, 'ShowText', 'on')
hold off

%% (Uncorrelated) Misorientation Distribution Function Analysis
%
% Plot the uncorrelated misorientation distribution
% see https://mtex-toolbox.github.io/MisorientationDistributionFunction.html
%
% Are the orientations in this data set entirely random?
%
% You can learn about Mackenzie distributions, 
% e.g. from Mason and Schuh (2009) Acta Mat
%
% https://linkinghub.elsevier.com/retrieve/pii/S1359645409003140

%first calculate the MDF
mdf = calcMDF(odf);

%Plot results

%First plot the axis
figure;
plotAxisDistribution(mdf)
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([0 2]) %this range has 1 = white

%Next plot the angle - and overlay this with the uniform ODF/Mackenzie plot
figure;
plotAngleDistribution(mdf)
hold on
plotAngleDistribution(ebsd(mineral_name).CS,ebsd(mineral_name).CS)
hold off
legend('data MDF','uniform ODF')

%end of script

%% Launch off ideas
%
% You may be interested in the "selecting grains" tutorial which is part of
% the main MTEX documentation: https://mtex-toolbox.github.io/SelectingGrains.html
%
% You could also increase your analysis of the texture, which can include the
% advanced tutorial using aluminum. Many of the ideas in that script can be
% attached to this body of work.
%
% Additionally, you might like to look at the evidence associated with
% deformation, recovery and recrystallization - which is found in the
% DeformedNi example


% %% Archive the script 
% %
% % copy this script/m file over, for archival purposes
% %
% % Note this will only work when the script is run, 
% % and not when 'run and advance is used'
% 
% mf_long=mfilename('fullpath');
% [file_pathm,file_namem,file_extm]=fileparts(mf_long);
% mf_start=[mf_long '.m'];
% mf_end=fullfile(resultsdir,[file_namem '.m']);
% try
%     copyfile(mf_start,mf_end)
% catch
%     warning('m file not saved, likely due to spaces in the file name');
% end