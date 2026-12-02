%% Demonstration code for simple MTEX analysis
% Ben Britton (2026)
% Department of Materials Engineering, University of British Columbia
%
% Code uses a simple 'tricrystal' silicon data set for the initial analysis
%
% Code can be adapted for your own use for other data sets
%
% Use at your own risk, etc. etc.

clear;
home;
close all;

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
%
% h5oina file location - this will use the h5oina format, which can be
% extracted easily from Oxford Instruments Aztec/Crystal
% this is a preferred format from Oxford Instruments, as it contains lots
% of useful information within the container
%
% The full file format is documented here: https://github.com/oinanoanalysis/h5oina

% folder containing the data file
file1_folder='C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data'; %location where the data is stored
% the h5oina file
file1_name='Si_ThreeGrain'; %should be a h5oina file, do not add in the .h5oina file extension

%Some extra settings that you wish to use
file_dset='1'; %data set number of interest in the h5 file, if you don't know what this is leave it as '1'

mb_length = 10; %micro bar length for plots - this will be discussed later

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

%% Load h5oina data & create EBSD container

% Make a full file name
file1_full=fullfile(file1_folder,[file1_name '.h5oina']);
warningOn=0; % turn on/off warnings during loading

%Note that this loader is found in the workshop folder, if you have moved
%this 'getting started' to another place, then you should copy the load_h5oina_pm code to that folder as well
[ebsd_original,dataset_header,ebsd_patternmatched,h5_original,h5_patternmatch] = load_OI_h5oina(file1_name,file1_folder,warningOn);

%this is the EBSD 'container' we will work with for this demo
ebsd=ebsd_original;

ebsd=ebsd.gridify; %make the data fit exactly on a grid, as this speeds up compute


%% MTEX Plotting Preferences
% Set the plotting preferences - this has to be validated for your instrument
%
%this is set up for the pFIB and Oxford Instruments systems for the EM Lab AMBER-X at UBC, Vancouver
%
% emlab.mtrl.ubc.ca

setMTEXpref('xAxisDirection','east');           %aztec
setMTEXpref('zAxisDirection','outofPlane');     %aztec

%While we are here, we can add some other features we like as MTEX
%Preferences

%font size
setMTEXpref('FontSize',12)

%% Microstructure Plotting - Band Contrast

%Let us plot a very simple figure - the Band Contrast
%
% Band Contrast tells us about the EBSD pattern quality (it's the sharpness
% of the bands vs the average pattern) and it can show the microstructure
% without indexing the phase/grain orientations

figure; %create a new figure
plot(ebsd,ebsd.prop.Band_Contrast); %plot the ebsd.prop.Band_Contrast data, and use the 'ebsd' container to give it useful information, e.g. shape and size
colormap('gray'); %set the colormap of this to be grayscale

%% Data Extraction (Phase Name)
%
% select the mineral name
mineral_name=ebsd.CS.mineral;
% mineral_name='Silicon'; %you can hard code this instead if you want

%% Microstructure Plotting - Phase
%
% this will be very boring for a single phase

figure;
plot(ebsd); %here it will give you a warning in the command window, you can ignore this

%% Microstructure Plotting - Band Contrast + Phase
%
% Plot again with an overlay that includes the phases colored, and the band contrast overlaid
%
%to do this we first plot the band contrast map, and then we overlay the
%phase coloring but make that layer slightly transparent

figure;
plot(ebsd,ebsd.prop.Band_Contrast,'micronbar','off'); colormap('gray');
%here the 'micronbar','off' flag turns off the micronbar for this layer,
%you will have one included in the addition of the phase data (two lines later)

%now plot the phase data over the top, and make the 'faceAlpha' property transparent
hold on;
plot(ebsd('indexed'),'faceAlpha',0.3);

%now we are going to change the scale bar
mP = getappdata(gca,'mapPlot');

%with the reference frame
% sB = scaleBar(mP, 'um','Length',mb_length, 'SBBackgroundColor', 'k', 'SBLineColor', 'w', ...
%     'SBBackgroundAlpha', 0.6, 'Location', 'sw');

%without the reference frame, comment one of these out
sB = scaleBar(mP, 'um','Length',mb_length, 'SBBackgroundColor', 'k', 'SBLineColor', 'w', ...
    'SBBackgroundAlpha', 0.6, 'Location', 'sw','refFrame','off');

%to make this map easier to work with, we can move the phase name to the bottom right too
lgd=legend;
lgd.Location = 'southeast';

%% Microstructure Plotting - Crystal Orientation Maps (IPF)
%
% These maps provide the EBSD-based orientation data, plotted using
% coloring from an 'inverse pole figure' key

% First we compute the colorkey

% ipfKey = ipfHSVKey(ebsd(mineral_name)); %we can use the HSV key, if we like
ipfKey = ipfTSLKey(ebsd(mineral_name)); %use the TSL key

% now generate the IPF colour maps - you need to have 2x of these to
% uniquely describe a crystal orientation
% if you have all three, then this can be helpful sometimes too

%create the coloring for the EBSD data
ipfKey.inversePoleFigureDirection = vector3d.X; %sets the IPF reference direction, along X here
colors_X = ipfKey.orientation2color(ebsd(mineral_name).orientations); %extracts/calculates the colors with respect to this key

%now we repeat this for Y and Z
ipfKey.inversePoleFigureDirection = vector3d.Y;
colors_Y = ipfKey.orientation2color(ebsd(mineral_name).orientations);
ipfKey.inversePoleFigureDirection = vector3d.Z;
colors_Z = ipfKey.orientation2color(ebsd(mineral_name).orientations);

%now plot the three IPF coloured maps
f1=figure;

plot(ipfKey)

nextAxis
plot(ebsd(mineral_name),colors_X,'micronbar','off'); title('IPF-X')

nextAxis
plot(ebsd(mineral_name),colors_Y,'micronbar','off'); title('IPF-Y')

nextAxis
plot(ebsd(mineral_name),colors_Z,'micronbar','off'); title('IPF-Z');

%add in the micronbar & axis key
mP = getappdata(gca,'mapPlot');
sB = scaleBar(mP, 'um','Length',mb_length, 'SBBackgroundColor', 'k', 'SBLineColor', 'w', ...
    'SBBackgroundAlpha', 0.6, 'Location', 'sw','refFrame','on');

% Now we can automatically export this figure to a file
% 
% this can be done for every figure produced, 
% but we will only use it once for this demo code here

drawnow(); %updates the graphics engine to make sure it saves things properly
print(f1,fullfile(resultsdir,'Map_IPFs.png'),'-dpng','-r600');

%% Microstructure Plotting - Alternative
%
% Now that is the conventional way to think about this data
% but maybe we want something that's more intuitive to understand - especially for a 'few grain' map

% In this code, we will:
%
%   Plot the BC/phase map,
%   include grain boundaries, 
%   and plot the cubes at the centre of each grain

f2=figure;
plot(ebsd,ebsd.prop.Band_Contrast,'micronbar','off'); colormap('gray');
%here the 'micronbar','off' flag turns off the micronbar for this layer,
%you will have one included in the addition of the phase data (two lines later)
hold on;
plot(ebsd('indexed'),'faceAlpha',0.3);

% Calculate grains and grain boundaries
%see https://mtex-toolbox.github.io/GrainReconstruction.html
[grains,ebsd] = calcGrains(ebsd,'angle',10*degree); 
%clean out the small grains (single pixel)
grains=grains(grains.numPixel > 1);

%plot the grain boundaries
hold on
plot(grains.boundary,'linewidth',2,'lineColor','r')
hold off

%plot the crystal shapes
scaling = 10; % scale the crystal shape to have a nice size - about 10 um across, as per the step size of our data

%create the shapes and put them in the grain centroids
grain_centroids=grains.centroid;
cS = crystalShape.cube(ebsd(mineral_name).CS);

%plot these unit cells over the top
hold on
plot(grain_centroids.x,grain_centroids.y,50, grains.meanOrientation * cS * scaling,'DisplayName','UnitCells')

drawnow(); %updates the graphics engine to make sure it saves things properly
print(f2,fullfile(resultsdir,'Map_Alternative.png'),'-dpng','-r600');

%% Discrete Orientation Plotting - Pole Figure (1)
% 
% Now lets look at our crystal orientations in a discrete plot

%decide on the pole figures we want to look at

Miller_Set=[Miller(1,0,0,ebsd(mineral_name).CS) Miller(1,1,0,ebsd(mineral_name).CS) Miller(1,1,1,ebsd(mineral_name).CS)];

%plot planes as spots, and use a subset
drawnow();
figure
plotPDF(ebsd(mineral_name).orientations,Miller_Set)
%you can plot all - but this takes a while..
%plotPDF(ebsd(mineral_name).orientations,Miller_Set,'Points','all')

%% Discrete Orientation Plotting - Pole Figure (2)
%
% plot these on the regular PF, but use the IPF-X coloring
drawnow();
figure
plotPDF(ebsd(mineral_name).orientations,colors_X,Miller_Set)

%% Discrete Orientation Plotting - Inverse Pole Figure
%
% Plot the IPF orientation descriptions as a scatter, 
% overlaid with the X,Y, and Z color keys (so we can explore the IPF coloring properly)
% This is good to compare against the IPF-X,Y,Z spatial maps
%
% As an exercise - look at where the scatter plots (black clusters of
% points) on the IPF keys discretely cluster into three regions that change
% between IPF-X, IPF-Y, and IPF-Z representations
%
% You can see that the scatter that clusters around the cyan direction in
% IPF-X corresponds to the bottom right grain in the IPF-X
% microstructure map
% 
% Looking at the IPF-Y, this same region has a ~blue/grey coloring
% You can see this cluster of points in the IPF-Y color key, also in the
% IPF-Y region (the right hand most cluster, slightly away from the central
% white/pale lilac left hand lower grain)
%


ipfKey_x = ipfTSLKey(ebsd(mineral_name)); %use the TSL key
ipfKey_x.ipfDirection=xvector;

ipfKey_y = ipfTSLKey(ebsd(mineral_name)); %use the TSL key
ipfKey_y.ipfDirection=yvector;

ipfKey_z = ipfTSLKey(ebsd(mineral_name)); %use the TSL key
ipfKey_z.ipfDirection=zvector;

drawnow();
figure
plot(ipfKey_x)
hold on;
plotIPDF(ebsd(mineral_name).orientations,xvector,xvector,'MarkerColor','k')
title('IPF-X')

figure
plot(ipfKey_y)
hold on;
plotIPDF(ebsd(mineral_name).orientations,yvector,yvector,'MarkerColor','k')
title('IPF-Y')

figure
plot(ipfKey_z)
hold on;
plotIPDF(ebsd(mineral_name).orientations,zvector,zvector,'MarkerColor','k')
title('IPF-Z')

%Replot the three IPF coloured microstructure maps 
% so we can compare these directly

f1=figure;

nextAxis; plot(ebsd(mineral_name),colors_X,'micronbar','off'); title('IPF-X')
nextAxis; plot(ebsd(mineral_name),colors_Y,'micronbar','off'); title('IPF-Y')
nextAxis; plot(ebsd(mineral_name),colors_Z,'micronbar','off'); title('IPF-Z');

% Side note:
% If you want to conduct a 'stretch exercise' you can change the colorkey to
% ipfHSVKey (instead ipfTSLKey) and you will see that the colors of each of
% the grains will vary, especially near the centre of the colorkey
%
% This is why we need a colorkey for each IPF plot, as the colorkeys change
% between vendors etc.

%% Microstructure Mapping - Grain and Twin Boundaries
%
% Sometimes we want to explore whether any of these boundaries are
% considered 'special'
%
% in a FCC & Diamond Cubic, there is the Sigma-3 boundary
% this is the 60*degree <111> boundary
% similar to the atomic packing of:  ABC AB C BA CAB
% where that middle 'C' is the twin plane

% Use the grain data to extract the grain boundaries
gB   = grains.boundary(mineral_name,mineral_name); %calculate the boundaries of the mineral-mineral

%from this, calculate the subset of grain boundaries boundaries which belong to the sigma 3 group
csl3 = CSL(3, ebsd.CS);                          % ideal Sigma 3 misorientation
gB3  = gB(angle(gB.misorientation, csl3) < 15/sqrt(3)*degree); % brandon criteron deviation = 15 degrees (HAGB->LAGB) / sqrt(sigma number)

%this calculation finds the subset of boundaries which have a
%misorientation between the grainboundary angle of that particular
%boundary, and the target grain boundary (i.e. sigma 3 misorientation)

% Now plot the data
figure;
plot(ebsd,ebsd.prop.Band_Contrast,'micronbar','off'); colormap('gray');
%here the 'micronbar','off' flag turns off the micronbar for this layer,
%you will have one incldued in the addition of the phase data (two lines later)
hold on;
plot(ebsd('indexed'),'faceAlpha',0.3);
%plot the grain boundaries
hold on
plot(gB, 'lineColor', 'blue', 'linewidth', 3, 'DisplayName', 'GBs')
plot(gB3, 'lineColor', 'red', 'linewidth', 3, 'DisplayName', 'CSL 3')
hold off

%add the unit cells
hold on
plot(grain_centroids.x,grain_centroids.y,50, grains.meanOrientation * cS * scaling,'FaceColor','grey','DisplayName','UnitCells')
hold off


%% save the data to the results folder - try to exclude graphics

vars = whos;
cls = string({vars.class});
keep = ~startsWith(cls, 'matlab.graphics') & ...
    ~startsWith(cls, 'matlab.ui') & ...
    ~contains(cls, 'Figure') & ...
    ~contains(cls, 'mtexFigure');
varNames = {vars(keep).name};
clear cls keep vars

save(fullfile(resultsdir,'GettingStarted.mat'), varNames{:})

%you can load the data via, 'load'

%end of main script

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
% copyfile(mf_start,mf_end)
% catch
%     warning('m file not saved, likely due to spaces in the file name');
% end