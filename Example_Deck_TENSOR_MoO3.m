%% Demonstration code single grain crystal orientation checking
% Uses TESCAN TENSOR SPED Data
%
% Ben Britton (2026)
%
% Department of Materials Engineering, University of British Columbia
%
% W: expmicromech.com
% W: emlab.mtrl.ubc.ca
% E: ben.britton@ubc.ca
%
% Code uses a MoO3 single crystal data set, collected using a TENSOR STEM instrument with SPED analysis
%
% Original data was collected by Rob Hooley (TESCAN)
%
% Code can be adapted for your own use for other data sets
%
% Use at your own risk, etc. etc.

clear; home; close all;
%% Input Variables

%Toolboxes
mtex_location='C:\Users\benja\OneDrive\Documents\MATLAB\mtex-7.2.0'; % update this
%% Load MTEX

%if MTEX loaded this doesn't matter
%if MTEX is not loaded, then this will be used to start MTEX up


%start mtex if needed
try EBSD;
catch
    run(fullfile(mtex_location,"startup.m"));
end

% plotting convention
setMTEXpref('xAxisDirection','east');
setMTEXpref('zAxisDirection','outofplane');

% --- Ensure that Pole Figure axis labels are X-Y-Z
pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Y], {'X', 'Y', 'Z'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

%% Specify File Names

% path to files
file1_folder = 'C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\data';
% which files to be imported
fname = [file1_folder '\MoO3-SingleMatch.ctf'];

%import the data
CS=loadCIF([file1_folder '\MoO3_Pnma_COD.cif']);
CS={CS,'Not Indexed'};

%load using the CTF interface in MTEX
ebsd = EBSD.load(fname,CS,'interface','ctf','EulerCorrection', rotation.byAxisAngle(yvector,0*degree));
ebsd.y=-ebsd.y;
ebsd=gridify(ebsd);

% NOTE this data has been imported using the conventions for this TENSOR
% data set, if you use a different CTF you want to sort out the convention
% yourself (verify a low symmetry crystal etc)
%
% You may find this paper useful:
%
% T. B. Britton, J. Jiang, Y. Guo, A. Vilalta-Clemente, D. Wallis, L. Hansen,
% A. Winkelmann, A.J. Wilkinson 
% Tutorial: Crystal orientations and EBSD — Or which way is up? 
%
% Materials Characterization (2016) 
% http://dx.doi.org/10.1016/j.matchar.2016.04.008

%% Plot the map data

figure;
plot(ebsd,ebsd.prop.bc); title('BC = Indexing Quality'); colormap('gray');
nextAxis;
plot(ebsd,ebsd.prop.bs); title('BS = Virtual STEM');
nextAxis;
plot(ebsd,ebsd.prop.mad); title('MAD = Orientation Reliability');
nextAxis;

%plot the X and Y position maps
plot(ebsd,ebsd.x); title('x'); axis on
colorbar
nextAxis
plot(ebsd,ebsd.y); title('y'); axis on
colorbar

%% Plot the X Y data together with microstructural images
% this is helpful to validate how the conventions are working

data_x=ebsd.x; 
data_y=ebsd.y; 

x_axis=data_x(1,:);
y_axis=data_y(:,1);
x_axis=x_axis(:);
y_axis=y_axis(:);

figure;
subplot(3,2,1);
data_bc=ebsd.prop.bc; 
imagesc(x_axis,y_axis,data_bc); axis equal; axis xy; axis tight; title('Indexing Quality'); colormap('gray');

subplot(3,2,2);
data_bs=ebsd.prop.bs; 
imagesc(x_axis,y_axis,data_bs); axis equal; axis xy; axis tight; title('Virtual STEM')

subplot(3,2,3);
data_mad=ebsd.prop.mad; 
imagesc(x_axis,y_axis,data_mad) ;axis equal; axis xy; axis tight; title('Orientation Relaibility')

subplot(3,2,5);

imagesc(x_axis,y_axis,data_x);axis equal; axis xy; axis tight; title('X position'); colorbar;

subplot(3,2,6);

imagesc(x_axis,y_axis,data_y);axis equal; axis xy; axis tight; title('Y position'); colorbar;

%% Plot the orientation data

crystal_sym=CS{1};
crystal_mineral=crystal_sym.mineral;

ebsd_filled=ebsd;

figure;

% Plot the IPF-colored microstructure maps, with the indexed area included

% colorKey = ipfHKLKey(crystal_sym);
colorKey = ipfTSLKey(crystal_sym);
colorKey.inversePoleFigureDirection = xvector;

plot(ebsd_filled(crystal_mineral),colorKey.orientation2color(ebsd_filled(crystal_mineral).orientations))
title('IPF-X');

nextAxis
colorKey.inversePoleFigureDirection = yvector;
plot(ebsd_filled(crystal_mineral),colorKey.orientation2color(ebsd_filled(crystal_mineral).orientations))
title('IPF-Y');

nextAxis
colorKey.inversePoleFigureDirection = zvector;
plot(ebsd_filled(crystal_mineral),colorKey.orientation2color(ebsd_filled(crystal_mineral).orientations))

title('IPF-Z');

%calculate the grains
[grains,ebsd_filled] = calcGrains(ebsd_filled('indexed'),'angle',10*degree);
%remove the single pixel grains
grains=grains(grains.numPixel>1);

%plot the X, Y and Z IPF scatter plots 
% (you can validate this against 3rd party software
nextAxis
nextAxis
plotIPDF(grains.meanOrientation,xvector,'markercolor','r','markeredgecolor','k');
title('X Orientation')
% hold on;
nextAxis
plotIPDF(grains.meanOrientation,yvector,'markercolor','g','markeredgecolor','k');
title('Y Orientation')
nextAxis
plotIPDF(grains.meanOrientation,zvector,'markercolor','b','markeredgecolor','k');
title('Z Orientation')

nextAxis;
plot(colorKey);

%% Plot the lattice vectors a, b and c - which can be useful to check things

figure;
plotPDF(grains(1).meanOrientation,Miller({1,0,0},{0,1,0},{0,0,1},'uvw',crystal_sym));

%% Plot crystal planes - these are the facet planes
figure
plotPDF(grains(1).meanOrientation,Miller({4,1,0},{0,0,1},{0,1,0},crystal_sym));


%% Plot the unit cell overlaid on the map
%
% here the faceting of the crystal is quite handy, as the crystal can be
% used to determine the unit cell orientation directly

g = Miller({0,0,1},crystal_sym);  
b = Miller({4,1,0},crystal_sym);  
s = Miller({0,1,0},crystal_sym);

N = [b,4*g,2*s];
cS = crystalShape(N);
gcent=grains(1).centroid;

scaling=0.5;


colorKey.inversePoleFigureDirection = zvector;

figure;
plot(ebsd_filled(crystal_mineral),colorKey.orientation2color(ebsd_filled(crystal_mineral).orientations))
title('IPF-Z');

plot(ebsd_filled(crystal_mineral),ebsd_filled(crystal_mineral).prop.bc,'micronbar','on');
colormap('gray');
hold on
plot(gcent.x,gcent.y,4,grains(1).meanOrientation* cS * scaling,'faceAlpha',0.5,'linewidth',2)

hold off
drawNow(gcm,'final')

xlim([min(unique(ebsd.x)),max(unique(ebsd.x))]);
ylim([min(unique(ebsd.y)),max(unique(ebsd.y))]);

