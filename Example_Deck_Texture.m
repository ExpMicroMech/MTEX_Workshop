%% Demonstration code for advanced texture analysis
% Ben Britton (2026)
%
% Department of Materials Engineering, University of British Columbia
%
% W: expmicromech.com
% W: emlab.mtrl.ubc.ca
% E: ben.britton@ubc.ca
%
% Code uses a wrought aluminum data set, which has elongated grains
% 
% Original data was collected by Sanjith Cumarasurier
%
% Important parts of this code have been adapted from work by: 
% Sanjith Cumarasurier, Ruth Birch, and Yixin Wang
%
% Code can be adapted for your own use for other data sets
%
% Use at your own risk, etc. etc.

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
%load the AL data - this is from a TFS system
file1_name='aluminum_texture';
file1_folder='C:\Users\benja\OneDrive\Documents\GitHub\MTEX_Workshop\Data';

[ebsd_original,dataset_header]=load_TFS_hdf5(file1_name,file1_folder);

% Preferences
setMTEXpref('xAxisDirection','east');      %TFS
setMTEXpref('zAxisDirection','outofplane'); %TFS

disp('EBSD data has been loaded');

%Some extra settings that you wish to use
mb_length = 100; %micro bar length for plots - this will be discussed later

%prepare the data - 
% I usually duplicate the loaded data, so you can get back to it if you need
ebsd=ebsd_original;
ebsd=ebsd.gridify; %make the data fit exactly on a grid, as this speeds up compute

%font size
setMTEXpref('FontSize',12)

%% Create a Results folder
% 
% make a results folder if needed
% this code is set up to save results to a folder for you, 
% and to copy the final script so you can re-run this analysis for your data set when you want 

%create a results folder
file1_name_us=file1_name;
file1_name_us(strfind(file1_name_us,' '))='_';

resultsdir=fullfile(cd,'results',file1_name_us);
if isfolder(resultsdir) == 0; mkdir(resultsdir); end


%% Microstructure Plotting - Pattern Quality

%Let us plot a very simple figure - the Band Contrast
%
% Band Contrast tells us about the EBSD pattern quality (it's the sharpness
% of the bands vs the average pattern) and it can show the microstructure
% without indexing the phase/grain orientations

figure; %create a new figure
plot(ebsd,ebsd.prop.PatternQuality); %plot the ebsd.prop.Band_Contrast data, and use the 'ebsd' container to give it useful information, e.g. shape and size
colormap('gray'); %set the colormap of this to be grayscale

%% Data Extraction (Phase Name)
%
% select the mineral name
% phase 1 details 
mineral_name=ebsd.mineralList{2};   % phase name - use the 2nd, as the 1st is the not indexed phase
cs=ebsd(mineral_name).CS;           % crystal symmetry
ipfKey=ipfTSLKey(cs);               % color key - alternative: ipfHSVKey(cs_1)

%% Microstructure Plotting - Phase
%
% this will be very boring for a single phase

figure;
plot(ebsd,ebsd.phase); %here it will give you a warning in the command window, you can ignore this

%% Microstructure Plotting - Crystal Orientation Maps (IPF)
%
% These maps are provide the EBSD-based orientation data, plotted using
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
% %now plot the three IPF colored maps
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

%% Look at the quality of the data

%These are the TFS metrics:
%
%Pattern Quality = height of Hough/Radon Peaks above the background, 
%                  peaks used for indexing
%                  high value = good
%
%Surface Quality = the log-power spectral density using FFT of the pattern, 
%                  tells you about image sharpness
%                  high value = good
%
%MEC             = the (median) number of electrons/pixel counted in the pattern
%                  can be used to filter, e.g. if you have holes or edges
%                  high value = brighter signal
%
%Index Quality   = how well bands in the indexed solution match the raw data
%                  poor values could be due to the wrong phase, lattice
%                  strain, or the wrong pattern centre model
%                  high value = good

%Here we create a simple histogram of these plots, to aid you selecting threshold values

figure;
tiledlayout(2,2);
nexttile;
histogram(ebsd.prop.PatternQuality(:),100,'Normalization','Percentage');
xlabel('Pattern Quality');
ylabel('Frequency, %');
title('Histogram of Pattern Quality');

nexttile;
histogram(ebsd.prop.SurfaceQuality(:),100,'Normalization','Percentage');
xlabel('Surface Quality');
ylabel('Frequency, %');
title('Histogram of Surface Quality');

nexttile;
histogram(ebsd.prop.MEC(:),100,'Normalization','Percentage');
xlabel('Median Electron Counts (MEC)');
ylabel('Frequency, %');
title('Histogram of MEC');

nexttile;
histogram(ebsd.prop.IndexQuality(:),64,'Normalization','Percentage');
xlabel('Index Quality');
ylabel('Frequency, %');
title('Histogram of Index Quality');

%% Filter the data

%We use simple filters, you can build these out to be more
%complicated using standard matlab down select, or AND/OR statements.

threshold_pq=0.4; %select a suitable value, only points above this value will be used
threshold_sq=0.4; %select a suitable value, only points above this value will be used

%filter the data to only have a good pattern quality - 
% turns the points below this threshold to not indexed
ebsd_filtered = ebsd;
ebsd_filtered(ebsd.prop.PatternQuality < threshold_pq).phase = 0;
ebsd_filtered(ebsd.prop.SurfaceQuality < threshold_sq).phase = 0;

%Note that this may not change too many points, because lots of the points
%with a low threshold may already be in the non indexed (phase = 0) group

%show these two maps
figure;
plot(ebsd,ebsd.phase,'micronbar','off')
title('Original')

nextAxis
plot(ebsd_filtered,ebsd_filtered.phase,'micronbar','off')
title('Filtered')

nextAxis
plot(ebsd,ebsd.phase-ebsd_filtered.phase,'micronbar','off')
title('Difference')

%% Calc the ODFs and plot
odf_halfwidth=5; %in degrees

%Create a list of the miller indices for the common three planes for cubic
%pole figure plots
h001 = Miller(0,0,1,cs,'hkl'); % {100}
h011 = Miller(0,1,1,cs,'hkl'); % {110}
h111 = Miller(1,1,1,cs,'hkl'); % {111}

%calculate the ODF - use a 5 degree half width 
% (this number is important, and can vary some of your texture analysis methods)
odf_original=calcDensity(ebsd_filtered('indexed').orientations,'halfwidth',odf_halfwidth*degree);

% Update the o labels to give the data with respect to the collected
% frame. Data was collected with RD//X and ND//Y

pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Z], {'RD', 'ND', 'TD'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

%plot the texture
figure;
plotPDF(odf_original,[h001,h011,h111],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
plotPDF(odf_original, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
    'lineWidth', 2, 'ShowText', 'on')
hold off
title('Original Data')

%Calculate the texture Index
textureIndex=norm(odf_original)^2; %value 1 = random texture, anything higher is a stronger texture
textureEntropy=entropy(odf_original); 

fprintf('ODF Half Width:   %2.1f \nTexture Index:    %.2f \nTexture Entropy: %.2f \n', [odf_halfwidth textureIndex textureEntropy])
%For more about these characteristics - https://mtex-toolbox.github.io/ODFCharacteristics.html

%% Rotate the Texture
%
% Al deformation literature has a typical expectation for a pole figure
% 
% To showcase how we do this, and the fact that matrix rotation depends on
% the order of operations, we will do this in two steps and check our
% working along the way
%
% After we have broken it into two steps, we can show how to do this is one
% step
%
% Then finally, we will also do this via the EBSD (and not via the ODF)
% data, in case you want to do some texture labelling etc.

%% Texture rotation - STEP 1
% 
% Starting:
% X//RD, Y//ND, Z//TD
%
% STEP 1:
% Rotate about RD // X, 
% so that ND points out of the page, and TD will now point downwards
%
% Our result should have:
% X/RD, Z//ND, -Y//RD 

rotX90 = rotation.byAxisAngle(xvector, 90*degree);

% Check: where do the axes go?
r_x0=xvector; r_x1=rotX90 * r_x0;
r_y0=yvector; r_y1=rotX90 * r_y0;
r_z0=zvector; r_z1=rotX90 * r_z0;

fprintf('\n');
disp('Check the axis rotation (original --> R1)')
fprintf('\n');
disp('Rotation check: Xr = X, Yr = Z, and Zr = -Y');
fprintf('X_orig = [%.2f %.2f %.2f]  -->  X_rotated = [%.2f %.2f %.2f]\n', ...
    r_x0.x, r_x0.y, r_x0.z, r_x1.x, r_x1.y, r_x1.z);
fprintf('Y_orig = [%.2f %.2f %.2f]  -->  Y_rotated = [%.2f %.2f %.2f]\n', ...
    r_y0.x, r_y0.y, r_y0.z, r_y1.x, r_y1.y, r_y1.z);
fprintf('Z_orig = [%.2f %.2f %.2f]  -->  Z_rotated = [%.2f %.2f %.2f]\n', ...
    r_z0.x, r_z0.y, r_z0.z, r_z1.x, r_z1.y, r_z1.z);

% Rotate the EBSD map positions and the orientations together
odf_rot = rotate(odf_original, rotX90);

pf_labels = @(varargin) text([vector3d.X, -vector3d.Y vector3d.Z], {'RD', 'TD', 'ND'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

%plot the texture
figure;
plotPDF(odf_rot,[h001,h011,h111],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
plotPDF(odf_rot, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
    'lineWidth', 2, 'ShowText', 'on')
hold off
title('ODF Rotated about X, 90 degrees Data')

%% STEP 2 - Next Rotation, about Z

% Starting:
% X//RD, Y//ND, Z//TD
%
% STEP 1, via a rotation about X results in:
% X/RD, Z//ND, -Y//RD 
%
% STEP 2, using the result from step 1
% rotate this update set of axes about Z
% this results in:
%
% Z// ND (out of page), Y//RD (upwards), X//TD (left to right) 


rotZ90 = rotation.byAxisAngle(zvector, 90*degree);

% Check: where do the axes go?
r_x2=rotZ90 * r_x1;
r_y2=rotZ90 * r_y1;
r_z2=rotZ90 * r_z1;

fprintf('\n');
disp('Check the axis rotation (R1 --> R2)')
fprintf('\n');
disp('Rotation check: Xr2 = X, Yr2 = Z, and Zr2 = -Y');
fprintf('X_rotated = [%.2f %.2f %.2f]  -->  X_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_x1.x, r_x1.y, r_x1.z, r_x2.x, r_x2.y, r_x2.z);
fprintf('Y_rotated = [%.2f %.2f %.2f]  -->  Y_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_y1.x, r_y1.y, r_y1.z, r_y2.x, r_y2.y, r_y2.z);
fprintf('Z_rotated = [%.2f %.2f %.2f]  -->  Z_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_z1.x, r_z1.y, r_z1.z, r_z2.x, r_z2.y, r_z2.z);

%help the reader out

fprintf('\n');
disp('Check the axis rotation (Original --> Final, R2)')
fprintf('\n');
disp('Original: X//RD, Y//ND, Z//TD')
disp('Final: X//TD, Z//ND, Y//RD')

fprintf('\n');
disp('Rotation check: X  = RD , Y  = ND, and Z  = TD');
disp('Rotation check: X2 = TD , Y2 = RD, and Z2 = ND');
fprintf('X = [%.2f %.2f %.2f]  -->  X_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_x0.x, r_x0.y, r_x0.z, r_x2.x, r_x2.y, r_x2.z);
fprintf('Y = [%.2f %.2f %.2f]  -->  Y_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_y0.x, r_y0.y, r_y0.z, r_y2.x, r_y2.y, r_y2.z);
fprintf('Z = [%.2f %.2f %.2f]  -->  Z_rotated2 = [%.2f %.2f %.2f]\n', ...
    r_z0.x, r_z0.y, r_z0.z, r_z2.x, r_z2.y, r_z2.z);

pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Z], {'TD', 'RD', 'ND'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

odf_rot2 = rotate(odf_rot, rotZ90);

%plot the texture
figure;
plotPDF(odf_rot2,[h001,h011,h111],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
plotPDF(odf_rot2, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
    'lineWidth', 2, 'ShowText', 'on')
hold off
title('ODF Rotated about X-90, and then Z-90')

%% STEP 1 and 2 combined - for ODF

%Put these two rotations together (faster for your code, and includes a visual check)
pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Z], {'TD', 'RD', 'ND'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

odf_rotated = rotate(odf_original, ...
    rotation.byAxisAngle(zvector, 90*degree)*rotation.byAxisAngle(xvector, 90*degree));

%plot this texture - good to check!
figure;
plotPDF(odf_rotated,[h001,h011,h111],'projection','eangle');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
plotPDF(odf_rotated, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
    'lineWidth', 2, 'ShowText', 'on')
hold off
title('ODF Rotated')

%% STEP 1 and 2 combined - for EBSD

% Rotation of EBSD data, then calculation of the ODF
% 
% We are going to rotate the orientation for every pixel in the EBSD map
% We will leave their spatial locations the same
% 
% This enables use to extract texture components, using a misorientation
% threshold for the expected crystal orientations for specific
% microstructural events/processes
% 
% We can use this rotated EBSD (orientation data only) to construct the ODF
% again, if we need, and this means we do not have to do the rotations
% separately

ebsd_rotated = rotate(ebsd_filtered, ...
    rotation.byAxisAngle(zvector, 90*degree)*rotation.byAxisAngle(xvector, 90*degree), ...
    'KeepXY'); %we are going to keep the spatial frame of the data, but just rotate the orientations

odf_rotated_e=calcDensity(ebsd_rotated('indexed').orientations,'halfwidth',odf_halfwidth*degree);

% %plot this texture
% figure;
% plotPDF(odf_rotated_e,[h001,h011,h111],'projection','eangle');
% mtexColorMap blue2red
% mtexColorbar('title','mrd')
% setColorRange([-1 3]) %this range has 1 = white
% hold on
% plotPDF(odf_rotated, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
%     'lineWidth', 2, 'ShowText', 'on')
% hold off
% title('ODF from Rotated EBSD Orientation Data')

% %%
% % This code does the full IPF set, which is what should be usually done
% % ipfKey = ipfHSVKey(ebsd(mineral_name)); %we can use the HSV key, if we like
% ipfKey = ipfTSLKey(ebsd_rotated(mineral_name)); %use the TSL key
% 
% %now we repeat this for Y and Z
% ipfKey.inversePoleFigureDirection = vector3d.X; colors_X = ipfKey.orientation2color(ebsd_rotated(mineral_name).orientations); 
% ipfKey.inversePoleFigureDirection = vector3d.Y; colors_Y = ipfKey.orientation2color(ebsd_rotated(mineral_name).orientations);
% ipfKey.inversePoleFigureDirection = vector3d.Z; colors_Z = ipfKey.orientation2color(ebsd_rotated(mineral_name).orientations);
% 
% %now plot the three IPF colored maps
% f1=figure;
% 
% plot(ipfKey)
% nextAxis; plot(ebsd_rotated(mineral_name),colors_X,'micronbar','off'); title('IPF-TD');
% nextAxis; plot(ebsd_rotated(mineral_name),colors_Y,'micronbar','off'); title('IPF-RD');
% nextAxis; plot(ebsd_rotated(mineral_name),colors_Z,'micronbar','off'); title('IPF-ND');
% 
% %add in the micronbar & axis key
% mP = getappdata(gca,'mapPlot');
% sB = scaleBar(mP, 'um','Length',mb_length, 'SBBackgroundColor', 'k', 'SBLineColor', 'w', ...
%     'SBBackgroundAlpha', 0.6, 'Location', 'sw','refFrame','off');


%% Texture Component Analysis
ss      = specimenSymmetry('mmm');

% Ideal component list - all of them
% assume that ND is along Z and RD is along Y
%
% Note this code calculates the components explicitly, the literature is a
% bit 'mixed' on the specifics of each of these components
%
% You can easily change these components, and define the orientations how
% you want...

% NOTE -    here we will define the fibres based upon 
%           the HKL and UVW of the fibres
%           You can also describe these in terms of Euler angles
%           Pick which analysis you want to use, and label it properly

%cube - % {001}<100> // {ND}<RD>
tex_cube = orientation.map(Miller(0,0,1,cs,'hkl'), zvector, Miller(1,0,0,cs,'uvw'), yvector); tex_cube.SS=ss;

%cube_ND - % {001}<310> // {ND}<RD>
tex_cube_ND = orientation.map(Miller(0,0,1,cs,'hkl'), zvector, Miller(3,1,0,cs,'uvw'), yvector); tex_cube_ND.SS=ss;

%cube_RD - % {013}<100> // {ND}<RD>
tex_cube_RD = orientation.map(Miller(0,1,3,cs,'hkl'), zvector, Miller(1,0,0,cs,'uvw'), yvector); tex_cube_RD.SS=ss;

%goss - % {011}<100> // {ND}<RD>
tex_goss = orientation.map(Miller(0,1,1,cs,'hkl'), zvector, Miller(1,0,0,cs,'uvw'), yvector); tex_goss.SS=ss;

%P - % {011}<122> // {ND}<RD>
tex_P_comp = orientation.map(Miller(0,1,1,cs,'hkl'), zvector, Miller(1,2,-2,cs,'uvw'), yvector); tex_P_comp.SS=ss;

%copper - % {112}<111> // {ND}<RD>
tex_copper = orientation.map(Miller(1,1,2,cs,'hkl'), zvector, Miller(1,1,-1,cs,'uvw'), yvector); tex_copper.SS=ss;

%brass - % {011}<211> // {ND}<RD>
tex_brass = orientation.map(Miller(0,1,1,cs,'hkl'), zvector, Miller(2,1,-1,cs,'uvw'), yvector); tex_brass.SS=ss;

%S - % {123}<634> // {ND}<RD>
tex_S_comp = orientation.map(Miller(1,2,3,cs,'hkl'), zvector, Miller(6,3,-4,cs,'uvw'), yvector); tex_S_comp.SS=ss;

%R - % {124}<211> // {ND}<RD>
tex_R_comp = orientation.map(Miller(1,2,4,cs,'hkl'), zvector, Miller(2,1,-1,cs,'uvw'), yvector); tex_R_comp.SS=ss;

% Note that the %{ type comment is a matlab way of commenting out a
% section, which you can fix by removing the oepning and closing bracket pair  %}

%{
% Define standard FCC planes in the pole figures we will look at
%
% Note this list is generated for texture component analysis in FCC
%
% Here we will want to observe a plane and a direction
% in cubic, the PF of {123} is the same as the PF for <123>
% in non cubic, you have to change 'hkl' to 'uvw'
%
% As the indices can be shuffled, due to the family sets, here we order
% them in increasing number for each of the indicies


h013 = Miller(0,1,3,cs,'hkl'); % {310}

h112 = Miller(1,1,2,cs,'hkl'); % {112}

h122 = Miller(1,2,2,cs,'hkl'); % {122}
h123 = Miller(1,2,3,cs,'hkl'); % {123}
h124 = Miller(1,2,4,cs,'hkl'); % {124}

h346 = Miller(3,4,6,cs,'hkl'); % {364}

%Check these components
% {hkl} // ND
% <uvw> // RD

figure;
plotPDF(tex_cube,[h001],'complete'); 
title('Cube {001}<100>');

figure;
plotPDF(tex_cube_ND,[h001 h013],'complete'); 
title('Cube ND {001}<310>');

figure;
plotPDF(tex_cube_RD,[h013 h001],'complete'); 
title('Cube RD {013}<100>');

figure;
plotPDF(tex_goss,[h011 h001],'complete'); 
title('Goss {011}<100>'); 

figure;
plotPDF(tex_P_comp,[h011,h122],'complete'); hold on;
title('P component {011}<122>')

figure;
plotPDF(tex_copper,[h112,h111],'complete'); 
title('Copper {112}<111>');

figure;
plotPDF(tex_brass,[h011,h112],'complete'); 
title('Brass {011}<211>'); 

figure;
plotPDF(tex_S_comp,[h123,h346],'complete'); 
title('S component {123}<634>');

figure;
plotPDF(tex_R_comp,[h124,h112],'complete'); 
title('R component {124}<211>');
%}

%{
% Texture components by Euler descriptions, for completeness
cs = crystalSymmetry('m-3m', [4.05 4.05 4.05], 'mineral', 'Aluminum');
ss = specimenSymmetry('orthorhombic');

% Name, {hkl}<uvw>, then one row of [phi1 Phi phi2] (degrees) per variant.
% Where the table gives "0/90" for phi2, both values are listed as variants.
comp = {
    'Cube',        '{001}<100>', [  0  0  0;  0  0 90]
    'Cube_RD',     '(013)<100>', [  0 22  0;  0 22 90]
    'Cube_ND',     '{001}<310>', [ 22  0  0; 22  0 90]
    'Cube_twin',   '{122}<212>', [ 27 48 27; 63 48 63]
    'Goss',        '{011}<100>', [  0 45  0;  0 45 90]
    'BR',          '{236}<385>', [ 80 31 35]
    'U',           '{258}<121>', [ 45 35 20]
    'R',           '{124}<211>', [ 53 36 60]
    'P',           '{011}<122>', [ 65 45  0; 65 45 90]
    'Q',           '{013}<231>', [ 45 15 10]
    };

%% Build the orientations
% tex.(name) is an orientation list holding all variants of the component.
tex = struct();
for k = 1:size(comp,1)
    e = comp{k,3} * degree;
    tex.(comp{k,1}) = orientation.byEuler(e(:,1), e(:,2), e(:,3), 'Bunge', cs, ss);
end

% Individual variables, using your naming (first variant of each component)
tex_cube    = tex.Cube(1);
tex_cube_RD = tex.Cube_RD(1);
tex_cube_ND = tex.Cube_ND(1);
tex_cube_tw = tex.Cube_twin(1);
tex_goss    = tex.Goss(1);
tex_BR      = tex.BR(1);
tex_U       = tex.U(1);
tex_R_comp  = tex.R(1);
tex_P_comp  = tex.P(1);
tex_Q       = tex.Q(1);
%}

%% Show all the texture components on the same figure

% This list is the complete list, but components R and S are very close
% names = {'Cube','CubeND','CubeRD','Goss','P','Copper','Brass','S','R'};
% comps = {tex_cube, tex_cube_ND, tex_cube_RD, tex_goss, tex_P_comp, ...
%     tex_copper, tex_brass, tex_S_comp, tex_R_comp};

%a reduced list you could use, as R and S are close (7.8 degrees)
names = {'Cube','CubeND','CubeRD','Goss','P','Copper','Brass','S'};
comps = {tex_cube, tex_cube_ND, tex_cube_RD, tex_goss, tex_P_comp, ...
    tex_copper, tex_brass, tex_R_comp};

%create some symbols for these
nc  = numel(comps);
cmap = lines(nc);
mark  = {'o','s','^','d','v','>','<','p','h'};

% Plot
figure

pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Z], {'TD', 'RD', 'ND'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

for k = 1:nc
    if k == 1
        plotPDF(comps{k}, [h001,h011,h111], 'complete', 'upper', ...
            'Marker', mark{k}, 'MarkerSize', 10, ...
            'MarkerFaceColor', cmap(k,:), 'MarkerEdgeColor', 'k', ...
            'DisplayName', names{k},'projection','eangle');
    else
        plotPDF(comps{k}, [h001,h011,h111], 'complete', 'upper', 'add2all', ...
            'Marker', mark{k}, 'MarkerSize', 10, ...
            'MarkerFaceColor', cmap(k,:), 'MarkerEdgeColor', 'k', ...
            'DisplayName', names{k},'projection','eangle');
    end
end

% Legend on one pole figure
ax = findobj(gcf, 'Type', 'axes');
legend(ax(end), 'show', 'Location', 'southoutside', 'NumColumns', 3)

%% Check how well separated the components are

% Go through the list and measure the separation to each, and report back
% the minimum value
%
% You can also look at the variable "sep" and see which components are
% causing issues - if you have left this as it is, 
% then R and S (components 8 and 9) are only 7.8 degrees apart

sep = inf(nc);
for i = 1:nc
    for j = i+1:nc
        sep(i,j) = angle(comps{i}, comps{j})/degree;
    end
end
fprintf('Smallest separation between two components: %.1f deg\n', min(sep(:)))

% You can re-add one of the components, (go back to the definition of the
% fibers)
%
% The separation value will impact what tolerance you can use when sorting
% the map by texture component

%% Analyze the texture components
%
% Take the EBSD data, and each of the expected texture components
% measure the misorientation of every point in the EBSD map against the
% component
%
% if the misorientation angle is less than the tolerance, assign this point
% to the texture component
%
% use this data to plot area fraction analysis, and re-create a
% microstructure map that is labeled by the texture fibers

texture_tolerance = 15; % degrees

tol = texture_tolerance*degree;

% Orientations of the indexed points
ebsdA = ebsd_rotated(mineral_name); %make sure you have the EBSD orientation data rotated into the correct frame
ori   = ebsdA.orientations;
ori.SS = ss;
N      = numel(ori);
Ntotal = numel(ebsdA); %use only the indexed points

% Angle of every point to every component (symmetry-aware)
ang_ebsd = zeros(N, nc);
for k = 1:nc
    ang_ebsd(:,k) = angle(ori, comps{k});
end
[minAng, idx] = min(ang_ebsd, [], 2);        % nearest component
idx(minAng > tol) = 0;                  % 0 = no component within tolerance

%  Area fractions (% of the whole map)
counts = accumarray(idx(idx>0), 1, [nc 1]);
pct    = 100*counts/Ntotal;
pctOther      = 100*sum(idx==0)/Ntotal;            % indexed but no component
pctNotIndexed = 100*(Ntotal - N)/Ntotal;           % not indexed

T = table(names', pct, 'VariableNames', {'Component','AreaPercent'});
T = [T; {'Other (indexed)', pctOther}; {'Not indexed', pctNotIndexed}];
disp(T)
fprintf('Total component fraction: %.1f %%\n', sum(pct))


% Histogram (bar chart) of area fraction

figure
b = bar(categorical(names, names), pct, 0.6);
b.FaceColor = 'flat'; b.CData = cmap;
ylabel('Area fraction of map (%)')
title(sprintf('Texture components (tolerance %g°)', texture_tolerance))
text(1:nc, pct, compose('%.1f%%', pct), 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom')
ylim([0, max(pct)*1.15 + eps]); grid on; box on

% EBSD map colored by component
figure
plot(ebsdA(idx==0), 'faceColor', [0.85 0.85 0.85], 'DisplayName', 'Other'); hold on
for k = 1:nc
    sel = (idx == k);
    if any(sel)
        plot(ebsdA(sel), 'faceColor', cmap(k,:), 'DisplayName', names{k});
    end
end
hold off
legend('show', 'Location', 'eastoutside')
title('Texture components on the EBSD map')

%% Calculate the volume fraction of the ODF
%
% This is like the last histogram, 
% but here we will 'forget' the spatial map exists, 
% and look at the fractions of the ODF for each of these texture components
% 
% Note: These numbers are going to be slightly larger, 
% as the ODF has a half width, whereas the EBSD data is discrete
% 
% Not all components grow equally, which is interesting...
%     (compare against the EBSD derived histogram)


odf_ortho=odf_rotated_e; %use the rotated ODF, based upon the EBSD map you will use
odf_ortho.SS=ss;
percent_comp=zeros(nc,1);

%calculate the volume fraction
for k = 1:nc
    percent_comp(k)=100 * volume(odf_ortho,comps{k},tol);
end

figure
b = bar(categorical(names, names), percent_comp, 0.6);
b.FaceColor = 'flat'; b.CData = cmap;
ylabel('ODF fraction (%)')
title(sprintf('ODF texture components (tolerance %g°, ODF halfwidth %g°)', [texture_tolerance odf_halfwidth]))
text(1:nc, percent_comp, compose('%.1f%%', percent_comp), 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom')
ylim([0, max(percent_comp)*1.15 + eps]); grid on; box on

%% Plot the ODFs and overlay the labels for the top 4 texture components
%
% Here we will plot the ODF of the data, as previously shown
% 
% And we include the labels for the top 4 texture fibres, 
% as automatically ranked

%plot the texture
figure;

pf_labels = @(varargin) text([vector3d.X, vector3d.Y vector3d.Z], {'TD', 'RD', 'ND'}, ...
    'BackgroundColor', 'w', 'tag', 'axesLabels', varargin{:});
setMTEXpref('pfAnnotations', pf_labels);

%This pole figure will look 'nicer' than the other ODF, as orthotropic
%sample symmetry has been included
figure;
plotPDF(odf_ortho,[h001,h011,h111],'projection','eangle','complete','upper');
mtexColorMap blue2red
mtexColorbar('title','mrd')
setColorRange([-1 3]) %this range has 1 = white
hold on
% plotPDF(odf_ortho, [h001,h011,h111], 'contour', -1:0.5:3, 'lineColor', 'black', ...
%     'lineWidth', 2, 'ShowText', 'on','complete')
hold off



components_overlay=4;

[sorted_percentcomp,ix]=sort(percent_comp,'descend');
hold on;
for n=1:components_overlay
    k=ix(n); %set the component number to the ranked order
    plotPDF(comps{k}, [h001,h011,h111], 'complete', 'upper', 'add2all', ...
        'Marker', mark{k}, 'MarkerSize', 10, ...
        'MarkerFaceColor', cmap(k,:), 'MarkerEdgeColor', 'k', ...
        'DisplayName', [sprintf(' %2.2f ',sorted_percentcomp(n)) '% ' names{k} ]);
end

% % Legend on one pole figure
% ax = findobj(gcf, 'Type', 'axes');
% legend(ax(end), 'show', 'Location', 'southoutside', 'NumColumns', 3)

% Note - this plot shows that the sample was not mounted perfectly, so the
% ideal texture components do not quite overlay - you can either re-do the
% experiment, or nudge the ideal texture components to overlay better
% (preferably informed by you knowing how the sample should be corrected
% - e.g. with fiducial markers)


%% ODF Texture Plot - Inverse pole figures
%
% this plot is included for completeness - it's not that useful for this Al
% example, but it may be useful if you have a grain limited sample
% 
% Here the call has been made separately, so you can rename the figures to
% put them with respect to the labelling you want

figure
n=nextAxis;
plotIPDF(odf_ortho, yvector, 'antipodal', 'contourf', 'minmax');   % 'minmax' labels min/max on each plot
mtexColorbar('title', 'mrd')
mtexColorMap('parula')
n.Title.String='RD';

n=nextAxis;
plotIPDF(odf_ortho, xvector, 'antipodal', 'contourf', 'minmax');   % 'minmax' labels min/max on each plot
mtexColorbar('title', 'mrd')
mtexColorMap('parula')
n.Title.String='TD';

n=nextAxis;
plotIPDF(odf_ortho, zvector, 'antipodal', 'contourf', 'minmax');   % 'minmax' labels min/max on each plot
mtexColorbar('title', 'mrd')
mtexColorMap('parula')
n.Title.String='ND';

%% ODF Texture Plot - Euler-space sections (Bunge, constant phi2)

figure
plot(odf_ortho, 'phi2', (0:5:90)*degree, 'contourf', 'minmax', 'resolution', 2.5*degree);
mtexColorbar('title', 'mrd')
mtexColorMap('parula')

% Put the phi2 angle in the title of every section
ax = findall(gcf, 'Type', 'axes');
ax = ax(end:-1:1);   % restore MTEX's creation order: increasing phi2

phi2_vals = (0:5:90)*degree;
for k = 1:numel(phi2_vals)
    title(ax(k), sprintf('\\phi_2 = %.0f^\\circ', phi2_vals(k)/degree), ...
        'Interpreter', 'tex');
end

%add in the markers
for k = 1:numel(comps)
    plot(comps{k}, 'add2all', 'Marker', mark{k}, 'MarkerSize', 5, ...
        'MarkerFaceColor', cmap(k,:), 'MarkerEdgeColor', 'k', ...
        'DisplayName', names{k});
end
% Legend on one pole figure
% ax = findobj(gcf, 'Type', 'axes');
% legend('show', 'Location', 'southoutside', 'NumColumns', 3)

%% Archive the script 
%
% copy this script/m file over, for archival purposes
%
% Note this will only work when the script is run, 
% and not when 'run and advance is used'

mf_long=mfilename('fullpath');
[file_pathm,file_namem,file_extm]=fileparts(mf_long);
mf_start=[mf_long '.m'];
mf_end=fullfile(resultsdir,[file_namem '.m']);
try
copyfile(mf_start,mf_end)
catch
    warning('m file not saved, likely due to spaces in the file name');
end