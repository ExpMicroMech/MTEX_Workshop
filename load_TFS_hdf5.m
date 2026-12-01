function [ebsd_original,dataset_header]=load_TFS_hdf5(file_name,file_folder)
% [ebsd_original,dataset_header]=load_TFS_hdf5(file_name,file_folder)
%
% Loads a Thermo Fisher Scientific HDF5 file 
% (e.g. as collected used a TruePix system)
%
% Inputs:
% file_name = the HDF5 file name, without the .hdf5 extension
% file_folder = folder containing the file
%
% Outputs:
% ebsd_original = an EBSD file compatable with MTEX 7.2
% dataset_header = header information about the data
%
% Ben Britton, 2026
% adapter from related loaders
%
% Use at your own risk, etc.

warningOn=1;

fset_fileformat='.hdf5';

h5_original=fullfile(file_folder,[file_name fset_fileformat]);

%check file exists
if exist(h5_original,'file') ~= 2
    if warningOn==1
        error([h5_original ' can not be found'])
    end
end



% load data - main file (inc. pattern matched if present)
[ebsd_original,dataset_header,opt]= loadEBSD_tfs_hdf5(h5_original,warningOn);



end


function [ebsd,EBSDheader,opt] = loadEBSD_tfs_hdf5(fname,warningOn,varargin)


all = h5info(fname);

% task: find all groups called EBSD, therein header and PHASE
EBSD_index = {};
Aquisition_index = {};
PM_index = {};

n = 1;
p = 1; 
%search for EBSD data
for i = 1:length(all.Groups) %parent groups
    if ~isempty(all.Groups(i).Groups) %subgroups - looking for site
        if contains(all.Groups(i).Name,'Site')
            for j=1:length(all.Groups(i).Groups) %
                if contains(all.Groups(i).Groups(j).Name,'EBSD')
                    EBSD_index{n} = [i j];
                    n = n+1;
                elseif contains(all.Groups(i).Groups(j).Name,'Acquisition')
                    Aquisition_index{n} = [i j];
                    p = p+1;
                end
            end
        end
    end
end

%blah Acquisition

k=1; %assume one site exists in the export
EBSD_dataset = all.Groups(EBSD_index{k}(1)).Groups(EBSD_index{k}(2));

%read this EBSD site info
for i = 1:length(EBSD_dataset.Groups) %parent groups
    if ~isempty(EBSD_dataset.Groups(i).Name) %subgroups - looking for site
        if contains(EBSD_dataset.Groups(i).Name,'MapData')
            MapData_Index = i;
        elseif contains(EBSD_dataset.Groups(i).Name,'Info')
            MapInfo_Index = i;
        elseif contains(EBSD_dataset.Groups(i).Name,'Phase')
            PhaseInfo_Index = i;
        end
    end
end

%read the acquisition information and add this to the header
EBSD_extheader = all.Groups(Aquisition_index{k}(1)).Groups(Aquisition_index{k}(2));


EBSD_data = EBSD_dataset.Groups(MapData_Index);
Header_data = EBSD_dataset.Groups(MapInfo_Index);


% read all EBSD map data
EBSDdata = struct;
for thing = 1:length(EBSD_data.Datasets)
    sane_name = regexprep(EBSD_data.Datasets(thing).Name,' |-|,|:|%|~|#','_');
    EBSDdata.(sane_name)=double(h5read(fname,[EBSD_data.Name '/' EBSD_data.Datasets(thing).Name]));
end

% read EBSD header data
EBSDheader = struct;
for thing = 1:length(Header_data.Datasets)
    sane_name = regexprep(Header_data.Datasets(thing).Name,' |-|,|:|%|~|#','_');
    content=double(h5read(fname,[Header_data.Name '/' Header_data.Datasets(thing).Name]));
    
    if any(size(content) ~=1) & isnumeric(content)
        content = reshape(content,1,[]);
    end
    EBSDheader.(sane_name) = content;
end

for thing= 1:length(EBSD_extheader.Datasets) 
    sane_name = regexprep(EBSD_extheader.Datasets(thing).Name,' |-|,|:|%|~|#','_');
    content=double(h5read(fname,[EBSD_extheader.Name '/' EBSD_extheader.Datasets(thing).Name]));

    if any(size(content) ~=1) & isnumeric(content)
        content = reshape(content,1,[]);
    end
    EBSDheader.(sane_name) = content;
end

% Read the phase information
EBSDphases = struct;
phases = EBSD_dataset.Groups(PhaseInfo_Index(k));

CS{1}='notIndexed';

for phaseN = 1:length(phases.Groups)

    phase_name=phases.Groups(phaseN).Name;
    fslash_loc=strfind(phase_name,'/');
    phase_num=str2num(phase_name(fslash_loc(end)+1:end));

    pN = ['phase_' num2str(phaseN)];


    EBSDphases.(pN)= struct;
    for j = 1:length(phases.Groups(phaseN).Datasets)
        sane_name = regexprep(phases.Groups(phaseN).Datasets(j).Name,' |-|,|:|%|~|#','_');
        content = h5read(fname,[phases.Groups(phaseN).Name '/' phases.Groups(phaseN).Datasets(j).Name]);
        EBSDphases.(pN).(sane_name) = content;
    end

    %remove underscores
    phase_name_no_und=char(EBSDphases.(pN).Name);
    score_loc=strfind(phase_name_no_und,'_');
    phase_name_no_und(score_loc)='-';

    % the angle comes in single precision. make sure something
    % sufficiently close to 90 resp. 120 does not end up with
    % rounding errors instead of using the 'force' option

    langle = double(EBSDphases.(pN).LatticeAngles');
    % if pN=='phase_1'
    %     EBSDphases.(pN).Space_Group=192;
    % else
    % end
    csm = crystalSymmetry('SpaceId',EBSDphases.(pN).SpaceGroupNumber);
    if strcmp(csm.lattice,'trigonal') | strcmp(csm.lattice,'hexagonal')
        langle(isnull(langle-2/3*pi,1e-7))=2/3*pi;
    else
        langle(isnull(langle-pi/2,1e-7))=pi/2;
    end

    CS{phase_num} = crystalSymmetry('SpaceId',EBSDphases.(pN).SpaceGroupNumber, ...
        double(EBSDphases.(pN).LatticeParameters'),...
        'Mineral',phase_name_no_und);%%             langle,...
    %             'X||a*','Y||b', 'Z||C');
end

% write out first EBSD dataset
rc = rotation.byEuler(double(EBSDheader.DCStoSCS*degree)); % what definition? Bunge?
phase = EBSDdata.Phase;
opt=struct;

% read some fields
EBSD_fieldnames=fieldnames(EBSDdata);

num_fields=size(EBSD_fieldnames,1);
for n = 1: num_fields
    s=EBSDdata.(EBSD_fieldnames{n});
    if size(s,2) == 1 && size(s,1) == numel(phase)
        try
            opt.(EBSD_fieldnames{n})=s;
        catch
        end

    end
end

%not put the Euler angles in the options too, and structure better
if isfield(EBSDdata,'EulerAngles')
    opt.euler1=EBSDdata.EulerAngles(1,:,:);
    opt.euler2=EBSDdata.EulerAngles(2,:,:);
    opt.euler3=EBSDdata.EulerAngles(3,:,:);

    opt.euler1=opt.euler1(:);
    opt.euler2=opt.euler2(:);
    opt.euler3=opt.euler3(:);

    EBSDdata.euler1=opt.euler1;
    EBSDdata.euler2=opt.euler2;
    EBSDdata.euler3=opt.euler3;

    EBSDdata=rmfield(EBSDdata,'EulerAngles');
end

%make the Pattern centre fit properly
if isfield(EBSDdata,'PatternCenter')
    opt.PCx=EBSDdata.PatternCenter(1,:,:);
    opt.PCy=EBSDdata.PatternCenter(2,:,:);
    opt.PCz=EBSDdata.PatternCenter(3,:,:);

    opt.PCx=opt.PCx(:);
    opt.PCy=opt.PCy(:);
    opt.PCz=opt.PCz(:);

    EBSDdata=rmfield(EBSDdata,'PatternCenter');
end

%make the fields all column vectors

EBSD_fieldnames=fieldnames(EBSDdata);
for n=1:length(EBSD_fieldnames)
    s=EBSDdata.(EBSD_fieldnames{n});
    EBSDdata.(EBSD_fieldnames{n})=s(:);
end

[XGrid_pix,YGrid_pix]=meshgrid([0:EBSDheader.MapWidth-1],[0:EBSDheader.MapHeight-1]);

XGrid_beam=XGrid_pix*EBSDheader.StepSize*1E6; %in um
YGrid_beam=YGrid_pix*EBSDheader.StepSize*1E6; %in um
YGrid_beam=flipud(YGrid_beam); %flips the y axis, as we have a cartesian axis for analysis

XGrid_beam=XGrid_beam.';
YGrid_beam=YGrid_beam.';
XGrid_pix=XGrid_pix.';
YGrid_pix=YGrid_pix.';

OPT_fieldnames=fieldnames(opt);
for n=1:length(OPT_fieldnames)
    s=opt.(OPT_fieldnames{n});
    opt.(OPT_fieldnames{n})=s(:);
end

HDR_fieldnames=fieldnames(EBSDdata);
opt_size=size(opt.euler1,1);

for n=1:length(HDR_fieldnames)
    fielddata=EBSDdata.(HDR_fieldnames{n});

    if size(fielddata,1) == opt_size
        opt.(HDR_fieldnames{n})=fielddata;
    end

end

try
    opt.x=XGrid_beam(:);
    opt.y=YGrid_beam(:);
    opt.z=0*YGrid_beam(:);

    EBSDdata.XGrid_pix=XGrid_pix(:);
    EBSDdata.YGrid_pix=YGrid_pix(:);
    EBSDdata.XGrid_beam=XGrid_beam(:);
    EBSDdata.YGrid_beam=YGrid_beam(:);
catch
    error('Beam Positions Not Loaded - was this a pattern match file?')
end
rot = rotation.byEuler([EBSDdata.euler1 EBSDdata.euler2 EBSDdata.euler3]*degree);

if contains(getMTEXpref('version') ,'mtex-7')
    ebsdtemp = EBSD([opt.x,opt.y],rot,phase,CS,opt,'unitCell',calcUnitCell([opt.x,opt.y]));
else
    ebsdtemp = EBSD(rot,phase,CS,opt,'unitCell',calcUnitCell([opt.x,opt.y]));
end

% ebsdtemp.opt.Header = EBSDheader;

ebsd = ebsdtemp;

end