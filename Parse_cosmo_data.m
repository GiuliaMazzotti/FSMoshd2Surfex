%% DESCRIPTION
% Script to assemble meteo forcing from OSHD system for use with
% Surfex/MEB/Crocus
% 
% CREATED 
% GM, march 2023
% 
% EDITED
% GM, sept 2024, adapt to glacier project
% incorporate the different sites as loop because accessing the meteo data
% archive is the limiting step...
% to do: convert to function, add docus
% 
% NOTE
% While edited in my local git repo, this script is set up to run locally
% on oshdcluster5 because that's where the FSM results were located (and
% never transfered, huge data volume). it was run there locally from:
% 'D:\COSMO_DATA_GIULIA'
% Note on the OI: in this FSM run, the rnfx field was taken from COSMO
% directly; could add the OI fields by fetching them from I instead of the
% FSM results. For the snow field, this should make no difference

%% PATH DEFS & SETTINGS
% Period definition
date_start= '202109010600'; 
date_end = '202209010500'; 

area = 'GALE'; 
yeartag = [date_start(1:4) '-' date_end(3:4)]; 

% Path definition for meteo data from COSMO, constrain period
% cpath = 'K:\DATA_COSMO\OUTPUT_GRID_OSHD_0250\PROCESSED_ANALYSIS\COSMO_1EFA\'; 
cpath = 'I:\DATA_COSMO\OUTPUT_GRID_OSHD_0250\PROCESSED_ANALYSIS\COSMO_1EFA\'; 

% Path def for meteo data from FSM output
%fpath = 'D:\MODEL_DATA_FSM\FSM_HS\GRIDDED_RUNS_TO_STORE\OUTPUT_GRID_0250\RESULTS_01h_opn\'; 
%fpath = 'Z:\OSHD\FSM_RUNS\FSM_MAIN\FSM_HS\LATEST_00h_RUN\OUTPUT_GRID_0250\RESULTS_01h_opn\'; 
fpath = 'F:\FSM_FOR_GIULIA\FSM_HS\LATEST_00h_RUN\OUTPUT_GRID_0250\RESULTS_01h_opn'; 

% LUS file containing cropped ROI 
% lus_file = ['H:\PD_CEN\FSM-Surfex-scripts\BAFU_LUS_0250_2023a_' area '.mat']; 
% different to the former DVXA application, the glacier study areas are
% really cropped. so we need to edit the indexing as well...
lus_file = ['F:\FSM_FOR_GIULIA\' area '_LUS_2025_250.mat']; 

% this is the full LUS to do the indexing on 
lus_full_domain = 'D:\jim_operational\SOURCE\BAFU_LUS_0250_2024a.mat';

% Output of parsed data
out_path = ['D:\METEO_DATA_GIULIA\OSHD2SURFEX\' area '_' yeartag]; 

% PREP
% Load full domain lus
load(lus_full_domain);
landuse_oshd = landuse; 
xvec_full = landuse_oshd.xllcorner:landuse_oshd.cellsize:landuse_oshd.xllcorner+landuse_oshd.cellsize*(landuse_oshd.ncols-1);
yvec_full = landuse_oshd.yllcorner:landuse_oshd.cellsize:landuse_oshd.yllcorner+landuse_oshd.cellsize*(landuse_oshd.nrows-1);
clear landuse; 

% Load crop file / inspect target dimensions 
load(lus_file); 
% [irow,icol] = ind2sub(size(landuse.is_domain),find(landuse.is_domain)); 
% ys = min(irow); ye = max(irow);
% xs = min(icol); xe = max(icol); 
% crop = landuse.is_domain(ys:ye,xs:xe); 
% xsz = size(crop,2); ysz = size(crop,1); 

xs = find(xvec_full == landuse.xllcorner);
ys = find(yvec_full == landuse.yllcorner);

xe = sub_xllix+landuse.ncols-1;
ye = sub_yllix+landuse.nrows-1;

xsz = landuse.ncols; 
ysz = landuse.nrows; 

% Prep output
mkdir(out_path); 
tvec = []; % save time vect

% DATA FROM FSM OUTPUT 
file_list = dir(fpath); 
start_ix = find(contains({file_list.name},['MODELDATA_' date_start]));
end_ix = find(contains({file_list.name},['MODELDATA_' date_end]));
ixlst = start_ix:end_ix;  
vars = ["lwtr","snfx","rnfx"]; 

% Loop through everything to create the datasets
for v = 1:length(vars)
    var = vars(v); 
    alldata = []; 
    disp("start processing " + var + " at " + datestr(now))
    tic
    for i = 1:length(ixlst)
        f = ixlst(i); 
        if v == 1
            tvec = cat(1,tvec,str2double(file_list(f).name(11:22))); 
        end 
        tmpdata = load(fullfile(fpath,file_list(f).name),var); 
        if i == 1
              % get metadata 
              metvar.name = tmpdata.(var).name; 
              metvar.unit = tmpdata.(var).unit; 
              metvar.source = tmpdata.(var).source; 
        end
        % crop and append 
        dataclip = tmpdata.(var).data(ys:ye,xs:xe); 
        alldata = cat(3,alldata,dataclip);
        clear tmpdata
    end 
    metvar.data = alldata; 
    % save 
    save(fullfile(out_path,var + ".mat"),'-struct',"metvar")
    disp("end processing " + var + " at " + datestr(now))
    clear metvar
end 

% COSMO DATA
vars = ["sdfd","sdri","sdrd","lwrc","taic","wnds","wnsc","rhus","prcs","pail","wnsd","wndd"]; 

% Loop through everything to create the datasets
for v = 1:length(vars)
    var = vars(v); 
    alldata = []; 
    disp("start processing " + var + " at " + datestr(now))
    tic
    for t = 1:length(tvec)
        tstr = num2str(tvec(t));
        subdir = [cpath, tstr(1:4), '.', tstr(5:6)]; 
        files = dir(fullfile(subdir,'COSMODATA_*'));
        fix = find(contains({files.name},['COSMODATA_' tstr]));
        f = fix(end);
        if strcmpi(var,"tais") && (str2double(files(f).name(11:14)) < 2021 || (str2double(files(f).name(11:14)) == 2021 && str2double(files(f).name(15:16)) < 9))
           var = "taic"; 
        end 
        tmpdata = load(fullfile(files(f).folder,files(f).name),var); 
        if t == 1
            % get metadata 
            metvar.name = tmpdata.(var).name; 
            metvar.unit = tmpdata.(var).unit; 
            metvar.source = tmpdata.(var).source; 
        end
        % crop and append 
        dataclip = tmpdata.(var).data(ys:ye,xs:xe); 
        alldata = cat(3,alldata,dataclip);
        clear tmpdata
    end 
    metvar.data = alldata; 
    % save 
    if v == 1
        save(fullfile(out_path,'tstamp.mat'),'tvec')
    end 
    save(fullfile(out_path,var + ".mat"),'-struct',"metvar")
    toc
    disp("end processing " + var + " at " + datestr(now))
    clear metvar
end 


