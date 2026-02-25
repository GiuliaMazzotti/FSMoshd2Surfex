% DESCRIPTION
% Script to assemble daily FSM results FOR SUB-CANOPY RADIATIONS
% from OSHD system for use with Surfex/MEB/Crocus
% Created by GM, feb 2025, started from copy of Parse_fsm_results.m as template
% Note that paths used here now better reflect the current loaction of
% these runs that paths used in earlier scripts...

% PATH DEFS 
cpath = "W:\MODEL_DATA_FSM\FSM_HS_2023\OUTPUT_GRID_0250"; 
subpath = "RESULTS_24h_";  
out_path = "D:\MODEL_DATA_FSM\OSHD2SURFEX\DVXA_all"; 

% Crop file 
lus_file = "H:\PD_CEN\FSM-Surfex-scripts\BAFU_LUS_0250_2023a_DVXA.mat"; 

% Load crop file / inspect target dimensions 
load(lus_file); 
[irow,icol] = ind2sub(size(landuse.is_domain),find(landuse.is_domain)); 
ys = min(irow); ye = max(irow);
xs = min(icol); xe = max(icol); 
crop = landuse.is_domain(ys:ye,xs:xe); 
xsz = size(crop,2); ysz = size(crop,1); 

% Find files & vars
tiles = ["for"];
vars = ["swsc","lwsc"]; 

% Prep output
mkdir(out_path); 
tvec = []; % save time vect
% Loop through everything to create the datasets
for t = 1:length(tiles)
    tile = tiles(t);
    files = dir(cpath + "\" + subpath + tile + "\MODELDATA*"); 
    for v = 1:length(vars)
        var = vars(v); 
        alldata = []; 
        for f = 1:length(files)
            if str2double(files(f).name(11:22)) > 202308310600
                break
            end 
            if v == 1 && t == 1
                tvec = cat(1,tvec,str2double(files(f).name(11:22))); 
            end 
            tmpdata = load(fullfile(files(f).folder,files(f).name),var); 
            if f == 1
                % get metadata 
                fsmout.name = tmpdata.(var).name; 
                fsmout.unit = tmpdata.(var).unit; 
                fsmout.source = tmpdata.(var).source; 
            end
            % crop and append 
            dataclip = tmpdata.(var).data(ys:ye,xs:xe); 
            alldata = cat(3,alldata,dataclip);
            clear tmpdata
        end 
        fsmout.data = alldata; 
        % save 
        if v == 1
            save(out_path +  "\tstamp.mat","tvec")
        end 
        save(out_path +  "\" + var + "_" + tile + ".mat",'-struct',"fsmout")
        disp("end processing " + var + "_" + tile + " at " + datestr(now))
        clear fsmout
    end 
end 



