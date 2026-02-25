%% DESCRIPTION
% Assemble OSHD data into NetCDF in Surfex forcing format 
% 
% CREATED 
% GM, march 2023
% 
% EDITED
% GM, sept 2024, adapt to glacier project
% to do: Convert to function, with area, yeartag, paths and coors as
% arguments
% 
% NOTE
% Parsed cosmo files were processed manually on oshdcluster5, copy locally
% for this step

%% FILE AND PATH DEFS + SOME MANUAL STUFF
% ok, we need a few sources of infos: 
% netcdf template forcing from SURFEX
 
yeartag = '2016-17'; 
areas = {'GALE'; 'GSIL'; 'GRHO'; 'GFIN'; 'GGRI'; 'GCLA'; 'GPER'};%
areas = {'GARG'};%

nc_tmpl_file = 'FORCING_test_2d.nc'; 


% GET DATA STRUCTURE FROM TEMPLATE AND LUS
% create handle to obtain info on target netcdf file
ncex = netcdf.open(nc_tmpl_file,'NC_NOWRITE');
% get the dimensions and add to target
format = netcdf.inqFormat(ncex); 
[ndims,nvars,ngatts,unlimdimid] = netcdf.inq(ncex); 

for a = 1:length(areas)

area = areas{a}; 
nc_out_file  = ['X:\Temp_Giulia\METEO_GLACIERPROJECT\FORCING_oshd_' area '_' yeartag '.nc']; 
lus_file = ['H:\PD_ETHZ\GLAMOS_modelling\data_prep\' area '_LUS_2025_250.mat']; 
data_path = ['X:\Temp_Giulia\METEO_GLACIERPROJECT\' area '_' yeartag]; 

nc_out_file  = ['FORCING_oshd_' area '_' yeartag '.nc']; 
lus_file = [area '_LUS_2025_250.mat']; 
data_path = ['D:\METEO_DATA\OSHD2SURFEX\' area '_' yeartag]; 



% inspect target dimensions from LUS 
load(lus_file);
xsz = landuse.ncols; 
ysz = landuse.nrows; 

% CREATE TARGET FILE AND STRUCTURE
% create handle to target netcdf file
cmode = netcdf.getConstant('NETCDF4');
cmode = bitor(cmode,netcdf.getConstant('CLASSIC_MODEL'));
ncid  = netcdf.create(nc_out_file,cmode); 

% get info on the time dimension
load(fullfile(data_path,'tstamp.mat'))
tsstr = num2str(tvec(1)); 
tunit = ['hours since ' tsstr(1:4) '-' tsstr(5:6) '-' tsstr(7:8) ' ' tsstr(9:10) ':00:00'];
hr_array = 0:length(tvec)-1;

% create dimensions 
dimlength = [netcdf.getConstant('NC_UNLIMITED'),1,ysz,xsz]; 
for dx = 1:ndims
    [dimname, dimlen] = netcdf.inqDim(ncex,dx-1); 
    netcdf.defDim(ncid,dimname,dimlength(dx));
end 

% create variables
for vx = 1:nvars
    [varname,xtype,dimids,natts] = netcdf.inqVar(ncex,vx-1); 
    varid = netcdf.defVar(ncid,varname,xtype,dimids);
    [noFillMode,fillValue] = netcdf.inqVarFill(ncex,varid); 
    netcdf.defVarFill(ncid,varid,noFillMode,fillValue)
    % create attributes
    for ax = 1:natts
        attname = netcdf.inqAttName(ncex,varid,ax-1);
        [axtype,attlen] = netcdf.inqAtt(ncex,varid,attname); 
        if strcmp(varname,"time") && strcmp(attname,"units")
            attrvalue = tunit;
        else 
            attrvalue = netcdf.getAtt(ncex,varid,attname);
        end
        netcdf.putAtt(ncid,varid,attname,attrvalue,axtype);
    end 
end 

add_vars = ["Wind_DIR_WN","Wind_WN","Precip_COSMO","LWdown_abvterr"]; 

att2 = ["wind direction, downscaled using WindNinja", ...
        "wind speed, downscaled using WindNinja", ...
        "total precipitation, COSMO, uncorrected", ...
        "downwelling longwave radiation, above terrain"]; 

att3 = ["deg", "m/s", "kg/m2/s","W/m2"];  

att4 = ["wind_from_direction", ...
        "wind_speed", ...
        "precipitation_flux", ...
        "surface_downwelling_longwave_flux_in_air"]; 

% add meteo variables that are provided in addition to what I gave to
% antoine (the standard surfex forcing)
% windninja wind speed and direction
% cosmo precipitation without correction
% longwave radiation above terrain
% potentially OI rainfall data 

% create additional variables
for vx = 1:length(add_vars)
    varname = char(add_vars(vx)); 
    xtype = 5; 
    dimids = [3,2,0]; 
    natts = 4; 
    varid = netcdf.defVar(ncid,varname,xtype,dimids);
    noFillMode = false;
    fillValue = -9999999; 
    netcdf.defVarFill(ncid,varid,noFillMode,fillValue)
    netcdf.putAtt(ncid,varid,'_FillValue',-9999999,5)
    netcdf.putAtt(ncid,varid,'long_name',char(att2(vx)),2)
    netcdf.putAtt(ncid,varid,'units',char(att3(vx)),2)
    netcdf.putAtt(ncid,varid,'standard_name',char(att4(vx)),2)
end 

netcdf.close(ncid)

% ASSEMBLE DATA AND PUT INTO NC FILE
% now comes the fun part, these variables need to be filled...
ncid = netcdf.open(nc_out_file,'WRITE'); 

% assemble data corresponding to all variables
% 'y': vector of y coordinates, tbd because attributes currently missing
% 'x': vector of x coordinates, dito
% xx and yy: from LUS file
vid = netcdf.inqVarID(ncid,'x'); 
data{vid+1} = [landuse.xllcorner+landuse.cellsize/2:landuse.cellsize:landuse.xllcorner+landuse.cellsize*xsz-landuse.cellsize/2]';
vid = netcdf.inqVarID(ncid,'y'); 
data{vid+1} = [landuse.yllcorner+landuse.cellsize/2:landuse.cellsize:landuse.yllcorner+landuse.cellsize*ysz-landuse.cellsize/2]';

% 'time': hours since start date
% TO BE ADAPTED 
tid = netcdf.inqVarID(ncid,'time'); 
data{tid+1} = hr_array'; 

% 'ZS': elevation, take from landuse
vid = netcdf.inqVarID(ncid,'ZS'); 
data{vid+1} = permute(landuse.dem,[2 1]);

% 'aspect', 'slope': external function from Tobias' script
% TO BE ADAPTED - check that the formats match
vid = netcdf.inqVarID(ncid,'aspect'); 
data{vid+1} = permute(landuse.aspect,[2 1]);
vid = netcdf.inqVarID(ncid,'slope'); 
data{vid+1} = permute(landuse.slope,[2 1]);

% 'massif_number': put ones
vid = netcdf.inqVarID(ncid,'massif_number'); 
data{vid+1} = ones(xsz,ysz);

% meteo variables directly taken from FSM
metvar_lst_surfex = ["PSurf", "Tair", "Wind_DIR","Wind","Rainf","Snowf","LWdown","DIR_SWdown","SCA_SWdown","HUMREL","Precip_COSMO","LWdown_abvterr"]%,"Wind_DIR_WN","Wind_WN",]; 
metvar_lst_cosmo = ["pail", "taic", "wnds", "wnsc", "rnfx", "snfx","lwtr","sdri","sdfd","rhus","prcs","lwrc","wndd","wnsd"]; 
% consider adding a comment on data source

for mvx = 1:length(metvar_lst_surfex)
    svar = metvar_lst_surfex(mvx); 
    cvar = metvar_lst_cosmo(mvx);
    vid = netcdf.inqVarID(ncid,svar); 
    tmpdata = load(fullfile(data_path,cvar + ".mat"));
    if strcmpi(cvar,"rnfx") || strcmpi(cvar,"snfx") || strcmpi(cvar,"prcs")
        tmpdata.data = tmpdata.data./3600;  % convert rain and snow sums to rates
    end 
    data{vid+1} =  permute(tmpdata.data,[2 1 3]);
end 

% 'Qair': convert from rel. humidity
eps = 0.622; e0 = 610.78; Tm = 273.15; 
tmpdata = load(fullfile(data_path,"rhus" + ".mat"));
rhus = tmpdata.data; 
tmpdata = load(fullfile(data_path,"taic" + ".mat"));
taic = tmpdata.data; 
tmpdata = load(fullfile(data_path,"pail" + ".mat"));
pail = tmpdata.data; 
clear tmpdata
Tc = taic - Tm;
es = e0*exp(17.5043*Tc ./ (241.3 + Tc));
Qs = (rhus./100).*eps.*es ./ pail;
vid = netcdf.inqVarID(ncid,'Qair'); 
data{vid+1} = permute(Qs,[2 1 3]);

% ZREF, UREF set at 5m and 1.5m in example, check what is expected here. 
vid = netcdf.inqVarID(ncid,'ZREF'); 
data{vid+1} = 10*ones(xsz,ysz);
vid = netcdf.inqVarID(ncid,'UREF'); 
data{vid+1} = 10*ones(xsz,ysz);

% 'CO2air': constant value
vid = netcdf.inqVarID(ncid,'CO2air'); 
data{vid+1} = 0.00062*ones(xsz,ysz,length(tvec));

% 'FRC_TIME': constant value
vid = netcdf.inqVarID(ncid,'FRC_TIME_STP'); 
data{vid+1} = 3600;

% 'LAT', 'LON': to be created from LUS file
% center of grid cells 
lon_ch1903 = landuse.xllcorner+landuse.cellsize/2:landuse.cellsize:landuse.xllcorner+landuse.cellsize*xsz-landuse.cellsize/2; 
lat_ch1903 = [landuse.yllcorner+landuse.cellsize/2:landuse.cellsize:landuse.yllcorner+landuse.cellsize*ysz-landuse.cellsize/2]'; 
lon_mat = repmat(lon_ch1903,ysz,1);
lat_mat = repmat(lat_ch1903,1,xsz); 
lon_wgs = comp_longitude(lon_ch1903,lat_ch1903);
lat_wgs = comp_latitude(lon_ch1903,lat_ch1903);
vid = netcdf.inqVarID(ncid,'LAT'); 
data{vid+1} = permute(lat_wgs,[2,1]);
vid = netcdf.inqVarID(ncid,'LON'); 
data{vid+1} = permute(lon_wgs,[2,1]);

% write data into netcdf
for vid = 1:length(data)
    if ~isempty(data{vid})
        if vid == tid+1
            netcdf.putVar(ncid,vid-1, 0, length(tvec) ,data{vid}) 
        else 
            netcdf.putVar(ncid,vid-1,data{vid})  
        end
   end
end 

% tbd if some global attributes should be added...
netcdf.close(ncid); 


end 



