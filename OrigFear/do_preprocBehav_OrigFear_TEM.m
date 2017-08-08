function do_preprocBehav_OrigFear_TEM()
% DO_PREPROCBEHAV_ORIGFEAR_TEM loads freezing and operant behavioral data
%
%   Loads freezing and barpressing/nosepoking data from .csv files and parses
%   them into FieldTrip structures (ft_datatype_raw and/or timelock?)
%
%   Depends on global variables defined in info_origfear.
%
% written 8/8/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases ...
  intervals blkedges blknames mainblocks blksof7names expected regions ...
  operantfolder freezefolder aggbehavfile

%% create waitbar

wb = waitbar(0,'Preparing to preprocess behavioral data for all rats');

%% import freezing data



%% import operant behavioral data (barpressing or nosepoking)
% open each raw ABET export file, extract relevant meta-data, & restructure
% operant data into FieldTrip-usable format

listing = dir([operantfolder '*.csv']);

for fn = 1:numel(listing)
  filename = [listing(fn).folder filesep listing(fn).name];
  ds = datastore(filename);
  header = importCSVfilehdr_TEM(filename, 1, ds.NumHeaderLines-1);  % last 1 is variable names, included in ds
  tt = tall(ds);
end

end