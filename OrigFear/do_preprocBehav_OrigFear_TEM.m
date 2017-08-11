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
  operantfolder freezefolder aggbehavfile nexfile

if isempty(ratT);   info_origfear;   end

%% create waitbar & preallocate cells to aggregate event structures

wb = waitbar(0,'Preparing to preprocess behavioral data for all rats');

events = cell(size(ratT,1),numel(phases));  % plural for aggregate cells

%% import freezing data



%% import operant behavioral data (barpressing or nosepoking)
% open each raw ABET export file, extract relevant meta-data, & restructure
% operant data into FieldTrip-usable format

listing = dir([operantfolder '*.csv']);

for fn = 1:numel(listing)
  filename = [listing(fn).folder filesep listing(fn).name];
  % numerical columns read as double (%f),	text columns as categorical (%C)
  formatSpec = {'%f','%f','%C','%C','%C','%f','%f', ...   % event info
    '%C','%f','%C','%f','%C','%f','%C','%f','%C','%f'};   % Arg Name/Value pairs
  ds = datastore(filename, 'TextscanFormats',formatSpec);
  tt = tall(ds);
  header = importCSVfilehdr_TEM(filename, ds.NumHeaderLines-1);  % last 1 is variable names, included in ds
  
  %% extract relevant info from header
  
  r = find(strncmp(header.AnimalID,cellstr(num2str(ratT.ratnums)),3));
  p = find(strncmp([LFPfolder num2str(ratT.ratnums(r)) filesep header.Filename], ...
    nexfile(r,:,1), numel(LFPfolder)+19));   % match filenames
  if isempty(r) || isempty(p)
    error('unable to identify file automatically')
  end
  
  event = [];   % singular for individual log files
  event.type      = string
%   event.sample    = expressed in samples, the first sample of a recording is 1
%   event.value     = number or string
%   event.offset    = expressed in samples
%   event.duration  = expressed in samples
%   event.timestamp = expressed in timestamp units, which vary over systems (optional)
  
end

end