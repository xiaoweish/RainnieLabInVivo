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

%% import freezing data



%% import operant behavioral data (barpressing or nosepoking)
% open each raw ABET export file, extract relevant meta-data, & restructure
% operant data into FieldTrip-usable format

listing = dir([operantfolder '*.csv']);
headers = cell(size(listing));
events = cell(size(ratT,1),numel(phases));  % plural for aggregate cells

for fn = 1:numel(listing)
  filename = [listing(fn).folder filesep listing(fn).name];
  % numerical columns read as double (%f),	text columns as categorical (%C)
  formatSpec = {'%f','%f','%C','%C','%C','%f','%f', ...   % event info
    '%C','%f','%C','%f','%C','%f','%C','%f','%C','%f'};   % Arg Name/Value pairs
  ds = datastore(filename, 'TextscanFormats',formatSpec);
  tt = tall(ds);
  headers{fn} = importCSVfilehdr_TEM(filename, ds.NumHeaderLines-1);  % last 1 is variable names, included in ds
  
  %% extract relevant info from header
  
  r = find(strncmp(headers{fn}.AnimalID,cellstr(num2str(ratT.ratnums)),3));
  p = find(strncmp([LFPfolder num2str(ratT.ratnums(r)) filesep headers{fn}.Filename], ...
    nexfile(r,:,1), numel(LFPfolder)+19));   % match filenames
  if isempty(r) || isempty(p)
    if strcmp(headers{fn}.Filename,'203_091209_0001.plx, , ')
      warning('skipping 3rd extinction session for 203')
      continue
    end
    error('unable to identify file automatically')
  end
  
  %% organize events by FieldTrip convention (see ft_read_event)
  
  evttypes = gather(categories(tt.Item_Name));
  evtcnts = gather(countcats(tt.Item_Name));
  evttypes = table(evttypes(contains(evttypes,'#')), ...  % all in/output devices (lever or nosepoke, tone, pellet dispenser, Plexon bits & strobe, etc.)
    evtcnts(contains(evttypes,'#')), 'VariableNames',{'Name','Count'});
  event = struct('type',cell(sum(evttypes.Count),1), ...   % singular for individual log files
    'sample',cell(sum(evttypes.Count),1), 'value',cell(sum(evttypes.Count),1), ...
    'offset',cell(sum(evttypes.Count),1), 'duration',cell(sum(evttypes.Count),1), ...
    'timestamp',cell(sum(evttypes.Count),1));
  ei = 0;   % starting event index
  for et = 1:size(evttypes,1)
    tmpevt = gather(tt(tt.Item_Name == evttypes.Name{et},:));   % gather upfront - these tables aren't big enough to worry about memory issues
    [event(ei+(1:evttypes.Count(et))).type] = deal(evttypes.Name{et});
    tmp = mat2cell(round(tmpevt.Evnt_Time*fsLFP) + 1, ones(evttypes.Count(et),1));
    [event(ei+(1:evttypes.Count(et))).sample] = deal(tmp{:});
    tmp = cellstr(tmpevt.Evnt_Name);
    nargs = max(tmpevt.Num_Args);
    for n = 1:nargs
      tmp = join([tmp cellstr(tmpevt.(['Arg' num2str(n) '_Name'])) ...
        cellstr(num2str(tmpevt.(['Arg' num2str(n) '_Value'])))], ' | ');
    end
    [event(ei+(1:evttypes.Count(et))).value] = deal(tmp{:});
    tmp = mat2cell(zeros(evttypes.Count(et),1),ones(evttypes.Count(et),1));
    [event(ei+(1:evttypes.Count(et))).offset] = deal(tmp{:});
    tmp = mat2cell(ones(evttypes.Count(et),1),ones(evttypes.Count(et),1));
    [event(ei+(1:evttypes.Count(et))).duration] = deal(tmp{:});
    tmp = mat2cell(round(tmpevt.Evnt_Time*fsSpk) + 1, ones(evttypes.Count(et),1));
    [event(ei+(1:evttypes.Count(et))).timestamp] = deal(tmp{:});
    % update last row before starting next event type
    ei = ei + evttypes.Count(et);
  end   % for each event type
  
  %% aggregate with other files
  
  if isempty(events{r,p})   % no other files have shared the same metadata
    events{r,p} = event;
  else  % one or more previous files shared this metadata
    keyboard  % figure out how to merge them
  end
    
end   % for each file in directory

end   % function