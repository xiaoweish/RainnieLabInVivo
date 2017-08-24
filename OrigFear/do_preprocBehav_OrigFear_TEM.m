function do_preprocBehav_OrigFear_TEM()
% DO_PREPROCBEHAV_ORIGFEAR_TEM loads freezing and operant behavioral data
%
%   Loads freezing and barpressing/nosepoking data from .csv files and parses
%   them into FieldTrip structures (ft_datatype_raw and event, respectively)
%
%   Depends on global variables defined in info_origfear.
%
% written 8/8/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder figurefolder ratT fsLFP fsSpk stimuli phases ...
  intervals blkedges blknames mainblocks blksof7names expected regions ...
  operantfolder freezefolder nexfile LFPfolder

if isempty(ratT);   info_origfear;   end

%% create waitbar & preallocate cells to aggregate event structures

wb = waitbar(0,'Preparing to preprocess behavioral data for all rats');

%% import 2nd batch's freezing data from Excel file

FSexportfolder = [freezefolder 'RawDataExports' filesep];
[NewBatchOldFear_03sBinPercent,header] = importFSfile_TEM(...
  [FSexportfolder '2015_oldfear_0_3sBinPercent.xlsx']);
binCenters = 0.15:0.3:0.3*(size(NewBatchOldFear_03sBinPercent,2)-9);

%% loop through each row

comptime = nan(size(NewBatchOldFear_03sBinPercent,1),1);
esttime = 0.25;   % nanmean(comptime);

for rn = 1:size(NewBatchOldFear_03sBinPercent,1)
  %% update waitbar
  st = tic;
  waitbar(rn/size(NewBatchOldFear_03sBinPercent,1), wb, ...
    ['reformating freezing data from row ' num2str(rn) ' of ' ...
    num2str(size(NewBatchOldFear_03sBinPercent,1))])
  
  %% reformat as raw data (ft_datatype_raw)
  
  data = [];
  data.label  = {'PctFreezing'};
  data.time   = {binCenters};
  data.trial  = {NewBatchOldFear_03sBinPercent{rn,10:end}};
  data.hdr    = table2struct(NewBatchOldFear_03sBinPercent(rn,1:9));
  data.hdr.FSexportHdr  = header(~all(cellfun(@isempty,header),2),:);
  
  % remove padding after end of video
  enddat = find(~isnan(data.trial{1}),1,'last');
  if enddat < numel(data.trial{1})
    data.time{1} = data.time{1}(1:enddat);
    data.trial{1} = data.trial{1}(1:enddat);
  end
  
  if strcmp(data.hdr.Plexonname,'')
    warning(['skipping row ' num2str(rn) ' - filename not recognized'])
    continue  % to next row
  end
  
  %% match FreezeScan export row metadata to neural data files
  
  data.hdr.r = find(ratT.ratnums == data.hdr.Rat);
  data.hdr.p = find(strncmp(join([LFPfolder num2str(ratT.ratnums(data.hdr.r)) ...
    filesep data.hdr.Plexonname],''), nexfile(data.hdr.r,:,1), ...
    numel(LFPfolder)+14));  % match filenames (just through date, since many have the wrong video #)
  if numel(data.hdr.p) > 1  % just in case, match filename through video #
    data.hdr.p = find(strncmp(join([LFPfolder num2str(ratT.ratnums(data.hdr.r)) ...
      filesep data.hdr.Plexonname],''), nexfile(data.hdr.r,:,1), ...
      numel(LFPfolder)+19));
  end
  data.hdr.order = [];
  
  if isempty(data.hdr.p) && ~isempty(data.hdr.r)
    for p = 1:size(nexfile,2)
      if iscell(nexfile{data.hdr.r,p,1})
        data.hdr.order = find(strncmp(join([LFPfolder ...
          num2str(ratT.ratnums(data.hdr.r)) filesep ...
          data.hdr.Plexonname],''), nexfile{data.hdr.r,p,1}, ...
          numel(LFPfolder)+19));  % must use video file # here, or both will match
        if isempty(data.hdr.order)
          disp(['for p = ' num2str(p) ', nexfile = ' ...
            strjoin(nexfile{data.hdr.r,p,1}, [newline blanks(17) 'and '])])
        else
          data.hdr.p = p;
          break   % out of phase loop (to line 98) - no need to check or display the rest
        end
      else
        disp(['for p = ' num2str(p) ', nexfile = ' ...
          nexfile{data.hdr.r,p,1}(numel(LFPfolder):end)])
      end
    end   % for p = 1:size(nexfile,2)
    if isempty(data.hdr.p)
      disp(data.hdr)   % nexfile names will have been displayed above
      data.hdr.p = input('Which phase does this header match?  (#, or [] for none)  ');
    end
  end   % if p is empty, but r is not
  if isempty(data.hdr.r) || isempty(data.hdr.p)
    if data.hdr.Rat == 340
      % omitted rat (lost headcap during fear conditioning)
      data.hdr.r = NaN;
      data.hdr.p = NaN;
      continue
    end
    disp(data.hdr)
    warning('unable to identify file automatically')
    keyboard
  end
  
  %% verify format & save
  
  data = ft_datatype_raw(data);
  
  outputfile = [datafolder 'preprocBehav' filesep 'PctFreezing_' ...
    num2str(ratT.ratnums(data.hdr.r)) phases{data.hdr.p} ...
    num2str(data.hdr.order) '.mat'];
  
  if existfile_TEM(outputfile)
    warning(['outputfile already exists: ' outputfile(numel(datafolder):end)])
    outputfile = strrep(outputfile,'.mat',['tr' num2str(data.hdr.TrialID) '.mat']);
    disp(['saving freezing data to ' outputfile(numel(datafolder):end)])
    save(outputfile, 'data')
  end
  
  comptime(rn) = toc(st);
  esttime = nanmean([esttime; comptime(rn)]);
end   % for rn = 1:size(NewBatchOldFear_03sBinPercent,1)

%% import operant behavioral data (barpressing or nosepoking)
% open each raw ABET export file, extract relevant meta-data, & restructure
% operant data into FieldTrip-usable format

outputfile = [datafolder 'preprocBehav' filesep 'AllRatsOperantEvents.mat'];

if ~existfile_TEM(outputfile)
  listing = dir([operantfolder '*.csv']);
  headers = struct('hdr',cell(size(listing)), ...   % original header
    'r',cell(size(listing)),'p',cell(size(listing)));   % matched to
  events = cell(size(ratT,1),numel(phases));  % plural for aggregate cells
  comptime = nan(size(listing));
  esttime = 18;   % nanmean(comptime);
  
  %% loop through each CSV file
  
  for fn = 1:numel(listing)
    %% update waitbar
    st = tic;
    waitbar(fn/numel(listing),wb,['reading operant data from file ' ...
      num2str(fn) ' of ' num2str(numel(listing))])
    
    %% read CSV file
    
    filename = [listing(fn).folder filesep listing(fn).name];
    % numerical columns read as double (%f),	text columns as categorical (%C)
    formatSpec = {'%f','%f','%C','%C','%C','%f','%f', ...   % event info
      '%C','%f','%C','%f','%C','%f','%C','%f','%C','%f'};   % Arg Name/Value pairs
    ds = datastore(filename, 'TextscanFormats',formatSpec);
    tt = tall(ds);
    headers(fn).hdr = importCSVfilehdr_TEM(filename, ds.NumHeaderLines-1);  % last 1 is variable names, included in ds
    
    %% match ABET export headers to neural data files
    
    headers(fn).r = find(strncmp(erase(headers(fn).hdr.AnimalID,{'TEM','#',' ',','}), ...
      cellstr(num2str(ratT.ratnums)),3));
    headers(fn).p = find(strncmp([LFPfolder num2str(ratT.ratnums(headers(fn).r)) ...
      filesep headers(fn).hdr.Filename], nexfile(headers(fn).r,:,1), ...
      numel(LFPfolder)+19));   % match filenames
    
    if isempty(headers(fn).p) && ~isempty(headers(fn).r)
      switch headers(fn).hdr.Filename
        case '091003_0000.plx, , '  % rat # left off
          headers(fn).r = 1; headers(fn).p = 1;
        case '339_150517_0001, , '  % wrong video file code
          headers(fn).r = 10; headers(fn).p = 3;
        case '342_150627_0000, , '  % wrong video file code
          headers(fn).r = 12; headers(fn).p = 2;
        case '343_150627_0002, , '  % wrong video file code
          headers(fn).r = 13; headers(fn).p = 2;
        case '203_091209_0001.plx, , '  % extra session only done for one rat
          warning('skipping 3rd extinction session for 203')
          headers(fn).r = NaN;
          headers(fn).p = NaN;
          continue
        otherwise
          for p = 1:size(nexfile,2)
            if iscell(nexfile{headers(fn).r,p,1})
              headers(fn).order = find(strncmp([LFPfolder ...
                num2str(ratT.ratnums(headers(fn).r)) filesep ...
                headers(fn).hdr.Filename], nexfile{headers(fn).r,p,1}, ...
                numel(LFPfolder)+19));
              if isempty(headers(fn).order)
                disp(['for p = ' num2str(p) ', nexfile = ' ...
                  strjoin(nexfile{headers(fn).r,p,1}, [newline blanks(17) 'and '])])
              else
                headers(fn).p = p;
                break   % out of phase loop - no need to check or display the rest
              end
            else
              disp(['for p = ' num2str(p) ', nexfile = ' ...
                nexfile{headers(fn).r,p,1}(numel(LFPfolder):end)])
            end
          end
          if isempty(headers(fn).p)
            disp(headers(fn).hdr)   % nexfile names will have been displayed above
            headers(fn).p = input('Which phase does this header match?  (#, or [] for none)  ');
          end
      end
    end
    if isempty(headers(fn).r) || isempty(headers(fn).p)
      if strcmp(headers(fn).hdr.AnimalID,'340, , ')
        % omitted rat (lost headcap during fear conditioning)
        headers(fn).r = NaN;
        headers(fn).p = NaN;
        continue
      end
      disp(headers(fn).hdr)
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
    
    if isempty(events{headers(fn).r,headers(fn).p})   % no other files have shared the same metadata
      events{headers(fn).r,headers(fn).p} = event;
    else  % one or more previous files shared this metadata
      ord = headers(fn).order;
      other = headers([headers.r] == headers(fn).r & [headers.p] == headers(fn).p).order;
      if ~isempty(ord)
        if ~isempty(other) && sum(other == ord) > 1
          error('more than one file has the same r, p, & order')
        end
      elseif ~isempty(other)
        ord = find(~ismember([1 2],other));
      else
        warning('multiple files match same r & p with no order specified')
        keyboard  % figure out how to merge them
      end
      switch ord
        case 1  % current events come first
          events{headers(fn).r,headers(fn).p} = {event, events{headers(fn).r,headers(fn).p}};
        case 2  % current events come 2nd
          events{headers(fn).r,headers(fn).p} = {events{headers(fn).r,headers(fn).p}, event};
        otherwise
          error('unexpected order specification')
      end
    end
    
    comptime(fn) = toc(st);
    esttime = nanmean([esttime; comptime(fn)]);
  end   % for each file in directory
  
  %% verify that all tones are accounted for
  
  for r = find(~ratT.excluded)'
    for p = 1:3
      if isempty(events{r,p})
        warning(['No events found for rat ' num2str(ratT.ratnums(r)) ', ' phases{p}])
        continue
      end
      if iscell(events{r,p})
        count = zeros(numel(events{r,p}),1);
        for c = 1:numel(events{r,p})
          count(c) = sum(strcmp({events{r,p}{c}.type},'Tone #1'));
        end
        disp(['rat ' num2str(ratT.ratnums(r)) ' has ' num2str(c) ' cells for ' ...
          phases{p} ', containing ' strjoin(cellstr(num2str(count)),' and ') ...
          ' tones, respectively'])
        count = sum(count);
      elseif isstruct(events{r,p})
        count = sum(strcmp({events{r,p}.type},'Tone #1'));
      else
        error('unexpected event format')
      end
      if count ~= expected(p)
        error('tone count is different than expected for phase')
      end
    end
  end
  
  %% save behavioral data
  
  disp(['saving events & headers to ' outputfile(numel(datafolder):end)])
  save(outputfile, 'events','headers')
  
end

%% clean up

close(wb)

end   % function