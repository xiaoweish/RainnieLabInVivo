%% Load all data from -aligned.nex files into FieldTrip format & merge
% into 1 dataset per rat, using new trialfun_TEM.m and supporting a cell
% array of strings for multiple filenames within one phase (to avoid merged
% NEX files, which are hard to read correctly).

info_diff4fear           % load all background info (filenames, etc)

errcnt = false(size(ratT,1),1,2);
errlog = cell(size(ratT,1),1,2);

%% full loop

for r = 1:size(ratT,1)
    % Raw LFP data divided into long, non-overlapping tone-triggered
    % trials, merged across all recordings for each rat
    outputfile{2} = [datafolder num2str(ratT.ratnums(r)) filesep ...
        'RawLFP_BL_Data_' num2str(ratT.ratnums(r)) 'Merged.mat'];
    
    if exist(outputfile{2},'file')
        disp([outputfile{2} ' already exists.  Skipping rat.'])
    else
        data2merge = cell(1);
        next = 1;   % put 1st recording's data in 1st cell
        
        if isempty(BLnexfile{r,1})   % in case of missing files
            continue  % skip to next phase
        end
        if ~iscell(BLnexfile{r,1})  % in case of multiple files per phase
            BLnexfile{r,1} = BLnexfile(r,1);  % convert to cellstr
        end
        for fn = 1:numel(BLnexfile{r,1})  % file number w/in a phase
            %% define output filenames, etc.
            
            % Raw LFP data divided into long, non-overlapping tone-triggered
            % trials
            outputfile{1} = [datafolder num2str(ratT.ratnums(r)) ...
                filesep 'RawLFP_BL_Data_' ...
                num2str(ratT.ratnums(r)) num2str(fn) '.mat'];
            
            %% load file if it exists
            
            if ~exist(outputfile{1},'file')
                disp('starting from scratch');
                bestfile = 0;
                clearvars data
            else
                disp(['loading file ' outputfile{1}]);
                load(outputfile{1});
                bestfile = 1;
            end
            
            %% no processing done yet
            if bestfile == 0
                try
                    if ~exist(BLnexfile{r,1}{fn},'file')
                        error(['Input file ' BLnexfile{r,1}{fn} ' does not exist.']);
                    end
                    %% define trials that cover whole recording
                    
                    cfg                         = [];
                    cfg.dataset                 = BLnexfile{r,1}{fn};
                    cfg.trialfun                = 'trialfun_TEM';
                    
                    
                    cfg.continuous              = 'yes';
                    
                    %% load continuous LFP data, all channels
                    
                    cfg.channel     = 'AD*';
                    
                    data = ft_preprocessing(cfg);
                    
                    %% add elec positions & label trialinfo columns
                    
                    elecfile = [configfolder 'elec_' MWA '_' ratT.side{r} '.mat'];
                    load(elecfile);
                    data.elec = elec;
                    
                    data.infotype = {'OrigTrialNum','StimulusType','PhaseNum'};
                    
                    if ~isfield(data,'trialinfo') && numel(data.trial) == 1
                        data.trialinfo = [0 0 1];   % place holders for non-existant trial # & stimulus type
                    end
                    
                    %% mark NaNs as artifacts - this is way overcomplicated,
                    % at least for the common case in which there is only 1 block
                    % of NaNs in a dataset, but it works, so leave it alone
                    
                    artifact.nan = [];
                    
                    for tr = 1:numel(data.trial)
                        % identify whether there are any NaNs at each timepoint
                        tnan = any(isnan(data.trial{tr}));
                        
                        if any(tnan)
                            % determine the file sample #s for this trial
                            trsamp = data.sampleinfo(tr,1):data.sampleinfo(tr,2);
                            
                            while any(tnan)
                                % start from the end so sample #s don't shift
                                endnan = find(tnan,1,'last');
                                tnan = tnan(1:endnan);  % remove any non-NaNs after this
                                
                                % find last non-NaN before the NaNs
                                beforenan = find(~tnan,1,'last');
                                
                                if isempty(beforenan)   % if no more non-NaNs
                                    begnan = 1;
                                    tnan = false;   % while loop ends
                                else  % still more to remove - while loop continues
                                    begnan = beforenan + 1;
                                    tnan = tnan(1:beforenan);  % remove the identified NaNs
                                end
                                
                                % identify file sample #s that correspond to beginning
                                % and end of this chunk of NaNs and append to
                                % artifact.nan
                                artifact.nan = [artifact.nan; ...
                                    trsamp(begnan) trsamp(endnan)];
                            end   % while any(tnan)
                        end   % if any(tnan)
                    end   % for tr = 1:numel(data.trial)
                    
                    %% remove NaNs from data & save 1st FT file
                    
                    cfg                         = [];
                    cfg.artfctdef.nan.artifact  = artifact.nan;
                    cfg.artfctdef.reject        = 'partial';
                    cfg.outputfile              = outputfile{1};
                    
                    data = ft_rejectartifact(cfg,data);
                    
                    bestfile = 1;
                catch ME
                    errcnt(r,1,fn) = true;
                    errlog{r,1,fn} = ME;
                    warning(['Error for rat #' num2str(ratT.ratnums(r)) ', ' ...
                        ' ' num2str(fn) ':'])
                    getReport(ME)
                    continue  % skips to next file
                end
            end
            
            %% tone-triggered trials saved
            if bestfile == 1
                data2merge{next} = data;
                next = next + 1;  % next recording will be saved in next cell
                clearvars data
            end
        end
        
        
        %% merge the data from all recordings
        

        cfg             = [];
        cfg.outputfile  = outputfile{2};
        
        if isempty(data2merge{1})
            warning(['No data present for rat #' num2str(ratT.ratnums(r)) ...
                '.  No merge performed.']);
        else
            while numel(data2merge) > 1
                data2merge{2} = ft_appenddata(cfg, data2merge{1}, data2merge{2});
                data2merge = data2merge(2:end);
            end
        end
        
        clearvars data2merge
    end
end

%% display errors again

if sum(errcnt(:)) == 0
    disp('No errors found!')
else
    for r = 1:size(ratT,1)
        disp([num2str(sum(sum(errcnt(r,:,:)))) ' errors found for rat #' ...
            num2str(ratT.ratnums(r))])
        
        for fn = 1:size(errcnt,3)
            if errcnt(r,1,fn)
                warning(['Error for rat #' num2str(ratT.ratnums(r)) ', ' ...
                    ' ' num2str(fn) ':'])
                getReport(errlog{r,1,fn})
            end
            
        end
    end
end