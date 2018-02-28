%% Remove active period via NEW METHOD:
% 1)  remove times during active period (6 seconds during tone and 6 seconds post tone).
% 2)  remove times before first trial and after last trial of each file.

close all force; clearvars; clc;  % clean slate

info_VPA_RC                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
    for dd = 1:numel(phases)
        if ~iscell(nexfile{r,dd})  % in case of multiple files per phase
            nexfile{r,dd} = nexfile(r,dd);  % convert to cellstr
        end
        for fn = 1:numel(nexfile{r,dd})  % file number w/in a phase
            % Raw LFP data divided into long, non-overlapping tone-triggered
            % trials, merged across all recordings for each rat
            
            inputfile = [datafolder filesep 'FullData' filesep 'clean' filesep ...
                'CleanLFPTrialData_' int2str(ratT.ratnums(r)) phases{dd} num2str(fn) '_extended.mat'];
            outputfile = [datafolder filesep 'FullData' filesep 'clean' filesep 'NonActive' filesep...
                'CleanLFPTrialData_' int2str(ratT.ratnums(r)) phases{dd} num2str(fn) '_nonActive.mat'];
            
            if ~exist(outputfile,'file')
                %% check for input data
                
                if ~exist(inputfile,'file')
                    warning(['Skipping rat #' int2str(ratT.ratnums(r)) 'Day' int2str(dd) ' file' ...
                        int2str(fn) ' because ' inputfile ' was not found. Run FT_preproc...new_TEM.m first.'])
                    continue
                end
                
                %% load input data
                
                load(inputfile);
                
                TrlNum = data.trialinfo(end,1);
                Trl2Remove = zeros(TrlNum,2);
                TrlStart = zeros(numel(data.time),1);
                count = 1;
                
                for ii = 1:numel(data.time)
                    if ~isempty(find(data.time{1,ii} == 0,1))
                        tempTS = find(data.time{1,ii} == 0,1);
                        Trl2Remove(count,1) = data.sampleinfo(ii,1) + tempTS -1;
                        Trl2Remove(count,2) = Trl2Remove(count,1) + 12000;
                        count = count + 1;
                    end
                end
                
                artifact.tone   = Trl2Remove;
                artifact.start  = [1 Trl2Remove(1,1)];
                artifact.end    = [Trl2Remove(end,2) data.sampleinfo(end,2)];
                
                cfg                             = [];
                cfg.artfctdef.tone.artifact     = artifact.tone;
                cfg.artfctdef.start.artifact    = artifact.start;
                cfg.artfctdef.end.artifact      = artifact.end;
                cfg.artfctdef.reject            = 'partial';
                cfg.outputfile                  = outputfile;
                
                data = ft_rejectartifact(cfg,data);
                clearvars data
            end
        end
    end
end