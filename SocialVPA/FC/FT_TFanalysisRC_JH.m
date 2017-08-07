%% Calculate raw spectrograms and coherograms for each trial

close all; clearvars; clc;  % clean slate

info_VPA_RC               % load all background info (filenames, etc)

foi = 1.2.^(-1:28);   % freqs from 0.75-150 Hz progressing up by 20% each
tapsmofrq = foi/5;             % smooth each band by +/- 20%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
  tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = -6:min(t_ftimwin)/2:12;    % time windows overlap by at least 50%
errcnt = 0;                       % error count
errloc = [];                      % error location (r,p,t)

bk2cal = [1, 14, 15, 18];
bk2calD = [1, 7, 8, 9];
%% use try-catch when running unsupervised batches

for r = 1:size(ratT,1)
  for b = 1:numel(bk2cal)
    try
      if ~isempty(nexfile{r})
        % Tone-triggered trials with artifacts removed (except for fake
        % tone on/off artifacts).  Best for spectrograms & coherograms.
        inputfile = [datafolder 'LFPTrialData_' ...
          int2str(ratT.ratnums(r)) 'Merged.mat'];
        % Each tone will have its own output file.  Checking here for one
        % of the last tones.
        outputfile = [datafolder 'SpecCoherograms_' ...
          int2str(ratT.ratnums(r)) blocks{bk2cal(b)} '.mat'];
        
        %% check existing data
        
        filecorrect = false; % start false in case file doesn't exist
        
        if exist(outputfile,'file')
          filecorrect = true; % true unless demonstrated to be false
          disp(['Data for Rat # ' int2str(ratT.ratnums(r)) ', ' ...
            blocks{bk2cal(b)} ' already analyzed! Check for accuracy.']);
          load(outputfile);
          
          if ~any(any(any(~isnan(freq.powspctrm))))
            warning('Only NaNs output from freqanalysis');
            filecorrect = false;
          end
          
          if freq.time(1) >= 0
            warning('no pre-tone baseline found');
            filecorrect = false;
          else
            disp(['first timestamp is ' num2str(freq.time(1))]);
          end
          
          %           if strcmp(goodchs{r}{1},'AD*')
          %             if numel(freq.label) ~= (numel(lftchs) + numel(rtchs) + 1 ...
          %                 - numel(goodchs{r}))
          %               warning('different channels used than planned');
          %               filecorrect = false;  % reprocess this file
          %               %             else
          %               %               for ch = 1:numel(freq.label)
          %               %                 k = strfind(goodchs{r}, freq.label{ch});
          %               %                 if any([k{:}])
          %               %                   warning([freq.label{ch} ' should be excluded']);
          %               %                   filecorrect = false;  % reprocess this file
          %               %                   break  % jumps to end of for ch loop
          %               %                 else
          %               %                   disp([freq.label{ch} ' is not excluded']);
          %               %                 end
          %               %               end   % still true if no excluded channels
          %             end
          %           elseif numel(freq.label) ~= numel(goodchs{r}) || ...
          %               any(any(~strcmp(freq.label,goodchs{r})))
          %             warning('different channels used than planned');
          %             filecorrect = false;  % reprocess this file
          %           else
          %             disp([freq.label{:} ' are correct']);   % still true
          %           end
        end
        
        %% reprocess if necessary
        
        if filecorrect
          disp('checked file seems correct');
        else
          %% load data
          
          load(inputfile);
          
          %% loop through tones
          t = find(data.trialinfo(:,2) == bk2calD(b))';
          try
            m = data.trialinfo(t(1):t(end),1);
            o = find(m > 30*(bk2cal(b)-bk2calD(b)*2+1) & m < (30*(bk2cal(b)-bk2calD(b)*2+2)+1));
            trials = t(o);
            if isempty(trials)
              warning(['No trials found for ' ...
                num2str(ratT.ratnums(r)) '''s ' blocks{bk2cal(b)}]);
            else
              disp(['Calculating spectrograms & coherograms for trials of '...
                num2str(ratT.ratnums(r)) '''s ' blocks{bk2cal(b)} ]);
              
              %% calculate spectrograms & coherograms
              channel = cell(2,1);
              channel{1} = ratT.chNAc{r};
              channel{2} = ratT.chBLA{r};
              cfg             = [];
              
              cfg.method      = 'mtmconvol';
              cfg.output      = 'powandcsd';
              cfg.keeptrials  = 'no';
              cfg.trials      = trials;
              cfg.channel     = channel;
              cfg.foi         = foi;
              cfg.tapsmofrq   = tapsmofrq;
              cfg.t_ftimwin   = t_ftimwin;
              cfg.toi         = toi;
              cfg.pad = 'nextpow2'; % assumes longest trial is 500s
              
              cfg.outputfile  = [datafolder 'SpecCoherograms_' ...
                int2str(ratT.ratnums(r)) blocks{bk2cal(b)} '.mat'];
              
              freq = ft_freqanalysis(cfg,data);
              
              if ~any(any(any(~isnan(freq.powspctrm))))
                error('Only NaNs output from freqanalysis');
              end
            end
          catch ME1
            errcnt = errcnt + 1;
            errloc(errcnt,:) = [r b t]; %#ok<SAGROW>
            warning(['Error (' ME1.message ') while processing Rat # ' ...
              int2str(ratT.ratnums(r)) ', ' blocks{bk2cal(b)} ...
              '! Continuing with next in line.']);
          end
          
          
        end
        %% clear variables
        
        clearvars data cfg freq;
        
      end
    catch ME2
      errcnt = errcnt + 1;
      errloc(errcnt,:) = [r b 0]; %#ok<SAGROW> % not during a specific tone
      warning(['Error (' ME2.message ') while processing Rat # ' ...
        int2str(ratT.ratnums(r)) ', ' blocks{bk2cal(b)} ...
        '! Continuing with next in line.']);
    end
    
  end
end
