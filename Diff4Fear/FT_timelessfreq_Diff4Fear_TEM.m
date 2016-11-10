%% Calculate raw power spectra and coherence during tones for each channel

CleanSlate  % provides a clean slate to start working with new data/scripts

info_diff4fear        % load all background info & final parameters

zthresh = 15;         % analyze data cleaned using this artifact threshold
spectype = 'timeless';

errlog = cell(size(ratT,1),1); % only way that works with parfor

%% loop through all rats

for r = 9 % 1:size(ratT,1)
  %% define inputfile
  
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' num2str(zthresh) '_LFPTrialData_' ...
    num2str(ratT.ratnums(r)) 'Merged.mat'];
    
    %% stop here to avoid continue
    if ~exist(inputfile,'file')
      errlog{r}{1} = ['clean merged data file not found: ' inputfile];
      warning(errlog{r}{1})
      continue
    end
    
    %% load inputfile
      disp(['Loading clean merged data for rat #' num2str(ratT.ratnums(r))])
      load(inputfile,'data');
        
      %% redefine baseline trials (break into arbitrary 29.5s chunks)
      
      cfg           = [];
      cfg.trials    = find(data.trialinfo(:,3) == 5);
      cfg.length    = 29.5;
      cfg.overlap   = 0;
      
      BLdata = ft_redefinetrial(cfg, data);
      
      cfg           = [];
      cfg.offset    = BLdata.time{:}(1);
      
      BLdata = ft_redefinetrial(cfg, BLdata);
      
  %% isolate 4 preferred channels & toilim times
      
  cfg         = [];
  cfg.channel = {bestchs.IL{r}; bestchs.PrL{r}; bestchs.BLA{r}; bestchs.vHPC{r}};
  cfg.latency = [0 29.5];
      
      
    %% loop through all tone trials
    trlinfo = unique(data1ch.trialinfo,'rows','stable');
    for tr = 1:size(trlinfo,1)
%       try
        %% define & check for outputfile
        
        tn = trlinfo(tr,1);   % tone number within phase & stimulus type
        s = trlinfo(tr,2);    % stimulus type
        p = trlinfo(tr,3);    % phase
        
        cfg             = [];
        
        if p == 2  % context extinction
          errlog{r,ch}{tr} = ['skipping context trial with trlinfo: ' ...
            num2str(trlinfo(tr,:))];
      warning(errlog{r,ch}{tr})
      continue
        elseif p == 5   % baseline VI-60
          outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
            phases{p} '_' num2str(ratT.ratnums(r)) allchs{ch} '_z' ...
            num2str(zthresh) '_timeless_powandcsd.mat'];
        else
          outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
            stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
            allchs{ch} '_z' num2str(zthresh) '_timeless_powandcsd.mat'];
        end
        
        %% stop here to avoid continue
        if exist(outputfile2,'file')
          disp(['freq analysis already conducted for trial #' ...
            num2str(tr) ', Rat #' num2str(ratT.ratnums(r)) ', ' ...
            allchs{ch} '. Skipping.'])
          continue
        end
        
        %% calculate spectrogram
        
        cfg.method      = 'mtmfft';
        cfg.output      = 'powandcsd';
        cfg.keeptrials  = 'no';
        cfg.foilim      = timeless.foilim;
        cfg.toilim      = timeless.toilim;
        cfg.pad         = timeless.pad;
        cfg.tapsmofrq   = timeless.tapsmofrq;
        cfg.outputfile  = outputfile2;
        cfg.trials = find(ismember(data1ch.trialinfo,trlinfo(tr,:),'rows'));
        
        freq = ft_freqanalysis(cfg,data1ch);
%       catch ME
%         warning(ME.message);
%         errlog{r,ch}{tr} = ME;
%       end
    end
  end
end
