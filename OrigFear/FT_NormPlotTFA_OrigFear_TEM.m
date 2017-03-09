%% Normalize spectrograms & coherograms to baseline, plot if desired

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype = 'mtmfft';        % w/ overlapping trials as moving windows
normtype.pow = 'z_dB';      % pseudo-z-score of dB transformed spectrograms
normtype.csd = 'z-score';   % pseudo-z-score of coherograms (no transform)
redo = false;               % to ignore & overwrite old files

errlog = cell(size(ratT,1), sum(expected));   % MEs saved w/in cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %   try
  tic   % will time computations per rat
  
  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for sf = 1:numel(fields)  % spectral field
    %% define baseline freq inputfile
    
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
      'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA' fields{sf} '.mat'];
    
    %% verify existence
    
    if ~exist(inputfile,'file')
      warning(['Skipping rat #' num2str(ratT.ratnums(r)) '''s ' ...
        fields{sf} 'spctrm because ' inputfile ' was not found.'])
      continue % to next field
    end
    
    %% load baseline freq
    
    waitbar((r-1)/size(ratT,1), wb, ...
      ['Loading baseline freq file: ' inputfile(numel(datafolder):end)])
    S = load(inputfile);
    varname = fieldnames(S);   % may be freq (for pow) or stat (for coh)
    BLfreq = S.(varname{1});
    S = [];
    
    %% process 1 trial at a time to minimize memory use
    
    s = 1;  % there are only CS+s in this experiment
    
    for p = 1:3    % phase number, excluding baseline
      for tn = 1:expected(p)   % trial number within phase
        %% define trial outputfile
        
        outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
          normtype 'Norm_' fields{sf} '_mtmfftTFA_' stimuli{s} num2str(tn) ...
          'of' phases{p} '_' num2str(ratT.ratnums(r)) '.mat'];
        
        %% check for outputfile
        
        if exist(outputfile,'file') && ~redo
          errlog{r,tr} = ['mtmfftTFA ' fields{sf} 'spctrm already normalized for ' ...
            stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
            num2str(ratT.ratnums(r)) '. Skipping.'];
          warning(errlog{r,tr})
          continue  % to next trial
        end
        
        waitbar((r-0.4+0.4*((tr-1)/numel(data.trial)))/size(ratT,1), wb, ...
          ['Normalizing ' fields{sf} 'spctrm for tone trial #' num2str(tr) ...
          ', rat #' num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
          num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
        
        %% define configuration params & check for normalized freq file
                
                cfg = [];
                cfg.parameter   = 'powspctrm';
                cfg.baseline    = 'BLfreq';
                cfg.tol         = tol;   % Hz diff btwn foi, set in info script
                
                switch normtype
                  case 'standard'  % based on FieldTrip's cfg.baselinetype = 'dB';
                    % decibel transform of power ratio
                    cfg.baselinecent  = 'mean';
                    cfg.baselinetype  = 'relative';
                    cfg.transtype     = 'dB';
                    cfg.transorder    = 'after';
                    
                  case 'z-score'  % my original proposal
                    cfg.baselinecent  = 'mean';
                    cfg.baselinetype  = 'z-score';
                    cfg.transtype     = 'ln';   % arbitrarily avoiding confusion with familiar dB
                    cfg.transorder    = 'before';
                    
                  case 'z_dB'  % my revised proposal
                    cfg.baselinecent  = 'mean';
                    cfg.baselinetype  = 'z-score';
                    cfg.transtype     = 'dB';   % capitalizes on familiarity of dB transform
                    cfg.transorder    = 'before';
                    
                  otherwise
                    error('You need to define this normtype here.')
                    
                end
                
                cfg.outputfile = [ratfolder normtype 'Norm' ...
                  stimuli{s} num2str(tn) 'of' phases{p} '_' ...
                  num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
                
                %% stop here to avoid continue
                
                if exist(cfg.outputfile,'file')
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Already calculated ' normtype ' normalized data for ' ...
                    stimuli{s} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
                    num2str(ratT.ratnums(r)) ', ' allchs{ch}];
                  warning(errlog{r,ch}{p,tn}.warning)
                  if ~redo
                    continue % to next tone
                  end
                end
                
                %% check for raw freq file
                
                k = filenums(tonenum == tn);
                
                if isempty(k)
                  errlog{r,ch}{p,tn}.warning = ...
                    ['No inputfile found for ' stimuli{s} ' #' tn ' of ' ...
                    phases{p} ' for rat #' num2str(ratT.ratnums(r)) ', ' ...
                    allchs{ch}];
                  warning(errlog{r,ch}{p,tn}.warning)
                  continue  % to next tone
                end
                
                %% load the raw freq file
                
                rawfile = [ratfolder ...
                  fileS(filenums(tonenum == tn)).filename];
                disp(['Loading trial freq data for ' stimuli{s} ' ' ...
                  num2str(tn) ' of ' phases{p} ' for rat #' ...
                  num2str(ratT.ratnums(r)) ', ' allchs{ch}])
                S = load(rawfile,'freq');
                freq = S.freq;
                S = [];
                
                %% stop here to avoid continue
                
                if all(isnan(freq.powspctrm(:)))
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Spectrogram is all NaNs for ' stimuli{s} ' ' ...
                    num2str(tn) ' of ' phases{p} ' for rat #' ...
                    num2str(ratT.ratnums(r)) ', ' allchs{ch}];
                  warning(errlog{r,ch}{p,tn}.warning)
                  continue % to next tone
                elseif any(all(isnan(freq.powspctrm),3),2) % keeping this separate so I can comment it out if necessary
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Spectrogram has all NaNs for at least one frequency during ' ...
                    stimuli{s} ' ' num2str(tn) ' of ' phases{p} ...
                    ' for rat #' num2str(ratT.ratnums(r)) ', ' allchs{ch}];
                  warning(errlog{r,ch}{p,tn}.warning)
                  continue % to next tone
                end
                
                %% verify that shocks occur on CS+ trials during Acquisition and only then
                
                if all(all(isnan(freq.powspctrm(1,:,abs(freq.time - 29.75) < 0.3)))) % 29.45-30.05 because there should be 50ms of artifact padding
                  if ~(p == 1 && tn > 10) % if there are artifacts at shock time, verify they're not shocks
                    errlog{r,ch}{p,tn}.warning = ...
                      ['Shock time is all NaNs for ' stimuli{s} ' ' ...
                      num2str(tn) ' of ' phases{p} ' for rat #' ...
                      num2str(ratT.ratnums(r)) ', ' allchs{ch}];
                    warning(errlog{r,ch}{p,tn}.warning)
                    
                    fig = figure(100+tn); clf; fig.WindowStyle = 'docked';
                    imagesc(freq.time, 1:numel(freq.freq), squeeze(10*log10(freq.powspctrm)))
                    axis xy
                    title('dB transformed rawfile freq input (10*log10(uv^2/Hz))')
                    keyboard % visual inspection may be the easiest way to verify this (raw data would be more obvious)
                  end
                elseif p == 1 && tn > 10 % if there are no shock artifacts when there should be
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Shock time is NOT all NaNs for ' stimuli{s} ' ' ...
                    num2str(tn) ' of ' phases{p} ' for rat #' ...
                    num2str(ratT.ratnums(r)) ', ' allchs{ch}];
                  error(errlog{r,ch}{p,tn}.warning)
                  
                  %%% Shock time is NOT all NaNs for CS+ 11, 13-17 of
                  %%% Conditioning for rat #200, AD01 !!!
                  
                  %               keyboard  % reverse the stimuli
                end
                
                %% verify sufficiently similar foi to baseline
                
                if numel(freq.freq) ~= numel(BLfreq.freq)
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Trial freq file contains ' numel(freq.freq) ...
                    ' of baseline freq''s ' numel(BLfreq.freq) ' foi'];
                  warning(errlog{r,ch}{p,tn}.warning)
                  continue % to next tone
                end
                
                if max(diff([freq.freq; BLfreq.freq],1,1)) >= ...
                    min(min(diff([freq.freq; BLfreq.freq],1,2)))/2 || ...
                    max(diff([freq.freq; BLfreq.freq],1,1)) >= cfg.tol
                  errlog{r,ch}{p,tn}.warning = ...
                    ['Trial freq foi differs from baseline freq foi by up to ' ...
                    num2str(max(diff([freq.freq; BLfreq.freq],1,1)))];
                  warning(errlog{r,ch}{p,tn}.warning)
                  continue % to next tone
                end
                
                %% normalize the raw freq file by baseline
                
                normfreq = BLnorm(cfg,freq,BLfreq);
                
                if plt
                  fig = figure(200 + tn); clf; fig.WindowStyle = 'docked';
                  ax1 = subplot(2,1,1);
                  imagesc(normfreq.time, 1:numel(normfreq.freq), squeeze(normfreq.powspctrm))
                  axis xy; colormap(jet); colorbar;
                  yticks(1:wav.res:numel(normfreq.freq))
                  yticklabels(cellstr(num2str(round(normfreq.freq(1:wav.res:end)'))));
                  title(['baseline normalized trial freq: ' normtype])
                  
                  ax2 = subplot(2,1,2);
                  edges = linspace(floor(min(normfreq.powspctrm(:))), ceil(max(normfreq.powspctrm(:))), 100);
                  N = zeros(numel(normfreq.freq), numel(edges)-1);
                  for f = 1:numel(normfreq.freq)
                    N(f,:) = histcounts(normfreq.powspctrm(1,f,:), edges, 'Normalization', 'probability');
                  end
                  imagesc(1:numel(normfreq.freq), edges(2:end), N');
                  axis xy; colormap(jet); colorbar;
                  xticks(1:wav.res:numel(normfreq.freq))
                  xticklabels(cellstr(num2str(round(normfreq.freq(1:wav.res:end)'))));
                  
                  keyboard % pause to check output
                end % if plt
      end   % for trial
    end   % for phase
  end   % for spectral field
  rattime(r) = toc;
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,tr} = ME;
  %       end
end   % for rat

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(sum(rattime,'omitnan')/60) ' minutes']);