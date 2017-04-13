%% Normalize spectrograms & coherograms to baseline, plot if desired
% took 30.6 hours for power & coherence normalization of mtmfft2s spectra for
% 8.5/12 rats

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
winlen        = '2s';       % movwin length as string, if applicable, '' if not
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.coh  = 'Zraw';     % pseudo-z-score of coherograms (no transform)
redo          = false;      % to ignore & overwrite old files
plt           = false;      % to plot normalized spectrograms & coherograms
skiprats      = [];         % already processed or running on another computer

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = setdiff(find(~ratT.excluded)',skiprats)
  %   try
  tic   % will time computations per rat
  
  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for sf = 1:numel(fields)  % spectral field
    if strcmp(fields{sf},'coh')
      chnames = 'labelcmb';
    else
      chnames = 'label';
    end
    
    %% define baseline freq inputfile
    
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Baseline' ...
      num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} winlen '.mat'];
    
    %% verify existence
    
    if ~exist(inputfile,'file')
      warning(['Skipping rat #' num2str(ratT.ratnums(r)) '''s ' fields{sf} ...
        'spctrm because ' inputfile(numel(datafolder):end) ' was not found.'])
      continue % to next field
    end
    
    %% load baseline freq
    
    if ~wait4server_TEM(inputfile)
      error('Server connection lost')
    end
    
    waitbar((r-1)/size(ratT,1), wb, ['Loading baseline freq file: ' ...
      newline inputfile(numel(datafolder):end)])
    S = load(inputfile);
    varname = fieldnames(S);  % may be freq (for pow) or stat (for coh)
    BLfreq = S.(varname{1});  % there should only be 1
    S = [];
    
    %% process 1 trial at a time to minimize memory use
    
    s = 1;  % there are only CS+s in this experiment
    
    for p = 1:3    % phase number, excluding baseline
      for tn = 1:expected(p)   % trial number within phase
        tr = sum([tn expected(1:p-1)]); % trl # over whole expt. for errlog
        
        %% define configuration params, input & output files
        
        cfg = [];
        cfg.parameter   = [fields{sf} 'spctrm'];
        cfg.baseline    = 'BLfreq';
        
        switch normtype.(fields{sf})
          case 'FTdB'  % based on FieldTrip's cfg.baselinetype = 'dB';
            % decibel transform of power ratio
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'relative';
            cfg.transtype     = 'dB';
            cfg.transorder    = 'after';
            
          case 'Zraw'  % for cohspctrm
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'z-score';
            cfg.transtype     = 'none';   % already normally distributed
            cfg.transorder    = 'before';
            
          case 'ZdB'  % for powspctrm
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'z-score';
            cfg.transtype     = 'dB';
            cfg.transorder    = 'before';
            
          otherwise
            error('You need to define this normtype here.')
            
        end
          
        cfg.inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
          stimuli{s} num2str(tn) 'of' phases{p} '_' ...
          num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} winlen '.mat'];
        cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
          normtype.(fields{sf}) '_Norm_' spectype winlen 'TFA' fields{sf} '_' ...
          num2str(ratT.ratnums(r)) phases{p} '_' stimuli{s} num2str(tn) '.mat'];
        
        %% check for in/output files
        
        if exist(cfg.outputfile,'file') && ~redo
          errlog{r,tr} = ...
            ['Already calculated ' normtype.(fields{sf}) ' normalized ' ...
            spectype winlen 'TFA ' fields{sf} 'spctrm for ' ...
            stimuli{s} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r))];
          warning(errlog{r,tr})
          continue % to next tone
        elseif ~exist(cfg.inputfile,'file')
          errlog{r,tr} = ['Inputfile not found: ' ...
            cfg.inputfile(numel(datafolder):end)];
          warning(errlog{r,tr})
          continue  % to next trial
        end
        
        waitbar((r-1+(sf-1+(tr-1)/sum(expected))/numel(fields))/size(ratT,1), ...
          wb, ['Normalizing ' fields{sf} 'spctrm for trial #' num2str(tr) ...
          ', rat #' num2str(ratT.ratnums(r)) ',' newline 'mean(rattime) = ' ...
          num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
        
        %% normalize the raw freq file by baseline
        % if plt, plot comparison of raw vs. normalized value distributions
        
        freq = BLnorm_TEM(cfg,[],BLfreq,plt);
        
        %% plot EVERY output (don't really keep plt = true for full loop)
        
        if plt
          tdim = find(ismember(strsplit(freq.dimord,'_'),'time'));
          fdim = find(ismember(strsplit(freq.dimord,'_'),'freq'));
          chdim = find(ismember(strsplit(freq.dimord,'_'),'chan'));
          if numel(unique(diff(freq.freq))) < (numel(freq.freq)-1)/2
            flog = false;   % linear spacing of most frequencies
            faxis = freq.freq;
          else
            flog = true;  % log spacing requires custom axis
            faxis = 1:numel(freq.freq);
          end
          frnd = 2.^(ceil(log2(freq.freq(1))):log2(freq.freq(end)));
          fndx = zeros(size(freq.freq));
          for f = 1:numel(freq.freq) % find nearest power of 2 for each foi
            [~,fndx(f)] = min(abs(freq.freq(f)-frnd));
          end
          chmin = floor(min(min(freq.([fields{sf} 'spctrm']),[],tdim),[],fdim));
          chmax = ceil(max(max(freq.([fields{sf} 'spctrm']),[],tdim),[],fdim));
            
          for ch = 1:size(freq.(chnames),1)
            fig = figure(ch); clf; fig.WindowStyle = 'docked';
            ax1 = subplot(2,1,1);
            
            if chdim == 1
              imagesc(freq.time, faxis, ...
                squeeze(freq.([fields{sf} 'spctrm'])(ch,:,:)))
            elseif chdim == 2
              imagesc(freq.time, faxis, ...
                squeeze(freq.([fields{sf} 'spctrm'])(:,ch,:,:)))
            else
              error('unexpected dimord')
            end
            
            axis xy; colormap(jet); colorbar; 
            caxis([-max(chmax) max(chmax)])
            if flog
              yticks(unique(fndx))
              yticklabels(cellstr(num2str(frnd)));
            end
            title([normtype.(fields{sf}) ' normalized ' spectype winlen 'TFA ' ...
              fields{sf} 'spctrm' newline 'for rat ' num2str(ratT.ratnums(r)) ...
              ', ' strjoin({freq.(chnames){ch,:}},' vs. ') ', ' ...
              stimuli{s} ' ' num2str(tn) ' of ' phases{p}])
            xlabel('Time from Tone Onset (s)')
            ylabel('Frequency (Hz)')
          
            ax2 = subplot(2,1,2);
            edges = linspace(chmin(ch), chmax(ch), 100);
            N = zeros(numel(freq.freq), numel(edges)-1);
            
            for f = 1:numel(freq.freq)
              if chdim == 1 && fdim == 2
                N(f,:) = histcounts(freq.([fields{sf} 'spctrm'])(ch,f,:), ...
                  edges, 'Normalization', 'probability');
              elseif chdim == 2 && fdim == 3
                N(f,:) = histcounts(freq.([fields{sf} 'spctrm'])(:,ch,f,:), ...
                  edges, 'Normalization', 'probability');
              else
                error('unexpected dimord')
              end
            end
            
            imagesc(faxis, edges(2:end), N');
            axis xy; colormap(jet); colorbar;
            if flog
              xticks(unique(fndx))
              xticklabels(cellstr(num2str(frnd)));
            end
            xlabel('Frequency (Hz)')
            ylabel(normtype.(fields{sf}))
            avespctrm = nan(size(frnd));
            
            for f = 1:numel(frnd)
              if chdim == 1 && fdim == 2
                avespctrm(f) = mean(mean(...
                  freq.([fields{sf} 'spctrm'])(ch,fndx == f,:), ...
                  'omitnan'), 'omitnan');
              elseif chdim == 2 && fdim == 3
                avespctrm(f) = mean(mean(squeeze(...
                  freq.([fields{sf} 'spctrm'])(:,ch,fndx == f,:)), ...
                  'omitnan'), 'omitnan');
              else
                error('unexpected dimord')
              end
            end
            
            hold all; plot(frnd, avespctrm, '-ow', 'LineWidth', 2)
          end % for channels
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