%% Normalize spectrograms & coherograms to baseline, plot if desired

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.csd  = 'Z';        % pseudo-z-score of coherograms (no transform)
redo          = false;      % to ignore & overwrite old files
plt           = true;       % to plot normalized spectrograms & coherograms

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = find(~ratT.excluded)'
  %   try
  tic   % will time computations per rat
  
  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for sf = 1:numel(fields)  % spectral field
    %% define baseline freq inputfile
    
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Baseline' ...
      num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} '.mat'];
    
    %% verify existence
    
    if ~exist(inputfile,'file')
      warning(['Skipping rat #' num2str(ratT.ratnums(r)) '''s ' fields{sf} ...
        'spctrm because ' inputfile(numel(datafolder):end) ' was not found.'])
      continue % to next field
    end
    
    %% load baseline freq
    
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
        cfg.parameter   = 'powspctrm';
        cfg.baseline    = 'BLfreq';
        cfg.tol = min(diff(BLfreq.freq))/2; % Hz diff btwn foi in BL & trial freqs

        switch normtype.(fields{sf})
          case 'standard'  % based on FieldTrip's cfg.baselinetype = 'dB';
            % decibel transform of power ratio
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'relative';
            cfg.transtype     = 'dB';
            cfg.transorder    = 'after';
            
          case 'Z'  % my original proposal
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'z-score';
            cfg.transtype     = 'ln';   % arbitrarily avoiding confusion with familiar dB
            cfg.transorder    = 'before';
            
          case 'ZdB'  % my revised proposal
            cfg.baselinecent  = 'mean';
            cfg.baselinetype  = 'z-score';
            cfg.transtype     = 'dB';   % capitalizes on familiarity of dB transform
            cfg.transorder    = 'before';
            
          otherwise
            error('You need to define this normtype here.')
            
        end
          
        cfg.inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
          stimuli{s} num2str(tn) 'of' phases{p} '_' ...
          num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} '.mat'];
        cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
          normtype.(fields{sf}) '_Norm_' spectype 'TFA' fields{sf} '_' ...
          num2str(ratT.ratnums(r)) phases{p} '_' stimuli{s} num2str(tn) '.mat'];
        
        %% check for in/output files
        
        if exist(cfg.outputfile,'file') && ~redo
          errlog{r,tr} = ...
            ['Already calculated ' normtype ' normalized data for ' ...
            stimuli{s} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r))];
          warning(errlog{r,tr})
          continue % to next tone
        elseif ~exist(cfg.inputfile,'file')
          errlog{r,tr} = ['Inputfile not found: ' ...
            inputfile(numel(datafolder):end)];
          warning(errlog{r,tr})
          continue  % to next trial
        end
        
        waitbar((r-1+(sf-1+((tr-1)/sum(expected)))/numel(fields))/size(ratT,1), ...
          wb, ['Normalizing ' fields{sf} 'spctrm for trial #' num2str(tr) ...
          ', rat #' num2str(ratT.ratnums(r)) ',' newline 'mean(rattime) = ' ...
          num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
        
        %% normalize the raw freq file by baseline
        
        freq = BLnorm_TEM(cfg,[],BLfreq);
        
        if plt
          fig = figure(200 + tn); clf; fig.WindowStyle = 'docked';
          ax1 = subplot(2,1,1);
          imagesc(freq.time, 1:numel(freq.freq), squeeze(freq.powspctrm))
          axis xy; colormap(jet); colorbar;
          yticks(1:wav.res:numel(freq.freq))
          yticklabels(cellstr(num2str(round(freq.freq(1:wav.res:end)'))));
          title(['baseline normalized trial freq: ' normtype])
          
          ax2 = subplot(2,1,2);
          edges = linspace(floor(min(freq.powspctrm(:))), ceil(max(freq.powspctrm(:))), 100);
          N = zeros(numel(freq.freq), numel(edges)-1);
          for f = 1:numel(freq.freq)
            N(f,:) = histcounts(freq.powspctrm(1,f,:), edges, 'Normalization', 'probability');
          end
          imagesc(1:numel(freq.freq), edges(2:end), N');
          axis xy; colormap(jet); colorbar;
          xticks(1:wav.res:numel(freq.freq))
          xticklabels(cellstr(num2str(round(freq.freq(1:wav.res:end)'))));
          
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