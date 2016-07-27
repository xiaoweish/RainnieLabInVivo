%% perform ICA decomposition of old fear data & assess results

info_fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  %% define input & output filenames
  
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder 'RawLFPTrialData_' int2str(ratT.ratnums(r)) ...
    'Merged.mat'];
  
  if exist(inputfile,'file')
    % initial ICA components
    outputfile = [datafolder 'ICAcomp_' int2str(ratT.ratnums(r)) ...
      'Merged.mat'];
    
    if exist(outputfile,'file')
      disp(['loading ICA components from file: ' outputfile])
      load(outputfile)
    else
      %% perform ica decomposition
      
      cfg = [];
      
      cfg.inputfile   = inputfile;
      cfg.outputfile  = outputfile;
      
      [comp] = ft_componentanalysis(cfg);
    end
    
    %% visualize results
    
    fig1 = figure(1); clf;
    cfg = [];
    cfg.component = 1:numel(comp.label);
    cfg.layout    = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
    cfg.colormap  = jet;
    cfg.zlim      = [-max(comp.topo(:)) max(comp.topo(:))];
    cfg.comment   = 'no';
    
    ft_topoplotIC(cfg, comp)
    fig1.WindowStyle = 'docked';
    print(fig1,[figurefolder int2str(ratT.ratnums(r)) ...
      'Merged_topoplotIC'],'-dpng','-r300')

    cfg.zlim      = 'maxabs';
    cfg.viewmode  = 'component';
    cfg = ft_databrowser(cfg, comp);
    
    cfg.method    = 'summary';
    cfg.viewmode  = 'remove';   % don't know what this does!
    
    data = ft_rejectvisual(cfg,comp);
    
    keyboard
    %% reject artifactual components?
    
    %       ft_rejectcomponent
    
  end
end
