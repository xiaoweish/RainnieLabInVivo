%% perform ICA decomposition of old fear data & assess results

close all; clearvars; clc;  % clean slate
info_fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  for p = 1:numel(phases)
    if ~isempty(nexfile{r,p})
      %% define input & output filenames
      
      % Raw LFP data divided into long, non-overlapping tone-trig trials
      inputfile = [datafolder 'RawLFPTrialData_'...
        int2str(ratT.ratnums(r)) phases{p} '.mat'];
      
      % initial ICA components
      outputfile = [datafolder 'ICAcomp_'...
        int2str(ratT.ratnums(r)) phases{p} '.mat'];
      
      %% perform ica decomposition
      
      cfg = [];
      
      cfg.inputfile   = inputfile;
      cfg.outputfile  = outputfile;
      
      if exist(cfg.outputfile,'file')
        disp(['loading ICA components from file: ' cfg.outputfile])
        load(cfg.outputfile)
      else
        [comp] = ft_componentanalysis(cfg);
      end
      
      %% visualize results
      
      figure(1);
      cfg = [];
      cfg.component = 1:numel(comp.label);
      cfg.layout    = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
      
      ft_topoplotIC(cfg, comp)
      print('-f1',[figurefolder int2str(ratT.ratnums(r)) phases{p} ...
        '_topoplotIC'],'-dpng')

      cfg.viewmode  = 'component';
      cfg = ft_databrowser(cfg, comp);
      
      keyboard
      
%% reject artifactual components?
      
%       ft_rejectcomponent
      
    end
  end
end
