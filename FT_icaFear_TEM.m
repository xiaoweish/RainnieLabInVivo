%% perform ICA decomposition of old fear data & assess results

close all; clearvars; clc;  % clean slate
info_fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  for p = 1:numel(phases)
    if ~isempty(nexfile{r,p})
      %% define input filenames, etc.
      
      % Raw continuous LFP data with t=0 at 1st tone onset, only NaNs
      % removed
      inputfile{1} = [datafolder 'RawLFPContData_'...
        int2str(ratT.ratnums(r)) phases{p} '.mat'];
      
      % Raw LFP data divided into long, non-overlapping tone-triggered
      % trials
      inputfile{2} = [datafolder 'RawLFPTrialData_'...
        int2str(ratT.ratnums(r)) phases{p} '.mat'];
      
      %% perform ica decomposition
      
      
      
      %% visualize results
      
      
      
    end
  end
end
