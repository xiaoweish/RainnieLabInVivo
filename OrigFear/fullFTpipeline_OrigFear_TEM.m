%% full FT pipeline

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here

steps = {'preproc','connectivityanalysis','CFC'};

errlog = cell(size(ratT,1), numel(steps));  % preallocate for error messages and
comptime = NaN(size(ratT,1), numel(steps)); % for computation time per rat/step
